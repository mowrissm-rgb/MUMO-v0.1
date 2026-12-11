"""Choose the held-out complexes for the Pose ligand-selection re-test (protocol v1.7) and write the manifest.

The rule is fixed in validation/PROTOCOL.md v1.7. This script only selects; it never runs MUMO.
The expected ligand of an entry is decided here from the RCSB chemical-component NAME with the
keyword rule below, not from MUMO's own exclusion list (src/crystal_additives.py).
"""
import argparse
import json
import random
import re
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
try:
    import truststore
    truststore.inject_into_ssl()
except ImportError:
    pass

SEED, N_TARGET, MIN_HEAVY, MAX_HEAVY = 20261108, 20, 15, 45
V18_TIGHTENED = False  # protocol v1.8 only: whole-word 'acetate' and 'mes' (v1.7 matched inside 'diacetate')
NOT_DRUG_WORDS = re.compile(
    r'heme|haem|porphyrin|cholesterol|oleic|oleoyl|palmit|myrist|stear|lauric|fatty|lipid|phosphatidyl|'
    r'glycero|detergent|octyl|nonyl|decyl|dodecyl|undecyl|maltoside|glucoside|glucosamine|mannose|'
    r'fucose|galactose|glucose|sucrose|maltose|polyethylene|glycol|citrate|tartrate|sulfate|phosphate|'
    r'acetate|formate|buffer|hepes|mes|tris|cacodyl|glycerol|ethanediol|dimethyl sulfoxide|butanediol|'
    r'pentaethylene|hexaethylene|tetraethylene|triethylene|diethylene|piperazine|ethanesulfon|morpholin', re.I)
DEVELOPMENT = {c['pdb'] for c in json.loads((ROOT / 'validation/manifests/pose.json').read_text())['complexes']}
COFACTOR_NAME = re.compile(r'nucleotide|adenosine|adenylate|guanosine|uridine|cytidine|thymidine|flavin|coenzyme|'
                           r'nicotinamide|diphospho|triphospho|phosphonic acid', re.I)
BASE = json.loads((ROOT / 'validation/manifests/interactionsheldout.json').read_text())['selection']['query']


def make_query():
    q = json.loads(json.dumps(BASE))
    for node in q['query']['nodes']:
        p = node['parameters']
        if p['attribute'] == 'rcsb_entry_info.nonpolymer_entity_count':
            p['operator'], p['value'] = 'range', {'from': 2, 'to': 5, 'include_lower': True, 'include_upper': True}
        if p['attribute'] == 'rcsb_entry_info.deposited_polymer_monomer_count':
            p['value'] = {'from': 150, 'to': 600, 'include_lower': True, 'include_upper': True}
    return q


def heavy_atoms(text, code):
    """Heavy atoms of the first residue carrying this code (first model only)."""
    key, n = None, 0
    for line in text.splitlines():
        if line.startswith('ENDMDL'):
            break
        if line.startswith('HETATM') and line[17:20].strip() == code:
            k = (line[21], line[22:26].strip(), line[26].strip())
            key = key or k
            element = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
            if k == key and element != 'H':
                n += 1
    return n


def covalent_to_protein(text, code):
    """True if a LINK record joins this code to a standard residue (covalent ligand, excluded as in v0.7)."""
    for line in text.splitlines():
        if line.startswith('LINK'):
            a, b = line[17:20].strip(), line[47:50].strip()
            if code in (a, b) and not ({a, b} <= {code}) and (a != b):
                other = b if a == code else a
                if len(other) == 3 and other.isalpha() and other.isupper() and other in AMINO:
                    return True
    return False


AMINO = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE',
         'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL'}


def main():
    global SEED, N_TARGET, NOT_DRUG_WORDS, DEVELOPMENT
    ap = argparse.ArgumentParser()
    ap.add_argument('--v18', action='store_true', help='protocol v1.8: new seed, 30 entries, v1.7 set also excluded')
    args = ap.parse_args()
    if args.v18:
        SEED, N_TARGET = 20261211, 30
        NOT_DRUG_WORDS = re.compile(NOT_DRUG_WORDS.pattern.replace('acetate', r'\bacetate\b').replace('|mes|', r'|\bmes\b|'), re.I)
        DEVELOPMENT = DEVELOPMENT | {c['pdb'] for c in json.loads((ROOT / 'validation/manifests/poseheldout.json').read_text())['complexes']}
    query = make_query()
    hits = requests.post('https://search.rcsb.org/rcsbsearch/v2/query', json=query, timeout=120).json()
    ids = sorted(h['identifier'] for h in hits['result_set'])
    print('query hits', len(ids))
    random.Random(SEED).shuffle(ids)
    chosen, skipped, streak = [], [], 0
    for pdb in ids:
        if pdb in DEVELOPMENT:
            skipped.append((pdb, 'development entry'))
            continue
        try:
            entry = requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}', timeout=60).json()
            text = requests.get(f'https://files.rcsb.org/download/{pdb}.pdb', timeout=120).text
            streak = 0
            codes, notes = [], []
            for eid in entry['rcsb_entry_container_identifiers']['non_polymer_entity_ids']:
                ent = requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{eid}', timeout=60).json()
                codes.append(ent['pdbx_entity_nonpoly']['comp_id'])
            candidates = []
            for code in codes:
                n = heavy_atoms(text, code)
                if n < MIN_HEAVY:
                    continue
                name = requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{code}', timeout=60).json()['chem_comp']['name']
                candidates.append({'code': code, 'heavy_atoms': n, 'name': name, 'additive_by_name': bool(NOT_DRUG_WORDS.search(name))})
            drugs = [c for c in candidates if not c['additive_by_name']]
            if len(drugs) != 1:
                skipped.append((pdb, f'{len(drugs)} drug-like candidates'))
                continue
            if len(candidates) < 2:
                skipped.append((pdb, 'no second large hetero group, not a tricky case'))
                continue
            d = drugs[0]
            if not MIN_HEAVY <= d['heavy_atoms'] <= MAX_HEAVY:
                skipped.append((pdb, f"{d['code']} has {d['heavy_atoms']} heavy atoms"))
                continue
            if covalent_to_protein(text, d['code']):
                skipped.append((pdb, f"{d['code']} is covalently bound"))
                continue
            chosen.append({'pdb': pdb, 'ligand': d['code'], 'ligand_name': d['name'], 'expected_cofactor_like': bool(COFACTOR_NAME.search(d['name'])), 'heavy_atoms': d['heavy_atoms'],
                           'other_large_groups': [{'code': c['code'], 'name': c['name'], 'heavy_atoms': c['heavy_atoms'], 'cofactor_like': bool(COFACTOR_NAME.search(c['name']))}
                                                  for c in candidates if c is not d]})
        except Exception as exc:  # an entry that cannot be described is skipped before anything is run
            skipped.append((pdb, f'{type(exc).__name__}'))
            streak += 1
            if streak >= 5:
                raise RuntimeError(f'5 consecutive failures, last: {exc!r}; not writing a manifest')
        print(f'  looked at {len(chosen) + len(skipped)}, chosen {len(chosen)}', flush=True)
        if len(chosen) == N_TARGET:
            break
    manifest = {
        'workflow': 'Pose ligand choice held-out' if args.v18 else 'Pose held-out',
        'protocol_version': '1.8' if args.v18 else '1.7',
        'source': 'RCSB PDB entries chosen by a fixed query and a seeded sample (see PROTOCOL.md v1.7); RCSB chemical component dictionary for ligand SMILES and names',
        'licence': 'CC0 (PDB, RCSB chemical component dictionary)',
        'selection': {'seed': SEED, 'query_hits': len(ids), 'query': query, 'skipped_before_selection': skipped},
        'vina_binary': 'bin/vina.exe', 'vina_expected_version': '1.2.5',
        'vina_expected_sha256': 'b5a23b226ee5dc1b028df04082d13a7b0e5b9b12b988bbcf9498cb351e20b38f',
        'exhaustiveness': 16, 'seed': 42, 'n_replicas': 3, 'rmsd_threshold_angstrom': 2.0,
        'min_success_rate': 0.5, 'min_ligand_choice_rate': 0.8,
        'complexes': chosen,
    }
    out = ROOT / ('validation/manifests/poseligandchoice.json' if args.v18 else 'validation/manifests/poseheldout.json')
    out.write_text(json.dumps(manifest, indent=1))
    print('chosen', len(chosen), 'skipped', len(skipped), '->', out)
    for c in chosen:
        print(c['pdb'], c['ligand'], c['ligand_name'], c['heavy_atoms'], [(o['code'], o['heavy_atoms']) for o in c['other_large_groups']])


if __name__ == '__main__':
    main()
