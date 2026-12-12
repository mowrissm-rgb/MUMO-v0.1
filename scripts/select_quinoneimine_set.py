"""Selection step for the quinone-imine rule: how many drugs could possibly test it?

Run BEFORE any rule is written. The selection rule is fixed here and not changed afterwards:

  A drug is eligible if its ChEMBL structure contains a para-aminophenol or 4-hydroxyanilide motif,
  [OX2H]c1ccc([NX3])cc1 - the substructure that is oxidised to a quinone imine - and ChEMBL's
  metabolism table records at least one metabolite for it.

Paracetamol is the case that revealed the gap, so it is reported separately and must not be counted
toward any floor. The output says how many independent cases exist; if there are too few, the claim
is not testable and no rule should be added on the strength of one molecule.

Writes validation/data/quinoneimine_candidates.json.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    import truststore
    truststore.inject_into_ssl()
except Exception:
    pass

from rdkit import Chem                                      # noqa: E402
from rdkit.Chem import AllChem                              # noqa: E402
from validation.checks import flux                          # noqa: E402

MOTIF = Chem.MolFromSmarts('[OX2H]c1ccc([NX3])cc1')
# used only to compute the expected product key while counting; not a rule
OXIDATION = AllChem.ReactionFromSmarts(
    '[OX2H:3]c1[cH:4][cH:5]c([NX3:1])[cH:6][cH:7]1>>O=[C:3]1[CH:4]=[CH:5]C(=[N:1])[CH:6]=[CH:7]1')
PARACETAMOL_KEY = flux.structure_key('CC(=O)Nc1ccc(O)cc1')
OUT = Path(__file__).resolve().parents[1] / 'validation' / 'data' / 'quinoneimine_candidates.json'


def main():
    client = flux.Client()
    print('fetching ChEMBL metabolism table ...', flush=True)
    records = client.all_pages('metabolism.json', {'limit': 1000}, 'metabolisms')
    print(f'  {len(records)} metabolism records', flush=True)

    edges = [r for r in records
             if r.get('drug_chembl_id') and r.get('metabolite_chembl_id')
             and r.get('substrate_chembl_id') == r['drug_chembl_id']]
    ids = sorted({r['drug_chembl_id'] for r in edges} | {r['metabolite_chembl_id'] for r in edges})
    print(f'  {len(edges)} one-step edges, {len(ids)} molecules to resolve', flush=True)

    smiles = {}
    for i in range(0, len(ids), 50):
        page = client.all_pages('molecule.json',
                                {'molecule_chembl_id__in': ','.join(ids[i:i + 50]), 'limit': 1000},
                                'molecules')
        for m in page:
            smiles[m['molecule_chembl_id']] = (m.get('molecule_structures') or {}).get('canonical_smiles')
        if i % 500 == 0:
            print(f'    resolved {min(i + 50, len(ids))}/{len(ids)}', flush=True)

    drugs = {}
    for r in edges:
        d = r['drug_chembl_id']
        smi = smiles.get(d)
        if not smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None or not mol.HasSubstructMatch(MOTIF):
            continue
        entry = drugs.setdefault(d, {'chembl_id': d, 'smiles': smi,
                                     'name': r.get('drug_name') or d, 'refs': {}, 'organisms': set()})
        key = flux.structure_key(smiles.get(r['metabolite_chembl_id']))
        if key:
            entry['refs'][key] = r.get('metabolite_name') or r['metabolite_chembl_id']
        entry['organisms'].add(r.get('organism') or 'unspecified')

    for e in drugs.values():
        e['organisms'] = sorted(e['organisms'])
        e['quinone_imine_recorded'] = False
        mol = Chem.MolFromSmiles(e['smiles'])
        for tup in OXIDATION.RunReactants((mol,)):
            for p in tup:
                try:
                    Chem.SanitizeMol(p)
                except Exception:
                    continue
                k = flux.structure_key(Chem.MolToSmiles(p))
                if k and k in e['refs']:
                    e['quinone_imine_recorded'] = True
                    e['quinone_imine_key'] = k

    discovery = [e for e in drugs.values() if flux.structure_key(e['smiles']) == PARACETAMOL_KEY]
    others = [e for e in drugs.values() if flux.structure_key(e['smiles']) != PARACETAMOL_KEY]
    recorded = [e for e in others if e['quinone_imine_recorded']]

    print(f'\nmotif matches in the metabolism table : {len(drugs)}')
    print(f'  of which paracetamol (discovery case): {len(discovery)}')
    print(f'  other candidate drugs                : {len(others)}')
    print(f'  with a quinone imine actually recorded: {len(recorded)}')
    for e in others:
        print(f'    {e["name"][:38]:40s} {e["chembl_id"]:14s} refs={len(e["refs"]):3d} '
              f'quinone imine recorded={e["quinone_imine_recorded"]} {e["organisms"]}')

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({
        'selection_rule': '[OX2H]c1ccc([NX3])cc1 in the drug structure, with >=1 ChEMBL metabolism edge',
        'chembl_metabolism_records': len(records), 'one_step_edges': len(edges),
        'motif_matches': len(drugs), 'discovery_case_excluded': len(discovery),
        'candidates': len(others), 'with_quinone_imine_recorded': len(recorded),
        'drugs': list(drugs.values()),
    }, indent=2, default=str), encoding='utf-8')
    print('\nwrote', OUT)


if __name__ == '__main__':
    main()
