"""Case study 1 for the MUMO tool paper: one disease carried from evidence to a docked pose.

Calls the same agent functions the chat front door calls, in the order MUMO's router would run them,
and records every step (inputs, outputs, timing, failures) to case_study_1.json. Nothing is simulated:
if a step fails it is recorded as a failure and the chain stops there.
"""
import json
import sys
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'src'))
try:
    import truststore
    truststore.inject_into_ssl()
except ImportError:
    pass

OUT = Path(__file__).parent
DISEASE = 'Parkinson disease'
steps = []


def step(name, fn):
    t0 = time.time()
    rec = {'step': name, 'started': datetime.now(timezone.utc).isoformat()}
    try:
        rec['result'] = fn()
        rec['status'] = 'OK'
    except Exception as exc:
        rec['status'] = 'FAIL'
        rec['error'] = f'{type(exc).__name__}: {exc}'
        rec['traceback'] = traceback.format_exc()[-800:]
    rec['seconds'] = round(time.time() - t0, 1)
    steps.append(rec)
    print(f"[{rec['status']}] {name} ({rec['seconds']}s)", flush=True)
    if rec['status'] == 'FAIL':
        print('   ', rec['error'], flush=True)
    return rec.get('result')


def save():
    (OUT / 'case_study_1.json').write_text(json.dumps(
        {'disease': DISEASE, 'generated': datetime.now(timezone.utc).isoformat(), 'steps': steps}, indent=1), encoding='utf-8')


# ---- 1. Compass: disease -> evidence-ranked targets
from agents import target_finder  # noqa: E402


def compass():
    disease_id, matched = target_finder.find_disease_id(DISEASE)
    name, targets = target_finder.find_targets(DISEASE, limit=10)
    return {'disease_id': disease_id, 'matched_name': matched or name,
            'n_targets': len(targets), 'targets': targets}


res_compass = step('Compass: disease to evidence-ranked targets (Open Targets)', compass)
save()

# ---- 2. Scout: target -> known potent ligands
from agents import ligand_scout  # noqa: E402

gene = None
if res_compass and res_compass.get('targets'):
    first = res_compass['targets'][0]
    gene = first.get('symbol') or first.get('approvedSymbol')
print('top target:', gene, flush=True)


def scout():
    if not gene:
        raise RuntimeError('Compass returned no target symbol')
    target_id, target_label = ligand_scout.find_target_id(gene)
    target_name, ligands = ligand_scout.find_ligands(gene, limit=10, min_pchembl=6.0)
    return {'gene': gene, 'chembl_target_id': target_id, 'chembl_target_name': target_name or target_label,
            'n_ligands': len(ligands), 'ligands': ligands}


res_scout = step('Scout: target to known ligands (ChEMBL)', scout)
save()

# ---- 3. Atlas: gene -> UniProt accession and an experimental structure
from agents import target_analyst  # noqa: E402

data_dir = OUT / 'work'
data_dir.mkdir(exist_ok=True)


def atlas():
    acc = target_analyst.gene_to_uniprot(gene)
    out = {'gene': gene, 'uniprot': acc}
    try:
        path, pdb_id, chain = target_analyst.download_linked_pdb(acc, str(data_dir))
        out.update({'pdb_path': path, 'pdb_id': pdb_id, 'chain': chain})
    except Exception as exc:
        out['pdb_error'] = f'{type(exc).__name__}: {exc}'
        out['alphafold'] = str(target_analyst.download_alphafold(acc, str(data_dir)))
    return out


res_atlas = step('Atlas: gene to UniProt and structure', atlas)
save()
print(json.dumps(steps[-1].get('result'), indent=1)[:600], flush=True)
print('CASE STUDY STEPS 1-3 DONE', flush=True)

# ---- 4. Pose: dock the strongest Scout ligand into the Atlas structure
import os  # noqa: E402

import docking_engine as de  # noqa: E402
from agents.target_analyst import auto_grid_from_pdb  # noqa: E402

VINA = str(ROOT / 'bin' / 'vina.exe')
if not Path(VINA).exists():  # this worktree shares .git with the main checkout but not its binaries
    VINA = str(Path(r'C:\Users\Mowris\.gemini\antigravity\scratch\mumo') / 'bin' / 'vina.exe')
VENV = str(Path(r'C:\Users\Mowris\.gemini\antigravity\scratch\mumo') / '.venv')
work = OUT / 'work'
best = None
if res_scout and res_scout.get('ligands'):
    with_smiles = [l for l in res_scout['ligands'] if l.get('smiles')]
    best = max(with_smiles, key=lambda l: l.get('pchembl') or 0) if with_smiles else None
print('ligand to dock:', (best or {}).get('chembl_id'), (best or {}).get('pchembl'), flush=True)


def pose():
    if not best:
        raise RuntimeError('Scout returned no ligand with a SMILES')
    raw = res_atlas['pdb_path']
    cleaned, receptor = str(work / 'receptor_clean.pdb'), str(work / 'receptor.pdbqt')
    de.clean_protein_pdb(raw, cleaned)
    de.prepare_receptor(cleaned, receptor, VENV)
    center, size, source = auto_grid_from_pdb(raw)
    ligf = str(work / 'ligand.pdbqt')
    de.prepare_ligand(best['smiles'], ligf, seed=20261212)
    res = de.dock_with_replicas(VINA, receptor, ligf, str(work / 'dock_out'), str(work / 'dock_cfg'),
                                center, size, exhaustiveness=16, n_replicas=3, base_seed=20261212)
    out = {'ligand': best, 'grid_center': center, 'grid_size': size, 'grid_source': source,
           'vina': VINA, 'pdb': res_atlas['pdb_id'], 'chain': res_atlas['chain']}
    if isinstance(res, dict):
        out['docking'] = {k: v for k, v in res.items() if k not in ('modes', 'raw_log')}
        modes = res.get('modes')
        if isinstance(modes, list) and modes:
            out['top_modes'] = modes[:3]
    else:
        out['docking_raw'] = str(res)[:1500]
    return out


res_pose = step('Pose: dock the strongest known ligand into the retrieved structure (AutoDock Vina)', pose)
save()

# ---- 5. Fate: drug-likeness and property panel for the same ligand
from agents import admet  # noqa: E402


def fate():
    if not best:
        raise RuntimeError('no ligand')
    return {'chembl_id': best.get('chembl_id'), 'druglikeness': admet.druglikeness(best['smiles'])}


step('Fate: drug-likeness panel for the docked ligand (RDKit rules)', fate)
save()
print('CASE STUDY FINISHED', flush=True)
