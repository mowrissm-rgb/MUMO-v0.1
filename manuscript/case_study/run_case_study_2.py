"""Worked example 2: one pasted molecule through Fate, Flux and Orbit.

Runs the same functions the chat calls, on paracetamol (acetaminophen), and records every step with
status and timings to case_study_2.json. Paracetamol was chosen because its human metabolism is
textbook knowledge, so the predicted routes can be judged against a known answer rather than admired.

Run with the main checkout's interpreter:
  .venv/Scripts/python.exe manuscript/case_study/run_case_study_2.py
"""
import json
import os
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(r'C:\Users\Mowris\.gemini\antigravity\scratch\mumo')
sys.path.insert(0, str(ROOT / 'src'))

SMILES = 'CC(=O)Nc1ccc(O)cc1'   # paracetamol / acetaminophen
OUT = Path(__file__).parent / 'case_study_2.json'

record = {'input_smiles': SMILES, 'steps': []}


def step(name, fn):
    print(f'--- {name}', flush=True)
    t0 = time.time()
    entry = {'step': name}
    try:
        value = fn()
        entry['status'] = 'ok'
        entry['result'] = value
    except Exception as exc:
        entry['status'] = 'error'
        entry['error'] = f'{type(exc).__name__}: {exc}'
        entry['traceback'] = traceback.format_exc()
        print('   FAILED:', entry['error'], flush=True)
    entry['seconds'] = round(time.time() - t0, 1)
    record['steps'].append(entry)
    print(f'   {entry["status"]} in {entry["seconds"]}s', flush=True)
    return entry.get('result')


from agents import admet, metabolism, qm_analyst  # noqa: E402

# 1. Does MUMO recognise the pasted string, and can it name the molecule?
step('resolve', lambda: {
    'valid_smiles': admet.is_valid_smiles(SMILES),
    'canonical': admet.canonical_smiles(SMILES),
    'formula': admet.formula_of(SMILES),
    'name_lookup': admet.smiles_to_name(SMILES),
})

# 2. Fate - drug-likeness panel and ADMET predictions
step('fate_druglikeness', lambda: admet.druglikeness(SMILES))
step('fate_admet_ml', lambda: admet.admet_ml(SMILES))

# 3. Flux - predicted metabolites
pred = step('flux_metabolites', lambda: metabolism.predict_metabolites(SMILES, depth=2))
if pred:
    step('flux_summary', lambda: metabolism.summarize(pred))

# 4. Orbit - frontier orbitals, only if xTB is present
if qm_analyst.xtb_available():
    step('orbit', lambda: qm_analyst.orbitals(SMILES))
else:
    record['steps'].append({'step': 'orbit', 'status': 'skipped',
                            'error': 'GFN2-xTB binary not found on this machine'})
    print('--- orbit skipped: xTB not available', flush=True)

OUT.write_text(json.dumps(record, indent=2, default=str), encoding='utf-8')
print('\nwrote', OUT)
for s in record['steps']:
    print(f'  {s["step"]:22s} {s["status"]:8s} {s.get("seconds", "")}')
