"""Pose held-out check: ligand choice and native redocking on complexes with several large hetero groups.

Protocol: validation/PROTOCOL.md, "Version 1.7". Only D1-style redocking and the ligand choice are
measured; reproducibility, replica bookkeeping and fault handling stay with the Pose check (v0.7).
"""
import os
import tempfile
import time
from pathlib import Path

from validation.checks.pose import fetch_pdb, wilson


def run(manifest, ctx):
    import docking_engine as de
    from agents.target_analyst import auto_grid_from_pdb
    from validation.harness import ROOT, sha256_file

    vina = str(ROOT / manifest['vina_binary'])
    vina_sha = sha256_file(vina)
    if vina_sha != manifest['vina_expected_sha256']:
        raise RuntimeError(f'Vina binary hash {vina_sha} differs from the frozen protocol')
    import setup_env
    version = setup_env.vina_version(vina)
    if version is None or '.'.join(map(str, version)) != manifest['vina_expected_version']:
        raise RuntimeError(f'Vina version {version} differs from the frozen protocol')

    venv_dir = str(ROOT / '.venv' / 'Scripts')
    work = Path(tempfile.mkdtemp(prefix='poseheldout_'))
    exh, seed, reps = manifest['exhaustiveness'], manifest['seed'], manifest['n_replicas']
    threshold = manifest['rmsd_threshold_angstrom']
    items, chose_right, docked_ok, wrong = [], 0, 0, []
    cofactor = set(manifest.get('cofactor_like_entries', []))
    strata = {'drug_like': [0, 0, 0], 'cofactor_like': [0, 0, 0]}  # n, chose right, docked ok

    for cx in manifest['complexes']:
        pdb, expected = cx['pdb'], cx['ligand']
        strata['cofactor_like' if pdb in cofactor else 'drug_like'][0] += 1
        details = {'expected_ligand': expected, 'other_large_groups': [o['code'] for o in cx['other_large_groups']]}
        try:
            started = time.time()
            folder = work / pdb
            folder.mkdir(exist_ok=True)
            raw = fetch_pdb(pdb, folder / f'{pdb}.pdb')
            cleaned, receptor = str(folder / f'{pdb}_clean.pdb'), str(folder / f'{pdb}_rec.pdbqt')
            de.clean_protein_pdb(str(raw), cleaned)
            de.prepare_receptor(cleaned, receptor, venv_dir)
            center, size, source = auto_grid_from_pdb(str(raw))
            result = de.validate_native_redock(str(raw), receptor, vina, center, size, str(folder),
                                               exhaustiveness=exh, seed=seed, n_replicas=reps)
            details.update(seconds=round(time.time() - started, 1), box_source=source)
            if result is None:
                details['outcome'] = 'validate_native_redock returned None (skipped)'
                items.append({'item': f'PD:{pdb}', 'status': 'FAIL', 'details': details})
                continue
            right = result['resname'] == expected
            ok = right and result['rmsd'] < threshold
            st = strata['cofactor_like' if pdb in cofactor else 'drug_like']
            st[1] += right
            st[2] += ok
            chose_right += right
            docked_ok += ok
            if not right:
                wrong.append(f"{pdb}: chose {result['resname']}, expected {expected}")
            details.update(rmsd=result['rmsd'], chosen_ligand=result['resname'])
            items.append({'item': f'PD:{pdb}', 'status': 'PASS' if ok else 'FAIL', 'details': details})
        except Exception as exc:  # errors stay in both denominators
            details['error'] = f'{type(exc).__name__}: {exc}'
            items.append({'item': f'PD:{pdb}', 'status': 'ERROR', 'details': details})

    n = len(manifest['complexes'])
    lo, hi = wilson(docked_ok, n)
    criteria = [
        {'id': 'PD1', 'description': f"ligand chosen equals the expected ligand in at least {manifest['min_ligand_choice_rate']:.0%} of complexes",
         'passed': chose_right / n >= manifest['min_ligand_choice_rate'], 'value': f'{chose_right}/{n}'},
        {'id': 'PD2', 'description': f"redocking success (RMSD < {threshold} A and expected ligand) rate >= {manifest['min_success_rate']}",
         'passed': docked_ok / n >= manifest['min_success_rate'],
         'value': f'{docked_ok}/{n} = {docked_ok / n:.2f} (Wilson 95% CI {lo:.2f}-{hi:.2f})'},
    ]
    extras = {'vina_version': '.'.join(map(str, version)), 'vina_sha256': vina_sha, 'cpu_count': os.cpu_count(),
              'settings': {'exhaustiveness': exh, 'seed': seed, 'n_replicas': reps},
              'wrong_ligand_chosen': wrong,
              'strata_n_chose_right_docked_ok': strata,
              'not_tested': ['reproducibility', 'replica bookkeeping', 'fault handling', 'scoring power', 'screening power']}
    return items, criteria, extras
