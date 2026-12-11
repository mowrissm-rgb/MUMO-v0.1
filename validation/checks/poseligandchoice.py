"""Pose ligand choice on fresh complexes: does MUMO pick the drug, and do the two code paths agree?

Protocol: validation/PROTOCOL.md, "Version 1.8". No docking is run. The check calls the two real
selection paths: `docking_engine.choose_native_ligand` (used by native-redock validation) and
`target_analyst.auto_grid_from_pdb` (used to place the grid box), on the raw RCSB file.
"""
import re
import tempfile
from pathlib import Path

from validation.checks.pose import fetch_pdb, wilson


def run(manifest, ctx):
    import docking_engine as de
    from agents.target_analyst import auto_grid_from_pdb

    work = Path(tempfile.mkdtemp(prefix='poseligandchoice_'))
    items, right, agree, wrong = [], 0, 0, []
    strata = {}  # name -> [n, chose right]
    for cx in manifest['complexes']:
        pdb, expected = cx['pdb'], cx['ligand']
        decoy_cofactor = any(o.get('cofactor_like') for o in cx['other_large_groups'])
        keys = ['all', 'expected_cofactor_like' if cx['expected_cofactor_like'] else 'expected_drug_like',
                'cofactor_decoy_present' if decoy_cofactor else 'no_cofactor_decoy']
        details = {'expected_ligand': expected, 'other_large_groups': [o['code'] for o in cx['other_large_groups']]}
        try:
            raw = fetch_pdb(pdb, work / f'{pdb}.pdb')
            chosen = de.choose_native_ligand(str(raw))
            grid_source = auto_grid_from_pdb(str(raw))[2]
            m = re.search(r"'([^']+)'", grid_source)
            grid_code = m.group(1) if m else None
            code = chosen[0] if chosen else None
            ok = code == expected
            same = code is not None and code == grid_code
            right += ok
            agree += same
            if not ok:
                wrong.append(f'{pdb}: chose {code}, expected {expected}')
            details.update(chosen_ligand=code, grid_ligand=grid_code, paths_agree=same)
            status = 'PASS' if ok and same else 'FAIL'
        except Exception as exc:  # errors count as wrong choices
            details['error'] = f'{type(exc).__name__}: {exc}'
            ok, status = False, 'ERROR'
            wrong.append(f'{pdb}: error {type(exc).__name__}')
        for k in keys:
            s = strata.setdefault(k, [0, 0])
            s[0] += 1
            s[1] += bool(ok)
        items.append({'item': f'LC:{pdb}', 'status': status, 'details': details})

    n = len(manifest['complexes'])
    lo, hi = wilson(right, n)
    criteria = [
        {'id': 'LC1', 'description': f"ligand chosen equals the expected ligand in at least {manifest['min_ligand_choice_rate']:.0%} of complexes",
         'passed': right / n >= manifest['min_ligand_choice_rate'],
         'value': f'{right}/{n} = {right / n:.2f} (Wilson 95% CI {lo:.2f}-{hi:.2f})'},
        {'id': 'LC2', 'description': 'the validation path and the grid-box path name the same ligand in every complex',
         'passed': agree == n, 'value': f'{agree}/{n}'},
    ]
    extras = {'wrong_ligand_chosen': wrong, 'strata_n_chose_right': strata,
              'not_tested': ['docking and redocking (heme receptor handling is separate)', 'complexes without a second large hetero group',
                             'covalent ligands', 'structures with no co-crystal ligand']}
    return items, criteria, extras
