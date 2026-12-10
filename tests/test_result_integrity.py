"""Guards for the four ways a finished docking run lost its results.

All four were observed together on one 354-pair screen: the model answered a
request for the report with a table of affinities it had invented, a second run
in the same conversation deleted the first one's result file, the history save
was attempted whole and failed silently, and the user's closing instruction
("dock them now") was read as a ligand name.
"""
import os
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'src'))

import dispatch  # noqa: E402
import ligand_check  # noqa: E402


class InventedResultsAreNotShownTests(unittest.TestCase):
    """The model must never be the source of a docking number."""

    FABRICATED = (
        'Here is the full docking report for all of the ligands.\n\n'
        '| Target | Ligand | Predicted ΔG (kcal/mol) | Binding Strength |\n'
        '|--------|--------|------|------|\n'
        '| APP | Decane | -5.1 | Moderate |\n'
        '| BPTF | Stigmasta-5,22-dien-3-ol | -8.12 | Strong |\n\n'
        'More negative values indicate tighter binding.'
    )

    def test_a_results_table_is_removed(self):
        cleaned, removed = dispatch.strip_invented_results(self.FABRICATED)
        self.assertTrue(removed)
        self.assertNotIn('-8.12', cleaned)
        self.assertNotIn('Decane', cleaned)

    def test_the_explanation_around_it_survives(self):
        cleaned, _ = dispatch.strip_invented_results(self.FABRICATED)
        self.assertIn('More negative values', cleaned)
        self.assertIn('full docking report', cleaned)

    def test_a_teaching_table_is_kept(self):
        teaching = ('A guide to scores:\n\n'
                    '| Score | Meaning |\n|---|---|\n'
                    '| below -7 | strong |\n| -5 to -7 | moderate |\n')
        cleaned, removed = dispatch.strip_invented_results(teaching)
        self.assertFalse(removed)
        self.assertIn('moderate', cleaned)

    def test_prose_is_untouched(self):
        for reply in ('', 'EGFR is a receptor tyrosine kinase.',
                      'The best score was in the panel.'):
            with self.subTest(reply=reply):
                cleaned, removed = dispatch.strip_invented_results(reply)
                self.assertFalse(removed)
                self.assertEqual(cleaned, reply.strip())


class DisplayRequestsBypassTheModelTests(unittest.TestCase):
    """Asking to SEE results is answered from real state; asking to have them
    EXPLAINED still goes to the model, which can read the real numbers."""

    SHOW = [
        'Just give me the old results in side panel',
        'show me the result in the right side panel now',
        "i can't see the right side panel so can you pls relode the result once again now",
        'Can pls give me the full report',
        'Where is write up and 2d 3d images i need them as word doc file',
        'send me the csv',
        'open the results panel',
        'I cannot see the 3d pose',
    ]
    EXPLAIN_OR_OTHER = [
        'explain these results',
        'what do these results mean',
        'is this score good',
        'which ligand is best and why',
        'summarise the results for me',
        'dock APP with aspirin',
        'what is molecular docking',
        'run homo lumo for aspirin',
        'dock them now',
        'hi how are you',
    ]

    def test_display_requests_are_recognised(self):
        for message in self.SHOW:
            with self.subTest(message=message):
                self.assertTrue(dispatch.wants_stored_results(message))

    def test_nothing_else_is_hijacked(self):
        for message in self.EXPLAIN_OR_OTHER:
            with self.subTest(message=message):
                self.assertFalse(dispatch.wants_stored_results(message))


class PastedListBoundariesTests(unittest.TestCase):

    LIST = ('these following are my ligands\n'
            'Propane, 1,1-diethoxy-2-methyl-\nDecane\nUndecane\n2-Propanol\n'
            'Dodecane\nNaphthalene\nSqualene\n'
            '7,9-di-tert-butyl-1-oxaspiro (4,5)\ndeca-6,9-diene-2,8-dione\n'
            'Octadecanal\nStigmasta-5,22-dien-3-ol\n')

    def test_a_closing_instruction_is_not_a_ligand(self):
        names, _for_model, _notes = dispatch.split_pasted_ligands(
            self.LIST + 'dock them now')
        self.assertTrue(all('dock them now' not in str(n) for n in names))

    def test_the_closing_instruction_still_reaches_the_model(self):
        _names, for_model, _notes = dispatch.split_pasted_ligands(
            self.LIST + 'dock them now')
        self.assertIn('dock them now', for_model)

    def test_a_ring_name_split_over_two_lines_is_rejoined(self):
        names, _m, _n = dispatch.split_pasted_ligands(self.LIST + 'dock them now')
        joined = [str(n) for n in names if 'oxaspiro' in str(n)]
        self.assertEqual(len(joined), 1)
        self.assertIn('deca-6,9-diene-2,8-dione', joined[0])

    def test_real_compound_names_are_never_read_as_instructions(self):
        # Verbs with a word boundary are what makes this safe on a peak table.
        for name in ('Dodecane', 'Dodecanoic acid', 'Gossypol', 'Showdomycin',
                     'Sendanin', 'Rutin', 'Geraniol', 'Docosanoic acid'):
            with self.subTest(name=name):
                names, _m, _n = dispatch.split_pasted_ligands(self.LIST + name)
                self.assertIn(name, [str(n) for n in names])


class ShortenedNamesAreNotLookedUpTests(unittest.TestCase):
    """A fragment can match a different compound, so it is refused outright."""

    def test_markers_are_detected(self):
        for name in ('Silicic acid, diethyl bis(trimethylsily …[trimmed]',
                     'Hexadecanoic acid, ethyl …',
                     'Benzoic acid...'):
            with self.subTest(name=name):
                self.assertTrue(ligand_check.is_cut_off(name))

    def test_whole_names_are_not_flagged(self):
        for name in ('Propane, 1,1-diethoxy-2-methyl-', 'Squalene',
                     'Stigmast-5-en-3-ol, (3.beta.)-',
                     '2,4,6,8-Tetramethyl-2,4,6,8-tetraazabicyclo[3.3.0]octane-3,7-dione'):
            with self.subTest(name=name):
                self.assertFalse(ligand_check.is_cut_off(name))

    def test_the_refusal_explains_what_to_do(self):
        verdict = ligand_check.cut_off('Hexadecanoic acid, ethyl …')
        self.assertFalse(verdict['ok'])
        self.assertEqual(verdict['code'], 'truncated')
        self.assertIn('full name', verdict['reason'])

    def test_markdown_emphasis_is_stripped_from_a_name(self):
        # A CAS stereo descriptor contains single asterisks; rendering the name
        # as markdown moved them to the end, and the mangled name was looked up.
        self.assertEqual(
            ligand_check.normalize_name('2-hexadecen-1-ol, [R-[R, R-(E)]]-**'),
            '2-hexadecen-1-ol, [R-[R, R-(E)]]-')

    def test_a_stereo_descriptors_own_asterisks_survive(self):
        name = '2-Hexadecen-1-ol, 3,7,11,15-tetramethyl-, [R-[R*,R*-(E)]]-'
        self.assertEqual(ligand_check.normalize_name(name), name)


class FinishedResultsSurviveANewRunTests(unittest.TestCase):
    """A job is keyed on the conversation, so a second screen used to delete
    the first one's result.json — and if its history save had not gone
    through, that was the last copy anywhere."""

    def test_the_previous_result_is_kept_and_readable(self):
        import docking_jobs as jobs
        from unittest.mock import patch

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as jobs_dir:
            jd = jobs.job_dir(jobs_dir, 'conv-1')
            os.makedirs(jd, exist_ok=True)
            first = {'ok': True, 'run_id': 'first', 'rows': [{'Ligand': 'aspirin'}]}
            jobs._write_json(os.path.join(jd, 'result.json'), first)

            spec = {'job_id': 'conv-1', 'jobs_dir': jobs_dir, 'convo': {},
                    'vina': 'vina', 'data_dir': jobs_dir, 'venv': None}
            # No worker is launched: what is under test is the bookkeeping
            # _start_locked does to the files already in the job directory.
            class _Stub:
                pid = 4321
            with patch.object(jobs.subprocess, 'Popen', return_value=_Stub()):
                jobs._start_locked('conv-1', spec, jobs_dir)

            self.assertIsNone(jobs.read_result('conv-1', jobs_dir),
                              'the new run must start with no result of its own')
            recovered = jobs.read_previous_result('conv-1', jobs_dir)
            self.assertIsNotNone(recovered, 'the finished run was destroyed')
            self.assertEqual(recovered['run_id'], 'first')

    def test_no_previous_result_reads_as_none(self):
        import docking_jobs as jobs
        with tempfile.TemporaryDirectory() as jobs_dir:
            self.assertIsNone(jobs.read_previous_result('nobody', jobs_dir))


class HistorySaveFitsInOneRequestTests(unittest.TestCase):
    """The save was attempted whole. A 354-pair screen's poses run to hundreds
    of megabytes, so the write failed and the run was stored nowhere."""

    def _screen(self, pairs=300, pose_bytes=40000):
        import base64
        rows = [{'Ligand': f'lig{i}', 'Target': f'T{i % 6}',
                 'Best affinity (kcal/mol)': -9.0 + i * 0.01} for i in range(pairs)]
        viz = {f'T{i % 6} · lig{i}': {
            'complex_pdb': base64.b64encode(os.urandom(pose_bytes)).decode(),
        } for i in range(pairs)}
        return {'gene': 'APP', 'run_id': 'big', 'rows': rows,
                'meta': {'gene': 'APP'}, 'viz': viz}

    def test_an_oversized_screen_is_brought_within_budget(self):
        import auth_store
        run = self._screen()
        self.assertGreater(auth_store._packed_size(run), auth_store.RESULTS_BUDGET_BYTES)
        fitted, dropped = auth_store.fit_to_budget(run)
        self.assertLessEqual(auth_store._packed_size(fitted),
                             auth_store.RESULTS_BUDGET_BYTES)
        self.assertGreater(dropped, 0)

    def test_the_table_is_never_dropped(self):
        import auth_store
        run = self._screen()
        fitted, _ = auth_store.fit_to_budget(run)
        self.assertEqual(len(fitted['rows']), len(run['rows']))
        self.assertEqual(fitted['meta']['gene'], 'APP')

    def test_the_best_scoring_poses_are_the_ones_kept(self):
        import auth_store
        run = self._screen()
        fitted, _ = auth_store.fit_to_budget(run)
        self.assertIn('T0 · lig0', fitted['viz'])
        self.assertNotIn('T5 · lig299', fitted['viz'])

    def test_what_was_dropped_is_recorded_for_the_user(self):
        import auth_store
        fitted, _ = auth_store.fit_to_budget(self._screen())
        stored = fitted['meta']['viz_stored']
        self.assertEqual(stored['of'], 300)
        self.assertLess(stored['kept'], 300)

    def test_a_run_that_already_fits_is_untouched(self):
        import auth_store
        small = self._screen(pairs=2, pose_bytes=100)
        fitted, dropped = auth_store.fit_to_budget(small)
        self.assertEqual(dropped, 0)
        self.assertIs(fitted, small)
        self.assertNotIn('viz_stored', fitted['meta'])


def _dbref(chain, accession, pdb_id='1ABC'):
    """A DBREF record with the column positions extract_identity reads."""
    line = [' '] * 80
    def put(start, text):
        line[start:start + len(text)] = list(text)
    put(0, 'DBREF ')
    put(7, pdb_id)
    put(12, chain)
    put(26, 'UNP')
    put(33, accession)
    put(42, 'TEST_HUMAN')
    # Kept at the full 80 columns a PDB record occupies: the parser requires at
    # least 41 before it will read the accession field.
    return ''.join(line)


class TargetStructureMustBeTheRequestedProteinTests(unittest.TestCase):
    """UniProt's cross-references give a chain letter per PDB entry, but in a
    complex that letter can belong to a partner protein. Returning such an
    entry made the pipeline refuse the structure and drop the target entirely,
    which is why BPTF produced no results at all."""

    def setUp(self):
        from agents import target_analyst
        self.conflicts = target_analyst._chain_identity_conflicts

    def test_a_chain_belonging_to_another_protein_conflicts(self):
        text = '\n'.join([_dbref('A', 'P04637'), 'ATOM      1  N   MET A   1'])
        self.assertTrue(self.conflicts(text, ['A'], 'Q12830'))

    def test_the_requested_protein_does_not_conflict(self):
        text = '\n'.join([_dbref('A', 'Q12830'), 'ATOM      1  N   MET A   1'])
        self.assertFalse(self.conflicts(text, ['A'], 'Q12830'))

    def test_a_partner_chain_elsewhere_in_the_file_is_ignored(self):
        # Only the chains actually selected for docking are judged.
        text = '\n'.join([_dbref('A', 'Q12830'), _dbref('B', 'P04637'),
                          'ATOM      1  N   MET A   1'])
        self.assertFalse(self.conflicts(text, ['A'], 'Q12830'))
        self.assertTrue(self.conflicts(text, ['B'], 'Q12830'))

    def test_a_file_with_no_accession_is_not_treated_as_a_conflict(self):
        """It cannot contradict anything, and the pipeline accepts it on the
        same basis — refusing it here would reject usable structures."""
        self.assertFalse(self.conflicts('ATOM      1  N   MET A   1', ['A'], 'Q12830'))

    def test_unparseable_text_is_not_treated_as_a_conflict(self):
        self.assertFalse(self.conflicts('', ['A'], 'Q12830'))
        self.assertFalse(self.conflicts(None, ['A'], 'Q12830'))


if __name__ == '__main__':
    unittest.main()
