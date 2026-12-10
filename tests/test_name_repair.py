"""Compound names that MUMO reported as "not found" while being correct.

Every raw name below was taken from a real GC-MS peak list the user pasted, and
every expected spelling was verified against PubChem by hand: looked up as
typed it returns 404, looked up as repaired it returns the compound with the
molecular formula the name describes. The tests assert the REPAIR, not the
network, so they stay offline and deterministic.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src'))

import chem_names  # noqa: E402


# raw name -> the spelling PubChem resolves (verified against PUG-REST)
REPAIRS = {
    'Phenol, 2 4-bis (1,1-dimethylethyl)-':
        'Phenol, 2,4-bis(1,1-dimethylethyl)-',
    'Dodecanoic acid, 1 methylethyl ester':
        'Dodecanoic acid, 1-methylethyl ester',
    'Octadecanoic- acid':
        'Octadecanoic acid',
    '1,2-benzenedicarboxilic acid, bis (2-methylpropyl) ester':
        '1,2-benzenedicarboxylic acid, bis(2-methylpropyl) ester',
    '7,9-di-tert-butyl-1-oxaspiro (4,5) deca-6,9-diene-2,8-dione':
        '7,9-di-tert-butyl-1-oxaspiro[4.5]deca-6,9-diene-2,8-dione',
    'Benzoic acid, 4-methyl-2-[(trimethylsilyl)oxy]-, trimethylsilyl ester':
        'Benzoic acid, 4-methyl-2-trimethylsilyloxy-, trimethylsilyl ester',
    'Octasiloxane, 1,1,3,3,5,5,7,7,9,9,11,11,13,13,15,15-hexadecamethyl-':
        'Octasiloxane, 1,1,3,3,5,5,7,7,9,9,11,11,13,13,15,15-hexadecamethyl',
    'Pentasiloxane, 1,1,3,3,5,5,7,7,9,9-decamethyl-':
        '1,1,3,3,5,5,7,7,9,9-decamethylPentasiloxane',
    'Oxirane, tetradecyl-': 'tetradecylOxirane',
    '2-Nonanol, 5-ethyl-': '5-ethyl-2-Nonanol',
    'Mome inositol': 'methyl inositol',
    '2-Octanol-2-D': '2-Octanol',
    '2-Hexadecen-1-ol, 3,7,11,15-tetramethyl-, [R-[R*,R*-(E)]]-':
        '2-Hexadecen-1-ol, 3,7,11,15-tetramethyl-',
}

# Names that already resolve as typed. They must be offered UNCHANGED and
# first, so a repair can never displace an exact match.
CLEAN = [
    'Aspirin',
    'Squalene',
    'Naphthalene',
    'Stigmasta-5,22-dien-3-ol',
    'Hexadecanoic acid, ethyl ester',
    'Silicic acid, diethyl bis(trimethylsilyl) ester',
    'Benzenamine, 2,5-dichloro-4-nitro-',
    '1-Methyl-3,5-dinitro-1H-[1,2,4]triazole',
    '2,4,6,8-Tetramethyl-2,4,6,8-tetraazabicyclo[3.3.0]octane-3,7-dione',
    'p-Cyanophenyl p-(2-propoxyethoxy)benzoate',
    '9-eicosene, (E)-',
    'Ammonium oxalate',
]


class NameRepairTests(unittest.TestCase):

    def test_every_failed_name_now_has_a_resolvable_candidate(self):
        for raw, wanted in REPAIRS.items():
            with self.subTest(raw=raw):
                offered = [text for text, _note in chem_names.candidates(raw)]
                self.assertIn(wanted, offered)

    def test_name_as_typed_is_always_tried_first(self):
        for raw in list(REPAIRS) + CLEAN:
            with self.subTest(raw=raw):
                self.assertEqual(chem_names.candidates(raw)[0][0], raw)

    def test_a_clean_name_costs_exactly_one_lookup(self):
        """What bounds the cost is that the name as typed is tried FIRST: the
        lookup stops there, so the fallbacks behind it are never requested.

        A CAS name written in inverted order or ending in a hyphen does offer
        fallbacks (drop the hyphen, uninvert), which is deliberate — those are
        the spellings that rescue the siloxanes and 'Oxirane, tetradecyl-'.
        A name needing neither offers nothing beyond itself.
        """
        plain = [n for n in CLEAN if not n.rstrip().endswith('-') and ',' not in n]
        self.assertTrue(plain, 'no plain names left to check')
        for name in plain:
            with self.subTest(name=name):
                self.assertEqual(len(chem_names.candidates(name)), 1)

    def test_empty_input_offers_nothing(self):
        for value in (None, '', '   '):
            self.assertEqual(chem_names.candidates(value), [])


class LossyRepairsAreDeclaredTests(unittest.TestCase):
    """A repair that changes which molecule is meant must say so, and one that
    does not must stay quiet — the note goes into the ligand's label."""

    def _note_for(self, raw, candidate):
        return dict((text, note) for text, note in chem_names.candidates(raw))[candidate]

    def test_isotope_removal_is_declared(self):
        note = self._note_for('2-Octanol-2-D', '2-Octanol')
        self.assertIn('isotope', note)

    def test_stereochemistry_removal_is_declared(self):
        note = self._note_for(
            '2-Hexadecen-1-ol, 3,7,11,15-tetramethyl-, [R-[R*,R*-(E)]]-',
            '2-Hexadecen-1-ol, 3,7,11,15-tetramethyl-')
        self.assertIn('stereochemistry', note)

    def test_alias_substitution_is_declared(self):
        self.assertIn('methyl inositol',
                      self._note_for('Mome inositol', 'methyl inositol'))

    def test_punctuation_repairs_are_not_declared(self):
        for raw, wanted in (('Octadecanoic- acid', 'Octadecanoic acid'),
                            ('Phenol, 2 4-bis (1,1-dimethylethyl)-',
                             'Phenol, 2,4-bis(1,1-dimethylethyl)-')):
            with self.subTest(raw=raw):
                self.assertIsNone(self._note_for(raw, wanted))

    def test_a_trailing_hyphen_is_not_called_an_isotope_label(self):
        """The isotope strip used to tidy a trailing hyphen and then claim it
        had removed a deuterium label from a name that never carried one."""
        for text, note in chem_names.candidates('Benzenamine, 2,5-dichloro-4-nitro-'):
            with self.subTest(candidate=text):
                self.assertIsNone(note)

    def test_only_molecule_changing_repairs_reach_the_label(self):
        self.assertEqual(
            chem_names.repair_notes('Octadecanoic- acid', 'Octadecanoic acid', None), '')
        self.assertIn('isotope', chem_names.repair_notes(
            '2-Octanol-2-D', '2-Octanol', 'isotope label removed'))
        self.assertEqual(chem_names.repair_notes('Aspirin', 'Aspirin', None), '')


class RepairsDoNotMangleRealNamesTests(unittest.TestCase):
    """The repairs run on every unresolved name, so they must not turn a real
    name into a different compound's name."""

    def test_a_bracketed_substituent_is_not_mistaken_for_a_stereo_block(self):
        # "…, bis(2-methylpropyl) ester" is bracketed and trailing just like a
        # stereo descriptor; dropping it would dock a different molecule.
        name = '1,2-benzenedicarboxylic acid, bis(2-methylpropyl) ester'
        for text, _note in chem_names.candidates(name):
            with self.subTest(candidate=text):
                self.assertIn('methylpropyl', text)

    def test_von_baeyer_brackets_already_correct_are_left_alone(self):
        name = '2,4,6,8-Tetramethyl-2,4,6,8-tetraazabicyclo[3.3.0]octane-3,7-dione'
        self.assertEqual([t for t, _ in chem_names.candidates(name)], [name])

    def test_candidate_count_stays_bounded(self):
        worst = 'Phenol, 2 4-bis (1,1-dimethylethyl)-'
        self.assertLessEqual(len(chem_names.candidates(worst)),
                             chem_names.MAX_CANDIDATES)


if __name__ == '__main__':
    unittest.main()
