import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import dispatch
import ligand_check

# The real paste that crashed the chat: 6 targets, then 68 GC-MS compound names
# (some cut off with an ellipsis, some wrapped over two lines, some repeated).
REAL_PASTE = """These are my targets I want you to dock them with follow
APP
PSEN2
PSEN1
BPTF
CAPNS2
CLSTN1
Name of the Compound my ligands

1. Propane, 1,1-diethoxy-2-methyl-
2. Decane
3. Undecane
4. 2-Propanol
5. 2,4,6,8-Tetraazabicyclo[3.3.0]octan-3-one
6. 2-Octanol-2-D
7. 1-Methyl-3,5-dinitro-1H-[1,2,4]triazole
8. Dodecane
9. Tetradecane
10. Sulfurous acid, isobutyl 2-pentyl ester
11. Ammonium oxalate (printed "Ammounium")
12. 2-Hexadecen-1-ol, 3,7,11,15-tetram…
13. 2-Nonanol, 5-ethyl-
14. 3,7,11,15-Tetramethyl-2-hexadecen-1-ol
15. Oxirane, tetradecyl-
16. Carbamic acid, 2,2,3,3-tetrafluo…
17. Hexadecanoic acid, ethyl ester
18. 2-Hexadecen-1-ol, 3,7,11,15-tetram…
19. 1,1,3,3,5,5,7,7,9,9,11,11,13,13,15,15-Hexa…
20. 2-Methyl-6-phenethylamino-tet…
21. Quinolin-6(7H)-one, 1,2,3,4,8,8a-hex…
22. Benzenamine, 2,5-dichloro-4-nitr…
23. 2,5-Dihydroxybenzyl alcohol 3…
24. p-Cyanophenyl p-(2-propoxyethoxy)benzoa…
25. Pentasiloxane, 1,1,3,3,5,5,7,7,9,9-de…
26. 1H-Imidazo[1,5-c]thiazole-5,7(6H,7aH)-dio…
27. Silicic acid, diethyl bis(trimethylsilyl) ester
28. Methyltris(trimethylsiloxy)silane
29. Benzoic acid, 4-methyl-2-trimethylsilyloxy-…
30. trans-4,4'-Dimethoxy-beta-methylchalcone
31. 2,3-dihydro-3,5-dihydroxy-6-methyl-4h-pyran-4-one
32. Naphthalene
33. 1-tetradecene
34. Dodecanoic acid
35. 9-eicosene, (E)-
36. Mome inositol
37. Pentadecanoic acid
38. 8-pentadecanone
39. n-nonadecanol-1
40. Octadecanoic- acid
41. 3-cyclopentylpropionic acid, 2-dimethylaminoethyl
42. ester
43. n-tetracosanol-1
44. Stigmasta-5,22-dien-3-ol
45. Stigmast-5-en-3-ol, (3.beta.)-
46. Heptadecane
47. Octadecane
48. Tetradecane
49. Pentadecane
50. Phenol, 2 4-bis (1,1-dimethylethyl)-
51. Eicosane
52. Hexadecane
53. Dodecanoic acid, 1 methylethyl ester
54. Tetradecanoic acid
55. 2-hexadecen-1-ol,
56. 3,7,11,15-tetramethyl-,[R-[R*, R*-( E)]]
57. 2-pentadecanone, 6,10,14-trimethyl-
58. 1,2-benzenedicarboxilic acid,
59. bis (2-methylpropyl) ester
60. Octadecanoic acid, methyl ester
61. 7,9-di-tert-butyl-1-oxaspiro (4,5)
62. deca-6,9-diene-2,8-dione
63. Octadecanoic acid
64. 2-methyloctacosane
65. Octadecanal
66. 1-heptacosanol
67. Squalene
68. Stigmasta-5,22-dien-3-ol
"""


class PastedLigandListTests(unittest.TestCase):
    def setUp(self):
        self.names, self.for_model, self.notes = dispatch.split_pasted_ligands(REAL_PASTE)

    def test_list_is_found_and_numbering_removed(self):
        self.assertIsNotNone(self.names)
        self.assertEqual(self.names[0], 'Propane, 1,1-diethoxy-2-methyl-')
        self.assertTrue(all(not n[0].isdigit() or '-' in n or ',' in n or n[1:2] != '.'
                            for n in self.names))
        self.assertNotIn('1. Propane', ' '.join(self.names))

    def test_cut_off_names_are_skipped_not_guessed(self):
        self.assertFalse(any(n.endswith('…') for n in self.names))
        self.assertFalse(any('tetram' in n and 'methyl' not in n for n in self.names))
        self.assertTrue(any('cut off' in n for n in self.notes))

    def test_wrapped_names_are_rejoined(self):
        self.assertIn('3-cyclopentylpropionic acid, 2-dimethylaminoethyl ester', self.names)
        self.assertIn('1,2-benzenedicarboxilic acid, bis (2-methylpropyl) ester', self.names)
        self.assertNotIn('ester', self.names)

    def test_repeats_dropped_once(self):
        low = [n.lower() for n in self.names]
        self.assertEqual(len(low), len(set(low)))
        self.assertEqual(low.count('tetradecane'), 1)

    def test_model_never_sees_the_names_but_still_sees_the_targets(self):
        for t in ('APP', 'PSEN2', 'PSEN1', 'BPTF', 'CAPNS2', 'CLSTN1'):
            self.assertIn(t, self.for_model)
        self.assertNotIn('Squalene', self.for_model)
        self.assertNotIn('Decane', self.for_model)
        self.assertLess(len(self.for_model), 400)

    def test_downstream_splitter_keeps_each_name_as_one_ligand(self):
        # _resolve_ligands re-splits with split_ligand_names; the count must hold.
        again = ligand_check.split_ligand_names(self.names)
        self.assertEqual(len(again), len(self.names), set(again) ^ set(self.names))

    def test_short_or_headingless_messages_are_untouched(self):
        for msg in ('dock 1NFK with aspirin', 'dock APP with Decane\nUndecane\nDodecane',
                    'APP\nPSEN1\nPSEN2\nBPTF\nCAPNS2\nCLSTN1\nAAA\nBBB\nCCC\nDDD'):
            names, for_model, notes = dispatch.split_pasted_ligands(msg)
            self.assertIsNone(names)
            self.assertEqual(for_model, msg)
            self.assertEqual(notes, [])

    def test_pasted_assistant_reply_is_not_read_as_ligands(self):
        msg = REAL_PASTE + "✦ MUMO\nThe model replied, but not in a form I could read."
        names, _, _ = dispatch.split_pasted_ligands(msg)
        self.assertFalse(any('MUMO' in n or 'model replied' in n for n in names))


if __name__ == '__main__':
    unittest.main()
