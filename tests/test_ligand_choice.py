"""Which hetero group counts as 'the ligand' when a structure holds a cofactor and a drug."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import crystal_additives as ca  # noqa: E402


def g(code, n, chain="A", num="1"):
    return (code, chain, num), ["x"] * n


class PickLigandKeyTests(unittest.TestCase):
    def test_drug_beats_larger_cofactor(self):
        groups = dict([g("NAP", 48), g("DDF", 32, num="2")])
        self.assertEqual(ca.pick_ligand_key(groups)[0], "DDF")

    def test_cofactor_alone_is_the_ligand(self):
        groups = dict([g("NAD", 44)])
        self.assertEqual(ca.pick_ligand_key(groups)[0], "NAD")

    def test_two_cofactors_pick_the_larger(self):
        groups = dict([g("NAD", 44), g("UPG", 37, num="2")])
        self.assertEqual(ca.pick_ligand_key(groups)[0], "NAD")

    def test_tiny_non_cofactor_does_not_beat_cofactor(self):
        groups = dict([g("XYZ", 4), g("ATP", 31, num="2")])
        self.assertEqual(ca.pick_ligand_key(groups)[0], "ATP")

    def test_larger_drug_still_wins_among_drugs(self):
        groups = dict([g("AAA", 20), g("BBB", 30, num="2"), g("NAP", 48, num="3")])
        self.assertEqual(ca.pick_ligand_key(groups)[0], "BBB")

    def test_long_peg_and_pyrophosphate_are_additives(self):
        for code in ("15P", "PE4", "POP"):
            self.assertIn(code, ca.NOT_LIGAND)

    def test_nothing_gives_none(self):
        self.assertIsNone(ca.pick_ligand_key({}))

    def test_additives_and_cofactors_do_not_overlap(self):
        self.assertFalse(ca.NOT_LIGAND & ca.COFACTORS)


class BothPathsAgreeTests(unittest.TestCase):
    PDB = (
        "HETATM{:5d}  C1  {} A{:4d}    {:8.3f}{:8.3f}{:8.3f}  1.00 10.00           C\n"
    )

    def _write(self):
        lines = []
        n = 1
        for code, num, count, x in (("NAP", 301, 12, 0.0), ("DRG", 302, 8, 30.0)):
            for i in range(count):
                lines.append(self.PDB.format(n, code, num, x + i, 0.0, 0.0))
                n += 1
        f = tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False)
        f.writelines(lines)
        f.close()
        return f.name

    def test_grid_box_centres_on_the_drug_not_the_cofactor(self):
        from agents.target_analyst import auto_grid_from_pdb
        center, _size, source = auto_grid_from_pdb(self._write())
        self.assertIn("'DRG'", source)
        self.assertGreater(center[0], 25.0)


if __name__ == "__main__":
    unittest.main()
