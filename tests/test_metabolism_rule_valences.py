"""Predicted metabolites must be real molecules, not radicals.

Written on 2026-12-12, BEFORE the fix, from a defect found by worked example 2 of the tool paper:
Flux turned paracetamol into `[NH]c1ccc(O)cc1` (an aminyl radical, C6H6NO) where amide hydrolysis
gives 4-aminophenol (`Nc1ccc(O)cc1`, C6H7NO).

The cause is a class of mistake, not one typo. Six rules fix the hydrogen count on a mapped product
atom; that count is only correct for the substrate the rule's author had in mind, and the other
substrate class comes out one hydrogen short, which RDKit then represents as an unpaired electron.
Three rules were affected: amide hydrolysis (secondary amides), N-dealkylation (secondary amines) and
carbonyl reduction (aldehydes). Each works on the substrate class it was written for, which is why the
defect survived.

These tests pin both substrate classes for each rule, and assert over the whole rule set that no rule
may emit a radical from a closed-shell substrate.
"""
import unittest

from rdkit import Chem
from rdkit.Chem import AllChem

from src.agents import metabolism


def _rule(name):
    for rule in metabolism.ALL_RULES:
        if rule[0] == name:
            return rule[1]
    raise AssertionError(f'no rule named {name!r}')


def _products(name, smiles):
    """Canonical SMILES of every sanitised product of one rule on one substrate."""
    rxn = AllChem.ReactionFromSmarts(_rule(name))
    out = set()
    for tup in rxn.RunReactants((Chem.MolFromSmiles(smiles),)):
        for p in tup:
            try:
                Chem.SanitizeMol(p)
            except Exception:
                continue
            out.add(Chem.MolToSmiles(p))
    return out


def _radicals(smiles):
    mol = Chem.MolFromSmiles(smiles)
    return sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())


class RuleValences(unittest.TestCase):

    def test_amide_hydrolysis_of_a_secondary_amide_gives_a_primary_amine(self):
        # paracetamol -> 4-aminophenol + acetic acid
        self.assertIn('Nc1ccc(O)cc1', _products('Amide hydrolysis', 'CC(=O)Nc1ccc(O)cc1'))

    def test_amide_hydrolysis_of_a_tertiary_amide_still_gives_a_secondary_amine(self):
        self.assertIn('CNC', _products('Amide hydrolysis', 'CC(=O)N(C)C'))

    def test_n_dealkylation_of_a_secondary_amine_gives_a_primary_amine(self):
        # dimethylamine -> methylamine
        self.assertIn('CN', _products('N-dealkylation', 'CNC'))

    def test_n_dealkylation_of_a_tertiary_amine_still_gives_a_secondary_amine(self):
        self.assertIn('CNC', _products('N-dealkylation', 'CN(C)C'))

    def test_aldehyde_reduction_gives_a_primary_alcohol(self):
        # propanal -> propan-1-ol
        self.assertIn('CCCO', _products('Ketone or aldehyde reduction', 'CCC=O'))

    def test_ketone_reduction_still_gives_a_secondary_alcohol(self):
        self.assertIn('CC(C)O', _products('Ketone or aldehyde reduction', 'CC(=O)C'))

    def test_no_rule_turns_a_closed_shell_molecule_into_a_radical(self):
        """The general form of the defect, over every rule and a spread of substrates."""
        substrates = [
            'CC(=O)Nc1ccc(O)cc1',   # paracetamol: secondary amide, phenol, arene
            'CNC',                  # secondary amine
            'CN(C)C',               # tertiary amine
            'CCC=O',                # aldehyde
            'CC(=O)C',              # ketone
            'CCOC(C)=O',            # ester
            'CCO',                  # primary alcohol
            'c1ccccc1',             # benzene
            'CC(=O)N',              # primary amide
            'O=[N+]([O-])c1ccccc1',  # nitroarene
        ]
        offenders = []
        for name, _smarts, _score, _note, _phase in metabolism.ALL_RULES:
            for smi in substrates:
                for product in _products(name, smi):
                    if _radicals(product):
                        offenders.append(f'{name} on {smi} -> {product}')
        self.assertEqual(offenders, [], 'rules emitted radical products:\n  ' + '\n  '.join(offenders))


if __name__ == '__main__':
    unittest.main()
