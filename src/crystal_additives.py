"""Hetero groups in a PDB file that are not the bound drug.

One list shared by every code path that picks "the" ligand of a structure
(grid-box centring and native-redock validation). They used to keep separate
lists, so the box could be centred on the inhibitor while validation chose the
heme, or the reverse.
"""

NOT_LIGAND = frozenset({
    # water and common ions / buffer species
    "HOH", "WAT", "SOL", "DOD", "TIP", "CL", "NA", "K", "MG", "CA", "ZN", "MN",
    "FE", "FE2", "NI", "CU", "CD", "HG", "SO4", "PO4", "ACT", "FMT", "NO3",
    "SCN", "CO3", "NH4", "IOD", "BR",
    # crystallisation additives and buffers
    "GOL", "EDO", "PEG", "PGE", "P6G", "1PE", "PG4", "12P", "DMS", "BU1", "ACM",
    "TRS", "MES", "EPE", "CIT", "TAR", "MLI",
    # polyethylene glycols of other lengths, and pyrophosphate (protocol v1.7: 15P and POP were chosen as ligands)
    "15P", "PE3", "PE4", "PE5", "PE6", "PE7", "PE8", "PEU", "2PE", "PG0", "PG5", "PG6", "1PG", "P33",
    "PGO", "XPE", "POP", "PPI",
    # prosthetic groups are not co-crystal inhibitors
    "HEM", "HEA", "HEC",
    # glycans
    "NAG", "BMA", "MAN", "FUC", "GAL",
    # membrane lipids, fatty acids and detergents
    "CLR", "OLC", "OLA", "OLB", "PLM", "MYR", "STE", "BOG", "LMT", "DDM", "LDA",
})

# Coenzymes, nucleotides and their analogues. They are real ligands (a structure can be solved
# with only NAD in it), but when a structure also holds a drug-like group, the drug is the
# ligand: the cofactor is usually bigger, so "largest group" picked it (protocol v1.7: 9 of 20
# held-out complexes). Chosen from general knowledge of common coenzyme codes, not from a failure list.
COFACTORS = frozenset({
    "ATP", "ADP", "AMP", "ANP", "ACP", "APC", "AGS", "GTP", "GDP", "GMP", "GNP", "GCP", "GSP",
    "UTP", "UDP", "UMP", "UPG", "UD1", "CTP", "CDP", "CMP", "TTP", "TDP", "TMP",
    "NAD", "NAP", "NDP", "NAI", "NDC", "NAJ", "NMN", "FAD", "FMN", "COA", "ACO", "SAM", "SAH",
    "TPP", "PLP", "PMP", "A3P", "PAP",
})

MIN_LIGAND_ATOMS = 6


def pick_ligand_key(groups):
    """Key of the hetero group that is 'the' ligand, or None.

    groups maps (resname, chain, resnum) to a sized collection of its atoms. A non-cofactor group of
    at least MIN_LIGAND_ATOMS atoms wins (the largest of them); otherwise the largest group of any
    kind. Ties keep first-seen order, as max() does.
    """
    if not groups:
        return None
    drugs = {k: v for k, v in groups.items() if k[0] not in COFACTORS and len(v) >= MIN_LIGAND_ATOMS}
    pool = drugs or groups
    return max(pool.items(), key=lambda kv: len(kv[1]))[0]
