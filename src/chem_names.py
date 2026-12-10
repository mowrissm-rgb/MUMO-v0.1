"""
MUMO — Compound-name repair for structure lookup
Multi-Agent Drug Discovery & Development AI Platform
Author: Mowriss & Claude (research partner)

WHY THIS EXISTS
---------------
GC-MS peak tables and hand-typed CAS names arrive with punctuation that PubChem
is strict about, so a correctly-identified compound was reported as "I couldn't
find a structure". Measured against PubChem, every one of these failed as typed
and resolved after one deterministic repair:

    Phenol, 2 4-bis (1,1-dimethylethyl)-        missing locant comma
    Dodecanoic acid, 1 methylethyl ester        locant joined by space, not hyphen
    Octadecanoic- acid                          hyphen before a space
    1,2-benzenedicarboxilic acid, ...           "carboxilic"
    7,9-di-tert-butyl-1-oxaspiro (4,5) deca-... von Baeyer ring sizes as (4,5)
    Octasiloxane, ...-hexadecamethyl-           trailing hyphen
    Benzoic acid, ...-2-[(trimethylsilyl)oxy]-  bracketed substituent-oxy
    2-Hexadecen-1-ol, ..., [R-[R*,R*-(E)]]      CAS stereo-descriptor block
    2-Octanol-2-D                               isotope label

THE SAFETY RULE THIS MODULE KEEPS
---------------------------------
Every candidate it produces is looked up as an EXACT PubChem name, so a hit is
always a compound that genuinely bears that name. This module never guesses a
"nearest" compound — PubChem's autocomplete does, and it is wrong in exactly
the cases that matter: measured, it answered "2-Octanol, 2,6-dimethyl-" for
"2-Octanol-2-D" and "dipentyl ester" for a di(2-methylpropyl) ester. Silently
docking a different molecule is far worse than reporting "not found", so
autocomplete is not used here.

Two repairs do drop information, and they carry a `note` so the caller can put
the substitution in the ligand's label instead of claiming the compound the
user typed:
  * stereochemistry  — a CAS stereo-descriptor block is removed
  * isotope labelling — a deuterium/13-C label is removed
Both are chemically immaterial to docking (Vina scores neither), but the report
must still say which structure was actually used.
"""

import re

__all__ = ["candidates", "repair_notes"]

# A confirmed misspelling → its correct form. Only entries verified against
# PubChem belong here: a wrong "correction" would resolve the wrong compound.
# Keys are matched case-insensitively on word boundaries.
_MISSPELLINGS = {
    "carboxilic": "carboxylic",
    "benzenedicarboxilic": "benzenedicarboxylic",
    "ammounium": "ammonium",
    "dicarboxilic": "dicarboxylic",
    "propionicacid": "propionic acid",
}

# GC-MS library names that are not PubChem synonyms of anything. The value is
# a name PubChem does resolve to the SAME compound. Verified individually;
# this is a translation table, never a similarity guess.
_ALIASES = {
    "mome inositol": "methyl inositol",
}


def _collapse_space(name):
    return re.sub(r"\s+", " ", str(name or "")).strip()


def _strip_markdown(name):
    """Remove markdown emphasis a chat round-trip wrapped the name in.

    Only leading/trailing runs are touched. A single '*' is left alone: CAS
    stereo descriptors use it ("[R-[R*,R*-(E)]]") and it is part of the name.
    """
    return re.sub(r"^\*+|\*+$", "", str(name or "")).strip()


def _fix_misspellings(name):
    out = name
    for wrong, right in _MISSPELLINGS.items():
        out = re.sub(rf"\b{re.escape(wrong)}\b", right, out, flags=re.I)
    return out


def _hyphen_before_space(name):
    """'Octadecanoic- acid' → 'Octadecanoic acid'.

    Only a hyphen that sits between two lowercase letters across a space, so a
    genuine CAS tail ('…-tetramethyl-, [R…]') keeps its hyphen — there the
    character after the space is a comma or bracket, not a letter.
    """
    return re.sub(r"(?<=[a-z])-\s+(?=[a-z])", " ", name)


def _locant_commas(name):
    """'Phenol, 2 4-bis(…)' → 'Phenol, 2,4-bis(…)'.

    A run of numbers separated by spaces and followed by '-' or ',' is a locant
    list that lost its commas. The trailing delimiter is required so a real
    'C 60' or a stray measurement is left alone.
    """
    def join(match):
        return re.sub(r"\s+", ",", match.group(1))
    return re.sub(r"\b(\d+(?:\s+\d+)+)(?=\s*[-,])", join, name)


def _locant_hyphen(name):
    """'Dodecanoic acid, 1 methylethyl ester' → '…, 1-methylethyl ester'.

    A locant must attach to the substituent it numbers. Restricted to a
    lowercase word so 'ester 2 Propanol'-style text is untouched, and the digit
    may not itself follow a digit or a decimal point.
    """
    return re.sub(r"(?<![\d.])\b(\d+)\s+(?=[a-z])", r"\1-", name)


def _tighten_parens(name):
    """'bis (2-methylpropyl)' → 'bis(2-methylpropyl)'."""
    return re.sub(r"(?<=[a-z])\s+\(", "(", name)


def _von_baeyer(name):
    """'oxaspiro (4,5) deca-…' → 'oxaspiro[4.5]deca-…'.

    CAS prints von Baeyer ring sizes in square brackets with full stops; a
    peak table that lost that formatting writes them as (4,5) or (3,3,0).
    """
    def brackets(match):
        sizes = ".".join(part.strip() for part in match.group(2).split(","))
        return f"{match.group(1)}[{sizes}]"
    out = re.sub(r"(spiro|bicyclo|tricyclo)\s*\(\s*([\d\s,\.]+?)\s*\)\s*",
                 brackets, name, flags=re.I)
    return re.sub(r"\]\s+(?=[a-z])", "]", out)


def _greek_stereo(name):
    """'5 beta' / '5beta' / '(5beta)' → '(5.beta.)'.

    A hand-typed CAS name almost resolves but for this: measured,
    'cholan-24-oic acid,3,12-dioxo-,5 beta-' fails while
    'Cholan-24-oic acid, 3,12-dioxo-, (5.beta.)-' resolves.
    """
    return re.sub(r"\(?\b(\d+)\s*(alpha|beta|gamma|delta)\b\.?\)?",
                  r"(\1.\2.)", name, flags=re.I)


def _comma_space(name):
    """Put a space after a comma that ends a word, leaving locant lists alone.

    'acid,3,12-dioxo' → 'acid, 3,12-dioxo', while '3,12' keeps its comma tight
    because the character before it is a digit.
    """
    return re.sub(r"(?<=[^\d\s]),(?=\S)", ", ", name)


def _bracketed_oxy(name):
    """'2-[(trimethylsilyl)oxy]-' → '2-trimethylsilyloxy-'.

    The bracketed form is how CAS prints it and how a GC-MS report copies it;
    PubChem indexes the flattened spelling.
    """
    return re.sub(r"\[\(([A-Za-z0-9]+)\)oxy\]", r"\1oxy", name)


def _drop_trailing_hyphen(name):
    """'Octasiloxane, …-hexadecamethyl-' → '…-hexadecamethyl'."""
    return re.sub(r"-\s*$", "", name).strip()


# CAS prints the parent first and the substituents after a comma, ending in a
# hyphen ("Oxirane, tetradecyl-"). PubChem indexes the uninverted spelling
# ("tetradecyloxirane"). Purely a word-order change — the same name, so no note.
_INVERTED = re.compile(r"^([^,]+),\s*(.+?)-\s*$")


def _uninvert(name):
    """CAS inverted order → the substituent-first spelling, as a list.

    Both joins are offered because the right one depends on the parent: a
    parent beginning with a locant needs the hyphen ('5-ethyl-2-nonanol'),
    while a word parent must be joined directly — measured, PubChem has
    'decamethylpentasiloxane' but not 'decamethyl-pentasiloxane'.
    """
    match = _INVERTED.match(name)
    if not match:
        return []
    parent, qualifier = match.group(1).strip(), match.group(2).strip()
    if not parent or not qualifier or "," in parent:
        return []
    # A name still carrying its stereo block would uninvert into nonsense
    # ("…-tetramethyl-, [R-[R*,R*-(E)]]-2-Hexadecen-1-ol"). The block is
    # stripped first, and this runs again on the result.
    if _strip_stereo(name):
        return []
    if parent[:1].isdigit():
        return [f"{qualifier}-{parent}"]
    return [f"{qualifier}{parent}", f"{qualifier}-{parent}"]


# A CAS stereo-descriptor block written as a trailing, comma-separated
# qualifier: ", [R-[R*,R*-(E)]]-", ", (3.beta.)-", ", [S-(E)]-".
#
# Tested as a whole token rather than matched loosely, because a loose pattern
# also eats a real substituent — ", bis(2-methylpropyl)" is bracketed and
# trailing too, and dropping it would dock the wrong molecule. A stereo block
# may therefore contain ONLY stereo spelling: R/S/E/Z, locants, '*', and the
# greek prefixes CAS writes as '.beta.'.
_STEREO_BLOCK = re.compile(r"^[\[\(][RSEZ\d\s,\*\.\-\+\(\)\[\]]*[\]\)]-?$", re.I)
_GREEK_BLOCK = re.compile(
    r"^[\[\(][\d\s,\.\-]*(?:alpha|beta|gamma|delta)[\d\s,\.\-a-z]*[\]\)]-?$", re.I)
_BLOCK_START = re.compile(r",\s*(?=[\[\(])")

# An isotope label: "-2-D", "-d3", "-D5", "-13C2". Deuterium/13-C labelling is
# invisible to a docking score, so the unlabelled parent is the right structure
# to dock — provided the report says that is what happened.
_ISOTOPE_TAIL = re.compile(r"(?:[-,]\s*\d*\s*-?\s*[dD]\d*|[-,]\s*1[34][CN]\d*)\s*$")


def _strip_stereo(name):
    """The name without its trailing CAS stereo-descriptor block, or None.

    Returns the earliest cut whose whole tail is a stereo block, so
    "…-tetramethyl-, [R-[R*,R*-(E)]]-" loses the descriptor and keeps the
    parent, while a bracketed substituent is never mistaken for one.
    """
    for match in _BLOCK_START.finditer(name):
        tail = name[match.end():].strip()
        if _STEREO_BLOCK.match(tail) or _GREEK_BLOCK.match(tail):
            stripped = name[:match.start()].strip().rstrip(",").strip()
            if stripped and stripped != name:
                return stripped
    return None


def _strip_isotope(name):
    """The name without a trailing isotope label, or None if it carries none.

    The match is tested before any tidying, so a name that merely ends in a
    hyphen is NOT reported as having had an isotope label removed — that note
    goes in the ligand's label, and it has to be true.
    """
    if not _ISOTOPE_TAIL.search(name):
        return None
    stripped = _ISOTOPE_TAIL.sub("", name).strip().rstrip("-,").strip()
    return stripped if stripped and stripped != name else None


# Repairs that preserve the molecule. Order matters only for readability; every
# combination is tried, so a name needing two of them still resolves.
_LOSSLESS = (_strip_markdown, _fix_misspellings, _hyphen_before_space,
             _locant_commas, _locant_hyphen, _tighten_parens, _von_baeyer,
             _bracketed_oxy, _greek_stereo, _comma_space)

MAX_CANDIDATES = 16


def candidates(name):
    """Name spellings to try against PubChem, best first, as (text, note).

    `note` is None when the repair cannot change which molecule is meant, and
    a short phrase when it can ("deuterium label removed"), so the caller can
    record the substitution in the ligand's label.

    The name as typed is always first, so a clean name costs one lookup and a
    repair can never pre-empt an exact match.
    """
    base = _collapse_space(name)
    if not base:
        return []

    seen, out = set(), []

    def add(text, note=None):
        text = _collapse_space(text)
        if not text or text in seen or len(out) >= MAX_CANDIDATES:
            return
        seen.add(text)
        out.append((text, note))

    add(base)

    alias = _ALIASES.get(base.lower())
    if alias:
        add(alias, f"looked up as “{alias}”")

    # Each lossless repair alone, then all of them together — one typo and a
    # pile of them both resolve, without an exponential candidate list.
    cleaned = base
    for repair in _LOSSLESS:
        try:
            add(repair(base))
            cleaned = repair(cleaned)
        except re.error:
            continue
    add(cleaned)
    add(_drop_trailing_hyphen(cleaned))

    # CAS inverted order, on the raw name and on the repaired one.
    for source in (base, cleaned):
        for uninverted in _uninvert(source):
            add(uninverted)

    # Lossy repairs last: only reached when nothing above matched. Each is also
    # offered on top of the lossless cleanup, since a name usually needs both.
    for source in (base, cleaned):
        without_stereo = _strip_stereo(source)
        if without_stereo:
            note = "stereochemistry not specified in the database entry"
            add(without_stereo, note)
            add(_drop_trailing_hyphen(without_stereo), note)
            for uninverted in _uninvert(without_stereo):
                add(uninverted, note)
        without_isotope = _strip_isotope(source)
        if without_isotope:
            add(without_isotope,
                "isotope label removed; the unlabelled compound was docked")
    return out


def repair_notes(original, matched, note):
    """What to add to a ligand's label, or '' when nothing need be said.

    A punctuation repair resolves the very compound the user named — it only
    ever runs after the name as typed returned nothing, so there is no rival
    exact match it could have displaced — and annotating all 59 rows of a peak
    table with its own spelling would bury the results. So only a repair that
    can change which molecule is meant speaks up, which is exactly what `note`
    records.
    """
    if not matched or not note:
        return ""
    if _collapse_space(original) == _collapse_space(matched):
        return ""
    return note
