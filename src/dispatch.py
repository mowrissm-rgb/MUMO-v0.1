"""
MUMO — Action dispatch (pure logic, no Streamlit, no LLM)
Multi-Agent Drug Discovery & Development AI Platform
Author: Mowriss & Claude (research partner)

WHAT THIS FIXES
---------------
Two failures the chat brain had, both structural rather than promptable:

1. STALLING. The action was whatever the LLM put in one JSON field. When it was
   unsure it defaulted to "chat" and asked a clarifying question — so a user who
   had ALREADY given the target and the ligand got asked for them again, reworded
   each time, and the run never started. A prompt can reduce that; it cannot
   remove it, because nothing downstream ever checked "do we actually have
   everything needed?" This module makes that a deterministic check the model
   cannot talk itself out of.

2. ONE TASK PER MESSAGE. "dock 1NFK with luteolin and then run ADME on it" is a
   single request with two steps, but `action` was one string, so the second
   step was silently dropped. Actions are a PLAN (an ordered list) here.

WHY IT LIVES IN ITS OWN MODULE
------------------------------
Everything here is pure: strings in, decisions out. No Streamlit, no network, no
native libraries. That means the intelligence is unit-testable on a laptop,
which matters in an app whose failures have all been unreproducible crashes in
native code. The Streamlit layer stays a thin caller.

THE CENTRAL RULE
----------------
Never ask for something you already have. If the slots an action needs are
present and the user asked for that action, run it — regardless of what the
model decided. Asking is only allowed when something is genuinely missing.
"""

import json
import re


# ── reading the model's JSON reply ───────────────────────────────────────────
# The chat model echoes the user's targets and ligands back inside its JSON. A
# long pasted list (dozens of compound names) needs more output tokens than the
# fixed 900 the chat used to allow; the reply was cut off before its closing
# brace, the old `re.search(...).group(0)` hit None and the user saw a raw
# "AttributeError: 'NoneType' object has no attribute 'group'".

class ModelReplyError(ValueError):
    """The model's reply could not be read; the message says why, in plain words."""


def reply_token_budget(user_msg, floor=900, ceiling=4096):
    """Output-token budget for the chat turn, scaled to how much the user pasted.

    The reply repeats the user's lists, so it grows with the message. Names full
    of digits and punctuation tokenise badly (~2 chars/token) and JSON quoting
    adds more, hence the generous 0.8 tokens per input character.
    """
    return max(floor, min(ceiling, int(len(user_msg or "") * 0.8) + 700))


def extract_model_json(raw):
    """Return the model's JSON reply as a dict, or raise ModelReplyError.

    Deliberately does NOT repair a truncated object: guessing the missing tail
    would silently drop part of the user's ligand list, which is worse than
    asking them to resend it in smaller batches.
    """
    text = raw or ""
    start = text.find("{")
    if start < 0:
        raise ModelReplyError("the model's reply contained no JSON object")
    end = text.rfind("}")
    if end <= start:
        raise ModelReplyError(
            "the model's reply was cut off before it finished (output length "
            "limit) — usually a very long list of targets or ligands")
    try:
        data = json.loads(text[start:end + 1])
    except json.JSONDecodeError as e:
        raise ModelReplyError(f"the model's reply was not valid JSON ({e.msg})")
    if not isinstance(data, dict):
        raise ModelReplyError("the model's reply was JSON but not an object")
    return data


# ── long pasted ligand lists ─────────────────────────────────────────────────
# A pasted list of dozens of compound names should not travel through the chat
# model at all: it is asked to echo every name back inside JSON, which is slow,
# can exceed its output budget, and risks a name being altered on the way. The
# list is read here, deterministically, and the model only sees a short note.

_LIST_HEADING = re.compile(r"ligands?|compounds?", re.I)
_LIST_NUMBER = re.compile(r"^\s*\(?\d{1,3}[.)]\s+")
_TRUNCATED_NAME = re.compile(r"(\u2026|\.\.\.)\s*$")
# A line that is only one of these is the tail of the name on the line above
# (a pasted table wraps "...aminoethyl" / "ester" onto two rows).
_NAME_TAIL_WORDS = {"ester", "acid", "ether", "amide", "alcohol"}

# A von Baeyer ring name wrapped mid-name: "7,9-di-tert-butyl-1-oxaspiro (4,5)"
# on one row and "deca-6,9-diene-2,8-dione" on the next. Deliberately narrow \u2014
# it keys on the ring-size bracket the first row ENDS with, because plenty of
# real names legitimately start lowercase ("n-nonadecanol-1", "p-Cyanophenyl",
# "trans-4,4'-Dimethoxy\u2026") and must not be glued onto the row above.
_RING_WRAP = re.compile(r"(?:spiro|bicyclo|tricyclo)\s*[\(\[][\d\s,\.]+[\)\]]\s*$", re.I)

# A trailing line that is the user's instruction, not a compound: "dock them
# now", "run them all". Read as a ligand, one of these became "I couldn't find
# a structure for dock them now in PubChem".
#
# The word boundary after each verb is what makes this safe on a peak table:
# "dodecane", "gossypol", "showdomycin" and "sendanin" all continue the word,
# so none of them matches. Only applied to the last few lines, and only to
# lines of two or more words, so a one-word compound can never be dropped.
_INSTRUCTION_LINE = re.compile(
    r"^(?:ok(?:ay)?|now|and|so|please|pls|kindly|then|just)?[\s,]*"
    r"(?:dock|run|screen|analy[sz]e|calculate|predict|generate|make|give|show|"
    r"send|do|go|start|proceed|continue|use|report|list)\b",
    re.I)
_MAX_TRAILING_INSTRUCTIONS = 3


def split_pasted_ligands(msg, min_items=8):
    """Read a long pasted ligand list out of a message.

    Returns (names, msg_for_model, notes). `names` is None when the message has
    no such list (fewer than `min_items` lines under a heading that mentions
    ligands/compounds), in which case nothing changes.

    - numbering ("12. ") is stripped, and a name wrapped over two lines is
      rejoined;
    - names cut off with an ellipsis are SKIPPED and reported: resolving half a
      name by fuzzy search could dock a different molecule than the one meant;
    - exact repeats (case-insensitive) are dropped and reported.
    `msg_for_model` is everything up to and including the heading plus a short
    note, so the model still sees the targets and the instruction.
    """
    lines = (msg or "").splitlines()
    start = None
    for i in range(len(lines) - 1, -1, -1):
        line = lines[i].strip()
        if line and len(line) < 80 and _LIST_HEADING.search(line):
            body = [l for l in lines[i + 1:] if l.strip()]
            if len(body) >= min_items:
                start = i
                break
    if start is None:
        return None, msg, []

    raw_items = []
    for line in lines[start + 1:]:
        line = line.strip()
        if not line:
            continue
        if line.startswith("\u2726"):          # an assistant reply pasted back in
            break
        line = _LIST_NUMBER.sub("", line).strip()
        # Only a trailing COMMA marks a wrapped name. A trailing hyphen does not:
        # CAS-style names legitimately end in one ("Propane, 1,1-diethoxy-2-methyl-").
        if raw_items and (raw_items[-1].endswith(",")
                          or line.lower() in _NAME_TAIL_WORDS
                          or (_RING_WRAP.search(raw_items[-1]) and line[:1].islower())):
            raw_items[-1] = raw_items[-1] + " " + line
        else:
            raw_items.append(line)

    # Drop the user's own closing instruction ("dock them now"), which sits
    # after the list and is not a compound. Only from the end, so a real name
    # in the body of the list is untouchable.
    dropped_instructions = []
    while (raw_items and len(dropped_instructions) < _MAX_TRAILING_INSTRUCTIONS
           and len(raw_items[-1].split()) >= 2
           and _INSTRUCTION_LINE.match(raw_items[-1])):
        dropped_instructions.append(raw_items.pop())

    names, seen, cut, dupes = [], set(), [], 0
    for item in raw_items:
        if _TRUNCATED_NAME.search(item):
            cut.append(item)
            continue
        key = re.sub(r"\s+", " ", item).lower()
        if key in seen:
            dupes += 1
            continue
        seen.add(key)
        names.append(item)
    if len(names) < min_items:
        return None, msg, []
    from ligand_check import PreSplitName
    names = [PreSplitName(n) for n in names]

    notes = [f"Read **{len(names)} ligand names** from your list."]
    if cut:
        notes.append(f"Skipped **{len(cut)}** whose names were cut off with \u201c\u2026\u201d in the paste "
                     "(paste the full names or SMILES to include them): "
                     + "; ".join(c[:40] for c in cut[:8]) + ("; \u2026" if len(cut) > 8 else ""))
    if dupes:
        notes.append(f"Dropped **{dupes}** exact repeat(s).")
    msg_for_model = "\n".join(lines[:start + 1]) + (
        f"\n[{len(names)} ligand names were pasted here. They are handled "
        "separately: do not repeat them, set \"ligand\" to null.]")
    # The closing instruction is what the user actually asked for, so it goes
    # back to the model even though it is kept out of the ligand list.
    for instruction in reversed(dropped_instructions):
        msg_for_model += "\n" + instruction
    return names, msg_for_model, notes


# What each action needs before it can run. A tuple of alternatives means "any
# one of these is enough" — docking works from an explicit target OR a disease
# it can derive the target from.
ACTION_SLOTS = {
    "dock":    (("target", "disease"),),
    "analyze": (("ligand",),),
    "qm":      (("ligand",),),      # orbitals are a property of the molecule alone
    "metabolism": (("ligand",),),
    "ramachandran": (("target",),),
    "string":  (("target",),),
    "blast":   (("target",),),
}

REAL_ACTIONS = tuple(ACTION_SLOTS)

# Keywords that name an action in the USER's own words. Ordered matching on
# position is what lets "dock X and then run ADME" produce [dock, analyze]
# rather than a single guess.
ACTION_CUES = {
    # Bare "validat*" counts: nothing else in MUMO's action set claims that
    # word, and "validate 1NFK" plainly means "check this structure". Over-
    # triggering is cheap here — it is a read-only geometry check that needs a
    # target it already has — whereas missing it strands an obvious request.
    "ramachandran": (r"\b(?:run|use|ask|start|launch)\s+(?:the\s+)?atlas\b", r"ramachandran", r"\bbackbone geometry\b",
                     r"\bphi[/ -]?psi\b", r"\btorsion angle", r"\bvalidat",
                     r"\bstructure quality\b", r"\bstereochemistr",
                     r"\bbackbone quality\b"),
    # HOMO/LUMO is matched BEFORE "analyze": the two overlap in phrasing
    # ("electronic properties" of a candidate), and routing an orbital request
    # to the ADMET screen answers a different question. "lomo" is included
    # deliberately - that is how it gets typed in practice.
    "qm": (r"\b(?:run|use|ask|start|launch)\s+(?:the\s+)?orbit\b", r"\bhomo\b", r"\blumo\b", r"\blomo\b", r"homo[\s\-/]*l[uo]mo",
           r"\bfrontier orbital", r"\borbital energ", r"\bband gap\b",
           r"\benergy gap\b", r"\belectronic propert", r"\bmolecular orbital"),
    "metabolism": (r"\b(?:run|use|ask|start|launch)\s+(?:the\s+)?flux\b", r"\bmetaboli", r"\bmetabolite", r"\bbiotransform",
                   r"\bphase (i|ii|1|2)\b", r"\bglucuronid",
                   r"\bfirst[- ]pass\b", r"\bconjugat"),
    "analyze": (r"\b(?:run|use|ask|start|launch)\s+(?:the\s+)?fate\b", r"\badmet?\b", r"\bdrug-?likeness\b", r"\btoxicity\b", r"\btoxic\b",
                r"\bpharmacokinetic", r"\babsorption\b", r"\bbioavailab",
                r"\blipinski\b", r"\bherg\b", r"\bames\b"),
    "blast":   (r"\b(?:run|use|ask|start|launch)\s+(?:the\s+)?helix\b", r"\bblast\b", r"\bsequence similar", r"\bhomolog", r"\bsimilar protein"),
    "string":  (r"\b(?:run|use|ask|start|launch)\s+(?:the\s+)?nexus\b", r"\bstring\b", r"\binteraction network\b", r"\bppi\b",
                r"\bfunctional partner", r"\bprotein[-–\s]protein\b", r"\bpathway network\b"),
    "dock":    (r"\b(?:run|use|ask|start|launch)\s+(?:the\s+)?pose\b", r"\bdock\b", r"\bdocking\b", r"\bbinding affinity\b", r"\bbind to\b",
                r"\bsimulat"),
}

# Workflow names are cues only after an explicit "run/use/ask/...", so "pose" and "helix" as
# ordinary words never trigger. "run Flux and Orbit on X" names two workflows after one verb;
# the second has no verb of its own, so a chain of names after one verb is recognised too and
# is positioned at its own name (which keeps the order the user gave).
_NAME_TO_ACTION = {"pose": "dock", "fate": "analyze", "orbit": "qm", "flux": "metabolism",
                   "atlas": "ramachandran", "nexus": "string", "helix": "blast"}
_NAMES = "|".join(_NAME_TO_ACTION)
_NAME_SEP = r"\s*(?:,|&|and|then|plus)\s*(?:the\s+)?"
for _name, _action in _NAME_TO_ACTION.items():
    ACTION_CUES[_action] = ACTION_CUES[_action] + (
        rf"\b(?:run|use|ask|start|launch)\s+(?:the\s+)?(?:(?:{_NAMES}){_NAME_SEP})+(?P<name>{_name})\b",)

# "do not dock anything yet" contains a cue and a verb but asks for nothing. A negation shortly
# before the cue cancels it.
_NEGATION = re.compile(r"\b(?:do not|don't|dont|never|no need to|not going to|cancel|stop|skip|avoid|"
                       r"hold off(?: on)?|without)\b[^.;,]{0,30}$")


def _negated(low, pos):
    return bool(_NEGATION.search(low[:pos]))

# An imperative somewhere in the message is what separates "dock CFTR with
# aspirin" from "what is docking?". Without one, an action keyword is a topic,
# not a request.
RUN_VERBS = (r"\bdock\b", r"\brun\b", r"\banaly[sz]e\b", r"\bpredict\b", r"\bcheck\b",
             r"\bperform\b", r"\bdo\b", r"\bstart\b", r"\bcalculate\b", r"\bcompute\b",
             r"\bcompare\b", r"\bscreen\b", r"\btest\b", r"\bgo ahead\b", r"\bproceed\b",
             # requests are just as often phrased as "build/show me/get" as
             # "run"; without these, "build the interaction network for CFTR"
             # reads as having no imperative at all and silently stalls
             r"\bbuild\b", r"\bshow\b", r"\bgenerate\b", r"\bmake\b", r"\bget\b",
             r"\bgive\b", r"\bfind\b", r"\bfetch\b", r"\bmap\b", r"\bsearch\b",
             r"\bplot\b", r"\bdraw\b", r"\bneed\b", r"\bwant\b",
             r"\bvalidat", r"\bverify\b", r"\bassess\b", r"\bevaluate\b",
             # Some action NAMES are themselves imperatives — "dock CFTR" was
             # already handled because "dock" is above, but "blast CFTR" and
             # "ramachandran 1NFK" stalled: real requests with no other verb
             # in them. (Pre-existing gap for blast, found while adding
             # ramachandran.)
             r"\bblast\b", r"\bramachandran\b",
             # "lupeol, aspirin homo lumo for these 3" carries none of the verbs
             # above yet is plainly a request; the orbital terms are specific
             # enough to serve as their own imperative.
             r"\bhomo\b", r"\blumo\b", r"\blomo\b")

# Bare confirmations: the user is not naming an action, they are saying "yes, the
# thing we were just discussing". These are the replies that used to stall.
CONFIRMATIONS = (r"^\s*(yes|yep|yeah|yup|ok|okay|sure|please|go|go ahead|do it|run it|"
                 r"run|proceed|continue|start|carry on|of course|correct|right)\b[\s.!]*$")

QUESTION_STARTS = ("what", "what's", "whats", "how", "why", "when", "which", "who",
                   "is", "are", "was", "were", "can", "could", "should", "would",
                   "does", "do i", "did", "explain", "tell me", "teach", "define",
                   "describe", "meaning of")


def _norm(text):
    return re.sub(r"\s+", " ", str(text or "")).strip()


def looks_like_question(text):
    """True if the message reads as a question or a request to be taught.

    This is the guard that keeps MUMO's teaching mode intact: "what is docking?"
    contains the word 'dock', and without this check the deterministic promoter
    would helpfully start a docking run instead of answering.
    """
    s = _norm(text).lower()
    if not s:
        return False
    if s.endswith("?"):
        return True
    return any(s.startswith(w + " ") or s == w for w in QUESTION_STARTS)


def is_confirmation(text):
    """True for a bare 'yes' / 'go ahead' / 'run it' with nothing else in it."""
    return bool(re.match(CONFIRMATIONS, _norm(text).lower()))


def missing_slots(action, convo):
    """Which required slots are absent for `action`. Empty list means ready."""
    convo = convo or {}
    gaps = []
    for group in ACTION_SLOTS.get(action, ()):
        if not any(convo.get(s) for s in group):
            gaps.append(" or ".join(group))
    return gaps


def is_ready(action, convo):
    """Can this action run right now with what we already know?"""
    return action in ACTION_SLOTS and not missing_slots(action, convo)


def requested_actions(text):
    """The actions the USER named, in the order they named them.

    Ordering by first mention is what makes multi-step requests work: in "dock
    1NFK with luteolin and then run the ADME prediction", 'dock' appears before
    'ADME', so the plan comes out [dock, analyze] without needing to parse
    "then" or trust the model to preserve sequence.

    Returns [] for questions and for messages with no imperative, so discussing
    a technique is never mistaken for asking to run it.
    """
    s = _norm(text)
    if not s or looks_like_question(s):
        return []
    low = s.lower()
    if not any(re.search(v, low) for v in RUN_VERBS):
        return []
    hits = []
    for action, patterns in ACTION_CUES.items():
        found = [m for p in patterns for m in [re.search(p, low)] if m]
        if not found:
            continue
        pos = min(m.start("name") if "name" in m.groupdict() else m.start() for m in found)
        if _negated(low, pos):
            continue
        hits.append((pos, action))
    return [a for _, a in sorted(hits)]


def plan(data, convo, user_msg, asked_last_turn=False, pending_actions=None):
    """Decide what to actually run this turn.

    `data` is the model's parsed JSON. Returns an ordered, de-duplicated list of
    ready-to-run actions — empty means "just reply".

    The model is trusted first, because it sees conversational nuance this
    module cannot. It is OVERRIDDEN in exactly two situations, both of which are
    the stall the user reported:

      * it chose to chat while the user plainly asked to run something we have
        everything for, and
      * it asked a clarifying question when nothing is actually missing —
        especially right after already asking one, which is the reworded-
        re-ask loop.

    Actions whose slots are missing are dropped, so a plan never contains a step
    that would immediately fail; the caller asks for the gap instead.
    """
    convo = convo or {}
    model = _model_actions(data)
    user = requested_actions(user_msg)

    # A bare "yes / go ahead" carries no action of its own: it authorises
    # whatever the conversation has been building toward.
    if not user and is_confirmation(user_msg):
        return [a for a in _dedupe(pending_actions or []) if is_ready(a, convo)]

    if user:
        return [a for a in _dedupe(user) if is_ready(a, convo)]

    if model:
        chosen = model
        # The user asked for more steps than the model planned — it dropped the
        # tail of a multi-part request. Keep the user's order, append the rest.
        if len(user) > len(chosen):
            chosen = _merge(user, chosen)
    elif user and (not looks_like_question(user_msg) or asked_last_turn):
        chosen = user                      # the model stalled; the user did not
    else:
        chosen = []

    return [a for a in _dedupe(chosen) if is_ready(a, convo)]


def model_actions(data):
    """The real actions the model committed to this turn (public wrapper)."""
    return _model_actions(data)


def _model_actions(data):
    """Normalise the model's output to a list of real actions.

    Accepts the new "actions" array and the older single "action" string, so a
    model reply in either shape keeps working.
    """
    data = data or {}
    raw = data.get("actions")
    if isinstance(raw, str):
        raw = [raw]
    if not isinstance(raw, (list, tuple)):
        raw = []
    if not raw and data.get("action"):
        raw = [data["action"]]
    return [a for a in (str(x).strip().lower() for x in raw) if a in REAL_ACTIONS]


def _merge(primary, secondary):
    """Everything from both, in `primary`'s order, extras appended."""
    out = list(primary)
    out.extend(a for a in secondary if a not in out)
    return out


def _dedupe(seq):
    seen, out = set(), []
    for a in seq:
        if a not in seen:
            seen.add(a)
            out.append(a)
    return out


# Phrases that mean "drop what you have", not "here is a new value". Without
# these a slot can only ever be overwritten, never removed.
_CLEAR_RE = {
    "ligand": (r"\b(forget|drop|remove|clear|ignore|without)\b[^.]{0,30}\b(ligand|compound|molecule|drug)s?\b",
               r"\b(no|any|whatever)\s+(specific\s+)?(ligand|compound|molecule|drug)s?\b",
               r"\b(scout|find|suggest|pick|choose)\b[^.]{0,24}\b(ligand|compound|molecule|drug|candidate)s?\b",
               r"\bnew (ligand|compound|molecule|drug)s?\b"),
    "target":  (r"\b(forget|drop|remove|clear|ignore)\b[^.]{0,30}\b(target|protein|gene)s?\b",
                r"\bdifferent (target|protein|gene)\b"),
    "disease": (r"\b(forget|drop|remove|clear|ignore)\b[^.]{0,30}\bdisease\b",),
}


def slots_to_clear(text):
    """Slots the user is asking to ABANDON in this message.

    Merging was previously `if value: slot = value`, so a slot could be
    overwritten but never emptied — "forget the ligand, just scout candidates"
    left the old ligand in place and docked it anyway. A model returning null
    is ambiguous (it usually just means "not mentioned this turn"), so the
    intent has to be read from the user's own words instead.
    """
    s = _norm(text).lower()
    if not s:
        return set()
    return {slot for slot, pats in _CLEAR_RE.items()
            if any(re.search(p, s) for p in pats)}


# References to a previous result rather than a named molecule.
_BEST_HIT_RE = (r"\b(the )?(best|top|strongest|highest|first|winning|leading)\b"
                r"[^.]{0,20}\b(hit|ligand|compound|molecule|result|one|binder|pose)\b",
                r"\bthat (ligand|compound|molecule|one|hit)\b",
                r"\bit\b")

_ALL_HITS_RE = (r"\b(all|each|every)\b[^.]{0,20}\b(hit|ligand|compound|molecule|result)s?\b",
                r"\ball of (them|those)\b")


def references_result(text):
    """How the message refers back to the last results, if at all.

    Returns "best", "all", or None. This is what makes "run ADMET on the top
    hit" work: without it the follow-up has no ligand, because the winner's
    name only ever existed inside the results table.

    'it' counts as a best-hit reference deliberately — after a docking run
    "run ADMET on it" is overwhelmingly about the hit, and the caller only
    consults this when a ligand is otherwise missing.
    """
    s = _norm(text).lower()
    if not s:
        return None
    if any(re.search(p, s) for p in _ALL_HITS_RE):
        return "all"
    if any(re.search(p, s) for p in _BEST_HIT_RE):
        return "best"
    return None


def resolve_from_results(text, rows, limit=8):
    """Turn a back-reference into real ligand name(s) from the results table.

    `rows` is the results table, already sorted best-first. Returns a ligand
    value shaped the way the convo slot expects (a string for one, a list for
    several), or None when the message isn't referring back or there is
    nothing to refer to.
    """
    ref = references_result(text)
    if not ref or not rows:
        return None
    names = [r.get("Ligand") for r in rows if r.get("Ligand")]
    if not names:
        return None
    return names[0] if ref == "best" else names[:limit]


def next_step(kind, top_ligand=None, target=None, already_done=()):
    """The obvious thing to offer after a run finishes.

    MUMO is for people new to this workflow, so going silent after a result
    leaves them guessing what is even possible next. One concrete, clickable-
    sounding suggestion naming the actual molecule beats a generic menu — and
    it is a suggestion, never an action taken on their behalf.

    Returns a sentence, or "" when there is nothing worth suggesting.
    """
    done = set(already_done or ())
    if kind == "docking" and "analyze" not in done and top_ligand:
        return (f"Next, I can run the ADMET and drug-likeness profile for "
                f"**{top_ligand}** — say the word and I'll do it.")
    if kind == "admet" and "dock" not in done and top_ligand:
        return (f"If you want to see how **{top_ligand}** actually binds, give me a "
                f"target and I'll dock it.")
    if kind == "metabolism" and "analyze" not in done and top_ligand:
        return (f"I can also run the full ADMET profile for **{top_ligand}** — "
                f"metabolism is one part of that picture.")
    if kind == "admet" and "metabolism" not in done and top_ligand:
        pass
    if kind == "ramachandran" and "dock" not in done and target:
        return (f"If **{target}**'s geometry looks acceptable, I can dock ligands "
                f"against it — just name them.")
    if kind == "string" and "blast" not in done and target:
        return (f"I can also run a BLAST search on **{target}** to find related "
                f"proteins across species.")
    if kind == "blast" and "string" not in done and target:
        return (f"I can also map **{target}**'s interaction network to see which "
                f"proteins it works with.")
    return ""


# Things users reasonably ask for that MUMO genuinely cannot do right now.
# Saying so plainly is a feature: the alternative is the model inventing a
# capability, promising a run, and leaving the user waiting for output that was
# never going to arrive.
UNSUPPORTED = (
    (("molecular dynamics", "md simulation", "run md", "gromacs", "amber",
      "trajectory", "nanosecond", "ns simulation", "mm-gbsa", "mmgbsa",
      "free energy perturbation", "fep"),
     "Full molecular-dynamics simulation isn't available yet. Real trajectory MD "
     "needs a GPU — on this free CPU tier a meaningful run would take hours, so it "
     "is deliberately switched off rather than left to time out. Docking, pose "
     "clustering and consensus rescoring all still run."),
    (("quantum", "dft", "qm/mm", "ab initio", "gaussian"),
     "Quantum-mechanical calculations (DFT, QM/MM) aren't part of MUMO — it is a "
     "docking and cheminformatics platform."),
    # NB: "crystal structure" alone is NOT a cue — "dock against the crystal
    # structure of CFTR" is an ordinary, supported request. Only DETERMINING
    # one is out of scope, so the verb has to be present.
    (("crystallograph", "solve the structure", "solve the crystal",
      "determine the structure", "cryo-em", "x-ray structure determination"),
     "MUMO can't determine experimental structures. It uses existing ones from the "
     "PDB, or AlphaFold models when no experimental structure exists."),
    # "synthesis" alone is ordinary biology ("protein synthesis"); only chemistry asks count.
    (("synthesize", "synthesise", "synthesis route", "synthesis plan", "retrosynthesis",
      "how to make", "synthetic route"),
     "Synthesis planning and retrosynthesis aren't supported. MUMO can tell you a "
     "compound's synthetic accessibility score, but not how to make it."),
    (("clinical trial", "in vivo", "animal study", "patient"),
     "MUMO is an in-silico tool — it can't run or interpret clinical or in-vivo "
     "studies. Everything it reports is a computational prediction."),
)


# "md" is too short for substring matching (it hits "admet", "amd", …) and a
# simulation length is a giveaway on its own — "do a 100 ns run" is asking for
# molecular dynamics whether or not the letters MD appear.
_MD_RE = (r"\bmd\b(?=[^.]{0,24}\b(run|simulat|traject|production|equilibrat)\b)",
          r"\b(run|do|perform|start)\b[^.]{0,24}\bmd\b",
          r"\b\d+\s*(ns|ps|μs|us|microsecond|nanosecond)\b")


def unsupported_request(text):
    """A plain explanation if the user asked for something MUMO cannot do.

    Returns the explanation, or "" when the request is in scope.
    """
    s = _norm(text).lower()
    if not s:
        return ""
    if any(re.search(p, s) for p in _MD_RE):
        return UNSUPPORTED[0][1]
    for cues, message in UNSUPPORTED:
        # a cue must start a word: "amber" must not match "chamber"
        if any(re.search(r"\b" + re.escape(cue), s) for cue in cues):
            return message
    return ""


# Asking to SEE results already computed — show / open / reload them, find the
# report, the 2D or 3D images, or the Word document. These must be answered from
# what the app actually holds, never by the model: it has no way to open the
# panel or rebuild a report, and asked to, it claimed it had ("I've re-loaded
# the docking results, you should now see them in the right-hand panel") while
# the panel stayed empty, and wrote a 354-row table of invented affinities.
_SHOW_VERB = (r"\b(show|give|get|send|open|display|bring|fetch|retrieve|"
              r"re-?load|reload|refresh|re-?run the report|download)\b")
_SHOW_OBJECT = (r"\b(results?|report|table|panel|csv|docx?|word (?:doc|document|file)|"
                r"2-?d|3-?d|image|images|picture|pictures|diagram|diagrams|write-?up|pose)\b")
_MISSING_PANEL = (r"\b(can'?t|cannot|unable to|not able to|don'?t|do not)\b[^.]{0,30}"
                  r"\b(see|find|view|open|access)\b|\bwhere (?:is|are|can i find)\b")
# An explanation request stays with the model: it can read real numbers and
# teach from them, which is a different question from "put them on screen".
_EXPLAIN_VERB = (r"\b(explain|interpret|what do(?:es)? (?:this|these|that)|"
                 r"meaning|means|why is|is (?:this|that) (?:good|bad|strong|weak)|"
                 r"which (?:ligand|one|target) is|compare|summari[sz]e)\b")


# The header of a RESULTS table: it names the things docked (a ligand/target
# column) AND a measured quantity (affinity/score). Both are required, so a
# teaching table like "| Score | Meaning |" is left alone — only a table that
# presents per-compound results is caught.
_RESULT_SUBJECT = re.compile(r"ligand|compound|molecule|target|gene|protein", re.I)
_RESULT_MEASURE = re.compile(r"affinit|kcal|score|Δ\s*g|delta\s*g|binding|rmsd|"
                             r"interaction", re.I)


def strip_invented_results(reply):
    """Remove any per-compound results table the model wrote.

    Returns (reply, removed). Docking numbers come from the pipeline and are
    shown in the results panel; a table the model composes looks identical to a
    real one and cannot be trusted. Measured: asked for "the full report", the
    model produced a 354-row table of affinities it had invented, including
    scores for a target whose structure had failed to prepare, and a reader had
    no way to tell it apart from output.

    Only the table is removed. Surrounding prose is kept, because an
    explanation of real results is the model's job.
    """
    text = str(reply or "")
    if "|" not in text:
        return text, False
    lines = text.split("\n")
    keep, removed, index = [], False, 0
    while index < len(lines):
        if lines[index].count("|") >= 2:
            end = index
            while end < len(lines) and lines[end].count("|") >= 2:
                end += 1
            header = lines[index]
            if (end - index) >= 2 and _RESULT_SUBJECT.search(header) and \
                    _RESULT_MEASURE.search(header):
                removed = True
                index = end
                continue
        keep.append(lines[index])
        index += 1
    cleaned = re.sub(r"\n{3,}", "\n\n", "\n".join(keep)).strip()
    return cleaned, removed


def wants_stored_results(text):
    """True if the user is asking to SEE results/reports this app already has.

    Deliberately narrow: it must name something displayable AND either ask for
    it to be shown or say it cannot be seen. An explanation request is excluded
    so teaching still reaches the model.
    """
    s = _norm(text).lower()
    if not s or re.search(_EXPLAIN_VERB, s):
        return False
    if not re.search(_SHOW_OBJECT, s):
        return False
    return bool(re.search(_SHOW_VERB, s) or re.search(_MISSING_PANEL, s))


def gap_prompt(action, convo):
    """A specific question for what's missing — never a generic re-ask.

    Naming the action and the gap ("To dock I still need a target…") is what
    stops the reworded loop: the user can see exactly which piece is absent
    instead of being asked the same vague thing again.
    """
    gaps = missing_slots(action, convo)
    if not gaps:
        return ""
    human = {"target or disease": "a target — a gene like CFTR, a 4-character PDB ID "
                                  "like 6LU7, or a disease I can derive one from",
             "target": "a target — a gene name or a 4-character PDB ID",
             "ligand": "a ligand — a drug name, a compound name, or a SMILES string"}
    need = human.get(gaps[0], gaps[0])
    verb = {"dock": "dock", "analyze": "run the ADMET analysis",
            "metabolism": "predict the metabolism",
            "ramachandran": "validate the structure's backbone geometry",
            "string": "build the interaction network", "blast": "run BLAST"}.get(action, action)
    return f"To {verb} I still need {need}."
