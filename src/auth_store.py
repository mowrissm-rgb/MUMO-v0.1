"""
MUMO — Auth & Cloud Storage (Supabase)
Multi-Agent Drug Discovery & Development AI Platform
Author: Mowriss & Claude (research partner)

Handles user accounts (email + password, via Supabase Auth) and persists
every conversation + every question a user asks to Supabase Postgres, so:
  - chat history survives a page refresh / a new browser session
  - MUMO can recall what THIS user has asked before and use it as light
    personalization context (see recent_user_topics)

Needs two secrets (see .streamlit/secrets.toml.example):
    SUPABASE_URL, SUPABASE_KEY   (the anon/public key — RLS protects rows)

If they're missing, every function here degrades to a no-op / None so the
rest of the app keeps working in local-only mode (same philosophy as
llm_client.get_llm() returning None with no API key).

Schema: run supabase_schema.sql once in the Supabase SQL editor.
"""

import os
import json
from result_storage import pack as _pack_results, unpack as _unpack_results
from datetime import datetime, timezone

import streamlit as st

try:
    from supabase import create_client
    from supabase.client import ClientOptions
except Exception:
    create_client = None

QUERY_PARAM = "rt"  # carries the Supabase refresh token across a page reload

# mumo_config.json lives at the project root, found via THIS file's own path —
# unlike st.secrets, this doesn't depend on the process's working directory,
# which can differ from the project root depending on how streamlit was launched.
_CFG_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                          "mumo_config.json")


def _config_file():
    if os.path.exists(_CFG_PATH):
        try:
            with open(_CFG_PATH) as f:
                return json.load(f)
        except Exception:
            pass
    return {}


def _clean_ascii(v):
    """SUPABASE_URL and SUPABASE_KEY are guaranteed pure ASCII by construction
    (a URL and a JWT) — but secrets pasted into a web text box can pick up
    invisible/typographic characters (smart quotes, zero-width spaces, BOM)
    that later blow up strict-ASCII header encoding deep in httpx. Stripping
    anything outside ASCII is always safe here and neutralizes that class of
    bug regardless of exactly which character snuck in or how."""
    if not isinstance(v, str):
        return v
    return "".join(ch for ch in v if ord(ch) < 128).strip()


# MUMO's own Supabase project — the anon key is a PUBLIC key by design (every
# Supabase web app ships it client-side; Row Level Security is what actually
# protects the data, not secrecy of this key). It's hardcoded here, taking
# ABSOLUTE priority over st.secrets/env/config for these two names, because
# pasting it into a Streamlit Cloud secrets text box has repeatedly come back
# silently corrupted — one character swapped for a lookalike somewhere in the
# 208-char token, with no error at paste time, just a rejected "Invalid API
# key" later. Confirmed via a direct curl against Supabase that this exact
# value is correct. Streamlit Cloud also mirrors secrets.toml into
# os.environ, so an "env var can override" escape hatch would just let the
# same corrupted value back in through that door — hence no override at all
# for these two. To point this app at a different Supabase project, edit the
# values below directly.
_DEFAULTS = {
    "SUPABASE_URL": "https://kdvckgzvnkhuaplnskpg.supabase.co",
    "SUPABASE_KEY": (
        "eyJhbGciOiJIUzI1NiIsInR5cCI6IkpXVCJ9.eyJpc3MiOiJzdXBhYmFzZSIsInJlZiI6"
        "ImtkdmNrZ3p2bmtodWFwbG5za3BnIiwicm9sZSI6ImFub24iLCJpYXQiOjE3ODI4NDU5"
        "NTIsImV4cCI6MjA5ODQyMTk1Mn0.TPc1TbiXtTPGWPjoeF_YUEz7aVpSxTtMGU2NWtCFP90"
    ),
}


def _secret(name):
    if name in _DEFAULTS:
        return _DEFAULTS[name]
    try:
        if name in st.secrets:
            return _clean_ascii(st.secrets[name])
    except Exception:
        pass
    if os.environ.get(name):
        return _clean_ascii(os.environ[name])
    return _clean_ascii(_config_file().get("supabase", {}).get(name))


def get_client():
    """A cached Supabase client, or None if not configured / not installed."""
    if create_client is None:
        return None
    url, key = _secret("SUPABASE_URL"), _secret("SUPABASE_KEY")
    if not url or not key:
        return None
    if "_sb_client" not in st.session_state:
        try:
            st.session_state["_sb_client"] = create_client(
                # Long enough to finish uploading a results payload; the UI's
                # own retry of a failed worker save goes through this client.
                url, key, options=ClientOptions(
                    postgrest_client_timeout=SAVE_TIMEOUT_SECONDS,
                    storage_client_timeout=SAVE_TIMEOUT_SECONDS))
        except Exception:
            st.session_state["_sb_client"] = None
    return st.session_state["_sb_client"]


def is_configured():
    return get_client() is not None


def standalone_client():
    """A FRESH Supabase client not cached in st.session_state — safe to use from a
    background thread (where st.session_state has no ScriptRunContext)."""
    if create_client is None:
        return None
    url, key = _secret("SUPABASE_URL"), _secret("SUPABASE_KEY")
    if not url or not key:
        return None
    try:
        # A results payload runs to megabytes, and the 10s default used here
        # cut the upload off mid-flight on a large screen — the request that
        # was the run's only durable copy. Reads are unaffected by the longer
        # ceiling: it bounds a hung request, it does not slow a quick one.
        return create_client(url, key, options=ClientOptions(
            postgrest_client_timeout=SAVE_TIMEOUT_SECONDS,
            storage_client_timeout=SAVE_TIMEOUT_SECONDS))
    except Exception:
        return None


MAX_STORED_RUNS = 6      # keep the recent history bounded; viz blobs are large

# How large the packed `results` value may get. A stored viz entry carries the
# cropped complex PDB and the 2D SVG for one ligand-target pair and measures
# roughly half a megabyte packed, so a 354-pair screen would be a few hundred
# megabytes — far past what one HTTP round trip will carry. That is how a run
# that computed perfectly came to be stored nowhere at all: the save was
# attempted whole, failed, and the only other copy died with the instance.
#
# The table and the metadata are kept ALWAYS: they are what the results panel,
# the CSV and the report's text are built from, and they are small. Only the
# per-pair viz is rationed, best-ranked pairs first, so a large screen stores
# its full table plus the 3D poses for the hits anyone will actually open.
RESULTS_BUDGET_BYTES = 6 * 1024 * 1024
# One attempt's ceiling. A budgeted payload is a few megabytes and uploads in
# seconds on a working connection; this only bounds a request that has hung.
SAVE_TIMEOUT_SECONDS = 60
# And the ceiling on ALL attempts together. The save runs in the foreground so
# that a failure can be reported, which means retries are the user waiting:
# worth a couple of minutes to keep an eight-hour run, not worth six.
SAVE_DEADLINE_SECONDS = 150


def _packed_size(payload):
    try:
        return len(_pack_results(payload)["payload"])
    except Exception:
        return RESULTS_BUDGET_BYTES + 1   # unmeasurable: treat as over budget


def _viz_order(run):
    """viz keys ordered as the rows are — best-scoring pair first.

    Rows arrive sorted best→worst, and a multi-target run keys viz by
    "TARGET · ligand" while a single-target run uses the plain ligand name, so
    both spellings are tried before falling back to the dict's own order.
    """
    viz = run.get("viz") or {}
    ordered, seen = [], set()
    for row in (run.get("rows") or []):
        ligand, target = row.get("Ligand"), row.get("Target")
        for key in (f"{target} · {ligand}", ligand):
            if key in viz and key not in seen:
                seen.add(key)
                ordered.append(key)
    ordered.extend(key for key in viz if key not in seen)
    return ordered


def fit_to_budget(run, budget=RESULTS_BUDGET_BYTES):
    """A copy of `run` whose packed size fits `budget`, and a note of what went.

    Returns (run, dropped). Never drops rows or meta — a run always stores its
    full table — so the worst case is a stored run with no 3D poses rather than
    a run stored nowhere.
    """
    if _packed_size(run) <= budget:
        return run, 0
    keys = _viz_order(run)
    viz = run.get("viz") or {}
    kept = list(keys)
    # Halve the retained poses until it fits; a handful of probes beats packing
    # a few-hundred-megabyte payload once per candidate.
    while kept:
        kept = kept[:len(kept) // 2]
        trial = dict(run, viz={k: viz[k] for k in kept})
        if _packed_size(trial) <= budget:
            dropped = len(keys) - len(kept)
            meta = dict(trial.get("meta") or {})
            meta["viz_stored"] = {"kept": len(kept), "of": len(keys)}
            return dict(trial, meta=meta), dropped
    meta = dict(run.get("meta") or {})
    meta["viz_stored"] = {"kept": 0, "of": len(keys)}
    return dict(run, viz={}, meta=meta), len(keys)


def _merge_runs(existing, new_run):
    """Append a run to a conversation's stored history.

    Results used to be ONE blob per conversation, so a second docking run
    silently destroyed the first — the user would come back to a conversation
    and find only the newest table. Runs are now a list, newest first, capped
    so the stored JSON cannot grow without bound (each run carries cropped
    complex PDBs for its 3D views).

    Accepts the OLD single-dict shape as the first entry, so conversations
    saved before this change still open.
    """
    existing = _unpack_results(existing)
    runs = []
    if isinstance(existing, dict):
        if isinstance(existing.get("runs"), list):
            runs = list(existing["runs"])
        elif existing.get("rows"):
            runs = [existing]                 # legacy single-result shape
    elif isinstance(existing, list):
        runs = list(existing)
    if new_run.get('run_id'):
        runs = [run for run in runs if run.get('run_id') != new_run['run_id']]
    runs.insert(0, new_run)
    from verification import json_safe
    return json_safe({"runs": runs[:MAX_STORED_RUNS]})


def save_results_with(client, conversation_id, results_summary):
    """Save docking results using a caller-supplied client (for background jobs).

    Returns (ok, error). The caller MUST surface a failure: this is the only
    path that persists a result when the browser session has already died, so
    swallowing the error meant the run completed, the user saw nothing, and
    nothing was written anywhere — the exact "the result never comes out"
    complaint.
    """
    if client is None:
        return False, "no Supabase client"
    try:
        cur = client.table("conversations").select("results").eq(
            "id", conversation_id).single().execute()
        existing = (cur.data or {}).get("results")
    except Exception:
        existing = None          # first run, or the read failed — still try to write

    # Trim the per-pair viz until the payload is a size one request can carry.
    # Without this a big screen produced a payload no round trip would take,
    # the write failed, and the results existed only on an instance that was
    # about to be restarted.
    results_summary, _dropped = fit_to_budget(results_summary)
    merged = _merge_runs(existing, results_summary)
    # Older runs in the same conversation are trimmed too, newest kept intact,
    # so history cannot push a fresh result back over the limit.
    while _packed_size(merged) > RESULTS_BUDGET_BYTES and len(merged.get("runs") or []) > 1:
        runs = list(merged["runs"])
        merged = {"runs": runs[:-1]}

    import time
    packed = _pack_results(merged)
    deadline = time.monotonic() + SAVE_DEADLINE_SECONDS
    error = None
    for attempt in range(3):
        try:
            response = client.table("conversations").update(
                {"results": packed}).eq("id", conversation_id).execute()
            if not response.data:
                # Not transient: the row is missing or this user cannot write
                # it. Retrying would only make the user wait.
                return False, 'No authorized conversation row was updated'
            return True, None
        except Exception as e:
            error = f"{type(e).__name__}: {e}"
            # A dropped connection or a timeout is the common failure for a
            # payload this size and is worth another try: this is the only
            # path that keeps a result once the browser session has gone.
            pause = 2 ** attempt
            if attempt == 2 or time.monotonic() + pause >= deadline:
                break
            time.sleep(pause)
    return False, error


def save_results_async(client, conversation_id, summary, on_complete=None):
    """Save with the user's already-authenticated client without blocking display.

    No Streamlit session state is accessed by the thread. RLS remains in force.
    """
    import threading
    def save():
        saved, error = save_results_with(client, conversation_id, summary)
        if on_complete:
            on_complete(saved, error)
    worker = threading.Thread(target=save, name='mumo-history-save', daemon=True)
    worker.start()
    return worker


# ── resilient calls: Supabase (via httpx) keeps a persistent HTTP/2 connection,
#    and its server closes IDLE connections with a GOAWAY. The next query on the
#    stale cached client then raises a transport error (e.g. RemoteProtocolError:
#    ConnectionTerminated) — which, uncaught, used to crash the whole page when a
#    user clicked a past conversation after a quiet spell. `_run` retries once on
#    exactly those transport errors, dropping the cached client so it reconnects
#    fresh; reads pass swallow=True to return a safe default instead of crashing
#    if it still fails. ──
_RETRYABLE_NAMES = {
    "RemoteProtocolError", "RemoteDisconnected", "ConnectError", "ConnectTimeout",
    "ReadError", "ReadTimeout", "WriteError", "PoolTimeout", "ConnectionResetError",
    "ConnectionError", "ProtocolError",
}
_RETRYABLE_TEXT = ("ConnectionTerminated", "Server disconnected", "Connection reset",
                   "connection was closed", "RemoteProtocolError", "GOAWAY", "EOF occurred")


def _is_retryable(exc):
    if type(exc).__name__ in _RETRYABLE_NAMES:
        return True
    s = str(exc)
    return any(t in s for t in _RETRYABLE_TEXT)


def _run(fn, default=None, swallow=False, retries=1):
    """Run fn(sb) against the Supabase client with one transparent reconnect on a
    dropped-connection error. If it ultimately fails: return `default` when
    swallow=True (reads — never crash the app), else re-raise (auth/writes —
    surface the real error to the caller/UI)."""
    sb = get_client()
    if sb is None:
        return default
    last = None
    for attempt in range(retries + 1):
        try:
            return fn(sb)
        except Exception as e:
            last = e
            if attempt < retries and _is_retryable(e):
                st.session_state.pop("_sb_client", None)   # force a fresh connection
                sb = get_client()
                if sb is None:
                    break
                continue
            break
    if swallow:
        return default
    raise last


# ─────────────────────────── session lifecycle ────────────────────────────

def restore_session():
    """On a fresh page load, try to silently log the user back in using the
    refresh token carried in the URL (?rt=...). Call once, early, before
    rendering the app.

    Why a query param and not a cookie: Streamlit's own JS sandbox blocks the
    two usual browser-persistence routes — st.components.v1.html runs inside
    an iframe with no allow-top-navigation (so it can write a cookie but can
    never redirect the real tab to read one back), and st.markdown strips
    inline event-handler attributes from any HTML it renders (so no script
    execution in the top-level page either). st.query_params is the one
    piece of browser-persisted state Streamlit itself is willing to sync to
    the address bar, so the refresh token rides there instead. It survives a
    normal page refresh (same URL is reloaded) but is visible in the URL/
    browser history — acceptable for a small personal tool, worth revisiting
    (e.g. a proper custom component) before wider deployment."""
    sb = get_client()
    if sb is None or st.session_state.get("user"):
        return

    token = st.query_params.get(QUERY_PARAM)
    if not token:
        return

    try:
        # reconnect-retry on a dropped connection so a transient network blip
        # doesn't look like an invalid token and log the user out
        res = _run(lambda c: c.auth.refresh_session(token))
        st.session_state["user"] = {"id": res.user.id, "email": res.user.email}
        # Supabase rotates refresh tokens on use — the URL must be updated to
        # the new one or the *next* refresh will fail with a reused token.
        if res.session and res.session.refresh_token:
            st.query_params[QUERY_PARAM] = res.session.refresh_token
    except Exception:
        st.query_params.pop(QUERY_PARAM, None)  # stale/invalid — stop retrying it


def sign_up(email, password):
    return _run(lambda sb: sb.auth.sign_up({"email": email, "password": password}))


def sign_in(email, password):
    def _q(sb):
        res = sb.auth.sign_in_with_password({"email": email, "password": password})
        st.session_state["user"] = {"id": res.user.id, "email": res.user.email}
        if res.session and res.session.refresh_token:
            st.query_params[QUERY_PARAM] = res.session.refresh_token
        return res
    return _run(_q)


def resend_confirmation(email):
    return _run(lambda sb: sb.auth.resend({"type": "signup", "email": email}))


def sign_out():
    sb = get_client()
    try:
        sb.auth.sign_out()
    except Exception:
        pass
    st.session_state.pop("user", None)
    st.query_params.pop(QUERY_PARAM, None)


def current_user():
    return st.session_state.get("user")


# ─────────────────────── conversation + message storage ───────────────────

def create_conversation(user_id, title):
    def _q(sb):
        r = sb.table("conversations").insert({"user_id": user_id, "title": title[:80]}).execute()
        return r.data[0]["id"]
    return _run(_q)


def touch_conversation(conversation_id, title=None):
    def _q(sb):
        payload = {"updated_at": datetime.now(timezone.utc).isoformat()}
        if title:
            payload["title"] = title[:80]
        sb.table("conversations").update(payload).eq("id", conversation_id).execute()
    # non-critical bookkeeping — never let it crash the app
    return _run(_q, swallow=True)


def list_conversations(user_id, limit=20):
    def _q(sb):
        r = (sb.table("conversations").select("id,title,updated_at")
             .eq("user_id", user_id).order("updated_at", desc=True).limit(limit).execute())
        return r.data or []
    return _run(_q, default=[], swallow=True)


def save_message(conversation_id, user_id, role, content):
    def _q(sb):
        sb.table("messages").insert({
            "conversation_id": conversation_id, "user_id": user_id,
            "role": role, "content": content,
        }).execute()
    return _run(_q)


def load_messages(conversation_id):
    def _q(sb):
        r = (sb.table("messages").select("role,content")
             .eq("conversation_id", conversation_id).order("created_at").execute())
        return [{"role": m["role"], "content": m["content"]} for m in (r.data or [])]
    return _run(_q, default=[], swallow=True)


def save_results(conversation_id, results_summary):
    """Append a docking run to this conversation's stored history."""
    def _q(sb):
        try:
            cur = sb.table("conversations").select("results").eq(
                "id", conversation_id).single().execute()
            existing = (cur.data or {}).get("results")
        except Exception:
            existing = None
        sb.table("conversations").update(
            {"results": _pack_results(_merge_runs(existing, results_summary))}
        ).eq("id", conversation_id).execute()
    return _run(_q)


def load_results(conversation_id):
    """The RAW stored value — may be the new {"runs": [...]} or a legacy dict."""
    def _q(sb):
        r = sb.table("conversations").select("results").eq("id", conversation_id).single().execute()
        return _unpack_results((r.data or {}).get("results"))
    return _run(_q, default=None, swallow=True)


def load_runs(conversation_id):
    """Every stored docking run for a conversation, newest first.

    Normalises both shapes so callers never have to care whether a conversation
    was saved before or after runs became a list.
    """
    stored = load_results(conversation_id)
    if not stored:
        return []
    if isinstance(stored, dict):
        if isinstance(stored.get("runs"), list):
            return [r for r in stored["runs"] if isinstance(r, dict)]
        return [stored] if stored.get("rows") else []
    if isinstance(stored, list):
        return [r for r in stored if isinstance(r, dict)]
    return []


def delete_conversation(conversation_id):
    def _q(sb):
        sb.table("conversations").delete().eq("id", conversation_id).execute()
    return _run(_q, swallow=True)


# ──────────── personalization: what has this user asked about before? ─────

def recent_user_topics(user_id, limit=40):
    """This user's own past USER questions (across all conversations), so
    MUMO's brain can recall what they've already explored — diseases,
    targets, ligands they keep returning to — instead of starting cold
    every session."""
    def _q(sb):
        r = (sb.table("messages").select("content")
             .eq("user_id", user_id).eq("role", "user")
             .order("created_at", desc=True).limit(limit).execute())
        return [m["content"] for m in (r.data or [])]
    return _run(_q, default=[], swallow=True)
