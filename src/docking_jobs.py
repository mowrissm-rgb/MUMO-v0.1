"""
MUMO — Background docking jobs (SUBPROCESS-based, crash-isolated)
Multi-Agent Drug Discovery & Development AI Platform
Author: Mowriss & Claude (research partner)

WHY A SUBPROCESS (and not a thread)
-----------------------------------
Docking pulls in native code (AutoDock Vina, RDKit, ProLIF, MDAnalysis, BLAS).
Running that native stack OFF the main interpreter thread SEGFAULTS the whole
Streamlit container (exit 139) — uncatchable from Python, so the app just dies.
We learned this the hard way twice. A *separate process* is fully isolated: if
the native code segfaults, only the child dies. The parent (the Streamlit app)
sees the child exit and reports a clean error instead of crashing.

HOW IT SURVIVES A CLOSED TAB
----------------------------
A Streamlit script run is tied to the browser WebSocket, so closing the tab /
refreshing / minimising kills the script run. The docking subprocess is spawned
DETACHED (new session / new process group) from the Streamlit server process, so
it keeps running independently of any browser connection. Progress and the final
result are written to plain files under a per-job directory on disk, and the
worker ALSO persists the result to Supabase — so a reconnecting session (even a
brand-new one) finds the running/finished job by its id and picks up where it
left off.

FILE LAYOUT  (jobs_dir/<job_id>/)
    spec.json     the job input (target, ligands, params) — written by start()
    status.json   {status, progress, pid, started, updated, error}
    result.json   the finished pipeline result — written by the worker on success
    worker.log    the child's stdout/stderr (for debugging a crash)

The worker (dock_runner.py) is a plain `python dock_runner.py <spec.json>` — no
Streamlit imports at all.
"""

import os
import sys
import json
import time
import tempfile
import subprocess
import uuid
from contextlib import contextmanager


def validate_job_spec(value):
    """Reject credentials recursively before any job file is written."""
    forbidden = {'access_token', 'refresh_token', 'jwt', 'password', 'service_role',
                 'service_role_key', 'api_key', 'authorization', 'supabase_key'}
    if isinstance(value, dict):
        for key, child in value.items():
            if str(key).lower() in forbidden:
                raise ValueError('Credentials must not be written to docking job files')
            validate_job_spec(child)
    elif isinstance(value, (list, tuple)):
        for child in value:
            validate_job_spec(child)


@contextmanager
def _job_lock(jd):
    """OS lock releases on crashes; serialize launch and choice writers."""
    os.makedirs(jd, exist_ok=True)
    handle = open(os.path.join(jd, 'launch.lock'), 'a+b')
    acquired = False
    try:
        handle.seek(0, 2)
        if handle.tell() == 0:
            handle.write(b'0'); handle.flush()
        handle.seek(0)
        try:
            if os.name == 'nt':
                import msvcrt
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            acquired = True
        except OSError:
            pass
        yield acquired
    finally:
        if acquired:
            handle.seek(0)
            if os.name == 'nt':
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        handle.close()

_RUNNER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dock_runner.py")


# ───────────────────────────── path helpers ──────────────────────────────

def default_jobs_dir():
    """Where jobs live by default: <project>/data/jobs."""
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    d = os.path.join(base, "data", "jobs")
    os.makedirs(d, exist_ok=True)
    return d


def job_dir(jobs_dir, job_id):
    return os.path.join(jobs_dir, _safe(job_id))


def _safe(job_id):
    return "".join(ch if (ch.isalnum() or ch in "-_") else "_" for ch in str(job_id))[:80] or "job"


# ─────────────────────────── atomic json files ───────────────────────────

def _read_json(path):
    try:
        import gzip
        with open(path, 'rb') as probe:
            compressed = probe.read(2) == b'\x1f\x8b'
        opener = gzip.open if compressed else open
        with opener(path, "rt", encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return None


def _write_json(path, obj):
    """Write atomically (temp file + os.replace) so a reader never sees a
    half-written file — important because the worker and the UI poll the same
    status.json concurrently."""
    d = os.path.dirname(path)
    os.makedirs(d, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=d, suffix=".tmp")
    try:
        with os.fdopen(fd, 'wb') as raw:
            if os.path.basename(path) in ('result.json', 'checkpoint.json'):
                from result_storage import write_compressed
                write_compressed(raw, obj)
            else:
                import io
                from verification import json_safe
                with io.TextIOWrapper(raw, encoding='utf-8') as text:
                    json.dump(json_safe(obj), text, allow_nan=False)
        os.replace(tmp, path)
    except Exception:
        try:
            os.remove(tmp)
        except Exception:
            pass
        raise


def update_status(jd, **fields):
    """Merge `fields` into the job's status.json (used by the worker to report
    progress). `jd` is the job directory."""
    path = os.path.join(jd, "status.json")
    cur = _read_json(path) or {}
    cur.update(fields, updated=time.time())
    _write_json(path, cur)


# ───────────────────────────── pid liveness ──────────────────────────────

def _pid_alive(pid):
    """True if a process with this pid is currently running. Cross-platform:
    signal-0 probe on POSIX, OpenProcess+exit-code probe on Windows."""
    if not pid:
        return False
    pid = int(pid)
    if os.name == "nt":
        try:
            import ctypes
            PROCESS_QUERY_LIMITED_INFORMATION = 0x1000
            STILL_ACTIVE = 259
            k = ctypes.windll.kernel32
            h = k.OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, False, pid)
            if not h:
                return False
            code = ctypes.c_ulong()
            k.GetExitCodeProcess(h, ctypes.byref(code))
            k.CloseHandle(h)
            return code.value == STILL_ACTIVE
        except Exception:
            return False
    try:
        # kill(pid, 0) succeeds for an exited but unreaped child on Linux.
        # Streamlit may not launch another subprocess to reap it for hours.
        if sys.platform.startswith('linux'):
            with open(f'/proc/{pid}/stat', encoding='utf-8') as state_file:
                state = state_file.read().rsplit(')', 1)[1].split()[0]
            if state in ('Z', 'X'):
                return False
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True   # exists but not ours — still alive
    except Exception:
        return False
    return True


# ─────────────────────────────── public API ──────────────────────────────

def start(job_id, spec, jobs_dir=None, python_exe=None, runner=None, extra_env=None):
    validate_job_spec(spec)
    jobs_dir = jobs_dir or default_jobs_dir()
    with _job_lock(job_dir(jobs_dir, job_id)) as acquired:
        if not acquired:
            return False
        return _start_locked(job_id, spec, jobs_dir, python_exe, runner, extra_env)


def _start_locked(job_id, spec, jobs_dir=None, python_exe=None, runner=None, extra_env=None):
    """Launch the docking worker for `spec` in a DETACHED subprocess.

    Idempotent: if a job with this id is already running, returns False and does
    not start a second one. Returns True when a new worker was launched.

    `spec` is a JSON-serialisable dict the worker understands (see dock_runner).
    """
    jobs_dir = jobs_dir or default_jobs_dir()
    jd = job_dir(jobs_dir, job_id)

    # already running? don't double-launch.
    st = read_status(job_id, jobs_dir)
    if st and st.get("status") in ("running", "awaiting_reuse"):
        return False

    os.makedirs(jd, exist_ok=True)
    spec = dict(spec, generation=str(uuid.uuid4()))
    _write_json(os.path.join(jd, "spec.json"), spec)
    # A finished run's output is MOVED ASIDE, not deleted. A job is keyed on the
    # conversation, so asking for a second screen in the same conversation used
    # to delete the first one's result.json outright — and if its history save
    # had not gone through, that was the last copy in existence. Keeping it
    # under .previous costs one file and makes the loss recoverable; the stale
    # bookkeeping flags below have no value once a new run starts, so they go.
    for finished in ("result.json", "checkpoint.json"):
        current = os.path.join(jd, finished)
        if os.path.exists(current):
            try:
                os.replace(current, os.path.join(jd, finished + ".previous"))
            except OSError:
                try:
                    os.remove(current)
                except OSError:
                    pass
    for stale in ("persist.json", "worker_persist.json", "reuse_choice.json"):
        try:
            os.remove(os.path.join(jd, stale))
        except OSError:
            pass
    _write_json(os.path.join(jd, "status.json"),
                {"status": "running", "generation": spec['generation'], "owner_id": spec.get('owner_id'), "progress": "Starting…", "pid": None,
                 "started": time.time(), "updated": time.time(), "error": None})

    python_exe = python_exe or sys.executable
    runner = runner or _RUNNER
    log = open(os.path.join(jd, "worker.log"), "w", encoding="utf-8")

    env = dict(os.environ)
    if extra_env:
        env.update({k: str(v) for k, v in extra_env.items()})
    # the worker needs to find sibling modules (pipeline, agents, …)
    env["PYTHONPATH"] = (os.path.dirname(os.path.abspath(__file__)) +
                         os.pathsep + env.get("PYTHONPATH", ""))

    kwargs = {"stdout": log, "stderr": subprocess.STDOUT, "cwd": jd, "env": env,
              "close_fds": True}
    if os.name == "nt":
        DETACHED_PROCESS = 0x00000008
        CREATE_NEW_PROCESS_GROUP = 0x00000200
        kwargs["creationflags"] = DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP
    else:
        kwargs["start_new_session"] = True   # setsid: survives parent/WebSocket death

    try:
        proc = subprocess.Popen([python_exe, runner, os.path.join(jd, "spec.json")], **kwargs)
    finally:
        log.close()   # child owns its inherited descriptor
    update_status(jd, pid=proc.pid)
    return True


def read_status(job_id, jobs_dir=None):
    """A snapshot of the job's status, or None if there is no job for this id.

    Crash detection: if the status still says 'running' but the worker process
    is dead and never wrote a result, we surface a synthetic 'error' status so
    the UI shows a clean message instead of polling a dead job forever. This is
    exactly the case a native segfault produces."""
    jobs_dir = jobs_dir or default_jobs_dir()
    jd = job_dir(jobs_dir, job_id)
    st = _read_json(os.path.join(jd, "status.json"))
    if st is None:
        return None
    if st.get("status") in ("running", "awaiting_reuse"):
        pid = st.get("pid")
        alive = _pid_alive(pid)
        result_path = os.path.join(jd, "result.json")
        result_exists = os.path.exists(result_path)
        if result_exists and not alive and isinstance(_read_json(result_path), dict):
            st = dict(st, status='done', progress='Complete')
            st.update(_read_json(os.path.join(jd, 'worker_persist.json')) or {})
            return dict(st, **(_read_json(os.path.join(jd, 'persist.json')) or {}))
        # give a just-launched job a moment before deciding its pid is 'dead'
        launched_recently = (time.time() - st.get("started", 0)) < 8
        if not alive and not launched_recently:
            st = dict(st, status="error",
                      error="The docking worker stopped before completing the run. "
                            "Any checkpointed pairs can be recovered below; "
                            "unfinished pairs do not have a valid result.")
    st.update(_read_json(os.path.join(jd, 'worker_persist.json')) or {})
    return dict(st, **(_read_json(os.path.join(jd, 'persist.json')) or {}))


def read_result(job_id, jobs_dir=None):
    """The finished result dict, or None if the job hasn't produced one yet."""
    jobs_dir = jobs_dir or default_jobs_dir()
    return _read_json(os.path.join(job_dir(jobs_dir, job_id), "result.json"))


def read_checkpoint(job_id, jobs_dir=None):
    """Completed pairs from an interrupted run, explicitly marked partial."""
    jobs_dir = jobs_dir or default_jobs_dir()
    return _read_json(os.path.join(job_dir(jobs_dir, job_id), 'checkpoint.json'))


def read_previous_result(job_id, jobs_dir=None):
    """The result of the run BEFORE the current one, or None.

    Starting a second screen in the same conversation moves the earlier run's
    output aside rather than deleting it (see _start_locked), so a finished run
    whose history save did not go through can still be recovered.
    """
    jobs_dir = jobs_dir or default_jobs_dir()
    jd = job_dir(jobs_dir, job_id)
    for name in ('result.json.previous', 'checkpoint.json.previous'):
        found = _read_json(os.path.join(jd, name))
        if found:
            return found
    return None


def read_reuse_choice(jd, generation, owner_id):
    choice = _read_json(os.path.join(jd, 'reuse_choice.json')) or {}
    if (generation and owner_id and choice.get('generation') == generation
            and choice.get('owner_id') == owner_id and choice.get('action') in ('reuse', 'redock')):
        return choice['action']
    return None


def submit_reuse_choice(job_id, generation, action, owner_id, jobs_dir=None):
    """Call from explicit authenticated UI buttons, never from LLM tool output."""
    if action not in ('reuse', 'redock') or not generation or not owner_id:
        return False
    jd = job_dir(jobs_dir or default_jobs_dir(), job_id)
    with _job_lock(jd) as acquired:
        if not acquired:
            return False
        spec = _read_json(os.path.join(jd, 'spec.json')) or {}
        state = read_status(job_id, jobs_dir) or {}
        if (state.get('status') != 'awaiting_reuse' or state.get('generation') != generation
                or spec.get('generation') != generation or spec.get('owner_id') != owner_id
                or read_reuse_choice(jd, generation, owner_id) is not None):
            return False
        _write_json(os.path.join(jd, 'reuse_choice.json'),
            {'generation': generation, 'owner_id': owner_id, 'action': action, 'chosen_at': time.time()})
        return True


def await_reuse_choice(jd, generation, owner_id, offer, timeout=900, poll_interval=1):
    if not generation or not owner_id:
        raise ValueError('Authenticated generation required for cache consent')
    deadline = time.monotonic() + max(0, min(float(timeout), 86400))
    update_status(jd, status='awaiting_reuse', generation=generation, owner_id=owner_id,
                  reuse_offer=offer, progress='Choose reuse matching pairs or redock all.')
    while True:
        state = _read_json(os.path.join(jd, 'status.json')) or {}
        if state.get('generation') != generation:
            raise RuntimeError('Docking generation changed while awaiting consent')
        choice = read_reuse_choice(jd, generation, owner_id)
        if choice:
            update_status(jd, status='running', reuse_choice=choice,
                          progress='Reuse choice recorded; continuing…')
            return choice
        if time.monotonic() >= deadline:
            raise TimeoutError('Reuse choice expired; no missing pair was executed. Start a new run to continue.')
        update_status(jd, status='awaiting_reuse')
        time.sleep(max(.01, min(float(poll_interval), 2)))


def is_running(job_id, jobs_dir=None):
    st = read_status(job_id, jobs_dir)
    return bool(st and st.get("status") in ("running", "awaiting_reuse"))


def mark_consumed(job_id, jobs_dir=None):
    """Flag that a UI session has already applied+announced this finished job, so
    another rerun (or a second tab) doesn't render/say it twice."""
    jobs_dir = jobs_dir or default_jobs_dir()
    jd = job_dir(jobs_dir, job_id)
    if os.path.exists(os.path.join(jd, "status.json")):
        update_status(jd, consumed=True)


def find_for_conversations(conversation_ids, jobs_dir=None):
    """Job ids belonging to these conversations that still need attention.

    When the browser's websocket drops mid-run — which a flaky host does often —
    the reconnecting session is BRAND NEW: no job id, no active conversation, so
    the poller has nothing to key on and the finished run is orphaned. That is
    what "it just opens a new chat and the result never comes" looks like from
    the outside, even though the subprocess completed fine.

    Scanning the job directory for this user's conversations recovers it. Only
    jobs that are running, or done/errored and NOT yet consumed, are returned —
    a run the user has already seen is not resurfaced.
    """
    wanted = {str(c) for c in (conversation_ids or []) if c}
    if not wanted:
        return []
    jobs_dir = jobs_dir or default_jobs_dir()
    out = []
    try:
        entries = sorted(os.listdir(jobs_dir))
    except OSError:
        return []
    for name in entries:
        jd = os.path.join(jobs_dir, name)
        spec = _read_json(os.path.join(jd, "spec.json")) or {}
        conv = str(spec.get("conversation_id") or spec.get("job_id") or "")
        if conv not in wanted:
            continue
        st = read_status(spec.get("job_id") or name, jobs_dir)
        if not st or st.get("consumed"):
            continue
        if st.get("status") in ("running", "awaiting_reuse", "done", "error"):
            out.append({"job_id": spec.get("job_id") or name,
                        "conversation_id": conv,
                        "status": st.get("status"),
                        "started": st.get("started") or 0,
                        "generation": st.get('generation'), "reuse_offer": st.get('reuse_offer')})
    out.sort(key=lambda j: -(j.get("started") or 0))
    return out


def prune(jobs_dir=None, keep_recent=8, max_age_hours=48):
    """Remove finished job directories that nobody is coming back for.

    A job directory holds spec/status/worker.log plus result.json — and
    result.json carries the serialized viz (cropped complex PDBs), so these
    are not trivially small. `clear()` existed but was never called from
    anywhere, so they accumulated for the life of the container.

    Three guards, because deleting the wrong one loses a user's result:
      * never touch a job that is still RUNNING
      * never touch one that has finished but has NOT been consumed — that is
        precisely the "closed the tab, came back later" case that
        find_for_conversations() exists to rescue
      * always keep the `keep_recent` newest, and only then apply the age cut

    Returns the number of directories removed.
    """
    import shutil
    jobs_dir = jobs_dir or default_jobs_dir()
    try:
        names = os.listdir(jobs_dir)
    except OSError:
        return 0

    entries = []
    for name in names:
        jd = os.path.join(jobs_dir, name)
        if not os.path.isdir(jd):
            continue
        st = _read_json(os.path.join(jd, "status.json")) or {}
        entries.append((jd, st))

    # newest first, by whatever timestamp the status carries
    entries.sort(key=lambda e: (e[1].get("updated") or e[1].get("started") or 0),
                 reverse=True)

    cutoff = time.time() - max_age_hours * 3600
    removed = 0
    for jd, st in entries[keep_recent:]:
        status = st.get("status")
        if status in ("running", "awaiting_reuse"):
            continue                                  # live work — leave alone
        if status in ("done", "error") and not st.get("consumed"):
            continue                                  # unseen result — leave alone
        when = st.get("updated") or st.get("started") or 0
        if when and when > cutoff:
            continue                                  # too recent to be stale
        try:
            shutil.rmtree(jd, ignore_errors=True)
            removed += 1
        except Exception:
            pass
    return removed


def clear(job_id, jobs_dir=None):
    """Remove all files for a job (best-effort)."""
    import shutil
    jobs_dir = jobs_dir or default_jobs_dir()
    try:
        shutil.rmtree(job_dir(jobs_dir, job_id))
    except Exception:
        pass
