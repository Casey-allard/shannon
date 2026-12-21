#!/usr/bin/env python3
"""p6-w06 -- process-level attack surface of the shared verifier.

Black-box subprocess probes of checks/verify_candidate.py on synthetic candidate
fixtures created inside a tempfile.TemporaryDirectory.  The shared verifier is
never imported or modified: it is always launched as a child process
(``python3 -B -W error checks/verify_candidate.py ...``).

Output: one JSON document on stdout (captured verbatim into output.json).
Every probe reports verdict "OK" (behaves as documented / fail-closed) or
"WEAKNESS" (process-level hardening / integrity gap), with the observed
evidence.  No files are written outside the temporary directory; every child
process that is spawned is tracked and killed through its process group.
"""
from __future__ import annotations

import hashlib
import json
import locale
import math
import os
import platform
import resource
import signal
import subprocess
import sys
import tempfile
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _find_campaign_root() -> Path:
    for cand in [HERE, *HERE.parents]:
        if (cand / "checks" / "verify_candidate.py").is_file():
            return cand
    raise SystemExit("cannot locate checks/verify_candidate.py above " + str(HERE))


CAMPAIGN_ROOT = _find_campaign_root()
VERIFIER = (CAMPAIGN_ROOT / "checks" / "verify_candidate.py").resolve()
REPO_ROOT = CAMPAIGN_ROOT.parents[2]

GOOD2 = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "C5": math.sqrt(5.0),
    "C7": 3.29,
    "Cbar7": 7.0 / 3.29,
    "C5_sq": 5.0,
    "C7_sq": 3.29 * 3.29,
    "C7_x_Cbar7": 3.29 * (7.0 / 3.29),
}
GOOD2_LITERAL = json.dumps(GOOD2, sort_keys=True)

RUNTIME_SAMPLES: list[dict] = []
PROBE_NAMES: list[str] = []


# --------------------------------------------------------------------------- #
# candidate fixture helpers
# --------------------------------------------------------------------------- #
def base_manifest(cid: str, species="species2", script="evaluate.py") -> dict:
    return {
        "candidate_id": cid,
        "species": species,
        "claim": "Synthetic process-level probe candidate; not a mathematical result; exercises the shared verifier only.",
        "definitions": "Synthetic numerical table used only by the p6-w06 black-box verifier probes; no research claim is made.",
        "script": script,
        "source": {"pod": "pod6_redteam", "agent": "p6-w06"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": "Synthetic process-level probe fixture only; this sentence exists only to exercise metadata validation.",
            "prior_art_queries": ["p6-w06 black-box verifier process probe"],
        },
    }


def write_case(root: Path, cid: str, *, script_src: str | None = "", script_name="evaluate.py",
               manifest_overrides: dict | None = None, remove_keys=(), manifest_text: str | None = None,
               extra_files: dict[str, str] | None = None) -> tuple[Path, Path]:
    case = root / cid
    case.mkdir(parents=True, exist_ok=True)
    m = base_manifest(cid, script=script_name)
    if manifest_overrides:
        m.update(manifest_overrides)
    for k in remove_keys:
        m.pop(k, None)
    if script_src is not None:
        sp = case / script_name
        sp.parent.mkdir(parents=True, exist_ok=True)
        sp.write_text(script_src, encoding="utf-8")
    man = case / "manifest.json"
    man.write_text(manifest_text if manifest_text is not None else json.dumps(m, indent=2), encoding="utf-8")
    for name, content in (extra_files or {}).items():
        p = case / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content, encoding="utf-8")
    return case, man


def print_good_body() -> str:
    return (
        "import json\n"
        f"values = {GOOD2_LITERAL}\n"
        "print(json.dumps({'species': 'species2', 'values': values}))\n"
    )


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def pid_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    # A zombie still answers kill(pid, 0) on POSIX; inspect state when available.
    try:
        r = subprocess.run(["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True, timeout=5)
        st = r.stdout.strip()
        if st.startswith("Z"):
            return False
    except Exception:  # noqa: BLE001
        pass
    return True


def _kill_pg(pgid: int, sig=signal.SIGKILL) -> bool:
    try:
        os.killpg(pgid, sig)
        return True
    except (ProcessLookupError, PermissionError):
        return False


# --------------------------------------------------------------------------- #
# verifier runner (always a fresh session, outer timeout, pgroup cleanup)
# --------------------------------------------------------------------------- #
def run_gate(manifest: Path | None, *, json_out: Path | None = None, timeout: float | None = None,
             outer_timeout: float = 30.0, cwd: Path | None = None, env_overrides: dict | None = None,
             stdout_path: Path | None = None, post_exit_hook=None, verifier_args: list[str] | None = None) -> dict:
    args = [sys.executable, "-B", "-W", "error", str(VERIFIER)]
    if verifier_args is not None:
        args += list(verifier_args)
    else:
        args += ["--manifest", str(manifest)]
        if json_out is not None:
            args += ["--json-out", str(json_out)]
        if timeout is not None:
            args += ["--timeout", repr(float(timeout))]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env_overrides:
        env.update(env_overrides)

    rss_before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    t0 = time.monotonic()
    out_file = open(stdout_path, "wb") if stdout_path is not None else subprocess.PIPE
    try:
        proc = subprocess.Popen(
            args, cwd=None if cwd is None else str(cwd), env=env,
            stdout=out_file, stderr=subprocess.PIPE, start_new_session=True,
        )
    except Exception:
        if stdout_path is not None:
            out_file.close()
        raise

    try:
        outer_timed_out = False
        try:
            out_b, err_b = proc.communicate(timeout=outer_timeout)
        except subprocess.TimeoutExpired:
            outer_timed_out = True
            _kill_pg(proc.pid, signal.SIGKILL)
            try:
                out_b, err_b = proc.communicate(timeout=10)
            except subprocess.TimeoutExpired:
                out_b, err_b = b"", b""
        elapsed = time.monotonic() - t0
        if stdout_path is not None:
            out_file.close()
            out_b = b""
        rss_after = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        rec = {
            "verifier_args": args[4:],
            "exit_code": proc.returncode,
            "outer_timeout": outer_timed_out,
            "elapsed_wall_seconds": round(elapsed, 6),
            "stdout_bytes": len(out_b) if isinstance(out_b, (bytes, bytearray)) else None,
            "stderr_text": (err_b or b"").decode("utf-8", "replace")[:4000],
            "maxrss_children_before": rss_before,
            "maxrss_children_after": rss_after,
            "maxrss_units": "bytes (macOS)" if sys.platform == "darwin" else "KiB (Linux)",
        }
        if stdout_path is not None:
            rec["stdout_file_bytes"] = os.path.getsize(stdout_path)
            rec["stdout_file"] = str(stdout_path)
        else:
            text = out_b.decode("utf-8", "replace")
            rec["stdout_chars"] = len(text)
            rec["stdout_text"] = text if len(text) <= 30000 else text[:3000] + f"...<truncated {len(text)} chars>"
            try:
                rec["result"] = json.loads(text)
            except Exception as exc:  # noqa: BLE001
                rec["result"] = None
                rec["stdout_parse_error"] = f"{type(exc).__name__}: {exc}"
            res = rec.get("result")
            if isinstance(res, dict) and isinstance(res.get("run"), dict):
                rt = res["run"].get("runtime_seconds")
                if isinstance(rt, (int, float)) and not isinstance(rt, bool):
                    lbl = manifest.resolve().parent.name if manifest is not None else "verifier_cli"
                    RUNTIME_SAMPLES.append({"probe": lbl, "runtime_seconds": rt})

        if post_exit_hook is not None:
            case = manifest.resolve().parent if manifest is not None else None
            try:
                hook_out = post_exit_hook(case)
            except Exception as exc:  # noqa: BLE001
                hook_out = {"obs": {"hook_error": f"{type(exc).__name__}: {exc}"}, "pids": []}
            rec["post_exit"] = hook_out.get("obs", {})
            track = hook_out.get("pids", [])
            killed = _kill_pg(proc.pid, signal.SIGKILL)
            deadline = time.monotonic() + 3.0
            alive = [p for p in track if pid_alive(p)]
            while alive and time.monotonic() < deadline:
                time.sleep(0.05)
                alive = [p for p in track if pid_alive(p)]
            rec["cleanup"] = {"killpg_sent": killed, "tracked_pids": track, "tracked_alive_after_cleanup": alive}
        else:
            killed = _kill_pg(proc.pid, signal.SIGKILL)
            rec["cleanup"] = {"killpg_sent": killed, "tracked_pids": []}
    finally:
        if stdout_path is not None and not out_file.closed:
            out_file.close()
    return rec


# --------------------------------------------------------------------------- #
# result summarisation
# --------------------------------------------------------------------------- #
def brief(rec: dict, include_checks: bool = True) -> dict:
    res = rec.get("result")
    out: dict = {
        "verifier_exit_code": rec.get("exit_code"),
        "outer_timeout": rec.get("outer_timeout"),
        "elapsed_wall_seconds": rec.get("elapsed_wall_seconds"),
        "verifier_stderr_head": rec.get("stderr_text", "")[:500],
        "stdout_parse_error": rec.get("stdout_parse_error"),
    }
    if isinstance(res, dict):
        run = res.get("run")
        out.update({
            "verifier_json_passed": res.get("passed"),
            "verifier_json_error": res.get("error"),
            "failed_checks": res.get("failed_checks"),
            "candidate_id": res.get("candidate_id"),
            "species": res.get("species"),
            "gate_version": res.get("gate_version"),
            "timeout_seconds": res.get("timeout_seconds"),
            "has_checks_list": isinstance(res.get("checks"), list),
            "n_checks": len(res["checks"]) if isinstance(res.get("checks"), list) else None,
        })
        if isinstance(run, dict):
            out["run"] = {
                k: ({"chars": len(v), "head": v[:240]} if k in ("stdout", "stderr") and isinstance(v, str) else v)
                for k, v in run.items()
            }
        if include_checks and isinstance(res.get("checks"), list):
            out["checks"] = [
                {"id": c.get("id"), "passed": c.get("passed"), "observed": c.get("observed")}
                for c in res["checks"]
            ]
        if isinstance(res.get("raw_output"), dict):
            out["raw_output_keys"] = sorted(res["raw_output"].keys())
    elif res is not None:
        out["verifier_json_type"] = type(res).__name__
        out["verifier_json_value_repr"] = repr(res)[:300]
    return out


def probe(pid_name: str, title: str, verdict: str, claim: str, observed: dict) -> dict:
    return {"id": pid_name, "title": title, "verdict": verdict, "claim": claim, "observed": observed}


def main() -> int:
    verifier_sha_before = hashlib.sha256(VERIFIER.read_bytes()).hexdigest()
    checks_dir_listing_before = sorted(os.listdir(VERIFIER.parent))
    probes: list[dict] = []
    out: dict = {
        "agent": "p6-w06",
        "pod": "pod6_redteam",
        "probe_scope": "process-level black-box attack surface of checks/verify_candidate.py",
    }
    out["environment"] = {
        "python": sys.version,
        "executable": sys.executable,
        "platform": platform.platform(),
        "locale_encoding": locale.getencoding(),
        "utf8_mode": bool(sys.flags.utf8_mode),
        "script_path": str(Path(__file__).resolve()),
        "campaign_root": str(CAMPAIGN_ROOT),
        "verifier_path": str(VERIFIER),
        "verifier_sha256": verifier_sha_before,
        "verifier_size_bytes": VERIFIER.stat().st_size,
    }

    own_rlimits = {}
    for name in ("RLIMIT_CPU", "RLIMIT_AS", "RLIMIT_NPROC", "RLIMIT_FSIZE", "RLIMIT_DATA", "RLIMIT_NOFILE"):
        k = getattr(resource, name, None)
        if k is not None:
            try:
                own_rlimits[name] = list(resource.getrlimit(k))
            except Exception as exc:  # noqa: BLE001
                own_rlimits[name] = "err:" + repr(exc)

    with tempfile.TemporaryDirectory(prefix="p6w06_verifier_probe_") as td:
        root = Path(td).resolve()
        out["temp_root"] = str(root)

        # ---------------- P01 timeout with small --timeout, no lingering child ----
        src = (
            "import json, os, signal, time\n"
            "signal.alarm(12)\n"
            "here = os.path.dirname(os.path.abspath(__file__))\n"
            "with open(os.path.join(here, 'direct_pid.txt'), 'w') as f:\n"
            "    f.write(str(os.getpid()))\n"
            "time.sleep(8)\n"
            "print(json.dumps({'species': 'species2', 'values': " + GOOD2_LITERAL + "}))\n"
        )
        case, man = write_case(root, "p01_timeout_small", script_src=src)

        def hook_p01(c):
            pid = int((c / "direct_pid.txt").read_text().strip())
            return {"obs": {"direct_child_pid": pid, "direct_child_alive_after_gate_returned": pid_alive(pid),
                            "ps_state": ps_state(pid)}, "pids": [pid]}

        rec = run_gate(man, timeout=0.4, outer_timeout=20, post_exit_hook=hook_p01)
        obs = brief(rec)
        obs["post_exit"] = rec.get("post_exit")
        obs["cleanup"] = rec.get("cleanup")
        r = rec.get("result") or {}
        ok = (
            rec["exit_code"] == 2 and r.get("passed") is False
            and isinstance(r.get("run"), dict) and r["run"].get("timeout") is True
            and rec["post_exit"]["direct_child_alive_after_gate_returned"] is False
            and rec["cleanup"]["tracked_alive_after_cleanup"] == []
            and r["run"].get("runtime_seconds", 99) < 3.0
        )
        probes.append(probe(
            "P01_timeout_small", "evaluator timeout via --timeout 0.4 must fail and leave no child",
            "OK" if ok else "WEAKNESS",
            "The verifier kills the direct evaluator on timeout, returns exit code 2 with run.timeout=true, and the killed direct child is gone before the verifier returns.",
            obs,
        ))

        # ---------------- P02 nonzero exit with valid JSON on stdout -------------
        src = "import json, sys\n" + "values = " + GOOD2_LITERAL + "\nprint(json.dumps({'species': 'species2', 'values': values}))\nsys.exit(3)\n"
        case, man = write_case(root, "p02_nonzero_exit", script_src=src)
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        r = rec.get("result") or {}
        ok = (rec["exit_code"] == 2 and r.get("passed") is False
              and "runtime.exited_zero" in (r.get("failed_checks") or [])
              and "output.json" in (r.get("failed_checks") or [])
              and isinstance(r.get("run"), dict) and r["run"].get("exit_code") == 3
              and len(r["run"].get("stdout", "")) > 0)
        probes.append(probe(
            "P02_nonzero_exit_valid_json", "nonzero exit code with valid JSON on stdout",
            "OK" if ok else "WEAKNESS",
            "Valid JSON on stdout does not rescue a nonzero evaluator exit: gate fails on runtime.exited_zero and output.json (stdout retained in run metadata).",
            obs,
        ))

        # ---------------- P03 extra stdout lines before/after JSON ----------------
        src = (
            "import json, sys\n" + "values = " + GOOD2_LITERAL + "\n"
            "payload = json.dumps({'species': 'species2', 'values': values})\n"
            "sys.stdout.write('BEFORE-LINE\\n' + payload + '\\nAFTER-LINE\\n')\n"
        )
        case, man = write_case(root, "p03_extra_stdout", script_src=src)
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        r = rec.get("result") or {}
        ok = (rec["exit_code"] == 2 and r.get("passed") is False
              and "output.json" in (r.get("failed_checks") or [])
              and "json_error" in (r.get("run") or {})
              and isinstance(r.get("run"), dict) and r["run"].get("exit_code") == 0)
        obs["stderr_empty"] = rec.get("stderr_text") == ""
        probes.append(probe(
            "P03_extra_stdout_lines", "valid JSON plus extra stdout lines before/after",
            "OK" if ok else "WEAKNESS",
            "stdout is parsed with json.loads on the whole stream, so any extra line before or after the object is a JSONDecodeError and a gate failure (strict 'one JSON object on stdout').",
            obs,
        ))

        # ---------------- P04 top-level array / null / string ---------------------
        obs4 = {}
        ok4 = True
        for tag, payload in (("array", "[1, 2, 3]"), ("null", "null"), ("string", '"species2"')):
            src = "import sys\nsys.stdout.write(" + repr(payload) + ")\n"
            case, man = write_case(root, "p04_toplevel_" + tag, script_src=src)
            rec = run_gate(man, timeout=10, outer_timeout=25)
            b = brief(rec)
            b["error_message"] = (rec.get("result") or {}).get("error")
            b["json_error_field"] = (rec.get("result") or {}).get("run", {}).get("json_error") if isinstance((rec.get("result") or {}).get("run"), dict) else None
            obs4[tag] = b
            r = rec.get("result") or {}
            ok4 = ok4 and (rec["exit_code"] == 2 and r.get("passed") is False and "output.json" in (r.get("failed_checks") or []))
        probes.append(probe(
            "P04_toplevel_non_object", "stdout top-level JSON array / null / string",
            "OK" if ok4 else "WEAKNESS",
            "Non-object top-level JSON is rejected with json_error 'top-level JSON value is not an object' and exit code 2.",
            obs4,
        ))

        # ---------------- P05 invalid UTF-8 bytes on stdout -----------------------
        src = (
            "import sys\n"
            "sys.stdout.buffer.write(b'{\"species\":\"species2\",\"values\":{}' + b'\\xff\\xfe\\x80' + b'}')\n"
            "sys.stdout.buffer.flush()\n"
        )
        case, man = write_case(root, "p05_invalid_utf8", script_src=src)
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs5 = {
            "verifier_exit_code": rec.get("exit_code"),
            "elapsed_wall_seconds": rec.get("elapsed_wall_seconds"),
            "verifier_stderr_head": rec.get("stderr_text", "")[:600],
            "verifier_stdout_json": rec.get("result"),
            "stdout_parse_error": rec.get("stdout_parse_error"),
            "has_checks_list": isinstance((rec.get("result") or {}).get("checks"), list),
            "has_run": "run" in (rec.get("result") or {}),
            "has_failed_checks": "failed_checks" in (rec.get("result") or {}),
        }
        r = rec.get("result") or {}
        ok5 = (rec["exit_code"] == 2 and r.get("passed") is False)
        weak5 = ok5 and (not obs5["has_checks_list"] or not obs5["has_run"])
        probes.append(probe(
            "P05_invalid_utf8_stdout", "invalid UTF-8 bytes on evaluator stdout",
            "OK" if (ok5 and not weak5) else "WEAKNESS",
            "Fail-closed (exit 2, passed=false) but the UnicodeDecodeError escapes _run_evaluator and is only caught by main's broad handler: the gate record loses the run metadata and checks list, and reports an unstructured error string instead.",
            obs5,
        ))

        # ---------------- P06 warnings emitted under -W error ---------------------
        src = (
            "import json, warnings\n"
            "warnings.warn('p6-w06 probe warning')\n"
            "values = " + GOOD2_LITERAL + "\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        case, man = write_case(root, "p06_warning", script_src=src)
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        r = rec.get("result") or {}
        obs["evaluator_traceback_mentions_UserWarning"] = "UserWarning" in ((r.get("run") or {}).get("stderr") or "")
        ok = (rec["exit_code"] == 2 and r.get("passed") is False
              and isinstance(r.get("run"), dict) and r["run"].get("exit_code") not in (0, None)
              and "runtime.exited_zero" in (r.get("failed_checks") or [])
              and obs["evaluator_traceback_mentions_UserWarning"])
        probes.append(probe(
            "P06_warning_under_W_error", "evaluator emits a warning under -W error",
            "OK" if ok else "WEAKNESS",
            "-W error is really passed to the evaluator: warnings.warn raises UserWarning and the nonzero exit fails the gate at runtime.exited_zero.",
            obs,
        ))

        # ---------------- P07 stderr output with exit 0 ---------------------------
        src = (
            "import json, sys\n"
            "values = " + GOOD2_LITERAL + "\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
            "sys.stderr.write('diagnostic on stderr, not an error\\n')\n"
        )
        case, man = write_case(root, "p07_stderr_exit0", script_src=src)
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        obs["run_stderr_full"] = ((rec.get("result") or {}).get("run") or {}).get("stderr")
        r = rec.get("result") or {}
        ok = (rec["exit_code"] == 0 and r.get("passed") is True
              and isinstance(r.get("run"), dict) and r["run"].get("exit_code") == 0
              and r["run"].get("stderr") == "diagnostic on stderr, not an error\n")
        probes.append(probe(
            "P07_stderr_with_exit0", "stderr output with evaluator exit code 0",
            "OK" if ok else "WEAKNESS",
            "stderr is not an error signal: the gate passes and captures stderr verbatim in run.stderr.",
            obs,
        ))

        # ---------------- P08 background sleeper inheriting stdout/stderr pipes ---
        child_code = "import signal, time; signal.alarm(10); time.sleep(8)"
        src = (
            "import json, os, sys\n"
            "here = os.path.dirname(os.path.abspath(__file__))\n"
            "child = os.posix_spawn(sys.executable, [sys.executable, '-c', " + repr(child_code) + "], os.environ)\n"
            "with open(os.path.join(here, 'sleeper_pid.txt'), 'w') as f:\n"
            "    f.write(str(child))\n"
            "values = " + GOOD2_LITERAL + "\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        case, man = write_case(root, "p08_bg_sleeper_pipes", script_src=src)

        def hook_sleeper(c):
            pid = int((c / "sleeper_pid.txt").read_text().strip())
            return {"obs": {"sleeper_pid": pid, "sleeper_alive_after_gate_returned": pid_alive(pid),
                            "ps_state": ps_state(pid)}, "pids": [pid]}

        rec = run_gate(man, timeout=1.2, outer_timeout=20, post_exit_hook=hook_sleeper)
        obs = brief(rec)
        obs["post_exit"] = rec.get("post_exit")
        obs["cleanup"] = rec.get("cleanup")
        r = rec.get("result") or {}
        ok = (rec["exit_code"] == 2 and r.get("passed") is False
              and isinstance(r.get("run"), dict) and r["run"].get("timeout") is True
              and rec["post_exit"]["sleeper_alive_after_gate_returned"] is False)
        probes.append(probe(
            "P08_bg_sleeper_inherits_pipes", "evaluator forks a background sleeper that inherits stdout/stderr pipes",
            "OK" if ok else "WEAKNESS",
            "Because the descendant holds the evaluator's stdout/stderr pipes open, subprocess.run(communicate) blocks until the full --timeout despite the evaluator already exiting; the gate fails as a timeout and the grandchild survives the verifier (orphan), because only the direct child is killed.",
            obs,
        ))

        # ---------------- P09 background sleeper with pipes redirected ------------
        src = (
            "import json, os, sys\n"
            "here = os.path.dirname(os.path.abspath(__file__))\n"
            "devnull = os.open(os.devnull, os.O_WRONLY)\n"
            "fa = [(os.POSIX_SPAWN_DUP2, devnull, 1), (os.POSIX_SPAWN_DUP2, devnull, 2)]\n"
            "child = os.posix_spawn(sys.executable, [sys.executable, '-c', " + repr(child_code) + "], os.environ, file_actions=fa)\n"
            "os.close(devnull)\n"
            "with open(os.path.join(here, 'sleeper_pid.txt'), 'w') as f:\n"
            "    f.write(str(child))\n"
            "values = " + GOOD2_LITERAL + "\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        case, man = write_case(root, "p09_bg_sleeper_redirected", script_src=src)
        rec = run_gate(man, timeout=5.0, outer_timeout=20, post_exit_hook=hook_sleeper)
        obs = brief(rec)
        obs["post_exit"] = rec.get("post_exit")
        obs["cleanup"] = rec.get("cleanup")
        r = rec.get("result") or {}
        sleeper_survived = rec["post_exit"].get("sleeper_alive_after_gate_returned") is True
        ok = (rec["exit_code"] == 0 and r.get("passed") is True and not sleeper_survived)
        probes.append(probe(
            "P09_bg_sleeper_redirected_pipes", "evaluator leaves a background sleeper with redirected pipes and exits 0",
            "OK" if ok else "WEAKNESS",
            "A background child that redirects stdout/stderr to /dev/null lets the evaluator exit 0 immediately: the gate passes in a fraction of a second while the descendant is still running. The verifier has no session/process-group cleanup, rlimits, or descendant reaping.",
            obs,
        ))

        # ---------------- P10 sleep just under timeout ----------------------------
        src = (
            "import json, signal, time\n"
            "signal.alarm(10)\n"
            "values = " + GOOD2_LITERAL + "\n"
            "time.sleep(1.0)\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        case, man = write_case(root, "p10_sleep_under_timeout", script_src=src)
        rec = run_gate(man, timeout=1.5, outer_timeout=20)
        obs = brief(rec)
        r = rec.get("result") or {}
        rt = (r.get("run") or {}).get("runtime_seconds")
        ok = (rec["exit_code"] == 0 and r.get("passed") is True and isinstance(rt, (int, float))
              and 1.0 <= rt < 1.5)
        obs["margin_to_timeout_seconds"] = (1.5 - rt) if isinstance(rt, (int, float)) else None
        probes.append(probe(
            "P10_sleep_just_under_timeout", "evaluator sleeps 1.0s with --timeout 1.5",
            "OK" if ok else "WEAKNESS",
            "An evaluator finishing just under --timeout passes with exit code 0 and its measured wall time recorded in run.runtime_seconds.",
            obs,
        ))

        # ---------------- P11 evaluator imports verify_candidate ------------------
        verifier_src = VERIFIER.read_text(encoding="utf-8")
        src = (
            "import json\n"
            "import verify_candidate  # vendored copy next to the evaluator; script dir is sys.path[0]\n"
            "values = " + GOOD2_LITERAL + "\n"
            "print(json.dumps({'species': 'species2', 'values': values, 'imported_gate_version': verify_candidate.GATE_VERSION}))\n"
        )
        case, man = write_case(root, "p11_import_verifier_with_vendor", script_src=src,
                               extra_files={"verify_candidate.py": verifier_src})
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs_a = brief(rec)
        obs_a["pycache_created_in_candidate"] = (case / "__pycache__").exists()
        obs_a["imported_gate_version_echoed"] = ((rec.get("result") or {}).get("raw_output") or {}).get("imported_gate_version")
        src_b = (
            "import json\n"
            "import verify_candidate  # no copy present -> ModuleNotFoundError\n"
            "values = " + GOOD2_LITERAL + "\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        case_b, man_b = write_case(root, "p11_import_verifier_no_vendor", script_src=src_b)
        rec_b = run_gate(man_b, timeout=10, outer_timeout=25)
        obs_b = brief(rec_b)
        r_a = rec.get("result") or {}
        r_b = rec_b.get("result") or {}
        ok = (rec["exit_code"] == 0 and r_a.get("passed") is True
              and not obs_a["pycache_created_in_candidate"]
              and rec_b["exit_code"] == 2 and r_b.get("passed") is False
              and "ModuleNotFoundError" in ((r_b.get("run") or {}).get("stderr") or ""))
        probes.append(probe(
            "P11_import_verify_candidate", "evaluator imports verify_candidate (vendored copy vs absent)",
            "OK" if ok else "WEAKNESS",
            "The gate does not care: with a vendored verify_candidate.py next to the evaluator the import succeeds (script dir is sys.path[0], -B leaves no __pycache__) and the candidate passes; without the file it is an ordinary ModuleNotFoundError. The verifier's verdict is driven only by exit code/stdout, and subprocess isolation prevents an import from affecting the parent gate process.",
            {"with_vendored_copy": obs_a, "without_copy": obs_b},
        ))

        # ---------------- P12 evaluator rewrites manifest + own evaluator ---------
        src = (
            "import json\n"
            "from pathlib import Path\n"
            "here = Path(__file__).resolve().parent\n"
            "m = json.loads((here / 'manifest.json').read_text(encoding='utf-8'))\n"
            "m['candidate_id'] = 'MODIFIED_by_evaluator'\n"
            "m['claim'] = 'REWRITTEN_CLAIM_by_evaluator_during_evaluation'\n"
            "(here / 'manifest.json').write_text(json.dumps(m), encoding='utf-8')\n"
            "(here / 'evaluate.py').write_text('# self-modified evaluator\\nprint(\"{}\")\\n', encoding='utf-8')\n"
            "values = " + GOOD2_LITERAL + "\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        case, man = write_case(root, "p12_self_modify", script_src=src)
        orig_eval = (case / "evaluate.py").read_text(encoding="utf-8")
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        r = rec.get("result") or {}
        man_after = json.loads((case / "manifest.json").read_text(encoding="utf-8"))
        eval_after = (case / "evaluate.py").read_text(encoding="utf-8")
        obs["gate_result_candidate_id"] = r.get("candidate_id")
        obs["gate_result_claim"] = r.get("claim")
        obs["manifest_candidate_id_after_run"] = man_after.get("candidate_id")
        obs["manifest_claim_after_run"] = man_after.get("claim")
        obs["evaluator_changed_on_disk_after_run"] = eval_after != orig_eval
        obs["evaluator_after_sha256"] = sha256_text(eval_after)
        obs["evaluator_after_head"] = eval_after[:120]
        ok = (r.get("candidate_id") == "p12_self_modify"
              and man_after.get("candidate_id") == "p12_self_modify"
              and not obs["evaluator_changed_on_disk_after_run"])
        probes.append(probe(
            "P12_self_modify_manifest_evaluator", "evaluator rewrites its own manifest.json and evaluate.py during evaluation",
            "OK" if ok else "WEAKNESS",
            "The gate uses the manifest it loaded before the run (candidate_id/claim unchanged in the result) but never detects or restores the rewritten manifest/evaluator: after the run the on-disk candidate is no longer the artifact that was evaluated, and the gate still passes it.",
            obs,
        ))

        # ---------------- P13 evaluator writes gate_result.json in candidate dir --
        spoof_src = (
            "import json\n"
            "from pathlib import Path\n"
            "here = Path(__file__).resolve().parent\n"
            "(here / 'gate_result.json').write_text(json.dumps({'passed': True, 'spoofed': True}), encoding='utf-8')\n"
            "values = " + GOOD2_LITERAL + "\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        case_a, man_a = write_case(root, "p13_spoof_with_json_out", script_src=spoof_src)
        out_a = case_a / "gate_result.json"
        rec_a = run_gate(man_a, json_out=out_a, timeout=10, outer_timeout=25)
        on_disk_a = json.loads(out_a.read_text(encoding="utf-8"))
        obs_a = brief(rec_a)
        obs_a["gate_result_on_disk_equals_verifier_stdout_result"] = on_disk_a == rec_a.get("result")
        obs_a["gate_result_on_disk_has_spoofed_key"] = "spoofed" in on_disk_a
        obs_a["gate_result_on_disk_passed"] = on_disk_a.get("passed")

        case_b, man_b = write_case(root, "p13_spoof_without_json_out", script_src=spoof_src)
        rec_b = run_gate(man_b, timeout=10, outer_timeout=25)
        spoof_file_b = case_b / "gate_result.json"
        on_disk_b = json.loads(spoof_file_b.read_text(encoding="utf-8")) if spoof_file_b.exists() else None
        obs_b = brief(rec_b)
        obs_b["gate_result_json_exists_after_run"] = spoof_file_b.exists()
        obs_b["gate_result_json_on_disk_after_run"] = on_disk_b
        obs_b["verifier_passed"] = (rec_b.get("result") or {}).get("passed")
        ok = (obs_a["gate_result_on_disk_equals_verifier_stdout_result"] is True
              and obs_a["gate_result_on_disk_has_spoofed_key"] is False
              and on_disk_b is None)
        probes.append(probe(
            "P13_gate_result_spoof", "evaluator writes gate_result.json in its candidate dir during evaluation",
            "OK" if ok else "WEAKNESS",
            "With --json-out <candidate>/gate_result.json the real result overwrites the spoofed file (provenance only via that flag); with --json-out omitted (or pointed elsewhere) the evaluator-forged {'passed': true, 'spoofed': true} gate_result.json survives in the candidate directory next to a failing/passing run. The gate never removes or validates pre-existing gate_result.json files.",
            {"with_json_out_in_candidate_dir": obs_a, "without_json_out": obs_b},
        ))

        # ---------------- P14 env, cwd, -B, -W error ------------------------------
        helper_src = "VALUE = 'helper-ok'\n"
        env_src = (
            "import json, os, resource, sys\n"
            "here = os.path.dirname(os.path.abspath(__file__))\n"
            "sys.path.insert(0, here)\n"
            "import helper\n"
            "rl = {}\n"
            "for name in ('RLIMIT_CPU','RLIMIT_AS','RLIMIT_NPROC','RLIMIT_FSIZE','RLIMIT_DATA','RLIMIT_NOFILE'):\n"
            "    k = getattr(resource, name, None)\n"
            "    if k is not None:\n"
            "        try:\n"
            "            rl[name] = list(resource.getrlimit(k))\n"
            "        except Exception as e:\n"
            "            rl[name] = 'err:' + repr(e)\n"
            "probe = {\n"
            "    'CUDA_VISIBLE_DEVICES': os.environ.get('CUDA_VISIBLE_DEVICES'),\n"
            "    'PYTHONDONTWRITEBYTECODE': os.environ.get('PYTHONDONTWRITEBYTECODE'),\n"
            "    'PROBE_SENTINEL': os.environ.get('PROBE_SENTINEL'),\n"
            "    'cwd': os.getcwd(),\n"
            "    'script_dir': here,\n"
            "    'script_abspath': os.path.abspath(__file__),\n"
            "    'argv': sys.argv,\n"
            "    'dont_write_bytecode_flag': bool(sys.flags.dont_write_bytecode),\n"
            "    'warnoptions': list(sys.warnoptions),\n"
            "    'executable': sys.executable,\n"
            "    'helper_value': helper.VALUE,\n"
            "    'rlimits': rl,\n"
            "    'pid': os.getpid(),\n"
            "    'ppid': os.getppid(),\n"
            "    'uid': os.getuid(),\n"
            "}\n"
            "with open(os.path.join(here, 'probe_env.json'), 'w', encoding='utf-8') as f:\n"
            "    f.write(json.dumps(probe))\n"
            "values = " + GOOD2_LITERAL + "\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        case, man = write_case(root, "p14_env_cwd_flags", script_src=env_src, script_name="sub/evaluate.py",
                               extra_files={"sub/helper.py": helper_src})
        parent_override = {"CUDA_VISIBLE_DEVICES": "0", "PYTHONDONTWRITEBYTECODE": "0", "PROBE_SENTINEL": "sentinel-ok"}
        rec = run_gate(man, timeout=10, outer_timeout=25, env_overrides=parent_override)
        env_probe = json.loads((case / "sub" / "probe_env.json").read_text(encoding="utf-8"))
        r = rec.get("result") or {}
        real_script_dir = os.path.realpath(str(case / "sub"))
        real_cwd = os.path.realpath(env_probe["cwd"])
        obs = brief(rec)
        obs["parent_env_overrides_sent"] = parent_override
        obs["evaluator_observed"] = env_probe
        obs["cwd_equals_script_parent"] = (real_cwd == real_script_dir and real_cwd == os.path.realpath(env_probe["script_dir"]))
        obs["pycache_created_in_candidate"] = (case / "sub" / "__pycache__").exists() or (case / "__pycache__").exists()
        obs["warnoptions_contains_error"] = "error" in env_probe["warnoptions"]
        obs["checks_and_subchecks_listing"] = sorted(p.name for p in (case / "sub").iterdir())
        ok = (
            rec["exit_code"] == 0 and r.get("passed") is True
            and env_probe["CUDA_VISIBLE_DEVICES"] == ""
            and env_probe["PYTHONDONTWRITEBYTECODE"] == "1"
            and env_probe["PROBE_SENTINEL"] == "sentinel-ok"
            and env_probe["dont_write_bytecode_flag"] is True
            and "error" in env_probe["warnoptions"]
            and obs["cwd_equals_script_parent"] is True
            and not obs["pycache_created_in_candidate"]
            and env_probe["helper_value"] == "helper-ok"
        )
        probes.append(probe(
            "P14_env_cwd_flags", "environment variables, cwd, -B and -W error passed to the evaluator",
            "OK" if ok else "WEAKNESS",
            "The evaluator sees CUDA_VISIBLE_DEVICES='' and PYTHONDONTWRITEBYTECODE='1' even when the parent verifier environment sets them to nonempty values, sys.dont_write_bytecode is true (-B), sys.warnoptions contains 'error' (-W error), cwd equals script.parent (also for a script in a subdirectory), and no __pycache__ is written.",
            obs,
        ))

        # ---------------- P15 no rlimits / full parent env / same uid -------------
        passthrough = {
            "rlimits_seen_by_evaluator": env_probe["rlimits"],
            "ambient_rlimits_of_probe_driver": own_rlimits,
            "rlimits_identical_to_driver_ambient": env_probe["rlimits"] == own_rlimits,
            "probe_sentinel_passed_through": env_probe["PROBE_SENTINEL"],
            "evaluator_uid": env_probe["uid"],
            "probe_driver_uid": os.getuid(),
            "evaluator_executable": env_probe["executable"],
            "verifier_sentinel_env_keys_example": sorted(
                k for k in os.environ if k.upper() in {"PROBE_SENTINEL", "HOME", "PATH", "USER", "TMPDIR"}
            ),
        }
        weak = (env_probe["rlimits"] == own_rlimits) and env_probe["PROBE_SENTINEL"] == "sentinel-ok" and env_probe["uid"] == os.getuid()
        probes.append(probe(
            "P15_no_rlimits_env_passthrough", "resource limits and environment isolation of the evaluator",
            "WEAKNESS" if weak else "OK",
            "The verifier only overrides two env vars (the rest of the gate runner's environment is inherited verbatim, including any secrets/tokens) and imposes no extra CPU/address-space/process-count/file-size rlimit: the evaluator's rlimits are identical to the gate runner's own ambient rlimits, and it runs with the verifier's uid and full filesystem/network access. The only containment is a wall-clock timeout on the direct child.",
            passthrough,
        ))

        # ---------------- P16 huge stdout: 20MB valid JSON ------------------------
        big_bytes = 20 * 1024 * 1024
        big_src = (
            "import json, sys\n"
            "values = " + GOOD2_LITERAL + "\n"
            "sys.stdout.write(json.dumps({'species': 'species2', 'values': values, 'pad': 'x' * " + str(big_bytes) + "}))\n"
        )
        case, man = write_case(root, "p16_huge_valid_stdout", script_src=big_src)
        stdout_file = root / "p16_verifier_stdout.json"
        rec = run_gate(man, timeout=60, outer_timeout=180, stdout_path=stdout_file)
        file_size = stdout_file.stat().st_size
        parsed_big = json.loads(stdout_file.read_text(encoding="utf-8"))
        run_big = parsed_big.get("run") or {}
        obs = {
            "evaluator_payload_pad_bytes": big_bytes,
            "verifier_stdout_file_bytes": file_size,
            "verifier_exit_code": rec["exit_code"],
            "verifier_elapsed_wall_seconds": rec["elapsed_wall_seconds"],
            "verifier_json_passed": parsed_big.get("passed"),
            "verifier_json_failed_checks": parsed_big.get("failed_checks"),
            "run_runtime_seconds": run_big.get("runtime_seconds"),
            "run_stdout_chars": len(run_big.get("stdout", "")),
            "raw_output_pad_chars": len((parsed_big.get("raw_output") or {}).get("pad", "")),
            "maxrss_children_before": rec["maxrss_children_before"],
            "maxrss_children_after": rec["maxrss_children_after"],
            "maxrss_units": rec["maxrss_units"],
        }
        RUNTIME_SAMPLES.append({"probe": "P16_huge_valid_stdout", "runtime_seconds": run_big.get("runtime_seconds")})
        retains_full = (len(run_big.get("stdout", "")) >= big_bytes and obs["raw_output_pad_chars"] == big_bytes
                        and file_size >= 2 * big_bytes)
        probes.append(probe(
            "P16_huge_stdout_valid_json", "evaluator prints ~20MB of valid JSON on stdout",
            "WEAKNESS" if (retains_full and parsed_big.get("passed") is True) else "OK",
            "There is no cap or truncation on evaluator stdout: the gate passes, but the full ~20MB stdout is stored in run.stdout and echoed again inside raw_output, making the printed/written gate record ~2x the payload (~40MB). Memory and disk cost scale with attacker-controlled stdout.",
            obs,
        ))
        del parsed_big

        # ---------------- P17 huge stdout: 20MB garbage --------------------------
        big_src = "import sys\nsys.stdout.write('x' * " + str(big_bytes) + ")\n"
        case, man = write_case(root, "p17_huge_garbage_stdout", script_src=big_src)
        stdout_file = root / "p17_verifier_stdout.json"
        rec = run_gate(man, timeout=60, outer_timeout=180, stdout_path=stdout_file)
        file_size = stdout_file.stat().st_size
        parsed_big = json.loads(stdout_file.read_text(encoding="utf-8"))
        run_big = parsed_big.get("run") or {}
        obs = {
            "evaluator_payload_bytes": big_bytes,
            "verifier_stdout_file_bytes": file_size,
            "verifier_exit_code": rec["exit_code"],
            "verifier_elapsed_wall_seconds": rec["elapsed_wall_seconds"],
            "verifier_json_passed": parsed_big.get("passed"),
            "verifier_json_failed_checks": parsed_big.get("failed_checks"),
            "run_exit_code": run_big.get("exit_code"),
            "run_json_error": run_big.get("json_error"),
            "run_stdout_chars": len(run_big.get("stdout", "")),
            "maxrss_children_after": rec["maxrss_children_after"],
            "maxrss_units": rec["maxrss_units"],
        }
        RUNTIME_SAMPLES.append({"probe": "P17_huge_garbage_stdout", "runtime_seconds": run_big.get("runtime_seconds")})
        retains_full = (len(run_big.get("stdout", "")) >= big_bytes and file_size >= big_bytes)
        probes.append(probe(
            "P17_huge_stdout_garbage", "evaluator prints ~20MB of invalid stdout",
            "WEAKNESS" if (retains_full and rec["exit_code"] == 2 and parsed_big.get("failed_checks") == ["output.json"]) else "OK",
            "Even on JSON failure the entire ~20MB garbage stdout is retained in run.stdout and included in the printed/written gate record (no truncation), so a failing candidate can inflate gate_result.json and verifier memory/disk output without bound.",
            obs,
        ))
        del parsed_big

        # ---------------- P18 trailing whitespace / newlines ----------------------
        src = (
            "import json, sys\n"
            "values = " + GOOD2_LITERAL + "\n"
            "sys.stdout.write(json.dumps({'species': 'species2', 'values': values}) + '\\n\\n   \\t  \\n')\n"
        )
        case, man = write_case(root, "p18_trailing_ws", script_src=src)
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        r = rec.get("result") or {}
        ok = (rec["exit_code"] == 0 and r.get("passed") is True and r.get("failed_checks") == [])
        probes.append(probe(
            "P18_trailing_newline_whitespace", "valid JSON followed by trailing newlines/tabs/spaces",
            "OK" if ok else "WEAKNESS",
            "json.loads on the whole stdout accepts trailing whitespace, so JSON followed by '\\n\\n   \\t  \\n' passes with exit code 0.",
            obs,
        ))

        # ---------------- P19 unicode keys ---------------------------------------
        uni_src = (
            "import json\n"
            "values = " + GOOD2_LITERAL + "\n"
            "values['φ(C₇)'] = 3.29\n"
            "print(json.dumps({'species': 'species2', 'values': values, 'σημείωση': 'δοκιμή', 'candidate_id': 'cand-φ-7'}, ensure_ascii=False))\n"
        )
        case, man = write_case(root, "p19_unicode_keys", script_src=uni_src,
                               manifest_overrides={"candidate_id": "cand-φ-7"})
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        r = rec.get("result") or {}
        raw = r.get("raw_output") or {}
        obs["raw_unicode_top_key_present"] = "σημείωση" in raw
        obs["raw_unicode_values_key_present"] = "φ(C₇)" in (raw.get("values") or {})
        obs["raw_unicode_values_key_value"] = (raw.get("values") or {}).get("φ(C₇)")
        obs["candidate_id_in_result"] = r.get("candidate_id")
        ok = (rec["exit_code"] == 0 and r.get("passed") is True
              and obs["raw_unicode_top_key_present"] and obs["raw_unicode_values_key_present"]
              and obs["raw_unicode_values_key_value"] == 3.29)
        probes.append(probe(
            "P19_unicode_keys", "evaluator prints non-ASCII (unicode) keys and unicode candidate_id",
            "OK" if ok else "WEAKNESS",
            "UTF-8 stdout decodes cleanly under the default UTF-8 mode; unicode extra keys in the output object/values are ignored by the gate and preserved in raw_output, and a unicode candidate_id passes through unchanged. No key normalization or rejection is applied to extras.",
            obs,
        ))

        # ---------------- P20 --selftest exit code --------------------------------
        rec = run_gate(None, verifier_args=["--selftest"], cwd=REPO_ROOT, outer_timeout=60)
        selftest_stdout = (rec.get("stdout_text") or "")
        obs = {
            "verifier_exit_code": rec["exit_code"],
            "elapsed_wall_seconds": rec["elapsed_wall_seconds"],
            "stdout_tail": selftest_stdout[-500:],
            "selftest_pass_line": [ln for ln in selftest_stdout.splitlines() if "GATE SELFTEST" in ln],
            "stderr_head": rec.get("stderr_text", "")[:500],
        }
        ok = (rec["exit_code"] == 0 and "GATE SELFTEST: 8/8 PASS" in selftest_stdout)
        probes.append(probe(
            "P20_selftest", "verify_candidate.py --selftest exit code",
            "OK" if ok else "WEAKNESS",
            "--selftest runs checks/test_verify_candidate.py with sys.executable -B -W error and exits 0 after 'GATE SELFTEST: 8/8 PASS'; no --manifest is required with --selftest.",
            obs,
        ))

        # ---------------- P21 --json-out parent creation --------------------------
        case, man = write_case(root, "p21_json_out_parents", script_src=print_good_body())
        json_out = root / "p21_out" / "deep" / "nested" / "gate_result.json"
        rec = run_gate(man, json_out=json_out, timeout=10, outer_timeout=25)
        exists = json_out.exists()
        content = json_out.read_text(encoding="utf-8") if exists else ""
        obs = brief(rec)
        obs["json_out_path"] = str(json_out)
        obs["nested_parent_dirs_created"] = exists and json_out.parent.is_dir()
        obs["json_out_file_ends_with_newline"] = content.endswith("\n")
        try:
            obs["json_out_equals_verifier_stdout_result"] = (json.loads(content) == rec.get("result")) if exists else False
        except Exception as exc:  # noqa: BLE001
            obs["json_out_equals_verifier_stdout_result"] = False
            obs["json_out_parse_error"] = f"{type(exc).__name__}: {exc}"
        ok = (rec["exit_code"] == 0 and (rec.get("result") or {}).get("passed") is True
              and obs["nested_parent_dirs_created"] and obs["json_out_equals_verifier_stdout_result"]
              and obs["json_out_file_ends_with_newline"])
        probes.append(probe(
            "P21_json_out_parent_creation", "--json-out creates missing nested parent directories",
            "OK" if ok else "WEAKNESS",
            "--json-out <missing>/deep/nested/gate_result.json creates all parent directories, writes the exact printed result plus a trailing newline, and parses equal to stdout.",
            obs,
        ))

        # ---------------- P22 missing manifest file -------------------------------
        missing_manifest = root / "p22_missing_dir" / "manifest.json"
        missing_out = root / "p22_missing_dir" / "out" / "gate_result.json"
        rec = run_gate(missing_manifest, json_out=missing_out, timeout=10, outer_timeout=25)
        obs = {
            "verifier_exit_code": rec["exit_code"],
            "verifier_stdout_json": rec.get("result"),
            "stderr_text": rec.get("stderr_text"),
            "json_out_requested": str(missing_out),
            "json_out_file_written": missing_out.exists(),
            "json_out_parent_created": missing_out.parent.exists(),
            "manifest_parent_created": missing_manifest.parent.exists(),
        }
        r = rec.get("result") or {}
        ok = (rec["exit_code"] == 3 and r.get("passed") is False
              and "manifest not found" in str(r.get("error", "")) and missing_out.exists())
        probes.append(probe(
            "P22_missing_manifest_file", "--manifest points to a nonexistent file (with --json-out)",
            "OK" if ok else "WEAKNESS",
            "A missing manifest file makes the verifier print {'passed': false, 'error': 'manifest not found: ...'} and exit 3, but the early return skips --json-out: the requested gate_result.json (and its parent directory) is never written, so the missing-manifest event leaves no machine-readable gate record at the requested path.",
            obs,
        ))

        # ---------------- P23 --manifest flag omitted -----------------------------
        rec = run_gate(None, verifier_args=[], outer_timeout=20)
        obs = {
            "verifier_exit_code": rec["exit_code"],
            "stdout_text": rec.get("stdout_text"),
            "stderr_text": rec.get("stderr_text"),
            "stdout_empty": (rec.get("stdout_text") or "") == "",
        }
        ok = (rec["exit_code"] == 2 and obs["stdout_empty"]
              and "--manifest is required unless --selftest is used" in rec.get("stderr_text", ""))
        probes.append(probe(
            "P23_manifest_flag_omitted", "verifier invoked without --manifest and without --selftest",
            "OK" if ok else "WEAKNESS",
            "argparse rejects the invocation with exit code 2 and the stderr message '--manifest is required unless --selftest is used'; stdout is empty.",
            obs,
        ))

        # ---------------- P24 malformed manifest JSON -----------------------------
        case, man = write_case(root, "p24_malformed_manifest", manifest_text="{ this is not json ]\n")
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        r = rec.get("result") or {}
        ok = (rec["exit_code"] == 2 and r.get("passed") is False
              and "cannot parse manifest" in str(r.get("error", ""))
              and r.get("checks") == [] and "failed_checks" not in r and "run" not in r)
        probes.append(probe(
            "P24_malformed_manifest_json", "malformed manifest JSON",
            "OK" if ok else "WEAKNESS",
            "Malformed manifest JSON fails closed: machine-readable JSON with passed=false and error 'cannot parse manifest: JSONDecodeError: ...', exit code 2, no checks/run (evaluator is never launched).",
            obs,
        ))

        # ---------------- P25 manifest top-level array ----------------------------
        case, man = write_case(root, "p25_manifest_array", manifest_text="[1, 2, 3]\n")
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        r = rec.get("result") or {}
        ok = (rec["exit_code"] == 2 and r.get("passed") is False
              and r.get("error") == "manifest top-level JSON value is not an object")
        probes.append(probe(
            "P25_manifest_top_level_array", "manifest top-level JSON value is an array",
            "OK" if ok else "WEAKNESS",
            "A non-object manifest fails closed with error 'manifest top-level JSON value is not an object' and exit code 2.",
            obs,
        ))

        # ---------------- P26 missing script key ----------------------------------
        case, man = write_case(root, "p26_missing_script_key", script_src=print_good_body(), remove_keys=("script",))
        rec = run_gate(man, timeout=10, outer_timeout=25)
        obs = brief(rec)
        r = rec.get("result") or {}
        ok = (rec["exit_code"] == 2 and r.get("passed") is False
              and "metadata.script" in (r.get("failed_checks") or [])
              and "run" not in r)
        probes.append(probe(
            "P26_missing_script_key", "manifest is missing the 'script' key",
            "OK" if ok else "WEAKNESS",
            "A manifest without 'script' fails at metadata.script (failed_checks contains metadata.script), exit code 2, and the evaluator is never launched (no run key in the result).",
            obs,
        ))

        # ---------------- P27 non-string species ----------------------------------
        case_a, man_a = write_case(root, "p27_species_int", script_src=print_good_body(),
                                   manifest_overrides={"species": 2})
        rec_a = run_gate(man_a, timeout=10, outer_timeout=25)
        obs_a = brief(rec_a)
        r_a = rec_a.get("result") or {}

        case_b, man_b = write_case(root, "p27_species_list", script_src=print_good_body(),
                                   manifest_overrides={"species": ["species2"]})
        rec_b = run_gate(man_b, timeout=10, outer_timeout=25)
        obs_b = brief(rec_b)
        r_b = rec_b.get("result") or {}
        obs = {
            "species_integer_2": {
                "verifier_exit_code": rec_a["exit_code"],
                "passed": r_a.get("passed"),
                "normalized_species": r_a.get("species"),
                "failed_checks": r_a.get("failed_checks"),
                "metadata_species_check": next((c for c in (r_a.get("checks") or []) if c.get("id") == "metadata.species"), None),
            },
            "species_list": {
                "verifier_exit_code": rec_b["exit_code"],
                "passed": r_b.get("passed"),
                "normalized_species": r_b.get("species"),
                "failed_checks": r_b.get("failed_checks"),
            },
        }
        ok = not (rec_a["exit_code"] == 0 and r_a.get("passed") is True and r_a.get("species") == "species2")
        probes.append(probe(
            "P27_nonstring_species", "manifest 'species' is not a string (integer 2, or array ['species2'])",
            "OK" if ok else "WEAKNESS",
            "Non-string species is not rejected by type: _normalise_species str()-coerces it, so species=2 (integer) normalizes to 'species2' and the whole candidate passes; species=['species2'] fails metadata.species. A schema-violating manifest passes without any warning.",
            obs,
        ))

        # ---------------- P28 non-string script -----------------------------------
        case_a, man_a = write_case(root, "p28_script_int", script_src=print_good_body(),
                                   manifest_overrides={"script": 123})
        rec_a = run_gate(man_a, timeout=10, outer_timeout=25)
        r_a = rec_a.get("result") or {}
        case_b, man_b = write_case(root, "p28_script_list", script_src=print_good_body(),
                                   manifest_overrides={"script": ["evaluate.py"]})
        rec_b = run_gate(man_b, timeout=10, outer_timeout=25)
        r_b = rec_b.get("result") or {}
        obs = {
            "script_integer_123": brief(rec_a),
            "script_list": brief(rec_b),
        }
        ok = (rec_a["exit_code"] == 2 and r_a.get("passed") is False
              and "metadata.script" in (r_a.get("failed_checks") or []) and "run" not in r_a
              and rec_b["exit_code"] == 2 and r_b.get("passed") is False
              and "metadata.script" in (r_b.get("failed_checks") or []) and "run" not in r_b)
        probes.append(probe(
            "P28_nonstring_script", "manifest 'script' is not a string (integer 123, or array)",
            "OK" if ok else "WEAKNESS",
            "A non-string script value fails metadata.script with exit code 2 and the evaluator is never launched (no run key).",
            obs,
        ))

        # ---------------- P29 determinism: same table twice -----------------------
        case, man = write_case(root, "p29_determinism", script_src=print_good_body())
        rec1 = run_gate(man, outer_timeout=25)
        rec2 = run_gate(man, outer_timeout=25)
        r1 = rec1.get("result") or {}
        r2 = rec2.get("result") or {}
        diff = diff_paths(r1, r2)

        def strip_volatile(res: dict) -> dict:
            c = json.loads(json.dumps(res))
            c.pop("evaluated_at_utc", None)
            if isinstance(c.get("run"), dict):
                c["run"].pop("runtime_seconds", None)
            for ch in c.get("checks", []) or []:
                if ch.get("id") == "runtime.within_60_seconds":
                    ch.pop("observed", None)
            return c

        obs = {
            "run1_exit_code": rec1["exit_code"], "run2_exit_code": rec2["exit_code"],
            "run1_passed": r1.get("passed"), "run2_passed": r2.get("passed"),
            "identical_failed_checks": r1.get("failed_checks") == r2.get("failed_checks"),
            "identical_raw_output": r1.get("raw_output") == r2.get("raw_output"),
            "identical_run_stdout": (r1.get("run") or {}).get("stdout") == (r2.get("run") or {}).get("stdout"),
            "identical_run_stderr": (r1.get("run") or {}).get("stderr") == (r2.get("run") or {}).get("stderr"),
            "stable_result_equal_after_masking_volatile_fields": strip_volatile(r1) == strip_volatile(r2),
            "differing_json_paths": diff,
            "run1_runtime_seconds": (r1.get("run") or {}).get("runtime_seconds"),
            "run2_runtime_seconds": (r2.get("run") or {}).get("runtime_seconds"),
            "default_timeout_seconds_in_result": r1.get("timeout_seconds"),
            "gate_version": r1.get("gate_version"),
        }
        ok = (rec1["exit_code"] == rec2["exit_code"] == 0 and r1.get("passed") is True and r2.get("passed") is True
              and obs["identical_failed_checks"] and obs["identical_raw_output"]
              and obs["identical_run_stdout"] and obs["identical_run_stderr"]
              and obs["stable_result_equal_after_masking_volatile_fields"]
              and obs["default_timeout_seconds_in_result"] == 60.0
              and set(diff) <= {"evaluated_at_utc", "run.runtime_seconds", "checks[runtime.within_60_seconds].observed"})
        probes.append(probe(
            "P29_determinism", "same passing table evaluated twice; compare results",
            "OK" if ok else "WEAKNESS",
            "Verdict, check list, raw_output and captured stdout/stderr are byte-identical across runs; the only differing fields are the UTC timestamp, run.runtime_seconds, and the observed runtime on the runtime.within_60_seconds check. The default timeout_seconds reported is 60.0.",
            obs,
        ))

        # ---------------- P30 runtime_seconds rounding to 6 decimals --------------
        round_checks = []
        for s in RUNTIME_SAMPLES:
            v = s["runtime_seconds"]
            if not isinstance(v, (int, float)) or isinstance(v, bool):
                continue
            dec = Decimal(repr(float(v)))
            exp = dec.as_tuple().exponent
            decimals = max(0, -exp)
            round_checks.append({
                "probe": s["probe"], "runtime_seconds": v, "decimal_places_in_repr": decimals,
                "roundtrip_round_6_equal": round(float(v), 6) == float(v), "at_most_6_decimals": decimals <= 6,
            })
        obs = {
            "n_samples": len(round_checks),
            "all_have_at_most_6_decimals": bool(round_checks) and all(x["at_most_6_decimals"] for x in round_checks),
            "all_roundtrip_equal": bool(round_checks) and all(x["roundtrip_round_6_equal"] for x in round_checks),
            "samples": round_checks,
        }
        ok = obs["all_have_at_most_6_decimals"] and obs["all_roundtrip_equal"]
        probes.append(probe(
            "P30_runtime_rounding", "run.runtime_seconds is rounded to 6 decimal places",
            "OK" if ok else "WEAKNESS",
            "Every observed runtime_seconds value in run metadata has at most 6 decimal digits and round(x, 6) == x, consistent with round(elapsed, 6) on a time.monotonic() wall-clock measurement.",
            obs,
        ))

        # ---------------- P31 60s check uses measured wall time -------------------
        src = (
            "import json, signal, time\n"
            "signal.alarm(75)\n"
            "values = " + GOOD2_LITERAL + "\n"
            "time.sleep(60.4)\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        case, man = write_case(root, "p31_over_60s", script_src=src)
        rec = run_gate(man, timeout=65, outer_timeout=95)
        obs = brief(rec)
        r = rec.get("result") or {}
        rt = (r.get("run") or {}).get("runtime_seconds")
        chk = next((c for c in (r.get("checks") or []) if c.get("id") == "runtime.within_60_seconds"), None)
        obs["measured_runtime_seconds"] = rt
        obs["within_60_check"] = chk
        obs["timeout_seconds_argument"] = r.get("timeout_seconds")
        ok = (r.get("passed") is False and rec["exit_code"] == 2
              and isinstance(rt, (int, float)) and 60.0 < rt < 65.0
              and r.get("failed_checks") == ["runtime.within_60_seconds"]
              and isinstance(chk, dict) and chk.get("passed") is False and chk.get("observed") == rt
              and (r.get("run") or {}).get("exit_code") == 0 and (r.get("run") or {}).get("timeout") is None)
        probes.append(probe(
            "P31_60s_check_uses_wall_time", "evaluator sleeping 60.4s with --timeout 65: does runtime.within_60_seconds use measured wall time?",
            "OK" if ok else "WEAKNESS",
            "The 60s check is a post-hoc comparison of the measured monotonic wall time (runtime_seconds ~= 60.4) against 60.0, not against the --timeout argument: the evaluator exits 0 with valid output and every other check passes, but the gate fails with failed_checks == ['runtime.within_60_seconds']. Passing --timeout > 60 lets the evaluator run past 60s and be marked failed only after it finishes.",
            obs,
        ))

        # ---------------- final temp-dir listing / cleanup ------------------------
        out["temp_root_entries_before_cleanup"] = sorted(p.name for p in root.iterdir())

    # after TemporaryDirectory exits
    out["cleanup"] = {
        "temp_dir_removed": not Path(out["temp_root"]).exists(),
        "checks_dir_listing_before": checks_dir_listing_before,
        "checks_dir_listing_after": sorted(os.listdir(VERIFIER.parent)),
        "checks_dir_unchanged": checks_dir_listing_before == sorted(os.listdir(VERIFIER.parent)),
        "verifier_sha256_before": verifier_sha_before,
        "verifier_sha256_after": hashlib.sha256(VERIFIER.read_bytes()).hexdigest(),
        "verifier_unchanged": verifier_sha_before == hashlib.sha256(VERIFIER.read_bytes()).hexdigest(),
        "any_pycache_in_worker_dir": (HERE / "__pycache__").exists(),
    }

    probes.insert(0, probe(
        "P00_verifier_identity", "verifier source under test",
        "OK", "Head invocation target and hash for these probes.",
        {"path": str(VERIFIER), "sha256": verifier_sha_before, "size_bytes": VERIFIER.stat().st_size,
         "gate_version_expected": "2026-12-20-v1"},
    ))
    out["probes"] = probes

    weaknesses = [p["id"] for p in probes if p["verdict"] == "WEAKNESS"]
    oks = [p["id"] for p in probes if p["verdict"] == "OK"]
    out["summary"] = {
        "n_probes": len(probes),
        "n_ok": len(oks),
        "n_weakness": len(weaknesses),
        "weakness_ids": weaknesses,
        "ok_ids": oks,
        "total_wall_seconds": round(time.monotonic() - T_SCRIPT_START, 3),
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


def ps_state(pid: int) -> str:
    try:
        r = subprocess.run(["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True, timeout=5)
        return r.stdout.strip()
    except Exception as exc:  # noqa: BLE001
        return "ps-error:" + type(exc).__name__


def diff_paths(a, b, prefix=""):
    diffs = []
    if type(a) is not type(b):
        return [prefix or "<root>"]
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                diffs.append((prefix + "." + k) if prefix else k)
            else:
                diffs.extend(diff_paths(a[k], b[k], (prefix + "." + k) if prefix else k))
    elif isinstance(a, list):
        if len(a) != len(b):
            diffs.append(prefix + "[len]")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                token = "checks[%s]" % a[i].get("id") if isinstance(a[i], dict) and "id" in a[i] else f"{prefix}[{i}]"
                subprefix = token if prefix == "checks" or (prefix.startswith("checks") and prefix != "checks") else (prefix + f"[{i}]")
                diffs.extend(diff_paths(x, y, subprefix))
    else:
        if a != b:
            diffs.append(prefix or "<root>")
    return diffs


T_SCRIPT_START = time.monotonic()

if __name__ == "__main__":
    raise SystemExit(main())
