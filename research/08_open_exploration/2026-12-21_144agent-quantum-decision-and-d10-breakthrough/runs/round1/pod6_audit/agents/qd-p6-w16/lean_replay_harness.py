#!/usr/bin/env python3
"""Deterministic fresh pinned-Lean-4.32.2 replay harness (qd-pod6/qd-p6-w16).

Purpose
-------
Independently replay every declaration of a `lean_module` manifest with a
hard-pinned Lean 4.32.2 binary, in the same canonical way as the active
`--rerun-lean` path of `checks/verify_lower_and_quantum.py` (v1.1.0), and
record per-declaration axioms, replay exit codes and baseline-init results
deterministically.  Optionally cross-checks each manifest against the shared
verifier's own `--rerun-lean` report.

It never writes next to a manifest or edits any other pod's files.  Fresh
replay happens in a TemporaryDirectory (inherits TMPDIR) that is deleted
before return.  Optional replay logs are written only under `--log-dir`.

Usage
-----
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    lean_replay_harness.py --manifest PATH [--manifest PATH ...] \
        [--scan-dir DIR ...] [--log-dir DIR] [--json-out PATH] \
        [--timeout SECONDS] [--no-verifier] [--verifier PATH]

Exit codes: 0 iff every requested manifest (and scan dir) passes; 1 if any
manifest/scan fails; 2 on CLI/IO usage errors.  stdout is one sorted-key JSON
document with no timestamps or wall-clock fields.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

TOOL = "lean_replay_harness.py"
VERSION = "1.0.0"

LEAN_VERSION_REQUIRED = "4.32.2"
LEAN_EXPECTED_COMMIT = "f3b06c705e6c85f5314019d5d3baab0fec5b580c"
LEAN_PINNED_SHA256 = "1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554"
ALLOWED_AXIOMS = ("propext", "Classical.choice", "Quot.sound")
ALLOWED_AXIOMS_SET = frozenset(ALLOWED_AXIOMS)
LEAN_DECL_NAME_RE = re.compile(r"^[\w][\w'.]*$", re.UNICODE)
LEAN_SOURCE_BASENAME_RE = re.compile(r"^[A-Za-z0-9_.-]+\.lean$")
_LEAN_VERSION_RE = re.compile(r"(?<![0-9.])4\.32\.2(?![0-9.])")

# Default verifier is the campaign's copied v1.1.0 at <campaign>/checks/.
_THIS = Path(__file__).resolve()
DEFAULT_VERIFIER = _THIS.parents[5] / "checks" / "verify_lower_and_quantum.py"


class InputError(ValueError):
    """Strict input/parse error."""


# ---------------------------------------------------------------------------
# Strict JSON / hashing / small helpers (stdlib only)
# ---------------------------------------------------------------------------

def _reject_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise InputError(f"duplicate JSON object key: {key!r}")
        out[key] = value
    return out


def _reject_constant(token):
    raise InputError(f"non-finite JSON constant rejected: {token}")


def loads_strict(raw: bytes):
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise InputError(f"invalid UTF-8: {exc}") from exc
    try:
        return json.loads(text, object_pairs_hook=_reject_duplicate_keys,
                          parse_constant=_reject_constant)
    except InputError:
        raise
    except (json.JSONDecodeError, ValueError, RecursionError) as exc:
        raise InputError(f"invalid JSON: {exc}") from exc


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    try:
        with open(path, "rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                h.update(chunk)
    except Exception:
        return ""
    return h.hexdigest()


def is_int(value) -> bool:
    return type(value) is int


def is_nonempty_str(value) -> bool:
    return isinstance(value, str) and bool(value.strip())


def safe_read_bytes(path: Path):
    try:
        return path.read_bytes(), None
    except Exception as exc:
        return None, f"{type(exc).__name__}: {exc}"


def resolve_existing(base: Path, rel_path: str) -> Path:
    """Mirror the shared verifier's path resolution.

    Absolute paths are used verbatim.  Relative paths are tried against the
    manifest directory first, then up to 8 ancestor directories.
    """
    p = Path(rel_path)
    if p.is_absolute():
        return p
    cand = base / p
    if cand.exists():
        return cand
    cur = base
    for _ in range(8):
        if cur.parent == cur:
            break
        cur = cur.parent
        cand = cur / p
        if cand.exists():
            return cand
    return base / p


def display_path(path: Path) -> str:
    try:
        return os.path.relpath(str(path), os.getcwd())
    except Exception:
        return str(path)


class Checks:
    def __init__(self):
        self.items = []

    def add(self, name: str, ok: bool, detail=None) -> bool:
        entry = {"name": name, "ok": bool(ok)}
        if detail is not None:
            entry["detail"] = detail
        self.items.append(entry)
        return bool(ok)

    def ok(self) -> bool:
        return all(item["ok"] for item in self.items)

    def failures(self):
        return [item for item in self.items if not item["ok"]]


# ---------------------------------------------------------------------------
# Pinned Lean discovery (strict hash + version + githash)
# ---------------------------------------------------------------------------

def _base_env(tmpdir: str) -> dict:
    """Exactly the sanitized environment used by the verifier's replay."""
    return {
        "HOME": os.environ.get("HOME", ""),
        "PATH": "/usr/bin:/bin",
        "TMPDIR": tmpdir,
        "LANG": "en_US.UTF-8",
        "LC_ALL": "en_US.UTF-8",
    }


def _run(cmd, cwd: Path, env: dict, timeout):
    """Run a subprocess; return a bytes-oriented result without raising."""
    try:
        proc = subprocess.run(
            cmd, cwd=str(cwd), env=env, capture_output=True,
            timeout=(timeout if timeout and timeout > 0 else None),
        )
        return {
            "spawned": True, "returncode": proc.returncode,
            "stdout": proc.stdout or b"", "stderr": proc.stderr or b"",
            "timed_out": False, "error": None,
        }
    except subprocess.TimeoutExpired as exc:
        out = exc.stdout if isinstance(exc.stdout, bytes) else (exc.stdout or "").encode()
        err = exc.stderr if isinstance(exc.stderr, bytes) else (exc.stderr or "").encode()
        return {
            "spawned": True, "returncode": None, "stdout": out, "stderr": err,
            "timed_out": True, "error": f"timeout after {timeout}s",
        }
    except Exception as exc:
        return {
            "spawned": False, "returncode": None, "stdout": b"", "stderr": b"",
            "timed_out": False, "error": f"{type(exc).__name__}: {exc}",
        }


def resolve_pinned_lean(explicit=None):
    """Return (path, identity, tried) for a binary matching ALL pin facts.

    Unlike the verifier's `_find_pinned_lean` (which only requires
    `--short-version == 4.32.2`), this requires the exact sha256, githash and
    short-version.  In particular the elan proxy `/opt/homebrew/bin/lean` is
    rejected: its sha256 differs and its version depends on cwd.
    """
    if explicit is not None:
        candidates = [Path(explicit)]
    else:
        candidates = [
            Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.32.2" / "bin" / "lean",
            Path("/opt/homebrew/bin/lean"),
        ]
    probe_dir = str(Path("/"))
    probe_env = {
        "HOME": os.environ.get("HOME", ""),
        "PATH": "/usr/bin:/bin",
        "LANG": "en_US.UTF-8",
        "LC_ALL": "en_US.UTF-8",
    }
    tried = []
    for cand in candidates:
        info = {"path": str(cand), "exists": cand.is_file()}
        if not cand.is_file():
            info["reasons"] = ["missing"]
            tried.append(info)
            continue
        info["sha256"] = sha256_file(cand)
        vres = _run([str(cand), "--short-version"], Path(probe_dir), probe_env, 120)
        gres = _run([str(cand), "--githash"], Path(probe_dir), probe_env, 120)
        info["version"] = vres["stdout"].decode("utf-8", "replace").strip() if vres["returncode"] == 0 else None
        info["githash"] = gres["stdout"].decode("utf-8", "replace").strip() if gres["returncode"] == 0 else None
        reasons = []
        if info["sha256"] != LEAN_PINNED_SHA256:
            reasons.append("sha256_mismatch")
        if info["version"] != LEAN_VERSION_REQUIRED:
            reasons.append("short_version_mismatch")
        if info["githash"] != LEAN_EXPECTED_COMMIT:
            reasons.append("githash_mismatch")
        info["reasons"] = reasons
        tried.append(info)
        if not reasons:
            return cand, {
                "path": str(cand), "sha256": info["sha256"],
                "version": info["version"], "githash": info["githash"],
                "commit": info["githash"], "resolved_symlink": str(cand.resolve()),
            }, tried
    return None, None, tried


# ---------------------------------------------------------------------------
# Strict `#print axioms` grammar and Lean --json message parsing
# ---------------------------------------------------------------------------

_AXIOM_MSG_NONE_RE = re.compile(r"^'(?P<name>[^\n]+)' does not depend on any axioms[ \t]*$")
_AXIOM_MSG_DEP_RE = re.compile(
    r"^'(?P<name>[^\n]+)' depends on axioms: \[(?P<body>(?:.|\n)*?)\][ \t]*$", re.DOTALL
)


def parse_axiom_message(data: str):
    """Strictly parse one `#print axioms` message data string.

    Returns (ok, name, tuple_of_axioms, error).  Mirrors the grammar enforced
    by the active verifier: empty `[]` and malformed lists fail closed.
    """
    s = data.strip()
    m = _AXIOM_MSG_NONE_RE.fullmatch(s)
    if m:
        return True, m.group("name"), (), None
    m = _AXIOM_MSG_DEP_RE.fullmatch(s)
    if m:
        body = m.group("body").strip()
        if body == "":
            return False, m.group("name"), None, "empty axiom list cannot be emitted by Lean"
        axioms = []
        for tok in re.split(r",\s*", body):
            tok = tok.strip()
            if not tok or "[" in tok or "]" in tok or "\n" in tok:
                return False, m.group("name"), None, f"malformed axiom token {tok!r}"
            axioms.append(tok)
        return True, m.group("name"), tuple(sorted(set(axioms))), None
    if "depends on axioms" in s:
        return False, None, None, "does not match strict axiom grammar"
    return False, None, None, "not an axiom message"


def parse_lean_json_messages(stdout_bytes: bytes):
    """Parse `lean --json` JSONL stdout into (messages, problems)."""
    text = stdout_bytes.decode("utf-8", errors="replace")
    msgs = []
    problems = []
    for lineno, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        try:
            obj = json.loads(line)
        except Exception as exc:
            problems.append({"code": "replay_json_parse", "line": lineno, "error": str(exc)})
            continue
        if not isinstance(obj, dict) or not isinstance(obj.get("data"), str) or "severity" not in obj:
            problems.append({"code": "replay_json_shape", "line": lineno})
            continue
        msgs.append(obj)
    return msgs, problems


def _all_axiom_results(msgs):
    """Strict results across every information message; report conflicts."""
    parsed = {}
    conflicts = []
    for m in msgs:
        if m.get("severity") != "information":
            continue
        ok, name, axioms, _err = parse_axiom_message(str(m.get("data", "")))
        if not ok:
            continue
        tup = tuple(sorted(set(axioms)))
        if name in parsed:
            if parsed[name] != tup:
                conflicts.append({
                    "code": "conflicting_duplicate_axiom_results", "name": name,
                    "previous": list(parsed[name]), "new": list(tup),
                })
            continue
        parsed[name] = tup
    return parsed, conflicts


def _augment_source_with_prints(source_text: str, declarations):
    augmented = source_text
    if not augmented.endswith("\n"):
        augmented += "\n"
    augmented += "\n"
    line_map = {}
    for decl in declarations:
        line_map[decl] = augmented.count("\n") + 1
        augmented += f"#print axioms {decl}\n"
    return augmented, line_map


# ---------------------------------------------------------------------------
# Canonical fresh replay (mirrors the active verifier --rerun-lean path)
# ---------------------------------------------------------------------------

def replay_file(lean_bin: Path, source_name: str, source_bytes: bytes,
                declarations, timeout):
    """Fresh pinned replay of one Lean source file with appended #print axioms."""
    problems = []
    basename = Path(source_name).name
    empty = {
        "parsed": {}, "problems": [], "returncode": None, "timed_out": False,
        "stdout": b"", "stderr": b"", "messages": 0, "line_map": {},
        "spawn_error": None,
    }
    if not LEAN_SOURCE_BASENAME_RE.fullmatch(basename):
        return {**empty, "problems": [{"code": "bad_source_basename", "basename": basename}]}
    try:
        source_text = source_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        return {**empty, "problems": [{"code": "source_not_utf8", "error": str(exc)}]}
    for decl in declarations:
        if not LEAN_DECL_NAME_RE.fullmatch(decl):
            problems.append({"code": "unsafe_declaration_name", "name": decl})
    if problems:
        return {**empty, "problems": problems}
    augmented, line_map = _augment_source_with_prints(source_text, declarations)
    with tempfile.TemporaryDirectory(prefix="qd_p6_w16_replay_") as td:
        td_path = Path(td)
        (td_path / basename).write_bytes(augmented.encode("utf-8"))
        res = _run([str(lean_bin), "--json", "--trust=0", basename],
                   td_path, _base_env(td), timeout)
    out = {
        "parsed": {}, "problems": [], "returncode": res["returncode"],
        "timed_out": res["timed_out"], "stdout": res["stdout"],
        "stderr": res["stderr"], "messages": 0, "line_map": line_map,
        "spawn_error": res["error"] if not res["spawned"] else None,
    }
    if res["timed_out"]:
        out["problems"].append({"code": "replay_timeout", "timeout": timeout})
        return out
    if not res["spawned"]:
        out["problems"].append({"code": "replay_exec_error", "error": res["error"]})
        return out
    if res["returncode"] != 0:
        out["problems"].append({
            "code": "replay_exit_nonzero", "returncode": res["returncode"],
            "stdout_tail": res["stdout"].decode("utf-8", "replace")[-500:],
        })
    if res["stderr"]:
        out["problems"].append({
            "code": "replay_stderr_nonempty",
            "stderr_tail": res["stderr"].decode("utf-8", "replace")[-500:],
        })
    msgs, jprobs = parse_lean_json_messages(res["stdout"])
    out["messages"] = len(msgs)
    out["problems"].extend(jprobs)
    by_line = {}
    for m in msgs:
        pos = m.get("pos") if isinstance(m.get("pos"), dict) else {}
        line = pos.get("line")
        by_line.setdefault(line, []).append(m)
        if m.get("severity") == "error":
            out["problems"].append({
                "code": "replay_error_message", "line": line,
                "data": str(m.get("data", ""))[:300],
            })
        if m.get("kind") == "hasSorry" or (
            m.get("severity") == "warning" and "sorry" in str(m.get("data", "")).lower()
        ):
            out["problems"].append({
                "code": "replay_sorry_warning", "line": line,
                "data": str(m.get("data", ""))[:300],
            })
    replay_parsed = {}
    for decl, line in line_map.items():
        found = by_line.get(line, [])
        infos = []
        for m in found:
            if m.get("severity") != "information":
                continue
            ok, name, axioms, _err = parse_axiom_message(str(m.get("data", "")))
            if ok and name == decl:
                infos.append((name, axioms))
            elif ok:
                out["problems"].append({
                    "code": "replay_wrong_name_at_print_line",
                    "expected": decl, "got": name, "line": line,
                })
        if len(infos) != 1:
            out["problems"].append({
                "code": "replay_print_result_count", "declaration": decl,
                "count": len(infos), "line": line,
            })
            continue
        replay_parsed[decl] = tuple(sorted(set(infos[0][1])))
    all_parsed, conflicts = _all_axiom_results(msgs)
    out["problems"].extend(conflicts)
    for name, ax in all_parsed.items():
        if name not in replay_parsed:
            bad = sorted(set(ax) - ALLOWED_AXIOMS_SET)
            if bad:
                out["problems"].append({
                    "code": "replay_extra_disallowed_axiom", "name": name,
                    "axioms": list(ax), "disallowed": bad,
                })
    out["parsed"] = replay_parsed
    return out


def baseline_init_check(lean_bin: Path, declarations, timeout):
    """Reject names that already resolve under `import Init` alone."""
    lines = ["import Init"]
    decl_lines = {}
    for decl in declarations:
        decl_lines[decl] = len(lines) + 1
        lines.append(f"#print axioms {decl}")
    text = "\n".join(lines) + "\n"
    with tempfile.TemporaryDirectory(prefix="qd_p6_w16_baseline_") as td:
        td_path = Path(td)
        (td_path / "Baseline.lean").write_bytes(text.encode("utf-8"))
        res = _run([str(lean_bin), "--json", "--trust=0", "Baseline.lean"],
                   td_path, _base_env(td), timeout)
    out = {
        "returncode": res["returncode"], "timed_out": res["timed_out"],
        "existing_in_init": [], "unknown": [], "problems": [],
        "stdout": res["stdout"], "stderr": res["stderr"], "spawn_error": None,
    }
    if res["timed_out"]:
        out["problems"].append({"code": "baseline_timeout", "timeout": timeout})
        return out
    if not res["spawned"]:
        out["problems"].append({"code": "baseline_exec_error", "error": res["error"]})
        out["spawn_error"] = res["error"]
        return out
    if res["stderr"]:
        out["problems"].append({"code": "baseline_stderr_nonempty"})
    msgs, jprobs = parse_lean_json_messages(res["stdout"])
    out["problems"].extend(jprobs)
    by_line = {}
    for m in msgs:
        pos = m.get("pos") if isinstance(m.get("pos"), dict) else {}
        by_line.setdefault(pos.get("line"), []).append(m)
    for decl, line in decl_lines.items():
        found = by_line.get(line, [])
        info_axiom = [
            m for m in found
            if m.get("severity") == "information"
            and parse_axiom_message(str(m.get("data", "")))[0]
        ]
        errors = [m for m in found if m.get("severity") == "error"]
        if info_axiom:
            out["existing_in_init"].append(decl)
        elif errors and any(
            "Unknown constant" in str(m.get("data", ""))
            or "unknownIdentifier" in str(m.get("kind", ""))
            for m in errors
        ):
            out["unknown"].append(decl)
        else:
            out["problems"].append({
                "code": "baseline_unexpected", "declaration": decl, "line": line,
            })
    return out


# ---------------------------------------------------------------------------
# Manifest normalization (canonical lean_module + pod5-lean-evidence/1)
# ---------------------------------------------------------------------------

def _is_pod5_style(obj) -> bool:
    if not isinstance(obj, dict):
        return False
    kind = obj.get("manifest_kind", obj.get("kind"))
    if kind == "lean_module":
        return False
    return obj.get("schema") == "pod5-lean-evidence/1" or (
        isinstance(obj.get("modules"), list) and isinstance(obj.get("lean"), dict)
    )


def is_lean_candidate(obj) -> bool:
    if not isinstance(obj, dict):
        return False
    kind = obj.get("manifest_kind", obj.get("kind"))
    return kind == "lean_module" or _is_pod5_style(obj)


def normalize_pod5(obj):
    """Adapt `pod5-lean-evidence/1` to canonical lean_module layout."""
    modules = obj.get("modules")
    files = []
    ax_claims = {}
    exit_vals = []
    first_module_name = None
    if isinstance(modules, list):
        for mod in modules:
            if not isinstance(mod, dict):
                continue
            if first_module_name is None and is_nonempty_str(mod.get("module")):
                first_module_name = mod.get("module")
            files.append({
                "path": mod.get("source_path", mod.get("path")),
                "sha256": mod.get("sha256"),
                "declarations": mod.get("declarations", []),
            })
            ax = mod.get("axioms")
            if isinstance(ax, dict):
                ax_claims.update(ax)
            exit_vals.append(mod.get("exit_status", mod.get("exit_code")))
    lean = obj.get("lean") if isinstance(obj.get("lean"), dict) else {}
    all_exit_zero = bool(exit_vals) and all(is_int(x) and x == 0 for x in exit_vals)
    fallback_id = (
        obj.get("claim_id", obj.get("witness_id", obj.get("id", obj.get("artifact_id"))))
        or first_module_name
        or "pod5-lean-evidence"
    )
    return {
        "manifest_kind": "lean_module",
        "claim_id": fallback_id,
        "files": files,
        "lean": {
            "version": lean.get("version"),
            "exit_code": 0 if all_exit_zero else 1,
            "exit_codes": exit_vals,
        },
        "axioms": ax_claims if ax_claims else obj.get("axioms", {}),
    }


# ---------------------------------------------------------------------------
# Verifier cross-check
# ---------------------------------------------------------------------------

def run_verifier(verifier: Path, manifest_path: Path, timeout):
    """Run copied verifier `--manifest ... --rerun-lean`; return parsed summary."""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [sys.executable, "-B", "-W", "error", str(verifier),
           "--manifest", str(manifest_path), "--rerun-lean"]
    res = _run(cmd, Path.cwd(), env, timeout)
    out = {
        "command": cmd, "returncode": res["returncode"],
        "timed_out": res["timed_out"], "spawn_error": res["error"],
        "stdout": res["stdout"], "stderr": res["stderr"],
        "report_ok": False, "report": None, "parse_problem": None,
        "parsed_axioms": None, "failed_checks": None,
        "replay_binary": None, "replay_identity": None,
        "capture_sources": None,
    }
    if res["timed_out"]:
        out["parse_problem"] = "verifier_timeout"
        return out
    if not res["spawned"]:
        out["parse_problem"] = f"verifier_spawn_error: {res['error']}"
        return out
    try:
        report = json.loads(res["stdout"].decode("utf-8"))
    except Exception as exc:
        out["parse_problem"] = f"verifier_stdout_not_json: {type(exc).__name__}: {exc}"
        return out
    out["report"] = report
    out["report_ok"] = bool(report.get("ok"))
    results = report.get("results")
    if isinstance(results, list) and len(results) == 1 and isinstance(results[0], dict):
        r0 = results[0]
        out["failed_checks"] = [c["name"] for c in r0.get("checks", []) if not c.get("ok")]
        details = r0.get("details") if isinstance(r0.get("details"), dict) else {}
        out["parsed_axioms"] = details.get("parsed_axioms")
        replay = details.get("replay") if isinstance(details.get("replay"), dict) else {}
        out["replay_binary"] = replay.get("lean_binary")
        out["replay_identity"] = replay.get("identity")
        out["capture_sources"] = details.get("capture_sources")
        out["result_ok"] = r0.get("ok")
        out["result_status"] = r0.get("status")
        out["result_kind"] = r0.get("kind")
        out["details_keys"] = sorted(details.keys())
    else:
        out["parse_problem"] = "verifier_results_shape"
    return out


# ---------------------------------------------------------------------------
# One-manifest processing
# ---------------------------------------------------------------------------

def _safe_slug(text: str, limit: int = 48) -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", text).strip("._-")
    return (s or "manifest")[:limit]


def _write_log(log_dir: Path, subdir: str, name: str, data: bytes):
    d = log_dir / subdir
    d.mkdir(parents=True, exist_ok=True)
    p = d / name
    p.write_bytes(data)
    return name


def process_manifest(manifest_path: Path, lean_bin, lean_identity, timeout,
                     verifier_path, log_dir: Path, used_log_subdirs):
    """Replay one manifest; return a deterministic record."""
    path_disp = display_path(manifest_path)
    rec = {
        "kind": "lean_module",
        "path": path_disp,
        "manifest_sha256": None,
        "claim_id": None,
        "style": None,
        "ok": False,
        "files": [],
        "declarations": {},
        "failed_checks": [],
        "checks": [],
        "verifier": None,
        "log_subdir": None,
    }
    chk = Checks()
    if not lean_bin:
        chk.add("replay.pinned_lean_4_32_2_strict", False, "no binary with exact pinned sha256/version/githash")
    raw, read_err = safe_read_bytes(manifest_path)
    if read_err is not None:
        chk.add("io.read", False, read_err)
        rec["checks"] = chk.items
        rec["failed_checks"] = [x["name"] for x in chk.failures()]
        return rec
    rec["manifest_sha256"] = sha256_bytes(raw)
    try:
        original = loads_strict(raw)
    except InputError as exc:
        chk.add("json.strict_parse", False, str(exc))
        rec["checks"] = chk.items
        rec["failed_checks"] = [x["name"] for x in chk.failures()]
        return rec
    if not is_lean_candidate(original):
        chk.add("schema.manifest_kind", False, "not a lean_module or pod5-lean-evidence/1 manifest")
        rec["checks"] = chk.items
        rec["failed_checks"] = [x["name"] for x in chk.failures()]
        return rec
    if _is_pod5_style(original):
        obj = normalize_pod5(original)
        rec["style"] = "pod5-lean-evidence/1"
    else:
        obj = original
        rec["style"] = "lean_module"
    chk.add("schema.manifest_kind", True, rec["style"])
    cid = obj.get("claim_id")
    rec["claim_id"] = cid if isinstance(cid, str) else None
    chk.add("schema.claim_id", is_nonempty_str(cid), cid if isinstance(cid, str) else None)

    # Optional deterministic log subdirectory per manifest.
    subdir = None
    if log_dir is not None:
        base_slug = f"{rec['manifest_sha256'][:16]}_{_safe_slug(cid if isinstance(cid, str) else 'manifest')}"
        subdir = base_slug
        n = 2
        while subdir in used_log_subdirs:
            subdir = f"{base_slug}_{n}"
            n += 1
        used_log_subdirs.add(subdir)
        rec["log_subdir"] = subdir
    rec["_log_dir"] = str(log_dir) if log_dir is not None else None

    files = obj.get("files")
    files_ok = isinstance(files, list) and len(files) > 0
    chk.add("schema.files_nonempty", files_ok, None if files_ok else "files must be a non-empty list")
    declared = []
    file_records = []
    if files_ok:
        for idx, entry in enumerate(files):
            label = f"file[{idx}]"
            if not isinstance(entry, dict) or not is_nonempty_str(entry.get("path")):
                chk.add(f"{label}.path", False, "file entry needs a non-empty path")
                continue
            target = resolve_existing(manifest_path.parent, entry["path"])
            frec = {
                "label": label, "declared_path": entry["path"],
                "resolved_path": str(target), "exists": target.is_file(),
                "sha256_declared": entry.get("sha256"), "sha256_actual": None,
                "declarations": [], "replay": None, "baseline": None,
            }
            if not target.is_file():
                chk.add(f"{label}.exists", False, entry["path"])
                rec["files"].append(frec)
                continue
            raw_file, ferr = safe_read_bytes(target)
            if ferr is not None:
                chk.add(f"{label}.read", False, ferr)
                rec["files"].append(frec)
                continue
            actual = sha256_bytes(raw_file)
            frec["sha256_actual"] = actual
            chk.add(f"{label}.sha256", entry.get("sha256") == actual,
                    {"declared": entry.get("sha256"), "actual": actual})
            try:
                raw_file.decode("utf-8")
            except UnicodeDecodeError as exc:
                chk.add(f"{label}.utf8", False, str(exc))
                rec["files"].append(frec)
                continue
            entry_decls = entry.get("declarations")
            rec_decls = []
            if isinstance(entry_decls, list) and all(is_nonempty_str(x) for x in entry_decls):
                declared.extend(entry_decls)
                rec_decls = list(entry_decls)
            elif entry_decls is not None:
                chk.add(f"{label}.declarations_list", False, "declarations must be a list of strings")
            frec["declarations"] = rec_decls
            file_records.append({
                "label": label, "idx": idx, "target": target, "raw": raw_file,
                "source_name": entry["path"], "declarations": rec_decls,
                "frec": frec,
            })
            rec["files"].append(frec)

    ax_claim = obj.get("axioms")
    if isinstance(ax_claim, dict):
        for name in ax_claim:
            if name not in declared:
                declared.append(name)
    declared = sorted(set(declared))
    chk.add("schema.declarations_nonempty", bool(declared), declared)
    chk.add("schema.axioms_mapping", isinstance(ax_claim, dict) and bool(ax_claim),
            type(ax_claim).__name__)
    if isinstance(ax_claim, dict):
        missing_claim = [d for d in declared if d not in ax_claim]
        chk.add("schema.axioms_covers_declarations", not missing_claim, missing_claim or "none")
    for name in declared:
        safe = bool(LEAN_DECL_NAME_RE.fullmatch(name))
        chk.add(f"schema.declaration_name_safe.{name}", safe,
                None if safe else "declaration names must match ^[\\w][\\w'.]*$")

    lean_info = obj.get("lean") if isinstance(obj.get("lean"), dict) else {}
    exit_code = lean_info.get("exit_code", obj.get("exit_code"))
    chk.add("lean.exit_code_zero", is_int(exit_code) and exit_code == 0, exit_code)
    version = lean_info.get("version", obj.get("lean_version"))
    chk.add("lean.version_4_32_2",
            isinstance(version, str) and bool(_LEAN_VERSION_RE.search(version)), version)

    # Mirror verifier's replay-coverage rule for declarations only present in `axioms`.
    replay_decls = {id(r): list(r["declarations"]) for r in file_records}
    if file_records:
        covered = {d for r in file_records for d in r["declarations"]}
        extra = [d for d in declared if d not in covered]
        if extra and not file_records[0]["declarations"]:
            replay_decls[id(file_records[0])] = list(extra)

    replay_parsed = {}
    if lean_bin is not None:
        for r in file_records:
            decls = replay_decls[id(r)]
            frec = r["frec"]
            res = replay_file(lean_bin, r["source_name"], r["raw"], decls, timeout)
            ok_exit = res["returncode"] == 0 and not res["timed_out"]
            chk.add(f"replay.{r['label']}.exit_zero", ok_exit, res["returncode"])
            chk.add(f"replay.{r['label']}.no_problems", not res["problems"],
                    res["problems"][:20] or "none")
            replay_parsed.update(res["parsed"])
            replay_info = {
                "exit_code": res["returncode"],
                "timed_out": res["timed_out"],
                "stdout_sha256": sha256_bytes(res["stdout"]),
                "stdout_bytes": len(res["stdout"]),
                "stderr_sha256": sha256_bytes(res["stderr"]),
                "stderr_bytes": len(res["stderr"]),
                "message_count": res["messages"],
                "problems": res["problems"],
                "parsed": {k: list(v) for k, v in sorted(res["parsed"].items())},
            }
            if subdir is not None:
                base = f"file{r['idx']}_{Path(r['source_name']).name}"
                replay_info["logs"] = {
                    "stdout": _write_log(log_dir, subdir, base + ".stdout.jsonl", res["stdout"]),
                    "stderr": _write_log(log_dir, subdir, base + ".stderr.txt", res["stderr"]),
                }
            frec["replay"] = replay_info
            base_res = baseline_init_check(lean_bin, decls, timeout)
            chk.add(f"replay.{r['label']}.not_predefined_in_Init",
                    not base_res["existing_in_init"],
                    base_res["existing_in_init"] or "none")
            chk.add(f"replay.{r['label']}.baseline_clean", not base_res["problems"],
                    base_res["problems"][:20] or "none")
            base_info = {
                "exit_code": base_res["returncode"],
                "timed_out": base_res["timed_out"],
                "stdout_sha256": sha256_bytes(base_res["stdout"]),
                "stderr_bytes": len(base_res["stderr"]),
                "existing_in_init": base_res["existing_in_init"],
                "unknown": base_res["unknown"],
                "problems": base_res["problems"],
            }
            if subdir is not None:
                base = f"file{r['idx']}_{Path(r['source_name']).name}"
                base_info["logs"] = {
                    "stdout": _write_log(log_dir, subdir, base + ".baseline.stdout.jsonl", base_res["stdout"]),
                    "stderr": _write_log(log_dir, subdir, base + ".baseline.stderr.txt", base_res["stderr"]),
                }
            frec["baseline"] = base_info

        missing = [d for d in declared if d not in replay_parsed]
        chk.add("replay.all_declarations_printed", not missing, missing or "none")
    else:
        chk.add("replay.pinned_lean_4_32_2_strict", False, "no exact pinned Lean binary")

    for name in declared:
        if name not in replay_parsed:
            chk.add(f"axioms.declaration_printed.{name}", False, "no fresh #print axioms result parsed")
            rec["declarations"][name] = {
                "axioms": None, "allowed": False, "claimed": ax_claim.get(name) if isinstance(ax_claim, dict) else None,
                "claimed_matches": False,
            }
            continue
        axioms = list(replay_parsed[name])
        bad = sorted(set(axioms) - ALLOWED_AXIOMS_SET)
        chk.add(f"axioms.allowed.{name}", not bad,
                {"axioms": axioms, "disallowed": bad})
        claimed = ax_claim.get(name) if isinstance(ax_claim, dict) else None
        claimed_ok = isinstance(claimed, list) and all(is_nonempty_str(x) for x in claimed)
        chk.add(f"axioms.claimed_matches.{name}",
                claimed_ok and set(claimed) == set(axioms),
                {"claimed": claimed if claimed_ok else None, "parsed": axioms})
        rec["declarations"][name] = {
            "axioms": axioms,
            "allowed": not bad,
            "claimed": claimed if claimed_ok else None,
            "claimed_matches": bool(claimed_ok and set(claimed) == set(axioms)),
        }

    # Independent cross-check against the shared verifier's --rerun-lean path.
    if verifier_path is not None:
        vres = run_verifier(verifier_path, manifest_path, timeout)
        vsum = {
            "exit_code": vres["returncode"],
            "timed_out": vres["timed_out"],
            "report_ok": vres["report_ok"],
            "result_ok": vres.get("result_ok"),
            "result_status": vres.get("result_status"),
            "failed_checks": vres["failed_checks"],
            "parsed_axioms": vres["parsed_axioms"],
            "capture_sources": vres["capture_sources"],
            "replay_binary": vres["replay_binary"],
            "replay_identity": vres["replay_identity"],
            "parse_problem": vres["parse_problem"],
            "stdout_sha256": sha256_bytes(vres["stdout"]),
            "stderr_sha256": sha256_bytes(vres["stderr"]),
            "stderr_bytes": len(vres["stderr"]),
        }
        if subdir is not None:
            vsum["logs"] = {
                "stdout": _write_log(log_dir, subdir, "verifier.stdout.json", vres["stdout"]),
                "stderr": _write_log(log_dir, subdir, "verifier.stderr.txt", vres["stderr"]),
            }
        rec["verifier"] = vsum
        chk.add("verifier.report_parsed", vres["parse_problem"] is None, vres["parse_problem"] or "ok")
        chk.add("verifier.exit_code_consistent",
                vres["returncode"] in (0, 1) and (vres["returncode"] == 0) == vres["report_ok"],
                {"exit_code": vres["returncode"], "report_ok": vres["report_ok"]})
        chk.add("verifier.ok", vres["report_ok"] is True, vres["failed_checks"])
        if isinstance(vres["parsed_axioms"], dict):
            harness_map = {k: list(v) for k, v in sorted(replay_parsed.items())}
            verifier_map = {k: list(v) for k, v in sorted(vres["parsed_axioms"].items())}
            chk.add("cross_check.parsed_axioms_match", harness_map == verifier_map,
                    {"harness": harness_map, "verifier": verifier_map})
        else:
            chk.add("cross_check.parsed_axioms_match", False, "verifier did not expose parsed_axioms")
        ident = vres["replay_identity"] if isinstance(vres["replay_identity"], dict) else {}
        chk.add("cross_check.verifier_binary_is_pinned_sha256",
                ident.get("sha256") == LEAN_PINNED_SHA256,
                {"sha256": ident.get("sha256"), "path": ident.get("path")})

    rec["ok"] = chk.ok()
    rec["checks"] = chk.items
    rec["failed_checks"] = [x["name"] for x in chk.failures()]
    rec.pop("_log_dir", None)
    return rec


# ---------------------------------------------------------------------------
# CLI / orchestration
# ---------------------------------------------------------------------------

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog=TOOL,
        description="Deterministic fresh pinned-Lean-4.32.2 replay harness for lean_module manifests.",
    )
    parser.add_argument("--manifest", action="append", default=[], metavar="PATH")
    parser.add_argument("--scan-dir", action="append", default=[], metavar="DIR")
    parser.add_argument("--json-out", default=None, metavar="PATH")
    parser.add_argument("--log-dir", default=None, metavar="DIR",
                        help="optional directory for per-file fresh replay logs")
    parser.add_argument("--timeout", type=float, default=0.0, metavar="SECONDS",
                        help="per-Lean-process timeout; 0 (default) = no timeout, matching verifier")
    parser.add_argument("--no-verifier", action="store_true",
                        help="skip cross-checking with checks/verify_lower_and_quantum.py")
    parser.add_argument("--verifier", default=None, metavar="PATH",
                        help="verifier script for cross-check (default: campaign checks/...)")
    parser.add_argument("--lean-bin", default=None, metavar="PATH",
                        help="candidate Lean binary; must still match pinned sha256/version/githash")
    parser.add_argument("--version", action="store_true", help="print harness version and exit")
    args = parser.parse_args(argv)

    if args.version:
        print(f"{TOOL} {VERSION}")
        return 0
    if args.timeout != args.timeout or args.timeout < 0 or math.isinf(args.timeout):
        print("error: --timeout must be a finite non-negative number", file=sys.stderr)
        return 2
    if not (args.manifest or args.scan_dir):
        parser.print_usage(sys.stderr)
        print("error: specify --manifest PATH or --scan-dir DIR", file=sys.stderr)
        return 2

    verifier_path = None
    if not args.no_verifier:
        verifier_path = Path(args.verifier) if args.verifier else DEFAULT_VERIFIER
        if not verifier_path.is_file():
            print(f"error: verifier not found: {verifier_path} (use --no-verifier to disable)",
                  file=sys.stderr)
            return 2
        verifier_path = verifier_path.resolve()

    log_dir = None
    if args.log_dir:
        log_dir = Path(args.log_dir)
        log_dir.mkdir(parents=True, exist_ok=True)

    lean_bin, lean_identity, lean_tried = resolve_pinned_lean(args.lean_bin)

    # Discover manifests deterministically (explicit + sorted scan results).
    candidates = []
    discovery = {"explicit": len(args.manifest), "scanned_json": 0, "candidates": 0, "parse_errors": []}
    scan_errors = []
    seen = set()

    def add_candidate(path: Path):
        key = str(path.resolve())
        if key in seen:
            return
        seen.add(key)
        candidates.append(path)

    for p in args.manifest:
        add_candidate(Path(p))
    for d in args.scan_dir:
        root = Path(d)
        if not root.exists():
            scan_errors.append({
                "kind": "scan_error", "path": display_path(root), "ok": False,
                "detail": "scan dir not found",
                "checks": [{"name": "scan.dir_exists", "ok": False, "detail": "scan dir not found"}],
            })
            continue
        found_local = 0
        for dirpath, dirnames, filenames in os.walk(root, followlinks=False):
            dirnames.sort()
            for fn in sorted(filenames):
                if not fn.endswith(".json"):
                    continue
                path = Path(dirpath) / fn
                discovery["scanned_json"] += 1
                try:
                    obj = loads_strict(path.read_bytes())
                except (InputError, OSError) as exc:
                    discovery["parse_errors"].append({"path": display_path(path), "error": str(exc)})
                    continue
                if is_lean_candidate(obj):
                    discovery["candidates"] += 1
                    found_local += 1
                    add_candidate(path)
        if found_local == 0:
            scan_errors.append({
                "kind": "scan_error", "path": display_path(root), "ok": False,
                "detail": "no recognized lean manifest JSON candidates found under scan dir",
                "checks": [{"name": "scan.candidates_found", "ok": False,
                            "detail": "no recognized lean manifest JSON candidates"}],
            })

    candidates.sort(key=lambda p: display_path(p))
    used_log_subdirs = set()
    manifests = []
    for path in candidates:
        if path.is_file():
            manifests.append(process_manifest(
                path, lean_bin, lean_identity, args.timeout,
                verifier_path, log_dir, used_log_subdirs,
            ))
        else:
            m = {
                "kind": "io_error", "path": display_path(path), "ok": False,
                "claim_id": None, "manifest_sha256": None, "style": None,
                "files": [], "declarations": {}, "verifier": None,
                "failed_checks": ["io.exists"],
                "checks": [{"name": "io.exists", "ok": False, "detail": "file not found"}],
            }
            manifests.append(m)

    passed = sum(1 for m in manifests if m["ok"])
    failed = len(manifests) - passed
    all_ok = failed == 0 and not scan_errors
    report = {
        "tool": TOOL,
        "version": VERSION,
        "ok": bool(all_ok),
        "pinned_lean": {
            "resolved": lean_identity,
            "tried": lean_tried,
            "required": {
                "short_version": LEAN_VERSION_REQUIRED,
                "githash": LEAN_EXPECTED_COMMIT,
                "sha256": LEAN_PINNED_SHA256,
            },
        },
        "config": {
            "timeout_seconds": args.timeout,
            "timeout_note": "0 means no timeout, matching verifier --rerun-lean",
            "verifier_cross_check": str(verifier_path) if verifier_path is not None else None,
            "log_dir": str(log_dir.resolve()) if log_dir is not None else None,
            "python": sys.executable,
        },
        "discovery": discovery,
        "scan_errors": scan_errors,
        "manifests": manifests,
        "summary": {
            "manifests": len(manifests),
            "passed": passed,
            "failed": failed,
            "files": sum(len(m.get("files", [])) for m in manifests),
            "declarations": sum(len(m.get("declarations", {})) for m in manifests),
            "scan_errors": len(scan_errors),
        },
    }
    # json_safe-style number guard (no NaN/Inf expected in outputs).
    text = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
    if args.json_out:
        out = Path(args.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_name(out.name + f".tmp.{os.getpid()}")
        try:
            tmp.write_text(text, encoding="utf-8")
            os.replace(tmp, out)
        finally:
            if tmp.exists():
                tmp.unlink()
    sys.stdout.write(text)
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
