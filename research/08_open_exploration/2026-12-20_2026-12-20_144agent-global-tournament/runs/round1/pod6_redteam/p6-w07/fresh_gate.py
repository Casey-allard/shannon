#!/usr/bin/env python3
"""Fresh-process gate audit runner for the 144-agent Theta(C7) tournament.

This module is deliberately independent of ``checks/verify_candidate.py``: it
never imports the shared verifier or any module from ``checks/``.  It spawns
the frozen verifier as a black-box subprocess (with a hard wall-clock timeout
and process-group kill on expiry), parses the gate result written to a fresh
temporary directory, independently reruns the candidate evaluator twice in
fresh processes, compares the JSON/stdio of both reruns against
``gate_result.raw_output``, and performs an advisory AST static inspection of
the evaluator source.

Importable API::

    from fresh_gate import fresh_gate_audit, expected_check_ids, static_inspect_source
    result = fresh_gate_audit("/path/to/candidate", timeout=120.0)

CLI::

    python3 -B -W error fresh_gate.py --candidate <candidate-dir> \
        [--timeout 120] [--json-out audit_result.json]

Exit status is 0 when the audit verdict is ``pass`` and 1 otherwise (including
malformed candidates; the structured result is still printed as JSON).
Static flags are reported for review and never automatically fail the audit.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import os
import re
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

AUDIT_VERSION = "fresh-gate-audit-2026-12-20-v1"
CAMPAIGN_REL = Path("research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament")
VERIFIER_REL = Path("checks") / "verify_candidate.py"
DEFAULT_TIMEOUT_SECONDS = 120.0
GATE_LIMIT_SECONDS = 60.0

# Positive check ids emitted by the frozen shared verifier
# (checks/verify_candidate.py, GATE_VERSION 2026-12-20-v1) for a passing
# candidate.  Two validations are failure-only in that verifier and are
# therefore NOT present in a passing gate: "metadata.novelty" (emitted only
# when novelty is not a dict) and "output.values" (emitted only when values is
# not a dict).  They are absent from the expected positive sets below; their
# failure is still caught by gate.passed_true / gate.failed_checks_empty and
# by the per-species checks that follow them.
METADATA_POSITIVE_CHECK_IDS = (
    "metadata.candidate_id",
    "metadata.claim",
    "metadata.definitions",
    "metadata.source",
    "metadata.closest_buckets",
    "metadata.why_not_closed",
    "metadata.prior_art_queries",
    "metadata.species",
    "metadata.script",
)
RUNTIME_CHECK_IDS = (
    "runtime.exited_zero",
    "runtime.within_60_seconds",
    "output.json",
)
SPECIES2_POSITIVE_CHECK_IDS = (
    "output.species",
    "output.candidate_id",
    "output.values_present",
    "output.values_finite",
    "gate1.validity.Kbar_2",
    "gate1.validity.Kbar_3",
    "gate1.validity.Kbar_4",
    "gate1.submultiplicative.C5_sq",
    "gate1.submultiplicative.C7_sq",
    "gate1.submultiplicative.C7_x_Cbar7",
    "gate2.C5",
    "gate3.C7_below_vartheta",
    "gate3.Cbar7_above_vartheta",
    "complement_duality.C7_Cbar7",
)
SPECIES1_POSITIVE_CHECK_IDS = (
    "output.species",
    "output.candidate_id",
    "output.metric_name",
    "output.direction",
    "output.values_finite_d4_d5_d6_d7",
    "species1.beats_local_decay.d5",
    "species1.beats_local_decay.d6",
    "species1.beats_local_decay.d7",
)

SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)
SPECIES1_DIMS = (4, 5, 6, 7)

NETWORK_MODULES = frozenset(
    {
        "socket",
        "ssl",
        "urllib",
        "urllib2",
        "urllib3",
        "http",
        "requests",
        "httpx",
        "aiohttp",
        "ftplib",
        "smtplib",
        "telnetlib",
        "xmlrpc",
        "websocket",
        "websockets",
        "paramiko",
        "pycurl",
        "dns",
    }
)
SUBPROCESS_MODULES = frozenset({"subprocess", "multiprocessing", "pty"})
SHARED_VERIFIER_MODULES = frozenset({"verify_candidate", "test_verify_candidate", "checks"})
OTHER_POD_RE = re.compile(r"pod[1-5](?![0-9])", re.IGNORECASE)
RESULT_SCHEMA_KEYS = frozenset(
    {
        "Kbar_2",
        "Kbar_3",
        "Kbar_4",
        "C5",
        "C7",
        "Cbar7",
        "C5_sq",
        "C7_sq",
        "C7_x_Cbar7",
        "d4",
        "d5",
        "d6",
        "d7",
    }
)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_text(text: str) -> str:
    return sha256_bytes(text.encode("utf-8", errors="replace"))


def normalise_species(raw: object) -> str | None:
    """Mirror the species-name normalisation of the frozen gate spec."""
    text = str(raw).strip().lower().replace("-", "_").replace(" ", "_")
    if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:
        return "species2"
    if text in {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}:
        return "species1"
    return None


def expected_check_ids(species: object) -> tuple[str, ...]:
    """Return the positive check ids a passing gate must report for species."""
    norm = normalise_species(species)
    ids: list[str] = list(METADATA_POSITIVE_CHECK_IDS) + list(RUNTIME_CHECK_IDS)
    if norm == "species2":
        ids.extend(SPECIES2_POSITIVE_CHECK_IDS)
    elif norm == "species1":
        ids.extend(SPECIES1_POSITIVE_CHECK_IDS)
    return tuple(ids)


def canonical_json(obj: object) -> str:
    """Canonical JSON text used for JSON-equality comparisons."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def find_repo_root(start: object = None) -> Path | None:
    """Locate the repository root containing lakefile.toml and the campaign."""
    bases: list[Path] = []
    if start is not None:
        try:
            bases.append(Path(start).expanduser().resolve())
        except Exception:
            pass
    bases.append(Path(__file__).resolve().parent)
    try:
        bases.append(Path.cwd().resolve())
    except Exception:
        pass
    seen: set[Path] = set()
    for base in bases:
        try:
            if base.is_file():
                base = base.parent
        except Exception:
            pass
        for parent in (base, *base.parents):
            if parent in seen:
                continue
            seen.add(parent)
            try:
                if (parent / "lakefile.toml").is_file() and (parent / CAMPAIGN_REL / VERIFIER_REL).is_file():
                    return parent
            except Exception:
                continue
    return None


def _child_env() -> dict[str, str]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def _kill_process_group(proc: subprocess.Popen[bytes]) -> None:
    """Kill the whole process group of a timed-out child (POSIX best effort)."""
    try:
        os.killpg(proc.pid, signal.SIGKILL)
        return
    except (ProcessLookupError, PermissionError, OSError, AttributeError):
        pass
    try:
        proc.kill()
    except OSError:
        pass


def _run_process(cmd: list[str], cwd: Path, timeout: float) -> dict[str, Any]:
    """Run one fresh subprocess with a hard wall-clock timeout and kill.

    Returns exit code, wall runtime, timeout flag and exact stdout/stderr
    (decoded for evidence) plus SHA256 hashes of the raw captured bytes.
    """
    started = time.monotonic()
    meta: dict[str, Any] = {
        "command": [str(c) for c in cmd],
        "cwd": str(cwd),
        "timeout_seconds": float(timeout),
        "exit_code": None,
        "runtime_seconds": None,
        "timed_out": False,
        "launch_error": None,
        "stdout": "",
        "stderr": "",
        "stdout_sha256": None,
        "stderr_sha256": None,
    }
    try:
        proc = subprocess.Popen(
            [str(c) for c in cmd],
            cwd=str(cwd),
            env=_child_env(),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            start_new_session=True,
        )
    except OSError as exc:
        meta["launch_error"] = f"{type(exc).__name__}: {exc}"
        meta["runtime_seconds"] = round(time.monotonic() - started, 6)
        meta["stdout_sha256"] = sha256_bytes(b"")
        meta["stderr_sha256"] = sha256_bytes(b"")
        return meta

    timed_out = False
    stdout_b = b""
    stderr_b = b""
    try:
        stdout_b, stderr_b = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        timed_out = True
        _kill_process_group(proc)
        try:
            stdout_b, stderr_b = proc.communicate(timeout=10.0)
        except subprocess.TimeoutExpired:
            try:
                proc.kill()
            except OSError:
                pass
            try:
                proc.wait(timeout=5.0)
            except subprocess.TimeoutExpired:
                pass
            stdout_b, stderr_b = b"", b""
        except Exception:
            stdout_b, stderr_b = b"", b""
    except Exception as exc:  # noqa: BLE001 - always return a structured record
        _kill_process_group(proc)
        try:
            proc.wait(timeout=5.0)
        except Exception:
            pass
        stdout_b, stderr_b = b"", b""
        meta["launch_error"] = f"{type(exc).__name__}: {exc}"

    runtime = time.monotonic() - started
    stdout_s = (stdout_b or b"").decode("utf-8", errors="replace")
    stderr_s = (stderr_b or b"").decode("utf-8", errors="replace")
    meta.update(
        {
            "exit_code": proc.returncode,
            "runtime_seconds": round(runtime, 6),
            "timed_out": timed_out,
            "stdout": stdout_s,
            "stderr": stderr_s,
            "stdout_sha256": sha256_bytes(stdout_b or b""),
            "stderr_sha256": sha256_bytes(stderr_b or b""),
        }
    )
    return meta


# ---------------------------------------------------------------------------
# Static AST inspection (advisory flags only; never an automatic failure)
# ---------------------------------------------------------------------------
def _dotted_name(node: ast.AST) -> str:
    parts: list[str] = []
    current: ast.AST | None = node
    while isinstance(current, ast.Attribute):
        parts.append(current.attr)
        current = current.value
    if isinstance(current, ast.Name):
        parts.append(current.id)
        return ".".join(reversed(parts))
    return ""


def _is_float_node(node: ast.AST, *, allow_unary: bool = True) -> bool:
    if isinstance(node, ast.Constant):
        return isinstance(node.value, (int, float)) and not isinstance(node.value, bool)
    if allow_unary and isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
        return _is_float_node(node.operand, allow_unary=False)
    return False


def _count_json_numerics(obj: object) -> int:
    if not isinstance(obj, dict):
        return 0
    count = 0
    for value in obj.values():
        if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value)):
            count += 1
    return count


def static_inspect_source(source: str) -> dict[str, Any]:
    """Inspect an evaluator's source AST and return advisory flags.

    Flags:
      * imports_shared_verifier / references_shared_verifier
      * references_other_pods (pod1..pod5 path/label strings)
      * references_gate_result
      * imports_network_module
      * imports_subprocess_module / uses_subprocess_api
      * hardcoded_numeric_result_dict (literal dict, dict(...) call, or JSON string)
      * ast_parse_error
    """
    imports: list[str] = []
    flags: list[dict[str, Any]] = []
    seen: set[tuple[str, int, str]] = set()
    hardcoded: list[dict[str, Any]] = []

    def add(code: str, line: int | None, detail: str) -> None:
        key = (code, int(line or 0), detail)
        if key in seen:
            return
        seen.add(key)
        flags.append({"code": code, "line": line, "detail": detail})

    try:
        tree = ast.parse(source)
    except SyntaxError as exc:
        add("ast_parse_error", exc.lineno, f"{exc.msg}")
        return {
            "parsed": False,
            "syntax_error": f"{type(exc).__name__}: {exc}",
            "imports": imports,
            "flags": flags,
            "flag_codes": ["ast_parse_error"],
            "hardcoded_numeric_dicts": hardcoded,
        }
    except Exception as exc:  # noqa: BLE001
        add("ast_parse_error", None, f"{type(exc).__name__}: {exc}")
        return {
            "parsed": False,
            "syntax_error": f"{type(exc).__name__}: {exc}",
            "imports": imports,
            "flags": flags,
            "flag_codes": ["ast_parse_error"],
            "hardcoded_numeric_dicts": hardcoded,
        }

    for node in ast.walk(tree):
        line = getattr(node, "lineno", None)
        if isinstance(node, ast.Import):
            for alias in node.names:
                name = alias.name
                imports.append(name)
                root = name.split(".")[0]
                if root in SHARED_VERIFIER_MODULES or "verify_candidate" in name or root == "checks":
                    add("imports_shared_verifier", line, f"import {name}")
                if root in NETWORK_MODULES:
                    add("imports_network_module", line, f"import {name}")
                if root in SUBPROCESS_MODULES:
                    add("imports_subprocess_module", line, f"import {name}")
        elif isinstance(node, ast.ImportFrom):
            module = node.module or ""
            if module:
                imports.append(module)
            root = module.split(".")[0]
            imported_names = [alias.name for alias in node.names]
            joined = [module] + [f"{module}.{n}" if module else n for n in imported_names]
            for n in imported_names:
                imports.append(f"{module}.{n}" if module else n)
            if (
                root in SHARED_VERIFIER_MODULES
                or any("verify_candidate" in n for n in joined)
                or any(n in SHARED_VERIFIER_MODULES for n in imported_names)
            ):
                add("imports_shared_verifier", line, f"from {module} import {', '.join(imported_names)}")
            if root in NETWORK_MODULES:
                add("imports_network_module", line, f"from {module} import {', '.join(imported_names)}")
            if root in SUBPROCESS_MODULES:
                add("imports_subprocess_module", line, f"from {module} import {', '.join(imported_names)}")
        elif isinstance(node, ast.Call):
            fname = _dotted_name(node.func)
            if fname in {"__import__", "importlib.import_module", "builtins.__import__"} and node.args:
                first = node.args[0]
                if isinstance(first, ast.Constant) and isinstance(first.value, str):
                    target = first.value
                    if (
                        any(part in target for part in ("verify_candidate", "test_verify_candidate"))
                        or target == "checks"
                        or target.startswith("checks.")
                    ):
                        add("imports_shared_verifier", line, f"{fname}({target!r})")
                    root = target.split(".")[0]
                    if root in NETWORK_MODULES:
                        add("imports_network_module", line, f"{fname}({target!r})")
                    if root in SUBPROCESS_MODULES:
                        add("imports_subprocess_module", line, f"{fname}({target!r})")
            if fname in {"os.system", "os.popen"} or fname.startswith("os.exec") or fname.startswith("os.spawn"):
                add("uses_subprocess_api", line, f"call to {fname}")
            if fname == "dict":
                keywords = [(kw.arg, kw.value) for kw in node.keywords if kw.arg]
                numeric = sum(1 for _, value in keywords if _is_float_node(value))
                if len(keywords) >= 3 and numeric >= 3 and numeric >= 0.6 * len(keywords):
                    add(
                        "hardcoded_numeric_result_dict",
                        line,
                        f"dict(...) call has {numeric}/{len(keywords)} numeric constant values",
                    )
                    hardcoded.append({"line": line, "kind": "dict_call", "keys": [k for k, _ in keywords]})
        elif isinstance(node, ast.Dict):
            entries = [
                (key.value, value)
                for key, value in zip(node.keys, node.values)
                if key is not None and isinstance(key, ast.Constant) and isinstance(key.value, str)
            ]
            if len(entries) >= 3:
                numeric = sum(1 for _, value in entries if _is_float_node(value))
                if numeric >= 3 and numeric >= 0.6 * len(entries):
                    keys = sorted(k for k, _ in entries)
                    add(
                        "hardcoded_numeric_result_dict",
                        line,
                        f"dict literal has {numeric}/{len(entries)} numeric constant values (keys={keys[:12]})",
                    )
                    hardcoded.append({"line": line, "kind": "dict_literal", "keys": keys})
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            text = node.value
            if OTHER_POD_RE.search(text):
                add("references_other_pods", line, f"string literal references another pod: {text[:120]!r}")
            if "gate_result" in text.lower():
                add("references_gate_result", line, f"string literal references gate_result: {text[:120]!r}")
            if "verify_candidate" in text or re.search(r"(?:^|[/\\.])checks(?:[/\\.]|$)", text):
                add("references_shared_verifier", line, f"string literal references shared verifier: {text[:120]!r}")
            stripped = text.strip()
            if stripped.startswith("{") and stripped.endswith("}"):
                try:
                    obj = json.loads(stripped)
                except Exception:
                    obj = None
                if isinstance(obj, dict) and _count_json_numerics(obj) >= 3:
                    keys = sorted(str(k) for k in obj)
                    add(
                        "hardcoded_numeric_result_dict",
                        line,
                        f"JSON string literal encodes a numeric result dict (keys={keys[:12]})",
                    )
                    hardcoded.append({"line": line, "kind": "json_string", "keys": keys})

    codes: list[str] = []
    for flag in flags:
        if flag["code"] not in codes:
            codes.append(flag["code"])
    return {
        "parsed": True,
        "syntax_error": None,
        "imports": sorted(set(imports)),
        "flags": flags,
        "flag_codes": codes,
        "hardcoded_numeric_dicts": hardcoded,
    }


# ---------------------------------------------------------------------------
# Main audit
# ---------------------------------------------------------------------------
def fresh_gate_audit(
    candidate_dir: object,
    *,
    repo_root: object = None,
    timeout: float = DEFAULT_TIMEOUT_SECONDS,
    python_exe: str = "python3",
) -> dict[str, Any]:
    """Run the full independent fresh-process gate audit on one candidate.

    Never raises for malformed candidates: every problem is recorded as a
    structured failed audit check and/or advisory flag.
    """
    try:
        resolved = Path(candidate_dir).expanduser().resolve()
    except Exception:
        resolved = Path(str(candidate_dir))
    try:
        return _audit_impl(resolved, repo_root, float(timeout), python_exe)
    except Exception as exc:  # noqa: BLE001 - the audit must never crash
        return {
            "audit_version": AUDIT_VERSION,
            "candidate_dir": str(resolved),
            "verdict": "fail",
            "classification": "malformed_candidate",
            "error": f"audit wrapped exception: {type(exc).__name__}: {exc}",
            "audit_checks": [],
            "failed_checks": [],
            "flags": [],
            "flag_details": [],
            "summary": f"<audit-error>: {type(exc).__name__}: {exc}",
        }


# Backwards-friendly alias
audit_candidate = fresh_gate_audit


def _audit_impl(candidate_dir: Path, repo_root_in: object, timeout: float, python_exe: str) -> dict[str, Any]:
    repo_root = None
    if repo_root_in is not None:
        try:
            repo_root = Path(repo_root_in).expanduser().resolve()
        except Exception:
            repo_root = None
    if repo_root is None:
        repo_root = find_repo_root(candidate_dir) or find_repo_root(Path(__file__).resolve().parent)
    campaign_root = (repo_root / CAMPAIGN_REL) if repo_root is not None else None
    verifier_path = (campaign_root / VERIFIER_REL) if campaign_root is not None else None

    checks: list[dict[str, Any]] = []
    audit_flag_details: list[dict[str, Any]] = []

    def add_check(check_id: str, passed: bool, observed: object, required: str) -> None:
        checks.append(
            {
                "id": check_id,
                "passed": bool(passed),
                "observed": observed,
                "required": required,
            }
        )

    def add_audit_flag(code: str, detail: str = "") -> None:
        audit_flag_details.append({"code": code, "source": "audit", "line": None, "detail": detail})

    # ------------------------------------------------------------------
    # 1. Manifest: record SHA256 and parse
    # ------------------------------------------------------------------
    manifest_path = candidate_dir / "manifest.json"
    manifest_info: dict[str, Any] = {
        "path": str(manifest_path),
        "exists": False,
        "sha256": None,
        "size_bytes": None,
        "parse_error": None,
        "candidate_id": None,
        "species": None,
        "script": None,
    }
    manifest: dict[str, Any] | None = None
    try:
        manifest_info["exists"] = manifest_path.is_file()
    except Exception as exc:  # noqa: BLE001
        manifest_info["parse_error"] = f"cannot stat manifest: {type(exc).__name__}: {exc}"
    if manifest_info["exists"]:
        try:
            raw_manifest = manifest_path.read_bytes()
            manifest_info["size_bytes"] = len(raw_manifest)
            manifest_info["sha256"] = sha256_bytes(raw_manifest)
            try:
                parsed_manifest = json.loads(raw_manifest.decode("utf-8"))
            except Exception as exc:  # noqa: BLE001
                manifest_info["parse_error"] = f"{type(exc).__name__}: {exc}"
            else:
                if isinstance(parsed_manifest, dict):
                    manifest = parsed_manifest
                else:
                    manifest_info["parse_error"] = (
                        f"manifest top-level JSON value is not an object (got {type(parsed_manifest).__name__})"
                    )
        except Exception as exc:  # noqa: BLE001
            manifest_info["parse_error"] = f"cannot read manifest: {type(exc).__name__}: {exc}"
    else:
        manifest_info["parse_error"] = "manifest.json not found"

    manifest_valid = manifest is not None
    cid = manifest.get("candidate_id") if manifest else None
    species_raw = manifest.get("species") if manifest else None
    species_norm = normalise_species(species_raw) if manifest else None
    script_raw = manifest.get("script") if manifest else None
    if manifest is not None:
        manifest_info["candidate_id"] = cid
        manifest_info["species"] = species_raw
        manifest_info["script"] = script_raw

    add_check(
        "manifest.exists",
        manifest_info["exists"],
        manifest_info["exists"],
        "manifest.json exists in the candidate directory",
    )
    add_check(
        "manifest.parseable_object",
        manifest_valid,
        manifest_info["parse_error"] or "JSON object",
        "manifest.json parses to a JSON object",
    )
    add_check(
        "manifest.candidate_id_nonempty_string",
        isinstance(cid, str) and bool(cid.strip()),
        cid,
        "non-empty string candidate_id",
    )
    add_check(
        "manifest.species_valid",
        species_norm in {"species1", "species2"},
        species_raw,
        "species1 or species2",
    )
    script_is_str = isinstance(script_raw, str) and bool(script_raw.strip())
    add_check(
        "manifest.script_nonempty_string",
        script_is_str,
        script_raw,
        "relative path to a runnable evaluator",
    )

    # ------------------------------------------------------------------
    # 2. Resolve evaluator and static-inspect its source
    # ------------------------------------------------------------------
    script_info: dict[str, Any] = {
        "raw": script_raw,
        "resolved": None,
        "exists": False,
        "within_candidate": False,
        "sha256": None,
        "size_bytes": None,
        "source_error": None,
    }
    script_path: Path | None = None
    evaluator_source: str | None = None
    if script_is_str:
        try:
            candidate_script = candidate_dir / str(script_raw)
            resolved_script = candidate_script.resolve()
            script_path = resolved_script
            script_info["resolved"] = str(resolved_script)
            script_info["exists"] = resolved_script.is_file()
            try:
                script_info["within_candidate"] = resolved_script.is_relative_to(candidate_dir)
            except Exception:  # noqa: BLE001
                script_info["within_candidate"] = False
            if script_info["exists"]:
                raw_script = resolved_script.read_bytes()
                script_info["sha256"] = sha256_bytes(raw_script)
                script_info["size_bytes"] = len(raw_script)
                evaluator_source = raw_script.decode("utf-8", errors="replace")
        except Exception as exc:  # noqa: BLE001
            script_info["source_error"] = f"{type(exc).__name__}: {exc}"
    add_check(
        "evaluator.exists",
        bool(script_info["exists"]),
        {"resolved": script_info["resolved"], "error": script_info["source_error"]},
        "manifest.script resolves to an existing file",
    )
    add_check(
        "manifest.script_within_candidate",
        bool(script_info["exists"] and script_info["within_candidate"]),
        {"resolved": script_info["resolved"], "within_candidate": script_info["within_candidate"]},
        "manifest.script resolves inside the candidate directory",
    )

    if evaluator_source is not None:
        static = static_inspect_source(evaluator_source)
    else:
        static = {
            "parsed": False,
            "syntax_error": "evaluator source unavailable",
            "imports": [],
            "flags": [],
            "flag_codes": [],
            "hardcoded_numeric_dicts": [],
        }
    static["evaluator_sha256"] = script_info["sha256"]

    # ------------------------------------------------------------------
    # 3. Spawn frozen verifier in a fresh process with hard timeout
    # ------------------------------------------------------------------
    verifier_info: dict[str, Any] = {
        "path": str(verifier_path) if verifier_path is not None else None,
        "exists": False,
        "sha256": None,
        "command": None,
        "cwd": None,
        "exit_code": None,
        "runtime_seconds": None,
        "timed_out": False,
        "launch_error": None,
        "stdout": "",
        "stderr": "",
        "stdout_sha256": None,
        "stderr_sha256": None,
        "gate_version": None,
    }
    if verifier_path is not None:
        try:
            verifier_info["exists"] = verifier_path.is_file()
            if verifier_info["exists"]:
                verifier_info["sha256"] = sha256_bytes(verifier_path.read_bytes())
        except Exception as exc:  # noqa: BLE001
            verifier_info["read_error"] = f"{type(exc).__name__}: {exc}"

    gate_summary: dict[str, Any] = {
        "path": None,
        "exists": False,
        "sha256": None,
        "size_bytes": None,
        "parse_error": None,
        "passed": None,
        "candidate_id": None,
        "species": None,
        "failed_checks": None,
        "error": None,
        "gate_version": None,
        "check_count": 0,
        "checks": [],
        "raw_output_present": False,
        "raw_output": None,
        "run": None,
    }
    gate_data: dict[str, Any] | None = None
    verifier_run: dict[str, Any] | None = None

    with tempfile.TemporaryDirectory(prefix="fresh_gate_audit_") as tmp_dir:
        gate_out = Path(tmp_dir) / "gate_result.json"
        gate_summary["path"] = str(gate_out)
        if verifier_info["exists"] and campaign_root is not None and verifier_path is not None:
            default_verifier = campaign_root / VERIFIER_REL
            if verifier_path == default_verifier:
                verifier_arg = str(VERIFIER_REL)
                workdir = campaign_root
            else:
                verifier_arg = str(verifier_path)
                workdir = campaign_root
            cmd = [
                python_exe,
                "-B",
                "-W",
                "error",
                verifier_arg,
                "--manifest",
                str(manifest_path),
                "--json-out",
                str(gate_out),
            ]
            verifier_run = _run_process(cmd, workdir, timeout)
        else:
            add_audit_flag(
                "verifier_unavailable",
                f"shared verifier not found at {verifier_info['path']!r} (repo_root={repo_root!r})",
            )
            verifier_info["launch_error"] = "shared verifier unavailable"

        # Parse the freshly produced gate_result.json (never the candidate's copy).
        try:
            gate_exists = gate_out.is_file()
        except Exception:
            gate_exists = False
        if gate_exists:
            gate_summary["exists"] = True
            try:
                raw_gate = gate_out.read_bytes()
                gate_summary["size_bytes"] = len(raw_gate)
                gate_summary["sha256"] = sha256_bytes(raw_gate)
                try:
                    parsed_gate = json.loads(raw_gate.decode("utf-8"))
                except Exception as exc:  # noqa: BLE001
                    gate_summary["parse_error"] = f"{type(exc).__name__}: {exc}"
                else:
                    if isinstance(parsed_gate, dict):
                        gate_data = parsed_gate
                        gate_summary["passed"] = parsed_gate.get("passed")
                        gate_summary["candidate_id"] = parsed_gate.get("candidate_id")
                        gate_summary["species"] = parsed_gate.get("species")
                        gate_summary["failed_checks"] = parsed_gate.get("failed_checks")
                        gate_summary["error"] = parsed_gate.get("error")
                        gate_summary["gate_version"] = parsed_gate.get("gate_version")
                        gate_summary["raw_output_present"] = "raw_output" in parsed_gate
                        gate_summary["raw_output"] = parsed_gate.get("raw_output")
                        run_info = parsed_gate.get("run")
                        if isinstance(run_info, dict):
                            gate_summary["run"] = {
                                "exit_code": run_info.get("exit_code"),
                                "runtime_seconds": run_info.get("runtime_seconds"),
                                "timeout_seconds": run_info.get("timeout_seconds"),
                                "timeout": run_info.get("timeout", False),
                                "json_error": run_info.get("json_error"),
                                "stdout_sha256": sha256_text(run_info.get("stdout", ""))
                                if isinstance(run_info.get("stdout"), str)
                                else None,
                            }
                        reported = parsed_gate.get("checks")
                        if isinstance(reported, list):
                            gate_summary["check_count"] = len(reported)
                            clean_checks: list[dict[str, Any]] = []
                            for entry in reported:
                                if isinstance(entry, dict):
                                    clean_checks.append(
                                        {
                                            "id": entry.get("id"),
                                            "passed": entry.get("passed"),
                                            "observed": entry.get("observed"),
                                            "required": entry.get("required"),
                                        }
                                    )
                                else:
                                    clean_checks.append({"invalid": repr(entry)})
                            gate_summary["checks"] = clean_checks
                    else:
                        gate_summary["parse_error"] = (
                            f"gate_result top-level JSON value is not an object (got {type(parsed_gate).__name__})"
                        )
            except Exception as exc:  # noqa: BLE001
                gate_summary["parse_error"] = f"cannot read gate_result: {type(exc).__name__}: {exc}"
        else:
            gate_summary["parse_error"] = "fresh gate_result.json was not produced at --json-out path"

    if verifier_run is not None:
        for key in (
            "command",
            "cwd",
            "exit_code",
            "runtime_seconds",
            "timed_out",
            "launch_error",
            "stdout",
            "stderr",
            "stdout_sha256",
            "stderr_sha256",
        ):
            verifier_info[key] = verifier_run.get(key)
    if gate_summary.get("gate_version") is not None:
        verifier_info["gate_version"] = gate_summary.get("gate_version")

    # ------------------------------------------------------------------
    # 4. Audit checks on the verifier process and gate_result content
    # ------------------------------------------------------------------
    v_exit = verifier_info.get("exit_code")
    v_runtime = verifier_info.get("runtime_seconds")
    v_timed_out = bool(verifier_info.get("timed_out"))
    v_launch_error = verifier_info.get("launch_error")
    v_runtime_num = (
        float(v_runtime)
        if isinstance(v_runtime, (int, float)) and not isinstance(v_runtime, bool)
        else None
    )
    add_check(
        "verifier.exit_code_zero",
        verifier_run is not None and v_exit == 0 and not v_timed_out and v_launch_error is None,
        {"exit_code": v_exit, "timed_out": v_timed_out, "launch_error": v_launch_error},
        "verifier process exits 0 without timeout or launch error",
    )
    add_check(
        "verifier.not_timed_out",
        verifier_run is not None and not v_timed_out,
        {"timed_out": v_timed_out, "hard_timeout_seconds": timeout, "runtime_seconds": v_runtime_num},
        f"gate finished before hard wall-clock timeout ({timeout:g}s); process group killed on expiry",
    )
    add_check(
        "runtime.gate_wall_le_60_seconds",
        verifier_run is not None
        and not v_timed_out
        and v_runtime_num is not None
        and math.isfinite(v_runtime_num)
        and v_runtime_num <= GATE_LIMIT_SECONDS,
        {"wall_runtime_seconds": v_runtime_num, "timed_out": v_timed_out},
        f"measured verifier subprocess wall runtime <= {GATE_LIMIT_SECONDS:g}s",
    )

    gd: dict[str, Any] = gate_data if gate_data is not None else {}
    add_check("gate_result.file_exists", gate_summary["exists"], gate_summary["exists"], "fresh --json-out gate_result.json exists")
    add_check(
        "gate_result.parseable_object",
        gate_data is not None,
        gate_summary["parse_error"] or "JSON object",
        "fresh gate_result.json parses to a JSON object",
    )
    add_check("gate.passed_true", gd.get("passed") is True, gd.get("passed"), "gate_result.passed is True")
    gate_failed = gd.get("failed_checks")
    add_check(
        "gate.failed_checks_empty",
        isinstance(gate_failed, list) and gate_failed == [],
        gate_failed,
        "gate_result.failed_checks == []",
    )
    gate_run = gd.get("run") if isinstance(gd.get("run"), dict) else {}
    eval_runtime_raw = gate_run.get("runtime_seconds")
    eval_runtime = (
        float(eval_runtime_raw)
        if isinstance(eval_runtime_raw, (int, float)) and not isinstance(eval_runtime_raw, bool)
        else None
    )
    add_check(
        "runtime.evaluator_le_60_seconds",
        eval_runtime is not None and math.isfinite(eval_runtime) and eval_runtime <= GATE_LIMIT_SECONDS,
        {"gate_result_run_runtime_seconds": eval_runtime},
        f"gate_result.run.runtime_seconds <= {GATE_LIMIT_SECONDS:g}s",
    )
    add_check(
        "gate.run_exited_zero",
        gate_run.get("exit_code") == 0 and not bool(gate_run.get("timeout", False)),
        {"exit_code": gate_run.get("exit_code"), "timeout": gate_run.get("timeout", False)},
        "gate_result.run records evaluator exit_code 0 and not timeout",
    )

    cid_ok = manifest_valid and isinstance(cid, str) and gd.get("candidate_id") == cid
    add_check(
        "gate.candidate_id_matches_manifest",
        bool(cid_ok),
        {"manifest": cid, "gate_result": gd.get("candidate_id")},
        "gate_result.candidate_id equals manifest.candidate_id",
    )
    gate_species_norm = normalise_species(gd.get("species"))
    species_ok = (
        manifest_valid
        and species_norm in {"species1", "species2"}
        and gate_species_norm == species_norm
    )
    add_check(
        "gate.species_matches_manifest",
        bool(species_ok),
        {
            "manifest_raw": species_raw,
            "manifest_normalised": species_norm,
            "gate_result_raw": gd.get("species"),
            "gate_result_normalised": gate_species_norm,
        },
        "gate_result.species matches manifest.species (normalised)",
    )

    raw_output = gd.get("raw_output")
    raw_output_present = ("raw_output" in gd) and isinstance(raw_output, dict)
    add_check(
        "gate.raw_output_present",
        raw_output_present,
        {
            "key_present": "raw_output" in gd,
            "type": type(raw_output).__name__ if "raw_output" in gd else None,
        },
        "raw_output present and a JSON object",
    )
    if raw_output_present:
        raw_cid = raw_output.get("candidate_id")  # type: ignore[union-attr]
        raw_cid_ok = raw_cid is None or (manifest_valid and raw_cid == cid)
        raw_species_norm = normalise_species(raw_output.get("species"))  # type: ignore[union-attr]
        raw_species_ok = species_norm in {"species1", "species2"} and raw_species_norm == species_norm
        add_check(
            "gate.raw_output_candidate_id_consistent",
            bool(raw_cid_ok),
            {"raw_output": raw_cid, "manifest": cid},
            "raw_output.candidate_id absent or equals manifest.candidate_id",
        )
        add_check(
            "gate.raw_output_species_consistent",
            bool(raw_species_ok),
            {"raw_output_species": raw_output.get("species"), "normalised": raw_species_norm},  # type: ignore[union-attr]
            "raw_output.species matches manifest.species (normalised)",
        )
    else:
        add_check(
            "gate.raw_output_candidate_id_consistent",
            False,
            None,
            "raw_output.candidate_id absent or equals manifest.candidate_id",
        )
        add_check(
            "gate.raw_output_species_consistent",
            False,
            None,
            "raw_output.species matches manifest.species (normalised)",
        )

    # Every expected positive check id must be present and passed.
    expected_ids = expected_check_ids(species_norm if species_norm in {"species1", "species2"} else None)
    reported_checks = gd.get("checks") if isinstance(gd.get("checks"), list) else []
    by_id: dict[str, dict[str, Any]] = {}
    duplicate_check_ids: list[str] = []
    invalid_check_entries = 0
    for entry in reported_checks:
        if isinstance(entry, dict) and isinstance(entry.get("id"), str):
            check_id = entry["id"]
            if check_id in by_id:
                duplicate_check_ids.append(check_id)
            else:
                by_id[check_id] = entry
        else:
            invalid_check_entries += 1
    missing_ids = [check_id for check_id in expected_ids if check_id not in by_id]
    expected_not_passed = [
        check_id
        for check_id in expected_ids
        if check_id in by_id and by_id[check_id].get("passed") is not True
    ]
    reported_not_passed = [
        check_id for check_id, entry in by_id.items() if entry.get("passed") is not True
    ]
    expected_ok = (
        bool(expected_ids)
        and not missing_ids
        and not expected_not_passed
        and not duplicate_check_ids
        and invalid_check_entries == 0
    )
    add_check(
        "gate.expected_checks_present_and_passed",
        expected_ok,
        {
            "expected_count": len(expected_ids),
            "missing": missing_ids,
            "not_passed": expected_not_passed,
            "duplicate_ids": duplicate_check_ids,
            "invalid_check_entries": invalid_check_entries,
        },
        "every expected positive check id is present with passed True",
    )
    add_check(
        "gate.all_reported_checks_passed",
        bool(reported_checks) and not reported_not_passed and not duplicate_check_ids and invalid_check_entries == 0,
        {
            "reported_count": len(reported_checks),
            "not_passed_ids": reported_not_passed,
            "duplicate_ids": duplicate_check_ids,
            "invalid_check_entries": invalid_check_entries,
        },
        "no reported gate check has passed != True",
    )
    gate_summary["expected_check_ids"] = list(expected_ids)
    gate_summary["missing_expected_check_ids"] = missing_ids
    gate_summary["expected_checks_not_passed"] = expected_not_passed
    gate_summary["reported_not_passed_check_ids"] = reported_not_passed
    gate_summary["duplicate_check_ids"] = duplicate_check_ids

    # ------------------------------------------------------------------
    # 5. Compare the candidate's own gate_result.json (never trust it)
    # ------------------------------------------------------------------
    own_path = candidate_dir / "gate_result.json"
    own_summary: dict[str, Any] = {
        "path": str(own_path),
        "exists": False,
        "sha256": None,
        "parse_error": None,
        "passed": None,
        "candidate_id": None,
        "failed_checks": None,
        "raw_output_present": False,
    }
    own_data: dict[str, Any] | None = None
    try:
        own_summary["exists"] = own_path.is_file()
    except Exception:
        own_summary["exists"] = False
    if own_summary["exists"]:
        try:
            raw_own = own_path.read_bytes()
            own_summary["sha256"] = sha256_bytes(raw_own)
            try:
                parsed_own = json.loads(raw_own.decode("utf-8"))
            except Exception as exc:  # noqa: BLE001
                own_summary["parse_error"] = f"{type(exc).__name__}: {exc}"
            else:
                if isinstance(parsed_own, dict):
                    own_data = parsed_own
                    own_summary["passed"] = parsed_own.get("passed")
                    own_summary["candidate_id"] = parsed_own.get("candidate_id")
                    own_summary["failed_checks"] = parsed_own.get("failed_checks")
                    own_summary["raw_output_present"] = "raw_output" in parsed_own
                else:
                    own_summary["parse_error"] = "candidate gate_result top-level is not an object"
        except Exception as exc:  # noqa: BLE001
            own_summary["parse_error"] = f"cannot read candidate gate_result: {type(exc).__name__}: {exc}"

    if own_summary["exists"]:
        how = "own gate_result passed True" if (own_data or {}).get("passed") is True else "own gate_result present"
        fresh_passed = gd.get("passed") is True and gate_data is not None
        if (own_data or {}).get("passed") is True and not fresh_passed:
            add_audit_flag(
                "stale_passing_candidate_gate_result",
                f"candidate-shipped gate_result.json has passed=True ({how}) but fresh audit gate did not pass",
            )
        elif own_data is not None and gate_data is not None:
            try:
                own_equal = (
                    own_data.get("passed") == gate_data.get("passed")
                    and own_data.get("failed_checks") == gate_data.get("failed_checks")
                    and canonical_json(own_data.get("raw_output")) == canonical_json(gate_data.get("raw_output"))
                )
            except Exception:
                own_equal = False
            if not own_equal:
                add_audit_flag(
                    "candidate_gate_result_differs_from_fresh",
                    "candidate-shipped gate_result.json differs from the freshly reproduced gate result",
                )
        elif own_data is not None and gate_data is None and own_data.get("passed") is True:
            add_audit_flag(
                "stale_passing_candidate_gate_result",
                "candidate-shipped gate_result.json has passed=True but the fresh gate produced no parseable result",
            )

    # ------------------------------------------------------------------
    # 6. Two independent fresh-process evaluator reruns
    # ------------------------------------------------------------------
    reruns: list[dict[str, Any]] = []
    runnable = bool(script_info["exists"] and script_info["within_candidate"] and script_path is not None)
    for index in (1, 2):
        if runnable:
            rec = _run_process(
                [python_exe, "-B", "-W", "error", str(script_path)],
                script_path.parent,
                timeout,
            )
            rec["index"] = index
            rec["ran"] = True
            rec["parsed"] = None
            rec["json_parse_ok"] = False
            rec["json_object"] = False
            rec["json_error"] = None
            rec["canonical_json_sha256"] = None
            try:
                parsed_stdout = json.loads(rec["stdout"])
            except Exception as exc:  # noqa: BLE001
                rec["json_error"] = f"{type(exc).__name__}: {exc}"
            else:
                rec["parsed"] = parsed_stdout
                rec["json_parse_ok"] = True
                rec["json_object"] = isinstance(parsed_stdout, dict)
                rec["canonical_json_sha256"] = sha256_text(canonical_json(parsed_stdout))
        else:
            rec = {
                "index": index,
                "ran": False,
                "skip_reason": "evaluator script missing or outside candidate directory",
                "command": None,
                "cwd": None,
                "timeout_seconds": float(timeout),
                "exit_code": None,
                "runtime_seconds": None,
                "timed_out": False,
                "launch_error": None,
                "stdout": "",
                "stderr": "",
                "stdout_sha256": None,
                "stderr_sha256": None,
                "parsed": None,
                "json_parse_ok": False,
                "json_object": False,
                "json_error": "rerun not executed",
                "canonical_json_sha256": None,
            }
        reruns.append(rec)

    for rec in reruns:
        index = rec["index"]
        add_check(
            f"rerun{index}.ran",
            bool(rec["ran"]),
            rec["ran"],
            "evaluator launched in a fresh subprocess",
        )
        add_check(
            f"rerun{index}.exit_code_zero",
            rec["ran"] and rec["exit_code"] == 0 and not rec["timed_out"] and rec.get("launch_error") is None,
            {
                "exit_code": rec["exit_code"],
                "timed_out": rec["timed_out"],
                "launch_error": rec.get("launch_error"),
            },
            "fresh evaluator rerun exits 0 without timeout or launch error",
        )
        add_check(
            f"rerun{index}.json_parse_ok",
            bool(rec["json_parse_ok"]),
            {"ok": rec["json_parse_ok"], "error": rec["json_error"]},
            "fresh evaluator rerun stdout parses as JSON",
        )
        if (
            rec["ran"]
            and not rec["timed_out"]
            and isinstance(rec.get("runtime_seconds"), (int, float))
            and rec["runtime_seconds"] > GATE_LIMIT_SECONDS
        ):
            add_audit_flag(
                "rerun_slower_than_60_seconds",
                f"rerun {index} took {rec['runtime_seconds']}s (> {GATE_LIMIT_SECONDS:g}s)",
            )

    r1, r2 = reruns[0], reruns[1]
    c1 = canonical_json(r1["parsed"]) if r1["json_parse_ok"] else None
    c2 = canonical_json(r2["parsed"]) if r2["json_parse_ok"] else None
    craw = canonical_json(raw_output) if raw_output_present else None
    rerun_json_equal = c1 is not None and c2 is not None and c1 == c2
    run1_equals_raw = c1 is not None and craw is not None and c1 == craw
    run2_equals_raw = c2 is not None and craw is not None and c2 == craw
    sha1 = r1.get("stdout_sha256")
    sha2 = r2.get("stdout_sha256")
    stdout_sha_equal = sha1 is not None and sha1 == sha2
    nondeterministic = (
        (r1["json_parse_ok"] and r2["json_parse_ok"] and not rerun_json_equal)
        or (r1["json_parse_ok"] and raw_output_present and not run1_equals_raw)
        or (r2["json_parse_ok"] and raw_output_present and not run2_equals_raw)
    )
    determinism = {
        "rerun_stdout_sha256": {"run1": sha1, "run2": sha2},
        "stdout_sha256_equal": stdout_sha_equal,
        "rerun_json_equal": rerun_json_equal,
        "run1_equals_gate_raw_output": run1_equals_raw,
        "run2_equals_gate_raw_output": run2_equals_raw,
        "gate_raw_output_equal": run1_equals_raw and run2_equals_raw,
        "nondeterministic": nondeterministic,
        "gate_raw_output_sha256": sha256_text(craw) if craw is not None else None,
    }
    add_check(
        "determinism.rerun_json_equal",
        rerun_json_equal,
        {
            "both_parsed": r1["json_parse_ok"] and r2["json_parse_ok"],
            "equal": rerun_json_equal,
            "run1_stdout_sha256": sha1,
            "run2_stdout_sha256": sha2,
        },
        "two fresh reruns produce JSON-equal parsed stdout",
    )
    add_check(
        "determinism.run1_equals_gate_raw_output",
        run1_equals_raw,
        {"run1_parsed": r1["json_parse_ok"], "gate_raw_output_present": raw_output_present},
        "rerun 1 parsed JSON equals gate_result.raw_output",
    )
    add_check(
        "determinism.run2_equals_gate_raw_output",
        run2_equals_raw,
        {"run2_parsed": r2["json_parse_ok"], "gate_raw_output_present": raw_output_present},
        "rerun 2 parsed JSON equals gate_result.raw_output",
    )

    if r1["ran"] and r2["ran"]:
        if not stdout_sha_equal:
            add_audit_flag(
                "nondeterministic_stdout",
                f"rerun stdout SHA256 differ: run1={sha1} run2={sha2}",
            )
        if r1["json_parse_ok"] and r2["json_parse_ok"] and not rerun_json_equal:
            add_audit_flag("nondeterministic_json", "rerun 1 and rerun 2 parsed JSON differ")
        if raw_output_present and r1["json_parse_ok"] and not run1_equals_raw:
            add_audit_flag("rerun_mismatch_gate_raw_output", "rerun 1 parsed JSON differs from gate_result.raw_output")
        if raw_output_present and r2["json_parse_ok"] and not run2_equals_raw:
            add_audit_flag("rerun_mismatch_gate_raw_output", "rerun 2 parsed JSON differs from gate_result.raw_output")

    # ------------------------------------------------------------------
    # 7. Combine advisory flags (never automatic failures)
    # ------------------------------------------------------------------
    static_flag_details = [
        {
            "code": flag.get("code"),
            "source": "static",
            "line": flag.get("line"),
            "detail": flag.get("detail", ""),
        }
        for flag in static.get("flags", [])
        if isinstance(flag, dict) and isinstance(flag.get("code"), str)
    ]
    all_flag_details = static_flag_details + audit_flag_details
    flag_codes: list[str] = []
    for flag in all_flag_details:
        code = str(flag["code"])
        if code not in flag_codes:
            flag_codes.append(code)
    flag_codes = sorted(flag_codes)

    # ------------------------------------------------------------------
    # 8. Verdict and evidence assembly
    # ------------------------------------------------------------------
    failed_checks = [entry["id"] for entry in checks if not entry["passed"]]
    verdict = "pass" if not failed_checks else "fail"
    if not manifest_valid or not manifest_info["exists"]:
        classification = "malformed_candidate"
    elif verdict == "pass":
        classification = "pass_with_flags" if flag_codes else "pass"
    else:
        classification = "fail"
    passed_count = len(checks) - len(failed_checks)
    cid_label = cid if isinstance(cid, str) and cid.strip() else "<invalid-manifest>"
    result: dict[str, Any] = {
        "audit_version": AUDIT_VERSION,
        "candidate_dir": str(candidate_dir),
        "repo_root": str(repo_root) if repo_root is not None else None,
        "timeout_seconds": timeout,
        "hard_timeout_kill": True,
        "python_executable": python_exe,
        "manifest": manifest_info,
        "manifest_sha256": manifest_info["sha256"],
        "evaluator": script_info,
        "verifier": verifier_info,
        "gate_result": gate_summary,
        "candidate_gate_result": own_summary,
        "reruns": reruns,
        "rerun_stdout_sha256": {"run1": sha1, "run2": sha2},
        "determinism": determinism,
        "static_inspection": static,
        "audit_checks": checks,
        "failed_checks": failed_checks,
        "checks_passed": passed_count,
        "checks_total": len(checks),
        "flags": flag_codes,
        "flag_details": all_flag_details,
        "verdict": verdict,
        "classification": classification,
        "review_required": classification == "pass_with_flags",
        "summary": (
            f"{cid_label}: {classification} ({passed_count}/{len(checks)} audit checks passed; "
            f"flags={','.join(flag_codes) if flag_codes else 'none'})"
        ),
    }
    return result


def format_summary(result: dict[str, Any]) -> str:
    return str(result.get("summary", ""))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Independent fresh-process audit of one tournament candidate directory."
    )
    parser.add_argument("--candidate", required=True, help="candidate directory containing manifest.json")
    parser.add_argument("--repo-root", default=None, help="repository root (default: auto-located from this file)")
    parser.add_argument(
        "--timeout",
        type=float,
        default=DEFAULT_TIMEOUT_SECONDS,
        help=f"hard wall-clock timeout in seconds per subprocess (default {DEFAULT_TIMEOUT_SECONDS:g})",
    )
    parser.add_argument("--python", dest="python_exe", default="python3", help="Python executable for fresh processes")
    parser.add_argument("--json-out", default=None, help="optional path for the full audit JSON")
    args = parser.parse_args(argv)

    result = fresh_gate_audit(
        args.candidate,
        repo_root=args.repo_root,
        timeout=args.timeout,
        python_exe=args.python_exe,
    )
    text = json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False)
    if args.json_out:
        try:
            out_path = Path(args.json_out)
            out_path.parent.mkdir(parents=True, exist_ok=True)
            out_path.write_text(text + "\n", encoding="utf-8")
        except Exception as exc:  # noqa: BLE001
            print(f"cannot write --json-out: {type(exc).__name__}: {exc}", file=sys.stderr)
    print(text)
    return 0 if result.get("verdict") == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
