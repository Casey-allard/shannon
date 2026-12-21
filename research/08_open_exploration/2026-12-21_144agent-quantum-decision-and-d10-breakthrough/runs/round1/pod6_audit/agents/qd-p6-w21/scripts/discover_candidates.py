#!/usr/bin/env python3
"""Pod 6 sync-audit discovery: candidate witnesses/manifests + evidence files.

LIVE MODE (root hard-sync only)
--------------------------------
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        discover_candidates.py --root-sync-signal

This walks ONLY campaign_root/runs/round1 and runs/round2, and ONLY immediate
pod directories for Pods 1..5 (names matching pod[1-5], e.g. pod3_lower_bound).
Pod 6 directories are never scanned.  Without --root-sync-signal the live scan
refuses to run (exit 3): keep Round-1 isolation until the root announces sync.

It enumerates, for every file under those pod roots:
  * candidate witness/manifest JSON files, classified exactly by the
    kind-tagged object contract documented by the pinned verifier
    (discrete_z7, continuous_torus, npa_degree4, povm_code, lean_module,
    pod5_lean_evidence);
  * evidence documents named submission.json, README.md, POD_REPORT*,
    ROSTER* (role evidence, not sent to the verifier).
For each entry it computes sha256 and writes a discovery-only audit ledger
JSON (verdict "pending"; no verification is performed here).

TEST MODE (allowed before signal; use only campaign seeds/ or own dir)
----------------------------------------------------------------------
    discover_candidates.py --test-dir DIR [--out PATH]

No root signal is needed/consulted for a test-dir scan; scope is reported as
mode "test".  The exact same classifier and hashing code runs.

Run the pinned interpreter with -B and PYTHONDONTWRITEBYTECODE=1 so no
__pycache__ is left behind.  Stdlib only.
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
import time
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from typing import Any

SCHEMA_ID = "pod6.audit_ledger/1"
TOOL_NAME = "discover_candidates.py"
TOOL_VERSION = "1.0.0"

# Pinned verifier identity (PRIOR_STATE.md / checks/README.md, base a5a45703).
EXPECTED_VERIFIER_SHA256 = "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
EXPECTED_VERIFIER_VERSION = "1.1.0"
DEFAULT_PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"

# Certified lower bound at base a5a45703 (exact decimal string).
BASELINE_STR = "3.2588407547461085"
BASELINE = Fraction(BASELINE_STR)

PODS = ("pod1", "pod2", "pod3", "pod4", "pod5")
ROUNDS = ("round1", "round2")

WITNESS_KINDS = ("discrete_z7", "continuous_torus")
MANIFEST_KINDS = ("npa_degree4", "povm_code", "lean_module")
CANDIDATE_KINDS = WITNESS_KINDS + MANIFEST_KINDS + ("pod5_lean_evidence",)
EVIDENCE_KINDS = ("submission", "readme", "pod_report", "roster")

POD_NAME_RE = re.compile(r"^pod0?([1-5])(?:[_-]|$)", re.IGNORECASE)
ROUND_NAME_RE = re.compile(r"^round([12])(?:[_-]|$)", re.IGNORECASE)


class SyncSignalRequired(RuntimeError):
    """Raised when a live Pod-1..5 discovery is attempted without root signal."""


# ---------------------------------------------------------------------------
# Small deterministic helpers
# ---------------------------------------------------------------------------

def utc_now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def is_finite_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def default_campaign_root() -> Path:
    # .../runs/round1/pod6_audit/agents/qd-p6-w21/scripts/discover_candidates.py
    return Path(__file__).resolve().parents[6]


def default_agent_dir() -> Path:
    return Path(__file__).resolve().parents[1]


def display_rel(campaign_root: Path, path: Path) -> str:
    """Path as the pinned verifier displays it (relpath from campaign root cwd)."""
    return Path(os.path.relpath(str(path), str(campaign_root))).as_posix()


def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-standard JSON constant {token!r}")


def _no_duplicate_keys(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"duplicate JSON key {key!r}")
        obj[key] = value
    return obj


def loads_strict_bytes(raw: bytes) -> Any:
    """Strict JSON: UTF-8, no duplicate keys, no NaN/Infinity/-Infinity."""
    text = raw.decode("utf-8")
    return json.loads(text, parse_constant=_reject_constant,
                      object_pairs_hook=_no_duplicate_keys)


def decimal_root(M: int, d: int, digits: int = 20) -> str:
    """High-precision decimal root of a *claimed* (M, d); display only."""
    with localcontext() as ctx:
        ctx.prec = digits + 12
        value = Decimal(M) ** (Decimal(1) / Decimal(d))
    return format(value, f".{digits}g")


def exact_baseline_compare(M: Any, d: Any):
    """Exact Fraction(M) > Fraction(BASELINE_STR)**d; None if inputs invalid."""
    if not (is_int(M) and is_int(d) and M >= 1 and 1 <= d <= 16):
        return None
    rhs = BASELINE ** d
    minimal = rhs.numerator // rhs.denominator + 1
    return {"beats_certified_baseline": bool(Fraction(M) > rhs),
            "minimal_M_to_beat_baseline": int(minimal)}


def infer_agent(rel_path: str):
    """Agent directory = segment after the LAST 'agents' directory before the file.

    Using the last occurrence matters in test mode: the fixture itself lives
    under .../pod6_audit/agents/qd-p6-w21/tests/.../pod1_demo/agents/agent-a/...
    and the pod's own agents/<name>/ segment is the meaningful one.
    """
    parts = Path(rel_path).parts
    agent = None
    for idx, part in enumerate(parts[:-1]):
        if part == "agents" and idx + 1 < len(parts) - 1:
            agent = parts[idx + 1]
    return agent


def infer_round_pod_from_parts(parts) -> tuple[str | None, str | None]:
    round_name = None
    pod_name = None
    for part in parts:
        if round_name is None:
            m = ROUND_NAME_RE.match(part)
            if m:
                round_name = f"round{m.group(1)}"
        if pod_name is None:
            m = POD_NAME_RE.match(part)
            if m:
                pod_name = f"pod{m.group(1)}"
    return round_name, pod_name


def doc_kind_from_name(name: str):
    lower = name.lower()
    if lower == "submission.json":
        return "submission"
    if lower == "readme.md":
        return "readme"
    if lower.startswith("pod_report"):
        return "pod_report"
    if lower.startswith("roster"):
        return "roster"
    return None


# ---------------------------------------------------------------------------
# Candidate classification (independent re-implementation of the verifier's
# documented content contract; deliberately does NOT import the verifier).
# ---------------------------------------------------------------------------

def classify_json_object(obj: Any):
    """Return the audit kind string for a recognized witness/manifest, else None."""
    if not isinstance(obj, dict):
        return None
    kind = obj.get("manifest_kind", obj.get("kind"))
    if isinstance(kind, str) and kind in CANDIDATE_KINDS:
        if kind == "pod5_lean_evidence":
            return None
        return kind
    if obj.get("schema") == "pod5-lean-evidence/1":
        return "pod5_lean_evidence"
    if isinstance(obj.get("modules"), list) and isinstance(obj.get("lean"), dict):
        return "pod5_lean_evidence"
    return None


def blank_claimed() -> dict:
    return {
        "M": None,
        "d": None,
        "record": None,
        "record_source": None,
        "root": None,
        "beats_certified_baseline": None,
        "minimal_M_to_beat_baseline": None,
        "claim_type": None,
        "claim_id": None,
        "witness_id": None,
        "threshold": None,
        "claimed_bound": None,
        "m": None,
        "level": None,
    }


def extract_claimed(obj: dict, kind: str) -> dict:
    """Best-effort extraction of the claimed M / record / quantum claim metadata.

    Values here are CLAIMS read from the artifact; they are never treated as
    verified.  Only exact integer (claimed_M, d) arithmetic is used for the
    baseline comparison; the root is computed with Decimal for display.
    """
    c = blank_claimed()
    if kind in WITNESS_KINDS:
        wid = obj.get("witness_id")
        if isinstance(wid, str):
            c["witness_id"] = wid
        M = obj.get("claimed_M")
        d = obj.get("d")
        if is_int(M):
            c["M"] = M
        if is_int(d):
            c["d"] = d
        for key in ("claimed_record", "record", "claimed_bound", "bound", "claimed_value"):
            if key in obj and (isinstance(obj[key], str) or is_finite_number(obj[key])):
                c["record"] = str(obj[key])
                c["record_source"] = f"field:{key}"
                break
        if c["M"] is not None and c["d"] is not None:
            c["root"] = decimal_root(c["M"], c["d"])
            if c["record"] is None:
                c["record"] = c["root"]
                c["record_source"] = "computed_from_claimed_M_and_d"
            ex = exact_baseline_compare(c["M"], c["d"])
            if ex is not None:
                c["beats_certified_baseline"] = ex["beats_certified_baseline"]
                c["minimal_M_to_beat_baseline"] = ex["minimal_M_to_beat_baseline"]
    elif kind == "npa_degree4":
        cid = obj.get("claim_id")
        if isinstance(cid, str):
            c["claim_id"] = cid
        ct = obj.get("claim_type")
        if isinstance(ct, str):
            c["claim_type"] = ct
        if is_int(obj.get("level")):
            c["level"] = obj.get("level")
        receipt = obj.get("dual_receipt") if isinstance(obj.get("dual_receipt"), dict) else {}
        threshold = receipt.get("threshold", obj.get("threshold"))
        if is_finite_number(threshold):
            c["threshold"] = threshold
        cb = obj.get("claimed_bound", obj.get("claimed_upper_bound"))
        if is_finite_number(cb):
            c["claimed_bound"] = cb
            c["record"] = str(cb)
            c["record_source"] = "field:claimed_bound"
    elif kind == "povm_code":
        cid = obj.get("claim_id")
        if isinstance(cid, str):
            c["claim_id"] = cid
        ct = obj.get("claim_type")
        if isinstance(ct, str):
            c["claim_type"] = ct
        if is_int(obj.get("m")):
            c["m"] = obj.get("m")
    elif kind in ("lean_module", "pod5_lean_evidence"):
        cid = obj.get("claim_id")
        if isinstance(cid, str):
            c["claim_id"] = cid
        if isinstance(obj.get("id"), str) and c["claim_id"] is None:
            c["claim_id"] = obj["id"]
    return c


def new_candidate(*, path: str, sha256: str | None, size_bytes: int | None,
                  round_name: str | None, pod: str | None, pod_dir: str | None,
                  agent: str | None, kind: str, claimed: dict,
                  role: str | None = None, notes: str = "") -> dict:
    cid = claimed.get("witness_id") or claimed.get("claim_id")
    if role is None:
        role = "witness" if kind in WITNESS_KINDS else "manifest"
    return {
        "path": path,
        "sha256": sha256,
        "size_bytes": size_bytes,
        "round": round_name,
        "pod": pod,
        "pod_dir": pod_dir,
        "agent": agent,
        "id": cid,
        "role": role,
        "kind": kind,
        "verifier_target": True,
        "claimed": claimed,
        "verdict": "pending",
        "verifier_status": None,
        "verified": False,
        "accepted": False,
        "failed_checks": [],
        "verified_beats_baseline": None,
        "notes": notes,
    }


def new_evidence(*, path: str, sha256: str | None, size_bytes: int | None,
                 round_name: str | None, pod: str | None, pod_dir: str | None,
                 agent: str | None, kind: str, json_parse_ok, notes: str) -> dict:
    return {
        "path": path,
        "sha256": sha256,
        "size_bytes": size_bytes,
        "round": round_name,
        "pod": pod,
        "pod_dir": pod_dir,
        "agent": agent,
        "owner": agent if agent else pod,
        "kind": kind,
        "role": "evidence",
        "verifier_target": False,
        "json_parse_ok": json_parse_ok,
        "notes": notes,
    }


# ---------------------------------------------------------------------------
# Verifier identity
# ---------------------------------------------------------------------------

def verifier_identity(campaign_root: Path, python: str = DEFAULT_PYTHON) -> dict:
    vpath = campaign_root / "checks" / "verify_lower_and_quantum.py"
    info = {
        "path": "checks/verify_lower_and_quantum.py",
        "sha256": None,
        "expected_sha256": EXPECTED_VERIFIER_SHA256,
        "pinned_sha256_match": False,
        "version": None,
        "expected_version": EXPECTED_VERIFIER_VERSION,
        "version_match": False,
        "schema_error": None,
    }
    if not vpath.is_file():
        info["schema_error"] = "pinned verifier file is missing"
        return info
    info["sha256"] = sha256_file(vpath)
    info["pinned_sha256_match"] = info["sha256"] == EXPECTED_VERIFIER_SHA256
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    try:
        proc = subprocess.run(
            [python, "-B", "-W", "error", str(vpath), "--schema"],
            cwd=str(campaign_root), env=env, capture_output=True, text=True,
        )
    except OSError as exc:
        info["schema_error"] = f"{type(exc).__name__}: {exc}"
        return info
    if proc.returncode != 0:
        info["schema_error"] = (proc.stderr or proc.stdout or "").strip()[-2000:] or f"exit {proc.returncode}"
        return info
    try:
        schema = json.loads(proc.stdout)
        version = schema.get("version")
    except Exception as exc:  # noqa: BLE001 - report any parse failure
        info["schema_error"] = f"cannot parse --schema output: {type(exc).__name__}: {exc}"
        return info
    info["version"] = version if isinstance(version, str) else None
    info["version_match"] = info["version"] == EXPECTED_VERIFIER_VERSION
    return info


# ---------------------------------------------------------------------------
# Discovery
# ---------------------------------------------------------------------------

def _expected_live_pod_dirs(campaign_root: Path, rounds, pods):
    """Yield (round, pod, dir or None) for every expected pod slot in live mode."""
    for rnd in rounds:
        rdir = campaign_root / "runs" / rnd
        children = []
        if rdir.is_dir():
            children = sorted(p for p in rdir.iterdir() if p.is_dir())
        for pod in pods:
            digit = pod[-1]
            matches = []
            for child in children:
                m = POD_NAME_RE.match(child.name)
                if m and m.group(1) == digit:
                    matches.append(child)
            if not matches:
                yield rnd, pod, None
            for match in matches:
                yield rnd, pod, match


def _scan_root(root_abs: Path, campaign_root: Path, *,
               fallback_round: str | None, fallback_pod: str | None,
               fallback_pod_dir: str, live: bool, counters: dict):
    """Scan one directory tree.  Returns lists of candidate/evidence records.

    counters: dict with keys other_json_count, ignored_parse_errors, notes,
              anomalies (all updated in place).
    """
    candidates: list[dict] = []
    evidence: list[dict] = []
    for dirpath, dirnames, filenames in os.walk(root_abs, followlinks=False):
        dirnames.sort()
        for fn in sorted(filenames):
            p = Path(dirpath) / fn
            lower = fn.lower()
            is_json = lower.endswith(".json")
            doc_kind = doc_kind_from_name(fn)
            if not is_json and doc_kind is None:
                continue
            rel_disp = display_rel(campaign_root, p)
            if p.is_symlink() or not p.is_file():
                counters["anomalies"].append(
                    f"symlink/non-regular file skipped (not followed): {rel_disp}")
                if doc_kind is not None:
                    evidence.append(new_evidence(
                        path=rel_disp, sha256=None, size_bytes=None,
                        round_name=fallback_round, pod=fallback_pod,
                        pod_dir=fallback_pod_dir, agent=infer_agent(rel_disp),
                        kind=doc_kind, json_parse_ok=None,
                        notes="symlink or non-regular file skipped (not followed)"))
                continue
            try:
                size = p.stat().st_size
                raw = p.read_bytes()
                digest = hashlib.sha256(raw).hexdigest()
            except OSError as exc:
                counters["anomalies"].append(f"unreadable file skipped: {rel_disp}: {exc}")
                if doc_kind is not None:
                    evidence.append(new_evidence(
                        path=rel_disp, sha256=None, size_bytes=None,
                        round_name=fallback_round, pod=fallback_pod,
                        pod_dir=fallback_pod_dir, agent=infer_agent(rel_disp),
                        kind=doc_kind, json_parse_ok=None,
                        notes=f"read error: {type(exc).__name__}: {exc}"))
                continue

            if live:
                round_name, pod_name, pod_dir = fallback_round, fallback_pod, fallback_pod_dir
            else:
                rp_parts = Path(rel_disp).parts
                inferred_round, inferred_pod = infer_round_pod_from_parts(rp_parts)
                round_name = inferred_round
                pod_name = inferred_pod
                # Nearest ancestor directory (inside the scan root) whose name
                # identifies a pod; otherwise the scan root itself.
                pod_dir = fallback_pod_dir
                current = p.parent
                while True:
                    m = POD_NAME_RE.match(current.name)
                    if m:
                        pod_dir = display_rel(campaign_root, current)
                        break
                    if current == root_abs or current.parent == current:
                        break
                    current = current.parent

            # Agent is the segment after agents/ INSIDE the pod root; this
            # avoids matching an outer .../agents/<pod6-worker>/ prefix in
            # test mode (fixtures live under this agent's own directory).
            if pod_dir and rel_disp.startswith(pod_dir + "/"):
                agent = infer_agent(rel_disp[len(pod_dir) + 1:])
            else:
                agent = infer_agent(rel_disp)

            if not is_json:
                # Non-JSON evidence document (README.md etc.).
                evidence.append(new_evidence(
                    path=rel_disp, sha256=digest, size_bytes=size,
                    round_name=round_name, pod=pod_name, pod_dir=pod_dir,
                    agent=agent, kind=doc_kind, json_parse_ok=None,
                    notes=f"{doc_kind} document"))
                continue

            try:
                obj = loads_strict_bytes(raw)
            except Exception as exc:  # noqa: BLE001 - classify parse failure
                if doc_kind is not None:
                    evidence.append(new_evidence(
                        path=rel_disp, sha256=digest, size_bytes=size,
                        round_name=round_name, pod=pod_name, pod_dir=pod_dir,
                        agent=agent, kind=doc_kind, json_parse_ok=False,
                        notes=f"JSON parse error: {type(exc).__name__}: {exc}"))
                else:
                    counters["other_json_count"] += 1
                    counters["ignored_parse_errors"].append(f"{rel_disp}: {exc}")
                continue

            cand_kind = classify_json_object(obj)
            if cand_kind is not None:
                candidates.append(new_candidate(
                    path=rel_disp, sha256=digest, size_bytes=size,
                    round_name=round_name, pod=pod_name, pod_dir=pod_dir,
                    agent=agent, kind=cand_kind,
                    claimed=extract_claimed(obj, cand_kind),
                    notes=f"discovered {cand_kind} candidate"))
                continue

            if doc_kind is not None:
                evidence.append(new_evidence(
                    path=rel_disp, sha256=digest, size_bytes=size,
                    round_name=round_name, pod=pod_name, pod_dir=pod_dir,
                    agent=agent, kind=doc_kind, json_parse_ok=True,
                    notes=f"{doc_kind} document (strict JSON parsed)"))
            else:
                counters["other_json_count"] += 1
    return candidates, evidence


def compute_summary(candidates: list[dict], evidence: list[dict],
                    other_json_count: int) -> dict:
    """Counts shared by discovery and verification ledgers."""
    cand_kinds = sorted({c["kind"] for c in candidates})
    evid_kinds = sorted({e["kind"] for e in evidence})
    by_kind = {}
    for kind in cand_kinds:
        group = [c for c in candidates if c["kind"] == kind]
        by_kind[kind] = {
            "candidates": len(group),
            "verified_survivors": sum(1 for c in group if c.get("verified") is True),
            "accepted": sum(1 for c in group if c.get("accepted") is True),
            "rejected": sum(1 for c in group if c.get("verdict") == "rejected"),
            "verified_baseline_beats": sum(1 for c in group if c.get("verified_beats_baseline") is True),
        }
    verified = [c for c in candidates if c.get("verified") is True]
    baseline_beats = []
    for c in candidates:
        if c.get("verified_beats_baseline") is True:
            baseline_beats.append({
                "path": c["path"],
                "id": c.get("id"),
                "kind": c["kind"],
                "M": c["claimed"].get("M"),
                "d": c["claimed"].get("d"),
                "root": c["claimed"].get("root"),
                "verified": True,
                "accepted": bool(c.get("accepted")),
                "status": c.get("verdict"),
            })
    claimed_beats = []
    for c in candidates:
        if c["claimed"].get("beats_certified_baseline") is True:
            claimed_beats.append({
                "path": c["path"],
                "id": c.get("id"),
                "kind": c["kind"],
                "M": c["claimed"].get("M"),
                "d": c["claimed"].get("d"),
                "root": c["claimed"].get("root"),
                "verified": bool(c.get("verified")),
                "accepted": bool(c.get("accepted")),
                "status": c.get("verdict"),
            })
    return {
        "total_files": len(candidates) + len(evidence),
        "candidate_count": len(candidates),
        "evidence_count": len(evidence),
        "other_json_count": int(other_json_count),
        "candidates_by_kind": {k: sum(1 for c in candidates if c["kind"] == k) for k in cand_kinds},
        "evidence_by_kind": {k: sum(1 for e in evidence if e["kind"] == k) for k in evid_kinds},
        "pending_verification": sum(1 for c in candidates if c.get("verdict") == "pending"),
        "verified_survivors": len(verified),
        "verified_ok": len(verified),
        "accepted_certificates": sum(1 for c in candidates if c.get("accepted") is True),
        "rejected": sum(1 for c in candidates if c.get("verdict") == "rejected"),
        "not_checked": sum(1 for c in candidates if c.get("verdict") == "not_checked"),
        "claimed_baseline_beats": len(claimed_beats),
        "verified_baseline_beats": len(baseline_beats),
        "by_kind": by_kind,
        "baseline_beats": baseline_beats,
        "claimed_baseline_beats_list": claimed_beats,
    }


def build_ledger(campaign_root, *, test_dir=None, root_sync_signal: bool = False,
                 rounds=ROUNDS, pods=PODS, python: str = DEFAULT_PYTHON) -> dict:
    """Discover candidates/evidence and return a discovery-only ledger dict.

    Raises SyncSignalRequired when test_dir is None and root_sync_signal is
    false: live Pod-1..5 scanning is gated on the root hard sync.
    """
    cr = Path(campaign_root).resolve()
    rounds = tuple(rounds)
    pods = tuple(pods)
    if not (cr / "COMMON_BRIEF.md").is_file() or not (cr / "checks").is_dir():
        raise FileNotFoundError(
            f"campaign root does not look like the campaign (missing COMMON_BRIEF.md/checks): {cr}")

    live = test_dir is None
    if live and not root_sync_signal:
        raise SyncSignalRequired(
            "live discovery over Pods 1-5 is gated on the root hard-sync signal; "
            "pass --root-sync-signal only after the root announces SYNC_01/SYNC_02, "
            "or use --test-dir on seeds/ or your own directory")

    anomalies: list[str] = []
    infra_errors: list[str] = []
    candidates: list[dict] = []
    evidence: list[dict] = []
    other_json_count = 0
    pod_root_entries: list[dict] = []

    if live:
        scope = {"rounds": list(rounds), "pods": list(pods), "test_dir": None,
                 "excluded": ["pod6_audit"]}
        for rnd, pod, pdir in _expected_live_pod_dirs(cr, rounds, pods):
            if pdir is None:
                pod_root_entries.append({
                    "round": rnd, "pod": pod, "path": None, "present": False,
                    "candidate_count": 0, "evidence_count": 0, "other_json_count": 0,
                    "notes": "no pod directory present in this round",
                })
                continue
            rel_dir = display_rel(cr, pdir)
            counters = {"other_json_count": 0, "ignored_parse_errors": [], "anomalies": []}
            c_list, e_list = _scan_root(
                pdir, cr, fallback_round=rnd, fallback_pod=pod,
                fallback_pod_dir=rel_dir, live=True, counters=counters)
            candidates.extend(c_list)
            evidence.extend(e_list)
            other_json_count += counters["other_json_count"]
            anomalies.extend(counters["anomalies"])
            for err in counters["ignored_parse_errors"]:
                anomalies.append(f"ignored non-candidate JSON parse error: {err}")
            pod_root_entries.append({
                "round": rnd, "pod": pod, "path": rel_dir, "present": True,
                "candidate_count": len(c_list), "evidence_count": len(e_list),
                "other_json_count": counters["other_json_count"],
                "notes": "scanned",
            })
        mode = "live"
        root_signal_recorded = True
    else:
        td = Path(test_dir)
        if not td.is_absolute():
            td = (Path.cwd() / td)
        td = td.resolve()
        if not td.is_dir():
            raise FileNotFoundError(f"--test-dir is not a directory: {td}")
        scope = {"rounds": list(rounds), "pods": list(pods),
                 "test_dir": display_rel(cr, td), "excluded": ["pod6_audit"]}
        counters = {"other_json_count": 0, "ignored_parse_errors": [], "anomalies": []}
        c_list, e_list = _scan_root(
            td, cr, fallback_round=None, fallback_pod=None,
            fallback_pod_dir=display_rel(cr, td), live=False, counters=counters)
        candidates.extend(c_list)
        evidence.extend(e_list)
        other_json_count += counters["other_json_count"]
        anomalies.extend(counters["anomalies"])
        for err in counters["ignored_parse_errors"]:
            anomalies.append(f"ignored non-candidate JSON parse error: {err}")
        # Group counts by pod_dir for a useful per-root overview in test mode.
        groups: dict[str, dict] = {}
        for c in candidates:
            g = groups.setdefault(c["pod_dir"], {"round": c["round"], "pod": c["pod"],
                                                 "candidate_count": 0, "evidence_count": 0})
            g["candidate_count"] += 1
        for e in evidence:
            g = groups.setdefault(e["pod_dir"], {"round": e["round"], "pod": e["pod"],
                                                 "candidate_count": 0, "evidence_count": 0})
            g["evidence_count"] += 1
        if not groups:
            groups[display_rel(cr, td)] = {"round": None, "pod": None,
                                           "candidate_count": 0, "evidence_count": 0}
        for pod_dir in sorted(groups):
            g = groups[pod_dir]
            pod_root_entries.append({
                "round": g["round"], "pod": g["pod"], "path": pod_dir, "present": True,
                "candidate_count": g["candidate_count"],
                "evidence_count": g["evidence_count"],
                "other_json_count": other_json_count if len(groups) == 1 else 0,
                "notes": "test-mode scan (not a live pod audit)",
            })
        mode = "test"
        root_signal_recorded = bool(root_sync_signal)

    candidates.sort(key=lambda c: c["path"])
    evidence.sort(key=lambda e: e["path"])
    pod_root_entries.sort(key=lambda r: (r["round"] or "", r["pod"] or "", r["path"] or ""))

    verifier_info = verifier_identity(cr, python=python)
    if not verifier_info["pinned_sha256_match"]:
        infra_errors.append(
            "verifier sha256 mismatch: expected "
            f"{EXPECTED_VERIFIER_SHA256}, got {verifier_info['sha256']}")
    if not verifier_info["version_match"]:
        infra_errors.append(
            f"verifier version mismatch: expected {EXPECTED_VERIFIER_VERSION}, "
            f"got {verifier_info['version']!r} (schema_error={verifier_info['schema_error']!r})")

    summary = compute_summary(candidates, evidence, other_json_count)
    if other_json_count == 0 and not live:
        pass
    ledger = {
        "schema": SCHEMA_ID,
        "ledger_kind": "discovery",
        "generated_at_utc": utc_now(),
        "completed_at_utc": None,
        "tool": {"name": TOOL_NAME, "version": TOOL_VERSION},
        "campaign_root": str(cr),
        "mode": mode,
        "root_sync_signal": root_signal_recorded,
        "scope": scope,
        "verifier": verifier_info,
        "pod_roots": pod_root_entries,
        "summary": summary,
        "candidates": candidates,
        "evidence_files": evidence,
        "verifier_runs": [],
        "scan_events": [],
        "anomalies": anomalies,
        "infra_errors": infra_errors,
        "notes": ("Discovery only: no candidate has been verified yet "
                  "(all verdicts are 'pending')."),
    }
    return ledger


def write_json_atomic(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, allow_nan=False) + "\n"
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()


def summarize_stdout(ledger: dict) -> str:
    s = ledger["summary"]
    lines = [
        f"ledger_kind={ledger['ledger_kind']} mode={ledger['mode']} "
        f"schema={ledger['schema']}",
        f"candidates={s['candidate_count']} evidence={s['evidence_count']} "
        f"other_json_ignored={s['other_json_count']}",
        f"pending={s['pending_verification']} verified_survivors={s['verified_survivors']} "
        f"accepted_certificates={s['accepted_certificates']} rejected={s['rejected']} "
        f"not_checked={s['not_checked']}",
        f"claimed_baseline_beats={s['claimed_baseline_beats']} "
        f"verified_baseline_beats={s['verified_baseline_beats']}",
        f"anomalies={len(ledger['anomalies'])} infra_errors={len(ledger['infra_errors'])}",
    ]
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Pod 6 audit discovery: classify candidates + hash evidence "
                    "into an audit ledger (live Pod-1..5 scan gated on root signal).")
    ap.add_argument("--campaign-root", default=None,
                    help="campaign root (default: six levels above this script)")
    ap.add_argument("--root-sync-signal", action="store_true",
                    help="confirm the root announced hard sync; required for live Pod 1..5 scan")
    ap.add_argument("--test-dir", default=None,
                    help="scan only this directory (test mode; use seeds/ or own dir)")
    ap.add_argument("--rounds", default=",".join(ROUNDS),
                    help="comma-separated rounds for live mode (default round1,round2)")
    ap.add_argument("--pods", default=",".join(PODS),
                    help="comma-separated pods for live mode (default pod1..pod5)")
    ap.add_argument("--python", default=DEFAULT_PYTHON,
                    help="pinned interpreter used to query the verifier --schema")
    ap.add_argument("--out", default=None,
                    help="ledger output path (default <agent>/out/audit_ledger.discovery.json)")
    args = ap.parse_args(argv)

    cr = Path(args.campaign_root).resolve() if args.campaign_root else default_campaign_root()
    rounds = tuple(x.strip() for x in args.rounds.split(",") if x.strip())
    pods = tuple(x.strip() for x in args.pods.split(",") if x.strip())
    bad = [p for p in pods if p not in PODS]
    if bad:
        ap.error(f"pods must be among {PODS}: got {bad}")
    bad = [r for r in rounds if r not in ROUNDS]
    if bad:
        ap.error(f"rounds must be among {ROUNDS}: got {bad}")

    try:
        ledger = build_ledger(cr, test_dir=args.test_dir,
                              root_sync_signal=bool(args.root_sync_signal),
                              rounds=rounds, pods=pods, python=args.python)
    except SyncSignalRequired as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 3
    except FileNotFoundError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    out = Path(args.out) if args.out else default_agent_dir() / "out" / "audit_ledger.discovery.json"
    out = out.resolve() if out.is_absolute() else (Path.cwd() / out).resolve()
    write_json_atomic(out, ledger)
    print(summarize_stdout(ledger))
    print(f"ledger_written={out}")
    return 0 if not ledger["infra_errors"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
