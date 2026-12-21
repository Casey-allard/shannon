#!/usr/bin/env python3
"""Deterministic Round-1 sync-audit aggregator for p6_lead (Hard Sync Barrier).

Scans ``runs/round1/``, parses every ``submission.json``, validates required
contract fields and artifact pairs (``script.py`` + output OR ``*.lean`` + log
+ ``README.md``), re-reads ``gate_result_sync.json`` (and compares against
``gate_result.json`` / ``manifest.json`` when present), runs Bucket 1-28
validation, auto-rejected-family screening, and duplicate clustering, and emits
a deterministic JSON summary for ``p6_lead``.

Read-only with respect to ``runs/round1/``. Uses Python standard library only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
import tempfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "round1-sync-audit-aggregator/1.0"

ALLOWED_STATUS = frozenset(
    {
        "proved (Lean)",
        "proved (written proof)",
        "computer-assisted (exact arithmetic)",
        "numerical",
        "refuted",
        "conjecture",
        "killed",
    }
)

KILLED_OR_REFUTED_STATUS = frozenset({"killed", "refuted"})

CORE_REQUIRED_SUBMISSION_FIELDS = frozenset(
    {
        "agent",
        "pod",
        "claim",
        "status",
        "is_candidate",
        "scripts",
        "outputs",
        "files",
        "falsifier",
        "closed_bucket_check",
    }
)

TEMPLATE_EXTRA_FIELDS = frozenset({"subteam", "gate_passed"})

EXPECTED_PODS: dict[str, int] = {
    "pod1_transplant": 24,
    "pod2_vrana": 24,
    "pod3_globald": 24,
    "pod4_witness": 24,
    "pod5_lean": 24,
    "pod6_redteam": 24,
}

# Constants matching checks/verify_candidate.py (2026-12-20-v7)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7

# Patterns aligned with exclusion_buckets.json auto_rejected_families
AUTO_REJECT_FAMILY_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    (
        "any fixed-level Lasserre/Terwilliger SDP",
        re.compile(
            r"\bfixed[- ]level\s+(?:lasserre|terwilliger|sos|theta_k)\b"
            r"|\b(?:lasserre|terwilliger)[- ]\d+\s+sdp\b"
            r"|\b(?:lasserre|terwilliger)\s+hierarchy\s+(?:at\s+)?(?:fixed|constant|level)\b",
            re.IGNORECASE,
        ),
    ),
    (
        "any l2/Hilbert norm",
        re.compile(
            r"\b(?:l_?2|ell_?2|hilbert(?:[- ]space)?)\s+(?:norm|psd\s+relaxation|orthogonal\s+rep)\b"
            r"|\bhilbert[- ]space\s+psd\b",
            re.IGNORECASE,
        ),
    ),
    (
        "any field/submodular Haemers rank",
        re.compile(
            r"\b(?:field|fractional|submodular|non[- ]commutative|catalytic)\s+haemers\b"
            r"|\bhaemers\s+(?:rank|minrk)\b",
            re.IGNORECASE,
        ),
    ),
    (
        "any degree-2 RLT/Shor LP",
        re.compile(
            r"\b(?:degree[- ]2|deg[- ]2)\s+(?:rlt|shor|moment)\s*(?:lp|sdp)?\b"
            r"|\brlt[- ]2\b"
            r"|\bshor\s+(?:lifting|lp|sdp)\b",
            re.IGNORECASE,
        ),
    ),
    (
        "any scalar 3-tensor functor",
        re.compile(
            r"\bscalar\s+(?:strong[- ]product\s+)?3[- ]tensor\s+functor\b"
            r"|\bclique\s+3[- ]tensor\s+functor\b",
            re.IGNORECASE,
        ),
    ),
)

EXPLICIT_KILL_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(r"\bkilled\s+as\s+duplicate\s+of\s+bucket\s+(\d+)\b", re.IGNORECASE),
    re.compile(r"\bexact\s+kill\b.*\bbucket\s+(\d+)\b", re.IGNORECASE),
    re.compile(r"\bduplicate\s+of\s+bucket\s+(\d+)\b", re.IGNORECASE),
    re.compile(r"\bcollapses?\s+to\s+bucket\s+(\d+)\b", re.IGNORECASE),
    re.compile(r"\breduces?\s+to\s+bucket\s+(\d+)\b", re.IGNORECASE),
)

LOG_NAME_RE = re.compile(r"(?:compile|lean_log|axiom|build_log|verify_log|check_log|\.log$)", re.IGNORECASE)
SORRY_RE = re.compile(r"(?<![A-Za-z0-9_])sorry(?![A-Za-z0-9_])")
TOKEN_RE = re.compile(r"[a-z0-9]+")
STOPWORDS = frozenset(
    {
        "the",
        "and",
        "for",
        "that",
        "with",
        "from",
        "this",
        "are",
        "was",
        "were",
        "not",
        "but",
        "all",
        "any",
        "has",
        "have",
        "had",
        "its",
        "our",
        "via",
        "into",
        "over",
        "under",
        "does",
        "did",
        "can",
        "may",
    }
)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, ensure_ascii=True, separators=(",", ":"))


def _rel_str(path: Path, base: Path) -> str:
    try:
        return path.resolve().relative_to(base.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _load_json(path: Path) -> tuple[Any | None, str | None]:
    try:
        raw = path.read_text(encoding="utf-8")
    except Exception as exc:  # noqa: BLE001
        return None, f"{type(exc).__name__}: {exc}"
    try:
        return json.loads(raw), None
    except json.JSONDecodeError as exc:
        return None, f"JSONDecodeError: {exc}"


def _norm_text(text: str) -> str:
    return " ".join(text.lower().split())


def _tokenize_claim(text: str) -> frozenset[str]:
    return frozenset(t for t in TOKEN_RE.findall(text.lower()) if len(t) >= 3 and t not in STOPWORDS)


def _jaccard(a: frozenset[str], b: frozenset[str]) -> float:
    if not a and not b:
        return 0.0
    union = len(a | b)
    return len(a & b) / union if union else 0.0


def _pod_from_path(path: Path, round_dir: Path) -> str | None:
    try:
        rel = path.relative_to(round_dir)
    except ValueError:
        return None
    return rel.parts[0] if rel.parts else None


def _subteam_from_path(path: Path, round_dir: Path) -> str | None:
    parts = path.relative_to(round_dir).parts
    if "subteams" in parts:
        idx = parts.index("subteams")
        if idx + 1 < len(parts):
            return parts[idx + 1]
    return None


def _finite_number(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _load_buckets(buckets_path: Path) -> dict[str, Any]:
    raw_bytes = buckets_path.read_bytes()
    data = json.loads(raw_bytes.decode("utf-8"))
    buckets_raw = data.get("buckets", [])
    by_id: dict[int, str] = {}
    for entry in buckets_raw:
        bid = entry.get("id")
        name = entry.get("name")
        if isinstance(bid, int) and not isinstance(bid, bool) and isinstance(name, str):
            by_id[bid] = name
    auto_families = data.get("auto_rejected_families", [])
    return {
        "path": str(buckets_path),
        "sha256": _sha256_bytes(raw_bytes),
        "by_id": by_id,
        "valid_ids": frozenset(by_id.keys()),
        "auto_rejected_families": [str(f) for f in auto_families] if isinstance(auto_families, list) else [],
    }


def _should_skip_path(path: Path, round_dir: Path) -> bool:
    try:
        parts = path.relative_to(round_dir).parts
    except ValueError:
        return True
    if any(p in {"templates", "__pycache__", ".git"} for p in parts):
        return True
    return False


def _strip_lean_comments(text: str) -> str:
    # Remove block comments /- ... -/ (non-nested approximation sufficient for flag) and line comments -- ...
    text = re.sub(r"/-.*?-/", " ", text, flags=re.DOTALL)
    text = re.sub(r"--[^\n]*", " ", text)
    return text


def _extract_gate_metrics(gate_obj: dict[str, Any]) -> dict[str, Any]:
    species = gate_obj.get("species")
    raw_out = gate_obj.get("raw_output")
    metrics: dict[str, Any] = {}
    if not isinstance(raw_out, dict):
        return metrics
    values = raw_out.get("values")
    if not isinstance(values, dict):
        return metrics
    if species == "species2":
        for key in ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
            if key in values and _finite_number(values[key]):
                metrics[key] = float(values[key])
        if "C7" in metrics:
            metrics["C7_margin_below_vartheta"] = VARTHETA_C7 - metrics["C7"]
        if "Cbar7" in metrics:
            metrics["Cbar7_margin_above_vartheta_comp"] = metrics["Cbar7"] - VARTHETA_C7_COMP
    elif species == "species1":
        metrics["metric_name"] = raw_out.get("metric_name")
        metrics["direction"] = raw_out.get("direction")
        dims: dict[str, float] = {}
        excess: dict[str, float] = {}
        for d in (4, 5, 6, 7):
            for key in (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}"):
                if key in values and _finite_number(values[key]):
                    val = float(values[key])
                    dims[f"d{d}"] = val
                    excess[f"d{d}"] = val - float(Fraction(3, 7) ** d)
                    break
        if dims:
            metrics["dims"] = dims
        if excess:
            metrics["excess_over_3_7_pow_d"] = excess
    return metrics


DEFAULT_EXPECTED_GATE_VERSION = "2026-12-20-v7"


def _detect_expected_gate_version(campaign_root: Path) -> str:
    gate_py = campaign_root / "checks" / "verify_candidate.py"
    if gate_py.is_file():
        try:
            text = gate_py.read_text(encoding="utf-8")
            m = re.search(r'^GATE_VERSION\s*=\s*"([^"]+)"', text, flags=re.MULTILINE)
            if m:
                return m.group(1)
        except Exception:  # noqa: BLE001
            pass
    return DEFAULT_EXPECTED_GATE_VERSION


def _resolve_ref(sub_dir: Path, ref: Any, allowed_outer_root: Path | None = None) -> tuple[Path | None, str | None]:
    if not isinstance(ref, str) or not ref.strip():
        return None, "invalid-ref"
    p_ref = Path(ref)
    if p_ref.is_absolute():
        return None, "absolute-path-forbidden"
    resolved = (sub_dir / p_ref).resolve()
    if resolved.is_relative_to(sub_dir.resolve()):
        return resolved, None
    if allowed_outer_root is not None and resolved.is_relative_to(allowed_outer_root.resolve()) and resolved.is_file():
        return resolved, "internal-parent-ref"
    return None, "path-traversal"


def _check_artifacts(sub_dir: Path, data: dict[str, Any], allowed_outer_root: Path | None = None) -> dict[str, Any]:
    referenced_missing: list[str] = []
    path_traversal_refs: list[str] = []
    internal_parent_refs: list[str] = []
    invalid_json_outputs: list[str] = []
    ref_scripts: list[Path] = []
    ref_outputs: list[Path] = []
    ref_files: list[Path] = []

    for field, bucket_list in (("scripts", ref_scripts), ("outputs", ref_outputs), ("files", ref_files)):
        refs = data.get(field)
        if not isinstance(refs, list):
            referenced_missing.append(f"{field}:not-a-list")
            continue
        for ref in refs:
            resolved, err = _resolve_ref(sub_dir, ref, allowed_outer_root=allowed_outer_root)
            if err == "internal-parent-ref":
                assert resolved is not None
                internal_parent_refs.append(f"{field}:{ref}")
                bucket_list.append(resolved)
                if field == "outputs" and resolved.suffix.lower() == ".json":
                    _, jerr = _load_json(resolved)
                    if jerr:
                        invalid_json_outputs.append(f"{ref}: {jerr}")
                continue
            if err:
                if err in {"path-traversal", "absolute-path-forbidden"}:
                    path_traversal_refs.append(f"{field}:{ref}")
                else:
                    referenced_missing.append(f"{field}:{ref!r}")
                continue
            assert resolved is not None
            if not resolved.is_file():
                referenced_missing.append(f"{field}:{ref}")
            else:
                bucket_list.append(resolved)
                if field == "outputs" and resolved.suffix.lower() == ".json":
                    _, jerr = _load_json(resolved)
                    if jerr:
                        invalid_json_outputs.append(f"{ref}: {jerr}")

    # Direct directory contents (non-recursive immediate files + shallow check for lean/log refs)
    local_files = sorted(p for p in sub_dir.iterdir() if p.is_file())
    readme_path = sub_dir / "README.md"
    has_readme = readme_path.is_file() and readme_path.stat().st_size > 0

    all_py = sorted(
        {p for p in local_files if p.suffix.lower() == ".py"}
        | {p for p in ref_scripts if p.suffix.lower() == ".py"}
    )
    has_script_py = (sub_dir / "script.py").is_file() or bool(all_py)
    exact_script_py = (sub_dir / "script.py").is_file()

    # Output files: any referenced output that exists and is non-empty, or output.json
    nonempty_outputs = sorted(
        {p for p in ref_outputs if p.is_file() and p.stat().st_size > 0}
        | ({sub_dir / "output.json"} if (sub_dir / "output.json").is_file() and (sub_dir / "output.json").stat().st_size > 0 else set())
    )
    has_output = bool(nonempty_outputs)

    # Lean files & compile/axiom logs
    all_lean = sorted(
        {p for p in local_files if p.suffix.lower() == ".lean"}
        | {p for p in ref_scripts + ref_files if p.suffix.lower() == ".lean"}
    )
    has_lean = bool(all_lean)
    all_logs = sorted(
        {
            p
            for p in local_files + ref_outputs + ref_files
            if p.is_file() and p.stat().st_size > 0 and (LOG_NAME_RE.search(p.name) or p.suffix.lower() in {".log", ".txt", ".out"})
        }
    )
    has_lean_log = bool(all_logs)

    lean_sorry_files: list[str] = []
    for lf in all_lean:
        try:
            stripped = _strip_lean_comments(lf.read_text(encoding="utf-8"))
            if SORRY_RE.search(stripped):
                lean_sorry_files.append(lf.name)
        except Exception:  # noqa: BLE001
            pass

    python_ok = has_script_py and has_output
    lean_ok = has_lean and has_lean_log
    if python_ok and lean_ok:
        mode = "both"
    elif python_ok:
        mode = "python"
    elif lean_ok:
        mode = "lean"
    else:
        mode = "incomplete"

    missing_requirements: list[str] = []
    if not has_readme:
        missing_requirements.append("README.md (missing or empty)")
    if not (python_ok or lean_ok):
        if has_lean and not has_lean_log:
            missing_requirements.append("lean compile/axiom log (missing or empty)")
        elif has_script_py and not has_output:
            missing_requirements.append("output artifact (output.json or non-empty referenced output)")
        else:
            missing_requirements.append("(script.py/.py + output) OR (*.lean + compile/axiom log)")

    candidate_extras: dict[str, Any] = {}
    if data.get("is_candidate") is True:
        direct_manifest = (sub_dir / "manifest.json").is_file()
        nested_manifests = sorted(
            p
            for p in sub_dir.rglob("manifest.json")
            if p.parent != sub_dir and not any(part in {"templates", "__pycache__", ".git"} for part in p.parts)
        )
        candidate_extras = {
            "manifest.json": direct_manifest,
            "nested_manifest_count": len(nested_manifests),
            "output.json": (sub_dir / "output.json").is_file(),
            "gate_result.json": (sub_dir / "gate_result.json").is_file(),
            "gate_result_sync.json": (sub_dir / "gate_result_sync.json").is_file(),
        }
        if not direct_manifest and not nested_manifests:
            missing_requirements.append("candidate:manifest.json")

    return {
        "mode": mode,
        "has_readme": has_readme,
        "has_exact_script_py": exact_script_py,
        "has_any_py": has_script_py,
        "has_output": has_output,
        "has_lean": has_lean,
        "has_lean_log": has_lean_log,
        "py_files": [p.name for p in all_py],
        "lean_files": [p.name for p in all_lean],
        "log_files": [p.name for p in all_logs],
        "lean_sorry_files": sorted(lean_sorry_files),
        "referenced_missing": sorted(set(referenced_missing)),
        "internal_parent_refs": sorted(set(internal_parent_refs)),
        "path_traversal_refs": sorted(set(path_traversal_refs)),
        "invalid_json_outputs": sorted(invalid_json_outputs),
        "candidate_extras": candidate_extras,
        "missing_requirements": missing_requirements,
        "complete": (
            not missing_requirements
            and not referenced_missing
            and not path_traversal_refs
            and not invalid_json_outputs
        ),
    }


def _check_buckets(
    data: dict[str, Any],
    valid_bucket_ids: frozenset[int],
) -> dict[str, Any]:
    cbc = data.get("closed_bucket_check")
    errors: list[str] = []
    closest_buckets: list[int] = []
    why_not_closed = ""
    if not isinstance(cbc, dict):
        errors.append("closed_bucket_check must be a JSON object")
    else:
        raw_cb = cbc.get("closest_buckets")
        if not isinstance(raw_cb, list) or not raw_cb:
            errors.append("closed_bucket_check.closest_buckets must be a non-empty list of ints in 1..28")
        else:
            for item in raw_cb:
                if isinstance(item, int) and not isinstance(item, bool) and item in valid_bucket_ids:
                    closest_buckets.append(item)
                else:
                    errors.append(f"invalid bucket id: {item!r}")
            closest_buckets = sorted(set(closest_buckets))
        raw_why = cbc.get("why_not_closed")
        if not isinstance(raw_why, str) or not raw_why.strip():
            errors.append("closed_bucket_check.why_not_closed must be a non-empty string")
        else:
            why_not_closed = raw_why.strip()

    claim = data.get("claim") if isinstance(data.get("claim"), str) else ""
    combined_text = f"{claim}\n{why_not_closed}"

    matched_families: list[str] = []
    for family_name, pattern in AUTO_REJECT_FAMILY_PATTERNS:
        if pattern.search(combined_text):
            matched_families.append(family_name)

    explicit_kill_buckets: list[int] = []
    for pat in EXPLICIT_KILL_PATTERNS:
        for match in pat.finditer(combined_text):
            try:
                bid = int(match.group(1))
                if bid in valid_bucket_ids:
                    explicit_kill_buckets.append(bid)
            except ValueError:
                pass
    explicit_kill_buckets = sorted(set(explicit_kill_buckets))

    status = str(data.get("status", ""))
    is_killed_or_refuted = status in KILLED_OR_REFUTED_STATUS
    is_candidate = data.get("is_candidate") is True

    if matched_families and is_killed_or_refuted:
        disposition = "confirmed_kill_closed_family"
    elif matched_families and (is_candidate or not is_killed_or_refuted):
        # Flag for p6_lead review; only escalate as high priority if claiming candidate or proof
        disposition = "flag_active_closed_family" if is_candidate else "warn_mentions_closed_family"
    elif explicit_kill_buckets and is_killed_or_refuted:
        disposition = "confirmed_duplicate_kill"
    else:
        disposition = "clear"

    return {
        "valid": not errors,
        "errors": errors,
        "closest_buckets": closest_buckets,
        "why_not_closed": why_not_closed,
        "matched_auto_reject_families": sorted(matched_families),
        "explicit_kill_buckets": explicit_kill_buckets,
        "disposition": disposition,
    }


def _parse_gate_file(path: Path, display_root: Path) -> dict[str, Any]:
    obj, err = _load_json(path)
    rec: dict[str, Any] = {
        "path": _rel_str(path, display_root),
        "readable": err is None and isinstance(obj, dict),
        "error": err if err else (None if isinstance(obj, dict) else "top-level JSON value is not an object"),
    }
    if not rec["readable"]:
        return rec
    assert isinstance(obj, dict)
    run_meta = obj.get("run") if isinstance(obj.get("run"), dict) else {}
    failed_checks = obj.get("failed_checks")
    if not isinstance(failed_checks, list):
        failed_checks = []
    rec.update(
        {
            "candidate_id": obj.get("candidate_id"),
            "gate_version": obj.get("gate_version"),
            "species": obj.get("species"),
            "passed": obj.get("passed") is True,
            "failed_checks": [str(c) for c in failed_checks],
            "failed_check_count": len(failed_checks),
            "runtime_seconds": run_meta.get("runtime_seconds"),
            "evaluated_at_utc": obj.get("evaluated_at_utc"),
            "manifest_field": obj.get("manifest"),
            "gate_error": obj.get("error"),
            "metrics": _extract_gate_metrics(obj),
        }
    )
    return rec


def scan_round1(
    round_dir: Path,
    buckets_info: dict[str, Any],
    *,
    include_timestamp: bool = True,
    redact_claims: bool = False,
    expected_gate_version: str = DEFAULT_EXPECTED_GATE_VERSION,
) -> dict[str, Any]:
    round_dir = round_dir.resolve()
    # Display paths relative to tournament campaign dir (runs/round1 -> parents[1]) when possible
    display_root = round_dir.parents[1] if len(round_dir.parents) >= 2 else round_dir
    allowed_outer_root = display_root
    valid_bucket_ids: frozenset[int] = buckets_info["valid_ids"]
    bucket_names: dict[int, str] = buckets_info["by_id"]

    submissions: list[dict[str, Any]] = []
    hard_errors: list[dict[str, Any]] = []
    warnings: list[dict[str, Any]] = []

    pod_submission_counts: Counter[str] = Counter()
    pod_unique_agents: dict[str, set[str]] = defaultdict(set)
    pod_candidate_counts: Counter[str] = Counter()
    pod_complete_counts: Counter[str] = Counter()
    pod_status_counts: dict[str, Counter[str]] = defaultdict(Counter)
    pod1_subteams: Counter[str] = Counter()
    status_counts: Counter[str] = Counter()
    artifact_mode_counts: Counter[str] = Counter()
    agent_locations: dict[str, list[str]] = defaultdict(list)
    claim_hash_locations: dict[str, list[dict[str, Any]]] = defaultdict(list)
    candidate_claims_for_sim: list[dict[str, Any]] = []

    # First index all manifests, gate_result.json, and gate_result_sync.json
    manifest_map: dict[Path, dict[str, Any]] = {}
    self_gate_map: dict[Path, dict[str, Any]] = {}
    sync_gate_map: dict[Path, dict[str, Any]] = {}
    sync_gate_by_cid: dict[str, list[dict[str, Any]]] = defaultdict(list)
    self_gate_by_cid: dict[str, list[dict[str, Any]]] = defaultdict(list)
    manifest_by_cid: dict[str, list[dict[str, Any]]] = defaultdict(list)

    for mpath in sorted(round_dir.rglob("manifest.json")):
        if _should_skip_path(mpath, round_dir):
            continue
        pod = _pod_from_path(mpath, round_dir)
        if pod not in EXPECTED_PODS:
            continue
        mobj, merr = _load_json(mpath)
        mrec: dict[str, Any] = {
            "path": _rel_str(mpath, display_root),
            "dir": _rel_str(mpath.parent, display_root),
            "pod": pod,
            "readable": merr is None and isinstance(mobj, dict),
            "error": merr if merr else (None if isinstance(mobj, dict) else "not an object"),
        }
        if mrec["readable"]:
            assert isinstance(mobj, dict)
            mrec["candidate_id"] = mobj.get("candidate_id")
            mrec["species"] = mobj.get("species")
            mrec["script"] = mobj.get("script")
            novelty = mobj.get("novelty") if isinstance(mobj.get("novelty"), dict) else {}
            mrec["closest_buckets"] = novelty.get("closest_buckets")
            if isinstance(mrec["candidate_id"], str) and mrec["candidate_id"].strip():
                manifest_by_cid[mrec["candidate_id"]].append(mrec)
        else:
            hard_errors.append({"kind": "unreadable_manifest", "path": mrec["path"], "detail": mrec["error"]})
        manifest_map[mpath.parent.resolve()] = mrec

    for gpath in sorted(round_dir.rglob("gate_result.json")):
        if _should_skip_path(gpath, round_dir):
            continue
        pod = _pod_from_path(gpath, round_dir)
        if pod not in EXPECTED_PODS:
            continue
        grec = _parse_gate_file(gpath, display_root)
        grec["pod"] = pod
        grec["dir"] = _rel_str(gpath.parent, display_root)
        self_gate_map[gpath.parent.resolve()] = grec
        if not grec["readable"]:
            hard_errors.append({"kind": "unreadable_gate_result", "path": grec["path"], "detail": grec["error"]})
        elif isinstance(grec.get("candidate_id"), str) and grec["candidate_id"].strip():
            self_gate_by_cid[grec["candidate_id"]].append(grec)

    for spath in sorted(round_dir.rglob("gate_result_sync.json")):
        if _should_skip_path(spath, round_dir):
            continue
        pod = _pod_from_path(spath, round_dir)
        if pod not in EXPECTED_PODS:
            continue
        srec = _parse_gate_file(spath, display_root)
        srec["pod"] = pod
        srec["dir"] = _rel_str(spath.parent, display_root)
        sync_gate_map[spath.parent.resolve()] = srec
        if not srec["readable"]:
            hard_errors.append({"kind": "unreadable_gate_result_sync", "path": srec["path"], "detail": srec["error"]})
        elif isinstance(srec.get("candidate_id"), str) and srec["candidate_id"].strip():
            sync_gate_by_cid[srec["candidate_id"]].append(srec)

    # Scan every submission.json
    bucket_matrix: dict[int, dict[str, Any]] = {
        bid: {
            "id": bid,
            "name": bucket_names[bid],
            "submission_count": 0,
            "candidate_count": 0,
            "killed_or_refuted_count": 0,
            "sync_gate_pass_count": 0,
            "agents": [],
        }
        for bid in sorted(valid_bucket_ids)
    }

    auto_reject_alerts: list[dict[str, Any]] = []
    submission_by_dir: dict[Path, dict[str, Any]] = {}

    for sub_path in sorted(round_dir.rglob("submission.json")):
        if _should_skip_path(sub_path, round_dir):
            continue
        pod = _pod_from_path(sub_path, round_dir)
        if pod not in EXPECTED_PODS:
            continue
        subteam = _subteam_from_path(sub_path, round_dir)
        rel_path = _rel_str(sub_path, display_root)
        sub_dir = sub_path.parent.resolve()
        pod_submission_counts[pod] += 1
        if subteam:
            pod1_subteams[subteam] += 1

        data, err = _load_json(sub_path)
        if err or not isinstance(data, dict):
            detail = err or "top-level JSON value is not an object"
            hard_errors.append({"kind": "unreadable_submission", "path": rel_path, "detail": detail})
            rec = {
                "path": rel_path,
                "pod": pod,
                "subteam": subteam,
                "readable": False,
                "error": detail,
            }
            submissions.append(rec)
            submission_by_dir[sub_dir] = rec
            continue

        agent = data.get("agent")
        status = data.get("status")
        is_candidate = data.get("is_candidate") is True
        gate_passed_declared = data.get("gate_passed")
        pod_declared = data.get("pod")

        if isinstance(agent, str) and agent.strip():
            pod_unique_agents[pod].add(agent.strip())
            agent_locations[agent.strip()].append(rel_path)
        if is_candidate:
            pod_candidate_counts[pod] += 1

        status_str = str(status)
        status_counts[status_str] += 1
        pod_status_counts[pod][status_str] += 1

        missing_core = sorted(CORE_REQUIRED_SUBMISSION_FIELDS - set(data.keys()))
        missing_extra = sorted(TEMPLATE_EXTRA_FIELDS - set(data.keys()))
        status_valid = status in ALLOWED_STATUS
        pod_matches_path = (pod_declared == pod)

        artifacts = _check_artifacts(sub_dir, data, allowed_outer_root=allowed_outer_root)
        artifact_mode_counts[artifacts["mode"]] += 1
        if artifacts["complete"]:
            pod_complete_counts[pod] += 1

        bucket_check = _check_buckets(data, valid_bucket_ids)

        # Link to sibling manifest / gate files (or by candidate_id fallback if unique)
        mrec = manifest_map.get(sub_dir)
        gself = self_gate_map.get(sub_dir)
        gsync = sync_gate_map.get(sub_dir)
        if gsync is None and mrec and isinstance(mrec.get("candidate_id"), str):
            matches = sync_gate_by_cid.get(mrec["candidate_id"], [])
            if len(matches) == 1:
                gsync = matches[0]

        gate_sync_passed: bool | None = gsync.get("passed") if (gsync and gsync.get("readable")) else None
        gate_self_passed: bool | None = gself.get("passed") if (gself and gself.get("readable")) else None

        # Populate Bucket 1-28 matrix
        for bid in bucket_check["closest_buckets"]:
            entry = bucket_matrix[bid]
            entry["submission_count"] += 1
            if is_candidate:
                entry["candidate_count"] += 1
            if status in KILLED_OR_REFUTED_STATUS:
                entry["killed_or_refuted_count"] += 1
            if gate_sync_passed is True:
                entry["sync_gate_pass_count"] += 1
            if isinstance(agent, str) and agent.strip():
                entry["agents"].append(agent.strip())

        if bucket_check["disposition"] in {"flag_active_closed_family", "warn_mentions_closed_family"}:
            auto_reject_alerts.append(
                {
                    "path": rel_path,
                    "pod": pod,
                    "agent": agent,
                    "status": status,
                    "is_candidate": is_candidate,
                    "disposition": bucket_check["disposition"],
                    "matched_families": bucket_check["matched_auto_reject_families"],
                    "closest_buckets": bucket_check["closest_buckets"],
                }
            )

        # Track claim hash and near-duplicates
        raw_claim = data.get("claim") if isinstance(data.get("claim"), str) else ""
        claim_sha = _sha256_bytes(_norm_text(raw_claim).encode("utf-8")) if raw_claim.strip() else None
        if claim_sha:
            claim_hash_locations[claim_sha].append(
                {"path": rel_path, "pod": pod, "agent": agent, "is_candidate": is_candidate}
            )
        if is_candidate and raw_claim.strip():
            candidate_claims_for_sim.append(
                {
                    "path": rel_path,
                    "pod": pod,
                    "agent": agent,
                    "candidate_id": mrec.get("candidate_id") if mrec else None,
                    "closest_buckets": bucket_check["closest_buckets"],
                    "tokens": _tokenize_claim(raw_claim),
                }
            )

        # Record hard errors and warnings
        if missing_core:
            hard_errors.append({"kind": "missing_required_fields", "path": rel_path, "fields": missing_core})
        if not status_valid:
            hard_errors.append({"kind": "invalid_status", "path": rel_path, "status": status})
        if not bucket_check["valid"]:
            hard_errors.append({"kind": "invalid_bucket_check", "path": rel_path, "errors": bucket_check["errors"]})
        if artifacts["path_traversal_refs"]:
            hard_errors.append({"kind": "path_traversal_ref", "path": rel_path, "refs": artifacts["path_traversal_refs"]})
        if artifacts["internal_parent_refs"]:
            warnings.append({"kind": "internal_parent_ref", "path": rel_path, "refs": artifacts["internal_parent_refs"]})
        if artifacts["candidate_extras"].get("nested_manifest_count", 0) > 0 and not artifacts["candidate_extras"].get("manifest.json", False):
            warnings.append({"kind": "manifest_in_subdirectory", "path": rel_path, "count": artifacts["candidate_extras"]["nested_manifest_count"]})
        if artifacts["referenced_missing"]:
            hard_errors.append({"kind": "missing_referenced_files", "path": rel_path, "refs": artifacts["referenced_missing"]})
        if artifacts["missing_requirements"]:
            hard_errors.append({"kind": "missing_required_artifacts", "path": rel_path, "missing": artifacts["missing_requirements"]})
        if artifacts["invalid_json_outputs"]:
            hard_errors.append({"kind": "invalid_json_output", "path": rel_path, "outputs": artifacts["invalid_json_outputs"]})
        if missing_extra:
            warnings.append({"kind": "missing_template_extra_fields", "path": rel_path, "fields": missing_extra})
        if not pod_matches_path:
            warnings.append({"kind": "pod_field_path_mismatch", "path": rel_path, "declared": pod_declared, "path_pod": pod})
        if artifacts["lean_sorry_files"]:
            warnings.append({"kind": "lean_sorry_detected", "path": rel_path, "files": artifacts["lean_sorry_files"]})
        if gate_passed_declared is True and gate_sync_passed is False:
            warnings.append({"kind": "declared_pass_but_sync_failed", "path": rel_path, "agent": agent})
        if gate_passed_declared is True and gate_self_passed is False:
            warnings.append({"kind": "declared_pass_but_self_failed", "path": rel_path, "agent": agent})
        if bucket_check["disposition"] == "flag_active_closed_family":
            warnings.append(
                {
                    "kind": "candidate_matches_auto_reject_family",
                    "path": rel_path,
                    "families": bucket_check["matched_auto_reject_families"],
                }
            )

        rec: dict[str, Any] = {
            "path": rel_path,
            "pod": pod,
            "subteam": subteam,
            "readable": True,
            "agent": agent,
            "pod_declared": pod_declared,
            "pod_matches_path": pod_matches_path,
            "status": status,
            "status_valid": status_valid,
            "is_candidate": is_candidate,
            "gate_passed_declared": gate_passed_declared,
            "gate_self_passed": gate_self_passed,
            "gate_sync_passed": gate_sync_passed,
            "candidate_id": mrec.get("candidate_id") if mrec else None,
            "missing_required_fields": missing_core,
            "missing_template_extra_fields": missing_extra,
            "artifacts": artifacts,
            "bucket_check": {
                "valid": bucket_check["valid"],
                "errors": bucket_check["errors"],
                "closest_buckets": bucket_check["closest_buckets"],
                "matched_auto_reject_families": bucket_check["matched_auto_reject_families"],
                "explicit_kill_buckets": bucket_check["explicit_kill_buckets"],
                "disposition": bucket_check["disposition"],
            },
            "claim_sha256": claim_sha,
        }
        if not redact_claims:
            rec["claim"] = raw_claim
            rec["bucket_check"]["why_not_closed"] = bucket_check["why_not_closed"]
        submissions.append(rec)
        submission_by_dir[sub_dir] = rec

    # Deduplicate agent names in bucket matrix deterministically
    for bid in sorted(bucket_matrix):
        bucket_matrix[bid]["agents"] = sorted(set(bucket_matrix[bid]["agents"]))

    # Build unified gate_result_sync audit table over all manifest/self/sync directories
    all_gate_dirs = sorted(set(manifest_map) | set(self_gate_map) | set(sync_gate_map))
    gate_records: list[dict[str, Any]] = []
    agreement_counts: Counter[str] = Counter()
    sync_status_counts: Counter[str] = Counter()
    sync_gate_versions: Counter[str] = Counter()
    self_gate_versions: Counter[str] = Counter()
    sync_passing_candidates: list[dict[str, Any]] = []
    sync_passing_bucket_clusters: dict[str, list[dict[str, Any]]] = defaultdict(list)

    for gdir in all_gate_dirs:
        mrec = manifest_map.get(gdir)
        gself = self_gate_map.get(gdir)
        gsync = sync_gate_map.get(gdir)
        if gsync is None and mrec and isinstance(mrec.get("candidate_id"), str):
            matches = sync_gate_by_cid.get(mrec["candidate_id"], [])
            if len(matches) == 1:
                gsync = matches[0]
        srec = submission_by_dir.get(gdir)

        cid = (
            (mrec.get("candidate_id") if mrec else None)
            or (gsync.get("candidate_id") if gsync else None)
            or (gself.get("candidate_id") if gself else None)
        )
        pod = (
            (mrec.get("pod") if mrec else None)
            or (gsync.get("pod") if gsync else None)
            or (gself.get("pod") if gself else None)
        )
        rel_dir = _rel_str(gdir, display_root)

        self_state: str
        if gself is None:
            self_state = "missing"
        elif not gself["readable"]:
            self_state = "unreadable"
        else:
            self_state = "passed" if gself["passed"] else "failed"
            if gself.get("gate_version"):
                self_gate_versions[str(gself["gate_version"])] += 1

        sync_state: str
        if gsync is None:
            sync_state = "missing"
        elif not gsync["readable"]:
            sync_state = "unreadable"
        else:
            sync_state = "passed" if gsync["passed"] else "failed"
            if gsync.get("gate_version"):
                sync_gate_versions[str(gsync["gate_version"])] += 1
        sync_status_counts[sync_state] += 1

        if sync_state == "passed" and self_state == "passed":
            agreement = "agree_pass"
        elif sync_state == "failed" and self_state == "failed":
            agreement = "agree_fail"
        elif sync_state == "failed" and self_state == "passed":
            agreement = "mismatch_sync_failed_self_passed"
            warnings.append({"kind": "sync_vs_self_mismatch", "dir": rel_dir, "candidate_id": cid, "agreement": agreement})
        elif sync_state == "passed" and self_state == "failed":
            agreement = "mismatch_sync_passed_self_failed"
            warnings.append({"kind": "sync_vs_self_mismatch", "dir": rel_dir, "candidate_id": cid, "agreement": agreement})
        elif sync_state in {"passed", "failed"} and self_state == "missing":
            agreement = "sync_only"
        elif self_state in {"passed", "failed"} and sync_state == "missing":
            agreement = "self_only"
        else:
            agreement = "incomplete_or_unreadable"
        agreement_counts[agreement] += 1

        cid_mismatch = False
        if mrec and mrec.get("readable"):
            mcid = mrec.get("candidate_id")
            if gself and gself.get("readable") and gself.get("candidate_id") != mcid:
                cid_mismatch = True
                hard_errors.append({"kind": "gate_manifest_cid_mismatch", "path": gself["path"], "manifest_cid": mcid, "gate_cid": gself.get("candidate_id")})
            if gsync and gsync.get("readable") and gsync.get("candidate_id") != mcid:
                cid_mismatch = True
                hard_errors.append({"kind": "gate_sync_manifest_cid_mismatch", "path": gsync["path"], "manifest_cid": mcid, "gate_cid": gsync.get("candidate_id")})

        grecord = {
            "dir": rel_dir,
            "pod": pod,
            "candidate_id": cid,
            "species": (gsync.get("species") if gsync else None) or (mrec.get("species") if mrec else None) or (gself.get("species") if gself else None),
            "manifest_present": mrec is not None,
            "self_gate_state": self_state,
            "self_gate_version": gself.get("gate_version") if gself else None,
            "sync_gate_state": sync_state,
            "sync_gate_version": gsync.get("gate_version") if gsync else None,
            "sync_gate_path": gsync.get("path") if gsync else None,
            "sync_failed_checks": gsync.get("failed_checks", []) if gsync else [],
            "sync_runtime_seconds": gsync.get("runtime_seconds") if gsync else None,
            "sync_vs_self_agreement": agreement,
            "candidate_id_mismatch": cid_mismatch,
            "metrics": gsync.get("metrics", {}) if (gsync and gsync.get("readable")) else (gself.get("metrics", {}) if (gself and gself.get("readable")) else {}),
        }
        gate_records.append(grecord)

        if sync_state == "passed":
            buckets = (
                srec["bucket_check"]["closest_buckets"]
                if (srec and srec.get("readable"))
                else (sorted(mrec.get("closest_buckets")) if (mrec and isinstance(mrec.get("closest_buckets"), list) and all(isinstance(x, int) for x in mrec["closest_buckets"])) else [])
            )
            entry = {
                "candidate_id": cid,
                "pod": pod,
                "dir": rel_dir,
                "species": grecord["species"],
                "sync_gate_version": grecord["sync_gate_version"],
                "submission_status": srec.get("status") if (srec and srec.get("readable")) else None,
                "closest_buckets": buckets,
                "metrics": grecord["metrics"],
            }
            sync_passing_candidates.append(entry)
            bkey = ",".join(str(b) for b in buckets) if buckets else "unassigned"
            sync_passing_bucket_clusters[bkey].append(
                {"candidate_id": cid, "pod": pod, "dir": rel_dir, "species": grecord["species"]}
            )

    # Duplicate checks
    dup_candidate_ids = sorted(
        [
            {"candidate_id": cid, "count": len(items), "paths": sorted(i["path"] for i in items)}
            for cid, items in manifest_by_cid.items()
            if len(items) > 1
        ],
        key=lambda x: (-x["count"], x["candidate_id"]),
    )
    for d in dup_candidate_ids:
        hard_errors.append({"kind": "duplicate_candidate_id", "candidate_id": d["candidate_id"], "count": d["count"]})

    dup_agent_ids = sorted(
        [
            {"agent": ag, "count": len(paths), "paths": sorted(paths)}
            for ag, paths in agent_locations.items()
            if len(paths) > 1
        ],
        key=lambda x: (-x["count"], x["agent"]),
    )
    for d in dup_agent_ids:
        warnings.append({"kind": "duplicate_agent_id", "agent": d["agent"], "count": d["count"]})

    dup_exact_claims = sorted(
        [
            {"claim_sha256": ch, "count": len(items), "entries": sorted(items, key=lambda e: e["path"])}
            for ch, items in claim_hash_locations.items()
            if len(items) > 1
        ],
        key=lambda x: (-x["count"], x["claim_sha256"]),
    )

    near_dup_pairs: list[dict[str, Any]] = []
    candidate_claims_for_sim.sort(key=lambda e: e["path"])
    for i in range(len(candidate_claims_for_sim)):
        a = candidate_claims_for_sim[i]
        if len(a["tokens"]) < 4:
            continue
        for j in range(i + 1, len(candidate_claims_for_sim)):
            b = candidate_claims_for_sim[j]
            if len(b["tokens"]) < 4:
                continue
            sim = _jaccard(a["tokens"], b["tokens"])
            if sim >= 0.70:
                near_dup_pairs.append(
                    {
                        "jaccard": round(sim, 4),
                        "a_path": a["path"],
                        "b_path": b["path"],
                        "a_candidate_id": a["candidate_id"],
                        "b_candidate_id": b["candidate_id"],
                        "shared_buckets": sorted(set(a["closest_buckets"]) & set(b["closest_buckets"])),
                    }
                )
    near_dup_pairs.sort(key=lambda x: (-x["jaccard"], x["a_path"], x["b_path"]))

    # Lean inventory
    lean_files = [
        _rel_str(p, display_root)
        for p in sorted(round_dir.rglob("*.lean"))
        if not _should_skip_path(p, round_dir)
    ]
    lean_logs = [
        _rel_str(p, display_root)
        for p in sorted(round_dir.rglob("*"))
        if p.is_file() and not _should_skip_path(p, round_dir) and LOG_NAME_RE.search(p.name)
    ]

    # Pod breakdown
    pod_breakdown: dict[str, Any] = {}
    for pod, expected in sorted(EXPECTED_PODS.items()):
        count = pod_submission_counts.get(pod, 0)
        if count != expected:
            warnings.append({"kind": "unexpected_pod_submission_count", "pod": pod, "count": count, "expected": expected})
        pod_breakdown[pod] = {
            "expected": expected,
            "submissions": count,
            "unique_agents": len(pod_unique_agents.get(pod, set())),
            "candidates": pod_candidate_counts.get(pod, 0),
            "artifacts_complete": pod_complete_counts.get(pod, 0),
            "status_counts": dict(sorted(pod_status_counts.get(pod, Counter()).items())),
        }

    # Sort lists for total determinism
    auto_reject_alerts.sort(key=lambda x: (x["disposition"], x["path"]))
    sync_passing_candidates.sort(key=lambda x: (str(x.get("species")), str(x.get("pod")), str(x.get("candidate_id")), x["dir"]))
    hard_errors.sort(key=lambda x: _canonical_json(x))
    warnings.sort(key=lambda x: _canonical_json(x))
    gate_records.sort(key=lambda x: x["dir"])
    submissions.sort(key=lambda x: x["path"])

    sync_bucket_clusters_out = {
        k: sorted(v, key=lambda e: (str(e["pod"]), str(e["candidate_id"]), e["dir"]))
        for k, v in sorted(sync_passing_bucket_clusters.items())
        if len(v) > 1
    }

    stale_self_gate_count = sum(
        count for ver, count in self_gate_versions.items() if ver != expected_gate_version
    )
    stale_sync_gate_count = sum(
        count for ver, count in sync_gate_versions.items() if ver != expected_gate_version
    )

    payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "inputs": {
            "round_dir": str(round_dir),
            "exclusion_buckets_path": buckets_info["path"],
            "exclusion_buckets_sha256": buckets_info["sha256"],
            "bucket_count": len(valid_bucket_ids),
            "expected_gate_version": expected_gate_version,
            "auto_rejected_families": buckets_info["auto_rejected_families"],
        },
        "summary": {
            "total_submissions": len(submissions),
            "expected_total_submissions": sum(EXPECTED_PODS.values()),
            "total_unique_agents": sum(len(v) for v in pod_unique_agents.values()),
            "total_candidates_declared": sum(pod_candidate_counts.values()),
            "artifacts_complete_count": sum(pod_complete_counts.values()),
            "artifacts_incomplete_count": len(submissions) - sum(pod_complete_counts.values()),
            "artifact_mode_counts": dict(sorted(artifact_mode_counts.items())),
            "status_counts": dict(sorted(status_counts.items())),
            "manifest_count": len(manifest_map),
            "unique_manifest_candidate_ids": len(manifest_by_cid),
            "gate_result_self_count": len(self_gate_map),
            "gate_result_sync_count": len(sync_gate_map),
            "stale_self_gate_count": stale_self_gate_count,
            "stale_sync_gate_count": stale_sync_gate_count,
            "gate_result_sync_states": dict(sorted(sync_status_counts.items())),
            "gate_sync_vs_self_agreement": dict(sorted(agreement_counts.items())),
            "sync_passing_candidate_count": len(sync_passing_candidates),
            "auto_reject_family_alert_count": len(auto_reject_alerts),
            "duplicate_candidate_id_count": len(dup_candidate_ids),
            "duplicate_agent_id_count": len(dup_agent_ids),
            "duplicate_exact_claim_count": len(dup_exact_claims),
            "near_duplicate_candidate_pair_count": len(near_dup_pairs),
            "lean_file_count": len(lean_files),
            "lean_log_count": len(lean_logs),
            "hard_error_count": len(hard_errors),
            "warning_count": len(warnings),
        },
        "pod_breakdown": pod_breakdown,
        "pod1_subteam_submissions": dict(sorted(pod1_subteams.items())),
        "bucket_matrix": [bucket_matrix[bid] for bid in sorted(bucket_matrix)],
        "auto_reject_family_alerts": auto_reject_alerts,
        "duplicate_checks": {
            "duplicate_candidate_ids": dup_candidate_ids,
            "duplicate_agent_ids": dup_agent_ids,
            "duplicate_exact_claims": dup_exact_claims,
            "near_duplicate_candidate_claims": near_dup_pairs,
            "gate_sync_passing_bucket_clusters": sync_bucket_clusters_out,
        },
        "gate_sync_audit": {
            "self_gate_versions": dict(sorted(self_gate_versions.items())),
            "sync_gate_versions": dict(sorted(sync_gate_versions.items())),
            "agreement_counts": dict(sorted(agreement_counts.items())),
            "records": gate_records,
        },
        "sync_passing_candidates": sync_passing_candidates,
        "lean_inventory": {
            "lean_file_count": len(lean_files),
            "lean_files": lean_files,
            "lean_log_count": len(lean_logs),
            "lean_logs": lean_logs,
        },
        "hard_errors": hard_errors,
        "warnings": warnings,
        "submissions": submissions,
    }

    digest = _sha256_bytes(_canonical_json(payload).encode("utf-8"))
    result: dict[str, Any] = {
        "deterministic_digest": {
            "content_sha256": digest,
            "scope": "canonical JSON excluding generated_at_utc",
        }
    }
    if include_timestamp:
        result["generated_at_utc"] = datetime.now(timezone.utc).isoformat()
    result.update(payload)
    return result


def _run_selftest(buckets_path: Path) -> int:
    buckets_info = _load_buckets(buckets_path)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / "campaign"
        rdir = root / "runs" / "round1"

        # 1. Valid Python candidate with agreeing passing gate_result_sync.json
        c1 = rdir / "pod2_vrana" / "a1"
        c1.mkdir(parents=True)
        (c1 / "script.py").write_text("print('{}')\n", encoding="utf-8")
        (c1 / "output.json").write_text('{"ok": true}\n', encoding="utf-8")
        (c1 / "README.md").write_text("# a1\n", encoding="utf-8")
        (c1 / "manifest.json").write_text(
            json.dumps({"candidate_id": "CID-1", "species": "species2", "script": "script.py", "novelty": {"closest_buckets": [10]}}),
            encoding="utf-8",
        )
        gate_ok = {
            "gate_version": "2026-12-20-v7",
            "candidate_id": "CID-1",
            "species": "species2",
            "passed": True,
            "failed_checks": [],
            "run": {"runtime_seconds": 0.12},
            "raw_output": {"species": "species2", "values": {"C5": 2.24, "C7": 3.29, "Cbar7": 2.13}},
        }
        (c1 / "gate_result.json").write_text(json.dumps(gate_ok), encoding="utf-8")
        (c1 / "gate_result_sync.json").write_text(json.dumps(gate_ok), encoding="utf-8")
        (c1 / "submission.json").write_text(
            json.dumps(
                {
                    "agent": "a1",
                    "pod": "pod2_vrana",
                    "subteam": "vrana",
                    "claim": "Constructs an asymmetric dual corner breaking Bessel symmetry on odd cycles.",
                    "status": "numerical",
                    "is_candidate": True,
                    "gate_passed": True,
                    "scripts": ["script.py"],
                    "outputs": ["output.json"],
                    "files": ["README.md"],
                    "falsifier": "Check C7_sq <= C7^2.",
                    "closed_bucket_check": {"closest_buckets": [10], "why_not_closed": "Breaks self-dual cone symmetry."},
                }
            ),
            encoding="utf-8",
        )

        # 2. Valid Lean submission with compile log & no sorry
        c2 = rdir / "pod5_lean" / "a2"
        c2.mkdir(parents=True)
        (c2 / "Theorem.lean").write_text("theorem t : True := trivial\n", encoding="utf-8")
        (c2 / "compile_log.txt").write_text("0 errors, axioms: []\n", encoding="utf-8")
        (c2 / "README.md").write_text("# a2\n", encoding="utf-8")
        (c2 / "submission.json").write_text(
            json.dumps(
                {
                    "agent": "a2",
                    "pod": "pod5_lean",
                    "subteam": "lean",
                    "claim": "Proves auxiliary lemma in pure Lean 4 core without sorry.",
                    "status": "proved (Lean)",
                    "is_candidate": False,
                    "gate_passed": False,
                    "scripts": ["Theorem.lean"],
                    "outputs": ["compile_log.txt"],
                    "files": ["README.md"],
                    "falsifier": "lean Theorem.lean fails.",
                    "closed_bucket_check": {"closest_buckets": [13], "why_not_closed": "Formalizes exact arithmetic ring identity."},
                }
            ),
            encoding="utf-8",
        )

        # 3. Killed auto-rejected family (should be confirmed_kill, NOT active alert)
        c3 = rdir / "pod1_transplant" / "subteams" / "sub_a" / "a3"
        c3.mkdir(parents=True)
        (c3 / "script.py").write_text("print('{}')\n", encoding="utf-8")
        (c3 / "output.json").write_text('{"killed": true}\n', encoding="utf-8")
        (c3 / "README.md").write_text("# a3\n", encoding="utf-8")
        (c3 / "submission.json").write_text(
            json.dumps(
                {
                    "agent": "a3",
                    "pod": "pod1_transplant",
                    "subteam": "sub_a",
                    "claim": "Tested fixed-level Terwilliger SDP at level 3 and killed as duplicate of Bucket 27.",
                    "status": "killed",
                    "is_candidate": False,
                    "gate_passed": False,
                    "scripts": ["script.py"],
                    "outputs": ["output.json"],
                    "files": ["README.md"],
                    "falsifier": "Check asymptotic ratio -> 1.",
                    "closed_bucket_check": {"closest_buckets": [27], "why_not_closed": "killed as duplicate of Bucket 27"},
                }
            ),
            encoding="utf-8",
        )

        # 4. Sync vs self mismatch + active auto-reject family + invalid bucket 99 + duplicate CID-1 + missing README
        c4 = rdir / "pod2_vrana" / "a4"
        c4.mkdir(parents=True)
        (c4 / "script.py").write_text("print('{}')\n", encoding="utf-8")
        (c4 / "output.json").write_text('{"x": 1}\n', encoding="utf-8")
        (c4 / "manifest.json").write_text(
            json.dumps({"candidate_id": "CID-1", "species": "species2", "script": "script.py", "novelty": {"closest_buckets": [25]}}),
            encoding="utf-8",
        )
        (c4 / "gate_result.json").write_text(json.dumps({**gate_ok, "passed": True}), encoding="utf-8")
        (c4 / "gate_result_sync.json").write_text(
            json.dumps({**gate_ok, "passed": False, "failed_checks": ["gate3.C7_below_vartheta"]}),
            encoding="utf-8",
        )
        (c4 / "submission.json").write_text(
            json.dumps(
                {
                    "agent": "a4",
                    "pod": "pod2_vrana",
                    "subteam": "vrana",
                    "claim": "Uses degree-2 RLT LP to bound C7 below vartheta.",
                    "status": "conjecture",
                    "is_candidate": True,
                    "gate_passed": True,
                    "scripts": ["script.py"],
                    "outputs": ["output.json"],
                    "files": ["README.md"],
                    "falsifier": "Check d=4 saturation.",
                    "closed_bucket_check": {"closest_buckets": [25, 99], "why_not_closed": "Attempts degree-2 RLT LP variant."},
                }
            ),
            encoding="utf-8",
        )

        res1 = scan_round1(rdir, buckets_info, include_timestamp=False)
        res2 = scan_round1(rdir, buckets_info, include_timestamp=False)
        assert res1 == res2, "scan_round1 must be strictly deterministic"
        assert res1["deterministic_digest"]["content_sha256"] == res2["deterministic_digest"]["content_sha256"]
        s = res1["summary"]
        assert s["total_submissions"] == 4, s
        assert s["artifacts_complete_count"] == 3, s
        assert s["sync_passing_candidate_count"] == 1, s
        assert s["gate_sync_vs_self_agreement"]["agree_pass"] == 1, s
        assert s["gate_sync_vs_self_agreement"]["mismatch_sync_failed_self_passed"] == 1, s
        assert s["duplicate_candidate_id_count"] == 1, s
        assert s["auto_reject_family_alert_count"] == 1, s
        assert s["lean_file_count"] == 1, s
        assert s["lean_log_count"] == 1, s
        assert res1["pod1_subteam_submissions"] == {"sub_a": 1}

    print(json.dumps({"selftest": "passed", "checks": 11}, indent=2, sort_keys=True))
    return 0


def main(argv: list[str] | None = None) -> int:
    here = Path(__file__).resolve()
    campaign_root = here.parents[4]
    default_round = campaign_root / "runs" / "round1"
    default_buckets = campaign_root / "checks" / "exclusion_buckets.json"

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--round-dir", type=Path, default=default_round)
    parser.add_argument("--buckets", type=Path, default=default_buckets)
    parser.add_argument("--json-out", type=Path, help="Write JSON output to this file")
    parser.add_argument("--quiet", action="store_true", help="Suppress full JSON stdout when --json-out is set")
    parser.add_argument("--no-timestamp", action="store_true", help="Omit generated_at_utc for byte-identical outputs")
    parser.add_argument("--redact-claims", action="store_true", help="Omit raw claim/why_not_closed prose from submissions list")
    parser.add_argument("--strict", action="store_true", help="Exit 1 if any hard_error is detected")
    parser.add_argument("--selftest", action="store_true", help="Run built-in synthetic fixture tests")
    args = parser.parse_args(argv)

    if args.selftest:
        return _run_selftest(args.buckets.resolve())

    buckets_info = _load_buckets(args.buckets.resolve())
    expected_gv = _detect_expected_gate_version(campaign_root)
    result = scan_round1(
        args.round_dir.resolve(),
        buckets_info,
        include_timestamp=not args.no_timestamp,
        redact_claims=args.redact_claims,
        expected_gate_version=expected_gv,
    )
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text, encoding="utf-8")
        if args.quiet:
            print(
                json.dumps(
                    {
                        "wrote": str(args.json_out),
                        "content_sha256": result["deterministic_digest"]["content_sha256"],
                        "total_submissions": result["summary"]["total_submissions"],
                        "gate_result_sync_count": result["summary"]["gate_result_sync_count"],
                        "sync_passing_candidate_count": result["summary"]["sync_passing_candidate_count"],
                        "hard_error_count": result["summary"]["hard_error_count"],
                        "warning_count": result["summary"]["warning_count"],
                    },
                    indent=2,
                    sort_keys=True,
                )
            )
        else:
            sys.stdout.write(text)
    else:
        sys.stdout.write(text)

    if args.strict and result["summary"]["hard_error_count"] > 0:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
