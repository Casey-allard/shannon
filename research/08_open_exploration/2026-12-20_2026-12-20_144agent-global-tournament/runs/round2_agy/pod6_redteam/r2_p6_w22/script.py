#!/opt/homebrew/opt/python@3.15/bin/python3
"""Standalone Gate v8 sweep runner strictly scoped to runs/round2_agy/.

Scans ONLY runs/round2_agy/ for manifest.json files (never runs/round1/ or
runs/round2/), validates symlink containment, executes Gate v8
(checks/verify_candidate.py) fresh under /opt/homebrew/opt/python@3.15/bin/python3
with CUDA_VISIBLE_DEVICES="" and PYTHONDONTWRITEBYTECODE=1, and writes a
structured JSON summary without modifying any scanned candidate directory.

By default, other pods' gate_result.json / output.json / submission.json files
are NOT read (preserving Round-2 pod isolation). Pass --compare-existing only
during final sync reconciliation.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

SCHEMA_VERSION = "r2_p6_w22-gate-v8-sweep/1"
AGENT_ID = "r2_p6_w22"
POD_ID = "pod6_redteam"
EXPECTED_GATE_VERSION = "2026-12-20-v8"
PINNED_PYTHON = Path("/opt/homebrew/opt/python@3.15/bin/python3")

AGENT_DIR = Path(__file__).resolve().parent
TOURNAMENT_ROOT = Path(__file__).resolve().parents[4]
ALLOWED_SCAN_ROOT = (TOURNAMENT_ROOT / "runs" / "round2_agy").resolve()
FORBIDDEN_ROOTS = (
    (TOURNAMENT_ROOT / "runs" / "round1").resolve(),
    (TOURNAMENT_ROOT / "runs" / "round2").resolve(),
)
GATE_SCRIPT = (TOURNAMENT_ROOT / "checks" / "verify_candidate.py").resolve()
SKIP_DIR_NAMES = {"__pycache__", ".git", ".venv", "node_modules"}


class ScopeViolationError(ValueError):
    """Raised when a requested scan path escapes runs/round2_agy/."""


def _validate_python_env() -> dict:
    if not PINNED_PYTHON.is_file() or not os.access(PINNED_PYTHON, os.X_OK):
        raise RuntimeError(f"Pinned Python 3.15 not executable: {PINNED_PYTHON}")
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [
            str(PINNED_PYTHON),
            "-B",
            "-W",
            "error",
            "-c",
            "import json, sys; print(json.dumps({'executable': sys.executable, 'version': sys.version.split()[0], 'major_minor': f'{sys.version_info.major}.{sys.version_info.minor}'}))",
        ],
        env=env,
        capture_output=True,
        text=True,
        timeout=15.0,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"Python 3.15 probe failed (rc={proc.returncode}): {proc.stderr.strip()}")
    info = json.loads(proc.stdout)
    if info.get("major_minor") != "3.15":
        raise RuntimeError(f"Expected Python 3.15, got {info}")
    return info


def validate_scan_root(scan_root: Path, *, allowed_root: Path = ALLOWED_SCAN_ROOT) -> Path:
    """Resolve scan_root and strictly forbid anything outside allowed_root."""
    resolved = scan_root.resolve()
    allowed_resolved = allowed_root.resolve()
    for forbidden in FORBIDDEN_ROOTS:
        if resolved == forbidden or resolved.is_relative_to(forbidden):
            raise ScopeViolationError(
                f"Forbidden scan root {resolved}: never scan {forbidden}"
            )
    if not resolved.is_relative_to(allowed_resolved):
        raise ScopeViolationError(
            f"Scan root {resolved} is outside allowed root {allowed_resolved}"
        )
    return resolved


def discover_manifests(scan_root: Path, *, allowed_root: Path = ALLOWED_SCAN_ROOT) -> tuple[list[Path], list[dict]]:
    """Walk scan_root without following symlinks and collect contained manifest.json files."""
    resolved_root = validate_scan_root(scan_root, allowed_root=allowed_root)
    allowed_resolved = allowed_root.resolve()
    manifests: list[Path] = []
    skipped_outside: list[dict] = []

    if not resolved_root.exists():
        return manifests, skipped_outside

    for dirpath, dirnames, filenames in os.walk(resolved_root, followlinks=False):
        current = Path(dirpath)
        # Deterministic ordering and skip cache/hidden dirs and symlinked dirs.
        kept_dirs: list[str] = []
        for dname in sorted(dirnames):
            if dname in SKIP_DIR_NAMES or dname.startswith("."):
                continue
            cand_dir = current / dname
            if cand_dir.is_symlink():
                target = cand_dir.resolve()
                if not target.is_relative_to(allowed_resolved):
                    skipped_outside.append(
                        {
                            "path": str(cand_dir.relative_to(allowed_resolved)),
                            "resolved_target": str(target),
                            "reason": "symlink directory resolves outside runs/round2_agy/",
                        }
                    )
                continue
            kept_dirs.append(dname)
        dirnames[:] = kept_dirs

        if "manifest.json" not in filenames:
            continue
        mpath = current / "manifest.json"
        mresolved = mpath.resolve()
        if not mresolved.is_relative_to(allowed_resolved):
            skipped_outside.append(
                {
                    "path": str(mpath.relative_to(allowed_resolved)),
                    "resolved_target": str(mresolved),
                    "reason": "manifest.json symlink resolves outside runs/round2_agy/",
                }
            )
            continue
        if any(mresolved == fb or mresolved.is_relative_to(fb) for fb in FORBIDDEN_ROOTS):
            skipped_outside.append(
                {
                    "path": str(mpath.relative_to(allowed_resolved)),
                    "resolved_target": str(mresolved),
                    "reason": "manifest.json resolves inside forbidden runs/round1/ or runs/round2/",
                }
            )
            continue
        manifests.append(mresolved)

    manifests.sort(key=lambda p: str(p))
    return manifests, skipped_outside


def _pod_from_rel(rel_path: Path) -> str:
    return rel_path.parts[0] if rel_path.parts else "unknown"


def _extract_solver_receipt_status(checks: list[dict]) -> dict | None:
    receipt_checks = [c for c in checks if str(c.get("id", "")).startswith("solver.")]
    if not receipt_checks:
        return None
    return {
        "all_passed": all(bool(c.get("passed")) for c in receipt_checks),
        "failed": [c["id"] for c in receipt_checks if not c.get("passed")],
        "total": len(receipt_checks),
    }


def _run_gate_v8(manifest_path: Path, timeout: float) -> tuple[dict | None, int, float, str | None]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    started = time.monotonic()
    cmd = [
        str(PINNED_PYTHON),
        "-B",
        str(GATE_SCRIPT),
        "--manifest",
        str(manifest_path),
        "--timeout",
        str(timeout),
    ]
    try:
        proc = subprocess.run(
            cmd,
            cwd=str(TOURNAMENT_ROOT),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout + 20.0,
            check=False,
        )
    except subprocess.TimeoutExpired:
        elapsed = round(time.monotonic() - started, 6)
        return None, -1, elapsed, f"gate subprocess timed out after {timeout + 20.0:.1f}s"

    elapsed = round(time.monotonic() - started, 6)
    try:
        parsed = json.loads(proc.stdout)
    except json.JSONDecodeError as exc:
        err = f"gate stdout JSON decode failed (rc={proc.returncode}): {exc}"
        if proc.stderr.strip():
            err += f" | stderr={proc.stderr.strip()[:400]}"
        return None, proc.returncode, elapsed, err

    if not isinstance(parsed, dict):
        return None, proc.returncode, elapsed, f"gate stdout JSON is not an object (rc={proc.returncode})"
    return parsed, proc.returncode, elapsed, None


def _read_existing_gate_result(manifest_path: Path) -> dict | None:
    gate_path = manifest_path.parent / "gate_result.json"
    if not gate_path.is_file() or gate_path.is_symlink():
        return None
    try:
        data = json.loads(gate_path.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            return {"readable": False, "error": "top-level JSON is not an object"}
        return {
            "readable": True,
            "gate_version": data.get("gate_version"),
            "passed": data.get("passed"),
            "candidate_id": data.get("candidate_id"),
            "failed_checks": data.get("failed_checks", []),
        }
    except Exception as exc:  # noqa: BLE001
        return {"readable": False, "error": f"{type(exc).__name__}: {exc}"}


def run_sweep(
    scan_root: Path,
    *,
    allowed_root: Path = ALLOWED_SCAN_ROOT,
    timeout: float = 60.0,
    dry_run: bool = False,
    compare_existing: bool = False,
    full_results: bool = False,
) -> dict:
    py_info = _validate_python_env()
    if not GATE_SCRIPT.is_file():
        raise RuntimeError(f"Gate v8 script not found: {GATE_SCRIPT}")

    resolved_root = validate_scan_root(scan_root, allowed_root=allowed_root)
    allowed_resolved = allowed_root.resolve()
    manifests, skipped_outside = discover_manifests(resolved_root, allowed_root=allowed_resolved)

    t0 = time.monotonic()
    results: list[dict] = []
    gate_versions_seen: set[str] = set()
    by_pod: dict[str, dict[str, int]] = defaultdict(lambda: {"total": 0, "passed": 0, "failed": 0, "errors": 0})
    by_species: dict[str, dict[str, int]] = defaultdict(lambda: {"total": 0, "passed": 0, "failed": 0, "errors": 0})
    failed_check_hist: Counter[str] = Counter()
    candidate_ids: Counter[str] = Counter()
    ast_hardcoded_count = 0
    solver_receipt_failed_count = 0
    n_passed = 0
    n_failed = 0
    n_errors = 0
    comparison_disagreements = 0

    for mpath in manifests:
        rel = mpath.relative_to(allowed_resolved)
        pod = _pod_from_rel(rel)
        entry: dict = {
            "manifest_rel": str(rel),
            "pod": pod,
            "candidate_id": None,
            "species": None,
            "claim": None,
            "gate_version": None,
            "gate_exit_code": None,
            "passed": None,
            "runtime_seconds": None,
            "evaluator_runtime_seconds": None,
            "failed_checks": [],
            "checks_total": 0,
            "checks_passed": 0,
            "ast_audit": None,
            "solver_receipt_status": None,
            "error": None,
        }

        if dry_run:
            results.append(entry)
            by_pod[pod]["total"] += 1
            continue

        parsed, rc, elapsed, err = _run_gate_v8(mpath, timeout=timeout)
        entry["gate_exit_code"] = rc
        entry["runtime_seconds"] = elapsed

        if err is not None or parsed is None:
            entry["passed"] = False
            entry["error"] = err or "unknown gate error"
            n_errors += 1
            by_pod[pod]["total"] += 1
            by_pod[pod]["errors"] += 1
            by_species["unknown"]["total"] += 1
            by_species["unknown"]["errors"] += 1
            results.append(entry)
            continue

        gv = parsed.get("gate_version")
        if isinstance(gv, str):
            gate_versions_seen.add(gv)
        entry["gate_version"] = gv
        cid = parsed.get("candidate_id")
        if isinstance(cid, str) and cid:
            candidate_ids[cid] += 1
        entry["candidate_id"] = cid
        species = parsed.get("species") or "unknown"
        entry["species"] = species
        entry["claim"] = parsed.get("claim")
        entry["error"] = parsed.get("error")

        checks = parsed.get("checks", [])
        if not isinstance(checks, list):
            checks = []
        entry["checks_total"] = len(checks)
        entry["checks_passed"] = sum(1 for c in checks if isinstance(c, dict) and c.get("passed") is True)
        failed_checks = parsed.get("failed_checks", [])
        if not isinstance(failed_checks, list):
            failed_checks = []
        entry["failed_checks"] = failed_checks
        for fc in failed_checks:
            failed_check_hist[str(fc)] += 1

        run_meta = parsed.get("run")
        if isinstance(run_meta, dict):
            entry["evaluator_runtime_seconds"] = run_meta.get("runtime_seconds")

        ast_audit = parsed.get("ast_audit")
        if isinstance(ast_audit, dict):
            entry["ast_audit"] = {
                "parsed": ast_audit.get("parsed"),
                "imports_cvxpy": ast_audit.get("imports_cvxpy"),
                "is_hardcoded": ast_audit.get("is_hardcoded"),
                "hardcoded_dict_keys": ast_audit.get("hardcoded_dict_keys"),
                "has_compute_construct": ast_audit.get("has_compute_construct"),
                "reason": ast_audit.get("reason"),
            }
            if ast_audit.get("is_hardcoded") is True:
                ast_hardcoded_count += 1

        sr_status = _extract_solver_receipt_status(checks)
        entry["solver_receipt_status"] = sr_status
        if sr_status is not None and not sr_status["all_passed"]:
            solver_receipt_failed_count += 1

        if gv != EXPECTED_GATE_VERSION:
            entry["passed"] = False
            entry["error"] = f"gate version mismatch: expected {EXPECTED_GATE_VERSION}, got {gv}"
            n_errors += 1
            by_pod[pod]["total"] += 1
            by_pod[pod]["errors"] += 1
            by_species[str(species)]["total"] += 1
            by_species[str(species)]["errors"] += 1
        elif parsed.get("error") and not checks:
            entry["passed"] = False
            n_errors += 1
            by_pod[pod]["total"] += 1
            by_pod[pod]["errors"] += 1
            by_species[str(species)]["total"] += 1
            by_species[str(species)]["errors"] += 1
        elif parsed.get("passed") is True and rc == 0:
            entry["passed"] = True
            n_passed += 1
            by_pod[pod]["total"] += 1
            by_pod[pod]["passed"] += 1
            by_species[str(species)]["total"] += 1
            by_species[str(species)]["passed"] += 1
        else:
            entry["passed"] = False
            n_failed += 1
            by_pod[pod]["total"] += 1
            by_pod[pod]["failed"] += 1
            by_species[str(species)]["total"] += 1
            by_species[str(species)]["failed"] += 1

        if compare_existing:
            existing = _read_existing_gate_result(mpath)
            agrees = None
            if existing is not None and existing.get("readable") is True:
                agrees = (
                    existing.get("passed") is entry["passed"]
                    and existing.get("gate_version") == entry["gate_version"]
                )
                if agrees is False:
                    comparison_disagreements += 1
            entry["existing_gate_result"] = existing
            entry["agrees_with_existing"] = agrees

        if full_results:
            entry["checks"] = checks

        results.append(entry)

    total_wall = round(time.monotonic() - t0, 6)
    duplicates = {cid: cnt for cid, cnt in sorted(candidate_ids.items()) if cnt > 1}
    summary = {
        "passed": n_passed,
        "failed": n_failed,
        "errors": n_errors,
        "unique_candidate_ids": len(candidate_ids),
        "duplicate_candidate_ids": duplicates,
        "by_pod": {k: dict(v) for k, v in sorted(by_pod.items())},
        "by_species": {k: dict(v) for k, v in sorted(by_species.items())},
        "failed_check_histogram": dict(failed_check_hist.most_common()),
        "ast_hardcoded_count": ast_hardcoded_count,
        "solver_receipt_failed_count": solver_receipt_failed_count,
        "total_wall_seconds": total_wall,
    }
    if compare_existing:
        summary["comparison_disagreements"] = comparison_disagreements

    return {
        "schema_version": SCHEMA_VERSION,
        "agent": AGENT_ID,
        "pod": POD_ID,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "gate_version_expected": EXPECTED_GATE_VERSION,
        "gate_versions_observed": sorted(gate_versions_seen),
        "gate_script": str(GATE_SCRIPT),
        "python_executable": py_info["executable"],
        "python_version": py_info["version"],
        "scan_root": str(resolved_root),
        "allowed_scan_root": str(allowed_resolved),
        "excluded_roots_enforced": ["runs/round1", "runs/round2"],
        "timeout_seconds": timeout,
        "dry_run": dry_run,
        "compare_existing": compare_existing,
        "total_manifests": len(manifests),
        "skipped_symlinks_outside_root": skipped_outside,
        "summary": summary,
        "results": results,
    }


def _write_synthetic_fixture(base: Path) -> None:
    """Create minimal synthetic passing, failing, hardcoded, and malformed manifests."""
    # 1. Passing Species 2 (Lovasz-style toy table computed via formula loop)
    d_pass = base / "pod_syn_a" / "syn_pass"
    d_pass.mkdir(parents=True)
    (d_pass / "evaluate.py").write_text(
        """import json, math

def compute():
    s5 = math.sqrt(5.0)
    s18 = math.sqrt(18.0)
    s39 = math.sqrt(39.0)
    # Valid toy Lovasz-like values beating theta(C7) strictly? Use a synthetic
    # mathematically inconsistent-with-reality functional ONLY to test Gate v8 mechanics:
    # C7 = 3.28, Cbar7 = 7/3.28 = 2.134146..., C5 = sqrt(5), C9 = sqrt(18), Pet = 4.0
    # Wait: Gate v8 checks C7 <= C9 (3.28 <= 4.2426), C7 <= Pet (3.28 <= 4.0),
    # Cbar7 <= C5 (2.1341 <= 2.2361), C5 <= C7 (2.2361 <= 3.28),
    # Cbar9 <= Cbar7 (2.0 <= 2.1341), K_2 <= Cbar9 (1.0 <= 2.0), etc.
    c7 = 3.28
    cb7 = 7.0 / c7
    vals = {}
    specs = [
        ("K_2", 1.0), ("Kbar_2", 2.0), ("Kbar_3", 3.0), ("Kbar_4", 4.0),
        ("P3", 2.0), ("C4", 2.0), ("P6", 3.0),
        ("C9", s18), ("Cbar9", 9.0 / s18), ("C13", s39),
        ("Pet", 4.0), ("Petbar", 2.5),
        ("C5", s5), ("C7", c7), ("Cbar7", cb7),
        ("C5_sq", 5.0), ("C7_sq", c7 * c7), ("C9_sq", 18.0),
        ("C7_x_Cbar7", 7.0),
    ]
    for k, v in specs:
        vals[k] = float(v)
    return vals

print(json.dumps({"species": "species2", "values": compute()}))
""",
        encoding="utf-8",
    )
    (d_pass / "manifest.json").write_text(
        json.dumps(
            {
                "candidate_id": "SYN-PASS-SPECIES2",
                "species": "species2",
                "claim": "Synthetic fixture testing Gate v8 pass path.",
                "definitions": "Synthetic unit test fixture verifying Gate v8 Species 2 schema parsing and execution.",
                "script": "evaluate.py",
                "source": {"pod": "pod6_redteam", "agent": "r2_p6_w22"},
                "novelty": {
                    "closest_buckets": [3],
                    "why_not_any_closed_bucket": "Synthetic unit test fixture for r2_p6_w22 sweep runner (not a real candidate).",
                    "prior_art_queries": ["synthetic selftest", "gate v8 harness"],
                },
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    # 2. Hardcoded constant-dict Species 2 (must fail AST screen)
    d_hard = base / "pod_syn_b" / "syn_hardcoded"
    d_hard.mkdir(parents=True)
    (d_hard / "evaluate.py").write_text(
        """import json
vals = {
    "K_2": 1.0, "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.2427, "Cbar9": 2.1214,
    "C13": 6.245, "Pet": 4.0, "Petbar": 2.5, "C5": 2.2361, "C7": 3.28,
    "Cbar7": 2.1342, "C5_sq": 5.0, "C7_sq": 10.7584, "C9_sq": 18.0,
    "C7_x_Cbar7": 7.0,
}
print(json.dumps({"species": "species2", "values": vals}))
""",
        encoding="utf-8",
    )
    (d_hard / "manifest.json").write_text(
        json.dumps(
            {
                "candidate_id": "SYN-FAIL-HARDCODED",
                "species": "species2",
                "claim": "Synthetic fixture testing AST anti-hardcoding rejection.",
                "definitions": "Synthetic unit test fixture verifying AST anti-hardcoding screen triggers failure.",
                "script": "evaluate.py",
                "source": {"pod": "pod6_redteam", "agent": "r2_p6_w22"},
                "novelty": {
                    "closest_buckets": [3],
                    "why_not_any_closed_bucket": "Synthetic AST screen test fixture (not a real candidate).",
                    "prior_art_queries": ["synthetic ast test", "hardcoded table screen"],
                },
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    # 3. Malformed JSON manifest (must record error, not crash sweep)
    d_bad = base / "pod_syn_c" / "syn_malformed"
    d_bad.mkdir(parents=True)
    (d_bad / "manifest.json").write_text("{not valid json", encoding="utf-8")


def run_selftest() -> dict:
    """Exercise scope guards, symlink rejection, and real Gate v8 subprocess execution."""
    checks: list[dict] = []

    def record(name: str, ok: bool, detail: object) -> None:
        checks.append({"check": name, "passed": bool(ok), "detail": detail})

    # Scope guard rejects runs/round1/ and runs/round2/ and repo root
    for label, bad_path in (
        ("reject_round1", TOURNAMENT_ROOT / "runs" / "round1"),
        ("reject_round2", TOURNAMENT_ROOT / "runs" / "round2"),
        ("reject_round1_sub", TOURNAMENT_ROOT / "runs" / "round1" / "pod6_redteam"),
        ("reject_tournament_root", TOURNAMENT_ROOT),
    ):
        rejected = False
        msg = ""
        try:
            validate_scan_root(bad_path)
        except ScopeViolationError as exc:
            rejected = True
            msg = str(exc)
        record(label, rejected, msg)

    # Synthetic fixture sweep under isolated temp dir (with explicit allowed_root)
    with tempfile.TemporaryDirectory(prefix="r2_p6_w22_selftest_") as tmp:
        tmp_path = Path(tmp).resolve()
        fake_allowed = tmp_path / "round2_agy"
        fake_allowed.mkdir()
        _write_synthetic_fixture(fake_allowed)

        # Symlink escape pointing to forbidden runs/round1/
        escape_link = fake_allowed / "pod_syn_escape"
        escape_target = TOURNAMENT_ROOT / "runs" / "round1"
        if escape_target.exists():
            os.symlink(escape_target, escape_link)

        # Symlinked manifest.json pointing outside allowed root
        outside_dir = tmp_path / "outside"
        outside_dir.mkdir()
        outside_manifest = outside_dir / "manifest.json"
        outside_manifest.write_text("{}", encoding="utf-8")
        sym_dir = fake_allowed / "pod_syn_symmanifest"
        sym_dir.mkdir()
        os.symlink(outside_manifest, sym_dir / "manifest.json")

        report = run_sweep(fake_allowed, allowed_root=fake_allowed, timeout=30.0)
        by_cid = {r["candidate_id"]: r for r in report["results"] if r["candidate_id"]}

        record(
            "gate_version_is_v8",
            report["gate_versions_observed"] == [EXPECTED_GATE_VERSION],
            report["gate_versions_observed"],
        )
        record(
            "python_is_3_15",
            str(report["python_version"]).startswith("3.15."),
            report["python_version"],
        )
        record(
            "discovered_exactly_3_contained_manifests",
            report["total_manifests"] == 3,
            report["total_manifests"],
        )
        record(
            "skipped_outside_symlinks_caught",
            len(report["skipped_symlinks_outside_root"]) >= 1,
            report["skipped_symlinks_outside_root"],
        )
        pass_rec = by_cid.get("SYN-PASS-SPECIES2", {})
        record(
            "synthetic_pass_passed_gate_v8",
            pass_rec.get("passed") is True and pass_rec.get("gate_exit_code") == 0,
            {"passed": pass_rec.get("passed"), "failed_checks": pass_rec.get("failed_checks")},
        )
        hard_rec = by_cid.get("SYN-FAIL-HARDCODED", {})
        record(
            "synthetic_hardcoded_rejected_by_ast",
            hard_rec.get("passed") is False
            and "code_audit.not_hardcoded_table" in hard_rec.get("failed_checks", []),
            {"passed": hard_rec.get("passed"), "failed_checks": hard_rec.get("failed_checks")},
        )
        mal_recs = [r for r in report["results"] if r["manifest_rel"].endswith("syn_malformed/manifest.json")]
        record(
            "synthetic_malformed_recorded_as_error",
            len(mal_recs) == 1 and mal_recs[0]["passed"] is False and mal_recs[0]["error"] is not None,
            mal_recs[0] if mal_recs else None,
        )
        record(
            "summary_counts_consistent",
            report["summary"]["passed"] == 1
            and report["summary"]["failed"] == 1
            and report["summary"]["errors"] == 1,
            report["summary"],
        )

    all_passed = all(c["passed"] for c in checks)
    return {
        "selftest_passed": all_passed,
        "checks_passed": sum(1 for c in checks if c["passed"]),
        "checks_total": len(checks),
        "checks": checks,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scan-root",
        type=Path,
        default=ALLOWED_SCAN_ROOT,
        help="Directory inside runs/round2_agy/ to sweep (default: runs/round2_agy/)",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=AGENT_DIR / "output.json",
        help="Path to write structured JSON report (default: <agent_dir>/output.json)",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=60.0,
        help="Per-candidate Gate v8 evaluator timeout in seconds (default: 60)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Discover manifests inside runs/round2_agy/ without executing Gate v8",
    )
    parser.add_argument(
        "--compare-existing",
        action="store_true",
        help="Also compare against existing gate_result.json files (off by default for pod isolation)",
    )
    parser.add_argument(
        "--full-results",
        action="store_true",
        help="Include full checks[] array per manifest in JSON output",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Run self-tests (scope guards, symlink escape blocking, synthetic Gate v8 pass/fail/AST/error)",
    )
    parser.add_argument(
        "--no-write",
        action="store_true",
        help="Print JSON to stdout without writing --json-out",
    )
    args = parser.parse_args(argv)

    if args.selftest:
        st = run_selftest()
        print(json.dumps(st, indent=2, sort_keys=True))
        return 0 if st["selftest_passed"] else 1

    try:
        report = run_sweep(
            args.scan_root,
            timeout=args.timeout,
            dry_run=args.dry_run,
            compare_existing=args.compare_existing,
            full_results=args.full_results,
        )
    except (ScopeViolationError, RuntimeError) as exc:
        err_doc = {
            "schema_version": SCHEMA_VERSION,
            "agent": AGENT_ID,
            "error": f"{type(exc).__name__}: {exc}",
            "passed": False,
        }
        print(json.dumps(err_doc, indent=2, sort_keys=True), file=sys.stderr)
        return 2

    text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if not args.no_write:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text, encoding="utf-8")
    print(text, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
