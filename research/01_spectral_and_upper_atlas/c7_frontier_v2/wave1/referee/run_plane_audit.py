#!/usr/bin/env python3
"""
run_plane_audit.py — Standalone Reproducibility & Compute-Hygiene Auditor
for @adversarial-referee (/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/).

Usage:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
    /home/callard/shannon/.venv/bin/python -B -u -W error run_plane_audit.py <plane_name> [script1.py ...]
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

REFEREE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee")
WAVE1_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1")
if str(REFEREE_DIR) not in sys.path:
    sys.path.insert(0, str(REFEREE_DIR))

import referee_audit_kit as rak  # noqa: E402


def _diff_json(a: Any, b: Any, path: str = "$", tol: float = 1e-6) -> Tuple[float, List[str]]:
    """Compare two JSON trees ignoring elapsed/runtime timing keys; return (max_abs_diff, mismatches)."""
    mismatches: List[str] = []
    max_diff = 0.0
    if isinstance(a, dict) and isinstance(b, dict):
        ka, kb = set(a.keys()), set(b.keys())
        if ka != kb:
            mismatches.append(f"{path}: key mismatch {sorted(ka - kb)} vs {sorted(kb - ka)}")
        for k in sorted(ka & kb):
            kl = k.lower()
            if any(tok in kl for tok in ("elapsed", "runtime", "time_s", "vm_hwm", "vm_peak", "peak_rss", "peak_vm")):
                continue
            md, mm = _diff_json(a[k], b[k], f"{path}.{k}", tol=tol)
            if md > max_diff:
                max_diff = md
            mismatches.extend(mm)
        return max_diff, mismatches
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            mismatches.append(f"{path}: list len {len(a)} != {len(b)}")
            return max_diff, mismatches
        for i, (xa, xb) in enumerate(zip(a, b)):
            md, mm = _diff_json(xa, xb, f"{path}[{i}]", tol=tol)
            if md > max_diff:
                max_diff = md
            mismatches.extend(mm)
            if len(mismatches) >= 20:
                break
        return max_diff, mismatches
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        if math.isnan(a) and math.isnan(b):
            return 0.0, []
        diff = abs(float(a) - float(b))
        scale = max(1.0, abs(float(a)), abs(float(b)))
        if diff > tol * scale:
            mismatches.append(f"{path}: {a} != {b} (diff={diff:.3e})")
        return diff, mismatches
    if a != b:
        mismatches.append(f"{path}: {a!r} != {b!r}")
    return max_diff, mismatches


def main() -> None:
    assert len(sys.argv) >= 2, "Usage: run_plane_audit.py <plane1|plane2|plane3|plane4> [scripts...]"
    plane = sys.argv[1]
    pdir = WAVE1_DIR / plane
    assert pdir.is_dir(), f"Plane dir not found: {pdir}"

    if len(sys.argv) > 2:
        scripts = [pdir / s for s in sys.argv[2:]]
    else:
        scripts = sorted(pdir.glob("*.py"))
    assert scripts, f"No scripts found in {pdir}"

    # Snapshot all existing JSON files before re-running
    pre_jsons: Dict[str, Any] = {}
    for jp in sorted(pdir.glob("*.json")):
        pre_jsons[jp.name] = json.loads(jp.read_text())

    print(f"=== Standalone Red-Team Audit of {plane} ({len(scripts)} scripts, {len(pre_jsons)} pre-existing JSONs) ===")
    script_reports: List[Dict[str, Any]] = []
    for sp in scripts:
        print(f"  Running {sp.name} standalone under 1T / 2 GiB prlimit / -B -u -W error ...")
        rep = rak.audit_worker_script(sp, timeout_s=420.0)
        script_reports.append(rep)
        print(f"    -> rc={rep['returncode']}, passed={rep['passed']}, pycache={rep['pycache_exists']}, "
              f"elapsed={rep['elapsed_s']:.2f}s")
        if not rep["passed"]:
            print(f"    STDERR: {rep['stderr_tail'][-500:]}")

    # Compare post-run JSONs against pre-run snapshots
    json_diffs: Dict[str, Any] = {}
    for jp in sorted(pdir.glob("*.json")):
        post_data = json.loads(jp.read_text())
        if jp.name in pre_jsons:
            max_d, mm = _diff_json(pre_jsons[jp.name], post_data, tol=1e-5)
            json_diffs[jp.name] = {
                "reproducible": len(mm) == 0,
                "max_abs_diff": max_d,
                "n_mismatches": len(mm),
                "mismatches_sample": mm[:10],
            }
            print(f"  JSON diff {jp.name}: reproducible={len(mm) == 0}, max_abs_diff={max_d:.3e}, mismatches={len(mm)}")
            if mm:
                for m in mm[:5]:
                    print(f"    MISMATCH: {m}")
        else:
            json_diffs[jp.name] = {"reproducible": None, "note": "newly created"}

    out_path = REFEREE_DIR / f"audit_{plane}.json"
    summary = {
        "plane": plane,
        "all_scripts_passed": all(r["passed"] for r in script_reports),
        "all_jsons_reproducible": all(v.get("reproducible") is not False for v in json_diffs.values()),
        "pycache_present": (pdir / "__pycache__").exists(),
        "scripts": script_reports,
        "json_reproducibility": json_diffs,
    }
    out_path.write_text(json.dumps(summary, indent=2))
    print(f"Saved {out_path} | all_scripts_passed={summary['all_scripts_passed']} | "
          f"all_jsons_reproducible={summary['all_jsons_reproducible']}")


if __name__ == "__main__":
    main()
