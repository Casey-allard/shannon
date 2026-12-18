#!/usr/bin/env python3
"""
run_plane_audit_w5.py — Standalone Wave 5 Plane Auditor for @adversarial-referee.

Runs static AST determinism & hygiene check (zero /tmp, zero wall-clock stopping),
checks ZERO volatile timing/RSS keys inside every deterministic result JSON
(FIXED-ITER-W5 / MS-W4-8), snapshots pre-existing *.json outputs in wave5/planeK/,
re-executes every worker *.py script standalone under exact Wave 5 compute hygiene:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error <script.py>
verifies exit 0, zero warnings, zero __pycache__, and 100% STRICT ZERO-DIFF bitwise
reproducibility across ALL keys via referee_audit_kit_w5.compare_json_exact_strict.
Writes audit_w5_planeK.json ONLY inside wave5/referee/.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import json
from pathlib import Path
from typing import Any, Dict, List

REFEREE_W5_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/referee")
if str(REFEREE_W5_DIR) not in sys.path:
    sys.path.insert(0, str(REFEREE_W5_DIR))

import referee_audit_kit_w5 as rak5  # noqa: E402


def audit_plane_w5(plane_name: str, timeout_s: float = 1200.0) -> Dict[str, Any]:
    plane_dir = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5") / plane_name
    assert plane_dir.is_dir(), f"Plane dir missing: {plane_dir}"

    pre_jsons: Dict[str, Any] = {}
    for jf in sorted(plane_dir.glob("*.json")):
        pre_jsons[jf.name] = json.loads(jf.read_text(encoding="utf-8"))

    scripts = sorted(plane_dir.glob("*.py"))
    assert len(scripts) > 0, f"No .py scripts found in {plane_dir}"

    static_hygiene: List[Dict[str, Any]] = []
    script_results: List[Dict[str, Any]] = []
    for sp in scripts:
        hyg = rak5.audit_script_determinism_and_hygiene(sp)
        static_hygiene.append(hyg)
        print(
            f"[AUDIT W5 {plane_name}] Running {sp.name} "
            f"(static_hyg={hyg['hygiene_hard_pass']}, adv={len(hyg['advisory_flags'])}) ...",
            flush=True,
        )
        res = rak5.audit_worker_script(sp, timeout_s=timeout_s)
        print(
            f"  -> rc={res['returncode']} passed={res['passed']} "
            f"pycache={res['pycache_exists']} elapsed={res['elapsed_s']:.2f}s",
            flush=True,
        )
        if not res["passed"]:
            print("  STDERR:", res["stderr_tail"][-800:], flush=True)
        script_results.append(res)

    json_repro: Dict[str, Any] = {}
    json_timing_hygiene: Dict[str, Any] = {}
    for jf in sorted(plane_dir.glob("*.json")):
        post_data = json.loads(jf.read_text(encoding="utf-8"))
        zt = rak5.audit_json_zero_timing_keys(post_data, flag_volatile_mem_keys=True)
        json_timing_hygiene[jf.name] = zt
        if jf.name not in pre_jsons:
            json_repro[jf.name] = {"reproducible": False, "note": "new json not present pre-audit"}
            continue
        max_d, mism = rak5.compare_json_exact_strict(pre_jsons[jf.name], post_data)
        json_repro[jf.name] = {
            "reproducible": len(mism) == 0,
            "max_abs_diff": float(max_d),
            "n_mismatches": len(mism),
            "mismatches_sample": mism[:15],
        }

    pycache_any = any(plane_dir.rglob("__pycache__")) or any(plane_dir.rglob("*.pyc"))
    report = {
        "wave": "wave5",
        "plane": plane_name,
        "all_static_hygiene_passed": all(h["hygiene_hard_pass"] for h in static_hygiene),
        "all_scripts_passed": all(r["passed"] for r in script_results),
        "all_jsons_zero_timing_keys": all(v["zero_volatile_keys_passed"] for v in json_timing_hygiene.values()),
        "all_jsons_reproducible_strict": all(v["reproducible"] for v in json_repro.values()),
        "pycache_present": pycache_any,
        "static_hygiene": static_hygiene,
        "scripts": script_results,
        "json_timing_hygiene": json_timing_hygiene,
        "json_reproducibility_strict": json_repro,
    }
    out_path = REFEREE_W5_DIR / f"audit_w5_{plane_name}.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"[AUDIT W5 {plane_name}] Saved {out_path}", flush=True)
    return report


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: run_plane_audit_w5.py plane1 [plane2 ...] [--timeout 1200]")
        sys.exit(2)
    args = sys.argv[1:]
    timeout = 1200.0
    planes: List[str] = []
    i = 0
    while i < len(args):
        if args[i] == "--timeout" and i + 1 < len(args):
            timeout = float(args[i + 1])
            i += 2
        else:
            planes.append(args[i])
            i += 1
    all_ok = True
    for pl in planes:
        rep = audit_plane_w5(pl, timeout_s=timeout)
        all_ok = (
            all_ok
            and rep["all_static_hygiene_passed"]
            and rep["all_scripts_passed"]
            and rep["all_jsons_zero_timing_keys"]
            and rep["all_jsons_reproducible_strict"]
            and (not rep["pycache_present"])
        )
    sys.exit(0 if all_ok else 1)
