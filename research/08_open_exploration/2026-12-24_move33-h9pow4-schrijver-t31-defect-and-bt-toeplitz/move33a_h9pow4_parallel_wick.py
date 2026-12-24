#!/usr/bin/env python3
"""Move 33A parallel finisher: runs remaining H_9^4 / H_8^4 SCS_DIRECT solves in parallel (1 core each)."""
from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

from move33a_h9pow4_schrijver_wick import build_and_solve_h_bk, build_h_bk_model

VT_H9 = 3.31353864
F1_H9 = (1, 4)


def _run_job(job: tuple[str, str, str]) -> tuple[str, dict]:
    key, graph_name, md = job
    d26 = json.loads(Path(__file__).with_name("move26_graphs.json").read_text())
    A = np.array(d26[graph_name], dtype=np.int8)
    f1 = F1_H9 if graph_name == "H_9" else None
    meta = build_h_bk_model(A, 4, f1_pair=f1)
    r = build_and_solve_h_bk(meta, md, "SCS_DIRECT", eps=1e-5, max_iters=20000)
    return key, r


def main() -> None:
    t0 = time.perf_counter()
    out_path = Path(__file__).with_name("move33a_h9pow4_schrijver_wick_out.json")
    results = json.loads(out_path.read_text())
    wanted = [
        ("H9_k4|single_f1|SCS_DIRECT", "H_9", "single_f1"),
        ("H9_k4|odd_f1|SCS_DIRECT", "H_9", "odd_f1"),
        ("H9_k4|schrijver|SCS_DIRECT", "H_9", "schrijver"),
        ("H8_k4|schrijver|SCS_DIRECT", "H_8", "schrijver"),
    ]
    todo = [j for j in wanted if j[0] not in results["runs"]]
    print(f"Remaining parallel jobs ({len(todo)}): {[j[0] for j in todo]}", flush=True)
    if todo:
        with ProcessPoolExecutor(max_workers=len(todo)) as pool:
            for key, r in pool.map(_run_job, todo):
                print(
                    f"  DONE {key}: val={r['val']} dub={r.get('dual_ub')} rt={r['root']} "
                    f"(gap={r.get('gap'):.2e}, pe={r.get('min_peig'):.1e}, de={r.get('min_deig'):.1e}, "
                    f"st={r['status']}, it={r.get('iters')}, b={r['build_s']}s, s={r['solve_s']}s)",
                    flush=True,
                )
                results["runs"][key] = r
                out_path.write_text(json.dumps(results, indent=2))

    gap_curve = []
    for k in [1, 2, 3, 4]:
        rec = results["runs"].get(f"H9_k{k}|schrijver|CL") or results["runs"].get(f"H9_k{k}|schrijver|SCS_DIRECT")
        if rec and rec["root"] is not None:
            gap = VT_H9 - rec["root"]
            gap_curve.append({"k": k, "root": rec["root"], "gap": gap, "k_times_gap": k * gap})
    results["gap_curve"] = gap_curve
    results["total_s"] = round(time.perf_counter() - t0, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nGap curve: {gap_curve}\nSaved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
