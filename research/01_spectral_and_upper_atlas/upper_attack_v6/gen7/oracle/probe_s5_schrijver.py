#!/usr/bin/env python3
"""
Gen 7 Phase B — Probe G7-S2(c) (`@theorist-spectrum` #91):
Exact Lovasz theta(G_{S5}) vs Schrijver theta'(G_{S5}) on non-VT S5 (k=4, |U|=362) via SCS SDP!
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh


def main() -> None:
    t0 = time.perf_counter()
    wits = lh.load_witnesses(verify=False)
    S5 = wits["S5"]
    # Project onto first k=4 coordinates -> unique U of size 362
    U = np.unique(S5[:, :4], axis=0)
    nU = len(U)
    diff = np.minimum(np.abs(U[:, None, :] - U[None, :, :]), 7 - np.abs(U[:, None, :] - U[None, :, :]))
    A = (np.all(diff <= 1, axis=2) & (~np.eye(nU, dtype=bool))).astype(np.int8)
    ed = np.argwhere(np.triu(A, 1) == 1)
    th4 = lh.THETA_C7_EXACT ** 4

    print(f"=== Probe G7-S2(c): Exact Lovasz theta vs Schrijver theta' on Non-VT S5 (k=4, |U|={nU}, |E|={len(ed)}) ===")
    X = cp.Variable((nU, nU), symmetric=True)
    tc1 = time.perf_counter()
    p_lov = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[ed[:, 0], ed[:, 1]] == 0])
    p_lov.solve(solver=cp.SCS, eps=1e-4, max_iters=3500)
    th_lov = float(p_lov.value)
    dt1 = time.perf_counter() - tc1
    print(f"  Lovasz  theta(G_S5)  = {th_lov:.6f} (ratio={th_lov/th4:.6f}, status={p_lov.status}, {dt1:.2f}s)")

    tc2 = time.perf_counter()
    p_sch = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X >= 0, X[ed[:, 0], ed[:, 1]] == 0])
    p_sch.solve(solver=cp.SCS, eps=1e-4, max_iters=3500)
    th_sch = float(p_sch.value)
    dt2 = time.perf_counter() - tc2
    print(f"  Schrijver theta'(G_S5) = {th_sch:.6f} (ratio={th_sch/th4:.6f}, gap={th_lov - th_sch:.6f}, status={p_sch.status}, {dt2:.2f}s)")

    out = {
        "U_size": nU, "n_edges": len(ed), "th7_pow_4": th4,
        "theta_lov": th_lov, "ratio_lov": th_lov / th4, "status_lov": p_lov.status,
        "theta_sch": th_sch, "ratio_sch": th_sch / th4, "status_sch": p_sch.status,
        "schrijver_gap": th_lov - th_sch, "elapsed_s": time.perf_counter() - t0,
    }
    out_path = Path(__file__).with_name("probe_s5_schrijver_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved G7-S2(c) results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
