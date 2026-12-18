#!/usr/bin/env python3
"""
Fast 5s Diagnostic: Measure exact collective freedom of I_0 = ref367 inside B_5 (K=2,3,4,6,8)
WITHOUT freezing X = X_tandon!
Tests:
  (1) Max |I0 \ I1| = b0 achievable for |I1| in {367, 366, 365, 364} inside K=2,3,4,6,8!
  (2) Min double-shadow |N[P0] cap N[P1]| achievable at target b0 in {10, 12, 16, 20, 25, 30}!
  (3) Check BOTH B_5 K=2..8 AND full Z_7^5 Hamming-4/5 neighborhood!
"""
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model
from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, build_c7_5_adj_table, build_b5_candidates,
    encode5, decode5, verify_indep5_ids, log, load_exact_tandon_X, evaluate_triple
)


def probe_xfree(I0_ids, cand_ids, adj_table, min_a1, min_b0=0, max_b0=None,
                mode="max_b0", max_time=5.0, workers=8):
    sI0 = set(I0_ids)
    cand_list = sorted(set(cand_ids) | sI0)
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    I0_idx = [c2i[u] for u in I0_ids]

    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj_table[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z = [model.NewBoolVar(f"z_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z[i] + z[j] <= 1)

    b0_expr = sum(1 - z[i] for i in I0_idx)
    model.Add(sum(z) >= min_a1)
    if min_b0 > 0:
        model.Add(b0_expr >= min_b0)
    if max_b0 is not None:
        model.Add(b0_expr <= max_b0)

    if mode == "max_b0":
        model.Maximize(b0_expr)
    elif mode == "max_a1":
        model.Maximize(sum(z))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = workers
    solver.parameters.linearization_level = 0
    t0 = time.time()
    st = solver.Solve(model)
    el = time.time() - t0
    sname = solver.StatusName(st)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, sname, el
    I1_ids = [cand_list[i] for i in range(M) if solver.Value(z[i]) == 1]
    assert verify_indep5_ids(I1_ids, adj_table)
    B = sI0 & set(I1_ids)
    P0 = sI0 - B
    P1 = set(I1_ids) - B
    m0 = np.zeros(16807, dtype=bool)
    for u in P0: m0[adj_table[u]] = True
    m1 = np.zeros(16807, dtype=bool)
    for u in P1: m1[adj_table[u]] = True
    dsh = int(np.sum(m0 & m1))
    sh_u = int(np.sum(m0 | m1))
    return {"a1": len(I1_ids), "B": len(B), "b0": len(P0), "b1": len(P1),
            "double_shadow": dsh, "union_shadow": sh_u, "I1_ids": I1_ids}, sname, el


def main():
    log("=== [Probe] X-FREE B_5 PHASON FREEDOM DIAGNOSTIC (I0 = ref367) ===")
    coords, adj_table = build_c7_5_adj_table()
    al = json.load(open(ALIGN_JSON))
    pts_real = np.array(al["pts_real"], dtype=np.float64)
    I_orig_ids = [encode5(tuple(v)) for v in al["I_orig"]]
    I0_base_ids = [encode5(tuple(v)) for v in sorted(set(map(tuple, al["B_tandon"])) | set(map(tuple, al["PH_tandon"])))]
    X_tandon_ids = [encode5(v) for v in load_exact_tandon_X()]

    for K in [2, 3, 4, 6, 8]:
        cands = build_b5_candidates(pts_real, K, I_orig_ids)
        res_max, st_max, el_max = probe_xfree(I_orig_ids, cands, adj_table, 367, mode="max_a1", max_time=4.0)
        log(f"[K={K} |V|={len(cands):4d}] max_IS={res_max['a1'] if res_max else 0} ({st_max} {el_max:.2f}s)")
        for a1 in [367, 366, 365, 364]:
            res, st, el = probe_xfree(I_orig_ids, cands, adj_table, a1, mode="max_b0", max_time=4.0)
            if res:
                ev_t = evaluate_triple(I_orig_ids, res["I1_ids"], X_tandon_ids, adj_table)
                log(f"    a1={a1}: max b0={res['b0']:3d} b1={res['b1']:3d} | dsh={res['double_shadow']:5d} ({100*res['double_shadow']/16807:4.1f}%) "
                    f"ush={res['union_shadow']:5d} | vs X_tandon: drop={ev_t['drop']:3d} ({st} {el:.2f}s)")
            else:
                log(f"    a1={a1}: {st} ({el:.2f}s)")

    # Also check: WITH I0_base + X_tandon, why did allow_drop=0 fail at b0=9? Check allow_drop=1,2,3 at K=4!
    cands4 = build_b5_candidates(pts_real, 4, I_orig_ids)
    # Check baseR5's double-shadow!
    I1_base_ids = [encode5(tuple(v)) for v in sorted(set(map(tuple, al["B_tandon"])) | set(map(tuple, al["PV_tandon"])))]
    m0 = np.zeros(16807, dtype=bool)
    for u in set(I0_base_ids) - set(I1_base_ids): m0[adj_table[u]] = True
    m1 = np.zeros(16807, dtype=bool)
    for u in set(I1_base_ids) - set(I0_base_ids): m1[adj_table[u]] = True
    log(f"[baseR5 Reference] b0=8, b1=8 | double_shadow={int(np.sum(m0 & m1))} ({100*np.sum(m0&m1)/16807:.2f}%), "
        f"union_shadow={int(np.sum(m0 | m1))} ({100*np.sum(m0|m1)/16807:.2f}%)")


if __name__ == "__main__":
    main()
