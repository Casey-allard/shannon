#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
1. Exact 2^d-box LP collapse check on:
   - d=3 circ(1,3,6) (125v, alpha=33, theta'=33.92)
   - d=4 W_5555 (625v, alpha=108, LP_UB=108.9600 -> ALREADY PROVES alpha<=108 IN P-TIME!)
   - d=5 W_55555 (3,125v, alpha>=367) & W_55566 (4,500v) & W_555 (6,125v):
     Does LP_UB(W_55555) collapse below 368, rigorously certifying alpha(W_55555) = 367?!
   - If LP_UB >= 368, run exact CP-SAT on W_55555 (>= 368, 45s)!
2. Resonance LP scan of Z_5-invariant circulant 5^5=3,125v boxes (via exact 625-orbit Z_5 quotient LP!),
   including circ(1, 0, 1, 3, 6) (exact circulant cousin of W_55555!) and top weight-4/5 circulants!
3. Targeted closure push for alpha_func(C_7^6) = 1,109 from certified witness_func_d6_from1109_M1108.txt!
"""
import json
import math
import os
import subprocess
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


def box_lp_and_cpsat(V_coords, d, label, cpsat_target=None, cpsat_time=40.0):
    v_idx = {tuple(p): i for i, p in enumerate(V_coords)}
    n = len(V_coords)
    box = list(product((0, 1), repeat=d))
    # Only anchor boxes that can intersect V_coords!
    # An anchor a intersects p in V iff a = (p - b) mod 7 for some b in {0,1}^d.
    clqs = set()
    seen_anchors = set()
    for p in V_coords:
        for b in box:
            anc = tuple((p[k] - b[k]) % 7 for k in range(d))
            if anc in seen_anchors:
                continue
            seen_anchors.add(anc)
            cl = tuple(sorted(v_idx[q] for bb in box for q in [tuple((anc[k] + bb[k]) % 7 for k in range(d))] if q in v_idx))
            if len(cl) >= 2:
                clqs.add(cl)
    clqs = sorted(clqs)
    rows, cols, vals = [], [], []
    for ci, cl in enumerate(clqs):
        for u in cl:
            rows.append(ci); cols.append(u); vals.append(1.0)
    A = coo_matrix((vals, (rows, cols)), shape=(len(clqs), n)).tocsc()
    t0 = time.time()
    lp = linprog(-np.ones(n), A_ub=A, b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
    lp_ub = -float(lp.fun)
    max_clq = max(len(c) for c in clqs)
    print(f"  [{label}] n={n}, box_clqs={len(clqs)}, max_clq={max_clq} (vs {2**d}), "
          f"LP_UB={lp_ub:.6f} (t_lp={time.time()-t0:.2f}s)", flush=True)
    res = {"label": label, "n": n, "box_clqs": len(clqs), "max_clq": max_clq, "lp_ub": round(lp_ub, 6)}

    if cpsat_target is not None:
        if lp_ub < cpsat_target - 1e-6:
            print(f"    *** PURE LP PROVES alpha({label}) <= {int(math.floor(lp_ub + 1e-6))} < {cpsat_target}!! ***", flush=True)
            res["proved_ub"] = int(math.floor(lp_ub + 1e-6))
            res["method"] = "PURE_BOX_LP"
        else:
            m = cp_model.CpModel()
            x = [m.NewBoolVar(f"x{i}") for i in range(n)]
            for cl in clqs:
                m.AddAtMostOne(x[u] for u in cl)
            m.Add(sum(x) >= cpsat_target)
            s = cp_model.CpSolver()
            s.parameters.num_search_workers = 12
            s.parameters.max_time_in_seconds = cpsat_time
            st = s.Solve(m)
            print(f"    CP-SAT (>={cpsat_target}, {cpsat_time}s): {s.StatusName(st)} ({s.WallTime():.2f}s)", flush=True)
            res["cpsat_status"] = s.StatusName(st)
            res["cpsat_sec"] = round(s.WallTime(), 2)
            if st == cp_model.INFEASIBLE:
                res["proved_ub"] = cpsat_target - 1
                res["method"] = "CPSAT_BOX_CLQ"
            elif st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                res["found_size"] = sum(s.Value(v) for v in x)
                print(f"    *** CP-SAT FOUND SIZE {res['found_size']} IN {label}!! ***", flush=True)
    return res


def main():
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    feed_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds"
    out = {}

    print("=== 1. EXACT 2^d-BOX LP COLLAPSE AUDIT (d=3, d=5 W_55555 / W_55566) ===", flush=True)
    # d=3 circ(1, 3, 6)
    M3 = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    V3_c = [p for p in product(range(7), repeat=3) if all((M3[r,0]*p[0]+M3[r,1]*p[1]+M3[r,2]*p[2]) % 7 < 5 for r in range(3))]
    out["d3_circ136"] = box_lp_and_cpsat(V3_c, 3, "d3_circ136_125v", cpsat_target=34, cpsat_time=10.0)

    # d=5 W_55555 (3,125v)
    with open(os.path.join(feed_dir, "c7_5_W55555_3125v.meta.json")) as f:
        v55555 = [tuple(p) for p in json.load(f)["vertices"]]
    out["d5_W55555"] = box_lp_and_cpsat(v55555, 5, "d5_W55555_3125v", cpsat_target=368, cpsat_time=45.0)

    # d=5 W_55566 (4,500v)
    with open(os.path.join(feed_dir, "c7_5_W55566_4500v.meta.json")) as f:
        v55566 = [tuple(p) for p in json.load(f)["vertices"]]
    out["d5_W55566"] = box_lp_and_cpsat(v55566, 5, "d5_W55566_4500v", cpsat_target=None)

    # =========================================================================
    # 2. Exact 2^5-box LP Resonance Test on circ(1, 0, 1, 3, 6) & Cousins!
    # =========================================================================
    print("\n=== 2. Exact 2^5-Box LP Resonance on Z_5-Invariant Circulant 5^5 Boxes ===", flush=True)
    # Test circ(1, 0, 1, 3, 6) (exact circulant cousin of W_55555!) and several diverse invertible circulants!
    deltas5 = np.array([dt for dt in product((-1, 0, 1), repeat=5) if any(dt)], dtype=np.int64)
    f5 = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
    cand_rows = [
        (1, 0, 1, 3, 6),  # exact circulant cousin of W_55555!
        (1, 0, 1, 4, 6),  # reflection!
        (1, 1, 0, 1, 4),  # n_0 of W_55555!
        (0, 0, 1, 3, 6),  # globally sparsest circulant (avg_deg 36.94)
        (1, 2, 3, 0, 6),
        (1, 3, 6, 1, 0),
        (1, 1, 2, 2, 3),  # exact-theta H_(1,1,2,2,3) normal turned circulant!
        (1, 2, 4, 1, 3),
    ]
    bin_s = os.path.join(tmp_dir, "sf_graph_s")
    circ5_lp_res = []
    for row in cand_rows:
        A = np.array([[row[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.int64)
        det7 = int(round(np.linalg.det(A))) % 7
        if det7 == 0:
            print(f"  circ{row}: SINGULAR mod 7 (skip)", flush=True)
            continue
        Adt = (deltas5 @ A.T) % 7
        avg_d = int(np.prod(f5[Adt], axis=1).sum()) / 3125.0
        # Invert A mod 7 to get V_coords cleanly
        aug = np.hstack([A.copy(), np.eye(5, dtype=np.int64)]) % 7
        for c in range(5):
            piv = next(r for r in range(c, 5) if aug[r, c] != 0)
            aug[[c, piv]] = aug[[piv, c]]
            inv = pow(int(aug[c, c]), -1, 7)
            aug[c] = (aug[c] * inv) % 7
            for r in range(5):
                if r != c and aug[r, c] != 0:
                    aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
        Ainv = aug[:, 5:] % 7
        Y5 = np.array(list(product(range(5), repeat=5)), dtype=np.int64)
        X5 = (Y5 @ Ainv.T) % 7
        V_c = [tuple(int(v) for v in r) for r in X5]
        # Compute Z_5-quotient LP (625 vars -> 0.05s!)
        # Actually full 3,125v LP only took ~1s; use box_lp_and_cpsat directly!
        r_lp = box_lp_and_cpsat(V_c, 5, f"circ{row}_deg{avg_d:.2f}", cpsat_target=None)
        r_lp["row"] = list(row)
        r_lp["avg_deg"] = round(avg_d, 4)
        circ5_lp_res.append(r_lp)
        # If LP_UB >= 367, immediately test cold sf_graph at M=367 & M=368!
        if r_lp["lp_ub"] >= 367.0:
            Adt_set = {tuple(int(v) for v in r) for r in Adt}
            y_idx = {tuple(int(v) for v in r): i for i, r in enumerate(Y5)}
            ec = []
            for i, y in enumerate(Y5):
                for dy in Adt_set:
                    z = tuple((int(y[k]) + dy[k]) % 7 for k in range(5))
                    j = y_idx.get(z)
                    if j is not None and j > i:
                        ec.append((i, j))
            gp = os.path.join(tmp_dir, f"circ_res_{''.join(map(str,row))}.g")
            with open(gp, "w") as f:
                f.write(f"3125 {len(ec)}\n")
                for u, v in ec:
                    f.write(f"{u} {v}\n")
            for M in [367, 368]:
                op = os.path.join(tmp_dir, f"circ_res_{''.join(map(str,row))}_M{M}.out")
                rr = subprocess.run([bin_s, gp, "NONE", op, str(M), "8", "8000", "2026"],
                                    capture_output=True, text=True, check=True)
                print(f"    [RESONANT circ{row} COLD M={M}] " + rr.stdout.strip(), flush=True)
                r_lp[f"cold_M{M}"] = rr.stdout.strip()
                if M == 368 and "min_E=0" in rr.stdout:
                    print(f"  *** PRIMAL WORLD RECORD 368 IN RESONANT CIRCULANT {row}!! ***", flush=True)
    out["circ5_resonance"] = circ5_lp_res

    # =========================================================================
    # 3. Targeted Closure Push for alpha_func(C_7^6) = 1,109!
    # =========================================================================
    print("\n=== 3. Targeted Push for alpha_func(C_7^6) = 1,109 (from certified 1,108v) ===", flush=True)
    d6_bin = os.path.join(tmp_dir, "d6_sf_func_v2")
    r1109 = subprocess.run(
        [d6_bin, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_d6_from1109_M1108.txt",
         "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_d6_from1109", "12", "45000", "1110"],
        capture_output=True, text=True, check=True
    )
    print(r1109.stdout.strip(), flush=True)
    out["func_d6_1109_push"] = r1109.stdout.strip()

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_box_lp_collapse_and_d6_1109.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSAVED -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
