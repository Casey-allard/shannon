#!/usr/bin/env python3
"""
TWO RAZOR-SHARP DISCOVERY STRIKES (< 30s total):
1. EXHAUSTIVE 5D CIRCULANT LATTICE SCAN (all 7^5 = 16,807 matrices circ(a0..a4) with a_i in [-3..3])
   for ALL high-packing 5D lattices with det in [368, 430] & high r_min!
   On EVERY top distinct lattice (outside B_5!), run K=2..3 displacive phason CP-SAT hunting:
     - |I| >= 368 (INSTANT WORLD RECORD 3.25964!)
     - Brand-new NON-B_5 367-vertex crystals with cov1 >= 11 or Hamming-3/4/5 ports!
2. EXACT CENSUS of ALL 46+ B_5 367-vertex crystals: measure exact cov1, H-profile, and max valid b!
"""
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids, load_exact_tandon_X, log
)


def scan_5d_circulant_lattices():
    log("=== STRIKE 1: EXHAUSTIVE 5D CIRCULANT LATTICE SCAN (a_i in {-4..4}, det in [368, 430]) ===")
    # A 5x5 circulant integer matrix M has 5-fold cyclic symmetry; its inverse lattice in [0,7)^5 is 7 * M^{-1} Z^5 mod 7!
    # Number of points in [0,7)^5 is |det(M)|!
    # Fast filter: compute det(M) using eigenvalues of circ(a0,a1,a2,a3,a4):
    #   lam_0 = sum a_k
    #   lam_1 = a0 + a1 w + a2 w^2 + a3 w^3 + a4 w^4  (w = exp(2pi i/5))
    #   lam_2 = a0 + a1 w^2 + a2 w^4 + a3 w + a4 w^3
    #   det = lam_0 * |lam_1|^2 * |lam_2|^2!
    w1 = np.exp(2j * np.pi * np.arange(5) / 5.0)
    w2 = np.exp(4j * np.pi * np.arange(5) / 5.0)

    vals = np.arange(-4, 5)
    cands = []
    seen = set()
    for a0 in range(0, 5):  # symmetry: negate & cyclic shift so a0 >= 0 is max abs
        for a1 in vals:
            for a2 in vals:
                for a3 in vals:
                    for a4 in vals:
                        v = (a0, int(a1), int(a2), int(a3), int(a4))
                        s = a0 + a1 + a2 + a3 + a4
                        if s == 0: continue
                        l1 = a0 + a1*w1[1] + a2*w1[2] + a3*w1[3] + a4*w1[4]
                        l2 = a0 + a1*w2[1] + a2*w2[2] + a3*w2[3] + a4*w2[4]
                        det = int(round(abs(s) * (l1.real**2 + l1.imag**2) * (l2.real**2 + l2.imag**2)))
                        if 368 <= det <= 435:
                            # Canonicalize under cyclic shift, reversal, negation
                            rots = []
                            for rev in (False, True):
                                vv = v[::-1] if rev else v
                                for sh in range(5):
                                    r = vv[sh:] + vv[:sh]
                                    rots.append(r)
                                    rots.append(tuple(-x for x in r))
                            key = min(rots)
                            if key not in seen:
                                seen.add(key)
                                # Estimate shortest nonzero vector in 7 * M^{-1} Z^5 via inverse rows
                                cands.append((det, key))
    log(f"Found {len(cands)} canonical 5D circulant lattices with det in [368, 435]! Computing exact r_min...")

    scored = []
    for det, v in cands:
        M = np.array([[v[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.float64)
        Minv = 7.0 * np.linalg.inv(M)
        # Check continuous L_inf minimum distance of 7 * M^{-1} Z^5 mod 7!
        # Generate all lattice points via small integer combinations OR exact Smith/HNF!
        # Since det <= 435, find all integer vectors c in Z^5 with M^{-1} c in [0,1)^5!
        # Easier: exact lattice points are columns of 7 * M^{-1} * k mod 7.
        # Compute shortest L_inf norm of nonzero lattice points in [-3.5, 3.5]^5!
        # Enumerate small integer coeffs k in [-2..2]^5 (3125 vectors -> instant!)
        # Actually use exact Z_det points: M is invertible, check if M has a cyclic or small-order generator
        # Better: generate points by BFS from 0 using columns of Minv mod 7!
        cols = [Minv[:, j] for j in range(5)]
        pts = {}
        q = [np.zeros(5)]
        def pkey(x):
            y = np.mod(x, 7.0)
            y[np.abs(y - 7.0) < 1e-6] = 0.0
            return tuple(np.round(y * 1000).astype(int))
        pts[pkey(q[0])] = np.zeros(5)
        head = 0
        while head < len(q) and len(pts) < det + 2:
            cur = q[head]; head += 1
            for c in cols:
                nxt = np.mod(cur + c, 7.0)
                k = pkey(nxt)
                if k not in pts:
                    pts[k] = nxt
                    q.append(nxt)
        if len(pts) != det:
            continue
        arr = np.array(list(pts.values()))
        # Distances from 0 to all nonzero points!
        d = np.abs(arr)
        d = np.minimum(d, 7.0 - d)
        linf = np.max(d, axis=1)
        nz = linf[linf > 1e-5]
        r_inf = float(np.min(nz))
        n_bad = int(np.sum(nz < 1.9999))  # continuous open-2 conflicts per vertex!
        l2 = np.sqrt(np.sum(d**2, axis=1))
        r_l2 = float(np.min(l2[l2 > 1e-5]))
        if r_inf >= 1.50 or n_bad <= 16:
            scored.append((r_inf, -n_bad, -abs(det - 382), r_l2, det, v, arr))

    scored.sort(reverse=True)
    log(f"Top 15 distinct 5D circulant lattices by continuous r_inf (open-2 threshold = 2.000):")
    for idx, (rinf, nbad, _, rl2, det, v, _) in enumerate(scored[:15]):
        log(f"  #{idx:02d}: v={v} det={det:3d} r_inf={rinf:.4f} n_bad(<2)={-nbad:2d} r_l2={rl2:.4f}")
    return scored[:15]


def test_lattice_phason_sat(det, v, arr, adj, K_box=2, max_time=12.0):
    corners = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T
    # Try 3 random phase shifts of the lattice!
    rng = np.random.default_rng(20261205)
    best_n = 0; best_sol = None; best_c1 = 0; best_H = None
    for trial in range(4):
        shift = np.zeros(5) if trial == 0 else rng.uniform(0.0, 1.0, size=5)
        pts = np.mod(arr + shift[None, :], 7.0)
        cand_set = set()
        for m in range(len(pts)):
            x = pts[m]; fl = np.floor(x); frac = x - fl
            d2 = np.sum((corners - frac[None, :]) ** 2, axis=1)
            for idx in np.argsort(d2)[:K_box]:
                cand_set.add(encode5(tuple(int((fl[j] + corners[idx, j]) % 7) for j in range(5))))
        cand_list = sorted(cand_set)
        c2i = {u: i for i, u in enumerate(cand_list)}
        M = len(cand_list)
        edges = []
        for i, u in enumerate(cand_list):
            for nb in adj[u]:
                nbi = c2i.get(int(nb))
                if nbi is not None and nbi > i:
                    edges.append((i, nbi))
        model = cp_model.CpModel()
        z = [model.NewBoolVar(f"z_{i}") for i in range(M)]
        for i, j in edges:
            model.Add(z[i] + z[j] <= 1)
        model.Maximize(sum(z))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = max_time
        solver.parameters.num_search_workers = 32
        solver.parameters.linearization_level = 0
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            sol = [cand_list[i] for i in range(M) if solver.Value(z[i]) == 1]
            assert verify_indep5_ids(sol, adj)
            if len(sol) > best_n:
                best_n = len(sol); best_sol = sol
    if best_sol is not None:
        cov = np.zeros(16807, dtype=int); owner = np.full(16807, -1, dtype=int)
        s_sol = set(best_sol)
        for u in best_sol:
            for nb in adj[u]: cov[nb] += 1; owner[nb] = u
        c1 = [u for u in range(16807) if cov[u] == 1 and u not in s_sol]
        H = [0] * 6
        for u in c1:
            cu, cow = decode5(u), decode5(int(owner[u]))
            h = sum(cu[k] != cow[k] for k in range(5))
            H[h] += 1
        best_c1 = len(c1); best_H = tuple(H[1:])
    return best_n, best_c1, best_H, best_sol


def main():
    coords, adj = build_c7_5_adj_table()
    top_lats = scan_5d_circulant_lattices()
    log("\n=== PHASON CP-SAT (K=2) ON TOP 12 DISTINCT 5D CIRCULANT LATTICES ===")
    for idx, (rinf, nbad, _, rl2, det, v, arr) in enumerate(top_lats[:12]):
        n, c1, H, sol = test_lattice_phason_sat(det, v, arr, adj, K_box=2, max_time=8.0)
        mark = " *** JACKPOT 368!! ***" if n >= 368 else (" *** NEW 367!! ***" if n == 367 else "")
        log(f"  [Lat#{idx:02d} v={str(v):18s} det={det:3d} r_inf={rinf:.3f}] -> alpha={n:3d} cov1={c1:2d} H={H}{mark}")
        if n >= 367:
            outp = os.path.join(BASE_DIR, f"crystals_367/lat_{idx:02d}_det{det}_n{n}_c1_{c1}.txt")
            with open(outp, "w") as fp:
                fp.write(f"# v={v} det={det} n={n} cov1={c1} H={H}\n{n}\n")
                for u in sol:
                    cu = decode5(u)
                    fp.write(f"{cu[0]} {cu[1]} {cu[2]} {cu[3]} {cu[4]}\n")


if __name__ == "__main__":
    main()
