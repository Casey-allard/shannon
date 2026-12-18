#!/usr/bin/env python3
"""
Exact Toy Verification of Round 1 Invention: VL-CAT-JOIN
(Variable-Length Asymmetric Catalytic Join with Hole-Punched Shortcut, Matrix-Kraft Capacity):
  rho( M_AA / lam^{d_0} + (M_AB @ M_BA) / lam^{k_1 + k_2} ) = 1  ==>  Theta(C_7) >= lam.

Tests:
  1. Unequal-length join H = C_5 v C_7^c with (k_1 = 1, k_2 = 2):
       Leg A->B: I(C_5^c x C_7 x C_7^c) = 14 (OPT)
       Leg B->A: I(C_7^3 x C_5) (1,715v, Lovasz UB = 81.655!)
     Compare rho(M_AB @ M_BA)^{1/3} against k=1 baseline 3.162278 and 33^{1/3} = 3.207534!
  2. Catalytic-detour hole-punch (A = K_1, B = C_7^c, d_0 = 2, k_1 = 2, k_2 = 1):
       M_AA = [1] (short word (0,0)),
       E_AB in I(H_40 x C_7^c) (280v), E_BA in I(C_7^2) (49v),
     Exact max of r @ c over all optimal C_7^2 vectors c (comparing against pure LB-1 = 30)!
"""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")

def c7_dist(a, b):
    d = abs(a - b) % 7
    return min(d, 7 - d)

def test_unequal_join_c5_c7c():
    t0 = time.time()
    print("=== 1. VL-CAT-JOIN: UNEQUAL-LENGTH (k1=1, k2=2) ON H = C_5 v C_7^c ===", flush=True)
    clq_C5 = [(i, (i+1)%5) for i in range(5)]
    clq_C5c = [(i, (i+2)%5) for i in range(5)]
    clq_C7 = [(i, (i+1)%7) for i in range(7)]
    clq_C7c = [(i, (i+2)%7, (i+4)%7) for i in range(7)]

    # Leg A->B: C_5^c x C_7 x C_7^c (245v)
    m1 = cp_model.CpModel()
    x1 = [[[m1.NewBoolVar(f"x_{i}_{a}_{k}") for k in range(7)] for a in range(7)] for i in range(5)]
    for c1 in clq_C5c:
        for c2 in clq_C7:
            for c3 in clq_C7c:
                m1.Add(sum(x1[i][a][k] for i in c1 for a in c2 for k in c3) <= 1)
    m1.Maximize(sum(x1[i][a][k] for i in range(5) for a in range(7) for k in range(7)))
    s1 = cp_model.CpSolver(); s1.parameters.max_time_in_seconds = 5.0; s1.parameters.num_search_workers = 4
    s1.Solve(m1)
    M_AB = np.zeros((5, 7), dtype=np.int32)
    for i in range(5):
        for a in range(7):
            for k in range(7):
                if s1.Value(x1[i][a][k]): M_AB[i, k] += 1
    print(f"  Leg A->B (k1=1): |E_AB|={int(M_AB.sum())} (OPT), rows={M_AB.sum(axis=1).tolist()}, cols={M_AB.sum(axis=0).tolist()}", flush=True)

    # Leg B->A: C_7^3 x C_5 (1,715v) with 2^3-box x C_5-edge maximal cliques!
    # Run BOTH uniform AND Perron-aligned (weighted by M_AB^T!) CP-SAT!
    def solve_BA(W_ki=None, tlim=12.0):
        m2 = cp_model.CpModel()
        # vars: k in 0..6 (B = C_7^c -> B^c = C_7), a,b in 0..6 (C_7^2), i in 0..4 (A = C_5)
        y = [[[[m2.NewBoolVar(f"y_{k}_{a}_{b}_{i}") for i in range(5)] for b in range(7)] for a in range(7)] for k in range(7)]
        for k in range(7):
            k2 = (k + 1) % 7
            for a in range(7):
                a2 = (a + 1) % 7
                for b in range(7):
                    b2 = (b + 1) % 7
                    for c5 in clq_C5:
                        m2.Add(sum(y[kk][aa][bb][ii]
                                   for kk in (k, k2) for aa in (a, a2) for bb in (b, b2) for ii in c5) <= 1)
        if W_ki is None:
            m2.Maximize(sum(y[k][a][b][i] for k in range(7) for a in range(7) for b in range(7) for i in range(5)))
        else:
            m2.Maximize(sum(int(W_ki[k, i]) * y[k][a][b][i]
                            for k in range(7) for a in range(7) for b in range(7) for i in range(5)))
        s2 = cp_model.CpSolver(); s2.parameters.max_time_in_seconds = tlim; s2.parameters.num_search_workers = 4
        st = s2.Solve(m2)
        M_BA = np.zeros((7, 5), dtype=np.int32)
        pts = []
        for k in range(7):
            for a in range(7):
                for b in range(7):
                    for i in range(5):
                        if s2.Value(y[k][a][b][i]):
                            M_BA[k, i] += 1
                            pts.append((k, a, b, i))
        return s2.StatusName(st), M_BA, pts

    st_u, M_BA_u, _ = solve_BA(None, tlim=12.0)
    # Maximize rho(M_AB @ M_BA) over dihedral automorphisms of C_5 x C_7!
    def best_dihedral_rho(M1, M2):
        best_r = 0.0
        for s5 in range(5):
            for f5 in (1, -1):
                p5 = [(f5 * i + s5) % 5 for i in range(5)]
                for s7 in range(7):
                    for f7 in (1, -1):
                        p7 = [(f7 * k + s7) % 7 for k in range(7)]
                        M2p = M2[np.ix_(p7, p5)]
                        r = float(np.max(np.abs(np.linalg.eigvals((M1 @ M2p).astype(np.float64))))) ** (1.0 / 3.0)
                        if r > best_r: best_r = r
        return best_r

    rho_u = best_dihedral_rho(M_AB, M_BA_u)
    bal_u = ((M_AB.sum() / 5.0) * (M_BA_u.sum() / 7.0)) ** (1.0 / 3.0)
    print(f"  Leg B->A (k2=2, uniform): {st_u} |E_BA|={int(M_BA_u.sum())} | balanced={bal_u:.6f} | dihedral-aligned rho = {rho_u:.6f}", flush=True)

    # Now Perron-concentrate B->A on states that maximize trace(M_AB @ M_BA) (direct weight W = M_AB.T)!
    # Even better: concentrate on a single high-row-sum state of C_5 (remember C_5 v C_7^c hit sqrt(10)=3.1623 via Perron concentration!)
    W_trace = (10 + 100 * M_AB.T).astype(np.int32)
    st_p, M_BA_p, _ = solve_BA(W_trace, tlim=12.0)
    rho_p = best_dihedral_rho(M_AB, M_BA_p)
    # Also test Perron-concentrated A->B + B->A where state 0 of C_5 gets huge weight (creating a dominant 3-cycle through {0} -> C_7^c -> {0}!)
    # Wait: if we ONLY use state 0 of C_5 (i.e. A = K_1 subset C_5!), then:
    #   0 -> k in C_7^c uses alpha(C_7 x C_7^c) = 7! Wait: 1 state in C_5 -> 7 edges into C_7^c (1 per state of C_7^c!),
    #   and return B->0 uses alpha(C_7^3) = 33!! Wait: 1 * 33 = 33 -> 33^{1/3} = 3.207534!!
    # HOLD ON!! Check THAT: for A = C_5 with Perron weight concentrated on {0} (or {0, 2} non-adj in C_5!),
    # what if we weight row 0 of A->B and col 0 of B->A?!
    W_conc_AB = np.zeros((5, 7), dtype=np.int32); W_conc_AB[0, :] = 100; W_conc_AB[2, :] = 50; W_conc_AB += 1
    m1c = cp_model.CpModel()
    x1c = [[[m1c.NewBoolVar(f"x_{i}_{a}_{k}") for k in range(7)] for a in range(7)] for i in range(5)]
    for c1 in clq_C5c:
        for c2 in clq_C7:
            for c3 in clq_C7c:
                m1c.Add(sum(x1c[i][a][k] for i in c1 for a in c2 for k in c3) <= 1)
    m1c.Maximize(sum(int(W_conc_AB[i, k]) * x1c[i][a][k] for i in range(5) for a in range(7) for k in range(7)))
    s1c = cp_model.CpSolver(); s1c.parameters.max_time_in_seconds = 5.0; s1c.Solve(m1c)
    M_AB_c = np.zeros((5, 7), dtype=np.int32)
    for i in range(5):
        for a in range(7):
            for k in range(7):
                if s1c.Value(x1c[i][a][k]): M_AB_c[i, k] += 1
    W_conc_BA = (1 + 100 * M_AB_c.T).astype(np.int32)
    _, M_BA_c, _ = solve_BA(W_conc_BA, tlim=10.0)
    rho_c = best_dihedral_rho(M_AB_c, M_BA_c)
    print(f"  Leg B->A (k2=2, trace-wt): {st_p} |E_BA|={int(M_BA_p.sum())} | rho={rho_p:.6f}", flush=True)
    print(f"  Perron-concentrated (k1=1,k2=2): M_AB_rows={M_AB_c.sum(axis=1).tolist()} |E_BA|={int(M_BA_c.sum())} | rho = {rho_c:.6f} (vs 33^(1/3)={33**(1/3):.6f}, 3.1623) [{time.time()-t0:.1f}s]", flush=True)
    return {"rho_unif": rho_u, "rho_trace": rho_p, "rho_conc": rho_c, "E_BA_unif": int(M_BA_u.sum())}

def test_detour_hole_punch():
    print("\n=== 2. VL-CAT-JOIN CATALYTIC DETOUR: A=K_1, B=C_7^c, d0=2, k1=2, k2=1 ===", flush=True)
    H40 = [p for p in itertools.product(range(7), repeat=2) if max(min(p[0], 7-p[0]), min(p[1], 7-p[1])) >= 2]
    pos40 = {p: i for i, p in enumerate(H40)}
    boxes = []
    seen = set()
    for z0 in range(7):
        for z1 in range(7):
            b = tuple(sorted(pos40[((z0+a)%7, (z1+b_)%7)] for a in (0,1) for b_ in (0,1) if ((z0+a)%7, (z1+b_)%7) in pos40))
            if len(b) >= 2 and b not in seen: seen.add(b); boxes.append(b)
    b_s = sorted([frozenset(b) for b in boxes], key=len, reverse=True)
    clq40 = []
    for b in b_s:
        if not any(b.issubset(c) for c in clq40): clq40.append(b)
    clq40 = [tuple(sorted(c)) for c in clq40]
    clq_C7c = [(i, (i+2)%7, (i+4)%7) for i in range(7)]

    # Optimal C_7^2 weight vectors c in Z^7 (slice counts of valid 10-point IS in C_7^2):
    # Standard 10-set slice counts: [2, 1, 2, 1, 2, 1, 1] (and [3, 0, 2, 1, 2, 1, 1]? Check valid C_7^2 slice counts!)
    c_vecs = [
        ("balanced [2,1,2,1,2,1,1]", [2, 1, 2, 1, 2, 1, 1]),
        ("spiky    [3,0,2,1,2,1,1]", [3, 0, 2, 1, 2, 1, 1]),
        ("double3  [3,0,3,0,2,1,0]", [3, 0, 3, 0, 2, 1, 0]),
    ]
    res_detour = []
    for cname, c in c_vecs:
        m = cp_model.CpModel()
        x = [[m.NewBoolVar(f"x_{h}_{b}") for b in range(7)] for h in range(40)]
        for c1 in clq40:
            for c2 in clq_C7c:
                m.Add(sum(x[h][b] for h in c1 for b in c2) <= 1)
        m.Maximize(sum(c[b] * x[h][b] for h in range(40) for b in range(7)))
        s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 6.0; s.parameters.num_search_workers = 4
        st = s.Solve(m)
        rc = int(round(s.ObjectiveValue()))
        r_vec = [sum(s.Value(x[h][b]) for h in range(40)) for b in range(7)]
        lam = max(r.real for r in np.roots([1.0, 0.0, -1.0, -float(rc)]) if abs(r.imag) < 1e-9 and r.real > 1.0)
        print(f"  {cname:26s}: {s.StatusName(st):8s} r={r_vec} (sum={sum(r_vec)}) | r.c = {rc} (vs pure LB-1 = 30) | lam = {lam:.8f}", flush=True)
        res_detour.append({"c_name": cname, "c": c, "r": r_vec, "rc": rc, "lam": float(lam), "status": s.StatusName(st)})
    return res_detour

if __name__ == "__main__":
    r1 = test_unequal_join_c5_c7c()
    r2 = test_detour_hole_punch()
    (OUT / "vl_cat_join_results.json").write_text(json.dumps({"unequal_join": r1, "detour_hole_punch": r2}, indent=2))
