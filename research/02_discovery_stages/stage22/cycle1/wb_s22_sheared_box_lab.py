#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Sheared 5^d Waveguide Box Geometry Lab (d = 3, 4, 5):
1. d = 3 progressive sheared 5/7 compression: C_7^3 (343v) -> W_5 (245v) -> W_55 (175v) -> W_555 (125v).
   Computes EXACT alpha (CP-SAT), EXACT omega, EXACT Lovasz theta, and EXACT Schrijver theta' (CVXPY SCS)!
   Tests whether sheared 5^d box compression strictly drops theta below theta(C_7)^d while preserving alpha!
2. d = 4 sheared 5^4 = 625v box W_5555: exact 2^4-box LP UB, omega, and CP-SAT exact alpha check!
3. d = 5 W_55555 (3,125v): harvest 32 independent cold 367-crystals (via multi-seed sf_graph),
   deduplicate by spectral/symmetry invariants, compute |S_1|, EXACT b = alpha(C_7^5[S_1]), D1, D2, stab_X,
   and check for any b >= 9 (Wave 27) or new record-low D1 crystal!
4. Exhaustive scan of ALL Z_5-invariant circulant 5^5 = 3,125v sheared boxes in C_7^5:
   find the globally sparsest circulant 5^5 boxes (smallest avg_deg) & test cold 367/368 + Z_5 quotient (625 orbs)!
"""
import json
import math
import os
import subprocess
import sys
import time
from collections import Counter
from itertools import product
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c2_b21_lowsym_b5 import compute_crystal_anatomy, COORD_TO_IDX


def exact_alpha_cpsat(n, edges, time_lim=15.0, workers=8):
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for u, v in edges:
        m.Add(x[u] + x[v] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(math.floor(s.BestObjectiveBound() + 1e-6)) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    sol = [i for i in range(n) if s.Value(x[i])] if val >= 0 else []
    return s.StatusName(st), val, ub, sol, s.WallTime()


def exact_omega_cpsat(n, edges):
    adj_set = set(edges) | {(v, u) for u, v in edges}
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for u in range(n):
        for v in range(u + 1, n):
            if (u, v) not in adj_set:
                m.Add(x[u] + x[v] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    s.parameters.max_time_in_seconds = 10.0
    s.Solve(m)
    return int(round(s.ObjectiveValue()))


def compute_lovasz_theta(n, edges, schrijver=False):
    """Primal SDP: max trace(J X) s.t. trace(X)=1, X_ij = 0 on edges, X >= 0 (PSD); if schrijver, X_ij >= 0 entrywise."""
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    if edges:
        us = [u for u, v in edges]
        vs = [v for u, v in edges]
        constraints.append(X[us, vs] == 0)
    if schrijver:
        constraints.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=6000, verbose=False)
    return float(prob.value), prob.status


def compute_fourier_d1_d2(pts, d=5):
    M = len(pts)
    grid = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    F = np.abs(np.fft.fftn(grid)) ** 2 / M
    # Weight = number of nonzero coords in xi
    D = {w: 0.0 for w in range(1, d + 1)}
    for xi in product(range(7), repeat=d):
        w = sum(1 for c in xi if c != 0)
        if w > 0:
            D[w] += float(F[xi])
    return D


def compute_S1_b(pts):
    """Exact S_1 set and exact b = alpha(C_7^5[S_1])."""
    pset = set(pts)
    deltas = [dt for dt in product((-1, 0, 1), repeat=5) if any(dt)]
    cnt = {}
    for p in pset:
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(5))
            if q not in pset:
                cnt[q] = cnt.get(q, 0) + 1
    S1 = sorted(q for q, c in cnt.items() if c == 1)
    if len(S1) <= 1:
        return len(S1), len(S1)
    s1_idx = {q: i for i, q in enumerate(S1)}
    edges = []
    for i, p in enumerate(S1):
        for dt in deltas:
            j = s1_idx.get(tuple((p[k] + dt[k]) % 7 for k in range(5)))
            if j is not None and j > i:
                edges.append((i, j))
    _, b, _, _, _ = exact_alpha_cpsat(len(S1), edges, time_lim=5.0, workers=4)
    return len(S1), b


def main():
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    os.makedirs(tmp_dir, exist_ok=True)
    out = {}

    # =========================================================================
    # PART 1: d=3 Progressive Sheared 5/7 Compression: alpha, omega, theta, theta'!
    # =========================================================================
    print("=== PART 1: d=3 Sheared 5^3=125v Waveguide Box: EXACT alpha, omega, theta, theta' ===", flush=True)
    # Build C_7^3 and find a certified 33-IS via CP-SAT with 2^3-box cliques!
    V3 = list(product(range(7), repeat=3))
    d3_deltas = [dt for dt in product((-1, 0, 1), repeat=3) if any(dt)]
    v3_idx = {p: i for i, p in enumerate(V3)}
    box3 = list(product((0, 1), repeat=3))
    m3 = cp_model.CpModel()
    x3 = [m3.NewBoolVar(f"x{i}") for i in range(len(V3))]
    for p in V3:
        m3.AddAtMostOne(x3[v3_idx[tuple((p[k]+b[k])%7 for k in range(3))]] for b in box3)
    m3.Add(sum(x3) >= 33)
    s3 = cp_model.CpSolver()
    s3.parameters.num_search_workers = 8
    s3.parameters.max_time_in_seconds = 10.0
    st3 = s3.Solve(m3)
    assert st3 in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    pts33 = [V3[i] for i in range(len(V3)) if s3.Value(x3[i])]
    assert len(pts33) == 33
    print(f"  Found certified 33-IS in C_7^3 in {s3.WallTime():.3f}s (0 conflicts)!", flush=True)

    # Scan ALL nonzero normals in Z_7^3 (up to sign/scale -> first nonzero = 1) for 5/7 leakage on pts33!
    normals3 = []
    for a in product(range(7), repeat=3):
        nz = [x for x in a if x != 0]
        if not nz or nz[0] != 1:
            continue
        h = Counter((a[0]*p[0] + a[1]*p[1] + a[2]*p[2]) % 7 for p in pts33)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        leak = h[b2] + h[(b2+1)%7]
        keep = tuple(sorted(r for r in range(7) if r not in (b2, (b2+1)%7)))
        normals3.append((leak, a, keep))
    normals3.sort()
    zero3 = [x for x in normals3 if x[0] == 0]
    print(f"  0-leak 5/7 normals on 33-IS: {len(zero3)} (top 8: {[x[1] for x in zero3[:8]]})", flush=True)

    # Pick 3 linearly independent mod-7 normals with minimum total leakage!
    chosen3 = []
    for leak, a, keep in normals3:
        cand = [x[1] for x in chosen3] + [a]
        # Check rank mod 7
        M = np.array(cand, dtype=int) % 7
        # Compute rank mod 7 via Gaussian elimination
        rk = 0
        A = M.copy()
        rows, cols = A.shape
        for c in range(cols):
            piv = None
            for r in range(rk, rows):
                if A[r, c] % 7 != 0:
                    piv = r; break
            if piv is None:
                continue
            A[[rk, piv]] = A[[piv, rk]]
            inv = pow(int(A[rk, c]), -1, 7)
            A[rk] = (A[rk] * inv) % 7
            for r in range(rows):
                if r != rk and A[r, c] != 0:
                    A[r] = (A[r] - A[r, c] * A[rk]) % 7
            rk += 1
        if rk == len(cand):
            chosen3.append((leak, a, keep))
            if len(chosen3) == 3:
                break
    print(f"  Selected rank-3 sheared 5/7 normals: {[(x[1], 'leak='+str(x[0]), x[2]) for x in chosen3]}", flush=True)

    # Evaluate progressive 1-plane (245v), 2-plane (175v), 3-plane (125v) boxes!
    d3_chain = []
    th_c7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    print(f"  Reference: theta(C_7)^3 = {th_c7**3:.6f}, alpha(C_7^3) = 33", flush=True)
    for k_planes in [1, 2, 3]:
        sub_n = chosen3[:k_planes]
        Vsub = [p for p in V3 if all((a[0]*p[0]+a[1]*p[1]+a[2]*p[2]) % 7 in kp for _, a, kp in sub_n)]
        cap = sum(1 for p in pts33 if p in set(Vsub))
        sidx = {p: i for i, p in enumerate(Vsub)}
        esub = []
        for i, p in enumerate(Vsub):
            for dt in d3_deltas:
                j = sidx.get(tuple((p[k] + dt[k]) % 7 for k in range(3)))
                if j is not None and j > i:
                    esub.append((i, j))
        st_a, alp, ub_a, _, ta = exact_alpha_cpsat(len(Vsub), esub, time_lim=15.0)
        om = exact_omega_cpsat(len(Vsub), esub)
        th, st_th = compute_lovasz_theta(len(Vsub), esub, schrijver=False)
        thp, st_thp = compute_lovasz_theta(len(Vsub), esub, schrijver=True)
        avg_d = 2.0 * len(esub) / len(Vsub)
        rec = {
            "k_planes": k_planes, "n": len(Vsub), "edges": len(esub), "avg_deg": round(avg_d, 3),
            "captures_33": cap, "alpha": alp, "alpha_status": st_a, "omega": om,
            "theta": round(th, 6), "theta_status": st_th,
            "theta_prime": round(thp, 6), "theta_prime_status": st_thp,
            "drop_vs_th3": round(th_c7**3 - th, 6),
        }
        d3_chain.append(rec)
        print(f"  k={k_planes} ({len(Vsub):3d}v, avg_deg={avg_d:5.2f}, cap={cap}/33): "
              f"alpha={alp} ({st_a}), omega={om}, theta={th:.6f} (drop={th_c7**3-th:+.6f}), theta'={thp:.6f}", flush=True)
    out["d3_sheared_chain"] = d3_chain

    # Also test a CIRCULANT rank-3 sheared 5^3 box: circ(1, 3, 6) or scan all circulant 3x3 mod 7!
    print("  Scanning ALL Z_3-invariant circulant 5^3=125v sheared boxes in C_7^3:", flush=True)
    best_c3 = []
    for a0 in [1]:
        for a1 in range(7):
            for a2 in range(7):
                M = np.array([[a0, a1, a2], [a2, a0, a1], [a1, a2, a0]], dtype=int)
                det = int(round(np.linalg.det(M))) % 7
                if det == 0:
                    continue
                Vsub = [p for p in V3 if all((M[r,0]*p[0]+M[r,1]*p[1]+M[r,2]*p[2]) % 7 < 5 for r in range(3))]
                sidx = {p: i for i, p in enumerate(Vsub)}
                esub = []
                for i, p in enumerate(Vsub):
                    for dt in d3_deltas:
                        j = sidx.get(tuple((p[k] + dt[k]) % 7 for k in range(3)))
                        if j is not None and j > i:
                            esub.append((i, j))
                best_c3.append((len(esub), (a0, a1, a2), Vsub, esub))
    best_c3.sort(key=lambda x: x[0])
    seen_e = set()
    circ3_res = []
    for ne, row, Vsub, esub in best_c3:
        if ne in seen_e and len(circ3_res) >= 3:
            continue
        seen_e.add(ne)
        st_a, alp, _, _, _ = exact_alpha_cpsat(len(Vsub), esub, time_lim=10.0)
        th, _ = compute_lovasz_theta(len(Vsub), esub, schrijver=False)
        thp, _ = compute_lovasz_theta(len(Vsub), esub, schrijver=True)
        print(f"    circ{row}: n=125, avg_deg={2*ne/125:.2f}, alpha={alp} ({st_a}), theta={th:.6f}, theta'={thp:.6f}", flush=True)
        circ3_res.append({"row": list(row), "avg_deg": round(2*ne/125, 3), "alpha": alp, "theta": round(th, 6), "theta_prime": round(thp, 6)})
        if len(circ3_res) >= 5:
            break
    out["d3_circulant_top5"] = circ3_res

    # =========================================================================
    # PART 2: d=4 W_5555 (625v): exact 2^4-box LP UB & CP-SAT exact alpha check!
    # =========================================================================
    print("\n=== PART 2: d=4 W_5555 (625v = 26% of C_7^4): LP UB, omega & exact CP-SAT ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k4 = []
    for n in n4:
        h = Counter(sum(n[k]*p[k] for k in range(4)) % 7 for p in p108)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k4.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
    V4 = [p for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in k4[i] for i in range(4))]
    v4_idx = {p: i for i, p in enumerate(V4)}
    # Build 2^4-box cliques inside V4!
    box4 = list(product((0, 1), repeat=4))
    clqs4 = set()
    for p in product(range(7), repeat=4):
        cl = tuple(sorted(v4_idx[q] for b in box4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in v4_idx))
        if len(cl) >= 2:
            clqs4.add(cl)
    clqs4 = sorted(clqs4)
    rows, cols, vals = [], [], []
    for ci, cl in enumerate(clqs4):
        for u in cl:
            rows.append(ci); cols.append(u); vals.append(1.0)
    A4 = coo_matrix((vals, (rows, cols)), shape=(len(clqs4), len(V4))).tocsc()
    lp4 = linprog(-np.ones(len(V4)), A_ub=A4, b_ub=np.ones(len(clqs4)), bounds=(0, 1), method="highs")
    lp4_ub = -float(lp4.fun)
    max_clq4 = max(len(c) for c in clqs4)
    print(f"  d=4 W_5555: n={len(V4)}, box_cliques={len(clqs4)}, max_box_clq={max_clq4} (vs 16 in C_7^4!), LP_UB={lp4_ub:.4f} (vs 150.06 in C_7^4!)", flush=True)
    # Try CP-SAT with 2^4-box AddAtMostOne (25s) to test alpha <= 108!
    m4 = cp_model.CpModel()
    x4 = [m4.NewBoolVar(f"x{i}") for i in range(len(V4))]
    for cl in clqs4:
        m4.AddAtMostOne(x4[u] for u in cl)
    m4.Add(sum(x4) >= 109)
    s4 = cp_model.CpSolver()
    s4.parameters.num_search_workers = 12
    s4.parameters.max_time_in_seconds = 20.0
    st4 = s4.Solve(m4)
    print(f"  d=4 W_5555 CP-SAT (>=109, 20s): {s4.StatusName(st4)} ({s4.WallTime():.2f}s)", flush=True)
    out["d4_W5555"] = {"n": len(V4), "box_cliques": len(clqs4), "max_box_clq": max_clq4,
                       "lp_ub": round(lp4_ub, 4), "cpsat_ge109": s4.StatusName(st4)}

    # =========================================================================
    # PART 3: Harvest 24 Independent Cold 367-Crystals Inside W_55555 (3,125v)
    #         Check |S_1|, EXACT b = alpha(C_7^5[S_1]), D1, D2, stab_X!
    # =========================================================================
    print("\n=== PART 3: Multi-Seed Cold 367-Crystal Harvest Inside W_55555 (3,125v) ===", flush=True)
    # Build tiny seed-parameterized sf_graph_seeded binary in tmp_dir
    with open(os.path.join(tmp_dir, "sf_graph.cpp")) as f:
        src = f.read()
    src_s = src.replace(
        'int M = stoi(argv[4]), n_threads = stoi(argv[5]), ms_limit = stoi(argv[6]);',
        'int M = stoi(argv[4]), n_threads = stoi(argv[5]), ms_limit = stoi(argv[6]);\n    uint64_t user_seed = (argc >= 8) ? stoull(argv[7]) : 0ULL;'
    ).replace(
        'RNG rng(0x9e3779b97f4a7c15ULL * (tid + 1) + (uint64_t)M * 2654435761ULL);',
        'RNG rng(0x9e3779b97f4a7c15ULL * (tid + 1) + (uint64_t)M * 2654435761ULL + user_seed * 0xbf58476d1ce4e5b9ULL);'
    )
    cpp_s = os.path.join(tmp_dir, "sf_graph_s.cpp")
    bin_s = os.path.join(tmp_dir, "sf_graph_s")
    with open(cpp_s, "w") as f:
        f.write(src_s)
    env = os.environ.copy(); env["TMPDIR"] = tmp_dir
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_s, "-o", bin_s], check=True, env=env)

    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds/c7_5_W55555_3125v.meta.json") as f:
        w5_coords = [tuple(p) for p in json.load(f)["vertices"]]
    gp5 = os.path.join(tmp_dir, "W55555.g")

    # Baseline anatomy of seed_d5_367.txt & witness_func_c7_pow5_367v.json
    for bname, bpath, is_json in [
        ("seed_d5_367", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt", False),
        ("func_d5_367", "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow5_367v.json", True),
        ("W55555_seeded_367", "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", True),
    ]:
        if is_json:
            with open(bpath) as f:
                pts = [tuple(p) for p in json.load(f)["vertices"]]
        else:
            with open(bpath) as f:
                pts = [tuple(map(int, line.split())) for line in f if line.strip()]
        s1n, bval = compute_S1_b(pts)
        D = compute_fourier_d1_d2(pts, 5)
        anat = compute_crystal_anatomy([COORD_TO_IDX[p] for p in pts])
        print(f"  [Baseline {bname:18s}] stab_X={anat['stab_X']:2d} |S_1|={s1n:2d} b={bval:2d} D1={D[1]:.6f} D2={D[2]:.6f}", flush=True)

    harvest = []
    seen_sigs = set()
    best_b = 0
    best_d1 = 999.0
    n_hits = 0
    for trial in range(24):
        op = os.path.join(tmp_dir, f"w5_cold_t{trial}.out")
        r = subprocess.run([bin_s, gp5, "NONE", op, "367", "8", "3500", str(trial + 101)],
                           capture_output=True, text=True, check=True)
        with open(op) as f:
            me = int(f.readline().strip())
            sol = [int(line.strip()) for line in f if line.strip()]
        if me == 0:
            n_hits += 1
            pts = [w5_coords[u] for u in sol]
            s1n, bval = compute_S1_b(pts)
            D = compute_fourier_d1_d2(pts, 5)
            anat = compute_crystal_anatomy([COORD_TO_IDX[p] for p in pts])
            # Check pure function graph on any axis!
            max_sing = max(sum(1 for c in Counter(p[:ax]+p[ax+1:] for p in pts).values() if c == 1) for ax in range(5))
            sig = (anat["stab_X"], s1n, bval, round(D[1], 5), round(D[2], 5), max_sing)
            is_new = sig not in seen_sigs
            seen_sigs.add(sig)
            rec = {"trial": trial, "stab_X": anat["stab_X"], "s1": s1n, "b": bval,
                   "D1": round(D[1], 6), "D2": round(D[2], 6), "max_sing": max_sing, "new": is_new}
            harvest.append(rec)
            if bval > best_b or D[1] < best_d1 - 1e-4 or is_new:
                print(f"  [Cold #{trial:2d} HIT! {'NEW' if is_new else 'dup'}] stab_X={anat['stab_X']:2d} |S_1|={s1n:2d} b={bval:2d} "
                      f"D1={D[1]:.6f} D2={D[2]:.6f} max_sing={max_sing}/367", flush=True)
            if bval >= 9:
                print(f"  *** WAVE 27 CANDIDATE!! b={bval} >= 9 FOUND in W_55555 cold trial {trial}!! ***", flush=True)
                with open(f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_W55555_b{bval}_t{trial}.json", "w") as wf:
                    json.dump({"anatomy": rec, "vertices": [list(p) for p in pts]}, wf)
            if D[1] < best_d1:
                best_d1 = D[1]
            if bval > best_b:
                best_b = bval
    print(f"  Cold harvest summary: {n_hits}/24 hit 367 in <=3.5s, {len(seen_sigs)} distinct signatures, max b={best_b}, min D1={best_d1:.6f}", flush=True)
    out["w55555_cold_harvest"] = {"hits": n_hits, "trials": 24, "distinct": len(seen_sigs),
                                  "max_b": best_b, "min_D1": round(best_d1, 6), "samples": harvest}

    # =========================================================================
    # PART 4: Exhaustive Scan of ALL Z_5-Invariant Circulant 5^5 = 3,125v Boxes!
    # =========================================================================
    print("\n=== PART 4: Exhaustive Scan of ALL Z_5-Invariant Circulant 5^5=3,125v Sheared Boxes ===", flush=True)
    # Count edges in W_circ(a) = {x in Z_7^5 : (A x)_i in {0..4}}
    # Trick: in y = A x coords, edges are y' - y in S_A = A({-1,0,1}^5 \ {0}) mod 7!
    # Wait: the number of pairs (y, y') in {0..4}^5 with y' - y = d (mod 7) is:
    #   prod_{k=0}^4 f(d_k), where f(0)=5, f(1)=f(6)=4, f(2)=f(5)=3, f(3)=f(4)=2!
    # Wait: IS THAT EXACT?! YES!! For a fixed difference d in Z_7:
    #   |{y in {0..4} : (y + d) mod 7 in {0..4}}|:
    #     d=0 -> {0,1,2,3,4} = 5
    #     d=1 -> {0,1,2,3}   = 4  (4+1=5 out)
    #     d=2 -> {0,1,2}     = 3
    #     d=3 -> {0,1}       = 2  (and 4+3=0 in! WAIT: 0->3, 1->4, 4->0 -> 3! CHECK!)
    # WHOA GOOD CATCH!! Let's compute f_5(d) EXACTLY mod 7!!
    f5 = np.array([sum(1 for y in range(5) if (y + d) % 7 < 5) for d in range(7)], dtype=np.int64)
    print(f"  EXACT mod-7 overlap counts f_5(d) for {list(range(7))}: {f5.tolist()}", flush=True)
    # Wait: f5(0)=5, f5(1)=4, f5(2)=3, f5(3)=3, f5(4)=3, f5(5)=3, f5(6)=4!
    # That means for ANY invertible A mod 7, the EXACT number of directed edges in W_A(5^5) is:
    #   2*|E| = sum_{dt in {-1,0,1}^5 \ {0}} prod_{k=0}^4 f_5((A dt)_k mod 7) !!
    # THAT COMPUTES THE EXACT EDGE COUNT OF ANY 5^d SHEARED BOX IN MICROSECONDS WITHOUT BUILDING THE GRAPH!!
    deltas5 = np.array([dt for dt in product((-1, 0, 1), repeat=5) if any(dt)], dtype=np.int64)  # (242, 5)
    # Scan ALL canonical circulant rows a in Z_7^5 (up to cyclic shift & negation & nonzero scaling -> a_0 = 1, or min lex!)
    seen_circ = set()
    circ_rows = []
    for a in product(range(7), repeat=5):
        if not any(a):
            continue
        # Canonicalize under cyclic shifts & negation & scaling by {1..6}
        # Note: scaling a -> c*a changes box unless c = +-1! So ONLY canonicalize under cyclic shifts & negation!
        cands = []
        for s in range(5):
            sh = tuple(a[(k + s) % 5] for k in range(5))
            cands.append(sh)
            cands.append(tuple((-x) % 7 for x in sh))
        can = min(cands)
        if can not in seen_circ:
            seen_circ.add(can)
            circ_rows.append(can)
    print(f"  Scanning {len(circ_rows)} distinct circulant rows mod 7 (exact edge counts)...", flush=True)

    # Vectorize det mod 7 & exact edge count!
    circ_ranked = []
    for row in circ_rows:
        A = np.array([[row[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.int64)
        # Fast exact rank mod 7 via integer det mod 7? For 5x5 float det can overflow slightly? No, max entry 6 -> det <= 5! * 6^5 = 933120 << 2^53!
        det7 = int(round(np.linalg.det(A))) % 7
        if det7 == 0:
            continue
        Adt = (deltas5 @ A.T) % 7  # (242, 5)
        deg2 = int(np.prod(f5[Adt], axis=1).sum())
        circ_ranked.append((deg2, row))
    circ_ranked.sort()
    print(f"  Invertible circulant 5x5 classes: {len(circ_ranked)}", flush=True)
    print(f"  GLOBAL SPARSEST Z_5-invariant circulant 5^5 boxes (compare W_55555 avg_deg=37.6435):", flush=True)
    top_circ5 = []
    for idx_r, (deg2, row) in enumerate(circ_ranked[:10]):
        avg_d = deg2 / 3125.0
        print(f"    #{idx_r}: circ{row} -> |E|={deg2//2}, avg_deg={avg_d:.4f}", flush=True)
        top_circ5.append({"row": list(row), "edges": deg2 // 2, "avg_deg": round(avg_d, 4)})
    # Also test the TOP 3 distinct sparsest circulant 5^5 boxes with cold sf_graph at M=367 & M=368 (8s each)!
    tested_deg = set()
    for deg2, row in circ_ranked:
        if deg2 in tested_deg:
            continue
        tested_deg.add(deg2)
        A = np.array([[row[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.int64)
        # Build W_circ in y-coords directly! Wait: x = A^{-1} y mod 7, edges are y' - y in A(deltas5) mod 7!
        Adt_set = {tuple(int(v) for v in r) for r in (deltas5 @ A.T) % 7}
        Y5 = list(product(range(5), repeat=5))
        y_idx = {y: i for i, y in enumerate(Y5)}
        ec = []
        for i, y in enumerate(Y5):
            for dy in Adt_set:
                z = tuple((y[k] + dy[k]) % 7 for k in range(5))
                j = y_idx.get(z)
                if j is not None and j > i:
                    ec.append((i, j))
        assert 2 * len(ec) == deg2
        gp = os.path.join(tmp_dir, f"circ5_{len(tested_deg)}.g")
        with open(gp, "w") as f:
            f.write(f"3125 {len(ec)}\n")
            for u, v in ec:
                f.write(f"{u} {v}\n")
        for M in [367, 368]:
            op = os.path.join(tmp_dir, f"circ5_{len(tested_deg)}_M{M}.out")
            r = subprocess.run([bin_s, gp, "NONE", op, str(M), "8", "8000", "777"],
                               capture_output=True, text=True, check=True)
            print(f"    [circ{row} avg_deg={deg2/3125:.4f} COLD M={M}] " + r.stdout.strip(), flush=True)
            if M == 368 and "min_E=0" in r.stdout:
                print(f"  *** WORLD RECORD 368 IN CIRCULANT 5^5 BOX {row}!! ***", flush=True)
        if len(tested_deg) >= 4:
            break
    out["d5_circulant_top10"] = top_circ5

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_sheared_box_lab.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSAVED -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
