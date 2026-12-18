#!/usr/bin/env python3
"""
Stage 24 Direct Strike 4: High-Symmetry Pure-Permutation Chiral Quotients C_7^d / G (d = 6, 7, 8).
Tests A_5, PGL(2,5), F_18, Z_3 x Z_2 (d=6); F_21, AGL(1,7), PSL(2,7) (d=7);
AGL(3,2), PGL(2,7), PSL(2,7), AGammaL(1,8), ASL(1,8) (d=8) — ZERO -I sign flips!
Checks survival fraction, greedy clique-cover LP UB, OR-Tools CP-SAT (when feasible),
32-thread weighted tabu, and independently expands & verifies any record witness in C_7^d.
"""
import json
import math
import os
import struct
import subprocess
import sys
import time
from collections import deque

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
import scipy.sparse as sp

SCR = "/home/callard/.gemini/antigravity-cli/brain/7e1df843-bb45-4a20-a790-66d50292dfd9/scratch"
W26_LB = 3.258840066218353
RECORDS = {6: 1109, 7: 3686, 8: 12143}
W26_TARGET = {6: 1198, 7: 3905, 8: 12724}


def generate_group(d, gens):
    id_p = tuple(range(d))
    seen = {id_p}
    q = deque([id_p])
    while q:
        cur = q.popleft()
        for g in gens:
            nxt = tuple(g[cur[j]] for j in range(d))
            if nxt not in seen:
                seen.add(nxt)
                q.append(nxt)
    return sorted(seen)


def build_groups():
    groups = []

    # d = 6
    # A_5 = PSL(2, 5) on {0..4, 5=inf}: x->x+1 mod 5, x->-1/x mod 5
    inv5 = {1: 1, 2: 3, 3: 2, 4: 4}
    g_p1 = (1, 2, 3, 4, 0, 5)
    g_neg_inv = tuple(5 if x == 0 else (0 if x == 5 else (-inv5[x]) % 5) for x in range(6))
    g_mul2 = (0, 2, 4, 1, 3, 5)
    A5 = generate_group(6, [g_p1, g_neg_inv])
    assert len(A5) == 60
    PGL25 = generate_group(6, [g_p1, g_neg_inv, g_mul2])
    assert len(PGL25) == 120
    F18 = generate_group(6, [(1, 2, 0, 3, 4, 5), (0, 1, 2, 4, 5, 3), (3, 4, 5, 0, 1, 2)])
    assert len(F18) == 18
    # Note Z_6 cyclic and Z_3 x Z_2 non-transitive (2+2+2 / 3+2+1)
    Z6 = generate_group(6, [(1, 2, 3, 4, 5, 0)])
    assert len(Z6) == 6
    S3_wr_Z2 = generate_group(6, [(1, 2, 0, 3, 4, 5), (1, 0, 2, 3, 4, 5), (3, 4, 5, 0, 1, 2)])
    assert len(S3_wr_Z2) == 72

    groups.extend([
        (6, "Z6", Z6),
        (6, "F18", F18),
        (6, "A5", A5),
        (6, "S3_wr_Z2", S3_wr_Z2),
        (6, "PGL2_5_S5", PGL25),
    ])

    # d = 7
    # F_21 = Z_7 x| Z_3
    g_add1 = tuple((x + 1) % 7 for x in range(7))
    g_mul2_7 = tuple((2 * x) % 7 for x in range(7))
    g_mul3_7 = tuple((3 * x) % 7 for x in range(7))
    g_fano_inv = (0, 2, 1, 6, 4, 5, 3)  # (1 2)(3 6) preserves Fano lines {0,1,3}+c
    F21 = generate_group(7, [g_add1, g_mul2_7])
    assert len(F21) == 21
    AGL17 = generate_group(7, [g_add1, g_mul3_7])
    assert len(AGL17) == 42
    PSL27_d7 = generate_group(7, [g_add1, g_fano_inv])
    assert len(PSL27_d7) == 168

    groups.extend([
        (7, "F21_odd", F21),
        (7, "AGL1_7", AGL17),
        (7, "PSL2_7_Fano", PSL27_d7),
    ])

    # d = 8
    # AGL(3, 2) on F_2^3 = {0..7}
    g_t1 = tuple(x ^ 1 for x in range(8))
    g_t2 = tuple(x ^ 2 for x in range(8))
    g_t4 = tuple(x ^ 4 for x in range(8))
    g_gl1 = tuple(((x & 1) ^ ((x >> 1) & 1)) | (x & 6) for x in range(8))  # bit0 ^= bit1
    g_gl2 = tuple(((x & 4) | ((x & 1) << 1) | ((x & 2) >> 1)) for x in range(8))  # swap bits 0,1
    g_gl3 = tuple(((x & 1) | ((x & 2) << 1) | ((x & 4) >> 1)) for x in range(8))  # swap bits 1,2
    AGL32 = generate_group(8, [g_t1, g_t2, g_t4, g_gl1, g_gl2, g_gl3])
    assert len(AGL32) == 1344

    # PSL(2, 7) and PGL(2, 7) on P^1(F_7) = {0..6, 7=inf}
    inv7 = {1: 1, 2: 4, 3: 5, 4: 2, 5: 3, 6: 6}
    g8_p1 = tuple((x + 1) % 7 if x < 7 else 7 for x in range(8))
    g8_m2 = tuple((2 * x) % 7 if x < 7 else 7 for x in range(8))
    g8_m3 = tuple((3 * x) % 7 if x < 7 else 7 for x in range(8))
    g8_neginv = tuple(7 if x == 0 else (0 if x == 7 else (-inv7[x]) % 7) for x in range(8))
    PSL27_d8 = generate_group(8, [g8_p1, g8_m2, g8_neginv])
    assert len(PSL27_d8) == 168
    PGL27_d8 = generate_group(8, [g8_p1, g8_m3, g8_neginv])
    assert len(PGL27_d8) == 336

    # ASL(1, 8) and AGammaL(1, 8) on F_8 = F_2[t]/(t^3+t+1), basis {1, t, t^2} -> ints 0..7
    def gf8_mul(a, b):
        res = 0
        for _ in range(3):
            if b & 1:
                res ^= a
            hi = a & 4
            a = (a << 1) & 7
            if hi:
                a ^= 3  # t^3 = t + 1 (0b011)
            b >>= 1
        return res

    g_f8_add1 = tuple(x ^ 1 for x in range(8))
    g_f8_addt = tuple(x ^ 2 for x in range(8))
    g_f8_addt2 = tuple(x ^ 4 for x in range(8))
    g_f8_mul_t = tuple(gf8_mul(x, 2) for x in range(8))
    g_f8_frob = tuple(gf8_mul(x, x) for x in range(8))
    ASL18 = generate_group(8, [g_f8_add1, g_f8_addt, g_f8_addt2, g_f8_mul_t])
    assert len(ASL18) == 56
    AGamL18 = generate_group(8, [g_f8_add1, g_f8_addt, g_f8_addt2, g_f8_mul_t, g_f8_frob])
    assert len(AGamL18) == 168

    groups.extend([
        (8, "AGL3_2", AGL32),
        (8, "PGL2_7", PGL27_d8),
        (8, "PSL2_7", PSL27_d8),
        (8, "AGamL1_8", AGamL18),
        (8, "ASL1_8", ASL18),
    ])
    return groups


def read_bin_graph(path):
    data = open(path, "rb").read()
    off = 0
    n = struct.unpack_from("<i", data, off)[0]; off += 4
    w = np.frombuffer(data, dtype=np.int32, count=n, offset=off).copy(); off += 4 * n
    reps = np.frombuffer(data, dtype=np.int32, count=n, offset=off).copy(); off += 4 * n
    adj = []
    for _ in range(n):
        deg = struct.unpack_from("<i", data, off)[0]; off += 4
        nbrs = np.frombuffer(data, dtype=np.int32, count=deg, offset=off).copy(); off += 4 * deg
        adj.append(nbrs)
    return n, w, reps, adj


def fast_clique_lp_ub(n, w, adj):
    """Build greedy maximal-clique cover (covering every edge + extra random cliques) and solve weighted LP."""
    # Find ~3*n maximal cliques quickly to tighten LP!
    cliques = []
    adj_sets = [set(nb.tolist()) for nb in adj]
    edge_covered = set()
    order = np.argsort(-w)
    # 1. Cover every edge (at least up to 60k edges; if huge edges, sample)
    rng = np.random.default_rng(7)
    for u in order:
        for v in adj[u]:
            if u < v and (u, v) not in edge_covered:
                common = list(adj_sets[u] & adj_sets[v])
                common.sort(key=lambda x: -w[x])
                clq = [int(u), int(v)]
                for c in common:
                    if all(c in adj_sets[x] for x in clq):
                        clq.append(int(c))
                for i in range(len(clq)):
                    for j in range(i + 1, len(clq)):
                        a, b = clq[i], clq[j]
                        if a > b: a, b = b, a
                        edge_covered.add((a, b))
                cliques.append(clq)
                if len(cliques) > 80000:
                    break
        if len(cliques) > 80000:
            break
    # Note: make sure EVERY remaining uncovered edge is still covered via 2-clique if needed,
    # Wait: if > 80k cliques we might miss edges, only run LP if <= 100k cliques cleanly!
    # Check remaining edges:
    for u in range(n):
        for v in adj[u]:
            if u < v and (u, v) not in edge_covered:
                cliques.append([int(u), int(v)])

    rows, cols, vals = [], [], []
    for ci, clq in enumerate(cliques):
        for v in clq:
            rows.append(ci); cols.append(v); vals.append(1.0)
    A_ub = sp.csr_matrix((vals, (rows, cols)), shape=(len(cliques), n))
    b_ub = np.ones(len(cliques), dtype=np.float64)
    res = linprog(-w.astype(np.float64), A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
    if res.success:
        return float(-res.fun), cliques
    return None, cliques


def solve_cpsat_exact(n, w, adj, cliques, time_limit=20.0):
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    # Add large cliques (>2) and remaining 2-cliques cleanly
    added_edges = set()
    for clq in cliques:
        if len(clq) >= 3:
            model.Add(sum(x[v] for v in clq) <= 1)
            for i in range(len(clq)):
                for j in range(i + 1, len(clq)):
                    a, b = clq[i], clq[j]
                    if a > b: a, b = b, a
                    added_edges.add((a, b))
    for u in range(n):
        for v in adj[u]:
            if u < v and (int(u), int(v)) not in added_edges:
                model.Add(x[int(u)] + x[int(v)] <= 1)
    model.Maximize(sum(int(w[i]) * x[i] for i in range(n)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 16
    st = solver.Solve(model)
    sname = solver.StatusName(st)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sel = [i for i in range(n) if solver.Value(x[i]) == 1]
        return int(round(solver.ObjectiveValue())), int(round(solver.BestObjectiveBound())), sname, sel
    return None, None, sname, []


def verify_expanded_witness(d, reps, perms):
    """Independently expand orbit reps under permutation group into Z_7^d & verify 0 dup, 0 edges!"""
    def dec(v):
        res = [0] * d
        x = v
        for j in range(d - 1, -1, -1):
            res[j] = x % 7
            x //= 7
        return tuple(res)

    verts = set()
    for rv in reps:
        vc = dec(int(rv))
        for p in perms:
            verts.add(tuple(vc[p[j]] for j in range(d)))
    P = np.array(sorted(verts), dtype=np.int8)
    for i in range(len(P)):
        diff = (P - P[i]) % 7
        adj = np.all((diff <= 1) | (diff == 6), axis=1)
        adj[i] = False
        assert not np.any(adj), f"Edge found at vertex {i}!"
    return len(P)


def main():
    os.makedirs(SCR, exist_ok=True)
    bin_path = os.path.join(SCR, "strike4_quot")
    print("=== STRIKE 4: COMPILING QUOTIENT FORGE TO SCRATCH ===", flush=True)
    subprocess.run([
        "g++", "-O3", "-march=native", "-std=c++17", "-fopenmp",
        "/home/callard/shannon/research/03_charter_probes/stage24_direct/strike4_chiral_quotients.cpp",
        "-o", bin_path
    ], check=True)

    groups = build_groups()
    out_rows = []
    t_all = time.time()
    try:
        for d, gname, perms in groups:
            grp_file = os.path.join(SCR, f"grp_{d}_{gname}.txt")
            out_pref = os.path.join(SCR, f"out_{d}_{gname}")
            with open(grp_file, "w") as f:
                for p in perms:
                    f.write(" ".join(map(str, p)) + "\n")
            export_flag = 1  # export if n_indep <= 20000 (checked inside C++)
            subprocess.run([bin_path, str(d), grp_file, out_pref, "1", str(export_flag)], check=True)
            meta = json.load(open(out_pref + "_meta.json"))
            n_indep = meta["n_indep_orbits"]
            tabu_w = meta["tabu_best_W"]
            rec = RECORDS[d]
            w26_t = W26_TARGET[d]

            lp_ub = None
            cpsat_val = None
            cpsat_ub = None
            cpsat_st = "SKIPPED"
            gbin = out_pref + "_graph.bin"
            best_reps = meta["best_reps"]
            if os.path.exists(gbin) and n_indep <= 8000 and meta["total_edges"] <= 60000:
                n, w, reps, adj = read_bin_graph(gbin)
                lp_ub, cliques = fast_clique_lp_ub(n, w, adj)
                # Solve CP-SAT if small or promising!
                if n <= 5000 and (lp_ub is None or lp_ub >= rec + 1):
                    val, ub, st, sel = solve_cpsat_exact(n, w, adj, cliques, time_limit=20.0)
                    cpsat_val, cpsat_ub, cpsat_st = val, ub, st
                    if val is not None and val > tabu_w:
                        best_reps = [int(reps[i]) for i in sel]

            best_lb = max(tabu_w, cpsat_val or 0)
            verified_sz = verify_expanded_witness(d, best_reps, perms)
            assert verified_sz == best_lb, f"Mismatch verified={verified_sz} vs best_lb={best_lb}"

            row = {
                "d": d, "group": gname, "order": len(perms),
                "n_total_orbs": meta["n_total_orbits"], "n_indep_orbs": n_indep,
                "survival_frac": round(meta["survival_frac"], 4),
                "avg_deg": round(meta["avg_deg"], 2),
                "lp_clique_ub": round(lp_ub, 2) if lp_ub is not None else None,
                "tabu_W": tabu_w,
                "cpsat_val": cpsat_val, "cpsat_ub": cpsat_ub, "cpsat_st": cpsat_st,
                "verified_W": verified_sz,
                "rate": round(verified_sz ** (1.0 / d), 7),
                "beats_record": verified_sz > rec,
                "beats_w26_rate": verified_sz >= w26_t,
                "sec": round(meta["elapsed_sec"], 2),
            }
            out_rows.append(row)
            print(
                f"  [d={d} {gname:11s} |G|={len(perms):4d}] indep={n_indep:6d} ({row['survival_frac']*100:5.1f}%) "
                f"deg={row['avg_deg']:6.1f} LP_ub={str(row['lp_clique_ub']):>8s} | tabu={tabu_w:5d} "
                f"cpsat={str(cpsat_val):>5s}({cpsat_st[:3]}) -> VERIFIED={verified_sz:5d} "
                f"(rec={rec}, beat={row['beats_record']}, W26+={row['beats_w26_rate']}) [{row['sec']}s]",
                flush=True,
            )
            # Clean scratch graph files immediately
            for p in (grp_file, out_pref + "_meta.json", gbin):
                if os.path.exists(p):
                    os.remove(p)
    finally:
        if os.path.exists(bin_path):
            os.remove(bin_path)

    out_path = "/home/callard/shannon/research/03_charter_probes/stage24_direct/strike4_out.json"
    with open(out_path, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t_all, 2), "rows": out_rows}, f, indent=2)
    print(f"\n=== STRIKE 4 DONE in {time.time()-t_all:.2f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
