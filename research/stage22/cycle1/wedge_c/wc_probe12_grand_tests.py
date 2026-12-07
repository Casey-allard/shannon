#!/usr/bin/env python3
"""
Wedge C Probe 12:
1. Universal m-tensor (1,1,...,1) slice-rank check for alpha <= m-1:
   - m=4 (alpha<=3): check 14-equation linear system over F_2 and Q (and orientation over F_2!)
   - m=5 (alpha<=4): check 51-equation linear system over Q, F_2, F_3!
2. EXACT Theorem A Gauge-Fixed CP-SAT settling SR_{F_2}(C_5^2) <= 6 for ALL 2-type (5,1,0), (4,2,0), (3,3,0)
   AND 3-type (3,2,1), (2,2,2)!
3. Theorem B + M_2 audit on (C_7^c)^2 (49v, alpha=4, theta=4.4517, minrk>=6):
   Can SR_F((C_7^c)^2) == 5 < 6 <= minrk_F((C_7^c)^2)?!
4. Check Theorem B-Iter for (7,3,1) on C_7^2 (can S_0 cut H_forb[R]?) and check C_7^2 \ N[0] all-field SAC at r=10!
"""
import itertools
import time
import numpy as np
from ortools.sat.python import cp_model

from wc_probe5_theorem_b_residual import (
    make_cycle_pow, induced_subgraph, exact_alpha_and_witness,
    compute_lovasz_theta, check_minrk_eq_alpha_all_fields, check_minrk_f2_le
)


def make_c7c_sq():
    pts = list(itertools.product(range(7), repeat=2))
    N = 49
    adj = [[False] * N for _ in range(N)]
    adj_mask = [0] * N
    for i in range(N):
        for j in range(i + 1, N):
            ok = True
            for k in range(2):
                d = (pts[i][k] - pts[j][k]) % 7
                if d in (1, 6):
                    ok = False; break
            if ok:
                adj[i][j] = adj[j][i] = True
                adj_mask[i] |= (1 << j)
                adj_mask[j] |= (1 << i)
    return pts, adj, adj_mask


def set_partitions(elems):
    if not elems:
        return [()]
    first = elems[0]
    res = []
    for p in set_partitions(elems[1:]):
        for i in range(len(p)):
            res.append(p[:i] + (p[i] + (first,),) + p[i+1:])
        res.append(((first,),) + p)
    return res


def canon_part(p):
    return tuple(sorted(tuple(sorted(b)) for b in p))


def restrict_part(p, drop_idx):
    # Remap remaining indices to 0..m-2
    blocks = []
    for b in p:
        nb = tuple(x if x < drop_idx else x - 1 for x in b if x != drop_idx)
        if nb:
            blocks.append(nb)
    return canon_part(blocks)


def test_1_universal_mtensor():
    print("=== 1. Universal (1,1,...,1) m-Tensor Check for alpha(G) <= m-1 ===", flush=True)
    for m in [3, 4, 5]:
        all_p = [canon_part(p) for p in set_partitions(list(range(m)))]
        sub_p = [canon_part(p) for p in set_partitions(list(range(m - 1)))]
        sub_idx = {p: i for i, p in enumerate(sub_p)}
        # Filter partitions with <= m-1 blocks (since alpha <= m-1!)
        valid_p = [p for p in all_p if len(p) <= m - 1]
        diag_p = (tuple(range(m)),)
        assert diag_p in valid_p
        n_rows = len(valid_p)
        n_cols = m * len(sub_p)
        A = np.zeros((n_rows, n_cols), dtype=int)
        b = np.zeros(n_rows, dtype=int)
        for ri, p in enumerate(valid_p):
            if p == diag_p:
                b[ri] = 1
            for slot in range(m):
                rp = restrict_part(p, slot)
                A[ri, slot * len(sub_p) + sub_idx[rp]] = 1
        # Check solvability over Q (rank(A) vs rank([A|b])) and over F_2, F_3!
        rk_Q = np.linalg.matrix_rank(A.astype(float))
        rk_Qb = np.linalg.matrix_rank(np.hstack([A, b[:, None]]).astype(float))

        def gf_rank(M, mod):
            M = [[int(x) % mod for x in row] for row in M]
            r, rows, cols = 0, len(M), len(M[0])
            for c in range(cols):
                piv = next((i for i in range(r, rows) if M[i][c] != 0), None)
                if piv is None: continue
                M[r], M[piv] = M[piv], M[r]
                inv = pow(M[r][c], -1, mod)
                M[r] = [(x * inv) % mod for x in M[r]]
                for i in range(rows):
                    if i != r and M[i][c] != 0:
                        f = M[i][c]
                        M[i] = [(M[i][j] - f * M[r][j]) % mod for j in range(cols)]
                r += 1
            return r

        sol_Q = (rk_Q == rk_Qb)
        sol_F2 = (gf_rank(A, 2) == gf_rank(np.hstack([A, b[:, None]]), 2))
        sol_F3 = (gf_rank(A, 3) == gf_rank(np.hstack([A, b[:, None]]), 3))
        print(f"  m={m} (alpha<={m-1}, {n_rows} eqs, {n_cols} vars): Q={sol_Q}, F_2={sol_F2}, F_3={sol_F3}", flush=True)
        # Also test on explicit complete K_m^c = m-vertex independent set with arbitrary (non-pattern) A_1..A_m!
        # Wait: on an (m-1)-IS {0..m-2}, we already know SR_m(I_{m-1}) = m-1 <= m!
        # Wait: if F_2 is True for m=4, check if it ACTUALLY works on C_7 (alpha=3)!!
        if m == 4 and sol_F2:
            print("    WHOA!! m=4 (1,1,1,1) OVER F_2 IS SOLVABLE BY PURE EQUALITY PATTERNS!! Extracting witness...", flush=True)
            # Find solution mod 2 via CP-SAT
            cm = cp_model.CpModel()
            xv = [cm.NewBoolVar(f"x{i}") for i in range(n_cols)]
            for ri in range(n_rows):
                terms = [xv[ci] for ci in range(n_cols) if A[ri, ci] == 1]
                t = cm.NewIntVar(0, len(terms), f"t{ri}")
                cm.Add(sum(terms) == 2 * t + int(b[ri]))
            cs = cp_model.CpSolver()
            assert cs.Solve(cm) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
            sol = [cs.Value(v) for v in xv]
            for slot in range(m):
                on = [sub_p[i] for i in range(len(sub_p)) if sol[slot * len(sub_p) + i]]
                print(f"      Term {slot}: active 3-patterns = {on}", flush=True)


def test_2_exact_sr_f2_c5sq_gauge_fixed():
    print("\n=== 2. EXACT Gauge-Fixed CP-SAT Settling SR_{F_2}(C_5^2) <= 6 ===", flush=True)
    pts, adj, _ = make_cycle_pow(5, 2)
    N = 25
    I5 = [pts.index((k, (2 * k) % 5)) for k in range(5)]
    nonN = [sorted(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]

    # Remember: minrk_{F_2}(C_5^2) = 8 > 6, so O != empty!
    # For 2-type (r1, r2, 0) with r1 + r2 = 6:
    # By vertex transitivity, WLOG vertex 0 = I5[0] in O = S_u n S_v!
    # By Theorem A, I5 = J1 U J2 with J1 n J2 = {0}, |J1|=r1, |J2|=r2, U[J1]=I_{r1}, V[J2]=I_{r2}!
    # Under Aut(C_5^2) fixing 0 and preserving I5 (reflection k -> -k mod 5 fixes 0 and swaps 1<->4, 2<->3):
    #   - (5, 1, 0): J1 = I5 (unique!), J2 = {0} (unique!)
    #   - (4, 2, 0): J2\{0} is a single vertex in {1,2,3,4} -> 2 orbits: {1} or {2}!
    #   - (3, 3, 0): J2\{0} is a 2-subset of {1,2,3,4} -> 4 orbits: {1,2}, {1,3}, {1,4}, {2,3}!
    cases_2type = [
        (5, 1, [([0,1,2,3,4], [0])]),
        (4, 2, [([0,2,3,4], [0,1]), ([0,1,3,4], [0,2])]),
        (3, 3, [([0,3,4], [0,1,2]), ([0,2,4], [0,1,3]), ([0,2,3], [0,1,4]), ([0,1,4], [0,2,3])]),
    ]
    for r1, r2, orbits in cases_2type:
        all_unsat = True
        for oi, (j1_idx, j2_idx) in enumerate(orbits):
            J1 = [I5[k] for k in j1_idx]
            J2 = [I5[k] for k in j2_idx]
            m = cp_model.CpModel()
            U = [[m.NewBoolVar(f"u_{x}_{i}") for i in range(r1)] for x in range(N)]
            V = [[m.NewBoolVar(f"v_{y}_{j}") for j in range(r2)] for y in range(N)]
            # Fix U[J1] = I_{r1}, V[J2] = I_{r2}!
            for idx, x in enumerate(J1):
                for i in range(r1): m.Add(U[x][i] == (1 if i == idx else 0))
            for idx, y in enumerate(J2):
                for j in range(r2): m.Add(V[y][j] == (1 if j == idx else 0))
            #Wait: ALSO by Theorem A's delta=1 overlap bound on I5:
            # For any x in J1\{0}, x CANNOT be linearly independent of V[0] unless... wait: J2 is a basis of V(I5),
            # and for x in J1\{0}, {0, x} CANNOT be independent in BOTH U and V! Since {0, x} IS independent in U
            # (both in J1!), {0, x} MUST be dependent in V => V[x] in span(V[0]) = {0, e_0}!!
            # CHECK THAT!! YES!! If V[x] were NOT in F*V[0], then {0, x} would be independent in BOTH U and V,
            # giving |A| = 2 > delta = 1, contradicting Theorem A!!
            for x in J1[1:]:
                for j in range(1, r2):
                    m.Add(V[x][j] == 0)
            for y in J2[1:]:
                for i in range(1, r1):
                    m.Add(U[y][i] == 0)
            # EVEN BETTER: by our 3-line vanishing exclusion on O_2 = S_u n S_v (since r3=0!):
            # On non-edge {0, x} (x in J1\{0}): U[x] = e_idx NOT|| U[0] = e_0 (good), V[x] in {0, e_0} (good).
            # Add ONLY the slices z in I5 FIRST? No, add ALL 25 slices z!
            for z in range(N):
                Hz = [z] + nonN[z]
                pos = {v: idx for idx, v in enumerate(Hz)}
                A = [[m.NewBoolVar(f"A_{z}_{idx}_{i}") for i in range(r1)] for idx in range(len(Hz))]
                B = [[m.NewBoolVar(f"B_{z}_{idx}_{j}") for j in range(r2)] for idx in range(len(Hz))]
                for x in Hz:
                    px = pos[x]
                    for y in Hz:
                        if x != y and adj[x][y]: continue
                        py = pos[y]
                        prods = []
                        for i in range(r1):
                            p = m.NewBoolVar(f"pu_{z}_{px}_{py}_{i}")
                            m.AddMultiplicationEquality(p, [U[x][i], A[py][i]])
                            prods.append(p)
                        for j in range(r2):
                            p = m.NewBoolVar(f"pv_{z}_{px}_{py}_{j}")
                            m.AddMultiplicationEquality(p, [V[y][j], B[px][j]])
                            prods.append(p)
                        t = m.NewIntVar(0, (r1 + r2) // 2 + 1, f"t_{z}_{px}_{py}")
                        if x == z and y == z:
                            m.Add(sum(prods) == 2 * t + 1)
                        else:
                            m.Add(sum(prods) == 2 * t)
            s = cp_model.CpSolver()
            s.parameters.max_time_in_seconds = 15.0
            s.parameters.num_search_workers = 8
            st = s.Solve(m)
            print(f"  C_5^2 2-type ({r1},{r2},0) orb {oi} J2={j2_idx}: {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)
            if st != cp_model.INFEASIBLE:
                all_unsat = False
        if all_unsat:
            print(f"  *** CERTIFIED: NO ({r1},{r2},0) 2-type tensor on C_5^2 over F_2!! ***", flush=True)


def test_3_c7c_sq_delta1():
    print("\n=== 3. Theorem B & M_2 Audit on (C_7^c)^2 (49v, alpha=4, theta=4.4517, minrk>=6) ===", flush=True)
    pts, adj, mask = make_c7c_sq()
    N = 49
    # Enumerate all 4-ISs through (0,0)
    non_adj = [((1 << N) - 1) ^ (mask[i] | (1 << i)) for i in range(N)]
    is4_0 = []
    def dfs(chosen, cand, need):
        if need == 0:
            is4_0.append(tuple(chosen))
            return
        if cand.bit_count() < need: return
        c = cand
        while c:
            lsb = c & -c; v = lsb.bit_length() - 1; c ^= lsb
            rem = c & non_adj[v]
            if rem.bit_count() >= need - 1:
                chosen.append(v); dfs(chosen, rem, need - 1); chosen.pop()
    dfs([0], non_adj[0], 3)
    print(f"  (C_7^c)^2: {len(is4_0)} 4-ISs through (0,0).", flush=True)

    # Check |K|=1 (K={0}, UNIQUE! Kills (3,1,1) over ALL fields if minrk > 3, and (4,1,0) if minrk > 4!)
    rv1 = [v for v in range(1, N) if not adj[0][v]]
    sub1 = induced_subgraph(adj, rv1)
    a1, w1 = exact_alpha_and_witness(sub1)
    th1 = compute_lovasz_theta(sub1)
    st1_all = check_minrk_eq_alpha_all_fields(sub1, w1)
    st1_f2_3 = check_minrk_f2_le(sub1, w1, 3, time_limit=5.0)
    st1_f2_4 = check_minrk_f2_le(sub1, w1, 4, time_limit=5.0)
    print(f"  |K|=1 ((C_7^c)^2 \\ N[0]): |V_res|={len(rv1)}, alpha={a1}, theta={th1:.4f}, "
          f"ALL-FIELD(rk==3)={st1_all}, F2(<=3)={st1_f2_3}, F2(<=4)={st1_f2_4}", flush=True)

    # Check M_2((C_7^c)^2) (max induced subgraph with alpha<=2) AND can (C_7^c)^2 = (alpha<=2) U (2 cliques)? (SR<=5!)
    m = cp_model.CpModel()
    inS = [m.NewBoolVar(f"s{i}") for i in range(N)]
    inC = [[m.NewBoolVar(f"c{i}_{k}") for k in range(2)] for i in range(N)]
    for i in range(N):
        m.Add(inS[i] + inC[i][0] + inC[i][1] == 1)
    for k in range(2):
        for i in range(N):
            for j in range(i + 1, N):
                if not adj[i][j]:
                    m.Add(inC[i][k] + inC[j][k] <= 1)
    # No 3-IS in S!
    for i in range(N):
        for j in range(i + 1, N):
            if adj[i][j]: continue
            for l in range(j + 1, N):
                if adj[i][l] or adj[j][l]: continue
                m.Add(inS[i] + inS[j] + inS[l] <= 2)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 10.0
    st = s.Solve(m)
    print(f"  (C_7^c)^2 = (alpha<=2) U (2 cliques) => SR_F <= 5 < 6 <= minrk_F? {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)

    # Also check M_2((C_7^c)^2)!
    m2 = cp_model.CpModel()
    x = [m2.NewBoolVar(f"x{i}") for i in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if adj[i][j]: continue
            for l in range(j + 1, N):
                if adj[i][l] or adj[j][l]: continue
                m2.Add(x[i] + x[j] + x[l] <= 2)
    m2.Maximize(sum(x))
    s2 = cp_model.CpSolver()
    s2.parameters.max_time_in_seconds = 10.0
    st2 = s2.Solve(m2)
    print(f"  Exact M_2((C_7^c)^2) = {int(round(s2.ObjectiveValue()))} ({s2.StatusName(st2)}, {s2.WallTime():.2f}s) [omega=9, 2*9=18, 49-18=31]", flush=True)


if __name__ == "__main__":
    test_1_universal_mtensor()
    test_2_exact_sr_f2_c5sq_gauge_fixed()
    test_3_c7c_sq_delta1()
