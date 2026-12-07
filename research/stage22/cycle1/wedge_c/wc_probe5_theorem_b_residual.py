#!/usr/bin/env python3
"""
Wedge C Probe 5: THEOREM B (Residual Minrank Contraction Theorem) Audit on C_5^2 & C_7^2!

Theorem B (Universal, ALL fields F, ALL indep_zero 3-tensors):
  Let T have slice-rank decomposition (r1, r2, r3) with delta = r1+r2+r3 - alpha(G) = 1.
  1. For ANY 3-type (r1, r2, r3) with r1, r2, r3 >= 1:
     If O = (S_u n S_v) U (S_u n S_w) U (S_v n S_w) != empty (forced whenever minrk_F(G) > alpha+1!),
     WLOG x_0 in S_v n S_w. For EVERY alpha-IS I containing x_0, there exists K = J_2 U J_3 subseteq I
     with x_0 in K and |K| = r2 + r3 - 1 = alpha - r1 such that
       minrk_F(G[V \ N[K]]) == alpha(G[V \ N[K]]) == r1!
     (Wait: check BOTH: does there exist ANY K of size alpha-r1 inside an alpha-IS with minrk == r1,
      AND better yet: must EVERY alpha-IS containing x_0 have SUCH a K? YES!! For EVERY alpha-IS I containing x_0!)
  2. For ANY 2-type (r1, r2, 0) with r1 + r2 = alpha + 1:
     If O = S_u n S_v != empty, pick x_0 in S_u n S_v. For EVERY alpha-IS I containing x_0:
     - There exists J_2 subseteq I (x_0 in J_2, |J_2| = r2) with minrk_F(G[V \ N[J_2]]) <= r1 (= alpha_res + 1)!
     - AND there exists J_1 subseteq I (x_0 in J_1, |J_1| = r1) with minrk_F(G[V \ N[J_1]]) <= r2 (= alpha_res + 1)!
     (And J_1 U J_2 = I, J_1 n J_2 = {x_0}!)

Let's check ALL orbits of subsets K subseteq I (size 1..alpha-1) in C_5^2 and C_7^2:
compute Lovasz theta(G_res), fractional clique cover, odd-hole/C_5/C_7 subgraphs, and exact minrk_{F_2}(G_res)!
Remember: for ANY field F, Lovasz theta is NOT a lower bound on minrk_F in char p > 0,
ONLY alpha <= minrk_F, AND odd-cycle / Haemers / SAC / pigeonhole bounds hold over EVERY field F!
Even better: if G_res contains an INDUCED ODD CYCLE C_{2m+1} (or C_5^2, etc.) that combines with other vertices,
or if we check exact minrk_{F_2}, minrk_{F_3}, AND field-independent obstructions (like C_5, C_7, or alpha < bar_chi with induced odd-hole / Lovasz over R)!
"""
import itertools
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model


def make_cycle_pow(n, d):
    pts = list(itertools.product(range(n), repeat=d))
    N = len(pts)
    adj = [[False] * N for _ in range(N)]
    adj_mask = [0] * N
    for i in range(N):
        for j in range(i + 1, N):
            if all((pts[i][k] - pts[j][k]) % n in (0, 1, n - 1) for k in range(d)):
                adj[i][j] = adj[j][i] = True
                adj_mask[i] |= (1 << j)
                adj_mask[j] |= (1 << i)
    return pts, adj, adj_mask


def induced_subgraph(adj, verts):
    m = len(verts)
    sub = [[adj[verts[i]][verts[j]] for j in range(m)] for i in range(m)]
    return sub


def compute_lovasz_theta(adj):
    """Exact Lovasz theta of small graph (n <= 45) via Clarabel SDP."""
    n = len(adj)
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    t = cp.Variable()
    X = cp.Variable((n, n), symmetric=True)
    cons = [cp.diag(X) == 1.0, t * np.eye(n) - X >> 0]  # wait: dual form: min t s.t. M_ii = t, M_ij = 1 on non-edges, M >> 0
    # Wait: let's use exact standard Lovasz primal: max sum_ij B_ij s.t. Tr(B)=1, B>=0 PSD, B_ij = 0 on edges!
    B = cp.Variable((n, n), symmetric=True)
    c_list = [B >> 0, cp.trace(B) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i][j]:
                c_list.append(B[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), c_list)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7)
    return float(prob.value)


def exact_alpha_and_witness(adj):
    n = len(adj)
    if n == 0:
        return 0, []
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i][j]:
                m.Add(x[i] + x[j] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL
    wit = [i for i in range(n) if s.Value(x[i])]
    return len(wit), wit


def check_minrk_f2_le(adj, I_base, target_r, time_limit=5.0):
    """Exact CP-SAT check whether minrk_{F_2}(G) <= target_r."""
    n = len(adj)
    alpha = len(I_base)
    if target_r < alpha:
        return "INFEASIBLE_ALPHA"
    if target_r >= n:
        return "FEASIBLE_TRIV"
    m = cp_model.CpModel()
    A = [[m.NewBoolVar(f"a_{v}_{c}") for c in range(target_r)] for v in range(n)]
    B = [[m.NewBoolVar(f"b_{v}_{c}") for c in range(target_r)] for v in range(n)]
    i_map = {u: idx for idx, u in enumerate(I_base)}
    for idx, u in enumerate(I_base):
        for c in range(target_r):
            val = 1 if c == idx else 0
            m.Add(A[u][c] == val)
            m.Add(B[u][c] == val)
    for v in range(n):
        if v in i_map:
            continue
        for idx, u in enumerate(I_base):
            if not adj[v][u]:
                m.Add(A[v][idx] == 0)
                m.Add(B[v][idx] == 0)
    for u in range(n):
        for v in range(n):
            if u != v and adj[u][v]:
                continue
            prods = []
            for c in range(target_r):
                if u in i_map and c != i_map[u]:
                    continue
                if v in i_map and c != i_map[v]:
                    continue
                if u not in i_map and c < alpha and not adj[u][I_base[c]]:
                    continue
                if v not in i_map and c < alpha and not adj[v][I_base[c]]:
                    continue
                z = m.NewBoolVar(f"p_{u}_{v}_{c}")
                m.AddMultiplicationEquality(z, [A[u][c], B[v][c]])
                prods.append(z)
            t = m.NewIntVar(0, target_r // 2 + 1, f"t_{u}_{v}")
            if u == v:
                m.Add(sum(prods) == 2 * t + 1)
            else:
                m.Add(sum(prods) == 2 * t)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_search_workers = 4
    st = s.Solve(m)
    return s.StatusName(st)


def check_minrk_eq_alpha_all_fields(adj, I_base):
    """
    UNIVERSAL FIELD-INDEPENDENT NECESSARY CONDITION FOR minrk_F(G) == alpha(G)!!
    Wait: normalize A[I_base] = I_alpha, B[I_base] = I_alpha (NO extra columns!!).
    Then for EVERY v not in I_base:
      A[v, k] = 0 and B[v, k] = 0 for all k with v not~ I_base[k]!
    Let S_A(v) = {k in N_I(v) : A[v, k] != 0} and S_B(v) = {k in N_I(v) : B[v, k] != 0}.
    1. Diagonal: for every v not in I_base, S_A(v) n S_B(v) != empty (at least one k in N_I(v) has A[v,k]*B[v,k] != 0).
    2. Non-edge (u, v) with |N_I(u) n N_I(v)| == 1 (say = {k}):
       Then 0 = M_{u, v} = A[u, k] * B[v, k], so NOT (k in S_A(u) AND k in S_B(v))!
       AND 0 = M_{v, u} = A[v, k] * B[u, k], so NOT (k in S_A(v) AND k in S_B(u))!
       In particular, the set P_k = {v not in I : A[v,k]*B[v,k] != 0} MUST BE A CLIQUE on pairs with |N_I(u) n N_I(v)| == 1!
    3. Even better: encode EXACT zero/nonzero support SAT (over ALL fields simultaneously!)
       using: if a sum of terms = 0, you can't have EXACTLY ONE nonzero term!
       That's a 100% FIELD-INDEPENDENT NECESSARY CONDITION (over EVERY field F, char 0 or p!)!!
    """
    n = len(adj)
    alpha = len(I_base)
    i_set = set(I_base)
    outside = [v for v in range(n) if v not in i_set]
    m = cp_model.CpModel()
    # nzA[v][k] = 1 iff A[v, k] != 0 (only for k in N_I(v))
    nzA = {}
    nzB = {}
    NI = {}
    for v in outside:
        NI[v] = [k for k, u in enumerate(I_base) if adj[v][u]]
        for k in NI[v]:
            nzA[(v, k)] = m.NewBoolVar(f"a_{v}_{k}")
            nzB[(v, k)] = m.NewBoolVar(f"b_{v}_{k}")
    # Diagonal: sum_{k in NI[v]} (nzA[v,k] AND nzB[v,k]) >= 1
    for v in outside:
        diag_nz = []
        for k in NI[v]:
            p = m.NewBoolVar(f"d_{v}_{k}")
            m.AddBoolAnd([nzA[(v, k)], nzB[(v, k)]]).OnlyEnforceIf(p)
            m.AddBoolOr([nzA[(v, k)].Not(), nzB[(v, k)].Not()]).OnlyEnforceIf(p.Not())
            diag_nz.append(p)
        m.Add(sum(diag_nz) >= 1)
    # Non-edge (u, v): cannot have EXACTLY ONE k in NI[u] n NI[v] with nzA[u,k] & nzB[v,k] == 1!
    for u in outside:
        for v in outside:
            if u == v or adj[u][v]:
                continue
            common = [k for k in NI[u] if k in NI[v]]
            if not common:
                continue
            prods = []
            for k in common:
                p = m.NewBoolVar(f"e_{u}_{v}_{k}")
                m.AddBoolAnd([nzA[(u, k)], nzB[(v, k)]]).OnlyEnforceIf(p)
                m.AddBoolOr([nzA[(u, k)].Not(), nzB[(v, k)].Not()]).OnlyEnforceIf(p.Not())
                prods.append(p)
            # sum(prods) != 1!
            s_val = sum(prods)
            is_zero = m.NewBoolVar(f"z_{u}_{v}")
            m.Add(s_val == 0).OnlyEnforceIf(is_zero)
            m.Add(s_val >= 2).OnlyEnforceIf(is_zero.Not())
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 5.0
    st = s.Solve(m)
    return s.StatusName(st)


def audit_c5sq_theorem_b():
    print("=== 1. THEOREM B AUDIT ON C_5^2 (alpha = 5, delta = 1 => r1+r2+r3 = 6) ===", flush=True)
    pts, adj, _ = make_cycle_pow(5, 2)
    N = 25
    I5 = [pts.index((k, (2 * k) % 5)) for k in range(5)]
    # Notice Aut(C_5^2) acts transitively on I5 (Z_5 shift) and on pairs of I5?
    # Wait: diffs in I5 are +-1 and +-2 along I5; (x,y)->(2x, 2y)? No, (x,y)->(x,-y) flips I+ to I-,
    # while (x,y)->(2x, 2y) is NOT an aut of C_5! Only shifts (x+a, y+b) and (-x,-y) and (y,x) preserve I5!
    # Wait: let's just test EVERY subset K subseteq I5 containing I5[0] (only 2^4 = 16 subsets!!)!
    for k_sz in [1, 2, 3, 4]:
        print(f"\n  --- |K| = {k_sz} (so residual alpha_res = {5 - k_sz}) ---", flush=True)
        for comb in itertools.combinations(I5[1:], k_sz - 1):
            K = (I5[0],) + comb
            # Residual vertices: not in K and not adjacent to any vertex in K
            res_verts = [v for v in range(N) if v not in K and all(not adj[v][u] for u in K)]
            sub_adj = induced_subgraph(adj, res_verts)
            a_res, wit = exact_alpha_and_witness(sub_adj)
            th_res = compute_lovasz_theta(sub_adj)
            st_all = check_minrk_eq_alpha_all_fields(sub_adj, wit)
            st_f2_eq = check_minrk_f2_le(sub_adj, wit, a_res)
            st_f2_p1 = check_minrk_f2_le(sub_adj, wit, a_res + 1)
            print(f"    K={[I5.index(u) for u in K]}: |V_res|={len(res_verts):2d}, alpha={a_res}, theta={th_res:.4f}, "
                  f"ALL-FIELD(rk==a)={st_all}, F2(<=a)={st_f2_eq}, F2(<=a+1)={st_f2_p1}", flush=True)


def audit_c7sq_theorem_b():
    print("\n=== 2. THEOREM B AUDIT ON C_7^2 (alpha = 10, delta = 1 => r1+r2+r3 = 11) ===", flush=True)
    pts, adj, mask = make_cycle_pow(7, 2)
    N = 49
    # First check |K| = 1 (UNIQUE by vertex transitivity! K = {0}!)
    res1 = [v for v in range(N) if v != 0 and not adj[v][0]]
    sub1 = induced_subgraph(adj, res1)
    a1, w1 = exact_alpha_and_witness(sub1)
    th1 = compute_lovasz_theta(sub1)
    st1_all = check_minrk_eq_alpha_all_fields(sub1, w1)
    st1_f2_eq = check_minrk_f2_le(sub1, w1, a1, time_limit=10.0)
    st1_f2_p1 = check_minrk_f2_le(sub1, w1, a1 + 1, time_limit=10.0)
    print(f"  |K|=1 (K={{0}}, UNIQUE!): |V_res|={len(res1)}, alpha={a1}, theta={th1:.4f}, "
          f"ALL-FIELD(rk==9)={st1_all}, F2(<=9)={st1_f2_eq}, F2(<=10)={st1_f2_p1}", flush=True)

    # Now pick ONE canonical 10-IS I0 containing 0 (wait: actually check ALL 3 orbits of 10-ISs through 0!)
    # Enumerate all 200 10-ISs containing 0!
    non_adj = [((1 << N) - 1) ^ (mask[i] | (1 << i)) for i in range(N)]
    is10_0 = []
    def dfs(chosen, cand, need):
        if need == 0:
            is10_0.append(tuple(chosen))
            return
        if cand.bit_count() < need:
            return
        c = cand
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            rem = c & non_adj[v]
            if rem.bit_count() >= need - 1:
                chosen.append(v)
                dfs(chosen, rem, need - 1)
                chosen.pop()
    dfs([0], non_adj[0], 9)
    print(f"  Enumerated {len(is10_0)} 10-ISs of C_7^2 containing (0,0).", flush=True)

    # Check if there exists ANY K subseteq I (with 0 in K) of size |K| = 2, 3, ..., 8
    # for which ALL-FIELD(rk == 10-|K|) or theta <= 10-|K| + 1e-4 passes!
    # Wait: test on a representative 10-IS I0 = is10_0[0] first, AND check ALL 2-subsets K = {0, y} across ALL 40 non-neighbors y!
    print("\n  --- |K| = 2 (ALL 40 non-edges {0, y} of C_7^2, alpha_res = 8!) ---", flush=True)
    # Deduplicate by D_7 x D_7 x S_2 symmetry around (0,0): (|y0|, |y1|) sorted!
    orb2 = {}
    for y in range(1, N):
        if not adj[0][y]:
            a, b = pts[y]
            key = tuple(sorted([min(a, 7 - a), min(b, 7 - b)]))
            if key not in orb2:
                orb2[key] = y
    for key, y in sorted(orb2.items()):
        K = (0, y)
        rv = [v for v in range(N) if v not in K and not adj[v][0] and not adj[v][y]]
        sub = induced_subgraph(adj, rv)
        ar, wr = exact_alpha_and_witness(sub)
        th = compute_lovasz_theta(sub)
        st_all = check_minrk_eq_alpha_all_fields(sub, wr)
        st_f2 = check_minrk_f2_le(sub, wr, ar, time_limit=5.0)
        st_f2_p1 = check_minrk_f2_le(sub, wr, ar + 1, time_limit=5.0)
        print(f"    K={{(0,0), {pts[y]}}} (orb {key}): |V_res|={len(rv):2d}, alpha={ar}, theta={th:.4f}, "
              f"ALL-FIELD(rk=={ar})={st_all}, F2(<={ar})={st_f2}, F2(<={ar+1})={st_f2_p1}", flush=True)

    # Now check ONE representative 10-IS I0 across |K| = 3, 4, 5, 6, 7, 8!
    # Remember: Theorem B says for EVERY 10-IS I containing 0, there MUST EXIST a K subseteq I of size (10-r1)
    # with minrk_F(G[V \ N[K]]) == r1!
    # So if EVEN ONE single 10-IS I0 has NO such K of size (10-r1), then (r1, r2, r3) is KILLED FOR GOOD!!
    I0 = is10_0[0]
    print(f"\n  --- Exhaustive Check on ONE fixed 10-IS I0 = {[pts[v] for v in I0]} ---", flush=True)
    print(f"  (If ZERO subsets K subseteq I0 with 0 in K pass, then EVERY (r1, r2, r3) with r1=10-|K| is KILLED!)", flush=True)
    for k_sz in [3, 4, 5, 6, 7, 8]:
        r1 = 10 - k_sz
        n_total = 0
        n_pass_all = 0
        n_pass_f2 = 0
        n_pass_th = 0
        min_th = 1e9
        for comb in itertools.combinations(I0[1:], k_sz - 1):
            K = (0,) + comb
            n_total += 1
            rv = [v for v in range(N) if v not in K and all(not adj[v][u] for u in K)]
            sub = induced_subgraph(adj, rv)
            wit = [rv.index(u) for u in I0 if u not in K]
            assert len(wit) == r1
            st_all = check_minrk_eq_alpha_all_fields(sub, wit)
            if st_all != "INFEASIBLE":
                n_pass_all += 1
                th = compute_lovasz_theta(sub)
                min_th = min(min_th, th)
                if th <= r1 + 1e-4:
                    n_pass_th += 1
                st_f2 = check_minrk_f2_le(sub, wit, r1, time_limit=3.0)
                if st_f2 != "INFEASIBLE":
                    n_pass_f2 += 1
        print(f"    |K|={k_sz} (r1={r1}): {n_total:3d} subsets -> ALL-FIELD pass={n_pass_all:3d}, "
              f"theta<={r1} pass={n_pass_th:3d} (min_th={min_th if min_th < 1e8 else -1:.4f}), F2(<={r1}) pass={n_pass_f2:3d}", flush=True)


if __name__ == "__main__":
    audit_c5sq_theorem_b()
    audit_c7sq_theorem_b()
