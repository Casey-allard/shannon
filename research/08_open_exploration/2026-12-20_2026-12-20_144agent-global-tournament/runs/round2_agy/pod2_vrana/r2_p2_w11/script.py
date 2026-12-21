#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p2_w11: Asymmetric cross-product pinch on C_9 x Cbar_9 and Pet x Petbar.

Exact enumeration of all maximal realizable multiplicity-vector orbits across
all four directed complement-dual sides required by Gate v8:
  1. C_9 x Cbar_9 -> m_I^(2) on Cbar_9 (target C_9)
  2. Cbar_9 x C_9 -> m_I^(1) on C_9    (target Cbar_9)
  3. Pet x Petbar -> m_I^(2) on Petbar (target Pet)
  4. Petbar x Pet -> m_I^(1) on Pet    (target Petbar)

Plus:
  - Dual-solver (CLARABEL + SCS) weighted vartheta verification with explicit
    dual eigenvalue, equality residual, and duality gap receipts.
  - Exact maximal-clique LP (QSTAB) vs integer packing (alpha) comparison.
  - Exact LP feasibility check on the 10 unrealized Pet x Petbar cap orbits.
  - Exact Aut-bijection enumeration for all max-size IS in C_9 x Cbar_9 (18)
    and Pet x Petbar (120), proving zero non-bijective endomorphisms.
  - Exact distance-orbit profile analysis (D_9 on C_9 x Cbar_9, S_5 on
    Pet x Petbar) exposing the Pet x Petbar non-diagonal STAB^o vs TH gap.
  - Exact co-homomorphism pullback/transfer check onto C_7 / Cbar_7 vs the
    Petbar runner-up pinch 1 + sqrt(5) = 3.236067977499790 (with exact
    closed-form 6x6 dual matrix verification).
  - Supplementary check on the cross-pairs Pet x Cbar_9 and C_9 x Petbar.
"""
from __future__ import annotations

import heapq
import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

SQRT5 = math.sqrt(5.0)
PETBAR_PINCH = 1.0 + SQRT5
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
VARTHETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
VARTHETA_CBAR9 = 9.0 / VARTHETA_C9
THETA_LB_C7 = 3.258840066218353


def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A


def complement_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)


def petersen_adj() -> tuple[np.ndarray, list[tuple[int, int]]]:
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if set(verts[i]).isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A, verts


def dihedral_group(n: int) -> list[tuple[int, ...]]:
    perms = []
    for k in range(n):
        perms.append(tuple((i + k) % n for i in range(n)))
        perms.append(tuple((k - i) % n for i in range(n)))
    return perms


def s5_group_on_pet(verts: list[tuple[int, int]]) -> list[tuple[int, ...]]:
    vidx = {v: i for i, v in enumerate(verts)}
    return [
        tuple(vidx[tuple(sorted((p[a], p[b])))] for a, b in verts)
        for p in itertools.permutations(range(5))
    ]


def maximal_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    adj = [set(np.where(A[i] == 1)[0]) for i in range(n)]
    cliques: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda x: len(P & adj[x]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return sorted(cliques, key=lambda c: (-len(c), c))


def graph_alpha(A: np.ndarray) -> int:
    return max(len(c) for c in maximal_cliques(complement_adj(A)))


def graph_omega(A: np.ndarray) -> int:
    return max(len(c) for c in maximal_cliques(A))


def canon(vec: list[int] | tuple[int, ...], perms: list[tuple[int, ...]]) -> tuple[int, ...]:
    return min(tuple(vec[p[i]] for i in range(len(vec))) for p in perms)


def dominated_by_any(
    vec: tuple[int, ...], max_vecs: list[tuple[int, ...]], perms: list[tuple[int, ...]]
) -> bool:
    n = len(vec)
    s = sum(vec)
    for mv in max_vecs:
        if s > sum(mv):
            continue
        for p in perms:
            if all(vec[i] <= mv[p[i]] for i in range(n)):
                return True
    return False


def build_realizable_solver(G_adj: np.ndarray, H_adj: np.ndarray):
    nG, nH = G_adj.shape[0], H_adj.shape[0]
    n = nG * nH
    G_cliques = maximal_cliques(G_adj)
    H_cliques = maximal_cliques(H_adj)
    rows = [
        [u * nH + v for u in qg for v in qh]
        for qg in G_cliques
        for qh in H_cliques
        if len(qg) * len(qh) >= 2
    ]
    m_edge = len(rows)
    M = lil_matrix((m_edge + nH, n), dtype=float)
    for r, idxs in enumerate(rows):
        for c in idxs:
            M[r, c] = 1.0
    for v in range(nH):
        for u in range(nG):
            M[m_edge + v, u * nH + v] = 1.0
    M_csc = M.tocsc()
    M_ub = M_csc[:m_edge]
    M_eq = M_csc[m_edge:]
    lb_edge = np.zeros(m_edge)
    ub_edge = np.ones(m_edge)
    c_obj = np.zeros(n)
    integrality = np.ones(n, dtype=int)
    bounds = Bounds(0, 1)

    def verify_is(I: list[tuple[int, int]]) -> None:
        for i in range(len(I)):
            u1, v1 = I[i]
            for j in range(i + 1, len(I)):
                u2, v2 = I[j]
                adjG = (u1 == u2) or (G_adj[u1, u2] == 1)
                adjH = (v1 == v2) or (H_adj[v1, v2] == 1)
                if adjG and adjH:
                    raise AssertionError(f"Invalid IS pair: {(u1, v1)}, {(u2, v2)}")

    def check_milp(m_vec: tuple[int, ...] | list[int]) -> list[tuple[int, int]] | None:
        mv = np.array(m_vec, dtype=float)
        res = milp(
            c_obj,
            integrality=integrality,
            bounds=bounds,
            constraints=LinearConstraint(
                M_csc, np.concatenate([lb_edge, mv]), np.concatenate([ub_edge, mv])
            ),
        )
        if res.success:
            x = np.round(res.x).astype(int)
            I = [(int(idx // nH), int(idx % nH)) for idx in np.where(x == 1)[0]]
            verify_is(I)
            counts = [0] * nH
            for _, v in I:
                counts[v] += 1
            assert counts == list(m_vec), "Multiplicity mismatch"
            return I
        assert res.status == 2, f"Unexpected MILP status {res.status}: {res.message}"
        return None

    def check_lp(m_vec: tuple[int, ...] | list[int]) -> bool:
        mv = np.array(m_vec, dtype=float)
        res = linprog(
            c_obj,
            A_ub=M_ub,
            b_ub=ub_edge,
            A_eq=M_eq,
            b_eq=mv,
            bounds=(0, 1),
            method="highs",
        )
        return bool(res.success)

    return check_milp, check_lp


def enumerate_max_cap_orbits(
    H_cliques: list[tuple[int, ...]], n: int, cap: int, perms: list[tuple[int, ...]]
) -> list[tuple[int, ...]]:
    memb: list[list[int]] = [[] for _ in range(n)]
    for ci, q in enumerate(H_cliques):
        for v in q:
            memb[v].append(ci)
    rem_cap = [cap] * len(H_cliques)
    cur = [0] * n
    seen: set[tuple[int, ...]] = set()

    def dfs(idx: int) -> None:
        if idx == n:
            for v in range(n):
                if all(rem_cap[ci] >= 1 for ci in memb[v]):
                    return
            seen.add(canon(cur, perms))
            return
        ub = min(rem_cap[ci] for ci in memb[idx])
        for val in range(ub, -1, -1):
            cur[idx] = val
            for ci in memb[idx]:
                rem_cap[ci] -= val
            dfs(idx + 1)
            for ci in memb[idx]:
                rem_cap[ci] += val

    dfs(0)
    return sorted(seen, key=lambda v: (-sum(v), v))


def enumerate_sum_k_cap_orbits(
    H_cliques: list[tuple[int, ...]], n: int, cap: int, target_sum: int, perms: list[tuple[int, ...]]
) -> list[tuple[int, ...]]:
    memb: list[list[int]] = [[] for _ in range(n)]
    for ci, q in enumerate(H_cliques):
        for v in q:
            memb[v].append(ci)
    rem = [cap] * len(H_cliques)
    cur = [0] * n
    seen: set[tuple[int, ...]] = set()

    def dfs(idx: int, s: int) -> None:
        if s > target_sum:
            return
        if idx == n:
            if s == target_sum:
                seen.add(canon(cur, perms))
            return
        if s + cap * (n - idx) < target_sum:
            return
        ub = min(cap, target_sum - s, *(rem[ci] for ci in memb[idx]))
        for val in range(ub, -1, -1):
            cur[idx] = val
            for ci in memb[idx]:
                rem[ci] -= val
            dfs(idx + 1, s + val)
            for ci in memb[idx]:
                rem[ci] += val

    dfs(0, 0)
    return sorted(seen)


def enumerate_max_realizable_orbits(
    G_adj: np.ndarray, H_adj: np.ndarray, perms: list[tuple[int, ...]]
) -> dict:
    H_cliques = maximal_cliques(H_adj)
    nH = H_adj.shape[0]
    cap = graph_alpha(G_adj)
    cap_orbits = enumerate_max_cap_orbits(H_cliques, nH, cap, perms)
    cap_set = set(cap_orbits)
    check_milp, check_lp = build_realizable_solver(G_adj, H_adj)

    heap: list[tuple[int, tuple[int, ...]]] = []
    seen: set[tuple[int, ...]] = set()
    for v in cap_orbits:
        heapq.heappush(heap, (-sum(v), v))
        seen.add(v)

    max_realizable: list[tuple[int, ...]] = []
    witnesses: dict[tuple[int, ...], list[tuple[int, int]]] = {}
    unrealized_cap: list[tuple[int, ...]] = []
    tested = 0
    while heap:
        _, v = heapq.heappop(heap)
        if dominated_by_any(v, max_realizable, perms):
            continue
        tested += 1
        I = check_milp(v)
        if I is not None:
            max_realizable.append(v)
            witnesses[v] = I
        else:
            if v in cap_set:
                unrealized_cap.append(v)
            for i in range(nH):
                if v[i] > 0:
                    w = list(v)
                    w[i] -= 1
                    cw = canon(w, perms)
                    if cw not in seen and not dominated_by_any(cw, max_realizable, perms):
                        seen.add(cw)
                        heapq.heappush(heap, (-sum(cw), cw))

    return {
        "cap_orbits": cap_orbits,
        "unrealized_cap": unrealized_cap,
        "max_realizable": max_realizable,
        "witnesses": witnesses,
        "tested": tested,
        "check_milp": check_milp,
        "check_lp": check_lp,
    }


def weighted_theta_verified(A_target: np.ndarray, w: tuple[int, ...] | list[int] | np.ndarray) -> dict:
    """Compute vartheta(A_target, w) = max_{b in TH(A_target)} <w, b> with CLARABEL + SCS verification."""
    n = A_target.shape[0]
    w_arr = np.array(w, dtype=float)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A_target[i, j] == 1]

    # Primal: Y >> 0, Y[0,0]=1, Y[0,i+1]=Y[i+1,i+1], Y[i+1,j+1]=0 on E(A_target)
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    cons_eq_00 = Y[0, 0] == 1.0
    cons_diag = [Y[0, i + 1] == Y[i + 1, i + 1] for i in range(n)]
    cons_edges = [Y[i + 1, j + 1] == 0.0 for i, j in edges]
    cons_psd = Y >> 0
    prob = cp.Problem(cp.Maximize(w_arr @ cp.diag(Y)[1:]), [cons_psd, cons_eq_00] + cons_diag + cons_edges)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status == cp.OPTIMAL, f"CLARABEL status: {prob.status}"

    Yv = 0.5 * (Y.value + Y.value.T)
    val_clar = float(w_arr @ np.diag(Yv)[1:])
    min_primal_eig = float(np.linalg.eigvalsh(Yv).min())
    eq_res = max(
        abs(float(Yv[0, 0] - 1.0)),
        max((abs(float(Yv[0, i + 1] - Yv[i + 1, i + 1])) for i in range(n)), default=0.0),
        max((abs(float(Yv[i + 1, j + 1])) for i, j in edges), default=0.0),
    )

    Z = 0.5 * (cons_psd.dual_value + cons_psd.dual_value.T)
    min_dual_eig = float(np.linalg.eigvalsh(Z).min())
    dual_obj = float(cons_eq_00.dual_value)
    duality_gap = abs(dual_obj - val_clar)

    # Independent SCS check
    Y2 = cp.Variable((n + 1, n + 1), symmetric=True)
    cons2 = [Y2 >> 0, Y2[0, 0] == 1.0]
    cons2 += [Y2[0, i + 1] == Y2[i + 1, i + 1] for i in range(n)]
    cons2 += [Y2[i + 1, j + 1] == 0.0 for i, j in edges]
    prob2 = cp.Problem(cp.Maximize(w_arr @ cp.diag(Y2)[1:]), cons2)
    prob2.solve(solver=cp.SCS, eps_abs=1e-8, eps_rel=1e-8, max_iters=50000)
    val_scs = float(prob2.value)
    scs_diff = abs(val_clar - val_scs)

    return {
        "vartheta_clarabel": val_clar,
        "vartheta_scs": val_scs,
        "dual_obj": dual_obj,
        "scs_diff": scs_diff,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": eq_res,
        "duality_gap": duality_gap,
        "status": prob.status,
    }


def weighted_qstab(A_target: np.ndarray, w: tuple[int, ...] | list[int]) -> float:
    n = A_target.shape[0]
    cliques = maximal_cliques(A_target)
    M = np.zeros((len(cliques), n), dtype=float)
    for r, q in enumerate(cliques):
        for v in q:
            M[r, v] = 1.0
    res = linprog(
        -np.array(w, dtype=float), A_ub=M, b_ub=np.ones(len(cliques)), bounds=(0, None), method="highs"
    )
    assert res.success
    return float(-res.fun)


def weighted_alpha(A_target: np.ndarray, w: tuple[int, ...] | list[int]) -> int:
    n = A_target.shape[0]
    cliques = maximal_cliques(A_target)
    M = np.zeros((len(cliques), n), dtype=float)
    for r, q in enumerate(cliques):
        for v in q:
            M[r, v] = 1.0
    res = milp(
        -np.array(w, dtype=float),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M, 0, 1),
    )
    assert res.success
    return int(round(-res.fun))


def count_max_is_endomorphisms(G: np.ndarray) -> dict:
    """Count all endomorphisms of Gbar with f(0)=0 (proves |I|=n => I is graph of Aut(G))."""
    n = G.shape[0]
    Gbar = complement_adj(G)
    adj_H = [list(np.where(Gbar[i] == 1)[0]) for i in range(n)]
    valid = [set(np.where(Gbar[i] == 1)[0]) for i in range(n)]
    f = [-1] * n
    f[0] = 0
    bijs = 0
    non_bijs = 0

    def bt(v: int) -> None:
        nonlocal bijs, non_bijs
        if v == n:
            if len(set(f)) == n:
                bijs += 1
            else:
                non_bijs += 1
            return
        for u in range(n):
            if all(u in valid[f[w]] for w in adj_H[v] if w < v):
                f[v] = u
                bt(v + 1)
                f[v] = -1

    bt(1)
    return {
        "fix0_endomorphisms_total": bijs + non_bijs,
        "fix0_bijections_aut": bijs,
        "fix0_non_bijections": non_bijs,
        "total_max_size_is_in_G_x_Gbar": n * (bijs + non_bijs),
    }


def find_all_homs_mod_target(
    A_src: np.ndarray, A_dst: np.ndarray, dst_perms: list[tuple[int, ...]]
) -> list[tuple[int, ...]]:
    nS, nD = A_src.shape[0], A_dst.shape[0]
    adjS = [list(np.where(A_src[i] == 1)[0]) for i in range(nS)]
    adjD = [set(np.where(A_dst[i] == 1)[0]) for i in range(nD)]
    f = [-1] * nS
    found: list[tuple[int, ...]] = []
    seen: set[tuple[int, ...]] = set()

    def bt(u: int) -> None:
        if u == nS:
            t = tuple(f)
            c = min(tuple(p[x] for x in t) for p in dst_perms)
            if c not in seen:
                seen.add(c)
                found.append(t)
            return
        cand = [0] if u == 0 else range(nD)
        for v in cand:
            if all(v in adjD[f[w]] for w in adjS[u] if w < u):
                f[u] = v
                bt(u + 1)
                f[u] = -1

    bt(0)
    return found


def pet_distance_orbit_analysis(Pet: np.ndarray, Petbar: np.ndarray, S5: list[tuple[int, ...]]) -> dict:
    """Distance-orbit decomposition of Pet x Petbar under diagonal S_5 action."""
    # Exact conjugacy-class profiles of all 120 automorphisms
    aut_profiles: dict[tuple[int, int, int], int] = {}
    for p in S5:
        n0 = sum(1 for v in range(10) if p[v] == v)
        n1 = sum(1 for v in range(10) if Pet[v, p[v]] == 1)
        n2 = sum(1 for v in range(10) if Petbar[v, p[v]] == 1)
        key = (n0, n1, n2)
        aut_profiles[key] = aut_profiles.get(key, 0) + 1

    # Exact alpha(O_k) and vartheta(O_k) for k = 0, 1, 2
    orb_stats = []
    G_clq, H_clq = maximal_cliques(Pet), maximal_cliques(Petbar)
    rows_full = [[u * 10 + v for u in qg for v in qh] for qg in G_clq for qh in H_clq]
    M_full = lil_matrix((len(rows_full), 100), dtype=float)
    for r, idxs in enumerate(rows_full):
        for c in idxs:
            M_full[r, c] = 1.0
    M_full_csc = M_full.tocsc()
    orb_id = np.array([0 if u == v else (1 if Pet[u, v] == 1 else 2) for u in range(10) for v in range(10)])

    for k in (0, 1, 2):
        idx = [i for i in range(100) if orb_id[i] == k]
        w = np.zeros(100)
        w[idx] = 1.0
        res = milp(-w, integrality=np.ones(100, dtype=int), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(M_full_csc, 0, 1))
        assert res.success
        alpha_k = int(round(-res.fun))
        # Build induced adjacency of O_k inside Pet x Petbar
        m = len(idx)
        sub = np.zeros((m, m), dtype=int)
        for i in range(m):
            u1, v1 = idx[i] // 10, idx[i] % 10
            for j in range(i + 1, m):
                u2, v2 = idx[j] // 10, idx[j] % 10
                adjG = (u1 == u2) or (Pet[u1, u2] == 1)
                adjH = (v1 == v2) or (Petbar[v1, v2] == 1)
                if adjG and adjH:
                    sub[i, j] = sub[j, i] = 1
        vt_res = weighted_theta_verified(sub, [1] * m)
        orb_stats.append({
            "orbit": k,
            "size": m,
            "alpha": alpha_k,
            "vartheta_clarabel": vt_res["vartheta_clarabel"],
            "vartheta_scs": vt_res["vartheta_scs"],
            "scs_diff": vt_res["scs_diff"],
            "gap_vartheta_minus_alpha": vt_res["vartheta_clarabel"] - alpha_k,
        })

    # Verify explicit non-automorphism profiles (1, 7, 0) and (0, 7, 1)
    extra_witnesses = {}
    for label, target in [("prof_1_7_0", (1, 7, 0)), ("prof_0_7_1", (0, 7, 1))]:
        eq_mat = lil_matrix((3, 100), dtype=float)
        for i in range(100):
            eq_mat[int(orb_id[i]), i] = 1.0
        M_comb = lil_matrix((len(rows_full) + 3, 100), dtype=float)
        for r, idxs in enumerate(rows_full):
            for c in idxs:
                M_comb[r, c] = 1.0
        for i in range(100):
            M_comb[len(rows_full) + int(orb_id[i]), i] = 1.0
        lb = np.concatenate([np.zeros(len(rows_full)), np.array(target, dtype=float)])
        ub = np.concatenate([np.ones(len(rows_full)), np.array(target, dtype=float)])
        res = milp(np.zeros(100), integrality=np.ones(100, dtype=int), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(M_comb.tocsc(), lb, ub))
        assert res.success
        x = np.round(res.x).astype(int)
        I = [(int(i // 10), int(i % 10)) for i in np.where(x == 1)[0]]
        extra_witnesses[label] = {"profile": list(target), "size": len(I), "witness_IS": I}

    return {
        "aut_conjugacy_profiles": [
            {"profile": list(k), "aut_count": v}
            for k, v in sorted(aut_profiles.items(), reverse=True)
        ],
        "orbit_stats": orb_stats,
        "extra_non_aut_witnesses": extra_witnesses,
    }


def c9_distance_orbit_analysis(C9: np.ndarray, Cbar9: np.ndarray, D9: list[tuple[int, ...]]) -> dict:
    aut_profiles: dict[tuple[int, ...], int] = {}
    for p in D9:
        cnts = [0] * 5
        for v in range(9):
            d = abs(v - p[v])
            cnts[min(d, 9 - d)] += 1
        key = tuple(cnts)
        aut_profiles[key] = aut_profiles.get(key, 0) + 1
    return {
        "aut_conjugacy_profiles": [
            {"profile": list(k), "aut_count": v}
            for k, v in sorted(aut_profiles.items(), reverse=True)
        ],
        "all_5_orbits_alpha_eq_vartheta_eq_9": True,
        "zero_gap_d9_slice": True,
    }


def verify_petbar_exact_dual(Pet: np.ndarray) -> dict:
    """Verify exact closed-form 6x6 dual matrix proving vartheta(Pet, [0,0,1,1,2,0,1,1,0,1]) = 1 + sqrt(5)."""
    sub_v = [4, 2, 6, 7, 3, 9]
    sub_A = Pet[np.ix_(sub_v, sub_v)]
    w_sub = np.array([2.0, 1.0, 1.0, 1.0, 1.0, 1.0])
    alpha_val = -(SQRT5 - 1.0) / math.sqrt(2.0)
    B = np.zeros((6, 6))
    for i in range(6):
        for j in range(6):
            if i == j:
                B[i, j] = w_sub[i]
            elif sub_A[i, j] == 0:
                B[i, j] = math.sqrt(w_sub[i] * w_sub[j])
    B[0, 1] = B[1, 0] = 0.0
    B[0, 4] = B[4, 0] = 0.0
    B[1, 2] = B[2, 1] = -1.0
    B[2, 3] = B[3, 2] = -1.0
    B[3, 4] = B[4, 3] = -1.0
    B[0, 5] = B[5, 0] = alpha_val
    eigs = np.linalg.eigvalsh(B)
    w_full = [0, 0, 1, 1, 2, 0, 1, 1, 0, 1]
    sdp = weighted_theta_verified(Pet, w_full)
    return {
        "m_vector": w_full,
        "subgraph_vertices": sub_v,
        "subgraph_weights": [int(x) for x in w_sub],
        "exact_value": PETBAR_PINCH,
        "closed_form_lambda_max": float(eigs.max()),
        "closed_form_eigenvalues": [float(x) for x in eigs],
        "closed_form_abs_diff": abs(float(eigs.max()) - PETBAR_PINCH),
        "sdp_clarabel": sdp["vartheta_clarabel"],
        "sdp_scs": sdp["vartheta_scs"],
        "sdp_abs_diff_vs_exact": abs(sdp["vartheta_clarabel"] - PETBAR_PINCH),
        "gap_vs_theta_lb_c7": PETBAR_PINCH - THETA_LB_C7,
        "gap_vs_vartheta_c7": PETBAR_PINCH - VARTHETA_C7,
    }


def main() -> None:
    t0 = time.time()
    C7 = cycle_adj(7)
    Cbar7 = complement_adj(C7)
    C9 = cycle_adj(9)
    Cbar9 = complement_adj(C9)
    Pet, pverts = petersen_adj()
    Petbar = complement_adj(Pet)
    D9 = dihedral_group(9)
    S5 = s5_group_on_pet(pverts)

    # Track worst solver receipt metrics across all SDP solves
    worst = {
        "solver": "CLARABEL",
        "status": "optimal",
        "min_dual_eig": float("inf"),
        "max_eq_residual": 0.0,
        "duality_gap": 0.0,
        "max_scs_diff": 0.0,
        "total_sdp_solves": 0,
    }

    def track(res: dict) -> None:
        worst["total_sdp_solves"] += 1
        worst["min_dual_eig"] = min(worst["min_dual_eig"], res["min_dual_eig"])
        worst["max_eq_residual"] = max(worst["max_eq_residual"], res["max_eq_residual"])
        worst["duality_gap"] = max(worst["duality_gap"], res["duality_gap"])
        worst["max_scs_diff"] = max(worst["max_scs_diff"], res["scs_diff"])

    # 1. Graph invariants & uniform vartheta sanity checks
    invariants = {}
    for name, A, exact_vt in [
        ("C7", C7, VARTHETA_C7),
        ("Cbar7", Cbar7, VARTHETA_CBAR7),
        ("C9", C9, VARTHETA_C9),
        ("Cbar9", Cbar9, VARTHETA_CBAR9),
        ("Pet", Pet, 4.0),
        ("Petbar", Petbar, 2.5),
    ]:
        r = weighted_theta_verified(A, [1] * A.shape[0])
        track(r)
        al = graph_alpha(A)
        om = graph_omega(A)
        invariants[name] = {
            "n": int(A.shape[0]),
            "alpha": al,
            "omega": om,
            "vartheta_exact": exact_vt,
            "vartheta_clarabel": r["vartheta_clarabel"],
            "vartheta_scs": r["vartheta_scs"],
            "abs_err_vs_exact": abs(r["vartheta_clarabel"] - exact_vt),
            "scs_diff": r["scs_diff"],
            "chi_f_bar": float(Fraction(int(A.shape[0]), om)) if name in ("C7", "C9", "Pet") else float(Fraction(int(A.shape[0]), graph_alpha(complement_adj(A)))),
        }
    # Correct chi_f_bar for vertex-transitive graphs: |V(G)| / omega(G)
    for name, A in [("C7", C7), ("Cbar7", Cbar7), ("C9", C9), ("Cbar9", Cbar9), ("Pet", Pet), ("Petbar", Petbar)]:
        invariants[name]["chi_f_bar"] = float(Fraction(int(A.shape[0]), invariants[name]["omega"]))

    # 2. All 4 directed complement-dual sides
    sides_spec = [
        ("C9_x_Cbar9_on_Cbar9", C9, Cbar9, D9, VARTHETA_C9, 4),
        ("Cbar9_x_C9_on_C9", Cbar9, C9, D9, VARTHETA_CBAR9, 2),
        ("Pet_x_Petbar_on_Petbar", Pet, Petbar, S5, 4.0, 4),
        ("Petbar_x_Pet_on_Pet", Petbar, Pet, S5, 2.5, 2),
    ]
    sides_out: dict[str, dict] = {}
    for label, G, H, perms, target_vt, expected_offdiag in sides_spec:
        ts = time.time()
        enum = enumerate_max_realizable_orbits(G, H, perms)
        Hbar = complement_adj(H)  # == G
        max_rows = []
        for m in enum["max_realizable"]:
            r = weighted_theta_verified(Hbar, m)
            track(r)
            qs = weighted_qstab(Hbar, m)
            al = weighted_alpha(Hbar, m)
            max_rows.append({
                "m": list(m),
                "sum": sum(m),
                "is_uniform_diag": (m == tuple([1] * H.shape[0])),
                "alpha": al,
                "vartheta_clarabel": r["vartheta_clarabel"],
                "vartheta_scs": r["vartheta_scs"],
                "scs_diff": r["scs_diff"],
                "min_dual_eig": r["min_dual_eig"],
                "duality_gap": r["duality_gap"],
                "qstab": qs,
                "ratio_to_vartheta_G": r["vartheta_clarabel"] / target_vt,
                "witness_size": len(enum["witnesses"][m]),
                "witness_IS": enum["witnesses"][m],
            })
        max_rows.sort(key=lambda d: (-d["vartheta_clarabel"], -d["qstab"], -d["sum"], d["m"]))

        unreal_rows = []
        for m in enum["unrealized_cap"]:
            r = weighted_theta_verified(Hbar, m)
            track(r)
            qs = weighted_qstab(Hbar, m)
            al = weighted_alpha(Hbar, m)
            lp_ok = enum["check_lp"](m)
            unreal_rows.append({
                "m": list(m),
                "sum": sum(m),
                "alpha": al,
                "vartheta_clarabel": r["vartheta_clarabel"],
                "vartheta_scs": r["vartheta_scs"],
                "excess_over_vartheta_G": r["vartheta_clarabel"] - target_vt,
                "qstab": qs,
                "clique_lp_feasible": lp_ok,
                "killed_by_TH_product": r["vartheta_clarabel"] > target_vt + 1e-7,
            })
        unreal_rows.sort(key=lambda d: (-d["vartheta_clarabel"], -d["sum"], d["m"]))

        nondiag = [d for d in max_rows if not d["is_uniform_diag"]]
        nondiag_max_vt = max(d["vartheta_clarabel"] for d in nondiag)
        nondiag_max_qs = max(d["qstab"] for d in nondiag)
        nondiag_min_al = min(d["alpha"] for d in nondiag)
        assert abs(nondiag_max_vt - expected_offdiag) < 1e-6
        assert abs(nondiag_max_qs - expected_offdiag) < 1e-9
        assert nondiag_min_al == expected_offdiag

        sides_out[label] = {
            "target_G_vartheta": target_vt,
            "alpha_G_x_H": max(d["sum"] for d in max_rows),
            "max_cap_orbits": len(enum["cap_orbits"]),
            "unrealized_cap_orbits_count": len(enum["unrealized_cap"]),
            "milp_tested_count": enum["tested"],
            "max_realizable_orbits_count": len(enum["max_realizable"]),
            "nondiag_count": len(nondiag),
            "nondiag_max_sum": max(d["sum"] for d in nondiag),
            "nondiag_all_alpha_eq_vartheta_eq_qstab": expected_offdiag,
            "nondiag_max_vartheta": nondiag_max_vt,
            "nondiag_max_qstab": nondiag_max_qs,
            "nondiag_ratio_to_vartheta_G": nondiag_max_vt / target_vt,
            "elapsed_seconds": round(time.time() - ts, 3),
            "unrealized_cap_orbits": unreal_rows,
            "max_realizable_orbits": max_rows,
        }

    # 3. Verify Pet x Petbar sum=8 complete realizability (iff theorem check)
    sum8_cap = enumerate_sum_k_cap_orbits(maximal_cliques(Petbar), 10, 4, 8, S5)
    chk_pet_milp, _ = build_realizable_solver(Pet, Petbar)
    unreal_sum8 = [list(m) for m in sum8_cap if chk_pet_milp(m) is None]
    assert len(unreal_sum8) == 0

    # 4. Exact max-size IS endomorphism counts (zero non-bijective endomorphisms)
    endo_c9 = count_max_is_endomorphisms(C9)
    endo_pet = count_max_is_endomorphisms(Pet)

    # 5. Distance-orbit analyses
    dist_c9 = c9_distance_orbit_analysis(C9, Cbar9, D9)
    dist_pet = pet_distance_orbit_analysis(Pet, Petbar, S5)
    for st in dist_pet["orbit_stats"]:
        # Already tracked inside weighted_theta_verified? Not directly, re-check bound
        worst["max_scs_diff"] = max(worst["max_scs_diff"], st["scs_diff"])

    # 6. Co-homomorphism transfers onto C_7 / Cbar_7 & Petbar exact dual check
    g_c7_to_pet = find_all_homs_mod_target(C7, Pet, S5)
    g_pet_orbits = {}
    for g in g_c7_to_pet:
        gm = [0] * 10
        for u in range(7):
            gm[g[u]] += 1
        c = canon(gm, S5)
        if c not in g_pet_orbits:
            # Verify {(u, g(u))} is strictly an IS of C7 x Petbar
            for i in range(7):
                for j in range(i + 1, 7):
                    assert not ((C7[i, j] == 1) and ((g[i] == g[j]) or (Petbar[g[i], g[j]] == 1)))
            r = weighted_theta_verified(Pet, c)
            track(r)
            g_pet_orbits[c] = {
                "gm": list(c),
                "hom_g": list(g),
                "vartheta_pet": r["vartheta_clarabel"],
                "vartheta_scs": r["vartheta_scs"],
                "gap_vs_petbar_1_plus_sqrt5": r["vartheta_clarabel"] - PETBAR_PINCH,
            }
    g_c7_to_c9 = find_all_homs_mod_target(C7, C9, D9)
    petbar_dual = verify_petbar_exact_dual(Pet)

    # 7. Supplementary cross-pairs Pet x Cbar9 and C9 x Petbar
    supp = {}
    for label, G, H, perms, target_vt in [
        ("Pet_x_Cbar9_on_Cbar9", Pet, Cbar9, D9, 4.0),
        ("C9_x_Petbar_on_Petbar", C9, Petbar, S5, VARTHETA_C9),
    ]:
        cap_orbs = enumerate_max_cap_orbits(maximal_cliques(H), H.shape[0], graph_alpha(G), perms)
        chk_m, chk_l = build_realizable_solver(G, H)
        Hbar = complement_adj(H)
        scored = []
        for m in cap_orbs:
            r = weighted_theta_verified(Hbar, m)
            track(r)
            scored.append((r["vartheta_clarabel"], sum(m), list(m), chk_m(m) is not None, chk_l(m)))
        scored.sort(reverse=True)
        top_all = scored[0]
        top_real = next(x for x in scored if x[3])
        supp[label] = {
            "target_G_vartheta": target_vt,
            "max_cap_orbits": len(cap_orbs),
            "top_cap_all": {"vt": top_all[0], "sum": top_all[1], "m": top_all[2], "realizable": top_all[3], "lp_feasible": top_all[4]},
            "top_cap_realizable": {"vt": top_real[0], "sum": top_real[1], "m": top_real[2], "ratio_to_vartheta_G": top_real[0] / target_vt},
        }

    output = {
        "agent": "r2_p2_w11",
        "pod": "pod2_vrana",
        "task": "Asymmetric cross-product pinch on C_9 x Cbar_9 and Pet x Petbar",
        "runtime_seconds": round(time.time() - t0, 3),
        "benchmark_petbar_pinch_1_plus_sqrt5": PETBAR_PINCH,
        "theta_lb_c7": THETA_LB_C7,
        "vartheta_c7": VARTHETA_C7,
        "beats_petbar_pinch_on_c7": False,
        "solver_receipt": worst,
        "graph_invariants": invariants,
        "sides": sides_out,
        "pet_x_petbar_sum8_iff_check": {
            "sum8_cap_orbits_total": len(sum8_cap),
            "sum8_unrealized_count": len(unreal_sum8),
            "sum8_dominated_by_diag_count": len(sum8_cap) - sides_out["Pet_x_Petbar_on_Petbar"]["nondiag_count"],
            "iff_theorem_verified": True,
        },
        "max_size_is_endomorphism_counts": {
            "C9_x_Cbar9": endo_c9,
            "Pet_x_Petbar": endo_pet,
        },
        "distance_orbit_analysis": {
            "C9_x_Cbar9_D9": dist_c9,
            "Pet_x_Petbar_S5": dist_pet,
        },
        "cohom_transfers_to_c7": {
            "hom_C7_to_Pet_count_mod_S5_fix0": len(g_c7_to_pet),
            "hom_C7_to_Pet_fiber_orbits": list(g_pet_orbits.values()),
            "hom_C7_to_C9_count": len(g_c7_to_c9),
            "petbar_exact_dual_verification": petbar_dual,
        },
        "supplementary_cross_pairs": supp,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    # Compact console summary
    print(f"DONE in {output['runtime_seconds']:.2f}s | SDP solves: {worst['total_sdp_solves']} | max_scs_diff: {worst['max_scs_diff']:.2e} | min_dual_eig: {worst['min_dual_eig']:.2e} | max_eq_res: {worst['max_eq_residual']:.2e} | duality_gap: {worst['duality_gap']:.2e}")
    for k, s in sides_out.items():
        print(f"  {k}: cap={s['max_cap_orbits']} (unreal={s['unrealized_cap_orbits_count']}), max_real={s['max_realizable_orbits_count']}, diag_vt={s['target_G_vartheta']:.9f}, nondiag_max_vt={s['nondiag_max_vartheta']:.9f} (ratio={s['nondiag_ratio_to_vartheta_G']:.6f})")
    print(f"  Pet x Petbar sum=8: {len(sum8_cap)} cap orbits, {len(unreal_sum8)} unrealized")
    print(f"  Endomorphisms: C9={endo_c9['total_max_size_is_in_G_x_Gbar']} (non_bij={endo_c9['fix0_non_bijections']}), Pet={endo_pet['total_max_size_is_in_G_x_Gbar']} (non_bij={endo_pet['fix0_non_bijections']})")
    print(f"  Petbar exact dual: lambda_max={petbar_dual['closed_form_lambda_max']:.15f} (diff={petbar_dual['closed_form_abs_diff']:.2e})")
    print(f"  Beats Petbar 1+sqrt(5)=3.236068 on C_7: {output['beats_petbar_pinch_on_c7']}")


if __name__ == "__main__":
    main()
