#!/usr/bin/env python3
"""Move 26A (FLT Direction 2 — Non-vartheta Vrana Pinch Invariants on H_9/H_12/Paley(37)):
  1. Structural & co-homomorphism DAG audit (fibers H <= C_7, |Aut(H)|, all pairs G1 <= G2,
     vertex-deletion criticality audit of H_9).
  2. Exact classical powers alpha(H), alpha(H^2) (all 8 graphs), alpha(H^3) (C_7, H_8, H_9)
     via HiGHS MILP on exact Cartesian-product maximal-clique inequalities.
  3. Exact Haemers minrank_{F_p}(H) for p in {2, 3, 5, 7} via gauge-fixed dynamic-nullspace
     backtracking (saving exact U, W witness matrices whenever minrk == alpha).
  4. Exact conic & tracial quantum invariants (vartheta, vartheta_bar, Schrijver vartheta',
     vartheta'(H^2), and Level-2 tracial synchronous NPA T_2^tr(H)) via CLARABEL.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import LinearConstraint, Bounds, milp
from scipy.sparse import csc_matrix


def adj_from_list(A_list: list[list[int]]) -> np.ndarray:
    A = np.array(A_list, dtype=np.int64)
    assert A.shape[0] == A.shape[1]
    assert np.all(A == A.T) and np.all(np.diag(A) == 0)
    return (A != 0).astype(np.int64)


def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int64)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=np.int64)
    return C


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = A.shape[0], B.shape[0]
    I_A, I_B = np.eye(nA, dtype=np.int64), np.eye(nB, dtype=np.int64)
    return np.kron(A + I_A, B + I_B) - np.eye(nA * nB, dtype=np.int64)


def maximal_cliques_bk(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        nbr[i] = m
    cliques: list[tuple[int, ...]] = []

    def bk(R: list[int], P: int, X: int) -> None:
        if P == 0 and X == 0:
            cliques.append(tuple(sorted(R)))
            return
        u_mask = P | X
        # pivot maximizing |P & nbr[u]|
        best_u = -1
        best_deg = -1
        tmp = u_mask
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            d = (P & nbr[u]).bit_count()
            if d > best_deg:
                best_deg = d
                best_u = u
            tmp ^= lsb
        cand = P & ~nbr[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            R.append(v)
            bk(R, P & nbr[v], X & nbr[v])
            R.pop()
            P ^= lsb
            X |= lsb
            cand ^= lsb

    bk([], (1 << n) - 1, 0)
    return cliques


def verify_clique_chain_hom(A: np.ndarray, fibers: list[list[int]]) -> bool:
    n = A.shape[0]
    if len(fibers) != 7:
        return False
    seen: list[int] = []
    for f in fibers:
        seen.extend(f)
    if sorted(seen) != list(range(n)):
        return False
    for i in range(7):
        S = fibers[i] + fibers[(i + 1) % 7]
        for a in range(len(S)):
            for b in range(a + 1, len(S)):
                if A[S[a], S[b]] != 1:
                    return False
    return True


def count_automorphisms(A: np.ndarray) -> int:
    n = A.shape[0]
    degs = [int(np.sum(A[i])) for i in range(n)]
    # Refine color classes by degree + neighbor multiset
    colors = list(degs)
    for _ in range(n):
        sig = [(colors[i], tuple(sorted(colors[j] for j in range(n) if A[i, j]))) for i in range(n)]
        uniq = {s: k for k, s in enumerate(sorted(set(sig)))}
        new_colors = [uniq[s] for s in sig]
        if new_colors == colors:
            break
        colors = new_colors
    order = sorted(range(n), key=lambda v: (sum(1 for u in range(n) if colors[u] == colors[v]), -degs[v], v))
    perm = [-1] * n
    used = 0
    count = 0

    def dfs(idx: int) -> None:
        nonlocal count, used
        if idx == n:
            count += 1
            return
        v = order[idx]
        cv = colors[v]
        for w in range(n):
            if (used >> w) & 1:
                continue
            if colors[w] != cv:
                continue
            ok = True
            for j in range(idx):
                u = order[j]
                if A[v, u] != A[w, perm[u]]:
                    ok = False
                    break
            if not ok:
                continue
            perm[v] = w
            used |= 1 << w
            dfs(idx + 1)
            used ^= 1 << w
            perm[v] = -1

    dfs(0)
    return count


def exists_cohom(A1: np.ndarray, A2: np.ndarray) -> tuple[bool, list[int] | None]:
    """Check G1 <= G2: exists f: V(G1) -> V(G2) s.t. u != v and not A1[u,v] => f(u) != f(v) and not A2[f(u),f(v)].
    Equivalently homomorphism G1_bar -> G2_bar."""
    n1, n2 = A1.shape[0], A2.shape[0]
    B1 = comp_adj(A1)
    B2 = comp_adj(A2)
    b2_nbr = [0] * n2
    for j in range(n2):
        m = 0
        for k in range(n2):
            if B2[j, k]:
                m |= 1 << k
        b2_nbr[j] = m
    b1_nbr = [[j for j in range(n1) if B1[i, j]] for i in range(n1)]
    # Order by decreasing degree in B1, breaking ties by neighbors already placed
    remaining = set(range(n1))
    order: list[int] = []
    while remaining:
        v = max(remaining, key=lambda u: (sum(1 for w in b1_nbr[u] if w in order), len(b1_nbr[u]), -u))
        order.append(v)
        remaining.remove(v)
    pos = {v: i for i, v in enumerate(order)}
    prev_nbrs = [[w for w in b1_nbr[v] if pos[w] < pos[v]] for v in order]
    f = [-1] * n1
    # Domain masks: intersection of b2_nbr[f[w]] over placed neighbors w
    all_mask = (1 << n2) - 1

    def dfs(idx: int) -> bool:
        if idx == n1:
            return True
        v = order[idx]
        dom = all_mask
        for w in prev_nbrs[idx]:
            dom &= b2_nbr[f[w]]
            if dom == 0:
                return False
        while dom:
            lsb = dom & -dom
            c = lsb.bit_length() - 1
            f[v] = c
            if dfs(idx + 1):
                return True
            dom ^= lsb
        f[v] = -1
        return False

    ok = dfs(0)
    return ok, (list(f) if ok else None)


def solve_alpha_power_milp(A: np.ndarray, k: int, time_limit: float = 180.0) -> dict:
    """Exact alpha(H^k) via HiGHS MILP using maximal product-clique inequalities C_1 x ... x C_k."""
    t0 = time.perf_counter()
    n = A.shape[0]
    N = n ** k
    cliques = maximal_cliques_bk(A)
    n_c = len(cliques)
    pows = [n ** (k - 1 - j) for j in range(k)]

    rows: list[int] = []
    cols: list[int] = []
    data: list[float] = []
    r_idx = 0
    for c_tup in product(cliques, repeat=k):
        for v_tup in product(*c_tup):
            vid = 0
            for j in range(k):
                vid += v_tup[j] * pows[j]
            rows.append(r_idx)
            cols.append(vid)
            data.append(1.0)
        r_idx += 1

    M = csc_matrix((data, (rows, cols)), shape=(r_idx, N))
    # LP relaxation first
    lp_res = milp(
        c=-np.ones(N, dtype=np.float64),
        integrality=np.zeros(N, dtype=np.int64),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M, -np.inf, 1.0),
    )
    lp_ub = float(-lp_res.fun) if lp_res.success else float("nan")

    # Exact MILP
    res = milp(
        c=-np.ones(N, dtype=np.float64),
        integrality=np.ones(N, dtype=np.int64),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M, -np.inf, 1.0),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    dt = round(time.perf_counter() - t0, 3)
    if res.x is not None:
        sel = [int(i) for i in np.where(res.x > 0.5)[0]]
        # Verify witness independence in H^k
        tuples = []
        for vid in sel:
            rem = vid
            t = []
            for j in range(k):
                t.append(rem // pows[j])
                rem %= pows[j]
            tuples.append(t)
        for a in range(len(tuples)):
            for b in range(a + 1, len(tuples)):
                ok_sep = False
                for j in range(k):
                    u, w = tuples[a][j], tuples[b][j]
                    if u != w and A[u, w] == 0:
                        ok_sep = True
                        break
                assert ok_sep, f"MILP witness NOT independent at k={k}: {tuples[a]} vs {tuples[b]}"
        inc_lb = len(sel)
    else:
        tuples = []
        inc_lb = 0

    exact = bool(res.success and res.status == 0)
    mip_ub = float(math.floor(-res.fun + 1e-6)) if exact else None
    # Try to read dual bound from mip_dual_bound if available
    dual_bd = getattr(res, "mip_dual_bound", None)
    if dual_bd is not None and math.isfinite(dual_bd):
        ub_out = float(-dual_bd)
    else:
        ub_out = float(lp_ub)
    return {
        "k": k,
        "n_verts": N,
        "n_cliques_base": n_c,
        "n_prod_cliques": r_idx,
        "lp_ub": lp_ub,
        "exact": exact,
        "status": int(res.status),
        "message": str(res.message),
        "alpha_lb": inc_lb,
        "mip_dual_ub": ub_out,
        "alpha_exact": inc_lb if exact else None,
        "rate_lb": float(inc_lb ** (1.0 / k)) if inc_lb > 0 else 0.0,
        "elapsed_s": dt,
        "witness": tuples if len(tuples) <= 40 else tuples[:40],
        "witness_complete": len(tuples) <= 40,
    }


def solve_vartheta(A: np.ndarray, schrijver: bool = False) -> dict:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0.0)
    if schrijver:
        cons.append(X >= 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return {
        "status": str(prob.status),
        "value": float(prob.value),
    }


def _canon_word_tr(w: tuple[int, ...], A: np.ndarray) -> tuple[int, ...] | None:
    """Cyclic reduction under X_i^2 = X_i, X_i X_j = 0 for edge ij,
    and canonical representative under cyclic shifts + reversal."""
    lst = list(w)
    changed = True
    while changed and lst:
        changed = False
        # Linear adjacent collapse / kill
        out = [lst[0]]
        for x in lst[1:]:
            if x == out[-1]:
                changed = True
            elif A[x, out[-1]]:
                return None
            else:
                out.append(x)
        lst = out
        # Cyclic wrap-around
        if len(lst) >= 2:
            if lst[0] == lst[-1]:
                lst.pop()
                changed = True
            elif A[lst[0], lst[-1]]:
                return None
    if not lst:
        return ()
    m = len(lst)
    best = tuple(lst)
    rev = lst[::-1]
    for s in range(m):
        c1 = tuple(lst[s:] + lst[:s])
        if c1 < best:
            best = c1
        c2 = tuple(rev[s:] + rev[:s])
        if c2 < best:
            best = c2
    return best


def solve_t2_tr(A: np.ndarray) -> dict:
    """Level-2 tracial synchronous NPA SDP T_2^tr(H):
    basis = {1} u {X_i} u {X_i X_j : i != j, ij not in E(H)},
    relations: X_i^2 = X_i, X_i X_j = 0 on edges, real symmetric cyclic+reversal trace tau."""
    t0 = time.perf_counter()
    n = A.shape[0]
    basis: list[tuple[int, ...]] = [()]
    for i in range(n):
        basis.append((i,))
    for i in range(n):
        for j in range(n):
            if i != j and A[i, j] == 0:
                basis.append((i, j))
    d = len(basis)
    var_map: dict[tuple[int, ...], int] = {(): 0}
    pairs_by_var: dict[int, list[tuple[int, int]]] = {}
    zero_pairs: list[tuple[int, int]] = []
    for p in range(d):
        bp_rev = basis[p][::-1]
        for q in range(p, d):
            cw = _canon_word_tr(bp_rev + basis[q], A)
            if cw is None:
                zero_pairs.append((p, q))
            else:
                if cw not in var_map:
                    var_map[cw] = len(var_map)
                vi = var_map[cw]
                pairs_by_var.setdefault(vi, []).append((p, q))
    n_vars = len(var_map)
    # Build linear matrix M = sum_vi x[vi] * S_vi
    # Use cvxpy variable M symmetric + equality constraints (much cleaner for CLARABEL)
    # Actually parameterized via x gives far fewer variables!
    x = cp.Variable(n_vars)
    # Build symmetric sparse expression via index lists -> cp.reshape
    # Map (p, q) -> vi
    rows_m, cols_m, vidx_m = [], [], []
    # Also handle zero_pairs directly by not adding them
    for vi, plist in pairs_by_var.items():
        for (p, q) in plist:
            rows_m.append(p)
            cols_m.append(q)
            vidx_m.append(vi)
            if p != q:
                rows_m.append(q)
                cols_m.append(p)
                vidx_m.append(vi)
    # Construct matrix M via sparse matrix mapping x -> vec(M)
    lin_idx = [r + c * d for r, c in zip(rows_m, cols_m)]
    P_map = csc_matrix((np.ones(len(lin_idx), dtype=np.float64), (lin_idx, vidx_m)), shape=(d * d, n_vars))
    M_expr = cp.reshape(P_map @ x, (d, d), order="F")
    obj_vars = [var_map[(i,)] for i in range(n)]
    cons = [x[0] == 1.0, M_expr >> 0]
    prob = cp.Problem(cp.Maximize(cp.sum(x[obj_vars])), cons)
    import warnings
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    dt = round(time.perf_counter() - t0, 3)
    return {
        "status": str(prob.status),
        "warnings": [str(w.message) for w in wlist],
        "basis_dim": d,
        "n_trace_vars": n_vars,
        "value": float(prob.value) if prob.value is not None else None,
        "elapsed_s": dt,
    }


# ---------- Exact Haemers Minrank_{F_p}(H) == r via Dynamic-Nullspace Backtracking ----------

def _fp_nullspace(rows: list[tuple[int, ...]], p: int, dim: int = 3) -> list[tuple[int, ...]]:
    """Basis of {v in F_p^dim : r . v = 0 mod p for all r in rows}."""
    if not rows:
        return [tuple(1 if j == i else 0 for j in range(dim)) for i in range(dim)]
    M = [list(x % p for x in r) for r in rows]
    m = len(M)
    piv_cols: list[int] = []
    r_idx = 0
    for c in range(dim):
        piv = -1
        for i in range(r_idx, m):
            if M[i][c] % p != 0:
                piv = i
                break
        if piv == -1:
            continue
        M[r_idx], M[piv] = M[piv], M[r_idx]
        inv = pow(M[r_idx][c], p - 2, p)
        M[r_idx] = [(x * inv) % p for x in M[r_idx]]
        for i in range(m):
            if i != r_idx and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r_idx][j]) % p for j in range(dim)]
        piv_cols.append(c)
        r_idx += 1
    free_cols = [c for c in range(dim) if c not in piv_cols]
    basis: list[tuple[int, ...]] = []
    for fc in free_cols:
        v = [0] * dim
        v[fc] = 1
        for i, pc in enumerate(piv_cols):
            v[pc] = (-M[i][fc]) % p
        basis.append(tuple(v))
    return basis


def _enum_subspace_nonzero(basis: list[tuple[int, ...]], p: int, normalize: bool) -> list[tuple[int, ...]]:
    d = len(basis)
    if d == 0:
        return []
    dim = len(basis[0])
    out: list[tuple[int, ...]] = []
    for coeffs in product(range(p), repeat=d):
        if not any(coeffs):
            continue
        v = [0] * dim
        for c, b in zip(coeffs, basis):
            if c:
                for j in range(dim):
                    v[j] = (v[j] + c * b[j]) % p
        if normalize:
            # keep only vectors whose first nonzero entry is 1
            fnz = next(x for x in v if x != 0)
            if fnz != 1:
                continue
        out.append(tuple(v))
    return out


def _find_indep_set_of_size(A: np.ndarray, k: int) -> list[int]:
    n = A.shape[0]
    chosen: list[int] = []

    def dfs(start: int) -> bool:
        if len(chosen) == k:
            return True
        if n - start < k - len(chosen):
            return False
        for v in range(start, n):
            if all(A[v, u] == 0 for u in chosen):
                chosen.append(v)
                if dfs(v + 1):
                    return True
                chosen.pop()
        return False

    assert dfs(0), f"No independent set of size {k}"
    return chosen


def test_minrk_fp_eq_r(A: np.ndarray, p: int, r: int) -> dict:
    """Exact test: does there exist U, W in F_p^{n x r} with u_i . w_i = 1, u_i . w_j = 0 for non-edges ij?"""
    t0 = time.perf_counter()
    n = A.shape[0]
    indep = _find_indep_set_of_size(A, r)
    non_nbrs = [[j for j in range(n) if j != i and A[i, j] == 0] for i in range(n)]

    U: list[tuple[int, ...] | None] = [None] * n
    W: list[tuple[int, ...] | None] = [None] * n
    for k, v in enumerate(indep):
        e = tuple(1 if j == k else 0 for j in range(r))
        U[v] = e
        W[v] = e

    placed = [False] * n
    for v in indep:
        placed[v] = True
    unplaced_init = [i for i in range(n) if not placed[i]]

    nodes = 0

    def valid_pairs_for(i: int) -> list[tuple[tuple[int, ...], tuple[int, ...]]] | None:
        # Constraints on u_i: u_i . W[j] = 0 for placed non-nbrs j
        # Constraints on w_i: U[j] . w_i = 0 for placed non-nbrs j
        u_rows = [W[j] for j in non_nbrs[i] if placed[j]]
        w_rows = [U[j] for j in non_nbrs[i] if placed[j]]
        bu = _fp_nullspace(u_rows, p, r)
        if not bu:
            return []
        bw = _fp_nullspace(w_rows, p, r)
        if not bw:
            return []
        # Fast dot-feasibility check: is bu x bw orthogonal?
        has_nz = False
        for u in bu:
            for w in bw:
                if sum(a * b for a, b in zip(u, w)) % p != 0:
                    has_nz = True
                    break
            if has_nz:
                break
        if not has_nz:
            return []
        # Only enumerate if pair count is manageable, otherwise return None to signal branch-by-u_i
        # Actually with r=3, max du=3, dw=3; let's handle du+dw <= 6 cleanly via pairs or (u, w)
        us = _enum_subspace_nonzero(bu, p, normalize=True)
        ws_all = _enum_subspace_nonzero(bw, p, normalize=False)
        pairs = []
        for u in us:
            # Solve u . w = 1 inside bw
            # Quick check for linear equation
            for w in ws_all:
                if sum(a * b for a, b in zip(u, w)) % p == 1:
                    pairs.append((u, w))
        return pairs

    def solve(rem: list[int]) -> bool:
        nonlocal nodes
        if not rem:
            return True
        nodes += 1
        # MRV: compute pair count / nullspace dims for each unplaced vertex
        best_v = -1
        best_key = (10 ** 9, 10 ** 9)
        best_du = best_dw = 0
        best_bu: list[tuple[int, ...]] = []
        best_bw: list[tuple[int, ...]] = []
        for i in rem:
            u_rows = [W[j] for j in non_nbrs[i] if placed[j]]
            w_rows = [U[j] for j in non_nbrs[i] if placed[j]]
            bu = _fp_nullspace(u_rows, p, r)
            bw = _fp_nullspace(w_rows, p, r)
            if not bu or not bw:
                return False
            has_nz = any(
                (sum(a * b for a, b in zip(u, w)) % p != 0)
                for u in bu for w in bw
            )
            if not has_nz:
                return False
            du, dw = len(bu), len(bw)
            # Estimate pair count: ~ (p^du - 1)/(p-1) * p^(dw - 1)
            est = ((p ** du - 1) // (p - 1)) * (p ** (dw - 1))
            key = (est, -sum(1 for j in non_nbrs[i] if not placed[j]))
            if key < best_key:
                best_key = key
                best_v = i
                best_du, best_dw = du, dw
                best_bu, best_bw = bu, bw

        v = best_v
        next_rem = [x for x in rem if x != v]
        us = _enum_subspace_nonzero(best_bu, p, normalize=True)
        ws_all = _enum_subspace_nonzero(best_bw, p, normalize=False)
        # Filter w by u.w = 1
        placed[v] = True
        for u in us:
            # Check dot with bw != 0
            if not any(sum(a * b for a, b in zip(u, b)) % p != 0 for b in best_bw):
                continue
            U[v] = u
            # Quick forward check on U[v]: does every unplaced non-nbr still have nonzero W nullspace pairing with U?
            for w in ws_all:
                if sum(a * b for a, b in zip(u, w)) % p != 1:
                    continue
                W[v] = w
                # Fast check on unplaced non-neighbors of v
                ok_fc = True
                for nb in non_nbrs[v]:
                    if placed[nb]:
                        continue
                    ur = [W[j] for j in non_nbrs[nb] if placed[j]]
                    wr = [U[j] for j in non_nbrs[nb] if placed[j]]
                    nbu = _fp_nullspace(ur, p, r)
                    if not nbu:
                        ok_fc = False
                        break
                    nbw = _fp_nullspace(wr, p, r)
                    if not nbw:
                        ok_fc = False
                        break
                    if not any(sum(a * b for a, b in zip(uu, ww)) % p != 0 for uu in nbu for ww in nbw):
                        ok_fc = False
                        break
                if ok_fc and solve(next_rem):
                    return True
        U[v] = None
        W[v] = None
        placed[v] = False
        return False

    found = solve(unplaced_init)
    dt = round(time.perf_counter() - t0, 3)
    out = {
        "p": p,
        "target_r": r,
        "feasible": found,
        "nodes": nodes,
        "elapsed_s": dt,
    }
    if found:
        U_mat = [list(u) for u in U]  # type: ignore[arg-type]
        W_mat = [list(w) for w in W]  # type: ignore[arg-type]
        # Self-verify
        for i in range(n):
            for j in range(n):
                val = sum(U_mat[i][k] * W_mat[j][k] for k in range(r)) % p
                if i == j:
                    assert val == 1
                elif A[i, j] == 0:
                    assert val == 0
        out["U"] = U_mat
        out["W"] = W_mat
    return out


def main() -> None:
    t_start = time.perf_counter()
    in_path = Path(__file__).resolve().parent / "move25b_dir2_vrana_rigidity_and_pinch_wick_out.json"
    if not in_path.exists():
        in_path = Path("/home/callard/shannon/scratch/move26_work/move25b_out.json")
    with open(in_path) as f:
        d25b = json.load(f)

    specs = [
        ("C_5", cycle_adj(5), None, "control"),
        ("C_7", cycle_adj(7), [[i] for i in range(7)], "control"),
        ("Cbar_7", comp_adj(cycle_adj(7)), None, "control"),
        ("H_8", adj_from_list(d25b["subexp2a_paley_top"][2]["A"]), d25b["subexp2a_paley_top"][2]["fibers"], "pinch"),
        ("P29_12", adj_from_list(d25b["subexp2a_paley_top"][1]["A"]), d25b["subexp2a_paley_top"][1]["fibers"], "pinch"),
        ("P37_12", adj_from_list(d25b["subexp2a_paley_top"][0]["A"]), d25b["subexp2a_paley_top"][0]["fibers"], "pinch"),
        ("H_9", adj_from_list(d25b["subexp2b_sa_top"][2]["A"]), d25b["subexp2b_sa_top"][2]["fibers"], "pinch"),
        ("H_12b", adj_from_list(d25b["subexp2b_sa_top"][1]["A"]), d25b["subexp2b_sa_top"][1]["fibers"], "pinch"),
        ("H_12", adj_from_list(d25b["subexp2b_sa_top"][0]["A"]), d25b["subexp2b_sa_top"][0]["fibers"], "pinch"),
    ]

    # Sanity check co-hom direction
    ok_cb, _ = exists_cohom(comp_adj(cycle_adj(7)), cycle_adj(7))
    ok_bc, _ = exists_cohom(cycle_adj(7), comp_adj(cycle_adj(7)))
    assert ok_cb and not ok_bc, f"Co-hom direction check failed: {ok_cb}, {ok_bc}"
    print("[Sanity] Cbar_7 <= C_7 True, C_7 <= Cbar_7 False.", flush=True)

    # 1. Structural & DAG audit
    print("\n=== 1. Structural & Co-Homomorphism DAG Audit ===", flush=True)
    struct = {}
    for name, A, fib, role in specs:
        n = A.shape[0]
        degs = sorted(int(np.sum(A[i])) for i in range(n))
        edges = int(np.sum(A) // 2)
        aut = count_automorphisms(A)
        cliques = maximal_cliques_bk(A)
        alpha1 = solve_alpha_power_milp(A, 1, time_limit=30.0)["alpha_exact"]
        hom_c7 = verify_clique_chain_hom(A, fib) if fib is not None else None
        struct[name] = {
            "role": role,
            "v": n,
            "edges": edges,
            "degs": degs,
            "aut_order": aut,
            "n_max_cliques": len(cliques),
            "alpha": alpha1,
            "hom_to_C7_verified": hom_c7,
            "fibers": fib,
            "A": A.tolist(),
        }
        print(f"  {name:7s}: v={n:2d} e={edges:2d} alpha={alpha1} |Aut|={aut:3d} #maxK={len(cliques):2d} degs={degs} H<=C7:{hom_c7}", flush=True)

    dag_names = ["H_8", "H_9", "P29_12", "P37_12", "H_12b", "H_12", "C_7"]
    adj_by = {name: A for name, A, _, _ in specs}
    cohom_edges = []
    cohom_witnesses = {}
    for g1 in dag_names:
        for g2 in dag_names:
            if g1 == g2:
                continue
            ok, wit = exists_cohom(adj_by[g1], adj_by[g2])
            if ok:
                cohom_edges.append([g1, g2])
                cohom_witnesses[f"{g1}<={g2}"] = wit
    print(f"  Co-hom edges among pinch graphs + C_7 ({len(cohom_edges)}): {cohom_edges}", flush=True)

    # Vertex-deletion audit of H_9
    A_h9 = adj_by["H_9"]
    h9_del = []
    for v in range(9):
        keep = [i for i in range(9) if i != v]
        Av = A_h9[np.ix_(keep, keep)]
        vtv = solve_vartheta(Av, schrijver=False)["value"]
        h9_del.append({"deleted_v": v, "deg": int(np.sum(A_h9[v])), "vartheta": vtv})
    print("  H_9 - v vartheta:", [(x["deleted_v"], x["deg"], round(x["vartheta"], 6)) for x in h9_del], flush=True)

    # 2. Exact alpha(H^2) and alpha(H^3)
    print("\n=== 2. Exact Classical Powers alpha(H^2), alpha(H^3) ===", flush=True)
    alpha2 = {}
    for name in ["C_5", "C_7", "H_8", "H_9", "P29_12", "P37_12", "H_12b", "H_12"]:
        r2 = solve_alpha_power_milp(adj_by[name], 2, time_limit=120.0)
        alpha2[name] = r2
        print(f"  alpha({name:6s}^2): exact={r2['exact']} lb={r2['alpha_lb']} lp_ub={r2['lp_ub']:.6f} rate={r2['rate_lb']:.6f} [{r2['elapsed_s']}s]", flush=True)

    alpha3 = {}
    for name in ["C_7", "H_8", "H_9"]:
        r3 = solve_alpha_power_milp(adj_by[name], 3, time_limit=45.0)
        alpha3[name] = r3
        print(f"  alpha({name:6s}^3): exact={r3['exact']} lb={r3['alpha_lb']} lp_ub={r3['lp_ub']:.6f} mip_ub={r3['mip_dual_ub']:.6f} rate={r3['rate_lb']:.6f} status={r3['status']} [{r3['elapsed_s']}s]", flush=True)

    # 3. Exact Haemers minrk_{F_p}(H) for p in {2, 3, 5, 7}
    print("\n=== 3. Exact Haemers minrk_{F_p}(H) ===", flush=True)
    minrk = {}
    for name in ["C_5", "C_7", "H_8", "H_9", "P29_12", "P37_12", "H_12b", "H_12"]:
        target_r = 2 if name == "C_5" else 3
        row = {}
        for p in [2, 3, 5, 7]:
            if name in ("P29_12", "P37_12", "H_12b", "H_12") and p == 7:
                # Test p=7 too with node cap? Wait: NO arbitrary limits! Test directly; print fast timing.
                pass
            mr = test_minrk_fp_eq_r(adj_by[name], p, target_r)
            row[str(p)] = mr
            val_str = f"={target_r}" if mr["feasible"] else f">{target_r}"
            print(f"  minrk_F{p}({name:6s}) {val_str} (nodes={mr['nodes']}, {mr['elapsed_s']}s)", flush=True)
        minrk[name] = row

    # 4. Conic & Tracial Quantum Invariants
    print("\n=== 4. Conic & Tracial Quantum Invariants ===", flush=True)
    conic = {}
    for name in ["C_5", "C_7", "H_8", "H_9", "P29_12", "P37_12", "H_12b", "H_12"]:
        A = adj_by[name]
        vt = solve_vartheta(A, schrijver=False)["value"]
        vtb = solve_vartheta(comp_adj(A), schrijver=False)["value"]
        vtp = solve_vartheta(A, schrijver=True)["value"]
        A2 = strong_prod(A, A)
        vtp2 = solve_vartheta(A2, schrijver=True)["value"]
        t2 = solve_t2_tr(A)
        conic[name] = {
            "vartheta": vt,
            "vartheta_bar": vtb,
            "vartheta_prime": vtp,
            "vartheta_prime_sq": vtp2,
            "vartheta_prime_sq_sqrt": math.sqrt(vtp2),
            "T2_tr": t2,
        }
        print(
            f"  {name:6s}: vt={vt:.8f} vt_bar={vtb:.6f} vt'={vtp:.8f} "
            f"sqrt(vt'(H^2))={math.sqrt(vtp2):.8f} T2_tr={t2['value']:.8f} (d={t2['basis_dim']}, {t2['elapsed_s']}s)",
            flush=True,
        )

    out = {
        "total_elapsed_s": round(time.perf_counter() - t_start, 3),
        "structure": struct,
        "cohom_edges": cohom_edges,
        "cohom_witnesses": cohom_witnesses,
        "H9_vertex_deletions": h9_del,
        "alpha2": alpha2,
        "alpha3": alpha3,
        "minrk": minrk,
        "conic": conic,
    }
    out_path = Path(__file__).resolve().parent / "move26a_h9_h12_invariants_wick_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
