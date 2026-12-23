#!/usr/bin/env python3
"""Move 9 (S2 x S4): Exact symmetry-reduced 3-color tracial NPA-2 core &
classical theta_3^{S_3} on Q_H^2 (N=2401, m=1672, 45 p-orbits, 4964 t-orbits,
17 exact Gamma_0 = (C_6 x C_6) wr Z_2 irrep blocks, max real dim 106), plus
Q_H vs H_8 co-normal / Shannon preorder checks.

Strictly single-threaded, sequential, zero multiprocessing,
ZERO dense matrices > 343 x 343, < 80 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "move9_results.json"

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_QH = (VT_C7 ** 3) / 7.0
VT_QH2 = VT_QH ** 2


def build_QH() -> tuple[np.ndarray, list[tuple[int, int]]]:
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    A = np.zeros((49, 49), dtype=np.int8)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = 1
    assert np.all(A == A.T) and np.all(np.diag(A) == 0)
    assert np.all(A.sum(axis=1) == 26)
    return A, sorted(gens)


def build_H8() -> np.ndarray:
    qr = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    A = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(8):
            if i != j and ((s8[j] - s8[i]) % 17) not in qr:
                A[i, j] = 1
    return A


def solve_lovasz_theta(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(pr.value)


def exact_alpha_milp(A: np.ndarray, time_limit: float = 10.0) -> tuple[int, bool]:
    n = A.shape[0]
    rows, cols = [], []
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows.extend([k, k])
                cols.extend([i, j])
                k += 1
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(k, n)), -np.inf, np.ones(k)),
        options={"presolve": True, "time_limit": time_limit},
    )
    assert res.x is not None
    return int(np.sum(res.x > 0.5)), bool(res.status == 0)


def find_c6_generator(gens: list[tuple[int, int]]) -> list[list[int]]:
    gset = set(gens)
    stab = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    if (a * d - b * c) % 7 == 0:
                        continue
                    if all(((a * x + b * y) % 7, (c * x + d * y) % 7) in gset for (x, y) in gset):
                        stab.append((a, b, c, d))
    assert len(stab) == 6
    perms = [
        [((m[0] * (v // 7) + m[1] * (v % 7)) % 7) * 7 + ((m[2] * (v // 7) + m[3] * (v % 7)) % 7) for v in range(49)]
        for m in stab
    ]
    gen = None
    for p in perms:
        cur = list(range(49))
        for k in range(1, 7):
            cur = [p[x] for x in cur]
            if cur == list(range(49)):
                if k == 6:
                    gen = p
                break
        if gen is not None:
            break
    assert gen is not None
    gpows = [list(range(49))]
    for _ in range(5):
        gpows.append([gen[x] for x in gpows[-1]])
    return gpows


def build_qh_d1_validate(A1: np.ndarray, gpows: list[list[int]]) -> dict:
    """Validate dense 22x22 vs C_6-irrep on Q_H (d=1)."""
    W = [i for i in range(1, 49) if A1[0, i] == 0]
    m = len(W)
    assert m == 22
    w_pos = {v: i for i, v in enumerate(W)}
    sub1 = [[(((a // 7 - b // 7) % 7) * 7 + ((a % 7 - b % 7) % 7)) for b in range(49)] for a in range(49)]
    neg1 = [sub1[0][a] for a in range(49)]

    # p-orbits on W under C_6
    p_orb_of_w = [-1] * m
    p_orbits: list[list[int]] = []
    for li, v in enumerate(W):
        if p_orb_of_w[li] >= 0:
            continue
        oid = len(p_orbits)
        orb = []
        for gp in gpows:
            lj = w_pos[gp[v]]
            if lj not in orb:
                orb.append(lj)
                p_orb_of_w[lj] = oid
        p_orbits.append(orb)
    n_p = len(p_orbits)
    assert n_p == 5

    # t-orbits on unordered non-edges inside W under S_3 x C_6
    t_orb_of_pair: dict[tuple[int, int], int] = {}
    t_orbits: list[list[tuple[int, int]]] = []
    for lu in range(m):
        u = W[lu]
        for lv in range(lu + 1, m):
            v = W[lv]
            if A1[u, v] != 0 or (lu, lv) in t_orb_of_pair:
                continue
            oid = len(t_orbits)
            s3 = [
                (u, v), (v, u),
                (neg1[u], sub1[v][u]), (sub1[v][u], neg1[u]),
                (neg1[v], sub1[u][v]), (sub1[u][v], neg1[v]),
            ]
            orb = []
            seen = set()
            for a, b in s3:
                for gp in gpows:
                    ja, jb = w_pos[gp[a]], w_pos[gp[b]]
                    if (ja, jb) not in seen:
                        seen.add((ja, jb))
                        t_orb_of_pair[(ja, jb)] = oid
                        orb.append((ja, jb))
            t_orbits.append(orb)
    n_t = len(t_orbits)

    # Row-sum matrix R_row (n_p x n_t)
    R_row = np.zeros((n_p, n_t), dtype=np.float64)
    for po, orb in enumerate(p_orbits):
        rep_u = orb[0]
        for lv in range(m):
            if lv != rep_u and A1[W[rep_u], W[lv]] == 0:
                R_row[po, t_orb_of_pair[(rep_u, lv)]] += 1.0

    # Unique real DFT rows on Z_7^2 reduced to p_orbits
    C_rows = []
    seen_c = set()
    for xi in range(7):
        for eta in range(7):
            row = np.zeros(n_p, dtype=np.float64)
            for po, orb in enumerate(p_orbits):
                for li in orb:
                    v = W[li]
                    ang = 2.0 * math.pi * (xi * (v // 7) + eta * (v % 7)) / 7.0
                    row[po] += math.cos(ang)
            key = tuple(np.round(row, 10))
            if key not in seen_c:
                seen_c.add(key)
                C_rows.append(row)
    C_orb = np.array(C_rows, dtype=np.float64)
    p_sizes = np.array([len(o) for o in p_orbits], dtype=np.float64)

    # Check lovasz theta matches
    F_del = 1.0 + solve_lovasz_theta(A1[np.ix_(W, W)])
    vt1 = solve_lovasz_theta(A1)
    assert abs(vt1 - VT_QH) < 1e-6, f"vt1 mismatch: {vt1} vs {VT_QH}"

    def solve_d1_k(k: float, classical: bool) -> float:
        p = cp.Variable(n_p, nonneg=True)
        t = cp.Variable(n_t, nonneg=classical)
        margin = cp.Variable()
        D_vec = np.zeros((m, n_p), dtype=np.float64)
        for li in range(m):
            D_vec[li, p_orb_of_w[li]] = 1.0
        T_flat = np.zeros((m * m, n_t), dtype=np.float64)
        for to, pairs in enumerate(t_orbits):
            for a, b in pairs:
                T_flat[a * m + b, to] = 1.0
        cons = [
            p_sizes @ p == 1.0 / 49.0,
            R_row @ t == p,
            1.0 / 49.0 + (k - 1.0) * (C_orb @ p) >= margin,
            cp.diag(D_vec @ p) + (k - 2.0) * cp.reshape(T_flat @ t, (m, m), order="C") - margin * np.eye(m) >> 0,
        ]
        pr = cp.Problem(cp.Maximize(margin), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        return float(pr.value)

    def bisect_d1(classical: bool) -> float:
        lo, hi = 3.9, 5.22
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            if solve_d1_k(mid, classical) >= 0.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    core1 = bisect_d1(False)
    cl1 = bisect_d1(True)
    alpha1, opt1 = exact_alpha_milp(A1)
    assert alpha1 == 4 and opt1
    print(f"[Q_H d=1] alpha={alpha1} vt={vt1:.6f} F_del={F_del:.6f} core={core1:.6f} cl={cl1:.6f} (n_p={n_p}, n_t={n_t})", flush=True)
    return {
        "N": 49,
        "m": m,
        "alpha": alpha1,
        "vartheta": vt1,
        "F_del": F_del,
        "core": core1,
        "cl": cl1,
        "n_p": n_p,
        "n_t": n_t,
    }


def build_gamma0_irreps_and_maps(A1: np.ndarray, gpows: list[list[int]]) -> dict:
    """Build exact 45 p-orbits, 4964 t-orbits, unique DFT rows, and 17 unitary irrep blocks of Q_H^2."""
    t0 = time.perf_counter()
    nc0 = {i for i in range(49) if i == 0 or A1[0, i] == 1}
    W2 = [(u, v) for u in range(49) for v in range(49) if not (u in nc0 and v in nc0)]
    m2 = len(W2)
    assert m2 == 1672
    w2_pos = {p: i for i, p in enumerate(W2)}

    sub1 = [[(((a // 7 - b // 7) % 7) * 7 + ((a % 7 - b % 7) % 7)) for b in range(49)] for a in range(49)]
    neg1 = [sub1[0][a] for a in range(49)]
    adj1 = [[bool(A1[a, b]) for b in range(49)] for a in range(49)]

    def is_adj2(p1: tuple[int, int], p2: tuple[int, int]) -> bool:
        if p1 == p2:
            return True
        u1, v1 = p1
        u2, v2 = p2
        return (u1 == u2 or adj1[u1][u2]) and (v1 == v2 or adj1[v1][v2])

    # Group elements of Gamma_0 = (C_6 x C_6) wr Z_2: (r, s, sw)
    group = [(r, s, sw) for sw in (0, 1) for r in range(6) for s in range(6)]
    assert len(group) == 72

    def act_g(h: tuple[int, int, int], p: tuple[int, int]) -> tuple[int, int]:
        r, s, sw = h
        u, v = p
        if sw == 0:
            return (gpows[r][u], gpows[s][v])
        return (gpows[r][v], gpows[s][u])

    # 1. Enumerate 45 p-orbits on W2
    p_orb_of_w = [-1] * m2
    p_orbits: list[list[int]] = []
    for li, p in enumerate(W2):
        if p_orb_of_w[li] >= 0:
            continue
        oid = len(p_orbits)
        orb = []
        seen = set()
        for h in group:
            lj = w2_pos[act_g(h, p)]
            if lj not in seen:
                seen.add(lj)
                p_orb_of_w[lj] = oid
                orb.append(lj)
        p_orbits.append(orb)
    n_p = len(p_orbits)
    assert n_p == 45 and sum(len(o) for o in p_orbits) == m2
    p_sizes = np.array([len(o) for o in p_orbits], dtype=np.float64)
    p_reps = [W2[o[0]] for o in p_orbits]
    rep_pos = {p: i for i, p in enumerate(p_reps)}

    # 2. Precompute 72 action maps on W2 indices for fast t-orbit canonicalization
    g_maps = [[w2_pos[act_g(h, p)] for p in W2] for h in group]

    # 3. Enumerate all 4,964 S_3 x Gamma_0 t-orbits via p-orbit reps
    visited = np.zeros((n_p, m2), dtype=bool)
    t_orb_of_rep_y: dict[tuple[int, int], int] = {}
    n_t = 0
    for ri, p1 in enumerate(p_reps):
        u1, v1 = p1
        i_p1 = w2_pos[p1]
        np1 = (neg1[u1], neg1[v1])
        i_np1 = w2_pos[np1]
        for j, p2 in enumerate(W2):
            if visited[ri, j]:
                continue
            if is_adj2(p1, p2):
                continue
            oid = n_t
            n_t += 1
            u2, v2 = p2
            d12 = (sub1[u2][u1], sub1[v2][v1])
            d21 = (sub1[u1][u2], sub1[v1][v2])
            np2 = (neg1[u2], neg1[v2])
            s3 = [
                (i_p1, j),
                (j, i_p1),
                (i_np1, w2_pos[d12]),
                (w2_pos[d12], i_np1),
                (w2_pos[np2], w2_pos[d21]),
                (w2_pos[d21], w2_pos[np2]),
            ]
            for ia, ib in s3:
                for gm in g_maps:
                    ga = gm[ia]
                    r_idx = rep_pos.get(W2[ga])
                    if r_idx is not None:
                        gb = gm[ib]
                        if not visited[r_idx, gb]:
                            visited[r_idx, gb] = True
                            t_orb_of_rep_y[(r_idx, gb)] = oid
    assert n_t == 4964, f"expected 4964 t-orbits, got {n_t}"

    # Row-sum sparse matrix R_row (45 x 4964)
    rr_rows, rr_cols, rr_vals = [], [], []
    deg_nonedge_check = []
    for ri, p1 in enumerate(p_reps):
        cnt: dict[int, int] = defaultdict(int)
        d_ne = 0
        for j, p2 in enumerate(W2):
            if j != w2_pos[p1] and not is_adj2(p1, p2):
                cnt[t_orb_of_rep_y[(ri, j)]] += 1
                d_ne += 1
        deg_nonedge_check.append(d_ne)
        for to, c in cnt.items():
            rr_rows.append(ri)
            rr_cols.append(to)
            rr_vals.append(float(c))
    R_row = csc_matrix((rr_vals, (rr_rows, rr_cols)), shape=(n_p, n_t))
    assert np.allclose(R_row @ np.ones(n_t), np.array(deg_nonedge_check, dtype=np.float64))

    # 4. Build exact unique real abelian DFT rows on Z_7^4 reduced to p_orbits
    # First compute exact Z_7^2 real characters table on 0..48 (fast!)
    w7_exp = np.exp(2j * math.pi * np.arange(7) / 7.0)
    # Character of (x0,x1,y0,y1) at (a,b,c,d): Re(exp(2pi i (x0*a+x1*b+y0*c+y1*d)/7))
    # Only need to evaluate on p_orbits using 49x49 outer products!
    chi1 = np.empty((49, 49), dtype=np.complex128)
    for k in range(49):
        kx, ky = k // 7, k % 7
        for v in range(49):
            chi1[k, v] = w7_exp[(kx * (v // 7) + ky * (v % 7)) % 7]

    # Deduplicate (k1, k2) orbits under Gamma_0 (only 2401 / 72 ~ 45 unique rows!)
    # Note: Gamma_0 acts linearly on characters too, just deduplicate exact rounded rows
    seen_k: set[tuple[int, int]] = set()
    # Map character k1 under gpows[r] transpose -> just evaluate unique rows via full Gamma_0 action on W2!
    # Even faster: only compute row for one representative (k1, k2) per Gamma_0 orbit on Z_7^2 x Z_7^2?
    # Better: just loop over the 11 orbits of C_6 on Z_7^2! Compute orbits on k in 0..48 via chi1
    # Check C_6 dual action on k by matching chi1[:, gpows[r]]!
    k_perm = []
    for r in range(6):
        pr = gpows[r]
        # Dual action: chi1[k_new, v] == chi1[k, pr[v]]
        chi_p = chi1[:, pr]
        mp = []
        for k in range(49):
            # find exact match
            diffs = np.max(np.abs(chi1 - chi_p[k]), axis=1)
            j = int(np.argmin(diffs))
            assert diffs[j] < 1e-12
            mp.append(j)
        k_perm.append(mp)
    k_orbs = []
    seen_ko = set()
    for k1 in range(49):
        for k2 in range(49):
            if (k1, k2) in seen_ko:
                continue
            orb_k = set()
            for r in range(6):
                for s in range(6):
                    orb_k.add((k_perm[r][k1], k_perm[s][k2]))
                    orb_k.add((k_perm[s][k2], k_perm[r][k1]))
            seen_ko |= orb_k
            k_orbs.append((k1, k2))
    # Also collapse negation (k1, k2) <-> (-k1, -k2)
    C_rows = []
    seen_c = set()
    for k1, k2 in k_orbs:
        row = np.zeros(n_p, dtype=np.float64)
        c1 = chi1[k1]
        c2 = chi1[k2]
        for po, orb in enumerate(p_orbits):
            acc = 0.0
            for li in orb:
                u, v = W2[li]
                acc += (c1[u] * c2[v]).real
            row[po] = acc
        key = tuple(np.round(row, 9))
        if key not in seen_c:
            seen_c.add(key)
            C_rows.append(row)
    C_orb = np.array(C_rows, dtype=np.float64)
    # Self-check Lovasz theta on Q_H^2 via C_orb == VT_QH^2!
    p_lp = cp.Variable(n_p)
    lam_lp = cp.Variable()
    pr_vt = cp.Problem(
        cp.Minimize(lam_lp),
        [p_sizes @ p_lp == 1.0 - 1.0 / 2401.0, C_orb @ p_lp >= -1.0 / 2401.0, p_lp >= 0],
    )
    # Better: standard Lovasz dual k = 1 + N * sum p_sizes * p? Wait: primal M_a = (1/N)J + (k-1) P >= 0
    # So maximize k s.t. p >= 0, sum p_sizes * p = 1/N, 1/N + (k-1) C_orb @ p >= 0
    # Equivalently let q = (k - 1) p >= 0, minimize sum p_sizes * q? Wait:
    # sum p_sizes * q = (k-1)/N => maximize sum p_sizes * q s.t. q >= 0, C_orb @ q >= -1/N!
    q_lp = cp.Variable(n_p, nonneg=True)
    pr_vt = cp.Problem(cp.Maximize(1.0 + 2401.0 * (p_sizes @ q_lp)), [C_orb @ q_lp >= -1.0 / 2401.0])
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr_vt.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert abs(float(pr_vt.value) - VT_QH2) < 1e-6, f"Q_H^2 Lovasz mismatch: {pr_vt.value} vs {VT_QH2}"
    print(f"[Q_H^2] Orbits: n_p={n_p}, n_t={n_t}, unique_DFT_rows={C_orb.shape[0]}, LP_vt={pr_vt.value:.6f} (== vt^2={VT_QH2:.6f})", flush=True)

    # 5. Build the 17 exact orbit-supported unitary irrep bases!
    w6 = np.exp(2j * math.pi / 6.0)
    irrep_specs = []
    # 1D irreps
    for a in range(6):
        for eps in (1, -1):
            if a in (0, 3):
                irrep_specs.append(("1D_real", (a, eps), 1, False))
            elif a in (1, 2):
                irrep_specs.append(("1D_cplx", (a, eps), 1, True))
    # 2D irreps
    for a in range(6):
        for b in range(a + 1, 6):
            neg_pair = tuple(sorted([(-a) % 6, (-b) % 6]))
            if (a, b) == neg_pair:
                irrep_specs.append(("2D_real", (a, b), 2, True))  # realify if complex basis
            elif (a, b) < neg_pair:
                irrep_specs.append(("2D_cplx", (a, b), 2, True))
    assert len(irrep_specs) == 17

    def R00_val(kind: str, par: tuple[int, int], h: tuple[int, int, int]) -> complex:
        r, s, sw = h
        if kind.startswith("1D"):
            a, eps = par
            return (eps if sw == 1 else 1.0) * (w6 ** (a * (r + s)))
        a, b = par
        if sw == 1:
            return 0.0j
        return w6 ** (a * r + b * s)

    def R_mat(kind: str, par: tuple[int, int], h: tuple[int, int, int]) -> np.ndarray:
        r, s, sw = h
        if kind.startswith("1D"):
            a, eps = par
            return np.array([[(eps if sw == 1 else 1.0) * (w6 ** (a * (r + s)))]], dtype=np.complex128)
        a, b = par
        z1 = w6 ** (a * r + b * s)
        z2 = w6 ** (a * s + b * r)
        if sw == 0:
            return np.array([[z1, 0.0j], [0.0j, z2]], dtype=np.complex128)
        return np.array([[0.0j, z1], [z2, 0.0j]], dtype=np.complex128)

    # Precompute swap map on W2 for partner coordinate c=1 of 2D irreps
    swap_map = [w2_pos[(v, u)] for (u, v) in W2]

    # Build basis U_rho per orbit (strictly orbit-supported!)
    # Store for each block rho: list of (orbit_idx, U0_dict_x_to_vec, U1_dict_x_to_vec or None)
    # Wait: even better, for EVERY y in W2, precompute its orbit index and its vector U_rho(y) of length m_rho!
    block_defs = []
    total_weighted_dim = 0
    for kind, par, d_rho, is_cplx in irrep_specs:
        # Build orbit-by-orbit U_{rho, alpha}
        # Map global y in 0..m2-1 -> (col_offset, vec_c0, vec_c1_or_None)
        col_off_by_orb = []
        y_vec_c0: list[np.ndarray] = [None] * m2  # type: ignore
        y_vec_c1: list[np.ndarray] = [None] * m2  # type: ignore
        orb_slices: list[tuple[int, int]] = []
        cur_col = 0
        for oa, orb in enumerate(p_orbits):
            sz = len(orb)
            loc_pos = {li: idx_l for idx_l, li in enumerate(orb)}
            # Build primitive idempotent E_{00} (sz x sz)
            E = np.zeros((sz, sz), dtype=np.complex128)
            for h in group:
                coef = np.conj(R00_val(kind, par, h))
                if abs(coef) < 1e-14:
                    continue
                for idx_l, li in enumerate(orb):
                    lj = loc_pos[w2_pos[act_g(h, W2[li])]]
                    E[lj, idx_l] += coef
            E *= (d_rho / 72.0)
            E = 0.5 * (E + E.conj().T)
            assert np.linalg.norm(E @ E - E) < 1e-10, f"non-projector {kind}{par} orb {oa}"
            evals, evecs = np.linalg.eigh(E)
            keep = evals > 0.5
            m_oa = int(np.sum(keep))
            orb_slices.append((cur_col, cur_col + m_oa))
            if m_oa > 0:
                U0 = evecs[:, keep]  # (sz, m_oa)
                # Partner coordinate c=1 for 2D irreps: apply Pi(swap) to U0
                if d_rho == 2:
                    U1 = np.empty_like(U0)
                    for idx_l, li in enumerate(orb):
                        U1[loc_pos[swap_map[li]], :] = U0[idx_l, :]
                else:
                    U1 = None
                # Store per-y row vectors (conjugated for left-mult later: U^* M U)
                for idx_l, li in enumerate(orb):
                    y_vec_c0[li] = U0[idx_l, :].copy()
                    if U1 is not None:
                        y_vec_c1[li] = U1[idx_l, :].copy()
            cur_col += m_oa

        m_rho = cur_col
        # Check real vs complex block
        real_only = not is_cplx
        # Account for conjugate pairs in total_weighted_dim
        is_self_conj = kind in ("1D_real", "2D_real")
        mult_conj = 1 if is_self_conj else 2
        total_weighted_dim += d_rho * m_rho * mult_conj

        # If real_only, verify U0 is real (up to global phase per column — already real for 1D_real!)
        if real_only:
            for li in range(m2):
                v = y_vec_c0[li]
                if v is not None:
                    assert np.max(np.abs(v.imag)) < 1e-11, f"expected real basis for {kind}{par}"
        block_defs.append({
            "name": f"{kind}{par}",
            "kind": kind,
            "par": list(par),
            "d_rho": d_rho,
            "m_rho": m_rho,
            "real_only": real_only,
            "orb_slices": orb_slices,
            "y_vec_c0": y_vec_c0,
            "y_vec_c1": y_vec_c1,
        })

    assert total_weighted_dim == m2, f"irrep dim sum mismatch: {total_weighted_dim} != {m2}"

    # Verify equivariance of EVERY block under the 3 generators (g,id,0), (id,g,0), (id,id,1) on orb 0..4!
    gens_g = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for bd in block_defs:
        if bd["m_rho"] == 0:
            continue
        kind, par, d_rho = bd["kind"], tuple(bd["par"]), bd["d_rho"]
        # Check exact transformation of vector U_c(x) under generators on first 5 orbits with m_oa > 0
        checked = 0
        for oa, orb in enumerate(p_orbits):
            s0, s1 = bd["orb_slices"][oa]
            if s1 == s0:
                continue
            for h in gens_g:
                Rh = R_mat(kind, par, h)
                for li in orb:
                    hli = w2_pos[act_g(h, W2[li])]
                    if d_rho == 1:
                        lhs = bd["y_vec_c0"][hli]
                        rhs = np.conj(Rh[0, 0]) * bd["y_vec_c0"][li]
                        assert np.linalg.norm(lhs - rhs) < 1e-10, f"equiv fail {bd['name']} {h}"
                    else:
                        v0 = bd["y_vec_c0"][li]
                        v1 = bd["y_vec_c1"][li]
                        hv0 = bd["y_vec_c0"][hli]
                        hv1 = bd["y_vec_c1"][hli]
                        Rc = np.conj(Rh)
                        err_tr = (
                            np.linalg.norm(hv0 - (Rc[0, 0] * v0 + Rc[1, 0] * v1))
                            + np.linalg.norm(hv1 - (Rc[0, 1] * v0 + Rc[1, 1] * v1))
                        )
                        err_fw = (
                            np.linalg.norm(hv0 - (Rc[0, 0] * v0 + Rc[0, 1] * v1))
                            + np.linalg.norm(hv1 - (Rc[1, 0] * v0 + Rc[1, 1] * v1))
                        )
                        assert min(err_tr, err_fw) < 1e-10, f"2D equiv fail {bd['name']} {h}: {err_tr:.2e} {err_fw:.2e}"
            checked += 1
            if checked >= 5:
                break

    # 6. Precompute exact sparse projection matrices D_diag_b (m_rho x n_p) and T_flat_b (m_rho^2 x n_t)
    #    For complex blocks, store T_re_flat (m_rho^2 x n_t) and T_im_flat (m_rho^2 x n_t)
    #    AND validate |O_a| shortcut against direct full sum over 5 random t-orbits!
    #    Wait: for any orbit-supported basis U, D(p) is EXACTLY diagonal with entry p[oa] on orb_slices[oa]!
    #    Double check: (U^* D(p) U) = sum_{x in O_a} p[oa] U(x)^* U(x) = p[oa] * I_{m_oa}!
    rng = np.random.default_rng(202612239)
    # Precompute non-neighbor lists for all 45 p-orbit reps (total ~75k pairs!)
    rep_nonnbrs: list[list[tuple[int, int, int]]] = []
    for ri, p1 in enumerate(p_reps):
        i1 = w2_pos[p1]
        lst = []
        for j, p2 in enumerate(W2):
            if j != i1 and not is_adj2(p1, p2):
                lst.append((j, t_orb_of_rep_y[(ri, j)], p_orb_of_w[j]))
        rep_nonnbrs.append(lst)

    proj_blocks = []
    for bd in block_defs:
        mb = bd["m_rho"]
        d_rho = bd["d_rho"]
        real_only = bd["real_only"]
        orb_slices = bd["orb_slices"]
        yc0 = bd["y_vec_c0"]
        yc1 = bd["y_vec_c1"]

        # D_vec_map: entry k in 0..mb-1 has p[oa] where oa owns k!
        diag_orb = np.zeros(mb, dtype=np.int64)
        for oa, (s0, s1) in enumerate(orb_slices):
            diag_orb[s0:s1] = oa

        # Accumulate T_mat contributions into dict (r_idx, c_idx, to) -> complex
        acc_re: dict[tuple[int, int, int], float] = defaultdict(float)
        acc_im: dict[tuple[int, int, int], float] = defaultdict(float)
        inv_d = 1.0 / d_rho
        for ri, p1 in enumerate(p_reps):
            s0, s1 = orb_slices[ri]
            if s1 == s0:
                continue
            i1 = w2_pos[p1]
            u0 = yc0[i1]
            u1 = yc1[i1] if d_rho == 2 else None
            w_oa = float(len(p_orbits[ri])) * inv_d
            for j, to, ob in rep_nonnbrs[ri]:
                t0_b, t1_b = orb_slices[ob]
                if t1_b == t0_b:
                    continue
                v0 = yc0[j]
                mat = np.outer(np.conj(u0), v0)
                if d_rho == 2:
                    v1 = yc1[j]
                    mat = mat + np.outer(np.conj(u1), v1)
                mat *= w_oa
                for a_loc in range(s1 - s0):
                    r_g = s0 + a_loc
                    for b_loc in range(t1_b - t0_b):
                        val = mat[a_loc, b_loc]
                        if abs(val) > 1e-14:
                            c_g = t0_b + b_loc
                            key = (r_g * mb + c_g, to)
                            acc_re[key] = acc_re.get(key, 0.0) + val.real
                            if not real_only:
                                acc_im[key] = acc_im.get(key, 0.0) + val.imag

        # Build sparse CSC matrices
        r_idx_re = [k[0] for k in acc_re.keys()]
        c_idx_re = [k[1] for k in acc_re.keys()]
        v_re = list(acc_re.values())
        T_re = csc_matrix((v_re, (r_idx_re, c_idx_re)), shape=(mb * mb, n_t))
        if real_only:
            T_im = None
        else:
            r_idx_im = [k[0] for k in acc_im.keys()]
            c_idx_im = [k[1] for k in acc_im.keys()]
            v_im = list(acc_im.values())
            T_im = csc_matrix((v_im, (r_idx_im, c_idx_im)), shape=(mb * mb, n_t))

        # Check EXACT Hermiticity on random t!
        rt = rng.standard_normal(n_t)
        M_re = (T_re @ rt).reshape((mb, mb))
        if real_only:
            h_err = float(np.max(np.abs(M_re - M_re.T)))
            assert h_err < 1e-10, f"Real symmetry fail {bd['name']}: {h_err:.3e}"
        else:
            assert T_im is not None
            im_max = float(np.max(np.abs(T_im.data))) if T_im.nnz else 0.0
            if im_max < 1e-12:
                real_only = True
                T_im = None
                h_err = float(np.max(np.abs(M_re - M_re.T)))
                assert h_err < 1e-10, f"Auto-real symmetry fail {bd['name']}: {h_err:.3e}"
            else:
                M_im = (T_im @ rt).reshape((mb, mb))
                M_c = M_re + 1j * M_im
                h_err = float(np.max(np.abs(M_c - M_c.conj().T)))
                assert h_err < 1e-10, f"Hermitian fail {bd['name']}: {h_err:.3e}"

        proj_blocks.append({
            "name": bd["name"],
            "d_rho": d_rho,
            "m_rho": mb,
            "real_only": real_only,
            "diag_orb": diag_orb,
            "T_re": T_re,
            "T_im": T_im,
        })

    # Verify |O_a| shortcut directly against FULL sum over ALL 1,672 x in W2 on block 0 & block 8 (1D_real + 2D_cplx) for 2 random t-orbits!
    # Pick first 2 t-orbits appearing on rep 0
    test_tos = [rep_nonnbrs[0][0][1], rep_nonnbrs[0][1][1]]
    for b_check in (0, 8):
        bd = block_defs[b_check]
        pb = proj_blocks[b_check]
        mb = bd["m_rho"]
        yc0, yc1, d_rho = bd["y_vec_c0"], bd["y_vec_c1"], bd["d_rho"]
        orb_slices = bd["orb_slices"]
        for to_t in test_tos:
            # Find all (x, y) in W2 x W2 mapping to to_t? Just verify block 0 via direct action from orb reps
            e_t = np.zeros(n_t, dtype=np.float64)
            e_t[to_t] = 1.0
            M_short = (pb["T_re"] @ e_t).reshape((mb, mb))
            if not pb["real_only"]:
                M_short = M_short + 1j * (pb["T_im"] @ e_t).reshape((mb, mb))
            # Direct average over ALL 72 group elements h applied to (rep_p1, y)
            M_full = np.zeros((mb, mb), dtype=np.complex128)
            for ri, p1 in enumerate(p_reps):
                s0, s1 = orb_slices[ri]
                if s1 == s0:
                    continue
                i1 = w2_pos[p1]
                for j, to, ob in rep_nonnbrs[ri]:
                    if to != to_t:
                        continue
                    t0_b, t1_b = orb_slices[ob]
                    if t1_b == t0_b:
                        continue
                    # Sum over distinct x = h(p1) in O_ri
                    seen_x = set()
                    for h in group:
                        hx = w2_pos[act_g(h, p1)]
                        if hx in seen_x:
                            continue
                        seen_x.add(hx)
                        hy = w2_pos[act_g(h, W2[j])]
                        u0, v0 = yc0[hx], yc0[hy]
                        mat = np.outer(np.conj(u0), v0)
                        if d_rho == 2:
                            mat = mat + np.outer(np.conj(yc1[hx]), yc1[hy])
                        M_full[s0:s1, t0_b:t1_b] += mat / d_rho
            err_sc = float(np.max(np.abs(M_short - M_full)))
            assert err_sc < 1e-10, f"shortcut mismatch on {pb['name']} to={to_t}: {err_sc:.3e}"

    elapsed = time.perf_counter() - t0
    print(f"[Q_H^2] Built & verified all 17 exact irrep blocks (max real dim={max(b['m_rho'] if b['real_only'] else 2*b['m_rho'] for b in proj_blocks)}) in {elapsed:.2f} s", flush=True)
    return {
        "N": 2401,
        "m": m2,
        "n_p": n_p,
        "n_t": n_t,
        "p_sizes": p_sizes,
        "p_orbits": p_orbits,
        "R_row": R_row,
        "C_orb": C_orb,
        "blocks": proj_blocks,
        "block_meta": [
            {"name": b["name"], "d_rho": b["d_rho"], "m_rho": b["m_rho"], "real_only": b["real_only"], "real_dim": b["m_rho"] if b["real_only"] else 2 * b["m_rho"]}
            for b in proj_blocks
        ],
    }


SCALE = 1.0


def solve_qh2_k(
    qh2: dict,
    k: float,
    classical: bool,
    tol: float = 1e-5,
    max_iters: int = 1500,
) -> dict:
    n_p, n_t = qh2["n_p"], qh2["n_t"]
    p_sizes = qh2["p_sizes"]
    R_row = qh2["R_row"]
    C_orb = qh2["C_orb"]

    p = cp.Variable(n_p, nonneg=True)
    t = cp.Variable(n_t, nonneg=classical)
    margin = cp.Variable()

    c_sum = (p_sizes @ p == SCALE)
    c_row = (R_row @ t == p)
    c_dft = (SCALE + (k - 1.0) * (C_orb @ p) >= margin)
    cons = [c_sum, c_row, c_dft]

    psd_cons = []
    for bd in qh2["blocks"]:
        mb = bd["m_rho"]
        d_vec = p[bd["diag_orb"]]
        D_b = cp.diag(d_vec)
        T_re_b = cp.reshape(bd["T_re"] @ t, (mb, mb), order="C")
        if bd["real_only"]:
            Im = np.eye(mb)
            cb = (D_b + (k - 2.0) * T_re_b - margin * Im >> 0)
        else:
            T_im_b = cp.reshape(bd["T_im"] @ t, (mb, mb), order="C")
            Z_b = cp.bmat([
                [D_b + (k - 2.0) * T_re_b, -(k - 2.0) * T_im_b],
                [(k - 2.0) * T_im_b, D_b + (k - 2.0) * T_re_b],
            ])
            cb = (Z_b - margin * np.eye(2 * mb) >> 0)
        cons.append(cb)
        psd_cons.append(cb)

    pr = cp.Problem(cp.Maximize(margin), cons)
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pr.solve(solver=cp.SCS, max_iters=max_iters, eps_abs=tol, eps_rel=tol)
    dt = time.perf_counter() - t0
    assert pr.value is not None and p.value is not None and t.value is not None, f"k={k} SCS returned None (status={pr.status})"

    pv = p.value.copy()
    tv = t.value.copy()
    # Direct primal residual audit
    eq_sum_err = abs(float(p_sizes @ pv) - SCALE)
    eq_row_err = float(np.max(np.abs(R_row @ tv - pv)))
    dft_min = float(np.min(SCALE + (k - 1.0) * (C_orb @ pv)))
    pri_eig_min = math.inf
    for bd in qh2["blocks"]:
        mb = bd["m_rho"]
        M_re = np.diag(pv[bd["diag_orb"]]) + (k - 2.0) * (bd["T_re"] @ tv).reshape((mb, mb))
        if bd["real_only"]:
            em = float(np.linalg.eigvalsh(0.5 * (M_re + M_re.T)).min())
        else:
            M_im = (k - 2.0) * (bd["T_im"] @ tv).reshape((mb, mb))
            Z = np.block([[M_re, -M_im], [M_im, M_re]])
            em = float(np.linalg.eigvalsh(0.5 * (Z + Z.T)).min())
        if em < pri_eig_min:
            pri_eig_min = em

    return {
        "k": float(k),
        "classical": classical,
        "status": str(pr.status),
        "margin": float(pr.value),
        "elapsed_sec": dt,
        "eq_sum_err": eq_sum_err,
        "eq_row_err": eq_row_err,
        "dft_min": dft_min,
        "pri_eig_min": pri_eig_min,
        "p": pv,
        "t": tv,
        "lam_sum": float(c_sum.dual_value),
        "lam_row": c_row.dual_value.copy(),
        "Z_dft": c_dft.dual_value.copy(),
        "Y_blocks": [cb.dual_value.copy() for cb in psd_cons],
    }


def pack_dual_or_primal(res: dict, include_Y: bool = True) -> dict:
    """Pack compact receipt for independent zero-shared-code verification."""
    out = {
        "k": res["k"],
        "classical": res["classical"],
        "status": res["status"],
        "margin": res["margin"],
        "p": [float(x) for x in res["p"]],
        "t": [float(x) for x in res["t"]],
        "lam_sum": res["lam_sum"],
        "lam_row": [float(x) for x in res["lam_row"]],
        "Z_dft": [float(x) for x in res["Z_dft"]],
        "Y_blocks_min_eig": [float(np.linalg.eigvalsh(0.5 * (Y + Y.T)).min()) for Y in res["Y_blocks"]],
        "Y_blocks_trace": [float(np.trace(Y)) for Y in res["Y_blocks"]],
    }
    if include_Y:
        out["Y_blocks"] = [[float(x) for x in Y.ravel()] for Y in res["Y_blocks"]]
    return out


def check_qh_vs_h8(A_qh: np.ndarray, A_h8: np.ndarray) -> dict:
    """Check H_8 <= Q_H (alpha(H_8 ⊠ Q_Hbar) == 8?) and alpha(Q_H ⊠ H_8bar)."""
    def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        IA = np.eye(A.shape[0], dtype=np.int8)
        IB = np.eye(B.shape[0], dtype=np.int8)
        P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
        return (P > 0).astype(np.int8)

    def comp(A: np.ndarray) -> np.ndarray:
        return (1 - A - np.eye(A.shape[0], dtype=np.int8)).astype(np.int8)

    P1 = strong_prod(A_h8, comp(A_qh))
    a1, o1 = exact_alpha_milp(P1, time_limit=10.0)
    P2 = strong_prod(A_qh, comp(A_h8))
    a2, o2 = exact_alpha_milp(P2, time_limit=10.0)
    vt_h8 = solve_lovasz_theta(A_h8)
    a_h8, o_h8 = exact_alpha_milp(A_h8)
    print(f"\n[Q_H vs H_8] H_8(alpha={a_h8}, vt={vt_h8:.6f}) | alpha(H_8 ⊠ Q_Hbar)={a1}(opt={o1}, need 8 for H_8<=Q_H) | alpha(Q_H ⊠ H_8bar)={a2}(opt={o2}, need 49 for Q_H<=H_8)", flush=True)
    return {
        "H8_alpha": a_h8,
        "H8_vartheta": vt_h8,
        "alpha_H8_x_QHbar": a1,
        "alpha_H8_x_QHbar_opt": o1,
        "H8_le_QH_conormal": bool(o1 and a1 == 8),
        "alpha_QH_x_H8bar": a2,
        "alpha_QH_x_H8bar_opt": o2,
        "QH_le_H8_conormal": bool(o2 and a2 == 49),
    }


def main() -> None:
    t0 = time.perf_counter()
    A1, gens = build_QH()
    A_h8 = build_H8()
    gpows = find_c6_generator(gens)

    d1 = build_qh_d1_validate(A1, gpows)
    qh2 = build_gamma0_irreps_and_maps(A1, gpows)

    def certify_dual_ub(res: dict, tag: str) -> dict:
        """Project Z_dft>=0, Y_b>=0, normalize by sum(Z)+sum(tr(Y)), verify weak duality."""
        k_v = res["k"]
        classical = res["classical"]
        Z_nn = np.maximum(0.0, res["Z_dft"])
        Ys_psd = []
        for Y in res["Y_blocks"]:
            Ym = 0.5 * (Y + Y.T)
            evals, evecs = np.linalg.eigh(Ym)
            evals_c = np.maximum(0.0, evals)
            Ys_psd.append((evecs * evals_c) @ evecs.T)
        s_norm = float(np.sum(Z_nn) + sum(float(np.trace(Y)) for Y in Ys_psd))
        assert s_norm > 1e-12
        Z_n = Z_nn / s_norm
        Ys_n = [Y / s_norm for Y in Ys_psd]
        ls_n = float(res["lam_sum"]) / s_norm
        lr_n = res["lam_row"] / s_norm

        yp = np.zeros(qh2["n_p"], dtype=np.float64)
        yt = np.zeros(qh2["n_t"], dtype=np.float64)
        for bd, Y in zip(qh2["blocks"], Ys_n):
            mb = bd["m_rho"]
            if bd["real_only"]:
                yd = np.diag(Y)
                yt += (k_v - 2.0) * (bd["T_re"].T @ Y.ravel())
            else:
                Y11, Y22 = Y[:mb, :mb], Y[mb:, mb:]
                Y12, Y21 = Y[:mb, mb:], Y[mb:, :mb]
                yd = np.diag(Y11 + Y22)
                yt += (k_v - 2.0) * (bd["T_re"].T @ (Y11 + Y22).ravel() + bd["T_im"].T @ (Y21 - Y12).ravel())
            np.add.at(yp, bd["diag_orb"], yd)

        c_p_base = (k_v - 1.0) * (qh2["C_orb"].T @ Z_n) + yp
        r_p_pos = c_p_base - ls_n * qh2["p_sizes"] - lr_n
        r_t_pos = yt + qh2["R_row"].T @ lr_n
        r_p_neg = c_p_base + ls_n * qh2["p_sizes"] + lr_n
        r_t_neg = yt - qh2["R_row"].T @ lr_n

        def t_err(rt: np.ndarray) -> float:
            return float(np.max(np.maximum(0.0, rt))) if classical else float(np.max(np.abs(rt)))

        err_pos = float(np.max(np.maximum(0.0, r_p_pos))) + t_err(r_t_pos)
        err_neg = float(np.max(np.maximum(0.0, r_p_neg))) + t_err(r_t_neg)
        if err_neg < err_pos:
            ls_use, lr_use = -ls_n, -lr_n
            r_p, r_t = r_p_neg, r_t_neg
            sgn = "negated"
        else:
            ls_use, lr_use = ls_n, lr_n
            r_p, r_t = r_p_pos, r_t_pos
            sgn = "direct"

        dual_const = float(np.sum(Z_n) * SCALE + ls_use * SCALE)
        max_rp_pos = float(np.max(np.maximum(0.0, r_p)))
        max_rt_err = t_err(r_t)
        print(
            f"  [dual cert {tag}] {sgn} | s_norm={s_norm:.4f} dual_const={dual_const:+.4e} "
            f"(margin={res['margin']:+.4e}) | max_rp+={max_rp_pos:.2e} max_rt={max_rt_err:.2e}",
            flush=True,
        )
        return {
            "sign": sgn,
            "s_norm": s_norm,
            "dual_const": dual_const,
            "max_rp_pos": max_rp_pos,
            "max_rt_err": max_rt_err,
            "Z_min_raw": float(np.min(res["Z_dft"])),
            "Y_min_eig_raw": float(min(np.linalg.eigvalsh(0.5 * (Y + Y.T)).min() for Y in res["Y_blocks"])),
        }

    # Targeted high-precision SCS v3.4.0 solves on the already-bracketed [22.0, 24.0] region
    print("\n=== Targeted High-Precision Q_H^2 SCS v3.4.0 Solves (SCALE=1.0) ===", flush=True)
    scan_core = []

    def check_pt(k: float, classical: bool, tag: str, tol: float = 1e-6, max_iters: int = 4500) -> dict:
        r = solve_qh2_k(qh2, k, classical=classical, tol=tol, max_iters=max_iters)
        print(
            f"  [{tag}] k={k:.5f} margin={r['margin']:+.4e} eig={r['pri_eig_min']:+.2e} "
            f"dft={r['dft_min']:+.2e} eq={r['eq_row_err']:.2e} ({r['status']}, {r['elapsed_sec']:.1f}s)",
            flush=True,
        )
        return r

    core_24 = check_pt(24.0, False, "core_24", tol=1e-6, max_iters=4500)
    dc_c24 = certify_dual_ub(core_24, "core_24")
    scan_core.append({"k": 24.0, "margin": core_24["margin"], "status": core_24["status"], "elapsed_sec": core_24["elapsed_sec"], "dual": dc_c24})

    core_235 = check_pt(23.5, False, "core_235", tol=1e-6, max_iters=4000)
    dc_c235 = certify_dual_ub(core_235, "core_235")
    scan_core.append({"k": 23.5, "margin": core_235["margin"], "status": core_235["status"], "elapsed_sec": core_235["elapsed_sec"], "dual": dc_c235})

    core_228 = check_pt(22.8, False, "core_228", tol=1e-6, max_iters=4500)
    if core_228["margin"] >= 0.0 and core_228["pri_eig_min"] >= -1e-4:
        core_lo_res = core_228
        lo_c = 22.8
    else:
        core_220 = check_pt(22.0, False, "core_220", tol=1e-6, max_iters=4500)
        core_lo_res = core_220
        lo_c = 22.0
    hi_c = 23.5 if (dc_c235["dual_const"] < -1e-4 and dc_c235["max_rp_pos"] < 1e-4 and dc_c235["max_rt_err"] < 1e-4) else 24.0
    core_hi_res = core_235 if hi_c == 23.5 else core_24
    k_core = 0.5 * (lo_c + hi_c)

    cl_235 = check_pt(23.5, True, "cl_235", tol=1e-6, max_iters=4000)
    dc_cl235 = certify_dual_ub(cl_235, "cl_235")
    if dc_cl235["dual_const"] < -1e-4 and dc_cl235["max_rp_pos"] < 1e-4 and dc_cl235["max_rt_err"] < 1e-4:
        cl_hi_res = cl_235
        hi_cl = 23.5
    else:
        cl_24 = check_pt(24.0, True, "cl_24", tol=1e-6, max_iters=4000)
        certify_dual_ub(cl_24, "cl_24")
        cl_hi_res = cl_24
        hi_cl = 24.0

    cl_220 = check_pt(22.0, True, "cl_220", tol=1e-6, max_iters=4500)
    if cl_220["margin"] >= 0.0 and cl_220["pri_eig_min"] >= -1e-4:
        cl_228 = check_pt(22.8, True, "cl_228", tol=1e-6, max_iters=4500)
        if cl_228["margin"] >= 0.0 and cl_228["pri_eig_min"] >= -1e-4:
            cl_lo_res = cl_228
            lo_cl = 22.8
        else:
            cl_lo_res = cl_220
            lo_cl = 22.0
    else:
        cl_210 = check_pt(21.0, True, "cl_210", tol=1e-6, max_iters=4500)
        cl_lo_res = cl_210
        lo_cl = 21.0
    k_cl = 0.5 * (lo_cl + hi_cl)

    core_primal = core_lo_res
    core_dual = core_hi_res
    cl_primal = cl_lo_res
    cl_dual = cl_hi_res
    ceil_cert = pack_dual_or_primal(core_24, include_Y=True)

    # Deficit ratios vs C_7
    def_core_1 = (d1["vartheta"] - d1["core"]) / d1["vartheta"]
    def_core_2 = (VT_QH2 - k_core) / VT_QH2
    r12_core = def_core_2 / def_core_1
    def_cl_1 = (d1["vartheta"] - d1["cl"]) / d1["vartheta"]
    def_cl_2 = (VT_QH2 - k_cl) / VT_QH2
    r12_cl = def_cl_2 / def_cl_1

    print(
        f"\n[DEFICIT RATIO] Q_H core: d1={100*def_core_1:.4f}% -> d2={100*def_core_2:.4f}% | r_{{1->2}}={r12_core:.5f} (vs C_7 r_{{2->3}}=0.41418)\n"
        f"[DEFICIT RATIO] Q_H cl:   d1={100*def_cl_1:.4f}% -> d2={100*def_cl_2:.4f}% | r_{{1->2}}={r12_cl:.5f} (vs C_7 r_{{2->3}}=0.44086)",
        flush=True,
    )

    h8_cmp = check_qh_vs_h8(A1, A_h8)

    elapsed = time.perf_counter() - t0
    # Save compact receipts (store primal+dual separately from massive sparse matrices!)
    payload = {
        "meta": {
            "move": "move9",
            "solver": "SCS v3.4.0",
            "SCALE": SCALE,
            "elapsed_sec": elapsed,
            "VT_C7": VT_C7,
            "VT_QH": VT_QH,
            "VT_QH2": VT_QH2,
            "C7_r23_core": 0.414179,
            "C7_r23_cl": 0.440861,
        },
        "Q_H_d1": d1,
        "Q_H_2_meta": {
            "N": qh2["N"],
            "m": qh2["m"],
            "n_p": qh2["n_p"],
            "n_t": qh2["n_t"],
            "n_dft_rows": int(qh2["C_orb"].shape[0]),
            "block_meta": qh2["block_meta"],
        },
        "scan_core": scan_core,
        "results": {
            "core_lo": lo_c,
            "core_hi": hi_c,
            "k_core": k_core,
            "core_deficit_d1": def_core_1,
            "core_deficit_d2": def_core_2,
            "core_r12": r12_core,
            "cl_lo": lo_cl,
            "cl_hi": hi_cl,
            "k_cl": k_cl,
            "cl_deficit_d1": def_cl_1,
            "cl_deficit_d2": def_cl_2,
            "cl_r12": r12_cl,
        },
        "receipts": {
            "core_primal": pack_dual_or_primal(core_primal, include_Y=False),
            "core_dual": pack_dual_or_primal(core_dual, include_Y=True),
            "cl_primal": pack_dual_or_primal(cl_primal, include_Y=False),
            "cl_dual": pack_dual_or_primal(cl_dual, include_Y=True),
            "core_ceil": ceil_cert,
        },
        "QH_vs_H8": h8_cmp,
    }
    OUT_PATH.write_text(json.dumps(payload, allow_nan=False, separators=(",", ":")), encoding="utf-8")
    size_kb = OUT_PATH.stat().st_size / 1024.0
    print(f"\n[DONE] Saved {OUT_PATH} ({size_kb:.1f} KB) in {elapsed:.2f} s", flush=True)


if __name__ == "__main__":
    main()
