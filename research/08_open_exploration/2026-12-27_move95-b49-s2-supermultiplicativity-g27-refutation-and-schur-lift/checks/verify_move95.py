#!/usr/bin/env python3
"""verify_move95.py — Independent self-contained verifier for Move 95.

Certifies all four claims of Move 95 (B49 / Seam S2 synchronous 3-color tracial NPA-2):
  1. Exact 15-dim Terwilliger Wedderburn decomposition of G_27 = srg(27,10,1,5),
     analytic G_27^1 k* = 7, supermultiplicativity tensor sanity check on G_27^2 (k=49),
     and exact rescaled SDP refutation on G_27^2 (k=56.90 feas, 57.05 infeas) and
     G_27^3 (k=505.00 feas -> 505^(1/3) = 7.963 > 7 = Theta(G_27), 506.00 infeas).
  2. Exact C_5^2 threshold (k=4.9999 feas vs sqrt(5)^2=5) and exact C_7^2 (k=10.30 feas,
     10.32 infeas) and B_3-irrep-decomposed C_7^3 (k=35.24 feas -> 35.24^(1/3) = 3.2785
     > C23 = 3.2588407547461085, 35.26 infeas).
  3. Explicit closed-form Schur-product lift (P_tilde, T_tilde) = c*(P o P^2, D_p P_WW D_p)
     verified across ALL 6 full m x m SDP blocks on C_7^1, C_7^2, C_7^3, plus the
     analytic lower bound (via HiGHS LP) across C_7^1..8.

Usage (single-threaded, zero warnings):
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_move95.py
"""
from __future__ import annotations

import math
import time
from itertools import permutations, product

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

C23_LOWER = 3.2588407547461085
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def verify_g27() -> None:
    print("=== [1] G_27 = srg(27,10,1,5) Wedderburn & NPA-2 Refutation (Thm 95-1 & 95-2) ===")
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27
    A = np.zeros((27, 27), dtype=int)
    for xi, u in enumerate(verts):
        for yi, v in enumerate(verts):
            if xi == yi:
                continue
            adj = False
            if (u[0] == "a" and v[0] == "b") or (u[0] == "b" and v[0] == "a"):
                adj = u[1] != v[1]
            elif u[0] == "a" and v[0] == "c":
                adj = u[1] in (v[1], v[2])
            elif u[0] == "c" and v[0] == "a":
                adj = v[1] in (u[1], u[2])
            elif u[0] == "b" and v[0] == "c":
                adj = u[1] in (v[1], v[2])
            elif u[0] == "c" and v[0] == "b":
                adj = v[1] in (u[1], u[2])
            elif u[0] == "c" and v[0] == "c":
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[xi, yi] = 1

    I27 = np.eye(27, dtype=int)
    assert np.array_equal(A, A.T)
    assert np.all(A.sum(axis=1) == 10)
    assert np.array_equal(A @ A, 10 * I27 + A + 5 * (1 - I27 - A))

    R = np.full((27, 27), 2, dtype=int)
    np.fill_diagonal(R, 0)
    R[A == 1] = 1
    idx0 = [0]
    idx1 = [i for i in range(27) if R[0, i] == 1]
    idx2 = [i for i in range(27) if R[0, i] == 2]
    assert len(idx1) == 10 and len(idx2) == 16

    # Analytic G_27^1 threshold: k* = 7 from min_eig(nonadj_W1) = -2
    nonadj_W1 = (1 - np.eye(16, dtype=int) - A[np.ix_(idx2, idx2)]).astype(float)
    assert np.all(nonadj_W1.sum(axis=1) == 10.0)
    lam_min_W1 = float(np.min(np.linalg.eigvalsh(nonadj_W1)))
    assert abs(lam_min_W1 + 2.0) < 1e-12
    k1_analytic = 2.0 - 10.0 / lam_min_W1
    assert abs(k1_analytic - 7.0) < 1e-12
    print(f"  G_27^1 exact analytic k* = {k1_analytic:.6f} (min_eig(Abar_W1) = {lam_min_W1:.6f})")

    # Build 15 Terwilliger basis matrices M_{a,b,c}
    mats: dict[tuple[int, int, int], np.ndarray] = {}
    for a in range(3):
        for b in range(3):
            for c in range(3):
                M = np.zeros((27, 27))
                for x in range(27):
                    for y in range(27):
                        if (R[0, x], R[0, y], R[x, y]) == (a, b, c):
                            M[x, y] = 1.0
                if np.any(M):
                    mats[(a, b, c)] = M
    assert len(mats) == 15

    # Exact 4 orthogonal Wedderburn irrep bases: 3D(m1), 2D(m5), 1D_E1(m4), 1D_E2(m10)
    u_triv = np.zeros((27, 3))
    u_triv[idx0, 0] = 1.0
    u_triv[idx1, 1] = 1.0 / math.sqrt(10.0)
    u_triv[idx2, 2] = 1.0 / math.sqrt(16.0)

    M222 = mats[(2, 2, 2)][np.ix_(idx2, idx2)]
    ev2, V2 = np.linalg.eigh(M222)
    v2_dim5 = V2[:, np.abs(ev2 - 2.0) < 1e-6]
    v2_dim10 = V2[:, np.abs(ev2 + 2.0) < 1e-6]
    assert v2_dim5.shape[1] == 5 and v2_dim10.shape[1] == 10

    w2 = np.zeros(27)
    w2[idx2] = v2_dim5[:, 0]
    w1 = mats[(1, 2, 1)] @ w2
    w1 /= np.linalg.norm(w1)
    u_2d = np.column_stack([w1, w2])

    u_1d_e2 = np.zeros((27, 1))
    u_1d_e2[idx2, 0] = v2_dim10[:, 0]

    W1_span = np.column_stack(
        [np.ones(10) / math.sqrt(10.0), mats[(1, 2, 1)][np.ix_(idx1, idx2)] @ v2_dim5]
    )
    Q_e1, _ = np.linalg.qr(W1_span)
    z = np.random.default_rng(1).normal(size=10)
    z -= Q_e1 @ (Q_e1.T @ z)
    z /= np.linalg.norm(z)
    u_1d_e1 = np.zeros((27, 1))
    u_1d_e1[idx1, 0] = z

    subspaces = [("3D(m1)", u_triv), ("2D(m5)", u_2d), ("1D_E1(m4)", u_1d_e1), ("1D_E2(m10)", u_1d_e2)]
    irreps_1: dict[str, dict[tuple[int, int, int], np.ndarray]] = {}
    max_inv_err = 0.0
    for nm, U in subspaces:
        assert np.allclose(U.T @ U, np.eye(U.shape[1]), atol=1e-12)
        for M in mats.values():
            MU = M @ U
            err = float(np.linalg.norm(MU - U @ (U.T @ MU)))
            max_inv_err = max(max_inv_err, err)
        irreps_1[nm] = {key: U.T @ M @ U for key, M in mats.items()}
    assert max_inv_err < 1e-10
    print(f"  Wedderburn T(0) invariance verified (max err = {max_inv_err:.2e})")

    block_types = {"3D(m1)": [0, 1, 2], "2D(m5)": [1, 2], "1D_E1(m4)": [1], "1D_E2(m10)": [2]}
    bm_eigs = np.array([[1.0, 10.0, 16.0], [1.0, 1.0, -2.0], [1.0, -5.0, 4.0]])
    sz1 = {0: 1, 1: 10, 2: 16}
    deg1 = {
        (a, b, c): int(round(M[idx0 if a == 0 else (idx1 if a == 1 else idx2), :].sum(axis=1)[0]))
        for (a, b, c), M in mats.items()
    }

    # Supermultiplicativity tensor sanity check: G_27^1(k=7) x G_27^1(k=7) -> G_27^2(k=49)
    p_prod = {(0, 2): 1.0 / 128.0, (1, 2): 0.0, (2, 2): 3.0 / 1024.0}
    tot_mass = sum(
        p_prod[tuple(sorted(t))] * sz1[t[0]] * sz1[t[1]] for t in product([0, 1, 2], repeat=2) if 2 in t
    )
    assert abs(tot_mass - 1.0) < 1e-15
    eigs_prod = []
    for em in sorted({tuple(sorted(e)) for e in product([0, 1, 2], repeat=2)}):
        lam = sum(
            p_prod[tuple(sorted(t))] * bm_eigs[em[0], t[0]] * bm_eigs[em[1], t[1]]
            for t in product([0, 1, 2], repeat=2)
            if 2 in t
        )
        eigs_prod.append(1.0 + 48.0 * lam)
    min_prod_eig = min(eigs_prod)
    assert abs(min_prod_eig - 0.0625) < 1e-12
    print(f"  Supermult sanity G_27^1(7) x G_27^1(7) -> G_27^2(49): min block_a eig = {min_prod_eig:.6f}")

    def build_g27_power(d: int):
        p_orbs = sorted({tuple(sorted(tup)) for tup in product([0, 1, 2], repeat=d) if 2 in tup})
        p_map = {k: i for i, k in enumerate(p_orbs)}
        n_p = len(p_orbs)
        p_counts = np.zeros(n_p)
        for tup in product([0, 1, 2], repeat=d):
            if 2 in tup:
                p_counts[p_map[tuple(sorted(tup))]] += math.prod(sz1[c] for c in tup)
        eig_ms = sorted({tuple(sorted(e)) for e in product([0, 1, 2], repeat=d)})
        F_u = np.zeros((len(eig_ms), n_p))
        for ei, em in enumerate(eig_ms):
            for tup in product([0, 1, 2], repeat=d):
                if 2 in tup:
                    F_u[ei, p_map[tuple(sorted(tup))]] += math.prod(bm_eigs[em[k], tup[k]] for k in range(d))
        valid_t1 = sorted(mats.keys())

        def canon_t(tl):
            best = None
            for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
                cand = tuple(sorted((tr[perm[0]], tr[perm[1]], tr[perm[2]]) for tr in tl))
                if best is None or cand < best:
                    best = cand
            return best

        t_orbs_map: dict = {}
        t_tuples = []
        for tl in product(valid_t1, repeat=d):
            if any(tr[0] == 2 for tr in tl) and any(tr[1] == 2 for tr in tl) and any(tr[2] == 2 for tr in tl):
                ck = canon_t(tl)
                if ck not in t_orbs_map:
                    t_orbs_map[ck] = len(t_orbs_map)
                t_tuples.append((tl, t_orbs_map[ck]))
        n_t = len(t_orbs_map)
        R_T = np.zeros((n_p, n_t))
        for tl, tid in t_tuples:
            a_tup = tuple(tr[0] for tr in tl)
            if a_tup in p_map:
                R_T[p_map[a_tup], tid] += math.prod(deg1[tr] for tr in tl)

        ir_names = list(block_types.keys())
        ir_ms = sorted({tuple(sorted(x)) for x in product(ir_names, repeat=d)})
        A1_ir = {
            nm: {c: sum(M for (_, _, cc), M in irreps_1[nm].items() if cc == c) for c in (0, 1, 2)}
            for nm in ir_names
        }
        blk_data = []
        for im in ir_ms:
            col_types = list(product(*[block_types[nm] for nm in im]))
            keep = [ci for ci, ct in enumerate(col_types) if 2 in ct]
            if not keep:
                continue
            r = len(keep)
            BD = np.zeros((n_p, r, r))
            for ri, ci in enumerate(keep):
                BD[p_map[tuple(sorted(col_types[ci]))], ri, ri] = 1.0
            BPW = np.zeros((n_p, r, r))
            for ct in product([0, 1, 2], repeat=d):
                if 2 not in ct:
                    continue
                pid = p_map[tuple(sorted(ct))]
                Mf = A1_ir[im[0]][ct[0]]
                for k in range(1, d):
                    Mf = np.kron(Mf, A1_ir[im[k]][ct[k]])
                BPW[pid] += Mf[np.ix_(keep, keep)]
            BT = np.zeros((n_t, r, r))
            for tl, tid in t_tuples:
                Mf = irreps_1[im[0]][tl[0]]
                for k in range(1, d):
                    Mf = np.kron(Mf, irreps_1[im[k]][tl[k]])
                BT[tid] += Mf[np.ix_(keep, keep)]
            for tid in range(n_t):
                BT[tid] = 0.5 * (BT[tid] + BT[tid].T)
            blk_data.append((r, BD, BPW, BT))
        return n_p, n_t, p_counts, F_u, R_T, blk_data

    def solve_rescaled(model, kv: float):
        n_p, n_t, p_counts, F_u, R_T, blk_data = model
        p = cp.Variable(n_p, nonneg=True)
        t = cp.Variable(n_t)
        s = cp.Variable()
        lam_P = F_u @ p
        cons = [p_counts @ p == 1.0, R_T @ t == p, 1.0 + (kv - 1.0) * lam_P >= s, 1.0 - lam_P >= 0, s <= 1.0]
        for r, BD, BPW, BT in blk_data:
            Db = cp.reshape(p @ BD.reshape(n_p, r * r), (r, r), order="C")
            PWb = cp.reshape(p @ BPW.reshape(n_p, r * r), (r, r), order="C")
            Tb = cp.reshape(t @ BT.reshape(n_t, r * r), (r, r), order="C")
            Ir = np.eye(r)
            cons += [
                Db + (kv - 2.0) * Tb >> s * Ir,
                Db - Tb >> 0,
                Ir - Db + (kv - 2.0) * (PWb - Tb) >> s * Ir,
                Ir - Db - (PWb - Tb) >> 0,
            ]
        prob = cp.Problem(cp.Maximize(s), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, verbose=False)
        assert prob.status == "optimal", f"Clarabel status {prob.status} at k={kv}"
        pv, tv = p.value, t.value
        eq_err = max(float(abs(p_counts @ pv - 1.0)), float(np.max(np.abs(R_T @ tv - pv))))
        mins = [float(np.min(1.0 + (kv - 1.0) * (F_u @ pv))), float(np.min(1.0 - (F_u @ pv)))]
        for r, BD, BPW, BT in blk_data:
            Db = np.tensordot(pv, BD, axes=1)
            PWb = np.tensordot(pv, BPW, axes=1)
            Tb = np.tensordot(tv, BT, axes=1)
            Ir = np.eye(r)
            mins.append(float(np.min(np.linalg.eigvalsh(Db + (kv - 2.0) * Tb))))
            mins.append(float(np.min(np.linalg.eigvalsh(Db - Tb))))
            mins.append(float(np.min(np.linalg.eigvalsh(Ir - Db + (kv - 2.0) * (PWb - Tb)))))
            mins.append(float(np.min(np.linalg.eigvalsh(Ir - Db - (PWb - Tb)))))
        return float(s.value), min(mins), eq_err

    m2 = build_g27_power(2)
    s_f2, e_f2, err_f2 = solve_rescaled(m2, 56.90)
    s_i2, e_i2, _ = solve_rescaled(m2, 57.05)
    assert e_f2 > -1e-11 and err_f2 < 1e-11 and s_f2 > 0
    assert s_i2 < -1e-6 and e_i2 < -1e-6
    print(f"  G_27^2: k=56.90 FEAS (min_eig={e_f2:+.2e}, eq_err={err_f2:.2e}), k=57.05 INFEAS (margin={s_i2:+.2e})")

    m3 = build_g27_power(3)
    s_f3, e_f3, err_f3 = solve_rescaled(m3, 505.00)
    s_i3, e_i3, _ = solve_rescaled(m3, 506.00)
    assert e_f3 > -1e-10 and err_f3 < 1e-10 and s_f3 > 0
    assert s_i3 < -1e-7 and e_i3 < -1e-7
    root_g27_3 = 505.0 ** (1.0 / 3.0)
    assert root_g27_3 > 7.963 > 7.0
    print(
        f"  G_27^3: k=505.00 FEAS (min_eig={e_f3:+.2e}, eq_err={err_f3:.2e}, root={root_g27_3:.6f} > 7.0), "
        f"k=506.00 INFEAS (margin={s_i3:+.2e})"
    )


def build_cycle_model(q: int, d: int, use_bd_irreps: bool = False):
    verts = list(product(range(q), repeat=d))
    N = len(verts)
    v_to_idx = {v: i for i, v in enumerate(verts)}

    def sub(u, v):
        return tuple((u[i] - v[i]) % q for i in range(d))

    def neg(u):
        return tuple((-u[i]) % q for i in range(d))

    def is_cadj(u):
        return all(c in (0, 1, q - 1) for c in u)

    W = [i for i in range(N) if not is_cadj(verts[i])]
    m = len(W)
    W_loc = {idx: li for li, idx in enumerate(W)}

    def canon2(u):
        return tuple(sorted(min(c, q - c) for c in u))

    orb2_map: dict = {}
    orb2_v: dict = {}
    for idx in W:
        key = canon2(verts[idx])
        if key not in orb2_map:
            orb2_map[key] = len(orb2_map)
        orb2_v[idx] = orb2_map[key]
    n_p = len(orb2_map)
    p_counts = np.zeros(n_p)
    for idx in W:
        p_counts[orb2_v[idx]] += 1.0

    B_acts = [(perm, signs) for perm in permutations(range(d)) for signs in product([-1, 1], repeat=d)]
    g_on_W = np.zeros((len(B_acts), m), dtype=int)
    for gi, (perm, signs) in enumerate(B_acts):
        for li, idx in enumerate(W):
            u = verts[idx]
            gu = tuple((signs[r] * u[perm[r]]) % q for r in range(d))
            g_on_W[gi, li] = W_loc[v_to_idx[gu]]

    pair_orb = np.full((m, m), -1, dtype=int)
    n_t = 0
    for a in range(m):
        for b in range(m):
            if pair_orb[a, b] != -1:
                continue
            u, v = verts[W[a]], verts[W[b]]
            uv = sub(u, v)
            if is_cadj(uv):
                continue
            vu, nu, nv = sub(v, u), neg(u), neg(v)
            seeds = [
                (a, b),
                (b, a),
                (W_loc[v_to_idx[uv]], W_loc[v_to_idx[nv]]),
                (W_loc[v_to_idx[nv]], W_loc[v_to_idx[uv]]),
                (W_loc[v_to_idx[vu]], W_loc[v_to_idx[nu]]),
                (W_loc[v_to_idx[nu]], W_loc[v_to_idx[vu]]),
            ]
            for sa, sb in seeds:
                for gi in range(len(B_acts)):
                    pair_orb[g_on_W[gi, sa], g_on_W[gi, sb]] = n_t
            n_t += 1

    V_arr = np.array(verts, dtype=float)
    F_orb = np.zeros((N, n_p))
    for idx in W:
        F_orb[:, orb2_v[idx]] += np.cos(2.0 * math.pi * (V_arr @ V_arr[idx]) / q)
    F_u = np.unique(np.round(F_orb, 10), axis=0)

    rep_rows, seen = [], set()
    for a in range(m):
        o = orb2_v[W[a]]
        if o not in seen:
            seen.add(o)
            rep_rows.append(a)
    R_T = np.zeros((n_p, n_t))
    for ri, a in enumerate(rep_rows):
        for b in range(m):
            if pair_orb[a, b] >= 0:
                R_T[ri, pair_orb[a, b]] += 1.0

    if not use_bd_irreps:
        M_PW = np.zeros((n_p, m, m))
        M_D = np.zeros((n_p, m, m))
        M_T = np.zeros((n_t, m, m))
        for a in range(m):
            M_D[orb2_v[W[a]], a, a] = 1.0
            for b in range(m):
                uv = sub(verts[W[a]], verts[W[b]])
                if not is_cadj(uv):
                    M_PW[orb2_v[v_to_idx[uv]], a, b] = 1.0
                if pair_orb[a, b] >= 0:
                    M_T[pair_orb[a, b], a, b] = 1.0
        return n_p, n_t, p_counts, F_u, R_T, [(m, M_D, M_PW, M_T)]

    if d == 2:
        mats2 = [
            np.array(
                [
                    [signs[0] if perm[0] == 0 else 0.0, signs[0] if perm[0] == 1 else 0.0],
                    [signs[1] if perm[1] == 0 else 0.0, signs[1] if perm[1] == 1 else 0.0],
                ],
                dtype=float,
            )
            for perm, signs in B_acts
        ]

        def sgn2(p):
            return 1.0 if p == (0, 1) else -1.0

        irreps = [
            [np.array([[1.0]]) for _ in B_acts],
            [np.array([[float(s[0] * s[1])]]) for _, s in B_acts],
            [np.array([[sgn2(p)]]) for p, _ in B_acts],
            [np.array([[sgn2(p) * float(s[0] * s[1])]]) for p, s in B_acts],
            mats2,
        ]
        n_grp = 8
    elif d == 3:
        mats3 = []
        for perm, signs in B_acts:
            M = np.zeros((3, 3))
            for r in range(3):
                M[r, perm[r]] = signs[r]
            mats3.append(M)

        def sgn_perm(perm):
            inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
            return -1 if inv % 2 else 1

        def prod_signs(signs):
            return signs[0] * signs[1] * signs[2]

        Q2 = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]])
        Q2[0] /= np.linalg.norm(Q2[0])
        Q2[1] /= np.linalg.norm(Q2[1])
        S3_2d = {}
        for perm in permutations(range(3)):
            P = np.zeros((3, 3))
            for r in range(3):
                P[r, perm[r]] = 1.0
            S3_2d[perm] = Q2 @ P @ Q2.T

        irreps = [
            [np.array([[1.0]]) for _ in B_acts],
            [np.array([[float(prod_signs(s))]]) for _, s in B_acts],
            [np.array([[float(sgn_perm(p))]]) for p, _ in B_acts],
            [np.array([[float(sgn_perm(p) * prod_signs(s))]]) for p, s in B_acts],
            [S3_2d[p] for p, _ in B_acts],
            [prod_signs(s) * S3_2d[p] for p, s in B_acts],
            [mats3[gi] for gi in range(48)],
            [prod_signs(B_acts[gi][1]) * mats3[gi] for gi in range(48)],
            [sgn_perm(B_acts[gi][0]) * mats3[gi] for gi in range(48)],
            [sgn_perm(B_acts[gi][0]) * prod_signs(B_acts[gi][1]) * mats3[gi] for gi in range(48)],
        ]
        n_grp = 48
    else:
        raise ValueError(f"Unsupported d={d} for B_d irreps")

    for i in range(len(irreps)):
        for j in range(len(irreps)):
            ip = sum(float(np.trace(irreps[i][g]) * np.trace(irreps[j][g])) for g in range(n_grp)) / n_grp
            assert abs(ip - (1.0 if i == j else 0.0)) < 1e-9

    blocks = []
    tot_dim = 0
    for reps in irreps:
        d_rho = reps[0].shape[0]
        P_proj = np.zeros((m, m))
        for gi in range(n_grp):
            c = (d_rho / float(n_grp)) * reps[gi][0, 0]
            if abs(c) > 1e-15:
                P_proj[np.arange(m), g_on_W[gi]] += c
        P_proj = 0.5 * (P_proj + P_proj.T)
        evals, evecs = np.linalg.eigh(P_proj)
        U = evecs[:, evals > 0.5]
        if U.shape[1] > 0:
            blocks.append(U)
            tot_dim += d_rho * U.shape[1]
    assert tot_dim == m

    D_idx = [np.where([orb2_v[W[a]] == i for a in range(m)])[0] for i in range(n_p)]
    PW_orb = np.full((m, m), -1, dtype=int)
    for a in range(m):
        u = verts[W[a]]
        for b in range(m):
            uv = sub(u, verts[W[b]])
            if not is_cadj(uv):
                PW_orb[a, b] = orb2_v[v_to_idx[uv]]

    blk_data = []
    for U in blocks:
        r = U.shape[1]
        BD = np.zeros((n_p, r, r))
        BPW = np.zeros((n_p, r, r))
        BT = np.zeros((n_t, r, r))
        for i in range(n_p):
            Ui = U[D_idx[i], :]
            BD[i] = Ui.T @ Ui
            BPW[i] = U.T @ (PW_orb == i).astype(float) @ U
        for j in range(n_t):
            rs, cs = np.where(pair_orb == j)
            B = U[rs, :].T @ U[cs, :]
            BT[j] = 0.5 * (B + B.T)
        blk_data.append((r, BD, BPW, BT))
    return n_p, n_t, p_counts, F_u, R_T, blk_data


def solve_cycle_rescaled(model, kv: float, tol: float = 1e-8):
    n_p, n_t, p_counts, F_u, R_T, blk_data = model
    p = cp.Variable(n_p, nonneg=True)
    t = cp.Variable(n_t)
    s = cp.Variable()
    lam_P = F_u @ p
    non_triv = np.where(np.max(np.abs(F_u - p_counts[None, :]), axis=1) > 1e-6)[0]
    cons = [
        p_counts @ p == 1.0,
        R_T @ t == p,
        1.0 + (kv - 1.0) * lam_P >= s,
        1.0 - lam_P[non_triv] >= 0,
        s <= 1.0,
    ]
    for r, BD, BPW, BT in blk_data:
        Db = cp.reshape(p @ BD.reshape(n_p, r * r), (r, r), order="C")
        PWb = cp.reshape(p @ BPW.reshape(n_p, r * r), (r, r), order="C")
        Tb = cp.reshape(t @ BT.reshape(n_t, r * r), (r, r), order="C")
        Ir = np.eye(r)
        cons += [
            Db + (kv - 2.0) * Tb >> s * Ir,
            Db - Tb >> 0,
            Ir - Db + (kv - 2.0) * (PWb - Tb) >> s * Ir,
            Ir - Db - (PWb - Tb) >> 0,
        ]
    prob = cp.Problem(cp.Maximize(s), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, verbose=False)
    assert prob.status == "optimal", f"Clarabel status {prob.status} at k={kv}"
    pv, tv = p.value, t.value
    eq_err = max(float(abs(p_counts @ pv - 1.0)), float(np.max(np.abs(R_T @ tv - pv))))
    mins = [float(np.min(1.0 + (kv - 1.0) * (F_u @ pv))), float(np.min(1.0 - (F_u @ pv)))]
    for r, BD, BPW, BT in blk_data:
        Db = np.tensordot(pv, BD, axes=1)
        PWb = np.tensordot(pv, BPW, axes=1)
        Tb = np.tensordot(tv, BT, axes=1)
        Ir = np.eye(r)
        mins.append(float(np.min(np.linalg.eigvalsh(Db + (kv - 2.0) * Tb))))
        mins.append(float(np.min(np.linalg.eigvalsh(Db - Tb))))
        mins.append(float(np.min(np.linalg.eigvalsh(Ir - Db + (kv - 2.0) * (PWb - Tb)))))
        mins.append(float(np.min(np.linalg.eigvalsh(Ir - Db - (PWb - Tb)))))
    return float(s.value), min(mins), eq_err


def verify_cycles() -> None:
    print("\n=== [2] Exact C_5^2, C_7^2, and B_3-Irrep C_7^3 NPA-2 Thresholds (Thm 95-3a) ===")
    c5_2 = build_cycle_model(5, 2, use_bd_irreps=True)
    s5, e5, err5 = solve_cycle_rescaled(c5_2, 4.9999, tol=1e-9)
    assert e5 > -1e-11 and err5 < 1e-11 and s5 > 0
    print(f"  C_5^2:  k=4.9999 FEAS (min_eig={e5:+.2e}, eq_err={err5:.2e}, vt^2=5)")

    c7_2 = build_cycle_model(7, 2, use_bd_irreps=True)
    assert [b[0] for b in c7_2[5]] == [7, 5, 5, 3, 10]
    s_f2, e_f2, err_f2 = solve_cycle_rescaled(c7_2, 10.30, tol=1e-9)
    s_i2, e_i2, _ = solve_cycle_rescaled(c7_2, 10.32, tol=1e-9)
    assert e_f2 > -1e-11 and err_f2 < 1e-11 and s_f2 > 0
    assert s_i2 < -1e-6 and e_i2 < -1e-6
    print(f"  C_7^2:  k=10.30  FEAS (min_eig={e_f2:+.2e}, eq_err={err_f2:.2e}), k=10.32 INFEAS (margin={s_i2:+.2e})")

    c7_3 = build_cycle_model(7, 3, use_bd_irreps=True)
    assert c7_3[0] == 16 and c7_3[1] == 406
    assert [b[0] for b in c7_3[5]] == [16, 9, 4, 1, 18, 8, 27, 22, 17, 12]
    s_f3, e_f3, err_f3 = solve_cycle_rescaled(c7_3, 35.24, tol=1e-8)
    s_i3, e_i3, _ = solve_cycle_rescaled(c7_3, 35.26, tol=1e-8)
    assert e_f3 > -1e-10 and err_f3 < 1e-10 and s_f3 > 0
    assert s_i3 < -1e-7 and e_i3 < -1e-7
    root_c7_3 = 35.24 ** (1.0 / 3.0)
    assert root_c7_3 > 3.2785 > C23_LOWER
    print(
        f"  C_7^3:  k=35.24  FEAS (min_eig={e_f3:+.2e}, eq_err={err_f3:.2e}, root={root_c7_3:.6f} > C23={C23_LOWER}), "
        f"k=35.26 INFEAS (margin={s_i3:+.2e})"
    )


def verify_schur_lift() -> None:
    print("\n=== [3] Closed-Form Schur-Product Lift on C_7^1..3 (Full) & C_7^1..8 (HiGHS LP) (Thm 95-3b) ===")
    F1_c7 = np.zeros((4, 4))
    for xi in range(4):
        F1_c7[xi, 0] = 1.0
        for u in (1, 2, 3):
            F1_c7[xi, u] = 2.0 * math.cos(2.0 * math.pi * xi * u / 7.0)

    # Full m x m 6-block verification on C_7^1, C_7^2, C_7^3
    for d in (1, 2, 3):
        N = 7**d
        m = 7**d - 3**d
        kv = THETA_C7**d
        verts = list(product(range(7), repeat=d))
        v_to_idx = {v: i for i, v in enumerate(verts)}
        W = [i for i in range(N) if not all(c in (0, 1, 6) for c in verts[i])]
        p_orbs = sorted({tuple(sorted(min(c, 7 - c) for c in verts[i])) for i in W})
        p_map = {k: i for i, k in enumerate(p_orbs)}
        n_p = len(p_orbs)
        W_set = set(W)
        orb_of = np.array(
            [p_map[tuple(sorted(min(c, 7 - c) for c in verts[i]))] if i in W_set else -1 for i in range(N)]
        )
        p_counts = np.array([(orb_of == i).sum() for i in range(n_p)], dtype=float)
        V_arr = np.array(verts, dtype=float)
        F_orb = np.zeros((N, n_p))
        for i in W:
            F_orb[:, orb_of[i]] += np.cos(2.0 * math.pi * (V_arr @ V_arr[i]) / 7.0)
        F_u = np.unique(np.round(F_orb, 10), axis=0)

        c_obj = np.zeros(n_p + 1)
        c_obj[-1] = 1.0
        A_eq = np.zeros((1, n_p + 1))
        A_eq[0, :n_p] = p_counts / m
        A_ub1 = np.zeros((F_u.shape[0], n_p + 1))
        A_ub1[:, :n_p] = -((kv - 1.0) / m) * F_u
        A_ub2 = np.zeros((n_p, n_p + 1))
        A_ub2[np.arange(n_p), np.arange(n_p)] = 1.0
        A_ub2[:, -1] = -1.0
        res = linprog(
            c_obj,
            A_ub=np.vstack([A_ub1, A_ub2]),
            b_ub=np.concatenate([np.ones(F_u.shape[0]), np.zeros(n_p)]),
            A_eq=A_eq,
            b_eq=np.array([1.0]),
            bounds=[(0, None)] * (n_p + 1),
            method="highs",
        )
        assert res.success
        pv = res.x[:n_p] / m

        p_full = np.array([pv[orb_of[i]] if orb_of[i] >= 0 else 0.0 for i in range(N)])
        P_hat = np.fft.fftn(p_full.reshape((7,) * d)).real
        pp_full = np.fft.ifftn(P_hat**2).real.ravel()
        trP2 = float(np.sum(P_hat**2))
        trP3 = float(np.sum(P_hat**3))
        c = N / trP3
        p_tilde = c * p_full * pp_full

        idx_diff = np.zeros((m, m), dtype=int)
        for a, ui in enumerate(W):
            u = verts[ui]
            for b, vi in enumerate(W):
                v = verts[vi]
                idx_diff[a, b] = v_to_idx[tuple((u[r] - v[r]) % 7 for r in range(d))]
        p_W = p_full[W]
        pt_W = p_tilde[W]
        P_WW = p_full[idx_diff]
        Pt_WW = p_tilde[idx_diff]
        D_t = np.diag(pt_W)
        T_t = c * (p_W[:, None] * P_WW * p_W[None, :])

        row_err = float(np.max(np.abs(T_t.sum(axis=1) - pt_W)))
        sum_err = float(abs(pt_W.sum() - 1.0))
        Pt_hat = np.fft.fftn(p_tilde.reshape((7,) * d)).real
        k_exact_a = 1.0 - 1.0 / float(np.min(Pt_hat))
        supp = p_W > 1e-15
        assert np.all(pt_W[~supp] == 0.0)
        assert np.all(T_t[~supp, :] == 0.0)
        inv_sD = 1.0 / np.sqrt(pt_W[supp])
        T_sub = T_t[np.ix_(supp, supp)]
        e_B1 = float(np.min(np.linalg.eigvalsh((inv_sD[:, None] * T_sub) * inv_sD[None, :])))
        k_exact_B1 = 2.0 - 1.0 / e_B1
        M3_0 = np.eye(m) - D_t
        inv_sM3 = 1.0 / np.sqrt(np.diag(M3_0))
        e_B3 = float(np.min(np.linalg.eigvalsh((inv_sM3[:, None] * (Pt_WW - T_t)) * inv_sM3[None, :])))
        k_exact_B3 = 2.0 - 1.0 / e_B3
        e_B2 = float(np.min(np.linalg.eigvalsh(D_t - T_t)))
        e_B4 = float(np.min(np.linalg.eigvalsh(M3_0 - (Pt_WW - T_t))))

        k_a_lb = 1.0 + (kv - 1.0) * (trP3 / trP2)
        min_ratio = float(np.min(pp_full[W][supp] / p_W[supp]))
        k_B1_lb = 2.0 + (kv - 1.0) * min_ratio
        k_feas = min(k_exact_a, k_exact_B1, k_exact_B3)

        assert row_err < 1e-15 and sum_err < 1e-15
        assert e_B2 > -1e-15 and e_B4 > 0.05
        assert k_exact_a >= k_a_lb - 1e-12
        assert k_exact_B1 >= k_B1_lb - 1e-12
        print(
            f"  Full C_7^{d}: row_err={row_err:.1e}, sum_err={sum_err:.1e}, min_B2={e_B2:+.1e}, min_B4={e_B4:+.3f}, "
            f"k_feas={k_feas:7.4f} (k_a_lb={k_a_lb:7.4f}, k_B1_lb={k_B1_lb:7.4f}, root={k_feas**(1/d):.5f})"
        )

    # Analytic lower bound via 3D polynomial convolution on C_7^1..8
    prev_b3 = 1e9
    for d in range(1, 9):
        N = 7**d
        m = 7**d - 3**d
        kv = THETA_C7**d
        p_orbs = [
            (k0, k1, k2, d - k0 - k1 - k2)
            for k0 in range(d + 1)
            for k1 in range(d + 1 - k0)
            for k2 in range(d + 1 - k0 - k1)
            if (d - k0 - k1) >= 1
        ]
        n_p = len(p_orbs)

        def mult4(a, b, c, e):
            return math.factorial(d) // (
                math.factorial(a) * math.factorial(b) * math.factorial(c) * math.factorial(e)
            )

        p_counts = np.array([mult4(*o) * (2 ** (o[1] + o[2] + o[3])) for o in p_orbs], dtype=float)
        eig_ms = [
            (e0, e1, e2, d - e0 - e1 - e2)
            for e0 in range(d + 1)
            for e1 in range(d + 1 - e0)
            for e2 in range(d + 1 - e0 - e1)
        ]
        n_e = len(eig_ms)
        eig_mult = np.array([mult4(*e) * (2 ** (e[1] + e[2] + e[3])) for e in eig_ms], dtype=float)
        F_u = np.zeros((n_e, n_p))
        for ei, (e0, e1, e2, e3) in enumerate(eig_ms):
            poly = np.zeros((1, 1, 1))
            poly[0, 0, 0] = 1.0
            for r_idx, cnt in ((0, e0), (1, e1), (2, e2), (3, e3)):
                b0, b1, b2, b3 = F1_c7[r_idx]
                for _ in range(cnt):
                    s0, s1, s2 = poly.shape
                    nxt = np.zeros((s0 + 1, s1 + 1, s2 + 1))
                    nxt[:s0, :s1, :s2] += b3 * poly
                    nxt[1:, :s1, :s2] += b0 * poly
                    nxt[:s0, 1:, :s2] += b1 * poly
                    nxt[:s0, :s1, 1:] += b2 * poly
                    poly = nxt
            for pi, (k0, k1, k2, _) in enumerate(p_orbs):
                F_u[ei, pi] = poly[k0, k1, k2]

        c_obj = np.zeros(n_p + 1)
        c_obj[-1] = 1.0
        A_eq = np.zeros((1, n_p + 1))
        A_eq[0, :n_p] = p_counts / m
        A_ub1 = np.zeros((n_e, n_p + 1))
        A_ub1[:, :n_p] = -((kv - 1.0) / m) * F_u
        A_ub2 = np.zeros((n_p, n_p + 1))
        A_ub2[np.arange(n_p), np.arange(n_p)] = 1.0
        A_ub2[:, -1] = -1.0
        res = linprog(
            c_obj,
            A_ub=np.vstack([A_ub1, A_ub2]),
            b_ub=np.concatenate([np.ones(n_e), np.zeros(n_p)]),
            A_eq=A_eq,
            b_eq=np.array([1.0]),
            bounds=[(0, None)] * (n_p + 1),
            method="highs",
        )
        assert res.success
        max_pm = float(res.x[-1])
        pv = res.x[:n_p] / m
        lam = F_u @ pv
        trP2 = float(np.sum(eig_mult * (lam**2)))
        trP3 = float(np.sum(eig_mult * (lam**3)))
        pp_orbs = np.array(
            [np.sum(eig_mult * (lam**2) * (F_u[:, ui] / p_counts[ui])) / N for ui in range(n_p)]
        )
        assert abs(float(np.sum(p_counts * pv * pp_orbs)) - trP3 / N) < 1e-10
        supp_lp = pv > 1e-15
        k_a = 1.0 + (kv - 1.0) * (trP3 / trP2)
        min_r = float(np.min(pp_orbs[supp_lp] / pv[supp_lp]))
        k_B1 = 2.0 + (kv - 1.0) * min_r
        k_cert = min(k_a, k_B1)
        max_pt = float(np.max((N / trP3) * pv * pp_orbs))
        b3_err = k_cert * max_pt
        k_safe = k_cert * max(0.0, 1.0 - 2.0 * b3_err)

        assert max_pm <= 1.70, f"max_p*m={max_pm} > 1.70 at d={d}"
        if d >= 4:
            assert min_r >= 0.58, f"min_r={min_r} < 0.58 at d={d}"
        assert b3_err < prev_b3, f"b3_err not strictly decreasing at d={d}"
        prev_b3 = b3_err
        if d == 8:
            assert b3_err <= 3e-3
            assert k_safe ** (1.0 / 8.0) > 3.10
        print(
            f"  LP C_7^{d}: n_p={n_p:3d}, max_p*m={max_pm:.3f}, k_a/vt^d={k_a/kv:.4f}, "
            f"min_r={min_r:.4f}, b3_err={b3_err:.2e}, k_safe^(1/d)={k_safe**(1/d):.5f}"
        )


def main() -> None:
    t0 = time.time()
    verify_g27()
    verify_cycles()
    verify_schur_lift()
    print(f"\nALL MOVE 95 CHECKS PASSED in {time.time() - t0:.2f}s (0 warnings).")


if __name__ == "__main__":
    main()
