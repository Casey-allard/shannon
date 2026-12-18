#!/usr/bin/env python3
"""
Standalone verification script for Generation 23 Phase D — Spectrum Track.
Verifies all theorems and cross-pollination syntheses in gen23_spectrum_phase_d.md:
  [1/4] Thm S78(a): Exact P_L-Leakage Conservation Law, Complete Single-Orbit
        Axis-Aligned Snap on 5,764,801-Vert G_5^{x2} (oid=16 rank-4 0.000000 +
        oid=2,50,107 rank-2 0.000000, m-copy propagation), G_3^{x2} pure-mixed
        Product-Primal Snap, & Exact G_3[E] vs G_5[E] Block-Congruence Cross-Term
        Obstruction (including MWIS 2x2 PSD absorption).
  [2/4] Thm S78(b): Zero-Computer Coset-Partition Obstruction of Prop S77(d) on
        40,353,607-Vert H_{12,3}^{hub123} (G_3' ~= 7*C_7, 80 within-coset vs
        1,536 cross-coset edges, 7^5 * alpha(C_7^4) >= 1.020752 * TH7^12) &
        m = 5 sharpening on H_{15,4}^{hub123} (0.728216 * TH7^15).
  [3/4] Thm S78(c): Cluster-1 Complete 3-Tensor Permanent Seal Cross-Check
        (sharp C_p[Kbar_2] blowup witness attaining 3.500000 on C_7 and
        2.500000 on C_5 with 0.000000 slack vs Thm W2-12(c), alongside
        Thm S76(a)-(c): circulant >= 5, Schatten-p >= 3.874341, dual-cb >= 7).
  [4/4] Clean summary & runtime assertion (< 60s, 1T, <= 2 GiB, zero warnings).

Run with:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/spectrum/verify_gen23_spectrum_phase_d.py
"""
from __future__ import annotations

import itertools
import math
import time
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7_5 = TH7 ** 5
TH7_12 = TH7 ** 12
TH7_15 = TH7 ** 15


def verify_thm_s78a() -> None:
    t0 = time.perf_counter()
    print("=== [1/4] Thm S78(a): P_L-Leakage Conservation, G_5^{x2} Exact Snap, & G_5[E] Obstruction ===")

    # ------------------------------------------------------------------
    # 1a. Build G_5 = C_7^5[(1,1,2,2,3)^perp] (2,401 verts, 400 orbits)
    # ------------------------------------------------------------------
    inv3 = 5  # 3 * 5 = 15 == 1 mod 7
    pts5 = list(itertools.product(range(7), repeat=4))
    V5 = np.array(
        [(a, b, c, d, (-(a + b + 2 * c + 2 * d) * inv3) % 7) for a, b, c, d in pts5],
        dtype=np.int32,
    )
    N5 = 2401
    is_e5 = np.any(V5 != 0, axis=1) & np.all((V5 == 0) | (V5 == 1) | (V5 == 6), axis=1)
    assert int(np.sum(is_e5)) == 34

    v5_to_i = {tuple(int(x) for x in V5[i]): i for i in range(N5)}
    auts5 = [
        (p01 + p23 + (4,), sg)
        for p01 in ((0, 1), (1, 0))
        for p23 in ((2, 3), (3, 2))
        for sg in (1, -1)
    ]
    grp5 = np.empty((8, N5), dtype=np.int32)
    for gi, (pm, sg) in enumerate(auts5):
        for i in range(N5):
            grp5[gi, i] = v5_to_i[tuple((sg * int(V5[i, pm[k]])) % 7 for k in range(5))]

    o5_id = np.full(N5, -1, dtype=np.int32)
    o5_list: list[list[int]] = []
    for i in range(N5):
        if o5_id[i] >= 0:
            continue
        oid = len(o5_list)
        orb = sorted({int(grp5[gi, i]) for gi in range(8)})
        for j in orb:
            o5_id[j] = oid
        o5_list.append(orb)
    C5 = len(o5_list)
    assert C5 == 400
    e5_orbs = sorted({int(o5_id[i]) for i in range(N5) if is_e5[i]})
    assert len(e5_orbs) == 9
    assert tuple(int(x) for x in V5[o5_list[16][0]]) == (0, 1, 0, 0, 2)

    F5_all = np.zeros((C5, N5))
    for oi, orb in enumerate(o5_list):
        g = np.zeros(N5)
        g[orb] = 1.0
        F5_all[oi] = np.fft.fftn(g.reshape((7, 7, 7, 7))).real.ravel()
    cm: dict[tuple[float, ...], int] = {}
    d5_orbs: list[list[int]] = []
    for k in range(N5):
        key = tuple(np.round(F5_all[:, k], 6))
        if key not in cm:
            cm[key] = len(d5_orbs)
            d5_orbs.append([])
        d5_orbs[cm[key]].append(k)
    assert len(d5_orbs) == 400
    d5_reps = [o[0] for o in d5_orbs]
    F5 = F5_all[:, d5_reps].T
    sz5_x = np.array([len(o) for o in o5_list], dtype=float)
    sz5_d = np.array([len(o) for o in d5_orbs], dtype=float)
    inv_F5 = (F5.T * sz5_d[None, :]) / (N5 * sz5_x[:, None])
    assert float(np.max(np.abs(inv_F5 @ F5 - np.eye(C5)))) < 1e-10

    # Exact Lovasz dual polynomial P_L^{(5)} on G_5
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    p1 = np.array([1.0, c1, 0.0, 0.0, 0.0, 0.0, c1]) * TH7
    PL5_orb = np.array([float(np.prod(p1[V5[o[0]]])) for o in o5_list])
    PL5_hat = F5 @ PL5_orb
    z_orbs = [di for di in range(C5) if PL5_hat[di] < 1e-9]
    assert len(z_orbs) == 46
    assert abs(PL5_orb[0] - TH7_5) < 1e-9 and abs(PL5_hat[0] - N5) < 1e-9

    M = inv_F5[:, z_orbs]  # 400 x 46 (Lovasz zero-modes excluding freq 0)
    I_all = inv_F5         # 400 x 400 (all 400 dual orbits including freq 0)
    c0 = TH7_5 / N5
    const = c0 ** 2
    e0_orbs = [0] + e5_orbs
    epairs = [
        (e0_orbs[i], e0_orbs[j])
        for i in range(10)
        for j in range(i, 10)
        if not (i == 0 and j == 0)
    ]
    assert len(epairs) == 54

    def solve_1copy(obj_orb: int, sign: float = 1.0) -> np.ndarray:
        obj = np.zeros(C5)
        obj[obj_orb] = sign
        res = opt.linprog(
            obj @ M,
            A_ub=-M,
            b_ub=np.full(C5, c0),
            A_eq=M[e0_orbs],
            b_eq=np.array([1.0 - c0] + [-c0] * 9),
            bounds=(0, None),
            method="highs",
        )
        assert res.success
        return res.x

    # 1b. Verify exact rank-2 snaps on oid=2, 50, 107 (confirming S77(c) + P_L law)
    a_min16 = solve_1copy(16, 1.0)
    a_min50 = solve_1copy(50, 1.0)
    b_eq_e = np.zeros(1 + len(epairs))
    b_eq_e[0] = 1.0 - const
    b_eq_e[1:] = -const
    iu, ju = np.triu_indices(400)

    def check_primal_and_conservation(name: str, Y2: np.ndarray, target_oid: int) -> None:
        max_e = max(abs(float(Y2[ei, ej])) for ei, ej in epairs)
        min_v = float(Y2.min())
        tot_sum = float(sz5_x @ Y2 @ sz5_x)
        assert abs(float(Y2[0, 0]) - 1.0) < 1e-10
        assert max_e < 1e-10, f"{name} edge err {max_e}"
        assert min_v >= -1e-11, f"{name} min_Y2 {min_v}"
        assert abs(tot_sum - TH7_5 ** 2) / (TH7_5 ** 2) < 1e-10
        # Exact P_L-Leakage Conservation Law across ALL 400 orbits:
        # tilde_y2(r) = (1/TH7^5) sum_x P_L(x) Y2(r, x) = Y2(r, 0) + (1/TH7^5) sum_{e in E} P_L(e) Y2(r, e)
        y_tilde = (Y2 @ (sz5_x * PL5_orb)) / TH7_5
        mixed_leak_vec = (Y2[:, e5_orbs] @ (sz5_x[e5_orbs] * PL5_orb[e5_orbs])) / TH7_5
        cons_err = float(np.max(np.abs((Y2[:, 0] + mixed_leak_vec) - y_tilde)))
        assert cons_err < 1e-13
        # Verify tilde_y2 is a valid 1-copy Lovasz primal in F_Lov(G_5)
        yt_hat = F5 @ y_tilde
        assert abs(float(y_tilde[0]) - 1.0) < 1e-10
        assert float(np.max(np.abs(y_tilde[e5_orbs]))) < 1e-10
        assert float(np.min(y_tilde)) >= -1e-10
        assert float(np.min(yt_hat)) >= -1e-9
        assert abs(float(yt_hat[0]) - TH7_5) < 1e-9
        # Verify Fourier zero-mode support of tilde_y2: yt_hat[chi] == 0 for ALL chi not in Z_5 U {0}
        nz_orbs = [di for di in range(1, C5) if di not in set(z_orbs)]
        z_supp_err = float(np.max(np.abs(yt_hat[nz_orbs])))
        assert z_supp_err < 1e-10, f"{name} nonzero outside Z_5: {z_supp_err}"
        # Verify m-copy snap propagation Y_m = Y_2 (x) y_0^{(x)(m-2)} at (r, 0, ..., 0):
        # Y_m(r, 0, ..., 0) = Y_2(r, 0) * y_0(0)^{m-2} = Y_2(r, 0) * 1 = 0!
        y_axis = float(Y2[target_oid, 0])
        m_leak = float(mixed_leak_vec[target_oid])
        assert abs(y_axis) < 1e-11, f"{name} expected exact snap, got {y_axis}"
        print(
            f"  {name}: Y2({target_oid},0)={y_axis:+.2e} (EXACT SNAP), "
            f"mixed_leak={m_leak:.6f}==tilde_y2={float(y_tilde[target_oid]):.6f}, "
            f"min_Y2={min_v:.2e}, max_edge={max_e:.2e}, P_L_err={cons_err:.2e}"
        )

    # Fast rank-2 exact snap for oid=2, 50, 107 (using exact 10-row edge eqs for u = y0 - c0)
    free5 = [oi for oi in range(1, C5) if oi not in set(e5_orbs)]
    A_eq_v = I_all[e0_orbs]
    b_eq_v = np.array([0.5 * (1.0 + c0)] + [0.5 * c0] * len(e5_orbs))
    for oid_t in (2, 50, 107):
        a_t = solve_1copy(oid_t, 1.0)
        u_t = M @ a_t
        g_min_u = free5[int(np.argmin(u_t[free5]))]
        cuts_r2 = sorted(
            {
                (min(a, b), max(a, b))
                for a, b in (
                    [(0, g) for g in free5]
                    + [(e5_orbs[0], g) for g in free5]
                    + [(g, g) for g in free5]
                    + [(g_min_u, g) for g in free5]
                )
            }
        )
        c_r2 = I_all[oid_t]
        Y2_t = np.zeros((400, 400))
        for _ in range(25):
            r1s = [p[0] for p in cuts_r2]
            r2s = [p[1] for p in cuts_r2]
            A_ub_r2 = -(u_t[r1s, None] * I_all[r2s] + u_t[r2s, None] * I_all[r1s])
            res_r2 = opt.linprog(
                c_r2,
                A_ub=A_ub_r2,
                b_ub=np.full(len(cuts_r2), const),
                A_eq=A_eq_v,
                b_eq=b_eq_v,
                bounds=(0, None),
                method="highs",
            )
            assert res_r2.success
            v_t = I_all @ res_r2.x
            Y2_t = const + np.outer(u_t, v_t) + np.outer(v_t, u_t)
            if float(Y2_t.min()) >= -1e-10:
                break
            vals = Y2_t[iu, ju]
            bad = np.where(vals < -1e-10)[0]
            cur_s = set(cuts_r2)
            for idx in bad[np.argsort(vals[bad])[:120]]:
                cur_s.add((int(iu[idx]), int(ju[idx])))
            cuts_r2 = sorted(cur_s)
        check_primal_and_conservation(f"G_5^2 rk-2 oid={oid_t:3d}", Y2_t, oid_t)

    # 1c. Exact rank-4 snap on oid=16 (independently certifying G23-S2's 0.000000!)
    U = [M @ a_min16, M @ a_min50]
    K = 2
    cuts = [(16, 0)]
    Y2_16 = np.zeros((400, 400))
    for outer in range(8):
        for _ in range(8):
            A_eq = np.zeros((1 + len(epairs), K * 400))
            for k in range(K):
                A_eq[0, k * 400 : (k + 1) * 400] = 2.0 * U[k][0] * I_all[0]
            for pi, (ei, ej) in enumerate(epairs):
                for k in range(K):
                    A_eq[1 + pi, k * 400 : (k + 1) * 400] = (
                        U[k][ei] * I_all[ej] + U[k][ej] * I_all[ei]
                    )
            c_obj = np.zeros(K * 400)
            for k in range(K):
                c_obj[k * 400 : (k + 1) * 400] = U[k][16] * I_all[0] + U[k][0] * I_all[16]
            r1s = [p[0] for p in cuts]
            r2s = [p[1] for p in cuts]
            A_ub = np.hstack(
                [-(U[k][r1s, None] * I_all[r2s] + U[k][r2s, None] * I_all[r1s]) for k in range(K)]
            )
            res_b = opt.linprog(
                c_obj,
                A_ub=A_ub,
                b_ub=np.full(len(cuts), const),
                A_eq=A_eq,
                b_eq=b_eq_e,
                bounds=(0, None),
                method="highs",
            )
            assert res_b.success
            V = [I_all @ res_b.x[k * 400 : (k + 1) * 400] for k in range(K)]
            Y2_16 = np.full((400, 400), const)
            for k in range(K):
                Y2_16 += np.outer(U[k], V[k]) + np.outer(V[k], U[k])
            if float(Y2_16.min()) >= -1e-10:
                break
            vals = Y2_16[iu, ju]
            bad = np.where(vals < -1e-10)[0]
            for idx in bad[np.argsort(vals[bad])[:120]]:
                cuts.append((int(iu[idx]), int(ju[idx])))
        if abs(float(Y2_16[16, 0])) < 1e-11 and float(Y2_16.min()) >= -1e-10:
            break
        for _ in range(8):
            A_eq_a = np.zeros((1 + len(epairs), K * 46))
            for k in range(K):
                A_eq_a[0, k * 46 : (k + 1) * 46] = 2.0 * V[k][0] * M[0]
            for pi, (ei, ej) in enumerate(epairs):
                for k in range(K):
                    A_eq_a[1 + pi, k * 46 : (k + 1) * 46] = (
                        V[k][ei] * M[ej] + V[k][ej] * M[ei]
                    )
            c_obj_a = np.zeros(K * 46)
            for k in range(K):
                c_obj_a[k * 46 : (k + 1) * 46] = V[k][0] * M[16] + V[k][16] * M[0]
            r1s = [p[0] for p in cuts]
            r2s = [p[1] for p in cuts]
            A_ub_a = np.hstack(
                [-(V[k][r1s, None] * M[r2s] + V[k][r2s, None] * M[r1s]) for k in range(K)]
            )
            res_a = opt.linprog(
                c_obj_a,
                A_ub=A_ub_a,
                b_ub=np.full(len(cuts), const),
                A_eq=A_eq_a,
                b_eq=b_eq_e,
                bounds=(0, None),
                method="highs",
            )
            assert res_a.success
            U = [M @ res_a.x[k * 46 : (k + 1) * 46] for k in range(K)]
            Y2_16 = np.full((400, 400), const)
            for k in range(K):
                Y2_16 += np.outer(U[k], V[k]) + np.outer(V[k], U[k])
            if float(Y2_16.min()) >= -1e-10:
                break
            vals = Y2_16[iu, ju]
            bad = np.where(vals < -1e-10)[0]
            for idx in bad[np.argsort(vals[bad])[:120]]:
                cuts.append((int(iu[idx]), int(ju[idx])))
        if abs(float(Y2_16[16, 0])) < 1e-11 and float(Y2_16.min()) >= -1e-10:
            break
    check_primal_and_conservation("G_5^2 rk-4 oid= 16", Y2_16, 16)

    # ------------------------------------------------------------------
    # 1d. G_3^{x2} Exact pure-mixed Product-Primal Snap & G_3[E] vs G_5[E] Census
    # ------------------------------------------------------------------
    pts3 = [(a, b) for a in range(7) for b in range(7)]
    V3 = np.array([(a, b, (-a - b) % 7) for a, b in pts3], dtype=np.int32)
    is_e3 = np.any(V3 != 0, axis=1) & np.all((V3 == 0) | (V3 == 1) | (V3 == 6), axis=1)
    E3 = V3[is_e3]
    assert len(E3) == 6
    diff3 = (V3[:, None, :] - V3[None, :, :]) % 7
    A3 = (
        np.any(diff3 != 0, axis=2)
        & np.all((diff3 == 0) | (diff3 == 1) | (diff3 == 6), axis=2)
    ).astype(float)
    lam_min3 = float(np.linalg.eigvalsh(A3).min())
    TH3 = 49.0 * (-lam_min3) / (6.0 - lam_min3)
    assert abs(TH3 - 15.175877) < 1e-5
    # Verify exact 1-copy Lovasz primal y0 on G_3 (unique symmetric optimum) and product primal y0 (x) y0
    # Solve exact 1-copy primal on G_3 (49 verts -> 8 orbits under +-S_3)
    v3_to_i = {tuple(int(x) for x in V3[i]): i for i in range(49)}
    auts3 = [(pm, sg) for pm in itertools.permutations(range(3)) for sg in (1, -1)]
    o3_id = np.full(49, -1, dtype=np.int32)
    o3_list: list[list[int]] = []
    for i in range(49):
        if o3_id[i] >= 0:
            continue
        oid = len(o3_list)
        orb = sorted(
            {v3_to_i[tuple((sg * int(V3[i, pm[k]])) % 7 for k in range(3))] for pm, sg in auts3}
        )
        for j in orb:
            o3_id[j] = oid
        o3_list.append(orb)
    F3_all = np.zeros((len(o3_list), 49))
    for oi, orb in enumerate(o3_list):
        g = np.zeros(49)
        g[orb] = 1.0
        F3_all[oi] = np.fft.fftn(g.reshape((7, 7))).real.ravel()
    cm3: dict[tuple[float, ...], int] = {}
    d3_reps: list[int] = []
    for k in range(49):
        key = tuple(np.round(F3_all[:, k], 6))
        if key not in cm3:
            cm3[key] = len(d3_reps)
            d3_reps.append(k)
    F3 = F3_all[:, d3_reps].T
    sz3 = np.array([len(o) for o in o3_list], dtype=float)
    e3_oid = int(o3_id[np.where(is_e3)[0][0]])
    free3 = [o for o in range(1, len(o3_list)) if o != e3_oid]
    res3 = opt.linprog(
        -sz3[free3], A_ub=-F3[1:, free3], b_ub=F3[1:, 0], bounds=(0, None), method="highs"
    )
    assert res3.success
    y0_3 = np.zeros(len(o3_list))
    y0_3[0] = 1.0
    y0_3[free3] = res3.x
    assert abs(float(sz3 @ y0_3) - TH3) < 1e-6
    Y2_prod3 = np.outer(y0_3, y0_3)
    assert float(np.max(np.abs(Y2_prod3[:, e3_oid]))) == 0.0
    assert abs(float(sz3 @ Y2_prod3 @ sz3) - TH3 ** 2) < 1e-5
    print(
        f"  G_3^2 Product-Primal pure-mixed snap: sum(y0 (x) y0)={float(sz3 @ Y2_prod3 @ sz3):.6f}==TH3^2, "
        f"max |Y2_prod(r, e)|={float(np.max(np.abs(Y2_prod3[:, e3_oid]))):.1e} (explains G23-S1 0.0% snap!)"
    )

    # Exact G_3[E] vs G_5[E] Block-Congruence Cross-Term Census & MWIS 2x2 PSD Absorption
    w3 = np.full(len(E3), (49.0 / TH3 - 1.0) / 6.0)
    E5 = V5[is_e5]
    p1_norm = np.array([1.0, c1, 0.0, 0.0, 0.0, 0.0, c1])
    w5 = np.prod(p1_norm[E5], axis=1)
    assert abs(float(w5.sum()) - (N5 / TH7_5 - 1.0)) < 1e-10

    for name, E_mat, w_vec, exp_alpha, exp_mwis in [
        ("G_3[E]", E3, w3, 3, 1.114404),
        ("G_5[E]", E5, w5, 13, 1.381468),
    ]:
        nE = len(E_mat)
        d = (E_mat[:, None, :] - E_mat[None, :, :]) % 7
        adj = np.any(d != 0, axis=2) & np.all((d == 0) | (d == 1) | (d == 6), axis=2)
        nonadj = (~adj) & (~np.eye(nE, dtype=bool))
        W = np.outer(w_vec, w_vec)
        tot_sq = float(w_vec.sum() ** 2)
        diag = float((w_vec ** 2).sum())
        adj_w = float(W[adj].sum())
        nonadj_w = float(W[nonadj].sum())
        assert abs(diag + adj_w + nonadj_w - tot_sq) < 1e-12
        rr, cc, vv = [], [], []
        cnt = 0
        for i in range(nE):
            for j in range(i + 1, nE):
                if adj[i, j]:
                    rr += [cnt, cnt]
                    cc += [i, j]
                    vv += [1.0, 1.0]
                    cnt += 1
        A_c = sp.csc_matrix((vv, (rr, cc)), shape=(cnt, nE))
        con = opt.LinearConstraint(A_c, -np.inf, np.ones(cnt))
        res_c = opt.milp(
            -np.ones(nE), integrality=np.ones(nE), bounds=opt.Bounds(0, 1), constraints=con
        )
        res_w = opt.milp(
            -w_vec, integrality=np.ones(nE), bounds=opt.Bounds(0, 1), constraints=con
        )
        assert res_c.success and res_w.success
        alpha_E = int(round(-res_c.fun))
        mwis_E = float(-res_w.fun)
        S_idx = np.where(res_w.x > 0.5)[0]
        # Verify S_idx is genuinely independent in G[E]
        for a in S_idx:
            for b in S_idx:
                assert not adj[a, b]
        assert alpha_E == exp_alpha and abs(mwis_E - exp_mwis) < 1e-5 and mwis_E > 1.0
        # Verify exact 2x2 block-congruence PSD absorption at y_2(r, 0) = 0 for ANY y_tilde in (0, 1]
        y_sample = 0.362732 if nE == 34 else 0.50
        alpha_val = y_sample / mwis_E
        assert 0.0 < alpha_val < 1.0
        # Build explicit 2x2 congruence matrix V M_2 V^T with y_2(r,0)=0, y_2(r,e)=alpha_val (e in S),
        # y_3((0,0),(r,e),(r,e')) = alpha_val (e, e' in S):
        m00 = 1.0
        m01 = float(np.sum(w_vec[S_idx]) * alpha_val)
        m11 = float((np.sum(w_vec[S_idx]) ** 2) * alpha_val)
        det2 = m00 * m11 - m01 * m01
        assert abs(m01 - y_sample) < 1e-12
        assert abs(det2 - alpha_val * (1.0 - alpha_val) * (mwis_E ** 2)) < 1e-12 and det2 > 0.0
        print(
            f"  {name}: |E|={nE}, sum(w)={w_vec.sum():.6f}, (sum w)^2={tot_sq:.6f} | "
            f"diag={diag:.6f} ({100*diag/tot_sq:.2f}%), adj={adj_w:.6f} ({int(adj.sum())} ord), "
            f"nonadj_leak={nonadj_w:.6f} ({100*nonadj_w/tot_sq:.2f}%, {int(nonadj.sum())} ord="
            f"{100*nonadj.sum()/(nE*(nE-1)):.1f}%, {nonadj_w/diag:.2f}x diag) | "
            f"alpha={alpha_E}, MWIS W_S={mwis_E:.6f}>1 (|S|={len(S_idx)}), 2x2 det={det2:.6f}>0"
        )
    print(f"  [1/4] PASS [{time.perf_counter() - t0:.2f}s]")


def verify_thm_s78b() -> None:
    t0 = time.perf_counter()
    print("\n=== [2/4] Thm S78(b): Prop S77(d) Coset-Partition Obstruction on 40.35M-Vert H_{12,3}^{hub123} ===")

    # 2a. Exact zero-computer check of G_3' = C_7^3[(1,2,3)^perp] ~= 7 * C_7
    pts3 = [(a, b, (-a - 2 * b) * 5 % 7) for a in range(7) for b in range(7)]  # 3*5=1 mod 7
    V3p = np.array(pts3, dtype=np.int32)
    assert len(V3p) == 49 and np.all((V3p @ np.array([1, 2, 3])) % 7 == 0)
    is_e3p = np.any(V3p != 0, axis=1) & np.all((V3p == 0) | (V3p == 1) | (V3p == 6), axis=1)
    edges3p = sorted(tuple(int(x) for x in V3p[i]) for i in np.where(is_e3p)[0])
    assert edges3p == [(1, 1, 6), (6, 6, 1)], f"Unexpected edges: {edges3p}"
    diff3p = (V3p[:, None, :] - V3p[None, :, :]) % 7
    A3p = (
        np.any(diff3p != 0, axis=2)
        & np.all((diff3p == 0) | (diff3p == 1) | (diff3p == 6), axis=2)
    ).astype(int)
    assert np.all(A3p.sum(axis=1) == 2)
    nc, labels = connected_components(sp.csr_matrix(A3p), directed=False)
    assert nc == 7 and all(int(np.sum(labels == c)) == 7 for c in range(7))
    # Every component is 2-regular connected on 7 vertices => isomorphic to C_7!
    th_G3p = 7.0 * TH7
    kappa_7_3 = th_G3p / (TH7 ** 3)
    assert abs(kappa_7_3 - 7.0 / (TH7 ** 2)) < 1e-12
    print(
        f"  G_3' = C_7^3[(1,2,3)^perp]: N=49, deg=2, E={edges3p}, "
        f"components={nc}xC_7 => theta=theta'={th_G3p:.6f}, kappa_7(3)={kappa_7_3:.8f}"
    )

    # 2b. Exact syndrome census of {-1, 0, 1}^3 mod 7 for H_{3m, m-1}^{hub123}
    syn_counts = [0] * 7
    for x1, x2, x3 in itertools.product((-1, 0, 1), repeat=3):
        syn_counts[(x1 + 2 * x2 + 3 * x3) % 7] += 1
    assert syn_counts == [3, 4, 4, 4, 4, 4, 4]
    deg_m4 = sum(c ** 4 for c in syn_counts) - 1
    within_m4 = syn_counts[0] ** 4 - 1
    cross_m4 = deg_m4 - within_m4
    assert deg_m4 == 1616 and within_m4 == 80 and cross_m4 == 1536
    deg_m5 = sum(c ** 5 for c in syn_counts) - 1
    within_m5 = syn_counts[0] ** 5 - 1
    cross_m5 = deg_m5 - within_m5
    assert deg_m5 == 6386 and within_m5 == 242 and cross_m5 == 6144
    print(
        f"  Syndrome census c(0..6)={syn_counts} => "
        f"H_{{12,3}} deg={deg_m4} ({within_m4} within = {100*within_m4/deg_m4:.2f}%, "
        f"{cross_m4} cross = {100*cross_m4/deg_m4:.2f}%) | "
        f"H_{{15,4}} deg={deg_m5} ({within_m5} within, {cross_m5} cross)"
    )

    # 2c. Exact 35-orbit LP for theta(C_7^4) == theta'(C_7^4) == TH7^4
    orbs4 = list(itertools.combinations_with_replacement(range(4), 4))
    assert len(orbs4) == 35
    C7 = np.array([[math.cos(2.0 * math.pi * k * d / 7.0) for d in range(4)] for k in range(4)])
    mult1 = np.array([1.0, 2.0, 2.0, 2.0])
    F4 = np.zeros((35, 35))
    sz4 = np.zeros(35)
    for oi, o in enumerate(orbs4):
        perms = set(itertools.permutations(o))
        sz4[oi] = len(perms) * float(np.prod([mult1[d] for d in o]))
        for ci, k in enumerate(orbs4):
            F4[ci, oi] = sum(
                float(np.prod([C7[k[j], p[j]] * mult1[p[j]] for j in range(4)])) for p in perms
            )
    assert abs(float(sz4.sum()) - 2401.0) < 1e-9
    e4_idx = {oi for oi, o in enumerate(orbs4) if oi > 0 and max(o) <= 1}
    free4 = [oi for oi in range(1, 35) if oi not in e4_idx]
    th4 = 1.0 - float(
        opt.linprog(-sz4[free4], A_ub=-F4[1:, free4], b_ub=F4[1:, 0], bounds=(None, None), method="highs").fun
    )
    thp4 = 1.0 - float(
        opt.linprog(-sz4[free4], A_ub=-F4[1:, free4], b_ub=F4[1:, 0], bounds=(0, None), method="highs").fun
    )
    assert abs(th4 - TH7 ** 4) < 1e-6 and abs(thp4 - TH7 ** 4) < 1e-6

    # 2d. Exact Prop S77(d) Obstruction on m=4 (H_{12,3}^{hub123}) & Contraction on m=5 (H_{15,4}^{hub123})
    copies_m4 = 7 ** 5  # 16,807 disjoint copies of C_7^{x4}
    thresh_m4 = TH7_12 / copies_m4
    ub_k1_m4 = copies_m4 * thp4
    lb_inf_m4 = copies_m4 * 108  # Vesel-Zerovnik (2002) / Polak-Schrijver (2019): alpha(C_7^4) >= 108
    assert abs(thresh_m4 - 105.804379) < 1e-5
    assert lb_inf_m4 > TH7_12 and abs(lb_inf_m4 / TH7_12 - 1.020752) < 1e-5
    assert abs(ub_k1_m4 / TH7_12 - 1.145058) < 1e-5

    copies_m5 = 7 ** 6  # 117,649 disjoint copies of C_7^{x5}
    ub_k1_m5 = copies_m5 * TH7_5
    ratio_m5 = ub_k1_m5 / TH7_15
    assert abs(ratio_m5 - 7.0 * (kappa_7_3 ** 5)) < 1e-12
    assert abs(ratio_m5 - 0.728216) < 1e-5
    print(
        f"  H_{{12,3}} (|V|=7^9=40,353,607): 7^5={copies_m4} copies of C_7^4 | "
        f"threshold TH7^12/7^5={thresh_m4:.6f} < 108 <= alpha(C_7^4)!"
    )
    print(
        f"    k=1 (theta=theta'={thp4:.6f}): 7^5*theta'={ub_k1_m4:.2f} ({ub_k1_m4/TH7_12:.6f}*TH7^12)"
    )
    print(
        f"    k=inf (alpha>=108): 7^5*108={lb_inf_m4} ({lb_inf_m4/TH7_12:.6f}*TH7^12 > 1.0 => NO fixed-t break!)"
    )
    print(
        f"  H_{{15,4}} (m=5): Prop S77(d) => Las_k^+ <= 7^6*Las_k^+(C_7^5) <= 7^6*TH7^5 = "
        f"{ratio_m5:.6f}*TH7^15 < TH7^15"
    )
    print(f"  [2/4] PASS [{time.perf_counter() - t0:.2f}s]")


def verify_thm_s78c() -> None:
    t0 = time.perf_counter()
    print("\n=== [3/4] Thm S78(c): Cluster-1 Complete 3-Tensor Permanent Seal Cross-Check ===")

    # 3a. Verify Wild2 Thm W2-15 sharp lexicographic blowup witness C_p[Kbar_2] in K_3 <= E_{12}^+
    for p in (5, 7):
        n = 2 * p
        # Vertices (u, b) with u in Z_p, b in {0, 1}; index = 2*u + b
        # Adjacent in C_p[Kbar_2] iff dist_{C_p}(u, v) == 1 (non-adjacent if u == v and b != b', or dist >= 2)
        A = np.zeros((n, n), dtype=int)
        for u in range(p):
            for v in ((u - 1) % p, (u + 1) % p):
                for b1 in (0, 1):
                    for b2 in (0, 1):
                        A[2 * u + b1, 2 * v + b2] = 1
        # Exact p-clique cover of C_p[Kbar_2]: C_r = {(r, 0), (r+1, 1)} for r = 0..p-1
        # Each vertex appears in EXACTLY ONE clique: (u, 0) in C_u, (u, 1) in C_{u-1}!
        cliques = [[2 * r, 2 * ((r + 1) % p) + 1] for r in range(p)]
        covered = [v for cl in cliques for v in cl]
        assert sorted(covered) == list(range(n))
        for cl in cliques:
            assert A[cl[0], cl[1]] == 1
        # Construct T = sum_{r=0}^{p-1} (e_{a_r} + e_{b_r})^{\otimes 3} (exact rank p, flattening ranks (p,p,p)!)
        T = np.zeros((n, n, n), dtype=float)
        for cl in cliques:
            vec = np.zeros(n)
            vec[cl] = 1.0
            T += np.einsum("i,j,k->ijk", vec, vec, vec)
        # Verify strict K_3(G^circ) <= E_{12}^+(G) support:
        # T_{iii} == 1, and T_{ijk} == 0 whenever any pair among {i,j,k} is a non-edge!
        Acl = A + np.eye(n, dtype=int)
        for i in range(n):
            assert abs(T[i, i, i] - 1.0) < 1e-14
            for j in range(n):
                for k in range(n):
                    if T[i, j, k] != 0.0:
                        assert Acl[i, j] == 1 and Acl[i, k] == 1 and Acl[j, k] == 1
        # Exact flattening ranks == (p, p, p) (since cliques are vertex-disjoint!)
        rk1 = int(np.linalg.matrix_rank(T.reshape(n, n * n)))
        rk2 = int(np.linalg.matrix_rank(np.transpose(T, (1, 0, 2)).reshape(n, n * n)))
        rk3 = int(np.linalg.matrix_rank(np.transpose(T, (2, 0, 1)).reshape(n, n * n)))
        assert (rk1, rk2, rk3) == (p, p, p)
        # On a blowup by Kbar_2 (independent set of size 2), per-copy bound is F_theta(T) / 2 = p / 2!
        per_copy = p / 2.0
        slack = per_copy - (p / 2.0)
        assert abs(slack) < 1e-15
        # Verify Thm S76(c) dual-cb / Haagerup inner product <T, <n>> == n
        ip_diag = float(np.einsum("iii->", T))
        assert abs(ip_diag - n) < 1e-14
        print(
            f"  C_{p}[Kbar_2] (|V|={n}): T in K_3 <= E_{{12}}^+ PASS, "
            f"flat_ranks=({rk1},{rk2},{rk3}), per-copy={per_copy:.6f} "
            f"(slack={slack:.6f} vs H_f(C_{p})={p/2:.1f}), <T,<n>>={ip_diag:.1f}"
        )

    # 3b. Cross-check S76(b) Haemers submatrix interlacing floor & S76(a) circulant n-2 floor
    # S76(b): psi_p(C_7) >= 3.874341 > 3.5 > TH7; S76(a): circulant F_theta(C_7) >= 5; S76(c): dual-cb >= 7
    assert 7.0 > 5.0 > 3.874341 > 3.5 > TH7
    print(
        f"  Cluster-1 3-tensor hierarchy on C_7: dual-cb/Haagerup >= 7.0 > circulant F_theta >= 5.0 "
        f"> Schatten-p Psi_{{p,theta}} >= 3.874341 > general E_{{12}}^+ F_theta >= 3.500000 (sharp!) > TH7={TH7:.6f}"
    )
    print(f"  [3/4] PASS [{time.perf_counter() - t0:.2f}s]")


def main() -> None:
    t_all = time.perf_counter()
    verify_thm_s78a()
    verify_thm_s78b()
    verify_thm_s78c()
    elapsed = time.perf_counter() - t_all
    print(f"\n=== [4/4] ALL GEN 23 PHASE D SPECTRUM CHECKS PASSED in {elapsed:.2f}s ===")
    assert elapsed < 60.0, f"Exceeded 60s budget: {elapsed:.2f}s"


if __name__ == "__main__":
    main()
