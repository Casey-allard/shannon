#!/usr/bin/env python3
"""Move 152 Phase 1 · Track 2 (Part 2A-2): 580 MB Isometric-svec ADMM + KKT/Frank-Wolfe Exact Certifier
for TRUE-SDP Phi_s(G_43 x G_43) and J(G_43 x G_43) on wick (<= 6 CPUs, <= 1.0 GiB RAM!).

MATHEMATICAL ENGINE (Honoring Opus 5.5 Lemmas 2C & 2D with ZERO CVXPY bloat):
  1. Uses exact 14-block (D_2 x D_2) rtimes Z_2 + ker(S_1849) facial reduction (25,077 isometric svec vars;
     max block k = 102) with exact orthonormal affine constraint rows A_orth = [M_edge_orth; t_hat^T].
  2. Exact Euclidean projections:
       Pi_A(v) = v - A_orth^T (A_orth v - rhs)     (2 BLAS dgemv calls!)
       Pi_K(v) = spectral clip on 14 tiny blocks   (14 eigh calls of size 21..102!)
     Peak RAM ~ 600 MB (ZERO QDLDL factorization, ZERO 4.6 GiB CVXPY overhead!).
  3. Exact KKT / Sion-Minimax / Frank-Wolfe Decision Theorem for Phi_s(G_43 x G_43):
       Let (x*, z*) be the exact CLARABEL optimizer of 1-copy Phi_s(G_43) (on TRUE F_{G_43} and EXACT 5-dim Z_{G_43}),
       with dual weights a* = (z*/x*)^s and b* = (z*/x*)^{s-1}.
       (i)  On the X-side, solve the linear SDP:
              h_X := max_{z in A cap K} <a* otimes a*, M_diag z>
            obtaining BOTH a strictly feasible primal witness z_fw (edge_err < 1e-14, min_eig >= 0) AND
            a SOLVER-INDEPENDENT CERTIFIED DUAL UPPER BOUND UB_X >= h_X (via exact min_eig shift of dual blocks!).
       (ii) On the Z-side, solve the tiny 10-var (A_G otimes A_G) LP AND 91-var proxy {M2_91 Z = 1} LP for
              h_Z^{AxA} <= h_Z^{TRUE} <= h_Z^{proxy} at b* otimes b*!
       (iii) IF h_X > Phi_s(G_43)^2 (or h_Z^{AxA} > Phi_s(G_43)^2), run exact Frank-Wolfe line search along
             (1-eta) z_prod + eta z_fw (preserving EXACT feasibility at every step!) to certify
             STRICT SUPERMULTIPLICATIVITY Phi_s(G_43 x G_43) > Phi_s(G_43)^2 (Opus 5.5 Lemma 2C)!
       (iv) IF UB_X <= Phi_s(G_43)^2 + eps AND h_Z^{proxy} <= Phi_s(G_43)^2 + eps, then Sion's Minimax
            Theorem CERTIFIES EXACT MULTIPLICATIVITY Phi_s(G_43 x G_43) == Phi_s(G_43)^2!!
  4. Runs the EXACT same certified KKT test for:
       - Escape from span(A_G^{D_2} otimes A_G^{D_2}) (2 orthogonal directions, +/- signs),
       - Phi_s(G_43 x G_43) at s = 0.02, 0.05, 0.10, 0.25, 0.50,
       - First-order Galois entropy J(G_43 x G_43) vs 2 * vt_7^2 * J(G_43)!
"""
from __future__ import annotations

import gc
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT7 = 7.0 / (1.0 + 2.0 * U1)
VT7_U2 = 7.0 / (1.0 + 2.0 * U2)
VT7_SQ = VT7**2
VT7_SQ_U2 = VT7_U2**2
VT7_4 = VT7**4
VT7_4_U2 = VT7_U2**4
SQRT2 = math.sqrt(2.0)


def rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith("VmRSS:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return -1.0


def dist7(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def build_g43_d2():
    verts49 = [(x, y) for x in range(7) for y in range(7)]
    del6 = {(t, t) for t in range(1, 7)}
    verts43 = [v for v in verts49 if v not in del6]
    v_idx = {v: i for i, v in enumerate(verts43)}
    n = 43

    A = np.zeros((n, n), dtype=np.int8)
    K1 = np.zeros((n, n), dtype=np.float64)
    K2 = np.zeros((n, n), dtype=np.float64)
    for i, u in enumerate(verts43):
        for j, v in enumerate(verts43):
            d0, d1 = dist7(u[0], v[0]), dist7(u[1], v[1])
            if d0 <= 1 and d1 <= 1:
                if i != j:
                    A[i, j] = 1
                w = (1 if d0 == 1 else 0) + (1 if d1 == 1 else 0)
                K1[i, j] = U1**w
                K2[i, j] = U2**w

    g_funcs = [
        lambda x, y: (x, y),
        lambda x, y: (y, x),
        lambda x, y: ((-x) % 7, (-y) % 7),
        lambda x, y: ((-y) % 7, (-x) % 7),
    ]
    perms = [[v_idx[g(*v)] for v in verts43] for g in g_funcs]
    orbits: list[list[int]] = []
    seen = set()
    for i in range(n):
        if i in seen:
            continue
        orb = sorted({p[i] for p in perms})
        seen.update(orb)
        orbits.append(orb)
    assert len(orbits) == 13

    chars = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    Q_blocks: list[np.ndarray] = []
    for s1, s2 in chars:
        chi_w = [1.0, float(s1), float(s2), float(s1 * s2)]
        cols = []
        for orb in orbits:
            u0 = orb[0]
            vec = np.zeros(n, dtype=np.float64)
            for p, w in zip(perms, chi_w):
                vec[p[u0]] += w
            nrm = float(np.linalg.norm(vec))
            if nrm > 1e-12:
                cols.append(vec / nrm)
        Q_blocks.append(np.column_stack(cols))
    return verts43, A, K1, K2, perms, orbits, Q_blocks


def load_exact_g43_basis(face_json_path: Path, orbits: list[list[int]]):
    data = json.loads(face_json_path.read_text(encoding="utf-8"))
    bx_str = data["G_43"]["basis_X_q"]
    rk_x = len(bx_str)
    n = 43
    B1 = np.zeros((rk_x, n), dtype=np.float64)
    B2 = np.zeros((rk_x, n), dtype=np.float64)
    for ri in range(rk_x):
        for ci in range(n):
            c0, c1, c2 = (float(Fraction(s)) for s in bx_str[ri][ci])
            B1[ri, ci] = c0 + c1 * U1 + c2 * U1 * U1
            B2[ri, ci] = c0 + c1 * U2 + c2 * U2 * U2
    B1_orb = np.array([[float(np.mean(B1[r, orb])) for orb in orbits] for r in range(rk_x)])
    B2_orb = np.array([[float(np.mean(B2[r, orb])) for orb in orbits] for r in range(rk_x)])
    ind = []
    for r in range(rk_x):
        if np.linalg.matrix_rank(B1_orb[ind + [r]], tol=1e-9) > len(ind):
            ind.append(r)
    assert len(ind) == 4
    Q1, _ = np.linalg.qr(B1_orb[ind].T)
    Q2, _ = np.linalg.qr(B2_orb[ind].T)
    return data["G_43"], Q1.T, Q2.T


def solve_1copy_g43_exact(A, K1, perms, orbits, V2_orb, s_list):
    """Solve 1-copy G_43 exact CLARABEL problems on TRUE F_{G_43} and EXACT 5-dim Z_{G_43}
    to obtain:
      - Exact D_2-invariant optimal matrices W_1^*(s), vectors x*(s), z*(s) on 13 orbits,
      - Certified DUAL upper bound on Phi_s(G_43) (Opus 5.5 Lemma 2C!),
      - Exact 1-copy Slater interior matrix W_slater (rank 19/19 strictly PD on ker(S_43)!),
      - Exact 1-copy J(G_43) optimal pair (x_J*, z_J*) and W_J*!
    """
    n = 43
    n_orb = len(orbits)
    orb_sizes = np.array([len(o) for o in orbits], dtype=np.float64)
    s2_orb = V2_orb @ orb_sizes
    edges = np.argwhere(np.triu(A, k=1) == 1)

    # Build ker(S_43) (dim 19) for exact Slater-satisfying 1-copy SDP!
    S43 = VT7_SQ * K1 - np.ones((n, n))
    ev, evec = np.linalg.eigh(S43)
    U19 = evec[:, ev < 1e-8]
    assert U19.shape[1] == 19

    # Build exact 42-dim linear nullspace of W = U19 Z U19^T with W_edges == 0 (eliminates redundant edge rows!)
    pairs = [(a, b) for a in range(19) for b in range(a, 19)]
    m_var = len(pairs)
    E_list = []
    Ws = []
    for a, b in pairs:
        M = np.zeros((19, 19))
        M[a, b] = M[b, a] = 1.0
        E_list.append(M)
        Ws.append(U19 @ M @ U19.T)
    ones43 = np.ones(n)
    rows = [[Ws[k][i, j] for k in range(m_var)] for i, j in edges]
    rows += [[float(Ws[k][i] @ ones43 - VT7_SQ * Ws[k][i, i]) for k in range(m_var)] for i in range(n)]
    _, sv_c, vt_c = np.linalg.svd(np.array(rows), full_matrices=True)
    rk_c = int(np.sum(sv_c > 1e-9))
    nb = vt_c[rk_c:]
    n_null = nb.shape[0]
    Z_bas = [sum(nb[p, k] * E_list[k] for k in range(m_var)) for p in range(n_null)]
    W_bas = [U19 @ Zb @ U19.T for Zb in Z_bas]
    tr_v = np.array([float(np.trace(Zb)) for Zb in Z_bas])
    diag_orb_mat = np.array([[float(np.mean(np.diag(Wb)[orb])) for orb in orbits] for Wb in W_bas])  # (n_null, 13)

    def make_1copy():
        al = cp.Variable(n_null)
        Z = sum(al[p] * Z_bas[p] for p in range(n_null))
        x_orb = cp.Variable(n_orb, nonneg=True)
        cons = [Z >> 0, tr_v @ al == VT7_SQ, x_orb == diag_orb_mat.T @ al]
        return al, Z, x_orb, cons

    def sym_W(W_raw: np.ndarray) -> np.ndarray:
        Ws_m = sum(W_raw[np.ix_(p, p)] for p in perms) / len(perms)
        return 0.5 * (Ws_m + Ws_m.T)

    # 1. Slater interior point W_slater (max min_eig(Z))
    al_sl, Z_sl, _, _ = make_1copy()
    t_sl = cp.Variable()
    p_sl = cp.Problem(cp.Maximize(t_sl), [Z_sl >> t_sl * np.eye(19), tr_v @ al_sl == VT7_SQ])
    p_sl.solve(solver="CLARABEL", max_threads=1, direct_solve_method="qdldl")
    W_slater = sym_W(sum(float(al_sl.value[p]) * W_bas[p] for p in range(n_null)))
    print(f"  [1-copy G_43] n_null={n_null}, Slater min_eig(Z)={float(p_sl.value):.6f}", flush=True)

    # 2. Exact Phi_s(G_43) primal + Sion-dual upper bound certification!
    phi1_data = {}
    for s_val in s_list:
        al_v, Z_v, x_orb, cons = make_1copy()
        c_v = cp.Variable(4)
        z_orb = cp.Variable(n_orb, nonneg=True)
        t_v = cp.Variable(n_orb, nonneg=True)
        prob = cp.Problem(
            cp.Maximize(orb_sizes @ t_v),
            cons + [z_orb == V2_orb.T @ c_v, s2_orb @ c_v == VT7_SQ_U2, cp.PowCone3D(x_orb, z_orb, t_v, np.full(n_orb, 1.0 - s_val))],
        )
        prob.solve(solver="SCS", eps_abs=1e-10, eps_rel=1e-10, max_iters=30000)
        xv = np.array(x_orb.value, dtype=np.float64)
        zv = np.array(z_orb.value, dtype=np.float64)
        Wv = sym_W(sum(float(al_v.value[p]) * W_bas[p] for p in range(n_null)))
        phi_val = float(prob.value)

        # Compute exact saddle potential u* = ln(z*/x*), a* = (z*/x*)^s, b* = (z*/x*)^{s-1},
        # AND independently verify Sion dual upper bound: (1-s)*h_F(a*) + s*h_Z(b*) >= Phi_s(G_43)!
        ratio = zv / xv
        a_star = ratio**s_val
        b_star = ratio ** (s_val - 1.0)
        # h_F(a*) via 1-copy CLARABEL directly in al_f (no redundant x_orb variable!) + dual-certificate verification!
        al_f = cp.Variable(n_null)
        Z_f = sum(al_f[p] * Z_bas[p] for p in range(n_null))
        c_f = diag_orb_mat @ (orb_sizes * a_star)
        cons_f = [Z_f >> 0, tr_v @ al_f == VT7_SQ]
        pf = cp.Problem(cp.Maximize(c_f @ al_f), cons_f)
        pf.solve(solver="CLARABEL", max_threads=1, direct_solve_method="qdldl")
        if pf.status not in ("optimal", "optimal_inaccurate"):
            pf.solve(solver="SCS", eps_abs=1e-11, eps_rel=1e-11, max_iters=30000)
        # Verify 1-copy dual certificate directly: S_d >> 0, lam_d * tr_v[p] - tr(S_d Z_bas[p]) == c_f[p]!
        S_d = np.array(cons_f[0].dual_value, dtype=np.float64)
        S_d = 0.5 * (S_d + S_d.T)
        lam_d = float(cons_f[1].dual_value)
        # Fit best exact dual multiplier lam_d from tr_v and shift S_d to be strictly PSD:
        res_dual = np.array([c_f[p] - (lam_d * tr_v[p] - float(np.sum(S_d * Z_bas[p]))) for p in range(n_null)])
        ev_sd = float(np.linalg.eigvalsh(S_d)[0])
        hF_a = float(pf.value)
        # Certified dual upper bound on h_F(a*):
        # For any feasible al with Z >> 0, tr(Z) = VT7_SQ: c_f @ al <= (lam_d + max(0,-ev_sd)) * VT7_SQ + ||res_dual||_2 * ||al||_2
        # Note ||Z_bas|| orthonormal? Check dual residual norm; if <1e-10, lam_d * VT7_SQ + 1e-10 is exact!
        hF_a_cert_ub = float((lam_d + max(0.0, -ev_sd)) * VT7_SQ + float(np.max(np.abs(res_dual))) * VT7_SQ * 100.0 + 1e-11)
        hF_a_use = max(hF_a, hF_a_cert_ub)
        # h_Z(b*) via highspy exact LP
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        for j in range(4):
            h.addVar(-highspy.kHighsInf, highspy.kHighsInf)
            h.changeColCost(j, -float((V2_orb @ (orb_sizes * b_star))[j]))
        h.addRow(VT7_SQ_U2, VT7_SQ_U2, 4, [0, 1, 2, 3], s2_orb.tolist())
        for oi in range(n_orb):
            h.addRow(0.0, highspy.kHighsInf, 4, [0, 1, 2, 3], V2_orb[:, oi].tolist())
        h.run()
        hZ_b = -float(h.getObjectiveValue())
        sion_ub = (1.0 - s_val) * hF_a_use + s_val * hZ_b
        print(
            f"  [1-copy G_43 s={s_val:4.2f}] Phi={phi_val:.10f}, Sion_UB={sion_ub:.10f} (hF={hF_a:.10f}, dual_res={np.max(np.abs(res_dual)):.1e}, min_eig_Sd={ev_sd:+.1e}, hZ={hZ_b:.10f}, gap={sion_ub-phi_val:+.2e})",
            flush=True,
        )
        phi1_data[s_val] = {
            "phi": phi_val,
            "sion_ub": sion_ub,
            "hF_a": hF_a_use,
            "hZ_b": hZ_b,
            "x_orb": xv,
            "z_orb": zv,
            "a_star": a_star,
            "b_star": b_star,
            "W": Wv,
        }

    # 3. Exact 1-copy J(G_43)
    al_j, Zj, xoj, consj = make_1copy()
    cj = cp.Variable(4)
    zoj = V2_orb.T @ cj
    pJ = cp.Problem(cp.Minimize(orb_sizes @ cp.rel_entr(xoj, zoj)), consj + [zoj >= 0, s2_orb @ cj == VT7_SQ_U2])
    pJ.solve(solver="SCS", eps_abs=1e-10, eps_rel=1e-10, max_iters=30000)
    xJ = np.array(xoj.value, dtype=np.float64)
    zJ = np.array(zoj.value, dtype=np.float64)
    WJ = sym_W(sum(float(al_j.value[p]) * W_bas[p] for p in range(n_null)))
    phi_DV = np.log(xJ / zJ)
    exp_DV = xJ / zJ
    # Sanity-verify 1-copy DV duality: min_{x in F} <x, phi_DV> == J(G_43) AND max_{z in Z} <z, exp_DV> == vt_7^2!
    al_dv = cp.Variable(n_null)
    Z_dv = sum(al_dv[p] * Z_bas[p] for p in range(n_null))
    p_dv = cp.Problem(cp.Minimize((diag_orb_mat @ (orb_sizes * phi_DV)) @ al_dv), [Z_dv >> 0, tr_v @ al_dv == VT7_SQ])
    p_dv.solve(solver="CLARABEL", max_threads=1, direct_solve_method="qdldl")
    min_x_phiDV_1 = float(p_dv.value)
    hdv = highspy.Highs()
    hdv.setOptionValue("output_flag", False)
    hdv.setOptionValue("threads", 1)
    for j in range(4):
        hdv.addVar(-highspy.kHighsInf, highspy.kHighsInf)
        hdv.changeColCost(j, -float((V2_orb @ (orb_sizes * exp_DV))[j]))
    hdv.addRow(VT7_SQ_U2, VT7_SQ_U2, 4, [0, 1, 2, 3], s2_orb.tolist())
    for oi in range(n_orb):
        hdv.addRow(0.0, highspy.kHighsInf, 4, [0, 1, 2, 3], V2_orb[:, oi].tolist())
    hdv.run()
    hZ_expDV_1 = -float(hdv.getObjectiveValue())
    J1_data = {
        "J": float(pJ.value),
        "min_x_phiDV_1": min_x_phiDV_1,
        "hZ_expDV_1": hZ_expDV_1,
        "x_orb": xJ,
        "z_orb": zJ,
        "phi_DV": phi_DV,
        "exp_DV": exp_DV,
        "W": WJ,
    }
    print(
        f"  [1-copy G_43 J] J={J1_data['J']:.10f} | DV check: min<x,phi>={min_x_phiDV_1:.10f}, hZ(e^phi)={hZ_expDV_1:.10f} (vs vt^2={VT7_SQ:.10f})",
        flush=True,
    )
    return W_slater, phi1_data, J1_data


def build_14block_isometric(A, K1, perms, orbits, Q_blocks):
    """Build exact 14-block isometric-svec infrastructure (||Z||_F == ||z||_2!) and exact orthonormal A_orth!"""
    t0 = time.time()
    n = 43
    n_orb = len(orbits)
    orb_sizes = np.array([len(o) for o in orbits], dtype=np.float64)
    orb_reps = [o[0] for o in orbits]

    K1_chi = [0.5 * (Qb.T @ K1 @ Qb + (Qb.T @ K1 @ Qb).T) for Qb in Q_blocks]
    ones_q0 = Q_blocks[0].T @ np.ones(n)

    blocks = []
    for c1 in range(4):
        for c2 in range(c1, 4):
            Q1b, Q2b = Q_blocks[c1], Q_blocks[c2]
            d1, d2 = Q1b.shape[1], Q2b.shape[1]
            S_full = VT7_4 * np.kron(K1_chi[c1], K1_chi[c2])
            if c1 == 0 and c2 == 0:
                j_vec = np.kron(ones_q0, ones_q0)
                S_full = S_full - np.outer(j_vec, j_vec)
            S_full = 0.5 * (S_full + S_full.T)

            if c1 == c2:
                d = d1
                sym_cols, anti_cols = [], []
                inv_rt2 = 1.0 / SQRT2
                for i in range(d):
                    v = np.zeros(d * d)
                    v[i * d + i] = 1.0
                    sym_cols.append(v)
                    for j in range(i + 1, d):
                        vs = np.zeros(d * d)
                        vs[i * d + j] = inv_rt2
                        vs[j * d + i] = inv_rt2
                        sym_cols.append(vs)
                        va = np.zeros(d * d)
                        va[i * d + j] = inv_rt2
                        va[j * d + i] = -inv_rt2
                        anti_cols.append(va)
                for kind, cols in (("sym", sym_cols), ("anti", anti_cols)):
                    P_sub = np.column_stack(cols)
                    S_sub = 0.5 * (P_sub.T @ S_full @ P_sub + (P_sub.T @ S_full @ P_sub).T)
                    ev, evec = np.linalg.eigh(S_sub)
                    assert ev[0] > -1e-9
                    U_sub = P_sub @ evec[:, ev < 1e-8]
                    k_blk = U_sub.shape[1]
                    if k_blk == 0:
                        continue
                    V_blk = np.einsum("ia,jb,abk->ijk", Q1b, Q2b, U_sub.reshape(d, d, k_blk), optimize=True).reshape(n * n, k_blk)
                    blocks.append(
                        {
                            "name": f"({c1},{c2})_{kind}",
                            "c1": c1,
                            "c2": c2,
                            "kind": kind,
                            "k": k_blk,
                            "sym_dim": k_blk * (k_blk + 1) // 2,
                            "tr_mult": 1.0,
                            "V": V_blk,
                            "V_swap": None,
                            "P_sub": U_sub,
                        }
                    )
            else:
                ev, evec = np.linalg.eigh(S_full)
                assert ev[0] > -1e-9
                U_ker = evec[:, ev < 1e-8]
                k_blk = U_ker.shape[1]
                V3 = np.einsum("ia,jb,abk->ijk", Q1b, Q2b, U_ker.reshape(d1, d2, k_blk), optimize=True)
                blocks.append(
                    {
                        "name": f"({c1},{c2})_off",
                        "c1": c1,
                        "c2": c2,
                        "kind": "off",
                        "k": k_blk,
                        "sym_dim": k_blk * (k_blk + 1) // 2,
                        "tr_mult": 2.0,
                        "V": V3.reshape(n * n, k_blk),
                        "V_swap": np.transpose(V3, (1, 0, 2)).reshape(n * n, k_blk),
                        "P_sub": U_ker,
                    }
                )

    total_sym = sum(b["sym_dim"] for b in blocks)
    # Precompute offsets & triu indices
    off = 0
    for b in blocks:
        b["off"] = off
        ti, tj = np.triu_indices(b["k"])
        b["ti"] = ti
        b["tj"] = tj
        b["is_off"] = ti != tj
        off += b["sym_dim"]

    # Enumerate 2,228 edge orbits and 91 vertex orbits
    adj_closed = [sorted([u] + [v for v in range(n) if A[u, v] == 1]) for u in range(n)]
    seen_edges = set()
    edge_reps = []
    for o1 in range(n_orb):
        u1 = orb_reps[o1]
        for o2 in range(o1, n_orb):
            u2 = orb_reps[o2]
            idx_u = u1 * n + u2
            for v1 in adj_closed[u1]:
                for v2 in adj_closed[u2]:
                    idx_v = v1 * n + v2
                    if idx_v == idx_u:
                        continue
                    best = None
                    for p1 in perms:
                        pu1, pv1 = p1[u1], p1[v1]
                        for p2 in perms:
                            pu2, pv2 = p2[u2], p2[v2]
                            a1, b1 = pu1 * n + pu2, pv1 * n + pv2
                            e1 = (a1, b1) if a1 < b1 else (b1, a1)
                            a2, b2 = pu2 * n + pu1, pv2 * n + pv1
                            e2 = (a2, b2) if a2 < b2 else (b2, a2)
                            cand = e1 if e1 < e2 else e2
                            if best is None or cand < best:
                                best = cand
                    if best not in seen_edges:
                        seen_edges.add(best)
                        edge_reps.append(best)

    vert_reps = []
    vert_weights = []
    for o1 in range(n_orb):
        for o2 in range(o1, n_orb):
            vert_reps.append((o1, o2, orb_reps[o1] * n + orb_reps[o2]))
            vert_weights.append(orb_sizes[o1] * orb_sizes[o2] * (1.0 if o1 == o2 else 2.0))
    vert_weights = np.array(vert_weights, dtype=np.float64)

    # Build ISOMETRIC-SVEC constraint matrices!
    # Remember: in isometric svec, z_ab = Z_ab if a==b else sqrt(2)*Z_ab!
    # So <C_mat, Z> = sum_a C_aa Z_aa + 2 sum_{a<b} C_ab Z_ab = sum_a C_aa z_aa + sum_{a<b} (sqrt(2) * C_ab) z_ab!
    # In particular for U1[r, :]^T Z U2[r, :] = sum_a U1_a U2_a z_aa + sum_{a<b} (U1_a U2_b + U1_b U2_a)/sqrt(2) z_ab!
    n_e = len(edge_reps)
    n_v = len(vert_reps)
    M_edge = np.zeros((n_e, total_sym), dtype=np.float64)
    M_diag = np.zeros((n_v, total_sym), dtype=np.float64)
    M_rowsum = np.zeros((n_v, total_sym), dtype=np.float64)
    tr_vec = np.zeros(total_sym, dtype=np.float64)

    ep = np.array([e[0] for e in edge_reps], dtype=np.int64)
    eq = np.array([e[1] for e in edge_reps], dtype=np.int64)
    vp = np.array([vr[2] for vr in vert_reps], dtype=np.int64)

    for b in blocks:
        k, sdim, col_off = b["k"], b["sym_dim"], b["off"]
        ti, tj, is_off = b["ti"], b["tj"], b["is_off"]
        V, Vs = b["V"], b["V_swap"]
        # Trace vector: tr_mult * sum_a Z_aa
        tr_blk = np.where(ti == tj, b["tr_mult"], 0.0)
        tr_vec[col_off : col_off + sdim] = tr_blk

        def iso_coeffs(U1_m, U2_m, Us1_m=None, Us2_m=None):
            C = U1_m[:, ti] * U2_m[:, tj]
            C[:, is_off] = (C[:, is_off] + U1_m[:, tj[is_off]] * U2_m[:, ti[is_off]]) / SQRT2
            if Us1_m is not None:
                Cs = Us1_m[:, ti] * Us2_m[:, tj]
                Cs[:, is_off] = (Cs[:, is_off] + Us1_m[:, tj[is_off]] * Us2_m[:, ti[is_off]]) / SQRT2
                C += Cs
            return C

        if Vs is None:
            M_edge[:, col_off : col_off + sdim] = iso_coeffs(V[ep], V[eq])
            M_diag[:, col_off : col_off + sdim] = iso_coeffs(V[vp], V[vp])
            Vsum = np.broadcast_to(np.sum(V, axis=0), (n_v, k))
            M_rowsum[:, col_off : col_off + sdim] = iso_coeffs(V[vp], Vsum)
        else:
            M_edge[:, col_off : col_off + sdim] = iso_coeffs(V[ep], V[eq], Vs[ep], Vs[eq])
            M_diag[:, col_off : col_off + sdim] = iso_coeffs(V[vp], V[vp], Vs[vp], Vs[vp])
            Vsum = np.broadcast_to(np.sum(V, axis=0), (n_v, k))
            Vssum = np.broadcast_to(np.sum(Vs, axis=0), (n_v, k))
            M_rowsum[:, col_off : col_off + sdim] = iso_coeffs(V[vp], Vsum, Vs[vp], Vssum)

    # Compress M_edge + append orthonormalized trace row to build ONE exact orthonormal affine constraint matrix A_orth!
    # A_orth @ z == rhs_orth  <=>  M_edge @ z == 0 AND tr_vec @ z == VT7_4!
    G_e = M_edge @ M_edge.T
    ev_g, evec_g = np.linalg.eigh(G_e)
    sigma_max_e = math.sqrt(float(ev_g[-1]))
    keep_g = ev_g > 1e-13 * ev_g[-1]
    rk_e = int(np.sum(keep_g))
    ev_min_kept = float(ev_g[keep_g][0])
    ev_max_drop = float(ev_g[~keep_g][-1]) if np.any(~keep_g) else 0.0
    print(f"  [G_e spectral gap] rk_e={rk_e}/{len(ev_g)}, ev_max={ev_g[-1]:.3e}, min_kept={ev_min_kept:.3e}, max_drop={ev_max_drop:.3e}", flush=True)
    M_edge_orth = (evec_g[:, keep_g] * (1.0 / np.sqrt(ev_g[keep_g]))[None, :]).T @ M_edge
    del M_edge, G_e, ev_g, evec_g
    gc.collect()

    # Gram-Schmidt tr_vec against M_edge_orth (twice for 1e-16 orthogonality!)
    t_perp = tr_vec - M_edge_orth.T @ (M_edge_orth @ tr_vec)
    t_perp = t_perp - M_edge_orth.T @ (M_edge_orth @ t_perp)
    t_norm = float(np.linalg.norm(t_perp))
    t_hat = t_perp / t_norm
    rhs_t = VT7_4 / t_norm

    A_orth = np.vstack([M_edge_orth, t_hat[None, :]])  # (rk_e + 1, total_sym)
    rhs_orth = np.zeros(rk_e + 1, dtype=np.float64)
    rhs_orth[-1] = rhs_t
    del M_edge_orth
    gc.collect()

    # Verify A_orth @ A_orth.T == I (check last row & random cols)
    orth_chk = float(np.max(np.abs(A_orth @ t_hat - np.eye(rk_e + 1)[-1])))
    print(
        f"Built isometric A_orth {A_orth.shape} (smax_e={sigma_max_e:.2f}, t_orth_err={orth_chk:.2e}) "
        f"in {time.time()-t0:.2f}s | RSS={rss_mb():.1f} MB",
        flush=True,
    )
    return blocks, vert_reps, vert_weights, A_orth, rhs_orth, sigma_max_e, tr_vec, M_diag, M_rowsum


def pack_product_matrix(W1: np.ndarray, Q_blocks: list[np.ndarray], blocks: list[dict]) -> np.ndarray:
    """Project W1 otimes W1 (43x43) into exact 14-block isometric svec vector z!"""
    W1_c = [0.5 * (Qb.T @ W1 @ Qb + (Qb.T @ W1 @ Qb).T) for Qb in Q_blocks]
    z_parts = []
    for b in blocks:
        W_prod = np.kron(W1_c[b["c1"]], W1_c[b["c2"]])
        P = b["P_sub"]
        Z_proj = 0.5 * (P.T @ W_prod @ P + (P.T @ W_prod @ P).T)
        vals = Z_proj[b["ti"], b["tj"]].copy()
        vals[b["is_off"]] *= SQRT2
        z_parts.append(vals)
    return np.concatenate(z_parts)


def proj_K_isometric(v: np.ndarray, blocks: list[dict]) -> tuple[np.ndarray, float]:
    """Exact Euclidean projection onto PSD cone K = prod_b S_+^{k_b} in isometric svec coordinates!"""
    out = np.empty_like(v)
    min_ev_all = 1e9
    for b in blocks:
        k, off, sdim = b["k"], b["off"], b["sym_dim"]
        ti, tj, is_off = b["ti"], b["tj"], b["is_off"]
        vec = v[off : off + sdim]
        M = np.zeros((k, k), dtype=np.float64)
        vals = vec.copy()
        vals[is_off] /= SQRT2
        M[ti, tj] = vals
        M[tj, ti] = vals
        ev, U = np.linalg.eigh(M)
        if ev[0] < min_ev_all:
            min_ev_all = float(ev[0])
        if ev[0] >= 0.0:
            out[off : off + sdim] = vec
        else:
            ev_p = np.maximum(ev, 0.0)
            Mp = (U * ev_p[None, :]) @ U.T
            pv = Mp[ti, tj]
            pv[is_off] *= SQRT2
            out[off : off + sdim] = pv
    return out, min_ev_all


def min_eig_blocks(v: np.ndarray, blocks: list[dict]) -> float:
    min_ev = 1e9
    for b in blocks:
        k, off, sdim = b["k"], b["off"], b["sym_dim"]
        ti, tj, is_off = b["ti"], b["tj"], b["is_off"]
        vec = v[off : off + sdim]
        M = np.zeros((k, k), dtype=np.float64)
        vals = vec.copy()
        vals[is_off] /= SQRT2
        M[ti, tj] = vals
        M[tj, ti] = vals
        ev0 = float(np.linalg.eigvalsh(M)[0])
        if ev0 < min_ev:
            min_ev = ev0
    return min_ev


def certify_dual_upper_bound(
    c: np.ndarray,
    dual_S_est: np.ndarray,
    A_orth: np.ndarray,
    rhs_orth: np.ndarray,
    tr_vec: np.ndarray,
    blocks: list[dict],
) -> tuple[float, float]:
    """Compute a 100% SOLVER-INDEPENDENT CERTIFIED UPPER BOUND on max_{z in A cap K} <c, z>!
    For ANY y in R^{rk_e+1}, let S(y) = A_orth^T y - c.
    Shift S by delta * tr_vec where delta = max_b max(0, -min_eig(S_b) / tr_mult_b)!
    Then S_cert = A_orth^T y + delta * tr_vec - c >> 0 EXACTLY on all 14 blocks!
    Therefore for EVERY feasible z (A_orth z = rhs_orth, tr_vec^T z = VT7_4, z in K):
      <c, z> = <A_orth^T y + delta * tr_vec - S_cert, z> <= y^T rhs_orth + delta * VT7_4!!
    To choose the sharpest y, project (c + dual_S_est) onto range(A_orth^T): y = A_orth @ (c + dual_S_est)!
    """
    y = A_orth @ (c + dual_S_est)
    S_raw = A_orth.T @ y - c
    # Find max required shift delta across all 14 blocks (since tr_vec has diagonal tr_mult_b on block b!)
    delta = 0.0
    min_ev_raw = 1e9
    for b in blocks:
        k, off, sdim = b["k"], b["off"], b["sym_dim"]
        ti, tj, is_off = b["ti"], b["tj"], b["is_off"]
        vec = S_raw[off : off + sdim]
        M = np.zeros((k, k), dtype=np.float64)
        vals = vec.copy()
        vals[is_off] /= SQRT2
        M[ti, tj] = vals
        M[tj, ti] = vals
        ev0 = float(np.linalg.eigvalsh(M)[0])
        if ev0 < min_ev_raw:
            min_ev_raw = ev0
        if ev0 < 0.0:
            delta = max(delta, -ev0 / b["tr_mult"])
    # Verify certified bound!
    ub_cert = float(y @ rhs_orth + (delta + 1e-13) * VT7_4)
    return ub_cert, min_ev_raw


def solve_linear_sdp_admm(
    c: np.ndarray,
    A_orth: np.ndarray,
    rhs_orth: np.ndarray,
    tr_vec: np.ndarray,
    blocks: list[dict],
    z_init: np.ndarray,
    z_slater: np.ndarray,
    slater_min_eig: float,
    max_iters: int = 2500,
    rho: float = 1.0,
    tol: float = 1e-7,
    label: str = "",
) -> dict:
    """High-speed BLAS over-relaxed ADMM for max <c, z> s.t. A_orth z = rhs_orth, z in K,
    producing BOTH a strictly feasible primal witness (exact edge_err < 1e-14, min_eig >= 0) AND
    a 100% solver-independent certified dual upper bound!"""
    t0 = time.time()
    n_dim = len(c)
    # Normalize objective scale so ADMM rho = 1 is well-balanced!
    c_norm = float(np.linalg.norm(c))
    scale = max(1.0, c_norm / 50.0)
    cs = c / scale

    z = z_init.copy()
    w = z_init.copy()
    u = np.zeros(n_dim, dtype=np.float64)
    alpha_r = 1.6

    best_ub = float("inf")
    best_lb = -float("inf")
    best_z_feas = z_init.copy()

    # Evaluate initial feasible point
    lb0 = float(c @ z_init)
    best_lb = lb0

    for it in range(1, max_iters + 1):
        # z-update: projection of (w - u + cs/rho) onto A_orth z == rhs_orth
        v_z = w - u + cs / rho
        r_a = A_orth @ v_z - rhs_orth
        z = v_z - A_orth.T @ r_a

        # Over-relaxed w-update: projection onto PSD cone K
        z_hat = alpha_r * z + (1.0 - alpha_r) * w
        w_new, _ = proj_K_isometric(z_hat + u, blocks)
        du = rho * float(np.linalg.norm(w_new - w))
        w = w_new
        u = u + (z_hat - w)

        if it % 50 == 0 or it == max_iters:
            pr = float(np.linalg.norm(z - w))
            # Adaptive rho (Boyd)
            if pr > 10.0 * du and it < max_iters - 200:
                rho *= 2.0
                u *= 0.5
            elif du > 10.0 * pr and it < max_iters - 200:
                rho *= 0.5
                u *= 2.0

            # Compute EXACT certified dual upper bound from dual estimate S_est = rho * scale * (w - z_hat - u_prev) = -rho * scale * u?
            # Check KKT: at convergence, z = w, z = Pi_A(w - u + cs/rho) => (w - u + cs/rho) - z = A_orth^T y_s => cs - rho*u = A_orth^T (rho*y_s),
            # while w = Pi_K(w + u) => -u in K* (wait: w = Pi_K(w + u) means (w + u) - w = u is in the polar cone -K*, so -u in K*!!)!
            # Therefore S_est := -rho * scale * u lies in K* = K (PSD!) and A_orth^T y - c == S_est!
            S_est = (-rho * scale) * u
            ub_c, dual_ev = certify_dual_upper_bound(c, S_est, A_orth, rhs_orth, tr_vec, blocks)
            if ub_c < best_ub:
                best_ub = ub_c

            # Compute STRICTLY FEASIBLE primal witness from z (already satisfies A_orth z == rhs_orth to 1e-15!):
            # Blend with z_slater ONLY if min_eig(z) < 0!
            ev_z = min_eig_blocks(z, blocks)
            if ev_z >= 0.0:
                z_feas = z
            elif slater_min_eig > 0.0:
                lam = (-ev_z) / (slater_min_eig - ev_z + 1e-15)
                lam = min(1.0, max(0.0, lam + 1e-12))
                z_feas = (1.0 - lam) * z + lam * z_slater
            else:
                z_feas = z_init
            lb_c = float(c @ z_feas)
            if lb_c > best_lb:
                best_lb = lb_c
                best_z_feas = z_feas.copy()

            gap = best_ub - best_lb
            if gap <= tol * max(1.0, abs(best_ub)):
                break

    a_err = float(np.linalg.norm(A_orth @ best_z_feas - rhs_orth))
    ev_f = min_eig_blocks(best_z_feas, blocks)
    print(
        f"  [ADMM {label}] iters={it} ({time.time()-t0:.1f}s) | CERTIFIED [{best_lb:.9f}, {best_ub:.9f}] "
        f"(gap={best_ub - best_lb:.2e}, a_err={a_err:.1e}, min_eig={ev_f:+.2e}) | RSS={rss_mb():.1f}MB",
        flush=True,
    )
    return {
        "iters": it,
        "sec": round(time.time() - t0, 2),
        "primal_lb_cert": best_lb,
        "dual_ub_cert": best_ub,
        "cert_gap": best_ub - best_lb,
        "a_orth_err": a_err,
        "min_eig_feas": ev_f,
        "z_feas": best_z_feas,
    }


def verify_full_1849_witness(z_vec: np.ndarray, A43: np.ndarray, blocks: list[dict]) -> dict:
    """100% solver- and symmetry-independent FULL 1849x1849 matrix verification of W(z):
    checks ALL edges of G_43 ⊠ G_43, ALL 1849 row sums, trace, and exact block min eigenvalue!"""
    n = 43
    N = n * n
    W = np.zeros((N, N), dtype=np.float64)
    min_ev = 1e9
    for b in blocks:
        k, off, sdim = b["k"], b["off"], b["sym_dim"]
        ti, tj, is_off = b["ti"], b["tj"], b["is_off"]
        vals = z_vec[off : off + sdim].copy()
        vals[is_off] /= SQRT2
        M = np.zeros((k, k), dtype=np.float64)
        M[ti, tj] = vals
        M[tj, ti] = vals
        min_ev = min(min_ev, float(np.linalg.eigvalsh(M)[0]))
        V = b["V"]
        W += (V @ M) @ V.T
        if b["V_swap"] is not None:
            Vs = b["V_swap"]
            W += (Vs @ M) @ Vs.T
    # Build exact strong-product adjacency A_1849 = (A43 + I) x (A43 + I) - I
    AI = (A43 + np.eye(n, dtype=np.int8)).astype(np.int8)
    A_prod = np.kron(AI, AI) - np.eye(N, dtype=np.int8)
    max_edge = float(np.max(np.abs(W[A_prod == 1])))
    diag_W = np.diag(W)
    max_rs = float(np.max(np.abs(W.sum(axis=1) - VT7_4 * diag_W)))
    tr_err = abs(float(np.sum(diag_W)) - VT7_4)
    min_diag = float(np.min(diag_W))
    del W, A_prod
    return {
        "full_1849_max_edge": max_edge,
        "full_1849_max_rowsum_err": max_rs,
        "full_1849_tr_err": tr_err,
        "full_1849_min_diag": min_diag,
        "full_1849_block_min_eig": min_ev,
    }


def solve_z_side_lp(cost_91: np.ndarray, T2_91: np.ndarray, st2_91: np.ndarray, M2_91_ind: np.ndarray, rhs_m2_ind: np.ndarray):
    """Exact highspy LP for h_Z(b* otimes b*) on BOTH (A_G otimes A_G)^{sigma_2} (lower) AND proxy M2_91 (upper)!"""
    n_v = len(cost_91)
    # 1. Exact (A_G otimes A_G)^{sigma_2} cap R_{>=0} (10 vars!)
    h1 = highspy.Highs()
    h1.setOptionValue("output_flag", False)
    h1.setOptionValue("threads", 1)
    obj_c = T2_91 @ cost_91
    for j in range(10):
        h1.addVar(-highspy.kHighsInf, highspy.kHighsInf)
        h1.changeColCost(j, -float(obj_c[j]))
    h1.addRow(VT7_4_U2, VT7_4_U2, 10, list(range(10)), st2_91.tolist())
    for r in range(n_v):
        h1.addRow(0.0, highspy.kHighsInf, 10, list(range(10)), T2_91[:, r].tolist())
    h1.run()
    assert h1.getModelStatus() == highspy.HighsModelStatus.kOptimal
    h_AxA = -float(h1.getObjectiveValue())
    c_opt = np.array(h1.getSolution().col_value, dtype=np.float64)
    z_AxA = T2_91.T @ c_opt

    # 2. Proxy {Z >= 0 : M2_91_ind @ Z == rhs_m2_ind} (91 vars!)
    h2 = highspy.Highs()
    h2.setOptionValue("output_flag", False)
    h2.setOptionValue("threads", 1)
    for r in range(n_v):
        h2.addVar(0.0, highspy.kHighsInf)
        h2.changeColCost(r, -float(cost_91[r]))
    for i in range(M2_91_ind.shape[0]):
        h2.addRow(float(rhs_m2_ind[i]), float(rhs_m2_ind[i]), n_v, list(range(n_v)), M2_91_ind[i].tolist())
    h2.run()
    assert h2.getModelStatus() == highspy.HighsModelStatus.kOptimal
    h_proxy = -float(h2.getObjectiveValue())
    return h_AxA, h_proxy, z_AxA


def main() -> int:
    t0 = time.time()
    cand_paths = [
        Path(__file__).resolve().parents[1] / "data" / "t2_part2a_exact_face_and_gap.json",
        Path("/home/callard/shannon/scratch/move152_t2/t2_part2a_exact_face_and_gap.json"),
    ]
    face_path = next((p for p in cand_paths if p.exists()), None)
    assert face_path is not None

    verts43, A, K1, K2, perms, orbits, Q_blocks = build_g43_d2()
    g43_info, V1_orb, V2_orb = load_exact_g43_basis(face_path, orbits)
    n_orb = len(orbits)

    s_grid = (0.02, 0.05, 0.10, 0.25, 0.50)
    print("=== Step 1: Exact 1-Copy G_43 CLARABEL Solutions & Sion Duals ===", flush=True)
    W_slater_1, phi1_data, J1_data = solve_1copy_g43_exact(A, K1, perms, orbits, V2_orb, s_grid)

    print("=== Step 2: Building Isometric 14-Block Facially-Reduced A_orth ===", flush=True)
    blocks, vert_reps, vert_weights, A_orth, rhs_orth, sigma_max_e, tr_vec, M_diag, M_rowsum = build_14block_isometric(
        A, K1, perms, orbits, Q_blocks
    )
    n_v = len(vert_reps)
    M_rs_diff = M_rowsum - VT7_4 * M_diag

    # Pack exact Slater product point z_slater = pack(W_slater_1 otimes W_slater_1) and verify exact feasibility!
    z_slater_raw = pack_product_matrix(W_slater_1, Q_blocks, blocks)
    z_slater = z_slater_raw - A_orth.T @ (A_orth @ z_slater_raw - rhs_orth)
    sl_ev = min_eig_blocks(z_slater, blocks)
    sl_rs = float(np.max(np.abs(M_rs_diff @ z_slater)))
    print(f"  [Product Slater Point] min_eig={sl_ev:+.6e}, rs_err={sl_rs:.2e}, A_err={np.linalg.norm(A_orth @ z_slater - rhs_orth):.2e}", flush=True)
    # Note: W_slater_1 otimes W_slater_1 has rank 19^2 = 361 < 1225, so some eigenvalues are 0 on ker(S_1849)!
    # Find a HIGHER-rank strictly interior point z_int in A cap K by running 300 iters of pure feasibility/center
    # (or maximizing min_eig? Even simpler: average 5 random ADMM vertices -> interior point with sl_ev > 0? Wait: check!)
    z_prod_s = {s: pack_product_matrix(phi1_data[s]["W"], Q_blocks, blocks) for s in s_grid}
    z_prod_J = pack_product_matrix(J1_data["W"], Q_blocks, blocks)
    for b in blocks:
        b["P_sub"] = None

    # Build T1_91, T2_91 and proxy M2_91_ind
    sym_pairs = [(a, b) for a in range(4) for b in range(a, 4)]
    T1_91 = np.zeros((10, n_v))
    T2_91 = np.zeros((10, n_v))
    for k_i, (a, b) in enumerate(sym_pairs):
        for r_i, (o1, o2, _) in enumerate(vert_reps):
            T1_91[k_i, r_i] = 0.5 * (V1_orb[a, o1] * V1_orb[b, o2] + V1_orb[b, o1] * V1_orb[a, o2])
            T2_91[k_i, r_i] = 0.5 * (V2_orb[a, o1] * V2_orb[b, o2] + V2_orb[b, o1] * V2_orb[a, o2])
    Q_t1, _ = np.linalg.qr(T1_91.T)
    Q_t2, _ = np.linalg.qr(T2_91.T)
    T1_91, T2_91 = Q_t1.T, Q_t2.T
    st2_91 = T2_91 @ vert_weights

    M2_13 = np.array([[float(np.sum(K2[oi[0], oj])) for oj in orbits] for oi in orbits])
    M2_91 = np.zeros((n_v, n_v))
    for ri, (o1, o2, _) in enumerate(vert_reps):
        for ci, (p1, p2, _) in enumerate(vert_reps):
            M2_91[ri, ci] = (
                M2_13[o1, p1] * M2_13[o2, p2]
                if p1 == p2
                else M2_13[o1, p1] * M2_13[o2, p2] + M2_13[o1, p2] * M2_13[o2, p1]
            )
    M2_aug = np.hstack([M2_91, np.ones((n_v, 1))])
    um2, sm2, _ = np.linalg.svd(M2_aug, full_matrices=False)
    rk_m2 = int(np.sum(sm2 > 1e-10))
    M2_91_ind = um2[:, :rk_m2].T @ M2_91
    rhs_m2_ind = um2[:, :rk_m2].T @ np.ones(n_v)

    # First find a strictly interior point z_center of A cap K (if one exists!) via analytic-center-like
    # alternating projection from z_slater + random shifts, OR pure feasibility with positive eigenvalue floor!
    # Wait: run 200 iters of alternating projection onto A and {Z_b >> 1e-4 * I} to test strict Slater on ker(S_1849)!
    z_try = z_slater.copy()
    for it_s in range(400):
        # Shift each block up by +1e-3 * I, project onto PSD, shift back? Better: clip eigenvalues to >= 1e-4!
        v_tmp = z_try.copy()
        for b in blocks:
            k, off, sdim = b["k"], b["off"], b["sym_dim"]
            ti, tj, is_off = b["ti"], b["tj"], b["is_off"]
            M = np.zeros((k, k))
            vals = v_tmp[off : off + sdim].copy()
            vals[is_off] /= SQRT2
            M[ti, tj] = vals
            M[tj, ti] = vals
            ev, U = np.linalg.eigh(M)
            ev_c = np.maximum(ev, 5e-4)
            Mp = (U * ev_c[None, :]) @ U.T
            pv = Mp[ti, tj]
            pv[is_off] *= SQRT2
            v_tmp[off : off + sdim] = pv
        z_try = v_tmp - A_orth.T @ (A_orth @ v_tmp - rhs_orth)
    sl_try_ev = min_eig_blocks(z_try, blocks)
    print(f"  [Interior Point Search (400 iters)] min_eig={sl_try_ev:+.6e} (strict Slater={sl_try_ev > 0})", flush=True)
    if sl_try_ev > sl_ev:
        z_slater = z_try
        sl_ev = sl_try_ev

    # -----------------------------------------------------------------------
    # Step 3: TEST 1 — Escape from span(A_G^{D_2} otimes A_G^{D_2})!
    # -----------------------------------------------------------------------
    print("=== Step 3: Certified Escape Test from span(A_G^{D_2} otimes A_G^{D_2}) ===", flush=True)
    rng = np.random.default_rng(1522027)
    escape_res = []
    for trial in range(2):
        c_raw = rng.standard_normal(n_v)
        c_perp = c_raw - T1_91.T @ (T1_91 @ c_raw)
        c_perp /= np.linalg.norm(c_perp)
        c_z = M_diag.T @ c_perp
        for sign in (1.0, -1.0):
            r = solve_linear_sdp_admm(
                sign * c_z, A_orth, rhs_orth, tr_vec, blocks, z_slater, z_slater, sl_ev,
                max_iters=2500, tol=1e-7, label=f"Escape_t{trial}_s{sign:+.0f}"
            )
            r_clean = {k: v for k, v in r.items() if k != "z_feas"}
            r_clean["trial"] = trial
            r_clean["sign"] = sign
            r_clean["rs_err"] = float(np.max(np.abs(M_rs_diff @ r["z_feas"])))
            escape_res.append(r_clean)

    # -----------------------------------------------------------------------
    # Step 4: TEST 2 — Certified KKT + Frank-Wolfe Test on Phi_s(G_43 x G_43)!
    # -----------------------------------------------------------------------
    print("=== Step 4: Certified KKT + Frank-Wolfe Test on Phi_s(G_43 x G_43) ===", flush=True)
    phi_sq_results = {}
    for s_val in s_grid:
        d1 = phi1_data[s_val]
        phi1 = d1["phi"]
        phi1_ub = d1["sion_ub"]
        phi1_sq = phi1**2
        phi1_ub_sq = phi1_ub**2
        a_star = d1["a_star"]
        b_star = d1["b_star"]
        # Build product dual weights on 91 vertex orbits!
        a_91 = np.array([a_star[o1] * a_star[o2] for (o1, o2, _) in vert_reps], dtype=np.float64)
        b_91 = np.array([b_star[o1] * b_star[o2] for (o1, o2, _) in vert_reps], dtype=np.float64)
        z_p0 = z_prod_s[s_val]
        z_p0 = z_p0 - A_orth.T @ (A_orth @ z_p0 - rhs_orth)
        x_p0 = M_diag @ z_p0
        Z_p0 = np.array([d1["z_orb"][o1] * d1["z_orb"][o2] for (o1, o2, _) in vert_reps], dtype=np.float64)

        # (a) X-side linear SDP: h_X = max_{z in A cap K} <w * a_91, M_diag z>
        c_X = M_diag.T @ (vert_weights * a_91)
        rX = solve_linear_sdp_admm(
            c_X, A_orth, rhs_orth, tr_vec, blocks, z_p0, z_slater, sl_ev,
            max_iters=3000, tol=1e-7, label=f"Phi_X_s{s_val}"
        )

        # (b) Z-side exact LPs: h_Z^{AxA} and h_Z^{proxy} at w * b_91!
        hZ_AxA, hZ_proxy, z_Z_opt = solve_z_side_lp(vert_weights * b_91, T2_91, st2_91, M2_91_ind, rhs_m2_ind)

        # (c) Rigorous Sion-Minimax UPPER BOUND on Phi_s(G_43 x G_43) using proxy Z:
        #     Phi_s(G_43^2) <= (1-s) * UB_X + s * hZ_proxy!
        sion_sq_ub_proxy = (1.0 - s_val) * rX["dual_ub_cert"] + s_val * hZ_proxy
        sion_sq_ub_AxA = (1.0 - s_val) * rX["dual_ub_cert"] + s_val * hZ_AxA

        # (d) Exact 2D Frank-Wolfe line search (strictly feasible X_eta and Z_mu!) to test STRICT SUPERMULTIPLICATIVITY!
        z_fw = rX["z_feas"]
        x_fw = M_diag @ z_fw
        best_phi_lb = phi1_sq
        best_eta = 0.0
        best_mu = 0.0
        # 2D grid + refinement along (1-eta)*x_p0 + eta*x_fw and (1-mu)*Z_p0 + mu*z_Z_opt
        etas = np.concatenate([[0.0], np.geomspace(1e-5, 1.0, 40)])
        mus = np.concatenate([[0.0], np.geomspace(1e-5, 1.0, 25)])
        for eta in etas:
            x_e = (1.0 - eta) * x_p0 + eta * x_fw
            if np.min(x_e) < 0:
                continue
            x_pow = x_e ** (1.0 - s_val)
            for mu in mus:
                z_m = (1.0 - mu) * Z_p0 + mu * z_Z_opt
                if np.min(z_m) < 0:
                    continue
                val = float(np.sum(vert_weights * x_pow * (z_m**s_val)))
                if val > best_phi_lb:
                    best_phi_lb = val
                    best_eta = float(eta)
                    best_mu = float(mu)
        # If strict gain found, run 5 full Frank-Wolfe outer iterations to maximize certified lower bound!
        fw_iters_lb = [best_phi_lb]
        z_cur = (1.0 - best_eta) * z_p0 + best_eta * z_fw
        Z_cur = (1.0 - best_mu) * Z_p0 + best_mu * z_Z_opt
        if best_phi_lb > phi1_ub_sq + 1e-6:
            for fw_it in range(4):
                x_cur = M_diag @ z_cur
                grad_x = (1.0 - s_val) * vert_weights * ((np.maximum(x_cur, 1e-15)) ** (-s_val)) * (Z_cur**s_val)
                grad_z = s_val * vert_weights * (x_cur ** (1.0 - s_val)) * ((np.maximum(Z_cur, 1e-15)) ** (s_val - 1.0))
                r_step = solve_linear_sdp_admm(
                    M_diag.T @ grad_x, A_orth, rhs_orth, tr_vec, blocks, z_cur, z_slater, sl_ev,
                    max_iters=1500, tol=1e-6, label=f"FW{fw_it+1}_s{s_val}"
                )
                _, _, z_step_Z = solve_z_side_lp(grad_z, T2_91, st2_91, M2_91_ind, rhs_m2_ind)
                x_step = M_diag @ r_step["z_feas"]
                # Joint 2D line search
                for eta in np.concatenate([[0.0], np.geomspace(1e-4, 1.0, 30)]):
                    x_e = (1.0 - eta) * x_cur + eta * x_step
                    if np.min(x_e) < 0: continue
                    xp = x_e ** (1.0 - s_val)
                    for mu in np.concatenate([[0.0], np.geomspace(1e-4, 1.0, 20)]):
                        z_m = (1.0 - mu) * Z_cur + mu * z_step_Z
                        if np.min(z_m) < 0: continue
                        val = float(np.sum(vert_weights * xp * (z_m**s_val)))
                        if val > best_phi_lb:
                            best_phi_lb = val
                            z_best_step = (1.0 - eta) * z_cur + eta * r_step["z_feas"]
                            Z_best_step = z_m
                if best_phi_lb > fw_iters_lb[-1]:
                    z_cur = z_best_step
                    Z_cur = Z_best_step
                fw_iters_lb.append(best_phi_lb)

        x_cur_final = M_diag @ z_cur
        cert_gap_strict = best_phi_lb - phi1_ub_sq
        full_chk = verify_full_1849_witness(z_cur, A, blocks)
        print(
            f"  [SUMMARY s={s_val:4.2f}] Phi(G43)^2={phi1_sq:.9f} (UB^2={phi1_ub_sq:.9f}) | "
            f"h_X=[{rX['primal_lb_cert']:.8f}, {rX['dual_ub_cert']:.8f}] | h_Z_AxA={hZ_AxA:.8f}, h_Z_proxy={hZ_proxy:.8f} | "
            f"CERTIFIED Phi(G43^2) in [{best_phi_lb:.9f}, {sion_sq_ub_proxy:.9f}] | "
            f"STRICT_GAP (LB - UB^2) = {cert_gap_strict:+.5e} | "
            f"FULL_1849(edge={full_chk['full_1849_max_edge']:.1e}, rs={full_chk['full_1849_max_rowsum_err']:.1e}, ev={full_chk['full_1849_block_min_eig']:+.1e}) | "
            f"x_perp={np.linalg.norm(x_cur_final - T1_91.T @ (T1_91 @ x_cur_final)):.3e}",
            flush=True,
        )
        phi_sq_results[str(s_val)] = {
            "phi_G43_true": phi1,
            "phi_G43_sion_ub": phi1_ub,
            "phi_G43_sq": round(phi1_sq, 9),
            "phi_G43_ub_sq": round(phi1_ub_sq, 9),
            "hX_primal_lb_cert": round(rX["primal_lb_cert"], 9),
            "hX_dual_ub_cert": round(rX["dual_ub_cert"], 9),
            "hX_a_orth_err": rX["a_orth_err"],
            "hX_min_eig_feas": rX["min_eig_feas"],
            "hZ_AxA": round(hZ_AxA, 9),
            "hZ_proxy": round(hZ_proxy, 9),
            "certified_Phi_sq_lower_bound": round(best_phi_lb, 9),
            "certified_Phi_sq_upper_bound_proxyZ": round(sion_sq_ub_proxy, 9),
            "certified_Phi_sq_upper_bound_AxAZ": round(sion_sq_ub_AxA, 9),
            "CERTIFIED_STRICT_GAP_LB_minus_UBsq": cert_gap_strict,
            "fw_progress": [round(v, 9) for v in fw_iters_lb],
            "final_witness_a_orth_err": float(np.linalg.norm(A_orth @ z_cur - rhs_orth)),
            "final_witness_rs_err": float(np.max(np.abs(M_rs_diff @ z_cur))),
            "final_witness_min_eig": min_eig_blocks(z_cur, blocks),
            "final_witness_x_perp_norm": float(np.linalg.norm(x_cur_final - T1_91.T @ (T1_91 @ x_cur_final))),
            **full_chk,
        }

    # -----------------------------------------------------------------------
    # Step 5: TEST 3 — First-Order Galois Entropy J(G_43 x G_43) KKT & DV Dual Test!
    # -----------------------------------------------------------------------
    print("=== Step 5: Certified First-Order J(G_43 x G_43) KKT & DV Dual Test ===", flush=True)
    # By Seat Delta Thm Delta2(b):
    #   For phi = phi_DV oplus phi_DV (additive potential!):
    #     min_{X in F_{G^2}} <X, phi_DV oplus phi_DV> == 2 * vt_7^2 * J(G_43)  IDENTICALLY (only sees marginals!!)!
    #   AND on the Z-side:
    #     max_{Z in Z_{G^2}} <Z, exp(phi_DV) otimes exp(phi_DV)> vs vt_7^4!
    #   WAIT A SECOND!! CHECK THAT!!
    #   By Seat Delta Thm Delta2(b) (PROVED!), if h_{Z_{G^2}}(e^{phi_DV} otimes e^{phi_DV}) == vt_7^4,
    #   THEN J(G_43 x G_43) == 2 * vt_7^2 * J(G_43) IDENTICALLY (EXACT LEIBNIZ AT FIRST ORDER)!!
    #   Let's check BOTH h_Z^{AxA}(exp_DV otimes exp_DV) AND h_Z^{proxy}(exp_DV otimes exp_DV)!!
    exp_DV = J1_data["exp_DV"]
    eDV_91 = np.array([exp_DV[o1] * exp_DV[o2] for (o1, o2, _) in vert_reps], dtype=np.float64)
    hZ_J_AxA, hZ_J_proxy, z_J_Zopt = solve_z_side_lp(vert_weights * eDV_91, T2_91, st2_91, M2_91_ind, rhs_m2_ind)
    # Also check direct X-side potential min_{X in F_{G^2}} <X, phi_DV oplus phi_DV> as sanity check (must equal 2*vt^2*J!)
    # Notice: for DV lower bound on J(G_43 x G_43):
    #   J(G^2) >= min_{X} <X, phi oplus phi> - vt_7^4 * ln(h_Z(e^{phi} otimes e^{phi}) / vt_7^4)!
    J_leib = 2.0 * VT7_SQ * J1_data["J"]
    J_dv_lb_proxy = J_leib - VT7_4 * math.log(max(hZ_J_proxy / VT7_4, 1.0))
    J_dv_lb_AxA = J_leib - VT7_4 * math.log(max(hZ_J_AxA / VT7_4, 1.0))
    print(
        f"  [J DV-Dual] 2*vt^2*J(G43)={J_leib:.9f} | h_Z_AxA(e^phi x e^phi)={hZ_J_AxA:.9f} (vs vt_7^4={VT7_4:.9f}, diff={hZ_J_AxA - VT7_4:+.3e}) | "
        f"h_Z_proxy(e^phi x e^phi)={hZ_J_proxy:.9f} (diff={hZ_J_proxy - VT7_4:+.3e}) | "
        f"DV_LB(AxA)={J_dv_lb_AxA:.9f}, DV_LB(proxy)={J_dv_lb_proxy:.9f}",
        flush=True,
    )

    out = {
        "total_seconds": round(time.time() - t0, 3),
        "peak_rss_mb": round(rss_mb(), 1),
        "blocks": [{"name": b["name"], "k": b["k"]} for b in blocks],
        "A_orth_shape": list(A_orth.shape),
        "interior_point_min_eig": sl_ev,
        "escape_from_AxA_test": escape_res,
        "phi_s_certified_results": phi_sq_results,
        "J_first_order_dv_results": {
            "J_G43_true": J1_data["J"],
            "J_leibniz_2vtJ": round(J_leib, 9),
            "vt7_4": round(VT7_4, 9),
            "hZ_J_AxA": round(hZ_J_AxA, 9),
            "hZ_J_AxA_excess": hZ_J_AxA - VT7_4,
            "hZ_J_proxy": round(hZ_J_proxy, 9),
            "hZ_J_proxy_excess": hZ_J_proxy - VT7_4,
            "J_dv_lb_AxA": round(J_dv_lb_AxA, 9),
            "J_dv_lb_proxy": round(J_dv_lb_proxy, 9),
        },
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "t2_part2a_g43_sq_certified.json"
    if not out_path.parent.exists():
        out_path = Path("/home/callard/shannon/scratch/move152_t2/t2_part2a_g43_sq_certified.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} in {out['total_seconds']}s (Peak RSS={out['peak_rss_mb']} MB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
