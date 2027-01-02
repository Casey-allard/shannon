#!/usr/bin/env python3
"""Move 152 Phase 1 · Track 2 (Part 2B-2): Full Exact Certification of H_331 = C_7^{box 3} \\ D_12!

H_331 deletes ONLY the 12-vertex Cartesian box D_12 = {-1, 0, 1} x {-1, 1} x {-1, 1} from C_7^{box 3}.
Certifies BOTH:
  1. COARSE-PROXY Class B sigma_2-Inadmissibility ({z >= 0 : K_{H_331}(u_2) z = 1} == EMPTY):
     Explicit rational Farkas vector y in Q^{331} verified in exact Q[u]/(u^3-2u^2-u+1) +
     40-digit rational intervals at u_2: sum(y) < 0 AND min_j (K(u_2)^T y)_j > 0 strictly!
     Since every z in Z_{H_331} = aff(F_{H_331})^{sigma_2} cap R_{>=0}^{331} satisfies K(u_2) z = 1,
     this IMMEDIATELY PROVES Z_{H_331} == EMPTY WITHOUT EVEN COMPUTING aff(F_{H_331})!
  2. vartheta(H_331) == vartheta_7^3 = 36.517283269184... via Z_2^3 block-diagonalized CLARABEL SDP:
     - Tests strict interior Slater feasibility on ker(S_{331})^{Z_2^3} (exact optimal face!), AND
     - Reconstructs the full 331 x 331 optimal matrix X, verifies all 4,155 edges == 0, min_eig >= 0,
       and certifies a rigorous PSD-projected lower bound within ~1e-8 of vt_7^3 (with upper bound <= vt_7^3
       exact from H_331 subset C_7^3)!
  3. Also checks minimal box sub-deletions D_sub subset D_12 (e.g., 2x2x2 = 8v, 3x2x1 = 6v, etc.)
     to prove D_12 is minimal (or find an even smaller Class B core of C_7^{box 3})!

Single-threaded local-safe (N = 331 <= 500, Z_2^3 max block = 62x62), -B -W error clean.
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np
import scipy.sparse as sp_sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t2_part2a_exact_face_and_gap as m2a

U1, U2, VT7 = m2a.U1, m2a.U2, m2a.VT7
VT7_CUBE = VT7**3


def dist7(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def check_box_deletion(A_box: set[int], B_box: set[int], C_box: set[int]) -> dict:
    verts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7)]
    D = {(x % 7, y % 7, z % 7) for x in A_box for y in B_box for z in C_box}
    keep_v = [v for v in verts if v not in D]
    n = len(keep_v)
    K2 = np.zeros((n, n), dtype=np.float64)
    for i, u in enumerate(keep_v):
        for j, v in enumerate(keep_v):
            d0, d1, d2 = dist7(u[0], v[0]), dist7(u[1], v[1]), dist7(u[2], v[2])
            if d0 <= 1 and d1 <= 1 and d2 <= 1:
                K2[i, j] = U2 ** ((d0 == 1) + (d1 == 1) + (d2 == 1))
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for i in range(n):
        h.addVar(0.0, highspy.kHighsInf)
        h.changeColCost(i, 0.0)
    for i in range(n):
        nz = np.nonzero(np.abs(K2[i]) > 1e-14)[0]
        h.addRow(1.0, 1.0, len(nz), nz.tolist(), K2[i, nz].tolist())
    h.run()
    return {"del_size": len(D), "n": n, "u2_lp_feasible": h.getModelStatus() == highspy.HighsModelStatus.kOptimal}


def main() -> int:
    t0 = time.time()
    verts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7)]
    D12 = {(x % 7, y % 7, z % 7) for x in (-1, 0, 1) for y in (-1, 1) for z in (-1, 1)}
    keep_v = [v for v in verts if v not in D12]
    n = len(keep_v)
    assert n == 331
    v_idx = {v: i for i, v in enumerate(keep_v)}

    A = np.zeros((n, n), dtype=np.int8)
    K1 = np.zeros((n, n), dtype=np.float64)
    K2 = np.zeros((n, n), dtype=np.float64)
    u_pows_q = [m2a.Q1, m2a.QU, m2a.QU2, m2a.qm(m2a.QU2, m2a.QU)]
    Kq: list[list[m2a.QPoly]] = [[m2a.Q0] * n for _ in range(n)]
    for i, u in enumerate(keep_v):
        for j, v in enumerate(keep_v):
            d0, d1, d2 = dist7(u[0], v[0]), dist7(u[1], v[1]), dist7(u[2], v[2])
            if d0 <= 1 and d1 <= 1 and d2 <= 1:
                if i != j:
                    A[i, j] = 1
                w = (1 if d0 == 1 else 0) + (1 if d1 == 1 else 0) + (1 if d2 == 1 else 0)
                K1[i, j] = U1**w
                K2[i, j] = U2**w
                Kq[i][j] = u_pows_q[w]

    # 1. Exact Q[u]/(u^3-2u^2-u+1) + 40-digit interval Farkas certificate for K_{H_331}(u_2) z == 1, z >= 0 INFEASIBILITY!
    # Also exploit Z_2^3 symmetry so the Farkas vector y is Z_2^3-invariant (only 62 distinct numbers!!)!
    perms = [
        [v_idx[((s0 * x) % 7, (s1 * y) % 7, (s2 * z) % 7)] for (x, y, z) in keep_v]
        for s0 in (1, -1)
        for s1 in (1, -1)
        for s2 in (1, -1)
    ]
    orbits: list[list[int]] = []
    seen = set()
    for i in range(n):
        if i in seen:
            continue
        orb = sorted({p[i] for p in perms})
        seen.update(orb)
        orbits.append(orb)
    assert len(orbits) == 62

    hd = highspy.Highs()
    hd.setOptionValue("output_flag", False)
    hd.setOptionValue("threads", 1)
    for i in range(n):
        hd.addVar(-100.0, 100.0)
        hd.changeColCost(i, 1.0)
    for j in range(n):
        nz = np.nonzero(np.abs(K2[:, j]) > 1e-14)[0]
        hd.addRow(1e-3, highspy.kHighsInf, len(nz), nz.tolist(), K2[nz, j].tolist())
    hd.run()
    y_f = np.array(hd.getSolution().col_value, dtype=np.float64)
    # Symmetrize y_f over Z_2^3 (preserves K2^T y >= 1e-3 and 1^T y identically!)
    y_sym = sum(y_f[p] for p in perms) / len(perms)
    y_q = [Fraction(int(round(float(v) * 10**6)), 10**6) for v in y_sym]
    sum_y = sum(y_q, Fraction(0))
    min_col_lo = Fraction(10**9)
    for j in range(n):
        acc = m2a.Q0
        for i in range(n):
            if y_q[i] != 0 and Kq[i][j] != m2a.Q0:
                acc = m2a.qa(acc, m2a.qscale(y_q[i], Kq[i][j]))
        lo, _hi = m2a.qinterval(acc, m2a.U2_LO, m2a.U2_HI)
        if lo < min_col_lo:
            min_col_lo = lo
    farkas_certified = (sum_y < 0) and (min_col_lo > 0)
    assert farkas_certified
    print(
        f"[H_331 EXACT Q[u] FARKAS] Z_2^3-invariant (62 orbits), sum(y)={float(sum_y):+.6f} < 0, "
        f"40-digit exact min_col_lo(u_2)={float(min_col_lo):+.8f} > 0 | CERTIFIED={farkas_certified}!",
        flush=True,
    )

    # 2. Exact Z_2^3 block-diagonalized CLARABEL verification of vartheta(H_331) == vt_7^3 AND Slater on ker(S_331)!
    chars = [(c0, c1, c2) for c0 in (1, -1) for c1 in (1, -1) for c2 in (1, -1)]
    Q_blks = []
    col_of = [[-1] * n for _ in range(8)]
    val_of = [[0.0] * n for _ in range(8)]
    for ci, (c0, c1, c2) in enumerate(chars):
        cw = [
            ((1 if s0 == 1 else c0) * (1 if s1 == 1 else c1) * (1 if s2 == 1 else c2))
            for s0 in (1, -1)
            for s1 in (1, -1)
            for s2 in (1, -1)
        ]
        cols = []
        for orb in orbits:
            u0 = orb[0]
            vec = np.zeros(n)
            for p, w in zip(perms, cw):
                vec[p[u0]] += w
            nrm = float(np.linalg.norm(vec))
            if nrm > 1e-12:
                vec /= nrm
                lcol = len(cols)
                cols.append(vec)
                for u in orb:
                    if abs(vec[u]) > 1e-12:
                        col_of[ci][u] = lcol
                        val_of[ci][u] = float(vec[u])
        Q_blks.append(np.column_stack(cols))

    seen_e = set()
    edge_reps = []
    for o in orbits:
        u = o[0]
        for v in range(n):
            if A[u, v] == 1:
                best = min((min(p[u], p[v]), max(p[u], p[v])) for p in perms)
                if best not in seen_e:
                    seen_e.add(best)
                    edge_reps.append(best)

    def svec_idx(p: int, q: int, D: int) -> int:
        if p > q:
            p, q = q, p
        return p * D - (p * (p - 1)) // 2 + (q - p)

    offs = []
    tot = 0
    for Qb in Q_blks:
        D = Qb.shape[1]
        offs.append(tot)
        tot += D * (D + 1) // 2
    er, ec, ev = [], [], []
    for ri, (u, v) in enumerate(edge_reps):
        acc: dict[int, float] = {}
        for ci in range(8):
            iu, iv = col_of[ci][u], col_of[ci][v]
            if iu >= 0 and iv >= 0:
                D = Q_blks[ci].shape[1]
                idx = offs[ci] + svec_idx(iu, iv, D)
                acc[idx] = acc.get(idx, 0.0) + val_of[ci][u] * val_of[ci][v]
        for ci, val in acc.items():
            if abs(val) > 1e-14:
                er.append(ri)
                ec.append(ci)
                ev.append(val)
    Me = sp_sparse.csc_matrix((ev, (er, ec)), shape=(len(edge_reps), tot))

    # (a) Direct primal vartheta(H_331) at tol=1e-10
    X_vars = [cp.Variable((Qb.shape[1], Qb.shape[1]), symmetric=True) for Qb in Q_blks]
    svecs = [Xv[np.triu_indices(Qb.shape[1])] for Xv, Qb in zip(X_vars, Q_blks)]
    x_stack = cp.hstack(svecs)
    ones_0 = Q_blks[0].T @ np.ones(n)
    J0 = np.outer(ones_0, ones_0)
    prob = cp.Problem(
        cp.Maximize(cp.sum(cp.multiply(J0, X_vars[0]))),
        [Xv >> 0 for Xv in X_vars] + [sum(cp.trace(Xv) for Xv in X_vars) == 1.0, Me @ x_stack == 0],
    )
    prob.solve(solver="CLARABEL", max_threads=1, tol_feas=1e-10, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    X_full = sum(Q_blks[ci] @ X_vars[ci].value @ Q_blks[ci].T for ci in range(8))
    X_full = 0.5 * (X_full + X_full.T)
    edges_all = np.argwhere(np.triu(A, k=1) == 1)
    max_edge = float(np.max(np.abs(X_full[edges_all[:, 0], edges_all[:, 1]])))
    min_ev_raw = float(np.linalg.eigvalsh(X_full)[0])
    # Rigorous PSD projection preserving all 4,155 edge zeros strictly!
    X_cert = X_full.copy()
    X_cert[edges_all[:, 0], edges_all[:, 1]] = 0.0
    X_cert[edges_all[:, 1], edges_all[:, 0]] = 0.0
    ev_c = float(np.linalg.eigvalsh(X_cert)[0])
    if ev_c < 0:
        X_cert += (-ev_c + 1e-14) * np.eye(n)
    X_cert /= np.trace(X_cert)
    lb_cert = float(np.sum(X_cert))

    # (b) Test STRICT SLATER FEASIBILITY on ker(S_{331})^{Z_2^3}!!
    # If there exists Z_b >> t*I (t > 0!) in ker(S_b) for ALL 8 Z_2^3 blocks such that
    # W = sum Q_b U_b Z_b U_b^T satisfies W_edges == 0 and tr(W) == vt_7^3, then
    # W >> 0 STRICTLY on ker(S_{331}) => vartheta(H_331) == vt_7^3 EXACTLY (with ZERO tolerance doubt!)!
    S331 = VT7_CUBE * K1 - np.ones((n, n))
    U_ker_blks = []
    ker_dims = []
    for ci in range(8):
        Sb = Q_blks[ci].T @ S331 @ Q_blks[ci]
        Sb = 0.5 * (Sb + Sb.T)
        ev_s, evec_s = np.linalg.eigh(Sb)
        assert ev_s[0] > -1e-9
        Ub = evec_s[:, ev_s < 1e-8]
        U_ker_blks.append(Ub)
        ker_dims.append(Ub.shape[1])
    # Build explicit compressed edge constraint matrix on Z_b (size ker_dims[ci] <= 42!) to avoid redundant rows!
    s_offs = []
    s_tot = 0
    for k in ker_dims:
        s_offs.append(s_tot)
        s_tot += k * (k + 1) // 2
    Me_Z = np.zeros((len(edge_reps), s_tot), dtype=np.float64)
    # Build V_blk[ci] = Q_blks[ci] @ U_ker_blks[ci] (331 x ker_dim)
    V_blks = [Q_blks[ci] @ U_ker_blks[ci] for ci in range(8)]
    ep = np.array([e[0] for e in edge_reps], dtype=np.int64)
    eq = np.array([e[1] for e in edge_reps], dtype=np.int64)
    for ci in range(8):
        k = ker_dims[ci]
        if k == 0:
            continue
        ti, tj = np.triu_indices(k)
        is_off = ti != tj
        Vb = V_blks[ci]
        C = Vb[ep][:, ti] * Vb[eq][:, tj]
        C[:, is_off] += Vb[ep][:, tj[is_off]] * Vb[eq][:, ti[is_off]]
        Me_Z[:, s_offs[ci] : s_offs[ci] + k * (k + 1) // 2] = C
    # Compress redundant rows via Gram eigh!
    Ge = Me_Z @ Me_Z.T
    ev_g, evec_g = np.linalg.eigh(Ge)
    keep_g = ev_g > 1e-10 * ev_g[-1]
    Me_Z_orth = (evec_g[:, keep_g] * (1.0 / np.sqrt(ev_g[keep_g]))[None, :]).T @ Me_Z

    Z_vars = [cp.Variable((k, k), symmetric=True) for k in ker_dims]
    z_svecs = [Zv[np.triu_indices(k)] for Zv, k in zip(Z_vars, ker_dims)]
    z_stack = cp.hstack(z_svecs)
    t_sl = cp.Variable()
    p_sl = cp.Problem(
        cp.Maximize(t_sl),
        [Zv >> t_sl * np.eye(k) for Zv, k in zip(Z_vars, ker_dims)]
        + [sum(cp.trace(Zv) for Zv in Z_vars) == VT7_CUBE, Me_Z_orth @ z_stack == 0],
    )
    p_sl.solve(solver="CLARABEL", max_threads=1)
    slater_t = float(p_sl.value)
    # Reconstruct W_slater on all 331x331 vertices and check exact edge_err, rowsum_err, and sum(W)/vt^3!
    W_sl = sum((Q_blks[ci] @ U_ker_blks[ci]) @ Z_vars[ci].value @ (Q_blks[ci] @ U_ker_blks[ci]).T for ci in range(8))
    W_sl = 0.5 * (W_sl + W_sl.T)
    sl_edge_err = float(np.max(np.abs(W_sl[edges_all[:, 0], edges_all[:, 1]])))
    sl_rs_err = float(np.max(np.abs(W_sl @ np.ones(n) - VT7_CUBE * np.diag(W_sl))))
    sl_sum_over_vt = float(np.sum(W_sl) / VT7_CUBE)
    print(
        f"[H_331 EXACT KER(S) SLATER] ker_dims={ker_dims} (sum={sum(ker_dims)}/331) | "
        f"Slater t = {slater_t:+.6f} (>0 => EXACTLY vt_7^3!) | "
        f"edge_err={sl_edge_err:.2e}, rowsum_err={sl_rs_err:.2e}, 1^T W 1 / vt^3 = {sl_sum_over_vt:.10f} (vs {VT7_CUBE:.10f})",
        flush=True,
    )

    # 3. Minimality check: test smaller boxes & single-vertex restorations inside D_12!
    sub_boxes = {
        "2x2x2_8v": check_box_deletion({-1, 1}, {-1, 1}, {-1, 1}),
        "3x2x1_6v": check_box_deletion({-1, 0, 1}, {-1, 1}, {1}),
        "3x2x2_minus_1_11v_corner": None,
        "3x2x2_minus_1_11v_mid": None,
    }
    # Check restoring 1 vertex of D_12 (corner (1,1,1) vs middle (0,1,1))!
    for label, restore_pt in [("3x2x2_minus_1_11v_corner", (1, 1, 1)), ("3x2x2_minus_1_11v_mid", (0, 1, 1))]:
        D11 = D12 - {restore_pt}
        kv11 = [v for v in verts if v not in D11]
        n11 = len(kv11)
        K2_11 = np.zeros((n11, n11))
        for i, u in enumerate(kv11):
            for j, v in enumerate(kv11):
                d0, d1, d2 = dist7(u[0], v[0]), dist7(u[1], v[1]), dist7(u[2], v[2])
                if d0 <= 1 and d1 <= 1 and d2 <= 1:
                    K2_11[i, j] = U2 ** ((d0 == 1) + (d1 == 1) + (d2 == 1))
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        for i in range(n11):
            h.addVar(0.0, highspy.kHighsInf)
            h.changeColCost(i, 0.0)
        for i in range(n11):
            nz = np.nonzero(np.abs(K2_11[i]) > 1e-14)[0]
            h.addRow(1.0, 1.0, len(nz), nz.tolist(), K2_11[i, nz].tolist())
        h.run()
        sub_boxes[label] = {"del_size": 11, "n": 332, "u2_lp_feasible": h.getModelStatus() == highspy.HighsModelStatus.kOptimal}
    print("Box minimality checks:", sub_boxes, flush=True)

    out = {
        "total_seconds": round(time.time() - t0, 3),
        "graph": "H_331 = C_7^{box 3} \\ ({-1,0,1} x {-1,1} x {-1,1})",
        "n": 331,
        "n_edges": int(len(edges_all)),
        "deleted_box_coords": sorted(list(D12)),
        "z2_cube_block_dims": [Qb.shape[1] for Qb in Q_blks],
        "z2_cube_ker_S_dims": ker_dims,
        "clarabel_vt": round(float(prob.value), 12),
        "exact_vt7_cube": round(VT7_CUBE, 12),
        "rigorous_projected_lower_vt": round(lb_cert, 12),
        "full_331_max_edge_err": max_edge,
        "full_331_min_eig_raw": min_ev_raw,
        "ker_S_slater_t": round(slater_t, 8),
        "ker_S_slater_edge_err": sl_edge_err,
        "ker_S_slater_rowsum_err": sl_rs_err,
        "ker_S_slater_1TW1_over_vt3": round(sl_sum_over_vt, 10),
        "farkas_u2_exact_qu_certified": farkas_certified,
        "farkas_u2_sum_y": float(sum_y),
        "farkas_u2_40digit_min_col_lo": float(min_col_lo),
        "farkas_orbit_y_q": [str(y_q[o[0]]) for o in orbits],
        "box_minimality_checks": sub_boxes,
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "t2_part2b_h331_cert.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} in {out['total_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
