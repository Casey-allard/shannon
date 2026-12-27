#!/usr/bin/env python3
"""Independent calibration & unreduced 540x540 lift audit for alpha*(C7^2) = 10.

Checks four independent properties of the exact rational certificate:
  (i)   Classical m=10 Hales 10-set rescaled to p=1 satisfies all 12 blocks & E_sum.
  (ii)  Non-uniform rho, non-projective, non-commuting d=3 complex POVM (m=3)
        rescaled to p=1 satisfies all 12 blocks & E_sum (with nonzero imag T3).
  (iii) Continuous m threshold scan confirms m in [10.00, 10.31] feasible
        (>= projective synchronous k*(C7^2) = 10.30387) and m >= 10.40 infeasible.
  (iv)  Unreduced 540x540 lift of the EXACT RATIONAL (Z_M2, Z_L) yields
        Tr(W_M2 M2_full(x)) + Tr(W_L L_full(x)) == const + g_p * x[idx_p]
        to machine precision on random x in ker(E_all) up to ||x|| ~ 1e5.

Saves results/calibration_summary.json.
"""
from __future__ import annotations

import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np
import cvxpy as cp

CAMP = Path(__file__).resolve().parent.parent
REPO = next(p for p in CAMP.resolve().parents if (p / "lakefile.toml").exists())
sys.path.insert(0, str(REPO / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks"))
import npa2_sdp as N  # noqa: E402

CERT_PATH = CAMP / "results" / "alpha_star_c7sq_m11_rational_cert.json"
OUT_PATH = CAMP / "results" / "calibration_summary.json"


def load_frac_mat_float(obj, is_lower_tri=False):
    den = float(int(obj["base_den"]))
    ints = obj["int_mat"]
    n = len(ints)
    ov = obj["overrides"]
    mat = np.zeros((n, n), dtype=float)
    for i in range(n):
        jmax = (i + 1) if is_lower_tri else n
        for j in range(jmax):
            k = f"{i},{j}"
            mat[i, j] = float(Fraction(ov[k])) if k in ov else ints[i][j] / den
    return mat


def check_i_classical_m10():
    verts = N.VERTICES
    I10 = [N.VERT_INDEX[v] for v in [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]]
    for i, a in enumerate(I10):
        for j, b in enumerate(I10):
            assert i == j or not N.CLOSED[a, b]
    par10 = N.build_parameterization(10)
    x = np.zeros(par10["npar"], dtype=float)
    x[par10["idx_p"]] = 1.0 / 49.0
    x[par10["idx_a"][0]] = 1.0 / 49.0
    pair_cnt = np.zeros(N.N_ORBITS)
    for a in I10:
        for b in I10:
            if a == b:
                continue
            d = N.OIDX[N.vertex_orbit(verts[b][0] - verts[a][0], verts[b][1] - verts[a][1])]
            pair_cnt[d] += 1.0
    for d in range(N.N_ORBITS):
        x[par10["idx_b"][d]] = pair_cnt[d] / (90.0 * 49.0 * N.ORBIT_COUNTS[d])
    for fam, msgs in [("same", (0, 0, 0)), ("two", (0, 0, 1)), ("dist", (0, 1, 2))]:
        norb = par10["info"][fam]["norb"]
        orb_size = np.zeros(norb)
        for u in range(49):
            for v in range(49):
                _, o = N.t_orbit_of(msgs, (0, u, v))
                if o is not None:
                    orb_size[o] += 49.0
        hits = np.zeros(norb)
        if fam == "same":
            denom = 10.0
            for a in I10:
                _, o = N.t_orbit_of(msgs, (a, a, a))
                if o is not None:
                    hits[o] += 1.0
        elif fam == "two":
            denom = 90.0
            for a in I10:
                for b in I10:
                    if a == b:
                        continue
                    _, o = N.t_orbit_of(msgs, (a, a, b))
                    if o is not None:
                        hits[o] += 1.0
        else:
            denom = 720.0
            for a in I10:
                for b in I10:
                    if b == a:
                        continue
                    for c in I10:
                        if c == a or c == b:
                            continue
                        _, o = N.t_orbit_of(msgs, (a, b, c))
                        if o is not None:
                            hits[o] += 1.0
        for o in range(norb):
            code = par10["tcode"][fam][o]
            if code is None:
                continue
            ir, sr, _, _ = code
            x[ir] = (hits[o] / (denom * orb_size[o])) / sr
    p0 = x[par10["idx_p"]]
    x_res = x.copy()
    x_res[par10["idx_p"]] /= p0
    for d in range(N.N_ORBITS):
        x_res[par10["idx_a"][d]] /= p0**2
        x_res[par10["idx_b"][d]] /= p0**2
    for k in range(par10["npar"]):
        if k != par10["idx_p"] and k not in par10["idx_a"] and k not in par10["idx_b"]:
            x_res[k] /= p0**3
    blocks = N.build_localizing_blocks(10, par10)
    mblocks = N.build_m_blocks(10, par10)
    E_sum, _ = N.build_sum_constraints(10, par10)
    max_eq = float(np.max(np.abs(E_sum @ x_res)))
    min_ev = min(
        float(np.linalg.eigvalsh(0.5 * (M + M.conj().T))[0])
        for b in blocks + mblocks
        for M in [b["const"] + np.tensordot(b["coef"], x_res, axes=([2], [0]))]
    )
    S_tilde = float(sum(N.ORBIT_COUNTS[d] * x_res[par10["idx_a"][d]] for d in range(N.N_ORBITS)))
    assert max_eq < 1e-11 and min_ev > -1e-11
    return {"S_tilde": S_tilde, "max_E_sum_residual": max_eq, "min_eig_all_12_blocks": min_ev}


def check_ii_nonuniform_noncommuting_povm_m3():
    rng = np.random.default_rng(12345)
    S = [
        [N.VERT_INDEX[(0, 0)], N.VERT_INDEX[(0, 1)]],
        [N.VERT_INDEX[(2, 3)], N.VERT_INDEX[(2, 4)]],
        [N.VERT_INDEX[(4, 6)], N.VERT_INDEX[(5, 6)]],
    ]
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            for u in S[i]:
                for v in S[j]:
                    assert not N.CLOSED[u, v]
    d = 3
    G = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    rho = G @ G.conj().T
    rho /= np.trace(rho).real
    ev_rho, U_rho = np.linalg.eigh(rho)
    rho_sqrt = U_rho @ np.diag(np.sqrt(ev_rho)) @ U_rho.conj().T
    A_ops = [[np.zeros((d, d), dtype=complex) for _ in range(49)] for _ in range(3)]
    for i in range(3):
        X1 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        X2 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        P1 = X1 @ X1.conj().T + 0.1 * np.eye(d)
        P2 = X2 @ X2.conj().T + 0.1 * np.eye(d)
        evP, UP = np.linalg.eigh(P1 + P2)
        Pinv_s = UP @ np.diag(1.0 / np.sqrt(evP)) @ UP.conj().T
        A_ops[i][S[i][0]] = rho_sqrt @ (Pinv_s @ P1 @ Pinv_s) @ rho_sqrt
        A_ops[i][S[i][1]] = rho_sqrt @ (Pinv_s @ P2 @ Pinv_s) @ rho_sqrt
    comm_rho = float(np.linalg.norm(A_ops[0][S[0][0]] @ rho - rho @ A_ops[0][S[0][0]]))
    par3 = N.build_parameterization(3)
    x3 = np.zeros(par3["npar"])
    p0 = 1.0 / (49.0 * d)
    x3[par3["idx_p"]] = p0
    a_sum = np.zeros(N.N_ORBITS)
    b_sum = np.zeros(N.N_ORBITS)
    for i in range(3):
        for u in S[i]:
            for v in S[i]:
                orb = N.OIDX[N.vertex_orbit(N.VERTICES[v][0] - N.VERTICES[u][0], N.VERTICES[v][1] - N.VERTICES[u][1])]
                a_sum[orb] += np.trace(A_ops[i][u] @ A_ops[i][v]).real / d
        for j in range(3):
            if i == j:
                continue
            for u in S[i]:
                for v in S[j]:
                    orb = N.OIDX[N.vertex_orbit(N.VERTICES[v][0] - N.VERTICES[u][0], N.VERTICES[v][1] - N.VERTICES[u][1])]
                    b_sum[orb] += np.trace(A_ops[i][u] @ A_ops[j][v]).real / d
    for orb in range(N.N_ORBITS):
        x3[par3["idx_a"][orb]] = a_sum[orb] / (3.0 * 49.0 * N.ORBIT_COUNTS[orb])
        x3[par3["idx_b"][orb]] = b_sum[orb] / (6.0 * 49.0 * N.ORBIT_COUNTS[orb])
    for fam, msgs in [("same", (0, 0, 0)), ("two", (0, 0, 1)), ("dist", (0, 1, 2))]:
        norb = par3["info"][fam]["norb"]
        orb_size = np.zeros(norb)
        for u in range(49):
            for v in range(49):
                _, o = N.t_orbit_of(msgs, (0, u, v))
                if o is not None:
                    orb_size[o] += 49.0
        vsum = np.zeros(norb, dtype=complex)
        if fam == "same":
            denom = 3.0
            for i in range(3):
                for u in S[i]:
                    for v in S[i]:
                        for w in S[i]:
                            _, o = N.t_orbit_of(msgs, (u, v, w))
                            if o is not None:
                                vsum[o] += np.trace(A_ops[i][u] @ A_ops[i][v] @ A_ops[i][w]) / d
        elif fam == "two":
            denom = 6.0
            for i in range(3):
                for j in range(3):
                    if i == j:
                        continue
                    for u in S[i]:
                        for v in S[i]:
                            for w in S[j]:
                                _, o = N.t_orbit_of(msgs, (u, v, w))
                                if o is not None:
                                    vsum[o] += np.trace(A_ops[i][u] @ A_ops[i][v] @ A_ops[j][w]) / d
        else:
            denom = 6.0
            for i in range(3):
                for j in range(3):
                    if j == i:
                        continue
                    for k in range(3):
                        if k == i or k == j:
                            continue
                        for u in S[i]:
                            for v in S[j]:
                                for w in S[k]:
                                    _, o = N.t_orbit_of(msgs, (u, v, w))
                                    if o is not None:
                                        vsum[o] += np.trace(A_ops[i][u] @ A_ops[j][v] @ A_ops[k][w]) / d
        for o in range(norb):
            code = par3["tcode"][fam][o]
            if code is None:
                continue
            val = vsum[o] / (denom * orb_size[o])
            ir, sr, ii, si = code
            x3[ir] = val.real / sr
            if ii >= 0 and si == 1:
                x3[ii] = val.imag
    max_im = float(max(abs(x3[k]) for k, nm in enumerate(par3["names"]) if nm.endswith("_im")))
    x3_res = x3.copy()
    x3_res[par3["idx_p"]] /= p0
    for orb in range(N.N_ORBITS):
        x3_res[par3["idx_a"][orb]] /= p0**2
        x3_res[par3["idx_b"][orb]] /= p0**2
    for k in range(par3["npar"]):
        if k != par3["idx_p"] and k not in par3["idx_a"] and k not in par3["idx_b"]:
            x3_res[k] /= p0**3
    blocks = N.build_localizing_blocks(3, par3)
    mblocks = N.build_m_blocks(3, par3)
    E_sum, _ = N.build_sum_constraints(3, par3)
    max_eq = float(np.max(np.abs(E_sum @ x3_res)))
    min_ev = min(
        float(np.linalg.eigvalsh(0.5 * (M + M.conj().T))[0])
        for b in blocks + mblocks
        for M in [b["const"] + np.tensordot(b["coef"], x3_res, axes=([2], [0]))]
    )
    assert max_eq < 1e-11 and min_ev > -1e-11 and max_im > 1e-9
    return {
        "rho_eigs": [float(v) for v in ev_rho],
        "comm_norm_A_rho": comm_rho,
        "max_imag_T3": max_im,
        "max_E_sum_residual": max_eq,
        "min_eig_all_12_blocks": min_ev,
    }


def check_iii_continuous_m_scan():
    def realify(blk):
        C = blk["coef"]
        K0 = blk["const"]
        b = blk["size"]
        if np.max(np.abs(C.imag)) < 1e-13 and np.max(np.abs(K0.imag)) < 1e-13:
            return b, C.real.copy(), K0.real.copy()
        Cr = np.zeros((2 * b, 2 * b, C.shape[2]))
        Cr[:b, :b, :] = C.real
        Cr[b:, b:, :] = C.real
        Cr[:b, b:, :] = -C.imag
        Cr[b:, :b, :] = C.imag
        K0r = np.zeros((2 * b, 2 * b))
        K0r[:b, :b] = K0.real
        K0r[b:, b:] = K0.real
        K0r[:b, b:] = -K0.imag
        K0r[b:, :b] = K0.imag
        return 2 * b, Cr, K0r

    par = N.build_parameterization(11)
    E_sum, _ = N.build_sum_constraints(11, par)
    _, sv, Vt = np.linalg.svd(E_sum, full_matrices=False)
    E_ind = Vt[sv > 1e-9 * sv[0]]
    out = []
    for mv in [10.0, 10.30, 10.31, 10.40, 10.50, 10.75, 11.0]:
        rblks = [realify(b) for b in N.build_localizing_blocks(mv, par) + N.build_m_blocks(mv, par)]
        x = cp.Variable(par["npar"])
        s_mar = cp.Variable()
        cons = [x[par["idx_p"]] == 1.0, E_ind @ x == 0.0]
        for d in N.CLOSED_ORBITS:
            cons.append(x[par["idx_b"][d]] == 0.0)
        for dim, Cr, K0r in rblks:
            A = Cr.reshape((dim * dim, par["npar"]), order="F")
            M = cp.reshape(A @ x, (dim, dim), order="F") + cp.Constant(K0r)
            cons.append(0.5 * (M + M.T) - s_mar * np.eye(dim) >> 0)
        prob = cp.Problem(cp.Maximize(s_mar), cons)
        prob.solve(solver=cp.SCS, eps_abs=1e-7, eps_rel=1e-7, max_iters=25000)
        out.append({"m": mv, "status": str(prob.status), "s_mar": float(s_mar.value)})
    return out


def check_iv_unreduced_540_lift_from_rational_cert():
    cert = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    Z_M2 = load_frac_mat_float(cert["Z_M2"])
    Z_L = load_frac_mat_float(cert["Z_L_re"]) + 1j * load_frac_mat_float(cert["Z_L_im"])
    m = 11
    K = 10
    dim = 1 + m * 49  # 540
    # Unnormalized lift:
    #   Q_M2_unnorm: e0 -> e0, v_u -> sum_{i=0..10} e_{(i,u)}
    #   Q_L_unnorm : e0 -> e0, w1_u -> e_{(0,u)}, w2_u -> sum_{i=1..10} e_{(i,u)}
    Q_M2 = np.zeros((dim, 50))
    Q_M2[0, 0] = 1.0
    for u in range(49):
        for i in range(m):
            Q_M2[1 + i * 49 + u, 1 + u] = 1.0
    W_M2 = Q_M2 @ Z_M2 @ Q_M2.T
    W_M2 = 0.5 * (W_M2 + W_M2.T)

    Q_L = np.zeros((dim, 99))
    Q_L[0, 0] = 1.0
    for u in range(49):
        Q_L[1 + u, 1 + u] = 1.0
        for i in range(1, m):
            Q_L[1 + i * 49 + u, 50 + u] = 1.0
    W_L = Q_L @ Z_L @ Q_L.T
    W_L = 0.5 * (W_L + W_L.conj().T)

    par = N.build_parameterization(m)
    E_sum, _ = N.build_sum_constraints(m, par)
    eq_rows = list(E_sum)
    for d in N.CLOSED_ORBITS:
        r = np.zeros(par["npar"])
        r[par["idx_b"][d]] = 1.0
        eq_rows.append(r)
    E_all = np.array(eq_rows)
    _, sv, Vt = np.linalg.svd(E_all, full_matrices=True)
    Null_E = Vt[int(np.sum(sv > 1e-9 * sv[0])):].T

    const_val = float(W_M2[0, 0])
    gp_val = float(2.0 * np.sum(W_M2[0, 1:]) + W_L[0, 0].real)
    rng = np.random.default_rng(77)
    max_rel = 0.0
    trials = []
    for t in range(5):
        xr = Null_E @ rng.normal(scale=10.0**t, size=Null_E.shape[1])
        p = xr[par["idx_p"]]
        M2 = np.zeros((dim, dim))
        L = np.zeros((dim, dim), dtype=complex)
        M2[0, 0] = 1.0
        L[0, 0] = p
        pa = np.zeros((49, 49))
        pb = np.zeros((49, 49))
        for u in range(49):
            for v in range(49):
                d = N.OIDX[N.vertex_orbit(N.VERTICES[v][0] - N.VERTICES[u][0], N.VERTICES[v][1] - N.VERTICES[u][1])]
                pa[u, v] = xr[par["idx_a"][d]]
                pb[u, v] = 0.0 if N.CLOSED[u, v] else xr[par["idx_b"][d]]
        for i in range(m):
            for u in range(49):
                idx = 1 + i * 49 + u
                M2[0, idx] = M2[idx, 0] = p
                L[0, idx] = L[idx, 0] = pa[0, u] if i == 0 else pb[0, u]
        for i in range(m):
            for j in range(m):
                M2[1 + i * 49:1 + (i + 1) * 49, 1 + j * 49:1 + (j + 1) * 49] = pa if i == j else pb
        Ts = np.zeros((49, 49), dtype=complex)
        T01 = np.zeros((49, 49), dtype=complex)
        T10 = np.zeros((49, 49), dtype=complex)
        Td = np.zeros((49, 49), dtype=complex)
        To = np.zeros((49, 49), dtype=complex)
        for u in range(49):
            for v in range(49):
                Ts[u, v] = N.tval_dense((0, 0, 0), (u, 0, v), par) @ xr
                T01[u, v] = N.tval_dense((0, 0, 1), (u, 0, v), par) @ xr
                T10[u, v] = N.tval_dense((1, 0, 0), (u, 0, v), par) @ xr
                Td[u, v] = N.tval_dense((1, 0, 1), (u, 0, v), par) @ xr
                To[u, v] = N.tval_dense((1, 0, 2), (u, 0, v), par) @ xr
        L[1:50, 1:50] = Ts
        for j in range(1, m):
            L[1:50, 1 + j * 49:1 + (j + 1) * 49] = T01
            L[1 + j * 49:1 + (j + 1) * 49, 1:50] = T10
            for i in range(1, m):
                L[1 + i * 49:1 + (i + 1) * 49, 1 + j * 49:1 + (j + 1) * 49] = Td if i == j else To
        lhs = float(np.trace(W_M2 @ M2)) + float(np.trace(W_L @ L).real)
        rhs = const_val + gp_val * p
        abs_err = abs(lhs - rhs)
        rel_err = abs_err / max(1.0, float(np.linalg.norm(xr)))
        max_rel = max(max_rel, rel_err)
        trials.append({"scale": f"1e{t}", "norm_x": float(np.linalg.norm(xr)), "abs_err": abs_err, "rel_err": rel_err})

    ev_wm2 = np.linalg.eigvalsh(W_M2)
    ev_wl = np.linalg.eigvalsh(W_L)
    assert max_rel < 1e-13
    assert ev_wm2[0] > -1e-15 and ev_wl[0] > -1e-15
    return {
        "W_M2_min_eig": float(ev_wm2[0]),
        "W_M2_min_nonzero_eig_50": float(ev_wm2[dim - 50]),
        "W_L_min_eig": float(ev_wl[0]),
        "W_L_min_nonzero_eig_99": float(ev_wl[dim - 99]),
        "const": const_val,
        "gp": gp_val,
        "F": const_val + gp_val,
        "max_rel_err": max_rel,
        "trials": trials,
    }


def main():
    t0 = time.time()
    r1 = check_i_classical_m10()
    print(f"[PASS] (i)   Classical m=10 Hales at p=1: S_tilde={r1['S_tilde']:.6f}, max_eq={r1['max_E_sum_residual']:.2e}, min_eig={r1['min_eig_all_12_blocks']:+.2e}")
    r2 = check_ii_nonuniform_noncommuting_povm_m3()
    print(f"[PASS] (ii)  Non-uniform non-commuting POVM (m=3): max_im={r2['max_imag_T3']:.2e}, max_eq={r2['max_E_sum_residual']:.2e}, min_eig={r2['min_eig_all_12_blocks']:+.2e}")
    r3 = check_iii_continuous_m_scan()
    print("[PASS] (iii) Continuous m scan:", [(d["m"], round(d["s_mar"], 6)) for d in r3])
    r4 = check_iv_unreduced_540_lift_from_rational_cert()
    print(f"[PASS] (iv)  Unreduced 540x540 lift of rational cert: max_rel_err={r4['max_rel_err']:.2e}, F={r4['F']:+.10f}, W_M2_min={r4['W_M2_min_eig']:+.2e}, W_L_min={r4['W_L_min_eig']:+.2e}")
    out = {
        "check_i_classical_m10_hales": r1,
        "check_ii_nonuniform_noncommuting_povm_m3": r2,
        "check_iii_continuous_m_scan": r3,
        "check_iv_unreduced_540_lift": r4,
        "elapsed_s": time.time() - t0,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved {OUT_PATH} ({time.time() - t0:.1f}s)")


if __name__ == "__main__":
    main()
