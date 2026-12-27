#!/usr/bin/env python3
"""Generate an exact rational Farkas dual certificate proving alpha*(C7^2) = 10.

Campaign: research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational

Uses npa2_sdp.py ONLY to obtain a float64 SCS warm-start on the 6 S_m/D4-trivial
blocks, then lifts to exact-integer unnormalized bases:
  - M2_50 (50 x 50 real symmetric)
  - L_99  (99 x 99 complex Hermitian)
  - E_ind (24 x 392 exact integer sum-consistency rows)

Applies a 2-pass closed-form exact rational correction to make all 388 free
non-p stationarity entries identically Fraction(0, 1), computes exact rational
lower-triangular Cholesky witnesses L_M2, L_L, verifies strict rational
Gershgorin diagonal dominance of Z - L L^H, and saves the compact JSON
certificate to results/alpha_star_c7sq_m11_rational_cert.json.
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

OUT_PATH = CAMP / "results" / "alpha_star_c7sq_m11_rational_cert.json"


def build_labeled_sum_rows(m: int, par: dict):
    """Build exact-integer sum-consistency rows with self-contained specs."""
    npar = par["npar"]
    candidates = []  # list of (spec_dict, int64_row)

    def sum_t(i_msg, a_msg, a_v, b_msg, b_v):
        s = np.zeros(npar, dtype=complex)
        for w in range(N.N):
            s += N.tval_dense((i_msg, a_msg, b_msg), (w, a_v, b_v), par)
        return s

    # Same-message pairs: sum_w T(0,0,0; w,u,v) - sum_w T(1,0,0; w,u,v) = 0
    for d, (u, v) in enumerate(N.PAIR_REPS):
        diff = sum_t(0, 0, u, 0, v) - sum_t(1, 0, u, 0, v)
        if np.max(np.abs(diff.real)) > 0:
            row = np.round(diff.real).astype(np.int64)
            assert np.max(np.abs(diff.real - row)) == 0.0
            candidates.append(({"kind": "t3_sum", "pair_orbit": int(d), "u": int(u), "v": int(v),
                                "msg_a": 0, "msg_b": 0, "msg_i": 0, "msg_j": 1, "part": "re"}, row))
        if np.max(np.abs(diff.imag)) > 0:
            row = np.round(diff.imag).astype(np.int64)
            assert np.max(np.abs(diff.imag - row)) == 0.0
            candidates.append(({"kind": "t3_sum", "pair_orbit": int(d), "u": int(u), "v": int(v),
                                "msg_a": 0, "msg_b": 0, "msg_i": 0, "msg_j": 1, "part": "im"}, row))

    # Distinct-message pairs: sum_w T(i_msg,0,1; w,u,v) - sum_w T(0,0,1; w,u,v) = 0
    for d, (u, v) in enumerate(N.PAIR_REPS):
        S0 = sum_t(0, 0, u, 1, v)
        for i_msg in range(1, min(3, m)):
            diff = sum_t(i_msg, 0, u, 1, v) - S0
            if np.max(np.abs(diff.real)) > 0:
                row = np.round(diff.real).astype(np.int64)
                assert np.max(np.abs(diff.real - row)) == 0.0
                candidates.append(({"kind": "t3_sum", "pair_orbit": int(d), "u": int(u), "v": int(v),
                                    "msg_a": 0, "msg_b": 1, "msg_i": int(i_msg), "msg_j": 0, "part": "re"}, row))
            if np.max(np.abs(diff.imag)) > 0:
                row = np.round(diff.imag).astype(np.int64)
                assert np.max(np.abs(diff.imag - row)) == 0.0
                candidates.append(({"kind": "t3_sum", "pair_orbit": int(d), "u": int(u), "v": int(v),
                                    "msg_a": 0, "msg_b": 1, "msg_i": int(i_msg), "msg_j": 0, "part": "im"}, row))

    # Level-2 sum consistency: sum_d n_d (a_d - b_d) = 0
    lvl2 = np.zeros(npar, dtype=np.int64)
    for d in range(N.N_ORBITS):
        lvl2[par["idx_a"][d]] += int(round(N.ORBIT_COUNTS[d]))
        lvl2[par["idx_b"][d]] -= int(round(N.ORBIT_COUNTS[d]))
    candidates.append(({"kind": "lvl2_Sa_minus_Sb"}, lvl2))

    # Greedily select linearly independent rows (exact rank = 24)
    sel_specs = []
    sel_rows = []
    cur = np.zeros((0, npar), dtype=float)
    for spec, row in candidates:
        cand_mat = np.vstack([cur, row.astype(float)])
        if np.linalg.matrix_rank(cand_mat) > cur.shape[0]:
            sel_specs.append(spec)
            sel_rows.append(row)
            cur = cand_mat
    E_ind = np.array(sel_rows, dtype=np.int64)

    # Cross-check rank matches npa2_sdp.build_sum_constraints
    _, ref_rank = N.build_sum_constraints(m, par)
    assert E_ind.shape[0] == ref_rank, f"rank mismatch: {E_ind.shape[0]} vs {ref_rank}"
    return sel_specs, E_ind


def build_exact_int_tensors(m: int, par: dict):
    """Build exact int64 unnormalized M2_50 and L_99 coefficient tensors."""
    K = m - 1
    npar = par["npar"]
    idx_p = par["idx_p"]

    C_M2 = np.zeros((50, 50, npar), dtype=np.int64)
    for u in range(49):
        C_M2[0, 1 + u, idx_p] = m
        C_M2[1 + u, 0, idx_p] = m
    for u in range(49):
        for v in range(49):
            d = N.OIDX[N.vertex_orbit(N.VERTICES[v][0] - N.VERTICES[u][0], N.VERTICES[v][1] - N.VERTICES[u][1])]
            C_M2[1 + u, 1 + v, par["idx_a"][d]] += m
            if d not in N.CLOSED_ORBITS:
                C_M2[1 + u, 1 + v, par["idx_b"][d]] += m * (m - 1)

    C_L_re = np.zeros((99, 99, npar), dtype=np.int64)
    C_L_im = np.zeros((99, 99, npar), dtype=np.int64)
    C_L_re[0, 0, idx_p] = 1
    for u in range(49):
        d = N.OIDX[N.vertex_orbit(N.VERTICES[u][0], N.VERTICES[u][1])]
        C_L_re[0, 1 + u, par["idx_a"][d]] = 1
        C_L_re[1 + u, 0, par["idx_a"][d]] = 1
        if d not in N.CLOSED_ORBITS:
            C_L_re[0, 50 + u, par["idx_b"][d]] = K
            C_L_re[50 + u, 0, par["idx_b"][d]] = K

    def add_t3(r, c, msgs, verts, weight):
        fam, o = N.t_orbit_of(msgs, verts)
        if o is None:
            return
        code = par["tcode"][fam][o]
        if code is None:
            return
        ir, sr, ii, si = code
        C_L_re[r, c, ir] += weight * sr
        if ii >= 0 and si != 0:
            C_L_im[r, c, ii] += weight * si

    for u in range(49):
        for v in range(49):
            add_t3(1 + u, 1 + v, (0, 0, 0), (u, 0, v), 1)
            add_t3(1 + u, 50 + v, (0, 0, 1), (u, 0, v), K)
            add_t3(50 + u, 1 + v, (1, 0, 0), (u, 0, v), K)
            add_t3(50 + u, 50 + v, (1, 0, 1), (u, 0, v), K)
            add_t3(50 + u, 50 + v, (1, 0, 2), (u, 0, v), K * (K - 1))

    assert np.array_equal(C_M2, np.transpose(C_M2, (1, 0, 2)))
    assert np.array_equal(C_L_re, np.transpose(C_L_re, (1, 0, 2)))
    assert np.array_equal(C_L_im, -np.transpose(C_L_im, (1, 0, 2)))
    return C_M2, C_L_re, C_L_im


def compute_g_exact(E_ind, nu_q, C_M2, Z_M2_q, C_L_re, Z_L_re_q, C_L_im, Z_L_im_q, npar):
    """Exact rational stationarity vector g[k] using sparse nonzero lists."""
    g = [Fraction(0, 1)] * npar
    # E_ind^T nu
    for r in range(E_ind.shape[0]):
        nr = nu_q[r]
        if nr == 0:
            continue
        row = E_ind[r]
        for k in np.flatnonzero(row):
            g[int(k)] += int(row[k]) * nr
    # M2_50
    for a in range(50):
        for b in range(50):
            zab = Z_M2_q[a][b]
            if zab == 0:
                continue
            vec = C_M2[a, b]
            for k in np.flatnonzero(vec):
                g[int(k)] += int(vec[k]) * zab
    # L_99 re
    for a in range(99):
        for b in range(99):
            zab = Z_L_re_q[a][b]
            if zab == 0:
                continue
            vec = C_L_re[a, b]
            for k in np.flatnonzero(vec):
                g[int(k)] += int(vec[k]) * zab
    # L_99 im
    for a in range(99):
        for b in range(99):
            zab = Z_L_im_q[a][b]
            if zab == 0:
                continue
            vec = C_L_im[a, b]
            for k in np.flatnonzero(vec):
                g[int(k)] += int(vec[k]) * zab
    return g


def gershgorin_real_check(Z_q, L_q):
    """Exact rational Gershgorin check for Z - L L^T > 0."""
    n = len(Z_q)
    min_margin = None
    min_ratio = None
    min_diag = None
    for i in range(n):
        row_delta = []
        for j in range(n):
            acc = Fraction(0, 1)
            lim = i if i < j else j
            for t in range(lim + 1):
                acc += L_q[i][t] * L_q[j][t]
            row_delta.append(Z_q[i][j] - acc)
        diag = row_delta[i]
        off = sum((abs(row_delta[j]) for j in range(n) if j != i), Fraction(0, 1))
        margin = diag - off
        if margin <= 0:
            raise AssertionError(f"Real Gershgorin FAIL at row {i}: diag={float(diag):.3e}, off={float(off):.3e}")
        ratio = diag / off if off > 0 else Fraction(10**18, 1)
        if min_margin is None or margin < min_margin:
            min_margin = margin
        if min_ratio is None or ratio < min_ratio:
            min_ratio = ratio
        if min_diag is None or diag < min_diag:
            min_diag = diag
    return min_diag, min_margin, min_ratio


def gershgorin_herm_check(Zr_q, Zi_q, Lr_q, Li_q):
    """Exact rational Gershgorin check for (Zr + i Zi) - (Lr + i Li)(Lr + i Li)^H > 0."""
    n = len(Zr_q)
    min_margin = None
    min_ratio = None
    min_diag = None
    for i in range(n):
        diag = Fraction(0, 1)
        off = Fraction(0, 1)
        for j in range(n):
            acc_r = Fraction(0, 1)
            acc_i = Fraction(0, 1)
            lim = i if i < j else j
            for t in range(lim + 1):
                # (Lr[i,t] + i Li[i,t]) * (Lr[j,t] - i Li[j,t])
                acc_r += Lr_q[i][t] * Lr_q[j][t] + Li_q[i][t] * Li_q[j][t]
                acc_i += Li_q[i][t] * Lr_q[j][t] - Lr_q[i][t] * Li_q[j][t]
            dr = Zr_q[i][j] - acc_r
            di = Zi_q[i][j] - acc_i
            if i == j:
                assert di == 0, f"Nonzero imaginary diagonal at row {i}: {di}"
                diag = dr
            else:
                off += abs(dr) + abs(di)
        margin = diag - off
        if margin <= 0:
            raise AssertionError(f"Herm Gershgorin FAIL at row {i}: diag={float(diag):.3e}, off={float(off):.3e}")
        ratio = diag / off if off > 0 else Fraction(10**18, 1)
        if min_margin is None or margin < min_margin:
            min_margin = margin
        if min_ratio is None or ratio < min_ratio:
            min_ratio = ratio
        if min_diag is None or diag < min_diag:
            min_diag = diag
    return min_diag, min_margin, min_ratio


def frac_mat_to_compact(mat_q, base_Q: int, is_lower_tri: bool = False):
    """Store rational matrix as int array scaled by base_Q plus sparse string overrides."""
    n = len(mat_q)
    base_ints = [[0] * n for _ in range(n)]
    overrides = {}
    for i in range(n):
        jmax = (i + 1) if is_lower_tri else n
        for j in range(jmax):
            val = mat_q[i][j]
            scaled = val * base_Q
            if scaled.denominator == 1:
                base_ints[i][j] = int(scaled.numerator)
            else:
                base_ints[i][j] = 0
                overrides[f"{i},{j}"] = f"{val.numerator}/{val.denominator}"
    return {"base_den": str(base_Q), "int_mat": base_ints, "overrides": overrides}


def main():
    t_start = time.time()
    m = 11
    K = m - 1
    par = N.build_parameterization(m)
    npar = par["npar"]
    idx_p = par["idx_p"]
    closed_b_idx = {par["idx_b"][d] for d in N.CLOSED_ORBITS}
    free_other = [j for j in range(npar) if j != idx_p and j not in closed_b_idx]
    assert len(free_other) == 388

    print(f"[1/6] Building exact integer tensors & 24 sum-consistency rows (m={m})...")
    sum_specs, E_ind = build_labeled_sum_rows(m, par)
    C_M2, C_L_re, C_L_im = build_exact_int_tensors(m, par)
    print(f"      E_ind shape={E_ind.shape}, max|E_ind|={int(np.max(np.abs(E_ind)))}, n_free_other={len(free_other)}")

    print("[2/6] Solving float64 strict-interior Farkas dual warm-start via SCS...")
    blocks = N.build_localizing_blocks(m, par)
    mblocks = N.build_m_blocks(m, par)
    triv_blks = [b for b in blocks + mblocks if b["sector"] in ("triv", "M2") and b["name"] != "M2_std"]
    Ys, cons = [], []
    t_dual = cp.Variable()
    nu = cp.Variable(E_ind.shape[0])
    g_expr = E_ind.T @ nu
    const_expr = 0.0
    tr_expr = 0.0
    for b in triv_blks:
        sz = b["size"]
        C = b["coef"]
        K0 = b["const"]
        is_cplx = float(np.max(np.abs(C.imag))) > 1e-13
        if is_cplx:
            Y = cp.Variable((sz, sz), hermitian=True)
            g_expr = g_expr + C.real.reshape((sz * sz, npar), order="F").T @ cp.vec(cp.real(Y), order="F") \
                            + C.imag.reshape((sz * sz, npar), order="F").T @ cp.vec(cp.imag(Y), order="F")
            tr_expr = tr_expr + cp.real(cp.trace(Y))
        else:
            Y = cp.Variable((sz, sz), symmetric=True)
            g_expr = g_expr + C.real.reshape((sz * sz, npar), order="F").T @ cp.vec(Y, order="F")
            if np.max(np.abs(K0.real)) > 0:
                const_expr = const_expr + cp.sum(cp.multiply(K0.real, Y))
            tr_expr = tr_expr + cp.trace(Y)
        cons.append(Y - t_dual * np.eye(sz) >> 0)
        Ys.append((Y, is_cplx))
    cons.append(tr_expr == 1.0)
    cons.append(g_expr[free_other] == 0.0)
    cons.append(const_expr + g_expr[idx_p] <= -0.2)
    prob = cp.Problem(cp.Maximize(t_dual), cons)
    prob.solve(solver=cp.SCS, eps_abs=1e-9, eps_rel=1e-9, max_iters=50000)
    print(f"      SCS status={prob.status}, t_dual={t_dual.value:.6e}, F={float((const_expr + g_expr[idx_p]).value):+.10f}")

    Y_map = {}
    for b, (Y, is_cplx) in zip(triv_blks, Ys):
        Yv = Y.value
        Y_map[b["name"]] = 0.5 * (Yv + Yv.conj().T) if is_cplx else 0.5 * (Yv + Yv.T)

    D_M2 = np.diag([1.0] + [1.0 / np.sqrt(m)] * 49)
    Z_M2_f = 0.5 * (D_M2 @ Y_map["M2_triv"].real @ D_M2 + (D_M2 @ Y_map["M2_triv"].real @ D_M2).T)

    D_L = np.diag([1.0] + [1.0] * 49 + [1.0 / np.sqrt(K)] * 49)
    Z_L_ortho = np.zeros((99, 99), dtype=complex)
    for name in ("A1", "A2", "B1", "B2", "E"):
        bd = N.D4_BASES[name]
        c = bd["c"]
        d_irrep = bd["dim"]
        Yb = Y_map[name]
        for a_copy in range(d_irrep):
            Va = bd["V"][a_copy]
            cols_b = []
            if name == "A1" and a_copy == 0:
                q0 = np.zeros(99)
                q0[0] = 1.0
                cols_b.append(q0)
            for mm in range(c):
                q1 = np.zeros(99)
                q1[1:50] = Va[:, mm]
                cols_b.append(q1)
            for mm in range(c):
                q2 = np.zeros(99)
                q2[50:99] = Va[:, mm]
                cols_b.append(q2)
            Qb = np.column_stack(cols_b)
            Z_L_ortho += (1.0 / d_irrep) * (Qb @ Yb @ Qb.T)
    Z_L_f = D_L @ Z_L_ortho @ D_L
    Z_L_f = 0.5 * (Z_L_f + Z_L_f.conj().T)
    nu_f = nu.value.copy()

    print(f"      Lifted float64: min_eig(Z_M2)={np.linalg.eigvalsh(Z_M2_f)[0]:+.4e}, min_eig(Z_L)={np.linalg.eigvalsh(Z_L_f)[0]:+.4e}")

    print("[3/6] Rounding to Q=10^8 and executing 2-pass closed-form exact rational correction...")
    Q = 10**8

    def r_q(val: float) -> Fraction:
        return Fraction(int(round(val * Q)), Q)

    Z_M2_q = [[Fraction(0, 1)] * 50 for _ in range(50)]
    for i in range(50):
        for j in range(i, 50):
            v = r_q(float(Z_M2_f[i, j]))
            Z_M2_q[i][j] = v
            Z_M2_q[j][i] = v

    Z_L_re_q = [[Fraction(0, 1)] * 99 for _ in range(99)]
    Z_L_im_q = [[Fraction(0, 1)] * 99 for _ in range(99)]
    for i in range(99):
        for j in range(i, 99):
            vr = r_q(float(Z_L_f.real[i, j]))
            Z_L_re_q[i][j] = vr
            Z_L_re_q[j][i] = vr
            if i < j:
                vi = r_q(float(Z_L_f.imag[i, j]))
                Z_L_im_q[i][j] = vi
                Z_L_im_q[j][i] = -vi

    nu_q = [r_q(float(x)) for x in nu_f]

    # Classify parameters by family/real/imag
    names = par["names"]
    dist_re = [k for k in free_other if names[k].startswith("T_dist_") and names[k].endswith("_re")]
    dist_im = [k for k in free_other if names[k].startswith("T_dist_") and names[k].endswith("_im")]
    two_re = [k for k in free_other if names[k].startswith("T_two_") and names[k].endswith("_re")]
    two_im = [k for k in free_other if names[k].startswith("T_two_") and names[k].endswith("_im")]
    same_re = [k for k in free_other if names[k].startswith("T_same_") and names[k].endswith("_re")]
    same_im = [k for k in free_other if names[k].startswith("T_same_") and names[k].endswith("_im")]
    a_params = [k for k in free_other if names[k].startswith("a_")]
    b_params = [k for k in free_other if names[k].startswith("b_")]
    assert len(dist_re) + len(dist_im) + len(two_re) + len(two_im) + len(same_re) + len(same_im) + len(a_params) + len(b_params) == len(free_other)

    def adjust_sym_group(param_list, pairs_iter, tensor, mat_q, g_vec, label):
        """Adjust disjoint unordered pairs (r<=c) in mat_q to zero g_vec[k] for k in param_list."""
        used = {}
        param_entries = {}
        for k in param_list:
            entries = []
            w_tot = 0
            for r, c in pairs_iter:
                cr = int(tensor[r, c, k])
                if cr != 0:
                    w = cr if r == c else (cr + int(tensor[c, r, k]))
                    assert w != 0
                    sgn = 1 if w > 0 else -1
                    entries.append((r, c, sgn))
                    w_tot += abs(w)
                    if (r, c) in used:
                        raise AssertionError(f"{label}: overlap at {(r, c)} between {names[used[(r, c)]]} and {names[k]}")
                    used[(r, c)] = k
            assert len(entries) > 0 and w_tot > 0, f"{label}: no support for {names[k]}"
            param_entries[k] = (entries, w_tot)
        max_delta = Fraction(0, 1)
        for k in param_list:
            entries, w_tot = param_entries[k]
            delta = -g_vec[k] / w_tot
            if abs(delta) > max_delta:
                max_delta = abs(delta)
            for r, c, sgn in entries:
                mat_q[r][c] += sgn * delta
                if r != c:
                    mat_q[c][r] += sgn * delta
        return max_delta

    def adjust_skew_group(param_list, pairs_iter, tensor, mat_q, g_vec, label):
        """Adjust disjoint strictly-upper pairs (r<c) in skew mat_q to zero g_vec[k]."""
        used = {}
        param_entries = {}
        for k in param_list:
            entries = []
            w_tot = 0
            for r, c in pairs_iter:
                if r >= c:
                    continue
                ci = int(tensor[r, c, k])
                if ci != 0:
                    w = ci - int(tensor[c, r, k])
                    assert w != 0
                    sgn = 1 if w > 0 else -1
                    entries.append((r, c, sgn))
                    w_tot += abs(w)
                    if (r, c) in used:
                        raise AssertionError(f"{label}: overlap at {(r, c)} between {names[used[(r, c)]]} and {names[k]}")
                    used[(r, c)] = k
            assert len(entries) > 0 and w_tot > 0, f"{label}: no support for {names[k]}"
            param_entries[k] = (entries, w_tot)
        max_delta = Fraction(0, 1)
        for k in param_list:
            entries, w_tot = param_entries[k]
            delta = -g_vec[k] / w_tot
            if abs(delta) > max_delta:
                max_delta = abs(delta)
            for r, c, sgn in entries:
                mat_q[r][c] += sgn * delta
                mat_q[c][r] -= sgn * delta
        return max_delta

    # Compute initial g
    g_q = compute_g_exact(E_ind, nu_q, C_M2, Z_M2_q, C_L_re, Z_L_re_q, C_L_im, Z_L_im_q, npar)
    init_max_g = max(abs(g_q[k]) for k in free_other)
    print(f"      Pre-correction max|g_other| = {float(init_max_g):.3e}")

    # Pass 1: dist (50..98, 50..98)
    dist_pairs = [(r, c) for r in range(50, 99) for c in range(r, 99)]
    d1r = adjust_sym_group(dist_re, dist_pairs, C_L_re, Z_L_re_q, g_q, "dist_re")
    d1i = adjust_skew_group(dist_im, dist_pairs, C_L_im, Z_L_im_q, g_q, "dist_im")
    print(f"      Pass 1 (dist): max|delta_re|={float(d1r):.3e}, max|delta_im|={float(d1i):.3e}")

    g_q = compute_g_exact(E_ind, nu_q, C_M2, Z_M2_q, C_L_re, Z_L_re_q, C_L_im, Z_L_im_q, npar)
    max_g_dist_after_p1 = max(abs(g_q[k]) for k in dist_re + dist_im)
    assert max_g_dist_after_p1 == 0, f"dist not zeroed: {max_g_dist_after_p1}"

    # Pass 2: two (1..49, 50..98), same (1..49, 1..49), a_d (0, 1..49), b_d (0, 50..98)
    two_pairs = [(r, c) for r in range(1, 50) for c in range(50, 99)]
    same_pairs = [(r, c) for r in range(1, 50) for c in range(r, 50)]
    a_pairs = [(0, c) for c in range(1, 50)]
    b_pairs = [(0, c) for c in range(50, 99)]

    d2tr = adjust_sym_group(two_re, two_pairs, C_L_re, Z_L_re_q, g_q, "two_re")
    d2ti = adjust_skew_group(two_im, two_pairs, C_L_im, Z_L_im_q, g_q, "two_im")
    d2sr = adjust_sym_group(same_re, same_pairs, C_L_re, Z_L_re_q, g_q, "same_re")
    d2si = adjust_skew_group(same_im, same_pairs, C_L_im, Z_L_im_q, g_q, "same_im")
    d2a = adjust_sym_group(a_params, a_pairs, C_L_re, Z_L_re_q, g_q, "a_d")
    d2b = adjust_sym_group(b_params, b_pairs, C_L_re, Z_L_re_q, g_q, "b_d")
    print(f"      Pass 2: two=({float(d2tr):.2e},{float(d2ti):.2e}), same=({float(d2sr):.2e},{float(d2si):.2e}), a={float(d2a):.2e}, b={float(d2b):.2e}")

    # Recompute exact g and assert ZERO on ALL 388 free_other!
    g_q = compute_g_exact(E_ind, nu_q, C_M2, Z_M2_q, C_L_re, Z_L_re_q, C_L_im, Z_L_im_q, npar)
    bad = [(names[k], g_q[k]) for k in free_other if g_q[k] != 0]
    assert not bad, f"Nonzero stationarity entries after Pass 2: {bad[:10]}"
    F_q = Z_M2_q[0][0] + g_q[idx_p]
    assert F_q < 0, f"F_q is not negative: {F_q}"
    print(f"      EXACT RATIONAL STATIONARITY: 388/388 entries == 0/1!")
    print(f"      EXACT RATIONAL F = Z_M2[0,0] + g_p = {float(F_q):+.12f}  (const={float(Z_M2_q[0][0]):+.8f}, g_p={float(g_q[idx_p]):+.8f})")

    print("[4/6] Computing exact rational Cholesky witnesses & checking Gershgorin dominance...")
    Z_M2_post = np.array([[float(x) for x in row] for row in Z_M2_q], dtype=float)
    Z_L_post = np.array([[float(Z_L_re_q[i][j]) + 1j * float(Z_L_im_q[i][j]) for j in range(99)] for i in range(99)], dtype=complex)
    ev_m2_min = float(np.linalg.eigvalsh(Z_M2_post)[0])
    ev_l_min = float(np.linalg.eigvalsh(Z_L_post)[0])
    print(f"      Post-correction float64: min_eig(Z_M2)={ev_m2_min:+.4e}, min_eig(Z_L)={ev_l_min:+.4e}")
    assert ev_m2_min > 0 and ev_l_min > 0

    eps_m2 = 0.5 * ev_m2_min
    eps_l = 0.5 * ev_l_min
    L_M2_f = np.linalg.cholesky(Z_M2_post - eps_m2 * np.eye(50))
    L_L_f = np.linalg.cholesky(Z_L_post - eps_l * np.eye(99))

    Q_R = 10**10
    L_M2_q = [[Fraction(int(round(float(L_M2_f[i, j]) * Q_R)), Q_R) if j <= i else Fraction(0, 1) for j in range(50)] for i in range(50)]
    L_L_re_q = [[Fraction(int(round(float(L_L_f.real[i, j]) * Q_R)), Q_R) if j <= i else Fraction(0, 1) for j in range(99)] for i in range(99)]
    L_L_im_q = [[Fraction(int(round(float(L_L_f.imag[i, j]) * Q_R)), Q_R) if j <= i else Fraction(0, 1) for j in range(99)] for i in range(99)]
    # Exact imaginary diagonal of Cholesky factor is 0
    for i in range(99):
        L_L_im_q[i][i] = Fraction(0, 1)

    m2_diag, m2_marg, m2_rat = gershgorin_real_check(Z_M2_q, L_M2_q)
    l_diag, l_marg, l_rat = gershgorin_herm_check(Z_L_re_q, Z_L_im_q, L_L_re_q, L_L_im_q)
    print(f"      Gershgorin M2_50: min_diag={float(m2_diag):.3e}, min_margin={float(m2_marg):.3e}, min_ratio={float(m2_rat):.1f}x")
    print(f"      Gershgorin L_99 : min_diag={float(l_diag):.3e}, min_margin={float(l_marg):.3e}, min_ratio={float(l_rat):.1f}x")

    print("[5/6] Writing compact JSON certificate...")
    cert = {
        "meta": {
            "theorem": "alpha*(C_7 strong-square) = 10 for all finite-dimensional unrestricted entanglement-assisted zero-error protocols and tracial C*-algebras",
            "m": m,
            "K": K,
            "n_vertices": 49,
            "n_params": npar,
            "n_free_non_p": len(free_other),
            "n_sum_rows": len(sum_specs),
            "normalization": "Homogeneous congruence rescaling A_a -> A_a / p (p = tau(A_a) > 0), giving p_tilde = 1. Only M2_50 >= 0, L_99 >= 0, closed-orbit zero products, and 24 exact sum-consistency identities are used (zero scalar inequalities).",
            "exact_F_float": float(F_q),
            "exact_const_float": float(Z_M2_q[0][0]),
            "exact_gp_float": float(g_q[idx_p]),
            "exact_F_num_digits": len(str(abs(F_q.numerator))),
            "exact_F_den_digits": len(str(F_q.denominator)),
            "gershgorin_M2_min_margin": float(m2_marg),
            "gershgorin_M2_min_ratio": float(m2_rat),
            "gershgorin_L_min_margin": float(l_marg),
            "gershgorin_L_min_ratio": float(l_rat),
            "Q_dual": str(Q),
            "Q_chol": str(Q_R),
        },
        "sum_row_specs": sum_specs,
        "nu": {
            "base_den": str(Q),
            "int_vec": [int((x * Q).numerator) if (x * Q).denominator == 1 else 0 for x in nu_q],
            "overrides": {str(i): f"{x.numerator}/{x.denominator}" for i, x in enumerate(nu_q) if (x * Q).denominator != 1},
        },
        "Z_M2": frac_mat_to_compact(Z_M2_q, Q, is_lower_tri=False),
        "Z_L_re": frac_mat_to_compact(Z_L_re_q, Q, is_lower_tri=False),
        "Z_L_im": frac_mat_to_compact(Z_L_im_q, Q, is_lower_tri=False),
        "L_M2": frac_mat_to_compact(L_M2_q, Q_R, is_lower_tri=True),
        "L_L_re": frac_mat_to_compact(L_L_re_q, Q_R, is_lower_tri=True),
        "L_L_im": frac_mat_to_compact(L_L_im_q, Q_R, is_lower_tri=True),
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(cert, separators=(",", ":")), encoding="utf-8")
    sz_mb = OUT_PATH.stat().st_size / (1024 * 1024)
    print(f"[6/6] Saved {OUT_PATH} ({sz_mb:.2f} MB) in {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
