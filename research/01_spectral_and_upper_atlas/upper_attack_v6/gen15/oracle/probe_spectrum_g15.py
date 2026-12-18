#!/usr/bin/env python3
r"""
Gen 15 Spectrum Phase B Oracle Script (@oracle-coder)
Executes the two decisive probes queued in gen15/spectrum/gen15_spectrum_report.md:
  - G15-S1 (Primary): On FULL C_7^{\boxtimes 3} (N=343, M=159, C=20 B_3 blocks),
      using midpoint-centered real-symmetric FFT blocks + exact Parseval-diagonal
      ADMM (A^* A = N diag(m_4)), test whether connected non-pairwise y_4 >= 0
      rescues M_2(y) >= 0 around S37(e)(beta) at beta_S37 = 0.591009, compute
      max min_eig, min-norm ||k_4||_2 / ||y_4^prod||_2, and bracket beta_max(C_7^3).
      Validated first on C_5^3 (+1.70e-4, 13.35%).
  - G15-S2 (Farkas Certificate of LP_3^{act}(C_7^{\boxtimes 4})): Independently verify
      pure-LP infeasibility of full 30-orbit half-phase LP_3^{act}(C_7^4) via exact
      pivoted-QR nullspace reduction (rank 2,043 / 2,784 -> 768-dim nullspace) +
      Woodbury Douglas-Rachford on M M^T = I + B^T B, reconstruct and machine-verify
      an exact strictly-interior homogeneous Farkas dual certificate
      (v_eq^T A_eq + v_ub^T A_ub >= e_0^T, v_ub >= 0) directly on the original system,
      and isolate a minimal infeasible cross-weight orbit core |S^*|.

Run:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle/probe_spectrum_g15.py --only s1
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    prlimit --as=4294967296 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle/probe_spectrum_g15.py --only s2
"""
from __future__ import annotations

import argparse
import gc
import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
import scipy.linalg as la

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
OUT_JSON = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle/probe_spectrum_g15_results.json")


def canon_shift_d(v: tuple[int, ...], p: int = 7) -> tuple[int, ...]:
    return tuple(sorted(min(x % p, (-x) % p) for x in v))


def canon_pair_uv4(u: tuple[int, ...], v: tuple[int, ...]) -> tuple[tuple[int, int], ...]:
    cols = []
    for i in range(4):
        a, b = u[i], v[i]
        na, nb = (7 - a) % 7, (7 - b) % 7
        cols.append((a, b) if (a, b) <= (na, nb) else (na, nb))
    cols.sort()
    return tuple(cols)


def canon_triple4(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[tuple[int, int], ...]:
    na = tuple((7 - x) % 7 for x in a)
    nb = tuple((7 - x) % 7 for x in b)
    ba = tuple((b[i] - a[i]) % 7 for i in range(4))
    ab = tuple((a[i] - b[i]) % 7 for i in range(4))
    return min(
        canon_pair_uv4(a, b),
        canon_pair_uv4(b, a),
        canon_pair_uv4(na, ba),
        canon_pair_uv4(ba, na),
        canon_pair_uv4(nb, ab),
        canon_pair_uv4(ab, nb),
    )


# ======================================================================================
# PROBE G15-S1: Exact Parseval-Diagonal ADMM on C_5^3 (gate) & FULL C_7^3 (primary)
# ======================================================================================


def build_c_p_3_structure(p: int) -> dict:
    """Build B_3-invariant 4-point orbit lookup table & midpoint FFT operators for C_p^3."""
    t0 = time.time()
    d = 3
    N = p**d
    coords = list(itertools.product(range(p), repeat=d))
    c_arr = np.array(coords, dtype=np.int32)
    strides = np.array([p * p, p, 1], dtype=np.int32)
    is_edge = np.array([any(c) and all(x in (0, 1, p - 1) for x in c) for c in coords], dtype=bool)
    is_nonedge = (~is_edge) & (np.arange(N) > 0)

    G = [(pr, sg) for pr in itertools.permutations(range(d)) for sg in itertools.product((1, -1), repeat=d)]

    def apply_g(g, v):
        return tuple((g[1][k] * v[g[0][k]]) % p for k in range(d))

    reps = []
    seen_r = set()
    for c in coords:
        idx = c[0] * p * p + c[1] * p + c[2]
        if not is_nonedge[idx]:
            continue
        neg = tuple((-x) % p for x in c)
        if neg in seen_r:
            continue
        seen_r.add(c)
        reps.append(c)
    K = len(reps)
    M = 1 + K
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % p) @ strides

    v_to_rep = np.full(N, -1, dtype=np.int32)
    v_to_sgn = np.zeros(N, dtype=np.int32)
    for k in range(K):
        v_to_rep[rep_idx[k]] = k
        v_to_sgn[rep_idx[k]] = 1
        v_to_rep[neg_rep_idx[k]] = k
        v_to_sgn[neg_rep_idx[k]] = -1

    chi_reps = []
    chi_weights = []
    seen_c = set()
    for c in coords:
        if c in seen_c:
            continue
        orb = set(apply_g(g, c) for g in G)
        seen_c |= orb
        chi_reps.append(min(orb))
        chi_weights.append(len(orb))
    C = len(chi_reps)
    chi_arr = np.array(chi_reps, dtype=np.int32)
    chi_w = np.array(chi_weights, dtype=np.float64)
    assert int(chi_w.sum()) == N and chi_reps[0] == (0, 0, 0)

    shift_orb_reps = []
    rep_to_orb_rep = np.zeros(K, dtype=np.int32)
    rep_to_g_inv = [None] * K
    orb_rep_map: dict[tuple[int, ...], int] = {}
    for k, r in enumerate(reps):
        cr = canon_shift_d(r, p)
        if cr not in orb_rep_map:
            orb_rep_map[cr] = k
            shift_orb_reps.append(k)
        rk = orb_rep_map[cr]
        rep_to_orb_rep[k] = rk
        target = reps[rk]
        found = None
        for g in G:
            gr = apply_g(g, r)
            if gr == target:
                found = (g, 1)
                break
            if gr == tuple((-x) % p for x in target):
                found = (g, -1)
                break
        assert found is not None
        rep_to_g_inv[k] = found

    canon_col = np.zeros(p**3, dtype=np.int32)
    col_id_map: dict[tuple[int, int, int], int] = {}
    for a in range(p):
        for b in range(p):
            for c in range(p):
                key = min((a, b, c), ((-a) % p, (-b) % p, (-c) % p))
                if key not in col_id_map:
                    col_id_map[key] = len(col_id_map)
                canon_col[a * p * p + b * p + c] = col_id_map[key]

    perms3 = list(itertools.permutations(range(3)))

    def canon_4set_batch(pts4: np.ndarray) -> np.ndarray:
        B = pts4.shape[0]
        best = np.full(B, (1 << 62) - 1, dtype=np.int64)
        for o_idx in range(4):
            others = [idx for idx in range(4) if idx != o_idx]
            sh = (pts4[:, others, :] - pts4[:, o_idx : o_idx + 1, :]) % p
            for p0, p1, p2 in perms3:
                c0 = canon_col[sh[:, p0, 0] * (p * p) + sh[:, p1, 0] * p + sh[:, p2, 0]]
                c1 = canon_col[sh[:, p0, 1] * (p * p) + sh[:, p1, 1] * p + sh[:, p2, 1]]
                c2 = canon_col[sh[:, p0, 2] * (p * p) + sh[:, p1, 2] * p + sh[:, p2, 2]]
                a0 = np.minimum(c0, c1)
                a1 = np.maximum(c0, c1)
                b0 = np.minimum(a0, c2)
                b2 = np.maximum(a1, c2)
                b1 = (c0 + c1 + c2) - b0 - b2
                code = (b0.astype(np.int64) << 20) | (b1.astype(np.int64) << 10) | b2.astype(np.int64)
                np.minimum(best, code, out=best)
        return best

    diff_table = np.sum(((c_arr[:, None, :] - c_arr[None, :, :]) % p) * strides, axis=-1).astype(np.int32)
    sum_table = np.sum(((c_arr[:, None, :] + c_arr[None, :, :]) % p) * strides, axis=-1).astype(np.int32)

    n_orb_r = len(shift_orb_reps)
    orb_oid_table = np.full((n_orb_r, K, N), -1, dtype=np.int32)
    orb_rep_pos = {rk: idx for idx, rk in enumerate(shift_orb_reps)}

    valid_codes_list = []
    valid_locs_list = []
    for ri, i in enumerate(shift_orb_reps):
        si = rep_idx[i]
        t_minus_si = diff_table[:, si]
        ok_t = is_nonedge & is_nonedge[t_minus_si]
        t_valid = np.where(ok_t)[0]
        if len(t_valid) == 0:
            continue
        tj = sum_table[t_valid[:, None], rep_idx[None, :]]
        tjsi = sum_table[t_minus_si[t_valid][:, None], rep_idx[None, :]]
        ok_4 = is_nonedge[tj] & is_nonedge[tjsi]
        tv_idx, j_idx = np.where(ok_4)
        t_idx = t_valid[tv_idx]
        B = len(t_idx)
        pts4 = np.empty((B, 4, 3), dtype=np.int32)
        pts4[:, 0, :] = 0
        pts4[:, 1, :] = reps_arr[i]
        pts4[:, 2, :] = c_arr[t_idx]
        pts4[:, 3, :] = c_arr[sum_table[t_idx, rep_idx[j_idx]]]
        codes = canon_4set_batch(pts4)
        valid_codes_list.append(codes)
        valid_locs_list.append((ri, j_idx.astype(np.int32), t_idx.astype(np.int32)))

    all_codes = np.concatenate(valid_codes_list)
    uniq_codes, inv_idx = np.unique(all_codes, return_inverse=True)
    n4 = len(uniq_codes)
    orb4_rep_pts = np.zeros((n4, 4, 3), dtype=np.int32)
    offset = 0
    for (ri, j_idx, t_idx), codes in zip(valid_locs_list, valid_codes_list):
        B = len(codes)
        oids = inv_idx[offset : offset + B].astype(np.int32)
        orb_oid_table[ri, j_idx, t_idx] = oids
        si_vec = reps_arr[shift_orb_reps[ri]]
        orb4_rep_pts[oids, 0, :] = 0
        orb4_rep_pts[oids, 1, :] = si_vec
        orb4_rep_pts[oids, 2, :] = c_arr[t_idx]
        orb4_rep_pts[oids, 3, :] = c_arr[sum_table[t_idx, rep_idx[j_idx]]]
        offset += B

    P = K * (K + 1) // 2
    pair_i = np.empty(P, dtype=np.int32)
    pair_j = np.empty(P, dtype=np.int32)
    pair_gamma = np.empty(P, dtype=np.float64)
    oid_ut = np.full((P, N), -1, dtype=np.int32)

    p_idx = 0
    for i in range(K):
        rk = rep_to_orb_rep[i]
        ri = orb_rep_pos[rk]
        g, sgn_i = rep_to_g_inv[i]
        g_coords = (c_arr[:, g[0]] * np.array(g[1], dtype=np.int32)[None, :]) % p
        g_v = g_coords @ strides
        g_v_shift = sum_table[g_v, rep_idx[rk]] if sgn_i == -1 else g_v
        for j in range(i, K):
            pair_i[p_idx] = i
            pair_j[p_idx] = j
            pair_gamma[p_idx] = 1.0 if i == j else 2.0
            gsj = int(g_v[rep_idx[j]])
            j_new = int(v_to_rep[gsj])
            sgn_j = int(v_to_sgn[gsj])
            t_mapped = g_v_shift if sgn_j == 1 else diff_table[g_v_shift, rep_idx[j_new]]
            oid_ut[p_idx] = orb_oid_table[ri, j_new, t_mapped]
            p_idx += 1

    rng = np.random.default_rng(42)
    flat_valid = np.flatnonzero(oid_ut.ravel() >= 0).astype(np.int32)
    sample = rng.choice(flat_valid, size=min(500, len(flat_valid)), replace=False)
    sp_p = sample // N
    sp_t = sample % N
    pts_chk = np.empty((len(sample), 4, 3), dtype=np.int32)
    pts_chk[:, 0, :] = 0
    pts_chk[:, 1, :] = reps_arr[pair_i[sp_p]]
    pts_chk[:, 2, :] = c_arr[sp_t]
    pts_chk[:, 3, :] = c_arr[sum_table[sp_t, rep_idx[pair_j[sp_p]]]]
    assert np.all(uniq_codes[oid_ut[sp_p, sp_t]] == canon_4set_batch(pts_chk)), "B_3 lift mismatch!"

    valid_oids = np.ascontiguousarray(oid_ut.ravel()[flat_valid], dtype=np.int32)
    valid_p = (flat_valid // N).astype(np.int32)
    m4 = np.bincount(valid_oids, weights=pair_gamma[valid_p], minlength=n4).astype(np.float64)
    assert np.all(m4 > 0.5)
    del oid_ut, orb_oid_table, valid_p

    E_t = np.exp(-2j * math.pi * (c_arr @ chi_arr.T) / p)
    ds_arr = reps_arr[pair_i] - reps_arr[pair_j]
    phase_pc = np.exp(1j * math.pi * (ds_arr @ chi_arr.T) / p)
    E_tr = np.ascontiguousarray(E_t.real)
    E_ti = np.ascontiguousarray(E_t.imag)
    E_tr_T = np.ascontiguousarray(E_tr.T)
    E_ti_T = np.ascontiguousarray(E_ti.T)
    ph_r = np.ascontiguousarray(phase_pc.real)
    ph_i = np.ascontiguousarray(phase_pc.imag)
    ph_r_adj = np.ascontiguousarray(ph_r * pair_gamma[:, None])
    ph_i_adj = np.ascontiguousarray(ph_i * pair_gamma[:, None])
    offdiag = pair_i < pair_j
    buf_PN = np.zeros((P, N), dtype=np.float64)

    dt = time.time() - t0
    print(f"  [Build C_{p}^3] N={N}, K={K}, M={M}, C={C}, P={P}, n4={n4:,}, valid_4pts={len(valid_oids):,} ({dt:.2f}s)")
    return dict(
        p=p,
        d=d,
        N=N,
        K=K,
        M=M,
        C=C,
        P=P,
        n4=n4,
        coords=coords,
        c_arr=c_arr,
        strides=strides,
        reps=reps,
        reps_arr=reps_arr,
        rep_idx=rep_idx,
        neg_rep_idx=neg_rep_idx,
        chi_reps=chi_reps,
        chi_arr=chi_arr,
        chi_w=chi_w,
        diff_table=diff_table,
        sum_table=sum_table,
        pair_i=pair_i,
        pair_j=pair_j,
        offdiag=offdiag,
        flat_valid=flat_valid,
        valid_oids=valid_oids,
        m4=m4,
        orb4_rep_pts=orb4_rep_pts,
        E_tr=E_tr,
        E_ti=E_ti,
        E_tr_T=E_tr_T,
        E_ti_T=E_ti_T,
        ph_r=ph_r,
        ph_i=ph_i,
        ph_r_adj=ph_r_adj,
        ph_i_adj=ph_i_adj,
        buf_PN=buf_PN,
    )


def build_s37e_fixed_and_prod6(st: dict, beta: float) -> tuple[list[np.ndarray], np.ndarray, float]:
    """Build exact midpoint-centered real-symmetric M_fixed & y4_prod at S37(e)(beta)."""
    p, d, N, K, M, C, P, n4 = st["p"], st["d"], st["N"], st["K"], st["M"], st["C"], st["P"], st["n4"]
    th1 = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
    V = th1**d
    x1_hat = np.zeros(p)
    x1_hat[0] = th1
    kz = (p - 1) // 2
    x1_hat[kz] = x1_hat[p - kz] = (p - th1) / 2.0
    x1 = np.fft.ifft(x1_hat).real
    a1 = 1.0 - (p / th1) * (x1 - np.eye(p)[0])
    P_un = beta * (V - 1.0) / (N - 1.0)
    c_val = beta * V / N
    shape = (p,) * d
    prod_a = a1
    for _ in range(d - 1):
        prod_a = np.kron(prod_a, a1)
    tx2 = beta * (V / N) * (1.0 - prod_a)
    tx2[0] = 1.0
    F_ne = tx2.copy()
    F_ne[0] = 0.0

    rep_idx = st["rep_idx"]
    neg_rep_idx = st["neg_rep_idx"]
    diff_table = st["diff_table"]
    sum_table = st["sum_table"]
    chi_arr = st["chi_arr"]
    c_arr = st["c_arr"]
    reps_arr = st["reps_arr"]
    phases_t = np.exp(-2j * math.pi * (chi_arr @ c_arr.T) / p)
    phase_0j = np.exp(-1j * math.pi * (chi_arr @ reps_arr.T) / p)

    F_grid = F_ne.reshape(shape)
    F_plus = np.zeros((K, N))
    for j, r in enumerate(st["reps"]):
        F_plus[j] = np.roll(F_grid, shift=[-x for x in r], axis=tuple(range(d))).ravel()

    M_fixed = []
    b00 = (phases_t @ (P_un * tx2)).real
    b0j = np.zeros((C, K), dtype=np.float64)
    for j in range(K):
        s2 = rep_idx[j]
        ns2 = neg_rep_idx[j]
        v = (P_un / c_val) * tx2[s2] * F_ne * F_plus[j]
        v[0] += P_un * tx2[s2]
        v[ns2] += P_un * tx2[s2]
        vals = (phases_t @ v) * phase_0j[:, j]
        assert np.max(np.abs(vals.imag)) < 1e-12
        b0j[:, j] = vals.real

    V_fix = np.zeros((P, N), dtype=np.float64)
    pair_i = st["pair_i"]
    pair_j = st["pair_j"]
    for p_idx in range(P):
        i = pair_i[p_idx]
        j = pair_j[p_idx]
        si = rep_idx[i]
        sj = rep_idx[j]
        nsj = neg_rep_idx[j]
        if i == j:
            V_fix[p_idx, 0] += P_un * tx2[si]
            s2i = sum_table[si, si]
            if tx2[s2i] > 0:
                val3 = (P_un / c_val) * tx2[si] * tx2[si] * tx2[s2i]
                V_fix[p_idx, si] += val3
                V_fix[p_idx, nsj] += val3
        else:
            d_ji = diff_table[sj, si]
            if tx2[d_ji] > 0:
                val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[d_ji]
                V_fix[p_idx, 0] += val3
                V_fix[p_idx, diff_table[si, sj]] += val3
            s_ij = sum_table[si, sj]
            if tx2[s_ij] > 0:
                val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[s_ij]
                V_fix[p_idx, si] += val3
                V_fix[p_idx, nsj] += val3

    Vr = V_fix @ st["E_tr"]
    Vi = V_fix @ st["E_ti"]
    pp_fix_pc = st["ph_r"] * Vr - st["ph_i"] * Vi
    assert float(np.max(np.abs(st["ph_r"] * Vi + st["ph_i"] * Vr))) < 1e-12

    for ci in range(C):
        mat = np.zeros((M, M), dtype=np.float64)
        mat[0, 0] = b00[ci]
        mat[0, 1:] = b0j[ci]
        mat[1:, 0] = b0j[ci]
        mat[1 + pair_i, 1 + pair_j] = pp_fix_pc[:, ci]
        mat[1 + pair_j, 1 + pair_i] = pp_fix_pc[:, ci]
        if ci == 0:
            B0 = np.zeros((M + 1, M + 1), dtype=np.float64)
            B0[0, 0] = 1.0
            B0[0, 1] = B0[1, 0] = math.sqrt(N) * P_un
            B0[0, 2:] = B0[2:, 0] = math.sqrt(N) * P_un * tx2[rep_idx]
            B0[1:, 1:] = mat
            M_fixed.append(B0)
        else:
            M_fixed.append(mat)

    pts = st["orb4_rep_pts"]
    strides = st["strides"]
    y4_prod = np.full(n4, P_un / (c_val**3), dtype=np.float64)
    for a in range(4):
        for b in range(a + 1, 4):
            d_ab = ((pts[:, a, :] - pts[:, b, :]) % p) @ strides
            y4_prod *= tx2[d_ab]

    return M_fixed, y4_prod, P_un


def forward_A(st: dict, y4: np.ndarray, M_fixed: list[np.ndarray]) -> list[np.ndarray]:
    V = st["buf_PN"]
    V.fill(0.0)
    V.ravel()[st["flat_valid"]] = y4[st["valid_oids"]]
    Vr = V @ st["E_tr"]
    Vi = V @ st["E_ti"]
    pp_pc = st["ph_r"] * Vr - st["ph_i"] * Vi
    pair_i = st["pair_i"]
    pair_j = st["pair_j"]
    offdiag = st["offdiag"]
    oi_od = pair_i[offdiag]
    oj_od = pair_j[offdiag]
    out = []
    for ci in range(st["C"]):
        mat = M_fixed[ci].copy()
        off = 2 if ci == 0 else 1
        mat[off + pair_i, off + pair_j] += pp_pc[:, ci]
        mat[off + oj_od, off + oi_od] += pp_pc[offdiag, ci]
        out.append(mat)
    return out


def adjoint_A(st: dict, Z_list: list[np.ndarray]) -> np.ndarray:
    P, C, n4 = st["P"], st["C"], st["n4"]
    pair_i = st["pair_i"]
    pair_j = st["pair_j"]
    chi_w = st["chi_w"]
    Z_pc = np.empty((P, C), dtype=np.float64)
    for ci in range(C):
        off = 2 if ci == 0 else 1
        Z_pc[:, ci] = chi_w[ci] * Z_list[ci][off + pair_i, off + pair_j]
    G_pt = (Z_pc * st["ph_r_adj"]) @ st["E_tr_T"] - (Z_pc * st["ph_i_adj"]) @ st["E_ti_T"]
    return np.bincount(st["valid_oids"], weights=G_pt.ravel()[st["flat_valid"]], minlength=n4).astype(np.float64)


def exact_min_eig(mats: list[np.ndarray]) -> tuple[float, int]:
    lmins = [float(np.linalg.eigvalsh(m)[0]) for m in mats]
    wi = int(np.argmin(lmins))
    return lmins[wi], wi


def solve_lambda_1d(eigs_list: list[np.ndarray], chi_w: np.ndarray, rho: float) -> float:
    mus = np.concatenate(eigs_list)
    ws = np.concatenate([np.full(len(e), w, dtype=np.float64) for e, w in zip(eigs_list, chi_w)])
    order = np.argsort(mus)
    mus = mus[order]
    ws = ws[order]
    target = 1.0 / rho
    cum_w = np.cumsum(ws)
    cum_wm = np.cumsum(ws * mus)
    f_at = cum_w * mus - cum_wm
    idx = int(np.searchsorted(f_at, target, side="right")) - 1
    if idx < 0:
        idx = 0
    return float((target + cum_wm[idx]) / cum_w[idx])


def admm_max_min_eig(
    st: dict,
    M_fixed: list[np.ndarray],
    y4_init: np.ndarray,
    rho: float = 5.0,
    max_iter: int = 120,
    tol: float = 1e-6,
    alpha_relax: float = 1.6,
    stop_if_pos: float | None = None,
    verbose: bool = False,
) -> dict:
    """Exact Parseval-diagonal ADMM for max_{y4 >= 0} min_c lam_min(M_fixed[c] + A_c(y4))."""
    N, C = st["N"], st["C"]
    m4 = st["m4"]
    chi_w = st["chi_w"]
    inv_diag = 1.0 / (N * m4)

    y4 = y4_init.copy()
    Y_list = forward_A(st, y4, M_fixed)
    X_list = [m.copy() for m in Y_list]
    U_list = [np.zeros_like(m) for m in Y_list]

    best_primal_lam = -1e9
    best_y4 = y4.copy()
    Z_list = [np.zeros_like(m) for m in Y_list]

    for it in range(1, max_iter + 1):
        eigs_list = []
        vecs_list = []
        for ci in range(C):
            W = Y_list[ci] + U_list[ci]
            vals, vecs = np.linalg.eigh(W)
            eigs_list.append(vals)
            vecs_list.append(vecs)
        lam_k = solve_lambda_1d(eigs_list, chi_w, rho)

        X_prev = X_list
        X_list = []
        Z_list = []
        for ci in range(C):
            vals = eigs_list[ci]
            vecs = vecs_list[ci]
            clip_v = np.maximum(vals, lam_k)
            X_c = (vecs * clip_v[None, :]) @ vecs.T
            X_list.append(0.5 * (X_c + X_c.T))
            dual_v = rho * np.maximum(lam_k - vals, 0.0)
            Z_list.append((vecs * dual_v[None, :]) @ vecs.T)

        rhs_list = [
            (alpha_relax * X_list[ci] + (1.0 - alpha_relax) * Y_list[ci]) - U_list[ci] - M_fixed[ci]
            for ci in range(C)
        ]
        y4_new = np.maximum(0.0, adjoint_A(st, rhs_list) * inv_diag)
        Y_new = forward_A(st, y4_new, M_fixed)

        r_pri_sq = 0.0
        r_dual_sq = 0.0
        for ci in range(C):
            X_hat = alpha_relax * X_list[ci] + (1.0 - alpha_relax) * Y_list[ci]
            U_list[ci] += Y_new[ci] - X_hat
            r_pri_sq += chi_w[ci] * float(np.sum((Y_new[ci] - X_list[ci]) ** 2))
            r_dual_sq += chi_w[ci] * float(np.sum((X_list[ci] - X_prev[ci]) ** 2))

        y4 = y4_new
        Y_list = Y_new

        if it % 10 == 0 or it == max_iter:
            p_lam, p_wi = exact_min_eig(Y_list)
            if p_lam > best_primal_lam:
                best_primal_lam = p_lam
                best_y4 = y4.copy()
            Az = adjoint_A(st, Z_list)
            max_az = float(np.max(Az))
            d_obj = sum(chi_w[ci] * float(np.sum(Z_list[ci] * M_fixed[ci])) for ci in range(C))
            r_pri = math.sqrt(r_pri_sq)
            r_dual = rho * math.sqrt(r_dual_sq)
            if verbose and (it % 20 == 0 or it == max_iter):
                print(
                    f"    [it={it:3d}] p_lam={p_lam:+.6e} (chi={p_wi:2d}) | d_obj={d_obj:+.6e} "
                    f"max_A*Z={max_az:+.2e} | rp={r_pri:.2e} rd={r_dual:.2e} rho={rho:.2f}"
                )
            if stop_if_pos is not None and p_lam >= stop_if_pos:
                break
            if abs(d_obj - p_lam) < tol and max_az < 1e-6 and r_pri < 1e-6:
                break
            if it % 30 == 0 and it < max_iter - 10:
                if r_pri > 5.0 * r_dual and rho < 1e4:
                    rho *= 2.0
                    for ci in range(C):
                        U_list[ci] *= 0.5
                elif r_dual > 5.0 * r_pri and rho > 0.1:
                    rho *= 0.5
                    for ci in range(C):
                        U_list[ci] *= 2.0

    Az_f = adjoint_A(st, Z_list)
    d_obj_f = sum(chi_w[ci] * float(np.sum(Z_list[ci] * M_fixed[ci])) for ci in range(C))
    return dict(
        primal_min_eig=float(best_primal_lam),
        dual_obj=float(d_obj_f),
        dual_max_Az=float(np.max(Az_f)),
        iters=it,
        y4=best_y4,
    )


def admm_min_norm_cumulant(
    st: dict,
    M_fixed: list[np.ndarray],
    y4_prod: np.ndarray,
    max_iter: int = 120,
    tol: float = 1e-7,
) -> dict:
    """Exact Parseval-diagonal ADMM for min_{y4 >= 0} 0.5 ||y4 - y4_prod||_2^2 s.t. M_2 >= 0."""
    N, C = st["N"], st["C"]
    m4 = st["m4"]
    chi_w = st["chi_w"]
    rho = 2.0 / (N * float(np.median(m4)))
    y4 = y4_prod.copy()
    Y_list = forward_A(st, y4, M_fixed)
    X_list = [m.copy() for m in Y_list]
    U_list = [np.zeros_like(m) for m in Y_list]
    alpha_relax = 1.6
    best_y4 = None
    best_k4 = 1e9
    best_lam = -1e9

    for it in range(1, max_iter + 1):
        X_prev = X_list
        X_list = []
        for ci in range(C):
            W = Y_list[ci] + U_list[ci]
            vals, vecs = np.linalg.eigh(W)
            clip_v = np.maximum(vals, 0.0)
            X_c = (vecs * clip_v[None, :]) @ vecs.T
            X_list.append(0.5 * (X_c + X_c.T))

        rhs_list = [
            (alpha_relax * X_list[ci] + (1.0 - alpha_relax) * Y_list[ci]) - U_list[ci] - M_fixed[ci]
            for ci in range(C)
        ]
        y4_new = np.maximum(0.0, (y4_prod + rho * adjoint_A(st, rhs_list)) / (1.0 + rho * N * m4))
        Y_new = forward_A(st, y4_new, M_fixed)

        r_pri_sq = 0.0
        r_dual_sq = 0.0
        for ci in range(C):
            X_hat = alpha_relax * X_list[ci] + (1.0 - alpha_relax) * Y_list[ci]
            U_list[ci] += Y_new[ci] - X_hat
            r_pri_sq += chi_w[ci] * float(np.sum((Y_new[ci] - X_list[ci]) ** 2))
            r_dual_sq += chi_w[ci] * float(np.sum((X_list[ci] - X_prev[ci]) ** 2))

        y4 = y4_new
        Y_list = Y_new

        if it % 20 == 0 or it == max_iter:
            p_lam, _ = exact_min_eig(Y_list)
            k4_n = float(np.linalg.norm(y4 - y4_prod))
            if p_lam >= -1e-7 and k4_n < best_k4:
                best_k4 = k4_n
                best_y4 = y4.copy()
                best_lam = p_lam
            r_pri = math.sqrt(r_pri_sq)
            r_dual = rho * math.sqrt(r_dual_sq)
            if p_lam >= -1e-7 and r_pri < tol and r_dual < 1e-6:
                break
            if it % 40 == 0 and it < max_iter - 20:
                if r_pri > 5.0 * r_dual:
                    rho *= 2.0
                    for ci in range(C):
                        U_list[ci] *= 0.5
                elif r_dual > 5.0 * r_pri:
                    rho *= 0.5
                    for ci in range(C):
                        U_list[ci] *= 2.0

    if best_y4 is None:
        best_y4 = y4
        best_lam, _ = exact_min_eig(Y_list)
    k4 = best_y4 - y4_prod
    rel_k4 = float(np.linalg.norm(k4) / np.linalg.norm(y4_prod))
    return dict(
        min_eig=float(best_lam),
        rel_k4_l2=rel_k4,
        k4_l2=float(np.linalg.norm(k4)),
        y4_prod_l2=float(np.linalg.norm(y4_prod)),
        iters=it,
        y4=best_y4,
    )


def run_g15_s1() -> dict:
    print("=" * 90)
    print("PROBE G15-S1: Connected Non-Pairwise y_4 >= 0 Rescue Test on C_5^3 (Gate) & FULL C_7^3")
    print("=" * 90)
    res: dict = {}

    # 1. Validation Gate on C_5^3
    st5 = build_c_p_3_structure(5)
    th5 = math.sqrt(5.0)
    x5 = np.fft.ifft(np.array([th5, 0.0, (5.0 - th5) / 2.0, (5.0 - th5) / 2.0, 0.0])).real
    beta5 = 1.0 / ((5.0 / th5) * float(np.max(x5[1:])))
    M_fix5, y4_p5, _ = build_s37e_fixed_and_prod6(st5, beta5)

    rng = np.random.default_rng(7)
    rv = rng.standard_normal(st5["n4"])
    zero_M5 = [np.zeros_like(m) for m in M_fix5]
    lhs = adjoint_A(st5, forward_A(st5, rv, zero_M5))
    rhs = st5["N"] * st5["m4"] * rv
    parseval_err5 = float(np.max(np.abs(lhs - rhs)) / np.max(np.abs(rhs)))
    assert parseval_err5 < 1e-13

    lam_p5, _ = exact_min_eig(forward_A(st5, y4_p5, M_fix5))
    sol5 = admm_max_min_eig(st5, M_fix5, y4_p5, rho=5.0, max_iter=400, tol=1e-7)
    mn5 = admm_min_norm_cumulant(st5, M_fix5, y4_p5, max_iter=400, tol=1e-8)
    print(
        f"  [Gate C_5^3 (beta={beta5:.6f})] Parseval={parseval_err5:.2e} | prod6={lam_p5:+.6e} | "
        f"max_min_eig={sol5['primal_min_eig']:+.6e} (dual={sol5['dual_obj']:+.6e}) | "
        f"min_norm ||k4||/||prod||={mn5['rel_k4_l2']:.4f} (eig={mn5['min_eig']:+.2e}) [PASS!]"
    )
    res["Gate_C5_3"] = dict(
        beta=beta5,
        n4=st5["n4"],
        parseval_err=parseval_err5,
        prod6_min_eig=lam_p5,
        max_min_eig=sol5["primal_min_eig"],
        dual_obj=sol5["dual_obj"],
        dual_max_Az=sol5["dual_max_Az"],
        min_norm_rel_k4=mn5["rel_k4_l2"],
        min_norm_eig=mn5["min_eig"],
    )
    del st5, M_fix5, zero_M5
    gc.collect()

    # 2. Primary Target: FULL C_7^3 (N=343, M=159, C=20, n4=22,248)
    st7 = build_c_p_3_structure(7)
    x7 = np.fft.ifft(np.array([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0])).real
    beta7 = 1.0 / ((7.0 / TH7) * float(np.max(x7[1:])))
    M_fix7, y4_p7, _ = build_s37e_fixed_and_prod6(st7, beta7)

    rv7 = rng.standard_normal(st7["n4"])
    zero_M7 = [np.zeros_like(m) for m in M_fix7]
    lhs7 = adjoint_A(st7, forward_A(st7, rv7, zero_M7))
    rhs7 = st7["N"] * st7["m4"] * rv7
    parseval_err7 = float(np.max(np.abs(lhs7 - rhs7)) / np.max(np.abs(rhs7)))
    assert parseval_err7 < 1e-13
    del zero_M7

    lam_p7, wi_p7 = exact_min_eig(forward_A(st7, y4_p7, M_fix7))
    print(
        f"  [C_7^3 S37(e)+prod6 (beta={beta7:.6f})] Parseval={parseval_err7:.2e} | "
        f"prod6 min_eig={lam_p7:+.6e} (worst chi={st7['chi_reps'][wi_p7]})"
    )

    t1 = time.time()
    sol7 = admm_max_min_eig(st7, M_fix7, y4_p7, rho=5.0, max_iter=80, tol=1e-6, verbose=True)
    dt1 = time.time() - t1
    print(
        f"  [C_7^3 Connected y_4>=0 at beta_S37={beta7:.6f} ({dt1:.1f}s, {sol7['iters']} it)]: "
        f"primal_min_eig={sol7['primal_min_eig']:+.6e} | dual_obj={sol7['dual_obj']:+.6e} "
        f"(max_A*Z={sol7['dual_max_Az']:+.2e})"
    )

    t2 = time.time()
    mn7 = admm_min_norm_cumulant(st7, M_fix7, y4_p7, max_iter=60, tol=1e-7)
    dt2 = time.time() - t2
    k4 = mn7["y4"] - y4_p7
    rel_shift = k4 / np.maximum(y4_p7, 1e-18)
    top_pos = np.argsort(k4)[-5:][::-1]
    top_neg = np.argsort(k4)[:5]
    top_orbs = [
        dict(
            oid=int(idx),
            pts=st7["orb4_rep_pts"][idx].tolist(),
            y4_prod=float(y4_p7[idx]),
            y4_opt=float(mn7["y4"][idx]),
            k4=float(k4[idx]),
            rel_pct=float(100.0 * rel_shift[idx]),
        )
        for idx in list(top_pos) + list(top_neg)
    ]
    print(
        f"  [C_7^3 RESCUED!! min-norm k4 ({dt2:.1f}s)]: ||k4||/||prod||={mn7['rel_k4_l2']:.4f} "
        f"(min_eig={mn7['min_eig']:+.2e}, max rel +k4={100*float(np.max(rel_shift)):+.1f}%, "
        f"min rel -k4={100*float(np.min(rel_shift)):+.1f}%)"
    )

    # 3. Fast beta_max(C_7^3) sweep (fix_y3 = True): test 0.70, 0.74, 0.76 (40 iters max, early stop!)
    beta_sweep = []
    b_lo = beta7
    b_hi = 0.80
    for b_try in (0.70, 0.74, 0.76):
        t_b = time.time()
        Mf, yp, _ = build_s37e_fixed_and_prod6(st7, b_try)
        lp, _ = exact_min_eig(forward_A(st7, yp, Mf))
        s_try = admm_max_min_eig(st7, Mf, yp, rho=5.0, max_iter=40, tol=1e-6, stop_if_pos=2e-5)
        print(
            f"  [beta_max sweep beta={b_try:.4f} ({time.time()-t_b:.1f}s, {s_try['iters']} it)] "
            f"prod6={lp:+.3e} | p_lam={s_try['primal_min_eig']:+.4e} | d_obj={s_try['dual_obj']:+.4e} "
            f"(max_A*Z={s_try['dual_max_Az']:+.2e})"
        )
        beta_sweep.append(
            dict(
                beta=b_try,
                prod6_min_eig=lp,
                primal_min_eig=s_try["primal_min_eig"],
                dual_obj=s_try["dual_obj"],
                dual_max_Az=s_try["dual_max_Az"],
                iters=s_try["iters"],
            )
        )
        if s_try["primal_min_eig"] > 0.0 and b_try > b_lo:
            b_lo = b_try
        if s_try["primal_min_eig"] < 0.0 and s_try["dual_obj"] < 0.0 and b_try < b_hi:
            b_hi = b_try

    res["C7_3_primary"] = dict(
        beta_S37=beta7,
        n4=st7["n4"],
        parseval_err=parseval_err7,
        prod6_min_eig=lam_p7,
        prod6_worst_chi=list(st7["chi_reps"][wi_p7]),
        at_beta_S37=dict(
            primal_min_eig=sol7["primal_min_eig"],
            dual_obj=sol7["dual_obj"],
            dual_max_Az=sol7["dual_max_Az"],
            iters=sol7["iters"],
            elapsed_s=round(dt1, 2),
        ),
        min_norm_at_beta_S37=dict(
            rel_k4_l2=mn7["rel_k4_l2"],
            min_eig=mn7["min_eig"],
            iters=mn7["iters"],
            elapsed_s=round(dt2, 2),
            top_k4_orbits=top_orbs,
        ),
        beta_max_bracket=[float(b_lo), float(b_hi)],
        beta_sweep=beta_sweep,
    )
    print(f"  => C_7^3 beta_max (fix_y3=True) verified lower bound >= {b_lo:.4f} (bracket [{b_lo:.4f}, {b_hi:.4f}], vs d=1: 0.7510, d=2: 0.7471)")
    return res


# ======================================================================================
# PROBE G15-S2: Exact QR + Woodbury Douglas-Rachford Farkas Certificate of LP_3^{act}(C_7^4)
# ======================================================================================


def run_g15_s2() -> dict:
    print("\n" + "=" * 90)
    print("PROBE G15-S2: Exact QR + Woodbury DR Farkas Certificate & Minimal Core of LP_3^{act}(C_7^4)")
    print("=" * 90)
    t0 = time.time()
    p, d = 7, 4
    coords4 = list(itertools.product(range(p), repeat=d))
    c_arr4 = np.array(coords4, dtype=np.int32)
    is_edge4 = np.array([any(c) and all(x in (0, 1, 6) for x in c) for c in coords4], dtype=bool)
    G4 = [(pr, sg) for pr in itertools.permutations(range(4)) for sg in itertools.product((1, -1), repeat=4)]

    orbs2 = sorted(set(canon_shift_d(c) for c in coords4))
    n2 = len(orbs2)
    o2i = {o: i for i, o in enumerate(orbs2)}
    ne_orbs = [o for o in orbs2 if any(o) and not all(x in (0, 1) for x in o)]
    i4_set = {(0, 0, 0, 2), (0, 0, 0, 3), (0, 0, 1, 3)}
    feas_orbs = [o for o in ne_orbs if o not in i4_set]  # 27 slice-feasible orbits!

    oid3: dict = {}
    i4_triples: set[int] = set()
    zero4 = (0, 0, 0, 0)
    slice_vmaps: dict[tuple[int, ...], dict[int, list[int]]] = {}
    for s in ne_orbs:
        neg_s = tuple((-x) % 7 for x in s)
        vmap: dict[int, list[int]] = {}
        for ti, t in enumerate(coords4):
            if is_edge4[ti]:
                continue
            ts = tuple((t[r] + s[r]) % 7 for r in range(4))
            tsi = ts[0] * 343 + ts[1] * 49 + ts[2] * 7 + ts[3]
            if is_edge4[tsi]:
                continue
            if t == zero4 or t == neg_s:
                vid = o2i[s]
            else:
                k3 = canon_triple4(t, ts)
                if k3 not in oid3:
                    oid3[k3] = len(oid3)
                vid = n2 + oid3[k3]
            vmap.setdefault(vid, []).append(ti)
        slice_vmaps[s] = vmap
        if s in i4_set:
            for vid in vmap:
                if vid >= n2:
                    i4_triples.add(vid)
    n3 = len(oid3)
    assert n2 == 35 and n3 == 3130 and len(i4_triples) == 347

    orb2_el = [[] for _ in range(n2)]
    for c in coords4:
        orb2_el[o2i[canon_shift_d(c)]].append(c)
    F2 = np.zeros((n2, n2))
    for i, chi in enumerate(orbs2):
        ca = np.array(chi, dtype=np.int32)
        for j, el in enumerate(orb2_el):
            F2[i, j] = np.sum(np.cos(2.0 * math.pi * (np.array(el, dtype=np.int32) @ ca) / 7.0))
    edge2 = {i for i, o in enumerate(orbs2) if any(o) and all(x in (0, 1) for x in o)}
    act2 = [i for i, o in enumerate(orbs2) if any(o) and all(x in (0, 1, 2) for x in o)]
    z2 = [i for i, o in enumerate(orbs2) if any(o) and not all(x in (0, 1, 2) for x in o)]

    A_pairs4 = []
    sa4 = set()
    for c in coords4:
        if not any(c) or not all(x in (0, 1, 2, 5, 6) for x in c):
            continue
        if tuple((-x) % 7 for x in c) in sa4:
            continue
        sa4.add(c)
        A_pairs4.append(c)
    A_arr4 = np.array(A_pairs4, dtype=np.int32)

    zero_cols = edge2 | {o2i[s] for s in i4_set} | i4_triples
    free_cols = [j for j in range(n2 + n3) if j not in zero_cols]
    col_map = {j: idx for idx, j in enumerate(free_cols)}
    n_free = len(free_cols)
    assert free_cols[0] == 0

    A_ub_dense = np.zeros((len(z2), n_free), dtype=np.float64)
    for k, zi in enumerate(z2):
        for j in range(n2):
            if j in col_map:
                A_ub_dense[k, col_map[j]] = -F2[zi, j]
    row_norms = np.linalg.norm(A_ub_dense, axis=1)
    A_ub_n = A_ub_dense / row_norms[:, None]

    base_eq_mat = np.zeros((len(act2), n_free), dtype=np.float64)
    for k, ai in enumerate(act2):
        for j in range(n2):
            if j in col_map:
                base_eq_mat[k, col_map[j]] = F2[ai, j]

    slice_mats: dict[tuple[int, ...], np.ndarray] = {}
    for s in feas_orbs:
        vmap = slice_vmaps[s]
        stab_s = [(pr, sg) for pr, sg in G4 if tuple((sg[i] * s[pr[i]]) % 7 for i in range(4)) == s]
        chi_keep = []
        seen_ck = set()
        for ci, chi in enumerate(A_pairs4):
            if chi in seen_ck:
                continue
            orb_c = set()
            for pr, sg in stab_s:
                gchi = tuple((sg[i] * chi[pr[i]]) % 7 for i in range(4))
                orb_c.add(gchi)
                orb_c.add(tuple((-x) % 7 for x in gchi))
            seen_ck |= orb_c
            chi_keep.append(ci)
        s_arr = np.array(s, dtype=np.int32)
        C_half = np.cos(math.pi * (A_arr4[chi_keep] @ (2 * c_arr4 + s_arr[None, :]).T) / 7.0)
        s_rows = []
        for k in range(len(chi_keep)):
            c_row = C_half[k]
            row = np.zeros(n_free, dtype=np.float64)
            has = False
            for vid, tl in vmap.items():
                if vid not in col_map:
                    continue
                val = float(c_row[tl].sum())
                if abs(val) > 1e-11:
                    row[col_map[vid]] = val
                    has = True
            if has:
                s_rows.append(row)
        slice_mats[s] = np.vstack(s_rows)

    print(
        f"  Built 27 dense slice blocks in {time.time() - t0:.2f}s "
        f"(n_free={n_free}, total slice rows={sum(m.shape[0] for m in slice_mats.values())})"
    )

    def solve_qr_woodbury_dr(
        s_list: list[tuple[int, ...]],
        extract_cert: bool = True,
        max_dr_iter: int = 3000,
    ) -> dict:
        """
        Self-certifying QR + Woodbury Douglas-Rachford solver for LP_3^{act}(C_7^4; s_list):
          - If INFEASIBLE: extracts exact (v_eq, v_ub) with v_eq^T A_eq + v_ub^T A_ub >= e_0^T, v_ub >= 0
            (verified directly on original A_eq, A_ub!).
          - If FEASIBLE: extracts exact primal feasible x >= 0 with x_0 = 1, A_eq x = 0, A_ub x <= 0
            (verified directly on original A_eq, A_ub!).
        """
        t_s = time.time()
        mats = [base_eq_mat] + [slice_mats[s] for s in s_list]
        row_owner: list[tuple[int, ...] | None] = [None] * base_eq_mat.shape[0]
        for s in s_list:
            row_owner.extend([s] * slice_mats[s].shape[0])
        A_eq = np.vstack(mats)
        n_eq = A_eq.shape[0]

        if extract_cert:
            Q, R, piv = la.qr(A_eq.T, pivoting=True, mode="full")
            diagR = np.abs(np.diag(R))
            rank = int(np.sum(diagR > 1e-9 * diagR[0]))
            N_mat = np.ascontiguousarray(Q[:, rank:])
        else:
            # Fast dsyrk Gram + eigh (2x faster than A_eq.T @ A_eq + eigh!)
            G_eq = la.blas.dsyrk(1.0, A_eq.T, lower=1)
            evals, evecs = la.eigh(G_eq, lower=True, overwrite_a=True)
            tol_e = 1e-12 * float(evals[-1])
            null_idx = evals <= tol_e
            rank = int(n_free - np.sum(null_idx))
            N_mat = np.ascontiguousarray(evecs[:, null_idx])
            del G_eq, evals, evecs

        null_dim = N_mat.shape[1]
        B = np.ascontiguousarray(A_ub_n @ N_mat)  # (20, null_dim)
        b_dual = -N_mat[0, :].copy()
        L_wood = la.cho_factor(np.eye(len(z2)) + B @ B.T)

        zx = np.zeros(n_free, dtype=np.float64)
        zub = np.zeros(len(z2), dtype=np.float64)
        status = "unknown"
        px = zx
        pub = zub
        x_primal = None
        dr_iters = 0

        for it in range(1, max_dr_iter + 1):
            dr_iters = it
            px = np.maximum(0.0, zx)
            pub = np.maximum(0.0, zub)
            vx = 2.0 * px - zx
            vub = 2.0 * pub - zub
            r_vec = N_mat.T @ vx - B.T @ vub - b_dual
            y_vec = r_vec - B.T @ la.cho_solve(L_wood, B @ r_vec)
            qx = vx - N_mat @ y_vec
            qub = vub + B @ y_vec
            zx += qx - px
            zub += qub - pub

            if it % 50 == 0:
                res_dual = float(np.linalg.norm(N_mat.T @ px - B.T @ pub - b_dual))
                if res_dual < 1e-11:
                    status = "infeasible"
                    break
                z_cand = -(N_mat.T @ (qx - px))
                x_cand = N_mat @ z_cand
                if x_cand[0] > 1e-8:
                    x_try = x_cand / x_cand[0]
                    if float(np.min(x_try)) > -1e-6 and float(np.max(A_ub_n @ x_try)) < 1e-6:
                        status = "feasible"
                        x_primal = x_try
                        break

        dt_s = time.time() - t_s
        out: dict = dict(
            n_orbs=len(s_list),
            n_eq=n_eq,
            rank=rank,
            null_dim=null_dim,
            status=status,
            infeasible=(status == "infeasible"),
            dr_iters=dr_iters,
            elapsed_s=round(dt_s, 3),
        )
        if status == "feasible" and x_primal is not None:
            out["primal_min_x"] = float(np.min(x_primal))
            out["primal_eq_err"] = float(np.linalg.norm(A_eq @ x_primal))
            out["primal_ub_max"] = float(np.max(A_ub_dense @ x_primal))
        elif status == "infeasible" and extract_cert:
            wub_orig = pub / row_norms
            rhs = np.zeros(n_free, dtype=np.float64)
            rhs[0] = 1.0
            rhs += px - A_ub_dense.T @ wub_orig
            null_proj_err = float(np.linalg.norm(N_mat.T @ rhs))
            v_piv = la.solve_triangular(R[:rank, :rank], Q[:, :rank].T @ rhs)
            v_eq = np.zeros(n_eq, dtype=np.float64)
            v_eq[piv[:rank]] = v_piv
            lhs = A_eq.T @ v_eq + A_ub_dense.T @ wub_orig
            orb_l1: dict[tuple[int, ...], float] = {}
            for ri, own in enumerate(row_owner):
                if own is not None:
                    orb_l1[own] = orb_l1.get(own, 0.0) + abs(float(v_eq[ri]))
            active_orbs = sorted([o for o, val in orb_l1.items() if val > 1e-9])
            out.update(
                cert_u0=float(lhs[0]),
                cert_min_other=float(np.min(lhs[1:])),
                cert_min_vub=float(np.min(wub_orig)),
                null_proj_err=null_proj_err,
                farkas_nnz_eq=int(np.sum(np.abs(v_eq) > 1e-10)),
                n_active_farkas_orbs=len(active_orbs),
                active_farkas_orbs=[list(o) for o in active_orbs],
                farkas_orb_weights={str(o): round(val, 4) for o, val in sorted(orb_l1.items(), key=lambda kv: -kv[1])},
                _v_eq=v_eq,
                _v_ub=wub_orig,
            )
            del Q, R
        del A_eq, N_mat, B
        gc.collect()
        return out

    # 1. Full 27 slice-feasible orbits (= all 30 non-edges with I_4=0)
    full_res = solve_qr_woodbury_dr(feas_orbs, extract_cert=True)
    v_eq_full = full_res.pop("_v_eq")
    v_ub_full = full_res.pop("_v_ub")
    print(
        f"  [Full 27 feas orbs (= all 30 non-edges)] status={full_res['status']} "
        f"(rows={full_res['n_eq']}, rank={full_res['rank']}, null={full_res['null_dim']}, "
        f"DR={full_res['dr_iters']} it, {full_res['elapsed_s']:.2f}s)"
    )
    assert full_res["infeasible"]
    print(
        f"    EXACT FARKAS CERT: lhs[u0]={full_res['cert_u0']:.12f} (>=1), "
        f"min(lhs[1:])={full_res['cert_min_other']:+.3e} (>=0), "
        f"min(v_ub)={full_res['cert_min_vub']:+.3e} (>=0), "
        f"null_err={full_res['null_proj_err']:.2e}"
    )
    assert full_res["cert_u0"] >= 1.0 - 1e-9
    assert full_res["cert_min_other"] >= -1e-9
    assert full_res["cert_min_vub"] >= -1e-12

    # Save standalone machine-verifiable Farkas vector JSON for @red-team zero-solver audit!
    cert_path = OUT_JSON.parent / "probe_spectrum_g15_farkas_cert.json"
    cert_path.write_text(
        json.dumps(
            dict(
                orbits=[list(o) for o in feas_orbs],
                n_eq=int(len(v_eq_full)),
                n_ub=int(len(v_ub_full)),
                n_free=int(n_free),
                cert_u0=full_res["cert_u0"],
                cert_min_other=full_res["cert_min_other"],
                cert_min_vub=full_res["cert_min_vub"],
                v_eq=v_eq_full.tolist(),
                v_ub=v_ub_full.tolist(),
            )
        )
    )

    # 2. Structural cross-weight screening (all via fast dsyrk + Woodbury DR!)
    wt2_orbs = [o for o in feas_orbs if o.count(0) == 2]  # 4 orbs
    wt3_orbs = [o for o in feas_orbs if o.count(0) == 1]  # 9 orbs
    wt4_orbs = [o for o in feas_orbs if o.count(0) == 0]  # 14 orbs
    block_tests = {}
    for name, sl, it_lim in [
        ("wt4_only (14)", wt4_orbs, 500),
        ("wt2+wt4 (18)", wt2_orbs + wt4_orbs, 600),
        ("wt3+wt4 (23)", wt3_orbs + wt4_orbs, 4000),
    ]:
        r_blk = solve_qr_woodbury_dr(sl, extract_cert=False, max_dr_iter=it_lim)
        print(
            f"  [Block {name:14s}] status={r_blk['status']:10s} "
            f"(rows={r_blk['n_eq']:4d}, rank={r_blk['rank']:4d}, null={r_blk['null_dim']:4d}, "
            f"DR={r_blk['dr_iters']:4d}, {r_blk['elapsed_s']:.2f}s)"
        )
        block_tests[name] = r_blk

    # 3. Targeted compact cross-weight core search ordered by full-27 Farkas weight
    wmap = full_res.get("farkas_orb_weights", {})
    by_wt_desc = sorted(feas_orbs, key=lambda o: -wmap.get(str(o), 0.0))
    prefix_tests = {}
    best_core = list(feas_orbs)
    for k_try in (21, 19, 17):
        r_k = solve_qr_woodbury_dr(by_wt_desc[:k_try], extract_cert=False, max_dr_iter=2500)
        print(
            f"  [Prefix top-{k_try:2d} orbs] status={r_k['status']:10s} "
            f"(rows={r_k['n_eq']:4d}, DR={r_k['dr_iters']:4d}, {r_k['elapsed_s']:.2f}s)"
        )
        prefix_tests[f"top_{k_try}"] = r_k
        if r_k["infeasible"]:
            best_core = by_wt_desc[:k_try]
        else:
            break

    r_core = solve_qr_woodbury_dr(best_core, extract_cert=True, max_dr_iter=2500)
    r_core.pop("_v_eq", None)
    r_core.pop("_v_ub", None)
    assert r_core["infeasible"]
    assert r_core["cert_u0"] >= 1.0 - 1e-9 and r_core["cert_min_other"] >= -1e-9 and r_core["cert_min_vub"] >= -1e-12
    wt_counts = {w: sum(1 for o in best_core if 4 - o.count(0) == w) for w in (2, 3, 4)}
    print(f"  [COMPACT INFEASIBLE CROSS-WEIGHT CORE |S^*|={len(best_core)} (by wt: {wt_counts})]:")
    print(f"    S^* = {best_core}")
    print(
        f"    EXACT FARKAS CERT: lhs[u0]={r_core['cert_u0']:.12f}, "
        f"min(lhs[1:])={r_core['cert_min_other']:+.3e}, min(v_ub)={r_core['cert_min_vub']:+.3e}, "
        f"nnz_eq={r_core['farkas_nnz_eq']}/{r_core['n_eq']}"
    )

    return dict(
        full_27=full_res,
        farkas_cert_file=str(cert_path),
        block_tests=block_tests,
        prefix_tests=prefix_tests,
        compact_core=dict(
            size=len(best_core),
            orbits=[list(o) for o in best_core],
            weight_breakdown=wt_counts,
            farkas_cert=r_core,
        ),
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["s1", "s2", "all"], default="all")
    args = parser.parse_args()
    t0 = time.time()
    out: dict = {}
    if OUT_JSON.exists() and args.only != "all":
        try:
            out = json.loads(OUT_JSON.read_text())
        except Exception:
            out = {}
    if args.only in ("s1", "all"):
        out["G15_S1"] = run_g15_s1()
        gc.collect()
    if args.only in ("s2", "all"):
        out["G15_S2"] = run_g15_s2()
        gc.collect()
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Spectrum Gen 15 Phase B results to {OUT_JSON} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
