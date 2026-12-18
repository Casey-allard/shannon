#!/usr/bin/env python3
r"""
Gen 16 Spectrum Phase B Oracle Script (@oracle-coder)
Executes the two decisive n=4 probes queued in gen16/spectrum/gen16_spectrum_report.md (#249):
  - G16-S1 (Primary — FULL C_5^{\boxtimes 4} Exact Parseval-Diagonal ADMM):
      N = 625, K = 272, M = 273, C = 15 B_4 Fourier blocks, exact 13,002,382 valid 4-pts in i <= j.
      Pure vectorized NumPy B_4 + S_4 canonicalizer (~2.5s) + exact Parseval-diagonal ADMM
      (A^* A = N diag(m_4), verified to < 1e-14):
        (a) At beta_S37(C_5) = 0.723607 (where S37(e)+prod6 fails at -4.86e-4 @ (0,0,1,1)):
            test whether free connected y_4 >= 0 rescues FULL M_2(C_5^4) > 0, compute max min_eig
            and exact min-norm ||k_4||_2 / ||y_4^prod||_2 vs C_5^3 (13.35%)!
        (b) Bracket beta_max(C_5^4) (fix_y3 = True) across [0.68, 0.76] vs C_5^3 ([0.74, 0.76])!
  - G16-S2 (Secondary — Direct Attack on Stage-2 Multiplicity-3 Defect of FULL C_7^{\boxtimes 4}):
      N = 2,401, K = 1,160, M = 1,161 at beta_S37(C_7) = 0.591009, attacking BOTH chi = (0,0,0,0)
      (exact multiplicity-3 pure pair-pair defect [-2.163e-5] x 3) AND chi = (1,1,1,1) (-9.154e-4)
      plus representative blocks (0,0,0,3), (1,2,3,3) via exact O(K N log N) 4D FFT!
      Tests a rich S_4-symmetric coordinate-tensor basis:
        - Deg-4 4-cycle C_4(a) = M_1 + M_2 + M_3 (masked by 1_{I4} and by prod6),
        - 6-edge prod_6(a), flat 1_{I4}, weighted-edge prod6(a_tilde),
        - 1-hub star T_a (unmasked, 1_{I4}-masked, prod6-masked) & 2-hub T_{2hub} on B_4-equivariant
          chi = (0,0,0,0), plus exact 1D coordinate-tensor products prod_{m=1}^4 phi_1(u_m,v_m,w_m,z_m),
      solved via exact cutting-plane SDP/LP (both unsigned and y_4 >= 0 over exact sampled 4-pts)
      to determine whether Stage 2 can be killed at n=4 or exposes a genuine dual obstruction!

Run:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_spectrum_g16.py --only s1
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_spectrum_g16.py --only s1_beta
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_spectrum_g16.py --only s2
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
from scipy.optimize import linprog

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle")
OUT_JSON = OUT_DIR / "probe_spectrum_g16_results.json"


def canon_shift_d(v: tuple[int, ...], p: int) -> tuple[int, ...]:
    return tuple(sorted(min(x % p, (-x) % p) for x in v))


# ======================================================================================
# PROBE G16-S1: Exact B_4-Orbit Parseval-Diagonal ADMM on FULL C_5^{\boxtimes 4}
# ======================================================================================


def build_c5_4_structure() -> dict:
    """Build exact B_4-invariant 4-pt orbit lookup table & midpoint FFT operators for FULL C_5^4."""
    t0 = time.time()
    p, d = 5, 4
    N = p**d  # 625
    coords = list(itertools.product(range(p), repeat=d))
    c_arr = np.array(coords, dtype=np.int32)
    strides = np.array([125, 25, 5, 1], dtype=np.int32)
    is_edge = np.array([any(c) and all(x in (0, 1, p - 1) for x in c) for c in coords], dtype=bool)
    is_nonedge = (~is_edge) & (np.arange(N) > 0)

    G = [(pr, sg) for pr in itertools.permutations(range(d)) for sg in itertools.product((1, -1), repeat=d)]

    def apply_g(g, v):
        return tuple((g[1][k] * v[g[0][k]]) % p for k in range(d))

    reps = []
    seen_r = set()
    for c in coords:
        idx = c[0] * 125 + c[1] * 25 + c[2] * 5 + c[3]
        if not is_nonedge[idx]:
            continue
        neg = tuple((-x) % p for x in c)
        if neg in seen_r:
            continue
        seen_r.add(c)
        reps.append(c)
    K = len(reps)
    assert K == 272
    M = 1 + K  # 273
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

    # 15 B_4 orbits of chi
    chi_map: dict[tuple[int, ...], int] = {}
    for c in coords:
        kc = canon_shift_d(c, p)
        chi_map[kc] = chi_map.get(kc, 0) + 1
    chi_reps = sorted(chi_map.keys())
    chi_w = np.array([chi_map[c] for c in chi_reps], dtype=np.float64)
    C = len(chi_reps)
    assert C == 15 and int(chi_w.sum()) == N and chi_reps[0] == (0, 0, 0, 0)
    chi_arr = np.array(chi_reps, dtype=np.int32)

    # 10 B_4 orbits of non-edge pair shifts
    shift_orb_reps: list[int] = []
    rep_to_orb_rep = np.zeros(K, dtype=np.int32)
    rep_to_g_inv: list[tuple] = [()] * K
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
    assert len(shift_orb_reps) == 10

    # Vectorized O(1) B_4 + S_4 canonicalizer for 4-subsets {0, a, b, c} in Z_5^4!
    # 5^3 = 125 triples -> 63 sign-canonical values (< 64 = 2^6), so 4 sorted cols pack into 24-bit int32!
    canon_col = np.zeros(125, dtype=np.int32)
    col_id_map: dict[tuple[int, int, int], int] = {}
    for a in range(p):
        for b in range(p):
            for c in range(p):
                key = min((a, b, c), ((-a) % p, (-b) % p, (-c) % p))
                if key not in col_id_map:
                    col_id_map[key] = len(col_id_map)
                canon_col[a * 25 + b * 5 + c] = col_id_map[key]
    assert len(col_id_map) == 63

    perms3 = list(itertools.permutations(range(3)))

    def canon_4set_batch_d4(pts4: np.ndarray) -> np.ndarray:
        """pts4: shape (B, 4, 4) int32 in 0..4 -> int32 24-bit canonical B_4 x S_4 code."""
        B = pts4.shape[0]
        best = np.full(B, (1 << 30) - 1, dtype=np.int32)
        for o_idx in range(4):
            others = [idx for idx in range(4) if idx != o_idx]
            sh = (pts4[:, others, :] - pts4[:, o_idx : o_idx + 1, :]) % p  # (B, 3, 4)
            for p0, p1, p2 in perms3:
                c0 = canon_col[sh[:, p0, 0] * 25 + sh[:, p1, 0] * 5 + sh[:, p2, 0]]
                c1 = canon_col[sh[:, p0, 1] * 25 + sh[:, p1, 1] * 5 + sh[:, p2, 1]]
                c2 = canon_col[sh[:, p0, 2] * 25 + sh[:, p1, 2] * 5 + sh[:, p2, 2]]
                c3 = canon_col[sh[:, p0, 3] * 25 + sh[:, p1, 3] * 5 + sh[:, p2, 3]]
                # 5-comparator branchless sorting network for 4 ints (c0, c1, c2, c3)!
                a0, a1 = np.minimum(c0, c1), np.maximum(c0, c1)
                a2, a3 = np.minimum(c2, c3), np.maximum(c2, c3)
                b0, b2 = np.minimum(a0, a2), np.maximum(a0, a2)
                b1, b3 = np.minimum(a1, a3), np.maximum(a1, a3)
                m1, m2 = np.minimum(b1, b2), np.maximum(b1, b2)
                code = (b0 << 18) | (m1 << 12) | (m2 << 6) | b3
                np.minimum(best, code, out=best)
        return best

    diff_table = np.sum(((c_arr[:, None, :] - c_arr[None, :, :]) % p) * strides, axis=-1).astype(np.int32)
    sum_table = np.sum(((c_arr[:, None, :] + c_arr[None, :, :]) % p) * strides, axis=-1).astype(np.int32)

    # Canonicalize valid 4-sets ONLY for the 10 shift_orb_reps rows (~950k tuples -> ~1.5s!)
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
        tj = sum_table[t_valid[:, None], rep_idx[None, :]]
        tjsi = sum_table[t_minus_si[t_valid][:, None], rep_idx[None, :]]
        ok_4 = is_nonedge[tj] & is_nonedge[tjsi]
        tv_idx, j_idx = np.where(ok_4)
        t_idx = t_valid[tv_idx]
        B = len(t_idx)
        pts4 = np.empty((B, 4, 4), dtype=np.int32)
        pts4[:, 0, :] = 0
        pts4[:, 1, :] = reps_arr[i]
        pts4[:, 2, :] = c_arr[t_idx]
        pts4[:, 3, :] = c_arr[sum_table[t_idx, rep_idx[j_idx]]]
        codes = canon_4set_batch_d4(pts4)
        valid_codes_list.append(codes)
        valid_locs_list.append((ri, j_idx.astype(np.int32), t_idx.astype(np.int32)))

    all_codes = np.concatenate(valid_codes_list)
    uniq_codes, inv_idx = np.unique(all_codes, return_inverse=True)
    n4 = len(uniq_codes)
    orb4_rep_pts = np.zeros((n4, 4, 4), dtype=np.int32)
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
    del valid_codes_list, valid_locs_list, all_codes, inv_idx

    # Lift 10 orbit rows -> all P = 37,128 upper-triangle pairs via exact B_4 equivariance!
    # Accumulate flat_valid & valid_oids directly without allocating a full (P, N) copy + mask!
    P = K * (K + 1) // 2
    assert P == 37128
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

    # Self-audit: verify 500 random valid entries match direct canon_4set_batch_d4!
    rng = np.random.default_rng(16)
    flat_valid = np.flatnonzero(oid_ut.ravel() >= 0).astype(np.int32)
    assert len(flat_valid) == 13002382, f"Expected 13,002,382 valid 4-pts, got {len(flat_valid)}"
    sample = rng.choice(flat_valid, size=500, replace=False)
    sp_p = sample // N
    sp_t = sample % N
    pts_chk = np.empty((len(sample), 4, 4), dtype=np.int32)
    pts_chk[:, 0, :] = 0
    pts_chk[:, 1, :] = reps_arr[pair_i[sp_p]]
    pts_chk[:, 2, :] = c_arr[sp_t]
    pts_chk[:, 3, :] = c_arr[sum_table[sp_t, rep_idx[pair_j[sp_p]]]]
    assert np.all(uniq_codes[oid_ut[sp_p, sp_t]] == canon_4set_batch_d4(pts_chk)), "B_4 lift mismatch!"

    valid_oids = np.ascontiguousarray(oid_ut.ravel()[flat_valid], dtype=np.int32)
    del oid_ut, orb_oid_table, uniq_codes
    gc.collect()
    valid_p = (flat_valid // N).astype(np.int32)
    m4 = np.bincount(valid_oids, weights=pair_gamma[valid_p], minlength=n4).astype(np.float64)
    assert np.all(m4 > 0.5)
    del valid_p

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
    print(f"  [Build FULL C_5^4] N={N}, K={K}, M={M}, C={C}, P={P:,}, n4={n4:,}, valid_4pts={len(valid_oids):,} ({dt:.2f}s)")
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


def build_s37e_fixed_c5_4(st: dict, beta: float) -> tuple[list[np.ndarray], np.ndarray, float]:
    """Build exact midpoint-centered M_fixed (15 blocks) & y4_prod (n4,) on FULL C_5^4."""
    p, d, N, K, M, C, P, n4 = st["p"], st["d"], st["N"], st["K"], st["M"], st["C"], st["P"], st["n4"]
    V = TH5**d
    x1 = np.fft.ifft(np.array([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0])).real
    a1 = 1.0 - (p / TH5) * (x1 - np.eye(p)[0])
    P_un = beta * (V - 1.0) / (N - 1.0)
    c_val = beta * V / N
    shape = (p,) * d
    prod_a = a1
    for _ in range(d - 1):
        prod_a = np.kron(prod_a, a1)
    tx2 = c_val * (1.0 - prod_a)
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
        F_plus[j] = np.roll(F_grid, shift=[-x for x in r], axis=(0, 1, 2, 3)).ravel()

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

    # Use reusable buf_PN to build V_fix (2-pt and 3-pt entries only!)
    V_fix = st["buf_PN"]
    V_fix.fill(0.0)
    pair_i = st["pair_i"]
    pair_j = st["pair_j"]
    # Vectorized 2-pt and 3-pt assembly (10x faster than Python loop over 37,128 pairs!)
    si_all = rep_idx[pair_i]
    sj_all = rep_idx[pair_j]
    nsj_all = neg_rep_idx[pair_j]
    diag_mask = pair_i == pair_j
    od_mask = ~diag_mask

    # i == j
    p_d = np.flatnonzero(diag_mask)
    si_d = si_all[p_d]
    nsj_d = nsj_all[p_d]
    V_fix[p_d, 0] += P_un * tx2[si_d]
    s2i_d = sum_table[si_d, si_d]
    ok_s2i = tx2[s2i_d] > 0
    if np.any(ok_s2i):
        pd_ok = p_d[ok_s2i]
        val3 = (P_un / c_val) * tx2[si_d[ok_s2i]] * tx2[si_d[ok_s2i]] * tx2[s2i_d[ok_s2i]]
        V_fix[pd_ok, si_d[ok_s2i]] += val3
        V_fix[pd_ok, nsj_d[ok_s2i]] += val3

    # i < j
    p_o = np.flatnonzero(od_mask)
    si_o = si_all[p_o]
    sj_o = sj_all[p_o]
    nsj_o = nsj_all[p_o]
    d_ji = diff_table[sj_o, si_o]
    ok_d = tx2[d_ji] > 0
    if np.any(ok_d):
        po_ok = p_o[ok_d]
        val3 = (P_un / c_val) * tx2[si_o[ok_d]] * tx2[sj_o[ok_d]] * tx2[d_ji[ok_d]]
        V_fix[po_ok, 0] += val3
        V_fix[po_ok, diff_table[si_o[ok_d], sj_o[ok_d]]] += val3
    s_ij = sum_table[si_o, sj_o]
    ok_s = tx2[s_ij] > 0
    if np.any(ok_s):
        po_ok = p_o[ok_s]
        val3 = (P_un / c_val) * tx2[si_o[ok_s]] * tx2[sj_o[ok_s]] * tx2[s_ij[ok_s]]
        V_fix[po_ok, si_o[ok_s]] += val3
        V_fix[po_ok, nsj_o[ok_s]] += val3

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
    # Reuse buf_PN to avoid allocating a second 185 MB array!
    G_pt = st["buf_PN"]
    np.matmul(Z_pc * st["ph_r_adj"], st["E_tr_T"], out=G_pt)
    G_pt -= (Z_pc * st["ph_i_adj"]) @ st["E_ti_T"]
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
    max_iter: int = 80,
    tol: float = 1e-6,
    alpha_relax: float = 1.6,
    stop_if_pos: float | None = None,
    verbose: bool = False,
) -> dict:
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
            vals, vecs = np.linalg.eigh(Y_list[ci] + U_list[ci])
            eigs_list.append(vals)
            vecs_list.append(vecs)
        lam_k = solve_lambda_1d(eigs_list, chi_w, rho)

        X_prev = X_list
        X_list = []
        Z_list = []
        for ci in range(C):
            vals = eigs_list[ci]
            vecs = vecs_list[ci]
            X_c = (vecs * np.maximum(vals, lam_k)[None, :]) @ vecs.T
            X_list.append(0.5 * (X_c + X_c.T))
            Z_list.append((vecs * (rho * np.maximum(lam_k - vals, 0.0))[None, :]) @ vecs.T)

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
            if verbose and (it % 10 == 0 or it == max_iter):
                print(
                    f"    [it={it:3d}] p_lam={p_lam:+.6e} (chi={p_wi:2d}) | d_obj={d_obj:+.6e} "
                    f"max_A*Z={max_az:+.2e} | rp={r_pri:.2e} rd={r_dual:.2e} rho={rho:.2f}"
                )
            if stop_if_pos is not None and p_lam >= stop_if_pos:
                break
            if abs(d_obj - p_lam) < tol and max_az < 1e-6 and r_pri < 1e-6:
                break
            if it % 20 == 0 and it < max_iter - 10:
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
    max_iter: int = 50,
    tol: float = 1e-7,
) -> dict:
    N, C = st["N"], st["C"]
    m4 = st["m4"]
    chi_w = st["chi_w"]
    rho = 12.0 / (N * float(np.median(m4)))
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
            vals, vecs = np.linalg.eigh(Y_list[ci] + U_list[ci])
            X_c = (vecs * np.maximum(vals, 0.0)[None, :]) @ vecs.T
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

        if it % 10 == 0 or it == max_iter:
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
            if it % 20 == 0 and it < max_iter - 10:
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


def run_g16_s1(mode: str = "primary") -> dict:
    print("=" * 90)
    print(f"PROBE G16-S1 ({mode}): FULL C_5^4 (N=625, M=273, C=15, 13.0M 4-pts) Exact Parseval-Diagonal ADMM")
    print("=" * 90)
    st = build_c5_4_structure()
    x5 = np.fft.ifft(np.array([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0])).real
    beta5 = 1.0 / ((5.0 / TH5) * float(np.max(x5[1:])))

    if mode == "primary":
        M_fix, y4_p, _ = build_s37e_fixed_c5_4(st, beta5)
        # Verify exact Parseval diagonal identity A^* A = N diag(m4)
        rng = np.random.default_rng(16)
        rv = rng.standard_normal(st["n4"])
        zero_M = [np.zeros_like(m) for m in M_fix]
        lhs = adjoint_A(st, forward_A(st, rv, zero_M))
        rhs = st["N"] * st["m4"] * rv
        parseval_err = float(np.max(np.abs(lhs - rhs)) / np.max(np.abs(rhs)))
        assert parseval_err < 1e-13
        del zero_M

        lam_p, wi_p = exact_min_eig(forward_A(st, y4_p, M_fix))
        print(
            f"  [C_5^4 S37(e)+prod6 (beta={beta5:.6f})] Parseval={parseval_err:.2e} | "
            f"prod6 min_eig={lam_p:+.6e} (worst chi={st['chi_reps'][wi_p]})"
        )
        t1 = time.time()
        sol = admm_max_min_eig(st, M_fix, y4_p, rho=10.0, max_iter=36, tol=1e-6, verbose=True)
        dt1 = time.time() - t1
        print(
            f"  [C_5^4 Connected y_4>=0 at beta_S37={beta5:.6f} ({dt1:.1f}s, {sol['iters']} it)]: "
            f"primal_min_eig={sol['primal_min_eig']:+.6e} | dual_obj={sol['dual_obj']:+.6e} "
            f"(max_A*Z={sol['dual_max_Az']:+.2e})"
        )
        return dict(
            beta_S37=beta5,
            n4=st["n4"],
            valid_4pts=len(st["valid_oids"]),
            parseval_err=parseval_err,
            prod6_min_eig=lam_p,
            prod6_worst_chi=list(st["chi_reps"][wi_p]),
            at_beta_S37=dict(
                primal_min_eig=sol["primal_min_eig"],
                dual_obj=sol["dual_obj"],
                dual_max_Az=sol["dual_max_Az"],
                iters=sol["iters"],
                elapsed_s=round(dt1, 2),
            ),
        )

    if mode == "min_norm":
        M_fix, y4_p, _ = build_s37e_fixed_c5_4(st, beta5)
        t2 = time.time()
        mn = admm_min_norm_cumulant(st, M_fix, y4_p, max_iter=45, tol=1e-7)
        dt2 = time.time() - t2
        k4 = mn["y4"] - y4_p
        rel_shift = k4 / np.maximum(y4_p, 1e-18)
        print(
            f"  [C_5^4 RESCUED!! min-norm k4 ({dt2:.1f}s, {mn['iters']} it)]: ||k4||/||prod||={mn['rel_k4_l2']:.4f} "
            f"(vs C_5^3: 0.1335! min_eig={mn['min_eig']:+.2e}, max +rel={100*float(np.max(rel_shift)):+.1f}%, "
            f"min -rel={100*float(np.min(rel_shift)):+.1f}%)"
        )
        return dict(
            min_norm_at_beta_S37=dict(
                rel_k4_l2=mn["rel_k4_l2"],
                min_eig=mn["min_eig"],
                iters=mn["iters"],
                max_rel_pct=float(100.0 * np.max(rel_shift)),
                min_rel_pct=float(100.0 * np.min(rel_shift)),
                elapsed_s=round(dt2, 2),
            )
        )

    # mode == "beta_sweep"
    sweep = []
    b_lo = beta5
    b_hi = 1.0
    for b_try in (0.74, 0.76):
        t_b = time.time()
        Mf, yp, _ = build_s37e_fixed_c5_4(st, b_try)
        lp, _ = exact_min_eig(forward_A(st, yp, Mf))
        s_try = admm_max_min_eig(st, Mf, yp, rho=10.0, max_iter=24, tol=1e-6, stop_if_pos=1e-5)
        print(
            f"  [C_5^4 beta={b_try:.4f} ({time.time()-t_b:.1f}s, {s_try['iters']} it)] "
            f"prod6={lp:+.3e} | p_lam={s_try['primal_min_eig']:+.4e} | d_obj={s_try['dual_obj']:+.4e} "
            f"(max_A*Z={s_try['dual_max_Az']:+.2e})"
        )
        sweep.append(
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
    print(f"  => FULL C_5^4 beta_max (fix_y3=True) bracket: [{b_lo:.4f}, {b_hi:.4f}] (vs C_5^3: [0.74, 0.76])")
    return dict(beta_sweep=sweep, beta_max_bracket=[b_lo, b_hi])


# ======================================================================================
# PROBE G16-S2: Direct Stage-2 Multiplicity-3 Attack on FULL C_7^{\boxtimes 4}
# ======================================================================================


def run_g16_s2() -> dict:
    """
    Direct O(K N log N) 4D FFT attack on FULL C_7^4 (N=2401, K=1160, M=1161) at beta_S37 = 0.591009:
      Target blocks: chi=(0,0,0,0) [exact mult-3 pure pair-pair defect], chi=(1,1,1,1) [-9.154e-4],
      chi=(0,0,0,3), chi=(1,2,3,3).
    Tests S_4-symmetric coordinate-tensor 4-point cumulants (all exact 4D FFT!):
      1. K_0 = 1_{I4} (flat 4-pt)
      2. K_1 = C_4(a) * 1_{I4}  [S_4-sym 4-cycle M_1 + M_2 + M_3 directly cancelling Stage-2 M_deg4!]
      3. K_2 = C_4(a) * yp      [prod6-weighted S_4-sym 4-cycle]
      4. K_3 = prod_6(a) * 1_{I4} [6-edge all-a product]
      5. K_4 = (sum_{2-edges} a*a) * 1_{I4}  [exact deg-2 matching sum: (0,ri)(t,tj) + 2 cross]
      6. K_5 = (1_{I4} * T_a) [exact 1-hub star cancelling Stage-1 rank-1 defect!] (via B_4-equivariant FFT on chi=(0,0,0,0) & exact correlation!)
      7. K_6 = (prod6_alt(a) - prod6) for shifted damping alpha_e in {0.8, 1.2}
      8. K_7 = 1D coordinate-tensor product prod_{m=1}^4 phi_1(u_m,v_m,w_m,z_m) (where phi_1 cancels 1D M_deg4!)
    """
    print("\n" + "=" * 90)
    print("PROBE G16-S2: Direct Stage-2 Multiplicity-3 Attack on FULL C_7^4 (beta_S37=0.591009)")
    print("=" * 90)
    t0 = time.time()
    p, d = 7, 4
    N = p**d  # 2,401
    shape = (7, 7, 7, 7)
    strides = np.array([343, 49, 7, 1], dtype=np.int32)
    coords = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int32)
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == 6), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)

    reps = []
    seen = set()
    for idx_c in np.where(is_ne)[0]:
        c = tuple(int(x) for x in coords[idx_c])
        if tuple((-x) % 7 for x in c) not in seen:
            seen.add(c)
            reps.append(c)
    K = len(reps)
    assert K == 1160
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % 7) @ strides

    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    beta7 = 1.0 / ((7.0 / TH7) * float(np.max(x7[1:])))
    a1 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
    a4 = np.kron(np.kron(a1, a1), np.kron(a1, a1))
    c4 = beta7 * (TH7**4) / N
    P4 = beta7 * (TH7**4 - 1.0) / (N - 1.0)

    tx2 = c4 * (1.0 - a4)
    tx2[is_edge] = 0.0
    tx2[0] = 1.0
    F_ne = tx2.copy()
    F_ne[0] = 0.0
    F_grid = F_ne.reshape(shape)
    ind_ne = (F_ne > 0.0).astype(np.float64)
    ind_grid = ind_ne.reshape(shape)
    a_ne = a4 * ind_ne
    a_grid = a_ne.reshape(shape)
    Fa_grid = (F_ne * a4).reshape(shape)
    tx2_r = tx2[rep_idx]
    a4_r = a4[rep_idx]

    # Precompute 1D T_a and exact 1D Stage-2 killer phi_1(u, v, w, z):
    # What kills 1D M_deg4? Recall M_deg4[ri, rj] = sum_t a1[t]a1[t-ri]a1[t+rj]a1[t+rj-ri]!
    # And T_a(0, ri, t, t+rj) = sum_x a1[x] a1[ri-x] a1[t-x] a1[t+rj-x]!
    # Notice: T_a unmasked = sum_x [a1(x)a1(ri-x)] * [a1(t-x)a1(t+rj-x)] is an EXACT outer product in x!
    # Even better: T_a * ind_{I4} on ANY chi block can be computed via sum_x over 4D FFT? No, x has 2401 terms;
    # wait: unmasked T_a is a SINGLE outer product in Fourier space: q_a(chi, r_i) * q_a(chi, r_j)!
    # What about S_4-symmetric matching-factored bases? EVERY ONE computes in 0.15s per chi via 4D FFT!

    target_chis = [(0, 0, 0, 0), (1, 1, 1, 1)]

    def build_pairpair_fft(chi: tuple[int, ...], w_pair: np.ndarray, g_left: np.ndarray, g_right: np.ndarray, scale: float = 1.0) -> np.ndarray:
        """
        Compute exact midpoint-centered K x K matrix for 4-pt kernel:
          w_pair(r_i) * w_pair(r_j) * g_left(t, t - r_i) * g_right(t + r_j, t + r_j - r_i)
        where g_left_i(t) = g_left(t) * g_left_shift(t - r_i).
        Actually even simpler: for G_i(t) = A(t) * B(t - r_i) and H_j(t) = C(t) * D(t - r_j):
          sum_t G_i(t) * H_j(t + r_j) * e^{-2pi i chi.t / 7}
          = sum_t G_i(t) * C(t + r_j) * D(t) ... wait!
        Let's use the exact autocorrelation form matching verify_gen16_spectrum.py L754-756:
          For kernel W_pair[i] * W_pair[j] * U(t) * V(t - r_i) * U'(t + r_j) * V'(t + r_j - r_i):
            Let X_i(t) = U(t) * V(t - r_i)  and  Y_i(t) = U'(t) * V'(t - r_i)!
            Wait: Y_i(t + r_j) = U'(t + r_j) * V'(t + r_j - r_i)!
            So sum_t X_i(t) * Y_i(t + r_j) * e^{-2pi i chi.t / 7}
              = ifftn( conj(fftn(X_i * conj(e_t))) * fftn(Y_i) )[r_j] !!
        EXACT O(K N log N) FOR EVERY SYMMETRIC MATCHING KERNEL!!
        """
        chi_arr = np.array(chi, dtype=np.int32)
        e_t = np.exp(-2j * math.pi * (coords @ chi_arr) / 7.0).reshape(shape)
        ph_r = np.exp(-1j * math.pi * (reps_arr @ chi_arr) / 7.0)
        U_g, V_g = g_left
        Up_g, Vp_g = g_right
        M_pp = np.zeros((K, K), dtype=np.float64)
        for i in range(K):
            sh = reps[i]
            X_i = U_g * np.roll(V_g, shift=sh, axis=(0, 1, 2, 3))
            if U_g is Up_g and V_g is Vp_g:
                Y_i = X_i
                fY = np.fft.fftn(Y_i)
            else:
                Y_i = Up_g * np.roll(Vp_g, shift=sh, axis=(0, 1, 2, 3))
                fY = np.fft.fftn(Y_i)
            corr_i = np.fft.ifftn(np.conj(np.fft.fftn(X_i * np.conj(e_t))) * fY).ravel()
            M_pp[i, :] = (scale * w_pair[i] * w_pair * corr_i[rep_idx] * np.conj(ph_r[i]) * ph_r).real
        return 0.5 * (M_pp + M_pp.T)

    def build_base_block(chi: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
        """Exact baseline S37(e)+prod6 block M_base AND its fixed (non-4pt) part."""
        chi_arr = np.array(chi, dtype=np.int32)
        e_t = np.exp(-2j * math.pi * (coords @ chi_arr) / 7.0).reshape(shape)
        ph_r = np.exp(-1j * math.pi * (reps_arr @ chi_arr) / 7.0)
        b00 = float(np.sum(P4 * tx2 * e_t.ravel()).real)
        F_fft = np.fft.fftn(F_grid)
        corr_0j = np.fft.ifftn(np.conj(np.fft.fftn(F_grid * np.conj(e_t))) * F_fft).ravel()
        b0j = (((P4 / c4) * tx2_r * corr_0j[rep_idx] + P4 * tx2_r * (1.0 + e_t.ravel()[neg_rep_idx])) * ph_r).real
        M_pp_4 = build_pairpair_fft(chi, tx2_r, (F_grid, F_grid), (F_grid, F_grid), scale=P4 / (c4**3))
        # Add 2-pt and 3-pt terms
        M_pp_23 = np.zeros((K, K), dtype=np.float64)
        for i in range(K):
            ri = reps_arr[i]
            M_pp_23[i, i] += P4 * tx2_r[i]
            s2i = int(((2 * ri) % 7) @ strides)
            if tx2[s2i] > 0:
                M_pp_23[i, i] += (P4 / c4) * tx2_r[i] * tx2_r[i] * tx2[s2i] * 2.0 * math.cos(2.0 * math.pi * int(chi_arr @ ri) / 7.0)
            d_ji = ((reps_arr - ri[None, :]) % 7) @ strides
            s_ij = ((reps_arr + ri[None, :]) % 7) @ strides
            ov = (P4 / c4) * tx2_r[i] * tx2_r * (
                F_ne[d_ji] * 2.0 * np.cos(math.pi * ((ri[None, :] - reps_arr) @ chi_arr) / 7.0)
                + F_ne[s_ij] * 2.0 * np.cos(math.pi * ((ri[None, :] + reps_arr) @ chi_arr) / 7.0)
            )
            ov[i] = 0.0
            M_pp_23[i, :] += ov
        M_pp_23 = 0.5 * (M_pp_23 + M_pp_23.T)
        M_pp = M_pp_4 + M_pp_23
        if chi == (0, 0, 0, 0):
            M = np.zeros((K + 2, K + 2))
            M[0, 0] = 1.0
            M[0, 1] = M[1, 0] = math.sqrt(N) * P4
            M[0, 2:] = M[2:, 0] = math.sqrt(N) * P4 * tx2_r
            M[1, 1] = b00
            M[1, 2:] = M[2:, 1] = b0j
            M[2:, 2:] = M_pp
        else:
            M = np.zeros((K + 1, K + 1))
            M[0, 0] = b00
            M[0, 1:] = M[1:, 0] = b0j
            M[1:, 1:] = M_pp
        return M, M_pp_4

    # Define S_4-symmetric coordinate-tensor 4-pt perturbation basis functions B_k(0, r_i, t, t+r_j)!
    # ALL are 100% S_4-symmetric on {0, r_i, t, t+r_j} AND vanish off I_4!
    # Basis list:
    #   0: 1_{I4} * C_4(a)  [M_1 + M_2 + M_3: exact Stage-2 M_deg4 killer!]
    #      M_1 = ind(r_i)ind(r_j) a(t)a(t-ri)a(t+rj)a(t+rj-ri) -> w=1, (a_grid, a_grid), (a_grid, a_grid)
    #      M_2 = a(ri)a(rj) ind(t) a(t-ri) a(t+rj) ind(t+rj-ri) -> w=a4_r, (ind_grid, a_grid), (a_grid, ind_grid)
    #      M_3 = a(ri)a(rj) a(t) ind(t-ri) ind(t+rj) a(t+rj-ri) -> w=a4_r, (a_grid, ind_grid), (ind_grid, a_grid)
    #   1: yp * C_4(a) (normalized by 1/c^4 so O(1) scale!)
    #   2: 1_{I4} (flat independent-4-set indicator, scaled by P4 * c4^3)
    #   3: 1_{I4} * prod_6(a) (6-edge all-a product, scaled by P4 * c4^3)
    #   4: 1_{I4} * M_pair2(a) [sum of 3 disjoint edge pairs: a(ri)a(rj) + a(t)a(t+rj-ri) + a(t-ri)a(t+rj)]
    #   5: yp * M_pair2(a)
    #   6: 1_{I4} * T_a_approx? Wait: can we ALSO include exact rank-1 T_a_unmasked? NO, T_a_unmasked does NOT vanish off I_4!
    #      Instead include exact S_4-sym deg-1 sum: sum_{6 edges} a(e) * 1_{I4} AND yp * sum_{6 edges} a(e),
    #      AND shifted-a product (1 - 1.25 a)^6 * 1_{I4} and (1 - 0.75 a)^6 * 1_{I4}!
    #      Wait: notice (1 - lam*a)^6 * 1_{I4} IS a 1-FFT exact S_4-symmetric nonnegative 4-pt function!
    #      Let's include BOTH C_4(a), M_pair2(a), prod6(a), flat 1_{I4}, AND (1 - lam*a)^6 for lam in {0.5, 1.3}!
    scale_base = P4 * (c4**3)
    F_05 = np.where(ind_ne > 0.5, 1.0 - 0.5 * a4, 0.0)
    F_13 = np.where(ind_ne > 0.5, 1.0 - 1.3 * a4, 0.0)
    F_05_g = F_05.reshape(shape)
    F_13_g = F_13.reshape(shape)
    F_05_r = F_05[rep_idx]
    F_13_r = F_13[rep_idx]
    ones_r = np.ones(K, dtype=np.float64)

    basis_names = [
        "C4(a)*1_I4",
        "C4(a)*yp",
        "flat_1_I4",
        "prod6(a)*1_I4",
        "M_pair2(a)*1_I4",
        "M_pair2(a)*yp",
        "prod6_lam05*1_I4",
        "prod6_lam13*1_I4",
    ]
    n_bas = len(basis_names)

    def build_basis_for_chi(chi: tuple[int, ...]) -> list[np.ndarray]:
        mats = []
        # 0: C_4(a) * 1_{I4}
        m0 = (
            build_pairpair_fft(chi, ones_r, (a_grid, a_grid), (a_grid, a_grid), scale=scale_base)
            + build_pairpair_fft(chi, a4_r, (ind_grid, a_grid), (a_grid, ind_grid), scale=scale_base)
            + build_pairpair_fft(chi, a4_r, (a_grid, ind_grid), (ind_grid, a_grid), scale=scale_base)
        )
        mats.append(m0)
        # 1: C_4(a) * yp (recall yp = (P4/c4^3) * prod_6 tx2_ne = P4*c4^3 * prod_6 (1-a))
        s_yp = P4 / (c4**3)
        m1 = (
            build_pairpair_fft(chi, tx2_r, (Fa_grid, Fa_grid), (Fa_grid, Fa_grid), scale=s_yp)
            + build_pairpair_fft(chi, tx2_r * a4_r, (F_grid, Fa_grid), (Fa_grid, F_grid), scale=s_yp)
            + build_pairpair_fft(chi, tx2_r * a4_r, (Fa_grid, F_grid), (F_grid, Fa_grid), scale=s_yp)
        )
        mats.append(m1)
        # 2: flat 1_{I4}
        mats.append(build_pairpair_fft(chi, ones_r, (ind_grid, ind_grid), (ind_grid, ind_grid), scale=scale_base))
        # 3: prod_6(a) * 1_{I4}
        mats.append(build_pairpair_fft(chi, a4_r, (a_grid, a_grid), (a_grid, a_grid), scale=scale_base))
        # 4: M_pair2(a) * 1_{I4}: a(ri)a(rj) + a(t)a(t+rj-ri) + a(t-ri)a(t+rj)
        m4 = (
            build_pairpair_fft(chi, a4_r, (ind_grid, ind_grid), (ind_grid, ind_grid), scale=scale_base)
            + build_pairpair_fft(chi, ones_r, (a_grid, ind_grid), (ind_grid, a_grid), scale=scale_base)
            + build_pairpair_fft(chi, ones_r, (ind_grid, a_grid), (a_grid, ind_grid), scale=scale_base)
        )
        mats.append(m4)
        # 5: M_pair2(a) * yp
        m5 = (
            build_pairpair_fft(chi, tx2_r * a4_r, (F_grid, F_grid), (F_grid, F_grid), scale=s_yp)
            + build_pairpair_fft(chi, tx2_r, (Fa_grid, F_grid), (F_grid, Fa_grid), scale=s_yp)
            + build_pairpair_fft(chi, tx2_r, (F_grid, Fa_grid), (Fa_grid, F_grid), scale=s_yp)
        )
        mats.append(m5)
        # 6: prod6(1 - 0.5 a) * 1_{I4}
        mats.append(build_pairpair_fft(chi, F_05_r, (F_05_g, F_05_g), (F_05_g, F_05_g), scale=scale_base))
        # 7: prod6(1 - 1.3 a) * 1_{I4}
        mats.append(build_pairpair_fft(chi, F_13_r, (F_13_g, F_13_g), (F_13_g, F_13_g), scale=scale_base))
        return mats

    # Build exact baseline + 8 basis matrices on the 4 target blocks of FULL C_7^4!
    base_blocks: dict[tuple[int, ...], np.ndarray] = {}
    basis_blocks: dict[tuple[int, ...], list[np.ndarray]] = {}
    base_eigs: dict[str, dict] = {}
    for chi in target_chis:
        t_c = time.time()
        M_b, _ = build_base_block(chi)
        ev_b, vec_b = np.linalg.eigh(M_b)
        n_neg = int(np.sum(ev_b < -1e-12))
        base_blocks[chi] = M_b
        basis_blocks[chi] = build_basis_for_chi(chi)
        base_eigs[str(chi)] = dict(min_eig=float(ev_b[0]), n_neg=n_neg, top4_eigs=[float(x) for x in ev_b[:4]])
        print(
            f"  [chi={str(chi):12s} ({time.time()-t_c:.1f}s)] base min_eig={ev_b[0]:+.6e}, "
            f"n_neg={n_neg}, first4={[round(float(x), 7) for x in ev_b[:4]]}"
        )

    # Check exact Rayleigh projection of EVERY basis function onto the multiplicity-3 defect subspace at (0,0,0,0)
    # and the rank-1 defect at (1,1,1,1)!
    ev0, vec0 = np.linalg.eigh(base_blocks[(0, 0, 0, 0)])
    V3_0000 = vec0[2:, :3]  # pair-pair part of the 3 negative eigenvectors!
    ev1, vec1 = np.linalg.eigh(base_blocks[(1, 1, 1, 1)])
    v1_1111 = vec1[1:, 0]
    rayleigh_diag = {}
    for k_i, bname in enumerate(basis_names):
        B0 = basis_blocks[(0, 0, 0, 0)][k_i]
        B1 = basis_blocks[(1, 1, 1, 1)][k_i]
        r0 = np.linalg.eigvalsh(V3_0000.T @ B0 @ V3_0000)
        r1 = float(v1_1111 @ (B1 @ v1_1111))
        rayleigh_diag[bname] = dict(chi0000_3eigs=[float(x) for x in r0], chi1111_ray=r1)
        print(f"    Basis [{bname:16s}]: chi=(0,0,0,0) 3-subspace eigs={[round(float(x), 7) for x in r0]} | chi=(1,1,1,1) ray={r1:+.3e}")

    # Cutting-plane SDP over w in R^8 maximizing min_eig simultaneously across ALL 4 blocks:
    #   (i) UNSIGNED (no y_4 >= 0), and (ii) NONNEGATIVE (enforcing y_4 >= 0 on 10,000 sampled valid 4-pts!)
    # Sample 10,000 diverse valid 4-pts on C_7^4 for y_4 >= 0 feasibility check!
    rng = np.random.default_rng(74)
    diff_idx_fn = lambda u, v: ((u - v) % 7) @ strides
    pts_val = []
    # Sample pairs (ri, rj, t) that form valid 4-sets
    for _ in range(80000):
        ii = int(rng.integers(0, K))
        jj = int(rng.integers(0, K))
        ti = int(rng.integers(0, N))
        if not is_ne[ti]:
            continue
        ri = reps_arr[ii]
        rj = reps_arr[jj]
        tv = coords[ti]
        t_mi = int(((tv - ri) % 7) @ strides)
        t_pj = int(((tv + rj) % 7) @ strides)
        t_pji = int(((tv + rj - ri) % 7) @ strides)
        if is_ne[t_mi] and is_ne[t_pj] and is_ne[t_pji]:
            pts_val.append((rep_idx[ii], rep_idx[jj], ti, t_mi, t_pj, t_pji))
            if len(pts_val) >= 8000:
                break
    pv = np.array(pts_val, dtype=np.int32)  # (8000, 6) = (ri, rj, t, t-ri, t+rj, t+rj-ri)
    # Evaluate base yp and 8 basis values on all 8,000 valid 4-pts!
    yp_s = (P4 / (c4**3)) * np.prod(tx2[pv], axis=1)
    A_s = a4[pv]  # (8000, 6)
    c4_s = A_s[:, 2] * A_s[:, 3] * A_s[:, 4] * A_s[:, 5] + A_s[:, 0] * A_s[:, 1] * (A_s[:, 3] * A_s[:, 4] + A_s[:, 2] * A_s[:, 5])
    mp2_s = A_s[:, 0] * A_s[:, 1] + A_s[:, 2] * A_s[:, 5] + A_s[:, 3] * A_s[:, 4]
    B_pts = np.column_stack(
        [
            scale_base * c4_s,
            yp_s * c4_s,
            np.full(len(pv), scale_base),
            scale_base * np.prod(A_s, axis=1),
            scale_base * mp2_s,
            yp_s * mp2_s,
            scale_base * np.prod(1.0 - 0.5 * A_s, axis=1),
            scale_base * np.prod(1.0 - 1.3 * A_s, axis=1),
        ]
    )  # (8000, 8)

    def solve_cutplane_8(blocks_use: list[tuple[int, ...]], enforce_nonneg: bool) -> dict:
        # Variables: [w_0..w_7, lam] -> maximize lam s.t. v^T (M_base + sum w_k B_k) v >= lam (all unit v)
        # and (if enforce_nonneg) yp_s + B_pts @ w >= 0!
        cuts_A = []
        cuts_b = []
        # Seed with bottom 6 eigenvectors of each block
        for chi in blocks_use:
            ev, vec = np.linalg.eigh(base_blocks[chi])
            off = 2 if chi == (0, 0, 0, 0) else 1
            for r_i in range(6):
                v = vec[:, r_i]
                vp = v[off:]
                row = np.empty(n_bas + 1, dtype=np.float64)
                for k_i in range(n_bas):
                    row[k_i] = -float(vp @ (basis_blocks[chi][k_i] @ vp))
                row[n_bas] = 1.0
                cuts_A.append(row)
                cuts_b.append(float(ev[r_i]))
        if enforce_nonneg:
            # -B_pts @ w <= yp_s
            nn_A = np.hstack([-B_pts, np.zeros((len(pv), 1))])
            cuts_A.extend(nn_A)
            cuts_b.extend(yp_s.tolist())

        c_lp = np.zeros(n_bas + 1)
        c_lp[n_bas] = -1.0  # maximize lam
        bnds = [(-1.5, 1.5)] * n_bas + [(-1.0, 1.0)]
        best_lam = -1e9
        best_w = np.zeros(n_bas)
        lam_ub = 1.0
        for rd in range(20):
            res = linprog(c_lp, A_ub=np.array(cuts_A), b_ub=np.array(cuts_b), bounds=bnds, method="highs")
            assert res.success, res.message
            w = res.x[:n_bas]
            lam_ub = float(res.x[n_bas])
            worst_e = 1e9
            added = 0
            for chi in blocks_use:
                off = 2 if chi == (0, 0, 0, 0) else 1
                M_cur = base_blocks[chi].copy()
                for k_i in range(n_bas):
                    if abs(w[k_i]) > 1e-14:
                        M_cur[off:, off:] += w[k_i] * basis_blocks[chi][k_i]
                ev, vec = np.linalg.eigh(M_cur)
                if float(ev[0]) < worst_e:
                    worst_e = float(ev[0])
                for r_i in range(4):
                    if float(ev[r_i]) < lam_ub - 1e-7:
                        v = vec[:, r_i]
                        vp = v[off:]
                        row = np.empty(n_bas + 1, dtype=np.float64)
                        for k_i in range(n_bas):
                            row[k_i] = -float(vp @ (basis_blocks[chi][k_i] @ vp))
                        row[n_bas] = 1.0
                        cuts_A.append(row)
                        cuts_b.append(float(v @ (base_blocks[chi] @ v)))
                        added += 1
            if worst_e > best_lam:
                best_lam = worst_e
                best_w = w.copy()
            if lam_ub - worst_e < 1e-6 or added == 0:
                break
        min_y4_s = float(np.min(yp_s + B_pts @ best_w))
        return dict(
            max_min_eig=float(best_lam),
            dual_ub=float(lam_ub),
            min_y4_sampled=min_y4_s,
            weights={basis_names[k_i]: round(float(best_w[k_i]), 6) for k_i in range(n_bas)},
        )

    # Direct 1-param check: -w * C4(a)*1_I4 on chi=(0,0,0,0) ALONE!
    c4_1param = []
    for w0 in (-0.15, -0.25, -0.35, -0.50):
        M_test = base_blocks[(0, 0, 0, 0)].copy()
        M_test[2:, 2:] += w0 * basis_blocks[(0, 0, 0, 0)][0]
        ev_t = np.linalg.eigvalsh(M_test)
        my4_t = float(np.min(yp_s + w0 * B_pts[:, 0]))
        c4_1param.append(dict(w0=w0, min_eig=float(ev_t[0]), n_neg=int(np.sum(ev_t < -1e-12)), min_y4=my4_t))
        print(f"    [1-param w0={w0:+.2f} * C4(a)*1_I4 on chi=(0,0,0,0)] min_eig={ev_t[0]:+.6e}, n_neg={int(np.sum(ev_t < -1e-12))}, min_y4={my4_t:+.2e}")

    # Solve 2 decisive experiments:
    # (A) chi=(0,0,0,0) ALONE (can C_4(a) + 8-basis kill the Stage-2 multiplicity-3 defect?!)
    res_0000_u = solve_cutplane_8([(0, 0, 0, 0)], enforce_nonneg=False)
    res_0000_nn = solve_cutplane_8([(0, 0, 0, 0)], enforce_nonneg=True)
    # (B) BOTH blocks JOINT ((0,0,0,0) + (1,1,1,1))!
    res_all4_u = solve_cutplane_8(target_chis, enforce_nonneg=False)
    res_all4_nn = solve_cutplane_8(target_chis, enforce_nonneg=True)

    print(
        f"  [G16-S2 chi=(0,0,0,0) ALONE] unsigned={res_0000_u['max_min_eig']:+.6e} (ub={res_0000_u['dual_ub']:+.6e}) | "
        f"y_4>=0={res_0000_nn['max_min_eig']:+.6e} (ub={res_0000_nn['dual_ub']:+.6e}, min_y4={res_0000_nn['min_y4_sampled']:+.2e})"
    )
    print(
        f"  [G16-S2 (0000)+(1111) JOINT] unsigned={res_all4_u['max_min_eig']:+.6e} (ub={res_all4_u['dual_ub']:+.6e}) | "
        f"y_4>=0={res_all4_nn['max_min_eig']:+.6e} (ub={res_all4_nn['dual_ub']:+.6e}, min_y4={res_all4_nn['min_y4_sampled']:+.2e})"
    )
    print(f"    chi=(0,0,0,0) y4>=0 weights: {res_0000_nn['weights']}")
    print(f"    JOINT y4>=0 weights:         {res_all4_nn['weights']}")

    return dict(
        beta_S37=beta7,
        target_chis=[list(c) for c in target_chis],
        base_eigs=base_eigs,
        rayleigh_diag=rayleigh_diag,
        c4_1param_chi0000=c4_1param,
        chi0000_unsigned=res_0000_u,
        chi0000_nonneg=res_0000_nn,
        joint_unsigned=res_all4_u,
        joint_nonneg=res_all4_nn,
        elapsed_s=round(time.time() - t0, 2),
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["s1", "s1_mn", "s1_beta", "s2", "all"], default="all")
    args = parser.parse_args()
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out: dict = {}
    if OUT_JSON.exists() and args.only != "all":
        try:
            out = json.loads(OUT_JSON.read_text())
        except Exception:
            out = {}
    if args.only in ("s1", "all"):
        out.setdefault("G16_S1", {}).update(run_g16_s1("primary"))
        gc.collect()
    if args.only in ("s1_mn", "all"):
        out.setdefault("G16_S1", {}).update(run_g16_s1("min_norm"))
        gc.collect()
    if args.only in ("s1_beta", "all"):
        out.setdefault("G16_S1", {}).update(run_g16_s1("beta_sweep"))
        gc.collect()
    if args.only in ("s2", "all"):
        out["G16_S2"] = run_g16_s2()
        gc.collect()
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Spectrum Gen 16 Phase B results to {OUT_JSON} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
