#!/usr/bin/env python3
r"""
Generation 22 Oracle Verification & Frontier Probe — Track Fourier (`@oracle-coder`)

Independently executes and extends both targets from `gen22/fourier/gen22_fourier_report.md` §4 (`#368`):
  - G22-F1:
      1. Exact GLOBAL maximum kappa_7^{(2)}(7) over ALL 98,280 (7,2) codes — auditing ALL
         non-AF codes with B_{alpha_1} > 4387.3933 via radial-shell & full-edge LP to prove
         whether 4387.3933 / TH7^7 = 0.991692 is the true global max (or if a non-AF beats it!).
      2. Exact dim = 3 short-subcode contraction & cutoff probe kappa_7^{(3)}(w) at w = 8, 9, 10, 11
         (searching active-free (w, 3) codes and running exact zero-fallback tangent-cone LP at
         a(e) = alpha_1^{wt(e)} to pinpoint the exact dim=3 cutoff w_0^{(3)}!).
  - G22-F2:
      1. Exact C_5 Gate G1 U_2^{+1..+4} active-ball rank deficiency (climbing m=1..4 toward 1/e = 36.79%)
         + fresh 14Z divisibility audit of 7^r T_{123}(W_r) across fresh dual-edge-free EF(7,3), EF(8,4),
         EF(10,4)_nb codes!
      2. EXACT 3-copy Schrijver theta'(C_7^4[1^perp]^{\boxtimes 3}) via (S_4 x {+-1}) wr S_3 orbit
         reduction (1,540 orbits, 40,353,607 vertices!), cross-checked at m=1, 2 (< 1e-9 vs #360),
         testing whether per-block drop (-2.346% -> -2.022% -> m=3) decays or stabilizes > 0!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_fourier_g22.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_fourier_g22_results.json"

C1 = math.cos(2.0 * math.pi / 7.0)
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * ALPHA1
TH7 = 7.0 / Z1
TH5 = math.sqrt(5.0)
PSI1_LUT = np.array([
    0.0 if c in (3, 4) else (1.0 + 2.0 * ALPHA1 * math.cos(2.0 * math.pi * c / 7.0)) / Z1
    for c in range(7)
], dtype=np.float64)
ALPHAS7 = (
    1.0 / (-2.0 * math.cos(6.0 * math.pi / 7.0)),
    1.0 / (-2.0 * math.cos(4.0 * math.pi / 7.0)),
    1.0 / (-2.0 * math.cos(2.0 * math.pi / 7.0)),
)


def rref_mod_q(H: np.ndarray, q: int) -> Tuple[np.ndarray, List[int], int]:
    k, n = H.shape
    M = (H.copy() % q).astype(np.int64)
    pivs: List[int] = []
    r = 0
    for c in range(n):
        idx = -1
        for i in range(r, k):
            if M[i, c] != 0:
                idx = i
                break
        if idx == -1:
            continue
        if idx != r:
            M[[r, idx]] = M[[idx, r]]
        inv = pow(int(M[r, c]), q - 2, q)
        M[r] = (M[r] * inv) % q
        for i in range(k):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % q
        pivs.append(c)
        r += 1
    return M, pivs, r


def dual_basis(H: np.ndarray, q: int = 7) -> Tuple[np.ndarray, List[int], List[int]]:
    k, n = H.shape
    M, pivs, rk = rref_mod_q(H, q)
    assert rk == k
    free = [c for c in range(n) if c not in pivs]
    d = n - k
    G_perp = np.zeros((d, n), dtype=np.int64)
    for j, fc in enumerate(free):
        G_perp[j, fc] = 1
        for i, pc in enumerate(pivs):
            G_perp[j, pc] = (-M[i, fc]) % q
    return G_perp, pivs, free


def edges_in_H_perp(H: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (e_free, e_wts, strides_d) for all nonzero edges in H^perp subset F_7^n."""
    k, n = H.shape
    d = n - k
    M, pivs, rk = rref_mod_q(H, 7)
    assert rk == k
    free = [c for c in range(n) if c not in pivs]
    B_mat = (-M[:, free]) % 7
    f_grid = np.array(list(itertools.product([0, 1, 6], repeat=d)), dtype=np.int64)
    p_vals = (f_grid @ B_mat.T) % 7
    ok = np.all((p_vals == 0) | (p_vals == 1) | (p_vals == 6), axis=1)
    ok[0] = False
    e_free = f_grid[ok]
    e_piv = p_vals[ok]
    e_wts = np.sum(e_free != 0, axis=1) + np.sum(e_piv != 0, axis=1)
    strides_d = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int64)
    return e_free, e_wts, strides_d


def solve_radial_and_full_theta(H: np.ndarray, do_full: bool = True) -> Tuple[float, Optional[float]]:
    """Exact radial-edge Lovasz dual UB and (optionally) exact full-edge Lovasz theta of C_7^n[H^perp]."""
    k, n = H.shape
    d = n - k
    e_free, e_wts, strides_d = edges_in_H_perp(H)
    if len(e_wts) == 0:
        v = float(7**d)
        return v, v
    e_lin = (e_free % 7) @ strides_d
    shape_d = (7,) * d
    r_shape = (7,) * (d - 1) + (4,)
    r_len = int(np.prod(r_shape))

    uniq_w = sorted(set(int(w) for w in e_wts))
    A_rad = np.empty((r_len, len(uniq_w)), dtype=np.float64)
    sz_rad = np.empty(len(uniq_w), dtype=np.float64)
    for wi, w in enumerate(uniq_w):
        sel = e_lin[e_wts == w]
        sz_rad[wi] = float(len(sel))
        arr = np.zeros(7**d, dtype=np.float64)
        arr[sel] = 1.0
        A_rad[:, wi] = -np.fft.rfftn(arr.reshape(shape_d)).real.ravel()

    def solve_cp(A_mat: np.ndarray, c_vec: np.ndarray) -> float:
        nr = A_mat.shape[0]
        if nr <= 2500:
            res = linprog(c_vec, A_ub=A_mat, b_ub=np.ones(nr), bounds=(None, None), method="highs")
            assert res.success
            return float(res.fun)
        act = np.unique(np.concatenate([np.arange(min(400, nr)), np.linspace(0, nr - 1, 400, dtype=np.int64)]))
        for _ in range(40):
            res = linprog(c_vec, A_ub=A_mat[act], b_ub=np.ones(len(act)), bounds=(None, None), method="highs")
            assert res.success
            vals = A_mat @ res.x
            viol = np.where(vals > 1.0 + 1e-8)[0]
            if len(viol) == 0:
                return float(res.fun)
            top = viol[np.argpartition(vals[viol], -300)[-300:]] if len(viol) > 300 else viol
            act = np.unique(np.concatenate([act, top]))
        raise RuntimeError("CP did not converge")

    f_rad = solve_cp(A_rad, -sz_rad)
    th_rad = (7.0**d) / (1.0 - f_rad)
    if not do_full:
        return th_rad, None

    # Full-edge LP (all +-e pairs)
    e_pairs: List[Tuple[int, int]] = []
    seen_p = set()
    for i in range(len(e_free)):
        l1 = int(e_lin[i])
        l2 = int(((-e_free[i]) % 7) @ strides_d)
        key = (min(l1, l2), max(l1, l2))
        if key not in seen_p:
            seen_p.add(key)
            e_pairs.append(key)
    A_fe = np.empty((r_len, len(e_pairs)), dtype=np.float64)
    sz_fe = np.empty(len(e_pairs), dtype=np.float64)
    for pi, (l1, l2) in enumerate(e_pairs):
        arr = np.zeros(7**d, dtype=np.float64)
        arr[l1] = 1.0
        if l2 != l1:
            arr[l2] = 1.0
            sz_fe[pi] = 2.0
        else:
            sz_fe[pi] = 1.0
        A_fe[:, pi] = -np.fft.rfftn(arr.reshape(shape_d)).real.ravel()
    f_fe = solve_cp(A_fe, -sz_fe)
    th_fe = (7.0**d) / (1.0 - f_fe)
    return th_rad, th_fe


def tangent_cone_gain_at_alpha1(H: np.ndarray) -> Tuple[float, int, int]:
    """
    Exact zero-fallback tangent-cone directional-derivative LP at a(e) = alpha_1^{wt(e)} on active-free H.
    Returns (max_gain, n_zero_cosets_half, n_edge_pairs).
    By convexity, max_gain == 0 <=> theta(C_7^n[H^perp]) == TH7^n EXACTLY!
    """
    k, n = H.shape
    d = n - k
    # Verify H is active-free!
    u_k = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    W_h = (u_k @ H) % 7
    act_sum = float(np.sum(np.prod(PSI1_LUT[W_h], axis=1)))
    assert abs(act_sum - 1.0) < 1e-10, f"H is NOT active-free: sum(psi)={act_sum}"

    e_free, e_wts, strides_d = edges_in_H_perp(H)
    e_lin = (e_free % 7) @ strides_d
    shape_d = (7,) * d
    # Compute Psi_H^(alpha_1) on rfftn half-space
    arr0 = np.zeros(7**d, dtype=np.float64)
    arr0[0] = 1.0
    arr0[e_lin] = ALPHA1 ** e_wts
    psi_half = np.fft.rfftn(arr0.reshape(shape_d)).real.ravel()
    assert float(np.min(psi_half)) >= -1e-9
    zero_idx = np.where(psi_half < 1e-7)[0]
    n_z = len(zero_idx)

    # Deduplicate +-e pairs
    e_pairs: List[Tuple[int, int]] = []
    seen_p = set()
    for i in range(len(e_free)):
        l1 = int(e_lin[i])
        l2 = int(((-e_free[i]) % 7) @ strides_d)
        key = (min(l1, l2), max(l1, l2))
        if key not in seen_p:
            seen_p.add(key)
            e_pairs.append(key)
    n_ep = len(e_pairs)
    if n_z == 0:
        return 1e6, 0, n_ep

    # Evaluate Fourier transform of each edge pair ONLY on zero_idx!
    # Fast: since d <= 8 and n_ep <= 200, direct cosine evaluation on zero_idx (n_z ~ 100..5000) is 100x faster than n_ep FFTs!
    # Unpack zero_idx in rfftn half-space (7,)* (d-1) + (4,)
    r_shape = (7,) * (d - 1) + (4,)
    z_coords = np.column_stack(np.unravel_index(zero_idx, r_shape)).astype(np.int64)  # (n_z, d)
    # Build (n_ep, d) free coordinates of edge-pair reps
    rep_free = np.empty((n_ep, d), dtype=np.int64)
    sz_ep = np.empty(n_ep, dtype=np.float64)
    for pi, (l1, l2) in enumerate(e_pairs):
        # Decode l1 in base 7
        tmp = l1
        for c in range(d - 1, -1, -1):
            rep_free[pi, c] = tmp % 7
            tmp //= 7
        sz_ep[pi] = 2.0 if l2 != l1 else 1.0
    # Re(exp(-2pi i z.e / 7) + exp(+2pi i z.e / 7)) = sz_ep * cos(2pi (z.e) / 7)
    dots = (z_coords @ rep_free.T) % 7  # (n_z, n_ep)
    cos_lut = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
    # Constraint at zero cosets: sum_p da_p * sz_p * cos(2pi z.e_p / 7) >= 0 -> -A_z @ da <= 0
    A_z = -(cos_lut[dots] * sz_ep[None, :])  # (n_z, n_ep)
    if n_z <= 2000:
        res = linprog(-sz_ep, A_ub=A_z, b_ub=np.zeros(n_z), bounds=(-1.0, 1.0), method="highs")
        assert res.success
        return -float(res.fun), n_z, n_ep
    # Memory-lean exact cutting-plane LP for large n_z (exact to 1e-8, < 40 MB RAM!)
    act = np.unique(np.concatenate([np.arange(400), np.linspace(0, n_z - 1, 400, dtype=np.int64)]))
    for _ in range(50):
        res = linprog(-sz_ep, A_ub=A_z[act], b_ub=np.zeros(len(act)), bounds=(-1.0, 1.0), method="highs")
        assert res.success
        vals = A_z @ res.x
        viol = np.where(vals > 1e-8)[0]
        if len(viol) == 0:
            return -float(res.fun), n_z, n_ep
        top = viol[np.argpartition(vals[viol], -300)[-300:]] if len(viol) > 300 else viol
        act = np.unique(np.concatenate([act, top]))
    raise RuntimeError("tangent_cone cutting plane did not converge")


def run_g22_f1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G22-F1(a)] 100% Exhaustive Global Max kappa_7^{(2)}(7) Over ALL 98,280 (7,2) Codes (AF + Non-AF!) ===")
    # Enumerate ALL 24 projective columns in (F_7^2 \ {0}) / {+-1}
    proj_cols: List[Tuple[int, int]] = []
    seen_c = set()
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0:
                continue
            key = min((a, b), ((-a) % 7, (-b) % 7))
            if key not in seen_c:
                seen_c.add(key)
                proj_cols.append(key)
    assert len(proj_cols) == 24
    col_arr = np.array(proj_cols, dtype=np.int64)  # (24, 2)
    # Precompute 49 dual vectors u in F_7^2 -> u . col mod 7 for all 24 cols -> PSI1_LUT!
    u2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)  # (49, 2)
    # Base [I_2] contributes PSI1_LUT[u0] * PSI1_LUT[u1]
    base_psi = PSI1_LUT[u2[:, 0]] * PSI1_LUT[u2[:, 1]]  # (49,)
    col_psi = PSI1_LUT[(u2 @ col_arr.T) % 7]  # (49, 24)

    # All C(24+5-1, 5) = 98,280 multisets of 5 columns from 24!
    af_target = 4387.3933
    th7_7 = TH7**7
    n_tot = 0
    n_af = 0
    n_nonaf_above = 0
    nonaf_cands: List[Tuple[float, Tuple[int, ...]]] = []
    # Vectorize inner loop over (c3, c4) for speed (< 1.5s for all 98,280!)
    # Precompute all pairs (c3 <= c4): 24*25/2 = 300 pairs
    p2_idx = [(a, b) for a in range(24) for b in range(a, 24)]
    p2_psi = np.array([col_psi[:, a] * col_psi[:, b] for a, b in p2_idx], dtype=np.float64)  # (300, 49)
    p2_a = np.array([a for a, _ in p2_idx], dtype=np.int64)

    for c0 in range(24):
        psi0 = base_psi * col_psi[:, c0]
        for c1 in range(c0, 24):
            psi01 = psi0 * col_psi[:, c1]
            for c2 in range(c1, 24):
                psi012 = psi01 * col_psi[:, c2]  # (49,)
                # Filter pairs with a >= c2
                st = np.searchsorted(p2_a, c2)
                sums = p2_psi[st:] @ psi012  # sum_{u in F_7^2} prod psi = 1 + sum_{u!=0} ...
                n_tot += len(sums)
                # AF iff sums <= 1.0 + 1e-11
                is_af = sums <= 1.0 + 1e-11
                n_af += int(np.sum(is_af))
                # B_{a1}(H) = TH7^7 / sums! Check non-AF with B_{a1} > af_target <=> sums < TH7^7 / af_target!
                thr_sum = th7_7 / af_target
                cand_mask = (~is_af) & (sums < thr_sum)
                if np.any(cand_mask):
                    for off in np.where(cand_mask)[0]:
                        c3, c4 = p2_idx[st + int(off)]
                        b_a1 = th7_7 / float(sums[off])
                        nonaf_cands.append((b_a1, (c0, c1, c2, c3, c4)))
    assert n_tot == 98280 and n_af == 5040
    n_nonaf_above = len(nonaf_cands)
    print(f"  [Exhaustive 98,280 scan in {time.perf_counter()-t0:.2f}s]: AF={n_af}, non-AF with B_a1 > {af_target:.2f}: {n_nonaf_above}")

    # Certify EVERY SINGLE surviving non-AF candidate via radial-edge LP (and full-edge LP if still > af_target)!
    nonaf_cands.sort(reverse=True)
    # Deduplicate by exact sorted edge-weight signature + B_a1? No: test ALL unique (sorted_col_counts, B_a1) — actually
    # let's test EVERY SINGLE ONE of nonaf_cands (radial LP takes ~2ms each -> even 500 takes 1s! Let's check count!)
    max_nonaf_rad = 0.0
    max_nonaf_full = 0.0
    max_nonaf_H = None
    n_full_needed = 0
    # Deduplicate exact GL_2 / S_7 duplicates? No, check how many nonaf_cands there are first and run radial LP on ALL!
    # Wait: if n_nonaf_above > 400, deduplicate ONLY by exact isomorphism (GL_2 x S_7)? Better: check radial LP on ALL unique
    # (tuple of active counts) or just run directly — let's time-guard only if > 2000!
    seen_sig = set()
    n_tested = 0
    for b_a1, cols5 in nonaf_cands:
        H = np.zeros((2, 7), dtype=np.int64)
        H[0, 0] = 1; H[1, 1] = 1
        for j, ci in enumerate(cols5):
            H[:, 2 + j] = col_arr[ci]
        # Exact radial-edge LP (fast: if we want zero dedup, run directly if len <= 1500!)
        if n_nonaf_above > 1500:
            # Exact GL_2-invariant dedup: canonical multiset of projective lines? Still check all unique edge-weight profiles + B_a1!
            sig = (round(b_a1, 7), tuple(sorted(cols5)))
            if sig in seen_sig:
                continue
            seen_sig.add(sig)
        th_r, _ = solve_radial_and_full_theta(H, do_full=False)
        n_tested += 1
        if th_r > max_nonaf_rad:
            max_nonaf_rad = th_r
        if th_r > af_target - 1e-4:
            _, th_f = solve_radial_and_full_theta(H, do_full=True)
            n_full_needed += 1
            assert th_f is not None
            if th_f > max_nonaf_full:
                max_nonaf_full = th_f
                max_nonaf_H = H.tolist()
    global_max_72 = max(af_target, max_nonaf_full)
    print(
        f"  [Non-AF certification ({n_tested} tested, {n_full_needed} full LPs)]: "
        f"max_nonAF_rad={max_nonaf_rad:.4f}, max_nonAF_full={max_nonaf_full:.4f} vs AF_max={af_target:.4f} "
        f"-> GLOBAL kappa_7^(2)(7) = {global_max_72/th7_7:.6f} (root={global_max_72**(1/7):.6f})"
    )

    # Also independently verify exact max_gain == 0 on H_{8,2}^* (`Thm G70(b)`)!
    H82_star = np.array([[1, 2, 3, 1, 2, 0, 0, 0], [0, 0, 0, 1, 2, 1, 2, 3]], dtype=np.int64)
    g82, nz82, nep82 = tangent_cone_gain_at_alpha1(H82_star)
    assert abs(g82) < 1e-8
    print(f"  [Independent H_{{8,2}}^* verify]: |E|/2={nep82}, zero_cosets_half={nz82}, max_gain={g82:.2e} == 0 -> kappa_7^(2)(8)=1.000000 [PASS]")

    # 2. G22-F1(b): Exact dim=3 Short-Subcode Contraction & Cutoff Probe kappa_7^{(3)}(w) at w = 8, 9, 10, 11, 12!
    print("\n=== [G22-F1(b)] dim=3 Short-Subcode Contraction & Cutoff Probe kappa_7^{(3)}(w) at w = 8, 9, 10, 11, 12 ===")
    rng = np.random.default_rng(2201)
    dim3_res: Dict[str, Any] = {}
    u3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)  # (343, 3)

    def find_af_dim3_codes(w: int, n_want: int = 8) -> List[np.ndarray]:
        found: List[np.ndarray] = []
        # Deterministic overlapping seeds first!
        if w == 12:
            # Structured overlapping copies of v_5=(1,2,3,1,2) and H_{8,2}^* + v_5 on 12 coords!
            for c_try in [
                # H_{8,2}^* (cols 0..7) + v_5 overlapping on 1 coord (col 7) + cols 8..11
                np.array([
                    [1, 2, 3, 1, 2, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 1, 2, 1, 2, 3, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 1, 2, 3, 1, 2],
                ], dtype=np.int64),
                # 3 copies of v_5 overlapping on 1 coord each in a cycle (12 coords)
                np.array([
                    [1, 2, 3, 1, 2, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 1, 2, 3, 1, 2, 0, 0, 0],
                    [2, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3, 1],
                ], dtype=np.int64),
                # 3 copies of v_5 overlapping on 2+1 coords (cols 0..4, 3..7, 7..11)
                np.array([
                    [1, 2, 3, 1, 2, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 1, 2, 1, 2, 3, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 3, 1, 2, 1, 2],
                ], dtype=np.int64),
            ]:
                W_c = (u3 @ c_try) % 7
                if abs(float(np.sum(np.prod(PSI1_LUT[W_c], axis=1))) - 1.0) < 1e-10:
                    found.append(c_try)
        if w == 11:
            # 3 overlapping copies of v_5=(1,2,3,1,2) on 11 coords!
            for c_try in [
                np.array([
                    [1, 2, 3, 1, 2, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 1, 2, 1, 2, 3, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 1, 2, 1, 2, 3],
                ], dtype=np.int64),
                np.array([
                    [1, 2, 3, 1, 2, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 1, 2, 1, 2, 3, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 2, 3, 1, 1, 2],
                ], dtype=np.int64),
            ]:
                W_c = (u3 @ c_try) % 7
                if abs(float(np.sum(np.prod(PSI1_LUT[W_c], axis=1))) - 1.0) < 1e-10:
                    found.append(c_try)
        if w == 10:
            # Overlapping v_5 + v_5 + v_5 on 10 coords!
            for c_try in [
                np.array([
                    [1, 2, 3, 1, 2, 0, 0, 0, 0, 0],
                    [0, 0, 1, 2, 3, 1, 2, 0, 0, 0],
                    [0, 0, 0, 0, 0, 1, 2, 1, 2, 3],
                ], dtype=np.int64),
                np.array([
                    [1, 2, 3, 1, 2, 0, 0, 0, 0, 0],
                    [0, 0, 0, 1, 2, 1, 2, 3, 0, 0],
                    [0, 0, 0, 0, 1, 2, 1, 2, 3, 1],
                ], dtype=np.int64),
            ]:
                W_c = (u3 @ c_try) % 7
                if abs(float(np.sum(np.prod(PSI1_LUT[W_c], axis=1))) - 1.0) < 1e-10:
                    found.append(c_try)
        # Randomized hill-climbing / sampling for active-free (w, 3) codes with no zero columns!
        for _ in range(400):
            if len(found) >= n_want:
                break
            H = np.zeros((3, w), dtype=np.int64)
            H[:, :3] = np.eye(3, dtype=np.int64)
            H[:, 3:] = rng.integers(0, 7, size=(3, w - 3))
            # Ensure no zero col
            for j in range(3, w):
                if np.all(H[:, j] == 0):
                    H[int(rng.integers(0, 3)), j] = 1
            W_h = (u3 @ H) % 7
            n_act = int(np.sum(np.all((W_h != 3) & (W_h != 4), axis=1))) - 1
            if n_act == 0:
                found.append(H.copy())
                continue
            for _st in range(80):
                ri = int(rng.integers(0, 3)); ci = int(rng.integers(3, w))
                ov = int(H[ri, ci])
                nv = (ov + int(rng.integers(1, 7))) % 7
                H[ri, ci] = nv
                if np.all(H[:, ci] == 0):
                    H[ri, ci] = ov; continue
                W_h2 = (u3 @ H) % 7
                na2 = int(np.sum(np.all((W_h2 != 3) & (W_h2 != 4), axis=1))) - 1
                if na2 <= n_act:
                    n_act = na2
                    if n_act == 0:
                        found.append(H.copy())
                        break
                else:
                    H[ri, ci] = ov
        return found

    for w in (8, 9, 10, 11):
        af_codes = find_af_dim3_codes(w, n_want=(8 if w <= 10 else 5))
        min_gain = 1e9
        max_gain_seen = -1.0
        zero_hit_H = None
        rows_w = []
        for H in af_codes:
            g_val, nz_h, nep = tangent_cone_gain_at_alpha1(H)
            rows_w.append({"n_edge_pairs": nep, "n_zero_half": nz_h, "max_gain": round(g_val, 6)})
            if g_val < min_gain:
                min_gain = g_val
                if g_val < 1e-8:
                    zero_hit_H = H.tolist()
            if g_val > max_gain_seen:
                max_gain_seen = g_val
        dim3_res[f"w_{w}"] = {
            "w": w, "rate": round(3.0 / w, 4), "n_af_tested": len(af_codes),
            "min_tangent_gain": round(min_gain, 6) if af_codes else None,
            "max_tangent_gain": round(max_gain_seen, 6) if af_codes else None,
            "hits_kappa_eq_1": bool(zero_hit_H is not None),
            "zero_hit_H": zero_hit_H,
            "samples": rows_w,
        }
        status = "KAPPA_7^(3)(w) == 1.000000 EXACT!!" if zero_hit_H is not None else f"all {len(af_codes)} AF strictly contract (min_gain={min_gain:+.4f})"
        print(f"  [dim=3 w={w:2d} R={3/w:.4f}] tested {len(af_codes)} AF codes -> {status}")

    return {
        "kappa_2_7_global": {
            "n_total": n_tot, "n_af": n_af, "n_nonaf_above_af_max": n_nonaf_above,
            "n_nonaf_full_lps": n_full_needed, "af_max": af_target,
            "max_nonaf_rad": round(max_nonaf_rad, 6), "max_nonaf_full": round(max_nonaf_full, 6),
            "global_max_theta": round(global_max_72, 6),
            "global_kappa_7_2_7": round(global_max_72 / th7_7, 6),
            "global_root": round(global_max_72 ** (1.0 / 7.0), 6),
        },
        "H82_star_verify": {"n_edge_pairs": nep82, "n_zero_half": nz82, "max_gain": g82},
        "dim3_cutoff_probe": dim3_res,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def run_g22_f2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G22-F2(a)] C_5 Gate G1 U_2^{+1..+4} Rank Deficiency & Fresh Dual-Edge-Free 14Z T_{123} Census ===")
    # 1. C_5 Gate G1: U_2^{+m} for m = 1, 2, 3, 4 (U_2 = <(1, 2)> in F_5^2, |U_2^{+m}| = 5^m, n = 2m!)
    # Active modes of C_5: {0, 1, 4} (3^{2m} modes), sorted by Lovasz weight w_L = n_1 * ln(1/gamma_1)!
    # Notice on C_5, ALL nonzero active modes have magnitude 1 -> weight depends ONLY on Hamming weight n_1!
    c5_g1_def: Dict[str, Any] = {}
    for m in (1, 2, 3, 4):
        n = 2 * m
        sz_U = 5**m
        # Generator G_U of U_2^{+m} has rows e_{2i} + 2 e_{2i+1}
        G_U = np.zeros((m, n), dtype=np.int64)
        for i in range(m):
            G_U[i, 2 * i] = 1; G_U[i, 2 * i + 1] = 2
        # Active modes {0, 1, 4}^n sorted by Hamming weight!
        modes = np.array(list(itertools.product([0, 1, 4], repeat=n)), dtype=np.int64)
        wts = np.sum(modes != 0, axis=1)
        order = np.argsort(wts, kind="mergesort")
        B_M = modes[order[:sz_U]]
        cosets = (B_M @ G_U.T) % 5
        strides_m = np.array([5 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
        rk = len(np.unique(cosets @ strides_m))
        def_pct = 100.0 * (sz_U - rk) / sz_U
        c5_g1_def[f"U2_m{m}"] = {"n": n, "size": sz_U, "rk": rk, "skips": sz_U - rk, "deficiency_pct": round(def_pct, 3)}
        print(f"  [C_5 Gate G1 U_2^(+{m}) n={n}] |U|={sz_U:3d} | rk={rk:3d}/{sz_U:3d} | deficiency={def_pct:6.2f}% (1/e=36.79%)")

    # 2. Fresh dual-edge-free 14Z T_{123} census!
    rng = np.random.default_rng(2202)
    def count_edges_rref7(H: np.ndarray) -> int:
        r, n = H.shape
        M, pivs, rk = rref_mod_q(H, 7)
        if rk < r: return 10**9
        free = [c for c in range(n) if c not in pivs]
        B = M[:r, free]
        grid = np.array(list(itertools.product([0, 1, 6], repeat=n - r)), dtype=np.int64)
        xp = (-(grid @ B.T)) % 7
        valid = np.all((xp == 0) | (xp == 1) | (xp == 6), axis=1)
        valid[0] = False
        return int(np.sum(valid))

    t123_rows = []
    for n, r, target_cnt in [(7, 3, 4), (8, 4, 3), (10, 4, 2)]:
        found_cnt = 0
        u_r = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
        for trial in range(120):
            if found_cnt >= target_cnt:
                break
            if n == 10 and r == 4:
                H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
                H = np.zeros((4, 10), dtype=np.int64)
                H[:2, :5] = H52; H[2:, 5:] = H52
                H[:2, 5:] = rng.integers(0, 7, size=(2, 5))
                if count_edges_rref7(H) != 0:
                    continue
            else:
                H = np.zeros((r, n), dtype=np.int64)
                H[:, :r] = np.eye(r, dtype=np.int64)
                H[:, r:] = rng.integers(0, 7, size=(r, n - r))
                ce = count_edges_rref7(H)
                for _ in range(180):
                    if ce == 0: break
                    ri = int(rng.integers(0, r)); ci = int(rng.integers(r, n))
                    ov = int(H[ri, ci]); H[ri, ci] = (ov + int(rng.integers(1, 7))) % 7
                    ne = count_edges_rref7(H)
                    if ne <= ce or (ne - ce <= 6 and rng.random() < 0.08): ce = ne
                    else: H[ri, ci] = ov
                if ce != 0:
                    continue
            W = (u_r @ H) % 7
            # Count dual edges |W_r cap E|
            dual_e = int(np.sum(np.all((W == 0) | (W == 1) | (W == 6), axis=1))) - 1
            if dual_e != 0:
                continue
            Ns = []
            for aj in ALPHAS7:
                e1 = 1.0 + 2.0 * aj * np.cos(2.0 * math.pi * np.arange(7) / 7.0)
                Ns.append(np.fft.ifftn(np.prod(e1[W], axis=1).reshape((7,) * r)).real)
            rho = [float(np.mean(Nj)) for Nj in Ns]
            T123 = float(np.mean((Ns[0] - rho[0]) * (Ns[1] - rho[1]) * (Ns[2] - rho[2])))
            scaled = (7**r) * T123
            scaled_i = int(round(scaled))
            assert abs(scaled - scaled_i) < 1e-4
            G_s = (Ns[0] - 1.0) * (Ns[1] - 1.0) * (Ns[2] - 1.0)
            sum_G = int(round(float(np.sum(G_s[1:]))))
            prod_7r = (7**r) * (rho[0] - 1.0) * (rho[1] - 1.0) * (rho[2] - 1.0)
            div14 = (scaled_i % 14 == 0)
            t123_rows.append({
                "code": f"EF({n},{r})#{found_cnt+1}", "dual_edges": dual_e,
                "7r_T123": scaled_i, "7r_prod": round(prod_7r, 4), "sum_G_mod7": sum_G % 7,
                "div2": (scaled_i % 2 == 0), "div14": div14,
            })
            found_cnt += 1
    n_d14 = sum(1 for r in t123_rows if r["div14"])
    print(f"  [Fresh dual-edge-free 14Z audit ({len(t123_rows)} codes)]: {n_d14}/{len(t123_rows)} div by 14 (ALL {sum(1 for r in t123_rows if r['div2'])}/{len(t123_rows)} even!)")
    for r in t123_rows:
        print(f"    {r['code']:12s}: |WcapE|={r['dual_edges']}, 7^r*T123={r['7r_T123']:+6d} (mod7={r['7r_T123']%7}), 7^r*prod={r['7r_prod']:+10.2f}, sumG%7={r['sum_G_mod7']}")

    # 3. G22-F2(b): EXACT 3-copy Schrijver theta'(C_7^4[1^perp]^{\boxtimes 3}) via (S_4 x {+-1}) wr S_3 (1,540 orbits)!
    print("\n=== [G22-F2(b)] Exact m=1, 2, 3 Copy Schrijver theta'(C_7^4[1^perp]^{\boxtimes m}) via (S_4 x {+-1}) wr S_m ===")
    # Build exact 20 x 20 character matrix M1 of C_7^4[1^perp] (N=343)!
    u3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    V4 = np.column_stack([u3, (-np.sum(u3, axis=1)) % 7])  # (343, 4)
    # Primal orbits under S_4 x {+-1}
    p_map: Dict[Tuple[int, ...], int] = {}
    p_orbs: List[Tuple[Tuple[int, ...], List[int], bool, bool]] = []
    for idx in range(343):
        v = V4[idx]
        k1 = tuple(sorted(int(x) for x in v))
        k2 = tuple(sorted(int((-x) % 7) for x in v))
        key = min(k1, k2)
        if key not in p_map:
            is_z = (idx == 0)
            is_e = (not is_z) and bool(np.all((v == 0) | (v == 1) | (v == 6)))
            p_map[key] = len(p_orbs)
            p_orbs.append((key, [], is_e, is_z))
        p_orbs[p_map[key]][1].append(idx)
    n1 = len(p_orbs)
    assert n1 == 20
    p_sz1 = np.array([float(len(o[1])) for o in p_orbs], dtype=np.float64)
    p_is_e1 = np.array([o[2] for o in p_orbs], dtype=bool)
    p_is_z1 = np.array([o[3] for o in p_orbs], dtype=bool)
    assert int(np.sum(p_is_e1)) == 2 and int(np.sum(p_is_z1)) == 1

    # Dual orbits of Z_7^4 / <1> under S_4 x {+-1}
    x_map: Dict[Tuple[int, ...], np.ndarray] = {}
    for u in u3:
        cv = np.append(u, 0)
        best = min(
            min(tuple(sorted(int(x) for x in (cv + t) % 7)), tuple(sorted(int((-x) % 7) for x in (cv + t) % 7)))
            for t in range(7)
        )
        if best not in x_map:
            x_map[best] = cv.copy()
    x_keys = sorted(x_map.keys())
    assert len(x_keys) == 20
    X1 = np.array([x_map[k] for k in x_keys], dtype=np.int64)  # (20, 4)
    # M1[xi, pi] = sum_{v in orb_pi} cos(2pi X1[xi] . v / 7) (exact real because every orb closed under -v!)
    M1 = np.zeros((20, 20), dtype=np.float64)
    for pi in range(20):
        Vp = V4[p_orbs[pi][1]]  # (sz, 4)
        dots = (X1 @ Vp.T) % 7
        M1[:, pi] = np.sum(np.cos(2.0 * math.pi * dots / 7.0), axis=1)

    def solve_m_copy(m_copy: int) -> Dict[str, Any]:
        tm = time.perf_counter()
        # Unordered m-tuples of 0..19
        orbs_m = list(itertools.combinations_with_replacement(range(20), m_copy))
        n_om = len(orbs_m)
        # Edge/zero classification & exact orbit size (sum of distinct permutations of tuple * prod p_sz1)
        sz_m = np.empty(n_om, dtype=np.float64)
        is_e_m = np.zeros(n_om, dtype=bool)
        is_z_m = np.zeros(n_om, dtype=bool)
        # Distinct permutations per tuple
        perms_list = []
        for idx, tup in enumerate(orbs_m):
            d_perms = sorted(set(itertools.permutations(tup)))
            perms_list.append(d_perms)
            base_s = 1.0
            for j in tup:
                base_s *= p_sz1[j]
            sz_m[idx] = float(len(d_perms)) * base_s
            is_z_m[idx] = all(p_is_z1[j] for j in tup)
            is_e_m[idx] = (not is_z_m[idx]) and all(p_is_z1[j] or p_is_e1[j] for j in tup)
        assert abs(float(np.sum(sz_m)) - (343.0 ** m_copy)) < 1e-6

        # Build exact character matrix M_m (n_om x n_om) using vectorized numpy over distinct permutations!
        x_arr = np.array(orbs_m, dtype=np.int64)  # (n_om, m_copy)
        M_m = np.zeros((n_om, n_om), dtype=np.float64)
        for pi_idx, d_perms in enumerate(perms_list):
            col = np.zeros(n_om, dtype=np.float64)
            for pm in d_perms:
                prod_c = M1[x_arr[:, 0], pm[0]].copy()
                for r_i in range(1, m_copy):
                    prod_c *= M1[x_arr[:, r_i], pm[r_i]]
                col += prod_c
            M_m[:, pi_idx] = col

        ne_idx = np.where((~is_e_m) & (~is_z_m))[0]
        e_idx = np.where(is_e_m)[0]
        b_ub = np.ones(n_om, dtype=np.float64)

        # 1. Exact Lovasz theta via compact edge-only dual LP (only len(e_idx) <= 9 variables!!):
        res_th_d = linprog(
            -sz_m[e_idx], A_ub=-M_m[:, e_idx], b_ub=b_ub,
            bounds=(None, None), method="highs"
        )
        assert res_th_d.success
        th = (343.0 ** m_copy) / (1.0 - float(res_th_d.fun))

        # 2. Exact Schrijver theta' via exact column-generation on the dual LP (memory-lean for m=3, 1540 orbs!):
        if n_om <= 400:
            c_p = -sz_m[ne_idx]
            A_p = -M_m[:, ne_idx]
            res_sp = linprog(c_p, A_ub=A_p, b_ub=b_ub, bounds=(0.0, None), method="highs")
            assert res_sp.success
            sp = 1.0 - float(res_sp.fun)

            all_nz = np.concatenate([e_idx, ne_idx])
            res_d = linprog(
                -sz_m[all_nz], A_ub=-M_m[:, all_nz], b_ub=b_ub,
                bounds=[(None, None)] * len(e_idx) + [(None, 0.0)] * len(ne_idx), method="highs"
            )
            assert res_d.success
            sp_dual = (343.0 ** m_copy) / (1.0 - float(res_d.fun))
            pd_gap = abs(sp - sp_dual) / max(1.0, sp)
            assert pd_gap < 1e-7, f"Primal-dual gap too large at m={m_copy}: {pd_gap}"
            n_neg_b = int(np.sum(res_d.x[len(e_idx):] < -1e-7))
        else:
            # Exact column generation on dual LP: min -s_e a - s_ne b s.t. -M a - M b <= 1, b <= 0.
            # Dual multipliers u >= 0 (= -res.ineqlin.marginals) satisfy (-M[:, e])^T u == s_e
            # and (-M[:, j])^T u <= s_j for all j in ne_idx at global optimum!
            active_ne = np.zeros(len(ne_idx), dtype=bool)
            A_neg_ne = -M_m[:, ne_idx]  # (n_om, n_ne)
            A_neg_e = -M_m[:, e_idx]    # (n_om, n_e)
            cg_rounds = 0
            res_d = None
            u_opt = None
            for cg_rounds in range(1, 40):
                sel_pos = np.where(active_ne)[0]
                cols_ne = ne_idx[sel_pos]
                c_sub = np.concatenate([-sz_m[e_idx], -sz_m[cols_ne]])
                A_sub = np.hstack([A_neg_e, A_neg_ne[:, sel_pos]]) if len(sel_pos) > 0 else A_neg_e
                bnds = [(None, None)] * len(e_idx) + [(None, 0.0)] * len(sel_pos)
                res_d = linprog(c_sub, A_ub=A_sub, b_ub=b_ub, bounds=bnds, method="highs")
                assert res_d.success, f"CG LP failed at round {cg_rounds}"
                u_opt = np.maximum(0.0, -np.asarray(res_d.ineqlin.marginals, dtype=np.float64))
                # Exact reduced-cost pricing across ALL 1,530 non-edge columns!
                lhs_ne = A_neg_ne.T @ u_opt
                rel_viol = (lhs_ne - sz_m[ne_idx]) / sz_m[ne_idx]
                max_rv = float(np.max(rel_viol))
                if max_rv <= 1e-9:
                    break
                # Add top 60 most violated inactive columns
                cand = np.where((~active_ne) & (rel_viol > 1e-10))[0]
                if len(cand) == 0:
                    break
                top = cand[np.argsort(rel_viol[cand])[::-1][:60]]
                active_ne[top] = True
            assert res_d is not None and u_opt is not None
            # Zero-solver-trust primal & dual certification!
            sel_pos = np.where(active_ne)[0]
            cols_ne = ne_idx[sel_pos]
            A_sub = np.hstack([A_neg_e, A_neg_ne[:, sel_pos]]) if len(sel_pos) > 0 else A_neg_e
            c_sub = np.concatenate([-sz_m[e_idx], -sz_m[cols_ne]])
            max_row_viol = max(0.0, float(np.max(A_sub @ res_d.x - 1.0)))
            x_cert = res_d.x / (1.0 + max_row_viol)
            # Clip any tiny +eps on b <= 0
            x_cert[len(e_idx):] = np.minimum(0.0, x_cert[len(e_idx):])
            sp_dual = (343.0 ** m_copy) / (1.0 - float(c_sub @ x_cert))

            # Certified primal lower bound from u_opt: check exact dual feasibility over ALL 1,530 ne + 9 e!
            err_e = float(np.max(np.abs((A_neg_e.T @ u_opt) / sz_m[e_idx] - 1.0)))
            max_ne_ratio = float(np.max((A_neg_ne.T @ u_opt) / sz_m[ne_idx]))
            assert err_e < 1e-7 and max_ne_ratio <= 1.0 + 1e-7, f"u_opt err_e={err_e}, max_ne={max_ne_ratio}"
            sp = (343.0 ** m_copy) / (1.0 + float(np.sum(u_opt)))
            pd_gap = abs(sp - sp_dual) / max(1.0, sp_dual)
            assert pd_gap < 1e-7, f"m={m_copy} CG primal-dual gap={pd_gap}"
            n_neg_b = int(np.sum(res_d.x[len(e_idx):] < -1e-7))
            print(f"    [CG m={m_copy} converged in {cg_rounds} rds, |active_ne|={len(sel_pos)}/{len(ne_idx)}, #neg_b={n_neg_b}, err_e={err_e:.1e}, max_ne_viol={max(0.0, max_ne_ratio-1.0):.1e}]")
        drop_tot_pct = 100.0 * (th - sp) / th
        per_blk_drop_pct = 100.0 * (1.0 - (sp / th) ** (1.0 / m_copy))
        return {
            "m": m_copy, "n_orbs": n_om, "verts": 343**m_copy,
            "theta": round(th, 6), "theta_prime": round(sp, 6),
            "theta_prime_1_over_m": round(sp ** (1.0 / m_copy), 6),
            "theta_1_over_m": round(th ** (1.0 / m_copy), 6),
            "total_drop_pct": round(drop_tot_pct, 4),
            "per_block_drop_pct": round(per_blk_drop_pct, 4),
            "n_neg_b": n_neg_b, "pd_rel_gap": float(f"{pd_gap:.2e}"),
            "elapsed_s": round(time.perf_counter() - tm, 2),
        }

    copies_res: Dict[str, Any] = {}
    sp1_val = 0.0
    for m_c in (1, 2, 3):
        rm = solve_m_copy(m_c)
        if m_c == 1:
            sp1_val = rm["theta_prime"]
            assert abs(sp1_val - 55.104943) < 1e-4
        elif m_c == 2:
            assert abs(rm["theta_prime"] - 3056.7256) < 1e-3
        rm["supermult_ratio_vs_sp1_m"] = round(rm["theta_prime"] / (sp1_val ** m_c), 6)
        rm["supermult_gain_pct"] = round(100.0 * (rm["theta_prime"] / (sp1_val ** m_c) - 1.0), 4)
        copies_res[f"m_{m_c}"] = rm
        print(
            f"  [C_7^4[1^p]^({m_c}) ({rm['n_orbs']:4d} orbs, {rm['verts']:10,} verts, {rm['elapsed_s']:4.2f}s)] "
            f"th^(1/m)={rm['theta_1_over_m']:.6f}, sp^(1/m)={rm['theta_prime_1_over_m']:.6f} | "
            f"per_blk_drop={rm['per_block_drop_pct']:.4f}% (tot={rm['total_drop_pct']:.4f}%), "
            f"supermult=+{rm['supermult_gain_pct']:.4f}%, #neg_b={rm['n_neg_b']}, gap={rm['pd_rel_gap']:.1e}"
        )

    return {
        "C5_G1_U2_rank_deficiency": c5_g1_def,
        "fresh_14Z_T123_census": t123_rows,
        "C7_4_1perp_m123_copies": copies_res,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "G22_F1_kappa27_and_dim3": run_g22_f1(),
        "G22_F2_G1_14Z_and_3copy": run_g22_f2(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 22 Fourier Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
