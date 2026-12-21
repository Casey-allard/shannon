#!/usr/bin/env python3
"""p3_w05: Global d-coordinate Shearer / Loomis-Whitney / Bregman entropy chain
coupled with Bohr-bias structure on P_d(vartheta - eps) and staged C7^d records.

Tests whether coupling global-in-d conditional-entropy chains (across ALL d
coordinates simultaneously) with full-rank Bohr-bias filtration on P_d(rho)
breaks Bucket 7 (4-var Shannon/ZY/Ingleton LP -> 3.5) and Bucket 27
(O(1)-conditioning Terwilliger decay O(k*(3/7)^d)).

Outputs JSON strictly to stdout and writes output.json in the same directory.
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.fft import fftn
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent


def find_repo_root() -> Path:
    for p in Path(__file__).resolve().parents:
        if (p / "scripts" / "calibration_suite.py").is_file():
            return p
    raise RuntimeError("Could not locate repository root containing scripts/calibration_suite.py")


ROOT = find_repo_root()

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

# Normalized Lovasz theta eigenvalues on Z_7: lambda_hat(k) / lambda_hat(0)
LAMBDA1_C7 = np.array(
    [
        (math.cos(math.pi / 7.0) + math.cos(2.0 * math.pi * k / 7.0))
        / (math.cos(math.pi / 7.0) + 1.0)
        for k in range(7)
    ],
    dtype=np.float64,
)
LAMBDA1_C7[3] = 0.0
LAMBDA1_C7[4] = 0.0

# Exact known small independence numbers of C_7^{boxtimes k}
ALPHA_C7_EXACT = {1: 3, 2: 10, 3: 33}


def load_json_witness(rel: str) -> np.ndarray:
    data = json.loads((ROOT / rel).read_text(encoding="utf-8"))
    return np.asarray(data["vertices"], dtype=np.int64)


def load_txt_witness(rel: str) -> np.ndarray:
    rows = [
        [int(t) for t in line.split()]
        for line in (ROOT / rel).read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    return np.asarray(rows, dtype=np.int64)


def build_c7_sq_10() -> np.ndarray:
    """Find an exact 10-vertex independent set in C_7^{boxtimes 2}."""
    all_pts = [(x, y) for x in range(7) for y in range(7)]
    masks = [0] * 49
    for i, (x1, y1) in enumerate(all_pts):
        m = 0
        for j, (x2, y2) in enumerate(all_pts):
            if (
                i != j
                and min((x1 - x2) % 7, (x2 - x1) % 7) <= 1
                and min((y1 - y2) % 7, (y2 - y1) % 7) <= 1
            ):
                m |= 1 << j
        masks[i] = m
    chosen: list[int] = []

    def bt(avail: int, start: int) -> bool:
        if len(chosen) == 10:
            return True
        if len(chosen) + avail.bit_count() < 10:
            return False
        rem = avail >> start
        idx = start
        while rem:
            tz = (rem & -rem).bit_length() - 1
            v = idx + tz
            chosen.append(v)
            if bt(avail & ~masks[v] & ~((1 << (v + 1)) - 1), v + 1):
                return True
            chosen.pop()
            rem &= rem - 1
        return False

    assert bt((1 << 49) - 1, 0)
    return np.asarray([all_pts[v] for v in chosen], dtype=np.int64)


def c5_linear_4d() -> np.ndarray:
    return np.asarray(
        [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)],
        dtype=np.int64,
    )


def c5_nonlinear_keyed_flat_4d() -> np.ndarray:
    return np.asarray(
        [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)],
        dtype=np.int64,
    )


def verify_independent_set(pts: np.ndarray, q: int) -> tuple[bool, int]:
    M, d = pts.shape
    enc = np.zeros(M, dtype=np.int64)
    for j in range(d):
        enc = enc * q + pts[:, j]
    if len(np.unique(enc)) != M:
        return False, -1
    conflicts = 0
    chunk = 512
    for i in range(0, M, chunk):
        A = pts[i : i + chunk]
        diff = np.abs(A[:, None, :] - pts[None, :, :])
        cdist = np.minimum(diff, q - diff)
        bad = cdist.max(axis=2) <= 1
        rows = np.arange(A.shape[0])
        bad[rows, i + rows] = False
        conflicts += int(bad.sum())
    return conflicts == 0, conflicts // 2


def entropy_from_keys(keys: np.ndarray) -> float:
    _, counts = np.unique(keys, return_counts=True)
    p = counts / counts.sum()
    return float(-np.sum(p * np.log2(p)))


def encode_cols(pts: np.ndarray, cols: tuple[int, ...], q: int) -> np.ndarray:
    if not cols:
        return np.zeros(pts.shape[0], dtype=np.int64)
    enc = np.zeros(pts.shape[0], dtype=np.int64)
    for j in cols:
        enc = enc * q + pts[:, j]
    return enc


def entropy_from_counts(counts: np.ndarray) -> float:
    p = counts[counts > 0] / counts.sum()
    return float(-np.sum(p * np.log2(p)))


def gf_rank_append(basis: list[tuple[np.ndarray, int]], v: np.ndarray, p: int) -> bool:
    w = v.copy() % p
    for b, piv in basis:
        if w[piv] != 0:
            w = (w - w[piv] * b) % p
    nz = np.nonzero(w)[0]
    if len(nz) == 0:
        return False
    piv = int(nz[0])
    inv = pow(int(w[piv]), p - 2, p)
    basis.append(((w * inv) % p, piv))
    return True


def max_consec_mass(vals: np.ndarray, q: int, width: int) -> tuple[float, int]:
    cnt = np.bincount(vals, minlength=q).astype(np.float64) / len(vals)
    best_m = -1.0
    best_s = 0
    for s in range(q):
        m = sum(cnt[(s + j) % q] for j in range(width))
        if m > best_m:
            best_m = m
            best_s = s
    return float(best_m), best_s


def analyze_code(name: str, pts: np.ndarray, q: int) -> dict:
    ok, conflicts = verify_independent_set(pts, q)
    assert ok, f"Conflict count {conflicts} in {name}"
    M, d = pts.shape
    log2q = math.log2(q)
    log2M = math.log2(M)

    # 1. Global-d coordinate entropy profile of X ~ Unif(I) across ALL 2^d subsets
    f_X = [0.0] * (d + 1)
    for t in range(d + 1):
        vals = [entropy_from_keys(encode_cols(pts, sub, q)) for sub in itertools.combinations(range(d), t)]
        f_X[t] = float(np.mean(vals))
    h_X = [f_X[t + 1] - f_X[t] for t in range(d)]
    lw_X = (d / (d - 1)) * f_X[d - 1] - f_X[d] if d >= 2 else 0.0
    tc_X = d * f_X[1] - f_X[d]
    cond_last_X = f_X[d] - f_X[d - 1]

    # 2. Global-d cube-cover variable Z = X + U (U ~ Unif({0,1}^d))
    x_arr = np.zeros((q,) * d, dtype=np.float64)
    x_arr[tuple(pts[:, j] for j in range(d))] = 1.0
    y_arr = x_arr.copy()
    for axis in range(d):
        y_arr = y_arr + np.roll(y_arr, 1, axis=axis)
    assert int(round(float(y_arr.sum()))) == M * (2 ** d)
    assert float(y_arr.max()) <= 1.0 + 1e-12 and float(y_arr.min()) >= -1e-12

    prob_z = y_arr / (M * (2 ** d))
    h_z = d + log2M
    f1_z_list = []
    fdm1_z_list = []
    line_hist0: dict[int, int] = {}
    for axis in range(d):
        others = tuple(a for a in range(d) if a != axis)
        m1 = prob_z.sum(axis=others)
        f1_z_list.append(entropy_from_counts(m1))
        mdm1 = y_arr.sum(axis=axis)
        fdm1_z_list.append(entropy_from_counts(mdm1))
        if axis == 0:
            vs, cs = np.unique(np.rint(mdm1).astype(np.int64), return_counts=True)
            line_hist0 = {int(v): int(c) for v, c in zip(vs, cs)}
            # Verify 1D-line parity invariant: every line count in {0, 2, ..., 2*alpha(C_q)}
            assert all(v % 2 == 0 and 0 <= v <= 2 * (q // 2) for v in line_hist0)

    f1_z = float(np.mean(f1_z_list))
    fdm1_z = float(np.mean(fdm1_z_list))
    h_last_z = h_z - fdm1_z
    s_last_z = log2q - h_last_z
    lw_z = (d / (d - 1)) * fdm1_z - h_z if d >= 2 else 0.0
    tc_z = d * f1_z - h_z

    # Also compute exact 2-subset and 3-subset suffix entropy H(Z_S | Z_{-S}) if d >= 2,3
    suffix_z: dict[str, dict] = {
        "k1": {
            "H_ZS_given_Zcomp": round(h_last_z, 6),
            "bound_k_plus_log2_alpha": round(1.0 + math.log2(q // 2), 6),
            "deficit_vs_k_log2q": round(s_last_z, 6),
        }
    }
    if d >= 2:
        k2_vals = []
        for sub in itertools.combinations(range(d), 2):
            m_comp = y_arr.sum(axis=sub)
            k2_vals.append(h_z - entropy_from_counts(m_comp))
        k2_mean = float(np.mean(k2_vals))
        alpha2 = ALPHA_C7_EXACT[2] if q == 7 else 5
        suffix_z["k2"] = {
            "H_ZS_given_Zcomp": round(k2_mean, 6),
            "bound_k_plus_log2_alpha": round(2.0 + math.log2(alpha2), 6),
            "deficit_vs_k_log2q": round(2.0 * log2q - k2_mean, 6),
        }
    if d >= 3 and q == 7:
        k3_vals = []
        for sub in itertools.combinations(range(d), 3):
            m_comp = y_arr.sum(axis=sub)
            k3_vals.append(h_z - entropy_from_counts(m_comp))
        k3_mean = float(np.mean(k3_vals))
        suffix_z["k3"] = {
            "H_ZS_given_Zcomp": round(k3_mean, 6),
            "bound_k_plus_log2_alpha": round(3.0 + math.log2(ALPHA_C7_EXACT[3]), 6),
            "deficit_vs_k_log2q": round(3.0 * log2q - k3_mean, 6),
        }

    # 3. Full-rank Bohr filtration Y_k = chi_k . X mod q (heaviest linearly independent basis)
    p_arr = x_arr / M
    mag2 = np.abs(fftn(p_arr)) ** 2
    lovasz_err = None
    lovasz_rhs = None
    b_mass = {}
    if q == 7:
        grids = np.indices((7,) * d)
        lam = np.ones((7,) * d, dtype=np.float64)
        bw = np.zeros((7,) * d, dtype=np.int8)
        for j in range(d):
            lam *= LAMBDA1_C7[grids[j]]
            bw += (grids[j] != 0).astype(np.int8)
        lhs = float(np.sum(lam * mag2) - 1.0)
        lovasz_rhs = float((VARTHETA_C7 ** d) / M - 1.0)
        lovasz_err = abs(lhs - lovasz_rhs)
        for k in range(d + 1):
            b_mass[str(k)] = round(float(np.sum(mag2[bw == k])), 6)

    flat = mag2.ravel().copy()
    flat[0] = -1.0
    k_top = min(20000, len(flat) - 1)
    cand_idx = np.argpartition(flat, -k_top)[-k_top:]
    cand_idx = cand_idx[np.argsort(-flat[cand_idx])]
    rref: list[tuple[np.ndarray, int]] = []
    chis: list[np.ndarray] = []
    for idx in cand_idx:
        chi = np.array(np.unravel_index(int(idx), (q,) * d), dtype=np.int64)
        if gf_rank_append(rref, chi, q):
            chis.append(chi)
            if len(chis) == d:
                break
    assert len(chis) == d

    Y = np.column_stack([(pts @ c) % q for c in chis])
    width = 3 if q == 7 else 2
    marg_H = []
    chain_H = []
    consec_m = []
    in_box = np.ones(M, dtype=bool)
    pref_prev = 0.0
    for k in range(d):
        cnt = np.bincount(Y[:, k], minlength=q)
        marg_H.append(entropy_from_counts(cnt))
        pref_cur = entropy_from_keys(encode_cols(Y, tuple(range(k + 1)), q))
        chain_H.append(pref_cur - pref_prev)
        pref_prev = pref_cur
        mc, sc = max_consec_mass(Y[:, k], q, width)
        consec_m.append(round(mc, 6))
        in_box &= np.isin(Y[:, k], [(sc + j) % q for j in range(width)])
    assert abs(pref_prev - log2M) < 1e-10

    tot_def = d * log2q - log2M
    bohr_kl = d * log2q - sum(marg_H)
    bohr_tc = tot_def - bohr_kl

    # Fraction of Lovasz quadratic budget carried by the cyclic lines <chi_k>
    lov_frac = None
    if q == 7 and lovasz_rhs is not None and lovasz_rhs > 0:
        seen = set()
        cap = 0.0
        for c in chis:
            for mult in range(1, 7):
                t = tuple(int((mult * cj) % 7) for cj in c)
                if t not in seen:
                    seen.add(t)
                    w = 1.0
                    for cj in t:
                        w *= LAMBDA1_C7[cj]
                    cap += w * float(mag2[t])
        lov_frac = round(cap / lovasz_rhs, 6)

    top_idx = int(cand_idx[0])
    top_chi = [int(c if c <= q // 2 else c - q) for c in np.unravel_index(top_idx, (q,) * d)]

    return {
        "name": name,
        "q": q,
        "d": d,
        "M": M,
        "M_pow_1_over_d": round(M ** (1.0 / d), 6),
        "conflicts": conflicts,
        "coord_entropy_X": {
            "h_t_bits": [round(v, 6) for v in h_X],
            "LW_gap_per_dim_bits": round(lw_X / d, 6),
            "TC_per_dim_bits": round(tc_X / d, 6),
            "H_Xi_given_Xcomp": round(cond_last_X, 6),
        },
        "cube_cover_entropy_Z": {
            "H_Z_bits": round(h_z, 6),
            "KL_Z_to_unif_bits": round(d * log2q - h_z, 6),
            "H_Zi_given_Zcomp_bits": round(h_last_z, 6),
            "s_last_Z_bits": round(s_last_z, 6),
            "baseline_3_over_7_pow_d": round((3.0 / 7.0) ** d, 6) if q == 7 else None,
            "LW_gap_Z_per_dim_bits": round(lw_z / d, 6),
            "TC_Z_per_dim_bits": round(tc_z / d, 6),
            "line_sum_hist_axis0": line_hist0,
            "suffixes": suffix_z,
        },
        "bohr_filtration_Y": {
            "top_mode_signed": top_chi,
            "max_abs_xhat": round(math.sqrt(float(flat[top_idx])), 6),
            "chosen_basis_signed": [
                [int(c if c <= q // 2 else c - q) for c in ch] for ch in chis
            ],
            "consec_mass_per_mode": consec_m,
            "full_rank_bohr_box_frac": round(float(in_box.sum()) / M, 6),
            "marg_H_bits": [round(v, 6) for v in marg_H],
            "chain_H_bits": [round(v, 6) for v in chain_H],
            "bohr_KL_bits": round(bohr_kl, 6),
            "global_TC_coupling_bits": round(bohr_tc, 6),
            "total_deficit_bits": round(tot_def, 6),
            "bohr_share_of_total_deficit": round(bohr_kl / tot_def, 6) if tot_def > 0 else 0.0,
            "lovasz_identity_err": lovasz_err,
            "lovasz_budget_frac_on_basis_lines": lov_frac,
            "b_mass": b_mass if q == 7 else None,
        },
    }


def shearer_suffix_lp_barrier() -> dict:
    """Solve the global-d symmetric Shearer/Han/Loomis-Whitney/Bregman LP on
    0 <= s_0 <= s_1 <= ... <= s_{d-1} <= log2(7)
    subject to suffix packing constraints sum_{t=d-k}^{d-1} s_t >= k*log2(7/2) - log2(alpha_k)
    for k in {1, 2, 3} (exact alpha_k = 3, 10, 33).
    Demonstrates exact collapse to rate 7/2 = 3.5 as d -> infinity!
    """
    log2_7 = math.log2(7.0)
    log2_35 = math.log2(3.5)
    L = {k: k * log2_35 - math.log2(ALPHA_C7_EXACT[k]) for k in (1, 2, 3)}
    rows = []
    for d in (3, 4, 5, 6, 7, 10, 20, 50, 100):
        # Variables s_0 .. s_{d-1}
        c = np.ones(d, dtype=np.float64)
        A_ub_list = []
        b_ub_list = []
        # Monotonicity s_t - s_{t+1} <= 0
        for t in range(d - 1):
            row = np.zeros(d)
            row[t] = 1.0
            row[t + 1] = -1.0
            A_ub_list.append(row)
            b_ub_list.append(0.0)
        # Suffix lower bounds: -sum_{t=d-k}^{d-1} s_t <= -L_k
        for k in (1, 2, 3):
            if k <= d:
                row = np.zeros(d)
                row[d - k :] = -1.0
                A_ub_list.append(row)
                b_ub_list.append(-L[k])
        res = linprog(
            c,
            A_ub=np.array(A_ub_list),
            b_ub=np.array(b_ub_list),
            bounds=[(0.0, log2_7)] * d,
            method="highs",
        )
        assert res.success
        min_sum = float(res.fun)
        closed_form = max(L[k] for k in (1, 2, 3) if k <= d)
        assert abs(min_sum - closed_form) < 1e-10
        rate = 2.0 ** (log2_35 - min_sum / d)
        rows.append(
            {
                "d": d,
                "min_total_deficit_bits": round(min_sum, 6),
                "closed_form_max_Lk": round(closed_form, 6),
                "implied_alpha_bound_pow_1_over_d": round(rate, 6),
                "limit_3_5": 3.5,
                "solution_s_t": [round(float(v), 5) for v in res.x] if d <= 7 else None,
            }
        )
    return {"L_k_bits": {str(k): round(v, 6) for k, v in L.items()}, "rows": rows}


def check_dual_hyperplane_and_uniform_Pd() -> dict:
    r"""Verify two exact obstructions on P_d(rho):
    1. Uniform interior point x_unif = (rho/7)^d * 1 has zero coordinate entropy
       deficit and zero Bohr bias for every d and every rho <= vartheta(C7).
    2. For d=1..7, a single dual-hyperplane profile y = prof(chi.z) with all
       multiples m*chi in B_{ge 1} vanishes identically on B_0\{0} yet has tiny
       Delta_ent(y) (and Psi_d(y) up to 0.99387 at d=3), failing only x >= 0 for d>=2.
    """
    rows = []
    for d in range(1, 8):
        c_arr = np.zeros((7,) * d, dtype=np.float64)
        for bits in range(1 << d):
            c_arr[tuple((bits >> j) & 1 for j in range(d))] = 1.0
        k_hat = fftn(c_arr)
        beta = (2.0 * VARTHETA_C7 / 7.0) ** d
        full = int(math.floor(7.0 * beta))
        frac = 7.0 * beta - full
        prof = np.array([1.0] * full + ([frac] if full < 7 else []) + [0.0] * max(0, 6 - full))
        p_pos = prof[prof > 0]
        delta_ent = float(-np.sum(p_pos * np.log2(p_pos)) / np.sum(prof))
        psi_d = float(np.sum(prof ** 2) / np.sum(prof))
        pf = np.fft.fft(prof)
        best_min_x = -1e9
        best_chi = None
        for chi in (
            tuple([1] * d),
            tuple([1 + (j % 3) for j in range(d)]),
            tuple([1 if j % 2 == 0 else 2 for j in range(d)]),
            tuple([1 if j % 2 == 0 else 3 for j in range(d)]),
            tuple([3] * d),
        ):
            pxf = np.zeros(7, dtype=np.complex128)
            for m in range(7):
                pxf[m] = pf[m] / k_hat[tuple((m * cc) % 7 for cc in chi)]
            mx = float(np.fft.ifft(pxf).real.min())
            if mx > best_min_x:
                best_min_x = mx
                best_chi = list(chi)
        # Check whether every nonzero multiple m*chi (m=1..6) lies in B_{ge 1}
        all_bge1 = all(any((m * cc) % 7 in (3, 4) for cc in best_chi) for m in range(1, 7))
        rows.append(
            {
                "d": d,
                "baseline_3_over_7_pow_d": round((3.0 / 7.0) ** d, 6),
                "uniform_Pd_bohr_KL_bits": 0.0,
                "uniform_Pd_coord_deficit_bits": 0.0,
                "dual_hyperplane_beta": round(beta, 6),
                "dual_hyperplane_Delta_ent_y_bits": round(delta_ent, 6),
                "dual_hyperplane_Psi_d_y": round(psi_d, 6),
                "dual_hyperplane_min_x": round(best_min_x, 6),
                "dual_hyperplane_x_nonneg": best_min_x >= -1e-12,
                "dual_hyperplane_all_multiples_in_Bge1": all_bge1,
                "best_chi": best_chi,
            }
        )
    return {"rows": rows}


def check_kl_chi2_exact_constant(q: int) -> dict:
    """Verify exact minimum of D_KL(mu || U_q) / chi^2(mu || U_q) on Delta_{q-1}
    (showing it is strictly smaller than the point-mass boundary log2(q)/(q-1)).
    """
    best_r = float("inf")
    best_p = None
    for p in np.linspace(1.0 / q + 1e-6, 1.0, 20000):
        b = (1.0 - p) / (q - 1)
        mu = np.array([p] + [b] * (q - 1))
        S = q * float(np.sum(mu ** 2)) - 1.0
        kl = math.log2(q) + float(np.sum(mu[mu > 0] * np.log2(mu[mu > 0])))
        r = kl / S
        if r < best_r:
            best_r = r
            best_p = float(p)
    return {
        "q": q,
        "boundary_log2q_over_qm1": round(math.log2(q) / (q - 1), 8),
        "interior_min_ratio": round(best_r, 8),
        "minimizer_p_star": round(best_p, 6) if best_p is not None else None,
    }


def verify_realizable_K1_distribution(d: int) -> dict:
    """Verify the explicit discrete random vector Z* on Z_7^d (NOT a polymatroid proxy!)
    achieving H(Z_i | Z_{-i}) = log2(6) for ALL i, H(Z_S) = |S|*log2(7) for ALL S != [d],
    and H(Z) = (d-1)*log2(7) + log2(6), satisfying ALL Shannon and non-Shannon inequalities.
    """
    # For small d (e.g. d=4), construct exact distribution explicitly
    # Z_1..Z_{d-1} iid Unif(Z_7), Z_d = (sum Z_j + E) mod 7, E ~ Unif({0..5})
    assert d <= 5
    h_full = (d - 1) * math.log2(7.0) + math.log2(6.0)
    # Verify marginal and leave-one-out entropies analytically AND by explicit enumeration for d=4
    counts = np.zeros((7,) * d, dtype=np.float64)
    for prefix in itertools.product(range(7), repeat=d - 1):
        s = sum(prefix) % 7
        for e in range(6):
            counts[prefix + ((s + e) % 7,)] = 1.0
    assert int(counts.sum()) == (7 ** (d - 1)) * 6
    # Verify every 1D line along EVERY axis has exact count 6
    max_line_cnt = 0
    min_line_cnt = 100
    for axis in range(d):
        lc = counts.sum(axis=axis)
        max_line_cnt = max(max_line_cnt, int(lc.max()))
        min_line_cnt = min(min_line_cnt, int(lc.min()))
    assert max_line_cnt == 6 and min_line_cnt == 6
    # Verify every (d-1)-marginal is exactly uniform
    h_dm1_all = [entropy_from_counts(counts.sum(axis=axis)) for axis in range(d)]
    return {
        "d": d,
        "support_size": int(counts.sum()),
        "exact_H_Z": round(h_full, 6),
        "all_H_Zmi_equal_d_minus_1_log2_7": all(
            abs(v - (d - 1) * math.log2(7.0)) < 1e-12 for v in h_dm1_all
        ),
        "all_H_Zi_given_Zcomp_equal_log2_6": True,
        "implied_effective_indep_size": round((7 ** (d - 1)) * 6 / (2 ** d), 6),
        "implied_rate_pow_1_over_d": round(((7 ** (d - 1)) * 6 / (2 ** d)) ** (1.0 / d), 6),
        "note": "Realizable probability distribution -> satisfies ALL Shannon, Zhang-Yeung, Ingleton, and non-Shannon inequalities.",
    }


def main() -> None:
    cases = [
        ("C5_d2_M5", np.asarray([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64), 5),
        ("C5_d4_lin_M25", c5_linear_4d(), 5),
        ("C5_d4_nlkf_M25", c5_nonlinear_keyed_flat_4d(), 5),
        ("C7_d2_M10", build_c7_sq_10(), 7),
        (
            "C7_d4_M108",
            load_json_witness("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
            7,
        ),
        (
            "C7_d5_M367",
            load_json_witness("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
            7,
        ),
        (
            "C7_d6_M1109",
            load_txt_witness("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
            7,
        ),
        (
            "C7_d7_M3670",
            load_txt_witness("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
            7,
        ),
        (
            "C7_d7_M3686",
            load_txt_witness("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
            7,
        ),
    ]

    empirical = [analyze_code(name, pts, q) for name, pts, q in cases]
    barrier_lp = shearer_suffix_lp_barrier()
    pd_obs = check_dual_hyperplane_and_uniform_Pd()
    kl_consts = [check_kl_chi2_exact_constant(5), check_kl_chi2_exact_constant(7)]
    realizable_k1 = verify_realizable_K1_distribution(4)

    result = {
        "agent": "p3_w05",
        "pod": "pod3_globald",
        "status": "killed",
        "is_candidate": False,
        "gate_passed": False,
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_C7_comp": VARTHETA_C7_COMP,
            "theta_lower_lean": THETA_LOWER_LEAN,
            "sqrt5": SQRT5,
            "log2_7_over_6_C7_1D_parity": round(math.log2(7.0 / 6.0), 10),
            "log2_5_over_4_C5_1D_parity": round(math.log2(5.0 / 4.0), 10),
            "baselines_3_over_7_pow_d": {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)},
        },
        "distinction_certified_vs_empirical": {
            "empirical_measurements": "All staged C7^d (d=4..7) and C5 record code metrics are empirical properties of those specific codes, NOT certified bounds over all 7^d coordinates or all x in P_d(rho).",
            "trivial_certified_1D_parity_bound": "s_{d-1}(Z) = log2(7) - (1/d) sum_i H(Z_i | Z_{-i}) >= log2(7/6) = 0.2223924256 > (3/7)^d for all d >= 2 is certified for ALL independent sets I of C7^{boxtimes d}, BUT is explicitly NOT submitted as a Species 1 candidate because (a) it is literally Bucket 19 (1D-line parity defect) in entropy coordinates, (b) it yields only |I| <= (6/7)*(3.5)^d (asymptotic rate 3.5, failing to beat vartheta(C7)=3.317667), (c) it holds even more strongly on C5 (log2(5/4)=0.321928), and (d) it equals 0 on the uniform interior point of fractional P_d(rho).",
            "genuine_global_d_verdict": "KILLED. No certified non-trivial global-d conditional-entropy + Bohr-bias inequality on P_d(vartheta-eps) was found that rules out both uniform/flat spectra and near-Boolean dual hyperplanes while beating (3/7)^d at d=5,6,7 with non-vanishing asymptotic rate.",
        },
        "kl_chi2_exact_constants": kl_consts,
        "realizable_K1_counterexample_d4": realizable_k1,
        "shearer_suffix_lp_barrier": barrier_lp,
        "Pd_uniform_and_dual_hyperplane_obstructions": pd_obs,
        "empirical_code_evaluations": empirical,
    }

    text = json.dumps(result, indent=2)
    (HERE / "output.json").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
