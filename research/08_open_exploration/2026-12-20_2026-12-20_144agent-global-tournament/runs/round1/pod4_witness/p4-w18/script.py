#!/usr/bin/env python3
"""p4-w18 standalone Fourier / Bohr diagnostics for d=4,5,6 record codes.

Reads the three copied witness inputs next to this file, first runs an exact
zero-conflict verifier (Python big-int coordinate bitmasks, cross-checked by a
direct pairwise test), then computes the full unnormalized DFT on Z_7^d and a
suite of Parseval / heavy-mode / coset / rank / entropy / L4 diagnostics.

Deterministic; stdlib + numpy only. Prints one JSON object to stdout.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""

import hashlib
import itertools
import json
import math
import platform
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RECORDS = [
    (4, "seed_d4_108.txt"),
    (5, "seed_d5_367.txt"),
    (6, "seed_d6_1109.txt"),
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_coords(path, d):
    """Parse whitespace-separated coordinates, skipping blank/# lines."""
    rows = []
    parsed_lines = 0
    bad_length = 0
    out_of_range_entries = 0
    out_of_range_rows = 0
    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parsed_lines += 1
            parts = line.split()
            if len(parts) != d:
                bad_length += 1
                continue
            row = tuple(int(t) for t in parts)
            rows.append(row)
            oor = any(v < 0 or v > 6 for v in row)
            if oor:
                out_of_range_rows += 1
                out_of_range_entries += sum(1 for v in row if v < 0 or v > 6)
    return {
        "rows": rows,
        "parsed_lines": parsed_lines,
        "bad_length_lines": bad_length,
        "out_of_range_rows": out_of_range_rows,
        "out_of_range_entries": out_of_range_entries,
    }


def verify_exact(rows, d):
    """Exact zero-conflict verification.

    Bitmask method: for coordinate j and value a, B[j][a] is the big-int mask
    of vertices having coordinate a.  For vertex u the mask
        AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])
    consists exactly of vertices v with all (v_j-u_j) mod 7 in {-1,0,1}.
    Removing u leaves conflicts incident to u; summing and halving gives the
    number of conflicting unordered pairs.
    """
    parsed = len(rows)
    unique_rows = []
    seen = set()
    duplicates = 0
    for r in rows:
        if r in seen:
            duplicates += 1
        else:
            seen.add(r)
            unique_rows.append(r)
    unique = len(unique_rows)
    M = unique

    # big-int bitmask verifier (on unique rows, valid coordinates)
    B = [[0] * 7 for _ in range(d)]
    for i, row in enumerate(unique_rows):
        bit = 1 << i
        for j, v in enumerate(row):
            B[j][v] |= bit
    allbits = (1 << M) - 1
    incident_total = 0
    for i, row in enumerate(unique_rows):
        mask = allbits
        for j, v in enumerate(row):
            mask &= B[j][(v - 1) % 7] | B[j][v] | B[j][(v + 1) % 7]
        mask &= ~(1 << i)
        incident_total += mask.bit_count()
    conflicts_bitmask = incident_total // 2

    # independent direct pairwise verifier via numpy broadcasting
    P = np.asarray(unique_rows, dtype=np.int16)
    diff = (P[:, None, :] - P[None, :, :]) % 7
    forbidden = np.isin(diff, [0, 1, 6]).all(axis=2)
    np.fill_diagonal(forbidden, False)
    conflicts_pairwise = int(forbidden.sum() // 2)

    n_rows = len(rows)
    ok = (
        duplicates == 0
        and conflicts_bitmask == 0
        and conflicts_pairwise == 0
        and conflicts_bitmask == conflicts_pairwise
    )
    rate = M ** (1.0 / d)
    return {
        "parsed_lines": parsed,
        "parsed_rows": n_rows,
        "unique_count": unique,
        "duplicate_count": duplicates,
        "conflicting_pairs_bitmask": int(conflicts_bitmask),
        "conflicting_pairs_direct_pairwise": int(conflicts_pairwise),
        "methods_agree": bool(conflicts_bitmask == conflicts_pairwise),
        "M": int(M),
        "rate_M_pow_inv_d": float(rate),
        "pass": bool(ok),
    }


def rank_f7(rows):
    """Exact rank over F_7 of a list of integer vectors (Gaussian elimination)."""
    basis = {}
    for row in rows:
        v = [int(x) % 7 for x in row]
        while any(v):
            p = next(i for i, x in enumerate(v) if x)
            if p not in basis:
                inv = pow(v[p], -1, 7)
                basis[p] = [(x * inv) % 7 for x in v]
                break
            f = v[p]
            b = basis[p]
            v = [(x - f * y) % 7 for x, y in zip(v, b)]
    return len(basis)


def canonical_direction(k):
    """Projective direction over F_7: normalize first nonzero coordinate to 1."""
    for v in k:
        if v % 7:
            inv = pow(int(v) % 7, -1, 7)
            return tuple((int(x) * inv) % 7 for x in k)
    return None


def affine_rank_f7(rows):
    if not rows:
        return 0
    base = rows[0]
    diffs = [tuple((int(x) - int(y)) % 7 for x, y in zip(r, base)) for r in rows[1:]]
    return rank_f7(diffs)


def mode_set_stats(idx, K, hw, a2, S2, nonDCmass, d):
    idx = np.asarray(idx, dtype=np.int64)
    if idx.size == 0:
        return {
            "count": 0,
            "nonzero_count": 0,
            "projective_directions": 0,
            "f7_rank": 0,
            "f7_rank_over_d": 0.0,
            "affine_f7_rank": 0,
            "parseval_mass": 0.0,
            "parseval_share_total": 0.0,
            "parseval_share_nonDC_denom": 0.0,
        }
    rows = [tuple(int(v) for v in K[i]) for i in idx]
    nz = idx[hw[idx] > 0]
    dirs = {canonical_direction(K[i]) for i in nz}
    dirs.discard(None)
    rk = rank_f7(rows)
    ark = affine_rank_f7(rows)
    mass = float(a2[idx].sum())
    return {
        "count": int(idx.size),
        "nonzero_count": int(nz.size),
        "projective_directions": int(len(dirs)),
        "f7_rank": int(rk),
        "f7_rank_over_d": float(rk / d),
        "affine_f7_rank": int(ark),
        "parseval_mass": mass,
        "parseval_share_total": float(mass / S2),
        "parseval_share_nonDC_denom": float(mass / nonDCmass),
    }


def analyze_record(d, fname):
    path = HERE / fname
    loaded = load_coords(path, d)
    rows = loaded["rows"]
    ver = verify_exact(rows, d)
    ver.update(
        {
            "filename": fname,
            "sha256": sha256_file(path),
            "bad_length_lines": loaded["bad_length_lines"],
            "out_of_range_rows": loaded["out_of_range_rows"],
            "out_of_range_entries": loaded["out_of_range_entries"],
        }
    )
    # use unique coordinates (all rows when duplicate_count == 0)
    unique_rows = list(dict.fromkeys(rows))
    M = len(unique_rows)
    N = 7 ** d

    grid = np.zeros((7,) * d, dtype=np.float64)
    for row in unique_rows:
        grid[row] = 1.0
    F = np.fft.fftn(grid)  # sum_v grid[v] exp(-2*pi*i k.v/7)
    xhat = np.conj(F)  # requested convention: sum_v exp(+2*pi*i k.v/7)
    assert abs(complex(xhat[(0,) * d]) - M) < 1e-8 * max(1, M)

    a = np.abs(xhat).ravel()
    a2 = a * a
    K = np.indices((7,) * d).reshape(d, -1).T.astype(np.int64)
    mp = K.copy()
    mp[mp > 3] -= 7  # signed representative in {-3,-2,-1,0,1,2,3}
    absc = np.abs(mp)
    hw = (K != 0).sum(axis=1)
    nzmask = hw > 0
    nzidx = np.where(nzmask)[0]

    S2_ld = np.sum(a2, dtype=np.longdouble)
    S2 = float(S2_ld)
    rhs_ld = np.longdouble(N) * np.longdouble(M)
    S2_fsum = math.fsum(a2.tolist())
    S4_ld = np.sum(a2.astype(np.longdouble) * a2.astype(np.longdouble))
    DC2 = float(M * M)
    nonDCmass = S2 - DC2

    # ---- direct-DFT cross-check on the 8 largest nonzero modes ----
    P = np.asarray(unique_rows, dtype=np.int64)
    peak_idx = int(nzidx[int(np.argmax(a[nzidx]))])
    peak = float(a[peak_idx])
    order = np.argsort(-a, kind="stable")
    top_direct = [int(i) for i in order if hw[i] > 0][:8]
    max_direct_err = 0.0
    for i in top_direct:
        k = K[i]
        direct = np.exp(2j * np.pi * (P @ k) / 7.0).sum()
        max_direct_err = max(max_direct_err, float(abs(direct - xhat.ravel()[i])))

    # ---- DC ----
    dc_complex = complex(xhat[(0,) * d])
    dc_imag = float(dc_complex.imag)
    if abs(dc_imag) < 1e-15:
        dc_imag = 0.0
    dc = {
        "xhat_0_abs": float(abs(dc_complex)),
        "xhat_0_real": float(dc_complex.real),
        "xhat_0_imag": dc_imag,
        "expected_M": int(M),
        "abs_error": float(abs(dc_complex - M)),
        "normalized_DC_M_over_N": float(M / N),
        "unitary_DC_M_over_sqrtN": float(M / math.sqrt(N)),
        "N": int(N),
    }

    # ---- Parseval ----
    parseval = {
        "lhs_sum_abs_xhat_sq_float64_longdouble": float(S2),
        "lhs_sum_abs_xhat_sq_fsum": float(S2_fsum),
        "rhs_N_times_M": int(N * M),
        "residual_abs_longdouble": float(S2_ld - rhs_ld),
        "residual_abs_fsum": float(S2_fsum - N * M),
        "residual_rel": float(abs(S2_fsum - N * M) / (N * M)),
        "note": "True Parseval identity sum_k |xhat(k)|^2 = N*M = 7^d*M holds exactly; reported numbers are float64/float128 roundoff.",
        "max_direct_DFT_vs_FFT_abs_error_top8_nonzero": float(max_direct_err),
    }

    # ---- max magnitudes ----
    max_all_idx = int(np.argmax(a))
    ties = np.where((a >= peak - 1e-9 * max(1.0, peak)) & nzmask)[0]
    tie_modes = [tuple(int(v) for v in mp[int(i)]) for i in ties]
    maxinfo = {
        "max_all_abs": float(a[max_all_idx]),
        "argmax_all": [int(v) for v in mp[max_all_idx]],
        "max_all_over_M": float(a[max_all_idx] / M),
        "max_nonzero_abs": float(peak),
        "argmax_nonzero": [int(v) for v in mp[peak_idx]],
        "argmax_nonzero_negative": [int(v) for v in mp[peak_idx] * -1],
        "max_nonzero_over_M": float(peak / M),
        "peak_power_over_mean_power": float(peak * peak / M),
        "num_modes_within_1e-9_of_peak": int(ties.size),
        "modes_near_peak": tie_modes,
    }

    # ---- thresholds relative to nonzero peak ----
    th_rel_list = [0.99, 0.95, 0.9, 0.85, 0.8, 0.75, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2, 0.1]
    thresholds_rel = []
    for t in th_rel_list:
        idx = np.where(a >= t * peak)[0]
        idxnz = np.where((a >= t * peak) & nzmask)[0]
        mass = float(a2[idx].sum())
        massnz = float(a2[idxnz].sum())
        thresholds_rel.append(
            {
                "threshold_times_peak_nonzero": t,
                "threshold_abs": float(t * peak),
                "count_total_incl_DC": int(idx.size),
                "count_nonzero": int(idxnz.size),
                "projective_directions_nonzero": int(
                    len({canonical_direction(K[i]) for i in idxnz})
                ),
                "mass_share_total": float(mass / S2),
                "mass_share_over_nonDC": float(massnz / nonDCmass),
                "mass_share_nonzero_modes_over_total": float(massnz / S2),
            }
        )

    # ---- thresholds on |xhat|/M (scale-free across d) ----
    th_norm_list = [0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.65]
    thresholds_norm = []
    for t in th_norm_list:
        idx = np.where(a >= t * M)[0]
        thresholds_norm.append(
            {
                "threshold_abs_over_M": t,
                "count_total_incl_DC": int(idx.size),
                "count_nonzero": int(np.where((a >= t * M) & nzmask)[0].size),
                "mass_share_total": float(a2[idx].sum() / S2),
            }
        )

    # ---- histogram of |xhat|/M ----
    hist_edges = [
        0.0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.15,
        0.2, 0.3, 0.4, 0.5, 0.6, 0.65, 0.7, 0.8,
    ]
    vals_norm = a / M
    histogram = []
    for lo, hi in zip(hist_edges[:-1], hist_edges[1:]):
        if hi == hist_edges[-1]:
            m = (vals_norm >= lo) & (vals_norm <= hi + 1e-15)
        else:
            m = (vals_norm >= lo) & (vals_norm < hi)
        histogram.append(
            {
                "bin_lo_over_M": lo,
                "bin_hi_over_M": hi,
                "count": int(m.sum()),
                "mass_share_total": float(a2[m].sum() / S2),
            }
        )

    # ---- top modes ----
    top_nonzero = []
    nz_order = [int(i) for i in order if hw[i] > 0]
    for i in nz_order[:16]:
        top_nonzero.append(
            {
                "k_signed": [int(v) for v in mp[i]],
                "abs_xhat": float(a[i]),
                "abs_xhat_over_M": float(a[i] / M),
                "parseval_share_total": float(a2[i] / S2),
                "hamming_weight": int(hw[i]),
                "coset_labels": [int(v) for v in absc[i]],
            }
        )

    # ---- Hamming weight classes ----
    hw_dist = {}
    for h in range(d + 1):
        m = hw == h
        hw_dist[str(h)] = {
            "count": int(m.sum()),
            "parseval_mass": float(a2[m].sum()),
            "share_total": float(a2[m].sum() / S2),
            "share_nonDC_denom": float((a2[m].sum() - (DC2 if h == 0 else 0.0)) / nonDCmass),
        }
    hw_agg = {}
    for key, condition in [
        ("b=0", hw == 0),
        ("b=1", hw == 1),
        ("b=2", hw == 2),
        ("b>=3", hw >= 3),
    ]:
        m = condition
        hw_agg[key] = {
            "count": int(m.sum()),
            "parseval_mass": float(a2[m].sum()),
            "share_total": float(a2[m].sum() / S2),
        }
    hw_agg["b>=3"]["share_nonDC_denom"] = float(
        (a2[hw >= 3].sum()) / nonDCmass
    )

    # ---- coordinate-wise coset labels: 0:{0},1:{+-1},2:{+-2},3:{+-3} ----
    n1 = (absc == 1).sum(axis=1)
    n2 = (absc == 2).sum(axis=1)
    n3 = (absc == 3).sum(axis=1)
    coset_distinct = (
        (n1 > 0).astype(np.int64) + (n2 > 0).astype(np.int64) + (n3 > 0).astype(np.int64)
    )
    coset_sum = absc.sum(axis=1)
    coset_max = absc.max(axis=1)

    def class_table(values, keys):
        out = {}
        for key in keys:
            m = values == key
            out[str(key)] = {
                "count": int(m.sum()),
                "parseval_mass": float(a2[m].sum()),
                "share_total": float(a2[m].sum() / S2),
            }
        return out

    coset_support = {
        "per_coordinate_label_definition": "c_j(k)=0 if k_j=0; 1 if k_j in {+1,-1}; 2 if k_j in {+2,-2}; 3 if k_j in {+3,-3} (mod 7).",
        "n_coords_label_1_count_and_share_by_b": class_table(n1, range(d + 1)),
        "coset_distinct_nonzero_labels_0_1_2_3": class_table(coset_distinct, [0, 1, 2, 3]),
        "coset_max_label_0_1_2_3": class_table(coset_max, [0, 1, 2, 3]),
        "coset_sum_bins_b0_b1_b2_b3plus": {
            "b=0": {
                "count": int((coset_sum == 0).sum()),
                "mass_share_total": float(a2[coset_sum == 0].sum() / S2),
            },
            "b=1": {
                "count": int((coset_sum == 1).sum()),
                "mass_share_total": float(a2[coset_sum == 1].sum() / S2),
            },
            "b=2": {
                "count": int((coset_sum == 2).sum()),
                "mass_share_total": float(a2[coset_sum == 2].sum() / S2),
            },
            "b>=3": {
                "count": int((coset_sum >= 3).sum()),
                "mass_share_total": float(a2[coset_sum >= 3].sum() / S2),
            },
        },
        "single_nonzero_coset_layers": {
            "only_label_1_all_nonzero_coords": {
                "count": int(((coset_max == 1) & (hw > 0)).sum()),
                "mass_share_total": float(a2[(coset_max == 1) & (hw > 0)].sum() / S2),
            },
            "only_label_2_all_nonzero_coords": {
                "count": int(((coset_max == 2) & (coset_distinct == 1)).sum()),
                "mass_share_total": float(
                    a2[(coset_max == 2) & (coset_distinct == 1)].sum() / S2
                ),
            },
            "only_label_3_all_nonzero_coords": {
                "count": int(((coset_distinct == 1) & (coset_max == 3)).sum()),
                "mass_share_total": float(
                    a2[(coset_distinct == 1) & (coset_max == 3)].sum() / S2
                ),
            },
        },
    }

    # ---- B0 = {0,+-1,+-2}^d ----
    B0mask = np.all(absc <= 2, axis=1)
    B0_3cube = np.all(absc <= 1, axis=1)
    B0mass = float(a2[B0mask].sum())
    B0_3mass = float(a2[B0_3cube].sum())
    B0 = {
        "definition": "B0 = {k in Z_7^d : every k_j in {0,+1,-1,+2,-2}} = {0,+-1,+-2}^d",
        "grid_size_5_pow_d": int(5 ** d),
        "count": int(B0mask.sum()),
        "parseval_mass": B0mass,
        "share_total_including_DC": float(B0mass / S2),
        "share_of_total_excluding_DC_numerator": float((B0mass - DC2) / S2),
        "share_of_nonDC_mass": float((B0mass - DC2) / nonDCmass),
        "smaller_cube_0_pm1_definition": "{0,+1,-1}^d",
        "smaller_cube_grid_size_3_pow_d": int(3 ** d),
        "smaller_cube_count": int(B0_3cube.sum()),
        "smaller_cube_parseval_mass": B0_3mass,
        "smaller_cube_share_total_including_DC": float(B0_3mass / S2),
        "smaller_cube_share_of_nonDC_mass": float((B0_3mass - DC2) / nonDCmass),
    }

    # ---- all-linear-functional coset/Bohr scan over nonzero a in F_7^d ----
    A_ifft = np.fft.ifftn(np.abs(F) ** 2).real
    om = np.exp(2j * np.pi / 7.0)
    r7 = np.arange(7, dtype=np.int64)
    expfac = np.exp(-2j * np.pi * np.outer(r7, r7) / 7.0)  # expfac[r,t]

    def projected_shares(atup):
        av = np.asarray(atup, dtype=np.int64) % 7
        Aa = np.array([A_ifft[tuple((t * av) % 7)] for t in range(7)], dtype=np.float64)
        # D[r] = sum_{k: k.a = r} |xhat(k)|^2 = (N/7) sum_t A_ifft[t a] exp(-2pi i t r/7)
        D = (N / 7.0) * (expfac @ Aa).real
        return D / (N * M)

    # sanity check against a direct projection for a = (1,0,...,0)
    direct_axis = np.array([a2[(K[:, 0] == r)].sum() for r in range(7)]) / (N * M)
    scan_sanity = float(np.max(np.abs(projected_shares((1,) + (0,) * (d - 1)) - direct_axis)))

    best5 = (-1.0, None, None)
    best3 = (-1.0, None, None)
    best_c1 = (-1.0, None, None)
    best_c0 = (-1.0, None, None)
    sum5 = 0.0
    cnt = 0
    ge88 = 0
    for base in itertools.product(range(7), repeat=d):
        first = next((v for v in base if v != 0), None)
        if first != 1:
            continue
        rvec = np.array(base, dtype=np.int64)
        for lam in (1, 2, 3):
            atup = tuple(int(v) for v in (lam * rvec) % 7)
            sh = projected_shares(atup)
            c0s = float(sh[0])
            c1s = float(sh[1] + sh[6])
            c2s = float(sh[2] + sh[5])
            c3s = float(sh[3] + sh[4])
            s5 = c0s + c1s + c2s
            s3 = max(
                float(sh[r] + sh[(r + 1) % 7] + sh[(r + 2) % 7]) for r in range(7)
            )
            sum5 += s5
            cnt += 1
            if s5 >= 0.88:
                ge88 += 1
            if s5 > best5[0] + 1e-12:
                best5 = (s5, atup, (c0s, c1s, c2s, c3s, sh.copy()))
            if s3 > best3[0] + 1e-12:
                best3 = (s3, atup, None)
            if c1s > best_c1[0] + 1e-12:
                best_c1 = (c1s, atup, None)
            if c0s > best_c0[0] + 1e-12:
                best_c0 = (c0s, atup, None)

    best_a = list(best5[1])
    b_c0, b_c1, b_c2, b_c3, b_res = best5[2]
    projection = {
        "definition": "For nonzero a in F_7^d, cosets are hyperplanes C_r(a)={k: k.a=r}. Sign-cosets are B_0={0}, B_1={+-1}, B_2={+-2}, B_3={+-3}; central 5-residue window = {0,+-1,+-2} = B_0 u B_1 u B_2 (3 consecutive sign-cosets). Scan covers all nonzero a up to sign (projective reps with first nonzero=1 times scalars 1,2,3); both s5 and s3 are invariant under a -> -a.",
        "num_nonzero_functionals_up_to_sign": int(cnt),
        "sanity_direct_projection_max_abs_error": scan_sanity,
        "central5_best": {
            "share": float(best5[0]),
            "a": best_a,
            "sign_coset_shares": {
                "b0_zero": float(b_c0),
                "b1_pm1": float(b_c1),
                "b2_pm2": float(b_c2),
                "b3_pm3": float(b_c3),
            },
            "residue_distribution_r0_to_r6": [float(x) for x in b_res],
        },
        "central5_uniform_5_over_7_baseline": float(5.0 / 7.0),
        "central5_expected_mean_over_all_nonzero_a_including_DC": float(
            (M / N) + (1.0 - M / N) * (5.0 / 7.0)
        ),
        "central5_observed_mean_over_scanned_a": float(sum5 / cnt),
        "central5_num_a_with_share_ge_0.88": int(ge88),
        "max_three_consecutive_affine_residues": {
            "share": float(best3[0]),
            "a": list(best3[1]),
            "definition": "max over a and r of mass with k.a mod 7 in {r, r+1, r+2} (3 consecutive affine hyperplane cosets).",
        },
        "best_single_sign_coset_b1": {"share": float(best_c1[0]), "a": list(best_c1[1])},
        "best_single_sign_coset_b0": {"share": float(best_c0[0]), "a": list(best_c0[1])},
    }

    # ---- rank table over heavy-mode thresholds ----
    rank_thresholds = []
    for t in [0.99, 0.95, 0.9, 0.85, 0.8, 0.75, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2, 0.1]:
        idx = np.where(a >= t * peak)[0]
        st = mode_set_stats(idx, K, hw, a2, S2, nonDCmass, d)
        st["threshold_times_peak_nonzero"] = t
        rank_thresholds.append(st)

    topk = {"including_DC": {}, "nonzero_only": {}}
    assert int(order[0]) == 0, "DC mode must be the unique largest mode"
    for topn in [7, 14, 21, 28, 49, 98]:
        idx = order[:topn]
        st = mode_set_stats(idx, K, hw, a2, S2, nonDCmass, d)
        st["top_n"] = topn
        st["contains_DC"] = bool(0 in set(int(i) for i in idx))
        topk["including_DC"][str(topn)] = st
    for topn in [6, 12, 18, 24, 48]:
        idx = order[1: topn + 1]  # skip DC at position 0
        st = mode_set_stats(idx, K, hw, a2, S2, nonDCmass, d)
        st["top_n"] = topn
        topk["nonzero_only"][str(topn)] = st

    # ---- class-restricted ranks at heavy threshold 0.5*peak ----
    heavy_mask = (a >= 0.5 * peak) & nzmask
    heavy_idx = np.where(heavy_mask)[0]
    av = np.asarray(best_a, dtype=np.int64)
    rvals = (K @ av) % 7
    sign_b = np.where(
        rvals == 0,
        0,
        np.where((rvals == 1) | (rvals == 6), 1, np.where((rvals == 2) | (rvals == 5), 2, 3)),
    )
    class_ranks = {}
    class_defs = {
        "hamming_weight_1": hw == 1,
        "hamming_weight_2": hw == 2,
        "hamming_weight_3": hw == 3,
        "hamming_weight_ge_4": hw >= 4,
        "hamming_weight_d_minus_1": hw == d - 1,
        "hamming_weight_d": hw == d,
        "coset_distinct_1": coset_distinct == 1,
        "coset_distinct_2": coset_distinct == 2,
        "coset_distinct_3": coset_distinct == 3,
        "coset_max_1": coset_max == 1,
        "coset_max_2": coset_max == 2,
        "coset_max_3": coset_max == 3,
        "n_coords_label_1_eq_1": n1 == 1,
        "n_coords_label_1_eq_2": n1 == 2,
        "n_coords_label_1_eq_3": n1 == 3,
        "in_B0_0_pm1_pm2": B0mask,
        "in_B0_0_pm1": B0_3cube,
        "dominant_a_sign_coset_b0": sign_b == 0,
        "dominant_a_sign_coset_b1": sign_b == 1,
        "dominant_a_sign_coset_b2": sign_b == 2,
        "dominant_a_sign_coset_b3": sign_b == 3,
        "dominant_a_central5_window": (sign_b <= 2),
    }
    for name, cond in class_defs.items():
        idx = np.where(heavy_mask & cond)[0]
        st = mode_set_stats(idx, K, hw, a2, S2, nonDCmass, d)
        st["class_mask"] = name
        class_ranks[name] = st
    # also ranks in the dominant cosets at 0.7*peak
    sign_rank_by_threshold = {}
    for t in [0.7, 0.5]:
        hm = (a >= t * peak) & nzmask
        per = {}
        for b in range(4):
            idx = np.where(hm & (sign_b == b))[0]
            st = mode_set_stats(idx, K, hw, a2, S2, nonDCmass, d)
            st["sign_coset_b"] = b
            per[str(b)] = st
        sign_rank_by_threshold["threshold_%.2f_peak" % t] = per

    # ---- effective support / entropy ----
    p = a2 / S2
    nzlog = np.where(p > 0, p * np.log(np.where(p > 0, p, 1.0)), 0.0)
    Hh = float(-nzlog.sum())
    p_non = a2[nzidx] / nonDCmass
    H_non = float(-(p_non * np.log(p_non)).sum())
    PR = float(S2 * S2 / float(S4_ld))
    effective = {
        "definition": "p_k=|xhat(k)|^2/sum_j|xhat(j)|^2; H=-sum p_k ln p_k; exp(H)=effective support",
        "entropy_nats_all": Hh,
        "effective_support_expH": float(math.exp(Hh)),
        "effective_support_over_N": float(math.exp(Hh) / N),
        "participation_ratio_1_over_sum_p2": PR,
        "participation_ratio_over_N": float(PR / N),
        "nonDC_only_entropy_nats": H_non,
        "nonDC_only_expH": float(math.exp(H_non)),
        "nonDC_only_expH_over_N_minus_1": float(math.exp(H_non) / (N - 1)),
    }

    # ---- L4 ----
    S4 = float(S4_ld)
    L4 = {
        "definition": "S4=sum_k |xhat(k)|^4; normalized_L4 = N*S4/S2^2 with S2=N*M (equals 1 for a perfectly flat spectrum |xhat|^2=M).",
        "S4_sum_abs_xhat_pow4": S4,
        "S4_over_S2_squared": float(S4 / (S2 * S2)),
        "normalized_L4_N_times_S4_over_S2_squared": float(N * S4 / (S2 * S2)),
        "participation_ratio_inverse_normalized_L4": float(S2 * S2 / S4),
        "flat_spectrum_normalized_L4": 1.0,
    }

    # ---- clusters / affine span of heavy modes ----
    clusters = {}
    for label, t in [("ge_0.7_peak", 0.7), ("ge_0.5_peak", 0.5), ("ge_0.3_peak", 0.3)]:
        idx = np.where((a >= t * peak) & nzmask)[0]
        st = mode_set_stats(idx, K, hw, a2, S2, nonDCmass, d)
        st["contained_in_proper_affine_subspace"] = bool(st["affine_f7_rank"] < d)
        st["cluster_definition"] = "clusters = projective directions (+- pairs); span = F_7-linear/affine rank of the mode vectors"
        clusters[label] = st

    # ---- physical coordinate marginals (context for dominant functional) ----
    coord_marginals = []
    for j in range(d):
        counts = np.bincount([int(r[j]) for r in unique_rows], minlength=7).tolist()
        coord_marginals.append({"coord": j, "counts_r0_to_r6": [int(x) for x in counts]})

    fourier = {
        "convention": "xhat(k) = sum_{v in I} exp(+2*pi*i*(k.v)/7), computed as conj(np.fft.fftn(grid)) where np.fft.fftn uses exp(-2*pi*i*k.v/7). Magnitudes are invariant under k -> -k. All coordinates in Z/7Z.",
        "parseval": parseval,
        "dc": dc,
        "max": maxinfo,
        "thresholds_relative_to_peak_nonzero": thresholds_rel,
        "thresholds_abs_over_M": thresholds_norm,
        "histogram_abs_xhat_over_M": histogram,
        "top_nonzero_modes": top_nonzero,
        "hamming_weight": {
            "definition": "h(k)=#{j: k_j != 0}",
            "by_weight": hw_dist,
            "aggregated_b0_b1_b2_b3plus": hw_agg,
        },
        "coset_support": coset_support,
        "B0": B0,
        "linear_functional_bohr_scan": projection,
        "rank_threshold_table": rank_thresholds,
        "rank_topN_table": topk,
        "class_restricted_ranks_at_0.5peak": class_ranks,
        "dominant_a_sign_coset_heavy_ranks": sign_rank_by_threshold,
        "effective_support": effective,
        "L4": L4,
        "clusters_affine": clusters,
        "coordinate_marginals": coord_marginals,
    }
    return {
        "d": int(d),
        "M": int(M),
        "N": int(N),
        "file": fname,
        "verification": ver,
        "fourier": fourier,
    }


def main():
    out = {
        "agent": "p4-w18",
        "pod": "pod4_witness",
        "status": "numerical",
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "definitions": {
            "grid": "Z_7^d = (Z/7Z)^d, N=7^d; x(v)=1_I(v) indicator of the record independent set.",
            "dft": "xhat(k)=sum_{v in I} omega^{k.v}, omega=exp(2*pi*i/7); stored as conj(numpy.fft.fftn(grid)).",
            "parseval": "sum_k |xhat(k)|^2 = N*M exactly; residual reported from float64/float128 summation.",
            "hamming_weight": "h(k)=#{j: k_j != 0}; aggregated classes b=0,1,2,3+.",
            "coset_support": "c_j(k)=0 if k_j=0; 1 if k_j in {+1,-1}; 2 if k_j in {+2,-2}; 3 if k_j in {+3,-3}. Derived scalars: coset_distinct (# distinct nonzero c_j), coset_sum=sum_j c_j, coset_max=max_j c_j, n_coords_label_1=#{j:c_j=1}.",
            "B0": "B0={0,+-1,+-2}^d (size 5^d); also report smaller {0,+-1}^d (3^d).",
            "rank": "Gaussian elimination over F_7 on mode vectors k in (F_7)^d; affine rank = rank of differences k-k0.",
            "effective_support": "p_k=|xhat(k)|^2/sum_j|xhat(j)|^2; H=-sum p_k ln p_k; exp(H).",
            "L4": "S4=sum_k |xhat(k)|^4; normalized_L4=N*S4/S2^2, S2=N*M (1 for flat spectrum).",
            "coset_scan": "For nonzero a in F_7^d, C_r(a)={k: k.a=r mod 7}. Sign-cosets B0={0},B1={+-1},B2={+-2},B3={+-3}. central5 window uses {0,+-1,+-2} (3 consecutive sign-cosets). max_three_consecutive_affine_residues uses 3 consecutive residues {r,r+1,r+2}.",
        },
        "records": {},
    }

    for d, fname in RECORDS:
        rec = analyze_record(d, fname)
        out["records"]["d%d_M%d" % (d, rec["M"])] = rec
        if not rec["verification"]["pass"]:
            raise SystemExit("verification failed for %s" % fname)

    # ---- explicit comparison with MASTER_OBSTRUCTION_MAP section 5 claims ----
    cmp = {
        "map_claim_heavy_max_xhat_0.65_to_0.71": {
            "range_claimed": [0.65, 0.71],
            "ours_max_nonzero_over_M": {
                k: round(v["fourier"]["max"]["max_nonzero_over_M"], 6)
                for k, v in out["records"].items()
            },
            "reproduces_d4_d5_d6": all(
                0.65 <= v["fourier"]["max"]["max_nonzero_over_M"] <= 0.71
                for v in out["records"].values()
            ),
            "note": "max over all k is the DC mode |xhat(0)|=M; the 0.65-0.71 claim can only refer to max_{k!=0}|xhat(k)|/M. d=7 not computed here (p4-w19 lane).",
        },
        "map_claim_88_to_93pct_mass_in_3_consecutive_cosets": {
            "range_claimed_pct": [88.0, 93.0],
            "ours_central5_three_sign_coset_share_pct": {
                k: round(100.0 * v["fourier"]["linear_functional_bohr_scan"]["central5_best"]["share"], 4)
                for k, v in out["records"].items()
            },
            "ours_max_three_consecutive_affine_residue_share_pct": {
                k: round(100.0 * v["fourier"]["linear_functional_bohr_scan"]["max_three_consecutive_affine_residues"]["share"], 4)
                for k, v in out["records"].items()
            },
            "reproduces_under_central5_sign_coset_reading_d4_d5_d6": all(
                0.88 <= v["fourier"]["linear_functional_bohr_scan"]["central5_best"]["share"] <= 0.93
                for v in out["records"].values()
            ),
            "reproduces_under_three_affine_residue_reading_d4_d5_d6": all(
                0.88 <= v["fourier"]["linear_functional_bohr_scan"]["max_three_consecutive_affine_residues"]["share"] <= 0.93
                for v in out["records"].values()
            ),
            "note": "The 88-93% range reproduces for all d=4,5,6 only under the sign-coset reading (5 of 7 residues = {0,+-1,+-2}), via the maximizing linear functional a* per record. Under the literal 3 consecutive affine cosets {r,r+1,r+2} the maxima are lower (see values).",
        },
        "map_claim_b1_parseval_share_drops_63.4_to_24.2_pct": {
            "claimed_d4_to_d7_pct": [63.4, 24.2],
            "ours_candidate_definitions_share_pct": {},
            "reproduces": False,
            "note": "Map does not define b. We tested several natural definitions (all in each record's fourier section); none gives 63.4% at d=4 or the stated drop. d=7 is outside p4-w18 scope. The map's b=1 convention should be recovered from exp111 before using this claim quantitatively.",
        },
        "map_claim_full_F7_rank_d_over_d_of_heavy_b1_modes": {
            "ours_heavy_0.5peak_sign_coset_b1_rank_over_d": {},
            "ours_heavy_0.5peak_all_nonzero_rank_over_d": {},
            "reproduces_under_sign_coset_b1_definition_d4_d5_d6": True,
            "note": "With b(k)=sign-coset index of k.a* (a* the central-5 maximizer), modes with |xhat|>=0.5*max_{k!=0}|xhat| and b=1 have full rank d/d for d=4,5,6; b=0 modes lie in the hyperplane k.a*=0 so their rank is d-1/d.",
        },
    }
    for key, rec in out["records"].items():
        fo = rec["fourier"]
        d = rec["d"]
        th05 = next(
            x
            for x in fo["rank_threshold_table"]
            if x["threshold_times_peak_nonzero"] == 0.5
        )
        c1_share = fo["linear_functional_bohr_scan"]["central5_best"]["sign_coset_shares"]["b1_pm1"]
        p_dc = fo["dc"]["normalized_DC_M_over_N"]
        cmp["map_claim_b1_parseval_share_drops_63.4_to_24.2_pct"]["ours_candidate_definitions_share_pct"][key] = {
            "hamming_weight_exactly_1": round(100.0 * fo["hamming_weight"]["aggregated_b0_b1_b2_b3plus"]["b=1"]["share_total"], 4),
            "dominant_a_sign_coset_b1_of_total": round(100.0 * c1_share, 4),
            "dominant_a_sign_coset_b1_over_nonDC": round(100.0 * c1_share / (1.0 - p_dc), 4),
            "per_coordinate_coset_distinct_eq_1": round(100.0 * fo["coset_support"]["coset_distinct_nonzero_labels_0_1_2_3"]["1"]["share_total"], 4),
            "per_coordinate_coset_max_eq_1": round(100.0 * fo["coset_support"]["coset_max_label_0_1_2_3"]["1"]["share_total"], 4),
            "per_coordinate_n_coords_label_1_eq_1": round(100.0 * fo["coset_support"]["n_coords_label_1_count_and_share_by_b"]["1"]["share_total"], 4),
            "per_coordinate_coset_sum_eq_1": round(100.0 * fo["coset_support"]["coset_sum_bins_b0_b1_b2_b3plus"]["b=1"]["mass_share_total"], 4),
        }
        cmp["map_claim_full_F7_rank_d_over_d_of_heavy_b1_modes"]["ours_heavy_0.5peak_sign_coset_b1_rank_over_d"][key] = {
            "count": fo["dominant_a_sign_coset_heavy_ranks"]["threshold_0.50_peak"]["1"]["nonzero_count"],
            "rank": fo["dominant_a_sign_coset_heavy_ranks"]["threshold_0.50_peak"]["1"]["f7_rank"],
            "rank_over_d": fo["dominant_a_sign_coset_heavy_ranks"]["threshold_0.50_peak"]["1"]["f7_rank_over_d"],
        }
        cmp["map_claim_full_F7_rank_d_over_d_of_heavy_b1_modes"]["ours_heavy_0.5peak_all_nonzero_rank_over_d"][key] = {
            "count": th05["nonzero_count"],
            "rank": th05["f7_rank"],
            "rank_over_d": th05["f7_rank_over_d"],
        }
        if not (
            fo["dominant_a_sign_coset_heavy_ranks"]["threshold_0.50_peak"]["1"]["f7_rank"] == d
            and th05["f7_rank"] == d
        ):
            cmp["map_claim_full_F7_rank_d_over_d_of_heavy_b1_modes"]["reproduces_under_sign_coset_b1_definition_d4_d5_d6"] = False
    out["map_section5_comparison"] = cmp
    print(json.dumps(out, indent=2, sort_keys=False))


if __name__ == "__main__":
    main()
