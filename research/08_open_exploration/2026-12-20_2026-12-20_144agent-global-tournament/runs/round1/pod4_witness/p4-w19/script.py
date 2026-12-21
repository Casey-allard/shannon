#!/usr/bin/env python3
"""p4-w19 -- exact zero-conflict verification and Fourier/Bohr diagnostics.

Datasets (read from ./inputs, verbatim copies of the staged pod-4 data):
  d=4 seed_d4_108.txt                 (context, map section 5 claim test)
  d=5 seed_d5_367.txt                 (context, map section 5 claim test)
  d=6 seed_d6_1109.txt                (context, map section 5 claim test)
  d=7 seed_d7_3686.txt                (assigned)
  d=7 d7_WIT_STRIKE3_3670_coords.txt  (assigned)
  d=8 d8_stage21_12143.txt            (assigned)
  d=8 d8_venn_12119.txt               (assigned)
  d=8 d8_WIT_STRIKE3_12111_coords.txt (assigned)

All arithmetic in the independence verifier is exact Python integer
arithmetic (bit masks).  All DFT quantities are float64 numerical values
with explicit Parseval residuals reported.

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Stdout is one JSON object.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
SIBLING_DATA = HERE.parent / "data"

DATASETS = [
    ("d4_seed_108", "seed_d4_108.txt", 4, "context map-claim test"),
    ("d5_seed_367", "seed_d5_367.txt", 5, "context map-claim test"),
    ("d6_seed_1109", "seed_d6_1109.txt", 6, "context map-claim test"),
    ("d7_seed_3686", "seed_d7_3686.txt", 7, "assigned record"),
    ("d7_WIT_STRIKE3_3670", "d7_WIT_STRIKE3_3670_coords.txt", 7, "assigned record"),
    ("d8_stage21_12143", "d8_stage21_12143.txt", 8, "assigned record"),
    ("d8_venn_12119", "d8_venn_12119.txt", 8, "assigned record"),
    ("d8_WIT_STRIKE3_12111", "d8_WIT_STRIKE3_12111_coords.txt", 8, "assigned record"),
]

THRESHOLDS_ABS = [0.6, 0.5, 0.4, 0.3, 0.2, 0.15, 0.1, 0.05]
THRESHOLDS_REL = [0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2]


# ---------------------------------------------------------------------------
# parsing + exact independence verification
# ---------------------------------------------------------------------------
def parse_coordinates(path: Path, d: int):
    raw_vertices = []
    bad = []
    for lineno, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != d:
            bad.append({"line": lineno, "reason": "wrong_arity", "raw": raw[:120]})
            continue
        try:
            v = tuple(int(x) for x in parts)
        except ValueError:
            bad.append({"line": lineno, "reason": "non_integer", "raw": raw[:120]})
            continue
        raw_vertices.append((lineno, v))
    return raw_vertices, bad


def verify_zero_conflict(path: Path, d: int):
    raw_vertices, bad = parse_coordinates(path, d)
    out_of_range = [
        {"line": ln, "v": list(v)}
        for ln, v in raw_vertices
        if any(x < 0 or x >= 7 for x in v)
    ]
    good = [(ln, v) for ln, v in raw_vertices if all(0 <= x < 7 for x in v)]
    seen = {}
    duplicates = []
    uniq = []
    for ln, v in good:
        if v in seen:
            duplicates.append({"line": ln, "first_line": seen[v], "v": list(v)})
        else:
            seen[v] = ln
            uniq.append(v)
    M = len(uniq)
    # Exact bit-mask representation: B[j][a] has bit i set iff uniq[i][j] == a.
    B = [[0] * 7 for _ in range(d)]
    for i, v in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << M) - 1 if M else 0
    conflicts = []
    total_degree = 0
    max_degree = 0
    for i, u in enumerate(uniq):
        mask = full
        for j in range(d):
            x = u[j]
            mask &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        mask &= ~(1 << i)
        c = mask.bit_count()
        total_degree += c
        if c > max_degree:
            max_degree = c
        if c and len(conflicts) < 10:
            j = (mask & -mask).bit_length() - 1
            conflicts.append({
                "u": list(u),
                "v": list(uniq[j]),
                "diff_mod7": [(uniq[j][k] - u[k]) % 7 for k in range(d)],
                "degree_in_conflict_graph": c,
            })
    conflicting_pairs = total_degree // 2
    ok = (
        not bad
        and not out_of_range
        and not duplicates
        and conflicting_pairs == 0
        and M > 0
    )
    return {
        "file": path.name,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "d": d,
        "space_size_7_to_d": 7 ** d,
        "coordinate_lines_parsed": len(raw_vertices),
        "unique_vertices_M": M,
        "duplicates_count": len(duplicates),
        "duplicates_first": duplicates[:10],
        "wrong_arity_or_parse_count": len(bad),
        "wrong_arity_or_parse_first": bad[:10],
        "out_of_range_count": len(out_of_range),
        "pairs_checked_C_M_2": M * (M - 1) // 2,
        "conflicting_pairs_exact": conflicting_pairs,
        "max_conflict_degree": max_degree,
        "conflicts_first": conflicts,
        "rate_M_pow_one_over_d": (M ** (1.0 / d)) if M else 0.0,
        "log_rate_per_coordinate_nats": (math.log(M) / d) if M else 0.0,
        "pass_zero_conflicts_unique_in_range": bool(ok),
    }, uniq


# ---------------------------------------------------------------------------
# Fourier helpers
# ---------------------------------------------------------------------------
def coords_from_flat(inds: np.ndarray, d: int) -> np.ndarray:
    inds = np.asarray(inds, dtype=np.int64)
    out = np.empty((len(inds), d), dtype=np.int64)
    tmp = inds.copy()
    for j in range(d - 1, -1, -1):
        out[:, j] = tmp % 7
        tmp //= 7
    return out


def f7_rank_rows(rows: np.ndarray, d: int) -> int:
    """Rank over F_7 of rows (shape (K,d), entries integers)."""
    if rows.size == 0:
        return 0
    A = np.array(rows, dtype=np.int64) % 7
    rank = 0
    for col in range(d):
        if rank >= A.shape[0]:
            break
        nz = np.flatnonzero(A[rank:, col] != 0)
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, col]), -1, 7)
        A[rank] = (A[rank] * inv) % 7
        others = np.flatnonzero(A[:, col] != 0)
        others = others[others != rank]
        if len(others):
            fac = A[others, col].copy()
            A[others] = (A[others] - fac[:, None] * A[rank][None, :]) % 7
        rank += 1
    return int(rank)


def flat_modes_from_coords(coords: np.ndarray, d: int) -> np.ndarray:
    idx = np.zeros(len(coords), dtype=np.int64)
    for j in range(d):
        idx = idx * 7 + coords[:, j]
    return idx


def three_consecutive_stats(k, V: np.ndarray, M: int):
    """Physical-space 3-consecutive-coset concentration for character k.

    For k in F_7^d, the hyperplane ker(k) has 7 cosets indexed by c=k.v mod 7.
    Return max_c #{v in I : k.v mod 7 in {c-1,c,c+1}} / M and the maximizing c.
    """
    k = np.asarray(k, dtype=np.int64)
    phase = (V @ k) % 7
    counts = np.bincount(phase, minlength=7).astype(np.int64)
    sums = [int(counts[(c - 1) % 7] + counts[c] + counts[(c + 1) % 7]) for c in range(7)]
    best = max(sums)
    center = int(np.argmax(sums))
    return {
        "best_three_consecutive_cosets_share": float(best) / M,
        "best_center": center,
        "window_residues": [int((center - 1) % 7), int(center % 7), int((center + 1) % 7)],
        "phase_counts_0_to_6": counts.tolist(),
    }


def fourier_diagnostics(name: str, path: Path, d: int, uniq):
    M = len(uniq)
    N = 7 ** d
    shape = (7,) * d
    x = np.zeros(shape, dtype=np.float64)
    V = np.asarray(uniq, dtype=np.int64)
    idx = flat_modes_from_coords(V, d)
    x.ravel()[idx] = 1.0
    assert int(x.sum()) == M

    # hat{x}(k) = sum_v x(v) exp(+2 pi i k.v / 7) = N * ifftn(x)[k].
    F = np.fft.ifftn(x) * float(N)
    E = F.real * F.real + F.imag * F.imag  # |hat x(k)|^2
    Ef = E.ravel()
    sumE = float(Ef.sum())
    expected = float(N * M)
    dc = complex(F[(0,) * d])
    DCE = M * M
    nonDC = sumE - DCE

    max_abs = float(np.sqrt(Ef.max()))
    imax = int(np.argmax(Ef))
    imax_coords = coords_from_flat(np.array([imax]), d)[0].tolist()
    # non-DC maximum (flat index 0 is the all-zero frequency)
    nonDC_mask = np.ones(N, dtype=bool)
    nonDC_mask[0] = False
    E_nondc = Ef[nonDC_mask]
    jmax_rel = int(np.argmax(E_nondc))
    jmax_flat = int(np.flatnonzero(nonDC_mask)[jmax_rel])
    max_abs_nonDC = float(np.sqrt(Ef[jmax_flat]))
    max_coords = coords_from_flat(np.array([jmax_flat]), d)[0].tolist()

    # Hamming weights of all N modes (b = number of nonzero coordinates).
    wt = np.zeros(shape, dtype=np.int8)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        wt += (np.arange(7, dtype=np.int8) != 0).reshape(sh)
    wtf = wt.ravel()
    counts_by_b = np.bincount(wtf, minlength=d + 1)
    energy_by_b = np.bincount(wtf, weights=Ef, minlength=d + 1)
    hamming = {}
    for b in range(d + 1):
        hamming[str(b)] = {
            "mode_count": int(counts_by_b[b]),
            "energy": float(energy_by_b[b]),
            "share_of_total_parseval": float(energy_by_b[b] / sumE),
            "share_of_nonDC_parseval": float(energy_by_b[b] / nonDC),
        }
    hamming_3plus_energy = float(energy_by_b[3:].sum())
    hamming_3plus_count = int(counts_by_b[3:].sum())
    hamming_collapsed = {
        "b0": hamming["0"],
        "b1": hamming["1"],
        "b2": hamming["2"],
        "b3plus": {
            "mode_count": hamming_3plus_count,
            "energy": hamming_3plus_energy,
            "share_of_total_parseval": hamming_3plus_energy / sumE,
            "share_of_nonDC_parseval": hamming_3plus_energy / nonDC,
        },
    }

    # B0 = {0, +-1, +-2}^d = coordinates in {0,1,2,5,6}.
    good_b0 = np.zeros(7, dtype=bool)
    good_b0[[0, 1, 2, 5, 6]] = True
    in_b0 = np.ones(shape, dtype=bool)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        in_b0 &= good_b0.reshape(sh)
    b0_energy = float(E[in_b0].sum())
    b0_info = {
        "single_coordinate_residue_set": [0, 1, 2, 5, 6],
        "mode_count": int(in_b0.sum()),
        "energy": b0_energy,
        "share_of_total_parseval": b0_energy / sumE,
        "share_of_nonDC_parseval_with_DC_removed_from_numerator": (b0_energy - DCE) / nonDC,
        "share_of_nonDC_parseval_including_DC_in_numerator": b0_energy / nonDC,
    }

    # L4 = sum |hat|^4; additive energy E_add = (1/N) sum |hat|^4.
    l4 = float(np.sum(E * E))
    l4_info = {
        "sum_abs_hat_fourth": l4,
        "L4_over_M_squared": l4 / float(M * M),
        "additive_energy_E_add_equal_L4_over_N": l4 / float(N),
        "E_add_over_M_cubed": (l4 / float(N)) / float(M ** 3),
        "L4_over_N_times_M_squared": l4 / float(N * M * M),
        "participation_ratio_over_N_equals_NM2_over_L4": (N * M * M) / l4,
    }

    # Effective support entropy.  p_k = |hat x(k)|^2 / (N M) is a probability.
    p = Ef / sumE
    nz = p > 0.0
    H_total = float(-(p[nz] * np.log(p[nz])).sum())
    p_nondc = Ef[1:] / nonDC
    nz2 = p_nondc > 0.0
    H_nondc = float(-(p_nondc[nz2] * np.log(p_nondc[nz2])).sum())
    entropy_info = {
        "definition_total": "p_k=|hat x(k)|^2/(N*M) over all k; H=-sum p log p; effective_support=exp(H)",
        "H_total_nats": H_total,
        "effective_support_total_expH": math.exp(H_total),
        "H_total_over_logN": H_total / math.log(N),
        "H_total_bits": H_total / math.log(2.0),
        "definition_nonDC": "p_k=|hat x(k)|^2/(N*M-M^2) for k!=0; H=-sum p log p; effective_support=exp(H)",
        "H_nonDC_nats": H_nondc,
        "effective_support_nonDC_expH": math.exp(H_nondc),
        "H_nonDC_over_log_N_minus_1": H_nondc / math.log(N - 1),
        "H_nonDC_bits": H_nondc / math.log(2.0),
    }

    # Top 20 Fourier modes (including DC, which is always largest here).
    K = 20
    top_idx = np.argpartition(Ef, -K)[-K:]
    top_idx = top_idx[np.argsort(-Ef[top_idx])]
    top_modes = []
    for raw_i in top_idx:
        i = int(raw_i)
        k = coords_from_flat(np.array([i]), d)[0].tolist()
        amp = math.sqrt(float(Ef[i]))
        z = complex(F.ravel()[i])
        top_modes.append({
            "mode_k": k,
            "hamming_weight_b": int(wtf[i]),
            "abs_hat": amp,
            "abs_hat_over_M": amp / M,
            "energy_share_of_nonDC": float(Ef[i] / nonDC),
            "phase_rad": math.atan2(z.imag, z.real),
        })

    # Heavy thresholds: absolute (|hat| >= t*M) and relative to non-DC max.
    def heavy_entry(mask, threshold_kind, threshold_value, abs_threshold):
        cnt = int(mask.sum())
        inds = np.flatnonzero(mask)
        co = coords_from_flat(inds, d)
        rk = f7_rank_rows(co, d)
        row_weights = np.count_nonzero(co, axis=1)
        b1_rows = co[row_weights == 1]
        rk_b1 = f7_rank_rows(b1_rows, d)
        energy = float(Ef[mask].sum())
        return {
            "threshold_rule": threshold_kind,
            "threshold_value": threshold_value,
            "abs_threshold": abs_threshold,
            "mode_count": cnt,
            "energy": energy,
            "energy_share_of_nonDC": energy / nonDC,
            "f7_rank": rk,
            "f7_rank_over_d": rk / d,
            "full_f7_rank": bool(rk == d),
            "weight1_mode_count": int(len(b1_rows)),
            "weight1_subset_f7_rank": rk_b1,
        }

    heavy_abs = []
    for t in THRESHOLDS_ABS:
        mask = Ef >= (t * M) ** 2
        heavy_abs.append(heavy_entry(mask, "abs_hat >= t*M", t, t * M))
    heavy_rel = []
    for rho in THRESHOLDS_REL:
        thr = rho * max_abs_nonDC
        mask = Ef >= thr * thr
        heavy_rel.append(heavy_entry(mask, "abs_hat >= rho*max_nonDC_abs_hat", rho, thr))

    # --- Maximal b=1 Parseval energy over all F7-linear changes of basis. ---
    # For a nonzero dual vector f, W(f)=sum_{a=1}^6 |hat x(a f)|^2.  If
    # f_1,...,f_d is an F7-basis, the modes of Hamming weight one in the
    # adapted coordinates are exactly {a f_i : i=1..d, a=1..6}, so the b=1
    # Parseval energy is sum_i W(f_i).  Because W(a f)=W(f), the maximum over
    # bases is a maximum-weight linear-matroid basis problem, solved exactly
    # by the greedy algorithm over all nonzero dual vectors.
    flat = np.arange(N, dtype=np.int64)
    digits = [((flat // (7 ** (d - 1 - j))) % 7).astype(np.int8) for j in range(d)]
    W = np.zeros(N, dtype=np.float64)
    for a in range(1, 7):
        kidx = np.zeros(N, dtype=np.int32)
        aa = np.int8(a)
        for j in range(d):
            kidx = kidx * 7 + ((digits[j] * aa) % 7).astype(np.int32)
        W += Ef[kidx]
    del flat, digits, kidx
    W[0] = -1.0  # zero vector cannot be a basis element
    order = np.argsort(-W)
    chosen_rows = []
    chosen_W = []
    for raw_i in order:
        i = int(raw_i)
        if i == 0:
            continue
        coords = coords_from_flat(np.array([i]), d)[0].tolist()
        if f7_rank_rows(np.asarray(chosen_rows + [coords], dtype=np.int64), d) > len(chosen_rows):
            chosen_rows.append(coords)
            chosen_W.append(float(W[i]))
        if len(chosen_rows) == d:
            break
    del W, order
    best_b1_share = sum(chosen_W) / nonDC
    best_b1_info = {
        "definition": (
            "max over F7-bases f_1..f_d of sum_i sum_{a=1}^6 |hat x(a f_i)|^2 / (N*M-M^2); "
            "attained by exact greedy maximum-weight linear-matroid basis for W(f)=sum_{a=1}^6 |hat x(a f)|^2"
        ),
        "max_b1_share_of_nonDC_parseval": best_b1_share,
        "max_b1_energy": sum(chosen_W),
        "maximizing_basis_modes": chosen_rows,
        "line_weights_W_over_nonDC": [w / nonDC for w in chosen_W],
        "basis_f7_rank": f7_rank_rows(np.asarray(chosen_rows, dtype=np.int64), d),
    }

    # --- 3-consecutive physical-space coset concentration. ---
    # Dominant non-DC character.
    dom = three_consecutive_stats(max_coords, V, M)
    # First ten non-DC modes in the top-20 ranking.
    top_nondc = [m for m in top_modes if m["hamming_weight_b"] != 0][:10]
    top_tc = []
    for m in top_nondc:
        tc = three_consecutive_stats(m["mode_k"], V, M)
        top_tc.append({
            "mode_k": m["mode_k"],
            "hamming_weight_b": m["hamming_weight_b"],
            "abs_hat_over_M": m["abs_hat_over_M"],
            "best_three_consecutive_cosets_share": tc["best_three_consecutive_cosets_share"],
            "best_center": tc["best_center"],
        })
    # Also report the concentration for the maximizing-b1 basis characters and
    # the joint fraction of I in the intersection of their marginal best
    # 3-consecutive windows.
    basis_tc = []
    joint_mask = np.ones(M, dtype=bool)
    for k in chosen_rows:
        tc = three_consecutive_stats(k, V, M)
        basis_tc.append({
            "mode_k": k,
            "abs_hat_over_M": math.sqrt(float(Ef[int(flat_modes_from_coords(np.asarray([k]), d)[0])])) / M,
            "best_three_consecutive_cosets_share": tc["best_three_consecutive_cosets_share"],
            "best_center": tc["best_center"],
        })
        phase = (V @ np.asarray(k, dtype=np.int64)) % 7
        c = tc["best_center"]
        joint_mask &= (phase == c) | (phase == (c - 1) % 7) | (phase == (c + 1) % 7)
    three_info = {
        "definition": (
            "For a character k in F7^d, let n_c=#{v in I : k.v = c mod 7} (the 7 cosets of ker k). "
            "T(k)=max_c (n_{c-1}+n_c+n_{c+1})/M, i.e. maximum mass in 3 consecutive cosets of ker k."
        ),
        "dominant_nonDC_character": {
            "mode_k": max_coords,
            "abs_hat_over_M": max_abs_nonDC / M,
            **dom,
        },
        "top10_nonDC_modes": top_tc,
        "max_b1_basis_characters": basis_tc,
        "joint_fraction_for_max_b1_basis_marginal_windows": float(joint_mask.sum()) / M,
    }

    # Consistency checks.
    parseval_abs_residual = sumE - expected
    out = {
        "name": name,
        "file": path.name,
        "d": d,
        "M": M,
        "N": N,
        "density_M_over_N": M / N,
        "dft_definition": "hat{x}(k)=sum_{v in I} exp(+2*pi*i*(k.v)/7); computed as 7^d * ifftn(1_I)",
        "parseval": {
            "sum_abs_hat_squared": sumE,
            "expected_N_times_M": expected,
            "abs_residual": parseval_abs_residual,
            "rel_residual": parseval_abs_residual / expected,
            "nonDC_energy": nonDC,
            "expected_nonDC_energy_NM_minus_M2": expected - DCE,
        },
        "dc": {
            "DC_hat_0_real": dc.real,
            "DC_hat_0_imag": dc.imag,
            "DC_abs": abs(dc),
            "DC_energy": abs(dc) ** 2,
            "M_squared": DCE,
        },
        "max_mode": {
            "max_abs_hat_including_DC": max_abs,
            "max_abs_hat_including_DC_over_M": max_abs / M,
            "argmax_including_DC_mode": imax_coords,
            "max_nonDC_abs_hat": max_abs_nonDC,
            "max_nonDC_abs_hat_over_M": max_abs_nonDC / M,
            "argmax_nonDC_mode": max_coords,
        },
        "hamming_weight_mass": hamming,
        "hamming_weight_mass_collapsed": hamming_collapsed,
        "B0_share": b0_info,
        "L4": l4_info,
        "effective_support_entropy": entropy_info,
        "heavy_thresholds_absolute": heavy_abs,
        "heavy_thresholds_relative_to_max_nonDC": heavy_rel,
        "top20_modes": top_modes,
        "best_F7_linear_basis_b1_energy": best_b1_info,
        "three_consecutive_coset_concentration": three_info,
    }

    # Map section 5 claim checks that are well-defined in the standard basis.
    first_full_abs = None
    for e in heavy_abs:
        if e["full_f7_rank"]:
            first_full_abs = {
                "threshold_rule": e["threshold_rule"],
                "threshold_value": e["threshold_value"],
                "mode_count": e["mode_count"],
            }
            break
    e20 = next(e for e in heavy_abs if e["threshold_value"] == 0.2)
    out["map_claim_checks"] = {
        "max_nonDC_over_M": max_abs_nonDC / M,
        "in_0.65_to_0.71_range": bool(0.65 <= max_abs_nonDC / M <= 0.71),
        "heavy_support_full_F7_rank_first_at_absolute_grid": first_full_abs,
        "standard_basis_b1_parseval_share_of_nonDC": hamming["1"]["share_of_nonDC_parseval"],
        "max_over_F7_bases_b1_parseval_share_of_nonDC": best_b1_share,
        "heavy_energy_share_of_nonDC_at_abs_threshold_0.2M": e20["energy_share_of_nonDC"],
        "dominant_character_three_consecutive_cosets_share": dom["best_three_consecutive_cosets_share"],
    }
    return out


def main():
    datasets = {}
    for name, fname, d, role in DATASETS:
        path = INPUTS / fname
        ver, uniq = verify_zero_conflict(path, d)
        ver["role"] = role
        # Optional provenance check against the sibling staged data directory.
        sib = SIBLING_DATA / fname
        if sib.exists():
            ver["sibling_data_sha256"] = hashlib.sha256(sib.read_bytes()).hexdigest()
            ver["sibling_data_sha256_matches_local_copy"] = (
                ver["sibling_data_sha256"] == ver["sha256"]
            )
        diag = fourier_diagnostics(name, path, d, uniq)
        diag["exact_verification"] = ver
        datasets[name] = diag

    output = {
        "agent": "p4-w19",
        "pod": "pod4_witness",
        "subteam": "fourier_bohr_diagnostics_highd",
        "status": "numerical (DFT floats with reported residuals); exact verification is exact integer arithmetic",
        "definitions": {
            "group": "G = Z_7^d, coordinates modulo 7",
            "indicator": "x(v)=1 if v in I else 0",
            "DFT": "hat{x}(k)=sum_{v in I} exp(+2*pi*i*(k.v)/7), k in Z_7^d; magnitudes same as numpy fftn (negative sign) under k -> -k",
            "Parseval": "sum_k |hat{x}(k)|^2 = 7^d * M; nonDC energy = 7^d*M - M^2",
            "hamming_weight": "b(k)=#{j : k_j != 0}; B_b={k: b(k)=b}; B_0={0,+-1,+-2}^d = residues {0,1,2,5,6} per coordinate",
            "heavy_support": "S_tau={k: |hat{x}(k)| >= tau}; F7-rank is rank over F_7 of the modes k as row vectors in F_7^d",
            "L4": "sum_k |hat{x}(k)|^4 = 7^d * E_add (additive energy); normalized as L4/M^2 and E_add/M^3",
            "effective_support": "H=-sum p_k log p_k with p_k=|hat{x}(k)|^2/(7^d M); effective support = exp(H)",
            "three_consecutive_cosets": "for character k, n_c=#{v in I: k.v=c mod 7} over c in Z_7; T(k)=max_c (n_{c-1}+n_c+n_{c+1})/M",
            "best_F7_linear_basis_b1": "max over F7-bases f_1..f_d of sum_i sum_{a=1}^6 |hat{x}(a f_i)|^2/(7^d M-M^2), i.e. the largest possible b=1 Parseval share after any F7-linear change of dual coordinates",
        },
        "datasets": datasets,
        "summary_table": {
            name: {
                "d": ds["d"],
                "M": ds["M"],
                "sha256": ds["exact_verification"]["sha256"],
                "zero_conflict_pass": ds["exact_verification"]["pass_zero_conflicts_unique_in_range"],
                "conflicting_pairs": ds["exact_verification"]["conflicting_pairs_exact"],
                "rate_M_pow_one_over_d": ds["exact_verification"]["rate_M_pow_one_over_d"],
                "parseval_rel_residual": ds["parseval"]["rel_residual"],
                "max_nonDC_abs_hat_over_M": ds["max_mode"]["max_nonDC_abs_hat_over_M"],
                "b1_share_nonDC_standard_basis": ds["hamming_weight_mass"]["1"]["share_of_nonDC_parseval"],
                "heavy_energy_share_nonDC_at_0.2M": ds["map_claim_checks"]["heavy_energy_share_of_nonDC_at_abs_threshold_0.2M"],
                "heavy_full_rank_first_abs_grid": ds["map_claim_checks"]["heavy_support_full_F7_rank_first_at_absolute_grid"],
                "max_over_F7_bases_b1_share_nonDC": ds["map_claim_checks"]["max_over_F7_bases_b1_parseval_share_of_nonDC"],
                "dominant_character_three_consec_share": ds["map_claim_checks"]["dominant_character_three_consecutive_cosets_share"],
            }
            for name, ds in datasets.items()
        },
    }
    print(json.dumps(output, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
