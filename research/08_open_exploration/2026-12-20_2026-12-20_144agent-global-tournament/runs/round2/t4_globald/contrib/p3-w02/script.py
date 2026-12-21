#!/usr/bin/env python3
"""Round 2 (T-4) p3-w02: canonical Fourier/Bohr diagnostics on the CORRECTED
record benchmark, with d=6 M=1118 replacing M=1109.

Canonical benchmark (five codes):
  d=4 M=108   txt   research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt
  d=5 M=367   txt   research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt
  d=6 M=1118  txt   runs/round1/pod4_witness/data/d6_stage25_1118.txt
                    (leading '#' comment line skipped; identical vertex set to the
                     JSON champion research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json)
  d=7 M=3670  json  research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json
  d=7 M=3686  txt   research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt

Side-by-side records (not canonical, reported separately):
  d=6 M=1109  txt   the Round-1 benchmark that is replaced
  d=6 M=1118  txt   the second distinct M=1118 file (cycle2) for robustness

Convention (identical to Round-1 p3-w02 / exp111):
  x indicator on Z_7^d, xhat = numpy.fft.fftn(x) UNNORMALISED,
  B_0 = {0,+-1,+-2}^d = {0,1,2,5,6}^d, outside coordinate = +-3 = {3,4},
  b(chi) = number of coordinates in {3,4};
  non-principal fractions exclude chi=0 and divide by sum_{chi!=0}|xhat|^2.
  heavy b=1: b(chi)=1 and |xhat|/M >= 0.25.
  L4 = sum_chi |xhat|^4 / M^4 (includes the principal contribution 1).
  spectral entropy: p(chi)=|xhat|^2/sum_{chi'!=0}|xhat|^2 over all 7^d-1
    non-principal chi; H=-sum p log p (nats); D=(log(7^d-1)-H)/d (nats/coord),
    matching Round-1 P3-SPEC-ENTROPY.
  slab: fix ONE coordinate j to a cyclic window {c,c+1,c+2} mod 7; max over j,c.
  Hamming-shell shares: mass fraction by b=0..d; cumulative b=1..3.

Exact arithmetic: integer autocorrelation r(e) from ifft(|xhat|^2) gives the
exact adjacent-pair count and additive energy E_add=sum_e r(e)^2, hence exact
rational L4=7^d E_add/M^4. Independence of every code is verified here.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
stdout is one JSON object (the contents of output.json).
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# p3-w02 -> contrib -> t4_globald -> round2 -> runs -> campaign -> 08_open_exploration -> research -> repo
REPO = os.path.abspath(os.path.join(HERE, *([os.pardir] * 8)))
CAMP = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
SEEDS_DIR = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
JSON_3670 = "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
POD4_DATA = CAMP + "/runs/round1/pod4_witness/data"
JSON_1118 = "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json"

CANONICAL_RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt", "role": "canonical",
     "relpath": SEEDS_DIR + "/seed_d4_108.txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt", "role": "canonical",
     "relpath": SEEDS_DIR + "/seed_d5_367.txt"},
    {"name": "M1118_d6", "d": 6, "M": 1118, "kind": "txt", "role": "canonical",
     "relpath": POD4_DATA + "/d6_stage25_1118.txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670", "role": "canonical",
     "relpath": JSON_3670},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt", "role": "canonical",
     "relpath": SEEDS_DIR + "/seed_d7_3686.txt"},
]
SIDE_RECORDS = [
    {"name": "M1109_d6_old", "d": 6, "M": 1109, "kind": "txt", "role": "side_old",
     "relpath": SEEDS_DIR + "/seed_d6_1109.txt"},
    {"name": "M1118_d6_cycle2", "d": 6, "M": 1118, "kind": "txt", "role": "side_alt1118",
     "relpath": POD4_DATA + "/d6_stage25_1118_cycle2.txt"},
]
HEAVY_THRESHOLD = 0.25

# Round-1 P3-SPEC-ENTROPY reference values (README, agent p3-w07) used only as
# a reproduction check for the shared records and the old d6 M1109 code.
ROUND1_ENTROPY_REF = {
    "M108_d4": {"H_nats": 5.905722271419988, "D_per_coord": 0.46937543622901234},
    "M367_d5": {"H_nats": 7.371244859432096, "D_per_coord": 0.4716492770112136},
    "M1109_d6_old": {"H_nats": 9.72595175486191, "D_per_coord": 0.32491677326234897},
    "M3670_d7": {"H_nats": 10.078019555337729, "D_per_coord": 0.5061928962547212},
    "M3686_d7": {"H_nats": 10.877915810082065, "D_per_coord": 0.391922002719816},
}


def sha256_of(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_points(record: dict) -> tuple[list[tuple[int, ...]], dict]:
    """Load coordinates directly from the staged file; skip '#' comment lines."""
    d = int(record["d"])
    M = int(record["M"])
    path = os.path.join(REPO, record["relpath"])
    info: dict = {"relpath": record["relpath"], "sha256": sha256_of(path),
                  "exists": os.path.isfile(path)}
    if not info["exists"]:
        raise FileNotFoundError(path)
    comments: list[str] = []
    if record["kind"] == "txt":
        pts: list[tuple[int, ...]] = []
        raw_rows = 0
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                stripped = line.strip()
                if not stripped:
                    continue
                if stripped.startswith("#"):
                    comments.append(stripped)
                    continue
                toks = stripped.split()
                if len(toks) != d:
                    raise ValueError(f"bad coordinate line in {path}: {line!r}")
                raw_rows += 1
                pts.append(tuple(int(t) % 7 for t in toks))
        info["format"] = "txt: optional '#' comment lines skipped, then one d-tuple per line"
        info["comment_lines"] = comments
        info["comment_line_count"] = len(comments)
        info["coordinate_rows"] = raw_rows
    elif record["kind"] == "json3670":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON seed header mismatch")
        info["format"] = "json: vertices list, d, size"
        info["json_size_field"] = int(obj["size"])
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    else:
        raise ValueError(f"unknown record kind {record['kind']!r}")
    if len(pts) != M:
        raise ValueError(f"{record['name']}: expected M={M}, got {len(pts)}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"{record['name']}: duplicate points")
    info["parsed_count"] = len(pts)
    info["unique_count"] = len(set(pts))
    info["comment_line_count"] = len(comments)
    return pts, info


def indicator_grid(pts: list[tuple[int, ...]], d: int) -> np.ndarray:
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        if min(p) < 0 or max(p) > 6:
            raise ValueError("point outside Z_7^d")
        if x[p] != 0.0:
            raise ValueError(f"duplicate point {p}")
        x[p] = 1.0
    return x


def f7_rank(rows: list[tuple[int, ...]], d: int) -> int:
    """Exact Gaussian-elimination rank over F_7."""
    mat = [[int(v) % 7 for v in r] for r in rows]
    rank = 0
    for col in range(d):
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][col] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col] % 7, -1, 7)
        mat[rank] = [(v * inv) % 7 for v in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][col] % 7 != 0:
                f = mat[i][col] % 7
                mat[i] = [(mat[i][j] - f * mat[rank][j]) % 7 for j in range(d)]
        rank += 1
    return rank


def analyze(record: dict) -> dict:
    d = int(record["d"])
    M = int(record["M"])
    pts, input_info = load_points(record)
    n = 7 ** d
    x = indicator_grid(pts, d)

    xh = np.fft.fftn(x)
    a = np.abs(xh)
    a2 = a * a
    a_flat = a.ravel()
    a2_flat = a2.ravel()
    tot2 = float(a2.sum())
    principal2 = float(a2[(0,) * d])
    np2 = tot2 - principal2

    # --- exact integer autocorrelation / independence / additive energy ----
    r_float = np.fft.ifftn(np.abs(xh) ** 2).real
    r_int = np.rint(r_float).astype(np.int64)
    r_round_err = float(np.max(np.abs(r_float - r_int)))
    if r_round_err > 1e-5:
        raise ValueError(f"autocorrelation not integral: max err {r_round_err}")
    if int(r_int.sum()) != M * M or int(r_int[(0,) * d]) != M:
        raise ValueError("autocorrelation sum / r(0) check failed")
    neighbor_sum = 0
    for e in itertools.product((0, 1, 6), repeat=d):
        neighbor_sum += int(r_int[e])
    bad = neighbor_sum - M
    if bad < 0 or bad % 2 != 0:
        raise ValueError("adjacent-pair count invalid")
    E_add = int(np.sum(r_int * r_int))
    l4_exact = Fraction(n * E_add, M ** 4)
    l4_float = float((a2 * a2).sum() / float(M) ** 4)
    l4_exact_float = float(l4_exact)

    # --- b(chi) and coordinate grids ---------------------------------------
    g = np.indices((7,) * d, dtype=np.int8)
    out = ((g == 3) | (g == 4)).sum(axis=0).astype(np.int16)
    zero = np.zeros((7,) * d, dtype=bool)
    zero[(0,) * d] = True
    nz_flat = (~zero).ravel()
    out_flat = out.ravel()

    mass_total_by_b = []
    mass_nonprincipal_by_b = []
    for bval in range(d + 1):
        mask = out == bval
        mass_total_by_b.append(float(a2[mask].sum()) / tot2)
        mass_nonprincipal_by_b.append(float(a2[mask & ~zero].sum()) / np2)
    b1_nonprincipal = mass_nonprincipal_by_b[1]
    b0_nonprincipal = mass_nonprincipal_by_b[0]
    b0_total = mass_total_by_b[0]
    b0_nonprincipal_over_total = float((mass_nonprincipal_by_b[0] * np2) / tot2)
    b123_nonprincipal = float(sum(mass_nonprincipal_by_b[1:min(4, d + 1)]))
    b123_total = float(sum(mass_total_by_b[1:min(4, d + 1)]))

    # --- top modes ----------------------------------------------------------
    masked_a = np.where(zero, -1.0, a).ravel()
    order_np = np.argsort(-masked_a, kind="stable")
    top6_nonprincipal = []
    for i in [int(j) for j in order_np[:6]]:
        freq = tuple(int(q) for q in np.unravel_index(i, a.shape))
        top6_nonprincipal.append({
            "freq": list(freq),
            "abs_xhat_over_M": float(a_flat[i] / M),
            "b": int(out_flat[i]),
            "nonprincipal_mass_fraction": float(a2_flat[i] / np2),
            "phase_rad": float(np.angle(xh.ravel()[i])),
        })
    order_all = np.argsort(-a_flat, kind="stable")
    top6_all = []
    for i in [int(j) for j in order_all[:6]]:
        freq = tuple(int(q) for q in np.unravel_index(i, a.shape))
        top6_all.append({
            "freq": list(freq),
            "abs_xhat_over_M": float(a_flat[i] / M),
            "b": int(out_flat[i]),
            "total_mass_fraction": float(a2_flat[i] / tot2),
        })
    shells: list[dict] = []
    accepted: list[int] = []
    for i in order_np:
        i = int(i)
        mag = float(a_flat[i] / M)
        if any(abs(mag - float(a_flat[j] / M)) <= 1e-7 for j in accepted):
            continue
        accepted.append(i)
        freq = tuple(int(q) for q in np.unravel_index(i, a.shape))
        mult = int(np.sum(np.abs(a_flat / M - mag) <= 1e-7))
        shells.append({"freq": list(freq), "abs_xhat_over_M": mag,
                       "b": int(out_flat[i]), "multiplicity_within_1e-7": mult})
        if len(shells) >= 6:
            break
    max_nonprin_idx = int(order_np[0])
    max_nonprin = float(a_flat[max_nonprin_idx] / M)
    max_nonprin_freq = [int(q) for q in np.unravel_index(max_nonprin_idx, a.shape)]

    # --- heavy b=1 modes and F_7 rank --------------------------------------
    heavy_idx = np.nonzero(((out == 1) & (a >= HEAVY_THRESHOLD * M)).ravel())[0]
    heavy_modes = sorted(tuple(int(q) for q in np.unravel_index(int(i), a.shape))
                         for i in heavy_idx)
    heavy_rank = f7_rank(heavy_modes, d)
    heavy_count = len(heavy_modes)

    # --- 3-consecutive-coset slabs -----------------------------------------
    best_frac = -1.0
    best_total = -1.0
    best_j = -1
    best_c = -1
    per_coord_max: list[float] = []
    per_coord_best_window: list[list[int]] = []
    for j in range(d):
        gj = g[j].ravel()
        coord_best = -1.0
        coord_best_c = -1
        for c in range(7):
            window = (c, (c + 1) % 7, (c + 2) % 7)
            in_slab = (gj == window[0]) | (gj == window[1]) | (gj == window[2])
            slab_mass = float(a2_flat[in_slab].sum())
            slab_mass_nonprin = slab_mass - principal2 if 0 in window else slab_mass
            frac = slab_mass_nonprin / np2
            frac_total = slab_mass / tot2
            if frac > coord_best:
                coord_best = frac
                coord_best_c = c
            if frac > best_frac:
                best_frac = frac
                best_total = frac_total
                best_j = j
                best_c = c
        per_coord_max.append(float(coord_best))
        per_coord_best_window.append([int(coord_best_c), int((coord_best_c + 1) % 7),
                                      int((coord_best_c + 2) % 7)])
    same_window_union = []
    union_best = -1.0
    union_best_c = -1
    for c in range(7):
        window = (c, (c + 1) % 7, (c + 2) % 7)
        union_mask = np.zeros(n, dtype=bool)
        for j in range(d):
            gj = g[j].ravel()
            union_mask |= (gj == window[0]) | (gj == window[1]) | (gj == window[2])
        frac = float(a2_flat[union_mask & nz_flat].sum() / np2)
        same_window_union.append({
            "window": [int(window[0]), int(window[1]), int(window[2])],
            "nonprincipal_mass_fraction": frac,
        })
        if frac > union_best:
            union_best = frac
            union_best_c = c

    # --- spectral entropy (Round-1 P3-SPEC-ENTROPY convention) --------------
    p = a2_flat[nz_flat] / np2
    p_pos = p[p > 0.0]
    H_nats = float(-math.fsum(float(pi) * math.log(float(pi)) for pi in p_pos))
    H_bits = H_nats / math.log(2.0)
    log_modes = math.log(n - 1)
    D_per_coord = float((log_modes - H_nats) / d)
    normalized_entropy = float(H_nats / log_modes)
    spectral_ipr = float(np.sum(p * p))
    effective_support = float(math.exp(H_nats))
    entropy_info = {
        "definition": "p(chi)=|xhat|^2/sum_{chi'!=0}|xhat|^2 over all 7^d-1 non-principal chi; H=-sum p log p (nats); D=(log(7^d-1)-H)/d nats/coord",
        "num_nonprincipal_modes": int(n - 1),
        "num_positive_probability_modes": int(p_pos.size),
        "H_nats": H_nats,
        "H_bits": H_bits,
        "log_num_nonprincipal_modes_nats": float(log_modes),
        "normalized_entropy_H_over_log_modes": normalized_entropy,
        "spectral_entropy_flatness_deficit_total_nats": float(log_modes - H_nats),
        "spectral_entropy_flatness_deficit_per_coord_nats": D_per_coord,
        "spectral_ipr_sum_p2": spectral_ipr,
        "participation_ratio_1_over_ipr": float(1.0 / spectral_ipr),
        "effective_support_exp_H": effective_support,
    }
    ref = ROUND1_ENTROPY_REF.get(record["name"])
    if ref is not None:
        entropy_info["round1_reference_H_nats"] = ref["H_nats"]
        entropy_info["round1_reference_D_per_coord"] = ref["D_per_coord"]
        entropy_info["abs_diff_H_vs_round1"] = float(abs(H_nats - ref["H_nats"]))
        entropy_info["abs_diff_D_vs_round1"] = float(abs(D_per_coord - ref["D_per_coord"]))
        entropy_info["matches_round1_reference_within_1e-10"] = bool(
            abs(H_nats - ref["H_nats"]) <= 1e-10
            and abs(D_per_coord - ref["D_per_coord"]) <= 1e-10
        )

    return {
        "name": record["name"],
        "role": record["role"],
        "d": d,
        "M": M,
        "n": n,
        "M_root": float(M ** (1.0 / d)),
        "input": input_info,
        "independence_audit": {
            "size": M,
            "unique": len(set(pts)),
            "independent": bad == 0,
            "adjacent_pairs": bad // 2,
            "neighbor_autocorrelation_sum": int(neighbor_sum),
            "autocorrelation_rounding_max_abs_error": r_round_err,
            "autocorrelation_sum_equals_M_squared": bool(int(r_int.sum()) == M * M),
            "autocorrelation_at_zero_equals_M": bool(int(r_int[(0,) * d]) == M),
        },
        "parseval": {
            "total_squared_mass": tot2,
            "expected_n_times_M": float(n * M),
            "relative_error": float(tot2 / (n * M) - 1.0),
            "principal_squared_mass": principal2,
            "nonprincipal_squared_mass": np2,
        },
        "principal_mass_fraction": float(principal2 / tot2),
        "nonprincipal_mass_fraction": float(np2 / tot2),
        "mass_fraction_by_b_total": [float(v) for v in mass_total_by_b],
        "mass_fraction_by_b_nonprincipal": [float(v) for v in mass_nonprincipal_by_b],
        "mass_fraction_by_b_total_sum": float(sum(mass_total_by_b)),
        "mass_fraction_by_b_nonprincipal_sum": float(sum(mass_nonprincipal_by_b)),
        "hamming_shell_shares_total": {str(b): float(v) for b, v in enumerate(mass_total_by_b)},
        "hamming_shell_shares_nonprincipal": {str(b): float(v) for b, v in enumerate(mass_nonprincipal_by_b)},
        "nonprincipal_b1_mass_fraction": float(b1_nonprincipal),
        "b0_nonprincipal_mass_fraction": float(b0_nonprincipal),
        "b0_nonprincipal_mass_fraction_over_total": float(b0_nonprincipal_over_total),
        "b0_total_mass_fraction": float(b0_total),
        "b1_to_b3_mass_fraction_nonprincipal": b123_nonprincipal,
        "b1_to_b3_mass_fraction_total": b123_total,
        "top6_nonprincipal_modes": top6_nonprincipal,
        "top6_all_modes": top6_all,
        "top6_distinct_nonprincipal_shells": shells,
        "max_nonprincipal_abs_xhat_over_M": max_nonprin,
        "max_nonprincipal_freq": max_nonprin_freq,
        "l4_additive_energy": {
            "note": "L4 includes the principal mode contribution |xhat(0)|^4/M^4 = 1; non-principal L4 = L4 - 1",
            "sum_abs_xhat4_over_M4_float": l4_float,
            "nonprincipal_sum_abs_xhat4_over_M4_float": float(l4_float - 1.0),
            "sum_abs_xhat4_over_M4_exact_rational": f"{l4_exact.numerator}/{l4_exact.denominator}",
            "exact_numerator": int(l4_exact.numerator),
            "exact_denominator": int(l4_exact.denominator),
            "float_from_exact_rational": l4_exact_float,
            "float_minus_exact": float(l4_float - l4_exact_float),
            "additive_energy_E_add_exact": E_add,
        },
        "heavy_b1": {
            "threshold_abs_xhat_over_M_ge": HEAVY_THRESHOLD,
            "count": int(heavy_count),
            "f7_rank": int(heavy_rank),
            "full_rank_equals_d": bool(heavy_rank == d),
            "rank_fraction_of_full": f"{heavy_rank}/{d}",
            "modes": [list(m) for m in heavy_modes],
        },
        "three_consecutive_coset_slab": {
            "definition": "fix one coordinate j to a cyclic window {c,c+1,c+2} mod 7; max over j in 0..d-1 and c in 0..6; denominator = non-principal squared mass",
            "max_nonprincipal_mass_fraction": float(best_frac),
            "max_total_mass_fraction": float(best_total),
            "argmax_coordinate_j": int(best_j),
            "argmax_window": [int(best_c), int((best_c + 1) % 7), int((best_c + 2) % 7)],
            "per_coordinate_max_nonprincipal_mass_fraction": per_coord_max,
            "per_coordinate_best_window": per_coord_best_window,
            "sensitivity_union_over_all_coordinates_same_window": {
                "definition": "union over j=0..d-1 of {chi : chi_j in one common cyclic 3-window}; max over the 7 windows; denominator = non-principal squared mass",
                "max_nonprincipal_mass_fraction": float(union_best),
                "argmax_start_c": int(union_best_c),
                "by_start_c": same_window_union,
            },
        },
        "spectral_entropy": entropy_info,
    }


def m1118_identity_check(txt_record: dict, json_relpath: str, json_d: int, json_M: int) -> dict:
    """Verify the pod4 M=1118 txt (comments skipped) equals the JSON champion as a set."""
    txt_pts, txt_info = load_points(txt_record)
    jpath = os.path.join(REPO, json_relpath)
    with open(jpath, "r", encoding="utf-8") as fh:
        obj = json.load(fh)
    if int(obj["d"]) != json_d or len(obj["vertices"]) != int(obj["size"]) or int(obj["size"]) != json_M:
        raise ValueError("JSON champion header mismatch")
    json_pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    st, sj = set(txt_pts), set(json_pts)
    return {
        "txt_relpath": txt_record["relpath"],
        "txt_sha256": txt_info["sha256"],
        "txt_coordinate_rows": txt_info["coordinate_rows"],
        "txt_comment_lines": txt_info["comment_line_count"],
        "json_relpath": json_relpath,
        "json_sha256": sha256_of(jpath),
        "json_vertices": len(json_pts),
        "json_size_field": int(obj["size"]),
        "same_vertex_set_as_json_champion": bool(st == sj),
        "symmetric_difference_count": int(len(st ^ sj)),
        "identical_row_order": bool(txt_pts == json_pts),
    }


def compare_pair(old: dict, new: dict) -> dict:
    """Side-by-side fields and new-minus-old deltas: old M1109 vs new M1118."""
    def diff(a, b):
        return float(b) - float(a)

    old_np_b = old["mass_fraction_by_b_nonprincipal"]
    new_np_b = new["mass_fraction_by_b_nonprincipal"]
    old_t_b = old["mass_fraction_by_b_total"]
    new_t_b = new["mass_fraction_by_b_total"]
    common = {
        "nonprincipal_b1_mass_fraction": diff(old["nonprincipal_b1_mass_fraction"], new["nonprincipal_b1_mass_fraction"]),
        "max_nonprincipal_abs_xhat_over_M": diff(old["max_nonprincipal_abs_xhat_over_M"], new["max_nonprincipal_abs_xhat_over_M"]),
        "L4": diff(old["l4_additive_energy"]["sum_abs_xhat4_over_M4_float"], new["l4_additive_energy"]["sum_abs_xhat4_over_M4_float"]),
        "single_coord_3coset_slab_max": diff(
            old["three_consecutive_coset_slab"]["max_nonprincipal_mass_fraction"],
            new["three_consecutive_coset_slab"]["max_nonprincipal_mass_fraction"],
        ),
        "b1_to_b3_nonprincipal": diff(old["b1_to_b3_mass_fraction_nonprincipal"], new["b1_to_b3_mass_fraction_nonprincipal"]),
        "H_nats": diff(old["spectral_entropy"]["H_nats"], new["spectral_entropy"]["H_nats"]),
        "D_per_coord": diff(
            old["spectral_entropy"]["spectral_entropy_flatness_deficit_per_coord_nats"],
            new["spectral_entropy"]["spectral_entropy_flatness_deficit_per_coord_nats"],
        ),
        "spectral_ipr_sum_p2": diff(old["spectral_entropy"]["spectral_ipr_sum_p2"], new["spectral_entropy"]["spectral_ipr_sum_p2"]),
        "principal_mass_fraction": diff(old["principal_mass_fraction"], new["principal_mass_fraction"]),
        "additive_energy_E_add_exact": int(new["l4_additive_energy"]["additive_energy_E_add_exact"]) - int(old["l4_additive_energy"]["additive_energy_E_add_exact"]),
    }
    return {
        "old_record": old["name"],
        "new_record": new["name"],
        "old_M": old["M"],
        "new_M": new["M"],
        "row": {
            key: {"old_1109": old_val, "new_1118": new_val, "delta_new_minus_old": delta}
            for key, old_val, new_val, delta in [
                ("nonprincipal_b1_mass_fraction", old["nonprincipal_b1_mass_fraction"], new["nonprincipal_b1_mass_fraction"], common["nonprincipal_b1_mass_fraction"]),
                ("max_nonprincipal_abs_xhat_over_M", old["max_nonprincipal_abs_xhat_over_M"], new["max_nonprincipal_abs_xhat_over_M"], common["max_nonprincipal_abs_xhat_over_M"]),
                ("L4", old["l4_additive_energy"]["sum_abs_xhat4_over_M4_float"], new["l4_additive_energy"]["sum_abs_xhat4_over_M4_float"], common["L4"]),
                ("heavy_b1_count", old["heavy_b1"]["count"], new["heavy_b1"]["count"], new["heavy_b1"]["count"] - old["heavy_b1"]["count"]),
                ("heavy_b1_f7_rank", old["heavy_b1"]["f7_rank"], new["heavy_b1"]["f7_rank"], new["heavy_b1"]["f7_rank"] - old["heavy_b1"]["f7_rank"]),
                ("single_coord_3coset_slab_max", old["three_consecutive_coset_slab"]["max_nonprincipal_mass_fraction"], new["three_consecutive_coset_slab"]["max_nonprincipal_mass_fraction"], common["single_coord_3coset_slab_max"]),
                ("b1_to_b3_mass_fraction_nonprincipal", old["b1_to_b3_mass_fraction_nonprincipal"], new["b1_to_b3_mass_fraction_nonprincipal"], common["b1_to_b3_nonprincipal"]),
                ("H_nats", old["spectral_entropy"]["H_nats"], new["spectral_entropy"]["H_nats"], common["H_nats"]),
                ("D_per_coord", old["spectral_entropy"]["spectral_entropy_flatness_deficit_per_coord_nats"], new["spectral_entropy"]["spectral_entropy_flatness_deficit_per_coord_nats"], common["D_per_coord"]),
                ("spectral_ipr_sum_p2", old["spectral_entropy"]["spectral_ipr_sum_p2"], new["spectral_entropy"]["spectral_ipr_sum_p2"], common["spectral_ipr_sum_p2"]),
                ("principal_mass_fraction", old["principal_mass_fraction"], new["principal_mass_fraction"], common["principal_mass_fraction"]),
            ]
        },
        "mass_fraction_by_b_nonprincipal": {
            str(b): {"old_1109": old_np_b[b] if b < len(old_np_b) else 0.0,
                      "new_1118": new_np_b[b] if b < len(new_np_b) else 0.0,
                      "delta": (new_np_b[b] if b < len(new_np_b) else 0.0) - (old_np_b[b] if b < len(old_np_b) else 0.0)}
            for b in range(max(len(old_np_b), len(new_np_b)))
        },
        "mass_fraction_by_b_total": {
            str(b): {"old_1109": old_t_b[b] if b < len(old_t_b) else 0.0,
                      "new_1118": new_t_b[b] if b < len(new_t_b) else 0.0,
                      "delta": (new_t_b[b] if b < len(new_t_b) else 0.0) - (old_t_b[b] if b < len(old_t_b) else 0.0)}
            for b in range(max(len(old_t_b), len(new_t_b)))
        },
        "old_top6_nonprincipal": old["top6_nonprincipal_modes"],
        "new_top6_nonprincipal": new["top6_nonprincipal_modes"],
    }


def round1_crosscheck(records: list[dict]) -> dict:
    """Compare unchanged shared records (d4,d5,d7) against Round-1 output.json."""
    path = os.path.abspath(os.path.join(
        HERE, "..", "..", "..", "..", "round1", "pod3_globald", "workers_lead", "p3-w02", "output.json"))
    if not os.path.isfile(path):
        return {"available": False, "path": path}
    with open(path, "r", encoding="utf-8") as fh:
        old = {r["name"]: r for r in json.load(fh)["records"]}
    results = {}
    for r in records:
        name = r["name"]
        if name in ("M1118_d6",):
            continue
        if name not in old:
            results[name] = {"present_in_round1_p3w02_output": False}
            continue
        o = old[name]
        pairs = {
            "nonprincipal_b1_mass_fraction": (o["nonprincipal_b1_mass_fraction"], r["nonprincipal_b1_mass_fraction"]),
            "max_nonprincipal_abs_xhat_over_M": (o["max_nonprincipal_abs_xhat_over_M"], r["max_nonprincipal_abs_xhat_over_M"]),
            "L4": (o["l4_additive_energy"]["sum_abs_xhat4_over_M4_float"], r["l4_additive_energy"]["sum_abs_xhat4_over_M4_float"]),
            "slab_max": (o["three_consecutive_coset_slab"]["max_nonprincipal_mass_fraction"], r["three_consecutive_coset_slab"]["max_nonprincipal_mass_fraction"]),
        }
        diffs = {k: float(abs(a - b)) for k, (a, b) in pairs.items()}
        arrays_equal = (
            o["mass_fraction_by_b_total"] == r["mass_fraction_by_b_total"]
            and o["mass_fraction_by_b_nonprincipal"] == r["mass_fraction_by_b_nonprincipal"]
            and o["heavy_b1"]["count"] == r["heavy_b1"]["count"]
            and o["heavy_b1"]["f7_rank"] == r["heavy_b1"]["f7_rank"]
        )
        results[name] = {
            "present_in_round1_p3w02_output": True,
            "max_abs_diff_scalar_fields": float(max(diffs.values())),
            "scalar_diffs": diffs,
            "b_mass_arrays_heavy_count_and_rank_identical": bool(arrays_equal),
            "bit_identical": bool(max(diffs.values()) == 0.0 and arrays_equal),
        }
    return {"available": True, "path": "round1/pod3_globald/workers_lead/p3-w02/output.json (read-only)",
            "per_shared_record": results}


def main() -> None:
    canonical = [analyze(r) for r in CANONICAL_RECORDS]
    side = [analyze(r) for r in SIDE_RECORDS]
    by_name = {r["name"]: r for r in canonical + side}
    idcheck = m1118_identity_check(CANONICAL_RECORDS[2], JSON_1118, 6, 1118)

    # Set relations of the three d=6 codes (helpful context for the correction).
    def pts_set(relpath, kind, d):
        return set(_load_count(relpath, kind, d))

    def _load_count(relpath, kind, d):
        path = os.path.join(REPO, relpath)
        if kind == "json3670":
            with open(path, "r", encoding="utf-8") as fh:
                obj = json.load(fh)
            return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
        out = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if s and not s.startswith("#"):
                    out.append(tuple(int(t) % 7 for t in s.split()))
        return out

    s1118 = pts_set(POD4_DATA + "/d6_stage25_1118.txt", "txt", 6)
    s1109 = pts_set(SEEDS_DIR + "/seed_d6_1109.txt", "txt", 6)
    scycle2 = pts_set(POD4_DATA + "/d6_stage25_1118_cycle2.txt", "txt", 6)
    set_relations = {
        "M1118_champion_vs_M1109": {
            "intersection": len(s1118 & s1109),
            "union": len(s1118 | s1109),
            "M1118_only": len(s1118 - s1109),
            "M1109_only": len(s1109 - s1118),
        },
        "M1118_champion_vs_M1118_cycle2": {
            "intersection": len(s1118 & scycle2),
            "union": len(s1118 | scycle2),
            "M1118_champion_only": len(s1118 - scycle2),
            "M1118_cycle2_only": len(scycle2 - s1118),
        },
    }

    old = by_name["M1109_d6_old"]
    new = by_name["M1118_d6"]
    side_by_side = compare_pair(old, new)
    cycle2_pair = compare_pair(old, by_name["M1118_d6_cycle2"])

    # Trend / conclusion checks on canonical codes.
    b1_seq = [by_name[n]["nonprincipal_b1_mass_fraction"] for n in ("M108_d4", "M367_d5", "M1118_d6", "M3686_d7")]
    max_seq = {r["name"]: r["max_nonprincipal_abs_xhat_over_M"] for r in canonical}
    concl = {
        "canonical_codes_order": [r["name"] for r in canonical],
        "d4_d5_d7_shared_with_round1_unchanged": round1_crosscheck(canonical),
        "b1_nonprincipal_sequence_d4_d5_d6new_d7_M3686": b1_seq,
        "b1_share_monotone_strictly_decreasing_d4_to_d7": bool(all(b1_seq[i] > b1_seq[i + 1] for i in range(len(b1_seq) - 1))),
        "d4_to_d7_b1_share_63p4_to_24p2_survives": bool(abs(100.0 * b1_seq[0] - 63.42400396538367) < 1e-9 and abs(100.0 * b1_seq[-1] - 24.18648521821767) < 1e-9 and b1_seq[-1] > 0.24 and b1_seq[-1] < 0.242),
        "all_canonical_heavy_b1_full_f7_rank_d_over_d": {r["name"]: r["heavy_b1"]["full_rank_equals_d"] for r in canonical},
        "max_abs_xhat_over_M_values": max_seq,
        "max_abs_xhat_in_0p65_0p71_except_M3670": {
            r["name"]: bool(0.65 <= r["max_nonprincipal_abs_xhat_over_M"] <= 0.71) for r in canonical
        },
        "literal_single_coordinate_slab_below_50pct_all": {
            r["name"]: bool(r["three_consecutive_coset_slab"]["max_nonprincipal_mass_fraction"] < 0.5) for r in canonical
        },
        "b1_to_b3_hamming_shells_in_88_to_93pct_all": {
            r["name"]: bool(0.88 <= r["b1_to_b3_mass_fraction_nonprincipal"] <= 0.93) for r in canonical
        },
        "b1_to_b3_hamming_shells_percent": {
            r["name"]: 100.0 * r["b1_to_b3_mass_fraction_nonprincipal"] for r in canonical
        },
        "spectral_entropy_D_per_coord": {
            r["name"]: r["spectral_entropy"]["spectral_entropy_flatness_deficit_per_coord_nats"] for r in canonical
        },
        "spectral_entropy_H_nats": {
            r["name"]: r["spectral_entropy"]["H_nats"] for r in canonical
        },
        "d6_staged_min_entropy_margin_D6_changes_from_to": {
            "round1_M1109_D": 0.32491677326234897,
            "round2_M1118_D": new["spectral_entropy"]["spectral_entropy_flatness_deficit_per_coord_nats"],
            "delta": new["spectral_entropy"]["spectral_entropy_flatness_deficit_per_coord_nats"] - 0.32491677326234897,
        },
    }

    out = {
        "agent": "p3-w02",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "round": 2,
        "task": "Recompute canonical Fourier/Bohr diagnostics on the corrected benchmark (d=6 M=1118 replacing M=1109), with 1109-vs-1118 side-by-side",
        "status_label": "numerical Fourier diagnostics; integer counts/ranks/autocorrelation/independence exact",
        "finite_only_warning": "Finite-level diagnostics on fixed codes only. Not a Theta(C7) bound, no corridor movement, not a Species-1 gate candidate.",
        "convention": {
            "ring": "Z_7^d, x is the {0,1} indicator of the code",
            "fourier": "xhat = numpy.fft.fftn(x), unnormalised",
            "B_0": "{0,+-1,+-2}^d = {0,1,2,5,6}^d",
            "outside_coordinate": "+-3 = {3,4} mod 7",
            "b_chi": "number of coordinates of chi in {3,4}",
            "normalisation": "principal mode chi=0 excluded from all non-principal fractions; total fractions include it",
            "heavy_b1": "b(chi)=1 and |xhat(chi)|/M >= 0.25",
            "slab": "one coordinate fixed to a cyclic window of 3 consecutive residues; max over all coordinates/windows",
            "L4": "sum_chi |xhat(chi)|^4 / M^4 (float, includes principal=1); exact rational 7^d E_add/M^4",
            "spectral_entropy": "H=-sum p log p in nats over p=|xhat|^2/np2 on chi!=0; D=(log(7^d-1)-H)/d (Round-1 P3-SPEC-ENTROPY convention)",
            "python": "python3 -B -W error with numpy (float64 FFT)",
        },
        "round1_reference_entropy_checks": {
            name: {
                "reference_H_nats": ref["H_nats"],
                "reference_D_per_coord": ref["D_per_coord"],
                "computed_H_nats": by_name[name]["spectral_entropy"]["H_nats"] if name in by_name else None,
                "computed_D_per_coord": by_name[name]["spectral_entropy"]["spectral_entropy_flatness_deficit_per_coord_nats"] if name in by_name else None,
                "matches_within_1e-10": by_name[name]["spectral_entropy"].get("matches_round1_reference_within_1e-10") if name in by_name else None,
            }
            for name, ref in ROUND1_ENTROPY_REF.items()
        },
        "m1118_txt_vs_json_champion_identity": idcheck,
        "d6_set_relations": set_relations,
        "canonical_records": canonical,
        "side_records": side,
        "side_by_side_1109_vs_1118": side_by_side,
        "side_by_side_1109_vs_1118_cycle2": cycle2_pair,
        "round1_conclusions_after_correction": concl,
    }
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
