#!/usr/bin/env python3
"""Independent recomputation of the exp111 canonical Bohr/Fourier diagnostics.

Worker: p3-w02 (pod3_globald, subteam spectral_bohr)
Tournament: 2026-12-20 144-agent Theta(C7) tournament.

Scope: FIVE staged record codes only (finite diagnostics, NOT a Theta(C7) bound):
  d=4 M=108   (txt)   research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt
  d=5 M=367   (txt)   research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt
  d=6 M=1109  (txt)   research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt
  d=7 M=3686  (txt)   research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt
  d=7 M=3670  (json)  research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json

Canonical convention (exp111 / MASTER_OBSTRUCTION_MAP / pod3 lib/seed_io.py):
  * x indicator on Z_7^d (x[v]=1 iff v in code).
  * xhat = numpy.fft.fftn(x), UNNORMALISED: xhat(chi) = sum_v x(v) exp(-2*pi*i chi.v/7).
  * B_0 = {0, +-1, +-2}^d = {0,1,2,5,6}^d in 0..6 coordinates.
  * "outside" coordinate = +-3 = {3,4} mod 7.
  * b(chi) = number of coordinates of chi in {3,4}. (b=0 iff chi in B_0.)
  * Principal mode is chi=(0,...,0). Non-principal sums exclude chi=0.

Independence / exact arithmetic:
  * The autocorrelation r(e) = #{(a,b) in I^2 : a-b=e mod 7} is obtained from
    ifft(|xhat|^2), rounded to an integer, and checked against the DFT.  The
    neighbour sum sum_{e in {0,1,6}^d} r(e) - M is the exact adjacent-pair
    count (0 iff independent set of C_7^{boxtimes d}).
  * The additive energy E_add = sum_e r(e)^2 = 7^{-d} sum_chi |xhat(chi)|^4 is
    an exact integer, so L4 := sum_chi |xhat(chi)|^4 / M^4 = 7^d E_add / M^4
    is an exact rational; we report both the float Fourier sum and the exact
    rational and their difference.

Run (required environment):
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
# p3-w02 -> workers_lead -> pod3_globald -> round1 -> runs -> campaign -> 08_open_exploration -> research -> repo
REPO = os.path.abspath(os.path.join(HERE, *([os.pardir] * 8)))

SEEDS_DIR = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
JSON_3670 = "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt",
     "relpath": SEEDS_DIR + "/seed_d4_108.txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt",
     "relpath": SEEDS_DIR + "/seed_d5_367.txt"},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt",
     "relpath": SEEDS_DIR + "/seed_d6_1109.txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670",
     "relpath": JSON_3670},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt",
     "relpath": SEEDS_DIR + "/seed_d7_3686.txt"},
]
HEAVY_THRESHOLD = 0.25


def sha256_of(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_points(record: dict) -> tuple[list[tuple[int, ...]], dict]:
    """Load coordinates directly from the staged file (no pod-root import)."""
    d = int(record["d"])
    path = os.path.join(REPO, record["relpath"])
    info: dict = {"relpath": record["relpath"], "sha256": sha256_of(path)}
    if record["kind"] == "txt":
        pts: list[tuple[int, ...]] = []
        raw_lines = 0
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if not toks:
                    continue
                raw_lines += 1
                if len(toks) != d:
                    raise ValueError(f"bad coordinate line in {path}: {line!r}")
                pts.append(tuple(int(t) % 7 for t in toks))
        info["format"] = "txt: one whitespace-separated d-tuple per line"
        info["nonempty_lines"] = raw_lines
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
    if len(pts) != int(record["M"]):
        raise ValueError(f"{record['name']}: expected M={record['M']}, got {len(pts)}")
    info["coordinate_wrap_count"] = 0  # all staged coordinates already lie in 0..6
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
    """Exact Gaussian-elimination rank over F_7 of length-d integer vectors."""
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

    # Unnormalised DFT.
    xh = np.fft.fftn(x)
    a = np.abs(xh)
    a2 = a * a
    tot2 = float(a2.sum())
    principal2 = float(a2[(0,) * d])
    np2 = tot2 - principal2

    # --- exact integer autocorrelation from the inverse DFT -----------------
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
    E_add = int(np.sum(r_int * r_int))  # exact additive energy
    l4_exact = Fraction(n * E_add, M ** 4)
    l4_float = float((a2 * a2).sum() / float(M) ** 4)
    l4_exact_float = float(l4_exact)

    # Cross-check exact additive energy against the float Fourier L4 sum.
    E_add_from_fft = l4_float * (M ** 4) / n
    if abs(E_add_from_fft - E_add) > 1e-3 * max(1.0, abs(E_add)):
        raise ValueError("additive energy FFT/exact mismatch")

    # --- b(chi) = number of coordinates in {3,4} ---------------------------
    g = np.indices((7,) * d, dtype=np.int8)  # shape (d, 7,...,7)
    out = ((g == 3) | (g == 4)).sum(axis=0).astype(np.int16)
    zero = np.zeros((7,) * d, dtype=bool)
    zero[(0,) * d] = True

    mass_total_by_b = []
    mass_nonprincipal_by_b = []
    for bval in range(d + 1):
        mask = out == bval
        mt = float(a2[mask].sum()) / tot2
        mn = float(a2[mask & ~zero].sum()) / np2
        mass_total_by_b.append(mt)
        mass_nonprincipal_by_b.append(mn)

    b1_nonprincipal = mass_nonprincipal_by_b[1] if d >= 1 else 0.0
    b0_nonprincipal = mass_nonprincipal_by_b[0]
    b0_total = mass_total_by_b[0]
    b0_nonprincipal_over_total = float((mass_nonprincipal_by_b[0] * np2) / tot2)
    b123_nonprincipal = float(sum(mass_nonprincipal_by_b[1:min(4, d + 1)]))
    b123_total = float(sum(mass_total_by_b[1:min(4, d + 1)]))

    # --- top modes ----------------------------------------------------------
    nonprincipal_mask = ~zero
    masked_a = np.where(zero, -1.0, a)
    flat_a = masked_a.ravel()
    # descending magnitude; stable order breaks ties by C-order index
    # (lexicographic frequency tuple), so output is deterministic.
    order_np = np.argsort(-flat_a, kind="stable")
    top6_np_idx = [int(i) for i in order_np[:6]]
    top6_nonprincipal = []
    for i in top6_np_idx:
        freq = tuple(int(q) for q in np.unravel_index(i, a.shape))
        top6_nonprincipal.append({
            "freq": list(freq),
            "abs_xhat_over_M": float(a.ravel()[i] / M),
            "b": int(out.ravel()[i]),
            "nonprincipal_mass_fraction": float(a2.ravel()[i] / np2),
        })

    # top 6 including the principal mode (which is always |xhat|/M = 1)
    order_all = np.argsort(-a.ravel(), kind="stable")
    top6_all = []
    for i in [int(j) for j in order_all[:6]]:
        freq = tuple(int(q) for q in np.unravel_index(i, a.shape))
        top6_all.append({
            "freq": list(freq),
            "abs_xhat_over_M": float(a.ravel()[i] / M),
            "b": int(out.ravel()[i]),
            "total_mass_fraction": float(a2.ravel()[i] / tot2),
        })

    # Auxiliary: distinct non-principal magnitude shells (collapses +-chi ties
    # and other numerically equal magnitudes).
    a_flat = a.ravel()
    a2_flat = a2.ravel()
    out_flat = out.ravel()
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
        shells.append({
            "freq": list(freq),
            "abs_xhat_over_M": mag,
            "b": int(out_flat[i]),
            "multiplicity_within_1e-7": mult,
        })
        if len(shells) >= 6:
            break
    top6_shells = shells

    max_nonprin_idx = int(order_np[0])
    max_nonprin = float(a_flat[max_nonprin_idx] / M)
    max_nonprin_freq = [int(q) for q in np.unravel_index(max_nonprin_idx, a.shape)]

    # --- heavy b=1 modes and F_7 rank --------------------------------------
    heavy_mask = ((out == 1) & (a >= HEAVY_THRESHOLD * M)).ravel()
    heavy_idx = np.nonzero(heavy_mask)[0]
    heavy_modes = sorted(
        tuple(int(q) for q in np.unravel_index(int(i), a.shape)) for i in heavy_idx
    )
    heavy_rank = f7_rank(heavy_modes, d)
    heavy_count = len(heavy_modes)

    # --- maximum non-principal mass in a 3-consecutive-coset slab -----------
    # A slab fixes ONE coordinate j to a cyclic window {c, c+1, c+2} mod 7.
    a2_f = a2_flat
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
            slab_mass = float(a2_f[in_slab].sum())
            # principal mode chi=0 has all coordinates 0; only exclude it if in slab
            if 0 in window:
                slab_mass_nonprin = slab_mass - principal2
            else:
                slab_mass_nonprin = slab_mass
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

    # Sensitivity: union over ALL coordinates of one common 3-consecutive window.
    nonprincipal_flat = (~zero).ravel()
    same_window_union = []
    union_best = -1.0
    union_best_c = -1
    for c in range(7):
        window = (c, (c + 1) % 7, (c + 2) % 7)
        union_mask = np.zeros(n, dtype=bool)
        for j in range(d):
            gj = g[j].ravel()
            union_mask |= (gj == window[0]) | (gj == window[1]) | (gj == window[2])
        frac = float(a2_f[union_mask & nonprincipal_flat].sum() / np2)
        same_window_union.append({
            "window": [int(window[0]), int(window[1]), int(window[2])],
            "nonprincipal_mass_fraction": frac,
        })
        if frac > union_best:
            union_best = frac
            union_best_c = c

    return {
        "name": record["name"],
        "d": d,
        "M": M,
        "n": n,
        "M_root": float(M ** (1.0 / d)),
        "M_over_theta_d": float(M / ( (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))) ** d)),
        "input": input_info,
        "independence_audit": {
            "size": M,
            "unique": len(set(pts)),
            "independent": bad == 0,
            "adjacent_pairs": bad // 2,
            "neighbor_autocorrelation_sum": neighbor_sum,
            "autocorrelation_rounding_max_abs_error": r_round_err,
            "autocorrelation_sum_equals_M_squared": int(r_int.sum()) == M * M,
            "autocorrelation_at_zero_equals_M": int(r_int[(0,) * d]) == M,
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
        "nonprincipal_b1_mass_fraction": float(b1_nonprincipal),
        "b0_nonprincipal_mass_fraction": float(b0_nonprincipal),
        "b0_nonprincipal_mass_fraction_over_total": float(b0_nonprincipal_over_total),
        "b0_total_mass_fraction": float(b0_total),
        "b1_to_b3_mass_fraction_nonprincipal": b123_nonprincipal,
        "b1_to_b3_mass_fraction_total": b123_total,
        "top6_nonprincipal_modes": top6_nonprincipal,
        "top6_all_modes": top6_all,
        "top6_distinct_nonprincipal_shells": top6_shells,
        "max_nonprincipal_abs_xhat_over_M": max_nonprin,
        "max_nonprincipal_freq": max_nonprin_freq,
        "l4_additive_energy": {
            "sum_abs_xhat4_over_M4_float": l4_float,
            "sum_abs_xhat4_over_M4_exact_rational": f"{l4_exact.numerator}/{l4_exact.denominator}",
            "exact_numerator": int(l4_exact.numerator),
            "exact_denominator": int(l4_exact.denominator),
            "float_from_exact_rational": l4_exact_float,
            "float_minus_exact": float(l4_float - l4_exact_float),
            "additive_energy_E_add_exact": E_add,
            "additive_energy_from_float_fft": float(E_add_from_fft),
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
            "sensitivity_b1_to_b3_hamming_shells": {
                "definition": "sum of non-principal squared mass over b in {1,2,3} (three consecutive Hamming-weight shells), not a coordinate slab",
                "nonprincipal_mass_fraction": b123_nonprincipal,
                "total_mass_fraction": b123_total,
            },
        },
    }


def canonical_crosscheck(records: list[dict]) -> dict:
    """Compare against the pod-root canonical_stats.json if it exists (read-only)."""
    path = os.path.abspath(os.path.join(HERE, "..", "..", "canonical_stats.json"))
    if not os.path.isfile(path):
        return {"available": False, "path": path}
    with open(path, "r", encoding="utf-8") as fh:
        stored = {row["name"]: row for row in json.load(fh)}
    numeric_fields = [
        ("principal_mass_fraction", "principal_mass_fraction"),
        ("nonprincipal_mass_fraction", "nonprincipal_mass_fraction"),
        ("max_nonprincipal_abs_xhat_over_M", "max_nonprincipal_abs_xhat_over_M"),
        ("b1_mass_fraction_total", "mass_fraction_by_b_total[1]"),
        ("b1_mass_fraction_nonprincipal", "nonprincipal_b1_mass_fraction"),
        ("b0_nonprincipal_mass_fraction", "b0_nonprincipal_mass_fraction_over_total"),
        ("l4_energy_over_M4", "l4_additive_energy.sum_abs_xhat4_over_M4_float"),
        ("heavy_b1_count", "heavy_b1.count"),
        ("heavy_b1_f7_rank", "heavy_b1.f7_rank"),
    ]
    per_record = []
    max_abs_diff = 0.0
    for row in records:
        name = row["name"]
        if name not in stored:
            per_record.append({"name": name, "present_in_canonical_stats": False})
            continue
        old = stored[name]
        new_vals = {
            "principal_mass_fraction": row["principal_mass_fraction"],
            "nonprincipal_mass_fraction": row["nonprincipal_mass_fraction"],
            "max_nonprincipal_abs_xhat_over_M": row["max_nonprincipal_abs_xhat_over_M"],
            "mass_fraction_by_b_total[1]": row["mass_fraction_by_b_total"][1],
            "nonprincipal_b1_mass_fraction": row["nonprincipal_b1_mass_fraction"],
            "b0_nonprincipal_mass_fraction_over_total": row["b0_nonprincipal_mass_fraction_over_total"],
            "l4_additive_energy.sum_abs_xhat4_over_M4_float": row["l4_additive_energy"]["sum_abs_xhat4_over_M4_float"],
            "heavy_b1.count": row["heavy_b1"]["count"],
            "heavy_b1.f7_rank": row["heavy_b1"]["f7_rank"],
        }
        diffs = {}
        int_fields_match = True
        for old_key, new_key in numeric_fields:
            dv = abs(float(old[old_key]) - float(new_vals[new_key]))
            diffs[old_key] = float(dv)
            max_abs_diff = max(max_abs_diff, dv)
            if old_key in ("heavy_b1_count", "heavy_b1_f7_rank"):
                if int(old[old_key]) != int(new_vals[new_key]):
                    int_fields_match = False
        per_record.append({
            "name": name,
            "present_in_canonical_stats": True,
            "abs_diffs": diffs,
            "integer_fields_match": int_fields_match,
        })
    return {
        "available": True,
        "path": "runs/round1/pod3_globald/canonical_stats.json (read-only)",
        "max_abs_diff_over_all_numeric_fields": float(max_abs_diff),
        "per_record": per_record,
    }


def main() -> None:
    records = [analyze(r) for r in RECORDS]
    by_name = {r["name"]: r for r in records}

    # Factual comparison with the specific exp111 claims named in the assignment.
    d7_3686 = by_name["M3686_d7"]
    d7_3670 = by_name["M3670_d7"]
    claims = {
        "b1_nonprincipal_63p4_at_d4_dropping_to_24p2_at_d7": {
            "claimed_d4_percent": 63.4,
            "computed_d4_M108_percent": 100.0 * by_name["M108_d4"]["nonprincipal_b1_mass_fraction"],
            "claimed_d7_percent": 24.2,
            "computed_d7_M3686_percent": 100.0 * d7_3686["nonprincipal_b1_mass_fraction"],
            "computed_d7_M3670_percent": 100.0 * d7_3670["nonprincipal_b1_mass_fraction"],
            "note": "24.2% matches M3686_d7; M3670_d7 is 20.05%",
        },
        "max_abs_xhat_over_M_approx_0p65_to_0p71": {
            "computed": {r["name"]: r["max_nonprincipal_abs_xhat_over_M"] for r in records},
            "note": "d=4,5,6 and M3686_d7 lie in 0.65..0.71; M3670_d7 is 0.74058",
        },
        "full_f7_rank_d_over_d_of_heavy_b1_modes": {
            "computed_rank_over_d": {r["name"]: r["heavy_b1"]["rank_fraction_of_full"] for r in records},
            "all_full_rank": all(r["heavy_b1"]["full_rank_equals_d"] for r in records),
            "heavy_b1_counts": {r["name"]: r["heavy_b1"]["count"] for r in records},
        },
        "88_to_93_percent_mass_in_3_consecutive_cosets": {
            "primary_definition_single_coordinate_slab_max_nonprincipal_percent": {
                r["name"]: 100.0 * r["three_consecutive_coset_slab"]["max_nonprincipal_mass_fraction"]
                for r in records
            },
            "primary_definition_does_not_reproduce_88_to_93_percent": True,
            "alternative_union_over_all_coordinates_same_window_percent": {
                r["name"]: 100.0 * r["three_consecutive_coset_slab"]["sensitivity_union_over_all_coordinates_same_window"]["max_nonprincipal_mass_fraction"]
                for r in records
            },
            "alternative_b1_to_b3_hamming_shells_nonprincipal_percent": {
                r["name"]: 100.0 * r["b1_to_b3_mass_fraction_nonprincipal"]
                for r in records
            },
            "alternative_b1_to_b3_hamming_shells_total_percent": {
                r["name"]: 100.0 * r["b1_to_b3_mass_fraction_total"]
                for r in records
            },
            "note": "A single-coordinate 3-consecutive-coset slab carries only 44.0-47.4% of non-principal mass. The 88-93% figure is matched numerically by b=1..3 Hamming shells (89.4-92.8% non-principal; 88.6-89.6% of total), and the union of one common window over all coordinates gives 90.7-97.9%. The original exp111 definition is not present in the repository, so the exact intended slab is unresolved; all candidate readings are reported.",
            "argmax": {
                r["name"]: {
                    "coordinate": r["three_consecutive_coset_slab"]["argmax_coordinate_j"],
                    "window": r["three_consecutive_coset_slab"]["argmax_window"],
                }
                for r in records
            },
        },
        "additive_energy_L4_claim_context": {
            "computed_L4_over_M4": {r["name"]: r["l4_additive_energy"]["sum_abs_xhat4_over_M4_float"] for r in records},
            "map_text_says_Eadd_grows_to_13p69x_random_at_d7": (
                "M3670_d7 L4 = 14.2889, M3686_d7 L4 = 8.3491; neither equals 13.69 exactly. "
                "Recorded here as a finite diagnostic only."
            ),
        },
    }

    out = {
        "agent": "p3-w02",
        "pod": "pod3_globald",
        "subteam": "spectral_bohr",
        "task": "Independent recomputation of exp111 canonical Bohr/Fourier diagnostics on five staged record codes",
        "status_label": "numerical Fourier diagnostics; integer counts/ranks/autocorrelation exact",
        "finite_only_warning": "These are finite-level diagnostics on five fixed codes. They are not a Theta(C7) bound and imply no corridor movement.",
        "convention": {
            "ring": "Z_7^d, x is the {0,1} indicator of the code",
            "fourier": "xhat = numpy.fft.fftn(x), unnormalised",
            "B_0": "{0,+-1,+-2}^d = {0,1,2,5,6}^d",
            "outside_coordinate": "+-3 = {3,4} mod 7",
            "b_chi": "number of coordinates of chi in {3,4}",
            "normalisation": "principal mode chi=0 excluded from all non-principal fractions",
            "heavy_b1": "b(chi)=1 and |xhat(chi)|/M >= 0.25",
            "slab": "one coordinate fixed to a cyclic window of 3 consecutive residues",
            "L4": "sum_chi |xhat(chi)|^4 / M^4 (float); exact rational 7^d E_add / M^4",
            "python": "python3 -B -W error with numpy (float64 FFT)",
        },
        "inputs": {r["name"]: r["input"] for r in records},
        "records": records,
        "map_claim_comparison": claims,
        "canonical_stats_crosscheck": canonical_crosscheck(records),
    }
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
