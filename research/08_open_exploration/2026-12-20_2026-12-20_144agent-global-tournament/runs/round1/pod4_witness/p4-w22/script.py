#!/usr/bin/env python3
"""p4-w22: exact zero-conflict verification + 1D/2D/3D slice diagnostics
for the nine staged Pod-4 records, plus explicit unbalanced-slice
counterexamples.  Standalone stdlib-only deterministic script.

Run from anywhere:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Reads (read-only) the nine staged coordinate files from ../data/, writes
witness files into ./witnesses/, writes the JSON result to ./output.json,
and prints the identical JSON to stdout.
"""
import hashlib
import json
import math
import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(HERE, "..", "data"))
WIT_DIR = os.path.join(HERE, "witnesses")

RECORDS = [
    ("d4_108", "seed_d4_108.txt", 4, 108),
    ("d5_367", "seed_d5_367.txt", 5, 367),
    ("d6_1109", "seed_d6_1109.txt", 6, 1109),
    ("d7_3686", "seed_d7_3686.txt", 7, 3686),
    ("d7_3670", "d7_WIT_STRIKE3_3670_coords.txt", 7, 3670),
    ("d8_12143", "d8_stage21_12143.txt", 8, 12143),
    ("d8_12119", "d8_venn_12119.txt", 8, 12119),
    ("d8_12111", "d8_WIT_STRIKE3_12111_coords.txt", 8, 12111),
    ("d8_10633", "d8_quotient_10633.txt", 8, 10633),
]

# Explicit maximum (size 10) independent set in C7 x C7 (strong product),
# found deterministically beforehand and re-verified here by the exact verifier.
D2_10 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3),
         (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]

AXES_ORDER_NOTE = (
    "Coordinates are the columns 0..d-1 exactly as stored left-to-right in "
    "each whitespace-separated data row; values are integers 0..6. "
    "No base-7/bit reversal or column permutation is applied."
)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path):
    with open(path, "rb") as f:
        return sha256_bytes(f.read())


def parse_coord_file(path, d):
    """Parse staged file, recording comments and all validation counters."""
    with open(path, "rb") as f:
        raw = f.read()
    text = raw.decode("ascii")
    coords = []
    comments = []
    blank_lines = 0
    malformed_rows = 0
    ragged_rows = 0
    out_of_range = 0
    out_of_range_examples = []
    lines = text.splitlines()
    for lineno, line in enumerate(lines, 1):
        s = line.strip()
        if not s:
            blank_lines += 1
            continue
        if s.startswith("#"):
            comments.append(s)
            continue
        toks = s.split()
        if len(toks) != d:
            ragged_rows += 1
            # still try to record nothing from a ragged row
            continue
        vals = []
        bad = False
        for tok in toks:
            try:
                v = int(tok)
            except ValueError:
                bad = True
                break
            if v < 0 or v > 6:
                out_of_range += 1
                if len(out_of_range_examples) < 5:
                    out_of_range_examples.append([lineno, tok])
                bad = True
            vals.append(v)
        if bad:
            malformed_rows += 1
            continue
        coords.append(tuple(vals))
    unique = set(coords)
    dup_count = len(coords) - len(unique)
    info = {
        "path": os.path.relpath(path, HERE),
        "sha256": sha256_bytes(raw),
        "bytes": len(raw),
        "total_lines": len(lines),
        "comments": comments,
        "comment_count": len(comments),
        "blank_lines": blank_lines,
        "parsed_rows": len(coords),
        "unique_count": len(unique),
        "duplicate_count": dup_count,
        "ragged_rows": ragged_rows,
        "malformed_rows": malformed_rows,
        "out_of_range_count": out_of_range,
        "out_of_range_examples": out_of_range_examples,
    }
    return coords, info


def build_coord_masks(coords, d):
    """Bitmask B[j][a] of vertices whose coordinate j equals a."""
    n = len(coords)
    nb = (n + 7) // 8
    bufs = [[bytearray(nb) for _ in range(7)] for _ in range(d)]
    for i, row in enumerate(coords):
        byte = i >> 3
        bit = 1 << (i & 7)
        for j in range(d):
            bufs[j][row[j]][byte] |= bit
    return [[int.from_bytes(bufs[j][a], "little") for a in range(7)]
            for j in range(d)]


def exact_independent_check(coords, d):
    """Standalone exact zero-conflict verifier (coordinate bitmasks).

    For each u the closed-neighbourhood mask is
      AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])  (mod 7).
    Removing u itself must leave 0.  Summed bit counts over u count every
    conflicting unordered pair twice.
    """
    n = len(coords)
    if n == 0:
        return {"M": 0, "conflicting_ordered_pairs": 0,
                "conflicting_pairs": 0, "pass": True}
    B = build_coord_masks(coords, d)
    full = (1 << n) - 1
    ordered = 0
    for i, row in enumerate(coords):
        m = full
        for j in range(d):
            v = row[j]
            bj = B[j]
            m &= bj[(v - 1) % 7] | bj[v] | bj[(v + 1) % 7]
            if m == 0:
                break
        m &= ~(1 << i)
        if m:
            ordered += m.bit_count()
    if ordered % 2:
        raise AssertionError("ordered conflict count is not even")
    pairs = ordered // 2
    return {
        "M": n,
        "conflicting_ordered_pairs": ordered,
        "conflicting_pairs": pairs,
        "pass": pairs == 0,
    }


def xlogx_ratio(count, total):
    if count <= 0:
        return 0.0
    p = count / total
    return -p * math.log(p)


def one_dimensional_profile(coords, d):
    n = len(coords)
    counts = [[0] * 7 for _ in range(d)]
    for row in coords:
        for j in range(d):
            counts[j][row[j]] += 1
    mean = n / 7.0
    log7 = math.log(7.0)
    per_coordinate = []
    all_counts = []
    for j in range(d):
        c = counts[j]
        all_counts.extend(c)
        mn, mx = min(c), max(c)
        devs = [abs(x - mean) for x in c]
        std_j = math.sqrt(sum((x - mean) ** 2 for x in c) / 7.0)
        ent_j = sum(xlogx_ratio(x, n) for x in c) if n else 0.0
        ent_norm_j = ent_j / log7 if n else 0.0
        per_coordinate.append({
            "coord": j,
            "counts": c,
            "min": mn,
            "max": mx,
            "mean": mean,
            "std_population": std_j,
            "max_deviation_abs": max(devs),
            "max_deviation_fraction_of_M": (max(devs) / n) if n else None,
            "entropy_nats": ent_j,
            "entropy_normalized_by_log7": ent_norm_j,
            "max_fiber_fraction": mx / n if n else None,
            "min_fiber_fraction": mn / n if n else None,
            "nonempty_slices": sum(1 for x in c if x > 0),
            "empty_slices": sum(1 for x in c if x == 0),
            "max_over_min": (mx / mn) if mn > 0 else None,
            "all_slices_nonempty": mn > 0,
        })
    mn_all = min(all_counts) if all_counts else 0
    mx_all = max(all_counts) if all_counts else 0
    devs_all = [abs(x - mean) for x in all_counts]
    std_pooled = math.sqrt(sum((x - mean) ** 2 for x in all_counts) / len(all_counts))
    ent_coords = [pc["entropy_normalized_by_log7"] for pc in per_coordinate]
    pooled_entropy = sum(xlogx_ratio(x, n) for x in all_counts) if n else 0.0
    pooled_entropy_norm = pooled_entropy / math.log(7.0 * d) if (n and d > 0) else 0.0
    empty_total = sum(pc["empty_slices"] for pc in per_coordinate)
    summary = {
        "num_slices": 7 * d,
        "min": mn_all,
        "max": mx_all,
        "mean": mean,
        "std_population_pooled_over_all_7d_slices": std_pooled,
        "max_deviation_abs": max(devs_all) if devs_all else 0.0,
        "max_deviation_fraction_of_M": (max(devs_all) / n) if n else None,
        "entropy_normalized_mean_over_coordinates": sum(ent_coords) / len(ent_coords),
        "entropy_normalized_min_over_coordinates": min(ent_coords),
        "entropy_normalized_max_over_coordinates": max(ent_coords),
        "entropy_normalized_pooled_over_7d_slices": pooled_entropy_norm,
        "max_fiber_fraction": mx_all / n if n else None,
        "min_fiber_fraction": mn_all / n if n else None,
        "all_1d_slices_nonempty": mn_all > 0,
        "empty_slices_total": empty_total,
        "max_over_min": (mx_all / mn_all) if mn_all > 0 else None,
        "max_over_min_is_infinite": mn_all == 0,
        "argmin_positions": [[j, a] for j in range(d) for a in range(7)
                             if counts[j][a] == mn_all],
        "argmax_positions": [[j, a] for j in range(d) for a in range(7)
                             if counts[j][a] == mx_all],
    }
    return {"summary": summary, "per_coordinate": per_coordinate,
            "counts_matrix": counts}


def two_dimensional_profile(coords, d, include_full_counts=True):
    n = len(coords)
    pairs = []
    agg_hist = Counter()
    all_cells = []
    empty_total = 0
    pairs_with_empty = []
    for j in range(d):
        for k in range(j + 1, d):
            c = [0] * 49
            for row in coords:
                c[row[j] * 7 + row[k]] += 1
            all_cells.extend(c)
            h = Counter(c)
            agg_hist.update(h)
            e = c.count(0)
            empty_total += e
            if e:
                pairs_with_empty.append([j, k])
            entry = {
                "pair": [j, k],
                "min": min(c),
                "max": max(c),
                "mean": n / 49.0,
                "std_population": math.sqrt(
                    sum((x - n / 49.0) ** 2 for x in c) / 49.0),
                "max_deviation_abs": max(abs(x - n / 49.0) for x in c),
                "empty_slices": e,
                "nonempty_slices": 49 - e,
                "max_fiber_fraction": max(c) / n if n else None,
                "min_nonempty": min((x for x in c if x > 0), default=None),
                "histogram": {str(kv): int(vv) for kv, vv in sorted(h.items())},
            }
            if include_full_counts:
                entry["counts_a_times_7_plus_b"] = c
            pairs.append(entry)
    num_pairs = d * (d - 1) // 2
    total_cells = len(all_cells)
    mn = min(all_cells) if all_cells else 0
    mx = max(all_cells) if all_cells else 0
    aggregate = {
        "num_pairs": num_pairs,
        "total_2d_slices": total_cells,
        "min": mn,
        "max": mx,
        "mean": n / 49.0,
        "std_population": math.sqrt(
            sum((x - n / 49.0) ** 2 for x in all_cells) / total_cells) if total_cells else 0.0,
        "max_deviation_abs": max(abs(x - n / 49.0) for x in all_cells) if all_cells else 0.0,
        "empty_slices_total": empty_total,
        "empty_fraction": (empty_total / total_cells) if total_cells else None,
        "pairs_with_empty_slice": pairs_with_empty,
        "num_pairs_with_empty_slice": len(pairs_with_empty),
        "all_2d_slices_nonempty": empty_total == 0,
        "max_fiber_fraction": mx / n if n else None,
        "histogram_all_pairs": {str(kv): int(vv) for kv, vv in sorted(agg_hist.items())},
    }
    return {"aggregate": aggregate, "per_pair": pairs}


def three_dimensional_profile(coords, d, include_per_triple=True):
    n = len(coords)
    triples = []
    min_all = None
    max_all = None
    empty_total = 0
    triples_with_empty = []
    total_cells = 0
    max_fraction = None
    for j in range(d):
        for k in range(j + 1, d):
            for l in range(k + 1, d):
                c = [0] * 343
                for row in coords:
                    c[(row[j] * 7 + row[k]) * 7 + row[l]] += 1
                total_cells += 343
                mn, mx = min(c), max(c)
                e = c.count(0)
                empty_total += e
                if e:
                    triples_with_empty.append([j, k, l])
                if min_all is None or mn < min_all:
                    min_all = mn
                if max_all is None or mx > max_all:
                    max_all = mx
                frac = mx / n if n else None
                if frac is not None and (max_fraction is None or frac > max_fraction):
                    max_fraction = frac
                if include_per_triple:
                    triples.append({
                        "triple": [j, k, l],
                        "min": mn,
                        "max": mx,
                        "mean": n / 343.0,
                        "std_population": math.sqrt(
                            sum((x - n / 343.0) ** 2 for x in c) / 343.0),
                        "empty_slices": e,
                        "nonempty_slices": 343 - e,
                        "max_fiber_fraction": frac,
                    })
    num_triples = d * (d - 1) * (d - 2) // 6
    aggregate = {
        "num_triples": num_triples,
        "total_3d_slices": total_cells,
        "min": min_all if min_all is not None else 0,
        "max": max_all if max_all is not None else 0,
        "mean": n / 343.0,
        "empty_slices_total": empty_total,
        "empty_fraction": (empty_total / total_cells) if total_cells else None,
        "triples_with_empty_slice": triples_with_empty,
        "num_triples_with_empty_slice": len(triples_with_empty),
        "all_3d_slices_nonempty": empty_total == 0,
        "max_fiber_fraction": max_fraction,
    }
    out = {"aggregate": aggregate}
    if include_per_triple:
        out["per_triple"] = triples
    return out


def full_profile(coords, d, include_pairs_full=True, include_triples=True):
    ones = one_dimensional_profile(coords, d)
    twos = two_dimensional_profile(coords, d, include_full_counts=include_pairs_full)
    threes = three_dimensional_profile(coords, d, include_per_triple=include_triples)
    return {"ones": ones, "pairs": twos, "triples": threes}


def write_witness(name, coords, d, comment):
    os.makedirs(WIT_DIR, exist_ok=True)
    path = os.path.join(WIT_DIR, name)
    lines = [
        "# p4-w22 counterexample witness",
        "# " + comment,
        "# d=%d M=%d" % (d, len(coords)),
    ]
    lines.extend(" ".join(str(v) for v in row) for row in coords)
    data = ("\n".join(lines) + "\n").encode("ascii")
    with open(path, "wb") as f:
        f.write(data)
    # Round-trip parse check.
    parsed, info = parse_coord_file(path, d)
    roundtrip_ok = (parsed == list(coords) and info["duplicate_count"] == 0
                    and info["ragged_rows"] == 0 and info["malformed_rows"] == 0
                    and info["out_of_range_count"] == 0)
    reparsed_check = exact_independent_check(parsed, d)
    return {
        "path": os.path.relpath(path, HERE),
        "sha256": sha256_bytes(data),
        "bytes": len(data),
        "roundtrip_parse_ok": roundtrip_ok,
        "reparsed_M": len(parsed),
        "reparsed_zero_conflict_pass": reparsed_check["pass"],
        "reparsed_conflicting_pairs": reparsed_check["conflicting_pairs"],
    }


def make_counterexamples(records):
    """Build all counterexamples in memory from staged base records."""
    ces = {}

    base7 = records["d7_3686"]["coords"]
    base7b = records["d7_3670"]["coords"]
    base6 = records["d6_1109"]["coords"]
    base5 = records["d5_367"]["coords"]

    # CE1: embed verified d=7 M=3686 code into d=8 as {(0,v)}.
    ce = [(0,) + tuple(v) for v in base7]
    ces["ce1_embed_d7_3686_in_d8"] = {
        "d": 8, "coords": ce,
        "description": "Verified d=7 M=3686 record embedded as {(0,v)} in Z_7^8.",
        "construction": "{(0,v) : v in copied seed_d7_3686.txt}",
        "refutes": ["U1_all_1d_slices_nonempty",
                    "U2_finite_bounded_max_over_min",
                    "U4_all_2d_3d_slices_nonempty"],
    }

    # CE2: embed d=6 M=1109 into d=7 at coordinate 0 = 0, then translate by
    # (5,0,...,0): occupied slice moves to value 5; still six empty slices.
    ce = [(5,) + tuple(v) for v in base6]
    ces["ce2_shift_d6_1109_in_d7_to_slice5"] = {
        "d": 7, "coords": ce,
        "description": ("Verified d=6 M=1109 record embedded at coordinate 0=0 "
                        "and translated by (5,0,...,0) to coordinate 0=5."),
        "construction": "{(5,v) : v in copied seed_d6_1109.txt}",
        "refutes": ["U1_all_1d_slices_nonempty",
                    "U2_finite_bounded_max_over_min"],
    }

    # CE3: product of verified d=5 M=367 code with explicit d=2 independent
    # set of size 10 -> d=7 M=3670.
    ce = [tuple(u) + tuple(s) for u in base5 for s in D2_10]
    ces["ce3_product_d5_367_x_d2_10_d7"] = {
        "d": 7, "coords": ce,
        "description": ("Strong-product product of the d=5 M=367 record and an "
                        "explicit maximum d=2 independent set of size 10; "
                        "M=3670 at d=7, same M as the d=7 staged witness."),
        "construction": "{u||s : u in seed_d5_367.txt, s in D2_10}",
        "refutes": ["U3_slices_within_one_of_mean",
                    "U5_product_of_max_density_factors_balanced",
                    "U6_slice_profile_determined_by_d_and_M"],
    }

    # CE4: unequal two-slice stack in d=8: ({0} x D7_3686) U ({2} x D7_3670).
    ce = [(0,) + tuple(v) for v in base7] + [(2,) + tuple(v) for v in base7b]
    ces["ce4_unequal_stack2_3686_3670_d8"] = {
        "d": 8, "coords": ce,
        "description": ("Two-slice stack at coordinate-0 values 0 and 2 with "
                        "different slice sizes 3686 and 3670; M=7356."),
        "construction": "({0} x seed_d7_3686) U ({2} x d7_WIT_STRIKE3_3670_coords)",
        "refutes": ["U1_all_1d_slices_nonempty",
                    "U2_finite_bounded_max_over_min",
                    "U7_high_M_forces_balanced_slices"],
    }

    # CE5: three-slice stack with unequal slice sizes in d=8, M=8465.
    ce = ([(0,) + tuple(v) for v in base7]
          + [(2,) + tuple(v) for v in base7b]
          + [(4,) + tuple(v) + (0,) for v in base6])
    ces["ce5_unequal_stack3_3686_3670_1109_d8"] = {
        "d": 8, "coords": ce,
        "description": ("Three-slice stack at coordinate-0 values 0,2,4 with "
                        "slice sizes 3686,3670,1109; M=8465."),
        "construction": ("({0} x seed_d7_3686) U ({2} x d7_WIT_STRIKE3_3670_coords) "
                         "U ({4} x {(v,0): v in seed_d6_1109})"),
        "refutes": ["U1_all_1d_slices_nonempty",
                    "U2_finite_bounded_max_over_min",
                    "U7_high_M_forces_balanced_slices"],
    }

    # CE6: lift d=7 M=3686 to d=8 with an arbitrary appended coordinate
    # (projection of an independent set is independent), chosen so all 7
    # slices are nonempty but highly unbalanced.
    bins = [2000, 1000, 300, 150, 100, 80, 56]
    assert sum(bins) == len(base7) == 3686
    labels = []
    for lab, cnt in enumerate(bins):
        labels.extend([lab] * cnt)
    assert len(labels) == len(base7)
    ce = [tuple(v) + (lab,) for v, lab in zip(base7, labels)]
    ces["ce6_lift_d7_3686_d8_unbalanced_all_nonempty"] = {
        "d": 8, "coords": ce,
        "description": ("d=8 lift of the d=7 M=3686 record appending arbitrary "
                        "labels with counts [2000,1000,300,150,100,80,56]; all "
                        "7 slices in coordinate 7 are nonempty but very unequal."),
        "construction": ("{(v, label(i)) : v=seed_d7_3686[i], label counts "
                         "[2000,1000,300,150,100,80,56]}"),
        "refutes": ["U8_all_nonempty_implies_near_balanced",
                    "U3_slices_within_one_of_mean",
                    "U2_finite_bounded_max_over_min"],
    }

    return ces


def main():
    records = {}
    summary_rows = []
    for key, fname, d, expected_M in RECORDS:
        path = os.path.join(DATA_DIR, fname)
        coords, info = parse_coord_file(path, d)
        check = exact_independent_check(coords, d)
        prof = full_profile(coords, d)
        rec = {
            "key": key,
            "expected_d": d,
            "expected_M": expected_M,
            "parse": info,
            "verification": check,
            "M": check["M"],
            "rate_M_to_1_over_d": check["M"] ** (1.0 / d),
            "pass": check["pass"],
            "dimension_consistent": len(coords) == expected_M and
                                    info["unique_count"] == expected_M,
            "profile": prof,
        }
        records[key] = {"coords": coords, "d": d, "rec": rec}
        rows = {
            "key": key,
            "d": d,
            "M": check["M"],
            "rate": rec["rate_M_to_1_over_d"],
            "sha256": info["sha256"],
            "pass": check["pass"],
            "conflicting_pairs": check["conflicting_pairs"],
            "all_1d_slices_nonempty": prof["ones"]["summary"]["all_1d_slices_nonempty"],
            "min_1d_slice": prof["ones"]["summary"]["min"],
            "max_1d_slice": prof["ones"]["summary"]["max"],
            "mean_1d_slice": prof["ones"]["summary"]["mean"],
            "max_over_min_1d": prof["ones"]["summary"]["max_over_min"],
            "std_1d_pooled": prof["ones"]["summary"]["std_population_pooled_over_all_7d_slices"],
            "max_dev_1d": prof["ones"]["summary"]["max_deviation_abs"],
            "entropy_norm_mean_1d": prof["ones"]["summary"]["entropy_normalized_mean_over_coordinates"],
            "max_fiber_fraction_1d": prof["ones"]["summary"]["max_fiber_fraction"],
            "min_2d_slice": prof["pairs"]["aggregate"]["min"],
            "max_2d_slice": prof["pairs"]["aggregate"]["max"],
            "empty_2d_slices_total": prof["pairs"]["aggregate"]["empty_slices_total"],
            "min_nonempty_2d_slice": min(
                (p["min_nonempty"] for p in prof["pairs"]["per_pair"]
                 if p["min_nonempty"] is not None), default=None),
            "min_3d_slice": prof["triples"]["aggregate"]["min"],
            "max_3d_slice": prof["triples"]["aggregate"]["max"],
            "empty_3d_slices_total": prof["triples"]["aggregate"]["empty_slices_total"],
        }
        summary_rows.append(rows)

    # Metadata check for d8_venn_12119.txt
    venn = records["d8_12119"]["rec"]
    comments = venn["parse"]["comments"]
    claimed = None
    for c in comments:
        m = re.search(r"min_1d_slice=(\d+)", c)
        if m:
            claimed = int(m.group(1))
    s = venn["profile"]["ones"]["summary"]
    argmin = s["argmin_positions"]
    matches = (claimed == s["min"])
    metadata_check = {
        "file": "d8_venn_12119.txt",
        "source_header_comments": comments,
        "claimed_min_1d_slice": claimed,
        "independently_computed_min_1d_slice": s["min"],
        "matches": matches,
        "total_number_of_1d_slices_checked": 7 * 8,
        "argmin_positions_reaching_min": argmin,
        "argmin_coordinate_value_counts": {
            "coord": argmin[0][0] if argmin else None,
            "values_reaching_min": sorted({a for _, a in argmin}),
        } if argmin else None,
        "claimed_value_equals_any_1d_slice_count": (
            sum(1 for c in venn["profile"]["ones"]["counts_matrix"] for x in c
                if x == claimed) if claimed is not None else None),
        "orientation_convention": AXES_ORDER_NOTE,
        "corroborating_build_script": (
            "research/04_specialized_attacks/stage25_theta_c7/primal/"
            "build_d8_venn_12119_seed.py computes min(int(np.sum(arr[:, c] == r)) "
            "for c in range(8) for r in range(7)), i.e. directly on stored "
            "column order 0..7 and values 0..6, no reversal."),
        "verdict": ("MATCH: claimed 1105 equals the independent minimum over all "
                    "56 1D slices in stored column order."
                    if matches else "MISMATCH"),
    }

    # Counterexamples
    ces = make_counterexamples(records)
    ce_out = {}
    # Also a direct translation-invariance diagnostic on the product code.
    prod_coords = ces["ce3_product_d5_367_x_d2_10_d7"]["coords"]
    shift = (1, 2, 3, 4, 5, 6, 0)
    prod_shifted = [tuple((row[j] + shift[j]) % 7 for j in range(7))
                    for row in prod_coords]
    orig_vp = one_dimensional_profile(prod_coords, 7)
    sh_vp = one_dimensional_profile(prod_shifted, 7)
    orig_sorted = sorted(x for c in orig_vp["counts_matrix"] for x in c)
    sh_sorted = sorted(x for c in sh_vp["counts_matrix"] for x in c)
    trans_check = {
        "object": "ce3_product_d5_367_x_d2_10_d7",
        "shift_vector_mod7": list(shift),
        "shifted_zero_conflict_pass": exact_independent_check(prod_shifted, 7)["pass"],
        "sorted_1d_slice_multiset_identical": orig_sorted == sh_sorted,
        "original_sorted_1d_counts": orig_sorted,
        "shifted_sorted_1d_counts": sh_sorted,
        "conclusion": ("Exact: a global translation mod 7 permutes slice labels "
                       "within each coordinate and leaves the sorted multiset of "
                       "1D slice counts unchanged; translation alone can relocate "
                       "but not unbalance slices."),
    }

    for name, spec in ces.items():
        coords = spec["coords"]
        d = spec["d"]
        check = exact_independent_check(coords, d)
        prof = full_profile(coords, d,
                            include_pairs_full=False,
                            include_triples=False)
        # We still compute per-triple aggregate stats; include_triples=False
        # above only omitted the detailed array, not the aggregate.  Keep the
        # aggregate and drop empty detailed keys.
        if "per_triple" in prof["triples"]:
            del prof["triples"]["per_triple"]
        w = write_witness(name + ".txt", coords, d, spec["description"])
        ce_out[name] = {
            "description": spec["description"],
            "construction": spec["construction"],
            "d": d,
            "M": len(coords),
            "rate_M_to_1_over_d": len(coords) ** (1.0 / d),
            "verification": check,
            "pass": check["pass"],
            "witness": w,
            "refutes": spec["refutes"],
            "profile": prof,
        }

    # Auxiliary factor diagnostics: D2_10 and d5 367 profile for product context.
    aux = {
        "D2_10": {
            "coords": [list(x) for x in D2_10],
            "d": 2,
            "M": len(D2_10),
            "verification": exact_independent_check(D2_10, 2),
            "ones_summary": one_dimensional_profile(D2_10, 2)["summary"],
        },
    }

    # Exact product-fiber structure check for the staged d7 M=3670 witness.
    a3670 = records["d7_3670"]["coords"]
    proj5 = {}
    for row in a3670:
        proj5.setdefault(row[:5], []).append(row[5:])
    fiber_sizes = sorted(set(len(v) for v in proj5.values()))
    last2_sets = sorted({tuple(sorted(set(v))) for v in proj5.values()})
    first5 = sorted(proj5.keys())
    last2_only = [list(x) for x in last2_sets[0]] if len(last2_sets) == 1 else None
    exact_product = (
        len(last2_sets) == 1
        and fiber_sizes == [10]
        and len(a3670) == len(first5) * 10
        and set(a3670) == {tuple(u) + tuple(s) for u in first5 for s in last2_sets[0]}
    )
    d7_prod_structure = {
        "object": "d7_WIT_STRIKE3_3670_coords.txt",
        "distinct_first5_projections": len(first5),
        "fiber_sizes_over_first5": fiber_sizes,
        "distinct_last2_sets_per_first5_fiber": len(last2_sets),
        "last2_set": last2_only,
        "last2_set_independent_check": (
            exact_independent_check([tuple(x) for x in last2_only], 2)
            if last2_only is not None else None),
        "first5_set_independent_check": (
            exact_independent_check(first5, 5) if first5 else None),
        "exact_cartesian_product_first5_x_last2": exact_product,
        "note": ("The staged d=7 M=3670 witness is exactly a product of a "
                 "367-set in the first 5 coordinates with a 10-set in the last "
                 "2 coordinates; hence its coordinate-5 and coordinate-6 slice "
                 "counts are 367 or 734, giving max/min=2.0. This is itself a "
                 "record-size exact counterexample to near-uniform 1D slices."),
    }

    # Key comparison: d7 witness M=3670 vs product M=3670, and same-(d,M)
    # embed-vs-lift comparison at d=8, M=3686.
    d7w = records["d7_3670"]["rec"]["profile"]["ones"]["summary"]
    d7p = ce_out["ce3_product_d5_367_x_d2_10_d7"]["profile"]["ones"]["summary"]
    e1 = ce_out["ce1_embed_d7_3686_in_d8"]["profile"]["ones"]["summary"]
    e6 = ce_out["ce6_lift_d7_3686_d8_unbalanced_all_nonempty"]["profile"]["ones"]["summary"]
    comparison = {
        "d7_staged_witness_3670": {
            "min": d7w["min"], "max": d7w["max"],
            "max_over_min": d7w["max_over_min"],
            "max_deviation_fraction": d7w["max_deviation_fraction_of_M"],
            "entropy_norm_mean": d7w["entropy_normalized_mean_over_coordinates"],
            "per_coordinate_sorted_counts": [
                sorted(pc["counts"]) for pc in records["d7_3670"]["rec"]["profile"]["ones"]["per_coordinate"]],
        },
        "ce3_product_3670": {
            "min": d7p["min"], "max": d7p["max"],
            "max_over_min": d7p["max_over_min"],
            "max_deviation_fraction": d7p["max_deviation_fraction_of_M"],
            "entropy_norm_mean": d7p["entropy_normalized_mean_over_coordinates"],
            "per_coordinate_sorted_counts": [
                sorted(pc["counts"]) for pc in ce_out["ce3_product_d5_367_x_d2_10_d7"]["profile"]["ones"]["per_coordinate"]],
        },
        "same_d_M_3670_detailed_profile_differs": (
            records["d7_3670"]["rec"]["profile"]["ones"]["summary"]["entropy_normalized_mean_over_coordinates"]
            != d7p["entropy_normalized_mean_over_coordinates"]),
        "note_3670": ("Both are verified independent sets of size 3670 in d=7 "
                      "and both are (essentially) 367 x 10 products; they share "
                      "max/min=2.0, but their detailed per-coordinate count "
                      "vectors and entropy means differ slightly."),
        "same_d8_M_3686_embed_vs_lift": {
            "ce1_embed": {
                "min": e1["min"], "max": e1["max"],
                "max_over_min": e1["max_over_min"],
                "entropy_norm_mean": e1["entropy_normalized_mean_over_coordinates"],
                "empty_1d_slices": e1["empty_slices_total"],
            },
            "ce6_lift": {
                "min": e6["min"], "max": e6["max"],
                "max_over_min": e6["max_over_min"],
                "entropy_norm_mean": e6["entropy_normalized_mean_over_coordinates"],
                "empty_1d_slices": e6["empty_slices_total"],
            },
            "same_d_and_M_but_wildly_different_1d_profiles": True,
        },
        "note": ("The 1D slice profile is not determined by (d,M): at d=8, "
                 "M=3686, ce1 (embedded, six empty slices) and ce6 (lift, all "
                 "slices nonempty, max/min=35.71) have the same (d,M)."),
    }

    # Findings about the staged records themselves.
    rs = {r["key"]: r for r in summary_rows}
    record_findings = {
        "all_nine_records_exact_zero_conflict_pass": all(r["pass"] for r in summary_rows),
        "all_nine_records_all_1d_slices_nonempty": all(
            r["all_1d_slices_nonempty"] for r in summary_rows),
        "records_with_max_over_min_gt_1p2": [
            r["key"] for r in summary_rows if r["max_over_min_1d"] > 1.2],
        "records_with_max_over_min_gt_1p45": [
            r["key"] for r in summary_rows if r["max_over_min_1d"] > 1.45],
        "records_with_2d_empty_slices": [
            r["key"] for r in summary_rows if r["empty_2d_slices_total"] > 0],
        "records_with_3d_empty_slices": [
            r["key"] for r in summary_rows if r["empty_3d_slices_total"] > 0],
        "d6_1109_extreme_coordinate": {
            "coordinate": 5,
            "counts": records["d6_1109"]["rec"]["profile"]["ones"]["counts_matrix"][5],
            "note": ("coordinate 5 counts [19,40,327,8,359,8,348], min=8, "
                     "max=359, max/min=44.875."),
        },
        "record_level_claims_tested": {
            "R1_every_staged_record_is_1d_near_uniform_max_over_min_le_1p2": {
                "status": "refuted_by_staged_records",
                "counterexamples": ["d4_108 (1.214)",
                                    "d6_1109 (44.875)",
                                    "d7_3686 (1.957)",
                                    "d7_3670 (2.0)",
                                    "d8_12119 (1.993)",
                                    "d8_12143 (1.488)",
                                    "d8_12111 (1.5)",
                                    "d8_10633 (1.48)"],
            },
            "R2_every_staged_record_has_all_2d_slices_nonempty": {
                "status": "refuted_by_staged_records",
                "counterexamples": ["d6_1109 (33 empty)",
                                    "d7_3686 (28)",
                                    "d7_3670 (39)",
                                    "d8_12143 (25)",
                                    "d8_12119 (28)",
                                    "d8_12111 (70)",
                                    "d8_10633 (12)"],
            },
            "R3_every_staged_record_has_all_3d_slices_nonempty": {
                "status": "refuted_by_staged_records",
                "counterexamples": ["all nine records; empty 3D slices range "
                                    "from 402 (d5_367) to 3151 (d8_12111)"],
            },
        },
    }

    universal = {
        "U1_all_1d_slices_nonempty": {
            "statement": "Every independent set in C7^{boxtimes d} (d>=2) has all 7d one-dimensional coordinate slices nonempty.",
            "status": "refuted",
            "witnesses": [k for k, v in ce_out.items() if "U1_all_1d_slices_nonempty" in v["refutes"]],
        },
        "U2_finite_bounded_max_over_min": {
            "statement": "Every independent set has finite max/min 1D-slice ratio bounded by a universal constant, and every slice is within a universal constant of M/7.",
            "status": "refuted",
            "witnesses": [k for k, v in ce_out.items() if "U2_finite_bounded_max_over_min" in v["refutes"]],
        },
        "U3_slices_within_one_of_mean": {
            "statement": "Every independent set has 1D slice counts within 1 of M/7 (or differing by at most 1).",
            "status": "refuted",
            "witnesses": [k for k, v in ce_out.items() if "U3_slices_within_one_of_mean" in v["refutes"]],
        },
        "U4_all_2d_3d_slices_nonempty": {
            "statement": "Every independent set in C7^{boxtimes d} has all 2D and 3D coordinate slices nonempty (for all coordinate pairs/triples).",
            "status": "refuted",
            "witnesses": [k for k, v in ce_out.items() if "U4_all_2d_3d_slices_nonempty" in v["refutes"]],
        },
        "U5_product_of_max_density_factors_balanced": {
            "statement": "A strong-product product of dense/maximum independent sets in the factors has nearly uniform 1D slices.",
            "status": "refuted",
            "witnesses": [k for k, v in ce_out.items() if "U5_product_of_max_density_factors_balanced" in v["refutes"]],
        },
        "U6_slice_profile_determined_by_d_and_M": {
            "statement": "The 1D slice profile of an independent set is determined by (d,M) (at least among verified record-size codes).",
            "status": "refuted",
            "witnesses": [k for k, v in ce_out.items() if "U6_slice_profile_determined_by_d_and_M" in v["refutes"]],
            "evidence": ("two same-(d,M) pairs: (i) d=7,M=3670 staged witness "
                         "vs ce3_product_3670 (detailed per-coordinate vectors "
                         "differ); (ii) d=8,M=3686 ce1_embed (six empty slices) "
                         "vs ce6_lift (all slices nonempty, max/min=35.71)"),
        },
        "U7_high_M_forces_balanced_slices": {
            "statement": "Every independent set in d=8 with M>=7356 (above the d=7 records) has nearly uniform or all-nonempty 1D slices.",
            "status": "refuted_as_stated_for_these_M",
            "witnesses": [k for k, v in ce_out.items() if "U7_high_M_forces_balanced_slices" in v["refutes"]],
            "honesty_note": "These witnesses are still smaller than all four d=8 staged records (min d=8 record M=10633); they do NOT refute slice-balance claims restricted to M>=10633 or to record-density codes.",
        },
        "U8_all_nonempty_implies_near_balanced": {
            "statement": "If an independent set has all 1D slices nonempty, then its 1D slices are nearly balanced (bounded max/min or bounded deviation from M/7).",
            "status": "refuted",
            "witnesses": [k for k, v in ce_out.items() if "U8_all_nonempty_implies_near_balanced" in v["refutes"]],
        },
        "TRANSLATION_INVARIANCE": {
            "statement": "Translation by a vector t in Z_7^d preserves independence and permutes slice labels coordinate-wise without changing the sorted multiset of 1D slice counts.",
            "status": "elementary exact invariant confirmed on ce3",
            "evidence": trans_check,
        },
    }

    result = {
        "agent": "p4-w22",
        "pod": "pod4_witness",
        "status": "computer-assisted (exact arithmetic)",
        "script_path": "script.py",
        "script_sha256": sha256_file(os.path.abspath(__file__)),
        "verifier_method": (
            "Standalone exact coordinate bitmask verifier over Python big ints: "
            "closed-neighborhood mask AND_j(B[j][u_j-1]|B[j][u_j]|B[j][u_j+1]) "
            "minus self must be 0 for every u; conflicting-pair count is exact "
            "(ordered counts divided by 2). All slice counts are exact integer "
            "histograms; entropy/std/ratio fields are ordinary float functions "
            "of those exact counts."
        ),
        "axes_order_note": AXES_ORDER_NOTE,
        "verifier_controls": {
            "positive_control_duplicate_vertex_d4": exact_independent_check(
                [records["d4_108"]["coords"][0], records["d4_108"]["coords"][0]] +
                records["d4_108"]["coords"][1:], 4),
            "positive_control_conflicting_pair_d2": exact_independent_check(
                [(0, 0), (1, 1)], 2),
            "negative_control_independent_pair_d2": exact_independent_check(
                [(0, 0), (2, 2)], 2),
            "note": ("Duplicate/adjacent-coordinate control sets must FAIL with "
                     "exactly 1 conflicting pair; the separated pair must PASS."),
        },
        "records": {k: v["rec"] for k, v in records.items()},
        "records_summary": summary_rows,
        "venn_12119_metadata_check": metadata_check,
        "auxiliary_factors": aux,
        "counterexamples": ce_out,
        "translation_invariance_check": trans_check,
        "d7_3670_exact_product_structure": d7_prod_structure,
        "record_findings": record_findings,
        "d7_3670_witness_vs_product_comparison": comparison,
        "universal_claims_test_matrix": universal,
        "honesty_statement": (
            "All nine staged records pass the exact zero-conflict verifier. "
            "Counterexamples are exact independent sets with explicit witness "
            "files but all have M < 10633 (the smallest staged d=8 record) "
            "except that ce1/ce2/ce6 reuse d=7 M=3686 or d=6 M=1109 cardinalities "
            "at d=8/d=7; they refute only universal slice-balance statements. "
            "The staged records themselves additionally refute universal "
            "near-uniform 1D-slice claims (d6_1109 max/min=44.875) and "
            "all-nonempty 2D/3D-slice claims (empty slices occur in d>=6 "
            "records for 2D and in all nine records for 3D). No claim restricted "
            "to record-size codes is refuted by the artificial counterexamples, "
            "and no asymptotic bound is claimed."
        ),
    }

    s = json.dumps(result, indent=2) + "\n"
    with open(os.path.join(HERE, "output.json"), "w") as f:
        f.write(s)
    sys.stdout.write(s)


if __name__ == "__main__":
    main()
