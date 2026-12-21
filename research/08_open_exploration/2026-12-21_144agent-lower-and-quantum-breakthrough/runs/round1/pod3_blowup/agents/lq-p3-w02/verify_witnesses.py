#!/usr/bin/env python3
"""Independent exact verification of lq-p3-w02 strong-product artifacts.

Checks:
  1. Seed files: hashes, sizes, coordinate range; exact independence of every
     seed by direct cyclic-coordinate Chebyshev verification (full pairwise,
     numpy int64 exact vectorisation). Exact big-int coordinate bitsets are
     run as a second exact method where feasible.
  2. Materialized witnesses (d8 M11664, d9 M39636, d10 M134689):
       - schema, exact count, distinctness, coordinate range;
       - exact block-lemma proof from exact factor independence;
       - exact big-integer coordinate-value bitset check (full) where feasible;
       - exact direct cyclic full pairwise check where feasible (d8 full);
       - deterministic sampled direct checks and all-pairs checks inside
         several explicit coordinate slices (helpers, labelled as such).
  3. All compact generators: factor hashes/sizes, exact size/dimension formula,
     exact block-lemma implication, and streamed prefix/full-prefix hashes.
  4. Small block-lemma numerical sanity example (4x4 subsets -> 16 pts in d8).

Every verdict is based on exact integer arithmetic. Labels distinguish full
exact certificates from sampled helpers.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

AGENT = "lq-p3-w02"
POD = "pod3_blowup"
SEED_DIMS = (4, 5, 6, 7, 8)
SEED_SIZES = (108, 367, 1118, 3686, 12143)
HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEEDS_DIR = CAMPAIGN / "seeds"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_seed(path: Path, d: int):
    pts = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        row = tuple(int(x) for x in s.split())
        assert len(row) == d and all(0 <= x <= 6 for x in row)
        pts.append(row)
    return pts


def direct_cyclic_numpy(points, d):
    """Exact direct cyclic-coordinate Chebyshev check, full pairwise.

    Uses numpy int64 only for exact small-integer subtraction/minimum/all.
    Returns (conflict, pair_or_None, pairs_tested).
    """
    arr = np.asarray(points, dtype=np.int64)
    M = len(arr)
    if M <= 1:
        return False, None, 0
    for i in range(M - 1):
        diff = arr[i + 1 :] - arr[i]
        np.abs(diff, out=diff)
        alt = 7 - diff
        np.minimum(diff, alt, out=diff)
        bad = np.all(diff <= 1, axis=1)
        if bool(bad.any()):
            j = i + 1 + int(np.argmax(bad))
            return True, [i, j], M * (M - 1) // 2
    return False, None, M * (M - 1) // 2


def direct_cyclic_python(points, d):
    """Pure-Python exact direct cyclic-coordinate Chebyshev loop."""
    M = len(points)
    pairs = 0
    for i in range(M - 1):
        a = points[i]
        for j in range(i + 1, M):
            pairs += 1
            b = points[j]
            near = True
            for c in range(d):
                dx = abs(a[c] - b[c])
                if min(dx, 7 - dx) > 1:
                    near = False
                    break
            if near:
                return True, [i, j], pairs
    return False, None, pairs


def bigint_coordinate_conflict(points, d):
    """Exact big-integer coordinate-value bitset check, full M points.

    For each point j, intersect big-int bitsets of points whose coordinate i
    lies in {p_i-1, p_i, p_i+1} mod 7. Any surviving bit other than j is an
    exact zero-distance/chebyshev<=1 conflict. This is the same exact big-int
    bitmask principle used by the shared verifier, reimplemented here.
    """
    M = len(points)
    if M <= 1:
        return False, None
    nbytes = (M + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, p in enumerate(points):
        bi = j >> 3
        bit = 1 << (j & 7)
        for i in range(d):
            bufs[i][p[i]][bi] |= bit
    masks = [
        [int.from_bytes(buf, "little") for buf in row] for row in bufs
    ]
    for j, p in enumerate(points):
        cand = (
            masks[0][(p[0] - 1) % 7]
            | masks[0][p[0]]
            | masks[0][(p[0] + 1) % 7]
        )
        for i in range(1, d):
            near = (
                masks[i][(p[i] - 1) % 7]
                | masks[i][p[i]]
                | masks[i][(p[i] + 1) % 7]
            )
            cand &= near
            if (cand & (cand - 1)) == 0:
                break
        if cand & (cand - 1):
            others = cand ^ (1 << j)
            low = others & -others
            k = low.bit_length() - 1
            return True, [j, k]
    return False, None


def deterministic_sample_checks(points, d, witness_label):
    """Sampled direct helpers; explicitly NOT a full independence certificate."""
    arr = np.asarray(points, dtype=np.int64)
    M = len(arr)
    rng = random.Random(20261221)
    # (a) 512 deterministic sampled points checked against ALL M points.
    sample_count = min(512, M)
    sample_indices = sorted(rng.sample(range(M), sample_count))
    pairs_checked = 0
    conflicts = []
    for i in sample_indices:
        diff = arr - arr[i]
        np.abs(diff, out=diff)
        alt = 7 - diff
        np.minimum(diff, alt, out=diff)
        bad_idx = np.nonzero(np.all(diff <= 1, axis=1))[0]
        bad_idx = [int(j) for j in bad_idx if int(j) != i]
        pairs_checked += M - 1
        if bad_idx:
            conflicts.append([int(i), bad_idx[0]])
    # (b) 100000 deterministic pseudorandom unordered pairs.
    rng2 = random.Random(20261222)
    pair_count = min(100000, M * (M - 1) // 2)
    chosen = set()
    while len(chosen) < pair_count:
        a = rng2.randrange(M)
        b = rng2.randrange(M)
        if a == b:
            continue
        if a > b:
            a, b = b, a
        chosen.add((a, b))
    pair_list = sorted(chosen)
    random_pair_conflicts = []
    for start in range(0, len(pair_list), 20000):
        chunk = pair_list[start : start + 20000]
        ia = np.fromiter((p[0] for p in chunk), dtype=np.int64)
        ib = np.fromiter((p[1] for p in chunk), dtype=np.int64)
        diff = arr[ia] - arr[ib]
        np.abs(diff, out=diff)
        alt = 7 - diff
        np.minimum(diff, alt, out=diff)
        bad = np.all(diff <= 1, axis=1)
        if bool(bad.any()):
            k = int(np.argmax(bad))
            random_pair_conflicts.append([int(ia[k]), int(ib[k])])
    # (c) all pairs inside several explicit two-coordinate slices.
    # Slice definitions are deterministic and stated in the report.
    if d == 8:
        slice_specs = [
            ((0, 1), (0, 0)),
            ((2, 3), (0, 0)),
            ((3, 4), (0, 0)),
        ]
    elif d == 9:
        slice_specs = [
            ((0, 1), (0, 0)),
            ((2, 3), (0, 0)),
            ((3, 4), (0, 0)),
        ]
    else:
        slice_specs = [
            ((0, 1), (0, 0)),
            ((2, 3), (0, 0)),
            ((4, 5), (0, 0)),
        ]
    slices = []
    for coords, vals in slice_specs:
        mask = np.ones(M, dtype=bool)
        for c, v in zip(coords, vals):
            mask &= arr[:, c] == v
        idx = np.nonzero(mask)[0]
        sub = [tuple(int(x) for x in arr[i]) for i in idx]
        t0 = time.time()
        conf, pair, pairs = direct_cyclic_numpy(sub, d)
        slices.append(
            {
                "definition": f"coordinates {list(coords)} equal {list(vals)}",
                "slice_size": len(sub),
                "pairs_tested_exact_direct": pairs,
                "conflicts": (None if not conf else [int(idx[pair[0]]), int(idx[pair[1]])]),
                "method": "full exact direct cyclic-coordinate check restricted to this slice",
                "elapsed_sec": round(time.time() - t0, 6),
            }
        )
    return {
        "status": "sampled_helper_only_not_full_independence_certificate",
        "witness_label": witness_label,
        "sampled_point_vs_all": {
            "seed": 20261221,
            "sample_points": sample_count,
            "pairs_checked": pairs_checked,
            "conflicts": conflicts,
        },
        "sampled_random_pairs": {
            "seed": 20261222,
            "pairs_requested": pair_count,
            "pairs_checked": len(pair_list),
            "conflicts": random_pair_conflicts,
        },
        "coordinate_slices_all_pairs": slices,
        "all_helpers_zero_conflict": (
            not conflicts and not random_pair_conflicts and all(s["conflicts"] is None for s in slices)
        ),
    }


def compact_generator_checks(manifest, seed_info, seed_points_by_d):
    """Verify all compact generators: exact block lemma + streamed samples."""
    records = []
    for rec in manifest["compact_generators"]:
        path = HERE / rec["path"]
        obj = json.loads(path.read_text(encoding="utf-8"))
        dims = obj["factor_dims"]
        D = obj["d"]
        M = obj["claimed_M"]
        factors = obj["factors"]
        ok_schema = (
            obj.get("kind") == "compact_generator"
            and obj.get("representation") == "compact_generator"
            and obj.get("not_materialized") is True
            and "points" not in obj
            and sum(dims) == D
            and len(factors) == len(dims)
            and all(f["seed_d"] == d for f, d in zip(factors, dims))
        )
        ok_blocks = True
        expected_offset = 0
        for f, d in zip(factors, dims):
            block = f["coordinate_block"]
            if block != [expected_offset, expected_offset + d]:
                ok_blocks = False
            expected_offset += d
            s = seed_info[d]
            if f["seed_sha256"] != s["sha256"] or f["seed_M"] != s["M"] or f["seed_file"] != s["file"]:
                ok_blocks = False
        M_formula = 1
        for d in dims:
            M_formula *= seed_info[d]["M"]
        ok_count = M_formula == M and sum(dims) == D
        gen = obj["generator"]
        ok_gen = (
            gen["type"] == "cartesian_concatenation"
            and gen["factors_dims"] == dims
            and gen["expected_count"] == M
            and gen["expected_dimension"] == D
        )
        all_factor_independent = all(seed_info[d]["independent_exact"] for d in dims)
        # Stream the generator deterministically.
        # For M <= 500000 stream all points, count, distinctness, and range.
        # For larger M stream a deterministic prefix (first 256) and suffix (last 256)
        # and hash them; exact count comes from the Cartesian product formula.
        factor_lists = [seed_points_by_d[d] for d in dims]
        stream_mode = "full_stream" if M <= 500000 else "prefix_and_suffix_stream"
        prefix_hash = hashlib.sha256()
        suffix_hash = hashlib.sha256()

        def iter_points():
            for parts in itertools.product(*factor_lists):
                yield tuple(itertools.chain.from_iterable(parts))

        streamed_count = 0
        distinct_ok = True
        coord_range_ok = True
        conflicts_prefix = None
        if stream_mode == "full_stream":
            seen = set()
            for p in iter_points():
                streamed_count += 1
                if len(p) != D or any(not (0 <= x <= 6) for x in p):
                    coord_range_ok = False
                if p in seen:
                    distinct_ok = False
                else:
                    seen.add(p)
                prefix_hash.update(bytes(p))
            # small deterministic prefix direct check from the full stream
            sample_pts = list(itertools.islice(iter_points(), 64))
            conflicts_prefix, _, _ = direct_cyclic_python(sample_pts, D)
        else:
            pref = list(itertools.islice(iter_points(), 256))
            total = M
            # deterministic suffix: last 256 points in the defined ordering
            # build by index arithmetic over factor lengths
            suffix = []
            radices = []
            for fl in factor_lists:
                radices.append(len(fl))
            for flat_idx in range(max(0, total - 256), total):
                rem = flat_idx
                idxs = [0] * len(factor_lists)
                for k in range(len(factor_lists) - 1, -1, -1):
                    idxs[k] = rem % radices[k]
                    rem //= radices[k]
                suffix.append(
                    tuple(
                        itertools.chain.from_iterable(
                            factor_lists[k][idxs[k]] for k in range(len(factor_lists))
                        )
                    )
                )
            for p in pref:
                streamed_count += 1
                if len(p) != D or any(not (0 <= x <= 6) for x in p):
                    coord_range_ok = False
                prefix_hash.update(bytes(p))
            for p in suffix:
                suffix_hash.update(bytes(p))
            if len(set(pref)) != len(pref) or len(set(suffix)) != len(suffix):
                distinct_ok = False
            sample_pts = pref[:64]
            conflicts_prefix, _, _ = direct_cyclic_python(sample_pts, D)
        ok = (
            ok_schema
            and ok_blocks
            and ok_count
            and ok_gen
            and all_factor_independent
            and coord_range_ok
            and distinct_ok
            and conflicts_prefix is False
        )
        records.append(
            {
                "path": rec["path"],
                "witness_id": obj["witness_id"],
                "D": D,
                "M": M,
                "factors_dims": dims,
                "ok": bool(ok),
                "full_exact_block_lemma_certificate": bool(all_factor_independent and ok_count and ok_schema),
                "schema_ok": ok_schema,
                "blocks_and_hashes_ok": ok_blocks,
                "count_and_dimension_formula_ok": ok_count,
                "generator_shape_ok": ok_gen,
                "factor_seed_independence_exact": all_factor_independent,
                "stream_mode": stream_mode,
                "streamed_count": streamed_count,
                "prefix_sha256": prefix_hash.hexdigest(),
                "suffix_sha256": suffix_hash.hexdigest() if stream_mode != "full_stream" else None,
                "coordinate_range_ok": coord_range_ok,
                "stream_distinct_ok": distinct_ok,
                "prefix64_direct_cyclic_conflict": conflicts_prefix,
            }
        )
    return records


def main():
    t0 = time.time()
    manifest = json.loads((HERE / "build_manifest.json").read_text(encoding="utf-8"))

    # ---------- seed verification ----------
    seed_info = {}
    seed_points_by_d = {}
    for d, M in zip(SEED_DIMS, SEED_SIZES):
        path = SEEDS_DIR / f"d{d}_M{M}.txt"
        pts = parse_seed(path, d)
        sha = sha256_file(path)
        t1 = time.time()
        conf, pair, pairs = direct_cyclic_numpy(pts, d)
        direct_elapsed = time.time() - t1
        bit_conf = None
        bit_pair = None
        bit_elapsed = None
        # Big-int bitset exact check as a second method for d4..d6 (fast);
        # for d7,d8 direct full exact remains the seed certificate.
        if d <= 6:
            t2 = time.time()
            bit_conf, bit_pair = bigint_coordinate_conflict(pts, d)
            bit_elapsed = time.time() - t2
        seed_info[d] = {
            "d": d,
            "M": len(pts),
            "file": f"seeds/d{d}_M{M}.txt",
            "sha256": sha,
            "independent_exact": (not conf),
            "direct_full_pairwise_conflict": conf,
            "direct_full_pairwise_conflict_pair": pair,
            "direct_full_pairs_tested": pairs,
            "direct_elapsed_sec": round(direct_elapsed, 6),
            "bigint_full_conflict": bit_conf,
            "bigint_full_conflict_pair": bit_pair,
            "bigint_elapsed_sec": (None if bit_elapsed is None else round(bit_elapsed, 6)),
            "bigint_checked": d <= 6,
        }
        seed_points_by_d[d] = pts
        print(f"SEED d={d} M={len(pts)} independent={not conf} direct_pairs={pairs} ({direct_elapsed:.2f}s) bigint={None if d>6 else (not bit_conf)}", flush=True)

    # ---------- materialized witnesses ----------
    materialized_results = []
    for wrec in manifest["materialized_witnesses"]:
        path = HERE / wrec["path"]
        raw = path.read_bytes()
        obj = json.loads(raw)
        d = obj["d"]
        M = obj["claimed_M"]
        pts = [tuple(p) for p in obj["points"]]
        pts_arr = np.asarray(pts, dtype=np.int64)
        structural = {
            "sha256": sha256_file(path),
            "sha256_matches_manifest": sha256_file(path) == wrec["sha256"],
            "kind_discrete_z7": obj.get("kind") == "discrete_z7",
            "representation_materialized_points": obj.get("representation") == "materialized_points",
            "d_matches": d == wrec["d"] == sum(obj["factor_dims"]),
            "claimed_M_matches_len": M == len(pts) == wrec["M"],
            "distinct_count": len(set(pts)),
            "all_distinct": len(set(pts)) == M,
            "coordinates_integer_0_6": bool(np.all((pts_arr >= 0) & (pts_arr <= 6))),
            "coordinates_length_d": all(len(p) == d for p in pts),
            "factor_hashes_match_seed_info": all(
                obj["factor_sha256"][i] == seed_info[dd]["sha256"]
                for i, dd in enumerate(obj["factor_dims"])
            ),
            "factor_sizes_product_matches_M": int(np.prod([seed_info[dd]["M"] for dd in obj["factor_dims"]])) == M,
        }
        all_factor_independent = all(seed_info[dd]["independent_exact"] for dd in obj["factor_dims"])

        # Full exact big-int bitset method (timed; run for all three materialized witnesses if feasible)
        t2 = time.time()
        bit_conf, bit_pair = bigint_coordinate_conflict(pts, d)
        bit_elapsed = time.time() - t2
        print(f"WITNESS d={d} M={M} bigint_full_conflict={bit_conf} ({bit_elapsed:.2f}s)", flush=True)

        # Full exact direct cyclic method where feasible: d8 full, d9/d10 labelled not attempted/too large.
        direct_full = {
            "attempted": d == 8,
            "conflict": None,
            "pair": None,
            "pairs_tested": None,
            "elapsed_sec": None,
            "label": (
                "full exact direct cyclic pairwise check (complete for d8)"
                if d == 8
                else "not run in full: O(M^2 d) direct all-pairs exceeds practical budget; exact block lemma + full exact big-int bitset are the full certificates"
            ),
        }
        if d == 8:
            t3 = time.time()
            conf, pair, pairs = direct_cyclic_numpy(pts, d)
            direct_full.update(
                {
                    "conflict": conf,
                    "pair": pair,
                    "pairs_tested": pairs,
                    "elapsed_sec": round(time.time() - t3, 6),
                }
            )
            print(f"WITNESS d={d} M={M} direct_full_conflict={conf} pairs={pairs} ({time.time()-t3:.2f}s)", flush=True)

        helper = deterministic_sample_checks(pts, d, f"d{d}-M{M}")
        full_exact = {
            "block_lemma_certificate": {
                "label": "FULL EXACT (sufficient independence proof)",
                "factor_independence_exact": all_factor_independent,
                "factor_dims": obj["factor_dims"],
                "factor_M": [seed_info[dd]["M"] for dd in obj["factor_dims"]],
                "product_M": M,
                "argument": "Any two distinct product words differ in a factor; factor independence gives a coordinate of cyclic distance >=2 in that block. Exact Cartesian bijection gives product size M.",
                "holds": bool(all_factor_independent and structural["all_distinct"] and structural["factor_sizes_product_matches_M"]),
            },
            "bigint_coordinate_bitset_full": {
                "label": "FULL EXACT independent check over all M points",
                "conflict": bit_conf,
                "pair": bit_pair,
                "elapsed_sec": round(bit_elapsed, 6),
                "holds": not bit_conf,
            },
            "direct_cyclic_full": direct_full,
        }
        checks_ok = (
            structural["sha256_matches_manifest"]
            and structural["kind_discrete_z7"]
            and structural["representation_materialized_points"]
            and structural["d_matches"]
            and structural["claimed_M_matches_len"]
            and structural["all_distinct"]
            and structural["coordinates_integer_0_6"]
            and structural["coordinates_length_d"]
            and structural["factor_hashes_match_seed_info"]
            and structural["factor_sizes_product_matches_M"]
            and full_exact["block_lemma_certificate"]["holds"]
            and full_exact["bigint_coordinate_bitset_full"]["holds"]
            and (not direct_full["attempted"] or direct_full["conflict"] is False)
            and helper["all_helpers_zero_conflict"]
        )
        materialized_results.append(
            {
                "path": wrec["path"],
                "witness_id": obj["witness_id"],
                "d": d,
                "M": M,
                "ok": bool(checks_ok),
                "structural": structural,
                "full_exact_certificates": full_exact,
                "sampled_and_slice_helpers": helper,
                "beats_certified_baseline": False,
                "root_below_baseline": True,
            }
        )

    # ---------- small block lemma sanity example ----------
    a = seed_points_by_d[4][:4]
    b = seed_points_by_d[4][:4]
    tiny = [tuple(x) + tuple(y) for x in a for y in b]
    conf_tiny, pair_tiny, pairs_tiny = direct_cyclic_python(tiny, 8)
    # Also explicitly check one non-independent factor toy to exercise the contrapositive.
    bad_factor = [(0, 0, 0, 0), (1, 0, 0, 0)]
    good_factor = [(0, 0, 0, 0), (2, 0, 0, 0)]
    bad_product = [x + y for x in bad_factor for y in good_factor]
    conf_bad, pair_bad, _ = direct_cyclic_python(bad_product, 8)
    block_lemma_checks = {
        "tiny_example": {
            "factors": "first 4 points of seed d4",
            "factor_sizes": [4, 4],
            "D": 8,
            "M": len(tiny),
            "distinct": len(set(tiny)) == len(tiny),
            "direct_cyclic_python_conflict": conf_tiny,
            "direct_cyclic_python_pair": pair_tiny,
            "pairs_tested": pairs_tiny,
            "holds": (not conf_tiny) and len(set(tiny)) == len(tiny),
        },
        "contrapositive_example": {
            "description": "first factor has conflicting pair (0,0,0,0),(1,0,0,0); product has explicit conflict",
            "product_size": len(bad_product),
            "direct_cyclic_python_conflict": conf_bad,
            "direct_cyclic_python_pair": pair_bad,
            "holds": bool(conf_bad),
        },
    }

    # ---------- compact generators ----------
    print("Verifying compact generators...", flush=True)
    compact_results = compact_generator_checks(manifest, seed_info, seed_points_by_d)
    compact_ok = sum(1 for r in compact_results if r["ok"])
    print(f"compact_generators ok={compact_ok}/{len(compact_results)}", flush=True)

    # ---------- ordered/multiset table consistency exact checks ----------
    ptable = json.loads((HERE / "product_table.json").read_text(encoding="utf-8"))
    ordered = json.loads((HERE / "ordered_products.json").read_text(encoding="utf-8"))
    B_NUM = 32588407547461085
    table_rows = ptable["multisets"]["all_rows"]
    product_rows = [r for r in table_rows if r["n_factors"] >= 2]
    beat_rows = [r["multiset_key"] for r in product_rows if r["beats_certified_baseline"]]
    recompute_failures = []
    for r in table_rows:
        if r["M"] * (10 ** (16 * r["D"])) > B_NUM ** r["D"]:
            recompute_failures.append(("beat_true", r["multiset_key"]))
        if r["beats_certified_baseline"]:
            recompute_failures.append(("row_says_beats", r["multiset_key"]))
    # best-by-dimension recompute
    best_failures = []
    for b in ptable["best_product_by_dimension_two_or_more_factors"]:
        D = b["D"]
        cand = [r for r in product_rows if r["D"] == D]
        if b["best_M"] != max(r["M"] for r in cand):
            best_failures.append(D)
    # ordered table: compare M/D with multiset key recomputation
    ordered_failures = []
    for r in ordered["all_D_le_20_rows"]:
        # M is symmetric; recompute from dims
        mm = 1
        for dd in r["ordered_dims"]:
            mm *= seed_info[dd]["M"]
        if mm != r["M"] or sum(r["ordered_dims"]) != r["D"]:
            ordered_failures.append(r["ordered_dims"])
        if r["beats_certified_baseline"]:
            ordered_failures.append(("beats_true", r["ordered_dims"]))
    table_checks = {
        "multisets_total": len(table_rows),
        "product_multisets": len(product_rows),
        "ordered_total": len(ordered["all_D_le_20_rows"]),
        "ordered_small_D_le_12": len(ordered["small_D_le_12_rows"]),
        "products_beating_baseline": beat_rows,
        "recompute_beat_failures": recompute_failures,
        "best_by_dimension_failures": best_failures,
        "ordered_failures": ordered_failures,
        "all_exact_checks_pass": not recompute_failures and not best_failures and not ordered_failures and not beat_rows,
    }

    total_elapsed = time.time() - t0
    all_ok = (
        all(s["independent_exact"] for s in seed_info.values())
        and all(r["ok"] for r in materialized_results)
        and all(r["ok"] for r in compact_results)
        and block_lemma_checks["tiny_example"]["holds"]
        and block_lemma_checks["contrapositive_example"]["holds"]
        and table_checks["all_exact_checks_pass"]
    )

    report = {
        "schema": "lq-p3-w02-verification-report-v1",
        "agent": AGENT,
        "pod": POD,
        "summary": {
            "all_ok": bool(all_ok),
            "elapsed_sec": round(total_elapsed, 3),
            "seed_independence_exact": {str(d): seed_info[d]["independent_exact"] for d in SEED_DIMS},
            "materialized_ok": {r["path"]: r["ok"] for r in materialized_results},
            "compact_generators_ok": f"{compact_ok}/{len(compact_results)}",
            "table_exact_checks_pass": table_checks["all_exact_checks_pass"],
            "products_beating_baseline": beat_rows,
            "labels": {
                "full_exact": [
                    "seed independence by full direct cyclic pairwise check (all 5 seeds)",
                    "seed independence by full big-int coordinate bitset for d4,d5,d6",
                    "materialized witness independence by exact block lemma from verified factors",
                    "materialized witness independence by full big-int coordinate-value bitset over all M points",
                    "materialized d8 witness additionally by full direct cyclic pairwise check",
                    "all compact generators by exact block lemma + exact factor hashes/count formula",
                ],
                "sampled_helpers_only": [
                    "deterministic sampled point-vs-all cyclic checks",
                    "deterministic pseudorandom pair cyclic checks",
                    "all-pairs direct checks restricted to explicit coordinate slices",
                    "streamed prefix/suffix hashes for compact generators",
                ],
            },
        },
        "seeds": seed_info,
        "materialized_witnesses": materialized_results,
        "compact_generators_summary": {
            "count": len(compact_results),
            "all_ok": compact_ok == len(compact_results),
            "full_exact_block_lemma_ok": sum(1 for r in compact_results if r["full_exact_block_lemma_certificate"]),
            "records": compact_results,
        },
        "block_lemma_small_examples": block_lemma_checks,
        "table_exact_checks": table_checks,
    }
    (HERE / "verification_report.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print("VERIFY_OK" if all_ok else "VERIFY_FAILED")
    print(f"elapsed={total_elapsed:.2f}s")
    for r in materialized_results:
        fa = r["full_exact_certificates"]
        print(
            f"MAT {r['path']} ok={r['ok']} block={fa['block_lemma_certificate']['holds']} "
            f"bigint={fa['bigint_coordinate_bitset_full']['holds']} "
            f"direct_full={fa['direct_cyclic_full']['attempted']}:{fa['direct_cyclic_full']['conflict']} "
            f"helpers={r['sampled_and_slice_helpers']['all_helpers_zero_conflict']}"
        )
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
