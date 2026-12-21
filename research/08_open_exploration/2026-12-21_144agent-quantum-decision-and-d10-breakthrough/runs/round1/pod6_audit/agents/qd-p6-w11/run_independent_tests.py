#!/opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""Deterministic tests for the independent discrete Z_7^d zero-conflict checker.

Run from anywhere:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_independent_tests.py

Writes outputs/independent_tests.json (and prints a concise summary).
It does not import the pinned verifier; the verifier cross-check is a
separate script (`crosscheck_with_pinned_verifier.py`).
"""
from __future__ import annotations

import hashlib
import itertools
import json
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import independent_z7_checker as z  # noqa: E402

CAMPAIGN = HERE.parents[4]
SEEDS_DIR = CAMPAIGN / "seeds"
OUT_DIR = HERE / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _all_methods_verdict(points, d):
    """Run A_grid, A_index, B_pairwise; return (tuple_of_bools, details)."""
    ra = z.conflict_bigint_difference_shifts(points, d)
    ri = z.conflict_bigint_index_symbols(points, d)
    rb = z.conflict_direct_pairwise(points, d)
    return (bool(ra[0]), bool(ri[0]), bool(rb[0])), (ra, ri, rb)


def section_distance_sanity():
    """Exhaustively check the cyclic distance helpers on one coordinate."""
    dist = {}
    for a in range(7):
        for b in range(7):
            got = z.cyclic_coord_distance(a, b)
            want = min(abs(a - b), 7 - abs(a - b))
            assert got == want
            assert z.cyclic_coord_distance(b, a) == got
            assert z._near_coord_diff(a, b) == (got <= 1)
            dist[f"{a},{b}"] = got
    return {
        "cyclic_coord_distance_table_entries": len(dist),
        "symmetry_and_near_predicate_ok": True,
        "values": sorted(set(dist.values())),
    }


def section_d1_exhaustive():
    """All 2^7 subsets of Z_7^1; compare three exact methods."""
    t0 = time.perf_counter()
    zero = 0
    by_size = {}
    literal_distinct_only_zero = 0
    pinned_false_but_literal_true = 0
    example_disagreement = None
    total = 0
    for mask in range(1 << 7):
        pts = [(v,) for v in range(7) if (mask >> v) & 1]
        verdicts, details = _all_methods_verdict(pts, 1)
        assert len(set(verdicts)) == 1, (mask, pts, verdicts)
        conflict = verdicts[0]
        # Fast direct path too (delegates to pairwise for d=1 tiny M).
        rf = z.conflict_direct_fast(pts, 1, batch_rows=2)
        assert bool(rf[0]) == conflict
        total += 1
        if not conflict:
            zero += 1
            by_size[str(len(pts))] = by_size.get(str(len(pts)), 0) + 1
        # Literal wording "d_inf >= 1, i.e. not all coordinates equal":
        literal_zero = len(set(pts)) == len(pts)
        if literal_zero:
            literal_distinct_only_zero += 1
        if (not conflict) != literal_zero:
            pinned_false_but_literal_true += 1
            if example_disagreement is None:
                example_disagreement = {
                    "points": [list(p) for p in pts],
                    "pinned_verifier_semantics_zero_conflict": not conflict,
                    "literal_distinct_only_zero_conflict": literal_zero,
                }
    dt = time.perf_counter() - t0
    assert total == 128 and zero == 29
    assert by_size == {"0": 1, "1": 7, "2": 14, "3": 7}, by_size
    return {
        "subsets_total": total,
        "zero_conflict_subsets": zero,
        "conflict_subsets": total - zero,
        "zero_conflict_by_cardinality": by_size,
        "methods_compared": ["bigint_cell_difference_class_shifts",
                             "bigint_index_symbol_value_masks",
                             "direct_pairwise_cyclic_chebyshev",
                             "direct_spatial_hash_cyclic_chebyshev"],
        "all_methods_agree": True,
        "literal_distinct_only_zero_conflict_count": literal_distinct_only_zero,
        "pinned_vs_literal_wording_disagreements": pinned_false_but_literal_true,
        "example_pinned_vs_literal_discrepancy": example_disagreement,
        "seconds": round(dt, 6),
    }


def section_d2_exhaustive():
    """Exhaustive d=2 families.

    (1) Every subset of Z_7^2 of cardinality <= 4: 1+49+1176+18424+211876
        = 231526 subsets.  Compared across Methods A_grid, A_index, B_pairwise.
    (2) Every one of the 2^16 subsets of the contiguous 4x4 window
        {0,1,2,3}^2 inside Z_7^2 (larger cardinalities up to 16).
    """
    cells = [(x, y) for x in range(7) for y in range(7)]
    t0 = time.perf_counter()
    total_le4 = 0
    zero_le4 = 0
    zero_by_size = {}
    for r in range(0, 5):
        zr = 0
        for combo in itertools.combinations(cells, r):
            pts = list(combo)
            verdicts, details = _all_methods_verdict(pts, 2)
            assert len(set(verdicts)) == 1, (pts, verdicts)
            total_le4 += 1
            if not verdicts[0]:
                zero_le4 += 1
                zr += 1
        zero_by_size[str(r)] = zr
    dt_le4 = time.perf_counter() - t0
    assert total_le4 == 231526, total_le4
    # sanity: size 2 nonconflicting pairs = C(49,2) - 49*(3^2-1)/2 = 1176-196
    assert zero_by_size["2"] == 980, zero_by_size

    win = [(x, y) for x in range(4) for y in range(4)]
    t1 = time.perf_counter()
    total_win = 0
    zero_win = 0
    zero_win_by_size = {}
    for mask in range(1 << 16):
        pts = [win[i] for i in range(16) if (mask >> i) & 1]
        verdicts, details = _all_methods_verdict(pts, 2)
        assert len(set(verdicts)) == 1, (mask, verdicts)
        total_win += 1
        if not verdicts[0]:
            zero_win += 1
            s = str(len(pts))
            zero_win_by_size[s] = zero_win_by_size.get(s, 0) + 1
    dt_win = time.perf_counter() - t1
    assert total_win == 65536
    return {
        "all_subsets_cardinality_le_4": {
            "total": total_le4,
            "zero_conflict": zero_le4,
            "conflict": total_le4 - zero_le4,
            "zero_conflict_by_cardinality": zero_by_size,
            "all_methods_agree": True,
            "methods": ["bigint_cell_difference_class_shifts",
                        "bigint_index_symbol_value_masks",
                        "direct_pairwise_cyclic_chebyshev"],
            "seconds": round(dt_le4, 6),
        },
        "all_subsets_of_4x4_window": {
            "total": total_win,
            "zero_conflict": zero_win,
            "conflict": total_win - zero_win,
            "zero_conflict_by_cardinality": zero_win_by_size,
            "all_methods_agree": True,
            "seconds": round(dt_win, 6),
        },
        "note": "2^49 total subsets is infeasible; the two stated families are exhaustive within themselves.",
    }


def section_random_small():
    rng = random.Random(0x5EEDC0DE)
    t0 = time.perf_counter()
    total = 0
    conflicts = 0
    for d in range(1, 7):
        for _trial in range(160):
            M = rng.randrange(0, 27)
            pts = [tuple(rng.randrange(7) for _ in range(d)) for _ in range(M)]
            va = z.conflict_bigint_difference_shifts(pts, d)
            vi = z.conflict_bigint_index_symbols(pts, d)
            vb = z.conflict_direct_pairwise(pts, d)
            vf = z.conflict_direct_fast(pts, d, batch_rows=3)
            verdicts = (bool(va[0]), bool(vi[0]), bool(vb[0]), bool(vf[0]))
            assert len(set(verdicts)) == 1, (d, pts, verdicts)
            assert z.check_code(pts, d)["methods_agree"]
            total += 1
            conflicts += int(verdicts[0])
    dt = time.perf_counter() - t0
    return {
        "trials": total,
        "conflict_cases": conflicts,
        "zero_conflict_cases": total - conflicts,
        "d_range": [1, 6],
        "M_range": [0, 26],
        "methods_compared": ["bigint_cell_difference_class_shifts",
                             "bigint_index_symbol_value_masks",
                             "direct_pairwise_cyclic_chebyshev",
                             "direct_spatial_hash_cyclic_chebyshev"],
        "all_methods_agree": True,
        "rng_seed": "0x5EEDC0DE",
        "seconds": round(dt, 6),
    }


def section_random_greedy_codes():
    """Deterministic random greedy independent sets (zero-conflict) and checks."""
    rng = random.Random(0xA11CE)
    t0 = time.perf_counter()
    summary = {}
    total = 0
    for d in range(1, 5):
        all_cells = [tuple(c) for c in itertools.product(range(7), repeat=d)]
        sizes = []
        for _trial in range(12):
            rng.shuffle(all_cells)
            selected = []
            for p in all_cells:
                ok = True
                for q in selected:
                    if z.cyclic_chebyshev_distance(p, q) <= 1:
                        ok = False
                        break
                if ok:
                    selected.append(p)
            assert selected
            va = z.conflict_bigint_difference_shifts(selected, d)
            vi = z.conflict_bigint_index_symbols(selected, d)
            vb = z.conflict_direct_pairwise(selected, d)
            vf = z.conflict_direct_fast(selected, d, batch_rows=7)
            verdicts = (bool(va[0]), bool(vi[0]), bool(vb[0]), bool(vf[0]))
            assert verdicts == (False, False, False, False), (d, len(selected), verdicts)
            sizes.append(len(selected))
            total += 1
        summary[str(d)] = {
            "trials": 12,
            "min_size": min(sizes),
            "max_size": max(sizes),
            "mean_size": round(sum(sizes) / len(sizes), 3),
        }
    return {
        "total_trials": total,
        "d_range": [1, 4],
        "all_zero_conflict_and_methods_agree": True,
        "sizes_by_d": summary,
        "seconds": round(time.perf_counter() - t0, 6),
    }


def section_random_medium():
    """Exercise the numpy spatial-hash path on M > 256 codes vs bitmasks,
    and (when M <= 500) vs the literal pairwise direct loop."""
    rng = random.Random(0x0DDBA11)
    cases = [(3, 300), (4, 350), (5, 420), (6, 500), (7, 650), (8, 800)]
    rows = []
    t0 = time.perf_counter()
    for d, M in cases:
        cells = rng.sample(range(7 ** d), M)
        pts = []
        for cell in cells:
            p = []
            x = cell
            for _ in range(d):
                p.append(x % 7)
                x //= 7
            pts.append(tuple(p))
        va = z.conflict_bigint_difference_shifts(pts, d)
        vi = z.conflict_bigint_index_symbols(pts, d)
        vf = z.conflict_direct_fast(pts, d)
        verdicts = [bool(va[0]), bool(vi[0]), bool(vf[0])]
        row = {"d": d, "M": M, "conflict_A_grid": bool(va[0]),
               "conflict_A_index": bool(vi[0]), "conflict_B_fast": bool(vf[0]),
               "methods_agree": len(set(verdicts)) == 1}
        assert row["methods_agree"], (d, M, verdicts)
        if M <= 500:
            vb = z.conflict_direct_pairwise(pts, d)
            assert bool(vb[0]) == bool(va[0])
            row["conflict_B_pairwise"] = bool(vb[0])
        rows.append(row)
    return {
        "cases": rows,
        "all_agree": True,
        "seconds": round(time.perf_counter() - t0, 6),
    }


def section_structured_conflicts():
    """Targeted wrap-around, duplicate and single-coordinate non-conflict cases."""
    checks = []

    def add(label, pts, d, want_conflict, want_d_inf=None):
        va = z.conflict_bigint_difference_shifts(pts, d)
        vi = z.conflict_bigint_index_symbols(pts, d)
        vb = z.conflict_direct_pairwise(pts, d)
        vf = z.conflict_direct_fast(pts, d, batch_rows=2)
        for name, r in [("A_grid", va), ("A_index", vi), ("B_pair", vb), ("B_fast", vf)]:
            assert bool(r[0]) == want_conflict, (label, name, r, want_conflict)
            if want_conflict:
                assert r[1] is not None
                assert r[2] is not None and r[2] <= 1
                if want_d_inf is not None:
                    assert r[2] == want_d_inf, (label, name, r[2], want_d_inf)
        checks.append({"label": label, "d": d, "points": [list(p) for p in pts],
                       "conflict": want_conflict,
                       "witness_d_inf_pairwise": vb[2]})
        return vb

    add("adjacent_linear_wrap_0_1", [[0], [1]], 1, True, 1)
    add("adjacent_cyclic_wrap_0_6", [[0], [6]], 1, True, 1)
    add("d1_nonconflict_gap_2", [[0], [2]], 1, False)
    add("duplicate_point", [[0, 0], [0, 0]], 2, True, 0)
    add("d2_cyclic_corner_conflict", [[0, 0], [6, 6]], 2, True, 1)
    add("d2_one_coord_gap_2_nonconflict", [[0, 0], [2, 0]], 2, False)
    add("d2_diagonal_adjacent_conflict", [[0, 0], [1, 1]], 2, True, 1)
    add("d2_adjacent_plus_gap2", [[0, 0], [1, 2]], 2, False)
    add("d3_duplicate_with_valid_pair", [[0, 0, 0], [2, 2, 2], [0, 0, 0]], 3, True, 0)
    add("d3_mixed_coords_conflict", [[0, 0, 0], [6, 1, 0]], 3, True, 1)
    add("d3_one_coord_gap2_nonconflict", [[0, 0, 0], [6, 1, 2]], 3, False)
    return {"cases": len(checks), "all_passed": True, "details": checks}


def section_seeds():
    """Run independent A_grid, A_index, B_fast on all four campaign seeds."""
    seed_files = {
        "d5_M367": {"d": 5, "M": 367, "txt": "d5_M367.txt"},
        "d6_M1120": {"d": 6, "M": 1120, "json": "d6_M1120.json"},
        "d8_M12143": {"d": 8, "M": 12143, "txt": "d8_M12143.txt"},
        "d10_M134705": {"d": 10, "M": 134705, "json": "d10_M134705.json"},
    }
    rows = {}
    for key, meta in seed_files.items():
        d, M = meta["d"], meta["M"]
        original = SEEDS_DIR / (meta.get("txt") or meta.get("json"))
        wrapper = HERE / "seed_witnesses" / f"{key}_witness.json"
        with open(wrapper, encoding="utf-8") as f:
            obj = json.load(f)
        pts = obj["points"]
        assert len(pts) == M and all(len(p) == d for p in pts)
        t0 = time.perf_counter()
        ra = z.conflict_bigint_difference_shifts(pts, d)
        ta = time.perf_counter() - t0
        t1 = time.perf_counter()
        ri = z.conflict_bigint_index_symbols(pts, d)
        ti = time.perf_counter() - t1
        t2 = time.perf_counter()
        rb = z.conflict_direct_fast(pts, d)
        tb = time.perf_counter() - t2
        assert ra[0] is False and ri[0] is False and rb[0] is False, (key, ra, ri, rb)
        assert len(set(map(tuple, pts))) == M
        rows[key] = {
            "seed_file": f"seeds/{original.name}",
            "seed_sha256": _sha256_file(original),
            "wrapper_sha256": _sha256_file(wrapper),
            "d": d,
            "M": M,
            "unique_points": M,
            "method_A_grid": {"conflict": ra[0], "pair": ra[1], "witness_d_inf": ra[2],
                              "seconds": round(ta, 6)},
            "method_A_index": {"conflict": ri[0], "pair": ri[1], "witness_d_inf": ri[2],
                               "seconds": round(ti, 6)},
            "method_B_fast": {"conflict": rb[0], "pair": rb[1], "witness_d_inf": rb[2],
                              "seconds": round(tb, 6)},
            "methods_agree": True,
            "zero_conflict": True,
        }
        print(f"  seed {key}: d={d} M={M} A_grid={ra[0]} ({ta:.2f}s) "
              f"A_index={ri[0]} ({ti:.2f}s) B_fast={rb[0]} ({tb:.2f}s)")
    return rows


def main():
    start = time.perf_counter()
    results = {
        "schema": "qd-p6-w11-independent-tests-v1",
        "semantics": "conflict iff max_k min(|a_k-b_k|, 7-|a_k-b_k|) <= 1; "
                     "zero-conflict iff every pair has D_inf >= 2",
        "environment": {
            "python": sys.version.split()[0],
            "executable": sys.executable,
            "numpy": __import__("numpy").__version__,
            "PYTHONDONTWRITEBYTECODE": "1",
            "flags": "-B -W error",
        },
    }
    print("[1/7] distance sanity")
    results["distance_sanity"] = section_distance_sanity()
    print("[2/7] d=1 exhaustive all 128 subsets")
    results["d1_exhaustive"] = section_d1_exhaustive()
    print("  zero-conflict subsets:", results["d1_exhaustive"]["zero_conflict_subsets"],
          "/", results["d1_exhaustive"]["subsets_total"],
          "pinned-vs-literal-wording disagreements:",
          results["d1_exhaustive"]["pinned_vs_literal_wording_disagreements"])
    print("[3/7] d=2 exhaustive size<=4 (231526) + all 4x4-window subsets (65536)")
    results["d2_exhaustive"] = section_d2_exhaustive()
    a = results["d2_exhaustive"]["all_subsets_cardinality_le_4"]
    b = results["d2_exhaustive"]["all_subsets_of_4x4_window"]
    print(f"  size<=4: total={a['total']} zero={a['zero_conflict']} conflict={a['conflict']}")
    print(f"  4x4 window: total={b['total']} zero={b['zero_conflict']} conflict={b['conflict']}")
    print("[4/7] random small codes d=1..6")
    results["random_small"] = section_random_small()
    print(f"  trials={results['random_small']['trials']} "
          f"conflicts={results['random_small']['conflict_cases']}")
    print("[5/7] random greedy zero-conflict codes d=1..4")
    results["random_greedy_codes"] = section_random_greedy_codes()
    print(f"  trials={results['random_greedy_codes']['total_trials']} sizes="
          f"{ {k: (v['min_size'], v['max_size']) for k, v in results['random_greedy_codes']['sizes_by_d'].items()} }")
    print("[6/7] random medium codes d=3..8 M=300..800")
    results["random_medium"] = section_random_medium()
    print(f"  cases={len(results['random_medium']['cases'])} all_agree={results['random_medium']['all_agree']}")
    print("[7/7] structured conflict/non-conflict cases")
    results["structured_conflicts"] = section_structured_conflicts()
    print(f"  cases={results['structured_conflicts']['cases']} all_passed=True")
    print("Running campaign seeds (d10 takes tens of seconds; loaded host may be slower)...")
    results["seeds"] = section_seeds()
    results["total_seconds"] = round(time.perf_counter() - start, 3)
    out_json = OUT_DIR / "independent_tests.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, sort_keys=True)
        f.write("\n")
    print("WROTE", out_json)
    print("TOTAL_SECONDS", results["total_seconds"])


if __name__ == "__main__":
    main()
