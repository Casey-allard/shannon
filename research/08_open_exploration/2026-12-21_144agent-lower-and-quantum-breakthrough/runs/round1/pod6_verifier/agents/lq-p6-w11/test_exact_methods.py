"""Deterministic cross-agreement tests for the exact discrete check methods."""

from __future__ import annotations

import itertools
import json
import random
import time
from pathlib import Path

from exact_methods import (
    MethodUnavailable,
    conflicts_point_bitsets,
    conflicts_trie,
    conflicts_universe_bitmask,
    direct_numpy,
    direct_python,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SEEDS = ROOT / "seeds"
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)
OUT = RESULTS / "exact_tests.json"


def parse_seed(path):
    pts = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def all_methods(pts, d, universe=True, numpy_direct=True, trie=True):
    out = {"point_bitsets": conflicts_point_bitsets(pts, d)}
    out["direct_python"] = direct_python(pts, d)
    if numpy_direct:
        out["direct_numpy"] = direct_numpy(pts, d)
    if universe:
        out["universe_bitmask"] = conflicts_universe_bitmask(pts, d)
    if trie:
        out["trie"] = conflicts_trie(pts, d)
    return out


def main():
    rows = []
    passed = 0
    failed = 0

    def check(name, condition, detail=None):
        nonlocal passed, failed
        good = bool(condition)
        passed += int(good)
        failed += int(not good)
        rows.append({"name": name, "pass": good, "detail": detail})
        print("%s  %-52s %s" % ("PASS" if good else "FAIL", name,
                                "" if detail is None else detail))

    # 1. Random small sets: all five methods must agree exactly on valid/invalid.
    rng = random.Random(20261221)
    agree = True
    agree_detail = None
    trials = 0
    for d in range(1, 6):
        for _ in range(120):
            M = rng.randint(1, min(14, 7 ** d))
            pts = [tuple(rng.randrange(7) for _ in range(d)) for _ in range(M)]
            res = all_methods(pts, d)
            vals = {k: bool(v["valid"]) for k, v in res.items()}
            trials += 1
            if len(set(vals.values())) != 1:
                agree = False
                agree_detail = {"d": d, "pts": pts, "vals": vals}
                break
        if not agree:
            break
    check("random_cross_method_agreement", agree,
          "trials=%d%s" % (trials, "" if agree else " detail=%r" % (agree_detail,)))

    # 2. Every conflict case must be reported by every method; first pair must be real.
    rng = random.Random(20261222)
    pair_ok = True
    pair_detail = None
    trials = 0
    for d in range(1, 5):
        for _ in range(120):
            # biased dense alphabet 0..2 makes conflicts common
            M = rng.randint(2, 10)
            pts = [tuple(rng.randrange(3) for _ in range(d)) for _ in range(M)]
            base = conflicts_point_bitsets(pts, d, max_report=5)
            if base["valid"]:
                continue
            trials += 1
            pairs = base["first_conflicts"]
            if not pairs:
                pair_ok = False
                pair_detail = "no pair reported"
                break
            a, b = pairs[0]
            if a == b or not all(min(abs(pts[a][i] - pts[b][i]),
                                     7 - abs(pts[a][i] - pts[b][i])) <= 1
                                 for i in range(d)):
                pair_ok = False
                pair_detail = {"bad_pair": [a, b], "pts": pts}
                break
            for name in ("direct_python", "direct_numpy", "universe_bitmask", "trie"):
                if name == "direct_numpy":
                    r = direct_numpy(pts, d)
                elif name == "universe_bitmask":
                    try:
                        r = conflicts_universe_bitmask(pts, d)
                    except MethodUnavailable:
                        continue
                elif name == "trie":
                    r = conflicts_trie(pts, d)
                else:
                    r = direct_python(pts, d)
                if r["valid"]:
                    pair_ok = False
                    pair_detail = {"method": name, "pts": pts}
                    break
            if not pair_ok:
                break
        if not pair_ok:
            break
    check("planted_conflict_all_methods_agree", pair_ok,
          "conflict_cases=%d%s" % (trials, "" if pair_ok else " detail=%r" % (pair_detail,)))

    # 3. Valid product code {0,2,4}^d: all methods valid.
    prod_ok = True
    prod_detail = {}
    for d in range(1, 6):
        pts = list(itertools.product((0, 2, 4), repeat=d))
        res = all_methods(pts, d)
        vals = {k: bool(v["valid"]) for k, v in res.items()}
        prod_detail[d] = {"M": len(pts), "vals": vals}
        if not all(vals.values()):
            prod_ok = False
    check("valid_product_024_d1_to_d5", prod_ok, json.dumps(prod_detail, sort_keys=True))

    # 4. Explicit wrap-around edge cases with expected validity.
    edge_cases = [
        (1, [(0,), (6,)], False),
        (1, [(0,), (2,)], True),
        (1, [(0,), (5,)], True),
        (1, [(6,), (1,), (3,)], True),
        (2, [(0, 0), (1, 1)], False),
        (2, [(0, 0), (2, 1)], True),
        (2, [(0, 0), (5, 1)], True),
        (2, [(0, 6), (1, 0)], False),
        (2, [(0, 6), (2, 1)], True),
        (2, [(6, 6), (0, 0)], False),
        (2, [(6, 6), (1, 1)], True),
        (2, [(0, 0), (6, 0)], False),
        (2, [(0, 0), (6, 6)], False),
        (3, [(0, 0, 0), (0, 0, 1)], False),
        (3, [(0, 0, 0), (0, 2, 1)], True),
        (3, [(6, 6, 0), (0, 0, 1)], False),
        (4, [(0, 0, 0, 0), (2, 2, 2, 2), (3, 3, 3, 3)], False),
    ]
    edge_ok = True
    edge_bad = []
    for d, pts, exp in edge_cases:
        res = all_methods(pts, d)
        vals = {k: bool(v["valid"]) for k, v in res.items()}
        if any(v != exp for v in vals.values()):
            edge_ok = False
            edge_bad.append({"d": d, "pts": pts, "expected": exp, "vals": vals})
    check("explicit_wrap_and_edge_cases", edge_ok,
          "cases=%d%s" % (len(edge_cases), "" if edge_ok else " bad=%r" % edge_bad))

    # 5. Seeds d4..d8: all methods that are size-feasible agree valid.
    seed_ok = True
    seed_detail = {}
    for d, M in [(4, 108), (5, 367), (6, 1118), (7, 3686), (8, 12143)]:
        pts = parse_seed(SEEDS / ("d%d_M%d.txt" % (d, M)))
        if len(pts) != M:
            seed_ok = False
            seed_detail[d] = "wrong M"
            continue
        t0 = time.perf_counter()
        r = conflicts_point_bitsets(pts, d)
        dt = time.perf_counter() - t0
        seed_detail[d] = {"M": M, "point_bitsets_valid": r["valid"], "t": round(dt, 4)}
        if not r["valid"]:
            seed_ok = False
        # trie feasible for all seeds; universe feasible d<=6; numpy direct d<=5
        rt = conflicts_trie(pts, d)
        seed_detail[d]["trie_valid"] = rt["valid"]
        if not rt["valid"]:
            seed_ok = False
        if d <= 6:
            ru = conflicts_universe_bitmask(pts, d)
            seed_detail[d]["universe_valid"] = ru["valid"]
            if not ru["valid"]:
                seed_ok = False
        if d <= 5:
            rn = direct_numpy(pts, d)
            seed_detail[d]["direct_numpy_valid"] = rn["valid"]
            if not rn["valid"]:
                seed_ok = False
    check("seed_records_all_feasible_methods_valid", seed_ok,
          json.dumps(seed_detail, sort_keys=True))

    # 6. Plant one conflict in a large valid product subset; all methods invalid.
    d = 8
    rng = random.Random(7)
    base = list(itertools.product((0, 2, 4), repeat=d))
    subset = rng.sample(base, 2000)
    bad = list(subset)
    bad.append(tuple((v + 1) % 7 if i == 0 else v for i, v in enumerate(subset[0])))
    res = all_methods(bad, d, universe=True)
    vals = {k: bool(v["valid"]) for k, v in res.items()}
    check("planted_conflict_large_product_subset", all(v is False for v in vals.values()),
          json.dumps(vals, sort_keys=True))

    # 7. Duplicate exact points are invalid in every method.
    d = 3
    dup_pts = [(0, 0, 0), (2, 2, 2), (0, 0, 0)]
    res = all_methods(dup_pts, d)
    check("duplicate_points_invalid_all_methods",
          all(not v["valid"] for v in res.values()),
          {k: v["valid"] for k, v in res.items()})

    # 8. MethodUnavailable guards do not allocate huge objects.
    guard_ok = True
    guard_detail = {}
    try:
        conflicts_universe_bitmask([(0,) * 12, (2,) + (0,) * 11], 12, max_bits=1 << 30)
        guard_ok = False
        guard_detail["universe_d12"] = "did not raise"
    except MethodUnavailable as exc:
        guard_detail["universe_d12"] = str(exc)
    try:
        direct_numpy([(0,), (2,)], 1, max_n=1)
        guard_ok = False
        guard_detail["direct_max_n"] = "did not raise"
    except MethodUnavailable as exc:
        guard_detail["direct_max_n"] = str(exc)
    try:
        conflicts_trie(list(itertools.product((0, 2, 4), repeat=6)), 6, max_nodes=3)
        guard_ok = False
        guard_detail["trie_max_nodes"] = "did not raise"
    except MethodUnavailable as exc:
        guard_detail["trie_max_nodes"] = str(exc)
    check("method_unavailable_guards", guard_ok, json.dumps(guard_detail, sort_keys=True))

    # 9. Determinism: repeated runs identical.
    pts = parse_seed(SEEDS / "d5_M367.txt")
    r1 = conflicts_point_bitsets(pts, 5)
    r2 = conflicts_point_bitsets(pts, 5)
    check("determinism_point_bitsets", r1 == r2, None)

    summary = {
        "agent": "lq-p6-w11",
        "suite": "exact_methods_cross_agreement",
        "passed": passed,
        "failed": failed,
        "rows": rows,
    }
    OUT.write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print("\nTOTAL passed=%d failed=%d -> %s" % (passed, failed, OUT))
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
