#!/usr/bin/env python3
"""Deterministic tests for discrete_verify.py (lq-p6-w14).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_discrete_verify.py

Writes test_results.json next to this script and prints [PASS]/[FAIL] lines.
Exits nonzero if any test fails.
"""

from __future__ import annotations

import itertools
import json
import random
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import discrete_verify as dv

SEEDS_DIR = HERE.parents[4] / "seeds"
SEED_SPECS = [(4, 108), (5, 367), (6, 1118), (7, 3686), (8, 12143)]


def _load_seed(d: int, M: int):
    path = SEEDS_DIR / f"d{d}_M{M}.txt"
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append([int(x) for x in s.split()])
    assert len(pts) == M, (path, len(pts), M)
    return pts


def _cyc_conflict(a, b) -> bool:
    """Reference direct cyclic Chebyshev conflict predicate (test oracle)."""
    assert len(a) == len(b)
    for x, y in zip(a, b):
        diff = abs(x - y)
        if not (diff <= 1 or diff == 6):
            return False
    return True


TESTS = []


def test(fn):
    TESTS.append(fn)
    return fn


# ---------------------------------------------------------------------------


@test
def test_seed_records_dual_method():
    for d, M in SEED_SPECS:
        pts = _load_seed(d, M)
        assert len(pts) == M
        a = dv.verify_bitmask(pts, d)
        b = dv.verify_direct_bucketed(pts, d)
        assert a["ok"] is True, (d, M, a)
        assert b["ok"] is True, (d, M, b)
        assert a["reason"] is None and b["reason"] is None
        assert a["shifted_union_in_domain"] is True
        assert a["M"] == M and b["M"] == M
    return "d=4..8 seeds (108,367,1118,3686,12143) pass bitmask + direct_bucketed"


@test
def test_seed_mutations_fail_and_agree():
    details = []
    for d, M in SEED_SPECS:
        base = _load_seed(d, M)
        # (i) duplicate point
        dup = base + [list(base[0])]
        a = dv.verify_bitmask(dup, d)
        b = dv.verify_direct_bucketed(dup, d)
        assert not a["ok"] and not b["ok"], (d, a, b)
        assert a["reason"] == "duplicate_point"
        assert b["reason"] == "duplicate_point"
        assert a["conflict_pair"][0] != a["conflict_pair"][1]
        # (ii) near conflict: +1 mod 7 on coordinate 0 of point 0
        q = list(base[0])
        q[0] = (q[0] + 1) % 7
        bad = base + [q]
        a = dv.verify_bitmask(bad, d)
        b = dv.verify_direct_bucketed(bad, d)
        assert not a["ok"] and not b["ok"], (d, a, b)
        # bitmask conflict pair must be a genuine cyclic conflict
        i, j = a["conflict_pair"]
        assert i != j and _cyc_conflict(bad[i], bad[j]), (d, a["conflict_pair"])
        # if q was already in the set this is a duplicate; otherwise a conflict
        if q in base:
            assert a["reason"] == "duplicate_point"
            assert b["reason"] == "duplicate_point"
        else:
            assert a["reason"] == "conflict"
            assert b["reason"] == "conflict"
        # (iii) global translation by +1 mod 7 preserves independence
        shifted = [[(c + 1) % 7 for c in p] for p in base]
        a2 = dv.verify_bitmask(shifted, d)
        b2 = dv.verify_direct_bucketed(shifted, d)
        assert a2["ok"] and b2["ok"], (d, a2, b2)
        details.append(f"d{d}:dup+near+translate")
    return ",".join(details)


@test
def test_wrap_boundary_examples():
    cases = [
        ([(6, 0), (0, 0)], 2, False, "single-coordinate 6->0 wrap conflict"),
        ([(6, 3), (0, 3)], 2, False, "wrap conflict with other coord equal"),
        ([(6, 6, 6), (0, 0, 0)], 3, False, "all-coordinate wrap conflict"),
        ([(6, 0), (0, 1)], 2, False, "wrap + ordinary +1 conflict"),
        ([(6, 0), (0, 2)], 2, True, "wrap-near but coordinate 1 distance 2"),
        ([(6, 6, 0), (0, 0, 1)], 3, False, "diagonal (1,1,1) conflict across wraps"),
        ([(6, 0), (0, 2), (2, 0)], 2, True, "wrap-near independent triple"),
        ([(6, 5), (0, 6)], 2, False, "mixed wrap, both coords <=1"),
        ([(6, 6), (0, 1)], 2, True, "6->0 in coord 0 is distance 1, but 6->1 in coord 1 is distance 2"),
        ([(6, 6), (0, 2)], 2, True, "one coord cyclic distance 2 -> independent"),
    ]
    for pts, d, exp, label in cases:
        a = dv.verify_bitmask(pts, d)
        b = dv.verify_direct_bucketed(pts, d)
        c = dv.verify_direct_pairwise(pts, d)
        assert a["ok"] == b["ok"] == c["ok"] == exp, (label, a, b, c)
        if not exp:
            i, j = a["conflict_pair"]
            assert _cyc_conflict(pts[i], pts[j]), (label, a["conflict_pair"])
    # Regression demonstration: unmasked left shift misses the 6->0 wrap.
    pts, d = [(6, 0), (0, 0)], 2
    B = (1 << dv.base7_index(pts[0])) | (1 << dv.base7_index(pts[1]))
    s = 7 ** 0
    naive_conflict = ((B << s) & B) != 0
    assert naive_conflict is False  # naive shift would be a false negative
    assert dv.verify_bitmask(pts, d)["ok"] is False
    return f"{len(cases)} targeted wrap/cyclic cases; naive unmasked shift is proven false-negative"


@test
def test_duplicates_and_singletons():
    for pts, d in [
        ([(1, 2, 3), (1, 2, 3)], 3),
        ([], 3),
        ([(0, 0), (1, 2), (1, 2)], 2),
        ([(6, 6), (6, 6)], 2),
    ]:
        a = dv.verify_bitmask(pts, d)
        b = dv.verify_direct_bucketed(pts, d)
        c = dv.verify_direct_pairwise(pts, d)
        assert a["ok"] == b["ok"] == c["ok"]
        if len(pts) >= 2 and len(set(map(tuple, pts))) < len(pts):
            assert not a["ok"] and a["reason"] == "duplicate_point"
            assert b["reason"] == "duplicate_point"
            assert c["reason"] == "duplicate_point"
            # duplicate pairs must have identical coordinates but distinct indices
            for res in (a, b, c):
                i, j = res["conflict_pair"]
                assert i != j and tuple(pts[i]) == tuple(pts[j])
    return "duplicate detection agrees across all three methods; empty/single handled"


@test
def test_empty_singleton_and_1d_edges():
    for d in (1, 2, 5):
        for pts in ([], [[0] * d], [[6] * d]):
            a = dv.verify_bitmask(pts, d)
            b = dv.verify_direct_bucketed(pts, d)
            c = dv.verify_direct_pairwise(pts, d)
            assert a["ok"] and b["ok"] and c["ok"], (d, pts, a, b, c)
    # C7 single-coordinate independent sets: max size 3.
    for pts in ([[0]], [[0], [2]], [[0], [2], [4]], [[1], [3], [5]], [[6], [1], [3]]):
        assert dv.verify_bitmask(pts, 1)["ok"]
        assert dv.verify_direct_bucketed(pts, 1)["ok"]
        assert dv.verify_direct_pairwise(pts, 1)["ok"]
    for pts in ([[0], [6]], [[0], [2], [4], [6]], [[0], [1]], [[2], [3]], [[0], [1], [2], [3], [4], [5], [6]]):
        a = dv.verify_bitmask(pts, 1)
        b = dv.verify_direct_bucketed(pts, 1)
        c = dv.verify_direct_pairwise(pts, 1)
        assert not a["ok"] and not b["ok"] and not c["ok"], (pts, a, b, c)
    # bound: 3^d ternary sets are independent in 1D factors
    t = [[0], [2], [4]]
    assert dv.verify_direct_bucketed(t, 1)["ok"]
    return "empty, singleton, d=1 max independent sets, 1D conflicts all agree"


@test
def test_random_differential_all_methods():
    rng = random.Random(20261221)
    n_conflict = 0
    n_ok = 0
    n_dup = 0
    for trial in range(600):
        d = rng.randint(1, 4)
        M = rng.randint(0, 12)
        mode = rng.random()
        if mode < 0.45:
            # wrap-boundary heavy
            pts = [[rng.choice([0, 1, 6]) for _ in range(d)] for _ in range(M)]
        elif mode < 0.6:
            # clustered near one anchor (many near conflicts)
            anchor = [rng.randrange(7) for _ in range(d)]
            pts = [[(anchor[j] + rng.choice([-1, 0, 1])) % 7 for j in range(d)] for _ in range(M)]
        else:
            pts = [[rng.randrange(7) for _ in range(d)] for _ in range(M)]
        a = dv.verify_bitmask(pts, d)
        b = dv.verify_direct_bucketed(pts, d)
        # choose a non-default k on some trials to exercise all bucket dims
        k = rng.randint(1, d) if trial % 3 == 0 else None
        bb = dv.verify_direct_bucketed(pts, d, k=k) if k is not None else b
        c = dv.verify_direct_pairwise(pts, d)
        assert a["ok"] == b["ok"] == bb["ok"] == c["ok"], (
            trial, d, pts, a, b, bb, c
        )
        # Validate any reported pair
        for res in (a, b, bb, c):
            if not res["ok"]:
                i, j = res["conflict_pair"]
                assert 0 <= i < M and 0 <= j < M and i != j
                if res["reason"] == "duplicate_point":
                    assert tuple(pts[i]) == tuple(pts[j])
                else:
                    assert _cyc_conflict(pts[i], pts[j]), (trial, res)
        if not a["ok"]:
            n_conflict += 1
            if a["reason"] == "duplicate_point":
                n_dup += 1
        else:
            n_ok += 1
    # sanity: mix has both outcomes
    assert n_conflict > 20 and n_ok > 20, (n_ok, n_conflict)
    return f"600 random trials agree across bitmask/bucketed/pairwise (ok={n_ok}, conflict={n_conflict}, dup={n_dup})"


@test
def test_random_differential_d5_d6_sizes():
    rng = random.Random(77)
    checked = 0
    for trial in range(60):
        d = rng.choice([5, 6])
        M = rng.randint(10, 60)
        # Sample from ternary^d so many trials are independent; mutate one point
        base = [list(t) for t in itertools.product((0, 2, 4), repeat=d)]
        pts = rng.sample(base, M)
        if trial % 2 == 0 and M >= 2:
            # add a neighbor of a point (conflict) or leave independent
            p = pts[0]
            j = rng.randrange(d)
            q = list(p)
            q[j] = (q[j] + rng.choice([-1, 1])) % 7
            pts.append(q)
        a = dv.verify_bitmask(pts, d)
        b = dv.verify_direct_bucketed(pts, d)
        assert a["ok"] == b["ok"], (trial, d, a, b)
        if not b["ok"]:
            i, j = b["conflict_pair"]
            assert tuple(pts[i]) == tuple(pts[j]) or _cyc_conflict(pts[i], pts[j])
        checked += 1
    return f"{checked} d=5,6 random mixed trials agree"


@test
def test_ternary_and_product_dense_sets():
    for d in range(1, 8):
        pts = [list(t) for t in itertools.product((0, 2, 4), repeat=d)]
        a = dv.verify_bitmask(pts, d)
        b = dv.verify_direct_bucketed(pts, d)
        assert a["ok"] and b["ok"], (d, a, b)
        if d <= 5:
            assert dv.verify_direct_pairwise(pts, d)["ok"]
    # dense products: I4 x I5 (d=9) is the largest cheap-to-build product here
    I4 = _load_seed(4, 108)
    I5 = _load_seed(5, 367)
    prods = [
        ([a + list(b) for a in I4 for b in itertools.product((0, 2, 4), repeat=1)], 5, 324),
        ([a + list(b) for a in I4 for b in itertools.product((0, 2, 4), repeat=2)], 6, 972),
        ([a + list(b) for a in I4 for b in itertools.product((0, 2, 4), repeat=3)], 7, 2916),
        ([a + b for a in I4 for b in I4], 8, 11664),
    ]
    for pts, d, M in prods:
        assert len(pts) == M
        a = dv.verify_bitmask(pts, d)
        b = dv.verify_direct_bucketed(pts, d)
        assert a["ok"] and b["ok"], (d, M, a, b)
    return "ternary^1..7 and dense products d=5..8 pass both methods"


@test
def test_mask_helpers_and_invariants():
    # _repeat_block small exact checks
    assert dv._repeat_block(1, 3, 4) == sum(1 << (3 * k) for k in range(4))
    assert dv._repeat_block(0b101, 4, 3) == sum(0b101 << (4 * k) for k in range(3))
    assert dv._repeat_block((1 << 5) - 1, 5, 1) == (1 << 5) - 1
    # coordinate masks: counts, disjointness, domain
    for d in range(1, 6):
        N = 7 ** d
        for j in range(d):
            s, zero, six, nb = dv._coord_zero_mask(d, j)
            assert nb == N and s == 7 ** j
            assert zero.bit_count() == 7 ** (d - 1)
            assert six.bit_count() == 7 ** (d - 1)
            assert zero & six == 0
            assert zero.bit_length() <= N and six.bit_length() <= N
            assert zero > 0 and six > 6 * s - 1
            # spot check digits at a few indices
            for idx in (0, s - 1, s, 6 * s, N - 1, (N * 3) // 7):
                if idx >= N:
                    continue
                digit = (idx // s) % 7
                assert ((zero >> idx) & 1) == (1 if digit == 0 else 0)
                assert ((six >> idx) & 1) == (1 if digit == 6 else 0)
    # cyclic shift of every single bit equals the expected digit rotation
    for d in (2, 3):
        N = 7 ** d
        for j in range(d):
            s, zero, six, nb = dv._coord_zero_mask(d, j)
            step = max(1, (N * 13) // (1000))
            for idx in range(4, N - 4, step):
                p = [(idx // (7 ** k)) % 7 for k in range(d)]
                # +1
                p2 = list(p)
                p2[j] = (p2[j] + 1) % 7
                want = dv.base7_index(p2)
                got_mask = dv._cyclic_shift_plus(1 << idx, s, six)
                assert got_mask == 1 << want, (d, j, idx)
                # -1
                p3 = list(p)
                p3[j] = (p3[j] - 1) % 7
                want3 = dv.base7_index(p3)
                got_mask3 = dv._cyclic_shift_minus(1 << idx, s, zero)
                assert got_mask3 == 1 << want3, (d, j, idx)
                assert got_mask.bit_length() <= N and got_mask3.bit_length() <= N
    # random sets: shifted union stays inside [0, 7^d)
    rng = random.Random(5)
    for d in (2, 3, 4, 5):
        pts = [[rng.randrange(7) for _ in range(d)] for _ in range(20)]
        res = dv.verify_bitmask(pts, d)
        assert res["shifted_union_in_domain"] is True
        # duplicate-free random sets: compare conflict_endpoints counts sanity
        if res["ok"]:
            assert res["conflict_endpoints"] == 0
        elif res["reason"] == "conflict":
            assert res["conflict_endpoints"] > 0
        else:
            assert res["reason"] == "duplicate_point" and res["conflict_endpoints"] == 0
    return "mask counts, digit checks, single-bit cyclic shifts, domain invariant all exact"


@test
def test_invalid_inputs_rejected():
    bad_cases = [
        ([], 0),
        ([], -1),
        ([], True),
        ([], 2.0),
        ([], "2"),
        ("abc", 2),
        ([[1]], 2),
        ([[1, 2, 3]], 2),
        ([[0, 7]], 2),
        ([[0, -1]], 2),
        ([[0, 1.0]], 2),
        ([[0, True]], 2),
        ([[0, "1"]], 2),
        ([0, 1], 2),
        ([[0, 1], "ab"], 2),
        ([[0, None]], 2),
    ]
    rejected = 0
    for pts, d in bad_cases:
        for fn in (dv.verify_bitmask, dv.verify_direct_bucketed, dv.verify_direct_pairwise):
            try:
                fn(pts, d)
                raise AssertionError(f"{fn.__name__} accepted bad input pts={pts!r} d={d!r}")
            except ValueError:
                rejected += 1
    # Valid edge input: tuples instead of lists work in the library API
    a = dv.verify_bitmask(((0, 0), (2, 2)), 2)
    b = dv.verify_direct_bucketed(((0, 0), (2, 2)), 2)
    assert a["ok"] and b["ok"]
    return f"{len(bad_cases)} malformed input shapes rejected by all 3 methods ({rejected} rejections)"


@test
def test_witness_dict_contract():
    good = {
        "witness_id": "test-d5",
        "kind": "discrete_z7",
        "d": 5,
        "claimed_M": 2,
        "points": [[0, 0, 0, 0, 0], [2, 2, 2, 2, 2]],
        "source": {"pod": "test", "agent": "test", "method": "unit-test"},
    }
    res = dv.verify_witness_dict(good)
    assert res["ok"] is True and res["agreement"] is True and res["errors"] == []
    bads = []
    w = dict(good); w["claimed_M"] = 3; bads.append(("claimed mismatch", w))
    w = dict(good); w["kind"] = "continuous_torus"; bads.append(("wrong kind", w))
    w = dict(good); w["d"] = 4; bads.append(("wrong coordinate length", w))
    w = dict(good); w["points"] = [[0, 0, 0, 0, 0], [0, 0, 0, 0, 7]]; bads.append(("out of range", w))
    w = dict(good); w["points"] = [[0, 0, 0, 0, 0], [0, 0, 0, 0, 1.0]]; bads.append(("float coordinate", w))
    w = dict(good); w["points"] = [[0, 0, 0, 0, 0], [0, 0, 0, 0, 0]]; bads.append(("duplicate", w))
    w = dict(good); w["points"] = [[0, 0, 0, 0, 0], [1, 1, 1, 1, 1]]; bads.append(("conflict", w))
    w = dict(good); w["points"] = "nope"; bads.append(("points not list", w))
    for label, w in bads:
        r = dv.verify_witness_dict(w)
        assert r["ok"] is False, (label, r)
    return f"valid dict accepted; {len(bads)} invalid witness dicts rejected"


@test
def test_bucketed_k_variants():
    rng = random.Random(99)
    for trial in range(80):
        d = rng.randint(1, 5)
        M = rng.randint(0, 20)
        pts = [[rng.choice([0, 1, 2, 6]) if rng.random() < 0.7 else rng.randrange(7) for _ in range(d)] for _ in range(M)]
        c = dv.verify_direct_pairwise(pts, d)
        for k in range(1, d + 1):
            b = dv.verify_direct_bucketed(pts, d, k=k)
            assert b["ok"] == c["ok"], (trial, d, k, pts, b, c)
    return "all k=1..d bucket choices agree with brute force on 80 random trials"


@test
def test_verify_both_fail_closed_structure():
    good = [[0, 0], [2, 2], [4, 4]]
    r = dv.verify_both(good, 2)
    assert r["ok"] and r["agreement"] and r["bitmask"]["ok"] and r["direct_bucketed"]["ok"]
    bad = [[0, 0], [6, 0]]
    r = dv.verify_both(bad, 2)
    assert not r["ok"] and r["agreement"] and not r["bitmask"]["ok"] and not r["direct_bucketed"]["ok"]
    return "verify_both returns ok/agreement on passing and failing fixtures"


def main() -> int:
    results = []
    n_pass = 0
    n_fail = 0
    t_all = time.perf_counter()
    for fn in TESTS:
        t0 = time.perf_counter()
        try:
            detail = fn()
            ok = True
            err = None
        except Exception as e:  # noqa: BLE001
            ok = False
            detail = None
            err = f"{type(e).__name__}: {e}\n{traceback.format_exc()}"
        dt = time.perf_counter() - t0
        if ok:
            n_pass += 1
            print(f"[PASS] {fn.__name__} ({dt:.3f}s) -- {detail}")
        else:
            n_fail += 1
            print(f"[FAIL] {fn.__name__} ({dt:.3f}s)\n{err}")
        results.append(
            {
                "test": fn.__name__,
                "ok": ok,
                "elapsed_s": dt,
                "detail": detail,
                "error": err,
            }
        )
    out = {
        "python": sys.version.split()[0],
        "numpy": __import__("numpy").__version__,
        "total": len(TESTS),
        "passed": n_pass,
        "failed": n_fail,
        "all_pass": n_fail == 0,
        "elapsed_s": time.perf_counter() - t_all,
        "tests": results,
    }
    outpath = HERE / "test_results.json"
    with open(outpath, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"SUMMARY: {n_pass}/{len(TESTS)} passed, {n_fail} failed; wrote {outpath}")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
