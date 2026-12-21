#!/usr/bin/env python3
"""qd-p3-w01: independent exact re-verification of the d=10 M=134705 seed.

Two exact, independent conflict checks:
  Method A: big-integer grid bitset over all 7^10 ambient cells.  The set B of
            occupied cells is shifted by every nonzero displacement in
            {-1,0,+1}^10 using exact Python big-int cyclic digit shifts; a
            conflict exists iff the shifted union intersects B.
  Method B: direct cyclic pair check accelerated by base-7 prefix bucketing.
            Points are sorted by their first k=6 coordinates; for each query
            point all 3^k neighbouring prefix keys (+-1 mod 7 coordinate-wise)
            are located, and every candidate is tested with the literal cyclic
            Chebyshev condition min(|dx|, 7-|dx|) <= 1 on all 10 coordinates.
            No bitmask is used.  Calibration fixtures (including wrap-around-
            only conflicts) are run first.

Also reproduces the SHA-256 of the seed file and the exact integer baseline
comparison M*10^(16d) > 32588407547461085^d.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error reverify_seed.py
"""
from pathlib import Path
from decimal import Decimal, getcontext
from fractions import Fraction
import hashlib
import itertools
import json
import time

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEED = CAMP / "seeds" / "d10_M134705.json"
ROOT = HERE.parents[7]
OLD_SEED = (
    ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
    / "runs/round1/pod3_blowup/agents/lq-p3-w07"
    / "lq-p3-w07-discrete-d10-M134705-v1.json"
)
EXPECTED_SHA = "c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b"
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16


# ---------------------------------------------------------------------------
# Method A: big-integer grid bitset with cyclic digit shifts
# ---------------------------------------------------------------------------
def _repeat_pattern(base: int, period: int, reps: int) -> int:
    """Repeat the low-`period`-bit pattern `base` `reps` times."""
    res = 0
    block = base
    used = 0
    span = 1
    n = reps
    while n:
        if n & 1:
            res |= block << (used * period)
            used += span
        n >>= 1
        if n:
            block |= block << (span * period)
            span <<= 1
    return res


def _coord_masks(d: int, j: int):
    """Bit masks selecting cells whose coordinate j is 0, or 6."""
    s = 7 ** j
    period = 7 * s
    reps = 7 ** (d - j - 1)
    low = (1 << s) - 1
    zero = _repeat_pattern(low, period, reps)
    six = zero << (6 * s)
    return s, zero, six


def method_a_bigint_grid(points, d):
    """Return (conflict_found, detail).  Exact Python big-int arithmetic."""
    nbits = 7 ** d
    buf = bytearray((nbits + 7) // 8)
    pow7 = [7 ** j for j in range(d)]
    seen = {}
    for i, p in enumerate(points):
        idx = sum(p[j] * pow7[j] for j in range(d))
        if buf[idx >> 3] & (1 << (idx & 7)):
            return True, {"kind": "duplicate", "pair": [seen[idx], i], "cell": idx}
        buf[idx >> 3] |= 1 << (idx & 7)
        seen[idx] = i
    B = int.from_bytes(buf, "little")
    if len(points) <= 1:
        return False, None
    reach = 0  # union of B shifted by nonzero deltas in already-processed coords
    for j in range(d):
        s, zero, six = _coord_masks(d, j)
        T = reach | B
        # cyclic shift +1 and -1 along coordinate j (index base 7, digit j)
        plus = ((T & ~six) << s) | ((T & six) >> (6 * s))
        minus = ((T & ~zero) >> s) | ((T & zero) << (6 * s))
        reach = reach | plus | minus
        del T, plus, minus, zero, six
    bad = reach & B
    if bad == 0:
        return False, None
    # Diagnostic: recover a conflicting pair only if a small scan is feasible.
    # (For accepted witnesses bad==0, so this path is not needed.)
    return True, {"kind": "adjacent_pair_present", "bad_bits": int(bad.bit_count())}


# ---------------------------------------------------------------------------
# Method B: periodic KD-tree candidate enumeration + literal cyclic check
# ---------------------------------------------------------------------------
def _cyclic_chebyshev_ok(a, b):
    return all(min((a[j] - b[j]) % 7, (b[j] - a[j]) % 7) <= 1 for j in range(len(a)))


def method_b_direct_cyclic(points, d):
    """Direct cyclic Chebyshev pair check via base-7 prefix bucketing (numpy)."""
    M = len(points)
    if M <= 1:
        return False, None
    arr = np.asarray(points, dtype=np.int64)
    if arr.min() < 0 or arr.max() >= 7:
        raise ValueError("coordinates must lie in 0..6")
    k = min(d, 6)
    pow7k = 7 ** np.arange(k, dtype=np.int64)
    keys = (arr[:, :k] * pow7k[None, :]).sum(axis=1)
    order = np.argsort(keys, kind="stable")
    sorted_keys = keys[order]
    offsets = np.asarray(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int64)
    R = offsets.shape[0]
    batch_size = 256
    for start in range(0, M, batch_size):
        stop = min(start + batch_size, M)
        Q = arr[start:stop, :k]
        nkeys = (((Q[:, None, :] + offsets[None, :, :]) % 7) * pow7k[None, None, :]).sum(axis=2)
        nkeys = nkeys.ravel()
        left = np.searchsorted(sorted_keys, nkeys, side="left")
        right = np.searchsorted(sorted_keys, nkeys, side="right")
        counts = right - left
        sel = np.flatnonzero(counts > 0)
        if sel.size == 0:
            continue
        cnt = counts[sel]
        pair_rows = start + (sel // R)
        starts = left[sel]
        cum = np.cumsum(cnt)
        prior = cum - cnt
        within = np.arange(int(cnt.sum()), dtype=np.int64) - np.repeat(prior, cnt)
        cand_pos = np.repeat(starts, cnt) + within
        cand_idx = order[cand_pos]
        pair_i = np.repeat(pair_rows, cnt)
        if k < d:
            drem = arr[pair_i, k:] - arr[cand_idx, k:]
            drem = np.abs(drem)
            drem = np.minimum(drem, 7 - drem)
            ok = np.all(drem <= 1, axis=1)
        else:
            ok = np.ones(pair_i.size, dtype=bool)
        ok &= pair_i != cand_idx
        if bool(ok.any()):
            pos = int(np.flatnonzero(ok)[0])
            i = int(pair_i[pos])
            j = int(cand_idx[pos])
            if i > j:
                i, j = j, i
            return True, {"kind": "direct_cyclic_conflict", "pair": [i, j],
                          "num_checked_rows": int(pair_i.size)}
    return False, None


def calibrate():
    """Tiny fixtures: both methods must detect/clear and agree."""
    tests = [
        ("clear_2pt", [[0, 0, 0, 0, 0], [2, 0, 0, 0, 0]], False),
        ("wrap_pair_coord0", [[0, 0, 0, 0, 0], [6, 0, 0, 0, 0]], True),
        ("wrap_pair_all", [[6, 6, 6, 6, 6], [0, 0, 0, 0, 0]], True),
        ("near_diag", [[1, 2, 3, 4, 5], [0, 1, 2, 3, 4]], True),
        ("far_diag_wrap", [[1, 0, 0, 0, 0], [2, 6, 0, 0, 0]], True),
        ("clear_wrap_boundary", [[0, 0, 0, 0, 0], [2, 0, 0, 0, 0], [6, 6, 2, 0, 0]], False),
    ]
    out = []
    for name, pts, expect in tests:
        ca, _ = method_a_bigint_grid(pts, 5)
        cb, _ = method_b_direct_cyclic(pts, 5)
        assert ca == expect and cb == expect, (name, ca, cb, expect)
        out.append({"fixture": name, "expected_conflict": expect,
                    "method_a": bool(ca), "method_b": bool(cb)})
    return out


def main():
    getcontext().prec = 80
    t0 = time.time()
    raw = SEED.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    obj = json.loads(raw.decode())
    points = [tuple(int(v) for v in p) for p in obj["points"]]
    d = int(obj["d"])
    M = int(obj["claimed_M"])
    assert d == 10 and M == 134705 and len(points) == M

    selftests = calibrate()

    # structural checks
    in_range = all(len(p) == d and all(0 <= v <= 6 for v in p) for p in points)
    unique_count = len(set(points))
    struct_ok = in_range and unique_count == M

    t_a = time.time()
    conf_a, det_a = method_a_bigint_grid(points, d)
    t_a = time.time() - t_a

    t_b = time.time()
    conf_b, det_b = method_b_direct_cyclic(points, d)
    t_b = time.time() - t_b

    # baseline exact integer comparison
    lhs = M * (10 ** (16 * d))
    rhs = BASELINE_NUM ** d
    beats = bool(lhs > rhs)
    minimal_M = rhs // (10 ** (16 * d)) + 1
    root = str(Decimal(M) ** (Decimal(1) / Decimal(d)))[:45]
    baseline_dec = str(Decimal(BASELINE_NUM) / Decimal(BASELINE_DEN))
    # root - baseline as Decimal difference
    delta_root = Decimal(M) ** (Decimal(1) / Decimal(d)) - Decimal(BASELINE_NUM) / Decimal(BASELINE_DEN)

    # point-array digest and sorted base-7 digest for reproducibility
    sorted_ids = sorted(sum(p[j] * (7 ** j) for j in range(d)) for p in points)
    digest_sorted = hashlib.sha256(
        ("\n".join(str(v) for v in sorted_ids) + "\n").encode()
    ).hexdigest()
    digest_bytes = hashlib.sha256(np.asarray(points, dtype=np.uint8).tobytes()).hexdigest()

    old_exists = OLD_SEED.exists()
    old_sha = hashlib.sha256(OLD_SEED.read_bytes()).hexdigest() if old_exists else None

    result = {
        "agent": "qd-p3-w01",
        "input": {
            "seed_path_relative_to_campaign": "seeds/d10_M134705.json",
            "seed_bytes": len(raw),
            "sha256": sha,
            "expected_sha256": EXPECTED_SHA,
            "sha256_matches_expected": sha == EXPECTED_SHA,
            "prior_materialized_witness_path_checked": str(OLD_SEED.relative_to(ROOT)),
            "prior_materialized_witness_sha256": old_sha,
            "sha256_matches_prior_witness": old_sha == sha if old_sha is not None else None,
            "witness_id": obj["witness_id"],
            "kind": obj["kind"],
            "d": d,
            "claimed_M": M,
            "len_points": len(points),
            "coordinates_integer_0_to_6": bool(in_range),
            "unique_points": int(unique_count),
            "duplicates_unique": unique_count == M,
            "points_sha256_uint8_rowmajor": digest_bytes,
            "sorted_base7_ids_sha256": digest_sorted,
        },
        "methods": {
            "method_a": {
                "name": "bigint_grid_cyclic_digit_shift_union",
                "n_ambient_bits": 7 ** d,
                "conflict_found": bool(conf_a),
                "detail": det_a,
                "seconds": round(t_a, 3),
            },
            "method_b": {
                "name": "base7_prefix_bucket_candidate_pairs_plus_literal_cyclic_Chebyshev_pairwise_check",
                "prefix_coordinates": 6,
                "neighbour_prefix_keys_per_point": 729,
                "conflict_found": bool(conf_b),
                "detail": det_b,
                "seconds": round(t_b, 3),
            },
            "methods_agree": bool(conf_a) == bool(conf_b),
            "calibration_fixtures": selftests,
        },
        "verdict": {
            "structurally_valid": bool(struct_ok),
            "zero_conflicts_both_methods": (not conf_a) and (not conf_b) and struct_ok,
            "status": "verified" if (struct_ok and not conf_a and not conf_b) else "rejected",
        },
        "baseline_integer_comparison": {
            "baseline_fraction": "32588407547461085/10^16 = 3.2588407547461085",
            "d": d,
            "M": M,
            "lhs_M_times_10_pow_16d": str(lhs),
            "rhs_baseline_num_pow_d": str(rhs),
            "beats_baseline": beats,
            "rhs_minus_lhs": str(rhs - lhs),
            "minimal_integer_M_to_beat_baseline": int(minimal_M),
            "shortfall_to_threshold": int(minimal_M - M),
            "root_decimal_45": root,
            "baseline_decimal": baseline_dec,
            "root_minus_baseline_decimal_sci": f"{delta_root:.6E}",
            "pure_cartesian_product_367_sq": 367 ** 2,
            "improvement_over_pure_cartesian_product": M - 367 ** 2,
        },
        "wall_seconds": round(time.time() - t0, 3),
    }
    out = HERE / "reverify_seed.json"
    out.write_text(json.dumps(result, indent=1) + "\n")
    print("sha256", sha, "matches_expected", sha == EXPECTED_SHA)
    print("points", M, "unique", unique_count, "in_range", in_range)
    print("method_a conflict", conf_a, "seconds", round(t_a, 3))
    print("method_b conflict", conf_b, "seconds", round(t_b, 3))
    print("calibration fixtures", len(selftests), "all passed")
    print("verdict", result["verdict"]["status"])
    print("root", root, "beats_baseline", beats, "minimal_M", minimal_M,
          "shortfall", minimal_M - M)
    print("wrote", out.name)


if __name__ == "__main__":
    main()
