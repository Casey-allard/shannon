#!/usr/bin/env python3
"""Exact integer tools for C_7^D independent-set witnesses (no floats)."""
import itertools
import json
import os

import numpy as np


def cyclic_distance(a, b, mod=7):
    """Exact Python-int cyclic distance on Z_mod."""
    d = abs(int(a) - int(b))
    return min(d, mod - d)


def verify_discrete_points(points, D):
    """Verify points are distinct integer vectors in [0,6]^D, pairwise independent
    in the strong product C_7^{\boxtimes D} (i.e. for every pair some coordinate
    has cyclic distance >= 2).  Returns a dict with two independent exact methods.
    """
    pts = [tuple(int(x) for x in p) for p in points]
    out = {"d": D, "claimed_M": len(pts)}
    problems = []
    if any(len(p) != D for p in pts):
        problems.append("wrong coordinate dimension")
    if any(not (0 <= x <= 6) for p in pts for x in p):
        problems.append("coordinate outside [0,6]")
    if len(set(pts)) != len(pts):
        problems.append("duplicate points")
    out["format_ok"] = not problems
    out["format_problems"] = problems
    if problems:
        out["ok"] = False
        return out

    N = 7 ** D
    weights = [7 ** (D - 1 - j) for j in range(D)]
    idx = [sum(p[j] * weights[j] for j in range(D)) for p in pts]

    # ------------------------------------------------------------------
    # METHOD A: big-integer bitmask box check.
    # mask has one bit per point in base-7 order.  For each point p, build
    # the Python int box_mask of its closed strong-product neighborhood
    # p + {-1,0,1}^D (mod 7) and require (box_mask & mask) == (1 << p).
    # This is equivalent to pairwise zero-conflict and uses exact big ints.
    # ------------------------------------------------------------------
    mask = 0
    for p in idx:
        if mask & (1 << p):
            out["ok"] = False
            out["error"] = "duplicate bit"
            return out
        mask |= (1 << p)
    offsets = list(itertools.product((-1, 0, 1), repeat=D))
    bad_a = []
    for p, pid in zip(pts, idx):
        box_mask = 0
        for off in offsets:
            q = tuple((p[j] + off[j]) % 7 for j in range(D))
            qid = sum(q[j] * weights[j] for j in range(D))
            box_mask |= (1 << qid)
        inter = box_mask & mask
        if inter != (1 << pid):
            # find offending point
            extra_bits = inter & ~(1 << pid)
            qs = []
            b = extra_bits
            while b:
                lsb = b & -b
                qi = lsb.bit_length() - 1
                b ^= lsb
                q = [0] * D
                x = qi
                for j in range(D - 1, -1, -1):
                    q[j] = x % 7
                    x //= 7
                qs.append(q)
            bad_a.append({"point": list(p), "conflicting_points_in_box": qs})
    out["method_A_bigint_bitmask_box"] = {
        "bitset_size_bits": N,
        "num_points": len(pts),
        "num_offsets_per_box": len(offsets),
        "bad_points": bad_a[:20],
        "num_bad_points": len(bad_a),
        "ok": len(bad_a) == 0,
    }

    # ------------------------------------------------------------------
    # METHOD B: direct pairwise cyclic-coordinate Chebyshev loop (Python ints).
    # ------------------------------------------------------------------
    bad_b = []
    min_maxdist = None
    min_pair = None
    n_pairs = 0
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            md = 0
            for q in range(D):
                d = cyclic_distance(pi[q], pj[q], 7)
                if d > md:
                    md = d
            n_pairs += 1
            if md < 2:
                bad_b.append({"i": i, "j": j, "points": [list(pi), list(pj)],
                              "max_cyclic_coord_distance": md})
            if min_maxdist is None or md < min_maxdist:
                min_maxdist = md
                min_pair = [i, j]
    out["method_B_direct_pairwise_chebyshev"] = {
        "num_pairs_checked": n_pairs,
        "expected_pairs": len(pts) * (len(pts) - 1) // 2,
        "num_conflicts": len(bad_b),
        "bad_pairs": bad_b[:20],
        "min_over_pairs_of_max_coordinate_cyclic_distance": min_maxdist,
        "attained_at_pair": min_pair,
        "ok": len(bad_b) == 0 and min_maxdist is not None and min_maxdist >= 2,
    }
    out["ok"] = bool(out["format_ok"] and out["method_A_bigint_bitmask_box"]["ok"]
                     and out["method_B_direct_pairwise_chebyshev"]["ok"])
    out["two_methods_agree"] = (out["method_A_bigint_bitmask_box"]["ok"]
                                == out["method_B_direct_pairwise_chebyshev"]["ok"])
    return out


def load_discrete_witness(path):
    with open(path, "r", encoding="utf-8") as f:
        w = json.load(f)
    return w


def save_json(path, obj):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, sort_keys=True)
