#!/usr/bin/env python3
"""Coordinate-wise maximality check of the d6 M=1120 start in the compressed
5D-prefix / 1D-tail representation."""
import json
import os
import sys
import time
import collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d6_lift_lib as L
import numpy as np


def main():
    t0 = time.time()
    state, pts, obj = L.load_start_state()
    M = L.state_size(state)
    U = L.state_to_U(state)
    F = L.forbidden_masks(U)
    out = {"M": M, "active_prefixes": len(state),
           "M_from_points": len(pts)}
    allowed = L.FULL7 ^ F
    # active sanity
    bad = []
    for p, mask in state.items():
        if mask & F[p]:
            bad.append(int(p))
    out["bad_active_count"] = len(bad)
    out["bad_active"] = bad[:20]

    inactive_potential = []
    alpha_hist = collections.Counter()
    for p in range(L.D5N):
        if int(state.get(p, 0)) != 0:
            continue
        a = int(allowed[p])
        if a:
            sz, cells = L.max_independent_allowed(a)
            if sz > 0:
                inactive_potential.append((sz, p, a, cells))
                alpha_hist[sz] += 1
    inactive_potential.sort(reverse=True, key=lambda x: x[0])
    out["inactive_with_allowed"] = len(inactive_potential)
    out["inactive_alpha_hist"] = dict(alpha_hist)
    out["sum_alpha_inactive"] = sum(x[0] for x in inactive_potential)
    out["top_inactive"] = [
        {"gain": sz, "prefix": L.decode_prefix(p), "allowed_bits": int(a),
         "chosen_tails": [t for t in range(7) if (cells >> t) & 1]}
        for sz, p, a, cells in inactive_potential[:26]
    ]

    active_enlarge = []
    for p, mask in state.items():
        a = int(allowed[p])
        sz, cells = L.max_independent_allowed(a)
        if sz > mask.bit_count():
            active_enlarge.append({
                "prefix": L.decode_prefix(int(p)),
                "cur": mask.bit_count(), "best": sz,
                "chosen_tails": [t for t in range(7) if (cells >> t) & 1],
            })
    active_enlarge.sort(key=lambda x: -(x["best"] - x["cur"]))
    out["active_enlarge_count"] = len(active_enlarge)
    out["active_enlarge"] = active_enlarge[:30]

    # tail mask size distribution of active state
    out["tail_size_hist"] = dict(sorted(collections.Counter(
        m.bit_count() for m in state.values()).items()))
    out["elapsed"] = time.time() - t0
    print(json.dumps(out, indent=2))
    with open(os.path.join(L.HERE, "collapse_analysis_d6.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
