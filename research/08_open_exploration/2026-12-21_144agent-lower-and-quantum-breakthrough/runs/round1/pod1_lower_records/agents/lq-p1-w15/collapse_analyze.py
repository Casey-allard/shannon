#!/usr/bin/env python3
"""Analyze the lifted-prefix state of the d=7 M=3686 seed and greedy add moves."""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lift_lib as L
import numpy as np


def main():
    t0 = time.time()
    state = L.load_d7_seed()
    M = L.state_size(state)
    U = L.state_to_U(state)
    F = L.forbidden_masks(U)
    out = {"M": M, "active_prefixes": len(state), "time_load": time.time() - t0}

    # sanity: active state valid vs its own F
    bad_active = []
    for p, mask in state.items():
        if mask & F[p]:
            bad_active.append(int(p))
        if not L.independent2(mask):
            bad_active.append(-int(p) - 1)
    out["bad_active"] = bad_active[:20]
    out["bad_active_count"] = len(bad_active)

    allowed = L.FULL49 ^ F
    # potential additions: inactive prefixes with allowed != 0
    potential = []
    import collections
    alpha_hist = collections.Counter()
    for p in range(L.D5N):
        if p in state:
            continue
        a = int(allowed[p])
        if a:
            sz, cells = L.max_independent_allowed(a)
            if sz > 0:
                potential.append((sz, p, a, cells))
                alpha_hist[sz] += 1
    potential.sort(reverse=True, key=lambda x: x[0])
    out["inactive_with_allowed"] = len(potential)
    out["potential_gain_if_all_added_sequential"] = None
    out["potential_alpha_hist"] = dict(alpha_hist)
    out["top_potential"] = [
        {"gain": sz, "prefix": L.decode_prefix(p), "allowed_bits": int(a),
         "cells": [[c // 7, c % 7] for c in range(49) if (cells >> c) & 1]}
        for sz, p, a, cells in potential[:30]
    ]
    out["sum_alpha_all_inactive"] = sum(sz for sz, _, _, _ in potential)

    # Active prefixes where max independent within allowed > current size
    active_enlarge = []
    for p, mask in state.items():
        a = int(allowed[p])
        sz, cells = L.max_independent_allowed(a)
        if sz > mask.bit_count():
            active_enlarge.append({
                "prefix": L.decode_prefix(p),
                "cur": mask.bit_count(), "best": sz,
                "cells": [[c // 7, c % 7] for c in range(49) if (cells >> c) & 1],
            })
    active_enlarge.sort(key=lambda x: -(x["best"] - x["cur"]))
    out["active_enlarge_count"] = len(active_enlarge)
    out["active_enlarge_top"] = active_enlarge[:20]

    out["elapsed"] = time.time() - t0
    print(json.dumps({k: v for k, v in out.items() if k != "top_potential"} | {"top_potential": out["top_potential"][:5]}, indent=2))
    with open(os.path.join(L.HERE, "collapse_analysis.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh)


if __name__ == "__main__":
    main()
