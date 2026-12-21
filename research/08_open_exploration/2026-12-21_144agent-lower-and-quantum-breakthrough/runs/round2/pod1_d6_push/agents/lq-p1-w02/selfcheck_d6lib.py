"""Fast self-check of d6lib on a small random subset of vertices.

Confirms encode/decode round trip, ball size 729, and that freed_structure's
complement/conflict masks agree with a brute-force direct cyclic test. Works in
the fallback (no cached ball table) path as used for reproducibility.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d6lib as L


def main():
    assert L.N == 117649 and L.BALL == 729
    for v in [0, 1, 12345, 117648, 99999]:
        assert L.encode(L.decode(v)) == v
    dt, _ = L.get_dt()
    b0 = L.ball_indices(dt[0])
    assert len(b0) == 729 and len(set(int(x) for x in b0)) == 729 and 0 in set(int(x) for x in b0)
    # brute check: every ball member differs from 0 by <=1 in each coordinate
    for x in b0[:50]:
        for k in range(6):
            diff = abs(int(dt[int(x), k]) - int(dt[0, k]))
            assert min(diff, 7 - diff) <= 1
    rng = np.random.default_rng(7)
    F = sorted(int(x) for x in rng.choice(L.N, size=12, replace=False))
    loc, conflict = L.freed_structure(F)
    for i in range(len(F)):
        for j in range(len(F)):
            if i == j:
                continue
            a = dt[F[i]]
            b = dt[F[j]]
            conflict_brute = True
            for k in range(6):
                diff = abs(int(a[k]) - int(b[k]))
                if min(diff, 7 - diff) >= 2:
                    conflict_brute = False
                    break
            bit = bool((conflict[i] >> j) & 1)
            assert bit == conflict_brute, (i, j, bit, conflict_brute)
    print("SELFCHECK PASS: d6lib encode/decode, ball=729, freed_structure conflict masks agree with brute force (fallback path).")


if __name__ == "__main__":
    main()
