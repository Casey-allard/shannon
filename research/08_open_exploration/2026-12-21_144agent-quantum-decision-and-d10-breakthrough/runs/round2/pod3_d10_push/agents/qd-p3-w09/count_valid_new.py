#!/usr/bin/env python3
"""Count valid partial Gao orientations (independent complementary
transversals) of a newly found d=5 M=367 code JSON with 'points' and
'private_pairs'."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path


def confusable(a, b):
    return all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(5))


def count_valid(pairs):
    t = len(pairs)
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    get = [{0: None, 1: (R[i], Q[i]), 2: (Q[i], R[i])} for i in range(t)]
    compat = [[None] * t for _ in range(t)]
    for i in range(t):
        for j in range(i + 1, t):
            m = {}
            for a in (0, 1, 2):
                for b in (0, 1, 2):
                    if a == 0 or b == 0:
                        m[(a, b)] = True
                        continue
                    phi, pvi = get[i][a]
                    phj, pvj = get[j][b]
                    m[(a, b)] = (not confusable(phi, phj)) and (not confusable(pvi, pvj))
            compat[i][j] = m
    counts = [0] * (t + 1)
    state = [0] * t

    def rec(i, picked):
        if i == t:
            counts[picked] += 1
            return
        for a in (0, 1, 2):
            ok = True
            for j in range(i):
                if not compat[j][i][(state[j], a)]:
                    ok = False
                    break
            if ok:
                state[i] = a
                rec(i + 1, picked + (1 if a else 0))

    rec(0, 0)
    return counts


def main():
    path = Path(sys.argv[1])
    d = json.loads(path.read_text())
    pairs = [(tuple(r), tuple(q)) for r, q in d["private_pairs"]]
    print("t_priv", len(pairs), flush=True)
    t0 = time.time()
    counts = count_valid(pairs)
    print("valid by t:", {k: counts[k] for k in range(1, len(counts)) if counts[k]},
          "total", sum(counts[1:]), "seconds", round(time.time() - t0, 2), flush=True)


if __name__ == "__main__":
    main()
