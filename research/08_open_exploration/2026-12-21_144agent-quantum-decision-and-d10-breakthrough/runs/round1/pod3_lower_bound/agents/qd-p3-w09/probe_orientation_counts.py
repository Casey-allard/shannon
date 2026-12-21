#!/usr/bin/env python3
"""Quick exact count of valid partial Gao orientations for every distinct
prior d=5 M=367 code found by scan_prior_codes.py."""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent
D = 5


def confusable(a, b):
    return all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(D))


def count_valid(pairs):
    t = len(pairs)
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    # state 1 -> PH=R_i,PV=Q_i ; state 2 -> PH=Q_i,PV=R_i
    get = []
    for i in range(t):
        get.append({0: None, 1: (R[i], Q[i]), 2: (Q[i], R[i])})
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
    data = json.loads((AGENT_DIR / "prior_codes_census.json").read_text())
    out = []
    for c in data["codes"]:
        t0 = time.time()
        pairs = [(tuple(r), tuple(q)) for r, q in c["private_pairs"]]
        counts = count_valid(pairs)
        rec = {
            "hash": c["hash"], "t": c["t_private_pairs"],
            "source": c["sources"][0],
            "valid_orientation_counts_by_t": {str(k): counts[k] for k in range(1, len(counts))},
            "total_valid_orientations": sum(counts),
            "seconds": round(time.time() - t0, 2),
        }
        out.append(rec)
        print(c["hash"][:10], "t=", c["t_private_pairs"], "valid=", sum(counts),
              "by_t=", {k: counts[k] for k in range(1, len(counts)) if counts[k]}, "sec", rec["seconds"], flush=True)
    (AGENT_DIR / "orientation_counts.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
