#!/usr/bin/env python3
"""Quick probe: randomized greedy independent sets in C_7^{boxtimes 5}."""
import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D = 5
N = 7 ** D
SHIFTS = [tuple(v - 1 for v in s) for s in np.ndindex((3,) * D)]
SHIFT_IDS = [np.array([(s[i] % 7) for i in range(D)], dtype=np.int64) for s in SHIFTS]


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def encode(p):
    idx = 0
    for v in p:
        idx = idx * 7 + v
    return idx


def greedy(rng, order_mode="random"):
    B = np.zeros((7,) * D, dtype=np.int16)
    selected = []
    if order_mode == "random":
        order = rng.permutation(N)
    elif order_mode == "lex_random_slices":
        # random permutation of slices then random within
        order = rng.permutation(N)
    for flat in order:
        x = decode(int(flat))
        if B[x] == 0:
            selected.append(x)
            for s in SHIFTS:
                q = tuple((x[i] + s[i]) % 7 for i in range(D))
                B[q] += 1
    return selected


def main():
    rng = np.random.default_rng(20261221)
    t0 = time.time()
    sizes = []
    best = []
    for r in range(60):
        sel = greedy(rng)
        sizes.append(len(sel))
        if len(sel) > len(best):
            best = sel
    dt = time.time() - t0
    out = {
        "n_samples": len(sizes),
        "seconds": dt,
        "sizes": sizes,
        "min": min(sizes), "max": max(sizes),
        "mean": float(np.mean(sizes)), "std": float(np.std(sizes)),
        "best_size": len(best),
        "histogram": {str(k): int(v) for k, v in zip(*np.unique(sizes, return_counts=True))},
    }
    (HERE / "output_greedy_probe.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    if len(best) > 0:
        (HERE / "greedy_best.txt").write_text("\n".join(" ".join(map(str, p)) for p in sorted(best)) + "\n")


if __name__ == "__main__":
    main()
