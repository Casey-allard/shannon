#!/usr/bin/env python3
"""Random HNF-lattice sampling for d=4 and d=5.

Uniform-ish sampling: pick a diagonal factorization of M (uniform over ordered
tuples), then upper entries uniform in their HNF ranges.  Evaluates exact
packing score t = min_{0!=r in R} max_i cyc_M(r_i) (valid iff 7 t >= 2 M).
"""
from __future__ import annotations
import sys, time, json, random
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from lattice_torus import eval_B  # noqa: E402
from hnf_search import factorizations  # noqa: E402


def rand_hnf(M, d, rng):
    facs = list(factorizations(M, d))
    diag = facs[int(rng.integers(0, len(facs)))]
    H = [[0] * d for _ in range(d)]
    for j in range(d):
        H[j][j] = diag[j]
    for j in range(d):
        for i in range(j):
            H[i][j] = int(rng.integers(0, diag[j]))
    return H


def main():
    mode = sys.argv[1]
    if mode == "d5":
        Ms = [int(x) for x in sys.argv[2].split(",")]
        B = int(sys.argv[3]) if len(sys.argv) > 3 else 200
        seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
        rng = np.random.default_rng(seed)
        out = {}
        t0 = time.time()
        for M in Ms:
            th = (2 * M + 6) // 7
            best = None
            nok = 0
            allf = []
            for b in range(B):
                H = rand_hnf(M, 5, rng)
                r = eval_B(H)
                if r is None or r["t"] is None:
                    continue
                t = r["t"]
                allf.append(t)
                if best is None or t > best[0]:
                    best = (t, H)
                if 7 * t >= 2 * M:
                    nok += 1
                    print("OK", M, "t", t, "H", H, flush=True)
            out[M] = {"B": B, "threshold": th, "best_t": best[0], "best_H": best[1],
                      "best_rmin7": 7.0 * best[0] / M, "n_ok": nok,
                      "frac_max": float(np.mean(allf)) if allf else None}
            print(M, out[M], "elapsed", round(time.time() - t0, 1), flush=True)
        (HERE / f"random_hnf_d5_{seed}.json").write_text(json.dumps(out, indent=1) + "\n")
    elif mode == "d4":
        Ms = [int(x) for x in sys.argv[2].split(",")]
        B = int(sys.argv[3]) if len(sys.argv) > 3 else 500
        seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
        rng = np.random.default_rng(seed)
        out = {}
        t0 = time.time()
        for M in Ms:
            th = (2 * M + 6) // 7
            best = None
            nok = 0
            allf = []
            for b in range(B):
                H = rand_hnf(M, 4, rng)
                r = eval_B(H)
                if r is None or r["t"] is None:
                    continue
                t = r["t"]
                allf.append(t)
                if best is None or t > best[0]:
                    best = (t, H)
                if 7 * t >= 2 * M:
                    nok += 1
                    if nok <= 3:
                        print("OK", M, "t", t, "H", H, flush=True)
            out[M] = {"B": B, "threshold": th, "best_t": best[0], "best_H": best[1],
                      "best_rmin7": 7.0 * best[0] / M, "n_ok": nok,
                      "frac_max": float(np.mean(allf)) if allf else None}
            print(M, out[M], "elapsed", round(time.time() - t0, 1), flush=True)
        (HERE / f"random_hnf_d4_{seed}.json").write_text(json.dumps(out, indent=1) + "\n")
    else:
        raise SystemExit("mode?")


if __name__ == "__main__":
    main()
