#!/usr/bin/env python3
"""Heuristic search for a {-1,0,1}-dissociated length-14 sequence in F_7^5.

Such a sequence is equivalent to a k=9 (r=5) valid subgroup H of F_7^14
with H cap {-1,0,1}^14 = {0}; H itself would have size 7^9 = 40,353,607,
which would beat the d=14 threshold 15,236,456.

Energy = number of subset-sum collisions among the 2^14 subset sums in F_7^5.
It is exactly 0 iff all subset sums are distinct iff the columns are dissociated.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

P = 7
G = P ** 5
OUT = Path(__file__).resolve().parent


def enc5(arr: np.ndarray) -> np.ndarray:
    arr = np.asarray(arr, dtype=np.int64)
    return arr @ (P ** np.arange(5, dtype=np.int64))


C01_7 = np.array(list(itertools.product((0, 1), repeat=7)), dtype=np.int64)
C01_14 = np.array(list(itertools.product((0, 1), repeat=14)), dtype=np.int64)
C3_7 = np.array(list(itertools.product((-1, 0, 1), repeat=7)), dtype=np.int64) % P


def subset_sum_distinct_count(A: np.ndarray) -> int:
    L = (C01_7 @ A[:, :7].T) % P
    R = (C01_7 @ A[:, 7:].T) % P
    sums = (L[:, None, :] + R[None, :, :]) % P
    idx = enc5(sums.reshape(-1, 5))
    return int(np.unique(idx).size)


def collision_energy(A: np.ndarray) -> int:
    return 16384 - subset_sum_distinct_count(A)


def relation_count(A: np.ndarray) -> int:
    """Exact number of nonzero b in {-1,0,1}^14 with A b = 0 modulo 7."""
    L = (C3_7 @ A[:, :7].T) % P
    R = ((-(C3_7 @ A[:, 7:].T)) % P)
    cl = np.bincount(enc5(L), minlength=G).astype(np.int64)
    cr = np.bincount(enc5(R), minlength=G).astype(np.int64)
    return int(np.dot(cl, cr) - 1)


def exact_subset_sums_distinct(A: np.ndarray) -> bool:
    idx = enc5((C01_14 @ A.T) % P)
    return int(np.unique(idx).size) == 16384


def greedy_attempt(rng: np.random.Generator, max_len: int = 14):
    """Randomized greedy extension using subset sums (never accepts a collision)."""
    cols = []
    S = np.zeros((1, 5), dtype=np.int64)  # subset sums (rows)
    for m in range(max_len):
        # candidate vectors: try random ones; accept v if (S+v) disjoint S
        found = None
        for _ in range(400):
            v = rng.integers(0, P, size=5, dtype=np.int64)
            Sv = (S + v[None, :]) % P
            # check overlap using encoded sorted arrays
            s_idx = enc5(S)
            sv_idx = enc5(Sv)
            if np.intersect1d(s_idx, sv_idx).size == 0:
                found = v
                break
        if found is None:
            break
        cols.append(found.copy())
        S = np.vstack([S, (S + found[None, :]) % P])
    if len(cols) < max_len:
        return None, len(cols)
    A = np.array(cols, dtype=np.int64).T  # 5 x 14
    return A, 14


def sa_search(seed: int, steps: int, time_limit: float):
    rng = np.random.default_rng(seed)
    A = rng.integers(0, P, size=(5, 14), dtype=np.int64)
    E = relation_count(A)
    bestE = E
    bestA = A.copy()
    T0, T1 = 20.0, 0.1
    t0 = time.time()
    for step in range(1, steps + 1):
        if step % 1000 == 0 and time.time() - t0 > time_limit:
            break
        frac = min(1.0, step / max(1, steps))
        T = T0 * (T1 / T0) ** frac
        Ap = A.copy()
        mv = rng.integers(0, 4)
        j = int(rng.integers(0, 14))
        if mv == 0:
            Ap[:, j] = rng.integers(0, P, size=5)
        elif mv == 1:
            i = int(rng.integers(0, 5))
            Ap[i, j] = (Ap[i, j] + int(rng.integers(1, P))) % P
        elif mv == 2:
            # swap two columns
            k = int(rng.integers(0, 14))
            Ap[:, [j, k]] = Ap[:, [k, j]]
        else:
            # add one random column to another
            k = int(rng.integers(0, 14))
            if k != j:
                Ap[:, j] = (Ap[:, j] + Ap[:, k]) % P
        Ep = relation_count(Ap)
        if Ep <= E or rng.random() < math.exp((E - Ep) / T):
            A, E = Ap, Ep
            if E < bestE:
                bestE, bestA = E, A.copy()
                if bestE == 0:
                    break
        if step % 10000 == 0 and E > 20:
            # occasional restart
            A = rng.integers(0, P, size=(5, 14), dtype=np.int64)
            E = relation_count(A)
            if E < bestE:
                bestE, bestA = E, A.copy()
    return bestA, bestE, step


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20261221
    steps = int(sys.argv[2]) if len(sys.argv) > 2 else 30000
    tlimit = float(sys.argv[3]) if len(sys.argv) > 3 else 120.0
    results = []
    best_overall = None
    t0 = time.time()
    for r in range(6):
        if time.time() - t0 > tlimit:
            break
        A0, E0, st = sa_search(seed + 1000 * r, steps, max(1.0, tlimit - (time.time() - t0)))
        rel = relation_count(A0)
        dist = subset_sum_distinct_count(A0)
        results.append({"restart": r, "energy": int(E0), "distinct_subset_sums": dist,
                        "exact_nonzero_signed_relations": rel})
        if best_overall is None or E0 < best_overall[1]:
            best_overall = (A0, E0)
        print(json.dumps(results[-1]), flush=True)
        if E0 == 0:
            break
    out = {"seed": seed, "steps_per_restart": steps, "time_limit_sec": tlimit,
           "restarts": results,
           "found_zero_energy": bool(best_overall is not None and best_overall[1] == 0)}
    if best_overall is not None:
        A = best_overall[0]
        # Independent exact check: enumerate all 2^14 subset sums directly.
        direct_distinct = exact_subset_sums_distinct(A)
        out["best_A_columns"] = A.T.tolist()
        out["best_energy"] = int(best_overall[1])
        out["best_exact_relation_count"] = int(relation_count(A))
        out["best_direct_subset_sums_distinct"] = bool(direct_distinct)
    (OUT / "dissociated14_search.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "best_A_columns"}, indent=2))


if __name__ == "__main__":
    main()
