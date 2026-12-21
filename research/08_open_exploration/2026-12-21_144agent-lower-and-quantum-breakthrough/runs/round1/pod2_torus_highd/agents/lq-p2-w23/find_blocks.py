#!/usr/bin/env python3
"""Find / certify small 'cube-injective' linear maps A: F_7^d -> F_7^m.

A is called cube-injective iff it is injective on {0,1}^d, equivalently all
2^d subset sums of its columns are distinct, equivalently
ker(A) cap {0,+-1}^d = {0}, equivalently H=ker(A) is a B-avoiding subspace.

Outputs blocks.json with the block matrices and exact checks.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261221)


def subset_sums(A: np.ndarray) -> np.ndarray:
    """A: (m, d) int array.  Returns (2^d, m) array of all subset sums mod 7."""
    m, d = A.shape
    S = np.zeros((1, m), dtype=np.int64)
    for i in range(d):
        S = np.concatenate([S, (S + A[:, i][None, :]) % 7], axis=0)
    return S


def is_cube_injective(A: np.ndarray) -> bool:
    A = np.asarray(A, dtype=np.int64) % 7
    m, d = A.shape
    if 2 ** d > 7 ** m:
        return False
    S = subset_sums(A)
    # encode rows base 7 (m <= 8)
    w = (7 ** np.arange(m, dtype=np.int64))
    codes = S @ w
    return len(np.unique(codes)) == 2 ** d


def random_cube_injective(m: int, d: int, trials: int = 200000,
                          seed: int | None = None):
    rng = np.random.default_rng(seed if seed is not None else int(RNG.integers(1 << 30)))
    for t in range(trials):
        A = rng.integers(0, 7, size=(m, d), dtype=np.int64)
        if is_cube_injective(A):
            return A, t + 1
    return None, trials


def main():
    out = {"blocks": {}}
    # --- basic known blocks
    A12 = np.array([[1, 3]], dtype=np.int64)          # m=1, d=2 (= f(1))
    A25 = np.array([[1, 0, 1, 1, 3],
                    [0, 1, 2, 4, 1]], dtype=np.int64)  # m=2, d=5 (= f(2)), from DFS
    for name, A in [("m1_d2", A12), ("m2_d5", A25)]:
        ok = is_cube_injective(A)
        print(name, "cube-injective:", ok)
        assert ok
        out["blocks"][name] = {"A": A.tolist(), "m": A.shape[0], "d": A.shape[1],
                               "cube_injective": ok}
    # --- m=3, d=7 (expect f(3)=7) via random search
    t0 = time.time()
    A37, tries = random_cube_injective(3, 7, trials=20000, seed=12345)
    print("m=3,d=7 random search:", "FOUND" if A37 is not None else "not found",
          "tries", tries, "time", round(time.time() - t0, 2))
    if A37 is not None:
        out["blocks"]["m3_d7"] = {"A": A37.tolist(), "m": 3, "d": 7,
                                  "cube_injective": True, "tries": tries}
    # --- m=3, d=8 impossible by theta (see theory note): 2^8=256<=343 but
    #     H=ker(A) would be independent of size 7^5=16807 > vartheta(C7)^8.
    # --- f(4) = 10 via block diagonal of two m=2,d=5 blocks
    A410 = np.zeros((4, 10), dtype=np.int64)
    A410[:2, :5] = A25
    A410[2:, 5:] = A25
    ok = is_cube_injective(A410)
    print("m=4,d=10 blockdiag(2x5,2x5) cube-injective:", ok)
    assert ok
    out["blocks"]["m4_d10"] = {"A": A410.tolist(), "m": 4, "d": 10,
                               "cube_injective": True,
                               "note": "block diagonal of two m=2,d=5 blocks"}
    # --- smaller blocks by dropping columns (subset of columns stays injective)
    for (m, dmax, A) in [(2, 5, A25), (3, 7, A37), (4, 10, A410)]:
        if A is None:
            continue
        for d in range(m, dmax + 1):
            Ad = A[:, :d]
            ok = is_cube_injective(Ad)
            if ok:
                out["blocks"][f"m{m}_d{d}"] = {"A": Ad.tolist(), "m": m, "d": d,
                                              "cube_injective": True,
                                              "note": f"prefix columns of m{m}_d{dmax}"}
            if d == dmax:
                break
    # --- exact upper bounds for f(m): counting floor(m log_2 7) and theta
    #     f(m) <= floor(m * log_7(vartheta(C7)) / (1 - log_7(vartheta(C7))))
    #     (derived in theory note); just record the counting bounds here.
    out["counting_upper"] = {str(m): int(np.floor(m * np.log2(7) + 1e-12))
                             for m in range(1, 8)}
    (HERE / "blocks.json").write_text(json.dumps(out, indent=1, sort_keys=True))
    print("wrote blocks.json:", sorted(out["blocks"].keys()))


if __name__ == "__main__":
    main()
