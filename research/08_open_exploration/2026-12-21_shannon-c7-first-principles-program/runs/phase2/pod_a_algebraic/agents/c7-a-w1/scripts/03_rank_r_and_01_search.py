#!/usr/bin/env python3
"""Rank-r d=2 sampling + 0/1 local search for G_p(C7).

Parts:
 A. Alternating-projection samples on rank<=r feasible manifolds for r=8..14.
 B. Simulated-annealing / local search over the 56 allowed off-diagonal 0/1
    entries of M (diagonal blocks fixed I2, nonedges 0), starting from N7 and
    random patterns, for p in {0.02,0.1,0.5}.
Writes ../outputs/03_rank_r_and_01_search.json
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def edge_mask_matrix():
    mask = np.zeros((14, 14), dtype=bool)
    for i in range(7):
        for a in range(2):
            for j in range(7):
                d = min(abs(i - j), 7 - abs(i - j))
                if d == 1:
                    for b in range(2):
                        mask[2*i+a, 2*j+b] = True
    return mask


EDGE = edge_mask_matrix()


def proj_aff(M):
    X = np.zeros_like(M)
    X[EDGE] = M[EDGE]
    for i in range(7):
        X[2*i:2*i+2, 2*i:2*i+2] = np.eye(2)
    return X


def trunc(M, r):
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    return (U[:, :r] * s[:r][None, :]) @ Vh[:r, :]


def score_sv(s, p, tol=1e-9):
    s = np.where(s > tol, s, 0.0)
    return float(np.sum(s ** p) / 2.0)


def n7_matrix():
    N = np.zeros((14, 14), dtype=float)
    for i in range(7):
        # diagonal I2
        N[2*i, 2*i] = 1.0
        N[2*i+1, 2*i+1] = 1.0
        # pair clique P_i={(i,0),(i+1,1)}
        u = 2*i
        v = 2*((i+1) % 7) + 1
        N[u, v] = 1.0
        N[v, u] = 1.0
    return N


def sample_rank(r, trials, seed=0):
    rng = np.random.default_rng(seed)
    good = []
    best = None
    ps = [0.005, 0.02, 0.05, 0.1, 0.2, 0.5]
    for t in range(trials):
        scale = 10.0 ** rng.uniform(-0.8, 0.8)
        M = proj_aff(scale * (rng.standard_normal((14, 14)) + 1j * rng.standard_normal((14, 14))))
        X = M.copy()
        Z = X
        beta = rng.uniform(0.3, 1.0)
        for it in range(500):
            Y = proj_aff(X)
            Z = trunc(Y, r)
            X = X + beta * (Z - Y) if t % 2 else Z
        Z = trunc(proj_aff(Z), r)
        res = float(np.linalg.norm(proj_aff(Z) - Z))
        s = np.linalg.svd(Z, compute_uv=False)
        scores = {str(p): score_sv(s, p) for p in ps}
        ev = np.linalg.eigvals(Z)
        rec = {"trial": t, "residual": res, "rank": int(np.sum(s > 1e-7)),
               "scores": scores,
               "singular_values": [float(x) for x in s],
               "eig_real": [float(x.real) for x in sorted(ev, key=lambda z: (z.real, z.imag))],
               "eig_imag": [float(x.imag) for x in sorted(ev, key=lambda z: (z.real, z.imag))]}
        if res < 1e-7:
            good.append(rec)
            if best is None or min(scores.values()) < best["min_score"]:
                best = {"min_score": min(scores.values()), **rec}
    return {"r": r, "trials": trials, "n_good": len(good),
            "best_good": best, "good_records": good}


def zero_one_search(p, n_restarts=24, steps=1500, seed=0):
    rng = np.random.default_rng(seed + int(1000 * p))
    N = n7_matrix()
    # bit list of allowed offdiag positions that are 1 in N7
    positions = [(i, j) for i in range(14) for j in range(14) if EDGE[i, j]]
    idx = {pos: k for k, pos in enumerate(positions)}
    nbits = len(positions)

    def make(bits):
        M = np.eye(14)
        for k, (i, j) in enumerate(positions):
            if bits[k]:
                M[i, j] = 1.0
        return M

    def val(M):
        s = np.linalg.svd(M, compute_uv=False)
        return score_sv(s, p)

    n7bits = np.zeros(nbits, dtype=np.int8)
    for i in range(14):
        for j in range(14):
            if N[i, j] != 0 and i != j:
                n7bits[idx[(i, j)]] = 1
    assert n7bits.sum() == 14
    best_global = (val(N), n7bits.copy(), "N7")

    for restart in range(n_restarts):
        if restart == 0:
            bits = n7bits.copy()
        else:
            bits = (rng.random(nbits) < rng.uniform(0.05, 0.5)).astype(np.int8)
            # ensure maybe diagonal only valid
        M = make(bits); cur = val(M)
        temp0 = 0.05 * abs(cur - 3.5) + 0.02 if restart else 0.02
        for step in range(steps):
            k = int(rng.integers(nbits))
            bits[k] ^= 1
            M2 = make(bits)
            new = val(M2)
            T = temp0 * (1.0 - step / steps) + 1e-6
            if new < cur or rng.random() < math.exp(-(new - cur) / T):
                cur = new
                if cur < best_global[0]:
                    best_global = (cur, bits.copy(), f"restart{restart}_step{step}")
            else:
                bits[k] ^= 1
        if restart == 0:
            print("p", p, "after N7 SA", cur, "best", best_global[0], flush=True)
    val_b, bits_b, src = best_global
    M_b = make(bits_b)
    s_b = np.linalg.svd(M_b, compute_uv=False)
    return {
        "p": p, "best_value": float(val_b), "source": src,
        "ones_offdiag": int(bits_b.sum()),
        "singular_values": [float(x) for x in s_b],
        "matrix": M_b.astype(int).tolist(),
        "n7_value": float(val(N)),
    }


def main():
    t0 = time.time()
    out = {"rank_r_sampling": {}, "zero_one": {}}
    # Rank r sampling (complement rank7 done in script 01)
    for r in (8, 9, 10, 12, 14):
        print("sampling rank", r, flush=True)
        rr = sample_rank(r, trials=14, seed=100 + r)
        out["rank_r_sampling"][str(r)] = {
            "r": r, "n_good": rr["n_good"], "best_good": rr["best_good"],
        }
        print("rank", r, "n_good", rr["n_good"],
              "best", None if rr["best_good"] is None else
              (rr["best_good"]["min_score"], rr["best_good"]["scores"]), flush=True)
    for p in (0.02, 0.1, 0.5):
        print("0/1 search p", p, flush=True)
        rr = zero_one_search(p, n_restarts=16, steps=1200, seed=7)
        out["zero_one"][str(p)] = rr
        print("0/1 p", p, "best", rr["best_value"], "N7", rr["n7_value"],
              "ones", rr["ones_offdiag"], "src", rr["source"], flush=True)
    out["runtime_sec"] = time.time() - t0
    (OUT / "03_rank_r_and_01_search.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "03_rank_r_and_01_search.json", flush=True)


if __name__ == "__main__":
    main()
