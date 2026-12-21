#!/usr/bin/env python3
"""Periodic coset-basis search in Z_7^d (equivalent to torus packings).

For a valid r-dim subspace H <= F_7^d (H cap {-1,0,1}^d = {0}) the quotient
Cayley graph on F_7^{d-r} has connection set D = phi({-1,0,1}^d).  An
independent set of k quotient vertices lifts to a code of size k*7^r.

Usage: python3 search_periodic.py d r target_k H_trials seconds [seed]
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

from coset_common import (all_box, decode_rows, encode_rows, phi_vec,
                          quotient_map, valid_subspace)


def vecs_of_enc(enc_arr, m):
    return decode_rows(np.asarray(enc_arr, dtype=np.int64), m)


def enc_of_vecs(V, m):
    mult = (7 ** np.arange(m, dtype=np.int64))
    return np.asarray(V, dtype=np.int64) @ mult


class QuotientGraph:
    def __init__(self, m, D_vecs):
        self.m = m
        self.n = 7 ** m
        self.pow7 = 7 ** np.arange(m, dtype=np.int64)
        self.V = vecs_of_enc(np.arange(self.n), m).astype(np.int16)
        self.D_vecs = np.asarray(D_vecs, dtype=np.int16) % 7
        # remove duplicate offsets; note 0 is included in D
        enc = enc_of_vecs(self.D_vecs, m)
        order = np.argsort(enc, kind="stable")
        enc = enc[order]
        self.D_vecs = self.D_vecs[order]
        keep = np.concatenate(([True], enc[1:] != enc[:-1]))
        self.D_vecs = self.D_vecs[keep]
        self.deg = len(self.D_vecs) - 1

    def block(self, blocked, v):
        W = (self.V[v][None, :] + self.D_vecs) % 7
        blocked[enc_of_vecs(W, self.m)] = True

    def greedy(self, rng, seed=None):
        blocked = np.zeros(self.n, dtype=bool)
        S = []
        if seed:
            for v in seed:
                v = int(v)
                if blocked[v]:
                    continue
                S.append(v)
                self.block(blocked, v)
        order = rng.permutation(self.n)
        for v in order:
            v = int(v)
            if blocked[v]:
                continue
            S.append(v)
            self.block(blocked, v)
        return S

    def ruin_recreate(self, S, rng, remove_max=3):
        k = len(S)
        rem = int(rng.integers(1, min(remove_max, k) + 1)) if k else 0
        if rem:
            kill = set(int(x) for x in rng.choice(k, size=rem, replace=False))
            base = [v for i, v in enumerate(S) if i not in kill]
        else:
            base = []
        blocked = np.zeros(self.n, dtype=bool)
        for v in base:
            self.block(blocked, int(v))
        S2 = list(base)
        order = rng.permutation(self.n)
        for v in order:
            v = int(v)
            if blocked[v]:
                continue
            S2.append(v)
            self.block(blocked, v)
        return S2

    def improve(self, rng, target, seconds, seed=None, log=False):
        t0 = time.time()
        best = self.greedy(rng, seed=seed)
        cur = list(best)
        it = 0
        while time.time() - t0 < seconds:
            it += 1
            S2 = self.ruin_recreate(cur, rng)
            if len(S2) > len(best):
                best = list(S2)
                cur = S2
                if log:
                    print(f"    it={it} new_best={len(best)}", flush=True)
            elif len(S2) >= len(cur) or rng.random() < 0.03:
                cur = S2
            if len(best) >= target:
                break
        return best, it


def lift_code(R, pivs, free, selected_enc, m):
    """Lift selected quotient classes to the full code points in Z_7^d."""
    d = R.shape[1]
    r = R.shape[0]
    sel = decode_rows(np.asarray(selected_enc, dtype=np.int64), m)
    # canonical representative: free coords = sel, pivot coords = 0
    base = np.zeros((len(sel), d), dtype=np.int64)
    base[:, free] = sel
    # all h in span of rows of R
    combos = np.array(list(np.ndindex(*([7] * r))), dtype=np.int64).reshape(-1, r)
    Hvecs = (combos @ R.astype(np.int64)) % 7
    out = []
    for b in base:
        pts = (Hvecs + b[None, :]) % 7
        out.append(pts)
    pts = np.unique(np.concatenate(out, axis=0), axis=0)
    return pts


def main():
    d = int(sys.argv[1])
    r = int(sys.argv[2])
    target = int(sys.argv[3])
    H_trials = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    seconds = float(sys.argv[5]) if len(sys.argv) > 5 else 20.0
    seed0 = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    m = d - r
    rng = np.random.default_rng(seed0)
    B = all_box(d)
    data_list = []
    seen = set()
    tsetup = time.time()
    while len(data_list) < H_trials and time.time() - tsetup < max(5.0, 5 * H_trials):
        H = [[int(rng.integers(0, 7)) for _ in range(d)] for _ in range(r)]
        ok, data = valid_subspace(np.array(H), d, B)
        if not ok:
            continue
        R, pivs, free, D = data
        key = tuple(map(tuple, R.tolist()))
        if key in seen:
            continue
        seen.add(key)
        data_list.append(data)
    print(f"d={d} r={r} m={m} target_k={target} valid_H={len(data_list)}", flush=True)
    results = []
    best = None
    for hi, data in enumerate(data_list):
        R, pivs, free, D = data
        D_enc = np.unique(encode_rows(D, m))
        G = QuotientGraph(m, decode_rows(D_enc, m))
        t0 = time.time()
        S, it = G.improve(rng, target, seconds=seconds, log=False)
        results.append({"H_index": hi, "best_k": len(S), "iters": it,
                        "secs": round(time.time() - t0, 2)})
        print(f"  H{hi}: best_k={len(S)} ({it} iters, {time.time()-t0:.1f}s)", flush=True)
        if best is None or len(S) > best[0]:
            best = (len(S), hi, S, R, pivs, free)
        if best[0] >= target:
            break
    if best is not None:
        k, hi, S, R, pivs, free = best
        pts = lift_code(R, pivs, free, S, m)
        print(f"BEST d={d} r={r}: k={k} M={len(pts)} target_M={target*7**r}", flush=True)
        tag = f"candidate_d{d}_r{r}_k{k}"
        outdir = Path("candidates")
        outdir.mkdir(exist_ok=True)
        np.save(outdir / f"{tag}_points.npy", pts)
        meta = {"d": d, "r": r, "m": m, "k": k, "M": int(len(pts)),
                "target_k": target, "H_index": hi,
                "R": R.tolist(), "pivots": list(map(int, pivs)),
                "free": list(map(int, free)),
                "quotient_selected_enc": list(map(int, S)),
                "results": results, "seed": seed0}
        (outdir / f"{tag}_meta.json").write_text(json.dumps(meta, indent=1))
        print("saved", tag, flush=True)
    # save exploration summary
    Path("candidates").mkdir(exist_ok=True)
    (Path("candidates") / f"summary_d{d}_r{r}_seed{seed0}.json").write_text(
        json.dumps({"d": d, "r": r, "target_k": target,
                    "results": results, "best_k": best[0] if best else 0},
                   indent=1))


if __name__ == "__main__":
    main()
