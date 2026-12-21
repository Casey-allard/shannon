#!/usr/bin/env python3
"""Quotient graph spectrum + independent-set search for Z_7^10 / H, k=4.

Usage: python3 ig.py spectral | search [seconds] [seed]
"""
from __future__ import annotations
import json, sys, time, random
import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import quot

D = 10
T = 6
N = 7 ** T
W = np.array([7 ** (T - 1 - j) for j in range(T)], dtype=np.int64)


def load_H(path="best_H_k4_s1.json"):
    with open(path) as fh:
        obj = json.load(fh)
    rows = np.array(obj["rows"], dtype=np.int64) % 7
    pivots = obj["pivots"]
    F, nonpiv, _ = quot.image_F(rows, pivots)
    assert len(nonpiv) == T, nonpiv
    return rows, pivots, nonpiv, F


def digits_of(labels, t=T):
    labels = np.asarray(labels, dtype=np.int64)
    d = np.empty((len(labels), t), dtype=np.int64)
    x = labels.copy()
    for j in range(t - 1, -1, -1):
        d[:, j] = x % 7
        x //= 7
    return d


def encode(d):
    return d @ W


def spectrum(F):
    ind = np.zeros(N, dtype=np.float64)
    ind[F] = 1.0
    A = ind.reshape((7,) * T)
    ev = np.fft.fftn(A)
    imag = np.max(np.abs(ev.imag))
    ev = ev.real
    lmin = float(ev.min()); lmax = float(ev.max())
    idx = int(ev.argmin())
    d = len(F)
    hoff = N * (-lmin) / (d - lmin) if lmin < 0 else None
    # count eigenvalues below -1 and large positive ones
    k = int(np.argmin(np.abs(ev - d)))
    return {"degree_|F|": d, "N": N, "lambda_min": lmin, "lambda_max": lmax,
            "lambda_min_vertex_label": int(np.unravel_index(idx, A.shape)[0]) if False else int(idx),
            "max_imag": float(imag),
            "hoffman_bound_alpha": hoff,
            "n_eig_lt_-1": int((ev < -1).sum()),
            "eig_positive_gt_1": int((ev > 1).sum()),
            "eig_gt_degree?": int((ev > d + 1e-6).sum())}


def make_ops(F):
    Fd = digits_of(F)
    m = len(Fd)
    # conflict adjacency: v -> neighbors v+f for f in F (0 in F marks self)
    def neighbors_labels(v_dig):
        d = (Fd + v_dig[None, :]) % 7
        return encode(d)
    return Fd, neighbors_labels


def greedy(Fd, rng, allowed=None, I=None, batch_choose=False):
    """Random-order greedy independent set. Returns list of labels."""
    if allowed is None:
        allowed = np.ones(N, dtype=bool)
    if I is None:
        I = []
    else:
        I = list(I)
    while True:
        cand = np.flatnonzero(allowed)
        if len(cand) == 0:
            break
        if batch_choose:
            # choose candidate with minimum current 'neighbor count' proxy: random
            v = int(cand[rng.randrange(len(cand))])
        else:
            v = int(cand[rng.randrange(len(cand))])
        I.append(v)
        allowed[v] = False
        vd = digits_of(np.array([v]))[0]
        labs = encode((Fd + vd[None, :]) % 7)
        allowed[labs] = False
    return I, allowed


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "spectral"
    rows, pivots, nonpiv, F = load_H()
    if mode == "spectral":
        t0 = time.time()
        sp = spectrum(F)
        sp["h_avoids_cube"] = bool(quot.h_avoids_cube(rows))
        sp["nonpiv"] = [int(x) for x in nonpiv]
        sp["|F|"] = len(F)
        sp["time"] = time.time() - t0
        print(json.dumps(sp, indent=1))
        with open("spectrum_k4_best.json", "w") as fh:
            json.dump(sp, fh, indent=1)
        return
    # search mode
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 30.0
    rng = random.Random(seed)
    Fd = digits_of(F)
    t0 = time.time()
    best = []
    best_obj = None
    runs = 0
    while time.time() - t0 < budget:
        I, allowed = greedy(Fd, rng)
        runs += 1
        if len(I) > len(best):
            best = I
            best_obj = {"I_labels": [int(x) for x in sorted(best)], "size": len(best),
                        "H_rows": [[int(x) for x in r] for r in rows],
                        "pivots": [int(x) for x in pivots], "nonpiv": [int(x) for x in nonpiv],
                        "F_size": len(F), "k": 4, "seed": seed}
            with open("best_I.json", "w") as fh:
                json.dump(best_obj, fh, indent=0)
            print(f"t={time.time()-t0:.1f}s runs={runs} NEW BEST |I|={len(I)} "
                  f"M={len(I)*2401}", flush=True)
    print(f"done runs={runs} best={len(best)} M={len(best)*2401}")


if __name__ == "__main__":
    main()
