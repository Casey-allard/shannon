#!/usr/bin/env python3
"""Analyze candidate H: |F|, Fourier support, stabilizer order, base graph."""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import quot


def vec(**kw):
    v = [0] * 10
    for k, val in kw.items():
        v[int(k[1:])] = val % 7
    return v


def analyze(name, basis, do_fft=True):
    rows, pivots = quot.rref(basis)
    k = len(rows)
    if k != len(basis) or not quot.h_avoids_cube(rows):
        print(f"{name:28s} INVALID (k={k}, HcapB={quot.h_avoids_cube(rows) if k==len(basis) else 'rank'})")
        return None
    F, nonpiv, _ = quot.image_F(rows, pivots)
    t = len(nonpiv)
    N = 7 ** t
    out = {"name": name, "k": k, "|F|": len(F), "t": t, "N": N,
           "rows": [[int(x) for x in r] for r in rows], "pivots": [int(x) for x in pivots],
           "nonpiv": [int(x) for x in nonpiv]}
    if do_fft:
        ind = np.zeros(N); ind[F] = 1.0
        ev = np.fft.fftn(ind.reshape((7,) * t)).real
        nz = np.abs(ev) > 1e-6
        out["supp_size"] = int(nz.sum())
        out["K_order"] = N // int(nz.sum())
        out["lambda_min"] = float(ev.min())
        out["hoffman_alpha"] = float(N * (-ev.min()) / (len(F) - ev.min())) if ev.min() < 0 else None
    print(name, {k2: out[k2] for k2 in ("k", "|F|", "t", "N", "supp_size", "K_order",
                                        "lambda_min", "hoffman_alpha") if k2 in out})
    return out


if __name__ == "__main__":
    Fams = {}
    Fams["k4 disjoint12"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x4=1, x5=2), vec(x6=1, x7=2)]
    Fams["k4 disjoint12_shift"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x0=1, x4=2), vec(x5=1, x6=2)]
    Fams["k4 w3_disjoint"] = [vec(x0=1, x1=1, x2=2), vec(x3=1, x4=1, x5=2),
                              vec(x6=1, x7=1, x8=2), vec(x9=1, x0=1, x3=2)]
    best = json.load(open("best_H_k4_s1.json"))["basis"]
    Fams["k4 best_s1"] = best
    Fams["k3 disjoint12"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x4=1, x5=2)]
    Fams["k3 disjoint12_shift"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x0=1, x4=2)]
    # valid-ish variations of the search best
    Fams["k4 best_alt1"] = [[1,1,0,0,2,0,0,0,0,1], [0,0,0,0,1,0,2,0,0,6],
                            [0,1,0,0,5,5,0,0,0,0], [0,0,1,0,1,0,0,0,0,0]]
    Fams["k4 pair12_w3"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x4=1, x5=2),
                            vec(x6=1, x7=1, x8=2)]
    Fams["k4 two12_one_span"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x4=1, x2=2),
                                 vec(x5=1, x6=2)]
    res = {}
    for name, b in Fams.items():
        r = analyze(name, b)
        if r:
            res[name] = r
    with open("analyze_H.json", "w") as fh:
        json.dump(res, fh, indent=1)
