#!/usr/bin/env python3
"""Explore H families: validity H cap B={0}, image size |F|, spectral eigenvalues."""
import sys, time
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import quot


def vec(**kw):
    v = [0] * 10
    for k, val in kw.items():
        v[int(k[1:])] = val % 7
    return v


def report(name, basis):
    t0 = time.time()
    rows, pivots = quot.rref(basis)
    k = len(rows)
    if k != len(basis):
        print(name, "rank deficient", k)
        return None
    ok = quot.h_avoids_cube(rows)
    F, nonpiv, _ = quot.image_F(rows, pivots)
    N = 7 ** (10 - k)
    print(f"{name:24s} k={k} HcapB={ok} |F|={len(F)} N={N} density={len(F)/N:.4f} "
          f"(t={time.time()-t0:.2f}s)", flush=True)
    return ok, len(F), N, rows, pivots


def main():
    Fams = {}
    Fams["k4 disjoint12"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x4=1, x5=2), vec(x6=1, x7=2)]
    Fams["k4 chain12"] = [vec(x0=1, x1=2), vec(x1=1, x2=2), vec(x2=1, x3=2), vec(x3=1, x4=2)]
    Fams["k4 chain12b"] = [vec(x0=1, x1=2), vec(x1=1, x2=2), vec(x2=1, x3=2), vec(x4=1, x5=2)]
    Fams["k4 disjoint12s"] = [vec(x0=1, x1=2), vec(x2=1, x3=-2), vec(x4=1, x5=2), vec(x6=1, x7=-2)]
    Fams["k4 star_neg"] = [vec(x0=1, x1=2), vec(x0=1, x2=-2), vec(x0=1, x3=2), vec(x0=1, x4=-2)]
    Fams["k4 mix"] = [vec(x0=1, x1=2), vec(x1=1, x2=2), vec(x3=1, x4=2), vec(x4=1, x5=2)]
    Fams["k3 disjoint12"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x4=1, x5=2)]
    Fams["k3 chain12"] = [vec(x0=1, x1=2), vec(x1=1, x2=2), vec(x2=1, x3=2)]
    Fams["k3 disjoint12s"] = [vec(x0=1, x1=2), vec(x2=1, x3=-2), vec(x4=1, x5=2)]
    Fams["k4 w3_disjoint"] = [vec(x0=1, x1=1, x2=2), vec(x3=1, x4=1, x5=2),
                              vec(x6=1, x7=1, x8=2), vec(x9=1, x0=1, x3=2)]
    Fams["k4 w2_w3"] = [vec(x0=1, x1=2), vec(x1=1, x2=1, x3=2), vec(x4=1, x5=2),
                        vec(x5=1, x6=2)]
    Fams["k3 disjoint12_2"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x0=1, x4=2)]
    Fams["k4 two_pairs"] = [vec(x0=1, x1=2), vec(x2=1, x3=2), vec(x0=1, x4=2), vec(x2=1, x5=2)]
    for name, b in Fams.items():
        report(name, b)


if __name__ == "__main__":
    main()
