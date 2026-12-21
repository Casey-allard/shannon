#!/usr/bin/env python3
"""Exploration: random-greedy independent sets in C7^d and their Fourier flatness."""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
POD = os.path.abspath(os.path.join(HERE, os.pardir, os.pardir))
sys.path.insert(0, os.path.join(POD, "lib"))
import seed_io  # noqa: E402

THETA = seed_io.THETA


def offsets(d):
    return np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)


def greedy_code(d, rng, off=None, strides=None):
    n = 7 ** d
    if off is None:
        off = offsets(d)
    if strides is None:
        strides = (7 ** np.arange(d - 1, -1, -1)).astype(np.int64)
    avail = np.ones(n, dtype=bool)
    perm = rng.permutation(n)
    pts = []
    for v in perm:
        if not avail[v]:
            continue
        pts.append(int(v))
        p = np.array(np.unravel_index(int(v), (7,) * d), dtype=np.int16)
        q = (p[None, :] + off) % 7
        idx = q.astype(np.int64) @ strides
        avail[idx] = False
    return pts


def spectral_metrics(pts, d):
    n = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for v in pts:
        x[np.unravel_index(v, (7,) * d)] = 1.0
    M = len(pts)
    xh = np.fft.fftn(x)
    a = np.abs(xh) / M
    aflat = a.ravel()
    aflat[0] = 0.0
    a2 = a * a
    tot2 = float(a2.sum())
    # b = number of coordinates in {3,4}
    g = np.indices((7,) * d)
    out = np.zeros((7,) * d, dtype=np.int16)
    for j in range(d):
        out += ((g[j] == 3) | (g[j] == 4)).astype(np.int16)
    b1 = float(a2[out == 1].sum() / tot2)
    b0np = float(a2[(out == 0) & (np.arange(n).reshape((7,) * d) != 0)].sum() / tot2) if d <= 5 else float(a2[(out == 0)].sum() / tot2)
    vals, counts = np.unique(np.round(aflat, 12), return_counts=False), None
    sorted_a = np.sort(aflat)[::-1]
    return {
        "M": M,
        "M_root": float(M ** (1.0 / d)),
        "M_over_theta_d": float(M / THETA ** d),
        "max_abs_xhat_over_M": float(sorted_a[0]),
        "second_abs_over_M": float(sorted_a[1]),
        "rms_abs_over_M": float(math.sqrt(1.0 / M)),
        "peak_over_rms": float(sorted_a[0] * math.sqrt(M)),
        "sum_abs4_over_M2": float((a2 * a2).sum() * M),  # = n*E_add/M^3? diagnostic
        "additive_energy_over_random": float((a2 * a2).sum() / (tot2 ** 2 / n) if False else 0.0),
        "l4_sum_abs4": float((a2 * a2).sum()),
        "l4_scaled_by_M": float((a2 * a2).sum() * M),
        "b1_mass_nonprincipal": b1,
        "b0_nonprincipal_mass": b0np,
        "top10": [float(v) for v in sorted_a[:10]],
    }


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    for d in (4, 5, 6, 7):
        if which != "all" and int(which) != d:
            continue
        off = offsets(d)
        strides = (7 ** np.arange(d - 1, -1, -1)).astype(np.int64)
        rng = np.random.default_rng(12345 + d)
        nrep = {4: 5, 5: 5, 6: 3, 7: 2}[d]
        for rep in range(nrep):
            t0 = time.time()
            pts = greedy_code(d, rng, off, strides)
            t1 = time.time()
            met = spectral_metrics(pts, d)
            t2 = time.time()
            met["d"] = d
            met["rep"] = rep
            met["greedy_s"] = round(t1 - t0, 3)
            met["fft_s"] = round(t2 - t1, 3)
            met.pop("additive_energy_over_random", None)
            print(json.dumps(met))


if __name__ == "__main__":
    main()
