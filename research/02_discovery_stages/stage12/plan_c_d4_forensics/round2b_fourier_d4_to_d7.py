#!/usr/bin/env python3
"""
Exact cross-dimensional axis slice profiles, codim-1/2/3 maxima, and Parseval-Lovasz
Fourier leakage analysis across d=4 (108), d=5 (367), d=6 (1,109), and d=7 (3,686).
"""

import json
import math
import os
from collections import Counter
from itertools import combinations

import numpy as np

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"


def analyze_set(name, pts, a_prev):
    X = np.array(pts, dtype=np.int32)
    M, d = X.shape
    theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    # 1. Exact slice profiles & bands on all d axes
    ax_info = []
    for ax in range(d):
        cnt = [int((X[:, ax] == t).sum()) for t in range(7)]
        bands = [cnt[t] + cnt[(t + 1) % 7] for t in range(7)]
        ax_info.append({
            "ax": ax,
            "slices": cnt,
            "bands": bands,
            "min_s": min(cnt),
            "max_s": max(cnt),
            "min_b": min(bands),
            "max_b": max(bands),
            "sat_bands": sum(1 for b in bands if b == a_prev),
        })

    # 2. Codim-1, 2, 3 cell max
    codims = {}
    for cod in (1, 2, 3):
        if cod >= d:
            continue
        mx_per_tup = []
        for axs in combinations(range(d), cod):
            c = Counter(tuple(int(row[a]) for a in axs) for row in X)
            mx_per_tup.append(max(c.values()))
        codims[f"codim_{cod}"] = {"min_max": min(mx_per_tup), "max_max": max(mx_per_tup)}

    # 3. Exact d-dimensional FFT over Z_7^d & Parseval-Lovasz identity
    grid = np.zeros((7,) * d, dtype=np.float64)
    grid[tuple(X[:, k] for k in range(d))] = 1.0
    assert abs(grid.sum() - M) < 1e-9

    fhat = np.fft.fftn(grid)
    pwr = np.abs(fhat) ** 2  # sum(pwr) == 7^d * M
    total_pwr = float(pwr.sum())
    dc_pwr = float(pwr[(0,) * d])
    ac_pwr = total_pwr - dc_pwr
    assert abs(dc_pwr - M * M) < 1e-6
    assert abs(total_pwr - (7 ** d) * M) < 1e-5

    # Exact Lovasz eigenvalues lambda_k(M) = 1 + cos(2*pi*k/7)/cos(pi/7), k in 0..6
    c_pi7 = math.cos(math.pi / 7.0)
    lam1d = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / c_pi7 for k in range(7)], dtype=np.float64)
    lam1d[3] = 0.0
    lam1d[4] = 0.0  # exact zero at +-3 mod 7
    tlam1d = theta * lam1d  # theta * lambda_0 = 7

    # Canonical class per 1D freq: 0, 1 (for 1,6), 2 (for 2,5), 3 (for 3,4)
    cls1d = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int32)
    coords = np.indices((7,) * d)
    has_3 = np.zeros((7,) * d, dtype=bool)
    only_03 = np.ones((7,) * d, dtype=bool)
    tlam_prod = np.ones((7,) * d, dtype=np.float64)

    for ax in range(d):
        c_ax = cls1d[coords[ax]]
        has_3 |= (c_ax == 3)
        only_03 &= ((c_ax == 0) | (c_ax == 3))
        tlam_prod *= tlam1d[coords[ax]]

    is_dc = np.zeros((7,) * d, dtype=bool)
    is_dc[(0,) * d] = True

    e_has3 = float(pwr[has_3 & (~is_dc)].sum())
    e_no3_ac = float(pwr[(~has_3) & (~is_dc)].sum())
    e_only03_ac = float(pwr[only_03 & (~is_dc)].sum())

    # Verify Parseval-Lovasz identity: theta^d * M - M^2 == 7^{-d} sum_{xi in {0,1,2}^d \ 0} |sigma_hat|^2 prod(theta*lambda)
    rhs = float((pwr[(~has_3) & (~is_dc)] * tlam_prod[(~has_3) & (~is_dc)]).sum()) / (7.0 ** d)
    lhs = (theta ** d) * M - M * M
    pl_diff = abs(lhs - rhs)

    # Top 5 non-zero AC frequency orbits (sorted unordered tuple of cls1d)
    # Sum energy by sorted tuple of cls1d across all modes
    cls_grid = np.stack([cls1d[coords[ax]] for ax in range(d)], axis=-1)  # (7,...,7,d)
    cls_flat = cls_grid.reshape(-1, d)
    cls_sorted = np.sort(cls_flat, axis=1)
    pwr_flat = pwr.reshape(-1)
    by_mode_cls = {}
    for row, pw in zip(cls_sorted, pwr_flat):
        key = tuple(int(x) for x in row)
        if key == (0,) * d:
            continue
        by_mode_cls[key] = by_mode_cls.get(key, 0.0) + float(pw)
    top_modes = sorted(by_mode_cls.items(), key=lambda kv: -kv[1])[:8]

    print(f"=== {name} (d={d}, M={M}, D={7*a_prev - 2*M}) ===")
    for ai in ax_info:
        print(f"  ax {ai['ax']}: slices={ai['slices']} (min={ai['min_s']}, max={ai['max_s']}) | max_b={ai['max_b']} sat={ai['sat_bands']}")
    print(f"  codims: {codims}")
    print(f"  Fourier AC breakdown: +-3-modes={100*e_has3/ac_pwr:.2f}% | {{0,3}}^d\\0={100*e_only03_ac/ac_pwr:.2f}% | {{0,1,2}}^d\\0={100*e_no3_ac/ac_pwr:.2f}% | Parseval-Lovasz diff={pl_diff:.2e}")
    print(f"  Top AC classes: {[(list(k), round(100*v/ac_pwr, 2)) for k, v in top_modes[:6]]}")

    return {
        "name": name, "d": d, "M": M, "a_prev": a_prev, "D": 7 * a_prev - 2 * M,
        "axes": ax_info, "codims": codims,
        "ac_frac_has3": round(e_has3 / ac_pwr, 6),
        "ac_frac_only03": round(e_only03_ac / ac_pwr, 6),
        "ac_frac_leak012": round(e_no3_ac / ac_pwr, 6),
        "parseval_lovasz_lhs": round(lhs, 6),
        "parseval_lovasz_diff": pl_diff,
        "top_ac_classes_pct": [(list(k), round(100.0 * v / ac_pwr, 3)) for k, v in top_modes],
    }


def main():
    out = []

    # 1. d=4 M=108: Orbit #9442 (|Stab|=2), Orbit #0 (mb=31), Orbit #105 (mb=32)
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        targets = {0: None, 105: None, 9442: None}
        for line in f:
            vals = [int(x) for x in line.split()]
            if vals[0] in targets:
                targets[vals[0]] = vals[4:]
            if all(v is not None for v in targets.values()):
                break
    for oid in (9442, 0, 105):
        pts = [[v // 343, (v % 343) // 49, (v % 49) // 7, v % 7] for v in targets[oid]]
        out.append(analyze_set(f"d4_108_orb{oid}", pts, 33))

    # 2. d=5 M=367 (X_tandon)
    d5 = json.load(open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"))
    pts5 = []
    for v in d5["X_tandon"]:
        c = []; x = int(v)
        for _ in range(5): c.append(x % 7); x //= 7
        pts5.append(c[::-1])
    out.append(analyze_set("d5_X_tandon_367", pts5, 108))

    # 3. d=6 M=1,109 (Pow6Lower)
    X6 = np.round(2.0 * np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d6_N1109.npz")["X"]).astype(int) % 7
    out.append(analyze_set("d6_Pow6Lower_1109", X6.tolist(), 367))

    # 4. d=7 M=3,686 (witness_k7_3686.json)
    d7 = json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json"))
    out.append(analyze_set("d7_witness_3686", d7["words"], 1109))

    with open(os.path.join(WORKDIR, "round2b_crossdim_fourier.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved round2b_crossdim_fourier.json!")


if __name__ == "__main__":
    main()
