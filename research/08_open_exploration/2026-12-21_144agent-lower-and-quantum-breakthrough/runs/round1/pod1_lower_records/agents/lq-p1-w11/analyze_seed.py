"""Reconstruct the d=7 Lovasz field for the M=3686 seed and capture exact
void / occupancy / variance statistics (two independent exact verifications).
Run with the locked Python invocation; writes output.json + output.txt.
"""
import hashlib
import json
import math
import os
import time

import numpy as np

import common

BASE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(BASE, "../../../../../seeds/d7_M3686.txt"))
OUT_JSON = os.path.join(BASE, "output.json")
OUT_TXT = os.path.join(BASE, "output.txt")
FIELDS = os.path.join(BASE, "seed_fields.npz")


def main():
    t0 = time.perf_counter()
    pts = common.read_seed(SEED)
    M = len(pts)
    with open(SEED, "rb") as fh:
        sha_seed = hashlib.sha256(fh.read()).hexdigest()
    print(f"seed={SEED} M={M} sha256={sha_seed}")
    print(f"c1=1/(2cos(pi/7))={common.C1:.17g}")
    print(f"7^7={common.NGRID}")

    # ---- two independent exact verifications of the seed ----
    t = time.perf_counter()
    vd = common.verify_direct(pts)
    print("verify_direct:", vd, f"({time.perf_counter()-t:.2f}s)")
    t = time.perf_counter()
    vb = common.verify_bitmask(pts)
    print("verify_bitmask:", vb, f"({time.perf_counter()-t:.2f}s)")

    # ---- reconstruct fields by direct shifted-copy counting ----
    t = time.perf_counter()
    C, m, phi = common.reconstruct(pts)
    dt_recon = time.perf_counter() - t
    print(f"reconstruct ({dt_recon:.2f}s) C.shape={C.shape} dtype={C.dtype}")
    maxC = C.max(axis=1).astype(int).tolist()
    total_off = int(sum(C.sum(axis=0, dtype=np.int64)))
    print("max shell counts:", maxC, "sum_x m(x)=", total_off,
          "expected M*3^7=", M * 3 ** 7)
    assert total_off == M * 3 ** 7

    fl = common.flat_encode(pts)
    vi = common.popcount_self_exclusion_check(pts)
    print("occupancy_on_I:", vi)
    phi_on_I_max_abs_err = float(np.max(np.abs(phi[fl] - 1.0)))
    C_on_I_bad = int(np.sum(C[0, fl] != 1) + np.sum(C[1:, fl] != 0))
    print("max|Phi(I)-1|=", phi_on_I_max_abs_err, "C_on_I_bad=", C_on_I_bad)

    mean_phi = float(phi.mean())
    var_phi = float(phi.var())
    mean_theory = M / (7.0 / (1.0 + 2.0 * common.C1)) ** 7
    sum_sq = float(np.sum(phi.astype(np.float64) ** 2))

    # ---- distribution stats ----
    qs = [0.0, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.999, 1.0]
    quant = np.quantile(phi, qs)
    # occupancy histogram
    mmax = int(m.max())
    m_hist = np.bincount(m.ravel(), minlength=mmax + 1).astype(np.int64).tolist()
    # phi threshold counts
    thresholds = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0]
    phi_below = {str(th): int(np.sum(phi < th)) for th in thresholds}
    phi_eq0 = int(np.sum(phi == 0.0))
    m_eq0 = int(np.sum(m == 0))
    phi_lt07 = phi < 0.7
    n_lt07 = int(phi_lt07.sum())
    print(f"Phi: mean={mean_phi:.12f} (theory {mean_theory:.12f}) var={var_phi:.12f} sum_sq={sum_sq:.6f}")
    print("Phi quantiles:", {str(q): float(v) for q, v in zip(qs, quant)})
    print("Phi thresholds count(<th):", phi_below)
    print("Phi==0:", phi_eq0, " m==0:", m_eq0)
    print("m histogram (m:count):", {i: c for i, c in enumerate(m_hist) if c})
    print("max m:", mmax, "on I min/max:", vi["min_m_on_I"], vi["max_m_on_I"])

    # deep-void / insertable structure
    zeros = np.flatnonzero(m == 0)
    zero_pts = common.decode_flat(zeros)
    deep_idx = np.flatnonzero(phi_lt07)
    deep_m_hist = np.bincount(m[deep_idx].ravel(), minlength=mmax + 1).astype(np.int64).tolist()
    # shell-profile histogram inside deep voids (m<=10)
    prof = {}
    for d in range(common.D + 1):
        vals = C[d, deep_idx].astype(np.int64)
        u, c = np.unique(vals, return_counts=True)
        prof[str(d)] = {str(int(a)): int(b) for a, b in zip(u, c)}
    # deepest Phi values and points
    order = np.argsort(phi)
    deepest = []
    for ix in order[:40]:
        ix = int(ix)
        deepest.append({"flat": ix, "x": common.decode_flat(np.array([ix]))[0].tolist(),
                        "phi": float(phi[ix]), "m": int(m[ix]),
                        "shell_counts": [int(C[d, ix]) for d in range(common.D + 1)]})
    # translation-like slice profile of the seed
    coord_hist = [[int(np.sum(pts[:, j] == a)) for a in range(7)] for j in range(7)]
    # count points with phi==1 == on I? and min phi on I^c
    mask_notI = np.ones(common.NGRID, dtype=bool)
    mask_notI[fl] = False
    phi_notI = phi[mask_notI]
    m_notI = m[mask_notI]
    phi_I_zero = int(np.sum(phi[fl] == 0.0))

    # seed translation stabilizer (candidate translations y-x for fixed x0)
    has = np.zeros(common.NGRID, dtype=bool)
    has[fl] = True
    p7 = common.pow7()
    x0 = pts[0]
    trans = []
    diffs = (pts - x0[None, :]) % 7
    for tvec in diffs:
        shifted = ((pts + tvec[None, :]) % 7 * p7[None, :]).sum(axis=1)
        if bool(np.all(has[shifted])):
            trans.append(tvec.tolist())
    # points with m==0 and phi<0.7 explicitly (first 30)
    insert_list = [{"flat": int(ix), "x": zero_pts[t].tolist(), "phi": float(phi[ix]),
                    "m": int(m[ix])} for t, ix in enumerate(zeros[:200])]

    # Save fields for search reuse
    np.savez_compressed(FIELDS, C=C, m=m, phi=phi)

    out = {
        "seed": SEED, "seed_sha256": sha_seed, "d": 7, "M": M,
        "c1": common.C1, "grid_size": common.NGRID,
        "kernel": "K_1(0)=1, K_1(+-1)=c1, else 0; Phi=(1_I*K_1^{otimes 7})",
        "verify": {"direct": vd, "bitmask": vb, "occupancy_on_I": vi,
                   "phi_on_I_max_abs_err": phi_on_I_max_abs_err,
                   "C_on_I_bad": C_on_I_bad},
        "phi": {
            "mean": mean_phi, "mean_theory": mean_theory,
            "var": var_phi, "std": float(math.sqrt(var_phi)),
            "sum_sq": sum_sq, "min": float(phi.min()), "max": float(phi.max()),
            "quantiles": {str(q): float(v) for q, v in zip(qs, quant)},
            "count_below": phi_below,
            "count_eq_0": phi_eq0,
            "count_eq_1": int(np.sum(phi == 1.0)),
            "count_on_I_eq_1": int(np.sum(phi[fl] == 1.0)),
            "notI_min": float(phi_notI.min()),
            "notI_mean": float(phi_notI.mean()),
            "notI_count_eq_1": int(np.sum(phi_notI == 1.0)),
        },
        "occupancy": {
            "mean": float(m.mean()), "max": mmax, "hist": {str(i): c for i, c in enumerate(m_hist) if c},
            "notI_min": int(m_notI.min()), "count_eq_0": m_eq0,
        },
        "insertable": {
            "count": int(len(zeros)), "first": insert_list,
        },
        "deep_voids_phi_lt_0.7": {
            "count": n_lt07, "fraction": n_lt07 / common.NGRID,
            "occupancy_hist": {str(i): c for i, c in enumerate(deep_m_hist) if c},
            "shell_profile_value_counts": prof,
            "deepest40": deepest,
        },
        "seed_coord_hist_per_coordinate": coord_hist,
        "seed_translation_stabilizer": trans,
        "seed_translation_stabilizer_size": len(trans),
        "seed_phi_on_I_zero_count": phi_I_zero,
        "timing_seconds": {"reconstruct": dt_recon},
        "note": ("Phi is the weighted Lovasz field sum_y c1^{wt(x-y)}; the "
                 "unweighted indicator convolution m is the Chebyshev-radius-1 "
                 "occupancy. Insertable points are exactly m=0 (Phi=0)."),
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, sort_keys=True)

    lines = []
    lines.append("d=7 seed M=3686 Lovasz-field / void analysis (lq-p1-w11)")
    lines.append(f"seed sha256: {sha_seed}")
    lines.append(f"c1={common.C1:.17g}")
    lines.append(f"verify_direct: {vd}")
    lines.append(f"verify_bitmask: {vb}")
    lines.append(f"occupancy_on_I: {vi}")
    lines.append(f"Phi mean={mean_phi:.15f} (theory {mean_theory:.15f}) var={var_phi:.15f} std={math.sqrt(var_phi):.15f}")
    lines.append(f"Phi min={float(phi.min()):.12g} max={float(phi.max()):.12g} on_I_eq1={int(np.sum(phi[fl]==1.0))}/{M} phi_on_I_max_abs_err={phi_on_I_max_abs_err}")
    lines.append(f"Phi notI: min={float(phi_notI.min()):.12g} mean={float(phi_notI.mean()):.12g} count==1: {int(np.sum(phi_notI==1.0))}")
    lines.append("Phi quantiles: " + ", ".join(f"q{q:g}={float(v):.9g}" for q, v in zip(qs, quant)))
    lines.append("Phi count(<th): " + ", ".join(f"{th}:{c}" for th, c in phi_below.items()))
    lines.append(f"Phi==0 count: {phi_eq0}; m==0 (insertable) count: {m_eq0}; deep Phi<0.7 count: {n_lt07}")
    lines.append(f"m mean={float(m.mean()):.9f} max={mmax}; notI min={int(m_notI.min())}")
    lines.append("m histogram m:count: " + ", ".join(f"{i}:{c}" for i, c in enumerate(m_hist) if c))
    lines.append("deep-void occupancy histogram: " + ", ".join(f"{i}:{c}" for i, c in enumerate(deep_m_hist) if c))
    lines.append("deepest 12 points (x, phi, m, shell C0..C7):")
    for rec in deepest[:12]:
        lines.append(f"  x={rec['x']} phi={rec['phi']:.9g} m={rec['m']} C={rec['shell_counts']}")
    lines.append(f"seed translation stabilizer size: {len(trans)}")
    lines.append(f"seed coord hist per coordinate: {coord_hist}")
    lines.append("insertable points (first 12):")
    for rec in insert_list[:12]:
        lines.append(f"  x={rec['x']} phi={rec['phi']} m={rec['m']}")
    lines.append(f"reconstruct seconds: {dt_recon:.3f}")
    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"total seconds: {time.perf_counter()-t0:.2f}")


if __name__ == "__main__":
    main()
