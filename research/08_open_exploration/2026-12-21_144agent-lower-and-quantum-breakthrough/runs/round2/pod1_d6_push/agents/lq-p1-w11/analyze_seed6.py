"""Round-2 d=6 M=1120 witness: exact verification + weighted Lovasz field,
unweighted box occupancy, tight-point / void statistics.  Outputs output.json
and output.txt in this directory."""
import hashlib
import json
import math
import os
import time

import numpy as np

import common6

BASE = os.path.dirname(os.path.abspath(__file__))
WIT = os.path.normpath(os.path.join(BASE, "../../START_d6_M1120.json"))


def main():
    t0 = time.perf_counter()
    pts, obj = common6.read_witness(WIT)
    M = len(pts)
    with open(WIT, "rb") as fh:
        sha = hashlib.sha256(fh.read()).hexdigest()
    print(f"witness={WIT} M={M} file_sha256={sha}")
    print(f"c1={common6.C1:.17g} theta7={common6.THETA7:.15f} grid={common6.NGRID}")
    vd = common6.verify_direct(pts)
    vb = common6.verify_bitmask(pts)
    print("verify_direct:", vd)
    print("verify_bitmask:", vb)
    C, m, phi = common6.reconstruct(pts)
    fl = common6.flat_encode(pts)
    occ = np.zeros(common6.NGRID, dtype=bool)
    occ[fl] = True
    m_on_I = m[fl]
    phi_on_I_err = float(np.max(np.abs(phi[fl] - 1.0)))
    C_on_I_bad = int(np.sum(C[0, fl] != 1) + np.sum(C[1:, fl] != 0))
    print("C_on_I_bad:", C_on_I_bad, "m on I min/max:", int(m_on_I.min()), int(m_on_I.max()),
          "max|Phi(I)-1|:", phi_on_I_err)
    # exact identities
    assert int(C.sum(axis=0, dtype=np.int64).sum()) == M * 3 ** 6
    mean_phi = float(phi.mean())
    var_phi = float(phi.var())
    sum_sq = float(np.sum(phi.astype(np.float64) ** 2))
    mean_theory = M / common6.THETA7 ** 6
    qs = [0.0, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.999, 1.0]
    quant = np.quantile(phi, qs)
    thresholds = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0]
    phi_below = {str(th): int(np.sum(phi < th)) for th in thresholds}
    phi_eq0 = int(np.sum(phi == 0.0))
    m_eq0 = int(np.sum(m == 0))
    mmax = int(m.max())
    m_hist = np.bincount(m.ravel(), minlength=mmax + 1).astype(np.int64).tolist()
    mask_notI = np.ones(common6.NGRID, dtype=bool)
    mask_notI[fl] = False
    phi_notI = phi[mask_notI]
    m_notI = m[mask_notI]
    deep = phi < 0.7
    n_deep = int(deep.sum())
    deep_idx = np.flatnonzero(deep)
    deep_m_hist = np.bincount(m[deep_idx].ravel(), minlength=mmax + 1).astype(np.int64).tolist()
    prof = {}
    for d in range(common6.D + 1):
        vals = C[d, deep_idx].astype(np.int64)
        u, c = np.unique(vals, return_counts=True)
        prof[str(d)] = {str(int(a)): int(b) for a, b in zip(u, c)}
    order = np.argsort(phi)
    deepest = []
    for ix in order[:40]:
        ix = int(ix)
        deepest.append({"flat": ix, "x": common6.decode_flat(np.array([ix]))[0].tolist(),
                        "phi": float(phi[ix]), "m": int(m[ix]),
                        "shell_counts": [int(C[d, ix]) for d in range(common6.D + 1)]})

    # ---- tight points: non-I cells with m==1 grouped by their unique cover ----
    m1 = np.flatnonzero((m == 1) & (~occ))
    p7 = common6.pow7()
    flat_to_idx = np.full(common6.NGRID, -1, dtype=np.int32)
    flat_to_idx[fl] = np.arange(M, dtype=np.int32)
    offs = common6.ALL_OFFS
    groups = [0] * M
    m1pts = common6.decode_flat(m1)
    for t, x in enumerate(m1pts):
        cand = ((x[None, :] - offs) % 7)
        cf = (cand * p7[None, :]).sum(axis=1)
        idx = flat_to_idx[cf]
        hits = idx[idx >= 0]
        assert len(hits) == 1
        groups[int(hits[0])] += 1
    gsz = np.array(groups)
    ghist = np.bincount(gsz)
    tight_count = int(np.sum(gsz == 0))

    # ---- translation stabilizer ----
    has = occ
    x0 = pts[0]
    trans = []
    diffs = (pts - x0[None, :]) % 7
    for tvec in diffs:
        shifted = ((pts + tvec[None, :]) % 7 * p7[None, :]).sum(axis=1)
        if bool(np.all(has[shifted])):
            trans.append(tvec.tolist())

    coord_hist = [[int(np.sum(pts[:, j] == a)) for a in range(7)] for j in range(common6.D)]

    np.savez_compressed(os.path.join(BASE, "seed_fields.npz"), C=C, m=m, phi=phi)

    out = {
        "witness_path": WIT, "witness_file_sha256": sha,
        "witness_json_sha256_field": obj.get("sha256"),
        "d": 6, "M": M, "c1": common6.C1, "theta7": common6.THETA7,
        "grid_size": common6.NGRID, "theta7_pow6": common6.THETA7 ** 6,
        "verify": {
            "direct": vd, "bitmask": vb,
            "occupancy_on_I_min": int(m_on_I.min()),
            "occupancy_on_I_max": int(m_on_I.max()),
            "phi_on_I_max_abs_err": phi_on_I_err,
            "C_on_I_bad": C_on_I_bad,
        },
        "phi": {
            "mean": mean_phi, "mean_theory": mean_theory,
            "var": var_phi, "std": float(math.sqrt(var_phi)), "sum_sq": sum_sq,
            "min": float(phi.min()), "max": float(phi.max()),
            "quantiles": {str(q): float(v) for q, v in zip(qs, quant)},
            "count_below": phi_below, "count_eq_0": phi_eq0,
            "count_eq_1": int(np.sum(phi == 1.0)),
            "count_on_I_eq_1": int(np.sum(phi[fl] == 1.0)),
            "notI_min": float(phi_notI.min()), "notI_mean": float(phi_notI.mean()),
            "notI_count_eq_1": int(np.sum(phi_notI == 1.0)),
        },
        "occupancy": {
            "mean": float(m.mean()), "max": mmax,
            "hist": {str(i): c for i, c in enumerate(m_hist) if c},
            "notI_min": int(m_notI.min()), "count_eq_0": m_eq0,
        },
        "insertable": {"count": m_eq0,
                       "first": [{"flat": int(i), "x": common6.decode_flat(np.array([i]))[0].tolist(),
                                  "phi": float(phi[i]), "m": int(m[i])}
                                 for i in np.flatnonzero(m == 0)[:50]]},
        "deep_voids_phi_lt_0.7": {
            "count": n_deep, "fraction": n_deep / common6.NGRID,
            "occupancy_hist": {str(i): c for i, c in enumerate(deep_m_hist) if c},
            "shell_profile_value_counts": prof, "deepest40": deepest},
        "tight_points": {
            "definition": "a in I with S_a' empty (no non-I x in box(a) with m(x)=1; no one-point relocation target)",
            "count": tight_count, "non_tight_count": M - tight_count,
            "nonI_m1_cells": int(len(m1)), "group_size_hist": {str(i): int(c) for i, c in enumerate(ghist) if c},
        },
        "seed_coord_hist_per_coordinate": coord_hist,
        "seed_translation_stabilizer_size": len(trans),
        "seed_translation_stabilizer": trans,
        "seconds": time.perf_counter() - t0,
    }
    with open(os.path.join(BASE, "output.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, sort_keys=True)

    lines = []
    lines.append("d=6 M=1120 witness Lovasz-field / void / tight-point analysis (lq-p1-w11)")
    lines.append(f"witness file sha256: {sha}")
    lines.append(f"c1={common6.C1:.17g} theta7={common6.THETA7:.15f} theta7^6={common6.THETA7**6:.9f}")
    lines.append(f"verify_direct: {vd}")
    lines.append(f"verify_bitmask: {vb}")
    lines.append(f"C_on_I_bad={C_on_I_bad} m_on_I=[{int(m_on_I.min())},{int(m_on_I.max())}] max|Phi(I)-1|={phi_on_I_err}")
    lines.append(f"Phi mean={mean_phi:.15f} (theory {mean_theory:.15f}) var={var_phi:.15f} std={math.sqrt(var_phi):.15f}")
    lines.append(f"Phi min={float(phi.min()):.12g} max={float(phi.max()):.12g} sum_sq={sum_sq:.6f}")
    lines.append(f"Phi notI: min={float(phi_notI.min()):.12g} mean={float(phi_notI.mean()):.12g} count==1={int(np.sum(phi_notI==1.0))}")
    lines.append("Phi quantiles: " + ", ".join(f"q{q:g}={float(v):.9g}" for q, v in zip(qs, quant)))
    lines.append("Phi count(<th): " + ", ".join(f"{th}:{c}" for th, c in phi_below.items()))
    lines.append(f"Phi==0: {phi_eq0}; m==0 insertable: {m_eq0}; deep Phi<0.7: {n_deep} ({n_deep/common6.NGRID:.6%})")
    lines.append(f"m mean={float(m.mean()):.9f} max={mmax}; notI min={int(m_notI.min())}")
    lines.append("m histogram: " + ", ".join(f"{i}:{c}" for i, c in enumerate(m_hist) if c))
    lines.append("deep-void occupancy histogram: " + ", ".join(f"{i}:{c}" for i, c in enumerate(deep_m_hist) if c))
    lines.append(f"tight points: {tight_count}/{M} (S_a' empty); non-tight: {M-tight_count}; non-I m=1 cells: {len(m1)}")
    lines.append("group size hist S_a': " + ", ".join(f"{i}:{int(c)}" for i, c in enumerate(ghist) if c))
    lines.append(f"translation stabilizer size: {len(trans)}")
    lines.append("deepest 12 points (x, phi, m, shell C0..C6):")
    for rec in deepest[:12]:
        lines.append(f"  x={rec['x']} phi={rec['phi']:.9g} m={rec['m']} C={rec['shell_counts']}")
    lines.append("insertable points (first 20):")
    for rec in out["insertable"]["first"][:20]:
        lines.append(f"  x={rec['x']} phi={rec['phi']:.9g} m={rec['m']}")
    lines.append(f"seconds: {time.perf_counter()-t0:.3f}")
    with open(os.path.join(BASE, "output.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
