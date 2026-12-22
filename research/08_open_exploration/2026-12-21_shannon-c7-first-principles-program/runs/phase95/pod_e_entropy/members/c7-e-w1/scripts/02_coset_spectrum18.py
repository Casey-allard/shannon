#!/usr/bin/env python3
"""Phase 95 w1: FULL n18 D2069 coset R_phi spectrum over all 7^6 targets.

Reuses the validated FFT convolution scheme of Phase94 w1 coset_spectrum21,
adapted to r=6, n=18.  Validated against direct trie stats_D on random cosets.
Writes outputs/02_coset_spectrum18_summary.json and stores arrays as
outputs/spectrum18.npy (float64 little-endian) for reuse.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

import lib95 as M
import lib94_copy as L

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)


def main():
    t0 = time.time()
    K = M.K18_NP
    res = M.spectrum_n18(K, verbose=True)
    R = res['Rphi']
    R2 = res['R2']
    base = float(R[0])
    order = np.argsort(R)
    rng = np.random.default_rng(95002)
    targets = [0, 1, 12345, 117648] + sorted(int(x) for x in rng.integers(0, M.SIZE18, size=8))
    val = M.validate_spectrum(res, targets=targets, verbose=False)
    maxdiff = max(abs(v['diff_Rphi']) for v in val)
    maxdiff2 = max(abs(v['spec_R2'] - v['direct_R2']) for v in val)
    print("validation max |spec-direct| Rphi", maxdiff, "R2", maxdiff2, flush=True)
    assert maxdiff < 1e-11, maxdiff
    assert maxdiff2 < 1e-11, maxdiff2

    # distinct values (rounding to 1e-9) and counts below baseline
    low = order[:30]
    eps = 1e-9
    second = float(R[order[1]])
    sep = second - float(R[order[0]]) if R[order[1]] - R[order[0]] > eps else None
    # distinct minima plateau: all targets within 1e-9 of min
    minmask = R <= R[order[0]] + eps
    mincodes = [int(x) for x in np.flatnonzero(minmask)]
    # count below baseline excluding t=0
    below = R[1:] < base - eps
    below_codes = np.flatnonzero(below) + 1
    below_vals = R[below_codes]
    # distribution quantiles
    qs = [0.0, 0.001, 0.01, 0.05, 0.5, 0.95, 0.99, 1.0]
    quant = {str(q): float(np.quantile(R, q)) for q in qs}
    # symmetry check R(t) == R(-t)
    neg = L.build_neg_table(6)
    sym = float(np.max(np.abs(R - R[neg])))
    # top symmetric minima (orbit pairs)
    argmins = []
    seen = set()
    for c in order[:20].tolist():
        if c in seen:
            continue
        orbit = sorted({int(c), int(neg[c])})
        seen.update(orbit)
        argmins.append(dict(code=int(c), vec=L.decode_mod7(int(c), 6),
                            orbit=orbit, Rphi=float(R[c]), R2=float(R2[c]),
                            orbit_Rphi=[float(R[x]) for x in orbit]))
    summary = dict(
        n=18, r=6, size=int(M.SIZE18), z=float(res['z']),
        baseline_Rphi=float(base), baseline_R2=float(R2[0]),
        baseline_token_prefix=M.BASE_RPHI18[:60],
        min_Rphi=float(R[order[0]]), argmin_code=int(order[0]),
        argmin_vec=L.decode_mod7(int(order[0]), 6),
        min_R2=float(R2.min()), argmin_R2=int(R2.argmin()),
        max_Rphi=float(R.max()), argmax=int(R.argmax()),
        second_lowest_Rphi=second,
        n_within_1e9_of_min=int(minmask.sum()),
        min_plateau_codes=mincodes[:50],
        n_below_baseline_1e9=int(below.sum()),
        n_below_baseline_1e12=int((R[1:] < base - 1e-12).sum()),
        n_below_baseline_1e8=int((R[1:] < base - 1e-8).sum()),
        max_gain_below_baseline=float(base - R[order[0]]),
        symmetry_max_abs_Rt_minus_Rnegt=sym,
        quantiles=quant,
        top_distinct_orbits=argmins,
        validation=dict(maxdiff_Rphi=maxdiff, maxdiff_R2=maxdiff2,
                        records=val),
        elapsed_sec=round(time.time() - t0, 2),
    )
    (OUT / "02_coset_spectrum18_summary.json").write_text(json.dumps(summary, indent=1))
    np.save(OUT / "spectrum18_Rphi.npy", R.astype(np.float64))
    np.save(OUT / "spectrum18_R2.npy", R2.astype(np.float64))
    np.save(OUT / "spectrum18_RJ.npy", res['RJ'].astype(np.float64))
    np.save(OUT / "spectrum18_Rfull.npy", res['Rfull'].astype(np.float64))
    np.save(OUT / "spectrum18_Ea.npy", res['Ea'].astype(np.float64))
    print("min", summary['min_Rphi'], "at", summary['argmin_code'], summary['argmin_vec'])
    print("second", second, "n below base", summary['n_below_baseline_1e9'])
    print("max gain", summary['max_gain_below_baseline'], "sym", sym)
    print("top orbits:")
    for a in argmins:
        print(" ", a)
    print("quantiles", quant)
    print("elapsed", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
