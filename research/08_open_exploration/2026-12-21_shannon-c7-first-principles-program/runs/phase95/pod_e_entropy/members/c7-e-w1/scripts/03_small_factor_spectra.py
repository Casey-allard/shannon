#!/usr/bin/env python3
"""Phase 95 w1: full coset spectra of the factor records n9,n12,n15,n21.

Used to test F2 coset mixing of A=n21 (which has nonminimal lower cosets) with
all available factor blocks B, and to check whether n12/n15 have nonminimal
lower cosets themselves (other feasible pairs).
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

FACTORS = {
    9: (M.K9_NP, M.BASE_RPHI9),
    12: (M.K12_NP, "0.5590882802896152057"),
    15: (M.K15_NP, "0.6874849560509863194"),
    21: (L.K21_NP, L.BASE_RPHI21),
}


def main():
    t0 = time.time()
    summary = {}
    for n, (K, token) in FACTORS.items():
        r = K.shape[0]
        res = M.spectrum_generic(K, r, verbose=True)
        R = res['Rphi']
        base = float(R[0])
        order = np.argsort(R)
        eps = 1e-9
        neg = L.build_neg_table(r)
        sym = float(np.max(np.abs(R - R[neg])))
        below = np.flatnonzero(R[1:] < base - eps) + 1
        near = np.flatnonzero(np.abs(R - base) <= eps)
        argmins = []
        seen = set()
        for c in order[:25].tolist():
            if c in seen:
                continue
            orbit = sorted({int(c), int(neg[c])})
            seen.update(orbit)
            argmins.append(dict(code=int(c), vec=L.decode_mod7(int(c), r),
                                orbit=orbit, Rphi=float(R[c])))
        rec = dict(
            n=n, r=r, size=int(7 ** r), z=float(res['z']),
            Rphi_zero=base, token=token, token_diff=float(token) - base if len(token) < 25 else None,
            min_Rphi=float(R[order[0]]), argmin_code=int(order[0]),
            argmin_vec=L.decode_mod7(int(order[0]), r),
            second_distinct=float(R[order[1]]) if R[order[1]] - R[order[0]] > eps else None,
            n_below_baseline=int(len(below)),
            below_codes=[int(x) for x in below[:100]],
            below_Rphi=[float(R[x]) for x in below[:100]],
            n_plateau_min=int((R <= R[order[0]] + eps).sum()),
            max_gain=float(base - R[order[0]]),
            symmetry_max_abs=sym,
            top_orbits=argmins[:8],
            R2_zero=float(res['R2'][0]),
            R2_argmin=int(np.argmin(res['R2'])),
        )
        summary[str(n)] = rec
        np.save(OUT / f"spectrum_n{n}_Rphi.npy", R.astype(np.float64))
        np.save(OUT / f"spectrum_n{n}_R2.npy", res['R2'].astype(np.float64))
        np.save(OUT / f"spectrum_n{n}_RJ.npy", res['RJ'].astype(np.float64))
        np.save(OUT / f"spectrum_n{n}_Rfull.npy", res['Rfull'].astype(np.float64))
        np.save(OUT / f"spectrum_n{n}_Ea.npy", res['Ea'].astype(np.float64))
        np.save(OUT / f"spectrum_n{n}_target.npy", res['target'].astype(np.float64))
        np.savez(OUT / f"spectrum_n{n}_EClevels.npz",
                 EC=np.stack(res['EC_levels'], axis=0))
        print(f"n={n} base={base!r} min={R[order[0]]!r} at {int(order[0])} "
              f"vec={L.decode_mod7(int(order[0]), r)} n_below={len(below)} "
              f"sym={sym:.3e}", flush=True)

    # validate n9,n12,n15 against direct ternary enumeration on zero coset
    # and validate n21 zero + t* against direct stats using its MITM engine
    for n in (9, 12, 15):
        K = FACTORS[n][0]
        r = K.shape[0]
        T = L.ternary(n)
        Tm = L.ternary_mod(n).astype(np.int32)
        S = (Tm @ K.T.astype(np.int32)) % 7
        wt = (T != 0).sum(axis=1).astype(np.int16)
        idx = np.flatnonzero(L.encode_mod7(S) == 0)
        st = L.stats_D(T[idx], wt[idx], n=n)
        spec = np.load(OUT / f"spectrum_n{n}_Rphi.npy")
        diff = float(spec[0] - st['R_phi'])
        summary[str(n)]['zero_coset_direct_diff'] = diff
        summary[str(n)]['D_size_direct'] = int(len(idx))
        print("validate n", n, "D", len(idx), "diff", diff, flush=True)
    # n21 validate using Phase94 N21CosetEngine (import via lib94_copy)
    E = L.N21CosetEngine()
    rows, wt = E.coset(0)
    st = L.stats_D(rows, wt, n=21)
    spec21 = np.load(OUT / "spectrum_n21_Rphi.npy")
    summary['21']['zero_coset_direct_diff'] = float(spec21[0] - st['R_phi'])
    tstar = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
    code = int(L.encode_mod7(tstar[None, :])[0])
    rows, wt = E.coset(tstar)
    st = L.stats_D(rows, wt, n=21)
    summary['21']['tstar_code'] = code
    summary['21']['tstar_size'] = int(len(rows))
    summary['21']['tstar_direct_Rphi'] = float(st['R_phi'])
    summary['21']['tstar_spec_Rphi'] = float(spec21[code])
    summary['21']['tstar_diff'] = float(spec21[code] - st['R_phi'])

    # coordinate stats for all D_B
    for name, K in [('n9', M.K9_NP), ('n12', M.K12_NP), ('n15', M.K15_NP),
                    ('n18', M.K18_NP), ('n21', L.K21_NP)]:
        r = K.shape[0]
        D, wt = L.build_D_rref(K, K.shape[1], r)
        cs = M.coord_stats(D, wt)
        summary[f'coord_{name}'] = dict(size=cs['size'], Z=cs['Z'], coord=cs['coord'])
        best = sorted(cs['coord'], key=lambda x: -x['pnz'])[:5]
        print(name, "D", cs['size'], "best coords by pnz:",
              [(b['j'], round(b['pnz'], 6), round(b['p0'], 6)) for b in best], flush=True)
    summary['elapsed_sec'] = round(time.time() - t0, 2)
    (OUT / "03_small_factor_spectra_summary.json").write_text(json.dumps(summary, indent=1))
    print("elapsed", summary['elapsed_sec'])


if __name__ == "__main__":
    main()
