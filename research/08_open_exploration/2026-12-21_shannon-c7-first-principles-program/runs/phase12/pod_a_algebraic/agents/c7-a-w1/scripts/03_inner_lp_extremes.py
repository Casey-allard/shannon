#!/usr/bin/env python3
"""Inner LP extremes of E_p f over P_n for local Gibbs potentials f.

D_min(f)=logZ_f+min_{p in P_n} E_p f is an upper bound on min entropy at best
and can find a counterexample if D_min<target. D_max(f)=logZ_f+max E_p f is
an upper bound on max entropy. Both are upper bounds, not lower certificates.
"""
from __future__ import annotations

import importlib.util
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
spec = importlib.util.spec_from_file_location("gibbs", HERE / "01_gibbs_local_dual.py")
gibbs = importlib.util.module_from_spec(spec); spec.loader.exec_module(gibbs)


def minmax_lp(A, n, f):
    N = 7 ** n
    Aeq = np.vstack([A, np.ones((1, N))])
    beq = np.zeros(len(A) + 1); beq[-1] = 1.0
    rmin = linprog(c=f, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * N, method="highs")
    rmax = linprog(c=-f, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * N, method="highs")
    if not (rmin.success and rmax.success):
        return None
    return float(f @ rmin.x), float(f @ rmax.x), rmin.x, rmax.x


def logZ_of(f):
    fmin = f.min()
    return float(math.log(np.exp(-(f - fmin)).sum()) - fmin)


def main():
    out = {}
    for n in (2, 3):
        coords, A = gibbs.build_Pn(n)
        N = 7 ** n
        target = n * (2 / 3) * math.log(7)
        out[str(n)] = {"target": target, "kinds": {}}
        rng = np.random.default_rng(1234 + n)
        for kind in ("ti1", "ti2", "ti12", "full12"):
            F = gibbs.feature_matrix(coords, n, kind)
            rows = []
            # f=0
            thetas = [np.zeros(F.shape[1])]
            for _ in range(12):
                thetas.append(rng.normal(scale=0.5, size=F.shape[1]))
            best = None
            for ti, th in enumerate(thetas):
                f = F @ th
                logZ = logZ_of(f)
                mm = minmax_lp(A, n, f)
                if mm is None:
                    continue
                emin, emax, pmin, pmax = mm
                Dmin = logZ + emin; Dmax = logZ + emax
                rec = {"D_min": Dmin, "D_max": Dmax, "minE": emin, "maxE": emax,
                       "below_target_Dmin": bool(Dmin < target - 1e-10),
                       "support_pmin": int(np.sum(pmin > 1e-8))}
                rows.append(rec)
                if best is None or Dmin < best["D_min"]:
                    best = rec
            out[str(n)]["kinds"][kind] = {"n_params": int(F.shape[1]),
                                          "rows": rows, "best_D_min": best,
                                          "min_D_max": min(r["D_max"] for r in rows),
                                          "max_D_max": max(r["D_max"] for r in rows)}
            print("n", n, kind, "best D_min", best["D_min"], "D_max range",
                  min(r["D_max"] for r in rows), max(r["D_max"] for r in rows), flush=True)
    (OUT / "03_inner_lp_extremes.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "03_inner_lp_extremes.json")


if __name__ == "__main__":
    main()
