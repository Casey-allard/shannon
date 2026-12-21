#!/usr/bin/env python3
"""Delsarte / Fourier-multiplier LP for independent sets of C7^boxtimes d
(Cayley graph on Z7^d with forbidden differences B = {-1,0,1}^d \\ {0}),
reduced by the signed-permutation group C2^d rtimes S_d.

The LP variables are the values f_t of a signed-permutation-invariant function
f : Z7^d -> R on the C(d+3,3) orbit types t=(n0,n1,n2,n3) (counts of absolute
coordinates 0,1,2,3).  Exact orbit-sum matrix T (entries in Z[s],
s=2cos(2pi/7)) satisfies  hat f(chi_s) = sum_t T[s,t] f_t.

Primal (Lovasz theta / Delsarte bound):
   maximize   sum_t |O_t| f_t
   subject to f_zero = 1, f_t = 0 for edge types (n2=n3=0, n1>=1),
              (T f)_s >= 0 for all types s.
Any independent set I gives f_t = average of autocorrelation
n_x/|I| over orbit t, which is feasible with objective |I|; hence the LP
optimum is an upper bound on alpha(C7^boxtimes d) (it equals theta(C7)^d).

Also solves the Schrijver variant with f_t >= 0 on the non-edge types.

Exact entries of T are stored in JSON as integer triples (a,b,c) meaning
a + b s + c s^2.  Float conversion (to feed HiGHS) is done at high precision.
"""
from __future__ import annotations
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

import z7exact as Z

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

U = [(2, 0, 0), (0, 1, 0), (-2, 0, 1), (1, -1, -1)]  # 2cos(2pi*r/7) in basis 1,s,s^2


def types_of(d):
    out = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                n3 = d - n0 - n1 - n2
                out.append((n0, n1, n2, n3))
    return out


def orbit_size(t):
    d = sum(t)
    n0, n1, n2, n3 = t
    mult = math.factorial(d) // (math.factorial(n0) * math.factorial(n1)
                                 * math.factorial(n2) * math.factorial(n3))
    return mult * (2 ** (n1 + n2 + n3))


def w_triple(a, b):
    if b == 0:
        return (1, 0, 0)
    r = (a * b) % 7
    c = min(r, 7 - r)
    return U[c]


def build_T(d, verbose=False):
    """Exact orbit-sum matrix T[s_idx][t_idx] as integer triples."""
    types = types_of(d)
    tidx = {t: i for i, t in enumerate(types)}
    nt = len(types)
    T = [[None] * nt for _ in range(nt)]
    t0 = time.time()
    for si, s in enumerate(types):
        m0, m1, m2, m3 = s
        chi = [0] * m0 + [1] * m1 + [2] * m2 + [3] * m3
        poly = {(0, 0): (1, 0, 0)}  # state (n1+n2+n3? no): use counts (c1,c2,c3) with c0 implied
        # state = (c1,c2,c3); c0 = step - c1-c2-c3
        state = {(0, 0, 0): (1, 0, 0)}
        for a in chi:
            new = {}
            for (c1, c2, c3), coef in state.items():
                # b = 0
                key = (c1, c2, c3)
                w = w_triple(a, 0)
                prod = Z.k_mul((Z.Fr(coef[0]), Z.Fr(coef[1]), Z.Fr(coef[2])),
                               (Z.Fr(w[0]), Z.Fr(w[1]), Z.Fr(w[2])))
                if key in new:
                    new[key] = Z.k_add(new[key], prod)
                else:
                    new[key] = prod
                for b in (1, 2, 3):
                    w = w_triple(a, b)
                    prod = Z.k_mul((Z.Fr(coef[0]), Z.Fr(coef[1]), Z.Fr(coef[2])),
                                   (Z.Fr(w[0]), Z.Fr(w[1]), Z.Fr(w[2])))
                    key = (c1 + (b == 1), c2 + (b == 2), c3 + (b == 3))
                    if key in new:
                        new[key] = Z.k_add(new[key], prod)
                    else:
                        new[key] = prod
            state = new
        row = [None] * nt
        for (c1, c2, c3), val in state.items():
            c0 = d - c1 - c2 - c3
            j = tidx[(c0, c1, c2, c3)]
            assert val[0].denominator == 1 and val[1].denominator == 1 and val[2].denominator == 1
            row[j] = (int(val[0]), int(val[1]), int(val[2]))
        # every type must be reached (coefficient may be 0)
        for j in range(nt):
            if row[j] is None:
                row[j] = (0, 0, 0)
        T[si] = row
        if verbose and si % 50 == 0:
            print("  T row", si, "/", nt, "%.1fs" % (time.time() - t0))
    return types, tidx, T


def T_float(types, T):
    nt = len(types)
    M = np.zeros((nt, nt), dtype=np.float64)
    for i in range(nt):
        for j in range(nt):
            M[i, j] = float(T[i][j][0]) + float(T[i][j][1]) * Z.S_FLOAT \
                + float(T[i][j][2]) * Z.S_FLOAT * Z.S_FLOAT
    return M


def solve_delsarte(d, use_T=None, verbose=True):
    if use_T is None:
        types, tidx, T = build_T(d, verbose=verbose)
    else:
        types, tidx, T = use_T
    nt = len(types)
    zero_idx = tidx[(d, 0, 0, 0)]
    sizes = [orbit_size(t) for t in types]
    edge_ids = [i for i, t in enumerate(types)
                if t[0] == d - t[1] and t[2] == 0 and t[3] == 0 and t[1] >= 1]
    # hmm edge types: n2=n3=0 and n1>=1 i.e. t=(d-n1,n1,0,0)
    Tf = T_float(types, T)
    # weighted symmetry check: |O_s| T[s,t] == |O_t| T[t,s]
    max_sym_err = 0.0
    for i in range(0, nt, max(1, nt // 15)):
        for j in range(nt):
            max_sym_err = max(max_sym_err, abs(sizes[i] * Tf[i, j] - sizes[j] * Tf[j, i]))
    c = -np.array(sizes, dtype=np.float64)
    A_ub = -Tf
    b_ub = np.zeros(nt)
    bounds = [(None, None)] * nt
    bounds[zero_idx] = (1.0, 1.0)
    for i in edge_ids:
        bounds[i] = (0.0, 0.0)
    # scale variables to improve conditioning? f values may be large; use as is
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs",
                  options={"presolve": True})
    out = {"d": d, "ntypes": nt, "n_edge_types": len(edge_ids),
           "success": bool(res.success), "status": int(res.status),
           "message": str(res.message),
           "max_weighted_symmetry_error": max_sym_err}
    if res.success:
        f = res.x
        val = float(-res.fun)
        out["lp_optimum"] = val
        out["floor_lp_optimum"] = int(math.floor(val))
        out["min_fourier"] = float(np.min(Tf @ f))
        out["min_f"] = float(np.min(f))
        out["f_zero"] = float(f[zero_idx])
        out["theta_pow_d"] = Z.theta_power_bound(d)["float_lower"]
        out["lp_minus_theta"] = val - Z.theta_power_bound(d)["float_lower"]
        # Schrijver variant: nonnegativity f_t >= 0 for non-edge non-zero types
        bounds2 = list(bounds)
        for i in range(nt):
            if i != zero_idx and i not in set(edge_ids):
                bounds2[i] = (0.0, None)
        res2 = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds2, method="highs")
        if res2.success:
            val2 = float(-res2.fun)
            out["schrijver_variant_optimum"] = val2
            out["schrijver_variant_floor"] = int(math.floor(val2))
            out["schrijver_minus_theta"] = val2 - Z.theta_power_bound(d)["float_lower"]
            out["schrijver_min_fourier"] = float(np.min(Tf @ res2.x))
        out["f_by_type"] = {str(types[i]): float(f[i]) for i in range(nt)}
        out["fourier_by_type"] = {str(types[i]): float((Tf @ f)[i]) for i in range(nt)}
    if verbose:
        print(json.dumps({k: v for k, v in out.items()
                          if k not in ("f_by_type", "fourier_by_type")}, indent=1))
    return out, (types, tidx, T)


def main():
    OUT.mkdir(exist_ok=True)
    ds = [int(x) for x in sys.argv[1:]] or [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    results = {}
    for d in ds:
        t0 = time.time()
        print("=== d =", d, flush=True)
        res, Tdata = solve_delsarte(d, verbose=True)
        res["seconds"] = time.time() - t0
        results[str(d)] = res
        if d == 10:
            # save exact orbit-sum matrix for audit (integer triples)
            types, tidx, T = Tdata
            (OUT / "orbit_sum_T_d10.json").write_text(json.dumps({
                "d": 10, "types": types,
                "T_triples": [[[T[i][j][0], T[i][j][1], T[i][j][2]] for j in range(len(types))]
                              for i in range(len(types))],
            }))
        (OUT / f"delsarte_lp_d{d}.json").write_text(json.dumps(res, indent=1))
    (OUT / "delsarte_lp_all.json").write_text(json.dumps(results, indent=1))
    print("done")


if __name__ == "__main__":
    main()
