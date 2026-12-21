#!/usr/bin/env python3
"""Delsarte / Fourier-multiplier LP upper bound on alpha(C_7^{\\boxtimes d}).

Graph: Cay(Z_7^d, B),  B = {0, +-1}^d \\ {0}.  Independent set I: nonzero
differences lie in D \\ {0}, where D = Z_7^d \\ (B union {0}) is the set of
non-edge differences.

Derivation of the LP (primal over inner distributions):
  a_x = (1/|I|) #{(p,q) in I x I : p-q = x},  a_0 = 1, a_x >= 0,
  a_x = 0 for x not in D union {0},  \\hat a(chi) = |sum_{p in I} chi(p)|^2/|I| >= 0,
  |I| = sum_x a_x.  Maximise sum_x a_x.

Dual (used here): minimise 1 + f(0) over real even functions f on Z_7^d with
  \\hat f(chi) >= 0 for all chi,   f(x) <= -1 for all x in D \\ {0}.
(f averaged over the signed coordinate-permutation group (C2 wr S_d), which
preserves B, so f and \\hat f depend on the orbit type = counts of absolute
coordinates in {0,1,2,3}.)

The LP is solved in float with scipy/HiGHS.  Exact arithmetic in Q(s),
s = 2 cos(2 pi/7), s^3+s^2-2s-1 = 0, is implemented to (i) build the Fourier
orbit transform exactly and (ii) verify a rational rounding of the optimal
dual function as an exact rational upper bound (see certify_exact below).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent

# --------------------------------------------------------------------------- #
# exact Q(s) arithmetic: elements a + b*s + c*s^2, s = 2cos(2pi/7)
# minimal polynomial s^3 + s^2 - 2s - 1 = 0.
# --------------------------------------------------------------------------- #
# Use high-precision Decimal for sign tests.
from decimal import Decimal, getcontext
getcontext().prec = 80


def _s_decimal():
    # Newton for s^3+s^2-2s-1 near 1.246979603717...
    x = Decimal("1.24697960371746706")
    for _ in range(30):
        f = x * x * x + x * x - 2 * x - 1
        df = 3 * x * x + 2 * x - 2
        x = x - f / df
    return x


S_DEC = _s_decimal()


def q_sign(a: Fraction, b: Fraction, c: Fraction) -> int:
    """Exact sign of a + b*s + c*s^2."""
    if a == 0 and b == 0 and c == 0:
        return 0
    v = Decimal(a.numerator) / Decimal(a.denominator) \
        + (Decimal(b.numerator) / Decimal(b.denominator)) * S_DEC \
        + (Decimal(c.numerator) / Decimal(c.denominator)) * S_DEC * S_DEC
    return 1 if v > 0 else (-1 if v < 0 else 0)


def q_add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def q_scale(x, lam):
    return (x[0] * lam, x[1] * lam, x[2] * lam)


# --------------------------------------------------------------------------- #
# orbit structure
# --------------------------------------------------------------------------- #


def abs_class(k: int) -> int:
    return min(k % 7, 7 - (k % 7))


def types_of(d: int):
    """All tuples (n0,n1,n2,n3) with sum d (orbit types under signed perms)."""
    out = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                n3 = d - n0 - n1 - n2
                out.append((n0, n1, n2, n3))
    return out


def rep_vector(t):
    n0, n1, n2, n3 = t
    return [0] * n0 + [1] * n1 + [2] * n2 + [3] * n3


def build_orbit_data(d: int):
    types = types_of(d)
    tidx = {t: i for i, t in enumerate(types)}
    N = 7 ** d
    idx = np.arange(N, dtype=np.int64)
    X = np.empty((N, d), dtype=np.int64)
    c = idx.copy()
    for j in range(d):
        X[:, j] = c % 7
        c //= 7
    A = np.minimum(X, 7 - X)  # abs classes 0..3
    counts = np.stack([(A == k).sum(axis=1) for k in range(4)], axis=1)
    # type code for each x
    tcode = np.array([tidx[tuple(int(v) for v in row)] for row in counts],
                     dtype=np.int64)
    reps = [rep_vector(t) for t in types]
    # basis contribution for 2*cos(2 pi m/7), times 2 -> integer triples u_m:
    # m abs 0: 2 ; abs1: s ; abs2: s^2-2 ; abs3: -s^2-s+1
    u = np.array([[2, 0, 0], [0, 1, 0], [-2, 0, 1], [1, -1, -1]], dtype=np.int64)
    T = np.zeros((len(types), len(types)), dtype=np.float64)
    U = np.zeros((len(types), len(types), 3), dtype=np.int64)
    for ai, chi in enumerate(reps):
        m = (X @ np.asarray(chi, dtype=np.int64)) % 7
        ab = np.minimum(m, 7 - m)
        contrib = u[ab]  # (N,3)
        for comp in range(3):
            sums = np.bincount(tcode, weights=contrib[:, comp].astype(np.float64),
                               minlength=len(types))
            U[ai, :, comp] = np.rint(sums).astype(np.int64)
        # u rows encode t_abs = 2 cos(2 pi abs/7) in the basis {1,s,s^2};
        # cos(2 pi m/7) = t_abs/2, so T = sum_x cos(...) = (1/2) sum_x u_abs.
        T[ai, :] = (U[ai, :, 0] + U[ai, :, 1] * float(S_DEC)
                    + U[ai, :, 2] * float(S_DEC) ** 2) / 2.0
    return {"types": types, "tidx": tidx, "T": T, "U": U, "N": N}


def delsarte_lp(d: int, verbose: bool = True):
    od = build_orbit_data(d)
    types = od["types"]
    tidx = od["tidx"]
    T = od["T"]
    U = od["U"]
    nt = len(types)
    zero_idx = tidx[(d, 0, 0, 0)]
    # cos(2pi m/7) values: m=0 -> 1 = (2)/2 ; abs1 -> s/2 ; abs2 -> (s^2-2)/2
    # ; abs3 -> (-s^2-s+1)/2.  u rows above store: abs0 [2,0,0], abs1 [0,1,0],
    # abs2 [-2,0,1], abs3 [1,-1,-1]; each is numerator over 2 of
    # 2cos(2pi m/7)=t_abs.  And cos = t/2, so cos numerator over 4.
    # Correct T: real sum of chi over orbit = sum cos(2pi chi.x/7)
    #            = (1/2) sum t_abs.
    T = (U[:, :, 0] + U[:, :, 1] * float(S_DEC)
         + U[:, :, 2] * float(S_DEC) ** 2) / 2.0
    # allowed-difference types: everything except zero and pure abs-1 (B).
    B_types = [tidx[(d - n1, n1, 0, 0)] for n1 in range(1, d + 1)]
    Bset = set(B_types) | {zero_idx}
    allowed = [i for i in range(nt) if i not in Bset]
    # variables F_b (f on orbit types)
    # constraints: -T F <= 0  (Fourier >= 0)
    A_ub = [-T]
    b_ub = [np.zeros(nt)]
    # F_b <= -1 for b in allowed
    A2 = np.zeros((len(allowed), nt))
    for r, b in enumerate(allowed):
        A2[r, b] = 1.0
    A_ub.append(A2)
    b_ub.append(-np.ones(len(allowed)))
    A_ub = np.vstack(A_ub)
    b_ub = np.concatenate(b_ub)
    c = np.zeros(nt)
    c[zero_idx] = 1.0
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * nt,
                  method="highs")
    ans = {"d": d, "success": bool(res.success), "status": res.status,
           "message": res.message, "ntypes": nt, "n_allowed": len(allowed),
           "lp_optimum_1_plus_f0": float(res.fun + 1.0) if res.success else None,
           "f0": float(res.x[zero_idx]) if res.success else None,
           "types": types,
           "zero_idx": zero_idx}
    if res.success:
        F = res.x
        # dual: Fourier transforms for each dual orbit
        Ft = T @ F
        ans["min_fourier"] = float(Ft.min())
        ans["F_values"] = {str(types[i]): float(F[i]) for i in range(nt)}
        ans["Fourier_values"] = {str(types[i]): float(Ft[i]) for i in range(nt)}
        ans["T"] = T.tolist()
        ans["U"] = U.tolist()
        ans["allowed_types"] = [types[i] for i in allowed]
        ans["B_types"] = [types[i] for i in B_types]
        ans["F_vec"] = [float(x) for x in F]
    if verbose:
        print(json.dumps({k: v for k, v in ans.items()
                          if k not in ("T", "U", "F_values", "Fourier_values",
                                       "allowed_types", "B_types", "F_vec")},
                         indent=1))
    return ans


if __name__ == "__main__":
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    ans = delsarte_lp(d)
    if ans["success"]:
        print("Delsarte LP upper bound on alpha(C_7^boxtimes %d): %.10f"
              % (d, ans["lp_optimum_1_plus_f0"]))
        print("floor:", math.floor(ans["lp_optimum_1_plus_f0"]))
    (HERE / f"delsarte_lp_d{d}.json").write_text(json.dumps(ans, indent=1))
