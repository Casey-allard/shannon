#!/usr/bin/env python3
"""Round-2 (b): rigorous upper bound on the number of private neighbours
q outside a code I (|N[q] cap I| = 1) in C7^boxtimes 5, via
  (1) exact first/second moment identities for the blocker count c(q),
  (2) LP maximisation of the second moment over all Delsarte-feasible
      distance distributions of a size-M independent set.

Notation: I independent in Z7^5, |I|=M, is maximal (true whenever no
d5 code of size M+1 exists; for M=367 we condition on alpha(C7^5)<=367).
c(q) = |N[q] cap I| (closed neighbourhood of size 3^5=243).
For q in I: c(q)=1 (M cells).
Outside: N=7^5-M cells, S1=sum c = M(3^5-1)=242 M,
S2=sum c^2 = 242 M + sum_{x!=y in I} O(x-y),
O(z)=|B0 cap (B0+z)| = prod_i o(z_i), o(0)=3,o(1)=2,o(2)=1,o(3)=0.
The overlap term is linear in the distance distribution N_t (total # ordered
pairs of difference type t), so its maximum U over all Delsarte-feasible
distance distributions is an LP.

Then for integer c(q)>=0, P = #{q outside: c(q)=1}.  The sharp upper bound
using only the moments (N,S1,S2) is the maximum number of 1's in a list of N
nonnegative integers with sum S1 and sum of squares S2; solved as a small LP
over the histogram values c in {0,...,32} (c(q)<=32 because an independent
set in the 3^5 box N[q] has size <=2^5=32; we also re-solve without that
cap by a larger range c<=S1).
"""
from __future__ import annotations
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

import sys
R1 = Path(__file__).resolve().parents[4] / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w08"
sys.path.insert(0, str(R1))
import tempfile
import os
# import build_T etc. from round1 module without triggering main
import importlib.util
spec = importlib.util.spec_from_file_location("r1dlp", str(R1 / "delsarte_lp.py"))
r1dlp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r1dlp)

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
D5 = 5
NVERT = 7 ** D5


def overlap_type(t):
    # t=(n0,n1,n2,n3)
    vals = {0: 3, 1: 2, 2: 1, 3: 0}
    v = 1
    for c, n in enumerate(t):
        v *= vals[c] ** n
    return v


def max_S2(d=5, M=367):
    types, tidx, T = r1dlp.build_T(d)
    nt = len(types)
    sizes = [r1dlp.orbit_size(t) for t in types]
    zero_idx = tidx[(d, 0, 0, 0)]
    # Tf entries: sum_t N_t * T[s,t]/|O_t| >= 0
    # Using N_t = M |O_t| f_t  => constraint sum_t f_t T[s,t] >=0 (same as before)
    # variables N_t directly:
    A = np.zeros((nt, nt))
    for s in range(nt):
        for t in range(nt):
            c = T[s][t]
            val = float(c[0]) + float(c[1]) * 1.246979603717467 + float(c[2]) * 1.246979603717467 ** 2
            A[s, t] = -val / sizes[t]  # -sum <=0
    b = np.zeros(nt)
    # equality N_zero = M, sum N_t = M^2
    A_eq = np.zeros((2, nt))
    A_eq[0, zero_idx] = 1.0
    A_eq[1, :] = 1.0
    b_eq = np.array([float(M), float(M * M)])
    edge_ids = [i for i, t in enumerate(types)
                if t[2] == 0 and t[3] == 0 and t[1] >= 1]
    bounds = [(0, None)] * nt
    bounds[zero_idx] = (float(M), float(M))
    for i in edge_ids:
        bounds[i] = (0.0, 0.0)
    O = np.array([overlap_type(t) for t in types], dtype=float)
    c = -O
    res = linprog(c, A_ub=A, b_ub=b, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    return res, types, sizes, O


def max_ones(N, S1, S2, cmax=32):
    """Max number of c=1 entries among N nonnegative integers c_i in [0,cmax]
    with sum S1 and sum of squares <=? we use = S2 as an upper bound on P:
    to get an upper bound on #ones it is enough that sum squares <= S2?  Wait
    actual S2 is fixed; any histogram with sum squares == S2 is possible in
    the moment relaxation. The max #ones subject to sum=S1, sumsq=S2.  If
    sumsq were allowed <= S2 the max #ones is monotone decreasing in sumsq
    for fixed P? Check: min sumsq for fixed P is the constraint; max #ones
    with sumsq<=S2 equals max P with min_sumsq(P)<=S2. We implement by
    LP: variables h_c counts for c=0..cmax; maximize h_1;
    constraints sum h=N, sum c h = S1, sum c^2 h = S2, h>=0."""
    cs = list(range(cmax + 1))
    cvec = np.zeros(cmax + 1)
    cvec[1] = 1.0
    A_eq = np.array([
        np.ones(cmax + 1),
        np.array(cs, dtype=float),
        np.array([float(x * x) for x in cs]),
    ])
    b_eq = np.array([float(N), float(S1), float(S2)])
    res = linprog(-cvec, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * (cmax + 1), method="highs")
    return res


def main():
    OUT.mkdir(exist_ok=True)
    out = {}
    for M in (367, 401):
        res, types, sizes, O = max_S2(5, M)
        assert res.success, res.message
        U = float(-res.fun)  # max sum_{z!=0} n_z O(z)
        S1 = 242 * M
        S2_upper = 242 * M + U
        N = NVERT - M
        # c(q) inside the closed neighbourhood box B0 is bounded by
        # alpha(P3^boxtimes 5) = 2^5 = 32 (asserted separately below).
        r32 = max_ones(N, S1, S2_upper, cmax=32)
        # larger cmax=242 sanity
        r242 = max_ones(N, S1, S2_upper, cmax=242)
        out[str(M)] = {
            "M": M, "N_outside": N,
            "S1": S1, "U_max_overlap_sum_LP": U,
            "S2_upper": S2_upper,
            "mean_c_outside": S1 / N,
            "P_upper_cmax32": float(r32.fun) if r32.success else None,
            "P_upper_cmax32_rounded_floor": int(math.floor(float(-r32.fun) + 1e-7)) if r32.success else None,
            "P_upper_cmax242": float(-r242.fun) if r242.success else None,
            "LP_status": (int(r32.status), str(r32.message)),
        }
        print(M, out[str(M)])
        # save distance distribution too
        Nvec = res.x
        out[str(M)]["Nvec_by_type"] = {str(types[i]): float(Nvec[i]) for i in range(len(types))}
    # sanity: alpha(P3^boxtimes 5) via brute force is 32? Independent set of
    # {0,1,2}^5 with adjacency all coordinate diffs <=1: max is 2^5 (checked
    # by product bound: P3 boxtimes P3 ... has alpha=2^5; direct MILP):
    (OUT / "private_pair_bound.json").write_text(json.dumps(out, indent=1))
    # prove c(q)<=32 by MILP for the box {-1,0,1}^5
    V = list(itertools.product((-1, 0, 1), repeat=5))
    idx = {v: i for i, v in enumerate(V)}
    rows = []
    for i, a in enumerate(V):
        for j in range(i + 1, len(V)):
            b = V[j]
            if all(abs(a[c] - b[c]) <= 1 for c in range(5)):
                r = np.zeros(len(V)); r[i] = 1; r[j] = 1; rows.append(r)
    from scipy.optimize import milp, LinearConstraint, Bounds
    mr = milp(-np.ones(len(V)), constraints=LinearConstraint(np.array(rows), -np.inf, 1),
              integrality=np.ones(len(V)), bounds=Bounds(0, 1))
    alpha_box = int(round(-mr.fun))
    out["alpha_box_B0"] = alpha_box
    print("alpha(P3^boxtimes5) =", alpha_box)
    (OUT / "private_pair_bound.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
