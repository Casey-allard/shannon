#!/usr/bin/env python3
"""Delsarte LP on Z7^10 (286 signed-permutation orbit types) with added
valid block-slicing (Cauchy/pigeonhole) inequalities.

Base Delsarte LP:
  variables h_t >= 0 for 286 difference-multiset types t of Z7^10;
  h_0type = 1; h_t = 0 for forbidden difference types (all coords 0/+-1, nonzero);
  Fourier positivity: sum_t K[s,t] h_t >= 0 for all 286 character types s;
  maximize sum_t v_t h_t  (= |C| upper bound; equals theta(C7)^10).

Added valid inequalities (for any independent set C in C7^10):
 for each k=1..9, average over all coordinate subsets S of size k of the
 Cauchy inequality for the fibers over coordinates S^c:
   sum_{d: supp(d) <= S} h(d) >= |C| / 7^{10-k}.
 In orbit variables this becomes
   sum_t h_t * v_t * [ C(10-s_t,k-s_t)/C(10,k) - 1/7^{10-k} ] >= 0,
 where s_t = number of nonzero coordinates in type t.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error delsarte_d10_added.py
"""
import itertools
import json
import math
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round2/pod3_d10_push/agents/qd-p3-w04")
D = 10
TYPES = sorted(set(tuple(sorted(min(x, 7 - x) for x in v))
                   for v in itertools.product(range(4), repeat=D)))
# note: abs values already in 0..3; use combinations with repetition directly
TYPES = sorted(set(tuple(sorted(t)) for t in itertools.combinations_with_replacement(range(4), D)))
NT = len(TYPES)
TIDX = {t: i for i, t in enumerate(TYPES)}


def type_counts(t):
    c = [0, 0, 0, 0]
    for x in t:
        c[x] += 1
    return c


COUNTS = [type_counts(t) for t in TYPES]
VAL = []
for c in COUNTS:
    mult = math.factorial(D)
    for x in c:
        mult //= math.factorial(x)
    VAL.append(mult * (2 ** (D - c[0])))
assert sum(VAL) == 7 ** D, sum(VAL)
SUPPORT = [D - c[0] for c in COUNTS]


def build_K():
    # F[a][b] for a=0..3 (char abs), b=0..3 (diff abs)
    F = [[0.0] * 4 for _ in range(4)]
    for a in range(4):
        F[a][0] = 1.0
        for b in range(1, 4):
            F[a][b] = 2.0 * math.cos(2 * math.pi * a * b / 7.0)
    K = np.zeros((NT, NT))
    for si, s in enumerate(TYPES):
        Ac = COUNTS[si]
        # polynomial dict: count-tuple of 4 variables summing <= D -> coeff
        poly = {0: 1.0}  # encode count tuple in base (D+1)

        def encode(c):
            r = 0
            for x in c:
                r = r * (D + 1) + x
            return r

        def decode(e):
            c = [0, 0, 0, 0]
            for j in range(3, -1, -1):
                c[j] = e % (D + 1)
                e //= (D + 1)
            return c

        poly = {(0, 0, 0, 0): 1.0}
        for a in range(4):
            for _ in range(Ac[a]):
                new = {}
                for tup, val in poly.items():
                    for b in range(4):
                        if tup[b] == D:
                            continue
                        nt = list(tup)
                        nt[b] += 1
                        nt = tuple(nt)
                        new[nt] = new.get(nt, 0.0) + val * F[a][b]
                poly = new
        for ti in range(NT):
            K[si, ti] = poly.get(tuple(COUNTS[ti]), 0.0)
    return K


def main():
    print("types", NT, "valency sum", sum(VAL), flush=True)
    K = build_K()
    print("K built", flush=True)
    # sanity K[0,:] == valencies
    assert np.allclose(K[0], VAL)
    forbidden = [t for t in TYPES if t != (0,) * D and max(t) <= 1]
    print("forbidden types", len(forbidden), flush=True)
    v = np.array(VAL, dtype=float)
    bounds = [(0, None)] * NT
    for t in forbidden:
        bounds[TIDX[t]] = (0, 0)
    A_eq = np.zeros((1, NT))
    A_eq[0, TIDX[(0,) * D]] = 1.0
    b_eq = np.array([1.0])
    # base Delsarte LP
    res = linprog(-v, A_ub=-K, b_ub=np.zeros(NT), A_eq=A_eq, b_eq=b_eq,
                  bounds=bounds, method="highs")
    assert res.success, res.message
    base = -res.fun
    print("base Delsarte LP (theta^10):", base, flush=True)

    # added block-slicing inequalities: coefficients c_t for k=1..9
    added = []
    comb = [math.comb(D, k) for k in range(D + 1)]
    for k in range(1, D):
        row = np.zeros(NT)
        for ti, t in enumerate(TYPES):
            s = SUPPORT[ti]
            if s <= k:
                frac = math.comb(D - s, k - s) / comb[k]
            else:
                frac = 0.0
            row[ti] = VAL[ti] * (frac - 1.0 / (7 ** (D - k)))
        # inequality row . h >= 0  <=> -row . h <= 0
        added.append(-row)
    A_ub = np.vstack([-K] + added)
    b_ub = np.zeros(A_ub.shape[0])
    res2 = linprog(-v, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                   bounds=bounds, method="highs")
    assert res2.success, res2.message
    aug = -res2.fun
    print("augmented LP with block-slicing Cauchy inequalities:", aug, flush=True)
    # also report marginals of added constraints at base and augmented optimum
    out = {
        "n_types": NT,
        "forbidden_types": len(forbidden),
        "base_delsarte_optimum": base,
        "augmented_optimum": aug,
        "improvement": base - aug,
        "integer_ceiling_augmented": math.floor(aug),
        "below_135093": bool(aug < 135093),
        "below_134753": bool(aug < 134753),
    }
    print(json.dumps(out, indent=1))
    with open(W + "/delsarte_d10_added.json", "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
