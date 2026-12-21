#!/usr/bin/env python3
"""Exact ceilings for full-F7 outer-code block-concatenation families.

Model: d=10 split into blocks of dimensions k_1+...+k_n=10.  Outer code is
the full evaluation space F7^n (RS[n,n]); in each block i and for each of the
7 symbols s in F7 an inner independent set P_{i,s} subset Z7^{k_i} is used.
If all P_{i,s} are pairwise cross-independent (e.g. a partition of one
independent set), then ANY pair of distinct outer words is separated in a
coordinate where their symbols differ, and the materialized size is
    M = sum_{outer words} prod_i |P_{i,a_i}| = prod_i (sum_s |P_{i,s}|)
      <= prod_i alpha(C7^{k_i}).
Conversely, partitioning maximum independent sets in each block into 7 parts
attains prod_i alpha(C7^{k_i}) (for full outer space).

Proven exact small values used:
  alpha(C7)   = 3   (trivial)
  alpha(C7^2) = 10  (exact MILP certificate, small_alpha.json / rs_outer_construction)
  alpha(C7^3) <= 36, alpha(C7^4) <= 121, alpha(C7^5) <= 401, alpha(C7^6) <= 1333
          (floor of rigorous rational intervals for theta(C7)^k)
Realized lower bounds (prior campaign seeds): d1:3, d2:10, d3:33, d4:108,
d5:367, d6:1118.  No baseline-beating block family exists; for several block
compositions the proven ceiling is below the d10 threshold 135093.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error block_family_ceilings.py
"""
import json
from fractions import Fraction

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round1/pod3_lower_bound/agents/qd-p3-w04")


def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def main():
    # cos(pi/7) algebraic interval
    def f(x):
        return 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1
    a, b = Fraction(9, 10), Fraction(1)
    assert f(a) < 0 < f(b)
    for _ in range(220):
        m = (a + b) / 2
        if f(m) < 0:
            a = m
        else:
            b = m
    # theta^k intervals
    ta, tb = 7 * a / (1 + a), 7 * b / (1 + b)
    theta_floor = {}
    for k in range(1, 11):
        hi = tb ** k
        fl = hi.numerator // hi.denominator
        theta_floor[k] = fl
    print("floor(theta(C7)^k):", theta_floor)
    # proven integer upper bounds U(k) on alpha(C7^k)
    U = {1: 3, 2: 10}
    for k in range(3, 11):
        U[k] = theta_floor[k]
    L = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1118}
    rows = []
    for part in partitions(10):
        ceil = 1
        for k in part:
            ceil *= U[k]
        realized = 1
        ok = True
        for k in part:
            if k in L:
                realized *= L[k]
            else:
                ok = False
        rows.append({"blocks": list(part), "proven_ceiling": ceil,
                     "proven_ceiling_below_threshold": bool(ceil < 135093),
                     "realized_seed_product": realized if ok else None})
    rows.sort(key=lambda r: r["proven_ceiling"])
    below = [r for r in rows if r["proven_ceiling_below_threshold"]]
    print("total compositions:", len(rows), "with proven ceiling < 135093:", len(below))
    for r in rows[:12]:
        print(r["blocks"], "ceiling", r["proven_ceiling"], "realized", r["realized_seed_product"])
    print("...")
    for r in rows[-6:]:
        print(r["blocks"], "ceiling", r["proven_ceiling"], "realized", r["realized_seed_product"])
    out = {"theta_floor": theta_floor, "U_alpha_upper": U, "L_seed_lower": L,
           "threshold_d10": 135093, "rows": rows}
    with open(W + "/block_family_ceilings.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print("wrote block_family_ceilings.json")


if __name__ == "__main__":
    main()
