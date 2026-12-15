"""Thm S6-8' (all n): find a potential phi on subsets X of Z5 with
  (P1) |{i : A_tau(i) ∩ X != ∅}| <= phi(X)                  for every maximal map tau, every X,
  (P2) sum_{i in Z7} phi(X ∩ A_tau(i)) <= 3 phi(X)           for every maximal map tau, every X,
  phi(∅) = 0. Then by induction c_n[X] <= 3^{n-1} phi(X) for every n (c_n = coverage vectors of the exact
recursion; non-maximal maps are dominated). LP: minimise phi(Z5). Verify the optimum EXACTLY in rationals."""
import itertools, json
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
E = {(x, (x + 1) % 7) for x in range(7)} | {((x + 1) % 7, x) for x in range(7)}
def ind(S): return not any((x, y) in E for x in S for y in S)
IND = [frozenset(S) for k in range(4) for S in itertools.combinations(range(7), k) if ind(S)]
def valid(t): return all(ind(t[a] | t[(a + 1) % 5]) for a in range(5))
MX = [t for t in itertools.product(IND, repeat=5) if valid(t) and
      all(not valid(t[:a] + (t[a] | {x},) + t[a + 1:]) for a in range(5) for x in range(7) if x not in t[a])]
AS = [[sum(1 << a for a in range(5) if i in t[a]) for i in range(7)] for t in MX]
rows, rhs = [], []
lb = [0] * 32
for A in AS:
    for X in range(1, 32):
        r = [0] * 32
        for i in range(7):
            r[X & A[i]] += 1
        r[X] -= 3
        rows.append(r); rhs.append(0)
        lb[X] = max(lb[X], sum(1 for i in range(7) if X & A[i]))
bounds = [(0, 0)] + [(lb[X], None) for X in range(1, 32)]
c = [0] * 32; c[31] = 1
res = linprog(c, A_ub=np.array(rows), b_ub=rhs, bounds=bounds, method="highs")
print("LP status", res.status, "min phi(Z5) =", res.fun)
# exact verification of a rounded rational solution
phi = [Fraction(x).limit_denominator(1000) for x in res.x]
ok1 = all(phi[X] >= lb[X] for X in range(32)) and phi[0] == 0
ok2 = all(sum(Fraction(v) * phi[X] for X, v in enumerate(r)) <= 0 for r in rows)
print(json.dumps({"phi(Z5)": str(phi[31]), "P1_exact": ok1, "P2_exact": ok2,
                  "phi": {format(X, "05b"): str(phi[X]) for X in range(32)}}))
