"""Exact minimum hitting set for the P3-star monomial-degeneration hypergraph.

Hyperedges E_D = D minus diagonal triples for all 8470 feasible 4-matchings D.
A support O of off-diagonal triples admits NO monomial <4>-degeneration via our
coordinate-weight construction iff O contains no hyperedge E_D, i.e. iff
Z = (56 off-diag triples) \\ O is a hitting set of all hyperedges.
We solve min |Z| exactly by ILP (HiGHS via scipy.optimize.milp).
"""
import sys
sys.dont_write_bytecode = True
import os, json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
P = 7
with open(os.path.join(HERE, "..", "outputs", "p3_degeneration_matchings.json")) as fh:
    data = json.load(fh)
Ds = [[tuple(t) for t in D] for D in data["D"]]
offdiag = []
for a in range(P):
    for b in [(a - 1) % P, a, (a + 1) % P]:
        for c in [(a - 1) % P, a, (a + 1) % P]:
            if not (a == b == c):
                offdiag.append((a, b, c))
offdiag = sorted(set(offdiag))
he = sorted(set(frozenset(t for t in D if not (t[0] == t[1] == t[2])) for D in Ds),
            key=lambda e: (len(e), sorted(e)))
idx = {t: i for i, t in enumerate(offdiag)}
A = np.zeros((len(he), len(offdiag)))
for r, e in enumerate(he):
    for t in e:
        A[r, idx[t]] = 1
res = milp(c=np.ones(len(offdiag)), integrality=np.ones(len(offdiag)),
           bounds=Bounds(0, 1),
           constraints=LinearConstraint(A, lb=np.ones(len(he)), ub=np.full(len(he), np.inf)))
assert res.status == 0, res.message
Z = [offdiag[i] for i in range(len(offdiag)) if res.x[i] > 0.5]
O = [t for t in offdiag if t not in set(Z)]
assert not any(e <= set(O) for e in he)
print("hyperedges", len(he), "sizes", {k: sum(1 for e in he if len(e) == k) for k in range(1, 5)})
print("min hitting set |Z| =", len(Z), " max degeneration-free |O| =", len(O))
forced = sorted(set().union(*[set(e) for e in he if len(e) == 1]))
print("forced zeros (singleton hyperedges):", len(forced))
out = os.path.join(HERE, "..", "outputs", "p3_hitting_set.json")
with open(out, "w") as fh:
    json.dump({"min_hitting_set_size": len(Z), "num_hyperedges": len(he),
               "forced_zeros": len(forced),
               "Z": [list(t) for t in Z], "O_max_degeneration_free": [list(t) for t in O]}, fh, indent=1)
print("wrote", out)
