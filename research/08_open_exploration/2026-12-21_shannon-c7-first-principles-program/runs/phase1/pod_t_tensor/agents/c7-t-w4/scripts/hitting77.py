"""Hitting-set / escape-support analysis for feasible monomial <4>-matchings
on the 77-support family F357 (and mode-isomorphic images in F367,F567)."""
import sys
sys.dont_write_bytecode = True
import os, json, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib77 import P, FAMILIES, support, offdiag, mask

OUT = os.path.join(HERE, "..", "outputs")
with open(os.path.join(OUT, "enum77_F357.json")) as fh:
    enum = json.load(fh)
print("loaded feasible D:", enum["num_feasible_D"])
SUPP = support("F357")
supp_set = set(SUPP)
dia = [(v, v, v) for v in range(P)]
Ds = []
for raw in enum["feasible_D"]:
    # handle nested list forms
    D = tuple(sorted(tuple(t) for t in raw))
    assert len(D) == 4
    Ds.append(D)
assert len(Ds) == len(set(Ds))
off = offdiag(SUPP)
idx = {t: i for i, t in enumerate(off)}
hyperedges = set()
for D in Ds:
    E = frozenset(t for t in D if not (t[0] == t[1] == t[2]))
    assert E, "matching entirely true diagonal?!"
    hyperedges.add(E)
hyperedges = sorted(hyperedges, key=lambda e: (len(e), sorted(e)))
print("offdiag triples:", len(off), "distinct hyperedges:", len(hyperedges),
      "sizes:", {k: sum(1 for e in hyperedges if len(e) == k) for k in range(1, 5)})
# diagonal count histogram
hist = {}
for D in Ds:
    nd = sum(1 for t in D if t[0] == t[1] == t[2])
    hist[nd] = hist.get(nd, 0) + 1
print("diagonal-count histogram over D:", hist)
# ILP minimum hitting set
A = np.zeros((len(hyperedges), len(off)))
for r, e in enumerate(hyperedges):
    for t in e:
        A[r, idx[t]] = 1
res = milp(c=np.ones(len(off)), integrality=np.ones(len(off)), bounds=Bounds(0, 1),
           constraints=LinearConstraint(A, lb=np.ones(len(hyperedges)), ub=np.full(len(hyperedges), np.inf)))
print("ILP status", res.status, res.message, "min hitting set =", res.fun)
assert res.status == 0
Z = sorted(off[i] for i in range(len(off)) if res.x[i] > 0.5)
O = sorted(t for t in off if t not in set(Z))
assert all(any(t in set(Z) for t in e) for e in hyperedges)
assert not any(e <= set(O) for e in hyperedges)
forced = sorted(set().union(*[set(e) for e in hyperedges if len(e) == 1]))
print("min |Z| =", len(Z), "max degeneration-free |O| =", len(O), "forced zeros =", len(forced))
# mode-permutation maps of F357 support to F367 and F567
def find_perm(fam):
    allowed = set(support(fam))
    for p in itertools.permutations(range(3)):
        if all(tuple(t[p[i]] for i in range(3)) in allowed for t in SUPP):
            return list(p)
    return None
perm_map = {fam: find_perm(fam) for fam in FAMILIES}
print("support mode-permutation embeddings F357 ->", perm_map)
def map_D_list(perm):
    pl = tuple(perm)
    return sorted(set(tuple(sorted(tuple(t[i] for i in pl) for t in D)) for D in Ds))
out = {"family": "F357", "masks": sorted(FAMILIES["F357"]),
       "num_feasible_D": len(Ds), "diag_count_hist": hist,
       "num_hyperedges": len(hyperedges),
       "offdiag_size": len(off),
       "min_hitting_set_size": int(round(res.fun)),
       "max_degeneration_free_offdiag": len(O),
       "num_forced_zero_offdiag": len(forced),
       "Z_min_hitting": [list(t) for t in Z],
       "O_max_degeneration_free": [list(t) for t in O],
       "mode_permutation_embeddings": {k: v for k, v in perm_map.items() if v is not None},
       "note": "A 77-fitting tensor with offdiag support containing some E_D=minimiser set minus diagonal (all four D entries nonzero and diagonal always nonzero) admits the coordinate-weight monomial degeneration <4> <=_deg T."}
with open(os.path.join(OUT, "hitting77.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print("wrote hitting77.json")
