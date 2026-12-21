"""Enumerate all feasible coordinate-weight monomial <4>-degeneration 4-matchings
D for the maximal 77-support family F357={3,5,7}.

A monomial degeneration with weights alpha,beta,gamma (per mode, per vertex) has
leading support = minimisers of w(a,b,c)=alpha_a+beta_b+gamma_c over the support.
A 4-matching D is feasible iff the linear system
     w(d) = 0        for d in D
     w(s) >= 1       for s in support minus D
is feasible.  We canonicalise D under the 28 symmetry actions (D7 vertices plus
mode swap 0<->1, which preserves F357; reflection v->-v and translations) and
solve one LP per orbit representative; feasibility is invariant under the group.
Because F367 and F567 are mode-swap isomorphic to F357 their feasible sets are
obtained by the same coordinate permutation.

Outputs: outputs/enum77_F357.json with counts, orbit representatives, weights
(read from LP solutions/free-vertex extension) and full feasible D list.
"""
import sys
sys.dont_write_bytecode = True
import os, json, time
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib77 import P, support, offdiag, matching4s, canon_D, dihedral_actions, FAMILIES, mask

OUT = os.path.join(HERE, "..", "outputs")
FAM = "F357"
SUPP = support(FAM)
SUPP_INDEX = {t: i for i, t in enumerate(SUPP)}
NSUP = len(SUPP)
# variables: alpha(7), beta(7), gamma(7), delta  => 22
NAB = 21

def build_constraints(D):
    Dset = set(D)
    Aeq = np.zeros((len(D), NSUP + 1))
    for r, t in enumerate(D):
        Aeq[r, 0*7 + t[0]] = 1
        Aeq[r, 1*7 + t[1]] = 1
        Aeq[r, 2*7 + t[2]] = 1
    beq = np.zeros(len(D))
    Aub = np.zeros((NSUP - len(D), NSUP + 1))
    r = 0
    for t in SUPP:
        if t in Dset: continue
        Aub[r, 0*7 + t[0]] = -1
        Aub[r, 1*7 + t[1]] = -1
        Aub[r, 2*7 + t[2]] = -1
        Aub[r, NSUP] = 1.0
        r += 1
    return Aeq, beq, Aub, np.zeros(Aub.shape[0])

def solve_D(D):
    Aeq, beq, Aub, bub = build_constraints(D)
    c = np.zeros(NSUP + 1); c[NSUP] = -1.0
    bounds = [(None, None)] * NSUP + [(0, 1)]
    res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
    if res.status == 0 and res.x[NSUP] > 1e-7:
        return res.x[:NAB].reshape(3, P), float(res.x[NSUP])
    return None

def main():
    t0 = time.time()
    ms = matching4s(SUPP)
    print("F357 4-matchings:", len(ms), flush=True)
    acts = dihedral_actions()
    reps = {}
    for D in ms:
        reps.setdefault(canon_D(D, acts), D)
    print("orbit reps:", len(reps), "time", round(time.time()-t0, 1), flush=True)
    # verify D orbits exactly
    feasible_D = set()
    weights = {}
    nfeas = 0
    rep_list = sorted(reps.keys())
    for idx, key in enumerate(rep_list):
        D = reps[key]
        sol = solve_D(D)
        if sol is None:
            continue
        nfeas += 1
        W, delta = sol
        # generate orbit of feasible D
        for cst in range(P):
            for sgn in (1, -1):
                for perm in [(0, 1, 2), (1, 0, 2)]:
                    nd = tuple(sorted(tuple((sgn*t[perm[i]] + cst) % P for i in range(3)) for t in D))
                    feasible_D.add(nd)
        weights[str(key)] = {"D": [list(t) for t in D],
                        "weights": [[float(x) for x in row] for row in W],
                        "margin": delta}
        if nfeas % 200 == 0:
            print("  feasible reps", nfeas, "index", idx, "time", round(time.time()-t0, 1), flush=True)
    print("feasible orbit reps:", nfeas, "of", len(rep_list), flush=True)
    # sanity: every orbit member is a valid matching in support
    for D in feasible_D:
        assert len(set(t[0] for t in D)) == 4 and len(set(t[1] for t in D)) == 4 and len(set(t[2] for t in D)) == 4
        assert all(t in set(SUPP) for t in D)
    print("total feasible D in F357:", len(feasible_D), flush=True)
    # save compact full list and rep weights
    out = {"family": FAM, "masks": sorted(FAMILIES[FAM]),
           "support_size": len(SUPP), "num_4_matchings": len(ms),
           "num_orbit_reps": len(rep_list), "num_feasible_orbit_reps": nfeas,
           "num_feasible_D": len(feasible_D),
           "representative_weights": weights,
           "feasible_D": [list(t) for t in map(list, sorted(feasible_D))]}
    with open(os.path.join(OUT, "enum77_F357.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("wrote enum77_F357.json, time", round(time.time()-t0, 1), flush=True)

if __name__ == "__main__":
    main()
