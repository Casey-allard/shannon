"""Exact-ish enumeration of monomial <4> degeneration 4-matchings for the three
77-support maximal sound families on C7.

A 4-matching D of allowed triples (distinct coordinates in each mode) admits
coordinate weights w(a,b,c)=alpha_a+beta_b+gamma_c with w=0 on D and w>=1 on all
other allowed triples iff it is a feasible degeneration matching.  Enumerate all
4-matchings for family {3,5,7}, quotient by its symmetry group D7 x S2 (order 28),
test each orbit representative by LP (HiGHS), expand feasible orbits.
"""
import sys, os, json, itertools, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))
N = 7
FAMILIES = {
    "357": {3, 5, 7},
    "367": {3, 6, 7},
    "567": {5, 6, 7},
}

def adj(a, b):
    return a == b or (a - b) % N in (1, N - 1)

def mask(t):
    return sum((1 << i) for i, (a, b) in enumerate([(0, 1), (0, 2), (1, 2)])
               if adj(t[a], t[b]))

def support(fam):
    ms = FAMILIES[fam]
    return sorted(t for t in itertools.product(range(N), repeat=3) if mask(t) in ms)

def sym_images(D):
    """All images of D under D7 (vertex dihedral) and optional coordinate swap 0<->1."""
    out = set()
    for s in (1, -1):
        for c in range(N):
            def g(v):
                return (s * v + c) % N
            for swap in (False, True):
                if swap:
                    im = tuple(sorted((g(t[1]), g(t[0]), g(t[2])) for t in D))
                else:
                    im = tuple(sorted((g(t[0]), g(t[1]), g(t[2])) for t in D))
                out.add(im)
    return out

def gen_matchings(fam):
    S = support(fam)
    Sset = set(S)
    P = {a: [(b, c) for b in range(N) for c in range(N) if (a, b, c) in Sset]
         for a in range(N)}
    Ds = set()
    for A in itertools.combinations(range(N), 4):
        for comb in itertools.product(*[P[a] for a in A]):
            bs = [x[0] for x in comb]
            cs = [x[1] for x in comb]
            if len(set(bs)) == 4 and len(set(cs)) == 4:
                D = tuple(sorted((a, comb[i][0], comb[i][1]) for i, a in enumerate(A)))
                Ds.add(D)
    return Ds, P

def lp_feasible(D, S):
    Sset = set(S)
    Dset = set(D)
    Aeq = []
    for t in D:
        r = [0] * 21
        r[t[0]] = 1; r[N + t[1]] = 1; r[2 * N + t[2]] = 1
        Aeq.append(r)
    beq = [0] * len(D)
    Aub = []
    bub = []
    for t in S:
        if t in Dset:
            continue
        r = [0] * 21
        r[t[0]] = -1; r[N + t[1]] = -1; r[2 * N + t[2]] = -1
        Aub.append(r); bub.append(-1)
    res = linprog(c=[0.0] * 21,
                  A_ub=np.array(Aub, dtype=float), b_ub=np.array(bub, dtype=float),
                  A_eq=np.array(Aeq, dtype=float), b_eq=np.array(beq, dtype=float),
                  bounds=[(None, None)] * 21, method="highs")
    return res

def integer_witness(D, S, cap=200):
    """Try to get an exact integer weight witness via MILP; verify exactly."""
    Sset = set(S); Dset = set(D)
    rows = []; lo = []; hi = []
    for t in S:
        r = [0] * 21
        r[t[0]] = 1; r[N + t[1]] = 1; r[2 * N + t[2]] = 1
        rows.append(r)
        if t in Dset:
            lo.append(0); hi.append(0)
        else:
            lo.append(1); hi.append(cap)
    A = np.array(rows, dtype=float)
    cons = [LinearConstraint(A, np.array(lo, dtype=float), np.array(hi, dtype=float))]
    res = milp(c=np.zeros(21), constraints=cons, integrality=np.ones(21),
               bounds=Bounds(-cap, cap))
    if not res.success:
        return None
    w = [int(round(x)) for x in res.x]
    # exact verification
    for t in S:
        v = w[t[0]] + w[N + t[1]] + w[2 * N + t[2]]
        if t in Dset:
            if v != 0: return None
        else:
            if v <= 0: return None
    return w

def main():
    t0 = time.time()
    res = {}
    for fam in ["357", "367", "567"]:
        S = support(fam)
        res[fam] = {"support_size": len(S), "offdiag_count": len(S) - 7,
                    "masks": sorted(set(mask(t) for t in S))}
    # full enumeration for 357
    S = support("357")
    Ds, P = gen_matchings("357")
    print("357 matchings total:", len(Ds), "time", round(time.time() - t0, 2), flush=True)
    # canonical orbits
    orbits = {}
    for D in Ds:
        canon = min(sym_images(D))
        orbits.setdefault(canon, []).append(D)
    reps = sorted(orbits)
    print("orbits:", len(reps), "time", round(time.time() - t0, 2), flush=True)
    feasible_reps = []
    infeasible_reps = []
    violations = 0
    for idx, D in enumerate(reps):
        r = lp_feasible(D, S)
        if r.success:
            # exact integer verification every feasible rep (small MILP)
            w = integer_witness(D, S)
            if w is None:
                violations += 1
                infeasible_reps.append(D)
            else:
                feasible_reps.append(D)
        else:
            infeasible_reps.append(D)
        if (idx + 1) % 500 == 0:
            print("  lp", idx + 1, "feasible", len(feasible_reps),
                  "time", round(time.time() - t0, 1), flush=True)
    print("LP feasible reps", len(feasible_reps), "of", len(reps),
          "integer-witness violations", violations,
          "time", round(time.time() - t0, 2), flush=True)
    # expand feasible orbits
    allD = set()
    for D in feasible_reps:
        allD.update(sym_images(D))
    print("total feasible D (357):", len(allD), flush=True)
    diag = set((v, v, v) for v in range(N))
    hist = {}
    E = set()
    for D in allD:
        nd = sum(1 for t in D if t in diag)
        hist[nd] = hist.get(nd, 0) + 1
        E.add(frozenset(t for t in D if t not in diag))
    sizes = {}
    for e in E:
        sizes[len(e)] = sizes.get(len(e), 0) + 1
    res["357"].update({
        "total_matchings": len(Ds), "orbits": len(reps),
        "feasible_reps": len(feasible_reps),
        "total_feasible_D": len(allD),
        "diag_count_hist": {str(k): v for k, v in sorted(hist.items())},
        "n_hyperedges_E_D": len(E),
        "hyperedge_sizes": {str(k): v for k, v in sorted(sizes.items())},
    })
    # save D list and edges for later
    with open(os.path.join(OUT, "matchings77_357.json"), "w") as f:
        json.dump({"total": len(allD), "D": [[list(t) for t in D] for D in sorted(allD)],
                   "hist": {str(k): v for k, v in sorted(hist.items())},
                   "hyperedge_sizes": {str(k): v for k, v in sorted(sizes.items())}}, f)
    # other two families: mode permutations mapping 357 to them
    # swap coords 1<->2 maps {3,5,7} to {3,6,7}; swap coords 0<->2 maps {3,5,7} to {5,6,7}
    perms = {"367": (0, 2, 1), "567": (2, 1, 0)}
    for fam, perm in perms.items():
        Sf = support(fam)
        # verify mapped support
        mappedS = set(tuple(t[perm[i]] for i in range(3)) for t in S)
        assert mappedS == set(Sf), (fam, len(mappedS), len(Sf), sorted(mappedS ^ set(Sf))[:5])
        Df = []
        for D in sorted(allD):
            Dp = tuple(sorted(tuple(t[perm[i]] for i in range(3)) for t in D))
            Df.append(Dp)
        Ef = set(frozenset(t for t in D if t not in diag) for D in Df)
        hf = {}
        for D in Df:
            nd = sum(1 for t in D if t in diag); hf[nd] = hf.get(nd, 0) + 1
        sf = {}
        for e in Ef:
            sf[len(e)] = sf.get(len(e), 0) + 1
        res[fam].update({
            "total_matchings": len(Ds), "orbits": len(reps),
            "total_feasible_D": len(Df),
            "diag_count_hist": {str(k): v for k, v in sorted(hf.items())},
            "n_hyperedges_E_D": len(Ef),
            "hyperedge_sizes": {str(k): v for k, v in sorted(sf.items())},
            "isomorphic_perm": list(perm),
        })
        with open(os.path.join(OUT, f"matchings77_{fam}.json"), "w") as f:
            json.dump({"total": len(Df), "D": [[list(t) for t in D] for D in sorted(Df)],
                       "hist": {str(k): v for k, v in sorted(hf.items())},
                       "hyperedge_sizes": {str(k): v for k, v in sorted(sf.items())}}, f)
    # hitting sets for each family
    for fam in ["357", "367", "567"]:
        with open(os.path.join(OUT, f"matchings77_{fam}.json")) as f:
            dat = json.load(f)
        Ds_f = [[tuple(t) for t in D] for D in dat["D"]]
        OFF = [t for t in support(fam) if t not in diag]
        idx = {t: i for i, t in enumerate(OFF)}
        E = sorted(set(frozenset(t for t in D if t not in diag) for D in Ds_f),
                   key=lambda e: (len(e), sorted(e)))
        m = len(E); n = len(OFF)
        A = lil_matrix((m, n))
        for r, e in enumerate(E):
            for t in e:
                A[r, idx[t]] = 1
        A = A.tocsr()
        # minimum hitting set (integer Z)
        sol = milp(np.ones(n), constraints=LinearConstraint(A, np.ones(m), np.inf * np.ones(m)),
                   integrality=np.ones(n), bounds=Bounds(0, 1))
        if sol.success:
            Z = [OFF[i] for i in range(n) if sol.x[i] > 0.5]
            # complement max escape support: check independent
            O = [t for t in OFF if t not in set(Z)]
            okhit = all(bool(e & set(Z)) for e in E)
            res[fam]["min_hitting_size"] = int(round(sol.fun))
            res[fam]["max_escape_offdiag"] = len(O)
            res[fam]["Z_hits_all"] = okhit
            res[fam]["min_hitting_status"] = sol.message
            res[fam]["Z_example"] = [list(t) for t in Z]
            res[fam]["O_example"] = [list(t) for t in O]
        else:
            res[fam]["min_hitting_status"] = sol.message
        print(fam, "hitting", res[fam].get("min_hitting_size"), "max escape",
              res[fam].get("max_escape_offdiag"), flush=True)
    res["timing_sec"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "enum77_results.json"), "w") as f:
        json.dump(res, f, indent=1)
    print("wrote enum77_results.json", res["timing_sec"])

if __name__ == "__main__":
    main()
