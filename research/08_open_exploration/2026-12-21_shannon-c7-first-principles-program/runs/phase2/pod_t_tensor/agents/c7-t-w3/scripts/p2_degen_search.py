#!/usr/bin/env python3
"""Generalized Laurent 1-PS (integer weight) degeneration search beyond phase-1
4-minimizer matchings. For a candidate T and a weight vector w=(alpha,beta,gamma),
T0 = sum_{t in argmin_supp w(t)} T_t e_t is a degeneration of T. We record exact
integer weights with Q(T0)>=4 certified (4-matching direct, coordinate/block exact,
or Krawczyk/numeric recorded separately)."""
import sys, os, json, time, itertools, random
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p2_lib as L

HERE = Path(__file__).resolve().parent.parent
RUNS = HERE.parents[3]
INV = json.loads((RUNS / "phase1" / "pod_t_tensor" / "agents" / "c7-t-w2" / "outputs" / "phase1_invariants.json").read_text())
FAMS = {"357": "S357", "367": "S367", "567": "S567"}

def build_O34(fam):
    T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for u in range(7):
        T[u][u][u] = Fraction(1)
    for (u,a,b) in INV[fam]["O34"]:
        T[int(u)][int(a)][int(b)] = Fraction(1)
    return T

def support_list(T):
    return [(u,a,b) for u in range(7) for a in range(7) for b in range(7) if T[u][a][b] != 0]

def initial_form(T, supp, alpha, beta, gamma):
    ws = [(alpha[u]+beta[a]+gamma[b], (u,a,b)) for (u,a,b) in supp]
    m = min(w for w,_ in ws)
    D = [t for w,t in ws if w == m]
    return m, D

def is_matching4(D):
    if len(D) != 4: return False
    for mode in range(3):
        if len({t[mode] for t in D}) != 4: return False
    return True

def coord_cert_tensor(T):
    for W in itertools.combinations(range(7), 4):
        ok = True
        for i,u in enumerate(W):
            for j,a in enumerate(W):
                for k,b in enumerate(W):
                    if i==j==k:
                        if T[u][a][b] == 0: ok=False; break
                    elif T[u][a][b] != 0: ok=False; break
                if not ok: break
            if not ok: break
        if ok: return W
    return None

def main():
    rng = random.Random(20261222)
    out = {"meta": {"agent":"c7-t-w3","phase":2,
                    "method":"random integer Laurent 1-PS weights w=(alpha,beta,gamma) in Z^21; T0 = argmin-weight initial form of T; exact integer witness recorded; Q(T0)>=4 certified by 4-matching/coordinate/labeled numeric",
                    "note":"T0 is a degeneration of T via local diagonal maps diag(t^{-w}); hence every degeneration-monotone spectral point phi satisfies phi(T)>=phi(T0), and Q~(T)>=Q~(T0)>=Q(T0). If Q(T0)>=4 certified then Q~(T)>=4 and every admissible H has H(T)>=4."},
           "families": {}}
    # pools of integer weight vectors per mode
    pools = []
    # permutations of 0..6 (5040) plus small-box random and structured
    perms = [tuple(p) for p in itertools.permutations(range(7))]
    pools.append(perms)
    small = [v for v in itertools.product((-2,-1,0,1,2), repeat=7)]
    pools.append(small)
    for fam in ["357","367","567"]:
        T = build_O34(fam); supp = support_list(T)
        t0 = time.time()
        seen = {}
        ntest = 0; n_unique = 0
        best = None
        trials = 0
        target_trials = 40000
        while trials < target_trials:
            # mix sampling strategies
            mode = trials % 4
            if mode == 0:
                alpha = rng.choice(perms); beta = rng.choice(perms); gamma = rng.choice(perms)
            elif mode == 1:
                alpha = rng.choice(small); beta = rng.choice(small); gamma = rng.choice(small)
            elif mode == 2:
                # sparse 0/1 patterns on subsets
                alpha = tuple(rng.randint(0,2) for _ in range(7))
                beta = tuple(rng.randint(0,2) for _ in range(7))
                gamma = tuple(rng.randint(0,2) for _ in range(7))
            else:
                # combine a small random matching-style weights with noise
                alpha = tuple(rng.randint(-3,3) for _ in range(7))
                beta = tuple(rng.randint(-3,3) for _ in range(7))
                gamma = tuple(rng.randint(-3,3) for _ in range(7))
            trials += 1
            m, D = initial_form(T, supp, alpha, beta, gamma)
            key = tuple(sorted(D))
            if key in seen: continue
            seen[key] = True; n_unique += 1
            if len(D) < 4 or len(D) > 12:
                continue
            ntest += 1
            if is_matching4(D):
                rec = {"kind":"4_matching_direct","weights":[list(alpha),list(beta),list(gamma)],"D":[list(t) for t in D],"min_weight":m}
                best = rec; break
            # build T0
            T0 = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
            for (u,a,b) in D: T0[u][a][b] = T[u][a][b]
            W = coord_cert_tensor(T0)
            if W is not None:
                rec = {"kind":"coordinate_certificate","weights":[list(alpha),list(beta),list(gamma)],"D":[list(t) for t in D],"W":list(W),"min_weight":m}
                best = rec; break
            # record interesting D sizes for diagnostics; test numeric D4 only for small sets to save time
            if len(D) <= 6:
                rn, x = L.find_D4_numeric(T0, restarts=1, seed=5, max_nfev=80)
                if rn < 1e-8:
                    rec = {"kind":"numeric_D4_only","weights":[list(alpha),list(beta),list(gamma)],"D":[list(t) for t in D],"numeric_residual":rn,"min_weight":m}
                    if best is None or rec["kind"]!="numeric_D4_only":
                        best = rec
                    # do not break on numeric only unless exact coordinate fails; keep searching for exact
            if trials % 5000 == 0:
                print(fam,"trials",trials,"unique",n_unique,"tested",ntest,"best",best["kind"] if best else None,flush=True)
        out["families"][fam] = {"best": best, "trials": trials, "unique_minimizer_sets": n_unique,
                                "tested_sets": ntest, "seconds": round(time.time()-t0,2)}
        print(fam,"RESULT",best["kind"] if best else None, "Dlen",len(best["D"]) if best else None,"seconds",round(time.time()-t0,2),flush=True)
    with open(HERE/"outputs"/"p2_degen_search.json","w") as f: json.dump(out,f,indent=1)
    print("WROTE p2_degen_search.json")

if __name__ == "__main__":
    main()
