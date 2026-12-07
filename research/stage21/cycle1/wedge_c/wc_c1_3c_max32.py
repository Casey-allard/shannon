#!/usr/bin/env python3
"""Stage 21 C1 Wedge C, Strike 3C kill-switch.

Question: does every independent 32-set of C_7^3 extend to an independent 33-set?
(The d=3 holonomy proof of alpha(C_7^3)<=33 used rigidity of MAXIMUM 10-sets of C_7^2;
 in Case III of alpha(C_7^4)=112 every 2-band is a 32-set = alpha(C_7^3)-1.)

Method: find 33-ISs with CP-SAT, then do 2-out/1-in swaps (and 3-out/2-in) and test maximality.
A 32-IS is 'non-extendable' iff no vertex of Z_7^3 is outside its closed neighbourhood.
Additionally test whether a non-extendable 32-set splits as two disjoint 16-sets S,S' (trivially
any partition works for the band condition; we also report whether one can choose each half
to be a 16-slice compatible with a 4D Case-III neighbour, i.e. we just output the set).
Output: wc_c1_3c_max32.json
"""
import itertools, json, random, sys
from ortools.sat.python import cp_model

N = 7
D = 3
V = list(itertools.product(range(N), repeat=D))
idx = {v: i for i, v in enumerate(V)}
OFF = [o for o in itertools.product((-1, 0, 1), repeat=D) if any(o)]
NB = [[idx[tuple((v[k] + o[k]) % N for k in range(D))] for o in OFF] for v in V]


def is_indep(S):
    s = set(S)
    return all(u not in s for x in S for u in NB[x])


def extenders(S):
    """vertices not in S with no neighbour in S"""
    s = set(S)
    blocked = set(s)
    for x in S:
        blocked.update(NB[x])
    return [v for v in range(len(V)) if v not in blocked]


def find_33(seed, forbid=None):
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(V))]
    # box cliques {0,1}^3 + t : at most one
    for t in V:
        cl = [idx[tuple((t[k] + b[k]) % N for k in range(D))] for b in itertools.product((0, 1), repeat=D)]
        m.Add(sum(x[i] for i in cl) <= 1)
    m.Add(sum(x) == 33)
    m.Add(x[0] == 1)
    if forbid:
        for F in forbid:
            m.Add(sum(x[i] for i in F) <= 32)
    s = cp_model.CpSolver()
    s.parameters.num_workers = 8
    s.parameters.random_seed = seed
    s.parameters.max_time_in_seconds = 60
    r = s.Solve(m)
    if r in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return [i for i in range(len(V)) if s.Value(x[i])]
    return None


def main():
    random.seed(1)
    found = []
    sets33 = []
    for seed in range(4):
        S = find_33(seed, forbid=sets33)
        if S is None:
            continue
        assert len(S) == 33 and is_indep(S)
        sets33.append(S)
    print("33-sets found:", len(sets33), flush=True)
    for S in sets33:
        Sset = set(S)
        # 2-out / 1-in swaps
        for a, b in itertools.combinations(S, 2):
            common = set(NB[a]) & set(NB[b])
            rest = Sset - {a, b}
            for c in common:
                if c in Sset:
                    continue
                if any(u in rest for u in NB[c]):
                    continue
                T = sorted(rest | {c})
                if not extenders(T):
                    found.append(T)
                    break
            if len(found) >= 5:
                break
        if len(found) >= 5:
            break
    res = {
        "question": "every independent 32-set of C_7^3 extends to a 33-set?",
        "answer": "NO" if found else "no counterexample found by 2-out/1-in",
        "n_nonextendable_found": len(found),
        "witnesses": [[list(V[i]) for i in T] for T in found],
        "seed_33_sets": [[list(V[i]) for i in S] for S in sets33[:1]],
    }
    for T in found:
        assert len(T) == 32 and is_indep(T) and not extenders(T)
    json.dump(res, open(__file__.replace(".py", ".json"), "w"), indent=1)
    print(res["answer"], len(found))


if __name__ == "__main__":
    main()
