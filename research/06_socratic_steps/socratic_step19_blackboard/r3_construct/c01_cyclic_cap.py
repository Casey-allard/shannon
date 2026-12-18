"""r3 constructor c01: exact optimum of Q^s codes (Q = pentagon B-A-V-H-D, weights 37,19,8,8,26)
under a prescribed top function f on [s] (single-pair words with VH at j must have AD at f(j)).
Prints the optimal code and its decomposition by light pattern.
usage: c01_cyclic_cap.py s top   where top is e.g. 1,2,0 (f(0)=1,f(1)=2,f(2)=0) or 'cyc' or 'none'
"""
import sys, itertools
from ortools.sat.python import cp_model

L = "BAVHD"; WQ = [37, 19, 8, 8, 26]


def conf(a, b):
    return a == b or (a - b) % 5 in (1, 4)


def main():
    s = int(sys.argv[1]); spec = sys.argv[2] if len(sys.argv) > 2 else "cyc"
    if spec == "cyc":
        f = [(j + 1) % s for j in range(s)]
    elif spec == "none":
        f = None
    else:
        f = [int(t) for t in spec.split(",")]
    words = list(itertools.product(range(5), repeat=s))
    wt = []
    for x in words:
        p = 1
        for a in x: p *= WQ[a]
        wt.append(p)
    allowed = []
    for x in words:
        ok = True
        if f is not None:
            vh = [j for j in range(s) if x[j] in (2, 3)]
            ad = [j for j in range(s) if x[j] in (1, 4)]
            if len(vh) == 1 and len(ad) == 1 and f[vh[0]] != ad[0]:
                ok = False
        allowed.append(ok)
    idx = [i for i in range(len(words)) if allowed[i]]
    m = cp_model.CpModel()
    v = {i: m.NewBoolVar("x%d" % i) for i in idx}
    # clique-ish constraints: pairwise edges
    pos = {words[i]: i for i in idx}
    nE = 0
    for i in idx:
        x = words[i]
        for y in itertools.product(*[[b for b in range(5) if conf(a, b)] for a in x]):
            j = pos.get(y)
            if j is not None and j > i:
                m.AddBoolOr([v[i].Not(), v[j].Not()]); nE += 1
    m.Maximize(sum(wt[i] * v[i] for i in idx))
    sol = cp_model.CpSolver(); sol.parameters.num_workers = 8; sol.parameters.max_time_in_seconds = float(sys.argv[3]) if len(sys.argv) > 3 else 600
    st = sol.Solve(m)
    code = [words[i] for i in idx if sol.Value(v[i])]
    tot = sum(wt[words.index(x)] if False else 0 for x in [])
    tot = 0
    for x in code:
        p = 1
        for a in x: p *= WQ[a]
        tot += p
    print("s", s, "top", f, "status", sol.StatusName(st), "W", tot, "bound", sol.BestObjectiveBound(), "rate", tot ** (1 / s), "edges", nE)
    for x in sorted(code, key=lambda x: (sum(a != 0 for a in x), x)):
        p = 1
        for a in x: p *= WQ[a]
        print("".join(L[a] for a in x), p)


if __name__ == "__main__":
    main()
