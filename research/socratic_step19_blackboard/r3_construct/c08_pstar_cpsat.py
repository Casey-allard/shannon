"""r3 constructor c08: weighted pentagon codes, alpha_w(C5[w]^m) by CP-SAT with product-clique constraints.
Letters 0..4 around the cycle; default w = P* = (B359, A19, V8, H8, D'348).
Optional hint file (one word per line, letters BAVHD) used as a solution hint.
usage: c08_pstar_cpsat.py m time [weights comma] [hint] [out]
"""
import sys, itertools, math
from ortools.sat.python import cp_model

L = "BAVHD"


def main():
    m = int(sys.argv[1]); T = float(sys.argv[2])
    w = [int(t) for t in sys.argv[3].split(",")] if len(sys.argv) > 3 and sys.argv[3] != "-" else [359, 19, 8, 8, 348]
    hint = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != "-" else None
    out = sys.argv[5] if len(sys.argv) > 5 else None
    words = list(itertools.product(range(5), repeat=m))
    idx = {x: i for i, x in enumerate(words)}
    wt = [math.prod(w[a] for a in x) for x in words]
    M = cp_model.CpModel()
    v = [M.NewBoolVar("") for _ in words]
    for edges in itertools.product(range(5), repeat=m):
        cl = [idx[tuple((e + d) % 5 for e, d in zip(edges, ds))] for ds in itertools.product((0, 1), repeat=m)]
        M.AddAtMostOne([v[i] for i in cl])
    M.Maximize(sum(wt[i] * v[i] for i in range(len(words))))
    if hint:
        with open(hint) as f:
            hs = set(tuple(L.index(c) for c in l.split()[0]) for l in f if l.strip())
        for i, x in enumerate(words):
            M.AddHint(v[i], 1 if x in hs else 0)
    S = cp_model.CpSolver(); S.parameters.max_time_in_seconds = T; S.parameters.num_workers = 8
    st = S.Solve(M)
    code = [words[i] for i in range(len(words)) if S.Value(v[i])]
    W = sum(math.prod(w[a] for a in x) for x in code)
    print("m", m, "w", w, S.StatusName(st), "W", W, "bound", S.BestObjectiveBound(), "rate", W ** (1 / m), "words", len(code))
    if out:
        with open(out, "w") as f:
            for x in code:
                f.write("%s %d\n" % ("".join(L[a] for a in x), math.prod(w[a] for a in x)))


if __name__ == "__main__":
    main()
