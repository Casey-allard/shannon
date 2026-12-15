"""Seat T: ONE-ZONE blocked (s) vs plain (s=1) codes on P* at finite zone length m = s*M, exact integer weights.
Graph = all-length relation from t_colour_code.build (one-light super-letters), so the code is valid at every length;
weights: prod(light super-letter weights) * h_{M-l}(gap super-letter weights); plus the plain V-only all-B tail at
levels L+1..m (compatible with every word having <= L lights).  Solver: CP-SAT (if small) or ILS lower bound.
usage: t_colour_pstar.py s M L method(cpsat|ils) secs_or_iters [export.txt]"""
import sys, math, itertools, time
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_colour_code import build
from t_mwis import mwis_ils
W = dict(B=359, A=19, V=8, H=8, D=348)


def hpoly(vals, n):
    dp = [1] + [0] * n
    for v in vals:
        for k in range(1, n + 1):
            dp[k] += v * dp[k - 1]
    return dp[n]


def wsuper(x):
    p = 1
    for c in x.upper():
        p *= W[c]
    return p


def main():
    s, M, L, method, budget = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], float(sys.argv[5])
    m = s * M
    lv, A, names = build(s, L)
    wts = []
    for nm, l in zip(names, lv):
        parts = nm.split("|"); g = parts[0::2]; lam = parts[1::2]
        wts.append(0 if l > M else int(np.prod([wsuper(x) for x in lam], dtype=object)) * hpoly([wsuper(x) for x in g], M - l))
    tail = sum(math.comb(m, l) * 8 ** l * 359 ** (m - l) for l in range(L + 1, m + 1))
    keep = [i for i in range(len(wts)) if wts[i] > 0]
    A2 = A[np.ix_(keep, keep)]; w2 = [wts[i] for i in keep]
    t0 = time.time()
    if method == "cpsat":
        from ortools.sat.python import cp_model
        sc = max(w2) / 1e12
        md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in w2]
        for i, j in np.argwhere(np.triu(A2, 1)):
            md.AddBoolOr([x[i].Not(), x[j].Not()])
        md.Maximize(sum(int(round(w2[i] / sc)) * x[i] for i in range(len(w2))))
        sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = budget; sv.parameters.num_workers = 2
        st = sv.Solve(md); sol = [i for i in range(len(w2)) if sv.Value(x[i])]; status = sv.StatusName(st)
    else:
        sol, _ = mwis_ils(np.array(w2, float) / max(w2), A2, iters=int(budget)); status = "ILS"
    assert not A2[np.ix_(sol, sol)].any()
    tot = sum(w2[i] for i in sol) + tail
    print(f"P* s={s} M={M} m={m} L={L}: {len(keep)} patterns; weight {tot} rate {tot ** (1/m):.6f} ({status}, "
          f"{time.time()-t0:.0f}s); levels used {np.bincount(np.array(lv)[keep][sol], minlength=L+1).tolist()}", flush=True)
    print("  ", [names[keep[i]] for i in sol])
    if len(sys.argv) > 6:
        with open(sys.argv[6], "w") as fh:
            fh.write(f"# P* one-zone blocked code s={s} M={M} L={L} (+ V-only all-B tail levels {L+1}..{m}) weight={tot}\n")
            for i in sol:
                parts = names[keep[i]].split("|"); g = [p.upper() for p in parts[0::2]]; lam = [p.upper() for p in parts[1::2]]
                l = len(lam)
                for sup in itertools.combinations(range(M), l):
                    w = []; j = 0
                    for t in range(M):
                        if j < l and sup[j] == t: w.append(lam[j]); j += 1
                        else: w.append(g[j])
                    fh.write("".join(w) + "\n")
            for l in range(L + 1, m + 1):
                for sup in itertools.combinations(range(m), l):
                    fh.write("".join("V" if t in sup else "B" for t in range(m)) + "\n")


if __name__ == "__main__":
    main()
