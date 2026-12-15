#!/usr/bin/env python3
"""AC9: max-weight code inside a structured PP-type candidate family on R-hat^m.

Letters as in AC8 (Q pentagon 0..4 with weights 37,26,8,8,19; fillers u,o of weight 290).
Candidates: (J, q, f) with J any subset, q in Q^J from ANY pairing of J into Shannon pairs
{(i,3i)} or {(i,2i)} (+ single letter in {0,2,3} if |J| odd), and filler word f constant
on [m]\\J equal to 'o' or 'u'.  Exact MWIS by CP-SAT (pairwise conflicts).
Compares the optimum with the PP prediction  sum_j C(m,j) alpha_w(Q^j) 290^{m-j}.
"""
import itertools
import math
import sys
import time

from ortools.sat.python import cp_model

W = {0: 37, 1: 26, 2: 8, 3: 8, 4: 19}
AQ = {0: 1, 1: 45, 2: 2089, 3: 94453}


def sep(x, y):
    if x == y:
        return False
    if isinstance(x, int) and isinstance(y, int):
        return (x - y) % 5 not in (1, 4)
    if isinstance(x, str) and isinstance(y, str):
        return False
    xq, xf = (x, y) if isinstance(x, int) else (y, x)
    return (xq != 0) if xf == "u" else (xq in (0, 2, 3))


def pairings(J):
    J = list(J)
    if len(J) <= 1:
        yield [], (J[0] if J else None)
        return
    if len(J) % 2 == 1:
        for i in range(len(J)):
            rest = J[:i] + J[i + 1:]
            for p, _ in pairings(rest):
                yield p, J[i]
        return
    a = J[0]
    for i in range(1, len(J)):
        rest = J[1:i] + J[i + 1:]
        for p, _ in pairings(rest):
            yield [(a, J[i])] + p, None


def candidates(m):
    out = set()
    S2 = [(i, (2 * i) % 5) for i in range(5)]
    S3 = [(i, (3 * i) % 5) for i in range(5)]
    for k in range(m + 1):
        for J in itertools.combinations(range(m), k):
            for prs, lone in pairings(J):
                for codes in itertools.product((S2, S3), repeat=len(prs)):
                    for ch in itertools.product(*codes):
                        q = {}
                        for (a, b), (x, y) in zip(prs, ch):
                            q[a], q[b] = x, y
                        for z in ((0, 2, 3) if lone is not None else (None,)):
                            if z is not None:
                                q[lone] = z
                            for f in ("o", "u"):
                                out.add(tuple(q[j] if j in q else f for j in range(m)))
    return sorted(out, key=str)


def main():
    ms = [int(a) for a in sys.argv[1:]] or [3, 4, 5]
    for m in ms:
        t0 = time.time()
        C = candidates(m)
        wt = [math.prod(290 if isinstance(x, str) else W[x] for x in w) for w in C]
        mdl = cp_model.CpModel()
        x = [mdl.NewBoolVar("") for _ in C]
        ncon = 0
        for a, b in itertools.combinations(range(len(C)), 2):
            if not any(sep(p, q) for p, q in zip(C[a], C[b])):
                mdl.AddBoolOr([x[a].Not(), x[b].Not()])
                ncon += 1
        mdl.Maximize(sum(w_ * v for w_, v in zip(wt, x)))
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 900
        s.parameters.num_workers = 16
        st = s.Solve(mdl)
        val = int(round(s.ObjectiveValue()))
        code = [C[i] for i in range(len(C)) if s.Value(x[i])]
        assert all(any(sep(p, q) for p, q in zip(a, b)) for a, b in itertools.combinations(code, 2))
        pp = sum(math.comb(m, j) * AQ.get(j, 0) * 290 ** (m - j) for j in range(m + 1)) if m <= 3 else None
        print(f"m={m}: cands={len(C)} conflicts={ncon} status={s.StatusName(st)} best={val} "
              f"-> {val ** (1 / m):.6f} (ub {s.BestObjectiveBound() ** (1 / m):.6f}) PP={pp} "
              f"[{time.time() - t0:.0f}s]")
        sys.stdout.flush()


if __name__ == "__main__":
    sys.exit(main())
