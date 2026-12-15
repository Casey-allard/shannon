#!/usr/bin/env python3
"""AC8: can the pendant-peeling (PP) value be REALISED by an explicit code?  (filler SAT)

Refined port-channel letters (all lift to independent sets of G_678 subset C_7^5):
  Q (pentagon, cyclic 0-1-2-3-4-0):  0=h' (37, a 37-subset of atom tB5'), 1=b1=XH (26),
                                      2=c1=Qa (8), 3=c2=Qb (8), 4=b2=XV (19)
  fillers (weight 290 each):         u = N' (tX05-only atom),  o = h'' (the other 290 of tB5')
  letter separation (distinct & non-adjacent):
     Q-Q: pentagon non-adjacent;  x vs u: x != 0;  x vs o: x in {0,2,3};  u,o: never.
Candidate code ("Shannon-paired PP family", PPF_m): for every J subset [m] (Q-positions),
every q in C_J := product of Shannon pair codes {(i,3i)} on consecutive pairs of sorted J
(+ a single letter in {0,2} on the last position if |J| odd), ONE word whose fillers on
[m]\\J are boolean variables (u/o).  Weight of PPF_m =
     sum_J w(C_J) 290^{m-|J|}  ~  (290 + sqrt(2089))^m = 335.70558^m   (up to poly(m)),
and 32 + 335.70558 = 367.70558 > C23^5 = 367.54938.
Question: is the CNF "every two words are separated" satisfiable?  If yes for all m
(with a uniform rule) then Theta(C_7) >= (32+290+sqrt(2089))^{1/5} = 3.259120... > C23.
"""
import itertools
import math
import sys
import time

from ortools.sat.python import cp_model

W = {0: 37, 1: 26, 2: 8, 3: 8, 4: 19}
SH = [(i, (3 * i) % 5) for i in range(5)]  # Shannon pair code, weight 2089


def qsep(x, y):
    return x != y and (x - y) % 5 not in (1, 4)


def comp(x):
    """filler(s) compatible with Q-letter x: returns set of allowed filler values (True=u, False=o)"""
    s = set()
    if x != 0:
        s.add(True)
    if x in (0, 2, 3):
        s.add(False)
    return s


def family(m, single=(0, 2)):
    words = []
    for k in range(m + 1):
        for J in itertools.combinations(range(m), k):
            pairs = [(J[2 * t], J[2 * t + 1]) for t in range(k // 2)]
            lone = J[-1] if k % 2 else None
            for choice in itertools.product(SH, repeat=len(pairs)):
                base = {}
                for (a, b), (x, y) in zip(pairs, choice):
                    base[a], base[b] = x, y
                for z in (single if lone is not None else (None,)):
                    q = dict(base)
                    if z is not None:
                        q[lone] = z
                    words.append((frozenset(J), q))
    return words


def build(m, single=(0, 2), time_limit=600.0, maximize=False):
    words = family(m, single)
    mdl = cp_model.CpModel()
    f = [{j: mdl.NewBoolVar("") for j in range(m) if j not in J} for (J, q) in words]
    keep = [mdl.NewBoolVar("") for _ in words] if maximize else None
    nclause = 0
    for a, b in itertools.combinations(range(len(words)), 2):
        (J, q), (K, r) = words[a], words[b]
        if any(qsep(q[j], r[j]) for j in J & K):
            continue
        lits = []
        ok = False
        for j in J - K:
            c = comp(q[j])
            if len(c) == 2:
                ok = True
                break
            if c:
                v = f[b][j]
                lits.append(v if True in c else v.Not())
        if ok:
            continue
        for j in K - J:
            c = comp(r[j])
            if len(c) == 2:
                ok = True
                break
            if c:
                v = f[a][j]
                lits.append(v if True in c else v.Not())
        if ok:
            continue
        if maximize:
            lits = lits + [keep[a].Not(), keep[b].Not()]
        if not lits:
            return {"m": m, "status": "TRIVIALLY_UNSAT", "pair": (words[a], words[b])}
        mdl.AddBoolOr(lits)
        nclause += 1
    wt = [math.prod(W[x] for x in q.values()) * 290 ** (m - len(J)) for (J, q) in words]
    if maximize:
        mdl.Maximize(sum(w_ * k_ for w_, k_ in zip(wt, keep)))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_workers = 16
    t0 = time.time()
    st = s.Solve(mdl)
    res = {"m": m, "words": len(words), "clauses": nclause, "status": s.StatusName(st),
           "secs": round(time.time() - t0, 1), "family_weight": sum(wt)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sel = [i for i in range(len(words)) if (not maximize or s.Value(keep[i]))]
        code = []
        for i in sel:
            J, q = words[i]
            code.append(tuple(q[j] if j in J else ("u" if s.Value(f[i][j]) else "o") for j in range(m)))
        res["code"] = code
        res["weight"] = sum(wt[i] for i in sel)
    return res


def verify(code, m):
    """Zero-shared-logic check: letter-level separation of every pair of words."""
    def sep(x, y):
        if x == y:
            return False
        if isinstance(x, int) and isinstance(y, int):
            return (x - y) % 5 not in (1, 4)
        if isinstance(x, str) and isinstance(y, str):
            return False  # u~o, and equal letters never separate
        xq, xf = (x, y) if isinstance(x, int) else (y, x)
        return (xq != 0) if xf == "u" else (xq in (0, 2, 3))
    for a, b in itertools.combinations(code, 2):
        if not any(sep(x, y) for x, y in zip(a, b)):
            return False
    return True


def weight(code):
    return sum(math.prod(290 if isinstance(x, str) else W[x] for x in w) for w in code)


def main():
    ms = [int(a) for a in sys.argv[1:]] or [2, 3, 4, 5, 6]
    for m in ms:
        r = build(m)
        line = f"m={m}: words={r.get('words')} clauses={r.get('clauses')} status={r['status']} t={r.get('secs')}s"
        if "code" in r:
            ok = verify(r["code"], m)
            wgt = weight(r["code"])
            line += (f" verified={ok} weight={wgt} -> {wgt ** (1 / m):.6f} (32+ -> {32 + wgt ** (1 / m):.6f}, "
                     f"rate {(32 + wgt ** (1 / m)) ** 0.2:.9f})")
        print(line)
        sys.stdout.flush()
        if r["status"] in ("INFEASIBLE", "TRIVIALLY_UNSAT"):
            if "pair" in r:
                print("   blocking pair:", r["pair"])
            rr = build(m, maximize=True, time_limit=300.0)
            if "code" in rr:
                ok = verify(rr["code"], m)
                wgt = weight(rr["code"])
                print(f"   max-weight subfamily: status={rr['status']} verified={ok} weight={wgt} "
                      f"-> {wgt ** (1 / m):.6f} (family {rr['family_weight']} -> {rr['family_weight'] ** (1 / m):.6f})")
            sys.stdout.flush()


if __name__ == "__main__":
    sys.exit(main())
