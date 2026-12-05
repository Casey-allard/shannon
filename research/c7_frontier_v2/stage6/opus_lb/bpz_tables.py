#!/usr/bin/env python3
"""
MILP-optimal BPZ substitution tables for the 7-letter system (opus-lb-architect).

A q-table T maps each letter l to a set T(l) of q-letter words such that
  (i)  words inside T(l) are pairwise separated  (W'_l independent),
  (ii) for sep(l,l'), every word of T(l) is separated from every word of T(l').
Then W'_l = U_{t in T(l)} W_{t1} x ... x W_{tq} is a realisation in C_7^{5q} with
weights F_T(w)_l = sum_{t in T(l)} prod_i w_{t_i}.  Iterating tables and finishing with an
exact weighted code gives independent sets in C_7^{5 q^k}; rate5 = value^{1/q^k}.
Target: rate5 > 3.258839180620259^5 = 367.54849238 (Wave25).  Ceiling: theta_w = 367.818.
"""
import itertools, math, sys, time, json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from letter_codes import LET, sep, W_BASER5, nonsep_cliques_letters

TARGET5 = 3.258839180620259 ** 5

def sep_cliques():
    n = 7
    A = [{j for j in range(n) if j != i and sep(LET[i], LET[j])} for i in range(n)]
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(sorted(R)); return
        for v in list(P):
            bk(R | {v}, P & A[v], X & A[v]); P = P - {v}; X = X | {v}
    bk(set(), set(range(n)), set())
    return [[LET[i] for i in C] for C in out]

def word_cliques(q):
    cl1 = [[LET[i] for i in C] for C in nonsep_cliques_letters()]
    return [list(itertools.product(*combo)) for combo in itertools.product(cl1, repeat=q)]

class TableMILP:
    def __init__(self, q):
        self.q = q
        self.words = list(itertools.product(LET, repeat=q))
        self.wid = {w: k for k, w in enumerate(self.words)}
        nW = len(self.words)
        self.nvar = 7 * nW + 1  # y[l,t] then lambda
        rows = []
        SC = sep_cliques() + [[l] for l in LET]
        for S in SC:
            for Q in word_cliques(q):
                rows.append([LET.index(l) * nW + self.wid[t] for l in S for t in Q])
        rows = list({tuple(sorted(r)) for r in rows})
        M = np.zeros((len(rows), self.nvar))
        for r, R in enumerate(rows):
            M[r, list(R)] = 1
        self.Mvalid = M
        print(f"[q={q}] {nW} words, {self.nvar} vars, {len(rows)} validity cliques", flush=True)

    def solve(self, u, mode='collatz', mu=None, time_limit=300):
        """u: normalized weights dict. mode collatz: max lambda s.t. F(u)_l >= lambda*u_l.
        mode linear: max sum_l mu_l F(u)_l."""
        q, nW = self.q, len(self.words)
        P = np.array([math.prod(u[l] for l in t) for t in self.words])
        cons = [LinearConstraint(self.Mvalid, -np.inf, 1)]
        c = np.zeros(self.nvar)
        if mode == 'collatz':
            A = np.zeros((7, self.nvar))
            for i, l in enumerate(LET):
                A[i, i * nW:(i + 1) * nW] = P
                A[i, -1] = -u[l]
            cons.append(LinearConstraint(A, 0, np.inf))
            c[-1] = -1
            ub_lam = 1e6
        else:
            for i, l in enumerate(LET):
                c[i * nW:(i + 1) * nW] = -mu[l] * P
            ub_lam = 0
        integ = np.ones(self.nvar); integ[-1] = 0
        lb = np.zeros(self.nvar); ub = np.ones(self.nvar); ub[-1] = ub_lam
        res = milp(c, constraints=cons, integrality=integ, bounds=Bounds(lb, ub),
                   options={'time_limit': time_limit, 'disp': False})
        x = np.round(res.x[:-1]).astype(int)
        T = {l: [''.join(self.words[k]) for k in range(nW) if x[i * nW + k]] for i, l in enumerate(LET)}
        return T, res

def verify_table(T):
    for l in LET:
        for a, b in itertools.combinations(T[l], 2):
            if not any(sep(x, y) for x, y in zip(a, b)):
                return False, ('intra', l, a, b)
    for l1, l2 in itertools.combinations(LET, 2):
        if sep(l1, l2):
            for a in T[l1]:
                for b in T[l2]:
                    if not any(sep(x, y) for x, y in zip(a, b)):
                        return False, ('cross', l1, l2, a, b)
    return True, None

def apply_table(T, w):
    """exact integer weights"""
    return {l: sum(math.prod(w[c] for c in t) for t in T[l]) for l in LET}

def best_q1(w):
    best = 0
    for S in sep_cliques():
        best = max(best, sum(w[l] for l in S))
    return best

def log_rate(val, dims5):
    return math.exp(math.log(val) / dims5) if val > 0 else 0.0

T2A = {"B": ["BB", "HD", "VA", "DV", "AH"], "N": ["NN", "AA", "AD", "DA", "DD"], "A": ["AN", "ND"],
       "D": ["DN", "NA"], "O": ["ON", "NO"], "H": ["HN", "NV"], "V": ["VN", "NH"]}

def tower(w0, table_fn, levels, q_of_level, label):
    w = dict(w0); d5 = 1
    out = []
    for k in range(levels):
        T = table_fn(k, w)
        ok, why = verify_table(T)
        assert ok, why
        w = apply_table(T, w); d5 *= q_of_level(k)
        r = log_rate(best_q1(w), d5)
        out.append((k + 1, d5, r, {l: len(T[l]) for l in LET}))
        print(f"  [{label}] level {k+1}: dims5={d5} q1-final rate5={r:.6f} "
              f"(rate1={r**0.2:.12f}) |T|={[len(T[l]) for l in LET]}", flush=True)
    return w, out

def normalize(w):
    m = max(w.values())
    return {l: w[l] / m for l in LET}

if __name__ == '__main__':
    q = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    levels = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    w0 = W_BASER5
    print("target rate5", TARGET5)
    print("sep cliques", sep_cliques())
    ok, _ = verify_table(T2A); print("T2A valid:", ok)
    tower(w0, lambda k, w: T2A, levels, lambda k: 2, "T2A")
    M = TableMILP(q)
    def collatz_fn(k, w):
        u = normalize(w)
        T, res = M.solve(u, 'collatz')
        return T
    _, out = tower(w0, collatz_fn, levels, lambda k: q, f"MILP-collatz-q{q}")
