#!/usr/bin/env python3
"""
Weighted letter-code capacity for BPZ 7-letter realisations (opus-lb-architect).

Direct hit: a realisation W (letters B,N,A,D,O,H,V; sets in C_7^5 with weights w) and a
code C subset Letters^q whose words are pairwise separated give an independent set of size
sum_{c in C} prod_i w[c_i] in C_7^{5q}.  So alpha_w(L'^{xq})^{1/(5q)} > 3.258839180620259
(i.e. alpha_w^{1/q} > 367.5185) is a new record, with ceiling theta_w(L') (=367.818 for baseR5).
"""
import itertools, sys, math, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

LET = "BNADOHV"
SEP = {frozenset(p) for p in ["BO", "BH", "BV", "NA", "ND", "NO", "NH", "NV", "AD", "AH", "DV"]}
def sep(a, b):
    return frozenset((a, b)) in SEP

W_BASER5 = dict(B=359, N=322, A=19, D=26, O=8, H=8, V=8)
TARGET5 = 3.258839180620259 ** 5  # 367.5185...

def nonsep_cliques_letters():
    """maximal cliques of L' (letters pairwise NOT sep, incl. same letter)."""
    n = 7
    A = [{j for j in range(n) if j != i and not sep(LET[i], LET[j])} for i in range(n)]
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(sorted(R)); return
        for v in list(P):
            bk(R | {v}, P & A[v], X & A[v]); P = P - {v}; X = X | {v}
    bk(set(), set(range(n)), set())
    return out

def solve_q(q, w, time_limit=600, letters_mask=None):
    lets = [l for l in LET if (letters_mask is None or l in letters_mask)]
    idx = {l: i for i, l in enumerate(LET)}
    words = list(itertools.product(lets, repeat=q))
    wid = {wd: k for k, wd in enumerate(words)}
    cl1 = [[LET[i] for i in C] for C in nonsep_cliques_letters()]
    cl1 = [[l for l in C if l in lets] for C in cl1]
    cl1 = [C for C in cl1 if C]
    rows = []
    for combo in itertools.product(cl1, repeat=q):
        rows.append([wid[t] for t in itertools.product(*combo)])
    # dedupe
    rows = list({tuple(sorted(r)) for r in rows})
    M = np.zeros((len(rows), len(words)))
    for r, R in enumerate(rows):
        M[r, list(R)] = 1
    logw = {l: math.log(w[l]) if w[l] > 0 else -1e9 for l in lets}
    c = np.array([-math.prod(w[l] for l in wd) for wd in words], dtype=float)
    scale = abs(c).max()
    t0 = time.time()
    res = milp(c / scale, constraints=[LinearConstraint(M, -np.inf, 1)], integrality=np.ones(len(words)),
               bounds=Bounds(0, 1), options={'time_limit': time_limit, 'disp': False, 'mip_rel_gap': 1e-9})
    x = np.round(res.x).astype(int)
    val = int(sum(-c[k] for k in range(len(words)) if x[k]))
    code = [''.join(words[k]) for k in range(len(words)) if x[k]]
    ub = -res.mip_dual_bound * scale if hasattr(res, 'mip_dual_bound') and res.mip_dual_bound is not None else None
    return val, code, ub, res.status, time.time() - t0

def verify_code(code):
    for a, b in itertools.combinations(code, 2):
        if not any(sep(x, y) for x, y in zip(a, b)):
            return False
    return True

if __name__ == '__main__':
    qs = [int(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [1, 2, 3]
    w = W_BASER5
    print("weights", w, "target per-5D", TARGET5)
    print("L' maximal cliques:", [''.join(LET[i] for i in C) for C in nonsep_cliques_letters()])
    for q in qs:
        val, code, ub, st, secs = solve_q(q, w, time_limit=float(sys.argv[2]) if len(sys.argv) > 2 else 600)
        ok = verify_code(code)
        print(f"q={q}: alpha_w={val} rate5={val**(1/q):.6f} rate1={val**(1/(5*q)):.12f} "
              f"(UB {ub if ub is None else round(ub)}, status {st}, {secs:.1f}s, verified={ok}, |C|={len(code)})", flush=True)
        if q <= 3:
            print("   code:", sorted(code, key=lambda s: -math.prod(w[l] for l in s))[:40])
