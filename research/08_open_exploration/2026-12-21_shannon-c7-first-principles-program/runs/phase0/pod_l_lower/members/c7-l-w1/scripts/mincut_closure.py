"""Exact checks for the closure/min-cut model and the price formulas.
Pure standard library.  CUDA_VISIBLE_DEVICES="".
"""
from fractions import Fraction
from itertools import product
from collections import deque
import random

# ---------- generic max-flow (Edmonds-Karp) ----------
def maxflow(n, edges, s, t):
    cap = [dict() for _ in range(n)]
    for u, v, c in edges:
        cap[u][v] = cap[u].get(v, 0) + c
        cap[v].setdefault(u, 0)
    flow = 0
    while True:
        par = {s: None}
        q = deque([s])
        while q and t not in par:
            u = q.popleft()
            for v, c in cap[u].items():
                if v not in par and c > 0:
                    par[v] = u
                    q.append(v)
        if t not in par:
            return flow, cap, par
        # bottleneck
        b = None
        v = t
        while v != s:
            u = par[v]
            if b is None or cap[u][v] < b:
                b = cap[u][v]
            v = u
        v = t
        while v != s:
            u = par[v]
            cap[u][v] -= b
            cap[v][u] += b
            v = u
        flow += b

def closure_max(n, w, arcs):
    """max weight closed subset: u in S and u->v => v in S. w integers."""
    S = sum(x for x in w if x > 0)
    INF = sum(abs(x) for x in w) + 1
    edges = []
    s, t = n, n + 1
    for i, x in enumerate(w):
        if x > 0:
            edges.append((s, i, x))
        elif x < 0:
            edges.append((i, t, -x))
    for u, v in arcs:
        edges.append((u, v, INF))
    cut, _, _ = maxflow(n + 2, edges, s, t)
    return S - cut

def brute_closure(n, w, arcs):
    best = None
    bestset = None
    for mask in range(1 << n):
        ok = True
        for u, v in arcs:
            if (mask >> u) & 1 and not ((mask >> v) & 1):
                ok = False
                break
        if ok:
            val = sum(w[i] for i in range(n) if (mask >> i) & 1)
            if best is None or val > best:
                best, bestset = val, mask
    return best, bestset

rng = random.Random(20261221)
print("== random closure-instance checks (Edmonds-Karp min-cut == brute force) ==")
tot = 0
for trial in range(40):
    n = rng.randint(2, 9)
    w = [rng.randint(-9, 9) for _ in range(n)]
    arcs = []
    for i in range(n):
        for j in range(n):
            if i != j and rng.random() < 0.22:
                arcs.append((i, j))
    a = closure_max(n, w, arcs)
    b, mask = brute_closure(n, w, arcs)
    assert a == b, (trial, n, w, arcs, a, b)
    tot += 1
print(f"passed {tot}/40 random instances; no mismatch")

print()
print("== formula (7):  x*dQ + y*(dJ-dQ) == (x-y)*dQ + y*dJ  (exact integers) ==")
dJ = {3: -2048, 4: -2084864, 5: -1416904704, 6: -801656004608}
dQ = {3: 46976, 4: 39486400, 5: 22582906880, 6: 10932089920448}
for k in dJ:
    for (x, y) in [(0, 0), (1, 1), (7, 3), (123456, 789), (-5, 11)]:
        lhs = x * dQ[k] + y * (dJ[k] - dQ[k])
        rhs = (x - y) * dQ[k] + y * dJ[k]
        assert lhs == rhs
    lam = Fraction(-dQ[k], dJ[k])          # note dJ<0, so lambda = dQ/(-dJ)
    thr = 1 + Fraction(-dJ[k], dQ[k])       # gain > 0 iff x/y > 1+1/lambda = 1+(-dJ)/dQ
    print(f"k={k}: lambda={lam} ~ {float(lam):.6f}; profit iff x/y > {thr} ~ {float(thr):.6f}")
    assert lam == 1 / (thr - 1)

print()
print("== reported 'switch' alternatives: lambda_k=(|R_k|-Q_k)/(J_k-367^k) ==")
J = {2:134753,3:49496015,4:18185380033,5:6682859228271,6:2456189458577209,7:902812024252777885,8:331856025848216749705,9:121990820188987232003439}
Q = {2:27512,3:12858747,4:5424238700,5:2171271876875,6:842636000930544,7:320228526850747723,8:119999581753935568736,9:44514409280340766058759}
E={k:(367**k+277**k)//2 for k in range(1,10)}
R={k:(367**k-277**k)//2 for k in range(1,10)}
paper_lam = {3: '18.874601', 4: '15.878019', 5: '13.653242', 6: '11.988526'}
for k in range(3, 10):
    lam = Fraction(R[k]-Q[k], J[k]-367**k)
    s = f"k={k}: lambda={lam} ~ {float(lam):.6f}; "
    if k in paper_lam:
        s += f"paper=({paper_lam[k]}) "
        assert abs(float(lam)-float(paper_lam[k]))<5e-7
        s += "MATCH; "
    s += f"profit iff x/y > {float(1+1/lam):.6f}"
    print(s)

print()
print("== price at the reported final placement: lambda = 15.575061 ==")
lam_place = Fraction(15575061, 10**6)
print("break-even for width-5 repeat: cost/gain = 10813440/786432 =", Fraction(10813440,786432), "=",float(Fraction(10813440,786432)))
print("dM sign from (b-a)(dQ + lambda*dJ) with dJ=+786432, dQ=-10813440:")
val = lam_place*786432 - 10813440
print("   dQ + lambda*dJ (scaled) =", float(val), "> 0" if val>0 else "<= 0")
print("   ((b-a)>0 because a,b>0 and b>a)")

print()
print("== switch break-even table, profit condition lambda_k > lambda_place ==")
for k in range(3, 10):
    lam = Fraction(R[k]-Q[k], J[k]-367**k)
    print(f"k={k}: lambda_k-lambda_place = {float(lam-lam_place):+.6f}; profitable={lam>lam_place}")

print()
print("== prime alternatives ==")
Jp={3:49493967,4:18183295169,5:6681442323567,6:2455387802572601}
Qp={3:12905723,4:5463725100,5:2193854783755,6:853568090850992}
for k in range(3,7):
    dJk=Jp[k]-J[k]; dQk=Qp[k]-Q[k]
    lam=Fraction(-dQk,dJk)
    print(f"k={k}: dJ={dJk}, dQ={dQk}, lambda={float(lam):.6f}, profitable_at_place={lam>lam_place}, excess={float(lam-lam_place):+.6f}")
print("done")
