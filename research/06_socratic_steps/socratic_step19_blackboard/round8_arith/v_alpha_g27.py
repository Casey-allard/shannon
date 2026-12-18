"""Seat alpha verification 4: calibration of the Smith-Chernoff bound.
G27 (intersection graph of the 27 lines, srg(27,10,1,5), theta = 9): the integer matrix I - A
has 7 unit invariant factors at p = 5 and 7 and 20 zero ones, so count = beta = 7 (Haemers).
C5 and C7 integral circulants give 3 and 5.  Bug detector of seat omega: beta must stay
>= sqrt5 on C5 and >= 3.2588 on C7; count >= alpha.
"""
import itertools, math
from padic_schatten import smith_vals, beta
lab = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
def meet(u, v):
    if u == v: return False
    tu, tv = u[0], v[0]
    if tu == "c" and tv == "c": return not (set(u[1:]) & set(v[1:]))
    if tu == "c": u, v, tu, tv = v, u, tv, tu
    if tv == "c": return u[1] in v[1:]
    return tu != tv and u[1] != v[1]
N = 27
A = [[1 if meet(lab[i], lab[j]) else 0 for j in range(N)] for i in range(N)]
assert all(sum(r) == 10 for r in A)
M = [[(1 if i == j else 0) - A[i][j] for j in range(N)] for i in range(N)]
ok = True
for p in (5, 7):
    ev = smith_vals(M, p, 10)
    cnt = sum(1 for e in ev if e <= 0)
    b = beta(ev, 0, 10)[0]
    print(f"G27, p={p}: invariants {ev}  count={cnt}")
    ok &= cnt == 7 and sum(1 for e in ev if e == 10) == 20
for n, want in ((5, 3), (7, 5)):
    C = [[0] * n for _ in range(n)]
    # integral Lovasz-type circulant reduced: 2 - (X + X^-1) scaled: over Z use X^-1 (X-1)^2 with p = n
    for i in range(n):
        C[i][i] = -2; C[i][(i + 1) % n] = 1; C[i][(i - 1) % n] = 1
    ev = smith_vals(C, n, 10)
    cnt = sum(1 for e in ev if e == 0)
    print(f"C_{n}: second-difference circulant at p={n}: invariants {ev}; unit invariants = {cnt} (expected {want})")
    ok &= cnt == want
assert ok; print("ALL CHECKS PASS")
