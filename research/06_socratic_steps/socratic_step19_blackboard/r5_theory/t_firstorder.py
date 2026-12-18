"""Seat T: first-order (T -> 0) zone ceiling in the Poisson corner.
Level<=1 pattern graph of one zone: heavy vertices Bbar, Dbar (weight 1, adjacent) + self-feasible level-1
patterns (g0, lam, g1) with weight T.  Compare (theta-1)/T with the corner value 4-2sqrt2 of C5[1,T,T,T,1].
Adjacency from first principles: P~Q iff (t<s: lam~h0 & mu~g1) or (s<t: lam~h1 & mu~g0) or (tie: lam~mu)."""
import itertools, numpy as np, cvxpy as cp
L = "BAVHD"; adj = {frozenset(p) for p in ["BA", "AV", "VH", "HD", "DB"]}
def cf(x, y): return x == y or frozenset((x, y)) in adj
pats = []
for g0, lam, g1 in itertools.product("BD", "AVH", "BD"):
    if not cf(lam, g0) or not cf(lam, g1):     # self-feasible iff separated from g0 or g1
        pats.append((g0, lam, g1))
print(len(pats), pats)
V = ["Bbar", "Dbar"] + pats
n = len(V)
A = np.zeros((n, n), bool)
A[0, 1] = A[1, 0] = True
for i, P in enumerate(pats):
    if cf(P[1], "B"): A[0, i + 2] = A[i + 2, 0] = True
    if cf(P[1], "D"): A[1, i + 2] = A[i + 2, 1] = True
    for j, Q in enumerate(pats):
        if i == j: continue
        g0, l, g1 = P; h0, mu, h1 = Q
        if (cf(l, h0) and cf(mu, g1)) or (cf(l, h1) and cf(mu, g0)) or cf(l, mu):
            A[i + 2, j + 2] = True
def theta(w, A):
    n = len(w); r = np.sqrt(w)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i in range(n) for j in range(i + 1, n) if A[i, j]]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons); p.solve(solver=cp.CLARABEL)
    return p.value
for T in [1e-2, 1e-3, 1e-4]:
    w = np.array([1, 1] + [T] * len(pats))
    th = theta(w, A)
    print(f"T={T:g}: zone level<=1: (theta-1)/T = {(th-1)/T:.6f};  log(theta)/T = {np.log(th)/T:.6f}")
C5 = np.zeros((5, 5), bool)
for i in range(5): C5[i, (i + 1) % 5] = C5[(i + 1) % 5, i] = True
for T in [1e-3, 1e-4]:
    th = theta(np.array([1, T, T, T, 1]), C5)
    print(f"C5[1,T,T,T,1] T={T:g}: (theta-1)/T = {(th-1)/T:.6f}  (4-2sqrt2 = {4-2*np.sqrt(2):.6f})")
