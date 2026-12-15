"""Seat T: why is the H6 skeleton graph lossless (theta(S_m) = theta(H6)^m) while P*'s pattern graph is not?
Test: X1 = optimal primal of theta_w(base) (weighted form, zeros on edges).  X1^{(x)m} is feasible for the
blown-up pattern graph iff X1^{(x)m}_{xy} = 0 for every pair of words x, y lying in ADJACENT pattern classes.
We list X1, its zero pattern, and the max |X1^{(x)m}_{xy}| over offending pairs for m = 2, 3."""
import sys, itertools, numpy as np, cvxpy as cp
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_patgraph import build, setup

def x1(name):
    let, w, N, heavy, light = setup(name)
    k = len(let); r = np.sqrt(np.array(w, float))
    X = cp.Variable((k, k), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i in range(k) for j in range(i + 1, k) if N[i, j]]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons); p.solve(solver=cp.CLARABEL)
    return let, np.array(X.value), p.value, N

for name in ("H6", "Pstar"):
    let, X, th, N = x1(name)
    Xn = X / np.abs(X).max()
    print(f"{name}: theta = {th:.7f}")
    print("   " + "".join(f"{c:>9}" for c in let))
    for i, c in enumerate(let):
        print(f"  {c} " + "".join(f"{Xn[i,j]:9.5f}" for j in range(len(let))))
    for m in (2, 3):
        keep, wts, A = build(name, m, m)
        k = len(let)
        allw = list(itertools.product(range(k), repeat=m))
        worst = 0.0; ex = None
        for a, b in np.argwhere(np.triu(A, 1)):
            for xi in keep[a][2]:
                for yi in keep[b][2]:
                    x, y = allw[xi], allw[yi]
                    if xi == yi: continue
                    conf = all(N[x[t], y[t]] for t in range(m))
                    if conf: continue
                    v = abs(np.prod([Xn[x[t], y[t]] for t in range(m)]))
                    if v > worst:
                        worst, ex = v, ("".join(let[c] for c in x), "".join(let[c] for c in y), keep[a][0], keep[b][0])
        print(f"  m={m}: max |X1^m| on non-confusable pairs in adjacent classes = {worst:.3e}  example {ex}")
