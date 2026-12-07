#!/usr/bin/env python3
"""Wedge C, Cycle 2, task 1b: NON-invariant strict vector colourings of H_d = C_7^{boxtimes d}
by full-coordinate descent seeded from certified invariant colourings and truncated in rank.

Seed: the invariant colouring (support S, LP weights) -> explicit 7^d x k vectors; truncate to the
top-r principal subspace (r < k) and minimise  sum_{edges} relu(<v_x,v_y> + 1)^2  over ALL
7^d * r coordinates (translation invariance is broken freely), with random jitter restarts.
Targets: d=3 r=7 (clique LB 7, invariant optimum 8); d=4 r<=19 (< 2.1099^4 = 19.82; invariant
certified 22).  Success is re-verified on every ordered edge.
"""
import itertools, sys, time
import numpy as np
from scipy.optimize import linprog, minimize

n = 7
def invariant_vectors(d, S):
    E = [z for z in itertools.product((-1, 0, 1), repeat=d) if any(z)]
    A = np.array([[np.cos(2*np.pi*np.dot(s, z)/n) for s in S] for z in E])
    c = linprog(np.ones(len(S)), A_ub=A, b_ub=-np.ones(len(E)), bounds=[(0, None)]*len(S), method="highs").x
    V = np.array(list(itertools.product(range(n), repeat=d)))
    cols = []
    for s, cs in zip(S, c):
        ph = 2*np.pi*(V @ np.array(s))/n
        cols += [np.sqrt(cs)*np.cos(ph), np.sqrt(cs)*np.sin(ph)]
    return V, np.array(cols).T

def edge_list(V, d):
    idx = {tuple(v): i for i, v in enumerate(V)}
    I, J = [], []
    for i, v in enumerate(V):
        for z in itertools.product((-1, 0, 1), repeat=d):
            if not any(z) or z < tuple([0]*d): continue   # one orientation per edge
            j = idx[tuple((v + np.array(z)) % n)]
            I.append(i); J.append(j)
    return np.array(I), np.array(J)

def descend(X0, I, J, budget, rng, margin=1.0):
    N, r = X0.shape
    def fg(x):
        X = x.reshape(N, r)
        G = np.einsum("ij,ij->i", X[I], X[J])
        res = np.maximum(G + margin, 0)
        f = (res**2).sum()
        g = np.zeros_like(X)
        w = 2*res
        np.add.at(g, I, w[:, None]*X[J]); np.add.at(g, J, w[:, None]*X[I])
        return f, g.ravel()
    t0 = time.time(); best = (np.inf, None); tries = 0
    while time.time() - t0 < budget:
        x0 = X0*(1 + 0.0*tries) + (0 if tries == 0 else rng.normal(scale=0.05*np.abs(X0).mean()*tries**0.5, size=X0.shape))
        r_ = minimize(fg, x0.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 600})
        tries += 1
        if r_.fun < best[0]: best = (r_.fun, r_.x.reshape(N, r))
        if r_.fun < 1e-14: break
    return best, tries

def run(d, S, r, budget, seed=0):
    rng = np.random.default_rng(seed)
    V, X = invariant_vectors(d, S)
    k = X.shape[1]
    U, sv, Wt = np.linalg.svd(X, full_matrices=False)
    X0 = U[:, :r]*sv[:r]
    I, J = edge_list(V, d)
    G0 = np.einsum("ij,ij->i", X0[I], X0[J])
    (f, Xb), tries = descend(X0*1.0, I, J, budget, rng)
    Gb = np.einsum("ij,ij->i", Xb[I], Xb[J])
    ok = Gb.max() < 0 and np.min(np.einsum("ij,ij->i", Xb, Xb)) > 0
    print(f"d={d}: invariant dim {k} -> rank-{r} truncation (viol. edges {int((G0 >= 0).sum())}/{len(I)}); "
          f"after {tries} descents residual {f:.3g}, max edge inner product {Gb.max():.4f}  "
          f"{'FEASIBLE non-invariant colouring in dim %d' % r if ok else 'not feasible'}")
    sys.stdout.flush()
    return ok

if __name__ == "__main__":
    S3 = [(1, 1, 4), (1, 4, 1), (2, 4, 5), (3, 0, 1)]
    S4 = [(3, 6, 6, 0), (1, 4, 2, 3), (2, 4, 4, 4), (2, 3, 4, 0), (1, 6, 1, 4), (2, 4, 6, 3),
          (2, 1, 5, 4), (2, 1, 2, 4), (1, 0, 3, 1), (2, 5, 2, 0), (1, 3, 0, 0)]
    run(3, S3, 7, 12)
    run(4, S4, 21, 12)
    run(4, S4, 19, 20)
