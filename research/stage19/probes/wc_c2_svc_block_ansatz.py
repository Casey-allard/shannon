#!/usr/bin/env python3
"""Wedge C, Cycle 2, task 1: NON-invariant strict vector colourings of H_d = C_7^{boxtimes d}
via a partially-invariant (Lambda = Z_7^{d-1} x 0) block ansatz.

Gram  G((u,a),(u',b)) = w0[a] w0[b] + sum_{s in S} Re( w^{(u-u') s} W_s[a] conj(W_s[b]) ),  u in Z_7^{d-1}, a in Z_7.
Each s in S (one rep per +-pair) contributes 2 real dims, the optional real s=0 block 1 dim, so
dim = [s0] + 2|S|.  Full translation invariance is the special case W_s[a] = sum_t c_{s,t} w^{ta};
here W_s in C^7 is FREE (rank-1 block, non-circulant), so invariance in the last coordinate is broken.
Feasibility: G <= -1 on every edge.  Objective: sum relu(G+1)^2 (0 <=> feasible), L-BFGS, random
supports + restarts, hard wall-clock budget.  Success is re-verified by explicit vectors on all
ordered edge pairs.  Targets: d=3 dim 7 (< invariant 8; clique LB 7), d=4 dim <= 19 (< 2.1099^4 = 19.82).
"""
import itertools, sys, time
import numpy as np
from scipy.optimize import minimize

n = 7
W7 = np.exp(2j*np.pi/n)

def edges(d):
    out = []
    for z in itertools.product((-1, 0, 1), repeat=d-1):
        for a in range(n):
            for db in (-1, 0, 1):
                if not any(z) and db == 0: continue
                out.append((z, a, (a+db) % n))
    return out

def make(d, S, use0):
    E = edges(d)
    Z = np.array([e[0] for e in E]); A = np.array([e[1] for e in E]); B = np.array([e[2] for e in E])
    R = np.array(S) if S else np.zeros((0, d-1), int)
    ph = W7 ** ((Z @ R.T) % n)            # |E| x |S|
    m = len(S)
    def unpack(x):
        Wr = x[:7*m].reshape(m, 7); Wi = x[7*m:14*m].reshape(m, 7)
        W = Wr + 1j*Wi
        w0 = x[14*m:14*m+7] if use0 else np.zeros(7)
        return W, w0
    def gram(x):
        W, w0 = unpack(x)
        G = w0[A]*w0[B]
        if m:
            G = G + np.real(ph * W[:, A].T * np.conj(W[:, B].T)).sum(1)
        return G
    def fg(x):
        W, w0 = unpack(x)
        T = W[:, A].T * np.conj(W[:, B].T)        # |E| x m
        G = w0[A]*w0[B] + (np.real(ph*T).sum(1) if m else 0)
        r = np.maximum(G + 1.0, 0.0)
        f = (r**2).sum()
        g = 2*r                                   # dF/dG
        grad = np.zeros_like(x)
        if m:
            # G_e = Re(ph_e,s * W_s[A_e] * conj(W_s[B_e]))
            # d/dW_s[A_e] (real/imag parts)
            cA = ph * np.conj(W[:, B].T)          # coefficient of W_s[A_e]
            cB = ph * W[:, A].T                   # coefficient of conj(W_s[B_e])
            gr = np.zeros((m, 7)); gi = np.zeros((m, 7))
            for s in range(m):
                np.add.at(gr[s], A, g*np.real(cA[:, s])); np.add.at(gi[s], A, -g*np.imag(cA[:, s]))
                np.add.at(gr[s], B, g*np.real(cB[:, s])); np.add.at(gi[s], B, g*np.imag(cB[:, s]))
            grad[:7*m] = gr.ravel(); grad[7*m:14*m] = gi.ravel()
        if use0:
            g0 = np.zeros(7)
            np.add.at(g0, A, g*w0[B]); np.add.at(g0, B, g*w0[A])
            grad[14*m:14*m+7] = g0
        return f, grad
    nx = 14*m + (7 if use0 else 0)
    return fg, gram, nx, unpack

def verify(d, S, use0, x, unpack):
    W, w0 = unpack(x)
    V = {}
    for u in itertools.product(range(n), repeat=d-1):
        for a in range(n):
            vec = [w0[a]] if use0 else []
            for s, Ws in zip(S, W):
                c = W7**(int(np.dot(s, u)) % n) * Ws[a]
                vec += [c.real, c.imag]
            V[u + (a,)] = np.array(vec)
    worst = -np.inf
    for x0, vx in V.items():
        for dz in itertools.product((-1, 0, 1), repeat=d):
            if not any(dz): continue
            y = tuple((p+q) % n for p, q in zip(x0, dz))
            worst = max(worst, vx @ V[y])
    return worst, len(next(iter(V.values())))

def search(d, dim, budget, seed=0):
    rng = np.random.default_rng(seed)
    reps, seen = [], set()
    for s in itertools.product(range(n), repeat=d-1):
        if not any(s) or s in seen: continue
        seen.add(s); seen.add(tuple((-q) % n for q in s)); reps.append(s)
    use0 = dim % 2 == 1
    m = (dim - use0)//2
    t0 = time.time(); best = (np.inf, None); tries = 0
    while time.time() - t0 < budget:
        S = [reps[i] for i in rng.choice(len(reps), m, replace=False)]
        fg, gram, nx, unpack = make(d, S, use0)
        x0 = rng.normal(size=nx)*2
        r = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"maxiter": 3000})
        tries += 1
        if r.fun < best[0]:
            best = (r.fun, S)
        if r.fun < 1e-12:
            w, k = verify(d, S, use0, r.x, unpack)
            print(f"  d={d} dim={k}: FEASIBLE after {tries} tries ({time.time()-t0:.1f}s); "
                  f"max edge inner product {w:.4f}; S={S} s0={use0}")
            sys.stdout.flush()
            return True
    print(f"  d={d} dim={dim}: no colouring found in {tries} tries/{budget}s; best residual {best[0]:.4g}")
    sys.stdout.flush()
    return False

def anneal(d, dim, budget, seed=0, restarts=3):
    """Support local search: swap one frequency class at a time, keep if the best-of-`restarts`
    L-BFGS residual does not increase (Metropolis at T=0.3*residual)."""
    rng = np.random.default_rng(seed)
    reps, seen = [], set()
    for s in itertools.product(range(n), repeat=d-1):
        if not any(s) or s in seen: continue
        seen.add(s); seen.add(tuple((-q) % n for q in s)); reps.append(s)
    use0 = dim % 2 == 1
    m = (dim - use0)//2
    def score(S):
        fg, gram, nx, unpack = make(d, S, use0)
        best = (np.inf, None)
        for _ in range(restarts):
            r = minimize(fg, rng.normal(size=nx)*2, jac=True, method="L-BFGS-B", options={"maxiter": 3000})
            if r.fun < best[0]: best = (r.fun, r.x)
            if r.fun < 1e-12: break
        return best[0], best[1], unpack
    t0 = time.time()
    S = [reps[i] for i in rng.choice(len(reps), m, replace=False)]
    cur, x, unpack = score(S); steps = 0
    while time.time() - t0 < budget:
        if cur < 1e-12:
            w, k = verify(d, S, use0, x, unpack)
            print(f"  [anneal] d={d} dim={k}: FEASIBLE after {steps} swaps ({time.time()-t0:.1f}s); "
                  f"max edge inner product {w:.4f}; S={S} s0={use0}")
            sys.stdout.flush(); return True, S
        T = list(S); i = rng.integers(m)
        cand = [r for r in reps if r not in S]
        T[i] = cand[rng.integers(len(cand))]
        val, xx, up = score(T); steps += 1
        if val <= cur or rng.random() < np.exp(-(val-cur)/(0.3*cur+1e-9)):
            S, cur, x, unpack = T, val, xx, up
    print(f"  [anneal] d={d} dim={dim}: not found in {steps} swaps/{budget}s; residual {cur:.4g}")
    sys.stdout.flush(); return False, S

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "random"
    if mode == "random":
        for d, dim, b in [(3, 8, 6), (3, 7, 12), (4, 22, 10), (4, 19, 15), (4, 17, 10)]:
            search(d, dim, b)
    else:
        for d, dim, b in [(3, 8, 8), (3, 7, 15), (4, 19, 30)]:
            anneal(d, dim, b)
