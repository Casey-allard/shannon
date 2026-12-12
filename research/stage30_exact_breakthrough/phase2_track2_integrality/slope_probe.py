# Track 30-2B probe: initial slope Lambda_n(u1+) = (theta/m) * (2 u1 - max_{p in M_n} Q(p)).
# Q is a convex quadratic, so its max over the polytope M_n sits at a vertex.
# Heuristic search: successive linearization (LP ascent), monotone in Q, from random vertex seeds.
import numpy as np, itertools, sys, math
from scipy.optimize import linprog

def setup(m, n):
    c = math.cos(math.pi/m); u1 = 1/(2*c); th = m*c/(1+c); stop = (m-1)//2
    what = np.array([1+2*u1*math.cos(2*math.pi*k/m) for k in range(m)])
    rho = th*what/m
    grid = np.array(list(itertools.product(range(m), repeat=n)))      # x and xi share this indexing
    cls = np.minimum(grid, m-grid)                                    # |xi_k| class
    # weight W(xi) = sum_j [xi_j stop] prod_{k!=j} rho(xi_k)
    R = rho[grid]
    W = np.zeros(len(grid))
    for j in range(n):
        others = np.prod(np.delete(R, j, axis=1), axis=1) if n > 1 else np.ones(len(grid))
        W += (cls[:, j] == stop) * others
    # active modes: all coords non-stop, xi != 0 ; keep one of each +/- pair
    act = [i for i in range(len(grid)) if np.all(cls[i] != stop) and np.any(grid[i] != 0)]
    seen=set(); rows=[]
    for i in act:
        key = tuple(grid[i]); neg = tuple((-grid[i]) % m)
        if neg in seen: continue
        seen.add(key)
        ph = 2*np.pi*(grid @ grid[i])/m
        rows.append(np.cos(ph)); rows.append(np.sin(ph))
    rows.append(np.ones(len(grid)))
    Aeq = np.array(rows); beq = np.zeros(len(rows)); beq[-1] = 1
    return dict(m=m, n=n, u1=u1, th=th, W=W.reshape((m,)*n), Aeq=Aeq, beq=beq, N=len(grid))

def Q(S, p):
    ph = np.fft.fftn(p.reshape((S['m'],)*S['n']))
    return float(np.sum(np.abs(ph)**2 * S['W'])) / S['n']

def grad(S, p):
    m, n = S['m'], S['n']
    ph = np.fft.fftn(p.reshape((m,)*n))
    return (2.0/n) * m**n * np.real(np.fft.ifftn(S['W']*ph)).ravel()

def lp_max(S, cvec):
    r = linprog(-cvec, A_eq=S['Aeq'], b_eq=S['beq'], bounds=(0, None), method='highs')
    return r.x if r.status == 0 else None

def search(m, n, starts, iters=60, seed=0):
    S = setup(m, n); rng = np.random.default_rng(seed); best = -1; bestp = None
    for s in range(starts):
        p = lp_max(S, rng.normal(size=S['N']))
        q = Q(S, p)
        for it in range(iters):
            p2 = lp_max(S, grad(S, p)); q2 = Q(S, p2)
            if q2 <= q + 1e-13: break
            p, q = p2, q2
        if q > best: best, bestp = q, p
    slope = (S['th']/m) * (2*S['u1'] - best)
    return best, slope, 2*S['u1'], bestp, S

if __name__ == "__main__":
    for (m, n, starts) in [(7,1,20),(5,1,20),(5,2,60),(7,2,200),(7,3,80),(5,4,20),(7,4,12)]:
        best, slope, cap, p, S = search(m, n, starts, seed=m*10+n)
        supp = int(np.sum(p > 1e-9))
        print(f"C{m} n={n}: max Q ~ {best:.6f} (cap 2u1={cap:.6f}), slope Lambda_n(u1+) <= {slope:.6f}  [HEURISTIC; supp={supp}]", flush=True)
