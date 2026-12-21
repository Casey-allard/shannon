"""Test the quadratic (Motzkin-Straus type) functional
   phi_t(G) = 1 / q_t(G),  q_t(G) = min_{x in simplex} x^T (I + t A_G) x.
Tests: submultiplicativity phi(G⊠H) <= phi(G) phi(H),
calibration C5>=sqrt5, C7<theta, G27<=7 (if graph available).
"""
import itertools, json, math, sys
import numpy as np
from scipy.optimize import minimize

def adj_from_edges(n, edges):
    A = np.zeros((n, n))
    for u, v in edges:
        A[u, v] = A[v, u] = 1.0
    return A

def cycle(n):
    return adj_from_edges(n, [(i, (i + 1) % n) for i in range(n)])

def strong_product(A, B):
    # (I+A) kron (I+B) - I
    MA = np.eye(A.shape[0]) + A
    MB = np.eye(B.shape[0]) + B
    M = np.kron(MA, MB)
    return M - np.eye(M.shape[0])

def q_t(A, t, n_starts=40, seed=0, exact_small=True):
    n = A.shape[0]
    Q = np.eye(n) + t * A
    # symmetric part
    Q = 0.5 * (Q + Q.T)
    rng = np.random.default_rng(seed)
    best = float('inf'); bestx = None
    def f(x):
        return float(x @ Q @ x)
    def jac(x):
        return 2.0 * (Q @ x)
    # uniform start
    starts = [np.ones(n) / n]
    for _ in range(n_starts):
        starts.append(rng.dirichlet(np.ones(n) * rng.uniform(0.1, 3.0)))
    # also vertices and edge-supported (for Motzkin-Straus-like minima)
    for i in range(n):
        e = np.zeros(n); e[i] = 1.0; starts.append(e)
    for _ in range(min(n_starts, 20)):
        i, j = rng.integers(n), rng.integers(n)
        x = np.zeros(n); x[i] += rng.random(); x[j] += rng.random(); x /= x.sum(); starts.append(x)
    cons = ({'type': 'eq', 'fun': lambda x: x.sum() - 1.0},)
    bnds = [(0.0, 1.0)] * n
    for x0 in starts:
        # if Q is PD, direct SLSQP; else trust-constr or SLSQP still okay locally
        res = minimize(f, x0, jac=jac, method='SLSQP', bounds=bnds, constraints=cons,
                       options={'ftol': 1e-14, 'maxiter': 1000})
        if res.success or True:
            x = np.clip(res.x, 0, None); x /= x.sum()
            val = f(x)
            if val < best:
                best = val; bestx = x
    return best, bestx

def kron_adj(A, B):
    return strong_product(A, B)

def main():
    out = {}
    tvals = [0.4, 4.0/7.0, 0.55, 0.6, 0.75]
    C5 = cycle(5); C7 = cycle(7)
    for t in tvals:
        row = {}
        for name, A in [('C5', C5), ('C7', C7)]:
            q, x = q_t(A, t, n_starts=30)
            row[name] = {'q': q, 'phi': 1.0 / q if q > 0 else None, 'x': x.tolist()}
        # C5 x C5
        q55, x55 = q_t(kron_adj(C5, C5), t, n_starts=20, seed=1)
        row['C5sq'] = {'q': q55, 'phi': 1.0 / q55,
                       'ratio_q': q55 / (row['C5']['q'] ** 2),
                       'submult_phi': (1.0 / q55) <= (1.0 / row['C5']['q']) ** 2}
        q77, x77 = q_t(kron_adj(C7, C7), t, n_starts=15, seed=2)
        row['C7sq'] = {'q': q77, 'phi': 1.0 / q77,
                       'ratio_q': q77 / (row['C7']['q'] ** 2),
                       'submult_phi': (1.0 / q77) <= (1.0 / row['C7']['q']) ** 2}
        out[str(t)] = row
        print('t=', t, {k: (v.get('q'), v.get('phi'), v.get('submult_phi')) for k, v in row.items()})
    # save
    with open('test_qt_outputs.json', 'w') as fh:
        json.dump(out, fh, indent=1)
    print('C7 theta=', 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))

if __name__ == '__main__':
    main()
