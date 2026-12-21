"""Probe the 'leaky theta body' corner C_lambda(G):
  x in C_lambda(G) iff exists X psd, X_ii = x_i, and |X_ij| <= lambda*sqrt(x_i x_j) for non-edges ij?
Simplest symmetric circulant variant for vertex-transitive C_n:
  maximize c s.t. circulant X, X_0=c, X_k=0 for edges (k = +-1), |X_k| <= lam*c for non-edges,
  eigenvalues mu_m = sum_k X_k w^{mk} >= 0.
Returns c_n(lam), f_n(lam)=1/c.
"""
import numpy as np, json, math
import cvxpy as cp

def solve_cycle(n, lam, solver='CLARABEL'):
    # variables c, and x_k for k=1..floor(n/2) real (circulant symmetric)
    K = n // 2
    c = cp.Variable()
    xs = [cp.Variable() for _ in range(K)]
    cons = [c >= 0]
    # symmetry: X_k = X_{n-k} (real symmetric circulant)
    # eigenvalues mu_m = c + 2 sum_{k=1..K} xs[k-1] cos(2 pi m k / n) (m=0..K, others conjugate)
    for m in range(K + 1):
        val = c
        for k in range(1, K + 1):
            val = val + 2 * xs[k - 1] * math.cos(2 * math.pi * m * k / n)
        cons.append(val >= 0)
    # edges: k=1 => X_1 = 0
    cons.append(xs[0] == 0)
    # non-edges: k=2..K => |X_k| <= lam * c
    for k in range(2, K + 1):
        if k <= K:
            cons.append(xs[k - 1] <= lam * c)
            cons.append(xs[k - 1] >= -lam * c)
    prob = cp.Problem(cp.Maximize(c), cons)
    try:
        prob.solve(solver=solver)
    except Exception as e:
        prob.solve(solver='SCS')
    return float(c.value), str(prob.status)

out = {}
for lam in [0.0, 0.001, 0.01, 0.03, 0.05, 0.08, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0]:
    row = {}
    for n in [5, 7]:
        c, st = solve_cycle(n, lam)
        row[f'C{n}'] = {'c': c, 'f': 1 / c if c > 0 else None, 'status': st,
                        'theta': (n * math.cos(math.pi / n) / (1 + math.cos(math.pi / n)) if n == 7 else math.sqrt(5))}
    out[str(lam)] = row
    print(lam, {k: round(v['f'], 6) for k, v in row.items()})
json.dump(out, open('leak_corner_outputs.json', 'w'), indent=1)
