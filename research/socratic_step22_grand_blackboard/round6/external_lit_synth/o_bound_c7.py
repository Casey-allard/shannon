#!/usr/bin/env python3
"""Quick falsifier test: Hermitian-fitting upper bounds on Li's O(G) (arXiv:2612.15316).

For any Hermitian fitting matrix F of G (F_gg = 1, F_gg' = 0 for non-adjacent g,g'):
   O(G) <= rank(F) * max_g |F|_gg                 (eq. 16, paper)
   O(G) <= max_g (|F|^(1/2))_gg * Tr |F|^(1/2)     (eq. 17, paper)
and Theta_*(G) <= O(G) (Theorem 7), so any value below theta(G) would prove Theta(G)<theta(G).

On a cycle, after diagonal-unitary gauge a Hermitian fitting matrix is
F = I + W, W the weighted adjacency (n real edge weights).  We minimize both bounds
over (i) circulant F = I + alpha*A and (ii) general weighted-cycle F.

Result on C7: min eq17 = 4.474873734 (general), 5.484477 (circulant) > theta(C7)=3.317667207.
Result on C5: min eq17 (general) given in JSON; see output; all > sqrt(5)=2.2360679.
No drop; the Hermitian-fitting bound is weak on cycle graphs.
"""
import json
import numpy as np
from scipy.optimize import differential_evolution, minimize_scalar

def fmat(r):
    n = len(r)
    F = np.eye(n)
    for i in range(n):
        F[i, (i + 1) % n] += r[i]
        F[(i + 1) % n, i] += r[i]
    return F

def b17(r):
    F = fmat(r)
    w, V = np.linalg.eigh(F)
    s = np.sqrt(np.abs(w))
    A = (V * s) @ V.T
    return float(np.max(np.diag(A)) * np.sum(s))

def b16(r):
    F = fmat(r)
    w, V = np.linalg.eigh(F)
    diag = (V * V) @ np.abs(w)
    return float(np.sum(np.abs(w) > 1e-9) * np.max(diag))

out = {}
for n in (5, 7):
    theta = 2 * n * np.cos(np.pi / n) / (1 + np.cos(np.pi / n)) if n == 5 else 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
    # C5: theta = sqrt(5) exactly via formula?  for odd cycle theta(C_n)= n cos(pi/n)/(1+cos(pi/n)) for C5 = sqrt5
    theta = n * np.cos(np.pi / n) / (1 + np.cos(np.pi / n))
    c = np.cos(2 * np.pi * np.arange(n) / n)
    circ17 = float(min((min(np.sum(np.sqrt(np.abs(1 + 2 * a * c))) ** 2 / n for a in np.linspace(-3, 3, 6001))), 1e9))
    res17 = differential_evolution(b17, [(-2, 2)] * n, tol=1e-10, seed=1, maxiter=2000)
    res16 = differential_evolution(b16, [(-2, 2)] * n, tol=1e-10, seed=1, maxiter=2000)
    out[str(n)] = {
        'theta': float(theta),
        'circ_eq17_min': circ17,
        'general_eq17_min': float(res17.fun),
        'general_eq17_r': [float(x) for x in res17.x],
        'general_eq16_min': float(res16.fun),
        'ratio_eq17_over_theta': float(res17.fun / theta),
    }
    print('n', n, json.dumps(out[str(n)]))
print(json.dumps(out, indent=1))
with open('o_bound_c7_results.json', 'w') as f:
    json.dump(out, f, indent=1)
