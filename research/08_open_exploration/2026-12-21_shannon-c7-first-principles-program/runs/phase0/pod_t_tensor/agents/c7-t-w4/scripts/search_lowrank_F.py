"""Search for low-rank 7x7 matrices F of cyclic-tridiagonal form with nonzero diagonal:
    F_{a,a}=1, F_{a+1,a}=y_a, F_{a-1,a}=z_a  (indices mod 7).
Then T = sum_a e_a (x) e_a (x) f_a (where f_a is column a of F) is a P3-star-fitting
tensor with support only on db=0 triples: diagonal (0,0) plus (0,1) and (0,-1) orbits.
Its mode-1, mode-2 flattening ranks are 7 and its mode-3 flattening rank is rank(F).
The support is degeneration-free for the monomial <4> certificates found earlier.
We look for rank(F) <= 4 numerically (real and complex).
"""
import sys
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize

P = 7

def build_F(y, z, complex_=True):
    F = np.zeros((P, P), dtype=complex if complex_ else float)
    for a in range(P):
        F[a, a] = 1.0
        F[(a + 1) % P, a] += y[a]
        F[(a - 1) % P, a] += z[a]
    return F

def obj(x, complex_=True):
    if complex_:
        y = x[:P] + 1j * x[P:2 * P]
        z = x[2 * P:3 * P] + 1j * x[3 * P:]
        F = build_F(y, z, True)
        s = np.linalg.svd(F, compute_uv=False)
        return float((s[3:] ** 2).sum() / max(1e-30, (s ** 2).sum()))
    else:
        y = x[:P]; z = x[P:]
        F = build_F(y, z, False)
        s = np.linalg.svd(F, compute_uv=False)
        return float((s[3:] ** 2).sum() / max(1e-30, (s ** 2).sum()))

rng = np.random.default_rng(31415)
best_real = 1e9; best_cx = 1e9
for trial in range(400):
    x0 = rng.normal(size=14)
    res = minimize(obj, x0, args=(False,), method='L-BFGS-B', options={'maxiter': 1500, 'ftol': 1e-15, 'gtol': 1e-12})
    if res.fun < best_real:
        best_real = res.fun
        print('real trial', trial, 'best', best_real, flush=True)
        if res.fun < 1e-14:
            print('REAL FOUND', res.fun, np.round(res.x, 6), flush=True)
            np.save('outputs/_F_rank4_real.npy', res.x)
            break
for trial in range(200):
    x0 = rng.normal(size=28)
    res = minimize(obj, x0, args=(True,), method='L-BFGS-B', options={'maxiter': 1500, 'ftol': 1e-15, 'gtol': 1e-12})
    if res.fun < best_cx:
        best_cx = res.fun
        print('complex trial', trial, 'best', best_cx, flush=True)
        if res.fun < 1e-14:
            print('COMPLEX FOUND', res.fun, flush=True)
            np.save('outputs/_F_rank4_complex.npy', res.x)
            break
print('best real', best_real, 'best complex', best_cx)
