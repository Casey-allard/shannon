#!/usr/bin/env python3
"""Step 03: exact rational Farkas infeasibility certificates for the two boundary cells
   d=11 T=7  and  d=12 T=8  (=> d=12 T=9,10 by monotonicity).

Method: solve an L1-minimising strict Farkas LP with margin 1 (rational scaling), round
the multipliers to a common denominator Q=10^4, then verify in exact arithmetic in Q(alpha)
that  u >= 0  and  sum_m u_m phi_m(t) + sum_m v_m phi_m(t) + 1_{t=0} <= 0  for all non-edge t.
"""
import numpy as np, json, os, math
from fractions import Fraction
from scipy.optimize import linprog
from qpsi_lib import build_K, edge_mask
from qpsi_exact import sign_elem

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results')

def get_phi(d):
    ex = build_K(d, exact=True)
    ty = ex['types']; N = ex['N']; ka = ex['K_alg']
    al = 2.0 * math.cos(2.0 * math.pi / 7.0)
    K = ka[0].astype(float) + ka[1].astype(float) * al + ka[2].astype(float) * al ** 2
    phi = K / N[:, None]
    i0 = ty.index(tuple([d] + [0] * 3))
    em = edge_mask(ty)
    wt = np.array([sum(t[1:]) for t in ty])
    return ty, N, ka, phi, i0, em, wt

def strict_ray(d, T):
    ty, N, ka, phi, i0, em, wt = get_phi(d)
    n = len(ty); ne = ~em
    Drows = np.array([m for m in range(n) if m != i0], dtype=int)
    Orows = np.array([m for m in range(n) if m != i0 and wt[m] <= T], dtype=int)
    nD, nO = len(Drows), len(Orows)
    # vars: u(nD)>=0, vp(nO)>=0, vn(nO)>=0 ; sum u + sum vp + sum vn minimal
    # constraints: P[Drows].T u + P[Orows].T (vp-vn) <= -1 - e_i0   (nonedge t)
    A = np.zeros((ne.sum(), nD + 2 * nO))
    A[:, :nD] = phi[Drows].T[ne]
    A[:, nD:nD+nO] = phi[Orows].T[ne]
    A[:, nD+nO:] = -phi[Orows].T[ne]
    b = -1.0 - np.eye(n)[i0][ne]
    c = np.ones(nD + 2 * nO)
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(0, None)] * (nD + 2 * nO), method='highs')
    assert res.status == 0, res.message
    x = res.x
    u = x[:nD]; v = x[nD:nD+nO] - x[nD+nO:]
    return ty, N, ka, phi, i0, em, wt, Drows, Orows, u, v, res.fun

def exact_check(d, T, U, V, Q):
    """Verify U>=0 and lhs_t <= 0 exactly for all non-edge types t (integers U,V; scale Q)."""
    ty, N, ka, phi, i0, em, wt = get_phi(d)
    n = len(ty)
    Drows = [m for m in range(n) if m != i0]
    Orows = [m for m in range(n) if m != i0 and wt[m] <= T]
    assert len(U) == len(Drows) and len(V) == len(Orows)
    if int(np.min(U)) < 0:
        return {'ok': False, 'reason': 'negative u'}
    # precompute weights w_m = float multiplier / N_m as Fractions
    w = {}
    for r, m in enumerate(Drows):
        if U[r] != 0: w[m] = Fraction(int(U[r]), int(N[m]))
    for r, m in enumerate(Orows):
        if V[r] != 0: w[m] = w.get(m, Fraction(0)) + Fraction(int(V[r]), int(N[m]))
    targets = [t for t in range(n) if not em[t]]
    worst = None; nviol = 0; nzero = 0
    for t in targets:
        c0 = c1 = c2 = Fraction(0)
        for m, wm in w.items():
            c0 += wm * int(ka[0][m, t]); c1 += wm * int(ka[1][m, t]); c2 += wm * int(ka[2][m, t])
        if t == i0: c0 += Q
        s = sign_elem(c0, c1, c2)
        if s > 0: nviol += 1
        if s == 0: nzero += 1
    return {'ok': nviol == 0, 'nviol': int(nviol), 'nzero': int(nzero), 'ntargets': len(targets)}

def main():
    out = {'meta': {'method': 'strict Farkas LP, margin 1, L1-min, common-denominator rounding, exact Q(alpha) verification'}}
    certs = {}
    for d, T in [(11, 7), (12, 8)]:
        ty, N, ka, phi, i0, em, wt, Drows, Orows, u, v, l1 = strict_ray(d, T)
        print('d', d, 'T', T, 'L1 solution', l1, 'u max', u.max(), 'min u', u.min(), flush=True)
        # clip numerical negative u and round to integers over common denominator Q
        uc = np.maximum(u, 0.0)
        for Q in (10 ** 4, 10 ** 5, 10 ** 6):
            U = np.round(uc * Q).astype(np.int64)
            V = np.round(v * Q).astype(np.int64)
            print('  try Q', Q, 'U>=0', U.min() >= 0, 'max lhs float', (phi[Drows].T @ (U / Q) + phi[Orows].T @ (V / Q) + np.eye(len(ty))[i0])[~em].max(), flush=True)
            if U.min() < 0: continue
            chk = exact_check(d, T, U, V, Q)
            print('   exact_check', chk, flush=True)
            if chk['ok']:
                certs[f'{d}_{T}'] = {'d': int(d), 'T': int(T), 'Q': int(Q),
                                     'nD': len(Drows), 'nO': len(Orows),
                                     'Drows': [int(x) for x in Drows], 'Orows': [int(x) for x in Orows],
                                     'U': [int(x) for x in U], 'V': [int(x) for x in V],
                                     'exact_check': chk}
                break
        out['certs'] = certs
        json.dump(out, open(os.path.join(OUT, '03_farkas_certificates.json'), 'w'))
        print('saved after', d, T, flush=True)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ('U','V','Drows','Orows')} for k, v in certs.items()}, indent=1))

if __name__ == '__main__':
    main()
