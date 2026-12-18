#!/usr/bin/env python3
"""a02: LP optimal face vs L4/additive-energy (idempotence CS) constraints.

For d=2..8, solve the Q-Psi T=0 type LP (Delsarte only, max sum a).
Then on the optimal face (and on an optimal face point a*):
  - X = phi a: orbit-averaged |S_hat|^2 (X_0 = M = sum a)
  - check identity between sum_m N_m X_m^2 and sum_t a_t^2/N_t
  - compare sum_t a_t^2/N_t with M^2/7^d  (additive-energy CS inequality)
  - minimize/maximize sum_t a_t^2/N_t over the optimal face via LP/QP probes
"""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qpsi_lib import build_K, edge_mask

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

def data(d):
    ex = build_K(d, exact=True)
    ty = ex['types']; N = ex['N']; ka = ex['K_alg']
    al = 2.0 * math.cos(2.0 * math.pi / 7.0)
    K = ka[0].astype(float) + ka[1].astype(float) * al + ka[2].astype(float) * al ** 2
    phi = K / N[:, None]
    i0 = ty.index(tuple([d] + [0] * 3))
    em = edge_mask(ty)
    wt = np.array([sum(t[1:]) for t in ty])
    return dict(d=d, ty=ty, N=N, phi=phi, i0=i0, em=em, wt=wt, n=len(ty))

def solve(d, DD, T=0):
    n = DD['n']; phi = DD['phi']; i0 = DD['i0']; em = DD['em']; wt = DD['wt']
    Drows = np.array([m for m in range(n) if m != i0], dtype=int)
    Orows = np.array([m for m in range(n) if m != i0 and wt[m] <= T], dtype=int)
    A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
    E = np.vstack([np.eye(n)[i0][None, :], phi[Orows]]) if len(Orows) else np.eye(n)[i0][None, :]
    b_eq = np.zeros(len(E)); b_eq[0] = 1.0
    bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
    res = linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq,
                  bounds=bounds, method='highs')
    return res

if __name__ == '__main__':
    out = []
    for d in range(2, 9):
        DD = data(d); n = DD['n']; phi = DD['phi']; N = DD['N']; i0 = DD['i0']
        res = solve(d, DD, 0)
        a = res.x; M = float(a.sum()); val = -float(res.fun)
        X = phi @ a
        X[i0] = M  # phi[i0,:] = 1 already
        # identity check
        lhs = float((N * X ** 2).sum())
        en = float((a ** 2 / N).sum())
        rhs = float(7 ** d * M ** 2 * en)
        # Parseval check
        parse = float((N * X).sum()) / (7 ** d * M)
        rec = dict(d=d, status=int(res.status), M=M, theta_d=THETA ** d, ratio=M / THETA ** d,
                   X_min_nonzero=float(X[[m for m in range(n) if m != i0]].min()),
                   en=en, m2_over_7d=M * M / 7 ** d,
                   en_over_m2_7d=en / (M * M / 7 ** d),
                   sumN_X2=lhs, seven_d_M2_en=rhs, ratio_identity=(lhs / rhs if rhs else None),
                   parseval_rel=parse)
        print(d, json.dumps({k: (round(v, 10) if isinstance(v, float) else v) for k, v in rec.items() if k != 'theta_d'}), flush=True)
        out.append(rec)
    json.dump(out, open(os.path.join(HERE, 'results', 'a02_lp_opt_identity.json'), 'w'), indent=1)
