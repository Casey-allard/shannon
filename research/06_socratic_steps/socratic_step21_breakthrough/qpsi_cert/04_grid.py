#!/usr/bin/env python3
"""Step 04: full Q-Psi type-LP grid, d=1..12, T=0.. boundary (normalised phi = K/N).

For every optimal cell: value, ratio to theta^d, drop, primal/dual residual, dual certificate
objective (upper bound), and a check that the same dual is feasible.  Infeasible cells are
reported as the Rao/LP boundary, never as a drop.  Exact Farkas certificates (step 03) cover
the two numerically unresolved boundary cells d=11 T=7 and d=12 T=8.
"""
import numpy as np, math, json, os, time
from scipy.optimize import linprog
from qpsi_lib import build_K, edge_mask

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results')
os.makedirs(OUT, exist_ok=True)
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
# exact theta as root of x^3 + 7 x^2 - 49 x + 49 = 0 (positive root)

CACHE = {}
def data(d):
    if d not in CACHE:
        ex = build_K(d, exact=True)
        ty = ex['types']; N = ex['N']; ka = ex['K_alg']
        al = 2.0 * math.cos(2.0 * math.pi / 7.0)
        K = ka[0].astype(float) + ka[1].astype(float) * al + ka[2].astype(float) * al ** 2
        phi = K / N[:, None]
        i0 = ty.index(tuple([d] + [0] * 3))
        em = edge_mask(ty)
        wt = np.array([sum(t[1:]) for t in ty])
        CACHE[d] = dict(ty=ty, N=N, ka=ka, phi=phi, i0=i0, em=em, wt=wt, n=len(ty))
    return CACHE[d]

def solve_cell(d, T):
    D = data(d); n = D['n']; phi = D['phi']; i0 = D['i0']; em = D['em']; wt = D['wt']
    Drows = np.array([m for m in range(n) if m != i0], dtype=int)
    Orows = np.array([m for m in range(n) if m != i0 and wt[m] <= T], dtype=int)
    A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
    E = np.vstack([np.eye(n)[i0][None, :], phi[Orows]]) if len(Orows) else np.eye(n)[i0][None, :]
    b_eq = np.zeros(len(E)); b_eq[0] = 1.0
    bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
    t0 = time.time()
    res = linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method='highs')
    dt = time.time() - t0
    out = dict(d=int(d), T=int(T), status=int(res.status), solver_time=round(dt, 3), message=str(res.message)[:120])
    if res.status == 0:
        a = res.x; val = float(-res.fun); out['val'] = val; out['ratio'] = val / THETA ** d
        out['drop'] = -(math.log(val) - d * math.log(THETA)) / d
        # primal residuals
        out['a_neg'] = float(-a.min())
        out['a_edge_mass'] = float(a[em].sum())
        out['a_anchor'] = float(a[i0])
        ds = phi[Drows] @ a
        out['min_delsarte'] = float(ds.min()) if len(ds) else None
        if len(Orows) > 0:
            out['oa_resid'] = float(np.abs(phi[Orows] @ a).max())
        else:
            out['oa_resid'] = 0.0
        # dual certificate: y = -ineqlin.marginals >= 0; v = -eqlin.marginals
        if hasattr(res, 'ineqlin') and res.ineqlin is not None and res.eqlin is not None:
            y = -np.asarray(res.ineqlin.marginals, dtype=float)
            v = -np.asarray(res.eqlin.marginals, dtype=float)
            out['dual_y_min'] = float(y.min())
            out['dual_obj_vanchor'] = float(v[0])
            out['dual_gap'] = float(v[0] - val)
            slack = E.T @ v - phi[Drows].T @ y - 1.0
            out['dual_slack_min'] = float(slack[~em].min())
            out['dual_slack_min_all'] = float(slack.min())
            out['dual_ok'] = bool(slack[~em].min() > -1e-7 and y.min() > -1e-7)
        # extra: which low-weight OA equalities actually vanish for the optimal point?
        out['sum_a'] = float(a.sum())
        hs = []
        for ww in range(1, min(T, 4) + 1):
            o = [m for m in range(n) if wt[m] == ww]
            if o: hs.append(float(np.abs(phi[o] @ a).max()))
        out['oa_resid_by_wt'] = hs
    return out

def main():
    grid = []
    tmax = {}
    for d in range(1, 13):
        print('=== d', d, flush=True)
        best = None
        Tcap = d
        for T in range(0, Tcap + 1):
            r = solve_cell(d, T)
            grid.append(r)
            print(' d', d, 'T', T, 'status', r['status'], 'val', r.get('val'), 'ratio', r.get('ratio'),
                  'dual_ok', r.get('dual_ok'), 'slackmin', r.get('dual_slack_min'), flush=True)
            if r['status'] == 0:
                best = T
            elif r['status'] == 2:
                break
            elif r['status'] == 4:
                # boundary cell: expect exact Farkas certificate in 03; stop after recording
                print('   status 4 -> stop loop at d', d, 'T', T, flush=True)
                break
        tmax[str(d)] = best
        json.dump({'meta': {'theta': THETA, 'phi': 'K/N normalised'}, 'grid': grid, 'tmax': tmax},
                  open(os.path.join(OUT, '04_grid.json'), 'w'))
    print('tmax', tmax)
    # final summary
    opt = [r for r in grid if r['status'] == 0]
    print('optimal cells', len(opt), 'max |ratio-1|', max(abs(r['ratio'] - 1) for r in opt))
    print('min dual slack', min(r.get('dual_slack_min', 99) for r in opt))
    print('max oa resid', max(r.get('oa_resid', 0) for r in opt))

if __name__ == '__main__':
    main()
