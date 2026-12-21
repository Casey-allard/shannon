#!/usr/bin/env python3
"""Phase 21: multistart SLSQP minimization of Q_C0* on P3."""
import json, math, os, sys, time
import numpy as np
from scipy.optimize import minimize, linprog
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
import qlib as Q
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
A, b, pts = Q.constraints3()
H = Q.Hvec(pts)
rng = np.random.default_rng(21)


def rand_vertex():
    r = linprog(rng.normal(size=Q.N), A_eq=A, b_eq=b, bounds=[(0, None)] * Q.N, method='highs')
    p = r.x; p[p < 1e-15] = 0; p /= p.sum(); return p


starts = [('H', H), ('uniform', np.ones(Q.N) / Q.N)]
v1 = rand_vertex(); v2 = rand_vertex()
starts += [('random_vertex_1', v1), ('random_vertex_2', v2),
           ('mix_0.95H_0.05v1', 0.95 * H + 0.05 * v1),
           ('mix_0.5H_0.5v2', 0.5 * H + 0.5 * v2)]
cons = {'type': 'eq', 'fun': lambda x: A @ x - b, 'jac': lambda x: A}
out = {}
for name, s in starts:
    out0 = float(Q.evaluate_q(s)[0])
    t = time.time()
    r = minimize(lambda x: Q.evaluate_q(x)[0], s, jac=lambda x: Q.grad_q(x)[0],
                 method='SLSQP', bounds=[(0, None)] * Q.N, constraints=cons,
                 options={'maxiter': 60, 'ftol': 1e-11, 'disp': False})
    rec = {'start': name, 'start_Q': out0, 'success': bool(r.success), 'message': str(r.message),
           'fun': float(r.fun), 'nit': int(r.nit), 'seconds': round(time.time() - t, 2),
           'Ares': float(np.max(np.abs(A @ r.x - b))), 'minp': float(r.x.min()),
           'Rfull': Q.evaluate_q(r.x)[1]['Rfull'], 'RJ': Q.evaluate_q(r.x)[1]['RJ']}
    out[name] = rec
    if rec['fun'] < out.get('best', {}).get('fun', 1e9):
        out['best'] = rec
        np.save(os.path.join(OUT, 'slsqp_best.npy'), r.x)
    with open(os.path.join(OUT, '02_slsqp.json'), 'w') as f:
        json.dump({k: v for k, v in out.items() if k != 'best'}, f, indent=2)
    print(name, rec, flush=True)
