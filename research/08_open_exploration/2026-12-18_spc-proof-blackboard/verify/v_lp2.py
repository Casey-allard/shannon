#!/usr/bin/env python3
"""Refinement of v_lp.py: theory-5 at the level m* on a fine E grid (step 0.005), with E_i balanced and also with
E_i free (X is then not linear, so only the balanced version is an LP); and a second LP solver (GLOP via cvxpy)
for v(0) and v(0.06) of spectral-8."""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.argv = sys.argv[:1]
HERE = Path(__file__).resolve().parent
src = (HERE / 'v_lp.py').read_text().split("out = {'v_of_c': {}}")[0]
exec(compile(src, 'v_lp_setup', 'exec'))          # same formulation (own file), no seat code
wa = [(w * ai[k]) @ E for k in range(3)]
waa = [((w * ai[i] * ai[j]) @ E) for i in range(3) for j in range(i + 1, 3)]
out = {}
for lvl_name, lvl in (('m*', mstar), ('T', T)):
    rows = []
    for Ev in np.arange(0.30, 1.2001, 0.005):
        A_eq = np.vstack([ones, wy] + [wa[k] for k in range(3)])
        b_eq = [1.0, lvl] + [lvl * Ev / 3] * 3
        res = linprog(-sum(waa) / lvl, A_ub=-Fy, b_ub=np.zeros(N), A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * nv,
                      method='highs')
        if res.status != 0:
            continue
        X = 2 * (-res.fun) - 2 * 3 * (Ev / 3) ** 2
        rows.append((float(Ev), float(X), float((w3 @ res.x) / lvl)))
    bx = max(rows, key=lambda r: r[1])
    out[lvl_name] = {'max_X': bx[1], 'at_E': bx[0], 'q_a3': bx[2]}
    print('fine grid, level %s: max X = %.4f at E = %.3f, q(a=3) = %.3f' % (lvl_name, bx[1], bx[0], bx[2]), flush=True)
import cvxpy as cp  # noqa: E402

y = cp.Variable(nv, nonneg=True)
for c in (0.0, 0.06, 0.07):
    prob = cp.Problem(cp.Minimize(wy @ y), [Fy @ y >= 0, (w3 - c * wy) @ y >= 0, ones @ y == 1])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=cp.GLOP)
    out['GLOP_v_%.2f' % c] = prob.value
    print('GLOP v(%.2f) = %.10f status %s' % (c, prob.value, prob.status))
(HERE / 'v_lp2.json').write_text(json.dumps(out, indent=1) + '\n')
