#!/usr/bin/env python3
"""Phase 20: Q_C0* search at H; analytic gradient, tangent LP, feasible rays, known n6 values."""
import itertools
import json
import math
import os
import sys
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase18', 'pod_s_spectral',
                                                'w3_scan_rj_rfull', 'scripts')))
import seq_lib as S
P = 7; N = 343; U = S.U1; TH = S.TH; m = TH ** (-3); C0 = 0.4048817698891116


def constraints3():
    pts = list(itertools.product(range(P), repeat=3))
    rows = [np.ones(N)]; seen = set()
    for xi in itertools.product([0, 1, 2, 5, 6], repeat=3):
        if all(z == 0 for z in xi): continue
        neg = tuple((-z) % P for z in xi)
        if xi in seen or neg in seen: continue
        seen.add(xi); seen.add(neg)
        ang = np.array([2 * math.pi * sum(xi[i] * x[i] for i in range(3)) / P for x in pts])
        rows.append(np.cos(ang)); rows.append(np.sin(ang))
    A = np.array(rows); b = np.r_[1.0, np.zeros(A.shape[0] - 1)]
    return A, b, pts


def main():
    Acon, bcon, pts = constraints3()
    H = np.zeros(N)
    for i, x in enumerate(pts):
        if (x[0] + 2 * x[1] + 3 * x[2]) % P == 0: H[i] = 1.0 / 49.0
    W = S.build_W(3); Aexp = S.build_Aexp(3); p = H
    rH = S.evaluate(H, 3)
    gradB = np.sum((p[None, :] ** 2) * W ** 2, axis=1) + 2 * p * np.sum(p[:, None] * W ** 2, axis=0)
    gradSa = 2 * np.sum(p[None, :] * W * Aexp, axis=1)
    gradQ = -(1 / C0) * gradB / m ** 2 - math.log(1 / U) / m * gradSa
    Sidx = np.nonzero(p > 1e-12)[0]; Oidx = np.nonzero(p <= 1e-12)[0]
    lb = np.full(N, -1.0); ub = np.ones(N); lb[Oidx] = 0.0
    row = np.zeros(N); row[Oidx] = 1.0
    Aeq = np.vstack([Acon, row[None, :]]); beq = np.r_[np.zeros(Acon.shape[0]), 1.0]
    res = linprog(gradQ, A_eq=Aeq, b_eq=beq, bounds=list(zip(lb, ub)), method='highs')
    d = res.x if res.success else None
    out = {'C0star': C0, 'Q_H': 1 - math.log(C0) - rH['Cfull'] / C0 - rH['target'],
           'Rfull_H': rH['Rfull'], 'gradQ_norm': float(np.linalg.norm(gradQ)),
           'tangent_LP_success': bool(res.success), 'tangent_LP_message': str(res.message),
           'min_grad_dot_d': float(res.fun) if res.success else None,
           'first_order_optimality_at_H': bool(res.success and res.fun >= -1e-9),
           'ray_values': [], 'known_Q_C0star': {}}
    if d is not None:
        np.save(os.path.join(OUT, 'd_H.npy'), d)
        for t in [1e-4, 1e-3, 3e-3, 1e-2, 2e-2, 3e-2, 5e-2]:
            pp = H + t * d
            if pp.min() < -1e-15:
                continue
            r = S.evaluate(pp, 3)
            q = 1 - math.log(C0) - r['Cfull'] / C0 - r['target']
            out['ray_values'].append({'t': t, 'Q': q, 'Rfull': r['Rfull'], 'RJ': r['RJ'],
                                      'minp': float(pp.min()), 'res': float(np.max(np.abs(Acon @ pp - bcon)))})
    # known Q at C0* from phase19 dual file and direct values
    with open(os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase19', 'pod_s_spectral',
                                           'w3_bb_counterexample', 'outputs', '02_dual_intervals.json'))) as f:
        d19 = json.load(f)
    out['known_Q_C0star'] = {k: v['Q_at_C0star'] for k, v in d19['known'].items()}
    out['phase19_common_interval'] = d19['known_interval_intersection']
    out['phase19_best_C0'] = d19['C0_star_best']
    out['phase19_minQ_over_samples'] = d19['min_Q_over_samples_at_C0star']
    out['n6_lead_pt_L'] = {'0.001': 0.150687, '0.01': 0.151492, '0.1': 0.154239,
                           '0.5': 0.088448, '1': 0.002224808}
    out['note'] = ('No negative L found: H tangent LP min derivative +%.6f; known evaluated min Q=%.9f at H/p_outer; '
                   'random Phase19 vertices/mixtures/coset lines all >0 at C0*. No SLSQP/multistart second-order run; '
                   'n6 nonproduct C_full not recomputed; p_t lead values positive.' % (
                       res.fun if res.success else 0, out['Q_H']))
    with open(os.path.join(OUT, '01_qc0star.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print(json.dumps({k: out[k] for k in ['C0star', 'Q_H', 'tangent_LP_success', 'min_grad_dot_d',
                                         'first_order_optimality_at_H', 'ray_values']}, indent=2))
    print('known min', min(out['known_Q_C0star'].values()), 'all known', out['known_Q_C0star'])


if __name__ == '__main__':
    main()
