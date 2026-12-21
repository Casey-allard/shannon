#!/usr/bin/env python3
"""Task 1/4: dense rho_2 calibration on small graphs, paths, C7bar, and theta.

rho_2 = level-2 Lasserre (degree-4 SOS) bound (plain: no explicit mu>=0;
'pos' adds all mu_U>=0).
"""
import json
import os
import sys
import time
import warnings
import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
from rho2lib import (cycle_adj, path_adj, complete_adj, complement_adj,
                     rho2_dense, exact_alpha_milp)


def theta_sdp(adj, solver='CLARABEL'):
    n = adj.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=getattr(cp, solver), tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value), str(prob.status)


def main():
    graphs = {
        'K1': np.zeros((1, 1), dtype=int),
        'K2': complete_adj(2),
        'K3': complete_adj(3),
        'Kbar2': np.zeros((2, 2), dtype=int),
        'Kbar3': np.zeros((3, 3), dtype=int),
        'P2': path_adj(2),
        'P3': path_adj(3),
        'P4': path_adj(4),
        'P5': path_adj(5),
        'P6': path_adj(6),
        'P7': path_adj(7),
        'C4': cycle_adj(4),
        'C5': cycle_adj(5),
        'C6': cycle_adj(6),
        'C7': cycle_adj(7),
        'C7bar': complement_adj(cycle_adj(7)),
    }
    out = {'graphs': {}}
    for name, A in graphs.items():
        rec = {'n': int(A.shape[0]), 'edges': int(A.sum() // 2)}
        alpha, code = exact_alpha_milp(A)
        rec['alpha_exact'] = alpha
        rec['alpha_code_size'] = len(code) if code is not None else None
        th, st = theta_sdp(A)
        rec['theta_sdp'] = th
        rec['theta_status'] = st
        for var in ['plain', 'signed', 'pos']:
            r = rho2_dense(A, variant=var, solver='CLARABEL')
            rec[f'rho2_{var}'] = r['value']
            rec[f'rho2_{var}_status'] = r['status']
            rec[f'rho2_{var}_seconds'] = r['seconds']
            rec[f'basis_{var}'] = r['basis']
            rec[f'n_mu_vars_{var}'] = r['n_mu_vars']
        out['graphs'][name] = rec
        print(name, 'alpha', alpha, 'theta', round(th, 6),
              'rho2 plain/pos', rec['rho2_plain'], rec['rho2_pos'],
              'status', rec['rho2_plain_status'], rec['rho2_pos_status'])
    with open(os.path.join(OUT, '01_rho2_calibration.json'), 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
