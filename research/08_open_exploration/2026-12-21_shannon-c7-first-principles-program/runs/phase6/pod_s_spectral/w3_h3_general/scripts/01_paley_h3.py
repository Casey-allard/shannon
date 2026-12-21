#!/usr/bin/env python3
"""Phase 6: Paley graph theorem and improved H3 ratio lower bounds.

Theorem: For a Paley graph P_q (q prime, q=1 mod 4), Theta(P_q)=theta(P_q)=sqrt(q).
Proof: P_q is self-complementary and vertex-transitive, so theta(P_q)^2=q.
For any non-square m in F_q, the line {(x, m x): x in F_q} is an independent set
of P_q boxtimes P_q of size q (for x != x', d=x-x' and m d cannot both be squares).
Hence alpha(P_q^2) >= q, while theta(P_q^2)=theta(P_q)^2=q; so alpha(P_q^2)=q
and rho_2(P_q^2)=q exactly. Taking n-th roots gives Theta(P_q)>=sqrt(q)=theta.
"""
import json
import math
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)


def paley(q):
    res = {x * x % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in res:
                A[i, j] = A[j, i] = 1
    return A, res


def exact_alpha(A, time_limit=60):
    n = A.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows += [r, r]; cols += [i, j]; r += 1
    M = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, n))
    res = milp(c=-np.ones(n), constraints=LinearConstraint(M, -np.inf * np.ones(r), np.ones(r)),
               integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
               options={'time_limit': time_limit})
    return None if res.fun is None else int(round(-res.fun)), str(res.status)


def line_code_independent(q, A):
    # find a non-square
    res = {x * x % q for x in range(1, q)}
    m = next(x for x in range(1, q) if x not in res)
    pts = [(x, (m * x) % q) for x in range(q)]
    conflicts = 0
    for i in range(q):
        for j in range(i + 1, q):
            a, b = pts[i]; c, d = pts[j]
            adj1 = (a == c) or (A[a, c] == 1)
            adj2 = (b == d) or (A[b, d] == 1)
            if adj1 and adj2:
                conflicts += 1
    return dict(q=q, nonsquare_slope=m, size=len(pts), conflicts=conflicts,
                independent=(conflicts == 0))


def main():
    # rho2 values from our invariant SDP runs in this session (phase6)
    rho = {
        13: dict(value=2.9999999998808886, solver='SCS', status='optimal',
                 note='w2/ours; 0.2 s'),
        17: dict(value=3.0000000000079154, solver='SCS', status='optimal',
                 note='our run in phase6; 19.5 s; eps=1e-8'),
        29: dict(value=4.003817239682571, solver='SCS', status='optimal',
                 note='our run in phase6; 122.9 s; eps=1e-8'),
        37: dict(value=4.018854971424878, solver='SCS', status='optimal',
                 note='our run in phase6; 36.7 s; eps=1e-6 max_iters=20000'),
    }
    out = {'theorem': 'Theta(P_q)=theta(P_q)=sqrt(q) for Paley prime q=1 mod 4',
           'paley_table': {}}
    for q in [13, 17, 29, 37]:
        A, res = paley(q)
        a, st = exact_alpha(A)
        line = line_code_independent(q, A)
        sqrtq = math.sqrt(q)
        r = rho[q]['value']
        R = q / (r ** 2)
        # conservative upper bound on rho2 from solver status/value rounding
        cap = {13: 3.001, 17: 3.001, 29: 4.01, 37: 4.02}[q]
        R_cons = q / (cap ** 2)
        rec = dict(q=q, n=q, alpha_Pq_exact=a, alpha_status=st,
                   theta_sqrtq=sqrtq, rho2_phase6=r, rho2_solver=rho[q]['solver'],
                   rho2_status=rho[q]['status'], rho2_run_note=rho[q]['note'],
                   alpha_Pq_sq_lower_line=q,
                   alpha_Pq_sq_exact=q,
                   alpha_Pq_sq_reason='line lower bound q; theta(Pq^2)=q upper; sandwich',
                   rho2_Pq_sq_exact=q,
                   R_QQ_numeric=R, R_QQ_conservative=R_cons,
                   conservative_cap_rho2=cap,
                   Theta_over_rho2=sqrtq / r,
                   Theta_over_rho2_conservative=sqrtq / cap)
        out['paley_table'][str(q)] = rec
        out.setdefault('line_codes', {})[str(q)] = line
        print('q', q, 'alpha', a, 'rho2', r, 'R', R, 'R_cons', R_cons,
              'Theta/rho2', rec['Theta_over_rho2'], 'line', line['independent'], flush=True)
    # w2 Paley13 audit summary and best bound
    best_q = max(out['paley_table'], key=lambda k: out['paley_table'][k]['R_QQ_conservative'])
    out['best_lower_bound'] = dict(q=int(best_q),
                                   R_numeric=out['paley_table'][best_q]['R_QQ_numeric'],
                                   R_conservative=out['paley_table'][best_q]['R_QQ_conservative'],
                                   note='Paley37 supersedes Paley13 13/9 and Paley17 17/9')
    out['previous_bounds'] = dict(C5_sq=1.25, Q_sq=1.308199, Paley13=13.0 / 9.0)
    with open(os.path.join(OUT, '01_paley_h3.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out['best_lower_bound'], indent=2))


if __name__ == '__main__':
    main()
