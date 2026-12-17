#!/usr/bin/env python3
# FI-4 proof-architecture: does weighted theta satisfy the fractional Shearer/Holder inequality?
# Test n=2 (cover {1},{2},{12}) and n=3 pair cover (alpha=1/2).
import numpy as np, cvxpy as cp, time, json, sys

def strong_allowed(n):
    B = np.eye(7)
    for i in range(7):
        B[i, (i+1) % 7] = B[i, (i-1) % 7] = 1.0
    M = np.array([[1.0]])
    for _ in range(n): M = np.kron(M, B)
    return M > 0.5

def theta_sdp(weights, allowed, solver='CLARABEL'):
    N = len(weights)
    Y = cp.Variable((N+1, N+1), symmetric=True)
    x = cp.diag(Y)[1:]
    iu, ju = np.triu_indices(N, 1)
    mask = allowed[iu, ju]
    # constraints
    cons = [Y >> 0, Y[0,0] == 1, Y[0,1:] == x]
    if mask.any():
        cons.append(Y[iu[mask]+1, ju[mask]+1] == 0)
    w = np.asarray(weights, float)
    prob = cp.Problem(cp.Maximize(w @ x), cons)
    t0=time.time()
    if solver == 'CLARABEL': val = prob.solve(solver='CLARABEL', tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    else: val = prob.solve(solver='SCS', eps=1e-7, max_iters=300000)
    return float(prob.value), prob.status, time.time()-t0

if __name__ == '__main__':
    out = {}
    for n in [1,2,3]:
        allowed = strong_allowed(n)
        val, st, el = theta_sdp(np.ones(7**n), allowed)
        out[f'base_{n}'] = dict(theta=val, status=st, sec=el)
        print('base', n, val, st, el, flush=True)
    rng = np.random.default_rng(20261217)
    # n=3 pair cover with alpha=1/2: w_v = sqrt(w01_ij * w02_ik * w12_jk)
    A3 = strong_allowed(3)
    for trial in range(int(sys.argv[1]) if len(sys.argv)>1 else 3):
        ws = {ij: np.exp(rng.normal(0, 0.7, 49)) for ij in [(0,1),(0,2),(1,2)]}
        # build combined weight on triples
        idx = np.arange(343)
        d = np.stack([(idx // 7**k) % 7 for k in range(3)], axis=1)
        for a,b in ws: pass
        w = np.ones(343)
        for (a,b), ww in ws.items(): w = w * ww[d[:,a]*7 + d[:,b]]**0.5
        lhs, stl, el = theta_sdp(w, A3)
        rhs_parts = [theta_sdp(ws[k], strong_allowed(2))[0] for k in ws]
        rhs = 0.5*sum(rhs_parts)
        out[f'n3_trial{trial}'] = dict(lhs=lhs, rhs=rhs, ratio=lhs/rhs, status=stl, sec=el)
        print('n3 trial', trial, 'lhs', lhs, 'rhs', rhs, 'ratio', lhs/rhs, stl, el, flush=True)
    json.dump(out, open('/tmp/fi4p_theta_holder_out.json','w'), indent=2)
    print('done')