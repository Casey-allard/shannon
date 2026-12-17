#!/usr/bin/env python3
# FI-4 proof architecture: test whether log theta(G^n,e^s) satisfies the fractional Shearer inequality
#   beta(sum_j alpha_j s_j o pi_j) <= sum_j alpha_j beta(s_j).
# beta(s)=log theta(G^n,e^s)=log max_{x in TH} sum_v e^{s_v} x_v.
# n=2 cover {1},{2},{12}; n=3 pair cover alpha=1/2. SCS first, high-accuracy retries after.
import numpy as np, cvxpy as cp, time, json, sys

def strong_allowed(n):
    B = np.eye(7)
    for i in range(7): B[i, (i+1) % 7] = B[i, (i-1) % 7] = 1.0
    M = np.array([[1.0]])
    for _ in range(n): M = np.kron(M, B)
    return M > 0.5

A1 = strong_allowed(1); A2 = strong_allowed(2); A3 = strong_allowed(3)
def theta_sdp(w, allowed, solver='SCS', eps=1e-6, mi=500000):
    N = len(w); w = np.asarray(w, float)
    Y = cp.Variable((N+1, N+1), symmetric=True); x = cp.diag(Y)[1:]
    iu, ju = np.triu_indices(N, 1); mask = allowed[iu, ju]
    cons = [Y >> 0, Y[0,0] == 1, Y[0,1:] == x, Y[iu[mask]+1, ju[mask]+1] == 0]
    p = cp.Problem(cp.Maximize(w @ x), cons)
    t0 = time.time()
    if solver == 'SCS': val = p.solve(solver='SCS', eps=eps, max_iters=mi)
    else: val = p.solve(solver='CLARABEL', tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    return float(val), p.status, time.time()-t0

def mk_idx(n):
    idx = np.arange(7**n)
    return np.stack([(idx // 7**k) % 7 for k in range(n)], axis=1)

if __name__ == '__main__':
    rng = np.random.default_rng(424242)
    out = {'base': {}}
    for n, An in [(1,A1),(2,A2),(3,A3)]:
        v, st, el = theta_sdp(np.ones(7**n), An)
        out['base'][n] = dict(theta=v, logtheta=v**(1/n), status=st, sec=el)
        print('base', n, v, v**(1/n), st, el, flush=True)
    d2 = mk_idx(2)
    for tr in range(12):
        t = float(rng.choice([0.1,0.25,0.5,0.75,0.9]))
        s1 = rng.normal(0, 1.0, 7); s2 = rng.normal(0, 1.0, 7); s12 = rng.normal(0, 1.0, 49)
        w = np.exp(t*s12 + (1-t)*(s1[d2[:,0]] + s2[d2[:,1]]))
        lhs, stl, el = theta_sdp(w, A2)
        rhs = (1-t)*(theta_sdp(np.exp(s1), A1)[0] + theta_sdp(np.exp(s2), A1)[0]) + t*theta_sdp(np.exp(s12), A2)[0]
        out[f'n2_{tr}'] = dict(t=t, lhs=lhs, rhs=rhs, slack=rhs-lhs, rel=(rhs-lhs)/rhs, status=stl, sec=el)
        print('n2', tr, 't', t, 'lhs', lhs, 'rhs', rhs, 'slack', rhs-lhs, stl, flush=True)
    d3 = mk_idx(3)
    for tr in range(12):
        s01 = rng.normal(0,1.0,49); s02 = rng.normal(0,1.0,49); s12 = rng.normal(0,1.0,49)
        w = np.exp(0.5*(s01[d3[:,0]*7+d3[:,1]] + s02[d3[:,0]*7+d3[:,2]] + s12[d3[:,1]*7+d3[:,2]]))
        lhs, stl, el = theta_sdp(w, A3)
        rhs = 0.5*(theta_sdp(np.exp(s01),A2)[0] + theta_sdp(np.exp(s02),A2)[0] + theta_sdp(np.exp(s12),A2)[0])
        out[f'n3_{tr}'] = dict(lhs=lhs, rhs=rhs, slack=rhs-lhs, rel=(rhs-lhs)/rhs, status=stl, sec=el)
        print('n3', tr, 'lhs', lhs, 'rhs', rhs, 'slack', rhs-lhs, stl, flush=True)
    json.dump(out, open('/tmp/fi4p_fshearer_out.json','w'), indent=2)
    print('saved')