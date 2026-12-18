#!/usr/bin/env python3
# red-team-2 independent FI-4 recomputation (fresh code; no import of fi4_test.py).
# Part A: reconstruct the certified 33-code from orbit 0 and use its TRUE uniform marginals.
# Part B: also recompute the lead's T-03 numbers from the KKT vector p (not a uniform code law).
import json, math
import numpy as np
import cvxpy as cp

ORB = '/home/callard/shannon/search/upper/c7_cube_33_orbits.txt'
PKT = '/tmp/p1proof_code33_0.600.npy'
OUT = '/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/red_team_2_fi4_out.json'

def adjacency(n):
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i - 1) % n] = A[i, (i + 1) % n] = 1.0
    return A

def tensor_adj(A, n):
    # confusability graph C7^{boxtimes n}: adjacency iff ALL coordinates adjacent or equal
    M = np.ones((7**n, 7**n), dtype=float)  # start with all pairs allowed
    for k in range(n):
        # letters equal or adjacent: B = I + A; combine via Kronecker
        B = np.eye(7) + A
        # distance replaced coordinatewise: construct with kron in order
        pass
    # direct build
    d = np.arange(7**n)
    digs = np.stack([(d // 7**k) % 7 for k in range(n)], axis=1)
    same_or_adj = np.zeros((7**n, 7**n), dtype=float)
    for i in range(7**n):
        diff = (digs[i][None, :] - digs) % 7
        same_or_adj[i] = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
    return same_or_adj

def decode_orbit0():
    rows = [l for l in open(ORB).read().splitlines() if l.strip() and not l.startswith('#')]
    f = rows[0].split()
    masks = [int(h, 16) for h in f[3:10]]
    pts = [(s, b // 7, b % 7) for s, mk in enumerate(masks) for b in range(49) if (mk >> b) & 1]
    assert len(pts) == 33
    return np.array(pts, dtype=int)

def check_independent(pts, A):
    n = len(pts); bad = 0
    for i in range(n):
        for j in range(i + 1, n):
            diff = (pts[i] - pts[j]) % 7
            if np.all((diff == 0) | (diff == 1) | (diff == 6)):
                bad += 1
    return bad

def theta_body_constraints(N, Adj):
    Y = cp.Variable((N + 1, N + 1), symmetric=True)
    x = cp.diag(Y)[1:]
    cons = [Y >> 0, Y[0, 0] == 1, Y[0, 1:] == x]
    iu, ju = np.triu_indices(N, 1)
    mask = Adj[iu, ju] > 0
    if mask.any():
        cons.append(Y[iu[mask] + 1, ju[mask] + 1] == 0)
    return Y, x, cons

def Lambda_sdp(q, Adj, solver, eps=1e-9):
    N = len(q); q = np.asarray(q, float); pos = q > 0
    Y, x, cons = theta_body_constraints(N, Adj)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(q[pos], cp.log(x[pos])))), cons)
    if solver == 'CLARABEL':
        prob.solve(solver='CLARABEL', tol_gap_abs=eps, tol_gap_rel=eps, tol_feas=eps)
    elif solver == 'SCS':
        prob.solve(solver='SCS', eps=1e-7, max_iters=300000)
    H = float(-(q[pos] * np.log(q[pos])).sum())
    return dict(solver=solver, status=prob.status, val=float(prob.value),
                Lambda=H + float(prob.value), H=H, x=np.asarray(x.value).ravel())

def weighted_theta(weights, Adj, solver='CLARABEL'):
    N = len(weights)
    Y, x, cons = theta_body_constraints(N, Adj)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(weights, x))), cons)
    prob.solve(solver=solver, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    return float(prob.value), prob.status

def pair_marginals_from_weights(p, n):
    d = np.arange(7**n)
    digs = np.stack([(d // 7**k) % 7 for k in range(n)], axis=1)
    out = {}
    for a in range(n):
        for b in range(a + 1, n):
            q = np.zeros(49)
            np.add.at(q, digs[:, a] * 7 + digs[:, b], p)
            out[f'{a}{b}'] = q
    return out

def main():
    A7 = adjacency(7)
    A2 = tensor_adj(A7, 2)
    pts = decode_orbit0()
    bad = check_independent(pts, A7)
    idx33 = pts[:, 0] * 49 + pts[:, 1] * 7 + pts[:, 2]
    pkk = np.load(PKT).astype(float)
    q_unif = pair_marginals_from_weights(np.ones(343) / 33 * np.isin(np.arange(343), idx33), 3)
    q_pkk = pair_marginals_from_weights(pkk, 3)
    res = {'decode': {'n': 33, 'bad_pairs': int(bad), 'all_in_pkk_support': bool((pkk[idx33] > 0).all()),
                      'pkk_support': int((pkk > 0).sum()), 'pkk_on_code_mass': float(pkk[idx33].sum()),
                      'H_uniform_code': float(-(np.ones(33)/33 * np.log(np.ones(33)/33)).sum())},
           'uniform_code': {}, 'kkt_p': {}}
    for label, qs in [('uniform_code', q_unif), ('kkt_p', q_pkk)]:
        for k, q in qs.items():
            cl = Lambda_sdp(q, A2, 'CLARABEL', 1e-9)
            scs = Lambda_sdp(q, A2, 'SCS')
            x = cl['x'].copy(); x = np.maximum(x, 0)
            w = q[x > 0] / x[x > 0]   # candidate dual weight from KKT of log SDP
            wt, wst = weighted_theta(w, A2, 'CLARABEL')
            res[label][k] = dict(H=cl['H'], Lam_clarabel=cl['Lambda'], Lam_scs=scs['Lambda'],
                                 status_clarabel=cl['status'], status_scs=scs['status'],
                                 theta_from_dual_weight=wt, exp_Lambda=math.exp(cl['Lambda']),
                                 dual_consistency_rel=wt / math.exp(cl['Lambda']) - 1.0,
                                 nnz=int((q > 0).sum()))
            print(label, k, res[label][k])
    for label in ['uniform_code', 'kkt_p']:
        arr = [res[label][k]['Lam_clarabel'] for k in ['01', '02', '12']]
        res[label]['tri'] = 0.5 * sum(arr)
        res[label]['log33'] = math.log(33)
        res[label]['margin'] = res[label]['tri'] - math.log(33)
        print(label, '0.5 sum Lambda', res[label]['tri'], 'margin', res[label]['margin'])
    json.dump(res, open(OUT, 'w'), indent=2, default=float)
    print('wrote', OUT)

if __name__ == '__main__': main()
