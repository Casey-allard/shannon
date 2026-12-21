#!/usr/bin/env python3
"""Independent verification of the 49-vertex quotient graph Q_H = Q(1,2,3):
  reconstruction from D={0,1,6}^3 quotient by line (1,2,3) in Z7^3;
  n=49, 26-regular, 637 edges, connected; alpha=4 (exact brute + MILP);
  omega=8; theta(Q_H)=5.216754752740535... via CLARABEL SDP and exact
  algebraic formula -35+98y-42y^2, y=2cos(pi/7), with rational interval and
  polynomial identity theta(C7)^3/7 = -35+98y-42y^2 mod (y^3-y^2-2y+1).
Writes JSON receipt with --out.
"""
import sys, os, json, math, time, itertools
from fractions import Fraction as F
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qh_core
import sharp_certifier as sc


def milp_alpha(A):
    n = A.shape[0]
    iu = np.triu_indices(n, 1)
    mask = A[iu] == 1
    edges = np.stack([iu[0][mask], iu[1][mask]], axis=1)
    m = edges.shape[0]
    M = coo_matrix((np.ones(2 * m), (np.repeat(np.arange(m), 2), edges.reshape(-1))),
                   shape=(m, n)).tocsr()
    # maximize sum x -> minimize -sum x
    res = milp(c=-np.ones(n), constraints=LinearConstraint(M, -np.inf * np.ones(m), np.ones(m)),
               integrality=np.ones(n), bounds=Bounds(0, 1))
    assert res.success, res.message
    val = int(round(-res.fun))
    sol = [int(i) for i in np.where(res.x > 0.5)[0]]
    return val, sol


def max_clique(A):
    return milp_alpha(1 - A - np.eye(A.shape[0], dtype=np.int8))


def main():
    t0 = time.time()
    out = {}
    verts, A = qh_core.adjacency()
    S0 = qh_core.S0()
    n = A.shape[0]
    deg = A.sum(axis=1)
    out['reconstruction'] = {
        'B': [1, 2, 3], 'D3_size': 26, 'quotient_S_size': len(qh_core.quotient_S()),
        'S0_size': len(S0), 'S0': sorted([list(s) for s in S0]),
        'n': n, 'regular_degrees': sorted(set(deg.tolist())),
        'edges': int(A.sum() // 2), 'symmetric': bool(np.array_equal(A, A.T)),
        'self_loops': int(np.trace(A)),
    }
    assert n == 49 and set(deg.tolist()) == {26} and int(A.sum() // 2) == 637
    assert np.array_equal(A, A.T) and int(np.trace(A)) == 0
    # connected
    seen = {0}; stack = [0]
    while stack:
        u = stack.pop()
        for v in np.where(A[u] == 1)[0]:
            if int(v) not in seen:
                seen.add(int(v)); stack.append(int(v))
    out['reconstruction']['connected'] = (len(seen) == 49)
    assert len(seen) == 49
    # eigenvalues
    ev = np.linalg.eigvalsh(A.astype(float))
    out['eigenvalues'] = {'distinct': sorted(set(np.round(ev, 9).tolist())),
                          'lambda_min': float(ev.min()), 'lambda_max': float(ev.max())}
    # alpha exact: MILP + brute count independent 4-sets and verifier no extension to 5
    alpha_milp, witness = milp_alpha(A)
    # brute count independent 4-sets and check each cannot be extended
    adj_masks = []
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adj_masks.append(m)
    allmask = (1 << n) - 1
    indep4 = 0
    extendable = 0
    for comb in itertools.combinations(range(n), 4):
        # independent iff no edge among comb
        ok = True
        mask = 0
        for v in comb:
            if adj_masks[v] & mask:
                ok = False; break
            mask |= 1 << v
        if ok:
            indep4 += 1
            # common non-neighbours (not self, not adjacent to any)
            closed = mask
            for v in comb:
                closed |= adj_masks[v]
            if (~closed) & allmask:
                extendable += 1
    omega_milp, clique_wit = max_clique(A)
    # check witness independent
    wset = set(witness)
    confw = sum(1 for a in wset for b in wset if a < b and A[a, b])
    out['alpha'] = {'milp_alpha': alpha_milp, 'milp_witness': witness,
                    'witness_conflicts': confw,
                    'independent_4sets_count': indep4,
                    'independent_4sets_extendable_to_5': extendable,
                    'brute_alpha': 4 if (indep4 > 0 and extendable == 0) else None}
    assert alpha_milp == 4 and confw == 0 and indep4 == 735 and extendable == 0
    out['omega'] = {'milp_omega': omega_milp, 'clique_witness': clique_wit}
    assert omega_milp == 8
    # theta via CLARABEL SDP
    import cvxpy as cp
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges_idx = np.argwhere(np.triu(A, k=1) == 1)
    cons.append(X[edges_idx[:, 0], edges_idx[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    try:
        prob.solve(solver='CLARABEL', tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    except Exception:
        prob.solve(solver='CLARABEL')
    theta_sdp = float(prob.value)
    min_eig_X = float(np.linalg.eigvalsh(X.value).min())
    tr_err = float(abs(np.trace(X.value) - 1))
    # exact algebraic formula with rational intervals
    c_iv = sc._cos_mpi7_interval(60)
    ylo, yhi = 2 * c_iv[0], 2 * c_iv[1]
    # thetaQ(y) = -35 + 98 y - 42 y^2 ; derivative 98-84y <0 for y~1.8, so decreasing
    thQ_lo = -35 + 98 * yhi - 42 * yhi * yhi
    thQ_hi = -35 + 98 * ylo - 42 * ylo * ylo
    th7_lo, th7_hi = sc.theta_interval(60)
    # polynomial identity: (2+y)^3 * (-35+98y-42y^2) == 49 y^3 mod (y^3-y^2-2y+1)
    def pmul(a, b):
        r = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i + j] += x * y
        return r
    def modm(a):
        a = a[:]
        while len(a) >= 4:
            c = a[-1]
            if c:
                d = len(a) - 4
                for k, coef in enumerate([1, -2, -1, 1]):
                    a[d + k] -= c * coef
            a.pop()
        return a + [0] * (4 - len(a))
    cub = pmul([2, 1], pmul([2, 1], [2, 1]))
    lhs = modm(pmul(cub, [-35, 98, -42]))
    rhs = modm([0, 0, 0, 49])
    out['theta'] = {
        'theta_sdp_CLARABEL': theta_sdp, 'X_min_eig': min_eig_X, 'X_trace_err': tr_err,
        'formula': '-35 + 98*y - 42*y^2, y=2cos(pi/7)',
        'formula_interval_float': [float(thQ_lo), float(thQ_hi)],
        'formula_interval_width': float(thQ_hi - thQ_lo),
        'sdp_minus_formula_mid': float(theta_sdp - float((thQ_lo + thQ_hi) / 2)),
        'theta_C7_cubed_over_7_interval_float': [float(th7_lo ** 3 / 7), float(th7_hi ** 3 / 7)],
        'algebraic_identity_thetaC7_cubed_over_7_eq_thetaQ_mod_minpoly': bool(lhs == rhs),
        'algebraic_identity_lhs_mod': lhs, 'algebraic_identity_rhs_mod': rhs,
        'theta_C7': 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
    }
    assert abs(theta_sdp - float((thQ_lo + thQ_hi) / 2)) < 1e-7
    assert lhs == rhs
    out['time_s'] = round(time.time() - t0, 2)
    print(json.dumps({k: v for k, v in out.items() if k != 'reconstruction'}, indent=2), flush=True)
    print('reconstruction summary', {k: v for k, v in out['reconstruction'].items() if k != 'S0'}, flush=True)
    if '--out' in sys.argv:
        def conv(v):
            if isinstance(v, F): return str(v)
            if isinstance(v, dict): return {k: conv(x) for k, x in v.items()}
            if isinstance(v, list): return [conv(x) for x in v]
            return v
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(conv(out), f, indent=2)


if __name__ == '__main__':
    main()
