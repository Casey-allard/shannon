#!/usr/bin/env python3
"""Independent adversarial checks for the founding-lab reports.

This file is written by the adversary seat only inside checks/adversary/.
It re-derives the points we flag as needing correction, independent of the
reports' own helper functions where practical.
"""
from __future__ import annotations
import json, math, itertools, pathlib, sys
import numpy as np
from scipy.optimize import linprog
import cvxpy as cp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from theta_sdp_solutions_rerun import kernel_basis

ROOT = pathlib.Path(__file__).resolve().parent
REPO = ROOT.parents[3]
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)

def cycle_adj(b):
    A = np.zeros((b, b))
    for i in range(b):
        A[i, (i + 1) % b] = A[(i + 1) % b, i] = 1.0
    return A

def theta_corner_entropy(adj):
    """Compute exp(max_P H_{TH(G)}(P)); by vertex-transitivity maximizer is uniform.
    TH(G) = {a: X = [[1,a^T],[a,diag(a)]] >= 0, X_{ij}=0 for edges ij}.
    """
    N = adj.shape[0]
    X = cp.Variable((N + 1, N + 1), symmetric=True)
    a = X[1:, 1:]
    # use a separate vector variable for log
    av = cp.Variable(N)
    cons = [X >> 0, X[0, 0] == 1.0, X[0, 1:] == av, cp.diag(a) == av, av >= 1e-8]
    for i in range(N):
        for j in range(i + 1, N):
            if adj[i, j]:
                cons.append(X[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Maximize((1.0 / N) * cp.sum(cp.log(av))), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in ('optimal', 'optimal_inaccurate'), prob.status
    return float(np.exp(-prob.value)), float(prob.value), prob.status

def main():
    out = {}
    # --- 1. theta-corner convention: H_{TH(G)} is n/theta(G), not theta(G) (except C5) ---
    res = {}
    for name, adj, th in (
        ('C5', cycle_adj(5), TH5),
        ('C7', cycle_adj(7), TH7),
        ('C7bar', 1.0 - np.eye(7) - cycle_adj(7), 7.0 / TH7),
    ):
        expH, hval, status = theta_corner_entropy(adj)
        N = adj.shape[0]
        res[name] = {'exp_H_TH': expH, 'log': -hval, 'status': status,
                     'N_over_theta': N / th, 'theta': th}
    out['theta_corner_entropy'] = res

    # --- 2. R0 identity on all 980 n=2 optima, with the *stated* lambda2^n bound ---
    TXT = REPO / 'research/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt'
    codes = [[int(x) for x in l.split()] for l in TXT.read_text().splitlines() if l.strip()]
    lam = np.array([1 + math.cos(2 * math.pi * k / 7) / math.cos(math.pi / 7) for k in range(7)])
    lam0, lam1, lam2 = map(float, lam[[0, 1, 2]])
    Lmax = lam1 * lam0
    delta = 1.0 - 10.0 / TH7 ** 2
    eps_list = []; Q_list = []; errs = []
    for C in codes:
        pts = [(v // 7, v % 7) for v in C]
        sh = {}
        for k in itertools.product(range(7), repeat=2):
            z = sum(complex(math.cos(2 * math.pi * (k[0] * a + k[1] * b) / 7),
                            math.sin(2 * math.pi * (k[0] * a + k[1] * b) / 7)) for a, b in pts)
            sh[k] = abs(z) ** 2
        nonZ = [k for k in sh if not (k == (0, 0) or k[0] in (3, 4) or k[1] in (3, 4))]
        Q = sum(lam[k[0]] * lam[k[1]] * sh[k] for k in nonZ) / (49 * 10)
        e = sum(sh[k] for k in nonZ) / (49 * 10)
        Q_list.append(Q); eps_list.append(e); errs.append(abs(Q - delta))
    margin_l2sq = min(q - (lam2 ** 2) * e for q, e in zip(Q_list, eps_list))
    margin_l2 = min(q - lam2 * e for q, e in zip(Q_list, eps_list))
    margin_hi = min(Lmax * e - q for q, e in zip(Q_list, eps_list))
    out['R0_980'] = {'count': len(codes), 'delta': delta, 'max_abs_Q_delta': max(errs),
                     'eps_min': min(eps_list), 'eps_max': max(eps_list),
                     'margin_correct_lambda2sq_lower': margin_l2sq,
                     'margin_script_used_lambda2_lower': margin_l2,
                     'margin_upper_Lmax': margin_hi}

    # --- 3. rank-8 witness reconstruction ---
    N = 49
    xs = [(i // 7, i % 7) for i in range(N)]
    # real basis of K_2 = constants + characters with some coordinate in {3,4}
    vecs = []
    for k in itertools.product(range(7), repeat=2):
        if k == (0, 0) or k[0] in (3, 4) or k[1] in (3, 4):
            vc = np.array([math.cos(2 * math.pi * (k[0] * x[0] + k[1] * x[1]) / 7) for x in xs])
            vs = np.array([math.sin(2 * math.pi * (k[0] * x[0] + k[1] * x[1]) / 7) for x in xs])
            vecs.append(vc)
            if np.linalg.norm(vs) > 1e-10:
                vecs.append(vs)
    # Use the same explicit kernel basis as the seat script (basis orientation is part of the
    # saved-coordinate claim); verify orthonormality and that it spans the same character space.
    M = np.array(vecs).T
    B = kernel_basis(7, 2)
    assert B.shape == (49, 25), B.shape
    orth_err = float(np.max(np.abs(B.T @ B - np.eye(25))))
    # projection residual of M onto span(B)
    span_err = float(np.max(np.abs(M - B @ (B.T @ M))))
    V = np.load(ROOT / 'rank8_factor_c7sq.npy')
    X = B @ (V @ V.T) @ B.T
    edges = []
    for i in range(N):
        for j in range(i + 1, N):
            d = [(xs[i][t] - xs[j][t]) % 7 for t in range(2)]
            if all(x in (0, 1, 6) for x in d):
                edges.append((i, j))
    ev = np.linalg.eigvalsh(X)
    out['rank8'] = {'B_shape': list(B.shape), 'V_shape': list(V.shape), 'V_dtype': str(V.dtype),
                    'B_orth_err': orth_err, 'M_span_err': span_err,
                    'trace': float(np.trace(X)), 'objective': float(X.sum()),
                    'theta_sq': TH7 ** 2, 'max_abs_edge': float(max(abs(X[i, j]) for i, j in edges)),
                    'eig_min': float(ev[0]), 'rank_gt_1e-8': int((ev > 1e-8).sum()),
                    'eig_above_1e-8': ev[ev > 1e-8].tolist()}

    # --- 4. cubic / norm bound numerical verification ---
    roots = np.sort(np.roots([1.0, 7.0, -49.0, 49.0]).real)
    th3 = roots[0]
    th2 = roots[1]
    poly = lambda x: x ** 3 + 7 * x ** 2 - 49 * x + 49
    ratroots = [r for r in (1, -1, 7, -7, 49, -49) if abs(poly(r)) < 1e-12]
    row = []
    for n in range(1, 9):
        fl = math.floor(TH7 ** n)
        # tightest integer M is floor(theta^n); also check ceil
        gap = min(abs(TH7 ** n - fl), abs(TH7 ** n - (fl + 1)))
        lb = 1.0 / (4.0 * (TH7 * abs(th3)) ** n)
        row.append({'n': n, 'floor': fl, 'min_gap_to_integer': gap,
                    'claimed_lb': lb, 'holds': bool(gap >= lb),
                    'relative_lb': lb / TH7 ** n})
    out['cubic'] = {'roots': roots.tolist(), 'residual_at_theta': abs(poly(TH7)),
                    'rational_roots': ratroots, 'theta_times_abs_theta3': TH7 * abs(th3),
                    'norm_bound_rows': row}

    # --- 5. Fact-1 check on a non-vertex-transitive graph (P4): exp(max_P H)=chi_f ---
    # max_P H = min_{a in STAB} max_v log(1/a_v); STAB = conv{1_I}; LP over lambda_S.
    def frac_chromatic(adj):
        n = len(adj)
        IS = []
        for mask in range(1 << n):
            vs = [i for i in range(n) if (mask >> i) & 1]
            if all(not adj[u][v] for u, v in itertools.combinations(vs, 2)):
                IS.append(vs)
        # min sum x_S s.t. sum_{S ni v} x_S >=1
        A = np.zeros((n, len(IS)))
        for j, S in enumerate(IS):
            for v in S:
                A[v, j] = 1.0
        r = linprog(np.ones(len(IS)), A_ub=-A, b_ub=-np.ones(n), bounds=[(0, None)] * len(IS), method='highs')
        return float(r.fun), IS

    def graph_entropy_max(adj):
        n = len(adj)
        chi, IS = frac_chromatic(adj)
        # max_P H(G,P) = log(1/max{t: t 1 in STAB(G)}).
        # LP: maximize t s.t. t <= sum_{S ni v} lam_S, sum lam=1, lam>=0.
        A_ub = np.zeros((n, len(IS) + 1))
        for v in range(n):
            for j, S in enumerate(IS):
                if v in S:
                    A_ub[v, j] = -1.0
            A_ub[v, -1] = 1.0
        Aeq = np.zeros((1, len(IS) + 1))
        Aeq[0, :len(IS)] = 1.0
        c = np.zeros(len(IS) + 1); c[-1] = -1.0
        r = linprog(c, A_ub=A_ub, b_ub=np.zeros(n), A_eq=Aeq, b_eq=np.array([1.0]),
                    bounds=[(0, None)] * (len(IS) + 1), method='highs')
        tstar = float(-r.fun)
        return float(1.0 / tstar), chi, tstar

    # P4: vertices 0-1-2-3
    AP4 = np.array([[0,1,0,0],[1,0,1,0],[0,1,0,1],[0,0,1,0]], dtype=float)
    eH, chi, tstar = graph_entropy_max(AP4)
    out['graph_entropy_P4'] = {'exp_max_H': eH, 'chi_f': chi, 't_star': tstar,
                               'equal': bool(abs(eH - chi) < 1e-8)}
    AC5 = cycle_adj(5)
    eH5, chi5, tstar5 = graph_entropy_max(AC5)
    out['graph_entropy_C5'] = {'exp_max_H': eH5, 'chi_f': chi5, 't_star': tstar5,
                               'equal': bool(abs(eH5 - chi5) < 1e-8)}

    (ROOT / 'independent_checks.json').write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))

if __name__ == '__main__':
    main()
