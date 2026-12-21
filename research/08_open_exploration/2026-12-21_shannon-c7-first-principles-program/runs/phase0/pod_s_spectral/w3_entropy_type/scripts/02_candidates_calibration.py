#!/usr/bin/env python3
"""Task 2/3/4: entropy/type candidates, collapse theorem checks, calibrations.

Candidate A (entangled / mixed test-state, = Rényi-infinity two-replica bound):
  For an orthonormal representation U=(u_i) of C5 (nonedges orthogonal) let
  v_x = tensor_t u_{x_t} for words x in the exact type class T_P.  For any
  independent set A subset T_P the v_x (x in A) are orthonormal.  Define
      tau_n(P,U) = max_{rho >= 0, tr rho = 1} min_{x in T_P} <v_x, rho v_x>
      B_n(P,U)   = -(1/n) log tau_n(P,U).
  B_n is a valid finite-level upper bound on (1/n) log alpha(C5^n[T_P]).

Theorem (proved in README; verified numerically here):
  lim_n B_n(P_n,U) = lambda_U(P) = min_{c unit} sum_i P_i log(1/<u_i,c>^2),
  and hence min_U lambda_U(P) = Marton lambda(C5,P).
  So the entangled/mixed test-state refinement collapses exactly to Marton's
  representation entropy asymptotically.  The proof uses the identity
      max_{||c||=1} sum_i P_i log <u_i,c>^2
        = min_{p in Delta} [ log || sum_i p_i |u_i><u_i| || + D(P||p) ]
  and the conditional product-Gibbs construction.

Candidate B (Rényi-k / purity family, k>1):
      B_{n,k}(P,U) = -(1/n) log ( min_{mu on T_P} Tr(rho_mu^k) )^{1/(k-1)}
  with rho_mu = sum_x mu_x |v_x><v_x|.  Since Tr(rho^k)^{1/(k-1)} <= ||rho||,
  B_{n,k} >= B_n = B_{n,infty}; k=infty is the strongest member and collapses
  to lambda_U.  k=2 is the purity / two-replica functional.
"""
import json
import os
import sys
import itertools
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize
from scipy.optimize import milp, LinearConstraint, Bounds
import scipy.sparse as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
sys.path.insert(0, os.path.join(HERE, 'scripts'))

import importlib.util
spec = importlib.util.spec_from_file_location('ml', os.path.join(HERE, 'scripts', '01_marton_lambda.py'))
ml = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ml)

U_UNIF = ml.rep(0.9045568953362846, 2.475353218620457)  # uniform-optimal rank-3 rep
C5_EDGES = [(i, (i + 1) % 5) for i in range(5)]


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def lambda_for_rep(U, P, nrep=25, seed=3):
    """min_{c unit} sum P log(1/<u_i,c>^2) for fixed representation U."""
    rng = np.random.default_rng(seed)

    def f(v):
        c = ml.cvec(v[0], v[1])[0]
        t = U @ c
        if np.min(np.abs(t)) < 1e-14:
            return 1e9
        return -2.0 * np.sum(P * np.log(np.abs(t)))
    best = 1e9
    for _ in range(nrep):
        r = minimize(f, rng.uniform([0.1, -np.pi], [np.pi - 0.1, np.pi]),
                     method='Nelder-Mead', options={'xatol': 1e-13, 'fatol': 1e-13, 'maxiter': 20000})
        rr = minimize(f, r.x, method='BFGS', options={'gtol': 1e-13, 'maxiter': 20000})
        best = min(best, r.fun, rr.fun)
    return float(best)


def type_words(P, n):
    counts = []
    for p in P:
        c = p * n
        if abs(c - round(c)) > 1e-9:
            raise ValueError(f'nP not integral: {c}')
        counts.append(int(round(c)))
    words = []

    def rec(prefix, rem):
        if sum(rem) == 0:
            words.append(tuple(prefix))
            return
        for sym in range(len(rem)):
            if rem[sym] > 0:
                rem[sym] -= 1
                rec(prefix + [sym], rem)
                rem[sym] += 1
    rec([], counts)
    return words


def denominator(P):
    from fractions import Fraction
    fr = [Fraction(float(p)).limit_denominator(200) for p in P]
    n = 1
    for f in fr:
        n = n * f.denominator // np.gcd(n, f.denominator)
    return n


def product_vectors(U, words):
    vecs = []
    for w in words:
        v = U[w[0]]
        for s in w[1:]:
            v = np.kron(v, U[s])
        vecs.append(v)
    return np.array(vecs)


def overlap_sdp(U, words, n):
    vecs = product_vectors(U, words)
    D = vecs.shape[1]
    rho = cp.Variable((D, D), symmetric=True)
    t = cp.Variable()
    cons = [rho >> 0, cp.trace(rho) == 1]
    for v in vecs:
        cons.append(cp.quad_form(v, rho) >= t)
    prob = cp.Problem(cp.Maximize(t), cons)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    return float(prob.value), float(-np.log(prob.value) / n), prob.status


def overlap_lower_bound_from_p(U, words, n, p=None):
    """B_n >= -(1/n) log lambda_max(sum p_x |v_x><v_x|); uniform p default."""
    vecs = product_vectors(U, words)
    T = len(words)
    if p is None:
        p = np.ones(T) / T
    A = (vecs * p[:, None]).T @ vecs
    lmax = float(np.linalg.eigvalsh(A)[-1])
    return float(-np.log(lmax) / n), lmax


def purity_bound(U, words, n):
    """k=2 Rényi/purity functional: m=min_mu mu^T K mu, K_xy=| <v_x,v_y> |^2."""
    vecs = product_vectors(U, words)
    K = (vecs @ vecs.T) ** 2
    T = len(words)
    mu = cp.Variable(T)
    cons = [mu >= 0, cp.sum(mu) == 1]
    prob = cp.Problem(cp.Minimize(cp.quad_form(mu, cp.psd_wrap(K))), cons)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    m = float(prob.value)
    return m, float(-np.log(m) / n), prob.status


def exact_alpha(adj):
    """Exact maximum independent set of a small graph via HiGHS MILP."""
    N = adj.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(N):
        for j in range(i + 1, N):
            if adj[i, j]:
                rows += [r, r]
                cols += [i, j]
                r += 1
    if r == 0:
        return N
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, N))
    res = milp(c=-np.ones(N), constraints=LinearConstraint(A, -np.inf * np.ones(r), np.ones(r)),
               integrality=np.ones(N), bounds=Bounds(np.zeros(N), np.ones(N)),
               options={'time_limit': 120})
    if res.x is None:
        return None
    return int(round(-res.fun))


def strong_adj(adj1, adj2):
    """strong product adjacency (including self as allow identical)."""
    A1 = adj1.astype(int) + np.eye(adj1.shape[0], dtype=int)
    A2 = adj2.astype(int) + np.eye(adj2.shape[0], dtype=int)
    P = np.kron(A1, A2)
    np.fill_diagonal(P, 0)
    return (P > 0).astype(int)


def c5_power_adj(n):
    adj = np.zeros((5, 5), dtype=int)
    for i in range(5):
        adj[i, (i + 1) % 5] = 1
    adj = adj + adj.T
    out = adj.copy()
    for _ in range(n - 1):
        out = strong_adj(out, adj)
    return out


def typeclass_adj(words, base_adj):
    """Induced strong-product graph on the given word list."""
    N = len(words)
    n = len(words[0])
    W = np.array(words, dtype=int)
    A = np.zeros((N, N), dtype=int)
    for a in range(N):
        for b in range(a + 1, N):
            ok = True
            for t in range(n):
                u, v = W[a, t], W[b, t]
                if u != v and base_adj[u, v] == 0:
                    ok = False
                    break
            if ok:
                A[a, b] = A[b, a] = 1
    return A


def build_g27():
    verts = ([('a', i) for i in range(6)] + [('b', i) for i in range(6)]
             + [('c', i, j) for i in range(6) for j in range(i + 1, 6)])

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == 'a' and tv == 'a':
            return False
        if tu == 'b' and tv == 'b':
            return False
        if (tu == 'a' and tv == 'b') or (tu == 'b' and tv == 'a'):
            return u[1] != v[1]
        if tu in ('a', 'b') and tv == 'c':
            return u[1] in (v[1], v[2])
        if tu == 'c' and tv in ('a', 'b'):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    A = np.zeros((27, 27), dtype=int)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return A


def lovasz_theta(adj):
    N = adj.shape[0]
    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(N):
        for j in range(i + 1, N):
            if adj[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    return float(prob.value)


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main():
    out = {}
    rng = np.random.default_rng(20261221)

    # ----- 1. variational identity numerical verification -----------------
    ident = []
    for trial in range(6):
        if trial == 0:
            U = U_UNIF
            P = np.array([2, 1, 1, 1, 2], float) / 7
        else:
            U = ml.rep(rng.uniform(0.2, 2.5), rng.uniform(0.2, 4.5))
            P = rng.dirichlet(np.ones(5))
        lamU = lambda_for_rep(U, P)
        # Fmax = -lamU; optimize min_p [log||A_p||+D]
        def KL(P, p):
            return float(np.sum(P * np.log(P / p)))

        def g(z):
            z = z - np.max(z)
            p = np.exp(z); p /= p.sum()
            A = (U * p[:, None]).T @ U
            return float(np.log(np.linalg.eigvalsh(A)[-1]) + KL(P, p))
        best = 1e9
        for _ in range(30):
            res = minimize(g, rng.normal(0, 1, 5), method='Nelder-Mead',
                           options={'xatol': 1e-12, 'fatol': 1e-12, 'maxiter': 20000})
            best = min(best, res.fun)
        ident.append(dict(trial=trial, lambda_U=lamU, min_p_log_norm_plus_D=float(best),
                          residual=float(best + lamU)))
    out['variational_identity_random_checks'] = ident

    # ----- 2. exact finite-level alpha and overlap bounds ------------------
    types = [
        ('adj_pair_n2', np.array([1, 1, 0, 0, 0]) / 2.0, 2),
        ('nonadj_pair_n2', np.array([1, 0, 1, 0, 0]) / 2.0, 2),
        ('nonadj_pair_n4', np.array([1, 0, 1, 0, 0]) / 2.0, 4),
        ('three_13_n3', np.array([1, 1, 1, 0, 0]) / 3.0, 3),
        ('four_14_n4', np.array([1, 1, 1, 1, 0]) / 4.0, 4),
        ('uniform_n5', np.ones(5) / 5.0, 5),
    ]
    finite = []
    A5 = c5_power_adj(1)
    for name, P, n_override in types:
        n = n_override
        words = type_words(P, n)
        adjT = typeclass_adj(words, A5)
        alpha_exact = exact_alpha(adjT)
        lam_min = ml.optimize_bracket(P, nstarts=20)[1][0] if n <= 5 else None
        lam_min = float(lam_min) if lam_min is not None else None
        lamU = lambda_for_rep(U_UNIF, P)
        rec = dict(name=name, P=[float(z) for z in P], n=n, T_size=len(words),
                   alpha_exact=alpha_exact,
                   finite_rate=float(np.log(alpha_exact) / n) if alpha_exact else None,
                   lambda_min_opt_over_reps=lam_min,
                   lambda_fixed_uniform_rep=lamU,
                   e_n_lambda_min=float(np.exp(n * lam_min)) if lam_min is not None else None)
        # overlap SDP only when total dimension is <= 81 (n<=4), plus exact n=5 skipped
        D = 3 ** n
        if D <= 81:
            tau, B, status = overlap_sdp(U_UNIF, words, n)
            rec.update(dict(tau_sdp=tau, B_overlap_sdp=B, overlap_status=status))
            lb_from_uniform_p, lmax = overlap_lower_bound_from_p(U_UNIF, words, n)
            rec['B_overlap_lower_uniform_p'] = lb_from_uniform_p
            rec['lmax_uniform_p'] = lmax
        else:
            lb_from_uniform_p, lmax = overlap_lower_bound_from_p(U_UNIF, words, n)
            rec['B_overlap_lower_uniform_p'] = lb_from_uniform_p
            rec['lmax_uniform_p'] = lmax
        # k=2 purity QP for |T| <= 130
        if len(words) <= 130:
            m2, B2, st2 = purity_bound(U_UNIF, words, n)
            rec.update(dict(purity_k2_min=float(m2), B_renyi_k2=float(B2), purity_status=st2))
        finite.append(rec)
    out['finite_type_calibrations'] = finite

    # ----- 3. unweighted finite levels C5^n and C7^n -----------------------
    out['finite_powers'] = {}
    for gname, graph in [('C5', A5), ('C7', None)]:
        if gname == 'C7':
            A = np.zeros((7, 7), dtype=int)
            for i in range(7):
                A[i, (i + 1) % 7] = 1
            A = A + A.T
            graph = A
        theta = lovasz_theta(graph)
        rec = dict(theta=theta)
        for p in [2, 3]:
            Gp = graph.copy()
            for _ in range(p - 1):
                Gp = strong_adj(Gp, graph)
            # for C7^3 use known value from record; MILP may be slower
            if gname == 'C7' and p == 3:
                a = 33
            else:
                a = exact_alpha(Gp)
            rec[f'alpha_power_{p}'] = a
            rec[f'root_{p}'] = float(a ** (1.0 / p)) if a else None
            rec[f'theta_power_{p}'] = float(theta ** p)
        out['finite_powers'][gname] = rec

    # ----- 4. G27 positive control -----------------------------------------
    G27 = build_g27()
    alpha_G27 = exact_alpha(G27)
    theta_G27 = lovasz_theta(G27)
    out['G27_control'] = dict(alpha=alpha_G27, theta=theta_G27,
                              man_rank_I_minus_A=int(np.linalg.matrix_rank(np.eye(27) - G27)),
                              note='G27 is SRG(27,10,1,5): alpha=6, Haemers minrank=7, theta=9. The G27 calibration gate asks a new spectral point to be <=7; theta-corner/Marton bounds evaluate to theta=9 and fail this gate.')

    # ----- 5. W32.3 window numbers -----------------------------------------
    theta7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
    win = []
    for x in [3.2588407547461085, 3.26, 3.265544, 3.27, 3.28, 3.30, 3.31, theta7]:
        win.append(dict(x=float(x), y_min_7_over_x=float(7 / x), y_max_G1_tight=float(np.sqrt(5))))
    out['W32_3_window'] = dict(theta7=float(theta7), rows=win)

    # ----- 6. weighted blow-up anchors -------------------------------------
    q = np.array([359, 19, 8, 8, 348], float)
    out['weighted_anchors'] = dict(q=[int(z) for z in q], qsum=int(q.sum()),
                                   alpha_w=367,
                                   alpha_w2_diagonal_code=int(sum(q[i] * q[(2 * i) % 5] for i in range(5))))
    # ----- 7. collapse data on the four main types -------------------------
    # fixed-rep lambda_U vs optimized lambda and the best finite-level B
    main_types = [
        ('U', np.ones(5) / 5.0),
        ('P2', np.array([2, 1, 1, 1, 2], float) / 7.0),
        ('pstar', np.array([0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])),
        ('qtype', q / q.sum()),
    ]
    out['main_type_lambda_fixed_uniform_rep'] = {}
    for name, P in main_types:
        out['main_type_lambda_fixed_uniform_rep'][name] = lambda_for_rep(U_UNIF, P)

    def jsonify(o):
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.floating):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, dict):
            return {k: jsonify(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [jsonify(v) for v in o]
        return o
    with open(os.path.join(OUT, '02_candidates_calibration.json'), 'w') as f:
        json.dump(jsonify(out), f, indent=2)

    print('identity residuals', [r['residual'] for r in ident])
    for r in finite:
        print(r['name'], 'n', r['n'], '|T|', r['T_size'], 'alpha', r['alpha_exact'], 'rate', r['finite_rate'],
              'lam_min', r['lambda_min_opt_over_reps'], 'lamU', r['lambda_fixed_uniform_rep'])
        if 'B_overlap_sdp' in r:
            print('   B_overlap_sdp', r['B_overlap_sdp'], 'tau', r['tau_sdp'], 'status', r['overlap_status'],
                  'B_lower_uniform_p', r['B_overlap_lower_uniform_p'])
        if 'B_renyi_k2' in r:
            print('   B_renyi_k2', r['B_renyi_k2'], 'm2', r['purity_k2_min'])
    print('finite powers', out['finite_powers'])
    print('G27', out['G27_control'])
    print('weighted anchors', out['weighted_anchors'])
    print('fixed U lambda', out['main_type_lambda_fixed_uniform_rep'])


if __name__ == '__main__':
    main()
