#!/usr/bin/env python3
"""Task 1: high-precision Marton lambda(C5,P) with primal/dual certificates.

Marton's fixed-type bound for C5 (orthonormal reps satisfy u_i . u_j = 0 for
NON-adjacent i,j, i.e. j-i = +-2 mod 5):

    lambda(C5,P) = min_{(u,c)} sum_i P_i log(1/<u_i,c>^2)
                 = H(P) + max_{x in TH_edges(C5)} sum_i P_i log x_i
                 = - max_{x in TH_edges(C5bar)} sum_i P_i log x_i.

TH_edges(G) = {x = ((c.u_i)^2)_i : u_i unit, u_i . u_j = 0 on edges of G}
(theta body, zeros on edges in its Gram SDP).

Two independent computations are reported for every P:
  (i)  cvxpy conic SDP on TH_edges(C5) and TH_edges(C5bar) (CLARABEL + SCS);
  (ii) scipy optimisation over the explicit 2-parameter rank-3 family of
       orthonormal representations of C5 in R^3 (all non-degenerate rank-3
       reps), with c optimised analytically/numerically.  Feasible reps give
       UPPER bounds on lambda; feasible theta-body points give LOWER bounds.
The explicit family therefore yields a two-sided bracket [LB,UB].
"""
import json
import os
import sys
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)

C5_EDGES = [(i, (i + 1) % 5) for i in range(5)]
C5BAR_EDGES = [(i, (i + 2) % 5) for i in range(5)]


def entropy(P):
    P = np.asarray(P, float)
    nz = P[P > 0]
    return float(-np.sum(nz * np.log(nz)))


# --------------------------------------------------------------------------
# theta-body SDP  (zeros on `edges`)
# --------------------------------------------------------------------------
def theta_body_maxlog(P, edges, solver='CLARABEL', tight=True):
    x = cp.Variable(5, pos=True)
    M = cp.Variable((5, 5), symmetric=True)
    es = set((min(a, b), max(a, b)) for a, b in edges)
    cons = [M[i, i] == x[i] for i in range(5)]
    for (i, j) in es:
        cons.append(M[i, j] == 0)
    Y = cp.bmat([[np.array([[1.0]]), cp.reshape(x, (1, 5), order='C')],
                 [cp.reshape(x, (5, 1), order='C'), M]])
    cons.append(Y >> 0)
    obj = cp.Maximize(cp.sum(cp.multiply(np.asarray(P, float), cp.log(x))))
    prob = cp.Problem(obj, cons)
    kw = {}
    if solver == 'CLARABEL' and tight:
        kw = dict(tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11,
                  tol_infeas_abs=1e-11, tol_infeas_rel=1e-11)
    if solver == 'SCS' and tight:
        kw = dict(eps=1e-9, max_iters=200000)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=getattr(cp, solver), **kw)
    return float(prob.value), np.array(x.value), prob.status


def weighted_theta(q, solver='CLARABEL'):
    q = np.asarray(q, float)
    sq = np.sqrt(q)
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, (i + 1) % 5] == 0 for i in range(5)]
    prob = cp.Problem(cp.Maximize(sq @ X @ sq), cons)
    kw = dict(tol_gap_abs=1e-13, tol_gap_rel=1e-13, tol_feas=1e-13,
              tol_infeas_abs=1e-13, tol_infeas_rel=1e-13) if solver == 'CLARABEL' else dict(eps=1e-10, max_iters=200000)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=getattr(cp, solver), **kw)
    Xv = np.array(X.value)
    th = float(prob.value)
    p = np.sqrt(q) * (Xv @ np.sqrt(q)) / th
    return th, p, Xv, prob.status


# --------------------------------------------------------------------------
# explicit rank-3 orthonormal representation family of C5
# u_i . u_j = 0 for |i-j| = 2 mod 5
# --------------------------------------------------------------------------
def rep(theta, phi, sign4=1.0):
    ct, st = np.cos(theta), np.sin(theta)
    cf, sf = np.cos(phi), np.sin(phi)
    u0 = np.array([1., 0., 0.])
    u1 = np.array([ct, st, 0.])
    u2 = np.array([0., cf, sf])
    u3 = np.array([0., 0., 1.])
    cr = np.array([st * sf, -ct * sf, ct * cf])
    cr = cr / np.linalg.norm(cr)
    return np.stack([u0, u1, u2, u3, sign4 * cr])


def rep_and_derivs(theta, phi):
    """return U (5,3), dU/dtheta, dU/dphi"""
    ct, st = np.cos(theta), np.sin(theta)
    cf, sf = np.cos(phi), np.sin(phi)
    U = rep(theta, phi)
    dth = np.zeros_like(U)
    dph = np.zeros_like(U)
    dth[1] = np.array([-st, ct, 0.])
    dph[2] = np.array([0., -sf, cf])
    cr = np.array([st * sf, -ct * sf, ct * cf])
    n2 = sf ** 2 + ct ** 2 * cf ** 2
    n = np.sqrt(n2)
    dcr_th = np.array([ct * sf, st * sf, -st * cf])
    dcr_ph = np.array([st * cf, -ct * cf, -ct * sf])
    dn_th = (-2 * st * ct * cf ** 2) / (2 * n)
    dn_ph = (2 * cf * sf * st ** 2) / (2 * n)
    dth[4] = (dcr_th * n - cr * dn_th) / n2
    dph[4] = (dcr_ph * n - cr * dn_ph) / n2
    return U, dth, dph


def cvec(alpha, beta):
    c = np.array([np.sin(alpha) * np.cos(beta), np.sin(alpha) * np.sin(beta), np.cos(alpha)])
    da = np.array([np.cos(alpha) * np.cos(beta), np.cos(alpha) * np.sin(beta), -np.sin(alpha)])
    db = np.array([-np.sin(alpha) * np.sin(beta), np.sin(alpha) * np.cos(beta), 0.])
    return c, da, db


def rep_lambda_grad(v, P, index_map=None):
    """objective = -2 sum P log|u_i.c| (this is lambda_rep to MINIMISE for the
    upper certificate).  index_map maps symbol i to rep index; None = identity.
    Returns (value, gradient wrt theta,phi,alpha,beta).
    """
    th, ph, al, be = v
    U, dth, dph = rep_and_derivs(th, ph)
    c, da, db = cvec(al, be)
    if index_map is not None:
        U = U[index_map]
        dth = dth[index_map]
        dph = dph[index_map]
    t = U @ c
    if np.min(np.abs(t)) < 1e-14:
        return 1e9, np.zeros(4)
    val = -2.0 * np.sum(P * np.log(np.abs(t)))
    gth = -2.0 * np.sum(P * (dth @ c) / t)
    gph = -2.0 * np.sum(P * (dph @ c) / t)
    gal = -2.0 * np.sum(P * (U @ da) / t)
    gbe = -2.0 * np.sum(P * (U @ db) / t)
    return float(val), np.array([gth, gph, gal, gbe])


def neg_lower_grad(v, P):
    """For the lower certificate: feasible x_i=(c.v_i)^2 with v_i=U_{2i},
    maximize H(P)+2 sum P log|c.v_i|.  Return negative of that."""
    th, ph, al, be = v
    U, dth, dph = rep_and_derivs(th, ph)
    idx = np.array([0, 2, 4, 1, 3])  # v_i = U_{2i mod 5}
    V = U[idx]
    dVth = dth[idx]
    dVph = dph[idx]
    c, da, db = cvec(al, be)
    t = V @ c
    if np.min(np.abs(t)) < 1e-14:
        return 1e9, np.zeros(4)
    H = entropy(P)
    val = H + 2.0 * np.sum(P * np.log(np.abs(t)))  # lower bound on lambda
    g = 2.0 * np.sum(P * (dVth @ c) / t)
    gph = 2.0 * np.sum(P * (dVph @ c) / t)
    gal = 2.0 * np.sum(P * (V @ da) / t)
    gbe = 2.0 * np.sum(P * (V @ db) / t)
    return -float(val), -np.array([g, gph, gal, gbe])


def optimize_bracket(P, nstarts=80, seed=20261221):
    P = np.asarray(P, float)
    rng = np.random.default_rng(seed)
    best_up = (1e9, None)
    best_lo = (-1e9, None)
    # upper certificate: feasible rep, minimise lambda_rep
    for _ in range(nstarts):
        v = rng.uniform([0.03, 0.03, 0.15, -np.pi], [np.pi - 0.03, np.pi - 0.03, np.pi - 0.15, np.pi])
        res = minimize(lambda z: rep_lambda_grad(z, P), v, jac=True, method='BFGS',
                       options=dict(gtol=1e-12, maxiter=5000))
        if res.fun < best_up[0]:
            # polish with Nelder-Mead then BFGS again
            r2 = minimize(lambda z: rep_lambda_grad(z, P), res.x, jac=True, method='BFGS',
                          options=dict(gtol=1e-14, maxiter=5000))
            if r2.fun < best_up[0]:
                best_up = (float(r2.fun), np.array(r2.x))
    # lower certificate: feasible point in TH_edges(C5), maximise
    for _ in range(nstarts):
        v = rng.uniform([0.03, 0.03, 0.15, -np.pi], [np.pi - 0.03, np.pi - 0.03, np.pi - 0.15, np.pi])
        res = minimize(lambda z: neg_lower_grad(z, P), v, jac=True, method='BFGS',
                       options=dict(gtol=1e-12, maxiter=5000))
        if -res.fun > best_lo[0]:
            r2 = minimize(lambda z: neg_lower_grad(z, P), res.x, jac=True, method='BFGS',
                          options=dict(gtol=1e-14, maxiter=5000))
            if -r2.fun > best_lo[0]:
                best_lo = (float(-r2.fun), np.array(r2.x))
    return best_lo, best_up


def full_lambda(P, nstarts=80):
    """Return dict with SDP values and explicit bracket."""
    P = np.asarray(P, float)
    H = entropy(P)
    val_C5, x_C5, st_C5 = theta_body_maxlog(P, C5_EDGES, 'CLARABEL')
    val_C5bar, x_C5bar, st_C5bar = theta_body_maxlog(P, C5BAR_EDGES, 'CLARABEL')
    lam_sdp_lower = H + val_C5              # lower bound (primal feasible in TH(C5))
    lam_sdp_upper = -val_C5bar              # upper bound (feasible x in TH(C5bar))
    (lo, lo_v), (up, up_v) = optimize_bracket(P, nstarts=nstarts)
    res = dict(
        P=[float(p) for p in P], H=float(H),
        lambda_via_TH_C5=float(lam_sdp_lower),
        lambda_via_TH_C5bar=float(lam_sdp_upper),
        sdp_status_C5=st_C5, sdp_status_C5bar=st_C5bar,
        exp_lambda_via_TH_C5=float(np.exp(lam_sdp_lower)),
        x_C5=[float(z) for z in x_C5], x_C5bar=[float(z) for z in x_C5bar],
        explicit_rep_upper=float(up), explicit_theta_lower=float(lo),
        bracket=[float(lo), float(up)], bracket_width=float(up - lo),
        rep_params_upper=[float(z) for z in up_v],
        lower_params=[float(z) for z in lo_v],
    )
    # lambda of complement graph C5bar: orthonormal reps with u_i.u_j=0 on
    # nonedges of C5bar = edges of C5.  This is H + max_{TH(C5bar)} log x.
    lam_bar = H + val_C5bar
    res['lambda_C5bar'] = float(lam_bar)
    res['split_sum'] = float(lam_sdp_lower + lam_bar)
    res['split_residual'] = float(res['split_sum'] - H)
    return res


def main():
    U = np.ones(5) / 5.0
    P2 = np.array([2, 1, 1, 1, 2], float) / 7.0
    q = np.array([359, 19, 8, 8, 348], float)
    qtype = q / q.sum()  # 742
    th, pstar, Xw, statusw = weighted_theta(q, 'CLARABEL')

    out = {}
    out['weighted_theta'] = dict(q=[int(z) for z in q], qsum=int(q.sum()),
                                 theta_w=float(th), p_star=[float(z) for z in pstar],
                                 status=statusw,
                                 p_star_matches_record_max_abs=float(np.max(np.abs(pstar - np.array(
                                     [0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])))),
                                 note='p* is the theta-optimal TYPE, not q/|q|')
    out['weighted_theta_identity'] = {}
    # recorded anchor checks
    anchors = {
        'U': U,
        'P2': P2,
        'pstar': pstar,
        'qtype': qtype,
    }
    for name, P in anchors.items():
        r = full_lambda(P)
        out.setdefault('points', {})[name] = r

    # identity check at p*: log theta_w = lambda(p*) + sum p* log q
    lam_p = out['points']['pstar']['explicit_rep_upper']
    rhs = lam_p + float(np.sum(pstar * np.log(q)))
    out['weighted_theta_identity'] = dict(
        log_theta_w=float(np.log(th)), lambda_pstar=float(lam_p),
        sum_p_log_q=float(np.sum(pstar * np.log(q))), rhs=float(rhs),
        residual=float(np.log(th) - rhs))
    # record anchor checks
    out['anchors'] = dict(
        lambda_U_expected_log_sqrt5=float(0.5 * np.log(5)),
        lambda_U_computed=out['points']['U']['explicit_rep_upper'],
        lambda_U_error=float(out['points']['U']['explicit_rep_upper'] - 0.5 * np.log(5)),
        lambda_P2_expected_record=0.7599959563,
        lambda_P2_computed=out['points']['P2']['explicit_rep_upper'],
        lambda_P2_error=float(out['points']['P2']['explicit_rep_upper'] - 0.7599959563),
        lambda_pstar_expected_record=0.141752247105,
        lambda_pstar_computed=lam_p,
        lambda_pstar_error=float(lam_p - 0.141752247105),
    )

    # interpolation family P(t) = (1-t) P2 + t pstar  and toward qtype
    fam_pstar = []
    fam_qtype = []
    for t in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
        Pt = (1 - t) * P2 + t * pstar
        r = full_lambda(Pt, nstarts=24)
        r['t'] = t
        fam_pstar.append(r)
        Pt2 = (1 - t) * P2 + t * qtype
        r2 = full_lambda(Pt2, nstarts=24)
        r2['t'] = t
        fam_qtype.append(r2)
    out['family_to_pstar'] = fam_pstar
    out['family_to_qtype'] = fam_qtype

    with open(os.path.join(OUT, '01_marton_lambda.json'), 'w') as f:
        json.dump(out, f, indent=2)

    # compact console summary
    print('weighted theta', th, 'p*', pstar)
    print('theta identity residual', out['weighted_theta_identity']['residual'])
    for name in ['U', 'P2', 'pstar', 'qtype']:
        r = out['points'][name]
        print(name, 'H=', r['H'], 'lambda_upper=', r['explicit_rep_upper'],
              'lambda_lower=', r['explicit_theta_lower'],
              'width=', r['bracket_width'],
              'TH_C5=', r['lambda_via_TH_C5'], 'TH_C5bar=', r['lambda_via_TH_C5bar'],
              'split_res=', r['split_residual'])
    print('anchors', out['anchors'])
    for r in fam_pstar:
        print('P(t=%.1f) pstar: lambda=%.15f width=%.2e' % (r['t'], r['explicit_rep_upper'], r['bracket_width']))
    for r in fam_qtype:
        print('P(t=%.1f) qtype: lambda=%.15f width=%.2e' % (r['t'], r['explicit_rep_upper'], r['bracket_width']))


if __name__ == '__main__':
    main()
