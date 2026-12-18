"""01: Marton lambda(C5,p*) and theta-optimal type p* for P* = C5[359,19,8,8,348].

Formulations checked against the Step-19 record:
  theta_w(q)  = max { sum_ij sqrt(q_i q_j) X_ij : X>=0, tr X=1, X_ij=0 on cycle edges }  (d6_scan)
  lambda(q)   = H(q) + max { sum_i q_i log x_i : Y>=0, Y00=1, Y_{i+1,i+1}=Y_{0,i+1},
                                          Y_{i+1,j+1}=0 for cycle edges }  (TH form)
  lambda(q)   = inf_s { log theta_w(exp(s)) - q.s }                        (convex dual)
  p*          = d log theta_w / d log q   (envelope; p_i = sqrt(q_i)(X sqrt(q))_i / theta_w)
"""
import json, math
import numpy as np
import cvxpy as cp

W = np.array([359.0, 19.0, 8.0, 8.0, 348.0])
PENT = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]

def wtheta(q, tol=1e-12):
    q = np.asarray(q, float); s = np.sqrt(q)
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[a, b] == 0 for a, b in PENT]
    pr = cp.Problem(cp.Maximize(s @ X @ s), cons)
    pr.solve(solver="CLARABEL", tol_gap_abs=tol, tol_gap_rel=tol)
    assert pr.status in ("optimal", "optimal_inaccurate"), pr.status
    return float(pr.value), X.value

def theta_and_type(q):
    th, X = wtheta(q); s = np.sqrt(np.asarray(q, float))
    p = s * (X @ s) / th
    return th, p, X

def lam_th(q, tol=1e-11):
    """lambda(q) via the theta-body SDP: H(q) + max sum q_i log x_i."""
    q = np.asarray(q, float); n = len(q)
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    x = cp.hstack([Y[i + 1, i + 1] for i in range(n)])
    cons = [Y >> 0, Y[0, 0] == 1]
    for i in range(n):
        cons.append(Y[0, i + 1] == Y[i + 1, i + 1])
    cons += [Y[i + 1, j + 1] == 0 for i in range(n) for j in range(i + 1, n)
             if (i, j) in PENT or (j, i) in PENT]
    pr = cp.Problem(cp.Maximize(q @ cp.log(x)), cons)
    pr.solve(solver="CLARABEL", tol_gap_abs=tol, tol_gap_rel=tol)
    assert pr.status in ("optimal", "optimal_inaccurate"), pr.status
    qq = q[q > 0]; H = -float(np.sum(qq * np.log(qq)))
    return H + float(pr.value), x.value

def lam_inf(q, starts=None):
    """lambda(q) = inf_s [log theta_w(exp(s)) - q.s] by Nelder-Mead."""
    from scipy.optimize import minimize
    q = np.asarray(q, float)
    f = lambda s: math.log(wtheta(np.exp(s))[0]) - float(q @ s)
    if starts is None:
        starts = [np.zeros(5), np.log(W), np.ones(5) * math.log(20.0)]
    best = None
    for s0 in starts:
        r = minimize(f, s0, method="Nelder-Mead",
                     options=dict(maxiter=8000, maxfev=20000, xatol=1e-9, fatol=1e-13))
        if best is None or r.fun < best.fun: best = r
    return float(best.fun), best.x

def H(p):
    p = np.asarray(p, float)
    return float(-np.sum(p[p > 0] * np.log(p[p > 0])))

out = {}
th, pstar, X = theta_and_type(W)
out["theta_w_Pstar"] = th
out["pstar"] = pstar.tolist()
out["sum_pstar"] = float(pstar.sum())
out["lambda_pstar_from_theta"] = float(math.log(th) - pstar @ np.log(W))
out["H_pstar"] = H(pstar)
lam, xvec = lam_th(pstar)
out["lambda_pstar_TH"] = lam
lam_inf, s_inf = lam_inf(pstar)
out["lambda_pstar_inf"] = lam_inf
out["xvec_TH"] = np.asarray(xvec).tolist()
out["exp_lam"] = float(math.exp(lam))

thU, pU, _ = theta_and_type(np.ones(5))
lamU, _ = lam_th(np.ones(5))
out["theta_C5"] = thU; out["lambda_uniform"] = lamU; out["log_sqrt5"] = 0.5 * math.log(5)
out["type_at_uniform"] = pU.tolist()

sigma = [0, 2, 4, 1, 3]
ps = pstar[sigma]
lam_s, _ = lam_th(ps)
out["lambda_sigma_pstar"] = lam_s
out["H_pstar_minus_sum_lam"] = out["H_pstar"] - lam - lam_s

def nearest_type(n, p):
    import itertools
    best = None
    for c in itertools.product(range(n + 1), repeat=5):
        if sum(c) != n: continue
        q = np.array(c, float) / n
        d = float(np.abs(q - p).sum())
        if best is None or d < best[0]: best = (d, q, c)
    return best

for n in (2, 3, 4, 5, 6, 10, 20):
    d, q, c = nearest_type(n, pstar)
    out[f"nearest_type_n{n}"] = {"counts": list(c), "q": q.tolist(), "L1_to_pstar": d,
                                  "H": H(q), "lambda_TH": lam_th(q)[0]}

with open("results/01_marton.json", "w") as f:
    json.dump(out, f, indent=1)
for k, v in out.items():
    if isinstance(v, float): print(f"{k}: {v:.10f}")
    elif isinstance(v, list) and len(v) <= 8 and all(isinstance(z, (int, float)) for z in v):
        print(k, np.round(v, 6))
    else: print(k, v)
print("pstar sum", pstar.sum())
print("lambda via TH %.12f ; inf %.12f ; theta %.12f ; log theta - p.log w %.12f" % (
    lam, lam_inf, math.log(th), out["lambda_pstar_from_theta"]))
print("Marton split residual:", out["H_pstar_minus_sum_lam"])
