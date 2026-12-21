"""04_lambda_dual_cert.py -- dual certificates and high-precision checks for
lambda(C5,P).

Two independent computations of lambda(C5,P):
 (a) primal theta-body entropy SDP  lambda = H(P) + max_{x in TH(C5)} sum P_i log x_i
 (b) dual (Legendre) formula  lambda(P) = inf_s [ log theta_w(e^s) - P.s ]
     where theta_w(w)=max{<sqrt(w),X sqrt(w)>: X>=0,trX=1,X_ij=0 on edges}
     and at the optimum w=e^{s*}, P is the gradient of log theta_w:
     P_i = sqrt(w_i)(X sqrt(w))_i / theta_w(w).
For P=p* the optimizer is w=q=(359,19,8,8,348), giving
     lambda(C5,p*) = log theta_w(q) - p*.log q.
For P2=(2,1,1,1,2)/7 the optimizer is found numerically (symmetric weights).
U has s=0 by D5 symmetry and lambda=log sqrt5 exactly.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import math
import os
import warnings

import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
EDGES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
NONEDGES = [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)]


def entropy(P):
    return -sum(p * math.log(p) for p in P if p > 0)


def theta_sdp(w):
    w = np.asarray(w, dtype=float)
    sq = np.sqrt(w)
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i, j in EDGES]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        cp.Problem(cp.Maximize(sq @ X @ sq), cons).solve(
            solver=cp.CLARABEL, tol_gap_abs=1e-13, tol_gap_rel=1e-13, tol_feas=1e-13)
    Xv = X.value
    th = float(sq @ Xv @ sq)
    p = sq * (Xv @ sq) / th
    return th, np.array(p), Xv


def lambda_primal(P, zero_pairs=EDGES):
    """H(P)+max sum P log x over Y>=0, Y00=1, Y_{i+1,i+1}=Y_{0,i+1}=x_i, Y zero on zero_pairs."""
    P = np.asarray(P, dtype=float)
    Y = cp.Variable((6, 6), symmetric=True)
    x = cp.Variable(5)
    cons = [Y >> 0, Y[0, 0] == 1]
    for i in range(5):
        cons += [Y[i + 1, i + 1] == x[i], Y[0, i + 1] == x[i]]
    for i, j in zero_pairs:
        cons += [Y[i + 1, j + 1] == 0, Y[j + 1, i + 1] == 0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        cp.Problem(cp.Maximize(cp.sum([P[i] * cp.log(x[i]) for i in range(5)])), cons).solve(
            solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    return entropy(P) + float(np.dot(P, np.log(np.maximum(x.value, 1e-300))))


def main():
    U = np.array([0.2] * 5)
    P2 = np.array([2, 1, 1, 1, 2]) / 7.0
    Pstar = np.array([0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])
    q = np.array([359.0, 19.0, 8.0, 8.0, 348.0])

    out = {"P": {}, "definitions": {
        "log": "natural logarithm",
        "lambda": "H(P)+max_{x in TH(C5)} sum P_i log x_i ; TH(C5) = edge-orthogonal theta body (H22 SDP, Y_ij=0 on edges)",
        "dual": "lambda(P)=inf_s [log theta_w(exp(s))-P.s], gradient P_i=sqrt(w_i)(X sqrt(w))_i/theta_w(w)",
    }}

    # U: exact log sqrt 5
    thU, pU, _ = theta_sdp(np.ones(5))
    out["P"]["U"] = {
        "P": list(U), "H": entropy(U),
        "lambda_exact": 0.5 * math.log(5.0),
        "lambda_primal_SDP": lambda_primal(U),
        "dual_w": [1.0] * 5, "dual_s": [0.0] * 5, "theta_w_at_w": thU,
        "gradient_p": list(pU),
        "lambda_dual": math.log(thU) - float(np.dot(U, np.zeros(5))),
        "exact_half_log5": 0.5 * math.log(5.0),
    }

    # Pstar: dual at s=log q (mod additive constant)
    logq = np.log(q)
    s = logq - logq[4]
    thq, pq, Xq = theta_sdp(q)
    lam_dual_star = math.log(thq) - float(np.dot(Pstar, np.log(q)))
    lam_prim_star = lambda_primal(Pstar)
    out["P"]["Pstar"] = {
        "P": list(Pstar), "H": entropy(Pstar),
        "dual_w": list(q), "dual_s_mod_const": list(s),
        "theta_w_at_w": thq, "theta_w_EXACT_SDP": thq,
        "gradient_p_at_q": list(pq),
        "gradient_minus_P_maxabs": float(np.max(np.abs(pq - Pstar))),
        "lambda_primal_SDP": lam_prim_star,
        "lambda_dual_at_q": lam_dual_star,
        "lambda_record": 0.141752247105,
        "log_theta_w_minus_plogq": lam_dual_star,
        "exp_identity": math.exp(lam_prim_star + float(np.dot(Pstar, np.log(q)))),
        "theta_fifth_root": thq ** 0.2,
        "X_at_q": [[float(v) for v in row] for row in Xq],
    }

    # P2: find dual optimizer s* by Nelder-Mead / Powell
    def fdual(s4, P):
        s = np.append(s4, 0.0)
        w = np.exp(s)
        th, p, _ = theta_sdp(w)
        return math.log(th) - float(np.dot(P, s))

    res = minimize(lambda s4: fdual(s4, P2), np.zeros(4), method="Nelder-Mead",
                   options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 4000, "maxfev": 8000})
    s4 = res.x
    s2 = np.append(s4, 0.0)
    w2 = np.exp(s2)
    th2, p2vec, X2 = theta_sdp(w2)
    lam_dual2 = math.log(th2) - float(np.dot(P2, s2))
    lam_prim2 = lambda_primal(P2)
    out["P"]["P2"] = {
        "P": list(P2), "H": entropy(P2),
        "dual_s_mod_const": list(s2), "dual_w": list(w2),
        "theta_w_at_w": th2, "gradient_p_at_w": list(p2vec),
        "gradient_minus_P_maxabs": float(np.max(np.abs(p2vec - P2))),
        "lambda_primal_SDP": lam_prim2,
        "lambda_dual_at_w": lam_dual2,
        "lambda_record_TrackW": 0.7599959563,
        "exp_lambda": math.exp(lam_prim2),
        "X_at_w": [[float(v) for v in row] for row in X2],
    }

    # complementary convention nonadjacent-zero = lambda(C5, sigma_* P)
    sigma = [0, 2, 4, 1, 3]  # i -> 2i mod 5, involution
    out["complement_convention_check"] = {}
    for name, P in [("U", U), ("P2", P2), ("Pstar", Pstar)]:
        lam_na = lambda_primal(P, NONEDGES)
        Psig = P[sigma]  # pushforward under sigma (sigma^{-1}=sigma)
        lam_sig = lambda_primal(Psig, EDGES)
        out["complement_convention_check"][name] = {
            "lambda_nonadjacent_zero_SDP": lam_na,
            "lambda_edge_zero_of_sigmaP": lam_sig,
            "difference": lam_na - lam_sig,
            "H_minus_lambda_edge_sigma": entropy(P) - lam_sig,
        }
    # splitting identity lambda(P)+lambda(sigma P)=H(P)
    out["splitting_identity"] = {}
    for name, P in [("U", U), ("P2", P2), ("Pstar", Pstar)]:
        l1 = lambda_primal(P, EDGES)
        l2 = lambda_primal(P[sigma], EDGES)
        out["splitting_identity"][name] = {
            "lambda(P)": l1, "lambda(sigmaP)": l2, "H(P)": entropy(P),
            "residual": l1 + l2 - entropy(P),
        }

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "04_lambda_dual_cert.json"), "w") as f:
        json.dump(out, f, indent=1)

    print("U: lambda_exact =", out["P"]["U"]["lambda_exact"],
          " primal =", out["P"]["U"]["lambda_primal_SDP"],
          " dual =", out["P"]["U"]["lambda_dual"])
    print("P2: lambda_primal =", lam_prim2, " lambda_dual =", lam_dual2,
          " max|grad-P| =", out["P"]["P2"]["gradient_minus_P_maxabs"])
    print("Pstar: theta_w(q) =", thq, " lambda_primal =", lam_prim_star,
          " lambda_dual_at_q =", lam_dual_star,
          " max|grad-P| =", out["P"]["Pstar"]["gradient_minus_P_maxabs"])
    print("splitting residuals:", {k: v["residual"] for k, v in out["splitting_identity"].items()})
    print("wrote", os.path.join(OUT, "04_lambda_dual_cert.json"))


if __name__ == "__main__":
    main()
