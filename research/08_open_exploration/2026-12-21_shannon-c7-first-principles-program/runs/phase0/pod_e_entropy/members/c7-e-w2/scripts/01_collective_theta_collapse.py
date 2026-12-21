"""Collective-handle (symmetrized Bessel) theta entropy on C5.

Computes the record weighted-pentagon constants, extracts the optimal
orthonormal representation for p*, and checks the collapse identity

    Lambda_coll(U,P) := lim_n -(1/n) log || P_sym^n (tensor_t u_{x_t}) ||^2
                      = min_{||c||=1} -sum_i P_i log <u_i,c>^2 = lambda_U(P)

both by the direct handle optimization and by the coupling variational
formula  lambda_U(P) = min_{pi: marginals P} [ I(pi) - sum pi_ij log G_ij ].
All numerics are laboratory data, not Theta bounds.
"""
import json, math, itertools, os
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "outputs")
os.makedirs(OUT, exist_ok=True)


def H(P):
    return -sum(float(x) * math.log(float(x)) for x in P if x > 0)


def independent_sets_c5():
    # graph C5: edges i~i+1; independent sets enumerated directly
    res = []
    for r in range(6):
        for S in itertools.combinations(range(5), r):
            ok = all(((a - b) % 5) not in (1, 4) for a, b in itertools.combinations(S, 2))
            if ok:
                res.append(S)
    return res


def alpha_w(q):
    return max(sum(int(q[i]) for i in S) for S in independent_sets_c5())


def theta_w_sdp(q, solver=cp.SCS):
    sq = np.sqrt(np.asarray(q, dtype=float))
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, (i + 1) % 5] == 0 for i in range(5)]
    pr = cp.Problem(cp.Maximize(sq @ X @ sq), cons)
    if solver == cp.SCS:
        val = pr.solve(solver=cp.SCS, eps=1e-10, max_iters=200000)
    else:
        val = pr.solve(solver=solver)
    Xv = X.value
    p = sq * (Xv @ sq) / val
    return float(val), p


def marton_sdp(P):
    """H_{TH(C5bar)}(P): orthonormal representation of C5bar has zeros on
    off-diagonal pairs (i,i+2) = edges of C5bar.  The normalized SDP
    variables x_i equal <u_i,c>^2 at the optimum; its optimum is
        H(P) - H_{TH(C5bar)}(P).
    Returns (H(P)-lambda, lambda, x, Y)."""
    P = np.asarray(P, dtype=float)
    Y = cp.Variable((6, 6), symmetric=True)
    x = cp.Variable(5)
    cons = [Y >> 0, Y[0, 0] == 1]
    for i in range(5):
        cons += [Y[0, i + 1] == x[i], Y[i + 1, i + 1] == x[i], x[i] >= 1e-12,
                 Y[i + 1, (i + 2) % 5 + 1] == 0]
    obj = H(P) + sum(P[i] * cp.log(x[i]) for i in range(5))
    pr = cp.Problem(cp.Maximize(obj), cons)
    val = pr.solve(solver=cp.CLARABEL)
    xv = np.asarray(x.value, dtype=float)
    lam = -float(P @ np.log(xv))
    return float(val), lam, xv, np.asarray(Y.value, dtype=float)


def lam_trackw(P, offset):
    """The recorded SDP value H(P)+max sum P log x for either orientation."""
    P = np.asarray(P, dtype=float)
    Y = cp.Variable((6, 6), symmetric=True)
    x = cp.Variable(5)
    cons = [Y >> 0, Y[0, 0] == 1]
    for i in range(5):
        cons += [Y[0, i + 1] == x[i], Y[i + 1, i + 1] == x[i], x[i] >= 1e-12,
                 Y[i + 1, (i + offset) % 5 + 1] == 0]
    obj = H(P) + sum(P[i] * cp.log(x[i]) for i in range(5))
    pr = cp.Problem(cp.Maximize(obj), cons)
    return float(pr.solve(solver=cp.CLARABEL))


def gram_from_sdp(x, Y):
    G = np.zeros((5, 5))
    for i in range(5):
        for j in range(5):
            G[i, j] = Y[i + 1, j + 1] / math.sqrt(x[i] * x[j])
    return G


def factor_psd(G, tol=1e-8):
    w, V = np.linalg.eigh((G + G.T) / 2)
    mask = w > tol
    U = V[:, mask] * np.sqrt(w[mask])
    return U, w


def handle_lambda(P, U, restarts=40, seed=0):
    """min_{||c||=1} -sum P_i log (u_i.c)^2 by multistart BFGS."""
    P = np.asarray(P, dtype=float)
    r = U.shape[1]
    def f(c):
        c = c / np.linalg.norm(c)
        y = (U @ c) ** 2
        return -float(np.sum(P * np.log(np.maximum(y, 1e-300))))
    rng = np.random.default_rng(seed)
    best = 1e9
    for _ in range(restarts):
        c0 = rng.normal(size=r)
        c0 /= np.linalg.norm(c0)
        res = minimize(f, c0, method="BFGS", options={"gtol": 1e-13, "maxiter": 5000})
        best = min(best, float(res.fun))
    return best


def coupling_phi(P, G):
    """min_{pi in Pi(P,P), supp pi <= {G>0}} I(pi) - sum pi log G_ij.
    Only for real nonnegative Gram entries G_ij>=0."""
    P = np.asarray(P, dtype=float)
    G = np.asarray(G, dtype=float)
    assert np.min(G) > -1e-7, "coupling formula requires G>=0"
    Gp = np.maximum(G, 0.0)
    Pi = cp.Variable((5, 5), nonneg=True)
    logG = np.where(Gp > 1e-12, np.log(np.where(Gp > 1e-12, Gp, 1.0)), 0.0)
    obj = 2 * H(P) - cp.sum(cp.entr(Pi)) - cp.sum(cp.multiply(Pi, logG))
    cons = [Pi @ np.ones(5) == P, np.ones(5) @ Pi == P]
    for i in range(5):
        for j in range(5):
            if Gp[i, j] <= 1e-12:
                cons.append(Pi[i, j] == 0)
    pr = cp.Problem(cp.Minimize(obj), cons)
    val = pr.solve(solver=cp.CLARABEL)
    Piv = np.asarray(Pi.value, dtype=float)
    return float(val), Piv


def circulant_gram(a):
    G = np.zeros((5, 5))
    for i in range(5):
        G[i, i] = 1.0
        G[i, (i + 1) % 5] = a
        G[i, (i - 1) % 5] = a
    return G


out = {}
q = [359, 19, 8, 8, 348]
out["weighted_constants"] = {
    "q": q,
    "alpha_w_exact_enumeration": alpha_w(q),
    "alpha_w2_diagonal_code_exact": sum(int(q[i]) * int(q[(2 * i) % 5]) for i in range(5)),
    "alpha_w3_record": 49475407,
    "theta_w_record": 367.5885577389,
    "lambda_record": 0.141752247105,
}
# theta_w via two solvers
val_scs, p_scs = theta_w_sdp(q, cp.SCS)
val_cl, p_cl = theta_w_sdp(q, cp.CLARABEL)
out["theta_w_sdp"] = {
    "SCS": {"theta_w": val_scs, "p_star": p_scs.tolist(),
            "lambda_from_p": math.log(val_scs) - float(np.sum(p_scs * np.log(q)))},
    "CLARABEL": {"theta_w": val_cl, "p_star": p_cl.tolist(),
                 "lambda_from_p": math.log(val_cl) - float(np.sum(p_cl * np.log(q)))},
}
p_rec = np.array([0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])
p_rec = p_rec / p_rec.sum()
out["p_star_record"] = {"p": p_rec.tolist(), "sum": float(p_rec.sum()), "H": H(p_rec),
                        "lambda_from_record_theta": math.log(367.5885577389) - float(np.sum(p_rec * np.log(q)))}

# Marton lambda via the complement-theta SDP (zeros on off-diagonal pairs = edges of C5bar)
track_val, lam_sdp, x_opt, Y_opt = marton_sdp(p_rec)
G_opt = gram_from_sdp(x_opt, Y_opt)
G_opt = (G_opt + G_opt.T) / 2
G_opt[np.abs(G_opt) < 1e-8] = 0.0
U_opt, eig_opt = factor_psd(G_opt)
lam_handle = handle_lambda(p_rec, U_opt)
phi_opt, Pi_opt = coupling_phi(p_rec, G_opt)
out["marton_p_star"] = {
    "record_lambda": 0.141752247105,
    "sdp_trackw_value_H_minus_lambda": track_val,
    "lambda_sdp_minus_sumPlogx": lam_sdp,
    "H_minus_trackw": H(p_rec) - track_val,
    "x_opt_handle_overlaps": x_opt.tolist(),
    "Gram_opt": G_opt.tolist(),
    "Gram_eigenvalues": eig_opt.tolist(),
    "Gram_rank": int(np.sum(eig_opt > 1e-8)),
    "Gram_min_entry": float(G_opt.min()),
    "lambda_handle_direct": lam_handle,
    "lambda_coupling_phi": phi_opt,
    "abs_diff_handle_sdp": abs(lam_handle - lam_sdp),
    "abs_diff_coupling_sdp": abs(phi_opt - lam_sdp),
    "coupling_residual_rowmax": float(np.max(np.abs(Pi_opt @ np.ones(5) - p_rec))),
    "coupling_residual_colmax": float(np.max(np.abs(np.ones(5) @ Pi_opt - p_rec))),
}

# Uniform calibration: circulant optimal representation G with a=(sqrt5-1)/2 on adjacent pairs
a = (math.sqrt(5) - 1) / 2
G_circ = circulant_gram(a)
eig_circ = np.linalg.eigvalsh(G_circ)
U_circ, _ = factor_psd(G_circ)
Punif = np.ones(5) / 5
phi_circ_unif, Pi_circ = coupling_phi(Punif, G_circ)
lam_circ_unif = handle_lambda(Punif, U_circ)
out["uniform_circulant"] = {
    "a": a,
    "Gram": G_circ.tolist(),
    "eigenvalues": eig_circ.tolist(),
    "phi_coupling": phi_circ_unif,
    "log_sqrt5": 0.5 * math.log(5),
    "lambda_handle_direct": lam_circ_unif,
    "abs_diff_phi_logsqrt5": abs(phi_circ_unif - 0.5 * math.log(5)),
    "abs_diff_handle_logsqrt5": abs(lam_circ_unif - 0.5 * math.log(5)),
}

# A rational-Gram representation check: a=1/2 (PSD, full rank)
G_half = circulant_gram(0.5)
U_half, eig_half = factor_psd(G_half)
out["rational_rep_a_half"] = {"eigenvalues": eig_half.tolist()}
checks = []
for name, P in [("uniform", Punif),
                ("p_star", p_rec),
                ("dirichlet1", np.array([0.5, 0.2, 0.15, 0.1, 0.05])),
                ("dirichlet2", np.array([0.05, 0.1, 0.2, 0.3, 0.35]))]:
    lam_h = handle_lambda(P, U_half, restarts=40)
    phi, _ = coupling_phi(P, G_half)
    checks.append({"P": P.tolist(), "lambda_handle_direct": lam_h,
                   "phi_coupling": phi, "abs_diff": abs(lam_h - phi)})
out["coupling_equals_handle_a_half"] = checks

# record and sanity checks
assert out["weighted_constants"]["alpha_w_exact_enumeration"] == 367
assert out["weighted_constants"]["alpha_w2_diagonal_code_exact"] == 134753
assert out["uniform_circulant"]["abs_diff_phi_logsqrt5"] < 1e-7
assert out["uniform_circulant"]["abs_diff_handle_logsqrt5"] < 1e-7
assert out["marton_p_star"]["abs_diff_handle_sdp"] < 1e-5
assert out["marton_p_star"]["abs_diff_coupling_sdp"] < 1e-5
for c in checks:
    assert c["abs_diff"] < 1e-6, c

with open(os.path.join(OUT, "01_collective_collapse.json"), "w") as f:
    json.dump(out, f, indent=2)

print("alpha_w =", out["weighted_constants"]["alpha_w_exact_enumeration"],
      "alpha_w^2 =", out["weighted_constants"]["alpha_w2_diagonal_code_exact"])
print("theta_w SCS = %.12f  CLARABEL = %.12f  record = 367.5885577389" % (val_scs, val_cl))
print("p* SCS =", np.round(p_scs, 8).tolist())
print("lambda(p*) SDP = %.12f  handle = %.12f  coupling = %.12f  record = 0.141752247105"
      % (lam_sdp, lam_handle, phi_opt))
print("uniform phi = %.12f  log sqrt5 = %.12f" % (phi_circ_unif, 0.5 * math.log(5)))
print("wrote", os.path.join(OUT, "01_collective_collapse.json"))
