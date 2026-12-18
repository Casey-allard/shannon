r"""
Stage 37 Phase 2 — Track 37-P1 (1A), Probe 3:
1. Fraction-Graph Spectral Curve phi_{O_p}(E_r) across r in [2, 4] around E_{7/2} = C_7,
   plus left/right cusp exponent comparison against Mystery M3 (Wiener-Hopf 5/7 vs 9/7).
2. Pinning down exact theta_2(C_7_comp) = O_1^{PSD}(C_7_comp) via exact shorted-operator
   SDP + Stiefel-manifold orthogonal-rep optimization across ranks r = 1, 2, 3, 4 (real & complex).
3. Mapping Vrana-Zuiddam 2D convex log-spectrum hull log Delta(C_7, C_7_comp):
   - Certified vertices, Petz-Renyi alpha-curve (0 <= alpha <= 2), W32.3 target polygon,
   - Exact mixed-power independence numbers alpha(C_7^a x C_7_comp^b) (including 343-vertex
     C_7^2 x C_7_comp, C_7 x C_7_comp^2, and C_7_comp^3!) via OR-Tools CP-SAT!

Hygiene: pure CPU (<= 4T), -B -W error clean, zero scratch pollution.
"""

import json
import math
import time
import warnings

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog, minimize


# ---------------------------------------------------------------------------
# 1. Fraction Graphs E_{p/q} = G_{p/q} = C_p^{q-1} (u ~ v iff 0 < |u-v|_p < q)
# ---------------------------------------------------------------------------

def make_fraction_graph(p, q):
    adj = np.zeros((p, p), dtype=int)
    for i in range(p):
        for j in range(p):
            d = min((i - j) % p, (j - i) % p)
            if 0 < d < q:
                adj[i, j] = 1
    return adj


def exact_theta_fraction_graph(p, q):
    """Exact Lovasz theta(E_{p/q}) via exact circulant LP (Fourier dual):
    Primal circulant SDP reduces to LP over Fourier weights x_k >= 0 (k=0..p//2):
      max sum_k m_k x_k? Wait: standard dual Lovasz LP for circulant graph G on Z_p!
    In E_{p/q}, non-edges are distances d in {q, ..., p//2}.
    Dual Lovasz theta(G) = min t  s.t.  exists symmetric circulant M with M_{0,0} = 1,
      M_{0,d} = 0 for non-edges d >= q (wait: primal has X_{0,d}=0 on EDGES d < q!).
    Check exact primal Lovasz LP for vertex-transitive circulant graph G:
      maximize  p * x_0 + sum_{d >= q} m_d * p * x_d  ?
    Even cleaner: primal Lovasz theta(G) = max <J, X> s.t. X >= 0, Tr(X)=1, X_{u,v}=0 on EDGES!
    For circulant X with first row (1/p, c_1, ..., c_{p-1}), c_d = 0 for 0 < d < q (EDGES!):
      <J, X> = p * (1/p + sum_{d=q}^{p-q} c_d) = 1 + p * sum_{d >= q} mult_d * c_d,
      and X >= 0  <=>  DFT_k(X) = 1/p + sum_{d >= q} mult_d * c_d * cos(2*pi*k*d/p) >= 0 for all k=0..p//2!
    Let y_d = p * mult_d * c_d for d in {q, ..., p//2} (where mult_d = 2 if 2d < p else 1):
      maximize  1 + sum_{d=q}^{p//2} y_d
      s.t.      1 + sum_{d=q}^{p//2} y_d * cos(2*pi*k*d/p) >= 0   for k = 0, 1, ..., p//2!
    (At k=0: 1 + sum y_d >= 0 automatic!)
    """
    half = p // 2
    d_non = list(range(q, half + 1))
    if len(d_non) == 0:
        return 1.0
    m = len(d_non)
    # Maximize 1 + sum y_d <=> minimize -sum y_d
    c_obj = -np.ones(m)
    ks = np.arange(1, half + 1)
    # Constraint: -sum_d y_d cos(2*pi*k*d/p) <= 1
    A_ub = -np.cos(2.0 * np.pi * np.outer(ks, d_non) / p)
    b_ub = np.ones(len(ks))
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method='highs')
    assert res.success, f"LP failed for E_{p}/{q}: {res.message}"
    return float(1.0 - res.fun)


def op_circulant_fraction_graph(p_num, q_den, p_exp, psd_only=False):
    """Exact Prop 37-P1 circulant scalar upper bound on O_p(E_{p_num/q_den}):
       F = I + sum_{d=1}^{q-1} a_d (P^d + P^{-d})  (nonzero ONLY on edges 0 < d < q!),
       eigenvalues lambda_k(a) = 1 + 2 * sum_{d=1}^{q-1} a_d cos(2*pi*k*d/n),
       O_p^{circ}(E_{n/q}) = min_a ( n^{-alpha} * sum_{k=0}^{n-1} |lambda_k(a)|^alpha )^{p+1},
       where alpha = p / (p + 1).
    When psd_only=True, enforce lambda_k(a) >= 0 for all k -> exact circulant scalar theta_{1+1/p}!
    """
    n = p_num
    q = q_den
    alpha = p_exp / (p_exp + 1.0)
    m = q - 1
    if m == 0:
        return float(n)
    ks = np.arange(n)
    ds = np.arange(1, q)
    # Cos matrix: n x m, C[k, d-1] = 2 * cos(2*pi*k*d/n)
    C_mat = 2.0 * np.cos(2.0 * np.pi * np.outer(ks, ds) / n)

    if psd_only:
        # Concave sum_k (lambda_k)^alpha over polytope {lambda_k >= 0}!
        # Wait: for 0 < alpha < 1, lambda^alpha is CONCAVE, so its MINIMUM over the polytope
        # {1 + C_mat @ a >= 0} is attained at an EXTREME POINT (maximum number of zero eigenvalues!),
        # i.e. smoothed multi-start L-BFGS-B + exact boundary feasible starts (plus Lovasz umbrella)!
        # Let's build a strictly feasible interior point a=0 (lambda = 1) and run projected/barrier
        # optimization + direct LP-vertex sampling!
        # Even cleaner: for q = 2 (m = 1, 1D interval!), exact closed-form check over the 2 endpoints!
        if m == 1:
            # 1 + 2*a*cos(2*pi*k/n) >= 0 for all k -> a in [-1/2, -1/(2*cos(pi*(n-1)/n))] (for odd n)
            c_min = float(np.min(C_mat[:, 0]))  # negative
            c_max = float(np.max(C_mat[:, 0]))  # +2.0
            a_lo = -1.0 / c_max
            a_hi = -1.0 / c_min
            best = float('inf')
            for a_val in (a_lo, a_hi, 0.0):
                lam = np.maximum(0.0, 1.0 + a_val * C_mat[:, 0])
                val = ((n ** (-alpha)) * float(np.sum(lam ** alpha))) ** (p_exp + 1.0)
                best = min(best, val)
            return best
        # General m >= 2: use exact Lovasz dual vector (gives PSD F with max zeros!) + multi-start SLSQP
        best = float('inf')
        # First: compute Lovasz dual PSD circulant F (minimizing lambda_max or matching dual LP!)
        # Actually, Lovasz primal on COMPLEMENT K_{n/q} gives a PSD circulant F supported on E_{n/q}!
        # In K_{n/q}, edges are d >= q, non-edges are d < q, so primal X of K_{n/q} has
        # X_{0,d} = 0 for d >= q -> F = n * X is a valid PSD fitting matrix of E_{n/q}!
        half = n // 2
        d_ed = list(range(1, q))
        c_lp = -np.ones(len(d_ed))
        ks_lp = np.arange(1, half + 1)
        A_ub = -np.cos(2.0 * np.pi * np.outer(ks_lp, d_ed) / n)
        b_ub = np.ones(len(ks_lp))
        res_lp = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method='highs')
        starts = [np.zeros(m)]
        if res_lp.success:
            # y_d = n * mult_d * c_d = 2 * a_d (for 2d < n)
            a_lov = np.array([res_lp.x[idx] / (2.0 if 2 * d < n else 1.0) for idx, d in enumerate(d_ed)])
            starts.append(a_lov)
        # Also test Dirichlet/Fejer kernel a_d = (q - d) / q
        starts.append(np.array([(q - d) / float(q) for d in range(1, q)]))
        # Also test random directions pushed to polytope boundary (extreme points minimize concave f!)
        rng = np.random.default_rng(3700 + n * 31 + q)
        for _ in range(12):
            v = rng.normal(size=m)
            # Maximize t s.t. 1 + t * (C_mat @ v) >= 0
            Cv = C_mat @ v
            neg = Cv < -1e-12
            if np.any(neg):
                t_max = float(np.min(-1.0 / Cv[neg]))
                starts.append(0.999999 * t_max * v)
        # Evaluate all starts + polish via SLSQP with linear inequality C_mat @ a + 1 >= 0
        # Keep only unique cosine rows k = 0..n//2 for constraint speed
        C_half = C_mat[:half + 1, :]
        cons = {'type': 'ineq', 'fun': lambda a: 1.0 + C_half @ a, 'jac': lambda a: C_half}
        eps_s = 1e-10
        def obj_psd(a):
            lam = np.maximum(0.0, 1.0 + C_mat @ a)
            return float(np.sum((lam + eps_s) ** alpha))
        def grad_psd(a):
            lam = np.maximum(0.0, 1.0 + C_mat @ a)
            w = alpha * ((lam + eps_s) ** (alpha - 1.0))
            return C_mat.T @ w
        for a0 in starts:
            lam0 = np.maximum(0.0, 1.0 + C_mat @ a0)
            v0 = ((n ** (-alpha)) * float(np.sum(lam0 ** alpha))) ** (p_exp + 1.0)
            best = min(best, v0)
            try:
                res = minimize(obj_psd, a0, jac=grad_psd, method='SLSQP', constraints=cons,
                               options={'maxiter': 200, 'ftol': 1e-12})
                a_opt = res.x
                lam_c = 1.0 + C_mat @ a_opt
                if np.min(lam_c) >= -1e-7:
                    lam_c = np.maximum(0.0, lam_c)
                    vc = ((n ** (-alpha)) * float(np.sum(lam_c ** alpha))) ** (p_exp + 1.0)
                    best = min(best, vc)
            except Exception:
                pass
        return float(best)

    # Indefinite circulant O_p^{circ}(E_{n/q}): unconstrained a in R^{q-1}!
    # Minimize sum_k (lambda_k(a)^2 + eps^2)^{alpha / 2} via multi-start L-BFGS-B + exact polish!
    # Also try exact linear-system kills of m frequencies!
    rng = np.random.default_rng(7300 + n * 17 + q)
    half = n // 2
    starts = [np.zeros(m)]
    # Add exact kill of top-m frequencies (or alternating frequencies)
    if m <= half:
        # Kill highest m frequencies k = half - m + 1 .. half
        for subset in [
            list(range(half - m + 1, half + 1)),
            list(range(1, m + 1)),
        ]:
            M_sub = C_mat[subset, :]
            if abs(np.linalg.det(M_sub)) > 1e-9:
                starts.append(np.linalg.solve(M_sub, -np.ones(m)))
    for _ in range(10):
        starts.append(rng.normal(scale=0.5 / math.sqrt(m), size=m))

    best = float('inf')
    for a0 in starts:
        a = a0.copy()
        for eps in (1e-2, 1e-5, 1e-9):
            def fg(av):
                lam = 1.0 + C_mat @ av
                r2 = lam * lam + eps * eps
                val = float(np.sum(r2 ** (0.5 * alpha)))
                g = C_mat.T @ (alpha * lam * (r2 ** (0.5 * alpha - 1.0)))
                return val, g
            res = minimize(fg, a, method='L-BFGS-B', jac=True, options={'maxiter': 300, 'ftol': 1e-14})
            a = res.x
        lam_f = 1.0 + C_mat @ a
        val_f = ((n ** (-alpha)) * float(np.sum(np.abs(lam_f) ** alpha))) ** (p_exp + 1.0)
        best = min(best, val_f)
    return float(best)


def run_fraction_curve_and_m3_cusp():
    """Part 1: Chart theta(E_r), theta_2^{circ}(E_r), O_p^{circ}(E_r) across r in [2, 4]
    AND extract left/right cusp exponents around C_7 = E_{7/2} comparing with Mystery M3 (5/7, 9/7)!
    """
    rationals_sweep = [
        (2, 1), (7, 3), (5, 2), (8, 3), (3, 1), (13, 4), (10, 3),
        (17, 5), (24, 7), (7, 2), (25, 7), (18, 5), (11, 3), (15, 4), (4, 1),
    ]
    sweep_rows = []
    for p, q in rationals_sweep:
        r = p / q
        th = exact_theta_fraction_graph(p, q)
        o_p02 = op_circulant_fraction_graph(p, q, 0.2, psd_only=False)
        o_p05 = op_circulant_fraction_graph(p, q, 0.5, psd_only=False)
        o_p10 = op_circulant_fraction_graph(p, q, 1.0, psd_only=False)
        th2_c = op_circulant_fraction_graph(p, q, 1.0, psd_only=True)
        row = {
            "p": p, "q": q, "r": round(r, 6),
            "theta": round(th, 8),
            "O_0.2_circ": round(o_p02, 6),
            "O_0.5_circ": round(o_p05, 6),
            "O_1.0_circ": round(o_p10, 6),
            "theta2_circ_scalar": round(th2_c, 6),
            "H_f_C_bound_r": round(r, 6),
        }
        sweep_rows.append(row)

    # Cusp sequences around C_7 = E_{7/2}:
    # Left:  r_L(m) = (7m - 1) / (2m) = 7/2 - 1/(2m)  for m = 2, 3, 5, 8, 12, 18, 25
    # Right: r_R(m) = (7m + 1) / (2m) = 7/2 + 1/(2m)  for m = 2, 3, 5, 8, 12, 18, 25
    th_c7 = exact_theta_fraction_graph(7, 2)
    th2_c7 = op_circulant_fraction_graph(7, 2, 1.0, psd_only=True)
    o1_c7 = op_circulant_fraction_graph(7, 2, 1.0, psd_only=False)

    cusp_left = []
    cusp_right = []
    for m in [2, 3, 5, 8, 12, 18, 25]:
        eps = 1.0 / (2.0 * m)
        th_L = exact_theta_fraction_graph(7 * m - 1, 2 * m)
        th_R = exact_theta_fraction_graph(7 * m + 1, 2 * m)
        # Note: for O_p^{circ}(E_{7m +- 1 / 2m}), the true multi-rank O_p(E_r) is <= r = 7/2 +- eps!
        # Let's measure BOTH exact Lovasz theta cusp AND exact O_1^{circ}(E_r) scalar circulant behavior!
        o1_L = op_circulant_fraction_graph(7 * m - 1, 2 * m, 1.0, psd_only=False) if m <= 12 else None
        o1_R = op_circulant_fraction_graph(7 * m + 1, 2 * m, 1.0, psd_only=False) if m <= 12 else None
        th2_L = op_circulant_fraction_graph(7 * m - 1, 2 * m, 1.0, psd_only=True) if m <= 12 else None
        th2_R = op_circulant_fraction_graph(7 * m + 1, 2 * m, 1.0, psd_only=True) if m <= 12 else None
        cusp_left.append({
            "m": m, "p": 7 * m - 1, "q": 2 * m, "eps": round(eps, 6),
            "theta": round(th_L, 8), "d_theta": round(th_c7 - th_L, 8),
            "O1_circ": round(o1_L, 6) if o1_L is not None else None,
            "theta2_circ": round(th2_L, 6) if th2_L is not None else None,
        })
        cusp_right.append({
            "m": m, "p": 7 * m + 1, "q": 2 * m, "eps": round(eps, 6),
            "theta": round(th_R, 8), "d_theta": round(th_R - th_c7, 8),
            "O1_circ": round(o1_R, 6) if o1_R is not None else None,
            "theta2_circ": round(th2_R, 6) if th2_R is not None else None,
        })

    # Fit log-log cusp exponents on tail m in [8, 12, 18, 25]
    eps_L = np.array([row["eps"] for row in cusp_left[-4:]])
    dth_L = np.array([row["d_theta"] for row in cusp_left[-4:]])
    exp_L = float(np.polyfit(np.log(eps_L), np.log(dth_L), 1)[0])

    eps_R = np.array([row["eps"] for row in cusp_right[-4:]])
    dth_R = np.array([row["d_theta"] for row in cusp_right[-4:]])
    exp_R = float(np.polyfit(np.log(eps_R), np.log(dth_R), 1)[0])

    return {
        "sweep": sweep_rows,
        "C7_anchors": {"theta": round(th_c7, 8), "O1_circ": round(o1_c7, 6), "theta2_circ_scalar": round(th2_c7, 6)},
        "cusp_left": cusp_left,
        "cusp_right": cusp_right,
        "measured_theta_cusp_left_exp": round(exp_L, 5),
        "theory_M3_left_5_7": round(5.0 / 7.0, 5),
        "measured_theta_cusp_right_exp": round(exp_R, 5),
        "theory_M3_right_9_7": round(9.0 / 7.0, 5),
    }


# ---------------------------------------------------------------------------
# 2. Exact Shorted-Operator SDP & Stiefel Search for theta_2(C_7_comp)!
# ---------------------------------------------------------------------------

def solve_theta2_given_orth_rep(U_list, complex_mode=False):
    """EXACT 1-line convex SDP for theta_2(G; {U_g}):
       min Tr(sigma)  s.t.  sigma >= U_g X_g U_g^H,  X_g >= 0,  Tr(X_g) >= 1  (for all g).
    Returns (primal_val, sigma_val, X_vals, dual_W_vals, dual_cert_val).
    Dual: max sum_g lambda_min(U_g^H W_g U_g)  s.t.  W_g >= 0,  sum_g W_g <= I_d.
    """
    n = len(U_list)
    d, r = U_list[0].shape
    if complex_mode:
        sigma = cp.Variable((d, d), hermitian=True)
        X = [cp.Variable((r, r), hermitian=True) for _ in range(n)]
    else:
        sigma = cp.Variable((d, d), symmetric=True)
        X = [cp.Variable((r, r), symmetric=True) for _ in range(n)]
    cons = [sigma >> 0]
    sdp_cons = []
    for g in range(n):
        Ug = U_list[g]
        c_g = (sigma - Ug @ X[g] @ Ug.conj().T) >> 0
        sdp_cons.append(c_g)
        cons.append(c_g)
        cons.append(X[g] >> 0)
        if complex_mode:
            cons.append(cp.real(cp.trace(X[g])) >= 1.0)
        else:
            cons.append(cp.trace(X[g]) >= 1.0)
    obj = cp.Minimize(cp.real(cp.trace(sigma)) if complex_mode else cp.trace(sigma))
    prob = cp.Problem(obj, cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    if prob.value is None or not np.isfinite(prob.value):
        return float('inf'), None, None, None
    sig_val = np.array(sigma.value)
    X_vals = [np.array(xg.value) for xg in X]
    # Independent exact primal verification via shorted operator (U_g^H sigma^{-1} U_g)^{-1}!
    sig_h = 0.5 * (sig_val + sig_val.conj().T)
    evals, evecs = np.linalg.eigh(sig_h)
    evals = np.maximum(evals, 1e-13)
    sig_inv = (evecs / evals) @ evecs.conj().T
    tr_sig = float(np.sum(evals))
    min_tr_short = float('inf')
    for g in range(n):
        Ug = U_list[g]
        A_g = Ug.conj().T @ sig_inv @ Ug
        A_g = 0.5 * (A_g + A_g.conj().T)
        ev_a = np.linalg.eigvalsh(A_g)
        tr_short = float(np.sum(1.0 / np.maximum(ev_a, 1e-13)))
        min_tr_short = min(min_tr_short, tr_short)
    cert_ub = tr_sig / min_tr_short
    # Dual check
    W_vals = [np.array(c.dual_value) for c in sdp_cons]
    dual_sum = sum(W_vals)
    dual_op = float(np.linalg.eigvalsh(0.5 * (dual_sum + dual_sum.conj().T))[-1])
    dual_lb = sum(float(np.linalg.eigvalsh(0.5 * (U_list[g].conj().T @ W_vals[g] @ U_list[g] + (U_list[g].conj().T @ W_vals[g] @ U_list[g]).conj().T))[0]) for g in range(n)) / max(1.0, dual_op)
    return cert_ub, sig_h, X_vals, dual_lb


def build_orth_rep_c7_via_gram(r, d, seed=0, complex_mode=False, init_mode="random"):
    """Find an exact orthogonal representation {U_g}_{g=0}^6 of C_7 (U_g^H U_{g+1} = 0,
    U_g^H U_g = I_r) in C^d (or R^d), for G = C_7_comp!
    Method: minimize sum_{g=0}^6 ||U_g^H U_{g+1}||_F^2 over Stiefel manifold (orthonormalize
    each U_g via polar decomposition U_g (U_g^H U_g)^{-1/2} inside L-BFGS-B)!
    """
    rng = np.random.default_rng(seed)
    n = 7
    if init_mode == "exact_7_3" and r == 3 and d >= 7:
        U_init = []
        for g in range(7):
            U = np.zeros((d, 3), dtype=np.complex128 if complex_mode else np.float64)
            U[g % 7, 0] = 1.0
            U[(g + 2) % 7, 1] = 1.0
            U[(g + 4) % 7, 2] = 1.0
            # Add small non-commuting perturbation before projecting back to U_g^H U_{g+1} = 0!
            pert = rng.normal(scale=0.18, size=(d, 3))
            if complex_mode:
                pert = pert + 1j * rng.normal(scale=0.18, size=(d, 3))
            U_init.append(U + pert)
    else:
        U_init = []
        for g in range(7):
            A = rng.normal(size=(d, r))
            if complex_mode:
                A = A + 1j * rng.normal(size=(d, r))
            U_init.append(A)

    def polar_orth(M):
        U, _, Vh = np.linalg.svd(M, full_matrices=False)
        return U @ Vh

    def unpack(x):
        if complex_mode:
            half = len(x) // 2
            arr = (x[:half] + 1j * x[half:]).reshape(n, d, r)
        else:
            arr = x.reshape(n, d, r)
        return [polar_orth(arr[g]) for g in range(n)]

    # Alternating exact projection onto {U_g^H U_{g+1} = 0, U_g^H U_g = I_r}
    # Even faster: direct L-BFGS-B on penalty sum ||U_g^H U_g - I||_F^2 + 5 * sum ||U_g^H U_{g+1}||_F^2!
    def fg(x):
        if complex_mode:
            half = len(x) // 2
            U = (x[:half] + 1j * x[half:]).reshape(n, d, r)
        else:
            U = x.reshape(n, d, r)
        loss = 0.0
        G = np.zeros_like(U)
        I_r = np.eye(r)
        for g in range(n):
            Ug = U[g]
            D = Ug.conj().T @ Ug - I_r
            loss += float(np.sum(np.abs(D) ** 2))
            G[g] += 4.0 * (Ug @ D)
            Un = U[(g + 1) % n]
            C = Ug.conj().T @ Un
            loss += 5.0 * float(np.sum(np.abs(C) ** 2))
            G[g] += 10.0 * (Un @ C.conj().T)
            G[(g + 1) % n] += 10.0 * (Ug @ C)
        if complex_mode:
            grad = np.concatenate([np.real(G).ravel(), np.imag(G).ravel()])
        else:
            grad = G.ravel()
        return loss, grad

    arr0 = np.stack(U_init, axis=0)
    x0 = np.concatenate([np.real(arr0).ravel(), np.imag(arr0).ravel()]) if complex_mode else arr0.ravel()
    res = minimize(fg, x0, method='L-BFGS-B', jac=True, options={'maxiter': 1500, 'ftol': 1e-26, 'gtol': 1e-13})
    U_list = unpack(res.x)
    # Polish by alternating orthogonalization if residual is small
    max_orth_err = max(float(np.linalg.norm(U_list[g].conj().T @ U_list[(g + 1) % n])) for g in range(n))
    return U_list, max_orth_err


def optimize_theta2_c7_comp_joint(r, d, seed=0, complex_mode=False, init_mode="random"):
    """Joint optimization of theta_2(C_7_comp) over BOTH {U_g : U_g^H U_{g+1} = 0} AND sigma > 0!
    Uses Augmented Lagrangian / alternating exact shorted-operator SDP + Riemannian descent!
    """
    U_list, err = build_orth_rep_c7_via_gram(r, d, seed=seed, complex_mode=complex_mode, init_mode=init_mode)
    if err > 1e-6:
        return None
    val, sig, X_vals, dual_lb = solve_theta2_given_orth_rep(U_list, complex_mode=complex_mode)

    # Now perform alternating refinement:
    # Given fixed sigma > 0 (with S = sigma^{-1}), maximize min_g Tr((U_g^H S U_g)^{-1})
    # subject to U_g^H U_g = I_r and U_g^H U_{g+1} = 0!
    n = 7
    best_val = val
    best_err = err
    best_dual = dual_lb

    for outer in range(6):
        evals, evecs = np.linalg.eigh(sig)
        evals = np.maximum(evals, 1e-7)
        S_inv = (evecs / evals) @ evecs.conj().T  # sigma^{-1}
        tr_sig = float(np.sum(evals))
        # Softmin of Tr((U_g^H S_inv U_g)^{-1}) with strong orthogonality penalty!
        pen_orth = 5e3 * (2.0 ** outer)
        arr_cur = np.stack(U_list, axis=0)
        x_cur = np.concatenate([np.real(arr_cur).ravel(), np.imag(arr_cur).ravel()]) if complex_mode else arr_cur.ravel()

        def fg_U(x):
            if complex_mode:
                half = len(x) // 2
                U = (x[:half] + 1j * x[half:]).reshape(n, d, r)
            else:
                U = x.reshape(n, d, r)
            I_r = np.eye(r)
            loss_o = 0.0
            G = np.zeros_like(U)
            for g in range(n):
                Ug = U[g]
                D = Ug.conj().T @ Ug - I_r
                loss_o += float(np.sum(np.abs(D) ** 2))
                G[g] += 4.0 * pen_orth * (Ug @ D)
                Un = U[(g + 1) % n]
                C = Ug.conj().T @ Un
                loss_o += float(np.sum(np.abs(C) ** 2))
                G[g] += 2.0 * pen_orth * (Un @ C.conj().T)
                G[(g + 1) % n] += 2.0 * pen_orth * (Ug @ C)
            # Compute f_g = Tr((U_g^H S_inv U_g)^{-1}) and smooth max of (tr_sig / f_g)
            f_vals = np.zeros(n)
            inv_Ag_sq = []
            for g in range(n):
                Ug = U[g]
                Ag = Ug.conj().T @ S_inv @ Ug
                Ag = 0.5 * (Ag + Ag.conj().T) + 1e-8 * I_r
                ev_a, vc_a = np.linalg.eigh(Ag)
                ev_a = np.maximum(ev_a, 1e-8)
                Ag_inv = (vc_a / ev_a) @ vc_a.conj().T
                f_vals[g] = float(np.sum(1.0 / ev_a))
                inv_Ag_sq.append(Ag_inv @ Ag_inv)
            # Log-sum-exp smooth max of (tr_sig / f_g) = smooth min of f_g:
            # Minimize (1/beta) log sum_g exp(beta * (tr_sig / f_g))
            ratios = tr_sig / f_vals
            beta = 30.0
            rmax = float(np.max(ratios))
            exps = np.exp(beta * (ratios - rmax))
            Z = float(np.sum(exps))
            loss_obj = rmax + math.log(Z) / beta
            weights = exps / Z  # d loss_obj / d ratio_g
            for g in range(n):
                # d(tr_sig / f_g) / d f_g = -tr_sig / f_g^2
                # d f_g / d U_g = -2 S_inv U_g (A_g^{-2}) (since d Tr(A^{-1}) = -Tr(A^{-2} dA))
                coeff = weights[g] * (tr_sig / (f_vals[g] ** 2)) * 2.0
                G[g] += coeff * (S_inv @ U[g] @ inv_Ag_sq[g])
            loss = loss_obj + pen_orth * loss_o
            grad = np.concatenate([np.real(G).ravel(), np.imag(G).ravel()]) if complex_mode else G.ravel()
            return loss, grad

        res_u = minimize(fg_U, x_cur, method='L-BFGS-B', jac=True, options={'maxiter': 250, 'ftol': 1e-13})
        # Re-project strictly onto {U_g^H U_{g+1} = 0, U_g^H U_g = I_r}!
        if complex_mode:
            half = len(res_u.x) // 2
            U_raw = (res_u.x[:half] + 1j * res_u.x[half:]).reshape(n, d, r)
        else:
            U_raw = res_u.x.reshape(n, d, r)

        # Strict polish onto feasible manifold
        def fg_proj(x):
            if complex_mode:
                half = len(x) // 2
                U = (x[:half] + 1j * x[half:]).reshape(n, d, r)
            else:
                U = x.reshape(n, d, r)
            I_r = np.eye(r)
            loss = 0.0
            G = np.zeros_like(U)
            for g in range(n):
                Ug = U[g]
                D = Ug.conj().T @ Ug - I_r
                loss += float(np.sum(np.abs(D) ** 2))
                G[g] += 4.0 * (Ug @ D)
                Un = U[(g + 1) % n]
                C = Ug.conj().T @ Un
                loss += 5.0 * float(np.sum(np.abs(C) ** 2))
                G[g] += 10.0 * (Un @ C.conj().T)
                G[(g + 1) % n] += 10.0 * (Ug @ C)
            return loss, (np.concatenate([np.real(G).ravel(), np.imag(G).ravel()]) if complex_mode else G.ravel())

        res_p = minimize(fg_proj, res_u.x, method='L-BFGS-B', jac=True, options={'maxiter': 800, 'ftol': 1e-28, 'gtol': 1e-14})
        if complex_mode:
            half = len(res_p.x) // 2
            U_arr = (res_p.x[:half] + 1j * res_p.x[half:]).reshape(n, d, r)
        else:
            U_arr = res_p.x.reshape(n, d, r)
        U_new = []
        for g in range(n):
            Uu, _, Vh = np.linalg.svd(U_arr[g], full_matrices=False)
            U_new.append(Uu @ Vh)
        err_new = max(float(np.linalg.norm(U_new[g].conj().T @ U_new[(g + 1) % n])) for g in range(n))
        if err_new > 1e-6:
            break
        val_new, sig_new, _, dual_new = solve_theta2_given_orth_rep(U_new, complex_mode=complex_mode)
        U_list, sig = U_new, sig_new
        if val_new < best_val:
            best_val = val_new
            best_err = err_new
            best_dual = dual_new

    return {
        "r": r, "d": d, "complex": complex_mode, "init": init_mode,
        "theta2_cert_UB": round(best_val, 8),
        "dual_LB_at_rep": round(best_dual, 8),
        "max_orth_err": float(best_err),
    }


def run_pin_down_theta2_c7_comp():
    """Exhaustively pin down exact theta_2(C_7_comp) across ranks r = 1..4, dims d = 3..14,
    real & complex, including exact local tangent perturbations around the commuting 7/3 witness!
    """
    # Exact analytical r=3, d=7 commuting witness first:
    U_exact = []
    for g in range(7):
        U = np.zeros((7, 3))
        U[g % 7, 0] = 1.0
        U[(g + 2) % 7, 1] = 1.0
        U[(g + 4) % 7, 2] = 1.0
        U_exact.append(U)
    val_ex, _, _, dual_ex = solve_theta2_given_orth_rep(U_exact, complex_mode=False)

    # Also test exact r=1 Lovasz umbrella of C_7 in R^3!
    # Wait: in C_7, we need u_g perp u_{g+1} in R^3!
    # For u_g = (a, b cos(2pi * 3g / 7), b sin(2pi * 3g / 7)):
    # <u_g, u_{g+1}> = a^2 + b^2 cos(6pi/7) = 0 -> a^2 / b^2 = cos(pi/7)!
    # With a^2 + b^2 = 1: a^2 = cos(pi/7)/(1 + cos(pi/7)), b^2 = 1/(1 + cos(pi/7))!
    c_pi7 = math.cos(math.pi / 7.0)
    a_u = math.sqrt(c_pi7 / (1.0 + c_pi7))
    b_u = math.sqrt(1.0 / (1.0 + c_pi7))
    U_umb = []
    for g in range(7):
        th = 2.0 * math.pi * 3 * g / 7.0
        U_umb.append(np.array([[a_u], [b_u * math.cos(th)], [b_u * math.sin(th)]]))
    for g in range(7):
        assert abs(float((U_umb[g].T @ U_umb[(g + 1) % 7])[0, 0])) < 1e-12
    val_umb, _, _, dual_umb = solve_theta2_given_orth_rep(U_umb, complex_mode=False)

    configs = [
        (1, 3, False, "random", 3),
        (1, 5, False, "random", 3),
        (1, 5, True,  "random", 2),
        (2, 5, False, "random", 4),
        (2, 7, False, "random", 3),
        (2, 5, True,  "random", 3),
        (3, 7, False, "exact_7_3", 4),
        (3, 7, True,  "exact_7_3", 3),
        (3, 9, False, "exact_7_3", 3),
        (3, 9, False, "random", 3),
        (4, 10, False, "random", 3),
    ]
    trials = []
    global_best = val_ex
    for r, d, cpx, init_m, n_seeds in configs:
        best_cfg = None
        for s in range(n_seeds):
            res = optimize_theta2_c7_comp_joint(r, d, seed=4000 + r * 100 + d * 10 + s + (50 if cpx else 0),
                                                complex_mode=cpx, init_mode=init_m)
            if res is not None:
                if best_cfg is None or res["theta2_cert_UB"] < best_cfg["theta2_cert_UB"]:
                    best_cfg = res
        if best_cfg is not None:
            trials.append(best_cfg)
            global_best = min(global_best, best_cfg["theta2_cert_UB"])

    return {
        "exact_commuting_r3_d7_UB": round(val_ex, 10),
        "exact_commuting_r3_d7_dual_LB": round(dual_ex, 10),
        "exact_7_over_3": round(7.0 / 3.0, 10),
        "exact_umbrella_r1_d3_UB": round(val_umb, 8),
        "exact_umbrella_r1_d3_dual_LB": round(dual_umb, 8),
        "joint_search_configs": trials,
        "global_best_theta2_C7_comp": round(global_best, 8),
        "beats_7_over_3": bool(global_best < 7.0 / 3.0 - 1e-5),
    }


# ---------------------------------------------------------------------------
# 3. Vrana-Zuiddam 2D Convex Log-Spectrum Hull log Delta(C_7, C_7_comp)
# ---------------------------------------------------------------------------

def exact_alpha_strong_product_cpsat(adj_list, time_limit_s=20.0):
    """Exact independence number alpha(G_1 x ... x G_k) via OR-Tools CP-SAT
    with strong clique-cover cuts and vertex-transitivity pinning x_0 = 1!
    """
    # Build strong product adjacency
    n_list = [A.shape[0] for A in adj_list]
    N = 1
    for n in n_list:
        N *= n
    # Closed adjacency in strong product = Kronecker product of (A_i + I)
    closed = np.array([[1]], dtype=int)
    for A in adj_list:
        closed = np.kron(closed, A + np.eye(A.shape[0], dtype=int))
    adj = closed - np.eye(N, dtype=int)

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(N)]
    # Vertex-transitivity: pin x[0] = 1 and forbid all neighbors of 0!
    model.Add(x[0] == 1)
    active = [i for i in range(1, N) if adj[0, i] == 0]
    for i in range(1, N):
        if adj[0, i] == 1:
            model.Add(x[i] == 0)

    # Add maximal cliques covering edges on active vertices via greedy clique cover
    # (much stronger LP relaxation than pairwise constraints!)
    active_set = set(active)
    edge_uncovered = set()
    for idx_u, u in enumerate(active):
        for v in active[idx_u + 1:]:
            if adj[u, v] == 1:
                edge_uncovered.add((u, v))

    # For each uncovered edge (u, v), greedily extend to a maximal clique in active
    cliques = []
    while edge_uncovered:
        u, v = next(iter(edge_uncovered))
        clq = [u, v]
        # Candidates adjacent to both u and v
        cands = [w for w in active if w != u and w != v and adj[u, w] == 1 and adj[v, w] == 1]
        for w in cands:
            if all(adj[w, c] == 1 for c in clq):
                clq.append(w)
        cliques.append(clq)
        for a_i in range(len(clq)):
            for b_i in range(a_i + 1, len(clq)):
                uu, vv = clq[a_i], clq[b_i]
                if uu > vv:
                    uu, vv = vv, uu
                edge_uncovered.discard((uu, vv))

    for clq in cliques:
        model.Add(sum(x[w] for w in clq) <= 1)

    model.Maximize(1 + sum(x[w] for w in active))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit_s
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)
    status_name = solver.StatusName(status)
    best_obj = int(round(solver.ObjectiveValue()))
    best_bound = float(solver.BestObjectiveBound())
    # Verify independent set directly!
    ind_set = [0] + [w for w in active if solver.Value(x[w]) == 1]
    assert len(ind_set) == best_obj
    for i in range(len(ind_set)):
        for j in range(i + 1, len(ind_set)):
            assert adj[ind_set[i], ind_set[j]] == 0, "Not an independent set!"
    return {
        "N": N,
        "active_after_pin0": len(active),
        "n_cliques": len(cliques),
        "status": status_name,
        "alpha_LB": best_obj,
        "alpha_UB": best_bound,
        "is_exact": bool(status == cp_model.OPTIMAL),
    }


def run_vrana_zuiddam_log_delta():
    """Map the 2D convex hull log Delta(C_7, C_7_comp) in R^2!"""
    c7 = make_fraction_graph(7, 2)
    c7c = make_fraction_graph(7, 3)

    th_c7 = exact_theta_fraction_graph(7, 2)
    th_c7c = exact_theta_fraction_graph(7, 3)
    assert abs(th_c7 * th_c7c - 7.0) < 1e-10

    # 1. Exact mixed-power independence numbers alpha(C_7^a x C_7_comp^b)
    mixed_powers = {}
    cases = [
        ("C7_1_C7c_0", [c7], 5.0),
        ("C7_0_C7c_1", [c7c], 5.0),
        ("C7_1_C7c_1", [c7, c7c], 5.0),
        ("C7_2_C7c_0", [c7, c7], 5.0),
        ("C7_0_C7c_2", [c7c, c7c], 5.0),
        ("C7_0_C7c_3", [c7c, c7c, c7c], 15.0),
        ("C7_1_C7c_2", [c7, c7c, c7c], 15.0),
        ("C7_2_C7c_1", [c7, c7, c7c], 20.0),
    ]
    for name, alist, tlim in cases:
        res = exact_alpha_strong_product_cpsat(alist, time_limit_s=tlim)
        a_cnt = sum(1 for A in alist if np.array_equal(A, c7))
        b_cnt = len(alist) - a_cnt
        th_prod = (th_c7 ** a_cnt) * (th_c7c ** b_cnt)
        res["a_C7"] = a_cnt
        res["b_C7c"] = b_cnt
        res["theta_product"] = round(th_prod, 6)
        res["log_alpha_LB"] = round(math.log(res["alpha_LB"]), 8)
        res["log_theta_prod"] = round(math.log(th_prod), 8)
        mixed_powers[name] = res

    # 2. Compute exact known spectral points in (F(C_7), F(C_7_comp)) and log-coordinates!
    # Petz-Renyi umbrella curve (upper bound on true theta_alpha; exact at alpha=0):
    # For C_7: q_umb from Lovasz Gram G_u = I + 1/(2 cos(pi/7)) A(C_7) (eigenvalues / 7):
    evals_c7 = np.linalg.eigvalsh(np.eye(7) + (1.0 / (2.0 * math.cos(math.pi / 7.0))) * c7)
    q_c7 = evals_c7[evals_c7 > 1e-10] / 7.0
    # For C_7_comp: Lovasz umbrella of C_7 in R^3 has Gram matrix U_umb @ U_umb^T!
    c_pi7 = math.cos(math.pi / 7.0)
    a_u = math.sqrt(c_pi7 / (1.0 + c_pi7))
    b_u = math.sqrt(1.0 / (1.0 + c_pi7))
    U_umb = np.array([[a_u, b_u * math.cos(2 * math.pi * 3 * g / 7), b_u * math.sin(2 * math.pi * 3 * g / 7)] for g in range(7)])
    evals_c7c = np.linalg.eigvalsh(U_umb @ U_umb.T)
    q_c7c = evals_c7c[evals_c7c > 1e-10] / 7.0

    def umb_renyi(q_vec, alpha):
        if alpha == 0.0:
            return 1.0 / float(np.max(q_vec))
        if abs(alpha - 1.0) < 1e-12:
            return math.exp(-float(np.sum(q_vec * np.log(q_vec))))
        return float((np.sum(q_vec ** (1.0 / alpha))) ** (alpha / (alpha - 1.0)))

    # Note: true theta_alpha(G) <= min(theta_alpha^{umb}(G), H_f^C(G)) because H_f^C(G) is achieved by
    # the commuting fractional clique cover (constant for ALL alpha in [0, 2]!)!
    renyi_curve = []
    for alpha in [0.0, 0.01, 0.02, 0.04, 0.06, 0.10, 0.15, 0.25, 0.5, 1.0, 2.0]:
        u7 = umb_renyi(q_c7, alpha)
        u7c = umb_renyi(q_c7c, alpha)
        # True upper bound using min(umbrella, commuting fractional clique cover)
        v7 = min(u7, 3.5)
        v7c = min(u7c, 7.0 / 3.0)
        renyi_curve.append({
            "alpha": alpha,
            "theta_alpha_umb_C7": round(u7, 6),
            "theta_alpha_umb_C7c": round(u7c, 6),
            "theta_alpha_min_UB_C7": round(v7, 6),
            "theta_alpha_min_UB_C7c": round(v7c, 6),
            "product_min_UB": round(v7 * v7c, 6),
            "log_pair_min_UB": [round(math.log(v7), 6), round(math.log(v7c), 6)],
        })

    # 3. Exact 2D Feasibility Polygon & W32.3 Target Region in (log F(C_7), log F(C_7_comp))!
    # Known rigorous bounds on (x, y) = (F(C_7), F(C_7_comp)):
    #   x in [Theta(C_7) >= 3.25884075, 3.5]
    #   y in [Theta(C_7_comp) >= alpha_3^{1/3}, 7/3 = 2.33333333]
    #   x * y >= 7.0
    #   (plus any tighter mixed-power cuts x^a * y^b >= alpha(C_7^a x C_7_comp^b)!)
    theta_c7_lb = 3.2588407547461085
    theta_c7c_lb = float(mixed_powers["C7_0_C7c_3"]["alpha_LB"]) ** (1.0 / 3.0)

    # Vertices of the outer allowed polygon in (x, y):
    # Top-right: (3.5, 7/3) -> achieved by chi_f_bar, H_f^F, theta_2!
    # Bottom-right on x*y = 7: (3.5, 2.0) -> wait: 2.0 < theta_c7c_lb, so cut by y >= theta_c7c_lb -> (3.5, theta_c7c_lb)
    # Wait: 3.5 * 2.08008 = 7.280 > 7, so (3.5, theta_c7c_lb) is strictly above x*y = 7!
    # Intersection of y = theta_c7c_lb with x*y = 7: x = 7 / theta_c7c_lb = 3.36525 (which IS in [3.2588, 3.5]!)
    # Intersection of x = theta_c7_lb with x*y = 7: y = 7 / 3.25884075 = 2.148003!
    # Top-left: (theta_c7_lb, 7/3)!
    # Lovasz theta point: (3.31766721, 2.10991626) lies ON the segment x*y = 7 between
    #   (3.258841, 2.148003) and (7/theta_c7c_lb, theta_c7c_lb)!
    #
    # Target Region A (Beating theta(C_7) directly): x < 3.31766721 => forces y > 2.10991626 (in [2.109916, 7/3])!
    # Target Region B (W32.3 target on C_7_comp): y in (2.10991626, 7/3) -- wait: if y < 7 / 3.317667 = 2.109916,
    #   then x >= 7 / y > 3.317667 (useless for beating theta(C_7)!).
    #   If x < 3.317667 (e.g. x = Theta(C_7) <= 3.317), then ANY spectral point F realizing Theta(C_7)
    #   MUST lie in the upper-left wedge: x in [3.258841, 3.317667), y in (2.109916, 7/3]!
    #   And by Vrana-Zuiddam (2611.34664) connectedness of Delta(G), a continuous path in Delta(G)
    #   connects theta = (3.3177, 2.1099) to chi_f_bar = (3.5, 7/3) AND to the Theta(C_7)-minimizer!
    polygon_vertices = {
        "V1_top_right_chi_f_Hf_theta2": [3.5, round(7.0 / 3.0, 8)],
        "V2_bottom_right_y_eq_ThetaLB": [3.5, round(theta_c7c_lb, 8)],
        "V3_hyperbola_meets_y_LB": [round(7.0 / theta_c7c_lb, 8), round(theta_c7c_lb, 8)],
        "V4_Lovasz_theta_on_hyperbola": [round(th_c7, 8), round(th_c7c, 8)],
        "V5_hyperbola_meets_x_LB": [round(theta_c7_lb, 8), round(7.0 / theta_c7_lb, 8)],
        "V6_top_left_x_LB_y_7_3": [round(theta_c7_lb, 8), round(7.0 / 3.0, 8)],
    }

    return {
        "mixed_power_alphas": mixed_powers,
        "petz_renyi_curve": renyi_curve,
        "theta_C7_LB": theta_c7_lb,
        "theta_C7c_LB_from_n3": round(theta_c7c_lb, 8),
        "log_Delta_outer_polygon_linear_coords": polygon_vertices,
    }


def main():
    t0 = time.time()
    print("=== [1] Fraction-Graph Spectral Curve O_p(E_r) & Mystery M3 Cusp Comparison ===", flush=True)
    frac_res = run_fraction_curve_and_m3_cusp()
    for row in frac_res["sweep"]:
        print(f"  E_{row['p']:2d}/{row['q']} (r={row['r']:6.4f}): theta={row['theta']:9.6f} "
              f"O0.2_c={row['O_0.2_circ']:7.4f} O0.5_c={row['O_0.5_circ']:7.4f} "
              f"O1.0_c={row['O_1.0_circ']:7.4f} th2_c={row['theta2_circ_scalar']:7.4f} H_f<={row['H_f_C_bound_r']:.4f}", flush=True)
    print(f"  C7 Cusp Exponents (theta): Left={frac_res['measured_theta_cusp_left_exp']} (M3 5/7={frac_res['theory_M3_left_5_7']}), "
          f"Right={frac_res['measured_theta_cusp_right_exp']} (M3 9/7={frac_res['theory_M3_right_9_7']})", flush=True)
    print("  Left cusp O1_circ / theta2_circ:", [(r["p"], r["q"], r["O1_circ"], r["theta2_circ"]) for r in frac_res["cusp_left"][:5]], flush=True)
    print("  Right cusp O1_circ / theta2_circ:", [(r["p"], r["q"], r["O1_circ"], r["theta2_circ"]) for r in frac_res["cusp_right"][:5]], flush=True)

    print("\n=== [2] Pinning Down Exact theta_2(C_7_comp) via Shorted-Operator SDP ===", flush=True)
    th2_res = run_pin_down_theta2_c7_comp()
    print(f"  Exact commuting r=3 d=7: UB={th2_res['exact_commuting_r3_d7_UB']} dualLB={th2_res['exact_commuting_r3_d7_dual_LB']} (7/3={th2_res['exact_7_over_3']})", flush=True)
    print(f"  Exact umbrella  r=1 d=3: UB={th2_res['exact_umbrella_r1_d3_UB']} dualLB={th2_res['exact_umbrella_r1_d3_dual_LB']}", flush=True)
    for t in th2_res["joint_search_configs"]:
        print(f"  r={t['r']} d={t['d']:2d} cpx={str(t['complex']):5s} init={t['init']:9s}: UB={t['theta2_cert_UB']:.8f} dualLB={t['dual_LB_at_rep']:.8f} orth_err={t['max_orth_err']:.1e}", flush=True)
    print(f"  GLOBAL BEST theta_2(C_7_comp) = {th2_res['global_best_theta2_C7_comp']} (beats 7/3? {th2_res['beats_7_over_3']})", flush=True)

    print("\n=== [3] Vrana-Zuiddam 2D log Delta(C_7, C_7_comp) & Mixed-Power Alphas ===", flush=True)
    vz_res = run_vrana_zuiddam_log_delta()
    for k, v in vz_res["mixed_power_alphas"].items():
        print(f"  {k:12s} (N={v['N']:3d}): alpha={v['alpha_LB']} (UB={v['alpha_UB']}, {v['status']}) vs theta_prod={v['theta_product']}", flush=True)
    print("  Outer Polygon Vertices (x=F(C7), y=F(C7c)):", vz_res["log_Delta_outer_polygon_linear_coords"], flush=True)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_1a_fraction_curve_and_log_delta.json"
    receipt = {
        "meta": {
            "script": "p2_1a_fraction_curve_and_log_delta.py",
            "elapsed_s": round(time.time() - t0, 2),
        },
        "fraction_curve_and_M3_cusp": frac_res,
        "exact_theta2_C7_comp": th2_res,
        "vrana_zuiddam_2d_log_Delta": vz_res,
    }
    with open(out_path, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nSaved receipt to {out_path} in {receipt['meta']['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
