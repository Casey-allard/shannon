#!/usr/bin/env python3
"""
Stage 8 Step 1 (Door 2 / UB-2): Degree-3 & Degree-4 Non-Matrix Clique Copositive Tensors
----------------------------------------------------------------------------------------
Escapes Theorem 1 (degree-2 matrix COP collapse to theta) and Theorem R1 (linear rank >= 3.5).
Tests:
1. Symmetric clique 3-tensor T_c(x,x,x) = sum x_u^3 + 3c sum (x_u^2 x_{u+1} + x_u x_{u+1}^2)
   and clique 4-tensor T_{4,c1,c2} on C_5 (calibration at c=2/3 -> sqrt(5)), C_6 (3.0), C_7^c,
   and C_7 across d = 1, 2, 3, 4 (with multi-start exponentiated-gradient + L-BFGS + exact
   d=1, 2 degree-6 SOS feasibility via CVXPY CLARABEL!).
2. Exact critical copositivity threshold c_crit^{(3)}(d) on C_5 vs C_7, and W32.3 check.
"""
import math
import os
import sys
import time
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LOG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "degree3_probe.log")


def log(msg):
    ts = time.strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")


def build_1d_clique_triples(n, c):
    """Exact nonzero entries (u, v, w, val) of symmetric clique 3-tensor T_c on C_n."""
    triples = {}
    for u in range(n):
        triples[(u, u, u)] = triples.get((u, u, u), 0.0) + 1.0
        v = (u + 1) % n
        # 3c * (x_u^2 x_v + x_u x_v^2) -> 3 permutations each -> coeff c on each ordered triple
        for a, b, d in [(u, u, v), (u, v, u), (v, u, u), (u, v, v), (v, u, v), (v, v, u)]:
            triples[(a, b, d)] = triples.get((a, b, d), 0.0) + c
    arr = np.array(list(triples.keys()), dtype=np.int32)
    vals = np.array(list(triples.values()), dtype=np.float64)
    return arr[:, 0], arr[:, 1], arr[:, 2], vals


def build_tensor_arrays_d(n, d, c):
    """
    Build exact sparse arrays (U, V, W, vals) for T_c^{otimes d} for d <= 4
    (49^4 = 5.76M nonzeros for C_7, 35^3 = 42k for C_5).
    Also returns a fast evaluator for d >= 1 via factored or sparse contraction.
    """
    u1, v1, w1, val1 = build_1d_clique_triples(n, c)
    U, V, W, VAL = u1.copy(), v1.copy(), w1.copy(), val1.copy()
    for _ in range(1, d):
        U = (U[:, None] * n + u1[None, :]).ravel()
        V = (V[:, None] * n + v1[None, :]).ravel()
        W = (W[:, None] * n + w1[None, :]).ravel()
        VAL = np.outer(VAL, val1).ravel()
    return U, V, W, VAL


def eval_and_grad_sparse(N, U, V, W, VAL, x):
    """Return f(x) = T(x,x,x) and grad_f(x) = 3 * T(., x, x)."""
    terms = VAL * x[V] * x[W]
    grad = np.bincount(U, weights=terms, minlength=N)
    f = float(np.dot(x, grad))
    return f, 3.0 * grad


def minimize_3tensor_simplex(N, d, U, V, W, VAL, n_restarts=120, n_iters=600, seed=42):
    """Adversarial multi-start minimization on Delta_N via mirror-descent + Frank-Wolfe + L-BFGS."""
    rng = np.random.default_rng(seed)
    best_f = float("inf")
    best_x = None

    # Include structured starts: uniform, sparse uniform (pairs, triples, 10-sets, Delsarte modes)
    starts = [np.full(N, 1.0 / N)]
    # Adversarial Lovasz/Delsarte wave modes (freq 3 on C_7 / freq 2 on C_5) along 1..d axes!
    n_base = round(N ** (1.0 / d))
    if n_base ** d == N:
        pts = np.indices((n_base,) * d).reshape(d, -1).T
        k_crit = n_base // 2  # 3 for C_7, 2 for C_5
        for eps in (0.05, 0.2, 0.5, 0.9):
            w_all = np.prod(1.0 + eps * np.cos(2.0 * math.pi * k_crit * pts / n_base), axis=1)
            w_all = np.maximum(w_all, 0.0)
            if w_all.sum() > 0:
                starts.append(w_all / w_all.sum())
            w_1 = np.maximum(1.0 + eps * np.cos(2.0 * math.pi * k_crit * pts[:, 0] / n_base), 0.0)
            starts.append(w_1 / w_1.sum())
    for k in (1, 2, 3, 4, 5, 7, 10):
        if k <= N:
            s = np.zeros(N)
            idx = rng.choice(N, size=k, replace=False)
            s[idx] = 1.0 / k
            starts.append(s)
    # Also structured cyclic/alternating modes and Dirichlet(0.3) + Dirichlet(2.0) random starts
    for r in range(n_restarts):
        if r % 3 == 0:
            s = rng.dirichlet(np.full(N, 0.25))
        elif r % 3 == 1:
            s = rng.dirichlet(np.full(N, 2.0))
        else:
            s = np.abs(1.0 + 0.8 * np.cos(2.0 * np.pi * 3.0 * np.arange(N) / max(7, N) + rng.uniform(0, 6.28)))
            s /= s.sum()
        starts.append(s)

    for si, x0 in enumerate(starts):
        x = x0.copy()
        eta = 0.8
        for it in range(n_iters):
            f, g = eval_and_grad_sparse(N, U, V, W, VAL, x)
            # Check multiplicative weights / mirror descent update
            # Backtracking or step scaling by gradient range
            g_shift = g - g.min()
            mx = g_shift.max()
            if mx < 1e-15:
                break
            step = eta / max(mx, 1e-8)
            x_new = x * np.exp(-step * g_shift)
            x_new /= x_new.sum()
            # Also check away-step Frank-Wolfe vertex (exact minimum coordinate of g!)
            vmin = int(np.argmin(g))
            gap = float(np.dot(x, g) - g[vmin])
            if gap < 1e-11:
                x = x_new
                break
            x = x_new
            if (it + 1) % 150 == 0:
                eta *= 0.6
        f, g = eval_and_grad_sparse(N, U, V, W, VAL, x)
        # Polish top candidates with exact SLSQP/L-BFGS on softmax parameterization
        if si < 16 or f < best_f + 1e-4:
            # Active set support polish using scipy SLSQP or softmax L-BFGS
            supp = np.where(x > 1e-9)[0]
            if len(supp) <= 500:
                z0 = np.log(np.maximum(x[supp], 1e-12))
                def obj_sub(z):
                    ez = np.exp(z - z.max())
                    xs = np.zeros(N)
                    xs[supp] = ez / ez.sum()
                    val, gr = eval_and_grad_sparse(N, U, V, W, VAL, xs)
                    p = xs[supp]
                    gs = gr[supp]
                    jac = p * (gs - np.dot(p, gs))
                    return val, jac
                res = minimize(obj_sub, z0, jac=True, method="L-BFGS-B", options={"maxiter": 200, "ftol": 1e-14})
                ez = np.exp(res.x - res.x.max())
                x = np.zeros(N)
                x[supp] = ez / ez.sum()
                f, g = eval_and_grad_sparse(N, U, V, W, VAL, x)
        if f < best_f:
            best_f = f
            best_x = x.copy()
    return best_f, best_x


def check_sos_deg6_1d(n, c, target_val):
    """
    Exact degree-6 SOS verification on R^n (for y >= 0 via x_u = y_u^2):
      T_c(y^{\circ 2}) - target_val * (sum y_u^2)^3 is SOS of homogeneous degree-3 monomials!
    Number of degree-3 monomials in n vars = C(n+2, 3): n=5 -> 35, n=7 -> 84 (tiny CLARABEL SDP!).
    """
    # Enumerate all degree-3 monomial exponents (alpha_0, ..., alpha_{n-1}) summing to 3
    exps3 = []
    for i in range(n):
        for j in range(i, n):
            for k in range(j, n):
                e = [0] * n
                e[i] += 1; e[j] += 1; e[k] += 1
                exps3.append(tuple(e))
    m3 = len(exps3)
    # All degree-6 monomials of form 2 * beta (even!) since P(y^{\circ 2}) only has even exponents in y!
    # Wait: even exponents 2*beta where sum beta = 3 (exact same index set `exps3`!), PLUS cross terms where alpha_a + alpha_b is EVEN or ODD!
    # Any degree-6 monomial y^gamma (sum gamma = 6) receives sum_{a,b: e_a+e_b=gamma} Q_{ab}.
    poly_coeff = {}
    # T_c(y^{\circ 2}) = sum y_u^6 + 3c sum (y_u^4 y_{u+1}^2 + y_u^2 y_{u+1}^4)
    for u in range(n):
        e = [0] * n; e[u] = 6
        poly_coeff[tuple(e)] = poly_coeff.get(tuple(e), 0.0) + 1.0
        v = (u + 1) % n
        e1 = [0] * n; e1[u] = 4; e1[v] = 2
        e2 = [0] * n; e2[u] = 2; e2[v] = 4
        poly_coeff[tuple(e1)] = poly_coeff.get(tuple(e1), 0.0) + 3.0 * c
        poly_coeff[tuple(e2)] = poly_coeff.get(tuple(e2), 0.0) + 3.0 * c
    # Subtract target_val * (sum y_u^2)^3 = target_val * sum_{i,j,k} y_i^2 y_j^2 y_k^2
    for i in range(n):
        for j in range(n):
            for k in range(n):
                e = [0] * n; e[i] += 2; e[j] += 2; e[k] += 2
                poly_coeff[tuple(e)] = poly_coeff.get(tuple(e), 0.0) - target_val

    # Group pairs (a, b) in [0..m3-1]^2 by total exponent e_a + e_b
    by_gamma = {}
    for a in range(m3):
        ea = exps3[a]
        for b in range(a, m3):
            eb = exps3[b]
            g = tuple(ea[t] + eb[t] for t in range(n))
            by_gamma.setdefault(g, []).append((a, b))

    # Solve feasibility / max t s.t. P(y^{\circ 2}) - t * (sum y_u^2)^3 is SOS:
    Q = cp.Variable((m3, m3), symmetric=True)
    t_var = cp.Variable()
    # Wait: linearize RHS for max t: P_T(y) - t * (sum y_u^2)^3 = m3^T Q m3!
    # Recompute T_c coeffs and (sum y^2)^3 coeffs separately!
    t_coeffs, s_coeffs = {}, {}
    for g, cval in poly_coeff.items():
        # Separate: recompute cleanly
        pass
    t_coeffs, s_coeffs = {}, {}
    for u in range(n):
        e = [0] * n; e[u] = 6
        t_coeffs[tuple(e)] = t_coeffs.get(tuple(e), 0.0) + 1.0
        v = (u + 1) % n
        e1 = [0] * n; e1[u] = 4; e1[v] = 2
        e2 = [0] * n; e2[u] = 2; e2[v] = 4
        t_coeffs[tuple(e1)] = t_coeffs.get(tuple(e1), 0.0) + 3.0 * c
        t_coeffs[tuple(e2)] = t_coeffs.get(tuple(e2), 0.0) + 3.0 * c
    for i in range(n):
        for j in range(n):
            for k in range(n):
                e = [0] * n; e[i] += 2; e[j] += 2; e[k] += 2
                s_coeffs[tuple(e)] = s_coeffs.get(tuple(e), 0.0) + 1.0

    cons = [Q >> 0]
    for g, pairs in by_gamma.items():
        lhs = sum((Q[a, b] if a == b else 2.0 * Q[a, b]) for a, b in pairs)
        rhs_t = t_coeffs.get(g, 0.0)
        rhs_s = s_coeffs.get(g, 0.0)
        if rhs_s != 0.0:
            cons.append(lhs == rhs_t - t_var * rhs_s)
        else:
            cons.append(lhs == rhs_t)
    prob = cp.Problem(cp.Maximize(t_var), cons)
    prob.solve(solver=cp.CLARABEL)
    sos_max_t = float(prob.value) if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else float("nan")
    sos_bound = sos_max_t ** (-0.5) if sos_max_t > 0 else float("inf")
    return sos_max_t, sos_bound


def check_4tensor_c7_c5(n, d, c1, c2, n_restarts=60, seed=101):
    """Symmetric clique 4-tensor on C_n: sum x_u^4 + 4 c1 sum (x_u^3 x_{u+1} + x_u x_{u+1}^3) + 6 c2 sum x_u^2 x_{u+1}^2."""
    # Exact 1D triples/quads for order 4
    quads = {}
    for u in range(n):
        quads[(u, u, u, u)] = quads.get((u, u, u, u), 0.0) + 1.0
        v = (u + 1) % n
        # 4 c1 * (x_u^3 x_v + x_u x_v^3) -> 4 ordered permutations each -> coeff c1
        for perm in [(u,u,u,v),(u,u,v,u),(u,v,u,u),(v,u,u,u), (u,v,v,v),(v,u,v,v),(v,v,u,v),(v,v,v,u)]:
            quads[perm] = quads.get(perm, 0.0) + c1
        # 6 c2 * x_u^2 x_v^2 -> 6 ordered permutations -> coeff c2
        for perm in [(u,u,v,v),(u,v,u,v),(u,v,v,u),(v,u,u,v),(v,u,v,u),(v,v,u,u)]:
            quads[perm] = quads.get(perm, 0.0) + c2
    arr = np.array(list(quads.keys()), dtype=np.int32)
    vals = np.array(list(quads.values()), dtype=np.float64)
    q0, q1, q2, q3, qv = arr[:,0], arr[:,1], arr[:,2], arr[:,3], vals
    for _ in range(1, d):
        q0 = (q0[:,None]*n + arr[:,0][None,:]).ravel()
        q1 = (q1[:,None]*n + arr[:,1][None,:]).ravel()
        q2 = (q2[:,None]*n + arr[:,2][None,:]).ravel()
        q3 = (q3[:,None]*n + arr[:,3][None,:]).ravel()
        qv = np.outer(qv, vals).ravel()
    N = n ** d
    rng = np.random.default_rng(seed)
    best_f = float("inf")
    starts = [np.full(N, 1.0/N)] + [rng.dirichlet(np.full(N, 0.35 if r%2==0 else 2.0)) for r in range(n_restarts)]
    for x0 in starts:
        x = x0.copy()
        eta = 0.7
        for it in range(300):
            terms = qv * x[q1] * x[q2] * x[q3]
            g = 4.0 * np.bincount(q0, weights=terms, minlength=N)
            gs = g - g.min()
            if gs.max() < 1e-14:
                break
            x *= np.exp(-(eta / gs.max()) * gs)
            x /= x.sum()
            if (it + 1) % 100 == 0:
                eta *= 0.6
        terms = qv * x[q1] * x[q2] * x[q3]
        f = float(np.dot(x, np.bincount(q0, weights=terms, minlength=N)))
        if f < best_f:
            best_f = f
    return best_f, (best_f ** (-1.0 / (3.0 * d)) if best_f > 0 else float("inf"))


def eval_c7_complement_3tensor(c_pair, c_tri):
    """
    Evaluate 3-tensor on C_7^c (triangles EXIST in C_7^c: gap >= 2 steps!):
    Cliques in C_7^c are singletons {u}, pairs {u, u+2}, {u, u+3}, and triangles (e.g., {0, 2, 4}, {0, 2, 5} up to rotation)!
    Note vertex-transitive Z_7 symmetry: test exact degree-6 SOS & min_{Delta_7} on C_7^c!
    """
    n = 7
    triples = {}
    def add(t, v):
        triples[t] = triples.get(t, 0.0) + v
    for u in range(7):
        add((u, u, u), 1.0)
        for off in (2, 3):
            v = (u + off) % 7
            for a, b, d in [(u,u,v),(u,v,u),(v,u,u),(u,v,v),(v,u,v),(v,v,u)]:
                add((a, b, d), c_pair)
        # Every triangle up to rotation in C_7^c is {u, u+2, u+4} and {u, u+2, u+5} -> all 7 shifts of (0,2,4) & (0,2,5)? Check: {0,2,5} has diffs 2,3,2 -> same orbit as {0,2,4}? No: {0,2,4} diffs 2,2,3; {0,2,5} diffs 2,3,2 -> SAME orbit under shifts! Wait: check all triangles in C_7^c!
    all_tris = set()
    for a in range(7):
        for b in range(a + 1, 7):
            if min((b-a)%7, (a-b)%7) >= 2:
                for cc in range(b + 1, 7):
                    if min((cc-a)%7, (a-cc)%7) >= 2 and min((cc-b)%7, (b-cc)%7) >= 2:
                        all_tris.add((a, b, cc))
    for a, b, cc in all_tris:
        for perm in set([(a,b,cc),(a,cc,b),(b,a,cc),(b,cc,a),(cc,a,b),(cc,b,a)]):
            add(perm, c_tri)
    arr = np.array(list(triples.keys()), dtype=np.int32)
    vals = np.array(list(triples.values()), dtype=np.float64)
    f, best_x = minimize_3tensor_simplex(7, 1, arr[:,0], arr[:,1], arr[:,2], vals, n_restarts=150, n_iters=600)
    return f, f ** (-0.5), len(all_tris), best_x


def main():
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    t0 = time.time()
    log("=== STAGE 8 DOOR 2 (UB-2): DEGREE-3 & DEGREE-4 CLIQUE TENSORS ===")

    # 1. C_5 Calibration (must preserve sqrt(5) = 2.23606798)
    log("\n--- 1. Calibration on C_5 (target sqrt(5) = 2.23606798) ---")
    for c in [0.60, 0.65, 2.0/3.0, 0.70, 0.75]:
        sos_t, sos_bnd = check_sos_deg6_1d(5, c, 0.0)
        unif_val = (1.0 + 6.0 * c) / 25.0
        msg = f"  C_5 c={c:.6f}: unif_bnd={unif_val**(-0.5):.8f} | d=1 SOS_bnd={sos_bnd:.8f}"
        for d in (1, 2, 3):
            U, V, W, VAL = build_tensor_arrays_d(5, d, c)
            fmin, xmin = minimize_3tensor_simplex(5**d, d, U, V, W, VAL, n_restarts=80 if d<=2 else 40, n_iters=500)
            bnd = fmin ** (-1.0 / (2.0 * d))
            msg += f" | d={d}:{bnd:.8f}"
        log(msg)

    # 2. C_7 Degree-3 Clique Tensor Scan (d = 1, 2, 3, and critical threshold)
    log("\n--- 2. Attack on C_7 Degree-3 Clique Tensor (vartheta = 3.31766721) ---")
    for c in [0.575291, 0.580, 0.585, 0.590, 0.600, 0.610, 0.623490]:
        sos_t, sos_bnd = check_sos_deg6_1d(7, c, 0.0)
        unif_bnd = ((1.0 + 6.0 * c) / 49.0) ** (-0.5)
        msg = f"  C_7 c={c:.6f}: unif={unif_bnd:.8f} | d=1 SOS_bnd={sos_bnd:.8f}"
        for d in (1, 2, 3):
            U, V, W, VAL = build_tensor_arrays_d(7, d, c)
            fmin, xmin = minimize_3tensor_simplex(7**d, d, U, V, W, VAL, n_restarts=100 if d<=2 else 50, n_iters=600)
            bnd = fmin ** (-1.0 / (2.0 * d))
            msg += f" | d={d}:{bnd:.8f}"
            if d == 1 and abs(bnd - unif_bnd) > 1e-5:
                msg += f"(supp={int(np.sum(xmin>1e-5))})"
        log(msg)

    # 3. Direct d=4 adversarial check on the best surviving c (if any d=1..3 SOS/opt stays < 3.317667!)
    log("\n--- 3. Fine c scan near c_theta=0.575291 at d=1..4 ---")
    for c in [0.5755, 0.5765, 0.5780, 0.5800]:
        U4, V4, W4, VAL4 = build_tensor_arrays_d(7, 4, c)
        fmin4, _ = minimize_3tensor_simplex(7**4, 4, U4, V4, W4, VAL4, n_restarts=8, n_iters=220, seed=777)
        log(f"  C_7 d=4 c={c:.6f}: bnd_4 = {fmin4**(-1.0/8.0):.8f} (vs vartheta={THETA_C7:.8f})")

    # 4. Degree-4 Clique Tensor Check (C_5 calibration vs C_7)
    log("\n--- 4. Degree-4 Clique Tensor Check T_{4, c1, c2} ---")
    # Uniform on C_n: (1 + 8*c1 + 6*c2) / n^3 -> C_5 = 5^{-3/2} <=> 1+8c1+6c2 = 5*sqrt(5) = 11.1803399
    # C_7 vartheta: 1 + 8*c1 + 6*c2 = (7/vartheta)^3 = 9.3923135 -> e.g. c1=0.60, c2=0.60 -> 9.4; c1=0.62, c2=0.62 -> 9.68!
    for label, n, c1, c2 in [
        ("C5_unif_sqrt5", 5, 0.727167, 0.727167),
        ("C7_theta",      7, 0.599451, 0.599451),
        ("C7_above1",     7, 0.610000, 0.610000),
        ("C7_skew",       7, 0.550000, 0.690000),
        ("C7_asym_edge",  7, 0.630000, 0.575000),
    ]:
        line = f"  {label:14s} (c1={c1:.4f}, c2={c2:.4f}):"
        for d in (1, 2):
            f4, bnd4 = check_4tensor_c7_c5(n, d, c1, c2, n_restarts=60)
            line += f" d={d}:{bnd4:.8f}"
        log(line)

    # 5. W32.3 Complement Check on C_7^c (K_3 cliques exist!)
    log("\n--- 5. W32.3 Check on C_7^c (target in (2.10991626, 2.23606798]) ---")
    # On C_7^c, each vertex has deg 4 (2*7 pairs, 7 triangles of {u, u+2, u+4}!)
    # Check several (c_pair, c_tri) choices on d=1 C_7^c
    for cp_v, ct_v in [(0.55, 0.30), (0.60, 0.40), (0.65, 0.50), (0.666667, 0.45)]:
        fc, bc, ntri, _ = eval_c7_complement_3tensor(cp_v, ct_v)
        log(f"  C_7^c (c_pair={cp_v:.4f}, c_tri={ct_v:.4f}, tris={ntri}): min^{{-1/2}} = {bc:.8f} (vs vartheta_c = {7.0/THETA_C7:.8f})")

    log(f"\nCompleted Stage 8 Step 1 in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
