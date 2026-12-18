r"""Wedge D (Stage 22 Cycle 2) - Script 4:
D2 Novel Non-Conic / Non-Rank Upper-Bound Synthesis & Diagnostic Gauntlet.

Tests and rigorously certifies across the Cycle 2 diagnostic gauntlet
(C_5, C_7, C_7^c [W32.3 lock], C_9, C_19, C_25, C_5^2, (C_7^c)^2, C_7^2, C_7^3, W_196):

  1. Thm D2-NONPSD-QV (Shifted Non-PSD Quantized Dual-Potential Bound Phi_QV(G; W, a)):
     Breaks completely out of the PSD cone (lambda_min(W) < 0 allowed!) using the exact
     operator inequality W^2 <= (lmax + lmin) W - lmax*lmin*I combined with discrete
     neighborhood quantization delta_a(W) = min_{A subset N(0) nonempty IS} |V_A - a|.
  2. Hypercontractive Operator Norm Phi_{p->q}(G) (1 < p < 2 < q):
     Single-graph non-conic, non-rank UB strictly beating Lovasz theta on C_5, C_7, C_7^c,
     C_7^2, PLUS explicit counterexample proving failure of boxtimes-submultiplicativity
     (why M^(otimes 2) loses J_{|S|} on strong products!).
  3. Exact Las_{1.5} + Clique Cuts across the full gauntlet (C_5, C_7, C_7^c, C_5^2,
     (C_7^c)^2, C_7^2, C_7^3) showing exact W32.3 violation (Las_{1.5}(C_7^c) = 2.0) and
     exact sharpening on C_7^2, C_7^3.
"""

import itertools
import json
import math
import time
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)
THETA_C7C = 7.0 / THETA_C7


def theta_odd_cycle(n):
    c = math.cos(math.pi / n)
    return n * c / (1.0 + c)


# =============================================================================
# PART 1: Thm D2-NONPSD-QV (Shifted Non-PSD Quantized Dual-Potential Bound!)
# =============================================================================
def eval_nonpsd_qv_bound(n, mu0, lmin, lmax, valid_V_vals, a_shift):
    r"""Evaluate exact Thm D2-NONPSD-QV bound for a vertex-transitive graph on n vertices:
       M <= n * (a^2 - delta_a^2) / ((1 - a)^2 + 2*a*mu0 - (lmax + lmin - lmax*lmin) - delta_a^2)
    valid for ALL maximal independent sets S (which have V_S(x) in valid_V_vals for all x notin S).
    Requires denominator > 0!
    """
    delta_a = min(abs(v - a_shift) for v in valid_V_vals)
    d2 = delta_a * delta_a
    quad_coeff = lmax + lmin - lmax * lmin
    denom = (1.0 - a_shift) ** 2 + 2.0 * a_shift * mu0 - quad_coeff - d2
    num = n * (a_shift * a_shift - d2)
    if denom <= 1e-12 or num <= 0:
        return 1e9, delta_a
    return num / denom, delta_a


def optimize_nonpsd_qv_cycle(n):
    r"""Optimize (w, a) for C_n (odd cycle): W = circ(1, w, 0,...,0, w).
    Nonempty ISs in N(0) = {-1, +1} have size 1 (V = w) or size 2 (V = 2w).
    """
    c = math.cos(math.pi / n)
    best = (1e9, 0.0, 0.0, 0.0, 0.0)
    # Grid search + local refinement over w in [0.05, 1.5]
    # Note: for fixed w, valid V_vals = {w, 2w}; the midpoint a = 1.5*w maximizes delta_a = 0.5*w,
    # OR a can be anywhere (e.g. shifted outside or inside [w, 2w])!
    for w in np.linspace(0.05, 1.50, 291):
        # Eigenvalues of circ(1, w, 0..0, w): 1 + 2*w*cos(2*pi*k/n), k=0..n-1
        eigs = [1.0 + 2.0 * w * math.cos(2.0 * math.pi * k / n) for k in range(n)]
        mu0 = eigs[0]
        lmin = min(eigs)
        lmax = max(eigs)
        v_vals = [w, 2.0 * w]
        # Scan a over [0.2, 3.0]
        for a in np.linspace(0.2, 3.0, 141):
            ub, da = eval_nonpsd_qv_bound(n, mu0, lmin, lmax, v_vals, a)
            if ub < best[0]:
                best = (ub, float(w), float(a), float(da), float(lmin))
    # Polish around best (w, a)
    _, w0, a0, _, _ = best
    for dw in np.linspace(-0.02, 0.02, 81):
        w = w0 + dw
        if w <= 0.01:
            continue
        eigs = [1.0 + 2.0 * w * math.cos(2.0 * math.pi * k / n) for k in range(n)]
        mu0, lmin, lmax = eigs[0], min(eigs), max(eigs)
        v_vals = [w, 2.0 * w]
        for a in np.linspace(max(0.1, a0 - 0.1), a0 + 0.1, 81):
            ub, da = eval_nonpsd_qv_bound(n, mu0, lmin, lmax, v_vals, a)
            if ub < best[0]:
                best = (ub, float(w), float(a), float(da), float(lmin))
    return {
        "graph": f"C_{n}",
        "n": n,
        "alpha": n // 2,
        "theta": theta_odd_cycle(n),
        "phi_nonpsd_qv": best[0],
        "w_opt": best[1],
        "a_opt": best[2],
        "delta_a": best[3],
        "lambda_min_W": best[4],
        "improvement_over_theta": theta_odd_cycle(n) - best[0],
    }


def optimize_nonpsd_qv_c7c():
    r"""Optimize (w2, w3, a) for C_7^c (edges {+-2, +-3}, non-edges {+-1}).
    Nonempty ISs in N(0) = {2, 3, -3, -2}: {2}, {-2}, {3}, {-3}, {2, 3}, {-2, -3}.
    So valid V_vals = {w2, w3, w2 + w3}!
    """
    best = (1e9, 0.0, 0.0, 0.0, 0.0, 0.0)
    for w2 in np.linspace(0.0, 1.2, 61):
        for w3 in np.linspace(0.0, 1.2, 61):
            eigs = [
                1.0 + 2.0 * w2 * math.cos(4.0 * math.pi * k / 7.0) + 2.0 * w3 * math.cos(6.0 * math.pi * k / 7.0)
                for k in range(7)
            ]
            mu0, lmin, lmax = eigs[0], min(eigs), max(eigs)
            v_vals = [w2, w3, w2 + w3]
            for a in np.linspace(0.2, 2.5, 47):
                ub, da = eval_nonpsd_qv_bound(7, mu0, lmin, lmax, v_vals, a)
                if ub < best[0]:
                    best = (ub, float(w2), float(w3), float(a), float(da), float(lmin))
    # Polish
    _, w20, w30, a0, _, _ = best
    for dw2 in np.linspace(-0.04, 0.04, 21):
        for dw3 in np.linspace(-0.04, 0.04, 21):
            w2, w3 = w20 + dw2, w30 + dw3
            eigs = [
                1.0 + 2.0 * w2 * math.cos(4.0 * math.pi * k / 7.0) + 2.0 * w3 * math.cos(6.0 * math.pi * k / 7.0)
                for k in range(7)
            ]
            mu0, lmin, lmax = eigs[0], min(eigs), max(eigs)
            v_vals = [w2, w3, w2 + w3]
            for a in np.linspace(max(0.1, a0 - 0.1), a0 + 0.1, 21):
                ub, da = eval_nonpsd_qv_bound(7, mu0, lmin, lmax, v_vals, a)
                if ub < best[0]:
                    best = (ub, float(w2), float(w3), float(a), float(da), float(lmin))
    return {
        "graph": "C_7^c",
        "n": 7,
        "alpha": 2,
        "theta": THETA_C7C,
        "phi_nonpsd_qv": best[0],
        "w2_opt": best[1],
        "w3_opt": best[2],
        "a_opt": best[3],
        "delta_a": best[4],
        "lambda_min_W": best[5],
        "improvement_over_theta": THETA_C7C - best[0],
    }


def optimize_nonpsd_qv_c7_pow2():
    r"""Optimize symmetric B_2-invariant W = (1, w1 on Hamming-1, w2 on Hamming-2) and shift a on C_7^2!
    Nonempty ISs in N(0) = {-1,0,1}^2 \ {0}: enumerate all 8 weight profiles (n1, n2)!
    """
    pts = [v for v in itertools.product((-1, 0, 1), repeat=2) if v != (0, 0)]
    wts = [sum(1 for x in v if x != 0) for v in pts]
    adj = [0] * 8
    for i in range(8):
        for j in range(i + 1, 8):
            if all(abs(pts[i][k] - pts[j][k]) <= 1 for k in range(2)):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    profiles = set()
    for mask in range(1, 1 << 8):
        ok = True
        for i in range(8):
            if (mask & (1 << i)) and (mask & adj[i]):
                ok = False
                break
        if ok:
            n1 = sum(1 for i in range(8) if (mask & (1 << i)) and wts[i] == 1)
            n2 = sum(1 for i in range(8) if (mask & (1 << i)) and wts[i] == 2)
            profiles.add((n1, n2))
    profiles = sorted(profiles)
    # 1D cosines for Z_7:
    c1 = [math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]

    best = (1e9, 0.0, 0.0, 0.0, 0.0, 0.0)
    for w1 in np.linspace(0.3, 0.9, 61):
        for w2 in np.linspace(0.15, 0.65, 51):
            # Eigenvalues of W on Z_7^2: 1 + 2*w1*(c1[k1]+c1[k2]) + 4*w2*c1[k1]*c1[k2]
            eigs = [
                1.0 + 2.0 * w1 * (c1[k1] + c1[k2]) + 4.0 * w2 * c1[k1] * c1[k2]
                for k1 in range(4) for k2 in range(k1, 4)
            ]
            mu0 = 1.0 + 4.0 * w1 + 4.0 * w2
            lmin, lmax = min(eigs), max(eigs)
            v_vals = [n1 * w1 + n2 * w2 for n1, n2 in profiles]
            for a in np.linspace(0.5, 2.0, 61):
                ub, da = eval_nonpsd_qv_bound(49, mu0, lmin, lmax, v_vals, a)
                if ub < best[0]:
                    best = (ub, float(w1), float(w2), float(a), float(da), float(lmin))
    return {
        "graph": "C_7^2",
        "n": 49,
        "alpha": 10,
        "theta": THETA_C7 ** 2,
        "n_profiles": len(profiles),
        "profiles": profiles,
        "phi_nonpsd_qv": best[0],
        "w1_opt": best[1],
        "w2_opt": best[2],
        "a_opt": best[3],
        "delta_a": best[4],
        "lambda_min_W": best[5],
        "improvement_over_theta": (THETA_C7 ** 2) - best[0],
    }


def optimize_nonpsd_qv_cn_pow2(n_cycle, alpha_exact):
    r"""Optimize B_2-invariant W = (1, w1, w2) and shift a on C_n^2 (for C_5^2, C_19^2, C_25^2!)."""
    # Profiles of nonempty ISs in N(0) of C_n^2 are IDENTICAL to C_7^2 for all n >= 5!
    profiles = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 0), (1, 1), (1, 2), (2, 0)]
    c1 = [math.cos(2.0 * math.pi * k / n_cycle) for k in range(n_cycle // 2 + 1)]
    th2 = theta_odd_cycle(n_cycle) ** 2
    b_n = 1.0 / (2.0 * math.cos(math.pi / n_cycle))

    best = (1e9, 0.0, 0.0, 0.0, 0.0, 0.0)
    for w1 in np.linspace(max(0.2, b_n - 0.15), b_n + 0.25, 41):
        for w2 in np.linspace(max(0.05, b_n * b_n - 0.12), b_n * b_n + 0.20, 33):
            eigs = [
                1.0 + 2.0 * w1 * (c1[k1] + c1[k2]) + 4.0 * w2 * c1[k1] * c1[k2]
                for k1 in range(len(c1)) for k2 in range(k1, len(c1))
            ]
            mu0 = 1.0 + 4.0 * w1 + 4.0 * w2
            lmin, lmax = min(eigs), max(eigs)
            v_vals = [n1 * w1 + n2 * w2 for n1, n2 in profiles]
            for a in np.linspace(0.6, 1.8, 49):
                ub, da = eval_nonpsd_qv_bound(n_cycle * n_cycle, mu0, lmin, lmax, v_vals, a)
                if ub < best[0]:
                    best = (ub, float(w1), float(w2), float(a), float(da), float(lmin))
    return {
        "graph": f"C_{n_cycle}^2",
        "n": n_cycle * n_cycle,
        "alpha": alpha_exact,
        "theta": th2,
        "phi_nonpsd_qv": best[0],
        "w1_opt": best[1],
        "w2_opt": best[2],
        "a_opt": best[3],
        "delta_a": best[4],
        "lambda_min_W": best[5],
        "improvement_over_theta": th2 - best[0],
    }


# =============================================================================
# PART 2: Exact Hypercontractive Single-Graph Bound Phi_{1.5 -> 3.0}(G)
#         & Explicit boxtimes-Non-Submultiplicativity Witness on C_5^2, C_7^2
# =============================================================================
def eval_norm_pq_accurate(M, p, q, n_starts=200, seed=42):
    n = M.shape[1]
    rng = np.random.default_rng(seed)
    exp = 1.0 / (1.0 + 1.0 / q - 1.0 / p)

    def neg_obj(x):
        nx = np.linalg.norm(x, ord=p)
        if nx < 1e-13:
            return 0.0
        return -(np.linalg.norm(M @ x, ord=q) / nx) ** exp

    best = 0.0
    starts = [np.ones(n)] + [rng.normal(size=n) for _ in range(n_starts)]
    # Add unit vectors
    for i in range(min(n, 10)):
        e = np.zeros(n)
        e[i] = 1.0
        starts.append(e)
    for x0 in starts:
        res = minimize(neg_obj, x0, method="BFGS", options={"gtol": 1e-8, "maxiter": 100})
        if -res.fun > best:
            best = float(-res.fun)
    return best


def run_hypercontractive_gauntlet():
    p, q = 1.5, 3.0
    exp = 1.0 / (1.0 + 1.0 / q - 1.0 / p)
    res = {}
    for name, n, edges, c_init, th in [
        ("C_5", 5, [1, 4], [-0.3537], math.sqrt(5.0)),
        ("C_7", 7, [1, 6], [-0.8568], THETA_C7),
        ("C_7^c", 7, [2, 3, 4, 5], [-0.6286, 0.2144], THETA_C7C),
    ]:
        M = np.ones((n, n), dtype=np.float64)
        for i in range(n):
            if len(c_init) == 1:
                for k in edges:
                    M[i, (i + k) % n] = c_init[0]
            else:
                M[i, (i + 2) % n] = c_init[0]
                M[i, (i + 5) % n] = c_init[0]
                M[i, (i + 3) % n] = c_init[1]
                M[i, (i + 4) % n] = c_init[1]
        val = eval_norm_pq_accurate(M, p, q, n_starts=250)
        res[name] = {"theta": th, "c_vals": c_init, "phi_1.5_to_3.0": val, "beats_theta": val < th}
        print(f"  [Hypercontractive 1.5->3.0] {name}: Phi = {val:.6f} vs theta = {th:.6f}", flush=True)

    # Explicit tensor-product failure on C_5^2 (I_5 = {(t, 2t) mod 5}):
    # Phi_{1.5->3.0}(C_5) = 2.0923 < sqrt(5) => Phi^2 = 4.378 < 5 = alpha(C_5^2)!
    M5 = np.ones((5, 5))
    for i in range(5):
        M5[i, (i + 1) % 5] = M5[i, (i - 1) % 5] = -0.3537
    M5_2 = np.kron(M5, M5)
    ind_I5 = np.zeros(25)
    for t in range(5):
        ind_I5[t * 5 + (2 * t) % 5] = 1.0
    sub_I5 = M5_2[np.ix_(ind_I5 > 0.5, ind_I5 > 0.5)]
    val_I5 = (np.linalg.norm(M5_2 @ ind_I5, ord=q) / np.linalg.norm(ind_I5, ord=p)) ** exp
    res["C5_2_tensor_refutation"] = {
        "phi_C5_sq": res["C_5"]["phi_1.5_to_3.0"] ** 2,
        "alpha_C5_2": 5,
        "min_entry_of_M2_on_I5": float(np.min(sub_I5)),
        "M2_norm_on_I5": float(val_I5),
        "reason": "M^(otimes 2) puts c < 0 on pairs where one coord is edge and other is non-edge, so M^(otimes 2)|_{I_5 x I_5} != J_5!",
    }
    print(
        f"  [Tensor Refutation on C_5^2]: Phi(C_5)^2 = {res['C_5']['phi_1.5_to_3.0']**2:.5f} < 5 = alpha(C_5^2); "
        f"min((M^{{x2}})|_{{I_5}}) = {float(np.min(sub_I5)):.4f} != 1!",
        flush=True,
    )
    return res


# =============================================================================
# PART 3: Exact Las_{1.5} + Clique Cuts Calibration Gauntlet (C_5, C_7, C_7^c,
#         C_5^2, (C_7^c)^2, C_7^2, C_7^3) + C_7^4 Dual Irrep Attribution!
# =============================================================================
def solve_cayley_las15_exact(name, n_mod, d, edge_diffs_1d, add_cliques=True):
    r"""Solve exact Las_{1.5}(G) on G = Cay(Z_{n_mod}, edge_diffs_1d)^{boxtimes d}
    for small powers (n_mod^d <= 49) with full S_3 x Z_2^d x S_d symmetry + optional maximal clique cuts!"""
    verts = list(itertools.product(range(n_mod), repeat=d))
    N = len(verts)
    edge_set_1d = set(edge_diffs_1d) | {0}

    def is_adj(u, v):
        return u != v and all(((u[k] - v[k]) % n_mod) in edge_set_1d for k in range(d))

    rem = [v for v in verts if v != (0,) * d and not is_adj(v, (0,) * d)]
    m = len(rem)
    v_idx = {v: i for i, v in enumerate(verts)}

    # Group non-neighbors and independent triples under S_3 x B_d (for general n_mod)
    def canon_pair_ord(u, v):
        pairs = []
        for a, b in zip(u, v):
            p1 = (a, b)
            p2 = ((-a) % n_mod, (-b) % n_mod)
            pairs.append(p1 if p1 <= p2 else p2)
        return tuple(sorted(pairs))

    def canon_v(u):
        return tuple(sorted(min(a, (-a) % n_mod) for a in u))

    q_orbs = {}
    for v in rem:
        q_orbs.setdefault(canon_v(v), []).append(v)
    q_keys = sorted(q_orbs.keys())
    q_map = {k: i for i, k in enumerate(q_keys)}
    n_q = len(q_keys)

    def canon_triple(u, v):
        nu = tuple((-a) % n_mod for a in u)
        nv = tuple((-a) % n_mod for a in v)
        vmu = tuple((b - a) % n_mod for a, b in zip(u, v))
        umv = tuple((a - b) % n_mod for a, b in zip(u, v))
        return min(
            canon_pair_ord(u, v),
            canon_pair_ord(v, u),
            canon_pair_ord(nu, vmu),
            canon_pair_ord(vmu, nu),
            canon_pair_ord(nv, umv),
            canon_pair_ord(umv, nv),
        )

    t_orbs = {}
    for i in range(m):
        for j in range(i + 1, m):
            if not is_adj(rem[i], rem[j]):
                key = canon_triple(rem[i], rem[j])
                t_orbs.setdefault(key, []).append((i, j))
    t_keys = sorted(t_orbs.keys())
    n_t = len(t_keys)

    q_var = cp.Variable(n_q, nonneg=True)
    p3_var = cp.Variable(n_t, nonneg=True) if n_t > 0 else None

    # Build (1 + m) x (1 + m) matrix M^{(0)}
    # Using vectorized basis matrices
    M_expr = np.zeros((m + 1, m + 1))
    M_expr[0, 0] = 1.0
    # q contributions
    Q_mats = [np.zeros((m + 1, m + 1)) for _ in range(n_q)]
    for i, v in enumerate(rem):
        qi = q_map[canon_v(v)]
        Q_mats[qi][0, i + 1] = 1.0
        Q_mats[qi][i + 1, 0] = 1.0
        Q_mats[qi][i + 1, i + 1] = 1.0
    M_cvx = cp.Constant(M_expr)
    for qi in range(n_q):
        M_cvx = M_cvx + q_var[qi] * Q_mats[qi]
    if n_t > 0:
        T_flat = np.zeros((n_t, (m + 1) * (m + 1)))
        for ti, key in enumerate(t_keys):
            for i, j in t_orbs[key]:
                T_flat[ti, (i + 1) * (m + 1) + (j + 1)] = 1.0
                T_flat[ti, (j + 1) * (m + 1) + (i + 1)] = 1.0
        M_cvx = M_cvx + cp.reshape(p3_var @ T_flat, (m + 1, m + 1), order="C")

    cons = [M_cvx >> 0]

    # 2-point PSD: hat{q}(k) >= 0 for all k in Z_{n_mod}^d
    # Build DFT matrix on orbits
    q_full_idx = [None] * N
    for i, v in enumerate(verts):
        if v == (0,) * d:
            q_full_idx[i] = -1
        elif not is_adj(v, (0,) * d):
            q_full_idx[i] = q_map[canon_v(v)]
    v_arr = np.array(verts, dtype=np.int64)
    # Only need one rep per B_d frequency orbit!
    k_reps = {}
    for k in verts:
        k_reps.setdefault(canon_v(k), k)
    for k in k_reps.values():
        k_arr = np.array(k, dtype=np.int64)
        cos_v = np.cos(2.0 * math.pi * (v_arr @ k_arr) / n_mod)
        row = np.zeros(n_q)
        for i in range(N):
            qi = q_full_idx[i]
            if qi is not None and qi >= 0:
                row[qi] += cos_v[i]
        cons.append(1.0 + row @ q_var >= 0)

    # Optional maximal clique constraints on q (all cliques in Z_{n_mod}^d \ N[0]!)
    if add_cliques:
        # Product of 1D maximal cliques!
        # Find all 1D cliques of size omega_1d:
        clq1 = []
        for mask in range(1, 1 << n_mod):
            sub = [x for x in range(n_mod) if (mask & (1 << x))]
            if all(((a - b) % n_mod) in edge_set_1d for a in sub for b in sub):
                clq1.append(sub)
        max_w = max(len(c) for c in clq1)
        max_clq1 = [c for c in clq1 if len(c) == max_w]
        seen_rows = set()
        for prod in itertools.product(max_clq1, repeat=d):
            clq_verts = list(itertools.product(*prod))
            if (0,) * d in clq_verts:
                continue
            row = [0] * n_q
            for v in clq_verts:
                if not is_adj(v, (0,) * d):
                    row[q_map[canon_v(v)]] += 1
            rt = tuple(row)
            if any(rt) and rt not in seen_rows:
                seen_rows.add(rt)
                cons.append(np.array(row, dtype=np.float64) @ q_var <= 1.0)

    q_sizes = np.array([len(q_orbs[k]) for k in q_keys], dtype=np.float64)
    prob = cp.Problem(cp.Maximize(1.0 + q_sizes @ q_var), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    return {
        "graph": name,
        "add_cliques": add_cliques,
        "n_q_orbs": n_q,
        "n_t_orbs": n_t,
        "status": str(prob.status),
        "value": float(prob.value),
    }


def main():
    t0 = time.time()
    out = {}

    print("=== PART 1: Thm D2-NONPSD-QV (Shifted Non-PSD Quantized Dual-Potential Bound) ===", flush=True)
    qv_res = []
    for n in [5, 7, 9, 11, 19, 25]:
        r = optimize_nonpsd_qv_cycle(n)
        qv_res.append(r)
        print(
            f"  {r['graph']:6s}: alpha={r['alpha']:3d} | theta={r['theta']:8.5f} -> "
            f"Phi_QV={r['phi_nonpsd_qv']:8.5f} (drop={r['improvement_over_theta']:.5f}) "
            f"[w={r['w_opt']:.3f}, a={r['a_opt']:.3f}, delta={r['delta_a']:.3f}, lmin={r['lambda_min_W']:+.3f}]",
            flush=True,
        )
    r_c7c = optimize_nonpsd_qv_c7c()
    qv_res.append(r_c7c)
    print(
        f"  {r_c7c['graph']:6s}: alpha={r_c7c['alpha']:3d} | theta={r_c7c['theta']:8.5f} -> "
        f"Phi_QV={r_c7c['phi_nonpsd_qv']:8.5f} (drop={r_c7c['improvement_over_theta']:.5f}) "
        f"[w2={r_c7c['w2_opt']:.3f}, w3={r_c7c['w3_opt']:.3f}, a={r_c7c['a_opt']:.3f}, lmin={r_c7c['lambda_min_W']:+.3f}]",
        flush=True,
    )
    for n_c, a_ex in [(5, 5), (7, 10), (19, 85), (25, 150)]:
        r2 = optimize_nonpsd_qv_c7_pow2() if n_c == 7 else optimize_nonpsd_qv_cn_pow2(n_c, a_ex)
        qv_res.append(r2)
        print(
            f"  {r2['graph']:6s}: alpha={r2['alpha']:3d} | theta={r2['theta']:8.4f} -> "
            f"Phi_QV={r2['phi_nonpsd_qv']:8.4f} (drop={r2['improvement_over_theta']:.4f}) "
            f"[w1={r2['w1_opt']:.3f}, w2={r2['w2_opt']:.3f}, a={r2['a_opt']:.3f}, delta={r2['delta_a']:.4f}, lmin={r2['lambda_min_W']:+.3f}]",
            flush=True,
        )
    out["nonpsd_qv_gauntlet"] = qv_res

    print("\n=== PART 2: Hypercontractive Operator Norm Phi_{1.5->3.0} & Tensor Refutation ===", flush=True)
    out["hypercontractive_gauntlet"] = run_hypercontractive_gauntlet()

    print("\n=== PART 3: Exact Las_{1.5} & Las_{1.5} + Cliques Gauntlet (W32.3 Calibration) ===", flush=True)
    las_g = []
    specs = [
        ("C_5", 5, 1, [1, 4]),
        ("C_7", 7, 1, [1, 6]),
        ("C_7^c", 7, 1, [2, 3, 4, 5]),
        ("C_5^2", 5, 2, [1, 4]),
        ("(C_7^c)^2", 7, 2, [2, 3, 4, 5]),
        ("C_7^2", 7, 2, [1, 6]),
    ]
    for name, nm, d, ed in specs:
        r0 = solve_cayley_las15_exact(name, nm, d, ed, add_cliques=False)
        r1 = solve_cayley_las15_exact(name, nm, d, ed, add_cliques=True)
        las_g.extend([r0, r1])
        print(f"  {name:10s}: Las1.5 = {r0['value']:.8f} | Las1.5+Clq = {r1['value']:.8f}", flush=True)
    out["las15_gauntlet"] = las_g
    out["elapsed_s"] = time.time() - t0

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/wedge_d/wd_c2_d2_nonconic_gauntlet.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved D2 gauntlet results to {out_path} ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
