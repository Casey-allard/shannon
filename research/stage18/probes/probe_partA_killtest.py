"""Stage 18 Mind 3 (Part A Kill-Test):
1. Deep quotient scan for rho_+(C_7^d) at d=4,5,6,7,8 (raw + axis cut).
2. Properly normalized perturbation-stability tests (sum f = theta^d, 0<=f<=1, Delta_Lov<=0.05
   and |L^(1) f - 1| <= 0.05) on d=2,3,4.
3. Exact check of E_{u_1}(f) and 2*sum(f^3) on high-rho_+ P_+ solutions & Projected Bernoulli.
"""
import math
import time
import numpy as np
from scipy.optimize import linprog, minimize

t0 = time.time()
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
U1 = 1.0 / T1
W1 = T1 - 1.0
W2 = 1.0 / (T1 + 1.0)
W1_LOV = np.array([1.0, W1, W2, 0.0, 0.0, W2, W1])
L1_EIG = np.array([1.0 + 2.0 * U1 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
rng = np.random.default_rng(2026)

# ============================================================================
# 1. TRANSLATION-SUBGROUP QUOTIENT SCAN FOR rho_+(C_7^d), d = 4, 5, 6, 7, 8
#    A quotient of Z_7^d of size 7^k is defined by parity matrix P in F_7^{k x d}.
#    f(x) = g(P x mod 7) satisfies L^(1) f == 1 iff:
#      sum_y g(y) = theta^d / 7^{d-k}   AND   g_hat(u) = 0 for all u != 0 with u P in S_0.
#    Axis cut f_hat(+-3 e_j) = 0 adds g_hat(u) = 0 whenever u P = +-3 e_j!
# ============================================================================
print("=== 1. TRANSLATION-SUBGROUP QUOTIENT SCAN FOR rho_+(C_7^d), d = 4..8 ===")

def eval_quotient_P(P_mat, d, k, axis_cut=False, n_restarts=10):
    N_q = 7 ** k
    coords = np.indices((7,) * k).reshape(k, N_q)
    # Enumerate u in Z_7^k \ {0}
    U = np.indices((7,) * k).reshape(k, N_q).T  # (N_q, k)
    XI = (U @ P_mat) % 7  # (N_q, d)
    # Check which u != 0 map into S_0 = {0,1,2,5,6}^d
    in_S0 = np.all((XI <= 2) | (XI >= 5), axis=1)
    in_S0[0] = False
    if axis_cut:
        # Also kill u where XI has one entry in {3,4} and rest 0
        is_34 = (XI == 3) | (XI == 4)
        is_0 = (XI == 0)
        is_ax = (np.sum(is_34, axis=1) == 1) & (np.sum(is_0, axis=1) == d - 1)
        zero_mask = in_S0 | is_ax
    else:
        zero_mask = in_S0

    zero_idx = np.where(zero_mask)[0]
    # Deduplicate conjugate pairs u and -u mod 7
    rows = [np.ones(N_q)]
    rhs = [(THETA ** d) / (7 ** (d - k))]
    seen = set()
    for idx in zero_idx:
        u = tuple(int(v) for v in U[idx])
        neg_u = tuple((-v) % 7 for v in u)
        key = min(u, neg_u)
        if key in seen:
            continue
        seen.add(key)
        ang = 2.0 * math.pi * (np.array(u) @ coords) / 7.0
        rows.append(np.cos(ang))
        rows.append(np.sin(ang))
        rhs.extend([0.0, 0.0])
    A_q = np.vstack(rows)
    b_q = np.array(rhs)

    best_rho = -1.0
    best_g = None
    for r_i in range(n_restarts):
        if r_i == 0:
            # Sparse delta-like objective trying to concentrate mass on few points
            c0 = np.zeros(N_q)
            n_pick = max(1, int(round(rhs[0])))
            c0[rng.choice(N_q, size=min(n_pick, N_q), replace=False)] = -1.0
        else:
            c0 = -rng.normal(0.0, 1.0, N_q)
        res = linprog(c0, A_eq=A_q, b_eq=b_q, bounds=(0.0, 1.0), method="highs")
        if not res.success:
            continue
        g = res.x
        for _ in range(15):
            res2 = linprog(-g, A_eq=A_q, b_eq=b_q, bounds=(0.0, 1.0), method="highs")
            if not res2.success or np.linalg.norm(res2.x - g) < 1e-9:
                g = res2.x if res2.success else g
                break
            g = res2.x
        rho = (7 ** (d - k)) * float(np.sum(g * g)) / (THETA ** d)
        if rho > best_rho:
            best_rho = rho
            best_g = g.copy()
    return best_rho, len(zero_idx), best_g

def sample_good_P(d, k, n_cand=800):
    """Fast vectorized search for P in F_7^{k x d} with MINIMUM |rowspace(P) cap (S_0 \ 0)|."""
    N_q = 7 ** k
    U = np.indices((7,) * k).reshape(k, N_q).T[1:]  # (N_q - 1, k)
    best_list = []
    for _ in range(n_cand):
        P = rng.integers(0, 7, size=(k, d))
        # Ensure first k cols or general full rank (quick check: no duplicate 0 rows in U@P)
        XI = (U @ P) % 7
        if np.any(np.all(XI == 0, axis=1)):
            continue
        cnt_s0 = int(np.sum(np.all((XI <= 2) | (XI >= 5), axis=1)))
        best_list.append((cnt_s0, P))
    best_list.sort(key=lambda x: x[0])
    return best_list

# Test d=4 (k=2 and k=3!), d=5 (k=2, 3), d=6 (k=2, 3), d=7 (k=3), d=8 (k=3)
configs = [
    (4, 2, 1500, 15, 12),
    (4, 3, 300, 5, 5),
    (5, 2, 1500, 15, 12),
    (5, 3, 300, 6, 5),
    (6, 2, 1500, 15, 12),
    (6, 3, 300, 6, 5),
    (7, 3, 300, 6, 5),
    (8, 3, 300, 6, 5),
]

best_d4_info = None
for d, k, n_cand, n_eval, n_rest in configs:
    cands = sample_good_P(d, k, n_cand=n_cand)
    min_s0 = cands[0][0]
    for ax in (False, True):
        if d >= 6 and ax:
            continue
        best_r = -1.0
        best_meta = None
        for cnt_s0, P in cands[:n_eval]:
            r, nz, g = eval_quotient_P(P, d, k, axis_cut=ax, n_restarts=n_rest)
            if r > best_r:
                best_r = r
                best_meta = (cnt_s0, nz, P, g)
        tag = "AXIS" if ax else "RAW "
        print(f"  d={d}, k={k} (7^k={7**k:3d}, S_q={THETA**d/7**(d-k):6.3f}) [{tag}] "
              f"min|S0|={min_s0:3d} -> max rho_+ = {best_r:.8f}, rho^(1/d) = {best_r**(1.0/d):.8f} "
              f"(|zero|={best_meta[1]})")
        if d == 4 and not ax and (best_d4_info is None or best_r > best_d4_info[0]):
            best_d4_info = (best_r, k, best_meta[2], best_meta[3])

# Verify our best d=4 quotient directly on the FULL 2401-vertex torus C_7^4!
if best_d4_info is not None:
    r4, k4, P4, g4 = best_d4_info
    coords4 = np.indices((7, 7, 7, 7)).reshape(4, 2401)
    idx_q = (P4 @ coords4) % 7  # (k4, 2401)
    # Convert k4-tuple in Z_7^k4 to flat index
    flat_q = np.zeros(2401, dtype=int)
    for j in range(k4):
        flat_q = flat_q * 7 + idx_q[j]
    f4 = g4[flat_q].reshape((7, 7, 7, 7))
    L_mult4 = np.array(1.0)
    for _ in range(4):
        L_mult4 = np.multiply.outer(L_mult4, L1_EIG)
    Lf4 = np.fft.ifftn(np.fft.fftn(f4) * L_mult4).real
    err_L4 = float(np.max(np.abs(Lf4 - 1.0)))
    min_f4 = float(np.min(f4))
    rho4_exact = float(np.sum(f4 * f4)) / (THETA ** 4)
    # Also compute exact E_{u_1}(f4) and 2*sum(f4^3)!
    f4_sq = f4 * f4
    Lf4_sq = np.fft.ifftn(np.fft.fftn(f4_sq) * L_mult4).real
    E_u1_f4 = float(np.sum((f4_sq - f4) ** 2) + np.sum(f4_sq * (Lf4_sq - f4_sq)))
    M_f4 = float(np.sum(f4_sq))
    cub_f4 = 2.0 * float(np.sum(f4 ** 3))
    print(f"\n  [EXACT FULL-TORUS VERIFICATION of best C_7^4 P_+ witness (k={k4})]:")
    print(f"    P4 = {P4.tolist()}")
    print(f"    rho_+(C_7^4) = {rho4_exact:.10f}, rho_+^(1/4) = {rho4_exact**0.25:.10f}")
    print(f"    max|L^(1)f - 1| = {err_L4:.3e}, min(f) = {min_f4:.3e}, sum(f)/th^4 = {f4.sum()/THETA**4:.10f}")
    print(f"    M = ||f||_2^2 = {M_f4:.4f}, E_u1(f)/M = {E_u1_f4/M_f4:.6f}, 2*sum(f^3)/M = {cub_f4/M_f4:.6f}")


# ============================================================================
# 2. PROPERLY NORMALIZED PERTURBATION-STABILITY TESTS (d = 2, 3, 4)
#    (A) sum(f) = theta^d, 0 <= f <= 1, Delta_Lov(f) <= 0.05 (maximize ||f||_2^2/theta^d)
#    (B) f >= 0, |L^(1) f - 1| <= 0.05 (exact HiGHS LP Frank-Wolfe!)
#    (C) Pareto frontier: for sum(f) = theta^d, 0 <= f <= 1, Delta_Lov(f) <= delta,
#        what is MIN Q_Lov(f) = <f, (L^(1)-I)f> / ||f||_2^2?
# ============================================================================
print("\n=== 2. NORMALIZED PERTURBATION-STABILITY TESTS (d = 2, 3, 4) ===")

print("  (A) Constraint: 0 <= f <= 1, sum(f) = theta^d, Delta_Lov(f) <= delta -> max ||f||_2^2/theta^d")
for d in (2, 3, 4):
    shape = (7,) * d
    N = 7 ** d
    Md = THETA ** d
    W_mult = np.array(1.0)
    L_mult = np.array(1.0)
    for _ in range(d):
        W_mult = np.multiply.outer(W_mult, W1_LOV)
        L_mult = np.multiply.outer(L_mult, L1_EIG)
    W_s0 = W_mult.copy()
    W_s0[(0,) * d] = 0.0

    for delta_t in (0.0, 0.01, 0.05, 0.10):
        best_r = -1.0
        best_info = None
        for trial in range(4 if d <= 3 else 2):
            # Start from sparse 0-1 vector of exact sum ~ theta^d
            f_cur = np.zeros(N)
            idx_pick = rng.choice(N, size=int(round(Md)), replace=False)
            f_cur[idx_pick] = 1.0
            for pen_s, pen_d in [(50.0, 50.0), (500.0, 500.0), (5000.0, 5000.0), (50000.0, 50000.0)]:
                def obj_norm(ff):
                    f = ff.reshape(shape)
                    S1 = float(np.sum(f))
                    fhat = np.fft.fftn(f)
                    num = float(np.sum(W_s0 * (np.abs(fhat) ** 2)))
                    dl = num / (Md * Md)  # since S1 -> Md
                    val = -float(np.sum(f * f)) / Md
                    g = -2.0 * f / Md
                    # Enforce S1 == Md
                    ds = (S1 - Md) / Md
                    val += pen_s * ds * ds
                    g = g + (2.0 * pen_s * ds / Md)
                    # Enforce dl <= delta_t
                    if dl > delta_t:
                        vd = dl - delta_t
                        val += pen_d * vd * vd
                        g_num = 2.0 * N * np.fft.ifftn(W_s0 * fhat).real
                        g = g + (2.0 * pen_d * vd / (Md * Md)) * g_num
                    return val, g.ravel()
                res = minimize(obj_norm, f_cur, jac=True, method="L-BFGS-B",
                               bounds=[(0.0, 1.0)] * N, options={"maxiter": 250})
                f_cur = res.x
            f = f_cur.reshape(shape)
            S1 = float(np.sum(f))
            S2 = float(np.sum(f * f))
            fhat = np.fft.fftn(f)
            dl_exact = float(np.sum(W_s0 * (np.abs(fhat) ** 2))) / (S1 * S1)
            Lf = np.fft.ifftn(fhat * L_mult).real
            qlov = float(np.sum(f * Lf) - S2) / S2
            if abs(S1 / Md - 1.0) < 1e-3 and dl_exact <= delta_t + 5e-4 and S2 / Md > best_r:
                best_r = S2 / Md
                best_info = (dl_exact, qlov, S1 / Md, float(np.max(np.abs(Lf - 1.0))))
        if best_info is not None:
            dl_e, ql, s1r, linf = best_info
            print(f"    d={d}, delta={delta_t:.2f}: max ||f||_2^2/th^d = {best_r:.6f} (root={best_r**(1/d):.6f}), "
                  f"Delta_Lov={dl_e:.5f}, Q_Lov={ql:.5f}, max|Lf-1|={linf:.3f}")

print("\n  (B) Constraint: 0 <= f <= 1, L^(1) f in [1-eps, 1+eps] (eps = 0.05) -> Exact LP Frank-Wolfe:")
for d in (2, 3):
    N = 7 ** d
    Md = THETA ** d
    coords = np.indices((7,) * d).reshape(d, N).T
    cd = np.minimum(np.abs(coords[:, None, :] - coords[None, :, :]), 7 - np.abs(coords[:, None, :] - coords[None, :, :]))
    L1 = np.where(np.max(cd, axis=2) <= 1, U1 ** np.sum(cd, axis=2), 0.0)
    # Inequality constraints: L1 f <= 1 + eps, -L1 f <= -(1 - eps)
    eps = 0.05
    A_ub = np.vstack([L1, -L1])
    b_ub = np.concatenate([np.full(N, 1.0 + eps), np.full(N, -(1.0 - eps))])
    best_r = 0.0
    best_info = None
    for r_i in range(15 if d == 2 else 5):
        c0 = -rng.normal(0.0, 1.0, N)
        res = linprog(c0, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
        if not res.success:
            continue
        f = res.x
        for _ in range(15):
            res2 = linprog(-f, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
            if not res2.success or np.linalg.norm(res2.x - f) < 1e-8:
                f = res2.x if res2.success else f
                break
            f = res2.x
        S1 = float(np.sum(f))
        S2 = float(np.sum(f * f))
        Lf = L1 @ f
        qlov = float(np.dot(f, Lf) - S2) / S2
        fhat = np.fft.fftn(f.reshape((7,) * d))
        W_mult = np.array(1.0)
        for _ in range(d):
            W_mult = np.multiply.outer(W_mult, W1_LOV)
        W_mult[(0,) * d] = 0.0
        dl = float(np.sum(W_mult * (np.abs(fhat) ** 2))) / (S1 * S1)
        if S2 / Md > best_r:
            best_r = S2 / Md
            best_info = (dl, qlov, S1 / Md)
    print(f"    d={d}, |L1 f - 1| <= 0.05: max ||f||_2^2/th^d = {best_r:.6f} (root={best_r**(1/d):.6f}), "
          f"Delta_Lov={best_info[0]:.6f}, Q_Lov={best_info[1]:.6f}, sum(f)/th^d={best_info[2]:.6f}")

print(f"\nDone in {time.time() - t0:.2f}s")
