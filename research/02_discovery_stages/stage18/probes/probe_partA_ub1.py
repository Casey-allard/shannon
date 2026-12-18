"""Stage 18 Mind 3 (Part A): Exact/Symmetry-Reduced rho_+(C_7^d) (d=1..6),
Full-Space d=2,3,4 LP Ascent (Raw + Axis Cut), and Perturbation-Stability Tests.
"""
import math
import time
import numpy as np
from scipy import sparse
from scipy.optimize import linprog, minimize

t0 = time.time()
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
U1 = 1.0 / T1
W1 = T1 - 1.0
W2 = 1.0 / (T1 + 1.0)
W1_LOV = np.array([1.0, W1, W2, 0.0, 0.0, W2, W1])
L1_EIG = np.array([1.0 + 2.0 * U1 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])

print(f"Constants: theta(C_7)={THETA:.10f}, u1={U1:.10f}, rho_+(C_7^1)_exact={(1+2*W1**2+2*W2**2)/THETA:.10f}")


# ============================================================================
# 1. SYMMETRY-REDUCED (Z_2^d x S_d, stabilizer of 0) rho_+^{sym}(C_7^d), d=1..6
# ============================================================================
print("\n=== 1. ORIGIN-SYMMETRIC SLICE (Z_2^d x S_d) rho_+^{sym}(C_7^d), d=1..6 (Raw & Axis Cut) ===")

def gen_sorted_tuples(d, max_val):
    if d == 0:
        return [()]
    res = []
    def rec(rem, start, cur):
        if rem == 0:
            res.append(tuple(cur))
            return
        for v in range(start, max_val + 1):
            cur.append(v)
            rec(rem - 1, v, cur)
            cur.pop()
    rec(d, 0, [])
    return res

def orbit_mult(tup):
    # Orbit size of tup in {0,1,2,3}^d under Z_2^d (sign flips on nonzero) x S_d
    d = len(tup)
    # number of distinct permutations * 2^{number of nonzero entries}
    from collections import Counter
    cnt = Counter(tup)
    num = math.factorial(d)
    for c in cnt.values():
        num //= math.factorial(c)
    nz = sum(1 for v in tup if v != 0)
    return num * (2 ** nz)

# 1D cosine matrix C[k, x] = cos(2 pi k x / 7) for k,x in {0,1,2,3}
COS7 = np.array([[math.cos(2.0 * math.pi * k * x / 7.0) for x in range(4)] for k in range(4)])

def sym_fourier_coeff(xi_tup, x_tup):
    # Average over perms of x_tup of prod_j cos(2 pi xi_j x_{pi(j)} / 7) * orbit_mult(x_tup)
    # Wait: sum_{y in orbit(x_tup)} exp(2 pi i xi . y / 7)
    # = (orbit_mult(x_tup) / d!) * sum_{pi in S_d} prod_j cos(2 pi xi_j x_{pi(j)} / 7)
    # More efficiently: sum over distinct permutations of x_tup, times 2^{nz(x_tup)}!
    from itertools import permutations
    d = len(x_tup)
    nz = sum(1 for v in x_tup if v != 0)
    # Count distinct permutations
    seen = set(permutations(x_tup))
    tot = 0.0
    for p in seen:
        prod = 1.0
        for j in range(d):
            prod *= COS7[xi_tup[j], p[j]]
        tot += prod
    return tot * (2 ** nz)

rng = np.random.default_rng(18)

for d in range(1, 7):
    x_orbs = gen_sorted_tuples(d, 3)
    xi_orbs = gen_sorted_tuples(d, 2)  # S_0 orbits: all entries in {0,1,2}
    n_var = len(x_orbs)
    n_eq = len(xi_orbs)
    mults = np.array([orbit_mult(x) for x in x_orbs], dtype=float)

    A_eq = np.zeros((n_eq, n_var))
    for i, xi in enumerate(xi_orbs):
        for j, xo in enumerate(x_orbs):
            A_eq[i, j] = sym_fourier_coeff(xi, xo)
    b_eq = np.zeros(n_eq)
    b_eq[0] = THETA ** d  # DC mode xi = (0,...,0)

    # Axis mode xi = (0,...,0,3)
    axis_xi = (0,) * (d - 1) + (3,)
    axis_row = np.array([sym_fourier_coeff(axis_xi, xo) for xo in x_orbs])[None, :]

    for label, A_use, b_use in [
        ("RAW", A_eq, b_eq),
        ("AXIS_CUT", np.vstack([A_eq, axis_row]), np.append(b_eq, 0.0)),
    ]:
        best_rho = -1.0
        n_restarts = 60 if d <= 4 else 30
        for r in range(n_restarts):
            c_init = -rng.normal(0.0, 1.0, n_var) if r > 0 else -mults
            res = linprog(c_init, A_eq=A_use, b_eq=b_use, bounds=(0.0, 1.0), method="highs")
            if not res.success:
                continue
            f = res.x
            for _ in range(30):
                res2 = linprog(-(mults * f), A_eq=A_use, b_eq=b_use, bounds=(0.0, 1.0), method="highs")
                if not res2.success:
                    break
                if np.linalg.norm(res2.x - f) < 1e-10:
                    f = res2.x
                    break
                f = res2.x
            rho = float(np.sum(mults * (f ** 2))) / (THETA ** d)
            if rho > best_rho:
                best_rho = rho
        if best_rho > 0:
            print(f"  d={d} [{label:8s}] (vars={n_var:2d}, eqs={len(b_use):2d}): "
                  f"rho_+^sym = {best_rho:.8f}, rho^(1/d) = {best_rho**(1.0/d):.8f}")
        else:
            print(f"  d={d} [{label:8s}] (vars={n_var:2d}, eqs={len(b_use):2d}): INFEASIBLE")


# ============================================================================
# 2. FULL-SPACE (UNRESTRICTED) EXACT LP ASCENT ON C_7^2, C_7^3, C_7^4
# ============================================================================
print("\n=== 2. FULL-SPACE UNRESTRICTED P_+(C_7^d), d=2, 3, 4 (Exact Sparse HiGHS LP, Raw & Axis Cut) ===")

def build_sparse_L1_basis(d):
    """Build exact full-rank 5^d x 7^d sparse submatrix of L^(1) on rows {0,1,2,3,4}^d."""
    # 1D 5x7 matrix for L_1^(1)
    L1_1d = np.zeros((5, 7))
    for i in range(5):
        L1_1d[i, i] = 1.0
        L1_1d[i, (i - 1) % 7] = U1
        L1_1d[i, (i + 1) % 7] = U1
    M = sparse.csr_matrix(L1_1d)
    A = M
    for _ in range(d - 1):
        A = sparse.kron(A, M, format="csr")
    return A

def build_axis_cut_rows(d):
    """Build 2d rows enforcing Re/Im f_hat(3 e_k) = 0."""
    N = 7 ** d
    coords = np.indices((7,) * d).reshape(d, N)
    rows = []
    for k in range(d):
        ang = 2.0 * math.pi * 3.0 * coords[k] / 7.0
        rows.append(np.cos(ang))
        rows.append(np.sin(ang))
    return sparse.csr_matrix(np.vstack(rows))

def verify_P_plus(f_flat, d, check_axis=False):
    f = f_flat.reshape((7,) * d)
    L_mult = np.array(1.0)
    for _ in range(d):
        L_mult = np.multiply.outer(L_mult, L1_EIG)
    Lf = np.fft.ifftn(np.fft.fftn(f) * L_mult).real
    err_L = float(np.max(np.abs(Lf - 1.0)))
    min_f = float(np.min(f))
    rho = float(np.sum(f * f)) / (THETA ** d)
    ax_max = 0.0
    if check_axis:
        fhat = np.fft.fftn(f)
        for k in range(d):
            idx = [0] * d
            idx[k] = 3
            ax_max = max(ax_max, abs(fhat[tuple(idx)]))
    return rho, err_L, min_f, ax_max

# Helper: build known real independent sets for warm starts
def get_c7_2_is():
    S = np.zeros((7, 7))
    for p in [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]:
        S[p] = 1.0
    return S.ravel()

def get_c7_3_is():
    # Fast greedy+swap to get a 33-set
    V = np.indices((7, 7, 7)).reshape(3, -1).T
    diff = np.minimum(np.abs(V[:, None, :] - V[None, :, :]), 7 - np.abs(V[:, None, :] - V[None, :, :]))
    adj = (np.max(diff, axis=2) <= 1); np.fill_diagonal(adj, False)
    nbrs = [np.where(adj[i])[0] for i in range(343)]
    r_ = np.random.default_rng(42)
    for _ in range(30):
        in_s = np.zeros(343, dtype=bool); deg = np.zeros(343, dtype=int)
        for v in r_.permutation(343):
            if deg[v] == 0: in_s[v] = True; deg[nbrs[v]] += 1
        for _ in range(4000):
            free = np.where((~in_s) & (deg == 0))[0]
            if len(free) > 0: v = r_.choice(free); in_s[v] = True; deg[nbrs[v]] += 1; continue
            one = np.where((~in_s) & (deg == 1))[0]
            if len(one) == 0: break
            v = r_.choice(one); u = [x for x in nbrs[v] if in_s[x]][0]
            in_s[u] = False; deg[nbrs[u]] -= 1; in_s[v] = True; deg[nbrs[v]] += 1
            while True:
                free = np.where((~in_s) & (deg == 0))[0]
                if len(free) == 0: break
                w = r_.choice(free); in_s[w] = True; deg[nbrs[w]] += 1
            if np.sum(in_s) == 33:
                return in_s.astype(float)
    return in_s.astype(float)

S2_real = get_c7_2_is()
S3_real = get_c7_3_is()
best_full_sols = {}

for d, n_starts in [(2, 80), (3, 25), (4, 6)]:
    t_d = time.time()
    A_base = build_sparse_L1_basis(d)
    b_base = np.ones(A_base.shape[0])
    A_ax = build_axis_cut_rows(d)
    N = 7 ** d

    # Warm-start directions
    warm_dirs = []
    if d == 2:
        warm_dirs.append(S2_real)
    elif d == 3:
        warm_dirs.append(S3_real)
        # tensor product of f_lov1 and best_full_sols[2]
        f_lov1 = np.array([1.0, 0.0, W1, W2, W2, W1, 0.0])
        warm_dirs.append(np.kron(best_full_sols[(2, "RAW")], f_lov1))
    elif d == 4:
        warm_dirs.append(np.kron(S2_real, S2_real))
        warm_dirs.append(np.kron(best_full_sols[(2, "RAW")], best_full_sols[(2, "RAW")]))
        f_lov1 = np.array([1.0, 0.0, W1, W2, W2, W1, 0.0])
        warm_dirs.append(np.kron(best_full_sols[(3, "RAW")], f_lov1))

    for label, A_use, b_use in [
        ("RAW", A_base, b_base),
        ("AXIS_CUT", sparse.vstack([A_base, A_ax], format="csr"), np.concatenate([b_base, np.zeros(2 * d)])),
    ]:
        best_rho = -1.0
        best_f = None
        all_rhos = []
        for s_idx in range(len(warm_dirs) + n_starts):
            if s_idx < len(warm_dirs):
                c0 = -warm_dirs[s_idx]
            else:
                # Mix Gaussian & sparse binary seeds
                if s_idx % 2 == 0:
                    c0 = -rng.normal(0.0, 1.0, N)
                else:
                    c0 = -(rng.uniform(0.0, 1.0, N) < ((THETA / 7.0) ** d)).astype(float)
            res = linprog(c0, A_eq=A_use, b_eq=b_use, bounds=(0.0, 1.0), method="highs")
            if not res.success:
                continue
            f = res.x
            max_fw = 25 if d <= 3 else 10
            for _ in range(max_fw):
                res2 = linprog(-f, A_eq=A_use, b_eq=b_use, bounds=(0.0, 1.0), method="highs")
                if not res2.success:
                    break
                if np.linalg.norm(res2.x - f) < 1e-8:
                    f = res2.x
                    break
                f = res2.x
            rho, err_L, min_f, ax_max = verify_P_plus(f, d, check_axis=(label == "AXIS_CUT"))
            all_rhos.append(rho)
            if err_L < 1e-7 and rho > best_rho:
                best_rho = rho
                best_f = f.copy()
        best_full_sols[(d, label)] = best_f
        rho_v, err_L, min_f, ax_max = verify_P_plus(best_f, d, check_axis=(label == "AXIS_CUT"))
        # Compute spectral axis energy P(+-3 e_k) of best_f
        fhat = np.fft.fftn(best_f.reshape((7,) * d))
        P_arr = (np.abs(fhat) ** 2) / ((THETA ** d) ** 2)
        ax_P = [float(P_arr[tuple(3 if j == k else 0 for j in range(d))]) for k in range(d)]
        print(f"  d={d} [{label:8s}] ({len(all_rhos)} runs, {time.time()-t_d:.1f}s): "
              f"max rho_+ = {rho_v:.8f}, rho^(1/d) = {rho_v**(1.0/d):.8f} | "
              f"err_L={err_L:.2e}, max_ax_P={max(ax_P):.5f}, med={np.median(all_rhos):.5f}")


# ============================================================================
# 3. ALSO CHECK LATTICE / TRANSLATION-SUBGROUP QUOTIENTS OF C_7^4 (H-periodic)
# ============================================================================
print("\n=== 3. TRANSLATION-SUBGROUP QUOTIENTS IN C_7^4 (size 49 & 343) ===")
# Check subgroup H of order 7 in Z_7^4: H = <(1, a, b, c)> -> quotient size 343!
# Even faster: H of order 49 (2 generators) -> quotient size 49!
# Scan 30 random 2D subspaces H <= F_7^4 -> quotient has 49 points, LP takes 1ms!
best_q4 = 0.0
best_q4_info = None
for trial in range(40):
    # Pick random 2x4 full-rank parity matrix P defining quotient map x -> P x mod 7 in Z_7^2
    while True:
        P_mat = rng.integers(0, 7, size=(2, 4))
        # Check full rank mod 7
        has_full = False
        for c1 in range(4):
            for c2 in range(c1 + 1, 4):
                det = (P_mat[0, c1] * P_mat[1, c2] - P_mat[0, c2] * P_mat[1, c1]) % 7
                if det != 0:
                    has_full = True
        if has_full:
            break
    # H^perp = rowspace(P_mat) of size 49.
    # For each xi = u P_mat mod 7 (u in Z_7^2), if xi in S_0 \ {0}, then g_hat(u) = 0!
    zero_u = []
    for u0 in range(7):
        for u1 in range(7):
            if u0 == 0 and u1 == 0:
                continue
            xi = (u0 * P_mat[0] + u1 * P_mat[1]) % 7
            if all(min(int(c), 7 - int(c)) <= 2 for c in xi):
                zero_u.append((u0, u1))
    # Build linear constraints on g in R^{49}: sum g = theta^4 / 49, g_hat(u) = 0 for u in zero_u
    coords2 = np.indices((7, 7)).reshape(2, 49)
    rows = [np.ones(49)]
    rhs = [THETA ** 4 / 49.0]
    seen_pairs = set()
    for (u0, u1) in zero_u:
        pair = min((u0, u1), ((-u0) % 7, (-u1) % 7))
        if pair in seen_pairs:
            continue
        seen_pairs.add(pair)
        ang = 2.0 * math.pi * (u0 * coords2[0] + u1 * coords2[1]) / 7.0
        rows.append(np.cos(ang))
        rows.append(np.sin(ang))
        rhs.extend([0.0, 0.0])
    A_q = np.vstack(rows)
    b_q = np.array(rhs)
    for r_i in range(5):
        res = linprog(-rng.normal(0, 1, 49), A_eq=A_q, b_eq=b_q, bounds=(0.0, 1.0), method="highs")
        if not res.success:
            continue
        g = res.x
        for _ in range(15):
            res2 = linprog(-g, A_eq=A_q, b_eq=b_q, bounds=(0.0, 1.0), method="highs")
            if not res2.success or np.linalg.norm(res2.x - g) < 1e-9:
                g = res2.x if res2.success else g
                break
            g = res2.x
        rho_q = 49.0 * float(np.sum(g * g)) / (THETA ** 4)
        if rho_q > best_q4:
            best_q4 = rho_q
            best_q4_info = (len(zero_u), P_mat.tolist())
print(f"  Best 49-vertex quotient of C_7^4: rho_+ = {best_q4:.8f}, rho^(1/4) = {best_q4**0.25:.8f}, info={best_q4_info}")


# ============================================================================
# 4. PERTURBATION-STABILITY TEST: Relax L^(1) f = 1 to Delta_Lov <= 0.05
#    (A) Exact Motzkin-Straus check for f >= 0, Q_Lov <= 1e-8
#    (B) Relaxed [0,1] test: max ||f||_2^2 / theta^d s.t. 0 <= f <= 1, Delta_Lov(f) <= 0.05 (NO hard-core!)
#    (C) Pareto frontier: min Q_Lov(f) and max ||f||_2^2 / theta^d vs Delta_Lov in [0, 0.15] for d=2,3,4
# ============================================================================
print("\n=== 4. PERTURBATION-STABILITY TEST (d = 2, 3, 4) ===")
alphas = {2: 10, 3: 33, 4: 108}
for d in (2, 3, 4):
    exact_min_delta = (THETA ** d) / alphas[d] - 1.0
    lb_eps1e8 = (THETA ** d) / (alphas[d] * (1.0 + (U1 ** (-d)) * 1e-8)) - 1.0
    print(f"  [Motzkin-Straus EXACT] d={d}: f>=0 & Q_Lov<=1e-8 => Delta_Lov >= {lb_eps1e8:.8f} "
          f"(exact Q_Lov=0: {exact_min_delta:.8f}) >> 0.05! Feasible set at Delta_Lov=0.05 is EMPTY.")

print("\n  [Relaxed Perturbation Pareto Curve] 0 <= f <= 1, Delta_Lov(f) <= delta (free Q_Lov), d=2, 3, 4:")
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

    # Test: maximize ||f||_2^2 / theta^d subject to 0 <= f <= 1 and Delta_Lov(f) <= 0.05
    # Recall: Delta_Lov(f) = (sum_{xi in S0\0} W(xi) |fhat(xi)|^2) / |fhat(0)|^2
    # Wait: ALSO check the unnormalized residual ||L^(1) f - 1||_2^2 / 7^d <= 0.05!
    # Minimize -||f||_2^2 / Md + pen * max(0, Delta_Lov(f) - 0.05)^2 over f in [0, 1]^N!
    for delta_target in (0.01, 0.05, 0.10):
        best_r = 0.0
        best_info = None
        seeds = []
        if d == 2:
            seeds.append(S2_real.copy())
        elif d == 3:
            seeds.append(S3_real.copy())
        elif d == 4:
            seeds.append(np.kron(S2_real, S2_real))
        if (d, "RAW") in best_full_sols:
            seeds.append(best_full_sols[(d, "RAW")].copy())
        seeds.append((rng.uniform(0, 1, N) < (Md / N)).astype(float))

        for f0 in seeds:
            f_cur = f0.copy()
            for pen in (5.0, 100.0, 2000.0, 50000.0):
                def obj_del(ff):
                    f = ff.reshape(shape)
                    S1 = float(np.sum(f))
                    if S1 < 1e-6:
                        return 1e6, np.zeros(N)
                    fhat = np.fft.fftn(f)
                    num = float(np.sum(W_s0 * (np.abs(fhat) ** 2)))
                    dl = num / (S1 * S1)
                    val = -float(np.sum(f * f)) / Md
                    g = -2.0 * f / Md
                    if dl > delta_target:
                        viol = dl - delta_target
                        val += pen * viol * viol
                        # grad of num = 2 * 7^d * ifft(W_s0 * fhat)
                        g_num = 2.0 * N * np.fft.ifftn(W_s0 * fhat).real
                        g_dl = (g_num / (S1 * S1)) - (2.0 * num / (S1 ** 3))
                        g = g + (2.0 * pen * viol) * g_dl
                    return val, g.ravel()
                res = minimize(obj_del, f_cur, jac=True, method="L-BFGS-B",
                               bounds=[(0.0, 1.0)] * N, options={"maxiter": 250})
                f_cur = res.x
            f = f_cur.reshape(shape)
            S1 = float(np.sum(f))
            S2 = float(np.sum(f * f))
            fhat = np.fft.fftn(f)
            dl = float(np.sum(W_s0 * (np.abs(fhat) ** 2))) / (S1 * S1)
            Lf = np.fft.ifftn(fhat * L_mult).real
            Eu = float(np.sum(f * Lf) - S2)
            qlov = Eu / S2 if S2 > 0 else 0.0
            ratio = S2 / Md
            if dl <= delta_target + 1e-4 and ratio > best_r:
                best_r = ratio
                best_info = (dl, qlov, S1 / Md, float(np.mean(f > 0.99)))
        if best_info is not None:
            dl, qlov, s1r, f1 = best_info
            print(f"    d={d}, Delta_Lov<={delta_target:.2f}: max ||f||_2^2/th^d = {best_r:.6f} "
                  f"(ratio^(1/d)={best_r**(1.0/d):.6f}), actual Delta={dl:.5f}, Q_Lov={qlov:.6f}, sum(f)/th^d={s1r:.5f}")
        else:
            print(f"    d={d}, Delta_Lov<={delta_target:.2f}: no feasible point found")

print(f"\nTotal time: {time.time() - t0:.2f}s")
