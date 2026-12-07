#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 4:
THE TILTED-BASIS / MULTI-WAVE BREAKTHROUGH TEST!
Discovering why d=2 f_2* beats d=1 (via tilted basis B_2 = [[1,3],[3,-1]] sending ALL 8
nonzero ternary combos into k(xi)=1!), and testing whether tilted bases B_d in GL_d(F_7)
(and full-space polish + LP-DCA from tilted seeds!) push Phi_{COP(alpha)}(C_7^d)^{1/d}
STRICTLY ABOVE 3.313824 at d=3, 4, 5, 6 (toward vartheta(C_7) = 3.317667)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import time
import numpy as np
from scipy.optimize import minimize, linprog

t0 = time.time()

u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u1)
beta7 = 1.0 / (2.0 * np.cos(np.pi / 7.0) - 1.0)
astar = np.sqrt(beta7) / 2.0
gamma_lov = 2.0 * u1 / (1.0 + 2.0 * u1)
w1 = (1.0 + 2.0 * u1 * np.cos(2.0 * np.pi / 7.0)) / (1.0 + 2.0 * u1)
w2 = (1.0 + 2.0 * u1 * np.cos(4.0 * np.pi / 7.0)) / (1.0 + 2.0 * u1)
W_TAB = np.array([1.0, w1, w2, 0.0, 0.0, w2, w1])
ALPHAS = [0.556, astar, 0.60, 0.75]


def apply_L(p, alpha, d):
    arr = p.reshape((7,) * d)
    out = arr
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()


def eval_tilted_basis_stats(B):
    """
    Given d x d matrix B over Z_7 (columns are xi_1..xi_d), evaluate the exact tilted product
    p_B(x) = 7^{-d} prod_i (1 + 2 u_1 cos(2pi <xi_i, x>/7)):
    - count k=0 modes (must be 0 for p_B in M_d!)
    - count k=1 modes and exact slope s_d(p_B)
    - exact Phi_{COP(alpha_*)}(p_B)^{1/d} (in Fourier space, O(3^d)!)
    """
    d = B.shape[0]
    # All 3^d ternary combos eps in {-1, 0, 1}^d
    grid = np.meshgrid(*([[-1, 0, 1]] * d), indexing="ij")
    E = np.stack([g.ravel() for g in grid], axis=1)  # (3^d, d)
    hw = np.sum(E != 0, axis=1)
    Xi = (E @ B.T) % 7  # (3^d, d)
    # Remove eps = 0 row
    nz = hw > 0
    Xi_nz = Xi[nz]
    hw_nz = hw[nz]
    k3 = np.sum((Xi_nz == 3) | (Xi_nz == 4), axis=1)
    n_k0 = int(np.sum(k3 == 0))
    n_k1 = int(np.sum(k3 == 1))
    # Exact Fourier coeff of p_B at Xi: if B invertible mod 7, all Xi are distinct!
    # Check distinctness / invertibility mod 7 via det(B) % 7 != 0
    # Compute exact slope if n_k0 == 0:
    k1_mask = (k3 == 1)
    if np.any(k1_mask):
        Xi_1 = Xi_nz[k1_mask]
        hw_1 = hw_nz[k1_mask]
        # Product of W_TAB over non-{3,4} coords
        W_vals = np.where((Xi_1 == 3) | (Xi_1 == 4), 1.0, W_TAB[Xi_1])
        prod_w = np.prod(W_vals, axis=1)
        slope_red = float(np.sum((u1 ** (2 * hw_1)) * prod_w)) / (d * (1.0 + 2.0 * u1))
    else:
        slope_red = 0.0
    s_B = gamma_lov - slope_red if n_k0 == 0 else 999.0
    return n_k0, n_k1, s_B


def build_tilted_p(B, c=u1):
    d = B.shape[0]
    pts = np.indices((7,) * d).reshape(d, -1).T  # (7^d, d)
    # y_i = <xi_i, x> mod 7 -> Y = (pts @ B) % 7 (columns of B are xi_i)
    Y = (pts @ B) % 7
    p = np.prod(1.0 + 2.0 * c * np.cos(2.0 * np.pi * Y / 7.0), axis=1)
    p = np.maximum(p, 0.0)
    return p / np.sum(p)


def det_mod7(B):
    return int(round(np.linalg.det(B))) % 7


# 1. Verify B_2 = [[1, 3], [3, 6]]!
B2 = np.array([[1, 3], [3, 6]], dtype=int)
print(f"=== 1. VERIFY d=2 TILTED BASIS B_2 = [[1,3],[3,-1]] ===")
print(f"  B_2: det mod 7={det_mod7(B2)}, (n_k0, n_k1, s_raw) = {eval_tilted_basis_stats(B2)}")
pB2 = build_tilted_p(B2)
print(f"  p_B2 exact eta_Lov={(th**2)*np.dot(pB2, apply_L(pB2, u1, 2)):.12f}, "
      f"Phi_2(a*)^(1/2)={(1.0/np.dot(pB2, apply_L(pB2, astar, 2)))**0.5:.10f}")

# 2. Search for the BEST tilted bases B_3 in GL_3(F_7)!
print("\n=== 2. SEARCH FOR OPTIMAL TILTED BASES B_3 IN GL_3(F_7) ===")
# Notice: each column xi of B_3 must have k(xi) >= 1 (ideally k(xi)=1 with coords in {0,1,6,2,5,3,4}!)
# Let's build ALL candidate columns with k(xi) = 1 (and up to symmetry fix col 0 up to B_3 equivalence!)
# Actually: there are 3 * 2 * 5^2 = 150 vectors with k=1 in Z_7^3! Up to sign, 75!
# Fix col 0 to have pos3 = 0, digit 3, and coords (3, a, b) with 0 <= a <= b <= 2 -> ONLY 6 choices for col 0!!
col0_list = [(3, a, b) for a in range(3) for b in range(a, 3)]
all_k1_cols = []
for pos in range(3):
    for a in range(7):
        if a in (3, 4): continue
        for b in range(7):
            if b in (3, 4): continue
            v = [0, 0, 0]
            v[pos] = 3
            rem = [i for i in range(3) if i != pos]
            v[rem[0]] = a
            v[rem[1]] = b
            all_k1_cols.append(tuple(v))
all_k1_arr = np.array(all_k1_cols, dtype=int)  # 75 vectors!

# Exhaustively find ALL pairs (c0, c1, c2) with n_k0 == 0!
# First filter pairs (c0, c1) whose c0+-c1 BOTH have k>=1!
best_B3 = []
for c0 in col0_list:
    v0 = np.array(c0, dtype=int)
    # Filter c1: v0+c1 and v0-c1 must both have k>=1
    s_plus = (all_k1_arr + v0) % 7
    s_minus = (all_k1_arr - v0) % 7
    ok1 = np.any((s_plus == 3) | (s_plus == 4), axis=1) & np.any((s_minus == 3) | (s_minus == 4), axis=1)
    c1_cand = all_k1_arr[ok1]
    # Now check triples (v0, v1, v2) from c1_cand!
    M_c = len(c1_cand)
    # Precompute pair compatibility among c1_cand!
    # Vectorized: for each i, find j > i compatible with i AND all 4 +- combos v0 +- v1 +- v2 have k>=1!
    for i in range(M_c):
        v1 = c1_cand[i]
        # Check v2 in c1_cand[i+1:]
        v2s = c1_cand[i + 1:]
        if len(v2s) == 0:
            continue
        # Check v1 +- v2 AND v0 +- v1 +- v2
        ok = np.ones(len(v2s), dtype=bool)
        for e0, e1 in [(0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)]:
            comb = (e0 * v0 + e1 * v1 + v2s) % 7
            ok &= np.any((comb == 3) | (comb == 4), axis=1)
        for idx in np.where(ok)[0]:
            v2 = v2s[idx]
            B = np.column_stack([v0, v1, v2])
            if det_mod7(B) == 0:
                continue
            nk0, nk1, s_B = eval_tilted_basis_stats(B)
            assert nk0 == 0
            best_B3.append((s_B, -nk1, B))

best_B3.sort(key=lambda t: (t[0], t[1]))
print(f"  EXHAUSTIVE k=1-column GL_3(F_7) scan found {len(best_B3)} valid M_3 tilted bases!")
# Deduplicate by (round(s_B, 7), nk1)
seen_B3 = set()
top_B3 = []
for s_B, neg_nk1, B in best_B3:
    key = (round(s_B, 7), -neg_nk1)
    if key not in seen_B3:
        seen_B3.add(key)
        top_B3.append((s_B, -neg_nk1, B))
    if len(top_B3) >= 12:
        break

for rank, (s_B, nk1, B) in enumerate(top_B3[:10]):
    print(f"    #{rank+1}: s_raw={s_B:.8f}, n_k1={nk1}/26, B_cols={B.T.tolist()}")

# NOW POLISH THE TOP 12 TILTED BASES B_3 WITH BOTH EXACT FULL-SPACE L-BFGS-B AND LP-DCA!!
def polish_full(p0, alpha, d, maxiter=700):
    N = 7 ** d
    def obj(x):
        s = float(np.sum(x))
        if s <= 1e-15: return 1e10, -np.ones_like(x)
        p = x / s
        Lp = apply_L(p, alpha, d)
        v = (th ** d) * float(np.dot(p, Lp))
        gp = (th ** d) * 2.0 * Lp
        return v, (gp - float(np.dot(gp, p))) / s
    res = minimize(obj, p0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * N,
                   options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-13})
    p = res.x / np.sum(res.x)
    return float(np.dot(p, apply_L(p, alpha, d))), p


def mm_fast(p0, alpha, d, iters=500):
    p = np.maximum(p0, 0.0)
    p /= np.sum(p)
    for _ in range(iters):
        Lp = apply_L(p, alpha, d)
        p = p / np.maximum(Lp, 1e-30)
        p /= np.sum(p)
    return float(np.dot(p, apply_L(p, alpha, d))), p


print("\n=== 3. FULL-SPACE POLISH OF TOP TILTED BASES B_3 AT ALL 4 ALPHAS! ===")
rng = np.random.default_rng(2026)
best_d3_tilted = {a: (0.0, None, None) for a in ALPHAS}
for rank, (s_B, nk1, B) in enumerate(top_B3[:8]):
    pB = build_tilted_p(B, c=u1)
    # Also try boosted c=0.60 (clipped >=0) and perturbed pB!
    pB_hi = build_tilted_p(B, c=0.60)
    for a in ALPHAS:
        for tag, z0 in [("raw", pB), ("hi", pB_hi), ("jit", pB + 0.02 / 343.0 * rng.random(343))]:
            v_mm, p_mm = mm_fast(z0, a, 3, iters=600)
            v_pol, p_pol = polish_full(p_mm, a, 3, maxiter=700)
            phi_r = (1.0 / v_pol) ** (1.0 / 3.0)
            if phi_r > best_d3_tilted[a][0]:
                best_d3_tilted[a] = (phi_r, f"B3#{rank+1}({tag},nk1={nk1})", p_pol)

for a in ALPHAS:
    phi_r, tag, p_best = best_d3_tilted[a]
    eta_r = (th ** 3 * float(np.dot(p_best, apply_L(p_best, u1, 3)))) ** (1.0 / 3.0)
    # Compare against d=2 exact!
    print(f"  alpha={a:.6f}: BEST d=3 tilted -> Phi_3^(1/3) = {phi_r:.10f} ({tag}), eta^(1/3)={eta_r:.8f}, nnz={np.sum(p_best>1e-5)}/343")

# ALSO: run exact LP-DCA on M_3 seeded DIRECTLY from top_B3 (exact slope s_3!)
print("\n=== 4. EXACT LP-DCA FOR SLOPE s_3 SEEDED DIRECTLY FROM TOP TILTED BASES B_3! ===")
# Build M_3 constraints
pts3 = np.indices((7, 7, 7)).reshape(3, -1).T
good_d = [0, 1, 2, 5, 6]
g3 = np.meshgrid(good_d, good_d, good_d, indexing="ij")
xis3 = np.stack([g.ravel() for g in g3], axis=1)
rows, rhs, seen = [], [], set()
for xi in xis3:
    t = tuple(int(v) for v in xi)
    if t in seen: continue
    nt = tuple((-v) % 7 for v in t)
    seen.add(t); seen.add(nt)
    if t == (0, 0, 0):
        rows.append(np.ones(343)); rhs.append(1.0)
    else:
        ang = 2.0 * np.pi * (pts3 @ xi) / 7.0
        rows.append(np.cos(ang)); rhs.append(0.0)
        if nt != t:
            rows.append(np.sin(ang)); rhs.append(0.0)
A_eq3, b_eq3 = np.array(rows), np.array(rhs)


def apply_D(p, d):
    arr = p.reshape((7,) * d)
    total = np.zeros_like(arr)
    for j in range(d):
        cur = arr
        for ax in range(d):
            if ax == j:
                cur = u1 * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
            else:
                cur = cur + u1 * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
        total += cur
    return total.ravel()


best_s3, best_p3_s = 1e99, None
for rank, (s_B, nk1, B) in enumerate(top_B3[:8]):
    p = build_tilted_p(B, c=u1)
    for _it in range(25):
        g = apply_D(p, 3)
        res = linprog(g, A_eq=A_eq3, b_eq=b_eq3, bounds=(0.0, None), method="highs")
        if not res.success:
            break
        pn = res.x
        if float(np.dot(pn - p, g)) >= -1e-12:
            break
        p = pn
    s_val = (th ** 3 / 3.0) * float(np.dot(p, apply_D(p, 3)))
    mark = " **BEATS s_2=0.194034!!**" if s_val < 0.1940341 - 1e-6 else ""
    print(f"  Seed B3#{rank+1} (raw s={s_B:.6f}, nk1={nk1}): LP-DCA s_3 = {s_val:.10f} (nnz={np.sum(p>1e-7)}){mark}")
    if s_val < best_s3:
        best_s3, best_p3_s = s_val, p.copy()

# Polish best_p3_s at all 4 alphas!
print("  Polishing best LP-DCA d=3 tilted vertex at all 4 alphas:")
for a in ALPHAS:
    v_pol, p_pol = polish_full(best_p3_s, a, 3, maxiter=800)
    phi_r = (1.0 / v_pol) ** (1.0 / 3.0)
    print(f"    alpha={a:.6f}: Phi_3^(1/3) = {phi_r:.10f} (nnz={np.sum(p_pol>1e-5)})")

# 5. NOW TEST d=4, 5, 6 TILTED BASES B_d IN GL_d(F_7) (INCLUDING CIRCULANT / BLOCK / RANDOMIZED k=1 BASES!)
print("\n=== 5. SEARCHING d=4, 5, 6 TILTED BASES B_d (EXACT M_d) + POLISHING d=4, 5! ===")
for d in [4, 5, 6]:
    # Random + structured search for B_d in GL_d(F_7) with n_k0 == 0 and maximal n_k1!
    # Structured family: circulant matrix generated by a k=1 vector v in Z_7^d!
    best_Bd = []
    # 5a. ALL circulant / negacyclic matrices whose first column has k=1 and weight <= 3!
    rng_d = np.random.default_rng(600 + d)
    # Build candidate k=1 columns with at most 3 nonzero entries (fast, high w_0/w_1 weight!)
    # Plus random k=1 columns!
    def check_B(B):
        if det_mod7(B) == 0:
            return
        nk0, nk1, s_B = eval_tilted_basis_stats(B)
        if nk0 == 0:
            best_Bd.append((s_B, -nk1, B))
    # Try circulant & negacyclic matrices with 1st col = (3, a, b, 0, ...)
    for a1 in [0, 1, 2, 5, 6]:
        for a2 in [0, 1, 2, 5, 6]:
            for a3 in ([0, 1, 6] if d >= 4 else [0]):
                col = [3, a1, a2] + ([a3] if d >= 4 else []) + [0] * max(0, d - 4)
                # Circulant
                B_circ = np.array([[col[(r - c) % d] for c in range(d)] for r in range(d)], dtype=int)
                check_B(B_circ)
                # Negacyclic
                B_neg = np.array([[col[(r - c) % d] if r >= c else (-col[(r - c) % d]) % 7 for c in range(d)] for r in range(d)], dtype=int)
                check_B(B_neg)
    # Also try block-diagonal of B_2 + best B_3 (for d=5) or B_3 + B_3 (for d=6) with small off-diagonal coupling!
    if d == 4 and len(top_B3) > 0:
        # Try 4x4 with B_2 x B_2 plus off-diag entries in {0, 1, 6}
        B22 = np.zeros((4, 4), dtype=int)
        B22[:2, :2] = B2; B22[2:, 2:] = B2
        check_B(B22)
        for _ in range(300):
            B = B22.copy()
            r, c = rng_d.integers(0, 2), rng_d.integers(2, 4)
            B[r, c] = int(rng_d.choice([1, 2, 5, 6]))
            if rng_d.random() < 0.5:
                B[c, r] = int(rng_d.choice([1, 2, 5, 6]))
            check_B(B)
    best_Bd.sort(key=lambda t: (t[0], t[1]))
    print(f"  d={d}: found {len(best_Bd)} valid tilted M_{d} bases!")
    if len(best_Bd) > 0:
        s_B, neg_nk1, B = best_Bd[0]
        print(f"    Best raw tilted B_{d}: s_raw={s_B:.8f}, n_k1={-neg_nk1}/{3**d-1}, B_cols={B.T.tolist()}")
        if d <= 5:
            pB = build_tilted_p(B, c=u1)
            for a in [0.556, astar, 0.60]:
                v_mm, p_mm = mm_fast(pB, a, d, iters=500 if d == 4 else 250)
                if d == 4:
                    v_mm, p_mm = polish_full(p_mm, a, d, maxiter=450)
                print(f"      d={d} polished (a={a:.6f}): Phi_{d}^(1/{d}) = {(1.0/v_mm)**(1.0/d):.10f} (nnz={np.sum(p_mm>1e-5)})")

print(f"\nDone in {time.time() - t0:.2f}s")
