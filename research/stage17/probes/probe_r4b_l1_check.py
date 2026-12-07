import math, itertools
import numpy as np
from scipy.optimize import minimize

print("=================================================================")
print("R4B PROBE 2: Exact High-d Test of ALL 3 Rescue Branches for F1:")
print("  (a) f >= 0, (b) Level-1 D_opt(C_7^d) Filter Lock, (c) Un-damped E_raw & E_u1")
print("=================================================================")

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
u1 = 1.0 / (2.0 * math.cos(math.pi / 7))

# PART 1: Exact max of H(0) = (1/7^d) sum_{xi} sqrt(P(xi)) over ALL symmetric Level-1-feasible P in D_opt(C_7^d)
# for d = 1, 2, 3, 4, 5!! (Because we collapse Z_7^d into S_d x Z_2^d frequency orbits (n0, n1, n2, n3)!!
# Number of orbits (n0, n1, n2, n3) with n0+n1+n2+n3 = d and n3 >= 1 is TINY:
# d=1: 1, d=2: 3, d=3: 6, d=4: 10, d=5: 15, d=10: 66, d=20: 231!!)
# WAIT A SECOND!! We can compute max_{P in D_opt(C_7^d)} (1/7^d) sum sqrt(P(xi)) UP TO d = 15 IN 1 SECOND!!

def orbit_list_zlov(d):
    # All (n0, n1, n2, n3) with n0+n1+n2+n3=d and n3 >= 1
    orbs = []
    for n3 in range(1, d + 1):
        for n2 in range(0, d - n3 + 1):
            for n1 in range(0, d - n3 - n2 + 1):
                n0 = d - n3 - n2 - n1
                # Multiplicity of this orbit in Z_7^d:
                mult = math.factorial(d) // (math.factorial(n0)*math.factorial(n1)*math.factorial(n2)*math.factorial(n3)) * (2**(n1 + n2 + n3))
                orbs.append((n0, n1, n2, n3, mult))
    return orbs

c_vals = [1.0, math.cos(2*math.pi/7), math.cos(4*math.pi/7), math.cos(6*math.pi/7)]

def build_level1_matrix(d, orbs):
    # Symmetric Level-1 constraints: for each Hamming weight h = 0, 1, ..., d:
    # (1/7^d) * ( P(0) + sum_{orb} mult(orb) * P_orb * E_{v: wt=h}[cos(2pi <xi,v>/7)] ) = delta_{h, 0}
    #Wait: for a fixed orbit (n0, n1, n2, n3), by symmetry:
    # Average over all v in {-1,0,1}^d with Hamming weight h of prod_{j: v_j != 0} cos(2pi xi_j / 7)!
    # That is literally the coefficient of t^h in:
    #   (1 + t)^n0 * (1 + c1*t)^n1 * (1 + c2*t)^n2 * (1 + c3*t)^n3  divided by C(d, h)!!
    A = np.zeros((d + 1, len(orbs)))
    for j, (n0, n1, n2, n3, mult) in enumerate(orbs):
        poly = np.array([1.0])
        for cnt, cv in [(n0, c_vals[0]), (n1, c_vals[1]), (n2, c_vals[2]), (n3, c_vals[3])]:
            for _ in range(cnt):
                poly = np.convolve(poly, [1.0, cv])
        # poly[h] = sum_{S: |S|=h} prod_{i in S} c(xi_i) = C(d, h) * avg_v
        for h in range(d + 1):
            A[h, j] = mult * poly[h] / math.comb(d, h)
    # RHS: for h=0: 7^d - theta7^d; for h >= 1: -theta7^d (since P(0)=theta7^d contributes +theta7^d * 1 to every h!)
    b = np.array([(7.0**d - theta7**d) if h == 0 else -(theta7**d) for h in range(d + 1)])
    return A, b

print("=== PART 1: EXACT max_{P in D_opt(C_7^d)} H(0) = (1/7^d) sum sqrt(P(xi)) for d=1..12 ===")
print("(If H(0) -> 1 as d -> inf, then EVEN Level-1-locked filtered Bernoulli can keep spike height -> 1 and kill E2_torus/(2^d M)!)")
for d in [1, 2, 3, 4, 5, 6, 8, 10, 12]:
    orbs = orbit_list_zlov(d)
    A, b = build_level1_matrix(d, orbs)
    mults = np.array([o[4] for o in orbs], dtype=float)
    # Solve convex optimization: maximize sum mults * sqrt(P) / 7^d s.t. A P = b, P >= 0!
    # Wait: even easier, parameterize x = sqrt(P) >= 0, minimize -sum mults * x / 7^d + pen * ||A(x^2) - b||^2
    # Actually better: use SLSQP or exact dual of concave max sum mult_j sqrt(P_j) s.t. A P = b, P >= 0!
    # EXACT DUAL (100% CONVEX, ONLY d+1 VARIABLES lambda_0..lambda_d!!):
    #   L(P, lam) = sum mult_j sqrt(P_j) - lam^T (A P - b)
    #   Maximize over P_j >= 0: derivative wrt P_j is mult_j / (2 sqrt(P_j)) = (A^T lam)_j
    #   Requires (A^T lam)_j > 0 for all j!
    #   Then sqrt(P_j) = mult_j / (2 (A^T lam)_j), P_j = mult_j^2 / (4 (A^T lam)_j^2)!
    #   Dual objective (to MINIMIZE over lam in R^{d+1} with A^T lam > 0):
    #     D(lam) = lam^T b + sum_j mult_j^2 / (4 (A^T lam)_j) !!
    #   Divided by 7^d, plus sqrt(theta7^d)/7^d gives the EXACT GLOBAL MAXIMUM OF H(0) OVER ALL OF D_opt(C_7^d)!!
    N_tot = 7.0 ** d
    # Scale rows of A and b for numerical stability!
    row_scales = np.array([np.max(np.abs(A[h])) for h in range(d + 1)])
    As = A / row_scales[:, None]
    bs = b / row_scales
    # Normalize A columns by mults so (As_norm^T lam)_j = (A^T lam)_j / mult_j!
    # Then D(lam) = lam^T bs + sum_j mult_j / (4 * (As_norm^T lam)_j)!
    # Wait: scale everything by 1/N_tot!
    # Let y_j = (A^T lam)_j / mult_j = sum_h lam_h * (poly_j[h] / C(d,h))!
    # THAT HAS ZERO FACTORIAL / 7^d OVERFLOW EVEN AT d = 20!!
    M_avg = np.zeros((d + 1, len(orbs)))
    for j, (n0, n1, n2, n3, mult) in enumerate(orbs):
        poly = np.array([1.0])
        for cnt, cv in [(n0, c_vals[0]), (n1, c_vals[1]), (n2, c_vals[2]), (n3, c_vals[3])]:
            for _ in range(cnt):
                poly = np.convolve(poly, [1.0, cv])
        for h in range(d + 1):
            M_avg[h, j] = poly[h] / math.comb(d, h)
    # Constraints: sum_j (mult_j / 7^d) * M_avg[h, j] * P_j = b_norm[h]
    # where b_norm[0] = 1 - (theta7/7)^d, and b_norm[h] = -(theta7/7)^d for h >= 1!
    p_frac = mults / N_tot
    b_norm = np.array([(1.0 - (theta7/7.0)**d) if h == 0 else -((theta7/7.0)**d) for h in range(d + 1)])

    # Dual of max sum p_frac_j sqrt(P_j) s.t. sum p_frac_j M_avg[h,j] P_j = b_norm[h], P_j >= 0:
    #   min_{lam: M_avg^T lam > 0}  lam^T b_norm + sum_j p_frac_j / (4 * (M_avg^T lam)_j) !
    def dual_obj_grad(lam):
        y = M_avg.T @ lam
        if np.any(y <= 1e-12):
            return 1e10, np.zeros_like(lam)
        val = float(np.dot(lam, b_norm) + np.sum(p_frac / (4.0 * y)))
        grad = b_norm - M_avg @ (p_frac / (4.0 * y * y))
        return val, grad

    # Start at lam = [0.5, 0, ..., 0] (since M_avg[0, j] == 1 for all j, y = 0.5 > 0 strictly feasible!)
    lam0 = np.zeros(d + 1); lam0[0] = 0.5
    res = minimize(dual_obj_grad, lam0, jac=True, method="BFGS", options={"gtol": 1e-10, "maxiter": 2000})
    lam_opt = res.x
    y_opt = M_avg.T @ lam_opt
    P_opt = 1.0 / (4.0 * y_opt * y_opt)
    # Verify primal feasibility!
    primal_err = np.max(np.abs(M_avg @ (p_frac * P_opt) - b_norm))
    h0_non0 = float(np.sum(p_frac * np.sqrt(P_opt)))
    h0_tot = h0_non0 + math.sqrt(theta7**d) / N_tot
    # Also compute exact 1 - H(0) = (1/2) * (1/7^d) sum (sqrt(P) - 1)^2, AND the exact single-spike E2_torus/(2^d)
    # Wait: for a single spike H with H_hat(xi) = sqrt(P_opt(xi)), ||B_d(H^2 - H)||_2^2 / 2^d <= 2 * ||H^2 - H||_2^2
    # Wait: ||H^2 - H||_2^2: since H(0) = h0_tot and ||H||_2^2 = 1:
    # sum_{x != 0} H(x)^2 = 1 - H(0)^2!
    # So ||H^2 - H||_2^2 <= (H(0)^2 - H(0))^2 + (1 - H(0)^2) * (1 + max|H|)^2  -> 0 IF AND ONLY IF H(0) -> 1!!
    # AND ALSO check lower bound ||H^2 - H||_2^2 >= (H(0)^2 - H(0))^2 + ... wait: if H(0) -> 1, ||H - delta_0||_2^2 = 2(1 - H(0)) -> 0!!
    # Check ||H - delta_0||_2^2 = 2 * (1 - H(0))!
    l2_dist = 2.0 * (1.0 - h0_tot)
    # Also check Box-weighted distance ||B_d(H - delta_0)||_2^2 / 2^d!
    b1_sq = np.array([4.0 * math.cos(math.pi * k / 7)**2 for k in range(4)])
    b_mult = np.array([(b1_sq[0]**o[0])*(b1_sq[1]**o[1])*(b1_sq[2]**o[2])*(b1_sq[3]**o[3]) for o in orbs])
    # Wait: ||B_d(H - delta_0)||_2^2 / 2^d = (1/2^d) [ sum_{Z_Lov \ 0} p_frac * b_mult * (sqrt(P) - 1)^2 + sum_{S0} p_frac * b_mult * 1 + 4^d/7^d * (sqrt(th^d)-1)^2 ]
    s0_box_err = (13.60387545**d - 4.0**d) / (14.0**d)
    zlov_box_err = float(np.sum(p_frac * b_mult * (np.sqrt(P_opt) - 1.0)**2)) / (2.0**d)
    tot_box_err = s0_box_err + zlov_box_err
    print(f"  d={d:2d}: max H(0)={h0_tot:.6f}, ||H-d0||_2^2={l2_dist:.6f}, ||B_d(H-d0)||^2/2^d={tot_box_err:.6f} (S0={s0_box_err:.4f}, ZLov={zlov_box_err:.4f}), max(P)={np.max(P_opt):.2f}, prim_err={primal_err:.1e}")
