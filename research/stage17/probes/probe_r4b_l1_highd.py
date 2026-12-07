import math
import numpy as np
from scipy.optimize import minimize

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
c_vals = [1.0, math.cos(2*math.pi/7), math.cos(4*math.pi/7), math.cos(6*math.pi/7)]
b1_sq = np.array([4.0 * math.cos(math.pi * k / 7)**2 for k in range(4)])

def solve_dopt_max_h0(d, kill_axis=False, box_weighted=False):
    orbs = []
    for n3 in range(1, d + 1):
        for n2 in range(0, d - n3 + 1):
            for n1 in range(0, d - n3 - n2 + 1):
                n0 = d - n3 - n2 - n1
                if kill_axis and (n0 == d - 1 and n3 == 1):
                    continue
                mult = math.factorial(d) // (math.factorial(n0)*math.factorial(n1)*math.factorial(n2)*math.factorial(n3)) * (2**(n1 + n2 + n3))
                orbs.append((n0, n1, n2, n3, mult))
    N_tot = 7.0 ** d
    p_frac = np.array([o[4] / N_tot for o in orbs], dtype=float)
    b_mult = np.array([(b1_sq[0]**o[0])*(b1_sq[1]**o[1])*(b1_sq[2]**o[2])*(b1_sq[3]**o[3]) / (2.0**d) for o in orbs])
    M_avg = np.zeros((d + 1, len(orbs)))
    for j, (n0, n1, n2, n3, mult) in enumerate(orbs):
        poly = np.array([1.0])
        for cnt, cv in [(n0, c_vals[0]), (n1, c_vals[1]), (n2, c_vals[2]), (n3, c_vals[3])]:
            for _ in range(cnt): poly = np.convolve(poly, [1.0, cv])
        for h in range(d + 1):
            M_avg[h, j] = poly[h] / math.comb(d, h)
    b_norm = np.array([(1.0 - (theta7/7.0)**d) if h == 0 else -((theta7/7.0)**d) for h in range(d + 1)])

    # Weight w_j in objective: either 1 (minimize ||H - d0||_2^2) or b_mult (minimize ||B_d(H - d0)||_2^2 / 2^d)!
    w = b_mult if box_weighted else np.ones(len(orbs))

    # Minimize sum p_frac_j w_j (sqrt(P_j) - 1)^2 s.t. M_avg (p_frac * P) = b_norm, P >= 0
    # Dual: maximize over P_j >= 0 of  sum p_frac_j [ 2 w_j sqrt(P_j) - (w_j + y_j) P_j ] + lam^T b_norm  (where y = M_avg^T lam)
    # Requires w_j + y_j > 0 for all j!
    # Optimal sqrt(P_j) = w_j / (w_j + y_j), P_j = w_j^2 / (w_j + y_j)^2!
    # Dual function (to MINIMIZE over lam):
    #   D(lam) = lam^T b_norm + sum p_frac_j * w_j^2 / (w_j + y_j)
    # And exact min of sum p_frac_j w_j (sqrt(P_j) - 1)^2 = sum p_frac_j w_j - (max 2 sum p_frac w sqrt(P) - sum p_frac w P)...
    # Even simpler: check directly!
    def dual_obj_grad(lam):
        y = M_avg.T @ lam
        denom = w + y
        if np.any(denom <= 1e-12):
            return 1e12, np.zeros_like(lam)
        val = float(np.dot(lam, b_norm) + np.sum(p_frac * (w * w) / denom))
        grad = b_norm - M_avg @ (p_frac * (w * w) / (denom * denom))
        return val, grad

    lam0 = np.zeros(d + 1); lam0[0] = 0.5
    res = minimize(dual_obj_grad, lam0, jac=True, method="BFGS", options={"gtol": 1e-11, "maxiter": 3000})
    lam_opt = res.x
    y_opt = M_avg.T @ lam_opt
    P_opt = (w / (w + y_opt)) ** 2
    prim_err = float(np.max(np.abs(M_avg @ (p_frac * P_opt) - b_norm)))
    h0 = float(np.sum(p_frac * np.sqrt(P_opt))) + math.sqrt(theta7**d) / N_tot
    l2_dist = 2.0 * (1.0 - h0)
    s0_box = (13.60387545**d - 4.0**d) / (14.0**d)
    zlov_box = float(np.sum(p_frac * b_mult * (np.sqrt(P_opt) - 1.0)**2))
    # Also compute EXACT ||B_d(H_d^*)||_2^2 / 2^d = (4^d/7^d)*(theta7^d)/2^d + sum p_frac b_mult P_opt (must be 1.0!)
    top_i = int(np.argmax(P_opt))
    return h0, l2_dist, s0_box + zlov_box, s0_box, zlov_box, orbs[top_i][:4], float(P_opt[top_i]), prim_err

print("=== Exact Min ||B_d(H - delta_0)||_2^2 / 2^d over ALL Level-1 D_opt(C_7^d) (d=2..22) ===")
for d in [2, 4, 6, 8, 10, 12, 16, 20, 22]:
    h0, l2, totb, s0b, zlb, top_orb, maxP, pe = solve_dopt_max_h0(d, kill_axis=False, box_weighted=True)
    print(f"  d={d:2d}: H(0)={h0:.6f}, ||B_d(H-d0)||^2/2^d={totb:.5f} (S0={s0b:.4f}, ZLov={zlb:.5f}), maxP={maxP:10.1f} at {top_orb}, err={pe:.1e}")

print("\n=== NOW ALSO ENFORCING RT4.2 AXIS ANNIHILATION P(+-3 e_k) = 0! (d=2..20) ===")
for d in [2, 4, 6, 8, 10, 12, 16, 20]:
    h0, l2, totb, s0b, zlb, top_orb, maxP, pe = solve_dopt_max_h0(d, kill_axis=True, box_weighted=True)
    print(f"  d={d:2d}: H(0)={h0:.6f}, ||B_d(H-d0)||^2/2^d={totb:.5f} (S0={s0b:.4f}, ZLov={zlb:.5f}), maxP={maxP:10.1f} at {top_orb}, err={pe:.1e}")
