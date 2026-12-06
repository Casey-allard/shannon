import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import math
import json

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA_KNOWN = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1109, 7: 3686, 8: 12127}

def analyze_box_cut_scaling():
    """
    Analyze exact scaling of Grid(7^d) k-box cuts (k axes paired into K_2, d-k axes free in Z_7^{d-k}):
    1. Unanchored LP ceiling: M_k(d) = 3.5^k * alpha(C_7^{d-k})
    2. Continuous Lovasz density p* = (theta/7)^d evaluated on a (d-4)-box of size 2^{d-4} * 7^4
       vs exact alpha(C_7^4) = 108 capacity!
    3. 4D fiber conditioning mass: 7^4 * (theta/7)^d vs 108.
    """
    print(f"theta(C7) = {THETA_C7:.10f}, 2*theta/7 = {2*THETA_C7/7:.10f}")
    print("\n--- 1. Unanchored (d-4)-box LP ceiling M_{d-4}(d) = 3.5^{d-4} * 108 vs theta^d ---")
    for d in range(4, 13):
        m_box = (3.5 ** (d - 4)) * 108.0
        th_d = THETA_C7 ** d
        rate = m_box ** (1.0 / d)
        pstar_box_mass = ((2.0 * THETA_C7 / 7.0) ** (d - 4)) * (THETA_C7 ** 4)
        fiber_mass = (7.0 ** 4) * ((THETA_C7 / 7.0) ** d)
        lb = ALPHA_KNOWN.get(d, None)
        lb_str = f"alpha={lb}" if lb else f"W26~={3.25884**d:.1f}"
        print(f"d={d:2d}: 3.5^(d-4)*108={m_box:11.2f} (rate={rate:.6f}), theta^d={th_d:11.2f}, "
              f"p*_(d-4)box={pstar_box_mass:7.3f} (vs 108), p*_fiber={fiber_mass:7.3f}, {lb_str}")

    print("\n--- 2. H4+marginal / Delsarte+STAB(C_7^4) transition threshold ---")
    # Solve (2*theta/7)^(d-4) * theta^4 <= 108
    ratio = 2.0 * THETA_C7 / 7.0
    d_crit = 4.0 + math.log(108.0 / (THETA_C7 ** 4)) / math.log(ratio)
    print(f"Exact critical d where (2*theta/7)^(d-4) * theta^4 = 108: d_crit = {d_crit:.4f} (satisfied by p* for ALL integer d >= 7!)")

    print("\n--- 3. What if a d=4 F_2/F_3 slice-deficit bound is lifted along 1 axis? ---")
    # Suppose in d=4, fixing 2 adjacent slices F_2 (33 pts) bounds remaining 5 slices by <= 113.3 - 33 = 80.3,
    # or fixing F_3 (49 pts) bounds remaining 4 slices by <= 108.65 - 49 = 59.65.
    # For general d, fixing 2 adjacent (d-1)-slices F_2 of size <= alpha_{d-1} in Z_7^d:
    # Remaining 5 slices have 5/2 * alpha_{d-1} in unanchored k=1 LP!
    # Check 3.5 * alpha_{d-1}:
    for d in range(2, 9):
        a_prev = ALPHA_KNOWN[d - 1]
        a_cur = ALPHA_KNOWN[d]
        band_ub = 3.5 * a_prev
        th_ub = THETA_C7 * a_prev
        print(f"d={d}: alpha_{d}={a_cur:5d} vs 3.5*alpha_{d-1}={band_ub:8.1f} vs theta*alpha_{d-1}={th_ub:8.2f} "
              f"(ratio alpha_d / (theta*alpha_{d-1}) = {a_cur / th_ub:.5f})")

if __name__ == "__main__":
    analyze_box_cut_scaling()
