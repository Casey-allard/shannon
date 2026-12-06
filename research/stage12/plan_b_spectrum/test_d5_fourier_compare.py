import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import math
import numpy as np
from test_d5_monodromy_and_farkas import build_polak_schrijver_367

def analyze_d5_fourier():
    pts = build_polak_schrijver_367()
    grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    F = np.fft.fftn(grid)
    P = np.abs(F) ** 2  # Parseval sum = 7^5 * 367
    tot_ac = float(np.sum(P) - P[0, 0, 0, 0, 0])  # AC energy = 7^5 * 367 - 367^2

    # Group modes by sorted |k| tuple (values in {0, 1, 2, 3})
    by_type = {}
    it = np.ndindex(7, 7, 7, 7, 7)
    for idx in it:
        if idx == (0, 0, 0, 0, 0):
            continue
        canon = tuple(sorted(min(k, 7 - k) for k in idx))
        by_type[canon] = by_type.get(canon, 0.0) + float(P[idx])

    print(f"=== Fourier AC Energy Breakdown of Polak-Schrijver d=5 367-Crystal ===")
    print(f"Total energy = {np.sum(P):.1f}, DC = {P[0,0,0,0,0]:.1f}, AC = {tot_ac:.1f}")
    top = sorted(by_type.items(), key=lambda kv: -kv[1])[:15]
    for canon, en in top:
        print(f"  mode {canon}: {100.0 * en / tot_ac:6.3f}%")
    print(f"  Pure-3 mode (3,3,3,3,3): {100.0 * by_type.get((3,3,3,3,3), 0.0) / tot_ac:6.4f}%")
    # 1D marginals (0,0,0,0,k)
    m1d = sum(by_type.get((0,0,0,0,k), 0.0) for k in (1,2,3))
    print(f"  All 1D marginals (0,0,0,0,k): {100.0 * m1d / tot_ac:6.4f}%")
    # Compare with Lovasz p* weights on C_7
    # Wait: dual p* on C_7 satisfies max_(adj) and theta(C_7) = 7 * cos(pi/7)/(1+cos(pi/7))
    # For C_7, Lovasz eigenvector is cos(6*pi*t/7) (mode +-3)! Wait: p*_0 = 1, p*_1 = -1/(2cos(3pi/7))...
    # Actually let's compute exact p* spectrum for d=1:
    # Optimal primal Lovasz vector x_v = 1/sqrt(theta) ... wait: optimal B_0/p* on C7:
    # eigenvalues of A_{C7}: 2*cos(2*pi*k/7) for k=0..6. Min eigenvalue is 2*cos(6pi/7) = -2*cos(pi/7).
    # Lovasz primal matrix J + c*A >= 0? No, for vertex-transitive C_7, optimal p* in TH(C_7) or dual?
    # Dual optimal M: M_{uu}=1, M_{uv}=0 on non-edges, lambda_max(M) = theta(C_7).
    # Optimal p* in Lovasz dual (probability dist maximizing sum_{edges} ... no, min lambda_max of J + M_E):
    # Wait: p* in CORE_THEORY_MAP is (q_0, q_1, q_2, q_3) with q_0 = 0.301417, q_1+q_2 = 0.34929 -> check:
    c1 = math.cos(2 * math.pi / 7)
    c2 = math.cos(4 * math.pi / 7)
    c3 = math.cos(6 * math.pi / 7)  # = -cos(pi/7)
    # In p*, weight on mode 0 is 1/7, and only modes 0 and +-3 are active?
    # Wait: let's check primal/dual p* from Lovasz 1979 for C_7:
    # Matrix Z = J - (1/cos(pi/7)) * A_complement? Wait: A_{C7} has eigs 2*c1, 2*c2, 2*c3.
    # Minimal eigenvalue of I + alpha * A_{C7} = 0 at alpha = -1/(2*c3) = 1/(2*cos(pi/7)).
    # For Lovasz theta, M_{vv}=1, M_{uv}=0 for non-edges (diff 2,3). Choose M = I + x*A_{C7},
    # eigenvalues 1 + 2*x*c_k. To minimize max eigenvalue over k=0,1,2,3:
    # At k=0: 1 + 2x. At k=3: 1 + 2x*c3 < 1. At k=1: 1 + 2x*c1.
    # Actually for complement C_7^c, edge matrix is A_{C7^c} with eigenvalues -1 - 2*c_k.
    # For theta(C7) = 7/(1 + 1/cos(pi/7))? Wait: 7*cos(pi/7)/(1 + cos(pi/7)) = 3.317667.
    # Notice lambda_min(A_{C7}) = 2*c3 = -1.801938. theta(C7) = 7 / (1 - 2/lambda_min) = 7 / (1 + 1/cos(pi/7))!
    # Wait: the dual PSD matrix X (X_{vv} = 1/7, X_{uv}=0 on edges, X >= 0, max <J, X> = theta/7)
    # has spectrum supported on k=0 and k=+-3! Specifically X = (theta/49) * (v_0 v_0^T + ...)!
    # Let's check: X_0 = 1/7, <J, X> = theta/7 => X_hat(0) = theta/7 (Wait: DFT of row 0 of 7*X).
    # In fact, if spectrum of 7*X is supported ONLY on k=0 and k=+-3 with X_hat(0) = theta/7 and 7*X_{vv}=1:
    # Parseval: 1 = (1/7)*(X_hat(0) + 2*X_hat(3)) => X_hat(3) = (7 - theta)/2? Wait: DFT unnormalized:
    # (7*X)_{00} = 1 = (1/7) sum_k lambda_k = (1/7)(theta + 2 * lambda_3) -> Wait: lambda_0 = theta, lambda_3 = (7-theta)/2 = 1.84117!
    # Let's check if (7*X)_{0,1} = 0: (1/7)*(theta + 2*lambda_3*cos(6pi/7)) = (1/7)*(3.31767 + 2*1.84117*(-0.900969)) = (3.31767 - 3.31767)/7 = 0!
    # YES! Exact Lovasz dual p* = row 0 of 7*X has ONLY modes 0 and +-3!
    # So (p*)^{\otimes 5} has ALL its AC energy in modes with entries in {0, 3} ONLY!
    e_03 = sum(en for canon, en in by_type.items() if all(c in (0, 3) for c in canon))
    e_has3 = sum(en for canon, en in by_type.items() if 3 in canon)
    print(f"  Modes in {{0, 3}}^5 ONLY (Lovasz p* support): {100.0 * e_03 / tot_ac:6.3f}%")
    print(f"  Modes containing at least one '3': {100.0 * e_has3 / tot_ac:6.3f}%")

if __name__ == "__main__":
    analyze_d5_fourier()
