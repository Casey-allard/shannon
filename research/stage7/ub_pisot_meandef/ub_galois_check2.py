#!/usr/bin/env python3
"""
Stage 7 Priority #4c: Exact Channel-3 Spectral Comparison (C_7 vs C_5) & Explicit Obstruction Witness
Verify:
1) On Poisson-Delsarte shell model with explicit P_y(r1) != 1 and 0 <= sum n_k <= 2^d (local P_3^d cap),
   both eta = 0 and D2(P_Y||U) -> 0 exponentially as 0.7659^d hold simultaneously, AND E[ln S_I] -> 0.
2) Compare C_7 vs C_5 Galois-conjugate channel growth on A*^d and optimal sets I_opt (d=1..5 vs d=1..3).
3) Test whether any concave/convex entropy discrepancy h(P_Y) or atomic-scale MeanDef (eta <= eps)
   can separate D_d from real sets without failing C_5^2 (where eta=0, D2=0 occurs at d=2)!
"""
import math
import numpy as np
import pisot_meandef_probe as pm

THETA_C7 = pm.THETA_C7
R1, R2, R3 = pm.R1, pm.R2, pm.R3
THETA_C5 = math.sqrt(5.0)
G5 = (math.sqrt(5.0) - 1.0) / 2.0
G5P = -(math.sqrt(5.0) + 1.0) / 2.0


def test_c5_vs_c7_channels():
    print("=== 1. EXACT GALOIS CONJUGATE DYNAMICS: C_7 (cubic) vs C_5 (quadratic) ===")
    # C_5 conjugate f_{g5'}(0) = 1 + 2 * G5P = -sqrt(5); phi_{g5'}(0,1,2) = (1 + 2 G5P cos(2pi t/5))/(-sqrt(5))
    for t in range(3):
        v = (1.0 + 2.0 * G5P * math.cos(2.0 * math.pi * t / 5.0)) / (1.0 + 2.0 * G5P)
        print(f"  C_5 conj phi_2(t={t}) = {v:+.10f}")
    # Check A*(C_5) zero face {0, +-2}^d energy in conjugate channel:
    rho_star_c5 = 0.5 * (5.0 / THETA_C5 - 1.0)  # each of +-2 modes!
    phi2_c5_2 = (1.0 + 2.0 * G5P * math.cos(4.0 * math.pi / 5.0)) / (1.0 + 2.0 * G5P)
    c5_var_growth = (THETA_C5 * (1.0 + 2.0 * G5P) / 5.0) ** 2 * (1.0 + 2.0 * rho_star_c5 * (phi2_c5_2 ** 2))
    print(f"  C_5 A* conjugate 2nd-moment growth per coord = {c5_var_growth:.8f}")

    rho_star_c7 = 0.5 * (7.0 / THETA_C7 - 1.0)
    phi2_c7_3 = (1.0 + 2.0 * R2 * math.cos(6.0 * math.pi / 7.0)) / (1.0 + 2.0 * R2)
    phi3_c7_3 = (1.0 + 2.0 * R3 * math.cos(6.0 * math.pi / 7.0)) / (1.0 + 2.0 * R3)
    c7_ch2_growth = (THETA_C7 * (1.0 + 2.0 * R2) / 7.0) ** 2 * (1.0 + 2.0 * rho_star_c7 * (phi2_c7_3 ** 2))
    c7_ch3_growth = (THETA_C7 * (1.0 + 2.0 * R3) / 7.0) ** 2 * (1.0 + 2.0 * rho_star_c7 * (phi3_c7_3 ** 2))
    print(f"  C_7 A* ch2 (beta={R2:.4f}) 2nd-moment growth = {c7_ch2_growth:.8f} (sqrt={math.sqrt(c7_ch2_growth):.8f})")
    print(f"  C_7 A* ch3 (r3={R3:.4f})   2nd-moment growth = {c7_ch3_growth:.8f} (sqrt={math.sqrt(c7_ch3_growth):.8f})")


def test_poisson_forced_exclusion_and_box_cap():
    print("\n=== 2. CONSTRAINED POISSON-INTEGER WITNESS (0 <= sum n_k <= 2^d AND P_y(r1) != 1) ===")
    rng = np.random.default_rng(123)
    for d in (5, 8, 12, 16, 20):
        rho = (THETA_C7 / 7.0) ** d
        means = np.array([rho * math.comb(d, k) * (2 ** k) for k in range(1, d + 1)])
        r1p = np.array([R1 ** k for k in range(1, d + 1)])
        r2p = np.array([R2 ** k for k in range(1, d + 1)])
        r3p = np.array([R3 ** k for k in range(1, d + 1)])
        # Draw 50,000 samples, bump n_d by +1 if |P1-1|<1e-12 or clamp sum<=2^d
        M = 50000
        Nmat = rng.poisson(means, size=(M, d))
        box_cap = 2 ** d
        over_cap = float(np.mean(Nmat.sum(axis=1) > box_cap))
        p1 = Nmat @ r1p
        hits_1 = np.abs(p1 - 1.0) < 1e-12
        if np.any(hits_1):
            Nmat[hits_1, -1] += 1
            p1 = Nmat @ r1p
        # Check KL / Rényi-2 / E[P1 ln P1] -> Wait: E_U[P1] = 1, P_Y/U = P1! So D_KL(P_Y || U) = E_U[P1 ln P1]!
        mask_pos = p1 > 0
        kl = float(np.mean(np.where(mask_pos, p1 * np.log(np.maximum(p1, 1e-30)), 0.0)))
        d2 = math.log(float(np.mean(p1 ** 2)))
        e_log_p1 = float(np.mean(np.log(np.maximum(p1[Nmat.sum(axis=1) > 0], 1e-30))))
        # Check algebraic norm across ALL non-zero samples:
        p2 = Nmat @ r2p
        p3 = Nmat @ r3p
        nm = np.abs((p1 - 1.0) * (p2 - 1.0) * (p3 - 1.0))
        print(f"  d={d:2d}: Pr(sum>2^d)={over_cap:.2e} | E[P1]={p1.mean():.6f}, D_KL/d={kl/d:.6f}, D_2/d={d2/d:.6f}, min|Nm|={nm.min():.5f}, E_{'{P_Y}'}[ln P1]/d={(float(np.mean(np.where(mask_pos, p1*np.log(np.maximum(p1,1e-30)), 0.0)))/p1.mean())/d:.6f}")


def test_atomic_meandef_c5_vs_c7():
    print("\n=== 3. ATOMIC-SCALE MEANDEF ON REAL SETS (eta vs D2/d vs entropy) ===")
    for d in (1, 2, 3, 4, 5):
        I_ids, coords = pm.exact_max_is_c7(d)
        ind = np.zeros((7,) * d, dtype=np.float64)
        for idx in I_ids:
            ind[tuple(coords[idx])] = 1.0
        w1d = np.array([1.0, R1, 0.0, 0.0, 0.0, 0.0, R1])
        w1d /= w1d.sum()
        K = w1d
        for _ in range(d - 1):
            K = np.multiply.outer(K, w1d)
        P_Y = (np.real(np.fft.ifftn(np.fft.fftn(ind) * np.fft.fftn(K))) / len(I_ids)).ravel()
        P_Y = np.maximum(P_Y, 0.0)
        nz = P_Y > 1e-15
        H_Y = -float(np.sum(P_Y[nz] * np.log(P_Y[nz])))
        D_KL = math.log(7 ** d) - H_Y
        D2 = math.log((7 ** d) * float(np.sum(P_Y ** 2)))
        eta = math.log((THETA_C7 ** d) / len(I_ids)) / d
        # Atomic MeanDef check: deficit of H(X|Y)/d below 0.309771 vs D_KL/d
        h_x_given_w = math.log(len(I_ids)) - H_Y  # Wait: H(X,Y) = H(X) + H(W) -> H(X|Y) = H(X) + H(W) - H(Y)
        H_W1 = -float(np.sum(w1d[w1d > 0] * np.log(w1d[w1d > 0])))
        H_X_given_Y = math.log(len(I_ids)) + d * H_W1 - H_Y
        c_ent = math.log(THETA_C7) + H_W1 - math.log(7.0)
        print(f"  C_7^{d} (|I|={len(I_ids):3d}): eta={eta:.6f}, D_KL/d={D_KL/d:.6f}, D2/d={D2/d:.6f}, H(X|Y)/d={H_X_given_Y/d:.6f} (C_ent={c_ent:.6f}, identity check={(c_ent - eta + D_KL/d):.6f})")


if __name__ == "__main__":
    test_c5_vs_c7_channels()
    test_poisson_forced_exclusion_and_box_cap()
    test_atomic_meandef_c5_vs_c7()
