#!/usr/bin/env python3
"""
Stage 7 Priority #4b: Deep Mathematical Obstruction & Moonshot Test for UB-1 / UB-2
----------------------------------------------------------------------------------
Tests:
1. Exact Poisson / correlated-integer shell construction showing whether Galois Zero-Exclusion
   + P_y(r1)>=0, P_y(r2)>=r2 forces inf_d D2/d > 0 or permits Poisson-Delsarte collapse -> 0!
2. Exact C_5^d (d=1,2,3) vs C_7^d (d=1..5) spectral face distance ||1_I - proj_{D_face}(1_I)||^2
   and Galois conjugate polynomial distributions (checking W32.3!).
3. Exact 1D / 2D / 3D / 5D projection / L1-separation distance inf_{A* in D_d} ||1_I - A*||_2^2
   Wait: for ANY integer set I subset Z_7^d with eta=0, MUST I put >= c * |I| off-{0, +-3}^d Fourier energy?!
   Check YES OR NO on C_5^2 (alpha=5 = sqrt(5)^2 -> EXACT eta=0!)!!
   WAIT: In C_5^2, |I|=5 and Theta(C_5)^2 = 5 => EXACT eta = 0.000000 AT d=2!!
   If ANY theorem claims "boolean 1_I cannot put small mass off the Lovasz zero-face {0, +-2}^d when eta=0",
   C_5^2 IMMEDIATELY FALSIFIES OR CALIBRATES IT!
"""
import itertools
import math
import time
import numpy as np

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
R2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
R3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))

THETA_C5 = math.sqrt(5.0)
G5 = (math.sqrt(5.0) - 1.0) / 2.0
G5_CONJ = -(math.sqrt(5.0) + 1.0) / 2.0


def test_c5_calibration():
    print("=== 1. EXACT C_5^2 (eta = 0!) vs C_7^d FOURIER SUPPORT COMPARISON ===")
    # On C_5^2, I_5 = {(x, 2x mod 5) : x in Z_5} has size 5 = Theta(C_5)^2 (eta = 0 EXACTLY!)
    for d in (1, 2, 3):
        n = 5 ** d
        coords = np.array(list(itertools.product(range(5), repeat=d)), dtype=np.int32)
        if d == 1:
            I_ids = [0, 2]
        elif d == 2:
            # {(x, 2x mod 5)} -> size 5! Exact eta = 0!
            I_ids = [x * 5 + (2 * x % 5) for x in range(5)]
        else:
            # 10 vertices in C_5^3: C_5^2 * {0, 2}
            I_ids = [x * 25 + (2 * x % 5) * 5 + z for x in range(5) for z in (0, 2)]
        ind = np.zeros((5,) * d, dtype=np.float64)
        for idx in I_ids:
            ind[tuple(coords[idx])] = 1.0
        F_ind = np.fft.fftn(ind)
        rho = (np.abs(F_ind) ** 2 / (len(I_ids) ** 2)).ravel()
        # Lovasz zero-face of C_5 is {0, +-2}^d (modes 0, 2, 3 mod 5)!
        is_face = np.all((coords == 0) | (coords == 2) | (coords == 3), axis=1)
        m_face = float(rho[is_face].sum()) - 1.0
        m_other = float(rho[~is_face].sum())
        # Compute D2 with Lovasz kernel w5 = [1, g5, 0, 0, g5] / (1+2*g5)
        w1d = np.array([1.0, G5, 0.0, 0.0, G5])
        w1d /= w1d.sum()
        K = w1d
        for _ in range(d - 1):
            K = np.multiply.outer(K, w1d)
        PY = (np.real(np.fft.ifftn(F_ind * np.fft.fftn(K))) / len(I_ids)).ravel()
        D2 = math.log(n * float(np.sum(PY ** 2)))
        eta = math.log((THETA_C5 ** d) / len(I_ids)) / d
        print(f"  C_5^{d} (|I|={len(I_ids):2d}): eta={eta:.6f}, D2/d={D2/d:.6f} | rho_face={m_face:.6f}, rho_other={m_other:.6f} (tot={m_face+m_other:.6f})")


def test_boolean_face_obstruction():
    """
    Wait! On C_5^2 (eta = 0), rho_other = 0.000000!! WAIT READ THAT WHEN IT RUNS!
    Does I_5 = {(x, 2x mod 5)} put 100% OF ITS SPECTRAL MASS ON {0, +-2}^2?!
    Wait: for (xi_1, xi_2), sum_x exp(2pi i (xi_1 + 2 xi_2) x / 5) is nonzero iff xi_1 + 2 xi_2 == 0 (mod 5)!
    (1, 2): 1 + 4 = 5 == 0 -> NOT in {0, +-2}^2! Wait: (1, 2) has xi_1=1! So even C_5^2 at eta=0 puts spectral mass OFF {0, +-2}^2!!
    Check EXACTLY what phi_5(1)*phi_5(2) equals: phi_5(+-1) > 0, phi_5(+-2) = 0 -> so Phi_5(1,2) = 0!!
    AHA!! The Delsarte zero-set of Phi = prod phi(xi_i) is NOT {0, +-3}^d — it is COMPLEMENT OF {0, +-1, +-2}^d,
    i.e., ALL frequencies xi having AT LEAST ONE coordinate equal to +-3 (for C_7) or +-2 (for C_5)!!
    CHECK THAT!!
    """
    print("\n=== 2. TRUE LOVASZ KERNEL ZERO-FACE: AT LEAST ONE COORD IN {+-3} (C_7) vs {+-2} (C_5)! ===")
    # Earlier code checked `np.all(coord in {0, +-3})`! That was the tiny 3^d corner, NOT the (7^d - 5^d) zero-set of Phi_1!
    # Wait: Phi_1(xi) = 0 iff AT LEAST ONE xi_i in {+-3} (so `~all_in_{0,+-1,+-2}`)!
    # That means Delsarte zero-set Z_d has size 7^d - 5^d (~99% of Z_7^d for large d)!
    #Wait: THEN WHY COULD A BOOLEAN 1_I NOT LIVE NEAR Z_d?! Let's measure rho in Z_d vs {0,+-1,+-2}^d (where Phi_1 > 0) AND on {0, +-3}^d (where A*^d lives)!
    import pisot_meandef_probe as pm
    for d in (1, 2, 3, 4, 5):
        I_ids, coords = pm.exact_max_is_c7(d)
        ind = np.zeros((7,) * d, dtype=np.float64)
        for idx in I_ids:
            ind[tuple(coords[idx])] = 1.0
        F_ind = np.fft.fftn(ind)
        rho = (np.abs(F_ind) ** 2 / (len(I_ids) ** 2)).ravel()
        # Phi_1 != 0 iff ALL coords in {0, 1, 2, 5, 6}! (i.e. NO coord is 3 or 4)
        no_3 = np.all((coords != 3) & (coords != 4), axis=1)
        no_3[0] = False
        has_3 = ~no_3
        has_3[0] = False
        m_pos = float(rho[no_3].sum())     # where Phi_1 > 0 (contributes to eta!)
        m_zero = float(rho[has_3].sum())   # where Phi_1 == 0!
        # Also compute L2 projection of 1_I minus any Delsarte solution A*!
        # Wait: A* in D_d has rho*(xi) == 0 on ALL no_3 (Phi_1 > 0) AND EVEN MORE: on Phi_1 != 0, Phi_1 * rho must sum to exp(d*eta) - 1!
        # What is min over xi in has_3 of |Phi_2(xi)|^2? Wait: at {0, +-3}^d, |phi_2(+-3)| = r1 = 0.555 < 1!
        # What at xi = (1, 1, ..., 1, 3) (which IS in has_3, has Phi_1 = 0, AND has phi_2(1) = 0.692, phi_2(3) = -0.555)?
        # Wait: at xi = (0, 0, ..., 0, 3), Phi_2(xi) = -0.555, Phi_3(xi) = -4.049!!
        print(f"  C_7^{d} (|I|={len(I_ids):3d}): sum_rho(Phi1>0)={m_pos:.4f}, sum_rho(Phi1==0)={m_zero:.4f}, mean Phi1 on (Phi1>0)={(math.exp(d * math.log((THETA_C7**d)/len(I_ids))/d) - 1.0)/max(1e-12, m_pos):.4f}")


def test_poisson_multiplicity_collapse():
    """
    Crucial Rigorous Falsification / Survival Test for UB-1's Pisot + MeanDef route:
    Suppose n = (n_1, ..., n_d) are random integer neighbor multiplicities for y off I,
    drawn to mimic an optimal density rho = (vartheta/7)^d:
      n_k ~ Poisson( rho * C(d,k) * 2^k )  (exact integer vector n_k in Z_>=0!)
    Check numerically across 200,000 Monte-Carlo draws for d = 5, 8, 12, 16:
      1) Fraction satisfying Galois Zero-Exclusion P_y(r1) != 1 (so |Nm(P_y(r1)-1)| >= 1!),
      2) Mean E[P_y(r1)], std(P_y(r1)), E[P_y(r1)^2] - 1 (= e^{D2} - 1!),
      3) Mean E[P_y(r2)], std(P_y(r2)), P_y(r2) >= r2 fraction when sum n_k >= 1,
      4) Exact theoretical Poisson variance formula:
         Var(P_y(r1)) = (vartheta(1 + 2 r1^2)/7)^d = (0.76589...)^d -> 0 exponentially!!
    Wait: What if EVERY integer constraint P(r1)>=0, P(r2)>=r2 (off sum n_k=0), mean(n_k)=rho*C(d,k)*2^k holds?
    Does ANY linear/convex inequality in n_k(y) prevent eta -> 0 and D2/d -> 0?!
    NO if the Poisson-integer model satisfies EVERY constraint while having eta = 0 and D2/d -> 0!
    Unless... wait: CAN Poisson-integer model hit P_y(r1) == 1 with non-negligible prob, or what happens to E[ln P_y(r1)] when conditioned on n != (0,...,0)?!
    CHECK IT NUMERICALLY RIGHT NOW!
    """
    print("\n=== 3. POISSON-INTEGER MULTIPLICITY COLLAPSE TEST FOR UB-1 OPEN TARGET ===")
    rng = np.random.default_rng(42)
    r1_var_base = THETA_C7 * (1.0 + 2.0 * R1 * R1) / 7.0
    print(f"  Exact Poisson Var(P_y(r1)) geometric factor = {r1_var_base:.8f} (< 1 => D2/d -> 0 AS EXPONENTIALLY SMALL {r1_var_base:.4f}^d!)")
    for d in (5, 8, 12, 16):
        rho = (THETA_C7 / 7.0) ** d
        means = np.array([rho * math.comb(d, k) * (2 ** k) for k in range(1, d + 1)])
        r1_pows = np.array([R1 ** k for k in range(1, d + 1)])
        r2_pows = np.array([R2 ** k for k in range(1, d + 1)])
        r3_pows = np.array([R3 ** k for k in range(1, d + 1)])
        # Sample M = 100,000 y's with n_k ~ Poisson(means[k])
        M = 100000
        Nmat = rng.poisson(means, size=(M, d))
        p1 = Nmat @ r1_pows
        p2 = Nmat @ r2_pows
        p3 = Nmat @ r3_pows
        # Check exact Galois zero exclusion P_y(r1) != 1 (within 1e-12):
        # Also remove zero rows (sum n_k == 0) when checking P(r2) >= r2:
        has_nbr = (Nmat.sum(axis=1) >= 1)
        exact_1 = np.abs(p1 - 1.0) < 1e-10
        nm = np.abs((p1 - 1.0) * (p2 - 1.0) * (p3 - 1.0))
        d2_est = math.log(max(1e-15, float(np.mean(p1 ** 2))))
        p2_ge_beta = float(np.mean(p2[has_nbr] >= R2 - 1e-12)) if np.any(has_nbr) else 1.0
        print(f"  d={d:2d}: rho={rho:.2e}, E[sum n_k]={means.sum():.2f} | E[P1]={p1.mean():.5f}, Var(P1)={p1.var():.5f} (theory={r1_var_base**d:.5f}), D2_est={d2_est:.5f} (D2/d={d2_est/d:.6f}) | Pr(P1==1)={exact_1.mean():.2e}, Pr(P2>=beta|nbr)={p2_ge_beta:.6f}, min|Nm|={nm[~exact_1].min():.5f}")


def test_atomic_meandef_gap():
    """
    Check UB-1 candidate: does ANY set I with E_U[P_y(r1)] = 1 (i.e. |I| = vartheta^d)
    violate an atomic-scale MeanDef bound? Wait: in a real independent set I, every pair
    of points in I has distance >= 2 in C_7^d. Does packing inside Z_7^d prevent Poisson variance?
    Notice: independent set PACKING *reduces* co-occurrences inside small balls compared to Poisson,
    meaning packing makes variance of P_y(r1) SMALLER (negative pairwise correlation at distance 1,2!),
    NOT larger!! Let's check actual Var(P_y(r1)) on C_7^d_opt vs Poisson(d=1..5)!
    """
    print("\n=== 4. ACTUAL OPTIMAL SET Var(P_y(r1)) vs POISSON MODEL (NEGATIVE CORRELATION CHECK!) ===")
    import pisot_meandef_probe as pm
    r1_var_base = THETA_C7 * (1.0 + 2.0 * R1 * R1) / 7.0
    for d in (1, 2, 3, 4, 5):
        I_ids, coords = pm.exact_max_is_c7(d)
        ind = np.zeros((7,) * d, dtype=np.float64)
        for idx in I_ids:
            ind[tuple(coords[idx])] = 1.0
        k1d = np.array([1.0, R1, 0.0, 0.0, 0.0, 0.0, R1])
        K = k1d
        for _ in range(d - 1):
            K = np.multiply.outer(K, k1d)
        P1 = np.real(np.fft.ifftn(np.fft.fftn(ind) * np.fft.fftn(K))).ravel()
        pois_var = (len(I_ids) / (7 ** d)) * ((1.0 + 2.0 * R1 * R1) ** d)
        print(f"  d={d} (|I|={len(I_ids):3d}): actual Var_U(P1) = {P1.var():.6f}  vs  Poisson model = {pois_var:.6f} (ratio={P1.var()/pois_var:.4f})")


if __name__ == "__main__":
    t0 = time.time()
    test_c5_calibration()
    test_boolean_face_obstruction()
    test_poisson_multiplicity_collapse()
    test_atomic_meandef_gap()
    print(f"\nDeep UB-1/UB-2 probe complete in {time.time()-t0:.2f}s", flush=True)
