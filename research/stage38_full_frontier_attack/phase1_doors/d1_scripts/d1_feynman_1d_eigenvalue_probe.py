r"""
Stage 38 Phase 1 — Door 1 (`D1+4` Flagship):
EXACT Bipartite-K_{2,2} Feynman Diagram Decomposition & 1D Tensor-Eigenvalue Analysis
of the Gibbs-Flat `Las_2` Moment Matrix M_2(lam) on C_5^n and C_7^n!

Inspects:
1. Exact `q_degs_at_crit` from `d1_las2_n4_and_las3_c7sq.json` (which degrees drive the negative eigenvalue?).
2. Exact 1D Kronecker-factor eigenvalues of EVERY bipartite-K_{2,2} diagram (2-eta, 3-eta, 4-eta)
   and the exact FULL 4-point cross-kernel K_4^{(1)}(k) = sum_c e^{ikc} Gtil(c+h2-h1)...Gtil(c-h2+h1)
   vs. the diagonal scale r_1^2!
3. EXACT TEST OF THE CRUCIAL CONGRUENCE:
   Why did lam_max^(2)(C_7^n) drop 0.737 -> 0.607 -> 0.535 -> 0.463 (and C_5^n drop 0.809 -> 0.712 -> 0.654 -> 0.607)?
   Wait: check the FULL spectrum of the 1D pair operator T_pair^{(1)}(k; lam) AND check whether
   the negative eigenvalue is driven by an EXPONENTIALLY GROWING 1D ratio (> 1)^n OR a bounded constant!
"""
import json
import math
import os
import numpy as np
from d1_gibbs_flat_las2_exact import build_Gtil_odd_cycle


def inspect_n4_json():
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "d1_las2_n4_and_las3_c7sq.json")
    with open(p, encoding="utf-8") as f:
        d = json.load(f)
    print("=== [1] EXACT DEGREE DECOMPOSITION OF CRITICAL EIGENVECTOR (C_7^3 vs C_7^4) ===")
    for tag in ["C_7^3_anatomy", "C_7^4_targeted"]:
        print(f"\n--- {tag} ---")
        for row in d[tag]["orbits"]:
            qd = row["q_degs_at_crit"]
            tot = sum(qd)
            print(
                f"  k={str(row['k']):14s}: lam_max={row['lam_max']:.6f} | "
                f"d0={qd[0]:+.2e} d1={qd[1]:+.2e} d2={qd[2]:+.2e} d3={qd[3]:+.2e} d4={qd[4]:+.2e} | sum={tot:+.2e} | "
                f"w_sing={row['w_sing']:.4f} w_pairs={row['w_pairs']:.4f}"
            )


def analyze_1d_feynman_operators(q):
    """
    Recall Gtil_n(u) = 1 - eta^{otimes n}(u) for u != 0, and Gtil_n(0) = 0!
    Wait: CAREFUL!!
    Gtil_n(u) = 1 - eta^{otimes n}(u) holds for EVERY u in Z_q^n INCLUDING u = 0 (since eta(0) = 1 => eta^{otimes n}(0) = 1 => 1 - 1 = 0)!!
    WAIT A SECOND!! STOP AND VERIFY THAT!!
      eta1(0) = 1, eta1(+-1) = 1 => eta^{otimes n}(u) = 1 on ALL u in {0, +-1}^n (BOTH diagonal 0 AND all edges!)
      => Gtil_n(u) = 1 - eta^{otimes n}(u) IS EXACT ON ALL OF Z_q^n WITH ZERO DELTA CORRECTION!!

    THEREFORE, EVERY SINGLE PRODUCT OF Gtil_n FACTORS IS AN EXACT LINEAR COMBINATION OF PURE TENSOR PRODUCTS OF 1D MATRICES!!
    Let's compute the EXACT 1D matrices for EVERY bipartite-K_{2,2} diagram and check their EXACT spectra vs r_1^2!
    """
    Gtil1, eta1, r1, th, g = build_Gtil_odd_cycle(q, 1)
    # Wait: verify eta1 on all q points
    print(f"\n=== [2] EXACT 1D FEYNMAN DIAGRAM OPERATORS ON C_{q} (r1={r1:.6f}, r1^2={r1**2:.6f}, th={th:.6f}, 1-g={1-g:.6f}) ===")
    print(f"  eta1 = {np.round(eta1, 6)}")
    print(f"  Gtil1 = 1 - eta1 = {np.round(Gtil1, 6)}")

    # Compute the 4-edge 1D pure-eta 4-cycle matrix on Z_q (indexed by h1, h2 in 0..q-1):
    #   K4_eta(k)[h1, h2] = r1^4 * sum_{c=0}^{q-1} e^{2pi i k c / q} * eta(c+h2-h1)*eta(c-h2-h1)*eta(c+h2+h1)*eta(c-h2+h1)
    # Note: in M_2, we index unordered pairs {h, -h} (symmetrized over +-h)!
    # Symmetrizing over h1 <-> -h1 and h2 <-> -h2 corresponds to projecting onto EVEN functions of h!
    # Wait: the normalization of an unordered pair {h, -h} vs ordered (h, -h) is 1/sqrt(2) per pair,
    # Wait: in M_2, each unordered pair {h, -h} appears ONCE, so sum_{h1, h2 in H_half} = (1/4) sum_{h1, h2 != 0}!
    # Actually, let's build the exact EVEN subspace basis of Z_q: e_0, (e_1+e_{q-1})/sqrt(2), ...
    # On the even subspace (size (q+1)/2), the map h1, h2 in H_half gets an extra factor of 2 in the sum?
    # Let's check exact norm by computing on Z_q directly:
    # For an operator A on V_even of dim (q+1)/2:
    #   If A_full[h1, h2] is even in h1 and even in h2:
    #   On unordered pairs H_half (size (q-1)/2, omitting h=0):
    #   Wait: if we just test A_full restricted to even functions v(-h) = v(h), its eigenvalues are the EXACT eigenvalues
    #   of the matrix on H_half multiplied by 2 (except h=0)! Wait: for n dimensions, restricting to
    #   v(-h) = v(h) ONLY imposes global -h == h (one Z_2 factor, factor 2, NOT 2^n!!).
    #   On Z_q^n, the unordered pair space has dimension (q^n - 1)/2, which is HALF of Z_q^n (just global evenness v(-h) = v(h))!
    #   OH!! THAT MEANS FOR A PURE KRONECKER PRODUCT A_1^{otimes n} ON Z_q^n:
    #     Its eigenvalues on the globally-even space {v(-h) = v(h)} are SIMPLY ALL n-FOLD PRODUCTS
    #     of 1D eigenvalues (from BOTH even AND odd 1D eigenspaces, as long as the product of parities is EVEN!)!!
    #   CHECK THAT!! If u_1 is odd (u_1(-h)=-u_1(h)) and u_2 is odd, then u_1 \otimes u_2 is GLOBALLY EVEN!
    #   AND the only missing factor is a global 1/2 (NOT (1/2)^n!!) because {h, -h} identifies h with -h globally!
    #   WAIT A SECOND!! CHECK THAT FACTOR OF 2!!
    #   For fixed h1, h2 in H_half (each represents ONE unordered pair):
    #     M_pair[h1, h2] = A_full[h1, h2] (since A_full is ALREADY symmetric in h1 -> -h1 and h2 -> -h2!!).
    #   Wait: if A_full(h1, h2) is invariant under h1 -> -h1 (i.e. A_full(-h1, h2) = A_full(h1, h2)),
    #   then for ANY globally-odd vector v(-h) = -v(h), A_full v = 0!
    #   And for ANY globally-even vector v(-h) = v(h) with v(0) = 0,
    #     (A_full v)(h1) = sum_{h2 in Z_q^n} A_full(h1, h2) v(h2) = 2 * sum_{h2 in H_half} A_full(h1, h2) v(h2)!
    #   SO THE EIGENVALUES OF A_pair (on H_half) ARE EXACTLY (1/2) TIMES THE EIGENVALUES OF A_full ON THE GLOBALLY-EVEN SUBSPACE!
    #   (Wait: on Z_q^n, A_full(h1, h2) is NOT invariant under flipping a SINGLE coordinate h1_j -> -h1_j!
    #    Check! Flipping h1_1 -> -h1_1 swaps (c+h2-h1)_1 with (c+h2+h1)_1 AND (c-h2-h1)_1 with (c-h2+h1)_1!
    #    Wait: in K4_eta(k_1), the product eta(c+h2-h1)*eta(c-h2-h1)*eta(c+h2+h1)*eta(c-h2+h1) IS INVARIANT
    #    under h1_1 -> -h1_1 AND under h2_1 -> -h2_1 SEPARATELY!!
    #    HOLD EVERYTHING!! CHECK THAT!!
    #      h1 -> -h1 swaps (c+h2-h1) <-> (c+h2+h1) and (c-h2-h1) <-> (c-h2+h1)! Product is IDENTICAL!!
    #      h2 -> -h2 swaps (c+h2-h1) <-> (c-h2-h1) and (c+h2+h1) <-> (c-h2+h1)! Product is IDENTICAL!!
    #    SO EVERY 1D FACTOR K4_eta^{(1)}(k_j) ANNIHILATES ALL 1D ODD FUNCTIONS!!
    #    Its ONLY nonzero eigenvalues are on the (q+1)/2-dimensional 1D EVEN subspace, where EVERY coordinate h_j != 0
    #    gets a factor of 2 in the sum, i.e. the eigenvalue on Z_q^n is 2^{-1} times the product of the 1D Z_q eigenvalues!!
    #    WAIT: Let's double check by comparing 1D product directly against our exact n=2, 3, 4 A_4(k)!!)

    for k1 in range((q + 1) // 2):
        # 1. Pure 4-eta 4-cycle: r1^4 * sum_c cos(2pi k1 c/q) * prod_4 eta
        K4 = np.zeros((q, q), dtype=np.float64)
        # 2. Pure 3-eta path (sum of all 4 orientations = -4 * ...)
        K3 = np.zeros((q, q), dtype=np.float64)
        # 3. Full 4-edge Gtil product (1 - eta)^4 — wait: NOT a product of 1D Gtil's because Gtil_n != Gtil_1^{otimes n}!
        #    Remember Gtil_n = 1 - eta^{otimes n}, so (1 - eta^{otimes n})^4 = sum of 16 tensor products!
        #    Let's check ALL 16 terms' 1D operators:
        #      - 0-eta: 1 -> sum_c cos(kc) = q * 1_{k=0}
        #      - 1-eta: eta(c + s2*h2 + s1*h1) -> sum_c cos(kc) eta(...) = eta_hat(k) * cos(k*(s1 h1 + s2 h2))
        #      - 2-eta (disjoint, a-c & b-d): eta(c+h2-h1)*eta(c-h2+h1) -> depends on h1-h2!
        #      - 2-eta (V-shape, a-c & a-d): eta(c+h2-h1)*eta(c-h2-h1)
        #      - 3-eta (path): eta(c+h2-h1)*eta(c-h2-h1)*eta(c+h2+h1)
        #      - 4-eta (4-cycle): all 4!
        #    Wait: what about the EXTERNAL prefactors Gtil_n(2h1)*Gtil_n(2h2) = (1 - eta(2h1))(1 - eta(2h2))?!
        #    In the 4-cycle WITH external eta(2h1)*eta(2h2), that's a K_4 (6-eta) complete graph!
        K2_disj = np.zeros((q, q), dtype=np.float64)
        K2_v = np.zeros((q, q), dtype=np.float64)
        K6 = np.zeros((q, q), dtype=np.float64)
        for h1 in range(q):
            for h2 in range(q):
                s4 = s3 = s2d = s2v = 0.0
                for c in range(q):
                    cs = math.cos(2.0 * math.pi * k1 * c / q)
                    e1 = eta1[(c + h2 - h1) % q]  # a - c
                    e2 = eta1[(c - h2 - h1) % q]  # a - d
                    e3 = eta1[(c + h2 + h1) % q]  # b - c
                    e4 = eta1[(c - h2 + h1) % q]  # b - d
                    s4 += cs * e1 * e2 * e3 * e4
                    s3 += cs * (e1 * e2 * e3 + e1 * e2 * e4 + e1 * e3 * e4 + e2 * e3 * e4)
                    s2d += cs * (e1 * e4 + e2 * e3)
                    s2v += cs * (e1 * e2 + e3 * e4 + e1 * e3 + e2 * e4)
                K4[h1, h2] = (r1**4) * s4
                K3[h1, h2] = -(r1**4) * s3
                K2_disj[h1, h2] = (r1**4) * s2d
                K2_v[h1, h2] = (r1**4) * s2v
                K6[h1, h2] = (r1**4) * eta1[(2 * h1) % q] * eta1[(2 * h2) % q] * s4

        # Symmetrize each (K3 is already symmetric!) and compare eigenvalues to r1^2!!
        # CAREFUL: Remember the scale of the diagonal of M_2 is lam^2 * r1^{2n}!
        # So the dimensionless ratio of a 1D operator K to the diagonal scale r1^2 is (eig(K) / r1^2)!
        # WAIT A SECOND!! Check whether the 1D operator acts on ALL q states (with sum_{h2=0}^{q-1}) -> YES!
        # Because for a vector v = u^{\otimes n} on Z_q^n, (A^{\otimes n} v) has eigenvalue prod_j eig(A_j),
        # while the diagonal r1^{2n} I has eigenvalue prod_j (r1^2)!!
        # SO ANY EIGENVALUE OF K WITH |eig(K)| > r1^2 GROWS EXPONENTIALLY RELATIVE TO THE DIAGONAL r1^{2n}!!
        print(f"  --- k1 = {k1} (diag scale r1^2 = {r1**2:.6f}) ---")
        for name, mat in [("K4 (4-cyc, +)", K4), ("K3 (3-path, -)", K3), ("K2_disj (+)", K2_disj), ("K2_V (+)", K2_v), ("K6 (K4+ext)", K6)]:
            evs = np.linalg.eigvalsh(0.5 * (mat + mat.T))
            ratios = evs / (r1**2)
            print(f"    {name:15s}: eig/r1^2 in [{ratios[0]:+.6f}, {ratios[-1]:+.6f}] (top2: {np.round(ratios[-2:], 4)}, bot2: {np.round(ratios[:2], 4)})")


def test_exact_2d_3d_4d_k4_vs_diag(q):
    """
    Wait: ALSO check the EXACT 1-overlap 3-point operator A_3(k) on Z_q!
    Remember:
      A_3(k)[h1, h2] = r1^{3n} * Gtil_n(2h1) * Gtil_n(2h2) *
        [2 cos(<k, h1-h2>) Gtil_n(2h1-2h2) + 2 cos(<k, h1+h2>) Gtil_n(2h1+2h2)]
    Expand Gtil_n(u) = 1 - eta^{otimes n}(u)!
    The pure 1-eta term (-eta(2h1-2h2)) is a convolution with eigenvalue r1^3 * (-eta_hat(p)) = -r1^2 * (1-g)^{c_3(p)}!
    Its ratio to r1^2 is -(1-g)^{c_3(p)} in [-1, +0.841] (BOUNDED <= 1 for ALL n!).
    What about the 3-eta triangle term (-eta(2h1) eta(2h2) eta(2h1-2h2)) in A_3(k)?!
    Compute its EXACT 1D operator eigenvalues / r1^2!!
    """
    _, eta1, r1, th, g = build_Gtil_odd_cycle(q, 1)
    print(f"\n=== [3] EXACT 1D 1-OVERLAP (A_3) DIAGRAM OPERATORS ON C_{q} (vs r1^2 = {r1**2:.6f}) ===")
    for k1 in range((q + 1) // 2):
        # 1-eta: -2 r1^3 cos(k(h1-h2)) eta(2h1-2h2)  (note: Wait! The factor of 2 is global, NOT 2^n!!
        # CAREFUL!! In A_3(k), there are ONLY 2 terms (h1-h2 and h1+h2) globally, NOT 2^n!
        # So for a single coordinate, the matrix is r1^3 * cos(k1(h1-h2)) * eta(2h1-2h2) WITHOUT factor 2!)
        M3_1 = np.zeros((q, q), dtype=np.complex128)
        M3_2a = np.zeros((q, q), dtype=np.complex128)
        M3_3 = np.zeros((q, q), dtype=np.complex128)
        for h1 in range(q):
            for h2 in range(q):
                ph = np.exp(2j * math.pi * k1 * (h1 - h2) / q)
                e1 = eta1[(2 * h1) % q]
                e2 = eta1[(2 * h2) % q]
                ed = eta1[(2 * h1 - 2 * h2) % q]
                M3_1[h1, h2] = -(r1**3) * ph * ed
                M3_2a[h1, h2] = +(r1**3) * ph * e1 * ed
                M3_3[h1, h2] = -(r1**3) * ph * e1 * e2 * ed
        print(f"  --- k1 = {k1} ---")
        for name, mat in [("M3_1 (-eta_d)", M3_1), ("M3_3 (-tri)", M3_3)]:
            evs = np.linalg.eigvalsh(0.5 * (mat + mat.conj().T))
            ratios = evs / (r1**2)
            print(f"    {name:15s}: eig/r1^2 in [{ratios[0]:+.6f}, {ratios[-1]:+.6f}]")


def main():
    inspect_n4_json()
    for q in [5, 7]:
        analyze_1d_feynman_operators(q)
        test_exact_2d_3d_4d_k4_vs_diag(q)


if __name__ == "__main__":
    main()
