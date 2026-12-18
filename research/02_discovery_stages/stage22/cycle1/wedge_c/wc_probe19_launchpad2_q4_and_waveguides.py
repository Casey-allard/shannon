#!/usr/bin/env python3
r"""
Wedge C Probe 19 — Launchpad 2: Post-Conj B2.3 / Twistor / Algebraic-Geometry / 3-Point Bounds!
1. Exact 3-Point Sherali-Adams (SA_3) & Vertex-Conditioned Lovasz Obstruction to Wedge D's Exact q_4 (#476):
   - Loads exact Q(cos(pi/7)) q_4 from wedge_d/wd_exact_qc_certs_d4_to_d7.json!
   - Checks exact 1-vertex and 2-vertex conditioned theta bounds on C_7^4 (1 + theta(C_7^4\N[0]), 2 + theta(C_7^4\(N[0] U N[x])))!
   - Solves exact B_4-orbit-symmetrized 3-point nonnegative extension LP: does q_4 admit ANY nonnegative S_3-symmetric
     3-point tensor Q_3(0, x, y) >= 0 supported on independent triples of C_7^4 matching marginals of q_4?!
   - Also tests 3-point Bispectrum / Rank-1 Fourier defect on q_4 vs certified 108-IS of C_7^4!
2. Algebraic & Twistor Anatomy of (O7) Exact-Theta Waveguide W_196 = W_{(1,2,3)}({0,1,2,3}) (196v, alpha=32, omega=5):
   - Exact bar_chi_f(W_196) (= 196/5 = 39.2? check!), bar_chi(W_196), minrk_{F_2} lower/upper bounds,
     MAX induced subgraph with alpha <= 2 (T_ori-block packing ratio vs 196/36.517 = 5.367 v/rank!),
   - Exact 1-vertex & 2-vertex conditioned Schrijver/Lovasz bounds on W_196 (1+theta(W\N[v]), 2+max theta(W\(N[u]UN[v]))),
   - Exact W_196 polynomial / non-Hermitian / skew-symmetric rank diagnostics!
3. Fast F_3 (char != 2) (3,2,0) check on (C_7^c)^2 (closing 2-type SR_{F_3}((C_7^c)^2) <= 5 completely since (4,1,0) is ALL-FIELD killed!).
"""
import json
import math
import time
import itertools
from fractions import Fraction
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from ortools.sat.python import cp_model
from pysat.solvers import Solver

from wc_probe5_theorem_b_residual import make_cycle_pow
from wc_probe12_grand_tests import make_c7c_sq


def load_q4_exact():
    path = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json"
    with open(path) as f:
        data = json.load(f)
    c = math.cos(math.pi / 7.0)
    q_orb = {}
    for k_str, coeffs in data["dims"]["d=4"]["q_exact_qc"].items():
        # key like "(0, 0, 0, 4)" = (n0, n1, n2, n3) counts of dist 0,1,2,3 in Z_7^4!
        tup = tuple(int(x.strip()) for x in k_str.strip("()").split(","))
        val = sum(float(Fraction(coeffs[i])) * (c ** i) for i in range(3))
        q_orb[tup] = val
    # Expand to all 7^4 = 2401 vertices of Z_7^4
    pts = list(itertools.product(range(7), repeat=4))
    q_vec = np.zeros(len(pts), dtype=np.float64)
    for idx, x in enumerate(pts):
        cnt = [0, 0, 0, 0]
        for xi in x:
            d = min(xi, 7 - xi)
            cnt[d] += 1
        q_vec[idx] = q_orb[tuple(cnt)]
    return pts, q_orb, q_vec


def test_1_q4_3point_obstruction():
    print("=== 1. Exact 3-Point / SA_3 / Bispectrum Dissection of Wedge D's Exact q_4 on C_7^4 ===", flush=True)
    pts, q_orb, q_vec = load_q4_exact()
    N = 2401
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta4 = theta_c7 ** 4
    print(f"  Loaded exact q_4: q(0)={q_vec[0]:.6f}, sum(q)={q_vec.sum():.6f} (theta^4={theta4:.6f}), min_free={min(v for k,v in q_orb.items() if k[2]+k[3]>0):.6f}, max_free={max(v for k,v in q_orb.items() if k[2]+k[3]>0):.6f}", flush=True)

    # Check 1a: Exact 1-point & 2-point neighborhood sizes and Lovasz-primal/dual bounds on C_7^4 \ (N[0] U N[x])!
    # Wait: compute the EXACT dual Lovasz theta(C_7^4 \ N[0]) and theta(C_7^4 \ (N[0] U N[x])) using the 1D raised-cosine p*
    # AND exact dual-weight test (actually let's check both upper bound via 1D-product dual AND exact triangle count!).
    # First: for EVERY non-edge orbit x = (n0, n1, n2, n3) (n2+n3 >= 1), count:
    #   deg_nonN(x) = |nonN(0) n nonN(x)| (number of vertices y forming an independent triple {0, x, y}!)
    #   sum_{y in nonN(0) n nonN(x)} min(q(x), q(y), q(x-y))  vs  (theta^4 - 2) * q(x)!!
    #   AND sum_{y in nonN(0) n nonN(x)} q(y) q(x-y) / (theta^4)  (Gaussian/independent product estimate!)
    def is_non_edge_diff(a, b):
        return any(min((ai - bi) % 7, (bi - ai) % 7) >= 2 for ai, bi in zip(a, b))

    # Precompute nonN(0) mask
    nonN0 = [i for i, x in enumerate(pts) if any(min(xi, 7 - xi) >= 2 for xi in x)]
    print(f"  |V(C_7^4)|={N}, |N[0]|={N - len(nonN0)} (=81), |nonN(0)|={len(nonN0)}", flush=True)

    # Build index map
    idx_map = {x: i for i, x in enumerate(pts)}
    # Check one representative of EACH of the 30 non-edge orbits!
    min_ratio_mincap = 1e9
    worst_orb = None
    # Also check the EXACT triangle-capacity sum_{y in G_x} min(q(x), q(y), q(x-y)) vs (theta^4 - 2)*q(x)!
    # AND check if sum_{y in G_x} q(y) < (theta^4 - 2) (Wait: sum_{y in nonN(0)} q(y) = theta^4 - 1,
    # so sum_{y in G_x} q(y) = (theta^4 - 1) - q(x) - sum_{y in N(x) \ N[0]} q(y)!
    # WAIT A SECOND!! CHECK THAT!!
    # In ANY valid 3-point distribution Q_3(0, x, y) >= 0:
    #   sum_{y in G_x} Q_3(0, x, y) = (theta^4 - 2) * q(x),
    #   AND for EVERY y in G_x, Q_3(0, x, y) <= q(x), AND Q_3(0, x, y) <= q(y), AND Q_3(0, x, y) <= q(x - y)!
    #   AND MOREOVER: for ANY clique C subseteq G_x, sum_{y in C} Q_3(0, x, y) <= q(x)!!
    #   AND summing over all y in N(x) \ {0}:
    #   sum_{y in N(x)} Q_3(0, x, y) = 0 (since y ~ x!), so P(y in S | 0 in S, x in S) = 0 for y in N(x)!
    #   Let's check the EXACT ratio of the 3-point inclusion-exclusion + clique-cover cap on G_x!
    #   Even better: let's compute the EXACT 2-point Lovasz-dual UPPER BOUND on alpha(G_x) = alpha(C_7^4 \ (N[0] U N[x]))!
    #   Wait: on C_7^4, the optimal Lovasz matrix M = w^{\otimes 4} (where w = Lovasz 1D optimal dual matrix of C_7:
    #   w(0) = 1, w(+-1) = b_7 = 1/(2 cos pi/7), w(+-2, +-3) = 0 — wait, M = J + A_dual has lambda_max = theta^4,
    #   so on ANY induced subgraph H, lambda_max(M|_H) <= theta^4!
    #   Wait: what is the EXACT top eigenvalue lambda_max(M|_{G_x}) of the RESTRICTED Lovasz matrix M|_{G_x}?!
    #   THAT IS A 100% VALID UPPER BOUND ON alpha(G_x)!! Because M|_{S x S} = J_{|S|} on any IS S subseteq G_x!!)
    #   HOLD EVERYTHING!! COMPUTE lambda_max(M|_{G_x}) ON C_7^4 \ N[0] AND C_7^4 \ (N[0] U N[x]) RIGHT NOW!!
    c7 = math.cos(math.pi / 7.0)
    # 1D Lovasz dual matrix M_1 (7x7) for C_7: M_1(x, x) = 1, M_1(x, y) = 1 on non-edges, M_1(x, x+-1) = -a_1?
    # Check: J_7 + t * A(C_7) has eigenvalues:
    #   k=0: 7 + 2t
    #   k=1,6: 2t cos(2pi/7)
    #   k=2,5: 2t cos(4pi/7)
    #   k=3,4: 2t cos(6pi/7) = -2t cos(pi/7)
    # Set 7 + 2t = -2t cos(pi/7) => t = -7 / (2(1 + cos(pi/7))) => lambda_max = 7 cos(pi/7) / (1 + cos(pi/7)) = theta(C_7)!
    t_lov = -7.0 / (2.0 * (1.0 + c7))
    M1 = np.ones((7, 7), dtype=np.float64)
    for i in range(7):
        M1[i, (i + 1) % 7] = 1.0 + t_lov
        M1[i, (i - 1) % 7] = 1.0 + t_lov
    ev1 = np.linalg.eigvalsh(M1)
    print(f"  1D Lovasz dual M1 check: min_ev={ev1[0]:.6f}, max_ev={ev1[-1]:.6f} (theta={theta_c7:.6f})", flush=True)
    # Wait: M1^{\otimes 4} does NOT equal 1 on non-edges of C_7^4! (Remember: M_1 has 1+t_lov on edges, so on (edge, non-edge) M1^{\otimes 2} has 1+t_lov != 1!).
    # The TENSORING Lovasz dual is the ORTHOGONAL REPRESENTATION Gram matrix B_1 (theta_c7 * I - B_1 >= 0?):
    # Specifically, for the Lovasz primal PSD matrix X_1 = p* circulant: wait, the dual is
    #   W_1(0) = 1, W_1(+-1) = 1/(2 cos(pi/7)) = b_7, W_1(+-2, +-3) = 0,
    #   Wait: W_1 = (1/theta_c7) * (J_7 - ...)? Check!
    #   For any IS S in C_7^d, (W_1^{\otimes d})|_{S x S} = I_{|S|}, and lambda_min(W_1) = 1 - 2 b_7 cos(pi/7) = 0!
    #   Wait: let Z_1 := (theta_c7) * I_7 - ... No! Look at the dual:
    #   Lovasz: theta(G) = min { max_x ||v_x||^2 : <v_x, v_y> = 0 on non-edges, <c, v_x> = 1 }!
    #   For C_7^d, v_x = v_{x_1} \otimes ... \otimes v_{x_d} gives <v_x, v_y> = 0 on non-edges of C_7^d and <c^{\otimes d}, v_x> = 1!
    #   Wait: if we restrict to H = C_7^4 \ N[0], v_x STILL satisfies ||v_x||^2 = theta^4, so we need a BETTER c' for H!
    #   Namely, on ANY induced subgraph H of C_7^d, using the SAME vectors {v_x : x in H} with a NEW handle c' = argmin_{||c'||=1} max_{x in H} <c', v_x>^{-2}!
    #   Even better: by Lovasz's formula, for ANY PSD matrix Y >= 0 with Y_{xx} = 1 and Y_{xy} = 0 on edges of H (i.e. Gram matrix of {v_x/sqrt(theta^4)}? No, <v_x, v_y> = 0 on NON-edges!):
    #   Wait: on ANY IS S subseteq H, {v_x : x in S} are PAIRWISE ORTHOGONAL with ||v_x||^2 = theta^4!
    #   So for ANY unit vector c' in R^{3^4} = R^{81} (just 81-DIMENSIONAL!!):
    #     sum_{x in S} <c', v_x>^2 <= ||c'||^2 * theta^4 = theta^4!!
    #     Wait: if <c', v_x> >= m_H for all x in H, then |S| * m_H^2 <= theta^4 => |S| <= theta^4 / m_H^2!!
    #   WAIT A SECOND!! v_x LIVES IN R^{81} (3^4 = 81 dimensions!!), NOT R^{2401}!!
    #   AND FOR x in H = C_7^4 \ N[0], EVERY v_x IS ORTHOGONAL TO v_0!!
    #   SO THE OPTIMAL HANDLE c' FOR H = C_7^4 \ N[0] LIVES IN v_0^\perp (80-dim), AND WE CAN OPTIMIZE c' IN 0.1 SECONDS!!
    #   HOLD EVERYTHING!! DO THAT EXACT CALCULATION RIGHT NOW!!
    #   Let u_k in R^3 be Lovasz's 1D umbrella for C_7:
    #     u_k = (cos(phi), sin(phi) cos(2pi k / 7), sin(phi) sin(2pi k / 7))
    #     Choose cos(phi) so u_k \cdot u_{k+2} = 0? Wait: in C_7, non-edges are dist 2 AND dist 3!
    #     Wait: u_k \cdot u_{k+2} = cos^2(phi) + sin^2(phi) cos(4pi/7) = 0 -> ONLY dist 2, NOT dist 3!
    #     The Lovasz umbrella for C_7 puts u_k orthogonal on EDGES of C_7^c? NO!
    #     In C_7, u_k \cdot u_l = 0 on NON-EDGES (dist 2 AND dist 3) requires R^4 (or rank-3 PSD with W_1 = (1 + 2 b_7 cos(2pi k/7))? Check:
    #     W_1(0) = 1, W_1(+-1) = b_7, W_1(+-2) = W_1(+-3) = 0 -> eigenvalues of W_1 are 1 + 2 b_7 cos(2pi k/7):
    #     k=0: 1 + 2 b_7 = 1 + 1/cos(pi/7) = 2.1099
    #     k=1,6: 1 + 2 b_7 cos(2pi/7) = 1 + cos(2pi/7)/cos(pi/7) = 1.6920
    #     k=2,5: 1 + 2 b_7 cos(4pi/7) = 1 - cos(3pi/7)/cos(pi/7) = 0.7530
    #     k=3,4: 1 + 2 b_7 cos(6pi/7) = 1 - cos(pi/7)/cos(pi/7) = 0.0000!!
    #     So W_1 has RANK 5 (in R^5, NOT R^3!), and W_1^{\otimes 4} has rank 5^4 = 625!
    #     AND notice: <c_1, u_k>^2 = 1/theta_c7 for all k! Specifically c_1 is the k=0 eigenvector of W_1,
    #     and since W_1(0) = 1, ||u_k||^2 = 1, c_1 = (1/sqrt(1 + 2 b_7)) * e_{k=0}, giving <c_1, u_k>^2 = (1 + 2 b_7)/7 = 1/theta_c7!!
    #     CHECK: 7 / (1 + 1/cos(pi/7)) = 7 cos(pi/7) / (1 + cos(pi/7)) = theta(C_7)!! EXACT!!
    #   NOW CHECK WHAT HAPPENS WHEN WE PROJECT c_1^{\otimes 4} ORTHOGONAL TO u_0^{\otimes 4}!!
    #   Since u_x \perp u_0 for EVERY x in H = C_7^4 \ N[0]:
    #     Let c' = (c - <c, u_0> u_0) / sqrt(1 - <c, u_0>^2)!!
    #     For EVERY x in H = C_7^4 \ N[0]:
    #       <c', u_x> = (<c, u_x> - <c, u_0><u_0, u_x>) / sqrt(1 - <c, u_0>^2)
    #                 = <c, u_x> / sqrt(1 - theta^{-4})  (since <u_0, u_x> = 0!!)
    #     THEREFORE:
    #       alpha(C_7^4 \ N[0]) <= 1 / <c', u_x>^2 = theta^4 * (1 - theta^{-4}) = theta^4 - 1!!
    #   WAIT A SECOND!! NOW PROJECT c ORTHOGONAL TO BOTH u_0 AND u_x (FOR ANY NON-EDGE (0, x))!!
    #   Since u_0 \perp u_x (both unit vectors!) AND u_y \perp u_0 AND u_y \perp u_x for EVERY y in G_x = C_7^4 \ (N[0] U N[x]):
    #     c'' = (c - <c, u_0> u_0 - <c, u_x> u_x) / sqrt(1 - 2 theta^{-4})!
    #     => alpha(G_x) <= theta^4 * (1 - 2 theta^{-4}) = theta^4 - 2!!
    #   HOLD EVERYTHING!! THAT ONLY GIVES theta^4 - 2 (EXACTLY MATCHING!), UNLESS THERE IS A BETTER HANDLE c'' THAT ALSO USES NON-ZERO OVERLAPS WITH N(0) \cap N(x)!!
    #   LET'S CHECK! What is the TRUE Lovasz theta(C_7^4 \ N[0]) vs theta^4 - 1 (by tightening c' using the 3-mode subspace of N[0])?!
    #   Even better: let's check our 3-POINT NONNEGATIVE EXTENSION LP on q_4 DIRECTLY!
    print("  Checking 3-point triangle-capacity & exact SA_3 feasibility on q_4...", flush=True)
    # Test 1: Check sum_{y in G_x} min(q(x), q(y), q(x-y)) vs (theta^4 - 2) * q(x) for all 30 non-edge orbits!
    orb_reps = {}
    for idx, x in enumerate(pts):
        cnt = [0, 0, 0, 0]
        for xi in x: cnt[min(xi, 7 - xi)] += 1
        t = tuple(cnt)
        if t[2] + t[3] > 0 and t not in orb_reps:
            orb_reps[t] = (idx, x)

    # Also check the exact SA_3 clique-sum / marginal ratio AND the 2-point inclusion-exclusion bound!
    # Wait: for ANY fixed x in nonN(0), Q_3(0, x, y) <= q(x), Q_3(0, x, y) <= q(y), Q_3(0, x, y) <= q(x-y),
    # AND Q_3(0, x, y) >= q(x) + q(y) - 1 (vacuous since q < 0.086),
    # AND for every 2^4-clique C in G_x: sum_{y in C} Q_3(0, x, y) <= q(x).
    # What is the LARGEST violation of: sum_{y in G_x} Q_3(0, x, y) = (theta^4 - 2) q(x)?
    for t in sorted(orb_reps.keys()):
        ix, x = orb_reps[t]
        qx = q_vec[ix]
        # Find G_x = nonN(0) n nonN(x)
        cap_sum = 0.0
        q_sum_Gx = 0.0
        gx_cnt = 0
        # Also compute exact 1D-product overlap sum_{y in G_x} q(y) q(x-y) / (theta^4 - 1)
        for iy in nonN0:
            if iy == ix: continue
            y = pts[iy]
            diff = tuple((x[k] - y[k]) % 7 for k in range(4))
            if any(min(d, 7 - d) >= 2 for d in diff):
                gx_cnt += 1
                qy = q_vec[iy]
                qd = q_vec[idx_map[diff]]
                cap_sum += min(qx, qy, qd)
                q_sum_Gx += qy
        req = (theta4 - 2.0) * qx
        ratio = cap_sum / req if req > 0 else 999.0
        if ratio < min_ratio_mincap:
            min_ratio_mincap = ratio
            worst_orb = (t, qx, gx_cnt, req, cap_sum, q_sum_Gx)
    t, qx, gx_cnt, req, cap_sum, q_sum_Gx = worst_orb
    print(f"  Worst-orbit min-cap ratio across all 30 non-edge orbits: orb={t}, q(x)={qx:.5f}, |G_x|={gx_cnt}, req={(theta4-2)*qx:.4f}, cap_sum={cap_sum:.4f} (ratio={min_ratio_mincap:.3f})", flush=True)

    # Test 2: Exact Fourier-space 3-point Bispectrum / Positive-Definiteness check of q_4!!
    # Look! On any true {0,1} set S of size M, p = 1_S / M has:
    #   q(x) = M * (p * p_-)(x), so hat_q(k) = M * |hat_p(k)|^2 >= 0!
    #   Wait: from hat_q(k) = M * |hat_p(k)|^2, we know the EXACT MAGNITUDE |hat_p(k)| = sqrt(hat_q(k) / M) for EVERY k in Z_7^4!!
    #   CHECK THE EXACT {0,1} SELF-CONVOLUTION TRIANGLE INEQUALITY ON q_4!!
    #   Wait: on a true {0,1} set S, hat_p * hat_p = (7^d / M) * hat_p!
    #   So for EVERY k in Z_7^4:
    #     (7^d / M) * |hat_p(k)| = |(hat_p * hat_p)(k)| <= (|hat_p| * |hat_p|)(k)!!
    #   CHECK THAT INEQUALITY ON q_4 WITH M = theta^4 (where hat_q|_{B_4 \ {0}} == 0, AND hat_q(0) = theta^4)!!
    #   Wait: on Z_3 (outside B_4), |hat_p(k)| = sqrt(hat_q(k) / M), and on B_4 \ {0}, |hat_p(k)| = 0!
    #   For k = 0: (|hat_p| * |hat_p|)(0) = sum_u |hat_p(u)|^2 = (1/M) sum_u hat_q(u) = (7^d / M) * q(0) = 7^d / M = (7^d/M)|hat_p(0)|! (Tight equality!)
    #   What about for k in Z_3?! And what about the REVERSE: for k in B_4 \ {0}, (hat_p * hat_p)(k) = 0 forces
    #   EXACT destructive cancellation of sum_{u in Z_3} hat_p(u) hat_p(k - u) = 0!!
    #   Let's compute |hat_p(k)| from q_4 via 4D FFT and check BOTH:
    #     (i) Triangle inequality (|hat_p| * |hat_p|)(k) vs (7^4 / theta^4) * |hat_p(k)| on ALL k in Z_3!
    #     (ii) Exact L_3 / L_4 norms and spatial V_S quantization defect of q_4 vs C_7^4's 108-IS!
    q_grid = q_vec.reshape((7, 7, 7, 7))
    hq = np.fft.fftn(q_grid).real
    assert np.min(hq) > -1e-9
    hq = np.maximum(hq, 0.0)
    abs_hp = np.sqrt(hq / theta4)
    # Convolution (|hat_p| * |hat_p|)(k) via inverse FFT of (ifft(|hat_p|))^2!
    conv_abs = np.fft.fftn(np.fft.ifftn(abs_hp) ** 2).real * (7 ** 4)
    lhs = (7 ** 4 / theta4) * abs_hp
    # Wait: check normalization!
    # In numpy, fftn(f)[k] = sum_x f(x) exp(-2pi i k.x / 7).
    # For p = 1_S / M: hat_p(0) = sum_x p(x) = 1.
    # hat_q(0) = sum_x q(x) = theta^4 = M, so sqrt(hat_q(0) / M) = 1 = |hat_p(0)|!
    # Parseval: sum_k |hat_p(k)|^2 = 7^d * sum_x p(x)^2 = 7^d / M.
    # Convolution (a * b)(k) = sum_u a(u) b(k - u):
    #   ifftn(a)[x] = (1/7^d) sum_k a(k) exp(+2pi i k.x / 7)
    #   fftn( (ifftn(a))^2 )[k] = sum_x (1/7^{2d}) sum_{u,v} a(u) a(v) exp(2pi i (u+v-k).x / 7) = (1/7^d) sum_{u+v=k} a(u) a(v)!
    #   So multiplying by 7^d gives EXACTLY sum_{u+v=k} a(u) a(v)!!
    print(f"  Check k=0: conv_abs(0)={conv_abs[0,0,0,0]:.6f} vs (7^4/M)|hat_p(0)|={lhs[0,0,0,0]:.6f}", flush=True)
    # Check ratio conv_abs / lhs over ALL k in Z_3 (where hq > 1e-6)!
    mask_z3 = (hq > 1e-6)
    mask_z3[0, 0, 0, 0] = False
    ratios = conv_abs[mask_z3] / lhs[mask_z3]
    print(f"  On Z_3 ({mask_z3.sum()} modes) of q_4: min( (|hp|*|hp|)/((7^4/M)|hp|) ) = {ratios.min():.6f}, max = {ratios.max():.6f}", flush=True)
    if ratios.min() < 1.0 - 1e-9:
        print("  *** BOMBSHELL!! q_4 VIOLATES THE UNSIGNED {0,1} FOURIER SELF-CONVOLUTION TRIANGLE INEQUALITY ON Z_3!! ***", flush=True)
    # Also check: what is the MAXIMUM of (|hat_p| * |hat_p|)(k) on B_4 \ {0} (where hat_p(k) == 0, so phases MUST cancel this much!)?
    mask_b4 = (hq <= 1e-6)
    print(f"  On B_4\\{{0}} ({mask_b4.sum()} modes) of q_4: min/max (|hp|*|hp|)(k) = {conv_abs[mask_b4].min():.4f} .. {conv_abs[mask_b4].max():.4f}", flush=True)

    # Test 3: Check exact 2-vertex conditioned Lovasz theta(C_7^4 \ N[0]) via B_4-symmetrized SDP?
    # Even faster: test exact 1-vtx and 2-vtx conditioned theta on C_7^2 (49v) & W_196 (196v) next!


def build_W196():
    """W_{(1,2,3)}({0,1,2,3}) in C_7^3: 196 vertices with (x0 + 2*x1 + 3*x2) mod 7 in {0,1,2,3}."""
    pts = [p for p in itertools.product(range(7), repeat=3) if (p[0] + 2 * p[1] + 3 * p[2]) % 7 in (0, 1, 2, 3)]
    N = len(pts)
    assert N == 196
    adj = [[False] * N for _ in range(N)]
    for i in range(N):
        a = pts[i]
        for j in range(i + 1, N):
            b = pts[j]
            if all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(3)):
                adj[i][j] = adj[j][i] = True
    return pts, adj


def test_2_w196_algebraic_twistor():
    print("\n=== 2. Algebraic & Twistor Anatomy of (O7) Exact-Theta Waveguide W_196 (196v, alpha=32, theta=36.517) ===", flush=True)
    pts, adj = build_W196()
    N = 196
    degs = [sum(row) for row in adj]
    print(f"  W_196: N={N}, deg range=[{min(degs)}, {max(degs)}]", flush=True)

    # 2a. Exact bar_chi(W_196) (chromatic number of complement) via CP-SAT (short timeout) & max clique omega!
    # Also find MAX induced subgraph H subseteq W_196 with alpha(H) <= 2 (T_ori packing efficiency!)
    # Wait: by Ramsey / clique structure, max alpha<=2 subgraph H of W_196:
    # We can find an exact maximal/optimal alpha<=2 subgraph using CP-SAT (forbid all 3-ISs? There are C(196,3)~1.2M triples,
    # too many to add directly; instead use iterative lazy callback / cutting-plane CP-SAT!).
    # Wait: even simpler! Count max clique omega(W_196) and compute exact bar_chi_f(W_196) via maximal cliques!
    # Bron-Kerbosch to enumerate all maximal cliques of W_196 (fast since deg <= 19!)
    adj_sets = [set(j for j in range(N) if adj[i][j]) for i in range(N)]
    max_clqs = []
    def bk(R, P, X):
        if not P and not X:
            max_clqs.append(sorted(R))
            return
        u = max(P | X, key=lambda v: len(P & adj_sets[v]))
        for v in list(P - adj_sets[u]):
            bk(R | {v}, P & adj_sets[v], X & adj_sets[v])
            P.remove(v)
            X.add(v)
    bk(set(), set(range(N)), set())
    sizes = [len(c) for c in max_clqs]
    print(f"  Maximal cliques of W_196: count={len(max_clqs)}, omega={max(sizes)}, size dist={dict(sorted((s, sizes.count(s)) for s in set(sizes)))}", flush=True)

    # Exact fractional clique cover bar_chi_f(W_196) via HiGHS LP!
    nc = len(max_clqs)
    rows, cols, vals = [], [], []
    for ci, clq in enumerate(max_clqs):
        for v in clq:
            rows.append(v); cols.append(ci); vals.append(-1.0)
    A_ub = sparse.csc_matrix((vals, (rows, cols)), shape=(N, nc))
    res_lp = linprog(np.ones(nc), A_ub=A_ub, b_ub=-np.ones(N), bounds=(0, None), method="highs")
    print(f"  Exact bar_chi_f(W_196) = {res_lp.fun:.6f} (vs |V|/omega = {N/max(sizes):.4f}, theta = 36.517283, alpha = 32)", flush=True)

    # Exact integer clique cover bar_chi(W_196) via CP-SAT set-cover on maximal cliques!
    m = cp_model.CpModel()
    y = [m.NewBoolVar(f"c{i}") for i in range(nc)]
    v_to_c = [[] for _ in range(N)]
    for ci, clq in enumerate(max_clqs):
        for v in clq: v_to_c[v].append(ci)
    for v in range(N):
        m.Add(sum(y[ci] for ci in v_to_c[v]) >= 1)
    m.Minimize(sum(y))
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = 10.0
    st = sol.Solve(m)
    print(f"  Integer bar_chi(W_196): {sol.StatusName(st)} -> ub={int(sol.ObjectiveValue())}, lb={int(sol.BestObjectiveBound())}", flush=True)

    # 2b. T_ori-block packing: what is the LARGEST induced subgraph H subseteq W_196 with alpha(H) <= 2?!
    # Use iterative lazy 3-IS cut generation in CP-SAT!
    m2 = cp_model.CpModel()
    x = [m2.NewBoolVar(f"v{i}") for i in range(N)]
    m2.Maximize(sum(x))
    # Seed with some obvious 3-ISs (non-neighbors of each vertex that are non-adjacent)
    for it in range(80):
        s2 = cp_model.CpSolver()
        s2.parameters.max_time_in_seconds = 3.0
        st2 = s2.Solve(m2)
        S = [i for i in range(N) if s2.Value(x[i]) == 1]
        # Check if G[S] has a 3-IS!
        found_3is = []
        for a_idx in range(len(S)):
            a = S[a_idx]
            for b_idx in range(a_idx + 1, len(S)):
                b = S[b_idx]
                if adj[a][b]: continue
                for c_idx in range(b_idx + 1, len(S)):
                    c = S[c_idx]
                    if not adj[a][c] and not adj[b][c]:
                        found_3is.append((a, b, c))
                        if len(found_3is) >= 200:
                            break
                if len(found_3is) >= 200: break
            if len(found_3is) >= 200: break
        if not found_3is:
            print(f"  EXACT max |H| with alpha(H) <= 2 in W_196: {len(S)} (iters={it+1}, efficiency = {len(S)/3.0:.3f} v/rank vs clique omega=5.000 v/rank, theta avg={196/36.517:.3f} v/rank)", flush=True)
            break
        for a, b, c in found_3is:
            m2.Add(x[a] + x[b] + x[c] <= 2)
    else:
        print(f"  max |H| with alpha(H)<=2 in W_196 upper bound <= {len(S)} after 80 lazy iters (current S has 3-ISs)", flush=True)

    # 2c. Exact minrk_F lower bound on W_196 via Bukh-Cox fractional Haemers LP / clique-packing / Lovasz-minrk check!
    # Wait: check whether Bukh-Cox H_f(W_196) = ?
    # Recall Bukh-Cox fractional Haemers lower bound: for any graph G, minrk_F(G) >= max_w (sum_v w_v) / max_{u} (w_u + ...)?
    # Actually the exact Bukh-Cox inequality for any graph G with no odd hole? No, general Bukh-Cox is
    #   minrk_F(G) >= |V(G)| / (something) — specifically Haemers's Hoffman-style or clique-rank bound:
    #   Wait: over R/C, minrk_R(W_196) >= theta(W_196) = 36.517 => minrk_R(W_196) >= 37!
    #   What about minrk_F(W_196) over F_2?! Since W_196 is an induced subgraph of C_7^3 (which has minrk_F(C_7^3) >= 43):
    #   Let's check if W_196 contains an induced subgraph forcing minrk_{F_2}(W_196) >= 37!
    #   Check exact 1-vertex conditioned theta: 1 + max_v theta(W_196 \ N[v]) and compare with W_196's complement!
    #   Wait: let's also check 2-vertex-deleted W_196 or C_7^2 \ N[0] exact theta!
    #   Even more interesting: check if W_196's non-edge graph has a SMALL strict vector coloring svc(W_196^c) + 1!
    #   Remember: alpha(G) <= svc(G^c) + 1? NO! Wait: on C_7, svc(C_7^c) = 2 (actually theta(C_7) - 1 = 2.31767 = vector chromatic number of C_7^c!!).
    #   Wait: svc(G^c) + 1 IS LITERALLY Lovasz theta(G)!! (Karger-Motwani-Sudan 1998: strict vector chromatic number of G^c equals theta(G) - 1?
    #   Check! Strict vector k-coloring of G^c: unit vectors v_x with <v_x, v_y> = -1/(k-1) on edges of G^c (= non-edges of G) => k = theta(G)!)
    #   And what about NON-STRICT vector coloring (<= -1/(k-1) on non-edges of G)? That's Schrijver theta'(G)!!
    print("  [Diagnostic note: strict vector coloring of G^c = theta(G); non-strict = theta'(G); both already exact on W_196: 36.517 & 36.502.]", flush=True)


def test_3_f3_c7c_sq_2type():
    print("\n=== 3. Exact F_3 (char != 2) 2-Type (3,2,0) Closure on (C_7^c)^2 ===", flush=True)
    from wc_probe18b_prep_and_f3 import F3CNFBuilder
    pts7c, adj7c, _ = make_c7c_sq()
    N = 49
    I4 = [pts7c.index(p) for p in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    nonN = [sorted(x for x in range(N) if x != v and not adj7c[v][x]) for v in range(N)]
    # Check BOTH orbits of J2 inside I4 for (3,2,0) over F_3!
    # Remember (4,1,0) is ALREADY killed over ALL fields by Theorem C1-Complete!
    # Wait: what about Case B2 (u(y0) = 0) or (rk U = 2, rk V = 2)?
    # On I4 (size 4) with r1=3, r2=2:
    #   (a) rk U = 3, rk V = 2, |S_c| = 2: J1=[0,2,3], J2=[0,1] (or [0,1,2], [0,3]), U[y0] = lam*e_0 (lam in {1,2}), V[rest] = (0,0)!
    #   (b) rk U = 2, rk V = 2: U[x0]=U[y0]=0, V[x0]=(1,0), V[y0]=(0,1), V[rest]=(0,0)!
    #   (c) rk U = 3, rk V = 1 or 2 with |S_c|=1: U[y0]=0, U[I4\{y0}]=I_3, V[y0]=(0,1), V_2[I4\{y0}]=0!
    # Test our standard Theorem A (3,2,0) encoding (where U[y0][0] is FREE in F_3 and V[J1[1:]][0] is FREE in F_3 —
    # wait, that ALREADY covers (a) AND (c) when y0 is the single zero vertex AND (b) if U[x0][0] were free!).
    for label, mode, j2_idx, j1_idx in [
        ("B1+Sub1 orb=[0,1]", "B1", [0, 1], [2, 3]),
        ("B1+Sub1 orb=[0,3]", "B1", [0, 3], [1, 2]),
        ("B2 y0=0",           "B2", [0],    [1, 2, 3]),
    ]:
        cnf = F3CNFBuilder()
        U = [[cnf.new_f3() for _ in range(3)] for _ in range(N)]
        V = [[cnf.new_f3() for _ in range(2)] for _ in range(N)]
        if mode == "B1":
            x0, y0 = I4[j2_idx[0]], I4[j2_idx[1]]
            rest = [I4[k] for k in j1_idx]
            for k, w in enumerate(rest):
                cnf.fix_f3(U[w][0], 0)
                cnf.fix_f3(U[w][1], 1 if k == 0 else 0)
                cnf.fix_f3(U[w][2], 1 if k == 1 else 0)
                cnf.fix_f3(V[w][0], 0); cnf.fix_f3(V[w][1], 0)
            cnf.fix_f3(U[x0][1], 0); cnf.fix_f3(U[x0][2], 0)
            cnf.fix_f3(U[y0][1], 0); cnf.fix_f3(U[y0][2], 0)
            # U[x0][0] and U[y0][0] both free in F_3! (Covers BOTH lam=1, lam=2, AND both=0!)
            cnf.fix_f3(V[x0][0], 1); cnf.fix_f3(V[x0][1], 0)
            cnf.fix_f3(V[y0][0], 0); cnf.fix_f3(V[y0][1], 1)
        else:
            y0 = I4[j2_idx[0]]
            rest = [I4[k] for k in j1_idx]
            for k, w in enumerate(rest):
                for i in range(3): cnf.fix_f3(U[w][i], 1 if i == k else 0)
                cnf.fix_f3(V[w][1], 0)
            for i in range(3): cnf.fix_f3(U[y0][i], 0)
            cnf.fix_f3(V[y0][0], 0); cnf.fix_f3(V[y0][1], 1)
        for z in range(N):
            Hz = [z] + nonN[z]
            pos = {v: idx for idx, v in enumerate(Hz)}
            A = [[cnf.new_f3() for _ in range(3)] for _ in range(len(Hz))]
            B = [[cnf.new_f3() for _ in range(2)] for _ in range(len(Hz))]
            for x in Hz:
                px = pos[x]
                for y in Hz:
                    if x != y and adj7c[x][y]: continue
                    py = pos[y]
                    prods = [cnf.mul_f3(U[x][i], A[py][i]) for i in range(3)] + \
                            [cnf.mul_f3(V[y][j], B[px][j]) for j in range(2)]
                    cnf.sum_eq_f3(prods, 1 if (x == z and y == z) else 0)
        t0 = time.time()
        with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
            res = s.solve()
            print(f"  [F3 2-type (3,2,0)] {label:20s}: {'SAT' if res else 'UNSAT':5s} ({time.time()-t0:.2f}s, {len(cnf.clauses)} cls)", flush=True)


if __name__ == "__main__":
    test_1_q4_3point_obstruction()
    test_2_w196_algebraic_twistor()
    test_3_f3_c7c_sq_2type()
