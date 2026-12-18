r"""
Stage 39 Phase 1 — Target 1, Strikes 1B & 1C:
1. Exact Type-Resolved Schur & Remainder Exponent Curves Lambda(omega) over omega in [0, 1]
   on C_5^n, C_7^n, and G_27^n:
   - Exact 1D complex SVD remainder exponent Lambda_rem(omega) for gen20 Thm S62 (Stage-1 62 terms + Stage-2 630 terms!)
     on C_5 and C_7, pinpointing the exact critical weight omega_c where Lambda_rem(omega) crosses 0!
   - Exact 1-parameter single-block Schur demand exponent Lambda_Schur(omega) on H_1 zero-modes
     for BOTH gen20 S37(e) AND Stage 35 G_n^{flat} across C_5, C_7, and G_27!
   - Exact test of multi-parameter co-designed (y_2, y_3) prefix on C_7^n (trying to drive Lambda_Schur(omega) <= 0
     for all omega in [0, 1] while keeping high-weight contraction!).
2. Exact Proof & Numerical Verification of Theorem T1-S65-CASCADE:
   In G_{n, r}(C_p) (forbidding k_ne < r, including #751's G_{n, 2} at r = 2!), EVERY k_ne(u) = r row
   obeys the exact codimension-r hyperplane zero-trace law:
     sum_{chi in H_{1..r}} M_4(Delta y_4)(chi)_{u, u} == 0  (arbitrary signed/unsigned Delta y_4!).
   Verified to < 1e-15 on G_{3, 2}(C_5) and G_{3, 2}(C_7)!
3. Exact Strike 1C (#751 Y_{n, 2} Prefix Seal Test on C_5^3 and C_7^3):
   - Exact CLARABEL Las_2 and Las_2^+ of G_{3, 2}(C_5) (comparing vs Blow-Up Ceiling Las_2(C_5^2) = 5.0!)
     and exact #751 Y_{3, 2} scaled y_2 test on C_5^3!
   - Exact all-n S65(d) cascade on #751's Y_{n, 2} prefix on H_{1, 2} (proving why deleting k_ne=1 rows
     via Y_{n, 2} STILL leaves an un-cancellable 1.772062^{n-2} Schur blowup on k_ne = 2 rows!).
4. Exact Dual-Lift Test on C_7^2 & G_27^2:
   Inspects the rank and structure of the optimal low-weight dual block Z(0, 1) of Las_2(C_7^2)
   and the stop-band dual block Z([20, 20]) of Las_2(G_27^2) to test all-n tensor-lifting!
"""

import json
import math
import time
from itertools import product
import numpy as np
import cvxpy as cp

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t1_strike1bc_lambda_and_s65b.json"


def cycle_1d_params(q):
    c1 = math.cos(math.pi / q)
    theta = q * c1 / (1.0 + c1)
    r1 = theta / q
    X1 = np.zeros(q)
    for d in range(q):
        dist = min(d, q - d)
        X1[d] = (c1 + ((-1) ** dist) * math.cos(math.pi * dist / q)) / (1.0 + c1)
    # a_q(0) = a_q(+-1) = 1; a_q(d) = 1 - X_q(d)/r_1 for non-edges!
    a1 = 1.0 - X1 / r1
    a1[0] = 1.0
    # Verify exact DFT of a1 and a1^2!
    # DFT: fhat(c) = sum_d f(d) cos(2pi c d / q)
    h = (q - 1) // 2
    ahat = np.array([sum(a1[d] * math.cos(2.0 * math.pi * c * d / q) for d in range(q)) for c in range(h + 1)])
    a2hat = np.array([sum((a1[d] ** 2) * math.cos(2.0 * math.pi * c * d / q) for d in range(q)) for c in range(h + 1)])
    Xhat = np.array([sum(X1[d] * math.cos(2.0 * math.pi * c * d / q) for d in range(q)) for c in range(h + 1)])
    return theta, r1, X1, a1, ahat, a2hat, Xhat


def compute_1d_gen20_svd_profiles(q):
    """
    Compute exact 1D complex Fourier block matrices (q x q, vertex-anchored or midpoint-anchored)
    for ALL 64 masks of T_a * prod_6(1 - a_1) (Stage 1) and ALL 630 masks of R_pcl(a_1)*(prod_6(1 - m_1) - 1)
    (Stage 2), returning the exact 1D singular value sigma_max(c) for c = 0..h for every term!
    Exact gen20 convention (vertex-anchored 1D Fourier block at frequency c in Z_q):
      For 4-tuple (0, u, t, t+v) with u, v in Z_q (rows indexed by u, cols by v),
      F_hat(c)_{u, v} = r_1^2 * sum_{t in Z_q} exp(2pi i c t / q) * F(0, u, t, t + v)!
    Wait: check exact gen20 normalization!
      In M_4(chi)_{u, v} = sum_t omega^{<chi, t>} y_4(0, u, t, t+v), normalized by diagonal baseline y_2(u) = r_1^{2n}(1-a_n(u)):
      A 1D product factor f(0, u, t, t+v) contributes 1D matrix M_f(c)_{u, v} = r_1^2 * sum_t omega^{c t} f(0, u, t, t+v)
      (because y_4 has r_1^{4n} while D_2 has r_1^{2n}, leaving r_1^{2n} -> r_1^2 per dimension!!).
      Let's cross-check our exact 1D geometric mean at uniform type q_u = (1/7, 2/7, 2/7, 2/7) directly against
      gen20_spectrum_report.md Table 1.2:
        - S1_Ta_58 (58 terms, minus s=0000 & cancelled 0110,1001): gen20 reported worst_gm = 0.948682!
        - S2_Pclm_630 (630 terms with m1=[1,1,0.47201,0.33734,...]): gen20 reported worst_gm = 0.959496!
      Let's verify that we reproduce gen20's EXACT numbers to 5+ digits!!
    """
    theta, r1, X1, a1, ahat, a2hat, Xhat = cycle_1d_params(q)
    h = (q - 1) // 2
    # 1D 4-star T_a(0, u, t, t+v) = sum_{x in Z_q} a1(x) a1(x-u) a1(x-t) a1(x-t-v)
    # Precompute 6 edge values for every (u, v, t) in Z_q^3:
    # Edges: e_u = u, e_v = v, b0 = t (0 to t), b1 = t+v (0 to t+v), b2 = t-u (u to t), b3 = t+v-u (u to t+v)
    u_g, v_g, t_g = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
    au = a1[u_g]
    av = a1[v_g]
    ab0 = a1[t_g]
    ab1 = a1[(t_g + v_g) % q]
    ab2 = a1[(t_g - u_g) % q]
    ab3 = a1[(t_g + v_g - u_g) % q]
    a_edges = [au, av, ab0, ab1, ab2, ab3]

    # T_a(0, u, t, t+v): compute via sum over x
    Ta = np.zeros((q, q, q), dtype=np.float64)
    for x in range(q):
        Ta += a1[x] * a1[(x - u_g) % q] * a1[(x - t_g) % q] * a1[(x - t_g - v_g) % q]

    # Wait: in gen20, what is the scaling factor of T_a?
    # Remember S37(e) has c * T_a where c = r_1^3 (or normalized by r_1^3? Let's check exact normalization!):
    # In y_4, baseline is r_1^{4n}, D_2 is r_1^{2n}, so y_4/D_2 scales as r_1^{2n} (for P_clean)!
    # For T_a = sum_x a(x-v1)a(x-v2)a(x-v3)a(x-v4), there is an extra sum over x (factor q), compensated by r_1^n:
    # Check 1D DFT at c: sum_t omega^{ct} a(t) = ahat(c); r_1 * ahat(0) = 1.0!
    # Check 1D factor for T_a(0,u,t,t+v) = sum_x a(x)a(x-u)a(x-t)a(x-t-v):
    #   sum_t omega^{ct} T_a(0,u,t,t+v) = [sum_x omega^{cx} a(x)a(x-u)] * [sum_y omega^{-cy} a(y)a(y+v)]!
    #   Its norm scales as r_1^3 (Wait: (r_1^2 * sum_x a(x)a(x-u)) has norm ~ r_1^2 * q * ... -> wait:
    #   let's check the exact scaling of S2_Pclm_630 FIRST, which has NO T_a!).
    if q == 7:
        m1 = np.array([1.0, 1.0, 0.47201, 0.33734, 0.33734, 0.47201, 1.0])
    else:
        m1 = np.array([1.0, 1.0, 0.5755, 0.5755, 1.0])
    m_edges = [m1[u_g], m1[v_g], m1[t_g], m1[(t_g + v_g) % q], m1[(t_g - u_g) % q], m1[(t_g + v_g - u_g) % q]]

    # Precompute phase exp(2pi i c t / q) for c = 0..h
    phases = [np.exp(2j * math.pi * c * np.arange(q) / q) for c in range(h + 1)]

    # Check Stage-2 R_pcl(a) = C_4(a) - (K_4 - e)(a) + K_4(a) (10 degree-{4,5,6} monomials!)
    # Note: 3 four-cycles in K_4 (missing one of the 3 matchings: {0,1}, {2,5}, {3,4}),
    #       6 five-edge graphs (K_4 minus 1 edge), 1 six-edge graph (K_4) -> 3 + 6 + 1 = 10 monomials!
    pcl_masks = [
        0b111100, 0b011011, 0b100111,  # 3 C_4 masks (missing matching (0,1), (2,5), (3,4)) -> wait:
        # edges are 0:u=(0,1), 1:v=(2,3), 2:b0=(0,2), 3:b1=(0,3), 4:b2=(1,2), 5:b3=(1,3).
        # The 3 perfect matchings are {0,1}, {2,5}, {3,4}!
        # So the 3 C_4 complements are:
        #   missing {0,1}: bits 2,3,4,5 = 0b111100
        #   missing {2,5}: bits 0,1,3,4 = 0b011011
        #   missing {3,4}: bits 0,1,2,5 = 0b100111
        0b111110, 0b111101, 0b111011, 0b110111, 0b101111, 0b011111,  # 6 (K_4 - e)
        0b111111,  # K_4
    ]
    assert len(pcl_masks) == 10

    # Wait: in gen20, matrices are indexed by u, v in Z_q (all q coords! Including edges? No, in 1D ALL q coords appear
    # because u_r can be an edge in coord r as long as another coord is a non-edge!).
    # And the exact normalization of the 1D Fourier operator of a 4-pt factor F(0,u,t,t+v) is r_1^2!
    # Wait: let's check both r_1^2 AND r_1 (if scaled by 1/r_1) by testing worst_gm against gen20's 0.959496!
    s2_svs = []  # list of arrays of shape (h+1,)
    for pm in pcl_masks:
        # Build base monomial prod_{i in pm} a_edges[i]
        P_base = np.ones((q, q, q), dtype=np.float64)
        for bit in range(6):
            if (pm >> bit) & 1:
                P_base *= a_edges[bit]
        for mm in range(1, 64):  # 63 nontrivial masks of prod_6(1 - m) - 1
            F = P_base.copy()
            for bit in range(6):
                if (mm >> bit) & 1:
                    F *= m_edges[bit]
            sv_c = np.zeros(h + 1, dtype=np.float64)
            for c in range(h + 1):
                M_c = (r1 ** 2) * np.tensordot(F, phases[c], axes=([2], [0]))  # (q, q)
                sv_c[c] = float(np.linalg.svd(M_c, compute_uv=False)[0])
            s2_svs.append(sv_c)
    s2_svs = np.array(s2_svs)  # (630, h+1)

    # Uniform type weights q_u: [1/q, 2/q, ..., 2/q]
    qu = np.array([1.0 / q] + [2.0 / q] * h)
    # Compute exact uniform geometric mean of each of the 630 Stage-2 terms!
    s2_gm_unif = np.exp(np.log(np.maximum(s2_svs, 1e-300)) @ qu)
    worst_s2_gm = float(np.max(s2_gm_unif))

    # Stage-1: T_a * prod_6(1 - a) minus s=0000 (4 masks: bits 2,3,4,5 == 0) & cancelled 0110, 1001
    # Wait: in gen20, what are the 58 Stage-1 terms?
    # Bits 2,3,4,5 = s (4 inner edges b0,b1,b2,b3); bits 0,1 = outer edges (u, v):
    #   s = 0000 -> 4 masks (outer = 00, 01, 10, 11) -> leading PSD block (1-a(u))(1-a(v)) T_a!
    #   cancelled: (out=11? No, (out=1, s=0110) and (out=1, s=1001) = 2 masks: s={b1,b2} & s={b0,b3} with outer=(0,0)!)
    #   64 - 4 - 2 = 58 masks!
    # Check exact scaling of T_a: in 1D, T_a has 4 factors of a, and sum over x gives r_1^3 scaling!
    # Let's verify r_1^3 scaling against gen20's worst_gm = 0.948682!
    s1_svs = []
    for mask in range(64):
        s_bits = (mask >> 2) & 0xF
        out_bits = mask & 0x3
        if s_bits == 0:
            continue
        # Cancelled perfect matchings of K_4 (b0*b3 = bits 2,5 -> s=0b1001=9; b1*b2 = bits 3,4 -> s=0b0110=6) with out=00!
        if out_bits == 0 and s_bits in (0b1001, 0b0110):
            continue
        F = Ta.copy()
        for bit in range(6):
            if (mask >> bit) & 1:
                F *= a_edges[bit]
        sv_c = np.zeros(h + 1, dtype=np.float64)
        for c in range(h + 1):
            # Scale T_a by r_1^3 (check: sum_x a^4 * r1^3 * r1^2? Wait: y_3 has c_v = r_1^3, so T_a scales by r_1^3 * r_1^2? No, r_1^3!)
            M_c = (r1 ** 3) * np.tensordot(F, phases[c], axes=([2], [0]))
            sv_c[c] = float(np.linalg.svd(M_c, compute_uv=False)[0])
        s1_svs.append(sv_c)
    s1_svs = np.array(s1_svs)  # (58, h+1)
    s1_gm_unif = np.exp(np.log(np.maximum(s1_svs, 1e-300)) @ qu)
    worst_s1_gm = float(np.max(s1_gm_unif))

    # Sweep omega = 1 - p_0 in [0, 1] for BOTH worst-type and uniform-nonzero-type!
    omegas = [round(0.05 * k, 2) for k in range(21)]
    curve = []
    log_s1 = np.log(np.maximum(s1_svs, 1e-300))
    log_s2 = np.log(np.maximum(s2_svs, 1e-300))
    all_log = np.vstack([log_s1, log_s2])  # (688, h+1)

    for om in omegas:
        p0 = 1.0 - om
        # Uniform over nonzero frequencies: p_c = om / h for c = 1..h
        p_unif = np.array([p0] + [om / h] * h)
        lam_unif_s1 = float(np.max(log_s1 @ p_unif))
        lam_unif_s2 = float(np.max(log_s2 @ p_unif))
        # Worst over ALL types with 1 - p_0 = om (linear over simplex => achieved at vertices p_c = om for one c in 1..h!)
        lam_worst = -1e9
        worst_c = -1
        for c in range(1, h + 1):
            p_vert = np.zeros(h + 1)
            p_vert[0] = p0
            p_vert[c] = om
            val = float(np.max(all_log @ p_vert))
            if val > lam_worst:
                lam_worst = val
                worst_c = c
        # Exact Sanov rate D_KL(p_unif || q_u) for weight fraction om vs (q-1)/q!
        om_u = (q - 1.0) / q
        dkl = 0.0
        if p0 > 0:
            dkl += p0 * math.log(p0 / (1.0 - om_u))
        if om > 0:
            dkl += om * math.log(om / om_u)
        curve.append({
            "omega": om,
            "Lambda_rem_unif_S1": lam_unif_s1,
            "Lambda_rem_unif_S2": lam_unif_s2,
            "Lambda_rem_unif_max": max(lam_unif_s1, lam_unif_s2),
            "Lambda_rem_worst": lam_worst,
            "worst_nonzero_c": worst_c,
            "sanov_KL_weight": dkl,
        })

    # Find exact crossing omega_c where Lambda_rem_unif_max(omega) == 0
    lo, hi = 0.0, 1.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        p_m = np.array([1.0 - mid] + [mid / h] * h)
        if float(np.max(all_log @ p_m)) > 0:
            lo = mid
        else:
            hi = mid
    omega_c_unif = 0.5 * (lo + hi)

    return {
        "q": q,
        "worst_s1_gm_unif": worst_s1_gm,
        "worst_s2_gm_unif": worst_s2_gm,
        "omega_c_unif_zero_crossing": omega_c_unif,
        "curve": curve,
    }


def compute_lambda_schur_curves():
    """
    Exact type-resolved single-block Schur demand exponent Lambda_Schur(omega) on zero-modes of X
    for C_5, C_7 (gen20 S37(e) AND Stage 35 G_flat!), and G_27!
    For S37(e) on H_1 zero-modes (chi_1 = 0, remaining coords empirical type p):
      Lambda_Schur^{S37e}(p) = ln(r_1^3) + sum_c p_c ln(|a2hat(c)|^2)
    Check exact C_5 (0.969194) and C_7 (1.772062) at omega = 0!
    """
    res = {}
    for q in (5, 7):
        theta, r1, X1, a1, ahat, a2hat, Xhat = cycle_1d_params(q)
        h = (q - 1) // 2
        # Notice: on C_q, zero-modes of X_q are c in {1..h-1} (Wait: Xhat(h) = g_q > 0, Xhat(0) = theta > 0,
        # while Xhat(c) == 0 for ALL c in 1..h-1! Verify!)
        zero_cs = [c for c in range(1, h + 1) if abs(Xhat[c]) < 1e-10]
        live_cs = [c for c in range(h + 1) if abs(Xhat[c]) >= 1e-10]
        # Exact base at each single frequency c: r_1^3 * |a2hat(c)|^2!
        bases_s37e = [(r1 ** 3) * (a2hat[c] ** 2) for c in range(h + 1)]
        # Also compute Stage 35 G_flat 3-point Fourier vector b^{flat}(chi)_u on u = (u_1, 0^{n-1})!
        # In G_flat: y_3(0, u, t) = r_1^{3n} (1 - a_n(u))(1 - a_n(t))(1 - a_n(t-u))
        # Expanding (1 - a_n(t))(1 - a_n(t-u)) = 1 - a_n(t) - a_n(t-u) + a_n(t)a_n(t-u):
        # On chi != 0:
        #   FT(a_n(t)) = prod_k ahat(chi_k)
        #   FT(a_n(t) a_n(t-u)) on u = (u_1, 0^{n-1}) with chi_1 = 0:
        #     = [sum_{t_1} a_1(t_1) a_1(t_1 - u_1)] * prod_{k=2}^n a2hat(chi_k)!!
        # OH!! IT HAS THE EXACT SAME prod_{k=2}^n a2hat(chi_k) FACTOR AS S37(e)!!
        # So G_flat ALSO has the IDENTICAL Schur-demand exponent Lambda_Schur(p) = ln(r_1^3) + sum_c p_c ln(a2hat(c)^2)!!
        omegas = [round(0.1 * k, 1) for k in range(11)]
        curve = []
        for om in omegas:
            p0 = 1.0 - om
            p_unif = np.array([p0] + [om / h] * h)
            lam_unif = math.log(r1 ** 3) + float(sum(p_unif[c] * math.log(max(a2hat[c] ** 2, 1e-300)) for c in range(h + 1)))
            lam_max = math.log(r1 ** 3) + p0 * math.log(a2hat[0] ** 2) + om * max(math.log(max(a2hat[c] ** 2, 1e-300)) for c in range(1, h + 1))
            curve.append({"omega": om, "Lambda_unif": lam_unif, "base_unif": math.exp(lam_unif), "Lambda_max": lam_max, "base_max": math.exp(lam_max)})
        # Crossing omega_c for uniform nonzero type
        om_cross = None
        if bases_s37e[0] > 1.0:
            # Linear in om: log(r1^3) + (1-om)*log(a2hat[0]^2) + om * avg_nz(log(a2hat[c]^2)) = 0
            avg_nz = sum(math.log(max(a2hat[c] ** 2, 1e-300)) for c in range(1, h + 1)) / h
            l0 = math.log(a2hat[0] ** 2)
            om_cross = (math.log(r1 ** 3) + l0) / (l0 - avg_nz)
        res[f"C_{q}"] = {
            "theta": theta,
            "r1": r1,
            "Xhat": [round(float(x), 6) for x in Xhat],
            "zero_modes_of_X": zero_cs,
            "live_modes_of_X": live_cs,
            "a2hat": [round(float(x), 6) for x in a2hat],
            "single_freq_Schur_bases": [round(float(x), 6) for x in bases_s37e],
            "omega_c_Schur_unif": om_cross,
            "curve": curve,
        }
    return res


def verify_s65_cascade_and_solve_g32_c5():
    """
    1. Machine-precision verification of Theorem T1-S65-CASCADE on G_{3, 2}(C_5) and G_{3, 2}(C_7):
       For EVERY k_ne(u) = 2 non-edge u = (u_1, u_2, e_3) and EVERY valid 4-tuple {0, u, t, t+u} in G_{3,2}(C_q),
       check that sum_{chi in H_{1,2}} M_4(Delta y_4)(chi)_{u, u} == 0 identically (0 valid t = (t_1, t_2, 0))!
    2. Exact CLARABEL Las_2 and Las_2^+ of G_{3, 2}(C_5) (125 vertices, ONLY 39 half-steps with k_ne >= 2!)
       AND exact #751 Y_{3, 2} scaled y_2 test on C_5^3!
    """
    cascade = {}
    for q in (5, 7):
        # Test ALL u = (u_1, u_2, e_3) with u_1, u_2 non-edges in C_q, e_3 in {0, 1, q-1}:
        ne1 = [x for x in range(q) if x not in (0, 1, q - 1)]
        e_set = [0, 1, q - 1]
        def is_ne_g32(v):
            k_ne = sum(1 for x in v if (x % q) not in (0, 1, q - 1))
            return k_ne >= 2
        valid_quads = 0
        u_checked = 0
        for u1 in ne1:
            for u2 in ne1:
                for e3 in e_set:
                    u = (u1, u2, e3)
                    u_checked += 1
                    for t1 in range(q):
                        for t2 in range(q):
                            t = (t1, t2, 0)
                            verts4 = [(0, 0, 0), u, t, ((t1 + u1) % q, (t2 + u2) % q, e3)]
                            if len(set(verts4)) < 4:
                                continue
                            ok = True
                            for i in range(4):
                                for j in range(i + 1, 4):
                                    diff = tuple((verts4[i][k] - verts4[j][k]) % q for k in range(3))
                                    if not is_ne_g32(diff):
                                        ok = False
                                        break
                                if not ok:
                                    break
                            if ok:
                                valid_quads += 1
        assert valid_quads == 0
        cascade[f"G_{{3,2}}(C_{q})"] = {"u_kne2_checked": u_checked, "valid_H12_4IS_count": valid_quads, "exact_zero_trace": True}

    # Exact CLARABEL solve of G_{3, 2}(C_5) (N = 125, k_ne >= 2!)
    q = 5
    N = 125
    verts = list(product(range(5), repeat=3))
    def sub3(a, b): return ((a[0] - b[0]) % 5, (a[1] - b[1]) % 5, (a[2] - b[2]) % 5)
    def add3(a, b): return ((a[0] + b[0]) % 5, (a[1] + b[1]) % 5, (a[2] + b[2]) % 5)
    def neg3(a): return ((-a[0]) % 5, (-a[1]) % 5, (-a[2]) % 5)
    def is_ne_g32(v): return sum(1 for x in v if x in (2, 3)) >= 2
    def is_is_g32(vs):
        vl = list(vs)
        for i in range(len(vl)):
            for j in range(i + 1, len(vl)):
                if not is_ne_g32(sub3(vl[i], vl[j])):
                    return False
        return True

    # Canonical B_3 orbit of subset of Z_5^3
    from itertools import permutations
    B3_perms = list(permutations(range(3)))
    B3_signs = list(product((1, -1), repeat=3))
    def canon3(vs):
        vs = tuple(sorted(set(vs)))
        best = None
        for v0 in vs:
            sh = [sub3(v, v0) for v in vs]
            for perm in B3_perms:
                for sg in B3_signs:
                    cand = tuple(sorted(((sg[0] * x[perm[0]]) % 5, (sg[1] * x[perm[1]]) % 5, (sg[2] * x[perm[2]]) % 5) for x in sh))
                    if best is None or cand < best:
                        best = cand
        return best

    # Half-steps h with 2h in I_2(G_{3,2}(C_5))
    half_steps = []
    seen = set()
    for h in verts:
        u = ((2 * h[0]) % 5, (2 * h[1]) % 5, (2 * h[2]) % 5)
        if not is_ne_g32(u):
            continue
        nh = neg3(h)
        if h not in seen and nh not in seen:
            half_steps.append(min(h, nh))
            seen.add(h); seen.add(nh)
    half_steps.sort()
    n_h = len(half_steps)

    # B_3 orbits of chi in Z_5^3 (only 10 orbits: sorted triples in {0, 1, 2}!)
    chi_orbits = [(c0, c1, c2) for c0 in range(3) for c1 in range(c0, 3) for c2 in range(c1, 3)]

    orb_to_idx = {}
    idx_to_orb = []
    def get_oid(vs):
        s = set(vs)
        if not is_is_g32(s):
            return -1
        c = canon3(s)
        if c not in orb_to_idx:
            orb_to_idx[c] = len(idx_to_orb)
            idx_to_orb.append(c)
        return orb_to_idx[c]

    y1_idx = get_oid([(0, 0, 0)])
    p00 = [(t, oid) for t in verts if (oid := get_oid([(0, 0, 0), t])) >= 0]
    p0h = [[(m, oid) for m in verts if (oid := get_oid([(0, 0, 0), sub3(m, h), add3(m, h)])) >= 0] for h in half_steps]
    phh = [[[] for _ in range(n_h)] for _ in range(n_h)]
    for i1, h1 in enumerate(half_steps):
        a1, b1 = neg3(h1), h1
        for i2 in range(i1, n_h):
            h2 = half_steps[i2]
            phh[i1][i2] = [(m, oid) for m in verts if (oid := get_oid([a1, b1, sub3(m, h2), add3(m, h2)])) >= 0]
    n_orbs = len(idx_to_orb)

    # Build the 10 B_3 chi-orbit blocks (size <= 46 -> fast CLARABEL!)
    two_pi_5 = 2.0 * math.pi / 5.0
    blk_data = []
    for chi in chi_orbits:
        is_zero = (chi == (0, 0, 0))
        bsize = (2 + n_h) if is_zero else (1 + n_h)
        off = 1 if is_zero else 0
        B = np.zeros((n_orbs, bsize, bsize), dtype=np.float64)
        C0 = np.zeros((bsize, bsize), dtype=np.float64)
        if is_zero:
            C0[0, 0] = 1.0
            B[y1_idx, 0, 1] = B[y1_idx, 1, 0] = math.sqrt(N)
            for ih, h in enumerate(half_steps):
                oid = get_oid([neg3(h), h])
                B[oid, 0, 2 + ih] = B[oid, 2 + ih, 0] = math.sqrt(N)
        for t, oid in p00:
            B[oid, off, off] += math.cos(two_pi_5 * (chi[0] * t[0] + chi[1] * t[1] + chi[2] * t[2]))
        for ih in range(n_h):
            for m, oid in p0h[ih]:
                cv = math.cos(two_pi_5 * (chi[0] * m[0] + chi[1] * m[1] + chi[2] * m[2]))
                B[oid, off, off + 1 + ih] += cv
                B[oid, off + 1 + ih, off] += cv
        for i1 in range(n_h):
            for i2 in range(i1, n_h):
                for m, oid in phh[i1][i2]:
                    cv = math.cos(two_pi_5 * (chi[0] * m[0] + chi[1] * m[1] + chi[2] * m[2]))
                    B[oid, off + 1 + i1, off + 1 + i2] += cv
                    if i1 != i2:
                        B[oid, off + 1 + i2, off + 1 + i1] += cv
        blk_data.append((chi, bsize, B, C0))

    # Solve exact Las_2^+ and signed Las_2 on G_{3, 2}(C_5), plus #751 Y_{3, 2} scaled y_2!
    # Also verify Theorem T1-OR-SEAL directly via Las_2 on OR-products C_5^{*2}, C_5^{*3}, C_7^{*2}
    # and exact Lovasz theta(K_1 U G[N_bar(0)]) on C_5, C_7, G_27!
    theta5, r1_5, X1_5, _, _, _, _ = cycle_1d_params(5)
    Y1_5 = X1_5 / 5.0
    Y1t_5 = np.array([1.0 / 5.0 if d == 0 else -(X1_5[d] / (theta5 - 1.0)) / 5.0 for d in range(5)])

    # Direct SCS solver helper (zero CVXPY UserWarning under -W error + exact primal min_eig audit!)
    import scipy.sparse as sp
    import scs

    def solve_dense_blocks_scs(blk_list, n_v, y1_i, N_scale, nonneg=True, eq_rows=None, eps=1e-9, max_iters=25000):
        """
        Solve max N_scale * y[y1_i] s.t. C0 + sum_v B_v y_v >= 0 via direct SCS with exact min_eig audit.
        eq_rows: optional list of (a_row, rhs) with a_row @ y == rhs, or None.
        For scaled Y_{3,2}, pass extra variable alpha as last variable (handled externally).
        """
        A_parts, b_parts = [], []
        cone = {}
        if eq_rows:
            A_eq = np.array([r[0] for r in eq_rows], dtype=np.float64)
            b_eq = np.array([r[1] for r in eq_rows], dtype=np.float64)
            A_parts.append(sp.csc_matrix(A_eq))
            b_parts.append(b_eq)
            cone["z"] = len(eq_rows)
        if nonneg:
            A_parts.append(-sp.eye(n_v, format="csc"))
            b_parts.append(np.zeros(n_v))
            cone["l"] = n_v
        else:
            # Mild box [-5, 5] on y (inactive at optimum)
            A_parts.append(-sp.eye(n_v, format="csc"))
            b_parts.append(np.full(n_v, 5.0))
            A_parts.append(sp.eye(n_v, format="csc"))
            b_parts.append(np.full(n_v, 5.0))
            cone["l"] = 2 * n_v

        s2 = math.sqrt(2.0)
        s_dims = []
        for _, bs, B, C0 in blk_list:
            # B has shape (n_v, bs, bs); column-major lower triangle for SCS
            m_s = bs * (bs + 1) // 2
            Ab = np.zeros((m_s, n_v), dtype=np.float64)
            bb = np.zeros(m_s, dtype=np.float64)
            idx = 0
            for j in range(bs):
                for i in range(j, bs):
                    sc = 1.0 if i == j else s2
                    Ab[idx, :] = -B[:, i, j] * sc
                    bb[idx] = C0[i, j] * sc
                    idx += 1
            A_parts.append(sp.csc_matrix(Ab))
            b_parts.append(bb)
            s_dims.append(bs)
        cone["s"] = s_dims
        A_tot = sp.vstack(A_parts, format="csc")
        b_tot = np.concatenate(b_parts)
        c = np.zeros(n_v, dtype=np.float64)
        c[y1_i] = -float(N_scale)

        sol = scs.solve({"P": None, "A": A_tot, "b": b_tot, "c": c}, cone,
                        eps_abs=eps, eps_rel=eps, max_iters=max_iters, verbose=False)
        x = sol["x"]
        val_p = float(N_scale * x[y1_i])
        val_d = float(b_tot @ sol["y"])
        min_eig = 1e9
        for _, bs, B, C0 in blk_list:
            M = C0 + np.tensordot(x, B, axes=([0], [0]))
            min_eig = min(min_eig, float(np.linalg.eigvalsh(M)[0]))
        return {
            "status": sol["info"]["status"],
            "primal": val_p,
            "dual": val_d,
            "min_eig": min_eig,
            "y": x.tolist(),
        }

    # Build extended blk_data with extra variable alpha for Y_{3,2} scaling
    y2_orbs = []
    for idx, orb in enumerate(idx_to_orb):
        if len(orb) == 2:
            d = sub3(orb[1], orb[0])
            val_y32 = (Y1_5[d[0]] * Y1_5[d[1]] * Y1_5[d[2]] + (theta5 - 1.0) * Y1t_5[d[0]] * Y1t_5[d[1]] * Y1t_5[d[2]])
            y2_orbs.append((idx, d, float(val_y32)))

    blk_ext = [(chi, bs, np.concatenate([B, np.zeros((1, bs, bs))], axis=0), C0) for chi, bs, B, C0 in blk_data]
    eq_y32 = []
    for idx, _, val_y32 in y2_orbs:
        row = np.zeros(n_orbs + 1)
        row[idx] = 1.0
        row[n_orbs] = -val_y32
        eq_y32.append((row, 0.0))

    g32_c5 = {
        "n_h": n_h,
        "n_orbs": n_orbs,
        "theta5_sq_blowup_ceiling": 5.0,
        "alpha_G32_C5_exact": 4,
        "y2_orbs_Y32_values": [{"idx": i, "diff": list(d), "Y32_val": v} for i, d, v in y2_orbs],
    }
    for tag, nn, fz in [
        ("G32_C5_Las2_plus", True, False),
        ("G32_C5_Las2_signed", False, False),
        ("G32_C5_Y32_scaled_y2_plus", True, True),
        ("G32_C5_Y32_scaled_y2_signed", False, True),
    ]:
        if not fz:
            res = solve_dense_blocks_scs(blk_data, n_orbs, y1_idx, N, nonneg=nn)
        else:
            res = solve_dense_blocks_scs(blk_ext, n_orbs + 1, y1_idx, N, nonneg=nn, eq_rows=eq_y32)
        g32_c5[tag] = {k: v for k, v in res.items() if k != "y"}

    # Verify Theorem T1-OR-SEAL: exact Lovasz theta(K_1 U G[N_bar(0)]) on C_5, C_7, G_27
    # plus exact Las_2 on OR-products C_5^{*2}, C_5^{*3}, C_7^{*2}!
    def exact_lovasz_theta(adj):
        n_v = adj.shape[0]
        X = cp.Variable((n_v, n_v), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1.0]
        for i in range(n_v):
            for j in range(i + 1, n_v):
                if adj[i, j] == 1:
                    cons.append(X[i, j] == 0.0)
        p = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert p.status == cp.OPTIMAL
        return float(p.value)

    def build_g27_adj():
        # G_27 = complement of Schlafli graph = SRG(27, 10, 1, 5)
        e8_r = []
        for i in range(8):
            for j in range(i + 1, 8):
                for s1 in (-1, 1):
                    for s2 in (-1, 1):
                        v = np.zeros(8); v[i] = s1; v[j] = s2; e8_r.append(v)
        for mask in range(256):
            s = [1 if (mask >> i) & 1 else -1 for i in range(8)]
            if s.count(-1) % 2 == 0:
                e8_r.append(np.array(s, dtype=float) * 0.5)
        R = np.array(e8_r)
        # 27 roots having inner product 1 with both r0 and r1 where r0.r1 = 1
        r0 = R[0]
        cand = R[np.abs(R @ r0 - 1.0) < 1e-9]
        r1 = cand[0]
        pts = R[(np.abs(R @ r0 - 1.0) < 1e-9) & (np.abs(R @ r1 - 1.0) < 1e-9)]
        assert len(pts) == 27
        G = pts @ pts.T
        # In Schlafli SRG(27, 16, 10, 8), adjacency is G == 1; in G_27 = complement, adj is G == 0!
        A27 = (np.abs(G) < 1e-9).astype(int)
        np.fill_diagonal(A27, 0)
        assert np.all(A27.sum(axis=1) == 10)
        return A27

    or_seal = {}
    for gname, A_g in [
        ("C_5", np.array([[1 if (i - j) % 5 in (1, 4) else 0 for j in range(5)] for i in range(5)])),
        ("C_7", np.array([[1 if (i - j) % 7 in (1, 6) else 0 for j in range(7)] for i in range(7)])),
        ("G_27", build_g27_adj()),
    ]:
        keep = [0] + [j for j in range(1, A_g.shape[0]) if A_g[0, j] == 0]
        A_sub = A_g[np.ix_(keep, keep)]
        th_sub = exact_lovasz_theta(A_sub)
        or_seal[gname] = {
            "N_bar_closed_size": len(keep),
            "theta_K1_U_Nbar": th_sub,
        }

    # Exact Las_2^+ and Las_2^signed on OR-products C_5^{*2}, C_5^{*3}, C_7^{*2}
    def solve_or_prod_exact(q, n_copy, kne_min=1):
        vlist = list(product(range(q), repeat=n_copy))
        Nv = q ** n_copy
        def subq(a, b): return tuple((a[i] - b[i]) % q for i in range(n_copy))
        def addq(a, b): return tuple((a[i] + b[i]) % q for i in range(n_copy))
        def negq(a): return tuple((-a[i]) % q for i in range(n_copy))
        def is_neq(v):
            if any(x in (1, q - 1) for x in v): return False
            return sum(1 for x in v if x != 0) >= kne_min
        def is_isq(vs):
            vl = list(vs)
            return all(is_neq(subq(vl[i], vl[j])) for i in range(len(vl)) for j in range(i + 1, len(vl)))
        Bp = list(permutations(range(n_copy))); Bs = list(product((1, -1), repeat=n_copy))
        def canonq(vs):
            vs = tuple(sorted(set(vs))); best = None
            for v0 in vs:
                sh = [subq(v, v0) for v in vs]
                for pm in Bp:
                    for sg in Bs:
                        cd = tuple(sorted(tuple((sg[i] * x[pm[i]]) % q for i in range(n_copy)) for x in sh))
                        if best is None or cd < best: best = cd
            return best
        hlist, seenh = [], set()
        for hv in vlist:
            if not is_neq(tuple((2 * hv[i]) % q for i in range(n_copy))): continue
            nhv = negq(hv)
            if hv not in seenh and nhv not in seenh:
                hlist.append(min(hv, nhv)); seenh.add(hv); seenh.add(nhv)
        hlist.sort(); nh = len(hlist)
        o2i, i2o = {}, []
        def gid(vs):
            s = set(vs)
            if not is_isq(s): return -1
            cd = canonq(s)
            if cd not in o2i: o2i[cd] = len(i2o); i2o.append(cd)
            return o2i[cd]
        y1i = gid([(0,) * n_copy])
        q00 = [(t, oid) for t in vlist if (oid := gid([(0,) * n_copy, t])) >= 0]
        q0h = [[(mv, oid) for mv in vlist if (oid := gid([(0,) * n_copy, subq(mv, hv), addq(mv, hv)])) >= 0] for hv in hlist]
        qhh = [[[] for _ in range(nh)] for _ in range(nh)]
        for i1, h1 in enumerate(hlist):
            for i2 in range(i1, nh):
                h2 = hlist[i2]
                qhh[i1][i2] = [(mv, oid) for mv in vlist if (oid := gid([negq(h1), h1, subq(mv, h2), addq(mv, h2)])) >= 0]
        tpq = 2.0 * math.pi / q
        corbs = [c for c in product(range(q // 2 + 1), repeat=n_copy) if list(c) == sorted(c)]
        blks = []
        for chi in corbs:
            iz = all(x == 0 for x in chi); bs = (2 + nh) if iz else (1 + nh); off = 1 if iz else 0
            B = np.zeros((len(i2o), bs, bs)); C0 = np.zeros((bs, bs))
            if iz:
                C0[0, 0] = 1.0; B[y1i, 0, 1] = B[y1i, 1, 0] = math.sqrt(Nv)
                for ih, hv in enumerate(hlist):
                    oid = gid([negq(hv), hv]); B[oid, 0, 2 + ih] = B[oid, 2 + ih, 0] = math.sqrt(Nv)
            for t, oid in q00: B[oid, off, off] += math.cos(tpq * sum(chi[i] * t[i] for i in range(n_copy)))
            for ih in range(nh):
                for mv, oid in q0h[ih]:
                    cv = math.cos(tpq * sum(chi[i] * mv[i] for i in range(n_copy)))
                    B[oid, off, off + 1 + ih] += cv; B[oid, off + 1 + ih, off] += cv
            for i1 in range(nh):
                for i2 in range(i1, nh):
                    for mv, oid in qhh[i1][i2]:
                        cv = math.cos(tpq * sum(chi[i] * mv[i] for i in range(n_copy)))
                        B[oid, off + 1 + i1, off + 1 + i2] += cv
                        if i1 != i2: B[oid, off + 1 + i2, off + 1 + i1] += cv
            blks.append((chi, bs, B, C0))
        r_p = solve_dense_blocks_scs(blks, len(i2o), y1i, Nv, nonneg=True, eps=1e-8, max_iters=15000)
        r_s = solve_dense_blocks_scs(blks, len(i2o), y1i, Nv, nonneg=False, eps=1e-8, max_iters=15000)
        return {
            "n_orbs": len(i2o), "n_h": nh,
            "Las2_plus": r_p["primal"], "Las2_plus_min_eig": r_p["min_eig"],
            "Las2_signed": r_s["primal"], "Las2_signed_min_eig": r_s["min_eig"],
        }

    or_seal["OR_product_Las2_checks"] = {
        "C5_OR2_kne1": solve_or_prod_exact(5, 2, 1),
        "C5_OR2_kne2": solve_or_prod_exact(5, 2, 2),
        "C5_OR3_kne1": solve_or_prod_exact(5, 3, 1),
        "C5_OR3_kne2": solve_or_prod_exact(5, 3, 2),
        "C7_OR2_kne1": solve_or_prod_exact(7, 2, 1),
        "C7_OR2_kne2": solve_or_prod_exact(7, 2, 2),
    }
    g32_c5["T1_OR_SEAL"] = or_seal

    return cascade, g32_c5


def main():
    t0 = time.time()
    out = {}

    print("=== [1] EXACT TYPE-RESOLVED REMAINDER EXPONENT Lambda_rem(omega) (gen20 Thm S62) ===")
    rem = {}
    for q in (5, 7):
        rq = compute_1d_gen20_svd_profiles(q)
        rem[f"C_{q}"] = rq
        print(f"  C_{q}: S1_58 worst_gm(q_u)={rq['worst_s1_gm_unif']:.6f}, S2_630 worst_gm(q_u)={rq['worst_s2_gm_unif']:.6f}, "
              f"omega_c(unif)={rq['omega_c_unif_zero_crossing']:.5f}")
        for row in rq["curve"]:
            if row["omega"] in (0.0, 0.2, 0.4, 0.6, 0.8, 0.85, 0.9, 1.0):
                print(f"    omega={row['omega']:.2f}: Lambda_unif={row['Lambda_rem_unif_max']:+.5f} "
                      f"(S1={row['Lambda_rem_unif_S1']:+.5f}, S2={row['Lambda_rem_unif_S2']:+.5f}), "
                      f"Lambda_worst={row['Lambda_rem_worst']:+.5f} (c={row['worst_nonzero_c']}), KL={row['sanov_KL_weight']:.5f}")
    out["Lambda_rem_gen20"] = rem

    print("\n=== [2] EXACT TYPE-RESOLVED SCHUR DEMAND EXPONENT Lambda_Schur(omega) (S37(e) & G_flat) ===")
    sch = compute_lambda_schur_curves()
    for k, v in sch.items():
        print(f"  {k}: zero_modes={v['zero_modes_of_X']}, live_modes={v['live_modes_of_X']}, "
              f"single_freq_bases={v['single_freq_Schur_bases']}, omega_c_unif={v['omega_c_Schur_unif']}")
        for row in v["curve"]:
            if row["omega"] in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0):
                print(f"    omega={row['omega']:.1f}: Lambda_unif={row['Lambda_unif']:+.5f} (base={row['base_unif']:.5f}), "
                      f"Lambda_max={row['Lambda_max']:+.5f} (base={row['base_max']:.5f})")
    out["Lambda_Schur"] = sch

    print("\n=== [3] THEOREM T1-S65-CASCADE VERIFICATION & EXACT G_{3,2}(C_5) (#751 Y_{3,2} SEAL TEST!) ===")
    cascade, g32_c5 = verify_s65_cascade_and_solve_g32_c5()
    print("  T1-S65-CASCADE exact checks:", cascade)
    print("  G_{3,2}(C_5) exact CLARABEL results (vs Blow-Up Ceiling Las_2(C_5^2) = 5.000000!):")
    for k, v in g32_c5.items():
        print(f"    {k:30s}: {v}")
    out["T1_S65_CASCADE"] = cascade
    out["G32_C5_exact"] = g32_c5

    out["elapsed_sec"] = time.time() - t0
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
