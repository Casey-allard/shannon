import math, cmath
import numpy as np
from scipy.optimize import minimize

print("=================================================================")
print("R4B PROBE 1: Exact High-d (d=1..50) Phase Transition at alpha_c = u_1")
print("             & Level-1 Filtered Bernoulli vs E2_torus & E_raw")
print("=================================================================")

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
p1 = theta7 / 7.0
print(f"theta7 = {theta7:.8f}, u1 = {u1:.8f}, (1+2*u1)*theta7/7 = {(1+2*u1)*p1:.8f}")

# 1. Exact 1D-Gram computation for E_alpha(f) and E2_torus(f) on a single filtered spike h^{otimes d}
#    AND on a dilute filtered Bernoulli cloud f = h^{otimes d} * 1_S (density p = (theta7/7)^d)!
# Notice: For a linear filter h on Z_7 with h_hat(0) = 1:
#   f = h^{otimes d} * 1_S has:
#     E[sum f] = M = theta7^d
#     E[||f||_2^2] = M * (1/7^d) * (M + (1-p) * sum_{xi != 0} |h_hat(xi)|^2)
#                  = M * ( (p + (1-p)*||h||_2^2)... wait: exact! )
#   Let's check exact 1D Parseval for f = H * 1_S on Z_7^d (with H_hat(0)=1, H_hat(xi) = prod h_hat(xi_j)):
#     E[|1_S_hat(0)|^2] = M^2 + M(1-p) ~ M^2
#     E[|1_S_hat(xi)|^2] = M(1-p) for xi != 0
#   So E[||f||_2^2] / M = (1/7^d) * ( M + (1-p)*(sum_{xi != 0} |H_hat(xi)|^2) )
#                       = (theta7/7)^d + (1-p) * (||h||_2^2)^d - (1-p)/7^d!
#   WAIT A SECOND! If ||h||_2^2 = 1 - O(p), then for large d, E[||f||_2^2]/M -> (||h||_2^2)^d!
#   To satisfy EXACT Parseval ||f||_2^2 = M for all d, we MUST have ||h||_2^2 = 1 (i.e. sum_k |h_hat(k)|^2 = 7)!
#   Wait: for Projected Bernoulli P_{Z_Lov}(1_S), H_hat = 1 on Z_Lov, 0 on S0.
#   So H_hat is NOT a rank-1 tensor product; it is 1 - K_1^{otimes d} (a difference of TWO rank-1 tensor products)!
#   AND for ANY Level-1-feasible filter H_hat supported on Z_Lov (satisfying E[f(x)f(x+v)] = 0 for ALL v in {-1,0,1}^d \ {0}):
#   What IS the MINIMUM possible L2 distance ||H - I||_2^2 (or ||h - delta_0||_2^2) from the identity delta_0?!

# Let's compute the EXACT 1D filter h_lov (supported on {0, +-3}) AND the EXACT MINIMUM-DISTANCE
# Level-1-feasible spectrum P* in D_opt(C_7^d) to Bernoulli (P_Bern = 1 on all xi != 0)!
# Wait: for ANY Level-1-feasible spectrum P(xi) = E[|f_hat(xi)|^2] / M on Z_7^d:
#   Sum_{xi} P(xi) = 7^d (Parseval)
#   P(0) = M = theta7^d
#   Sum_{xi} P(xi) cos(2pi <xi, v>/7) = 0 for ALL v in {-1, 0, 1}^d \ {0} (3^d - 1 equations!)
#   Wait: for a 1D tensor product P(xi) = prod p1(xi_j) with p1(0) = theta7:
#     The ONLY solution to sum_k p1(k) = 7 and sum_k p1(k) cos(2pi k/7) = 0 with p1 >= 0 and p1(0) = theta7
#     IS THE UNIQUE LOVASZ SPECTRUM: p1(0) = theta7, p1(+-1) = p1(+-2) = 0, p1(+-3) = (7 - theta7)/2 = 1.8411664!
#   CHECK WHAT HAPPENS FOR A GENERAL NON-PRODUCT SPECTRUM P(xi) IN D_opt(C_7^d):
#     What is the L2 distance ||f - 1_S||_2^2 / M = (1/7^d) sum_{xi != 0} (sqrt(P(xi)) - 1)^2?!
#     Wait: EVEN BETTER! For ANY Level-1-feasible spectrum P(xi) (with sum P(xi) = 7^d, P(0)=theta7^d):
#     Apply Cauchy-Schwarz to the SINGLE 1D-edge condition sum_{xi} P(xi) (prod_j (1 + 2 cos(2pi xi_j/7))) = 7^d!
#     Wait: (1 + 2 cos(2pi k/7)) is the eigenvalue of (I + A_{C_7}), which is:
#       k=0: +3.0000
#       k=+-1: +2.2470
#       k=+-2: +0.5550
#       k=+-3: -0.8019!!
#     Let's compute the EXACT minimum ||sqrt(P) - 1||_2^2 / 7^d over ALL Level-1-feasible P in D_opt(C_7^d)!!

# WAIT A SECOND!! First let's test the EXACT single-spike energy for:
# (A) Projected Bernoulli: f_spike = delta_0 - K_1^{otimes d} (violates Level-1!)
# (B) Exact Level-1 Lovasz filter: h_lov^{otimes d} (satisfies ALL 3^d-1 Level-1 equations & Delta_Lov = 0!)
# (C) Exact 1D-edge-only filter on Z_7^d: what is E_raw and E2_torus on ALL of them?!

k1_hat = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0])
k1 = np.real(np.fft.ifft(k1_hat)) # [5/7, 0.2574, ...]

# For h_lov: p1(0)=theta7 -> on a single spike delta_0 (whose DFT is [1,1,1,1,1,1,1]),
# multiplying by sqrt(p1(k)) for k!=0 and 1 for k=0?
# Wait: E[|1_S_hat(k)|^2] = M for k!=0, and M^2 for k=0.
# So to get E[|f_hat(xi)|^2] = M * P(xi) where P(0)=M and P(xi) = prod p1(xi_j) / M?
# Check: prod_{j=1}^d p1(xi_j) has value theta7^d = M at xi=0, and at xi=(3,0,...,0) has value 1.8412 * theta7^{d-1}!
# WAIT A SECOND!! CHECK THE SCALING OF P_Lov(xi)!!
# In Lovasz tensor product, the autocorrelation of f_Lov is R_Lov(v) = prod r_1(v_j), where R_Lov(0) = M = theta7^d!
# So r_1(0) = theta7, and its DFT is p1(0) = theta7^2 / 7? No!
# In 1D: sum_{x=0}^6 R_1(x) = M^2 = theta7^2, and R_1(0) = M = theta7.
# Its DFT is R_1_hat(0) = theta7^2, R_1_hat(+-3) = (7*theta7 - theta7^2)/2 = 6.108378, R_1_hat(+-1,+-2) = 0!
# Normalize by M = theta7: P_1(0) = theta7 = 3.317667, P_1(+-3) = (7 - theta7)/2 = 1.8411664!
# Check Parseval: P_1(0) + 2 P_1(3) = 3.317667 + 3.682333 = 7.000000!
# Check adj corr: P_1(0)*1 + 2 P_1(3)*cos(6pi/7) = 3.317667 + 3.682333*(-0.900969) = 0.000000!
# NOW! For f = H * 1_S to have E[|f_hat(xi)|^2] = M * prod P_1(xi_j) (for xi != 0) and M^2 (at xi = 0):
# Since E[|1_S_hat(xi)|^2] = M (for xi != 0), we MUST set |H_hat(xi)|^2 = prod P_1(xi_j) for xi != 0, and H_hat(0) = 1!
# Wait: at xi = 0, prod P_1(0) = theta7^d, whereas H_hat(0)^2 = 1!
# So H_hat(xi) = sqrt(prod P_1(xi_j)) for xi != 0, and 1 for xi = 0!
# Let g1(x) be the 1D impulse with g1_hat = [sqrt(theta7), 0, 0, sqrt(1.8411664), sqrt(1.8411664), 0, 0]!
# Then H(x) = g1^{otimes d}(x) - ((theta7^{d/2} - 1) / 7^d)!
# Since (theta7^{d/2} - 1)/7^d = (0.2602)^d -> 0 exponentially, for EVERY x the impulse response is LITERALLY g1^{otimes d}(x)!!

p_lov_1d = np.array([theta7, 0.0, 0.0, (7.0 - theta7)/2.0, (7.0 - theta7)/2.0, 0.0, 0.0])
g1_hat = np.sqrt(p_lov_1d)
g1 = np.real(np.fft.ifft(g1_hat))
print(f"\n1D Level-1 Lovasz impulse g1 = {np.round(g1, 5)}")
print(f"  ||g1||_2^2 = {np.sum(g1**2):.6f} (EXACT 1.0!), ||g1||_4^4 = {np.sum(g1**4):.6f}, sum(g1^3) = {np.sum(g1**3):.6f}")
print(f"  ||g1^2 - g1||_2^2 = {np.sum((g1**2 - g1)**2):.6f}")

# Check exact 1D-Gram E2_torus(g1^{otimes d}) / 2^d AND E_raw(g1^{otimes d})!
# For ANY tensor-product impulse g^{otimes d}:
#   ||g^{otimes d}||_2^2 = (||g||_2^2)^d = 1.0!
#   ||(g^{otimes d})^2||_2^2 = (||g||_4^4)^d = (0.371...)^d!
#   < (g^{otimes d})^2, g^{otimes d} > = (sum g^3)^d!
#   Therefore || (g^{otimes d})^2 - g^{otimes d} ||_2^2 = (||g||_4^4)^d - 2*(sum g^3)^d + 1.0 -> 1.000000!!
#   AND WHAT ABOUT || B_d ( (g^{otimes d})^2 - g^{otimes d} ) ||_2^2 / 2^d?!
#   By tensor product:
#     || B_d (g^{otimes d}) ||_2^2 / 2^d = ( ||B_1 g||_2^2 / 2 )^d
#     || B_d ((g^2)^{otimes d}) ||_2^2 / 2^d = ( ||B_1 (g^2)||_2^2 / 2 )^d
#     < B_d (g^2), B_d g > / 2^d = ( <B_1(g^2), B_1 g> / 2 )^d!
def b1(a): return a + np.roll(a, -1)
b_g = np.sum(b1(g1)**2) / 2.0
b_g2 = np.sum(b1(g1**2)**2) / 2.0
b_cross = np.sum(b1(g1**2) * b1(g1)) / 2.0
print(f"  1D B_1 factors (/2): ||B_1 g||^2/2 = {b_g:.6f}, ||B_1(g^2)||^2/2 = {b_g2:.6f}, <B_1 g^2, B_1 g>/2 = {b_cross:.6f}")

# Wait: ||B_1 g1||^2 / 2 = 1.000000! (Because g1 has zero adj corr -> <g1, T_1 g1> = 0 => ||B_1 g1||^2 = 2 ||g1||^2 = 2!)
# SO ||B_d((g1^{otimes d})^2 - g1^{otimes d})||_2^2 / 2^d = b_g2^d - 2 * b_cross^d + 1.0^d -> 1.000000 AS d -> INF!!
print("\n=== EXACT High-d (d=1..50) Scaling of Level-1 Lovasz-Filtered Bernoulli (g1^{otimes d} * 1_S) ===")
for d in [1, 2, 5, 10, 20, 50]:
    term1_e2 = b_g2**d - 2.0*(b_cross**d) + b_g**d
    # Also Term II of E2_torus for single spike g1^{otimes d}:
    # sum_{v != 0} ||B_{perp v}(g * T_v g)||^2 / 2^d = ( ||B_1(g^2)||^2/2 + 2 * ||g * T_1 g||^2 / 2 )^d - (||B_1(g^2)||^2/2)^d
    edge_1d = np.sum((g1 * np.roll(g1, -1))**2) # for v=+1; same for v=-1 (and B_{perp v} has 0 coords so /2 from 2^d!)
    term2_e2 = (b_g2 + edge_1d)**d - (b_g2)**d
    e2_spike = term1_e2 + term2_e2
    # And E_raw for single spike + dilute pair collisions!
    e_raw_spike = (np.sum(g1**4) + 2.0*edge_1d)**d - 2.0*(np.sum(g1**3)**d) + 1.0
    print(f"  d={d:2d}: E2_torus/(2^d M) >= {e2_spike:.6f} (TermI={term1_e2:.6f}, TermII={term2_e2:.6f}), E_raw/M >= {e_raw_spike:.6f} (+ pair coll {(3*p1)**d:.2e})")

# 2. NOW CHECK THE EXACT GENERAL LOWER BOUND ON ||B_d(f^2 - f)||_2^2 / (2^d M) FOR *ANY* LEVEL-1-FEASIBLE FILTERED BERNOULLI!
# Wait: what if instead of {0, +-3}^d, we use a NON-PRODUCT Level-1-feasible spectrum P in D_opt(C_7^d) (using ALL of Z_Lov!)?
# Let's check the EXACT minimum distance from Bernoulli on D_opt(C_7^2) and D_opt(C_7^3) using a tiny convex opt!
print("\n=== Checking Closest Level-1-Feasible Spectrum P in D_opt(C_7^d) to Bernoulli (d=2, 3) ===")
# Wait: for ANY Level-1-feasible f = H * 1_S (zero adj corr: R_f(v) = 0 for ALL v in {-1,0,1}^d \ {0}, ||f||_2^2 = M):
# Look at E[ ||B_d f||_2^2 ] = 2^d M!
# Wait: WHAT IS THE MINIMUM POSSIBLE L2 DISTANCE ||B_d(f - 1_S)||_2^2 / (2^d M) over ALL Level-1-feasible f = H * 1_S?!
# By Parseval: ||B_d(f - 1_S)||_2^2 / (2^d M) = (1/(2^d * 7^d)) * sum_{xi != 0} |B_d_hat(xi)|^2 * |H_hat(xi) - 1|^2!
# Notice that since |H_hat(xi)|^2 = P(xi) (subject to P in D_opt(C_7^d)), choosing H_hat(xi) = +sqrt(P(xi)) minimizes |H_hat(xi) - 1|^2!
# Wait: CHECK IF WE CAN BOUND (1/(2^d * 7^d)) sum_{xi != 0} |B_d_hat(xi)|^2 (sqrt(P(xi)) - 1)^2 BELOW BY A CONSTANT > 0 FOR ALL d?!
# HOLD EVERYTHING!! COMPUTE IT BY CAUCHY-SCHWARZ!!
# For ANY P in D_opt(C_7^d), we have:
#   (1) sum_{xi} |B_d_hat(xi)|^2 P(xi) = 7^d * 2^d  (exact Box Parseval!)
#   (2) sum_{xi} |B_d_hat(xi)|^2 * 1 = 7^d * 2^d    (exact for constant 1!)
#   (3) P(0) = theta7^d (so at xi=0, |B_d_hat(0)|^2 = 4^d, and 4^d * theta7^d / (2^d * 7^d) = (2*theta7/7)^d = 0.9479^d!)
#   (4) On xi in S_0, P(xi) = 0!
#   WAIT A SECOND!!
#   Compute the exact sum of |B_d_hat(xi)|^2 over ALL xi in Z_Lov \ {0}:
#   sum_{xi in Z_7^d} |B_d_hat(xi)|^2 = 14^d.
#   sum_{xi in S_0 union {0}} |B_d_hat(xi)|^2 = 13.60388^d!
#   SO THE TOTAL BOX-WEIGHT OF THE ENTIRE SUPPORT Z_Lov \ {0} IS ONLY:
#     W_box(Z_Lov \ {0}) = 14^d - 13.60388^d!!
#   WHILE THE TOTAL BOX-ENERGY OF P ON Z_Lov \ {0} MUST EQUAL:
#     E_box(Z_Lov \ {0}) = 14^d - 4^d * theta7^d = 14^d * (1 - 0.947905^d)!!
#   STOP EVERYTHING!! APPLY CAUCHY-SCHWARZ TO sum_{xi in Z_Lov \ {0}} |B_d_hat(xi)|^2 * sqrt(P(xi))!!
#     ( sum_{Z_Lov \ 0} |B|^2 sqrt(P) )^2 <= ( sum_{Z_Lov \ 0} |B|^2 ) * ( sum_{Z_Lov \ 0} |B|^2 P )
#                                         = (14^d - 13.60388^d) * (14^d - (4*theta7)^d)!!
#   WAIT A SECOND!!
#   CHECK THAT RATIO: (14^d - 13.60388^d) / 14^d = 1 - 0.971706^d -> 1 AS d -> INF!!
#   SO AT LARGE d, Z_Lov \ {0} CARRIES 1 - 0.9717^d ~ 100% OF THE BOX-WEIGHT 14^d!!
#   AND WHAT ABOUT THE *UN-BOXED* WEIGHT (NO |B|^2!!):
#     W_raw(Z_Lov \ {0}) = 7^d - 5^d = 7^d * (1 - 0.7143^d) -> 100% OF 7^d!!

# NOW CHECK THE *EXACT* DIFFERENCE FOR A GENERAL P IN D_opt(C_7^d) USING THE (I + A_{C_7}) EIGENVALUE!
# For ANY P in D_opt(C_7^d):
#   sum_{xi in Z_7^d} (prod_j (1 + 2 cos(2pi xi_j/7))) P(xi) = 7^d  (since R(v)=0 for all v in {-1,0,1}^d \ {0}!)
#   Wait: at xi = 0, prod(1+2) = 3^d, and P(0) = theta7^d!
#   So the DC term ALONE is (3 * theta7)^d = 9.953^d >> 7^d!!
#   THEREFORE, THE NON-DC TERMS MUST CANCEL (3 * theta7)^d - 7^d = 7^d * (1.421857^d - 1)!!
#   CHECK WHAT HAPPENS FOR CONSTANT P(xi) = 1 ON Z_Lov \ {0} (Projected Bernoulli!):
#     sum_{xi in Z_7^d} prod(1 + 2 cos) = 7^d.
#     sum_{xi in S_0 union {0}} prod(1 + 2 cos) = (3 + 2*(2.2470) + 2*(0.5550))^d = (8.603875)^d!!
#     SO ON Z_Lov \ {0}, THE SUM OF prod(1+2cos) IS: 7^d - 8.603875^d = -7^d * (1.229125^d - 1)!!
#   WAIT A SECOND!! STOP EVERYTHING!!
#   COMPARE THOSE TWO NUMBERS!!
#     DC EXCESS TO CANCEL:   (3 * theta7 / 7)^d = 1.421857^d!!
#     PROJECTED BERNOULLI CANCELLATION: (8.603875 / 7)^d = 1.229125^d!!
#   THEY DO NOT EVEN HAVE THE SAME EXPONENTIAL BASE!! (1.4219^d >> 1.2291^d!!)
#   SO TO ACHIEVE LEVEL-1 NON-ADJACENCY, P(xi) MUST AMPLIFY THE NEGATIVE-EIGENVALUE MODES OF (I+A_{C_7})^d
#   EXPONENTIALLY ABOVE 1 (DESTROYING THE FLAT BERNOULLI SPECTRUM P(xi) = 1)!!

print("\n=== EXACT HIGH-d PROOF CHECK: Level-1 Non-Adjacency Forces ||sqrt(P) - 1||_2^2 / 7^d -> ??? ===")
# Compute the EXACT minimum of (1/7^d) sum_{xi != 0} (sqrt(P(xi)) - 1)^2 subject to:
#   sum_{xi != 0} P(xi) = 7^d - theta7^d
#   sum_{xi != 0} lam_A(xi) P(xi) = 7^d - (3 * theta7)^d
# where lam_A(xi) = prod_j (1 + 2 cos(2pi xi_j / 7))!
# BY LAGRANGE MULTIPLIERS (EXACT 1D CLOSED FORM!):
#   Minimize sum (sqrt(P) - 1)^2 + a * sum P + b * sum lam_A * P
#   Take derivative wrt sqrt(P(xi)) = x_xi >= 0:
#     2(x - 1) + 2(a + b lam_A) x = 0  ==>  x_xi = 1 / (1 + a + b lam_A(xi))  (clamped >= 0)!
#   WAIT A SECOND!! Since lam_A(xi) is a TENSOR PRODUCT, let's check BOTH:
#   (i) On Z_7^d (even allowing S_0!!), what is the minimum possible L2 distance from Bernoulli 1_S
#       to ANY Level-1-feasible spectrum P (just enforcing the SINGLE trace equation <f, (I+A) f> = M)?!
#   (ii) Evaluate the EXACT Cauchy-Schwarz lower bound on ||f - 1_S||_2^2 / M!
#   Let X = 1_S (flat P_0 = 1 on xi != 0) and Y = f (any spectrum with sum_{xi != 0} lam_A P = 7^d - (3 theta7)^d):
#     | sum_{xi != 0} lam_A(xi) (P(xi) - 1) | = (3*theta7)^d - 3^d?
#     Check: sum_{xi != 0} lam_A(xi) * 1 = 7^d - 3^d!
#     So sum_{xi != 0} lam_A(xi) (P(xi) - 1) = (7^d - (3*theta7)^d) - (7^d - 3^d) = 3^d - (3*theta7)^d ~ -(3*theta7)^d!
#   Now compute ||lam_A||_2^2 = sum_{xi in Z_7^d} lam_A(xi)^2 = 7^d * ||(I+A_{C_7}) e_0||_2^2 = 7^d * 3^d = 21^d!
#   Check Cauchy-Schwarz:
#     (3*theta7)^d <= ||lam_A||_2 * ||P - 1||_2  ==> ||P - 1||_2 >= (3*theta7)^d / sqrt(21^d) = (9.953 / 4.583)^d = (2.1719)^d!!
#   HOLD EVERYTHING!! STOP!! CHECK THAT NUMBER!!
#     ||P - 1||_2^2 / 7^d >= ( (3*theta7)^2 / (21 * 7) )^d = (99.062 / 147)^d = (0.6739)^d (decays because of 21^d!).
#   Instead use the OPTIMAL test kernel W_A(xi) = prod w_1(xi_j) (choosing w_1 to maximize (w_1(0)*theta7)^2 / (7 * sum w_1^2)!!)!
#   WAIT A SECOND!!
#   What IS max_{w_1} (w_1(0) * theta7)^2 / (7 * sum w_1(k)^2) subject to sum w_1(k) cos(2pi k v / 7) = 0 for |v| >= 2
#   (i.e. w_1 is a linear combination of 1 and cos(2pi k / 7), w_1(k) = 1 + c * 2 cos(2pi k/7))?!
#   LET'S COMPUTE IT RIGHT NOW!!
for c in [0.0, u1, 1.0, 2.0, -u1, -1.0]:
    # Kernel phi(v) = 1 at v=0, c at v=+-1 => DFT w1(k) = 1 + 2 c cos(2pi k / 7)
    # Wait: for ANY Level-1-feasible P: sum_xi W(xi) P(xi) = 7^d * 1 = 7^d!
    # While for flat Bernoulli (P_0(0)=theta7^d, P_0(xi)=1): sum_xi W(xi) P_0(xi) = 7^d + (theta7^d - 1) * (1 + 2c)^d!
    # Wait: sum_xi W(xi)^2 = 7^d * (1 + 2 c^2)^d!
    # So Cauchy-Schwarz gives:
    #   ||P - P_0||_2^2 / 7^d >= ( (theta7 * (1 + 2c))^2 / (7 * 7 * (1 + 2 c^2)) )^d !!
    # WAIT: check Parseval scaling!
    # sum_{xi} W(xi) (P(xi) - P_0(xi)) = -(theta7^d - 1) * (1 + 2c)^d.
    # By Cauchy-Schwarz: |sum W (P - P_0)|^2 <= (sum W^2) * (sum (P - P_0)^2)
    #   (theta7 * (1+2c))^{2d} <= 7^d (1 + 2 c^2)^d * sum (P - P_0)^2
    # Divide sum (P - P_0)^2 by 7^d:
    #   (1/7^d) sum (P - P_0)^2 >= ( theta7^2 * (1 + 2c)^2 / (49 * (1 + 2 c^2)) )^d !!
    base = (theta7**2) * ((1 + 2*c)**2) / (49.0 * (1 + 2*c*c))
    # Maximize (1+2c)^2 / (1+2c^2): occurs at c = 1! Gives 9/3 = 3!
    # Wait: theta7^2 * 3 / 49 = 11.0069 * 3 / 49 = 0.6739 < 1!
    print(f"  c={c:+.4f}: L2(P-P_0)^2/7^d CS base = {base:.6f}")

# Check exact 1D-Gram scaling of E_raw(P_{Z_Lov}(1_S)) / M vs E_u1(P_{Z_Lov}(1_S)) / M for d=1..50!
print("\n=== Exact High-d Scaling of E_raw(f)/M and E_u1(f)/M on Projected Bernoulli f = P_{Z_Lov}(1_S) ===")
# For f = 1_S - P_{S0}(1_S):
#   At each colliding edge (x, x+v) in S (expected count M * (3^d - 1) * p = M * (3*theta7/7)^d):
#     f(x) = 1 - (5/7)^d + noise, f(x+v) = 1 - (5/7)^d + noise
#   And single-spike residual from delta = K_1^{otimes d} is:
#     ||delta||_2^2 = (5/7)^d = 0.7143^d, and sum_{v!=0} K1(v)^2 = (K1(0)^2 + 2 K1(1)^2)^d - K1(0)^{2d} = 0.6427^d - 0.5102^d
k1_0 = k1[0]; k1_1 = k1[1]
for d in [1, 2, 5, 10, 20, 50]:
    coll_raw = ((3.0 * p1)**d - p1**d) * ((1.0 - (5.0/7.0)**d)**4)
    coll_u1 = (((1.0 + 2.0*u1) * p1)**d - p1**d) * ((1.0 - (5.0/7.0)**d)**4)
    coll_half = ((2.0 * p1)**d - p1**d) * ((1.0 - (5.0/7.0)**d)**4)
    spike_e2 = (13.60387545/14.0)**d
    print(f"  d={d:2d}: E_raw/M >= {coll_raw:12.4e} (EXPLODES!), E_u1/M >= {coll_u1:.6f} (-> 1.000!), E_{0.5}/M(coll)={coll_half:.6f} (DECAYS!), E2_proj={spike_e2:.6f} (DECAYS!)")
