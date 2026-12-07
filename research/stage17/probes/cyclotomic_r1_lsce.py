import numpy as np
from itertools import product

t1 = 2 * np.cos(np.pi / 7)
t2 = 2 * np.cos(3 * np.pi / 7)
t3 = 2 * np.cos(5 * np.pi / 7)
u1, u2, u3 = 1.0 / t1, 1.0 / t2, 1.0 / t3
theta7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
w7 = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 0.0, 1.0 / (t1 + 1.0), t1 - 1.0])
# Galois conjugates of w7:
# w^(2)(k) = (1 + 2*u2*cos(2pi k/7)) / (1 + 2*u2)
# w^(3)(k) = (1 + 2*u3*cos(2pi k/7)) / (1 + 2*u3)
ks = np.arange(7)
w7_2 = (1.0 + 2 * u2 * np.cos(2 * np.pi * ks / 7)) / (1.0 + 2 * u2)
w7_3 = (1.0 + 2 * u3 * np.cos(2 * np.pi * ks / 7)) / (1.0 + 2 * u3)

print("w^(1):", np.round(w7, 6))
print("w^(2):", np.round(w7_2, 6))
print("w^(3):", np.round(w7_3, 6))

# Verify LSCE (Lovasz-Slack Convolution Eigenvector) on C_5^2, C_7^1, C_7^2, C_7^3!
def test_lsce(name, pts, n):
    d = len(pts[0])
    M = len(pts)
    S = np.zeros((n,) * d)
    for p in pts:
        S[p] = 1.0
    S_hat = np.fft.fftn(S)
    a = S_hat / M
    if n == 7:
        w1d = w7
        theta = theta7
    else:
        phi = (1 + np.sqrt(5)) / 2
        w1d = np.array([1.0, 1.0 / phi, 0.0, 0.0, 1.0 / phi])
        theta = np.sqrt(5)
    w_d = np.array(1.0)
    for _ in range(d):
        w_d = np.multiply.outer(w_d, w1d)
    Delta = (theta ** d) / M - 1.0

    # b(eta) = w_d(eta) * a(eta) for eta != 0, 0 at eta=0
    b = w_d * a
    b[(0,) * d] = 0.0
    # Convolution (b * a)(xi) = sum_eta b(eta) a(xi - eta)
    # Using FFT: conv(b, a) = ifftn(fftn(b) * fftn(a))? Wait: check sign!
    # sum_eta b(eta) a(xi - eta) = np.fft.ifftn(np.fft.fftn(b) * np.fft.fftn(a)) * n^d? No, standard numpy fft/ifft!
    conv_exact = np.fft.ifftn(np.fft.fftn(b) * np.fft.fftn(a))
    # Verify Delta * a == conv_exact
    err_exact = np.max(np.abs(Delta * a - conv_exact))

    # Unsigned bound: Delta * |a(xi)| <= (|b| * |a|)(xi)
    abs_b = np.abs(b)
    abs_a = np.abs(a)
    conv_abs = np.fft.ifftn(np.fft.fftn(abs_b) * np.fft.fftn(abs_a)).real

    # Check tightness ratio on ALL nonzero xi, and specifically on top band {+-3}^d (or {+-2}^d for C_5)
    nz = np.ones((n,) * d, dtype=bool)
    nz[(0,) * d] = False
    lhs_l2 = Delta * np.sqrt(np.sum(abs_a[nz] ** 2))
    rhs_l2 = np.sqrt(np.sum(conv_abs[nz] ** 2))
    # Check ratio on top band T = {+-(n-1)/2}^d
    top_idx = [(n - 1) // 2, n - (n - 1) // 2]
    top_mask = np.zeros((n,) * d, dtype=bool)
    for idx in product(top_idx, repeat=d):
        top_mask[idx] = True
    # Inner product <Delta * |a|, |a|>_T <= <|b|*|a|, |a|>_T
    lhs_T = Delta * np.sum(abs_a[top_mask] ** 2)
    rhs_T = np.sum(conv_abs[top_mask] * abs_a[top_mask])
    # Also check l1 norm of b vs Delta: ||b||_1 / Delta >= 1
    b_l1 = np.sum(abs_b)
    print(f"=== LSCE {name} (Delta={Delta:.5f}) ===")
    print(f"  exact_eig_err={err_exact:.2e} | ||b||_1={b_l1:.5f} (||b||_1/Delta={b_l1/max(Delta,1e-15):.4f})")
    print(f"  all_nz L2: LHS={lhs_l2:.5f}, UB={rhs_l2:.5f}, ratio={rhs_l2/max(lhs_l2,1e-15):.4f}")
    print(f"  top_T  E : LHS={lhs_T:.5f}, UB={rhs_T:.5f}, ratio={rhs_T/max(lhs_T,1e-15):.4f}")

I5_2 = [(x, (2 * x) % 5) for x in range(5)]
I5_4 = [a + b for a in I5_2 for b in I5_2]
I7_1 = [(0,), (2,), (4,)]
I7_2 = [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]
test_lsce("C_5^2 (I_5)", I5_2, 5)
test_lsce("C_5^4 (I_5^2)", I5_4, 5)
test_lsce("C_7^1 (M=3)", I7_1, 7)
test_lsce("C_7^2 (M=10)", I7_2, 7)

# Now test LSCE on Stage 15 Ghost (p=(0.7,0.1^3) + {+-3}^d) AND Stage 16 Ghost_n3dm1 AND a perturbed BP-mix!
print("\n=== LSCE on Ghost Adversaries (d=4, 5) ===")
for d in [4, 5]:
    w_d = np.array(1.0)
    for _ in range(d):
        w_d = np.multiply.outer(w_d, w7)
    # Build Ghost spectrum |a(xi)|:
    # Stage 15 Ghost: M = theta7^d * 0.99? Wait: Stage 15 Ghost has p=(0.7, 0.1, 0.1, 0.1) on n_3=0?
    # Actually let's check exact Stage 15 Ghost: P(xi) = (1-eps)*uniform on {+-3}^d + eps * prod p(xi_j) with Delta_Lov = small!
    # Specifically, take M = 0.99 * theta7^d (so Delta_Lov = 1/0.99 - 1 = 0.010101):
    # Put spectral mass on {0, +-1, +-2}^d \ {0} scaled so sum w(xi) P(xi) = Delta_Lov, and rest of Parseval mass (7^d/M - 1 - mass_S0) on {+-3}^d (Ghost) OR n_3 = d-1 (Ghost_n3dm1) OR BP-mix on Z_3!
    M = 0.99 * (theta7 ** d)
    Delta = (theta7 ** d) / M - 1.0
    total_P_nz = (7 ** d) / M - 1.0

    # Mask S0 = {0, +-1, +-2}^d \ {0}
    S0_mask = (w_d > 0)
    S0_mask[(0,) * d] = False
    # Count n3 for each xi
    coords = np.indices((7,) * d)
    n3 = np.sum((coords == 3) | (coords == 4), axis=0)

    # Test 3 adversary spectra with IDENTICAL M = 0.99 * theta7^d (Delta = 0.0101):
    # (A) Ghost_top: S0 mass proportional to (0.7, 0.1, 0.1) product, Z_3 mass on {+-3}^d
    p_s0_1d = np.array([0.7, 0.05, 0.05, 0.0, 0.0, 0.05, 0.05])
    p_s0 = np.array(1.0)
    for _ in range(d):
        p_s0 = np.multiply.outer(p_s0, p_s0_1d)
    p_s0[(0,) * d] = 0.0
    p_s0 = p_s0 * (Delta / np.sum(w_d * p_s0))
    rem_P = total_P_nz - np.sum(p_s0)

    # (B) Uniform on S0 (worst-case S0 with max l1 norm ||b||_1!) vs concentrated on {+-2}^d!
    for s0_type, p_s0_use in [
        ("S0=p(0.7,0.1^3)", p_s0),
        ("S0={+-2}^d only", ((coords == 2) | (coords == 5)).all(axis=0).astype(float)),
    ]:
        if s0_type == "S0={+-2}^d only":
            p_s0_use = p_s0_use * (Delta / np.sum(w_d * p_s0_use))
        rem = total_P_nz - np.sum(p_s0_use)
        for z3_name, mask_z3 in [
            ("Ghost({+-3}^d)", n3 == d),
            ("Ghost_n3dm1", n3 == d - 1),
            ("sigma_flat(Z_3)", n3 >= 1),
        ]:
            P_adv = p_s0_use.copy()
            P_adv[(0,) * d] = 1.0
            P_adv[mask_z3] += rem / np.sum(mask_z3)
            abs_a = np.sqrt(P_adv)
            abs_b = w_d * abs_a
            abs_b[(0,) * d] = 0.0
            conv_abs = np.fft.ifftn(np.fft.fftn(abs_b) * np.fft.fftn(abs_a)).real
            # Check LSCE violation: ratio of UB to LHS on mask_z3!
            lhs_z3 = Delta * np.sum(P_adv[mask_z3])
            rhs_z3 = np.sum(conv_abs[mask_z3] * abs_a[mask_z3])
            # Also check worst single point violation min_{xi in mask_z3} conv_abs(xi) / (Delta * abs_a(xi))
            min_pt_rat = np.min(conv_abs[mask_z3] / (Delta * abs_a[mask_z3]))
            print(f"  d={d} {s0_type:16s} + {z3_name:16s} | ||b||_1/D={np.sum(abs_b)/Delta:7.3f} | E_Z3 UB/LHS={rhs_z3/lhs_z3:8.4f} | min_pt_rat={min_pt_rat:8.4f}")
