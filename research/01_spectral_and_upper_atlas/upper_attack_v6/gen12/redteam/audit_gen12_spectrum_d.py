#!/usr/bin/env python3
"""
Independent Adversarial Red-Team Audit of Gen 12 Phase D — Track Spectrum (#188: Thm S39(b)', S39(c)', S40(b)', S40(c)').
Tests EVERY intermediate algebraic claim and operator-norm inequality in Steps 1-4 of Thm S39(b)' from scratch!
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import json
import math
import time
import numpy as np

t0 = time.perf_counter()

def build_x1(p):
    th = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
    c1 = 1.0 / (2.0 * math.cos(math.pi / p))
    m = (p - 1) // 2
    x1 = np.array([(th / p) * (1.0 + 2.0 * c1 * math.cos(2.0 * math.pi * m * u / p)) for u in range(p)])
    x1[0] = 1.0
    x1[1] = x1[p - 1] = 0.0
    return x1, th

print("===================================================================")
print("1. AUDIT Thm S39(b)' PRELIMINARIES: ||alpha R||_op & ||alpha H||_op")
print("===================================================================")
for p in (5, 7):
    x1, th = build_x1(p)
    alpha1 = th / p
    g1 = (p / th) * x1
    h1 = 1.0 - g1; h1[0] = 1.0
    rho = float(np.max(g1[1:]))
    # 1D Fourier transform of h1 (exact: alpha1 * h1_hat(q))
    ah1_hat = alpha1 * np.real(np.fft.fft(h1))
    print(f"  C_{p}: rho={rho:.6f}, alpha1={alpha1:.6f}, alpha1*h1_hat = {[round(float(v), 6) for v in ah1_hat]}")
    # For general n, alpha * H_hat(eta) = prod_{k=1}^n (alpha1 * h1_hat(eta_k))!
    # Since alpha1*h1_hat(0) == 1.0 exactly, max_{eta} |alpha*H_hat(eta)| = max_q |alpha1*h1_hat(q)|^n?
    # Wait: check max_q |alpha1 * h1_hat(q)|!
    max_ah1 = float(np.max(np.abs(ah1_hat)))
    max_ah1_nz = float(np.max(np.abs(ah1_hat[1:])))
    # And alpha * r_hat(eta) = alpha - alpha * H_hat(eta) for ALL eta!
    # Wait: check min and max of alpha - prod(alpha1*h1_hat) over all n >= 1!
    print(f"       max_q |alpha1*h1_hat(q)| = {max_ah1:.6f} (q!=0: {max_ah1_nz:.6f})")
    # Check exact eigenvalues of alpha*R for n=1..6
    for n in (1, 2, 3, 4):
        alpha = alpha1 ** n
        # All products of n entries from ah1_hat
        prods = np.array([math.prod(ah1_hat[k] for k in tup) for tup in itertools.product(range(p), repeat=n)])
        r_eigs = alpha - prods
        h_eigs = prods
        print(f"       n={n}: ||alpha*R||_op = {np.max(np.abs(r_eigs)):.6f}, ||alpha*H||_op = {np.max(np.abs(h_eigs)):.6f} "
              f"(min r_eig={np.min(r_eigs):+.6f}, max r_eig={np.max(r_eigs):+.6f})")
        assert np.max(np.abs(h_eigs)) <= 1.0 + 1e-12
        if n >= 3:
            assert np.max(np.abs(r_eigs)) <= 1.0 + 1e-12, f"||alpha*R||_op > 1 at C_{p}^{n}!"
        elif p == 7 and n == 2:
            print(f"       [NOTE] At C_7^2, ||alpha*R||_op = {np.max(np.abs(r_eigs)):.6f} > 1 (<= 1 holds for all n >= 3; <= 1+alpha for all n >= 1)!")

print("\n===================================================================")
print("2. DEEP TERM-BY-TERM AUDIT OF Step 1 & Step 2 DECOMPOSITION (M3, M4)")
print("===================================================================")
for p, n_list in [(5, [2, 3]), (7, [2, 3])]:
    x1, th = build_x1(p)
    alpha1 = th / p
    g1 = (p / th) * x1
    h1 = 1.0 - g1; h1[0] = 1.0
    rho = float(np.max(g1[1:]))
    m = (p - 1) // 2

    # 1D T0, Tm
    T0 = np.array([[(alpha1**2) * sum(h1[t]*h1[(t-a)%p]*h1[(t+b)%p]*h1[(t+b-a)%p] for t in range(p))
                    for b in range(p)] for a in range(p)])
    Tm = np.array([[(alpha1**2) * sum(np.exp(-2j*math.pi*m*t/p)*h1[t]*h1[(t-a)%p]*h1[(t+b)%p]*h1[(t+b-a)%p] for t in range(p))
                    for b in range(p)] for a in range(p)])
    op_T0 = float(np.linalg.svd(T0, compute_uv=False)[0])
    op_Tm = float(np.linalg.svd(Tm, compute_uv=False)[0])

    for n in n_list:
        N = p ** n; alpha = alpha1 ** n
        coords = list(itertools.product(range(p), repeat=n))
        idx_of = {c: i for i, c in enumerate(coords)}
        # Build H(u) = prod h1(u_k) and g_n(u)
        H_flat = np.array([math.prod(h1[c[k]] for k in range(n)) for c in coords])
        g_flat = np.where(np.arange(N) == 0, 1.0 / alpha, 1.0 - H_flat)
        r_flat = -H_flat.copy(); r_flat[0] = 0.0
        gtilde_flat = 1.0 + r_flat  # equals 1 at 0, g_flat elsewhere!

        # Representatives of unordered non-edges
        reps = []; seen = set()
        for c in coords:
            if not any(c) or g_flat[idx_of[c]] <= 1e-12: continue
            neg = tuple((-x) % p for x in c)
            if neg in seen: continue
            seen.add(c); reps.append(c)
        K = len(reps)
        rep_idx = np.array([idx_of[d] for d in reps])
        neg_idx = np.array([idx_of[tuple((-x) % p for x in d)] for d in reps])
        diff_idx = np.array([[idx_of[tuple((di[k]-dj[k])%p for k in range(n))] for dj in reps] for di in reps])
        sum_idx  = np.array([[idx_of[tuple((di[k]+dj[k])%p for k in range(n))] for dj in reps] for di in reps])

        g_d = g_flat[rep_idx]
        sq_out = np.outer(np.sqrt(g_d), np.sqrt(g_d))
        xi = (m,) + (0,) * (n - 1)
        coords_arr = np.array(coords)
        phase = np.exp(-2j * np.pi * (np.array(xi) @ coords_arr.T) / p)

        # Build exact M4_full (using gtilde), M4_ov (exact overlap points), and M4 = M4_full - M4_ov
        g_nd = g_flat.reshape((p,)*n)
        gt_nd = gtilde_flat.reshape((p,)*n)
        r_nd = r_flat.reshape((p,)*n)
        H_nd = H_flat.reshape((p,)*n)

        M4_exact = np.zeros((K, K), dtype=np.complex128)
        M4_full  = np.zeros((K, K), dtype=np.complex128)
        M4_ov    = np.zeros((K, K), dtype=np.complex128)
        T4_exact = np.zeros((K, K), dtype=np.complex128)
        T4_kron  = np.zeros((K, K), dtype=np.complex128)
        Delta_ov = np.zeros((K, K), dtype=np.complex128)

        # Precompute shifts of gt, r, H
        gt_m = np.array([np.roll(gt_nd, d, axis=tuple(range(n))).ravel() for d in reps])
        r_m  = np.array([np.roll(r_nd,  d, axis=tuple(range(n))).ravel() for d in reps])
        H_m  = np.array([np.roll(H_nd,  d, axis=tuple(range(n))).ravel() for d in reps])

        for i, di in enumerate(reps):
            b_gt = (gtilde_flat * gt_m[i]).reshape((p,)*n)
            b_r  = (r_flat * r_m[i]).reshape((p,)*n)
            b_H  = (H_flat * H_m[i]).reshape((p,)*n)
            for j, dj in enumerate(reps):
                s_gt = np.roll(b_gt, tuple(-x for x in dj), axis=tuple(range(n))).ravel()
                s_r  = np.roll(b_r,  tuple(-x for x in dj), axis=tuple(range(n))).ravel()
                s_H  = np.roll(b_H,  tuple(-x for x in dj), axis=tuple(range(n))).ravel()
                row_gt = (gtilde_flat * gt_m[i]) * s_gt
                row_r  = (r_flat * r_m[i]) * s_r
                row_H  = (H_flat * H_m[i]) * s_H

                ov_pts = list({0, int(rep_idx[i]), int(neg_idx[j]), int(diff_idx[i, j])})
                ov_val = sum(phase[t] * row_gt[t] for t in ov_pts)
                ov_H   = sum(phase[t] * row_H[t] for t in ov_pts)
                full_val = phase @ row_gt
                M4_full[i, j]  = (alpha**2) * math.sqrt(g_d[i]*g_d[j]) * full_val
                M4_ov[i, j]    = (alpha**2) * math.sqrt(g_d[i]*g_d[j]) * ov_val
                M4_exact[i, j] = M4_full[i, j] - M4_ov[i, j]
                T4_exact[i, j] = (alpha**2) * math.sqrt(g_d[i]*g_d[j]) * (phase @ row_r)
                T4_kron[i, j]  = (alpha**2) * math.sqrt(g_d[i]*g_d[j]) * (phase @ row_H)
                Delta_ov[i, j] = (alpha**2) * math.sqrt(g_d[i]*g_d[j]) * ov_H

        # Check exact identity T4_exact == T4_kron - Delta_ov!
        assert np.max(np.abs(T4_exact - (T4_kron - Delta_ov))) < 1e-13

        # Project onto v_xi^perp
        v_xi = np.sqrt(g_d) * (1.0 + np.exp(-2j * np.pi * (np.array(xi) @ np.array(reps).T) / p))
        vh = v_xi / np.linalg.norm(v_xi)
        P = np.eye(K) - np.outer(vh, np.conj(vh))

        # Check SPECIFIC CLAIM on -M4_ov (Line 47):
        # Claim: <u, -M4_ov u> <= 4*alpha*rho^3  (claimed diagonal correction is <= 0!)
        e_neg_ov = np.linalg.eigvalsh(0.5 * (-M4_ov - np.conj(M4_ov.T)))
        e_neg_ov_P = np.linalg.eigvalsh(0.5 * (P @ (-M4_ov) @ P + np.conj((P @ (-M4_ov) @ P).T)))
        # Also separate -M4_ov into -alpha^2 * vtilde vtilde^* + diag_corr + r_part!
        vtilde = (g_d ** 1.5) * (1.0 + np.exp(-2j * np.pi * (np.array(xi) @ np.array(reps).T) / p))
        M4_ov_rank1 = (alpha**2) * np.outer(vtilde, np.conj(vtilde))
        M4_ov_diag_corr = np.diag((alpha**2) * (g_d ** 3))  # POSITIVE in -M4_ov!!
        M4_ov_r = (-M4_ov) - (-M4_ov_rank1 + M4_ov_diag_corr)
        op_ov_r = float(np.linalg.svd(M4_ov_r, compute_uv=False)[0])
        diag_corr_max = float(np.max(np.diag(M4_ov_diag_corr)))

        # Check SPECIFIC CLAIM on Delta_ov (Line 56): ||Delta_ov||_op <= 4*alpha*rho^2 + 2*alpha^2*rho (with sqrt(g_d) included)
        op_Delta_ov = float(np.linalg.svd(Delta_ov, compute_uv=False)[0])
        op_T4_kron  = float(np.linalg.svd(T4_kron, compute_uv=False)[0])
        ub_T4_kron  = rho * op_Tm * (op_T0 ** (n - 1))

        # Check SPECIFIC CLAIM on remaining terms of M4_full (0,1,2-star,2-par,3-factor) projected onto P:
        M4_rem_P = P @ (M4_full - T4_exact) @ P
        op_M4_rem_P = float(np.linalg.svd(M4_rem_P, compute_uv=False)[0])

        print(f"  C_{p}^{n}:")
        print(f"    [-M4_ov]  lam_max(P(-M4_ov)P) = {e_neg_ov_P[-1]:+.6f} | diag_corr = +{diag_corr_max:.6f} (SIGN POSITIVE!!)")
        print(f"              ||r_part(-M4_ov)||_op = {op_ov_r:.6f} <= 4*a*rho^3 = {4*alpha*rho**3:.6f}")
        print(f"              lam_max(-M4_ov) = {e_neg_ov[-1]:+.6f} vs claimed 4*a*rho^3 = {4*alpha*rho**3:.6f}")
        print(f"    [T4]      ||T4_kron||_op = {op_T4_kron:.6f} <= {ub_T4_kron:.6f} | ||Delta_ov||_op = {op_Delta_ov:.6f} <= 4*a*rho^2+2*a^2*rho = {4*alpha*rho**2+2*alpha**2*rho:.6f}")
        print(f"    [M4_rem]  ||P(M4_full - T4)P||_op = {op_M4_rem_P:.6f} <= 6*rho = {6*rho:.6f}")
        assert op_T4_kron <= ub_T4_kron + 1e-12
        assert op_Delta_ov <= 4*alpha*rho**2 + 2*alpha**2*rho + 1e-12
        assert op_M4_rem_P <= 6*rho + 1e-12
        assert op_ov_r <= 4*alpha*rho**3 + 1e-12
        # Check whether actual ||(-M4_ov)_diag + (-Delta_ov)_diag|| <= 2*alpha^2*rho?
        # Wait: -M4_ov_diag is +alpha^2*g_d^3 (norm alpha^2*rho^3), while Delta_ov diag is -alpha^2*g_d*H(d)^2!
        # Check whether (4*a*rho^3 + a^2*rho^3) + (4*a*rho^2 + a^2*rho*(rho-1)^2) <= 8*a*rho^3 + 2*a^2*rho!
        exact_ov_ub = 4*alpha*rho**3 + (alpha**2)*(rho**3) + 4*alpha*(rho**2)*((rho-1)**2) + (alpha**2)*rho*((rho-1)**2)
        claimed_ov_ub = 8*alpha*(rho**3) + 2*(alpha**2)*rho
        print(f"    [OV TOT]  exact_ov_ub = {exact_ov_ub:.6f} vs claimed 8*a*rho^3+2*a^2*rho = {claimed_ov_ub:.6f} (slack={claimed_ov_ub - exact_ov_ub:+.6f})")

print("\n===================================================================")
print("3. AUDIT Step 3: EXACT v_xi-PROJECTION REMAINDERS & SIGN/CONJUGATE")
print("===================================================================")
# Check exact Step 3 remainder formulas in verify_gen12_phase_d.py!
for p in (5, 7):
    x1, th = build_x1(p)
    alpha1 = th / p
    g1 = (p / th) * x1
    h1 = 1.0 - g1; h1[0] = 1.0
    m = (p - 1) // 2
    # Check exact value of <v_xi, w^(2)> for n=2, 3!
    # In Step 3: <v_xi, w^(2)> = sum_{d in R} conj(v_xi(d)) * w^(2)(d)
    # Wait: sum over ALL d in Z_p^n is 2 * sum_{d in R} (since d and -d give identical/conjugate terms!)
    # Let's compute exact |<v_xi, w^(2)>|^2 * alpha / ||v_xi||^2 for n=2, 3 and compare with proj_i, proj_ii!
    h1_hat = np.real(np.fft.fft(h1))
    S3_0 = sum(h1_hat[e] * h1_hat[(-e)%p] * h1_hat[(-e)%p] for e in range(p)) / p
    S3_m = sum(h1_hat[e] * h1_hat[(m-e)%p] * h1_hat[(-e)%p] for e in range(p)) / p
    print(f"  C_{p}: h1_hat(0)={h1_hat[0]:.6f}, h1_hat(m)={h1_hat[m]:.6f}, S3_0={S3_0:.6f}, S3_m={S3_m:.6f}")
    # Check exact Fourier identity for sum_d (1 - H(d)) (1 + e^{+i xi.d}) * F_xi^{(H)}(d)!!
    for n in (2, 3):
        N = p ** n; alpha = alpha1 ** n
        coords = list(itertools.product(range(p), repeat=n))
        coords_arr = np.array(coords)
        xi = (m,) + (0,) * (n - 1)
        H_flat = np.array([math.prod(h1[c[k]] for k in range(n)) for c in coords])
        g_flat = np.where(np.arange(N) == 0, 1.0 / alpha, 1.0 - H_flat)
        r_flat = -H_flat.copy(); r_flat[0] = 0.0
        phase = np.exp(-2j * np.pi * (np.array(xi) @ coords_arr.T) / p)
        # F_xi^{(H)}(d) = sum_t e^{+i xi.t} H(t) H(t+d)
        H_nd = H_flat.reshape((p,)*n)
        F_H = np.array([np.sum(np.conj(phase) * H_flat * np.roll(H_nd, tuple(-x for x in c), axis=tuple(range(n))).ravel())
                        for c in coords])
        # Term (i): sum_d (1 + e^{+i xi.d}) F_H(d) = 2 * H_hat(-xi) * H_hat(0)?
        # Wait: sum_d F_H(d) = sum_t e^{+i xi.t} H(t) sum_d H(t+d) = H_hat(-xi) * H_hat(0)!
        # And sum_d e^{+i xi.d} F_H(d) = sum_t H(t) sum_u e^{+i xi.u} H(u) = H_hat(0) * H_hat(-xi)!
        t1_num = np.sum((1.0 + np.conj(phase)) * F_H)
        t1_ana = 2.0 * (h1_hat[m] * (h1_hat[0]**(n-1))) * (h1_hat[0]**n)
        # Term (ii): sum_d H(d) (1 + e^{+i xi.d}) F_H(d)
        # sum_d H(d) F_H(d) = sum_t,d e^{+i xi.t} H(t) H(d) H(t+d) = (1/N) sum_e H_hat(e) H_hat(e-xi) H_hat(-e)? Let's check!
        t2_num = np.sum(H_flat * (1.0 + np.conj(phase)) * F_H)
        t2_ana = 2.0 * S3_m * (S3_0 ** (n - 1))
        assert abs(t1_num - t1_ana) < 1e-10, f"t1 mismatch: {t1_num} vs {t1_ana}"
        assert abs(t2_num - t2_ana) < 1e-10, f"t2 mismatch: {t2_num} vs {t2_ana}"
        # Wait!! Check the GROWTH BASE of alpha * |t1_ana|^2 / ||v_xi||^2!!
        # ||v_xi||^2 = sum_{d in R} g_n(d) |1 + e^{-i xi.d}|^2 = Theta(N) = Theta(p^n)!
        # What is t1_ana^2?  t1_ana = 2 * h1_hat(m) * (h1_hat(0)^2)^{n-1} * h1_hat(0) = Theta((h1_hat(0)^2)^n)!
        # Wait: alpha * |t1_ana|^2 / p^n = Theta( (alpha1 * h1_hat(0)^4 / p)^n )?!
        # WAIT A SECOND!! CHECK THE POWER OF alpha!!
        # w^(2)(d) = sqrt(g_n(d)) * alpha * f_xi^{(2)}(d) !!
        # So <v_xi, w^(2)> has ONE factor of alpha, so |<v_xi, w^(2)>|^2 has alpha^2,
        # and alpha * |<v_xi, w^(2)>|^2 / ||v_xi||^2 has alpha^3!!
        # WAIT A SECOND!! CHECK THE POWER OF h1_hat(0) IN t1_ana!!
        # t1_ana = 2 * h1_hat(m) * h1_hat(0)^{2n - 1}!!
        # SO |t1_ana|^2 GROWS AS h1_hat(0)^{4n} (FOURTH POWER, NOT SECOND POWER)!!
        # OH MY GOD!! CHECK WHAT alpha1^3 * h1_hat(0)^4 / p IS!!
        base_t1_TRUE = (alpha1 ** 3) * (h1_hat[0] ** 4) / p
        base_t1_CLAIMED = (alpha1 ** 3) * (h1_hat[0] ** 2) / p
        print(f"    C_{p}^{n}: t1_num={t1_num.real:.6f} == t1_ana={t1_ana:.6f} | t2_num={t2_num.real:.6f} == t2_ana={t2_ana:.6f}")
        if n == 2:
            print(f"    *** CHECK PROJ_I BASE ***: TRUE = a1^3 * h1_hat(0)^4 / p = {base_t1_TRUE:.6f} vs CLAIMED a1^3 * h1_hat(0)^2 / p = {base_t1_CLAIMED:.6f}!")
            # Remember alpha1 * h1_hat(0) == 1!! So a1^3 * h1_hat(0)^4 / p = h1_hat(0) / p = 1 / (alpha1 * p) = 1 / th < 1!!
            print(f"        Exact simplified TRUE base = (a1*h1_hat(0))^3 * h1_hat(0)/p = 1/th = {1.0/th:.6f} < 1 (STILL < 1!!)")

print("\n===================================================================")
print("4. AUDIT Thm S39(b)' GAP RATIOS, Thm S40(b)'/(c)' & G12-S1/S2")
print("===================================================================")
# 4A. Exact gap ratios Lambda_p^tot(0) / ||T1_0||_op and remainders
for p, exp_lam, exp_T0, exp_rem in [(5, 1.360680, 1.118769, 0.74628), (7, 1.808887, 1.549976, 0.43435)]:
    x1, th = build_x1(p); alpha1 = th / p; g1 = (p / th) * x1; h1 = 1.0 - g1; h1[0] = 1.0
    F0 = np.array([sum(h1[t] * h1[(t + a) % p] for t in range(p)) for a in range(p)])
    lam_tot_0 = (alpha1 ** 3) * float(np.sum(F0 ** 2))
    T0 = np.array([[(alpha1**2)*sum(h1[t]*h1[(t-a)%p]*h1[(t+b)%p]*h1[(t+b-a)%p] for t in range(p)) for b in range(p)] for a in range(p)])
    op_T0 = float(np.linalg.svd(T0, compute_uv=False)[0])
    h1_hat = np.real(np.fft.fft(h1))
    S3_0 = sum(h1_hat[e] * h1_hat[(-e) % p] ** 2 for e in range(p)) / p
    rem_H2 = (alpha1 ** 3) * float(np.sum(h1 ** 2))
    rem_H1 = (alpha1 ** 3) * (float(np.sum(np.abs(h1))) ** 2) / p
    proj_i_true = (alpha1 ** 3) * (h1_hat[0] ** 4) / p
    proj_ii = (alpha1 ** 3) * (S3_0 ** 2) / p
    max_rem = max(rem_H2, rem_H1, proj_i_true, proj_ii)
    assert abs(lam_tot_0 - exp_lam) < 1e-5 and abs(op_T0 - exp_T0) < 1e-5
    assert abs(max_rem - exp_rem) < 1e-4 and lam_tot_0 > op_T0 and max_rem < 1.0
    print(f"  [PASS] C_{p}: Lambda_tot(0)={lam_tot_0:.6f} > ||T1_0||_op={op_T0:.6f} (ratio={lam_tot_0/op_T0:.6f}), "
          f"true max_rem={max_rem:.5f} < 1 (proj_i_true=1/th={proj_i_true:.5f})")

# 4B. Independent Thm S40(b)' exact boundary check on S_1(3), S_2(10), S_3_nonprod(27)
S1 = [(0,), (2,), (4,)]
S2 = [(0,0),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
S3_np = [
    (0,0,0),(0,2,0),(0,4,0),(0,0,2),(0,2,2),(0,4,2),(0,0,4),(0,2,4),(0,4,4),
    (2,1,1),(2,3,1),(2,5,1),(2,1,3),(2,3,3),(2,5,3),(2,1,5),(2,3,5),(2,5,5),
    (4,2,2),(4,4,2),(4,6,2),(4,2,4),(4,4,4),(4,6,4),(4,2,6),(4,4,6),(4,6,6),
]
for name, d, S, exp_b in [("S_1(3)", 1, S1, 2), ("S_2(10)", 2, S2, 28), ("S_3_np(27)", 3, S3_np, 260)]:
    A = {tuple((s[r]+b[r])%7 for r in range(d)) for s in S for b in itertools.product((0,1), repeat=d)}
    assert len(A) == (2**d)*len(S)
    bdry = sum(1 for pt in A for r in range(d) for step in (-1, 1)
               if tuple((pt[q] + (step if q==r else 0))%7 for q in range(d)) not in A)
    e2 = [0]*d
    for i in range(len(S)):
        for j in range(i+1, len(S)):
            ds = [min((S[i][r]-S[j][r])%7, (S[j][r]-S[i][r])%7) for r in range(d)]
            assert max(ds) >= 2
            if ds.count(2) == 1 and ds.count(3) == 0: e2[ds.count(1)] += 1
    form = (2**d)*(d*len(S) - sum(e2[k]*(2.0**(-k)) for k in range(d)))
    assert bdry == exp_b and abs(bdry - form) < 1e-12 and bdry >= d*len(A)/3.0 - 1e-12
    print(f"  [PASS] Thm S40(b)' {name}: exact |dA|={bdry} == formula={form:.0f} (e_{{2,k}}={e2}, >= d|A|/3={d*len(A)/3:.2f})")

# 4C. Independent Thm S40(c)' Galois orbit check for d=1,2,3
for d in (1, 2, 3):
    c3 = c2 = c1 = 0
    for w in itertools.product(range(7), repeat=d):
        if not any(w): continue
        if all(x not in (3,4) for x in w):
            assert all(x in (0,1,2,5,6) for x in w); c3 += 1
        if all(x not in (2,5) for x in w):
            assert all((2*x)%7 in (0,1,2,5,6) for x in w); c2 += 1
        if all(x not in (1,6) for x in w):
            assert all((3*x)%7 in (0,1,2,5,6) for x in w); c1 += 1
    assert c3 == c2 == c1 == 5**d - 1
print("  [PASS] Thm S40(c)': Galois orbit {w, 2w, 3w} exact across ALL 5^d-1 modes per class for d=1,2,3!")

# 4D. Independent check of G12-S1/S2 JSON numbers vs gen12_phase_d.md
with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/oracle/probe_spectrum_g12_results.json") as f:
    res_g12 = json.load(f)
assert res_g12["G12_S1"]["S1a"]["breaks_th"] is False
assert abs(res_g12["G12_S1"]["S1a"]["pobj"] - 121.168685) < 1e-4
assert abs(res_g12["G12_S1"]["S1a"]["dobj"] - 121.151374) < 1e-4
for k, exp_e2, exp_br in [("S1", 0.6667, 0.0610), ("S2", 0.2500, 0.0523), ("S3", 0.1515, 0.0855),
                           ("S4", 0.0486, 0.1288), ("S5", 0.0120, 0.1851), ("S5_lin", 0.0, 1.0)]:
    assert abs(res_g12["G12_S2"][k]["e2_over_dM"] - exp_e2) < 1e-4
    assert abs(res_g12["G12_S2"][k]["bragg_2w_ratio"] - exp_br) < 1e-4
print("  [PASS] G12-S1a & G12-S2 JSON numbers match gen12_phase_d.md identically.")
print(f"\nALL INDEPENDENT GEN 12 PHASE D (SPECTRUM) AUDITS COMPLETED IN {time.perf_counter()-t0:.2f}s (EXIT 0)!")
