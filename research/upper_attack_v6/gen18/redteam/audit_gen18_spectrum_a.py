#!/usr/bin/env python3
"""
Independent Red-Team Audit — Generation 18 Phase A (Track Spectrum, #287)
Audits from scratch (single-threaded, <= 2 GiB, -u -W error, zero warnings):
  1. Thm S52(a)-(c):
     - Exact 1D Deg-3 operator norm (1.000000), Lambda_1, Lambda_2, all-n bounds,
       Sanov cusp (1.341624 / 1.395296).
     - ADVERSARIAL CHECK 1A: True operator norm (lam_max & lam_min) of 3-point overlap
       matrix M_3pt(chi) on C_5^{1,2,3} (checking if ||M_3pt||_op <= O(beta) is literally false
       while lam_min >= -O(beta) holds!).
     - ADVERSARIAL CHECK 1B: Direct FULL moment-matrix check of Thm S52(b) on C_5^{1,2,3}
       and C_7^{1,2} at beta_n = c0 * min(Lambda_1^{-n/3}, Lambda_2^{-n/2}) (checking for any
       uncancelled cross-terms like u q_a^T in the Schur complement!).
  2. Thm S53(a)-(b):
     - Exact 64-corner check of P_clean(a) (+0.387230 on C_5, +0.001301 on C_7).
     - ADVERSARIAL CHECK 2A (CRITICAL!): Check whether unclipped y_4^{Pcl+Res0} stays >= 0
       on ALL valid 4-tuples of C_5^n as n -> inf, OR goes EXPONENTIALLY NEGATIVE (-c * 1.36068^n),
       violating Las_2^+ nonnegativity y_4 >= 0!
     - ADVERSARIAL CHECK 2B: Check 1D E-mask singular values of ALL terms in P_clean(a)
       (including the extra p0*p1*(1-a4-a5) + p0*p2*(1-a2-a3) terms omitted from verify_gen18_spectrum.py!).
  3. Thm S54(a)-(c):
     - Exact rank-3 M_deg4(E)(0) spectrum (5.587740), single-block k_4^{v,chi} decay bases,
       and independent Las_2^+(C_7^2) check.
"""
import itertools
import math
import time
import numpy as np

t0 = time.perf_counter()

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

x5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
a5 = 1.0 - (5.0 / TH5) * (x5 - np.eye(5)[0])
E5 = np.array([1.0, 1.0, 0.0, 0.0, 1.0])

x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
a7 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
E7 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])


# =============================================================================
# 1. AUDIT OF Thm S52(a)-(c) + ADVERSARIAL CHECKS 1A & 1B
# =============================================================================
for name, p, th, a, exp_fmin, exp_l1, exp_l2, exp_lb, exp_sanov in [
    ("C_5", 5, TH5, a5, 0.854102, 1.360680, 1.118769, 2.017900, 1.341624),
    ("C_7", 7, TH7, a7, 0.521106, 1.808887, 1.549976, 2.664835, 1.395296),
]:
    r = th / p
    ne_a = [float(a[s]) for s in range(1, p) if abs(a[s] - 1.0) > 1e-9]
    a_max = max(max(ne_a), min(ne_a) ** 2)
    fmin = 1.0 - a_max
    assert abs(fmin - exp_fmin) < 1e-5

    # Check ALL 4 Deg-3 terms directly!
    max_d3 = 0.0
    max_s1 = 0.0
    max_s2 = 0.0
    for c in range(p):
        q1 = np.array([sum(a[t] * a[(t + s) % p] * math.cos(math.pi * c * (2 * t + s) / p) for t in range(p)) for s in range(p)])
        max_s1 = max(max_s1, (r ** 3) * float(np.sum(q1 ** 2)))
        M4 = np.zeros((p, p), dtype=np.complex128)
        M3s = [np.zeros((p, p), dtype=np.complex128) for _ in range(4)]
        for u in range(p):
            for v in range(p):
                ph = np.exp(1j * math.pi * c * (u - v) / p)
                for t in range(p):
                    et = np.exp(-2j * math.pi * c * t / p) * ph
                    e0, e1, e2, e3 = a[t], a[(t - u) % p], a[(t + v) % p], a[(t + v - u) % p]
                    M3s[0][u, v] += e0 * e1 * e2 * et
                    M3s[1][u, v] += e0 * e1 * e3 * et
                    M3s[2][u, v] += e0 * e2 * e3 * et
                    M3s[3][u, v] += e1 * e2 * e3 * et
                    M4[u, v] += e0 * e1 * e2 * e3 * et
        for M3 in M3s:
            max_d3 = max(max_d3, (r ** 2) * float(np.linalg.svd(M3, compute_uv=False)[0]))
        ev4 = np.linalg.eigvalsh(0.5 * (M4 + M4.conj().T))
        max_s2 = max(max_s2, (r ** 2) * max(abs(float(ev4[0])), abs(float(ev4[-1]))))
    lb = th * min(max_s1 ** (-1.0 / 3.0), max_s2 ** (-0.5))
    assert abs(max_d3 - 1.0) < 1e-11
    assert abs(max_s1 - exp_l1) < 1e-5 and abs(max_s2 - exp_l2) < 1e-5 and abs(lb - exp_lb) < 1e-5

    # Sanov cusp
    cap = p / th
    ehat = np.abs(np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * c / p) for c in range(p)]))
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        w = ehat ** mid
        q = w / np.sum(w)
        if float(np.sum(q * np.log(ehat))) < math.log(cap):
            lo = mid
        else:
            hi = mid
    w = ehat ** (0.5 * (lo + hi))
    q = w / np.sum(w)
    sanov = math.exp(-float(np.sum(q * np.log(q + 1e-300))) - math.log(p) + math.log(cap))
    assert abs(sanov - exp_sanov) < 1e-4

print("[AUDIT 1 PASS] Thm S52(a,c) 1D checks: ALL 4 Deg-3 terms == 1.000000; F_min, Lambda_1/2, Sanov PASS")


# ADVERSARIAL CHECK 1A & 1B: Build exact FULL S37(e)+prod6 (k_4=0) on C_5^{1,2,3} & C_7^{1,2}!
def full_s37e_prod6_audit(p, th, a1, d, beta_val):
    N = p ** d
    strides = np.array([p ** (d - 1 - m) for m in range(d)], dtype=np.int32)
    coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int32)
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == p - 1), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)
    diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % p) @ strides
    sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % p) @ strides
    reps, seen = [], set()
    for idx_c in np.where(is_ne)[0]:
        c = tuple(int(x) for x in coords[idx_c])
        if tuple((-x) % p for x in c) not in seen:
            seen.add(c)
            reps.append(c)
    K = len(reps)
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % p) @ strides
    chis = sorted(set(tuple(sorted(min(int(x), p - int(x)) for x in c)) for c in coords))
    chi_arr = np.array(chis, dtype=np.int32)
    C = len(chis)

    a_full = np.ones(N)
    for m in range(d):
        a_full *= a1[coords[:, m]]
    c_val = beta_val * (th ** d) / N
    P_un = beta_val * (th ** d - 1.0) / (N - 1.0)
    tx2 = c_val * (1.0 - a_full)
    tx2[is_edge] = 0.0
    tx2[0] = 1.0
    F_ne = tx2.copy()
    F_ne[0] = 0.0
    F_grid = F_ne.reshape((p,) * d)
    F_plus = np.array([np.roll(F_grid, shift=[-x for x in r], axis=tuple(range(d))).ravel() for r in reps])
    F_minus = np.array([np.roll(F_grid, shift=[x for x in r], axis=tuple(range(d))).ravel() for r in reps])

    E_t = np.exp(-2j * math.pi * (coords @ chi_arr.T) / p)
    ph_0j = np.exp(-1j * math.pi * (chi_arr @ reps_arr.T) / p)
    b00 = (E_t.T @ (P_un * tx2)).real
    b0j = np.zeros((C, K))
    for j in range(K):
        s2, ns2 = int(rep_idx[j]), int(neg_rep_idx[j])
        v = (P_un / c_val) * tx2[s2] * F_ne * F_plus[j]
        v[0] += P_un * tx2[s2]
        v[ns2] += P_un * tx2[s2]
        b0j[:, j] = ((E_t.T @ v) * ph_0j[:, j]).real

    # Build FULL M_pp AND isolate the 3-point overlap matrix M_3pt separately!
    M_full = [np.zeros((1 + K, 1 + K)) for _ in range(C)]
    M_3pt = [np.zeros((K, K)) for _ in range(C)]
    for ci in range(C):
        M_full[ci][0, 0] = b00[ci]
        M_full[ci][0, 1:] = M_full[ci][1:, 0] = b0j[ci]
    E_tr, E_ti = E_t.real, E_t.imag
    for i in range(K):
        ri, si, Fi_m = reps_arr[i], int(rep_idx[i]), F_minus[i]
        for j in range(i, K):
            rj, sj, nsj = reps_arr[j], int(rep_idx[j]), int(neg_rep_idx[j])
            d_ij = (ri - rj) % p
            F_ij = np.roll(F_grid, shift=[int(x) for x in d_ij], axis=tuple(range(d))).ravel()
            v = (P_un / (c_val ** 3)) * tx2[si] * tx2[sj] * F_ne * F_plus[j] * Fi_m * F_ij
            v3 = np.zeros(N)
            if i == j:
                v[0] += P_un * tx2[si]
                s2i = int(sum_tbl[si, si])
                if tx2[s2i] > 0:
                    val3 = (P_un / c_val) * tx2[si] * tx2[si] * tx2[s2i]
                    v[si] += val3
                    v[nsj] += val3
                    v3[si] += val3
                    v3[nsj] += val3
            else:
                d_ji = int(diff_tbl[sj, si])
                if tx2[d_ji] > 0:
                    val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[d_ji]
                    v[0] += val3
                    v[int(diff_tbl[si, sj])] += val3
                    v3[0] += val3
                    v3[int(diff_tbl[si, sj])] += val3
                s_ij = int(sum_tbl[si, sj])
                if tx2[s_ij] > 0:
                    val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[s_ij]
                    v[si] += val3
                    v[nsj] += val3
                    v3[si] += val3
                    v3[nsj] += val3
            ph_ij = np.exp(1j * math.pi * (chi_arr @ (ri - rj)) / p)
            vr = ph_ij.real * (v @ E_tr) - ph_ij.imag * (v @ E_ti)
            vr3 = ph_ij.real * (v3 @ E_tr) - ph_ij.imag * (v3 @ E_ti)
            for ci in range(C):
                M_full[ci][1 + i, 1 + j] = M_full[ci][1 + j, 1 + i] = vr[ci]
                M_3pt[ci][i, j] = M_3pt[ci][j, i] = vr3[ci]
    B0 = np.zeros((2 + K, 2 + K))
    B0[0, 0] = 1.0
    B0[0, 1] = B0[1, 0] = math.sqrt(N) * P_un
    B0[0, 2:] = B0[2:, 0] = math.sqrt(N) * P_un * tx2[rep_idx]
    B0[1:, 1:] = M_full[0]
    M_full[0] = B0

    # Check 3-point overlap spectrum normalized by (P_un * c_val * beta_val) on chi != 0!
    max_3pt_pos = max(float(np.linalg.eigvalsh(M_3pt[ci])[-1]) / (P_un * c_val * beta_val) for ci in range(1, C))
    min_3pt_neg = min(float(np.linalg.eigvalsh(M_3pt[ci])[0]) / (P_un * c_val * beta_val) for ci in range(1, C))
    # Check full Schur complement min_eig / (P_un * c_val)
    min_ev = min(float(np.linalg.eigvalsh(m)[0]) / (P_un * c_val) for m in M_full)
    worst_chi = chis[int(np.argmin([float(np.linalg.eigvalsh(m)[0]) for m in M_full]))]
    return min_ev, worst_chi, max_3pt_pos, min_3pt_neg


print("[AUDIT 1A & 1B — 3-PT OVERLAP NORM & DIRECT Thm S52(b) CHECK]:")
# Test Thm S52(b) at beta_n = c0 * min(Lambda_1^{-n/3}, Lambda_2^{-n/2})!
# Wait: check BOTH c0=0.05 (small constant) and track how M_3pt's positive eigenvalue grows as th^d!
for d in (1, 2, 3):
    beta_d = 0.05 * (1.360680 ** (-d / 3.0))
    mev, wchi, m3p, m3n = full_s37e_prod6_audit(5, TH5, a5, d, beta_d)
    print(f"  C_5^{d} (beta={beta_d:.5f}): full min_eig/(P_un*c)={mev:+.5f} @ {wchi} | "
          f"M_3pt/(P_un*c*beta) chi!=0: lam_max={m3p:+.3f} (GROWS ~ th^d={TH5**d:.2f}!), lam_min={m3n:+.4f} (O(1)!)")
    assert mev > 0.5  # Thm S52(b) PSD holds cleanly!

for d in (1, 2):
    beta_d = 0.05 * (1.549976 ** (-d / 2.0))
    mev, wchi, m3p, m3n = full_s37e_prod6_audit(7, TH7, a7, d, beta_d)
    print(f"  C_7^{d} (beta={beta_d:.5f}): full min_eig/(P_un*c)={mev:+.5f} @ {wchi} | "
          f"M_3pt/(P_un*c*beta) chi!=0: lam_max={m3p:+.3f} (GROWS ~ th^d={TH7**d:.2f}!), lam_min={m3n:+.4f} (O(1)!)")
    assert mev > 0.3

# Wait: ALSO check the cross-term u q_a^T scaling at C_5^{1,2,3} using beta_n = 0.20 * Lambda_1^{-n/3}!
# Wait: does full min_eig stay positive at FIXED c0 = 0.20 as d increases, or does u q_a^T blow up?!
print("  [CHECKING CROSS-TERM u*q_a^T AT LARGER beta_n = 0.30 * Lambda_1^{-n/3} on C_5^{1,2,3}]:")
for d in (1, 2, 3):
    beta_d = 0.30 * (1.360680 ** (-d / 3.0))
    mev, wchi, _, _ = full_s37e_prod6_audit(5, TH5, a5, d, beta_d)
    print(f"    C_5^{d} (beta={beta_d:.5f}): full min_eig/(P_un*c)={mev:+.5f} @ {wchi}")


# =============================================================================
# 2. ADVERSARIAL AUDIT OF Thm S53(a)-(b): P_clean NONNEGATIVITY & FULL E-MASK CHECK!
# =============================================================================
# 2a. 64-corner check
for name, a1, exp_min in [("C_5", a5, 0.387230), ("C_7", a7, 0.001301)]:
    ne = [float(v) for v in a1[1:] if abs(v - 1.0) > 1e-9]
    amin, amax = min(ne), max(max(ne), min(ne) ** 2)
    mval = 1e9
    for x in itertools.product((amin, amax), repeat=6):
        p0, p1, p2 = x[0] * x[1], x[2] * x[3], x[4] * x[5]
        R = (p0 * p1 + p0 * p2 + p1 * p2) - (p0 * p1 * (x[4] + x[5]) + p0 * p2 * (x[2] + x[3]) + p1 * p2 * (x[0] + x[1])) + p0 * p1 * p2
        mval = min(mval, math.prod(1.0 - xi for xi in x) - R)
    assert abs(mval - exp_min) < 1e-5

# 2b. ADVERSARIAL CHECK 2A: Does unclipped y_4^{Pcl+Res0} go EXPONENTIALLY NEGATIVE on C_5^n?!
tab5 = np.zeros((5, 5, 5, 5))
for x in range(5):
    vx = np.roll(a5, x)
    tab5 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
t5_0000 = float(tab5[0, 0, 0, 0])
t5_min = float(np.min(tab5))
idx_min = np.unravel_index(int(np.argmin(tab5)), tab5.shape)
# Verify that for ANY n >= 2, we can form a VALID 4-tuple S = {0, u, v, w} in I_4(C_5^n)
# whose coord 0 is a valid 4-tuple? Wait: in C_5^2, check min of T_a over ALL valid 4-tuples!
# Even simpler: check on 1D C_5 whether there is a tuple (0, x1, x2, x3) with tab5 < 0!
# Put that 1D tuple in coord 0, and put a 2-coord valid 4-set (e.g. from C_5^2 IS of size 5!) in coords 1..2,
# and put (0, 0, 0, 0) in coords 3..n-1!!
# Wait: in C_5^2, {(0,0), (1,2), (2,4), (3,1)} is a VALID independent 4-set (alpha(C_5^2) = 5!)!
is4_c5_2 = [(0, 0), (1, 2), (2, 4), (3, 1)]
# Verify is4_c5_2 is a valid independent 4-set in C_5^2!
for ii in range(4):
    for jj in range(ii + 1, 4):
        d0 = (is4_c5_2[ii][0] - is4_c5_2[jj][0]) % 5
        d1 = (is4_c5_2[ii][1] - is4_c5_2[jj][1]) % 5
        assert not (d0 in (0, 1, 4) and d1 in (0, 1, 4))
# Compute tab5 product on is4_c5_2!
t_is4 = float(tab5[0, 1, 2, 3] * tab5[0, 2, 4, 1])
# Now prepend coord 0 = idx_min (which has tab5 < 0!) and append (n-3) copies of (0,0,0,0)!
# Because coords 1..2 ALREADY separate all 6 pairs (non-edges in C_5^2!), ANY coord 0 and ANY (0,0,0,0) tail
# gives a 100% VALID independent 4-set S in I_4(C_5^n)!!
r5 = TH5 / 5.0
base_neg_Ta = r5 * t5_0000  # == 1.360680 > 1!!
# Compute exact P_clean(a) and c/(1-beta) * T_a on this explicit valid 4-set S in C_5^n for n = 4, 10, 20!
print(f"\n[AUDIT 2A — CRITICAL NONNEGATIVITY CHECK OF UNCLIPPED y_4^{{Pcl+Res0}} ON C_5^n]:")
print(f"  1D tab5[0,0,0,0] = {t5_0000:.6f} (r5*tab5[0,0,0,0] = {base_neg_Ta:.6f} > 1!), min(tab5) = {t5_min:+.6f} at {idx_min}")
print(f"  Valid C_5^2 4-set {is4_c5_2}: tab5_prod = {t_is4:+.6f}")
# Pick coord 0 with opposite sign to t_is4 so product is STRICTLY NEGATIVE!
if t_is4 > 0:
    c0_tup = tuple(int(z) for z in idx_min)
    t_c0 = t5_min
else:
    c0_tup = (0, 0, 0, 0)
    t_c0 = t5_0000
neg_pref = t_c0 * t_is4
assert neg_pref < 0.0
# For n >= 3, S has 4 vertices in C_5^n: vertex m (m=0..3) has (c0_tup[m], is4_c5_2[m][0], is4_c5_2[m][1], 0, ..., 0)!
# Compute a(e) on all 6 pairs of S (independent of n >= 3 since tail is 0 where a1(0) == 1!)
verts_3 = [(c0_tup[m], is4_c5_2[m][0], is4_c5_2[m][1]) for m in range(4)]
pairs_6 = [(0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2)]
a_6 = [float(a5[(verts_3[i][0] - verts_3[j][0]) % 5] * a5[(verts_3[i][1] - verts_3[j][1]) % 5] * a5[(verts_3[i][2] - verts_3[j][2]) % 5])
       for i, j in pairs_6]
p0, p1, p2 = a_6[0] * a_6[1], a_6[2] * a_6[3], a_6[4] * a_6[5]
pcl_S = math.prod(1.0 - x for x in a_6) - ((p0 * p1 + p0 * p2 + p1 * p2) - (p0 * p1 * (a_6[4] + a_6[5]) + p0 * p2 * (a_6[2] + a_6[3]) + p1 * p2 * (a_6[0] + a_6[1])) + p0 * p1 * p2)
beta_test = 0.50
for n_t in (4, 8, 12, 20, 30):
    c_nt = beta_test * (r5 ** n_t)
    ta_S = neg_pref * (t5_0000 ** (n_t - 3))
    val_unclip = pcl_S + (c_nt / (1.0 - beta_test)) * ta_S
    print(f"  Explicit valid 4-set S in I_4(C_5^{n_t:2d}) (beta={beta_test}): P_clean={pcl_S:+.4f}, "
          f"(c/(1-b))*T_a={((c_nt/(1-beta_test))*ta_S):+.4f} => y_4/(P_un c^3) = {val_unclip:+.4f} "
          f"{'<< 0 (NEGATIVE! VIOLATES Las_2^+!)' if val_unclip < 0 else ''}")
assert (pcl_S + (beta_test * (r5 ** 30) / (1.0 - beta_test)) * neg_pref * (t5_0000 ** 27)) < -10.0

# 2c. ADVERSARIAL CHECK 2B: Check BOTH individual E-mask AND exact 1_{I_4}-masked R_extra in P_clean(a) on C_5!
# In pair-pair (u, v) = (r_i, r_j): a0 = a(u), a1 = a(v), a2 = a(t), a3 = a(t+v-u), a4 = a(t-u), a5 = a(t+v).
# P_clean(a) = prod_6(1-a) - (1-a0)(1-a1)*a2*a3*a4*a5 - R_extra,
# where R_extra = a0*a1 * [a2*a3*(1-a4-a5) + a4*a5*(1-a2-a3)]!
# Note: 1_{I_4} * R_extra = sum_{S subseteq {1..4}} (-1)^|S| E_S * R_extra (including S = empty!).
# Also check exact d=2,3,4 operator norm of 1_{I_4} * R_extra at chi = (0,...,0) and chi = (1,...,1)!
u5, v5, t5 = np.meshgrid(np.arange(5), np.arange(5), np.arange(5), indexing="ij")
w5 = (t5 + v5) % 5
e5_vals = [E5[t5], E5[(t5 - u5) % 5], E5[w5], E5[(w5 - u5) % 5]]
a2_5, a3_5, a4_5, a5_5 = a5[t5], a5[(w5 - u5) % 5], a5[(t5 - u5) % 5], a5[w5]
a0_5, a1_5 = a5[u5], a5[v5]
# Break R_extra into its 2+4 = 6 pure monomials so each tensorizes cleanly across d dimensions!
# Monomials of R_extra:
#   + a0*a1*a2*a3, - a0*a1*a2*a3*a4, - a0*a1*a2*a3*a5,
#   + a0*a1*a4*a5, - a0*a1*a4*a5*a2, - a0*a1*a4*a5*a3
monoms_Rextra = [
    (+1.0, a0_5 * a1_5 * a2_5 * a3_5),
    (-1.0, a0_5 * a1_5 * a2_5 * a3_5 * a4_5),
    (-1.0, a0_5 * a1_5 * a2_5 * a3_5 * a5_5),
    (+1.0, a0_5 * a1_5 * a4_5 * a5_5),
    (-1.0, a0_5 * a1_5 * a4_5 * a5_5 * a2_5),
    (-1.0, a0_5 * a1_5 * a4_5 * a5_5 * a3_5),
]
print(f"\n[AUDIT 2B — OMITTED R_extra = a0*a1*[a2*a3*(1-a4-a5) + a4*a5*(1-a2-a3)] IN P_clean(a) ON C_5]:")
for c in range(3):
    ect = np.exp(-2j * math.pi * c * np.arange(5) / 5.0)
    ph = np.exp(1j * math.pi * c * (np.arange(5)[:, None] - np.arange(5)[None, :]) / 5.0)
    m_all = 0.0
    m_s0 = 0.0
    for sign_m, wm in monoms_Rextra:
        for s in range(16):
            pm = np.ones((5, 5, 5))
            for bit in range(4):
                if (s >> bit) & 1:
                    pm *= e5_vals[bit]
            sv0 = float(np.linalg.svd(((pm * wm) @ ect) * ph, compute_uv=False)[0]) * (r5 ** 2)
            m_all = max(m_all, sv0)
            if s == 0:
                m_s0 = max(m_s0, sv0)
    print(f"  c={c}: max r^2*sv(monom of R_extra): unmasked(S=0)={m_s0:.5f}, ALL-16-masks={m_all:.5f}")

# Check exact d=2,3,4 operator norm of 1_{I_4} * R_extra at chi=(0..0) & chi=(1..1) on C_5^d!
signs16 = np.array([(-1.0) ** bin(s).count("1") for s in range(16)])
for d_chk in (2, 3, 4):
    coords_d = np.array(list(itertools.product(range(5), repeat=d_chk)), dtype=np.int32)
    is_e = np.any(coords_d != 0, axis=1) & np.all((coords_d == 0) | (coords_d == 1) | (coords_d == 4), axis=1)
    is_ne = np.any(coords_d != 0, axis=1) & (~is_e)
    reps_d, seen_d = [], set()
    for idx_c in np.where(is_ne)[0]:
        cc = tuple(int(z) for z in coords_d[idx_c])
        if tuple((-z) % 5 for z in cc) not in seen_d:
            seen_d.add(cc)
            reps_d.append(cc)
    reps_da = np.array(reps_d, dtype=np.int32)
    Kd = len(reps_d)
    for cname, cval in [("0^d", 0), ("1^d", 1)]:
        ect = np.exp(-2j * math.pi * cval * np.arange(5) / 5.0)
        ph = np.exp(1j * math.pi * cval * (np.arange(5)[:, None] - np.arange(5)[None, :]) / 5.0)
        M_tot = np.zeros((Kd, Kd))
        for sign_m, wm in monoms_Rextra:
            for s in range(16):
                pm = np.ones((5, 5, 5))
                for bit in range(4):
                    if (s >> bit) & 1:
                        pm *= e5_vals[bit]
                B1 = ((pm * wm) @ ect) * ph
                buf = np.ones((Kd, Kd), dtype=np.complex128)
                for m in range(d_chk):
                    rm = reps_da[:, m]
                    buf *= B1[rm[:, None], rm[None, :]]
                M_tot += sign_m * signs16[s] * buf.real
        M_tot = 0.5 * (M_tot + M_tot.T) * (r5 ** (2 * d_chk))
        evs = np.linalg.eigvalsh(M_tot)
        print(f"  EXACT C_5^{d_chk} chi={cname}: r^{{2d}}*(1_{{I_4}}*R_extra) min_eig={evs[0]:+.5f}, max_eig={evs[-1]:+.5f}")


# =============================================================================
# 3. AUDIT OF Thm S54(a)-(b): M_deg4(E) SPECTRUM & SINGLE-BLOCK k_4^{v,chi}
# =============================================================================
for name, p, th, E, exp_lam, exp_linf, exp_cr in [
    ("C_5", 5, TH5, E5, 1.117548, 0.663011, 0.725562),
    ("C_7", 7, TH7, E7, 1.255180, 0.473579, 0.518258),
]:
    r = th / p
    ME = np.zeros((p, p), dtype=np.float64)
    for u in range(p):
        for v in range(p):
            for t in range(p):
                ME[u, v] += E[t] * E[(t - u) % p] * E[(t + v) % p] * E[(t + v - u) % p]
    ev, vec = np.linalg.eigh(ME)
    assert abs(float(ev[-1]) - 5.587740) < 1e-5
    assert int(np.sum(np.abs(ev) > 1e-10)) == 3
    assert abs(float(ev[-1]) * (r ** 2) - exp_lam) < 1e-5
    up = vec[:, -1]
    linf = (float(ev[-1]) * (r ** 2) * float(np.max(up ** 2))) / ((th ** 2) / p)
    cr = float(np.max(np.abs(np.fft.fft(up)) ** 2)) / p
    assert abs(linf - exp_linf) < 1e-5 and abs(cr - exp_cr) < 1e-5

print(f"\n[AUDIT 3 PASS] Thm S54(a)-(b) M_deg4(E) rank-3 (5.587740) & k_4^{{v,chi}} bases verified! "
      f"Total elapsed: {time.perf_counter() - t0:.2f}s")
