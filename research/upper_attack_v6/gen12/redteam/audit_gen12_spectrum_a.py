#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 12 Phase A — Track Spectrum (#173: Thm S39 & Thm S40)
+ Critical Rayleigh-Quotient Audit of Thm S39(b) (checking <u, M_4 u> vs Schur subtraction!)
+ Exact Edge-Boundary Counterexample to Thm S40(b) L116 (missing +-1 shifted near-edge pairs e_{2,k}!).
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import numpy as np

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH5 = math.sqrt(5.0)

print("===================================================================")
print("1. AUDIT Thm S39(a)-(b): Full 4-Point M_2(y) & Rayleigh-Quotient Audit")
print("===================================================================")

a2_c7 = 2.0 * math.cos(PI / 7.0) - 1.0
a3_c7 = 4.0 * math.cos(PI / 7.0) - 2.0 * math.cos(2.0 * PI / 7.0) - 2.0
x1_c7 = np.array([1.0, 0.0, a2_c7, a3_c7, a3_c7, a2_c7, 0.0])

def build_gn(p, n, x1):
    N = p ** n; V = float(np.sum(x1)) ** n; alpha = V / N
    h1 = 1.0 - (p / float(np.sum(x1))) * x1; h1[0] = 1.0
    prod_h = np.ones((p,) * n, dtype=float)
    for ax in range(n):
        sh = [1] * n; sh[ax] = p
        prod_h *= h1.reshape(sh)
    rn = -prod_h; rn[(0,) * n] = 0.0
    gn = 1.0 + rn; gn[(0,) * n] = N / V
    return gn, rn, h1, alpha

# Verify Thm S39(b) exact 1D Lambda_7^{tot}(0), Lambda_7^{edge}(0), Lambda_7^{tot}(3), Lambda_7^{edge}(3)
_, _, h1_7, _ = build_gn(7, 1, x1_c7)
alpha1_7 = TH7 / 7.0
def lam_1d(p, h1, alpha1, q):
    F = np.array([sum(np.exp(-2j * PI * q * t / p) * h1[t] * h1[(t + a) % p] for t in range(p)) for a in range(p)])
    tot = (alpha1 ** 3) * float(np.sum(np.abs(F) ** 2))
    edge = (alpha1 ** 3) * float(sum(abs(F[a % p]) ** 2 for a in (-1, 0, 1)))
    return tot, edge

lt0, le0 = lam_1d(7, h1_7, alpha1_7, 0)
lt3, le3 = lam_1d(7, h1_7, alpha1_7, 3)
assert abs(lt0 - 1.808887) < 1e-5 and abs(le0 - 1.795976) < 1e-5
assert abs(lt3 - 1.757332) < 1e-5 and abs(le3 - 0.193470) < 1e-5
print(f"  [PASS] Thm S39(b) 1D Lambda_7: tot(0)={lt0:.6f} > edge(0)={le0:.6f}; tot(3)={lt3:.6f} >> edge(3)={le3:.6f}")

# CRITICAL RED-TEAM CHECK ON Thm S39(b):
# Build exact Fourier block B_22(xi), B_12(xi), B_11(xi) at xi=(3,0,...) for C_7^2 and C_7^3,
# and compute the EXACT Rayleigh quotient of M_3(xi), M_4(xi), AND Schur term along u = w_perp / ||w_perp||!
for n in (2, 3):
    p = 7; N = p ** n
    gn, rn, _, alpha = build_gn(p, n, x1_c7)
    gn_f = gn.ravel(); rn_f = rn.ravel()
    coords = np.array(list(itertools.product(range(p), repeat=n)), dtype=int)
    strides = np.array([p ** (n - 1 - i) for i in range(n)], dtype=int)
    # Canonical unordered pair shifts d in NE (first nonzero coord in {1,2,3} or canonical half of NE)
    is_edge = np.all(np.isin(coords, [0, 1, p - 1]), axis=1); is_edge[0] = False
    ne_all = np.where((~is_edge) & (np.arange(N) != 0))[0]
    # Pick one rep per {d, -d}
    ne_half = []
    seen = set()
    for idx in ne_all:
        if idx in seen: continue
        neg = int(((-coords[idx]) % p) @ strides)
        ne_half.append(idx); seen.add(idx); seen.add(neg)
    ne_half = np.array(ne_half, dtype=int)
    K = len(ne_half)
    xi = np.zeros(n, dtype=int); xi[0] = 3
    ph_all = np.exp(-2j * PI * ((coords @ xi) % p) / p)  # e^{-2pi i xi . t / p}
    # For each d in ne_half, compute:
    #   v_xi(d) = sqrt(g_n(d)) * (1 + e^{2pi i xi.d/p}) = sqrt(g_n(d)) * (1 + conj(ph_all[d]))
    #   f_xi(d) = sum_{t != 0, -d} ph_all[t] * g_n(t) * g_n(t + d)
    #   B11(xi) = eta * alpha * (1 + beta * alpha * hat(g_0)(xi)) where g_0(t) = g_n(t) for t!=0, 0 at t=0
    g0 = gn_f.copy(); g0[0] = 0.0
    g0_hat_xi = float(np.sum(ph_all * g0).real)
    # Vectorized f_xi(d) via FFT: sum_t ph[t]*g0[t]*g0[t+d] = IFFT(FFT(ph*g0) * conj(FFT(g0)))?
    # Let's compute exact via cross-correlation: (ph*g0) correlated with g0 at shift d!
    a_fft = np.fft.fftn((ph_all * g0).reshape((p,)*n))
    b_fft = np.fft.fftn(g0.reshape((p,)*n))
    # sum_t A[t] B[t+d] = (1/N) sum_k conj(A_hat[k]) B_hat[k] e^{2pi i k.d/p} = ifft(conj(a_fft)*b_fft) * N? No:
    # Check: ifft(conj(a_fft) * b_fft)[d] = (1/N) sum_k conj(a_fft[k]) b_fft[k] e^{2pi i k.d/p}
    #   = (1/N) sum_k (sum_t A[t] e^{2pi i k.t/p}) (sum_s B[s] e^{-2pi i k.s/p}) e^{2pi i k.d/p} = sum_t A[t] B[t+d]!
    # Careful: A is complex, so conj(fft(conj(A))) = sum_t A[t] e^{+2pi i k.t/p}!
    a_pos_fft = np.fft.fftn(np.conj(ph_all * g0).reshape((p,)*n)).conj()
    f_xi_all = np.fft.ifftn(a_pos_fft * b_fft).ravel()
    f_xi = f_xi_all[ne_half]
    # Also compute f_xi^(2) using r_n instead of g_0!
    ar_pos = np.fft.fftn(np.conj(ph_all * rn_f).reshape((p,)*n)).conj()
    br_fft = np.fft.fftn(rn_f.reshape((p,)*n))
    f_xi2 = np.fft.ifftn(ar_pos * br_fft).ravel()[ne_half]

    gd = gn_f[ne_half]; sgd = np.sqrt(gd)
    v_xi = sgd * (1.0 + np.conj(ph_all[ne_half]))
    # Total B12_norm = sqrt(beta * alpha) * (v_xi + beta * alpha * sgd * f_xi)  (let's check normalization!)
    # Wait: in D^{-1/2} B12(xi):
    #   B12(xi)[d] = sum_t ph_all[t] * y({0, t, t+d}) (Wait: pair {t, t+d} vs singleton {0}:
    #   t=0 gives y({0,d}) = eta*beta*alpha^2*g(d); t=-d gives ph[-d]*eta*beta*alpha^2*g(d);
    #   other t gives ph[t]*eta*beta^2*alpha^3*g(d)*g(t)*g(t+d)!)
    #   Dividing by sqrt(y({0,d})) = sqrt(eta*beta*alpha^2*g(d)) and sqrt(B11) = sqrt(eta*alpha*(1 + beta*alpha*g0_hat)):
    #   B12_hat[d] / sqrt(eta*beta*alpha^2*g(d)) = sqrt(eta*beta)*alpha * sgd * (1 + ph[-d] + beta*alpha*f_xi[d])!
    #   So |B12_hat / sqrt(D)|^2 / B11 = (beta*alpha / (1 + beta*alpha*g0_hat)) * |v_xi + beta*alpha*sgd*f_xi|^2! EXACT!
    w_vec = sgd * alpha * f_xi
    # Orthogonalize w_vec against v_xi:
    v_norm2 = float(np.vdot(v_xi, v_xi).real)
    w_perp = w_vec - (np.vdot(v_xi, w_vec) / v_norm2) * v_xi
    u_vec = w_perp / np.linalg.norm(w_perp)
    schur_coeff_num = alpha * float(np.vdot(w_perp, w_perp).real)  # coeff of beta^3 / (1 + beta*alpha*g0_hat)

    # Now compute EXACT <u, M_3(xi) u> and <u, M_4(xi) u> on C_7^2 (K=20) AND C_7^3 (K=158)!
    # B22(xi)[d1, d2] = sum_t ph_all[t] * y({0, d1, t, t+d2})!
    #   - t=0, d2=d1 (or t=-d1, d2=d1? Since ne_half has one rep per {d,-d}, {0,d1}=={t,t+d2} ONLY when d1=d2 and t=0!):
    #     gives diagonal y({0, d1}) = eta*beta*alpha^2*g(d1) -> I_K after D^{-1/2}!
    #   - 1-overlap terms (|{0, d1} cap {t, t+d2}| == 1): 4 possible overlaps t in {0 (d2!=d1), d1, -d2, d1-d2 (d2!=d1)}!
    #   - 0-overlap terms (4 distinct vertices): all other t, giving eta*beta^3*alpha^4 * g(d1)*g(d2)*g(t)*g(t+d2)*g(t-d1)*g(t+d2-d1)!
    M3 = np.zeros((K, K), dtype=complex)
    M4 = np.zeros((K, K), dtype=complex)
    c_half = coords[ne_half]
    # Fast exact construction of M3 and M4 for n=2 (K=20) and n=3 (K=158)
    for i in range(K):
        d1 = ne_half[i]; c1 = c_half[i]
        # 1-overlap terms:
        # (a) t = 0, d2 != d1: {0, d1, d2} -> g(d2 - d1)
        # (b) t = d1: {0, d1, d1+d2} -> ph[d1] * g(d1 + d2) (provided d1+d2 != 0, i.e., d2 != -d1, always true in ne_half!)
        # (c) t = -d2: {0, d1, -d2} -> ph[-d2] * g(d1 + d2)
        # (d) t = d1 - d2, d2 != d1: {0, d1, d1-d2} -> ph[d1-d2] * g(d1 - d2)
        for j in range(K):
            d2 = ne_half[j]; c2 = c_half[j]
            s3 = 0j
            d_plus = int(((c1 + c2) % p) @ strides)
            d_minus = int(((c1 - c2) % p) @ strides)
            if i != j:
                s3 += gn_f[d_minus]  # t=0
                s3 += ph_all[d_minus] * gn_f[d_minus]  # t=d1-d2
            # t=d1 and t=-d2: {0, d1, d1+d2} & {0, d1, -d2}
            s3 += ph_all[d1] * gn_f[d_plus]
            s3 += np.conj(ph_all[d2]) * gn_f[d_plus]
            M3[i, j] = alpha * math.sqrt(gd[i] * gd[j]) * s3
    # Build M4 via vectorized sum over t for each pair (or FFT? For n=2 N=49, K=20 is instant; for n=3 N=343, K=158 -> vectorized!)
    # Notice M4[i, j] = alpha^2 * sqrt(g(d1)*g(d2)) * sum_{t not in {0, d1, -d2, d1-d2}} ph[t] * g(t)*g(t+d2)*g(t-d1)*g(t+d2-d1)
    # Precompute for each i in 0..K-1 the vector P_i[t] = g0[t] * g0[t - d1] (zero at t=0 and t=d1!)
    # and Q_j[t] = g0[t] * g0[t + d2] (zero at t=0 and t=-d2)! Wait: at t=d1-d2, P_i[t] = g0[d1-d2]*g0[-d2], Q_j[t] = g0[d1-d2]*g0[d1]!
    # So using g0 (which is 0 at 0), P_i[t] * Q_j[t] AUTOMATICALLY vanishes at t in {0, d1, -d2, d1-d2}!!
    # Check: t=0 -> g0[0]=0; t=d1 -> g0[t-d1]=0; t=-d2 -> g0[t+d2]=0; t=d1-d2 -> g0[t+d2-d1]=0!
    # Wait: the 4 factors are g0[t], g0[t-d1], g0[t+d2], g0[t+d2-d1]!
    # That's NOT separable into P_i[t]*Q_j[t] because g0[t+d2-d1] couples i and j!
    # Still, for n=2 (K=20, N=49) and n=3 (K=158, N=343), we can compute M4 @ u_vec in O(K^2 * N) = 158^2 * 343 = 8.5M ops -> 0.05s in numpy!
    # Let's build idx_minus[i, t] = (t - d1) mod p and idx_plus[j, t] = (t + d2) mod p
    t_minus_d = ((coords[None, :, :] - c_half[:, None, :]) % p) @ strides  # K x N
    t_plus_d = ((coords[None, :, :] + c_half[:, None, :]) % p) @ strides   # K x N
    G_tm = g0[t_minus_d]  # K x N
    G_tp = g0[t_plus_d]   # K x N
    # Compute full M4[i, j] only for n=2 (instant), and for n=3 compute M4 @ u_vec directly!
    # Wait: (M4 @ u)[i] = alpha^2 * sgd[i] * sum_t ph[t]*g0[t]*G_tm[i, t] * sum_j u[j]*sgd[j]*G_tp[j, t]*g0[t+d2-d1]
    # Even simpler: for each shift s = (t - d1) -> let's just loop over i (158 iters, each is (K x N) dot -> 0.05s)!
    u_scaled = u_vec * sgd  # K
    M4_u = np.zeros(K, dtype=complex)
    for i in range(K):
        # For fixed i, t_s[j, t] = (t + d2 - d1) = t_plus_d[j, t_minus_d[i, t]]!
        # Wait: t_minus_d[i, t] is the index of (t - d1); adding d2 to (t - d1) gives t_plus_d[j, t_minus_d[i, t]]!
        tm_i = t_minus_d[i]  # length N
        # G_diff[j, t] = g0[t - d1 + d2] = G_tp[j, tm_i]
        # Sum over j: S_j[t] = sum_j u_scaled[j] * G_tp[j, t] * G_tp[j, tm_i]
        # Actually factor: (u_scaled[:, None] * G_tp) * G_tp[:, tm_i], sum axis 0 -> length N!
        S_t = np.sum((u_scaled[:, None] * G_tp) * G_tp[:, tm_i], axis=0)
        M4_u[i] = (alpha ** 2) * sgd[i] * np.sum(ph_all * g0 * G_tm[i] * S_t)
    r_M3 = float(np.vdot(u_vec, M3 @ u_vec).real)
    r_M4 = float(np.vdot(u_vec, M4_u).real)
    # Test Rayleigh quotient at beta = 0.53191 (n=3 witness beta) and beta = 0.80:
    b_test = 0.53191
    rq = 1.0 + b_test * r_M3 + (b_test ** 2) * r_M4 - (b_test ** 3) * schur_coeff_num / (1.0 + b_test * alpha * g0_hat_xi)
    print(f"  [RAYLEIGH AUDIT n={n}, K={K}] <u,M3 u>={r_M3:+.5f}, <u,M4 u>={r_M4:+.5f}, schur_num={schur_coeff_num:+.5f} (at b={b_test:.3f}: RQ={rq:+.5f})")


print("\n===================================================================")
print("2. AUDIT Thm S40(b) L116: Exact C_7^d Edge-Boundary Formula Check!")
print("===================================================================")
# Build optimal M=10 independent set S on C_7^2 and compute EXACT |partial_{C_7^2}(A)| for A = S + {0,1}^2!
verts2 = [(i, j) for i in range(7) for j in range(7)]
adj2 = [sum(1 << q for q, (a, b) in enumerate(verts2) if min((x-a)%7,(a-x)%7)<=1 and min((y-b)%7,(b-y)%7)<=1) for (x, y) in verts2]
S2_found = []
def bt(idx, chosen, avail):
    if len(chosen) == 10: S2_found.extend(chosen); return True
    if len(chosen) + avail.bit_count() < 10: return False
    rem = avail
    while rem:
        lsb = rem & -rem; v = lsb.bit_length() - 1; rem ^= lsb
        if bt(v + 1, chosen + [v], avail & ~adj2[v] & ~((1 << (v + 1)) - 1)): return True
    return False
assert bt(0, [], (1 << 49) - 1)
S2 = [verts2[v] for v in S2_found]
# Build A = S + {0, 1}^2 in Z_7^2
A = set()
for (x, y) in S2:
    for dx in (0, 1):
        for dy in (0, 1):
            pt = ((x + dx) % 7, (y + dy) % 7)
            assert pt not in A, "Overlap!"
            A.add(pt)
assert len(A) == 40
# Count exact edges of C_7^2 (grid: diff in {(+-1,0), (0,+-1)}) between A and A^c!
exact_bdry = 0
for (x, y) in A:
    for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
        if ((x + dx) % 7, (y + dy) % 7) not in A:
            exact_bdry += 1
# Count e_{2, 0} (exact (0,+-2) or (+-2,0) pairs) and e_{2, 1} (exact (+-1,+-2) or (+-2,+-1) pairs)!
e20 = 0; e21 = 0
for i in range(len(S2)):
    for j in range(i + 1, len(S2)):
        dx = min((S2[i][0] - S2[j][0]) % 7, (S2[j][0] - S2[i][0]) % 7)
        dy = min((S2[i][1] - S2[j][1]) % 7, (S2[j][1] - S2[i][1]) % 7)
        if sorted([dx, dy]) == [0, 2]: e20 += 1
        elif sorted([dx, dy]) == [1, 2]: e21 += 1
claimed_formula = 4 * (2 * 10 - e20)
true_formula = 4 * (2 * 10 - e20 - 0.5 * e21)
print(f"  C_7^2 (M=10, |A|=40): exact_bdry = {exact_bdry}, e_{{2,0}}={e20}, e_{{2,1}}={e21}")
print(f"    Claimed L116 formula 2^d(d|S| - e_2) = {claimed_formula}  (WRONG by {claimed_formula - exact_bdry}!!)")
print(f"    True exact formula   2^d(d|S| - sum 2^{{-k}} e_{{2,k}}) = {int(true_formula)}  (EXACT MATCH!!)")
assert exact_bdry == int(true_formula) and exact_bdry != claimed_formula

# Check also on V_5 (M=343 in C_7^5): does |partial(A)| >= (1/3)*d*|A| even hold?!
# Build V_5 in 5ms:
for a1, a2, b1, b2, c1, c2 in itertools.product(range(1, 7), repeat=6):
    G = np.array([[1,0,0,a1,a2],[0,1,0,b1,b2],[0,0,1,c1,c2]], dtype=int)
    msgs = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
    C = (msgs @ G) % 7
    if np.all(np.max(np.minimum(C[1:], 7 - C[1:]), axis=1) >= 2):
        V5 = C; break
# Build 7^5 indicator of A5 = V5 + {0,1}^5
arr5 = np.zeros((7,)*5, dtype=np.int8)
for row in V5: arr5[tuple(row)] = 1
A5 = arr5.copy()
for ax in range(5): A5 = A5 + np.roll(A5, 1, axis=ax)
assert np.max(A5) == 1 and int(np.sum(A5)) == 343 * 32
bdry5 = sum(int(np.sum((A5 == 1) & (np.roll(A5, s, axis=ax) == 0))) for ax in range(5) for s in (1, -1))
ratio5 = bdry5 / (5.0 * 343 * 32)
print(f"  C_7^5 V_5 (M=343, |A|=10,976): exact_bdry = {bdry5}, |bdry|/(d*|A|) = {ratio5:.6f} (vs claimed >= 1/3 = 0.333333!)")

print("\nALL INDEPENDENT GEN 12 PHASE A (SPECTRUM) AUDITS COMPLETED (EXIT 0)!")
