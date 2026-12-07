import math
import time
import numpy as np
from scipy.optimize import linprog, minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
T2 = 2.0 * math.cos(3.0 * math.pi / 7.0)
T3 = 2.0 * math.cos(5.0 * math.pi / 7.0)
U1, U2, U3 = 1.0 / T1, 1.0 / T2, 1.0 / T3
W1_LOV = np.array([1.0, T1 - 1.0, 1.0 / (T1 + 1.0), 0.0, 0.0, 1.0 / (T1 + 1.0), T1 - 1.0])

# 1. VERIFY THE EXACT CHIRAL LOVASZ-CUBIC MASTER IDENTITY ON C_5^2, C_5^4, C_7^1, C_7^2, C_7^3!
print("=== 1. VERIFY CHIRAL LOVASZ-CUBIC MASTER IDENTITY (EXACT ZERO-ERROR + C_5^2 TIGHTNESS) ===")
def verify_chiral_master(name, S, n):
    d = S.ndim
    N = n ** d
    M = float(np.sum(S))
    theta = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    Delta = (theta ** d) / M - 1.0
    Shat = np.fft.fftn(S)
    fq = np.arange(n)
    # m_{1,+}(k) = 1 + exp(i (pi/n + 2pi k/n)), de-phased tilde_m = exp(-i pi/(2n)) * m_{1,+}
    #Wait: check sign of Fourier transform! In numpy fftn: Shat[xi] = sum_x S[x] exp(-2pi i <xi,x>/n)
    # (D_{theta} S)(x) = sum_{a in {0,1}^d} exp(i <theta, a>) S(x + a)
    # Its FFT at xi is Shat[xi] * prod_j (1 + exp(i (theta_j + 2pi xi_j / n)))!
    # Check: sum_x S(x+a) e^{-2pi i xi x/n} = e^{+2pi i xi a / n} Shat[xi]. YES!
    th = math.pi / n
    tm1 = np.array(1.0 + 0j)
    for _ in range(d):
        tm1 = np.multiply.outer(tm1, np.exp(-1j * th / 2.0) * (1.0 + np.exp(1j * (th + 2.0 * np.pi * fq / n))))
    # Wait: check phase of m1(k)*m1(-k)!
    # (1 + e^{i(th + w)})(1 + e^{i(th - w)}) = 1 + e^{2i th} + 2 e^{i th} cos(w) = e^{i th}(2cos(th) + 2cos(w))!
    # Multiply by e^{-i th} (from two tilde_m factors): pure real (2cos(th) + 2cos(w))!
    # And for tilde_m(0) = e^{-i th/2}(1 + e^{i th}) = 2 cos(th/2) (PURE REAL!).
    # And for m3(0) = e^{i 3 th/2} (2 cos(3 th/2)), so multiplying (u^3 = v) by e^{-i 3 th d / 2} gives PURE REAL (2cos(3th/2))^d M!
    Fh = tm1 * Shat
    Fh[(0,) * d] = 0.0
    # Non-DC triad sum: (1/n^{2d}) sum_{a+b+c=0, !=0} Fh(a)Fh(b)Fh(c) = (1/n^{3d}) sum_x (ifft(Fh)*n^d)^3
    f_phys = np.fft.ifftn(Fh) * N
    lhs_exact = np.sum(f_phys ** 3) / (N ** 3)
    abs_phys = np.fft.ifftn(np.abs(Fh)) * N
    lhs_ub = float(np.real(np.sum(abs_phys ** 3)) / (N ** 3))

    c3 = 2.0 * math.cos(3.0 * math.pi / (2.0 * n))
    c1 = 2.0 * math.cos(math.pi / (2.0 * n))
    rhs_formula = (c3 ** d) * M - ((c1 ** 3) / (n ** 2)) ** d * (M ** 3) * (1.0 + 3.0 * Delta)
    err = abs(lhs_exact - rhs_formula)
    print(f"  {name:14s} (Delta={Delta:.5f}): exact_LHS={lhs_exact.real:+.6f} (im={lhs_exact.imag:.1e}) | "
          f"formula_RHS={rhs_formula:+.6f} | err={err:.2e} | UB/|RHS|={lhs_ub/abs(rhs_formula):.5f}")

I5_2 = np.zeros((5, 5))
for x in range(5): I5_2[x, (2 * x) % 5] = 1.0
I5_4 = np.multiply.outer(I5_2, I5_2)
S1 = np.zeros(7); S1[[0, 2, 4]] = 1.0
S2 = np.zeros((7, 7))
for p in [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]: S2[p] = 1.0
verify_chiral_master("C_5^2 (I_5)", I5_2, 5)
verify_chiral_master("C_5^4 (I_5^2)", I5_4, 5)
verify_chiral_master("C_7^1 (M=3)", S1, 7)
verify_chiral_master("C_7^2 (M=10)", S2, 7)

# 2. COMPUTE THE ENTIRE DELSARTE OPTIMAL FACE D_opt(C_7^d) (d=2, 3) AND TEST BOTH CHIRAL MASTER UB AND G-LSCE ch2,3 ON IT!
print("\n=== 2. STRESS-TESTING THE ENTIRE DELSARTE OPTIMAL FACE D_opt(C_7^d) (Delta_Lov=0, ALL 3^d QUAD EQ EXACT!) ===")
for d in [2, 3]:
    n = 7
    shape = (n,) * d
    N = n ** d
    M_t = THETA_C7 ** d
    coords = np.indices(shape)
    n3 = np.sum((coords == 3) | (coords == 4), axis=0)
    Z3_mask = (n3 >= 1)
    # Build conjugate pairs in Z3 so P(xi) = P(-xi) >= 0
    pairs = []
    seen = set()
    for idx in np.ndindex(shape):
        if not Z3_mask[idx] or idx in seen:
            continue
        nidx = tuple((-c) % n for c in idx)
        seen.add(idx); seen.add(nidx)
        pairs.append((idx, nidx))
    K = len(pairs)
    # Linear constraints on P_pairs (length K): for every z in {-1,0,1}^d,
    # (1/N) * (1 + sum_k 2 cos(2pi <xi_k, z>/7) P_k) = (M_t / N) * delta_{z,0}?
    # Wait: f(z) = (M_t / N) * (1 + sum_{xi != 0} P(xi) cos(2pi <xi, z>/7)) must equal 1 at z=0 and 0 at z != 0 in {-1,0,1}^d!
    # Equivalently: sum_k 2 cos(2pi <xi_k, z>/7) P_k = (N / M_t) * delta_{z,0} - 1!
    shifts = []
    seen_s = set()
    for e in np.ndindex((3,) * d):
        ev = tuple(c - 1 for c in e)
        neg = tuple(-c for c in ev)
        if ev not in seen_s and neg not in seen_s:
            seen_s.add(ev); shifts.append(ev)
    A_eq = np.zeros((len(shifts), K))
    b_eq = np.zeros(len(shifts))
    for si, z in enumerate(shifts):
        b_eq[si] = (N / M_t - 1.0) if all(c == 0 for c in z) else -1.0
        for ki, (xi, _) in enumerate(pairs):
            dot = sum(xi[j] * z[j] for j in range(d))
            A_eq[si, ki] = 2.0 * math.cos(2.0 * math.pi * dot / n)

    # Check feasibility & find 3 extreme/interior points of D_opt(C_7^d):
    # (a) f_lov^d (minimize sum_{n1+n2>0} P_k), (b) MAX mixed-band mass (maximize sum_{n1+n2>0} P_k),
    # (c) MAXIMIZE Chiral Master UB (or max entropy / flattest P in D_opt via smooth barrier!)
    n_mixed = np.array([1.0 if any(c in (1, 2, 5, 6) for c in xi) else 0.0 for xi, _ in pairs])
    # Also test: maximize sum_{n3=1} P_k (most spread into mixed bands!)
    n_low3 = np.array([1.0 if sum(1 for c in xi if c in (3, 4)) == 1 else 0.0 for xi, _ in pairs])
    # Also find max-entropy (analytic center) of D_opt: minimize sum P_k log P_k!
    # Wait: first check LP vertices!
    fq = np.arange(n)
    th = math.pi / n
    tm1 = np.array(1.0 + 0j)
    for _ in range(d):
        tm1 = np.multiply.outer(tm1, np.exp(-1j * th / 2.0) * (1.0 + np.exp(1j * (th + 2.0 * np.pi * fq / n))))
    c3 = 2.0 * math.cos(3.0 * math.pi / (2.0 * n))
    c1 = 2.0 * math.cos(math.pi / (2.0 * n))
    rhs_val = abs((c3 ** d) * M_t - ((c1 ** 3) / (n ** 2)) ** d * (M_t ** 3))

    # G-LSCE ch2, ch3 weights
    w2 = (1.0 + 2 * U2 * np.cos(2 * np.pi * fq / 7)) / (1.0 + 2 * U2)
    w3 = (1.0 + 2 * U3 * np.cos(2 * np.pi * fq / 7)) / (1.0 + 2 * U3)
    W2_d, W3_d = np.array(1.0), np.array(1.0)
    for _ in range(d):
        W2_d = np.multiply.outer(W2_d, w2)
        W3_d = np.multiply.outer(W3_d, w3)
    D2 = abs((7.0 ** d) / (((1.0 + 2 * U2) ** d) * M_t) - 1.0)
    D3 = abs((7.0 ** d) / (((1.0 + 2 * U3) ** d) * M_t) - 1.0)

    def eval_P(name, p_vec):
        P = np.zeros(shape)
        P[(0,) * d] = 1.0
        for ki, (xi, nxi) in enumerate(pairs):
            P[xi] = max(0.0, p_vec[ki])
            P[nxi] = max(0.0, p_vec[ki])
        amp = M_t * np.sqrt(P)
        # 1) Chiral Master UB/|RHS|
        Fh = np.abs(tm1) * amp
        Fh[(0,) * d] = 0.0
        abs_phys = np.fft.ifftn(Fh) * N
        chiral_ub = float(np.real(np.sum(abs_phys ** 3)) / (N ** 3))
        # 2) G-LSCE ch2, ch3 min_pt ratio
        abs_a = np.sqrt(P)
        nz = (abs_a > 1e-10); nz[(0,) * d] = False
        b2 = np.abs(W2_d) * abs_a; b2[(0,) * d] = 0.0
        c2 = np.fft.ifftn(np.fft.fftn(b2) * np.fft.fftn(abs_a)).real
        min2 = float(np.min(c2[nz] / (D2 * abs_a[nz])))
        b3 = np.abs(W3_d) * abs_a; b3[(0,) * d] = 0.0
        c3_v = np.fft.ifftn(np.fft.fftn(b3) * np.fft.fftn(abs_a)).real
        min3 = float(np.min(c3_v[nz] / (D3 * abs_a[nz])))
        print(f"  d={d} {name:20s}: ChiralMaster UB/|RHS|={chiral_ub/rhs_val:7.4f} | GLSCE ch2 min_pt={min2:7.4f} | ch3 min_pt={min3:7.4f} | supp={int(np.sum(p_vec>1e-7))}/{K}")

    # Test 1: f_lov^d (min mixed)
    r1 = linprog(n_mixed, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1.0), method='highs')
    eval_P("f_lov^d (min mixed)", r1.x)
    # Test 2: max mixed
    r2 = linprog(-n_mixed, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1.0), method='highs')
    eval_P("MAX mixed-band", r2.x)
    # Test 3: max n3==1
    r3 = linprog(-n_low3, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1.0), method='highs')
    eval_P("MAX (n3=1) band", r3.x)
    # Test 4: uniform-averaged interior point of D_opt (solve min sum P_k^2!)
    # Use least-squares / projected average of 20 random LP vertices!
    rng = np.random.default_rng(7)
    verts = []
    for _ in range(25):
        c_rand = rng.normal(0, 1, K)
        rr = linprog(c_rand, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1.0), method='highs')
        if rr.success: verts.append(rr.x)
    p_avg = np.mean(verts, axis=0)
    eval_P("Interior avg(25 vtx)", p_avg)

print(f"\nDone in {time.time()-t0:.2f}s")
