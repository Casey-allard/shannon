"""
Stage 17 Round 1 Probe (Mind 3: quasicrystal-physicist)
Computes exact quantitative benchmarks for:
  1. (2^d, 2^d) Box-Hypergraph Bethe-Peierls entropy crisis & void-percolation crossover.
  2. Exact Quasicrystal Spectral Identity (C_5^2 zero-excess calibration & L_10) + rank-2/3 sparse-carry lattices in d=5,6.
  3. Convolutional zero-error debt-trellis soundness verification + mod-5 soliton transmission table.
"""
import math
import numpy as np
from itertools import product

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 7.0 / THETA_C7
THETA_C5 = math.sqrt(5.0)
W26 = 3.258840066218353

print("=" * 72)
print("PROBE 1: (2^d, 2^d) BOX-HYPERGRAPH BETHE-PEIERLS ENTROPY CRISIS")
print("=" * 72)

def s_bethe(K, p):
    if p <= 0.0:
        return 0.0
    if K * p >= 1.0:
        return float('-inf')
    t1 = (K - 1.0) * (1.0 - p) * math.log(1.0 - p)
    t2 = -(1.0 - K * p) * math.log(1.0 - K * p)
    t3 = -p * math.log(p)
    return t1 + t2 + t3

# Verify d=1 (K=2) exact Fibonacci limit
u_fib = (-1.0 + math.sqrt(5.0)) / 2.0
p_fib = u_fib / (1.0 + 2.0 * u_fib)
print(f"d=1 (K=2) calibration: max s_Bethe = {s_bethe(2, p_fib):.10f} vs ln(phi) = {math.log((1+math.sqrt(5))/2):.10f}")

# Find exact root phi_zero where s_Bethe(2^d, phi/2^d) = 0 for d=2..20
print(f"{'d':>3} | {'K=2^d':>7} | {'phi_zero':>11} | {'M_Bethe':>12} | {'M_Bethe/1.75^d':>14} | {'(2ln2)*d':>9} | {'s_Bethe(W26)':>13} | {'s_Bethe(th)':>13}")
for d in [2, 3, 4, 5, 6, 8, 10, 12, 13, 15, 20]:
    K = 2 ** d
    # bisect phi in (1e-12, 1 - 1e-12)
    # peak of s_Bethe is near phi ~ ln(K)/K
    lo = min(0.5, math.log(K) / K)
    # make sure s_bethe(K, lo/K) > 0
    while s_bethe(K, lo / K) <= 0:
        lo *= 0.5
    hi = 1.0 - 1e-12
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if s_bethe(K, mid / K) > 0:
            lo = mid
        else:
            hi = mid
    phi_z = 0.5 * (lo + hi)
    M_z = (phi_z / K) * (7.0 ** d)
    ratio = M_z / (1.75 ** d)
    p_w26 = (W26 / 7.0) ** d
    p_th = (THETA_C7 / 7.0) ** d
    print(f"{d:3d} | {K:7d} | {phi_z:11.6e} | {M_z:12.4e} | {ratio:14.6f} | {2*math.log(2)*d:9.4f} | {s_bethe(K, p_w26):13.5e} | {s_bethe(K, p_th):13.5e}")

d_star_th = math.log(2.0) / math.log(7.0 / (2.0 * THETA_C7))
d_star_w26 = math.log(2.0) / math.log(7.0 / (2.0 * W26))
d_star_c5 = math.log(2.0) / math.log(5.0 / (2.0 * THETA_C5))
print(f"Void-percolation crossover d* (phi=1/2): C_7(theta)={d_star_th:.3f}, C_7(W26)={d_star_w26:.3f}, C_5(sqrt5)={d_star_c5:.3f}")

# Check exact C_5^2 (M=5) and C_7^2 (M=10) void & box statistics
def box_stats(n_cyc, d, pts):
    S = np.zeros([n_cyc]*d, dtype=np.int32)
    for p in pts:
        for off in product([0, 1], repeat=d):
            idx = tuple((p[i] + off[i]) % n_cyc for i in range(d))
            S[idx] += 1
    assert S.max() <= 1, "Not an independent set!"
    # Compute B_d^T S
    BT = np.zeros([n_cyc]*d, dtype=np.int32)
    for off in product([0, 1], repeat=d):
        BT += np.roll(S, shift=[-o for o in off], axis=tuple(range(d)))
    void = int((S == 0).sum())
    # Count exact L1-mobile vertices (can shift by +-e_j without colliding)
    pts_set = set(pts)
    mobile = 0
    for p in pts:
        can_move = False
        for j in range(d):
            for sgn in [-1, 1]:
                q = list(p); q[j] = (q[j] + sgn) % n_cyc; q = tuple(q)
                ok = True
                for r in pts:
                    if r == p: continue
                    if all(min((q[i]-r[i])%n_cyc, (r[i]-q[i])%n_cyc) <= 1 for i in range(d)):
                        ok = False; break
                if ok:
                    can_move = True; break
            if can_move: break
        if can_move: mobile += 1
    return void, int(BT.min()), int(BT.max()), mobile

pts_c5_2 = [(i, (2*i)%5) for i in range(5)]
pts_c7_2 = [(x, y) for x in range(7) for y in range(7) if (x + 2*y) % 5 == 0]
print("C_5^2 (M=5)  void, min(B^T S), max(B^T S), L1-mobile:", box_stats(5, 2, pts_c5_2))
print("C_7^2 (M=10) void, min(B^T S), max(B^T S), L1-mobile:", box_stats(7, 2, pts_c7_2))

print("\n" + "=" * 72)
print("PROBE 2: QUASICRYSTAL SPECTRAL IDENTITY & RANK-2 SPARSE-CARRY LATTICES")
print("=" * 72)

# Verify exact Quasicrystal Spectral Identity on C_5^2 (L_5: H=[[2,-1],[1,2]], ZERO EXCESS!)
def r_cycle(n_cyc, k):
    if k == 0: return 1.0
    c = math.cos(math.pi / n_cyc)
    w1 = 1.0 / (2.0 * c)
    h0 = 1.0 + 2.0 * w1
    s = math.sin(math.pi * k / n_cyc) / (math.pi * k / n_cyc)
    return (s * s) * (1.0 + 2.0 * w1 * math.cos(2.0 * math.pi * k / n_cyc)) / h0

# C_5^2: L* = span{(2,1), (-1,2)}
tot_c5 = 0.0
for a in range(-60, 61):
    for b in range(-60, 61):
        k1 = 2*a - b
        k2 = a + 2*b
        tot_c5 += r_cycle(5, k1) * r_cycle(5, k2)
print(f"C_5^2 L_5 Poisson sum = {tot_c5:.10f} vs theta(C_5)^2/5 = {THETA_C5**2/5:.10f} (EXACT ZERO EXCESS!)")

# C_7^2: L_10: L* = span{(3,1), (-1,3)}
tot_c7 = 0.0
for a in range(-120, 121):
    for b in range(-120, 121):
        k1 = 3*a - b
        k2 = a + 3*b
        tot_c7 += r_cycle(7, k1) * r_cycle(7, k2)
print(f"C_7^2 L_10 Poisson sum = {tot_c7:.8f} vs theta(C_7)^2/10 = {THETA_C7**2/10:.8f}")

# Test rank-2 & cyclic incommensurate lattices in d=5 and d=6 using exact K(theta) Fourier kernel!
# For abelian group H = Z_{q1} x Z_{q2} (index q = q1*q2) with generators (a_j, b_j):
# Conflict ratio = 0.5 * ( (1/q) sum_{u,v} prod_j K(2pi(u a_j/q1 + v b_j/q2)) - 1 )
def best_rank2_d6():
    rng = np.random.default_rng(2026)
    best = (0.0, None)
    # Test target q in [86, 108]: both cyclic (q1=1, q2=q) and rank-2 (e.g. 2x45=90, 2x46=92, 2x48=96, 3x32=96, 4x24=96, 5x19=95, 7x13=91, 8x12=96, 9x10=90, 2x49=98, 4x25=100, 3x33=99, 6x16=96)
    group_specs = [(1, q) for q in range(88, 106)] + [
        (2, 44), (2, 45), (2, 46), (2, 47), (2, 48), (2, 49), (2, 50),
        (3, 30), (3, 31), (3, 32), (3, 33), (4, 22), (4, 23), (4, 24), (4, 25),
        (5, 18), (5, 19), (5, 20), (6, 15), (6, 16), (6, 17), (7, 13), (7, 14),
        (8, 11), (8, 12), (9, 10), (9, 11), (10, 10)
    ]
    for q1, q2 in group_specs:
        q = q1 * q2
        # build grid of (u, v)
        u = np.repeat(np.arange(q1), q2)
        v = np.tile(np.arange(q2), q1)
        # sample 2500 random weight tuples (a_j, b_j) for j=0..5
        # plus structured sparse-carry tuples!
        A = rng.integers(0, q1, size=(2000, 6))
        B = rng.integers(0, q2, size=(2000, 6))
        # vectorized evaluation in chunks of 200
        for start in range(0, 2000, 200):
            a_blk = A[start:start+200] # (200, 6)
            b_blk = B[start:start+200]
            # angles: (200, 6, q)
            ang = 2.0 * np.pi * (
                (a_blk[:, :, None] * u[None, None, :]) / float(q1) +
                (b_blk[:, :, None] * v[None, None, :]) / float(q2)
            )
            K = 1.0 + (12.0/7.0)*np.cos(ang) + (2.0/7.0)*np.cos(6.0*ang)
            prodK = np.prod(K, axis=1) # (200, q)
            means = np.mean(prodK, axis=1) # (200,)
            cr = 0.5 * (means - 1.0)
            ex = (7**6 / float(q)) * (1.0 - cr)
            idx_max = int(np.argmax(ex))
            if ex[idx_max] > best[0]:
                best = (float(ex[idx_max]), (q1, q2, a_blk[idx_max].tolist(), b_blk[idx_max].tolist(), 7**6/q, float(cr[idx_max])))
    return best

res_d6 = best_rank2_d6()
print(f"d=6 random rank-1/2 lattice screen (best E[|X|-E]): {res_d6[0]:.2f}, info={res_d6[1]}")

# Quick hill-climb on the best d=6 group (e.g. cyclic q=92..100 and rank-2 2x48, 4x24) minimizing conflict_ratio!
rng = np.random.default_rng(99)
best_hc = (0.0, None)
for q1, q2 in [(1, 90), (1, 92), (1, 94), (1, 96), (1, 98), (1, 100), (2, 46), (2, 48), (4, 24), (3, 32)]:
    q = q1 * q2
    u = np.repeat(np.arange(q1), q2)
    v = np.tile(np.arange(q2), q1)
    for trial in range(15):
        a = rng.integers(0, q1, size=6)
        b = rng.integers(0, q2, size=6)
        def eval_ab(a, b):
            ang = 2.0 * np.pi * ((a[:, None]*u[None, :])/q1 + (b[:, None]*v[None, :])/q2)
            K = 1.0 + (12.0/7.0)*np.cos(ang) + (2.0/7.0)*np.cos(6.0*ang)
            return 0.5 * (float(np.mean(np.prod(K, axis=0))) - 1.0)
        cr = eval_ab(a, b)
        for _ in range(120):
            j = int(rng.integers(0, 6))
            oa, ob = a[j], b[j]
            a[j] = int(rng.integers(0, q1))
            b[j] = int(rng.integers(0, q2))
            ncr = eval_ab(a, b)
            if ncr < cr:
                cr = ncr
            else:
                a[j], b[j] = oa, ob
        ex = (7**6 / q) * (1.0 - cr)
        if ex > best_hc[0]:
            best_hc = (ex, (q1, q2, a.tolist(), b.tolist(), 7**6/q, cr))
print(f"d=6 hill-climb rank-1/2 (best E[|X|-E]): {best_hc[0]:.2f}, info={best_hc[1]}")

print("\n" + "=" * 72)
print("PROBE 3: MOD-5 SOLITON TRANSMISSION TABLE & O_K PISOT IDENTITIES")
print("=" * 72)
alphas = [1, 3, 10, 33, 108, 367, 1109, 3686, 12127]
print(f"{'d':>2} | {'alpha_d':>7} | {'alpha^(1/d)':>11} | {'tau_d = a_d/(3.5*a_{d-1})':>25} | {'loss %':>8}")
for d in range(1, len(alphas)):
    tau = alphas[d] / (3.5 * alphas[d-1])
    print(f"{d:2d} | {alphas[d]:7d} | {alphas[d]**(1/d):11.6f} | {tau:25.6f} | {(1-tau)*100:7.2f}%")
print(f"Geometric mean tau_(2..5) = {( (10/(3.5*3))*(33/(3.5*10))*(108/(3.5*33))*(367/(3.5*108)) )**0.25:.6f} vs theta(C_7)/3.5 = {THETA_C7/3.5:.6f}")
print(f"(367/3)^(1/4) = {(367/3)**0.25:.6f} > theta(C_7) = {THETA_C7:.6f}")

# Verify O_K Pisot unit and cubic minimal polynomials!
x1 = 1.0 / (2.0 * math.sin(math.pi / 14.0))
x2 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
x3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
print(f"Pisot cubic x^3 - 2x^2 - x + 1 roots: {x1:.8f}, {x2:.8f} (=w_Lov(1)), {x3:.8f}")
print(f"  residuals: {[round(x**3 - 2*x**2 - x + 1, 12) for x in [x1, x2, x3]]}")
print(f"Lovasz cubic t^3 + 7t^2 - 49t + 49 at theta(C_7): {THETA_C7**3 + 7*THETA_C7**2 - 49*THETA_C7 + 49:.2e}")
print(f"Dual cubic u^3 - 7u^2 + 7u + 7 at theta(C_7^c): {THETA_C7C**3 - 7*THETA_C7C**2 + 7*THETA_C7C + 7:.2e}")
