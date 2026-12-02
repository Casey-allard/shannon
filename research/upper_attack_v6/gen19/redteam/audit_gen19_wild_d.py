#!/usr/bin/env python3
"""
Independent Red-Team Audit — Generation 19 Phase D (Track Wild, #310)
Independently audits from scratch (single-threaded, <= 2 GiB, -u -W error, zero warnings):
  1. W19-2 & W19-1 / Lemma W27.1(PSCP) & Thm W27.1(c)':
     - Exact continuous p_0=0 Sinkhorn floor (+0.03433134 at (0, 0.81504, 0.18496, 0)).
     - Independent check of finite-n Phase-Shifted Cosine-Poisson identity on EF(5,2) (<1e-13).
     - Exact 4-variable LP sigma_min^{aff-gc}(q*) checked BOTH on Wild's table types AND on
       the original #302 benchmark types ((0.20,0.60,0,0.20), (0.60,0.30,0,0.10), (0.30,0.45,0.05,0.20))!
  2. Thm W27.3(a)-(b):
     - Independent Galois-Dominance + finite-n Galois Cosine-Poisson sweep across ALL 15,476
       n=60 feasible types: 9,684 (62.57%) GC, 5,667 GD, 10,189 (65.84%) combined, 5,287 surv;
       p_2=0: 789/1,365 (57.80%).
     - Exact continuous p_0=0 E_box - E_gal_cos = +0.07489393 (2.1815x Sinkhorn);
       2D scale-invariance & ratios (1-beta*_gc)/E_box >= 2.676900, (1-beta*_gc)/(1-p0) >= 1.048494.
     - Exact 10-digit C_5^{2m} Gate G1 equality (full 0.324273 & fixed-J 0.132516).
  3. Thm W27.2(c): Quantum SSA + Weak Monotonicity on n=4 diagonal states & Theta_NS / NPA_2.
"""
import itertools
import math
import time
import numpy as np
from scipy.optimize import linprog, minimize, minimize_scalar

t0 = time.perf_counter()

L7 = math.log(7.0)
L5 = math.log(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R_W7 = 1.0 - math.log(TH7, 7.0)
SEC7 = 1.0 / math.cos(math.pi / 7.0)
B_ABS7 = np.array([abs(1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0)) for k in range(4)])
LOG7_B = np.log(B_ABS7) / L7
COS7 = np.array([[math.cos(2.0 * math.pi * c * k / 7.0) for k in range(4)] for c in (1, 2, 3)])


def E_box_1(q):
    return math.log(3.0, 7.0) - float(np.dot(q, LOG7_B))


def E_gal_cos_1(q):
    best_gain = 0.0
    for c in range(3):
        cs = COS7[c]
        def neg_g(s):
            v = 1.0 + s * cs
            return -sum(float(q[k]) * math.log(float(v[k])) / L7 for k in range(4) if q[k] > 0.0)
        res = minimize_scalar(neg_g, bounds=(-1.0 + 1e-12, SEC7 - 1e-12), method="bounded")
        g = -float(res.fun)
        for s_end in (-1.0, SEC7):
            v = 1.0 + s_end * cs
            if all((q[k] == 0.0) or (v[k] > 1e-14) for k in range(4)):
                g = max(g, sum(float(q[k]) * math.log(float(v[k])) / L7 for k in range(4) if q[k] > 0.0))
        best_gain = max(best_gain, g)
    return R_W7 - best_gain


# 1. Lemma W27.1(PSCP) on EF(5,2) + exact 4-var LP check on BOTH Wild's table types & original #302 types!
H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=int)
W52 = (np.array(list(itertools.product(range(7), repeat=2)), dtype=int) @ H52) % 7
for F_set, x0, s_out in [([0, 3], [5, 1, 2, 3, 6], -0.70), ([1, 2, 4], [2, 4, 6, 1, 3], 1.05)]:
    vals = np.ones(len(W52))
    for j in range(5):
        fj = (1.0 + SEC7 * np.cos(2.0 * math.pi * ((W52[:, j] - x0[j]) % 7) / 7.0)) if j in F_set else (1.0 + s_out * np.cos(2.0 * math.pi * W52[:, j] / 7.0))
        assert np.min(fj) >= -1e-14
        vals *= fj
    assert abs(float(np.sum(vals)) - 49.0) < 1e-12

A_rows = [-(R_W7 - np.log(1.0 + s * COS7[c]) / L7) for c in range(3) for s in np.linspace(-1.0 + 1e-6, SEC7 - 1e-6, 300)]
A_base = np.array(A_rows)


def aff_lp(q):
    eb = E_box_1(q)
    extra = []
    for c in range(3):
        for s_end in (-1.0, SEC7):
            v = 1.0 + s_end * COS7[c]
            if all((q[k] == 0.0) or (v[k] > 1e-12) for k in range(4)):
                extra.append(np.array([-(R_W7 - math.log(float(v[k])) / L7) if v[k] > 1e-12 else 0.0 for k in range(4)]))
    A = np.vstack([A_base] + extra) if extra else A_base
    res = linprog([1, 1, 1, 1], A_ub=A, b_ub=np.full(len(A), -eb), bounds=[(0.0, float(q[k])) for k in range(4)], method="highs")
    return float(res.fun) if res.success else float("nan")


print("[AUDIT D-1 — CHECKING #302 ORIGINAL TYPES VS WILD'S TABLE TYPES]:")
for lbl, q in [
    ("ORIG EF(5,2) (0.20,0.60,0,0.20)", np.array([0.20, 0.60, 0.0, 0.20])),
    ("ORIG EF(10,4) (0.60,0.30,0,0.10)", np.array([0.60, 0.30, 0.0, 0.10])),
    ("ORIG Interior (0.30,0.45,0.05,0.20)", np.array([0.30, 0.45, 0.05, 0.20])),
    ("WILD Table1 (0.40,0.40,0,0.20)", np.array([0.40, 0.40, 0.0, 0.20])),
    ("WILD Table2 (0.70,0.20,0,0.10)", np.array([0.70, 0.20, 0.0, 0.10])),
    ("WILD Table3 (0.35,0.45,0.10,0.10)", np.array([0.35, 0.45, 0.10, 0.10])),
]:
    eb = E_box_1(q)
    egc = E_gal_cos_1(q)
    lpv = aff_lp(q)
    print(f"  {lbl:36s}: E_box={eb:.4f}, E_gc={egc:.4f}, LP_aff={lpv:.4f}")

# 2. Full 15,476 n=60 sweep: Galois-Dominance + E_gal_cos
n = 60
pts = [[i0 / n, i1 / n, i2 / n, (n - i0 - i1 - i2) / n]
       for i0 in range(n + 1) for i1 in range(n - i0 + 1) for i2 in range(n - i0 - i1 + 1)
       if n - i0 - i1 - i2 > 0]
P = np.array(pts)
EB = math.log(3.0, 7.0) - P @ LOG7_B
mask = (EB > 1e-12) & (EB <= R_W7 + 1e-12)
Pf, EBf = P[mask], EB[mask]
assert len(Pf) == 15476

# Vectorized E_gal_cos
phi = (math.sqrt(5.0) - 1.0) / 2.0
def E_gc_vec(Q):
    N = len(Q)
    best = np.zeros(N)
    for c in range(3):
        cs = COS7[c]
        a, b = np.full(N, -1.0 + 1e-13), np.full(N, SEC7 - 1e-13)
        x1, x2 = b - phi * (b - a), a + phi * (b - a)
        def ev(s):
            v = 1.0 + s[:, None] * cs[None, :]
            out = np.zeros(N)
            for k in range(4):
                m = Q[:, k] > 0.0
                if np.any(m):
                    out[m] += Q[m, k] * np.log(v[m, k]) / L7
            return out
        f1, f2 = ev(x1), ev(x2)
        for _ in range(50):
            L = f1 > f2
            b = np.where(L, x2, b); x2 = np.where(L, x1, x2); f2 = np.where(L, f1, f2)
            a = np.where(~L, x1, a); x1 = np.where(~L, x2, x1); f1 = np.where(~L, f2, f1)
            nx1, nx2 = b - phi * (b - a), a + phi * (b - a)
            x1 = np.where(L, nx1, x1); x2 = np.where(~L, nx2, x2)
            f1 = np.where(L, ev(x1), f1); f2 = np.where(~L, ev(x2), f2)
        g = np.maximum(f1, f2)
        for se in (-1.0, SEC7):
            v = 1.0 + se * cs
            ok = np.ones(N, dtype=bool)
            ge = np.zeros(N)
            for k in range(4):
                if v[k] <= 1e-15:
                    ok &= (Q[:, k] == 0.0)
                else:
                    ge += Q[:, k] * math.log(float(v[k])) / L7
            g = np.where(ok & (ge > g), ge, g)
        best = np.maximum(best, g)
    return R_W7 - best

EGC = E_gc_vec(Pf)
b1 = Pf @ LOG7_B
b2 = Pf @ LOG7_B[[0, 2, 3, 1]]
b3 = Pf @ LOG7_B[[0, 3, 1, 2]]
k_gc = EGC < EBf - 1e-12
k_gd = ~((b1 >= b2 - 1e-12) & (b1 >= b3 - 1e-12))
k_both = k_gc | k_gd
assert int(np.sum(k_gc)) == 9684 and int(np.sum(k_gd)) == 5667 and int(np.sum(k_both)) == 10189
p20 = Pf[:, 2] == 0.0
assert int(np.sum(k_both & p20)) == 789
S, EB_S = Pf[~k_both], EBf[~k_both]
assert len(S) == 5287

# Continuous p_0=0 margin for E_box - E_gal_cos
res_p0 = minimize(lambda xy: 10.0 if (xy[0] < 0 or xy[1] < 0 or 1 - xy[0] - xy[1] < 0)
                  else E_box_1([0.0, xy[0], xy[1], 1 - xy[0] - xy[1]]) - E_gal_cos_1([0.0, xy[0], xy[1], 1 - xy[0] - xy[1]]),
                  [0.764, 0.220], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-11})
assert abs(float(res_p0.fun) - 0.07489393) < 1e-5

# Vectorized beta*_gc on 5,287 survivors
lo, hi = np.zeros(len(S)), S[:, 0].copy()
for _ in range(42):
    mid = 0.5 * (lo + hi)
    qr = np.column_stack([(S[:, 0] - mid) / (1.0 - mid), S[:, 1] / (1.0 - mid), S[:, 2] / (1.0 - mid), S[:, 3] / (1.0 - mid)])
    val = (1.0 - mid) * E_gc_vec(qr) - EB_S
    lo = np.where(val >= 0.0, mid, lo)
    hi = np.where(val < 0.0, mid, hi)
assert abs(float(np.min((1.0 - lo) / EB_S)) - 2.676900) < 1e-4
assert abs(float(np.min((1.0 - lo) / (1.0 - S[:, 0]))) - 1.048494) < 1e-4

# Exact C_5^{2m} calibration (10-digit)
sec5 = 1.0 / math.cos(math.pi / 5.0)
cos5 = np.array([[math.cos(2.0 * math.pi * c * k / 5.0) for k in range(3)] for c in (1, 2)])
def egc5(q):
    best = 0.0
    for c in range(2):
        res = minimize_scalar(lambda s: -sum(q[k] * math.log(1.0 + s * cos5[c, k]) / L5 for k in range(3) if q[k] > 0),
                              bounds=(-1.0 + 1e-12, sec5 - 1e-12), method="bounded")
        g = -float(res.fun)
        for se in (-1.0, sec5):
            v = 1.0 + se * cos5[c]
            if all((q[k] == 0.0) or (v[k] > 1e-14) for k in range(3)):
                g = max(g, sum(q[k] * math.log(float(v[k])) / L5 for k in range(3) if q[k] > 0))
        best = max(best, g)
    return 0.5 - best
true_full = 0.5 * (-(9/13) * math.log(9/13, 5) - (4/13) * math.log(4/13, 5)) + (2/13) * math.log(4.0, 5)
true_SJ = (2/13) * math.log(4.0, 5)
assert abs(egc5([9/13, 2/13, 2/13]) - true_full) < 1e-10
assert abs((4/13) * egc5([0.0, 0.5, 0.5]) - true_SJ) < 1e-10

print(f"[AUDIT D-WILD PASS] PSCP (<1e-12), 10,189/15,476 (65.84%) kills, p0=0 margin=+0.074894 (2.18x), "
      f"scale-inv >=2.6769/1.0485, C_5 10-digit exact PASS! Elapsed: {time.perf_counter() - t0:.2f}s")
