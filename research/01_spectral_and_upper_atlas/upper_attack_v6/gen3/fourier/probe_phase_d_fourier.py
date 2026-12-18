#!/usr/bin/env python3
"""Gen 3 Phase D verification & exploratory script:
1. Exact Hoffman/Lovasz numbers of zero-sum s-simplex Cayley graphs Simp_7(s) on Z_7^{s-1} (s=2..5).
2. Verify Theorem G8 (Pure-Kernel Coset Exclusion) across (n, r) pairs.
3. Test strengthened (13, 8) MacWilliams HiGHS LP + MILP with sum_{wt<=8} x_tau >= 1 and exact G5 integer matrix.
"""
import math, itertools, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

pi = math.pi
theta7 = 7 * math.cos(pi / 7) / (1 + math.cos(pi / 7))
theta7c = 7.0 / theta7

print("=== 1. Zero-Sum s-Simplex Cayley Subgraphs Simp_7(s) on Z_7^{s-1} ===")
for s in [2, 3, 4, 5]:
    # Generators: e_1, ..., e_{s-1}, and -(e_1+...+e_{s-1}) in Z_7^{s-1}
    # Eigenvalue at freq u in Z_7^{s-1}: sum_{j=1}^{s-1} 2cos(2pi u_j/7) + 2cos(2pi (sum u_j)/7)
    dim = s - 1
    pts = np.array(list(itertools.product(range(7), repeat=dim)), dtype=np.int64)
    cvals = np.cos(2 * pi * np.arange(7) / 7)
    eigs = 2.0 * np.sum(cvals[pts], axis=1) + 2.0 * cvals[np.sum(pts, axis=1) % 7]
    lam_min = float(np.min(eigs))
    deg = 2 * s
    # Hoffman bound (= exact Lovasz theta for edge-transitive Simp_7(s)!)
    th_s = (7 ** dim) / (1.0 + deg / (-lam_min))
    per_vert = th_s / (7 ** dim)
    rate_dim = th_s ** (1.0 / dim)
    print(f"  s={s} (dim={dim}, deg={deg:2d}): lam_min={lam_min:10.6f}, theta={th_s:11.6f}, "
          f"theta/7^dim={per_vert:.8f}, theta^(1/dim)={rate_dim:.6f} (vs theta(C7)={theta7:.6f})")

print("\n=== 2. Theorem G8 Pure-Kernel Coset Exclusion Threshold (2*7^r > theta(C7^c)^n) ===")
for r in range(1, 6):
    max_n = max(n for n in range(r, 20) if 2 * (7 ** r) > (theta7c ** n))
    print(f"  r={r}: 2*7^{r}={2*(7**r):6d} > theta(C7^c)^n for ALL n <= {max_n:2d} (kappa >= {r/max_n:.4f}; "
          f"theta(C7^c)^{max_n}={theta7c**max_n:.2f}, ^{max_n+1}={theta7c**(max_n+1):.2f})")

print("\n=== 3. Strengthened (13, 8) Exact MacWilliams HiGHS LP & MILP Check ===")
# Import exact integer Krawtchouk builder from gen2/fourier/verify_g2_phase_d.py
import sys
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/fourier")
from verify_g2_phase_d import build_exact_krawtchouk_int

t0 = time.time()
d, k = 13, 8
m = d - k
W_size = 7 ** m  # 16807
V_size = 7 ** k  # 5764801
n_lines_W = (W_size - 1) // 6  # 2801
gamma1 = 2 * math.cos(pi / 7) - 1
gamma2 = 1 - gamma1 ** 2
slack = (theta7 ** d) / V_size - 1.0

cyc_orbs, cyc_sizes, K_int = build_exact_krawtchouk_int(d)
C = len(cyc_orbs)
print(f"  Built exact integer K_cyc ({C}x{C}) in {time.time()-t0:.2f}s")

zero_idx = None
pure_idxs = []
c_lov = np.zeros(C)
wt_arr = np.zeros(C, dtype=int)
for ci, mem in enumerate(cyc_orbs):
    n0, n1, n2, n3 = mem[0]
    wt_arr[ci] = d - n0
    if n0 == d:
        zero_idx = ci
        continue
    if (n1 == 0 and n2 == 0) or (n1 == 0 and n3 == 0) or (n2 == 0 and n3 == 0):
        pure_idxs.append(ci)
    c = 0.0
    for (a1, a2, a3) in [(n1, n2, n3), (n3, n1, n2), (n2, n3, n1)]:
        if a3 == 0:
            c += 2.0 * (gamma1 ** a1) * (gamma2 ** a2)
    c_lov[ci] = c

# Build LP/MILP with exact bounds + sum_{wt<=8} x >= 1
n_vars = 2 * C
lb = np.zeros(n_vars)
ub = np.full(n_vars, np.inf)
ub[zero_idx] = 0.0
ub[C + zero_idx] = 0.0
for ci in range(C):
    if ci == zero_idx: continue
    ub[ci] = min(n_lines_W, cyc_sizes[ci] // 6)
    if wt_arr[ci] <= 2:
        ub[ci] = 0.0
    if c_lov[ci] > 0:
        u_cap = int(math.floor(slack / c_lov[ci] + 1e-12))
        ub[ci] = min(ub[ci], u_cap)
    ub[C + ci] = min((V_size - 1) // 6, cyc_sizes[ci] // 6)
for pi_idx in pure_idxs:
    ub[C + pi_idx] = 0.0

K_float = np.array(K_int, dtype=np.float64)
# Equalities: sum x = 2801, and for each xi != 0: sum_wi K[wi, xi]*x_wi - W_size*y_xi = -cyc_sizes[xi]/6
A_eq_rows = []
b_eq_vals = []
r0 = np.zeros(n_vars); r0[:C] = 1.0; r0[zero_idx] = 0.0
A_eq_rows.append(r0); b_eq_vals.append(float(n_lines_W))
for xi in range(C):
    if xi == zero_idx: continue
    row = np.zeros(n_vars)
    row[:C] = K_float[:, xi]
    row[zero_idx] = 0.0
    row[C + xi] = -float(W_size)
    A_eq_rows.append(row)
    b_eq_vals.append(-float(cyc_sizes[xi] // 6))
A_eq = np.array(A_eq_rows)
b_eq = np.array(b_eq_vals)

# Check min sum_{wt <= w} x_tau for w = 7, 8, 9 (and with sum_{wt<=8} >= 1)
for w_lim in [7, 8, 9]:
    c_w = np.zeros(n_vars)
    c_w[:C] = ((wt_arr > 0) & (wt_arr <= w_lim)).astype(float)
    res = milp(c=c_w, integrality=np.zeros(n_vars), bounds=Bounds(lb, ub), constraints=LinearConstraint(A_eq, b_eq, b_eq))
    print(f"  LP min sum_{{wt<={w_lim}}} x = {res.fun:.6f} (status={res.status})")

# Now test HiGHS MILP (only x_0..x_{C-1} integer; wait: y_xi must ALSO be integer so mod 7^5 holds!)
# Add explicit cut sum_{wt<=8} x >= 1 and 10 <= sum_act x <= 141 and sum_{wt=3} x <= 6
A_ineq_rows = []
lb_ineq = []
ub_ineq = []
# cut 1: sum_{wt<=8} x >= 1
c1_row = np.zeros(n_vars); c1_row[:C] = ((wt_arr > 0) & (wt_arr <= 8)).astype(float)
A_ineq_rows.append(c1_row); lb_ineq.append(1.0); ub_ineq.append(float(n_lines_W))
# cut 2: 10 <= sum_act x <= 141
c2_row = np.zeros(n_vars); c2_row[:C] = (c_lov > 0).astype(float)
A_ineq_rows.append(c2_row); lb_ineq.append(10.0); ub_ineq.append(141.0)
# cut 3: sum_{wt=3} x <= 6
c3_row = np.zeros(n_vars); c3_row[:C] = (wt_arr == 3).astype(float)
A_ineq_rows.append(c3_row); lb_ineq.append(0.0); ub_ineq.append(6.0)

A_all = np.vstack([A_eq, np.array(A_ineq_rows)])
lb_all = np.concatenate([b_eq, np.array(lb_ineq)])
ub_all = np.concatenate([b_eq, np.array(ub_ineq)])

# Quick 15s HiGHS MILP test on full integrality (x AND y integer)
t1 = time.time()
integrality = np.ones(n_vars)
c_obj = np.zeros(n_vars)
c_obj[:C] = (c_lov > 0).astype(float)
res_milp = milp(
    c=c_obj,
    integrality=integrality,
    bounds=Bounds(lb, ub),
    constraints=LinearConstraint(A_all, lb_all, ub_all),
    options={"time_limit": 15.0, "mip_rel_gap": 1e-6},
)
print(f"  HiGHS MILP (15s cap): status={res_milp.status} ({res_milp.message}) in {time.time()-t1:.2f}s")
if res_milp.x is not None:
    x_int = np.round(res_milp.x[:C]).astype(np.int64)
    y_int = np.round(res_milp.x[C:]).astype(np.int64)
    # Exact Python integer audit!
    max_int_res = 0
    for xi in range(C):
        if xi == zero_idx: continue
        lhs = sum(int(K_int[wi][xi]) * int(x_int[wi]) for wi in range(C)) - W_size * int(y_int[xi])
        rhs = -(cyc_sizes[xi] // 6)
        max_int_res = max(max_int_res, abs(lhs - rhs))
    print(f"  FOUND INTEGER SOLUTION! sum_x={int(np.sum(x_int))}, act_lines={int(np.sum(x_int[c_lov>0]))}, "
          f"exact_int_err={max_int_res}, lov_sum={float(np.dot(c_lov, x_int)):.10f} (target {slack:.10f})")
