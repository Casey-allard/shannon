#!/usr/bin/env python3
"""Check exact MacWilliams ILP for a (13, 8) linear independent set V <= F_7^13!"""
import math
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from probe_delsarte_lin import build_krawtchouk, theta7

d, k = 13, 8
m = d - k  # 5
W_size = 7 ** m  # 16807
V_size = 7 ** k  # 5764801
n_lines_W = (W_size - 1) // 6  # 2801

cyc_orbs, cyc_sizes, K_cyc = build_krawtchouk(d)
C = len(cyc_orbs)

# Wait: let's be 100% exact about MacWilliams between dual line counts x[ci] (number of F_7^* lines in W of cyclic type ci)
# and primal line counts y[si] (number of F_7^* lines in V of cyclic type si)!
# For any vector w in cyc_orb wi, sum_{x in cyc_orb xi} chi_w(x) = K_cyc[wi, xi].
# Wait: for a line L = F_7^* w of cyclic type wi (6 vectors), what is sum_{w in L} chi_w(x) for fixed x in cyc_orb xi?
# Because the 6 vectors in L are {+-w, +-2w, +-3w}, which visit the 3 cyclic shifts of w_orb twice each:
# Let s_wi = |cyc_orbs[wi]| in {1, 3} (1 if n1=n2=n3, else 3).
# Actually, by symmetry, for any x in cyc_orb xi, sum_{w in L} chi_w(x) depends ONLY on (wi, xi)!
# Specifically: sum_{w in cyc_orb wi} sum_{x in cyc_orb xi} chi_w(x) = cyc_sizes[wi] * K_cyc[wi, xi] = cyc_sizes[xi] * K_cyc[xi, wi]!
# Since cyc_orb wi consists of cyc_sizes[wi] / 6 lines, the sum over ONE line L of type wi of chi_w(x) (for ONE fixed x of type xi) is:
#   M_line[xi, wi] = (6 / cyc_sizes[wi]) * (cyc_sizes[wi] * K_cyc[wi, xi] / cyc_sizes[xi]) = 6 * K_cyc[wi, xi] / cyc_sizes[xi]  ... wait check!
# Let's verify: sum_{w in cyc_orb wi} chi_w(x) = (cyc_sizes[wi] / cyc_sizes[xi]) * K_cyc[wi, xi]?
# No! K_cyc[wi, xi] = sum_{x in cyc_orb xi} chi_{w_rep}(x).
# By F_7^* & B_d symmetry, sum_{w in cyc_orb wi} sum_{x in cyc_orb xi} chi_w(x) = cyc_sizes[wi] * K_cyc[wi, xi].
# Dividing by cyc_sizes[xi] gives: for a FIXED x in cyc_orb xi, sum_{w in cyc_orb wi} chi_w(x) = (cyc_sizes[wi] / cyc_sizes[xi]) * K_cyc[wi, xi].
# Dividing by (cyc_sizes[wi] / 6) lines gives: for ONE line L in cyc_orb wi and ONE fixed x in cyc_orb xi:
#   sum_{w in L} chi_w(x) = (6 / cyc_sizes[xi]) * K_cyc[wi, xi] = 6 * K_cyc[xi, wi] / cyc_sizes[wi]!
# Let's check symmetry: cyc_sizes[wi] * K_cyc[wi, xi] == cyc_sizes[xi] * K_cyc[xi, wi]!
sym_err = np.max(np.abs(cyc_sizes[:, None] * K_cyc - cyc_sizes[None, :] * K_cyc.T))
print(f"Krawtchouk symmetry err = {sym_err:.2e}")

# For a subspace W of size 7^m with x_wi lines of type wi (and 1 zero vector):
# 1_V(x) = (1/|W|) * (1 + sum_{wi != 0} x_wi * sum_{w in L_wi} chi_w(x))
# Summing 1_V(x) over ALL x in cyc_orb xi gives A_V(xi) = 6 * y_xi (for xi != 0):
#   A_V(xi) = (1/|W|) * (cyc_sizes[xi] + sum_{wi != 0} 6 * K_cyc[wi, xi] * x_wi)  (wait: check!)
# Check: sum_{x in cyc_orb xi} sum_{w in L_wi} chi_w(x) = cyc_sizes[xi] * (6 / cyc_sizes[xi]) * K_cyc[wi, xi] = 6 * K_cyc[wi, xi]!!
# OMG THAT'S SO CLEAN! Let's verify on S5_lin (d=5, k=3, m=2) FIRST!
c5_orbs, c5_sz, K5 = build_krawtchouk(5)
# S5_lin had 8 lines: (1,1,1,2)x3, (1,0,1,3)x2, (0,1,2,2)x1, (0,0,1,4)x1, (0,1,1,3)x1
# Wait: let's check directly with the actual S5_lin dual!
data = np.load("/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz")
pts_lin = data["S5_lin"]
ind_lin = np.zeros((7,) * 5); ind_lin[tuple(pts_lin.T)] = 1.0
W5 = np.argwhere(np.abs(np.fft.fftn(ind_lin)) > 1.0)
def orb_to_cyc_idx(v, cyc_orbs):
    ab = [min(int(c), 7 - int(c)) for c in v]
    n0 = ab.count(0); n1 = ab.count(1); n2 = ab.count(2); n3 = ab.count(3)
    rep = min((n0,n1,n2,n3), (n0,n3,n1,n2), (n0,n2,n3,n1))
    for i, mem in enumerate(cyc_orbs):
        if rep in mem:
            return i
    raise ValueError
x5 = np.zeros(len(c5_orbs))
for v in W5:
    if not np.all(v == 0):
        x5[orb_to_cyc_idx(v, c5_orbs)] += 1.0 / 6.0
# Compute A_V from formula:
AV5_pred = (c5_sz + 6.0 * (K5.T @ x5)) / 49.0
AV5_true = np.zeros(len(c5_orbs))
for v in pts_lin:
    AV5_true[orb_to_cyc_idx(v, c5_orbs)] += 1.0
print(f"S5_lin MacWilliams verification max err = {np.max(np.abs(AV5_pred - AV5_true)):.2e}")

# Now solve exact MacWilliams LP + ILP for (13, 8)!
# Identify zero orbit, pure-class orbits, and D3-forbidden dual orbits
gamma1 = 2 * math.cos(math.pi / 7) - 1
gamma2 = 1 - gamma1 ** 2
slack_13_8 = (theta7 ** 13) / (7 ** 8) - 1.0

zero_idx = None
pure_idxs = []
forb_dual = []
c_lov = np.zeros(C)
for ci, mem in enumerate(cyc_orbs):
    n0, n1, n2, n3 = mem[0]
    if n0 == d:
        zero_idx = ci
        continue
    if (n1 == 0 and n2 == 0) or (n1 == 0 and n3 == 0) or (n2 == 0 and n3 == 0):
        pure_idxs.append(ci)
    # Compute Lovasz active line contribution c(L):
    # Each cyclic shift of (n1, n2, n3) appears twice in the line
    contrib = 0.0
    for (a1, a2, a3) in [(n1, n2, n3), (n3, n1, n2), (n2, n3, n1)]:
        if a3 == 0:
            contrib += 2.0 * (gamma1 ** a1) * (gamma2 ** a2)
    c_lov[ci] = contrib
    if contrib > slack_13_8 + 1e-12:
        forb_dual.append(ci)

print(f"(13, 8): C={C}, pure_idxs={len(pure_idxs)}, D3-forbidden dual types={len(forb_dual)}")

# Variables: x_0..x_{C-1} (dual line counts, x[zero_idx]=0, x[forb_dual]=0)
# and y_0..y_{C-1} (primal line counts in V: A_V(xi) = 6*y_xi for xi!=0, y[pure_idxs]=0, y[zero_idx]=0)
# Equation for xi != zero_idx:
#   6 * K_cyc.T[xi, :] @ x - 6 * W_size * y_xi = -cyc_sizes[xi]
# Plus: sum_{wi != 0} x_wi = n_lines_W (= 2801)
# (Note: sum y_xi = (7^8 - 1)/6 = 960800 is automatically implied by xi=0 equation!)
n_vars = 2 * C
lb = np.zeros(n_vars)
ub = np.full(n_vars, np.inf)
ub[zero_idx] = 0.0
ub[C + zero_idx] = 0.0
for fi in forb_dual:
    ub[fi] = 0.0
for pi_idx in pure_idxs:
    ub[C + pi_idx] = 0.0
# Upper bound on x_wi: at most cyc_sizes[wi] // 6 and at most n_lines_W
for ci in range(C):
    if ci != zero_idx:
        ub[ci] = min(ub[ci], n_lines_W, int(round(cyc_sizes[ci])) // 6)
        ub[C + ci] = min(ub[C + ci], (V_size - 1) // 6, int(round(cyc_sizes[ci])) // 6)

# Equality constraints:
A_eq_rows = []
b_eq_vals = []
# 1. sum x = 2801
row_sum = np.zeros(n_vars)
row_sum[:C] = 1.0
row_sum[zero_idx] = 0.0
A_eq_rows.append(row_sum)
b_eq_vals.append(float(n_lines_W))

# 2. MacWilliams for every xi != zero_idx:
for xi in range(C):
    if xi == zero_idx:
        continue
    row = np.zeros(n_vars)
    row[:C] = K_cyc[:, xi]  # since K_cyc.T[xi, wi] = K_cyc[wi, xi]
    row[zero_idx] = 0.0
    row[C + xi] = -float(W_size)
    A_eq_rows.append(row)
    b_eq_vals.append(-cyc_sizes[xi] / 6.0)

A_eq = np.array(A_eq_rows)
b_eq = np.array(b_eq_vals)

# First check continuous LP feasibility (minimizing number of active lines sum_{c_lov>0} x_wi)
c_obj = np.zeros(n_vars)
c_obj[:C] = (c_lov > 0).astype(float)
res_lp = milp(c=c_obj, integrality=np.zeros(n_vars), bounds=Bounds(lb, ub), constraints=LinearConstraint(A_eq, b_eq, b_eq))
print(f"Continuous MacWilliams LP for (13,8): status={res_lp.status} ({res_lp.message})")
if res_lp.success:
    x_sol = res_lp.x[:C]
    print(f"  min active lines = {res_lp.fun:.4f}, Lovasz sum = {np.dot(c_lov, x_sol):.8f} (target {slack_13_8:.8f})")
    # Check max active lines too
    res_max = milp(c=-c_obj, integrality=np.zeros(n_vars), bounds=Bounds(lb, ub), constraints=LinearConstraint(A_eq, b_eq, b_eq))
    print(f"  max active lines = {-res_max.fun:.4f}")
    # Also check minimum Hamming weight of W (min w in W \ {0})!
    for max_w in range(1, 10):
        # Can all lines of weight <= max_w be 0? Or what is min number of lines of weight <= max_w?
        c_w = np.zeros(n_vars)
        for ci, mem in enumerate(cyc_orbs):
            if ci != zero_idx and (d - mem[0][0]) <= max_w:
                c_w[ci] = 1.0
        rw = milp(c=c_w, integrality=np.zeros(n_vars), bounds=Bounds(lb, ub), constraints=LinearConstraint(A_eq, b_eq, b_eq))
        if rw.success and rw.fun > 1e-6:
            print(f"  FORCED: at least {rw.fun:.4f} dual lines of Hamming weight <= {max_w}!")
            break
    # Check minimum dual weight ALLOWED (can a weight-1,2,3 vector exist in W?)
    for w_test in range(1, 8):
        c_w = np.zeros(n_vars)
        for ci, mem in enumerate(cyc_orbs):
            if ci != zero_idx and (d - mem[0][0]) == w_test:
                c_w[ci] = 1.0
        rw = milp(c=-c_w, integrality=np.zeros(n_vars), bounds=Bounds(lb, ub), constraints=LinearConstraint(A_eq, b_eq, b_eq))
        print(f"  max dual lines of weight {w_test} = {-rw.fun:.4f}" if rw.success else f"  w={w_test} fail")
