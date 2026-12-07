#!/usr/bin/env python3
"""Wedge B / Stage 19 / Cycle 1 / Probe 1b -- d=2 global-optimality certificate attempt at alpha=0.75 for 9K_1+K_4,
KKT-MILP of probe 1 + extra VALID cuts:  (i) stabiliser-of-origin symmetry breaking (x->-x, y->-y, swap),
(ii) support cardinality sum z >= ceil(1/m_ub) (since p_i <= m <= m_ub at any KKT point).  < 60 s."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np, scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
a = float(sys.argv[1]) if len(sys.argv) > 1 else 0.75
TL = float(sys.argv[2]) if len(sys.argv) > 2 else 58.0
u1 = 1 / (2 * np.cos(np.pi / 7)); TH = 7 / (1 + 2 * u1)
A1 = np.zeros((7, 7))
for i in range(7): A1[i, (i + 1) % 7] = A1[i, (i - 1) % 7] = 1
W = np.eye(7) + a * A1; M = np.kron(W, W); n = 49
phi_cand = 9 + 4 / (1 + a) ** 2; m_ub = (1 / phi_cand) * (1 + 1e-9); m_lb = TH ** -2 * (1 - 1e-9)
smax = min(1.0, 9 * m_ub - m_lb)
idx = lambda x, y: (x % 7) * 7 + (y % 7)
nv = 3 * n + 1; rows = []; lo = []; hi = []
def add(coef, l, h):
    r = np.zeros(nv)
    for k, v in coef: r[k] += v
    rows.append(r); lo.append(l); hi.append(h)
for i in range(n):  # KKT: (Mp)_i - s_i - m = 0
    add([(j, M[i, j]) for j in range(n) if M[i, j] != 0] + [(n + i, -1), (nv - 1, -1)], 0, 0)
add([(j, 1) for j in range(n)], 1, 1)
for i in range(n):
    add([(i, 1), (2 * n + i, -m_ub)], -np.inf, 0)       # p_i <= m_ub z_i
    add([(i, 1), (nv - 1, -1)], -np.inf, 0)             # p_i <= m
    add([(n + i, 1), (2 * n + i, smax)], -np.inf, smax) # s_i <= smax (1-z_i)
for i in range(1, n): add([(i, 1), (0, -1)], -np.inf, 0)  # p_0 max
add([(idx(1, 0), 1), (idx(-1, 0), -1)], 0, np.inf)
add([(idx(0, 1), 1), (idx(0, -1), -1)], 0, np.inf)
add([(idx(1, 0), 1), (idx(0, 1), -1)], 0, np.inf)
add([(2 * n + i, 1) for i in range(n)], int(np.ceil(1 / m_ub - 1e-9)), np.inf)
A = sp.csr_matrix(np.array(rows))
c = np.zeros(nv); c[-1] = 1
integ = np.zeros(nv); integ[2 * n:3 * n] = 1
bl = np.zeros(nv); bl[-1] = m_lb
bu = np.concatenate([m_ub * np.ones(n), smax * np.ones(n), np.ones(n), [m_ub]])
t = time.time()
r = milp(c, constraints=LinearConstraint(A, lo, hi), integrality=integ, bounds=Bounds(bl, bu),
         options={"time_limit": TL, "mip_rel_gap": 1e-9})
p = r.x[:n]; v = p @ M @ p
print(f"alpha={a}: status={r.status} [{r.message.split('.')[0]}]  incumbent 1/m={1/v:.10f} (9K1+K4={phi_cand:.10f})"
      f"  dual bound m>={r.mip_dual_bound:.12f} -> 1/m<={1/r.mip_dual_bound:.10f}  gap={r.mip_gap}  t={time.time()-t:.1f}s")
