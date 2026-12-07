#!/usr/bin/env python3
"""Wedge B / Stage 19 / Cycle 1 / Probe 1 -- EXACT global minima of the standard quadratic program
    m(M) = min_{p in Delta} p^T M p
via the KKT-complementarity MILP (HiGHS through scipy.optimize.milp):
    M p - s - m 1 = 0,  1^T p = 1,  0 <= p_i <= z_i,  0 <= s_i <= 1 - z_i,  z_i in {0,1},  min m.
Every global minimiser of a StQP is a KKT point and every KKT point has p^T M p = m (since p^T s = 0),
so the MILP optimum IS the global minimum.  Big-M = 1 is valid because 0 <= M_ij <= 1 => s_i <= 1.
Symmetry breaking (vertex transitivity of every kernel used here): p_0 >= p_i for all i.

Targets (all at alpha = 0.75 unless stated):
  (a) d=1 sanity (Phi_1 = (4+2a)/(1+a) = 3.142857)
  (b) C_5 calibration: m(w5_a^{x2}) must be exactly 1/5  (Theta(C_5)=sqrt5 sandwich)
  (c) d=2: global optimality of 9K_1 + K_4  (Phi_2 = 9 + 4/(1+a)^2)
  (d) MIXED kernels mu_{a,b} = m(w_{u1}^{x a} (x) w_1^{x b}) for (a,b)=(1,1) -- "catalysis by a
      PSD-critical coordinate" test of the Binomial Interpolation reduction (see wedge_b_c1.md).
CPU only, single process, < 60 s.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "4")
import sys, time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds

T0 = time.time()
u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * u1)


def cyc(n, a):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1.0
    return np.eye(n) + a * A


def kron_all(mats):
    M = mats[0]
    for X in mats[1:]:
        M = np.kron(M, X)
    return M


def stqp_milp(M, tlim=40.0, m_ub=1.0, m_lb=0.0):
    """m_ub: value of a known feasible point (objective cutoff); valid tightenings at any KKT point p
    with value m <= m_ub:  p_i <= (Mp)_i = m <= m_ub  (unit diagonal, M >= 0), so p_i <= m_ub z_i and p_i <= m;
    s_i = (Mp)_i - m <= rowsum-bound.  m_lb: any valid lower bound (e.g. the conic theta^-d bound)."""
    n = M.shape[0]
    Ms = sp.csr_matrix(M)
    I = sp.identity(n, format="csr")
    Z = sp.csr_matrix((n, n))
    one = sp.csr_matrix(np.ones((n, 1)))
    zc = sp.csr_matrix((n, 1))
    # variable order: p(n) s(n) z(n) m(1)
    A_kkt = sp.hstack([Ms, -I, Z, -one])                      # = 0
    A_sum = sp.hstack([sp.csr_matrix(np.ones((1, n))), sp.csr_matrix((1, 2 * n + 1))])  # = 1
    A_pz = sp.hstack([I, Z, -m_ub * I, zc])                   # p_i - m_ub z_i <= 0
    A_pm = sp.hstack([I, Z, Z, -one])                         # p_i - m <= 0
    smax = float(min(1.0, (M > 0).sum(axis=1).max() * m_ub - m_lb))
    A_sz = sp.hstack([Z, I, smax * I, zc])                    # s_i + smax z_i <= smax
    # symmetry breaking p_i - p_0 <= 0
    rows = []
    for i in range(1, n):
        r = np.zeros(3 * n + 1); r[i] = 1.0; r[0] = -1.0; rows.append(r)
    A_sym = sp.csr_matrix(np.array(rows))
    A = sp.vstack([A_kkt, A_sum, A_pz, A_pm, A_sz, A_sym]).tocsr()
    lb = np.concatenate([np.zeros(n), [1.0], -np.inf * np.ones(3 * n), -np.inf * np.ones(n - 1)])
    ub = np.concatenate([np.zeros(n), [1.0], np.zeros(n), np.zeros(n), smax * np.ones(n), np.zeros(n - 1)])
    c = np.zeros(3 * n + 1); c[-1] = 1.0
    integ = np.zeros(3 * n + 1); integ[2 * n:3 * n] = 1
    bl = np.concatenate([np.zeros(n), np.zeros(n), np.zeros(n), [0.0]])
    bl[-1] = m_lb
    bu = np.concatenate([m_ub * np.ones(n), smax * np.ones(n), np.ones(n), [m_ub]])
    res = milp(c, constraints=LinearConstraint(A, lb, ub), integrality=integ, bounds=Bounds(bl, bu),
               options={"time_limit": tlim, "mip_rel_gap": 1e-9, "disp": False})
    p = res.x[:n] if res.x is not None else None
    return res, p


def report(tag, M, expect_phi=None, tlim=40.0, m_ub=1.0, m_lb=0.0):
    t = time.time()
    res, p = stqp_milp(M, tlim, m_ub * (1 + 1e-9), m_lb * (1 - 1e-9))
    val = float(p @ M @ p)
    bound = getattr(res, "mip_dual_bound", None)
    phi = 1.0 / val
    msg = f"[{tag}] n={M.shape[0]} status={res.status} ({res.message.split('.')[0]}) " \
          f"m*={val:.12f} 1/m*={phi:.10f}"
    if bound is not None and np.isfinite(bound) and bound > 0:
        msg += f"  dual_bound(m)>={bound:.12f} -> 1/m <= {1.0/bound:.10f}"
    if expect_phi is not None:
        msg += f"  expected 1/m={expect_phi:.10f}  diff={phi-expect_phi:+.2e}"
    supp = np.where(p > 1e-9)[0]
    msg += f"  |supp|={len(supp)}  t={time.time()-t:.2f}s"
    print(msg, flush=True)
    return val, p, supp


a = 0.75
print(f"u1={u1:.10f} theta={TH:.10f} alpha={a}")
# (a) d=1
report("C7 d=1 a=.75", cyc(7, a), (4 + 2 * a) / (1 + a))
# (b) C5 calibration, alpha=0.75 > u1(C5)=0.618
report("C5 d=1 a=.75", cyc(5, a))
v5, p5, s5 = report("C5 d=2 a=.75 (must be 1/5)", kron_all([cyc(5, a)] * 2), 5.0)
# (c) C7 d=2
v2, p2, s2 = report("C7 d=2 a=.75 (9K1+K4?)", kron_all([cyc(7, a)] * 2), 9 + 4 / (1 + a) ** 2,
                    tlim=55.0, m_ub=1 / (9 + 4 / (1 + a) ** 2), m_lb=TH ** -2)
pts = [(i // 7, i % 7) for i in s2]
print("     d=2 support:", pts)
print("     weights    :", np.round(p2[s2] * (9 + 4 / (1 + a) ** 2), 6).tolist())
# also alpha = 0.65 and 0.85
for aa in (0.65, 0.85):
    report(f"C7 d=2 a={aa}", kron_all([cyc(7, aa)] * 2), 9 + 4 / (1 + aa) ** 2,
           tlim=55.0, m_ub=1 / (9 + 4 / (1 + aa) ** 2), m_lb=TH ** -2)
# (d) mixed kernel mu_{1,1}: one PSD-critical coordinate (alpha=u1) x one Motzkin-Straus coordinate
Wc = cyc(7, u1 + 1e-12)
W1 = cyc(7, 1.0)
vm, pm, sm = report("MIXED mu_{1,1}=m(w_u1 (x) w_1)  [no-catalysis value 1/(3 theta)]", np.kron(Wc, W1), 3 * TH,
                    tlim=55.0, m_ub=1 / (3 * TH), m_lb=TH ** -2)
print(f"     no-catalysis ratio (1/mu_11)/(3 theta) = {1/vm/(3*TH):.10f}")
# mixed with alpha=.75 kernel: m(w_.75 (x) w_1) vs Phi_1(.75)*3
report("MIXED m(w_.75 (x) w_1) [product value 3*Phi_1]", np.kron(cyc(7, a), W1), 3 * (4 + 2 * a) / (1 + a),
       tlim=55.0, m_ub=1 / (3 * (4 + 2 * a) / (1 + a)), m_lb=TH ** -2)
print(f"total {time.time()-T0:.2f}s")
