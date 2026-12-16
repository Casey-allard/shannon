"""Seat Omega, round 7: independent zero-shared-code audit of R7, R8, R8'.

Written from scratch; imports nothing from verify/ or other seats.
Checks:
  A. theta(C7), theta(C9) by an independent SDP (CLARABEL) vs the closed form;
     minimal polynomials and conjugates (sympy, exact).
  B. R7 Farkas margins h(e) > 0, 60-digit mpmath for |e| <= 3000, plus the
     analytic tail bounds re-derived here; an LP (HiGHS) over the share system
     maximising off-diagonal weight on windows |e| <= 8, 15, 30 (expect 0);
     C5 calibration (expect a nontrivial feasible point).
  C. R8' odd-cycle classification: silent iff no odd k, 1<k<n/2, gcd(k,n)=1;
     exact minimal-polynomial check for odd n <= 25, Galois-orbit formula for
     odd n <= 5001; the exceptions must be exactly {3,5,9}.
  D. R8 on known tight relations: Kbar7 <= C7 x C7bar has Q(f(tau)) == 0.
  E. C9^2 is NOT Galois-silent (positive conjugate below theta^2).
"""
import math
import itertools
import numpy as np
import sympy as sp
import mpmath as mp
import cvxpy as cp
from scipy.optimize import linprog

mp.mp.dps = 60
out = {}

# ---------- A. theta via own SDP ----------
def theta_sdp(n_vert, edges):
    B = cp.Variable((n_vert, n_vert), PSD=True)
    cons = [cp.trace(B) == 1] + [B[i, j] == 0 for (i, j) in edges]
    prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    prob.solve(solver="CLARABEL")
    return prob.value

for n in (5, 7, 9):
    edges = [(i, (i + 1) % n) for i in range(n)]
    v = theta_sdp(n, edges)
    c = math.cos(math.pi / n)
    closed = n * c / (1 + c)
    print(f"A theta(C{n}) SDP={v:.10f} closed={closed:.10f} diff={abs(v-closed):.2e}")
    assert abs(v - closed) < 1e-6

y = sp.symbols("y")
for n in (7, 9):
    th = n * sp.cos(sp.pi / n) / (1 + sp.cos(sp.pi / n))
    mpoly = sp.minimal_polynomial(th, y)
    roots = sorted([complex(r).real for r in sp.Poly(mpoly, y).nroots(n=30)])
    print(f"A minpoly theta(C{n}) = {mpoly}; roots {roots}")
m7 = y**3 + 7*y**2 - 49*y + 49
m9 = y**3 + 27*y**2 - 81*y - 243
th7 = 7*sp.cos(sp.pi/7)/(1+sp.cos(sp.pi/7))
th9 = 9*sp.cos(sp.pi/9)/(1+sp.cos(sp.pi/9))
assert sp.expand(sp.minimal_polynomial(th7, y) - m7) == 0
assert sp.expand(sp.minimal_polynomial(th9, y) - m9) == 0

# ---------- B. R7 ----------
th = mp.mpf(7) * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))
r2 = mp.mpf(7) * mp.cos(3 * mp.pi / 7) / (1 + mp.cos(3 * mp.pi / 7))
assert abs(r2**3 + 7*r2**2 - 49*r2 + 49) < mp.mpf(10)**-50
lam = mp.mpf("3.5") / th
rho = r2 / th
alpha = mp.mpf("0.05")
def h(e):
    return (lam**e - 1) + alpha * (rho**e - 1)
mins_pos = min(h(e) for e in range(1, 3001))
mins_neg = min(h(-n) / n for n in range(1, 3001))
print(f"B lam={mp.nstr(lam,15)} r2={mp.nstr(r2,15)} rho={mp.nstr(rho,15)}")
print(f"B min_{{1<=e<=3000}} h(e) = {mp.nstr(mins_pos,12)} ; min_n h(-n)/n = {mp.nstr(mins_neg,12)}")
# analytic tails re-derived: e>=1: h >= (lam-1) - alpha ; e=-n: h >= n*(alpha*(1/rho-1) - ln lam)
tail_pos = (lam - 1) - alpha
tail_neg = alpha * (1 / rho - 1) - mp.log(lam)
print(f"B tail bounds: e>=1 -> {mp.nstr(tail_pos,12)} ; e<=-1 -> {mp.nstr(tail_neg,12)}*n")
assert tail_pos > 0 and tail_neg > 0 and mins_pos > 0 and mins_neg > 0
# the alpha-window: which alpha work at all?  need alpha < lam-1 and alpha > ln(lam)/(1/rho-1)
print(f"B admissible alpha window: ({mp.nstr(mp.log(lam)/(1/rho-1),10)}, {mp.nstr(lam-1,10)})")

def share_lp(rhos, lamv, N, extra_eq=True):
    es = [e for e in range(-N, N + 1)]
    # variables w_e >= 0 ; maximise sum_{e != 0} w_e
    c = np.array([-1.0 if e != 0 else 0.0 for e in es])
    A_eq = [np.ones(len(es))]
    b_eq = [1.0]
    for r in rhos:
        A_eq.append(np.array([float(r) ** e for e in es]))
        b_eq.append(1.0)
    A_ub = [np.array([float(lamv) ** e for e in es])] if lamv is not None else None
    b_ub = [1.0] if lamv is not None else None
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=np.array(A_eq), b_eq=b_eq,
                  bounds=[(0, None)] * len(es), method="highs")
    return res
for N in (8, 15, 30):
    res = share_lp([rho], lam, N)
    print(f"B C7 window |e|<={N}: status={res.status} offdiag_max={(-res.fun if res.status==0 else None)}")
    assert res.status == 0 and -res.fun < 1e-9
    res2 = share_lp([rho], None, N)
    print(f"B C7 window |e|<={N} WITHOUT chi_f budget: offdiag_max={-res2.fun:.6f}")
# C5 calibration: conjugate ratio -1, lam5 = 2.5/sqrt5
lam5 = 2.5 / math.sqrt(5)
for N in (4, 8):
    res = share_lp([-1.0], lam5, N)
    print(f"B C5 window |e|<={N}: offdiag_max={-res.fun:.6f} (nontrivial fills exist)")
    assert -res.fun > 0.5

# ---------- C. odd cycles ----------
def obstructed(n):
    return [k for k in range(3, (n + 1) // 2, 2) if 2 * k < n and math.gcd(k, n) == 1]
silent = [n for n in range(3, 5002, 2) if not obstructed(n)]
print(f"C silent odd n <= 5001 (formula): {silent}")
assert silent == [3, 5, 9]
for n in range(3, 26, 2):
    thn = n * sp.cos(sp.pi / n) / (1 + sp.cos(sp.pi / n))
    mp_ = sp.Poly(sp.minimal_polynomial(thn, y), y)
    rts = [complex(r) for r in mp_.nroots(n=30)]
    thv = float(n * math.cos(math.pi / n) / (1 + math.cos(math.pi / n)))
    below = [r.real for r in rts if abs(r.imag) < 1e-12 and 1e-9 < r.real < thv - 1e-9]
    pred = sorted(n * math.cos(k * math.pi / n) / (1 + math.cos(k * math.pi / n)) for k in obstructed(n))
    print(f"C n={n:2d} deg={mp_.degree()} positive conj below theta: {[round(b,6) for b in sorted(below)]}  predicted {[round(p,6) for p in pred]}")
    assert len(below) == len(pred) and all(abs(a - b) < 1e-8 for a, b in zip(sorted(below), pred))

# ---------- D. R8 identity on Kbar7 <= C7 x C7bar ----------
tstar = mp.log(th / r2)
dC7 = 1
thb, r2b = 7 / th, 7 / r2
dC7b = mp.log(thb / r2b) / tstar      # = -1
for tau in (0.1, 0.5, 0.9):
    f7 = th * mp.e ** (-tau * dC7)
    f7b = thb * mp.e ** (-tau * dC7b)
    Q = f7 * f7b - 7
    print(f"D tau={tau}: Q(f)={mp.nstr(Q,5)}")
    assert abs(Q) < mp.mpf(10) ** -40

# ---------- E. C9^2 ----------
th9v = mp.mpf(9) * mp.cos(mp.pi / 9) / (1 + mp.cos(mp.pi / 9))
c5 = mp.mpf(9) * mp.cos(5 * mp.pi / 9) / (1 + mp.cos(5 * mp.pi / 9))
c7 = mp.mpf(9) * mp.cos(7 * mp.pi / 9) / (1 + mp.cos(7 * mp.pi / 9))
print(f"E C9 conjugates {mp.nstr(c5,10)}, {mp.nstr(c7,10)}; squares {mp.nstr(c5**2,10)}, {mp.nstr(c7**2,10)} vs theta^2={mp.nstr(th9v**2,10)}")
assert 0 < c5**2 < th9v**2
print("ALL ASSERTIONS PASSED")
