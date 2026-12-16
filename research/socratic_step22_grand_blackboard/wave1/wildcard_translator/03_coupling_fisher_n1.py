"""03_coupling_fisher_n1.py -- wildcard first test: n=1 coupling-constant equilibrium family.

For W_s = I + s A(C7) on Delta_7, compute exactly (support enumeration / rational):
  m_1(s) = min_p p^T W_s p,  p_s (unique minimiser?),
  Lambda_1(s) = (s/n) d/ds log m_1(s)   [Stage-30 slope; n=1],
  conflict probability c(s) = p_s^T A p_s,
  'Fisher information' I(s) = sum_i p_i (d/ds log p_i)^2 (when p_i>0),
  and candidate 'conflict variance' V(s) = Var_{X,Y~p_s}[1_{X~Y}] (conflict indicator).
Check Cramer-Rao-type / fluctuation-dissipation identities and whether any
second-moment inequality gives a nontrivial lower bound on the Stage-30 integral.
"""
import itertools, json, math, os
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)

def cyc_adj(n):
    A = sp.zeros(n)
    for i in range(n):
        A[i, (i+1) % n] = 1
        A[i, (i-1) % n] = 1
    return A

n = 7
A = cyc_adj(n)
I = sp.eye(n)
s = sp.symbols('s', positive=True)

def solve_qp(sval):
    """Exact minimiser of p^T W_s p on the simplex by support enumeration."""
    W = I + sval * A
    best = None
    for r in range(1, n + 1):
        for U in itertools.combinations(range(n), r):
            WU = W.extract(list(U), list(U))
            try:
                inv1 = WU.inv() * sp.ones(r, 1)
            except Exception:
                continue
            den = sum(inv1)
            if den == 0:
                continue
            pv = inv1 / den
            if any(x < 0 for x in pv):
                continue
            val = (pv.T * WU * pv)[0]
            if best is None or val < best[0] - sp.Rational(1, 10**30):
                best = (sp.simplify(val), U, [sp.simplify(x) for x in pv])
    return best

grid = [sp.Rational(k, 100) for k in (56, 58, 60, 62, 65, 68, 70, 75, 80, 85, 90, 95, 100)]
res = []
for sv in grid:
    val, U, pv = solve_qp(sv)
    m = sp.simplify(val)
    p = sp.zeros(n, 1)
    for u, x in zip(U, pv):
        p[u] = x
    c = sp.simplify((p.T * A * p)[0])          # p^T A p
    lam = sp.simplify(sv * c / m)               # Lambda_1(s): (s/n) m'/m = s*p^T A p / m
    # variance of the conflict indicator for X,Y iid p: Bernoulli(c)-> var c(1-c)
    res.append(dict(s=str(sv), support=list(U), p=[str(x) for x in p],
                    m=str(m), c=str(c), Lambda=str(lam),
                    var_indicator=str(sp.simplify(c*(1-c))),
                    pF=[float(x) for x in p], mF=float(m), cF=float(c), LamF=float(lam)))
    print("s=", float(sv), "U=", U, "m=", float(m), "c=", float(c), "Lam=", float(lam))

# numerical derivatives of Lambda and Fisher info from the exact family:
# use a fine rational grid to interpolate: compute symbolic family if support stable.
# Fit polynomial/rational on fine grid.
fine = [sp.Rational(k, 1000) for k in range(560, 1001, 5)]
vals = {}
for sv in fine:
    b = solve_qp(sv)
    vals[sv] = (b[0], b[1], b[2])

# Fisher information I(s) = 4 * sum_i (d/ds sqrt(p_i))^2  (classical Fisher / 4 for the Hellinger form)
# approximate with central differences
def lamsv(sv):
    val, U, pv = vals[sv]
    p = np.zeros(n); 
    for u, x in zip(U, pv): p[u] = float(x)
    return float(sv) * float(p @ np.array(A.tolist(), dtype=float) @ p) / float(val), p

out_fisher = []
for i in range(1, len(fine) - 1):
    h = float(fine[i+1] - fine[i-1])
    l0, p0 = lamsv(fine[i])
    lp, pp = lamsv(fine[i+1])
    lm, pm = lamsv(fine[i-1])
    dl = (lp - lm) / h
    # discrete Fisher information from symmetric difference of sqrt(p)
    sp_ = np.sqrt(np.maximum(p0, 0)); spp = np.sqrt(np.maximum(pp, 0)); spm = np.sqrt(np.maximum(pm, 0))
    dsqrt = (spp - spm) / h
    fisher = 4 * float(dsqrt @ dsqrt)
    out_fisher.append(dict(s=float(fine[i]), Lambda=l0, dLambda=dl, fisher=fisher, p=[float(x) for x in p0]))

with open(os.path.join(OUT, "03_coupling_fisher_n1.json"), "w") as fh:
    json.dump(dict(grid=res, fisher_note="fisher is the classical 4 sum (d sqrt p)^2 approximation", fisher=out_fisher), fh, indent=1)
print("wrote", os.path.join(OUT, "03_coupling_fisher_n1.json"))
