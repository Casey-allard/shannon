#!/usr/bin/env python3
"""Independent exact re-derivation of Pod E lead constants:
  * m1(3/5) over C7 by exhaustive support enumeration with Fractions
  * theta identities  theta = 7 s/(s+2), u1=1/s, s^3-s^2-2s+1=0 (high precision via auditlib)
  * weighted C5 alpha_w, alpha_w^2 arithmetic
  * complex-eigenvalue check of W_{u1} >= theta^-1 J (n=1) via exact char poly?
Prints JSON.
"""
import json, math, sys
from fractions import Fraction
from decimal import Decimal
import auditlib as AL

res = {}

# ---- exact m1(3/5) over C7: min p^T W p, W=I+(3/5)A, p in simplex.
s = Fraction(3, 5)
q = 7
A = [[1 if (i-j) % q in (1, q-1) else 0 for j in range(q)] for i in range(q)]
W = [[(Fraction(1) if i == j else Fraction(0)) + s * A[i][j] for j in range(q)] for i in range(q)]

def solve(M, b):
    n = len(b)
    aug = [list(map(Fraction, row)) + [Fraction(b[i])] for i, row in enumerate(M)]
    for c in range(n):
        piv = next((r for r in range(c, n) if aug[r][c] != 0), None)
        if piv is None:
            return None
        aug[c], aug[piv] = aug[piv], aug[c]
        pv = aug[c][c]
        aug[c] = [x / pv for x in aug[c]]
        for r in range(n):
            if r != c and aug[r][c] != 0:
                f = aug[r][c]
                aug[r] = [a - f * bb for a, bb in zip(aug[r], aug[c])]
    return [aug[i][n] for i in range(n)]

best = None
all_supports = []
for mask in range(1, 1 << q):
    S = [i for i in range(q) if (mask >> i) & 1]
    k = len(S)
    if k == 1:
        p = [Fraction(0)] * q
        p[S[0]] = Fraction(1)
        m = W[S[0]][S[0]]
    else:
        M = [[W[S[i]][S[j]] for j in range(k)] + [Fraction(-1)] for i in range(k)]
        M.append([Fraction(1)] * k + [Fraction(0)])
        b = [Fraction(0)] * k + [Fraction(1)]
        sol = solve(M, b)
        if sol is None:
            continue
        pv = sol[:k]
        m = sol[k]
        if any(x <= 0 for x in pv):
            continue
        if any(sum(W[z][S[j]] * pv[j] for j in range(k)) - m < 0 for z in range(q) if z not in S):
            continue
        p = [Fraction(0)] * q
        for i, idx in enumerate(S):
            p[idx] = pv[i]
    # verify stationarity: W p >= m * 1, equality on support
    values = [sum(W[i][j] * p[j] for j in range(q)) for i in range(q)]
    if min(values) < m or any(values[i] != m for i in S):
        continue
    val = sum(p[i] * W[i][j] * p[j] for i in range(q) for j in range(q))
    if val != m:
        continue
    all_supports.append((m, S))
    if best is None or m < best[0]:
        best = (m, S, p)
min_by_support = min(m for m, S in all_supports)
res["m1_3over5"] = {
    "min": [best[0].numerator, best[0].denominator],
    "min_float": float(best[0]),
    "support": best[1],
    "p": [[x.numerator, x.denominator] for x in best[2]],
    "stationary_supports": len(all_supports),
    "n_supports_enumerated": 127,
    "matches_31_101": best[0] == Fraction(31, 101),
    "p_matches_lead": [str(x) for x in best[2]] == ["25/101","10/101","10/101","25/101","0","31/101","0"],
}

# ---- theta identities
th = AL.theta_c7(90)
res["theta_90d"] = str(th)
res["theta_float"] = repr(AL.theta_c7_float())
# s^3-s^2-2s+1=0 at s=2cos(pi/7)
from decimal import getcontext
getcontext().prec = 100
# compute 2cos via theta relation? use cos decimal from auditlib internal
import decimal
PI = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148086513282306647093844609550582231725359408128")
c = AL._dec_cos(PI / 7, 95)
ss = 2 * c
res["poly_s_at_2cos"] = str(ss**3 - ss**2 - 2*ss + 1)
res["theta_via_s"] = str(7*ss/(ss+2))
res["theta_matches"] = abs(7*ss/(ss+2) - th) < Decimal(10)**-80

# ---- weighted C5 q arithmetic
q5 = [359, 19, 8, 8, 348]
res["weighted_C5"] = {
  "sum": sum(q5),
  "alpha1": max(q5),
  "alpha2_affine": sum(q5[i]*q5[(2*i) % 5] for i in range(5)),
  "best_affine2": max(sum(q5[i]*q5[(a*i+b) % 5] for i in range(5)) for a in (1,2,3,4) for b in range(5)),
}
# exhaustive max weight independent set of C5 blow-up = max over independent subsets of C5
ind = []
for mask in range(1, 32):
    S = [i for i in range(5) if (mask >> i) & 1]
    if all((a-b) % 5 not in (1,4) for a in S for b in S if a != b):
        ind.append((sum(q5[i] for i in S), S))
res["weighted_C5"]["max_independent_weight"] = max(ind)[0]
res["weighted_C5"]["maximizer"] = max(ind)[1]
print(json.dumps(res, indent=2))
