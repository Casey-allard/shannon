#!/usr/bin/env python3
r"""Cyclotomic-integrality probe for the Fourier profile of an independent set in C7^2.

For an independent code I subset Z7^2 of size M, define lambda_y = |hat(1_I)(y)|^2
for y in Z7^2, y != 0.  Then
  * lambda_y lies in O_K, K = Q(theta), theta = 2 cos(2 pi/7), and is totally nonnegative;
  * lambda_{a y} = sigma_a(lambda_y) for a in F7^x (sigma: theta -> theta^2 - 2);
  * S(d) = sum_{y != 0} lambda_y zeta^{-<y,d>} equals 49 c_d, where c_d = #{(x,x') in I^2 : x - x' = d};
    so S(0) = 49 M, S(d) = 0 for d in {0,+-1}^2 \ {0}, and S(d) >= 0 for all d (integers, multiples of 49).

Here we solve a MILP feasibility relaxation: variables are the 8 orbit representatives
alpha_j = x_j + y_j theta + z_j theta^2 in O_K, x_j,y_j,z_j integers, with
  - total nonnegativity alpha_j^{(i)} >= 0 at the three real embeddings,
  - S(d)=0 on the forbidden box, S(0)=49M, S(d)>=0 elsewhere (and optionally S(d)/49 integer, <=49M).

M=11 (n=2): if infeasible, the relaxation proves alpha(C7^2) <= 10; if feasible, the relaxation
does not see the known alpha(C7^2)=10 bound.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
import json
import math
import sys
from fractions import Fraction

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

# ---------- Q(theta), theta^3 + theta^2 - 2 theta - 1 = 0 ----------
# triple (a,b,c) = a + b theta + c theta^2

def kmul(u, v):
    a, b, c = [Fraction(x) for x in u]
    d, e, f = [Fraction(x) for x in v]
    # (a+bT+cT^2)(d+eT+fT^2)
    # T^3 = -T^2 + 2T + 1 ; T^4 = 3T^2 - T - 1
    # coefficients:
    # const: ad + (bf+ce)*1 + cf*(-1)
    # T:    ae+bd + (bf+ce)*2 + cf*(-1)
    # T^2:  af+be+cd + (bf+ce)*(-1) + cf*3
    const = a * d + (b * f + c * e) - c * f
    t1 = a * e + b * d + 2 * (b * f + c * e) - c * f
    t2 = a * f + b * e + c * d - (b * f + c * e) + 3 * c * f
    return (const, t1, t2)


def kadd(u, v):
    return tuple(Fraction(u[i]) + Fraction(v[i]) for i in range(3))


# c(t) = 2 cos(2 pi t / 7) in the theta basis
CT = {
    0: (Fraction(2), Fraction(0), Fraction(0)),
    1: (Fraction(0), Fraction(1), Fraction(0)),
    2: (Fraction(-2), Fraction(0), Fraction(1)),
    3: (Fraction(1), Fraction(-1), Fraction(-1)),
    4: (Fraction(1), Fraction(-1), Fraction(-1)),
    5: (Fraction(-2), Fraction(0), Fraction(1)),
    6: (Fraction(0), Fraction(1), Fraction(0)),
}

# sigma action on alpha = (x,y,z): (x - 2y + 3z, -z, y-z)
# sigma^2: (x + y + 2z, z-y, -y)
def sigma_coeffs(var_index):
    """Return triple of K elements (coefficient of x, y, z) for sigma(alpha)."""
    x = [(Fraction(1)), Fraction(0), Fraction(0)]
    # easier: return linear maps on (x,y,z) for each K coordinate
    return None


def linear_forms(n=2):
    """For each d in Z7^2 return rational linear form L_d on variables (x_j,y_j,z_j)_j.

    S(d) = sum_j [ alpha_j c(t_j) + sigma(alpha_j) c(2 t_j) + sigma^2(alpha_j) c(4 t_j) ]
    is Galois-invariant, hence rational; L_d is its rational value.
    """
    reps = [(1, 0)] + [(t, 1) for t in range(7)]
    assert len(reps) == 8
    seen = set()
    for (a, b) in reps:
        for s in range(1, 7):
            seen.add(((s * a) % 7, (s * b) % 7))
    assert len(seen) == 48, len(seen)
    nv = 8 * 3
    e = [(Fraction(1), Fraction(0), Fraction(0)),
         (Fraction(0), Fraction(1), Fraction(0)),
         (Fraction(0), Fraction(0), Fraction(1))]
    # sigma(x,y,z) = (x-2y+3z, -z, y-z): images of the three basis vectors
    sig = [(Fraction(1), Fraction(0), Fraction(0)),
           (Fraction(-2), Fraction(0), Fraction(1)),
           (Fraction(3), Fraction(-1), Fraction(-1))]
    # sigma^2(x,y,z) = (x+y+2z, z-y, -y)
    sig2 = [(Fraction(1), Fraction(0), Fraction(0)),
            (Fraction(1), Fraction(-1), Fraction(-1)),
            (Fraction(2), Fraction(1), Fraction(0))]
    L = {}
    for d0 in range(7):
        for d1 in range(7):
            coef = [Fraction(0)] * nv
            full = [Fraction(0), Fraction(0), Fraction(0)]
            for j, (a, b) in enumerate(reps):
                t = (a * d0 + b * d1) % 7
                for k in range(3):
                    p1 = kmul(e[k], CT[t])
                    p2 = kmul(sig[k], CT[(2 * t) % 7])
                    p3 = kmul(sig2[k], CT[(4 * t) % 7])
                    tot = kadd(kadd(p1, p2), p3)
                    coef[j * 3 + k] += tot[0]
                    full[1] += tot[1]
                    full[2] += tot[2]
            assert full[1] == 0 and full[2] == 0, (d0, d1, full)
            L[(d0, d1)] = coef
    return reps, L


def solve_milp(M, divisibility=False, alpha_max=False, time_limit=60.0):
    reps, L = linear_forms()
    nv = 24
    # Build constraints on variables (x_j,y_j,z_j)
    # total nonnegativity: alpha_j at 3 embeddings >= 0
    theta = [2 * math.cos(2 * math.pi / 7), 2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)]
    rows = []
    lo = []
    hi = []
    # Delsarte equalities/inequalities on S(d)=L_d
    box = {(d0, d1) for d0 in range(7) for d1 in range(7)}
    forbidden = {((d0 % 7), (d1 % 7)) for d0 in range(-1, 2) for d1 in range(-1, 2)} - {(0, 0)}
    # S(d) = sum_{y != 0} lambda_y zeta^{-<y,d>}.
    # With lambda_0 = M^2:  S(0) = 49 M - M^2 ;  S(d) = 49 c_d - M^2  (d != 0),
    # where c_d = #{(x,x') in I^2 : x-x'=d}; c_d = 0 on the forbidden box.
    M2 = float(M) * M
    rows.append([float(c) for c in L[(0, 0)]])
    lo.append(49.0 * M - M2)
    hi.append(49.0 * M - M2)
    for d in sorted(forbidden):
        rows.append([float(c) for c in L[d]])
        lo.append(-M2)
        hi.append(-M2)
    for d in sorted(box - forbidden - {(0, 0)}):
        rows.append([float(c) for c in L[d]])
        lo.append(-M2)
        hi.append(49.0 * M - M2 if alpha_max else np.inf)
    # total nonnegativity (float inequalities)
    for j in range(8):
        for i in range(3):
            row = [0.0] * nv
            row[3 * j + 0] = 1.0
            row[3 * j + 1] = theta[i]
            row[3 * j + 2] = theta[i] ** 2
            rows.append(row)
            lo.append(0.0)
            hi.append(np.inf)
    A = np.array(rows)
    constraints = [LinearConstraint(A, np.array(lo), np.array(hi))]
    integrality = np.ones(nv)
    # crude bounds from total nonnegativity not straightforward; give generous bounds
    # Valid bounds from total nonnegativity + S(0)=7^n M-M^2:
    # sum_j Tr(alpha_j) = (49 M - M^2)/2, each Tr(alpha_j) >= 0, and the simplex
    # {alpha>=0, sum alpha_i <= B} in O_K coordinates (x,y,z) has
    # |x| <= B, |y| <= B/2+1, |z| <= B/2+1.
    B = (49.0 * M - M * M) / 2.0
    lb = np.empty(nv)
    ub = np.empty(nv)
    for j in range(8):
        lb[3 * j + 0], ub[3 * j + 0] = -B - 1.0, B + 1.0
        lb[3 * j + 1], ub[3 * j + 1] = -B / 2.0 - 2.0, B / 2.0 + 2.0
        lb[3 * j + 2], ub[3 * j + 2] = -B / 2.0 - 2.0, B / 2.0 + 2.0
    if divisibility:
        # S(d) = 49 u_d for all d != 0, u_d integer >=0, <= M ; S(0)=49M
        nd = len(box) - 1
        dlist = sorted(box - {(0, 0)})
        nv2 = nv + nd
        A2 = np.zeros((A.shape[0] + nd, nv2))
        A2[:A.shape[0], :nv] = A
        lo2 = lo + [0.0] * nd
        hi2 = hi + [0.0] * nd
        for r, d in enumerate(dlist):
            A2[A.shape[0] + r, :nv] = [float(c) for c in L[d]]
            A2[A.shape[0] + r, nv + r] = -49.0
            lo2[A.shape[0] + r] = -M2
            hi2[A.shape[0] + r] = -M2
        constraints = [LinearConstraint(A2, np.array(lo2), np.array(hi2))]
        integrality = np.ones(nv2)
        lb = np.concatenate([lb, np.zeros(nd)])
        ub = np.concatenate([ub, np.full(nd, float(M))])
    res = milp(c=np.zeros(len(integrality)), integrality=integrality,
               bounds=Bounds(lb, ub), constraints=constraints,
               options={"time_limit": time_limit, "disp": False, "mip_rel_gap": 0.0})
    return res, reps, L



def maxmin_margin(M=11, time_limit=60.0):
    """Maximize t s.t. integer equations hold and every alpha_j conjugate >= t.

    Returns t_max.  t_max < 0 certifies that no totally nonnegative integer profile exists
    (with a quantitative margin over solver tolerances).
    """
    reps, L = linear_forms()
    nv = 24
    box = {(d0, d1) for d0 in range(7) for d1 in range(7)}
    forbidden = {((d0 % 7), (d1 % 7)) for d0 in range(-1, 2) for d1 in range(-1, 2)} - {(0, 0)}
    ths = [2 * math.cos(2 * math.pi / 7), 2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)]
    M2 = float(M) * M
    B = (49.0 * M - M * M) / 2.0
    rows, lo, hi = [], [], []
    rows.append([float(c) for c in L[(0, 0)]] + [0.0]); lo.append(49.0 * M - M2); hi.append(49.0 * M - M2)
    for d in sorted(forbidden):
        rows.append([float(c) for c in L[d]] + [0.0]); lo.append(-M2); hi.append(-M2)
    for d in sorted(box - forbidden - {(0, 0)}):
        rows.append([float(c) for c in L[d]] + [0.0]); lo.append(-M2); hi.append(np.inf)
    for j in range(8):
        for i in range(3):
            row = [0.0] * (nv + 1)
            row[3 * j] = 1.0
            row[3 * j + 1] = ths[i]
            row[3 * j + 2] = ths[i] ** 2
            row[nv] = -1.0
            rows.append(row); lo.append(0.0); hi.append(np.inf)
    A = np.array(rows)
    lb = np.empty(nv + 1); ub = np.empty(nv + 1)
    for j in range(8):
        lb[3 * j], ub[3 * j] = -B - 1, B + 1
        lb[3 * j + 1], ub[3 * j + 1] = -B / 2 - 2, B / 2 + 2
        lb[3 * j + 2], ub[3 * j + 2] = -B / 2 - 2, B / 2 + 2
    lb[nv], ub[nv] = -1000.0, 1000.0
    c = np.zeros(nv + 1); c[-1] = -1.0
    integrality = np.zeros(nv + 1); integrality[:nv] = 1.0
    res = milp(c=c, integrality=integrality, bounds=Bounds(lb, ub),
               constraints=[LinearConstraint(A, np.array(lo), np.array(hi))],
               options={"time_limit": time_limit})
    return {"status": int(res.status), "success": bool(res.success),
            "t_max": (float(res.x[-1]) if res.x is not None else None),
            "message": str(res.message)}


def validate_actual_code():
    """Explicit independent 10-set in Z7^2: recover its O_K profile and check the identities."""
    S = [(6, 6), (2, 0), (4, 1), (4, 5), (1, 2), (5, 3), (2, 5), (0, 4), (3, 3), (6, 1)]
    box = {(0, 0), (0, 1), (0, 6), (1, 0), (1, 1), (1, 6), (6, 0), (6, 1), (6, 6)}
    indep = all(((a[0] - b[0]) % 7, (a[1] - b[1]) % 7) not in box for a in S for b in S if a != b)
    M = len(S)
    reps, L = linear_forms()
    ths = [2 * math.cos(2 * math.pi / 7), 2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)]
    Vmat = np.array([[1.0, t, t * t] for t in ths])
    Vinv = np.linalg.inv(Vmat)
    zeta = complex(math.cos(2 * math.pi / 7), math.sin(2 * math.pi / 7))
    def lam(y):
        z = sum(zeta ** ((x[0] * y[0] + x[1] * y[1]) % 7) for x in S)
        return abs(z) ** 2
    alphas = []
    for (a, b) in reps:
        vals = np.array([lam((a, b)), lam(((2 * a) % 7, (2 * b) % 7)), lam(((4 * a) % 7, (4 * b) % 7))])
        xyz = Vinv @ vals
        assert np.max(np.abs(xyz - np.round(xyz))) < 1e-8
        alphas.append([int(v) for v in np.round(xyz)])
    flat = [v for al in alphas for v in al]
    maxerr = 0.0
    for d0 in range(7):
        for d1 in range(7):
            Sd = sum(float(c) * flat[i] for i, c in enumerate(L[(d0, d1)]))
            cd = sum(1 for x in S for xp in S if ((x[0] - xp[0]) % 7, (x[1] - xp[1]) % 7) == (d0, d1))
            maxerr = max(maxerr, abs(Sd - (49 * cd - M * M)))
    embs = [[x + y * t + z * t * t for t in ths] for (x, y, z) in alphas]
    return {"code": S, "size": M, "independent": bool(indep), "alphas": alphas,
            "max_identity_error": float(maxerr),
            "min_conjugate": float(min(min(e) for e in embs)),
            "trace_sum": float(sum(sum(e) for e in embs))}

def main():
    out = {"theta_constants": {"theta_roots": [2 * math.cos(2 * math.pi / 7), 2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)]}}
    # quick sanity: verify linear forms rational, S(0) form equals 2*Tr expansions
    reps, L = linear_forms()
    out["num_linear_forms"] = len(L)
    # check L_d nonzero etc
    for M, div in ((10, False), (11, False), (11, True), (12, False)):
        if True:
            try:
                res, reps, L = solve_milp(M, divisibility=div, alpha_max=False, time_limit=40.0)
                rec = {"status": int(res.status), "message": str(res.message), "success": bool(res.success)}
                if res.x is not None:
                    x = np.round(res.x[:24]).astype(int)
                    # verify integrality of continuous vars too
                    rec["first_vars"] = x.tolist()
                    rec["max_abs_frac"] = float(np.max(np.abs(res.x[:24] - x)))
                    # embeddings of the 8 alpha_j
                    ths = [2 * math.cos(2 * math.pi / 7), 2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)]
                    embs = []
                    for j in range(8):
                        xj, yj, zj = x[3 * j:3 * j + 3]
                        embs.append([float(xj + yj * t + zj * t * t) for t in ths])
                    rec["embeddings"] = embs
                    rec["min_embedding"] = float(min(min(e) for e in embs))
                    rec["trace_sum"] = float(sum(sum(e) for e in embs))
                    rec["expected_trace_sum"] = float((49 * M - M * M) / 2.0)
                out[f"M{M}_div{int(div)}"] = rec
                print(f"M={M} div={div}: status={res.status} success={res.success} {res.message}", file=sys.stderr)
            except Exception as e:
                out[f"M{M}_div{int(div)}"] = {"error": repr(e)}
                print(f"M={M} div={div}: ERROR {e!r}", file=sys.stderr)
    out["validation_actual_size10_code"] = validate_actual_code()
    out["M11_maxmin_margin"] = maxmin_margin(11)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
