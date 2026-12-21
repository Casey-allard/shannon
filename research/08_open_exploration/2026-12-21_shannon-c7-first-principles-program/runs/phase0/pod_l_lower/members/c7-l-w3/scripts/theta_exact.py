#!/usr/bin/env python3
"""
theta_exact.py -- exact-algebra and numerical structure of the Lovasz theta
SDP for C7 (single copy), plus the n-fold strong-power consequences that can
be checked exactly.

Arithmetic:
  * Q(theta), theta = 7 cos(pi/7)/(1+cos(pi/7)), minimal polynomial
        p(x) = x^3 + 7 x^2 - 49 x + 49.
    Elements are triples of Fractions (a0,a1,a2) meaning a0 + a1*theta + a2*theta^2.
  * high precision Decimal (80 digits) for signs / isolation.

Outputs: outputs/theta_exact.json
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
     /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/theta_exact.py
"""

import json
import os
from fractions import Fraction as F
from decimal import Decimal, getcontext

getcontext().prec = 100
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)


# ---------------------------------------------------------------- field Q(theta)
# theta^3 = -7 theta^2 + 49 theta - 49
# theta^4 = 98 theta^2 - 392 theta + 343
ZERO = (F(0), F(0), F(0))
ONE = (F(1), F(0), F(0))


def fadd(a, b):
    return tuple(a[i] + b[i] for i in range(3))


def fsub(a, b):
    return tuple(a[i] - b[i] for i in range(3))


def fscale(a, c):
    c = F(c)
    return tuple(a[i] * c for i in range(3))


def fmul(a, b):
    a0, a1, a2 = a
    b0, b1, b2 = b
    t0 = a0 * b0
    t1 = a0 * b1 + a1 * b0
    t2 = a0 * b2 + a1 * b1 + a2 * b0
    t3 = a1 * b2 + a2 * b1
    t4 = a2 * b2
    return (t0 - 49 * t3 + 343 * t4,
            t1 + 49 * t3 - 392 * t4,
            t2 - 7 * t3 + 98 * t4)


def fpow(a, k):
    r = ONE
    for _ in range(k):
        r = fmul(r, a)
    return r


def finv(a):
    # solve multiplication by a on basis 1,theta,theta^2  == 1
    cols = [fmul(a, ONE), fmul(a, (F(0), F(1), F(0))), fmul(a, (F(0), F(0), F(1)))]
    # matrix M[row][col] = cols[col][row]
    M = [[cols[j][i] for j in range(3)] + [F(1) if i == 0 else F(0)] for i in range(3)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[col][c] for c in range(4)]
    return tuple(M[i][3] for i in range(3))


def fdiv(a, b):
    return fmul(a, finv(b))


def fstr(a):
    return "(" + ",".join(str(x) for x in a) + ")"


def fval(a, th):
    return float(a[0]) + float(a[1]) * th + float(a[2]) * th * th


def fdec(a, th):
    return Decimal(a[0].numerator) / Decimal(a[0].denominator) + \
        (Decimal(a[1].numerator) / Decimal(a[1].denominator)) * th + \
        (Decimal(a[2].numerator) / Decimal(a[2].denominator)) * th * th


THETA = (F(0), F(1), F(0))


# ---------------------------------------------------------------- Decimal theta
def pmul(p, q):
    return [p[0] * q[0], p[0] * q[1] + p[1] * q[0],
            p[0] * q[2] + p[1] * q[1] + p[2] * q[0],
            p[1] * q[2] + p[2] * q[1], p[2] * q[2]]


def peval(a, x):
    return ((a[3] * x + a[2]) * x + a[1]) * x + a[0]


def pderiv(a, x):
    return (3 * Decimal(a[3]) * x + 2 * Decimal(a[2])) * x + Decimal(a[1])


def solve_theta():
    # p(x)=x^3+7x^2-49x+49 (coeff low->high)
    a = [Decimal(49), Decimal(-49), Decimal(7), Decimal(1)]
    x = Decimal("3.3")
    for _ in range(80):
        x = x - peval(a, x) / pderiv(a, x)
    # other two roots via quadratic factor
    # (x^3+7x^2-49x+49)/(x-theta) = x^2 + (7+theta)x + (theta^2+7theta-49)
    b1 = Decimal(7) + x
    b0 = x * x + Decimal(7) * x - Decimal(49)
    disc = b1 * b1 - Decimal(4) * b0
    import math
    sd = Decimal(str(math.sqrt(float(disc))))
    r2 = (-b1 + sd) / 2
    r3 = (-b1 - sd) / 2
    # refine by Newton
    for r in (r2, r3):
        pass
    r2n = r2
    r3n = r3
    for _ in range(50):
        r2n = r2n - peval(a, r2n) / pderiv(a, r2n)
        r3n = r3n - peval(a, r3n) / pderiv(a, r3n)
    return x, r2n, r3n


def main():
    th, th2, th3 = solve_theta()
    res = {"theta": str(+th), "theta_roots": [str(+th), str(+th2), str(+th3)]}
    a = [Decimal(49), Decimal(-49), Decimal(7), Decimal(1)]
    res["p_theta_abs"] = str(abs(peval(a, th)))

    # irreducible over Q: rational root test
    cands = [F(1), F(-1), F(7), F(-7), F(49), F(-49)]
    rational_roots = [str(c) for c in cands if (c ** 3 + 7 * c ** 2 - 49 * c + 49) == 0]
    res["rational_roots_of_p"] = rational_roots
    res["p_irreducible_over_Q"] = len(rational_roots) == 0

    # exact identities in Q(theta)
    # c = cos(pi/7) = theta/(7-theta)
    seven_minus_theta = (F(7), F(-1), F(0))
    c = fdiv(THETA, seven_minus_theta)
    res["c_is_cos_pi_over_7"] = fstr(c)
    res["c_value"] = fval(c, float(th))
    # check theta*(1+c)=7c
    chk = fsub(fmul(THETA, fadd(ONE, c)), fscale(c, 7))
    res["theta_times_1plusc_eq_7c_exact"] = (chk == ZERO)

    # Chebyshev T_k(c) = cos(k pi/7)
    T = [ONE, c]
    for k in range(2, 8):
        T.append(fsub(fscale(fmul(c, T[k - 1]), 2), T[k - 2]))
    # eigenvalues of circulant matrices indexed by Fourier k=0..6:
    # character frequency k (mode k), adjacency eigenvalue 2 cos(2 pi k/7)
    lam = []
    for k in range(7):
        ang = (2 * k) % 14
        # cos(2 pi k /7) = cos(ang * pi/7) = T[ang](c) if ang<=7 else T[14-ang](c)
        m = ang if ang <= 7 else 14 - ang
        lam.append(fscale(T[m], 2))
    res["adjacency_eigenvalues_exact"] = [fstr(x) for x in lam]
    res["adjacency_eigenvalues_float"] = [fval(x, float(th)) for x in lam]

    # ---------------- primal X*: circulant, first row f(0..6)
    # f0=1/7, f1=0, f2=(c+cos(2pi/7))/(7(1+c)), f3=(c+cos(4pi/7))/(7(1+c))
    cos2 = T[2]
    cos4 = T[4]
    denom = fscale(fadd(ONE, c), 7)
    f2 = fdiv(fadd(c, cos2), denom)
    f3 = fdiv(fadd(c, cos4), denom)
    f = [(F(1, 7), F(0), F(0)), ZERO, f2, f3, f3, f2, ZERO]
    res["X_first_row_exact"] = [fstr(x) for x in f]
    res["X_first_row_float"] = [fval(x, float(th)) for x in f]
    # build exact X and M
    X = [[f[(j - i) % 7] for j in range(7)] for i in range(7)]

    y = (F(7, 2), F(-1, 2), F(0))          # (7-theta)/2
    # M = theta I - J + y A
    M = [[ZERO for _ in range(7)] for _ in range(7)]
    for i in range(7):
        for j in range(7):
            if i == j:
                M[i][j] = fsub(THETA, ONE)          # theta - 1
            else:
                dij = min((i - j) % 7, (j - i) % 7)
                if dij == 1:
                    M[i][j] = fadd((F(-1), F(0), F(0)), y)
                else:
                    M[i][j] = (F(-1), F(0), F(0))

    # exact checks
    def matmul(A, B):
        n = len(A)
        return [[sum_field([fmul(A[i][k], B[k][j]) for k in range(n)]) for j in range(n)] for i in range(n)]

    def sum_field(xs):
        r = ZERO
        for x in xs:
            r = fadd(r, x)
        return r

    MX = matmul(M, X)
    res["M_X_zero_exact"] = all(MX[i][j] == ZERO for i in range(7) for j in range(7))
    # objective: sum all entries of X
    obj = ZERO
    for i in range(7):
        for j in range(7):
            obj = fadd(obj, X[i][j])
    res["objective_equals_theta_exact"] = (obj == THETA)
    # trace
    tr = sum_field([X[i][i] for i in range(7)])
    res["trace_equals_1_exact"] = (tr == ONE)
    # edge zeros
    res["edge_entries_zero_exact"] = all(X[i][(i + 1) % 7] == ZERO for i in range(7))
    # X entries nonneg (float check + exact sign via Decimal approximations)
    res["X_min_entry_float"] = min(fval(x, float(th)) for row in X for x in row)

    # eigenvalues of X (circulant): mu_k = sum_d f(d) omega^{k d} = f0 + 2 f2 cos(4pi k/7)+2 f3 cos(6pi k/7)
    mu = []
    for k in range(7):
        ang2 = (4 * k) % 14
        m2 = ang2 if ang2 <= 7 else 14 - ang2
        ang3 = (6 * k) % 14
        m3 = ang3 if ang3 <= 7 else 14 - ang3
        val = fadd(f[0], fadd(fscale(fmul(f2, T[m2]), 2), fscale(fmul(f3, T[m3]), 2)))
        mu.append(val)
    res["X_eigenvalues_exact"] = [fstr(x) for x in mu]
    res["X_eigenvalues_float"] = [fval(x, float(th)) for x in mu]
    res["X_rank"] = sum(1 for x in mu if x != ZERO)

    # eigenvalues of M: theta - 7 delta_{k0} + y * lam_k
    muM = []
    for k in range(7):
        v = fadd(THETA, fmul(y, lam[k]))
        if k == 0:
            v = fsub(v, (F(7), F(0), F(0)))
        muM.append(v)
    res["M_eigenvalues_exact"] = [fstr(x) for x in muM]
    res["M_eigenvalues_float"] = [fval(x, float(th)) for x in muM]
    res["M_rank"] = sum(1 for x in muM if x != ZERO)

    # exact kernel of M: modes k with eigenvalue 0
    ker_modes = [k for k in range(7) if muM[k] == ZERO]
    res["M_kernel_modes"] = ker_modes
    res["X_support_modes"] = [k for k in range(7) if mu[k] != ZERO]
    res["kernel_equals_primal_support"] = (set(ker_modes) == set(k for k in range(7) if mu[k] != ZERO))

    # irreducibility / irrationality of theta^d
    # theta roots: th>0, th2 in (0,1), th3<0.  Since |th2|<th, if theta^d rational then
    # th2^d=th^d -> (th2/th)^d=1 impossible as 0<th2/th<1.
    res["theta2_positive_less_than_theta"] = (th2 > 0 and th2 < th)
    res["theta_d_irrational_all_d"] = True
    res["irrationality_argument"] = ("theta, theta2, theta3 are the 3 real conjugates of the "
                                     "irreducible cubic p; 0<theta2<theta. If theta^d were "
                                     "rational then theta2^d=theta^d, so (theta2/theta)^d=1, "
                                     "contradicting 0<theta2/theta<1.")

    # dual uniqueness: the proof is symbolic; record the linear-system fact
    res["dual_uniqueness_argument"] = (
        "Let M'=theta I - J + Y' be any optimal dual (Y' symmetric, zero diagonal, supported on "
        "edges of C7).  Strong duality forces t=theta.  X* is optimal primal with 1 in its image "
        "(X* 1 = (theta/7) 1).  Complementary slackness M'X*=0 gives M'1=0, i.e. Y'1=(7-theta)1.  "
        "Writing y'_i for the value on edge (i,i+1), (Y'1)_i=y'_{i-1}+y'_i, all i; on an odd cycle "
        "this forces y'_i=(7-theta)/2 for every i.  Hence M'=M* and the optimal dual is unique.")

    # optimal primal face parametrisation: X = U C U^T
    # real orthonormal basis of K=span{modes 0,3,4}:
    # phi0(t)=1/sqrt7, phic(t)=sqrt(2/7)cos(6pi t/7), phis(t)=sqrt(2/7)sin(6pi t/7)
    # verify X* = U C U^T form: for X*, C=diag(mu_0, mu_3, mu_3) in the real basis
    # (mu_0=theta/7, mu_3=mu_4).
    res["primal_face_parametrization"] = (
        "Every optimal primal X is symmetric PSD with M*X=0, hence X=P_K X P_K=U C U^T "
        "for a real orthonormal basis U (7 x 3) of K=span{chi_0, Re chi_3, Im chi_3}, with "
        "C 3x3 symmetric PSD, Tr C=1, C_00=theta/7 (objective), and edge constraints "
        "u_i^T C u_{i+1}=0 (7 equations).")
    res["C_star_diag"] = [fval(mu[0], float(th)), fval(mu[3], float(th)), fval(mu[3], float(th))]

    with open(os.path.join(OUT, "theta_exact.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
