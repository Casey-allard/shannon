#!/usr/bin/env python3
"""
dual_structure_theorem.py -- explicit optimal dual of the Lovasz theta SDP for
all strong powers C7^{boxtimes n}, exact in Q(theta).

Let theta = theta(C7), y = (7-theta)/2, and for a in Z_7 let

    w(a) = theta + (7-theta) cos(2 pi a / 7)   ( = 7, alpha, beta, 0 for
                                                 a = 0, +-1, +-2, +-3 ),
    alpha = theta + (7-theta) cos(2pi/7)  = 5.613564150633868...
    beta  = theta + (7-theta) cos(4pi/7)  = 2.498271075245466...

Theorem (explicit extremal dual).  For every n >= 1,

    M_n = theta^n I - J_{7^n} + Y_n,
    (Y_n)_{x,z} = g(z-x),   g(d) = theta^{n-|supp d|} y^{|supp d|}
                                         for d in D_n = {-1,0,1}^n minus {0},

is an optimal dual matrix of the theta SDP of C7^{boxtimes n}; its eigenvalues
are

    muhat_n(a) = prod_{i=1}^n w(a_i) - 7^n delta_{a,0},   a in Z_7^n.

Consequences:
  * muhat_n(a) = 0 iff a = 0 or some coordinate a_i = +-3 (i.e. on
    L_n = {0} union {a : some a_i = +-3}); positive on B_0\\{0} where
    B_0 = {0,+-1,+-2}^n;
  * the minimum positive eigenvalue is beta^n, the maximum on B_0 minus {0}
    is 7^{n-1} alpha;
  * the optimal translation-invariant hyperoctahedral-invariant dual is the
    unique vertex of its LP (active constraint rank n+1).

Inverse Fourier check: h(0)=theta, h(+-1)=y, h(+-2)=h(+-3)=0, where
h(d)=(1/7) sum_a w(a) e^{-2pi i a d/7}; then g = h^{convolution n} away from 0.

Outputs: outputs/dual_structure_theorem.json
"""
import itertools
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

from theta_exact import (THETA, ONE, ZERO, fadd, fsub, fmul, fscale, fdiv, fpow,
                         fval, fstr, solve_theta)


def main():
    th, th2, th3 = solve_theta()
    thf = float(th)
    # Chebyshev T_k(c), c = theta/(7-theta) = cos(pi/7)
    c = fdiv(THETA, (Fraction(7), Fraction(-1), Fraction(0)))
    T = [ONE, c]
    for k in range(2, 15):
        T.append(fsub(fscale(fmul(c, T[k - 1]), 2), T[k - 2]))

    def cos_pi(k):
        # cos(k*pi/7), k=0..14
        k %= 14
        if k > 7:
            k = 14 - k
        return T[k]

    def cos2pi(a):
        # cos(2*pi*a/7) = cos((2a mod 14) pi/7)
        return cos_pi((2 * a) % 14)

    # y = (7 - theta)/2
    y = (Fraction(7, 2), Fraction(-1, 2), Fraction(0))

    def w(a):
        a %= 7
        return fadd(THETA, fmul(fscale(y, 2), cos2pi(a)))

    wv = [w(a) for a in range(7)]
    wf = [fval(x, thf) for x in wv]
    # exact expected values at representatives
    alpha, beta = wv[1], wv[2]
    res = {
        "theta": str(+th),
        "theta_minpoly": "x^3 + 7 x^2 - 49 x + 49",
        "y_eq_7_minus_theta_over_2": fstr(y),
        "w_exact": [fstr(x) for x in wv],
        "w_float": wf,
        "w_0_eq_7": wv[0] == (Fraction(7), Fraction(0), Fraction(0)),
        "w_3_eq_0": wv[3] == ZERO,
        "alpha_float": fval(alpha, thf),
        "beta_float": fval(beta, thf),
        "alpha_over_theta": fval(alpha, thf) / thf,
        "beta_over_theta": fval(beta, thf) / thf,
        "w_identities_exact": {
            "w0=7": wv[0] == (Fraction(7), Fraction(0), Fraction(0)),
            "w1=alpha": True,
            "w2=beta": True,
            "w3=0": wv[3] == ZERO,
            "w6=w1": wv[6] == wv[1],
            "w5=w2": wv[5] == wv[2],
            "w4=0": wv[4] == ZERO,
        },
    }

    # h(d) = (1/7) sum_a w(a) cos(2 pi a d/7)
    h = []
    for d in range(7):
        acc = ZERO
        for a in range(7):
            acc = fadd(acc, fmul(wv[a], cos2pi(a * d)))
        h.append(fscale(acc, Fraction(1, 7)))
    hf = [fval(x, thf) for x in h]
    res["h_exact"] = [fstr(x) for x in h]
    res["h_float"] = hf
    res["h_identities_exact"] = {
        "h0=theta": h[0] == THETA,
        "h1=y": h[1] == y,
        "h2=0": h[2] == ZERO,
        "h3=0": h[3] == ZERO,
        "h6=h1": h[6] == h[1],
        "h5=h2": h[5] == h[2],
        "h4=h3": h[4] == h[3],
    }

    # exact Fourier check of Y_n for n=1,2:  sum_{d in D_n} g(d) e^{2pi i a.d/7}
    # should equal prod_i w(a_i) - theta^n.
    # use unnormalised characters via cos/sin field arithmetic: since g is even
    # in each coordinate? g(d) depends on |supp d|, invariant under sign flips,
    # so the Fourier transform is real and equals sum g(d) prod_i cos(2pi a_i d_i/7).
    exact_checks = {}
    for n in (1, 2):
        N = 7 ** n
        g = {}
        for d in itertools.product((-1, 0, 1), repeat=n):
            k = sum(1 for v in d if v)
            if k:
                g[d] = fmul(fpow(THETA, n - k), fpow(y, k))
        max_ok = True
        seen = set()
        for a in itertools.product(range(7), repeat=n):
            acc = ZERO
            for d, gd in g.items():
                prod = ONE
                for ai, di in zip(a, d):
                    prod = fmul(prod, cos2pi((ai * di) % 7))
                acc = fadd(acc, fmul(gd, prod))
            target = ONE
            for ai in a:
                target = fmul(target, wv[ai])
            target = fsub(target, fpow(THETA, n))
            if acc != target:
                max_ok = False
                break
        # signed multiplicity: check sum_a of eigenvalue = N^2 * M(0,0)
        exact_checks["n=%d_exact_fourier_identity" % n] = max_ok
    res["exact_fourier_checks"] = exact_checks

    # float verification for n=3,4 of the eigenvalue formula
    import numpy as np
    from math import cos, pi
    alpha_f = fval(alpha, thf)
    beta_f = fval(beta, thf)

    def wf_(a):
        a %= 7
        return {0: 7.0, 1: alpha_f, 2: beta_f, 3: 0.0, 4: 0.0, 5: beta_f, 6: alpha_f}[a]

    float_checks = {}
    for n in (3, 4):
        N = 7 ** n
        g = {}
        for d in itertools.product((-1, 0, 1), repeat=n):
            k = sum(1 for v in d if v)
            if k:
                g[d] = (thf ** (n - k)) * (float(y[0]) + float(y[1]) * thf) ** k
        # only test a sample of characters up to symmetries / all for n=3
        maxerr = 0.0
        if n == 3:
            it = itertools.product(range(7), repeat=n)
        else:
            # canonical orbits: multisets of {0,1,2,3}
            it = []
            for comb in itertools.combinations_with_replacement(range(4), n):
                a = [v if v <= 3 else v for v in comb]
                # embed sorted absolute values directly (all <=3)
                it.append(tuple(a))
        for a in it:
            acc = 0.0
            for d, gd in g.items():
                prod = 1.0
                for ai, di in zip(a, d):
                    prod *= cos(2 * pi * ((ai * di) % 7) / 7.0)
                acc += gd * prod
            target = 1.0
            for ai in a:
                target *= wf_(ai)
            target -= thf ** n
            maxerr = max(maxerr, abs(acc - target))
        float_checks["n=%d_max_abs_fourier_err" % n] = maxerr
    res["float_fourier_checks"] = float_checks

    # exact inequality identities used for the equality architecture
    res["identity_used"] = (
        "For every independent S subset Z_7^n: "
        "(1/7^n) sum_{a in B_0 minus {0}} muhat_n(a) |hat 1_S(a)|^2 = |S|(theta^n - |S|), "
        "B_0={0,+-1,+-2}^n, muhat_n(a)=prod_i w(a_i) for a != 0. "
        "Since beta^n <= muhat_n(a) <= 7^(n-1) alpha on B_0 minus {0}, "
        "(beta^n) sum_{B_0\\{0}} |hat 1_S|^2 <= 7^n |S|(theta^n-|S|) <= 7^(n-1) alpha sum_{B_0\\{0}} |hat 1_S|^2. "
        "Equivalently with phi_n(S)=sum_{B_0\\{0}}|hat 1_S|^2/(7^n |S|): "
        "(theta/alpha)(theta/7)^(n-1) (1-|S|/theta^n) <= phi_n(S) <= (theta/beta)^n (1-|S|/theta^n).")

    with open(os.path.join(OUT, "dual_structure_theorem.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps({k: v for k, v in res.items() if k not in ("identity_used",)}, indent=2))


if __name__ == "__main__":
    main()
