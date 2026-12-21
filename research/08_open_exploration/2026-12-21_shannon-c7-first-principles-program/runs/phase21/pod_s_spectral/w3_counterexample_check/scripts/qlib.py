#!/usr/bin/env python3
"""Q_C0* evaluator/gradient/Hessian helpers on P3."""
import itertools, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import seq_lib as S
P = 7; N = 343; U = S.U1; TH = S.TH; m = TH ** (-3)
C0 = 0.4048817698891116
W = S.build_W(3); AEXP = S.build_Aexp(3); M2 = m * m
LOGS = math.log(1.0 / U)


def constraints3():
    pts = list(itertools.product(range(P), repeat=3))
    rows = [np.ones(N)]; seen = set()
    for xi in itertools.product([0, 1, 2, 5, 6], repeat=3):
        if all(z == 0 for z in xi): continue
        neg = tuple((-z) % P for z in xi)
        if xi in seen or neg in seen: continue
        seen.add(xi); seen.add(neg)
        ang = np.array([2 * math.pi * sum(xi[i] * x[i] for i in range(3)) / P for x in pts])
        rows.append(np.cos(ang)); rows.append(np.sin(ang))
    A = np.array(rows); b = np.r_[1.0, np.zeros(A.shape[0] - 1)]
    return A, b, pts


def Hvec(pts):
    H = np.zeros(N)
    for i, x in enumerate(pts):
        if (x[0] + 2 * x[1] + 3 * x[2]) % P == 0: H[i] = 1.0 / 49.0
    return H


def evaluate_q(p, c0=C0):
    r = S.evaluate(p, 3)
    return 1.0 - math.log(c0) - r['Cfull'] / c0 - r['target'], r


def grad_q(p, c0=C0):
    r = S.evaluate(p, 3)
    B = float(np.sum(p[:, None] * p[None, :] ** 2 * W ** 2))
    Sa = float(np.sum(p[:, None] * p[None, :] * W * AEXP))
    gradB = np.sum((p[None, :] ** 2) * W ** 2, axis=1) + 2 * p * np.sum(p[:, None] * W ** 2, axis=0)
    gradSa = 2 * np.sum(p[None, :] * W * AEXP, axis=1)
    gradQ = -(1 / c0) * gradB / M2 - LOGS / m * gradSa
    return gradQ, r
