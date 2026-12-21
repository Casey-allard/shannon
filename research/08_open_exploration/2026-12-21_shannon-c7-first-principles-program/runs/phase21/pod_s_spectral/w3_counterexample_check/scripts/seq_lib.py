#!/usr/bin/env python3
"""Core sequential R_phi / R_2 evaluator for p in P_n (n<=3) at u1."""
import itertools
import math
import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)


def entropy(d):
    d = np.asarray(d, float); d = d[d > 0]
    return float(-np.sum(d * np.log(d)))


def phi7(C):
    """Minimum Shannon entropy of 7-symbol distribution with collision C."""
    C = min(1.0, max(1.0 / 7.0, float(C)))
    best = float("inf")
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-12:
            best = min(best, math.log(m))
        if m == 1:
            continue
        for k in range(1, m):
            p = k / m
            var = C / m - 1.0 / (m * m)
            if var < -1e-14:
                continue
            var = max(0.0, var)
            d = math.sqrt(var / (p * (1.0 - p)))
            b = 1.0 / m + (1.0 - p) * d
            a = 1.0 / m - p * d
            if a < -1e-12 or b < -1e-12:
                continue
            a = max(a, 0.0); b = max(b, 0.0)
            H = -(k * b * math.log(b) if b > 0 else 0.0)
            if a > 0:
                H += -((m - k) * a * math.log(a))
            best = min(best, H)
    return best


def build_W(n, s=U1):
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = s
        M[i, (i - 1) % 7] = s
    W = np.array([[1.0]])
    for _ in range(n):
        W = np.kron(W, M)
    return W


def build_Aexp(n):
    # exponent a(x,y)=#coordinates adjacent (not equal)
    W1 = np.zeros((7, 7), dtype=int)
    for i in range(7):
        W1[i, (i + 1) % 7] = 1
        W1[i, (i - 1) % 7] = 1
    A = np.zeros((1, 1), dtype=int)
    for _ in range(n):
        oldn = A.shape[0]
        A = np.kron(A, np.ones((7, 7), dtype=int)) + np.kron(np.ones((oldn, oldn), dtype=int), W1)
    return A


def evaluate(p, n, s=U1, W=None, Aexp=None):
    p = np.asarray(p, float)
    N = 7 ** n
    if W is None:
        W = build_W(n, s)
    if Aexp is None:
        Aexp = build_Aexp(n)
    m = float(p @ W @ p)
    q = (p[:, None] * p[None, :] * W) / m
    Eqa = float(np.sum(q * Aexp))
    target = Eqa * math.log(1.0 / s)
    Ephi_levels = np.zeros(n); Elog_levels = np.zeros(n)
    EH_levels = np.zeros(n); EC_levels = np.zeros(n)
    Cfull = 0.0
    for x in range(N):
        px = p[x]
        if px <= 1e-16:
            continue
        # K_x(y)=p_y W_xy/m for y with p_y>0 and W>0
        ys = np.nonzero((p > 1e-16) & (W[x] > 0))[0]
        if len(ys) == 0:
            continue
        w = p[ys] * W[x, ys] / m
        Cfull += float(px) * float(np.sum(w * w))
        # ensure sum1
        # group sequential prefixes encoded as base7 ints
        for i in range(n):
            groups = {}
            for y, ww in zip(ys, w):
                # y index digits: decode prefix and symbol
                # index encoding standard base7: idx = sum digit_j*7^{n-1-j}
                prefix = y // (7 ** (n - i))
                sym = (y // (7 ** (n - 1 - i))) % 7
                if prefix not in groups:
                    groups[prefix] = np.zeros(7)
                groups[prefix][sym] += ww
            ephi = 0.0; elog = 0.0; eh = 0.0; ec = 0.0
            for P, vec in groups.items():
                tot = vec.sum()
                if tot <= 1e-16:
                    continue
                probs = vec / tot
                C = float(np.sum(probs * probs))
                ephi += tot * phi7(C)
                elog += tot * (-math.log(C))
                eh += tot * entropy(probs)
                ec += tot * C
            Ephi_levels[i] += px * ephi
            Elog_levels[i] += px * elog
            EH_levels[i] += px * eh
            EC_levels[i] += px * ec
    Ephi = float(Ephi_levels.sum()); Elog = float(Elog_levels.sum()); EH = float(EH_levels.sum())
    RJ = float(-np.sum(np.log(np.maximum(EC_levels, 1e-300))) - target)
    Rfull = float(-math.log(max(Cfull, 1e-300)) - target)
    return dict(m=m, theoretical_m=TH ** (-n), Eq_a=Eqa, target=target,
                Ephi=Ephi, Rphi=Ephi - target, R2=Elog - target,
                RJ=RJ, Rfull=Rfull, Cfull=Cfull,
                EH=EH, entropy_gap=EH - target,
                Ephi_levels=[float(x) for x in Ephi_levels],
                Elog_levels=[float(x) for x in Elog_levels],
                EH_levels=[float(x) for x in EH_levels],
                EC_levels=[float(x) for x in EC_levels])
