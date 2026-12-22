"""dec_lib.py -- high-precision Decimal trie metrics for n15 D sets.

Adapted from Phase67/84 w5 audit_lib.py (Decimal pi/cos via Taylor, phi_dec,
sequential-prefix trie with exact weight-count masses). Self-contained.
"""
import math
from decimal import Decimal, getcontext
import numpy as np

U_FLOAT = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U_FLOAT = math.log(1.0 / U_FLOAT)


def _dec_pi(prec):
    old = getcontext().prec
    getcontext().prec = prec + 12

    def atan_inv(x):
        x = Decimal(x)
        x2 = x * x
        term = Decimal(1) / x
        total = term
        k = 1
        sign = -1
        eps = Decimal(10) ** (-(prec + 8))
        while True:
            term = term / x2
            k += 2
            add = term / k
            if abs(add) < eps:
                break
            total += sign * add
            sign = -sign
        return total

    pi = 16 * atan_inv(5) - 4 * atan_inv(239)
    getcontext().prec = old
    return pi


_DEC_CACHE = {}


def dec_constants(prec=80):
    if prec in _DEC_CACHE:
        return _DEC_CACHE[prec]
    old = getcontext().prec
    getcontext().prec = prec + 12
    pi = _dec_pi(prec + 12)
    x = pi / Decimal(7)
    x2 = x * x
    term = Decimal(1)
    total = Decimal(1)
    n = 0
    eps = Decimal(10) ** (-(prec + 8))
    while True:
        n += 1
        term = -term * x2 / Decimal((2 * n - 1) * (2 * n))
        total += term
        if abs(term) < eps:
            break
    cosv = total
    u = Decimal(1) / (2 * cosv)
    ln1u = (Decimal(1) / u).ln()
    getcontext().prec = old
    _DEC_CACHE[prec] = (pi, cosv, u, ln1u)
    return _DEC_CACHE[prec]


_PHI_DEC_CACHE = {}


def phi_dec(C):
    key = (str(C), getcontext().prec)
    hit = _PHI_DEC_CACHE.get(key)
    if hit is not None:
        return hit
    prec = getcontext().prec
    ln7 = Decimal(7).ln()
    if C <= Decimal(1) / 7:
        return ln7
    if C >= 1:
        return Decimal(0)
    best = None
    for m in range(2, 8):
        V = C - Decimal(1) / m
        if V < -Decimal(10) ** (-(prec - 4)):
            continue
        if V < 0:
            V = Decimal(0)
        for k in range(1, m):
            l = m - k
            bb = Decimal(1) / m + (V * l / (k * m)).sqrt()
            aa = Decimal(1) / m - (V * k / (l * m)).sqrt()
            if aa < -Decimal(10) ** (-(prec - 6)) or bb <= 0:
                continue
            if aa < 0:
                aa = Decimal(0)
            H = Decimal(0)
            if bb > 0:
                H -= k * bb * bb.ln()
            if aa > 0:
                H -= l * aa * aa.ln()
            if best is None or H < best:
                best = H
    if best is None:
        best = -C.ln()
    _PHI_DEC_CACHE[key] = best
    return best


def trie_decimal(D, prec=80):
    """High-precision Decimal trie metrics (R_phi, R2, R_J, R_full, ...)."""
    old = getcontext().prec
    getcontext().prec = prec
    try:
        pi, cosv, u, ln1u = dec_constants(prec)
        D = np.asarray(D, dtype=np.int8)
        N, n = D.shape
        wt = np.sum(D != 0, axis=1).astype(np.int64)
        maxw = int(wt.max()) if N else 0
        upow = [Decimal(1)]
        for _ in range(2 * maxw):
            upow.append(upow[-1] * u)
        wts = wt.tolist()
        # n15_lib D symbols are {0,1,6}; map to base-3 digits {0,1,2}
        rows = [bytes((2 if int(x) == 1 else (0 if int(x) == 6 else 1)) for x in D[i]) for i in range(N)]
        parent_mass = {0: sum((upow[w] for w in wts), Decimal(0))}
        Z = parent_mass[0]
        Ea_num = sum((upow[w] * w for w in wts), Decimal(0))
        Ea = Ea_num / Z
        target = Ea * ln1u
        EP = []
        EL = []
        EC = []
        EH = []
        pcodes = [0] * N
        for lev in range(n):
            child = {}
            for i in range(N):
                c = pcodes[i] * 3 + rows[i][lev]
                pcodes[i] = c
                child[c] = child.get(c, Decimal(0)) + upow[wts[i]]
            bypar = {}
            for c, m in child.items():
                bypar.setdefault(c // 3, []).append(m)
            ep = Decimal(0)
            el = Decimal(0)
            ec = Decimal(0)
            eh = Decimal(0)
            for par, ms in bypar.items():
                M = parent_mass[par]
                pi_ = M / Z
                s2 = sum((m * m for m in ms), Decimal(0))
                C = s2 / (M * M)
                if C < Decimal(1) / 7:
                    C = Decimal(1) / 7
                if C > 1:
                    C = Decimal(1)
                ph = phi_dec(C)
                ep += pi_ * ph
                el += pi_ * (-C.ln())
                ec += pi_ * C
                for m in ms:
                    r_ = m / M
                    eh -= pi_ * r_ * r_.ln()
            EP.append(ep)
            EL.append(el)
            EC.append(ec)
            EH.append(eh)
            parent_mass = child
        EPsum = sum(EP, Decimal(0))
        ELsum = sum(EL, Decimal(0))
        Rphi = EPsum - target
        R2 = ELsum - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        cnum = sum((upow[2 * w] for w in wts), Decimal(0))
        Cfull = cnum / (Z * Z)
        Rfull = -Cfull.ln() - target
        H = -sum(((upow[w] / Z) * ((upow[w] / Z).ln()) for w in wts), Decimal(0))
        out = {
            'prec': prec,
            'theta': Decimal(7) * cosv / (Decimal(1) + cosv),
            'D_size': N, 'n': n,
            'Z': Z, 'Ea': Ea, 'target': target, 'H': H,
            'C_full': Cfull, 'R_phi': Rphi, 'R2': R2, 'R_J': RJ,
            'R_full': Rfull, 'HminusL': H - target, 'lnZ': Z.ln(),
        }
        return out
    finally:
        getcontext().prec = old


def dec_to_str(d):
    return format(d, 'f')
