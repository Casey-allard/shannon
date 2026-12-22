"""High-precision (Decimal) sequential-trie evaluator, Phase68 w2.

Independent of the float lib (lib_eval_w2.py); uses the same definitions.
  u = 1/(2 cos(pi/7)); cos(pi/7) is refined by Newton on 8x^3-4x^2-4x+1=0.
  D(K) = {d in {-1,0,1}^n : d K^T = 0 mod 7}, weight u^{wt(d)}.
  Sequential stats in coordinate order 0..n-1.
"""
import decimal
import math
from decimal import Decimal

DEC_PREC = 70


def decimal_phi(C):
    """Two-valued extremizer for min H(p) over 7-letter p with sum p_i^2 = C."""
    LN7 = Decimal(7).ln()
    if C <= Decimal(1) / Decimal(7) + Decimal('1e-60'):
        return LN7
    if C >= Decimal(1) - Decimal('1e-60'):
        return Decimal(0)
    best = None
    for m in range(1, 8):
        dm = Decimal(m)
        for k in range(1, m):
            l = m - k
            v = dm * C - 1
            if v < Decimal('-1e-55'):
                continue
            if v < 0:
                v = Decimal(0)
            d = (v / Decimal(k * l)).sqrt()
            a = (Decimal(1) - Decimal(k) * d) / dm
            b = a + d
            if a < Decimal('-1e-55') or b > Decimal(1) + Decimal('1e-55'):
                continue
            if a < 0:
                a = Decimal(0)
            if b > 1:
                b = Decimal(1)
            h = Decimal(0)
            if b > 0:
                h -= Decimal(k) * b * b.ln()
            if a > 0:
                h -= Decimal(l) * a * a.ln()
            if best is None or h < best:
                best = h
    if best is None:
        best = -C.ln() if C > 0 else Decimal(0)
    return best


def decimal_stats(D, n, prec=DEC_PREC, with_levels=True):
    """Exact (prec-digit Decimal) sequential trie from signed D list [(tuple,weight)]."""
    decimal.getcontext().prec = prec
    # cos(pi/7): root of 8x^3 - 4x^2 - 4x + 1 = 0 near 0.9009688679024191
    x = Decimal(str(math.cos(math.pi / 7.0)))
    for _ in range(20):
        f = 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1
        fp = 24 * x ** 2 - 8 * x - 4
        x = x - f / fp
    u = Decimal(1) / (2 * x)
    ln1u = -u.ln()
    leaves = [(tuple(int(v) for v in d), sum(1 for v in d if v != 0)) for d, w in D]
    upows = [Decimal(1)]
    for _ in range(n):
        upows.append(upows[-1] * u)
    ws = [upows[wt] for _, wt in leaves]
    Z = sum(ws)
    Ea = sum(ws[j] * Decimal(leaves[j][1]) for j in range(len(leaves))) / Z
    target = Ea * ln1u
    Cfull = sum((ws[j] / Z) ** 2 for j in range(len(leaves)))
    Ephi = [Decimal(0)] * n
    Eneg = [Decimal(0)] * n
    EC = [Decimal(0)] * n
    EH = [Decimal(0)] * n

    def rec(idxs, depth, den, prob):
        if depth >= n:
            return
        groups = {}
        gweights = {}
        for j in idxs:
            key = leaves[j][0][depth]
            groups.setdefault(key, []).append(j)
            gweights[key] = gweights.get(key, Decimal(0)) + ws[j]
        C = Decimal(0)
        H = Decimal(0)
        for key, w in gweights.items():
            p = w / den
            C += p * p
            if p > 0:
                H -= p * p.ln()
        EC[depth] += prob * C
        EH[depth] += prob * H
        Eneg[depth] += prob * (-C.ln())
        Ephi[depth] += prob * decimal_phi(C)
        if depth < n - 1:
            for key, ids in groups.items():
                w = gweights[key]
                rec(ids, depth + 1, w, prob * (w / den))

    rec(list(range(len(leaves))), 0, Z, Decimal(1))
    out = {
        'prec': prec,
        'D_size': len(leaves),
        'n': n,
        'u': str(u)[:80],
        'Z': str(Z)[:80],
        'E_a': str(Ea)[:80],
        'target': str(target)[:80],
        'C_full': str(Cfull)[:80],
        'R_phi_dec': str(sum(Ephi) - target)[:80],
        'R_phi_float': float(sum(Ephi) - target),
        'R2_dec': str(sum(Eneg) - target)[:80],
        'R2_float': float(sum(Eneg) - target),
        'R_J_dec': str(-sum(c.ln() for c in EC) - target)[:80],
        'R_J_float': float(-sum(c.ln() for c in EC) - target),
        'R_full_dec': str(-Cfull.ln() - target)[:80],
        'R_full_float': float(-Cfull.ln() - target),
        'HminusL_dec': str(sum(EH) - target)[:80],
        'HminusL_float': float(sum(EH) - target),
    }
    if with_levels:
        out['EC_dec'] = [str(c)[:50] for c in EC]
        out['Ephi_dec'] = [str(e)[:50] for e in Ephi]
        out['Eneg_dec'] = [str(e)[:50] for e in Eneg]
        out['EH_dec'] = [str(e)[:50] for e in EH]
    return out
