"""Shared fresh helpers for the c7-e-w2 Phase-1 verification scripts."""
import itertools, math
from fractions import Fraction as F
from decimal import Decimal, getcontext
import numpy as np

getcontext().prec = 70

def dln_frac(q):
    q = F(q)
    return Decimal(q.numerator).ln() - Decimal(q.denominator).ln()

def words(n):
    return [tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n)) for idx in range(7 ** n)]

def neighbors(n):
    N = 7 ** n
    ws = words(n); idx_of = {w: i for i, w in enumerate(ws)}
    nbr = []
    for x in ws:
        row = []
        for ds in itertools.product((-1, 0, 1), repeat=n):
            y = tuple((x[t] + ds[t]) % 7 for t in range(n))
            a = sum(1 for d in ds if d != 0)
            row.append((idx_of[y], a))
        nbr.append(row)
    return ws, idx_of, nbr

def solve_linear(A, b):
    k = len(A); M = [list(A[i]) + [b[i]] for i in range(k)]
    for col in range(k):
        piv = None
        for r in range(col, k):
            if M[r][col] != 0: piv = r; break
        if piv is None: return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(k):
            if r != col and M[r][col] != 0:
                fac = M[r][col]; Mr = M[r]; Mc = M[col]
                for c in range(col, k + 1): Mr[c] -= fac * Mc[c]
    return [M[i][k] for i in range(k)]

def kkt_solve(n, s, support, nbr, check_off=True):
    k = len(support); pos = {x: t for t, x in enumerate(support)}
    A = [[F(0)] * (k + 1) for _ in range(k + 1)]; b = [F(0)] * (k + 1)
    for r, x in enumerate(support):
        for y, a in nbr[x]:
            if y in pos: A[r][pos[y]] += s ** a
        A[r][k] = F(-1)
    for c in range(k): A[k][c] = F(1)
    b[k] = F(1)
    sol = solve_linear(A, b)
    if sol is None: return None
    pvals = sol[:k]; m = sol[k]
    if any(v <= 0 for v in pvals): return None
    pmap = {support[t]: pvals[t] for t in range(k)}
    on_res = F(0); off_min = None
    if check_off:
        for x in range(len(nbr)):
            val = F(0)
            for y, a in nbr[x]:
                if y in pmap: val += (s ** a) * pmap[y]
            if x in pmap:
                on_res = max(on_res, abs(val - m))
            else:
                sl = val - m
                off_min = sl if off_min is None or sl < off_min else off_min
    return {"p": pmap, "m": m, "on_support_max_residual": on_res,
            "min_off_support_slack": off_min}

def stats(n, s, p, nbr, do_second_order=False):
    N = len(nbr); s = F(s); supp = sorted(p); sm = {x: p[x] for x in supp}
    m = sum(p[x] * p[y] * (s ** a) for x in supp for y, a in nbr[x] if y in sm)
    E = sum(p[x] * p[y] * (s ** a) * a for x in supp for y, a in nbr[x] if y in sm) / m
    E2 = sum(p[x] * p[y] * (s ** a) * a * a for x in supp for y, a in nbr[x] if y in sm) / m
    VarA = E2 - E * E
    h = {x: sum(p[y] * (s ** a) * a for y, a in nbr[x] if y in sm) / m for x in supp}
    Vh = sum(p[x] * (h[x] - E) ** 2 for x in supp)
    Vr = sum(p[x] * p[y] * (s ** a) * (a - h[x] - h[y] + E) ** 2
             for x in supp for y, a in nbr[x] if y in sm) / m
    C1 = 2 * Vh + E - Vr; Theta = 2 * Vh - (VarA - E)
    Hp = -sum((Decimal(v.numerator) / Decimal(v.denominator)) * dln_frac(v) for v in p.values())
    lnm = dln_frac(m); Delta = (Hp + lnm) / Decimal(n)
    Lam = Decimal(E.numerator) / Decimal(E.denominator) / Decimal(n)
    I = Decimal(n) * Lam * dln_frac(s) - lnm
    qsum = F(0); Hq = Decimal(0)
    for x in supp:
        for y, a in nbr[x]:
            if y in sm:
                q = p[x] * p[y] * (s ** a) / m; qsum += q
                Hq -= (Decimal(q.numerator) / Decimal(q.denominator)) * dln_frac(q)
    ratio_trmi = (Decimal(n) * Delta) / I; ratio_eoh = Delta / Lam.sqrt()
    out = {"n": n, "s": str(s), "support_size": len(supp), "m": str(m), "m_float": float(m),
           "E": str(E), "Lambda_float": float(Lam), "Delta_float": float(Delta),
           "H_float": float(Hp), "I_float": float(I), "qsum_is_one": qsum == 1,
           "I_identity_abs_diff": float(abs(I - (2 * Hp - Hq))),
           "TRMI_ratio_Delta_over_I_over_n": float(ratio_trmi),
           "TRMI_margin_ratio_minus_1_8": float(ratio_trmi - Decimal(1) / Decimal(8)),
           "TRMI_holds": bool(ratio_trmi >= Decimal(1) / Decimal(8)),
           "EOH_ratio_Delta_over_sqrtLambda": float(ratio_eoh),
           "EOH_margin_ratio_minus_9_20": float(ratio_eoh - Decimal(9) / Decimal(20)),
           "EOH_holds": bool(ratio_eoh >= Decimal(9) / Decimal(20)),
           "C1": str(C1), "C1_float": float(C1), "Theta_float": float(Theta),
           "Vh_float": float(Vh), "VarA_float": float(VarA), "Vr_float": float(Vr)}
    if do_second_order:
        k = len(supp); S = supp
        Wss = np.zeros((k, k))
        for i, x in enumerate(S):
            for y, a in nbr[x]:
                if y in sm: Wss[i, S.index(y)] = float(s ** a)
        B = np.zeros((k, k - 1))
        for j in range(k - 1):
            B[:j + 1, j] = 1.0 / math.sqrt((j + 1) * (j + 2))
            B[j + 1, j] = -(j + 1) / math.sqrt((j + 1) * (j + 2))
        out.update({"lam_min_W_tangent": float(np.linalg.eigvalsh(B.T @ Wss @ B).min())})
    return out
