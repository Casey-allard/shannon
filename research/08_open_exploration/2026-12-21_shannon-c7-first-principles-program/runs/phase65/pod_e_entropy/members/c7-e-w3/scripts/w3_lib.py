#!/usr/bin/env python3
"""c7-e-w3 Phase 65 independent helper library (own code, no imports from w1/w2/w5).

Contents
  * GF(7) linear algebra (rank/RREF/nullspace)
  * D = K^perp cap {0,+-1}^n enumeration by meet-in-the-middle
  * double-precision sequential trie metrics (R2, Rphi, RJ, Rfull, HminusL, ...)
  * high-precision Decimal versions of the same quantities (u algebraic root)
  * two-level phi(C) evaluator (float vectorised + Decimal)
"""
import itertools
import math
from decimal import Decimal, getcontext

import numpy as np

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)


# ----------------------------------------------------------------------------
# GF(7)
# ----------------------------------------------------------------------------
def inv7(x):
    x %= P
    assert x
    return pow(x, 5, P)


def rref_gf7(rows, ncols):
    A = [[int(v) % P for v in r] for r in rows]
    A = [r for r in A if any(r)]
    piv = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(A)) if A[i][c] % P), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        iv = inv7(A[r][c])
        A[r] = [(v * iv) % P for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % P:
                f = A[i][c] % P
                A[i] = [(A[i][j] - f * A[r][j]) % P for j in range(ncols)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def rank_gf7(rows, ncols):
    return len(rref_gf7(rows, ncols)[1])


def nullspace_from_rref(R, piv, ncols):
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        x = [0] * ncols
        x[f] = 1
        for i, pc in enumerate(piv):
            x[pc] = (-R[i][f]) % P
        basis.append(x)
    return basis, free


def nullspace_gf7(rows, ncols):
    R, piv = rref_gf7(rows, ncols)
    basis, free = nullspace_from_rref(R, piv, ncols)
    return basis, R, piv, free


def rowspace_basis(rows, ncols):
    R, piv = rref_gf7(rows, ncols)
    return R, piv


# ----------------------------------------------------------------------------
# D enumeration by meet-in-the-middle
# ----------------------------------------------------------------------------
def mitm_D(K):
    """Return int64 array D of all d in {0,+-1}^n with K d = 0 (mod 7)."""
    K = np.array(K, dtype=np.int64) % P
    d, n = K.shape
    n1 = n // 2
    n2 = n - n1
    left = np.array(list(itertools.product((0, 1, -1), repeat=n1)), dtype=np.int64)
    right = np.array(list(itertools.product((0, 1, -1), repeat=n2)), dtype=np.int64)
    Lm = np.where(left == -1, 6, left) % P
    Rm = np.where(right == -1, 6, right) % P
    Ls = (Lm @ K[:, :n1].T) % P
    Rs = (Rm @ K[:, n1:].T) % P
    pw = np.array([P ** (d - 1 - i) for i in range(d)], dtype=np.int64)
    Lkey = Ls @ pw
    Rkey = Rs @ pw
    Nkey = ((-Rs) % P) @ pw
    buckets = {}
    for j, key in enumerate(Rkey.tolist()):
        buckets.setdefault(key, []).append(j)
    rows = []
    for i in range(len(Ls)):
        # key of left target is (-Ls) mod 7 componentwise, not integer negation
        tgt = int(((-Ls[i]) % P) @ pw)
        for j in buckets.get(tgt, []):
            rows.append(np.concatenate([left[i], right[j]]))
    if not rows:
        return np.zeros((0, n), dtype=np.int64)
    return np.array(rows, dtype=np.int64)


# ----------------------------------------------------------------------------
# float phi(C) (vectorised two-valued extremiser)
# ----------------------------------------------------------------------------
def phi_vec(C, ln=math.log, sqrt=math.sqrt):
    """phi(C) = min Shannon entropy over distributions on 7 symbols with
    sum r_j^2 = C.  Two-valued extremiser: m-k atoms at a, k atoms at b.
    Vectorised over numpy array C; returns float ndarray."""
    C = np.asarray(C, dtype=float)
    shape = C.shape
    Cf = C.reshape(-1)
    best = np.full(Cf.shape, np.inf)
    # all-equal supports m=1..7: C=1/m -> ln m
    for m in range(1, 8):
        hit = np.abs(Cf - 1.0 / m) < 1e-14
        best = np.where(hit, np.minimum(best, math.log(m) if m > 1 else 0.0), best)
    for m in range(2, 8):
        for k in range(1, m):
            l = m - k
            val = m * Cf - 1.0
            ok = val >= -1e-14
            vals = np.where(ok, np.maximum(val, 0.0), 0.0)
            dd = np.sqrt(vals / (k * l))
            a = (1.0 - k * dd) / m
            b = a + dd
            good = ok & (a >= -1e-13) & (b > 0)
            aa = np.where(a < 0, 0.0, a)
            bb = np.where(good, b, 1.0)
            H = np.zeros_like(Cf)
            with np.errstate(divide="ignore", invalid="ignore"):
                H = -k * bb * np.log(bb) - l * np.where(aa > 0, aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            best = np.where(good, np.minimum(best, H), best)
    best = np.where(Cf >= 1.0 - 1e-15, 0.0, best)
    best = np.where(Cf <= 1.0 / 7.0 + 1e-15, math.log(7), best)
    return best.reshape(shape)


# ----------------------------------------------------------------------------
# float trie metrics (independent direct implementation)
# ----------------------------------------------------------------------------
def trie_metrics(D, order=None, phi_fn=None, u=U1, ln1u=LN1U):
    """Exact sequential trie metrics from the box-dual multiset D.

    p(d) = u^{wt(d)}/Z on D, prefix trie in coordinate order `order`.
    Returns dict of doubles.
    """
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    wt = np.sum(D != 0, axis=1).astype(float)
    logu = math.log(u)
    w = np.exp(wt * logu)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt))
    target = Ea * ln1u
    # digits mapped -1,0,1 -> 0,1,2
    dig = (D[:, order] + 1).astype(np.int64)
    pref = np.zeros(m, dtype=np.int64)
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
    EH = np.zeros(n)
    phi_fn = phi_fn or (lambda C: phi_vec(C))
    for i in range(n):
        pair = pref * 3 + dig[:, i]
        uniq, inv = np.unique(pair, return_inverse=True)
        mass = np.bincount(inv, weights=p)
        parent_codes, pinv = np.unique(uniq // 3, return_inverse=True)
        pmass = np.bincount(pinv, weights=mass)
        C = np.bincount(pinv, weights=(mass / pmass[pinv]) ** 2)
        # expectations over parents
        EC[i] = float(pmass @ C)
        EL[i] = float(pmass @ (-np.log(C)))
        EP[i] = float(pmass @ np.asarray(phi_fn(C), dtype=float))
        # conditional entropy H(digit | parent) = -sum mass_child log(mass_child/pmass)
        EH[i] = float(-(mass * np.log(mass / pmass[pinv])).sum())
        pref = pair
    Cfull = float(np.dot(p, p))
    return {
        "D_size": int(m), "n": int(n), "order": [int(x) for x in order],
        "Z": Z, "Ea": Ea, "target": target, "C_full": Cfull,
        "EC": EC.tolist(), "EL_levels": EL.tolist(), "Ephi_levels": EP.tolist(),
        "EH_levels": EH.tolist(),
        "R2": float(EL.sum() - target),
        "R_phi": float(EP.sum() - target),
        "R_J": float(-np.log(EC).sum() - target),
        "R_full": float(-math.log(Cfull) - target),
        "HminusL": float(EH.sum() - target),
    }


# ----------------------------------------------------------------------------
# Decimal high precision
# ----------------------------------------------------------------------------
def dec_u(prec=70):
    getcontext().prec = prec
    x = Decimal("0.5549581320873712")
    for _ in range(60):
        f = x * x * x - 2 * x * x - x + 1
        fp = 3 * x * x - 4 * x - 1
        nx = x - f / fp
        if nx == x:
            break
        x = nx
    return +x


def _dec_atan(x, prec):
    """Decimal arctan via Taylor series (|x| small)."""
    getcontext().prec = prec
    x = Decimal(x)
    term = x
    total = x
    k = 1
    eps = Decimal(10) ** (-(prec + 2))
    x2 = x * x
    while True:
        term = -term * x2
        add = term / (2 * k + 1)
        if abs(add) < eps:
            break
        total += add
        k += 1
    return total


def _dec_pi(prec=80):
    getcontext().prec = prec
    pi = 16 * _dec_atan(Decimal(1) / 5, prec) - 4 * _dec_atan(Decimal(1) / 239, prec)
    return +pi


def _dec_cos(x, prec=80):
    getcontext().prec = prec
    x = Decimal(x)
    term = Decimal(1)
    total = Decimal(1)
    k = 1
    eps = Decimal(10) ** (-(prec + 2))
    x2 = x * x
    while True:
        term = -term * x2 / ((2 * k - 1) * (2 * k))
        if abs(term) < eps:
            break
        total += term
        k += 1
    return +total


def dec_u_trig(prec=80):
    """u = 1/(2 cos(pi/7)) computed from a Decimal pi and cos series."""
    getcontext().prec = prec
    pi = _dec_pi(prec)
    c = _dec_cos(pi / 7, prec)
    return +(Decimal(1) / (2 * c))


def phi_dec(C):
    """High precision phi(C), C Decimal in [1/7,1]."""
    getcontext().prec = max(getcontext().prec, 70)
    if C >= 1:
        return Decimal(0)
    ln7 = Decimal(7).ln()
    if C <= Decimal(1) / 7:
        return ln7
    best = None
    for m in range(1, 8):
        if abs(C - Decimal(1) / m) < Decimal("1e-55"):
            H = Decimal(m).ln() if m > 1 else Decimal(0)
            if best is None or H < best:
                best = H
    for m in range(2, 8):
        for k in range(1, m):
            l = m - k
            val = m * C - 1
            if val < 0:
                continue
            dd = (val / (k * l)).sqrt()
            a = (Decimal(1) - k * dd) / m
            b = a + dd
            if a < 0 or b <= 0:
                continue
            H = Decimal(0)
            if b > 0:
                H -= k * b * b.ln()
            if a > 0:
                H -= l * a * a.ln()
            if best is None or H < best:
                best = H
    if best is None:
        raise ValueError("phi_dec failed for C=%r" % (C,))
    return best


def trie_metrics_dec(D, order=None, prec=70, u_dec=None):
    """High precision version of trie_metrics; returns Decimal-valued dict
    (plus float conversion for convenience)."""
    getcontext().prec = prec
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    if order is None:
        order = np.arange(n)
    order = np.asarray(order, dtype=np.int64)
    u = u_dec if u_dec is not None else dec_u(prec)
    ln1u = -(u.ln())
    wt = np.sum(D != 0, axis=1).astype(int)
    # weight -> u^w table
    upow = [Decimal(1)]
    for _ in range(n + 1):
        upow.append(upow[-1] * u)
    w = [upow[int(t)] for t in wt.tolist()]
    Z = sum(w, Decimal(0))
    p = [x / Z for x in w]
    Ea = sum((Decimal(int(t)) * pi for pi, t in zip(p, wt.tolist())), Decimal(0))
    target = Ea * ln1u
    dig = (D[:, order] + 1).tolist()
    # prefix dictionary: tuple prefix -> mass
    prefmass = {(): Z}  # joint masses; root mass = Z
    EC = []
    EL = []
    EP = []
    EH = []
    C_by_level = []
    for i in range(n):
        par_mass = {}
        joint = {}
        for r in range(m):
            key = tuple(dig[r][:i])
            keyc = key + (dig[r][i],)
            joint[keyc] = joint.get(keyc, Decimal(0)) + p[r]
            par_mass[key] = par_mass.get(key, Decimal(0)) + p[r]
        ec = Decimal(0)
        el = Decimal(0)
        ep = Decimal(0)
        eh = Decimal(0)
        cvals = []
        # group joints by parent
        bypar = {}
        for keyc, val in joint.items():
            bypar.setdefault(keyc[:-1], []).append(val)
        for key, vals in bypar.items():
            pm = par_mass[key]
            C = sum(((v / pm) ** 2 for v in vals), Decimal(0))
            cvals.append(C)
            ec += pm * C
            el += pm * (-C.ln())
            ep += pm * phi_dec(C)
            for v in vals:
                q = v / pm
                eh -= v * q.ln()
        EC.append(ec)
        EL.append(el)
        EP.append(ep)
        EH.append(eh)
        C_by_level.append(cvals)
    Cfull = sum((pi * pi for pi in p), Decimal(0))
    R2 = sum(EL, Decimal(0)) - target
    Rphi = sum(EP, Decimal(0)) - target
    RJ = -sum((x.ln() for x in EC), Decimal(0)) - target
    Rfull = -Cfull.ln() - target
    HL = sum(EH, Decimal(0)) - target
    return {
        "D_size": int(m), "n": int(n), "order": [int(x) for x in order],
        "Z": Z, "Ea": Ea, "target": target, "C_full": Cfull,
        "EC": EC, "EL_levels": EL, "Ephi_levels": EP, "EH_levels": EH,
        "C_values_by_level": C_by_level,
        "R2": R2, "R_phi": Rphi, "R_J": RJ, "R_full": Rfull, "HminusL": HL,
    }


def D_of_product(K1_list, L_list):
    """Build K15_0 = blockdiag(K12, L) padded."""
    return [list(r) + [0] * len(L_list) for r in K1_list] + [[0] * len(K1_list[0]) + list(L_list)]


# ----------------------------------------------------------------------------
# fast float trie evaluator (for order search)
# ----------------------------------------------------------------------------
_LOG7 = math.log(7.0)


def _phi_scalar(C):
    """Scalar two-valued phi(C); same minimisation as phi_vec, faster for
    small batches inside the order evaluator."""
    if C >= 1.0:
        return 0.0
    if C <= 1.0 / 7.0:
        return _LOG7
    best = float("inf")
    for m in range(2, 8):
        val = m * C - 1.0
        if val < -1e-13:
            continue
        if val < 0.0:
            val = 0.0
        for k in range(1, m):
            l = m - k
            d = math.sqrt(val / (k * l))
            a = (1.0 - k * d) / m
            if a < -1e-12:
                continue
            b = a + d
            if b <= 0.0:
                continue
            H = -k * b * math.log(b)
            if a > 1e-300:
                H -= l * a * math.log(a)
            if H < best:
                best = H
    return best


def make_order_evaluator(D, u=U1, ln1u=LN1U):
    """Return f(order) -> dict(R2,R_phi,R_J,R_full,HminusL,EC) using a
    group-splitting direct evaluation (no numpy unique inside the loop)."""
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    wt = np.sum(D != 0, axis=1)
    w = np.exp(wt.astype(float) * math.log(u))
    Z = float(w.sum())
    p = (w / Z).tolist()
    cols = [(D[:, j] + 1).tolist() for j in range(n)]
    Ea = float(np.dot(np.asarray(p), wt.astype(float)))
    target = Ea * ln1u
    Cfull = float(np.dot(np.asarray(p), np.asarray(p)))

    def ev(order):
        groups = [(list(range(m)), 1.0)]
        EC = []
        ELt = 0.0
        EPt = 0.0
        EHt = 0.0
        for j in order:
            col = cols[j]
            newgroups = []
            Cs = []
            pms = []
            ec = 0.0
            el = 0.0
            eh = 0.0
            for idxs, pm in groups:
                b0 = []
                b1 = []
                b2 = []
                for r in idxs:
                    c = col[r]
                    if c == 0:
                        b0.append(r)
                    elif c == 1:
                        b1.append(r)
                    else:
                        b2.append(r)
                m0 = 0.0
                for r in b0:
                    m0 += p[r]
                m1 = 0.0
                for r in b1:
                    m1 += p[r]
                m2 = 0.0
                for r in b2:
                    m2 += p[r]
                C = 0.0
                for mm in (m0, m1, m2):
                    if mm > 0.0:
                        q = mm / pm
                        C += q * q
                        eh -= mm * math.log(q)
                ec += pm * C
                el += pm * (-math.log(C))
                Cs.append(C)
                pms.append(pm)
                if m0 > 0.0:
                    newgroups.append((b0, m0))
                if m1 > 0.0:
                    newgroups.append((b1, m1))
                if m2 > 0.0:
                    newgroups.append((b2, m2))
            ep = 0.0
            for pm, cv in zip(pms, Cs):
                ep += pm * _phi_scalar(cv)
            EC.append(ec)
            ELt += el
            EPt += ep
            EHt += eh
            groups = newgroups
        ecarr = np.asarray(EC)
        return {
            "R2": ELt - target, "R_phi": EPt - target,
            "R_J": float(-np.log(ecarr).sum()) - target,
            "R_full": -math.log(Cfull) - target,
            "HminusL": EHt - target, "EC": EC,
            "Z": Z, "Ea": Ea, "target": target, "C_full": Cfull,
        }

    return ev
