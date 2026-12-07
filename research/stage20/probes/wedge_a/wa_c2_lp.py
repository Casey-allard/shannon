"""Wedge A Cycle 2 (A-C2.1): Case-III LP engine for alpha(C_7^4) <= 111 with EXACT RATIONAL dual
certificates.

LP (relaxation of Case III with slices <= 16; Case III <=> some solution of value >= 112):
  max sum x,  0 <= x <= 1, plus
  * 2,401 box cliques   {a..a+1}^4                 <= 1
  * 1,372 tubes (3 box coords, 1 free coord)       <= 3   (= alpha(C_7))
  *   294 slabs (2 box coords, 2 free coords)      <= 10  (= alpha(C_7^2))
  *    28 bands (1 box coord, 3 free)              <= 32  (Case III: no 33-band)
  *    28 slices                                    <= 16
  * fixed values (F_k branching): x_v = 1 on a given set, x_v = 0 on another.
Dual certificate: y >= 0 on rows, z >= 0 on upper bounds of free vars with A_free^T y + z >= 1;
bound = sum_r y_r (b_r - A_r,fixed x_fixed) + sum z.  Rationalised and re-verified in Fractions.
"""
import itertools, json, os, sys, time
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

N7 = 7


def vid(p):
    return ((p[0] * 7 + p[1]) * 7 + p[2]) * 7 + p[3]


def build_rows(band=32, slice_cap=16):
    rows, rhs, kinds = [], [], []
    for a in itertools.product(range(7), repeat=4):
        rows.append([vid([(a[i] + e[i]) % 7 for i in range(4)]) for e in itertools.product((0, 1), repeat=4)])
        rhs.append(1); kinds.append('box')
    for free in range(4):
        fx = [i for i in range(4) if i != free]
        for a in itertools.product(range(7), repeat=3):
            r = []
            for e in itertools.product((0, 1), repeat=3):
                for f in range(7):
                    p = [0] * 4
                    for j, i in enumerate(fx):
                        p[i] = (a[j] + e[j]) % 7
                    p[free] = f
                    r.append(vid(p))
            rows.append(r); rhs.append(3); kinds.append('tube')
    for bx in itertools.combinations(range(4), 2):
        fr = [i for i in range(4) if i not in bx]
        for a in itertools.product(range(7), repeat=2):
            r = []
            for e in itertools.product((0, 1), repeat=2):
                for f in itertools.product(range(7), repeat=2):
                    p = [0] * 4
                    p[bx[0]] = (a[0] + e[0]) % 7; p[bx[1]] = (a[1] + e[1]) % 7
                    p[fr[0]] = f[0]; p[fr[1]] = f[1]
                    r.append(vid(p))
            rows.append(r); rhs.append(10); kinds.append('slab')
    allv = list(itertools.product(range(7), repeat=4))
    for ax in range(4):
        for t in range(7):
            rows.append([vid(p) for p in allv if p[ax] in (t, (t + 1) % 7)]); rhs.append(band); kinds.append('band')
            rows.append([vid(p) for p in allv if p[ax] == t]); rhs.append(slice_cap); kinds.append('slice')
    return rows, rhs, kinds


ROWS = None


def lp_certificate(ones, zeros, band=32, denom=10 ** 6, want_cert=True):
    """ones/zeros: iterables of vertex ids fixed to 1 / 0.  Returns dict with float LP value and an exact
    rational upper bound (verified)."""
    global ROWS
    if ROWS is None or ROWS[3] != band:
        r, b, k = build_rows(band=band)
        ROWS = (r, b, k, band)
    rows, rhs, kinds, _ = ROWS
    ones, zeros = set(ones), set(zeros)
    fixed = {v: 1 for v in ones}
    fixed.update({v: 0 for v in zeros})
    free = [v for v in range(2401) if v not in fixed]
    col = {v: i for i, v in enumerate(free)}
    I, J, R = [], [], []
    b_eff = []
    for ri, r in enumerate(rows):
        s = sum(fixed.get(v, 0) for v in r)
        b_eff.append(rhs[ri] - s)
        for v in r:
            if v in col:
                I.append(ri); J.append(col[v])
    A = sp.csr_matrix((np.ones(len(I)), (I, J)), shape=(len(rows), len(free)))
    b_eff = np.array(b_eff, dtype=float)
    t0 = time.time()
    if (b_eff < 0).any():
        return dict(status='fixed_infeasible', lp=None, cert_bound=None)
    res = linprog(-np.ones(len(free)), A_ub=A, b_ub=b_eff, bounds=(0, 1), method='highs')
    out = dict(status=res.status, lp=float(-res.fun + len(ones)) if res.status == 0 else None,
               secs=round(time.time() - t0, 2), n_free=len(free))
    if res.status != 0 or not want_cert:
        return out
    y = np.maximum(-res.ineqlin.marginals, 0)  # duals of A x <= b (>=0)
    # rationalise y, then choose z exactly to cover deficiency
    yq = [Fraction(int(round(v * denom)), denom) for v in y]
    AT = A.T.tocsr()
    bound = Fraction(len(ones))
    for ri, v in enumerate(yq):
        if v:
            bound += v * Fraction(int(round(b_eff[ri])))
    zsum = Fraction(0)
    for j in range(len(free)):
        st, en = AT.indptr[j], AT.indptr[j + 1]
        cov = sum((yq[i] for i in AT.indices[st:en]), Fraction(0))
        if cov < 1:
            zsum += 1 - cov
    bound += zsum
    out['cert_bound'] = float(bound)
    out['cert_bound_frac'] = f'{bound.numerator}/{bound.denominator}'
    out['cert_lt_112'] = bool(bound < 112)
    out['cert_rows'] = {kinds[i]: int(sum(1 for ii, v in enumerate(yq) if v and kinds[ii] == kinds[i]))
                        for i in range(len(kinds)) if yq[i]}
    out['y_support'] = [(i, f'{v.numerator}/{v.denominator}') for i, v in enumerate(yq) if v]
    return out


def slice_to_ids(S3, axis=0, t=0):
    """embed a 3-D set S3 (points in Z_7^3) as slice x_axis = t"""
    ids = []
    for q in S3:
        p = list(q[:axis]) + [t] + list(q[axis:])
        ids.append(vid(p))
    return ids


def slice_zeros(S3, axis=0, t=0):
    ones = set(slice_to_ids(S3, axis, t))
    return [vid(p) for p in itertools.product(range(7), repeat=4) if p[axis] == t and vid(p) not in ones]
