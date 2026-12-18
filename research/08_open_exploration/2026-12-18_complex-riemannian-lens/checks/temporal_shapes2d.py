#!/usr/bin/env python3
"""TEMPORAL seat, task 6: one dimension up.  Exact positive-definiteness thresholds s*(S) of 2D shapes S in Z7^2
(two coordinates free, the others fixed), where W_SS has entries s^(|dx|+|dy|) for king-neighbours (max(|dx|,|dy|) <= 1,
differences mod 7) and 0 otherwise; s*(S) = smallest s > 0 with det W_SS(s) = 0 (= the PD threshold, since W_SS(0) = I).

Part A  all king-connected shapes ("polyplets") with <= 6 cells up to translation and the 8 grid symmetries (for <= 6
        cells a torus shape is a planar one: its projections miss a residue, cut the cycle there).  For each: det W_SS as
        a polynomial over Q, factored; the irreducible factor carrying s*; whether s* is a ladder (Hecke) value
        sigma_k = 1/(2cos(pi/(k+1))), the square root of one (diagonal windows: I + s^2 A(P_k)), or new.
Part B  families: rectangles (product rule), diagonal windows, monotone staircases, L-, T- and plus-shapes.
Part C  the 2D slices (one coordinate fixed) of the n = 3 points p*, B, N85, S62, S65 at s = 3/5: king-connected
        components on the torus, their thresholds (bisection on Cholesky, exact factor when <= 24 cells), and the
        distance to s = 3/5.  Also the n = 2 supports S20 (s <= 0.6) and S16 (the branch after it).
Part D  block-Riccati ("matrix Moebius") recursion along one coordinate: Z_1 = B_1, Z_{i+1} = B_{i+1} - C_i^T Z_i^+ C_i;
        Haynsworth inertia additivity In(W_SS) = sum In(Z_i) checked numerically on all Part A shapes at several s;
        symplecticity M^T J M = J of the block transfer matrix [[B C^-1, -C^T], [C^-1, 0]] for constant-row shapes.
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error temporal_shapes2d.py > temporal_shapes2d.out.txt
"""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from temporal_lib import U1, sigma  # noqa: E402

s = sp.symbols('s')
OUT = HERE / 'temporal_shapes2d.json'
LADDER = {k: sp.Poly(sp.minimal_polynomial(1 / (2 * sp.cos(sp.pi / (k + 1))), s), s) for k in range(2, 13)}
SQRT_LADDER = {k: sp.Poly(LADDER[k].as_expr().subs(s, s ** 2), s) for k in range(2, 13)}


def W_shape(cells, sv=None, torus=True):
    """W_SS for a list of cells (a, b); torus=True uses differences mod 7."""
    k = len(cells)
    M = [[0] * k for _ in range(k)]
    for i, (a, b) in enumerate(cells):
        for j, (c, d) in enumerate(cells):
            da, db = ((a - c) % 7, (b - d) % 7) if torus else (abs(a - c), abs(b - d))
            if torus:
                da, db = min(da, 7 - da), min(db, 7 - db)
            if da <= 1 and db <= 1:
                M[i][j] = (sv if sv is not None else s) ** (da + db)
    return M


def det_poly(cells, torus=True):
    M = W_shape(cells, None, torus)
    R = sp.QQ[s]
    D = DomainMatrix([[R.convert(e) for e in row] for row in M], (len(cells), len(cells)), R)
    return sp.Poly(R.to_sympy(D.det()), s)


def threshold_exact(P):
    """Smallest positive real root of P and the irreducible factor (over Q) that carries it."""
    best = None
    for fac, _ in sp.factor_list(P.as_expr())[1]:
        fp = sp.Poly(fac, s)
        for r in fp.real_roots():
            if r.is_positive:
                val = float(sp.N(r, 30))
                if best is None or val < best[0]:
                    best = (val, fp)
    return best


def classify(fp):
    if fp is None:
        return 'none'
    mon = sp.Poly(fp.monic().as_expr(), s)
    for k, L in LADDER.items():
        if mon == sp.Poly(L.monic().as_expr(), s):
            return 'ladder sigma_%d' % k
    for k, L in SQRT_LADDER.items():
        if mon == sp.Poly(L.monic().as_expr(), s):
            return 'sqrt(sigma_%d)' % k
    return 'new'


def threshold_numeric(cells, torus=True, lo=0.0, hi=1.0000001):
    def pd(sv):
        try:
            np.linalg.cholesky(np.array(W_shape(cells, sv, torus), dtype=float))
            return True
        except np.linalg.LinAlgError:
            return False
    if pd(hi):
        return math.inf
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if pd(mid) else (lo, mid)
    return (lo + hi) / 2


SYMS = [lambda a, b: (a, b), lambda a, b: (-a, b), lambda a, b: (a, -b), lambda a, b: (-a, -b),
        lambda a, b: (b, a), lambda a, b: (-b, a), lambda a, b: (b, -a), lambda a, b: (-b, -a)]


def canon(cells):
    best = None
    for g in SYMS:
        pts = [g(a, b) for a, b in cells]
        ma, mb = min(p[0] for p in pts), min(p[1] for p in pts)
        key = tuple(sorted((a - ma, b - mb) for a, b in pts))
        if best is None or key < best:
            best = key
    return best


def polyplets(nmax):
    levels = {1: {((0, 0),)}}
    for k in range(2, nmax + 1):
        nxt = set()
        for sh in levels[k - 1]:
            occ = set(sh)
            for (a, b) in sh:
                for da in (-1, 0, 1):
                    for db in (-1, 0, 1):
                        c = (a + da, b + db)
                        if c not in occ:
                            nxt.add(canon(list(sh) + [c]))
        levels[k] = nxt
    return levels


results = {'partA': [], 'partB': [], 'partC': [], 'partD': {}}
# ------------------------------------------------------------------------------------------------ Part A
print('=== Part A: polyplets (king-connected shapes) up to 6 cells, exact thresholds')
lev = polyplets(6)
print('free polyplet counts by size:', {k: len(v) for k, v in lev.items()}, '(OEIS A030222: 1, 2, 5, 22, 94, 524)')
newnums = {}
for k in range(1, 7):
    tally = {}
    for sh in sorted(lev[k]):
        P = det_poly(list(sh), torus=False)
        th = threshold_exact(P)
        cls = classify(th[1]) if th else 'none (PD for all s)'
        key = (round(th[0], 12), str(th[1].as_expr())) if th else None
        if th and cls == 'new':
            newnums.setdefault(key, []).append(sh)
        tally[cls] = tally.get(cls, 0) + 1
        results['partA'].append({'cells': sh, 'size': k, 'threshold': th[0] if th else None,
                                 'factor': str(th[1].as_expr()) if th else None, 'class': cls})
    print('size %d: %s' % (k, dict(sorted(tally.items()))))
print('\nnew threshold values below 1 from shapes of <= 6 cells (value, irreducible factor, #shapes, one example):')
for (val, fac), shs in sorted(newnums.items()):
    if val < 1:
        print('  %.12f  %-45s %4d  %s' % (val, fac, len(shs), shs[0]))
print('distinct threshold values (all classes) below 1, sorted:')
vals = sorted({(round(r['threshold'], 12), r['class'], r['factor']) for r in results['partA'] if r['threshold'] and r['threshold'] < 1})
for v in vals:
    print('  %.12f  %-16s %s' % v)

# ------------------------------------------------------------------------------------------------ Part B
print('\n=== Part B: families')


def fam(name, cells, torus=False):
    P = det_poly(cells, torus)
    th = threshold_exact(P)
    cls = classify(th[1]) if th else 'none'
    results['partB'].append({'name': name, 'cells': cells, 'threshold': th[0] if th else None,
                             'factor': str(th[1].as_expr()) if th else None, 'class': cls})
    print('  %-34s |S|=%2d  s* = %s  %-14s %s' % (name, len(cells), ('%.12f' % th[0]) if th else 'none', cls,
                                                  str(th[1].as_expr()) if th else ''))


for a, b in ((1, 2), (2, 2), (2, 3), (3, 3), (2, 4), (3, 4), (2, 5), (4, 4)):
    fam('rectangle %dx%d' % (a, b), [(i, j) for i in range(a) for j in range(b)])
for k in range(2, 7):
    fam('diagonal window, %d cells' % k, [(i, i) for i in range(k)])
fam('full diagonal of the torus (7 cells)', [(i, i) for i in range(7)], torus=True)
fam('full row of the torus (7 cells)', [(0, i) for i in range(7)], torus=True)
for k in range(3, 10):
    fam('monotone staircase, %d cells' % k, [((i + 1) // 2, i // 2) for i in range(k)])
for a in range(1, 5):
    for b in range(1, a + 1):
        fam('L-shape arms %d,%d' % (a, b), [(0, 0)] + [(i, 0) for i in range(1, a + 1)] + [(0, j) for j in range(1, b + 1)])
for a in range(1, 4):
    fam('plus, arm %d' % a, [(0, 0)] + [(d * i, 0) for i in range(1, a + 1) for d in (1, -1)] + [(0, d * i) for i in range(1, a + 1) for d in (1, -1)])
    fam('T-shape, bar %d stem %d' % (2 * a + 1, a), [(i, 0) for i in range(-a, a + 1)] + [(0, j) for j in range(1, a + 1)])
fam('X (diagonal plus), arm 1', [(0, 0), (1, 1), (-1, -1), (1, -1), (-1, 1)])
fam('X (diagonal plus), arm 2', [(0, 0)] + [(d * i, e * i) for i in (1, 2) for d in (1, -1) for e in (1, -1)])
fam('ring 3x3 minus centre', [(i, j) for i in range(3) for j in range(3) if (i, j) != (1, 1)])

# ------------------------------------------------------------------------------------------------ Part C
print('\n=== Part C: 2D slices of recorded points (king components on the torus Z7^2)')
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
NAMED3 = {
    'p* S87': [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120,
               122, 127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209,
               211, 227, 238, 240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293,
               301, 302, 303, 306, 313, 318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342],
    'B S85': [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120,
              122, 127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209,
              211, 227, 238, 240, 253, 254, 255, 257, 262, 266, 267, 271, 272, 273, 274, 278, 286, 289, 290, 291, 293, 301,
              302, 303, 306, 318, 320, 321, 325, 327, 330, 335, 337, 338, 339, 342],
    'N85 S83': [9, 11, 22, 38, 40, 45, 47, 49, 53, 60, 62, 72, 73, 74, 76, 84, 85, 89, 90, 96, 100, 113, 121, 122, 129, 136,
                151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 222, 223, 227,
                238, 240, 253, 254, 255, 257, 262, 267, 271, 272, 274, 278, 279, 286, 289, 290, 291, 293, 301, 302, 303, 306,
                318, 319, 320, 321, 325, 326, 328, 330, 335, 337, 338, 339, 342],
    'S62 witness': [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137,
                    139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258,
                    266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337],
    'S65': [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137,
            139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268,
            275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337],
}
SREF = {k: 0.6 for k in NAMED3}
extra = HERE / 'temporal_runs.json'
if extra.exists():                      # supports of the 57-basin, p*'s branch, 63-state saddle, minimiser past 1/phi
    for r in json.loads(extra.read_text())['rows']:
        if r['n'] == 3 and r.get('support_list') and any(t in r['name'] for t in ('57-state', "p*'s branch", '63-state', 'strict local min')):
            key = '%s @ s=%.6f' % (r['name'], r['s'])
            NAMED3[key] = r['support_list']
            SREF[key] = r['s']


def king_components(cells):
    cells = list(cells)
    seen, comps = set(), []
    for c in cells:
        if c in seen:
            continue
        stack, comp = [c], []
        seen.add(c)
        while stack:
            a, b = stack.pop()
            comp.append((a, b))
            for d in cells:
                if d not in seen:
                    da, db = (a - d[0]) % 7, (b - d[1]) % 7
                    if min(da, 7 - da) <= 1 and min(db, 7 - db) <= 1:
                        seen.add(d)
                        stack.append(d)
        comps.append(sorted(comp))
    return comps


def slice_report(name, support, n, s_ref):
    X = list(itertools.product(range(7), repeat=n))
    pts = [X[i] for i in support]
    comps = []
    for fix in range(n) if n == 3 else [None]:
        groups = {}
        for x in pts:
            if fix is None:
                groups.setdefault(None, []).append(x)
            else:
                groups.setdefault(x[fix], []).append(tuple(c for j, c in enumerate(x) if j != fix))
        for v, cells in groups.items():
            for comp in king_components(cells):
                comps.append((fix, v, comp))
    rows = []
    for fix, v, comp in comps:
        if len(comp) == 1:
            continue
        thn = threshold_numeric(comp)
        fac = None
        if len(comp) <= 24:
            th = threshold_exact(det_poly(comp))
            fac = (str(th[1].as_expr()), classify(th[1])) if th else None
        rows.append({'fixed_coord': fix, 'value': v, 'size': len(comp), 'threshold': thn, 'factor': fac[0] if fac else None,
                     'class': fac[1] if fac else ('n/a (>24 cells)' if thn < math.inf else 'none')})
    rows.sort(key=lambda r: r['threshold'])
    binding = rows[0] if rows else None
    print('  %-26s comps(>1 cell)=%3d  binding s* = %.10f (%s, %s, size %d)  s*-s = %+.6f' %
          (name, len(rows), binding['threshold'], binding['class'], binding['factor'], binding['size'], binding['threshold'] - s_ref))
    hist = {}
    for r in rows:
        key = (round(r['threshold'], 9), r['class'])
        hist[key] = hist.get(key, 0) + 1
    print('      threshold histogram (value, class: count):', ', '.join('%.6f %s: %d' % (k[0], k[1], c) for k, c in sorted(hist.items())[:12]))
    results['partC'].append({'name': name, 's_ref': s_ref, 'components': rows})


for name, sup in NAMED3.items():
    slice_report(name, sup, 3, SREF[name])
slice_report('n=2 S20 (whole support)', S20, 2, 0.6)

# ------------------------------------------------------------------------------------------------ Part D
print('\n=== Part D: block Riccati recursion along the first coordinate; Haynsworth inertia additivity')


def block_riccati_inertia(cells, sv):
    rows = sorted(set(a for a, _ in cells))
    # order rows along a run: cells are planar here (Part A shapes), rows are consecutive integers
    blocks = [[c for c in cells if c[0] == r] for r in rows]
    W = np.array(W_shape(cells, sv, torus=False), dtype=float)
    idx = {c: i for i, c in enumerate(cells)}
    Z, negs = None, 0
    for t, bl in enumerate(blocks):
        Bt = W[np.ix_([idx[c] for c in bl], [idx[c] for c in bl])]
        if t == 0:
            Z = Bt
        else:
            C = W[np.ix_([idx[c] for c in blocks[t - 1]], [idx[c] for c in bl])]
            Z = Bt - C.T @ np.linalg.solve(Zprev, C)
        ev = np.linalg.eigvalsh(Z)
        if np.min(np.abs(ev)) < 1e-9:
            return None
        negs += int((ev < 0).sum())
        Zprev = Z
    return negs, int((np.linalg.eigvalsh(W) < 0).sum())


okH, tested = True, 0
for k in range(2, 7):
    for sh in lev[k]:
        cells = list(sh)
        for sv in (0.3, 0.58, 0.6, 0.65, 0.75, 0.9, 1.2, 2.0):
            r = block_riccati_inertia(cells, sv)
            if r is None:
                continue
            tested += 1
            okH &= r[0] == r[1]
print('  Haynsworth additivity In(W_SS) = sum In(Z_i): %s on %d (shape, s) pairs' % ('PASS' if okH else 'FAIL', tested))
results['partD']['haynsworth_pass'] = bool(okH)
results['partD']['haynsworth_tests'] = tested
J = None
okS = True
for R in ([0, 1], [0, 1, 2], [0, 2, 3], [1, 2, 3, 4]):
    for sv in (0.4, 0.6, 0.7):
        T = np.eye(len(R)) + sv * np.array([[1.0 if abs(a - b) == 1 else 0.0 for b in R] for a in R])
        B, C = T, sv * T                                  # constant rows R x [k]: diagonal block T_R, coupling s T_R
        Ci = np.linalg.inv(C)
        r = len(R)
        M = np.block([[B @ Ci, -C.T], [Ci, np.zeros((r, r))]])
        J = np.block([[np.zeros((r, r)), np.eye(r)], [-np.eye(r), np.zeros((r, r))]])
        okS &= np.allclose(M.T @ J @ M, J, atol=1e-12)
print('  block transfer matrix [[B C^-1, -C^T],[C^-1, 0]] is symplectic (M^T J M = J) for R x [k] shapes: %s' % ('PASS' if okS else 'FAIL'))
results['partD']['symplectic_pass'] = bool(okS)
# product shapes: block pivots are scalar Moebius pivots times T_R
okP = True
for R in ([0, 1], [0, 1, 2]):
    for kk in (3, 4, 5):
        for sv in (0.55, 0.6, 0.65):
            cells = [(i, j) for i in range(kk) for j in R]
            TR = np.eye(len(R)) + sv * np.array([[1.0 if abs(a - b) == 1 else 0.0 for b in R] for a in R])
            W = np.array(W_shape(cells, sv, torus=False), dtype=float)
            d = 1.0
            Zp = None
            for t in range(kk):
                Bt = W[t * len(R):(t + 1) * len(R), t * len(R):(t + 1) * len(R)]
                Z = Bt if t == 0 else Bt - W[(t - 1) * len(R):t * len(R), t * len(R):(t + 1) * len(R)].T @ np.linalg.solve(Zp, W[(t - 1) * len(R):t * len(R), t * len(R):(t + 1) * len(R)])
                d = 1.0 if t == 0 else 1 - sv * sv / d
                okP &= np.allclose(Z, d * TR, atol=1e-10)
                Zp = Z
print('  product shapes R x P_k: block pivots Z_t = d_t T_R with d_t the scalar Moebius pivots: %s' % ('PASS' if okP else 'FAIL'))
results['partD']['product_pivots_pass'] = bool(okP)
OUT.write_text(json.dumps(results, indent=1, default=str) + '\n')
