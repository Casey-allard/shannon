#!/usr/bin/env python3
"""n = 4 near the golden point: does any KKT point of m_4(s) undercut the best product p2 (x) p2 at
s in {0.616, 0.617, 0.618, 0.619, 0.62}?  (Adapted from ../../../2026-12-18_c1-at-n4/checks/n4_search.py, with
tensor-structured matvecs as in ../../../2026-12-18_c1-at-n5/checks/n5_search.py; helpers in bclib.py.)

Usage: n4_golden_search.py <s as fraction, e.g. 309/500> <out.json> [iters] [scale]

Building blocks at the given s (certified exactly first, so every product baseline is an exact strict local
minimiser of its factor problem):
  p1 = P4+K1 on {0,1,2,3,5} below 1/phi, P2+2K1 on {0,1,3,5} above (Stage 18 Thm 4B.1);
  p2 = S20 below 1/phi, S16 above (lens CX-7 / TMP-12 supports, complex_n2_transitions.json);
  p3 = p* = S87 below 1/phi, S57g above (lens TMP-10/TMP-16 supports).
Seeds: kicks of p2(x)p2, p3(x)p1, p2(x)p1(x)p1; kicks of lifted n = 3 non-record structures (the 63-state saddle
continuation, SPC's S57, the W6 C1<0 witness S62 and its 57-state continuation) tensored with p1; Dirichlet(0.3);
random-subset starts.  FISTA (function restart), then active-set KKT refinement of the lowest end points,
float strictness test (weights, slacks, lambda_min K_T), product detection by SVD in all 7 coordinate splits,
float C1.  Anything strictly below p2(x)p2 is flagged for exact certification (done by n4_certify.py).
"""
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bclib import Cyc, Exact, fista, kkt_refine, lam_KT, c1_float, full_from_exact  # noqa: E402

s_fr = Fr(sys.argv[1])
OUT = Path(sys.argv[2])
ITERS = int(sys.argv[3]) if len(sys.argv) > 3 else 5000
SCALE = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
s = float(s_fr)
PHI_INV = (5 ** 0.5 - 1) / 2
left = s < PHI_INV
rng = np.random.default_rng(int(s_fr.numerator * 7919 + s_fr.denominator))
t0 = time.time()
G1, G2, G3, G4 = Cyc(7, 1), Cyc(7, 2), Cyc(7, 3), Cyc(7, 4)

S1 = [0, 1, 2, 3, 5] if left else [0, 1, 3, 5]
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S16 = [0, 4, 5, 7, 9, 18, 20, 22, 27, 31, 33, 35, 36, 40, 44, 45]
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227,
       238, 240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303,
       306, 313, 318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S57g = [9, 11, 22, 38, 45, 47, 49, 60, 69, 73, 74, 82, 83, 84, 85, 96, 100, 113, 136, 151, 160, 164, 165, 173, 174, 175,
        176, 187, 189, 204, 209, 211, 227, 238, 240, 255, 257, 262, 267, 271, 272, 274, 278, 279, 291, 293, 301, 306, 318,
        320, 321, 325, 327, 328, 330, 337, 342]
VAN24 = [[1, 0, 5], [1, 0, 6], [1, 1, 5], [1, 1, 6], [1, 3, 1], [1, 4, 1], [2, 3, 1], [2, 3, 3], [2, 4, 1], [2, 4, 3],
         [3, 0, 5], [3, 0, 6], [3, 3, 3], [3, 4, 3], [3, 6, 5], [3, 6, 6], [5, 1, 1], [5, 1, 2], [5, 6, 2], [5, 6, 3],
         [6, 1, 1], [6, 1, 2], [6, 6, 2], [6, 6, 3]]
S63 = [x for x in S87 if x not in {49 * a + 7 * b + c for a, b, c in VAN24}]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]


def certified(G, S, what):
    X = Exact(G, s_fr)
    c = X.certify(S)
    assert c['ok'], (what, 'not a certified strict local minimiser at', str(s_fr), c.get('min_weight'), c.get('min_slack'))
    return c


c1 = certified(G1, S1, 'p1')
c2 = certified(G2, S20 if left else S16, 'p2')
c3 = certified(G3, S87 if left else S57g, 'p3')
p1, p2, p3 = (full_from_exact(G, c['p']) for G, c in ((G1, c1), (G2, c2), (G3, c3)))
m1, m2, m3 = c1['m'], c2['m'], c3['m']
P22, P31, P211 = np.kron(p2, p2), np.kron(p3, p1), np.kron(p2, np.kron(p1, p1))
base = {'p2xp2': m2 * m2, 'p3xp1': m3 * m1, 'p2xp1xp1': m2 * m1 * m1, 'p1^4': m1 ** 4}
mP22 = float(m2 * m2)
log = {'s': str(s_fr), 'side': 'below 1/phi' if left else 'above 1/phi', 'iters': ITERS,
       'blocks': {'p1': len(S1), 'p2': len(c2['p']), 'p3': len(c3['p'])},
       'baselines_exact': {k: str(v) for k, v in base.items()}, 'baselines': {k: float(v) for k, v in base.items()},
       'C1_p2xp2': c1_float(G4, s, P22)['C1'], 'C1_p3xp1': c1_float(G4, s, P31)['C1'], 'runs': []}
print('s=%s (%s) baselines: %s' % (s_fr, log['side'], {k: '%.12f' % float(v) for k, v in base.items()}), flush=True)


def kick(base_p, B):
    sig = rng.uniform(0.3, 2.5, B)[:, None]
    K = base_p[None, :] * np.exp(sig * rng.standard_normal((B, G4.D))) + \
        rng.uniform(0, 2e-4, (B, 1)) * (rng.random((B, G4.D)) < 0.04)
    return K / K.sum(axis=1, keepdims=True)


def lift3(S3):
    """KKT point of support S3 at this s (float, may be invalid there: used only as a seed), tensored with p1."""
    r = kkt_refine(G3, s, S3)
    q = r[0] if r is not None else np.zeros(343)
    if r is None:
        q[S3] = 1 / len(S3)
    return np.kron(q, p1), (r[1] if r else None)


lifts = {}
for name, S3 in (('S63 (saddle continuation)', S63), ('S62 (W6 witness)', S62), ('S87', S87), ('S57g', S57g)):
    P, mm = lift3(S3)
    lifts[name] = P
log['lifted_seed_m3'] = {}


def nseeds(k):
    return max(8, int(round(k * SCALE)))


plan = [('kicks of p2xp2', lambda: kick(P22, nseeds(128))), ('kicks of p2xp2', lambda: kick(P22, nseeds(128))),
        ('kicks of p3xp1', lambda: kick(P31, nseeds(128))), ('kicks of p2xp1xp1', lambda: kick(P211, nseeds(32))),
        ('kicks of lifted n=3 structures', lambda: np.vstack([kick(v, nseeds(16)) for v in lifts.values()])),
        ('Dirichlet(0.3)', lambda: rng.dirichlet(np.full(G4.D, 0.3), nseeds(64))),
        ('random subsets', lambda: (lambda R: R / R.sum(axis=1, keepdims=True))(
            (rng.random((nseeds(64), G4.D)) < rng.uniform(0.05, 0.4, (nseeds(64), 1))).astype(float) + 1e-12))]
finals, fvals = [], []
for name, gen in plan:
    t1 = time.time()
    P, f = fista(G4, gen(), s, ITERS)
    finals.append(P)
    fvals.append(f)
    log['runs'].append({'seeds': name, 'n': len(P), 'min_m': float(f.min()), 'min_minus_p2xp2': float(f.min() - mP22),
                        'below_p2xp2': int((f < mP22 - 1e-12).sum()), 'seconds': round(time.time() - t1)})
    print(log['runs'][-1], flush=True)

P = np.vstack(finals)
fv = np.concatenate(fvals)
order = np.argsort(fv)
pts, seen = [], set()
for b in order[:int(160 * max(SCALE, 0.25))]:
    for thr in (1e-10, 1e-7):
        r = kkt_refine(G4, s, np.flatnonzero(P[b] > thr))
        if r is None:
            continue
        full, m, sup, sl = r
        key = round(m, 13)
        if key in seen:
            continue
        seen.add(key)
        pts.append((m, full, sup, sl))
pts.sort(key=lambda t: t[0])


def product_tags(p):
    T = p.reshape((7,) * 4)
    tags = []
    for split in ((0, 1), (0, 2), (0, 3), (0,), (1,), (2,), (3,)):
        rest = tuple(i for i in range(4) if i not in split)
        Mx = np.transpose(T, split + rest).reshape(7 ** len(split), 7 ** len(rest))
        sv = np.linalg.svd(Mx, compute_uv=False)
        if sv[1] < 1e-9 * sv[0]:
            tags.append(''.join(str(i + 1) for i in split) + '|' + ''.join(str(i + 1) for i in rest))
    return tags


top = []
for m, full, sup, sl in pts[:12]:
    lk, _ = lam_KT(G4, s, full)
    st = c1_float(G4, s, full)
    tags = product_tags(full)
    rec = {'m': m, 'm_minus_p2xp2': m - mP22, 'rel_gap': (m - mP22) / mP22, 'support': len(sup),
           'min_weight': float(full[list(sup)].min()), 'min_slack': float(sl.min()), 'lambda_min_K_T': lk,
           'strict_float': bool(full[list(sup)].min() > 1e-12 and sl.min() > 1e-11 and lk > 1e-10),
           'product_splits': tags, 'C1': st['C1'], 'Theta': st['Theta'], 'E': st['E']}
    if m < mP22 - 1e-12:
        rec['support_idx'] = list(sup)
    top.append(rec)
    print({k: v for k, v in rec.items() if k != 'support_idx'}, flush=True)
log['lowest'] = top
log['n_distinct_kkt'] = len(pts)
log['n_below_p2xp2'] = sum(1 for t in pts if t[0] < mP22 - 1e-12)
nonprod = [r for r in top if not r['product_splits']]
log['lowest_nonproduct'] = nonprod[0] if nonprod else None
log['seconds'] = round(time.time() - t0)
OUT.write_text(json.dumps(log, indent=1) + '\n')
print('distinct KKT points: %d | below p2xp2: %d | %.0fs' % (len(pts), log['n_below_p2xp2'], time.time() - t0), flush=True)
