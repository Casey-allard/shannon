#!/usr/bin/env python3
"""TEMPORAL seat, task 3: test the fibre run-length lemma (seat file, Lemma 2 / Corollary 3) on every recorded
minimiser that can be rebuilt, and tabulate run-length histograms per coordinate direction and the slack to the
threshold of the longest run.

Lemma (proved in seats/temporal.md): a strict local minimiser p of p^T W p on the simplex has W_SS positive definite;
the principal submatrix of W on a run of k consecutive symbols of one coordinate (others fixed) is T_k = I + sA(P_k),
so every run has k <= 6 and s < sigma_k = 1/(2cos(pi/(k+1))), and no fibre contains all 7 symbols when s >= u1.
Equivalently: at s in [sigma_k, sigma_{k-1}) every run of a strict local minimiser has length <= k - 1.

Points rebuilt (sources in the seat file):
  n = 1: every strict local minimiser for s on a grid in (u1, 1] (all 127 supports enumerated), and every KKT saddle;
  n = 2: S21 / S20 branch, and the best multistart point at s = 0.60 ... 1.00;
  n = 3: p* (S87) at 3/5 (exact), B (S85) and N85 (S83) at 3/5, the Wave 6 witnesses S62, S65 at 3/5 (exact PD),
         the 57-state C1 < 0 basin at s = 0.6175 (tracked from S62 as in golden_check.py), p*'s branch at
         29/50, 57/100, 14/25 (tracked down from S87), and the 63-state KKT point just past 1/phi (tracked up from S87
         as in golden_n3.py), at s = 0.6185 and at s = 34/55 (exact), plus the strict local minimiser reached from it
         by descending along its negative-curvature direction.
Output: temporal_runs.out.txt (stdout) and temporal_runs.json.
"""
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from temporal_lib import (U1, PHI_INV, Wn, c1, exact_pd, fista_batch, kkt, lam_min_KT, local_min_from,  # noqa: E402
                          min_slack, run_profile, sigma)

rng = np.random.default_rng(20261218)
OUT = HERE / 'temporal_runs.json'
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S21 = S20 + [48]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139,
       140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S85 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 266, 267, 271, 272, 273, 274, 278, 286, 289, 290, 291, 293, 301, 302, 303, 306, 318, 320, 321,
       325, 327, 330, 335, 337, 338, 339, 342]
S83 = [9, 11, 22, 38, 40, 45, 47, 49, 53, 60, 62, 72, 73, 74, 76, 84, 85, 89, 90, 96, 100, 113, 121, 122, 129, 136, 151, 152,
       153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 222, 223, 227, 238, 240, 253, 254,
       255, 257, 262, 267, 271, 272, 274, 278, 279, 286, 289, 290, 291, 293, 301, 302, 303, 306, 318, 319, 320, 321, 325, 326,
       328, 330, 335, 337, 338, 339, 342]
rows = []


def fmt_prof(prof):
    return ' | '.join('dir%d ' % i + ' '.join('%d:%d' % (L, c) for L, c in h.items()) for i, h in prof.items())


def report(name, n, s, p, W=None, s_frac=None, extra=None):
    support = tuple(np.flatnonzero(p > 0).tolist())
    prof, mx, wit = run_profile(support, n)
    full = sum(h.get(7, 0) for h in prof.values())
    r = {'name': name, 'n': n, 's': float(s), 'support': len(support), 'support_list': list(support),
         'runs_by_direction': {str(i): h for i, h in prof.items()},
         'max_run': mx, 'full_cycle_fibres': full, 'sigma_max_run': sigma(mx), 'slack_sigma_minus_s': sigma(mx) - float(s)}
    if W is not None:
        lm, _ = lam_min_KT(p, W)
        Wss = W[np.ix_(support, support)]
        r.update({'m': float(p @ W @ p), 'lambda_min_KT': lm, 'eigmin_W_SS': float(np.linalg.eigvalsh(Wss)[0]),
                  'min_off_slack': min_slack(p, W) if len(support) < len(p) else None})
    if s_frac is not None:
        pd, pmin, neg = exact_pd(support, n, s_frac)
        r.update({'exact_W_SS_PD': pd, 'exact_negative_pivots': neg, 'exact_min_pivot': float(pmin)})
    if extra:
        r.update(extra)
    rows.append(r)
    print('%-34s n=%d s=%.6f |S|=%3d max run %d (sigma=%.6f, slack %+.6f) full fibres %d  %s' %
          (name, n, s, len(support), mx, sigma(mx), sigma(mx) - float(s), full, fmt_prof(prof)), flush=True)
    if W is not None:
        print('%34s m=%.12f lam_min(K_T)=%+.3e eigmin(W_SS)=%+.3e min off-slack=%s%s' %
              ('', r['m'], r['lambda_min_KT'], r['eigmin_W_SS'],
               ('%.2e' % r['min_off_slack']) if r['min_off_slack'] is not None else '-',
               ('  exact PD=%s (neg pivots %s)' % (r['exact_W_SS_PD'], r['exact_negative_pivots'])) if s_frac is not None else ''),
              flush=True)
    return r


# ------------------------------------------------------------------ n = 1: all strict local minimisers and saddles
print('=== n = 1: every KKT point (all 127 supports), classified; the lemma predicts max run k with s < sigma_k for minimisers')
viol = 0
n1_rows = []
for s in sorted(set(np.round(np.r_[np.linspace(U1 + 1e-4, 1.0, 40), [0.56, 0.5772, 0.5775, 0.6, 0.618, 0.6181, 0.7071, 0.7072, 0.99]], 6))):
    W = Wn(s, 1)
    pts = []
    for mask in range(1, 128):
        S = [i for i in range(7) if mask >> i & 1]
        try:
            z = np.linalg.solve(W[np.ix_(S, S)], np.ones(len(S)))
        except np.linalg.LinAlgError:
            continue
        if z.sum() <= 0 or (z <= 1e-14).any():
            continue
        p = np.zeros(7)
        p[S] = z / z.sum()
        m = 1 / z.sum()
        if (W @ p - m)[[i for i in range(7) if i not in S]].min(initial=1) < -1e-12:
            continue
        lm = lam_min_KT(p, W)[0] if len(S) > 1 else 1.0
        prof, mx, _ = run_profile(S, 1)
        pts.append((m, S, mx, lm))
    best = min(pts)
    strict = [q for q in pts if q[3] > 1e-12]
    saddles = [q for q in pts if q[3] < -1e-12]
    bad = [q for q in strict if not s < sigma(q[2])]
    viol += len(bad)
    n1_rows.append({'s': float(s), 'best_support': best[1], 'best_m': best[0], 'best_max_run': best[2],
                    'n_strict_local_minima': len(strict), 'max_run_over_strict_minima': max(q[2] for q in strict),
                    'n_saddles': len(saddles), 'saddle_max_runs': sorted(set(q[2] for q in saddles)), 'violations': len(bad)})
    print('s=%.6f best S=%-20s m=%.10f max run %d | %2d strict local minima (max run %d) | %2d KKT saddles (max runs %s)' %
          (s, best[1], best[0], best[2], len(strict), max(q[2] for q in strict), len(saddles),
           sorted(set(q[2] for q in saddles))), flush=True)
print('n = 1 lemma violations among strict local minima: %d' % viol)

# ------------------------------------------------------------------ n = 2
print('\n=== n = 2: recorded branch S21/S20 and best multistart points')
for name, S, s in (('S21 branch', S21, 0.556), ('S21 branch', S21, 0.56), ('S20 branch', S20, 0.5636),
                   ('S20 branch', S20, 0.58), ('S20 branch', S20, 0.6), ('S20 branch', S20, 0.62), ('S20 branch', S20, 0.64),
                   ('S20 branch', S20, 0.6575)):
    W = Wn(s, 2)
    r = kkt(W, S)
    p, m, Sx = r
    report('%s (tracked support %d)' % (name, len(Sx)), 2, s, p, W, s_frac=Fr(s).limit_denominator(10000))
for s in (0.6, 0.65, 0.66, 0.67, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99):   # at s = 1 every KKT point with an
    W = Wn(s, 2)                                                          # adjacent pair is non-strict (W_xy = 1)
    P0 = np.vstack([rng.dirichlet(np.ones(49), 384), rng.dirichlet(np.full(49, 0.3), 384)])
    X, fx = fista_batch(W, P0, 3000)
    best = None
    for b in np.argsort(fx)[:80]:
        r = kkt(W, np.flatnonzero(X[b] > 1e-10))
        if r is None:
            continue
        lm = lam_min_KT(r[0], W)[0] if len(r[2]) > 1 else 1
        if lm > 1e-10 and (best is None or r[1] < best[1] - 1e-15):
            best = r
    report('n=2 best of 768 starts', 2, s, best[0], W, s_frac=Fr(s).limit_denominator(10000))

# ------------------------------------------------------------------ n = 3
print('\n=== n = 3 named points')
W60 = Wn(0.6, 3)
for name, S in (('p* (S87, W6_B3)', S87), ('B (S85, W5_C1)', S85), ('N85 (S83, W4_C1N3)', S83),
                ('W6 witness S62 (C1<0)', S62), ('S65', S65)):
    p, m, Sx = kkt(W60, S)
    assert len(Sx) == len(S), (name, len(Sx))
    report(name, 3, 0.6, p, W60, s_frac=Fr(3, 5), extra={'C1': c1(p, W60, 3)})

# the 57-state basin: track S62 with steps 0.0025 to 0.6175 (golden_check.py's path)
S = tuple(S62)
for s in np.arange(0.6, 0.61751, 0.0025):
    W = Wn(s, 3)
    p, m, S = kkt(W, S)
report('57-state C1<0 basin (from S62)', 3, s, p, W, extra={'C1': c1(p, W, 3)})

# p*'s branch downwards, on the path of ../../2026-12-18_m3-low-branch-search/checks/c1_branch_exact.py
# (steps of 0.0025, each refinement started from the previous point's support p > 1e-9)
targets = {0.58: Fr(29, 50), 0.57: Fr(57, 100), 0.56: Fr(14, 25)}
p = kkt(W60, S87)[0]
for s in np.round(np.arange(0.6, 0.5599, -0.0025), 6):
    W = Wn(s, 3)
    p, m, S = kkt(W, np.flatnonzero(p > 1e-9))
    if float(s) in targets:
        report("p*'s branch at %s" % targets[float(s)], 3, s, p, W, s_frac=targets[float(s)], extra={'C1': c1(p, W, 3)})

# p*'s branch upwards through 1/phi (golden_n3.py's path), the 63-state KKT point, and the minimiser below it
S = tuple(S87)
saddle = {}
for s in [round(0.6 + 0.0005 * j, 4) for j in range(1, 38)]:      # 0.6005 ... 0.6185
    W = Wn(s, 3)
    p, m, S2 = kkt(W, S)
    if len(S2) != len(S):
        print('   tracking p* upward: support %d -> %d at s = %.4f' % (len(S), len(S2), s))
    S = S2
    if s in (0.6175, 0.618):
        report("p*'s branch at s=%.4f (below 1/phi)" % s, 3, s, p, W, extra={'C1': c1(p, W, 3)})
saddle[0.6185] = (p, S)
report('63-state KKT point at s=0.6185', 3, 0.6185, p, W, s_frac=Fr(6185, 10000), extra={'C1': c1(p, W, 3)})
# the same at s = 34/55 following golden_n3.py's exact loop (steps of 0.0005 from 0.6, then 34/55)
sf = 34 / 55
S, s_ = tuple(S87), 0.6
while s_ < sf - 1e-12:
    s_ = min(sf, s_ + 0.0005)
    p, m, S = kkt(Wn(s_, 3), S)
W = Wn(sf, 3)
report('63-state KKT point at s=34/55', 3, sf, p, W, s_frac=Fr(34, 55), extra={'C1': c1(p, W, 3)})
saddle[sf] = (p, S)

print('\n=== descending from the 63-state KKT point along negative curvature (strict local minimisers past 1/phi)')
desc = {}
for sv, (p0, S0) in saddle.items():
    W = Wn(sv, 3)
    lm, v = lam_min_KT(p0, W)
    best = None
    for trial in range(12):
        Sx = np.flatnonzero(p0 > 0)
        d = np.zeros(343)
        d[Sx] = v * (1 if trial % 2 == 0 else -1)
        neg = d < 0
        tmax = np.min(p0[neg] / -d[neg])
        x0 = np.maximum(p0 + (0.25 + 0.5 * rng.random()) * tmax * d, 0) + 1e-7 * rng.random(343)
        x0 /= x0.sum()
        r = local_min_from(W, x0, rng)
        if r is not None and (best is None or r[1] < best[1] - 1e-14):
            best = r
    p, m, S, lmb = best
    desc[sv] = best
    fr = Fr(6185, 10000) if abs(sv - 0.6185) < 1e-12 else Fr(34, 55)
    report('strict local min below the saddle', 3, sv, p, W, s_frac=fr,
           extra={'C1': c1(p, W, 3), 'm_saddle': float(p0 @ W @ p0), 'drop_below_saddle': float(p0 @ W @ p0 - m)})

# best product line for comparison: m1(s) m2(s), m2 from the S20/S21 branch or multistart
print('\nproduct line comparison at s = 34/55: m1 = %.12f' % ((sf + 1) / (2 * (sf + 2))))
JSON = {'rows': rows, 'n1': n1_rows, 'n1_violations': viol}
OUT.write_text(json.dumps(JSON, indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, Fr)) else str(o)) + '\n')
viol_all = [r for r in rows if r.get('lambda_min_KT', 1) > 1e-10 and r.get('min_off_slack') is not None
            and r['min_off_slack'] > -1e-12 and not r['s'] < r['sigma_max_run']]
print('\nstrict local minimisers violating the run-length lemma: %d of %d named points' %
      (len(viol_all), sum(1 for r in rows if r.get('lambda_min_KT', 1) > 1e-10)))
