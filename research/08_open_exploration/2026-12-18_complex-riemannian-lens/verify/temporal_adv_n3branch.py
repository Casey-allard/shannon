#!/usr/bin/env python3
"""Adversarial check of TMP-15 (p*'s n = 3 branch: events, s-profiles agreement, code crossing, downward events),
TMP-16 (exact junctions at 1/phi, alpha, 1/sqrt2) and TMP-17 (C1 along the branch).

Independent methods: my own continuation (active set + Cholesky strictness test + monotone active-set descent at
degeneracies, lowest of several descents), event bisection on my own validity predicate, exact number-field
arithmetic (Q(alpha), Q(sqrt2); the 1/phi junction is in temporal_adv_points.py) for the junctions, exact first-order
perturbation for the left slopes, C1 recomputed from the W4_C1N3 definitions.
"""
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from temporal_adv_lib import (NF, states, adj_count, gram, solve_exact, inertia_exact, nullspace_exact,  # noqa: E402
                              king_components_2d, slices, runs_by_direction, Wfloat, dWfloat, kkt_float, active_set,
                              descend_monotone, c1_float, pinterp, ptrim, pmul, isolate_root, canon)
import re  # noqa: E402

OUT, FAIL, RES = [], [], {}
T0 = time.time()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def check(name, ok, detail=''):
    say(('PASS ' if ok else 'FAIL ') + name + (('  ' + detail) if detail else ''))
    if not ok:
        FAIL.append(name)


R = Path('/home/callard/shannon/research')
src = (R / '08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py').read_text()
S87 = [int(x) for x in re.search(r'^S87 = \[([0-9,\s]+)\]', src, re.M).group(1).replace('\n', ' ').split(',') if x.strip()]
prof = json.loads((R / '08_open_exploration/2026-12-18_s-profiles/checks/profiles.json').read_text())['rows']
seat_n3 = json.loads((HERE.parent / 'checks' / 'temporal_kinks_n3.json').read_text())
X3 = states(3)
U1 = 1 / (2 * np.cos(np.pi / 7))
PHI_INV = (5 ** 0.5 - 1) / 2
DW_CACHE = {}


def maxrun(S):
    return max(max(h) for h in runs_by_direction(S, 3).values())


def state_ok(W, S, tol=1e-13):
    """(valid, p, m, info): KKT on S with weights > tol, slacks > -tol, W_SS PD."""
    idx = np.array(S)
    WS = W[np.ix_(idx, idx)]
    try:
        L = np.linalg.cholesky(WS)
        pd = True
    except np.linalg.LinAlgError:
        pd = False
    p, m = kkt_float(W, S)
    sl = W @ p - m
    sl[idx] = np.inf
    return (pd and p[idx].min() > tol and sl.min() > -tol), p, m, (pd, p[idx].min(), sl.min())


def step_to(s, S, rng, ndesc=30):
    """KKT continuation to s from support S; at a degeneracy, lowest of ndesc monotone descents."""
    W = Wfloat(s, 3)
    r = active_set(W, S)
    p, m, S2 = r
    idx = np.array(S2)
    if np.linalg.eigvalsh(W[np.ix_(idx, idx)])[0] > 1e-13:
        return S2, p, m, False
    best = None
    for _ in range(ndesc):
        rr = descend_monotone(W, p, rng)
        if rr is None:
            continue
        q, mq, Sq = rr
        iq = np.array(Sq)
        if np.linalg.eigvalsh(W[np.ix_(iq, iq)])[0] > 1e-13 and (best is None or mq < best[2] - 1e-15):
            best = (Sq, q, mq)
    return best[0], best[1], best[2], True


def bisect_event(S, a, b, iters=60):
    """S valid at a, invalid at b: bisect the end of validity; returns (s*, kind)."""
    for _ in range(iters):
        c = (a + b) / 2
        ok, *_ = state_ok(Wfloat(c, 3), S)
        if ok:
            a = c
        else:
            b = c
    sst = (a + b) / 2
    ok, p, m, (pd, minw, minsl) = state_ok(Wfloat(sst + 1e-7, 3), S)
    kind = 'strictness' if not pd else ('weight' if minw <= 1e-13 else 'slack')
    return sst, kind


def slope(S, s):
    W = Wfloat(s, 3)
    p, m = kkt_float(W, S)
    if s not in DW_CACHE:
        DW_CACHE.clear()
        DW_CACHE[s] = dWfloat(s, 3)
    return p @ DW_CACHE[s] @ p


rng = np.random.default_rng(17)

# ------------------------------------------------------------------------------------------- upward
say('=== TMP-15 upward continuation of p* from 3/5 to 0.85 (step 2.5e-4)')
S = tuple(S87)
s = 0.6
events_up = []
track = {}
h = 2.5e-4
grid_up = np.round(np.arange(0.6 + h, 0.85 + 1e-12, h), 10)
prev_s = 0.6
for s in grid_up:
    S_new, p, m, degen = step_to(float(s), S, rng)
    if tuple(S_new) != tuple(S):
        sstar, kind = bisect_event(S, prev_s, float(s))
        mL = kkt_float(Wfloat(sstar, 3), S)[1]
        events_up.append({'s': sstar, 'kind': kind, 'before': len(S), 'after': len(S_new), 'S_before': list(S),
                          'S_after': list(S_new), 'subset': set(S_new) <= set(S), 'maxrun': (maxrun(S), maxrun(S_new))})
        say('   event at s* = %.12f (%s): |S| %d -> %d, subset %s, max run %d -> %d'
            % (sstar, kind, len(S), len(S_new), set(S_new) <= set(S), maxrun(S), maxrun(S_new)))
    S = tuple(S_new)
    track[round(float(s), 6)] = (m, S)
    prev_s = float(s)
kinds = [e['kind'] for e in events_up if e['s'] < 0.806]
locs = [e['s'] for e in events_up]
targets = [PHI_INV, 0.660992531890120, 2 ** -0.5]
check('TMP-15 up to 0.85 the only support changes are three degeneracies (strictness) at 1/phi, alpha, 1/sqrt2 with '
      '|S| 87 -> 57 -> 51 -> 45, each S_after a subset of S_before, max run 4 -> 2 -> 2 -> 2',
      len(events_up) == 3 and all(e['kind'] == 'strictness' for e in events_up)
      and all(abs(a - b) < 1e-9 for a, b in zip(locs, targets))
      and [(e['before'], e['after']) for e in events_up] == [(87, 57), (57, 51), (51, 45)]
      and all(e['subset'] for e in events_up) and [e['maxrun'] for e in events_up] == [(4, 2), (2, 2), (2, 2)],
      str([(round(e['s'], 12), e['kind'], e['before'], e['after']) for e in events_up]))
S57, S51, S45 = (tuple(events_up[i]['S_after']) for i in range(3)) if len(events_up) >= 3 else (None,) * 3
seat_up = seat_n3['up']['events']
same = [sorted(e['S_after']) == sorted(m_) for e, m_ in zip(seat_up[:3], (S57, S51, S45))]
same_c = [canon(e['S_after'], 3) == canon(m_, 3) for e, m_ in zip(seat_up[:3], (S57, S51, S45))]
same_or_iso = []
for e, mine, nm in zip(seat_up[:3], (S57, S51, S45), ('S57', 'S51', 'S45')):
    if canon(e['S_after'], 3) == canon(mine, 3):
        same_or_iso.append(True)
        say('   %s: mine equals the seat\'s list up to the symmetry group of C7^3 (identical list: %s)'
            % (nm, sorted(e['S_after']) == sorted(mine)))
        continue
    dm = max(abs(kkt_float(Wfloat(sv, 3), mine)[1] - kkt_float(Wfloat(sv, 3), e['S_after'])[1])
             for sv in (0.62, 0.65, 0.68, 0.71, 0.75, 0.8))
    wa = sorted(np.round(kkt_float(Wfloat(0.7, 3), mine)[0][list(mine)], 14))
    wb = sorted(np.round(kkt_float(Wfloat(0.7, 3), e['S_after'])[0][list(e['S_after'])], 14))
    same_or_iso.append(dm < 1e-15 and wa == wb)
    say('   %s: mine and the seat\'s are NOT symmetric images, but m(s) agrees to %.1e at six s values and the sorted '
        'KKT weights at 0.7 agree (%s): the continuation past the junction is not unique, m is' % (nm, dm, wa == wb))
check('TMP-15 my S57 is the seat\'s S57g; my S51 / S45 are equivalent to the seat\'s (same m(s) and weights)',
      all(same_or_iso))
# agreement with s-profiles
diffs = []
for r in prof:
    if 0.5874 < r['s'] < 0.8001:
        m_, S_ = track[round(r['s'], 6)] if round(r['s'], 6) in track else (kkt_float(Wfloat(r['s'], 3), S87)[1], None)
        diffs.append((r['s'], m_ - r['m3']))
md = max(abs(d) for _, d in diffs)
check('TMP-15 followed branch equals the s-profiles best m3 at every grid point 0.5875..0.8 (max |diff| = %.1e)' % md,
      md < 1e-15, str([(s_, '%.1e' % d) for s_, d in diffs[:3]]))
# code crossing m_S45 = 1/33
a, b = 0.80, 0.81
for _ in range(80):
    c = (a + b) / 2
    if kkt_float(Wfloat(c, 3), S45)[1] < 1 / 33:
        a = c
    else:
        b = c
cross = (a + b) / 2
okv, *_ = state_ok(Wfloat(cross, 3), S45)
check('TMP-15 the 45-state branch meets 1/33 at s = %.12f (claimed 0.806443932359) and is still a strict KKT '
      'minimiser there' % cross, abs(cross - 0.806443932359) < 5e-12 and okv)
# slopes at the junctions (numerical, limits): left = S_before at s* - d, right = S_after at s*
for e, (cl, cr) in zip(events_up, ((0.015521, 0.014212), (0.011587, 0.009694), (0.008710, 0.006137))):
    sl_l = slope(tuple(e['S_before']), e['s'] - 1e-6)
    sl_r = slope(tuple(e['S_after']), e['s'] + 1e-9)
    e['slopes'] = (sl_l, sl_r)
    check('TMP-15 kink at %.9f: slope %.6f -> %.6f (claimed %.6f -> %.6f), concave' % (e['s'], sl_l, sl_r, cl, cr),
          abs(sl_l - cl) < 2e-6 and abs(sl_r - cr) < 2e-6 and sl_l > sl_r)
say('   [%.0fs]' % (time.time() - T0))

# ------------------------------------------------------------------------------------------- downward
say('')
say('=== TMP-15 downward continuation of p* from 3/5 to u1 + 6e-4 (step 1e-4)')
events_dn = []
track_dn = {}
state = {'degenerate': False, 'maxrun': 0, 'as_fail': []}
grid_dn = np.round(np.arange(0.6 - 1e-4, U1 + 6e-4 - 1e-12, -1e-4), 10)


def process(S, s_from, s_to, depth=0):
    """continue S (valid at s_from) to s_to; one support change per (sub)step, refined by subdivision."""
    W = Wfloat(s_to, 3)
    r = active_set(W, S)
    if r is None:
        if depth < 3:
            sub = np.linspace(s_from, s_to, 21)[1:]
            Sc, sc = S, s_from
            for s_ in sub:
                Sc, p, m = process(Sc, sc, float(s_), depth + 1)
                sc = float(s_)
            return Sc, p, m
        # active set cycles even on a 2.5e-8 step: monotone descent from the old KKT point (a jump, recorded)
        pold, mold = kkt_float(Wfloat(s_from, 3), S)
        q, mq, Sq = descend_monotone(W, pold, rng)
        state['as_fail'].append((s_from, s_to, len(S), len(Sq)))
        r = (q, mq, Sq)
    p, m, S_new = r
    idx = np.array(S_new)
    if np.linalg.eigvalsh(W[np.ix_(idx, idx)])[0] <= 1e-13:
        state['degenerate'] = True
        S_new, p, m, _ = step_to(s_to, S_new, rng)
    changed = set(S) ^ set(S_new)
    if len(changed) >= 2 and depth < 3:
        sub = np.linspace(s_from, s_to, 21)[1:]
        Sc, sc = S, s_from
        for s_ in sub:
            Sc, p, m = process(Sc, sc, float(s_), depth + 1)
            sc = float(s_)
        return Sc, p, m
    if changed:
        a_, b_ = s_from, s_to
        for _ in range(60):
            c = (a_ + b_) / 2
            ok, *_ = state_ok(Wfloat(c, 3), S)
            if ok:
                a_ = c
            else:
                b_ = c
        sstar = (a_ + b_) / 2
        ok, pB, mB, info = state_ok(Wfloat(b_, 3), S)
        kind = 'strictness' if not info[0] else ('weight' if info[1] <= 1e-13 else 'slack')
        mOld = kkt_float(Wfloat(sstar, 3), S)[1]
        try:
            mNew = kkt_float(Wfloat(sstar, 3), S_new)[1]
        except np.linalg.LinAlgError:
            mNew = np.nan
        events_dn.append({'s': sstar, 'kind': kind, 'before': len(S), 'after': len(S_new),
                          'simple': bool(abs(mOld - mNew) < 1e-12), 'jump': float(mNew - mOld),
                          'nchanged': len(changed)})
    state['maxrun'] = max(state['maxrun'], maxrun(S_new))
    return tuple(S_new), p, m


S = tuple(S87)
prev_s = 0.6
for s in grid_dn:
    s = float(s)
    S, p, m = process(S, prev_s, s)
    track_dn[round(s, 6)] = (m, S)
    prev_s = s
ever_degenerate = state['degenerate']
maxrun_dn = state['maxrun']
nslack = sum(e['kind'] == 'slack' for e in events_dn)
nweight = sum(e['kind'] == 'weight' for e in events_dn)
nsimple = sum(e['simple'] for e in events_dn)
jumps = [e for e in events_dn if not e['simple']]
say('   %d support-change steps: %d slack, %d weight, %d strictness; %d continuous (m equal at s*), %d with an m jump'
    % (len(events_dn), nslack, nweight, sum(e['kind'] == 'strictness' for e in events_dn), nsimple, len(jumps)))
say('   active-set cycling resolved by descent (non-simple continuation) at: %s' % state['as_fail'])
for e in jumps:
    say('      non-simple at s* = %.9f (%s): |S| %d -> %d, %d states changed, m jump %+.2e'
        % (e['s'], e['kind'], e['before'], e['after'], e['nchanged'], e['jump']))
check('TMP-15 downward: no degeneracy (W_SS PD at every step), longest run 4 throughout, final support near u1 = %d'
      % len(S), not ever_degenerate and maxrun_dn == 4 and all(e['kind'] != 'strictness' for e in events_dn))
say(('REFUTED ' if jumps else 'PASS ') + 'TMP-15 downward: claim "72 continuous weight/slack events": %d of my %d '
    'events are NOT continuous (non-simple continuations, m jumps from %.1e to %.1e), as also in the seat\'s own '
    'temporal_kinks_n3.json' % (len(jumps), len(events_dn), min([abs(e['jump']) for e in jumps], default=0),
                                max([abs(e['jump']) for e in jumps], default=0)))
# nothing at 1/sqrt3
near = min(events_dn, key=lambda e: abs(e['s'] - 3 ** -0.5))
check('TMP-15 downward: nothing at 1/sqrt3 (no 5-runs on the branch; nearest event %.9f, a %s event %.1e away, '
      'continuous)' % (near['s'], near['kind'], abs(near['s'] - 3 ** -0.5)), maxrun_dn == 4 and abs(near['s'] - 3 ** -0.5) > 1e-6)
say('   my event count %d (simultaneous state changes merged; total state changes %d) vs the seat\'s 72 single-state rows'
    % (len(events_dn), sum(e['nchanged'] for e in events_dn)))
# compare with the seat's down track counts
sd = seat_n3['down']['events']
say('   seat: %d down events (%s), %d flagged continuous_rule=False'
    % (len(sd), {k: sum(e['type'] == k for e in sd) for k in ('slack', 'weight')}, sum(not e['continuous_rule'] for e in sd)))
RES['down_events'] = events_dn
RES['up_events'] = [{k: v for k, v in e.items() if k not in ('S_before',)} for e in events_up]
say('   [%.0fs]' % (time.time() - T0))

# ------------------------------------------------------------------------------------------- C1 along the branch
say('')
say('=== TMP-17 C1 along the followed branch, every 0.0025 from 0.5575 to 0.85')
c1 = []
for j in range(0, 118):
    s = round(0.5575 + 0.0025 * j, 6)
    if s > 0.85 + 1e-9:
        break
    if s >= 0.6:
        m, S_ = track[min(track, key=lambda k: abs(k - s))] if s > 0.6 else (None, tuple(S87))
        if s == 0.6:
            S_ = tuple(S87)
    else:
        m, S_ = track_dn[min(track_dn, key=lambda k: abs(k - s))]
    W = Wfloat(s, 3)
    p, m = kkt_float(W, S_)
    c1.append((s, c1_float(p, W, 3), len(S_)))
cmin = min(c1, key=lambda x: x[1])
say('   min C1 = %.6f at s = %.4f; all positive: %s' % (cmin[1], cmin[0], all(v > 0 for _, v, _ in c1)))
seat_c1 = {round(a, 6): b for a, b in seat_n3['C1_track']}
dc = max(abs(v - seat_c1[round(s, 6)]) for s, v, _ in c1 if round(s, 6) in seat_c1 and s >= 0.58)
dclow = max(abs(v - seat_c1[round(s, 6)]) for s, v, _ in c1 if round(s, 6) in seat_c1 and s < 0.58)
check('TMP-17 C1 > 0 at every sampled point, min 0.148870 at 0.7075', all(v > 0 for _, v, _ in c1)
      and abs(cmin[1] - 0.148870) < 5e-7 and abs(cmin[0] - 0.7075) < 1e-9)
check('TMP-17 my C1 track equals the seat\'s C1_track for s >= 0.58 (max diff %.1e); below 0.58 max diff %.1e '
      '(path-dependent downward branch)' % (dc, dclow), dc < 1e-9)
RES['C1_track'] = c1

# ------------------------------------------------------------------------------------------- exact junctions
say('')
say('=== TMP-16 exact junctions at alpha and 1/sqrt2 (number fields); 1/phi is in temporal_adv_points.py')
dW_exact_cache = {}


def junction(Kf, Sb, Sa, name, m_target=None):
    tt = Kf.t
    tp = [Kf.one, tt, tt * tt, tt * tt * tt]
    dp = [Kf.zero, Kf.one, 2 * tt, 3 * tt * tt]
    Sb, Sa = sorted(Sb), sorted(Sa)
    Gb = gram(Sb, X3, tp)
    ns = nullspace_exact(Gb)
    free = nullspace_exact.last_free
    check('TMP-16 %s: S_after subset of S_before; W_{S_before}(s*) has nullity exactly %d' % (name, len(ns)),
          set(Sa) <= set(Sb) and len(ns) == 6)
    Ga = gram(Sa, X3, tp)
    z = solve_exact(Ga, [Kf.one] * len(Sa))
    m = sum(z[1:], z[0]).inv()
    p = {Sa[i]: z[i] * m for i in range(len(Sa))}
    sl = {}
    for y in range(343):
        if y in p:
            continue
        v = Kf.zero
        for x, px in p.items():
            a = adj_count(X3[y], X3[x])
            if a is not None:
                v = v + px * tp[a]
        sl[y] = v - m
    dropped = sorted(set(Sb) - set(Sa))
    tight = [y for y, v in sl.items() if v.is_zero()]
    neg = [y for y, v in sl.items() if not v.is_zero() and v.sign() < 0]
    inert = inertia_exact(Ga)
    check('TMP-16 %s: exact KKT on S_after: weights > 0, all %d dropped states tight (%d further tight), no negative '
          'slack, W_{S_after}(s*) PD' % (name, len(dropped), len(tight) - len(dropped)),
          all(v.sign() > 0 for v in p.values()) and set(dropped) <= set(tight) and not neg and inert == (len(Sa), 0, 0))
    if m_target is not None:
        check('TMP-16 %s: m(s*) = %s exactly' % (name, m_target[0]), m == m_target[1], 'm = %s' % m)
    # blocks: singular 2D slice components of S_before at s*
    blocks = []
    for (d, v, cells) in slices(Sb, 3):
        for comp in king_components_2d(cells):
            full = [tuple(c[:d]) + (v,) + tuple(c[d:]) for c in comp]
            ids = [49 * f[0] + 7 * f[1] + f[2] for f in full]
            G = gram(ids, X3, tp)
            if len(nullspace_exact(G)) > 0:
                blocks.append((d, v, comp))
    # left slope via exact first-order perturbation, right slope at S_after
    keep = [i for i in range(len(Sb)) if i not in free]
    zk = solve_exact([[Gb[i][j] for j in keep] for i in keep], [Kf.one] * len(keep))
    xb = [Kf.zero] * len(Sb)
    for a_, i in enumerate(keep):
        xb[i] = zk[a_]
    consistent = all((sum((Gb[i][j] * xb[j] for j in range(len(Sb)) if not Gb[i][j].is_zero()), Kf.zero) - 1).is_zero()
                     for i in range(len(Sb)))
    mb = sum(xb[1:], xb[0]).inv()
    W1 = [[(dp[adj_count(X3[a], X3[b])] if adj_count(X3[a], X3[b]) is not None else Kf.zero) for b in Sb] for a in Sb]

    def mv(M, v):
        return [sum((M[i][j] * v[j] for j in range(len(v)) if not M[i][j].is_zero()), Kf.zero) for i in range(len(M))]
    W1U = [mv(W1, u) for u in ns]
    W1x = mv(W1, xb)
    A6 = [[sum((ns[i][k] * W1U[j][k] for k in range(len(Sb))), Kf.zero) for j in range(len(ns))] for i in range(len(ns))]
    b6 = [-sum((ns[i][k] * W1x[k] for k in range(len(Sb))), Kf.zero) for i in range(len(ns))]
    cvec = solve_exact(A6, b6)
    z0 = [xb[k] + sum((cvec[i] * ns[i][k] for i in range(len(ns))), Kf.zero) for k in range(len(Sb))]
    p0 = {Sb[k]: z0[k] * mb for k in range(len(Sb))}

    def quad(pp):
        v = Kf.zero
        it = [(x, px) for x, px in pp.items() if not px.is_zero()]
        for x, px in it:
            for y, py in it:
                a = adj_count(X3[x], X3[y])
                if a:
                    v = v + px * py * dp[a]
        return v
    left, right = quad(p0), quad(p)
    check('TMP-16 %s: S_before face consistent with the same m (m continuous), exact slopes %.6f -> %.6f (concave)'
          % (name, float(left), float(right)), consistent and mb == m and (left - right).sign() > 0)
    # C1 left / right
    pl = np.zeros(343)
    pr = np.zeros(343)
    for k_, v in p0.items():
        pl[k_] = float(v)
    for k_, v in p.items():
        pr[k_] = float(v)
    Wf = Wfloat(float(tt), 3)
    pl[pl < 1e-15] = 0.0
    return blocks, float(left), float(right), c1_float(pl, Wf, 3), c1_float(pr, Wf, 3), m


alpha_poly = [Fr(-1), Fr(1), Fr(1), Fr(-1), Fr(1)]
Ka = NF(alpha_poly, 0.660992531890120, 'Qa')
K2 = NF([Fr(-1, 2), Fr(0), Fr(1)], 2 ** -0.5, 'Q2')
sq2 = 2 * K2.t
blk_a, la, ra, c1la, c1ra, ma = junction(Ka, S57, S51, 'alpha (my supports)')
blk_2, l2, r2, c1l2, c1r2, m2 = junction(K2, S51, S45, '1/sqrt2 (my supports)',
                                         ('(209 + 124 sqrt2)/12929', (209 + 124 * sq2) / 12929))
sS51, sS45 = (seat_up[1]['S_after'], seat_up[2]['S_after'])
check('TMP-16 the seat\'s S51 is a subset of S57g and the seat\'s S45 of its S51', set(sS51) <= set(S57)
      and set(sS45) <= set(sS51) and len(sS51) == 51 and len(sS45) == 45)
_ = junction(Ka, S57, sS51, 'alpha (seat supports)')
_ = junction(K2, sS51, sS45, '1/sqrt2 (seat supports)', ('(209 + 124 sqrt2)/12929', (209 + 124 * sq2) / 12929))


def cell_det(comp):
    k = len(comp)
    xs = list(range(2 * k + 3))
    vals = []
    for xv in xs:
        sp = [Fr(1), Fr(xv), Fr(xv * xv)]
        M = [[Fr(0) if adj_count(a, b) is None else sp[adj_count(a, b)] for b in comp] for a in comp]
        A = [list(r_) for r_ in M]
        det = Fr(1)
        for c in range(k):
            pr = next((r_ for r_ in range(c, k) if A[r_][c] != 0), None)
            if pr is None:
                det = Fr(0)
                break
            if pr != c:
                A[c], A[pr] = A[pr], A[c]
                det = -det
            det *= A[c][c]
            for r_ in range(c + 1, k):
                if A[r_][c] != 0:
                    f = A[r_][c] / A[c][c]
                    A[r_] = [u - f * w for u, w in zip(A[r_], A[c])]
        vals.append(det)
    return ptrim(pinterp(xs, vals))


g = [Fr(1), Fr(-1), Fr(-1), Fr(1), Fr(-1)]
gm = [Fr(1), Fr(1), Fr(-1), Fr(-1), Fr(-1)]
check('TMP-16 alpha: the singular slice components of S57 are six 6-cell chains with det g(s)g(-s), g = 1-s-s^2+s^3-s^4',
      len(blk_a) == 6 and all(len(c) == 6 and cell_det(c) == ptrim(pmul(g, gm)) for _, _, c in blk_a))
check('TMP-16 1/sqrt2: the singular slice components of S51 are six 4-cell chains with det exactly 1 - 2s^2',
      len(blk_2) == 6 and all(len(c) == 4 and cell_det(c) == [Fr(1), Fr(0), Fr(-2)] for _, _, c in blk_2))
check('TMP-16 junction slopes match the n = 3 kink claims: alpha %.6f -> %.6f (0.011587 -> 0.009694), 1/sqrt2 %.6f -> %.6f '
      '(0.008710 -> 0.006137)' % (la, ra, l2, r2), abs(la - 0.011587) < 1e-6 and abs(ra - 0.009694) < 1e-6
      and abs(l2 - 0.008710) < 1e-6 and abs(r2 - 0.006137) < 1e-6)
say('   C1 at the junction limit points: alpha %.4f -> %.4f, 1/sqrt2 %.4f -> %.4f' % (c1la, c1ra, c1l2, c1r2))
check('TMP-17 C1 drops at the kinks: alpha 0.2946 -> 0.2394, 1/sqrt2 0.2504 -> 0.1488 (limit points at s*)',
      abs(c1la - 0.2946) < 5e-4 and abs(c1ra - 0.2394) < 5e-4 and abs(c1l2 - 0.2504) < 5e-4 and abs(c1r2 - 0.1488) < 5e-4)
RES['junctions'] = {'alpha': {'slopes': [la, ra], 'C1': [c1la, c1ra], 'm': float(ma)},
                    '1/sqrt2': {'slopes': [l2, r2], 'C1': [c1l2, c1r2], 'm': float(m2)}}

say('')
say('ALL PASS' if not FAIL else 'FAILURES: %s' % FAIL)
say('total time %.0fs' % (time.time() - T0))
(HERE / 'temporal_adv_n3branch.out.txt').write_text('\n'.join(OUT) + '\n')
(HERE / 'temporal_adv_n3branch.json').write_text(json.dumps(RES, indent=1, default=str) + '\n')
