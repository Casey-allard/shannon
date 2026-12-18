#!/usr/bin/env python3
"""TEMPORAL seat, task 4 at n = 3: follow p*'s branch (the lowest known n = 3 branch near s = 3/5) in both directions
from s = 3/5 with strictly continuous continuation, and record every structural event.

Continuation rule (so that m stays continuous across weight and slack events):
  weight event (a weight reaches 0)      -> drop exactly that state;
  slack event (an outside slack reaches 0) -> add exactly that state;
  the new support's KKT point must be a strict local minimiser just past the event (KKT + W_SS positive definite),
  otherwise the event is flagged and the general fallback (active set + descent) is used;
  strictness event (W_SS becomes singular: a k-run reaches sigma_k, or another principal block degenerates)
                                          -> descend from the degenerate point along +- its soft direction.
Each event is located by bisection (to ~1e-12 in s); for strictness events the binding principal block is reported
(the smallest-threshold king component among the 2D slices and the runs), and the location is compared with the ladder
values and the <= 6-cell 2D thresholds of temporal_shapes2d.json.  One-sided slopes m'(s+-) = p^T W'(s) p (Danskin).
Upward: s = 3/5 -> 0.85; downward: s = 3/5 -> u1 + 6e-4.  Output: temporal_kinks_n3.out.txt / .json.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from temporal_lib import U1, Wn, c1, dWn, fista_batch, kkt, lam_min_KT, run_profile, sigma  # noqa: E402

rng = np.random.default_rng(7)
N = 3
SHAPES = [r for r in json.loads((HERE / 'temporal_shapes2d.json').read_text())['partA'] if r['threshold']]
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]


def solve_on(S, W):
    S = np.array(sorted(S))
    try:
        z = np.linalg.solve(W[np.ix_(S, S)], np.ones(len(S)))
    except np.linalg.LinAlgError:
        return None
    if z.sum() <= 0 or z.min() <= 0:
        return None
    p = np.zeros(len(W))
    p[S] = z / z.sum()
    return p


def valid(p, W, tol=1e-12):
    if p is None:
        return False
    S = np.flatnonzero(p > 0)
    sl = W @ p - p @ W @ p
    sl[S] = np.inf
    return sl.min() >= -tol and np.linalg.eigvalsh(W[np.ix_(S, S)])[0] > 1e-12


def failure(S, s):
    W = Wn(s, N)
    Sx = sorted(S)
    if np.linalg.eigvalsh(W[np.ix_(Sx, Sx)])[0] <= 1e-12:
        return 'strictness', None
    z = np.linalg.solve(W[np.ix_(Sx, Sx)], np.ones(len(Sx)))
    if (z <= 0).any():
        return 'weight', Sx[int(np.argmin(z))]
    p = np.zeros(343)
    p[Sx] = z / z.sum()
    sl = W @ p - 1 / z.sum()
    sl[Sx] = np.inf
    if sl.min() < 0:
        return 'slack', int(np.argmin(sl))
    return 'unclassified', None


def robust_local_min(W, x0, rounds=60):
    x = x0.copy()
    for k in range(rounds):
        xb, _ = fista_batch(W, x[None, :], 3000)
        r = kkt(W, np.flatnonzero(xb[0] > 1e-10))
        if r is None:
            x = np.abs(xb[0] + 1e-4 * rng.random(343))
            x /= x.sum()
            continue
        p = r[0]
        if valid(p, W):
            return p
        _, v = lam_min_KT(p, W)
        Sx = np.flatnonzero(p > 0)
        d = np.zeros(343)
        d[Sx] = v * (1 if k % 2 == 0 else -1)
        neg = d < 0
        tmax = np.min(p[neg] / -d[neg]) if neg.any() else 1.0
        x = np.maximum(p + 0.5 * tmax * d, 0) + 1e-8 * rng.random(343)
        x /= x.sum()
    return None


def binding_block(S, s):
    """Smallest PD threshold among the runs and the 2D-slice king components of S (numerical bisection)."""
    import itertools
    X = list(itertools.product(range(7), repeat=3))
    pts = [X[i] for i in S]
    best = (np.inf, None)
    for fix in range(3):
        for v in range(7):
            cells = [tuple(c for j, c in enumerate(x) if j != fix) for x in pts if x[fix] == v]
            seen = set()
            for c in cells:
                if c in seen:
                    continue
                comp, stack = [], [c]
                seen.add(c)
                while stack:
                    a = stack.pop()
                    comp.append(a)
                    for d in cells:
                        if d not in seen and min((a[0] - d[0]) % 7, (d[0] - a[0]) % 7) <= 1 and min((a[1] - d[1]) % 7, (d[1] - a[1]) % 7) <= 1:
                            seen.add(d)
                            stack.append(d)
                if len(comp) < 2:
                    continue
                def Wc(sv):
                    k = len(comp)
                    M = np.zeros((k, k))
                    for i1, (a1, b1) in enumerate(comp):
                        for i2, (a2, b2) in enumerate(comp):
                            da, db = min((a1 - a2) % 7, (a2 - a1) % 7), min((b1 - b2) % 7, (b2 - b1) % 7)
                            if da <= 1 and db <= 1:
                                M[i1, i2] = sv ** (da + db)
                    return M
                lo, hi = 0.0, 1.0000001
                if np.linalg.eigvalsh(Wc(hi))[0] > 0:
                    continue
                for _ in range(55):
                    mid = (lo + hi) / 2
                    lo, hi = (mid, hi) if np.linalg.eigvalsh(Wc(mid))[0] > 0 else (lo, mid)
                if lo < best[0]:
                    best = (lo, (fix, v, len(comp)))
    return best


def bisect(S, s_ok, s_bad, iters=50):
    for _ in range(iters):
        mid = (s_ok + s_bad) / 2
        if valid(solve_on(S, Wn(mid, N)), Wn(mid, N)):
            s_ok = mid
        else:
            s_bad = mid
    return s_ok, s_bad


def follow(S, s_from, s_to, step):
    events, track = [], []
    S = tuple(sorted(S))
    s = s_from
    sgn = 1 if s_to > s_from else -1
    while (s_to - s) * sgn > 1e-13:
        g = np.floor(s / step + 1e-9) * step if sgn > 0 else np.ceil(s / step - 1e-9) * step   # stay on the step grid
        s_next = round(g + sgn * step, 10)
        if (s_next - s_to) * sgn > 0:
            s_next = s_to
        W = Wn(s_next, N)
        q = solve_on(S, W)
        if valid(q, W):
            s = s_next
            row = {'s': s, 'm': float(q @ W @ q), 'support': len(S), 'max_run': run_profile(S, N)[1]}
            if abs(s / 0.0025 - round(s / 0.0025)) < 1e-6:
                row['C1'] = c1(q, W, N)
            track.append(row)
            continue
        ok, bad = bisect(S, s, s_next)
        kind, who = failure(S, bad)
        p_ok = solve_on(S, Wn(ok, N))
        if kind == 'strictness':          # evaluate the continuation clearly past the degeneracy
            bad = bad + sgn * 1e-6
        Wb = Wn(bad, N)
        cont = True
        if kind == 'weight':
            S_new = tuple(i for i in S if i != who)
            p_new = solve_on(S_new, Wb)
        elif kind == 'slack':
            S_new = tuple(sorted(S + (who,)))
            p_new = solve_on(S_new, Wb)
        else:
            p_new = None
        offset_used = 0.0
        if not valid(p_new, Wb):
            cont = kind not in ('weight', 'slack')
            # strictness (or a failed simple continuation): descend along +- the soft direction from the degenerate
            # point, evaluated past the event at increasing offsets until a strict local minimiser is reached
            p_new = None
            for off in ((0.0, 1e-5, 1e-4, 5e-4) if kind != 'strictness' else (1e-5, 1e-4, 5e-4)):
                sb = bad + sgn * off
                Wb2 = Wn(sb, N)
                ph = solve_on(S, Wb2)
                ph = p_ok if ph is None else ph
                _, v = lam_min_KT(ph, Wb2)
                Sx = np.flatnonzero(ph > 0)
                cands = []
                for sign in (1, -1):
                    d = np.zeros(343)
                    d[Sx] = sign * v
                    neg = d < 0
                    tmax = np.min(ph[neg] / -d[neg]) if neg.any() else 1.0
                    x0 = np.maximum(ph + 0.5 * tmax * d, 0) + 1e-9
                    r = robust_local_min(Wb2, x0 / x0.sum())
                    if r is not None:
                        cands.append(r)
                if cands:
                    p_new = min(cands, key=lambda x: x @ Wb2 @ x)
                    bad, Wb, offset_used = sb, Wb2, off
                    break
            if p_new is None:
                events.append({'s_event': (ok + bad) / 2, 'type': kind, 'note': 'no continuation found'})
                return S, events, track, False
        S_new = tuple(np.flatnonzero(p_new > 0).tolist())
        ev = {'s_event': ok, 'type': kind, 'state': who, 'continuous_rule': cont, 'continuation_offset': offset_used,
              'support_before': len(S), 'support_after': len(S_new),
              'max_run_before': run_profile(S, N)[1], 'max_run_after': run_profile(S_new, N)[1],
              'm_ok_side': float(p_ok @ Wn(ok, N) @ p_ok), 'm_new_side': float(p_new @ Wb @ p_new),
              'slope_ok_side': float(p_ok @ dWn(ok, N) @ p_ok), 'slope_new_side': float(p_new @ dWn(bad, N) @ p_new),
              'C1_ok_side': c1(p_ok, Wn(ok, N), N), 'C1_new_side': c1(p_new, Wb, N),
              'S_before': [int(i) for i in S], 'S_after': [int(i) for i in S_new]}
        if kind == 'strictness':
            bb = binding_block(S, ok)
            ev['binding_block_threshold'] = bb[0]
            ev['binding_block'] = bb[1]
        near = [k for k in range(2, 7) if abs(sigma(k) - ev['s_event']) < 1e-9]
        shp = [r['factor'] for r in SHAPES if abs(r['threshold'] - ev['s_event']) < 1e-9]
        ev['identified'] = ('ladder sigma_%d' % near[0]) if near else (('2D threshold, root of ' + shp[0]) if shp else None)
        events.append(ev)
        S = S_new
        s = bad
    return S, events, track, True


def show(ev):
    if 'support_before' not in ev:
        print('  s* = %.12f  %s: %s' % (ev['s_event'], ev['type'], ev.get('note')))
        return
    kink = abs(ev['slope_ok_side'] - ev['slope_new_side']) > 1e-7
    jump = abs(ev['m_ok_side'] - ev['m_new_side']) > 1e-9
    print('  s* = %.12f %-10s |S| %3d -> %3d  max run %d -> %d  m %.12f -> %.12f%s  slopes %.6f -> %.6f%s  C1 %.4f -> %.4f  %s%s' %
          (ev['s_event'], ev['type'], ev['support_before'], ev['support_after'], ev['max_run_before'], ev['max_run_after'],
           ev['m_ok_side'], ev['m_new_side'], ' (JUMP)' if jump else '', ev['slope_ok_side'], ev['slope_new_side'],
           ' (kink)' if kink else '', ev['C1_ok_side'], ev['C1_new_side'], ev['identified'] or '',
           ('  binding block threshold %.10f at %s' % (ev['binding_block_threshold'], ev['binding_block'])) if 'binding_block' in ev else ''))
    ev['kink'] = bool(kink)
    ev['jump'] = bool(jump)


out = {}
p0 = kkt(Wn(0.6, N), S87)[0]
assert len(np.flatnonzero(p0 > 0)) == 87
for name, s_to in (('up', 0.85), ('down', U1 + 6e-4)):
    print('=== %s from s = 3/5 to %.6f' % (name, s_to), flush=True)
    S_end, evs, track, ok = follow(np.flatnonzero(p0 > 0), 0.6, s_to, 0.0005)
    for ev in evs:
        if name == 'up' or ev.get('type') == 'strictness' or 'support_before' not in ev or abs(ev['m_ok_side'] - ev['m_new_side']) > 1e-9:
            show(ev)
        else:
            show_quiet = ev
            ev['kink'] = bool(abs(ev['slope_ok_side'] - ev['slope_new_side']) > 1e-7)
            ev['jump'] = False
    kinds = {}
    for ev in evs:
        kinds[ev.get('type')] = kinds.get(ev.get('type'), 0) + 1
    print('  %d events %s; jumps (non-simple continuations): %d; reached the end: %s; final support %d' %
          (len(evs), kinds, sum(1 for e in evs if e.get('jump')), ok, len(S_end)), flush=True)
    out[name] = {'events': evs, 'track': track}
prof = json.loads((HERE.parent.parent / '2026-12-18_s-profiles/checks/profiles.json').read_text())['rows']
print('\nfollowed branch vs the s-profiles best m3 (diff = followed - profile; negative means the followed branch is lower):')
allt = sorted(out['down']['track'] + out['up']['track'], key=lambda r: r['s'])
for r in prof:
    near = [x for x in allt if abs(x['s'] - r['s']) < 1e-7]
    if near:
        x = min(near, key=lambda y: abs(y['s'] - r['s']))
        print('  s=%.4f followed(s=%.4f) m=%.10f |S|=%3d max run %d | profile m3=%.10f (%s)  diff %+.2e' %
              (r['s'], x['s'], x['m'], x['support'], x['max_run'], r['m3'], r['m3_source'], x['m'] - r['m3']))
c1s = [(r['s'], r['C1']) for r in allt if 'C1' in r]
print('\nC1 along the followed branch (every 0.0025): min %.6f at s = %.4f, max %.6f; all positive: %s' %
      (min(c for _, c in c1s), min(c1s, key=lambda t: t[1])[0], max(c for _, c in c1s), all(c > 0 for _, c in c1s)))
# crossing with the uniform maximum code (m = 1/33, feasible for every s because W_CC = I on an independent set)
Sfin = [int(i) for i in out['up']['events'][-1]['S_after']]
lo, hi = 0.75, 0.85
for _ in range(60):
    mid = (lo + hi) / 2
    q = solve_on(Sfin, Wn(mid, N))
    lo, hi = (mid, hi) if q @ Wn(mid, N) @ q < 1 / 33 else (lo, mid)
q = solve_on(Sfin, Wn(lo, N))
print('the %d-state branch meets m = 1/33 (uniform 33-code) at s = %.12f (slope there %.6f vs 0 for the code)' %
      (len(Sfin), (lo + hi) / 2, q @ dWn(lo, N) @ q))
out['code_crossing'] = (lo + hi) / 2
out['C1_track'] = c1s
(HERE / 'temporal_kinks_n3.json').write_text(json.dumps(out, indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else (int(o) if isinstance(o, np.integer) else str(o))) + '\n')
