#!/usr/bin/env python3
"""TEMPORAL seat, task 4: where do the lowest known branches of m_n(s), n = 1, 2, 3, change structure on (u1, 1)?
Prediction from the run-length lemma: a branch whose minimisers contain k-runs must restructure at or before
sigma_k = 1/(2cos(pi/(k+1))) (1/sqrt3 for k = 5, 1/phi for k = 4, 1/sqrt2 for k = 3).

n = 1  exact (enumeration of supports; closed forms; one-sided slopes).
n = 2  the lowest branch is followed in steps of 5e-4 (active-set KKT warm start + second-order check; descent along
       negative curvature when a point is a saddle) and checked every 5e-3 against 512-start multistart; every event
       (support change, loss of strictness, switch to a lower branch) is located by bisection to ~1e-12 and identified
       EXACTLY: the event equation is a determinant identity over Q[s]
         weight i -> 0      :  det(W_SS with column i replaced by 1) = 0
         slack of y -> 0    :  det(W_SS + 1 w_y^T) - 2 det(W_SS) = 0          (w_y = row y of W restricted to S)
         loss of strictness :  det(W_SS) = 0
         branch crossing    :  det W_A (det(W_B+J) - det W_B) - det W_B (det(W_A+J) - det W_A) = 0
       (m_S = det W_SS / (det(W_SS + J) - det W_SS), from det(W + u v^T) = det W + v^T adj(W) u).
       The irreducible factor vanishing at the bisected value is reported, with its real root, and compared with the
       ladder values.  One-sided slopes m'(s*-), m'(s*+) = p^T W'(s*) p on each side (Danskin) decide kink / no kink.
n = 3  see temporal_kinks_n3.py (p*'s branch both ways from s = 3/5) and temporal_golden_exact.py (the 1/phi junction).
Output: temporal_kinks.out.txt (stdout) and temporal_kinks.json.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from temporal_lib import (U1, PHI_INV, Wn, dWn, fista_batch, kkt, lam_min_KT, local_min_from, run_profile,  # noqa: E402
                          states, sigma, c1)

rng = np.random.default_rng(4)
_sh = HERE / 'temporal_shapes2d.json'
SHAPES = [r for r in json.loads(_sh.read_text())['partA'] if r['threshold']] if _sh.exists() else []
s_ = sp.symbols('s')
R = sp.QQ[s_]
LADDER = {k: sp.Poly(sp.minimal_polynomial(1 / (2 * sp.cos(sp.pi / (k + 1))), s_), s_).monic() for k in range(2, 8)}
OUT = HERE / 'temporal_kinks.json'
JSON = {'n1': {}, 'n2_events': [], 'n3_events': [], 'n2_track': [], 'n3_track': []}


# ------------------------------------------------------------------------------------------------ helpers
def valid(p, W, tol=1e-12):
    """Strict local minimiser test: KKT (weights > 0, off-support slacks >= 0) and W_SS positive definite (for a KKT
    point this is equivalent to lam_min(K_T) > 0, seat file Lemma 2; W_SS's own eigenvalue is used because
    lam_min(K_T) also tends to 0 when a weight tends to 0, which would mislabel weight events as degeneracies)."""
    if p is None:
        return False
    S = np.flatnonzero(p > 0)
    m = p @ W @ p
    sl = W @ p - m
    sl[S] = np.inf
    if sl.min() < -tol:
        return False
    return len(S) == 1 or np.linalg.eigvalsh(W[np.ix_(S, S)])[0] > 1e-12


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


def robust_local_min(W, x0, rounds=60, iters=3000):
    """FISTA + active-set KKT; accept when valid() (KKT and W_SS PD); otherwise step along the negative direction of
    K_T (alternating signs) and repeat.  Returns p or None."""
    x = x0.copy()
    for k in range(rounds):
        xb, _ = fista_batch(W, x[None, :], iters)
        r = kkt(W, np.flatnonzero(xb[0] > 1e-10))
        if r is None:
            x = np.abs(xb[0] + 1e-4 * rng.random(len(x)))
            x /= x.sum()
            continue
        p = r[0]
        if valid(p, W):
            return p
        lm, v = lam_min_KT(p, W)
        Sx = np.flatnonzero(p > 0)
        d = np.zeros(len(p))
        d[Sx] = v * (1 if k % 2 == 0 else -1)
        neg = d < 0
        tmax = np.min(p[neg] / -d[neg]) if neg.any() else 1.0
        x = np.maximum(p + 0.5 * tmax * d, 0) + 1e-8 * rng.random(len(p))
        x /= x.sum()
    return None


def strict_min_near(S, W):
    """Strict local minimiser reached from support S: KKT refine, then descend if needed."""
    r = kkt(W, S)
    if r is not None and valid(r[0], W):
        return r[0]
    x = np.zeros(len(W))
    x[list(S)] = 1.0 / len(S)
    return robust_local_min(W, x)


def Wsym(S, n):
    X = states(n)
    rows = []
    for i in S:
        row = []
        for j in S:
            w, ok = 0, True
            for u, v in zip(X[i], X[j]):
                d = (u - v) % 7
                if d in (1, 6):
                    w += 1
                elif d:
                    ok = False
                    break
            row.append(R.convert(s_ ** w) if ok else R.zero)
        rows.append(row)
    return rows


def det_rows(rows):
    k = len(rows)
    return sp.Poly(R.to_sympy(DomainMatrix([list(r) for r in rows], (k, k), R).det()), s_)


def event_poly(kind, S, n, extra=None):
    S = sorted(S)
    M = Wsym(S, n)
    if kind == 'strictness':
        return det_rows(M)
    if kind == 'weight':
        i = S.index(extra)
        M2 = [list(r) for r in M]
        for a in range(len(S)):
            M2[a][i] = R.one
        return det_rows(M2)
    if kind == 'slack':
        X = states(n)
        wy = []
        for j in S:
            w, ok = 0, True
            for u, v in zip(X[extra], X[j]):
                d = (u - v) % 7
                if d in (1, 6):
                    w += 1
                elif d:
                    ok = False
                    break
            wy.append(R.convert(s_ ** w) if ok else R.zero)
        M2 = [[M[a][b] + wy[b] for b in range(len(S))] for a in range(len(S))]
        return det_rows(M2) - 2 * det_rows(M)
    raise ValueError(kind)


def crossing_poly(SA, SB, n):
    MA, MB = Wsym(sorted(SA), n), Wsym(sorted(SB), n)
    dA, dB = det_rows(MA), det_rows(MB)
    dAJ = det_rows([[e + R.one for e in r] for r in MA])
    dBJ = det_rows([[e + R.one for e in r] for r in MB])
    return dA * (dBJ - dB) - dB * (dAJ - dA)


def identify(P, s_num, window=2e-6):
    """Irreducible factor of P with a real root within `window` of s_num; returns (root, factor, ladder name)."""
    best = None
    for fac, _ in sp.factor_list(P.as_expr())[1]:
        fp = sp.Poly(fac, s_)
        for r in fp.real_roots():
            v = float(sp.N(r, 30))
            if abs(v - s_num) < window and (best is None or abs(v - s_num) < abs(best[0] - s_num)):
                best = (v, fp)
    if best is None:
        return None
    name = 'new'
    mon = best[1].monic()
    for k, L in LADDER.items():
        if mon == L:
            name = 'ladder sigma_%d' % k
    return best[0], str(best[1].as_expr()), name, best[1].degree()


def slope(p, s, n):
    return float(p @ dWn(s, n) @ p)


def bisect_validity(S_left, s_lo, s_hi, n, iters=45):
    """Largest s in [s_lo, s_hi] where the KKT point on support S_left is still a strict local minimiser."""
    for _ in range(iters):
        mid = (s_lo + s_hi) / 2
        p = solve_on(S_left, Wn(mid, n))
        if p is not None and valid(p, Wn(mid, n)):
            s_lo = mid
        else:
            s_hi = mid
    return s_lo, s_hi


def classify_failure(S, s, n):
    """At s just beyond validity: which condition fails for the KKT point on S (weight, slack, or W_SS not PD)?"""
    W = Wn(s, n)
    Sx = sorted(S)
    try:
        z = np.linalg.solve(W[np.ix_(Sx, Sx)], np.ones(len(Sx)))
    except np.linalg.LinAlgError:
        return 'strictness', None
    if np.linalg.eigvalsh(W[np.ix_(Sx, Sx)])[0] <= 1e-12:
        return 'strictness', None
    p = np.zeros(len(W))
    p[Sx] = z / z.sum()
    if (z <= 0).any():
        return 'weight', Sx[int(np.argmin(z))]
    m = 1 / z.sum()
    sl = W @ p - m
    sl[Sx] = np.inf
    if sl.min() < 0:
        return 'slack', int(np.argmin(sl))
    return 'unclassified', None


def canon_n2(S):
    """Canonical form of a support of C7^2 under the 392-element symmetry group (dihedral x dihedral x swap)."""
    pts = [(i // 7, i % 7) for i in S]
    best = None
    for sw in (False, True):
        for ra in (1, -1):
            for rb in (1, -1):
                for ta in range(7):
                    for tb in range(7):
                        q = []
                        for a, b in pts:
                            if sw:
                                a, b = b, a
                            q.append(((ra * a + ta) % 7) * 7 + (rb * b + tb) % 7)
                        key = tuple(sorted(q))
                        if best is None or key < best:
                            best = key
    return best


# ------------------------------------------------------------------------------------------------ n = 1
print('=== n = 1 (exact)')
m41 = (s_ ** 2 - s_ - 1) / (s_ ** 2 + s_ - 5)
m211 = (s_ + 1) / (2 * (s_ + 2))
munif = (1 + 2 * s_) / 7
phi_inv = (sp.sqrt(5) - 1) / 2
u1 = 1 / (2 * sp.cos(sp.pi / 7))
sl_l = sp.diff(m41, s_).subs(s_, phi_inv)
sl_r = sp.diff(m211, s_).subs(s_, phi_inv)
sl_u_l = sp.diff(munif, s_)
sl_u_r = sp.diff(m41, s_).subs(s_, u1)
print('  m1 = (1+2s)/7 on [0,u1]; (s^2-s-1)/(s^2+s-5) [4-run + 1] on [u1, 1/phi]; (s+1)/(2(s+2)) [2+1+1] on [1/phi, 1]')
print('  continuity at u1: %s ; at 1/phi: %s' % (sp.nsimplify(sp.simplify(m41.subs(s_, u1) - munif.subs(s_, u1))) == 0,
                                                   sp.simplify(m41.subs(s_, phi_inv) - m211.subs(s_, phi_inv)) == 0))
print('  slopes at u1: left %.6f right %.6f ; at 1/phi: left %.6f (= %s) right %.6f (= %s)' %
      (float(sl_u_l), float(sp.N(sl_u_r)), float(sp.N(sl_l)), sp.radsimp(sp.simplify(sl_l)), float(sp.N(sl_r)), sp.radsimp(sp.simplify(sl_r))))
for name, val in (('1/sqrt3', 1 / sp.sqrt(3)), ('1/sqrt2', 1 / sp.sqrt(2))):
    print('  at %s the n=1 optimum is %s (no event: no 5-runs or 3-runs in the n = 1 optimum)' %
          (name, '4-run + 1' if float(val) < float(PHI_INV) else '2+1+1'))
JSON['n1'] = {'kinks': ['u1', '1/phi'], 'slope_left_1/phi': float(sp.N(sl_l)), 'slope_right_1/phi': float(sp.N(sl_r)),
              'slope_left_u1': float(sl_u_l), 'slope_right_u1': float(sp.N(sl_u_r))}


# ------------------------------------------------------------------------------------------------ n = 2 and n = 3
def multistart(W, n, starts=512, iters=2500):
    N = len(W)
    P0 = np.vstack([rng.dirichlet(np.ones(N), starts // 2), rng.dirichlet(np.full(N, 0.3), starts // 2)])
    X, fx = fista_batch(W, P0, iters)
    best = None
    for b in np.argsort(fx)[:60]:
        r = kkt(W, np.flatnonzero(X[b] > 1e-10))
        if r is not None and valid(r[0], W) and (best is None or r[1] < best[1] - 1e-15):
            best = r
    return best


def continue_branch(S, s_from, s_to, n, step):
    """Follow the strict local minimiser on support S from s_from to s_to; every time the current support stops being a
    strict local minimiser, locate the event by bisection, classify it and restart from the new strict minimiser."""
    events = []
    s = s_from
    while s < s_to - 1e-13:
        s_next = min(round(s + step, 12), s_to)
        W = Wn(s_next, n)
        q = solve_on(S, W)
        if q is not None and valid(q, W):
            s = s_next
            continue
        lo, hi = bisect_validity(S, s, s_next, n)
        s_ev = (lo + hi) / 2
        kind, who = classify_failure(S, hi, n)
        p_left = solve_on(S, Wn(lo, n))
        if kind == 'strictness':
            # degenerate point: descend from it along +- the soft direction (the null vector at the event)
            Wh = Wn(min(hi + 1e-7, s_to), n)
            ph = solve_on(S, Wh)
            ph = p_left if ph is None else ph
            _, v = lam_min_KT(ph, Wh)
            Sx = np.flatnonzero(ph > 0)
            cands = []
            for sign in (1, -1):
                d = np.zeros(len(ph))
                d[Sx] = sign * v
                neg = d < 0
                tmax = np.min(ph[neg] / -d[neg]) if neg.any() else 1.0
                x0 = np.maximum(ph + 0.5 * tmax * d, 0) + 1e-9
                r = robust_local_min(Wh, x0 / x0.sum())
                if r is not None:
                    cands.append(r)
            p_right = min(cands, key=lambda x: x @ Wh @ x) if cands else None
            hi = min(hi + 1e-7, s_to)
        else:
            start = [i for i in S if i != who] if kind == 'weight' else list(S)
            p_right = strict_min_near(start, Wn(hi, n))
        if p_right is None:
            r = multistart(Wn(hi, n), n, starts=1024)
            p_right = None if r is None else r[0]
        if p_right is None:
            events.append({'s_event': s_ev, 'type': kind, 'state': who, 'support_before': len(S), 'support_after': None,
                           'm_left': float(p_left @ Wn(lo, n) @ p_left), 'm_right': None, 'slope_left': slope(p_left, lo, n),
                           'slope_right': None, 'S_before': list(S), 'S_after': None,
                           'max_run_before': run_profile(S, n)[1], 'max_run_after': None, 'note': 'no continuation found'})
            return S, events, False
        S_new = tuple(np.flatnonzero(p_right > 0).tolist())
        events.append({'s_event': s_ev, 'type': kind, 'state': who, 'support_before': len(S),
                       'support_after': len(S_new), 'm_left': float(p_left @ Wn(lo, n) @ p_left),
                       'm_right': float(p_right @ Wn(hi, n) @ p_right), 'slope_left': slope(p_left, lo, n),
                       'slope_right': slope(p_right, hi, n), 'S_before': list(S), 'S_after': list(S_new),
                       'max_run_before': run_profile(S, n)[1], 'max_run_after': run_profile(S_new, n)[1]})
        S = S_new
        s = hi
    return S, events, True


def report_events(n, events, key):
    print('  %d events' % len(events))
    for ev in events:
        idn = None
        if n == 2:
            try:
                if ev['type'] == 'crossing':
                    P = crossing_poly(ev['S_before'], ev['S_after'], n)
                else:
                    P = event_poly(ev['type'], ev['S_before'], n, ev['state'])
                idn = identify(P, ev['s_event'])
            except Exception as e:  # noqa: BLE001  (identification is best effort; the failure is recorded)
                idn = ('identification failed: %s' % type(e).__name__,)
        else:
            near = [(k, sigma(k)) for k in range(2, 7) if abs(sigma(k) - ev['s_event']) < 1e-9]
            shp = [r for r in SHAPES if abs(r['threshold'] - ev['s_event']) < 1e-9]
            if near:
                idn = ('numerical (n = 3): equals ladder value sigma_%d to 1e-9' % near[0][0],)
            elif shp:
                idn = ('numerical (n = 3): equals the 2D-shape threshold root of %s to 1e-9' % shp[0]['factor'],)
            else:
                idn = ('numerical (n = 3): no ladder value or 2D-shape threshold (<= 6 cells) within 1e-9',)
        ev['identified'] = idn
        kink = ev['slope_right'] is not None and abs(ev['slope_left'] - ev['slope_right']) > 1e-7
        ev['kink'] = bool(kink)
        print('  s* = %.12f  %-10s |S| %3d -> %3d  max run %d -> %d  m %.12f / %.12f  slopes %.6f / %.6f  kink=%s' %
              (ev['s_event'], ev['type'], ev['support_before'], ev['support_after'] or -1, ev['max_run_before'], ev['max_run_after'] or -1,
               ev['m_left'], ev['m_right'] or float('nan'), ev['slope_left'], ev['slope_right'] or float('nan'), kink))
        if idn and len(idn) == 4:
            print('        exact: root %.15f of %s  (degree %d)  -> %s' % (idn[0], idn[1], idn[3], idn[2]))
        else:
            print('        %s' % (idn,))
        JSON[key].append(ev)


print('\n=== n = 2: lowest branch from u1 to 0.9995: multistart at every 5e-4 plus warm continuation')
grid = [round(U1 + 2e-4 + 0.0005 * j, 10) for j in range(0, 890) if U1 + 2e-4 + 0.0005 * j < 0.9996]
best_prev, S_prev, s_prev = None, None, None
ev2 = []
for sv in grid:
    W = Wn(sv, 2)
    cands = []
    r = multistart(W, 2, starts=256, iters=2000)
    if r is not None:
        cands.append(r[0])
    if S_prev is not None:
        q = strict_min_near(S_prev, W)
        if q is not None:
            cands.append(q)
    p = min(cands, key=lambda x: x @ W @ x)
    S = tuple(np.flatnonzero(p > 0).tolist())
    if S_prev is not None and canon_n2(S) != canon_n2(S_prev):
        # continuous continuation of S_prev through the interval?
        S_end, evs, _ = continue_branch(S_prev, s_prev, sv, 2, 1e-5)
        q = solve_on(S_end, W)
        if q is not None and valid(q, W) and canon_n2(S_end) == canon_n2(S) and abs(q @ W @ q - p @ W @ p) < 1e-13:
            ev2 += evs
        else:
            # a jump to a different branch: locate the crossing of m along the two branches
            ev2 += evs
            SA = S_end
            lo, hi = s_prev, sv
            for _ in range(48):
                mid = (lo + hi) / 2
                Wm = Wn(mid, 2)
                pa, pb = solve_on(SA, Wm), solve_on(S, Wm)
                ma = pa @ Wm @ pa if (pa is not None and valid(pa, Wm)) else np.inf
                mb = pb @ Wm @ pb if (pb is not None and valid(pb, Wm)) else np.inf
                lo, hi = (mid, hi) if ma <= mb else (lo, mid)
            pa, pb = solve_on(SA, Wn(lo, 2)), solve_on(S, Wn(hi, 2))
            ev2.append({'s_event': (lo + hi) / 2, 'type': 'crossing', 'state': None, 'support_before': len(SA),
                        'support_after': len(S), 'm_left': float(pa @ Wn(lo, 2) @ pa), 'm_right': float(pb @ Wn(hi, 2) @ pb),
                        'slope_left': slope(pa, lo, 2), 'slope_right': slope(pb, hi, 2), 'S_before': list(SA),
                        'S_after': list(S), 'max_run_before': run_profile(SA, 2)[1], 'max_run_after': run_profile(S, 2)[1]})
    if len(JSON['n2_track']) == 0 or sv - JSON['n2_track'][-1]['s'] > 0.0049:
        JSON['n2_track'].append({'s': sv, 'm': float(p @ W @ p), 'support': len(S), 'max_run': run_profile(S, 2)[1]})
    S_prev, s_prev = S, sv
report_events(2, ev2, 'n2_events')
print('\n(n = 3 is in temporal_kinks_n3.py: p*\'s branch followed both ways from s = 3/5 with strictly continuous continuation.)')
OUT.write_text(json.dumps(JSON, indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else (int(o) if isinstance(o, np.integer) else str(o))) + '\n')
