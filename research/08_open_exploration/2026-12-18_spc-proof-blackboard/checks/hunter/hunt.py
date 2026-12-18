#!/usr/bin/env python3
"""Counterexample hunt for the below-product C1 conjecture (SPC) at n = 3 and a given s.

SPC(s): every strict local KKT minimiser p with m(p) <= T(s) = m_1(s) m_2(s) has C1(p) > 0.

Built on research/08_open_exploration/2026-12-18_subproduct-c1-conjecture/checks/spc_test_s.py (same pool families, same
first-improvement full-neighbourhood descent), with these changes:
  * T(s) is read from line.json (m_2 from global multistart, not the S20 branch, which is not global beyond s ~ 0.665);
  * a descent that stalls in the single drop/add/swap neighbourhood tries sampled two-state moves before stopping;
  * more restarts: 16 lowest-C1 and 8 random below-line pool points, each with 4 kicks; extra seeds can be injected
    (supports from other s, the product p1 x p2, codes);
  * FREE descents (no constraint) from the lowest-C1 pool points and the Wave 6 supports, as positive controls;
  * DUAL descents: minimise m subject to C1 <= c0 (c0 = 0 and 0.05) from every FREE end point and pool point with C1 <= c0,
    to measure how far the C1 <= c0 region stays above the line;
  * every accepted point, and every pool point, is recorded as (m, C1, |S|), so the min-C1 envelope by m is reproducible.
Usage: hunt.py out.json s line.json workers seed [extra_seeds.json]
"""
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402

OUT = Path(sys.argv[1])
s = float(sys.argv[2])
LINE = json.loads(Path(sys.argv[3]).read_text())
WORKERS = int(sys.argv[4]) if len(sys.argv) > 4 else 4
SEED = int(sys.argv[5]) if len(sys.argv) > 5 else 1
EXTRA = json.loads(Path(sys.argv[6]).read_text()) if len(sys.argv) > 6 else []

row = LINE[str(round(s, 6))]
M1, M2, T = row['m1'], row['m2'], row['T']
W = hlib.wn(s, 3)
ADJ = hlib.adjn(3)
N = 343
TOL_BELOW = 1e-13          # m <= T + TOL_BELOW counts as on/below the line (the product point itself has m = T)
LAM_TOL = 1e-9


def evaluate(sup):
    r = hlib.kkt(W, sup)
    if r is None:
        return None
    full, m, sup2, sl = r
    return full, m, sup2, sl


def feasible(mode, m, c, lam, c0):
    if lam <= LAM_TOL:
        return False
    if mode == 'sub':
        return m <= T + TOL_BELOW
    if mode == 'dual':
        return c <= c0
    return True


def descend(args):
    """First-improvement descent over single drop/add/swap moves (random order); when stalled, up to n2 sampled two-state
    moves. mode 'free'/'sub' minimise C1; mode 'dual' minimises m subject to C1 <= c0."""
    sup, mode, c0, seed, n2, steps = args
    rng = np.random.default_rng(seed)
    r = evaluate(sup)
    if r is None:
        return None
    full, m, sup, sl = r
    c, lam = hlib.c1(W, ADJ, full), hlib.lam_min(W, full)
    start = (len(sup), m, c, lam)
    if not feasible(mode, m, c, lam, c0):
        return {'start': start, 'end': start, 'steps': 0, 'path': [start], 'end_support': list(sup), 'feasible_start': False,
                'visited': []}
    obj = (lambda m_, c_: m_) if mode == 'dual' else (lambda m_, c_: c_)
    cur = obj(m, c)
    path, seen, visited = [start], {sup}, []
    n_double = 0
    for _ in range(steps):
        inside = list(sup)
        sset = set(sup)
        outside = [j for j in range(N) if j not in sset]
        moves = [(i, None) for i in inside] + [(None, j) for j in outside] + [(i, j) for i in inside for j in outside]
        improved = False
        for k in rng.permutation(len(moves)):
            i, j = moves[k]
            cand = set(sup)
            if i is not None:
                cand.discard(i)
            if j is not None:
                cand.add(j)
            rr = evaluate(cand)
            if rr is None or rr[2] in seen:
                continue
            seen.add(rr[2])
            f2, m2, s2, sl2 = rr
            if mode == 'sub' and m2 > T + TOL_BELOW:
                continue
            c2 = hlib.c1(W, ADJ, f2)
            if mode == 'dual' and c2 > c0:
                continue
            if obj(m2, c2) < cur - (1e-15 if mode == 'dual' else 1e-12):
                lam2 = hlib.lam_min(W, f2)
                if lam2 > LAM_TOL:
                    cur, full, m, sup, sl, c, lam = obj(m2, c2), f2, m2, s2, sl2, c2, lam2
                    path.append((len(sup), m, c, lam))
                    visited.append((m, c, len(sup)))
                    improved = True
                    break
        if not improved and n2:
            sset = set(sup)
            outside = np.array([j for j in range(N) if j not in sset])
            near = outside[np.argsort(sl[outside])[:80]]
            inside = np.array(sup)
            for _t in range(n2):
                kind = rng.integers(3)
                cand = set(sup)
                nd, na = ((2, 2), (1, 2), (2, 1))[kind]
                for i in rng.choice(inside, nd, replace=False):
                    cand.discard(int(i))
                for j in rng.choice(near, na, replace=False):
                    cand.add(int(j))
                rr = evaluate(cand)
                if rr is None or rr[2] in seen:
                    continue
                seen.add(rr[2])
                f2, m2, s2, sl2 = rr
                if mode == 'sub' and m2 > T + TOL_BELOW:
                    continue
                c2 = hlib.c1(W, ADJ, f2)
                if mode == 'dual' and c2 > c0:
                    continue
                if obj(m2, c2) < cur - (1e-15 if mode == 'dual' else 1e-12):
                    lam2 = hlib.lam_min(W, f2)
                    if lam2 > LAM_TOL:
                        cur, full, m, sup, sl, c, lam = obj(m2, c2), f2, m2, s2, sl2, c2, lam2
                        path.append((len(sup), m, c, lam))
                        visited.append((m, c, len(sup)))
                        improved = True
                        n_double += 1
                        break
        if not improved:
            break
    return {'start': start, 'end': (len(sup), m, c, lam), 'steps': len(path) - 1, 'double_moves_used': n_double,
            'path': path, 'end_support': list(sup), 'feasible_start': True, 'visited': visited}


def hop(args):
    """SUB chain: descend, then 4 kicks (3 random swaps from the best end point) each followed by a descent."""
    sup, seed, kicks, n2 = args
    rng = np.random.default_rng(seed + 7919)
    best = descend((sup, 'sub', None, seed, n2, 80))
    if best is None or not best['feasible_start']:
        return best
    allvis = list(best['visited'])
    for kk in range(kicks):
        base = set(best['end_support'])
        for _ in range(3):
            base.discard(int(rng.choice(sorted(base))))
            base.add(int(rng.choice([j for j in range(N) if j not in base])))
        r = evaluate(base)
        if r is None or r[1] > T + TOL_BELOW or hlib.lam_min(W, r[0]) <= LAM_TOL:
            continue
        e = descend((r[2], 'sub', None, seed * 100 + kk, n2, 80))
        if e is None:
            continue
        allvis += e['visited'] + [(e['start'][1], e['start'][2], e['start'][0])]
        if e['end'][2] < best['end'][2]:
            best = e
    best['visited'] = allvis
    return best


def build_pool(rng):
    starts = [rng.dirichlet(np.ones(N), 1024), rng.dirichlet(np.full(N, 0.3), 1024)]
    R = np.zeros((1024, N))
    for b in range(1024):
        R[b, rng.choice(N, rng.integers(30, 141), replace=False)] = 1
    starts.append(R / R.sum(axis=1, keepdims=True))
    rp = evaluate(hlib.S87)
    pstar = rp[0] if rp is not None else np.full(N, 1 / N)
    K = pstar[None, :] * np.exp(rng.uniform(0.3, 2.5, (2048, 1)) * rng.standard_normal((2048, N))) + \
        rng.uniform(0, 3e-3, (2048, 1)) * (rng.random((2048, N)) < 0.06)
    starts.append(K / K.sum(axis=1, keepdims=True))
    P = hlib.fista(W, np.vstack(starts), 4000, 2 * (1 + 2 * s) ** 3)
    sups = [np.flatnonzero(p > 1e-9) for p in P]
    sups += [np.array(e['support']) for e in EXTRA]
    # product p1 x p2 (n = 1 factor on the first coordinate)
    S1, S2 = row['m1_support'], row['m2_support']
    sups.append(np.array(sorted(49 * a + b for a in S1 for b in S2)))
    pool = {}
    for sp in sups:
        r = evaluate(sp)
        if r is None or r[2] in pool:
            continue
        full, m, sup, _ = r
        lam = hlib.lam_min(W, full)
        if lam > LAM_TOL:
            pool[sup] = (m, hlib.c1(W, ADJ, full), lam)
    return pool


if __name__ == '__main__':
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    pool = build_pool(rng)
    below = {k: v for k, v in pool.items() if v[0] <= T + TOL_BELOW}
    prod_sup = tuple(sorted(49 * a + b for a in row['m1_support'] for b in row['m2_support']))
    rprod = evaluate(prod_sup)
    prod_info = None
    if rprod is not None:
        prod_info = {'support': len(rprod[2]), 'm': rprod[1], 'm_minus_T': rprod[1] - T, 'C1': hlib.c1(W, ADJ, rprod[0]),
                     'lambda_min': hlib.lam_min(W, rprod[0]), 'same_support': rprod[2] == prod_sup}
    print('s=%.4f T=%.12f pool %d strict local minima, %d on/below T; pool min C1 all %.5f, below %.5f; product %s (%.0fs)' % (
        s, T, len(pool), len(below), min(v[1] for v in pool.values()), min((v[1] for v in below.values()), default=np.nan),
        prod_info, time.time() - t0), flush=True)
    order_all = sorted(pool.items(), key=lambda kv: kv[1][1])
    order_below = sorted(below.items(), key=lambda kv: kv[1][1])
    sub_starts = [k for k, _ in order_below[:16]]
    rest = [k for k, _ in order_below[16:]]
    if rest:
        pick = rng.choice(len(rest), min(8, len(rest)), replace=False)
        sub_starts += [rest[i] for i in pick]
    free_starts = [hlib.S62, hlib.S65] + [k for k, _ in order_all[:6]]
    ctx = mp.get_context('fork')
    with ctx.Pool(WORKERS) as P:
        free_jobs = P.map_async(descend, [(k, 'free', None, SEED * 1000 + i, 2000, 80) for i, k in enumerate(free_starts)], chunksize=1)
        sub_jobs = P.map_async(hop, [(k, SEED * 2000 + i, 4, 2000) for i, k in enumerate(sub_starts)], chunksize=1)
        free = [e for e in free_jobs.get() if e is not None]
        print('FREE done: ends ' + ', '.join('%.5f@%+.2e' % (e['end'][2], e['end'][1] - T) for e in free) + ' (%.0fs)' % (time.time() - t0), flush=True)
        dual_args = []
        for c0 in (0.0, 0.05):
            srcs = [tuple(e['end_support']) for e in free if e['end'][2] <= c0]
            srcs += [k for k, v in order_all if v[1] <= c0][:6]
            srcs = list(dict.fromkeys(srcs))
            dual_args += [(k, 'dual', c0, SEED * 3000 + 17 * i + int(c0 * 100), 2000, 80) for i, k in enumerate(srcs)]
        dual_jobs = P.map_async(descend, dual_args, chunksize=1)
        sub = [e for e in sub_jobs.get() if e is not None and e.get('feasible_start')]
        dual = [e for e in dual_jobs.get() if e is not None and e.get('feasible_start')]
    pts = [(v[0], v[1], len(k)) for k, v in pool.items()]
    for e in free + sub + dual:
        pts += [tuple(v) for v in e['visited']]
    below_pts = [p for p in pts if p[0] <= T + TOL_BELOW]
    ms = [p[0] for p in pts]
    edges = np.linspace(min(ms), max(ms), 31)
    env = [[float(edges[i]), float(edges[i + 1]), bool(edges[i + 1] <= T),
            float(min((p[1] for p in pts if edges[i] <= p[0] <= edges[i + 1]), default=np.nan))] for i in range(30)]
    best_sub = min(sub, key=lambda e: e['end'][2]) if sub else None
    dual_summary = {}
    for c0 in (0.0, 0.05):
        ds = [e for e in dual if e['path'] and (e['end'][2] <= c0)]
        cand = [e for e in ds if abs(e['end'][2]) <= c0 + 1e-15 or e['end'][2] <= c0]
        if cand:
            b = min(cand, key=lambda e: e['end'][1])
            dual_summary[str(c0)] = {'min_m': b['end'][1], 'm_minus_T': b['end'][1] - T, 'C1': b['end'][2], 'support': b['end'][0],
                                     'lambda_min': b['end'][3], 'S': b['end_support']}
    # also lowest m among all recorded points with C1 <= c0
    for c0 in (0.0, 0.05, 0.1):
        cand = [p for p in pts if p[1] <= c0]
        dual_summary['all_points_C1_le_%s' % c0] = (min(p[0] for p in cand) - T) if cand else None
    log = {'s': s, 'm1': M1, 'm2': M2, 'T': T, 'pool_size': len(pool), 'pool_below_T': len(below), 'product_point': prod_info,
           'pool_min_C1_all': float(order_all[0][1][1]), 'pool_min_C1_below_T': float(order_below[0][1][1]) if order_below else None,
           'free': free, 'sub': sub, 'dual': dual, 'dual_summary': dual_summary,
           'sub_min_C1': best_sub['end'][2] if best_sub else None,
           'sub_best': {'support': best_sub['end'][0], 'm': best_sub['end'][1], 'm_minus_T': best_sub['end'][1] - T,
                        'C1': best_sub['end'][2], 'lambda_min': best_sub['end'][3], 'S': best_sub['end_support']} if best_sub else None,
           'below_points_min_C1': min((p[1] for p in below_pts), default=None),
           'free_min_C1': min((e['end'][2] for e in free), default=None),
           'envelope_min_C1_by_m': env, 'pool_points': [[float(v[0]), float(v[1]), len(k)] for k, v in pool.items()],
           'seconds': round(time.time() - t0)}
    for e in free + sub + dual:
        e['visited'] = len(e['visited'])
    OUT.write_text(json.dumps(log, indent=1, default=float) + '\n')
    print('s=%.4f SUB min C1 below line %s (best %s) | all recorded below-line points min C1 %s | FREE min C1 %s | DUAL %s | %ds' % (
        s, log['sub_min_C1'], {k: v for k, v in (log['sub_best'] or {}).items() if k != 'S'}, log['below_points_min_C1'],
        log['free_min_C1'], {k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk != 'S'})
                             for k, v in dual_summary.items()}, log['seconds']), flush=True)
