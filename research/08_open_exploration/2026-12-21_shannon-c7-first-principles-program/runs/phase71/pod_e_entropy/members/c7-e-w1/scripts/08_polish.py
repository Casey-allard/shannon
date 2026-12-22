#!/usr/bin/env python3
"""08_polish.py -- exhaustive deterministic neighborhood polish (Phase71 w1).

On the current best n18 record:
  * every single-entry RREF edit on non-pivot columns (6 rows x free cols x 6);
  * every single column shear (18*17*6 = 1836);
  * order moves: all single column swaps (153), all column insert/move (306),
    all contiguous segment reversals of length >= 2 (153).
Any improving feasible neighbor is adopted and the whole neighborhood is
repeated until a deterministic local optimum.  Artifacts are written only in
this member directory; improvements are published through outputs/w11_state.json
and picked up by the order-SA/direct workers (no direct best_known writes).
"""
import glob
import importlib.util
import json
import os
import sys
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
if HERE not in sys.path:
    sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)


def compact(rec, rank=6, hit_bad=0):
    return {
        'K': [[int(x) for x in row] for row in rec['K']],
        'pivots': [int(x) for x in rec.get('pivots', [])],
        'rank': int(rank), 'hit_bad': int(hit_bad),
        'D': int(rec['D']), 'Z': float(rec['Z']), 'E_a': float(rec['E_a']),
        'target': float(rec['target']), 'C_full': float(rec['C_full']),
        'R_phi': float(rec['R_phi']), 'R2': float(rec['R2']),
        'R_J': float(rec['R_J']), 'R_full': float(rec['R_full']),
    }


def eval_neighbor(K, cache):
    rr = lib.rref_mod7(K)
    if rr is None:
        return None, 'rankfail'
    R, piv = rr
    key = R.astype(np.uint8).tobytes()
    if key in cache:
        return cache[key], 'cached'
    bad = lib.hitting_bad(R)
    if bad != 0:
        cache[key] = None
        return None, 'hitfail'
    D, wt = lib.buildD(R)
    st = lib.stats_from_D(D, wt)
    rec = {'K': R, 'pivots': piv, 'rank': 6, 'hit_bad': 0}
    rec.update(st)
    crec = compact(rec)
    cache[key] = crec
    return crec, 'feasible'


def eval_order(base_K, D, wt, perm, cache):
    """Column permutation is hitting-safe; get full stats directly from D permuted."""
    K2 = base_K[:, perm]
    rr = lib.rref_mod7(K2)
    if rr is None:
        return None
    R, piv = rr
    key = R.astype(np.uint8).tobytes()
    if key in cache:
        return cache[key]
    st = lib.stats_from_D(D[:, perm], wt)
    rec = {'K': R, 'pivots': piv, 'rank': 6, 'hit_bad': 0}
    rec.update(st)
    crec = compact(rec)
    cache[key] = crec
    return crec



STATE_PATH = os.path.join(OUT, 'w11_state.json')


def _jsan(v):
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, dict):
        return {k: _jsan(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsan(x) for x in v]
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating,)):
        return float(v)
    return v


def save_state(obj):
    tmp = STATE_PATH + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as f:
        json.dump(_jsan(obj), f)
    os.replace(tmp, STATE_PATH)


def load_global_best(cur):
    """Reload best_known.json and all peer state files; return best full record."""
    best = cur
    cands = []
    try:
        with open(os.path.join(OUT, 'best_known.json')) as f:
            cands.append(json.load(f))
    except Exception:
        pass
    for p in sorted(glob.glob(os.path.join(OUT, 'w*_state.json'))):
        if os.path.basename(p) == os.path.basename(STATE_PATH):
            continue
        try:
            with open(p) as f:
                d = json.load(f)
            for key in ('best', 'best_n18'):
                if isinstance(d.get(key), dict):
                    cands.append(d[key])
            if isinstance(d.get('archive_top'), list):
                cands.extend(d['archive_top'][:10])
        except Exception:
            continue
    for c in cands:
        if len(c.get('K', [])) != 6 or len(c['K'][0]) != 18:
            continue
        if all(k in c for k in ('R_phi', 'D', 'R2', 'R_J', 'R_full', 'E_a', 'target', 'Z', 'C_full')):
            if c['R_phi'] < best['R_phi'] - 1e-13:
                best = compact(c)
    return best


def main():
    with open(os.path.join(OUT, 'best_known.json')) as f:
        bk = json.load(f)
    cur = compact(bk)
    cur['K'] = np.array(cur['K'], dtype=np.int64) % 7
    start_rphi = cur['R_phi']
    t_start = time.time()
    cache = {}
    report = {
        'input_R_phi': start_rphi, 'input_D': cur['D'],
        'max_rounds': 8, 'rounds': [], 'ordered_improvements': [],
        'final_R_phi': start_rphi, 'improved': False, 'counts': {},
    }
    logf = open(os.path.join(OUT, '08_polish.log'), 'w')

    def log(s):
        logf.write(s + '\n'); logf.flush()

    def adopt_best(before, best_rec, tag):
        nonlocal cur
        if best_rec is not None and best_rec['R_phi'] < before['R_phi'] - 1e-12:
            cur = dict(best_rec)
            cur['K'] = np.array(best_rec['K'], dtype=np.int64) % 7
            report['ordered_improvements'].append({
                'tag': tag, 'R_phi': best_rec['R_phi'], 'D': best_rec['D'],
                'K': best_rec['K'], 'pivots': best_rec['pivots'],
            })
            save_state({'role': 11, 'best': cur, 'best_n18': cur,
                        'archive_top': [cur], 'counts': dict(report.get('counts', {})),
                        'round': rnd, 'wall': round(time.time() - t_start, 2),
                        'complete': False})
            log('*** POLISH IMPROVED %s R_phi=%.12f D=%d' % (tag, cur['R_phi'], cur['D']))
            return True
        return False

    for rnd in range(1, 9):
        t_round = time.time()
        gb = load_global_best(cur)
        if gb['R_phi'] < cur['R_phi'] - 1e-13:
            cur = dict(gb)
            cur['K'] = np.array(gb['K'], dtype=np.int64) % 7
            log('*** PEER GLOBAL BEST accepted round %d R_phi=%.12f D=%d' %
                (rnd, cur['R_phi'], cur['D']))
        K0 = cur['K'].copy()
        rnd_rec = {'round': rnd, 'start_R_phi': cur['R_phi'], 'phases': {}}
        log('ROUND %d start R_phi=%.12f D=%d' % (rnd, cur['R_phi'], cur['D']))
        improved_any = False

        # ---- order moves (safe, full stats from permuted D) ----
        D0, wt0 = lib.buildD(K0)
        order_cache = {}
        phases = [
            ('order_swaps', None),
            ('order_insertions', None),
            ('order_reversals', None),
        ]
        for pname, _ in phases:
            t0 = time.time()
            cnt = Counter()
            best = None
            best_tag = None
            if pname == 'order_swaps':
                moves = []
                for i in range(18):
                    for j in range(i + 1, 18):
                        p = list(range(18)); p[i], p[j] = p[j], p[i]
                        moves.append((p, (i, j)))
            elif pname == 'order_insertions':
                moves = []
                for i in range(18):
                    for j in range(18):
                        if i == j:
                            continue
                        p = list(range(18)); v = p.pop(i); p.insert(j, v)
                        moves.append((p, (i, j)))
            else:
                moves = []
                for i in range(18):
                    for j in range(i + 1, 18):
                        p = list(range(18)); p[i:j + 1] = p[i:j + 1][::-1]
                        moves.append((p, (i, j)))
            for p, tag in moves:
                cnt['trials'] += 1
                rec = eval_order(K0, D0, wt0, p, order_cache)
                if rec is None:
                    cnt['rankfail'] += 1
                    continue
                cnt['feasible'] += 1
                if best is None or rec['R_phi'] < best['R_phi']:
                    best = rec; best_tag = tag
            rnd_rec['phases'][pname] = {
                'counts': dict(cnt), 'best_R_phi': None if best is None else best['R_phi'],
                'best_move': list(best_tag) if best_tag is not None else None,
                'seconds': round(time.time() - t0, 3),
            }
            log(' %s trials=%d feasible=%d best=%s sec=%.2f' %
                (pname, cnt['trials'], cnt['feasible'],
                 None if best is None else round(best['R_phi'], 12), time.time() - t0))
            if best is not None and best['R_phi'] < cur['R_phi'] - 1e-12:
                improved_any |= adopt_best(cur, best, 'round%d:%s:%s' % (rnd, pname, best_tag))
                break
        if improved_any:
            rnd_rec['seconds'] = round(time.time() - t_round, 3)
            report['rounds'].append(rnd_rec)
            continue

        # ---- single-entry RREF edits (free/non-pivot columns only) ----
        t0 = time.time()
        cnt = Counter(); best = None; best_tag = None
        rr0 = lib.rref_mod7(K0)
        pivot0 = set(rr0[1]) if rr0 is not None else set()
        free_cols = [j for j in range(18) if j not in pivot0]
        for i in range(6):
            for j in free_cols:
                old = int(K0[i, j])
                for v in range(7):
                    if v == old:
                        continue
                    K2 = K0.copy(); K2[i, j] = v
                    cnt['trials'] += 1
                    rec, status = eval_neighbor(K2, cache)
                    cnt[status] += 1
                    if rec is not None and (best is None or rec['R_phi'] < best['R_phi']):
                        best = rec; best_tag = (i, j, old, v)
        rnd_rec['phases']['single_entry'] = {
            'counts': dict(cnt), 'best_R_phi': None if best is None else best['R_phi'],
            'best_move': list(best_tag) if best_tag is not None else None,
            'seconds': round(time.time() - t0, 3),
        }
        log(' single_entry trials=%d feasible=%d best=%s sec=%.2f' %
            (cnt['trials'], cnt['feasible'],
             None if best is None else round(best['R_phi'], 12), time.time() - t0))
        if best is not None and best['R_phi'] < cur['R_phi'] - 1e-12:
            improved_any |= adopt_best(cur, best, 'round%d:single_entry:%s' % (rnd, (best_tag,)))
            rnd_rec['seconds'] = round(time.time() - t_round, 3)
            report['rounds'].append(rnd_rec)
            continue

        # ---- all single column shears K[:,j] += a*K[:,k] ----
        t0 = time.time()
        cnt = Counter(); best = None; best_tag = None
        for j in range(18):
            for k in range(18):
                if j == k:
                    continue
                for a in range(1, 7):
                    K2 = K0.copy()
                    K2[:, j] = (K2[:, j] + a * K2[:, k]) % 7
                    cnt['trials'] += 1
                    rec, status = eval_neighbor(K2, cache)
                    cnt[status] += 1
                    if rec is not None and (best is None or rec['R_phi'] < best['R_phi']):
                        best = rec; best_tag = (j, k, a)
        rnd_rec['phases']['single_column_shear'] = {
            'counts': dict(cnt), 'best_R_phi': None if best is None else best['R_phi'],
            'best_move': list(best_tag) if best_tag is not None else None,
            'seconds': round(time.time() - t0, 3),
        }
        log(' single_column_shear trials=%d feasible=%d best=%s sec=%.2f' %
            (cnt['trials'], cnt['feasible'],
             None if best is None else round(best['R_phi'], 12), time.time() - t0))
        if best is not None and best['R_phi'] < cur['R_phi'] - 1e-12:
            improved_any |= adopt_best(cur, best, 'round%d:single_shear:%s' % (rnd, (best_tag,)))
            rnd_rec['seconds'] = round(time.time() - t_round, 3)
            report['rounds'].append(rnd_rec)
            continue

        rnd_rec['seconds'] = round(time.time() - t_round, 3)
        report['rounds'].append(rnd_rec)
        if not improved_any:
            break

    report['final_R_phi'] = cur['R_phi']
    report['final_D'] = cur['D']
    report['improved'] = bool(cur['R_phi'] < start_rphi - 1e-12)
    report['final_K'] = cur['K'].tolist()
    report['final_pivots'] = cur['pivots']
    report['wall_s'] = round(time.time() - t_start, 3)
    with open(os.path.join(OUT, '08_polish.json'), 'w') as f:
        json.dump(report, f, indent=1)
    save_state({'role': 11, 'best': cur, 'best_n18': cur,
                'archive_top': [cur], 'counts': {},
                'rounds': report['rounds'], 'wall': report['wall_s'],
                'complete': True})
    log('DONE polish best=%.12f D=%d improved=%s wall=%.2f' %
        (cur['R_phi'], cur['D'], report['improved'], time.time() - t_start))
    logf.close()
    print('POLISH DONE best', repr(cur['R_phi']), 'D', cur['D'],
          'improved', report['improved'], 'wall', round(time.time() - t_start, 2))


if __name__ == '__main__':
    main()
