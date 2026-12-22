#!/usr/bin/env python3
"""10_pair_edits.py -- exhaustive same-row double free-entry edits around best.

For each assigned RREF row i and each pair of non-pivot (free) columns j1<j2
and each nonzero pair of additive changes (d1,d2) in F_7^2, form the edited
generator, re-RREF, and exact-evaluate if rank 6 and hitting (bad 0/117648).
The base is the current global best (best_known.json / peer w*_state.json).

Split rows across processes with --rows/--name; writes only outputs/<name>_state.json
and outputs/<name>.log.  Improvements are published through the state file and
imported by the order-SA publisher.
"""
import argparse
import glob
import importlib.util
import itertools
import json
import os
import sys
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
os.makedirs(OUT, exist_ok=True)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

BASE_RPHI = 0.8201487036600299


def loadj(p):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return None


def save_state(path, obj):
    tmp = path + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def compact(rec):
    return {
        'K': [[int(x) for x in row] for row in rec['K']],
        'pivots': [int(x) for x in rec['pivots']],
        'rank': int(rec.get('rank', 6)),
        'hit_bad': int(rec.get('hit_bad', 0)),
        'D': int(rec['D']), 'Z': float(rec['Z']), 'E_a': float(rec['E_a']),
        'target': float(rec['target']), 'C_full': float(rec['C_full']),
        'R_phi': float(rec['R_phi']), 'R2': float(rec['R2']),
        'R_J': float(rec['R_J']), 'R_full': float(rec['R_full']),
    }


def load_global_best():
    cands = []
    with open(os.path.join(OUT, 'baseline_best_known.json')) as f:
        cands.append(json.load(f))
    bk = loadj(os.path.join(OUT, 'best_known.json'))
    if bk is not None:
        cands.append(bk)
    for p in sorted(glob.glob(os.path.join(OUT, 'w*_state.json'))):
        d = loadj(p)
        if not isinstance(d, dict):
            continue
        for key in ('best', 'best_n18'):
            r = d.get(key)
            if isinstance(r, dict) and len(r.get('K', [])) == 6 and len(r['K'][0]) == 18 \
                    and 'R_phi' in r and 'D' in r:
                cands.append(r)
        if isinstance(d.get('archive_top'), list):
            for r in d['archive_top'][:12]:
                if isinstance(r, dict) and len(r.get('K', [])) == 6 and len(r['K'][0]) == 18 \
                        and 'R_phi' in r and 'D' in r:
                    cands.append(r)
    b = min(cands, key=lambda r: r['R_phi'])
    return compact(b)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--rows', type=str, default='0,1,2,3,4,5')
    ap.add_argument('--name', type=str, default='w12')
    ap.add_argument('--seconds', type=float, default=240.0)
    ap.add_argument('--role', type=int, default=12)
    args = ap.parse_args()
    for evk in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        os.environ[evk] = '1'
    rows = [int(x) for x in args.rows.split(',') if x.strip() != '']
    state_path = os.path.join(OUT, args.name + '_state.json')
    log_path = os.path.join(OUT, args.name + '.log')
    t_start = time.time()
    deadline = t_start + args.seconds
    counts = Counter()
    logf = open(log_path, 'w')

    def log(msg):
        logf.write(msg + '\n'); logf.flush()

    base = load_global_best()
    best = dict(base)
    best['_origin'] = 'global_at_start'
    rrb = lib.rref_mod7(np.array(base['K'], dtype=np.int64))
    assert rrb is not None
    R0, piv0 = rrb
    free = [j for j in range(18) if j not in set(piv0)]
    log('INIT pair_edits %s rows=%s base R_phi=%.12f D=%d piv=%s free=%s seconds=%.0f' %
        (args.name, rows, base['R_phi'], base['D'], list(piv0), free, args.seconds))
    save_state(state_path, {'role': args.role, 'name': args.name, 'best': best,
                            'best_n18': best, 'archive_top': [best],
                            'counts': dict(counts), 'wall': 0.0, 'complete': False})
    cache = {}
    last_save = time.time()
    completed_rows = []
    try:
        for i in rows:
            if time.time() > deadline:
                break
            trow = time.time()
            for j1, j2 in itertools.combinations(free, 2):
                if time.time() > deadline:
                    break
                a1 = int(R0[i, j1]); a2 = int(R0[i, j2])
                for d1 in range(1, 7):
                    for d2 in range(1, 7):
                        counts['tried'] += 1
                        K2 = R0.copy()
                        K2[i, j1] = (a1 + d1) % 7
                        K2[i, j2] = (a2 + d2) % 7
                        rr = lib.rref_mod7(K2)
                        if rr is None:
                            counts['rankfail'] += 1
                            continue
                        R, piv = rr
                        key = R.astype(np.uint8).tobytes()
                        if key in cache:
                            counts['cached'] += 1
                            if cache[key] is None:
                                counts['hitfail_cached'] += 1
                            continue
                        bad = lib.hitting_bad(R)
                        if bad != 0:
                            cache[key] = None
                            counts['hitfail'] += 1
                            continue
                        D, wt = lib.buildD(R)
                        st = lib.stats_from_D(D, wt)
                        rec = {'K': R, 'pivots': tuple(piv), 'rank': 6, 'hit_bad': 0}
                        rec.update(st)
                        crec = compact(rec)
                        cache[key] = crec
                        counts['valid_evals'] += 1
                        if crec['R_phi'] < best['R_phi'] - 1e-12:
                            crec['_origin'] = '%s:row%d:cols%d,%d:d%d,%d' % (args.name, i, j1, j2, d1, d2)
                            best = crec
                            counts['improvements'] += 1
                            log('*** IMPROVED %s row=%d cols=(%d,%d) d=(%d,%d) R_phi=%.12f D=%d sec=%.1f' %
                                (args.name, i, j1, j2, d1, d2, best['R_phi'], best['D'], time.time() - t_start))
                            save_state(state_path, {'role': args.role, 'name': args.name,
                                                    'best': best, 'best_n18': best,
                                                    'archive_top': [best], 'counts': dict(counts),
                                                    'wall': round(time.time() - t_start, 2),
                                                    'complete': False})
                            last_save = time.time()
                        if time.time() - last_save > 10.0:
                            save_state(state_path, {'role': args.role, 'name': args.name,
                                                    'best': best, 'best_n18': best,
                                                    'archive_top': [best], 'counts': dict(counts),
                                                    'wall': round(time.time() - t_start, 2),
                                                    'complete': False})
                            last_save = time.time()
            if time.time() <= deadline:
                completed_rows.append(i)
                log('ROW DONE %s row=%d tried=%d valid=%d best=%.12f sec=%.1f' %
                    (args.name, i, counts['tried'], counts['valid_evals'], best['R_phi'],
                     time.time() - t_start))
                save_state(state_path, {'role': args.role, 'name': args.name,
                                        'best': best, 'best_n18': best,
                                        'archive_top': [best], 'counts': dict(counts),
                                        'wall': round(time.time() - t_start, 2),
                                        'complete': False})
                last_save = time.time()
    finally:
        state = {'role': args.role, 'name': args.name, 'best': best,
                 'best_n18': best, 'archive_top': [best],
                 'counts': dict(counts), 'completed_rows': completed_rows,
                 'rows_assigned': rows, 'wall': round(time.time() - t_start, 2),
                 'complete': True}
        save_state(state_path, state)
        log('DONE pair_edits %s best=%.12f D=%s tried=%d valid=%d rows_done=%s sec=%.1f' %
            (args.name, best['R_phi'], best['D'], counts['tried'],
             counts['valid_evals'], completed_rows, time.time() - t_start))
        logf.close()


if __name__ == '__main__':
    main()
