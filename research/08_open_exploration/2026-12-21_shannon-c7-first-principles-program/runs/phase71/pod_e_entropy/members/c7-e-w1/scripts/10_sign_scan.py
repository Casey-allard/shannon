#!/usr/bin/env python3
"""10_sign_scan.py -- exhaustive safe coordinate sign flips (singles + pairs),
hitting-checked single column scalings, and optional random heavy sign flips
around the current best n18 record.  Writes outputs/w18_state.json / w18.log.
"""
import argparse
import glob
import importlib.util
import itertools
import json
import os
import random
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


def loadj(p):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return None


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
    return compact(min(cands, key=lambda r: r['R_phi']))


def save_state(path, obj):
    tmp = path + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds', type=float, default=240.0)
    ap.add_argument('--name', type=str, default='w18')
    ap.add_argument('--seed', type=int, default=2026127122)
    ap.add_argument('--random', type=int, default=400)
    args = ap.parse_args()
    for evk in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        os.environ[evk] = '1'
    state_path = os.path.join(OUT, args.name + '_state.json')
    log_path = os.path.join(OUT, args.name + '.log')
    rng = random.Random(args.seed)
    t_start = time.time()
    deadline = t_start + args.seconds
    counts = Counter()
    logf = open(log_path, 'w')

    def log(msg):
        logf.write(msg + '\n'); logf.flush()

    base = load_global_best()
    best = dict(base)
    R0 = np.array(base['K'], dtype=np.int64) % 7
    log('INIT sign_scan %s base R_phi=%.12f D=%d R2=%.12f' %
        (args.name, base['R_phi'], base['D'], base['R2']))
    save_state(state_path, {'role': 18, 'best': best, 'best_n18': best,
                            'archive_top': [best], 'counts': dict(counts),
                            'wall': 0.0, 'complete': False})

    def consider(K, tag, safe_ok=False):
        nonlocal best
        counts['tried'] += 1
        rr = lib.rref_mod7(K)
        if rr is None:
            counts['rankfail'] += 1
            return None
        R, piv = rr
        if not safe_ok:
            bad = lib.hitting_bad(R)
            if bad != 0:
                counts['hitfail'] += 1
                return None
        D, wt = lib.buildD(R)
        st = lib.stats_from_D(D, wt)
        rec = {'K': R, 'pivots': tuple(piv), 'rank': 6, 'hit_bad': 0}
        rec.update(st)
        crec = compact(rec)
        counts['valid_evals'] += 1
        if crec['R_phi'] < best['R_phi'] - 1e-12:
            crec['_origin'] = tag
            best = crec
            counts['improvements'] += 1
            log('*** IMPROVED %s tag=%s R_phi=%.12f D=%d sec=%.1f' %
                (args.name, tag, best['R_phi'], best['D'], time.time() - t_start))
            save_state(state_path, {'role': 18, 'best': best, 'best_n18': best,
                                    'archive_top': [best], 'counts': dict(counts),
                                    'wall': round(time.time() - t_start, 2),
                                    'complete': False})
        return crec

    last_save = time.time()
    try:
        # Phase 1: single and pair coordinate sign flips (hitting-safe).
        for j in range(18):
            if time.time() > deadline:
                break
            K = R0.copy(); K[:, j] = (-K[:, j]) % 7
            consider(K, 'sign1:%d' % j, safe_ok=True)
        log('SINGLE SIGNS done tried=%d valid=%d best=%.12f sec=%.1f' %
            (counts['tried'], counts['valid_evals'], best['R_phi'], time.time() - t_start))
        for j1, j2 in itertools.combinations(range(18), 2):
            if time.time() > deadline:
                break
            K = R0.copy()
            K[:, j1] = (-K[:, j1]) % 7
            K[:, j2] = (-K[:, j2]) % 7
            consider(K, 'sign2:%d,%d' % (j1, j2), safe_ok=True)
        log('PAIR SIGNS done tried=%d valid=%d best=%.12f sec=%.1f' %
            (counts['tried'], counts['valid_evals'], best['R_phi'], time.time() - t_start))
        # Phase 2: single hitting-checked column scalings a in {2,3,4,5}.
        for j in range(18):
            for a in (2, 3, 4, 5):
                if time.time() > deadline:
                    break
                K = R0.copy(); K[:, j] = (a * K[:, j]) % 7
                consider(K, 'scale:%d,%d' % (j, a), safe_ok=False)
        log('SCALES done tried=%d valid=%d best=%.12f sec=%.1f' %
            (counts['tried'], counts['valid_evals'], best['R_phi'], time.time() - t_start))
        # Phase 3: random higher-weight sign flips (3..8 columns).
        for t in range(args.random):
            if time.time() > deadline:
                break
            k = rng.choice([3, 4, 5, 6, 8, 10])
            js = rng.sample(range(18), k)
            K = R0.copy()
            for j in js:
                K[:, j] = (-K[:, j]) % 7
            consider(K, 'signk:%d:%s' % (k, ','.join(map(str, js))), safe_ok=True)
            if time.time() - last_save > 10.0:
                save_state(state_path, {'role': 18, 'best': best, 'best_n18': best,
                                        'archive_top': [best], 'counts': dict(counts),
                                        'wall': round(time.time() - t_start, 2),
                                        'complete': False})
                last_save = time.time()
    finally:
        state = {'role': 18, 'best': best, 'best_n18': best,
                 'archive_top': [best], 'counts': dict(counts),
                 'wall': round(time.time() - t_start, 2), 'complete': True}
        save_state(state_path, state)
        log('DONE sign_scan %s best=%.12f D=%s tried=%d valid=%d sec=%.1f' %
            (args.name, best['R_phi'], best['D'], counts['tried'],
             counts['valid_evals'], time.time() - t_start))
        logf.close()


if __name__ == '__main__':
    main()
