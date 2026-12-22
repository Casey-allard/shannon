#!/usr/bin/env python3
"""05_lift_peers.py -- Phase71 w1 peer-factor lifter.

Monitors Phase71 pod-E sibling outputs (read-only) and the archived Phase69 w1
n15 archive for n15 rank-5 candidates; lifts each
new factor to n18 by K18 = block_diag(K15[:, order], line(1,2,3)); exact full
n18 evaluation then publication if it improves the global best-known record.

This is a read-only monitor of ../c7-e-w1/outputs; it writes only this member's
outputs (w9_state.json, w9.log, and best_known.json when genuinely improved).
"""
import argparse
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
os.makedirs(OUT, exist_ok=True)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

WATCH_DIRS = []
_memb = os.path.normpath(os.path.join(ROOT, '..'))
for _d in sorted(glob.glob(os.path.join(_memb, '*', 'outputs'))):
    if os.path.normpath(_d) != os.path.normpath(OUT):
        WATCH_DIRS.append(_d)
_p69 = os.path.normpath(os.path.join(ROOT, '..', '..', '..', '..', 'phase69',
                                     'pod_e_entropy', 'members', 'c7-e-w1', 'outputs'))
if os.path.isdir(_p69):
    WATCH_DIRS.append(_p69)
BEST_PATH = os.path.join(OUT, 'best_known.json')
BASELINE = 0.8201487036600299
STATE_PATH = os.path.join(OUT, 'w9_state.json')
LOG_PATH = os.path.join(OUT, 'w9.log')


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


def scan_candidates(obj, out, depth=0):
    """Recursively collect dict entries that look like an n15 factor record."""
    if depth > 8:
        return
    if isinstance(obj, dict):
        key = obj.get('key')
        order = obj.get('order')
        if isinstance(key, str):
            try:
                key = json.loads(key)
            except Exception:
                key = None
        if (isinstance(key, list) and len(key) == 5
                and all(isinstance(r, list) and len(r) == 15 for r in key)
                and isinstance(order, list) and len(order) == 15):
            try:
                out.append({
                    'key': [[int(x) % 7 for x in r] for r in key],
                    'order': [int(x) for x in order],
                    'R_phi_reported': obj.get('R_phi'),
                    'D_reported': obj.get('D'),
                    'tag': obj.get('tag'),
                })
            except Exception:
                pass
        for v in obj.values():
            scan_candidates(v, out, depth + 1)
    elif isinstance(obj, list):
        for v in obj:
            scan_candidates(v, out, depth + 1)


def load_best_known():
    try:
        with open(BEST_PATH) as f:
            d = json.load(f)
        if len(d.get('K', [])) == 6 and 'R_phi' in d:
            return d
    except Exception:
        pass
    return None


def write_best_if_improved(crec):
    # Phase71: do not write best_known.json from the lifter; the publisher
    # order-SA worker imports this worker's w9_state.json and publishes.
    return crec


def worker(seconds):
    t_start = time.time()
    deadline = t_start + seconds
    counts = Counter()
    logf = open(LOG_PATH, 'w')

    def log(msg):
        logf.write(msg + '\n'); logf.flush()

    with open(os.path.join(OUT, 'baseline_best_known.json')) as f:
        baseK = json.load(f)['K']
    rec = lib.evaluate(np.array(baseK, dtype=np.int64))
    assert rec is not None
    best = compact(rec)
    assert abs(best['R_phi'] - BASELINE) < 1e-12
    seen = set()
    file_sigs = {}
    archive = [best]
    log('INIT lift monitor role=9 best=%.12f D=%d watching=%s' % (best['R_phi'], best['D'], WATCH_DIRS))
    save_state(STATE_PATH, {'role': 9, 'best': best, 'best_n18': best,
                            'archive_top': archive, 'counts': dict(counts),
                            'wall': 0.0, 'complete': False})
    last_save = time.time()
    try:
        while time.time() < deadline:
            counts['polls'] += 1
            ck = load_best_known()
            if ck is not None and ck['R_phi'] < best['R_phi'] - 1e-12:
                best = compact(ck)
                log('*** FILE BEST accepted R_phi=%.12f D=%d' % (best['R_phi'], best['D']))
                archive.insert(0, best)
            # Read all watched peer json files; ignore partial writes; cache by mtime.
            files = []
            for wd in WATCH_DIRS:
                files.extend(sorted(glob.glob(os.path.join(wd, '*.json'))))
            for path in files:
                try:
                    st = os.stat(path)
                except OSError:
                    continue
                if st.st_size == 0:
                    continue
                fsig = (int(st.st_mtime_ns), int(st.st_size))
                if file_sigs.get(path) == fsig:
                    continue
                file_sigs[path] = fsig
                try:
                    with open(path) as f:
                        obj = json.load(f)
                except Exception:
                    continue
                cands = []
                scan_candidates(obj, cands)
                for cand in cands:
                    sig = tuple(sum(cand['key'], [])) + (tuple(cand['order']),)
                    if sig in seen:
                        continue
                    seen.add(sig)
                    counts['candidates_seen'] += 1
                    kk = np.array(cand['key'], dtype=np.int64) % 7
                    oo = cand['order']
                    if sorted(oo) != list(range(15)):
                        counts['bad_order'] += 1
                        continue
                    K15o = kk[:, oo] % 7
                    K18 = np.zeros((6, 18), dtype=np.int64)
                    K18[:5, :15] = K15o
                    K18[5, 15:] = [1, 2, 3]
                    counts['lifts_attempted'] += 1
                    rr = lib.rref_mod7(K18)
                    if rr is None:
                        continue
                    bad = lib.hitting_bad(rr[0])
                    if bad != 0:
                        counts['lift_hitfail'] += 1
                        log('REJECT peer candidate bad=%d' % bad)
                        continue
                    D, wt = lib.buildD(rr[0])
                    stf = lib.stats_from_D(D, wt)
                    crec = {'K': [[int(x) for x in row] for row in rr[0]],
                            'pivots': [int(x) for x in rr[1]], 'rank': 6, 'hit_bad': 0}
                    crec.update(stf)
                    crec = compact(crec)
                    counts['valid_lifts'] += 1
                    archive.append(crec)
                    archive.sort(key=lambda r: r['R_phi'])
                    archive = archive[:40]
                    if crec['R_phi'] < best['R_phi'] - 1e-12:
                        best = crec
                        counts['improvements'] += 1
                        log('*** LIFT IMPROVED file=%s factor_reported=%s n18_Rphi=%.12f D=%d wall=%.1f' %
                            (os.path.basename(path), cand['R_phi_reported'], best['R_phi'],
                             best['D'], time.time() - t_start))
                        write_best_if_improved(best)
                        save_state(STATE_PATH, {'role': 9, 'best': best, 'best_n18': best,
                                                'archive_top': archive, 'counts': dict(counts),
                                                'wall': round(time.time() - t_start, 2),
                                                'complete': False})
                        last_save = time.time()
            if time.time() - last_save > 10.0:
                save_state(STATE_PATH, {'role': 9, 'best': best, 'best_n18': best,
                                        'archive_top': archive, 'counts': dict(counts),
                                        'wall': round(time.time() - t_start, 2),
                                        'complete': False})
                last_save = time.time()
            time.sleep(1.0)
    finally:
        state = {'role': 9, 'best': best, 'best_n18': best,
                 'archive_top': archive[:80], 'counts': dict(counts),
                 'wall': round(time.time() - t_start, 2), 'complete': True}
        save_state(STATE_PATH, state)
        log('DONE lift monitor role=9 best=%.12f D=%s polls=%d cands=%d valid_lifts=%d impr=%d sec=%.1f' %
            (best['R_phi'], best['D'], counts['polls'], counts['candidates_seen'],
             counts['valid_lifts'], counts['improvements'], time.time() - t_start))
        logf.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds', type=float, default=360.0)
    args = ap.parse_args()
    for evk in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        os.environ[evk] = '1'
    worker(args.seconds)


if __name__ == '__main__':
    main()
