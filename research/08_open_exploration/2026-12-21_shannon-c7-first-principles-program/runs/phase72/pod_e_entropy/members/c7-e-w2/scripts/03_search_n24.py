#!/usr/bin/env python3
"""03_search_n24.py -- Phase72 w2 deep multi-start n24 rank8 search driver.

Roles (each run as its own process, checkpoint outputs/w<role>_state.json):
 0 anneal_new_low   : SA around best n24 (low T, RREF edits/shears/swaps/row moves/crossover)
 1 anneal_new_mid   : SA around best n24 (medium/high T, wide moves + repairs)
 2 anneal_mixseeds  : multi-seed SA from baseline + archive/peers
 3 evolution        : archive/crossover-driven evolutionary SA
 4 order            : exhaustive single swap/insert/reverse order neighborhood of the
                      baseline D, then coordinate-order SA; rebuilds on new best bases
 5 coupling_C       : anneal over the hitting-safe block-triangular family
                      K(C)=[[A,0],[C,B]] (A=baseline K18, B=K6min, C 2x12 free)
 6 deterministic    : exhaustive single-entry RREF edits then single column shears
 7 peer_lift_wide   : poll peer outputs, lift n18/n21/n15/n12/n6 factor records into
                      n24 products, plus wide-kick random restarts with bad-count repair

Run: pinned python -B -W error scripts/03_search_n24.py --seconds 360 --tag phase72w2
"""
import argparse
import glob
import importlib.util
import json
import math
import multiprocessing as mp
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
spec = importlib.util.spec_from_file_location('n24lib', os.path.join(HERE, 'n24_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
from baseline_payload import K24, R_PHI_PINNED

BASELINE = np.array(K24, dtype=np.int64) % 7
BASELINE_RPHI = R_PHI_PINNED
BASELINE_R2 = 0.6929631464546269
MEMBERS = os.path.normpath(os.path.join(ROOT, '..'))
OWN_NAME = os.path.basename(ROOT)
REQ_METRICS = ('D', 'Z', 'E_a', 'target', 'C_full', 'R_phi', 'R2', 'R_J', 'R_full', 'HminusL')
BEST_PATH = os.path.join(OUT, 'best_known.json')

K18BASE = BASELINE[:6, :18].copy()
K6MIN = BASELINE[6:, 18:].copy()
K9 = np.array([[1, 0, 4, 3, 5, 1, 0, 6, 0],
               [0, 1, 2, 0, 0, 4, 0, 5, 3],
               [0, 0, 0, 0, 0, 0, 1, 2, 3]], dtype=np.int64)
K15 = np.array([[1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
                [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
                [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
                [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
                [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3]], dtype=np.int64)
K12 = np.array([[1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
                [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
                [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
                [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0]], dtype=np.int64)
LINE = np.array([[1, 2, 3]], dtype=np.int64)

MIX_LOW = [('single', .16), ('double', .14), ('triple', .10), ('multi', .08),
           ('shear', .14), ('multi_shear', .08), ('swap', .04), ('perm', .01),
           ('row_sparse_add', .12), ('row_replace', .03), ('crossover', .04),
           ('couple_single', .04), ('couple_multi', .02)]
MIX_MID = [('single', .08), ('double', .10), ('triple', .12), ('multi', .14),
           ('shear', .10), ('multi_shear', .10), ('swap', .03), ('perm', .01),
           ('row_sparse_add', .10), ('row_replace', .05), ('crossover', .07),
           ('couple_single', .06), ('couple_multi', .04)]
MIX_MIX = [('single', .10), ('double', .12), ('triple', .10), ('multi', .10),
           ('shear', .08), ('multi_shear', .06), ('swap', .03), ('perm', .01),
           ('row_sparse_add', .12), ('row_replace', .08), ('crossover', .12),
           ('couple_single', .05), ('couple_multi', .03)]
MIX_EVO = [('crossover', .26), ('row_replace', .14), ('row_sparse_add', .12),
           ('multi', .12), ('double', .08), ('single', .04), ('triple', .04),
           ('shear', .06), ('multi_shear', .04), ('couple_single', .04),
           ('couple_multi', .02), ('swap', .02), ('perm', .02)]


def bdiag(mats):
    tr = sum(m.shape[0] for m in mats)
    tc = sum(m.shape[1] for m in mats)
    K = np.zeros((tr, tc), dtype=np.int64)
    r = c = 0
    for m in mats:
        K[r:r + m.shape[0], c:c + m.shape[1]] = m
        r += m.shape[0]
        c += m.shape[1]
    return K


def compact(rec):
    return {
        'K': [[int(x) for x in row] for row in rec['K']],
        'pivots': [int(x) for x in rec['pivots']],
        'rank': int(rec.get('rank', 8)),
        'hit_bad': int(rec.get('hit_bad', 0)),
        'D': int(rec['D']), 'Z': float(rec['Z']), 'E_a': float(rec['E_a']),
        'target': float(rec['target']), 'C_full': float(rec['C_full']),
        'R_phi': float(rec['R_phi']), 'R2': float(rec['R2']),
        'R_J': float(rec['R_J']), 'R_full': float(rec['R_full']),
        'HminusL': float(rec.get('HminusL', 0.0)),
    }


def save_state(path, obj):
    tmp = path + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def read_json(path):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception:
        return None


def kk_of(rec):
    return tuple(int(x) for row in rec['K'] for x in row)


def add_to_archive(archive, crec, cap=3, maxlen=70):
    kk = kk_of(crec)
    for idx, r in enumerate(archive):
        if kk_of(r) == kk:
            if crec['R_phi'] < r['R_phi'] - 1e-14:
                archive[idx] = crec
            break
    else:
        archive.append(crec)
    archive.sort(key=lambda r: r['R_phi'])
    counts = {}
    out = []
    for r in archive:
        key = (r['D'], round(r['R_phi'], 8))
        counts[key] = counts.get(key, 0) + 1
        if counts[key] <= cap:
            out.append(r)
        if len(out) >= maxlen:
            break
    return out


def is_block_rec(rec):
    K = rec.get('K')
    if not (isinstance(K, list) and len(K) == 8 and all(isinstance(r, list) and len(r) == 24 for r in K)):
        return False
    try:
        return all(k in rec for k in REQ_METRICS)
    except Exception:
        return False


def normalize_record(rec, ev=None):
    """Validate a record dict with a K; evaluate if metrics missing/invalid."""
    if not isinstance(rec, dict):
        return None
    K = rec.get('K')
    if not (isinstance(K, list) and len(K) == 8 and all(isinstance(r, list) and len(r) == 24 for r in K)):
        return None
    try:
        Karr = np.array([[int(x) % 7 for x in row] for row in K], dtype=np.int64)
    except Exception:
        return None
    if is_block_rec(rec):
        try:
            out = {
                'K': [[int(x) for x in row] for row in K],
                'pivots': [int(x) for x in rec.get('pivots', [])],
                'rank': 8, 'hit_bad': 0,
                **{k: float(rec[k]) for k in REQ_METRICS},
            }
            return out
        except Exception:
            pass
    if ev is None:
        return None
    try:
        return ev.eval_trusted(Karr)
    except Exception:
        return None


class Ev24:
    def __init__(self):
        self.cache = {}
        self.counts = Counter()

    def calc(self, R, piv, bad=0):
        D, wt = lib.buildD(R)
        st = lib.stats_from_D(D, wt)
        if st is None:
            return None
        rec = {'K': R, 'pivots': tuple(piv), 'rank': 8, 'hit_bad': bad}
        rec.update(st)
        return rec

    def eval_trusted(self, K):
        """Evaluate a known-hitting matrix (skips brute hitting)."""
        rr = lib.rref_mod7(K)
        if rr is None:
            return None
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        if key in self.cache:
            v = self.cache[key]
            return v if isinstance(v, dict) else None
        rec = self.calc(R, piv, 0)
        if rec is None:
            return None
        self.cache[key] = rec
        self.counts['valid_unique'] += 1
        return rec

    def eval_check(self, K):
        """Full check: RREF, hitting test, then exact metrics; caches failures."""
        rr = lib.rref_mod7(K)
        if rr is None:
            return None, 'rankfail'
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        if key in self.cache:
            v = self.cache[key]
            if isinstance(v, dict):
                return v, 'cached'
            return None, 'hitfail_cached'
        bad = lib.hitting_bad(R)
        if bad != 0:
            self.cache[key] = False
            return None, 'hitfail', bad
        rec = self.calc(R, piv, 0)
        if rec is None:
            return None, 'rankfail'
        self.cache[key] = rec
        self.counts['valid_unique'] += 1
        return rec, 'ok'


def propose(cur, archive, rng, mix, nr=8, nc=24):
    """Generic move on an RREF (nr x nc) generator matrix."""
    u = rng.random()
    acc = 0.0
    name = mix[-1][0]
    for nm, w in mix:
        acc += w
        if u < acc:
            name = nm
            break
    K = cur.copy()
    safe = False
    if name == 'single':
        i = rng.randrange(nr); j = rng.randrange(nc)
        K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
    elif name == 'double':
        for _ in range(2):
            i = rng.randrange(nr); j = rng.randrange(nc)
            K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
    elif name == 'triple':
        for _ in range(3):
            i = rng.randrange(nr); j = rng.randrange(nc)
            K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
    elif name == 'multi':
        k = rng.choices([2, 3, 4, 5, 6, 8, 10], weights=[.28, .23, .17, .12, .10, .06, .04])[0]
        for _ in range(k):
            i = rng.randrange(nr); j = rng.randrange(nc)
            K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
    elif name == 'shear':
        j, k = rng.sample(range(nc), 2)
        a = rng.randrange(1, 7)
        K[:, j] = (K[:, j] + a * K[:, k]) % 7
    elif name == 'multi_shear':
        kk = rng.choice([2, 3, 4])
        for _ in range(kk):
            j, k = rng.sample(range(nc), 2)
            a = rng.randrange(1, 7)
            K[:, j] = (K[:, j] + a * K[:, k]) % 7
    elif name == 'swap':
        j, k = rng.sample(range(nc), 2)
        K[:, [j, k]] = K[:, [k, j]]
        safe = True
    elif name == 'perm':
        p = list(range(nc))
        rng.shuffle(p)
        K = K[:, p]
        safe = True
    elif name == 'row_sparse_add':
        i = rng.randrange(nr)
        kk = rng.choices([1, 2, 3, 4, 6], weights=[.32, .26, .20, .14, .08])[0]
        for p in rng.sample(range(nc), kk):
            K[i, p] = (int(K[i, p]) + rng.randrange(1, 7)) % 7
    elif name == 'row_replace':
        i = rng.randrange(nr)
        if archive and rng.random() < 0.85:
            P = np.array(rng.choice(archive)['K'], dtype=np.int64) % 7
            K[i] = P[rng.randrange(nr)]
        else:
            K[i] = np.array([rng.randrange(7) for _ in range(nc)], dtype=np.int64)
    elif name == 'crossover':
        if archive:
            P = np.array(rng.choice(archive)['K'], dtype=np.int64) % 7
            if len(archive) > 1 and rng.random() < 0.7:
                Q = np.array(rng.choice(archive)['K'], dtype=np.int64) % 7
            else:
                Q = cur
            k = rng.choice([1, 2, 3, 4])
            rowsP = rng.sample(range(nr), k)
            rowsQ = [x for x in range(nr) if x not in rowsP]
            if rng.random() < 0.5:
                rowsQ = rng.sample(rowsQ, len(rowsQ))
            K = np.vstack([P[rowsP], Q[rowsQ]])
            if rng.random() < 0.55:
                for _ in range(rng.choice([1, 2])):
                    i = rng.randrange(nr); j = rng.randrange(nc)
                    K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
        else:
            i = rng.randrange(nr); j = rng.randrange(nc)
            K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
    elif name in ('couple_single', 'couple_multi'):
        # edit rows 6,7 at first-block columns where the top 6 rows vanish
        zcols = [c for c in range(18) if not np.any(K[:6, c])]
        block = bool(not np.any(K[:6, 18:]))
        if not zcols:
            i = rng.randrange(nr); j = rng.randrange(nc)
            K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
        else:
            nm = 1 if name == 'couple_single' else rng.choice([2, 3, 4, 5])
            for _ in range(nm):
                r = rng.choice([6, 7]); c = rng.choice(zcols)
                K[r, c] = (int(K[r, c]) + rng.randrange(1, 7)) % 7
            # safe only if the matrix is in the block-triangular product form
            safe = block and bool(not np.any(K[:6, 18:]))
    else:
        i = rng.randrange(nr); j = rng.randrange(nc)
        K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
    return K, safe, name


def repair_rref(R, b, rng, maxsteps):
    """Greedy/annealed single-entry repair of hitting bad-count b."""
    cur = R.copy()
    cb = b
    steps = 0
    nr, nc = R.shape
    for st in range(maxsteps):
        i = rng.randrange(nr); j = rng.randrange(nc)
        nv = (int(cur[i, j]) + rng.randrange(1, 7)) % 7
        R2 = cur.copy()
        R2[i, j] = nv
        rr = lib.rref_mod7(R2)
        if rr is None:
            continue
        R2 = rr[0]
        nb = lib.hitting_bad(R2)
        steps += 1
        if nb <= cb or rng.random() < 0.06:
            cur = R2
            cb = nb
        if cb == 0:
            return cur, steps
    return None, steps


def scan_json_for_records(obj, out, depth=0):
    """Recursively find candidate records / K matrices in arbitrary JSON."""
    if depth > 6:
        return
    if isinstance(obj, dict):
        if 'K' in obj:
            out.append(obj)
        for k, v in obj.items():
            if k in ('K',):
                continue
            scan_json_for_records(v, out, depth + 1)
    elif isinstance(obj, list):
        for v in obj[:200]:
            scan_json_for_records(v, out, depth + 1)


def lift_factor(K):
    """Lift a factor K to a rank-8 n24 product using known hitting factors."""
    K = np.array(K, dtype=np.int64) % 7
    nr, nc = K.shape
    if (nr, nc) == (8, 24):
        return [K]
    outs = []
    if (nr, nc) == (6, 18):
        outs.append(bdiag([K, K6MIN]))
    elif (nr, nc) == (7, 21):
        outs.append(bdiag([K, LINE]))
    elif (nr, nc) == (5, 15):
        outs.append(bdiag([K, K9]))
    elif (nr, nc) == (4, 12):
        outs.append(bdiag([K, K]))
        outs.append(bdiag([K, K6MIN, K6MIN]))
    elif (nr, nc) == (3, 9):
        outs.append(bdiag([K, K15]))
        outs.append(bdiag([K, K9, K6MIN]))
    elif (nr, nc) == (2, 6):
        outs.append(bdiag([K18BASE, K]))
        outs.append(bdiag([K, K9, K9]))
    return outs


def peer_candidate_files():
    files = []
    files += sorted(glob.glob(os.path.join(OUT, 'w*_state.json')))
    files += sorted(glob.glob(os.path.join(MEMBERS, 'c7-e-w1', 'outputs', '*.json')))
    files += sorted(glob.glob(os.path.join(MEMBERS, 'c7-e-w3', 'outputs', '*.json')))
    files += sorted(glob.glob(os.path.join(MEMBERS, 'c7-e-w5', 'outputs', '*.json')))
    files += sorted(glob.glob(os.path.join(MEMBERS, 'c7-pod-e', 'outputs', '*.json')))
    return files


def import_peers(archive, best, ev, counts, cache_seen):
    """Import records from own workers' states and sibling member outputs."""
    added = 0
    recs = []
    for p in peer_candidate_files():
        try:
            if os.path.getsize(p) > 40_000_000:
                continue
        except Exception:
            continue
        d = read_json(p)
        if d is None:
            continue
        if isinstance(d, dict):
            if isinstance(d.get('best'), dict):
                recs.append(d['best'])
            if isinstance(d.get('best_n18'), dict):
                recs.append(d['best_n18'])
            if isinstance(d.get('best_n24'), dict):
                recs.append(d['best_n24'])
            if isinstance(d.get('archive_top'), list):
                recs.extend(d['archive_top'][:50])
        scan_json_for_records(d, recs) if p.find('outputs') >= 0 and p.find('w') < 0 else None
    for rec in recs:
        try:
            if not isinstance(rec, dict):
                continue
            K = rec.get('K')
            if not (isinstance(K, list) and K and all(isinstance(r, list) for r in K)):
                continue
            nr, nc = len(K), len(K[0])
            if not all(len(r) == nc for r in K):
                continue
            candidates = []
            if (nr, nc) == (8, 24):
                candidates = [np.array(K, dtype=np.int64) % 7]
            else:
                try:
                    candidates = lift_factor(K)
                except Exception:
                    candidates = []
            for Kc in candidates:
                cr = normalize_record({'K': Kc.tolist(), **{k: rec[k] for k in REQ_METRICS
                                                           if k in rec and (nr, nc) == (8, 24)}}, ev)
                if cr is None:
                    cr = ev.eval_trusted(Kc)
                    if cr is None:
                        continue
                    cr = compact(cr)
                kk = kk_of(cr)
                added += 1
                if kk not in cache_seen:
                    cache_seen.add(kk)
                archive = add_to_archive(archive, cr)
                if cr['R_phi'] < best['R_phi'] - 1e-12:
                    best = cr
                    counts['peer_improvements'] += 1
        except Exception:
            continue
    return archive, best, added


def publish_best(best, log):
    """Atomically lower outputs/best_known.json if best is better."""
    cur = read_json(BEST_PATH)
    if isinstance(cur, dict) and isinstance(cur.get('R_phi'), (int, float)) and \
            best['R_phi'] >= cur['R_phi'] - 1e-12:
        return False
    tmp = BEST_PATH + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as f:
        json.dump(best, f)
    os.replace(tmp, BEST_PATH)
    log('PUBLISH best R_phi=%.12f D=%d' % (best['R_phi'], best['D']))
    return True


def init_archive_best(ev, log):
    """Evaluate baseline and any existing best_known; return (archive,best,seed_recs)."""
    archive = []
    best = None
    # baseline
    rec = ev.eval_trusted(BASELINE)
    cr = compact(rec)
    archive = add_to_archive(archive, cr)
    best = cr
    bk = read_json(BEST_PATH)
    if isinstance(bk, dict) and len(bk.get('K', [])) == 8:
        cr2 = normalize_record(bk, ev)
        if cr2 is not None:
            archive = add_to_archive(archive, cr2)
            if cr2['R_phi'] < best['R_phi'] - 1e-12:
                best = cr2
    log('INIT best R_phi=%.12f D=%d' % (best['R_phi'], best['D']))
    return archive, best


def state_obj(role, archive, best, counts, t_start, complete, extra=None):
    out = {'role': role, 'tag': 'phase72w2', 'best': best, 'best_n24': best,
           'best_R_phi': best['R_phi'] if best else None,
           'archive_top': archive[:60], 'counts': dict(counts),
           'wall': round(time.time() - t_start, 2), 'complete': complete,
           'baseline_R_phi': BASELINE_RPHI}
    if extra:
        out.update(extra)
    return out


def worker_anneal(role, cfg, deadline, logpath, statepath):
    rng = random.Random(cfg['seed'])
    ev = Ev24()
    logf = open(logpath, 'a')
    t_start = time.time()

    def log(msg):
        logf.write(msg + '\n'); logf.flush()
        print('[r%d] %s' % (role, msg), flush=True)

    archive, best = init_archive_best(ev, log)
    counts = Counter()
    counts['seed'] = cfg['seed']
    seen = {kk_of(best)}
    save_state(statepath, state_obj(role, archive, best, counts, t_start, False))
    mix = cfg['mix']
    chain = 0
    last_save = time.time()
    try:
        while time.time() < deadline:
            if chain % 2 == 0:
                archive, best, added = import_peers(archive, best, ev, counts, seen)
                if added:
                    counts['peer_recs_seen'] += added
                if archive and archive[0]['R_phi'] < best['R_phi'] - 1e-12:
                    best = archive[0]
            policy = cfg['seed_policy']
            if policy == 'archive':
                seed = rng.choice(archive[:min(len(archive), 30)]) if rng.random() < 0.8 else rng.choice(archive)
            elif policy == 'mix':
                pool = archive[:min(len(archive), 15)]
                seed = best if rng.random() < 0.45 else rng.choice(pool)
            else:
                if rng.random() < 0.65:
                    seed = best
                elif rng.random() < 0.75:
                    seed = rng.choice(archive[:min(len(archive), 12)])
                else:
                    seed = rng.choice(archive)
            curK = np.array(seed['K'], dtype=np.int64) % 7
            cval = float(seed['R_phi'])
            T0 = rng.choice(cfg['t0s'])
            L = cfg['L']
            for st in range(L):
                if st % 8 == 0 and time.time() > deadline:
                    break
                K2, safe, tag = propose(curK, archive, rng, mix)
                counts['proposals'] += 1
                rr = lib.rref_mod7(K2)
                if rr is None:
                    counts['rankfail'] += 1
                    continue
                R, piv = rr
                key = R.astype(np.uint8).tobytes()
                rec = None
                if key in ev.cache:
                    v = ev.cache[key]
                    if isinstance(v, dict):
                        rec = v
                        counts['cache_hits'] += 1
                    else:
                        counts['hitfail_cached'] += 1
                        continue
                else:
                    if safe:
                        bad = 0
                    else:
                        bad = lib.hitting_bad(R)
                    if bad != 0:
                        ev.cache[key] = False
                        counts['hitfail'] += 1
                        if bad <= cfg['max_bad_repair'] and rng.random() < cfg['p_repair']:
                            counts['repairs_attempted'] += 1
                            Rr, steps = repair_rref(R, bad, rng, cfg['max_repair_steps'])
                            counts['repair_steps'] += steps
                            if Rr is None:
                                counts['repair_failed'] += 1
                                continue
                            counts['repairs_ok'] += 1
                            rr2 = lib.rref_mod7(Rr)
                            Rr, pivr = rr2
                            key2 = Rr.astype(np.uint8).tobytes()
                            if key2 in ev.cache and isinstance(ev.cache[key2], dict):
                                rec = ev.cache[key2]
                            else:
                                rec = ev.calc(Rr, pivr, 0)
                                if rec is None:
                                    continue
                                ev.cache[key2] = rec
                                ev.counts['valid_unique'] += 1
                                counts['valid_evals'] += 1
                        else:
                            continue
                    else:
                        rec = ev.calc(R, piv, 0)
                        if rec is None:
                            continue
                        ev.cache[key] = rec
                        ev.counts['valid_unique'] += 1
                        counts['valid_evals'] += 1
                if rec is None:
                    continue
                counts['feasible_' + tag] += 1
                crec = compact(rec)
                is_best = rec['R_phi'] < best['R_phi'] - 1e-10
                archive = add_to_archive(archive, crec)
                if is_best:
                    best = crec
                    counts['improvements'] += 1
                    log('*** IMPROVED role=%d chain=%d step=%d R_phi=%.12f D=%d t=%.1f tag=%s'
                        % (role, chain, st, best['R_phi'], best['D'], time.time() - t_start, tag))
                    save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                    {'chain': chain, 'step': st}))
                    last_save = time.time()
                    publish_best(best, log)
                temp = T0 * max(0.0, 1.0 - st / L) ** 1.3 + 1e-5
                if rec['R_phi'] < cval or rng.random() < math.exp(-(rec['R_phi'] - cval) / temp):
                    curK = np.array(rec['K'], dtype=np.int64)
                    cval = float(rec['R_phi'])
                    counts['accepted'] += 1
                if time.time() - last_save > 10.0:
                    save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                    {'chain': chain, 'step': st}))
                    last_save = time.time()
            chain += 1
            counts['chains'] += 1
            log('CHAIN role=%d ch=%d bestchain=%.9f best=%.12f D=%d arch=%d props=%d valid=%d sec=%.1f'
                % (role, chain, cval, best['R_phi'], best['D'], len(archive),
                   counts['proposals'], counts['valid_evals'], time.time() - t_start))
            if chain % 2 == 0 or best['R_phi'] < BASELINE_RPHI - 1e-9:
                save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                {'chain': chain}))
    finally:
        save_state(statepath, state_obj(role, archive, best, counts, t_start, True,
                                        {'chain': chain}))
        log('DONE role=%d best=%.12f D=%s props=%d valid=%d sec=%.1f'
            % (role, best['R_phi'], best['D'], counts['proposals'], counts['valid_evals'],
               time.time() - t_start))
        logf.close()


def propose_order(ord_cur, rng):
    n = len(ord_cur)
    p = list(ord_cur)
    u = rng.random()
    if u < 0.16:
        tag = 'swap'
        i, j = rng.sample(range(n), 2)
        p[i], p[j] = p[j], p[i]
    elif u < 0.36:
        tag = 'double_swap'
        for _ in range(2):
            i, j = rng.sample(range(n), 2)
            p[i], p[j] = p[j], p[i]
    elif u < 0.54:
        tag = 'kshuffle'
        k = rng.choice([3, 4, 5, 6])
        ix = rng.sample(range(n), k)
        vals = [p[i] for i in ix]
        rng.shuffle(vals)
        for i, v in zip(ix, vals):
            p[i] = v
    elif u < 0.72:
        tag = 'insert'
        i, j = rng.sample(range(n), 2)
        x = p.pop(i)
        p.insert(j, x)
    elif u < 0.84:
        tag = 'reverse'
        i, j = sorted(rng.sample(range(n), 2))
        p[i:j + 1] = reversed(p[i:j + 1])
    elif u < 0.94:
        tag = 'block_move'
        k = rng.choice([2, 3, 4, 5, 6])
        i = rng.randrange(0, n - k + 1)
        seg = p[i:i + k]
        del p[i:i + k]
        j = rng.randrange(0, len(p) + 1)
        p[j:j] = seg
    else:
        tag = 'scramble'
        i = rng.randrange(n); j = rng.randrange(i, n)
        seg = p[i:j + 1]
        rng.shuffle(seg)
        p[i:j + 1] = seg
    return p, tag


def worker_order(role, cfg, deadline, logpath, statepath):
    rng = random.Random(cfg['seed'])
    ev = Ev24()
    logf = open(logpath, 'a')
    t_start = time.time()

    def log(msg):
        logf.write(msg + '\n'); logf.flush()
        print('[r%d] %s' % (role, msg), flush=True)

    archive, best = init_archive_best(ev, log)
    counts = Counter()
    counts['seed'] = cfg['seed']
    seen = {kk_of(best)}
    # baseline D
    rec0 = ev.eval_trusted(BASELINE)
    D, wt = lib.buildD(BASELINE)
    w = lib.U_POW[wt.astype(np.int64)]
    Z = float(w.sum())
    r = w / Z
    target = float(np.sum(r * wt)) * lib.LN1U
    cur_base = BASELINE.copy()
    cur_base_rphi = float(lib.rphi_order(D, w, Z, target, list(range(24))))
    best_perm = list(range(24))
    best_ord_rphi = cur_base_rphi
    counts['base_R_phi_recomputed'] = cur_base_rphi
    log('ORDER baseline D=%d Rphi_order=%.12f' % (len(D), cur_base_rphi))

    def rebuild_base(Knew):
        nonlocal D, w, Z, target, cur_base, cur_base_rphi, best_perm, best_ord_rphi
        rr = lib.rref_mod7(Knew)
        Kc = rr[0]
        Dn, wtn = lib.buildD(Kc)
        wn = lib.U_POW[wtn.astype(np.int64)]
        Zn = float(wn.sum())
        rn = wn / Zn
        tn = float(np.sum(rn * wtn)) * lib.LN1U
        D, w, Z, target = Dn, wn, Zn, tn
        cur_base = Kc.copy()
        best_perm = list(range(24))
        best_ord_rphi = float(lib.rphi_order(D, w, Z, target, list(range(24))))
        cur_base_rphi = best_ord_rphi

    def try_candidate_perm(perm, tag):
        nonlocal best_perm, best_ord_rphi
        v = lib.rphi_order(D, w, Z, target, perm)
        counts['order_evals'] += 1
        if v < best_ord_rphi - 1e-11:
            best_ord_rphi = v
            best_perm = list(perm)
            counts['order_improvements'] += 1
            log('ORDER IMPROVED val=%.12f tag=%s' % (v, tag))
        return v

    # ---- Phase 1: exhaustive single transposition / insertion / reversal ----
    phase = 'exhaustive_order'
    try:
        for i in range(24):
            for j in range(i + 1, 24):
                if time.time() > deadline:
                    raise TimeoutError
                p = list(range(24)); p[i], p[j] = p[j], p[i]
                try_candidate_perm(p, 'swap')
                p = list(range(24)); x = p.pop(i); p.insert(j, x)
                try_candidate_perm(p, 'ins_%d_%d' % (i, j))
                p = list(range(24)); x = p.pop(j); p.insert(i, x)
                try_candidate_perm(p, 'ins_%d_%d' % (j, i))
                p = list(range(24)); p[i:j + 1] = reversed(p[i:j + 1])
                try_candidate_perm(p, 'rev_%d_%d' % (i, j))
            if i % 4 == 0:
                save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                {'phase': phase, 'best_order_R_phi': best_ord_rphi,
                                                 'best_perm': best_perm}))
                if time.time() - t_start > 30:
                    log('EXHAUSTIVE_ORDER_PROGRESS i=%d evals=%d best=%.9f' %
                        (i, counts['order_evals'], best_ord_rphi))
        log('EXHAUSTIVE_ORDER_DONE evals=%d best=%.12f natural=%.12f best_perm=%s' %
            (counts['order_evals'], best_ord_rphi, cur_base_rphi, best_perm))
    except TimeoutError:
        log('EXHAUSTIVE_ORDER_TIMEOUT evals=%d' % counts['order_evals'])

    # checkpoint exhaustive first
    save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                    {'phase': 'exhaustive_done',
                                     'best_order_R_phi': best_ord_rphi,
                                     'best_perm': best_perm}))

    # ---- Phase 2: order SA chains ----
    chain = 0
    last_save = time.time()
    try:
        while time.time() < deadline:
            # merge peer best; if a genuinely new base, rebuild D and retry order
            if chain % 2 == 0:
                archive, best, added = import_peers(archive, best, ev, counts, seen)
                bk = read_json(BEST_PATH)
                if isinstance(bk, dict) and len(bk.get('K', [])) == 8:
                    try:
                        Kp = np.array(bk['K'], dtype=np.int64) % 7
                        if not np.array_equal(Kp, cur_base):
                            rebuild_base(Kp)
                            log('ORDER new base D=%d Rphi=%.12f' % (len(D), best_ord_rphi))
                    except Exception:
                        pass
            # sometimes start from a random perm, sometimes from best_perm
            if rng.random() < 0.5:
                perm = list(range(24)); rng.shuffle(perm)
            else:
                perm = list(best_perm)
                for _ in range(rng.choice([1, 2, 3])):
                    perm, _ = propose_order(perm, rng)
            val = lib.rphi_order(D, w, Z, target, perm)
            counts['order_evals'] += 1
            T0 = rng.choice(cfg['t0s'])
            L = cfg['L']
            for st in range(L):
                if st % 16 == 0 and time.time() > deadline:
                    break
                p2, tag = propose_order(perm, rng)
                v2 = lib.rphi_order(D, w, Z, target, p2)
                counts['order_evals'] += 1
                counts['order_prop_' + tag] += 1
                temp = T0 * max(0.0, 1.0 - st / L) ** 1.3 + 1e-5
                if v2 < val or rng.random() < math.exp(-(v2 - val) / temp):
                    perm, val = p2, v2
                    counts['order_accepted'] += 1
                if v2 < best_ord_rphi - 1e-11:
                    best_ord_rphi = v2
                    best_perm = list(p2)
                    counts['order_improvements'] += 1
                    log('ORDER IMPROVED val=%.12f tag=%s' % (v2, tag))
                if time.time() - last_save > 10.0:
                    save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                    {'phase': 'order_sa', 'chain': chain,
                                                     'best_order_R_phi': best_ord_rphi,
                                                     'best_perm': best_perm}))
                    last_save = time.time()
            chain += 1
            counts['order_chains'] += 1
            log('ORDER CHAIN %d best=%.12f natural=%.12f evals=%d' %
                (chain, best_ord_rphi, cur_base_rphi, counts['order_evals']))
            # publish an actual improved subspace if order found a lower R_phi
            if best_ord_rphi < min(best['R_phi'], cur_base_rphi) - 1e-10:
                Knew = cur_base[:, best_perm]
                rec = ev.eval_trusted(Knew)
                if rec is not None:
                    crec = compact(rec)
                    archive = add_to_archive(archive, crec)
                    if crec['R_phi'] < best['R_phi'] - 1e-12:
                        best = crec
                        counts['improvements'] += 1
                        log('*** ORDER SUBSPACE IMPROVED R_phi=%.12f D=%d' %
                            (best['R_phi'], best['D']))
                        publish_best(best, log)
    finally:
        save_state(statepath, state_obj(role, archive, best, counts, t_start, True,
                                        {'phase': 'order_sa', 'chain': chain,
                                         'best_order_R_phi': best_ord_rphi,
                                         'best_perm': best_perm}))
        log('DONE role=%d best=%.12f D=%s order_evals=%d sec=%.1f'
            % (role, best['R_phi'], best['D'], counts['order_evals'], time.time() - t_start))
        logf.close()


NPR_COLS = [c for c in range(18) if c not in (0, 1, 2, 3, 5, 9)]


def build_coupling_C(C, A=None, B=None):
    if A is None:
        A = K18BASE
    if B is None:
        B = K6MIN
    K = np.zeros((8, 24), dtype=np.int64)
    K[:6, :18] = A
    K[6:, 18:] = B
    for rr_ in (0, 1):
        for idx, c in enumerate(NPR_COLS):
            K[6 + rr_, c] = int(C[rr_][idx]) % 7
    return K


def worker_coupling(role, cfg, deadline, logpath, statepath):
    """Anneal over C in the hitting-safe family K(C)=[[A,0],[C,B]]."""
    rng = random.Random(cfg['seed'])
    ev = Ev24()
    logf = open(logpath, 'a')
    t_start = time.time()

    def log(msg):
        logf.write(msg + '\n'); logf.flush()
        print('[r%d] %s' % (role, msg), flush=True)

    archive, best = init_archive_best(ev, log)
    counts = Counter()
    counts['seed'] = cfg['seed']
    seen = {kk_of(best)}
    C0 = [[0] * len(NPR_COLS) for _ in range(2)]
    K0 = build_coupling_C(C0)
    # verify hitting of baseline product and family sample
    bad = lib.hitting_bad(K0)
    log('COUPLING baseline hitting bad=%d npr_cols=%s' % (bad, NPR_COLS))
    assert bad == 0
    if bad != 0:
        raise RuntimeError('coupling baseline not hitting')

    def eval_C(C):
        K = build_coupling_C(C)
        rec = ev.eval_trusted(K)
        if rec is None:
            return None
        return rec

    rec0 = eval_C(C0)
    cval0 = compact(rec0)
    log('COUPLING C=0 R_phi=%.12f D=%d' % (cval0['R_phi'], cval0['D']))
    chain = 0
    last_save = time.time()
    try:
        while time.time() < deadline:
            if chain % 2 == 0:
                archive, best, added = import_peers(archive, best, ev, counts, seen)
                if added:
                    counts['peer_recs_seen'] += added
            # start: half from zero, half random sparse/dense C
            if rng.random() < 0.5:
                C = [[0] * len(NPR_COLS) for _ in range(2)]
                if rng.random() < 0.5:
                    dens = rng.choice([0.1, 0.25, 0.5])
                    for rr_ in range(2):
                        for idx in range(len(NPR_COLS)):
                            if rng.random() < dens:
                                C[rr_][idx] = rng.randrange(7)
            else:
                C = [[rng.randrange(7) if rng.random() < rng.choice([0.15, 0.4, 0.8]) else 0
                      for _ in range(len(NPR_COLS))] for _ in range(2)]
            rec = eval_C(C)
            counts['valid_evals'] += 1
            if rec is None:
                continue
            cur = compact(rec)
            val = cur['R_phi']
            T0 = rng.choice(cfg['t0s'])
            L = cfg['L']
            for st in range(L):
                if st % 8 == 0 and time.time() > deadline:
                    break
                C2 = [row[:] for row in C]
                u = rng.random()
                if u < 0.42:
                    rr_, idx = rng.randrange(2), rng.randrange(len(NPR_COLS))
                    C2[rr_][idx] = (C2[rr_][idx] + rng.randrange(1, 7)) % 7
                    tag = 'single'
                elif u < 0.64:
                    for _ in range(2):
                        rr_, idx = rng.randrange(2), rng.randrange(len(NPR_COLS))
                        C2[rr_][idx] = (C2[rr_][idx] + rng.randrange(1, 7)) % 7
                    tag = 'double'
                elif u < 0.84:
                    kk = rng.choice([3, 4, 5, 6, 8])
                    for _ in range(kk):
                        rr_, idx = rng.randrange(2), rng.randrange(len(NPR_COLS))
                        C2[rr_][idx] = (C2[rr_][idx] + rng.randrange(1, 7)) % 7
                    tag = 'multi'
                else:
                    rr_ = rng.randrange(2)
                    kk = rng.choice([2, 3, 4])
                    for idx in rng.sample(range(len(NPR_COLS)), kk):
                        C2[rr_][idx] = (C2[rr_][idx] + rng.randrange(1, 7)) % 7
                    tag = 'row_sparse'
                counts['proposals'] += 1
                counts['coupling_' + tag] += 1
                rec2 = eval_C(C2)
                counts['valid_evals'] += 1
                if rec2 is None:
                    continue
                crec = compact(rec2)
                archive = add_to_archive(archive, crec)
                if crec['R_phi'] < best['R_phi'] - 1e-10:
                    best = crec
                    counts['improvements'] += 1
                    log('*** IMPROVED role=%d chain=%d step=%d R_phi=%.12f D=%d tag=%s'
                        % (role, chain, st, best['R_phi'], best['D'], tag))
                    publish_best(best, log)
                    save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                    {'chain': chain, 'step': st}))
                    last_save = time.time()
                temp = T0 * max(0.0, 1.0 - st / L) ** 1.3 + 1e-5
                if crec['R_phi'] < val or rng.random() < math.exp(-(crec['R_phi'] - val) / temp):
                    C, val = C2, crec['R_phi']
                    counts['accepted'] += 1
                if time.time() - last_save > 10.0:
                    save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                    {'chain': chain, 'step': st}))
                    last_save = time.time()
            chain += 1
            counts['chains'] += 1
            log('COUPLING CHAIN %d chainbest=%.9f globalbest=%.12f D=%d evals=%d sec=%.1f'
                % (chain, val, best['R_phi'], best['D'], counts['valid_evals'],
                   time.time() - t_start))
    finally:
        save_state(statepath, state_obj(role, archive, best, counts, t_start, True,
                                        {'chain': chain}))
        log('DONE role=%d best=%.12f D=%s evals=%d sec=%.1f'
            % (role, best['R_phi'], best['D'], counts['valid_evals'], time.time() - t_start))
        logf.close()


def eval_candidate(ev, K, counts, tag):
    """Evaluate K with cache-aware full check; update counts; returns compact or None."""
    rr = lib.rref_mod7(K)
    if rr is None:
        counts['rankfail'] += 1
        return None
    R, piv = rr
    key = R.astype(np.uint8).tobytes()
    if key in ev.cache:
        v = ev.cache[key]
        if isinstance(v, dict):
            counts['cache_hits'] += 1
            return v
        counts['hitfail_cached'] += 1
        return None
    bad = lib.hitting_bad(R)
    if bad != 0:
        ev.cache[key] = False
        counts['hitfail'] += 1
        return None
    rec = ev.calc(R, piv, 0)
    if rec is None:
        return None
    ev.cache[key] = rec
    ev.counts['valid_unique'] += 1
    counts['valid_evals'] += 1
    counts['feasible_' + tag] += 1
    return rec


def worker_deterministic(role, cfg, deadline, logpath, statepath):
    """Exhaustive single-entry RREF edits then exhaustive single column shears."""
    rng = random.Random(cfg['seed'])
    ev = Ev24()
    logf = open(logpath, 'a')
    t_start = time.time()

    def log(msg):
        logf.write(msg + '\n'); logf.flush()
        print('[r%d] %s' % (role, msg), flush=True)

    archive, best = init_archive_best(ev, log)
    counts = Counter()
    counts['seed'] = cfg['seed']
    seen = {kk_of(best)}
    restored = False
    phase = 'single_entry'
    shears = [(j, k, a) for j in range(24) for k in range(24) if k != j for a in range(1, 7)]
    shear_idx = 0
    try:
        # ---- Phase 1: exhaustive single-entry edits of baseline RREF ----
        for i in range(8):
            for j in range(24):
                for dv in range(1, 7):
                    if time.time() > deadline:
                        raise TimeoutError
                    K2 = BASELINE.copy()
                    K2[i, j] = (int(K2[i, j]) + dv) % 7
                    counts['proposals'] += 1
                    counts['single_entry'] += 1
                    rec = eval_candidate(ev, K2, counts, 'single_entry')
                    if rec is not None:
                        crec = compact(rec)
                        archive = add_to_archive(archive, crec)
                        if crec['R_phi'] < best['R_phi'] - 1e-10:
                            best = crec
                            counts['improvements'] += 1
                            log('*** IMPROVED single_entry i=%d j=%d dv=%d R_phi=%.12f D=%d'
                                % (i, j, dv, best['R_phi'], best['D']))
                            publish_best(best, log)
                    if time.time() - t_start > 15 and counts['single_entry'] % 120 == 0:
                        save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                        {'phase': phase, 'shear_idx': shear_idx}))
                        log('POLISH single_entry i=%d j=%d props=%d valid=%d best=%.12f sec=%.1f'
                            % (i, j, counts['proposals'], counts['valid_evals'], best['R_phi'],
                               time.time() - t_start))
        log('SINGLE_ENTRY_DONE props=%d valid=%d best=%.12f D=%d'
            % (counts['proposals'], counts['valid_evals'], best['R_phi'], best['D']))
        phase = 'column_shear'
        save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                        {'phase': phase, 'shear_idx': shear_idx}))
        # ---- Phase 2: single column shears ----
        while shear_idx < len(shears) and time.time() < deadline:
            j, k, a = shears[shear_idx]
            K2 = BASELINE.copy()
            K2[:, j] = (K2[:, j] + a * K2[:, k]) % 7
            counts['proposals'] += 1
            counts['shear'] += 1
            rec = eval_candidate(ev, K2, counts, 'shear')
            shear_idx += 1
            if rec is not None:
                crec = compact(rec)
                archive = add_to_archive(archive, crec)
                if crec['R_phi'] < best['R_phi'] - 1e-10:
                    best = crec
                    counts['improvements'] += 1
                    log('*** IMPROVED shear j=%d k=%d a=%d R_phi=%.12f D=%d'
                        % (j, k, a, best['R_phi'], best['D']))
                    publish_best(best, log)
            if shear_idx % 150 == 0:
                save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                {'phase': phase, 'shear_idx': shear_idx}))
                log('POLISH shear idx=%d/%d props=%d valid=%d best=%.12f sec=%.1f'
                    % (shear_idx, len(shears), counts['proposals'], counts['valid_evals'],
                       best['R_phi'], time.time() - t_start))
        log('SHEAR_DONE idx=%d/%d props=%d valid=%d best=%.12f'
            % (shear_idx, len(shears), counts['proposals'], counts['valid_evals'], best['R_phi']))
        counts['shear_total'] = len(shears)
        counts['shear_done'] = shear_idx
    except TimeoutError:
        log('POLISH TIMEOUT phase=%s props=%d valid=%d' %
            (phase, counts['proposals'], counts['valid_evals']))
        counts['timed_out'] = 1
    finally:
        save_state(statepath, state_obj(role, archive, best, counts, t_start, True,
                                        {'phase': phase, 'shear_idx': shear_idx}))
        log('DONE role=%d best=%.12f D=%s props=%d valid=%d sec=%.1f'
            % (role, best['R_phi'], best['D'], counts['proposals'], counts['valid_evals'],
               time.time() - t_start))
        logf.close()


def worker_peer_wide(role, cfg, deadline, logpath, statepath):
    """Peer lift + wide-kick random restarts with bad-count repair and SA polish."""
    rng = random.Random(cfg['seed'])
    ev = Ev24()
    logf = open(logpath, 'a')
    t_start = time.time()

    def log(msg):
        logf.write(msg + '\n'); logf.flush()
        print('[r%d] %s' % (role, msg), flush=True)

    archive, best = init_archive_best(ev, log)
    counts = Counter()
    counts['seed'] = cfg['seed']
    seen = {kk_of(best)}
    trial = 0
    last_save = time.time()
    try:
        while time.time() < deadline:
            # --- peer polling / factor lifting ---
            archive, best, added = import_peers(archive, best, ev, counts, seen)
            if added:
                counts['peer_recs_seen'] += added
                if best['R_phi'] < BASELINE_RPHI - 1e-12:
                    counts['improvements'] += 1
                    log('*** PEER LIFT IMPROVED R_phi=%.12f D=%d' % (best['R_phi'], best['D']))
                    publish_best(best, log)
            counts['polls'] += 1
            # --- wide kick from best/baseline then repair ---
            if time.time() >= deadline:
                break
            trial += 1
            counts['random_trials'] += 1
            base = best if rng.random() < 0.5 else compact(ev.eval_trusted(BASELINE))
            K2 = np.array(base['K'], dtype=np.int64) % 7
            kk = rng.choice([6, 10, 14, 20, 28])
            for _ in range(kk):
                i = rng.randrange(8); j = rng.randrange(24)
                K2[i, j] = (int(K2[i, j]) + rng.randrange(1, 7)) % 7
            rr = lib.rref_mod7(K2)
            if rr is None:
                continue
            R = rr[0]
            bad = lib.hitting_bad(R)
            counts['random_bad_evals'] += 1
            counts['random_bad_sum'] += bad
            if bad != 0:
                Rr, steps = repair_rref(R, bad, rng, cfg['repair_steps'])
                counts['repair_steps'] += steps
                counts['repairs_attempted'] += 1
                if Rr is None:
                    counts['repairs_failed'] += 1
                    continue
                rr2 = lib.rref_mod7(Rr)
                R = rr2[0]
                counts['repairs_ok'] += 1
            key = R.astype(np.uint8).tobytes()
            if key in ev.cache and not isinstance(ev.cache[key], dict):
                counts['hitfail_cached'] += 1
                continue
            rec = ev.cache.get(key)
            if not isinstance(rec, dict):
                rec = ev.calc(R, rr2[1] if bad != 0 else rr[1], 0)
                if rec is None:
                    continue
                ev.cache[key] = rec
                counts['valid_evals'] += 1
            counts['random_hits'] += 1
            crec = compact(rec)
            archive = add_to_archive(archive, crec)
            log('WIDE trial=%d k=%d bad=%d R_phi=%.9f D=%d best=%.12f sec=%.1f'
                % (trial, kk, bad, crec['R_phi'], crec['D'], best['R_phi'],
                   time.time() - t_start))
            if crec['R_phi'] < best['R_phi'] - 1e-10:
                best = crec
                counts['improvements'] += 1
                log('*** IMPROVED wide trial=%d R_phi=%.12f D=%d' %
                    (trial, best['R_phi'], best['D']))
                publish_best(best, log)
            # SA polish of the random hit (few steps, low T)
            curK = np.array(crec['K'], dtype=np.int64)
            cval = float(crec['R_phi'])
            T0 = rng.choice([0.01, 0.02, 0.04])
            for st in range(cfg['L']):
                if time.time() > deadline:
                    break
                K3, safe, tag = propose(curK, archive, rng, MIX_MID)
                rec3 = eval_candidate(ev, K3, counts, 'wide_' + tag)
                if rec3 is None:
                    continue
                c3 = compact(rec3)
                archive = add_to_archive(archive, c3)
                temp = T0 * max(0.0, 1.0 - st / cfg['L']) ** 1.3 + 1e-5
                if c3['R_phi'] < cval or rng.random() < math.exp(-(c3['R_phi'] - cval) / temp):
                    curK = np.array(rec3['K'], dtype=np.int64)
                    cval = float(c3['R_phi'])
                    counts['wide_accepted'] += 1
                if c3['R_phi'] < best['R_phi'] - 1e-10:
                    best = c3
                    counts['improvements'] += 1
                    log('*** IMPROVED wide-polish R_phi=%.12f D=%d' % (best['R_phi'], best['D']))
                    publish_best(best, log)
            if time.time() - last_save > 10.0:
                save_state(statepath, state_obj(role, archive, best, counts, t_start, False,
                                                {'trial': trial}))
                last_save = time.time()
    finally:
        save_state(statepath, state_obj(role, archive, best, counts, t_start, True,
                                        {'trial': trial}))
        log('DONE role=%d best=%.12f D=%s trials=%d valid=%d sec=%.1f'
            % (role, best['R_phi'], best['D'], trial, counts['valid_evals'],
               time.time() - t_start))
        logf.close()


def role_configs(profile='main'):
    if profile == 'wave2':
        cfg = role_configs('main')
        cfg[0].update({'mix': MIX_MID, 't0s': [.02, .04, .07, .10], 'L': 64,
                       'p_repair': .30, 'max_repair_steps': 10, 'max_bad_repair': 40})
        cfg[1].update({'seed_policy': 'archive', 'mix': MIX_MIX,
                       't0s': [.025, .05, .09, .14], 'L': 64,
                       'p_repair': .30, 'max_repair_steps': 10, 'max_bad_repair': 40})
        cfg[2].update({'seed_policy': 'mix', 'mix': MIX_EVO,
                       't0s': [.03, .06, .10, .14], 'L': 70,
                       'p_repair': .28, 'max_repair_steps': 10, 'max_bad_repair': 40})
        cfg[3].update({'seed_policy': 'archive', 'mix': MIX_MID,
                       't0s': [.05, .08, .12, .18], 'L': 64,
                       'p_repair': .30, 'max_repair_steps': 10, 'max_bad_repair': 40})
        cfg[5].update({'t0s': [.05, .10, .20], 'L': 50})
        cfg[7].update({'repair_steps': 16, 'L': 40})
        return cfg
    return {
        0: {'ctype': 'anneal', 'seed': 2026127200, 'seed_policy': 'best',
            'mix': MIX_LOW, 't0s': [.004, .006, .01, .015, .025, .04], 'L': 320,
            'p_repair': .25, 'max_repair_steps': 8, 'max_bad_repair': 24},
        1: {'ctype': 'anneal', 'seed': 2026127201, 'seed_policy': 'best',
            'mix': MIX_MID, 't0s': [.01, .015, .02, .03, .045, .06], 'L': 300,
            'p_repair': .25, 'max_repair_steps': 9, 'max_bad_repair': 32},
        2: {'ctype': 'anneal', 'seed': 2026127202, 'seed_policy': 'mix',
            'mix': MIX_MIX, 't0s': [.008, .015, .025, .04, .06], 'L': 320,
            'p_repair': .22, 'max_repair_steps': 8, 'max_bad_repair': 28},
        3: {'ctype': 'anneal', 'seed': 2026127203, 'seed_policy': 'archive',
            'mix': MIX_EVO, 't0s': [.006, .012, .02, .03, .05], 'L': 300,
            'p_repair': .22, 'max_repair_steps': 8, 'max_bad_repair': 28},
        4: {'ctype': 'order', 'seed': 2026127204, 't0s': [.005, .01, .02, .04, .08], 'L': 160},
        5: {'ctype': 'coupling', 'seed': 2026127205, 't0s': [.02, .04, .08, .15], 'L': 70},
        6: {'ctype': 'deterministic', 'seed': 2026127206},
        7: {'ctype': 'peer_wide', 'seed': 2026127207, 'repair_steps': 14, 'L': 60},
    }


def worker_main(role, cfg, deadline, logpath, statepath):
    ctype = cfg['ctype']
    try:
        if ctype == 'anneal':
            worker_anneal(role, cfg, deadline, logpath, statepath)
        elif ctype == 'order':
            worker_order(role, cfg, deadline, logpath, statepath)
        elif ctype == 'coupling':
            worker_coupling(role, cfg, deadline, logpath, statepath)
        elif ctype == 'deterministic':
            worker_deterministic(role, cfg, deadline, logpath, statepath)
        elif ctype == 'peer_wide':
            worker_peer_wide(role, cfg, deadline, logpath, statepath)
    except Exception as e:
        import traceback
        with open(logpath, 'a') as f:
            f.write('WORKER ERROR role=%d %r\n%s\n' % (role, e, traceback.format_exc()))
        raise


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds', type=float, default=360.0)
    ap.add_argument('--roles', type=str, default='0,1,2,3,4,5,6,7')
    ap.add_argument('--tag', type=str, default='phase72w2')
    ap.add_argument('--profile', type=str, default='main')
    args = ap.parse_args()
    roles = [int(x) for x in args.roles.split(',') if x != '']
    cfg_all = role_configs(args.profile)
    deadline = time.time() + args.seconds
    # baseline best_known exists
    if not os.path.exists(BEST_PATH):
        tmp = BEST_PATH + '.tmp.init'
        with open(tmp, 'w') as f:
            json.dump({'K': K24, 'R_phi': BASELINE_RPHI, 'D': 22759, 'rank': 8}, f, indent=1)
        os.replace(tmp, BEST_PATH)
    procs = []
    for evk in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        os.environ[evk] = '1'
    ctx = mp.get_context('spawn')
    for role in roles:
        logpath = os.path.join(OUT, 'w%d.log' % role)
        statepath = os.path.join(OUT, 'w%d_state.json' % role)
        with open(logpath, 'w') as f:
            f.write('START role=%d t=%.3f budget=%.1f tag=%s\n'
                    % (role, time.time(), args.seconds, args.tag))
        p = ctx.Process(target=worker_main, args=(role, cfg_all[role], deadline, logpath, statepath))
        p.start()
        procs.append((role, p))
    for role, p in procs:
        p.join()
    summary = {'seconds_requested': args.seconds, 'tag': args.tag,
               'wall_end': time.time(), 'roles': {}}
    best_all = None
    for role, p in procs:
        statepath = os.path.join(OUT, 'w%d_state.json' % role)
        d = read_json(statepath) or {}
        rec = d.get('best')
        summary['roles'][str(role)] = {
            'exitcode': p.exitcode,
            'best_R_phi': rec.get('R_phi') if isinstance(rec, dict) else None,
            'best_D': rec.get('D') if isinstance(rec, dict) else None,
            'counts': d.get('counts'), 'wall': d.get('wall'), 'complete': d.get('complete')}
        if isinstance(rec, dict) and len(rec.get('K', [])) == 8:
            if best_all is None or rec['R_phi'] < best_all['R_phi']:
                best_all = rec
    summary['best'] = best_all
    summary['best_known_file'] = read_json(BEST_PATH)
    with open(os.path.join(OUT, '03_search_summary.json'), 'w') as f:
        json.dump(summary, f, indent=1)
    print('SEARCH DONE best', best_all['R_phi'] if best_all else None,
          'D', best_all['D'] if best_all else None)
    for role in roles:
        r = summary['roles'][str(role)]
        print(' role', role, 'exit', r['exitcode'], 'best', r['best_R_phi'], 'D', r['best_D'],
              'wall', r['wall'], 'counts', {k: v for k, v in (r['counts'] or {}).items()
                                             if k in ('proposals', 'valid_evals', 'chains',
                                                      'improvements', 'order_evals',
                                                      'random_trials', 'random_hits',
                                                      'repairs_ok', 'repairs_attempted',
                                                      'shear_done', 'single_entry')})


if __name__ == '__main__':
    main()
