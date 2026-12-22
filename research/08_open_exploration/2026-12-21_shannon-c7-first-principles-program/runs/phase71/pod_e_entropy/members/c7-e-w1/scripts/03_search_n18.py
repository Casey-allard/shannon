"""03_search_n18.py -- Phase69 w2 deep multi-start n18 search driver.

Adapted from the verified Phase69 w2 driver.  Phase71 w1 pinned baseline is the
Phase69 final n18 record R_phi=.8201487036600299 (D2069, rank6, bad0).  The
direct anneal/evolution roles 0,1,2,3 are used here.  Older auxiliary roles in
this reference file are retained only for provenance and are not part of the
Phase69 runs; Phase69 adds a dedicated order-SA worker in 04_order_sa.py.

Roles (spawned processes, each checkpoints outputs/w<role>_state.json):
 0 anneal_new_low   : SA around current best n18 record (low T, edits+shears+perm)
 1 anneal_new_mid   : SA around best n18 (medium/high T, wide moves, repairs)
 2 anneal_mixseeds  : multi-seed SA from baseline/n18old/n9+n9/n12+L+L/K6^3/archive
 3 evolution        : archive/crossover-driven evolutionary SA
 4 fibration_n15line: SA over all hitting extensions [K15'|A;0|L] (A-space, skip hit)
 5 factor15         : independent n15 rank5 hitting search (n15_fast), lifts every new
                      factor best to n18 = K15 (+) line and records n18 metrics
 6 random_restart   : random-subspace penalty annealing on bad-count + hitting SA
 7 lifter_polish    : monitors peer w1 n15 outputs, lifts every new best to n18,
                      order-hillclimbs, deterministic single/shear/swap polish of best

Run: pinned python -B -W error scripts/03_search_n18.py --seconds 240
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
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
spec15 = importlib.util.spec_from_file_location('n15fast', os.path.join(HERE, 'n15_fast.py'))
f15 = importlib.util.module_from_spec(spec15)
spec15.loader.exec_module(f15)

BASELINE_RPHI = 0.8201487036600299
N18_RANK, N18_N = 6, 18
MEMBERS = os.path.normpath(os.path.join(ROOT, '..'))
W1_OUT = os.path.join(MEMBERS, 'c7-e-w1', 'outputs')

K15NEW = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
LINE = np.array([[1, 2, 3]], dtype=np.int64)
D153 = np.array([[1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
                 [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
                 [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
                 [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0]], dtype=np.int64)
K6 = np.array([[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]], dtype=np.int64)
K9 = np.array([[1, 0, 4, 3, 5, 1, 0, 6, 0],
               [0, 1, 2, 0, 0, 4, 0, 5, 3],
               [0, 0, 0, 0, 0, 0, 1, 2, 3]], dtype=np.int64)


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


def fixed_seeds():
    with open(os.path.join(OUT, 'baseline_best_known.json')) as f:
        K18 = np.array(json.load(f)['K'], dtype=np.int64) % 7
    seeds = {
        'n18_D2069_final': K18,
        'n9n9': bdiag([K9, K9]),
        'n12L2': bdiag([D153, LINE, LINE]),
        'K6_3': bdiag([K6, K6, K6]),
        'n9n6L': bdiag([K9, K6, LINE]),
    }
    # old D1689 record kept only as a diversity seed (not the warm-start path)
    oldp = os.path.join(OUT, 'old_D1689_best_known.json')
    if os.path.exists(oldp):
        with open(oldp) as f:
            seeds['n18_old_D1689'] = np.array(json.load(f)['K'], dtype=np.int64) % 7
    return seeds


def compact(rec):
    return {
        'K': [[int(x) for x in row] for row in rec['K']],
        'pivots': [int(x) for x in rec['pivots']],
        'rank': int(rec['rank']),
        'hit_bad': int(rec['hit_bad']) if rec.get('hit_bad') is not None else None,
        'D': int(rec['D']), 'Z': float(rec['Z']), 'E_a': float(rec['E_a']),
        'target': float(rec['target']), 'C_full': float(rec['C_full']),
        'R_phi': float(rec['R_phi']), 'R2': float(rec['R2']),
        'R_J': float(rec['R_J']), 'R_full': float(rec['R_full']),
    }


def add_to_archive(archive, crec, cap=3, maxlen=90):
    kk = tuple(sum(crec['K'], [])) if isinstance(crec['K'][0], list) else tuple(crec['K'])
    for idx, r in enumerate(archive):
        rk = tuple(sum(r['K'], [])) if isinstance(r['K'][0], list) else tuple(r['K'])
        if rk == kk:
            if crec['R_phi'] < r['R_phi'] - 1e-14:
                archive[idx] = crec
            break
    else:
        archive.append(crec)
    archive.sort(key=lambda r: r['R_phi'])
    counts = {}
    out = []
    for r in archive:
        key = (r['D'], round(r['R_phi'], 10))
        counts[key] = counts.get(key, 0) + 1
        if counts[key] <= cap:
            out.append(r)
        if len(out) >= maxlen:
            break
    return out


def save_state(path, obj):
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


class Ev18:
    def __init__(self):
        self.cache = {}
        self.counts = Counter()

    def calc(self, R, piv, bad=0):
        D, wt = lib.buildD(R)
        st = lib.stats_from_D(D, wt)
        rec = {'K': R, 'pivots': tuple(piv), 'rank': 6, 'hit_bad': bad}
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
        self.cache[key] = rec
        self.counts['valid_unique'] += 1
        return rec


class Ev15:
    def __init__(self):
        self.cache = {}
        self.counts = Counter()

    def calc(self, R, piv, bad=0):
        D, wt = f15.buildD15(R)
        st = lib.stats_from_D(D, wt, n=15)
        rec = {'K': R, 'pivots': tuple(piv), 'rank': 5, 'hit_bad': bad}
        rec.update(st)
        return rec

    def eval_trusted(self, K):
        rr = f15.rref15(K)
        if rr is None:
            return None
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        if key in self.cache:
            v = self.cache[key]
            return v if isinstance(v, dict) else None
        rec = self.calc(R, piv, 0)
        self.cache[key] = rec
        self.counts['valid_unique'] += 1
        return rec


def free_cols_of(K):
    """Non-pivot columns of an RREF matrix (pivot-column edits are row ops)."""
    rr = lib.rref_mod7(K)
    if rr is None:
        return list(range(K.shape[1]))
    pivot = set(rr[1])
    return [j for j in range(K.shape[1]) if j not in pivot]


def propose(cur, archive, rng, mix, nr, nc):
    """Generic move on an RREF (nr x nc) generator matrix.

    Entry-edit moves are restricted to non-pivot (free) columns: editing a
    pivot-column entry of an RREF matrix is only a row operation and leaves the
    subspace identical.  Adds hitting-safe column sign flips and hitting-checked
    column scalings, plus sparse-row replacements and multi-row replacement.
    """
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
    free = free_cols_of(K)

    def edit_entry(KK):
        i = rng.randrange(nr)
        j = rng.choice(free) if free else rng.randrange(nc)
        KK[i, j] = (int(KK[i, j]) + rng.randrange(1, 7)) % 7

    if name == 'single':
        edit_entry(K)
    elif name == 'double':
        for _ in range(2):
            edit_entry(K)
    elif name == 'triple':
        for _ in range(3):
            edit_entry(K)
    elif name == 'multi':
        k = rng.choices([2, 3, 4, 5, 6, 8, 10, 12], weights=[.24, .20, .16, .12, .10, .08, .06, .04])[0]
        for _ in range(k):
            edit_entry(K)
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
    elif name == 'col_sign':
        j = rng.randrange(nc)
        K[:, j] = (-K[:, j]) % 7
        safe = True
    elif name == 'col_scale':
        j = rng.randrange(nc)
        a = rng.choice([2, 3, 4, 5])
        K[:, j] = (a * K[:, j]) % 7
    elif name == 'row_sparse_add':
        i = rng.randrange(nr)
        kk = rng.choices([1, 2, 3, 4, 6], weights=[.30, .26, .20, .14, .10])[0]
        for p in rng.sample(free, min(kk, len(free))) if free else rng.sample(range(nc), kk):
            K[i, p] = (int(K[i, p]) + rng.randrange(1, 7)) % 7
    elif name == 'row_replace':
        i = rng.randrange(nr)
        r = rng.random()
        if archive and r < 0.45:
            P = np.array(rng.choice(archive)['K'], dtype=np.int64) % 7
            K[i] = P[rng.randrange(nr)]
        elif r < 0.85:
            K[i] = 0
            kk = rng.choices([2, 3, 4, 5, 6], weights=[.20, .28, .24, .16, .12])[0]
            for p in rng.sample(range(nc), kk):
                K[i, p] = rng.randrange(1, 7)
        else:
            K[i] = np.array([rng.randrange(7) for _ in range(nc)], dtype=np.int64)
    elif name == 'multi_row_replace':
        kk = rng.choice([2, 3])
        rows = rng.sample(range(nr), kk)
        for i in rows:
            if archive and rng.random() < 0.6:
                P = np.array(rng.choice(archive)['K'], dtype=np.int64) % 7
                K[i] = P[rng.randrange(nr)]
            else:
                K[i] = 0
                for p in rng.sample(range(nc), rng.choice([2, 3, 4, 5, 6])):
                    K[i, p] = rng.randrange(1, 7)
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
            if rng.random() < 0.60:
                for _ in range(rng.choice([1, 2, 3])):
                    i = rng.randrange(nr)
                    j = rng.choice(free) if free else rng.randrange(nc)
                    K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
        else:
            edit_entry(K)
    else:
        edit_entry(K)
    return K, safe, name


def repair_rref(R, b, rng, maxsteps, hitfunc):
    """Greedy/annealed single-free-entry repair of hitting bad-count b."""
    cur = R.copy()
    cb = b
    steps = 0
    nr, nc = R.shape
    free = free_cols_of(R)
    for st in range(maxsteps):
        if free:
            i = rng.randrange(nr); j = rng.choice(free)
        else:
            i = rng.randrange(nr); j = rng.randrange(nc)
        nv = (int(cur[i, j]) + rng.randrange(1, 7)) % 7
        R2 = cur.copy()
        R2[i, j] = nv
        rr = lib.rref_mod7(R2)
        if rr is None:
            continue
        R2 = rr[0]
        nb = hitfunc(R2)
        steps += 1
        if nb <= cb or rng.random() < 0.06:
            cur = R2
            cb = nb
        if cb == 0:
            return cur, steps
    return None, steps


def read_w1_candidates():
    out = []
    for fn in ('02_deep_search_results.json', '02_checkpoint.json'):
        p = os.path.join(W1_OUT, fn)
        if not os.path.exists(p):
            continue
        try:
            with open(p) as f:
                d = json.load(f)
        except Exception:
            continue
        b = d.get('best')
        if not isinstance(b, dict):
            continue
        key = b.get('key')
        if isinstance(key, str):
            try:
                key = json.loads(key)
            except Exception:
                continue
        if not isinstance(key, list) or len(key) != 5:
            continue
        order = b.get('order') or list(range(15))
        out.append({'name': fn, 'fn': fn, 'K15': [[int(x) for x in row] for row in key],
                    'order': [int(x) for x in order], 'R_phi': b.get('R_phi'),
                    'D': b.get('D'), 'mtime': os.path.getmtime(p)})
    out.sort(key=lambda x: (x['R_phi'] if x['R_phi'] is not None else 9e9))
    return out


def import_peers(archive, own_role):
    files = sorted(glob.glob(os.path.join(OUT, 'w*_state.json')))
    added = 0
    for p in files:
        base = os.path.basename(p)
        try:
            r = int(base[1:].split('_')[0])
        except Exception:
            continue
        if r == own_role:
            continue
        try:
            with open(p) as f:
                d = json.load(f)
        except Exception:
            continue
        recs = []
        if isinstance(d.get('best_n18'), dict):
            recs.append(d['best_n18'])
        if isinstance(d.get('best'), dict) and len(d['best'].get('K', [])) == 6:
            recs.append(d['best'])
        recs += d.get('archive_top', [])[:20]
        for rec in recs:
            if not isinstance(rec, dict) or len(rec.get('K', [])) != 6:
                continue
            if len(rec['K'][0]) != 18:
                continue
            try:
                archive = add_to_archive(archive, rec)
                added += 1
            except Exception:
                pass
    return archive, added


def worker_anneal(role, cfg, deadline, logpath, statepath):
    rng = random.Random(cfg['seed'])
    ev = Ev18()
    archive = []
    best = None
    counts = Counter()
    logf = open(logpath, 'a')

    def log(msg):
        logf.write(msg + '\n'); logf.flush()

    seeds = fixed_seeds()
    seed_recs = []
    for nm, K in seeds.items():
        rec = ev.eval_trusted(K)
        if rec is None:
            continue
        crec = compact(rec); crec['name'] = nm
        archive = add_to_archive(archive, crec)
        seed_recs.append(crec)
        if best is None or crec['R_phi'] < best['R_phi']:
            best = crec
    # current best_known (lifted w1 or previous)
    bk_path = os.path.join(OUT, 'best_known.json')
    if os.path.exists(bk_path):
        try:
            with open(bk_path) as f:
                bk = json.load(f)
            K = np.array(bk['K'], dtype=np.int64) % 7
            rec = ev.eval_trusted(K)
            if rec is not None:
                cr = compact(rec)
                archive = add_to_archive(archive, cr)
                seed_recs.append(cr)
                if cr['R_phi'] < best['R_phi']:
                    best = cr
        except Exception:
            pass
    log('INIT role=%s seeds=%d best=%.12f D=%s' % (role, len(seed_recs), best['R_phi'], best['D']))
    t_start = time.time()
    save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                           'archive_top': archive[:60], 'counts': dict(counts),
                           'complete': False, 'wall': 0.0})
    mix = cfg['mix']
    chain = 0
    last_save = time.time()
    try:
        while time.time() < deadline:
            # refresh best from peers / best_known file
            if chain % 2 == 0:
                archive, added = import_peers(archive, role)
                if added:
                    counts['peer_recs_imported'] += added
                if os.path.exists(bk_path):
                    try:
                        with open(bk_path) as f:
                            bk = json.load(f)
                        cr = bk if 'pivots' in bk and 'R_phi' in bk else None
                        if cr is not None and len(cr.get('K', [])) == 6:
                            if cr['R_phi'] < best['R_phi'] - 1e-12:
                                best = cr
                            if cr['R_phi'] <= best['R_phi'] + 1e-9:
                                archive = add_to_archive(archive, cr)
                    except Exception:
                        pass
                # own best vs archive top
                if archive and archive[0]['R_phi'] < best['R_phi'] - 1e-12:
                    best = archive[0]
            # choose seed
            policy = cfg['seed_policy']
            if policy == 'archive':
                pool = archive[:min(len(archive), 30)]
                seed = rng.choice(pool) if rng.random() < 0.8 else rng.choice(archive)
            elif policy == 'mix':
                if chain % len(seed_recs + archive[:10]) < len(seed_recs):
                    seed = rng.choice(seed_recs)
                else:
                    seed = rng.choice(archive[:min(len(archive), 20)])
                if rng.random() < 0.45:
                    seed = rng.choice(archive[:min(len(archive), 10)])
            else:  # best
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
                if st % 16 == 0 and time.time() > deadline:
                    break
                K2, safe, tag = propose(curK, archive, rng, mix, 6, 18)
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
                if rec is None and key not in ev.cache:
                    if safe:
                        bad = 0
                    else:
                        bad = lib.hitting_bad(R)
                    if bad != 0:
                        ev.cache[key] = False
                        counts['hitfail'] += 1
                        if bad <= cfg['max_bad_repair'] and rng.random() < cfg['p_repair']:
                            counts['repairs_attempted'] += 1
                            Rr, steps = repair_rref(R, bad, rng, cfg['max_repair_steps'], lib.hitting_bad)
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
                                ev.cache[key2] = rec
                                counts['valid_unique'] += 1
                                counts['valid_evals'] += 1
                        else:
                            continue
                    else:
                        rec = ev.calc(R, piv, 0)
                        ev.cache[key] = rec
                        counts['valid_unique'] += 1
                        counts['valid_evals'] += 1
                elif rec is None:
                    # key cached as False -> previously known non-hitting
                    counts['hitfail_cached'] += 1
                    continue
                if rec is None:
                    continue
                if tag in ('shear', 'multi_shear', 'single', 'double', 'triple', 'multi', 'row_sparse_add', 'crossover', 'col_sign', 'col_scale', 'multi_row_replace', 'row_replace'):
                    counts['feasible_' + tag] += 1
                crec = compact(rec)
                is_best = rec['R_phi'] < best['R_phi'] - 1e-10
                archive = add_to_archive(archive, crec)
                if is_best:
                    best = crec
                    counts['improvements'] += 1
                    log('*** IMPROVED role=%d chain=%d step=%d R_phi=%.12f D=%d t=%.1f tag=%s'
                        % (role, chain, st, best['R_phi'], best['D'], time.time() - t_start, tag))
                    save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                                           'archive_top': archive[:60], 'counts': dict(counts),
                                           'chain': chain, 'step': st,
                                           'wall': round(time.time() - t_start, 2), 'complete': False})
                    last_save = time.time()
                temp = T0 * max(0.0, 1.0 - st / L) ** 1.3 + 1e-5
                if rec['R_phi'] < cval or rng.random() < math.exp(-(rec['R_phi'] - cval) / temp):
                    curK = np.array(rec['K'], dtype=np.int64)
                    cval = float(rec['R_phi'])
                    counts['accepted'] += 1
                if time.time() - last_save > 12.0:
                    save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                                           'archive_top': archive[:60], 'counts': dict(counts),
                                           'chain': chain, 'step': st,
                                           'wall': round(time.time() - t_start, 2), 'complete': False})
                    last_save = time.time()
            chain += 1
            counts['chains'] += 1
            log('CHAIN role=%d ch=%d bestchain=%.9f best=%.12f D=%d arch=%d props=%d valid=%d sec=%.1f'
                % (role, chain, cval, best['R_phi'], best['D'], len(archive),
                   counts['proposals'], counts['valid_evals'], time.time() - t_start))
            if chain % 2 == 0 or best['R_phi'] < BASELINE_RPHI - 1e-9:
                save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                                       'archive_top': archive[:60], 'counts': dict(counts),
                                       'chain': chain, 'wall': round(time.time() - t_start, 2),
                                       'complete': False})
    finally:
        state = {'role': role, 'best': best, 'best_n18': best,
                 'archive_top': archive[:60], 'counts': dict(counts),
                 'chains': chain, 'wall': round(time.time() - t_start, 2), 'complete': True}
        save_state(statepath, state)
        log('DONE role=%d best=%.12f D=%s props=%d valid=%d sec=%.1f'
            % (role, best['R_phi'], best['D'], counts['proposals'], counts['valid_evals'],
               time.time() - t_start))
        logf.close()


def worker_fibration(role, cfg, deadline, logpath, statepath):
    """SA over hitting extensions K = [U0 | A ; 0 | L], A free cols 1,2 of 3, U0 fixed per chain."""
    rng = random.Random(cfg['seed'])
    ev = Ev18()
    archive = []
    best = None
    counts = Counter()
    logf = open(logpath, 'a')

    def log(msg):
        logf.write(msg + '\n'); logf.flush()

    t_start = time.time()
    # baseline trusted
    base = bdiag([np.array(K15NEW, dtype=np.int64), LINE])
    rec0 = ev.eval_trusted(base)
    best = compact(rec0)
    archive = add_to_archive(archive, best)
    free_cols = [1, 2]
    chain = 0
    last_save = time.time()
    try:
        while time.time() < deadline:
            # current U0: latest w1 factor reordered and RREF15, else K15NEW
            U0 = np.array(K15NEW, dtype=np.int64)
            cands = read_w1_candidates()
            if cands:
                try:
                    c = cands[0]
                    K15o = np.array(c['K15'], dtype=np.int64) % 7
                    K15o = K15o[:, c['order']]
                    rr = f15.rref15(K15o)
                    if rr is not None:
                        U0 = rr[0]
                except Exception:
                    pass
            # A states: (5,3) with col0=0
            As = []
            def evalA(Am):
                K = np.zeros((6, 18), dtype=np.int64)
                K[:5, :15] = U0
                K[:5, 15:] = Am
                K[5, 15:] = [1, 2, 3]
                key = None
                rr = lib.rref_mod7(K)
                if rr is None:
                    return None
                R, piv = rr
                kb = R.astype(np.uint8).tobytes()
                if kb in ev.cache:
                    v = ev.cache[kb]
                    return v if isinstance(v, dict) else None
                rec = ev.calc(R, piv, 0)
                ev.cache[kb] = rec
                counts['valid_evals'] += 1
                counts['valid_unique'] += 1
                return rec
            # always evaluate A=0 (product lift of current U0) and track it
            recZ = evalA(np.zeros((5, 3), dtype=np.int64))
            if recZ is not None:
                crecZ = compact(recZ)
                archive = add_to_archive(archive, crecZ)
                if recZ['R_phi'] < best['R_phi'] - 1e-10:
                    best = crecZ
                    counts['improvements'] += 1
                    log('*** FIB ZERO BEST role=%d ch=%d R_phi=%.12f D=%d'
                        % (role, chain, best['R_phi'], best['D']))
                    save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                                           'archive_top': archive[:60], 'counts': dict(counts),
                                           'chain': chain, 'wall': round(time.time() - t_start, 2),
                                           'complete': False})
            A = np.zeros((5, 3), dtype=np.int64)
            if rng.random() < 0.55:
                nz = rng.choice([1, 2, 3, 4])
                for _ in range(nz):
                    i = rng.randrange(5); j = rng.choice(free_cols)
                    A[i, j] = rng.randrange(1, 7)
            Acur = A.copy()
            recA = evalA(Acur)
            if recA is None:
                chain += 1
                continue
            crecA = compact(recA)
            archive = add_to_archive(archive, crecA)
            if recA['R_phi'] < best['R_phi'] - 1e-10:
                best = crecA
                counts['improvements'] += 1
                log('*** FIB A0/U0 BEST role=%d ch=%d R_phi=%.12f D=%d'
                    % (role, chain, best['R_phi'], best['D']))
                save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                                       'archive_top': archive[:60], 'counts': dict(counts),
                                       'chain': chain, 'wall': round(time.time() - t_start, 2),
                                       'complete': False})
            cval = recA['R_phi']
            T0 = rng.choice(cfg['t0s'])
            L = cfg['L']
            for st in range(L):
                if st % 16 == 0 and time.time() > deadline:
                    break
                counts['proposals'] += 1
                A2 = Acur.copy()
                u = rng.random()
                if u < 0.55:
                    i = rng.randrange(5); j = rng.choice(free_cols)
                    A2[i, j] = (int(A2[i, j]) + rng.randrange(1, 7)) % 7
                elif u < 0.82:
                    for _ in range(2):
                        i = rng.randrange(5); j = rng.choice(free_cols)
                        A2[i, j] = (int(A2[i, j]) + rng.randrange(1, 7)) % 7
                elif u < 0.92:
                    for _ in range(3):
                        i = rng.randrange(5); j = rng.choice(free_cols)
                        A2[i, j] = (int(A2[i, j]) + rng.randrange(1, 7)) % 7
                elif u < 0.97:
                    # random row reset
                    i = rng.randrange(5)
                    A2[i] = 0
                    for j in free_cols:
                        A2[i, j] = rng.randrange(7)
                else:
                    # crossover rows within chain population As
                    if As:
                        B = rng.choice(As)
                        i = rng.randrange(5)
                        A2[i] = B[i]
                    else:
                        i = rng.randrange(5); j = rng.choice(free_cols)
                        A2[i, j] = (int(A2[i, j]) + rng.randrange(1, 7)) % 7
                rec2 = evalA(A2)
                if rec2 is None:
                    continue
                crec = compact(rec2)
                archive = add_to_archive(archive, crec)
                if rec2['R_phi'] < best['R_phi'] - 1e-10:
                    best = crec
                    counts['improvements'] += 1
                    log('*** IMPROVED fib role=%d ch=%d st=%d R_phi=%.12f D=%d A=%s'
                        % (role, chain, st, best['R_phi'], best['D'], A2.tolist()))
                    save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                                           'archive_top': archive[:60], 'counts': dict(counts),
                                           'chain': chain, 'step': st,
                                           'wall': round(time.time() - t_start, 2), 'complete': False})
                    last_save = time.time()
                temp = T0 * max(0.0, 1.0 - st / L) ** 1.3 + 1e-5
                if rec2['R_phi'] < cval or rng.random() < math.exp(-(rec2['R_phi'] - cval) / temp):
                    Acur = A2
                    cval = rec2['R_phi']
                    counts['accepted'] += 1
                    As.append(Acur.copy())
                    if len(As) > 12:
                        As.pop(0)
                if time.time() - last_save > 12.0:
                    save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                                           'archive_top': archive[:60], 'counts': dict(counts),
                                           'chain': chain, 'step': st,
                                           'wall': round(time.time() - t_start, 2), 'complete': False})
                    last_save = time.time()
            chain += 1
            counts['chains'] += 1
            log('CHAIN fib role=%d ch=%d bestchain=%.9f best=%.12f D=%d arch=%d props=%d evals=%d sec=%.1f'
                % (role, chain, cval, best['R_phi'], best['D'], len(archive),
                   counts['proposals'], counts['valid_evals'], time.time() - t_start))
    finally:
        state = {'role': role, 'best': best, 'best_n18': best,
                 'archive_top': archive[:60], 'counts': dict(counts),
                 'chains': chain, 'wall': round(time.time() - t_start, 2), 'complete': True}
        save_state(statepath, state)
        log('DONE fib role=%d best=%.12f D=%s props=%d evals=%d sec=%.1f'
            % (role, best['R_phi'], best['D'], counts['proposals'], counts['valid_evals'],
               time.time() - t_start))
        logf.close()


def _phase65_seed_archive():
    out = []
    base = os.path.normpath(os.path.join(ROOT, '..', '..', '..', '..', 'phase65', 'pod_s_spectral',
                                         'w1_n15_anneal', 'outputs'))
    for fn in ('01_n15_state_b.json', '01_n15_state_c.json', '01_n15_state.json'):
        p = os.path.join(base, fn)
        if not os.path.exists(p):
            continue
        try:
            with open(p) as f:
                d = json.load(f)
        except Exception:
            continue
        for r in d.get('archive_top50', [])[:12]:
            try:
                K = np.array(r['K'], dtype=np.int64) % 7
                if K.shape == (5, 15):
                    out.append(K)
            except Exception:
                pass
    return out


def worker_factor15(role, cfg, deadline, logpath, statepath):
    rng = random.Random(cfg['seed'])
    ev15 = Ev15()
    ev18 = Ev18()
    archive = []
    best = None
    best_n18 = None
    counts = Counter()
    logf = open(logpath, 'a')

    def log(msg):
        logf.write(msg + '\n'); logf.flush()

    def reg(rec15):
        nonlocal best, best_n18, archive
        c = compact(rec15)
        archive = add_to_archive(archive, c)
        if best is None or c['R_phi'] < best['R_phi'] - 1e-12:
            best = c

    def lift_check(K15, tag=''):
        nonlocal best_n18
        K18 = f15.lift18(np.array(K15, dtype=np.int64) % 7)
        rec18 = ev18.eval_trusted(K18)
        if rec18 is None:
            return None
        c18 = compact(rec18)
        c18['tag'] = 'lift15:' + tag
        if best_n18 is None or c18['R_phi'] < best_n18['R_phi'] - 1e-12:
            best_n18 = c18
            counts['lift_improvements'] += 1
            log('*** n18-LIFT IMPROVED role=%d R_phi=%.12f D=%d tag=%s'
                % (role, c18['R_phi'], c18['D'], tag))
            save_state(statepath, {'role': role, 'best': best, 'best_n18': best_n18,
                                   'archive_top': archive[:60], 'counts': dict(counts),
                                   'wall': round(time.time() - t_start, 2), 'complete': False})
        return c18

    t_start = time.time()
    # seeds: w1 current best ordered, K15NEW, old n15 baselines, phase65 archives
    seed_list = []
    cands = read_w1_candidates()
    for cnd in cands[:1]:
        try:
            K15o = np.array(cnd['K15'], dtype=np.int64) % 7
            K15o = K15o[:, cnd['order']]
            rr = f15.rref15(K15o)
            if rr is not None:
                seed_list.append(('w1best', rr[0]))
        except Exception:
            pass
    seed_list.append(('n15new', np.array(K15NEW, dtype=np.int64)))
    D153L = np.vstack([np.hstack([D153, np.zeros((4, 3), dtype=np.int64)]),
                       np.hstack([np.zeros((1, 12), dtype=np.int64), LINE])])
    seed_list.append(('D153L', D153L))
    for i, K in enumerate(_phase65_seed_archive()):
        seed_list.append(('p65arch%d' % i, K))
    for nm, K in seed_list:
        rec = ev15.eval_trusted(K)
        if rec is None:
            continue
        c = compact(rec); c['name'] = nm
        archive = add_to_archive(archive, c)
        if best is None or c['R_phi'] < best['R_phi'] - 1e-12:
            best = c
        if nm in ('w1best', 'n15new'):
            lift_check(rec['K'], nm)
    log('INIT factor15 role=%d seeds=%d best=%.12f D=%s best_n18=%s'
        % (role, len(seed_list), best['R_phi'], best['D'],
           best_n18['R_phi'] if best_n18 else None))
    save_state(statepath, {'role': role, 'best': best, 'best_n18': best_n18,
                           'archive_top': archive[:60], 'counts': dict(counts),
                           'wall': 0.0, 'complete': False})
    mix = cfg['mix']
    chain = 0
    last_save = time.time()
    try:
        while time.time() < deadline:
            # refresh w1 best as seed and monitor
            if chain % 3 == 0:
                archive, added = import_peers(archive, role)
                if added:
                    counts['peer_recs_imported'] += added
                cs = read_w1_candidates()
                if cs:
                    try:
                        K15o = np.array(cs[0]['K15'], dtype=np.int64) % 7
                        K15o = K15o[:, cs[0]['order']]
                        rr = f15.rref15(K15o)
                        if rr is not None:
                            rec = ev15.eval_trusted(rr[0])
                            if rec is not None:
                                c = compact(rec)
                                c['R_phi'] = min(c['R_phi'], cs[0]['R_phi']) if cs[0]['R_phi'] else c['R_phi']
                                archive = add_to_archive(archive, c)
                                if c['R_phi'] < best['R_phi'] - 1e-12:
                                    best = c
                    except Exception:
                        pass
            if rng.random() < 0.65:
                seed = best
            elif rng.random() < 0.8:
                seed = rng.choice(archive[:min(len(archive), 15)])
            else:
                seed = rng.choice(archive)
            curK = np.array(seed['K'], dtype=np.int64) % 7
            cval = float(seed['R_phi'])
            T0 = rng.choice(cfg['t0s'])
            L = cfg['L']
            for st in range(L):
                if st % 16 == 0 and time.time() > deadline:
                    break
                K2, safe, tag = propose(curK, archive, rng, mix, 5, 15)
                counts['proposals'] += 1
                rr = f15.rref15(K2)
                if rr is None:
                    counts['rankfail'] += 1
                    continue
                R, piv = rr
                key = R.astype(np.uint8).tobytes()
                rec = None
                if key in ev15.cache:
                    v = ev15.cache[key]
                    if isinstance(v, dict):
                        rec = v
                        counts['cache_hits'] += 1
                if rec is None and key not in ev15.cache:
                    if safe:
                        bad = 0
                    else:
                        bad = f15.hitting_bad15(R)
                    if bad != 0:
                        ev15.cache[key] = False
                        counts['hitfail'] += 1
                        if bad <= cfg['max_bad_repair'] and rng.random() < cfg['p_repair']:
                            counts['repairs_attempted'] += 1
                            Rr, steps = repair_rref(R, bad, rng, cfg['max_repair_steps'],
                                                    f15.hitting_bad15)
                            counts['repair_steps'] += steps
                            if Rr is None:
                                counts['repair_failed'] += 1
                                continue
                            counts['repairs_ok'] += 1
                            rr2 = f15.rref15(Rr)
                            Rr, pivr = rr2
                            key2 = Rr.astype(np.uint8).tobytes()
                            if key2 in ev15.cache and isinstance(ev15.cache[key2], dict):
                                rec = ev15.cache[key2]
                            else:
                                rec = ev15.calc(Rr, pivr, 0)
                                ev15.cache[key2] = rec
                                counts['valid_unique'] += 1
                                counts['valid_evals'] += 1
                        else:
                            continue
                    else:
                        rec = ev15.calc(R, piv, 0)
                        ev15.cache[key] = rec
                        counts['valid_unique'] += 1
                        counts['valid_evals'] += 1
                elif rec is None:
                    counts['hitfail_cached'] += 1
                    continue
                if rec is None:
                    continue
                is_best = rec['R_phi'] < best['R_phi'] - 1e-10
                crec = compact(rec)
                archive = add_to_archive(archive, crec)
                if is_best:
                    best = crec
                    counts['improvements'] += 1
                    log('*** FACTOR IMPROVED role=%d ch=%d st=%d R_phi=%.12f D=%d t=%.1f tag=%s'
                        % (role, chain, st, best['R_phi'], best['D'],
                           time.time() - t_start, tag))
                    lift_check(rec['K'], 'own%.6f' % best['R_phi'])
                    save_state(statepath, {'role': role, 'best': best, 'best_n18': best_n18,
                                           'archive_top': archive[:60], 'counts': dict(counts),
                                           'chain': chain, 'step': st,
                                           'wall': round(time.time() - t_start, 2), 'complete': False})
                    last_save = time.time()
                temp = T0 * max(0.0, 1.0 - st / L) ** 1.3 + 1e-5
                if rec['R_phi'] < cval or rng.random() < math.exp(-(rec['R_phi'] - cval) / temp):
                    curK = np.array(rec['K'], dtype=np.int64)
                    cval = float(rec['R_phi'])
                    counts['accepted'] += 1
                if time.time() - last_save > 12.0:
                    save_state(statepath, {'role': role, 'best': best, 'best_n18': best_n18,
                                           'archive_top': archive[:60], 'counts': dict(counts),
                                           'chain': chain, 'step': st,
                                           'wall': round(time.time() - t_start, 2), 'complete': False})
                    last_save = time.time()
            chain += 1
            counts['chains'] += 1
            log('CHAIN f15 role=%d ch=%d bestchain=%.9f best=%.12f D=%d best_n18=%s arch=%d props=%d valid=%d sec=%.1f'
                % (role, chain, cval, best['R_phi'], best['D'],
                   ('%.12f' % best_n18['R_phi']) if best_n18 else None, len(archive),
                   counts['proposals'], counts['valid_evals'], time.time() - t_start))
    finally:
        state = {'role': role, 'best': best, 'best_n18': best_n18,
                 'archive_top': archive[:60], 'counts': dict(counts),
                 'chains': chain, 'wall': round(time.time() - t_start, 2), 'complete': True}
        save_state(statepath, state)
        log('DONE f15 role=%d best=%.12f best_n18=%s props=%d valid=%d sec=%.1f'
            % (role, best['R_phi'],
               ('%.12f' % best_n18['R_phi']) if best_n18 else None,
               counts['proposals'], counts['valid_evals'], time.time() - t_start))
        logf.close()


def worker_random(role, cfg, deadline, logpath, statepath):
    """Random rank-6 subspace penalty-annealing on bad-count, then R_phi SA."""
    rng = random.Random(cfg['seed'])
    ev = Ev18()
    archive = []
    best = None
    counts = Counter()
    logf = open(logpath, 'a')

    def log(msg):
        logf.write(msg + '\n'); logf.flush()

    t_start = time.time()
    base = fixed_seeds()['n18_D2069_final']
    rec0 = ev.eval_trusted(base)
    best = compact(rec0)
    archive = add_to_archive(archive, best)
    bk_path = os.path.join(OUT, 'best_known.json')
    if os.path.exists(bk_path):
        try:
            with open(bk_path) as f:
                bk = json.load(f)
            cr = bk
            if cr['R_phi'] < best['R_phi'] - 1e-12:
                best = cr
                archive = add_to_archive(archive, cr)
        except Exception:
            pass
    trial = 0
    last_save = time.time()
    try:
        while time.time() < deadline:
            trial += 1
            R0 = None
            if rng.random() < 0.62:
                # wide kick from current best / archive record (multi edits + row replace)
                src = best if rng.random() < 0.7 else rng.choice(archive)
                K = np.array(src['K'], dtype=np.int64) % 7
                free = free_cols_of(K)
                nmove = rng.choice([2, 3, 4, 5, 6, 8, 10])
                for _ in range(nmove):
                    u = rng.random()
                    if u < 0.70 and free:
                        i = rng.randrange(6); j = rng.choice(free)
                        K[i, j] = (int(K[i, j]) + rng.randrange(1, 7)) % 7
                    elif u < 0.85:
                        j, k = rng.sample(range(18), 2)
                        K[:, j] = (K[:, j] + rng.randrange(1, 7) * K[:, k]) % 7
                    else:
                        j = rng.randrange(18)
                        K[:, j] = (-K[:, j]) % 7
                rr = lib.rref_mod7(K)
                if rr is None:
                    continue
                R0 = rr[0]
                counts['kick_trials'] += 1
            else:
                # random full rank matrix
                while True:
                    K = np.array([[rng.randrange(7) for _ in range(18)] for _ in range(6)], dtype=np.int64)
                    rr = lib.rref_mod7(K)
                    if rr is not None:
                        R0 = rr[0]
                        break
                counts['random_trials'] += 1
            b = lib.hitting_bad(R0)
            if b == 0:
                counts['random_hits'] += 1
                rec = ev.calc(R0, lib.rref_mod7(R0)[1], 0)
                ev.cache[R0.astype(np.uint8).tobytes()] = rec
                crec = compact(rec)
                archive = add_to_archive(archive, crec)
                if crec['R_phi'] < best['R_phi'] - 1e-10:
                    best = crec; counts['improvements'] += 1
                    log('*** RANDOM HIT IMPROVED trial=%d R_phi=%.12f D=%d' % (trial, best['R_phi'], best['D']))
                continue
            # penalty anneal on bad count
            cur = R0.copy()
            cb = b
            T0 = rng.choice([1.0, 2.0, 3.0])
            steps = 0
            hit = False
            for st in range(cfg['penalty_steps']):
                if st % 16 == 0 and time.time() > deadline:
                    break
                i = rng.randrange(6); j = rng.randrange(18)
                R2 = cur.copy()
                R2[i, j] = (int(R2[i, j]) + rng.randrange(1, 7)) % 7
                rr = lib.rref_mod7(R2)
                if rr is None:
                    continue
                R2 = rr[0]
                nb = lib.hitting_bad(R2)
                counts['penalty_evals'] += 1
                steps += 1
                temp = max(0.05, T0 * (1.0 - st / cfg['penalty_steps']))
                if nb <= cb or rng.random() < math.exp(-(nb - cb) / temp):
                    cur = R2; cb = nb
                if cb == 0:
                    hit = True
                    counts['random_hits'] += 1
                    rec = ev.calc(cur, lib.rref_mod7(cur)[1], 0)
                    ev.cache[cur.astype(np.uint8).tobytes()] = rec
                    crec = compact(rec)
                    archive = add_to_archive(archive, crec)
                    log('RANDOM HIT trial=%d steps=%d R_phi=%.12f D=%d' % (trial, steps, rec['R_phi'], rec['D']))
                    if crec['R_phi'] < best['R_phi'] - 1e-10:
                        best = crec; counts['improvements'] += 1
                        log('*** RANDOM IMPROVED R_phi=%.12f D=%d' % (best['R_phi'], best['D']))
                    # short SA on R_phi from hit
                    curK = np.array(rec['K'], dtype=np.int64)
                    cval = rec['R_phi']
                    Tsa = rng.choice([.01, .02, .04])
                    for st2 in range(cfg['post_steps']):
                        if st2 % 16 == 0 and time.time() > deadline:
                            break
                        K2, safe, tag = propose(curK, archive, rng, cfg['mix'], 6, 18)
                        counts['proposals'] += 1
                        rr = lib.rref_mod7(K2)
                        if rr is None:
                            continue
                        R3, piv3 = rr
                        if safe:
                            bad3 = 0
                        else:
                            bad3 = lib.hitting_bad(R3)
                        if bad3 != 0:
                            counts['hitfail'] += 1
                            continue
                        key3 = R3.astype(np.uint8).tobytes()
                        rec3 = ev.cache.get(key3)
                        if not isinstance(rec3, dict):
                            rec3 = ev.calc(R3, piv3, 0)
                            ev.cache[key3] = rec3
                            counts['valid_evals'] += 1
                            counts['valid_unique'] += 1
                        c3 = compact(rec3)
                        archive = add_to_archive(archive, c3)
                        if c3['R_phi'] < best['R_phi'] - 1e-10:
                            best = c3; counts['improvements'] += 1
                            log('*** POST-SA IMPROVED R_phi=%.12f D=%d' % (best['R_phi'], best['D']))
                        temp2 = Tsa * (1 - st2 / cfg['post_steps']) + 1e-5
                        if rec3['R_phi'] < cval or rng.random() < math.exp(-(rec3['R_phi'] - cval) / temp2):
                            curK = np.array(rec3['K'], dtype=np.int64); cval = rec3['R_phi']
                    break
            if trial % 2 == 0 or time.time() - last_save > 12.0:
                save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                                       'archive_top': archive[:60], 'counts': dict(counts),
                                       'trial': trial, 'wall': round(time.time() - t_start, 2),
                                       'complete': False})
                last_save = time.time()
            if trial % 10 == 0:
                log('RAND trial=%d lastbad=%d hits=%d best=%.12f props=%d pen=%d sec=%.1f'
                    % (trial, cb if not hit else 0, counts['random_hits'], best['R_phi'],
                       counts['proposals'], counts['penalty_evals'], time.time() - t_start))
    finally:
        state = {'role': role, 'best': best, 'best_n18': best,
                 'archive_top': archive[:60], 'counts': dict(counts),
                 'trials': trial, 'wall': round(time.time() - t_start, 2), 'complete': True}
        save_state(statepath, state)
        log('DONE random role=%d best=%.12f trials=%d hits=%d sec=%.1f'
            % (role, best['R_phi'], trial, counts['random_hits'], time.time() - t_start))
        logf.close()


def worker_lifter(role, cfg, deadline, logpath, statepath):
    """Monitor w1 n15 best; lift to n18; order hillclimb; deterministic polish of best."""
    ev = Ev18()
    logf = open(logpath, 'a')
    counts = Counter()

    def log(msg):
        logf.write(msg + '\n'); logf.flush()

    # import lift helper module
    spec_lift = importlib.util.spec_from_file_location('liftmod', os.path.join(HERE, '02_lift_peers.py'))
    liftmod = importlib.util.module_from_spec(spec_lift)
    spec_lift.loader.exec_module(liftmod)

    t_start = time.time()
    bk_path = os.path.join(OUT, 'best_known.json')
    best = None
    if os.path.exists(bk_path):
        try:
            with open(bk_path) as f:
                best = json.load(f)
        except Exception:
            best = None
    archive = []
    if best is not None and len(best.get('K', [])) == 6:
        archive = add_to_archive(archive, {k: best[k] for k in
                                           ('K', 'pivots', 'rank', 'hit_bad', 'D', 'Z', 'E_a',
                                            'target', 'C_full', 'R_phi', 'R2', 'R_J', 'R_full')
                                           if k in best})
    else:
        base = fixed_seeds()['n18_D2069_final']
        rec0 = ev.eval_trusted(base)
        best = compact(rec0)
        archive = add_to_archive(archive, best)
    log('LIFTER INIT best=%.12f D=%s' % (best['R_phi'], best['D']))
    seen_sig = set()
    polish_done = set()
    pending_polish = None  # (signature, list of K candidates generator state)
    last_w1_check = 0.0

    def update_best(cand, tag):
        nonlocal best, archive
        if cand['R_phi'] < best['R_phi'] - 1e-12:
            best = cand
            archive = add_to_archive(archive, cand)
            counts['improvements'] += 1
            log('*** LIFTER BEST %.12f D=%d tag=%s t=%.1f'
                % (best['R_phi'], best['D'], tag, time.time() - t_start))
            with open(bk_path + '.tmp', 'w') as f:
                json.dump(best, f, indent=1)
            os.replace(bk_path + '.tmp', bk_path)
            save_state(statepath, {'role': role, 'best': best, 'best_n18': best,
                                   'archive_top': archive[:60], 'counts': dict(counts),
                                   'wall': round(time.time() - t_start, 2), 'complete': False})
            return True
        return False

    try:
        while time.time() < deadline:
            now = time.time()
            # 1) check w1 new best (every 1.5s)
            if now - last_w1_check > 1.2:
                last_w1_check = now
                cands = read_w1_candidates()
                for cnd in cands[:1]:
                    sig = (cnd['R_phi'], tuple(map(tuple, cnd['K15'])), tuple(cnd['order']))
                    if sig in seen_sig:
                        continue
                    seen_sig.add(sig)
                    try:
                        r = liftmod.lift_and_polish(cnd, verbose=False)
                    except Exception as e:
                        log('lift error %r' % (e,))
                        continue
                    if r is None:
                        continue
                    cand = {k: r[k] for k in ('K', 'pivots', 'rank', 'hit_bad', 'D', 'Z', 'E_a',
                                               'target', 'C_full', 'R_phi', 'R2', 'R_J',
                                               'R_full')}
                    cand['tag'] = 'lift_w1'
                    counts['lifts'] += 1
                    log('LIFT w1 factor=%.12f -> n18 %.12f D=%d bad=%s order_gain=%.3g'
                        % (cnd['R_phi'], r['R_phi'], r['D'], r['hit_bad'], r['order_gain']))
                    if update_best(cand, 'lift_w1'):
                        pending_polish = cand['K']
            # 2) scan own worker states for new bests
            files = sorted(glob.glob(os.path.join(OUT, 'w?_state.json')))
            for p in files:
                try:
                    with open(p) as f:
                        d = json.load(f)
                except Exception:
                    continue
                for key in ('best_n18', 'best'):
                    rec = d.get(key)
                    if not isinstance(rec, dict) or len(rec.get('K', [])) != 6:
                        continue
                    if len(rec['K'][0]) != 18:
                        continue
                    if rec['R_phi'] < best['R_phi'] - 1e-11:
                        # verify with full hitting check before adopting
                        K = np.array(rec['K'], dtype=np.int64) % 7
                        rr = lib.rref_mod7(K)
                        if rr is None:
                            continue
                        bad = lib.hitting_bad(rr[0])
                        if bad != 0:
                            log('REJECT worker candidate bad=%d' % bad)
                            continue
                        rec2 = ev.calc(rr[0], rr[1], 0)
                        ev.cache[rr[0].astype(np.uint8).tobytes()] = rec2
                        cand = compact(rec2)
                        cand['tag'] = 'worker_state:' + os.path.basename(p)
                        update_best(cand, cand['tag'])
                        pending_polish = cand['K']
                # also try lifting worker factor15 state best if present (5x15)
                rec15 = d.get('best')
                if isinstance(rec15, dict) and len(rec15.get('K', [])) == 5 and len(rec15['K'][0]) == 15:
                    pass
            # 3) if idle on best, polish it (all single edits, swaps, shears, single-A)
            if pending_polish is not None and time.time() < deadline - 3:
                sig = (best['R_phi'], tuple(map(tuple, best['K'])))
                K0 = np.array(pending_polish, dtype=np.int64) % 7
                pending_polish = None
                rr0 = lib.rref_mod7(K0)
                if rr0 is not None:
                    R0 = rr0[0]
                    bR = best['R_phi']
                    # all single edits
                    for i in range(6):
                        for j in range(18):
                            if time.time() > deadline - 2:
                                break
                            old = int(R0[i, j])
                            for v in range(7):
                                if v == old:
                                    continue
                                K2 = R0.copy(); K2[i, j] = v
                                rec = None
                                rr = lib.rref_mod7(K2)
                                if rr is None:
                                    continue
                                keys = rr[0].astype(np.uint8).tobytes()
                                cached = ev.cache.get(keys)
                                if cached is False:
                                    continue
                                if isinstance(cached, dict):
                                    rec = cached
                                else:
                                    bad = lib.hitting_bad(rr[0])
                                    counts['polish_evals'] += 1
                                    if bad != 0:
                                        ev.cache[keys] = False
                                        continue
                                    rec = ev.calc(rr[0], rr[1], 0)
                                    ev.cache[keys] = rec
                                if rec['R_phi'] < best['R_phi'] - 1e-10:
                                    cand = compact(rec); cand['tag'] = 'polish_edit'
                                    update_best(cand, 'polish_edit')
                                    pending_polish = cand['K']
                                    break
                    # all swaps (order; hitting preserved)
                    D0, wt0 = lib.buildD(np.array(best['K']))
                    Kc = np.array(best['K'])
                    for i in range(18):
                        for j in range(i + 1, 18):
                            if time.time() > deadline - 2:
                                break
                            p = list(range(18)); p[i], p[j] = p[j], p[i]
                            val = lib.stats_from_D(D0[:, p], wt0)['R_phi']
                            counts['polish_evals'] += 1
                            if val < best['R_phi'] - 1e-10:
                                K2 = Kc[:, p] % 7
                                rr = lib.rref_mod7(K2)
                                D2, wt2 = lib.buildD(rr[0])
                                st = lib.stats_from_D(D2, wt2)
                                rec = {'K': rr[0], 'pivots': rr[1], 'rank': 6, 'hit_bad': 0}
                                rec.update(st)
                                cand = compact(rec); cand['tag'] = 'polish_swap'
                                update_best(cand, 'polish_swap')
                                pending_polish = cand['K']
                                break
                    # all shears (deterministic) on current best
                    R0 = np.array(best['K'], dtype=np.int64) % 7
                    done_shear_best = None
                    for j in range(18):
                        for k in range(18):
                            if j == k or time.time() > deadline - 2:
                                continue
                            for a in range(1, 7):
                                if time.time() > deadline - 2:
                                    break
                                K2 = R0.copy()
                                K2[:, j] = (K2[:, j] + a * K2[:, k]) % 7
                                rr = lib.rref_mod7(K2)
                                if rr is None:
                                    continue
                                keys = rr[0].astype(np.uint8).tobytes()
                                cached = ev.cache.get(keys)
                                if cached is False:
                                    continue
                                if isinstance(cached, dict):
                                    rec = cached
                                else:
                                    bad = lib.hitting_bad(rr[0])
                                    counts['polish_evals'] += 1
                                    if bad != 0:
                                        ev.cache[keys] = False
                                        continue
                                    rec = ev.calc(rr[0], rr[1], 0)
                                    ev.cache[keys] = rec
                                if rec['R_phi'] < best['R_phi'] - 1e-10:
                                    cand = compact(rec); cand['tag'] = 'polish_shear'
                                    update_best(cand, 'polish_shear')
                                    pending_polish = cand['K']
                                    done_shear_best = K2
                                    break
                            if done_shear_best is not None:
                                break
                        if done_shear_best is not None:
                            break
            time.sleep(0.08)
    finally:
        state = {'role': role, 'best': best, 'best_n18': best,
                 'archive_top': archive[:60], 'counts': dict(counts),
                 'wall': round(time.time() - t_start, 2), 'complete': True}
        save_state(statepath, state)
        log('DONE lifter role=%d best=%.12f D=%s lifts=%d sec=%.1f'
            % (role, best['R_phi'], best['D'], counts['lifts'], time.time() - t_start))
        logf.close()


MIX_EDIT = [('single', .18), ('double', .14), ('triple', .09), ('multi', .09),
            ('shear', .16), ('multi_shear', .08), ('swap', .03), ('perm', .03),
            ('col_sign', .04), ('col_scale', .04), ('row_sparse_add', .06),
            ('row_replace', .03), ('crossover', .03)]
MIX_LOW = [('single', .18), ('double', .16), ('triple', .10), ('multi', .10),
           ('shear', .12), ('multi_shear', .05), ('swap', .02), ('perm', .03),
           ('col_sign', .05), ('col_scale', .04), ('row_sparse_add', .06),
           ('row_replace', .03), ('crossover', .06)]
MIX_MID = [('single', .16), ('double', .14), ('triple', .10), ('multi', .12),
           ('shear', .13), ('multi_shear', .07), ('swap', .02), ('perm', .02),
           ('col_sign', .05), ('col_scale', .05), ('row_sparse_add', .06),
           ('row_replace', .03), ('crossover', .05)]
MIX_EVO = [('crossover', .26), ('row_replace', .10), ('single', .12), ('double', .10),
           ('triple', .06), ('multi', .06), ('shear', .08), ('multi_shear', .04),
           ('swap', .02), ('perm', .03), ('col_sign', .05), ('col_scale', .03),
           ('row_sparse_add', .05)]
MIX_MIX = [('single', .14), ('double', .12), ('triple', .08), ('multi', .10),
           ('shear', .14), ('multi_shear', .08), ('swap', .02), ('perm', .03),
           ('col_sign', .05), ('col_scale', .05), ('row_sparse_add', .07),
           ('row_replace', .05), ('crossover', .07)]
MIX_FACTOR = [('single', .18), ('double', .14), ('triple', .08), ('multi', .10),
              ('shear', .14), ('multi_shear', .07), ('swap', .02), ('perm', .03),
              ('col_sign', .05), ('col_scale', .04), ('row_sparse_add', .07),
              ('row_replace', .03), ('crossover', .05)]


def role_configs(seconds):
    return {
        0: {'ctype': 'anneal', 'seed': 2026127100, 'seed_policy': 'best',
            'mix': MIX_LOW, 't0s': [.004, .006, .01, .015, .025, .035], 'L': 440,
            'p_repair': .38, 'max_repair_steps': 10, 'max_bad_repair': 12},
        1: {'ctype': 'anneal', 'seed': 2026127101, 'seed_policy': 'best',
            'mix': MIX_MID, 't0s': [.01, .015, .02, .03, .045, .06, .08], 'L': 400,
            'p_repair': .42, 'max_repair_steps': 11, 'max_bad_repair': 16},
        2: {'ctype': 'anneal', 'seed': 2026127102, 'seed_policy': 'mix',
            'mix': MIX_MIX, 't0s': [.008, .015, .025, .04, .06, .09], 'L': 420,
            'p_repair': .36, 'max_repair_steps': 10, 'max_bad_repair': 14},
        3: {'ctype': 'anneal', 'seed': 2026127103, 'seed_policy': 'archive',
            'mix': MIX_EVO, 't0s': [.006, .012, .02, .03, .05], 'L': 400,
            'p_repair': .40, 'max_repair_steps': 10, 'max_bad_repair': 14},
        4: {'ctype': 'fibration', 'seed': 2026127104,
            't0s': [.008, .015, .025, .04, .06], 'L': 260},
        5: {'ctype': 'factor15', 'seed': 2026127105, 'mix': MIX_FACTOR,
            't0s': [.004, .008, .015, .025, .04, .06], 'L': 700,
            'p_repair': .55, 'max_repair_steps': 18, 'max_bad_repair': 60},
        6: {'ctype': 'random', 'seed': 2026127106, 'mix': MIX_EDIT,
            'penalty_steps': 220, 'post_steps': 160},
        7: {'ctype': 'lifter', 'seed': 2026127107},
    }


def worker_main(role, cfg, deadline, logpath, statepath):
    ctype = cfg['ctype']
    try:
        if ctype == 'anneal':
            worker_anneal(role, cfg, deadline, logpath, statepath)
        elif ctype == 'fibration':
            worker_fibration(role, cfg, deadline, logpath, statepath)
        elif ctype == 'factor15':
            worker_factor15(role, cfg, deadline, logpath, statepath)
        elif ctype == 'random':
            worker_random(role, cfg, deadline, logpath, statepath)
        elif ctype == 'lifter':
            worker_lifter(role, cfg, deadline, logpath, statepath)
    except Exception as e:
        import traceback
        with open(logpath, 'a') as f:
            f.write('WORKER ERROR role=%d %r\n%s\n' % (role, e, traceback.format_exc()))
        raise


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds', type=float, default=240.0)
    ap.add_argument('--roles', type=str, default='0,1,2,3,4,5,6,7')
    ap.add_argument('--tag', type=str, default='')
    ap.add_argument('--seed-offset', type=int, default=0)
    ap.add_argument('--state-prefix', type=str, default='w')
    args = ap.parse_args()
    roles = [int(x) for x in args.roles.split(',') if x != '']
    cfg_all = role_configs(args.seconds)
    if args.seed_offset:
        for cfg in cfg_all.values():
            cfg['seed'] += args.seed_offset
    deadline = time.time() + args.seconds
    procs = []
    for evk in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        os.environ[evk] = '1'
    ctx = mp.get_context('spawn')
    for role in roles:
        sname = args.state_prefix + '%d' % role if args.state_prefix != 'w' else 'w%d' % role
        logpath = os.path.join(OUT, sname + '.log')
        statepath = os.path.join(OUT, sname + '_state.json')
        # fresh logs
        with open(logpath, 'w') as f:
            f.write('START role=%d t=%.3f budget=%.1f tag=%s\n'
                    % (role, time.time(), args.seconds, args.tag))
        p = ctx.Process(target=worker_main, args=(role, cfg_all[role], deadline, logpath, statepath))
        p.start()
        procs.append((role, p))
    for role, p in procs:
        p.join()
    from collections import Counter as _C
    summary = {'seconds_requested': args.seconds, 'tag': args.tag,
               'wall_end': time.time(), 'roles': {}}
    best_all = None
    for role, p in procs:
        sname = args.state_prefix + '%d' % role if args.state_prefix != 'w' else 'w%d' % role
        statepath = os.path.join(OUT, sname + '_state.json')
        try:
            with open(statepath) as f:
                d = json.load(f)
        except Exception:
            d = {}
        summary['roles'][str(role)] = {'exitcode': p.exitcode,
                                       'best_R_phi': d.get('best', {}).get('R_phi') if isinstance(d.get('best'), dict) else None,
                                       'best_n18_R_phi': d.get('best_n18', {}).get('R_phi') if isinstance(d.get('best_n18'), dict) else None,
                                       'counts': d.get('counts'), 'wall': d.get('wall'),
                                       'complete': d.get('complete')}
        for key in ('best_n18', 'best'):
            rec = d.get(key)
            if isinstance(rec, dict) and len(rec.get('K', [])) == 6 and len(rec['K'][0]) == 18:
                if best_all is None or rec['R_phi'] < best_all['R_phi']:
                    best_all = rec
    summary['best'] = best_all
    sumname = '03_search_summary.json' if not args.tag else '03_search_summary_%s.json' % args.tag
    with open(os.path.join(OUT, sumname), 'w') as f:
        json.dump(summary, f, indent=1)
    print('SEARCH DONE best', best_all['R_phi'] if best_all else None,
          'D', best_all['D'] if best_all else None, 'wall_end', time.time())
    for role in roles:
        r = summary['roles'][str(role)]
        print(' role', role, 'exit', r['exitcode'], 'best', r['best_R_phi'], 'n18', r['best_n18_R_phi'],
              'counts', {k: v for k, v in (r['counts'] or {}).items()
                         if k in ('proposals', 'valid_evals', 'valid_unique', 'chains', 'improvements',
                                  'random_hits', 'random_trials', 'lifts', 'lift_improvements',
                                  'polish_evals', 'repairs_ok', 'repairs_attempted')})


if __name__ == '__main__':
    main()
