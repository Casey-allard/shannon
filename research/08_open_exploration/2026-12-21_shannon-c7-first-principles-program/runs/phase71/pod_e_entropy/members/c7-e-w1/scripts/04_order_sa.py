#!/usr/bin/env python3
"""04_order_sa.py -- dedicated n18 coordinate-order simulated annealing (Phase71 w1).

Pinned baseline is Phase69 D2069 (R_phi .8201487036600299).  Supports several
concurrent order workers (--name w8/w10, --publish 1/0); only the publisher
atomically updates best_known.json after a compare-with-current check.

Column permutations preserve the signed kernel D as a multiset, the subspace's
rank and the hitting property; only R_phi changes through the coordinate order.
This worker therefore builds D once per base subspace and runs many order-SA
chains using a fast exact R_phi-only prefix-trie evaluator.  It also merges new
bases from the direct-search workers and publishes improvements to
outputs/best_known.json for them.

Run: pinned python -B -W error scripts/04_order_sa.py --seconds 300
"""
import argparse
import glob
import importlib.util
import json
import math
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

BASELINE_RPHI = 0.8201487036600299
NAME = 'w8'
PUBLISH = True
STATE_PATH = os.path.join(OUT, 'w8_state.json')
LOG_PATH = os.path.join(OUT, 'w8.log')
BEST_PATH = os.path.join(OUT, 'best_known.json')
POWS = (7 ** np.arange(17, -1, -1)).astype(np.int64)


def publish_best(crec):
    cur = None
    try:
        with open(BEST_PATH) as f:
            cur = json.load(f)
    except Exception:
        cur = None
    if cur is not None and cur.get('R_phi', 9e9) <= crec['R_phi'] + 1e-13:
        return False
    tmp = BEST_PATH + '.tmp.%s.%d' % (NAME, os.getpid())
    with open(tmp, 'w') as f:
        json.dump(crec, f)
    os.replace(tmp, BEST_PATH)
    return True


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


def add_to_archive(archive, crec, cap=3, maxlen=110):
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
        key = (r['D'], round(r['R_phi'], 9))
        counts[key] = counts.get(key, 0) + 1
        if counts[key] <= cap:
            out.append(r)
        if len(out) >= maxlen:
            break
    return out


def load_peers(archive, best):
    added = 0
    paths = sorted(glob.glob(os.path.join(OUT, 'w*_state.json')))
    for p in paths:
        if os.path.basename(p) == os.path.basename(STATE_PATH):
            continue
        if not os.path.exists(p):
            continue
        try:
            with open(p) as f:
                d = json.load(f)
        except Exception:
            continue
        recs = []
        if isinstance(d.get('best'), dict):
            recs.append(d['best'])
        if isinstance(d.get('best_n18'), dict):
            recs.append(d['best_n18'])
        if isinstance(d.get('archive_top'), list):
            recs.extend(d['archive_top'][:30])
        for rec in recs:
            try:
                if len(rec.get('K', [])) != 6 or len(rec['K'][0]) != 18:
                    continue
                crec = compact(rec)
                if not all(k in crec for k in ('R_phi', 'D', 'R2', 'R_J', 'R_full', 'E_a', 'target', 'Z', 'C_full')):
                    continue
                archive = add_to_archive(archive, crec)
                added += 1
                if crec['R_phi'] < best['R_phi'] - 1e-12:
                    best = crec
            except Exception:
                continue
    return archive, best, added


def rphi_only(D, w, Z, target):
    """Exact R_phi for D columns in this order; w/Z/target are permutation invariant."""
    r = w / Z
    keys_all = D.astype(np.int64) @ POWS
    order = np.argsort(keys_all, kind='stable')
    keys = keys_all[order]
    wk = r[order]
    Ephi_sum = 0.0
    for i in range(18):
        div_child = int(7 ** (17 - i))
        cc = keys // div_child
        ch_start = np.flatnonzero(np.r_[True, cc[1:] != cc[:-1]])
        cw = np.add.reduceat(wk, ch_start)
        if i == 0:
            gm = np.array([1.0])
            parent_idx = np.zeros(len(cw), dtype=np.int64)
        else:
            div_parent = int(7 ** (18 - i))
            pc = keys // div_parent
            pstart = np.flatnonzero(np.r_[True, pc[1:] != pc[:-1]])
            gm = np.add.reduceat(wk, pstart)
            parent_idx = np.searchsorted(pstart, ch_start, side='right') - 1
        sumsq = np.bincount(parent_idx, weights=cw * cw, minlength=len(gm))
        C = sumsq / (gm * gm)
        Ephi_sum += float(np.sum(gm * lib.phi7(C)))
    return Ephi_sum - target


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
    elif u < 0.68:
        tag = 'insert'
        i, j = rng.sample(range(n), 2)
        v = p.pop(i)
        p.insert(j, v)
    elif u < 0.79:
        tag = 'reverse'
        i, j = sorted(rng.sample(range(n), 2))
        if j - i < 1:
            tag = 'swap'
            p[i], p[j] = p[j], p[i]
        else:
            p[i:j + 1] = p[i:j + 1][::-1]
    elif u < 0.90:
        tag = 'block_move'
        # rotate a contiguous block to another location
        k = rng.choice([2, 3, 4, 5])
        i = rng.randrange(0, n - k + 1)
        j = rng.randrange(0, n - k + 1)
        if i != j:
            block = p[i:i + k]
            del p[i:i + k]
            if j > i:
                j -= k
            j = max(0, min(len(p), j))
            p[j:j] = block
        else:
            rng.shuffle(p)
    elif u < 0.955:
        tag = 'scramble'
        k = rng.choice([6, 8, 10, 12, 14])
        ix = rng.sample(range(n), k)
        vals = [p[i] for i in ix]
        rng.shuffle(vals)
        for i, v in zip(ix, vals):
            p[i] = v
    elif u < 0.975:
        tag = 'triple_swap'
        for _ in range(3):
            i, j = rng.sample(range(n), 2)
            p[i], p[j] = p[j], p[i]
    elif u < 0.985:
        tag = 'kcycle'
        k = rng.choice([3, 4, 5])
        ix = rng.sample(range(n), k)
        vals = [p[i] for i in ix]
        p[ix[0]] = vals[-1]
        for q in range(1, k):
            p[ix[q]] = vals[q - 1]
    else:
        tag = 'perm'
        rng.shuffle(p)
    return p, tag


def worker(seconds, seed):
    rng = random.Random(seed)
    t_start = time.time()
    deadline = t_start + seconds
    counts = Counter()
    logf = open(LOG_PATH, 'w')

    def log(msg):
        logf.write(msg + '\n'); logf.flush()

    # Initial baseline + merge any existing peer states.
    with open(os.path.join(OUT, 'baseline_best_known.json')) as f:
        bk0 = json.load(f)
    rec0 = lib.evaluate(np.array(bk0['K'], dtype=np.int64))
    assert rec0 is not None
    base0 = compact(rec0)
    archive = add_to_archive([], base0)
    best = base0
    archive, best, added = load_peers(archive, best)
    counts['peer_recs_imported'] += added
    log('INIT order role=8 best=%.12f D=%d arch=%d peers=%d' %
        (best['R_phi'], best['D'], len(archive), added))

    # Sanity check of the fast order evaluator against full trie on baseline and a permutation.
    K0 = np.array(best['K'], dtype=np.int64) % 7
    D0, wt0 = lib.buildD(K0)
    w0 = lib.U_POW[wt0.astype(np.int64)]
    Z0 = float(w0.sum()); target0 = float(np.sum((w0 / Z0) * wt0) * lib.LN1U)
    full0 = lib.stats_from_D(D0, wt0)['R_phi']
    fast0 = rphi_only(D0, w0, Z0, target0)
    ptest = list(range(18)); rng.shuffle(ptest)
    fullp = lib.stats_from_D(D0[:, ptest], wt0)['R_phi']
    fastp = rphi_only(D0[:, ptest], w0, Z0, target0)
    counts['selftest_max_abs_diff'] = max(abs(full0 - fast0), abs(fullp - fastp))
    assert counts['selftest_max_abs_diff'] < 1e-12, counts
    assert abs(full0 - best['R_phi']) < 1e-12
    log('SELFTEST fast order evaluator maxdiff=%.3e identity=%.12f' %
        (counts['selftest_max_abs_diff'], fast0))

    save_state(STATE_PATH, {'role': 8, 'best': best, 'best_n18': best,
                            'archive_top': archive[:80], 'counts': dict(counts),
                            'chains': 0, 'wall': 0.0, 'complete': False})
    chain = 0
    last_save = time.time()
    t0s = [.0025, .004, .007, .012, .02, .035, .06, .10]
    try:
        while time.time() < deadline:
            archive, best2, added = load_peers(archive, best)
            counts['peer_recs_imported'] += added
            if best2['R_phi'] < best['R_phi'] - 1e-12:
                log('*** PEER BEST accepted R_phi=%.12f D=%d' % (best2['R_phi'], best2['D']))
                best = best2
            # Read current published best too (may be ahead of states).
            if os.path.exists(BEST_PATH):
                try:
                    with open(BEST_PATH) as f:
                        pb = compact(json.load(f))
                    archive = add_to_archive(archive, pb)
                    if pb['R_phi'] < best['R_phi'] - 1e-12:
                        best = pb
                        log('*** FILE BEST accepted R_phi=%.12f D=%d' % (best['R_phi'], best['D']))
                except Exception:
                    pass
            if not archive:
                archive = [best]

            # Choose a base subspace: mostly current best, otherwise diverse archive entries.
            u = rng.random()
            if u < 0.62:
                baserec = best
            elif u < 0.86:
                baserec = rng.choice(archive[:min(len(archive), 18)])
            else:
                baserec = rng.choice(archive)
            Kbase = np.array(baserec['K'], dtype=np.int64) % 7
            Dbase, wtbase = lib.buildD(Kbase)
            wb = lib.U_POW[wtbase.astype(np.int64)]
            Zb = float(wb.sum())
            r = wb / Zb
            Eab = float(np.sum(r * wtbase))
            targetb = Eab * lib.LN1U
            # Starting order: identity of selected record, small scramble, or full shuffle.
            us = rng.random()
            if us < 0.54:
                start_ord = list(range(18))
            elif us < 0.74:
                start_ord = list(range(18))
                for _ in range(rng.choice([1, 2, 3])):
                    i, j = rng.sample(range(18), 2)
                    start_ord[i], start_ord[j] = start_ord[j], start_ord[i]
            else:
                start_ord = list(range(18))
                rng.shuffle(start_ord)
            ord_cur = start_ord
            Dcur = Dbase[:, ord_cur]
            cval = rphi_only(Dcur, wb, Zb, targetb)
            counts['order_evals'] += 1
            chain_best_val = cval
            chain_best_ord = list(ord_cur)
            T0 = rng.choice(t0s)
            L = rng.choice([500, 700, 900, 1200, 1600])
            Tend = 0.00008
            accepted = 0
            for st in range(L):
                if (st & 15) == 0 and time.time() > deadline:
                    break
                cand_ord, tag = propose_order(ord_cur, rng)
                val = rphi_only(Dbase[:, cand_ord], wb, Zb, targetb)
                counts['order_evals'] += 1
                counts['proposal_' + tag] += 1
                # Geometric cooling with a short final polish floor.
                frac = st / max(1, L - 1)
                temp = T0 * ((Tend / T0) ** frac)
                delta = val - cval
                if delta <= 0.0 or rng.random() < math.exp(-delta / temp):
                    ord_cur = cand_ord
                    cval = val
                    accepted += 1
                    counts['accepted'] += 1
                    if val < chain_best_val - 1e-14:
                        chain_best_val = val
                        chain_best_ord = list(cand_ord)
                if time.time() - last_save > 10.0:
                    save_state(STATE_PATH, {'role': 8, 'best': best, 'best_n18': best,
                                            'archive_top': archive[:80], 'counts': dict(counts),
                                            'chain': chain, 'step': st,
                                            'wall': round(time.time() - t_start, 2),
                                            'complete': False})
                    last_save = time.time()
            chain += 1
            counts['chains'] += 1
            counts['chain_accepted'] += accepted
            # Canonicalize and fully evaluate this chain's best order.
            Kord = Kbase[:, chain_best_ord]
            rr = lib.rref_mod7(Kord)
            if rr is not None:
                R, piv = rr
                stfull = lib.stats_from_D(Dbase[:, chain_best_ord], wtbase)
                crec = {'K': [[int(x) for x in row] for row in R],
                        'pivots': [int(x) for x in piv], 'rank': 6, 'hit_bad': 0}
                crec.update(stfull)
                crec = compact(crec)
                assert abs(crec['R_phi'] - chain_best_val) < 5e-11
                archive = add_to_archive(archive, crec)
                if crec['R_phi'] < best['R_phi'] - 1e-12:
                    best = crec
                    counts['improvements'] += 1
                    log('*** IMPROVED order chain=%d R_phi=%.12f D=%d T0=%.4g L=%d acc=%d sec=%.1f' %
                        (chain, best['R_phi'], best['D'], T0, L, accepted, time.time() - t_start))
                    save_state(STATE_PATH, {'role': 8, 'best': best, 'best_n18': best,
                                            'archive_top': archive[:80], 'counts': dict(counts),
                                            'chain': chain, 'wall': round(time.time() - t_start, 2),
                                            'complete': False})
                    if PUBLISH:
                        publish_best(best)
                    last_save = time.time()
                log('CHAIN order ch=%d base=%.9f chainbest=%.12f best=%.12f D=%d arch=%d T0=%.4g L=%d acc=%d evals=%d sec=%.1f' %
                    (chain, baserec['R_phi'], crec['R_phi'], best['R_phi'], best['D'],
                     len(archive), T0, L, accepted, counts['order_evals'], time.time() - t_start))
            if chain % 3 == 0:
                save_state(STATE_PATH, {'role': 8, 'best': best, 'best_n18': best,
                                        'archive_top': archive[:80], 'counts': dict(counts),
                                        'chain': chain, 'wall': round(time.time() - t_start, 2),
                                        'complete': False})
    finally:
        state = {'role': 8, 'best': best, 'best_n18': best,
                 'archive_top': archive[:80], 'counts': dict(counts),
                 'chains': chain, 'wall': round(time.time() - t_start, 2), 'complete': True}
        save_state(STATE_PATH, state)
        log('DONE order role=8 best=%.12f D=%s evals=%d chains=%d acc=%d sec=%.1f' %
            (best['R_phi'], best['D'], counts['order_evals'], chain,
             counts['accepted'], time.time() - t_start))
        logf.close()


def main():
    global NAME, PUBLISH, STATE_PATH, LOG_PATH
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds', type=float, default=300.0)
    ap.add_argument('--seed', type=int, default=2026127188)
    ap.add_argument('--name', type=str, default='w8')
    ap.add_argument('--publish', type=int, default=1)
    args = ap.parse_args()
    NAME = args.name
    PUBLISH = bool(args.publish)
    STATE_PATH = os.path.join(OUT, NAME + '_state.json')
    LOG_PATH = os.path.join(OUT, NAME + '.log')
    for evk in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        os.environ[evk] = '1'
    worker(args.seconds, args.seed)


if __name__ == '__main__':
    main()
