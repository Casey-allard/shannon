#!/usr/bin/env python3
"""Phase 93 w1: n18 (K18 D2069 baseline) exhaustive single-column + deep
random-gauge structural SA/ILS/beam/evolution/pairs search.  Fresh seeds
new93xxxx.  Exact D via MITM 3^9 x 3^9, exact float trie metrics (w1 stats_D).
Any strict lower n18 by delta lowers n27=n18 (+) KORDER by exactly delta.
"""
from __future__ import annotations
import json, sys, time, math, os, heapq
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n18lib93 as E
import lib91 as L

OUT = HERE.parent / 'outputs'
MS0 = None
LISTS0 = None
BASE = None
WID = None
SEED = None
BUDGET = None
STATE_PATH = None


def init_worker(wid=0, seed=0, budget=0.0, state_path=None):
    global MS0, LISTS0, BASE, WID, SEED, BUDGET, STATE_PATH
    MS0, LISTS0 = E.setup_baseline()
    BASE = E.BASE_R18
    WID, SEED, BUDGET, STATE_PATH = wid, seed, budget, state_path


def rec_from(K, r, bref, tag=None):
    d = dict(R_phi=float(r['R_phi']), R2=float(r['R2']), R_J=float(r['R_J']),
             R_full=float(r['R_full']), D=int(r['D']),
             delta=float(r['R_phi'] - bref), K=np.asarray(K).astype(int).tolist())
    if tag is not None:
        d.update(tag)
    return d


def eval_K(K, check_rank=True, check_hit=False):
    return E.eval18(K, check_rank=check_rank, check_hit=check_hit)


def push(top, cap, R, rec):
    if len(top) < cap:
        heapq.heappush(top, (R, json.dumps(rec, sort_keys=True)))
    elif R < top[0][0]:
        heapq.heapreplace(top, (R, json.dumps(rec, sort_keys=True)))


def top_list(top):
    return [json.loads(x[1]) for x in sorted(top)]


def exhaustive_single_chunk(args):
    wid, pairs = args
    t0 = time.time(); bref = BASE
    below = 0; ties = 0; near = 0; n = 0
    top = []
    for j, idx in pairs:
        v = E.REPS6[idx]
        K = E.K18.copy(); K[:, j] = v
        r = eval_K(K, check_rank=True)
        n += 1
        R = r['R_phi']
        if R < bref - 1e-11:
            below += 1
        elif abs(R - bref) <= 1e-11:
            ties += 1
        if R < bref + 0.01:
            near += 1
        rec = dict(R_phi=float(R), R2=float(r['R2']), D=int(r['D']),
                   delta=float(R - bref), j=int(j), rep_idx=int(idx),
                   v=v.astype(int).tolist())
        push(top, 40, R, rec)
    return dict(worker=wid, n=n, below=below, ties=ties, near=near,
                top=top_list(top), elapsed=round(time.time() - t0, 2),
                complete=True)


def mask_check(ms):
    o = 0
    for m in ms:
        o |= m
    return o == E.ALL6


def U_pair(j, k, ms):
    o = 0
    for i in range(18):
        if i != j and i != k:
            o |= ms[i]
    return E.ALL6 & ~o


def run_pairs(wid, seed, budget, rpath):
    rng = np.random.default_rng(seed)
    bref = BASE; t0 = time.time()
    stats = dict(mode='pairs', worker=wid, seed=seed, proposals=0, evals=0,
                 below=0, ties=0, near=0, bestR=bref, best=None)
    below_all = 0
    top = []
    pairs = [(j, k) for j in range(18) for k in range(j + 1, 18)]
    wts = np.array([len(LISTS0[j]) * len(LISTS0[k]) for j, k in pairs], dtype=np.float64)
    wts /= wts.sum()
    last_state = 0
    while time.time() - t0 < budget:
        for _ in range(20):
            pi = int(rng.choice(len(pairs), p=wts))
            j, k = pairs[pi]
            stats['proposals'] += 1
            lj, lk = LISTS0[j], LISTS0[k]
            vj = E.REPS6[int(lj[rng.integers(len(lj))])]
            vk = E.REPS6[int(lk[rng.integers(len(lk))])]
            ms = MS0.copy(); ms[j] = E.mask_vec(vj); ms[k] = E.mask_vec(vk)
            if not mask_check(ms):
                continue
            Kp = E.K18.copy(); Kp[:, j] = vj; Kp[:, k] = vk
            r = eval_K(Kp, check_rank=True)
            stats['evals'] += 1
            R = r['R_phi']
            if R < bref - 1e-11:
                stats['below'] += 1; below_all += 1
            elif abs(R - bref) <= 1e-11:
                stats['ties'] += 1
            if R < bref + 0.005:
                stats['near'] += 1
            rec = dict(R_phi=float(R), R2=float(r['R2']), D=int(r['D']),
                       delta=float(R - bref), j=int(j), k=int(k),
                       vj=vj.astype(int).tolist(), vk=vk.astype(int).tolist())
            push(top, 40, R, rec)
            if R < stats['bestR'] - 1e-13:
                stats['bestR'] = float(R); stats['best'] = rec
        if time.time() - t0 - last_state > 5:
            last_state = time.time() - t0
            with open(rpath, 'w') as f:
                json.dump(dict(stats, top=top_list(top), elapsed=time.time() - t0), f, indent=1)
    stats['top'] = top_list(top); stats['elapsed'] = round(time.time() - t0, 2)
    stats['below'] = below_all
    with open(rpath, 'w') as f:
        json.dump(stats, f, indent=1)
    return stats


def run_sa(wid, seed, budget, rpath):
    rng = np.random.default_rng(seed)
    bref = BASE; t0 = time.time()
    stats = dict(mode='sa', worker=wid, seed=seed, proposals=0, evals=0,
                 accepted=0, restarts=0, below=0, ties=0, near=0,
                 bestR=bref, best=None)
    top = []
    K = E.K18.copy(); ms = list(MS0); R = bref; cur_r = None
    steps_this = 0
    T0 = 0.005; T = T0
    last_state = 0
    last_improve = 0
    while time.time() - t0 < budget:
        if steps_this >= 900 or (steps_this > 120 and R > bref + 0.08):
            stats['restarts'] += 1
            K = E.K18.copy(); ms = list(MS0); R = bref; cur_r = None
            steps_this = 0
            T0 = 0.003 + 0.006 * rng.random(); T = T0
        steps_this += 1
        T = max(1e-5, T0 * (1.0 - steps_this / 900.0) + 1e-5)
        mv = rng.random()
        if mv < 0.5:
            j = int(rng.integers(18))
            fl = E.feasible_list(ms, j)
            stats['proposals'] += 1
            if len(fl) == 0:
                continue
            v = E.REPS6[int(fl[rng.integers(len(fl))])]
            old_j = K[:, j].copy()
            nms = ms.copy(); nms[j] = E.mask_vec(v)
            if not mask_check(nms):
                continue
            Kp = K.copy(); Kp[:, j] = v
        elif mv < 0.93:
            j, k = (int(x) for x in rng.choice(18, size=2, replace=False))
            Ujk = U_pair(j, k, ms)
            stats['proposals'] += 1
            if Ujk == 0:
                continue
            fl = E.feasible_list(ms, j)
            if len(fl) == 0:
                continue
            vj = E.REPS6[int(fl[rng.integers(len(fl))])]
            mj = E.mask_vec(vj)
            Rrem = Ujk & ~mj
            if Rrem == 0:
                Rvecs = E.REPS6
                vi = int(rng.integers(len(Rvecs)))
            else:
                Us = E.Uvecs_from_mask(Rrem)
                vals = (E.REPS6 @ Us.T) % 7
                ok = np.nonzero(((vals == 3) | (vals == 4)).all(axis=1))[0]
                if len(ok) == 0:
                    continue
                vi = int(ok[rng.integers(len(ok))])
            vk = E.REPS6[vi]; mk = E.mask_vec(vk)
            nms = ms.copy(); nms[j] = mj; nms[k] = mk
            if not mask_check(nms):
                continue
            Kp = K.copy(); Kp[:, j] = vj; Kp[:, k] = vk
        else:
            js = rng.choice(18, size=3, replace=False)
            Kp = K.copy(); nms = ms.copy(); stats['proposals'] += 1
            for j in js:
                v = E.REPS6[int(rng.integers(len(E.REPS6)))]
                Kp[:, int(j)] = v; nms[int(j)] = E.mask_vec(v)
            if not mask_check(nms):
                continue
        r = eval_K(Kp, check_rank=True)
        stats['evals'] += 1
        if not r.get('valid', False):
            continue
        R2 = r['R_phi']
        dR = R2 - R
        if dR <= 0 or rng.random() < math.exp(-dR / max(T, 1e-8)):
            K, ms, R, cur_r = Kp, nms, R2, r
            stats['accepted'] += 1
        if R2 < bref - 1e-11:
            stats['below'] += 1
        elif abs(R2 - bref) <= 1e-11:
            stats['ties'] += 1
        if R2 < bref + 0.005:
            stats['near'] += 1
        rec = dict(R_phi=float(R2), R2=float(r['R2']), D=int(r['D']),
                   delta=float(R2 - bref))
        push(top, 40, R2, rec)
        if R2 < stats['bestR'] - 1e-13:
            stats['bestR'] = float(R2)
            stats['best'] = dict(rec, K=Kp.astype(int).tolist())
            last_improve = time.time() - t0
        if time.time() - t0 - last_state > 5:
            last_state = time.time() - t0
            with open(rpath, 'w') as f:
                json.dump(dict(stats, top=top_list(top), elapsed=last_state), f, indent=1)
    stats['top'] = top_list(top); stats['elapsed'] = round(time.time() - t0, 2)
    with open(rpath, 'w') as f:
        json.dump(stats, f, indent=1)
    return stats


def run_evolution(wid, seed, budget, rpath):
    rng = np.random.default_rng(seed)
    bref = BASE; t0 = time.time()
    popsize = 24
    stats = dict(mode='evolution', worker=wid, seed=seed, proposals=0, evals=0,
                 generations=0, below=0, ties=0, near=0, bestR=bref, best=None)
    top = []
    # start population from baseline + random pair/single feasible perturbations
    pop = [(bref, E.K18.copy(), list(MS0))]
    while len(pop) < popsize:
        Kp = E.K18.copy(); ms = list(MS0)
        # random single feasible replacement in a column with a large list
        js = rng.choice(18, size=int(rng.integers(1, 3)), replace=False)
        nms = ms.copy(); ok = True
        for j in js:
            fl = E.feasible_list(ms, int(j))
            if len(fl) == 0:
                ok = False; break
            v = E.REPS6[int(fl[rng.integers(len(fl))])]
            Kp[:, int(j)] = v; nms[int(j)] = E.mask_vec(v)
        if not ok or not mask_check(nms):
            continue
        r = eval_K(Kp, check_rank=True)
        stats['evals'] += 1
        if not r.get('valid', False):
            continue
        R = r['R_phi']
        if R < bref - 1e-11:
            stats['below'] += 1
        pop.append((R, Kp, nms))
    pop.sort(key=lambda x: x[0])
    bestR = pop[0][0]
    bestK = pop[0][1].copy()
    while time.time() - t0 < budget:
        stats['generations'] += 1
        # tournament select parent
        def sel():
            idxs = [int(rng.integers(popsize)) for _ in range(3)]
            return min((pop[i] for i in idxs), key=lambda x: x[0])
        Rpar, Kpar, mpar = sel()
        Kp = Kpar.copy(); ms = mpar.copy()
        # mutate: pick 1-3 columns and replace with fresh feasible vectors
        nm = int(rng.integers(1, 4))
        js = rng.choice(18, size=nm, replace=False)
        stats['proposals'] += 1
        nms = ms.copy(); ok = True
        for j in js:
            j = int(j)
            # try feasible list relative to state with column j's own value retained? use current ms
            fl = E.feasible_list(ms, j)
            if len(fl) == 0:
                ok = False; break
            v = E.REPS6[int(fl[rng.integers(len(fl))])]
            Kp[:, j] = v; nms[j] = E.mask_vec(v)
        if not ok or not mask_check(nms):
            continue
        r = eval_K(Kp, check_rank=True)
        stats['evals'] += 1
        if not r.get('valid', False):
            continue
        R = r['R_phi']
        if R < bref - 1e-11:
            stats['below'] += 1
        elif abs(R - bref) <= 1e-11:
            stats['ties'] += 1
        if R < bref + 0.01:
            stats['near'] += 1
        rec = dict(R_phi=float(R), R2=float(r['R2']), D=int(r['D']),
                   delta=float(R - bref))
        push(top, 40, R, rec)
        # replace worst if better
        if R < pop[-1][0] - 1e-14:
            pop[-1] = (R, Kp, nms)
            pop.sort(key=lambda x: x[0])
            if R < bestR - 1e-13:
                bestR = R; bestK = Kp.copy()
                stats['bestR'] = float(R)
                stats['best'] = dict(rec, K=Kp.astype(int).tolist())
        if stats['generations'] % 15 == 0:
            # refresh worst two from baseline random feasible perturbation
            for ii in range(popsize - 2, popsize):
                Kp2 = E.K18.copy(); ms2 = list(MS0); nms2 = ms2.copy()
                j = int(rng.integers(18))
                fl = E.feasible_list(ms2, j)
                if len(fl) == 0:
                    continue
                v = E.REPS6[int(fl[rng.integers(len(fl))])]
                Kp2[:, j] = v; nms2[j] = E.mask_vec(v)
                r2 = eval_K(Kp2, check_rank=True); stats['evals'] += 1
                if not r2.get('valid', False):
                    continue
                R2 = r2['R_phi']
                if R2 < bref - 1e-11:
                    stats['below'] += 1
                pop[ii] = (R2, Kp2, nms2)
            pop.sort(key=lambda x: x[0])
    stats['top'] = top_list(top); stats['elapsed'] = round(time.time() - t0, 2)
    with open(rpath, 'w') as f:
        json.dump(stats, f, indent=1)
    return stats


def worker_main(args):
    wid, mode, seed, budget, rpath, chunk = args
    init_worker(wid, seed, budget, rpath)
    if mode == 'exhaustive_single':
        return exhaustive_single_chunk((wid, chunk))
    elif mode == 'pairs':
        return run_pairs(wid, seed, budget, rpath)
    elif mode == 'sa':
        return run_sa(wid, seed, budget, rpath)
    elif mode == 'evolution':
        return run_evolution(wid, seed, budget, rpath)
    else:
        raise ValueError(mode)


def main():
    mode = sys.argv[1]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 180.0
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 930300
    tag = sys.argv[5] if len(sys.argv) > 5 else mode
    t0 = time.time()
    ms0, lists0 = E.setup_baseline()
    print('mode', mode, 'baseline', repr(E.BASE_R18), 'workers', nproc,
          'budget', budget, 'seeds', seed0, flush=True)
    tasks = []
    if mode == 'exhaustive_single':
        allpairs = [(j, int(idx)) for j in range(18) for idx in lists0[j].tolist()]
        print('exhaustive_single tasks', len(allpairs), flush=True)
        # contiguous chunks
        chunks = [allpairs[i::nproc] for i in range(nproc)]
        for w in range(nproc):
            rp = str(OUT / f'04_n18_{tag}_w{w}.json')
            tasks.append((w, mode, seed0 + w, budget, rp, chunks[w]))
        with mp.get_context('fork').Pool(nproc) as pool:
            results = pool.map(worker_main, tasks)
        best = min((r for rr in results for r in rr['top']), key=lambda x: x['R_phi'])
        summ = dict(mode=mode, tag=tag, nproc=nproc, tasks=len(allpairs),
                    baseline=float(E.BASE_R18), best=best,
                    total_n=sum(r['n'] for r in results),
                    total_below=sum(r['below'] for r in results),
                    total_ties=sum(r['ties'] for r in results),
                    total_near=sum(r['near'] for r in results),
                    elapsed=round(time.time() - t0, 2), workers=results)
        with open(OUT / f'04_n18_{tag}_summary.json', 'w') as f:
            json.dump(summ, f, indent=1)
        print('DONE', mode, 'n', summ['total_n'], 'below', summ['total_below'],
              'ties', summ['total_ties'], 'near', summ['total_near'],
              'bestR', best['R_phi'], 'delta', best['delta'], 'elapsed', summ['elapsed'], flush=True)
        return
    for w in range(nproc):
        rp = str(OUT / f'04_n18_{tag}_w{w}.json')
        tasks.append((w, mode, seed0 + w, budget, rp, None))
    with mp.get_context('fork').Pool(nproc) as pool:
        results = pool.map(worker_main, tasks)
    best = None
    for r in results:
        if r.get('best') is not None and (best is None or r['best']['R_phi'] < best['R_phi']):
            best = r['best']
    summ = dict(mode=mode, tag=tag, nproc=nproc, budget=budget,
                seeds=[seed0 + w for w in range(nproc)],
                baseline=float(E.BASE_R18),
                total_proposals=sum(r.get('proposals', 0) for r in results),
                total_evals=sum(r.get('evals', 0) for r in results),
                total_below=sum(r.get('below', 0) for r in results),
                total_ties=sum(r.get('ties', 0) for r in results),
                total_near=sum(r.get('near', 0) for r in results),
                best=best, elapsed=round(time.time() - t0, 2),
                workers=[{k: v for k, v in r.items() if k != 'top'} for r in results])
    with open(OUT / f'04_n18_{tag}_summary.json', 'w') as f:
        json.dump(summ, f, indent=1)
    print('DONE', mode, 'evals', summ['total_evals'], 'below', summ['total_below'],
          'ties', summ['total_ties'], 'best', None if best is None else (best['R_phi'], best['delta']),
          'elapsed', summ['elapsed'], flush=True)


if __name__ == '__main__':
    main()
