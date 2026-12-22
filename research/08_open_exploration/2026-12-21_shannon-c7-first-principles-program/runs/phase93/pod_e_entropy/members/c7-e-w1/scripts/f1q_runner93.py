#!/usr/bin/env python3
"""Shared multiprocessing runner for F1 effective canonical Q (3x11, after eliminating redundant free col 9) exhaustive searches."""
from __future__ import annotations
import json, sys, time, itertools, os
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fast93 as F

OUT = HERE.parent / 'outputs'
ENG = None
BASE = None


def init_worker(oA=None, oB=None):
    global ENG, BASE
    ENG = F.F1Engine11(oA, oB)
    BASE = ENG.eval(np.zeros((3, 11), dtype=np.int64))


def eval_tasks(args):
    wid, tasks, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    bref = BASE
    n = 0
    below = 0
    near = 0
    best = None  # (R, desc, P)
    top = []  # kept list of (R, desc, P)
    for desc, P in tasks:
        P = np.asarray(P, dtype=np.int64) % 7
        R = ENG.eval(P)
        n += 1
        if R < bref - 1e-11:
            below += 1
        if R < bref + 1e-3:
            near += 1
        if len(top) < 60:
            top.append((float(R), desc, P.copy()))
            top.sort(key=lambda x: x[0])
        elif R < top[-1][0]:
            top[-1] = (float(R), desc, P.copy())
            top.sort(key=lambda x: x[0])
    top_records = []
    for R, desc, P in top[:30]:
        ex = ENG.eval(P, extra=True)
        top_records.append(dict(R_phi=float(ex['R_phi']), R2=float(ex['R2']),
                                R_J=float(ex['R_J']), R_full=float(ex['R_full']),
                                Ea=float(ex['Ea']), target=float(ex['target']),
                                Z=float(ex['Z']), C_full=float(ex['C_full']),
                                D_size=int(ex['D_size']), desc=desc,
                                P=P.tolist(), delta=float(ex['R_phi'] - bref)))
    return dict(worker=wid, seed=int(seed), n=int(n), below=int(below),
                near=int(near), top=top_records,
                elapsed=round(time.time() - t0, 3), proposals=n)


def make_tasks(mode):
    if mode == 'single_entry':
        for r in range(3):
            for c in range(11):
                for v in range(1, 7):
                    desc = dict(kind='single_entry', r=r, c=c, v=v)
                    P = np.zeros((3, 11), dtype=np.int64); P[r, c] = v
                    yield desc, P
    elif mode == 'single_column':
        for c in range(11):
            for code in range(1, 343):
                v = [(code // 7 ** i) % 7 for i in range(3)]
                desc = dict(kind='single_column', c=c, w=v, wcode=code)
                P = np.zeros((3, 11), dtype=np.int64); P[:, c] = v
                yield desc, P
    elif mode == 'two_entry':
        cells = [(r, c) for r in range(3) for c in range(11)]
        for a in range(len(cells)):
            r1, c1 = cells[a]
            for b in range(a + 1, len(cells)):
                r2, c2 = cells[b]
                for v1 in range(1, 7):
                    for v2 in range(1, 7):
                        desc = dict(kind='two_entry', r1=r1, c1=c1, v1=v1,
                                    r2=r2, c2=c2, v2=v2)
                        P = np.zeros((3, 11), dtype=np.int64)
                        P[r1, c1] = v1; P[r2, c2] = v2
                        yield desc, P
    elif mode == 'three_entry_row':
        # all triples within the same row of P: 3*(C(12,3)*216)
        for r in range(3):
            for cs in itertools.combinations(range(11), 3):
                for vs in itertools.product(range(1, 7), repeat=3):
                    desc = dict(kind='three_entry_row', r=r, cs=list(cs), vs=list(vs))
                    P = np.zeros((3, 11), dtype=np.int64)
                    for c, v in zip(cs, vs):
                        P[r, c] = v
                    yield desc, P
    elif mode == 'three_entry_col':
        # all triples within the same column: 12*(C(3,3)=1)*6^3 = 2592
        for c in range(11):
            for vs in itertools.product(range(1, 7), repeat=3):
                desc = dict(kind='three_entry_col', c=c, vs=list(vs))
                P = np.zeros((3, 11), dtype=np.int64); P[:, c] = vs
                yield desc, P
    elif mode == 'three_entry_in_rowpair':
        # positions from two rows only (2 cols etc.) -> sample modes handled elsewhere
        raise ValueError(mode)
    else:
        raise ValueError(mode)


def main():
    mode = sys.argv[1]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    shard = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    shard_id = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    seed0 = int(sys.argv[5]) if len(sys.argv) > 5 else 930100
    tag = sys.argv[6] if len(sys.argv) > 6 else mode
    t0 = time.time()
    tasks = list(make_tasks(mode))
    if shard > 1:
        tasks = tasks[shard_id::shard]
    # distribute round-robin into nproc chunks
    chunks = [tasks[i::nproc] for i in range(nproc)]
    args = [(w, chunks[w], seed0 + w) for w in range(nproc)]
    # init engines in children via fork
    init_worker()
    with mp.get_context('fork').Pool(nproc, initializer=init_worker) as pool:
        results = pool.map(eval_tasks, args)
    best = min((r for rr in results for r in rr['top']), key=lambda x: x['R_phi'])
    summ = dict(mode=mode, tag=tag, seeds=seed0, nproc=nproc, shard=shard,
                shard_id=shard_id, tasks=len(tasks),
                baseline_fast=float(BASE), best=best,
                total_below=sum(r['below'] for r in results),
                total_near=sum(r['near'] for r in results),
                total_n=sum(r['n'] for r in results),
                elapsed=round(time.time() - t0, 2),
                workers=results)
    out = OUT / f'02_f1_{tag}.json'
    with open(out, 'w') as f:
        json.dump(summ, f, indent=1)
    print('DONE', mode, 'n', summ['total_n'], 'below', summ['total_below'],
          'near', summ['total_near'], 'elapsed', summ['elapsed'],
          'bestR', best['R_phi'], 'delta', best['delta'], 'desc', best['desc'], flush=True)


if __name__ == '__main__':
    main()
