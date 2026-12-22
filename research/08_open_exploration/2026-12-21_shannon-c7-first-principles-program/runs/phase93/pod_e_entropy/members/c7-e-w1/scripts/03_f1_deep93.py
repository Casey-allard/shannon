#!/usr/bin/env python3
"""Phase 93 w1 deep fresh multi-worker random-gauge structural search on F1
canonical P (3x12 over F7), using the exact factor-aware F1Engine.

Strategies per worker (fresh seeds new93xxxx):
  sa       : simulated annealing / ILS with restarts (single-entry, column,
             multi-entry moves; temperature schedules)
  evolution: population-based evolutionary search (mutation + crossover)
  beam     : beam search expanding top candidates by single-entry neighbours
  ils      : iterated local search with greedy single-entry descent + kicks

Any candidate strictly below the baseline (fast float, tolerance 1e-10) is
logged for direct n27 full-D exact validation.
"""
from __future__ import annotations
import json, sys, time, heapq, math, os
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fast93 as F

OUT = HERE.parent / 'outputs'
ENG = None
BASE = None


def init_worker():
    global ENG, BASE
    ENG = F.F1Engine11()
    BASE = float(ENG.eval(np.zeros((3, 11), dtype=np.int64)))


def mkrec(ENG, P, bref):
    ex = ENG.eval(P, extra=True)
    return dict(R_phi=float(ex['R_phi']), R2=float(ex['R2']),
                R_J=float(ex['R_J']), R_full=float(ex['R_full']),
                Ea=float(ex['Ea']), Z=float(ex['Z']), D_size=int(ex['D_size']),
                delta=float(ex['R_phi'] - bref), P=P.tolist(),
                Q11=[int(x) for x in P.reshape(-1)],
                P12=F.P12_from_Q11(P).tolist())


def random_sparse(rng):
    P = np.zeros((3, 11), dtype=np.int64)
    k = int(rng.integers(1, 8))
    pos = rng.choice(33, size=k, replace=False)
    P.reshape(-1)[pos] = rng.integers(1, 7, size=k)
    return P


def random_dense(rng):
    return rng.integers(0, 7, size=(3, 11), dtype=np.int64)


def mutate(rng, P, mode=None):
    Q = P.copy()
    if mode is None:
        mode = rng.random()
    if mode < 0.50:
        r = int(rng.integers(3)); c = int(rng.integers(11))
        old = Q[r, c]
        v = int(rng.integers(0, 6))
        if v >= old:
            v += 1
        Q[r, c] = v
    elif mode < 0.78:
        c = int(rng.integers(11))
        if rng.random() < 0.5:
            Q[:, c] = rng.integers(0, 7, size=3)
        else:
            # single-entry within column
            Q[int(rng.integers(3)), c] = rng.integers(0, 7)
    else:
        k = int(rng.integers(2, 7))
        for _ in range(k):
            Q[int(rng.integers(3)), int(rng.integers(11))] = rng.integers(0, 7)
    return Q


def run_sa(wid, seed, budget, bref):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    top = []  # heap of (R, serialized)
    best = (bref, np.zeros((3, 11), dtype=np.int64))
    n_ev = 0; n_improve = 0; n_below = 0; restarts = 0
    cur = np.zeros((3, 11), dtype=np.int64); curR = bref
    steps_since = 0
    temp = 0.04
    while time.time() - t0 < budget:
        if steps_since > 2500 or (steps_since > 300 and rng.random() < 0.002):
            # restart from baseline or random sparse
            restarts += 1
            if rng.random() < 0.55:
                cur = np.zeros((3, 11), dtype=np.int64); curR = bref
            else:
                cur = random_sparse(rng); curR = float(ENG.eval(cur))
                n_ev += 1
            steps_since = 0
            temp = 0.03 + 0.06 * rng.random()
        Q = mutate(rng, cur)
        R = float(ENG.eval(Q)); n_ev += 1; steps_since += 1
        d = R - curR
        if d <= 0 or rng.random() < math.exp(-d / max(temp, 1e-6)):
            cur = Q; curR = R
        # gradual cooling with reheat
        temp *= 0.9993
        if temp < 1e-4:
            temp = 0.002 + 0.02 * rng.random()
        if R < best[0] - 1e-13:
            best = (R, Q.copy()); n_improve += 1
            if R < bref - 1e-10:
                n_below += 1
        if len(top) < 40:
            top.append((R, Q.copy())); top.sort(key=lambda x: x[0])
        elif R < top[-1][0]:
            top[-1] = (R, Q.copy()); top.sort(key=lambda x: x[0])
    return dict(strategy='sa', worker=wid, seed=seed, evals=n_ev,
                restarts=restarts, improve_steps=n_improve, below=n_below,
                best=(mkrec(ENG, best[1], bref) if best[0] < bref - 1e-13 else None),
                top=[mkrec(ENG, P, bref) for R, P in top[:15]], elapsed=time.time() - t0)


def run_ils(wid, seed, budget, bref):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    top = []
    best = (bref, np.zeros((3, 11), dtype=np.int64))
    n_ev = 0; n_improve = 0; n_below = 0; restarts = 0; descent_steps = 0
    cur = np.zeros((3, 11), dtype=np.int64); curR = bref
    while time.time() - t0 < budget:
        # kick
        kicks = int(rng.integers(2, 6))
        Q = cur.copy()
        for _ in range(kicks):
            Q[int(rng.integers(3)), int(rng.integers(11))] = rng.integers(0, 7)
        R = float(ENG.eval(Q)); n_ev += 1
        # stochastic local descent: random single-entry probes, accept improving
        for _ in range(120):
            if time.time() - t0 >= budget:
                break
            r = int(rng.integers(3)); c = int(rng.integers(11))
            old = Q[r, c]; v = int(rng.integers(0, 6))
            if v >= old:
                v += 1
            Q2 = Q.copy(); Q2[r, c] = v
            R2 = float(ENG.eval(Q2)); n_ev += 1; descent_steps += 1
            if R2 < R - 1e-14:
                Q = Q2; R = R2
        if R <= curR or rng.random() < 0.15:
            cur = Q; curR = R
        if R < best[0] - 1e-13:
            best = (R, Q.copy()); n_improve += 1
            if R < bref - 1e-10:
                n_below += 1
        if len(top) < 40:
            top.append((R, Q.copy())); top.sort(key=lambda x: x[0])
        elif R < top[-1][0]:
            top[-1] = (R, Q.copy()); top.sort(key=lambda x: x[0])
        if R > bref + 0.3 or rng.random() < 0.01:
            # occasional fresh restart
            restarts += 1
            if rng.random() < 0.5:
                cur = np.zeros((3, 11), dtype=np.int64); curR = bref
            else:
                cur = random_sparse(rng); curR = float(ENG.eval(cur)); n_ev += 1
    return dict(strategy='ils', worker=wid, seed=seed, evals=n_ev,
                restarts=restarts, improve_steps=n_improve, below=n_below,
                best=(mkrec(ENG, best[1], bref) if best[0] < bref - 1e-13 else None),
                top=[mkrec(ENG, P, bref) for R, P in top[:15]], elapsed=time.time() - t0)


def run_evolution(wid, seed, budget, bref):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    popsize = 60
    pop = []  # (R, P)
    n_ev = 0; n_below = 0
    # initialize: baseline + random sparse + random dense
    pop.append((bref, np.zeros((3, 11), dtype=np.int64)))
    for i in range(popsize - 1):
        P = random_sparse(rng) if i % 3 else random_dense(rng)
        R = float(ENG.eval(P)); n_ev += 1
        pop.append((R, P))
        if R < bref - 1e-10:
            n_below += 1
    pop.sort(key=lambda x: x[0])
    gens = 0
    best = (pop[0][0], pop[0][1].copy())
    while time.time() - t0 < budget:
        gens += 1
        # tournament selection
        def sel():
            cand = [pop[int(rng.integers(popsize))] for _ in range(3)]
            return min(cand, key=lambda x: x[0])[1]
        pa = sel()
        child = pa.copy()
        if rng.random() < 0.25:
            pb = sel()
            # crossover: row-wise or column-wise
            if rng.random() < 0.5:
                rr = int(rng.integers(1, 3))
                child[rr:] = pb[rr:]
            else:
                cc = int(rng.integers(1, 11))
                child[:, cc:] = pb[:, cc:]
        nm = int(rng.integers(1, 4))
        for _ in range(nm):
            child = mutate(rng, child)
        R = float(ENG.eval(child)); n_ev += 1
        if R < bref - 1e-10:
            n_below += 1
        # replace worst if better, preserving some diversity
        if R < pop[-1][0] - 1e-14:
            pop[-1] = (R, child)
            pop.sort(key=lambda x: x[0])
            if R < best[0] - 1e-13:
                best = (R, child.copy())
        if gens % 20 == 0:
            # refresh a few worst with random sparse
            for idx in range(popsize - 4, popsize):
                P = random_sparse(rng)
                R = float(ENG.eval(P)); n_ev += 1
                pop[idx] = (R, P)
                if R < bref - 1e-10:
                    n_below += 1
            pop.sort(key=lambda x: x[0])
    return dict(strategy='evolution', worker=wid, seed=seed, evals=n_ev,
                generations=gens, below=n_below,
                best=(mkrec(ENG, best[1], bref) if best[0] < bref - 1e-13 else None),
                top=[mkrec(ENG, P, bref) for R, P in pop[:15]], elapsed=time.time() - t0)


def run_beam(wid, seed, budget, bref):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    beam_w = 16
    n_ev = 0; n_below = 0
    # seed beam with baseline and best single-entry neighbours (all 216 from baseline)
    cand = []
    P0 = np.zeros((3, 11), dtype=np.int64)
    cand.append((bref, P0))
    cells = [(r, c) for r in range(3) for c in range(11)]
    for r, c in cells:
        for v in range(1, 7):
            P = np.zeros((3, 11), dtype=np.int64); P[r, c] = v
            R = float(ENG.eval(P)); n_ev += 1
            cand.append((R, P))
            if R < bref - 1e-10:
                n_below += 1
    cand.sort(key=lambda x: x[0])
    beam = cand[:beam_w]
    best = (beam[0][0] if beam[0][0] < bref else bref,
            beam[0][1].copy() if beam[0][0] < bref else P0)
    seen = {tuple(P.reshape(-1).tolist()) for R, P in beam}
    rounds = 0
    while time.time() - t0 < budget:
        rounds += 1
        new = list(beam)
        for R0, P in beam:
            # expand with random few-entry neighbours
            for _ in range(3):
                if time.time() - t0 >= budget:
                    break
                Q = P.copy()
                nm = 1 if rng.random() < 0.7 else 2
                for _ in range(nm):
                    Q[int(rng.integers(3)), int(rng.integers(11))] = rng.integers(0, 7)
                key = tuple(Q.reshape(-1).tolist())
                if key in seen:
                    continue
                seen.add(key)
                R = float(ENG.eval(Q)); n_ev += 1
                if R < bref - 1e-10:
                    n_below += 1
                new.append((R, Q))
        new.sort(key=lambda x: x[0])
        # keep best beam_w unique
        beam = []
        seen2 = set()
        for R, P in new:
            key = tuple(P.reshape(-1).tolist())
            if key in seen2:
                continue
            seen2.add(key); beam.append((R, P))
            if len(beam) >= beam_w:
                break
        if beam[0][0] < best[0] - 1e-13:
            best = (beam[0][0], beam[0][1].copy())
    return dict(strategy='beam', worker=wid, seed=seed, evals=n_ev,
                rounds=rounds, below=n_below,
                best=(mkrec(ENG, best[1], bref) if best[0] < bref - 1e-13 else None),
                top=[mkrec(ENG, P, bref) for R, P in beam[:15]], elapsed=time.time() - t0)


def worker_main(args):
    wid, strategy, seed, budget, outpath = args
    init_worker()
    bref = BASE
    if strategy == 'sa':
        r = run_sa(wid, seed, budget, bref)
    elif strategy == 'ils':
        r = run_ils(wid, seed, budget, bref)
    elif strategy == 'evolution':
        r = run_evolution(wid, seed, budget, bref)
    elif strategy == 'beam':
        r = run_beam(wid, seed, budget, bref)
    else:
        raise ValueError(strategy)
    r['baseline_fast'] = bref
    with open(outpath, 'w') as f:
        json.dump(r, f, indent=1)
    print('WORKER_DONE', wid, strategy, 'evals', r['evals'], 'bestdelta',
          None if r.get('best') is None else r['best']['delta'], 'below', r['below'],
          'elapsed', round(r['elapsed'], 2), flush=True)
    return r


def main():
    # args: strategy nproc budget seed0 tag
    strategy = sys.argv[1]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 240.0
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 930200
    tag = sys.argv[5] if len(sys.argv) > 5 else strategy
    t0 = time.time()
    tasks = []
    for w in range(nproc):
        op = OUT / f'03_f1_{tag}_w{w}.json'
        tasks.append((w, strategy, seed0 + w, budget, str(op)))
    with mp.get_context('fork').Pool(nproc, initializer=init_worker) as pool:
        results = pool.map(worker_main, tasks)
    best = None
    for r in results:
        if r.get('best') is not None and (best is None or r['best']['R_phi'] < best['R_phi']):
            best = r['best']
    summ = dict(strategy=strategy, tag=tag, seeds=[seed0 + w for w in range(nproc)],
                nproc=nproc, budget=budget,
                total_evals=sum(r['evals'] for r in results),
                total_below=sum(r['below'] for r in results),
                baseline_fast=results[0]['baseline_fast'] if results else None,
                best=best, elapsed=round(time.time() - t0, 2),
                workers=[{k: v for k, v in r.items() if k != 'top'} for r in results])
    with open(OUT / f'03_f1_{tag}_summary.json', 'w') as f:
        json.dump(summ, f, indent=1)
    print('ALL_DONE', strategy, 'evals', summ['total_evals'], 'below', summ['total_below'],
          'best', None if best is None else (best['R_phi'], best['delta']),
          'elapsed', summ['elapsed'], flush=True)


if __name__ == '__main__':
    main()
