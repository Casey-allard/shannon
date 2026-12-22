#!/usr/bin/env python3
"""Phase-65 w1: probe mutation feasibility/hitting/Rphi landscape around K15_0."""
import sys, os, json, math, time, itertools, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import n15eval as E
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / 'outputs'
OUT.mkdir(parents=True, exist_ok=True)

K0 = [[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],
      [0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],
      [0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],
      [0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],
      [0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
KEY0 = E.rref_key(K0, 15, 5)
BASE_RPHI = 0.7115789432432673


def summarize(name, rows, total, t0, baseline=BASE_RPHI):
    rh = sorted(x['R_phi'] for x in rows)
    below = sum(1 for v in rh if v < baseline - 1e-10)
    below9 = sum(1 for v in rh if v < baseline - 1e-9)
    out = {'mutation': name, 'total': total, 'feasible_hitting': len(rows),
           'below_baseline_1e-10': below, 'below_baseline_1e-9': below9,
           'min_Rphi': rh[0] if rh else None, 'p10_Rphi': rh[int(0.1 * len(rh))] if rh else None,
           'median_Rphi': rh[len(rh) // 2] if rh else None,
           'max_Rphi': rh[-1] if rh else None,
           'best': min(rows, key=lambda x: x['R_phi']) if rows else None,
           'wall': round(time.time() - t0, 2)}
    print(name, 'total', total, 'feasible', len(rows), 'below', below, 'below9', below9,
          'min', out['min_Rphi'], 'median', out['median_Rphi'], 'wall', out['wall'], flush=True)
    return out


def main():
    ev = E.Evaluator()
    rng = np.random.default_rng(6510)
    results = {}

    # B. multi-entry edits: k distinct positions changed (RREF K0)
    for k in [2, 3, 4, 6, 8]:
        ts = time.time()
        N = 600
        rows = []
        hitf = rankf = 0
        for _ in range(N):
            K2 = [list(r) for r in KEY0]
            pos = rng.choice(75, size=k, replace=False)
            for p in pos:
                ri, ci = divmod(int(p), 15)
                old = K2[ri][ci]
                nv = int(rng.integers(0, 6))
                if nv >= old:
                    nv += 1
                K2[ri][ci] = nv
            kk = E.rref_key(K2, 15, 5)
            if kk is None:
                rankf += 1; continue
            if E.bad_count([list(r) for r in kk]) != 0:
                hitf += 1; continue
            r = ev.eval_key(kk)
            rows.append({'D': r['D_size'], 'R_phi': r['R_phi'], 'R2': r['R2'], 'R_J': r['R_J'],
                         'R_full': r['R_full'], 'K': [list(x) for x in kk]})
        s = summarize(f'random_multi_entry_k{k}', rows, N, ts)
        s['rankfail'] = rankf; s['hitfail'] = hitf
        results[s['mutation']] = s

    # C. row replacement: keep 4 rows of K0, replace row r by random vector
    for nrep in [1, 2, 3]:
        ts = time.time()
        N = 500
        rows = []
        hitf = rankf = 0
        for _ in range(N):
            M = [list(r) for r in KEY0]
            rr = rng.choice(5, size=nrep, replace=False)
            for ri in rr:
                M[int(ri)] = [int(x) for x in rng.integers(0, 7, size=15)]
            kk = E.rref_key(M, 15, 5)
            if kk is None:
                rankf += 1; continue
            if E.bad_count([list(r) for r in kk]) != 0:
                hitf += 1; continue
            r = ev.eval_key(kk)
            rows.append({'D': r['D_size'], 'R_phi': r['R_phi'], 'R2': r['R2'], 'R_J': r['R_J'],
                         'R_full': r['R_full'], 'K': [list(x) for x in kk]})
        s = summarize(f'row_replacement_n{nrep}_random', rows, N, ts)
        s['rankfail'] = rankf; s['hitfail'] = hitf
        results[s['mutation']] = s

    # C2. row replacement by random vector on a single coordinate support (structured small jump):
    # row_r <- row_r + random sparse vector with k entries (row addition changes subspace)
    for k in [1, 2, 3, 4]:
        ts = time.time()
        N = 400
        rows = []
        hitf = rankf = 0
        for _ in range(N):
            M = [list(r) for r in KEY0]
            ri = int(rng.integers(0, 5))
            pos = rng.choice(15, size=k, replace=False)
            for p in pos:
                M[ri][int(p)] = (M[ri][int(p)] + int(rng.integers(1, 7))) % 7
            kk = E.rref_key(M, 15, 5)
            if kk is None:
                rankf += 1; continue
            if E.bad_count([list(r) for r in kk]) != 0:
                hitf += 1; continue
            r = ev.eval_key(kk)
            rows.append({'D': r['D_size'], 'R_phi': r['R_phi'], 'R2': r['R2'], 'R_J': r['R_J'],
                         'R_full': r['R_full'], 'K': [list(x) for x in kk]})
        s = summarize(f'row_sparse_addition_k{k}', rows, N, ts)
        s['rankfail'] = rankf; s['hitfail'] = hitf
        results[s['mutation']] = s

    # D. random hitting repair from random subspace: greedy hillclimb on bad_count using single-entry edits
    ts = time.time()
    nstarts = 12
    repaired = []
    stats_rep = []
    for sidx in range(nstarts):
        M = rng.integers(0, 7, size=(5, 15)).tolist()
        best_bad = 10 ** 9
        best_K = None
        traj = []
        steps = 0
        while steps < 120:
            kk = E.rref_key(M, 15, 5)
            if kk is None:
                M = rng.integers(0, 7, size=(5, 15)).tolist(); continue
            R = [list(r) for r in kk]
            bc = E.bad_count(R)
            if bc < best_bad:
                best_bad = bc; best_K = R
            if bc == 0:
                break
            # sample candidate single-entry edits: pick best among random subset 120
            found = None
            for _ in range(140):
                ri = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                old = R[ri][ci]; nv = int(rng.integers(0, 6))
                if nv >= old: nv += 1
                M2 = [row[:] for row in R]; M2[ri][ci] = nv
                kk2 = E.rref_key(M2, 15, 5)
                if kk2 is None: continue
                bc2 = E.bad_count([list(x) for x in kk2])
                if bc2 < bc:
                    found = (bc2, [list(x) for x in kk2]); break
            if found is None:
                # random restart from best
                M = [row[:] for row in best_K]
                ri = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                M[ri][ci] = int(rng.integers(0, 7))
                steps += 1
                traj.append(best_bad)
                continue
            M = found[1]; steps += 1; traj.append(best_bad)
        kk = E.rref_key(M, 15, 5)
        bc = E.bad_count([list(x) for x in kk]) if kk is not None else None
        stats_rep.append({'start': sidx, 'steps': steps, 'final_bad': bc, 'traj': traj[-20:]})
        print('repair start', sidx, 'steps', steps, 'final_bad', bc, flush=True)
        if kk is not None and bc == 0:
            r = ev.eval_key(kk)
            repaired.append({'D': r['D_size'], 'R_phi': r['R_phi'], 'R2': r['R2'],
                             'R_J': r['R_J'], 'R_full': r['R_full'], 'K': [list(x) for x in kk]})
    s = summarize('random_repair_hillclimb_badcount', repaired, nstarts, ts)
    s['trajectories'] = stats_rep
    results[s['mutation']] = s

    # E. crossover between baseline and single-edit feasible parents
    ts = time.time()
    # get pool of hitting single-edit mutants (recompute quickly)
    pool = []
    for ri in range(5):
        for ci in range(15):
            old = KEY0[ri][ci]
            for nv in range(7):
                if nv == old: continue
                K2 = [list(r) for r in KEY0]; K2[ri][ci] = nv
                kk = E.rref_key(K2, 15, 5)
                if kk is None: continue
                if E.bad_count([list(r) for r in kk]) == 0:
                    pool.append(kk)
    rows = []
    N = 800
    hitf = rankf = 0
    for _ in range(N):
        pa = pool[int(rng.integers(len(pool)))]
        pb = pool[int(rng.integers(len(pool)))]
        # crossover: take subset of rows from both parents
        allrows = [list(r) for r in pa] + [list(r) for r in pb]
        idx = rng.choice(len(allrows), size=5, replace=False)
        M = [allrows[int(i)] for i in idx]
        # sometimes add a small mutation
        if rng.random() < 0.5:
            ri = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
            M[ri][ci] = (M[ri][ci] + int(rng.integers(1, 7))) % 7
        kk = E.rref_key(M, 15, 5)
        if kk is None:
            rankf += 1; continue
        if E.bad_count([list(r) for r in kk]) != 0:
            hitf += 1; continue
        r = ev.eval_key(kk)
        rows.append({'D': r['D_size'], 'R_phi': r['R_phi'], 'R2': r['R2'], 'R_J': r['R_J'],
                     'R_full': r['R_full'], 'K': [list(x) for x in kk]})
    s = summarize('crossover_single_edit_parents', rows, N, ts)
    s['rankfail'] = rankf; s['hitfail'] = hitf; s['pool_size'] = len(pool)
    results[s['mutation']] = s

    results['_baseline_R_phi'] = BASE_RPHI
    with open(OUT / 'probe_mutations.json', 'w') as f:
        json.dump(results, f, indent=1)
    print('wrote probe_mutations.json')


if __name__ == '__main__':
    main()
