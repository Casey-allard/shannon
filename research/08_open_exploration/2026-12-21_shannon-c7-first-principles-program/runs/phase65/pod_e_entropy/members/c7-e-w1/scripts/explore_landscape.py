#!/usr/bin/env python3
"""Phase-65 w1: landscape exploration around K15_0 (single edits, shears, swaps, random)."""
import sys, os, json, math, time, itertools, random
from collections import Counter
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

def main():
    t0 = time.time()
    ev = E.Evaluator()
    base = ev.eval_key(KEY0)
    print('base Rphi', base['R_phi'], 'D', base['D_size'], flush=True)
    out = {'baseline_R_phi': base['R_phi'], 'baseline_D': base['D_size']}

    # 1. all single-entry edits of RREF K0
    ts = time.time()
    edits = []
    rankfail = hitfail = 0
    same_key = 0
    for ri in range(5):
        for ci in range(15):
            old = KEY0[ri][ci]
            for nv in range(7):
                if nv == old:
                    continue
                K2 = [list(r) for r in KEY0]
                K2[ri][ci] = nv
                kk = E.rref_key(K2, 15, 5)
                if kk is None:
                    rankfail += 1
                    continue
                if kk == KEY0:
                    same_key += 1
                    continue
                bad = E.bad_count([list(r) for r in kk])
                if bad != 0:
                    hitfail += 1
                    continue
                r = ev.eval_key(kk)
                edits.append({'row': ri, 'col': ci, 'old': old, 'new': nv,
                              'D': r['D_size'], 'R_phi': r['R_phi'], 'R2': r['R2'],
                              'R_J': r['R_J'], 'R_full': r['R_full'], 'K': [list(x) for x in kk]})
    edits_sorted = sorted(edits, key=lambda x: x['R_phi'])
    best_edit = edits_sorted[0] if edits_sorted else None
    below = sum(1 for x in edits if x['R_phi'] < BASE_RPHI - 1e-12)
    print('SINGLE EDITS total450 rankfail', rankfail, 'samekey', same_key, 'hitfail', hitfail,
          'feasible', len(edits), 'below', below, 'best', best_edit['R_phi'] if best_edit else None,
          'wall', round(time.time() - ts, 2), flush=True)
    if edits_sorted:
        print('  best edit rows/col', best_edit['row'], best_edit['col'], 'D', best_edit['D'], 'R2', best_edit['R2'], flush=True)
        print('  top5', [(round(x['R_phi'], 6), x['row'], x['col'], x['D']) for x in edits_sorted[:5]], flush=True)
    out['single_entry_edits'] = {'total': 450, 'rankfail': rankfail, 'same_key': same_key,
                                 'hitfail': hitfail, 'feasible_hitting': len(edits),
                                 'below_baseline': below, 'best': best_edit,
                                 'top20': edits_sorted[:20], 'wall': round(time.time() - ts, 2)}

    # 2. column shears: col j <- col j + a*col k (on K0 rows, then rref)
    ts = time.time()
    shears = []
    rankfail = hitfail = 0
    for j in range(15):
        for k in range(15):
            if j == k:
                continue
            for a in range(1, 7):
                M = [list(map(int, r)) for r in KEY0]
                for i in range(5):
                    M[i][j] = (M[i][j] + a * M[i][k]) % 7
                kk = E.rref_key(M, 15, 5)
                if kk is None:
                    rankfail += 1
                    continue
                if kk == KEY0:
                    continue
                bad = E.bad_count([list(r) for r in kk])
                if bad != 0:
                    hitfail += 1
                    continue
                r = ev.eval_key(kk)
                shears.append({'j': j, 'k': k, 'a': a, 'D': r['D_size'], 'R_phi': r['R_phi'],
                               'R2': r['R2'], 'R_J': r['R_J'], 'R_full': r['R_full'],
                               'K': [list(x) for x in kk]})
    shears_sorted = sorted(shears, key=lambda x: x['R_phi'])
    below = sum(1 for x in shears if x['R_phi'] < BASE_RPHI - 1e-12)
    best_shear = shears_sorted[0] if shears_sorted else None
    print('COLUMN SHEARS total1260 rankfail', rankfail, 'hitfail', hitfail, 'feasible', len(shears),
          'below', below, 'best', best_shear['R_phi'] if best_shear else None,
          'wall', round(time.time() - ts, 2), flush=True)
    if shears_sorted:
        print('  best shear', best_shear['j'], best_shear['k'], best_shear['a'], 'D', best_shear['D'], flush=True)
        print('  top5', [(round(x['R_phi'], 6), x['j'], x['k'], x['a'], x['D']) for x in shears_sorted[:5]], flush=True)
    out['column_shears'] = {'total': 1260, 'rankfail': rankfail, 'hitfail': hitfail,
                            'feasible_hitting': len(shears), 'below_baseline': below,
                            'best': best_shear, 'top20': shears_sorted[:20],
                            'wall': round(time.time() - ts, 2)}

    # 3. all column swaps (order changes) evaluated with FastEV on baseline D
    ts = time.time()
    D, wt, w = ev.D_of(KEY0)
    swaps = []
    for i in range(15):
        for j in range(i + 1, 15):
            o = list(range(15)); o[i], o[j] = o[j], o[i]
            r = E.stats_from_D(D, wt, 15, order=o, weights=w)
            swaps.append({'swap': [i, j], 'R_phi': r['R_phi'], 'R2': r['R2'], 'R_J': r['R_J'],
                          'R_full': r['R_full']})
    swaps_sorted = sorted(swaps, key=lambda x: x['R_phi'])
    below = sum(1 for x in swaps if x['R_phi'] < BASE_RPHI - 1e-12)
    print('ALL 105 SWAPS below', below, 'best', swaps_sorted[0]['R_phi'], 'swap', swaps_sorted[0]['swap'],
          'best_R2', min(x['R2'] for x in swaps), 'wall', round(time.time() - ts, 2), flush=True)
    out['all_swaps'] = {'count': 105, 'below_baseline': below, 'best': swaps_sorted[0],
                        'top10': swaps_sorted[:10], 'min_Rphi': min(x['R_phi'] for x in swaps),
                        'max_Rphi': max(x['R_phi'] for x in swaps), 'wall': round(time.time() - ts, 2)}

    # 4. random order SA from identity (quick check of order optimum for baseline)
    ts = time.time()
    rng = np.random.default_rng(6501)
    best_overall = {'R_phi': BASE_RPHI, 'order': list(range(15))}
    n_restarts = 8
    iters = 800
    for rs in range(n_restarts):
        cur = list(map(int, rng.permutation(15))) if rs > 0 else list(range(15))
        rr = E.stats_from_D(D, wt, 15, order=cur, weights=w)
        best = dict(rr); bo = cur[:]
        T0, T1 = 0.02, 5e-5
        for it in range(iters):
            typ = rng.random()
            if typ < 0.7:
                i, j = rng.choice(15, size=2, replace=False)
                o = cur[:]; o[i], o[j] = o[j], o[i]
            elif typ < 0.9:
                i, j = sorted(rng.choice(15, size=2, replace=False))
                o = cur[:i] + cur[i + 1:j + 1] + [cur[i]] + cur[j + 1:]
            else:
                i, j = sorted(rng.choice(15, size=2, replace=False))
                o = cur[:]; o[i:j + 1] = reversed(o[i:j + 1])
            r2 = E.stats_from_D(D, wt, 15, order=o, weights=w)
            t = T0 * (T1 / T0) ** ((it + 1) / iters)
            delta = r2['R_phi'] - rr['R_phi']
            if delta < 0 or rng.random() < math.exp(-delta / max(t, 1e-12)):
                cur = o; rr = r2
                if rr['R_phi'] < best['R_phi'] - 1e-13:
                    best = dict(rr); bo = cur[:]
        if best['R_phi'] < best_overall['R_phi'] - 1e-13:
            best_overall = {'R_phi': best['R_phi'], 'order': bo, 'R2': best['R2'], 'R_J': best['R_J'], 'R_full': best['R_full']}
        print('order SA restart', rs, 'best', best['R_phi'], 'global', best_overall['R_phi'], flush=True)
    out['order_sa_baseline'] = {'restarts': n_restarts, 'iters': iters, 'best': best_overall,
                                'improved': best_overall['R_phi'] < BASE_RPHI - 1e-12,
                                'wall': round(time.time() - ts, 2)}

    # 5. random rank5 row-replacement / random subspaces hitting rate
    ts = time.time()
    rng2 = np.random.default_rng(6502)
    trials = 200
    rankfail = hitfail = 0
    bad_hist = []
    for _ in range(trials):
        M = rng2.integers(0, 7, size=(5, 15)).tolist()
        kk = E.rref_key(M, 15, 5)
        if kk is None:
            rankfail += 1
            continue
        bc = E.bad_count([list(r) for r in kk])
        bad_hist.append(bc)
        if bc != 0:
            hitfail += 1
    print('RANDOM subspaces', trials, 'rankfail', rankfail, 'hitting', trials - rankfail - hitfail,
          'bad mean', float(np.mean(bad_hist)) if bad_hist else None, 'min bad', min(bad_hist) if bad_hist else None,
          'wall', round(time.time() - ts, 2), flush=True)
    out['random_subspaces'] = {'trials': trials, 'rankfail': rankfail, 'hitting': trials - rankfail - hitfail,
                               'bad_mean': float(np.mean(bad_hist)) if bad_hist else None,
                               'bad_min': int(min(bad_hist)) if bad_hist else None,
                               'bad_max': int(max(bad_hist)) if bad_hist else None,
                               'wall': round(time.time() - ts, 2)}

    out['wall'] = round(time.time() - t0, 2)
    with open(OUT / 'explore_landscape.json', 'w') as f:
        json.dump(out, f, indent=1)
    print('wrote explore_landscape.json wall', out['wall'])

if __name__ == '__main__':
    main()
