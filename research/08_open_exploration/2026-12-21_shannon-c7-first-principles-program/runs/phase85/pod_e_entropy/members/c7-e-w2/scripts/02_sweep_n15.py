#!/usr/bin/env python3
"""Exhaustive exact single-column-replacement sweep for n15 K15 (D563 baseline).

For every column j enumerate ALL v in F7^5 that keep hitting bad0 exactly
(derived from B_j = bad set ignoring column j; exhaustive over all 16807 v),
quotient by the exact column-sign gauge (+-v identical R_phi/R2/RJ/Rfull/D),
and exact-evaluate each rank5 representative. Parallel workers.
"""
import os, sys, json, time, argparse, multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n15_lib as L
from search_lib import (Ev15, compact, feasible_vectors, BASE_RPHI, BASE_RPHI_TRIE)
from base_data import K15

BASE_K = np.array(K15, dtype=np.int64)


def worker(task):
    j, arr = task
    ev = Ev15()
    best = None; top = []; rankfail = 0; evals = 0; hitfail = 0
    n_improve = 0; n_tie = 0; n_worse = 0
    for idx in range(len(arr)):
        v = arr[idx]
        K2 = BASE_K.copy(); K2[:, j] = v
        rr = L.rref_mod7(K2)
        if rr is None:
            rankfail += 1; continue
        R, piv = rr
        bad = L.hitting_bad(R)
        if bad != 0:
            hitfail += 1; continue
        key = R.astype(np.uint8).tobytes()
        rec = ev.cache.get(key, 'MISS')
        if rec == 'MISS':
            D, wt = L.buildD15(R)
            st = L.stats_from_D(D, wt)
            rec = compact({'K': R, 'pivots': piv, 'rank': 5, 'hit_bad': 0, **st})
            ev.cache[key] = rec
        evals += 1
        rp = rec['R_phi']
        if rp < BASE_RPHI_TRIE - 1e-11: n_improve += 1
        elif abs(rp - BASE_RPHI_TRIE) <= 1e-11: n_tie += 1
        else: n_worse += 1
        if best is None or rp < best['R_phi']:
            best = rec
        if len(top) < 10:
            top.append(rec); top.sort(key=lambda r: r['R_phi'])
        elif rp < top[-1]['R_phi']:
            top[-1] = rec; top.sort(key=lambda r: r['R_phi'])
    return {'j': j, 'evals': evals, 'rankfail': rankfail, 'hitfail': hitfail,
            'n_improve': n_improve, 'n_tie': n_tie, 'n_worse': n_worse,
            'best': best, 'top': top[:4]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    feas = []; b_sizes = []; counts_full = []
    for j in range(15):
        fv, bs = feasible_vectors(BASE_K, j, quotient=False)
        counts_full.append(len(fv))
        fvq, _ = feasible_vectors(BASE_K, j, quotient=True)
        feas.append(fvq); b_sizes.append(bs)
    counts = [len(x) for x in feas]
    print('B sizes', b_sizes, flush=True)
    print('feasible full counts', counts_full, 'sign-quotient counts', counts,
          'total reps', sum(counts), flush=True)
    tasks = list(enumerate(feas))
    per_j = {}; top = {}
    tot_ev = 0; tot_rank = 0; tot_hit = 0
    tot_imp = 0; tot_tie = 0; tot_worse = 0
    ctx = mp.get_context('fork')
    with ctx.Pool(processes=args.workers) as pool:
        for res in pool.imap_unordered(worker, tasks, chunksize=1):
            j = res['j']
            per_j[str(j)] = {'evals': res['evals'], 'rankfail': res['rankfail'],
                             'hitfail': res['hitfail'], 'n_improve': res['n_improve'],
                             'n_tie': res['n_tie'], 'n_worse': res['n_worse'],
                             'best_R_phi': res['best']['R_phi'] if res['best'] else None,
                             'best_D': res['best']['D'] if res['best'] else None}
            tot_ev += res['evals']; tot_rank += res['rankfail']; tot_hit += res['hitfail']
            tot_imp += res['n_improve']; tot_tie += res['n_tie']; tot_worse += res['n_worse']
            for rec in ([res['best']] + res['top']):
                if rec is None: continue
                key = tuple(sum(rec['K'], []))
                if key not in top or rec['R_phi'] < top[key]['R_phi']:
                    top[key] = rec
            print(f"col {j} done evals={res['evals']} rankfail={res['rankfail']} hitfail={res['hitfail']} best={res['best']['R_phi'] if res['best'] else None} el={time.time()-t0:.1f}", flush=True)
    recs = sorted(top.values(), key=lambda r: r['R_phi'])
    out = {
        'phase': 85, 'member': 'c7-e-w2', 'role': 'exhaustive_single_column_replacement_n15',
        'baseline_float_R_phi_brief': BASE_RPHI, 'baseline_float_R_phi_trie': BASE_RPHI_TRIE,
        'B_j_sizes': b_sizes, 'feasible_counts_full': counts_full,
        'feasible_counts_sign_quotient': counts, 'total_sign_quotient_reps': sum(counts),
        'workers': args.workers, 'evals_exact': tot_ev, 'rankfail': tot_rank, 'hitfail': tot_hit,
        'n_improve': tot_imp, 'n_tie': tot_tie, 'n_worse': tot_worse,
        'elapsed_sec': time.time() - t0, 'per_column': per_j,
        'top': recs[:80], 'complete': True, 'ts': time.time(),
    }
    with open(os.path.join(OUT, '02_sweep_n15.json'), 'w') as f:
        json.dump(out, f)
    if recs:
        with open(os.path.join(OUT, '02_sweep_best.json'), 'w') as f:
            json.dump(recs[0], f, indent=1)
    print('DONE evals', tot_ev, 'rankfail', tot_rank, 'hitfail', tot_hit,
          'wall %.1f' % (time.time() - t0), 'best', recs[0]['R_phi'] if recs else None,
          'D', recs[0]['D'] if recs else None, flush=True)


if __name__ == '__main__':
    main()
