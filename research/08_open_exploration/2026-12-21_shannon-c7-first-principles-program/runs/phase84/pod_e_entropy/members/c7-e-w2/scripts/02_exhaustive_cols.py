#!/usr/bin/env python3
"""Exhaustive exact single-column-replacement sweep for baseline n18 K18.

For every column j, enumerate ALL v in F7^6 such that replacing column j by v
preserves hitting bad0 (derived exactly from B_j = bad set ignoring column j),
check rank6 by RREF, and exact-evaluate D/R_phi/R2/RJ/Rfull. Parallel 8 workers.
Also computes all-sign/column-order note and saves per-column minima/top archive.
"""
import os, sys, json, time, math, argparse, multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n18_lib as L
from search_lib import Ev18, feasible_vectors, compact, BASE_RPHI
from base_data import K18

BASE_K = np.array(K18, dtype=np.int64)
FEAS = None
KEEP_THRESH = BASE_RPHI + 0.05

def worker(task):
    cid, j, start, end = task
    ev = Ev18()
    arr = FEAS[j]
    best = None; top = []; rankfail = 0; evals = 0
    for idx in range(start, end):
        v = arr[idx].astype(np.int64)
        K2 = BASE_K.copy(); K2[:, j] = v
        rr = L.rref_mod7(K2)
        if rr is None:
            rankfail += 1; continue
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        rec = ev.cache.get(key, 'MISS')
        if rec is None: continue
        if rec == 'MISS':
            D, wt = L.buildD(R)
            st = L.stats_from_D(D, wt)
            rec = compact({'K': R, 'pivots': piv, 'rank': 6, 'hit_bad': 0, **st})
            ev.cache[key] = rec
        evals += 1
        rp = rec['R_phi']
        if best is None or rp < best['R_phi']:
            best = rec
        if rp < KEEP_THRESH and len(top) < 20:
            top.append(rec)
    if top:
        top.sort(key=lambda r: r['R_phi'])
        top = top[:4]
    return {'cid': cid, 'j': j, 'start': start, 'end': end, 'evals': evals,
            'rankfail': rankfail, 'best': best, 'top': top}

def main():
    global FEAS
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--chunk', type=int, default=64)
    ap.add_argument('--seconds', type=float, default=0.0)
    ap.add_argument('--max-evals', type=int, default=0)
    args = ap.parse_args()
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    feas_lists = []; b_sizes = []
    for j in range(18):
        fv, bs = feasible_vectors(BASE_K, j)
        # Exact sign-pair quotient: replacing a column by v or -v yields coordinate
        # sign-permuted D and identical R_phi/R2/RJ/Rfull, D, hitting. Keep one rep
        # per +- pair: first nonzero coordinate in {1,2,3}.
        fvi = fv.astype(np.int64)
        nz = fvi != 0
        first = np.argmax(nz, axis=1)
        firstval = fvi[np.arange(len(fvi)), first]
        keep = (firstval >= 1) & (firstval <= 3)
        fv = fv[keep]
        feas_lists.append(fv); b_sizes.append(bs)
    FEAS = feas_lists
    counts = [len(x) for x in feas_lists]
    total = sum(counts)
    print('B sizes', b_sizes, flush=True)
    print('feasible counts', counts, 'total', total, flush=True)
    tasks = []; cid = 0; done_ev = 0
    for j in range(18):
        n = len(FEAS[j]); st = 0
        while st < n:
            en = min(n, st + args.chunk)
            if args.max_evals and done_ev >= args.max_evals: break
            if args.max_evals: en = min(en, st + (args.max_evals - done_ev))
            tasks.append((cid, j, st, en)); cid += 1; done_ev += en - st; st = en
        if args.max_evals and done_ev >= args.max_evals: break
    print('tasks', len(tasks), 'planned evals', done_ev, flush=True)
    top = {}
    per_j = {}
    tot_evals = 0; tot_rankfail = 0; tot_cache = 0; done_tasks = 0
    ctx = mp.get_context('fork')
    t_start = time.time()
    with ctx.Pool(processes=args.workers) as pool:
        for res in pool.imap_unordered(worker, tasks, chunksize=1):
            done_tasks += 1
            tot_evals += res['evals']; tot_rankfail += res['rankfail']
            j = res['j']
            pj = per_j.setdefault(j, {'evals': 0, 'rankfail': 0, 'best': None, 'best_v_saved': False})
            pj['evals'] += res['evals']; pj['rankfail'] += res['rankfail']
            for rec in [res['best']] + res['top']:
                if rec is None: continue
                key = tuple(sum(rec['K'], []))
                if key not in top or rec['R_phi'] < top[key]['R_phi']:
                    top[key] = rec
                if pj['best'] is None or rec['R_phi'] < pj['best']['R_phi']:
                    pj['best'] = rec
            if done_tasks % 25 == 0 or done_tasks == len(tasks):
                el = time.time() - t_start
                rate = tot_evals / max(el, 1e-9)
                print(f'progress {done_tasks}/{len(tasks)} evals={tot_evals} rankfail={tot_rankfail} rate={rate:.1f}/s elapsed={el:.1f}s top={min(r["R_phi"] for r in top.values()) if top else None}', flush=True)
                if time.time() - t0 > 2 and done_tasks % 100 == 0:
                    save_partial(top, per_j, counts, b_sizes, tot_evals, tot_rankfail, time.time()-t_start, final=False)
            if args.seconds and time.time() - t_start > args.seconds:
                print('time cap reached, terminating pool', flush=True)
                pool.terminate(); break
    el = time.time() - t_start
    save_partial(top, per_j, counts, b_sizes, tot_evals, tot_rankfail, el, final=True)
    print('DONE evals', tot_evals, 'rankfail', tot_rankfail, 'wall', el, 'top', min(r['R_phi'] for r in top.values()) if top else None, flush=True)

def save_partial(top, per_j, counts, b_sizes, tot_evals, tot_rankfail, el, final):
    recs = sorted(top.values(), key=lambda r: r['R_phi'])
    out = {
        'phase': 84, 'member': 'c7-w2', 'role': 'exhaustive_single_column_replacement',
        'baseline_float_R_phi': BASE_RPHI, 'workers': 8, 'chunk': 64,
        'B_j_sizes': b_sizes, 'feasible_counts': counts, 'total_feasible_plans': sum(counts),
        'evals_exact': tot_evals, 'rankfail': tot_rankfail, 'elapsed_sec': el,
        'per_column': {str(j): {'evals': per_j[j]['evals'], 'rankfail': per_j[j]['rankfail'],
                                 'best_R_phi': per_j[j]['best']['R_phi'] if per_j[j]['best'] else None,
                                 'best_D': per_j[j]['best']['D'] if per_j[j]['best'] else None}
                        for j in sorted(per_j)},
        'top': recs[:120], 'complete': bool(final), 'ts': time.time(),
    }
    p = os.path.join(OUT, '02_exhaustive_cols.json')
    tmp = p + '.tmp'
    with open(tmp, 'w') as f: json.dump(out, f)
    os.replace(tmp, p)
    if recs:
        with open(os.path.join(OUT, '02_sweep_best.json'), 'w') as f: json.dump(recs[0], f, indent=1)

if __name__ == '__main__': main()
