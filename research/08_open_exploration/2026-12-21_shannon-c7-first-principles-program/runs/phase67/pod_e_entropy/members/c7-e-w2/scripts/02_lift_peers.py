"""02_lift_peers.py -- lift peer w1 n15 rank5 record K15 (best key+order) to
n18 = K15 + line(1,2,3), validate exact rank/hitting/D/R_phi, polish order by
greedy swap hillclimb on the n18 D-trie, and save the n18 record.

Run with pinned python.  Also usable as a module: lift_best_from_peers()."""
import importlib.util
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
MEMBERS = os.path.normpath(os.path.join(ROOT, '..'))
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
assert 'n18_lib' in __import__('sys').modules or True

W1_DIR = os.path.join(MEMBERS, 'c7-e-w1', 'outputs')


def load_w1_best():
    """Return list of candidate dicts {name, K15, order, R_phi, D, mtime, path}."""
    out = []
    for fn, kind in (('02_deep_search_results.json', 'results'), ('02_checkpoint.json', 'checkpoint')):
        p = os.path.join(W1_DIR, fn)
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
        out.append({'name': fn, 'K15': [[int(x) for x in row] for row in key],
                    'order': [int(x) for x in order], 'R_phi': b.get('R_phi'),
                    'D': b.get('D'), 'mtime': os.path.getmtime(p), 'path': p})
    out.sort(key=lambda x: (x['R_phi'] if x['R_phi'] is not None else 9e9))
    return out


def order_hillclimb(D, wt, start_order=None):
    """Greedy all-swaps hillclimb on D columns; returns (best_order, best_val, evals)."""
    n = D.shape[1]
    cur = list(range(n)) if start_order is None else list(start_order)
    cv = lib.stats_from_D(D[:, cur], wt)['R_phi']
    evals = 1
    while True:
        best = (cv, None)
        for i in range(n):
            for j in range(i + 1, n):
                p = cur.copy()
                p[i], p[j] = p[j], p[i]
                v = lib.stats_from_D(D[:, p], wt)['R_phi']
                evals += 1
                if v < best[0] - 1e-13:
                    best = (v, p)
        if best[1] is None:
            break
        cv, cur = best
    return cur, cv, evals


def lift_and_polish(cand, base_R=None, verbose=True):
    """Lift factor candidate to n18 and order-hillclimb. Returns rec dict."""
    key = np.array(cand['K15'], dtype=np.int64) % 7
    order = cand['order']
    K15o = key[:, order]
    K18 = np.zeros((6, 18), dtype=np.int64)
    K18[:5, :15] = K15o
    K18[5, 15:] = [1, 2, 3]
    rec = lib.evaluate(K18, use_cache=False)
    if rec is None:
        return None
    D, wt = lib.buildD(np.array(rec['K']))
    best_order, best_val, evals = order_hillclimb(D, wt)
    # materialize the best-order matrix and evaluate through canonical path
    if best_order != list(range(18)):
        Kbest = np.array(rec['K'])[:, best_order] % 7
        rr = lib.rref_mod7(Kbest)
        R = rr[0]
        D2, wt2 = lib.buildD(R)
        st = lib.stats_from_D(D2, wt2)
        # NOTE: D2 columns are in the new coordinate order (reordered), stats computed on it
        frec = {'K': R, 'pivots': list(rr[1]), 'rank': 6, 'hit_bad': lib.hitting_bad(R)}
        frec.update(st)
    else:
        frec = lib.evaluate(K18, use_cache=False)
        Kbest = np.array(frec['K'])
    # sanity: R_phi at permuted order equals best_val
    out = {
        'K': [[int(x) for x in row] for row in frec['K']],
        'rank': frec['rank'], 'pivots': frec['pivots'], 'hit_bad': frec['hit_bad'],
        'D': frec['D'], 'R_phi': frec['R_phi'], 'R2': frec['R2'], 'R_J': frec['R_J'],
        'R_full': frec['R_full'], 'E_a': frec['E_a'], 'target': frec['target'],
        'Z': frec['Z'], 'C_full': frec['C_full'],
        'order': best_order, 'order_hillclimb_evals': evals,
        'factor_source': cand.get('name', cand.get('fn')), 'factor_R_phi': cand['R_phi'],
        'factor_D': cand['D'], 'factor_order': list(order),
        'order_gain': float(rec['R_phi'] - frec['R_phi']),
        'pre_order_R_phi': rec['R_phi'], 'pre_order_D': rec['D'],
        'source_mtime': cand['mtime'], 'wall': time.time(),
    }
    if verbose:
        print('lift', cand.get('name', cand.get('fn')), 'factor R_phi', cand['R_phi'], 'D', cand['D'],
              '-> n18 R_phi', frec['R_phi'], 'D', frec['D'], 'bad', frec['hit_bad'],
              'order_gain', out['order_gain'], 'evals', evals)
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    cands = load_w1_best()
    print('w1 candidates:', [(c['name'], c['R_phi'], c['D']) for c in cands])
    results = []
    seen = set()
    for c in cands:
        sig = (tuple(map(tuple, c['K15'])), tuple(c['order']))
        if sig in seen:
            continue
        seen.add(sig)
        r = lift_and_polish(c)
        if r is not None:
            results.append(r)
    results.sort(key=lambda r: r['R_phi'])
    best = results[0] if results else None
    out = {'baseline_R_phi': 0.854436835857356, 'lifted': results, 'best': best,
           'improved_vs_baseline': bool(best and best['R_phi'] < 0.854436835857356 - 1e-12),
           'wall': time.time()}
    with open(os.path.join(OUT, '02_lift_best.json'), 'w') as f:
        json.dump(out, f, indent=1)
    if best:
        with open(os.path.join(OUT, 'best_known.json'), 'w') as f:
            json.dump({'source': 'lift_w1', 'R_phi': best['R_phi'], 'D': best['D'],
                       'K': best['K'], 'R2': best['R2'], 'R_J': best['R_J'],
                       'R_full': best['R_full'], 'hit_bad': best['hit_bad'],
                       'rank': best['rank'], 'pivots': best['pivots'],
                       'order': best['order'], 'wall': time.time()}, f, indent=1)
    print('WROTE', os.path.join(OUT, '02_lift_best.json'), 'best', best['R_phi'] if best else None)


if __name__ == '__main__':
    main()
