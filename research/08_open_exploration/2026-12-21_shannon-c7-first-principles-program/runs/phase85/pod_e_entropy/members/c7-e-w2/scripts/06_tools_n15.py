#!/usr/bin/env python3
"""Phase85 w2: structural tool probes on n15 K15 D563:
random GL(5,7)/row mixing pure gauge, sign gauge, order probes, exhaustive
single-entry edits, exhaustive single-column shears, row replacements,
sparse row additions. Exact evaluator; accepts only rank5 hitting bad0.
"""
import os, sys, json, time, random, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n15_lib as L
from search_lib import (Ev15, compact, bad_ignoring_column, BASE_RPHI, BASE_RPHI_TRIE)
from base_data import K15

BASE_K = np.array(K15, dtype=np.int64)


def rref_k(K):
    rr = L.rref_mod7(K)
    if rr is None: return None
    return rr[0], rr[1]


def evaluate_candidate(ev, K2, out_list=None, tag=None):
    rr = rref_k(K2)
    if rr is None:
        return None, 'rankfail'
    R, piv = rr
    if L.hitting_bad(R) != 0:
        return None, 'hitfail'
    key = R.astype(np.uint8).tobytes()
    rec = ev.cache.get(key)
    if rec is None:
        D, wt = L.buildD15(R)
        st = L.stats_from_D(D, wt)
        rec = compact({'K': R, 'pivots': piv, 'rank': 5, 'hit_bad': 0, **st})
        ev.cache[key] = rec
    if out_list is not None:
        out_list.append((tag, rec))
    return rec, 'ok'


def main():
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    rng = random.Random(850301)
    ev = Ev15()
    out = {'phase': 85, 'member': 'c7-e-w2', 'role': 'tools_n15', 'seed': 850301,
           'baseline_R_phi_trie': BASE_RPHI_TRIE, 'baseline_R_phi_brief': BASE_RPHI}
    base_rec = ev.eval_full(BASE_K)
    assert base_rec is not None

    # 1) random GL(5,7) row mixing: pure gauge
    def rand_inv():
        while True:
            G = np.array([[rng.randrange(7) for _ in range(5)] for _ in range(5)], dtype=np.int64)
            if L.rref_mod7(G) is not None:
                return G
    can_eq = 0; metric_eq = 0
    for _ in range(100):
        G = rand_inv()
        K2 = (G @ BASE_K) % 7
        rr = L.rref_mod7(K2)
        if rr is not None and np.array_equal(rr[0], BASE_K):
            can_eq += 1
        rec = L.evaluate(K2, use_cache=False)
        if rec is not None and rec['hit_bad'] == 0 and abs(rec['R_phi'] - BASE_RPHI_TRIE) < 1e-12 and rec['D'] == 563:
            metric_eq += 1
    out['gauge_gl5_7'] = {'trials': 100, 'canonical_K_equal': can_eq, 'metrics_equal_Rphi': metric_eq}
    # row swaps / scalings pure gauge
    sw = 0; sc = 0
    for i in range(5):
        for j in range(i + 1, 5):
            K2 = BASE_K.copy(); K2[[i, j]] = K2[[j, i]]
            if np.array_equal(L.rref_mod7(K2)[0], BASE_K): sw += 1
    for i in range(5):
        for a in range(2, 7):
            K2 = BASE_K.copy(); K2[i] = (a * K2[i]) % 7
            if np.array_equal(L.rref_mod7(K2)[0], BASE_K): sc += 1
    out['row_swaps'] = {'trials': 10, 'canonical_K_equal': sw}
    out['row_scalings'] = {'trials': 30, 'canonical_K_equal': sc}
    # 2) column sign flips: exact symmetry (canonical K changes, metrics equal)
    sign_ok = 0; sign_bad = 0
    for j in range(15):
        K2 = BASE_K.copy(); K2[:, j] = (-K2[:, j]) % 7
        rec = ev.eval_full(K2)
        if rec is not None and rec['hit_bad'] == 0 and rec['D'] == 563 and abs(rec['R_phi'] - BASE_RPHI_TRIE) < 1e-12:
            sign_ok += 1
        else:
            sign_bad += 1
    out['column_sign_flips'] = {'trials': 15, 'invariant': sign_ok, 'anomalies': sign_bad}
    # 3) order probes: adjacent swaps, all single swaps, insertions, random perms
    order_probe = {}
    def eval_perm(p):
        K2 = BASE_K[:, p]
        rec = L.evaluate(K2, use_cache=False)
        return None if rec is None else rec['R_phi']
    rp_base = eval_perm(list(range(15)))
    vals = {}
    adj = []
    for i in range(14):
        p = list(range(15)); p[i], p[i+1] = p[i+1], p[i]
        adj.append((i, eval_perm(p)))
    vals['adjacent_swaps'] = adj
    swaps = []
    for i in range(15):
        for j in range(i+1, 15):
            p = list(range(15)); p[i], p[j] = p[j], p[i]
            swaps.append((eval_perm(p), i, j))
    swaps.sort()
    vals['single_swaps_best5'] = swaps[:5]; vals['single_swaps_worst3'] = swaps[-3:]
    vals['single_swaps_n_better_than_identity'] = sum(1 for v, i, j in swaps if v < rp_base - 1e-11)
    ins = []
    for i in range(15):
        for j in range(15):
            if i == j: continue
            p = list(range(15)); x = p.pop(i); p.insert(j, x)
            ins.append((eval_perm(p), i, j))
    ins.sort()
    vals['single_insertions_best5'] = ins[:5]; vals['single_insertions_worst3'] = ins[-3:]
    vals['single_insertions_n_better_than_identity'] = sum(1 for v, i, j in ins if v < rp_base - 1e-11)
    rnd = []
    for _ in range(100):
        p = list(range(15)); rng.shuffle(p); rnd.append(eval_perm(p))
    vals['random100_min'] = min(rnd); vals['random100_max'] = max(rnd)
    vals['random100_mean'] = sum(rnd) / len(rnd)
    vals['identity_R_phi'] = rp_base
    out['order_probes'] = vals

    # 4) exhaustive single-entry edits (5*15*6=450)
    def scan(cands, name):
        res = []
        rankfail = hitfail = 0
        for tag, K2 in cands:
            rec, status = evaluate_candidate(ev, K2, res, tag)
            if status == 'rankfail': rankfail += 1
            elif status == 'hitfail': hitfail += 1
        res = [(t, r) for t, r in res]
        best = min((r for t, r in res), key=lambda r: r['R_phi']) if res else None
        n_tie = sum(1 for t, r in res if abs(r['R_phi'] - BASE_RPHI_TRIE) <= 1e-11)
        n_imp = sum(1 for t, r in res if r['R_phi'] < BASE_RPHI_TRIE - 1e-11)
        tag_best = min(res, key=lambda tr: tr[1]['R_phi'])[0] if res else None
        return {'name': name, 'candidates': len(cands), 'feasible_evals': len(res),
                'rankfail': rankfail, 'hitfail': hitfail, 'n_improve': n_imp, 'n_tie': n_tie,
                'best_R_phi': best['R_phi'] if best else None, 'best_D': best['D'] if best else None,
                'best_tag': tag_best, 'best': compact(best) if best else None}

    cands = []
    for i in range(5):
        for j in range(15):
            for d in range(1, 7):
                K2 = BASE_K.copy(); K2[i, j] = (K2[i, j] + d) % 7
                cands.append(((i, j, d), K2))
    out['single_entry_edits'] = scan(cands, 'single_entry_edits')
    print('single_entry_edits', {k: v for k, v in out['single_entry_edits'].items() if k != 'best'}, flush=True)

    # 5) exhaustive single-column shears v = K_j + a*K_k
    cands = []; infeasible = 0; rankfail = 0; hitfail = 0; res = []
    for j in range(15):
        B = bad_ignoring_column(BASE_K, j)
        for k in range(15):
            if k == j: continue
            for a in range(1, 7):
                v = (BASE_K[:, j] + a * BASE_K[:, k]) % 7
                d = (B @ v) % 7
                if len(B) and not np.all((d == 3) | (d == 4)):
                    infeasible += 1; continue
                K2 = BASE_K.copy(); K2[:, j] = v
                rr = L.rref_mod7(K2)
                if rr is None: rankfail += 1; continue
                R = rr[0]
                if L.hitting_bad(R) != 0: hitfail += 1; continue
                key = R.astype(np.uint8).tobytes()
                rec = ev.cache.get(key)
                if rec is None:
                    D, wt = L.buildD15(R); st = L.stats_from_D(D, wt)
                    rec = compact({'K': R, 'pivots': rr[1], 'rank': 5, 'hit_bad': 0, **st})
                    ev.cache[key] = rec
                res.append(((j, k, a), rec))
    best = min((r for t, r in res), key=lambda r: r['R_phi']) if res else None
    out['shears'] = {'candidates': 1260, 'infeasible_by_B': infeasible, 'rankfail': rankfail,
                     'hitfail': hitfail, 'feasible_evals': len(res),
                     'n_improve': sum(1 for t, r in res if r['R_phi'] < BASE_RPHI_TRIE - 1e-11),
                     'n_tie': sum(1 for t, r in res if abs(r['R_phi'] - BASE_RPHI_TRIE) <= 1e-11),
                     'best_R_phi': best['R_phi'] if best else None,
                     'best_D': best['D'] if best else None,
                     'best_tag': min(res, key=lambda tr: tr[1]['R_phi'])[0] if res else None,
                     'best': compact(best) if best else None}
    print('shears', {k: v for k, v in out['shears'].items() if k != 'best'}, flush=True)

    # 6) row replacements K_i -> a e_j; 7) sparse row additions K_i += a e_j
    for name, add in (('row_replacements', False), ('sparse_row_additions', True)):
        res = []; rankfail = hitfail = 0
        for i in range(5):
            for j in range(15):
                for a in range(1, 7):
                    K2 = BASE_K.copy()
                    if add:
                        K2[i, j] = (K2[i, j] + a) % 7
                    else:
                        K2[i] = 0; K2[i, j] = a
                    rr = L.rref_mod7(K2)
                    if rr is None: rankfail += 1; continue
                    R = rr[0]
                    if L.hitting_bad(R) != 0: hitfail += 1; continue
                    key = R.astype(np.uint8).tobytes()
                    rec = ev.cache.get(key)
                    if rec is None:
                        D, wt = L.buildD15(R); st = L.stats_from_D(D, wt)
                        rec = compact({'K': R, 'pivots': rr[1], 'rank': 5, 'hit_bad': 0, **st})
                        ev.cache[key] = rec
                    res.append(((i, j, a), rec))
        best = min((r for t, r in res), key=lambda r: r['R_phi']) if res else None
        out[name] = {'candidates': 450, 'rankfail': rankfail, 'hitfail': hitfail,
                     'feasible_evals': len(res),
                     'n_improve': sum(1 for t, r in res if r['R_phi'] < BASE_RPHI_TRIE - 1e-11),
                     'n_tie': sum(1 for t, r in res if abs(r['R_phi'] - BASE_RPHI_TRIE) <= 1e-11),
                     'best_R_phi': best['R_phi'] if best else None,
                     'best_D': best['D'] if best else None,
                     'best_tag': min(res, key=lambda tr: tr[1]['R_phi'])[0] if res else None,
                     'best': compact(best) if best else None}
        print(name, {k: v for k, v in out[name].items() if k != 'best'}, flush=True)

    # best overall across all probes
    allbest = []
    for name in ('single_entry_edits', 'shears', 'row_replacements', 'sparse_row_additions'):
        if out[name]['best'] is not None:
            allbest.append((out[name]['best']['R_phi'], name, out[name]['best']))
    allbest.sort(key=lambda x: x[0])
    out['best_overall'] = {'probe': allbest[0][1], 'record': allbest[0][2]} if allbest else None
    out['any_strict_improvement'] = bool(allbest and allbest[0][0] < BASE_RPHI_TRIE - 1e-11)
    out['elapsed'] = time.time() - t0; out['complete'] = True
    with open(os.path.join(OUT, '06_tools.json'), 'w') as f:
        json.dump(out, f)
    print('TOOLS DONE any_strict_improvement', out['any_strict_improvement'],
          'best', allbest[0][0] if allbest else None, 'elapsed %.1f' % out['elapsed'], flush=True)


if __name__ == '__main__':
    main()
