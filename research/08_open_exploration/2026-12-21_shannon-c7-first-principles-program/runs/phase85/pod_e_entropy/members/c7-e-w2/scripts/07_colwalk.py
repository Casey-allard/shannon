#!/usr/bin/env python3
"""Phase85 w2: basin-hopping exhaustive single-column descent on n15 K15.

At each local minimum, enumerate the EXACT feasible nonzero single-column
replacements for every column (sign-quotient, exhaustive over 16807 v), exact
evaluate all rank5 hitting neighbours, move to best improving one if any; at a
strict local minimum record it and kick by sequential feasible column
replacements + optional random order shuffle. Also exhaustive order polish
when a structural move is accepted. Fresh seed 8504xx.
"""
import os, sys, json, time, random, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n15_lib as L
from search_lib import (Ev15, compact, feasible_vectors, BASE_RPHI_TRIE,
                        poll_peer_better)
from base_data import K15

N = 15


def save(obj, path):
    tmp = path + '.tmp.' + str(os.getpid())
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds', type=float, default=420.0)
    ap.add_argument('--seed', type=int, default=850401)
    ap.add_argument('--kick_cols', type=int, default=3)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    ev = Ev15()
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    K = np.array(K15, dtype=np.int64)
    D, wt = L.buildD15(K)
    cur = float(L.stats_from_D(D, wt)['R_phi'])
    best_rphi = cur
    best = ev.eval_full(K)
    best['order'] = list(range(N)); best['source'] = 'pinned_K15'
    counts = {'epochs': 0, 'full_scans': 0, 'neighbors_eval': 0, 'improving_moves': 0,
              'local_minima': 0, 'kicks': 0, 'new_best': 0, 'rankfail': 0, 'rank5_kept': 0}
    local_mins = [(cur, K.copy())]
    last_save = 0.0; last_poll = time.time()
    statefile = os.path.join(OUT, '07_colwalk_state.json')
    bestfile = os.path.join(OUT, '07_colwalk_best.json')
    queuefile = os.path.join(OUT, '03_queue.jsonl')
    print(f'COLWALK seed={args.seed} start={cur:.15f} D={len(D)}', flush=True)
    while time.time() - t0 < args.seconds:
        counts['epochs'] += 1
        # exhaustive single-column descent at current K
        while True:
            if time.time() - t0 > args.seconds:
                break
            bestc = cur; bestmove = None; scanned = 0
            for j in rng.sample(range(N), N):
                fv, bs = feasible_vectors(K, j, quotient=True)
                for ii in range(len(fv)):
                    v = fv[ii]
                    K2 = K.copy(); K2[:, j] = v
                    rr = L.rref_mod7(K2)
                    if rr is None:
                        counts['rankfail'] += 1; continue
                    R = rr[0]
                    if L.hitting_bad(R) != 0:
                        # should not happen for feasible v; guard
                        continue
                    D2, wt2 = L.buildD15(R)
                    r2 = float(L.stats_from_D(D2, wt2)['R_phi'])
                    counts['neighbors_eval'] += 1; scanned += 1
                    if r2 < bestc - 1e-12:
                        bestc = r2; bestmove = (R, D2, wt2)
                if time.time() - t0 > args.seconds:
                    break
            counts['full_scans'] += 1
            print(f'COLWALK ep={counts["epochs"]} scan={counts["full_scans"]} cur={cur:.12f} bestc={bestc:.12f} scanned={scanned} el={time.time()-t0:.1f}', flush=True)
            if bestmove is None:
                counts['local_minima'] += 1
                break
            K, D, wt = bestmove
            cur = bestc
            counts['improving_moves'] += 1
            local_mins.append((cur, K.copy()))
            local_mins.sort(key=lambda x: x[0]); local_mins = local_mins[:30]
            if cur < best_rphi - 1e-10:
                rec = ev.eval_full(K)
                if rec is not None and rec['R_phi'] < best_rphi - 1e-10:
                    best_rphi = float(rec['R_phi']); best = compact(rec)
                    best['order'] = list(range(N)); best['tag'] = 'colwalk'; best['source'] = 'colwalk_improve'
                    counts['new_best'] += 1
                    save(best, bestfile)
                    with open(queuefile, 'a') as f: f.write(json.dumps(best) + '\n')
                    print(f'*** COLWALK NEW BEST rphi={best_rphi:.15f} D={best["D"]}', flush=True)
            now = time.time()
            save({'role': 'colwalk', 'seed': args.seed, 'best_rphi': best_rphi, 'best': best,
                  'cur': cur, 'D': int(len(D)), 'counts': counts, 'elapsed': now - t0,
                  'local_mins_top': [float(r) for r, Kp in local_mins[:10]], 'complete': False}, statefile)
            if now - t0 > args.seconds:
                break
        if time.time() - t0 > args.seconds:
            break
        # kick: sequential feasible column replacements (+ order shuffle) from a local min
        if rng.random() < 0.3 and len(local_mins) > 1:
            sr, K = rng.choice(local_mins[:min(len(local_mins), 8)])
            K = K.copy()
        else:
            sr, K = rng.choice(local_mins[:min(len(local_mins), 8)])
            K = K.copy()
        for _ in range(rng.choice([args.kick_cols, args.kick_cols, args.kick_cols + 1])):
            j = rng.randrange(N)
            fv, _ = feasible_vectors(K, j, quotient=True)
            if len(fv) == 0: break
            K[:, j] = fv[rng.randrange(len(fv))]
            rr = L.rref_mod7(K)
            if rr is None: break
            K = rr[0]
        if rng.random() < 0.4:
            q = list(range(N)); rng.shuffle(q)
            K = K[:, q]
            rr = L.rref_mod7(K)
            K = rr[0]
        # verify valid (kick states must remain rank5 hitting bad0)
        if L.rref_mod7(K) is None or L.hitting_bad(K) != 0:
            K = np.array(K15, dtype=np.int64)
        D, wt = L.buildD15(K)
        cur = float(L.stats_from_D(D, wt)['R_phi'])
        counts['kicks'] += 1
        if time.time() - last_poll > 20:
            last_poll = time.time()
            pb = poll_peer_better(best_rphi, deadline=1.0)
            if pb is not None:
                best_rphi = float(pb['R_phi']); best = compact(pb)
                best['order'] = list(range(N)); best['tag'] = 'colwalk'; best['source'] = 'peer'
                save(best, bestfile)
                K = np.array(pb['K'], dtype=np.int64); D, wt = L.buildD15(K)
                cur = float(L.stats_from_D(D, wt)['R_phi'])
                local_mins.append((cur, K.copy()))
    out = {'role': 'colwalk', 'seed': args.seed, 'best_rphi': best_rphi, 'best': best,
           'cur': cur, 'D': int(len(D)), 'counts': counts, 'elapsed': time.time() - t0,
           'local_mins_top': [(float(r), [[int(x) for x in row] for row in Kp]) for r, Kp in local_mins[:10]],
           'complete': True}
    save(out, statefile)
    print(f'COLWALK DONE best={best_rphi:.15f} D={best["D"]} counts={counts} el={time.time()-t0:.1f}', flush=True)


if __name__ == '__main__':
    main()
