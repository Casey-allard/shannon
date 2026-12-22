#!/usr/bin/env python3
"""Phase85 w2: beam/population evolution + ILS on n15 n15 K15 D563 baseline.

Modes:
  beam : (mu+lambda) population evolution over code+order: column-wise and
         row-subset crossover + re-RREF, exact feasible column replacement,
         single/multi-entry edits, column shears, sparse row adds, random-gauge
         edits, order mutations with greedy order polish.
  ils  : iterated local search: multi-column feasible kicks + order jumps,
         exact full greedy order descent (all swaps+insertions), sampled exact
         single-column descent, multi-start from local-min archive.
Fresh seeds 8503xx. Accepts only rank5, hitting bad0/16806.
"""
import os, sys, json, math, time, random, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n15_lib as L
from search_lib import (Ev15, compact, bad_ignoring_column, feasible_vectors,
                        BASE_RPHI_TRIE, poll_peer_better)
from base_data import K15

N = 15


def save(obj, path):
    tmp = path + '.tmp.' + str(os.getpid())
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def rand_inv(rng):
    while True:
        G = np.array([[rng.randrange(7) for _ in range(5)] for _ in range(5)], dtype=np.int64)
        if L.rref_mod7(G) is not None:
            return G


def order_rand_move(q, rng):
    q = list(q); u = rng.random()
    if u < 0.4:
        i, j = rng.sample(range(N), 2); q[i], q[j] = q[j], q[i]
    elif u < 0.8:
        i, j = rng.sample(range(N), 2); x = q.pop(i); q.insert(j, x)
    elif u < 0.92:
        i, j = sorted(rng.sample(range(N), 2)); q[i:j+1] = q[i:j+1][::-1]
    else:
        i = rng.randrange(0, N - 3); l1 = rng.randrange(1, 4); l2 = rng.randrange(1, 4)
        if i + l1 + l2 <= N:
            seg = q[i:i+l1+l2]; q[i:i+l1+l2] = seg[l1:] + seg[:l1]
    assert len(q) == N and sorted(q) == list(range(N))
    return q


def order_descent_small(D, wt, p, rng, swaps=25, ins=25):
    p = list(p); cur = float(L.stats_from_D(D[:, p], wt)['R_phi']); ev = 0
    for _ in range(swaps):
        i, j = rng.sample(range(N), 2); q = list(p); q[i], q[j] = q[j], q[i]
        v = float(L.stats_from_D(D[:, q], wt)['R_phi']); ev += 1
        if v < cur - 1e-13: p = q; cur = v
    for _ in range(ins):
        i, j = rng.sample(range(N), 2); q = list(p); x = q.pop(i); q.insert(j, x)
        v = float(L.stats_from_D(D[:, q], wt)['R_phi']); ev += 1
        if v < cur - 1e-13: p = q; cur = v
    return p, cur, ev


def order_descent_full(D, wt, p):
    p = list(p); cur = float(L.stats_from_D(D[:, p], wt)['R_phi']); ev = 0
    improved = True
    moves = [(0, i, j) for i in range(N) for j in range(i + 1, N)] + \
            [(1, i, j) for i in range(N) for j in range(N) if i != j]
    while improved:
        improved = False; best = cur; bp = None
        for typ, i, j in moves:
            q = list(p)
            if typ == 0: q[i], q[j] = q[j], q[i]
            else: x = q.pop(i); q.insert(j, x)
            v = float(L.stats_from_D(D[:, q], wt)['R_phi']); ev += 1
            if v < best - 1e-13: best = v; bp = q
        if bp is not None:
            p = bp; cur = best; improved = True
    return p, cur, ev


def load_start(ev, threshold):
    rec = ev.eval_full(np.array(K15, dtype=np.int64))
    src = 'pinned_K15'
    p = os.path.join(OUT, '02_sweep_best.json')
    if os.path.exists(p):
        try:
            with open(p) as f: r = json.load(f)
            if r.get('R_phi', 1) < threshold - 1e-10:
                r2 = ev.eval_full(np.array(r['K'], dtype=np.int64) % 7)
                if r2 is not None and r2['R_phi'] < threshold - 1e-10:
                    rec = r2; src = 'own_sweep_best'
        except Exception:
            pass
    pb = poll_peer_better(rec['R_phi'], deadline=1.5)
    if pb is not None:
        rec = pb; src = 'peer_best'
    return rec, src


def mode_beam(args):
    rng = random.Random(args.seed); ev = Ev15(); t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    rec0, src = load_start(ev, BASE_RPHI_TRIE)
    best = compact(rec0); best_rphi = float(rec0['R_phi'])
    best['order'] = list(range(N)); best['source'] = src; best['tag'] = 'beam'
    bestfile = os.path.join(OUT, '05_beam_best.json')
    queuefile = os.path.join(OUT, '03_queue.jsonl')

    def make_member(K, p):
        R = np.array(K, dtype=np.int64) % 7
        rr = L.rref_mod7(R)
        if rr is None: return None
        R = rr[0]
        if L.hitting_bad(R) != 0: return None
        D, wt = L.buildD15(R)
        st = L.stats_from_D(D[:, p], wt)
        return {'K': R, 'p': list(p), 'D': D, 'wt': wt, 'rphi': float(st['R_phi']),
                'stats': {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')},
                'Fcache': {}}
    base_m = make_member(np.array(rec0['K'], dtype=np.int64), list(range(N)))
    pop = [base_m]
    sp = os.path.join(OUT, '02_sweep_n15.json')
    if os.path.exists(sp):
        try:
            with open(sp) as f: sw = json.load(f)
            added = 0
            for r in sw.get('top', []):
                if r['R_phi'] < BASE_RPHI_TRIE - 1e-10: continue
                m = make_member(np.array(r['K'], dtype=np.int64), list(range(N)))
                if m is not None and all(not np.array_equal(m['K'], q['K']) or m['p'] != q['p'] for q in pop):
                    pop.append(m); added += 1
                if added >= 7: break
        except Exception:
            pass
    pop.sort(key=lambda m: m['rphi']); pop = pop[:12]
    print(f'BEAM seed={args.seed} src={src} start={best_rphi:.15f} pop={len(pop)}', flush=True)
    counts = {k: 0 for k in ('props', 'mut_col', 'mut_edit', 'mut_shear', 'mut_row', 'mut_gauge',
                             'cross_col', 'cross_row', 'order_mut', 'order_acc', 'new_best',
                             'hitfail', 'rankfail', 'struct_acc', 'evals')}
    last_save = time.time(); last_poll = time.time(); gen = 0

    def feas_of(m, j):
        if j not in m['Fcache']:
            fv, _ = feasible_vectors(m['K'], j, quotient=True)
            m['Fcache'][j] = fv
        return m['Fcache'][j]

    while time.time() - t0 < args.seconds:
        gen += 1
        pa = min(rng.sample(pop, min(len(pop), 3)), key=lambda m: m['rphi'])
        u = rng.random(); cand = None; action = None
        if u < 0.18 and len(pop) >= 2:
            pb = rng.choice(pop)
            if rng.random() < 0.55:
                K2 = np.empty((5, N), dtype=np.int64)
                for j in range(N):
                    K2[:, j] = pa['K'][:, j] if rng.random() < 0.5 else pb['K'][:, j]
                rr = L.rref_mod7(K2)
                if rr is None: counts['rankfail'] += 1; continue
                R = rr[0]
                if L.hitting_bad(R) != 0: counts['hitfail'] += 1; continue
                D2, wt2 = L.buildD15(R)
                st = L.stats_from_D(D2[:, pa['p']], wt2); counts['cross_col'] += 1; counts['evals'] += 1
                cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2, 'rphi': float(st['R_phi']),
                        'stats': {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')},
                        'Fcache': {}, 'action': 'cross_col'}
            else:
                rows = list(pa['K']) + list(pb['K'])
                picks = rng.sample(range(10), 5)
                K2 = np.array([rows[i] for i in picks], dtype=np.int64)
                rr = L.rref_mod7(K2)
                if rr is None: counts['rankfail'] += 1; continue
                R = rr[0]
                if L.hitting_bad(R) != 0: counts['hitfail'] += 1; continue
                D2, wt2 = L.buildD15(R)
                st = L.stats_from_D(D2[:, pa['p']], wt2); counts['cross_row'] += 1; counts['evals'] += 1
                cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2, 'rphi': float(st['R_phi']),
                        'stats': {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')},
                        'Fcache': {}, 'action': 'cross_row'}
        elif u < 0.50:
            counts['mut_col'] += 1
            j = rng.randrange(N); fv = feas_of(pa, j)
            if len(fv) == 0: continue
            v = fv[rng.randrange(len(fv))]
            K2 = pa['K'].copy(); K2[:, j] = v
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            R = rr[0]
            if L.hitting_bad(R) != 0: counts['hitfail'] += 1; continue
            D2, wt2 = L.buildD15(R)
            st = L.stats_from_D(D2[:, pa['p']], wt2); counts['evals'] += 1
            cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2, 'rphi': float(st['R_phi']),
                    'stats': {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')},
                    'Fcache': {}, 'action': 'mut_col'}
        elif u < 0.72:
            counts['mut_edit'] += 1
            K2 = pa['K'].copy(); nedit = 1 if rng.random() < 0.6 else rng.choice([2, 2, 3, 4])
            for _ in range(nedit):
                i = rng.randrange(5); j = rng.randrange(N); d = rng.randrange(1, 7)
                K2[i, j] = (K2[i, j] + d) % 7
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            R = rr[0]
            if L.hitting_bad(R) != 0: counts['hitfail'] += 1; continue
            D2, wt2 = L.buildD15(R)
            st = L.stats_from_D(D2[:, pa['p']], wt2); counts['evals'] += 1
            cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2, 'rphi': float(st['R_phi']),
                    'stats': {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')},
                    'Fcache': {}, 'action': 'mut_edit'}
        elif u < 0.80:
            counts['mut_shear'] += 1
            j, k = rng.sample(range(N), 2); a = rng.randrange(1, 7)
            v = (pa['K'][:, j] + a * pa['K'][:, k]) % 7
            K2 = pa['K'].copy(); K2[:, j] = v
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            R = rr[0]
            if L.hitting_bad(R) != 0: counts['hitfail'] += 1; continue
            D2, wt2 = L.buildD15(R)
            st = L.stats_from_D(D2[:, pa['p']], wt2); counts['evals'] += 1
            cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2, 'rphi': float(st['R_phi']),
                    'stats': {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')},
                    'Fcache': {}, 'action': 'mut_shear'}
        elif u < 0.87:
            counts['mut_row'] += 1
            i = rng.randrange(5); j = rng.randrange(N); a = rng.randrange(1, 7)
            K2 = pa['K'].copy()
            if rng.random() < 0.5: K2[i, j] = (K2[i, j] + a) % 7
            else: K2[i] = 0; K2[i, j] = a
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            R = rr[0]
            if L.hitting_bad(R) != 0: counts['hitfail'] += 1; continue
            D2, wt2 = L.buildD15(R)
            st = L.stats_from_D(D2[:, pa['p']], wt2); counts['evals'] += 1
            cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2, 'rphi': float(st['R_phi']),
                    'stats': {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')},
                    'Fcache': {}, 'action': 'mut_row'}
        elif u < 0.94:
            counts['mut_gauge'] += 1
            G = rand_inv(rng); M = (G @ pa['K']) % 7
            for _ in range(rng.choice([1, 1, 2, 3])):
                i = rng.randrange(5); j = rng.randrange(N); d = rng.randrange(1, 7)
                M[i, j] = (M[i, j] + d) % 7
            rr = L.rref_mod7(M)
            if rr is None: counts['rankfail'] += 1; continue
            R = rr[0]
            if L.hitting_bad(R) != 0: counts['hitfail'] += 1; continue
            D2, wt2 = L.buildD15(R)
            st = L.stats_from_D(D2[:, pa['p']], wt2); counts['evals'] += 1
            cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2, 'rphi': float(st['R_phi']),
                    'stats': {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')},
                    'Fcache': {}, 'action': 'mut_gauge'}
        else:
            counts['order_mut'] += 1
            q = order_rand_move(pa['p'], rng)
            st = L.stats_from_D(pa['D'][:, q], pa['wt']); counts['evals'] += 1
            cand = {'K': pa['K'].copy(), 'p': q, 'D': pa['D'], 'wt': pa['wt'],
                    'rphi': float(st['R_phi']),
                    'stats': {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')},
                    'Fcache': {}, 'action': 'order_mut'}
        if cand is None: continue
        if cand['rphi'] < best_rphi + 0.03 and rng.random() < 0.30:
            p2, r2, nev = order_descent_small(cand['D'], cand['wt'], cand['p'], rng, 10, 10)
            counts['evals'] += nev
            if r2 < cand['rphi'] - 1e-13:
                cand['p'] = p2; cand['rphi'] = r2
                st = L.stats_from_D(cand['D'][:, p2], cand['wt'])
                cand['stats'] = {k: float(st[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D')}
                counts['order_acc'] += 1
        worst = max(pop, key=lambda m: m['rphi'])
        if len(pop) < 12 or cand['rphi'] < worst['rphi'] - 1e-13:
            pop.append({'K': cand['K'], 'p': cand['p'], 'D': cand['D'], 'wt': cand['wt'],
                        'rphi': cand['rphi'], 'stats': cand['stats'], 'Fcache': {}})
            pop.sort(key=lambda m: m['rphi']); pop = pop[:12]
            counts['struct_acc'] += 1
        if cand['rphi'] < best_rphi - 1e-10:
            rec = ev.eval_full(cand['K'][:, cand['p']])
            if rec is not None and rec['R_phi'] < best_rphi - 1e-10:
                best_rphi = float(rec['R_phi']); best = compact(rec)
                best['order'] = list(range(N)); best['via_order'] = list(cand['p'])
                best['tag'] = 'beam'; best['source'] = cand.get('action', 'beam')
                counts['new_best'] += 1
                save(best, bestfile)
                with open(queuefile, 'a') as f: f.write(json.dumps(best) + '\n')
                print(f'*** BEAM NEW BEST rphi={best_rphi:.15f} D={best["D"]} act={best["source"]} gen={gen}', flush=True)
        if time.time() - last_poll > 20:
            last_poll = time.time()
            pb = poll_peer_better(best_rphi, deadline=1.5)
            if pb is not None:
                best_rphi = float(pb['R_phi']); best = compact(pb)
                best['tag'] = 'beam'; best['source'] = 'peer'; best['order'] = list(range(N))
                save(best, bestfile)
                m = make_member(np.array(pb['K'], dtype=np.int64), list(range(N)))
                if m is not None:
                    pop.append(m); pop.sort(key=lambda x: x['rphi']); pop = pop[:12]
        if time.time() - last_save > 5:
            last_save = time.time()
            save({'mode': 'beam', 'seed': args.seed, 'best_rphi': best_rphi, 'best': best,
                  'counts': counts, 'gen': gen, 'pop_rphis': [m['rphi'] for m in pop],
                  'elapsed': time.time() - t0, 'complete': False},
                 os.path.join(OUT, '05_beam_state.json'))
            print(f'BEAM gen={gen} el={time.time()-t0:.1f} best={best_rphi:.12f} popbest={pop[0]["rphi"]:.9f} counts={counts}', flush=True)
    save({'mode': 'beam', 'seed': args.seed, 'best_rphi': best_rphi, 'best': best,
          'counts': counts, 'gen': gen, 'pop_rphis': [m['rphi'] for m in pop],
          'elapsed': time.time() - t0, 'complete': True}, os.path.join(OUT, '05_beam_state.json'))
    print(f'BEAM DONE best={best_rphi:.15f} D={best["D"]} counts={counts} el={time.time()-t0:.1f}', flush=True)


def mode_ils(args):
    rng = random.Random(args.seed); ev = Ev15(); t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    rec0, src = load_start(ev, BASE_RPHI_TRIE)
    best = compact(rec0); best_rphi = float(rec0['R_phi'])
    best['order'] = list(range(N)); best['source'] = src; best['tag'] = 'ils'
    bestfile = os.path.join(OUT, '05_ils_best.json')
    queuefile = os.path.join(OUT, '03_queue.jsonl')
    baseK = np.array(rec0['K'], dtype=np.int64)
    print(f'ILS seed={args.seed} src={src} base={best_rphi:.15f}', flush=True)
    counts = {k: 0 for k in ('epochs', 'kicks', 'kick_accept', 'order_desc', 'struct_samples',
                             'struct_impr', 'new_best', 'evals', 'order_evals_full')}
    local_mins = [(best_rphi, baseK.copy(), list(range(N)))]
    last_save = time.time(); last_poll = time.time()

    def feasible_now(K, j, cache):
        key = (j, K.astype(np.uint8).tobytes())
        if key not in cache:
            fv, _ = feasible_vectors(K, j, quotient=True)
            cache[key] = fv
        return cache[key]

    while time.time() - t0 < args.seconds:
        if rng.random() < 0.55:
            seedr, seedK, seedp = best_rphi, baseK.copy(), list(range(N))
        else:
            seedr, seedK, seedp = rng.choice(local_mins[:min(len(local_mins), 12)])
            seedK = seedK.copy(); seedp = list(seedp)
        K = seedK.copy(); p = list(seedp); ok = True
        nk = rng.choice([1, 2, 2, 3, 3, 4])
        counts['kicks'] += 1
        for _ in range(nk):
            j = rng.randrange(N)
            # exact feasible set for current K (K is RREF after each step)
            fv, _ = feasible_vectors(K, j, quotient=True)
            if len(fv) == 0: ok = False; break
            v = fv[rng.randrange(len(fv))]
            K[:, j] = v
            rr = L.rref_mod7(K)
            if rr is None: ok = False; break
            K = rr[0]
        if not ok: continue
        # extra entry edits rejected unless hitting
        if rng.random() < 0.25:
            K2 = K.copy()
            for _ in range(rng.choice([1, 2])):
                i = rng.randrange(5); j = rng.randrange(N); d = rng.randrange(1, 7)
                K2[i, j] = (K2[i, j] + d) % 7
            rr = L.rref_mod7(K2)
            if rr is not None and L.hitting_bad(rr[0]) == 0:
                K = rr[0]
        for _ in range(rng.choice([0, 1, 2, 3])):
            p = order_rand_move(p, rng)
        D, wt = L.buildD15(K)
        cur = float(L.stats_from_D(D[:, p], wt)['R_phi'])
        p, cur, nev = order_descent_full(D, wt, p)
        counts['evals'] += nev; counts['order_evals_full'] += nev; counts['order_desc'] += 1
        counts['kick_accept'] += 1
        Bc = {}
        for it in range(2):
            if time.time() - t0 > args.seconds: break
            bestc = cur; bestmove = None
            for _ in range(args.struct_samples):
                j = rng.randrange(N)
                fv = feasible_now(K, j, Bc)
                if len(fv) == 0: continue
                v = fv[rng.randrange(len(fv))]
                K2 = K.copy(); K2[:, j] = v
                rr = L.rref_mod7(K2)
                if rr is None: continue
                R = rr[0]
                if L.hitting_bad(R) != 0: continue
                D2, wt2 = L.buildD15(R)
                v2 = float(L.stats_from_D(D2[:, p], wt2)['R_phi'])
                counts['evals'] += 1; counts['struct_samples'] += 1
                if v2 < bestc - 1e-13:
                    bestc = v2; bestmove = (R, D2, wt2)
            if bestmove is None: break
            K, D, wt = bestmove; cur = bestc; counts['struct_impr'] += 1; Bc = {}
            p, cur, nev = order_descent_full(D, wt, p)
            counts['evals'] += nev; counts['order_evals_full'] += nev
        counts['epochs'] += 1
        local_mins.append((cur, K.copy(), list(p)))
        local_mins.sort(key=lambda x: x[0]); local_mins = local_mins[:40]
        if cur < best_rphi - 1e-10:
            rec = ev.eval_full(K[:, p])
            if rec is not None and rec['R_phi'] < best_rphi - 1e-10:
                best_rphi = float(rec['R_phi']); best = compact(rec)
                best['order'] = list(range(N)); best['via_order'] = list(p)
                best['tag'] = 'ils'; best['source'] = 'ils'
                counts['new_best'] += 1
                save(best, bestfile)
                with open(queuefile, 'a') as f: f.write(json.dumps(best) + '\n')
                print(f'*** ILS NEW BEST rphi={best_rphi:.15f} D={best["D"]} epoch={counts["epochs"]}', flush=True)
        if time.time() - last_poll > 20:
            last_poll = time.time()
            pb = poll_peer_better(best_rphi, deadline=1.5)
            if pb is not None:
                best_rphi = float(pb['R_phi']); best = compact(pb)
                best['tag'] = 'ils'; best['source'] = 'peer'; best['order'] = list(range(N))
                save(best, bestfile)
                local_mins.append((best_rphi, np.array(pb['K'], dtype=np.int64), list(range(N))))
        if time.time() - last_save > 5:
            last_save = time.time()
            save({'mode': 'ils', 'seed': args.seed, 'best_rphi': best_rphi, 'best': best,
                  'counts': counts,
                  'local_mins_top': [(float(r), list(p)) for r, Kp, p in local_mins[:10]],
                  'elapsed': time.time() - t0, 'complete': False},
                 os.path.join(OUT, '05_ils_state.json'))
            print(f'ILS ep={counts["epochs"]} el={time.time()-t0:.1f} best={best_rphi:.12f} topmins={[round(x[0],9) for x in local_mins[:4]]} counts={counts}', flush=True)
    save({'mode': 'ils', 'seed': args.seed, 'best_rphi': best_rphi, 'best': best, 'counts': counts,
          'local_mins_top': [(float(r), list(p)) for r, Kp, p in local_mins[:10]],
          'elapsed': time.time() - t0, 'complete': True}, os.path.join(OUT, '05_ils_state.json'))
    print(f'ILS DONE best={best_rphi:.15f} D={best["D"]} counts={counts} el={time.time()-t0:.1f}', flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', type=str, choices=('beam', 'ils'), default='beam')
    ap.add_argument('--seconds', type=float, default=420.0)
    ap.add_argument('--seed', type=int, default=850311)
    ap.add_argument('--struct_samples', type=int, default=60)
    args = ap.parse_args()
    if args.mode == 'beam':
        mode_beam(args)
    else:
        mode_ils(args)


if __name__ == '__main__':
    main()
