#!/usr/bin/env python3
"""Phase84 w2: beam/evolution, ILS, and shear/row-mixing tools on n18 K18.

Modes:
  beam  : population evolution (feasible column replacement + entry edits +
          column/row crossover + greedy order coupling)
  ils   : iterated local search (multi-column/order kicks + exact greedy order
          descent + sampled feasible column descent)
  tools : row-mixing pure-gauge audit, exhaustive single-column shears
          v=K_j+a*K_k, row replacement/sign/order symmetry probes
Fresh seeds 8403xx.
"""
import os, sys, json, math, time, random, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n18_lib as L
from search_lib import (Ev18, compact, bad_ignoring_column, BASE_RPHI,
                        poll_peer_better, feasible_vectors)
from base_data import K18

def save(obj, path):
    tmp = path + '.tmp.' + str(os.getpid())
    with open(tmp, 'w') as f: json.dump(obj, f)
    os.replace(tmp, path)

def sample_feasible_v(B, rng, max_tries=160):
    if len(B) == 0:
        while True:
            v = np.array([rng.randrange(7) for _ in range(6)], dtype=np.int64)
            if np.any(v): return v
    for _ in range(max_tries):
        v = np.array([rng.randrange(7) for _ in range(6)], dtype=np.int64)
        if not np.any(v): continue
        d = (B @ v) % 7
        if np.all((d == 3) | (d == 4)): return v
    return None

def order_rand_move(q, rng):
    q = list(q)
    u = rng.random()
    if u < 0.4:
        i, j = rng.sample(range(18), 2); q[i], q[j] = q[j], q[i]
    elif u < 0.8:
        i, j = rng.sample(range(18), 2); x = q.pop(i); q.insert(j, x)
    elif u < 0.92:
        i, j = sorted(rng.sample(range(18), 2)); q[i:j+1] = q[i:j+1][::-1]
    else:
        i = rng.randrange(0, 15); l1 = rng.randrange(1, 4); l2 = rng.randrange(1, 4)
        if i + l1 + l2 <= 18:
            seg = q[i:i+l1+l2]; q[i:i+l1+l2] = seg[l1:] + seg[:l1]
    assert len(q) == 18 and sorted(q) == list(range(18))
    return q

def order_descent_small(D, wt, p, rng=None, swaps=25, ins=25):
    """Cheap greedy order polish: sample swap/insertion moves, accept improving."""
    p = list(p); cur = L.stats_from_D(D[:, p], wt)['R_phi']; ev = 0
    for _ in range(swaps):
        i, j = rng.sample(range(18), 2); q = list(p); q[i], q[j] = q[j], q[i]
        v = L.stats_from_D(D[:, q], wt)['R_phi']; ev += 1
        if v < cur - 1e-13: p = q; cur = v
    for _ in range(ins):
        i, j = rng.sample(range(18), 2); q = list(p); x = q.pop(i); q.insert(j, x)
        v = L.stats_from_D(D[:, q], wt)['R_phi']; ev += 1
        if v < cur - 1e-13: p = q; cur = v
    return p, cur, ev

def order_descent_full(D, wt, p):
    p = list(p); cur = L.stats_from_D(D[:, p], wt)['R_phi']; ev = 0
    improved = True
    moves = [(0, i, j) for i in range(18) for j in range(i+1, 18)] + \
            [(1, i, j) for i in range(18) for j in range(18) if i != j]
    while improved:
        improved = False; best = cur; bp = None
        for typ, i, j in moves:
            q = list(p)
            if typ == 0: q[i], q[j] = q[j], q[i]
            else: x = q.pop(i); q.insert(j, x)
            v = L.stats_from_D(D[:, q], wt)['R_phi']; ev += 1
            if v < best - 1e-13: best = v; bp = q
        if bp is not None:
            p = bp; cur = best; improved = True
    return p, cur, ev

def candidate_full(ev, K, p):
    """Exact full validation of code K[:,p] (rank6 + brute hitting + stats)."""
    rec = ev.eval_full(K[:, p])
    if rec is None: return None
    # consistency: stats of permuted D equals record (up to float round)
    return rec

def load_start(ev, threshold):
    rec = ev.eval_full(np.array(K18, dtype=np.int64))
    src = 'pinned_K18'
    p = os.path.join(OUT, '02_sweep_best.json')
    if os.path.exists(p):
        try:
            with open(p) as f: r = json.load(f)
            if r.get('R_phi', 1) < threshold - 1e-11:
                r2 = ev.eval_full(np.array(r['K'], dtype=np.int64) % 7)
                if r2 is not None and r2['R_phi'] < threshold - 1e-11:
                    rec = r2; src = 'own_sweep_best'
        except Exception:
            pass
    pb = poll_peer_better(rec['R_phi'])
    if pb is not None: rec = pb; src = 'peer_best'
    return rec, src

def mode_beam(args):
    rng = random.Random(args.seed); ev = Ev18(); t0 = time.time()
    rec0, src = load_start(ev, BASE_RPHI)
    best = compact(rec0); best_rphi = float(rec0['R_phi']); best['order'] = list(range(18)); best['source'] = src
    # population members: dict K (canonical), p, rphi, D, wt, rec
    def make_member(K, p):
        R = np.array(K, dtype=np.int64) % 7
        rr = L.rref_mod7(R)
        if rr is None: return None
        R = rr[0]
        D, wt = L.buildD(R)
        st = L.stats_from_D(D[:, p], wt)
        return {'K': R, 'p': list(p), 'D': D, 'wt': wt, 'rphi': float(st['R_phi']),
                'stats': {k: float(st[k]) for k in ('R_phi','R2','R_J','R_full','D')}, 'Bcache': {}}
    base_m = make_member(np.array(rec0['K'], dtype=np.int64), list(range(18)))
    pop = [base_m]
    # add top sweep candidates
    sp = os.path.join(OUT, '02_exhaustive_cols.json')
    if os.path.exists(sp):
        try:
            with open(sp) as f: sw = json.load(f)
            added = 0
            for r in sw.get('top', []):
                if r['R_phi'] < BASE_RPHI - 1e-11: continue
                m = make_member(np.array(r['K'], dtype=np.int64), list(range(18)))
                if m is not None and all(not np.array_equal(m['K'], q['K']) or m['p'] != q['p'] for q in pop):
                    pop.append(m); added += 1
                if added >= 7: break
        except Exception:
            pass
    pop.sort(key=lambda m: m['rphi']); pop = pop[:10]
    print(f'BEAM seed={args.seed} src={src} start={best_rphi:.15f} pop={len(pop)}', flush=True)
    counts = {k: 0 for k in ('props','mut_col','mut_edit','cross_col','cross_row','order_acc','new_best','hitfail','rankfail','struct_acc','evals')}
    archive = [m['rphi'] for m in pop]
    last_save = time.time(); last_poll = time.time(); gen = 0
    bestfile = os.path.join(OUT, '05_beam_best.json')
    while time.time() - t0 < args.seconds:
        gen += 1
        # select parent tournament
        pa = min(rng.sample(pop, min(len(pop), 3)), key=lambda m: m['rphi'])
        # choose action
        u = rng.random(); cand = None; action = None
        if u < 0.20 and len(pop) >= 2:
            # crossover
            pb = rng.choice(pop)
            if rng.random() < 0.55:
                # column-wise uniform crossover
                K2 = np.empty((6, 18), dtype=np.int64)
                for j in range(18):
                    K2[:, j] = pa['K'][:, j] if rng.random() < 0.5 else pb['K'][:, j]
                rr = L.rref_mod7(K2)
                if rr is None:
                    counts['rankfail'] += 1; continue
                R = rr[0]
                if L.hitting_bad(R) != 0:
                    counts['hitfail'] += 1; continue
                D2, wt2 = L.buildD(R)
                st = L.stats_from_D(D2[:, pa['p']], wt2)
                counts['cross_col'] += 1; counts['evals'] += 1
                cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2,
                        'rphi': float(st['R_phi']), 'stats': st, 'Bcache': {}, 'action': 'cross_col'}
            else:
                # row-subset crossover: random 6 rows from union of two parent rowspaces
                rows = list(pa['K']) + list(pb['K'])
                picks = rng.sample(range(12), 6)
                K2 = np.array([rows[i] for i in picks], dtype=np.int64)
                rr = L.rref_mod7(K2)
                if rr is None:
                    counts['rankfail'] += 1; continue
                R = rr[0]
                if L.hitting_bad(R) != 0:
                    counts['hitfail'] += 1; continue
                D2, wt2 = L.buildD(R)
                st = L.stats_from_D(D2[:, pa['p']], wt2)
                counts['cross_row'] += 1; counts['evals'] += 1
                cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2,
                        'rphi': float(st['R_phi']), 'stats': st, 'Bcache': {}, 'action': 'cross_row'}
        elif u < 0.72:
            # feasible column replacement mutation
            counts['mut_col'] += 1
            j = rng.randrange(18)
            if j not in pa['Bcache']: pa['Bcache'][j] = bad_ignoring_column(pa['K'], j)
            v = sample_feasible_v(pa['Bcache'][j], rng, max_tries=120 if len(pa['Bcache'][j]) <= 6 else 50)
            if v is None: continue
            K2 = pa['K'].copy(); K2[:, j] = v
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            R = rr[0]; D2, wt2 = L.buildD(R)
            st = L.stats_from_D(D2[:, pa['p']], wt2)
            counts['evals'] += 1
            cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2,
                    'rphi': float(st['R_phi']), 'stats': st, 'Bcache': {}, 'action': 'mut_col'}
        else:
            counts['mut_edit'] += 1
            K2 = pa['K'].copy(); nedit = 1 if rng.random() < 0.72 else rng.choice([2, 2, 3])
            for _ in range(nedit):
                i = rng.randrange(6); j = rng.randrange(18); d = rng.randrange(1, 7)
                K2[i, j] = (K2[i, j] + d) % 7
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            R = rr[0]
            if L.hitting_bad(R) != 0: counts['hitfail'] += 1; continue
            D2, wt2 = L.buildD(R)
            st = L.stats_from_D(D2[:, pa['p']], wt2)
            counts['evals'] += 1
            cand = {'K': R, 'p': list(pa['p']), 'D': D2, 'wt': wt2,
                    'rphi': float(st['R_phi']), 'stats': st, 'Bcache': {}, 'action': 'mut_edit'}
        if cand is None: continue
        # optional greedy order polish (cheap) on candidates near/below current best
        if cand['rphi'] < best_rphi + 0.03 and rng.random() < 0.35:
            p2, r2, nev = order_descent_small(cand['D'], cand['wt'], cand['p'], rng, 12, 12)
            counts['evals'] += nev
            if r2 < cand['rphi'] - 1e-13:
                cand['p'] = p2; cand['rphi'] = r2
                st = L.stats_from_D(cand['D'][:, p2], cand['wt'])
                cand['stats'] = {k: float(st[k]) for k in ('R_phi','R2','R_J','R_full','D')}
                counts['order_acc'] += 1
        # acceptance into (mu+lambda) population
        worst = max(pop, key=lambda m: m['rphi'])
        if len(pop) < 10 or cand['rphi'] < worst['rphi'] - 1e-13:
            pop.append({'K': cand['K'], 'p': cand['p'], 'D': cand['D'], 'wt': cand['wt'],
                        'rphi': cand['rphi'], 'stats': cand['stats'], 'Bcache': {}})
            pop.sort(key=lambda m: m['rphi']); pop = pop[:10]
            counts['struct_acc'] += 1
        archive.append(cand['rphi']); archive = archive[-200:]
        if cand['rphi'] < best_rphi - 1e-12:
            rec = candidate_full(ev, cand['K'], cand['p'])
            if rec is not None and rec['R_phi'] < best_rphi - 1e-12:
                best_rphi = float(rec['R_phi']); best = compact(rec); best['order'] = list(cand['p'])
                best['tag'] = 'beam'; best['source'] = cand.get('action', 'beam')
                counts['new_best'] += 1; save(best, bestfile)
                with open(os.path.join(OUT, '05_queue.jsonl'), 'a') as f: f.write(json.dumps(best) + '\n')
                print(f'*** BEAM NEW BEST rphi={best_rphi:.15f} D={best["D"]} act={best["source"]} gen={gen}', flush=True)
        pb = None
        if time.time() - last_poll > 20:
            last_poll = time.time()
            pb = poll_peer_better(best_rphi)
            if pb is not None:
                best_rphi = float(pb['R_phi']); best = compact(pb); best['tag'] = 'beam'; best['source'] = 'peer'; best['order'] = list(range(18))
                save(best, bestfile)
                m = make_member(np.array(pb['K'], dtype=np.int64), list(range(18)))
                if m is not None:
                    pop.append(m); pop.sort(key=lambda x: x['rphi']); pop = pop[:10]
        if time.time() - last_save > 5:
            last_save = time.time()
            save({'mode': 'beam', 'seed': args.seed, 'best_rphi': best_rphi, 'best': best,
                  'counts': counts, 'gen': gen, 'pop_rphis': [m['rphi'] for m in pop],
                  'elapsed': time.time()-t0, 'complete': False}, os.path.join(OUT, f'05_beam_state.json'))
            print(f'BEAM gen={gen} el={time.time()-t0:.1f} best={best_rphi:.12f} popbest={pop[0]["rphi"]:.9f} counts={counts}', flush=True)
    save({'mode': 'beam', 'seed': args.seed, 'best_rphi': best_rphi, 'best': best,
          'counts': counts, 'gen': gen, 'pop_rphis': [m['rphi'] for m in pop],
          'elapsed': time.time()-t0, 'complete': True}, os.path.join(OUT, '05_beam_state.json'))
    print(f'BEAM DONE best={best_rphi:.15f} D={best["D"]} counts={counts} el={time.time()-t0:.1f}', flush=True)

def mode_ils(args):
    rng = random.Random(args.seed); ev = Ev18(); t0 = time.time()
    rec0, src = load_start(ev, BASE_RPHI)
    best = compact(rec0); best_rphi = float(rec0['R_phi']); best['order'] = list(range(18)); best['source'] = src
    baseK = np.array(rec0['K'], dtype=np.int64)
    # baseline feasible lists per j for kicks (columns with cheap generation)
    feas_base = {}
    for j in range(18):
        if j in (9, 11, 15, 2, 4, 6, 1, 12, 13):
            fv, _ = feasible_vectors(baseK, j)
            # sign-quotient
            fvi = fv.astype(np.int64); nz = fvi != 0
            first = np.argmax(nz, axis=1); firstval = fvi[np.arange(len(fvi)), first]
            feas_base[j] = fv[(firstval >= 1) & (firstval <= 3)]
    print(f'ILS seed={args.seed} src={src} base={best_rphi:.15f} feas_cols={sorted(feas_base.keys())}', flush=True)
    counts = {k: 0 for k in ('epochs','kicks','kick_accept','order_desc','struct_samples','struct_impr','new_best','evals')}
    local_mins = [(best_rphi, baseK.copy(), list(range(18)))]
    last_save = time.time(); last_poll = time.time()
    while time.time() - t0 < args.seconds:
        # pick seed: baseline or archive local min, occasionally random kick from baseline
        if rng.random() < 0.6:
            seedK = baseK.copy(); seedp = list(range(18)); seedr = float(rec0['R_phi'])
        else:
            seedr, seedK, seedp = rng.choice(local_mins[:min(len(local_mins), 15)])
            seedK = seedK.copy(); seedp = list(seedp)
        # kick: 1..4 random feasible column replacements + maybe 1-3 entry edits / order jumps
        K = seedK.copy(); p = list(seedp); ok = True
        nk = rng.choice([1, 2, 2, 3, 3, 4]); counts['kicks'] += 1
        for _ in range(nk):
            j = rng.choice(list(feas_base.keys()))
            v = feas_base[j][rng.randrange(len(feas_base[j]))]
            K[:, j] = v
            rr = L.rref_mod7(K)
            if rr is None: ok = False; break
            K = rr[0]
        if not ok: continue
        # a couple random order moves
        for _ in range(rng.choice([0, 1, 2, 3])):
            p = order_rand_move(p, rng)
        D, wt = L.buildD(K)
        cur = float(L.stats_from_D(D[:, p], wt)['R_phi'])
        # greedy full order descent
        p, cur, nev = order_descent_full(D, wt, p); counts['evals'] += nev; counts['order_desc'] += 1
        # sampled feasible column descent using current state B_j (cache per epoch)
        Bc = {}
        for it in range(3):
            if time.time() - t0 > args.seconds: break
            bestc = cur; bestmove = None
            for _ in range(args.struct_samples):
                j = rng.choice(list(feas_base.keys()))
                if j not in Bc: Bc[j] = bad_ignoring_column(K, j)
                v = sample_feasible_v(Bc[j], rng, max_tries=100 if len(Bc[j]) <= 6 else 40)
                if v is None: continue
                K2 = K.copy(); K2[:, j] = v
                rr = L.rref_mod7(K2)
                if rr is None: continue
                R = rr[0]; D2, wt2 = L.buildD(R)
                v2 = float(L.stats_from_D(D2[:, p], wt2)['R_phi']); counts['evals'] += 1; counts['struct_samples'] += 1
                if v2 < bestc - 1e-13:
                    bestc = v2; bestmove = (R, D2, wt2)
            if bestmove is None: break
            K, D, wt = bestmove; cur = bestc; counts['struct_impr'] += 1; Bc = {}
            # re-polish order after improvement
            p, cur, nev = order_descent_full(D, wt, p); counts['evals'] += nev
        counts['epochs'] += 1
        local_mins.append((cur, K.copy(), list(p)))
        local_mins.sort(key=lambda x: x[0]); local_mins = local_mins[:30]
        if cur < best_rphi - 1e-12:
            rec = candidate_full(ev, K, p)
            if rec is not None and rec['R_phi'] < best_rphi - 1e-12:
                best_rphi = float(rec['R_phi']); best = compact(rec); best['order'] = list(p); best['tag'] = 'ils'; best['source'] = 'ils'
                counts['new_best'] += 1
                save(best, os.path.join(OUT, '05_ils_best.json'))
                with open(os.path.join(OUT, '05_queue.jsonl'), 'a') as f: f.write(json.dumps(best) + '\n')
                print(f'*** ILS NEW BEST rphi={best_rphi:.15f} D={best["D"]} epoch={counts["epochs"]}', flush=True)
        if time.time() - last_poll > 20:
            last_poll = time.time()
            pb = poll_peer_better(best_rphi)
            if pb is not None:
                best_rphi = float(pb['R_phi']); best = compact(pb); best['tag'] = 'ils'; best['source'] = 'peer'; best['order'] = list(range(18))
                save(best, os.path.join(OUT, '05_ils_best.json'))
                local_mins.append((best_rphi, np.array(pb['K'], dtype=np.int64), list(range(18))))
        if time.time() - last_save > 5:
            last_save = time.time(); save({'mode':'ils','seed':args.seed,'best_rphi':best_rphi,'best':best,
                'counts':counts,'local_mins_top':[(float(r), list(p)) for r,Kp,p in local_mins[:10]],
                'elapsed':time.time()-t0,'complete':False}, os.path.join(OUT,'05_ils_state.json'))
            print(f'ILS ep={counts["epochs"]} el={time.time()-t0:.1f} best={best_rphi:.12f} topmins={[round(x[0],9) for x in local_mins[:4]]} counts={counts}', flush=True)
    save({'mode':'ils','seed':args.seed,'best_rphi':best_rphi,'best':best,'counts':counts,
          'local_mins_top':[(float(r),list(p)) for r,Kp,p in local_mins[:10]],'elapsed':time.time()-t0,'complete':True},
         os.path.join(OUT,'05_ils_state.json'))
    print(f'ILS DONE best={best_rphi:.15f} D={best["D"]} counts={counts} el={time.time()-t0:.1f}', flush=True)

def mode_tools(args):
    rng = random.Random(args.seed); nprng = np.random.default_rng(args.seed); ev = Ev18(); t0 = time.time()
    K = np.array(K18, dtype=np.int64)
    out = {'mode': 'tools', 'seed': args.seed, 'baseline_R_phi': BASE_RPHI}
    # 1) pure gauge audit: random GL(6,7) row mixing, row permutations, row swaps
    def rand_invertible(rng):
        while True:
            G = np.array([[rng.randrange(7) for _ in range(6)] for _ in range(6)], dtype=np.int64)
            if L.rref_mod7(G) is not None: return G
    rr_ok = 0; bad_eq = 0
    for _ in range(50):
        G = rand_invertible(rng)
        K2 = (G @ K) % 7
        rr = L.rref_mod7(K2)
        if rr is not None and np.array_equal(rr[0], K): rr_ok += 1
        rec = L.evaluate(K2, use_cache=False)
        if rec is not None and rec['hit_bad'] == 0 and abs(rec['R_phi'] - BASE_RPHI) < 1e-12: bad_eq += 1
    out['gauge_gl6_7'] = {'trials': 50, 'canonical_K_equal': rr_ok, 'metrics_equal_Rphi': bad_eq}
    # row swaps pure gauge
    sw_ok = 0
    for i in range(6):
        for j in range(i+1, 6):
            K2 = K.copy(); K2[[i, j]] = K2[[j, i]]
            rr = L.rref_mod7(K2)
            if rr is not None and np.array_equal(rr[0], K): sw_ok += 1
    out['row_swaps'] = {'trials': 15, 'canonical_K_equal': sw_ok}
    # 2) column sign flips exact symmetry
    signs_ok = 0; signs_bad = 0
    for j in range(18):
        K2 = K.copy(); K2[:, j] = (-K2[:, j]) % 7
        rec = L.evaluate(K2, use_cache=False)
        if rec is not None and rec['hit_bad'] == 0 and rec['D'] == 2069 and abs(rec['R_phi'] - BASE_RPHI) < 1e-12:
            signs_ok += 1
        else: signs_bad += 1
    out['column_sign_flips'] = {'trials': 18, 'invariant': signs_ok, 'anomalies': signs_bad}
    # 3) exhaustive single-column shears v = K_j + a*K_k, j != k, a=1..6
    sh_total = 0; sh_feas = 0; sh_rankfail = 0; sh_best = None; best_overall = None
    for j in range(18):
        B = bad_ignoring_column(K, j); sh_list = []
        for k in range(18):
            if k == j: continue
            for a in range(1, 7):
                sh_total += 1
                v = (K[:, j] + a * K[:, k]) % 7
                d = (B @ v) % 7
                if not np.all((d == 3) | (d == 4)): continue
                K2 = K.copy(); K2[:, j] = v
                rr = L.rref_mod7(K2)
                if rr is None: sh_rankfail += 1; continue
                R = rr[0]
                if L.hitting_bad(R) != 0: continue
                rec = ev.eval_full(R)
                if rec is None: continue
                sh_feas += 1; sh_list.append(rec)
                if sh_best is None or rec['R_phi'] < sh_best['R_phi']: sh_best = rec
                if best_overall is None or rec['R_phi'] < best_overall['R_phi']: best_overall = rec
        out.setdefault('shears_per_col', {})[str(j)] = {'feasible_evals': len(sh_list),
            'best_R_phi': sh_best['R_phi'] if False else (min([r['R_phi'] for r in sh_list]) if sh_list else None),
            'best_D': (min(sh_list, key=lambda r: r['R_phi'])['D'] if sh_list else None)}
    out['shears'] = {'total_candidates': sh_total, 'feasible_exact_evals': sh_feas,
                     'rankfail': sh_rankfail, 'best': compact(sh_best) if sh_best else None}
    # 4) row replacement probes: replace one row by random sparse/e_j vector, exact feasible set of e_j scaled
    rp_total = 0; rp_feas = 0; rp_best = None; rp_rankfail = 0
    for i in range(6):
        for jj in range(18):
            for a in range(1, 7):
                rp_total += 1
                K2 = K.copy(); K2[i] = 0; K2[i, jj] = a
                rr = L.rref_mod7(K2)
                if rr is None: rp_rankfail += 1; continue
                R = rr[0]
                if L.hitting_bad(R) != 0: continue
                rec = ev.eval_full(R)
                if rec is None: continue
                rp_feas += 1
                if rp_best is None or rec['R_phi'] < rp_best['R_phi']: rp_best = rec
                if best_overall is None or rec['R_phi'] < best_overall['R_phi']: best_overall = rec
    out['row_replacements'] = {'total_candidates': rp_total, 'feasible_exact_evals': rp_feas,
                                'rankfail': rp_rankfail, 'best': compact(rp_best) if rp_best else None}
    out['best_overall'] = compact(best_overall) if best_overall else None
    out['elapsed'] = time.time() - t0; out['complete'] = True
    save(out, os.path.join(OUT, '05_tools.json'))
    print('TOOLS DONE', {k: v for k, v in out.items() if k in ('gauge_gl6_7','row_swaps','column_sign_flips','elapsed')}, flush=True)
    print('shears', out['shears']['total_candidates'], out['shears']['feasible_exact_evals'], out['shears']['best']['R_phi'] if out['shears']['best'] else None, flush=True)
    print('row_replace', out['row_replacements']['total_candidates'], out['row_replacements']['feasible_exact_evals'], out['row_replacements']['best']['R_phi'] if out['row_replacements']['best'] else None, flush=True)
    print('best_overall', out['best_overall']['R_phi'] if out['best_overall'] else None, out['best_overall']['D'] if out['best_overall'] else None, flush=True)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=['beam','ils','tools'], required=True)
    ap.add_argument('--seconds', type=float, default=180.0)
    ap.add_argument('--seed', type=int, default=840301)
    ap.add_argument('--struct-samples', type=int, default=60)
    args = ap.parse_args()
    if args.mode == 'beam': mode_beam(args)
    elif args.mode == 'ils': mode_ils(args)
    else: mode_tools(args)

if __name__ == '__main__': main()
