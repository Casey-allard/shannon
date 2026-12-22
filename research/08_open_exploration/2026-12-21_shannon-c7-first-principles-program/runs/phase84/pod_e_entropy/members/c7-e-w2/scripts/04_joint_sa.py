#!/usr/bin/env python3
"""Fresh random-gauge joint structural/order SA on n18 K18 (D may change).

State = (canonical K, current coordinate order p). Exact metrics evaluated by
stats_from_D(buildD(K)[:,p], wt). Moves:
  * order swap/insertion/reversal/block swaps (fast exact order evaluation)
  * feasible column replacement v via B_j constraints (uniform feasible by rejection)
  * single/multi-entry edits checked by brute hitting bad0
  * row-free random gauge restarts/kicks, peer-best polling
Accepts only rank6 bad0/117648 states. Fresh seeds 8402xx.
"""
import os, sys, json, math, time, random, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n18_lib as L
from search_lib import (Ev18, compact, bad_ignoring_column, BASE_RPHI,
                        poll_peer_better, rref_ok)
from base_data import K18

def load_base(ev, threshold):
    p = os.path.join(OUT, '02_sweep_best.json')
    if os.path.exists(p):
        try:
            with open(p) as f: r = json.load(f)
            if r.get('R_phi', 1) < threshold - 1e-11:
                rec = ev.eval_full(np.array(r['K'], dtype=np.int64) % 7)
                if rec is not None and rec['R_phi'] < threshold - 1e-11:
                    return rec, 'own_sweep_best'
        except Exception:
            pass
    rec = ev.eval_full(np.array(K18, dtype=np.int64))
    return rec, 'pinned_K18'

def save(obj, path):
    tmp = path + '.tmp.' + str(os.getpid())
    with open(tmp, 'w') as f: json.dump(obj, f)
    os.replace(tmp, path)

class State:
    def __init__(self, K, p, ev):
        self.K = np.array(K, dtype=np.int64) % 7
        self.p = list(p)
        self.D, self.wt = L.buildD(self.K)
        self.Bcache = {}
        self.rphi = float(L.stats_from_D(self.D, self.wt)['R_phi'])
    def order_stats(self, p=None):
        p = self.p if p is None else p
        return L.stats_from_D(self.D[:, p], self.wt)
    def B(self, j):
        if j not in self.Bcache:
            self.Bcache[j] = bad_ignoring_column(self.K, j)
        return self.Bcache[j]
    def refresh_K(self, Knew, p=None, D=None, wt=None):
        self.K = np.array(Knew, dtype=np.int64) % 7
        if p is not None: self.p = list(p)
        if D is None:
            self.D, self.wt = L.buildD(self.K)
        else:
            self.D = D
            if wt is not None: self.wt = wt
        self.Bcache = {}

def order_move(p, rng, kind=None):
    q = list(p)
    if kind is None:
        u = rng.random()
        if u < 0.38: kind = 'swap'
        elif u < 0.78: kind = 'ins'
        elif u < 0.90: kind = 'rev'
        else: kind = 'block'
    if kind == 'swap':
        i, j = rng.sample(range(18), 2); q[i], q[j] = q[j], q[i]
    elif kind == 'ins':
        i, j = rng.sample(range(18), 2); x = q.pop(i); q.insert(j, x)
    elif kind == 'rev':
        i, j = sorted(rng.sample(range(18), 2)); q[i:j+1] = q[i:j+1][::-1]
    else:
        i = rng.randrange(0, 15); l1 = rng.randrange(1, 4); l2 = rng.randrange(1, 4)
        if i + l1 + l2 > 18: return q
        seg = q[i:i+l1+l2]
        q[i:i+l1+l2] = seg[l1:] + seg[:l1]
    return q

def sample_feasible_v(B, rng, max_tries=200):
    """Sample uniform-ish nonzero v satisfying a.v in {3,4} for all a in B."""
    if len(B) == 0:
        v = np.array([rng.randrange(7) for _ in range(6)], dtype=np.int64)
        while not np.any(v): v = np.array([rng.randrange(7) for _ in range(6)], dtype=np.int64)
        return v
    for _ in range(max_tries):
        v = np.array([rng.randrange(7) for _ in range(6)], dtype=np.int64)
        if not np.any(v): continue
        d = (B @ v) % 7
        if np.all((d == 3) | (d == 4)): return v
    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--role', type=str, default='sa0')
    ap.add_argument('--seconds', type=float, default=240.0)
    ap.add_argument('--seed', type=int, default=840201)
    ap.add_argument('--tstruct', type=float, default=0.02)
    ap.add_argument('--torder', type=float, default=0.02)
    ap.add_argument('--cycle', type=float, default=60.0)
    ap.add_argument('--p_order', type=float, default=0.45)
    ap.add_argument('--p_col', type=float, default=0.35)
    ap.add_argument('--p_edit', type=float, default=0.17)
    ap.add_argument('--p_multi', type=float, default=0.03)
    ap.add_argument('--order_sa', type=int, default=0)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    ev = Ev18()
    t_start = time.time()
    rec0, src = load_base(ev, BASE_RPHI)
    # optional peer better poll at start
    peer = poll_peer_better(rec0['R_phi'])
    if peer is not None:
        rec0 = peer; src = 'peer_best'
    best = dict(rec0); best['tag'] = args.role; best['source'] = src
    best['order'] = list(range(18)); best_rphi = float(rec0['R_phi'])
    st = State(np.array(rec0['K'], dtype=np.int64), list(range(18)), ev)
    print(f'START role={args.role} seed={args.seed} src={src} rphi={st.rphi:.15f} D={len(st.D)}', flush=True)
    counts = {k: 0 for k in ('proposals', 'order_props', 'order_acc', 'col_props', 'col_acc',
                             'col_reject', 'edit_props', 'edit_acc', 'multi_props', 'multi_acc',
                             'struct_acc', 'kicks', 'peer_adopt', 'new_best', 'evals_metric',
                             'gauge_restarts', 'hitfail', 'rankfail')}
    last_save = time.time(); last_poll = time.time(); last_print = time.time()
    cur_rphi = float(st.rphi)
    archive = [(cur_rphi, st.K.copy(), list(st.p))]
    outfile = os.path.join(OUT, f'04_{args.role}_state.json')
    bestfile = os.path.join(OUT, '04_best.json')
    while time.time() - t_start < args.seconds:
        elapsed = time.time() - t_start
        frac = (elapsed % args.cycle) / args.cycle
        # geometric cooling within cycle, then reset
        scale = (0.02 ** frac)
        Ts = max(1e-5, args.tstruct * scale)
        To = max(1e-5, args.torder * scale)
        counts['proposals'] += 1
        u = rng.random()
        moved = False
        if u < args.p_order:
            # order move
            q = order_move(st.p, rng)
            assert len(q) == 18 and sorted(q) == list(range(18))
            newr = float(st.order_stats(q)['R_phi']); counts['evals_metric'] += 1
            counts['order_props'] += 1
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / To, 50.0)):
                st.p = q; cur_rphi = newr; counts['order_acc'] += 1; moved = True
        elif u < args.p_order + args.p_col:
            counts['col_props'] += 1
            j = rng.randrange(18)
            B = st.B(j)
            v = sample_feasible_v(B, rng, max_tries=140 if len(B) <= 6 else 60)
            if v is None:
                counts['col_reject'] += 1; continue
            K2 = st.K.copy(); K2[:, j] = v
            rr = L.rref_mod7(K2)
            if rr is None:
                counts['rankfail'] += 1; continue
            R, piv = rr
            D2, wt2 = L.buildD(R)
            newr = float(L.stats_from_D(D2[:, st.p], wt2)['R_phi']); counts['evals_metric'] += 1
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=st.p, D=D2, wt=wt2); cur_rphi = newr
                counts['col_acc'] += 1; counts['struct_acc'] += 1; moved = True
        elif u < args.p_multi:
            counts['multi_props'] += 1
            K2 = st.K.copy(); nedit = rng.choice([2, 2, 3])
            for _ in range(nedit):
                i = rng.randrange(6); j = rng.randrange(18); d = rng.randrange(1, 7)
                K2[i, j] = (K2[i, j] + d) % 7
            rr = L.rref_mod7(K2)
            if rr is None:
                counts['rankfail'] += 1; continue
            R, piv = rr
            if L.hitting_bad(R) != 0:
                counts['hitfail'] += 1; continue
            D2, wt2 = L.buildD(R)
            newr = float(L.stats_from_D(D2[:, st.p], wt2)['R_phi']); counts['evals_metric'] += 1
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=st.p, D=D2, wt=wt2); cur_rphi = newr
                counts['multi_acc'] += 1; counts['struct_acc'] += 1; moved = True
        else:
            counts['edit_props'] += 1
            i = rng.randrange(6); j = rng.randrange(18); d = rng.randrange(1, 7)
            K2 = st.K.copy(); K2[i, j] = (K2[i, j] + d) % 7
            rr = L.rref_mod7(K2)
            if rr is None:
                counts['rankfail'] += 1; continue
            R, piv = rr
            if L.hitting_bad(R) != 0:
                counts['hitfail'] += 1; continue
            D2, wt2 = L.buildD(R)
            newr = float(L.stats_from_D(D2[:, st.p], wt2)['R_phi']); counts['evals_metric'] += 1
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=st.p, D=D2, wt=wt2); cur_rphi = newr
                counts['edit_acc'] += 1; counts['struct_acc'] += 1; moved = True
        if moved:
            # update global best only on float strict improvement; full exact validation
            if cur_rphi < best_rphi - 1e-12:
                Kbest = st.K[:, st.p]
                frec = L.evaluate(Kbest, use_cache=False)
                if frec is not None and frec['hit_bad'] == 0 and frec['R_phi'] < best_rphi - 1e-12:
                    # check exact float consistency
                    if abs(frec['R_phi'] - cur_rphi) < 1e-9:
                        best_rphi = float(frec['R_phi'])
                        best = compact(frec); best['tag'] = args.role; best['source'] = 'sa_new_best'
                        best['order'] = list(st.p); best['ts'] = time.time()
                        counts['new_best'] += 1
                        save(best, bestfile)
                        with open(os.path.join(OUT, '04_queue.jsonl'), 'a') as f:
                            f.write(json.dumps(best) + '\n')
                        print(f'*** NEW BEST role={args.role} R_phi={best_rphi:.15f} D={best["D"]} dt={time.time()-t_start:.1f}', flush=True)
                        # reorient state to canonical Kbest, identity order, Dperm
                        Dperm = st.D[:, st.p]
                        st.refresh_K(frec['K'], p=list(range(18)), D=Dperm, wt=st.wt)
                        cur_rphi = best_rphi
        # kicks on stagnation / cycle boundaries
        if counts['proposals'] % 2500 == 0:
            # ILS kick: 1-3 random feasible column replacements or random order shuffle
            counts['kicks'] += 1
            if rng.random() < 0.5:
                # random order jump
                q = list(range(18)); rng.shuffle(q); st.p = q
                cur_rphi = float(st.order_stats(q)['R_phi'])
            else:
                for _ in range(rng.choice([1, 2, 3])):
                    j = rng.randrange(18); B = st.B(j)
                    v = sample_feasible_v(B, rng, max_tries=80)
                    if v is None: continue
                    K2 = st.K.copy(); K2[:, j] = v
                    rr = L.rref_mod7(K2)
                    if rr is None: continue
                    R, piv = rr
                    D2, wt2 = L.buildD(R)
                    st.refresh_K(R, p=st.p, D=D2, wt=wt2)
                cur_rphi = float(st.order_stats()['R_phi'])
            counts['gauge_restarts'] += 1
        now = time.time()
        if now - last_poll > 20.0:
            last_poll = now
            pb = poll_peer_better(best_rphi)
            if pb is not None:
                counts['peer_adopt'] += 1
                best_rphi = float(pb['R_phi'])
                best = compact(pb); best['tag'] = args.role; best['source'] = 'peer'; best['order'] = list(range(18))
                save(best, bestfile)
                st.refresh_K(np.array(pb['K'], dtype=np.int64), p=list(range(18)))
                cur_rphi = float(st.rphi)
                print(f'*** PEER ADOPT role={args.role} R_phi={best_rphi:.15f} D={best["D"]}', flush=True)
        if now - last_save > 5.0:
            last_save = now
            save({'role': args.role, 'seed': args.seed, 'best_rphi': best_rphi, 'best_D': best['D'],
                  'current_rphi': cur_rphi, 'current_D': int(len(st.D)),
                  'counts': counts, 'elapsed': now - t_start, 'best': best, 'complete': False},
                 outfile)
            print(f'SA {args.role} el={now-t_start:.1f} cur={cur_rphi:.9f} best={best_rphi:.12f} D={len(st.D)} props={counts["proposals"]} eval={counts["evals_metric"]} acc={counts["struct_acc"]}/{counts["order_acc"]}', flush=True)
        if now - last_print > 30.0: last_print = now
    save({'role': args.role, 'seed': args.seed, 'best_rphi': best_rphi, 'best_D': best['D'],
          'counts': counts, 'elapsed': time.time()-t_start, 'best': best, 'complete': True}, outfile)
    print(f'SA DONE role={args.role} best={best_rphi:.15f} D={best["D"]} counts={counts} el={time.time()-t_start:.1f}', flush=True)

if __name__ == '__main__': main()
