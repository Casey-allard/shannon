#!/usr/bin/env python3
"""Phase85 w2: fresh random-gauge structural/order SA on n15 K15 (D may change).

State = (canonical RREF K in F7^{5x15}, coordinate order p). Exact metrics from
stats_from_D(buildD(K)[:, p], wt). Moves:
  * order swap / insertion / reversal / block rotation (fast exact order eval)
  * feasible column replacement v: exact feasible set from B_j (exhaustive over
    all 16807 v, sign-quotient), uniform sampling; rank check
  * single / multi-entry edits (canonical K) with brute hitting verify
  * random-gauge edits: M = G K (G in GL(5,7)), edit entries of M, re-RREF
  * column shears v = K_j + a K_k (feasibility via B_j)
  * sparse row additions / row replacements
  * crossover (column-wise / row-subset union) with archive parents
  * wide kicks (sequential feasible column replacements + order shuffle),
    random gauge restarts, peer-best polling
Accepts only rank5, hitting bad0/16806 states. Fresh seeds 8502xx.
"""
import os, sys, json, math, time, random, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n15_lib as L
from search_lib import (Ev15, compact, bad_ignoring_column, feasible_vectors,
                        BASE_RPHI_TRIE, poll_peer_better, rref_ok)
from base_data import K15

N = 15


def load_base(ev, threshold):
    p = os.path.join(OUT, '02_sweep_best.json')
    if os.path.exists(p):
        try:
            with open(p) as f: r = json.load(f)
            if r.get('R_phi', 1) < threshold - 1e-10:
                rec = ev.eval_full(np.array(r['K'], dtype=np.int64) % 7)
                if rec is not None and rec['R_phi'] < threshold - 1e-10:
                    return rec, 'own_sweep_best'
        except Exception:
            pass
    rec = ev.eval_full(np.array(K15, dtype=np.int64))
    return rec, 'pinned_K15'


def save(obj, path):
    tmp = path + '.tmp.' + str(os.getpid())
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


class State:
    def __init__(self, K, p):
        self.K = np.array(K, dtype=np.int64) % 7
        self.p = list(p)
        self.D, self.wt = L.buildD15(self.K)
        self.Fcache = {}
        self.Bcache = {}
        self.rphi = float(L.stats_from_D(self.D, self.wt)['R_phi'])

    def order_stats(self, p=None):
        p = self.p if p is None else p
        return L.stats_from_D(self.D[:, p], self.wt)

    def refresh_K(self, Knew, p=None, D=None, wt=None):
        self.K = np.array(Knew, dtype=np.int64) % 7
        if p is not None:
            self.p = list(p)
        if D is None:
            self.D, self.wt = L.buildD15(self.K)
        else:
            self.D = D
            if wt is not None:
                self.wt = wt
        self.Fcache = {}
        self.Bcache = {}

    def B(self, j):
        if j not in self.Bcache:
            self.Bcache[j] = bad_ignoring_column(self.K, j)
        return self.Bcache[j]

    def feasible(self, j):
        if j not in self.Fcache:
            fv, _ = feasible_vectors(self.K, j, quotient=True)
            self.Fcache[j] = fv
        return self.Fcache[j]


def order_move(p, rng, kind=None):
    q = list(p)
    if kind is None:
        u = rng.random()
        if u < 0.38: kind = 'swap'
        elif u < 0.78: kind = 'ins'
        elif u < 0.90: kind = 'rev'
        else: kind = 'block'
    if kind == 'swap':
        i, j = rng.sample(range(N), 2); q[i], q[j] = q[j], q[i]
    elif kind == 'ins':
        i, j = rng.sample(range(N), 2); x = q.pop(i); q.insert(j, x)
    elif kind == 'rev':
        i, j = sorted(rng.sample(range(N), 2)); q[i:j + 1] = q[i:j + 1][::-1]
    else:
        i = rng.randrange(0, N - 3); l1 = rng.randrange(1, 4); l2 = rng.randrange(1, 4)
        if i + l1 + l2 > N:
            return q
        seg = q[i:i + l1 + l2]
        q[i:i + l1 + l2] = seg[l1:] + seg[:l1]
    assert len(q) == N and sorted(q) == list(range(N))
    return q


def rand_inv(rng):
    while True:
        G = np.array([[rng.randrange(7) for _ in range(5)] for _ in range(5)], dtype=np.int64)
        if L.rref_mod7(G) is not None:
            return G


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--role', type=str, default='sa0')
    ap.add_argument('--seconds', type=float, default=300.0)
    ap.add_argument('--seed', type=int, default=850201)
    ap.add_argument('--tstruct', type=float, default=0.02)
    ap.add_argument('--torder', type=float, default=0.02)
    ap.add_argument('--cycle', type=float, default=50.0)
    ap.add_argument('--p_order', type=float, default=0.30)
    ap.add_argument('--p_col', type=float, default=0.28)
    ap.add_argument('--p_edit', type=float, default=0.10)
    ap.add_argument('--p_multi', type=float, default=0.08)
    ap.add_argument('--p_shear', type=float, default=0.07)
    ap.add_argument('--p_row', type=float, default=0.03)
    ap.add_argument('--p_cross', type=float, default=0.07)
    ap.add_argument('--p_gauge', type=float, default=0.07)
    ap.add_argument('--kick_every', type=int, default=2200)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    ev = Ev15()
    os.makedirs(OUT, exist_ok=True)
    t_start = time.time()
    rec0, src = load_base(ev, BASE_RPHI_TRIE)
    peer = poll_peer_better(rec0['R_phi'], deadline=2.0)
    if peer is not None:
        rec0 = peer; src = 'peer_best'
    best = dict(rec0); best['tag'] = args.role; best['source'] = src
    best['order'] = list(range(N))
    best_rphi = float(rec0['R_phi'])
    st = State(np.array(rec0['K'], dtype=np.int64), list(range(N)))
    cur_rphi = float(st.rphi)
    print(f'START role={args.role} seed={args.seed} src={src} rphi={cur_rphi:.15f} D={len(st.D)}', flush=True)
    counts = {k: 0 for k in ('proposals', 'order_props', 'order_acc', 'col_props', 'col_acc',
                             'col_reject', 'edit_props', 'edit_acc', 'multi_props', 'multi_acc',
                             'shear_props', 'shear_acc', 'row_props', 'row_acc',
                             'cross_props', 'cross_acc', 'gauge_props', 'gauge_acc',
                             'struct_acc', 'kicks', 'peer_adopt', 'new_best', 'evals_metric',
                             'gauge_restarts', 'hitfail', 'rankfail', 'edits_3plus')}
    last_save = 0.0; last_poll = time.time(); last_print = time.time()
    archive = [(cur_rphi, st.K.copy(), list(st.p))]
    outfile = os.path.join(OUT, f'03_{args.role}_state.json')
    bestfile = os.path.join(OUT, f'03_{args.role}_best.json')
    queuefile = os.path.join(OUT, '03_queue.jsonl')
    order_acc_tot = 0; order_props_tot = 0

    def try_struct(kind, R, counts, extra_delta=None):
        """Evaluate hitting + exact D/stats for candidate R; return record stats or None."""
        if R is None:
            return None
        if L.hitting_bad(R) != 0:
            return None
        D2, wt2 = L.buildD15(R)
        newr = float(L.stats_from_D(D2[:, st.p], wt2)['R_phi'])
        counts['evals_metric'] += 1
        return R, D2, wt2, newr

    def record_best(rec, source, p=None):
        nonlocal best, best_rphi
        best = dict(rec); best['tag'] = args.role; best['source'] = source
        best['order'] = list(range(N))
        best['via_order'] = list(p) if p is not None else list(range(N))
        best['ts'] = time.time()
        best_rphi = float(rec['R_phi'])
        save(best, bestfile)
        with open(queuefile, 'a') as f:
            f.write(json.dumps(best) + '\n')

    while time.time() - t_start < args.seconds:
        elapsed = time.time() - t_start
        frac = (elapsed % args.cycle) / args.cycle
        scale = 0.02 ** frac
        Ts = max(1e-5, args.tstruct * scale)
        To = max(1e-5, args.torder * scale)
        counts['proposals'] += 1
        u = rng.random()
        moved = False
        if u < args.p_order:
            q = order_move(st.p, rng)
            newr = float(st.order_stats(q)['R_phi'])
            counts['evals_metric'] += 1; counts['order_props'] += 1; order_props_tot += 1
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / To, 50.0)):
                st.p = q; cur_rphi = newr; counts['order_acc'] += 1; order_acc_tot += 1; moved = True
        elif u < args.p_order + args.p_col:
            counts['col_props'] += 1
            j = rng.randrange(N)
            fv = st.feasible(j)
            if len(fv) == 0:
                counts['col_reject'] += 1; continue
            v = fv[rng.randrange(len(fv))]
            K2 = st.K.copy(); K2[:, j] = v
            rr = L.rref_mod7(K2)
            if rr is None:
                counts['rankfail'] += 1; continue
            res = try_struct('col', rr[0], counts)
            if res is None:
                counts['hitfail'] += 1; continue
            R, D2, wt2, newr = res
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=st.p, D=D2, wt=wt2); cur_rphi = newr
                counts['col_acc'] += 1; counts['struct_acc'] += 1; moved = True
        elif u < args.p_order + args.p_col + args.p_edit:
            counts['edit_props'] += 1
            i = rng.randrange(5); j = rng.randrange(N); d = rng.randrange(1, 7)
            K2 = st.K.copy(); K2[i, j] = (K2[i, j] + d) % 7
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            res = try_struct('edit', rr[0], counts)
            if res is None: counts['hitfail'] += 1; continue
            R, D2, wt2, newr = res
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=st.p, D=D2, wt=wt2); cur_rphi = newr
                counts['edit_acc'] += 1; counts['struct_acc'] += 1; moved = True
        elif u < args.p_order + args.p_col + args.p_edit + args.p_multi:
            counts['multi_props'] += 1
            K2 = st.K.copy(); nedit = rng.choice([2, 2, 3, 3, 4])
            for _ in range(nedit):
                i = rng.randrange(5); j = rng.randrange(N); d = rng.randrange(1, 7)
                K2[i, j] = (K2[i, j] + d) % 7
            if nedit >= 3: counts['edits_3plus'] += 1
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            res = try_struct('multi', rr[0], counts)
            if res is None: counts['hitfail'] += 1; continue
            R, D2, wt2, newr = res
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=st.p, D=D2, wt=wt2); cur_rphi = newr
                counts['multi_acc'] += 1; counts['struct_acc'] += 1; moved = True
        elif u < args.p_order + args.p_col + args.p_edit + args.p_multi + args.p_shear:
            counts['shear_props'] += 1
            j, k = rng.sample(range(N), 2); a = rng.randrange(1, 7)
            v = (st.K[:, j] + a * st.K[:, k]) % 7
            B = st.B(j)
            dvec = (B @ v) % 7
            if len(B) and not np.all((dvec == 3) | (dvec == 4)):
                counts['hitfail'] += 1; continue
            K2 = st.K.copy(); K2[:, j] = v
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            res = try_struct('shear', rr[0], counts)
            if res is None: counts['hitfail'] += 1; continue
            R, D2, wt2, newr = res
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=st.p, D=D2, wt=wt2); cur_rphi = newr
                counts['shear_acc'] += 1; counts['struct_acc'] += 1; moved = True
        elif u < args.p_order + args.p_col + args.p_edit + args.p_multi + args.p_shear + args.p_row:
            counts['row_props'] += 1
            i = rng.randrange(5); j = rng.randrange(N); a = rng.randrange(1, 7)
            K2 = st.K.copy()
            if rng.random() < 0.5:
                K2[i, j] = (K2[i, j] + a) % 7        # sparse row addition
            else:
                K2[i] = 0; K2[i, j] = a              # sparse row replacement
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            res = try_struct('row', rr[0], counts)
            if res is None: counts['hitfail'] += 1; continue
            R, D2, wt2, newr = res
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=st.p, D=D2, wt=wt2); cur_rphi = newr
                counts['row_acc'] += 1; counts['struct_acc'] += 1; moved = True
        elif u < args.p_order + args.p_col + args.p_edit + args.p_multi + args.p_shear + args.p_row + args.p_cross:
            counts['cross_props'] += 1
            if len(archive) < 2:
                continue
            # pick a parent from archive (bias to better)
            ar = archive[:min(len(archive), 20)]
            parent = ar[rng.randrange(len(ar))]
            Kb = parent[1]; pb = parent[2]
            if rng.random() < 0.6:
                K2 = np.empty((5, N), dtype=np.int64)
                for j in range(N):
                    K2[:, j] = st.K[:, j] if rng.random() < 0.5 else Kb[:, j]
                use_p = st.p
            else:
                rows = list(st.K) + list(Kb)
                picks = rng.sample(range(10), 5)
                K2 = np.array([rows[i] for i in picks], dtype=np.int64)
                use_p = st.p if rng.random() < 0.5 else pb
            rr = L.rref_mod7(K2)
            if rr is None: counts['rankfail'] += 1; continue
            R = rr[0]
            if L.hitting_bad(R) != 0:
                counts['hitfail'] += 1; continue
            D2, wt2 = L.buildD15(R)
            newr = float(L.stats_from_D(D2[:, use_p], wt2)['R_phi']); counts['evals_metric'] += 1
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=use_p, D=D2, wt=wt2); cur_rphi = newr
                counts['cross_acc'] += 1; counts['struct_acc'] += 1; moved = True
        else:
            counts['gauge_props'] += 1
            G = rand_inv(rng)
            M = (G @ st.K) % 7
            nedit = rng.choice([1, 1, 2, 2, 3])
            for _ in range(nedit):
                i = rng.randrange(5); j = rng.randrange(N); d = rng.randrange(1, 7)
                M[i, j] = (M[i, j] + d) % 7
            rr = L.rref_mod7(M)
            if rr is None: counts['rankfail'] += 1; continue
            res = try_struct('gauge', rr[0], counts)
            if res is None: counts['hitfail'] += 1; continue
            R, D2, wt2, newr = res
            delta = newr - cur_rphi
            if delta < 0 or rng.random() < math.exp(-min(delta / Ts, 50.0)):
                st.refresh_K(R, p=st.p, D=D2, wt=wt2); cur_rphi = newr
                counts['gauge_acc'] += 1; counts['struct_acc'] += 1; moved = True
        if moved:
            rp = cur_rphi
            if len(archive) < 40 or rng.random() < 0.08:
                if rp < best_rphi + 0.05:
                    archive.append((rp, st.K.copy(), list(st.p)))
                    archive.sort(key=lambda x: x[0])
                    archive = archive[:60]
            if cur_rphi < best_rphi - 1e-10:
                Kbest = st.K[:, st.p]
                frec = L.evaluate(Kbest, use_cache=False)
                if frec is not None and frec['hit_bad'] == 0 and frec['R_phi'] < best_rphi - 1e-10:
                    if abs(frec['R_phi'] - cur_rphi) < 1e-9:
                        counts['new_best'] += 1
                        record_best(compact(frec), 'sa_new_best', p=st.p)
                        print(f'*** NEW BEST role={args.role} R_phi={best_rphi:.15f} D={best["D"]} dt={time.time()-t_start:.1f}', flush=True)
                        Dperm = st.D[:, st.p]
                        st.refresh_K(frec['K'], p=list(range(N)), D=Dperm, wt=st.wt)
                        cur_rphi = best_rphi
        # kicks / gauge restarts
        if counts['proposals'] % args.kick_every == 0:
            counts['kicks'] += 1
            mode = rng.random()
            if mode < 0.35 and len(archive) > 1:
                # jump to archive member (already-valid state)
                rp, Ka, pa = archive[rng.randrange(min(len(archive), 15))]
                Dn, wtn = L.buildD15(Ka)
                st.refresh_K(Ka, p=pa, D=Dn, wt=wtn)
                cur_rphi = float(st.rphi)
            elif mode < 0.55:
                q = list(range(N)); rng.shuffle(q)
                st.p = q; cur_rphi = float(st.order_stats(q)['R_phi'])
                counts['gauge_restarts'] += 1
            else:
                # wide kick: 1-4 sequential exact feasible column replacements
                for _ in range(rng.choice([1, 2, 3, 4])):
                    j = rng.randrange(N)
                    fv = st.feasible(j)
                    if len(fv) == 0: break
                    v = fv[rng.randrange(len(fv))]
                    K2 = st.K.copy(); K2[:, j] = v
                    rr = L.rref_mod7(K2)
                    if rr is None: break
                    R = rr[0]
                    D2, wt2 = L.buildD15(R)
                    st.refresh_K(R, p=st.p, D=D2, wt=wt2)
                cur_rphi = float(st.order_stats()['R_phi'])
                counts['gauge_restarts'] += 1
        now = time.time()
        if now - last_poll > 15.0:
            last_poll = now
            pb = poll_peer_better(best_rphi, deadline=1.5)
            if pb is not None:
                counts['peer_adopt'] += 1
                record_best(compact(pb), 'peer_w1_poll')
                st.refresh_K(np.array(pb['K'], dtype=np.int64), p=list(range(N)))
                cur_rphi = float(st.rphi)
                print(f'*** PEER ADOPT role={args.role} R_phi={best_rphi:.15f} D={best["D"]}', flush=True)
        if now - last_save > 5.0:
            last_save = now
            order_acc_tot = counts['order_acc']; order_props_tot = counts['order_props']
            save({'role': args.role, 'seed': args.seed, 'best_rphi': best_rphi,
                  'best_D': best['D'], 'current_rphi': cur_rphi,
                  'current_D': int(len(st.D)), 'counts': counts,
                  'elapsed': now - t_start, 'best': best, 'complete': False,
                  'archive_top': [(float(r), list(p)) for r, K2, p in archive[:8]]}, outfile)
            print(f'SA {args.role} el={now-t_start:.1f} cur={cur_rphi:.9f} best={best_rphi:.12f} D={len(st.D)} props={counts["proposals"]} eval={counts["evals_metric"]} acc={counts["struct_acc"]}/{counts["order_acc"]}', flush=True)
    save({'role': args.role, 'seed': args.seed, 'best_rphi': best_rphi, 'best_D': best['D'],
          'counts': counts, 'elapsed': time.time() - t_start, 'best': best,
          'archive_top': [(float(r), list(p)) for r, K2, p in archive[:8]], 'complete': True}, outfile)
    print(f'SA DONE role={args.role} best={best_rphi:.15f} D={best["D"]} counts={counts} el={time.time()-t_start:.1f}', flush=True)


if __name__ == '__main__':
    main()
