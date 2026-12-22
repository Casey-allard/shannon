#!/usr/bin/env python3
"""Fresh order SA/ILS on n15 K15 D563 baseline (D fixed; exact order R_phi).

Permuting columns of K permutes D by the same permutation; signed weights are
unchanged. Each order evaluation is an exact prefix-trie stats_from_D(D[:,p]).
Fresh seeds 8501xx block. Also tries all single swaps / insertions and random
restarts; peer-poll for better n15 candidates. Accepts only rank5 hitting bad0.
"""
import os, sys, json, math, time, random, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n15_lib as L
from search_lib import compact, BASE_RPHI_TRIE, poll_peer_better
from base_data import K15

N = 15


def load_base():
    p = os.path.join(OUT, '02_sweep_best.json')
    if os.path.exists(p):
        try:
            with open(p) as f: r = json.load(f)
            if r.get('R_phi', 1) < BASE_RPHI_TRIE - 1e-10:
                rr = L.rref_mod7(np.array(r['K'], dtype=np.int64) % 7)
                if rr is not None and L.hitting_bad(rr[0]) == 0:
                    return rr[0], r['R_phi'], 'own_sweep_best'
        except Exception:
            pass
    return np.array(K15, dtype=np.int64), BASE_RPHI_TRIE, 'pinned_K15'


def save(obj, path):
    tmp = path + '.tmp.' + str(os.getpid())
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def local_descent(D, wt, p, kind='both'):
    p = list(p); cur = L.stats_from_D(D[:, p], wt)['R_phi']; improved = True; n = 0
    while improved:
        improved = False; best = cur; bp = None
        moves = []
        if kind in ('swap', 'both'):
            for i in range(N):
                for j in range(i + 1, N): moves.append(('s', i, j))
        if kind in ('ins', 'both'):
            for i in range(N):
                for j in range(N):
                    if i != j: moves.append(('i', i, j))
        for typ, i, j in moves:
            q = list(p)
            if typ == 's': q[i], q[j] = q[j], q[i]
            else: x = q.pop(i); q.insert(j, x)
            v = L.stats_from_D(D[:, q], wt)['R_phi']; n += 1
            if v < best - 1e-13: best = v; bp = q
        if bp is not None:
            p = bp; cur = best; improved = True
    return p, cur, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds', type=float, default=420.0)
    ap.add_argument('--seed', type=int, default=850101)
    ap.add_argument('--tag', type=str, default='orderA')
    ap.add_argument('--L', type=int, default=900)
    ap.add_argument('--tmin', type=float, default=-2.7)
    ap.add_argument('--tmax', type=float, default=-0.7)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    os.makedirs(OUT, exist_ok=True)
    K, base_rp, src = load_base()
    D, wt = L.buildD15(K)
    st0 = L.stats_from_D(D, wt)
    base = float(st0['R_phi'])
    p0 = list(range(N))
    print(f'ORDER START tag={args.tag} seed={args.seed} src={src} base={base:.15f}', flush=True)
    best = {'R_phi': base, 'order': p0, 'K': [[int(x) for x in r] for r in K],
            'D': int(len(D)), 'R2': float(st0['R2']), 'R_J': float(st0['R_J']),
            'R_full': float(st0['R_full']), 'tag': args.tag}
    archive = [(base, tuple(p0))]
    states = {'tag': args.tag, 'seed': args.seed, 'base_R_phi': base, 'best': best,
              'evals': 0, 'chains': 0, 'local_min_desc': 0, 'complete': False,
              'archive_top': [(base, p0)]}
    t0 = time.time(); last_save = 0.0; last_poll = time.time()
    evals = 0; chains = 0; accepted = 0; improvements = 0
    best_delta_seen = -1e9
    while time.time() - t0 < args.seconds:
        chains += 1
        u = rng.random()
        if u < 0.55 or not archive:
            p = list(p0)
        elif u < 0.85:
            p = list(rng.choice(archive[:min(len(archive), 30)])[1])
        else:
            p = list(range(N)); rng.shuffle(p)
        T0 = 10 ** rng.uniform(args.tmin, args.tmax)
        Lc = args.L * rng.choice([0.5, 0.75, 1.0, 1.4, 2.0])
        cur = float(L.stats_from_D(D[:, p], wt)['R_phi'])
        mine = cur
        for step in range(int(Lc)):
            if step % 16 == 0 and time.time() - t0 > args.seconds: break
            u2 = rng.random(); q = list(p)
            if u2 < 0.38:
                i, j = rng.sample(range(N), 2); q[i], q[j] = q[j], q[i]
            elif u2 < 0.78:
                i, j = rng.sample(range(N), 2); x = q.pop(i); q.insert(j, x)
            elif u2 < 0.90:
                i, j = sorted(rng.sample(range(N), 2)); q[i:j+1] = q[i:j+1][::-1]
            else:
                i = rng.randrange(0, N - 3); l1 = rng.randrange(1, 4); l2 = rng.randrange(1, 4)
                if i + l1 + l2 > N: continue
                seg = q[i:i+l1+l2]; q[i:i+l1+l2] = seg[l1:] + seg[:l1]
            assert len(q) == N and sorted(q) == list(range(N))
            v = float(L.stats_from_D(D[:, q], wt)['R_phi']); evals += 1
            delta = v - cur
            if delta < best_delta_seen: best_delta_seen = delta
            T = T0 * max(0.0, 1.0 - step / Lc) ** 1.3 + 2e-5
            if delta < 0 or rng.random() < math.exp(-min(delta / T, 50.0)):
                p = q; cur = v; accepted += 1
                if v < mine: mine = v
                if v < base - 1e-10:
                    rec = L.evaluate(K[:, p], use_cache=False)
                    if rec is not None and rec['hit_bad'] == 0 and rec['R_phi'] < base - 1e-10:
                        improvements += 1
                        best = compact(rec); best['order'] = list(p); best['tag'] = args.tag
                        base = best['R_phi']
                        print('*** ORDER NEW BEST R_phi=%.15f D=%d order=%s' % (base, best['D'], p), flush=True)
                        save({'tag': args.tag, 'seed': args.seed, 'best': best, 'evals': evals,
                              'chains': chains, 'accepted': accepted, 'improvements': improvements,
                              'complete': False, 'elapsed': time.time() - t0},
                             os.path.join(OUT, f'04_{args.tag}_state.json'))
                        with open(os.path.join(OUT, '03_queue.jsonl'), 'a') as f:
                            f.write(json.dumps(best) + '\n')
            if len(archive) < 80 or rng.random() < 0.03:
                if v < base + 0.03:
                    archive.append((v, tuple(q)))
        if chains % 3 == 0:
            pq, vq, nd = local_descent(D, wt, p, 'both'); evals += nd
            archive.append((vq, tuple(pq)))
            if vq < mine: mine = vq
            if vq < base - 1e-10:
                rec = L.evaluate(K[:, pq], use_cache=False)
                if rec is not None and rec['hit_bad'] == 0 and rec['R_phi'] < base - 1e-10:
                    improvements += 1; base = rec['R_phi']
                    best = compact(rec); best['order'] = list(pq); best['tag'] = args.tag
                    print('*** ORDER DESCENT NEW BEST R_phi=%.15f D=%d order=%s' % (base, best['D'], pq), flush=True)
        archive.sort(key=lambda x: x[0]); archive = archive[:60]
        if time.time() - last_poll > 20.0:
            last_poll = time.time()
            pb = poll_peer_better(base, deadline=1.5)
            if pb is not None:
                base = float(pb['R_phi'])
                best = compact(pb); best['order'] = list(range(N)); best['tag'] = args.tag
                print(f'*** ORDER PEER ADOPT base={base:.15f} D={best["D"]}', flush=True)
        if chains % 5 == 0 or time.time() - last_save > 5:
            last_save = time.time()
            save({'tag': args.tag, 'seed': args.seed, 'base_R_phi': float(st0['R_phi']),
                  'best': best, 'evals': evals, 'chains': chains, 'accepted': accepted,
                  'improvements': improvements, 'best_delta_seen': best_delta_seen,
                  'archive_top': [(float(v), list(p)) for v, p in archive[:20]],
                  'elapsed': time.time() - t0, 'complete': False},
                 os.path.join(OUT, f'04_{args.tag}_state.json'))
            print(f'ORDER chain {chains} evals={evals} acc={accepted} chain_best={mine:.9f} best={base:.12f} arch={len(archive)} el={time.time()-t0:.1f}', flush=True)
    archive.sort(key=lambda x: x[0])
    out = {'tag': args.tag, 'seed': args.seed, 'base_R_phi': float(st0['R_phi']), 'best': best,
           'evals': evals, 'chains': chains, 'accepted': accepted, 'improvements': improvements,
           'best_delta_seen': best_delta_seen,
           'archive_top': [(float(v), list(p)) for v, p in archive[:20]],
           'elapsed': time.time() - t0, 'complete': True}
    save(out, os.path.join(OUT, f'04_{args.tag}_state.json'))
    print(f'ORDER DONE tag={args.tag} evals={evals} best={base:.15f} improvements={improvements} elapsed={time.time()-t0:.1f}', flush=True)


if __name__ == '__main__':
    main()
