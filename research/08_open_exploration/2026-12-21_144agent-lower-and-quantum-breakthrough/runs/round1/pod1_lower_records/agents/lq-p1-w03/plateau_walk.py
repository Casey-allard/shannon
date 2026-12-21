"""Zero-energy plateau walk on size-367 independent sets of Z_7^5.

State: a 0-conflict set S of size 367.  c[v] = |S intersect (v+{-1,0,1}^5)|.
Allowed moves: pick unselected b with c[b] == 1; its unique selected neighbour
a is replaced by b.  This keeps S independent of size 367 (delta E = 0).

At every state two sufficient extension tests for a size-368 independent set
are performed:
  (T1) some unselected x has c[x] == 0            -> S + {x} is 368
  (T2) some a in S has two non-adjacent x,y with c[x]=c[y]=1 whose unique
       selected neighbour is a                    -> S - {a} + {x,y} is 368
If either fires the explicit witness is written for exact verification.
"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import common

ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', '..'))
SEED = os.path.join(ROOT, 'seeds', 'd5_M367.txt')


def verify_energy(ids, nb):
    cc = np.zeros(common.N, dtype=np.int16)
    for v in ids:
        cc[nb[v]] += 1
    return int((cc[ids].astype(np.int64) - 1).sum() // 2)


def save_witness(ids, d, M, path, method, extra=None):
    pts = common.COORDS[ids].astype(int).tolist()
    # deterministic: sort points lexicographically
    pts.sort()
    assert len(pts) == M and len({tuple(p) for p in pts}) == M
    obj = {
        'witness_id': f'pod1-d5-M{M}-lq-p1-w03-v1',
        'kind': 'discrete_z7',
        'd': d,
        'claimed_M': M,
        'points': pts,
        'source': {'pod': 'pod1_lower_records', 'agent': 'lq-p1-w03', 'method': method},
        'notes': 'Explicit integer coordinates in Z_7^5; zero-conflict check required.',
    }
    if extra:
        obj['notes'] += ' ' + extra
    with open(path, 'w') as f:
        json.dump(obj, f, indent=0)


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    seed_rng = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    tag = sys.argv[3] if len(sys.argv) > 3 else 'a'
    rng = np.random.default_rng(seed_rng)
    nb = common.build_neighbors()
    pts = common.load_seed(SEED)
    ids = common.points_to_indices(pts).astype(np.int64)
    S = np.zeros(common.N, dtype=bool)
    S[ids] = True
    c = np.zeros(common.N, dtype=np.int16)
    for v in ids:
        c[nb[v]] += 1
    assert verify_energy(ids, nb) == 0
    allidx = np.arange(common.N)
    sel = list(map(int, ids))
    t0 = time.perf_counter()
    best_c1 = 0
    states_with_c1 = []
    visited = set()
    n_swaps = 0
    n_stuck = 0
    for it in range(steps):
        # ---- extension tests on current state ----
        # T1: c == 0 unselected
        u = np.nonzero((c == 0) & (~S))[0]
        if len(u):
            x = int(u[0])
            newids = np.concatenate([np.array(sel, dtype=np.int64), [x]])
            assert verify_energy(newids, nb) == 0 and len(set(newids.tolist())) == 368
            path = os.path.join(HERE, f'witness_d5_M368_plateau_{tag}.json')
            save_witness(newids, 5, 368, path, f'plateau walk on M=367 zero-energy swaps (seed rng {seed_rng})',
                         extra=f'T1 single vertex addition at step {it}.')
            print(f'FOUND 368 by T1 at step {it}; saved {path}')
            return 0
        # T2: a in S with two non-adjacent c=1 vertices whose unique neighbour is a
        b1 = np.nonzero((c == 1) & (~S))[0]
        if len(b1):
            # unique selected neighbour for each b in b1
            arr = nb[b1]
            mask = S[arr]
            cnt = mask.sum(axis=1)
            # cnt>=1 always for c=1? c[b1]=1 implies unique neighbour in S -> cnt == 1
            assert np.all(cnt == 1)
            a_of = arr[mask]  # unique neighbour per b
            # group by a
            order = np.argsort(a_of, kind='stable')
            a_sorted = a_of[order]
            b_sorted = b1[order]
            # find runs
            breaks = np.nonzero(np.diff(a_sorted) != 0)[0]
            starts = np.concatenate([[0], breaks + 1])
            ends = np.concatenate([breaks + 1, [len(a_sorted)]])
            for st, en in zip(starts, ends):
                if en - st >= 2:
                    a = int(a_sorted[st])
                    xs = b_sorted[st:en]
                    for i in range(len(xs)):
                        for j in range(i + 1, len(xs)):
                            if not common.adjacent(int(xs[i]), int(xs[j])):
                                newids = [v for v in sel if v != a] + [int(xs[i]), int(xs[j])]
                                newids = np.array(newids, dtype=np.int64)
                                assert verify_energy(newids, nb) == 0
                                assert len(set(newids.tolist())) == 368
                                path = os.path.join(HERE, f'witness_d5_M368_plateau_{tag}.json')
                                save_witness(newids, 5, 368, path,
                                             f'plateau walk on M=367 zero-energy swaps (seed rng {seed_rng})',
                                             extra=f'T2 remove-1-add-2 at step {it}.')
                                print(f'FOUND 368 by T2 at step {it}; saved {path}')
                                return 0
        # stats
        if len(b1) > best_c1:
            best_c1 = len(b1)
        # ---- plateau swap: pick random b in b1, replace its unique neighbour a ----
        if len(b1) == 0:
            n_stuck += 1
            # random restart from seed or from a new perturbation
            pts = common.load_seed(SEED)
            ids = common.points_to_indices(pts).astype(np.int64)
            # random translation
            sh = rng.integers(0, 7, size=5)
            ids = (((common.COORDS[ids] + sh[None, :]) % 7).astype(np.int64) * np.array(common.POW7)).sum(axis=1)
            S[:] = False; S[ids] = True
            c[:] = 0
            for v in ids:
                c[nb[v]] += 1
            sel = list(map(int, ids))
            continue
        k = int(rng.integers(len(b1)))
        b = int(b1[k])
        arr = nb[b]
        a = int(arr[S[arr]][0])
        # apply swap a -> b
        S[a] = False; S[b] = True
        c[nb[a]] -= 1
        c[nb[b]] += 1
        # update sel list: find position of a
        pos = sel.index(a)
        sel[pos] = b
        n_swaps += 1
        if it % 50000 == 0:
            # compact state fingerprint
            fp = hash(tuple(sorted(sel)))
            visited.add(fp)
            print(f'step {it} c1={len(b1)} swaps={n_swaps} stuck={n_stuck} '
                  f'({time.perf_counter()-t0:.1f}s)', flush=True)
    print(f'finished {steps} steps, swaps={n_swaps}, stuck={n_stuck}, no 368 found; best |c==1|={best_c1}')
    return 1


if __name__ == '__main__':
    sys.exit(main())
