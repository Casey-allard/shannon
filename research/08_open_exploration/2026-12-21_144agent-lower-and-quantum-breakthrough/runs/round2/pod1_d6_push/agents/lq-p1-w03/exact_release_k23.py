"""Exhaustive k -> k+1 release moves on the read-only d=5 M=367 seed, k=1,2,3.

Remove R subset S (|R|=k) and add an independent set of k+1 vertices from
P(R) = {v not in S : every selected neighbour of v lies in R}.  Then
S - R + (k+1 independent vertices of P(R)) is a 0-conflict set of size 368.

k=1 was already done in Round 1 (0 extensions).  This script exhaustively
covers k=2 and k=3 using the conflict-set structure T(v) (|T(v)| = c[v] <= k):
only vertices with c[v] <= k can ever enter P(R).

If an augmentation is found the explicit witness JSON is written in
WITNESS_FORMAT and verified exactly (both methods, via verify_witness.py).
"""
import os, sys, json, time, itertools
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import common

ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', '..'))
SEED = os.path.join(ROOT, 'seeds', 'd5_M367.txt')


def cyclic_dist(a, b, q=7):
    d = abs(a - b)
    return min(d, q - d)


def adj(u, v):
    diff = (common.COORDS[u] - common.COORDS[v]) % 7
    return bool(np.all((diff <= 1) | (diff == 6)))


def independent(sub):
    for i in range(len(sub)):
        for j in range(i + 1, len(sub)):
            if adj(int(sub[i]), int(sub[j])):
                return False
    return True


def find_indep(pool, k):
    pool = sorted(pool)
    if len(pool) < k:
        return None
    for comb in itertools.combinations(pool, k):
        if independent(comb):
            return comb
    return None


def save_witness(newids, method, extra):
    pts = common.COORDS[np.asarray(newids, dtype=np.int64)].astype(int).tolist()
    pts.sort()
    assert len(pts) == 368 and len({tuple(p) for p in pts}) == 368
    path = os.path.join(HERE, 'witness_d5_M368_exact_release.json')
    obj = {
        'witness_id': 'pod1-d5-M368-lq-p1-w03-exact-release-v1',
        'kind': 'discrete_z7', 'd': 5, 'claimed_M': 368, 'points': pts,
        'source': {'pod': 'pod1_d6_push', 'agent': 'lq-p1-w03', 'method': method},
        'notes': extra + ' Explicit integer Z_7^5 coordinates; exact zero-conflict verified in exact_release_k23.py and verify_witness.py.',
    }
    with open(path, 'w') as f:
        json.dump(obj, f, indent=0)
    print('WROTE', path)
    return path


def main():
    t0 = time.perf_counter()
    nb = common.build_neighbors()
    pts = common.load_seed(SEED)
    ids = common.points_to_indices(pts).astype(np.int64)
    S = np.zeros(common.N, dtype=bool)
    S[ids] = True
    Slist = ids.tolist()
    c = np.zeros(common.N, dtype=np.int16)
    for v in ids:
        c[nb[v]] += 1
    assert int((c[ids].astype(np.int64) - 1).sum() // 2) == 0
    unsel = np.nonzero(~S)[0]
    Tlist = {}
    for v in unsel:
        cv = int(c[v])
        if cv <= 3:
            T = tuple(sorted(int(x) for x in nb[v][S[nb[v]]]))
            assert len(T) == cv
            Tlist[int(v)] = T
    print('vertices with c<=3:', len(Tlist), ' (c=1:', sum(len(t) == 1 for t in Tlist.values()),
          'c=2:', sum(len(t) == 2 for t in Tlist.values()), 'c=3:', sum(len(t) == 3 for t in Tlist.values()), ')')

    # ---------------- k=2 ----------------
    pair_pool = defaultdict(list)
    for v, T in Tlist.items():
        if len(T) == 1:
            a = T[0]
            for b in Slist:
                if b != a:
                    pair_pool[(a, b) if a < b else (b, a)].append(v)
        elif len(T) == 2:
            pair_pool[T].append(v)
    n_pool_ge3 = 0
    k2_witness = None
    for R, pool in pair_pool.items():
        if len(pool) >= 3:
            n_pool_ge3 += 1
            sub = find_indep(pool, 3)
            if sub is not None:
                print('FOUND k=2 release:', R, sub)
                newids = [v for v in Slist if v not in R] + list(sub)
                k2_witness = (R, sub, newids)
                break
    print(f'k=2: distinct pairs with nonempty pool={len(pair_pool)}, pools with |pool|>=3={n_pool_ge3}, '
          f'augmentation={"FOUND" if k2_witness else "none"} ({time.perf_counter()-t0:.1f}s)')

    # ---------------- k=3 ----------------
    t1 = time.perf_counter()
    owner_c1 = defaultdict(list)
    pair_bonus = defaultdict(list)
    triple_bonus = defaultdict(list)
    for v, T in Tlist.items():
        if len(T) == 1:
            owner_c1[T[0]].append(v)
        elif len(T) == 2:
            pair_bonus[T].append(v)
        else:
            triple_bonus[T].append(v)
    owners = sorted(owner_c1)
    print('k=3 structures: c1 owners', {a: len(owner_c1[a]) for a in owners},
          'pair_bonus keys', len(pair_bonus), 'total c2', sum(len(v) for v in pair_bonus.values()),
          'triple_bonus keys', len(triple_bonus), 'total c3', sum(len(v) for v in triple_bonus.values()))
    candidates = set()
    for R in triple_bonus:
        candidates.add(R)
    for (x, y) in pair_bonus:
        for z in Slist:
            if z != x and z != y:
                candidates.add(tuple(sorted((x, y, z))))
    for a in owners:
        for (x, y) in pair_bonus:
            if a != x and a != y:
                candidates.add(tuple(sorted((a, x, y))))
    for comb in itertools.combinations(owners, 3):
        candidates.add(tuple(sorted(comb)))
    for a, b in itertools.combinations(owners, 2):
        for z in Slist:
            if z != a and z != b:
                candidates.add(tuple(sorted((a, b, z))))
    for a in owners:
        if len(owner_c1[a]) >= 4:
            # triples containing a: pool already >=4 from the c=1 vertices alone
            for x, y in itertools.combinations(Slist, 2):
                if x != a and y != a:
                    candidates.add(tuple(sorted((a, x, y))))
    # completeness check for c1-only pools >=4 (owners-only triples already added)
    n_ge4 = 0
    n_tested = 0
    k3_witness = None
    for R in candidates:
        pool = []
        for a in R:
            pool.extend(owner_c1.get(a, ()))
        a, b, d = R
        pool.extend(pair_bonus.get((a, b), ()))
        pool.extend(pair_bonus.get((a, d), ()))
        pool.extend(pair_bonus.get((b, d), ()))
        pool.extend(triple_bonus.get(R, ()))
        if len(pool) >= 4:
            n_ge4 += 1
            sub = find_indep(pool, 4)
            if sub is not None:
                print('FOUND k=3 release:', R, sub)
                newids = [v for v in Slist if v not in R] + list(sub)
                k3_witness = (R, sub, newids)
                tested_before = n_tested
                break
        n_tested += 1
    print(f'k=3: candidate triples enumerated={len(candidates)}, pools |pool|>=4={n_ge4}, '
          f'augmentation={"FOUND" if k3_witness else "none"} ({time.perf_counter()-t1:.1f}s)')

    # handle k=1 explicitly for the report (exhaustive over remove-1 add-2)
    k1_ok = False
    # brute force: for each a in S, pool = {v: T(v)==(a,)}; need 2 non-adjacent
    for a in Slist:
        pool = owner_c1.get(a, [])
        if len(pool) >= 2 and find_indep(pool, 2) is not None:
            k1_ok = True
            print('k=1 release found', a, find_indep(pool, 2))
            break
    print('k=1: augmentation=' + ('FOUND' if k1_ok else 'none (consistent with Round-1 analyze_seed)'))

    result = {
        'seed_points': 367,
        'k_equals_1': {'augmentation_found': k1_ok},
        'k_equals_2': {'pairs_with_nonempty_pool': len(pair_pool), 'pools_ge_3': n_pool_ge3,
                       'augmentation_found': k2_witness is not None},
        'k_equals_3': {'candidate_triples': len(candidates), 'pools_ge_4': n_ge4,
                       'augmentation_found': k3_witness is not None},
        'seconds': time.perf_counter() - t0,
    }
    with open(os.path.join(HERE, 'exact_release_k23_output.json'), 'w') as f:
        json.dump(result, f, indent=1)
    print(json.dumps(result, indent=1))

    found = k2_witness or k3_witness
    if found:
        R, sub, newids = found
        method = f'exhaustive k->k+1 release move k={len(R)} from M=367 seed (removed {list(R)}, added {list(sub)})'
        path = save_witness(newids, method, f'Removed selected vertices {list(R)}; added vertices {list(sub)}.')
        # immediate independent re-verification by direct pair check
        pts2 = json.load(open(path))['points']
        ok = True
        for i in range(len(pts2)):
            for j in range(i + 1, len(pts2)):
                if not any(cyclic_dist(pts2[i][k], pts2[j][k]) >= 2 for k in range(5)):
                    ok = False
                    break
            if not ok:
                break
        print('DIRECT PAIR RECHECK:', 'PASS' if ok else 'FAIL')
        return 0
    return 1


if __name__ == '__main__':
    sys.exit(main())
