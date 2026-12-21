"""Exhaustive k->k+1 free-release augmenting-move search around d=5 M=367 seed.

For a subset R of k occupied seed points, let
    F(R) = { y unoccupied : W(y) subseteq R },
where W(y) = B(y) ∩ S is the witness set of y (the seed points conflicting with
y).  S' = (S \\ R) ∪ T is independent iff T is an independent subset of F(R)
(in the C7^5 confusability graph).  An augmenting k->k+1 move exists iff some
F(R) has an independent subset of size >= k+1.

k=2 : iterate ALL pairs R of the support of hit<=2 witness sets (complete).
k=3 : iterate ALL triples that contain a hit<=3 witness key:
      - every hit=3 witness key (bucket3 key);
      - every hit=2 witness key + one arbitrary seed point;
      - every pair of hit=1-support points + one arbitrary seed point;
      (triples with neither a hit2 key nor hit3 key nor a pair of hit1-support
      points have |F|<=3 since all hit1 groups here are singletons, so they
      cannot contain an independent 4-set).
Every candidate F is tested with exact bitset branch-and-bound.
Any augmenting move is written as a WITNESS_FORMAT d=5 JSON with two-method
verification + SHA-256 sidecar.
"""
import os, sys, json, time, itertools, hashlib
import numpy as np
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common5 as C

SEEDS = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds'))


def build_buckets():
    pts = C.load_seed_txt(os.path.join(SEEDS, 'd5_M367.txt')).astype(np.int64)
    M = len(pts)
    idx = C.points_to_idx(pts)
    hit, _ = C.build_hit(idx)
    occ = np.zeros(C.N, dtype=bool)
    occ[idx] = True
    pos_of = -np.ones(C.N, dtype=np.int32)
    pos_of[idx] = np.arange(M)
    unocc = np.where(~occ)[0]
    buckets = {k: {} for k in range(1, 7)}
    for y in unocc.tolist():
        h = int(hit[y])
        if h > 6:
            continue
        nb = C.NBR[y]
        cols = np.flatnonzero(occ[nb])
        assert len(cols) == h
        wit = tuple(sorted(pos_of[nb[cols]].tolist()))
        buckets[h].setdefault(wit, []).append(int(y))
    return pts, hit, occ, pos_of, buckets


def conflict_adjacency(F):
    k = len(F)
    coords = C.ALL_COORDS[np.asarray(F, dtype=np.int64)].astype(np.int64)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    conf = diff.max(axis=2) <= 1
    adj = [0] * k
    for i in range(k):
        m = 0
        row = conf[i]
        for j in range(k):
            if i != j and row[j]:
                m |= 1 << j
        adj[i] = m
    return adj


def find_independent(F, target):
    """Return list of indices (into F) forming an independent set of size target, or None."""
    k = len(F)
    if k < target:
        return None
    adj = conflict_adjacency(F)
    from functools import lru_cache

    @lru_cache(maxsize=None)
    def rec(mask, need):
        if need == 0:
            return ()
        if mask.bit_count() < need:
            return None
        v = (mask & -mask).bit_length() - 1
        # include v: remove its closed neighbourhood
        nxt = mask & ~(1 << v) & ~adj[v]
        r = rec(nxt, need - 1)
        if r is not None:
            return (v,) + r
        # exclude v
        return rec(mask & ~(1 << v), need)

    r = rec((1 << k) - 1, target)
    rec.cache_clear()
    return list(r) if r is not None else None


def assemble_F(T, buckets):
    """F(T) = union over nonempty subsets U of T of buckets[|U|][U]."""
    T = tuple(sorted(T))
    out = []
    k = len(T)
    for s in range(1, k + 1):
        b = buckets[s]
        for U in itertools.combinations(T, s):
            out.extend(b.get(U, ()))
    return out


def try_emit_M368(R, chosen, pts, tag):
    """Build S' = (S \\ R) ∪ chosen, verify, write witness JSON."""
    keep = [i for i in range(len(pts)) if i not in set(R)]
    newpts = np.vstack([pts[keep], C.ALL_COORDS[np.asarray(chosen, dtype=np.int64)]])
    newpts = np.asarray(newpts, dtype=np.int64)
    m = len(newpts)
    print('CANDIDATE', tag, 'M =', m, 'removed', R, 'added', len(chosen))
    okA, msgA = C.verify_method_a_bitmask(newpts.tolist())
    okB, msgB = C.verify_method_b_fast(newpts)
    okC, msgC, cc = C.verify_hit_count(newpts)
    print('  verify A', okA, msgA, '| B', okB, msgB, '| C', okC, msgC)
    if okA and okB and okC and m >= 368:
        wid = 'pod1-r2-lq-p1-w13-d5-M%d-%s' % (m, tag)
        path = os.path.join(HERE, 'witness_d5_M%d_%s.json' % (m, tag))
        sha = C.write_witness_json(
            path, wid, newpts,
            {"pod": "pod1_d6_push", "agent": "lq-p1-w13",
             "method": "exhaustive free-release augmentation from d5 M=367 seed (%s)" % tag},
            "Constructed by exhaustive %s free-release search around read-only seeds/d5_M367.txt; exact zero-conflict verified two methods." % tag)
        print('  WROTE', path, 'sha256', sha)
        return True
    return False


def main():
    t0 = time.time()
    pts, hit, occ, pos_of, buckets = build_buckets()
    M = len(pts)
    print('buckets: ', {k: (len(v), sum(len(x) for x in v.values())) for k, v in buckets.items() if v})
    print('elapsed bucket build %.2fs' % (time.time() - t0))

    support1 = sorted(set(w[0] for w in buckets[1]))
    support2 = sorted(set(x for w in buckets[2] for x in w))
    support_all = sorted(set(support1) | set(support2))
    print('support1', support1, 'support2 size', len(support2), 'support<=2 size', len(support_all))

    stats = {'M_seed': M, 'buckets': {str(k): {'keys': len(v),
                                               'vertices': sum(len(x) for x in v.values())}
                                       for k, v in buckets.items() if v},
             'support1': len(support1), 'support2': len(support2)}
    found = False

    # ---------------- k = 2 exhaustive over all pairs in support_all ----------------
    t = time.time()
    ncand = 0
    nlarge = 0
    best_maxalpha = 0
    for a, b in itertools.combinations(support_all, 2):
        F = assemble_F((a, b), buckets)
        if len(F) < 3:
            continue
        ncand += 1
        if len(F) > 60:
            print('  k=2 large F', a, b, len(F))
        got = find_independent(F, 3)
        if got is not None:
            print('FOUND k=2 -> 3:', 'R=', (a, b), 'chosen=', [F[i] for i in got])
            ok = try_emit_M368((a, b), [F[i] for i in got], pts, 'k2to3')
            found = found or ok
            stats['k2_found'] = {'R': [a, b], 'chosen': [int(F[i]) for i in got]}
            break
    print('k=2: candidates with |F|>=3:', ncand, 'time %.1fs' % (time.time() - t))
    stats['k2'] = {'pairs_scanned': len(support_all) * (len(support_all) - 1) // 2,
                   'candidates_F_ge3': ncand, 'found': 'k2_found' in stats,
                   'seconds': round(time.time() - t, 2)}

    # ---------------- k = 3 exhaustive over candidate triples ----------------
    t = time.time()
    cand = set()
    for key in buckets[3]:
        cand.add(key)
    for key in buckets[2]:
        a, b = key
        for c in range(M):
            if c == a or c == b:
                continue
            cand.add(tuple(sorted((a, b, c))))
    for a, b in itertools.combinations(support1, 2):
        for c in range(M):
            if c == a or c == b:
                continue
            cand.add(tuple(sorted((a, b, c))))
    print('k=3 candidate triples:', len(cand))
    ncand3 = 0
    checkpoints = 0
    for T in cand:
        F = assemble_F(T, buckets)
        if len(F) < 4:
            continue
        ncand3 += 1
        got = find_independent(F, 4)
        if got is not None:
            print('FOUND k=3 -> 4:', 'R=', T, 'chosen=', [F[i] for i in got])
            ok = try_emit_M368(T, [F[i] for i in got], pts, 'k3to4')
            found = found or ok
            stats['k3_found'] = {'R': list(T), 'chosen': [int(F[i]) for i in got]}
            break
        checkpoints += 1
    print('k=3: candidates with |F|>=4:', ncand3, 'time %.1fs' % (time.time() - t))
    stats['k3'] = {'candidate_triples': len(cand), 'candidates_F_ge4': ncand3,
                   'found': 'k3_found' in stats, 'seconds': round(time.time() - t, 2)}
    stats['found_augmenting_move'] = found
    stats['elapsed_s'] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, 'output_augment_exact.json'), 'w') as f:
        json.dump(stats, f, indent=1)
    print('DONE found =', found, 'elapsed %.1fs' % (time.time() - t0))
    print(json.dumps(stats, indent=1))


if __name__ == '__main__':
    main()
