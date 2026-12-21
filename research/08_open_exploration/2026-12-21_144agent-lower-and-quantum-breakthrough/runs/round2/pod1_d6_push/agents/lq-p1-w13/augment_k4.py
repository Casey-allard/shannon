"""Exhaustive k=4 -> k=5 free-release augmenting-move search around d=5 M=367 seed.

Candidate 4-sets T (all possible T with |F(T)|>=5):
  1. every hit=4 witness key;
  2. every hit=3 witness key + any 4th seed point;
  3. union of two hit=2 witness keys (size 4), or union size 3 + any 4th point;
  4. hit=2 witness key + two hit=1-support points.
Justification (bucket key-size facts for this seed):
  bucket1 has 7 singleton keys; bucket2 227 keys (223 size1, 4 size2);
  bucket3 1472 keys (1440 size1, 32 size2); bucket4 3085 keys (3048 size1,
  37 size2).  A 4-set T not in any of the above classes contains no hit3/hit4
  key, at most one hit2 key, and at most one hit1-support vertex (otherwise
  class 3/4 applies); then |F(T)| <= (hit2 size <=2) + 1 < 5.  So the list is
  exhaustive.
"""
import os, sys, json, time, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common5 as C
import augment_exact as A


def main():
    t0 = time.time()
    pts, hit, occ, pos_of, buckets = A.build_buckets()
    M = len(pts)
    s1 = sorted(set(w[0] for w in buckets[1]))
    print('M', M, 's1', s1)
    keys2 = list(buckets[2].keys())
    keys3 = list(buckets[3].keys())
    keys4 = list(buckets[4].keys())
    print('key counts', len(keys2), len(keys3), len(keys4))

    cand = set()
    for T in keys4:
        cand.add(tuple(sorted(T)))
    for T in keys3:
        Tset = set(T)
        for d in range(M):
            if d in Tset:
                continue
            cand.add(tuple(sorted(T + (d,))))
    print('after keys4+keys3*point:', len(cand), '%.1fs' % (time.time() - t0))
    for i in range(len(keys2)):
        a = keys2[i]
        for j in range(i + 1, len(keys2)):
            u = tuple(sorted(set(a) | set(keys2[j])))
            if len(u) == 4:
                cand.add(u)
            elif len(u) == 3:
                us = set(u)
                for d in range(M):
                    if d not in us:
                        cand.add(tuple(sorted(u + (d,))))
    print('after pair-of-keys2:', len(cand), '%.1fs' % (time.time() - t0))
    for a in keys2:
        for c, d in itertools.combinations(s1, 2):
            if c in a or d in a:
                continue
            cand.add(tuple(sorted(a + (c, d))))
    print('total candidate 4-sets:', len(cand), '%.1fs' % (time.time() - t0))

    ncand = 0
    found = False
    checked = 0
    for T in cand:
        F = A.assemble_F(T, buckets)
        if len(F) < 5:
            continue
        ncand += 1
        checked += 1
        got = A.find_independent(F, 5)
        if got is not None:
            print('FOUND k=4 -> 5:', 'R=', T, 'chosen=', [F[i] for i in got])
            ok = A.try_emit_M368(T, [F[i] for i in got], pts, 'k4to5')
            found = found or ok
            break
    print('k=4 candidates with |F|>=5:', ncand, 'time %.1fs' % (time.time() - t0))
    stats = {'M_seed': M, 'candidate_4sets': len(cand), 'candidates_F_ge5': ncand,
             'found_augmenting_move': found, 'seconds': round(time.time() - t0, 2),
             'seconds_total': round(time.time() - t0, 2)}
    with open(os.path.join(HERE, 'output_augment_k4.json'), 'w') as f:
        json.dump(stats, f, indent=1)
    print(json.dumps(stats, indent=1))


if __name__ == '__main__':
    main()
