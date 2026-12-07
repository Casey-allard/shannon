"""Census-size estimator for Case-III F_1 branching (Wedge A, A-C2.1).
For random 16-subsets S of random 33-sets R of C_7^3 (from the certified orbit file), compute
U(S) = C_7^3 minus N[S] (vertices compatible with every point of S), then exactly count by recursion:
  ext33 = #{33-sets containing S}  (17-IS inside U(S))
  out16 = #{16-IS S' inside U(S)}  (= out-degree of S in the 32-band transition graph S -> S')
Distinct-16-slice lower bound:  #16-sets >= sum over 33-sets of C(33,16) / max_S ext33  (union bound),
estimated via the sample mean of 1/ext33 (each S counted once per containing 33-set).
"""
import sys, os, json, random, itertools, time
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__))
ORB = '/home/callard/shannon/search/upper/c7_cube_33_orbits.txt'


def load():
    orbs = []
    for line in open(ORB):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        masks = [int(h, 16) for h in f[3:10]]
        pts = [(t, b // 7, b % 7) for t, m in enumerate(masks) for b in range(49) if (m >> b) & 1]
        orbs.append((int(f[0]), int(f[1]), int(f[2]), pts))
    return orbs


V = list(itertools.product(range(7), repeat=3))
idx = {v: i for i, v in enumerate(V)}
NB = []
for v in V:
    s = 0
    for e in itertools.product((-1, 0, 1), repeat=3):
        s |= 1 << idx[tuple((v[i] + e[i]) % 7 for i in range(3))]
    NB.append(s)  # closed neighbourhood mask


def count_is(cand, k, cap=10 ** 7):
    """number of independent k-subsets of vertex mask cand (exact, capped)"""
    cnt = 0
    stack = [(cand, k)]

    def rec(c, k):
        nonlocal cnt
        if cnt >= cap:
            return
        if k == 0:
            cnt += 1
            return
        if bin(c).count('1') < k:
            return
        while c and cnt < cap:
            low = c & -c
            v = low.bit_length() - 1
            c ^= low
            if bin(c).count('1') + 1 < k:
                return
            rec(c & ~NB[v], k - 1)
    rec(cand, k)
    return cnt


def main(nsamp=40, seed=3):
    rng = random.Random(seed)
    orbs = load()
    full = (1 << 343) - 1
    rows = []
    t0 = time.time()
    for s in range(nsamp):
        oid, stab, osz, pts = orbs[rng.randrange(len(orbs))]
        S = rng.sample(pts, 16)
        U = full
        for p in S:
            U &= ~NB[idx[p]]
        ext33 = count_is(U, 17)
        out16 = count_is(U, 16, cap=3000)  # capped
        rows.append(dict(orbit=oid, U=bin(U).count('1'), ext33=ext33, out16=out16))
        print(rows[-1], flush=True)
        if time.time() - t0 > 50:
            break
    tot33 = 16672544
    inv = sum(1.0 / r['ext33'] for r in rows) / len(rows)
    est16 = tot33 * comb(33, 16) * inv
    summ = dict(samples=len(rows), mean_U=sum(r['U'] for r in rows) / len(rows),
                mean_out16=sum(r['out16'] for r in rows) / len(rows),
                max_ext33=max(r['ext33'] for r in rows),
                est_distinct_16_slices_in_33sets=est16, est_orbits=est16 / 16464)
    print(json.dumps(summ))
    json.dump(dict(rows=rows, summary=summ), open(os.path.join(HERE, 'out', 'c2_census_estimate.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
