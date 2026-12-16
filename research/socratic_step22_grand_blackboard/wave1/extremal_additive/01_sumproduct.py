#!/usr/bin/env python3
"""Test I5 (effective sum-product) on the exact C7 witnesses d=2..5."""
import json, time, random, collections
import sp_common as C

OUT = C.SIT + '/01_sumproduct_result.json'
rng = random.Random(20261216)

def stats_for(S, F, d, label):
    N = F.N; k = len(S)
    t0 = time.time()
    cc = collections.Counter()
    cp = collections.Counter()
    for i in range(k):
        a = S[i]
        for j in range(k):
            b = S[j]
            cc[F.add(a, b)] += 1
            cp[F.mul(a, b)] += 1
    sumset = len(cc); prodset = len(cp)
    Eplus = sum(v*v for v in cc.values())
    Etimes = sum(v*v for v in cp.values())
    # difference set too
    cd = collections.Counter()
    for i in range(k):
        for j in range(k):
            cd[(S[i] - S[j]) if not hasattr(F, 'sub') else F.sub(S[i], S[j])] += 1
    # NOTE: S[i]-S[j] is only meaningful for d=1; do proper coordinate subtraction
    return None

def main():
    out = {}
    for d in [2, 3, 4, 5]:
        S = C.word_indices(d)
        F = C.Field(d).build()
        N = F.N; k = len(S)
        T = F.T
        t0 = time.time()
        cc = collections.Counter(); cp = collections.Counter(); cd = collections.Counter()
        for i in range(k):
            a = S[i]
            for j in range(k):
                b = S[j]
                cc[F.add(a, b)] += 1
                cp[F.mul(a, b)] += 1
                cd[F.idx([(x-y) % 7 for x, y in zip(T[a], T[b])])] += 1
        sumset = len(cc); prodset = len(cp); diffset = len(cd)
        Eplus = sum(v*v for v in cc.values())
        Etimes = sum(v*v for v in cp.values())
        Eminus = sum(v*v for v in cd.values())
        # multiplicities on nonzero difference vectors: number with value > 0 inside box? check B-free
        box = {0}
        for t in range(1, 7): box.add(t)
        # box B = {0,1,6}^d as index
        B = set()
        import itertools
        for tup in itertools.product([0,1,6], repeat=d):
            B.add(F.idx(tup))
        nz_in_B = sum(1 for x in B if x != 0 and cd[x] > 0)
        # random baseline
        R = 60
        rs, rp, rE, rEp = [], [], [], []
        for r in range(R):
            X = rng.sample(range(N), k)
            c1 = collections.Counter(); c2 = collections.Counter()
            for i in range(k):
                a = X[i]
                for j in range(k):
                    b = X[j]
                    c1[F.add(a, b)] += 1; c2[F.mul(a, b)] += 1
            rs.append(len(c1)); rp.append(len(c2))
            rE.append(sum(v*v for v in c1.values())); rEp.append(sum(v*v for v in c2.values()))
        rec = dict(d=d, k=k, N=N, sumset=sumset, prodset=prodset, diffset=diffset,
                   sumset_over_N=sumset/N, prodset_over_N=prodset/N,
                   Eplus=Eplus, Etimes=Etimes, Eminus=Eminus,
                   Eplus_norm=Eplus/(k**4/N), Etimes_norm=Etimes/(k**4/N),
                   box_hits=nz_in_B,
                   rand_sumset_mean=sum(rs)/R, rand_sumset_sd=(sum((x-sum(rs)/R)**2 for x in rs)/R)**0.5,
                   rand_prodset_mean=sum(rp)/R, rand_prodset_sd=(sum((x-sum(rp)/R)**2 for x in rp)/R)**0.5,
                   rand_Eplus_norm_mean=sum(rE)/R/(k**4/N), rand_Etimes_norm_mean=sum(rEp)/R/(k**4/N),
                   secs=round(time.time()-t0,2))
        out[str(d)] = rec
        print(json.dumps(rec), flush=True)
    json.dump(out, open(OUT, 'w'), indent=1)

if __name__ == '__main__':
    main()
