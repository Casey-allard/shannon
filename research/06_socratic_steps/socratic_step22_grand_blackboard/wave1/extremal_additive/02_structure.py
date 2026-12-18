#!/usr/bin/env python3
"""Additive structure diagnostics of the exact witnesses + random-independent-set baseline."""
import json, time, random, collections, itertools
import sp_common as C

rng = random.Random(20261216)
OUT = C.SIT + '/02_structure_result.json'

def diff_hist(S, F, d):
    T = F.T; k = len(S)
    cd = collections.Counter()
    for i in range(k):
        a = S[i]
        for j in range(k):
            if i == j: continue
            cd[F.idx([(x-y) % 7 for x, y in zip(T[a], T[b])])] += 1
    # box signatures: nonzero vector, is it in B={0,+-1}^d?
    return cd

def diag(S, F, d):
    T = F.T; k = len(S); N = F.N
    cc = collections.Counter(); cp = collections.Counter()
    for i in range(k):
        for j in range(k):
            cc[F.add(S[i], S[j])] += 1; cp[F.mul(S[i], S[j])] += 1
    sh = collections.Counter(cc.values()); ph = collections.Counter(cp.values())
    # Fourier: max |Shat|^2 and energy
    # FFT via numpy on [7]*d array (base-7 index matches little endian order)
    import numpy as np
    a = np.zeros([7]*d, dtype=float)
    for x in S:
        idx = []
        z = x
        for _ in range(d): idx.append(z % 7); z //= 7
        a[tuple(idx)] = 1.0
    Fh = np.fft.fftn(a)
    P = np.abs(Fh)**2
    Pflat = np.sort(P.ravel())[::-1]
    Eplus = int(sum(v*v for v in cc.values()))
    Etimes = int(sum(v*v for v in cp.values()))
    # overlap with S itself
    SpS = sum(1 for t in cc if t in set(S))
    SpP = sum(1 for t in cp if t in set(S))
    # periods
    per = []
    for t in range(1, N):
        if all(F.add(x, t) in set(S) for x in S): per.append(t)
    # affine span dimension
    # rank of {s - s0}
    s0 = S[0]
    vecs = [F.T[F.idx([(x-y) % 7 for x, y in zip(T[s], T[s0])])] for s in S[1:]]
    # need F.T built (d<=3 only) -> use T attr else tuple
    rows = []
    for s in S[1:]:
        t = T[s]; t0 = T[s0]
        rows.append([(x-y) % 7 for x, y in zip(t, t0)])
    # gaussian rank mod 7
    M = [r[:] for r in rows]; rank = 0
    for col in range(d):
        piv = None
        for i in range(rank, len(M)):
            if M[i][col] % 7: piv = i; break
        if piv is None: continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][col], -1, 7)
        M[rank] = [(x*inv) % 7 for x in M[rank]]
        for i in range(len(M)):
            if i != rank and M[i][col] % 7:
                c = M[i][col]
                M[i] = [(x - c*y) % 7 for x, y in zip(M[i], M[rank])]
        rank += 1
    # max affine-hyperplane occupancy (d<=4 only; d=5 expensive: sample)
    # use Fourier/difference identity: hyperplane = {x: u.x = c}; count via dot products
    maxhyp = None
    if d <= 4:
        best = 0
        for u in itertools.product(range(7), repeat=d):
            if all(x == 0 for x in u): continue
            # normalize up to scalar: skip non-canonical? just enumerate all and divide later not needed
            cnts = collections.Counter(sum((u[i]*T[s][i]) % 7 for i in range(d)) % 7 for s in S)
            b = max(cnts.values())
            if b > best: best = b; bestu = u
        maxhyp = (best, bestu)
    rec = dict(d=d, k=k, N=N,
               sumset=len(cc), prodset=len(cp),
               Eplus=Eplus, Etimes=Etimes,
               Eplus_over_k3=Eplus/k**3, log7_neg_eta=-__import__('math').log(Eplus/k**3)/__import__('math').log(7),
               sum_mult_hist=dict(sorted(sh.items())), prod_mult_hist=dict(sorted(ph.items())),
               max_sum_mult=max(cc.values()), max_prod_mult=max(cp.values()),
               overlap_S_sumset=SpS, overlap_S_prodset=SpP,
               periods=len(per), affine_dim=rank,
               max_hyperplane=maxhyp,
               top_fourier_P=[float(Pflat[0]), float(Pflat[1]), float(Pflat[2]), float(Pflat[3])],
               sum_P=P.sum(), energy_from_fft=float((P**2).sum()/N))
    return rec

def random_greedy_indep(F, d, trials=4):
    N = F.N; T = F.T
    import numpy as np
    B = None
    out = []
    for tr in range(trials):
        order = list(range(N)); rng.shuffle(order)
        chosen = []; occ = set()
        for x in order:
            if x in occ: continue
            # if any chosen y within box distance <=1
            chosen.append(x)
            # mark x + B
            tx = T[x]
            for b in itertools.product([0,1,6], repeat=d):
                y = F.idx([(tx[i]+b[i]) % 7 for i in range(d)])
                occ.add(y)
        out.append(chosen)
    return out

def main():
    out = {}
    for d in [2,3,4,5]:
        S = C.word_indices(d); F = C.Field(d).build()
        r = diag(S, F, d); out[str(d)] = r
        print('WITNESS', json.dumps(r)[:1200], flush=True)
    # random greedy independent-set baseline for d=3,4 (skip d=5 = too slow, 16807*243)
    for d in [2,3,4]:
        F = C.Field(d).build()
        recs = []
        for S in random_greedy_indep(F, d, trials=6):
            cc = collections.Counter(); cp = collections.Counter(); k = len(S)
            for i in range(k):
                for j in range(k):
                    cc[F.add(S[i], S[j])] += 1; cp[F.mul(S[i], S[j])] += 1
            recs.append(dict(k=k, sumset=len(cc), prodset=len(cp), Eplus=sum(v*v for v in cc.values()), N=F.N))
        out['greedy_'+str(d)] = recs
        print('GREEDY', d, recs, flush=True)
    json.dump(out, open(OUT, 'w'), indent=1)

if __name__ == '__main__': main()
