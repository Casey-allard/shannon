#!/usr/bin/env python3
"""Round-2 fusion tests: (i) additive decomposability of 33/108/367 optima; (ii) P_pass / OA profile of the 3 Aut classes of C7^2 optima."""
import json, itertools, collections
import numpy as np
import sp_common as C

OUT = C.SIT + '/r2_fusion_tests_result.json'

def F_add(F, a, b):
    return F.idx([(x+y) % 7 for x,y in zip(F.T[a], F.T[b])])

def decomp_two_three(Sset, F, allow3=True):
    # translate S so 0 in S: S0 = S - a0 for all a0 in S; equivalently consider all pairs (d,e) from S differences
    S = list(Sset); k = len(S)
    hits = []
    # |A|=2: A={0,d}; B* = S ∩ (S-d); check B* ∪ (B*+d) = S
    for d in list(Sset):
        if d == 0: continue
        Bd = {x for x in S if F_add(F, x, F.idx([(-y) % 7 for y in F.T[d]])) in Sset}
        # S-d = {x-d}; check x-d in S
        Bstar = {x for x in S if (x - d if False else None) is None}
    return None

def main():
    out = {}
    # ---- |A|=2 test via tuple arithmetic for d=3,4,5 ----
    for d in [3,4,5]:
        W = C.load_words(d); F = C.Field(d).build(); N = F.N; k = len(W)
        # convert to tuple addition using F.idx; use F.T as tuple lookup only if built; rebuild tuples
        T = F.T if hasattr(F, 'T') else None
        def sub_shift(x, dd): return tuple((x[i]-dd[i]) % 7 for i in range(d))
        def add_shift(x, dd): return tuple((x[i]+dd[i]) % 7 for i in range(d))
        S = set(W)
        # all shifts d in F7^d minus 0: iterate over all possible shifts (7^d - 1). For d=5 16807 shifts x 367 = 6M tuple ops -> ok-ish
        hits2 = []
        shifts = [tuple(t) for t in itertools.product(range(7), repeat=d) if any(t)]
        for dd in shifts:
            B = {x for x in S if sub_shift(x, dd) in S}
            if len(B) < 2: continue
            U = B | {add_shift(x, dd) for x in B}
            if U == S: hits2.append(dd)
        # |A|=3 test by pairs of shifts among S differences: use anchor 0 by translating? do brute over shifts from S (|S| choose 2)
        hits3 = []
        sh = list(S)
        for i in range(len(sh)):
            for j in range(i+1, len(sh)):
                d1 = sh[i]; d2 = sh[j]
                if d1 == d2: continue
                B = {x for x in S if sub_shift(x, d1) in S and sub_shift(x, d2) in S}
                if len(B) < 2: continue
                U = B | {add_shift(x, d1) for x in B} | {add_shift(x, d2) for x in B}
                if U == S: hits3.append((d1, d2))
                if len(hits3) >= 5: break
            if len(hits3) >= 5: break
        rec = dict(d=d, k=k, n_pair_decomp=len(hits2), pair_examples=hits2[:5],
                   triples_found=hits3[:3])
        out[str(d)] = rec
        print(json.dumps(rec), flush=True)
    # ---- class P_pass / OA for d=2 (from 05_optima_class_result.json) ----
    J = json.load(open(C.SIT + '/05_optima_class_result.json'))
    clsout = []
    for r in J:
        W = r['words']; M = len(W)
        arr = np.zeros((7,7));
        for x,y in W: arr[x,y] += 1
        Fh = np.fft.fftn(arr); P = np.abs(Fh)**2
        # pass band: no coordinate in {3,4} i.e. {=3}
        mask = np.ones((7,7), dtype=bool); mask[3,:] = False; mask[:,3] = False
        Ppass = float(P[mask].sum()/(49*M))
        # OA chi2 at t=1
        cntx = collections.Counter(x for x,y in W); cnty = collections.Counter(y for x,y in W)
        chi1 = sum((cntx[v]-M/7)**2/(M/7) for v in range(7)) + sum((cnty[v]-M/7)**2/(M/7) for v in range(7))
        # t=2 chi2 over all 49 cells (all coords anyway)
        cnt2 = collections.Counter((x,y) for x,y in W)
        chi2 = sum((cnt2.get((x,y),0)-M/49)**2/(M/49) for x in range(7) for y in range(7))
        clsout.append(dict(class_=r['class'], n_codes=r['n_codes'], sumset=r['sumset'], Eplus=r['Eplus'],
                           Ppass=round(Ppass,6), threshold=round((3.3176672073940954/7)**2,6),
                           chi1=round(chi1,3), chi2=round(chi2,3), n2_decomp_known=(r['class'] in (0,2))))
    out['d2_classes'] = clsout
    for c in clsout: print(c)
    json.dump(out, open(OUT, 'w'), indent=1)

if __name__ == '__main__': main()
