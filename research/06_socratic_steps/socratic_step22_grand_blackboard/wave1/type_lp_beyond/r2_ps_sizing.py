#!/usr/bin/env python3
"""r2_ps_sizing: size H22-024 (growing-degree Boolean Positivstellensatz) on C7^2 / C7^3.

Counts: raw monomials of degree<=k in n=7^d Boolean vars; Aut(C7^d)=D7 wr S_d group order;
Burnside orbit counts of monomials (= invariant-subspace dimension / symmetry-reduced SDP size).
"""
import itertools, math, json, os
HERE=os.path.dirname(os.path.abspath(__file__))

def cycle_lengths_of_perm(npts, f):
    seen=[False]*npts; cyc=[]
    for i in range(npts):
        if not seen[i]:
            j=i; L=0
            while not seen[j]:
                seen[j]=True; j=f[j]; L+=1
            cyc.append(L)
    return cyc

def burnside_orbits(d, kmax):
    n=7**d
    pts=list(itertools.product(range(7),repeat=d))
    idx={p:i for i,p in enumerate(pts)}
    total=0; counts=[0]*(kmax+1); cntg=0
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1,-1),repeat=d):
            for shifts in itertools.product(range(7),repeat=d):
                f=[0]*n
                for i,x in enumerate(pts):
                    y=tuple((signs[j]*x[perm[j]]+shifts[j])%7 for j in range(d))
                    f[i]=idx[y]
                cl=cycle_lengths_of_perm(n,f)
                poly=[1]+[0]*kmax
                for L in cl:
                    if L<=kmax:
                        for j in range(kmax,L-1,-1):
                            poly[j]+=poly[j-L]
                for k in range(kmax+1): counts[k]+=poly[k]
                cntg+=1
    return cntg,[c//cntg for c in counts]

if __name__=='__main__':
    out={}
    for d in [2,3]:
        n=7**d; gm=1
        for i in range(1,d+1): gm*=i
        gm*=14**d
        raw={}
        for k in range(0,5):
            if k<=n: raw[k]=math.comb(n,k)
        print('d',d,'n',n,'|G|',gm,'raw C(n,k):',raw, flush=True)
        if d==2: kmax=4
        else: kmax=3
        cntg,orbs=burnside_orbits(d,kmax)
        print('d',d,'group elements',cntg,'orbit counts k=0..',kmax,orbs, flush=True)
        out[d]={'n':n,'G':gm,'raw':raw,'orbits':orbs}
    json.dump(out,open(os.path.join(HERE,'results','r2_ps_sizing.json'),'w'),indent=1)
