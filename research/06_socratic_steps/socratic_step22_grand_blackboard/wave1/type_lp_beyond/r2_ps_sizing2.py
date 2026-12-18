#!/usr/bin/env python3
"""r2_ps_sizing2: Burnside: orbits on ordered pairs of monomials (=dim of invariant matrices)."""
import itertools, json, os
HERE=os.path.dirname(os.path.abspath(__file__))

def run(d, kmax):
    n=7**d
    pts=list(itertools.product(range(7),repeat=d)); idx={p:i for i,p in enumerate(pts)}
    sumf={k:0 for k in range(kmax+1)}; sumf2={k:0 for k in range(kmax+1)}; cnt=0
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1,-1),repeat=d):
            for shifts in itertools.product(range(7),repeat=d):
                f=[0]*n
                for i,x in enumerate(pts):
                    f[i]=idx[tuple((signs[j]*x[perm[j]]+shifts[j])%7 for j in range(d))]
                seen=[False]*n; cl=[]
                for i in range(n):
                    if not seen[i]:
                        j=i; L=0
                        while not seen[j]: seen[j]=True; j=f[j]; L+=1
                        cl.append(L)
                # fixed monomials of size<=k = sum_{j<=k} poly_j
                for k in range(kmax+1):
                    poly=[1]+[0]*k
                    for L in cl:
                        if L<=k:
                            for j in range(k,L-1,-1): poly[j]+=poly[j-L]
                    F=sum(poly); sumf[k]+=F; sumf2[k]+=F*F
                cnt+=1
    return {k:(sumf[k]//cnt, sumf2[k]//cnt) for k in range(kmax+1)}

if __name__=='__main__':
    out={}
    for d,kmax in [(2,3),(3,2)]:
        o=run(d,kmax); print('d',d,o, flush=True); out[str(d)]=o
    json.dump(out,open(os.path.join(HERE,'results','r2_ps_sizing2.json'),'w'),indent=1)
