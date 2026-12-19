#!/usr/bin/env python3
"""Exhaustive 7D banded Toeplitz 3I+S scan: diag=3, six sub + six super coefficients in {-1,0,1}.
Reports all |det| in [3900,4400], gcd(det,7)=1, ranked by exact L_inf shortest lattice vector.
"""
from __future__ import annotations
import itertools, json, time
from pathlib import Path
import numpy as np
from multiprocessing import Pool

HERE=Path(__file__).resolve().parent
OUT=HERE/'bragg7_toeplitz_scan_results.json'
POW3=[3**i for i in range(12)]

def build(sub,sup):
    B=3*np.eye(7,dtype=int)
    for k in range(6):
        for i in range(6-k): B[i+k+1,i]=sub[k]; B[i,i+k+1]=sup[k]
    return B

def lattice_rmin(B):
    d=B.shape[0]; det0=int(round(float(np.linalg.det(B.astype(float)))))
    if det0==0: return None
    ad=np.rint(det0*np.linalg.inv(B.astype(float))).astype(np.int64)
    if not np.array_equal(B@ad,det0*np.eye(d,dtype=int)): return None
    det=abs(det0); ad=ad if det0>0 else -ad
    if det%7==0: return None
    gens=[ad[:,j]%det for j in range(d)]
    q=[tuple(np.zeros(d,dtype=np.int64))]; seen=set(q); h=0
    while h<len(q):
        c=np.asarray(q[h]); h+=1
        for g in gens:
            nx=(c+g)%det; key=tuple(int(x) for x in nx)
            if key not in seen: seen.add(key); q.append(key)
    if len(q)!=det: return None
    Q=np.asarray(q); p=7*Q.astype(float)/det; p=p[np.any(Q!=0,axis=1)]
    return float(np.min(np.max(np.minimum(p,7-p),axis=1)))

def connected(B):
    n=B.shape[0]; adj=[set() for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i!=j and B[i,j]!=0: adj[i].add(j); adj[j].add(i)
    seen={0}; st=[0]
    while st:
        v=st.pop()
        for w in adj[v]:
            if w not in seen: seen.add(w); st.append(w)
    return len(seen)==n

def scan_chunk(args):
    lo,hi=args; best=[]; nhit=0
    for code in range(lo,hi):
        x=code; coeff=[]
        for i in range(12):
            r=x%3; x//=3; coeff.append(r-1)
        sub=coeff[:6]; sup=coeff[6:]
        B=build(sub,sup); det0=int(round(float(np.linalg.det(B))))
        if not (3900<=abs(det0)<=4400) or abs(det0)%7==0: continue
        nhit+=1
        r=lattice_rmin(B)
        if r is None: continue
        # keep top per chunk (200 items)
        best.append((r,int(det0),sub,sup,connected(B)))
        if len(best)>200:
            best.sort(key=lambda t:-t[0]); best=best[:200]
    return nhit,best

def main():
    total=3**12; nchunk=256; size=(total+nchunk-1)//nchunk
    args=[(i*size,min(total,(i+1)*size)) for i in range(nchunk)]
    t0=time.time(); allbest=[]; nhit=0
    with Pool(32) as pool:
        for k,(n,b) in enumerate(pool.imap_unordered(scan_chunk,args)):
            nhit+=n; allbest.extend(b)
            if k%32==0: print('chunk',k,'/',nchunk,'nhit',nhit,flush=True)
    allbest.sort(key=lambda t:-t[0]); allbest=allbest[:100]
    out={'n_patterns':total,'n_det_range':nhit,'top':[{'r_min':float(r),'det':d,'sub':sub,'sup':sup,'connected':conn} for r,d,sub,sup,conn in allbest],'seconds':time.time()-t0}
    OUT.write_text(json.dumps(out,indent=1)+'\n')
    print('DONE hits',nhit,'time',time.time()-t0,'best',[(round(x['r_min'],6),x['det'],x['sub'],x['sup'],x['connected']) for x in out['top'][:15]],flush=True)
if __name__=='__main__': main()
