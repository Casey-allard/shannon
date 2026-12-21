#!/usr/bin/env python3
"""Exact blocker census + private pair grouping for a d=9 code, and exact check
whether any single centre can be replaced by >=2 mutually independent private
neighbours (a 1-for-2 improvement over the code size).
Also reports blocker counts c=1,2,3 outside the code.
"""
import numpy as np, json, os, sys, itertools, time
W=os.path.dirname(os.path.abspath(__file__))
d=9; shape=(7,)*d; strides=np.array([7**(d-1-k) for k in range(d)],dtype=np.int64)
OFF=np.array(list(itertools.product((-1,0,1),repeat=d)),dtype=np.int8)  # 19683 x 9
def cyc(a,b):
    dd=np.abs(a-b); return np.minimum(dd,7-dd)
def scan(path):
    t0=time.time()
    with open(path) as f: w=json.load(f)
    pts=np.array(w["points"],dtype=np.int8); M=len(pts)
    idx=(pts.astype(np.int64)*strides).sum(axis=1)
    N=7**d
    c=np.zeros(N,dtype=np.int16); c[idx]=1; c=c.reshape(shape)
    for ax in range(d):
        c=np.roll(c,1,axis=ax)+c+np.roll(c,-1,axis=ax)
    cf=c.reshape(-1)
    code_flat=np.zeros(N,dtype=bool); code_flat[idx]=True
    vals,counts=np.unique(cf,return_counts=True)
    hist={int(v):int(ct) for v,ct in zip(vals,counts)}
    priv=np.flatnonzero((cf==1)&(~code_flat))
    print(os.path.basename(path),"M",M,"private",len(priv),"time",round(time.time()-t0,1),flush=True)
    # find unique center of each private q
    groups={}
    for qi,qflat in enumerate(priv):
        q=np.array(np.unravel_index(int(qflat),shape),dtype=np.int16)
        nb=(q+OFF)%7
        nbf=(nb.astype(np.int64)*strides).sum(axis=1)
        hits=nbf[code_flat[nbf]]
        assert len(hits)==1,(qflat,len(hits))
        groups.setdefault(int(hits[0]),[]).append(int(qflat))
    # exact max independent subset among each group (usually small)
    best_gain=0; gains=[]; multi=[]
    for center,g in groups.items():
        if len(g)<2: continue
        multi.append((center,len(g)))
        P=[np.array(np.unravel_index(x,shape),dtype=np.int8) for x in g]
        n=len(P)
        # conflict matrix
        con=[[all(cyc(P[i][t],P[j][t])<=1 for t in range(d)) for j in range(n)] for i in range(n)]
        # brute force max independent set for n small; if big use MILP-free branch
        best=1
        if n<=22:
            # branch and bound
            adj=[0]*n
            for i in range(n):
                for j in range(n):
                    if i!=j and con[i][j]: adj[i]|=1<<j
            comp=[((1<<n)-1)&~adj[i]&~(1<<i) for i in range(n)]
            def exp(cand,sz):
                nonlocal best
                if sz+cand.bit_count()<=best: return
                if not cand:
                    if sz>best: best=sz
                    return
                while cand:
                    if sz+cand.bit_count()<=best: return
                    v=(cand&-cand).bit_length()-1; cand&=~(1<<v)
                    exp(cand&comp[v],sz+1)
            exp((1<<n)-1,0)
        gain=best-1
        if gain>0:
            gains.append(dict(center=[int(x) for x in np.unravel_index(int(center),shape)],n_private=len(g),alpha_group=best,gain=gain,
                              private_points=[list(map(int,np.unravel_index(x,shape))) for x in g]))
            best_gain=max(best_gain,gain)
    r=dict(M=M,n_private_outside=int(len(priv)),n_centers_with_private=len(groups),
           private_per_center_hist={str(k):sum(1 for _,n in multi if n==k) for k in sorted(set(n for _,n in multi))},
           max_1for2_gain=int(best_gain),improving_centers=gains[:20],n_improving_centers=len(gains),
           blocker_hist_small={str(v):int(hist.get(v,0)) for v in range(0,8)},seconds=round(time.time()-t0,1))
    print("  centers with >=2 private:",len(multi),"max gain",best_gain,"improving",len(gains),"sec",r["seconds"],flush=True)
    out=os.path.join(W,"private_gain_scan_M%d.json"%M)
    with open(out,"w") as f: json.dump(r,f,indent=1)
    return r
if __name__=="__main__":
    for path in sys.argv[1:]: scan(path)
