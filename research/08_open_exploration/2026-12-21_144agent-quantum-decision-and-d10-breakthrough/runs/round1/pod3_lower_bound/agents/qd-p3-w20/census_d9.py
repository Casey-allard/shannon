#!/usr/bin/env python3
"""Exact full-torus blocker-count census for a d=9 code using separable cyclic
3x...x3 box sums over Z7^9 (pure integer).  Reports:
 - addable points c(q)=0 (and max independent subset of addable pool found greedily/exactly if small)
 - private-pair census c(q)=1 outside code
 - histogram of blocker counts
Outputs census_d9_<M>.json.
"""
import numpy as np, json, os, sys, time
W=os.path.dirname(os.path.abspath(__file__))
def census(points,d=9):
    shape=(7,)*d
    N=7**d
    c=np.zeros(shape,dtype=np.int16)
    arr=np.array(points,dtype=np.int64)
    flat=np.zeros(N,dtype=bool)
    idx=np.zeros(len(arr),dtype=np.int64)
    for k in range(d): idx=idx*7+arr[:,k]
    flat[idx]=True
    assert flat.sum()==len(points)
    c=flat.reshape(shape).astype(np.int16)
    for ax in range(d):
        c=np.roll(c,1,axis=ax)+c+np.roll(c,-1,axis=ax)
    # c at code points includes themselves; outside counts conflict neighbourhood
    outside=(c==0)  # since code points have c>=1
    # addable points: outside and c(q)=0 (no code point in closed neighbourhood)
    # zero counts only possible outside code; check
    nadd=int(outside.sum())
    add_idx=np.flatnonzero(outside.reshape(-1))
    # private pairs: outside with c==1
    priv_mask=(c==1)
    # code points may also have c(p)=1? code itself independent, N(p)∩I={p}; c includes p, so c(p)=1 always! exclude code
    priv_out=priv_mask.reshape(-1).copy()
    priv_out[idx]=False
    npriv=int(priv_out.sum())
    hist={}
    vals,counts=np.unique(c.reshape(-1),return_counts=True)
    for v,ct in zip(vals,counts): hist[str(int(v))]=int(ct)
    return dict(d=d,M=len(points),N=N,n_addable=nadd,addable_points=[list(map(int,np.unravel_index(int(i),shape))) for i in add_idx[:200]],
                n_private_outside=npriv, blocker_histogram=hist)
if __name__=="__main__":
    for path in sys.argv[1:]:
        with open(path) as f: w=json.load(f)
        t0=time.time(); r=census(w["points"])
        print(os.path.basename(path),"M",r["M"],"addable",r["n_addable"],"private",r["n_private_outside"],"sec",round(time.time()-t0,1),flush=True)
        hist=r.pop("blocker_histogram")
        r["blocker_histogram_small"]={k:v for k,v in hist.items() if int(k)<=8}
        out=os.path.join(W,"census_d9_M%d.json"%r["M"])
        with open(out,"w") as f: json.dump(r,f,indent=1)
