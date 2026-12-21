#!/usr/bin/env python3
"""Phase 6: numeric search for violations of w3's top-k singular product conjecture
for d-representations of C7:
   prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1.
General non-circulant d-representations (all 14 directed edge blocks free) with
analytic-gradient L-BFGS on sum log(top k singular values); plus block-circulant
(Z7-symmetric) d=2..7 search.
Usage: script.py mode [d] [outfile]
"""
import json, math, sys, os, time
import numpy as np
from scipy.optimize import minimize

def edges_C7():
    E=[]
    for i in range(7):
        E.append((i,(i+1)%7)); E.append(((i+1)%7,i))
    return E
EDGES=edges_C7(); NE=14

def build_general(blocks,d):
    M=np.zeros((7*d,7*d),dtype=complex)
    for v in range(7): M[v*d:(v+1)*d,v*d:(v+1)*d]=np.eye(d)
    for k,(u,v) in enumerate(EDGES): M[u*d:(u+1)*d,v*d:(v+1)*d]=blocks[k]
    return M

def fg_general(x,d,tau=1e-13):
    dd=d*d; k=(7*d+1)//2
    blocks=(x[:NE*dd]+1j*x[NE*dd:]).reshape(NE,d,d)
    M=build_general(blocks,d)
    U,s,Vh=np.linalg.svd(M,full_matrices=False)
    # top k singular values (including possibly zeros); clamp
    top=s[:k]
    if np.any(top<=tau):
        # barrier-ish large value; log(0)
        val=1e6
    else:
        val=float(np.sum(np.log(top)))
    # gradient of sum_{i<k} log sigma_i = U_k diag(1/s_i) Vh_k
    inv=np.zeros_like(s); inv[:k]=1.0/np.maximum(s[:k],tau)
    G=(U*inv[None,:])@Vh
    Gb=np.zeros((NE,d,d),complex)
    for kk,(u,v) in enumerate(EDGES): Gb[kk]=G[u*d:(u+1)*d,v*d:(v+1)*d]
    return val,np.concatenate([Gb.real.ravel(),Gb.imag.ravel()])

def optimize_general(d,trials=20,seed=0,maxiter=800):
    rng=np.random.default_rng(seed)
    dd=d*d; nv=2*NE*dd
    best=(1e9,None,None)
    starts=[np.zeros(nv)]
    for t in range(trials):
        sc=rng.choice([0.01,0.05,0.2,0.5,1.0,2.0,5.0])
        starts.append(rng.normal(size=nv)*sc)
    # sparse one-edge seeds
    for _ in range(max(2,trials//5)):
        x=np.zeros(nv); kk=rng.integers(0,NE)
        blk=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        arr=np.zeros((NE,d,d),complex); arr[kk]=blk*rng.choice([0.5,1.0,2.0])
        starts.append(np.concatenate([arr.real.ravel(),arr.imag.ravel()]))
    for x0 in starts:
        res=minimize(lambda x:fg_general(x,d),x0,jac=True,method='L-BFGS-B',options=dict(maxiter=maxiter,ftol=1e-15,gtol=1e-11))
        val=fg_general(res.x,d)[0]
        if val<best[0]:
            blocks=(res.x[:NE*dd]+1j*res.x[NE*dd:]).reshape(NE,d,d)
            best=(float(val),res.x.copy(),build_general(blocks,d))
    return best

# ---- block-circulant Z7-symmetric ----
W=np.exp(2j*np.pi/7)
def build_bc(Bp,Bm,d):
    M=np.zeros((7*d,7*d),dtype=complex)
    for i in range(7):
        M[i*d:(i+1)*d,i*d:(i+1)*d]=np.eye(d)
        j=(i+1)%7
        M[i*d:(i+1)*d,j*d:(j+1)*d]=Bp; M[j*d:(j+1)*d,i*d:(i+1)*d]=Bm
    return M
def fg_bc(x,d,tau=1e-13):
    dd=d*d; k=(7*d+1)//2
    Bp=(x[:dd]+1j*x[dd:2*dd]).reshape(d,d); Bm=(x[2*dd:3*dd]+1j*x[3*dd:]).reshape(d,d)
    M=build_bc(Bp,Bm,d)
    U,s,Vh=np.linalg.svd(M,full_matrices=False)
    top=s[:k]
    val=1e6 if np.any(top<=tau) else float(np.sum(np.log(top)))
    inv=np.zeros_like(s); inv[:k]=1.0/np.maximum(top,tau)
    G=(U*inv[None,:])@Vh
    Gp=G[:d,d:2*d]/1.0; Gp=G[:d,d:2*d]
    # extract gradients by finite-free block formula: derivative wrt Bp/Bm blocks at positions u->v
    # use general block extraction: Bp blocks at (0,1)...; since M has Bp at all i->i+1 and Bm reverse
    # compute gradient wrt Bp from one edge block (sum all)
    Gp=np.zeros((d,d),complex); Gm=np.zeros((d,d),complex)
    for i in range(7):
        j=(i+1)%7
        Gp+=G[i*d:(i+1)*d,j*d:(j+1)*d]
        Gm+=G[j*d:(j+1)*d,i*d:(i+1)*d]
    # note: derivative wrt shared block Bp is sum of block gradients (no factor); real gradient [Gp.real,Gp.imag,Gm.real,Gm.imag]
    return val,np.concatenate([Gp.real.ravel(),Gp.imag.ravel(),Gm.real.ravel(),Gm.imag.ravel()])

def optimize_bc(d,trials=10,seed=0,maxiter=800):
    rng=np.random.default_rng(seed); dd=d*d; nv=4*dd
    best=(1e9,None,None)
    starts=[np.zeros(nv)]
    for t in range(trials):
        sc=rng.choice([0.01,0.05,0.2,0.5,1.0,2.0])
        starts.append(rng.normal(size=nv)*sc)
    for x0 in starts:
        res=minimize(lambda x:fg_bc(x,d),x0,jac=True,method='L-BFGS-B',options=dict(maxiter=maxiter,ftol=1e-15,gtol=1e-11))
        val=fg_bc(res.x,d)[0]
        if val<best[0]:
            dd2=d*d
            Bp=(res.x[:dd2]+1j*res.x[dd2:2*dd2]).reshape(d,d); Bm=(res.x[2*dd2:3*dd2]+1j*res.x[3*dd2:]).reshape(d,d)
            best=(float(val),res.x.copy(),build_bc(Bp,Bm,d))
    return best

def main():
    mode=sys.argv[1] if len(sys.argv)>1 else 'general'
    out={}
    if mode=='general':
        for d in [int(x) for x in (sys.argv[2] if len(sys.argv)>2 else '1,2').split(',')]:
            t=time.time(); val,x,M=optimize_general(d,trials=15 if d<=2 else 6,seed=17+d,maxiter=600 if d<=2 else 300)
            k=(7*d+1)//2
            out[str(d)]={'k':k,'min_log_product':val,'min_product':float(math.exp(val)) if val<100 else None,
                         'violates_ge_1':bool(val< -1e-9),'sec':time.time()-t}
            print('general d',d,'min logprod',val,'product',math.exp(val),'violates',val<-1e-9,flush=True)
            if val< -1e-9 and x is not None: np.save(sys.argv[3].replace('.json',f'_d{d}_counterexample.npy') if len(sys.argv)>3 else f'outputs/counterexample_d{d}.npy', x)
        json.dump(out,open(sys.argv[3] if len(sys.argv)>3 else 'outputs/topk_general.json','w'),indent=1)
    else:
        for d in [int(x) for x in (sys.argv[2] if len(sys.argv)>2 else '1,2,3,4,5,6,7').split(',')]:
            t=time.time(); val,x,M=optimize_bc(d,trials=8,seed=31+d,maxiter=500)
            k=(7*d+1)//2
            out[str(d)]={'k':k,'min_log_product':val,'min_product':float(math.exp(val)) if val<100 else None,
                         'violates_ge_1':bool(val< -1e-9),'sec':time.time()-t}
            print('bc d',d,'min logprod',val,'product',math.exp(val),'violates',val<-1e-9,flush=True)
        json.dump(out,open(sys.argv[3] if len(sys.argv)>3 else 'outputs/topk_blockcirculant.json','w'),indent=1)

if __name__=='__main__': main()
