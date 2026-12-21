#!/usr/bin/env python3
"""General integer-matrix local search for d=7 torus lattice packings.

B integer 7x7, M=|det B|, condition r_min7 := 7*min_{0!=r in R} max_i min(r_i,M-r_i)/M >= 2.
"""
import numpy as np, json, sys, time
from genB import col_hnf_lower_simple

def evaluate(B, return_C=False):
    B=np.asarray(B,dtype=np.int64)
    d=int(round(float(np.linalg.det(B.astype(float)))))
    if d==0: return None
    M=abs(d)
    if M<100 or M>70000: return None
    try:
        invB=np.linalg.inv(B.astype(float))
    except Exception:
        return None
    C=np.rint(d*invB).astype(np.int64)
    if not np.array_equal(B@C, d*np.eye(7,dtype=np.int64)):
        return None
    if d<0: C=-C
    H=col_hnf_lower_simple(B)
    diag=[abs(int(H[i,i])) for i in range(7)]
    prod=1
    for x in diag: prod*=x
    if prod!=M: return None
    arr=np.zeros((1,7),dtype=np.int64)
    for j in range(7):
        dj=diag[j]
        if dj==1: continue
        t=np.arange(dj,dtype=np.int64)
        term=t.reshape(1,dj,1)*C[:,j].reshape(1,1,7)
        arr=(arr[:,None,:]+term)%M
        arr=arr.reshape(-1,7)
    if len(arr)!=M:
        # fallback unique
        arr=np.unique(arr,axis=0)
        if len(arr)!=M: return None
    cyc=np.minimum(arr,M-arr); mx=cyc.max(axis=1)
    # zero vector: identify properly
    z=(arr==0).all(axis=1); mx[z]=M
    mincyc=int(mx.min())
    out={'M':M,'mincyc':mincyc,'rmin7':7.0*mincyc/M,'ok':bool(7*mincyc>=2*M),'d':d}
    if return_C:
        out['C']=C; out['Hdiag']=diag
    return out

def B_from_g(M,g):
    """cyclic generator g (order M) -> B with R=<g>: L'=Z^7+Z*(g/M)=B^{-1}Z^7.
    Build B = D*U with U g = (d,0..0), D=diag(M,1..1). Use extended gcd row reductions."""
    g=np.asarray(g,dtype=np.int64)%M
    d=0
    # build unimodular U with U g = (d,0,...,0) via row ops on augmented [I | g]
    Ug=np.concatenate([np.eye(7,dtype=object), g.reshape(7,1).astype(object)],axis=1)
    # integer gcd elimination
    for i in range(1,7):
        a=int(Ug[0,7]); b=int(Ug[i,7])
        if b==0: continue
        # extended gcd of a,b
        old_r,r=a,b; old_s,s=1,0; old_t,t=0,1
        while r!=0:
            q=old_r//r
            old_r,r=r,old_r-q*r
            old_s,s=s,old_s-q*s
            old_t,t=t,old_t-q*t
        # combine rows 0 and i: new row0 = old_s*old_row0 + old_t*row_i gives gcd
        row0=Ug[0].copy(); rowi=Ug[i].copy()
        Ug[0]=(old_s*row0+old_t*rowi)
        Ug[i]=(old_r*0)  # placeholder
        # unimodular completion: row_i' = -b/g*row0 + a/g*rowi
        gg=int(Ug[0,7])
        Ug[i]=( -(b//gg)*row0 + (a//gg)*rowi )
    d=int(Ug[0,7])
    U=np.array([[int(x) for x in row[:7]] for row in Ug],dtype=np.int64)
    assert abs(round(float(np.linalg.det(U.astype(float)))))==1, 'U not unimodular'
    # U g = (d,0,..).  B = diag(M,1..1) * U  => B^{-1}Z^7 = U^{-1} diag(1/M,1..)Z^7 = Z^7 + (g/d)/M
    # gcd(M,d)=1 required for order M.
    D=np.eye(7,dtype=np.int64); D[0,0]=M
    B=D@U
    return B

if __name__=='__main__':
    rng=np.random.default_rng(0)
    # prior best det 4029
    sub=[1,0,0,0,0,0]; sup=[-1,0,-1,-1,-1,-1]
    B=3*np.eye(7,dtype=np.int64)
    for k in range(6):
        for i in range(6-k):
            B[i+k+1,i]=sub[k]; B[i,i+k+1]=sup[k]
    print('prior B',B.tolist())
    t0=time.time(); r=evaluate(B,return_C=True); print('eval',r['M'],r['mincyc'],r['rmin7'],'time',time.time()-t0)
    # timing 100 evals
    t0=time.time()
    for _ in range(50):
        B2=B.copy(); B2[rng.integers(7),rng.integers(7)]+=int(rng.choice([-1,1])); evaluate(B2)
    print('50 evals time',time.time()-t0)
    # hill climb single-entry +/-1 moves maximizing rmin7 (det>=3904)
    cur=B.copy(); cr=r
    t0=time.time(); steps=0
    while True:
        best=(cr['rmin7'], None, None)
        for i in range(7):
            for j in range(7):
                for delta in (1,-1):
                    B2=cur.copy(); B2[i,j]+=delta
                    r2=evaluate(B2)
                    if r2 is None: continue
                    if r2['M']<3904: continue
                    if r2['rmin7']>best[0]+1e-12:
                        best=(r2['rmin7'],(i,j,delta),r2)
        if best[1] is None: break
        i,j,delta=best[1]; cur[i,j]+=delta; cr=best[2]; steps+=1
        print(f'step {steps} move {i},{j},{delta} M={cr["M"]} mincyc={cr["mincyc"]} rmin7={cr["rmin7"]:.6f} time {time.time()-t0:.1f}',flush=True)
        if cr['ok']:
            print('FOUND VALID',cur.tolist(),flush=True); break
    print('final rmin7',cr['rmin7'],'M',cr['M'],'mincyc',cr['mincyc'],'steps',steps)
    np.save('hill_B.npy',cur)
    json.dump({'B':cur.tolist(),'M':cr['M'],'mincyc':cr['mincyc'],'rmin7':cr['rmin7']},open('hill_B_result.json','w'),indent=1)
