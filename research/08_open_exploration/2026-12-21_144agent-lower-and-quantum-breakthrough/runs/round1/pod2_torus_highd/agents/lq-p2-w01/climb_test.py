import sys, time, json, random
import numpy as np
sys.path.insert(0,'.')
from cyclic_search import f_values, threshold
rng=np.random.default_rng(12345)
def climb(M, c0, rounds=200, cand_deltas=40, verbose=True):
    th=threshold(M)
    c=np.array(c0,dtype=np.int64)%M
    f=int(f_values(c[None,:],M)[0])
    best=(f,c.copy())
    t0=time.time()
    for r in range(rounds):
        cands=[]
        for j in range(5):
            for dd in range(1,cand_deltas+1):
                for s in (1,-1) if dd>0 else (1,):
                    nc=c.copy(); nc[j]=(nc[j]+s*dd)%M
                    cands.append(nc)
        arr=np.array(cands)
        g=np.gcd.reduce(arr,axis=1); g=np.gcd(g,M)
        fv=f_values(arr,M)
        fv[g!=1]=-1
        i=int(np.argmax(fv))
        if fv[i]>f:
            c=arr[i]; f=int(fv[i])
            if verbose: print('M',M,'round',r,'f',f,'th',th,'c',c.tolist(),'t',round(time.time()-t0,1),flush=True)
        else:
            break
        if f>=th: break
    return f,c,th

if __name__=='__main__':
    M=382
    c0=[1,7,49,343,109]
    # inspect worst k
    ks=np.arange(1,M)
    arr=(ks[:,None]*np.array(c0)[None,:])%M
    cyc=np.minimum(arr,M-arr); mx=cyc.max(axis=1)
    order=np.argsort(mx)
    print('worst k:', [(int(ks[i]),int(mx[i]),arr[i].tolist()) for i in order[:15]])
    f,c,th=climb(M,c0,rounds=100,cand_deltas=60)
    print('final',f,c.tolist(),'th',th)
