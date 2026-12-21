import numpy as np, sys, time, json
def optimize(d,ranks,iters=400,restarts=4,lr=0.15,seed=0,tol=1e-20):
    n=len(ranks); best=(1e9,None)
    for rr in range(restarts):
        g=np.random.default_rng(seed*1000+rr)
        U=[]
        for r in ranks:
            if r==0: U.append(np.zeros((d,0)))
            else:
                A=g.normal(size=(d,r)); Q,_=np.linalg.qr(A); U.append(Q[:,:r])
        m=[np.zeros_like(x) for x in U]; v=[np.zeros_like(x) for x in U]
        for it in range(iters):
            G=[np.zeros((d,U[b].shape[1])) for b in range(n)]; L=0.0
            for b in range(n):
                c=(b+1)%n
                if U[b].shape[1]==0 or U[c].shape[1]==0: continue
                M=U[b].T@U[c]; L+=np.sum(M*M); G[b]+=U[c]@M.T; G[c]+=U[b]@M
            if L<best[0]: best=(L,[x.copy() for x in U])
            if L<tol: return best
            for b in range(n):
                if U[b].shape[1]==0: continue
                gb=G[b]; St=U[b].T@gb; gb=gb-U[b]@(0.5*(St+St.T))
                m[b]=0.9*m[b]+0.1*gb; v[b]=0.999*v[b]+0.001*gb*gb
                mh=m[b]/(1-0.9**(it+1)); vh=v[b]/(1-0.999**(it+1))
                Q,_=np.linalg.qr(U[b]-lr*mh/(np.sqrt(vh)+1e-12)); U[b]=Q[:,:U[b].shape[1]]
        if best[0]<tol: break
    return best
if __name__=="__main__":
    tests=[(3,(2,1,2,1,2,1,1)),(4,(1,2,2,2,2,2,2)),(4,(2,2,2,2,2,2,2)),(3,(2,1,2,1,2,1,1)),
           (3,(2,1,2,1,2,1,1))]
    for d,r in tests[:3]:
        t=time.time(); L,U=optimize(d,r,iters=600,restarts=5)
        print("C7 d=%d ranks=%s sum=%d loss=%.3e time=%.1f"%(d,r,sum(r),L,time.time()-t),flush=True)
    print("C5 tests",flush=True)
    for d,r in [(3,(2,1,2,1,1)),(3,(1,2,1,2,1)),(4,(2,1,2,1,2)),(4,(2,2,1,2,1))]:
        t=time.time(); L,U=optimize(d,r,iters=600,restarts=5)
        print("C5 d=%d ranks=%s sum=%d loss=%.3e time=%.1f"%(d,r,sum(r),L,time.time()-t),flush=True)
