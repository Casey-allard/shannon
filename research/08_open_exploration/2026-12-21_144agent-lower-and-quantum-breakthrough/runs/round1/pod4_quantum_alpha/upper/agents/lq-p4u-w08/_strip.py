import numpy as np, itertools, sys, json, time
rng=np.random.default_rng(0)
def orth(d,r):
    if r==0: return np.zeros((d,0))
    A=rng.normal(size=(d,r)); Q,_=np.linalg.qr(A); return Q[:,:r]
def loss_and_grad(U,d):
    n=len(U); L=0.0; G=[np.zeros((d,U[b].shape[1])) for b in range(n)]
    for b in range(n):
        c=(b+1)%n
        M=U[b].T@U[c]
        L+=np.sum(M*M)
        G[b]+=U[c]@M.T
        G[c]+=U[b]@M
    return L,G
def optimize(d,ranks,iters=1500,restarts=8,lr=0.15,seed=0):
    best=(1e9,None)
    for rr in range(restarts):
        g=np.random.default_rng(seed*1000+rr)
        U=[]
        for r in ranks:
            if r==0: U.append(np.zeros((d,0)))
            else:
                A=g.normal(size=(d,r)); Q,_=np.linalg.qr(A); U.append(Q[:,:r])
        # adam
        m=[np.zeros_like(x) for x in U]; v=[np.zeros_like(x) for x in U]
        for it in range(iters):
            L,G=loss_and_grad(U,d)
            for b in range(len(U)):
                if U[b].shape[1]==0: continue
                gb=G[b]
                St=U[b].T@gb
                gb=gb-U[b]@(0.5*(St+St.T))
                m[b]=0.9*m[b]+0.1*gb; v[b]=0.999*v[b]+0.001*gb*gb
                mh=m[b]/(1-0.9**(it+1)); vh=v[b]/(1-0.999**(it+1))
                Unew=U[b]-lr*mh/(np.sqrt(vh)+1e-12)
                Q,R=np.linalg.qr(Unew); U[b]=Q[:,:U[b].shape[1]]
            if L<best[0]: best=(L,[x.copy() for x in U])
            if L<1e-24: break
        if best[0]<1e-20: break
    return best
if __name__=="__main__":
    # quick targeted: C7 d=2..6, sum > 3d patterns
    for d in [2,3,4,5]:
        maxsum=3*d
        print("=== d",d)
        # enumerate canonical patterns with sum>3d (only small excess 1..3 first)
        pats=set()
        for r in itertools.product(range(d+1),repeat=7):
            if sum(r)<=3*d: continue
            # canonical rotation (avoid relabeling dihedral just rotation)
            rots=[r[i:]+r[:i] for i in range(7)]
            pats.add(min(rots))
        pats=sorted(pats, key=lambda r:(sum(r),r))
        print("num patterns sum>3d:",len(pats),"sums:",sorted(set(sum(r) for r in pats)))
        # test only lowest excess patterns first
        tested=0
        for r in pats:
            if sum(r)>3*d+1 and tested>8: break
            L,U=optimize(d,r,iters=500,restarts=3,lr=0.1,seed=hash(r)%1000)
            tested+=1
            print(" d=%d ranks=%s sum=%d best_loss=%.3e"%(d,r,sum(r),L))
            if L<1e-14:
                print("  FEASIBLE >3d:",d,r)
                break
