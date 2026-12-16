import numpy as np
from scipy.optimize import minimize

def cycle_W(q, alpha):
    W=np.eye(q)*1.0
    for x in range(q):
        W[x,(x+1)%q]+=alpha; W[x,(x-1)%q]+=alpha
    return W

def proj_simplex(v):
    n=len(v); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,n+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)

def solve_p(W, restarts=80, seed=0, inits=None):
    q=7; L=np.kron(W,W); m=49
    rng=np.random.default_rng(seed)
    starts=[] if inits is None else list(inits)
    starts.append(np.ones(49)/49)
    for _ in range(restarts): starts.append(proj_simplex(rng.random(49)))
    best=np.inf; bestp=None
    for p in starts:
        f=p@(L@p); step=1.0/max(1.0,np.linalg.norm(L,2))
        for it in range(4000):
            g=2*(L@p); pn=proj_simplex(p-step*g); fn=pn@(L@pn)
            if fn<f: p=pn; f=fn; step*=1.2
            else: step*=0.5
            if step<1e-17: break
        if f<best-1e-14: best=f; bestp=p.copy()
    return best, bestp

def cond_decimate(W, p):
    # p is 49-vector over (x,z) [index x*7+z]
    P=p.reshape(7,7)  # P[x,z]
    qx=P.sum(1)      # marginal over x
    # conditional r(z|x) = P[x,z]/qx[x]
    R=P/qx[:,None]
    # W_eff[x,x'] = W[x,x'] * sum_zz' r(z|x) r(z'|x') W[z,z']
    M=R@W@R.T
    Weff=W*M
    return Weff, qx, R

if __name__=='__main__':
    u1=1/(2*np.cos(np.pi/7))
    for s in [u1, 0.6, 0.7, 0.8, 0.9, 1.0]:
        W=cycle_W(7,s)
        e,p=solve_p(W, restarts=30, seed=1)
        P=p.reshape(7,7); qx=P.sum(1)
        print('s=',s,'E2=',e,'1/E=',1/e,'supp siz',np.sum(p>1e-7),'qx',np.round(qx,4))
        Weff,qx,R=cond_decimate(W,p)
        # distance-class weights of Weff (average by cyclic distance)
        wd=np.array([np.mean([Weff[x,(x+d)%7] for x in range(7)]) for d in range(4)])
        wd0=np.array([np.mean([W[x,(x+d)%7] for x in range(7)]) for d in range(4)])
        print('  W class weights', np.round(wd0,4))
        print('  Weff class weights', np.round(wd,6), 'diagstd', np.std(np.diag(Weff)))
        # normalization: scale by diagonal to see couplings
        print('  symmetrized Weff (avg over translations) row0:', np.round(np.array([np.mean([Weff[x,(x+d)%7] for x in range(7)]) for d in range(7)]),4))
