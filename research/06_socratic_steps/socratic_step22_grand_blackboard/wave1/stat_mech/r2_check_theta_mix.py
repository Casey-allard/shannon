import numpy as np, math, time

def W(q,s):
    M=np.eye(q)*1.0
    for x in range(q): M[x,(x+1)%q]+=s; M[x,(x-1)%q]+=s
    return M

def proj_simplex(v):
    n=len(v); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,n+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)

def solve(M, restarts=40, iters=1500, seed=0):
    m=M.shape[0]; rng=np.random.default_rng(seed); best=np.inf; bp=None
    starts=[np.ones(m)/m]+[proj_simplex(rng.random(m)) for _ in range(restarts)]
    for p in starts:
        f=p@(M@p); step=1.0/max(1.0,np.linalg.norm(M,2))
        for it in range(iters):
            g=2*(M@p); pn=proj_simplex(p-step*g); fn=pn@(M@pn)
            if fn<f: p=pn; f=fn; step*=1.2
            else: step*=0.5
            if step<1e-17: break
        if f<best: best=f; bp=p.copy()
    return best,bp

if __name__=='__main__':
    u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    for (d,k,rep) in [(3,1,3.262473),(3,2,3.217794),(4,2,3.251156),(5,3,3.263354)]:
        t0=time.time()
        factors=[W(7,u1)]*(d-k)+[W(7,1.0)]*k
        M=factors[0]
        for F in factors[1:]: M=np.kron(M,F)
        e,p=solve(M,restarts=20,iters=800,seed=1)
        print(f'd={d} k={k}: min={e:.8f} Psi={1/e:.6f} Psi^(1/d)={ (1/e)**(1/d):.6f} reported={rep} diff={(1/e)**(1/d)-rep:+.6f} supp={int(np.sum(p>1e-8))} t={time.time()-t0:.1f}s', flush=True)
