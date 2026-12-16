import numpy as np, json, math

def W(q,s):
    M=np.eye(q)*1.0
    for x in range(q): M[x,(x+1)%q]+=s; M[x,(x-1)%q]+=s
    return M

def proj_simplex(v):
    n=len(v); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,n+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)

def solve(M, restarts=200, seed=0):
    m=M.shape[0]; rng=np.random.default_rng(seed)
    best=np.inf; bp=None
    starts=[np.ones(m)/m]+[proj_simplex(rng.random(m)) for _ in range(restarts)]
    for p in starts:
        f=p@(M@p); step=1.0/max(1.0,np.linalg.norm(M,2))
        for it in range(2000):
            g=2*(M@p); pn=proj_simplex(p-step*g); fn=pn@(M@pn)
            if fn<f: p=pn; f=fn; step*=1.2
            else: step*=0.5
            if step<1e-17: break
        if f<best: best=f; bp=p.copy()
    return best,bp

if __name__=='__main__':
    for q in [7,5]:
        u1=1/(2*math.cos(math.pi/q)); th=q*math.cos(math.pi/q)/(1+math.cos(math.pi/q)) if q%2==1 else q/2
        L=W(q,u1); W1=W(q,1.0)
        M=np.kron(L,W1)
        e,p=solve(M,restarts=250,seed=1)
        print(f'q={q}: min={e:.12f} 1/min={1/e:.12f}  7+theta={q/2+th if False else ( (q+2)/2+th )}  q+theta={q+th:.12f} theta^2={th**2:.12f}  supp={int(np.sum(p>1e-8))}')
        if q==7: print('  compare 7+theta =', 7+th, ' diff=', 1/e-(7+th))
        if q==5: print('  compare 5 =', 5.0, ' diff=', 1/e-5.0)
        top=np.argsort(p)[::-1][:20]; print('  top supp', top.tolist(), np.round(p[top],4).tolist())
