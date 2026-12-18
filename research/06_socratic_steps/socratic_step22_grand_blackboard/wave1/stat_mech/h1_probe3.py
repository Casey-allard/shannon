import numpy as np
from scipy.optimize import minimize

def cycle_W(q, alpha):
    W = np.eye(q)*1.0
    for x in range(q):
        W[x,(x+1)%q] += alpha; W[x,(x-1)%q] += alpha
    return W

def proj_simplex(v):
    n=len(v); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,n+1) > (css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)

def E_pg(q, alpha, n, restarts=60, seed=0):
    W=cycle_W(q,alpha); L=np.kron(W,W) if n==2 else W.copy(); m=q**n
    rng=np.random.default_rng(seed); best=np.inf; bestp=None
    starts=[np.ones(m)/m]
    for _ in range(restarts): starts.append(proj_simplex(rng.random(m)))
    for p in starts:
        f=p@(L@p); step=1.0/max(1,np.linalg.norm(L,2))
        for it in range(5000):
            g=2*(L@p); pn=proj_simplex(p-step*g); fn=pn@(L@pn)
            if fn<f: p=pn; f=fn; step*=1.2
            else: step*=0.5
            if step<1e-16: break
        if f<best: best=f; bestp=p.copy()
    return best, bestp

if __name__=='__main__':
    u1=1/(2*np.cos(np.pi/7))
    for a in [u1,0.6,0.65,0.7,0.75,0.8,0.9,1.0]:
        e1,_=E_pg(7,a,1); e2,p2=E_pg(7,a,2)
        print(f'alpha={a:.6f} E1={e1:.9f} E2={e2:.9f} 1/E1={1/e1:.6f} 1/E2={1/e2:.6f} formula2={9+4/(1+a)**2:.6f} supp={np.sum(p2>1e-8)}')
    print('C5:')
    for a in [0.5,0.6180339887,0.8,1.0]:
        e1,_=E_pg(5,a,1); e2,_=E_pg(5,a,2)
        print(f'alpha={a:.6f} E1={e1:.9f} E2={e2:.9f} 1/E1={1/e1:.6f} 1/E2={1/e2:.6f}')
