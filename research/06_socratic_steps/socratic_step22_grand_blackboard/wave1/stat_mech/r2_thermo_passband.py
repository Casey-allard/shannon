import numpy as np, json, math

def cycle_W(q, s):
    W=np.eye(q)*1.0
    for x in range(q): W[x,(x+1)%q]+=s; W[x,(x-1)%q]+=s
    return W

def proj_simplex(v):
    n=len(v); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,n+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)

def solve_p(W, restarts=60, seed=0):
    q=W.shape[0]; L=np.kron(W,W)
    rng=np.random.default_rng(seed); best=np.inf; bestp=None
    from scipy.optimize import minimize
    starts=[np.ones(q*q)/(q*q)]+[proj_simplex(rng.random(q*q)) for _ in range(restarts)]
    for p in starts:
        f=p@(L@p); step=1.0/max(1.0,np.linalg.norm(L,2))
        for it in range(3000):
            g=2*(L@p); pn=proj_simplex(p-step*g); fn=pn@(L@pn)
            if fn<f: p=pn; f=fn; step*=1.2
            else: step*=0.5
            if step<1e-16: break
        if f<best: best=f; bestp=p.copy()
    return best,bestp

def to_dist2(p,q=7):
    # p is distribution on Z7^2 -> 2D array
    return p.reshape(q,q)

def dft_mat(q=7):
    x=np.arange(q)[:,None]; xi=np.arange(q)[None,:]
    return np.exp(-2j*np.pi*x*xi/q)

if __name__=='__main__':
    q=7; F=dft_mat(q); F2=np.kron(F,F)
    u1=1/(2*np.cos(np.pi/7)); theta=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
    # h (Lovasz dual, d=1): h(0)=1, h(+-1)=u1, else 0
    h=np.zeros((q,q)); h[0,0]=1.0
    for k in [1,6]: h[0,k]=u1; h[k,0]=u1
    h2=np.kron(h,h)
    hhat=np.array([1+0j]*0)
    # pass-band mask on Z7^2: all (xi1,xi2) with each != 3,4? P_d = all xi in {0,+-1,+-2} = all except {3,4} coords
    Pband=np.ones((q,q),dtype=bool); Pband[3,:]=False; Pband[4,:]=False; Pband[:,3]=False; Pband[:,4]=False
    mask=Pband.ravel()
    rows=[]
    ss=np.concatenate([np.linspace(u1,0.62,10), np.linspace(0.63,1.0,15)])
    for s in ss:
        W=cycle_W(7,s); e,p=solve_p(W,restarts=20,seed=1)
        p2=p.reshape(7,7)
        pHat=F2@p
        pnorm=np.sum(p**2)
        Ppass=float(np.sum(np.abs(pHat[mask])**2)/(7**2*pnorm))
        R=float(p@h2@p/pnorm)
        # conflict Lambda for d=2: (s/(2E)) dE/ds ; compute directly: E=p^T W^2 p; dE/ds = p^T (dW/ds) p... use formula
        # Lambda = s/(n E) * dE/ds ; dE/ds: sum over rows p_i p_j (A⊗W + W⊗A) = 2 p^T (A⊗W) p
        A=np.zeros((7,7)); 
        for x in range(7): A[x,(x+1)%7]=1; A[x,(x-1)%7]=1
        dE=2*p@(np.kron(A,W)@p)
        Lam=s/(2*e)*dE
        # p0 mass: |pHat(0)|^2/(49 pnorm) = p0
        p0=float(np.sum(p)**2/(49*pnorm))
        rows.append(dict(s=float(s), E=float(e), invE=float(1/e), Ppass=Ppass, R=R, Lambda=float(Lam), p0=p0, supp=int(np.sum(p>1e-8))))
        print(f's={s:.4f} 1/E={1/e:.5f} supp={int(np.sum(p>1e-8)):2d} Ppass={Ppass:.5f} R={R:.5f} Lambda={Lam:.4f} p0={p0:.5f}', flush=True)
    json.dump(rows, open('r2_thermo_passband_results.json','w'), indent=1)
