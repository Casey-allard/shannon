import numpy as np, json, time
from scipy.optimize import minimize

def dft_unitary(q):
    x = np.arange(q)[:,None]; xi = np.arange(q)[None,:]
    return np.exp(2j*np.pi*x*xi/q)/np.sqrt(q)

def build_KL(q, alpha, n):
    lam = np.array([1 + 2*alpha*np.cos(2*np.pi*k/q) for k in range(q)])
    negmodes = set(np.where(lam < -1e-14)[0].tolist())
    if n == 1:
        lams = lam; w3 = np.array([1 if k in negmodes else 0 for k in range(q)])
    else:
        lams = np.kron(np.kron(lam,lam),lam) if n==3 else np.kron(lam,lam)
        w3 = np.array([sum(1 for kk in tup if kk in negmodes) for tup in np.ndindex(*([q]*n))])
    U = dft_unitary(q)
    Uf = U.copy()
    for _ in range(n-1): Uf = np.kron(Uf, U)
    lp = np.where(w3%2==0, np.maximum(lams,0), 0.0)
    lm = np.where(w3%2==1, np.maximum(-lams,0), 0.0)
    Kp = np.real((Uf*lp[None,:]) @ Uf.conj().T)
    Km = np.real((Uf*lm[None,:]) @ Uf.conj().T)
    return Kp, Km

def D_of(Kp, seed=0):
    m = Kp.shape[0]
    fun = lambda s: -(s.sum() - 0.5*s@(Kp@s)); jac = lambda s: -(1.0 - Kp@s)
    rng = np.random.default_rng(seed)
    starts=[np.full(m,0.5), np.full(m,0.2), np.full(m,1/3), rng.random(m), rng.random(m)]
    best=-1e9; bs=None
    for s0 in starts:
        r=minimize(fun,s0,jac=jac,method='L-BFGS-B',bounds=[(0,1)]*m,options={'ftol':1e-15,'gtol':1e-13,'maxiter':5000})
        if -r.fun>best: best=-r.fun; bs=r.x.copy()
    return best, bs

if __name__=='__main__':
    u1=1/(2*np.cos(np.pi/7))
    out={}
    for a in [u1,0.6,0.65,0.7,0.75,0.8,0.9,1.0]:
        for n in [1,2]:
            Kp,Km=build_KL(7,a,n); D,bs=D_of(Kp)
            one1=float(np.ones(Kp.shape[0])@Kp@np.ones(Kp.shape[0]))
            print(f'alpha={a:.6f} n={n}: D={D:.8f} 1TKp1={one1:.4f} uniformD={Kp.shape[0]**2/(2*one1):.8f} maxsig={bs.min():.4f}..{bs.max():.4f}', flush=True)
    t0=time.time()
    Kp3,Km3=build_KL(7,1.0,3); D3,bs3=D_of(Kp3, seed=3)
    one13=float(np.ones(343)@Kp3@np.ones(343))
    print(f'C7 alpha=1 n=3: D={D3:.8f} 1TKp1={one13:.4f} uniformD={343**2/(2*one13):.8f} t={time.time()-t0:.1f} sigmean={bs3.mean():.4f}', flush=True)
    gap3=(1/6)*(33-2*D3)
    print('gap3', gap3)
    # C5 controls at alpha=1
    for n in [1,2]:
        Kp,Km=build_KL(5,1.0,n); D,_=D_of(Kp); print(f'C5 a=1 n={n} D={D:.8f} 2D={2*D:.6f} 1/E={2 if n==1 else 5}')
