import numpy as np, time
from scipy.optimize import minimize
from scipy.special import logsumexp

def dft_unitary(q):
    x = np.arange(q)[:,None]; xi = np.arange(q)[None,:]
    return np.exp(2j*np.pi*x*xi/q)/np.sqrt(q)

def build_KL(q, alpha, n):
    lam = np.array([1 + 2*alpha*np.cos(2*np.pi*k/q) for k in range(q)])
    neg=set(np.where(lam<-1e-14)[0].tolist())
    lams = lam if n==1 else np.kron(lam,lam)
    w3 = np.array([1 if k in neg else 0 for k in range(q)]) if n==1 else np.array([(i in neg)+(j in neg) for i in range(q) for j in range(q)])
    U=dft_unitary(q); Uf=U if n==1 else np.kron(U,U)
    lp=np.where(w3%2==0,np.maximum(lams,0),0.0); lm=np.where(w3%2==1,np.maximum(-lams,0),0.0)
    return np.real((Uf*lp[None,:])@Uf.conj().T), np.real((Uf*lm[None,:])@Uf.conj().T)

def psi_beta(g, Kp, beta, s0=None):
    c = np.sqrt(beta) * g
    m=len(c); one=np.ones(m)
    fun=lambda s: -(beta*(one@s) + c@s - 0.5*beta*(s@(Kp@s)))
    jac=lambda s: -(beta*one + c - beta*(Kp@s))
    if s0 is None: s0=np.full(m,1.0/min(3.0,m/4))
    r=minimize(fun,s0,jac=jac,method='L-BFGS-B',bounds=[(0,1)]*m,options={'ftol':1e-14,'gtol':1e-12,'maxiter':3000})
    return -r.fun

if __name__=='__main__':
    rng=np.random.default_rng(2024)
    q,n,alpha=7,2,1.0
    Kp,Km=build_KL(q,alpha,n)
    w,v=np.linalg.eigh(Km); pos=w>1e-12; B=v[:,pos]*np.sqrt(w[pos])[None,:]; rk=pos.sum()
    print('rank K-',rk)
    M=2000
    Z=rng.standard_normal((M,rk))
    G=Z@B.T   # M x 49 samples g
    print('sample g variance per coord mean',np.mean(G**2,axis=1).mean())
    for beta in [0.1,0.5,1.0,2.0,5.0,10.0,20.0,50.0,100.0,200.0,500.0]:
        t0=time.time(); vals=np.empty(M)
        s0=np.full(49,0.1)
        for i in range(M):
            vals[i]=psi_beta(G[i], Kp, beta, s0)
        # A' = (2/beta) log E e^Psi ; Q' = (2/beta) E Psi
        lme=logsumexp(vals)-np.log(M)
        Aprime=2.0/beta*lme; Qprime=2.0/beta*vals.mean()
        se=np.std(vals,ddof=1)/np.sqrt(M)
        print("beta=%7.1f  A=%10.4f  Q=%10.4f  gap=%8.4f  meanPsi=%10.4f  sdPsi/sqrtM=%8.4f  t=%.1fs" % (beta, Aprime, Qprime, (Aprime-Qprime)/(2*n), vals.mean(), se, time.time()-t0), flush=True)