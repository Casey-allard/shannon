import numpy as np, time
from scipy.optimize import minimize
from scipy.special import logsumexp

def dft_unitary(q):
    x=np.arange(q)[:,None]; xi=np.arange(q)[None,:]
    return np.exp(2j*np.pi*x*xi/q)/np.sqrt(q)

def build_KL(q, alpha, n):
    lam=np.array([1+2*alpha*np.cos(2*np.pi*k/q) for k in range(q)])
    neg=set(np.where(lam<-1e-14)[0].tolist())
    lams=lam if n==1 else np.kron(lam,lam)
    w3=np.array([1 if k in neg else 0 for k in range(q)]) if n==1 else np.array([(i in neg)+(j in neg) for i in range(q) for j in range(q)])
    U=dft_unitary(q); Uf=U if n==1 else np.kron(U,U)
    lp=np.where(w3%2==0,np.maximum(lams,0),0.0); lm=np.where(w3%2==1,np.maximum(-lams,0),0.0)
    return np.real((Uf*lp[None,:])@Uf.conj().T), np.real((Uf*lm[None,:])@Uf.conj().T)

def psi_beta(g, Kp, beta):
    m=len(g); one=np.ones(m); c=np.sqrt(beta)*g
    fun=lambda s: -(beta*(one@s)+c@s-0.5*beta*(s@(Kp@s)))
    jac=lambda s: -(beta*one+c-beta*(Kp@s))
    r=minimize(fun,np.full(m,1.0/3),jac=jac,method='L-BFGS-B',bounds=[(0,1)]*m,options={'ftol':1e-14,'gtol':1e-12,'maxiter':2000})
    return -r.fun

if __name__=='__main__':
    rng=np.random.default_rng(11)
    for n in [1,2]:
        Kp,Km=build_KL(7,1.0,n)
        w,v=np.linalg.eigh(Km); pos=w>1e-12; B=v[:,pos]*np.sqrt(w[pos])[None,:]; rk=pos.sum()
        M=4000
        Z=rng.standard_normal((M,rk)); G=Z@B.T
        print('=== n',n,'rank K-',rk,'1/E',[3,10][n-1],'2D',[7/3,49/9][n-1],'===', flush=True)
        for beta in [0.05,0.1,0.2,0.5,1,2,3,5,7,10,15,20,30,50,100]:
            vals=np.array([psi_beta(G[i],Kp,beta) for i in range(M)])
            A=2.0/beta*(logsumexp(vals)-np.log(M)); Q=2.0/beta*vals.mean()
            print('beta=%6.2f A=%9.3f Q=%9.3f gap=%8.4f  (A bound 1/E=%s)'%(beta,A,Q,(A-Q)/(2*n),[3,10][n-1]), flush=True)
