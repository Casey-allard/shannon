import numpy as np, time
from scipy.optimize import minimize
from numpy.polynomial.hermite import hermgauss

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
    r=minimize(fun,np.full(m,1.0/3),jac=jac,method='L-BFGS-B',bounds=[(0,1)]*m,options={'ftol':1e-15,'gtol':1e-13,'maxiter':3000})
    return -r.fun

if __name__=='__main__':
    n=1; Kp,Km=build_KL(7,1.0,n)
    w,v=np.linalg.eigh(Km); pos=w>1e-12; B=v[:,pos]*np.sqrt(w[pos])[None,:]
    print('rank Km',pos.sum(),'eig',w[pos])
    for nq in [30,50,80]:
        x,wts=hermgauss(nq); xs=np.sqrt(2)*x; ws=wts/np.sqrt(np.pi)
        print('--- quadrature',nq,'x',nq,'---')
        for beta in [0.05,0.1,0.2,0.5,1,2,5,10,20,50,100,300,1000]:
            V=np.empty((nq,nq))
            for i in range(nq):
                z2=xs[i]
                for j in range(nq):
                    g=B@np.array([xs[j],z2])
                    V[i,j]=psi_beta(g,Kp,beta)
            e=np.exp(V-V.max()); Z=V.max()+np.log((ws[:,None]*ws[None,:]*e).sum())
            A=2.0/beta*Z; Q=2.0/beta*(ws[:,None]*ws[None,:]*V).sum()
            print('beta=%7.2f A=%9.4f Q=%9.4f gap=%8.4f'%(beta,A,Q,(A-Q)/(2*n)))
        if nq==80: break
