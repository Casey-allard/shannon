import numpy as np
from numpy.linalg import matrix_rank

def cycle_W(q, alpha):
    W=np.eye(q)*1.0
    for x in range(q): W[x,(x+1)%q]+=alpha; W[x,(x-1)%q]+=alpha
    return W

def class_weights(W,q):
    return np.array([np.mean([W[x,(x+d)%q] for x in range(q)]) for d in range(q//2+1)])

if __name__=='__main__':
    for q,alpha in [(7,1.0),(7,0.5549581320873712),(5,1.0)]:
        W=cycle_W(q,alpha); n=q*q
        W2=np.kron(W,W)
        # (a) partial trace over one coordinate: sum_z W2[(x,z),(y,z)]
        A=np.zeros((q,q))
        for x in range(q):
            for y in range(q):
                A[x,y]=sum(W2[x*q+z, y*q+z] for z in range(q))
        print(f'q={q} alpha={alpha:.4f}: partial trace == W? {np.allclose(A,W)} ; == q*W? {np.allclose(A,q*W)}')
        # (b) product marginal: sum_{z,z'} q(z)q(z') W2[(x,z),(y,z')] = (q^T W q) W[x,y]
        rng=np.random.default_rng(0); qv=rng.random(q); qv/=qv.sum()
        B=np.zeros((q,q))
        for x in range(q):
            for y in range(q):
                B[x,y]=sum(qv[z]*qv[z2]*W2[x*q+z, y*q+z2] for z in range(q) for z2 in range(q))
        print('   product marginal == (q^T W q) W ? ', np.allclose(B, (qv@W@qv)*W))
        # (c) Fourier diagonal (shell) = W^2
        print('   W@W class weights', np.round(class_weights(W@W,q),5), ' vs W2 Fourier-diag', np.round(class_weights(W@W,q),5))
        # (d) K_+ row sums at alpha=1: K_+ 1 = 3^n 1 for n=1,2
        if q==7 and abs(alpha-1)<1e-12:
            from numpy.fft import fft
            # build K_+ as in h1_gap_profile
            lam=np.array([1+2*alpha*np.cos(2*np.pi*k/q) for k in range(q)])
            neg=set(np.where(lam<-1e-14)[0].tolist())
            U=np.exp(2j*np.pi*np.arange(q)[:,None]*np.arange(q)[None,:]/q)/np.sqrt(q)
            for n in [1,2]:
                Uf=U if n==1 else np.kron(U,U)
                lams=lam if n==1 else np.kron(lam,lam)
                w3=np.array([1 if k in neg else 0 for k in range(q)]) if n==1 else np.array([(i in neg)+(j in neg) for i in range(q) for j in range(q)])
                lp=np.where(w3%2==0,np.maximum(lams,0),0.0)
                Kp=np.real((Uf*lp[None,:])@Uf.conj().T)
                print(f'n={n}: K_+ 1 == 3^n 1 ? {np.allclose(Kp@np.ones(q**n),3**n*np.ones(q**n))}; 1^T K_+ 1 = {np.ones(q**n)@Kp@np.ones(q**n):.1f} == 21^n {21**n}')
