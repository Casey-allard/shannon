import numpy as np, r2lib as L
M=L.M; NV=L.NV
conf=[(u,v) for u in range(NV) for v in range(NV) if M[u,v]>0]
us=np.array([p[0] for p in conf]); vs=np.array([p[1] for p in conf])

def obj_grad(betas, want_grad=True):
    m=len(betas); r=betas.shape[-1]
    sq = betas @ betas
    F=0.0; maxT=0.0
    sq_us=[sq[i][us] for i in range(m)]
    sq_vs=[sq[i][vs] for i in range(m)]
    for i in range(m):
        for j in range(i+1,m):
            T=np.einsum('kab,kab->k', np.conj(sq_us[i]), sq_vs[j]).real
            # check T>=0
            F += float(T.sum()); maxT=max(maxT,float(T.max()))
    Tmax=maxT
    if not want_grad: return F, np.sqrt(max(0.0,Tmax))
    Ss=[np.tensordot(M, sq[j], axes=([1],[0])) for j in range(m)]
    Stot=sum(Ss)
    G=np.empty_like(betas)
    for i in range(m):
        Q=Stot-Ss[i]
        G[i]=betas[i]@Q + Q@betas[i]
    return F, np.sqrt(max(0.0,Tmax)), G

def psd_proj(A):
    H=0.5*(A+A.conj().swapaxes(-1,-2))
    w,V=np.linalg.eigh(H)
    wp=np.maximum(w,0.0)
    return (V*wp[...,None,:])@V.conj().swapaxes(-1,-2)

def shift_sum(X,rho):
    D=rho[None,:,:]-X.sum(axis=1)
    return X + D[:,None,:,:]/NV

def proj_feas(X,rho,iters=10):
    for _ in range(iters):
        X=psd_proj(X)
        X=shift_sum(X,rho)
    return X

def diagnostics(betas,rho):
    H=0.5*(betas+betas.conj().swapaxes(-1,-2))
    ev=np.linalg.eigvalsh(H)
    sres=float(np.max(np.abs(betas.sum(axis=1)-rho[None,:,:])))
    return float(ev.min()), sres

if __name__=='__main__':
    rng=np.random.default_rng(0)
    for r in [3]:
        m=11
        X=rng.normal(size=(m,NV,r,r))+1j*rng.normal(size=(m,NV,r,r))
        A=0.5*(X+X.conj().swapaxes(-1,-2))
        # make feasible sums PSD rho
        rho_t=np.eye(r)/r
        A=proj_feas(A,rho_t,iters=20)
        F,c,G=obj_grad(A)
        # finite diff on Hermitian perturbation
        eps=1e-6
        for (i,u,a,b) in [(0,0,0,0),(2,5,1,2),(10,48,2,1)]:
            # Hermitian perturb: E_ab + E_ba for a!=b; real
            P=np.zeros((r,r),dtype=complex)
            P[a,b]+=1
            if a!=b: P[b,a]+=1
            A2=A.copy(); A2[i,u]+=eps*P
            F2,_=obj_grad(A2,want_grad=False)
            # dF = Tr(dA G) = eps Tr(P G)
            pred=float(np.trace(P@G[i,u]).real)
            print('fd', (F2-F)/eps,'pred',pred)
        # projection convergence
        print('proj before',diagnostics(A,rho_t),'sum err',float(np.max(np.abs(A.sum(axis=1)-rho_t))))
        print('F',F,'maxcross',c)
