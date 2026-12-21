import numpy as np, time
import r2lib as L, _proto_polish as P
M=L.M; NV=L.NV

def psd_single(A):
    H=0.5*(A+A.conj().T); w,V=np.linalg.eigh(H); return (V*np.maximum(w,0.0))@V.conj().T

def proj_free(X, iters=5):
    m,r,_=X.shape[0],X.shape[-1],X.shape[-1]
    for _ in range(iters):
        X=P.psd_proj(X)
        sums=X.sum(axis=1)
        rho_raw=sums.mean(axis=0)
        rho_c=psd_single(0.5*(rho_raw+rho_raw.conj().T))
        tr=float(np.trace(rho_c).real)
        if tr<=0: raise ValueError('bad trace')
        rho=rho_c/tr
        X=X/tr
        D=rho[None]-X.sum(axis=1)
        X=X+D[:,None,:,:]/NV
    return X,rho

if __name__=='__main__':
    z=np.load(L.ARRAYS/'gns_norm_d4.npz'); rho0=z['rho']; b=z['betas']
    F,mc,G=P.obj_grad(b)
    print('initial F',F,'mc',mc)
    for alpha in [1,10,100,300,1000]:
        X=b-alpha*G
        t=time.time(); Y,rhop=proj_free(X,iters=5); dt=time.time()-t
        Fp,mcp=P.obj_grad(Y,want_grad=False)
        ev=np.linalg.eigvalsh(0.5*(Y+Y.conj().swapaxes(-1,-2))).min()
        sres=float(np.max(np.abs(Y.sum(axis=1)-rhop[None])))
        print(f'alpha={alpha:g} F={Fp:.4e} dF={Fp-F:.3e} mc={mcp:.4e} min_eig={ev:.2e} sres={sres:.2e} rho_min={np.linalg.eigvalsh(rhop).min():.2e} tr={np.trace(rhop).real:.6f} dt={dt:.2f}')
