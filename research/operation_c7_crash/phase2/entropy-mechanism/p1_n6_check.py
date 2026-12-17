import numpy as np, math
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
def applyW(p,s,n):
    q=p.reshape((7,)*n); W=np.eye(7)+s*A
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
for s in [u1,0.56,0.58,0.60]:
    p2=z['p2_%.6f'%s].reshape(7,7)
    p6=(np.einsum('ij,kl,mn->ikmjln', p2,p2,p2)).ravel() if False else np.kron(np.kron(p2,p2).ravel(),p2).ravel()
    Wp=applyW(p6,s,6); m=float(p6@Wp); supp=p6>1e-12
    kkt=max(np.abs(Wp[supp]-m).max(), max(0.0,(m-Wp).max()))
    # gradient descent trial
    eta=1.0/(2*(1+2*s)**6); y=p6.copy(); t=1.0; p=p6.copy()
    for it in range(200):
        gy=applyW(y,s,6); pn=proj_simplex(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p); p=pn; y=yn; t=tn
        if it%50==0: print('  s %.4f it %d m %.12f (product m %.12f) d %.3e'%(s,it,float(p@applyW(p,s,6)),m,float(p@applyW(p,s,6))-m),flush=True)
    print('s %.4f product m %.12f kkt %.2e supp %d'%(s,m,kkt,supp.sum()),flush=True)

