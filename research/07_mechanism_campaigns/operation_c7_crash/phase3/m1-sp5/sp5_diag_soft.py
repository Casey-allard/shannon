import numpy as np, math, time
u1=1/(2*math.cos(math.pi/7)); sv=0.60
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W=np.eye(7)+sv*A
def tapply(vec,W,n=5):
    q=vec.reshape((7,)*n)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz'); key='%.6f'%sv
p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float); p5=np.kron(np.kron(p1,p2),p2)
m5=float(p5@tapply(p5,W,5)); print('m5',m5)
# local min from earlier (dir1): reconstruct
x=np.load('sp5_locmin_dir1.npy'); S=np.load('sp5_locmin_dir1_S.npy'); q=np.zeros(7**5); q[S]=x; q/=q.sum()
print('q m', float(q@tapply(q,W,5)))
# 1) interpolation
for t in [0,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.0]:
    pt=(1-t)*p5+t*q; print(' t %.2f f %.8f diff %.2e'%(t,float(pt@tapply(pt,W,5)),float(pt@tapply(pt,W,5))-m5))
# 2) softest Hessian eigenvectors
S1=np.where(p1>1e-13)[0]; S2=np.where(p2>1e-13)[0]
Sprod=(S1[:,None,None]*2401 + S2[None,:,None]*49 + S2[None,None,:]).ravel()
W2=np.kron(W,W); H=np.kron(np.kron(W[np.ix_(S1,S1)],W2[np.ix_(S2,S2)]),W2[np.ix_(S2,S2)])
k=H.shape[0]; H1=H.sum(axis=1); s1=H1.sum()
Am=H.copy(); Am-=H1[:,None]/k; Am-=H1[None,:]/k; Am+=s1/(k*k)
w,V=np.linalg.eigh(Am)
print('eig below 0.001:', w[1:6])
for j in [1,2,3]:
    d=np.zeros(7**5); d[Sprod]=V[:,j]
    # find maximal step preserving positivity
    rat=-p5/(d+1e-300); pos=[r for r in rat if r>0]; neg=[r for r in rat if r<0]
    thi=min(pos) if pos else 1e9; tlo=max(neg) if neg else -1e9
    print(' mode',j,'eig %.2e'%w[j],'t range [%.3g,%.3g]'%(tlo,thi))
    for frac in [0.1,0.5,0.9]:
        for t in [frac*thi, frac*tlo]:
            pt=p5+t*d; pt=np.maximum(pt,0); pt/=pt.sum()
            print('   t %.3g f-m %.3e'%(t,float(pt@tapply(pt,W,5))-m5),end='')
    print()