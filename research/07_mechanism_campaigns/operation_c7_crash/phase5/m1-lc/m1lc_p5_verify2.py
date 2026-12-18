import numpy as np, math
u1=1/(2*math.cos(math.pi/7))
base='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-sp5/'
for name in ['dir1','sparse500']:
    S=np.load(base+'sp5_locmin_%s_S.npy'%name); v=np.load(base+'sp5_locmin_%s.npy'%name); p=v/v.sum()
    dg=np.array(np.unravel_index(S,(7,)*5)).T
    d=np.abs(dg[:,None,:]-dg[None,:,:]); d=np.minimum(d,7-d)
    mask=(d<=1).all(2); a5=(d==1).sum(2); W=np.where(mask,0.6**a5,0.0)
    m=float(p@W@p); Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a5).sum()); E2=float((Q*a5*a5).sum()); Var=E2-E*E
    h=(W*a5)@p/m; u=h-E; varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    r=a5-h[:,None]-h[None,:]+E; vr=float((Q*r*r).sum())
    rho=Kuu/varh; delta=vr-E
    print(name,'Var %.5f vr %.5f idcheck %.2e rho %.4f delta %.5f 2varh %.5f delta<=2varh %s  CSratio %.3f'%(
        Var,vr,Var-(2*varh-2*Kuu+vr),rho,delta,2*varh,delta<=2*varh,2*varh*varh/( (2*varh-2*Kuu+vr-E)*Kuu)))
# n=3 u1 KKT corrected
rng=np.random.default_rng(5); N=343
dg=np.array(np.unravel_index(np.arange(N),(7,7,7))).T
a3=np.zeros((N,N),dtype=np.int8)
for i in range(N):
    d=np.abs(dg-dg[i]); d=np.minimum(d,7-d); a3[i]=np.sum(d==1,axis=1)
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W3=np.kron(np.kron(np.eye(7)+u1*A,np.eye(7)+u1*A),np.eye(7)+u1*A)
def proj(v):
    uu=np.sort(v)[::-1]; css=np.cumsum(uu); rho=np.nonzero(uu*np.arange(1,len(uu)+1)>css-1)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
def apply3(p,s):
    q=p.reshape(7,7,7); W=np.eye(7)+s*A
    for ax in range(3):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def fista(s,p0,iters=1000):
    lam=(1+2*s)**3; eta=1/(2*lam); p=p0.copy(); y=p.copy(); t=1.0
    for it in range(iters):
        gy=apply3(y,s); pn=proj(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
    return p
mne=1e9; mdelta=1e9; mxrho=0; cnt=0
for t in range(20):
    p0=rng.dirichlet(np.ones(343)*(0.3 if t%2 else 1.0)); p=fista(u1,p0); Wp=apply3(p,u1); m=float(p@Wp); supp=p>1e-11
    kkt=max(np.abs(Wp[supp]-m).max(), max(0.0,(m-Wp).max()))
    if kkt<1e-8:
        cnt+=1; Q=(p[:,None]*p[None,:]*W3)/m
        E=float((Q*a3).sum()); E2=float((Q*a3*a3).sum()); Var=E2-E*E
        h=(W3*a3)@p/m; u=h-E; varh=float(p@(u*u)); Kuu=float((p*u)@(W3@(p*u)))/m
        r=a3-h[:,None]-h[None,:]+E; vr=float((Q*r*r).sum())
        mne=min(mne,E-vr); mdelta=min(mdelta,2*varh-(vr-E)); mxrho=max(mxrho,Kuu/varh)
print('n3 u1 KKT count',cnt,'max rho %.4f min E-vr %.4f min(2varh-delta) %.4f'%(mxrho,mne,mdelta))
