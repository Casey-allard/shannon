import numpy as np, math, json
u1 = 1/(2*math.cos(math.pi/7)); th = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
A = np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wrod(s): return np.eye(7)+s*A
def ent(p): q=p[p>0]; return float(-(q*np.log(q)).sum())
def proj_simplex(v):
    v=np.asarray(v,float); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
def applyW(p,s,n):
    q=p.reshape((7,)*n); W=Wrod(s)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def applydW(p,s,n):
    q0=p.reshape((7,)*n); W=Wrod(s); acc=0.0
    for j in range(n):
        q=q0
        for ax in range(n):
            M = A if ax==j else W
            q=np.tensordot(M,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
        acc=acc+float(np.sum(q0*q))
    return acc
def minquad(p,s,n,iters=300000):
    eta=1.0/(2*(1+2*s)**n); y=p.copy(); t=1.0
    for it in range(iters):
        gy=applyW(y,s,n); pn=proj_simplex(y-eta*(2*gy)); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
    return p,it
def kkt(p,s,n):
    Wp=applyW(p,s,n); m=float(p@Wp)
    supp=p>1e-12
    v=float(np.abs(2*Wp[supp]-2*m).max()) if supp.any() else 0.0
    v=max(v,float(max(0.0,(2*m-2*Wp).max())))
    return m,v
p1=np.load('../../phase0/information-theory/q1_p1.npy').ravel()
p2=np.load('../../phase0/information-theory/p2star.npy').ravel()
p3=np.load('../../phase0/information-theory/p3_best.npy').ravel()
p0={1:p1.copy(),2:p2.copy(),3:p3.copy(),4:np.kron(p2,p2)}
ss=[u1,0.56,0.58,0.60,0.62]
store={}
for n in [1,2,3,4]:
    p=p0[n].copy()
    for s in ss:
        p,it=minquad(p,s,n)
        m,v=kkt(p,s,n); H=ent(p); D=(H+math.log(m))/n; lam=s*applydW(p,s,n)/m/n
        store['p%d_%.6f'%(n,s)]=p.copy()
        store['v%d_%.6f'%(n,s)]=[m,H,D,lam,v]
        print('n=%d s=%.6f m=%.12f D=%.8f lam=%.8f kkt=%.1e it=%d'%(n,s,m,D,lam,v,it), flush=True)
np.savez('minimizers_grid.npz', **store)