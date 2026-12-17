import numpy as np, math, time
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
A=np.zeros((7,7)); [A.__setitem__((i,(i+1)%7),1) for i in range(7)]; [A.__setitem__((i,(i-1)%7),1) for i in range(7)]
def Wrod(s): return np.eye(7)+s*A
def ent(p): q=p[p>0]; return float(-(q*np.log(q)).sum())
def proj_simplex(v):
    v=np.asarray(v,float); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
def applyW(p,s,n):
    q=p.reshape((7,)*n); W=Wrod(s)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def kkt(p,s,n):
    Wp=applyW(p,s,n); m=float(p@Wp); supp=p>1e-12
    return m, float(max(np.abs(2*Wp[supp]-2*m).max(), max(0.0,(2*m-2*Wp).max())))
z=np.load('minimizers_grid.npz')
for s in [u1,0.56,0.60]:
    sa='%.6f'%s
    p1=z['p1_'+sa].ravel(); p2=z['p2_'+sa].ravel()
    p5=np.kron(np.kron(p1,p2),p2)
    m,v=kkt(p5,s,5); H=ent(p5); D=(H+math.log(m))/5
    print('s=%.4f product p5: m=%.12f D=%.8f kkt=%.2e'%(s,m,D,v))
    # run PG to test if it stays / improves
    p=p5.copy(); eta=1.0/(2*(1+2*s)**5); t=1.0; y=p.copy(); t0=time.time()
    for it in range(30000):
        pn=proj_simplex(y-eta*2*applyW(y,s,5)); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-13: p=pn; break
        p=pn; y=yn; t=tn
    m2,v2=kkt(p,s,5); print('  PG it=%d m=%.12f D=%.8f kkt=%.2e time=%.1fs'%(it,m2,(ent(p)+math.log(m2))/5,v2,time.time()-t0))