import numpy as np, math, time
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def applyW(p,s,n):
    q=p.reshape((7,)*n); W=np.eye(7)+s*A
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
def minquad(p,s,n,iters=2000):
    eta=1.0/(2*(1+2*s)**n); y=p.copy(); t=1.0; p=p.copy()
    for it in range(iters):
        gy=applyW(y,s,n); pn=proj_simplex(y-eta*(2*gy)); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
    return p,it

sg=[u1,0.56,0.57,0.58,0.59,0.60]
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
p1=z['p1_0.554958'].copy(); p2=z['p2_0.554958'].copy()
p5=None
rows=[]
for s in sg:
    # continuations in low dim from previous (start at u1)
    if s==u1:
        q1=z['p1_0.554958'].copy(); q2=z['p2_0.554958'].copy()
    else:
        q1,_=minquad(q1,s,1,20000); q2,_=minquad(q2,s,2,20000)
    p5=np.kron(np.kron(q1,q2),q2).ravel()
    Wp=applyW(p5,s,5); m=float(p5@Wp); supp=p5>1e-12
    kkt=max(np.abs(Wp[supp]-m).max(), max(0.0,(m-Wp).max()))
    # PG from product
    pcur=p5.copy(); 
    for it in range(50):
        gy=applyW(pcur,s,5); pn=proj_simplex(pcur-(1.0/(2*(1+2*s)**5))*2*gy)
        if np.abs(pn-pcur).max()<1e-16: break
        pcur=pn
    vpg=float(pcur@applyW(pcur,s,5))
    # perturbed starts
    rng=np.random.default_rng(int(1000*s))
    best=vpg
    for tr in range(4):
        d=rng.normal(size=7**5); d=d-d.mean(); d/=np.linalg.norm(d)
        p0=p5*(1+0.05*d); p0=np.maximum(p0,0); p0/=p0.sum()
        pt,_=minquad(p0,s,5,300)
        val=float(pt@applyW(pt,s,5)); best=min(best,val)
    H=float(-(p5[p5>0]*np.log(p5[p5>0])).sum())
    print('s %.6f m %.10f kkt %.1e PGdiff %.2e perturbbest %.10f  d %.2e'%(s,m,kkt,vpg-m,best,best-m),flush=True)
    rows.append((s,m,kkt,vpg,best,H))
sm=np.array([r[0] for r in rows]); mm=np.array([r[1] for r in rows])
dv=np.diff(np.log(mm))/np.diff(sm); inc=np.diff(dv)
print('logconc max slope increase',inc.max(),'at',sm[np.argmax(inc)+1])
print('m5 values',mm)

