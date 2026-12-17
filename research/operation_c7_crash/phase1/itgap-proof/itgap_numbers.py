import numpy as np, math, json, time
np.set_printoptions(precision=10, suppress=False)
u1 = 1/(2*math.cos(math.pi/7)); th = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
A = np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wrod(s): return np.eye(7)+s*A
def ent(p):
    q=p[p>0]; return float(-(q*np.log(q)).sum())
def proj_simplex(v):
    v=np.asarray(v,float); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
def applyW(p,s,n):
    q=p.reshape((7,)*n); W=Wrod(s)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def applydW(p,s,n):
    # d/ds W_s^{otimes n} p, sum over one axis with A, rest W
    q0=p.reshape((7,)*n); W=Wrod(s); acc=0.0
    for j in range(n):
        q=q0
        for ax in range(n):
            M = A if ax==j else W
            q=np.tensordot(M,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
        acc=acc+np.tensordot(p.reshape((7,)*n),q,axes=(list(range(n)),list(range(n))))
    return float(acc)
def kktcheck(p,s,n):
    Wp=applyW(p,s,n); m=float(p@Wp); g=2*Wp
    supp=p>1e-12
    viol=0.0
    if supp.any(): viol=max(viol, float(np.abs(g[supp]-2*m).max()))
    viol=max(viol, float(max(0.0,(2*m-g).max())))
    return m, viol, int(supp.sum())
def minquad(p,s,n,iters=200000):
    eta=1.0/(2*(1+2*s)**n); y=p.copy(); t=1.0; p=p.copy()
    for it in range(iters):
        gy=applyW(y,s,n); pn=proj_simplex(y-eta*(2*gy)); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
    return p,it
out={}
# n=1 analytic via direct minimization on simplex with random starts (small, brute via SLSQP-like PG)
# use the known exact phases, but also numeric: build W and PG from p1 at u1
p1=np.load('../../phase0/information-theory/q1_p1.npy').ravel()
p2=np.load('../../phase0/information-theory/p2star.npy').ravel()
p3=np.load('../../phase0/information-theory/p3_best.npy').ravel()
p0s={1:p1.copy(),2:p2.copy(),3:p3.copy()}
p0s[4]=np.kron(p2,p2)
grids={1:np.array([u1,0.56,0.58,0.60,0.62,0.65,0.70,0.80,0.90,1.0]),
       2:np.linspace(u1,1.0,25),
       3:np.linspace(u1,1.0,13),
       4:np.linspace(u1,1.0,9)}
for n in [1,2,3,4]:
    ss=grids[n]; p=p0s[n].copy(); rows=[]
    for s in ss:
        if n==1:
            # PG on 7 dims (may be local; use exact phases for n=1 separately)
            p,it=minquad(p,s,1,iters=20000)
        else:
            p,it=minquad(p,s,n,iters=200000)
        m,viol,ns= kktcheck(p,s,n)
        H=ent(p); D=(H+math.log(m))/n
        dW=applydW(p,s,n); lam=s*dW/m/n
        rows.append(dict(s=float(s),m=float(m),H=float(H),Delta=float(D),Lambda=float(lam),kkt=float(viol),supp=ns,iters=int(it)))
        print('n=%d s=%.6f m=%.12f D=%.8f lam=%.8f kkt=%.2e supp=%d it=%d'%(n,s,m,D,lam,viol,ns,it), flush=True)
    out[n]=rows
    np.save('minimizers_n%d.npy'%n, p)
json.dump(out, open('itgap_numbers_numeric.json','w'), indent=1)