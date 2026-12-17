import numpy as np, cvxpy as cp, itertools, time, warnings
np.set_printoptions(precision=5, suppress=True)
from reduced_sdp import build_F

d=3; ell=np.array((1,1,3))%7; j=0; g=2
ss=list(itertools.product(range(7),repeat=g)); ns=len(ss)
F=build_F(d)
A=[cp.Variable((7,7),symmetric=True) for _ in range(ns)]
B=[cp.Variable((7,7)) for _ in range(ns)]
cons=[]; psd=[]
for s in range(ns):
    cons.append(B[s]==-B[s].T)
    psd.append(cp.bmat([[A[s],-B[s]],[B[s],A[s]]]) >> 0)
cons.append(sum(cp.trace(A[s]) for s in range(ns))==1)
for dd in F:
    c=int(np.dot(ell,np.array(dd))%7); t=[dd[k] for k in range(d) if k!=j]
    for a in range(7):
        b=(a+c)%7; re=0; im=0
        for si,s in enumerate(ss):
            th=2*np.pi*(sum(s[k]*t[k] for k in range(g))%7)/7
            re=re+np.cos(th)*A[si][a,b]-np.sin(th)*B[si][a,b]
            im=im+np.sin(th)*A[si][a,b]+np.cos(th)*B[si][a,b]
        cons.append(re==0); cons.append(im==0)
p=cp.Problem(cp.Maximize(ns*cp.sum(A[0])), cons+psd)
p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
print('value',p.value,p.status)

# reconstruct Y and X
w=np.exp(2j*np.pi/7)
Av=np.array([a.value for a in A]); Bv=np.array([b.value for b in B])
Ms=np.zeros((ns,7,7),dtype=complex)
for si in range(ns): Ms[si]=Av[si]+1j*Bv[si]
# Y[a,b,t] = 1/ns sum_s M_s[a,b] w^{s.t}
Y=np.zeros((7,7,7,7),dtype=complex)
for a in range(7):
    for b in range(7):
        for t in itertools.product(range(7),repeat=2):
            th=2*np.pi*((ss[0][0]*0 + 0))
            val=sum(Ms[si][a,b]*w**( (ss[si][0]*t[0]+ss[si][1]*t[1])%7 ) for si in range(ns))/ns
            Y[a,b,t[0],t[1]]=val
print('imag Y max',np.abs(Y.imag).max())
Y=Y.real
# build index map x=(a-u1-3u2,u1,u2)
idx=np.zeros((7,7,7),dtype=int)
for a in range(7):
    for u1 in range(7):
        for u2 in range(7):
            x=((a-u1-3*u2)%7,u1,u2); idx[a,u1,u2]=x[0]*49+x[1]*7+x[2]
X=np.zeros((343,343))
for a in range(7):
    for b in range(7):
        for u1 in range(7):
            for u2 in range(7):
                for v1 in range(7):
                    for v2 in range(7):
                        X[idx[a,u1,u2],idx[b,v1,v2]]=Y[a,b,(v1-u1)%7,(v2-u2)%7]
print('trace',np.trace(X),'sum',X.sum(),'mineig',np.linalg.eigvalsh(X).min())
# check edge constraints
bad=0; mx=0
for x in range(343):
    xc=(x//49,(x//7)%7,x%7)
    for dd in F:
        y=((xc[0]+dd[0])%7,(xc[1]+dd[1])%7,(xc[2]+dd[2])%7); yi=y[0]*49+y[1]*7+y[2]
        mx=max(mx,abs(X[x,yi]))
        if abs(X[x,yi])>1e-7: bad+=1
print('edge max',mx,'bad count',bad, 'F size',len(F))
print('sum from Y check', X.sum()/ns, np.sum(Av[0]))