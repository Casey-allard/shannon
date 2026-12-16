#!/usr/bin/env python3
"""r5_mixedlm_cross: type-LP / symmetry cross for mixed-LM at d=2,k=1.

M_{2,1}=L⊗Q (L=I+u1 A, Q=I+A, u1=1/(2cos pi/7)). Its kernel is not D7 wr S2-invariant.
Symmetrise: M_sym=(L⊗Q+Q⊗L)/2 (valid kernel: diag=1, 0 on non-edges).
- min_p p^T M_sym p over the simplex (and over type-symmetric p via 10-dim QP)
- compare with Psi_{2,1}=7+theta=10.317667.
- also: is the identity <a,K_sym>=1 (true for codes, K_sym=type-kernel of M_sym) LP-implied?
"""
import numpy as np, math, json, os, sys, itertools
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from r5_oa_ceiling import load, THETA

u1=1.0/(2*math.cos(math.pi/7))
pts=list(itertools.product(range(7),repeat=2)); idx={p:i for i,p in enumerate(pts)}
def adj(d): return (abs(d)<=1) and d!=0
A=np.zeros((49,49))
for i,x in enumerate(pts):
    for j,y in enumerate(pts):
        if i!=j and adj(x[0]-y[0]) and adj(x[1]-y[1]): A[i,j]=1
# Note: C7^2 adjacency = both coords differ by <=1 and nonzero. (check against definitions)
L=np.eye(49)+u1*A; Q=np.eye(49)+A
M21=np.kron(L.reshape(7,7,7,7), Q.reshape(7,7,7,7)) if False else None
# Build M21 in point index order: coordinate1 factor L, coordinate2 factor Q
L1=np.zeros((49,49)); Q2=np.zeros((49,49))
for i,x in enumerate(pts):
    for j,y in enumerate(pts):
        d0=(x[0]-y[0])%7; d1=(x[1]-y[1])%7
        L1[i,j]= (1 if d0==0 else (u1 if d0 in (1,6) else 0))
        Q2[i,j]= (1 if d1==0 else (1 if d1 in (1,6) else 0))
M21=L1*Q2
Msym=(M21+M21.T)/2
print('diag',Msym.diagonal()[:3],'offnonedge max', np.abs(Msym[(np.abs(np.subtract.outer(np.arange(49),np.arange(49)))>=0)]).max() if False else 'skip')
# check diag=1, M=0 on nonedges: nonedge = not (both coords |d|<=1 and not both 0)
bad=0
for i,x in enumerate(pts):
    for j,y in enumerate(pts):
        if i!=j:
            d0=min((x[0]-y[0])%7,(y[0]-x[0])%7); d1=min((x[1]-y[1])%7,(y[1]-x[1])%7)
            edge=(d0<=1 and d1<=1)
            if not edge and abs(Msym[i,j])>1e-12: bad+=1
print('nonedge nonzero',bad)

# min over full simplex for Msym via projected gradient / support enumeration? use simple projected gradient+multistart
def qmin(M, n=49, restarts=30):
    rng=np.random.default_rng(0); best=1e9; bp=None
    for _ in range(restarts):
        p=rng.dirichlet(np.ones(n))
        # projected gradient descent on simplex
        lr=0.5/ max(1.0, np.linalg.eigvalsh(M)[-1])
        for it in range(2000):
            g=2*M@p
            p=np.maximum(p-lr*g,0)
            if p.sum()==0: break
            p/=p.sum()
        v=float(p@M@p)
        if v<best: best=v; bp=p
    return best,bp
bestM,bp=qmin(M21)
bestS,bps=qmin(Msym)
print('min M21',bestM,'1/min',1/bestM, ' (expect 10.317667)')
print('min Msym',bestS,'1/min',1/bestS, flush=True)
# type-symmetric p: 10 type weights -> p_x = y_t for all x in type t.
# We can minimize p^T Msym p over y>=0, sum N_t y_t = 1 directly (10-dim).
D=load(); ty=D['ty']; N=D['N']
tidx={}
for i,x in enumerate(pts):
    c=[0]*4
    for v in x: c[min(v,7-v)]+=1
    tidx[i]=ty.index(tuple(c))
def f_type(y):
    p=np.zeros(49)
    for i in range(49): p[i]=y[tidx[i]]
    return float(p@Msym@p)
def f_type_full(y):
    # p=np.array([y[t] for t in tidx]); normalize sum p=1 by N weights: use y directly with constraint sum N y =1
    p=np.array([y[tidx[i]] for i in range(49)])
    return float(p@Msym@p)
n=10
def fw(y):
    y=np.exp(y-y.max()); y/= (N*y).sum()  # so sum N y=1
    return f_type_full(y)
rng=np.random.default_rng(1); best=1e9; by=None
for _ in range(100):
    st=np.log(rng.dirichlet(np.ones(10))+1e-12)
    r=minimize(fw,st,method='Nelder-Mead',options={'maxiter':2000,'xatol':1e-10,'fatol':1e-13})
    if r.fun<best: best=r.fun; by=r.x
print('type-symmetric min Msym',best,'1/min',1/best)
# identity <a,K_sym>=1 for codes: K_sym(t)=Msym[i,j] for difference of type t (should be type-invariant?)
# check Msym is type-invariant (depends only on diff type): sample
K=np.zeros(10)
for i in range(49):
    K[tidx[i]]=Msym[0,i]
# verify invariance
err=0
for i in range(49):
    for j in range(49):
        d=(pts[j][0]-pts[i][0])%7, (pts[j][1]-pts[i][1])%7
        c=[0]*4
        for v in d: c[min(v,7-v)]+=1
        err=max(err,abs(Msym[i,j]-K[ty.index(tuple(c))]))
print('type-invariance err',err)
# is <a,K>=1 LP-implied? min/max over P0
DD=load(); phi=DD['phi']; i0=DD['i0']; em=DD['em']
from scipy.optimize import linprog
Drows=[m for m in range(10) if m!=i0]
bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(10)]
E=np.eye(10)[i0][None,:]
rmin=linprog(K,A_ub=-phi[Drows],b_ub=np.zeros(9),A_eq=E,b_eq=np.array([1.0]),bounds=bounds,method='highs')
rmax=linprog(-K,A_ub=-phi[Drows],b_ub=np.zeros(9),A_eq=E,b_eq=np.array([1.0]),bounds=bounds,method='highs')
print('LP min/max of <a,K_sym>:',float(rmin.fun),float(-rmax.fun))
json.dump({'minM21':float(bestM),'minMsym':float(bestS),'min_type_sym':float(best),'K_sym':K.tolist(),
           'LP_min':float(rmin.fun),'LP_max':float(-rmax.fun)},
          open(os.path.join(HERE,'results','r5_mixedlm_cross.json'),'w'),indent=1)