#!/usr/bin/env python3
"""r5_mixedlm_sym: D7 wr S2-symmetrised mixed-LM kernel at d=2,k=1.

M21 = L1*Q2 (L=I+u1A on coord1, Q=I+A on coord2); M12 = Q1*L2; Msym=(M21+M12)/2.
Msym is D7 wr S2-invariant, valid kernel (diag 1, 0 on non-edges). Min over p in Delta
is attained at a type-symmetric p (convexity) -> 10-dim QP.
"""
import numpy as np, math, json, os, sys
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from r5_oa_ceiling import load, THETA

u1=1.0/(2*math.cos(math.pi/7))
pts=[(a,b) for a in range(7) for b in range(7)]
def circ(d): return min(d%7,(7-d)%7)
Lc=np.zeros((7,7)); Qc=np.zeros((7,7))
for a in range(7):
    for b in range(7):
        d=circ(a-b)
        Lc[a,b]=1.0 if d==0 else (u1 if d==1 else 0.0)
        Qc[a,b]=1.0 if d==0 else (1.0 if d==1 else 0.0)
M21=np.zeros((49,49)); M12=np.zeros((49,49))
for i,(x1,x2) in enumerate(pts):
    for j,(y1,y2) in enumerate(pts):
        M21[i,j]=Lc[x1,y1]*Qc[x2,y2]
        M12[i,j]=Qc[x1,y1]*Lc[x2,y2]
Msym=(M21+M12)/2
print('diag',Msym.diagonal().min(),Msym.diagonal().max())
# validity: zero on non-edges
bad=0
for i,(x1,x2) in enumerate(pts):
    for j,(y1,y2) in enumerate(pts):
        if i==j: continue
        edge=(circ(x1-y1)<=1 and circ(x2-y2)<=1)
        if not edge and abs(Msym[i,j])>1e-12: bad+=1
print('nonedge nonzero',bad, 'edge vals sample', Msym[0,1], Msym[0,7], Msym[0,8])
D=load(); ty=D['ty']; N=D['N']
tidx=[]
for (a,b) in pts:
    c=[0]*4; c[min(a,7-a)]+=1; c[min(b,7-b)]+=1
    tidx.append(ty.index(tuple(c)))
# type-invariance check
K=np.zeros(10)
for i in range(49): K[tidx[i]]=Msym[0,i]
err=0
for i in range(49):
    for j in range(49):
        d0=(pts[j][0]-pts[i][0])%7; d1=(pts[j][1]-pts[i][1])%7
        c=[0]*4
        c[min(d0,7-d0)]+=1; c[min(d1,7-d1)]+=1
        err=max(err,abs(Msym[i,j]-K[ty.index(tuple(c))]))
print('type-inv invariance err',err)
# type-symmetric QP: p_x = y[tidx[x]], sum N_t y_t=1
def val(y):
    p=np.array([y[tidx[i]] for i in range(49)])
    return float(p@Msym@p)
def fw(z):
    y=np.exp(z-z.max()); y/= (N*y).sum(); return val(y)
rng=np.random.default_rng(0); best=1e9; bz=None
for _ in range(200):
    z=np.log(rng.dirichlet(np.ones(10))+1e-12)
    r=minimize(fw,z,method='Nelder-Mead',options={'maxiter':3000,'xatol':1e-10,'fatol':1e-14})
    if r.fun<best: best=r.fun; bz=r.x
print('type-sym min Msym',best,'1/min =',1/best, ' alpha=10, Psi21=10.317667')
y=np.exp(bz-bz.max()); y/=(N*y).sum(); print('y',np.round(y,4))
# also check via support enumeration on the 10-dim quadratic over simplex y (N-weighted)
# brute all supports (2^10=1024) solve KKT for min of y^T (N diag?) ... do simple check with scipy SLSQP
from scipy.optimize import minimize as mn
def obj(y): return val(y)
cons={'type':'eq','fun':lambda y: (N*y).sum()-1}
res=mn(obj,np.ones(10)/N.sum(),method='SLSQP',bounds=[(0,None)]*10,constraints=cons,options={'ftol':1e-14,'maxiter':1000})
print('SLSQP',res.fun,1/res.fun if res.fun>0 else None,flush=True)
# LP-implied identity <a,K>=1?
from scipy.optimize import linprog
phi=D['phi']; i0=D['i0']; em=D['em']; Drows=[m for m in range(10) if m!=i0]
bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(10)]
rmin=linprog(K,A_ub=-phi[Drows],b_ub=np.zeros(9),A_eq=np.eye(10)[i0][None,:],b_eq=np.array([1.0]),bounds=bounds,method='highs')
rmax=linprog(-K,A_ub=-phi[Drows],b_ub=np.zeros(9),A_eq=np.eye(10)[i0][None,:],b_eq=np.array([1.0]),bounds=bounds,method='highs')
print('LP min/max of <a,K_sym>:',float(rmin.fun),float(-rmax.fun))
json.dump(dict(type_sym_min=float(best),inverse=float(1/best),K_sym=K.tolist(),
               LPmin=float(rmin.fun),LPmax=float(-rmax.fun),type_inv_err=float(err)),
          open(os.path.join(HERE,'results','r5_mixedlm_sym.json'),'w'),indent=1)