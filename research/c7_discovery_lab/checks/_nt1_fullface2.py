
import itertools, numpy as np
from scipy.optimize import linprog
V=[(i,j) for i in range(7) for j in range(7)]
z=np.exp(2j*np.pi/7)
D=[tuple(k%7 for k in d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0)]
idx={v:i for i,v in enumerate(V)}
M=np.array([[z**(xi[0]*d[0]+xi[1]*d[1]) for d in V] for xi in V])
Aeq=np.zeros((9,49)); beq=np.zeros(9); Aeq[0,idx[(0,0)]]=1; beq[0]=1
for r,d in enumerate(D): Aeq[r+1,idx[d]]=1
# careful: use np.vstack
Aub=np.vstack([-M.real, -M.imag]); bub=np.zeros(98)
c=np.ones(49)
res=linprog(-c,A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*49,method='highs')
opt=-res.fun; print('opt',opt)
rng=np.random.default_rng(0); pts=[]
for k in range(60):
    obj=rng.normal(size=49)
    rr=linprog(-obj,A_ub=Aub,b_ub=bub,A_eq=np.vstack([Aeq,c]),b_eq=np.r_[beq,opt],bounds=[(0,None)]*49,method='highs')
    if rr.success: pts.append(rr.x)
P=np.array(pts); print('points',len(P),'affine rank',np.linalg.matrix_rank(P-P.mean(0),tol=1e-6))
# constrained symmetric subspace solutions only?
print('symmetry violation max', max(abs(p[idx[d]]-p[idx[((-d[0])%7,(-d[1])%7)]]) for p in P[:20] for d in V if d!=(0,0)))
print('mean symmetry violation', np.mean([abs(p[idx[d]]-p[idx[((-d[0])%7,(-d[1])%7)]]) for p in P for d in V if d!=(0,0)]))
# dual support
s=res.ineqlin.marginals
nz=np.where(s<-1e-9)[0]; print('dual active count',len(nz), [V[i%49] for i in nz])
# active Fourier zero rows from dual in this solution?
print('residual mineq', np.sum(res.ineqlin.residual>1e-8), 'resid of fourier real and imag', np.sum(res.ineqlin.residual[:49]>1e-8),np.sum(res.ineqlin.residual[49:]>1e-8))