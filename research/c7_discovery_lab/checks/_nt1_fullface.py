
import itertools, numpy as np
from scipy.optimize import linprog

V=[(i,j) for i in range(7) for j in range(7)]
z=np.exp(2j*np.pi/7)
D=[tuple(k%7 for k in d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0)]
idx={v:i for i,v in enumerate(V)}
M=np.array([[z**(xi[0]*d[0]+xi[1]*d[1]) for d in V] for xi in V])
# full LP: constraints Re>=0 and Im>=0 both (relaxation), and nonneg a>=0, a0=1, D zero.
# Try formulation A: Re>=0 and Im=0.
for form in ['A','B']:
    Aeq=np.zeros((1+8,49)); beq=np.zeros(9)
    Aeq[0,idx[(0,0)]]=1; beq[0]=1
    for r,d in enumerate(D): Aeq[r+1,idx[d]]=1
    if form=='A':
        Aub=np.vstack([-M.real, -M.imag]); bub=np.zeros(98)
    else:
        # both >=0 only (nonsensical but check)
        Aub=np.vstack([-M.real, -M.imag]); bub=np.zeros(98)
    c=np.ones(49)
    res=linprog(-c,A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*49,method='highs')
    print(form,'success',res.success,'val',-res.fun if res.success else None)
    if res.success:
        print('  distinct a orbit rank? ', )
        print('  nz dual real', np.sum(res.ineqlin.marginals[:49]<-1e-8),'nz dual imag',np.sum(res.ineqlin.marginals[49:]<-1e-8))
