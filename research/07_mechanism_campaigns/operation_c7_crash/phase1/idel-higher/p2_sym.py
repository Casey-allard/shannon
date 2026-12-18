import itertools, math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

Q=7; n=3
allt=list(itertools.product(range(Q),repeat=n))
absv=lambda t: tuple(sorted(min(x,Q-x) for x in t))
types=sorted(set(absv(t) for t in allt))
print("types",len(types),types)
tidx={t:i for i,t in enumerate(types)}
from collections import defaultdict
members=defaultdict(list)
for t in allt: members[absv(t)].append(t)
sizes=np.array([len(members[t]) for t in types])
zero_types=[i for i,t in enumerate(types) if i!=tidx[(0,0,0)] and max(t)<=1]
print("zero types",[types[i] for i in zero_types])

# Fourier sums: for xi type s, F[s][j] = sum_{d: type(d)=j} zeta^{xi.d}
zeta=np.exp(2j*np.pi/Q)
F=np.zeros((len(types),len(types)))
for si,s in enumerate(types):
    xi=next(iter(members[s]))
    for j,t in enumerate(types):
        F[si,j]=sum(zeta**(sum(xi[k]*d[k] for k in range(3))%Q) for d in members[t])
print("F imag max",np.abs(F.imag).max())
F=F.real
# Fourier Nhat for xi of type s: 34*|...|: Nhat = M + sum_{d!=0} N(d) zeta^{xi d} = M + sum_j f_j * (F[s,j] - delta_{type0}) 
# We'll enforce: M + sum_j f_j * F[s,j] - f_0 >= 0 ; f_0=M.
# i.e. M + F[s]@f - M >=0 -> F[s]@f >=0 for s != 0 type; for s=0: F[0]=sizes so sum sizes_j f_j >=0 trivial.
# Because d=0 term contributes f_0=M and xi.0=0. So Nhat=M + sum_{j incl 0} f_j F[s,j] - f0 = sum_j f_j F[s,j].
# Wait for s=0: Nhat(0)=M^2. F[0,j]=size_j; sum_j f_j size_j = total sum over d = M + sum_{d!=0}N(d) = M^2 iff equality.
# For s!=0: Nhat(s)=sum_j f_j F[s,j].
A=[]
for si,s in enumerate(types):
    if s==(0,0,0): continue
    A.append(F[si])
A=np.array(A)

def test(C, eq=False):
    nv=len(types)
    cons=[LinearConstraint(A, 0, np.inf),
          LinearConstraint(sizes.reshape(1,-1), C*C if eq else C*C, C*C if eq else np.inf)]
    lb=np.zeros(nv); ub=np.full(nv,float(C)); lb[tidx[(0,0,0)]]=C; ub[tidx[(0,0,0)]]=C
    for i in zero_types: ub[i]=0
    res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(lb,ub), constraints=cons, options={"time_limit":300})
    print("C",C,"eq",eq,"status",res.status,str(res.message)[:80],flush=True)
    if res.x is not None:
        x=np.round(res.x).astype(int); print(" f=",dict(zip(types,x.tolist())) if res.success else x.tolist())
        print("  sum>=",x@sizes," Nhat min",(A@x).min(), " max",x.max())
        return x
for C in (34,35,36):
    x=test(C,False)
    x2=test(C,True)