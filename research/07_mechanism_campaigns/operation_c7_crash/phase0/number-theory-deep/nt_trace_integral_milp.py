#!/usr/bin/env python3
"""nt_trace_integral_milp.py -- does the trace quantization T(xi) in Z cut the n=2 C=11 LP point?

T(xi) := sum_{k in {1,2,4}} Nhat(k xi) = Tr_{Q(zeta_7)^+/Q}(|z(xi)|^2) is an INTEGER for every raw code.
We add  T(xi) in Z  and  Q(xi)=(M^2+2T(xi))/7 in Z  to the n=2 Delsarte LP (non-symmetric,
48 real a_d + 8 integer T + 8 integer Q) and ask feasibility at M=11 (and M=10 as control).

Result (HiGHS, <2 s): M=11 FEASIBLE -> trace quantization alone does NOT cut (consistent with
Thm A26.2b).  The returned solution has orbit triples (Nhat(xi),Nhat(2xi),Nhat(4xi)) with zero
entries (impossible when 7 does not divide M) and non-integer e2 -> the *cubic-characteristic*
refinement (e1,e2,e3 in Z, no zero conjugates) is strictly stronger than trace integrality.
"""
import itertools, math
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

n=2; V=list(itertools.product(range(7),repeat=n)); VN=[v for v in V if v!=(0,0)]
Dset={tuple(x%7 for x in d) for d in itertools.product([-1,0,1],repeat=n) if d!=(0,0)}
Didx=[j for j,d in enumerate(VN) if d in Dset]
N0=len(VN)
cosmat=np.zeros((len(V),N0))
for i,xi in enumerate(V):
    for j,d in enumerate(VN):
        cosmat[i,j]=math.cos(2*math.pi*sum(xi[k]*d[k] for k in range(n))/7)
reps=[]; seen=set()
for xi in VN:
    if xi in seen: continue
    o={tuple((k*a)%7 for a in xi) for k in range(1,7)}; seen|=o; reps.append(xi)
TR=np.array([sum(cosmat[V.index(tuple((k*a)%7 for a in xi))] for k in (1,2,4)) for xi in reps])
nR=len(reps)

def solve(M):
    N=N0+2*nR
    rows=[]; lb=[]; ub=[]
    for i in range(len(V)):
        r=np.zeros(N); r[:N0]=-cosmat[i]; rows.append(r); lb.append(-np.inf); ub.append(1.0)
    r=np.zeros(N); r[:N0]=1.0; rows.append(r); lb.append(M-1); ub.append(M-1)
    for i in range(nR):   # z_i = M*(3 + TR_i.a) = T_i
        r=np.zeros(N); r[:N0]=-M*TR[i]; r[N0+i]=1.0; rows.append(r); lb.append(3*M); ub.append(3*M)
    for i in range(nR):   # 7 Q_i - 2 T_i = M^2
        r=np.zeros(N); r[N0+i]=-2.0; r[N0+nR+i]=7.0; rows.append(r); lb.append(M*M); ub.append(M*M)
    A=np.array(rows); integ=np.zeros(N); integ[N0:]=1
    minQ=sum(c*c for c in [M//7+(1 if i<M%7 else 0) for i in range(7)])
    lbv=np.r_[np.zeros(N0), np.zeros(nR), np.full(nR,minQ)]
    ubv=np.r_[np.ones(N0), np.full(nR,M*M), np.full(nR,M*M)]
    for j in Didx: ubv[j]=0.0   # a(d)=0 on the closed neighbourhood D (was missing in a first pass!)
    res=milp(c=np.zeros(N), constraints=LinearConstraint(A,np.array(lb),np.array(ub)),
             integrality=integ, bounds=Bounds(lbv,ubv), options={'time_limit':300})
    return res

for M in (11,10):
    res=solve(M)
    print('M=%d status=%d %s' % (M,res.status,str(res.message)[:80]))
    if res.x is None: continue
    a=res.x[:N0]
    T=res.x[N0:N0+nR]; Q=res.x[N0+nR:]
    print('  T =',[int(round(v)) for v in T]); print('  Q =',[int(round(v)) for v in Q])
    # conjugate triples from a: Nhat(kxi)=M*hat a(kxi)=M*(1+cosmat[kxi].a)
    for xi in reps:
        vals=[M*(1+float(cosmat[V.index(tuple((k*t)%7 for t in xi))]@a)) for k in (1,2,4)]
        e2=vals[0]*vals[1]+vals[1]*vals[2]+vals[2]*vals[0]
        e3=vals[0]*vals[1]*vals[2]
        print('  %s triple %s T=%s e2=%.4f e3=%.4f' % (xi, np.round(vals,3), round(sum(vals),3), e2, e3))
