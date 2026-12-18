#!/usr/bin/env python3
"""b01: probe Tseng-Yu integrality (line) + capacity cuts at d=2, M=11."""
import json, math, os, sys, itertools
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask

THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

def data(d):
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty])
    return dict(d=d,ty=ty,N=N,phi=phi,i0=i0,em=em,wt=wt,n=len(ty),K=K)

def tp(v):
    c=[0]*4
    for x in v: c[min(x%7,7-x%7)]+=1
    return tuple(c)

def base_constraints(DD,M):
    n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']
    # equalities: anchor=1, sum a = M
    Aeq=np.zeros((2,n)); beq=np.array([1.0,M])
    Aeq[0,i0]=1.0; Aeq[1,:]=1.0
    A_ub=-phi.copy(); b_ub=np.zeros(n)   # all Delsarte rows incl m=0 (trivial)
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    return Aeq,beq,A_ub,b_ub,bounds

def solve_feas(DD,M,extra_ub=None,extra_b=None):
    n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']
    Aeq=np.zeros((2,n)); beq=np.array([1.0,M]); Aeq[0,i0]=1.0; Aeq[1,:]=1.0
    A_ub=-phi.copy(); b_ub=np.zeros(n)
    if extra_ub is not None and len(extra_ub):
        A_ub=np.vstack([A_ub,extra_ub]); b_ub=np.concatenate([b_ub,extra_b])
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(np.zeros(n),A_ub=A_ub,b_ub=b_ub,A_eq=Aeq,b_eq=beq,bounds=bounds,method='highs')
    return res

if __name__=='__main__':
    d=2; DD=data(d); M=11
    res=solve_feas(DD,M)
    print('base feasible',res.status, res.message)
    a=res.x
    # all lines: brute enumerate W^perp by a vector list
    allv=list(itertools.product(range(7),repeat=d))
    # lines: projective reps
    lines=[]; seen=set()
    for v in allv:
        if v==(0,0): continue
        # normalize
        first=next(x for x in v if x!=0); inv=pow(first,5,7)
        w=tuple((x*inv)%7 for x in v)
        if w in seen: continue
        seen.add(w); lines.append(w)
    print('num lines',len(lines))
    viol=[]
    for w in lines:
        # W=span(w); Wperp = {z: w.z=0}
        kappa=np.zeros(DD['n'])
        cnt={}
        for z in allv:
            if sum(a*b for a,b in zip(w,z))%7==0:
                tt=tp(z); cnt[tt]=cnt.get(tt,0)+1
        for t,c in cnt.items(): kappa[DD['ty'].index(t)]=c/DD['N'][DD['ty'].index(t)]
        lhs=float(kappa@a); r=M%7; rho=r*(7-r)
        rhs=(M*M+rho)/(M*7)
        if lhs<rhs-1e-9: viol.append((w,lhs,rhs))
        print('line',w,'lhs',round(lhs,4),'rhs',round(rhs,4),'ok' if lhs>=rhs-1e-9 else 'VIOLATED')
    print('violations:',len(viol))
    # capacity s=1 U=alpha_1=3
    s=1; U=3
    lhs=sum(a[i]*(DD['ty'][i][0]/d) for i in range(DD['n']))
    q=M//U; r=M-q*U; Phi=q*U*U+r*r
    print('capacity s=1: lhs',lhs,'rhs',Phi/M,'ok',lhs<=Phi/M+1e-9)
