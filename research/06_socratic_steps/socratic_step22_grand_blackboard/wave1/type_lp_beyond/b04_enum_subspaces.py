#!/usr/bin/env python3
"""b04: enumerate ALL subspaces of F7^d (d=3,4) and test Tseng-Yu integrality cuts
at M=floor(theta^d).  For each W of dim t: kappa_t(W)=frac of type-t z in W^perp."""
import numpy as np, math, sys, itertools, json, os
from scipy.optimize import linprog
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
import b02_tseng_yu as B

def rref_enum(d, q=7):
    """Enumerate all RREF matrices over F_q (all subspaces), as tuples of rows."""
    out=[]
    def rec(pivots, rows, next_row, next_col):
        # rows: list of current pivot rows (length = #pivots)
        pass
    # standard: choose pivot columns
    from itertools import combinations
    for t in range(1,d+1):
        for piv in combinations(range(d), t):
            # pivot positions: rows i have pivot at piv[i]
            free = [[c for c in range(d) if c not in piv and c>piv[i]] for i in range(t)]
            # entries: row i, column c free for c not in piv and c>piv[i]
            cells=[(i,c) for i in range(t) for c in free[i]]
            for vals in itertools.product(range(q), repeat=len(cells)):
                M=np.zeros((t,d),dtype=int)
                for i,p in enumerate(piv): M[i,p]=1
                for (i,c),v in zip(cells,vals): M[i,c]=v
                out.append(M)
    return out

def nullvecs(M, q=7):
    """all z in F_q^d with M z=0 (brute)."""
    d=M.shape[1]
    Z=np.array(list(itertools.product(range(q),repeat=d)),dtype=int)
    ok=np.all((Z @ M.T)%q==0,axis=1)
    return Z[ok]

def type_index(d):
    from qpsi_lib import types as T
    ty=T(d,4); return ty,{t:i for i,t in enumerate(ty)}

if __name__=='__main__':
    for d in [3,4]:
        DD=B.data(d); ty=DD['ty']; tidx={t:i for i,t in enumerate(ty)}; N=DD['N']; n=DD['n']
        M=int(math.floor(B.THETA**d))
        subs=rref_enum(d)
        print('d',d,'num subspaces',len(subs),'M',M, flush=True)
        # base feasible with all line cuts and capacity
        LR=B.line_cut_matrix(DD); CR,ss,Us=B.capacity_matrix(DD)
        res=B.solve(DD,M,line_rows=LR,cap_rows=CR,cap_ss=ss,cap_Us=Us)
        print(' base feat status',res.status, flush=True)
        a=res.x
        # evaluate all subspace cuts
        rows=[]; metas=[]; best=[]
        for W in subs:
            t=W.shape[0]
            Z=nullvecs(W)
            cnt=np.zeros(n)
            for z in Z:
                tt=tuple([int(sum(1 for x in z if min(x,7-x)==cl)) for cl in range(4)])
                cnt[tidx[tt]]+=1
            if len(Z)==0: continue
            kap=cnt/N
            # rhs for t: (M^2 + rho)/(M*7^t), rho = r(M mod 7^t)(7^t - r)
            q=7**t; r=M%q; rho=r*(q-r)
            rhs=(M*M+rho)/(M*q)
            lhs=float(kap@a)
            if lhs<rhs-1e-8:
                best.append((lhs-rhs,t,W.copy(),lhs,rhs,kap))
        best.sort(key=lambda x:x[0])
        print(' violated subspace cuts:',len(best),'of',len(subs), flush=True)
        for b in best[:10]:
            print('  slack',round(b[0],3),'dim',b[1],b[2].tolist(),'lhs',round(b[3],3),'rhs',round(b[4],3), flush=True)
        # add violated cuts and re-solve, iterate
        allrows=[]; allrhs=[]
        it=0
        while True:
            res=B.solve(DD,M,line_rows=LR,cap_rows=CR,cap_ss=ss,cap_Us=Us)
            # we need to include accumulated subspace cuts; solve directly below
            break
