#!/usr/bin/env python3
"""b05: cutting-plane loop over ALL subspace integrality cuts, d=4; then M scan."""
import numpy as np, math, sys, itertools, json, os, time
from scipy.optimize import linprog
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
import b02_tseng_yu as B

def rref_enum(d, q=7):
    from itertools import combinations
    out=[]
    for t in range(1,d+1):
        for piv in combinations(range(d), t):
            free=[[c for c in range(d) if c not in piv and c>piv[i]] for i in range(t)]
            cells=[(i,c) for i in range(t) for c in free[i]]
            for vals in itertools.product(range(q), repeat=len(cells)):
                M=np.zeros((t,d),dtype=int)
                for i,p in enumerate(piv): M[i,p]=1
                for (i,c),v in zip(cells,vals): M[i,c]=v
                out.append(M)
    return out

def kappa_all(d):
    """kappa matrix for every subspace via brute nullspace enumeration."""
    DD=B.data(d); ty=DD['ty']; tidx={t:i for i,t in enumerate(ty)}; N=DD['N']; n=DD['n']
    subs=rref_enum(d)
    Zall=np.array(list(itertools.product(range(7),repeat=d)),dtype=int)
    # type index of all z
    ztype=np.array([tidx[tuple([int(sum(1 for x in z if min(x,7-x)==cl)) for cl in range(4)])] for z in Zall])
    rows=np.zeros((len(subs),n)); dims=np.array([s.shape[0] for s in subs])
    for i,W in enumerate(subs):
        mask=np.all((Zall@W.T)%7==0,axis=1)
        cnt=np.bincount(ztype[mask],minlength=n)
        rows[i]=cnt/N
    return DD, subs, rows, dims

if __name__=='__main__':
    d=4; DD,subs,rows,dims=kappa_all(d); n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']
    keep=np.arange(len(subs))
    # precompute rhs factor q=7^dim: rho = r(q-r)/ (M q); rhs = (M^2+rho)/(M q) = M/q + r(q-r)/(M q)
    qs=7.0**dims
    M=int(math.floor(B.THETA**d))
    cuts=[]  # indices of subs already added
    for it in range(30):
        # solve LP with cuts
        A_ub=[-phi]; b_ub=[np.zeros(n)]
        if cuts:
            cidx=np.array(cuts)
            q=qs[cidx]; r=M%q; rho=r*(q-r)
            rhs=(M*M+rho)/(M*q)
            A_ub.append(-rows[cidx]); b_ub.append(-rhs)
        Aeq=np.zeros((2,n)); Aeq[0,i0]=1; Aeq[1,:]=1; beq=np.array([1.0,M])
        bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
        res=linprog(np.zeros(n),A_ub=np.vstack(A_ub),b_ub=np.concatenate(b_ub),A_eq=Aeq,b_eq=beq,bounds=bounds,method='highs')
        if res.status!=0:
            print('iter',it,'M',M,'INFEASIBLE status',res.status, flush=True); break
        a=res.x
        # evaluate all subspace cuts
        q=qs; r=M%q; rho=r*(q-r); rhs=(M*M+rho)/(M*q)
        lhs=rows@a
        viol=np.where(lhs<rhs-1e-8)[0]
        print('iter',it,'M',M,'#cuts',len(cuts),'#violated all',len(viol),'min slack',float((lhs-rhs).min()), flush=True)
        if len(viol)==0:
            print('CONVERGED: M=',M,'feasible with all subspace cuts', flush=True)
            # try M+1 to see bound
            break
        new=[int(j) for j in viol if j not in set(cuts)]
        if not new: break
        cuts.extend(new)
        print(' added',len(new),'cuts; total',len(cuts), flush=True)
    print('final M used',M,'total cuts',len(cuts))
    json.dump({'d':d,'M':M,'num_subs':len(subs),'num_cuts':len(cuts)},open(os.path.join(HERE,'results','b05_d4_cutloop.json'),'w'))
