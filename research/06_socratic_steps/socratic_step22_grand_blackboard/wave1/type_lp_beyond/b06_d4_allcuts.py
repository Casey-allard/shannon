#!/usr/bin/env python3
"""b06: d=4 all-subspace integrality cuts + capacity cuts cutting-plane loop."""
import numpy as np, math, sys, itertools, json, os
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

def kappa_basis(Bm, DD):
    """kappa vector for subspace span(rows of Bm) using K-sum formula."""
    t=Bm.shape[0]; d=Bm.shape[1]; n=DD['n']; N=DD['N']; ty=DD['ty']; tidx={x:i for i,x in enumerate(ty)}; K=DD['K']
    idx=np.array(list(itertools.product(range(7),repeat=t)))
    els=(idx @ Bm) % 7
    cnt=np.zeros(n)
    # vectorised type idx
    z=els
    c0=(z==0).sum(axis=1); c1=((z==1)|(z==6)).sum(axis=1); c2=((z==2)|(z==5)).sum(axis=1); c3=((z==3)|(z==4)).sum(axis=1)
    for a,b,c,e in zip(c0,c1,c2,c3):
        cnt[tidx[(int(a),int(b),int(c),int(e))]]+=1
    return (K @ cnt) / (len(idx)*N)

if __name__=='__main__':
    d=4; DD=B.data(d); n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']
    subs=rref_enum(d)
    print('subspaces',len(subs), flush=True)
    KR=np.zeros((len(subs),n)); dims=np.array([s.shape[0] for s in subs])
    for i,s in enumerate(subs): KR[i]=kappa_basis(s,DD)
    qs=7.0**dims
    CR,ss,Us=B.capacity_matrix(DD)
    M=int(math.floor(B.THETA**d))
    allrows=[KR,CR]; allmeta=['sub','cap']
    cuts_sub=set(); cuts_cap=set()
    for it in range(40):
        A_ub=[-phi]; b_ub=[np.zeros(n)]
        if cuts_sub:
            cidx=np.array(sorted(cuts_sub)); q=qs[cidx]; r=M%q; rho=r*(q-r)
            rhs=(M*M+rho)/(M*q); A_ub.append(-KR[cidx]); b_ub.append(-rhs)
        if cuts_cap:
            cidx=np.array(sorted(cuts_cap)); rhs=[]
            for j in cidx:
                s=ss[j]; U=Us[j]; qq,rr=divmod(M,U); Phi=qq*U*U+rr*rr; rhs.append(Phi/M)
            A_ub.append(CR[cidx]); b_ub.append(np.array(rhs))
        Aeq=np.zeros((2,n)); Aeq[0,i0]=1; Aeq[1,:]=1; beq=np.array([1.0,M])
        bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
        res=linprog(np.zeros(n),A_ub=np.vstack(A_ub),b_ub=np.concatenate(b_ub),A_eq=Aeq,b_eq=beq,bounds=bounds,method='highs')
        if res.status!=0:
            print('iter',it,'M',M,'INFEASIBLE',res.status, flush=True); break
        a=res.x
        q=qs; r=M%q; rho=r*(q-r); rhs=(M*M+rho)/(M*q)
        viol=np.where(KR@a < rhs-1e-8)[0]
        qq=np.array([divmod(M,U)[0]*U*U+divmod(M,U)[1]**2 for U in Us])/M
        violc=np.where(CR@a > qq+1e-8)[0]
        print('iter',it,'M',M,'cuts sub/cap',len(cuts_sub),len(cuts_cap),'viol',len(viol),len(violc), flush=True)
        new=[int(j) for j in viol if int(j) not in cuts_sub]
        newc=[int(j) for j in violc if int(j) not in cuts_cap]
        if not new and not newc:
            print('CONVERGED M=',M,'feasible with all subspace+capa cuts; final a saved', flush=True)
            np.save(os.path.join(HERE,'results','b06_d4_final_a.npy'), a)
            break
        cuts_sub.update(new); cuts_cap.update(newc)
    json.dump({'d':d,'M':M,'n_sub_cuts':len(cuts_sub),'n_cap_cuts':len(cuts_cap)},open(os.path.join(HERE,'results','b06_d4_allcuts.json'),'w'))
