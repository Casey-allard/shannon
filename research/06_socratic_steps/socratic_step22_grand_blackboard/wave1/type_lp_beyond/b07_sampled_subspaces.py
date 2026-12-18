#!/usr/bin/env python3
"""b07: sampled-subspace integrality cuts + capacity cuts, d=5..8.

Candidates: all line-orbit cuts (from b02); coordinate subspaces; random subspaces;
greedy low-X subspaces built from representative vectors of low-X types.
Cutting-plane loop at M=floor(theta^d).
"""
import numpy as np, math, sys, itertools, json, os, time
from scipy.optimize import linprog
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
import b02_tseng_yu as B

rng=np.random.default_rng(12345)

def vec_of_type(t):
    v=[]
    for cl in range(1,4): v += [cl]*t[cl]
    v += [0]*t[0]
    return np.array(v,dtype=int)

def kappa_from_basis(Bm, DD):
    t=Bm.shape[0]; n=DD['n']; N=DD['N']; ty=DD['ty']; tidx={x:i for i,x in enumerate(ty)}; K=DD['K']
    idx=np.array(list(itertools.product(range(7),repeat=t)))
    els=(idx @ Bm) % 7
    c0=(els==0).sum(axis=1); c1=((els==1)|(els==6)).sum(axis=1)
    c2=((els==2)|(els==5)).sum(axis=1); c3=((els==3)|(els==4)).sum(axis=1)
    cnt=np.zeros(n)
    for a,b,c,e in zip(c0,c1,c2,c3): cnt[tidx[(int(a),int(b),int(c),int(e))]]+=1
    return (K @ cnt)/(len(idx)*N)

def canonical_basis(M):
    """RREF over F7 for a t x d matrix (to identify subspace)."""
    M=M.copy()%7; t,d=M.shape
    row=0
    for col in range(d):
        piv=None
        for r in range(row,t):
            if M[r,col]%7: piv=r; break
        if piv is None: continue
        M[[row,piv]]=M[[piv,row]]
        inv=pow(int(M[row,col])%7,5,7)
        M[row]=(M[row]*inv)%7
        for r in range(t):
            if r!=row and M[r,col]%7:
                M[r]=(M[r]-M[r,col]*M[row])%7
        row+=1
        if row==t: break
    return M

def key_of(M):
    return tuple(map(tuple,canonical_basis(M).tolist()))

def rhs_of(dim,M):
    q=7**dim; r=M%q; rho=r*(q-r)
    return (M*M+rho)/(M*q)

def evaluate(bases, DD, X, M):
    """returns lhs (avg X over W), dims, violation ratio lhs/rhs."""
    out=[]
    for bd in bases:
        t=bd.shape[0]; q=7**t
        idx=np.array(list(itertools.product(range(7),repeat=t)))
        els=(idx @ bd)%7
        c0=(els==0).sum(axis=1); c1=((els==1)|(els==6)).sum(axis=1)
        c2=((els==2)|(els==5)).sum(axis=1); c3=((els==3)|(els==4)).sum(axis=1)
        # type index -> X
        ti=DD['tidx']
        xs=np.array([X[ti[(int(a),int(b),int(c),int(e))]] for a,b,c,e in zip(c0,c1,c2,c3)])
        lhs=float(xs.mean()); rhs=rhs_of(t,M)
        out.append((lhs,rhs,float(lhs-rhs),t))
    return out

if __name__=='__main__':
    results={}
    for d in [5,6,7,8]:
        DD=B.data(d); DD['tidx']={t:i for i,t in enumerate(DD['ty'])}
        n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']
        M=int(math.floor(B.THETA**d))
        LR=B.line_cut_matrix(DD); CR,ss,Us=B.capacity_matrix(DD)
        print('=== d',d,'n',n,'M',M,'#linecuts',len(LR), flush=True)
        # candidate pool of bases (dedup by rref key)
        pool={}
        def add(Mb):
            kk=key_of(np.array(Mb,dtype=int))
            if kk not in pool: pool[kk]=np.array(kk,dtype=int)
        # coordinate subspaces
        for t in range(2,d):
            add(np.eye(d,dtype=int)[:t])
        # random subspaces t=2..min(4,d-1)
        for t in [2,3,4]:
            if t>=d: continue
            nsamp=250 if t<=3 else 120
            for _ in range(nsamp):
                add(rng.integers(0,7,size=(t,d)))
        # type-representative subspaces: spans of 2/3 representative vectors from low-X types
        X0=phi@np.zeros(n); # placeholder
        # start loop
        cuts_sub=[]; cut_set=set(); cut_kappa=[]
        for it in range(15):
            # solve LP with line cuts + capacity + cuts_sub
            A_ub=[-phi]; b_ub=[np.zeros(n)]
            if len(LR): 
                r=M%7; rho=r*(7-r); A_ub.append(-LR); b_ub.append(np.full(len(LR),-((M*M+rho)/(M*7.0))))
            if cuts_sub:
                Kmat=np.array([pool[k] for k in cuts_sub]); 
                # kappa rows for cuts_sub: compute from bases (could store)
                Kap=np.array(cut_kappa)
                qq=np.array([7.0**b.shape[0] for b in [pool[k] for k in cuts_sub]])
                rr=M%qq; rh=(M*M+rr*(qq-rr))/(M*qq)
                A_ub.append(-Kap); b_ub.append(-rh)
            # capacity cuts
            rhs=[]
            for i,s in enumerate(ss):
                U=Us[i]; qq,rr=divmod(M,U); rhs.append((qq*U*U+rr*rr)/M)
            A_ub.append(CR); b_ub.append(np.array(rhs))
            Aeq=np.zeros((2,n)); Aeq[0,i0]=1; Aeq[1,:]=1; beq=np.array([1.0,M])
            bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
            res=linprog(np.zeros(n),A_ub=np.vstack(A_ub),b_ub=np.concatenate(b_ub),A_eq=Aeq,b_eq=beq,bounds=bounds,method='highs')
            if res.status!=0:
                print(' iter',it,'INFEASIBLE M=',M, flush=True); break
            a=res.x; X=phi@a
            # add greedy low-X subspaces from types
            if it==0:
                order=np.argsort(X)
                for t in [2,3]:
                    if t>=d: continue
                    top=list(order[:min(25,len(order))])
                    reps=[vec_of_type(DD['ty'][i]) for i in top]
                    from itertools import combinations
                    for comb in combinations(range(len(reps)), t) if t<=3 else []:
                        add(np.array([reps[i] for i in comb]))
                # also pairs from ALL types for t=2 (d<=6 ok: 56^2=3k)
                if d<=6:
                    reps=[vec_of_type(tt) for tt in DD['ty']]
                    for i in range(len(reps)):
                        for j in range(i+1,len(reps)):
                            add(np.array([reps[i],reps[j]]))
            # evaluate pool
            keys=list(pool.keys())
            ev=evaluate([pool[k] for k in keys], DD, X, M)
            viol=[keys[j] for j,(lhs,rhs,sl,t) in enumerate(ev) if sl<-1e-8]
            new=[k for k in viol if k not in cut_set]
            mn=min(sl for _,_,sl,_ in ev)
            print(' iter',it,'cuts',len(cuts_sub),'pool',len(pool),'viol',len(viol),'new',len(new),'min slack',round(mn,4), flush=True)
            if not new:
                print(' CONVERGED M=',M,'feasible with',len(cuts_sub),'subspace cuts + cap', flush=True)
                break
            for k in new:
                cut_set.add(k); cuts_sub.append(k); cut_kappa.append(kappa_from_basis(pool[k],DD))
        results[str(d)]=dict(M=M, n_cuts=len(cuts_sub), pool=len(pool))
        json.dump(results,open(os.path.join(HERE,'results','b07_sampled_subspaces.json'),'w'),indent=1)
    print('done', results)
