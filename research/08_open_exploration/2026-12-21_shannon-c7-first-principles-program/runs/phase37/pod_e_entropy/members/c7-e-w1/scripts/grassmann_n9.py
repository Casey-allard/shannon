#!/usr/bin/env python3
"""Phase-35 w1: canonical RREF(3x9 F7), hitting all342 words, D-trie; neighbor
generators (free-entry edits, pivot/free and all column swaps, shears,
generator replacement) and hillclimb from n9best for R2/Rphi."""
import sys, os, json, math, itertools, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u)
OFF=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16)  # 0,+/-1 mod7
WT=np.array([u**int(np.sum(row!=0)) for row in OFF],dtype=float)
COEFF=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int64)[1:]  # 342 nonzero

def inv7(x): return pow(int(x)%7,5,7)
def rref(rows):
    M=[[int(x)%7 for x in row] for row in rows]; m=len(M); n=len(M[0]); piv=[]; r=0
    for c in range(n):
        p=next((i for i in range(r,m) if M[i][c]!=0),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; iv=inv7(M[r][c]); M[r]=[(x*iv)%7 for x in M[r]]
        for i in range(m):
            if i!=r and M[i][c]!=0:
                f=M[i][c]; M[i]=[(M[i][j]-f*M[r][j])%7 for j in range(n)]
        piv.append(c); r+=1
        if r==m: break
    if r<m: return None
    return tuple(tuple(row) for row in M),tuple(piv)

def is_hitting(Kr):
    V=(COEFF@np.array(Kr,dtype=np.int64))%7
    return bool(np.all(np.any((V==3)|(V==4),axis=1)))

def eval_K(Kr):
    # Kr canonical rows
    Kmod=np.array(Kr,dtype=np.int16)%7
    dots=(OFF.astype(np.int32)@Kmod.T.astype(np.int32))%7
    mask=np.all(dots==0,axis=1); sel=OFF[mask]; W=WT[mask]; Z=float(W.sum())
    # trie over selected offset rows (values 0,1,6)
    attrs=[tuple(int(x) for x in row) for row in sel]; wlist=[float(x) for x in W]
    n=9; EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n); nodes=[0]*n
    def rec(items,depth,den):
        groups={}
        for d,w in items:
            z=d[depth]; groups[z]=groups.get(z,0.0)+w
        mass=den/Z; qs={z:v/den for z,v in groups.items()}
        C=sum(v*v for v in qs.values()); H=-sum(v*math.log(v) for v in qs.values() if v>0); ph=phi(C)
        nodes[depth]+=1; EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
        if depth==n-1: return
        for z,v in groups.items():
            sub=[(d,w) for d,w in items if d[depth]==z]
            rec(sub,depth+1,v)
    rec(list(zip(attrs,wlist)),0,Z)
    wt_sum=sum(w*sum(1 for x in d if x!=0) for d,w in zip(attrs,wlist)); Ea=wt_sum/Z; target=Ea*ln1u
    Cfull=sum((w/Z)**2 for w in wlist)
    return dict(D_size=len(attrs),Z=float(Z),Ea=float(Ea),target=float(target),C_full=float(Cfull),EC=EC.tolist(),EL=EL.tolist(),EH=EH.tolist(),Ephi=EP.tolist(),nodes=nodes,
                R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(Cfull)-target),HminusL=float(EH.sum()-target))

def canon_and_check(K):
    rr=rref(K)
    if rr is None: return None,False,None
    Kr,piv=rr
    return Kr,is_hitting(Kr),piv

def neighbors(Kr,piv):
    """Return dict category -> set of canonical K tuples (including infeasible)."""
    out={}; n=9; m=3; pivset=set(piv); free=[c for c in range(n) if c not in pivset]
    def add(cat,M):
        rr=rref(M)
        if rr is None: return
        out.setdefault(cat,set()).add(rr[0])
    # free-entry edits +/-1,+/-2
    for i in range(m):
        for c in free:
            for d in (1,6,2,5):
                M=[list(row) for row in Kr]; M[i][c]=(M[i][c]+d)%7; add('free_entry',M)
    # pivot/free swaps (subset of all column swaps)
    for p in piv:
        for c in free:
            M=[list(row) for row in Kr]
            for i in range(m): M[i][p],M[i][c]=M[i][c],M[i][p]
            add('pivot_free_swap',M)
    # all column transpositions
    for i in range(n):
        for j in range(i+1,n):
            M=[list(row) for row in Kr]
            for r in range(m): M[r][i],M[r][j]=M[r][j],M[r][i]
            add('col_swap',M)
    # shears ambient: col i += lam col j
    for i in range(n):
        for j in range(n):
            if i==j: continue
            for lam in (1,6,2,5):
                M=[list(row) for row in Kr]
                for r in range(m): M[r][i]=(M[r][i]+lam*M[r][j])%7
                add('shear',M)
    # generator replacement: replace row i by e_j + c row_i (c=0 means e_j)
    for i in range(m):
        for j in range(n):
            e=[0]*n; e[j]=1
            for c in (0,1,6,2,5):
                M=[list(row) for row in Kr]; M[i]=[(e[t]+c*M[i][t])%7 for t in range(n)]; add('generator_replace',M)
    return out

def eval_neighbors(Kr,piv,obj):
    nb=neighbors(Kr,piv); allset=set(); counts={}
    best=None; bestinfo=None; feas=0; total=0
    for cat,s in nb.items():
        cf=0
        for K in s:
            allset.add(K); total+=1
            if is_hitting(K):
                feas+=1; cf+=1
                r=eval_K(K); r['K']=[list(row) for row in K]
                if best is None or r[obj]<best[obj]: best=r; bestinfo=cat
        counts[cat]={'raw':len(s),'feasible':cf}
    return dict(total=total,feasible=feas,by_category=counts,best=best,best_category=bestinfo)

def main():
    t0=time.time(); out={}
    Kbase=((4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3))
    Kr0,hit0,piv0=canon_and_check(Kbase); base=eval_K(Kr0)
    print('BASE RREF',Kr0,'piv',piv0,'hit',hit0,'D',base['D_size'],'R2',base['R2'],'Rphi',base['R_phi'],'RJ',base['R_J'],'Rfull',base['R_full'])
    out['baseline']=dict(K=[list(row) for row in Kr0],pivots=list(piv0),hitting=hit0,metrics=base)
    # neighbor scan at baseline
    scan_start=time.time(); print('scanning baseline neighbors...',flush=True)
    nb=eval_neighbors(Kr0,piv0,'R2'); print('baseline neighbor scan wall',round(time.time()-scan_start,2),'total',nb['total'],'feas',nb['feasible'],'cats',nb['by_category'],flush=True)
    print('best R2 neighbor',nb['best']['R2'],'cat',nb['best_category'],'Rphi',nb['best']['R_phi'],'D',nb['best']['D_size'],flush=True)
    out['baseline_neighbors']={'total_raw_unique':nb['total'],'feasible':nb['feasible'],'by_category':nb['by_category'],'best_R2':dict(R2=nb['best']['R2'],R_phi=nb['best']['R_phi'],R_J=nb['best']['R_J'],D_size=nb['best']['D_size'],category=nb['best_category'],K=nb['best']['K']),'wall':round(time.time()-scan_start,2)}
    # hillclimb for R2 and Rphi from baseline
    hills={}
    for obj in ['R2','R_phi']:
        cur=Kr0; curp=piv0; curr=eval_K(cur); path=[]; visited={cur}; t_h=time.time()
        for step in range(12):
            nbr=eval_neighbors(cur,curp,obj)
            best=nbr['best']; cat=nbr['best_category']
            print('HILL',obj,'step',step,'cur',curr[obj],'bestneigh',best[obj] if best else None,'cat',cat,'feas',nbr['feasible'],'/',nbr['total'],flush=True)
            if best is None or best[obj] >= curr[obj]-1e-11: break
            Kb=tuple(tuple(row) for row in best['K']); rr=rref(Kb); cur,curp=rr; curr=eval_K(cur); visited.add(cur)
            path.append(dict(step=step+1,obj=obj,value=curr[obj],category=cat,K=[list(row) for row in cur],pivots=list(curp),D_size=curr['D_size'],R2=curr['R2'],R_phi=curr['R_phi']))
            # print summary only; loop may be expensive
        hills[obj]=dict(steps=len(path),start_value=base[obj],final_value=curr[obj],final=curr,final_K=[list(row) for row in cur],final_pivots=list(curp),path=path,wall=round(time.time()-t_h,2))
        print('HILL DONE',obj,'steps',len(path),'final',curr[obj],'K',cur,flush=True)
    out['hillclimb']=hills; out['wall']=round(time.time()-t0,3)
    with open(OUT/'grassmann_n9.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['wall'])
if __name__=='__main__': main()
