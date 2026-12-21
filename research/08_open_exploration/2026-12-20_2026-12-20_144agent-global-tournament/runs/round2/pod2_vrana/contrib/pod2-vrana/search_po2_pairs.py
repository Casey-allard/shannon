#!/usr/bin/env python3
"""Search for explicit x on G⊠H with x^T M x < q(G) q(H), using exact q on small factors."""
import itertools, json, time, sys
import numpy as np
from scipy.optimize import minimize
from explore_po2 import q_support, q_multistart, strong, cycle, comp, Mmat, T

def all_graphs(n):
    edges=[(i,j) for i in range(n) for j in range(i+1,n)]
    out=[]
    for mask in range(1<<len(edges)):
        A=np.zeros((n,n),dtype=int)
        for k,(i,j) in enumerate(edges):
            if (mask>>k)&1: A[i,j]=A[j,i]=1
        out.append(A)
    return out

def q_ms(A, starts=25, seed=0):
    return q_multistart(A, starts=starts, seed=seed)

if __name__=='__main__':
    t0=time.time()
    # unlabeled reduction not needed for n<=4: 1+2+8+64=75 graphs
    graphs=[]
    for n in range(1,5):
        gs=all_graphs(n)
        # dedupe under vertex permutations for n=4
        if n==4:
            seen=set(); uniq=[]
            for A in gs:
                key=min(tuple(A[np.ix_(p,p)].flatten()) for p in itertools.permutations(range(n)))
                if key not in seen:
                    seen.add(key); uniq.append(A)
            gs=uniq
        graphs.extend([(n,A) for A in gs])
    print('graphs',len(graphs),'time',round(time.time()-t0,2), flush=True)
    qs=[]
    for n,A in graphs:
        q,x=q_support(A)
        qs.append(q)
    print('q computed', flush=True)
    # search pairs among graphs with n>=2, sample all pairs where product n*m <= 20; optimize product
    res=[]
    count=0
    for ia in range(len(graphs)):
        na,A=graphs[ia]
        if na<2: continue
        for ib in range(ia,len(graphs)):
            nb,B=graphs[ib]
            if nb<2: continue
            if na*nb>20: continue
            count+=1
            P=strong(A,B)
            qp,xp=q_multistart(P, starts=12, seed=count)
            prod=qs[ia]*qs[ib]
            if qp < prod*(1-1e-6):
                res.append({'ia':ia,'ib':ib,'n':[int(na),int(nb)],'qA':qs[ia],'qB':qs[ib],
                            'prod':prod,'qp_found':qp,'ratio':qp/prod,
                            'A':A.tolist(),'B':B.tolist(),'x':xp.tolist()})
                print('CANDIDATE',res[-1]['n'],'prod',prod,'qp',qp,'ratio',qp/prod, flush=True)
    print('pairs checked',count,'candidates',len(res),'time',round(time.time()-t0,2))
    with open('contrib/pod2-vrana/po2_pair_search.json','w') as f: json.dump({'pairs_checked':count,'candidates':res,'graphs':len(graphs)},f,indent=1)
