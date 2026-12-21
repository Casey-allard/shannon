#!/usr/bin/env python3
r"""Maximum independent set of the direct (tensor) product conflict graph
for the cyclic layer-phase lift over the d9 block C = A5 x A4.

For shifts t5 in Z7^5 and t4 in Z7^4, the conflict graph for the cyclic lift
  S = {(s, c + s*(t5,t4)) : s in Z7, c in C}
is: C must avoid all pair differences in (t5+box5) x (t4+box4).
On C=A5 x A4, pairs (a,b),(a',b') conflict iff
  (a-a' in t5+box5) AND (b-b' in t4+box4).
So the conflict graph is the direct product of  K5(t5)  and  K4(t4)
(undirected, edges for diff in +-t+box).  Any independent set C' gives an
exact d10 code of size 7*|C'|.  Threshold: |C'| >= 19299  <=> M >= 135093.
"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import wd_common as wc
MY=HERE.parent; OUT=MY/'outputs'; INPUTS=MY/'inputs'

def conflict_edges(P,d,t,box):
    n=len(P)
    offs=np.concatenate([(t[None,:]+box)%7,((-t)[None,:]+box)%7],axis=0)
    offs=np.unique(offs,axis=0)
    idxmap=np.full(7**d,-1,dtype=np.int32); idxmap[wc.encode(P)]=np.arange(n,dtype=np.int32)
    ei=[];ej=[]
    for i in range(n):
        q=(P[i][None,:]-offs)%7
        j=idxmap[wc.encode(q)]
        js=j[j>=0]; js=js[js!=i]
        if len(js):
            ei.append(np.full(len(js),i,dtype=np.int32)); ej.append(js.astype(np.int32))
    if not ei: return np.zeros(0,np.int32),np.zeros(0,np.int32)
    r=np.concatenate(ei).astype(np.int64); c=np.concatenate(ej).astype(np.int64)
    a=np.minimum(r,c); b=np.maximum(r,c)
    key=np.unique(a*n+b)
    return (key//n).astype(np.int32),(key%n).astype(np.int32)

def build_product_graph(e5i,e5j,e4i,e4j,n5,n4):
    """Vertices (a,b) index a*n4+b. Edges for each pair of factor edges:
    (a,b)-(a',b') and (a,b')-(a',b)."""
    e5=np.stack([e5i,e5j],axis=1).astype(np.int64)
    e4=np.stack([e4i,e4j],axis=1).astype(np.int64)
    # chunk over e4
    A=[];B=[]
    for s in range(0,len(e4),64):
        blk=e4[s:s+64]
        # e5 (m5,2) x blk (k,2) -> (m5,k)
        a=e5[:,0][:,None]; ap=e5[:,1][:,None]
        b=blk[None,:,0]; bp=blk[None,:,1]
        u=(a*n4+b).reshape(-1); v=(ap*n4+bp).reshape(-1)
        u2=(a*n4+bp).reshape(-1); v2=(ap*n4+b).reshape(-1)
        A.append(np.concatenate([u,v,u2,v2])); B.append(np.concatenate([v,u,v2,u2]))
    A=np.concatenate(A); B=np.concatenate(B)
    lo=np.minimum(A,B); hi=np.maximum(A,B)
    key=np.unique(lo*(n5*n4)+hi)
    return (key//(n5*n4)).astype(np.int32),(key%(n5*n4)).astype(np.int32)

def greedy_trials(n,ei,ej,rng,trials=12,time_budget=60.0):
    # CSR adjacency
    import scipy.sparse as sp
    A=sp.coo_matrix((np.ones(len(ei),dtype=np.int8),(ei,ej)),shape=(n,n)).tocsr()
    indptr=A.indptr; indices=A.indices
    deg=np.diff(indptr)
    best=np.zeros(0,dtype=np.int64)
    t0=time.time()
    for tr in range(trials):
        if tr==0: order=np.argsort(deg)
        elif tr==1: order=np.argsort(-deg)
        else: order=rng.permutation(n)
        banned=np.zeros(n,dtype=bool); sel=[]
        for v in order:
            if not banned[v]:
                sel.append(v); banned[v]=True
                banned[indices[indptr[v]:indptr[v+1]]]=True
        sel=np.array(sel,dtype=np.int64)
        if len(sel)>len(best):
            best=sel; print('  greedy trial',tr,'size',len(sel),flush=True)
        if time.time()-t0>time_budget: break
    return best,indptr,indices

def improve(n,indptr,indices,sel,rng,rounds=30,time_budget=120.0):
    """1-for-many local improvement on independent set."""
    inS=np.zeros(n,dtype=bool); inS[sel]=True
    t0=time.time()
    for it in range(rounds):
        improved=False
        Slist=np.flatnonzero(inS)
        rng.shuffle(Slist)
        # recompute blocked counts: cnt[v]=# selected neighbors
        cnt=np.zeros(n,dtype=np.int32)
        for s in Slist:
            cnt[indices[indptr[s]:indptr[s+1]]]+=1
        for v in Slist:
            if time.time()-t0>time_budget: break
            # remove v tentatively
            inS[v]=False
            cnt[indices[indptr[v]:indptr[v+1]]]-=1
            avail=np.flatnonzero((~inS)&(cnt==0))
            # greedy pack avail (shuffle)
            if len(avail)>=2:
                rng.shuffle(avail)
                add=[]; addset=np.zeros(n,dtype=bool)
                # blocked for additions: mark using cnt and add edges
                for u in avail:
                    if cnt[u]==0 and not addset[u]:
                        add.append(u); addset[u]=True
                        cnt[indices[indptr[u]:indptr[u+1]]]+=1
                if len(add)>=2:
                    # accept: add u's are independent and nonadjacent to S\{v}
                    # need revert cnt changes and rebuild; easier: set inS for add
                    for u in add:
                        inS[u]=True
                    improved=True
                    break
                else:
                    # revert cnt increments
                    for u in add:
                        cnt[indices[indptr[u]:indptr[u+1]]]-=1
            # revert v
            inS[v]=True
            cnt[indices[indptr[v]:indptr[v+1]]]+=1
        if not improved and it%5==4:
            # perturb: remove 2 random selected then greedy refill
            Slist=np.flatnonzero(inS)
            if len(Slist)<4: break
            rem=rng.choice(Slist,size=2,replace=False)
            inS[rem]=False
            cnt=np.zeros(n,dtype=np.int32)
            for s in np.flatnonzero(inS):
                cnt[indices[indptr[s]:indptr[s+1]]]+=1
            avail=np.flatnonzero((~inS)&(cnt==0)); rng.shuffle(avail)
            for u in avail:
                if cnt[u]==0 and not inS[u]:
                    inS[u]=True
                    cnt[indices[indptr[u]:indptr[u+1]]]+=1
        if time.time()-t0>time_budget: break
    return np.flatnonzero(inS)

def main():
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--t5',type=str,default='6,0,5,1,0')
    ap.add_argument('--t4',type=str,default='0,1,5,6')
    ap.add_argument('--trials',type=int,default=8)
    ap.add_argument('--budget',type=float,default=60.0)
    args=ap.parse_args()
    t0=time.time()
    P5=wc.load_txt(INPUTS/'d5_M367.txt',5)
    P4=wc.load_txt(INPUTS/'d4_M108.txt',4)
    t5=np.array([int(x) for x in args.t5.split(',')],dtype=np.int64)
    t4=np.array([int(x) for x in args.t4.split(',')],dtype=np.int64)
    box5=wc.offsets_box(5); box4=wc.offsets_box(4)
    e5i,e5j=conflict_edges(P5,5,t5,box5)
    e4i,e4j=conflict_edges(P4,4,t4,box4)
    n5=len(P5); n4=len(P4); n=n5*n4
    print('factor edges',len(e5i),len(e4i),'product n',n,flush=True)
    ei,ej=build_product_graph(e5i,e5j,e4i,e4j,n5,n4)
    print('product edges',len(ei),'avg deg',2*len(ei)/n,'build_s',round(time.time()-t0,1),flush=True)
    # symmetrize the edge list (build_product_graph returns each undirected
    # edge once with low<high)
    ei_sym=np.concatenate([ei,ej]); ej_sym=np.concatenate([ej,ei])
    rng=np.random.default_rng(2024)
    best,indptr,indices=greedy_trials(n,ei_sym,ej_sym,rng,trials=args.trials,time_budget=args.budget)
    print('best greedy',len(best),'threshold 19299',flush=True)
    sel=improve(n,indptr,indices,best,rng,rounds=50,time_budget=args.budget)
    print('after improve',len(sel),'elapsed',round(time.time()-t0,1),flush=True)
    # verify independent on product graph
    inS=np.zeros(n,dtype=bool); inS[sel]=True
    bad=0
    for s in sel:
        bad+=int(inS[indices[indptr[s]:indptr[s+1]]].sum())
    print('independence bad',bad,flush=True)
    out={'t5':t5.tolist(),'t4':t4.tolist(),'factor_edges':[int(len(e5i)),int(len(e4i))],
         'product_n':int(n),'product_edges':int(len(ei)),'greedy_M':int(len(best)),
         'improved_M':int(len(sel)),'threshold_C':19299,'M_lift':int(7*len(sel)),
         'beats_baseline':bool(7*len(sel)>135093),'independent_bad':int(bad),
         'elapsed_s':round(time.time()-t0,1)}
    (OUT/'direct_product_mis_result.json').write_text(json.dumps(out,indent=1))
    np.save(OUT/'direct_product_best_sel.npy',sel)
    print(json.dumps(out,indent=1))

if __name__=='__main__':
    main()
