#!/usr/bin/env python3
r"""Exact true conflict graph for the cyclic layer-phase lift over C=A5 x A4.

Directed factor edge sets:
  E5 = {(a,a'): a-a' in t5+box5},  |E5|=C5(t5)
  E4 = {(b,b'): b-b' in t4+box4},  |E4|=C4(t4)
Unordered pair {(a,b),(a',b')} conflicts iff
   (a,a') in E5 and (b,b') in E4   (one of the two orientations).
So edges of the true conflict graph are obtained by taking every directed
factor pair (a,a') in E5 and (b,b') in E4 and joining (a,b)-(a',b').
An independent set C' of this graph gives the exact d10 code
   S = {(s, c + s*(t5,t4)) : s in Z7, c in C'}
of size 7*|C'|.  New record needs |C'| >= 19251 (7*19251=134757 > 134753);
baseline beat needs |C'| >= 19299 (7*19299=135093).
"""
import json, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import wd_common as wc
MY=HERE.parent; OUT=MY/'outputs'; INPUTS=MY/'inputs'

def directed_edges(P,d,t,box):
    n=len(P)
    offs=(t[None,:]+box)%7
    idxmap=np.full(7**d,-1,dtype=np.int32); idxmap[wc.encode(P)]=np.arange(n,dtype=np.int32)
    ei=[];ej=[]
    for i in range(n):
        q=(P[i][None,:]-offs)%7
        j=idxmap[wc.encode(q)]
        js=j[j>=0]
        if len(js):
            ei.append(np.full(len(js),i,dtype=np.int32)); ej.append(js.astype(np.int32))
    if not ei: return np.zeros(0,np.int32),np.zeros(0,np.int32)
    return np.concatenate(ei),np.concatenate(ej)

def build_true_graph(e5i,e5j,e4i,e4j,n4):
    e5=np.stack([e5i,e5j],axis=1).astype(np.int64)
    e4=np.stack([e4i,e4j],axis=1).astype(np.int64)
    A=[];B=[]
    for s in range(0,len(e4),128):
        blk=e4[s:s+128]
        a=e5[:,0][:,None]; ap=e5[:,1][:,None]
        b=blk[None,:,0]; bp=blk[None,:,1]
        u=(a*n4+b).reshape(-1); v=(ap*n4+bp).reshape(-1)
        A.append(u); B.append(v); A.append(v); B.append(u)
    A=np.concatenate(A); B=np.concatenate(B)
    lo=np.minimum(A,B); hi=np.maximum(A,B)
    n=len(e5i)  # placeholder to be replaced by caller
    key=np.unique(lo*10**12+hi)
    return (key//10**12).astype(np.int64),(key%10**12).astype(np.int64)

def greedy_trials(n,indptr,indices,rng,trials=10,time_budget=30.0,seed_idx=None):
    deg=np.diff(indptr)
    best=np.zeros(0,dtype=np.int64)
    t0=time.time()
    for tr in range(trials):
        if tr==0: order=np.argsort(deg)
        elif tr==1: order=np.argsort(-deg)
        else: order=rng.permutation(n).astype(np.int64)
        banned=np.zeros(n,dtype=bool); sel=[]
        if seed_idx is not None:
            # start from given independent seed; mark its closed neighborhood
            for v in seed_idx:
                v=int(v)
                if not banned[v]:
                    sel.append(v); banned[v]=True
                    banned[indices[indptr[v]:indptr[v+1]]]=True
        for v in order:
            if not banned[v]:
                sel.append(int(v)); banned[v]=True
                banned[indices[indptr[v]:indptr[v+1]]]=True
        sel=np.array(sel,dtype=np.int64)
        if len(sel)>len(best):
            best=sel; print('  greedy trial',tr,'size',len(sel),flush=True)
        if time.time()-t0>time_budget: break
    return best

def blocked_counts(n,indptr,indices,inS):
    cnt=np.zeros(n,dtype=np.int32)
    for s in np.flatnonzero(inS):
        cnt[indices[indptr[s]:indptr[s+1]]]+=1
    return cnt

def improve(n,indptr,indices,sel,rng,rounds=100,time_budget=60.0,verbose=True):
    inS=np.zeros(n,dtype=bool); inS[sel]=True
    t0=time.time()
    for it in range(rounds):
        if time.time()-t0>time_budget: break
        cnt=blocked_counts(n,indptr,indices,inS)
        improved=False
        Slist=np.flatnonzero(inS); rng.shuffle(Slist)
        for v in Slist:
            if time.time()-t0>time_budget: break
            inS[v]=False
            cnt[indices[indptr[v]:indptr[v+1]]]-=1
            avail=np.flatnonzero((~inS)&(cnt==0))
            if len(avail)>=2:
                rng.shuffle(avail)
                add=[]
                for u in avail:
                    if cnt[u]==0 and not inS[u]:
                        add.append(int(u)); inS[u]=True
                        cnt[indices[indptr[u]:indptr[u+1]]]+=1
                if len(add)>=2:
                    improved=True
                    break
                else:
                    for u in add:
                        inS[u]=False
                        cnt[indices[indptr[u]:indptr[u+1]]]-=1
            inS[v]=True
            cnt[indices[indptr[v]:indptr[v+1]]]+=1
        if verbose and it%10==0:
            print('  improve it',it,'size',int(inS.sum()),'elapsed',round(time.time()-t0,1),flush=True)
        if not improved:
            # perturbation: remove 3 random selected, greedy refill
            Slist=np.flatnonzero(inS)
            if len(Slist)<8: break
            rem=rng.choice(Slist,size=3,replace=False)
            inS[rem]=False
            cnt=blocked_counts(n,indptr,indices,inS)
            avail=np.flatnonzero((~inS)&(cnt==0)); rng.shuffle(avail)
            for u in avail:
                if cnt[u]==0 and not inS[u]:
                    inS[u]=True
                    cnt[indices[indptr[u]:indptr[u+1]]]+=1
    return np.flatnonzero(inS)

def main():
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--t5',type=str,default='6,0,5,1,0')
    ap.add_argument('--t4',type=str,default='6,6,3,6')
    ap.add_argument('--trials',type=int,default=8)
    ap.add_argument('--budget',type=float,default=90.0)
    ap.add_argument('--seed',type=int,default=2024)
    args=ap.parse_args()
    t0=time.time()
    P5=wc.load_txt(INPUTS/'d5_M367.txt',5)
    P4=wc.load_txt(INPUTS/'d4_M108.txt',4)
    t5=np.array([int(x) for x in args.t5.split(',')],dtype=np.int64)
    t4=np.array([int(x) for x in args.t4.split(',')],dtype=np.int64)
    box5=wc.offsets_box(5); box4=wc.offsets_box(4)
    e5i,e5j=directed_edges(P5,5,t5,box5)
    e4i,e4j=directed_edges(P4,4,t4,box4)
    n5=len(P5); n4=len(P4); n=n5*n4
    print('directed factor edges',len(e5i),len(e4i),'product vertices',n,flush=True)
    ei,ej=build_true_graph(e5i,e5j,e4i,e4j,n4)
    print('true product edges',len(ei),'avg deg',2*len(ei)/n,'build_s',round(time.time()-t0,1),flush=True)
    # build_true_graph returns each undirected edge once (lo<hi): symmetrize
    ei_sym=np.concatenate([ei,ej]); ej_sym=np.concatenate([ej,ei])
    A=sp.coo_matrix((np.ones(len(ei_sym),dtype=np.int8),(ei_sym,ej_sym)),shape=(n,n)).tocsr()
    indptr=A.indptr; indices=A.indices
    rng=np.random.default_rng(args.seed)
    # pure-fibre seeds: U4 x A5  and  A5 x U5
    seed_idx=None
    if Path(OUT/'best_U_d4.npy').exists():
        U4=wc.load_txt(OUT/'best_U_d4.npy'.replace('.npy','.npy'),4) if False else np.load(OUT/'best_U_d4.npy')
        # map U4 points to indices in P4
        h4={tuple(p):i for i,p in enumerate(P4.tolist())}
        u4i=np.array([h4[tuple(int(x) for x in p)] for p in U4],dtype=np.int64)
        pure=((np.arange(n5)[:,None]*n4 + u4i[None,:])).reshape(-1).astype(np.int64)
        print('pure seed U4 x A5 size',len(pure),flush=True)
        seed_idx=pure
    best=greedy_trials(n,indptr,indices,rng,trials=args.trials,time_budget=min(30.0,args.budget/3),seed_idx=seed_idx)
    print('best greedy/seed',len(best),flush=True)
    sel=improve(n,indptr,indices,best,rng,rounds=80,time_budget=args.budget)
    print('after improve',len(sel),'elapsed',round(time.time()-t0,1),flush=True)
    inS=np.zeros(n,dtype=bool); inS[sel]=True
    bad=int(sum(inS[indices[indptr[s]:indptr[s+1]]].sum() for s in sel))
    out={'t5':t5.tolist(),'t4':t4.tolist(),'directed_edges':[int(len(e5i)),int(len(e4i))],
         'product_n':int(n),'product_edges':int(len(ei)),'greedy_M':int(len(best)),
         'improved_M':int(len(sel)),'threshold_C':19299,'record_C':19251,
         'M_lift':int(7*len(sel)),'beats_baseline':bool(7*len(sel)>135093),
         'beats_record':bool(7*len(sel)>134753),'independent_bad':bad,
         'elapsed_s':round(time.time()-t0,1)}
    (OUT/'true_product_mis_result.json').write_text(json.dumps(out,indent=1))
    np.save(OUT/'true_product_best_sel.npy',sel)
    print(json.dumps(out,indent=1))

if __name__=='__main__': main()
