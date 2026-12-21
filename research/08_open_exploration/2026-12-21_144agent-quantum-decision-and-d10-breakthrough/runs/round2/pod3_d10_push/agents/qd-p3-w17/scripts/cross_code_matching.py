#!/usr/bin/env python3
r"""Two-translate product union at d=10 with two different d5 blocks.

P = A x B (A,B 367-point d5 codes, product size N=367^2=134689).
P' = (A' x B') + (t,u).
Cross-conflict bipartite graph between left P and right P' has edge
   (a,b)-(a',b')  iff  (a-a'-t in box5) AND (b-b'-u in box5),
i.e. it is the tensor product of the bipartite factor graphs
   G1(t): A vs A', edge a-a' in t+box5
   G2(u): B vs B', edge b-b' in u+box5.
Union size = 2N - nu_tensor = N + deficiency_tensor.  If G1 has Hall
deficiency delta (nu1 = n-delta) and G2 has no isolated left vertices, then
deficiency_tensor >= delta*n.  A single delta>=1 already gives N+367=135056
(>134753 new record); delta>=2 gives 135423 > 135093 baseline beat.
"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import wd_common as wc
MY=HERE.parent; OUT=MY/'outputs'; INPUTS=MY/'inputs'
R1=MY.parents[3]/'round1/pod3_lower_bound/agents/qd-p3-w02'

def load_codes():
    seed=wc.load_txt(INPUTS/'d5_M367.txt',5)
    doc=json.loads((R1/'input_w09_base_data.json').read_text())
    ps=np.array(doc['canonical_PS_I5'],dtype=np.int64)
    return seed,ps

def cross_hist(A,B,d=5):
    """D(e)=#{(a,b): a-b=e mod7}."""
    nA=len(A); nB=len(B); hist=np.zeros(7**d,dtype=np.int64); Bc=512
    for s in range(0,nA,Bc):
        diff=(A[s:s+Bc,None,:]-B[None,:,:])%7
        idx=wc.encode(diff)
        hist+=np.bincount(idx.reshape(-1),minlength=7**d)
    return hist

def edges_cross(A,B,d,t,box,idxmap):
    offs=(t[None,:]+box)%7
    ei=[];ej=[]
    for i in range(len(A)):
        q=(A[i][None,:]-offs)%7
        j=idxmap[wc.encode(q)]
        js=j[j>=0]
        if len(js):
            ei.append(np.full(len(js),i,dtype=np.int32)); ej.append(js.astype(np.int32))
    if not ei: return np.zeros(0,np.int32),np.zeros(0,np.int32)
    return np.concatenate(ei),np.concatenate(ej)

def matching_stats(nL,nR,ei,ej):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    A=csr_matrix((np.ones(len(ei),dtype=np.int8),(ei,ej)),shape=(nL,nR))
    m=maximum_bipartite_matching(A,perm_type='column')
    nu=int((m>=0).sum())
    # column perm_type: m[i] = column matched to row i or -1. right-matched columns set:
    matched_cols=set(int(x) for x in m if x>=0)
    degL=np.bincount(ei,minlength=nL); degR=np.bincount(ej,minlength=nR)
    return nu, int(nR-nu), int((degL==0).sum()), int((degR==0).sum())

def main():
    t0=time.time()
    seed,ps=load_codes()
    okS,_=wc.is_independent_exact(seed,5); okP,_=wc.is_independent_exact(ps,5)
    print('seed indep',okS,'PS indep',okP,'sizes',len(seed),len(ps))
    assert okS and okP
    d=5; box=wc.offsets_box(d); N=7**5
    allp=wc.decode(np.arange(N),d)
    inbox=np.all(np.abs(((allp+3)%7)-3)<=1,axis=1)
    outside=np.flatnonzero(~inbox)
    idxPS=np.full(N,-1,dtype=np.int32); idxPS[wc.encode(ps)]=np.arange(len(ps),dtype=np.int32)
    idxSeed=np.full(N,-1,dtype=np.int32); idxSeed[wc.encode(seed)]=np.arange(len(seed),dtype=np.int32)
    results={}
    for pairname,A,B,idxB in [('seed_to_PS',seed,ps,idxPS),('PS_to_seed',ps,seed,idxSeed),('PS_to_PS',ps,ps,idxPS),('seed_to_seed',seed,seed,idxSeed)]:
        H=cross_hist(A,B,d); C=wc.conflict_counts_from_hist(H,d).astype(np.int64)
        order=outside[np.argsort(C[outside])]
        print('\n==',pairname,'min C outside box',int(C[outside].min()),'==',flush=True)
        recs=[]; found=0; tested=0
        for k,ti in enumerate(order[:int(sys.argv[1]) if len(sys.argv)>1 else 150]):
            t=wc.decode(np.array([int(ti)]),d)[0]
            ei,ej=edges_cross(A,B,d,t,box,idxB)
            assert len(ei)==C[ti],(pairname,len(ei),int(C[ti]))
            nu,defi,isoL,isoR=matching_stats(len(A),len(B),ei,ej)
            tested+=1
            if defi>0 or k<5:
                recs.append({'k':int(k),'t':t.tolist(),'conflicts':int(C[ti]),'matching':nu,'deficiency':defi,'isoL':isoL,'isoR':isoR})
                print(pairname,'k',k,'t',t.tolist(),'C',int(C[ti]),'nu',nu,'def',defi,'isoL',isoL,'isoR',isoR,flush=True)
            if defi>0:
                found+=1
                if found>=10: break
        results[pairname]={'min_conflict_outside_box':int(C[outside].min()),'tested':tested,'deficient_count':found,'records':recs[:20]}
        np.save(OUT/('cross_hist_%s.npy'%pairname),H)
    results['elapsed_s']=round(time.time()-t0,1)
    (OUT/'cross_code_matching_results.json').write_text(json.dumps(results,indent=1))
    print('done elapsed',round(time.time()-t0,1))

if __name__=='__main__': main()
