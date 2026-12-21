#!/usr/bin/env python3
"""Shift-conflict bipartite graphs of a block A in Z7^d.

For t in Z7^d outside the box, let G_A(t) be the bipartite graph with
left/right copies of A and edge (a,a') iff a - a' in t + {-1,0,1}^d.
Track the exact conflict count C_A(t) = sum_{o in box} hist(t+o) and the
maximum matching number nu_A(t) (deficiency def = |A| - nu).
"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import wd_common as wc

def load_points(path):
    p=Path(path)
    if p.suffix=='.json':
        doc=json.loads(p.read_text())
        return np.array(doc['points'],dtype=np.int64), doc
    return wc.load_txt(p,5), None

def analyze(name,P,d,time_budget=None,shift_limit=None):
    n=len(P); N=7**d; box=wc.offsets_box(d); bo=len(box)
    t0=time.time()
    H=wc.difference_hist(P,d)
    C=wc.conflict_counts_from_hist(H,d).astype(np.int64)
    allp=wc.decode(np.arange(N),d)
    inbox=np.all(np.abs(((allp+3)%7)-3)<=1,axis=1)
    outside=np.flatnonzero(~inbox)
    order=outside[np.argsort(C[outside])]
    idxmap=np.full(N,-1,dtype=np.int32); idxmap[wc.encode(P)]=np.arange(n,dtype=np.int32)
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    rows_by_i=[]
    def edges_for(t):
        offs=(t[None,:]+box)%7
        ei=[];ej=[]
        for i in range(n):
            q=(P[i][None,:]-offs)%7
            j=idxmap[wc.encode(q)]
            js=j[j>=0]
            if len(js):
                ei.append(np.full(len(js),i,dtype=np.int32)); ej.append(js.astype(np.int32))
        if not ei: return np.zeros(0,np.int32),np.zeros(0,np.int32)
        return np.concatenate(ei),np.concatenate(ej)
    results=[]
    ndef=0
    shifts_to_test = order if shift_limit is None else order[:shift_limit]
    for k,ti in enumerate(shifts_to_test):
        t=wc.decode(np.array([int(ti)]),d)[0]
        ei,ej=edges_for(t)
        assert len(ei)==C[ti], (len(ei),int(C[ti]))
        A=csr_matrix((np.ones(len(ei),dtype=np.int8),(ei,ej)),shape=(n,n))
        m=maximum_bipartite_matching(A,perm_type='column')
        nu=int((m>=0).sum()); df=n-nu
        if df>0 or k<8:
            results.append({'k':int(k),'t':t.tolist(),'conflicts':int(C[ti]),
                            'edges':int(len(ei)),'matching':nu,'deficiency':int(df)})
            print(name,'k',k,'t',t.tolist(),'C',int(C[ti]),'nu',nu,'def',df,flush=True)
        if df>0: ndef+=1
        if time_budget and time.time()-t0>time_budget: break
        if shift_limit and k+1>=shift_limit: break
        if k%200==199:
            print(name,'progress',k+1,'/',len(shifts_to_test),'elapsed',round(time.time()-t0,1),flush=True)
    out={'name':name,'d':d,'n':n,'shifts_outside_box':int(len(outside)),
         'tested':int(len(shifts_to_test)),'deficient_shifts':ndef,
         'min_conflict':int(C[outside].min()),
         'top':results[:40],'elapsed_s':round(time.time()-t0,1)}
    return out

if __name__=='__main__':
    MY=HERE.parent
    P5=wc.load_txt(MY/'inputs/d5_M367.txt',5)
    res5=analyze('d5_seed_M367',P5,5,time_budget=120.0)
    (MY/'outputs/factor_shift_d5.json').write_text(json.dumps(res5,indent=1))
    P4=wc.load_txt(MY/'inputs/d4_M108.txt',4)
    res4=analyze('d4_seed_M108',P4,4,time_budget=120.0)
    (MY/'outputs/factor_shift_d4.json').write_text(json.dumps(res4,indent=1))
    print('done')
