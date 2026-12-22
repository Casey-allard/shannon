#!/usr/bin/env python3
"""Independent exhaustive all-coefficient enumeration of p_+ over linear
functionals supported on <=4 ambient coordinates (F7^21 / F7^24).
For each subset S compute slice masses h over F7^k of the pair set and
p_+(a)=sum_r h[r] 1(a.r in {+-1}) for all a in F7^k."""
import sys, time, itertools, json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; RUNS=HERE.parents[4]
P100=RUNS/'phase100/pod_e_entropy/members/c7-e-w2/outputs'
name=sys.argv[1]; K=int(sys.argv[2]) if len(sys.argv)>2 else 4
P=np.load(OUT/f'pairs_{name}.npz'); D=np.load(P100/f'D_{name}.npz')['D'].astype(np.int64)%7
Y=D[P['pair_rows']]; w=P['w'].astype(np.int64); q=P['q'].astype(np.float64)
n=Y.shape[1]
best=(-1,None,None); t0=time.time(); cnt=0
for S in itertools.combinations(range(n),K):
    S=list(S); N=7**K
    pow7=np.array([7**(K-1-j) for j in range(K)],dtype=np.int64)
    idx=(Y[:,S]@pow7)
    h=np.bincount(idx,weights=q,minlength=N).astype(np.float32)
    if cnt==0:
        digs=np.array(np.unravel_index(np.arange(N),(7,)*K),dtype=np.int64).T  # N x K
        M=np.zeros((N,N),dtype=np.float32)
        r=digs; a=digs
        for st in range(0,N,256):
            s=(a[st:st+256]@r.T)%7
            M[st:st+256]=(s==1)|(s==6)
        hist={}
    p=M@h
    j=int(np.argmax(p)); val=float(p[j])
    hist[K]=hist.get(K,0)
    if val>best[0]:
        best=(val,S,digs[j].astype(int).tolist()); print('new best',name,'K',K,'pp',val,'S',S,'a',best[2],'sec',round(time.time()-t0,1),flush=True)
    cnt+=1
print('DONE',name,'K',K,'subsets',cnt,'sec',round(time.time()-t0,2),'best',best,flush=True)
json.dump({'name':name,'K':K,'subsets':cnt,'sec':time.time()-t0,'best_pp':best[0],'best_S':best[1],'best_a':best[2]},open(OUT/f'support4_all_{name}.json','w'))
