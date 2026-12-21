#!/usr/bin/env python3
r"""Verify Q_H(1123) graph and 15-set witness; construct product A x A (225 pairs) in G boxtimes G; lift."""
import json, numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
p=HERE.parents[3]/"phase12/pod_s_spectral/w3_alpha_quotients/outputs"
A=np.load(p/"A_E_1123.npy").astype(np.uint8); ind=np.load(p/"ind_E_1123_ils.npy").astype(int)
N=343; Amask=sum(1<<int(y) for y in ind)
out={"graph":{"file":"A_E_1123.npy","shape":list(A.shape),"symmetric":bool(np.array_equal(A,A.T)),"zero_diagonal":bool(np.all(np.diag(A)==0)),"degree_min":int(A.sum(1).min()),"degree_max":int(A.sum(1).max()),"regular":bool(np.all(A.sum(1)==80))},
 "witness":{"file":"ind_E_1123_ils.npy","size":int(len(ind)),"independent_in_G":bool(all(A[i,j]==0 for ii,i in enumerate(ind) for j in ind[ii+1:])),"vertices":[int(x) for x in ind]}}
# product pairs
pairs=[(int(x),int(y)) for x in ind for y in ind]
# check independence in strong square: conflict if (x==x' or A[x,x']) and (y==y' or A[y,y']) for distinct pairs
conf=0
for i in range(len(pairs)):
    x,y=pairs[i]
    for j in range(i+1,len(pairs)):
        xp,yp=pairs[j]
        if (x==xp or A[x,xp]) and (y==yp or A[y,yp]): conf+=1
out["product"]={"size":len(pairs),"conflicts":conf,"independent_in_G2":conf==0,"pairs_first":[list(x) for x in pairs[:5]]}
# row-fibre structure
out["rowfibre"]={"rows_with_A":len(ind),"each_fiber_size":len(ind),"row_set_independent_in_G":out["witness"]["independent_in_G"],"N_closed_A_size":int(np.sum(np.any(A[:,ind]>0,axis=1)|np.isin(np.arange(N),ind)))}
out["lift"]={"map":"C7^8 -> G^2 quotient by H^2, |H^2|=49; preimage of independent set is independent (H cap D4={0}); H^2-invariant independent sets descend","baseline_lift_size":49*len(pairs),"target_lift_sizes":{"226":49*226,"248":49*248},"note":"225 lift=11025; 226 lift=11074; 248 lift=12152 (C7^8 words)"}
out["targets"]={"baseline_product":225,"strict_gain":226,"new_C7_8_record":248,"theta_G2_upper":"theta(G)^2=299.548039152","alpha_G":15}
with open(OUT/"01_verify_and_baseline.json","w") as f: json.dump(out,f,indent=2)
print(json.dumps({k:v for k,v in out.items() if k not in ("witness",)},indent=1)[:1500])
