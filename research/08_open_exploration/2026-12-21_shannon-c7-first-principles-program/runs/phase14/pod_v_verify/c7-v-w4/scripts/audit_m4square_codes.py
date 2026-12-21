#!/usr/bin/env python3
"""Audit Pod S phase14 G=Q_(1,1,2,3) bounds: alpha15 witness, product A x A 225 zero-conflict, lift size 49*225=11025, targets, clique counts."""
import numpy as np, json, itertools
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs"
A=np.load(base+"/phase12/pod_s_spectral/w3_alpha_quotients/outputs/A_E_1123.npy")
w=np.load(base+"/phase12/pod_s_spectral/w3_alpha_quotients/outputs/ind_E_1123_ils.npy")
A=A.astype(int); w=list(map(int,w))
out={"shape":A.shape,"symmetric":bool(np.array_equal(A,A.T)),"diag_zero":bool(np.all(np.diag(A)==0)),"regular_vals":sorted(set(A.sum(axis=1).tolist())),"edges":int(A.sum()//2),
     "alpha_witness_size":len(w),"alpha_witness_distinct":len(set(w))==len(w),"alpha_witness_conflicts":int(sum(A[w[i],w[j]] for i in range(len(w)) for j in range(i+1,len(w)))),
     "product_size":len(w)**2,"lift_size_49x":49*len(w)**2,"target226_lift":49*226,"target248_lift":49*248}
# product conflicts in G strong G: (x,y) adj (x',y') iff (x==x' or A[x,x']==1) and (y==y' or A[y,y']==1) and not identical
conf=0; n=len(w); pairs=[(w[i],w[j]) for i in range(n) for j in range(n)]
for a in range(len(pairs)):
    x,y=pairs[a]
    for b in range(a+1,len(pairs)):
        xp,yp=pairs[b]
        if (x==xp or A[x,xp]) and (y==yp or A[y,yp]): conf+=1
out["product_conflicts"]=conf
# clique list summary
cl=json.load(open(base+"/phase14/pod_s_spectral/w1_rowfibre_cover/outputs/cliques_1123.json"))
# inspect structure and count sizes if list
out["clique_json_type"]=type(cl).__name__
if isinstance(cl,dict):
    out["clique_json_keys"]=list(cl.keys())[:8]
    for k,v in cl.items():
        if isinstance(v,list): out["clique_len_"+k]=len(v)
        elif isinstance(v,(int,float,str)): out["clique_"+k]=v
elif isinstance(cl,list):
    out["clique_len"]=len(cl); out["cliques_example_len"]=len(cl[0]) if cl else None
print(json.dumps(out,indent=2))
