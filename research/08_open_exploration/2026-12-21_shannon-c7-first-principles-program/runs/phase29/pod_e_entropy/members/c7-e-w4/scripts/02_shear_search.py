#!/usr/bin/env python3
"""Phase-29: shear/twist search around n6/n9 hitting bases; n12 D-trie R2/Rphi."""
import json, math, random, time, itertools, importlib.util
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
spec=importlib.util.spec_from_file_location("h4",str(HERE/"01_hitting4d_n12.py")); h4=importlib.util.module_from_spec(spec); spec.loader.exec_module(h4)
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
n9rows=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
L=[[1,2,3]]
starts={"n9best+line":h4.direct_sum_basis2([n9rows,L]),"K*+K*":h4.direct_sum_basis2([Ks,Ks]),
        "K6+K*":h4.direct_sum_basis2([K,Ks]),"K*+line+line":h4.direct_sum_basis2([Ks,L,L]),
        "K6+line+line":h4.direct_sum_basis2([K,L,L])}
rng=random.Random(20270102); t0=time.time(); rows=[]; tested=0; hits=0
for name,b0 in starts.items():
    B0=np.array(b0,dtype=int)%7
    for it in range(350):
        B=B0.copy(); nops=rng.randint(1,4)
        for _ in range(nops):
            j=rng.randrange(12); k=rng.randrange(12)
            if j==k: continue
            typ=rng.random()
            if typ<.75:
                c=rng.randrange(1,7); B[:,j]=(B[:,j]+c*B[:,k])%7
            elif typ<.88:
                c=rng.choice([1,6]); B[:,j]=(c*B[:,j])%7
            else:
                B[:,[j,k]]=B[:,[k,j]]
        if np.linalg.matrix_rank(B.astype(float))<4: continue
        hb=h4.hitting_basis(B.tolist(),12)
        if not hb["hits_34"]: continue
        hits+=1
        # dedupe by RREF rows
        M=B.copy(); r=0
        for c in range(12):
            pr=next((ii for ii in range(r,4) if M[ii,c]%7!=0),None)
            if pr is None: continue
            M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
            for ii in range(4):
                if ii!=r and M[ii,c]%7: M[ii]=(M[ii]-M[ii,c]*M[r])%7
            r+=1
            if r==4: break
        key=tuple(M.reshape(-1).tolist())
        if any(x.get("key")==key for x in rows): continue
        rr=h4.eval_basis(B.tolist(),12,"%s_shear%d"%(name,it)); rr["source"]=name; rr["key"]=key; rr["hitting"]=hb
        rows.append(rr); tested+=1
        if tested%20==0: print("tested",tested,"hits",hits,"cur min R2",min(x["R2"] for x in rows),"elapsed",round(time.time()-t0,1),flush=True)
out={"rows":rows,"n_shears_evaluated":len(rows),"n_hits":hits,"elapsed":time.time()-t0,
     "min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["R_phi"]),
     "negative_R2":[r["label"] for r in rows if r["R2"]<=0],"negative_Rphi":[r["label"] for r in rows if r["R_phi"]<=0],
     "note":"random column shears/signs/permutations around n6/n9 direct-sum bases; hitting-filtered; D-trie numeric; not exhaustive."}
with open(OUT/"shear_search.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
for r in sorted(rows,key=lambda r:r["R2"])[:10]: print(r["label"],r["source"],"R2",r["R2"],"Rphi",r["R_phi"],"Rfull",r["R_full"],"D",r["D_size"])
print("MIN R2",out["min_R2"]["label"],out["min_R2"]["R2"],"MIN Rphi",out["min_Rphi"]["label"],out["min_Rphi"]["R_phi"],"neg",out["negative_R2"],out["negative_Rphi"])
