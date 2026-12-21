#!/usr/bin/env python3
"""Lead Round-2 diagnostic: long SCS on finalized VQ model, FULL 4957 vars + 749 equality rows (row-major).
NOT a certificate. Args: max_iters time_limit eps tag"""
import json, sys, time
from pathlib import Path
import numpy as np, scipy.sparse as sp
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"; MODEL=HERE.parents[1]/"model"
A=sp.load_npz(MODEL/"VQ_full_Apsd_rowmajor.npz").tocsc()
Ain=sp.load_npz(MODEL/"VQ_full_Aineq44.npz").tocsc()
Aeq=sp.load_npz(MODEL/"VQ_full_Aeq749.npz").tocsr().astype(np.float64).tocsc()
b=np.load(MODEL/"VQ_full_bpsd.npy"); bin_=np.load(MODEL/"VQ_full_bineq.npy")
q=np.load(MODEL/"VQ_full_q.npy"); dims=np.load(MODEL/"VQ_psd_dims.npy").tolist()
Aall=sp.vstack([Aeq,Ain,A]).tocsc(); ball=np.concatenate([np.zeros(Aeq.shape[0]),bin_,b])
neq=int(Aeq.shape[0]); cones={"z":neq,"l":44,"s":dims}
maxit=int(sys.argv[1]) if len(sys.argv)>1 else 20000
tl=float(sys.argv[2]) if len(sys.argv)>2 else 900.0
eps=float(sys.argv[3]) if len(sys.argv)>3 else 1e-7
tag=sys.argv[4] if len(sys.argv)>4 else "longF1"
import scs
t0=time.time()
sol=scs.solve({"A":Aall,"b":ball,"c":q},cones,verbose=True,max_iters=maxit,eps_abs=eps,eps_rel=eps,time_limit_secs=tl)
el=time.time()-t0; info=sol["info"]; x=sol["x"]
rec={"solver":"SCS","version":scs.__version__,"diagnostic_only":True,"tag":tag,
 "model":"VQ-strengthened FULL 4957 vars + 749 eq + 44 ineq + 32 PSD blocks (row-major), 33,048 svec rows",
 "settings":{"max_iters":maxit,"time_limit_secs":tl,"eps":eps},"elapsed_s":el,"status":info["status"],"iters":info["iter"],
 "pobj":info.get("pobj"),"dobj":info.get("dobj"),"pres":info.get("res_pri"),"dres":info.get("res_dual"),"gap":info.get("gap"),
 "Aall_nnz":int(Aall.nnz)}
if x is not None:
    rec["p"]=float(x[0]); rec["x_l2"]=float(np.linalg.norm(x))
    rec["eq_max"]=float(np.max(np.abs(Aeq@x))); rec["ineq_viol"]=float(np.max(np.maximum(Ain@x-bin_,0)))
    off=0; mine=1e9; bm={}
    labels=json.loads((MODEL/"VQ_psd_labels.json").read_text())["labels"]
    for k,d in enumerate(dims):
        cnt=d*(d+1)//2; v=b[off:off+cnt]-A[off:off+cnt,:]@x
        M=np.zeros((d,d)); r=0
        for i in range(d):
            for j in range(i,d):
                val=v[r]/np.sqrt(2.0) if i!=j else v[r]; M[i,j]=val; M[j,i]=val; r+=1
        ev=float(np.linalg.eigvalsh(M)[0]); bm[labels[k]]=ev; mine=min(mine,ev); off+=cnt
    rec["min_psd_eig"]=mine; rec["blocks_negative"]=[(k,float(v)) for k,v in bm.items() if v<-1e-8]; rec["block_min_eigs"]=bm
    np.savez_compressed(OUT/f"scs_{tag}_xy.npz",x=x,y=(sol.get("y") if sol.get("y") is not None else np.array([])),s=(sol.get("s") if sol.get("s") is not None else np.array([])))
    print("p",rec["p"],"dobj",rec["dobj"],"eq",rec["eq_max"],"ineq",rec["ineq_viol"],"min_eig",mine,flush=True)
(OUT/f"scs_{tag}.json").write_text(json.dumps(rec,indent=1))
print("saved",OUT/f"scs_{tag}.json")
