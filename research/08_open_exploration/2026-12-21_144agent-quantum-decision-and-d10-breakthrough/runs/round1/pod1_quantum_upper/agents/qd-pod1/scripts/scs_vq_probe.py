#!/usr/bin/env python3
"""Lead diagnostic (NOT a certificate): SCS on tightened m=11 K-lift + valid optional V_Q Gram blocks.
Variables: full 4957. Constraints: 746 augmented equalities (old+zeros+sum rules), 44 ineq, 22 old+K PSD blocks,
+ 10 V_Q Gram blocks (K_V=[[L_H2,L_HVQ],[L_HVQ*,L_VQ2]]) built by build_vq_blocks.py."""
import json, sys, time
from pathlib import Path
import numpy as np, scipy.sparse as sp
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
EXP=Path("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")
Araw=sp.load_npz(EXP/"A.npz").tocsc(); braw=np.load(EXP/"b.npy"); qraw=np.load(EXP/"q.npy")
meta=json.loads((EXP/"block_metadata.json").read_text()); dims=[p["nreal"] for p in meta["psd_meta"]]
psd_end=sum(p["row_count"] for p in meta["psd_meta"]); neq=meta["n_zero_rows"]; nineq=meta["n_nonneg_rows"]
Apsd=Araw[:psd_end]; bpsd=braw[:psd_end]; Aineq=Araw[psd_end+neq:psd_end+neq+nineq]; bineq=braw[psd_end+neq:psd_end+neq+nineq]
Aaug=sp.load_npz(OUT/"A_aug_rows.npz").tocsc(); naug=Aaug.shape[0]
V=np.load(OUT/"vq_blocks.npz"); vmeta=json.loads((OUT/"vq_blocks_meta.json").read_text())["blocks"]
Vrows=[sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(len(vmeta))]
Vdims=[m["nreal"] for m in vmeta]; Vtot=sum(m["rows"] for m in vmeta)
A=sp.vstack([Aaug, Aineq, Apsd]+Vrows).tocsc()
b=np.concatenate([np.zeros(naug), bineq, bpsd, np.zeros(Vtot)])
cones={"z":naug,"l":nineq,"s":dims+Vdims}
import scs
maxit=int(sys.argv[1]) if len(sys.argv)>1 else 3000
tl=float(sys.argv[2]) if len(sys.argv)>2 else 120.0
t0=time.time()
sol=scs.solve({"A":A,"b":b,"c":qraw},cones,verbose=True,max_iters=maxit,eps_abs=1e-5,eps_rel=1e-5,time_limit_secs=tl)
el=time.time()-t0; info=sol["info"]; x=sol["x"]
print("elapsed",el,"status",info["status"],"iters",info["iter"],"pobj",info.get("pobj"),"dobj",info.get("dobj"))
rec={"solver":"SCS","version":scs.__version__,"diagnostic_only":True,
 "model":"tightened K-lift (746 aug eq, 44 ineq, 22 PSD blocks) + 10 valid V_Q Gram blocks (13,552 svec rows)",
 "elapsed_s":el,"status":info["status"],"iters":info["iter"],"pobj":info.get("pobj"),"dobj":info.get("dobj"),
 "pres":info.get("res_pri"),"dres":info.get("res_dual")}
if x is not None:
    rec["p"]=float(x[0]); rec["x_l2"]=float(np.linalg.norm(x))
    rec["aug_eq_max"]=float(np.max(np.abs(Aaug@x))) if Aaug.nnz else 0.0
    rec["ineq_viol"]=float(np.max(np.maximum(Aineq@x-bineq,0)))
    off=0; mine=1e9; bm={}
    for k,d in enumerate(dims):
        cnt=d*(d+1)//2; v=bpsd[off:off+cnt]-Apsd[off:off+cnt,:]@x
        M=np.zeros((d,d)); rr=0
        for i in range(d):
            for j in range(i,d):
                val=v[rr]/np.sqrt(2.0) if i!=j else v[rr]; M[i,j]=val; M[j,i]=val; rr+=1
        ev=float(np.linalg.eigvalsh(M)[0]); bm["K0_"+meta["psd_meta"][k]["label"]]=ev; mine=min(mine,ev); off+=cnt
    for k,m in enumerate(vmeta):
        d=m["nreal"]; v=V[f"R{k}"].astype(np.float64)@x
        M=np.zeros((d,d)); rr=0
        for i in range(d):
            for j in range(i,d):
                val=v[rr]/np.sqrt(2.0) if i!=j else v[rr]; M[i,j]=val; M[j,i]=val; rr+=1
        ev=float(np.linalg.eigvalsh(M)[0]); bm["VQ_"+m["name"]]=ev; mine=min(mine,ev)
    rec["min_psd_eig"]=mine; rec["block_min_eigs"]=bm
    np.savez_compressed(OUT/"scs_vq_x.npz", x=x, y=(sol.get("y") if sol.get("y") is not None else np.array([])))
    print("p",rec["p"],"aug_eq_max",rec["aug_eq_max"],"ineq_viol",rec["ineq_viol"],"min_eig",mine)
(OUT/"scs_vq_probe.json").write_text(json.dumps(rec,indent=1))
