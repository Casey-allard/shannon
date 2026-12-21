#!/usr/bin/env python3
"""Lead diagnostic (NOT a certificate): SCS probe of cleaned reduced m=11 K-lift.
Rows of Ared: 53 equalities (now identically satisfied by parameterization), 44 nonneg, PSD blocks.
"""
import json, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
A=sp.load_npz(OUT/"Ared.npz").tocsc()
b=np.load(OUT/"bord.npy"); q=np.load(OUT/"qred.npy")
neq,nineq,psd_end=53,44,19496
# block dims from metadata
meta=json.loads(Path("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/block_metadata.json").read_text())
dims=[p["nreal"] for p in meta["psd_meta"]]
Aeq=A[:neq]; Aineq=A[neq:neq+nineq]; Apsd=A[neq+nineq:]
print("row nnz: eq",Aeq.nnz,"ineq",Aineq.nnz,"psd",Apsd.nnz, "eq max", abs(Aeq).max() if Aeq.nnz else 0,flush=True)
# drop identically-zero eq rows
keep_eq=np.flatnonzero(np.diff(Aeq.tocsr().indptr)>0)
print("nonzero eq rows",len(keep_eq),flush=True)
A2=sp.vstack([Aineq,Apsd]).tocsc()
b2=np.concatenate([b[neq:neq+nineq],b[neq+nineq:]])
cone={"z":0,"l":nineq,"s":dims}
import scs
settings=dict(verbose=True, max_iters=int(sys.argv[1]) if len(sys.argv)>1 else 500,
              eps_abs=1e-5, eps_rel=1e-5, time_limit_secs=float(sys.argv[2]) if len(sys.argv)>2 else 120.0,
              normalize=True, scale=0.1)
t0=time.time()
sol=scs.solve({"A":A2,"b":b2,"c":q},{"z":0,"l":nineq,"s":dims},**settings)
el=time.time()-t0
info=sol.get("info",{})
x=sol.get("x"); y=sol.get("y"); s=sol.get("s")
print("elapsed",el,"status",info.get("status"),"iters",info.get("iter"),"pobj",info.get("pobj"),"dobj",info.get("dobj"))
rec={"solver":"SCS","version":scs.__version__,"diagnostic_only":True,"elapsed_s":el,"info":{k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in info.items() if isinstance(v,(int,float,str,bool,type(None)))},
     "iters":info.get("iter"),"status":info.get("status"),"pobj":info.get("pobj"),"dobj":info.get("dobj")}
if x is not None:
    rec["p"]=float(x[0]); rec["x_l2"]=float(np.linalg.norm(x))
    rec["eq_resid"]=float(abs(Aeq@x).max()) if Aeq.nnz else 0.0
    rec["ineq_viol"]=float(np.max(np.maximum(Aineq@x-b[neq:neq+nineq],0)))
    # PSD min eig
    off=neq+nineq
    mine=1e9; res={}
    for k,d in enumerate(dims):
        cnt=d*(d+1)//2
        v=(b[off:off+cnt]-A[off:off+cnt,:]@x)
        M=np.zeros((d,d)); r=0
        for i in range(d):
            for j in range(i,d):
                val=v[r]/np.sqrt(2.0) if i!=j else v[r]
                M[i,j]=val; M[j,i]=val; r+=1
        ev=np.linalg.eigvalsh(M)[0]; res[f"block{k}"]=float(ev); mine=min(mine,ev)
        off+=cnt
    rec["min_psd_eig"]=float(mine); rec["block_min_eigs"]=res
    np.savez_compressed(OUT/"scs_probe_x.npz", x=x, y=(y if y is not None else np.array([])))
    print("p",rec["p"],"min eig",mine,"ineq viol",rec["ineq_viol"],"eq resid",rec["eq_resid"])
(OUT/"scs_probe.json").write_text(json.dumps(rec,indent=1,default=str))
print("saved")
