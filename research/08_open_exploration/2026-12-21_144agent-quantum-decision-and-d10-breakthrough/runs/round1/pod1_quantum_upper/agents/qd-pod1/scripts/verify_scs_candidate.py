#!/usr/bin/env python3
"""Lead: map SCS reduced candidate back to full 4,957 vars and evaluate RAW exported constraints."""
import json
from pathlib import Path
import numpy as np, scipy.sparse as sp
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
EXP=Path("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")
A=sp.load_npz(EXP/"A.npz").tocsc(); A.eliminate_zeros()
b=np.load(EXP/"b.npy"); q=np.load(EXP/"q.npy")
meta=json.loads((EXP/"block_metadata.json").read_text())
dims=[p["nreal"] for p in meta["psd_meta"]]
psd_end=sum(p["row_count"] for p in meta["psd_meta"]); neq=meta["n_zero_rows"]; nineq=meta["n_nonneg_rows"]
red=np.load(OUT/"scs_probe_x.npz")
xr=red["x"]
rm=np.load(OUT/"reduction_map.npz")
T=sp.csc_matrix((rm["T_data"],rm["T_indices"],rm["T_indptr"]),shape=tuple(rm["T_shape"]))
xf=np.asarray(T@xr).ravel()
print("x_full shape",xf.shape,"p",xf[0],"zero cols max",np.max(np.abs(xf[rm["zero_cols"]])))
# original row order: PSD first, eq, ineq
Apsd=A[:psd_end]; Aeq=A[psd_end:psd_end+neq]; Aineq=A[psd_end+neq:psd_end+neq+nineq]
s_eq=Aeq@xf-b[psd_end:psd_end+neq]
s_ineq=Aineq@xf-b[psd_end+neq:psd_end+neq+nineq]
print("eq abs max",np.max(np.abs(s_eq)),"ineq violation max",np.max(np.maximum(s_ineq,0)))
# PSD slacks: svec = b - A x (raw PSD rows)
off=0; mine=1e9; rec={}
for k,d in enumerate(dims):
    cnt=d*(d+1)//2
    v=b[off:off+cnt]-(Apsd[off:off+cnt,:]@xf)
    M=np.zeros((d,d)); r=0
    for i in range(d):
        for j in range(i,d):
            val=v[r]/np.sqrt(2.0) if i!=j else v[r]
            M[i,j]=val; M[j,i]=val; r+=1
    ev=np.linalg.eigvalsh(M); rec[meta["psd_meta"][k]["label"]]={"min":float(ev[0]),"max":float(ev[-1])}
    mine=min(mine,float(ev[0])); off+=cnt
print("raw PSD min eig",mine)
print("most negative blocks:", sorted(rec.items(), key=lambda kv:kv[1]["min"])[:6])
out={"p":float(xf[0]),"eq_max_abs":float(np.max(np.abs(s_eq))),"ineq_viol_max":float(np.max(np.maximum(s_ineq,0))),
     "psd_min_eig":mine,"blocks":rec,"note":"SCS diagnostic candidate evaluated on raw prior w06 export; not a rational certificate"}
(OUT/"scs_candidate_raw_check.json").write_text(json.dumps(out,indent=1))
