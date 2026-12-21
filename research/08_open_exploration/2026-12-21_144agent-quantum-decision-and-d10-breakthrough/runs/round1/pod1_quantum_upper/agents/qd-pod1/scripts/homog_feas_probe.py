#!/usr/bin/env python3
"""Lead diagnostic: HOMOGENEOUS cone feasibility C ∩ {p=1} for m=11 K-lift (direct Farkas test), SCS."""
import json, sys, time
from pathlib import Path
import numpy as np, scipy.sparse as sp
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
A=sp.load_npz(OUT/"Ared.npz").tocsc(); bord=np.load(OUT/"bord.npy"); q=np.load(OUT/"qred.npy")
neq,nineq,psd_end=53,44,19496
dims=json.loads(Path("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/block_metadata.json").read_text())["psd_meta"]
dims=[p["nreal"] for p in dims]
print("bord nz", np.flatnonzero(np.abs(bord)>1e-15), bord[np.flatnonzero(np.abs(bord)>1e-15)])
# drop zero eq rows (first 53); keep ineq+psd
Au=sp.vstack([A[neq:neq+nineq], A[neq+nineq:]]).tocsc()
bu=np.concatenate([bord[neq:neq+nineq], bord[neq+nineq:]])
n=A.shape[1]
# homogeneous: A x + s = bu*t  -> [A, -bu] [x;t] + s = 0
Ah=sp.hstack([Au, sp.csc_matrix(-bu[:,None])]).tocsc()
bh=np.zeros(Ah.shape[0])
# add p=1 equality: x[0]=1
rowp=sp.csc_matrix((np.array([1.0]),(np.array([0]),np.array([0]))), shape=(1,n+1))
Aall=sp.vstack([rowp, Ah]).tocsc()
ball=np.concatenate([[1.0], bh])
cones={"z":1,"l":nineq,"s":dims}
import scs
maxit=int(sys.argv[1]) if len(sys.argv)>1 else 5000
tl=float(sys.argv[2]) if len(sys.argv)>2 else 120.0
t0=time.time()
sol=scs.solve({"A":Aall,"b":ball,"c":np.zeros(n+1)},cones,verbose=True,max_iters=maxit,eps_abs=1e-4,eps_rel=1e-4,time_limit_secs=tl)
el=time.time()-t0; info=sol["info"]; z=sol["x"]
print("elapsed",el,"status",info["status"],"iters",info["iter"],"pres",info.get("res_pri"),"dres",info.get("res_dual"))
rec={"solver":"SCS","version":scs.__version__,"diagnostic_only":True,"problem":"homogeneous cone C ∩ {p=1}","elapsed_s":el,
     "status":info["status"],"iters":info["iter"],"p":float(z[0]),"t":float(z[n])}
# residuals
r=Aall@z - ball
rec["eq_p_resid"]=float(abs(r[0])); rec["ineq_viol"]=float(np.max(np.maximum(r[1:1+nineq],0)))
# PSD slacks: s = ball - A z for PSD rows -> here bh=0, so s = -A_h z ; from SCS we have s? use primal residual
off=1+nineq; mine=1e9; bm={}
for k,d in enumerate(dims):
    cnt=d*(d+1)//2
    v=r[off:off+cnt]  # b - A z = svec(S) up to sign: constraint A z + s = b => s=b-Az = -r
    v=-v
    M=np.zeros((d,d)); rr=0
    for i in range(d):
        for j in range(i,d):
            val=v[rr]/np.sqrt(2.0) if i!=j else v[rr]
            M[i,j]=val; M[j,i]=val; rr+=1
    ev=float(np.linalg.eigvalsh(M)[0]); mine=min(mine,ev); bm[f"b{k}"]=ev
    off+=cnt
rec["min_psd_eig"]=mine; rec["block_min_eigs"]=bm
np.savez_compressed(OUT/"homog_feas_z.npz", z=z)
(OUT/"homog_feas_probe.json").write_text(json.dumps(rec,indent=1))
print("p",rec["p"],"t",rec["t"],"min eig",mine,"ineq viol",rec["ineq_viol"],"p resid",rec["eq_p_resid"])
