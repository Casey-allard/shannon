#!/usr/bin/env python3
"""Lead: benchmark direct CLARABEL on cleaned reduced m=11 K-lift (4,378 free vars).
Run with args: time_limit_secs max_iter tag"""
import json, sys, time
from pathlib import Path
import numpy as np, scipy.sparse as sp
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
A=sp.load_npz(OUT/"Ared.npz").tocsc()
b=np.load(OUT/"bord.npy"); q=np.load(OUT/"qred.npy")
neq,nineq,psd_end=53,44,19496
meta=json.loads(Path("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/block_metadata.json").read_text())
dims=[p["nreal"] for p in meta["psd_meta"]]
# rows: 44 ineq then PSD
Au=sp.vstack([A[neq:neq+nineq], A[neq+nineq:]]).tocsc()
bu=np.concatenate([b[neq:neq+nineq], b[neq+nineq:]])
import clarabel
tlim=float(sys.argv[1]) if len(sys.argv)>1 else 60.0
maxit=int(sys.argv[2]) if len(sys.argv)>2 else 20
tag=sys.argv[3] if len(sys.argv)>3 else "bench"
P=sp.csc_matrix((A.shape[1],A.shape[1]))
s=clarabel.DefaultSettings(); s.verbose=True; s.time_limit=tlim; s.max_iter=maxit
s.tol_gap_abs=1e-8; s.tol_gap_rel=1e-8; s.tol_feas=1e-8
cones=[clarabel.NonnegativeConeT(nineq)]+[clarabel.PSDTriangleConeT(d) for d in dims]
t0=time.time(); print("build solver...",A.shape,Au.nnz,flush=True)
solver=clarabel.DefaultSolver(P,q,Au,bu,cones,s)
print("setup",time.time()-t0,flush=True); t1=time.time()
try:
    sol=solver.solve(); err=None
except Exception as e:
    sol=None; err=f"{type(e).__name__}: {e}"
el=time.time()-t1
rec={"tag":tag,"solver":"CLARABEL","wall_s":el,"setup_s":t1-t0,"error":err,"time_limit":tlim,"max_iter":maxit}
if sol is not None:
    rec.update(status=str(sol.status),iterations=int(getattr(sol,"iterations",-1)),solve_time=float(getattr(sol,"solve_time",float("nan"))),
               obj_val=float(getattr(sol,"obj_val",float("nan"))),obj_val_dual=float(getattr(sol,"obj_val_dual",float("nan"))),
               r_prim=float(getattr(sol,"r_prim",float("nan"))),r_dual=float(getattr(sol,"r_dual",float("nan"))))
    if sol.x is not None:
        x=np.asarray(sol.x); rec["p"]=float(x[0]); rec["x_l2"]=float(np.linalg.norm(x))
        np.savez_compressed(OUT/f"clarabel_{tag}.npz", x=x, z=np.asarray(sol.z) if sol.z is not None else np.array([]))
        # primal PSD min eig from b-Ax
        off=nineq; mine=1e9; ee={}
        for k,d in enumerate(dims):
            cnt=d*(d+1)//2
            v=bu[off:off+cnt]-Au[off:off+cnt,:]@x
            M=np.zeros((d,d)); r=0
            for i in range(d):
                for j in range(i,d):
                    val=v[r]/np.sqrt(2.0) if i!=j else v[r]
                    M[i,j]=val; M[j,i]=val; r+=1
            ev=float(np.linalg.eigvalsh(M)[0]); ee[f"b{k}"]=ev; mine=min(mine,ev); off+=cnt
        rec["min_psd_eig"]=mine; rec["block_min_eigs"]=ee
        rec["ineq_viol"]=float(np.max(np.maximum(Au[:nineq,:]@x-bu[:nineq],0)))
    else: rec["note"]="no x"
(OUT/f"clarabel_{tag}.json").write_text(json.dumps(rec,indent=1))
print(json.dumps({k:v for k,v in rec.items() if k not in ("block_min_eigs",)},indent=1))
