#!/usr/bin/env python3
"""Independent direct-SCS cross-check of the CORRECTED-sign V_Q model.

Uses our own assembly from Round-1 primitives (A_VQ=-Rstack, rowmajor svec,
which SCS expects) and scs.solve directly (no CVXPY).  Mirrors Pod1's
settings (max_iters=4000, eps=1e-5, time_limit=150s) to isolate the sign
erratum from framework/scaling differences.
"""
from __future__ import annotations
import argparse, json, os, time
from pathlib import Path
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, scipy.sparse as sp, scs

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[7]
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = CAMP / "runs/round2/pod1_quantum_upper_vq/model"
P1R1OUT = CAMP / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
OUT = HERE / "outputs"

def evaluate(x, Aeq, Aineq, bineq, Apsd_c, bpsd, dims, q, labels):
    rec = {"x0": float(x[0]), "objective_qx": float(q @ x), "x_l2": float(np.linalg.norm(x)),
           "Aeq749_inf": float(np.max(np.abs(Aeq @ x))),
           "Aineq44_violation": float(np.max(Aineq @ x - bineq)),
           "min_psd_eig": None, "min_psd_block": None}
    off = 0; mine = 1e9; mink = None
    for k, d in enumerate(dims):
        d = int(d); cnt = d*(d+1)//2
        s = bpsd[off:off+cnt] - Apsd_c[off:off+cnt] @ x
        M = np.zeros((d,d)); pos = 0
        for j in range(d):
            for i in range(j+1):
                val = s[pos]
                if i == j: M[i,i] = val
                else:
                    v = val/np.sqrt(2.0); M[i,j] = v; M[j,i] = v
                pos += 1
        ev = float(np.linalg.eigvalsh(M)[0])
        if ev < mine: mine, mink = ev, labels["labels"][k]
        off += cnt
    rec["min_psd_eig"] = mine; rec["min_psd_block"] = mink
    return rec

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--time-limit", type=float, default=150.0)
    ap.add_argument("--max-iters", type=int, default=4000)
    ap.add_argument("--tol", type=float, default=1e-5)
    ap.add_argument("--out", default="outputs/direct_scs_corrected.json")
    args = ap.parse_args()
    t0 = time.time()
    Araw = sp.load_npz(PRIOR/"A.npz").tocsr(); braw = np.load(PRIOR/"b.npy"); q = np.load(PRIOR/"q.npy")
    meta = json.loads((PRIOR/"block_metadata.json").read_text())
    old_dims = [int(p["nreal"]) for p in meta["psd_meta"]]
    psd_end = int(sum(p["row_count"] for p in meta["psd_meta"])); neq=int(meta["n_zero_rows"]); nineq=int(meta["n_nonneg_rows"])
    Vnpz=np.load(P1R1OUT/"vq_blocks.npz"); vmeta=json.loads((P1R1OUT/"vq_blocks_meta.json").read_text())["blocks"]
    Vrows=[sp.csr_matrix(Vnpz[f"R{k}"].astype(np.float64)) for k in range(len(vmeta))]
    Apsd_rm=sp.vstack([Araw[:psd_end], *(-v for v in Vrows)], format="csr").tocsr()
    Aineq=Araw[psd_end+neq:psd_end+neq+nineq].tocsr(); bineq=braw[psd_end+neq:psd_end+neq+nineq]
    bpsd=np.concatenate([braw[:psd_end], np.zeros(sum(int(m["rows"]) for m in vmeta))])
    dims=old_dims+[int(m["nreal"]) for m in vmeta]
    labels=json.loads((MODEL/"VQ_psd_labels.json").read_text())
    Aeq=sp.load_npz(MODEL/"VQ_full_Aeq749.npz").tocsr()
    Apsd_c=sp.load_npz(MODEL/"VQ_full_Apsd_colmajor.npz").tocsr()
    A=sp.vstack([Aeq, Aineq, Apsd_rm], format="csc"); b=np.concatenate([np.zeros(Aeq.shape[0]), bineq, bpsd])
    cones={"z":int(Aeq.shape[0]), "l":int(Aineq.shape[0]), "s":dims}
    t1=time.time()
    sol=scs.solve({"A":A,"b":b,"c":q}, cones, verbose=False, max_iters=args.max_iters, eps_abs=args.tol, eps_rel=args.tol, time_limit_secs=args.time_limit)
    info=sol["info"]; x=sol["x"]
    rec={"framework":"direct scs.solve on independently assembled corrected-sign rowmajor model","scs_version":scs.__version__,
         "n_vars":int(q.shape[0]),"n_eq":int(Aeq.shape[0]),"n_ineq":int(Aineq.shape[0]),"n_psd_rows":int(Apsd_rm.shape[0]),
         "A_nnz":int(A.nnz),"setup_s":round(t1-t0,3),"solve_s":round(time.time()-t1,3),"time_limit_s":args.time_limit,
         "status":str(info["status"]),"iters":int(info["iter"]),"pobj":float(info.get("pobj")),"dobj":float(info.get("dobj")),
         "res_pri":float(info.get("res_pri")),"res_dual":float(info.get("res_dual"))}
    if x is not None and np.isfinite(x).all():
        rec["candidate"]=evaluate(x,Aeq,Aineq,bineq,Apsd_c,bpsd,dims,q,labels); rec["p"]=rec["candidate"]["x0"]
        np.savez_compressed(OUT/"direct_scs_corrected_x.npz", x=x)
    out=Path(args.out) if not os.path.isabs(args.out) else Path(args.out)
    if not out.is_absolute(): out=HERE/out
    out.write_text(json.dumps(rec,indent=2,sort_keys=True)+"\n")
    print(json.dumps(rec,indent=2,sort_keys=True))
if __name__=="__main__":
    main()
