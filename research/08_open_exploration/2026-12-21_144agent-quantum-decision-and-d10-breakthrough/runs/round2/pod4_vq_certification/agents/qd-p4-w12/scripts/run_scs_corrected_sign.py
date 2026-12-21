#!/usr/bin/env python3
"""SCS diagnostic ONLY on the Round-2 exported VQ-strengthened model with the VQ PSD rows
SIGN-CORRECTED (A_vq := -R, so slack s=b-Ax=+svec(K_V(x)) is constrained PSD).
Reads pod1 model/ read-only; writes out/scs_corrected_sign.json.
"""
import json, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scs

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE
while not (ROOT / "research").is_dir(): ROOT = ROOT.parent
R2 = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = R2 / "runs/round2/pod1_quantum_upper_vq/model"
OUT = HERE / "out"

def main():
    t0 = time.time()
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    dims = np.load(MODEL / "VQ_psd_dims.npy").tolist()
    oldrows = Apsd.shape[0] - 13552
    Apsd_fix = sp.vstack([Apsd[:oldrows], -Apsd[oldrows:]]).tocsr()
    A = sp.vstack([Aeq, Aineq, Apsd_fix]).tocsc()
    b = np.concatenate([np.zeros(Aeq.shape[0]), bineq, bpsd])
    neq = Aeq.shape[0]; nineq = Aineq.shape[0]
    cones = {"z": int(neq), "l": int(nineq), "s": dims}
    print("assembled", A.shape, "nnz", A.nnz, "after", round(time.time() - t0, 1), "s", flush=True)
    t1 = time.time()
    sol = scs.solve({"A": A, "b": b, "c": q}, cones, verbose=False, max_iters=3500,
                    eps_abs=1e-5, eps_rel=1e-5, time_limit_secs=150)
    el = time.time() - t1
    info = sol["info"]; x = sol["x"]
    rec = {"solver": "SCS", "version": scs.__version__, "diagnostic_only": True,
           "model": "Round-2 exported VQ model, VQ rows sign-corrected A_vq=-R (K_V>=0)",
           "elapsed_s": el, "status": info["status"], "iters": int(info["iter"]),
           "pobj": info.get("pobj"), "dobj": info.get("dobj"), "pres": info.get("res_pri"), "dres": info.get("res_dual")}
    if x is not None:
        rec["p"] = float(x[0]); rec["x_l2"] = float(np.linalg.norm(x))
        rec["eq749_resid_max"] = float(np.max(np.abs(Aeq @ x)))
        rec["ineq_viol_max"] = float(np.max(np.maximum(bineq - Aineq @ x, 0)))
        s = b - A @ x
        # PSD slacks for all 32 blocks; reconstruct matrices and min eig
        off = neq + nineq
        mine = 1e9; bm = {}; rr = 0
        for d in dims:
            cnt = d * (d + 1) // 2
            v = s[off + rr: off + rr + cnt]
            M = np.zeros((d, d)); k = 0
            for i in range(d):
                for j in range(i, d):
                    val = v[k] / np.sqrt(2.0) if i != j else v[k]
                    M[i, j] = val; M[j, i] = val; k += 1
            ev = float(np.linalg.eigvalsh(M)[0]); mine = min(mine, ev)
            bm[str(rr)] = ev; rr += cnt
        rec["psd_slack_min_eig"] = mine
        rec["psd_slack_min_eig_by_block_rowstart"] = bm
        rec["note"] = "slack s=b-Ax equals +svec(moment block) for all 32 PSD blocks after sign correction"
        np.savez_compressed(OUT / "scs_corrected_sign_x.npz", x=x, y=sol.get("y", np.array([])))
    (OUT / "scs_corrected_sign.json").write_text(json.dumps(rec, indent=2))
    print(json.dumps({k: rec[k] for k in rec if k not in ("psd_slack_min_eig_by_block_rowstart",)}, indent=1), flush=True)

if __name__ == "__main__":
    main()
