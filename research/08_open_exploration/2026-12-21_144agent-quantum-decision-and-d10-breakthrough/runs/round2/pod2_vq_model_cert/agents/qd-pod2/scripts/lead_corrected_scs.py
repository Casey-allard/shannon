#!/usr/bin/env python3
"""Lead qd-pod2: independent SCS diagnostic on the SIGN-CORRECTED V_Q model.

The Round-2 Pod1 export stores the 10 V_Q PSD blocks with A_rows = +R (where
R x = svec(K_V(x))) while the conic convention is A x + s = b, b_VQ = 0.
That makes slack = -svec(K_V), i.e. enforces K_V <= 0 (invalid).  Here we
negate the VQ tail rows so slack = +svec(K_V) ⪰ 0, the intended valid model.
Diagnostic only (SCS not a certificate).
"""
from __future__ import annotations
import json, time, os, hashlib
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CAMPAIGN = HERE.parents[5]
MODEL = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"


def svec_to_mat(v, d):
    M = np.zeros((d, d))
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def main():
    t0 = time.time()
    A = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    dims = [int(x) for x in np.load(MODEL / "VQ_psd_dims.npy")]
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
    # sign audit
    V = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    R0 = V["R0"].astype(np.float64)
    a0 = A[19496].toarray().ravel()
    sha_row = hashlib.sha256((MODEL / "VQ_full_Apsd_rowmajor.npz").read_bytes()).hexdigest()
    sign_issue = dict(
        max_abs_A19496_minus_R0row0=float(np.max(np.abs(a0 - R0[0]))),
        max_abs_A19496_plus_R0row0=float(np.max(np.abs(a0 + R0[0]))),
        sha256_VQ_full_Apsd_rowmajor=sha_row,
    )
    # auto-detect current export sign: expected corrected export has A_vq = -R
    if sign_issue["max_abs_A19496_plus_R0row0"] < sign_issue["max_abs_A19496_minus_R0row0"]:
        sign_issue["export_state"] = "corrected_A_vq_minus_R_used_as_is"
        sign_issue["negated_by_script"] = False
    else:
        sign_issue["export_state"] = "pre_fix_A_vq_plus_R_negated_by_script"
        sign_issue["negated_by_script"] = True
        A = sp.vstack([A[:19496], -A[19496:]], format="csr")
    assert A.shape[0] == 33048
    print(json.dumps(sign_issue), flush=True)
    A_corr = sp.vstack([Aeq, Aineq, A], format="csc")
    b = np.concatenate([np.zeros(Aeq.shape[0]), bineq, bpsd])
    cones = {"z": int(Aeq.shape[0]), "l": int(Aineq.shape[0]), "s": dims}
    import scs
    maxit = int(os.environ.get("SCS_MAXIT", "4000"))
    tl = float(os.environ.get("SCS_TL", "300"))
    print("SCS start shape", A_corr.shape, "nnz", A_corr.nnz, "maxit", maxit, "tl", tl, flush=True)
    sol = scs.solve({"A": A_corr, "b": b, "c": q}, cones, verbose=True,
                    max_iters=maxit, eps_abs=1e-5, eps_rel=1e-5,
                    time_limit_secs=tl)
    info = sol["info"]
    rec = {
        "solver": "SCS", "version": scs.__version__, "diagnostic_only": True,
        "model": "SIGN-CORRECTED VQ-tail (A_vq=-R): valid K_V>=0",
        "sign_issue": sign_issue,
        "elapsed_s": float(time.time() - t0),
        "status": info.get("status"), "iters": info.get("iter"),
        "pobj": info.get("pobj"), "dobj": info.get("dobj"),
        "pres": info.get("res_pri"), "dres": info.get("res_dual"),
        "maxit": maxit, "time_limit_s": tl,
    }
    x = sol.get("x")
    if x is not None:
        rec["p"] = float(x[0])
        rec["eq_max"] = float(np.max(np.abs(Aeq @ x)))
        rec["ineq_viol"] = float(np.max(np.maximum(Aineq @ x - bineq, 0)))
        # PSD slacks s=b-Ax for corrected model
        off = 0
        mine = 1e9
        bm = {}
        for k, d in enumerate(dims):
            cnt = d * (d + 1) // 2
            sl = bpsd[off:off + cnt] - A[off:off + cnt, :] @ x
            Mat = svec_to_mat(sl, d)
            ev = np.linalg.eigvalsh(Mat)
            bm[labels[k]] = float(ev[0])
            mine = min(mine, float(ev[0]))
            off += cnt
        rec["min_psd_eig"] = float(mine)
        rec["block_min_eigs"] = bm
        np.savez_compressed(OUT / "lead_scs_corrected_x.npz", x=x)
    (OUT / "lead_scs_corrected.json").write_text(json.dumps(rec, indent=2))
    print(json.dumps({k: rec.get(k) for k in ("status", "iters", "p", "dobj", "pres", "dres", "min_psd_eig", "eq_max", "ineq_viol", "elapsed_s")}, indent=2), flush=True)


if __name__ == "__main__":
    main()
