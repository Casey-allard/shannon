#!/usr/bin/env python3
"""Independent bounded SCS diagnostic on the sign-corrected V_Q model,
using the reduced 4208-variable parameterisation z (x = T z).

Valid sign: round-2 corrected export A_vq = -R (rowmajor), so slack
s_VQ = b_VQ - A_VQ z = +R T z = svec(K_V(x)) >= 0.

Diagnostic only: no certificate claim.  Saves x/y/z arrays, residuals,
block min eigenvalues, dual bound D=b^T y and VQ-dual-block contributions.
"""
import json, math, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
M = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
MAXIT = int(sys.argv[1]) if len(sys.argv) > 1 else 1200
TL = float(sys.argv[2]) if len(sys.argv) > 2 else 75.0

with open(M / "VQ_psd_labels.json") as f:
    plab = json.load(f)
labels = plab["labels"]
dims = np.load(M / "VQ_psd_dims.npy").tolist()
Apsd = sp.load_npz(M / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
Aineq = sp.load_npz(M / "VQ_red4208_Aineq44.npz").tocsr()
T = sp.load_npz(M / "VQ_T_4208_float.npz").tocsr()
bpsd = np.load(M / "VQ_red4208_bpsd.npy")
bineq = np.load(M / "VQ_red4208_bineq.npy")
qred = np.load(M / "VQ_red4208_q.npy")
# verify sign of VQ tail: Apsd rows 19496: = -R @ T ; compare with R blocks sparse
P1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1"
with np.load(P1 / "outputs/vq_blocks.npz") as zz:
    Rstack = sp.csr_matrix(np.vstack([np.asarray(zz[f"R{k}"], dtype=np.float64) for k in range(10)]))
vq_red = Apsd[19496:, :]
diff_sign = vq_red + Rstack @ T
sign_maxabs = float(np.max(np.abs(diff_sign.data))) if diff_sign.nnz else 0.0
n = Aineq.shape[0] + Apsd.shape[0]
A = sp.vstack([Aineq, Apsd], format="csc")
b = np.concatenate([bineq, bpsd])
cones = {"l": int(Aineq.shape[0]), "s": dims}

import scs
print("SCS reduced corrected model: A", A.shape, "nnz", A.nnz,
      "VQ red sign maxabs", sign_maxabs, "maxit", MAXIT, "tl", TL, flush=True)
t0 = time.time()
sol = scs.solve({"A": A, "b": b, "c": qred}, cones, verbose=True,
                max_iters=MAXIT, eps_abs=1e-5, eps_rel=1e-5,
                time_limit_secs=TL)
el = time.time() - t0
info = dict(sol["info"])
z = np.asarray(sol["x"], dtype=np.float64)
y = np.asarray(sol["y"], dtype=np.float64) if sol.get("y") is not None else None
s = np.asarray(sol["s"], dtype=np.float64) if sol.get("s") is not None else None
xfull = np.asarray(T @ z).ravel()


def unpack(v, dims):
    mats = []
    off = 0
    for d in dims:
        mat = np.zeros((d, d))
        rr = off
        for i in range(d):
            for j in range(i, d):
                val = v[rr] / math.sqrt(2.0) if i != j else v[rr]
                mat[i, j] = val
                mat[j, i] = val
                rr += 1
        mats.append(mat)
        off = rr
    return mats


def eig_stats(mats, labs):
    out = {}
    for lab, mat in zip(labs, mats):
        ev = np.linalg.eigvalsh(0.5 * (mat + mat.T))
        out[lab] = {"min_eig": float(ev[0]), "max_eig": float(ev[-1])}
    return out


rec = {"solver": "SCS", "version": scs.__version__, "diagnostic_only": True,
       "model": "sign-corrected VQ tail A_vq=-R, reduced 4208 vars",
       "maxit": MAXIT, "time_limit_s": TL, "elapsed_s": el,
       "sign_check_VQred_plus_RT_maxabs": sign_maxabs,
       "status": info.get("status"), "iters": info.get("iter"),
       "pobj": info.get("pobj"), "dobj": info.get("dobj"),
       "pres": info.get("res_pri"), "dres": info.get("res_dual")}
if z.size:
    p = float(xfull[0])
    rec["p"] = p
    rec["qred_dot_z"] = float(qred @ z)
    rec["eq_max"] = float(np.max(np.abs(sp.load_npz(M / "VQ_full_Aeq749.npz") @ xfull)))
    rec["xfull_norm"] = float(np.linalg.norm(xfull))
    az = A @ z
    if s is None:
        s = b - az
    rec["primal_slack_l_min"] = float(np.min(s[:Aineq.shape[0]]))
    slacks_psd = unpack(s[Aineq.shape[0]:], dims)
    es = eig_stats(slacks_psd, labels)
    rec["block_slack_minmax"] = es
    rec["min_psd_eig"] = float(min(v["min_eig"] for v in es.values()))
if y is not None:
    yl = y[:Aineq.shape[0]]
    ys = y[Aineq.shape[0]:]
    y_mats = unpack(ys, dims)
    ey = eig_stats(y_mats, labels)
    rd = A.T @ y + qred
    D = float(b @ y)
    rec["dual"] = {
        "bTy_D": D, "minus_dobj": -float(info.get("dobj")) if info.get("dobj") is not None else None,
        "Aty_plus_qred_l2": float(np.linalg.norm(rd)),
        "Aty_plus_qred_maxabs": float(np.max(np.abs(rd))),
        "y_l_min": float(np.min(yl)),
        "y_psd_min_eig": float(min(v["min_eig"] for v in ey.values())),
        "y_psd_blocks_min_eigs": {k: v["min_eig"] for k, v in ey.items()},
        "y_psd_blocks_max_eigs": {k: v["max_eig"] for k, v in ey.items()},
    }
    # VQ rows in reduced model are rows 19496: of Apsd
    off = Aineq.shape[0]
    ys_vq = ys[19496 * 0 + 0:]  # placeholder
    # split PSD svec by blocks: old first 22 blocks, VQ last 10
    counts = [d * (d + 1) // 2 for d in dims]
    n_old = sum(counts[:22])
    ys_old = ys[:n_old]
    ys_vq = ys[n_old:]
    Aold_psd = Apsd[:19496, :]
    Avq_red = Apsd[19496:, :]
    g_vq = Avq_red.T @ ys_vq
    g_old = Aold_psd.T @ ys_old
    g_ineq = Aineq.T @ yl
    rec["dual"]["vq_effect"] = {
        "y_vq_norm": float(np.linalg.norm(ys_vq)),
        "y_old_norm": float(np.linalg.norm(ys_old)),
        "y_vq_fraction": float(np.linalg.norm(ys_vq) / max(np.linalg.norm(ys), 1e-300)),
        "norm_g_vq": float(np.linalg.norm(g_vq)),
        "norm_g_old": float(np.linalg.norm(g_old)),
        "norm_g_ineq": float(np.linalg.norm(g_ineq)),
        "residual_no_vq_l2": float(np.linalg.norm(g_old + g_ineq + qred)),
        "residual_with_vq_l2": float(np.linalg.norm(rd)),
        "y_vq_min_eig": float(min(ey[k]["min_eig"] for k in labels[22:])),
        "y_old_min_eig": float(min(ey[k]["min_eig"] for k in labels[:22])),
    }
    np.savez(OUT / "scs_reduced_corrected_arrays.npz", z=z, y=y, s=s, xfull=xfull)
with open(OUT / "scs_reduced_corrected.json", "w") as f:
    json.dump(rec, f, indent=1)
print("RESULT", json.dumps({k: v for k, v in rec.items() if k not in ("block_slack_minmax", "dual")}, indent=1), flush=True)
if "dual" in rec:
    print("DUAL", json.dumps(rec["dual"], indent=1), flush=True)
