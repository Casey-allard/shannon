#!/usr/bin/env python3
"""Independent re-verification of saved d=11 candidates with common/c7sq.

Loads saved Q, theta, lam, rho, betas; reconstructs lam=sqrt(softmax(theta)),
rho=diag(lam^2), betas=(Q*lam)^* (Q*lam) from scratch; then runs the shared
common/c7sq.verify_ensemble on the reconstructed ensemble and also compares
with the stored arrays.  No weight is given to the stored residual fields.
"""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
sys.path.insert(0, str(HERE))
import d11lib as d11
ARR = AGENT / "outputs/arrays"
paths = sys.argv[1:] or [str(ARR / "best_residual.npz"), str(ARR / "best_Fo.npz")]
out = []
for p in paths:
    p = Path(p)
    with np.load(p) as z:
        Q = np.asarray(z["Q"], dtype=np.complex128)
        th = np.asarray(z["theta"], dtype=np.float64)
        lam_saved = np.asarray(z["lam"], dtype=np.float64)
        rho_saved = np.asarray(z["rho"], dtype=np.complex128)
        b_saved = np.asarray(z["betas"], dtype=np.complex128)
    th_s = th - th.max()
    e = np.exp(th_s)
    re = e / e.sum()
    lam = np.sqrt(re)
    X = Q * lam[None, None, None, :]
    rho = np.diag((lam ** 2).astype(np.complex128))
    T = np.matmul(np.conj(np.swapaxes(X, -1, -2)), X)
    T = 0.5 * (T + np.conj(np.swapaxes(T, -1, -2)))
    Qf = Q.reshape(11, -1, 11)
    G = Qf.conj().transpose(0, 2, 1) @ Qf
    v = d11.c7sq.verify_ensemble(rho, T, tol=1e-12)
    d = {
        "path": str(p.relative_to(AGENT)) if p.is_relative_to(AGENT) else str(p),
        "K": int(Q.shape[2]), "Q_orth_err": float(np.max(np.abs(G - np.eye(11)[None]))),
        "lam_vs_saved": float(np.max(np.abs(lam - lam_saved))),
        "rho_vs_saved": float(np.max(np.abs(rho - rho_saved))),
        "betas_vs_saved": float(np.max(np.abs(T - b_saved))),
        "trace_rho": float(np.trace(rho).real),
        "sum_residual": v["sum_residual"],
        "cross_product_fro_max": v["cross_product_fro_max"],
        "residual_metric": v["residual_metric"],
        "min_eig_rho": v["min_eig_rho"],
        "min_eig_beta": v["min_eig_beta"],
        "hermiticity_rho": v["hermiticity_rho"],
        "hermiticity_beta_max": v["hermiticity_beta_max"],
        "feasible_numeric_1e-12": bool(v["feasible_numeric_1e-12"]),
        "Fo": None, "F2": None,
    }
    # Fo, F2 from reconstructed betas
    F2 = 0.0
    T2 = T @ T
    mx = 0.0
    for i in range(11):
        for j in range(i + 1, 11):
            Gij = np.real(np.einsum("uab,vba->uv", T2[i], T2[j]))
            vals = Gij[d11.M > 0]
            F2 += float(vals.sum())
            mx = max(mx, float(vals.max()))
    d["F2_from_arrays"] = F2
    d["cross_from_F2sqrt"] = float(np.sqrt(max(0.0, mx)))
    d["Fo_from_arrays"] = float(d11.core_terms(Q, th, objective="Fo", is_theta=True)[0])
    out.append(d)
    print(json.dumps(d, indent=1))
with open(AGENT / "outputs/summaries/verify_top.json", "w") as f:
    json.dump(out, f, indent=1)
