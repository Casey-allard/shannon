#!/usr/bin/env python3
"""HiGHS LP diagnostic on the diagonal relaxation of the V_Q-strengthened SDP.

The LP keeps the 749 equality rows, the 44 nonnegativity rows and only the
DIAGONAL entries of all 32 PSD blocks (a valid necessary condition B_k(x)>=0).
It tests whether an LP-level (diagonal-dual) certificate could exclude m=11.

Usage: python3 -B -W error lp_highs.py
"""
from __future__ import annotations
import json
import os
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[7]
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = CAMP / "runs/round2/pod1_quantum_upper_vq/model"
OUT = HERE / "outputs"


def main():
    t0 = time.time()
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    Apsd_c = sp.load_npz(MODEL / "VQ_full_Apsd_colmajor.npz").tocsr()
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    dims = np.load(MODEL / "VQ_psd_dims.npy")
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())

    # column-major upper triangle: column j has entries i=0..j; diagonal (j,j)
    # is the last entry of column j, index j(j+1)/2 + j = j(j+3)/2.
    diag_rows = []
    off = 0
    for k, d in enumerate(dims):
        d = int(d)
        for j in range(d):
            diag_rows.append(off + j * (j + 3) // 2)
        off += d * (d + 1) // 2
    diag_rows = np.array(diag_rows, dtype=np.int64)
    Adiag = Apsd_c[diag_rows].tocsr()
    bdiag = bpsd[diag_rows]
    A_ub = sp.vstack([Aineq, Adiag], format="csr")
    b_ub = np.concatenate([bineq, bdiag])
    c = q.copy()
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=Aeq, b_eq=np.zeros(Aeq.shape[0]),
                  bounds=[(None, None)] * int(q.shape[0]), method="highs")
    rec = {
        "framework": "scipy.optimize.linprog(method='highs') on diagonal relaxation",
        "n_vars": int(q.shape[0]),
        "n_eq": int(Aeq.shape[0]),
        "n_ub_rows": int(A_ub.shape[0]),
        "n_ineq44": int(Aineq.shape[0]),
        "n_diag_rows": int(Adiag.shape[0]),
        "status": int(res.status),
        "message": str(res.message),
        "fun_qx": (None if res.fun is None else float(res.fun)),
        "p_max": (None if res.x is None else float(res.x[0])),
        "one_over_49": 1.0 / 49.0,
        "elapsed_s": round(time.time() - t0, 3),
    }
    if res.x is not None:
        rec["Aeq749_inf"] = float(np.max(np.abs(Aeq @ res.x)))
        rec["Aineq44_violation"] = float(np.max(Aineq @ res.x - bineq))
        rec["diag_violation"] = float(np.max(Adiag @ res.x - bdiag))
        rec["p_minus_one_over_49"] = float(res.x[0] - 1.0 / 49.0)
        np.savez_compressed(OUT / "lp_highs_x.npz", x=res.x)
    (OUT / "lp_highs.json").write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
    print(json.dumps(rec, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
