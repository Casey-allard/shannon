#!/usr/bin/env python3
"""Spectral 'box theta' variants: relax non-edge equality 1 to >=1 and test laws.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
Writes ../outputs/06_box_theta_variants.json
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import cvxpy as cp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
spec = importlib.util.spec_from_file_location("cal01", HERE / "01_box_calibration.py")
cal = importlib.util.module_from_spec(spec)
sys.modules["cal01"] = cal
spec.loader.exec_module(cal)


def solve(A, mode="theta"):
    n = A.shape[0]
    ne = cal.nonedges_of(A)
    W = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [W[i, i] == 1 for i in range(n)]
    for i, j in ne:
        if mode in ("ge_lam", "ge_op", "ge_psd"):
            cons.append(W[i, j] >= 1)
        else:
            cons.append(W[i, j] == 1)
    if mode == "ge_psd":
        cons.append(W >> 0)
    if mode == "ge_op":
        cons.append(t * np.eye(n) + W >> 0)
    cons.append(t * np.eye(n) - W >> 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, max_iter=1000,
                   tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    res = {"status": prob.status, "value": None if prob.value is None else float(prob.value)}
    if W.value is not None:
        Wv = np.array(W.value); Wv = 0.5 * (Wv + Wv.T)
        # check constraints
        mne = min(Wv[i, j] for i, j in ne)
        ev = np.linalg.eigvalsh(Wv)
        res.update({
            "min_matrix_nonedges": float(mne),
            "min_eig": float(ev.min()),
            "max_eig": float(ev.max()),
            "diag_max_dev": float(np.max(np.abs(np.diag(Wv) - 1))),
        })
    return res


def main():
    A5, A7 = cal.cycle(5), cal.cycle(7)
    A52 = cal.strong_product(A5, A5)
    _, G27 = cal.build_g27()
    graphs = {"C5": A5, "C7": A7, "C5^2": A52, "G27": G27}
    out = {}
    for name, A in graphs.items():
        out[name] = {}
        for mode in ("theta", "ge_lam", "ge_op", "ge_psd"):
            r = solve(A, mode=mode)
            out[name][mode] = r
            print(name, mode, r, flush=True)
    (OUT / "06_box_theta_variants.json").write_text(json.dumps(out, indent=2, default=str))
    print("wrote", OUT / "06_box_theta_variants.json")


if __name__ == "__main__":
    main()
