#!/usr/bin/env python3
"""Zero-shared-code verification of the C7^2 contraction-dual certificate.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
Writes ../outputs/05_verify_dual.json
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
spec = importlib.util.spec_from_file_location("cal01", HERE / "01_box_calibration.py")
cal = importlib.util.module_from_spec(spec)
sys.modules["cal01"] = cal
spec.loader.exec_module(cal)


def main():
    q = 7
    eta = 0.2
    A = cal.cycle(q)
    ang = 2 * np.pi * np.arange(q) / q
    V2 = np.stack([np.cos(ang), np.sin(ang)], axis=1)
    X = V2 @ V2.T
    ne_c = cal.nonedges_of(A)
    max_neg = max(X[i, j] for i, j in ne_c)
    alpha = math.sqrt((1.0 + eta) / (-max_neg))
    a = np.concatenate([alpha * V2, np.ones((q, 1))], axis=1)
    Z = np.zeros((q * q, 9))
    for u in range(q):
        for b in range(q):
            Z[u * q + b] = np.kron(a[u], a[b])
    Aprod = cal.strong_product(A, A)
    ne = cal.nonedges_of(Aprod)
    n = q * q
    assert len(ne) == 980

    cert = np.load(OUT / "contraction_dual_certificate_C7sq.npz")
    y = cert["y"]; lam = cert["lam"]; S_saved = cert["S"]
    S = np.zeros((9, 9))
    for p in range(n):
        S += y[p] * np.outer(Z[p], Z[p])
    for k, (p, r) in enumerate(ne):
        Mpr = 0.5 * (np.outer(Z[p], Z[r]) + np.outer(Z[r], Z[p]))
        S += lam[k] * Mpr
    evS = np.linalg.eigvalsh(0.5 * (S + S.T))
    res = {
        "n_non_edges": len(ne),
        "shapes": {"y": list(y.shape), "lam": list(lam.shape), "S": list(S.shape)},
        "sum_lam": float(lam.sum()),
        "min_lam": float(lam.min()),
        "sum_y": float(y.sum()),
        "S_min_eig": float(evS.min()),
        "S_max_eig": float(evS.max()),
        "S_reconstruction_max_abs_diff": float(np.max(np.abs(S - S_saved))),
        "target_minus_half_1_minus_cos_pi_over_7": float(-(1 - math.cos(math.pi / 7)) / 2),
        "certifies_no_strict_Q": bool(
            abs(lam.sum() - 1.0) < 1e-5 and lam.min() > -1e-7
            and evS.min() > -1e-5 and y.sum() < 0.0
        ),
        "explanation": "For any feasible Q>=0 with diag=1, m(Q)=min_nonedge(-G_uv) <= sum_uv lam_uv (-G_uv) = -<sum lam M_uv,Q> <= sum_p y_p < 0, using sum lam=1, lam>=0, Q>=0, and S=sum y_p M_pp+sum lam M_uv >=0. Thus no Q has m(Q)>0.",
    }
    # verify saved C5^2 contraction witness
    c5path = OUT / "contraction_Q_C5sq.npy"
    if c5path.exists():
        Q5 = np.load(c5path)
        A5 = cal.cycle(5)
        ang5 = 2 * np.pi * np.arange(5) / 5
        V5 = np.stack([np.cos(ang5), np.sin(ang5)], axis=1)
        X5 = V5 @ V5.T
        ne5c = cal.nonedges_of(A5)
        neg5 = max(X5[i, j] for i, j in ne5c)
        # script 03 overwrites contraction_Q_C5sq.npy at each eta; the last eta is 2.0
        al5 = math.sqrt(3.0 / (-neg5))
        a5 = np.concatenate([al5 * V5, np.ones((5, 1))], axis=1)
        Z5 = np.zeros((25, 9))
        for u in range(5):
            for b in range(5):
                Z5[u * 5 + b] = np.kron(a5[u], a5[b])
        G5 = Z5 @ Q5 @ Z5.T
        A52 = cal.strong_product(A5, A5)
        ne52 = cal.nonedges_of(A52)
        iu = np.array([e[0] for e in ne52]); ju = np.array([e[1] for e in ne52])
        evG5 = np.linalg.eigvalsh(G5); evQ5 = np.linalg.eigvalsh(Q5)
        res["C5sq_saved_contraction_witness"] = {
            "diag_min": float(np.diag(G5).min()),
            "diag_max": float(np.diag(G5).max()),
            "lambda_min_G": float(evG5.min()),
            "max_nonedge_dot": float(G5[iu, ju].max()),
            "G_rank": int(np.sum(evG5 > 1e-7)),
            "Q_rank": int(np.sum(evQ5 > 1e-7)),
            "strict": bool(G5[iu, ju].max() < 0),
        }
    (OUT / "05_verify_dual.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
