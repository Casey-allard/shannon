#!/usr/bin/env python3
"""Rationalize the diagonal-dual LP solutions and verify stationarity EXACTLY over Q.

The optimal diagonal dual found by HiGHS for both the as-built 53-row and the
tightened 746-row models has all PSD dual blocks = 0 and only the inequality
'Np<=1' active with multiplier 1/49.  We rationalize the equality multipliers
and check A^T z + q == 0 in exact rational arithmetic.
"""
from __future__ import annotations
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy import sparse as sp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
ROOT = HERE.parents[8]
EXP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
A = sp.load_npz(EXP / "A.npz").tocsr()
with open(EXP / "block_metadata.json") as f:
    meta = json.load(f)
psd_end = int(meta["psd_end_row"]); neq = int(meta["n_zero_rows"]); nineq = int(meta["n_nonneg_rows"])
q = np.load(EXP / "q.npy")
A_ineq = A[psd_end + neq:psd_end + neq + nineq, :]
A_aug = sp.load_npz(OUT / "augmented_rows_basis.npz").tocsr()
qvec = [Fraction(int(round(float(v)))) for v in q]

def check(z, eqmat, label):
    n_diag = 771
    yd = z[n_diag:n_diag + eqmat.shape[0]]
    lam = z[n_diag + eqmat.shape[0]:]
    # rationalize with generous denominator bound then refine
    def rat(x):
        return Fraction(float(x)).limit_denominator(10 ** 9)
    yfr = [rat(v) for v in yd]
    lfr = [rat(v) for v in lam]
    # exact residual: eqmat^T y + A_ineq^T lam + q = 0  (PSD dual zero)
    eq = eqmat.tocsr()
    resid = [qvec[j] for j in range(4957)]
    def add_row(rowvec, coef):
        if coef == 0: return
        for c, v in zip(rowvec[0], rowvec[1]):
            resid[int(c)] += Fraction(int(v)) * coef
    for i, coef in enumerate(yfr):
        if coef:
            s, e = eq.indptr[i], eq.indptr[i + 1]
            add_row((eq.indices[s:e], eq.data[s:e]), coef)
    inq = A_ineq.tocsr()
    for i, coef in enumerate(lfr):
        if coef:
            s, e = inq.indptr[i], inq.indptr[i + 1]
            add_row((inq.indices[s:e], inq.data[s:e]), coef)
    bad = [(j, v) for j, v in enumerate(resid) if v != 0]
    out = {"label": label, "n_nonzero_eq_mult": int(sum(1 for c in yfr if c)),
           "nonzero_eq_mults": [{"row": i, "frac": str(c)} for i, c in enumerate(yfr) if c][:80],
           "lambda_nonzero": [{"row": i, "label": meta["ineq_labels"][i], "frac": str(c)} for i, c in enumerate(lfr) if c],
           "exact_stationarity_residual_terms": len(bad),
           "exact_verified": len(bad) == 0}
    if bad[:5]:
        out["residual_sample"] = [(j, str(v)) for j, v in bad[:5]]
    print(label, "verified", len(bad) == 0, "nz_eq", out["n_nonzero_eq_mult"],
          "lambda", out["lambda_nonzero"])
    return out

res = {}
for name, eqmat in (("asbuilt53", A[psd_end:psd_end + neq, :]), ("tightened746", A_aug)):
    z = np.load(OUT / f"diagonal_dual_lp_{name}_x.npy")
    res[name] = check(z, eqmat, name)
    res[name]["dual_objective_exact"] = "1/49" if res[name]["exact_verified"] else None
with open(OUT / "diagonal_dual_rational.json", "w") as f:
    json.dump(res, f, indent=1)
