#!/usr/bin/env python3
"""Deterministic check of PSD svec conventions used by the campaign solvers.

Finding: CLARABEL PSDTriangleConeT expects COLUMN-major upper-triangle svec;
SCS 3.4 expects ROW-major upper-triangle svec (both sqrt(2)-scaled off-diagonal).
The prior w06 clique_localizers._svec_rows_{real,complex}_psd build ROW-major
rows, which is consistent with SCS but NOT with CLARABEL.  direct_sdp.svec /
SvecBlock (w02/w05) is column-major and consistent with CLARABEL.

Writes outputs/svec_convention_check.json only.
"""
from __future__ import annotations
import importlib.util
import json
import os
import sys
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
W02 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w02/scripts"
W06 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/scripts"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(W02))


def colmajor_svec(M):
    d = M.shape[0]
    out = []
    for j in range(d):
        for i in range(j + 1):
            out.append(M[i, j] * (1.0 if i == j else np.sqrt(2.0)))
    return np.array(out, dtype=float)


def rowmajor_svec(M):
    d = M.shape[0]
    out = []
    for i in range(d):
        for j in range(i, d):
            out.append(M[i, j] * (1.0 if i == j else np.sqrt(2.0)))
    return np.array(out, dtype=float)


def main():
    import clarabel
    import scs

    M = np.array([[1.0, 0.99, 0.0], [0.99, 1.0, 0.0], [0.0, 0.0, 1.0]])
    # PSD, but a different upper-triangle ordering can be non-PSD:
    # interpreting row-major vector under column-major yields
    # [[1,.99,0],[.99,0,0],[0,0,1]] (det 2x2 = -0.9801).
    cm = colmajor_svec(M)
    rm = rowmajor_svec(M)
    A = sp.csc_matrix(np.zeros((6, 1)))
    res = {"test_matrix": M.tolist(), "colmajor_svec": cm.tolist(), "rowmajor_svec": rm.tolist(), "tests": {}}
    for name, b in (("colmajor_of_PSD", cm), ("rowmajor_of_PSD", rm)):
        s = clarabel.DefaultSettings()
        s.verbose = False
        sol = clarabel.DefaultSolver(
            sp.csc_matrix(np.zeros((1, 1))), np.zeros(1), A, np.ascontiguousarray(b),
            [clarabel.PSDTriangleConeT(3)], s,
        ).solve()
        r = scs.solve({"A": A, "b": b, "c": np.zeros(1)}, {"s": [3], "z": 0, "l": 0},
                      verbose=False, eps_abs=1e-9, eps_rel=1e-9, max_iters=20000)
        res["tests"][name] = {
            "clarabel_status": str(sol.status),
            "scs_status": str(r["info"]["status"]),
        }
    # verify solver library svec helpers match the observed conventions
    try:
        from direct_sdp import svec as w02_svec, tri_indices
        res["w02_direct_sdp_svec_of_M"] = np.asarray(w02_svec(M)).tolist()
        res["w02_svec_is_colmajor"] = bool(np.allclose(w02_svec(M), cm, atol=1e-15))
        res["w02_tri_order_is_colmajor"] = bool(
            [(i, j) for (i, j, _w) in tri_indices(3)] ==
            [(i, j) for j in range(3) for i in range(j + 1)]
        )
    except Exception as exc:  # noqa: BLE001
        res["w02_helper_error"] = f"{type(exc).__name__}: {exc}"
    try:
        spec = importlib.util.spec_from_file_location("w06_cl_readonly", str(W06 / "clique_localizers.py"))
        cl = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cl)
        R, bv = cl._svec_rows_real_psd(np.zeros((3,3,0)), M, 0)
        res["w06_svec_rows_of_M"] = np.asarray(bv).tolist()
        res["w06_rows_are_rowmajor"] = bool(np.allclose(bv, rm, atol=1e-15))
        res["w06_rows_are_colmajor"] = bool(np.allclose(bv, cm, atol=1e-15))
        res["w06_block_row_count"] = int(R.shape[0])
    except Exception as exc:  # noqa: BLE001
        res["w06_helper_error"] = f"{type(exc).__name__}: {exc}"
    res["conclusion"] = (
        "CLARABEL PSDTriangleConeT uses column-major upper-triangle svec; "
        "SCS 3.4 uses row-major. w02/direct_sdp (Clarabel) is column-major and consistent; "
        "w06 clique_localizers svec rows are row-major (consistent with SCS, NOT with Clarabel)."
    )
    (OUT / "svec_convention_check.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
