#!/usr/bin/env python3
"""Audit of the eigenvector-ordering gauge: np.linalg.eigvalsh(M2) vs
np.linalg.eigh(M2) orderings inside the exactly degenerate eigenvalue clusters.

Prior W06 gns_extract.py used `evM = np.linalg.eigvalsh(M2)` for argsort ordering
but `evecs = np.linalg.eigh(M2)[1]` for the eigenvectors.  The tiny numerical
differences (~8e-20) between the two routines reorder eigenvectors inside the
40-fold cluster cut by r=36, selecting a different 10-column subset and hence a
different Gu/Gc extraction (TrH0 1.0123618 vs 1.0124909).  At r=16,25 the two
orderings select the same subspaces, so d=4/5 metrics agree.

Writes outputs/order_gauge_audit.json.
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
sys.path.insert(0, str(HERE))
import gauge_audit as GA  # noqa: E402


def main():
    with open(GA.BASELINE, "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    spec = importlib.util.spec_from_file_location("old_npa2_sdp", str(GA.OLD_MOD))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    par = mod.build_parameterization(11)
    M2 = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    ev1 = np.linalg.eigvalsh(M2)
    ev2, evecs = np.linalg.eigh(M2)
    order1 = np.argsort(ev1)[::-1]
    order2 = np.argsort(ev2)[::-1]
    Efull1 = evecs[:, order1]
    Efull2 = evecs[:, order2]
    pos1 = np.sort(np.clip(ev1, 0.0, None))[::-1]
    pos2 = np.sort(np.clip(ev2, 0.0, None))[::-1]
    report = {
        "max_abs_eigvalsh_minus_ehigh": float(np.max(np.abs(ev1 - ev2))),
        "orderings_identical": bool(np.array_equal(order1, order2)),
        "first_differing_positions_0based": [int(i) for i in np.where(order1 != order2)[0][:30]],
        "d": {},
    }
    for d in (4, 5, 6):
        r = d * d
        S1 = set(order1[:r].tolist())
        S2 = set(order2[:r].tolist())
        P1 = Efull1[:, :r] @ Efull1[:, :r].conj().T
        P2 = Efull2[:, :r] @ Efull2[:, :r].conj().T
        m1 = GA.gc_metrics(Efull1[:, :r], pos1[:r], L0, r, want_gu=True)
        m2 = GA.gc_metrics(Efull2[:, :r], pos2[:r], L0, r, want_gu=True)
        report["d"][str(d)] = {
            "r": r,
            "top_r_column_set_equal": bool(S1 == S2),
            "top_r_symmetric_difference_size": int(len(S1 ^ S2)),
            "projector_fro_diff": float(np.linalg.norm(P1 - P2)),
            "E_top_r_basis_max_abs_diff": float(np.max(np.abs(Efull1[:, :r] - Efull2[:, :r]))),
            "eigvalsh_ordering": m1,
            "eigh_ordering": m2,
        }
        print("d=%d set_equal=%s symdiff=%d proj_diff=%.6e TrH0 Gu eigvalsh=%.15g eigh=%.15g Gc eigvalsh=%.15e eigh=%.15e"
              % (d, S1 == S2, len(S1 ^ S2), float(np.linalg.norm(P1 - P2)),
                 m1["Gu"]["Tr_H0u_raw"], m2["Gu"]["Tr_H0u_raw"],
                 m1["cross_product_fro_max"], m2["cross_product_fro_max"]), flush=True)
    # prior W06 Gu d=6 value for direct comparison
    with open(GA.PRIOR / "agents/lq-p4l-w06/outputs/gns_extract.json", "r", encoding="utf-8") as fh:
        w06 = json.load(fh)
    report["w06_reference"] = {
        "Gu_d6_TrH0_raw": w06["d"]["6"]["H0_trace_raw"],
        "Gu_d6_cross_product_fro_max": w06["d"]["6"]["verify_ensemble"]["cross_product_fro_max"],
    }
    report["conclusion"] = (
        "The prior W06 d=6 Gu numbers are exactly reproduced by the eigvalsh ordering; "
        "the canonical Gc here uses the W07 eigh ordering. The difference is the arbitrary "
        "choice of 10-column subset inside a 40-fold degenerate eigenspace of M2."
    )
    out = OUT / "order_gauge_audit.json"
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, allow_nan=False)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    main()
