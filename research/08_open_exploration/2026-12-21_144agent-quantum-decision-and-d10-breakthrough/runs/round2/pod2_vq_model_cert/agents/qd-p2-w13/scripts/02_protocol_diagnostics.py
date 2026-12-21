#!/usr/bin/env python3
"""02 -- small exact diagnostics on the same exact protocols.

Records exact traces/ranks of H, V_Q, B_i(Q0), R_Q=H-V_Q; whether R_Q>=0
holds for these specific exact protocols; and the clique identity
V_Q^2 = sum_i B_i(Q0)^2 (valid because all vertices of Q0 are pairwise
confusable, so B_i B_j = 0 for i!=j).
"""
from __future__ import annotations

import json
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import importlib.util

spec = importlib.util.spec_from_file_location("ev", os.path.join(HERE, "01_evaluate_strengthened_exact.py"))
ev = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ev)

from zeta7 import K, mat_mul, mat_trace, mat_is_hermitian, psd_check, mat_zero  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)


def mat_equal_K(A, B):
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def mat_add_K(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def main():
    prot = ev.build_protocols()
    out = {"agent": "qd-p2-w13", "pod": "pod2_vq_model_cert", "protocols": {}}
    for name, (H, betas, meta) in prot.items():
        d, m = len(H), len(betas)
        B = []
        for i in range(m):
            S = mat_zero(d)
            for u in ev.Q0_SITES:
                S = mat_add_K(S, betas[i][u])
            B.append(S)
        VQ = mat_zero(d)
        for S in B:
            VQ = mat_add_K(VQ, S)
        R = [[H[i][j] - VQ[i][j] for j in range(d)] for i in range(d)]
        # exact factorial identity V_Q^2 == sum_i B_i^2 (uses B_i B_j = 0 i != j)
        VQ2 = mat_mul(VQ, VQ)
        sumB2 = mat_zero(d)
        for S in B:
            sumB2 = mat_add_K(sumB2, mat_mul(S, S))
        # check B_i B_j = 0 for i != j
        zero_offdiag = True
        for i in range(m):
            for j in range(i + 1, m):
                P = mat_mul(B[i], B[j])
                if not all(x.is_zero() for row in P for x in row):
                    zero_offdiag = False
        trH = mat_trace(H)
        trV = mat_trace(VQ)
        psdH = psd_check(H) if mat_is_hermitian(H) else {"psd": None}
        psdV = psd_check(VQ) if mat_is_hermitian(VQ) else {"psd": None}
        psdR = psd_check(R) if mat_is_hermitian(R) else {"psd": None}
        rec = {
            "d": d, "m": m,
            "Tr_H": trH.to_str(), "Tr_H_approx": ev.k_to_cplx(trH),
            "Tr_VQ": trV.to_str(), "Tr_VQ_approx": ev.k_to_cplx(trV),
            "Tr_VQ_over_Tr_H_approx": (ev.k_to_cplx(trV) / ev.k_to_cplx(trH)),
            "psd_H": psdH.get("psd"), "rank_H": psdH.get("rank"),
            "psd_VQ": psdV.get("psd"), "rank_VQ": psdV.get("rank"),
            "psd_R_Q": psdR.get("psd"), "rank_R_Q": psdR.get("rank"),
            "R_Q_psd_note": "these exact protocols happen to have R_Q=H-V_Q >= 0; "
                            "no general R_Q>=0 assumption is made or needed",
            "VQ2_equals_sum_Bi2_exact": bool(mat_equal_K(VQ2, sumB2)),
            "BiBj_zero_offdiag_i_ne_j_exact": bool(zero_offdiag),
            "VQ_hermitian": bool(mat_is_hermitian(VQ)),
        }
        out["protocols"][name] = rec
        print(name, "TrH", rec["Tr_H"], "TrVQ", rec["Tr_VQ"], "psdR", rec["psd_R_Q"],
              "V2=sumB2", rec["VQ2_equals_sum_Bi2_exact"], flush=True)
    out["summary"] = {
        "all_VQ_psd": all(r["psd_VQ"] for r in out["protocols"].values()),
        "all_VQ2_equals_sum_Bi2": all(r["VQ2_equals_sum_Bi2_exact"] for r in out["protocols"].values()),
        "all_BiBj_zero_offdiag": all(r["BiBj_zero_offdiag_i_ne_j_exact"] for r in out["protocols"].values()),
        "all_R_Q_psd_in_these_exact_protocols": all(r["psd_R_Q"] for r in out["protocols"].values()),
    }
    with open(os.path.join(OUT, "02_protocol_diagnostics.json"), "w") as f:
        json.dump(out, f, indent=2, default=str)
    print("SUMMARY", json.dumps(out["summary"], indent=2))


if __name__ == "__main__":
    main()
