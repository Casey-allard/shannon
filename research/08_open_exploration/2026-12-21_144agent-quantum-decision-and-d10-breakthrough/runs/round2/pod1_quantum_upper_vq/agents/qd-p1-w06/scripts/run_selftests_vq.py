#!/usr/bin/env python3
"""run_selftests_vq.py -- fast exact Fraction VQ-like selftests for the Pod-6
rational_farkas encoder (both dual-feasibility and primal-infeasibility forms).
Writes outputs/selftest.json and fixture bundles under outputs/selftest_vq_like/.
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction
from pathlib import Path

for _e in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_e, "1")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import farkas_encoding_vq as FE  # noqa: E402

OUT = HERE.parent / "outputs"
FIX = OUT / "selftest_vq_like"
FIX.mkdir(parents=True, exist_ok=True)
F = Fraction


def toy_model():
    # VQ-like exact rational synthetic system (all three constraint types + tau):
    # n=2, x=(p,q); equality p-t=0; inequalities q>=t and p>=0 (export sign
    # A_ineq x + s = b_ineq*t with b=[-1,0]); blocks:
    #   B1: [[t*p?]] -> B0=0, B_p=[[1,0],[0,0]], B_q=[[0,1],[1,0]]
    #   B2: 3x3 zero coefficients (null direction for PSD dual witness)
    # normalization c=e_p.
    blocks = [
        FE.ExactBlock.from_dense("VQtoy:B1", [[0, 0], [0, 0]],
                                 [[[1, 0], [0, 0]], [[0, 1], [1, 0]]]),
        FE.ExactBlock.from_dense("VQtoy:B2", [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
                                 [[[0, 0, 0], [0, 0, 0], [0, 0, 0]], [[0, 0, 0], [0, 0, 0], [0, 0, 0]]]),
    ]
    return FE.ExactModel.from_dense(
        n=2,
        E=[[1, 0]], f=[1],
        A_ineq=[[0, -1], [-1, 0]], b_ineq=[-1, 0],
        blocks=blocks, c=[1, 0],
        variable_names=["p", "q"],
        ineq_labels=["q_ge_t", "p_ge_0"],
        meta={"synthetic": "VQ-like exact rational selftest", "m": 11},
    )


import numpy as np  # noqa: E402


def main():
    model = toy_model()
    out = {"agent": "qd-p1-w06", "task": "task-41", "status": "pass",
           "model_summary": model.summary(), "tests": {}}
    # Known exact direct Farkas certificate:
    Y = [
        [[F(1, 5), F(-3, 5)], [F(-3, 5), F(2)]],
        [[F(0), F(0), F(0)], [F(0), F(0), F(0)], [F(0), F(0), F(1)]],
    ]
    lam = [F(6, 5), F(0)]
    y_eq = [F(6, 5)]
    y_N = F(-1)
    # Independent direct Farkas check in Gx>=h convention:
    # G=-A_ineq, h=-b_ineq. x-stationarity E^T y_E+y_N c-G^T lam-Tr(YB_j)=0
    # tau: -f^T y_E+h^T lam-Tr(YB0)=0.
    G = [[0, 1], [1, 0]]
    h = [1, 0]
    def tr(A, B):
        return sum((A[i][j] * B[j][i] for i in range(len(A)) for j in range(len(A))), F(0))
    stat = []
    for j in range(2):
        val = sum(E_ji * y_eq[r] for r in range(1) for E_ji in [model.E[r].get(j, F(0))])
        val += y_N * model.c[j]
        val -= sum(G[l][j] * lam[l] for l in range(2))
        # Tr(Y_k B_{k,j})
        for k, blk in enumerate(model.blocks):
            B = FE.dense_from_upper(blk.coeffs.get(j, []), blk.d)
            val -= tr(Y[k], B)
        stat.append(val)
    stat_tau = -sum(model.f[r] * y_eq[r] for r in range(1))
    stat_tau += sum(h[l] * lam[l] for l in range(2))
    for k, blk in enumerate(model.blocks):
        B0 = FE.dense_from_upper(blk.B0, blk.d)
        stat_tau -= tr(Y[k], B0)
    out["exact_farkas_independent_check"] = {
        "x_stationarity": [str(v) for v in stat],
        "tau_stationarity": str(stat_tau),
        "y_N": str(y_N),
        "ok": bool(all(v == 0 for v in stat) and stat_tau == 0 and y_N < 0),
    }

    # ---------------- dual-feasibility orientation (primary, w10-aligned) ----
    sys_dual, meta_dual = FE.build_dual_feasibility_system(model)
    man_dual = FE.make_manifest_for_farkas(model, sys_dual, meta_dual, Y, lam, y_eq,
                                          claim_id="w06-selftest-vqlike-dual",
                                          orientation="dual", y_N=y_N,
                                          source={"model": "synthetic VQ-like exact rational"})
    info_dual = FE.bundle_with_system(sys_dual, man_dual, FIX / "dual_toy")
    rep_dual = FE.run_verifier(info_dual["manifest_path"])
    res_dual = rep_dual.get("results", [{}])[0] if "results" in rep_dual else {}
    out["tests"]["dual_feasibility"] = {
        "system": info_dual, "verifier_ok": rep_dual.get("ok"),
        "accepted": res_dual.get("accepted"), "failed_checks": res_dual.get("failed_checks", []),
        "returncode": rep_dual.get("_returncode"),
        "claim_type": "feasibility_certificate (dual stationarity system feasible => strict Farkas certificate with y_N=-1)",
        "pass": bool(rep_dual.get("ok") and res_dual.get("accepted")),
    }

    # ---------------- primal-infeasibility orientation (native exclusion) ----
    sys_pri, meta_pri = FE.build_primal_feasibility_system(model)
    man_pri = FE.make_manifest_for_farkas(model, sys_pri, meta_pri, Y, lam, y_eq,
                                         claim_id="w06-selftest-vqlike-primal",
                                         orientation="primal", y_N=y_N,
                                         source={"model": "synthetic VQ-like exact rational"})
    info_pri = FE.bundle_with_system(sys_pri, man_pri, FIX / "primal_toy")
    rep_pri = FE.run_verifier(info_pri["manifest_path"])
    res_pri = rep_pri.get("results", [{}])[0] if "results" in rep_pri else {}
    out["tests"]["primal_infeasibility"] = {
        "system": info_pri, "verifier_ok": rep_pri.get("ok"),
        "accepted": res_pri.get("accepted"), "failed_checks": res_pri.get("failed_checks", []),
        "returncode": rep_pri.get("_returncode"),
        "claim_type": "exclusion_certificate (infeasibility_farkas for homogenized primal system)",
        "pass": bool(rep_pri.get("ok") and res_pri.get("accepted")),
    }

    # ---------------- negative controls -------------------------------------
    # 1. non-PSD Y_blocks[0] [[1/5,-3/5],[-3/5,0]] -> det negative
    Ybad = [[[F(1, 5), F(-3, 5)], [F(-3, 5), F(0)]], Y[1]]
    man_bad = FE.make_manifest_for_farkas(model, sys_dual, meta_dual, Ybad, lam, y_eq,
                                         claim_id="w06-selftest-bad-psd", orientation="dual")
    info_bad = FE.bundle_with_system(sys_dual, man_bad, FIX / "bad_psd")
    rep_bad = FE.run_verifier(info_bad["manifest_path"])
    res_bad = rep_bad.get("results", [{}])[0] if "results" in rep_bad else {}
    # 2. wrong y_eq (breaks stationarity)
    ybad_eq = [F(1)]
    man_bad_eq = FE.make_manifest_for_farkas(model, sys_dual, meta_dual, Y, lam, ybad_eq,
                                            claim_id="w06-selftest-bad-yeq", orientation="dual")
    info_bad_eq = FE.bundle_with_system(sys_dual, man_bad_eq, FIX / "bad_yeq")
    rep_bad_eq = FE.run_verifier(info_bad_eq["manifest_path"])
    res_bad_eq = rep_bad_eq.get("results", [{}])[0] if "results" in rep_bad_eq else {}
    # 3. positive objective y_N=+1 rejected by manifest builder
    pos_obj_rejected = False
    try:
        FE.make_manifest_for_farkas(model, sys_pri, meta_pri, Y, lam, y_eq,
                                    claim_id="w06-selftest-bad-sign", orientation="primal", y_N=F(1))
    except ValueError:
        pos_obj_rejected = True
    out["tests"]["negative_controls"] = {
        "nonpsd_Y_accepted": bool(res_bad.get("accepted")),
        "nonpsd_Y_ok": rep_bad.get("ok"),
        "nonstationary_y_eq_accepted": bool(res_bad_eq.get("accepted")),
        "nonstationary_y_eq_ok": rep_bad_eq.get("ok"),
        "positive_yN_raised": pos_obj_rejected,
        "pass": bool(not res_bad.get("accepted") and not res_bad_eq.get("accepted") and pos_obj_rejected),
    }

    # ---------------- JSON model round-trip + hash agreement ---------------
    md = model.to_json_dict()
    model2 = FE.ExactModel.from_json_dict(md)
    sys2, meta2 = FE.build_dual_feasibility_system(model2)
    out["tests"]["json_roundtrip"] = {
        "summary_equal": model.summary() == model2.summary(),
        "system_hash_equal": FE.system_hashes(sys2) == FE.system_hashes(sys_dual),
        "pass": bool(model.summary() == model2.summary()
                     and FE.system_hashes(sys2) == FE.system_hashes(sys_dual)),
    }
    # hash-system CLI agreement on the toy system file
    hs_cli = FE.run_verifier(None, hash_system_path=info_dual["system_path"])
    out["tests"]["hash_cli_agreement"] = {
        "cli_hashes_match": bool(hs_cli.get("hashes") == {
            "system_sha256": info_dual["system_sha256"],
            "blocks_sha256": info_dual["blocks_sha256"],
            "equations_sha256": info_dual["equations_sha256"],
        }),
        "pass": bool(hs_cli.get("hashes") == {
            "system_sha256": info_dual["system_sha256"],
            "blocks_sha256": info_dual["blocks_sha256"],
            "equations_sha256": info_dual["equations_sha256"],
        }),
    }
    # save raw verifier reports
    for name, rep in [("dual_toy_verifier_report", rep_dual), ("primal_toy_verifier_report", rep_pri),
                      ("negative_psd_verifier_report", rep_bad), ("negative_yeq_verifier_report", rep_bad_eq)]:
        with open(FIX / f"{name}.json", "w", encoding="utf-8") as fh:
            json.dump(rep, fh, indent=2, sort_keys=True, default=str)
    failed = [k for k, v in out["tests"].items() if not v.get("pass")]
    out["summary"] = {"n_tests": len(out["tests"]), "n_fail": len(failed), "failed": failed}
    out["status"] = "pass" if not failed else "fail"
    out["notes"] = [
        "Exact Fraction arithmetic only in model/certificate/system; verifier v1.1.0 exact PSD/Gaussian elimination.",
        "Dual-feasibility orientation matches qd-p1-w10 naming: blocks Y_<label> + lambda_000..043; free vars y_eq_000..; L=n+1 stationarity rows. Correct normalization: x-stationarity RHS=c=e_p (y_N=-1 fixed); tau row RHS=0. Do NOT drop the c term (raw cone contains x=0,t=1 so a D<0/raw-cone Farkas system is infeasible).",
        "Primal-infeasibility orientation is literal Pod-6 exclusion_certificate semantics: homogenized primal system with PSD slacks S_k, 1x1 ineq slacks, free x,t; L=sum d(d+1)/2 + m_e + m_i + 1.",
        "No certificate exists for the actual VQ model; per lead, corrected VQ model appears feasible near p~1/49 (SCS diagnostics only, not proof).",
    ]
    with open(OUT / "selftest.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True, default=str)
    print(json.dumps({"status": out["status"], "summary": out["summary"],
                      "dual_accepted": out["tests"]["dual_feasibility"]["accepted"],
                      "primal_accepted": out["tests"]["primal_infeasibility"]["accepted"]}, indent=2))
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
