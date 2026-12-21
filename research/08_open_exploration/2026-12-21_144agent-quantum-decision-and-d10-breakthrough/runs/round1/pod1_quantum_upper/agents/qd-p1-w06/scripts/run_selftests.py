#!/usr/bin/env python3
"""run_selftests.py -- exact + CLARABEL small-dimension Farkas self-tests.

Writes only under this agent's directory: outputs/selftest.json.
Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/run_selftests.py
"""
from __future__ import annotations

import json
import os
import platform
import sys
from fractions import Fraction
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import farkas_formulation as FF  # noqa: E402

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def F(*args):
    return Fraction(*args)


def block(label, d, B0, coeff_dict, n):
    """ExactPSDBlock from integer matrices; coeff_dict maps variable index -> matrix."""
    B = [None] * n
    for i, M in coeff_dict.items():
        B[i] = FF.exact_matrix(M)
    return FF.ExactPSDBlock(label=label, d=d, B0=FF.exact_matrix(B0), B=B)


def float_sdp_model(n, E, f, G, h, blocks_full, c):
    """Build a float AffineSDP from full block coefficient matrices."""
    E = np.asarray(E, dtype=float).reshape((len(f), n)) if n else np.zeros((len(f), 0))
    G = np.asarray(G, dtype=float).reshape((len(h), n)) if n else np.zeros((len(h), 0))
    blocks = []
    for label, B0, B_list in blocks_full:
        blocks.append(FF.psd_block_from_full(label, np.asarray(B0, float),
                                             [np.asarray(M, float) for M in B_list]))
    return FF.AffineSDP(n=n, E=E, f=np.asarray(f, float), G=G, h=np.asarray(h, float),
                        psd_blocks=blocks, c=np.asarray(c, float))


def solver_record(conic, **kw):
    try:
        rec = conic.solve_clarabel(**kw)
        rec.pop("x", None)  # keep JSON small; x arrays saved separately if needed
        rec.pop("z", None)
        rec.pop("s", None)
        return rec
    except Exception as exc:  # noqa: BLE001
        return {"solver": "CLARABEL", "error": f"{type(exc).__name__}: {exc}"}


def main():
    out: dict = {
        "agent": "qd-p1-w06",
        "tree": "tree-a7e8c2de89848c9d",
        "task": "task-35",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "status": "pass",
        "tests": {},
        "notes": [],
    }
    tests = out["tests"]

    # ------------------------------------------------------------------
    # T1: feasible moment-like raw SDP and its homogenized p=1 direct form
    # variables x=(p,q); block B=[[1,p],[p,q]]>=0; q<=1; c=e_p.
    # raw feasible x=(1/2,1/2); direct feasible xi=(x=(1,1), tau=2).
    # ------------------------------------------------------------------
    t1_blocks = [("B", 2, [[1, 0], [0, 0]],
                  [[[0, 1], [1, 0]], [[0, 0], [0, 1]]])]  # B0, B_p, B_q
    t1 = FF.ExactReducedSDP(
        n=2,
        G=FF.exact_matrix([[0, -1]]), h=[F(-1)],
        blocks=[block("B", 2, [[1, 0], [0, 0]],
                      {0: [[0, 1], [1, 0]], 1: [[0, 0], [0, 1]]}, 2)],
        c=[F(1), F(0)],
    )
    raw_primal = t1.check_primal_exact([F(1, 2), F(1, 2)], homogenized=False)
    direct_primal = t1.check_primal_exact([F(1), F(1)], tau=F(2), homogenized=True)
    f1 = float_sdp_model(2, [[], []], [], [[0, -1]], [-1],
                         [("B", [[1, 0], [0, 0]],
                           [[[0, 1], [1, 0]], [[0, 0], [0, 1]]])], [1, 0])
    raw_c1 = f1.raw_conic()
    dir_c1 = f1.direct_conic()
    s_raw1 = solver_record(raw_c1, tol=1e-9, max_iter=200)
    s_dir1 = solver_record(dir_c1, tol=1e-9, max_iter=200)
    # solve direct again keeping x to recover raw point
    rec_dir1 = dir_c1.solve_clarabel(tol=1e-9, max_iter=200)
    z_dir = rec_dir1.get("x")
    recovered = None
    if z_dir is not None:
        xdir, tau = z_dir[:2], float(z_dir[2])
        if abs(tau) > 1e-12:
            xraw = xdir / tau
            rr = f1.raw_residuals(xraw)
            recovered = {"tau": tau, "cTx": float(f1.c @ xdir), "raw_x": [float(v) for v in xraw],
                         "raw_p": float(xraw[0]), "raw_residuals": {k: v for k, v in rr.items() if k != "psd_blocks"},
                         "raw_psd_min_eig": rr["psd_min_eig"]}
    tests["T1_feasible_moment_like"] = {
        "description": "Feasible raw SDP x=(1/2,1/2), p>0; homogenized direct point (x=(1,1),tau=2); no Farkas exclusion can exist.",
        "exact_raw_primal": raw_primal,
        "exact_direct_primal": direct_primal,
        "raw_conic": {"n": raw_c1.n, "nrows": raw_c1.nrows, "zero_dim": raw_c1.zero_dim,
                      "nonneg_dim": raw_c1.nonneg_dim, "psd_dims": [s["d"] for s in raw_c1.psd_slices],
                      "solver": s_raw1},
        "direct_conic": {"n": dir_c1.n, "nrows": dir_c1.nrows, "zero_dim": dir_c1.zero_dim,
                         "nonneg_dim": dir_c1.nonneg_dim, "psd_dims": [s["d"] for s in dir_c1.psd_slices],
                         "solver": s_dir1},
        "direct_solution_recovered_raw_point": recovered,
        "pass": bool(raw_primal["feasible"] and direct_primal["feasible"]
                     and "error" not in s_raw1 and "error" not in s_dir1),
    }

    # ------------------------------------------------------------------
    # T2: infeasible pure PSD feasibility with exact rational Farkas dual.
    # variables x; B(x)=[[1,x],[x,-1]] >=0 (det=-1-x^2<0).
    # exact dual Z=diag(0,1): <B1,Z>=0, <B0,Z>=-1<0.
    # ------------------------------------------------------------------
    t2 = FF.ExactReducedSDP(
        n=1,
        blocks=[block("B", 2, [[1, 0], [0, -1]], {0: [[0, 1], [1, 0]]}, 1)],
    )
    cert2 = FF.check_exact_raw_farkas(t2, y_E=[], lam=[], Zs=[[[0, 0], [0, 1]]])
    bad2 = FF.check_exact_raw_farkas(t2, y_E=[], lam=[], Zs=[[[1, 0], [0, 1]]])
    f2 = float_sdp_model(1, [[]], [], [[]], [], [("B", [[1, 0], [0, -1]], [[[0, 1], [1, 0]]])], [1])
    raw_c2 = f2.raw_conic()
    s2 = solver_record(raw_c2, tol=1e-9, max_iter=200)
    rec2 = raw_c2.solve_clarabel(tol=1e-9, max_iter=200)
    dual2 = None
    if rec2.get("z") is not None:
        dual2 = raw_c2.check_dual_float(rec2["z"])
    tests["T2_infeasible_psd_raw"] = {
        "description": "Pure PSD infeasible: B(x)=[[1,x],[x,-1]]; exact rational Farkas Z=diag(0,1), margin -1.",
        "exact_certificate": cert2,
        "non_certificate_control_Z_I": {"verdict": bad2["verdict"], "margin": bad2["margin_bTy"]},
        "solver": s2,
        "solver_dual_float": dual2,
        "pass": bool(cert2["verdict"] and not bad2["verdict"]
                     and "error" not in s2),
    }

    # ------------------------------------------------------------------
    # T3: infeasible mixed equality + inequality + PSD raw SDP.
    # x1=1, x2>=1, B(x)=[[x1,x2],[x2,0]]>=0 (PSD forces x2=0).
    # exact dual: y_E=1, lambda=6/5, Z=[[1,-3/5],[-3/5,1]]; margin -1/5.
    # ------------------------------------------------------------------
    t3 = FF.ExactReducedSDP(
        n=2,
        E=FF.exact_matrix([[1, 0]]), f=[F(1)],
        G=FF.exact_matrix([[0, 1]]), h=[F(1)],
        blocks=[block("B", 2, [[0, 0], [0, 0]],
                      {0: [[1, 0], [0, 0]], 1: [[0, 1], [1, 0]]}, 2)],
    )
    cert3 = FF.check_exact_raw_farkas(
        t3, y_E=[1], lam=[F(6, 5)],
        Zs=[[[F(1), F(-3, 5)], [F(-3, 5), F(1)]]],
    )
    f3 = float_sdp_model(2, [[1, 0]], [1], [[0, 1]], [1],
                         [("B", [[0, 0], [0, 0]],
                           [[[1, 0], [0, 0]], [[0, 1], [1, 0]]])], [1, 0])
    raw_c3 = f3.raw_conic()
    s3 = solver_record(raw_c3, tol=1e-9, max_iter=200)
    rec3 = raw_c3.solve_clarabel(tol=1e-9, max_iter=200)
    dual3 = raw_c3.check_dual_float(rec3["z"]) if rec3.get("z") is not None else None
    tests["T3_infeasible_mixed_raw"] = {
        "description": "Mixed infeasible raw SDP x1=1, x2>=1, [[x1,x2],[x2,0]]>=0; exact rational dual uses all three multiplier types, margin -1/5.",
        "exact_certificate": cert3,
        "solver": s3,
        "solver_dual_float": dual3,
        "pass": bool(cert3["verdict"] and "error" not in s3),
    }

    # ------------------------------------------------------------------
    # T4: homogenized direct problem with a strict Farkas certificate.
    # Raw: p+q=0, q>=0, B(p,q)=[[1+p,q],[q,1]]>=0, c=e_p.
    # Raw x=0 feasible and p<=0; direct c^T x=p=1 is infeasible.
    # Exact direct certificate: y_E=1, y_N=-1, lambda=1, Z=0; margin=-1.
    # Maps to max-p dual y_E=1,lambda=1,Z=0 with D=0.
    # ------------------------------------------------------------------
    t4 = FF.ExactReducedSDP(
        n=2,
        E=FF.exact_matrix([[1, 1]]), f=[F(0)],
        G=FF.exact_matrix([[0, 1]]), h=[F(0)],
        blocks=[block("B", 2, [[1, 0], [0, 1]],
                      {0: [[1, 0], [0, 0]], 1: [[0, 1], [1, 0]]}, 2)],
        c=[F(1), F(0)],
    )
    raw0 = t4.check_primal_exact([F(0), F(0)], homogenized=False)
    direct_p1_attempt = t4.check_primal_exact([F(1), F(-1)], tau=F(2), homogenized=True)
    cert4 = FF.check_exact_direct_farkas(
        t4, y_E=[1], y_N=-1, lam=[1],
        Zs=[[[F(0), F(0)], [F(0), F(0)]]],
    )
    map4 = FF.direct_to_maxp_dual(t4, y_E=[1], y_N=-1, lam=[1],
                                  Zs=[[[F(0), F(0)], [F(0), F(0)]]])
    rt4 = FF.maxp_to_direct_farkas(t4, y_E=map4["y_EQ"], lam=map4["lambda"],
                                   Zs=[[[F(v) for v in row] for row in Z] for Z in map4["Z"]])
    # symbolic residual identity at random rational xi: <Y,s(xi)> = y_N
    identity_checks = []
    for pv, qv, tv in [(F(7, 3), F(-2, 5), F(11, 4)), (F(-1), F(3), F(0)),
                       (F(2, 7), F(5, 11), F(13, 6))]:
        # s_zero = -(E x - f tau) = -(p+q)
        s_zero = -(pv + qv - F(0) * tv)
        s_norm = 1 - (F(1) * pv + F(0) * qv)
        s_nonneg = (F(0) * pv + F(1) * qv - F(0) * tv)
        # B_hom = tau*I + p*[[1,0],[0,0]] + q*[[0,1],[1,0]]
        B = [[tv + pv, qv], [qv, tv]]
        # <Y,s> = 1*s_zero + (-1)*s_norm + 1*s_nonneg + Tr(0*B)
        val = 1 * s_zero + (-1) * s_norm + 1 * s_nonneg
        identity_checks.append({"xi": [str(pv), str(qv), str(tv)], "value": str(val),
                                "equals_y_N_minus1": bool(val == -1)})
    f4 = float_sdp_model(2, [[1, 1]], [0], [[0, 1]], [0],
                         [("B", [[1, 0], [0, 1]],
                           [[[1, 0], [0, 0]], [[0, 1], [1, 0]]])], [1, 0])
    dir_c4 = f4.direct_conic()
    s4 = solver_record(dir_c4, tol=1e-9, max_iter=300)
    rec4 = dir_c4.solve_clarabel(tol=1e-9, max_iter=300)
    dual4 = dir_c4.check_dual_float(rec4["z"]) if rec4.get("z") is not None else None
    tests["T4_homogenized_strict_farkas"] = {
        "description": "Raw x=0 feasible with p<=0; homogenized direct p=1 infeasible; exact direct Farkas y_E=1,y_N=-1,lambda=1,Z=0 margin -1; maps to max-p dual D=0.",
        "exact_raw_primal_zero": raw0,
        "exact_direct_infeasible_attempt": direct_p1_attempt,
        "exact_direct_certificate": cert4,
        "direct_to_maxp": map4,
        "roundtrip_maxp_to_direct_verdict": rt4["check"]["verdict"],
        "symbolic_slack_identity": identity_checks,
        "direct_conic": {"n": dir_c4.n, "nrows": dir_c4.nrows, "zero_dim": dir_c4.zero_dim,
                         "nonneg_dim": dir_c4.nonneg_dim, "psd_dims": [s["d"] for s in dir_c4.psd_slices]},
        "solver": s4,
        "solver_dual_float": dual4,
        "pass": bool(raw0["feasible"] and not direct_p1_attempt["feasible"]
                     and cert4["verdict"] and map4["maxp_stationarity_equals_c"]
                     and map4["D_zero"] and rt4["check"]["verdict"]
                     and all(v["equals_y_N_minus1"] for v in identity_checks)
                     and "error" not in s4),
    }

    # ------------------------------------------------------------------
    # T5: infeasible homogenized problem with NO strict Farkas certificate.
    # Raw: variable p, B(p)=[[1,p],[p,0]]>=0 forces p=0; raw x=0 feasible.
    # Direct p=1: B_hom=[[tau,1],[1,0]] has det=-1<0 for all tau.
    # Any exact dual must satisfy Z11=0 (tau stationarity), hence Z12=0,
    # hence y_N=2 Z12=0: only non-strict rays exist (margin 0).
    # ------------------------------------------------------------------
    t5 = FF.ExactReducedSDP(
        n=1,
        blocks=[block("B", 2, [[1, 0], [0, 0]], {0: [[0, 1], [1, 0]]}, 1)],
        c=[F(1)],
    )
    raw0_5 = t5.check_primal_exact([F(0)], homogenized=False)
    direct_5 = t5.check_primal_exact([F(1)], tau=F(2), homogenized=True)
    nonstrict5 = FF.check_exact_direct_farkas(
        t5, y_E=[], y_N=0, lam=[],
        Zs=[[[F(0), F(0)], [F(0), F(1)]]],
    )
    f5 = float_sdp_model(1, [[]], [], [[]], [],
                         [("B", [[1, 0], [0, 0]], [[[0, 1], [1, 0]]])], [1])
    dir_c5 = f5.direct_conic()
    s_raw5 = solver_record(f5.raw_conic(), tol=1e-9, max_iter=200)
    s5 = solver_record(dir_c5, tol=1e-9, max_iter=200)
    tests["T5_asymptotic_infeasible_no_strict_farkas"] = {
        "description": "Raw x=0 feasible; direct p=1 infeasible; no strict Farkas dual exists. Any Z>=0 satisfies Z11=0 => Z12=0 => y_N=0; only non-strict ray with margin 0.",
        "exact_raw_primal_zero": raw0_5,
        "exact_direct_infeasible_attempt": direct_5,
        "non_strict_ray_check": nonstrict5,
        "raw_solver": s_raw5,
        "direct_solver": s5,
        "pass": bool(raw0_5["feasible"] and not direct_5["feasible"]
                     and not nonstrict5["strict_margin"] and not nonstrict5["verdict"]),
    }

    # ------------------------------------------------------------------
    # T6: literal affine-notation interface builder test.
    # Feed A_eq x=b_eq, A_ineq x>=b_ineq, full block matrices, c.
    # Use T3's infeasible data and check direct homogenized problem shape:
    # n=2 -> direct n=3; zero rows me+1=2; nonneg=1; PSD rows=3.
    # ------------------------------------------------------------------
    sdp6, conic6 = FF.build_direct_from_affine(
        n=2,
        A_eq=[[1, 0]], b_eq=[1],
        A_ineq=[[0, 1]], b_ineq=[1],
        psd_blocks=[FF.psd_block_from_full("B", np.zeros((2, 2)),
                                           [np.array([[1, 0], [0, 0]]),
                                            np.array([[0, 1], [1, 0]])])],
        c=[1, 0],
        meta={"test": "T6"},
    )
    # direct homogenized with A_ineq x >= b_ineq and c=e_p is infeasible too
    # (p=1 conflicts with raw x1=1? x1=1 and B=[[1,x2?]]; let's just inspect).
    s6 = solver_record(conic6, tol=1e-9, max_iter=300)
    rec6 = conic6.solve_clarabel(tol=1e-9, max_iter=300)
    dual6 = conic6.check_dual_float(rec6["z"]) if rec6.get("z") is not None else None
    tests["T6_affine_interface_builder"] = {
        "description": "build_direct_from_affine produces direct homogenized ConicProblem in standard form.",
        "direct_shape": [int(conic6.A.shape[0]), int(conic6.A.shape[1])],
        "expected_shape": [1 + 1 + 1 + 3, 3],
        "zero_dim": conic6.zero_dim, "nonneg_dim": conic6.nonneg_dim,
        "psd_dims": [s["d"] for s in conic6.psd_slices],
        "solver": s6,
        "solver_dual_float": dual6,
        "pass": bool(conic6.A.shape == (6, 3) and conic6.zero_dim == 2
                     and conic6.nonneg_dim == 1 and "error" not in s6),
    }

    # ------------------------------------------------------------------
    # T7: exactness controls (invalid dual shapes / signs rejected).
    # ------------------------------------------------------------------
    bad_lam = FF.check_exact_direct_farkas(
        t4, y_E=[1], y_N=-1, lam=[-1],
        Zs=[[[F(0), F(0)], [F(0), F(0)]]],
    )
    bad_sign = FF.check_exact_direct_farkas(
        t4, y_E=[-1], y_N=1, lam=[-1],
        Zs=[[[F(0), F(0)], [F(0), F(0)]]],
    )
    tests["T7_rejection_controls"] = {
        "negative_lambda_rejected": bool(not bad_lam["lambda_all_nonneg"] and not bad_lam["verdict"]),
        "positive_margin_rejected": bool(not bad_sign["strict_margin"] and not bad_sign["verdict"]),
        "pass": bool(not bad_lam["verdict"] and not bad_sign["verdict"]),
    }

    # Summary
    passed = [k for k, v in tests.items() if v.get("pass")]
    failed = [k for k, v in tests.items() if not v.get("pass")]
    out["summary"] = {"n_tests": len(tests), "n_pass": len(passed), "n_fail": len(failed),
                      "passed": passed, "failed": failed}
    out["status"] = "pass" if not failed else "fail"
    out["notes"] = [
        "Exact checks use Fraction arithmetic and exact LDL^T; no floating tolerance is used for exact verdicts.",
        "CLARABEL runs are numerical cross-checks only; solver statuses and margins are recorded, not treated as proofs.",
        "T5 demonstrates the non-strict/asymptotic case: infeasible but no strict Farkas certificate exists because the cone image is not closed; a non-strict ray with margin 0 is NOT a certificate.",
        "T4 demonstrates the exact direct<->max-p dual mapping at D=0 with y_N=-1.",
    ]
    with open(OUT / "selftest.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=str)
    print(json.dumps({"status": out["status"], "summary": out["summary"]}, indent=2))
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
