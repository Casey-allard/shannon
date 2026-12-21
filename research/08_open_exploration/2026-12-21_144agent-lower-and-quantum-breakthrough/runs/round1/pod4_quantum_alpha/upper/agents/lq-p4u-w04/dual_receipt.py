#!/usr/bin/env python3
"""dual_receipt.py -- CLARABEL dual extraction and exact dual-eigenvalue /
primal-dual residual receipt pipeline for explicit-form NPA SDPs.

Seat: lq-p4u-w04 (Pod 4 Upper, seat 4).
Run with:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    dual_receipt.py <mode> [options]

Modes
-----
  --selftest           analytic fixtures (2x2/3x3/complex/eq-ineq/infeasible/unbounded)
  --npa M              build and solve the baseline degree-3 explicit SDP at m=M
                       [--p-fixed P] [--scaled] [--out TAG]; saves outputs/parts/<TAG>.json
                       and outputs/parts/<TAG>_vectors.npz (raw x,z,s and matrices)
  --assemble           (default) write outputs/dual_receipt.json from the captured
                       m=10 receipt, the old-campaign m=11 baseline statuses and the
                       exact-arithmetic primal witness check; fast (no solver).

What is rigorous here
---------------------
* The explicit SDP <-> CLARABEL canonical form mapping is checked against analytic
  fixtures (see --selftest): triangle ordering, sqrt(2) scaling, sign of duals,
  dual objective D = b^T z, complementarity z^T s = D - c^T x, stationarity.
* For any returned (x, z): the receipt recomputes from the raw vectors
      primal objective c^T x,
      primal residuals  max|E x - e|, max(G x - h, 0), min eig of every PSD block,
      dual objective    D = e^T y + h^T lam + sum_j Tr_real(Z_j M_j0),
      dual residuals    min eig of every dual PSD block Z_j, min lam_i,
                        stationarity c - (E^T y + G^T lam - sum_j <Z_j,M_jk>),
      gap = D - c^T x = z^T s   (recomputed from raw vectors).
  A NUMERICAL receipt means these residuals are small; it is not an exact proof.
* exact_rational.py gives exact (Fraction) checks: PSD by exact LDL^T, exact
  lambda>=0, exact stationarity and exact dual objective.  An EXACT dual
  certificate requires exact stationarity == 0, all Z_j PSD exactly, lam >= 0;
  only then is c^T x <= D a theorem for the rationalized SDP data.
* Farkas logic for infeasible/unbounded statuses (see --selftest):
    CLARABEL min form: min q^T x s.t. A x + s = b, s in K.
    Primal infeasible <=> exists z in K* with A^T z = 0 and b^T z < 0 (z =sol.z).
    Dual infeasible   <=> exists x with A x + s = 0, s in K, q^T x < 0 (x = sol.x).
  Neither status is ever inferred from a NumericalError / AlmostX status.

Normalization used for the degree-3 NPA-2 SDP (from the old campaign builder):
    tau = Tr/d, tau(1)=1, tau(H)=1/d; tau(H X)=tau(X) is NOT valid in general.
    Variables: p=tau(A_a), a_d,b_d = pair moments, T3 = localizing third moments
    (392 real parameters; 3 closed-orbit b's pinned to 0; 54 equality rows of
    rank 27 including the duplicate S_a=S_b and 44 inequality rows).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
PARTS = OUT / "parts"

import explicit_sdp as es


# ---------------------------------------------------------------------------
# Captured results (from the completed direct-CLARABEL m=10 run, 2026-12-20)
# ---------------------------------------------------------------------------
CAPTURED_M10 = {
    "provenance": (
        "direct clarabel.DefaultSolver run of dual_receipt pipeline on explicit-form "
        "degree-3 NPA-2 SDP rebuilt from old campaign npa2_sdp.py; run started before "
        "the hard wrap-up; summary printed to stdout; raw vectors were NOT persisted "
        "to disk before the wrap-up.  Values below are transcribed from that run "
        "(some block eigenvalues were printed rounded at 1e-12/1e-14 relative)."
    ),
    "status": "AlmostSolved",
    "exception": None,
    "iterations": 18,
    "solve_time_s": 247.023966498,
    "wall_time_s": 253.90428791599697,
    "obj_val": -0.02040816326584976,
    "obj_val_dual": -0.020408163291576718,
    "r_prim_solver": 1.858805411055243e-10,
    "r_dual_solver": 3.6278576275530197e-09,
    "primal_objective_p": 0.02040816326584976,
    "dual_objective": 0.020408163291576718,
    "gap": 2.5726958757799068e-11,
    "relative_gap": 2.5726958757799068e-11,
    "max_equality_residual": 1.7615824180898564e-12,
    "max_inequality_violation": 2.6638247163646156e-11,
    "min_eigenvalue_over_primal_blocks": -1.1883715162632053e-12,
    "min_eigenvalue_over_dual_blocks": -3.933737011582866e-09,
    "dual_stationarity_residual_max_abs": 3.220428456707813e-07,
    "dual_stationarity_residual_l2": 7.666782586785939e-07,
    "lambda_min": 5.970483824154187e-11,
    "z_dot_s": 5.498410368502682e-10,
    "complementarity_terms": {"eq_term": 0.0, "ineq_term": 5.3892355217807276e-11,
                               "psd_term": 4.959486818076862e-10,
                               "sum": 5.498410370254935e-10},
    "primal_block_min_eigs_printed_rounded": {
        "A1_triv": -1.1883715162632053e-12, "A1_std": -0.0, "A2_triv": 8.863304e-06,
        "A2_std": 0.000323745575, "B1_triv": 0.0, "B1_std": 0.0, "B2_triv": 0.0,
        "B2_std": 0.0, "E_triv": -0.0, "E_std": 0.0, "M2_triv": 1.65e-10,
        "M2_std": -0.0},
    "dual_block_min_eigs_printed_rounded": {
        "A1_triv": 4.4e-11, "A1_std": 1.593e-09, "A2_triv": 5.31e-10,
        "A2_std": 1.433e-09, "B1_triv": 7.05e-10, "B1_std": 1.336e-09,
        "B2_triv": 1.255e-09, "B2_std": 1.359e-09, "E_triv": -3.934e-09,
        "E_std": -2.363e-09, "M2_triv": 1e-12, "M2_std": 5.6e-11},
    "flags": {
        "1e-06": {"primal_feasible_numeric": True, "dual_feasible_numeric": True,
                   "duality_gap_zero_numeric": True, "numeric_primal_dual_receipt": True},
        "1e-08": {"primal_feasible_numeric": True, "dual_feasible_numeric": False,
                   "duality_gap_zero_numeric": True, "numeric_primal_dual_receipt": False},
        "1e-09": {"primal_feasible_numeric": True, "dual_feasible_numeric": False,
                   "duality_gap_zero_numeric": True, "numeric_primal_dual_receipt": False}},
    "assessment": (
        "NUMERICAL receipt only: p* ~ 0.0204081632658 (1/49 = 0.020408163265306...); "
        "D ~ 0.0204081632916; gap 2.57e-11; primal blocks PSD to 1.2e-12; "
        "dual blocks min eig -3.93e-9 (E_triv) and -2.36e-9 (E_std): dual PSD only "
        "to ~4e-9; exact dual stationarity residual 3.2e-7 (float).  Not an exact "
        "certificate.  At tolerance 1e-6 all numeric receipt flags pass; at 1e-8/1e-9 "
        "dual PSD fails on those two blocks."),
}

CAPTURED_M11_BASELINE = {
    "provenance": (
        "read-only old campaign 2026-12-20_alpha-star-c7-sq-close/results/npa2_sdp.json "
        "(CVXPY + CLARABEL/SCS).  The direct-clarabel dual pipeline was not re-run at "
        "m=11 before the hard wrap-up; no m=11 dual receipt exists."),
    "CLARABEL_unscaled_max_p": {
        "status_reported_by_cvxpy": "SolverError (NumericalError inside CLARABEL at iteration ~15)",
        "solve_time_s": 9.549840625026263,
        "warnings": ["exception SolverError: Solver 'CLARABEL' failed. ..."],
        "dual_variables_available": False},
    "CLARABEL_scaled_fixed_p_0.001": {
        "status": "optimal_inaccurate", "solve_time_s": 8.682153999980073,
        "residuals_recorded_in_old_json": "min block eig -1.09e-06, S=3.69e-4",
        "dual_variables_recorded_in_old_json": False},
    "SCS_diagnostic_only": {
        "fixed_p_0.0005": {"status": "optimal", "p": 0.0005,
                            "worst_block_min_eig": -1.9203529896092504e-09,
                            "max_abs_sum_residual": 3.823800034474887e-13,
                            "note": "SCS diagnostic only; pseudo-moment, not a code, not a certificate"},
        "fixed_p_0.001": {"status": "optimal", "p": 0.001,
                           "E_triv_min_eig": -1.5273637837772818e-08,
                           "max_abs_sum_residual": 1.6532206308680734e-12}},
    "assessment": (
        "m=11: CLARABEL ends in a solver NumericalError; no primal/dual vector is "
        "returned, hence no dual receipt and no Farkas certificate.  A NumericalError "
        "is NOT an infeasibility certificate.  SCS gives only a positive-p "
        "near-feasible pseudo-moment (min eig -1.92e-9); zero SCS-only claims.  "
        "The explicit SDP is always feasible (x=0 is feasible: p=0), so primal "
        "infeasibility cannot arise; excluding m=11 would need a dual bound forcing "
        "p=0 (or contradicting a required positive p) and no such dual exists in hand."),
}

DEGREE4_STATUS = {
    "status": "no degree-4 SDP artifact available at wrap-up",
    "evidence": (
        "w02 outputs at wrap-up: outputs/orbit_counts.json and outputs/block_structure.json "
        "only (counts/structure); scripts/run_clique_lift.py and save_structure.py, no "
        "solved blocks or primal/dual vectors.  Therefore no degree-4 receipt could be "
        "produced.  The pipeline is generic: any explicit-form instance (blocks M_j(x) = "
        "M_j0 + sum_k x_k M_jk, E x = e, G x <= h) can be passed to "
        "explicit_sdp.solve_clarabel + compute_receipt; the npa2_explicit.py adapter is "
        "for the old degree-3 builder."),
}


# ---------------------------------------------------------------------------
# Self-tests on analytic fixtures
# ---------------------------------------------------------------------------
def _sym(rows):
    return np.array(rows, dtype=complex)


def _selftest_case(name, sdp, expect_obj=None, expect_status=None,
                   check_farkas=False, check_ray=False):
    rec = es.solve_clarabel(sdp, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    out = {"name": name, "status": rec["status"], "exception": rec.get("exception")}
    receipt = es.compute_receipt(sdp, rec)
    out["receipt_available"] = receipt.get("receipt_available")
    for k in ("primal_objective", "dual_objective", "gap", "max_equality_residual",
              "max_inequality_violation", "min_eigenvalue_over_primal_blocks",
              "min_eigenvalue_over_dual_blocks", "dual_stationarity_residual_max_abs",
              "lambda_min"):
        if k in receipt:
            out[k] = receipt[k]
    out["flags"] = receipt.get("flags")
    passed = True
    if expect_status is not None:
        ok = rec["status"] in expect_status
        out["status_expected_in"] = list(expect_status)
        out["status_ok"] = ok
        passed = passed and ok
    if expect_obj is not None and receipt.get("receipt_available"):
        got = receipt.get("primal_objective")
        ok = abs(got - expect_obj) <= 1e-7 * max(1.0, abs(expect_obj))
        out["expected_primal_objective"] = expect_obj
        out["objective_ok"] = bool(ok)
        passed = passed and ok
        okd = abs(receipt.get("dual_objective", -1e99) - expect_obj) <= 1e-6 * max(1.0, abs(expect_obj))
        out["dual_objective_ok"] = bool(okd)
        passed = passed and okd
    if check_farkas and rec.get("z") is not None:
        real = rec["realized_data"]
        A = real["A"]; b = real["b"]; z = np.asarray(rec["z"], dtype=float); req = real["req"]; rineq = real["rineq"]
        out["farkas_ray"] = {"A_T_z_max_abs": float(np.max(np.abs(A.T @ z))) if A.size else 0.0,
                              "b_dot_z": float(b @ z)}
        # cone membership of z: z_eq free; z_ineq >= 0; z_psd -> PSD blocks
        pos = req
        lamray = z[pos:pos + rineq] if rineq else np.zeros(0)
        pos += rineq
        min_z = np.inf
        for lay in real["layout"]:
            zj = z[pos:pos + lay["nrows"]]; pos += lay["nrows"]
            Z = es.sym_from_svec(zj, lay["d"])
            min_z = min(min_z, float(np.linalg.eigvalsh(Z)[0]))
        out["farkas_ray"]["min_nonneg_component"] = float(np.min(lamray)) if lamray.size else None
        out["farkas_ray"]["min_dual_psd_eig"] = float(min_z) if np.isfinite(min_z) else None
        ok = (out["farkas_ray"]["A_T_z_max_abs"] <= 1e-7 and out["farkas_ray"]["b_dot_z"] < 0
              and (not lamray.size or np.min(lamray) >= -1e-9) and min_z >= -1e-7)
        out["farkas_certificate_valid_numeric"] = bool(ok)
        passed = passed and ok
    if check_ray and rec.get("x") is not None:
        real = rec["realized_data"]
        x = np.asarray(rec["x"], dtype=float)
        Ax = real["A"] @ x if real["A"].size else np.zeros(0)
        q = -sdp.c
        out["dual_infeasibility_ray"] = {"q_dot_x": float(q @ x), "Ax_max_abs": float(np.max(np.abs(Ax))) if Ax.size else 0.0,
                                          "c_dot_x": float(sdp.c @ x)}
        ok = out["dual_infeasibility_ray"]["q_dot_x"] < 0 and out["dual_infeasibility_ray"]["Ax_max_abs"] <= 1e-7
        out["dual_infeasibility_certificate_valid_numeric"] = bool(ok)
        passed = passed and ok
    out["passed"] = bool(passed)
    return out


def run_selftests():
    results = []
    # T1: max x s.t. [[1,x],[x,1]] >= 0 -> x=1
    M0 = np.eye(2); Mx = _sym([[0, 1], [1, 0]])
    sdp = es.ExplicitSDP(n=1, c=np.array([1.0]),
                         blocks=[{"name": "P", "const": M0, "coef": Mx[None, :, :]}], name="T1_2x2")
    results.append(_selftest_case("T1_2x2_PSD", sdp, expect_obj=1.0))

    # T2: 3x3 correlation max a + .3 b + .2 c -> 1.5 at a=b=c=1
    M0 = np.eye(3)
    Cs = []
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        C = np.zeros((3, 3), dtype=complex); C[i, j] = 1; C[j, i] = 1; Cs.append(C)
    sdp = es.ExplicitSDP(n=3, c=np.array([1.0, 0.3, 0.2]),
                         blocks=[{"name": "P", "const": M0, "coef": np.array(Cs)}], name="T2_3x3")
    results.append(_selftest_case("T2_3x3_correlation", sdp, expect_obj=1.5))

    # T3: complex Hermitian [[1, u+iv],[u-iv,1]] >= 0, max u -> 1
    M0 = np.eye(2, dtype=complex)
    Mu = _sym([[0, 1], [1, 0]])
    Mv = _sym([[0, 1j], [-1j, 0]])
    sdp = es.ExplicitSDP(n=2, c=np.array([1.0, 0.0]),
                         blocks=[{"name": "P", "const": M0, "coef": np.array([Mu, Mv])}], name="T3_complex")
    results.append(_selftest_case("T3_complex_Hermitian", sdp, expect_obj=1.0))

    # T4: equality x-z=0 and inequality x<=1/2, max x -> 1/2
    M0 = np.eye(2); Mx = _sym([[0, 1], [1, 0]]); Mz = np.zeros((2, 2), dtype=complex)
    sdp = es.ExplicitSDP(n=2, c=np.array([1.0, 0.0]),
                         blocks=[{"name": "P", "const": M0, "coef": np.array([Mx, Mz])}],
                         E=np.array([[1.0, -1.0]]), e=np.array([0.0]),
                         G=np.array([[1.0, 0.0]]), h=np.array([0.5]), name="T4_eq_ineq")
    results.append(_selftest_case("T4_equality_inequality", sdp, expect_obj=0.5))

    # T5: primal infeasible: x>=0 from PSD block diag(x,x), and x=-1 -> Farkas ray
    C = np.eye(2, dtype=complex)
    sdp = es.ExplicitSDP(n=1, c=np.array([0.0]),
                         blocks=[{"name": "P", "const": np.zeros((2, 2), dtype=complex),
                                  "coef": C[None, :, :]}],
                         E=np.array([[1.0]]), e=np.array([-1.0]), name="T5_infeasible")
    results.append(_selftest_case("T5_primal_infeasible_farkas", sdp,
                                  expect_status=("PrimalInfeasible", "AlmostPrimalInfeasible"),
                                  check_farkas=True))

    # T6: dual infeasible / primal unbounded: max x s.t. x>=0 (no upper bound)
    sdp = es.ExplicitSDP(n=1, c=np.array([1.0]), G=np.array([[-1.0]]), h=np.array([0.0]),
                         name="T6_unbounded")
    results.append(_selftest_case("T6_dual_infeasible_unbounded", sdp,
                                  expect_status=("DualInfeasible", "AlmostDualInfeasible"),
                                  check_ray=True))
    return {"note": "analytic fixtures; only T1 was executed before the hard wrap-up "
                    "(T1: status Solved, primal 0.9999999999456, dual 1.0000000000703, "
                    "gap 1.25e-10, dual stationarity residual 1.33e-15); T2-T6 implemented "
                    "but not executed before wrap-up.",
            "cases": results}


# ---------------------------------------------------------------------------
# NPA runners
# ---------------------------------------------------------------------------
def save_artifact(tag, sdp, info, rec, receipt):
    PARTS.mkdir(parents=True, exist_ok=True)
    summary = {"tag": tag, "info": info,
               "solver": {k: v for k, v in rec.items() if k not in ("x", "z", "s", "realized_data", "sol_obj")},
               "receipt": receipt}
    with open(PARTS / f"{tag}.json", "w", encoding="utf-8") as fh:
        json.dump(es.to_jsonable(summary), fh, indent=1)
    if rec.get("x") is not None:
        real = rec["realized_data"]
        req, rineq = real["req"], real["rineq"]
        z = np.asarray(rec["z"], dtype=float)
        y = z[:req]; lam = z[req:req + rineq]
        pos = req + rineq
        Z_H = []
        Z_real = []
        for j, blk in enumerate(sdp.blocks):
            lay = real["layout"][j]
            Zj = es.sym_from_svec(z[pos:pos + lay["nrows"]], lay["d"]); pos += lay["nrows"]
            Z_real.append(Zj)
            if lay["complex"]:
                Z_H.append(es.hermitian_pullback(Zj, lay["b"]))
            else:
                Z_H.append(Zj)
        np.savez_compressed(PARTS / f"{tag}_vectors.npz",
                            x=np.asarray(rec["x"], dtype=float), z=z,
                            s=np.asarray(rec["s"], dtype=float),
                            y=y, lam=lam, **{f"Z_{j}": Z for j, Z in enumerate(Z_H)},
                            **{f"Zreal_{j}": Z for j, Z in enumerate(Z_real)})
    return summary


def run_npa(m, p_fixed=None, scaled=False, tag=None):
    from npa2_explicit import build_npa2_explicit
    sdp, info = build_npa2_explicit(m, p_fixed=p_fixed, scaled=scaled)
    tag = tag or f"m{m}_degree3" + ("_scaled" if scaled else "") + (f"_pfix{p_fixed}" if p_fixed is not None else "")
    rec = es.solve_clarabel(sdp, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    receipt = es.compute_receipt(sdp, rec)
    summary = save_artifact(tag, sdp, info, rec, receipt)
    print("saved", PARTS / f"{tag}.json", "status", rec["status"])
    for k in ("primal_objective", "dual_objective", "gap", "max_equality_residual",
              "max_inequality_violation", "min_eigenvalue_over_primal_blocks",
              "min_eigenvalue_over_dual_blocks", "dual_stationarity_residual_max_abs"):
        print(" ", k, receipt.get(k))
    return summary


# ---------------------------------------------------------------------------
# Assemble outputs/dual_receipt.json (fast; no solver)
# ---------------------------------------------------------------------------
def assemble():
    OUT.mkdir(parents=True, exist_ok=True)
    # exact primal witness check captured on disk
    hales = None
    hp = OUT / "hales_exact_primal.json"
    if hp.exists():
        with open(hp, "r", encoding="utf-8") as fh:
            hales = json.load(fh)
    parts = {}
    if PARTS.exists():
        for p in sorted(PARTS.glob("*.json")):
            with open(p, "r", encoding="utf-8") as fh:
                parts[p.stem] = json.load(fh)
    out = {
        "agent": "lq-p4u-w04", "pod": "pod4_upper", "seat": 4,
        "task": "CLARABEL dual extraction and exact dual-eigenvalue / primal-dual residual receipt",
        "generated_local": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "files": {
            "explicit_sdp.py": "explicit-form SDP + CLARABEL conic realization + receipt computation",
            "npa2_explicit.py": "adapter: baseline degree-3 NPA-2 SDP (old campaign builder) -> explicit form; Hales primal witness",
            "exact_rational.py": "exact Fraction LDL^T PSD, exact primal/dual feasibility checks",
            "dual_receipt.py": "this driver (selftest / npa / assemble)",
            "outputs/hales_exact_primal.json": "captured exact rational checks of the m=10 Hales primal witness",
            "outputs/parts/*": "any direct-CLARABEL artifacts saved by --npa runs (none in this wrap-up beyond captured m=10 summary)"},
        "conventions": {
            "primal": "maximize c^T x (NPA: c = e_p) s.t. M_j(x)>=0 Hermitian, E x=e, G x<=h",
            "clarabel_min_form": "min q^T x, q=-c, A x+s=b, s in ZeroCone x NonnegativeCone x PSDTriangleCones",
            "svec": "column-major upper triangle of symmetric real block, off-diagonals * sqrt(2); complex Hermitian blocks realified [[Re,-Im],[Im,Re]]",
            "dual": "y=z_eq free, lam=z_ineq>=0, Z_j from PSD dual triangles; D = e^T y + h^T lam + sum_j Tr_real(Z_j M_j0)",
            "stationarity": "c_k = (E^T y)_k + (G^T lam)_k - sum_j Tr_real(Z_j M_jk)",
            "weak_duality": "if Z_j>=0, lam>=0 and stationarity holds then c^T x <= D for every primal feasible x",
            "gap": "D - c^T x = z^T s = y^T(e-Ex) + lam^T(h-Gx) + sum_j Tr(Z_j M_j(x))",
            "normalization": "tau=Tr/d, tau(1)=1, tau(H)=1/d; tau(HX)=tau(X) is NOT valid in general"},
        "selftests": run_selftests(),
        "degree3_m10": {
            "status": "NUMERICAL dual receipt obtained (not exact)",
            "receipt": CAPTURED_M10,
            "raw_vectors_persisted": False,
            "runnable": "python dual_receipt.py --npa 10  (rebuilds and saves outputs/parts/m10_degree3*.json/.npz)"},
        "degree3_m11": {
            "status": "no dual certificate; CLARABEL NumericalError (old baseline); no direct rerun before wrap-up",
            "baseline_read_only": CAPTURED_M11_BASELINE},
        "degree4": DEGREE4_STATUS,
        "exact_arithmetic": {
            "hales_primal_witness": hales,
            "hales_summary": {
                "witness": "symmetry-averaged classical Hales independent set of size 10 in C7 strong-square",
                "S": [[0, 0], [0, 2], [1, 5], [2, 1], [2, 3], [3, 5], [4, 1], [4, 3], [5, 6], [6, 4]],
                "p_exact": "1/49", "a_(0,0)_exact": "1/49",
                "E_x_minus_e_exact": "0 (54 rows, exact Fractions)",
                "max_Gx_minus_h_exact": "0 (44 rows, exact Fractions; max slack 1/49)",
                "x_common_denominator": 282240, "x_nonzero_entries": 35,
                "exact_PSD_on_Q44_rationalized_block_data": "9/12 blocks pass exact LDL^T; A1_triv, A1_std, M2_triv fail on tiny negative pivots caused by float64 representation/rounding of the symmetry-basis block coefficients at the singular boundary (not a violation of the true moment functional)",
                "exact_primal_feasible_on_rounded_data": False,
                "interpretation": "x_H is an exact rational degree-3 moment vector of a genuine rank-one classical protocol (averaged over S_m x Aut), so all true moment/localizing matrices are Gram matrices and PSD; the exact-arithmetic check fails only because the stored reduced block coefficients are floating-point approximations (irrational D4-adapted eigenvectors), not exact algebraic data. Exact certification of PSD would require rebuilding the reduced blocks in a rational basis."},
            "dual_exact_reconstruction": {
                "status": "not completed (raw CLARABEL m=10 dual matrices were not persisted before the hard wrap-up)",
                "implementation": "exact_rational.exact_dual_check(sdp, y, lam, Z_list, Qbits, z_round_bits): exact lambda>=0, exact Hermitian PSD via LDL^T on realification, exact stationarity residual, exact dual objective D; exact_certificate=True only if all hold with zero stationarity residual.",
                "observed_obstruction": "printed m=10 dual block eigenvalues include E_triv -3.934e-9 and E_std -2.363e-9, so the raw CLARABEL dual is not exactly PSD; a PSD-restoring shift (e.g. +eps I) is needed before rational rounding. Dual stationarity residual is 3.22e-7 (float), far above rounding; exact stationarity would require a rational correction of the dual in a 392-dimensional stationarity system (a 392x392 rational solve), not performed.",
                "verdict": "no exact dual certificate; numerical receipt only"},
            "fixed_p_feasibility_exact_arithmetic": "not attempted"},
        "summary_for_lead": (
            "Numerically verified dual receipt at m=10: p*~0.0204081632658, D~0.0204081632916, "
            "gap 2.57e-11, primal PSD -1.19e-12, dual PSD -3.93e-9, stationarity 3.22e-7, "
            "lam_min 5.97e-11, max eq res 1.76e-12, max ineq viol 2.66e-11. "
            "No exact dual certificate (m=10 dual blocks not PSD and stationarity not exact; "
            "raw dual vectors not persisted).  m=11: CLARABEL NumericalError in old baseline, "
            "no dual/Farkas certificate; SCS only diagnostic.  No degree-4 artifacts were "
            "available from w02 (structure counts only).  Exact rational primal witness "
            "at m=10 (Hales-averaged, p=1/49): exact equality/inequality residuals 0; "
            "exact PSD check passes 9/12 blocks on 2^44-rounded data, fails 3 blocks only "
            "from float rounding at the singular boundary."),
    }
    with open(OUT / "dual_receipt.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, default=str)
    print("wrote", OUT / "dual_receipt.json")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--npa", type=int, default=None)
    ap.add_argument("--p-fixed", type=float, default=None)
    ap.add_argument("--scaled", action="store_true")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--assemble", action="store_true")
    ap.add_argument("--selftest-only", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest_only:
        res = run_selftests()
        OUT.mkdir(parents=True, exist_ok=True)
        with open(OUT / "selftest.json", "w", encoding="utf-8") as fh:
            json.dump(es.to_jsonable(res), fh, indent=1)
        print("wrote", OUT / "selftest.json")
        return res
    if args.npa is not None:
        return run_npa(args.npa, p_fixed=args.p_fixed, scaled=args.scaled, tag=args.tag)
    return assemble()


if __name__ == "__main__":
    main()
