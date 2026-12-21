#!/usr/bin/env python3
"""run_lift_experiments.py -- tests of the W04 rational/algebraic lift toolkit
and exact residual-threshold analysis.

Produces (under outputs/lift/):
  exact_thresholds.json        rational-reconstruction thresholds 1/(2D^2)
  perturbation_sweep.json      m=10 baseline + noise: numeric residuals,
                               rational-lift and value-cluster lift outcomes
  algebraic_detection.json     Q / Q(i) / Q(sqrt2) / Q(rho) / Q(zeta7)
                               detection on exact + noisy scalars
  algebraic_lift_frames_sqrt2.json   m=10 frame witness with 1/sqrt2 entries
                               lifted to exact Q(sqrt2) and verified
  m11_pseudo_candidate.json    m=10 + duplicated message (invalid m=11):
                               exact verifier rejects, no false positive
  symmetry_m7_line.json        symmetric m=7 line code + noise: detected
                               automorphism/message symmetry, rational lift
  field_exact_smoke.json       exact number-field verifier smoke tests
  lift_summary.json

Run from the W04 agent directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/run_lift_experiments.py
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import verify_povm_witness as V  # noqa: E402
import lift_toolkit as L  # noqa: E402

BASE = os.path.join(AGENT, "outputs", "baseline_m10")
OUT = os.path.join(AGENT, "outputs", "lift")
os.makedirs(OUT, exist_ok=True)
ZETA7 = complex(math.cos(2 * math.pi / 7), math.sin(2 * math.pi / 7))
RHO7 = 2 * math.cos(math.pi / 7)


def write(name, obj):
    p = os.path.join(OUT, name)
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2)
    return p


def strip_data(attempts):
    """Remove bulky exact data arrays from attempt dicts for the report."""
    out = []
    for a in attempts:
        b = {k: v for k, v in a.items() if k not in ("data", "exact_result")}
        out.append(b)
    return out


# ---------------------------------------------------------------------------
def exact_thresholds():
    rows = []
    for D in (4, 8, 12, 24, 60, 120, 500, 2000, 10000, 100000, 1000000):
        rows.append({
            "D": D,
            "uniqueness_sufficient_entry_error": 1.0 / (2.0 * D * D),
            "min_separation_for_0_vs_1_over_D": 1.0 / D,
            "float64_eps_relative": 2.220446049250313e-16,
            "note": "|x-p/q|<1/(2D^2) guarantees limit_denominator(D)=p/q for q<=D",
        })
    return {
        "theorem": ("If p/q in lowest terms has q<=D and |x - p/q| < 1/(2 D^2), "
                    "then for any a/b != p/q with b<=D: |p/q-a/b| >= 1/(q b) "
                    ">= 1/(q D) >= 1/D^2, so |x-a/b| > |x-p/q|; hence "
                    "Fraction(x).limit_denominator(D) returns p/q."),
        "zero_product_residual_scaling": ("For PSD beta_i^u with exact "
            "beta_i^u beta_j^v=0, an entry perturbation ||delta||_inf = sigma "
            "gives ||(beta+dbeta)(beta'+dbeta')|| = O(sigma) (not O(sigma^2)) "
            "because the cross terms B db' + db B' are first order; sum "
            "residual is also O(sigma)."),
        "rows": rows,
        "conclusion": ("To reconstruct rationals of denominator <= D from "
            "float64 entries one needs entry error < 1/(2D^2): D=24 -> "
            "8.68e-4; D=120 -> 3.47e-5; D=2000 -> 1.25e-7; D=10000 -> "
            "5.0e-9; D=10^6 -> 5.0e-13. A zero-product residual of 1e-12 "
            "therefore permits at most ~7e5 denominators in the best case, "
            "and only if the residual comes entirely from entry rounding. "
            "Any exact witness must still pass exact equality checks after "
            "rounding: exact arithmetic has no tolerance."),
    }


# ---------------------------------------------------------------------------
def perturbation_sweep():
    with np.load(os.path.join(BASE, "m10_beta_r2.npz"), allow_pickle=False) as z:
        rho0 = np.asarray(z["rho"], dtype=np.complex128)
    model0 = V.load_npz_witness(os.path.join(BASE, "m10_beta_r2.npz"))
    rng = np.random.default_rng(20261221)
    sigmas = [0.0, 1e-16, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-5, 1e-4,
              1e-3, 1e-2, 5e-2]
    rows = []
    Ds = [4, 12, 24, 120, 2000]
    for sigma in sigmas:
        if sigma == 0.0:
            rho = rho0.copy()
            beta = np.asarray(model0["betas"], dtype=np.complex128).copy()
        else:
            rho = rho0 + sigma * (rng.normal(size=rho0.shape) +
                                  1j * rng.normal(size=rho0.shape)) / math.sqrt(2)
            rho = 0.5 * (rho + rho.conj().T)
            beta = np.asarray(model0["betas"], dtype=np.complex128)
            noise = sigma * (rng.normal(size=beta.shape) +
                             1j * rng.normal(size=beta.shape)) / math.sqrt(2)
            beta = beta + noise
            beta = 0.5 * (beta + np.swapaxes(beta.conj(), -1, -2))
        model = {"exact": False, "representation": "betas", "r": 2, "m": 10,
                 "rho": rho, "betas": beta}
        res = V.verify_numeric(model, tol=1e-12)
        resid = res["residuals"]
        # rational lift sweep
        attempts = L.rational_lift(model, denominators=Ds, gaussian=False)
        rational_rows = []
        first_pass = None
        for a in attempts:
            if a["exact_verdict"] == "PASS_EXACT" and first_pass is None:
                first_pass = a["D"]
            rational_rows.append({
                "D": a["D"],
                "entry_error_inf": a["entry_error_inf"],
                "max_actual_denominator": a["max_actual_denominator"],
                "exact_verdict": a["exact_verdict"],
                "failed_checks": a["failed_checks"],
            })
        # value cluster lift (uses averaging over entry clusters)
        ctol = min(0.2, max(12.0 * sigma, 1e-12))
        cl = L.value_cluster_rational_lift(model, cluster_tol=ctol, D=12,
                                           gaussian=False)
        rows.append({
            "sigma": sigma,
            "numeric_verdict_1e-12": res["verdict"],
            "numeric_checks": res["checks"],
            "residuals": resid,
            "rational_lift": rational_rows,
            "rational_first_PASS_D": first_pass,
            "value_cluster": {k: cl[k] for k in
                              ("n_clusters", "cluster_tol",
                               "max_intra_cluster_deviation",
                               "rounding_error_inf", "exact_verdict",
                               "failed_checks")},
        })
    # save one lifted exact witness example from sigma=1e-4 at D=24
    out = {"baseline": "m10_beta_r2 (exact rational: rho=I/2, beta=(1/2)E_jj)",
           "denominators_tested": Ds, "rows": rows}
    return out


# ---------------------------------------------------------------------------
def algebraic_detection():
    vals = {
        "Q": {"value": "3/5", "z": 3.0 / 5.0, "expected": "Q"},
        "Q(i)": {"value": "3/5 - (2/7)i", "z": 3.0 / 5.0 - (2.0 / 7.0) * 1j,
                 "expected": "Q(i)"},
        "Q(sqrt(2))": {"value": "3/5 + (4/7)sqrt(2)",
                       "z": 3.0 / 5.0 + (4.0 / 7.0) * math.sqrt(2.0),
                       "expected": "Q(sqrt(2))"},
        "Q(rho)": {"value": "1/3 + (2/5)rho - (1/7)rho^2",
                   "z": 1.0 / 3.0 + (2.0 / 5.0) * RHO7 - (1.0 / 7.0) * RHO7 ** 2,
                   "expected": "Q(rho)"},
        "Q(zeta7)": {"value": "1/2 - (3/4)zeta + (1/5)zeta^3 - (2/3)zeta^5",
                     "z": 0.5 - 0.75 * ZETA7 + 0.2 * ZETA7 ** 3 -
                          (2.0 / 3.0) * ZETA7 ** 5,
                     "expected": "Q(zeta7)"},
        "non-algebraic-random": {"value": "0.123456789 + 0.987654321i",
                                 "z": 0.123456789 + 0.987654321j,
                                 "expected": None},
    }
    noise_eps = [0.0, 1e-14, 1e-12, 1e-10, 1e-8]
    rng = np.random.default_rng(7)
    rows = {}
    for label, spec in vals.items():
        per_eps = []
        for eps in noise_eps:
            noise = 0.0 if eps == 0.0 else eps * complex(
                rng.normal(), rng.normal()) / math.sqrt(2)
            z = spec["z"] + noise
            det = L.algebraic_detect_scalar(z, D=24, tol=1e-9)
            accepted = [f for f, d in det.items() if d["accepted"]]
            # choose accepted field with smallest basis degree (0,1,2,3,6)
            chosen = None
            if accepted:
                chosen = min(accepted, key=lambda f: L.FIELD_BASES[f][1])
            per_eps.append({
                "noise_eps": eps,
                "fields": {f: {"residual": d["residual"],
                               "accepted": d["accepted"],
                               "coefficients": d["coefficients"]}
                           for f, d in det.items()},
                "accepted_fields": accepted,
                "chosen_field": chosen,
            })
        rows[label] = {"true_value": spec["value"], "expected": spec["expected"],
                       "by_noise": per_eps}
    return {
        "method": "least-squares fit in each field's power basis + "
                  "Fraction.limit_denominator(D=24) on coefficients; "
                  "accepted iff residual <= 1e-9*max(1,|z|).",
        "rows": rows,
    }


def algebraic_lift_sqrt2_frames():
    """m=10 classical full-rank r=2 frame witness with entries 1/sqrt(2)."""
    with open(os.path.join(BASE, "independent_set.json"), "r", encoding="utf-8") as fh:
        indep = json.load(fh)["vertex_indices"]
    m, r = 10, 2
    W = np.zeros((m, L.NV, r), dtype=np.complex128)
    for i in range(m):
        for j in range(r):
            u = indep[(i + j) % 10]
            W[i, u, j] = 1.0 / math.sqrt(2.0)
    rho = np.eye(2, dtype=np.complex128) / 2.0
    model = {"exact": False, "representation": "frames", "r": r, "m": m,
             "rho": rho, "W": W}
    num = V.verify_numeric(model, tol=1e-12)
    attempts = L.algebraic_lift(model, D=12, tol=1e-12)
    return {
        "description": "m=10 classical full-rank frame witness W_i[u_j,j]=1/sqrt2 "
                       "(rho=I/2). Entries lie in Q(sqrt2).",
        "numeric_verdict": num["verdict"],
        "numeric_residuals": num["residuals"],
        "attempts": strip_data(attempts),
        "passing_fields": [a["field"] for a in attempts
                           if a["exact_verdict"] == "PASS_EXACT"],
    }


def m11_pseudo_candidate():
    """m=10 feasible witness + duplicated message = invalid m=11 candidate."""
    with np.load(os.path.join(BASE, "m10_beta_r2.npz"), allow_pickle=False) as z:
        rho = np.asarray(z["rho"], dtype=np.complex128)
        beta10 = np.asarray(z["betas"], dtype=np.complex128)
    beta11 = np.concatenate([beta10, beta10[0:1]], axis=0)
    model = {"exact": False, "representation": "betas", "r": 2, "m": 11,
             "rho": rho, "betas": beta11}
    num = V.verify_numeric(model, tol=1e-12)
    attempts = L.rational_lift(model, denominators=[4, 12], gaussian=False)
    cl = L.value_cluster_rational_lift(model, cluster_tol=1e-6, D=12,
                                       gaussian=False)
    return {
        "description": "m=11 candidate formed by duplicating message 0 of the "
                       "m=10 classical code; violates confusable zero products.",
        "numeric_verdict": num["verdict"],
        "numeric_cross_residual": num["details"]["cross_message_zero_product"],
        "rational_lift": strip_data(attempts),
        "value_cluster_verdict": cl["exact_verdict"],
        "value_cluster_failed_checks": cl["failed_checks"],
        "exact_result_summary": {
            k: cl["exact_result"].get("checks") for k in
            ("checks",) if isinstance(cl["exact_result"], dict)},
    }


def symmetry_m7_line():
    """Symmetric m=7 line code (i -> vertex (i,2i)) with noise."""
    indep = [V.VIDX[(x, (2 * x) % 7)] for x in range(7)]
    m, r = 7, 1
    rho = np.ones((1, 1), dtype=np.complex128)
    beta = np.zeros((m, L.NV, r, r), dtype=np.complex128)
    for i in range(m):
        beta[i, indep[i], 0, 0] = 1.0
    model_exact = {"exact": False, "representation": "betas", "r": r, "m": m,
                   "rho": rho, "betas": beta}
    num_exact = V.verify_numeric(model_exact, tol=1e-12)
    rng = np.random.default_rng(20261222)
    sigma = 1e-6
    beta_p = beta + sigma * (rng.normal(size=beta.shape) +
                             1j * rng.normal(size=beta.shape)) / math.sqrt(2)
    model = {"exact": False, "representation": "betas", "r": r, "m": m,
             "rho": rho, "betas": beta_p}
    num = V.verify_numeric(model, tol=1e-12)
    sym = L.symmetry_lift(model, tol=1e-4, D=12, cluster_tol=1e-4)
    return {
        "description": "Symmetric m=7 classical code on the line (x,2x) of "
                       "C7^2 (rho=1, beta_i^{v_i}=1), perturbed by sigma=1e-6.",
        "exact_numeric_verdict": num_exact["verdict"],
        "perturbed_numeric_verdict_1e-12": num["verdict"],
        "perturbed_residuals": num["residuals"],
        "n_vertex_stabilizer_expected_14": sym["n_vertex_stabilizer"],
        "n_combined_pairs": sym["n_combined_pairs"],
        "combined_pairs_sample": sym["combined_pairs_sample"],
        "cluster_lift": sym["cluster_lift"],
        "exact_result_checks": (sym["exact_result"].get("checks")
                                if isinstance(sym.get("exact_result"), dict) else None),
    }


def field_exact_smoke():
    """Tiny m=1 r=2 exact witnesses in each exact number field preset."""
    out = {}
    d_rho = {"Q(i)": 2, "Q(sqrt(2))": 2, "Q(rho)": 3, "Q(zeta7)": 6}
    # scalar coefficient lists for rho[0,1] = c/4 and rho[0,0]=1/2
    specs = {
        "Q(i)": {"off": ["0", "1/4"], "offc": ["0", "-1/4"], "half": ["1/2", "0"],
                 "zero": ["0", "0"]},
        "Q(sqrt(2))": {"off": ["0", "1/4"], "offc": ["0", "1/4"],
                       "half": ["1/2", "0"], "zero": ["0", "0"]},
        "Q(rho)": {"off": ["0", "1/4", "0"], "offc": ["0", "1/4", "0"],
                   "half": ["1/2", "0", "0"], "zero": ["0", "0", "0"]},
        "Q(zeta7)": {"off": ["0", "1/4", "0", "0", "0", "0"],
                     # conj(zeta)/4 = zeta^{-1}/4 = -(1+zeta+...+zeta^5)/4
                     "offc": ["-1/4", "-1/4", "-1/4", "-1/4", "-1/4", "-1/4"],
                     "half": ["1/2", "0", "0", "0", "0", "0"],
                     "zero": ["0"] * 6},
    }
    for fname, sp in specs.items():
        S = L.NV
        rho = [[sp["half"], sp["off"]], [sp["offc"], sp["half"]]]
        zero_mat = [[sp["zero"], sp["zero"]], [sp["zero"], sp["zero"]]]
        betas = [[zero_mat for _ in range(S)] for _ in range(1)]
        betas[0][0] = rho
        data = {"witness_id": "w04-field-smoke-" + fname,
                "kind": "povm_zero_error_code_c7sq2", "exact": True,
                "exact_field": fname, "representation": "betas",
                "m": 1, "r": 2, "NV": S, "rho": rho, "betas": betas}
        try:
            model = V.load_witness(None, data=data)
            res = V.verify_exact(model)
            out[fname] = {
                "verdict": res["verdict"], "checks": res["checks"],
                "field": res["field"]["name"],
                "rho_psd_certificate": res["details"]["psd"]["rho"],
                "trace": res["details"]["trace_rho"],
            }
        except Exception as exc:
            out[fname] = {"verdict": "ERROR",
                          "error": "%s: %s" % (type(exc).__name__, exc)}
    # negative control: non-PSD matrix in Q(sqrt2): [[1/2, sqrt2/2],[sqrt2/2,1/2]]
    sp = specs["Q(sqrt(2))"]
    rho_bad = [[sp["half"], ["0", "1/2"]], [["0", "1/2"], sp["half"]]]
    zero_mat = [[sp["zero"], sp["zero"]], [sp["zero"], sp["zero"]]]
    betas_bad = [[zero_mat for _ in range(L.NV)] for _ in range(1)]
    betas_bad[0][0] = rho_bad
    data = {"exact": True, "exact_field": "Q(sqrt(2))",
            "representation": "betas", "m": 1, "r": 2, "NV": L.NV,
            "rho": rho_bad, "betas": betas_bad}
    model = V.load_witness(None, data=data)
    res = V.verify_exact(model)
    out["negative_control_Q(sqrt(2))_nonPSD"] = {
        "verdict": res["verdict"], "checks": res["checks"],
        "rho_psd_certificate": res["details"]["psd"]["rho"],
    }
    return out


def main():
    summary = {}
    thr = exact_thresholds()
    write("exact_thresholds.json", thr)
    print("wrote exact_thresholds", flush=True)
    sweep = perturbation_sweep()
    write("perturbation_sweep.json", sweep)
    summary["perturbation_sweep"] = [
        {"sigma": r["sigma"], "numeric": r["numeric_verdict_1e-12"],
         "first_PASS_D": r["rational_first_PASS_D"],
         "cluster": r["value_cluster"]["exact_verdict"],
         "cluster_n": r["value_cluster"]["n_clusters"]}
        for r in sweep["rows"]]
    print("wrote perturbation_sweep", flush=True)
    ad = algebraic_detection()
    write("algebraic_detection.json", ad)
    summary["algebraic_detection_chosen"] = {
        lab: [(b["noise_eps"], b["chosen_field"]) for b in rec["by_noise"]]
        for lab, rec in ad["rows"].items()}
    print("wrote algebraic_detection", flush=True)
    al = algebraic_lift_sqrt2_frames()
    write("algebraic_lift_frames_sqrt2.json", al)
    summary["algebraic_lift_sqrt2"] = {
        "numeric": al["numeric_verdict"], "passing_fields": al["passing_fields"],
        "attempts": [{"field": a["field"], "entry_error_inf": a["entry_error_inf"],
                      "exact_verdict": a["exact_verdict"],
                      "failed_checks": a["failed_checks"]}
                     for a in al["attempts"]]}
    print("wrote algebraic_lift_frames_sqrt2", flush=True)
    ps = m11_pseudo_candidate()
    write("m11_pseudo_candidate.json", ps)
    summary["m11_pseudo_candidate"] = {
        "numeric": ps["numeric_verdict"],
        "rational": [{"D": a["D"], "exact": a["exact_verdict"],
                      "failed": a["failed_checks"]}
                     for a in ps["rational_lift"]],
        "cluster": ps["value_cluster_verdict"],
        "failed_checks": ps["value_cluster_failed_checks"]}
    print("wrote m11_pseudo_candidate", flush=True)
    sy = symmetry_m7_line()
    write("symmetry_m7_line.json", sy)
    summary["symmetry_m7_line"] = {
        "n_vertex_stabilizer": sy["n_vertex_stabilizer_expected_14"],
        "n_combined_pairs": sy["n_combined_pairs"],
        "cluster_lift": sy["cluster_lift"],
        "exact_checks": sy["exact_result_checks"]}
    print("wrote symmetry_m7_line", flush=True)
    fs = field_exact_smoke()
    write("field_exact_smoke.json", fs)
    summary["field_exact_smoke"] = {k: v.get("verdict") for k, v in fs.items()}
    print("wrote field_exact_smoke", flush=True)
    write("lift_summary.json", summary)
    print(json.dumps(summary, indent=2)[:8000])


if __name__ == "__main__":
    main()
