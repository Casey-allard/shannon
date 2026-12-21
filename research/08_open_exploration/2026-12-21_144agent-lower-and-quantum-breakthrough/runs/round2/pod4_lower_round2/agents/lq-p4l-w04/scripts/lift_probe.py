#!/usr/bin/env python3
"""lift_probe.py -- rational/algebraic lift attempt on the best Round-2
candidates (and lead's gns_r16 candidates).

For each candidate:
  * For D in [12, 60] round every matrix entry to a Gaussian rational
    a/b + i c/d with denominators <= D (Fraction.limit_denominator).
  * Exact screen in order: (1) exact Hermiticity, (2) exact trace rho = 1,
    (3) exact completeness sum_u beta_i^u = rho (or sum A = I / frame sums).
    If all pass, the full exact verifier runs (PSD + zero products).
    Failing candidates report the first failed stage and violation counts.
  * Algebraic field detection (LLL relation fit) on up to 3 sampled scalar
    entries of rho/effects for Q, Q(i), Q(sqrt2), Q(rho), Q(zeta7).

Nothing is accepted on floats: an exact PASS requires exact arithmetic.
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import verify_povm_witness as V  # noqa: E402
import lift_toolkit as L  # noqa: E402

AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs", "lift")
os.makedirs(OUT, exist_ok=True)
R2 = os.path.dirname(os.path.dirname(AGENT))
R1 = os.path.join(os.path.dirname(os.path.dirname(R2)), "round1",
                  "pod4_quantum_alpha", "lower", "agents")


def exact_screen(ex_model, model_numeric):
    """Quick exact screen: Hermiticity, trace, completeness.  Returns dict."""
    F = ex_model["field"]
    r = ex_model["r"]
    m = ex_model["m"]
    rep = ex_model["representation"]
    out = {}
    rho = ex_model["rho"]
    # Hermiticity
    ok_rho, _ = V._exact_herm_ok(rho, F)
    herm_bad = 0
    T = ex_model.get("betas") if rep == "betas" else (
        ex_model.get("A") if rep == "A" else None)
    if T is not None:
        for i in range(m):
            for u in range(V.NV):
                ok, _ = V._exact_herm_ok(T[i][u], F)
                if not ok:
                    herm_bad += 1
    if rep == "frames":
        herm_ok = ok_rho
    else:
        herm_ok = ok_rho and herm_bad == 0
    out["exact_herm_ok"] = bool(herm_ok)
    out["n_nonhermitian_matrices"] = int(herm_bad)
    # trace
    tr = F.zero()
    for a in range(r):
        tr = F.add(tr, rho[a][a])
    out["trace_rho"] = F.to_json(tr)
    out["trace_ok"] = bool(F.eq(tr, F.one()))
    if not out["trace_ok"]:
        out["failed_stage"] = "trace_rho_equals_one"
        return out
    if not herm_ok:
        out["failed_stage"] = "hermitian_exact"
        return out
    # completeness
    if rep == "A":
        I = [[F.one() if a == b else F.zero() for b in range(r)]
             for a in range(r)]
        sr = V._exact_sum_report(T, I, F, r, "A")
        out["completeness"] = {"all_equal": sr["all_equal"],
                               "n_violations": sr["n_violations"]}
        if not sr["all_equal"]:
            out["failed_stage"] = "sum_u_A_equals_identity_exact"
            return out
    elif rep == "betas":
        sr = V._exact_sum_report(T, rho, F, r, "beta")
        out["completeness"] = {"all_equal": sr["all_equal"],
                               "n_violations": sr["n_violations"]}
        if not sr["all_equal"]:
            out["failed_stage"] = "sum_u_beta_equals_rho_exact"
            return out
    else:
        # frames: check frame sums equal rho using exact beta computed from W
        W = ex_model["W"]
        for i in range(m):
            for a in range(r):
                for b in range(r):
                    s = F.zero()
                    for u in range(V.NV):
                        s = F.add(s, F.mul(W[i][u][a], F.conj(W[i][u][b])))
                    if not F.eq(s, rho[a][b]):
                        out["completeness"] = {"all_equal": False, "n_violations": 1}
                        out["failed_stage"] = "frame_sum_equals_rho"
                        return out
        out["completeness"] = {"all_equal": True, "n_violations": 0}
    # all quick checks pass -> full exact verifier
    full = V.verify_exact(ex_model)
    out["full_exact_verdict"] = full["verdict"]
    out["full_failed_checks"] = [k for k, v in full["checks"].items() if not v]
    out["failed_stage"] = None if full["verdict"] == "PASS_EXACT" else "full_exact"
    return out


def probe_file(path, Ds=(12, 60), algebraic_samples=3):
    model = V.load_npz_witness(path)
    gaussian = True
    rec = {"path": os.path.abspath(path), "file": os.path.basename(path),
           "representation": model["representation"], "m": int(model["m"]),
           "r": int(model["r"]), "attempts": []}
    for D in Ds:
        data, entry_err, max_den = L.build_exact_data_with_map(
            model, L._rational_scalar_fn(D, gaussian))
        data["exact_field"] = "Q(i)"
        try:
            ex = V.load_witness(None, data=data)
            scr = exact_screen(ex, model)
        except Exception as exc:
            scr = {"failed_stage": "exception",
                   "error": "%s: %s" % (type(exc).__name__, exc)}
        rec["attempts"].append({
            "D": int(D), "entry_error_inf": float(entry_err),
            "max_actual_denominator": int(max_den),
            "threshold_1_over_2D2": 1.0 / (2.0 * D * D),
            **scr,
        })
        print(os.path.basename(path), "D", D, "entry_err %.3g" % entry_err,
              "stage", scr.get("failed_stage"), flush=True)
        if scr.get("failed_stage") is None:
            # exact PASS or full exact failure: store exact witness JSON
            name = "lifted_%s_D%d.json" % (
                os.path.splitext(os.path.basename(path))[0], D)
            with open(os.path.join(OUT, name), "w", encoding="utf-8") as fh:
                json.dump(data, fh)
            rec["exact_data_file"] = name
    # algebraic detection on sampled entries
    rho, beta = L.canonical_numeric(model)
    samples = []
    if rho.size:
        for a in range(min(2, rho.shape[0])):
            z = complex(rho[a, (a + 1) % rho.shape[1]])
            if abs(z) > 0:
                samples.append(("rho", z))
    fb = beta[0]
    for u in range(0, V.NV, max(1, V.NV // 4)):
        z = complex(fb[u].reshape(-1)[0])
        if abs(z) > 1e-15:
            samples.append(("beta_0[u=%d]" % u, z))
        if len(samples) >= algebraic_samples:
            break
    dets = []
    for label, z in samples[:algebraic_samples]:
        d = L.algebraic_detect_scalar(z, D=24, tol=1e-9)
        accepted = [f for f, v in d.items() if v["accepted"]]
        dets.append({"where": label, "z": [z.real, z.imag],
                     "accepted_fields": accepted,
                     "residuals": {f: v["residual"] for f, v in d.items()}})
    rec["algebraic_probe"] = {
        "n_sampled": len(dets), "tol": 1e-9, "D": 24, "results": dets,
        "any_accepted": any(r["accepted_fields"] for r in dets)}
    return rec


def main():
    files = [
        os.path.join(R2, "agents", "lq-p4l-w02", "outputs", "gns", "gns_r36.npz"),
        os.path.join(R2, "agents", "lq-p4l-w06", "outputs", "arrays", "gns_norm_d6.npz"),
        os.path.join(R2, "agents", "lq-pod4-lower", "outputs", "gns_r16_correct",
                     "gns_r16_correct_candidate.npz"),
        os.path.join(R2, "agents", "lq-pod4-lower", "outputs", "gns_r16",
                     "gns_r16_candidate.npz"),
        os.path.join(R2, "agents", "lq-p4l-w08", "outputs", "start", "w05_r5_cplx.npz"),
    ]
    out = []
    for f in files:
        if os.path.isfile(f):
            try:
                out.append(probe_file(f))
            except Exception as exc:
                out.append({"path": os.path.abspath(f), "error":
                            "%s: %s" % (type(exc).__name__, exc)})
                print("ERROR", f, exc)
    with open(os.path.join(OUT, "lift_probe_summary.json"), "w",
              encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    for r in out:
        if "attempts" not in r:
            continue
        print("SUMMARY", r["file"], "r", r["r"],
              [(a["D"], a["entry_error_inf"], a.get("failed_stage"),
                a.get("completeness")) for a in r["attempts"]],
              "alg_any", r["algebraic_probe"]["any_accepted"])


if __name__ == "__main__":
    main()
