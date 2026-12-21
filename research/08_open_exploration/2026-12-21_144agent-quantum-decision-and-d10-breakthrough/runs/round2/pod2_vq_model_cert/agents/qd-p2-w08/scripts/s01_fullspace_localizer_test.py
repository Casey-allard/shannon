#!/usr/bin/env python3
"""s01: falsification test of the strengthened localizers on genuine exact protocols.

For every protocol: verify protocol axioms from first principles, then build
full-space (no symmetry reduction) word-space Gram localizers K_0, K_V,
L_{(H-V_Q)^2}, L_{V_Q^2}, L_{B_i^2}, L_{H^2}; record min eigenvalues.
Also record the KNOWN-INVALID L_{R_Q} as a negative control (expected negative
on non-uniform H protocols).
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vq_protocols as P  # noqa: E402


def main():
    t0 = time.time()
    protocols = P.all_protocols()
    out = {
        "description": "Full-space first-principles falsification test of "
                       "V_Q-strengthened localizers on genuine exact protocols",
        "localizers": ["K_0", "K_V", "L_(H-V_Q)^2", "L_{V_Q^2}", "L_{B_i^2} (all i)",
                       "L_{H^2}", "K_i (all i, completeness)"],
        "invalid_negative_control": "L_{R_Q}, R_Q=H-V_Q (must NOT be imposed; "
                                    "expected negative eig on non-uniform H protocols)",
        "protocols": [],
    }
    P.OUTPUTS.mkdir(parents=True, exist_ok=True)
    (P.OUTPUTS / "arrays").mkdir(exist_ok=True)
    any_violation = False
    for p in protocols:
        print("=== protocol", p["name"], "===", flush=True)
        tv = time.time()
        ver = P.verify_protocol(p)
        print("  verify: m=%d d=%d exact=%s sum_res=%.2e cross=%.2e minH=%.2e minA=%.2e"
              % (ver["m"], ver["d"], ver["exact_protocol_numeric_tol_1e-12"],
                 ver["sum_residual_max"], ver["cross_product_fro_max"],
                 ver["min_eig_H"], ver["min_eig_A"]), flush=True)
        if not ver["exact_protocol_numeric_tol_1e-12"]:
            print("  WARNING: protocol failed numeric tolerance!", flush=True)
        tloc = time.time()
        loc = P.localizers_fullspace(p)
        print("  localizers (%.1fs): min eig K0=%.3e KV=%.3e L_H2=%.3e "
              "L_VQ2=%.3e L_RQ2=%.3e | invalid L_RQ=%.3e | R_Q min eig=%.3e"
              % (time.time() - tloc,
                 loc["min_eigs"]["K0"], loc["min_eigs"]["KV"],
                 loc["min_eigs"]["L_H2"], loc["min_eigs"]["L_VQ2"],
                 loc["min_eigs"]["L_RQ2"], loc["min_eigs"]["L_RQ_invalid"],
                 loc["R_Q_min_eig"]), flush=True)
        # check PSD of all valid strengthened localizers with a generous
        # floating tolerance; exact protocols have residual <=1e-12.
        tol = 1e-9
        valid_min = [
            loc["min_eigs"]["K0"], loc["min_eigs"]["KV"],
            loc["min_eigs"]["L_H2"], loc["min_eigs"]["L_VQ2"],
            loc["min_eigs"]["L_RQ2"],
        ] + [v for k, v in loc["min_eigs"].items()
             if k.startswith("L_B")] \
          + [v for k, v in loc["min_eigs"].items() if k.startswith("K")
             and not k.startswith("KV")]
        worst_valid = float(min(valid_min))
        # drop giant eigenvalue arrays from JSON, keep summaries
        eigs_summary = {k: {"min": float(v[0]), "max": float(v[-1]),
                            "n_below_-1e-9": int(np.sum(v < -1e-9)),
                            "dim": int(len(v))}
                        for k, v in loc["eigs"].items()}
        rec = {
            "protocol": ver,
            "localizer": {
                "word_dim": loc["word_dim"],
                "K_block_dim": loc["K_block_dim"],
                "min_eigs": loc["min_eigs"],
                "eigs_summary": eigs_summary,
                "worst_valid_strengthened_min_eig": worst_valid,
                "all_valid_strengthened_PSD_tol_1e-9": bool(worst_valid >= -tol),
                "L_B2_sum_vs_L_VQ2_max_abs_diff":
                    loc["L_B2_sum_vs_L_VQ2_max_abs_diff"],
                "L_RQ2_vs_compression_KV_max_abs_diff":
                    loc["L_RQ2_vs_compression_KV_max_abs_diff"],
                "hermiticity_KV": loc["hermiticity_KV"],
                "hermiticity_K0": loc["hermiticity_K0"],
                "hermiticity_L_RQ2": loc["hermiticity_L_RQ2"],
                "VQ_equals_H_max_abs": loc["VQ_equals_H_max_abs"],
                "R_Q_min_eig": loc["R_Q_min_eig"],
                "V_Q_min_eig": loc["V_Q_min_eig"],
                "B_i_min_eigs": loc["B_i_min_eigs"],
                "invalid_L_RQ_min_eig": loc["min_eigs"]["L_RQ_invalid"],
                "invalid_L_RQ_PSD": bool(loc["min_eigs"]["L_RQ_invalid"] >= -1e-9),
            },
            "runtime_sec": round(time.time() - tv, 2),
        }
        out["protocols"].append(rec)
        if worst_valid < -tol:
            any_violation = True
            print("  *** VALID STRENGTHENED LOCALIZER VIOLATION ***", flush=True)

        # Save constructed protocols (small arrays) for reproducibility.
        if p["source"].startswith("constructed") or "DEFINITIONS" in p["source"] or \
                "direct sum" in p["source"] or "extension" in p["source"]:
            npz = P.OUTPUTS / "arrays" / (p["name"] + ".npz")
            np.savez(npz, H=p["H"], A=p["A"])
            rec["saved_arrays"] = str(npz.relative_to(P.AGENT_DIR))
            rec["saved_arrays_sha256"] = {
                "H": P.sha_arr(p["H"]), "A": P.sha_arr(p["A"])}
        # source hash for loaded controls
        if "source_path" in p and str(p["source_path"]).endswith(".npz"):
            sp = Path(p["source_path"])
            if sp.exists():
                rec["source_npz_sha256"] = P.sha256_file(sp)

    out["summary"] = {
        "n_protocols": len(out["protocols"]),
        "all_protocols_verified_exact_tol_1e-12": all(
            r["protocol"]["exact_protocol_numeric_tol_1e-12"]
            for r in out["protocols"]),
        "all_valid_strengthened_localizers_PSD_tol_1e-9": not any_violation,
        "any_valid_localizer_violation": bool(any_violation),
        "best_worst_valid_min_eig": float(min(
            r["localizer"]["worst_valid_strengthened_min_eig"]
            for r in out["protocols"])),
        "invalid_L_RQ_negative_protocols": [
            {"name": r["protocol"]["name"],
             "min_eig": r["localizer"]["invalid_L_RQ_min_eig"],
             "R_Q_min_eig": r["localizer"]["R_Q_min_eig"]}
            for r in out["protocols"]
            if not r["localizer"]["invalid_L_RQ_PSD"]],
    }
    out["runtime_sec"] = round(time.time() - t0, 2)
    P.save_json("s01_fullspace_results.json", out)
    print("SUMMARY:", out["summary"], flush=True)
    print("runtime", out["runtime_sec"])


if __name__ == "__main__":
    main()
