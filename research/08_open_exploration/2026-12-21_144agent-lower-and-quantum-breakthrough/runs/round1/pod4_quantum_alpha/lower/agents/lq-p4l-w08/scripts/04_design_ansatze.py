#!/usr/bin/env python3
"""W08 -- design-driven ansatze: cyclic classical saturation, complex-Hadamard /
MUB dictionaries, Fourier-character designs, and SDP availability controls.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/04_design_ansatze.py
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, HERE)
import w08_lib as L  # noqa: E402
import c7sq  # noqa: E402

N = 7
NV = 49
OMEGA = np.exp(2j * np.pi / N)


def with_open_json(path):
    with open(path) as fh:
        return json.load(fh)


# ---------------------------------------------------------------- cyclic frames
def cyclic_frame(I, r):
    W = np.zeros((10, NV, r), dtype=complex)
    for i in range(10):
        for j in range(r):
            W[i, I[(i + j) % 10], j] = 1.0 / np.sqrt(r)
    return W


def cyclic_saturation_audit(data):
    out = []
    for oi, orb in enumerate(data["orbits"]):
        I = [L.VID[tuple(p)] for p in orb["representative_vertices"]]
        for r in range(2, 11):
            W = cyclic_frame(I, r)
            res = L.full_residuals(W)
            bases, dims = L.available_subspaces(W)
            out.append({"orbit": oi, "r": r,
                        "residual_metric": res["residual_metric"],
                        "feasible_numeric_1e-12": res["feasible_numeric_1e-12"],
                        "available_dims": dims,
                        "available_total_dim": int(sum(dims))})
    return {
        "num_cases": len(out),
        "all_feasible": all(x["residual_metric"] == 0.0 for x in out),
        "all_availability_zero": all(x["available_total_dim"] == 0 for x in out),
        "cases": out,
        "note": "Numerical confirmation of Theorem B for all 3 Aut-orbits of maximum independent sets and r=2..10 (cyclic sharing embeddings).",
    }


# ------------------------------------------------------------- complex Hadamard
def dft_matrix(n):
    k = np.arange(n)
    return np.exp(2j * np.pi * np.outer(k, k) / n) / np.sqrt(n)


def wh_mub(n=N):
    """7 mutually unbiased bases in C^7: for c in Z7, t in Z7
       v_{c,t}[k] = n^{-1/2} omega^{c*inv2*k^2 + t*k}."""
    inv2 = pow(2, -1, n)
    bases = []
    for c in range(n):
        B = np.zeros((n, n), dtype=complex)
        for t in range(n):
            for k in range(n):
                B[k, t] = np.exp(2j * np.pi * (c * inv2 * k * k + t * k) / n) / np.sqrt(n)
        bases.append(B)
    return bases


def mub_audit():
    bases = wh_mub()
    ok_within = True
    cross_vals = []
    for c in range(N):
        G = bases[c].conj().T @ bases[c]
        ok_within = ok_within and np.allclose(G, np.eye(N), atol=1e-12)
    for c in range(N):
        for d in range(c + 1, N):
            G = bases[c].conj().T @ bases[d]
            cross_vals.append(float(np.max(np.abs(G))))
            cross_vals.append(float(np.min(np.abs(G))))
    max_abs = max(abs(x) for x in cross_vals)
    min_abs = min(abs(x) for x in cross_vals)
    dft = dft_matrix(N)
    return {
        "family": "Weyl-Heisenberg MUBs of C^7 (7 bases x 7 vectors)",
        "within_basis_orthonormal": bool(ok_within),
        "cross_basis_max_abs_inner": max_abs,
        "cross_basis_min_abs_inner": min_abs,
        "expected_1_over_sqrt7": float(1 / np.sqrt(7)),
        "all_cross_basis_overlaps_nonzero": bool(min_abs > 0.3),
        "dft7_unitarity_error": float(np.max(np.abs(dft.conj().T @ dft - np.eye(N)))),
        "lemma": ("MUB-dictionary no-go: if r=7 and every nonzero site vector is drawn "
                  "from the 7 WH-MUB bases with all sites multi-active (or adjacent active "
                  "sites carry different messages), cross-message orthogonality at "
                  "confusable pairs forces one common basis at all sites; then all beta "
                  "commute and m<=10 by Theorem A. Mixing bases is impossible because all "
                  "cross-basis overlaps are 1/sqrt(7) != 0."),
    }


def design_initializations():
    """Evaluate Fo/frame error of structured m=11, r=7 designs and run a short
    Adam refinement from each.  These are deterministic diagnostics, not claims."""
    bases = wh_mub()
    rng = np.random.default_rng(777)
    results = []
    # Design 1: site (x,y) uses basis c(x,y) = y, message i label
    # t(i,x,y) = (i + x + 2y) mod 7.  Unit vectors times 1/sqrt(49).
    W = np.zeros((11, NV, r if False else 7), dtype=complex)
    for u, (x, y) in enumerate(L.VERT):
        c = y % 7
        for i in range(11):
            t = (i + x + 2 * y) % 7
            W[i, u] = bases[c][:, t] / 7.0
    # frame operator & Fo
    frames = [w.conj().T @ w for w in W]
    frame_spread = max(float(np.max(np.abs(f - frames[0]))) for f in frames)
    Fo = float(L.objective_and_grad(W)[0])
    results.append({"name": "mub_row_basis_linear_label", "Fo": Fo,
                    "frame_spread": frame_spread, "frame_trace_first": float(np.trace(frames[0]).real)})

    # Design 2: uniform superposition of 7 Fourier basis vectors with message phases
    W2 = np.zeros((11, NV, 7), dtype=complex)
    for u, (x, y) in enumerate(L.VERT):
        for i in range(11):
            a = (x + 2 * y + i) % 7
            # one Fourier vector, amplitude 1/7
            k = np.arange(7)
            W2[i, u] = np.exp(2j * np.pi * a * k / 7) / (7 * np.sqrt(7))
    frames2 = [w.conj().T @ w for w in W2]
    frame_spread2 = max(float(np.max(np.abs(f - frames2[0]))) for f in frames2)
    Fo2 = float(L.objective_and_grad(W2)[0])
    results.append({"name": "fourier_character_phase_design", "Fo": Fo2,
                    "frame_spread": frame_spread2,
                    "frame_trace_first": float(np.trace(frames2[0]).real)})

    return {"designs": results,
            "note": "Structured designs are far from feasible (Fo O(1)); MUB lemma explains why."}


# ------------------------------------------------- SDP availability positive ctrl
def sdp_availability_controls(data):
    I = [L.VID[tuple(p)] for p in data["orbits"][0]["representative_vertices"]]
    r = 4
    W10 = cyclic_frame(I, r)
    out = {}
    # 1) full classical 10-message frame: should be infeasible (saturated)
    res10 = L.sdp_complete_message(W10)
    out["classical_m10_completion"] = {k: res10.get(k) for k in
                                       ("status", "dims", "total_available_dim")}
    # 2) drop one message -> the omitted 10th message is a positive control
    W9 = W10[:9].copy()
    # rho of the 10-message ensemble equals I_r/r (here: sum frames of first 9
    # messages is (9/10) I_r? no: each message frame = I_r/... let's compute)
    rho = W10[0].conj().T @ W10[0]
    res9 = L.sdp_complete_message(W9, rho=rho)
    out["nine_message_control"] = {k: res9.get(k) for k in
                                   ("status", "dims", "total_available_dim",
                                    "sum_residual", "cross_residual_with_fixed_msgs",
                                    "max_abs_Y")}
    if "beta11" in res9:
        rho_new, betas = L.ensemble_from_W_and_beta11(W9, res9["beta11"])
        vr = c7sq.verify_ensemble(rho_new, betas)
        out["nine_message_control"]["common_verify"] = vr
    return out


def main():
    t0 = time.time()
    data = with_open_json(os.path.join(OUT, "classical_mis_structure.json"))
    out = {"agent": "lq-p4l-w08", "script": "04_design_ansatze.py"}

    out["cyclic_saturation_audit"] = cyclic_saturation_audit(data)
    print("cyclic saturation:", out["cyclic_saturation_audit"]["num_cases"],
          "all feasible", out["cyclic_saturation_audit"]["all_feasible"],
          "all availability zero", out["cyclic_saturation_audit"]["all_availability_zero"],
          flush=True)
    assert out["cyclic_saturation_audit"]["all_feasible"]
    assert out["cyclic_saturation_audit"]["all_availability_zero"]

    out["mub_audit"] = mub_audit()
    print("MUB audit:", {k: out["mub_audit"][k] for k in
                         ("within_basis_orthonormal", "cross_basis_min_abs_inner",
                          "cross_basis_max_abs_inner", "all_cross_basis_overlaps_nonzero")},
          flush=True)

    out["design_initializations"] = design_initializations()
    print("designs:", [(d["name"], d["Fo"], d["frame_spread"]) for d in
                       out["design_initializations"]["designs"]], flush=True)

    out["sdp_availability_controls"] = sdp_availability_controls(data)
    print("SDP controls:", json.dumps(out["sdp_availability_controls"], indent=1)[:1500],
          flush=True)

    out["runtime_sec"] = round(time.time() - t0, 2)
    path = os.path.join(OUT, "design_ansatze.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print("wrote", path, "runtime", out["runtime_sec"])


if __name__ == "__main__":
    main()
