#!/usr/bin/env python3
"""Validation of betalib.py: F2 gradient FD, HVP symmetry, timing across r."""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import betalib as bl  # noqa: E402
import hesslib as hl  # noqa: E402

R2 = hl.OLD + "/runs/round2/pod4_lower_round2/agents"


def main():
    out = {}
    # ---- gradient & hvp checks on w08 r=3 seed --------------------------
    z = np.load(R2 + "/lq-p4l-w08/outputs/improved/w02_r3_uniform.npz")
    b = bl.herm(z["betas"])
    F, G = bl.f2_grad(b)
    print("r3 F2", F, "cross", bl.beta_residual_fast(b), flush=True)
    rng = np.random.default_rng(3)
    errs = []
    for _ in range(4):
        v = bl.tangent_project(rng.normal(size=b.shape) + 1j * rng.normal(size=b.shape))
        v = 0.5 * (v + np.swapaxes(v.conj(), -1, -2))
        vn = np.sqrt(max(bl.ip(v, v), 1e-300))
        v = v / vn
        pred = bl.ip(G, v)
        eps = 1e-6
        Fp, _ = bl.f2_grad(b + eps * v, need_grad=False)
        Fm, _ = bl.f2_grad(b - eps * v, need_grad=False)
        num = (Fp - Fm) / (2 * eps)
        errs.append(abs(num - pred) / max(abs(num), abs(pred), 1e-14))
    out["gradient_check_r3"] = {"max_rel_err": float(max(errs)),
                                "errs": [float(x) for x in errs]}
    print("grad check r3", out["gradient_check_r3"], flush=True)
    # HVP symmetry
    v = bl.tangent_project(rng.normal(size=b.shape) + 1j * rng.normal(size=b.shape))
    w = bl.tangent_project(rng.normal(size=b.shape) + 1j * rng.normal(size=b.shape))
    v = v / np.sqrt(bl.ip(v, v))
    w = w / np.sqrt(bl.ip(w, w))
    for eta in (1e-4, 1e-5, 1e-6):
        Hv = bl.beta_hvp(b, v, eta=eta)
        Hw = bl.beta_hvp(b, w, eta=eta)
        a, c = bl.ip(w, Hv), bl.ip(v, Hw)
        print("eta", eta, "sym", abs(a - c) / max(abs(a), abs(c), 1e-30),
              "a", a, "c", c, flush=True)
    out["hvp_symmetry"] = {}
    for eta in (1e-4, 1e-5, 1e-6):
        Hv = bl.beta_hvp(b, v, eta=eta)
        Hw = bl.beta_hvp(b, w, eta=eta)
        a, c = bl.ip(w, Hv), bl.ip(v, Hw)
        out["hvp_symmetry"][str(eta)] = {
            "a": a, "c": c, "rel_asym": abs(a - c) / max(abs(a), abs(c), 1e-30)}
    # ---- timing by r ----------------------------------------------------
    out["timing"] = {}
    for name, path, key_r in [
        ("w08_r9", R2 + "/lq-p4l-w08/outputs/improved/w07_r9_s2.npz", 9),
        ("w08_r12", R2 + "/lq-p4l-w08/outputs/improved/w07_r12_s2.npz", 12),
        ("w08_r16", R2 + "/lq-p4l-w08/outputs/improved/gns_r16.npz", 16),
        ("w06_d5", R2 + "/lq-p4l-w06/outputs/arrays/polished_d5.npz", 25),
        ("w06_d6", R2 + "/lq-p4l-w06/outputs/arrays/polished_d6.npz", 36),
    ]:
        z = np.load(path)
        b = bl.herm(z["betas"])
        t0 = time.time()
        F, G = bl.f2_grad(b)
        tg = time.time() - t0
        v = bl.tangent_project(rng.normal(size=b.shape) + 1j * rng.normal(size=b.shape))
        t0 = time.time()
        Hv = bl.beta_hvp(b, v)
        th = time.time() - t0
        out["timing"][name] = {"r": key_r, "f2": float(F),
                               "grad_sec": round(tg, 4),
                               "hvp_sec": round(th, 4)}
        print(name, out["timing"][name], flush=True)
    with open(os.path.join(hl.AGENT, "outputs", "validate_beta.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("wrote validate_beta.json")


if __name__ == "__main__":
    main()
