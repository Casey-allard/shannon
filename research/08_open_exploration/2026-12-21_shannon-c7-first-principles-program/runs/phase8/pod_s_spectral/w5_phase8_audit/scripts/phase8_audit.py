#!/usr/bin/env python3
"""w5 Phase-8 consolidated audit: face dims, lead n=2 candidate, worker scan."""
from __future__ import annotations

import glob
import itertools
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)


def load(p):
    with open(p) as fh:
        return json.load(fh)


def main():
    out = {"checks": {}, "worker_outputs": {}, "discrepancies": []}
    fc = load(os.path.join(OUT_ROOT, "face_cert.json"))
    out["checks"]["face_cert"] = {
        "pass": fc["pass"], "n2": {k: v for k, v in fc["results"]["2"].items() if k != "_C"},
        "n3": fc["results"]["3"], "struct_samples": fc["structured_exact_face_family"],
        "random_LP_n2": fc.get("random_LP_vertices_n2"), "calibrations": fc["calibrations"],
    }
    if not fc["pass"]:
        out["discrepancies"].append("face_cert failed")
    rlp = fc.get("random_LP_vertices_n2", {})
    if rlp.get("num_below_target_2_3_nln7", 0) > 0:
        out["discrepancies"].append("random LP P2 sample below (2/3)nln7 target")
    # lead n=2 candidate
    lp = os.path.join(POD, "lead", "outputs", "n2_extreme_best.npy")
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    if os.path.exists(lp):
        p = np.load(lp)
        H = -sum(float(x) * math.log(float(x)) for x in p if x > 1e-15)
        # Fourier B^2\{0} residual
        B = [0, 1, 2, 5, 6]
        maxres = 0.0
        for f in itertools.product(B, repeat=2):
            if f == (0, 0):
                continue
            val = sum(p[i] * np.exp(-2j * math.pi * (f[0] * (i // 7) + f[1] * (i % 7)) / 7) for i in range(49))
            maxres = max(maxres, abs(val))
        W = np.eye(7) + (1 / (2 * math.cos(math.pi / 7))) * np.array(
            [[1 if (i - j) % 7 in (1, 6) else 0 for j in range(7)] for i in range(7)])
        WP = W @ p.reshape(7, 7) @ W.T
        werr = float(np.max(np.abs(WP - theta ** -2)))
        out["checks"]["lead_n2_candidate"] = {
            "path": lp, "shape": list(p.shape), "sum": float(p.sum()), "min": float(p.min()),
            "max_p": float(p.max()), "theta_inv2": theta ** -2,
            "p_max_le_theta_inv2": bool(p.max() <= theta ** -2 + 1e-10),
            "H": H, "target_2_3_2ln7": (2 / 3) * 2 * math.log(7),
            "nln_theta_floor": 2 * math.log(theta),
            "H_gt_target": bool(H > (2 / 3) * 2 * math.log(7)),
            "H_gt_floor": bool(H > 2 * math.log(theta)),
            "max_fourier_residual_B2_nonzero": maxres,
            "max_abs_W2p_minus_theta_2": werr,
            "in_face_numerically": bool(p.min() >= -1e-12 and abs(p.sum() - 1) < 1e-12
                                         and maxres < 1e-10 and werr < 1e-10),
            "note": "Best lead n=2 P2 candidate; entropy above target and below our random LP sample min 2.906963; not a proof of global minimum.",
        }
        if not out["checks"]["lead_n2_candidate"]["H_gt_target"]:
            out["discrepancies"].append("lead n2 candidate entropy is below target (2/3)*2ln7")
    else:
        out["checks"]["lead_n2_candidate"] = None
    # scan workers
    found = {}
    for rel in sorted(glob.glob(os.path.join(POD, "*"))):
        if not os.path.isdir(rel) or os.path.basename(rel) in ("w5_phase8_audit",):
            continue
        files = []
        for root, dirs, fs in os.walk(rel):
            for f in fs:
                if f.endswith(".json") or f.endswith(".npy"):
                    files.append(os.path.relpath(os.path.join(root, f), rel))
        if files:
            found[os.path.basename(rel)] = sorted(files)
    out["worker_outputs"] = found
    out["pass"] = (len(out["discrepancies"]) == 0)
    with open(os.path.join(OUT_ROOT, "verify_phase8_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-8 audit")
    print("=" * 78)
    print("face dims n2:", fc["results"]["2"]["rank_real"], fc["results"]["2"]["linear_kernel_dim"],
          fc["results"]["2"]["probability_affine_face_dim"])
    print("face dims n3:", fc["results"]["3"]["rank_real"], fc["results"]["3"]["linear_kernel_dim"],
          fc["results"]["3"]["probability_affine_face_dim"])
    if out["checks"]["lead_n2_candidate"]:
        c = out["checks"]["lead_n2_candidate"]
        print("lead n2: H", c["H"], "target", c["target_2_3_2ln7"], "gt", c["H_gt_target"],
              "Werr", c["max_abs_W2p_minus_theta_2"], "Ferr", c["max_fourier_residual_B2_nonzero"])
    print("workers with outputs:", found)
    print("discrepancies:", out["discrepancies"])
    print("PASS" if out["pass"] else "FAIL")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
