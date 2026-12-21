#!/usr/bin/env python3
"""Direction (1): theta primal X*, dual kernel and umbrella vectors as
block-alphabet / weight generators at widths m=1,2,3.

All quantities are computed from the unique optimal primal X* and dual M*
of w3 (phase 0).  Outputs: outputs/theta_primal_blocks.json
"""
import itertools
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theta_common import (THETA7, THETA5, F2, F3, theta_weighted, alpha_weighted,
                          conflict_matrix, is_independent, block_system_from_versions)

TH = THETA7
Y = (7.0 - TH) / 2.0


def xstar():
    f = np.array([1 / 7, 0, F2, F3, F3, F2, 0])
    return np.array([[f[(j - i) % 7] for j in range(7)] for i in range(7)]), f


def main():
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    report = {"theta": TH, "y": Y, "F2": F2, "F3": F3}
    X, f = xstar()
    evals = np.linalg.eigvalsh(X)
    edgesC7 = [(i, (i + 1) % 7) for i in range(7)]
    # dual M* = theta I - J + y A
    A = np.zeros((7, 7))
    for i, j in edgesC7:
        A[i, j] = A[j, i] = 1
    M = TH * np.eye(7) - np.ones((7, 7)) + Y * A
    report["Xstar_checks"] = {
        "trace": float(np.trace(X)),
        "eigenvalues": [float(v) for v in evals],
        "edge_entries_max_abs": float(max(abs(X[i, j]) for i, j in edgesC7)),
        "row_sum": float(X.sum(axis=1)[0]),
        "Mstar_Xstar_max_abs": float(np.max(np.abs(M @ X))),
        "Mstar_eigenvalues": [float(v) for v in np.linalg.eigvalsh(M)],
        "theta_over_7": TH / 7,
        "one_half_minus_theta_over_14": 0.5 - TH / 14,
    }
    # umbrella vectors: rows of factor of G = 7 X*
    G = 7 * X
    wv, V = np.linalg.eigh(G)
    idx = np.argsort(wv)[::-1][:3]
    U = V[:, idx] * np.sqrt(wv[idx])
    U = U / np.linalg.norm(U, axis=1)[:, None]
    report["umbrella_checks"] = {
        "G_eigenvalues": [float(v) for v in np.sort(wv)[::-1]],
        "U_shape": list(U.shape),
        "row_norm_min_max": [float(np.linalg.norm(U, axis=1).min()),
                              float(np.linalg.norm(U, axis=1).max())],
        "Gram_minus_7Xstar_max_abs": float(np.max(np.abs(U @ U.T - G))),
        "Gram_values_by_distance": [float((U @ U.T)[0, d]) for d in range(7)],
    }
    c = U.mean(axis=0)
    c = c / np.linalg.norm(c)
    dots = U @ c
    report["umbrella_handle"] = {
        "c_norm": float(np.linalg.norm(c)),
        "c_dot_u_values": [float(x) for x in dots],
        "inverse_square": float(1.0 / (dots[0] ** 2)),
        "theta_complement_theory": float(7.0 / TH),
    }
    # ---- weights on m=1 graph C7 ----
    alpha = TH + (7 - TH) * math.cos(2 * math.pi / 7)
    beta = TH + (7 - TH) * math.cos(4 * math.pi / 7)
    weight_defs = {
        "uniform": [1.0] * 7,
        "Xstar_row": f.tolist(),
        "Xstar_row_scaled_7": (7 * f).tolist(),
        "Xstar_row_scaled_7sq": (49 * f).tolist(),
        "dual_multiplier": [7.0, alpha, beta, 0.0, 0.0, beta, alpha],
        "dual_kernel_inverse_DFT": [TH, Y, 0.0, 0.0, 0.0, 0.0, Y],
        "delsarte_primal_type": [0.0, 0.0, 1.6038754716096766, 0.7137917357844188,
                                  0.7137917357844188, 1.6038754716096766, 0.0],
    }
    report["single_copy_weights"] = {}
    for name, w in weight_defs.items():
        thw, st = theta_weighted(edgesC7, w)
        alw, chosen, msg = alpha_weighted(7, edgesC7, w)
        report["single_copy_weights"][name] = {
            "w": [float(x) for x in w], "sum_w": float(sum(w)),
            "theta_w": thw, "alpha_w": alw,
            "ratio_theta_over_alpha": (thw / alw if alw else None),
            "status": st,
        }
        print(f"m=1 {name}: theta_w={thw:.9f} alpha_w={alw:.9f} "
              f"ratio={thw/alw if alw else None}", flush=True)

    # ---- tensor-product weights on C7^m ----
    verts2 = list(itertools.product(range(7), repeat=2))
    edges2 = conflict_matrix(verts2, 2)
    report["m2_weight_tests"] = {}
    for name in ("uniform", "Xstar_row_scaled_7", "dual_kernel_inverse_DFT",
                 "delsarte_primal_type"):
        w = np.array(weight_defs[name], dtype=float)
        w2 = np.array([w[i] * w[j] for i, j in verts2])
        thw, st = theta_weighted(edges2, w2)
        pred = report["single_copy_weights"][name]["theta_w"] ** 2
        alw, chosen, msg = alpha_weighted(49, edges2, w2, time_limit=15)
        report["m2_weight_tests"][name] = {
            "theta_w_tensor": thw, "theta_single_squared": pred,
            "multiplicativity_error": abs(thw - pred) if thw else None,
            "alpha_w": alw, "root_theta_w_2": thw ** 0.5 if thw else None,
        }
        print(f"m=2 tensor {name}: theta_w={thw:.6f} pred={pred:.6f} "
              f"root={thw**0.5:.6f} alpha={alw}", flush=True)

    # m=1,2,3 rates for the orthonormal/tensor weights (multiplicativity)
    for name in ("Xstar_row_scaled_7", "dual_kernel_inverse_DFT",
                 "delsarte_primal_type", "uniform"):
        base = report["single_copy_weights"][name]["theta_w"]
        report.setdefault("tensor_weight_roots", {})[name] = {
            "m1": base,
            "m2": base,
            "m3": base,
            "note": "theta_w on C7^m with product weights = base^m (verified m=2); "
                    "root theta_w^(1/m) = base.",
        }

    # ---- block alphabets from theta primal support ----
    # support of X* first row: {0,+-2,+-3}; define versions as level sets of
    # the distance-to-0 absolute class restricted to support?  Test natural
    # partitions of the support (and of all Z7) and screen with weighted theta.
    abs_support = [0, 2, 3, 4, 5]
    # candidate alphabets (independent sets in C7) from theta data:
    # pairs at distance +-2 or +-3 are non-adjacent.
    cands = {
        "support_ranges_2_3": [0, 2, 5],       # {0,+-2}: independent? 0 not adj +-2
        "support_pair_23": [2, 5],             # {+-2}
        "support_pair_33": [3, 4],             # {+-3}
        "zero_plus_pm2": [0, 2, 5],
        "zero_plus_pm3": [0, 3, 4],
    }
    report["theta_support_alphabets"] = {}
    for name, inds in cands.items():
        words = [(i,) for i in inds]
        ok = is_independent(words, 1)
        report["theta_support_alphabets"][name] = {"vertices": inds,
                                                   "independent": ok,
                                                   "size": len(inds)}

    # ---- m=2,3 block systems from theta support weight thresholds ----
    # Versions = level sets of w_X(x) on Z7^m, keeping only independent level
    # sets as separate versions.  This is a "theta primal weight alphabet".
    w1 = np.array(weight_defs["Xstar_row_scaled_7"])
    report["weight_level_systems"] = {}
    for n in (2, 3):
        verts = list(itertools.product(range(7), repeat=n))
        w = np.array([np.prod([w1[i] for i in x]) for x in verts])
        vals = sorted(set(np.round(w, 10)))
        # group by exact rounded value; only keep groups that are independent
        # (most will not be; record counts)
        groups = {}
        for x, wx in zip(verts, w):
            groups.setdefault(round(float(wx), 9), []).append(x)
        indep_groups = {k: g for k, g in groups.items() if is_independent(g, n)}
        rec = {"levels": len(groups), "independent_level_sets": len(indep_groups),
               "sizes": [len(g) for g in indep_groups.values()]}
        if indep_groups:
            versions = list(indep_groups.values())
            info = block_system_from_versions(versions, n)
            if info["valid"]:
                thw, st = theta_weighted(info["edges"], info["weights"])
                rec.update({"theta_w": thw, "root": thw ** (1.0 / n) if thw else None,
                            "weights": info["weights"]})
        report["weight_level_systems"][f"m{n}"] = rec
        print(f"weight-level m={n}: levels={len(groups)} indep={len(indep_groups)} "
              f"root={rec.get('root')}", flush=True)

    with open(os.path.join(outdir, "theta_primal_blocks.json"), "w") as fp:
        json.dump(report, fp, indent=2)
    print("wrote theta_primal_blocks.json")


if __name__ == "__main__":
    main()
