#!/usr/bin/env python3
"""Detailed local-minimum / structure analysis of the best frame per rank.

Reads outputs/best_frames/r{03..12}_best.npz and writes
outputs/best_analysis.json and outputs/best_analysis.md.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w01lib as W

AGENT_DIR = os.path.dirname(HERE)
OUT = os.path.join(AGENT_DIR, "outputs")
BEST_DIR = os.path.join(OUT, "best_frames")


def structural_diagnostics(Q, lam):
    m, nv, r = Q.shape
    Wa = Q * lam[None, None, :]
    eigs = lam ** 2
    pr = float((np.sum(eigs) ** 2) / np.sum(eigs ** 2))
    row_norm = np.sqrt(np.sum(np.abs(Wa) ** 2, axis=2))  # (m,49)
    # pair overlaps |Tr(W_i^* W_j)| (||W_i||_F=1)
    O = np.abs(np.einsum("iua,jua->ij", Wa.conj(), Wa))
    pairs = []
    for i in range(m):
        for j in range(i + 1, m):
            pairs.append({"i": i, "j": j, "abs_Tr": float(O[i, j]),
                          "frame_distance_minphase": float(math.sqrt(max(0.0, 2.0 - 2.0 * O[i, j])))})
    pairs.sort(key=lambda x: -x["abs_Tr"])
    # per-vertex sharing
    thresh = 1e-3
    share = (row_norm > thresh).sum(axis=0)
    per_msg_support = (row_norm > thresh).sum(axis=1)
    # residual decomposition per message pair: diagonal vs off-diagonal
    diag_l2 = 0.0
    off_l2 = 0.0
    pair_contrib = []
    for i in range(m):
        for j in range(i + 1, m):
            K = W.M * (Wa[i] @ Wa[j].conj().T)
            d = float(np.sum(np.abs(np.diag(K)) ** 2))
            tot = float(np.sum(K.real ** 2 + K.imag ** 2))
            diag_l2 += d
            off_l2 += tot - d
            pair_contrib.append({"i": i, "j": j, "fro2": tot, "diag_fro2": d,
                                 "offdiag_fro2": tot - d})
    pair_contrib.sort(key=lambda x: -x["fro2"])
    Fo = W.objective_pairs(Wa)
    return {
        "effective_participation_rank_rho": pr,
        "rho_eigs_sorted": [float(x) for x in np.sort(eigs)[::-1]],
        "lam_min_over_max": float(np.min(np.abs(lam)) / max(np.max(np.abs(lam)), 1e-300)),
        "row_norm_min": float(np.min(row_norm)),
        "row_norm_max": float(np.max(row_norm)),
        "row_norm_zeros_below_1e-3": int((row_norm <= 1e-3).sum()),
        "support_rows_per_message_gt_1e-3": [int(x) for x in per_msg_support],
        "shared_vertex_counts_gt_1e-3": [int(x) for x in share],
        "max_messages_sharing_a_vertex": int(share.max()),
        "top_frame_overlaps_abs_Tr": pairs[:6],
        "max_frame_overlap_abs_Tr": float(pairs[0]["abs_Tr"]),
        "min_frame_distance": float(pairs[0]["frame_distance_minphase"]),
        "fo_diagonal_fraction": float(diag_l2 / max(diag_l2 + off_l2, 1e-300)),
        "top_residual_pairs": pair_contrib[:6],
    }


def local_min_test(Q, lam, n_dirs=24, eps=1e-2, seed=12345):
    """Random tangent perturbations: fraction with F(retract(+/- eps v)) > Fo."""
    rng = np.random.default_rng(seed)
    Fo = W.objective_pairs_q(Q, lam)
    m, nv, r = Q.shape
    vals = []
    for _ in range(n_dirs):
        Gq = rng.normal(size=(m, nv, r)) + 1j * rng.normal(size=(m, nv, r))
        vQ = W.stiefel_project_batch(Q, Gq)
        vlam = rng.normal(size=r)
        vlam = vlam - np.dot(vlam, lam) * lam
        nrm = math.sqrt(float(np.sum(np.abs(vQ) ** 2) + np.dot(vlam, vlam)))
        vQ = vQ / nrm
        vlam = vlam / nrm
        for s in (1.0, -1.0):
            Qn, ln = W.retract_eigh(Q, lam, vQ, vlam, s * eps)
            vals.append(W.objective_pairs_q(Qn, ln) - Fo)
    vals = np.asarray(vals)
    return {
        "eps": eps, "n_directions": n_dirs,
        "fraction_increasing": float(np.mean(vals > 0)),
        "min_delta": float(np.min(vals)), "median_delta": float(np.median(vals)),
        "max_delta": float(np.max(vals)),
        "is_local_min_sampled": bool(np.all(vals > 0)),
    }


def main():
    out = {"description": "Structure/local-minimum diagnostics for best frame per rank (r=3..12, m=11).",
           "by_rank": {}}
    md = ["# Best-frame analysis (W01)", "",
          "| r | best Fo | max pair Fro | max |K| | orth err | stat grad | participation rank rho | max frame overlap | Fo diagonal frac | sampled local min |",
          "|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|"]
    # duplicate stationary point calibration: [classical m10, duplicate message 0]
    dup = {}
    for r in range(3, 13):
        Q10 = W.classical_Q(r, indep=W.MILP_INDEP, indep2=W.MILP_INDEP2)
        Qdup = np.stack(Q10 + [Q10[0]])
        lam_u = np.ones(r) / math.sqrt(r)
        Fo_d = W.objective_pairs_q(Qdup, lam_u)
        Fo_g, GQ, glam = W.riemann_grad_pairs(Qdup, lam_u)
        dup[str(r)] = {"Fo": float(Fo_d), "predicted_2_over_r": float(2.0 / r),
                       "grad_norm": float(W.batch_norm(GQ, glam))}
    out["duplicate_stationary_calibration"] = dup

    for r in range(3, 13):
        path = os.path.join(BEST_DIR, "r%02d_best.npz" % r)
        if not os.path.exists(path):
            print("missing", path)
            continue
        z = np.load(path)
        Q = np.asarray(z["Q"], dtype=np.complex128)
        lam = np.asarray(z["lam"], dtype=np.float64)
        audit = W.audit_v2(Q, lam)
        struct = structural_diagnostics(Q, lam)
        lm = local_min_test(Q, lam)
        entry = {"r": int(r), "files": os.path.basename(path),
                 "audit": audit, "structure": struct, "local_min_test": lm}
        mu = os.path.join(BEST_DIR, "r%02d_best.npz.manifest.json" % r)
        if os.path.exists(mu):
            with open(mu) as fh:
                entry["manifest"] = json.load(fh)
        out["by_rank"][str(r)] = entry
        md.append("| %d | %.10g | %.3e | %.3e | %.2e | %.2e | %.3f | %.4f | %.3f | %s |" % (
            r, audit["Fo"], audit["max_pair_fro"], audit["max_pair_maxabs"],
            audit["orthogonality_error"], audit["stationarity_grad_norm"],
            struct["effective_participation_rank_rho"],
            struct["max_frame_overlap_abs_Tr"],
            struct["fo_diagonal_fraction"],
            "yes" if lm["is_local_min_sampled"] else "no"))
        print("r=%d Fo=%.10g maxpair=%.3e grad=%.2e PR=%.3f maxOverlap=%.4f diagfrac=%.3f localmin=%s" %
              (r, audit["Fo"], audit["max_pair_fro"], audit["stationarity_grad_norm"],
               struct["effective_participation_rank_rho"],
               struct["max_frame_overlap_abs_Tr"], struct["fo_diagonal_fraction"],
               lm["is_local_min_sampled"]), flush=True)
    out["summary_table_markdown"] = md
    W.json_dump(os.path.join(OUT, "best_analysis.json"), out)
    with open(os.path.join(OUT, "best_analysis.md"), "w") as fh:
        fh.write("\n".join(md) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
