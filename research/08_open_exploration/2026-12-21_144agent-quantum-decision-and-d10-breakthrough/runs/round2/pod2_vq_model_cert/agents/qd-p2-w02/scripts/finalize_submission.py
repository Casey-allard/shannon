#!/usr/bin/env python3
"""Write outputs/MANIFEST.json and submission.json for qd-p2-w02 round2."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    with open(OUT / "full_K_receipt.json") as f:
        r = json.load(f)
    with open(OUT / "model_export_audit.json") as f:
        m = json.load(f)
    kv = r["matrices"]["K_V"]
    k0 = r["matrices"]["K_0"]
    metrics = {
        "full_K_V_shape": kv["shape"],
        "full_K_V_min_eig": kv["min_eig"],
        "full_K_V_max_eig": kv["max_eig"],
        "full_K_V_n_eig_below_-1e-6": kv["n_eig_below_-1e-6"],
        "full_K_V_min_eigvector_residual_fro": kv["min_eigenvector_residual_fro"],
        "full_K_V_min_eigvector_top540_fraction": kv["min_eigenvector_top540_fraction"],
        "full_K_V_trace": kv["trace"],
        "full_K_V_matrix_sha256": kv["matrix_sha256"],
        "full_K_0_shape": k0["shape"],
        "full_K_0_min_eig": k0["min_eig"],
        "full_K_0_max_eig": k0["max_eig"],
        "full_K_0_n_eig_below_-1e-6": k0["n_eig_below_-1e-6"],
        "full_K_0_trace": k0["trace"],
        "full_K_0_matrix_sha256": k0["matrix_sha256"],
        "pod1_full_direct_KV_min_eig_vq_block_probe": -0.042622297477293514,
        "pod1_reduced_union_min_eig_round1": r["reduced_block_union"]["round1_vq_blocks"]["union_min_eig"],
        "pod1_reduced_union_min_eig_new_model": r["reduced_block_union"]["new_model_VQ_blocks"]["union_min_eig"],
        "diff_full_KV_vs_round1_reduced_union": r["comparison"]["diff_KV_vs_round1_union"],
        "own_projection_union_min_eig": r["our_projection_vs_reduced"]["union_min_eig_from_our_projections"],
        "own_projection_vs_full_KV_spectrum_max_abs_err": r["our_projection_vs_reduced"]["spectrum_max_abs_err_vs_full_KV_complex"],
        "full_KV_matches_own_projection_min_eig_abs_err": abs(kv["min_eig"] - r["our_projection_vs_reduced"]["union_min_eig_from_our_projections"]),
        "pod1_reported_K0_min_eig": -1.6185921796222306e-17,
        "diff_full_K0_vs_reported": r["comparison"]["diff_K0_vs_reported"],
        "x_full_shape": r["x_full"]["shape"],
        "x_full_p": r["x_full"]["p_x0"],
        "model_manifest_files": m["n_manifest_files"],
        "model_manifest_hash_mismatches": len(m["hash_mismatches"]),
        "model_tail_is_minus_R": m["tail_is_minus_R"],
        "model_tail_minus_minus_R_max_abs": m["tail_minus_minus_Rx_max_abs"],
        "model_manifest_VQ_full_Apsd_rowmajor_sha256": m["selected_hashes"]["VQ_full_Apsd_rowmajor.npz"],
        "full_KV_PSD_at_SCS": r["comparison"]["full_KV_PSD"],
        "full_K0_PSD_at_SCS": r["comparison"]["full_K0_PSD"],
    }
    files = []
    for p in sorted(AGENT.rglob("*")):
        if p.is_file() and p.name != "MANIFEST.json":
            files.append({"path": str(p.relative_to(AGENT)),
                          "bytes": p.stat().st_size,
                          "sha256": sha(p)})
    with open(OUT / "MANIFEST.json", "w") as f:
        json.dump({"agent": "qd-p2-w02", "files": files,
                   "n_files": len(files)}, f, indent=2)
    scripts = [f["path"] for f in files if f["path"].startswith("scripts/")]
    outputs = [f["path"] for f in files if f["path"].startswith("outputs/")]
    all_files = [f["path"] for f in files]
    claim = (
        "Independent full-space 1080x1080 rebuild at round-1 SCS candidate x_full=T@x_red "
        f"(p={r['x_full']['p_x0']:.16g}): K_V=[[L_H2,L_HVQ],[L_VQH,L_VQ2]] min eig "
        f"{kv['min_eig']:.16g} (matches Pod1 full direct -0.042622297477293514 to ~3e-17; "
        f"differs from Pod1 float32 reduced-block union -0.042622297525739636 by 4.84e-11); "
        f"K_0=[[L_H2,L_HB0],[L_B0H,L_B0^2]] min eig {k0['min_eig']:.6e} (PSD to roundoff; "
        "reported -1.6186e-17, diff 4.0e-18). At this diagnostic point valid K_V is violated "
        "(14 eigenvalues < -1e-6), K_0 is PSD to roundoff. Current Pod1 canonical model export "
        "hashes match VQ_MODEL_SHA256.json (18/18) and VQ tail rows equal -R_k (A=-R), b=0 "
        "(corrected sign). Diagnostic only: no certificate, no proof of infeasibility, no m=11 claim."
    )
    submission = {
        "agent": "qd-p2-w02",
        "pod": "pod2_vq_model_cert",
        "assignment": "Independent FULL-SPACE rebuild of K_V (1080x1080) at round-1 SCS candidate and K_0 check",
        "claim": claim,
        "status": "diagnostic full-space rebuild complete; K_V min eig -0.04262229747729354 at SCS point; no certificate/CBD claim; alpha*(C7^2) remains {10,11}",
        "best_residual": kv["min_eig"],
        "best_residual_semantics": "most negative full-space eigenvalue of K_V at round-1 SCS candidate; NOT a POVM/code residual and NOT a certificate",
        "metrics": metrics,
        "scripts": scripts,
        "outputs": outputs,
        "files": all_files,
        "notes": [
            "x_full reconstructed as sparse T (reduction_map.npz, shape 4957x4378) @ scs_probe_x['x']; p=x[0]=0.02040544716098619.",
            "K_V/K_0 assembled directly in full 1080x1080 word basis from x_full, without calling build_vq_blocks.py or its reduced R blocks as construction input. Prior w06 orbit/layout/old-moment functionals used only to decode parameter conventions.",
            "T_V/E_V message counting derived by relabeling i->0: same msg: val0+(m-1)val3; diff msg: val1+val2+(m-2)val4; K=[[HH,HA],[HA^dag,AA]].",
            "Full K_V min eig -0.04262229747729354 matches Pod1 vq_block_probe full direct -0.042622297477293514 to 3e-17 and our Q^T K_V Q projections union (-0.04262229747729372) to 2e-16.",
            "Pod1 round1/current reduced blocks are stored float32; their evaluated union min eig -0.042622297525739636 differs from full double by 4.84e-11 (within the ~5e-11 tolerance; interface's 'exact match' mantissa claim is slightly overstated). No misindexing/validity mismatch.",
            "K_0 min eig -1.217864620504799e-17 vs reported -1.6185921796222306e-17; both zero to machine precision.",
            "Current canonical model manifest VQ_MODEL_SHA256.json: 18/18 exact hashes match, including corrected VQ_full_Apsd_rowmajor sha256 51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad; VQ tail rows = -R_k@x (max diff 2.22e-16), b_psd=0 on tail; corrected A=-R sign enforces valid K_V>=0. Old +R export/stale scs_vq_probe sign not used.",
            "No certificate, no SDP solve, no primal code, no Farkas dual, no <1e-12 claim; SCS point is diagnostic and violates valid K_V."
        ],
    }
    with open(AGENT / "submission.json", "w") as f:
        json.dump(submission, f, indent=2)
    print("wrote submission.json and outputs/MANIFEST.json; files:", len(files),
          "K_V min eig:", kv["min_eig"], "K_0 min eig:", k0["min_eig"])


if __name__ == "__main__":
    main()
