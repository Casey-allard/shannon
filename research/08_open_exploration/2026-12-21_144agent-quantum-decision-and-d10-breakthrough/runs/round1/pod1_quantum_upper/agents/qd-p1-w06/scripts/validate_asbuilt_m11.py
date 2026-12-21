#!/usr/bin/env python3
"""validate_asbuilt_m11.py -- read-only structural/trivial-point check of the
prior w06 4,957-variable K-lift export under the direct homogeneous formulation.

This script does NOT solve the 4,957-variable SDP and claims no exclusion.
It records:
  * exported dimensions / hashes (read-only prior w06 export),
  * exact trivial point x=0 feasibility of the raw affine system,
  * impossibility of a raw-system Farkas certificate (weak duality at x=0),
  * the homogenized direct conic form dimensions (variables [x,tau], n+1),
  * the naive p=1 trap in the raw variables (Np<=1 forces p<=1/49),
  * lead-provided SCS diagnostic context: C ∩ {p=1} appears feasible for
    this model (p~0.0204; tightened 746-eq model p~0.020408), hence no
    Farkas exclusion exists for it.
Outputs outputs/asbuilt_m11_check.json only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import farkas_formulation as FF  # noqa: E402

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    default_export = (HERE.parents[6] / "2026-12-21_144agent-lower-and-quantum-breakthrough"
                      / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")
    ap.add_argument("--export", type=Path, default=default_export)
    args = ap.parse_args()
    d: Path = args.export
    if not d.exists():
        raise SystemExit(f"export dir not found: {d}")

    sdp = FF.load_w06_export(d)
    raw = sdp.raw_conic()
    direct = sdp.direct_conic()
    trivial = FF.as_built_trivial_point_check(sdp)

    # Inspect raw b vector entries directly from the exported files (read-only).
    with open(d / "block_metadata.json", "r", encoding="utf-8") as fh:
        meta = json.load(fh)
    b = np.load(d / "b.npy")
    b_nz = np.nonzero(b != 0)[0]
    psd_end = int(meta["psd_end_row"])
    neq = int(meta["n_zero_rows"])
    ni = int(meta["n_nonneg_rows"])
    b_ineq = b[psd_end + neq: psd_end + neq + ni]
    ineq_labels = meta["ineq_labels"]
    np_row = [i for i, lab in enumerate(ineq_labels) if lab.replace(" ", "") == "Np<=1"]
    # M2_triv block constant: which block contains psd row 3444?
    m2_rows = []
    for pm in meta["psd_meta"]:
        if pm["label"] in ("old:M2_triv", "old:M2_std"):
            m2_rows.append({"label": pm["label"], "row_start": int(pm["row_start"]),
                            "row_count": int(pm["row_count"])})
    p_vec = sdp.c
    # Naive raw p=1 check: raw system has Np<=1 -> at p=1, 49 <= 1 is violated.
    naive_p1_violation = None
    if np_row:
        idx = np_row[0]
        # G x - h >= 0 at x=e_p is G[p] - h.  Np row: G=-49 e_p, h=-1.
        g_p = float(sdp.G[idx, 0])
        naive_p1_violation = {"row": ineq_labels[idx], "G_p": g_p, "h": float(sdp.h[idx]),
                              "slack_at_p1": g_p - float(sdp.h[idx])}
    # Homogenized direct at p=1 needs tau>=49 from the Np<=1 row: G x - h tau >=0
    # = -49*1 -(-1)*tau = tau-49 >=0.
    out = {
        "agent": "qd-p1-w06",
        "source_export": str(d),
        "source_sha256": {
            "A.npz": sha256_file(d / "A.npz"),
            "b.npy": sha256_file(d / "b.npy"),
            "block_metadata.json": sha256_file(d / "block_metadata.json"),
            "SHA256.json": sha256_file(d / "SHA256.json"),
        },
        "m": int(meta.get("m", -1)),
        "n_variables_raw": int(sdp.n),
        "raw_conic": {
            "shape_A": [int(raw.A.shape[0]), int(raw.A.shape[1])],
            "nnz_A_after_eliminate_zeros": int(raw.A.nnz),
            "zero_dim": raw.zero_dim, "nonneg_dim": raw.nonneg_dim,
            "n_psd_blocks": len(raw.psd_slices),
            "psd_dims": [int(s["d"]) for s in raw.psd_slices],
            "nrows_expected": raw.total_rows_expected(),
            "b_nonzero_indices": [int(v) for v in b_nz],
            "b_nonzero_values": [float(b[v]) for v in b_nz],
        },
        "direct_homogenized_conic": {
            "description": "variables z=(x,tau) in R^(n+1); b has a single 1 on the normalization row p=1",
            "shape_A": [int(direct.A.shape[0]), int(direct.A.shape[1])],
            "nnz_A": int(direct.A.nnz),
            "zero_dim": direct.zero_dim, "nonneg_dim": direct.nonneg_dim,
            "n_psd_blocks": len(direct.psd_slices),
            "psd_dims": [int(s["d"]) for s in direct.psd_slices],
            "nrows_expected": direct.total_rows_expected(),
            "b_nonzero_indices": [int(v) for v in np.nonzero(direct.b != 0)[0]],
            "b_nonzero_values": [float(v) for v in direct.b[direct.b != 0]],
            "normalization_vector_is_ep": bool(np.array_equal(p_vec, np.eye(1, sdp.n, 0).ravel())),
        },
        "raw_trivial_point": trivial,
        "raw_farkas_conclusion": (
            "No Farkas certificate exists for the raw affine system: x=0 is feasible "
            "(checked above), so for every Y in K* with A^T Y=0 one has b^T Y = <Y,s(x=0)> >= 0. "
            "Therefore the raw 'direct feasibility' formulation without normalization is vacuous, "
            "and the earlier max-p SDP always satisfies p* >= 0 with x=0 optimal when p*=0."
        ),
        "naive_p1_in_raw_variables": {
            "violation_record": naive_p1_violation,
            "conclusion": ("Setting p=1 in the raw variables (tau(1)=1 fixed) is a false exclusion: "
                           "Np<=1 forces p<=1/49, so p=1 contradicts an exported valid inequality "
                           "by itself. Homogenization must keep tau as a free variable; then p=1 "
                           "implies tau>=49 and recovers protocols after scaling."),
        },
        "homogenization_math": {
            "raw_to_homogeneous": [
                "E x = f  ->  E x - f tau = 0",
                "G x >= h ->  G x - h tau >= 0",
                "B_k(x) >= 0 -> tau B_{k,0} + sum_i x_i B_{k,i} >= 0",
                "normalization: c^T x = 1 (c=e_p here), tau free",
            ],
            "m2_const": m2_rows,
            "np_row": np_row,
            "scaling_equivalence": ("any raw feasible x with p>0 gives homogeneous point (x/p, 1/p) "
                                    "with c^T x=1; any homogeneous point with c^T x=1 has tau>=49>0 "
                                    "and yields raw feasible x/tau with p=1/tau>0."),
        },
        "honest_context": {
            "lead_provided_SCS_diagnostics": (
                "Per lead message: SCS diagnostics on the full K-lift reach p~0.0204 and on the "
                "tightened 746-equality model p~0.020408 (comparable to degree-3 p=1/49=0.020408163...). "
                "Thus C ∩ {p=1} appears FEASIBLE for this model; no Farkas exclusion certificate exists "
                "for it, and none is claimed here."
            ),
            "not_run_here": ["no CLARABEL solve of the 4,957-variable SDP",
                             "no SCS solve", "no certificate claimed", "no alpha* bound claimed"],
        },
        "status": "formulation_checked_no_exclusion_claimed",
    }
    with open(OUT / "asbuilt_m11_check.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=str)
    print(json.dumps({
        "status": out["status"],
        "raw_shape": out["raw_conic"]["shape_A"],
        "direct_shape": out["direct_homogenized_conic"]["shape_A"],
        "x_zero_feasible": out["raw_trivial_point"]["x_zero_feasible"],
        "raw_eq_max_abs_at_zero": out["raw_trivial_point"]["raw_residuals_at_zero"]["eq_max_abs"],
        "raw_ineq_max_violation_at_zero": out["raw_trivial_point"]["raw_residuals_at_zero"]["ineq_max_violation"],
        "raw_psd_min_eig_at_zero": out["raw_trivial_point"]["psd_min_eig_at_zero"],
        "naive_p1_slack": naive_p1_violation,
    }, indent=2))


if __name__ == "__main__":
    main()
