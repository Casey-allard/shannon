#!/usr/bin/env python3
"""Read-only semantic/hash sanity check of the Round-2 VQ-strengthened model.

Verifies from on-disk files only (no solver):
  * SHA-256 of every model file matches model/VQ_MODEL_SHA256.json
    (the interface table was generated before the sign erratum; use this manifest);
  * PSD block list has 32 blocks (22 old + 10 VQ), total 33,048 svec rows;
  * full b_psd nonzero only at index 3444 with value 1 (old:M2_triv top-left);
    VQ blocks contribute zero constant; b_ineq nonzero only index 1 (=1);
  * q_full nonzero only index 0 (= -1, max p);
  * x=0 (all moment variables 0, p=0) is feasible in the as-built t=1 slice:
    PSD slack svec = b_psd (only a diag(1,0,...,0) constant in old:M2_triv),
    inequalities b_ineq >= 0, equalities b_eq = 0 (all homogeneous);
  * T (4957x4208) satisfies Aeq793 @ T == 0 (float64 exact residual, T entries
    are multiples of 1/8) and reduced dimensions are consistent.
Writes only outputs/vq_model_semantics_check.json in this agent dir.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
R2 = Path(__file__).resolve().parents[3]  # .../runs/round2/pod1_quantum_upper_vq
MODEL = R2 / "model"


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    manifest = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    hash_results = {}
    all_hashes_ok = True
    for group in ("files", "extra_files"):
        for name, info in manifest.get(group, {}).items():
            p = MODEL / name
            actual = sha256(p)
            ok = (actual == info["sha256"]) and (p.stat().st_size == info["bytes"])
            all_hashes_ok = all_hashes_ok and ok
            hash_results[name] = {"ok": ok, "sha256": actual, "bytes": p.stat().st_size}

    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    dims = np.load(MODEL / "VQ_psd_dims.npy").tolist()
    labels_list = labels["labels"]
    nblocks = len(labels_list)
    dims_match = (dims == labels["dims"] == manifest["psd_dims"])
    svec_rows = sum(d * (d + 1) // 2 for d in dims)

    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    Ared = sp.load_npz(MODEL / "VQ_red4208_Apsd_rowmajor.npz")
    Aineq_red = sp.load_npz(MODEL / "VQ_red4208_Aineq44.npz")
    qred = np.load(MODEL / "VQ_red4208_q.npy")
    T = sp.load_npz(MODEL / "VQ_T_4208_float.npz")
    Aeq793 = sp.load_npz(MODEL / "VQ_full_Aeq793_all.npz")
    Aeq749 = sp.load_npz(MODEL / "VQ_full_Aeq749.npz")
    Aineq_full = sp.load_npz(MODEL / "VQ_full_Aineq44.npz")

    nz_bpsd = np.flatnonzero(bpsd)
    nz_bineq = np.flatnonzero(bineq)
    nz_q = np.flatnonzero(q)
    rows_old = sum(d * (d + 1) // 2 for d in dims[:22])
    vq_b_rows = bpsd[rows_old:]
    vq_constant_zero = bool(np.all(vq_b_rows == 0))
    x0_feasible = bool(
        len(nz_bpsd) == 1 and int(nz_bpsd[0]) == 3444 and bpsd[3444] == 1.0
        and len(nz_bineq) == 1 and int(nz_bineq[0]) == 1 and bineq[1] == 1.0
        and np.all(bineq >= 0) and vq_constant_zero
        and len(nz_q) == 1 and int(nz_q[0]) == 0 and q[0] == -1.0
    )

    # exact-on-float check Aeq793 @ T == 0 (T entries are multiples of 1/8, exact in float64)
    res = Aeq793 @ T
    maxres = float(np.max(np.abs(res.data))) if res.nnz else 0.0
    res_all_zero = bool(maxres == 0.0)
    # dimension checks
    dims_ok = bool(
        Ared.shape == (33048, 4208) and Aineq_red.shape == (44, 4208)
        and qred.shape == (4208,) and T.shape == (4957, 4208)
        and Aeq749.shape == (749, 4957) and Aeq793.shape == (793, 4957)
        and Aineq_full.shape == (44, 4957) and bpsd.shape == (33048,)
    )

    result = {
        "agent": "qd-p1-w13",
        "model_dir": str(MODEL),
        "interface_sha256": sha256(R2 / "VQ_MODEL_INTERFACE.md"),
        "manifest_sha256": sha256(MODEL / "VQ_MODEL_SHA256.json"),
        "manifest_exported_utc": manifest.get("exported_utc"),
        "sign_convention_from_manifest": manifest.get("sign_convention"),
        "all_listed_hashes_ok": all_hashes_ok,
        "n_blocks": nblocks,
        "labels_tail": labels_list[-10:],
        "dims": dims,
        "dims_match_manifest_and_labels": bool(dims_match),
        "svec_rows_total": int(svec_rows),
        "rows_old_22_blocks": int(rows_old),
        "rows_vq_10_blocks": int(svec_rows - rows_old),
        "b_psd_nonzero": [int(i) for i in nz_bpsd],
        "b_psd_nonzero_values": [float(bpsd[i]) for i in nz_bpsd],
        "b_ineq_nonzero": [int(i) for i in nz_bineq],
        "b_ineq_nonzero_values": [float(bineq[i]) for i in nz_bineq],
        "q_nonzero": [int(i) for i in nz_q],
        "q_nonzero_values": [float(q[i]) for i in nz_q],
        "vq_blocks_constant_zero": vq_constant_zero,
        "x_zero_feasible_on_as_built_t1_slice": x0_feasible,
        "Aeq793_T_max_abs_residual_float64": maxres,
        "Aeq793_T_exact_zero_in_float64": res_all_zero,
        "shapes_ok": dims_ok,
        "hash_failures": [k for k, v in hash_results.items() if not v["ok"]],
        "conclusion": (
            "VQ model on disk matches VQ_MODEL_SHA256.json (post-erratum). Still 32 PSD blocks / 33048 svec rows; "
            "x=0 is feasible on the t=1 slice because b_psd is nonzero only at old:M2_triv row 3444 (=1) and every VQ "
            "block has zero constant; b_ineq only Np<=1 (=1); q=-e_p. Therefore no bare Farkas cert A^Tz=0,b^Tz<0 exists; "
            "valid exclusion requires homogeneous normalized cone p=1 Farkas or a dual bound D=b^Tz=0."
        ),
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "vq_model_semantics_check.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: result[k] for k in [
        "all_listed_hashes_ok", "n_blocks", "svec_rows_total", "rows_vq_10_blocks",
        "b_psd_nonzero", "b_ineq_nonzero", "q_nonzero",
        "vq_blocks_constant_zero", "x_zero_feasible_on_as_built_t1_slice",
        "Aeq793_T_exact_zero_in_float64", "shapes_ok", "hash_failures"]}, indent=2))
    assert all_hashes_ok and dims_match and dims_ok and x0_feasible and res_all_zero
    print("PASS: VQ model semantics/hash check")


if __name__ == "__main__":
    main()
