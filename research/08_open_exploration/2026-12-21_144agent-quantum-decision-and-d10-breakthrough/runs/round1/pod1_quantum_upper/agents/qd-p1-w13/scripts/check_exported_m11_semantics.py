#!/usr/bin/env python3
"""Read-only semantic check of the prior Round-2 w06 full-K m=11 SDP export.

Verifies (from the saved arrays, no solver) that:
  * all equality RHS b_eq are exactly 0;
  * all inequality RHS b_ineq are >= 0, with exactly one positive entry
    (the label 'Np<=1', value 1);
  * among the PSD triangle rows, the constant vector b is nonzero on exactly
    ONE block: old:M2_triv, where it has a single 1 in the first svec
    coordinate ((0,0) entry) and 0 elsewhere; hence the constant moment
    matrix is diag(1,0,...,0) >= 0 and all other constant PSD blocks are 0;
  * the objective q has a single nonzero entry q[0] = -1 (max p = e_0);
  * therefore x = 0 (all moment variables zero, p = 0) is feasible for the
    as-built inhomogeneous t=1 slice.
Also records that the only inhomogeneous constants are exactly those two
'1' entries, so the homogeneous cone formulation replaces exactly those two
constants by t = tau(1).

Reads prior campaign round2 w06 export READ-ONLY; writes only
outputs/exported_m11_semantics_check.json in this agent directory.
Run with pinned python -B -W error, CUDA_VISIBLE_DEVICES="".
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]  # .../agents/qd-p1-w13
OUT = HERE / "outputs"
REPO = Path(__file__).resolve().parents[9]  # repo root
EXP = (REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
       / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    meta = json.loads((EXP / "block_metadata.json").read_text())
    q = np.load(EXP / "q.npy")
    b = np.load(EXP / "b.npy")
    A = sp.load_npz(EXP / "A.npz").tocsc()
    Aeq = sp.load_npz(EXP / "A_eq.npz").tocsr()
    Aineq = sp.load_npz(EXP / "A_ineq.npz").tocsr()
    beq = np.load(EXP / "b_eq.npy")
    bineq = np.load(EXP / "b_ineq.npy")

    nz_q = np.flatnonzero(q)
    nz_beq = np.flatnonzero(beq)
    pos_bineq = np.flatnonzero(bineq > 0)
    neg_bineq = np.flatnonzero(bineq < 0)
    ineq_one_labels = [meta["ineq_labels"][i] for i in pos_bineq]

    # PSD rows: rows 0..psd_end; per-block constant vector from b.
    psd_nonzero_blocks = []
    for pm in meta["psd_meta"]:
        st, cnt = int(pm["row_start"]), int(pm["row_count"])
        vec = b[st:st + cnt]
        nz = np.flatnonzero(vec)
        if len(nz):
            psd_nonzero_blocks.append({
                "label": pm["label"],
                "nreal": int(pm["nreal"]),
                "row_count": cnt,
                "nonzero_count": int(len(nz)),
                "first_nz_indices": [int(v) for v in nz[:5]],
                "first_nz_values": [float(vec[v]) for v in nz[:5]],
                "all_nonzero_are_one": bool(np.all(vec[nz] == 1.0)),
            })

    # Confirm the ONLY nonzero PSD constant vector is old:M2_triv with 1 at row 0.
    only_m2 = (len(psd_nonzero_blocks) == 1
               and psd_nonzero_blocks[0]["label"] == "old:M2_triv"
               and psd_nonzero_blocks[0]["nonzero_count"] == 1
               and psd_nonzero_blocks[0]["first_nz_indices"] == [0]
               and psd_nonzero_blocks[0]["all_nonzero_are_one"])

    # Check x=0 feasibility directly in the stored data:
    #   A*0 + s = b with s = b.
    # zero-cone rows: s_eq = beq must vanish (verified);
    # nonneg rows: s_ineq = bineq >= 0 (verified);
    # PSD rows: s_k = svec(const) = the constant vectors (only M2_triv = diag(1,0,..)).
    x0_feasible = bool(len(nz_beq) == 0 and len(neg_bineq) == 0 and only_m2)

    # Objective: q=-e_p, p variable index 0 (variable_ordering says old_degree3
    # starts at 0 and idx_p=0; confirm via q).
    q_is_minus_ep = bool(len(nz_q) == 1 and int(nz_q[0]) == 0 and q[nz_q[0]] == -1.0)

    # Shape / row-split consistency.
    psd_end = int(meta["psd_end_row"])
    neq = int(meta["n_zero_rows"])
    nineq = int(meta["n_nonneg_rows"])
    shape_ok = bool(A.shape == (psd_end + neq + nineq, 4957)
                    and Aeq.shape == (neq, 4957) and Aineq.shape == (nineq, 4957)
                    and b.shape == (psd_end + neq + nineq,)
                    and psd_end == 19496 and neq == 53 and nineq == 44)

    # Are all entries of A rational floats? We only report counts of exact zeros
    # vs nonzeros; the exact rational certificate is a separate task.
    stored_nnz = int(A.nnz)
    true_nnz = int(np.count_nonzero(A.data))

    result = {
        "agent": "qd-p1-w13",
        "source_dir": str(EXP),
        "source_sha256_SHA256_json": sha256(EXP / "SHA256.json"),
        "dimensions": {"A": list(A.shape), "q": int(q.size),
                       "psd_end": psd_end, "neq": neq, "nineq": nineq},
        "shape_ok": shape_ok,
        "q_nonzero": [{"index": int(i), "value": float(q[i])} for i in nz_q],
        "q_is_minus_e_p": q_is_minus_ep,
        "b_eq_nonzero_count": int(len(nz_beq)),
        "b_ineq_min": float(bineq.min()), "b_ineq_max": float(bineq.max()),
        "b_ineq_positive_count": int(len(pos_bineq)),
        "b_ineq_positive_labels": ineq_one_labels,
        "b_ineq_negative_count": int(len(neg_bineq)),
        "psd_constant_nonzero_blocks": psd_nonzero_blocks,
        "only_constant_PSD_block_is_M2_triv_diag1": bool(only_m2),
        "x_zero_feasible_on_as_built_t1_slice": x0_feasible,
        "homogenization_constants": {
            "claim": "the only inhomogeneous constants in the as-built t=1 system are the two arithmetic 1's: (i) old:M2_triv svec coordinate 0 (top-left matrix entry), (ii) inequality label 'Np<=1' RHS. Replacing both by t makes every constraint homogeneous in (t,x).",
            "count": (int(len(pos_bineq)) + len(psd_nonzero_blocks)),
            "verified": bool(len(pos_bineq) == 1 and ineq_one_labels == ["Np<=1"] and only_m2),
        },
        "stored_nnz": stored_nnz,
        "true_nnz": true_nnz,
        "explicit_zero_storage": stored_nnz - true_nnz,
        "conclusion": ("x=0 is feasible for the as-built t=1 slice; no Farkas certificate with A^T z=0 and b^T z<0 can exist for that un-normalized system. A valid exclusion needs either (i) a dual-feasible z with A^T z=e_p and D=b^T z=0 (equivalently <=0 since x=0 feasible forces D>=0), or (ii) a Farkas certificate for the normalized homogeneous cone C intersected with {p=1}."),
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "exported_m11_semantics_check.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: result[k] for k in [
        "shape_ok", "q_is_minus_e_p", "b_eq_nonzero_count",
        "b_ineq_positive_count", "b_ineq_positive_labels",
        "only_constant_PSD_block_is_M2_triv_diag1",
        "x_zero_feasible_on_as_built_t1_slice",
        "explicit_zero_storage"]}, indent=2))
    assert shape_ok and q_is_minus_ep and x0_feasible
    print("PASS: semantics check of exported m=11 SDP")


if __name__ == "__main__":
    main()
