#!/usr/bin/env python3
"""Independent reconstruction / hash / convention / candidate audit of the
V_Q-strengthened degree-4 SDP exported by Pod1 (qd-pod1 Round 2).

Writes outputs/independent_audit.json.  No floating-point optimisation here;
all checks are exact equality checks on sparse arrays, hashes, or direct
eigenvalue residuals at the saved SCS candidate.
"""
from __future__ import annotations
import hashlib
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[7]  # repo root (…/shannon)
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
P1R2 = CAMP / "runs/round2/pod1_quantum_upper_vq"
MODEL = P1R2 / "model"
P1R1 = CAMP / "runs/round1/pod1_quantum_upper"
P1OUT = P1R1 / "agents/qd-pod1/outputs"
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


EXPECTED = {
    # expected hashes copied from VQ_MODEL_INTERFACE.md section 4
    "VQ_full_Aeq749.npz": "c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e",
    "VQ_full_Aineq44.npz": "0c29dca8d392d0857e760a181505910f2d9de3dfd9fafb0cd6d4af4a17126791",
    "VQ_full_Apsd_colmajor.npz": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503",
    "VQ_full_Apsd_rowmajor.npz": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
    "VQ_full_bineq.npy": "f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8",
    "VQ_full_bpsd.npy": "d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0",
    "VQ_full_q.npy": "a696f2b15e07d3b4eb2cbe3d557eeafc85f93e037ec621e8be4d9ba6f0d5d6b5",
    "VQ_psd_dims.npy": "b316ca5abfa8e38b44a1f5f61528557389c300400f6f971220b7a8e5645a7909",
    "VQ_svec_col_row_perm.npy": "e7d0261e960263c7846a72ce8257530f61759fa9b3368002977cd52b02d24cdd",
    "VQ_blocks_rowmajor.npz": "b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315",
}


def main():
    rec = {}
    # ---------- 1. hashes ----------
    # The initial interface table (11:11) carried the pre-erratum hashes; at
    # 11:23 Pod1 re-exported the VQ rows with the corrected sign A=-R (message:
    # rows 19496:33048 were +R, enforcing K_V<=0, invalid).  Compare against
    # the machine-readable authoritative VQ_MODEL_SHA256.json, and separately
    # record the initial interface-table hashes for the erratum trail.
    sha_doc = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    authoritative = {k: v["sha256"] for k, v in sha_doc["files"].items()}
    hashes = {}
    for fn in sorted(set(EXPECTED) | set(authoritative)):
        pth = MODEL / fn
        if not pth.exists():
            hashes[fn] = {"sha256": None, "exists": False}
            continue
        actual = sha256(pth)
        hashes[fn] = {
            "sha256": actual,
            "exists": True,
            "matches_authoritative": (actual == authoritative.get(fn)),
            "matches_initial_interface_table": (actual == EXPECTED.get(fn)) if fn in EXPECTED else None,
        }
    rec["hashes"] = hashes
    rec["hash_notes"] = {
        "files_in_authoritative_doc": sorted(authoritative),
        "extra_files_checked_only_against_initial_table": sorted(set(EXPECTED) - set(authoritative)),
    }
    rec["all_hashes_match_authoritative"] = all(
        hashes[fn]["matches_authoritative"] for fn in authoritative if fn in hashes and hashes[fn].get("sha256") is not None
    )
    rec["erratum"] = {
        "sign_convention": sha_doc.get("sign_convention"),
        "exported_utc": sha_doc.get("exported_utc"),
        "initial_interface_table_expected_hashes": EXPECTED,
        "Apsd_rowmajor_hash_changed": hashes["VQ_full_Apsd_rowmajor.npz"]["matches_initial_interface_table"] is False,
        "Apsd_colmajor_hash_changed": hashes["VQ_full_Apsd_colmajor.npz"]["matches_initial_interface_table"] is False,
    }

    # ---------- 2. shapes / dims / b,c support ----------
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    Apsd_r = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Apsd_c = sp.load_npz(MODEL / "VQ_full_Apsd_colmajor.npz").tocsr()
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    dims = np.load(MODEL / "VQ_psd_dims.npy")
    perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    n = 4957
    rec["model"] = {
        "n_vars": n,
        "Aeq749": [Aeq.shape[0], Aeq.shape[1], int(Aeq.nnz)],
        "Aineq44": [Aineq.shape[0], Aineq.shape[1], int(Aineq.nnz)],
        "Apsd_rowmajor": [Apsd_r.shape[0], Apsd_r.shape[1], int(Apsd_r.nnz)],
        "Apsd_colmajor": [Apsd_c.shape[0], Apsd_c.shape[1], int(Apsd_c.nnz)],
        "psd_dims": [int(x) for x in dims],
        "total_psd_rows": int(sum(d * (d + 1) // 2 for d in dims)),
        "bineq_nonzero": [[int(i), float(v)] for i, v in enumerate(bineq) if v != 0],
        "bpsd_nonzero": [[int(i), float(v)] for i, v in enumerate(bpsd) if v != 0],
        "q_nonzero": [[int(i), float(v)] for i, v in enumerate(q) if v != 0],
        "labels_count": len(labels["labels"]),
    }
    rec["checks"] = {}
    rec["checks"]["bpsd_len_equals_total_rows"] = (bpsd.shape[0] == int(sum(d * (d + 1) // 2 for d in dims)))
    rec["checks"]["q_minus_e0"] = bool(q[0] == -1.0 and np.count_nonzero(q) == 1)

    # ---------- 3. explicit column-major permutation check ----------
    # independent construction: colmajor order is outer j, inner i<=j; rowmajor
    # order is outer i, inner j>=i.  For each block build the map.
    exp_perm = []
    off = 0
    for d in dims:
        d = int(d)
        for j in range(d):          # colmajor outer j
            for i in range(j + 1):
                # rowmajor upper-triangle position of (i,j)
                row_index = i * d - i * (i - 1) // 2 + (j - i)
                col_index = j * (j + 1) // 2 + i
                exp_perm.append(off + row_index)
        off += d * (d + 1) // 2
    exp_perm = np.array(exp_perm, dtype=np.int64)
    rec["checks"]["perm_equals_independent_upper_tri_map"] = bool(np.array_equal(perm.astype(np.int64), exp_perm))
    rec["checks"]["Apsd_col_equals_row_permuted"] = bool(
        (Apsd_c - Apsd_r[perm.astype(np.int64)]).nnz == 0
    )
    # max absolute difference of the two orderings
    diff = (Apsd_c - Apsd_r[perm.astype(np.int64)])
    rec["checks"]["max_abs_col_minus_rowperm"] = float(np.max(np.abs(diff.data))) if diff.nnz else 0.0

    # ---------- 4. independent rebuild from Round-1 primitives ----------
    Araw = sp.load_npz(PRIOR / "A.npz").tocsr()
    braw = np.load(PRIOR / "b.npy")
    qraw = np.load(PRIOR / "q.npy")
    meta = json.loads((PRIOR / "block_metadata.json").read_text())
    old_dims = [int(p["nreal"]) for p in meta["psd_meta"]]
    psd_end = int(sum(p["row_count"] for p in meta["psd_meta"]))
    neq = int(meta["n_zero_rows"])
    nineq = int(meta["n_nonneg_rows"])
    Vnpz = np.load(P1OUT / "vq_blocks.npz")
    vmeta = json.loads((P1OUT / "vq_blocks_meta.json").read_text())["blocks"]
    Vrows = [sp.csr_matrix(Vnpz[f"R{k}"].astype(np.float64)) for k in range(len(vmeta))]
    # CORRECTED sign: A_VQ = -R (R x = svec(K_V(x)), slack b-Ax = +R x = K_V(x))
    Vrows_neg = [-v for v in Vrows]
    Apsd_rebuilt = sp.vstack([Araw[:psd_end], *Vrows_neg], format="csr")
    Apsd_plussign = sp.vstack([Araw[:psd_end], *Vrows], format="csr")
    Aineq_rebuilt = Araw[psd_end + neq: psd_end + neq + nineq].tocsr()
    oldAineq = sp.load_npz(PRIOR / "A_ineq.npz").tocsr()
    # dense comparison on the 44 inequality rows
    max_ineq_diff = float(np.max(np.abs((Aineq_rebuilt - Aineq).toarray())))
    diff_corr = (Apsd_rebuilt - Apsd_r)
    diff_plus = (Apsd_plussign - Apsd_r)
    rec["rebuild_from_round1"] = {
        "old_dims": old_dims,
        "VQ_dims": [int(m["nreal"]) for m in vmeta],
        "Apsd_rebuilt_shape": list(Apsd_rebuilt.shape),
        "Apsd_rebuilt_nnz": int(Apsd_rebuilt.nnz),
        "corrected_sign_rule": "A_VQ = -R (R x = svec(K_V(x))); slack b-Ax = +K_V(x) >= 0",
        "max_abs_Apsd_corrected_minus_Pod1_current_rowmajor": (
            float(np.max(np.abs(diff_corr.data))) if diff_corr.nnz else 0.0
        ),
        "Apsd_corrected_minus_Pod1_current_nnz": int(diff_corr.nnz),
        "published_plus_sign_minus_Pod1_current_nnz": int(diff_plus.nnz),
        "max_abs_Aineq_rebuilt_minus_Pod1": max_ineq_diff,
        "max_abs_Aineq_rebuilt_minus_prior_export_Aineq": float(
            np.max(np.abs((Aineq_rebuilt - oldAineq).toarray()))
        ),
        "bineq_equals_raw_slice": bool(np.array_equal(bineq, braw[psd_end + neq: psd_end + neq + nineq])),
        "bpsd_old_part_equals_raw": bool(np.array_equal(bpsd[:psd_end], braw[:psd_end])),
        "bpsd_new_part_all_zero": bool(np.count_nonzero(bpsd[psd_end:]) == 0),
        "q_equals_raw_q": bool(np.array_equal(q, qraw)),
    }
    # Aeq749 vs Round-1 A_aug (746 rows): residual at candidate, not necessarily equal sets
    Aaug = sp.load_npz(P1OUT / "A_aug_rows.npz").tocsr()
    xcand = np.load(P1OUT / "scs_vq_x.npz")["x"]
    rec["eq_sets"] = {
        "Aaug746_shape": list(Aaug.shape),
        "Aeq749_shape": list(Aeq.shape),
        "Aaug746_at_candidate_max": float(np.max(np.abs(Aaug @ xcand))),
        "Aeq749_at_candidate_max": float(np.max(np.abs(Aeq @ xcand))),
    }

    # ---------- 5. candidate residual + independent PSD min eigenvalue ----------
    rec["candidate"] = {
        "path": str((P1OUT / "scs_vq_x.npz").relative_to(ROOT)),
        "x0": float(xcand[0]),
        "objective_qx": float(q @ xcand),
        "x_l2": float(np.linalg.norm(xcand)),
        "Aeq749_inf": float(np.max(np.abs(Aeq @ xcand))),
        "Aeq793_inf": float(np.max(np.abs(sp.load_npz(MODEL / "VQ_full_Aeq793_all.npz").tocsr() @ xcand))),
        "Aineq44_violation": float(np.max(Aineq @ xcand - bineq)),
        "min_psd_eig": None,
        "min_psd_block": None,
        "block_min_eigs": {},
    }
    off = 0
    mine = 1e9
    mink = None
    for k, d in enumerate(dims):
        d = int(d)
        cnt = d * (d + 1) // 2
        s = bpsd[off:off + cnt] - Apsd_c[off:off + cnt] @ xcand
        # reconstruct symmetric matrix from COLUMN-major sqrt2 svec
        M = np.zeros((d, d), dtype=np.float64)
        pos = 0
        for j in range(d):
            for i in range(j + 1):
                val = s[pos]
                if i == j:
                    M[i, i] = val
                else:
                    v = val / np.sqrt(2.0)
                    M[i, j] = v
                    M[j, i] = v
                pos += 1
        ev = float(np.linalg.eigvalsh(M)[0])
        rec["candidate"]["block_min_eigs"][labels["labels"][k]] = ev
        if ev < mine:
            mine, mink = ev, labels["labels"][k]
        off += cnt
    rec["candidate"]["min_psd_eig"] = mine
    rec["candidate"]["min_psd_block"] = mink
    rec["candidate"]["total_psd_rows"] = off

    # ---------- 6. reference Pod1 reported values (round1 lead probe JSON) ----------
    probe = json.loads((P1OUT / "scs_vq_probe.json").read_text())
    rec["pod1_round1_report"] = {
        "status": probe.get("status"),
        "p": probe.get("p"),
        "pobj": probe.get("pobj"),
        "dobj": probe.get("dobj"),
        "iters": probe.get("iters"),
        "elapsed_s": probe.get("elapsed_s"),
        "aug_eq_max": probe.get("aug_eq_max"),
        "ineq_viol": probe.get("ineq_viol"),
        "min_psd_eig": probe.get("min_psd_eig"),
        "min_psd_block": min(probe.get("block_min_eigs", {}), key=probe.get("block_min_eigs", {}).get) if probe.get("block_min_eigs") else None,
    }
    (OUT / "independent_audit.json").write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "all_hashes_match_authoritative": rec["all_hashes_match_authoritative"],
        "perm_ok": rec["checks"]["perm_equals_independent_upper_tri_map"],
        "col_equals_rowperm": rec["checks"]["Apsd_col_equals_row_permuted"],
        "rebuild_corrected_nnz_diff": rec["rebuild_from_round1"]["Apsd_corrected_minus_Pod1_current_nnz"],
        "max_ineq_diff": max_ineq_diff,
        "candidate": {k: rec["candidate"][k] for k in ["x0", "Aeq749_inf", "Aineq44_violation", "min_psd_eig", "min_psd_block"]},
        "pod1_report": rec["pod1_round1_report"],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
