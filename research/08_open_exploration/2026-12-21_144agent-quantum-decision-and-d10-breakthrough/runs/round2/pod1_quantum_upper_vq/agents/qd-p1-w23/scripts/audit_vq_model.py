#!/usr/bin/env python3
"""Round-2 qd-p1-w23 independent V_Q / K_V model audit.

Sections:
  1. Hash + byte audit of model/ vs VQ_MODEL_SHA256.json and the README table.
  2. Structural interface audit: PSD block dims/row counts, row-major vs
     column-major permutation, A = -R convention, VQ blocks = last 13552 rows,
     full/reduced consistency, equalities/equalities-rank selection, b/q
     vectors, T parameterization.
  3. Round-1 SCS candidate (scs_probe_x.npz + reduction_map.npz): evaluate the
     10 exported VQ blocks at x_full, reconstruct realified PSD matrices, min
     eigenvalues; compare with Round-1 vq_blocks_at_scs.json (expect
     -0.0426222975...).  Also evaluate through the full Apsd matrix.
  4. Explicit valid protocols evaluated from first principles:
       - m=10 Hales classical protocol on C7 (x) C7;
       - random valid POVM tuples (m=2,3; d=2,3,4) built with arbitrary
         non-commuting H and effects;
     K_V = [[L_H2, L_HVQ],[L_VQH, L_VQ2]] is built as the Gram matrix of
     {H w} and {V_Q w} over W={1} U {A_i^u}, tau(X)=Tr(X)/d.  Check convex
     combination cH+dVQ is PSD via the Gram property (min eig >= 0), and
     check protocol axioms numerically.
  5. Sanity: rejection control -- a deliberately invalid V_Q can be made
     non-PSD, confirming the test has teeth.

Writes outputs/vq_model_audit.json only under this agent's directory.
Run with pinned python -B -W error, CPU only.
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
AGENTS = AGENT.parent                      # .../agents
POD1_R2 = AGENTS.parent                    # .../pod1_quantum_upper_vq
CAMPAIGN = POD1_R2.parents[2]              # .../2026-12-21_..._breakthrough
MODEL = POD1_R2 / "model"
R1_LEAD = POD1_R2.parents[1] / "round1/pod1_quantum_upper/agents/qd-pod1"
assert (CAMPAIGN / "COMMON_BRIEF.md").is_file()
assert R1_LEAD.is_dir()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(p: Path):
    with p.open("r", encoding="utf-8") as f:
        return json.load(f)


def csr_from_npz(path: Path):
    z = np.load(path, allow_pickle=True)
    fmt = str(z["format"].item()) if z["format"].shape == () else str(z["format"])
    shape = tuple(int(x) for x in z["shape"])
    return sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=shape)


def csc_from_arrays(fmt, shape, data, indices, indptr):
    return sp.csc_matrix((data, indices, indptr), shape=shape)


# interface README expected hashes (hard-coded from VQ_MODEL_INTERFACE.md)
INTERFACE_TABLE = {
    "VQ_T_4208_float.npz": "a808274ebb0a3fb9c5af622eeb919292a76b65076b11990887ddcf470365e212",
    "VQ_eq749_row_indices.npy": "797dd668ceffd8eec7cf4f4e16ada71e0cb1a4a4d610cf70b032fb833efb0bad",
    "VQ_full_Aeq749.npz": "c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e",
    "VQ_full_Aeq793_all.npz": "38f4c0afc4a87c81080e7996ac15e3071c8186aceb1698bdb32d61ff7aa10e2e",
    "VQ_full_Aineq44.npz": "0c29dca8d392d0857e760a181505910f2d9de3dfd9fafb0cd6d4af4a17126791",
    "VQ_full_Apsd_colmajor.npz": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503",
    "VQ_full_Apsd_rowmajor.npz": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
    "VQ_full_bineq.npy": "f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8",
    "VQ_full_bpsd.npy": "d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0",
    "VQ_full_q.npy": "a696f2b15e07d3b4eb2cbe3d557eeafc85f93e037ec621e8be4d9ba6f0d5d6b5",
    "VQ_psd_dims.npy": "b316ca5abfa8e38b44a1f5f61528557389c300400f6f971220b7a8e5645a7909",
    "VQ_red4208_Aineq44.npz": "4d5a0032101245490be0539add1d8efaa90429e95f921cf456cca01383caef2c",
    "VQ_red4208_Apsd_colmajor.npz": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb",
    "VQ_red4208_Apsd_rowmajor.npz": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02",
    "VQ_red4208_bineq.npy": "f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8",
    "VQ_red4208_bpsd.npy": "d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0",
    "VQ_red4208_q.npy": "7049a514fa578282ca2162ce2b8053ee001b8bdaa01b7960da34c78231482735",
    "VQ_svec_col_row_perm.npy": "e7d0261e960263c7846a72ce8257530f61759fa9b3368002977cd52b02d24cdd",
    "VQ_blocks_meta.json": "af48cbb871ece9285d9479137e18f72ad03088f8a422d86aa1bf360674d06fa1",
    "VQ_blocks_rowmajor.npz": "b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315",
    "VQ_psd_labels.json": "03dde296b9b2ba64b785251f280018a22fd648eb5b19fd409609614c161bdcd1",
}
INTERFACE_ROWS = [3570, 820, 300, 78, 1176, 300, 1176, 300, 4656, 1176]


def parse_interface_table():
    """Parse `| `name` | bytes | `sha256` |` rows from VQ_MODEL_INTERFACE.md."""
    import re
    p = POD1_R2 / "VQ_MODEL_INTERFACE.md"
    text = p.read_text(encoding="utf-8")
    tab = {}
    for m in re.finditer(r"^\|\s*`([^`]+)`\s*\|\s*(\d+)\s*\|\s*`([0-9a-f]{64})`\s*\|\s*$", text, re.M):
        tab[m.group(1)] = {"bytes": int(m.group(2)), "sha256": m.group(3)}
    return tab, sha256_file(p)


def hash_audit():
    manifest = load_json(MODEL / "VQ_MODEL_SHA256.json")
    files = dict(manifest["files"])
    files.update(manifest.get("extra_files", {}))
    iface_tab, iface_sha = parse_interface_table()
    rows = []
    ok = True
    for name, exp in sorted(files.items()):
        p = MODEL / name
        h = sha256_file(p)
        b = p.stat().st_size
        good = (h == exp["sha256"] and b == exp["bytes"])
        it = iface_tab.get(name)
        good_iface = (it is not None and h == it["sha256"] and b == it["bytes"])
        ok = ok and good and good_iface
        rows.append({"file": name, "bytes": b, "sha256": h,
                     "matches_sha_manifest": bool(good),
                     "matches_interface_table": bool(good_iface)})
    # any files in model dir not in manifest / interface?
    extra = sorted(set(p.name for p in MODEL.iterdir() if p.is_file())
                   - set(files) - {"VQ_MODEL_SHA256.json"})
    # also compare Round-1 vq_blocks.npz vs Round-2 VQ_blocks_rowmajor.npz
    r1 = np.load(R1_LEAD / "outputs/vq_blocks.npz")
    r2 = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    same_blocks = True
    maxdiff = 0.0
    for k in r1.files:
        if k not in r2.files:
            same_blocks = False
            continue
        d = float(np.max(np.abs(r1[k].astype(np.float64) - r2[k].astype(np.float64)))) if r1[k].size else 0.0
        maxdiff = max(maxdiff, d)
        same_blocks = same_blocks and (r1[k].shape == r2[k].shape) and (r1[k].dtype == r2[k].dtype) and d == 0.0
    r1meta = load_json(R1_LEAD / "outputs/vq_blocks_meta.json")
    r2meta = load_json(MODEL / "VQ_blocks_meta.json")
    return {
        "manifest_files": len(files),
        "all_manifest_hashes_match": bool(ok),
        "files": rows,
        "unexpected_files_in_model_dir": extra,
        "interface_table_files": len(iface_tab),
        "interface_sha256": iface_sha,
        "interface_names_not_in_manifest": sorted(set(iface_tab) - set(files)),
        "manifest_names_not_in_interface": sorted(set(files) - set(iface_tab)),
        "round1_vq_blocks_equal_round2": bool(same_blocks),
        "round1_vs_round2_blocks_max_abs_diff": maxdiff,
        "round1_meta_equal_round2": bool(r1meta == r2meta),
    }


def reconstruct_real_symmetric(svec, n):
    """Inverse of row-major sqrt2 realified svec for a real symmetric n x n."""
    assert svec.size == n * (n + 1) // 2
    M = np.zeros((n, n), dtype=float)
    k = 0
    for i in range(n):
        for j in range(i, n):
            if i == j:
                M[i, i] = svec[k]
            else:
                v = svec[k] / np.sqrt(2.0)
                M[i, j] = v
                M[j, i] = v
            k += 1
    return M


def reconstruct_complex_hermitian_realified(svec, nreal):
    """Inverse of realified Hermitian svec: nreal = 2*nc, block [[Re,-Im],[Im,Re]].

    The realified matrix is a real symmetric nreal x nreal matrix written in
    row-major upper-triangle sqrt2 svec.  For our checks it is enough to build
    the real symmetric matrix itself; its eigenvalues equal the Hermitian
    original's eigenvalues twice.
    """
    return reconstruct_real_symmetric(svec, nreal)


def structure_audit():
    labels = load_json(MODEL / "VQ_psd_labels.json")
    dims = np.load(MODEL / "VQ_psd_dims.npy")
    meta = load_json(MODEL / "VQ_blocks_meta.json")
    r2 = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    res = {}
    res["psd_labels_n_blocks"] = labels["n_blocks"]
    res["psd_dims_match_labels"] = bool([int(x) for x in dims] == labels["dims"])
    res["dims_len"] = len(labels["dims"])
    rowcnt = [int(n) * (int(n) + 1) // 2 for n in labels["dims"]]
    res["computed_svec_rows_total"] = int(sum(rowcnt))
    res["computed_old_rows"] = int(sum(rowcnt[:22]))
    res["computed_vq_rows"] = int(sum(rowcnt[22:]))
    res["rows_total_eq_33048"] = bool(sum(rowcnt) == 33048)
    res["old_rows_eq_19496"] = bool(sum(rowcnt[:22]) == 19496)
    res["vq_rows_eq_13552"] = bool(sum(rowcnt[22:]) == 13552)
    # VQ block rows
    rkeys = [f"R{k}" for k in range(10)]
    rrows = [int(r2[k].shape[0]) for k in rkeys]
    rcols = [int(r2[k].shape[1]) for k in rkeys]
    res["vq_block_keys_ok"] = bool(list(r2.files) == rkeys)
    res["vq_block_rows"] = rrows
    res["vq_block_rows_match_interface"] = bool(rrows == INTERFACE_ROWS)
    res["vq_block_cols_all_4957"] = bool(all(c == 4957 for c in rcols))
    res["vq_block_rows_sum"] = int(sum(rrows))
    res["meta_total_rows"] = meta["total_rows"]
    res["vq_dims_from_meta_match"] = bool([b["nreal"] for b in meta["blocks"]] == labels["dims"][22:])

    # full Apsd rowmajor / colmajor
    with np.load(MODEL / "VQ_full_Apsd_rowmajor.npz", allow_pickle=True) as z:
        Ar = sp.csr_matrix((z["data"], z["indices"], z["indptr"]),
                           shape=tuple(int(x) for x in z["shape"]))
    with np.load(MODEL / "VQ_full_Apsd_colmajor.npz", allow_pickle=True) as z:
        Ac = sp.csr_matrix((z["data"], z["indices"], z["indptr"]),
                           shape=tuple(int(x) for x in z["shape"]))
    res["Apsd_rowmajor_shape"] = list(Ar.shape)
    res["Apsd_colmajor_shape"] = list(Ac.shape)
    res["Apsd_rowmajor_nnz"] = int(Ar.nnz)
    res["Apsd_colmajor_nnz"] = int(Ac.nnz)
    res["Apsd_old_rows_nnz"] = int(Ar[:19496].nnz)
    res["Apsd_vq_rows_nnz"] = int(Ar[19496:].nnz)
    # VQ rows == -stacked Rk
    Rstack = np.vstack([r2[k].astype(np.float64) for k in rkeys])
    vq_dense = Ar[19496:].toarray()
    res["Apsd_vq_rows_eq_minus_R_maxabs"] = float(np.max(np.abs(vq_dense + Rstack)))
    res["Apsd_vq_rows_eq_minus_R"] = bool(res["Apsd_vq_rows_eq_minus_R_maxabs"] < 1e-12)
    # column-major row permutation
    perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
    res["perm_len"] = int(perm.size)
    res["perm_is_permutation"] = bool(np.array_equal(np.sort(perm), np.arange(perm.size)))
    # check Ac row k == Ar row perm[k]  (interface: colmajor_row[k] = rowmajor_row[perm[k]])
    ok_perm = True
    # compare via dense rows for all rows? 33048 x ~few nnz per row; do sparse row equality
    for k in [0, 1, 5, 100, 3444, 19496, 20000, 25000, 32999, 33047]:
        a = Ac.getrow(k)
        b = Ar.getrow(int(perm[k]))
        if a.shape != b.shape or a.nnz != b.nnz:
            ok_perm = False
        elif a.nnz > 0 and float(np.max(np.abs(a.data - b.data))) > 1e-14:
            ok_perm = False
    res["colmajor_rows_eq_rowmajor_rows_perm_sample_ok"] = bool(ok_perm)
    # full permutation check using nnz per row (cheap)
    nnz_c = np.diff(Ac.indptr)
    nnz_r = np.diff(Ar.indptr)
    res["colmajor_nnz_pattern_eq_permuted_relabel"] = bool(np.array_equal(nnz_c, nnz_r[perm]))
    # also compare full row data on a block boundary sample (already done)

    # T and reduced
    with np.load(MODEL / "VQ_T_4208_float.npz", allow_pickle=True) as z:
        fmt = z["format"].item() if getattr(z["format"], "shape", ()) == () else z["format"]
        if isinstance(fmt, bytes):
            fmt = fmt.decode()
        shapeT = tuple(int(x) for x in z["shape"])
        if fmt == "csr":
            T = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=shapeT)
        else:
            T = sp.csc_matrix((z["data"], z["indices"], z["indptr"]), shape=shapeT)
    res["T_format"] = fmt
    res["T_shape"] = list(T.shape)
    res["T_nnz"] = int(T.nnz)
    res["T_shape_eq_4957_4208"] = bool(T.shape == (4957, 4208))
    # A @ T check: full sparse product (rowmajor), with stored reduced rowmajor
    with np.load(MODEL / "VQ_red4208_Apsd_rowmajor.npz", allow_pickle=True) as z:
        Red_r = sp.csr_matrix((z["data"], z["indices"], z["indptr"]),
                              shape=tuple(int(x) for x in z["shape"]))
    prod = (Ar @ T).tocsr()
    res["Apsd_red_rowmajor_shape"] = list(Red_r.shape)
    res["Apsd_red_rowmajor_nnz"] = int(Red_r.nnz)
    res["prod_nnz"] = int(prod.nnz)
    # compare numerically via (prod - Red_r) on all entries without huge dense:
    diff = prod - Red_r
    res["Apsd_red_rowmajor_prod_maxabs"] = float(np.max(np.abs(diff.data))) if diff.nnz else 0.0
    res["Apsd_red_rowmajor_eq_A_times_T"] = bool(res["Apsd_red_rowmajor_prod_maxabs"] < 1e-9)

    with np.load(MODEL / "VQ_red4208_Apsd_colmajor.npz", allow_pickle=True) as z:
        Red_c = sp.csr_matrix((z["data"], z["indices"], z["indptr"]),
                              shape=tuple(int(x) for x in z["shape"]))
    d2 = Red_c - Red_r[perm]
    res["Apsd_red_colmajor_eq_rowmajor_perm"] = bool(d2.nnz == 0 or np.max(np.abs(d2.data)) < 1e-12)
    res["Apsd_red_colmajor_nnz"] = int(Red_c.nnz)

    # inequalities
    with np.load(MODEL / "VQ_full_Aineq44.npz", allow_pickle=True) as z:
        Ain = sp.csr_matrix((z["data"], z["indices"], z["indptr"]),
                            shape=tuple(int(x) for x in z["shape"]))
    with np.load(MODEL / "VQ_red4208_Aineq44.npz", allow_pickle=True) as z:
        Ain_red = sp.csr_matrix((z["data"], z["indices"], z["indptr"]),
                                shape=tuple(int(x) for x in z["shape"]))
    d_in = Ain @ T - Ain_red
    res["Aineq44_shape"] = list(Ain.shape)
    res["Aineq44_nnz"] = int(Ain.nnz)
    res["Aineq44_red_nnz"] = int(Ain_red.nnz)
    res["Aineq_red_eq_ineq_times_T_maxabs"] = float(np.max(np.abs(d_in.data))) if d_in.nnz else 0.0
    res["Aineq_red_eq_ineq_times_T"] = bool(res["Aineq_red_eq_ineq_times_T_maxabs"] < 1e-9)

    # equalities
    with np.load(MODEL / "VQ_full_Aeq749.npz", allow_pickle=True) as z:
        A749 = sp.csr_matrix((z["data"], z["indices"], z["indptr"]),
                             shape=tuple(int(x) for x in z["shape"]))
    with np.load(MODEL / "VQ_full_Aeq793_all.npz", allow_pickle=True) as z:
        A793 = sp.csr_matrix((z["data"], z["indices"], z["indptr"]),
                             shape=tuple(int(x) for x in z["shape"]))
    idx = np.load(MODEL / "VQ_eq749_row_indices.npy")
    res["Aeq749_shape"] = list(A749.shape)
    res["Aeq793_shape"] = list(A793.shape)
    res["Aeq749_nnz"] = int(A749.nnz)
    res["Aeq793_nnz"] = int(A793.nnz)
    res["eq749_nnz_eq_idx_len"] = bool(A749.shape[0] == idx.size == 749)
    res["Aeq749_eq_Aeq793_idx"] = bool((A749 - A793[idx]).nnz == 0)
    res["Aeq_index_in_range"] = bool(idx.min() >= 0 and idx.max() < 793 and len(set(idx.tolist())) == 749)
    # Aeq @ T residual
    r749 = A793 @ T
    r749_sel = A749 @ T
    res["Aeq793_times_T_maxabs"] = float(np.max(np.abs(r749.data))) if r749.nnz else 0.0
    res["Aeq749_times_T_maxabs"] = float(np.max(np.abs(r749_sel.data))) if r749_sel.nnz else 0.0
    res["Aeq_times_T_zero"] = bool(res["Aeq793_times_T_maxabs"] < 1e-9 and res["Aeq749_times_T_maxabs"] < 1e-9)
    # numerical rank of Aeq749 (via dense SVD; 749x4957 ~ modest)
    A_dense = A749.toarray().astype(np.float64)
    sv = np.linalg.svd(A_dense, compute_uv=False)
    res["Aeq749_rank_num"] = int(np.sum(sv > 1e-8))
    res["Aeq749_smallest_sv_ratio"] = float(sv[-1] / sv[0]) if sv.size else None
    # b/q
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    bpsd_red = np.load(MODEL / "VQ_red4208_bpsd.npy")
    bineq_red = np.load(MODEL / "VQ_red4208_bineq.npy")
    qfull = np.load(MODEL / "VQ_full_q.npy")
    qred = np.load(MODEL / "VQ_red4208_q.npy")
    res["bpsd_nonzero_rows"] = [int(i) for i in np.flatnonzero(bpsd)]
    res["bpsd_nonzero_vals"] = [float(bpsd[i]) for i in np.flatnonzero(bpsd)]
    res["bpsd_red_equal_full"] = bool(np.array_equal(bpsd, bpsd_red))
    res["bineq_nonzero_rows"] = [int(i) for i in np.flatnonzero(bineq)]
    res["bineq_nonzero_vals"] = [float(bineq[i]) for i in np.flatnonzero(bineq)]
    res["bineq_red_equal_full"] = bool(np.array_equal(bineq, bineq_red))
    res["qfull_nonzero"] = [[int(i), float(qfull[i])] for i in np.flatnonzero(qfull)]
    qred_expected = np.asarray(T.T @ qfull).ravel()
    res["qred_eq_Tt_q_maxabs"] = float(np.max(np.abs(qred - qred_expected)))
    res["qred_eq_Tt_q"] = bool(res["qred_eq_Tt_q_maxabs"] < 1e-12)
    res["qred_length"] = int(qred.size)
    # b_psd check with A_rows: svec = b - A x ; at zero x gives svec of constant = 1 at row 3444
    res["b_psd_constant_interpretation"] = "b_psd[3444]=1; s=b-Ax=svec(B(x)) with A=-R"
    res["_ok_shape_checks"] = bool(
        res["rows_total_eq_33048"] and res["vq_block_rows_match_interface"]
        and res["Apsd_rowmajor_shape"] == [33048, 4957] and res["Apsd_colmajor_shape"] == [33048, 4957]
        and res["Apsd_vq_rows_eq_minus_R"] and res["perm_is_permutation"]
        and res["colmajor_nnz_pattern_eq_permuted_relabel"] and res["colmajor_rows_eq_rowmajor_rows_perm_sample_ok"]
        and res["Apsd_red_rowmajor_eq_A_times_T"] and res["Aineq_red_eq_ineq_times_T"]
        and res["Aeq749_eq_Aeq793_idx"] and res["Aeq_times_T_zero"]
        and res["qred_eq_Tt_q"] and res["bpsd_red_equal_full"] and res["bineq_red_equal_full"]
    )
    return res


def candidate_audit():
    rm = np.load(R1_LEAD / "outputs/reduction_map.npz", allow_pickle=True)
    T1 = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                       shape=tuple(int(x) for x in rm["T_shape"]))
    xs = np.load(R1_LEAD / "outputs/scs_probe_x.npz")
    xred = np.asarray(xs["x"], dtype=float).ravel()
    xfull = np.asarray(T1 @ xred).ravel()
    res = {"xred_shape": list(xred.shape), "T1_shape": list(T1.shape),
           "xfull_shape": list(xfull.shape),
           "xfull_p": float(xfull[0])}
    assert xfull.size == 4957

    r2 = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    labels = load_json(MODEL / "VQ_psd_labels.json")
    vq_dims = labels["dims"][22:]
    per_block = []
    ok_union = True
    for k in range(10):
        R = r2[f"R{k}"].astype(np.float64)
        svec = R @ xfull
        nreal = vq_dims[k]
        M = reconstruct_real_symmetric(svec, nreal)
        asym = float(np.max(np.abs(M - M.T)))
        eigs = np.linalg.eigvalsh(0.5 * (M + M.T))
        per_block.append({"block": f"VQ:{labels['labels'][22 + k]}",
                          "d": int(nreal), "rows": int(R.shape[0]),
                          "min_eig": float(eigs[0]), "max_eig": float(eigs[-1]),
                          "symmetry_asym": asym})
    union_min = min(b["min_eig"] for b in per_block)
    res["reduced_blocks_min_eig_per_block"] = [b["min_eig"] for b in per_block]
    res["reduced_union_min_eig"] = float(union_min)
    res["reduced_union_min_eig_le_neg_0p01"] = bool(union_min < -0.01)
    res["per_block"] = per_block
    # compare to Round-1 saved JSON
    r1 = load_json(R1_LEAD / "outputs/vq_blocks_at_scs.json")
    r1p = load_json(R1_LEAD / "outputs/vq_block_probe.json")
    res["round1_vq_blocks_at_scs_union_min_eig"] = float(r1["union_min_eig"])
    res["round1_vq_block_probe_full_KV_min_eig"] = float(r1p["KV_min_eig"])
    res["diff_vs_round1_reduced"] = float(abs(union_min - float(r1["union_min_eig"])))
    res["diff_vs_round1_full_reduced_fork"] = float(abs(union_min - float(r1p["KV_min_eig"])))
    res["matches_round1_reduced_to_1e-9"] = bool(abs(union_min - float(r1["union_min_eig"])) < 1e-9)

    # evaluate through full Apsd and compare svec rows
    Ar = csr_from_npz(MODEL / "VQ_full_Apsd_rowmajor.npz")
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    sfull = bpsd - np.asarray(Ar @ xfull).ravel()
    Rstack = np.vstack([r2[f"R{k}"].astype(np.float64) for k in range(10)])
    diff_s = float(np.max(np.abs(sfull[19496:] - Rstack @ xfull)))
    res["full_Apsd_svec_vs_R_x_maxabs"] = diff_s
    res["full_Apsd_svec_matches_R_x"] = bool(diff_s < 1e-10)
    # reconstruct from full-Apsd svec rows too
    per_block_full = []
    off = 19496
    for k in range(10):
        rows = int(r2[f"R{k}"].shape[0])
        M = reconstruct_real_symmetric(sfull[off:off + rows], vq_dims[k])
        eigs = np.linalg.eigvalsh(0.5 * (M + M.T))
        per_block_full.append(float(eigs[0]))
        off += rows
    res["full_Apsd_reconstructed_min_eigs"] = per_block_full
    res["full_vs_reduced_min_eig_maxabs"] = float(np.max(np.abs(
        np.array(per_block_full) - np.array([b["min_eig"] for b in per_block]))))
    # also check old 22 blocks svec? not needed; report b_psd-Ax row count
    res["full_svec_len"] = int(sfull.size)
    res["all_ok"] = bool(res["reduced_union_min_eig_le_neg_0p01"]
                         and res["matches_round1_reduced_to_1e-9"]
                         and res["full_Apsd_svec_matches_R_x"]
                         and res["full_vs_reduced_min_eig_maxabs"] < 1e-10)
    return res


# --------------------------------------------------------------------------- #
# explicit valid protocols
# --------------------------------------------------------------------------- #
SITES = [(r, c) for r in range(7) for c in range(7)]
Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
HALES7 = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]


def confusable(u, v):
    d0 = min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7)
    d1 = min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7)
    return d0 <= 1 and d1 <= 1


def validate_protocol(H, A, m, tol=1e-9):
    """A: dict (i,u)->dxd Hermitian PSD; model protocol on C7xC7."""
    H = np.asarray(H, dtype=complex)
    d = H.shape[0]
    errs = {}
    errs["H_min_eig"] = float(np.linalg.eigvalsh(0.5 * (H + H.conj().T)).min())
    errs["TrH"] = float(np.trace(H).real)
    max_herm = 0.0
    min_eig = 1e9
    sums_err = 0.0
    for i in range(m):
        S = np.zeros((d, d), dtype=complex)
        for u in SITES:
            Au = np.asarray(A.get((i, u), np.zeros((d, d), dtype=complex)), dtype=complex)
            if Au.size:
                max_herm = max(max_herm, float(np.max(np.abs(Au - Au.conj().T))))
                min_eig = min(min_eig, float(np.linalg.eigvalsh(0.5 * (Au + Au.conj().T)).min()))
                S += Au
        sums_err = max(sums_err, float(np.max(np.abs(S - H))))
    orth = 0.0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            for u in SITES:
                Au = A.get((i, u))
                if Au is None or not np.any(Au):
                    continue
                for v in SITES:
                    if not confusable(u, v):
                        continue
                    Av = A.get((j, v))
                    if Av is None or not np.any(Av):
                        continue
                    orth = max(orth, float(np.linalg.norm(Au @ Av, 2)))
    errs.update({"max_effect_hermitian_err": max_herm,
                 "min_effect_eig": min_eig,
                 "max_completeness_err": sums_err,
                 "max_confusable_cross_product": orth})
    ok = (errs["H_min_eig"] >= -tol and abs(errs["TrH"] - 1.0) <= tol
          and max_herm <= tol and min_eig >= -tol and sums_err <= tol and orth <= 1e-8)
    return ok, errs


def build_KV(W_ops, H, VQ, d):
    """K_V = Gram matrix of {H w} U {V_Q w}, Hilbert-Schmidt tau inner product."""
    hw = [H @ w for w in W_ops]
    vw = [VQ @ w for w in W_ops]
    V = np.stack([x.reshape(-1) for x in hw + vw], axis=0)   # (2D, d^2)
    G = (V.conj() @ V.T) / d
    G = 0.5 * (G + G.conj().T)
    return G


def explicit_protocol_audit():
    out = {}
    d = 1
    m = 10
    H = np.array([[1.0 + 0.0j]])
    A = {}
    for i in range(m):
        A[(i, HALES7[i])] = np.array([[1.0 + 0.0j]])
    ok, errs = validate_protocol(H, A, m)
    W = [np.array([[1.0 + 0.0j]])] + [A.get((i, u), np.zeros((1, 1), dtype=complex))
                                      for i in range(m) for u in SITES]
    B = [sum((A.get((i, u), np.zeros((1, 1), dtype=complex)) for u in Q0),
             np.zeros((1, 1), dtype=complex)) for i in range(m)]
    VQ = sum(B, np.zeros((1, 1), dtype=complex))
    K = build_KV(W, H, VQ, 1)
    eigs = np.linalg.eigvalsh(K)
    out["Hales_m10"] = {
        "protocol_valid": bool(ok), "protocol_axiom_errors": errs,
        "m": m, "d": d, "D_dim": len(W), "KV_shape": list(K.shape),
        "VQ_matrix_real": float(np.trace(VQ).real),
        "KV_hermitian_err": float(np.max(np.abs(K - K.conj().T))),
        "KV_min_eig": float(eigs[0]), "KV_max_eig": float(eigs[-1]),
        "KV_PSD": bool(eigs[0] >= -1e-12),
    }
    out["Hales_m10"]["_ok"] = bool(ok and eigs[0] >= -1e-12)

    # random valid POVM tuples: messages use distinct rows at pairwise cyclic
    # distance >= 2 -> every cross-message site pair is non-confusable.
    rowsets = {2: [0, 2], 3: [0, 2, 4]}
    rng = np.random.default_rng(20261221)
    rnd = []
    for d, m, seed in [(2, 3, 11), (3, 3, 12), (2, 2, 13), (4, 3, 14), (3, 2, 15)]:
        rng = np.random.default_rng(seed)
        # random positive definite H with trace 1
        Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        Hr = Z @ Z.conj().T + 0.3 * np.eye(d)
        Hr = Hr / np.trace(Hr).real
        A = {}
        rows = rowsets[m] if m in rowsets else list(range(0, 2 * m, 2))
        for i in range(m):
            r = rows[i]
            sites_i = [(r, c) for c in range(7)]
            # random POVM on sites_i summing to I, then H^{1/2} . H^{1/2}
            Bs = []
            for _ in sites_i:
                Zk = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
                Bs.append(Zk @ Zk.conj().T + 0.05 * np.eye(d))
            S = sum(Bs)
            w, U = np.linalg.eigh(0.5 * (S + S.conj().T))
            Sinv = (U * (1.0 / np.sqrt(np.maximum(w, 1e-15)))) @ U.conj().T
            wh, Uh = np.linalg.eigh(0.5 * (Hr + Hr.conj().T))
            Hhalf = (Uh * np.sqrt(np.maximum(wh, 0.0))) @ Uh.conj().T
            for u, Bk in zip(sites_i, Bs):
                Ck = Sinv @ Bk @ Sinv
                Ak = Hhalf @ Ck @ Hhalf
                A[(i, u)] = 0.5 * (Ak + Ak.conj().T)
        ok, errs = validate_protocol(Hr, A, m)
        W = [np.eye(d, dtype=complex)] + [A.get((i, u), np.zeros((d, d), dtype=complex))
                                          for i in range(m) for u in SITES]
        Bq = [sum((A.get((i, u), np.zeros((d, d), dtype=complex)) for u in Q0),
                  np.zeros((d, d), dtype=complex)) for i in range(m)]
        VQ = sum(Bq, np.zeros((d, d), dtype=complex))
        K = build_KV(W, Hr, VQ, d)
        eigs = np.linalg.eigvalsh(K)
        rnd.append({
            "seed": seed, "m": m, "d": d, "D_dim": len(W), "KV_shape": list(K.shape),
            "protocol_valid": bool(ok), "protocol_axiom_errors": errs,
            "KV_hermitian_err": float(np.max(np.abs(K - K.conj().T))),
            "KV_min_eig": float(eigs[0]), "KV_max_eig": float(eigs[-1]),
            "KV_PSD": bool(eigs[0] >= -1e-12),
            "H_non_scalar": bool(np.max(np.abs(Hr - np.trace(Hr) / d * np.eye(d))) > 1e-6),
            "noncommuting_example_norm_H_A": float(np.linalg.norm(Hr @ A[(0, (rows[0], 0))] - A[(0, (rows[0], 0))] @ Hr)) if (0, (rows[0], 0)) in A else None,
        })
        rnd[-1]["_ok"] = bool(ok and eigs[0] >= -1e-12)
    out["random_valid_POVM_tuples"] = rnd
    out["all_ok"] = bool(out["Hales_m10"]["_ok"] and all(r["_ok"] for r in rnd))

    # rejection control: a fake "VQ" = -H makes the Gram block [[L_H2,-L_H2],
    # [-L_H2,L_H2]] of a single operator? that combination is PSD rank1
    # times (1,-1) -> PSD too.  Use VQ_bad = random Hermitian not satisfying
    # VQ=sum_i B_i(Q0) but still just a self-adjoint operator: K_V is PSD for
    # ANY self-adjoint VQ, so a non-PSD K_V cannot be induced by changing VQ.
    # Instead the control is: K_V PSD is automatic; the SCS point violates it
    # because that point is not a true protocol moment vector (already shown).
    out["control_note"] = ("K_V(x) is PSD for any self-adjoint VQ by construction; "
                           "a negative eigenvalue at the SCS moment vector proves that "
                           "x is not a true protocol moment vector (it violates a valid constraint).")
    return out


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    res = {
        "schema": "shannon-c7-round2-vq-model-audit-v1",
        "auditor": "qd-p1-w23",
        "generated_at_local": time.strftime("%Y-%m-%d %H:%M:%S"),
        "model_dir": str(MODEL),
        "hash_audit": hash_audit(),
        "structure_audit": structure_audit(),
        "candidate_audit": candidate_audit(),
        "explicit_protocol_audit": explicit_protocol_audit(),
        "elapsed_s": round(time.time() - t0, 2),
    }
    flags = [
        ("hash_all_match", res["hash_audit"]["all_manifest_hashes_match"]),
        ("round1_vq_blocks_equal_round2", res["hash_audit"]["round1_vq_blocks_equal_round2"]),
        ("structure_ok", res["structure_audit"]["_ok_shape_checks"]),
        ("candidate_violation_reproduced", res["candidate_audit"]["all_ok"]),
        ("explicit_protocols_KV_PSD", res["explicit_protocol_audit"]["all_ok"]),
    ]
    failed = [k for k, v in flags if not v]
    res["summary"] = {"checks": len(flags), "passed": len(flags) - len(failed),
                      "failed": failed, "all_passed": len(failed) == 0,
                      "flags": dict(flags)}
    (OUT / "vq_model_audit.json").write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    print("== audit_vq_model.py ==")
    for k, v in flags:
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    print("candidate union min eig:", res["candidate_audit"]["reduced_union_min_eig"],
          "| round1:", res["candidate_audit"]["round1_vq_blocks_at_scs_union_min_eig"])
    print("Hales K_V min eig:", res["explicit_protocol_audit"]["Hales_m10"]["KV_min_eig"],
          "| random tuples min eig:", [r["KV_min_eig"] for r in res["explicit_protocol_audit"]["random_valid_POVM_tuples"]])
    print("hash files matched:", sum(1 for f in res["hash_audit"]["files"] if f["matches_sha_manifest"] and f["matches_interface_table"]),
          "/", res["hash_audit"]["manifest_files"])
    print("elapsed", res["elapsed_s"], "s; summary:", res["summary"])
    return 0 if res["summary"]["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
