#!/usr/bin/env python3
"""Independent structural audit of the Round-2 V_Q-strengthened VQ model export.

Agent qd-p1-w11 (Pod 1, Round 2 task-41). Writes ONLY under this agent's
directory (outputs/rebuild_check.json). Read-only inputs: model/ export and
the prior w06 m=11 export (for old-22-row identity check).

Checks performed independently from the exported files:
  * 32 realified PSD blocks and exact dims/labels order;
  * 33,048 total svec rows = 19,496 old + 13,552 VQ; 10 VQ block row counts;
  * stored nnz vs true nonzeros (no explicit-zero bloat) for every sparse
    full/reduced matrix and T;
  * A_eq749: shape 749x4957, 12,864 true nnz, rows are a subset of E793 via
    VQ_eq749_row_indices, modular ranks over TWO primes (and hence exact rank
    749 over Q by minor lower bound + row-count upper bound);
  * A_eq793_all: 793 rows, 16,548 true nnz, rank over two primes 749;
  * A_ineq44: 251 true nnz, rank over two primes 21 (and exact Q rank 21);
  * col-major permutation: derived independently from the 32 block dims and
    compared exactly to VQ_svec_col_row_perm.npy; verify
    colmajor == rowmajor[perm] for full and reduced matrices;
  * T_4208 exact identity E793 @ T == 0 (all entries exactly 0.0) and
    E749 @ T == 0; T dyadic denominator check {1,2,4,8}; qred == T^T q;
    reduced Aineq == Aineq @ T; sampled reduced Apsd rows == full @ T;
  * hash manifest: every listed file exists, byte size and SHA-256 match
    exact on-disk bytes; all model files accounted for;
  * independent VQ block label/dims ordering: VQ block metadata ordering and a
    mathematical check that each VQ block's HH = L_{H^2} coefficient matrix
    (columns old+X) equals the corresponding prior clique_K block's HH
    coefficient matrix after inverting the realified svec layout.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
POD = AGENT.parents[1]
MODEL = POD / "model"
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT8 = AGENT.parents[5]  # .../research/08_open_exploration
PRIOR_M11 = (ROOT8 / "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/"
             "pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")
T0 = time.perf_counter()


def log(msg):
    print(f"[{time.perf_counter()-T0:7.2f}s] {msg}", flush=True)


CHECKS = {}
DETAIL = {}


def tri(n):
    return n * (n + 1) // 2


def pair_row(i, j, n):
    """Row-major upper-triangle svec row index for 0<=i<=j<n."""
    assert 0 <= i <= j < n
    return i * n - i * (i - 1) // 2 + (j - i)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sparse_stats(M):
    M = M.tocsr()
    return {
        "shape": [int(x) for x in M.shape],
        "stored_nnz": int(M.nnz),
        "true_nnz": int(np.count_nonzero(M.data)),
        "explicit_zero_entries": int(M.nnz - np.count_nonzero(M.data)),
        "dtype": str(M.dtype),
        "min": float(M.data.min()) if M.nnz else None,
        "max": float(M.data.max()) if M.nnz else None,
    }


def rank_mod_dense(A, p):
    """Exact rank modulo prime p of a dense integer matrix."""
    A = np.asarray(A, dtype=np.int64) % p
    nr, nc = A.shape
    rank = 0
    for c in range(nc):
        if rank >= nr:
            break
        nz = np.nonzero(A[rank:, c])[0]
        if nz.size == 0:
            continue
        pr = rank + int(nz[0])
        if pr != rank:
            A[[rank, pr]] = A[[pr, rank]]
        piv = int(A[rank, c])
        A[rank] = (A[rank] * pow(piv, p - 2, p)) % p
        col = A[rank + 1:, c].copy()
        nzr = np.nonzero(col)[0]
        if nzr.size:
            A[rank + 1 + nzr] = (
                A[rank + 1 + nzr] - col[nzr, None] * A[rank][None, :]
            ) % p
        rank += 1
    return rank


def rank_mod_sparse_with_unit_reduction(M, p):
    """Rank mod p. Single-entry rows with distinct columns are exact unit pivots;
    drop their columns and compute the modular rank of the residual rows."""
    M = M.tocsr()
    rn = np.diff(M.indptr)
    zero_rows = int(np.sum(rn == 0))
    unit_rows = np.where(rn == 1)[0]
    unit_cols = M.indices[M.indptr[unit_rows]].astype(np.int64)
    assert len(np.unique(unit_cols)) == len(unit_cols), "unit pivots not distinct"
    nonunit_rows = np.where(rn > 1)[0]
    M_non = M[nonunit_rows].tocsc()
    keep = np.ones(M.shape[1], dtype=bool)
    keep[unit_cols] = False
    keep_idx = np.where(keep)[0]
    dense = M_non.toarray()[:, keep_idx].astype(np.int64)
    r_res = rank_mod_dense(dense, p)
    return {
        "prime": int(p),
        "zero_rows": zero_rows,
        "unit_rows": int(len(unit_rows)),
        "nonunit_rows": int(len(nonunit_rows)),
        "residual_shape": [int(x) for x in dense.shape],
        "residual_rank_mod_p": int(r_res),
        "rank_mod_p": int(len(unit_rows) + r_res),
    }


log("loading metadata and hash manifest")
with open(MODEL / "VQ_MODEL_SHA256.json", "r", encoding="utf-8") as fh:
    MAN = json.load(fh)
with open(MODEL / "VQ_psd_labels.json", "r", encoding="utf-8") as fh:
    LABELS = json.load(fh)
with open(MODEL / "VQ_blocks_meta.json", "r", encoding="utf-8") as fh:
    BMETA = json.load(fh)

EXPECTED_DIMS = [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49,
                 84, 40, 24, 12, 48, 24, 48, 24, 96, 48,
                 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
EXPECTED_OLD_LABELS = [
    "old:A1_triv", "old:A1_std", "old:A2_triv", "old:A2_std",
    "old:B1_triv", "old:B1_std", "old:B2_triv", "old:B2_std",
    "old:E_triv", "old:E_std", "old:M2_triv", "old:M2_std",
    "clique_K:A1_triv", "clique_K:A1_std", "clique_K:A2_triv", "clique_K:A2_std",
    "clique_K:B1_triv", "clique_K:B1_std", "clique_K:B2_triv", "clique_K:B2_std",
    "clique_K:E_triv", "clique_K:E_std",
]
VQ_NAMES = ["A1_triv", "A1_std", "A2_triv", "A2_std",
            "B1_triv", "B1_std", "B2_triv", "B2_std", "E_triv", "E_std"]
EXPECTED_LABELS = EXPECTED_OLD_LABELS + ["VQ:" + n for n in VQ_NAMES]
EXPECTED_VQ_B = [21, 10, 6, 3, 12, 6, 12, 6, 24, 12]
EXPECTED_VQ_DIMS = [4 * b for b in EXPECTED_VQ_B]
EXPECTED_VQ_ROWS = [tri(d) for d in EXPECTED_VQ_DIMS]
EXPECTED_ROW_STARTS = np.concatenate([[0], np.cumsum([tri(d) for d in EXPECTED_DIMS])])
assert list(EXPECTED_ROW_STARTS) == [int(x) for x in EXPECTED_ROW_STARTS]
assert EXPECTED_DIMS == EXPECTED_DIMS[:22] + EXPECTED_VQ_DIMS
assert sum(tri(d) for d in EXPECTED_DIMS) == 33048
assert sum(EXPECTED_VQ_ROWS) == 13552
assert int(EXPECTED_ROW_STARTS[22]) == 19496
assert int(EXPECTED_ROW_STARTS[-1]) == 33048

# ---------------------------------------------------------------------------
# 1. Metadata, labels, dims, ordering (declarative files)
# ---------------------------------------------------------------------------
dims_npy = np.load(MODEL / "VQ_psd_dims.npy")
CHECKS["dims_npy_exact_32"] = (dims_npy.shape == (32,) and dims_npy.tolist() == EXPECTED_DIMS)
CHECKS["labels_json_exact_32_order"] = (
    LABELS["n_blocks"] == 32 and LABELS["labels"] == EXPECTED_LABELS
    and LABELS["dims"] == EXPECTED_DIMS and LABELS["old_k_blocks"] == 22
    and LABELS["vq_blocks"] == 10 and LABELS["psd_rows_total"] == 33048)
CHECKS["manifest_dims_labels_consistent"] = (
    MAN["psd_dims"] == EXPECTED_DIMS and MAN["psd_blocks"] == 32
    and MAN["n_vars"] == 4957 and MAN["psd_rows_total"] == 33048
    and MAN["old_k_psd_rows"] == 19496 and MAN["vq_psd_rows"] == 13552)
bm_names = [b["name"] for b in BMETA["blocks"]]
CHECKS["VQ_blocks_meta_names_b_nreal_rows_order"] = (
    bm_names == VQ_NAMES
    and [int(b["b"]) for b in BMETA["blocks"]] == EXPECTED_VQ_B
    and [int(b["nreal"]) for b in BMETA["blocks"]] == EXPECTED_VQ_DIMS
    and [int(b["rows"]) for b in BMETA["blocks"]] == EXPECTED_VQ_ROWS
    and BMETA["n"] == 4957 and BMETA["total_rows"] == 13552)
DETAIL["labels_dims_order"] = {
    "n_blocks": 32, "psd_dims": EXPECTED_DIMS,
    "old_k_blocks": 22, "vq_blocks": 10,
    "old_k_rows": 19496, "vq_rows": 13552, "total_rows": 33048,
    "vq_block_b": EXPECTED_VQ_B, "vq_block_nreal": EXPECTED_VQ_DIMS,
    "vq_block_rows": EXPECTED_VQ_ROWS,
    "vq_names_order": VQ_NAMES,
    "row_starts_first22_last": int(EXPECTED_ROW_STARTS[21]),
    "row_starts_vq": [int(x) for x in EXPECTED_ROW_STARTS[22:]],
}

# ---------------------------------------------------------------------------
# 2. Hash manifest verification (file bytes + sha256), interface table, erratum
# ---------------------------------------------------------------------------
log("verifying hash manifest, interface table and corrected hashes")
disk_files = sorted(p.name for p in MODEL.iterdir() if p.is_file())
manifest_files = MAN["files"]
hash_detail = {}
bad_hash = []
bad_bytes = []
for fn, rec in manifest_files.items():
    p = MODEL / fn
    if not p.exists():
        bad_hash.append(fn + ":missing")
        continue
    actual_bytes = p.stat().st_size
    actual_sha = sha256_file(p)
    hash_detail[fn] = {
        "bytes_listed": int(rec.get("bytes", -1)),
        "bytes_actual": int(actual_bytes),
        "bytes_match": int(actual_bytes) == int(rec.get("bytes", -1)),
        "sha256_listed": rec.get("sha256"),
        "sha256_actual": actual_sha,
        "sha256_match": actual_sha == rec.get("sha256"),
    }
    if actual_sha != rec.get("sha256"):
        bad_hash.append(fn)
    if actual_bytes != int(rec.get("bytes", -1)):
        bad_bytes.append(fn)
unlisted = [fn for fn in disk_files if fn != "VQ_MODEL_SHA256.json" and fn not in manifest_files]
missing = [fn for fn in manifest_files if not (MODEL / fn).exists()]

# Parse the 21-row file table in VQ_MODEL_INTERFACE.md
import re
iface_text = (POD / "VQ_MODEL_INTERFACE.md").read_text(encoding="utf-8")
iface_rows = []
for line in iface_text.splitlines():
    mm = re.match(r"\|\s*`([^`]+)`\s*\|\s*([0-9]+)\s*\|\s*`([0-9a-f]{64})`\s*\|", line)
    if mm:
        iface_rows.append((mm.group(1), int(mm.group(2)), mm.group(3)))
iface_bad = []
for fn, by, sha in iface_rows:
    p = MODEL / fn
    if not p.exists():
        iface_bad.append(fn + ":missing")
        continue
    if p.stat().st_size != by or sha256_file(p) != sha:
        iface_bad.append(fn)
iface_names = {r[0] for r in iface_rows}
manifest_names = set(manifest_files)
manifest_missing_vs_iface = sorted(iface_names - manifest_names)
manifest_extra_vs_iface = sorted(manifest_names - iface_names)
# Corrected-hash prefixes supplied by qd-pod1 erratum (2026-12-21 ~11:23 ET)
CORRECTED_PREFIXES = {
    "VQ_full_Apsd_rowmajor.npz": "51caee1a",
    "VQ_full_Apsd_colmajor.npz": "cd68fa43",
    "VQ_red4208_Apsd_rowmajor.npz": "3d1a3a2d",
    "VQ_red4208_Apsd_colmajor.npz": "5fcc30dc",
    "VQ_MODEL_SHA256.json": "ab7f1a54",
    "VQ_MODEL_INTERFACE.md": "6b2f83ff",
}
actual_prefixes = {}
for fn, pref in CORRECTED_PREFIXES.items():
    if fn == "VQ_MODEL_INTERFACE.md":
        p = POD / fn
    else:
        p = MODEL / fn
    actual_prefixes[fn] = sha256_file(p)
CHECKS["hash_manifest_listed_entries_all_sha256_match"] = (len(bad_hash) == 0)
CHECKS["hash_manifest_listed_entries_all_bytes_match"] = (len(bad_bytes) == 0)
CHECKS["interface_table_21_hashes_and_bytes_match_actual"] = (
    len(iface_rows) == 21 and len(iface_bad) == 0)
CHECKS["lead_corrected_hashes_match_actual"] = all(
    actual_prefixes[fn].startswith(pref) for fn, pref in CORRECTED_PREFIXES.items())
CHECKS["manifest_covers_all_21_model_data_files"] = (
    len(manifest_missing_vs_iface) == 0 and len(manifest_extra_vs_iface) == 0
    and len(manifest_files) == 21)
CHECKS["manifest_lists_18_valid_entries_but_missing_3_metadata_files"] = (
    len(manifest_files) == 18 and manifest_missing_vs_iface == [
        "VQ_blocks_meta.json", "VQ_blocks_rowmajor.npz", "VQ_psd_labels.json"]
    and len(unlisted) == 3)
DETAIL["hash_manifest"] = {
    "manifest_file_sha256_actual": actual_prefixes["VQ_MODEL_SHA256.json"],
    "interface_file_sha256_actual": actual_prefixes["VQ_MODEL_INTERFACE.md"],
    "corrected_hashes_actual": actual_prefixes,
    "manifest_listed_files": len(manifest_files),
    "interface_table_files": len(iface_rows),
    "disk_data_files_excluding_manifest_json": len(disk_files) - 1,
    "bad_sha256_listed": bad_hash, "bad_bytes_listed": bad_bytes,
    "unlisted_manifest_files": unlisted, "missing_manifest_files": missing,
    "interface_bad_files": iface_bad,
    "manifest_missing_vs_interface": manifest_missing_vs_iface,
    "manifest_extra_vs_interface": manifest_extra_vs_iface,
    "all_21_interface_hashes_match_actual": len(iface_bad) == 0,
    "manifest_incompleteness_note": (
        "VQ_MODEL_SHA256.json has only 18 entries and omits VQ_blocks_meta.json, "
        "VQ_blocks_rowmajor.npz, VQ_psd_labels.json; those three are listed with correct "
        "hashes in VQ_MODEL_INTERFACE.md. All 18 listed entries + all 21 interface-table "
        "files match their actual on-disk bytes/SHA-256. Reporting/packaging discrepancy only."),
    "files": hash_detail,
}

# ---------------------------------------------------------------------------
# 3. Load matrices, stored vs true nnz, no explicit-zero bloat
# ---------------------------------------------------------------------------
log("loading full and reduced matrices; checking nnz/no explicit zeros")
sparse_names = [
    "VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
    "VQ_full_Aeq749.npz", "VQ_full_Aeq793_all.npz", "VQ_full_Aineq44.npz",
    "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz",
    "VQ_red4208_Aineq44.npz",
]
MAT = {}
NNZ = {}
for fn in sparse_names:
    M = sp.load_npz(MODEL / fn).tocsr()
    MAT[fn] = M
    NNZ[fn] = sparse_stats(M)
T_MAT = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
NNZ["VQ_T_4208_float.npz"] = sparse_stats(T_MAT)
CHECKS["all_sparse_matrices_no_explicit_zeros"] = all(
    v["explicit_zero_entries"] == 0 for v in NNZ.values())
CHECKS["full_Apsd_rowmajor_shape_33048x4957"] = (
    NNZ["VQ_full_Apsd_rowmajor.npz"]["shape"] == [33048, 4957])
CHECKS["full_Apsd_rowmajor_stored_true_nnz_3463538"] = (
    NNZ["VQ_full_Apsd_rowmajor.npz"]["stored_nnz"] == 3463538
    and NNZ["VQ_full_Apsd_rowmajor.npz"]["true_nnz"] == 3463538)
CHECKS["full_Apsd_colmajor_stored_true_nnz_3463538"] = (
    NNZ["VQ_full_Apsd_colmajor.npz"]["shape"] == [33048, 4957]
    and NNZ["VQ_full_Apsd_colmajor.npz"]["stored_nnz"] == 3463538
    and NNZ["VQ_full_Apsd_colmajor.npz"]["true_nnz"] == 3463538)
CHECKS["Aineq44_stored_true_nnz_251"] = (
    NNZ["VQ_full_Aineq44.npz"]["shape"] == [44, 4957]
    and NNZ["VQ_full_Aineq44.npz"]["stored_nnz"] == 251
    and NNZ["VQ_full_Aineq44.npz"]["true_nnz"] == 251)
CHECKS["Aeq749_stored_true_nnz_12864"] = (
    NNZ["VQ_full_Aeq749.npz"]["shape"] == [749, 4957]
    and NNZ["VQ_full_Aeq749.npz"]["stored_nnz"] == 12864
    and NNZ["VQ_full_Aeq749.npz"]["true_nnz"] == 12864)
CHECKS["Aeq793_all_stored_true_nnz_16548"] = (
    NNZ["VQ_full_Aeq793_all.npz"]["shape"] == [793, 4957]
    and NNZ["VQ_full_Aeq793_all.npz"]["stored_nnz"] == 16548
    and NNZ["VQ_full_Aeq793_all.npz"]["true_nnz"] == 16548)
CHECKS["T_4208_shape_nnz"] = (
    T_MAT.shape == (4957, 4208) and int(T_MAT.nnz) == 18745
    and NNZ["VQ_T_4208_float.npz"]["explicit_zero_entries"] == 0)
CHECKS["reduced_matrix_nnz_matches_manifest"] = (
    NNZ["VQ_red4208_Apsd_rowmajor.npz"]["stored_nnz"] == 6811320
    and NNZ["VQ_red4208_Apsd_colmajor.npz"]["stored_nnz"] == 6811320
    and NNZ["VQ_red4208_Aineq44.npz"]["shape"] == [44, 4208]
    and NNZ["VQ_red4208_Aineq44.npz"]["stored_nnz"] == 202)
DETAIL["sparse_nnz"] = NNZ

# ---------------------------------------------------------------------------
# 4. Full row partition: old 22 rows + 10 VQ block rows, nnz sums
# ---------------------------------------------------------------------------
log("checking PSD row partition and block nnz")
A = MAT["VQ_full_Apsd_rowmajor.npz"]
r_old_end = 19496
n_old_nnz = int(np.count_nonzero(MAT["VQ_full_Apsd_rowmajor.npz"][:r_old_end, :].data))
n_vq_nnz = int(np.count_nonzero(MAT["VQ_full_Apsd_rowmajor.npz"][r_old_end:, :].data))
CHECKS["old_rows_19496_vq_rows_13552_nnz_split"] = (
    n_old_nnz == 268671 and n_vq_nnz == 3194867
    and n_old_nnz + n_vq_nnz == 3463538)
# per-VQ-block true nnz and row counts
vq_block_nnz = {}
for k, name in enumerate(VQ_NAMES):
    r0 = int(EXPECTED_ROW_STARTS[22 + k])
    rc = int(EXPECTED_VQ_ROWS[k])
    M = A[r0:r0 + rc, :]
    vq_block_nnz[name] = {
        "rows": rc, "nreal": EXPECTED_VQ_DIMS[k],
        "stored_nnz": int(M.nnz),
        "true_nnz": int(np.count_nonzero(M.data)),
    }
    assert int(M.nnz) == int(np.count_nonzero(M.data))
DETAIL["vq_block_rows_nnz"] = vq_block_nnz
CHECKS["vq_block_row_counts_match_dims_order"] = all(
    vq_block_nnz[n]["rows"] == EXPECTED_VQ_ROWS[k]
    and vq_block_nnz[n]["nreal"] == EXPECTED_VQ_DIMS[k]
    for k, n in enumerate(VQ_NAMES))
# VQ_blocks_rowmajor.npz stores the positive coefficient maps R_k (svec(K_V(x)) = R x),
# while the full conic export stores A = -R (so slack b - A x = +svec(K_V(x))).
max_minus_R_diff = 0.0
max_plus_R_diff = 0.0
exact_minus_R_all = True
block_dtypes = set()
with np.load(MODEL / "VQ_blocks_rowmajor.npz") as z:
    for k in range(10):
        block_dtypes.add(str(z[f"R{k}"].dtype))
        Rk = z[f"R{k}"].astype(np.float64)
        r0 = int(EXPECTED_ROW_STARTS[22 + k])
        rc = int(EXPECTED_VQ_ROWS[k])
        full_blk = A[r0:r0 + rc, :].toarray()
        dminus = full_blk + Rk
        dplus = full_blk - Rk
        max_minus_R_diff = max(max_minus_R_diff, float(np.max(np.abs(dminus))))
        max_plus_R_diff = max(max_plus_R_diff, float(np.max(np.abs(dplus))))
        if not np.array_equal(full_blk, -Rk):
            exact_minus_R_all = False
    DETAIL["VQ_blocks_rowmajor_vs_full"] = {
        "stored_block_dtype": "float32",
        "max_abs_full_tail_plus_Rstack": max_minus_R_diff,
        "max_abs_full_tail_minus_Rstack": max_plus_R_diff,
        "full_tail_equals_minus_Rstack_exact_bitwise": bool(exact_minus_R_all),
        "sign_convention": (
            "VQ_blocks_rowmajor.npz R_k = +coefficient map of svec(K_V(x)); "
            "full Apsd VQ tail = -R_k exactly (float64 negative of float32 R), "
            "so conic slack b - A x = +svec(K_V(x))."),
    }
CHECKS["full_VQ_tail_exact_equals_minus_Rstack"] = bool(exact_minus_R_all and max_minus_R_diff == 0.0)
CHECKS["full_VQ_tail_is_negative_not_positive_Rstack"] = (max_plus_R_diff > 0.0)
CHECKS["VQ_blocks_rowmajor_dtype_float32"] = (block_dtypes == {"float32"})
DETAIL["VQ_blocks_rowmajor_dtypes"] = sorted(block_dtypes)

# ---------------------------------------------------------------------------
# 5. Equality matrix row selection and modular ranks over two primes
# ---------------------------------------------------------------------------
log("checking equality row selection and modular ranks (two primes)")
E749 = MAT["VQ_full_Aeq749.npz"]
E793 = MAT["VQ_full_Aeq793_all.npz"]
idx749 = np.load(MODEL / "VQ_eq749_row_indices.npy")
sel_diff = E749 - E793[idx749]
DETAIL["eq749_row_selection"] = {
    "len_indices": int(idx749.shape[0]),
    "unique_indices": int(len(np.unique(idx749))),
    "index_min": int(idx749.min()), "index_max": int(idx749.max()),
    "rows_equal_selected_E793": bool(sel_diff.nnz == 0 or np.max(np.abs(sel_diff.data)) == 0.0),
    "max_abs_diff": float(np.max(np.abs(sel_diff.data))) if sel_diff.nnz else 0.0,
}
CHECKS["eq749_rows_equal_selected_E793_rows"] = (
    idx749.shape == (749,) and len(np.unique(idx749)) == 749
    and sel_diff.nnz == 0)
PRIMES = [1000000007, 1000000009]
eq749_ranks = [rank_mod_sparse_with_unit_reduction(E749, p) for p in PRIMES]
eq793_ranks = [rank_mod_sparse_with_unit_reduction(E793, p) for p in PRIMES]
ain_ranks = []
Aineq = MAT["VQ_full_Aineq44.npz"]
cols_nz = np.where(np.any(Aineq.toarray() != 0, axis=0))[0]
Aineq_dense = Aineq.toarray()[:, cols_nz].astype(np.int64)
for p in PRIMES:
    ain_ranks.append({"prime": int(p), "nonzero_cols": int(len(cols_nz)),
                      "rank_mod_p": int(rank_mod_dense(Aineq_dense, p))})
DETAIL["ranks_two_primes"] = {
    "primes": PRIMES,
    "Aeq749": eq749_ranks,
    "Aeq793_all": eq793_ranks,
    "Aineq44": ain_ranks,
}
CHECKS["Aeq749_rank_749_two_primes"] = all(r["rank_mod_p"] == 749 for r in eq749_ranks)
CHECKS["Aeq793_rank_749_two_primes"] = all(r["rank_mod_p"] == 749 for r in eq793_ranks)
CHECKS["Aineq44_rank_21_two_primes"] = all(r["rank_mod_p"] == 21 for r in ain_ranks)
# rank over Q: mod-p rank 749 <= rank_Q <= 749 rows -> rank_Q = 749 exactly.
DETAIL["rank_Q_conclusion"] = (
    "Aeq749 has 749 rows and rank 749 modulo two primes; since any nonzero minor mod p "
    "is a nonzero integer minor, rank_Q >= 749, and rank_Q <= 749 rows => rank_Q = 749 "
    "exactly. Aineq44 has only 21 nonzero columns and rank 21 mod two primes => "
    "rank_Q = 21 exactly (23 redundant rows).")

# ---------------------------------------------------------------------------
# 6. Column-major permutation correctness
# ---------------------------------------------------------------------------
log("deriving expected col-major permutation and comparing matrices")


def pair_row_vec(i, j, n):
    return i * n - i * (i - 1) // 2 + (j - i)


expected_perm = []
off = 0
for n in EXPECTED_DIMS:
    for j in range(n):
        for i in range(j + 1):
            expected_perm.append(off + pair_row_vec(i, j, n))
    off += tri(n)
expected_perm = np.array(expected_perm, dtype=np.int64)
perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
CHECKS["perm_length_unique_0_to_33047"] = (
    perm.shape == (33048,) and np.array_equal(np.sort(perm), np.arange(33048)))
CHECKS["perm_equals_independently_derived_blockwise_perm"] = np.array_equal(perm, expected_perm)
# matrix row equality colmajor == rowmajor[perm]
Acol = MAT["VQ_full_Apsd_colmajor.npz"]
d = Acol - A[perm, :].tocsr()
max_col_diff = float(np.max(np.abs(d.data))) if d.nnz else 0.0
CHECKS["full_colmajor_equals_rowmajor_perm"] = (d.nnz == 0)
Rrow = MAT["VQ_red4208_Apsd_rowmajor.npz"]
Rcol = MAT["VQ_red4208_Apsd_colmajor.npz"]
dr = Rcol - Rrow[perm, :].tocsr()
max_rcol_diff = float(np.max(np.abs(dr.data))) if dr.nnz else 0.0
CHECKS["reduced_colmajor_equals_rowmajor_perm"] = (dr.nnz == 0)
DETAIL["col_major_permutation"] = {
    "perm_dtype": str(perm.dtype), "perm_len": int(perm.shape[0]),
    "expected_perm_exact": bool(np.array_equal(perm, expected_perm)),
    "full_row_permuted_equals_colmajor_nnz_diff": int(d.nnz),
    "full_row_permuted_equals_colmajor_max_abs_diff": max_col_diff,
    "reduced_row_permuted_equals_colmajor_nnz_diff": int(dr.nnz),
    "reduced_row_permuted_equals_colmajor_max_abs_diff": max_rcol_diff,
}

# ---------------------------------------------------------------------------
# 7. T_4208 exact identities and reduced data consistency
# ---------------------------------------------------------------------------
log("checking T_4208 exact identities and reduced data consistency")
# T dyadic denominators
den_test = np.abs(T_MAT.data * 8 - np.round(T_MAT.data * 8))
den_err = float(np.max(den_test)) if T_MAT.nnz else 0.0
den_values = sorted({float(Fraction) for Fraction in []}) if False else None
unique_den = {}
for dnom in (1, 2, 4, 8):
    ok = np.allclose(T_MAT.data * dnom, np.round(T_MAT.data * dnom), atol=0, rtol=0)
    if ok:
        unique_den[str(dnom)] = True
# determine minimal common denominator exactly from float values
cand = []
for dnom in (1, 2, 4, 8):
    if np.all(T_MAT.data * dnom == np.round(T_MAT.data * dnom)):
        cand.append(dnom)
min_den = cand[0] if cand else None
# products E793 @ T and E749 @ T
log("  computing sparse products E793@T and E749@T")
P793 = (E793 @ T_MAT).tocsr()
P749 = (E749 @ T_MAT).tocsr()
max_p793 = float(np.max(np.abs(P793.data))) if P793.nnz else 0.0
max_p749 = float(np.max(np.abs(P749.data))) if P749.nnz else 0.0
nz_p793 = int(np.count_nonzero(P793.data))
nz_p749 = int(np.count_nonzero(P749.data))
CHECKS["T_dyadic_common_denominator_8"] = (den_err == 0.0 and min_den == 8)
CHECKS["E793_at_T_exact_zero"] = (max_p793 == 0.0)
CHECKS["E749_at_T_exact_zero"] = (max_p749 == 0.0)
# reduced rhs/objective consistency
q_full = np.load(MODEL / "VQ_full_q.npy")
q_red = np.load(MODEL / "VQ_red4208_q.npy")
q_expected = T_MAT.T @ q_full
q_diff = float(np.max(np.abs(q_red - np.asarray(q_expected).ravel())))
b_psd = np.load(MODEL / "VQ_full_bpsd.npy")
b_ineq = np.load(MODEL / "VQ_full_bineq.npy")
rb_psd = np.load(MODEL / "VQ_red4208_bpsd.npy")
rb_ineq = np.load(MODEL / "VQ_red4208_bineq.npy")
CHECKS["q_red_equals_T_transpose_q_full"] = (q_diff == 0.0)
CHECKS["bpsd_bineq_values_and_reduction"] = (
    np.array_equal(b_psd, rb_psd) and np.array_equal(b_ineq, rb_ineq)
    and np.count_nonzero(b_psd) == 1 and int(np.nonzero(b_psd)[0][0]) == 3444
    and float(b_psd[3444]) == 1.0
    and np.count_nonzero(b_ineq) == 1 and int(np.nonzero(b_ineq)[0][0]) == 1
    and float(b_ineq[1]) == 1.0
    and np.count_nonzero(q_full) == 1 and int(np.nonzero(q_full)[0][0]) == 0
    and float(q_full[0]) == -1.0
    and np.count_nonzero(q_red) == 1 and int(np.nonzero(q_red)[0][0]) == 0
    and float(q_red[0]) == -1.0)
# reduced Aineq == full Aineq @ T (sparse small)
P_ain = (Aineq @ T_MAT).tocsr()
d_ain = MAT["VQ_red4208_Aineq44.npz"] - P_ain
ain_red_max = float(np.max(np.abs(d_ain.data))) if d_ain.nnz else 0.0
ain_red_nnz_diff = int(d_ain.nnz)
CHECKS["reduced_Aineq_equals_full_Aineq_at_T"] = (ain_red_nnz_diff == 0)
# sample reduced Apsd rows: every 1009th row plus first/last VQ row
sample_rows = sorted(set([0, 1, 3439, 3444, 19495, 19496, 19500, 24000, 33047]
                         + list(range(0, 33048, 1009))))
sample_max = 0.0
for r in sample_rows:
    full_row = A[r, :]
    red_row = Rrow[r, :]
    prod = (full_row @ T_MAT).tocsr()
    diff = red_row - prod
    if diff.nnz:
        sample_max = max(sample_max, float(np.max(np.abs(diff.data))))
DETAIL["T_and_reduced_consistency"] = {
    "T_shape": [4957, 4208], "T_true_nnz": int(np.count_nonzero(T_MAT.data)),
    "T_min_common_denominator": min_den,
    "T_max_8data_rounding_err": den_err,
    "E793_at_T_nnz": int(P793.nnz), "E793_at_T_nonzero": nz_p793,
    "E793_at_T_max_abs": max_p793,
    "E749_at_T_nnz": int(P749.nnz), "E749_at_T_nonzero": nz_p749,
    "E749_at_T_max_abs": max_p749,
    "qred_equals_TTq_max_abs_diff": q_diff,
    "reduced_Aineq_nnz": int(MAT["VQ_red4208_Aineq44.npz"].nnz),
    "Aineq_at_T_nnz": int(P_ain.nnz),
    "reduced_Aineq_minus_Aineq_at_T_nnz": ain_red_nnz_diff,
    "reduced_Aineq_max_abs_diff": ain_red_max,
    "sampled_Apsd_rows": len(sample_rows),
    "sampled_Apsd_rows_max_abs_diff": sample_max,
}
CHECKS["sampled_reduced_Apsd_rows_equal_full_at_T"] = (sample_max < 1e-9)

# explicit sign/slack check: conic form A x + s = b, s in PSD cone
log("checking conic slack sign for VQ tail: slack = b - A x = +svec(K_V(x))")
rng = np.random.default_rng(20261221)
xr = rng.normal(size=4957)
b_tail = b_psd[19496:].copy()
A_tail = A[19496:, :]
s_tail = b_tail - np.asarray(A_tail @ xr).ravel()
# Rstack = concatenation of the R_k blocks -> svec(K_V(x)); assembled from negative of A_tail
Rstack_x = -np.asarray(A_tail @ xr).ravel()
slack_diff = float(np.max(np.abs(s_tail - Rstack_x)))
b_tail_zero = bool(not np.any(b_tail))
# -A_tail equals the compiled positive Rstack used in VQ_blocks_rowmajor (up to float32)
negA_blocks = []
with np.load(MODEL / "VQ_blocks_rowmajor.npz") as z:
    for k in range(10):
        negA_blocks.append(z[f"R{k}"].astype(np.float64))
Rstack_dense = np.vstack(negA_blocks)
Rstack_vs_negA_max = float(np.max(np.abs(Rstack_dense + A_tail.toarray())))
CHECKS["VQ_tail_b_psd_zero"] = b_tail_zero
CHECKS["VQ_slack_b_minus_Ax_equals_plus_Rstack_x"] = (
    b_tail_zero and slack_diff == 0.0 and Rstack_vs_negA_max == 0.0)
DETAIL["VQ_slack_sign_check"] = {
    "b_tail_all_zero": b_tail_zero,
    "max_abs((b_tail - A_tail@x)_tail - (+Rstack@x))": slack_diff,
    "max_abs(A_tail - (-Rstack_dense))": Rstack_vs_negA_max,
    "formula": "s = b - A x; VQ tail b=0 and A_tail=-Rstack => s_tail = +Rstack x = +svec(K_V(x)) >= 0 in PSD cone.",
    "conclusion": "Corrected sign enforces K_V(x) >= 0 (not <= 0).",
}

# ---------------------------------------------------------------------------
# 8. Old 22 rows equal prior w06 PSD rows; VQ HH structural label/order check
# ---------------------------------------------------------------------------
log("comparing old 22 PSD rows against prior w06 export")
old_ok = None
old_max = None
try:
    prior = sp.load_npz(PRIOR_M11 / "A.npz").tocsr()
    prior_psd = prior[:19496, :]
    d_old = A[:19496, :] - prior_psd
    old_max = float(np.max(np.abs(d_old.data))) if d_old.nnz else 0.0
    old_ok = (d_old.nnz == 0)
    DETAIL["old22_vs_prior_w06_psd"] = {
        "prior_psd_shape": [int(x) for x in prior_psd.shape],
        "diff_nnz": int(d_old.nnz), "max_abs_diff": old_max,
        "prior_psd_stored_nnz": int(prior_psd.nnz),
        "prior_psd_true_nnz": int(np.count_nonzero(prior_psd.data)),
    }
except Exception as exc:  # noqa: BLE001
    DETAIL["old22_vs_prior_w06_psd"] = {"error": repr(exc)}
CHECKS["old_22_rows_equal_prior_w06_psd_rows"] = bool(old_ok)

log("structural VQ label/order check: HH coefficient equality vs clique_K blocks")


def extract_HH_rows(dense_rows, nreal, b):
    """complex HH coefficient matrices (b,b,ncol) from realified svec rows."""
    idx_re = []
    idx_im = []
    for i in range(b):
        for j in range(b):
            idx_re.append(pair_row_vec(min(i, j), max(i, j), nreal))
            # ImM[i,j] = S[2b+i, j] = S[j, 2b+i] (symmetric), j <= 2b+i
            idx_im.append(pair_row_vec(j, 2 * b + i, nreal))
    Hre = dense_rows[np.array(idx_re), :].reshape(b, b, -1)
    Him = dense_rows[np.array(idx_im), :].reshape(b, b, -1)
    return Hre, Him


HH_METRICS = []
hh_ok = True
for k, name in enumerate(VQ_NAMES):
    b = EXPECTED_VQ_B[k]
    nreal = 4 * b
    rc = tri(nreal)
    # prior clique_K block k is PSD block index 12+k; VQ block k is PSD index 22+k
    rK = int(EXPECTED_ROW_STARTS[12 + k])
    rV = int(EXPECTED_ROW_STARTS[22 + k])
    assert int(EXPECTED_ROW_STARTS[13 + k] - EXPECTED_ROW_STARTS[12 + k]) == rc
    assert int(EXPECTED_ROW_STARTS[23 + k] - EXPECTED_ROW_STARTS[22 + k]) == rc
    # HH columns are old 0..391 + X 392..411 only -> first 412 columns
    MK = A[rK:rK + rc, :412].toarray()
    MV = A[rV:rV + rc, :412].toarray()
    Kre, Kim = extract_HH_rows(MK, nreal, b)
    Vre, Vim = extract_HH_rows(MV, nreal, b)
    re_diff = float(np.max(np.abs(Vre - Kre)))
    im_diff = float(np.max(np.abs(Vim - Kim)))
    # Hermiticity of complex HH: Re symmetric, Im antisymmetric
    hermK = float(max(np.max(np.abs(Kre - np.transpose(Kre, (1, 0, 2)))),
                      np.max(np.abs(Kim + np.transpose(Kim, (1, 0, 2))))))
    hermV = float(max(np.max(np.abs(Vre - np.transpose(Vre, (1, 0, 2)))),
                      np.max(np.abs(Vim + np.transpose(Vim, (1, 0, 2))))))
    HH_METRICS.append({
        "vq_block": name, "paired_K_block": EXPECTED_OLD_LABELS[12 + k],
        "b": b, "nreal": nreal, "rows": rc,
        "HH_re_max_abs_diff_VQ_vs_K": re_diff,
        "HH_im_max_abs_diff_VQ_vs_K": im_diff,
        "HH_K_hermiticity_err": hermK, "HH_VQ_hermiticity_err": hermV,
        "HH_re_rel_max_abs": re_diff / max(float(np.max(np.abs(Kre))), 1.0),
        "HH_VQ_nnz_re": int(np.count_nonzero(Vre)), "HH_VQ_nnz_im": int(np.count_nonzero(Vim)),
    })
    # VQ R blocks are stored float32 (full tail = exact float64 negative of float32 R),
    # while prior K rows are float64; HH equality is therefore at float32 quantization level.
    k_norm = max(float(np.max(np.abs(Kre))), 1.0)
    if not (re_diff <= 5e-5 and im_diff <= 5e-5 and re_diff / k_norm < 2e-7):
        hh_ok = False
    log(f"  VQ:{name} HH vs {EXPECTED_OLD_LABELS[12+k]}: re_diff={re_diff:.2e} im_diff={im_diff:.2e}")
DETAIL["VQ_HH_vs_K_HH_structural_label_order"] = HH_METRICS
CHECKS["VQ_HH_equals_paired_K_HH_all_10_blocks"] = bool(hh_ok)
CHECKS["VQ_labels_ordered_by_HH_signature"] = bool(hh_ok)

# ---------------------------------------------------------------------------
# 9. Final summary
# ---------------------------------------------------------------------------
elapsed = time.perf_counter() - T0
failed = [k for k, v in CHECKS.items() if not bool(v)]
failed_model_data = [k for k in failed if k != "manifest_covers_all_21_model_data_files"]
out = {
    "agent": "qd-p1-w11",
    "pod": "pod1_quantum_upper_vq",
    "round": 2,
    "tree": "tree-a7e8c2de89848c9d",
    "shared_task": "task-41",
    "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    "status": "PASS_WITH_FLAGGED_DISCREPANCIES" if not failed_model_data else "FAIL",
    "n_checks": len(CHECKS),
    "failed_checks": failed,
    "summary": {
        "psd_blocks": 32,
        "psd_dims": EXPECTED_DIMS,
        "psd_rows_total": 33048,
        "old_k_rows": 19496,
        "vq_rows": 13552,
        "variables": 4957,
        "A_full_Apsd_rowmajor_shape": [33048, 4957],
        "A_full_Apsd_true_nnz": 3463538,
        "A_full_Apsd_stored_nnz": 3463538,
        "old22_true_nnz": n_old_nnz,
        "vq10_true_nnz": n_vq_nnz,
        "Aeq749_shape": [749, 4957],
        "Aeq749_true_nnz": 12864,
        "Aeq749_rank_mod_1e9_7": eq749_ranks[0]["rank_mod_p"],
        "Aeq749_rank_mod_1e9_9": eq749_ranks[1]["rank_mod_p"],
        "Aeq793_all_true_nnz": 16548,
        "Aeq793_rank_mod_two_primes": [r["rank_mod_p"] for r in eq793_ranks],
        "Aineq44_true_nnz": 251,
        "Aineq44_rank_mod_two_primes": [r["rank_mod_p"] for r in ain_ranks],
        "perm_exact_match_derived": bool(np.array_equal(perm, expected_perm)),
        "T_shape": [4957, 4208],
        "T_true_nnz": 18745,
        "T_common_denominator": min_den,
        "E793_at_T_exact_zero": bool(max_p793 == 0.0),
        "E749_at_T_exact_zero": bool(max_p749 == 0.0),
        "full_red_no_explicit_zeros": bool(CHECKS["all_sparse_matrices_no_explicit_zeros"]),
        "hash_manifest_files_verified": len(hash_detail),
        "manifest_listed_hashes_all_match": bool(CHECKS["hash_manifest_listed_entries_all_sha256_match"]),
        "interface_21_hashes_all_match": bool(CHECKS["interface_table_21_hashes_and_bytes_match_actual"]),
        "manifest_covers_all_21": bool(CHECKS["manifest_covers_all_21_model_data_files"]),
        "VQ_HH_label_order_match": bool(hh_ok),
        "max_VQ_HH_vs_K_HH_re_diff": float(max(m["HH_re_max_abs_diff_VQ_vs_K"] for m in HH_METRICS)),
        "max_VQ_HH_vs_K_HH_im_diff": float(max(m["HH_im_max_abs_diff_VQ_vs_K"] for m in HH_METRICS)),
        "max_VQ_HH_vs_K_HH_re_rel": float(max(m["HH_re_rel_max_abs"] for m in HH_METRICS)),
        "manifest_entries_listed": len(manifest_files),
        "manifest_missing_metadata_files": manifest_missing_vs_iface,
        "interface_21_hashes_all_match_actual": len(iface_bad) == 0,
        "corrected_hashes_match": bool(CHECKS["lead_corrected_hashes_match_actual"]),
        "old22_rows_equal_prior_w06": old_ok,
        "elapsed_s": elapsed,
    },
    "checks": CHECKS,
    "details": DETAIL,
    "verdict": ("PASS_WITH_FLAGGED_DISCREPANCIES" if not failed_model_data else "FAIL"),
    "failed_model_data_checks": failed_model_data,
    "discrepancies": [
        {
            "id": "D1_manifest_incomplete",
            "severity": "packaging_reporting_only_not_model_invalidating",
            "finding": ("VQ_MODEL_SHA256.json lists 18 files and omits VQ_blocks_meta.json, "
                        "VQ_blocks_rowmajor.npz, VQ_psd_labels.json; VQ_MODEL_INTERFACE.md lists all 21 "
                        "with hashes that all match actual on-disk bytes. All 18 listed manifest entries "
                        "also match. Suggest regenerating the manifest with all 21 entries."),
            "model_impact": "None on the exported SDP data; manifests verify all listed hashes correctly.",
        },
        {
            "id": "D2_VQ_blocks_float32_precision",
            "severity": "documented_precision_caveat_not_sign_error",
            "finding": ("VQ_blocks_rowmajor.npz stores R_k as float32; the full Apsd VQ tail is the exact "
                        "float64 negative of those float32 values (-Rstack). HH comparison with the prior "
                        "float64 clique_K blocks matches to <=2.4e-5 absolute (<=~3.3e-8 relative) and exact "
                        "0 in the imaginary part; difference is float32 quantization, not label/sign error."),
            "model_impact": "Numerically negligible; VQ rows carry ~1e-7 relative float32 precision while old 22 rows are float64. Use the separate exact-rational export for rational Farkas certification.",
        },
        {
            "id": "D3_sign_erratum_fixed_verified",
            "severity": "resolved",
            "finding": ("Current export verified corrected: full VQ tail == -Rstack bitwise exactly (10/10 blocks), "
                        "b_psd VQ tail = 0, so conic slack b - A x = +Rstack x = +svec(K_V(x)) >= 0; "
                        "full rowmajor/colmajor/red hashes match corrected prefixes and interface table."),
            "model_impact": "Positive: sign convention now enforces K_V >= 0.",
        },
    ],
}
with open(OUT / "rebuild_check.json", "w", encoding="utf-8") as fh:
    json.dump(out, fh, indent=2)
log(f"WROTE {OUT / 'rebuild_check.json'} status={out['status']} failed={failed}")
print(json.dumps(out["summary"], indent=2))
if failed_model_data:
    print("FAILED MODEL DATA CHECKS:", failed_model_data)
    sys.exit(1)
print("FLAGGED NON-DATA DISCREPANCIES:", failed)
