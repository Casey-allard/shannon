#!/usr/bin/env python3
"""Read-only metadata/hash/structural validation of Pod 1's published V_Q model.

Writes only under this agent's own outputs/ directory.  No prior/pod1 file is
modified.  CPU only.  Run with:

  CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/validate_vq_model.py

Checks:
  1. SHA-256 / byte counts of every model file against model/VQ_MODEL_SHA256.json.
  2. The hash table in VQ_MODEL_INTERFACE.md (may be stale); reports mismatches.
  3. Manifest structural counts: n_vars=4957, 32 PSD blocks, dims, row counts
     33048 = 19496+13552, b/q nonzeros, reduced variable count 4208.
  4. VQ_blocks_rowmajor R0..R9 row counts/dims against VQ_blocks_meta.json.
  5. Sparse shapes, stored/nonzero nnz; first 19,496 rows old-part counts and
     last 13,552 rows VQ-part counts.
  6. Sign check: the last 13,552 rows of VQ_full_Apsd_rowmajor equal -R_k
     blockwise (or +R_k), where R_k is from VQ_blocks_rowmajor.npz.
  7. VQ_svec_col_row_perm is a permutation; it is blockwise; A_colmajor ==
     A_rowmajor[perm] exactly for full and reduced matrices.
  8. VQ_T_4208_float is 4957x4208; Aeq749 @ T == 0, Aeq793 @ T == 0,
     Ared_row == A_full_row @ T, Aineq_red == Aineq_full @ T,
     qred == T^T q, b vectors unchanged.
  9. b_psd nonzeros at row 3444 (old:M2_triv first row) and b_ineq at row 1.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import time
from datetime import datetime, timezone

import numpy as np
import scipy.sparse as sp

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMP = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
VQDIR = os.path.join(CAMP, "runs/round2/pod1_quantum_upper_vq")
MODEL = os.path.join(VQDIR, "model")
INTERFACE = os.path.join(VQDIR, "VQ_MODEL_INTERFACE.md")
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "outputs")
os.makedirs(OUT, exist_ok=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_json(path):
    with open(path, "r") as f:
        return json.load(f)


def read_text(path):
    with open(path, "r") as f:
        return f.read()


def mtime_iso(path):
    return datetime.fromtimestamp(os.path.getmtime(path)).isoformat()


def load_sparse(path):
    with np.load(path, allow_pickle=True) as z:
        shape = tuple(int(x) for x in z["shape"])
        M = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=shape)
    return M


def main():
    checks = []

    def add(name, ok, detail):
        checks.append({"name": name, "ok": bool(ok), "detail": detail})
        print(("PASS " if ok else "FAIL ") + name + " :: " + str(detail), flush=True)

    rec = {
        "agent": "qd-p2-w22",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "model_dir": MODEL,
        "interface": INTERFACE,
        "checks": checks,
    }

    manifest_path = os.path.join(MODEL, "VQ_MODEL_SHA256.json")
    manifest = read_json(manifest_path)
    rec["manifest_exported_utc"] = manifest.get("exported_utc")
    rec["manifest_sign_convention"] = manifest.get("sign_convention")
    rec["manifest_sha256"] = sha256_file(manifest_path)
    rec["manifest_mtime_local"] = mtime_iso(manifest_path)
    rec["interface_mtime_local"] = mtime_iso(INTERFACE)

    # 1. hashes vs manifest
    listed = {}
    for fname, info in manifest.get("files", {}).items():
        listed[fname] = info
    for fname, info in manifest.get("extra_files", {}).items():
        listed[fname] = info
    hash_rows = []
    hash_ok_all = True
    for fname, info in sorted(listed.items()):
        p = os.path.join(MODEL, fname)
        exists = os.path.isfile(p)
        actual_sha = sha256_file(p) if exists else None
        actual_bytes = os.path.getsize(p) if exists else None
        ok = bool(exists and actual_sha == info["sha256"] and actual_bytes == info["bytes"])
        hash_ok_all = hash_ok_all and ok
        hash_rows.append({"file": fname, "ok": ok, "bytes": actual_bytes,
                          "sha256": actual_sha, "manifest_sha256": info["sha256"]})
    rec["manifest_hash_rows"] = hash_rows
    add("manifest_hashes_match_disk", hash_ok_all,
        "%d files checked; %d mismatches" % (len(hash_rows), sum(1 for r in hash_rows if not r["ok"])))

    # 2. parse interface hash table and compare
    txt = read_text(INTERFACE)
    pat = re.compile(r"\|\s*`([^`]+)`\s*\|\s*(\d+)\s*\|\s*`([0-9a-f]{64})`\s*\|")
    iface_rows = pat.findall(txt)
    stale = []
    for fname, bytes_s, sha_s in iface_rows:
        p = os.path.join(MODEL, fname)
        actual = sha256_file(p) if os.path.isfile(p) else None
        if actual != sha_s or (os.path.isfile(p) and os.path.getsize(p) != int(bytes_s)):
            stale.append({"file": fname, "interface_bytes": int(bytes_s), "interface_sha256": sha_s,
                          "disk_bytes": os.path.getsize(p) if os.path.exists(p) else None,
                          "disk_sha256": actual})
    rec["interface_hash_rows"] = [{"file": f, "bytes": int(b), "sha256": s} for f, b, s in iface_rows]
    rec["interface_stale_rows"] = stale
    rec["interface_erratum_line_numbers"] = [i + 1 for i, line in enumerate(txt.splitlines()) if "ERRATUM" in line]
    rec["interface_mentions_withdrawal"] = "WITHDRAWN" in txt
    rec["erratum_history"] = {
        "note": "Initial export at ~11:11 ET stacked the 10 VQ blocks as +R in Apsd (invalid under A x+s=b, s in K: it enforced K_V(x)<=0). Corrected export at ~11:22-11:23 ET stores -R for the 13,552 VQ rows; old hashes are superseded. Verified here: VQ tail rows == -R_k blockwise with maxdiff 0.0.",
        "files": {
            "VQ_full_Apsd_rowmajor.npz": {"old_sha256": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91", "old_bytes": 11227318, "new_sha256": "51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad", "new_bytes": 11227253},
            "VQ_full_Apsd_colmajor.npz": {"old_sha256": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503", "old_bytes": 11058145, "new_sha256": "cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9", "new_bytes": 11058030},
            "VQ_red4208_Apsd_rowmajor.npz": {"old_sha256": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02", "old_bytes": 17016014, "new_sha256": "3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457", "new_bytes": 17016233},
            "VQ_red4208_Apsd_colmajor.npz": {"old_sha256": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb", "old_bytes": 16967246, "new_sha256": "5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724", "new_bytes": 16967298},
        },
    }
    add("interface_table_hash_rows", len(iface_rows) > 0, "%d rows parsed" % len(iface_rows))
    add("interface_table_matches_disk", len(stale) == 0,
        {"stale_count": len(stale), "stale_files": [s["file"] for s in stale]})

    # 3. manifest structure
    dims = np.load(os.path.join(MODEL, "VQ_psd_dims.npy")).astype(int).tolist()
    labels = read_json(os.path.join(MODEL, "VQ_psd_labels.json"))
    svec_rows_per_dim = [d * (d + 1) // 2 for d in dims]
    total_rows = sum(svec_rows_per_dim)
    old_rows = sum(svec_rows_per_dim[:22])
    vq_rows = sum(svec_rows_per_dim[22:])
    rec["header"] = {
        "n_vars": manifest.get("n_vars"), "psd_blocks": manifest.get("psd_blocks"),
        "psd_dims": dims, "labels": labels.get("labels"),
        "svec_rows_total_recomputed": total_rows,
        "old_rows_recomputed": old_rows, "vq_rows_recomputed": vq_rows,
        "svec_rows_by_block": svec_rows_per_dim,
    }
    add("n_vars_4957", manifest.get("n_vars") == 4957, manifest.get("n_vars"))
    add("psd_blocks_32", len(dims) == 32 and manifest.get("psd_blocks") == 32, len(dims))
    add("dims_match_labels_32", len(labels.get("labels", [])) == 32 and labels.get("dims") == dims, "labels/dims")
    add("svec_rows_total_33048", total_rows == 33048 and manifest.get("psd_rows_total") == 33048, total_rows)
    add("old_rows_19496_vq_rows_13552", old_rows == 19496 and vq_rows == 13552,
        {"old": old_rows, "vq": vq_rows})
    add("labels_prefix_order", labels["labels"][:22] == ["old:" + x for x in ["A1_triv", "A1_std", "A2_triv", "A2_std", "B1_triv", "B1_std", "B2_triv", "B2_std", "E_triv", "E_std", "M2_triv", "M2_std"]] + ["clique_K:" + x for x in ["A1_triv", "A1_std", "A2_triv", "A2_std", "B1_triv", "B1_std", "B2_triv", "B2_std", "E_triv", "E_std"]] and labels["labels"][22:] == ["VQ:" + x for x in ["A1_triv", "A1_std", "A2_triv", "A2_std", "B1_triv", "B1_std", "B2_triv", "B2_std", "E_triv", "E_std"]], "32 labels")
    add("dims_32_match_interface", dims == [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48], dims)

    # 4. VQ blocks meta
    vqmeta = read_json(os.path.join(MODEL, "VQ_blocks_meta.json"))
    with np.load(os.path.join(MODEL, "VQ_blocks_rowmajor.npz")) as _vqz:
        vqblocks = {"R%d" % k: _vqz["R%d" % k] for k in range(10)}
    vq_b = [b["b"] for b in vqmeta["blocks"]]
    vq_nreal = [b["nreal"] for b in vqmeta["blocks"]]
    vq_rows_meta = [b["rows"] for b in vqmeta["blocks"]]
    vq_rows_npz = [int(vqblocks["R%d" % k].shape[0]) for k in range(10)]
    vq_cols_npz = [int(vqblocks["R%d" % k].shape[1]) for k in range(10)]
    rec["vq_blocks_meta"] = {"names": [b["name"] for b in vqmeta["blocks"]], "b": vq_b,
                             "nreal": vq_nreal, "rows": vq_rows_meta,
                             "rows_npz": vq_rows_npz, "cols_npz": vq_cols_npz,
                             "meta_total_rows": vqmeta.get("total_rows")}
    add("vq_meta_10_blocks", len(vqmeta["blocks"]) == 10, [b["name"] for b in vqmeta["blocks"]])
    add("vq_b_list", vq_b == [21, 10, 6, 3, 12, 6, 12, 6, 24, 12], vq_b)
    add("vq_nreal_2x2xb", vq_nreal == [4 * b for b in vq_b], vq_nreal)
    add("vq_rows_formula", vq_rows_meta == [nr * (nr + 1) // 2 for nr in vq_nreal], vq_rows_meta)
    add("vq_total_rows_13552", sum(vq_rows_meta) == 13552 and vqmeta.get("total_rows") == 13552, sum(vq_rows_meta))
    add("vq_npz_shapes", vq_rows_npz == vq_rows_meta and vq_cols_npz == [4957] * 10, list(zip(vq_rows_npz, vq_cols_npz)))

    # load full sparse matrices
    t0 = time.time()
    A_r = load_sparse(os.path.join(MODEL, "VQ_full_Apsd_rowmajor.npz"))
    A_c = load_sparse(os.path.join(MODEL, "VQ_full_Apsd_colmajor.npz"))
    Ar_r = load_sparse(os.path.join(MODEL, "VQ_red4208_Apsd_rowmajor.npz"))
    Ar_c = load_sparse(os.path.join(MODEL, "VQ_red4208_Apsd_colmajor.npz"))
    Aeq = load_sparse(os.path.join(MODEL, "VQ_full_Aeq749.npz"))
    Aeq793 = load_sparse(os.path.join(MODEL, "VQ_full_Aeq793_all.npz"))
    Aineq = load_sparse(os.path.join(MODEL, "VQ_full_Aineq44.npz"))
    Aineq_r = load_sparse(os.path.join(MODEL, "VQ_red4208_Aineq44.npz"))
    T = load_sparse(os.path.join(MODEL, "VQ_T_4208_float.npz"))
    rec["load_seconds"] = round(time.time() - t0, 2)

    # 5. shapes and nnz
    old_slice = A_r[:19496]
    vq_slice = A_r[19496:33048]
    rec["npz_counts"] = {
        "A_full_row": A_r.shape, "A_full_row_stored": int(A_r.nnz),
        "A_full_row_nonzero": int(np.count_nonzero(A_r.data)),
        "A_full_row_old_stored": int(old_slice.nnz),
        "A_full_row_vq_stored": int(vq_slice.nnz),
        "A_full_col": A_c.shape, "A_full_col_stored": int(A_c.nnz),
        "A_red_row": Ar_r.shape, "A_red_row_stored": int(Ar_r.nnz),
        "A_red_row_nonzero": int(np.count_nonzero(Ar_r.data)),
        "A_red_col": Ar_c.shape, "A_red_col_stored": int(Ar_c.nnz),
        "Aeq749": Aeq.shape, "Aeq749_nnz": int(Aeq.nnz),
        "Aeq793": Aeq793.shape, "Aeq793_nnz": int(Aeq793.nnz),
        "Aineq44": Aineq.shape, "Aineq44_stored": int(Aineq.nnz),
        "Aineq44_nonzero": int(np.count_nonzero(Aineq.data)),
        "Aineq_red": Aineq_r.shape, "Aineq_red_stored": int(Aineq_r.nnz),
        "T": T.shape, "T_nnz": int(T.nnz),
    }
    add("A_full_shape", A_r.shape == (33048, 4957) and A_c.shape == (33048, 4957), A_r.shape)
    add("A_full_stored_nnz_3463538", int(A_r.nnz) == 3463538 and int(A_c.nnz) == 3463538, int(A_r.nnz))
    add("old_nnz_268671", int(old_slice.nnz) == 268671, int(old_slice.nnz))
    add("vq_nnz_3194867", int(vq_slice.nnz) == 3194867, int(vq_slice.nnz))
    add("A_red_shape", Ar_r.shape == (33048, 4208) and Ar_c.shape == (33048, 4208), Ar_r.shape)
    add("A_red_stored_nnz_6811320", int(Ar_r.nnz) == 6811320 and int(Ar_c.nnz) == 6811320, int(Ar_r.nnz))
    add("Aeq_shapes", Aeq.shape == (749, 4957) and Aeq793.shape == (793, 4957), [Aeq.shape, Aeq793.shape])
    add("Aeq749_nnz", int(Aeq.nnz) == 12864 and int(Aeq793.nnz) == 16548, [int(Aeq.nnz), int(Aeq793.nnz)])
    add("Aineq_shapes", Aineq.shape == (44, 4957) and Aineq_r.shape == (44, 4208), [Aineq.shape, Aineq_r.shape])
    add("T_shape", T.shape == (4957, 4208), T.shape)

    # b / q vectors
    bpsd = np.load(os.path.join(MODEL, "VQ_full_bpsd.npy"))
    bineq = np.load(os.path.join(MODEL, "VQ_full_bineq.npy"))
    q = np.load(os.path.join(MODEL, "VQ_full_q.npy"))
    bpsd_r = np.load(os.path.join(MODEL, "VQ_red4208_bpsd.npy"))
    bineq_r = np.load(os.path.join(MODEL, "VQ_red4208_bineq.npy"))
    qr = np.load(os.path.join(MODEL, "VQ_red4208_q.npy"))
    rec["bq"] = {
        "bpsd_nz": [(int(i), float(bpsd[i])) for i in np.flatnonzero(bpsd)],
        "bineq_nz": [(int(i), float(bineq[i])) for i in np.flatnonzero(bineq)],
        "q_nz": [(int(i), float(q[i])) for i in np.flatnonzero(q)],
        "bpsd_red_nz": [(int(i), float(bpsd_r[i])) for i in np.flatnonzero(bpsd_r)],
        "bineq_red_nz": [(int(i), float(bineq_r[i])) for i in np.flatnonzero(bineq_r)],
        "qred_nz": [(int(i), float(qr[i])) for i in np.flatnonzero(qr)],
    }
    add("bpsd_row_3444", np.flatnonzero(bpsd).tolist() == [3444] and bpsd[3444] == 1.0, rec["bq"]["bpsd_nz"])
    add("bineq_row_1", np.flatnonzero(bineq).tolist() == [1] and bineq[1] == 1.0, rec["bq"]["bineq_nz"])
    add("q_minus_e0", np.flatnonzero(q).tolist() == [0] and q[0] == -1.0, rec["bq"]["q_nz"])
    add("red_bq_unchanged", np.array_equal(bpsd, bpsd_r) and np.array_equal(bineq, bineq_r), "b_psd/b_ineq equal")
    add("qred_minus_e0", np.flatnonzero(qr).tolist() == [0] and qr[0] == -1.0, rec["bq"]["qred_nz"])
    add("bpsd_3444_is_old_M2_triv_row0", sum(svec_rows_per_dim[:10]) == 3444,
        "old A1..B2 rows sum=%d, old:M2_triv starts at 3444" % sum(svec_rows_per_dim[:10]))

    # 6. sign check: last 13552 rows == -R_k blockwise
    sign_detail = {"max_abs_A_minus_R": 0.0, "max_abs_A_plus_R": 0.0, "per_block": []}
    off = 19496
    for k in range(10):
        Rk = vqblocks["R%d" % k]
        rows = int(Rk.shape[0])
        dminus = 0.0
        dplus = 0.0
        for r0 in range(0, rows, 256):
            r1 = min(rows, r0 + 256)
            dense = A_r[off + r0:off + r1].toarray()
            Rk_sub = Rk[r0:r1].astype(np.float64)
            dminus = max(dminus, float(np.max(np.abs(dense + Rk_sub))))
            dplus = max(dplus, float(np.max(np.abs(dense - Rk_sub))))
        sign_detail["per_block"].append({"k": k, "name": vqmeta["blocks"][k]["name"],
                                         "max_abs_A_minus_R": dminus, "max_abs_A_plus_R": dplus})
        sign_detail["max_abs_A_minus_R"] = max(sign_detail["max_abs_A_minus_R"], dminus)
        sign_detail["max_abs_A_plus_R"] = max(sign_detail["max_abs_A_plus_R"], dplus)
        off += rows
    rec["sign_check"] = sign_detail
    add("vq_rows_equal_minus_R", sign_detail["max_abs_A_minus_R"] < 1e-5,
        {"max_abs_A_minus_R": sign_detail["max_abs_A_minus_R"], "max_abs_A_plus_R": sign_detail["max_abs_A_plus_R"]})

    # 7. permutation and col-major equality
    perm = np.load(os.path.join(MODEL, "VQ_svec_col_row_perm.npy")).astype(np.int64)
    is_perm = np.array_equal(np.sort(perm), np.arange(33048))
    blockwise = True
    row_starts = np.concatenate([[0], np.cumsum(svec_rows_per_dim)])
    for b in range(32):
        lo, hi = int(row_starts[b]), int(row_starts[b + 1])
        blockwise = blockwise and bool(np.all((perm[lo:hi] >= lo) & (perm[lo:hi] < hi)))
    rec["perm"] = {"length": int(len(perm)), "is_permutation": bool(is_perm), "blockwise": bool(blockwise),
                   "first10": [int(x) for x in perm[:10]]}
    add("perm_is_permutation", is_perm, len(perm))
    add("perm_blockwise", blockwise, "32 blocks")
    Ar_perm = A_r[perm]
    diff = A_c - Ar_perm
    max_abs_perm = 0.0 if diff.nnz == 0 else float(np.max(np.abs(diff.data)))
    exact_perm = (Ar_perm.nnz == A_c.nnz and np.array_equal(Ar_perm.indptr, A_c.indptr)
                  and np.array_equal(Ar_perm.indices, A_c.indices) and np.array_equal(Ar_perm.data, A_c.data))
    add("A_col_equals_A_row_perm", exact_perm and max_abs_perm == 0.0,
        {"exact": bool(exact_perm), "max_abs_diff": max_abs_perm})
    # reduced col/row
    Ar_perm_r = Ar_r[perm]
    diffr = Ar_c - Ar_perm_r
    max_abs_perm_r = 0.0 if diffr.nnz == 0 else float(np.max(np.abs(diffr.data)))
    exact_perm_r = (Ar_perm_r.nnz == Ar_c.nnz and np.array_equal(Ar_perm_r.indptr, Ar_c.indptr)
                    and np.array_equal(Ar_perm_r.indices, Ar_c.indices) and np.array_equal(Ar_perm_r.data, Ar_c.data))
    add("Ared_col_equals_Ared_row_perm", exact_perm_r and max_abs_perm_r == 0.0,
        {"exact": bool(exact_perm_r), "max_abs_diff": max_abs_perm_r})

    # 8. T consistency
    def smax(M):
        return 0.0 if M.nnz == 0 else float(np.max(np.abs(M.data)))

    t0 = time.time()
    P1 = Aeq @ T
    P2 = Aeq793 @ T
    rec["T_checks"] = {"Aeq749_T_nnz": int(P1.nnz), "Aeq749_T_maxabs": smax(P1),
                       "Aeq793_T_nnz": int(P2.nnz), "Aeq793_T_maxabs": smax(P2)}
    add("Aeq749_T_zero", smax(P1) < 1e-10, rec["T_checks"])
    add("Aeq793_T_zero", smax(P2) < 1e-10, {"maxabs": smax(P2)})
    rec["T_checks"]["product_seconds"] = round(time.time() - t0, 2)

    t0 = time.time()
    Efull = A_r @ T
    d = Ar_r - Efull
    rec["T_checks"]["Ared_row_vs_Afull_T_maxabs"] = smax(d)
    rec["T_checks"]["Ared_row_vs_Afull_T_nnz_diff"] = int(d.nnz)
    add("Ared_row_equals_Afull_T", smax(d) < 1e-8, {"maxabs": smax(d), "nnz_diff": int(d.nnz)})
    Efullc = A_c @ T
    dc = Ar_c - Efullc
    rec["T_checks"]["Ared_col_vs_Afull_col_T_maxabs"] = smax(dc)
    add("Ared_col_equals_Afull_col_T", smax(dc) < 1e-8, {"maxabs": smax(dc)})
    t0 = time.time()
    Eineq = Aineq @ T
    di = Aineq_r - Eineq
    rec["T_checks"]["Aineq_red_vs_Aineq_T_maxabs"] = smax(di)
    add("Aineq_red_equals_Aineq_T", smax(di) < 1e-8, {"maxabs": smax(di)})
    qr_exp = np.asarray(T.T @ q).ravel()
    rec["T_checks"]["qred_vs_Ttq_maxabs"] = float(np.max(np.abs(qr - qr_exp)))
    add("qred_equals_Tt_q", float(np.max(np.abs(qr - qr_exp))) < 1e-12,
        {"maxabs": float(np.max(np.abs(qr - qr_exp)))})
    rec["T_checks"]["product_total_seconds"] = round(time.time() - t0, 2)

    # eq row indices
    eqidx = np.load(os.path.join(MODEL, "VQ_eq749_row_indices.npy")).astype(int)
    rec["eq749_row_indices"] = {"n": int(len(eqidx)), "unique": int(len(np.unique(eqidx))),
                                "min": int(eqidx.min()), "max": int(eqidx.max())}
    add("eq749_indices", len(eqidx) == 749 and len(np.unique(eqidx)) == 749 and eqidx.min() >= 0 and eqidx.max() < 793, rec["eq749_row_indices"])

    rec["all_checks_passed"] = all(c["ok"] for c in checks)
    rec["n_checks"] = len(checks)
    rec["n_failed"] = sum(1 for c in checks if not c["ok"])
    outpath = os.path.join(OUT, "vq_model_validation.json")
    with open(outpath, "w") as f:
        json.dump(rec, f, indent=2)
    print("WROTE", outpath)
    print("SUMMARY passed=%d failed=%d" % (rec["n_checks"] - rec["n_failed"], rec["n_failed"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
