#!/usr/bin/env python3
"""Independent interface / hash / reproducibility audit of Pod1's
V_Q-strengthened degree-4 clique-localizer SDP model (Round 2, task-42).

Agent qd-p2-w18.  Writes only under
runs/round2/pod2_vq_model_cert/agents/qd-p2-w18/.
Reads Pod1 round2 interface/model (allowed by task-42), round1 Pod1/w04/w06
read-only artifacts for provenance/sign checks.

Outputs: outputs/INTERFACE_AUDIT.json and outputs/audit_log.txt
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = (ROOT / "research/08_open_exploration/"
            "2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
POD1 = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq"
MODEL = POD1 / "model"
MD = POD1 / "VQ_MODEL_INTERFACE.md"
R1 = CAMPAIGN / "runs/round1/pod1_quantum_upper"
R1LEAD = R1 / "agents/qd-pod1"
R1W04 = R1 / "agents/qd-p1-w04/outputs"
W06EXP = (ROOT / "research/08_open_exploration/"
          "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/"
          "pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")
OUT = Path(__file__).resolve().parent.parent / "outputs"

LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def jval(x):
    """Make numpy scalars/arrays JSON serialisable."""
    if isinstance(x, dict):
        return {str(k): jval(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jval(v) for v in x]
    if isinstance(x, np.ndarray):
        return jval(x.tolist())
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        return float(x)
    return x


def load_csr(path):
    z = np.load(path, allow_pickle=False)
    return sp.csr_matrix((z["data"], z["indices"], z["indptr"]),
                         shape=tuple(int(v) for v in z["shape"]))


def sparse_diff(X, Y):
    """Exact sparse difference summary (both CSR, same shape)."""
    assert X.shape == Y.shape, (X.shape, Y.shape)
    D = (X - Y).tocsr()
    D.eliminate_zeros()
    return {"nnz": int(D.nnz),
            "maxabs": float(np.max(np.abs(D.data))) if D.nnz else 0.0}


def mod_rank(rows, ncols, p):
    """Exact row rank over F_p; rows list of dict {col: int} or sparse matrix."""
    basis = {}
    if sp.issparse(rows):
        M = rows.tocsr().astype(np.int64)
        it = range(M.shape[0])
        getrow = lambda i: M.getrow(i).tocoo()
    else:
        it = range(len(rows))
        getrow = lambda i: rows[i]
    for i in it:
        row = getrow(i)
        r = {int(c): int(v) % p for c, v in zip(row.col, row.data) if int(v) % p}
        while r:
            c = min(r)
            a = r[c]
            if c in basis:
                br = basis[c]
                for cc, vv in br.items():
                    nv = (r.get(cc, 0) - a * vv) % p
                    if nv:
                        r[cc] = nv
                    elif cc in r:
                        del r[cc]
            else:
                inv = pow(a, p - 2, p)
                basis[c] = {cc: (vv * inv) % p for cc, vv in r.items()}
                break
    return len(basis)


def svec_to_mat(v, d):
    """Inverse of row-major upper-triangle sqrt2 realified svec (real symmetric)."""
    M = np.zeros((d, d))
    k = 0
    for i in range(d):
        for j in range(i, d):
            val = v[k] / np.sqrt(2.0) if i != j else v[k]
            M[i, j] = val
            M[j, i] = val
            k += 1
    return M


def main():
    t_start = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    audit = {}

    # ------------------------------------------------------------------ snapshot
    model_files = sorted(p for p in MODEL.iterdir() if p.is_file())
    snap = {}
    for p in model_files:
        st = p.stat()
        snap[p.name] = {"bytes": int(st.st_size), "mtime_utc":
                        time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(st.st_mtime)),
                        "sha256": sha_file(p)}
    md_stat = MD.stat()
    snap_md = {"bytes": int(md_stat.st_size),
               "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(md_stat.st_mtime)),
               "sha256": sha_file(MD)}
    audit["as_of_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    audit["interface_md_snapshot"] = snap_md
    audit["model_files_snapshot"] = snap
    log("audit as_of", audit["as_of_utc"], "md sha", snap_md["sha256"])

    json_name = "VQ_MODEL_SHA256.json"
    sha_json = json.loads((MODEL / json_name).read_text())
    audit["manifest_snapshot"] = {
        "sha256": sha_file(MODEL / json_name),
        "exported_utc": sha_json.get("exported_utc"),
        "sign_convention": sha_json.get("sign_convention"),
    }

    # ------------------------------------------------------- 1. file hash audit
    declared = {}
    for sec in ("files", "extra_files"):
        for name, rec in sha_json.get(sec, {}).items():
            declared[name] = dict(rec, section=sec)
    # parse md table
    md_txt = MD.read_text()
    md_rows = {}
    row_re = re.compile(r"^\|\s*`([^`]+)`\s*\|\s*(\d+)\s*\|\s*`([0-9a-f]{64})`\s*\|\s*$", re.M)
    for m in row_re.finditer(md_txt):
        md_rows[m.group(1)] = {"bytes": int(m.group(2)), "sha256": m.group(3)}
    file_audit = {}
    for name, s in snap.items():
        if name == json_name:
            continue
        dec = declared.get(name)
        mdr = md_rows.get(name)
        entry = {
            "bytes": s["bytes"], "sha256": s["sha256"],
            "declared_json": (dec["sha256"] if dec else None),
            "declared_json_bytes": (dec["bytes"] if dec else None),
            "declared_md": (mdr["sha256"] if mdr else None),
            "declared_md_bytes": (mdr["bytes"] if mdr else None),
            "hash_matches_json": bool(dec and dec["sha256"] == s["sha256"]),
            "bytes_match_json": bool(dec and dec["bytes"] == s["bytes"]),
            "hash_matches_md": bool(mdr and mdr["sha256"] == s["sha256"]),
            "bytes_match_md": bool(mdr and mdr["bytes"] == s["bytes"]),
        }
        file_audit[name] = entry
    audit["file_hash_audit"] = {
        "n_model_files": len(snap),
        "n_declared_json": len(declared),
        "n_declared_md": len(md_rows),
        "all_json_hashes_match": all(e["hash_matches_json"] and e["bytes_match_json"]
                                     for e in file_audit.values()),
        "all_md_hashes_match": all(e["hash_matches_md"] and e["bytes_match_md"]
                                   for e in file_audit.values()),
        "missing_from_json": sorted(set(snap) - set(declared) - {json_name}),
        "extra_in_json_missing_on_disk": sorted(set(declared) - set(snap)),
        "missing_from_md": sorted(set(snap) - set(md_rows) - {json_name}),
        "extra_in_md_missing_on_disk": sorted(set(md_rows) - set(snap)),
        "self_unhashed": [json_name],
        "md_table_listed": sorted(md_rows),
        "per_file": file_audit,
    }
    log("file hashes: json all", audit["file_hash_audit"]["all_json_hashes_match"],
        "md all", audit["file_hash_audit"]["all_md_hashes_match"],
        "n", len(snap))
    if not audit["file_hash_audit"]["all_json_hashes_match"]:
        log("  !! JSON HASH MISMATCHES", [k for k, v in file_audit.items()
                                         if not v["hash_matches_json"]])

    # superseded first-export hashes (from interface erratum and our pre-fix snapshot)
    superseded = {
        "VQ_full_Apsd_rowmajor.npz": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
        "VQ_full_Apsd_colmajor.npz": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503",
        "VQ_red4208_Apsd_rowmajor.npz": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02",
        "VQ_red4208_Apsd_colmajor.npz": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb",
    }
    audit["superseded_first_export_hashes"] = {
        k: {"superseded_sha256": v,
            "current_sha256": snap[k]["sha256"],
            "current_matches_superseded": snap[k]["sha256"] == v,
            "current_matches_declared": snap[k]["sha256"] == declared[k]["sha256"]}
        for k, v in superseded.items()}

    # ---------------------------------------------------- 2. load core metadata
    dims = np.load(MODEL / "VQ_psd_dims.npy", allow_pickle=False)
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    meta = json.loads((MODEL / "VQ_blocks_meta.json").read_text())
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy", allow_pickle=False)
    bineq = np.load(MODEL / "VQ_full_bineq.npy", allow_pickle=False)
    qfull = np.load(MODEL / "VQ_full_q.npy", allow_pickle=False)
    perm = np.load(MODEL / "VQ_svec_col_row_perm.npy", allow_pickle=False)
    keep_idx = np.load(MODEL / "VQ_eq749_row_indices.npy", allow_pickle=False)
    qred = np.load(MODEL / "VQ_red4208_q.npy", allow_pickle=False)
    bpsd_red = np.load(MODEL / "VQ_red4208_bpsd.npy", allow_pickle=False)
    bineq_red = np.load(MODEL / "VQ_red4208_bineq.npy", allow_pickle=False)
    n_vars = 4957
    n_red = 4208
    dims_l = [int(x) for x in dims]
    rows_per_block = [d * (d + 1) // 2 for d in dims_l]
    offsets = np.cumsum([0] + rows_per_block)
    total_psd_rows = int(offsets[-1])
    old_rows = int(offsets[22])
    vq_rows = int(offsets[-1] - offsets[22])

    # md claims (numeric)
    md_claims = {
        "n_vars_4957": "variables **4957**" in md_txt or "4,957" in md_txt,
        "psd_blocks_32": "PSD blocks **32**" in md_txt,
        "psd_rows_33048": "**33,048**" in md_txt or "33,048" in md_txt,
        "old_rows_19496": "19,496" in md_txt,
        "vq_rows_13552": "13,552" in md_txt or "**13,552**" in md_txt,
        "rowmajor_nnz_3463538": "3463538" in md_txt,
        "eq749_749": "749" in md_txt,
        "eq793_793": "793" in md_txt,
        "ainq_44": "44" in md_txt,
        "reduced_4208": "4208" in md_txt,
    }
    audit["md_numeric_claims"] = md_claims

    # parse md VQ block table rows: | k | `VQ:name` | nreal | rows |
    md_vq = []
    for m in re.finditer(r"^\|\s*(\d+)\s*\|\s*`VQ:([^`]+)`\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|", md_txt, re.M):
        md_vq.append({"k": int(m.group(1)), "name": m.group(2),
                      "nreal": int(m.group(3)), "rows": int(m.group(4))})
    meta_ok = len(meta["blocks"]) == 10 and int(meta["n"]) == n_vars and int(meta["total_rows"]) == vq_rows
    vq_meta_checks = []
    for k, bl in enumerate(meta["blocks"]):
        d = int(bl["nreal"])
        b = int(bl["b"])
        rows = int(bl["rows"])
        vq_meta_checks.append({
            "k": k, "name": bl["name"], "b": b, "nreal": d, "rows": rows,
            "nreal_eq_4b": bool(d == 4 * b),
            "rows_eq_nreal_tri": bool(rows == d * (d + 1) // 2),
            "nreal_eq_dims": bool(d == dims_l[22 + k]),
            "rows_eq_rows_per_block": bool(rows == rows_per_block[22 + k]),
            "herm": float(bl["herm"]),
        })
    audit["metadata"] = {
        "dims": dims_l, "n_blocks": len(dims_l),
        "labels": labels["labels"],
        "labels_state": {
            "n_blocks": labels.get("n_blocks"), "old_k_blocks": labels.get("old_k_blocks"),
            "vq_blocks": labels.get("vq_blocks"),
            "psd_rows_total": labels.get("psd_rows_total"),
            "dims_eq_npy": labels.get("dims") == dims_l,
            "dims_eq_json": sha_json.get("psd_dims") == dims_l,
            "label_counts": {
                "old": sum(1 for x in labels["labels"] if x.startswith("old:")),
                "clique_K": sum(1 for x in labels["labels"] if x.startswith("clique_K:")),
                "VQ": sum(1 for x in labels["labels"] if x.startswith("VQ:")),
            },
            "vq_labels_match_meta": labels["labels"][22:] == ["VQ:" + b["name"] for b in meta["blocks"]],
            "vq_dims_eq_cliqueK_dims": dims_l[22:] == dims_l[12:22],
        },
        "rows_per_block": rows_per_block,
        "row_offsets": [int(x) for x in offsets],
        "total_psd_rows": total_psd_rows,
        "old_k_psd_rows": old_rows,
        "vq_psd_rows": vq_rows,
        "rows_match_claims": bool(total_psd_rows == 33048 and old_rows == 19496
                                  and vq_rows == 13552),
        "vq_blocks_meta": {
            "top_keys": sorted(meta.keys()),
            "n": int(meta["n"]), "total_rows": int(meta["total_rows"]),
            "order": meta["order"], "checks": vq_meta_checks,
            "all_nreal_eq_4b": all(c["nreal_eq_4b"] for c in vq_meta_checks),
            "all_rows_tri": all(c["rows_eq_nreal_tri"] for c in vq_meta_checks),
        },
        "md_vq_table": md_vq,
        "md_vq_table_matches_meta": [
            {"k": m["k"], "name": m["name"], "nreal": m["nreal"], "rows": m["rows"],
             "match": (m["k"] == c["k"] and m["name"] == c["name"]
                       and m["nreal"] == c["nreal"] and m["rows"] == c["rows"])}
            for m, c in zip(md_vq, vq_meta_checks)],
        "variable_blocks": {
            "old": [0, 391], "old_count": 392,
            "X": [392, 411], "X_count": 20,
            "E": [412, 1874], "E_count": 1463,
            "T": [1875, 4956], "T_count": 3082,
            "sum": 392 + 20 + 1463 + 3082,
            "matches_4957": (392 + 20 + 1463 + 3082 == n_vars),
        },
    }
    log("metadata rows", total_psd_rows, "old", old_rows, "vq", vq_rows,
        "meta nreal=4b all", audit["metadata"]["vq_blocks_meta"]["all_nreal_eq_4b"])

    # b vectors / q / qred
    nz_b = np.flatnonzero(bpsd != 0)
    nz_bineq = np.flatnonzero(bineq != 0)
    nz_q = np.flatnonzero(qfull != 0)
    nz_qred = np.flatnonzero(qred != 0)
    block_of_row3444 = int(np.searchsorted(offsets, 3444, side="right") - 1)
    audit["vectors"] = {
        "b_psd": {"len": int(len(bpsd)), "nonzero_idx": nz_b.tolist(),
                  "values": bpsd[nz_b].tolist(),
                  "row3444_block_index": block_of_row3444,
                  "row3444_block_label": labels["labels"][block_of_row3444],
                  "row3444_is_block_top_left": bool(3444 == offsets[block_of_row3444])},
        "b_ineq": {"len": int(len(bineq)), "nonzero_idx": nz_bineq.tolist(),
                   "values": bineq[nz_bineq].tolist()},
        "q_full": {"len": int(len(qfull)), "nonzero_idx": nz_q.tolist(),
                   "values": qfull[nz_q].tolist()},
        "q_red": {"len": int(len(qred)), "nonzero_idx": nz_qred.tolist(),
                  "values": qred[nz_qred].tolist()},
        "bpsd_red_equals_full": bool(np.array_equal(bpsd, bpsd_red)),
        "bineq_red_equals_full": bool(np.array_equal(bineq, bineq_red)),
    }
    log("vectors bpsd nonzero", nz_b.tolist(), "row block", labels["labels"][block_of_row3444],
        "bineq nonzero", nz_bineq.tolist(), "q nonzero", nz_q.tolist())

    # --------------------------------------------------- 3. PSD matrices & svec
    Arow = load_csr(MODEL / "VQ_full_Apsd_rowmajor.npz")
    Acol = load_csr(MODEL / "VQ_full_Apsd_colmajor.npz")
    Arw = load_csr(MODEL / "VQ_red4208_Apsd_rowmajor.npz")
    Arc = load_csr(MODEL / "VQ_red4208_Apsd_colmajor.npz")
    Aineq = load_csr(MODEL / "VQ_full_Aineq44.npz")
    Aineq_red = load_csr(MODEL / "VQ_red4208_Aineq44.npz")
    E793 = load_csr(MODEL / "VQ_full_Aeq793_all.npz")
    E749 = load_csr(MODEL / "VQ_full_Aeq749.npz")
    T = load_csr(MODEL / "VQ_T_4208_float.npz")

    old_part = Arow[:19496].tocsr()
    vq_part = Arow[19496:].tocsr()
    apsd_checks = {
        "rowmajor": {"shape": list(Arow.shape), "dtype": str(Arow.dtype),
                     "nnz": int(Arow.nnz), "is_csr": bool(sp.isspmatrix_csr(Arow))},
        "colmajor": {"shape": list(Acol.shape), "dtype": str(Acol.dtype),
                     "nnz": int(Acol.nnz), "is_csr": bool(sp.isspmatrix_csr(Acol))},
        "old_rows_nnz": int(old_part.nnz), "vq_rows_nnz": int(vq_part.nnz),
        "nnz_sum_equals_total": bool(old_part.nnz + vq_part.nnz == Arow.nnz),
        "dtype_float64": bool(Arow.dtype == np.float64 and Acol.dtype == np.float64),
        "no_nan_inf": bool(np.isfinite(Arow.data).all() and np.isfinite(Acol.data).all()),
    }
    log("Apsd rowmajor", Arow.shape, Arow.nnz, "old", old_part.nnz, "vq", vq_part.nnz)

    # column-major permutation: formula check and exact row reorder check
    exp_perm = []
    off = 0
    for d in dims_l:
        for j in range(d):
            for i in range(j + 1):
                col_pos = off + j * (j + 1) // 2 + i
                row_pos = off + i * d - i * (i - 1) // 2 + (j - i)
                exp_perm.append(row_pos)
        off += d * (d + 1) // 2
    exp_perm = np.asarray(exp_perm, dtype=np.int64)
    perm_ok = bool(np.array_equal(exp_perm, perm.astype(np.int64)))
    perm_is_perm = bool(len(set(perm.tolist())) == len(perm)
                        and perm.min() == 0 and perm.max() == len(perm) - 1)
    blockwise = []
    for k, d in enumerate(dims_l):
        s, e = int(offsets[k]), int(offsets[k + 1])
        seg = perm[s:e]
        blockwise.append(bool(seg.min() >= s and seg.max() < e
                              and len(set(seg.tolist())) == e - s))
    diff_col = sparse_diff(Acol, Arow[perm, :])
    apsd_checks["svec_perm"] = {
        "len": int(len(perm)), "is_permutation": perm_is_perm,
        "matches_explicit_rowmajor_vs_colmajor_formula": perm_ok,
        "formula": ("rowmajor idx r(i,j)=i*d - i(i-1)/2 + (j-i); "
                    "colmajor idx c(i,j)=j(j+1)/2 + i; "
                    "col_row[k]=row_row[perm[k]] with perm[c(i,j)]=r(i,j)"),
        "blockwise": bool(all(blockwise)),
        "all_32_blocks_blockwise": blockwise,
        "A_col_equals_A_row_perm": diff_col["nnz"] == 0,
        "A_col_minus_A_row_perm": diff_col,
    }
    log("perm formula", perm_ok, "blockwise", all(blockwise),
        "Acol-Arow[perm]", diff_col)

    # VQ block coefficient arrays R0..R9
    zR = np.load(MODEL / "VQ_blocks_rowmajor.npz", allow_pickle=False)
    rkeys = [f"R{k}" for k in range(10)]
    Rb = np.vstack([zR[k] for k in rkeys])
    vq_R_checks = []
    for k, bl in enumerate(meta["blocks"]):
        a = zR[f"R{k}"]
        vq_R_checks.append({
            "k": k, "key": f"R{k}", "name": bl["name"],
            "shape": list(a.shape), "dtype": str(a.dtype),
            "nnz": int(np.count_nonzero(a)),
            "rows_match": bool(a.shape[0] == bl["rows"]),
            "cols_match_4957": bool(a.shape[1] == n_vars),
            "finite": bool(np.isfinite(a).all()),
        })
    # exact relation of VQ tail of A to -R (corrected sign)
    Rf64 = sp.csr_matrix(Rb.astype(np.float64))
    diff_neg = sparse_diff(vq_part, -Rf64)
    diff_pos = sparse_diff(vq_part, Rf64)
    sign_checks = {
        "A_vq_tail_equals_minus_R": diff_neg["nnz"] == 0 and diff_neg["maxabs"] == 0.0,
        "A_vq_tail_minus_minusR": diff_neg,
        "A_vq_tail_equals_plus_R": diff_pos["nnz"] == 0 and diff_pos["maxabs"] == 0.0,
        "A_vq_tail_minus_plusR_nnz": diff_pos["nnz"],
        "R_blocks_shapes_dtypes": vq_R_checks,
        "R_total_nnz": int(np.count_nonzero(Rb)),
        "R_total_nnz_equals_A_vq_nnz": bool(np.count_nonzero(Rb) == vq_part.nnz),
    }
    log("corrected sign: A_vq_tail == -R", sign_checks["A_vq_tail_equals_minus_R"],
        "diff maxabs", diff_neg["maxabs"])

    # ------------------------------------------------------------------ K_V validation at SCS points
    # reconstruct x_probe from round1 reduction_map (4378 cols) and read x_vq
    xprobe = None
    if (R1LEAD / "outputs/reduction_map.npz").exists():
        zrm = np.load(R1LEAD / "outputs/reduction_map.npz", allow_pickle=False)
        Tmap = sp.csc_matrix((zrm["T_data"], zrm["T_indices"], zrm["T_indptr"]),
                             shape=tuple(int(v) for v in zrm["T_shape"]))
        xprobe = np.asarray(Tmap @ np.load(R1LEAD / "outputs/scs_probe_x.npz")["x"]).ravel()
    xvq = None
    if (R1LEAD / "outputs/scs_vq_x.npz").exists():
        xvq = np.load(R1LEAD / "outputs/scs_vq_x.npz")["x"]
    probe_checks = {}
    if xprobe is not None:
        y = Arow @ xprobe
        old_eigs = [float(np.linalg.eigvalsh(svec_to_mat(bpsd[offsets[k]:offsets[k + 1]]
                                                         - y[offsets[k]:offsets[k + 1]],
                                                         dims_l[k]))[0]) for k in range(22)]
        probe_old = json.loads((R1LEAD / "outputs/scs_probe.json").read_text())["block_min_eigs"]
        probe_checks["x_probe"] = {
            "p": float(xprobe[0]),
            "old22_block_min_eigs": old_eigs,
            "max_abs_diff_vs_scs_probe_reported_old22": float(max(
                abs(old_eigs[k] - probe_old[f"block{k}"]) for k in range(22))),
            "sign_convention_checked": "slack = b - A_stored*x reproduces round1 old22 min eigs",
        }
    if xvq is not None:
        y = Arow @ xvq
        eigs_all = [float(np.linalg.eigvalsh(svec_to_mat(
            bpsd[offsets[k]:offsets[k + 1]] - y[offsets[k]:offsets[k + 1]],
            dims_l[k]))[0]) for k in range(32)]
        probe_vq = json.loads((R1LEAD / "outputs/scs_vq_probe.json").read_text())["block_min_eigs"]
        # map labels
        diffs = []
        for k, lab in enumerate(labels["labels"]):
            if lab.startswith("old:"):
                pl = "K0_old:" + lab[4:]
            elif lab.startswith("clique_K:"):
                pl = "K0_" + lab
            else:
                pl = lab.replace(":", "_")
            if pl in probe_vq:
                diffs.append(abs(eigs_all[k] - probe_vq[pl]))
        # direct congruence check of VQ tail slack = +R x
        slack_vq = -(Arow @ xvq)[19496:]
        vq_slack_eq_R = float(np.max(np.abs(slack_vq - (Rb.astype(np.float64) @ xvq))))
        probe_checks["x_vq"] = {
            "p": float(xvq[0]),
            "all32_block_min_eigs": eigs_all,
            "n_matched_labels": len(diffs),
            "max_abs_diff_vs_scs_vq_probe_reported": float(max(diffs)) if diffs else None,
            "vq_slack_b_minus_Ax_equals_plus_R_x_maxabs": vq_slack_eq_R,
            "min_psd_slack_eig": float(min(eigs_all)),
        }
    sign_checks["scs_probe_validation"] = probe_checks
    log("probe validation: xprobe diff",
        probe_checks.get("x_probe", {}).get("max_abs_diff_vs_scs_probe_reported_old22"),
        "xvq diff", probe_checks.get("x_vq", {}).get("max_abs_diff_vs_scs_vq_probe_reported"),
        "vq slack==+R x", probe_checks.get("x_vq", {}).get("vq_slack_b_minus_Ax_equals_plus_R_x_maxabs"))

    # ------------------------------------------------------ 4. equalities/ineq
    eq_checks = {
        "Aeq793": {"shape": list(E793.shape), "dtype": str(E793.dtype),
                   "nnz": int(E793.nnz)},
        "Aeq749": {"shape": list(E749.shape), "dtype": str(E749.dtype),
                   "nnz": int(E749.nnz)},
        "Aineq44": {"shape": list(Aineq.shape), "dtype": str(Aineq.dtype),
                    "nnz": int(Aineq.nnz), "finite": bool(np.isfinite(Aineq.data).all())},
        "Aineq_col_support_max": int(Aineq.indices.max()) if Aineq.nnz else None,
        "Aineq_max_col_lt_21": bool(Aineq.indices.max() < 21) if Aineq.nnz else True,
    }
    # row1 = 49p<=1 structure
    r1 = Aineq.getrow(1).tocoo()
    eq_checks["Aineq_row1"] = {
        "nnz": int(r1.nnz),
        "cols": [int(c) for c in r1.col],
        "vals": [float(v) for v in r1.data],
        "b_row1": float(bineq[1]),
        "is_49p_le_1": bool(r1.nnz == 1 and int(r1.col[0]) == 0
                            and float(r1.data[0]) == 49.0 and float(bineq[1]) == 1.0),
    }
    # row nnz summary of Aineq
    eq_checks["Aineq_row_nnz"] = [int(Aineq.indptr[i + 1] - Aineq.indptr[i])
                                 for i in range(44)]
    eq_checks["Aeq793_zero_rows"] = int(np.sum(np.diff(E793.indptr) == 0))
    eq_checks["Aeq793_row_nnz_hist"] = {
        str(k): int(v) for k, v in zip(*np.unique(np.diff(E793.indptr), return_counts=True))}
    # exact row selection
    if keep_idx.dtype.kind not in "iu":
        keep_idx = keep_idx.astype(np.int64)
    sel_diff = sparse_diff(E749, E793[keep_idx, :])
    eq_checks["eq749_selection"] = {
        "n_indices": int(len(keep_idx)), "unique": bool(len(set(keep_idx.tolist())) == len(keep_idx)),
        "min": int(keep_idx.min()), "max": int(keep_idx.max()),
        "all_in_range": bool(keep_idx.min() >= 0 and keep_idx.max() < E793.shape[0]),
        "E749_equals_E793[indices]": sel_diff["nnz"] == 0,
        "diff": sel_diff,
        "excluded_count": int(E793.shape[0] - len(keep_idx)),
    }
    # modular ranks (two primes)
    ranks = {}
    for name, M in (("Aeq793", E793), ("Aeq749", E749)):
        ranks[name] = {"mod_1000003": mod_rank(M, n_vars, 1000003),
                       "mod_998244353": mod_rank(M, n_vars, 998244353)}
    # Aineq entries are integer-valued floats; rank over Q via mod p
    Ai_int = sp.csr_matrix((np.rint(Aineq.data).astype(np.int64), Aineq.indices,
                            Aineq.indptr), shape=Aineq.shape)
    eq_checks["ranks"] = ranks
    eq_checks["rank_Aineq"] = {"mod_1000003": mod_rank(Ai_int, n_vars, 1000003),
                               "mod_998244353": mod_rank(Ai_int, n_vars, 998244353)}
    eq_checks["rank_claims"] = {
        "Aeq793_rank_749": ranks["Aeq793"]["mod_1000003"] == 749
        and ranks["Aeq793"]["mod_998244353"] == 749,
        "Aeq749_rank_749": ranks["Aeq749"]["mod_1000003"] == 749
        and ranks["Aeq749"]["mod_998244353"] == 749,
        "Aineq_rank_21": eq_checks["rank_Aineq"]["mod_1000003"] == 21
        and eq_checks["rank_Aineq"]["mod_998244353"] == 21,
        "nullity_4957_minus_749_equals_4208": 4957 - 749 == 4208,
    }
    log("eq/ineq shapes", E793.shape, E749.shape, Aineq.shape,
        "ranks", ranks, "Aineq rank", eq_checks["rank_Aineq"],
        "eq749 subset", sel_diff)

    # ----------------------------------------------------------------- 5. T
    zT = np.load(MODEL / "VQ_T_4208_float.npz", allow_pickle=False)
    Td = T.data
    den_ok = bool(np.max(np.abs(Td * 8.0 - np.rint(Td * 8.0))) == 0.0)
    Tint = T.copy().astype(np.int64)
    Tint.data = np.rint(Td * 8.0).astype(np.int64)
    prod793 = (E793.astype(np.int64) @ Tint).tocsr()
    prod793.eliminate_zeros()
    prod749 = (E749.astype(np.int64) @ Tint).tocsr()
    prod749.eliminate_zeros()
    # identity on free columns
    if (R1W04 / "pivot_parameterization_full_4208.npz").exists():
        Nref = np.load(R1W04 / "pivot_parameterization_full_4208.npz", allow_pickle=False)
        free_cols = Nref["free_cols"].astype(np.int64)
        sub = T[free_cols, :].tocsr()
        diag = np.asarray(sub.diagonal())
        sub_nnz = int(sub.nnz)
        ident_ok = bool(sub_nnz == 4208 and np.all(diag == 1.0)
                        and sub.shape == (4208, 4208))
        # coordinates equality with round1 N
        Tc = T.tocoo()
        kT = Tc.row.astype(np.int64) * 100000 + Tc.col.astype(np.int64)
        kN = Nref["N_row"].astype(np.int64) * 100000 + Nref["N_col"].astype(np.int64)
        same_coords = bool(np.array_equal(np.sort(kT), np.sort(kN)))
        oT = np.argsort(kT)
        oN = np.argsort(kN)
        refvals = (Nref["N_num"][oN] / Nref["N_den"][oN]).astype(np.float64)
        vals_diff = float(np.max(np.abs(Tc.data[oT] - refvals))) if same_coords else None
        Tref = {"same_coords_as_round1_w04_N": same_coords,
                "data_equal_N_num_over_N_den_maxabs": vals_diff,
                "N_den_unique": [int(x) for x in np.unique(Nref["N_den"])],
                "N_pivot_len": int(len(Nref["pivot_cols"])),
                "N_free_len": int(len(free_cols))}
    else:
        free_cols = None
        ident_ok = None
        Tref = {"round1_w04_file_found": False}
    # check round1 w04 reference presence in outputs
    T_checks = {
        "shape": list(T.shape), "dtype": str(T.dtype), "nnz": int(T.nnz),
        "all_entries_multiples_of_1_8_exact": den_ok,
        "scaled_by_8_integer_range": [int(Tint.data.min()), int(Tint.data.max())],
        "E793_times_8T_exact_zero_nnz": int(prod793.nnz),
        "E749_times_8T_exact_zero_nnz": int(prod749.nnz),
        "E793_times_T_float_maxabs": float(np.max(np.abs((E793.astype(np.float64) @ T).data)))
        if (E793.astype(np.float64) @ T).nnz else 0.0,
        "free_columns_identity_check": {"ok": ident_ok, "sub_nnz": (sub_nnz if free_cols is not None else None),
                                        "sub_shape": ([4208, 4208] if free_cols is not None else None)},
        "round1_w04_provenance": Tref,
    }
    log("T shape", T.shape, T.nnz, "den ok", den_ok,
        "E793@8T nnz", prod793.nnz, "free identity", ident_ok)

    # ------------------------------------------------------- 6. reduced arrays
    red_checks = {}
    for nm, M in (("Aineq_red", Aineq_red), ("ared_row", Arw), ("ared_col", Arc)):
        red_checks[nm] = {"shape": list(M.shape), "dtype": str(M.dtype),
                          "nnz": int(M.nnz),
                          "finite": bool(np.isfinite(M.data).all())}
    # full @ T products
    prod_row = (Arow @ T).tocsr()
    prod_row.eliminate_zeros()
    diff_redrow = sparse_diff(Arw, prod_row)
    prod_col = (Acol @ T).tocsr()
    prod_col.eliminate_zeros()
    diff_redcol = sparse_diff(Arc, prod_col)
    diff_red_perm = sparse_diff(Arc, Arw[perm, :])
    diff_ainq_red = sparse_diff(Aineq_red, (Aineq @ T).tocsr())
    qred_calc = np.asarray(T.T @ qfull).ravel()
    diff_qred = float(np.max(np.abs(qred - qred_calc)))
    red_checks.update({
        "Apsd_red_rowmajor_matches_full_rowmajor_at_T": diff_redrow["nnz"] == 0,
        "Apsd_red_rowmajor_diff": diff_redrow,
        "Apsd_red_colmajor_matches_full_colmajor_at_T": diff_redcol["nnz"] == 0,
        "Apsd_red_colmajor_diff": diff_redcol,
        "Apsd_red_colmajor_equals_red_rowmajor_perm": diff_red_perm["nnz"] == 0,
        "Apsd_red_colmajor_minus_red_rowmajor_perm": diff_red_perm,
        "Aineq_red_matches_Aineq_at_T": diff_ainq_red["nnz"] == 0,
        "Aineq_red_diff": diff_ainq_red,
        "qred_matches_TT_q_maxabs": diff_qred,
        "qred_nonzero": {"idx": nz_qred.tolist(), "vals": qred[nz_qred].tolist()},
    })
    log("reduced: row diff", diff_redrow, "col diff", diff_redcol,
        "red col vs row[perm]", diff_red_perm, "ainq red diff", diff_ainq_red,
        "qred diff", diff_qred)

    # ------------------------------------------------------- 7. round1 provenance
    prov = {}
    # VQ blocks/meta identical to round1 pod1 outputs
    r1_vq = R1LEAD / "outputs/vq_blocks.npz"
    r1_meta = R1LEAD / "outputs/vq_blocks_meta.json"
    if r1_vq.exists():
        prov["VQ_blocks_rowmajor_equals_round1_vq_blocks"] = bool(
            sha_file(r1_vq) == sha_file(MODEL / "VQ_blocks_rowmajor.npz"))
        prov["round1_vq_blocks_sha256"] = sha_file(r1_vq)
    if r1_meta.exists():
        prov["VQ_blocks_meta_equals_round1_meta"] = bool(
            sha_file(r1_meta) == sha_file(MODEL / "VQ_blocks_meta.json"))
    # w04 files
    def csc_to_csr(path):
        z = np.load(path, allow_pickle=False)
        fmt = str(z["format"]) if "format" in z else "csc"
        shape = tuple(int(v) for v in z["shape"])
        if "csr" in fmt:
            return sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=shape)
        return sp.csc_matrix((z["data"], z["indices"], z["indptr"]), shape=shape).tocsr()
    if (R1W04 / "E_aug_full_793.npz").exists():
        Eref = csc_to_csr(R1W04 / "E_aug_full_793.npz")
        prov["Aeq793_equals_w04_E_aug_full_793"] = (
            sparse_diff(E793.astype(np.float64), Eref.astype(np.float64))["nnz"] == 0)
        prov["w04_E_aug_full_793_shape"] = list(Eref.shape)
    if (R1W04 / "A_eq_aug_full_793.npz").exists():
        Aeqref = csc_to_csr(R1W04 / "A_eq_aug_full_793.npz")
        prov["w04_A_eq_aug_full_793_is_negative_of_E_aug"] = (
            sparse_diff(Aeqref.astype(np.float64), -E793.astype(np.float64))["nnz"] == 0
            if Aeqref.shape == E793.shape else False)
        prov["note_A_eq_vs_E_aug_names"] = ("Round1 w04 has two sign-convention mirrors: "
            "E_aug_full_793.npz matches model E793 exactly; A_eq_aug_full_793.npz is its "
            "negation. Use E_aug (not A_eq_aug) as the model provenance reference.")
    if (R1W04 / "clean_A_ineq.npz").exists():
        Airef = csc_to_csr(R1W04 / "clean_A_ineq.npz")
        if Airef.shape == Aineq.shape:
            prov["Aineq44_equals_w04_clean_A_ineq"] = (
                sparse_diff(Aineq, Airef.astype(np.float64))["nnz"] == 0)
        else:
            prov["Aineq44_equals_w04_clean_A_ineq"] = False
            prov["w04_clean_A_ineq_shape"] = list(Airef.shape)
    if (R1W04 / "q.npy").exists():
        prov["q_full_equals_w04_q"] = bool(np.array_equal(qfull, np.load(R1W04 / "q.npy")))
    if (R1W04 / "b_ineq.npy").exists():
        prov["b_ineq_equals_w04_b_ineq"] = bool(
            np.array_equal(bineq, np.load(R1W04 / "b_ineq.npy")))
    if (R1W04 / "reduced_system_full_4208.npz").exists():
        zr = np.load(R1W04 / "reduced_system_full_4208.npz", allow_pickle=False)
        prov["w04_reduced_b_psd_equals_model_bpsd_first_old_rows"] = bool(
            np.array_equal(zr["b_psd"], bpsd[:19496]) and len(zr["b_psd"]) == 19496)
        prov["w04_reduced_b_ineq_equals_model_bineq"] = bool(
            np.array_equal(zr["b_ineq"], bineq))
        # old 22-block reduced rows in w04 reduced_system_full should match our old rows @ T
        oldred = sp.csc_matrix((zr["A_psd_data"], zr["A_psd_indices"], zr["A_psd_indptr"]),
                               shape=tuple(int(v) for v in zr["A_psd_shape"])).tocsr()
        new_oldred = (Arow[:19496] @ T).tocsr()
        new_oldred.eliminate_zeros()
        if oldred.shape == new_oldred.shape:
            d = sparse_diff(oldred, new_oldred)
            prov["old22_reduced_rows_match_w04_reduced_system"] = d["nnz"] == 0
            prov["old22_reduced_diff"] = d
        else:
            prov["old22_reduced_rows_match_w04_reduced_system"] = False
            prov["old22_shapes"] = [list(oldred.shape), list(new_oldred.shape)]
    # old part equals prior w06 export A
    if (W06EXP / "A.npz").exists():
        Araw = sp.load_npz(W06EXP / "A.npz").tocsc().tocsr()
        Araw.eliminate_zeros()
        oldA = Araw[:19496].tocsr()
        d = sparse_diff(old_part, oldA)
        prov["old22_equals_prior_w06_export_A_first19496_rows"] = d["nnz"] == 0
        prov["old22_vs_w06_diff"] = d
        if (W06EXP / "b.npy").exists():
            bb = np.load(W06EXP / "b.npy")[:19496]
            prov["old22_bpsd_equals_prior_w06_b"] = bool(np.array_equal(bb, bpsd[:19496]))
        if (W06EXP / "q.npy").exists():
            prov["q_equals_prior_w06_q"] = bool(np.array_equal(np.load(W06EXP / "q.npy"), qfull))
    audit["round1_provenance"] = prov
    log("provenance:", {k: v for k, v in prov.items() if isinstance(v, bool)})

    # ------------------------------------------------------- 8. assemble checks
    audit["apsd_and_svec"] = {"arrays": apsd_checks, "sign_and_R": sign_checks,
                              "col_row_perm_file_sha256": snap["VQ_svec_col_row_perm.npy"]["sha256"]}
    audit["equalities_inequalities"] = eq_checks
    audit["T_reduced"] = {"T": T_checks, "reduced": red_checks}

    # ---------------------------------------------------- 9. snapshot stability
    changed = []
    for p in sorted(MODEL.iterdir()):
        if not p.is_file():
            continue
        st = p.stat()
        now = {"bytes": int(st.st_size), "sha256": sha_file(p)}
        old = snap.get(p.name)
        if old is None or now["sha256"] != old["sha256"] or now["bytes"] != old["bytes"]:
            changed.append(p.name)
    now_md = {"bytes": int(MD.stat().st_size), "sha256": sha_file(MD)}
    md_changed = bool(now_md["sha256"] != snap_md["sha256"]
                      or now_md["bytes"] != snap_md["bytes"])
    audit["snapshot_stability"] = {
        "changed_model_files_during_audit": changed,
        "md_changed_during_audit": md_changed,
        "end_md_sha256": now_md["sha256"],
        "start_md_sha256": snap_md["sha256"],
        "end_as_of_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": float(time.time() - t_start),
    }

    # overall gates
    hash_ok = (audit["file_hash_audit"]["all_json_hashes_match"]
               and audit["file_hash_audit"]["all_md_hashes_match"])
    shapes_ok = (
        Arow.shape == (33048, 4957) and Acol.shape == (33048, 4957)
        and Arw.shape == (33048, 4208) and Arc.shape == (33048, 4208)
        and E793.shape == (793, 4957) and E749.shape == (749, 4957)
        and Aineq.shape == (44, 4957) and Aineq_red.shape == (44, 4208)
        and T.shape == (4957, 4208))
    counts_ok = (Arow.nnz == 3463538 and Acol.nnz == 3463538
                 and old_part.nnz == 268671 and vq_part.nnz == 3194867
                 and Arw.nnz == 6811320 and Arc.nnz == 6811320
                 and Aineq.nnz == 251 and Aineq_red.nnz == 202
                 and E749.nnz == 12864)
    structural_ok = bool(
        perm_ok and perm_is_perm and all(blockwise) and diff_col["nnz"] == 0
        and sign_checks["A_vq_tail_equals_minus_R"]
        and audit["metadata"]["rows_match_claims"]
        and audit["vectors"]["b_psd"]["nonzero_idx"] == [3444]
        and audit["vectors"]["b_ineq"]["nonzero_idx"] == [1]
        and audit["vectors"]["q_full"]["nonzero_idx"] == [0]
    )
    reduced_ok = bool(
        red_checks["Apsd_red_rowmajor_matches_full_rowmajor_at_T"]
        and red_checks["Apsd_red_colmajor_matches_full_colmajor_at_T"]
        and red_checks["Apsd_red_colmajor_equals_red_rowmajor_perm"]
        and red_checks["Aineq_red_matches_Aineq_at_T"]
        and abs(diff_qred) == 0.0)
    eq_ok = bool(
        eq_checks["eq749_selection"]["E749_equals_E793[indices]"]
        and eq_checks["rank_claims"]["Aeq793_rank_749"]
        and eq_checks["rank_claims"]["Aeq749_rank_749"]
        and eq_checks["rank_claims"]["Aineq_rank_21"]
        and eq_checks["Aineq_row1"]["is_49p_le_1"])
    T_ok = bool(den_ok and prod793.nnz == 0 and prod749.nnz == 0
                and (ident_ok is True))
    probe_ok = bool(
        probe_checks.get("x_probe", {}).get("max_abs_diff_vs_scs_probe_reported_old22", 1) < 1e-12
        and probe_checks.get("x_vq", {}).get("max_abs_diff_vs_scs_vq_probe_reported", 1) < 1e-12
        and probe_checks.get("x_vq", {}).get("vq_slack_b_minus_Ax_equals_plus_R_x_maxabs", 1) < 1e-12)
    audit["gates"] = {
        "all_hashes_match_json": audit["file_hash_audit"]["all_json_hashes_match"],
        "all_hashes_match_md": audit["file_hash_audit"]["all_md_hashes_match"],
        "hashes_ok": bool(hash_ok),
        "shapes_ok": bool(shapes_ok),
        "counts_nnz_ok": bool(counts_ok),
        "structural_svec_sign_metadata_ok": structural_ok,
        "reduced_equalities_ok": reduced_ok,
        "eq_ineq_ranks_ok": eq_ok,
        "T_exactness_ok": T_ok,
        "scs_probe_sign_validation_ok": probe_ok,
        "snapshot_stable_during_audit": bool(not changed and not md_changed),
        "ALL_CRITICAL_CHECKS_PASS": bool(hash_ok and shapes_ok and counts_ok
                                         and structural_ok and reduced_ok
                                         and eq_ok and T_ok and probe_ok),
    }

    # ---------------------------------------------------------- 10. ambiguities
    audit["ambiguities_and_conventions"] = [
        {
            "id": "A1_RESOLVED_SIGN_ERRATUM",
            "severity": "critical_but_resolved_in_current_export",
            "summary": ("First export (16:11:21Z, hashes rowmajor d31132f7..., colmajor e856cdd3..., "
                        "red colmajor ff7e1246..., red rowmajor df0cd59a...) stacked the 10 VQ "
                        "blocks as +R in Apsd. With conic convention A x + s = b, s=b-Ax=-K_V(x) "
                        "would have enforced K_V<=0 (invalid). Current export (16:23:35Z) stores "
                        "-R on all 13,552 VQ rows; verified A_vq_tail == -R exactly (maxabs 0) "
                        "and slack b-Ax == +R x == +svec(K_V(x)). Round-1 scs_vq_probe (p=1.697e-4) "
                        "used +R and is WITHDRAWN; do not use it as evidence."),
            "current_hashes": {k: snap[k]["sha256"] for k in superseded},
            "resolution": "use current corrected hashes only; all VQ-containing files changed",
        },
        {
            "id": "A2_STALE_MD_TEXT",
            "severity": "documentation",
            "summary": ("VQ_MODEL_INTERFACE.md header still says Generated: 2026-12-21T16:11:21Z "
                        "and section 5 still narrates the withdrawn p=0.00016974 SCS run as "
                        "'strong numerical evidence'; the top ERRATUM and JSON exported_utc="
                        "2026-12-21T16:23:35Z + sign_convention are authoritative. Treat sec.5 "
                        "as stale/withdrawn."),
            "resolution": "follow erratum + VQ_MODEL_SHA256.json",
            "md_revisions_observed": [
                "dd87685c6f9af63855b84d53d87566a10553b04d90278597e0649ea94ac1b63e (12062 B, ~11:26 ET)",
                "6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef (12201 B, 11:29:28 ET, audited snapshot)"],
        },
        {
            "id": "A3_SELF_UNHASHED_FILES",
            "severity": "informational",
            "summary": ("VQ_MODEL_SHA256.json does not hash itself; neither it nor "
                        "VQ_MODEL_INTERFACE.md is in the model hash table. Audit snapshot records "
                        "both: md sha256=" + snap_md["sha256"] + ", json sha256="
                        + audit["manifest_snapshot"]["sha256"] + "."),
        },
        {
            "id": "A4_BLOCK_DIMENSION_CONVENTION",
            "severity": "convention_documentation_gap",
            "summary": ("VQ_blocks_meta.json field b is not defined in the md text: each VQ "
                        "isotypic block is a 2b x 2b complex Hermitian block (doubled K_V block), "
                        "realified to nreal=4b real symmetric dimensions, with rows=nreal(nreal+1)/2. "
                        "Verified nreal=4b and rows=nreal(nreal+1)/2 for all 10 blocks."),
            "resolution": "use nreal/dims for svec sizes; b only as complex block half-dimension",
        },
        {
            "id": "A5_SVEC_REALIFICATION_ORDER",
            "severity": "convention_to_implement_exactly",
            "summary": ("Row-major svec = upper triangle (i outer, j>=i) of the 2nc x 2nc real "
                        "symmetric realification [[Re K, -Im K],[Im K, Re K]], off-diagonal scaled "
                        "by sqrt(2); nreal=2*(2b)=4b. Column-major = same rows reordered outer j, "
                        "inner i<=j. Verified perm formula exactly on all 33,048 rows and blockwise."),
        },
        {
            "id": "A6_REDUCED_SIGNS_B_AND_Q",
            "severity": "informational",
            "summary": ("Reduced Apsd files equal full Apsd @ T (both row-major and col-major); "
                        "Aineq_red=Aineq@T; qred=T^T qfull (q=-e_0 full; qred has single nonzero). "
                        "bpsd/bineq are unchanged by reduction (identical file hashes to full). "
                        "T is exact rational with denominators in {1,2,4,8}; 8T integer satisfies "
                        "E793@(8T)=0 exactly; free-column submatrix T[free_cols,:]=I_4208."),
        },
        {
            "id": "A7_PRECISION_PROVENANCE",
            "severity": "informational",
            "summary": ("VQ_blocks_rowmajor.npz is float32 (identical sha256 to round-1 vq_blocks.npz); "
                        "VQ_full_Apsd_* and reduced are float64. Exact algebraic coefficients carry "
                        "sqrt(2)/sqrt(10) factors; this model is a float64/float32 image, NOT an "
                        "exact rational certificate. For exact rational certificates use the planned "
                        "VQ_exact_rational_* / round1 w03 integer basis (not in this export)."),
        },
    ]

    # write results
    audit = jval(audit)
    (OUT / "INTERFACE_AUDIT.json").write_text(json.dumps(audit, indent=2))
    (OUT / "audit_log.txt").write_text("\n".join(LOG) + "\n")
    log("=== GATES ===")
    for k, v in audit["gates"].items():
        log(" ", k, v)
    log("elapsed", audit["snapshot_stability"]["elapsed_sec"])
    return audit


if __name__ == "__main__":
    a = main()
    ok = a["gates"]["ALL_CRITICAL_CHECKS_PASS"]
    sys.exit(0 if ok else 1)
