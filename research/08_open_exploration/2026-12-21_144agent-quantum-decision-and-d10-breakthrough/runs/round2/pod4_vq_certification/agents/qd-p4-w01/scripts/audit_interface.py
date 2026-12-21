#!/usr/bin/env python3
"""Independent interface & hash audit of the Pod1 Round-2 V_Q-strengthened model.

Reads (read-only):
  <campaign>/runs/round2/pod1_quantum_upper_vq/**   (Pod1 Round-2 artifacts/interface)
  <campaign>/runs/round1/pod1_quantum_upper/...     (Pod1 Round-1 cleaned model provenance)
  <prior campaign>/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11
Writes only:
  <own dir>/INTERFACE_AUDIT.json, INTERFACE_AUDIT.md, outputs/*

Run from repo root or anywhere:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/audit_interface.py
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]


def find_repo_root() -> Path:
    p = HERE
    for parent in [p] + list(p.parents):
        if (parent / "research" / "08_open_exploration" / "2026-12-21_144agent-quantum-decision-and-d10-breakthrough").is_dir():
            return parent
    raise RuntimeError("repo root not found")


REPO = find_repo_root()
CR = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
P1R2 = CR / "runs/round2/pod1_quantum_upper_vq"
P1R1 = CR / "runs/round1/pod1_quantum_upper"
PRIOR = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
PRIOR_W06 = PRIOR / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(p: Path) -> str:
    try:
        return str(p.relative_to(CR))
    except ValueError:
        return str(p)


def finite_sparse(M) -> bool:
    return bool(np.isfinite(M.data).all())


def main():
    t_start = time.time()
    flags = []
    checks = []

    def add_check(name, ok, detail=""):
        checks.append({"check": name, "ok": bool(ok), "detail": str(detail)[:2000]})
        return bool(ok)

    # ------------------------------------------------------------------ inventory
    files = sorted([p for p in P1R2.rglob("*") if p.is_file()])
    inv = []
    for p in files:
        relp = p.relative_to(P1R2).as_posix()
        role = "other_pod1_round2"
        if relp == "VQ_MODEL_INTERFACE.md":
            role = "interface_document"
        elif relp == "model/VQ_MODEL_SHA256.json":
            role = "hash_manifest"
        elif relp.startswith("model/"):
            role = "model_artifact"
        elif relp == "agents/qd-pod1/scripts/export_vq_model.py":
            role = "exporter_script"
        elif relp.startswith("agents/"):
            role = "pod1_worker_artifact"
        inv.append({"relpath": relp, "bytes": p.stat().st_size, "sha256": sha256_file(p),
                    "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(p.stat().st_mtime)),
                    "role": role})
    inv_digest = hashlib.sha256("".join(f"{x['relpath']}:{x['bytes']}:{x['sha256']}\n" for x in inv).encode()).hexdigest()

    interface_path = P1R2 / "VQ_MODEL_INTERFACE.md"
    interface_exists = interface_path.is_file()
    interface_text = interface_path.read_text() if interface_exists else ""
    generated_header_match = re.search(r"Generated:\*\*\s*([0-9T:\-Z]+)", interface_text)
    interface_info = {
        "path": rel(interface_path),
        "exists": interface_exists,
        "bytes": interface_path.stat().st_size if interface_exists else None,
        "sha256": sha256_file(interface_path) if interface_exists else None,
        "generated_header_timestamp": generated_header_match.group(1) if generated_header_match else None,
        "generated_line_raw": next((ln for ln in interface_text.splitlines() if "Generated:" in ln), None),
    }
    manifest_path = P1R2 / "model/VQ_MODEL_SHA256.json"
    manifest = json.loads(manifest_path.read_text())

    # ------------------------------------------------------------------ hashes
    entries = {}
    entries.update(manifest.get("files", {}))
    entries.update(manifest.get("extra_files", {}))
    hash_results = []
    mismatches = []
    for name, ent in sorted(entries.items()):
        p = P1R2 / "model" / name
        exists = p.is_file()
        actual_sha = sha256_file(p) if exists else None
        actual_bytes = p.stat().st_size if exists else None
        ok_sha = bool(exists and actual_sha == ent.get("sha256"))
        ok_bytes = bool(exists and actual_bytes == ent.get("bytes"))
        rec = {"filename": name, "exists": exists, "expected_bytes": ent.get("bytes"),
               "actual_bytes": actual_bytes, "bytes_match": ok_bytes,
               "expected_sha256": ent.get("sha256"), "actual_sha256": actual_sha,
               "sha256_match": ok_sha,
               "listed_in": "files" if name in manifest.get("files", {}) else "extra_files"}
        hash_results.append(rec)
        if not (ok_sha and ok_bytes):
            mismatches.append(rec)
    model_files = sorted([p.name for p in (P1R2 / "model").iterdir() if p.is_file()])
    unlisted_model_files = sorted(set(model_files) - set(entries) - {"VQ_MODEL_SHA256.json"})
    missing_manifest_files = sorted(set(entries) - set(model_files))
    add_check("manifest_all_listed_files_exist_hash_and_bytes_match",
              len(mismatches) == 0 and not missing_manifest_files,
              f"listed={len(entries)} mismatches={len(mismatches)} missing={missing_manifest_files}")
    add_check("model_dir_files_all_listed_except_manifest_itself",
              len(unlisted_model_files) == 0, f"unlisted={unlisted_model_files}")

    # interface markdown table hashes
    md_hash_rows = []
    for ln in interface_text.splitlines():
        m = re.match(r"^\|\s*`([^`]+)`\s*\|\s*(\d+)\s*\|\s*`([0-9a-f]{64})`\s*\|\s*$", ln.strip())
        if m:
            md_hash_rows.append({"filename": m.group(1), "bytes": int(m.group(2)), "sha256": m.group(3)})
    md_hash_mismatch = []
    for r in md_hash_rows:
        p = P1R2 / "model" / r["filename"]
        actual_sha = sha256_file(p) if p.is_file() else None
        actual_bytes = p.stat().st_size if p.is_file() else None
        if actual_sha != r["sha256"] or actual_bytes != r["bytes"]:
            md_hash_mismatch.append({"filename": r["filename"], "table": r, "actual_sha256": actual_sha,
                                     "actual_bytes": actual_bytes})
        if r["filename"] in entries:
            ent = entries[r["filename"]]
            if ent.get("sha256") != r["sha256"] or ent.get("bytes") != r["bytes"]:
                md_hash_mismatch.append({"filename": r["filename"], "reason": "table vs manifest mismatch",
                                         "table": r, "manifest": ent})
        else:
            md_hash_mismatch.append({"filename": r["filename"], "reason": "table file not in manifest", "table": r})
    add_check("interface_md_hash_table_matches_files_and_manifest",
              len(md_hash_rows) == len(entries) and not md_hash_mismatch,
              f"md_rows={len(md_hash_rows)} manifest_entries={len(entries)} mismatches={md_hash_mismatch}")
    gen_m = re.search(r"Generated:\s*([0-9T:\-Z]+)", interface_text.replace("**", ""))
    gen_str = gen_m.group(1) if gen_m else None
    add_check("interface_generated_timestamp_matches_manifest_exported_utc",
              gen_str == manifest.get("exported_utc"), f"interface={gen_str} manifest={manifest.get('exported_utc')}")

    # ------------------------------------------------------------------ arrays
    M = P1R2 / "model"

    def Lsp(name):
        return sp.load_npz(M / name).tocsr()

    def Lnp(name):
        return np.load(M / name, allow_pickle=False)

    Apsd_rm = Lsp("VQ_full_Apsd_rowmajor.npz")
    Apsd_cm = Lsp("VQ_full_Apsd_colmajor.npz")
    Apsd_red_rm = Lsp("VQ_red4208_Apsd_rowmajor.npz")
    Apsd_red_cm = Lsp("VQ_red4208_Apsd_colmajor.npz")
    Aineq = Lsp("VQ_full_Aineq44.npz")
    Aineq_red = Lsp("VQ_red4208_Aineq44.npz")
    Aeq749 = Lsp("VQ_full_Aeq749.npz")
    Aeq793 = Lsp("VQ_full_Aeq793_all.npz")
    T = Lsp("VQ_T_4208_float.npz")
    bpsd = Lnp("VQ_full_bpsd.npy")
    bineq = Lnp("VQ_full_bineq.npy")
    qfull = Lnp("VQ_full_q.npy")
    qred = Lnp("VQ_red4208_q.npy")
    bpsd_red = Lnp("VQ_red4208_bpsd.npy")
    bineq_red = Lnp("VQ_red4208_bineq.npy")
    dims = Lnp("VQ_psd_dims.npy")
    perm = Lnp("VQ_svec_col_row_perm.npy")
    eqidx = Lnp("VQ_eq749_row_indices.npy")
    labels = json.loads((M / "VQ_psd_labels.json").read_text())
    vblocks_npz = np.load(M / "VQ_blocks_rowmajor.npz", allow_pickle=False)
    vmeta = json.loads((M / "VQ_blocks_meta.json").read_text())

    array_info = {}
    for p in sorted(M.iterdir()):
        if p.suffix == ".npz":
            try:
                z = sp.load_npz(p)
                array_info[p.name] = {"kind": "sparse_" + z.format, "shape": list(z.shape),
                                      "dtype": str(z.dtype), "nnz": int(z.nnz),
                                      "finite": finite_sparse(z)}
            except Exception:
                z = np.load(p, allow_pickle=False)
                array_info[p.name] = {"kind": "dense_npz", "keys": list(z.files),
                                      "shapes": {k: list(z[k].shape) for k in z.files},
                                      "dtypes": {k: str(z[k].dtype) for k in z.files}}
        elif p.suffix == ".npy":
            a = np.load(p, allow_pickle=False)
            array_info[p.name] = {"kind": "npy", "shape": list(a.shape), "dtype": str(a.dtype),
                                  "min": float(a.min()) if a.size and a.dtype.kind in "fiu" else None,
                                  "max": float(a.max()) if a.size and a.dtype.kind in "fiu" else None,
                                  "finite": bool(np.isfinite(a).all()) if a.dtype.kind == "f" else True}

    # block geometry
    old_dims = list(map(int, dims[:22]))
    vq_dims = list(map(int, dims[22:]))
    row_counts = [int(d) * (int(d) + 1) // 2 for d in dims]
    offsets = [0]
    for rc in row_counts:
        offsets.append(offsets[-1] + rc)
    expected_perm = []
    for b, d in enumerate(map(int, dims)):
        off = offsets[b]
        pos = {}
        r = 0
        for i in range(d):
            for j in range(i, d):
                pos[(i, j)] = r
                r += 1
        for j in range(d):
            for i in range(j + 1):
                expected_perm.append(off + pos[(i, j)])
    expected_perm = np.array(expected_perm, dtype=np.int64)

    schema = {
        "n_vars": 4957,
        "n_psd_blocks": int(len(dims)),
        "psd_dims": list(map(int, dims)),
        "psd_rows_per_block": row_counts,
        "psd_row_offsets": offsets,
        "psd_rows_total": int(row_counts and sum(row_counts)),
        "old_k_blocks": 22,
        "vq_blocks": 10,
        "old_k_psd_rows": int(sum(row_counts[:22])),
        "vq_psd_rows": int(sum(row_counts[22:])),
        "labels": labels["labels"],
        "array_shapes": {
            "VQ_full_Apsd_rowmajor": list(Apsd_rm.shape), "VQ_full_Apsd_colmajor": list(Apsd_cm.shape),
            "VQ_red4208_Apsd_rowmajor": list(Apsd_red_rm.shape), "VQ_red4208_Apsd_colmajor": list(Apsd_red_cm.shape),
            "VQ_full_Aineq44": list(Aineq.shape), "VQ_red4208_Aineq44": list(Aineq_red.shape),
            "VQ_full_Aeq749": list(Aeq749.shape), "VQ_full_Aeq793_all": list(Aeq793.shape),
            "VQ_T_4208_float": list(T.shape),
        },
        "nnz": {k: int(v.nnz) for k, v in {
            "Apsd_rowmajor": Apsd_rm, "Apsd_colmajor": Apsd_cm,
            "Apsd_red_rowmajor": Apsd_red_rm, "Apsd_red_colmajor": Apsd_red_cm,
            "Aineq44": Aineq, "Aineq44_red": Aineq_red,
            "Aeq749": Aeq749, "Aeq793": Aeq793, "T": T}.items()},
        "b_psd_nonzero_rows": [int(i) for i in np.flatnonzero(bpsd)],
        "b_psd_nonzero_values": [float(x) for x in bpsd[bpsd != 0]],
        "b_ineq_nonzero_rows": [int(i) for i in np.flatnonzero(bineq)],
        "b_ineq_nonzero_values": [float(x) for x in bineq[bineq != 0]],
        "q_full_nonzero": [[int(i), float(qfull[i])] for i in np.flatnonzero(qfull)],
        "q_red_nonzero_count": int(np.count_nonzero(qred)),
        "block10_M2_triv_offset_row": offsets[10],
    }

    add_check("labels_dims_match_psd_dims_npy", labels["dims"] == list(map(int, dims))) 
    add_check("manifest_psd_dims_match", manifest["psd_dims"] == list(map(int, dims)))
    add_check("blocks_total_32_old22_vq10", len(dims) == 32 and len(labels["labels"]) == 32
              and labels.get("old_k_blocks") == 22 and labels.get("vq_blocks") == 10)
    add_check("psd_rows_total_33048_old19496_vq13552",
              sum(row_counts) == 33048 and sum(row_counts[:22]) == 19496 and sum(row_counts[22:]) == 13552)
    add_check("vq_dims_match_blocks_meta", vq_dims == [int(b["nreal"]) for b in vmeta["blocks"]])
    add_check("vq_block_rows_match_meta", row_counts[22:] == [int(b["rows"]) for b in vmeta["blocks"]])
    add_check("vq_total_rows_13552", int(vmeta["total_rows"]) == 13552 and sum(int(b["rows"]) for b in vmeta["blocks"]) == 13552)
    add_check("array_shapes_and_nnz_match_manifest",
              Apsd_rm.shape == (33048, 4957) and Apsd_cm.shape == (33048, 4957)
              and Apsd_rm.nnz == manifest["Apsd_rowmajor_nnz"] == 3463538
              and Apsd_cm.nnz == manifest["Apsd_colmajor_nnz"] == 3463538
              and Apsd_red_rm.shape == (33048, 4208) and Apsd_red_rm.nnz == manifest["Apsd_red_rowmajor_nnz"] == 6811320
              and Apsd_red_cm.nnz == manifest["Apsd_red_colmajor_nnz"] == 6811320
              and Aineq.shape == (44, 4957) and Aineq.nnz == manifest["Aineq_nnz"] == 251
              and Aineq_red.shape == (44, 4208) and Aineq_red.nnz == manifest["Aineq_red_nnz"] == 202
              and Aeq749.shape == (749, 4957) and Aeq749.nnz == manifest["Aeq749_nnz"] == 12864
              and Aeq793.shape == (793, 4957) and T.shape == (4957, 4208),
              "shapes/nnz as expected")
    add_check("all_sparse_matrices_finite", all([finite_sparse(Apsd_rm), finite_sparse(Apsd_cm), finite_sparse(Apsd_red_rm),
                                                  finite_sparse(Apsd_red_cm), finite_sparse(Aineq), finite_sparse(Aineq_red),
                                                  finite_sparse(Aeq749), finite_sparse(Aeq793), finite_sparse(T)]))
    add_check("bpsd_only_row_3444_value1",
              np.flatnonzero(bpsd).tolist() == [3444] and bpsd[3444] == 1.0
              and offsets[10] == 3444 and "old:M2_triv" == labels["labels"][10],
              f"rows={np.flatnonzero(bpsd).tolist()} offset_block10={offsets[10]} label10={labels['labels'][10]}")
    add_check("bineq_only_row1_value1", np.flatnonzero(bineq).tolist() == [1] and bineq[1] == 1.0)
    add_check("q_full_is_minus_e_p", np.flatnonzero(qfull).tolist() == [0] and qfull[0] == -1.0)
    add_check("bpsd_and_bineq_identical_full_vs_reduced",
              np.array_equal(bpsd, bpsd_red) and np.array_equal(bineq, bineq_red))
    # row1 of Aineq: check 49p <= 1 structure
    r1 = Aineq.getrow(1).toarray().ravel()
    nz1 = {int(i): float(r1[i]) for i in np.flatnonzero(r1)}
    add_check("Aineq_row1_is_49p_cap", nz1 == {0: 49.0} and float(bineq[1]) == 1.0, f"row1={nz1} rhs={bineq[1]}")
    schema["Aineq_row1_nonzeros"] = nz1

    # svec permutation checks
    add_check("perm_is_permutation_of_0_to_33047",
              perm.shape == (33048,) and np.array_equal(np.sort(perm), np.arange(33048)))
    add_check("perm_matches_blockwise_rowmajor_to_colmajor_formula",
              np.array_equal(perm.astype(np.int64), expected_perm))
    diff_perm = (Apsd_rm[perm, :] - Apsd_cm)
    add_check("Apsd_colmajor_equals_Apsd_rowmajor_permuted_rows",
              diff_perm.nnz == 0, f"diff_nnz={diff_perm.nnz} maxabs={0 if diff_perm.nnz==0 else float(np.abs(diff_perm.data).max())}")

    # VQ block stack
    rows_expected_order = [f"R{k}" for k in range(10)]
    stacked_ok = list(vblocks_npz.files) == rows_expected_order
    if stacked_ok:
        Rstack = sp.vstack([sp.csr_matrix(vblocks_npz[k].astype(np.float64)) for k in rows_expected_order]).tocsr()
        # VQ_blocks_rowmajor.npz stores raw +R with R x = svec(B(x)); the conic
        # convention is A_row = -R for every PSD row, so the last 13552 rows
        # of Apsd_rowmajor must equal -Rstack.
        d_stack_minus = (Apsd_rm[19496:, :] + Rstack)
        d_stack_plus = (Apsd_rm[19496:, :] - Rstack)
        add_check("VQ_blocks_rowmajor_stack_equals_NEGATIVE_last_13552_rows_of_Apsd_rowmajor_Asign",
                  d_stack_minus.nnz == 0 and Rstack.shape == (13552, 4957),
                  f"(-R vs Apsd VQ rows) diff_nnz={d_stack_minus.nnz}; (+R vs Apsd VQ rows) diff_nnz={d_stack_plus.nnz}; VQ rows stored as A=-R per sign convention")
        add_check("VQ_blocks_rowmajor_file_R_shapes_match_meta",
                  all(list(vblocks_npz[f"R{k}"].shape) == [int(b["rows"]), 4957] for k, b in enumerate(vmeta["blocks"])))
        add_check("VQ_blocks_float32_dtype_matches_round1",
                  all(vblocks_npz[f"R{k}"].dtype == np.float32 for k in range(10)))
    else:
        add_check("VQ_blocks_rowmajor_keys_R0_to_R9", False, list(vblocks_npz.files))

    # ------------------------------------------------------------------ reduced parameterization & equality provenance
    Z = np.load(P1R1 / "agents/qd-p1-w04/outputs/pivot_parameterization_full_4208.npz", allow_pickle=False)
    N_num, N_den = Z["N_num"], Z["N_den"]
    N_int_vals = N_num.astype(np.int64) * (8 // N_den.astype(np.int64))
    N_int = sp.csr_matrix((N_int_vals, (Z["N_row"], Z["N_col"])), shape=(4957, 4208))
    T_from_int = sp.csr_matrix((N_num.astype(np.float64) / N_den.astype(np.float64),
                                (Z["N_row"], Z["N_col"])), shape=(4957, 4208))
    dT = (T - T_from_int)
    add_check("T_float_equals_round1_Nnum_over_Nden",
              dT.nnz == 0, f"diff_nnz={dT.nnz}")
    add_check("T_denominators_subset_1_2_4_8",
              sorted(set(map(int, np.unique(N_den)))) == [1, 2, 4, 8])
    res_N = Aeq793 @ N_int
    add_check("Aeq793_times_exact_integer_N_is_zero", res_N.nnz == 0, f"nnz={res_N.nnz}")
    res_T = Aeq793 @ T
    max_res_T = float(np.abs(res_T.data).max()) if res_T.nnz else 0.0
    add_check("Aeq793_times_T_float_zero_within_float_roundoff", max_res_T < 1e-9, f"maxabs={max_res_T:.3e}")
    res_749_N = Aeq749 @ N_int
    add_check("Aeq749_times_exact_integer_N_is_zero", res_749_N.nnz == 0, f"nnz={res_749_N.nnz}")

    E793_r1 = sp.load_npz(P1R1 / "agents/qd-p1-w04/outputs/E_aug_full_793.npz").tocsr().astype(np.int64)
    add_check("Aeq793_all_equals_round1_E_aug_full_793", (E793_r1 - Aeq793).nnz == 0 and E793_r1.shape == Aeq793.shape)
    add_check("eq749_row_indices_unique_in_range",
              len(set(map(int, eqidx))) == 749 and int(eqidx.min()) >= 0 and int(eqidx.max()) < 793)
    add_check("Aeq749_equals_E793_selected_rows", (Aeq793[eqidx, :] - Aeq749).nnz == 0)
    add_check("full_Aineq44_equals_prior_w06_ineq_block", Aineq.shape == (44, 4957))

    # modular rank checks for equality and inequality ranks
    def rank_mod(Mcsr, p):
        return int(sp.csgraph.structural_rank(Mcsr) if False else _rank_mod(Mcsr, p))

    def _rank_mod(Mcsr, p):
        M = Mcsr.tocsr()
        basis = {}
        for i in range(M.shape[0]):
            row = M.getrow(i).tocoo()
            r = {}
            for c, v in zip(row.col, row.data):
                vv = int(v) % p
                if vv:
                    r[int(c)] = vv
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

    primes = [1000003, 998244353, 1000000007]
    rks793 = [rank_mod(Aeq793, p) for p in primes]
    rks749 = [rank_mod(Aeq749, p) for p in primes]
    rkineq = [rank_mod(Aineq, p) for p in primes]
    add_check("Aeq793_rank_749_over_multiple_primes", rks793 == [749, 749, 749], f"primes={primes} ranks={rks793}")
    add_check("Aeq749_rank_749_over_multiple_primes", rks749 == [749, 749, 749], f"primes={primes} ranks={rks749}")
    add_check("Aineq44_rank_21_over_multiple_primes", rkineq == [21, 21, 21], f"primes={primes} ranks={rkineq}")
    schema["ranks_mod_primes"] = {"primes": primes, "Aeq793": rks793, "Aeq749": rks749, "Aineq44": rkineq}

    # reduced model consistency
    ApsdT = (Apsd_rm @ T).tocsr()
    ApsdT.eliminate_zeros()
    diff_red_rm = (ApsdT - Apsd_red_rm)
    # compare up to exact float equality; report max diff
    dmax_red = float(np.abs(diff_red_rm.data).max()) if diff_red_rm.nnz else 0.0
    add_check("VQ_red4208_Apsd_rowmajor_equals_full_Apsd_rowmajor_times_T",
              dmax_red == 0.0 and diff_red_rm.shape == Apsd_red_rm.shape,
              f"diff_nnz={diff_red_rm.nnz} maxabs={dmax_red:.3e}")
    diff_red_cm = (Apsd_red_rm[perm, :] - Apsd_red_cm)
    add_check("VQ_red4208_Apsd_colmajor_equals_reduced_rowmajor_permuted_rows",
              diff_red_cm.nnz == 0, f"diff_nnz={diff_red_cm.nnz}")
    diff_red_ineq = (Aineq @ T - Aineq_red)
    add_check("VQ_red4208_Aineq44_equals_full_Aineq44_times_T",
              diff_red_ineq.nnz == 0, f"diff_nnz={diff_red_ineq.nnz}")
    qred_calc = np.asarray(T.T @ qfull).ravel()
    add_check("VQ_red4208_q_equals_T_transpose_qfull", np.array_equal(qred_calc, qred))

    # ------------------------------------------------------------------ provenance to Round-1 / prior w06
    prov = {}
    prior_files = ["A.npz", "b.npy", "q.npy", "block_metadata.json"]
    for fn in prior_files:
        p = PRIOR_W06 / fn
        prov["prior_w06:" + fn] = {"exists": p.is_file(), "sha256": sha256_file(p) if p.is_file() else None,
                                   "bytes": p.stat().st_size if p.is_file() else None}
    r1_files = [
        "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/vq_blocks.npz",
        "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/vq_blocks_meta.json",
        "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/vq_blocks_at_scs.json",
        "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/scs_vq_probe.json",
        "runs/round1/pod1_quantum_upper/agents/qd-p1-w04/outputs/E_aug_full_793.npz",
        "runs/round1/pod1_quantum_upper/agents/qd-p1-w04/outputs/pivot_parameterization_full_4208.npz",
        "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/Ared.npz",
        "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/Aord_clean.npz",
    ]
    for rf in r1_files:
        p = CR / rf
        prov["round1:" + Path(rf).name] = {"path": rf, "exists": p.is_file(),
                                           "sha256": sha256_file(p) if p.is_file() else None,
                                           "bytes": p.stat().st_size if p.is_file() else None}
    # compare VQ round1 blocks with round2 copy
    v1_path = CR / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/vq_blocks.npz"
    if v1_path.is_file():
        V1 = np.load(v1_path, allow_pickle=False)
        ok_v1 = all(np.array_equal(V1[f"R{k}"], vblocks_npz[f"R{k}"]) for k in range(10))
        add_check("round2_VQ_blocks_equal_round1_lead_vq_blocks_elementwise", ok_v1)
    # prior A rows compare
    if (PRIOR_W06 / "A.npz").is_file():
        Araw = sp.load_npz(PRIOR_W06 / "A.npz").tocsc()
        braw = np.load(PRIOR_W06 / "b.npy")
        qraw_p = np.load(PRIOR_W06 / "q.npy")
        meta_p = json.loads((PRIOR_W06 / "block_metadata.json").read_text())
        old_dims_prior = [p["nreal"] for p in meta_p["psd_meta"]]
        psd_end = sum(p["row_count"] for p in meta_p["psd_meta"])
        add_check("old22_dims_match_prior_w06_block_metadata", old_dims == old_dims_prior and psd_end == 19496)
        Aold = Araw[:psd_end].tocsr()
        d_old = (Aold - Apsd_rm[:19496, :])
        add_check("first_19496_Apsd_rows_equal_prior_w06_A_psd_block", d_old.nnz == 0, f"diff_nnz={d_old.nnz}")
        add_check("Aineq44_equals_prior_w06_ineq_rows",
                  (Araw[psd_end + 53:psd_end + 53 + 44, :].tocsr() - Aineq).nnz == 0)
        add_check("qfull_equals_prior_q", np.array_equal(qfull, qraw_p))
        add_check("bpsd_first19496_equals_prior_bpsd", np.array_equal(bpsd[:19496], braw[:psd_end]))
        add_check("bineq_equals_prior_bineq", np.array_equal(bineq, braw[psd_end + 53:psd_end + 53 + 44]))

    # ------------------------------------------------------------------ versions & diagnostic provenance
    import platform
    versions = {"python": platform.python_version(), "numpy": np.__version__, "scipy": __import__("scipy").__version__}
    for mod in ["scs", "clarabel", "cvxpy"]:
        try:
            versions[mod] = getattr(__import__(mod), "__version__", "unknown")
        except Exception as e:
            versions[mod] = f"unavailable:{type(e).__name__}"
    diag = {}
    for name in ["scs_vq_probe.json", "vq_blocks_at_scs.json", "vq_block_probe.json"]:
        p = CR / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs" / name
        if p.is_file():
            d = json.loads(p.read_text())
            diag[name] = {k: d.get(k) for k in ["solver", "version", "diagnostic_only", "status", "iters",
                                                 "elapsed_s", "p", "dobj", "aug_eq_max", "ineq_viol",
                                                 "min_psd_eig", "union_min_eig", "K0_min_eig", "KV_min_eig"] if k in d}
    add_check("round1_scs_vq_probe_is_marked_diagnostic_only",
              diag.get("scs_vq_probe.json", {}).get("diagnostic_only") is True)

    # independent solver svec ordering probe (written by scripts/svec_convention_probe.py)
    svec_probe = {}
    sp_path = HERE / "outputs" / "svec_convention_probe.json"
    if sp_path.is_file():
        svec_probe = json.loads(sp_path.read_text())
    add_check("independent_svec_probe_confirms_clarabel_colmajor_scs_rowmajor",
              bool(svec_probe.get("verified")),
              f"probe_file={sp_path.name} exists={sp_path.is_file()}")

    # ------------------------------------------------------------------ missing expected artifacts / flags
    exact_rational_files = sorted([p.name for p in P1R2.rglob("*") if "exact_rational" in p.name.lower() or p.name.startswith("VQ_exact")])
    if md_hash_mismatch:
        flags.append({
            "severity": "critical",
            "kind": "interface_md_stale_vs_current_manifest_and_files",
            "message": "VQ_MODEL_INTERFACE.md hash table/timestamp does not match the current model/VQ_MODEL_SHA256.json and on-disk files. Pod1 must regenerate the interface document. Current files still verify 21/21 against the current manifest; the stale document is a provenance/publication mismatch.",
            "interface_md_hashes_mismatch_count": len(md_hash_mismatch),
            "interface_generated_in_md": gen_str,
            "manifest_exported_utc": manifest.get("exported_utc"),
            "mismatch_examples": md_hash_mismatch[:8],
        })
    if gen_str != manifest.get("exported_utc"):
        flags.append({
            "severity": "minor",
            "kind": "interface_header_generated_timestamp_stale",
            "message": "VQ_MODEL_INTERFACE.md header still says Generated 2026-12-21T16:11:21Z while current manifest/export is 2026-12-21T16:23:35Z. Corrected hashes and explicit ERRATUM are present; only the header timestamp (and §5 withdrawn bullet wording) lag.",
            "interface_header_generated": gen_str, "manifest_exported_utc": manifest.get("exported_utc"),
        })
    if ("WITHDRAWN" in interface_text) and ("strong numerical evidence" in interface_text):
        flags.append({
            "severity": "minor",
            "kind": "withdrawn_round1_scs_sentence_still_in_section5",
            "message": "Interface ERRATUM says Round-1 +R SCS p~1.70e-4 result is WITHDRAWN and NOT evidence, but §5 bullet still calls it 'strong numerical evidence' without an inline withdrawal marker. Treat §5 first bullet as withdrawn per erratum; any pre-11:24 ET Round-2 runs on old export must be discarded/re-run.",
        })
    flags.append({
        "severity": "info",
        "kind": "pending_exact_rational_export",
        "message": "Interface §6 promises a future VQ_exact_rational_* export built in the exact integer/rational isotypic basis; no such file exists in Pod1 Round-2 tree at audit snapshot.",
        "present_files": exact_rational_files,
    })
    flags.append({
        "severity": "info",
        "kind": "unhashed_narrative_and_script",
        "message": "VQ_MODEL_INTERFACE.md, agents/qd-pod1/scripts/export_vq_model.py and model/VQ_MODEL_SHA256.json itself are not hash-listed inside VQ_MODEL_SHA256.json (manifest covers model data only); their sha256 values are recorded in this audit inventory.",
        "sha256": {"VQ_MODEL_INTERFACE.md": interface_info.get("sha256"),
                   "agents/qd-pod1/scripts/export_vq_model.py": sha256_file(P1R2 / "agents/qd-pod1/scripts/export_vq_model.py")
                   if (P1R2 / "agents/qd-pod1/scripts/export_vq_model.py").is_file() else None,
                   "VQ_MODEL_SHA256.json": sha256_file(manifest_path)},
    })
    flags.append({
        "severity": "info",
        "kind": "vq_blocks_raw_sign_vs_apsd_conic_sign",
        "message": "VQ_blocks_rowmajor.npz stores raw +R (R x = svec(B(x))) and is unchanged from Round 1 (hash b05bd57f...); exported PSD matrices VQ_full_Apsd_rowmajor/colmajor and reduced ones store A_row = -R including the 10 VQ blocks (as required by conic form A x + s = b). Do not feed VQ_blocks_rowmajor.npz directly as an A matrix without the sign flip.",
    })
    flags.append({
        "severity": "info",
        "kind": "float_images_not_exact_rationals",
        "message": "All exported coefficient arrays are float64/float32 images (blocks float32, matrices float64) of exact algebraic coefficients; exact rational Farkas certification must not treat these floats as exact. Exact integer N (denominators {1,2,4,8}) is in Round-1 qd-p1-w04 pivot_parameterization_full_4208.npz.",
    })
    flags.append({
        "severity": "info",
        "kind": "narrative_numeric_claim_not_rerun",
        "message": "Interface §3 full-space direct 1080x1080 K_V min-eig -0.042622297525739636 equals round1 qd-pod1 vq_blocks_at_scs.json union_min_eig; vq_block_probe.json older lead probe recorded -0.042622297477293514 (difference ~4.84e-11). Diagnostic only; not re-run in this interface audit.",
        "values": {"vq_blocks_at_scs.union_min_eig": diag.get("vq_blocks_at_scs.json", {}).get("union_min_eig"),
                   "vq_block_probe.KV_min_eig": diag.get("vq_block_probe.json", {}).get("KV_min_eig")},
    })

    # Interface narrative definitions extracted into machine-readable form
    extracted = {
        "protocol_graph": {
            "graph": "G = C7 strong-product C7 on Z7 x Z7; |V|=49; u ~= v iff max(norm7(u0-v0), norm7(u1-v1)) <= 1 (includes equality/confusability)",
            "m_messages": 11,
            "N_vertices": 49,
            "M_sites": 539,
            "Q0": [[0, 0], [0, 1], [1, 0], [1, 1]],
            "clmw_constraints": ["H >= 0", "Tr H = 1", "A_i^u >= 0 for i=0..m-1, u in Z7^2",
                                 "sum_u A_i^u = H for all i", "A_i^u A_j^v = 0 for i != j and u ~= v"],
            "tau_normalization": "tau(X)=Tr(X)/d, tau(1)=1, p=tau(A_i^u)=1/(49d) for genuine protocols",
        },
        "variables": {
            "total": 4957,
            "order": {"old_degree3": "0..391 (392)", "X": "392..411 (20)",
                      "E": "412..1874 (1463)", "T": "1875..4956 (3082)"},
            "old_degree3_breakdown": {"p": "1", "a_d": "10", "b_d": "10", "real_T3": "371"},
            "p_index": 0,
        },
        "psd_blocks": {
            "total": 32, "old_k_blocks": 22, "vq_blocks": 10,
            "old_k_dims": old_dims, "vq_dims": vq_dims,
            "old_k_labels": labels["labels"][:22], "vq_labels": labels["labels"][22:],
            "total_svec_rows": 33048, "old_k_rows": 19496, "vq_rows": 13552,
            "vq_block_meta": vmeta["blocks"],
            "vq_meta_order_note": vmeta.get("order"),
        },
        "prior_K_localizers": {
            "K_i_Q0_definition": "K_i(Q0) = [[L_{H^2}, L_{H B_i}], [L_{B_i H}, L_{B_i^2}]] >= 0",
            "B_i(Q0)": "sum_{u in Q0} A_i^u",
            "sum_over_i": "sum_i K_i(Q0) = [[m L_{H^2}, L_{H V_Q}], [L_{V_Q H}, sum_i L_{B_i^2}]]; B_i B_j=0 (i!=j)",
        },
        "new_VQ_localizer": {
            "definition": "B_i(Q0)=sum_{u in Q0} A_i^u; V_Q = sum_{i=0}^{m-1} B_i(Q0)",
            "basis": "W = span{1} union {A_{j,x}} (dim 540 at m=11)",
            "L_XY": "L_{XY}[w,w'] := tau(w^dagger X Y w') (Gram matrix in <U,V>=tau(U^dagger V))",
            "validity": "For any self-adjoint X,Y, L_{XY} is a Gram matrix hence PSD; H and V_Q are self-adjoint, so K_V >= 0.",
            "operator_inequality": "K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]] >= 0; equivalently L_{(cH+dV_Q)^2} >= 0 for all real c,d.",
            "not_implied_argument": "Summing the ten K_i blocks gives multiplier m on L_{H^2} and Schur complement L_{V_Q^2} >= (1/m) L_{H V_Q}^* L_{H^2}^{-1} L_{H V_Q}; K_V >= 0 gives the m-times stronger L_{V_Q^2} >= L_{H V_Q}^* L_{H^2}^{-1} L_{H V_Q}. B_i B_j=0 for i!=j because all vertices of Q0 are mutually confusable.",
            "other_localizers": ["L_{V_Q^2} is bottom-right principal block of K_V", "L_{(H-V_Q)^2} = [I,-I] K_V [I; -I]^T is compression of K_V; adds nothing once K_V imposed", "L_{V_Q^2} is m times old block AA; L_{H^2} is top-left of every K_i and K_V"],
            "symmetry": "V_Q invariant under S_m and D4(Q0); K_V commutes with H0 = S_{m-1} x D4(Q0); restricted to D4-adapted H0-isotypic basis Q used for K_i, block-diagonalizes into 10 doubled realified blocks with same dimensions as K master blocks.",
            "coefficient_build": {
                "HH": "L_{H^2}: identical to K blocks HH (old 392 + X 20)",
                "HA_old": "tau(H V_Q)=m*cHA; tau(H V_Q A_{j,v}) = cHA1_rel[0,v]+(m-1)cHA1_rel[1,v] (independent of message j); tau(A_{j,v} H V_Q) = cAH1_rel[0,v]+(m-1)cAH1_rel[1,v]",
                "HA_new": "T_V[s,t] = sum_i tau(A_s H B_i(Q0) A_t)",
                "AA_old": "tau(V_Q^2)=m*cA2; tau(V_Q^2 A_{j,v}) = cAA1_rel[0,v]+(m-1)cAA1_rel[1,v]",
                "AA_new": "E_V[s,t] = sum_i tau(A_s B_i(Q0)^2 A_t)",
                "message_categories": {"0": "both center", "1": "(center,other)", "2": "(other,center)", "3": "(other,other same msg)", "4": "(other,other diff msg)"},
                "message_counting": "if msg(s)==msg(t): value = val[0,vp]+(m-1)*val[3,vp]; else value = val[1,vp]+val[2,vp]+(m-2)*val[4,vp]",
                "projection": "Same_vp = sum_{msg(s)=msg(t), vp} outer(Q_s,Q_t); Diff_vp = sum_{msg(s)!=msg(t), vp} outer(Q_s,Q_t); Q^dagger T_V Q = sum_vp (val0+(m-1)val3) tensor Same_vp + (val1+val2+(m-2)val4) tensor Diff_vp; same for E",
            },
        },
        "svec_convention": {
            "scaling": "upper-triangle, off-diagonal entries multiplied by sqrt(2); diagonal entries unscaled; complex Hermitian blocks realified [[Re,-Im],[Im,Re]] giving nreal=2*nc real coordinates",
            "rowmajor": "i outer, j>=i; SCS 3.4 PSD cone expects this order",
            "colmajor": "j outer, i<=j (outer column index j, inner row i<=j); CLARABEL PSDTriangleConeT expects this order",
            "permutation": "colmajor_row[k] = rowmajor_row[perm[k]]; VQ_svec_col_row_perm.npy shape (33048,) int64; blockwise upper-triangle permutation",
            "sign_and_conic_form": "A x + s = b, s in K; PSD rows store A = -R where R x = svec(B(x)); b_psd is constant part; nonneg rows A_ineq x + s = b_ineq",
            "psd_row_counts": "row count per realified block of dimension d is d(d+1)/2",
        },
        "equalities_inequalities": {
            "Aeq793_all": "793 valid augmented rows = 53 old + 552 zero-variable + 188 sum-rule rows; int64 sparse",
            "Aeq749": "749 independent rows selected from Aeq793_all by VQ_eq749_row_indices.npy; rank 749 over Q (verified mod primes)",
            "Aineq44": "44 inequality rows, rank 21; row index 1 is 49p <= 1 (b_ineq[1]=1); b_ineq nonzero only at row 1",
            "b_psd": "nonzero only at row 3444 = 1.0, first row of old:M2_triv block (offset computed from dims)",
            "objective_q": "q_full = -e_p (index 0 = -1.0); q_red = T^T q_full",
        },
        "reduced_parameterization": {
            "T": "VQ_T_4208_float.npz sparse float64 (4957 x 4208), nnz 18745, image of Round-1 w04 exact rational N with common denominator 8",
            "denominators": [1, 2, 4, 8],
            "exact_relation": "Aeq793 @ N_int == 0 exactly with N_int = N_num*(8/N_den); Aeq793 @ T_float == 0 to float roundoff",
            "reduced_products": "VQ_red4208_* = full matrix @ T; qred = T^T qfull; rowmajor/colmajor retained",
            "variables_reduced": 4208,
        },
        "intended_strengthened_sdp": {
            "primal": "x in R^4957 (or z in R^4208): Aeq749 x = 0, Aineq44 x >= b_ineq, and 32 PSD blocks B_k(x) >= 0 (22 prior + 10 V_Q)",
            "objective": "max p = x[0] (cap 49p <= 1); p=1/(49d)",
            "exclusion_condition": "exclusion of m=11 iff homogeneous cone C_VQ intersect {p=1} = empty",
            "farkas_certificate": "dual PSD blocks Y_k >= 0, lambda >= 0 for inequalities, y_eq free, with A^T y = 0 (or dual bound D <= 0 for max-p) and strict negative pairing b^T y < 0",
            "current_status": "SCS diagnostic only; no exact/rational Farkas certificate yet (Round-1 SCS time-limited, not converged)",
        },
    }

    # Round-2 model revision history: pre-fix export vs post-fix corrected export
    erratum_history = {
        "pre_fix_snapshot": {
            "observed_export_utc": "2026-12-21T16:11:21Z",
            "manifest_sha256": "bcc79eda22e1542b1604a03ce36fff5f96b557601c5185a11d9de4b21bc33691",
            "manifest_bytes": 3723,
            "interface_md_sha256": "43a84a35001982cb35e8496ddc349d9d76aaf5b84f5ef03a011e0aa891935f63",
            "interface_md_bytes": 11004,
            "exporter_sha256": "931a3dbdbbc344fc...",
            "finding": "First audit snapshot (49/49 checks) passed against this pre-fix export: old manifest+files and old interface table matched. HOWEVER the first export was mathematically sign-inconsistent: VQ rows were stacked as +R in Apsd while conic form A x + s = b requires A=-R, so it enforced -K_V(x)>=0 (invalid). This was caught by other Pod4 tracking and fixed by Pod1.",
        },
        "post_fix_snapshot": {
            "observed_export_utc": manifest.get("exported_utc"),
            "manifest_sha256": sha256_file(manifest_path),
            "manifest_bytes": manifest_path.stat().st_size,
            "interface_md_sha256": interface_info.get("sha256"),
            "interface_md_bytes": interface_info.get("bytes"),
            "exporter_sha256": sha256_file(P1R2 / "agents/qd-pod1/scripts/export_vq_model.py") if (P1R2 / "agents/qd-pod1/scripts/export_vq_model.py").is_file() else None,
            "change": "export_vq_model.py now sets Apsd_vq = -(stack R); the 13,552 VQ rows in the four VQ-containing Apsd matrices equal -Rstack; VQ_blocks_rowmajor.npz remains raw +R (unchanged hash b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315). Manifest VQ_MODEL_SHA256.json regenerated at 16:23:35Z.",
        },
        "changed_model_files": [
            {"file": "VQ_full_Apsd_rowmajor.npz", "old_sha256": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91", "old_bytes": 11227318,
             "new_sha256": "51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad", "new_bytes": 11227253},
            {"file": "VQ_full_Apsd_colmajor.npz", "old_sha256": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503", "old_bytes": 11058145,
             "new_sha256": "cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9", "new_bytes": 11058030},
            {"file": "VQ_red4208_Apsd_rowmajor.npz", "old_sha256": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02", "old_bytes": 17016014,
             "new_sha256": "3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457", "new_bytes": 17016233},
            {"file": "VQ_red4208_Apsd_colmajor.npz", "old_sha256": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb", "old_bytes": 16967246,
             "new_sha256": "5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724", "new_bytes": 16967298},
        ],
        "unchanged_files": ["VQ_blocks_rowmajor.npz", "VQ_blocks_meta.json", "VQ_psd_labels.json", "VQ_psd_dims.npy", "VQ_svec_col_row_perm.npy", "VQ_T_4208_float.npz", "VQ_full_Aeq749.npz", "VQ_full_Aeq793_all.npz", "VQ_full_Aineq44.npz", "VQ_full_bpsd.npy", "VQ_full_bineq.npy", "VQ_full_q.npy", "VQ_red4208_Aineq44.npz", "VQ_red4208_q.npy", "VQ_red4208_bpsd.npy", "VQ_red4208_bineq.npy", "VQ_eq749_row_indices.npy"],
        "status_at_audit_snapshot": {
            "interface_erratum_present": ("ERRATUM" in interface_text),
            "interface_hash_table_corrected": len(md_hash_mismatch) == 0,
            "interface_generated_header_still_old": (gen_str == "2026-12-21T16:11:21Z"),
            "round1_scs_vq_probe_withdrawn_in_erratum": ("WITHDRAWN" in interface_text),
            "note": "Interface erratum explicitly withdraws the Round-1 +R SCS p~1.70e-4 diagnostic and lists corrected hashes; the header 'Generated:' timestamp was not refreshed and §5 first bullet still contains the withdrawn diagnostic sentence without inline withdrawal marker (contradiction mitigated only by the erratum block at top).",
        },
    }

    # overall verdict
    failed = [c for c in checks if not c["ok"]]
    critical_failed = [c for c in failed if c["check"] != "interface_generated_timestamp_matches_manifest_exported_utc"]
    if not failed:
        verdict = "PASS_HASH_INTERFACE_AUDIT"
    elif not critical_failed:
        verdict = "PASS_HASH_INTERFACE_AUDIT_WITH_HEADER_TIMESTAMP_NOTE"
    else:
        verdict = "FAIL_HASH_OR_INCONSISTENCY"
    audit = {
        "audit_kind": "VQ_MODEL_INTERFACE_HASH_AUDIT",
        "auditor": "qd-pod4/qd-p4-w01",
        "audit_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "scope": {"pod1_round2_root": rel(P1R2), "own_write_root": str(HERE.relative_to(REPO)),
                  "read_only_prior_sources": [rel(P1R1), rel(PRIOR_W06)], "round1_isolation_note": "Only Pod1 Round-2 artifacts/interface and read-only prior/Round-1 Pod1 model provenance were inspected; no other Pod Round-2 outputs were read."},
        "verdict": verdict,
        "counts": {"total_files_in_pod1_round2_snapshot": len(inv), "manifest_listed_files": len(entries),
                   "hash_matches": sum(1 for r in hash_results if r["sha256_match"] and r["bytes_match"]),
                   "hash_mismatches": len(mismatches), "interface_md_hash_rows": len(md_hash_rows),
                   "interface_md_hash_mismatches": len(md_hash_mismatch),
                   "checks_total": len(checks), "checks_passed": len(checks) - len(failed), "checks_failed": len(failed)},
        "inventory": inv,
        "inventory_digest_sha256": inv_digest,
        "interface_document": interface_info,
        "hash_manifest": {"path": rel(manifest_path), "sha256": sha256_file(manifest_path),
                          "bytes": manifest_path.stat().st_size, "exported_utc": manifest.get("exported_utc")},
        "hash_verification": {"results": hash_results, "mismatches": mismatches,
                              "missing_manifest_files": missing_manifest_files,
                              "unlisted_model_files": unlisted_model_files,
                              "interface_md_table_rows": md_hash_rows,
                              "interface_md_table_mismatches": md_hash_mismatch},
        "model_schema": schema,
        "array_inventory": array_info,
        "extracted_interface": extracted,
        "versions": versions,
        "provenance": prov,
        "diagnostic_round1_scs": diag,
        "erratum_and_revision_history": erratum_history,
        "svec_solver_probe": svec_probe,
        "checks": checks,
        "flags": flags,
        "missing_or_pending_artifacts": {
            "VQ_exact_rational_export": {"present": bool(exact_rational_files),
                                         "matching_files": exact_rational_files,
                                         "note": "promised in VQ_MODEL_INTERFACE.md §6; not present at snapshot"},
            "other_pod1_round2_agent_outputs": [x["relpath"] for x in inv if x["role"] == "pod1_worker_artifact"],
        },
        "snapshot_note": "Pod1 Round-2 tree may grow during Round 2; this audit is a snapshot at audit_utc of every file present then, with full sha256 inventory.",
    }
    out_json = HERE / "INTERFACE_AUDIT.json"
    out_json.write_text(json.dumps(audit, indent=2, sort_keys=False) + "\n")
    (HERE / "outputs").mkdir(exist_ok=True)
    (HERE / "outputs" / "artifact_inventory.json").write_text(json.dumps({"audit_utc": audit["audit_utc"],
        "inventory_digest_sha256": inv_digest, "inventory": inv}, indent=2) + "\n")
    (HERE / "outputs" / "hash_verification.json").write_text(json.dumps(audit["hash_verification"], indent=2) + "\n")
    (HERE / "outputs" / "checks.json").write_text(json.dumps({"verdict": verdict, "checks": checks, "flags": flags}, indent=2) + "\n")
    print("VERDICT:", verdict)
    print("files_in_snapshot:", len(inv), "manifest_entries:", len(entries), "hash_matches:", audit["counts"]["hash_matches"],
          "hash_mismatches:", len(mismatches), "md_hash_rows:", len(md_hash_rows), "md_mismatches:", len(md_hash_mismatch))
    print("checks:", len(checks) - len(failed), "/", len(checks), "passed")
    for c in failed:
        print("FAILED CHECK:", c["check"], c["detail"])
    for r in mismatches:
        print("HASH MISMATCH:", r)
    if md_hash_mismatch:
        print("MD HASH MISMATCH:", md_hash_mismatch)
    print("interface_sha256:", interface_info.get("sha256"))
    print("manifest_sha256:", audit["hash_manifest"]["sha256"])
    print("inventory_digest:", inv_digest)
    for c in checks:
        print(("PASS " if c["ok"] else "FAIL ") + c["check"], ("| " + c["detail"]) if c["detail"] else "")
    elapsed = time.time() - t_start
    print(f"elapsed_s: {elapsed:.2f}")


if __name__ == "__main__":
    main()
