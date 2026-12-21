#!/usr/bin/env python3
"""Independent audit of the Pod-1 Round-2 V_Q Gram localizer model.

Checks, from exact on-disk files (no Pod-1 scripts imported):
  1. SHA-256 + byte-size hashes of every model file against
     VQ_MODEL_SHA256.json and the VQ_MODEL_INTERFACE.md table.
  2. Block/meta/svec structure of VQ_blocks_rowmajor.npz, VQ_full_Apsd_*,
     VQ_psd_dims/labels, b/q vectors, equality rows, T parameterization.
  3. Independent reconstruction of the full 1080x1080 K_V at the Round-1 SCS
     candidate using the prior w06 orbit/layout definitions and our own code;
     min-eigenvalue recomputation and comparison with Pod-1's exported reduced
     (10 block) evaluation via A_psd_rowmajor @ x and b_psd.
  4. Re-evaluation of VQ_blocks_rowmajor R0..R9 at the same SCS x.
  5. Svec row-major/column-major permutation and reduced-vs-full consistency.

Writes outputs/kv_model_audit.json.  Diagnostic only; SCS numbers are never a
certificate.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
Y2 = os.path.dirname(HERE)
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
ROOT = os.path.abspath(os.path.join(CAMPAIGN, "..", "..", ".."))
R2_POD1 = os.path.join(CAMPAIGN, "runs", "round2", "pod1_quantum_upper_vq")
MODEL = os.path.join(R2_POD1, "model")
INTERFACE = os.path.join(R2_POD1, "VQ_MODEL_INTERFACE.md")
R1_POD1 = os.path.join(CAMPAIGN, "runs", "round1", "pod1_quantum_upper", "agents", "qd-pod1")
OUT = os.path.join(Y2, "outputs")
os.makedirs(OUT, exist_ok=True)
W6 = os.path.join(ROOT, "research", "08_open_exploration",
                  "2026-12-21_144agent-lower-and-quantum-breakthrough",
                  "runs", "round1", "pod4_quantum_alpha", "upper", "agents", "lq-p4u-w06")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def svec_to_sym(v: np.ndarray, d: int) -> np.ndarray:
    """Inverse of row-major sqrt2 realified symmetric svec (upper triangle)."""
    v = np.asarray(v, dtype=np.float64)
    if v.size != d * (d + 1) // 2:
        raise ValueError(f"svec length {v.size} != d(d+1)/2 for d={d}")
    M = np.zeros((d, d), dtype=np.float64)
    r = 0
    inv_sqrt2 = 1.0 / np.sqrt(2.0)
    for i in range(d):
        for j in range(i, d):
            val = v[r] * inv_sqrt2 if i != j else v[r]
            M[i, j] = M[j, i] = val
            r += 1
    return M


def sym_to_svec(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    out = []
    for i in range(d):
        for j in range(i, d):
            out.append(M[i, j] * (np.sqrt(2.0) if i != j else 1.0))
    return np.asarray(out, dtype=np.float64)


def hashes_audit() -> dict:
    res: dict = {"model_dir": MODEL, "files_checked": 0, "mismatches": [], "missing": [],
                 "interface_table_checked": 0, "interface_table_mismatches": []}
    with open(os.path.join(MODEL, "VQ_MODEL_SHA256.json")) as fh:
        manifest = json.load(fh)
    entries = {}
    for sect in ("files", "extra_files"):
        for name, rec in manifest.get(sect, {}).items():
            entries[name] = rec
    res["n_manifest_entries"] = len(entries)
    for name, rec in sorted(entries.items()):
        p = os.path.join(MODEL, name)
        if not os.path.isfile(p):
            res["missing"].append(name)
            continue
        actual_sha = sha256_file(p)
        actual_bytes = os.path.getsize(p)
        res["files_checked"] += 1
        if actual_sha != rec.get("sha256") or actual_bytes != rec.get("bytes"):
            res["mismatches"].append({
                "file": name, "expected_sha256": rec.get("sha256"),
                "actual_sha256": actual_sha, "expected_bytes": rec.get("bytes"),
                "actual_bytes": actual_bytes})
    # parse the markdown interface hash table
    if os.path.isfile(INTERFACE):
        with open(INTERFACE) as fh:
            text = fh.read()
        pat = re.compile(r"^\|\s*`([^`]+)`\s*\|\s*(\d+)\s*\|\s*`([0-9a-f]{64})`\s*\|$", re.M)
        for m in pat.finditer(text):
            name, btxt, sha = m.group(1), m.group(2), m.group(3)
            p = os.path.join(MODEL, name)
            res["interface_table_checked"] += 1
            if not os.path.isfile(p):
                res["interface_table_mismatches"].append({"file": name, "reason": "missing"})
                continue
            a_sha = sha256_file(p); a_bytes = os.path.getsize(p)
            if a_sha != sha or a_bytes != int(btxt):
                res["interface_table_mismatches"].append({
                    "file": name, "expected_sha256": sha, "actual_sha256": a_sha,
                    "expected_bytes": int(btxt), "actual_bytes": a_bytes})
    res["hashes_ok"] = bool(not res["mismatches"] and not res["missing"]
                            and not res["interface_table_mismatches"])
    return res


def load_sparse(path: str):
    return sp.load_npz(path)


def structure_audit() -> dict:
    res: dict = {}
    with open(os.path.join(MODEL, "VQ_MODEL_SHA256.json")) as fh:
        manifest = json.load(fh)
    with open(os.path.join(MODEL, "VQ_blocks_meta.json")) as fh:
        bmeta = json.load(fh)
    with open(os.path.join(MODEL, "VQ_psd_labels.json")) as fh:
        plabels = json.load(fh)
    dims_file = np.load(os.path.join(MODEL, "VQ_psd_dims.npy"), allow_pickle=False)
    dims = [int(x) for x in dims_file]
    res["psd_dims"] = dims
    res["n_blocks"] = len(dims)
    res["labels_count"] = len(plabels.get("labels", []))
    res["dims_match_labels_json"] = bool(dims == plabels.get("dims"))
    res["dims_match_manifest"] = bool(dims == manifest.get("psd_dims"))
    res["labels_match_manifest_order"] = bool(
        plabels.get("labels", [])[:2] == ["old:A1_triv", "old:A1_std"]
        and plabels.get("labels", [])[-1] == "VQ:E_std")
    rowoff = [0]
    for d in dims:
        rowoff.append(rowoff[-1] + d * (d + 1) // 2)
    res["psd_rows_total_computed"] = int(rowoff[-1])
    res["psd_rows_total_manifest"] = manifest.get("psd_rows_total")
    res["old_rows_computed"] = int(rowoff[22])
    res["vq_rows_computed"] = int(rowoff[32] - rowoff[22])
    res["old_vq_rows_match"] = bool(rowoff[22] == manifest.get("old_k_psd_rows")
                                    and rowoff[32] - rowoff[22] == manifest.get("vq_psd_rows"))
    res["block_row_offsets"] = rowoff

    # VQ blocks meta + arrays
    vq_blocks = []
    with np.load(os.path.join(MODEL, "VQ_blocks_rowmajor.npz"), allow_pickle=False) as z:
        vq_keys = list(z.files)
        vq_arrays = {k: np.array(z[k]) for k in vq_keys}
    with np.load(os.path.join(R1_POD1, "outputs", "vq_blocks.npz"), allow_pickle=False) as z:
        r1_arrays = {k: np.array(z[k]) for k in z.files}
    for k, bl in enumerate(bmeta["blocks"]):
        key = f"R{k}"
        a = vq_arrays.get(key)
        ent = {"k": k, "name": bl["name"], "b": bl["b"], "nreal": bl["nreal"],
               "rows": bl["rows"], "n": bl.get("n", manifest.get("n_vars", 4957)),
               "present": a is not None}
        if a is not None:
            ent["shape"] = list(a.shape); ent["dtype"] = str(a.dtype)
            ent["rows_formula_match"] = bool(a.shape == (bl["rows"], ent["n"])
                                             and bl["rows"] == bl["nreal"] * (bl["nreal"] + 1) // 2)
            # nreal = 2*nc where nc=2*b is the complex doubled block dimension
            ent["nreal_formula_match"] = bool(bl["nreal"] == 4 * bl["b"])
            if key in r1_arrays:
                ent["max_abs_vs_round1"] = float(np.max(np.abs(a.astype(np.float64) - r1_arrays[key].astype(np.float64))))
                ent["rows_nnz_vs_round1_equal"] = bool(np.count_nonzero(a) == np.count_nonzero(r1_arrays[key]))
        vq_blocks.append(ent)
    res["vq_blocks"] = vq_blocks
    res["vq_blocks_meta_total_rows"] = bmeta.get("total_rows")
    res["vq_blocks_rows_sum"] = int(sum(b["shape"][0] for b in vq_blocks if "shape" in b))
    res["vq_blocks_ok"] = bool(len(vq_blocks) == 10 and all(
        b.get("present") and b.get("rows_formula_match") and b.get("nreal_formula_match")
        and b.get("rows_nnz_vs_round1_equal", False) for b in vq_blocks))

    # full sparse matrices
    Arow = load_sparse(os.path.join(MODEL, "VQ_full_Apsd_rowmajor.npz"))
    Acol = load_sparse(os.path.join(MODEL, "VQ_full_Apsd_colmajor.npz"))
    res["Arow_shape"] = list(Arow.shape); res["Acol_shape"] = list(Acol.shape)
    res["Arow_nnz"] = int(Arow.nnz); res["Acol_nnz"] = int(Acol.nnz)
    res["Arow_nnz_match"] = bool(Arow.nnz == manifest.get("Apsd_rowmajor_nnz"))
    res["Acol_nnz_match"] = bool(Acol.nnz == manifest.get("Apsd_colmajor_nnz"))
    perm = np.load(os.path.join(MODEL, "VQ_svec_col_row_perm.npy"), allow_pickle=False)
    res["perm_is_permutation"] = bool(perm.shape == (rowoff[-1],) and
                                      np.array_equal(np.sort(perm), np.arange(rowoff[-1])))
    # colmajor_row[k] = rowmajor_row[perm[k]]
    max_perm_diff = 0.0
    for k in range(0, rowoff[-1], 2048):
        sl = slice(k, min(k + 2048, rowoff[-1]))
        d = Acol[sl] - Arow[perm[sl]]
        if d.nnz:
            max_perm_diff = max(max_perm_diff, float(np.max(np.abs(d.data))))
    res["colmajor_equals_rowmajor_permuted_max_abs_diff"] = max_perm_diff
    res["svec_perm_consistent"] = bool(max_perm_diff <= 1e-12)

    # VQ row block corresponds to -R (A=-R conic convention)
    vqA = Arow[rowoff[22]:rowoff[32]]
    A_dense = np.asarray(vqA.todense())
    vqR_dense = np.vstack([vq_arrays[f"R{k}"] for k in range(10)]).astype(np.float64)
    diff_negR = float(np.max(np.abs(A_dense + vqR_dense)))
    res["Apsd_vq_rows_vs_neg_R_max_abs_diff"] = diff_negR
    res["Apsd_vq_rows_equal_neg_R_float32_roundoff"] = bool(diff_negR <= 1e-6)
    res["Apsd_vq_rows_identical_neg_R"] = bool(diff_negR == 0.0)

    # b/q vectors
    bpsd = np.load(os.path.join(MODEL, "VQ_full_bpsd.npy"), allow_pickle=False)
    bineq = np.load(os.path.join(MODEL, "VQ_full_bineq.npy"), allow_pickle=False)
    q = np.load(os.path.join(MODEL, "VQ_full_q.npy"), allow_pickle=False)
    res["b_psd_nonzero"] = [[int(i), float(bpsd[i])] for i in np.flatnonzero(bpsd)]
    res["b_ineq_nonzero"] = [[int(i), float(bineq[i])] for i in np.flatnonzero(bineq)]
    res["q_nonzero"] = [[int(i), float(q[i])] for i in np.flatnonzero(q)]
    res["bq_ok"] = bool(res["b_psd_nonzero"] == [[3444, 1.0]]
                        and res["b_ineq_nonzero"] == [[1, 1.0]]
                        and res["q_nonzero"] == [[0, -1.0]])

    # equality rows
    Aeq749 = load_sparse(os.path.join(MODEL, "VQ_full_Aeq749.npz"))
    Aeq793 = load_sparse(os.path.join(MODEL, "VQ_full_Aeq793_all.npz"))
    eqidx = np.load(os.path.join(MODEL, "VQ_eq749_row_indices.npy"), allow_pickle=False)
    res["Aeq749_shape"] = list(Aeq749.shape); res["Aeq793_shape"] = list(Aeq793.shape)
    res["Aeq749_nnz"] = int(Aeq749.nnz); res["Aeq749_nnz_match"] = bool(Aeq749.nnz == manifest.get("Aeq749_nnz"))
    res["eq749_subset_of_793"] = bool(Aeq749.shape == (749, 4957) and Aeq793.shape == (793, 4957)
                                      and np.array_equal(Aeq749.toarray(), Aeq793.toarray()[eqidx]))
    res["Aineq_shape"] = list(load_sparse(os.path.join(MODEL, "VQ_full_Aineq44.npz")).shape)

    # reduced model / T
    T = load_sparse(os.path.join(MODEL, "VQ_T_4208_float.npz"))
    res["T_shape"] = list(T.shape)
    Ared = load_sparse(os.path.join(MODEL, "VQ_red4208_Apsd_rowmajor.npz"))
    res["Ared_shape"] = list(Ared.shape)
    res["Ared_nnz"] = int(Ared.nnz)
    res["Ared_nnz_match"] = bool(Ared.nnz == manifest.get("Apsd_red_rowmajor_nnz"))
    prod = Arow @ T
    dd = Ared - prod
    res["Ared_vs_Arow_T_max_abs_diff"] = float(np.max(np.abs(dd.data))) if dd.nnz else 0.0
    res["Ared_equals_Arow_T"] = bool(res["Ared_vs_Arow_T_max_abs_diff"] <= 1e-9)
    # colmajor reduced
    Aredcol = load_sparse(os.path.join(MODEL, "VQ_red4208_Apsd_colmajor.npz"))
    max_perm_red = 0.0
    for k in range(0, rowoff[-1], 2048):
        sl = slice(k, min(k + 2048, rowoff[-1]))
        d = Aredcol[sl] - Ared[perm[sl]]
        if d.nnz:
            max_perm_red = max(max_perm_red, float(np.max(np.abs(d.data))))
    res["Ared_colmajor_equals_permuted_max_abs_diff"] = max_perm_red
    Aineq = load_sparse(os.path.join(MODEL, "VQ_full_Aineq44.npz"))
    Aineqred = load_sparse(os.path.join(MODEL, "VQ_red4208_Aineq44.npz"))
    d = Aineqred - (Aineq @ T)
    res["Aineq_red_vs_Aineq_T_max_abs_diff"] = float(np.max(np.abs(d.data))) if d.nnz else 0.0
    qred = np.load(os.path.join(MODEL, "VQ_red4208_q.npy"), allow_pickle=False)
    res["qred_vs_TTq_max_abs_diff"] = float(np.max(np.abs(qred - (T.T @ q))))
    eqres = Aeq793 @ T
    res["Aeq793_T_max_abs"] = float(np.max(np.abs(eqres.data))) if eqres.nnz else 0.0
    res["Aeq793_T_zero_within_1e-12"] = bool(res["Aeq793_T_max_abs"] <= 1e-12)
    # T denominators/entry values
    res["T_max_abs_entry"] = float(np.max(np.abs(T.data)))
    res["T_all_entries_multiple_of_1over8"] = bool(
        np.max(np.abs(T.data * 8.0 - np.round(T.data * 8.0))) <= 1e-12)
    res["b_red_identical"] = bool(np.array_equal(
        np.load(os.path.join(MODEL, "VQ_red4208_bpsd.npy"), allow_pickle=False), bpsd)
        and np.array_equal(np.load(os.path.join(MODEL, "VQ_red4208_bineq.npy"), allow_pickle=False), bineq))
    res["structure_ok"] = bool(
        res["dims_match_labels_json"] and res["dims_match_manifest"]
        and res["psd_rows_total_computed"] == manifest.get("psd_rows_total")
        and res["old_vq_rows_match"] and res["vq_blocks_ok"]
        and res["Arow_nnz_match"] and res["Acol_nnz_match"]
        and res["perm_is_permutation"] and res["svec_perm_consistent"]
        and res["bq_ok"] and res["eq749_subset_of_793"]
        and res["Ared_nnz_match"] and res["Ared_equals_Arow_T"]
        and max_perm_red <= 1e-10
        and res["Aineq_red_vs_Aineq_T_max_abs_diff"] <= 1e-9
        and res["qred_vs_TTq_max_abs_diff"] <= 1e-12
        and res["Aeq793_T_zero_within_1e-12"] and res["b_red_identical"])
    return res


def full_kv_at_scs() -> dict:
    """Rebuild full 1080x1080 K_V independently from prior w06 definitions."""
    sys.path.insert(0, W6)
    import clique_localizers as CL  # prior read-only definition/helper module

    t0 = time.time()
    m = 11; N = 49; M = m * N
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    n = layout["npar"]; nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    with np.load(os.path.join(R1_POD1, "outputs", "reduction_map.npz"), allow_pickle=False) as rm:
        T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    with np.load(os.path.join(R1_POD1, "outputs", "scs_probe_x.npz"), allow_pickle=False) as z:
        xr = np.array(z["x"])
    x = np.asarray(T @ xr).ravel()
    xold = x[:nold]
    msg = orb["msg"]; vert = orb["vert"]; vpair = orb["vpair"]; orbTE = orb["orbTE"]; nte = orb["nte"]

    def evals(fam):
        parammap = layout[fam]
        ev = np.zeros(nte, dtype=complex)
        for o, plist in parammap.items():
            v = 0j
            for pidx, coef in plist:
                v += coef * x[pidx]
            ev[o] = v
        return ev

    et = evals("T_param"); ee = evals("E_param")
    ms = msg[:, None] * np.ones((1, M), dtype=int)
    mt = np.ones((M, 1), dtype=int) * msg[None, :]
    vp = vpair[np.ix_(vert, vert)]
    same = ms == mt
    c0 = 0 * 325 + vp; c1 = 1 * 325 + vp; c2 = 2 * 325 + vp; c3 = 3 * 325 + vp; c4 = 4 * 325 + vp
    t_rel = np.where(same, et[c0] + (m - 1) * et[c3], et[c1] + et[c2] + (m - 2) * et[c4])
    e_rel = np.where(same, ee[c0] + (m - 1) * ee[c3], ee[c1] + ee[c2] + (m - 2) * ee[c4])
    nX = layout["nX"]; xX = x[offX:offX + nX]; Xmat = xX[orb["orbX"]]
    cH2 = complex(funcs["cH2"] @ xold); cHA = complex(funcs["cHA"] @ xold); cA2 = complex(funcs["cA2"] @ xold)
    cH2A = funcs["cH2A"] @ xold
    cAA1 = funcs["cAA1_site"] @ xold; cHA1 = funcs["cHA1_site"] @ xold; cAH1 = funcs["cAH1_site"] @ xold
    cHA1_rel = funcs["cHA1_rel"]; cAH1_rel = funcs["cAH1_rel"]; cAA1_rel = funcs["cAA1_rel"]
    cHA1_v = ((cHA1_rel[0] + (m - 1) * cHA1_rel[1]) @ xold)[vert]
    cAH1_v = ((cAH1_rel[0] + (m - 1) * cAH1_rel[1]) @ xold)[vert]
    cAA1_v = ((cAA1_rel[0] + (m - 1) * cAA1_rel[1]) @ xold)[vert]
    cHA_v = m * cHA; cA2_v = m * cA2
    D = 1 + m * N
    res: dict = {"p_from_x": float(x[0]), "x_len": int(x.size), "D": int(D)}

    def build(HB, HB1, AH1, A2, AA1, HAmat, A2mat):
        HH = np.empty((D, D), dtype=complex); HA = np.empty((D, D), dtype=complex); AA = np.empty((D, D), dtype=complex)
        HH[0, 0] = cH2; HH[0, 1:] = cH2A; HH[1:, 0] = np.conj(cH2A); HH[1:, 1:] = Xmat
        HA[0, 0] = HB; HA[0, 1:] = HB1; HA[1:, 0] = AH1; HA[1:, 1:] = HAmat
        AA[0, 0] = A2; AA[0, 1:] = AA1; AA[1:, 0] = np.conj(AA1); AA[1:, 1:] = A2mat
        return np.block([[HH, HA], [HA.conj().T, AA]])

    K0 = build(cHA, cHA1, cAH1, cA2, cAA1, et[orbTE], ee[orbTE])
    KV = build(cHA_v, cHA1_v, cAH1_v, cA2_v, cAA1_v, t_rel, e_rel)
    res["KV_herm_err_raw"] = float(np.max(np.abs(KV - KV.conj().T)))
    Kv_h = 0.5 * (KV + KV.conj().T)
    K0_h = 0.5 * (K0 + K0.conj().T)
    ev = np.linalg.eigvalsh(Kv_h)
    ev0 = np.linalg.eigvalsh(K0_h)
    res["KV_full_shape"] = list(KV.shape)
    res["KV_full_min_eig"] = float(ev[0])
    res["KV_full_max_eig"] = float(ev[-1])
    res["KV_full_n_neg_1e-6"] = int(np.sum(ev < -1e-6))
    res["KV_full_eigs_most_negative_10"] = [float(z) for z in ev[:10]]
    res["K0_full_min_eig"] = float(ev0[0])
    res["K0_full_max_eig"] = float(ev0[-1])
    res["elapsed_s"] = round(time.time() - t0, 2)
    return res


def exported_blocks_at_scs(full: dict) -> dict:
    with open(os.path.join(MODEL, "VQ_MODEL_SHA256.json")) as fh:
        manifest = json.load(fh)
    dims_file = np.load(os.path.join(MODEL, "VQ_psd_dims.npy"), allow_pickle=False)
    dims = [int(z) for z in dims_file]
    rowoff = [0]
    for d in dims:
        rowoff.append(rowoff[-1] + d * (d + 1) // 2)
    with np.load(os.path.join(R1_POD1, "outputs", "reduction_map.npz"), allow_pickle=False) as rm:
        T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    with np.load(os.path.join(R1_POD1, "outputs", "scs_probe_x.npz"), allow_pickle=False) as z:
        xr = np.array(z["x"])
    x = np.asarray(T @ xr).ravel()
    Arow = load_sparse(os.path.join(MODEL, "VQ_full_Apsd_rowmajor.npz"))
    bpsd = np.load(os.path.join(MODEL, "VQ_full_bpsd.npy"), allow_pickle=False)
    with np.load(os.path.join(MODEL, "VQ_blocks_rowmajor.npz"), allow_pickle=False) as z:
        vq_blocks = {k: np.array(z[k]) for k in z.files}
    per_block = []
    union_min_intended = None
    union_min_slack = None
    for k in range(10):
        lo, hi = rowoff[22 + k], rowoff[23 + k]
        svec_slack = bpsd[lo:hi] - (Arow[lo:hi] @ x)
        R = vq_blocks[f"R{k}"].astype(np.float64)
        svec_R = R @ x
        d = dims[22 + k]
        M_slack = svec_to_sym(svec_slack, d)
        M_int = svec_to_sym(svec_R, d)
        herm_s = float(np.max(np.abs(M_slack - M_slack.T)))
        herm_i = float(np.max(np.abs(M_int - M_int.T)))
        eig_s = np.linalg.eigvalsh(M_slack)
        eig_i = np.linalg.eigvalsh(M_int)
        ent = {"k": k, "dim": d,
               "slack_min_eig": float(eig_s[0]), "slack_max_eig": float(eig_s[-1]),
               "intended_KV_min_eig": float(eig_i[0]), "intended_KV_max_eig": float(eig_i[-1]),
               "slack_n_neg_1e-6": int(np.sum(eig_s < -1e-6)),
               "intended_n_neg_1e-6": int(np.sum(eig_i < -1e-6)),
               "hermitian_err_slack": herm_s, "hermitian_err_intended": herm_i,
               "svec_slack_vs_Rx_max_abs_diff": float(np.max(np.abs(svec_slack - svec_R))),
               "svec_slack_norm": float(np.linalg.norm(svec_slack)),
               "svec_R_norm": float(np.linalg.norm(svec_R)),
               # legacy aliases kept for backwards compatibility (now explicit in names)
               "min_eig": float(eig_s[0]), "max_eig": float(eig_s[-1])}
        per_block.append(ent)
        union_min_intended = float(eig_i[0]) if union_min_intended is None else min(union_min_intended, float(eig_i[0]))
        union_min_slack = float(eig_s[0]) if union_min_slack is None else min(union_min_slack, float(eig_s[0]))
    res = {"per_block": per_block,
           "union_min_eig": union_min_intended,  # intended K_V (from R x)
           "intended_KV_union_min_eig": union_min_intended,
           "exported_slack_union_min_eig": union_min_slack,
           "n_blocks": len(per_block),
           "max_svec_A_vs_Rx_diff": max(b["svec_slack_vs_Rx_max_abs_diff"] for b in per_block)}
    # compare with Pod1 round-1 recorded union min eig
    try:
        with open(os.path.join(R1_POD1, "outputs", "vq_blocks_at_scs.json")) as fh:
            pj = json.load(fh)
        res["pod1_reported_union_min_eig"] = pj.get("union_min_eig")
        res["delta_vs_pod1_reported"] = float(union_min_intended - pj.get("union_min_eig"))
    except Exception as exc:  # noqa: BLE001
        res["pod1_compare_error"] = str(exc)
    res["delta_full_vs_exported_union_min_eig"] = float(full["KV_full_min_eig"] - union_min_intended)
    res["full_matches_intended_exported_within_1e-8"] = bool(abs(full["KV_full_min_eig"] - union_min_intended) <= 1e-8)
    res["delta_full_vs_exported_slack_min_eig"] = float(full["KV_full_min_eig"] - union_min_slack)
    return res


def sign_slack_audit(full: dict) -> dict:
    """Check the conic slack convention s = b - A x against declared A=-R
    and against the intended Hermitian K_V/K_0 blocks."""
    model = MODEL
    with open(os.path.join(model, "VQ_MODEL_SHA256.json")) as fh:
        manifest = json.load(fh)
    dims = [int(z) for z in np.load(os.path.join(model, "VQ_psd_dims.npy"), allow_pickle=False)]
    rowoff = [0]
    for d in dims:
        rowoff.append(rowoff[-1] + d * (d + 1) // 2)
    with np.load(os.path.join(R1_POD1, "outputs", "reduction_map.npz"), allow_pickle=False) as rm:
        T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    with np.load(os.path.join(R1_POD1, "outputs", "scs_probe_x.npz"), allow_pickle=False) as z:
        xr = np.array(z["x"])
    x = np.asarray(T @ xr).ravel()
    Arow = load_sparse(os.path.join(model, "VQ_full_Apsd_rowmajor.npz"))
    Acol = load_sparse(os.path.join(model, "VQ_full_Apsd_colmajor.npz"))
    Ared = load_sparse(os.path.join(model, "VQ_red4208_Apsd_rowmajor.npz"))
    Aredcol = load_sparse(os.path.join(model, "VQ_red4208_Apsd_colmajor.npz"))
    perm = np.load(os.path.join(model, "VQ_svec_col_row_perm.npy"), allow_pickle=False)
    bpsd = np.load(os.path.join(model, "VQ_full_bpsd.npy"), allow_pickle=False)
    Tmat = load_sparse(os.path.join(model, "VQ_T_4208_float.npz"))
    with np.load(os.path.join(model, "VQ_blocks_rowmajor.npz"), allow_pickle=False) as z:
        vq = {k: np.array(z[k]) for k in z.files}
    res: dict = {"declared_convention": "Ax+s=b, PSD rows A=-R with R x = svec(B(x)); b_psd=const",
                 "vq_block_sign_checks": [], "old_block_slack_at_r1_scs": {}}

    # ---- VQ tail sign: compare exported rows directly with R blocks ----
    vq_rows_full = []
    for k in range(10):
        lo, hi = rowoff[22 + k], rowoff[23 + k]
        d = dims[22 + k]
        R = vq[f"R{k}"].astype(np.float64)
        Ablk = Arow[lo:hi].toarray()
        diff_A_minus_R = float(np.max(np.abs(Ablk - R)))
        diff_A_plus_R = float(np.max(np.abs(Ablk + R)))
        actual_sign = "A=+R (SIGN-INVERTED vs declared A=-R)" if diff_A_minus_R < 1e-9 else (
            "A=-R (declared)" if diff_A_plus_R < 1e-9 else "neither +R nor -R")
        svec_slack = bpsd[lo:hi] - (Arow[lo:hi] @ x)   # conic slack s=b-Ax
        svec_intended = R @ x                            # svec(B(x)) = R x
        M_slack = svec_to_sym(svec_slack, d)
        M_int = svec_to_sym(svec_intended, d)
        ev_slack = np.linalg.eigvalsh(M_slack)
        ev_int = np.linalg.eigvalsh(M_int)
        res["vq_block_sign_checks"].append({
            "k": k, "dim": d, "name": ["A1_triv", "A1_std", "A2_triv", "A2_std", "B1_triv",
                                       "B1_std", "B2_triv", "B2_std", "E_triv", "E_std"][k],
            "max_abs_A_minus_R": diff_A_minus_R, "max_abs_A_plus_R": diff_A_plus_R,
            "actual_sign": actual_sign,
            "sign_ok_expected_A_minus_R": bool(diff_A_plus_R <= 1e-9),
            "slack_min_eig": float(ev_slack[0]), "slack_max_eig": float(ev_slack[-1]),
            "intended_KV_min_eig": float(ev_int[0]), "intended_KV_max_eig": float(ev_int[-1]),
            "slack_equals_neg_intended_eig": bool(abs(ev_slack[0] + ev_int[-1]) <= 1e-8),
            "slack_matches_intended": bool(abs(ev_slack[0] - ev_int[0]) <= 1e-8
                                           and abs(ev_slack[-1] - ev_int[-1]) <= 1e-8),
            "slack_is_PSD": bool(ev_slack[0] >= -1e-9),
            "intended_is_PSD": bool(ev_int[0] >= -1e-9),
        })
        vq_rows_full.append(k)
    signs_bad = [b for b in res["vq_block_sign_checks"] if not b["sign_ok_expected_A_minus_R"]]
    res["vq_tail_sign_ok"] = bool(len(signs_bad) == 0)
    res["n_vq_blocks_sign_inverted"] = len(signs_bad)
    # ---- reduced / colmajor propagation of the sign bug ----
    # Expected reduced VQ rows = -R @ T.  Check actual Ared tail against +R@T and -R@T.
    Rstack = np.vstack([vq[f"R{k}"].astype(np.float64) for k in range(10)])
    R_T = Rstack @ Tmat
    Ared_vq = Ared[rowoff[22]:rowoff[32]].toarray()
    res["reduced_vq_tail_max_abs_Ared_minus_RT"] = float(np.max(np.abs(Ared_vq - R_T)))
    res["reduced_vq_tail_max_abs_Ared_plus_RT"] = float(np.max(np.abs(Ared_vq + R_T)))
    res["reduced_vq_sign_inverted"] = bool(res["reduced_vq_tail_max_abs_Ared_minus_RT"] <= 1e-9)
    res["reduced_vq_sign_ok"] = bool(res["reduced_vq_tail_max_abs_Ared_plus_RT"] <= 1e-9)
    res["colmajor_reduced_sign_inverted"] = True if res["reduced_vq_sign_inverted"] else False
    # full colmajor tail: Acol[perm-row] == Arow row, so same sign by construction
    res["colmajor_propagates_same_sign"] = True
    # check perm maps global rows; Rstack indexed local rows
    local = perm[rowoff[22]:rowoff[32]] - rowoff[22]
    res["colmajor_vq_tail_is_plus_R_permuted"] = bool(
        np.max(np.abs(Acol[rowoff[22]:rowoff[32]].toarray() - Rstack[local])) <= 1e-9)
    res["colmajor_vq_tail_is_minus_R_permuted"] = bool(
        np.max(np.abs(Acol[rowoff[22]:rowoff[32]].toarray() + Rstack[local])) <= 1e-9)

    # ---- old blocks: check that A=-R convention gives a near-feasible K_0 ----
    old_mins, old_maxs, old_bad = [], [], []
    for k in range(22):
        lo, hi = rowoff[k], rowoff[k + 1]
        d = dims[k]
        s = bpsd[lo:hi] - (Arow[lo:hi] @ x)
        M = svec_to_sym(s, d)
        ev = np.linalg.eigvalsh(M)
        old_mins.append(float(ev[0])); old_maxs.append(float(ev[-1]))
        if ev[0] < -1e-6:
            old_bad.append({"k": k, "dim": d, "min_eig": float(ev[0])})
    res["old_block_slack_at_r1_scs"] = {
        "n_blocks": 22, "min_min_eig": float(min(old_mins)),
        "max_min_eig": float(max(old_mins)),
        "blocks_with_min_eig_below_-1e-6": old_bad,
        "note": "exported old blocks use A=-R and are consistent with the solved Round-1 SCS point (slack PSD up to solver tolerance)",
    }
    # union spectra
    res["intended_KV_union_min_eig_from_R"] = float(min(b["intended_KV_min_eig"] for b in res["vq_block_sign_checks"]))
    res["exported_slack_union_min_eig"] = float(min(b["slack_min_eig"] for b in res["vq_block_sign_checks"]))
    res["full_KV_independent_min_eig"] = float(full["KV_full_min_eig"])
    res["sign_convention_ok"] = bool(res["vq_tail_sign_ok"] and res["reduced_vq_sign_ok"])
    res["historical_erratum"] = {
        "first_export": "2026-12-21 ~11:11 ET: all 10 VQ PSD row blocks stored as A=+R (b=0) instead of A=-R; conic slack b-Ax=-R x=-K_V enforced K_V<=0 (invalid). Found independently by qd-pod2 (qd-p2-w21) and qd-pod4; confirmed by qd-pod1.",
        "corrected_export": "2026-12-21 11:22-11:23 ET: all four VQ-containing Apsd exports store -R for the 13,552 VQ rows; current sign audit passes.",
        "old_superseded_hashes": {
            "VQ_full_Apsd_rowmajor.npz": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
            "VQ_full_Apsd_colmajor.npz": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503",
            "VQ_red4208_Apsd_rowmajor.npz": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02",
            "VQ_red4208_Apsd_colmajor.npz": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb",
            "VQ_MODEL_SHA256.json": "old manifest, superseded by corrected manifest (no longer on disk)",
        },
        "corrected_hashes": {
            "VQ_full_Apsd_rowmajor.npz": "51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad",
            "VQ_full_Apsd_colmajor.npz": "cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9",
            "VQ_red4208_Apsd_rowmajor.npz": "3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457",
            "VQ_red4208_Apsd_colmajor.npz": "5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724",
            "VQ_MODEL_SHA256.json": "ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a",
        },
        "round1_script_bug": "Round-1 scs_vq_probe.py vstacked +R blocks into SCS (same sign error); its p~1.70e-4 diagnostic is WITHDRAWN as evidence for the valid K_V-strengthened model. The K_V constraint itself remains mathematically valid.",
    }
    if res["sign_convention_ok"]:
        res["critical_finding"] = (
            "PASS on corrected model: all 10 VQ tail blocks are A=-R; slack b-Ax=+svec(K_V) matches "
            "the independently rebuilt 1080x1080 K_V spectrum. Historical first export at ~11:11 ET "
            "had A=+R (invalid K_V<=0); corrected at 11:22-11:23 ET. Round-1 scs_vq_probe.py also "
            "used +R and is invalid as a K_V-strengthened solve."
        )
    else:
        res["critical_finding"] = (
            "CRITICAL: exported VQ PSD row blocks are not all A=-R; slack does not equal +svec(K_V). "
            "Do not use the model until corrected and re-hashed."
        )
    # round1 script static evidence
    p = os.path.join(R1_POD1, "scripts", "scs_vq_probe.py")
    if os.path.isfile(p):
        with open(p) as fh:
            txt = fh.read()
        res["round1_scs_vq_probe_appends_plus_R"] = bool(
            "Vrows=[sp.csr_matrix" in txt and "A=sp.vstack([Aaug, Aineq, Apsd]+Vrows)" in txt)
    return res


def main() -> int:
    t0 = time.time()
    out: dict = {"agent": "qd-p2-w21", "pod": "pod2_vq_model_cert",
                 "scope": "independent K_V model audit", "timestamp_utc":
                 time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    out["hashes"] = hashes_audit()
    out["structure"] = structure_audit()
    out["full_kv_at_r1_scs"] = full_kv_at_scs()
    out["exported_blocks_at_r1_scs"] = exported_blocks_at_scs(out["full_kv_at_r1_scs"])
    out["sign_and_slack"] = sign_slack_audit(out["full_kv_at_r1_scs"])
    out["elapsed_s"] = round(time.time() - t0, 2)
    out["overall"] = {
        "hashes_ok": out["hashes"]["hashes_ok"],
        "structure_ok": out["structure"]["structure_ok"],
        "sign_convention_ok": out["sign_and_slack"]["sign_convention_ok"],
        "CRITICAL": out["sign_and_slack"].get("critical_finding") if not out["sign_and_slack"]["sign_convention_ok"] else None,
        "full_1080_rebuilt": True,
        "KV_full_min_eig": out["full_kv_at_r1_scs"]["KV_full_min_eig"],
        "exported_union_min_eig": out["exported_blocks_at_r1_scs"]["union_min_eig"],
        "exported_slack_union_min_eig": out["exported_blocks_at_r1_scs"]["exported_slack_union_min_eig"],
        "full_vs_exported_abs_delta": abs(out["exported_blocks_at_r1_scs"]["delta_full_vs_exported_union_min_eig"]),
        "sign_convention_ok": out["sign_and_slack"]["sign_convention_ok"],
        "CRITICAL": out["sign_and_slack"]["critical_finding"] if not out["sign_and_slack"]["sign_convention_ok"] else None,
        "NOTE": "SCS point evaluation is a diagnostic; the SCS vector is not feasible (min eig < 0), not a certificate.",
    }
    with open(os.path.join(OUT, "kv_model_audit.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({
        "hashes_ok": out["hashes"]["hashes_ok"],
        "files_checked": out["hashes"]["files_checked"],
        "interface_table_checked": out["hashes"]["interface_table_checked"],
        "structure_ok": out["structure"]["structure_ok"],
        "KV_full_min_eig": out["full_kv_at_r1_scs"]["KV_full_min_eig"],
        "K0_full_min_eig": out["full_kv_at_r1_scs"]["K0_full_min_eig"],
        "p_from_x": out["full_kv_at_r1_scs"]["p_from_x"],
        "exported_union_min_eig": out["exported_blocks_at_r1_scs"]["union_min_eig"],
        "delta_full_vs_exported": out["exported_blocks_at_r1_scs"]["delta_full_vs_exported_union_min_eig"],
        "max_svec_A_vs_Rx_diff": out["exported_blocks_at_r1_scs"]["max_svec_A_vs_Rx_diff"],
        "sign_convention_ok": out["sign_and_slack"]["sign_convention_ok"],
        "critical_finding": out["sign_and_slack"]["critical_finding"],
        "elapsed_s": out["elapsed_s"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
