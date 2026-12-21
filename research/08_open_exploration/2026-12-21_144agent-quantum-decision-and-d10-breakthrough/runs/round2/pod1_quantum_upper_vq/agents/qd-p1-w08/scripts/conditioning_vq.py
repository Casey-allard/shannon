#!/usr/bin/env python3
"""Round-2 w08: conditioning / scaling / structural diagnosis of the reduced VQ model.

Reads model/VQ_red4208_* (read-only) and writes outputs/vq_conditioning.json.
No solver run; pure matrix diagnostics (Ruiz-type equilibration respecting the PSD cone
only through diagonal congruence D S D).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp


HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
R2 = AGENT.parents[1]
MODEL = R2 / "model"
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def qstats(v):
    v = np.asarray(v, dtype=float)
    nz = v[v > 0]
    return {
        "min": float(v.min()), "max": float(v.max()),
        "min_nonzero": float(nz.min()) if nz.size else None,
        "quantiles_0_10_50_90_100": [float(x) for x in np.quantile(v, [0, 0.1, 0.5, 0.9, 1.0])],
        "max_min_ratio": float(v.max() / nz.min()) if nz.size else None,
    }


def main():
    t0 = time.perf_counter()
    dims = np.load(MODEL / "VQ_psd_dims.npy").astype(int)
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
    Apsd = sp.load_npz(MODEL / "VQ_red4208_Apsd_colmajor.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_red4208_Aineq44.npz").tocsr()
    bpsd = np.load(MODEL / "VQ_red4208_bpsd.npy")
    bineq = np.load(MODEL / "VQ_red4208_bineq.npy")
    qred = np.load(MODEL / "VQ_red4208_q.npy")
    nvar = Apsd.shape[1]
    rows_of = np.array([int(d) * (int(d) + 1) // 2 for d in dims])
    offs = np.concatenate([[0], np.cumsum(rows_of)])

    res = {
        "agent": "qd-p1-w08",
        "pod": "pod1_quantum_upper_vq",
        "round": 2,
        "task": "task-41",
        "model": "VQ_red4208 (z in R^4208; 22 prior + 10 VQ PSD blocks; column-major svec)",
        "rhs_and_obj": {
            "bpsd_nonzero": [[int(x), float(bpsd[x])] for x in np.nonzero(bpsd)[0]],
            "bineq_nonzero": [[int(x), float(bineq[x])] for x in np.nonzero(bineq)[0]],
            "qred_nonzero": [[int(x), float(qred[x])] for x in np.nonzero(qred)[0]],
        },
    }

    # ---------------- global stats ----------------
    A_all = sp.vstack([Aineq, Apsd], format="csr")
    Apsd.sum_duplicates(); Aineq.sum_duplicates(); A_all.sum_duplicates()
    rn = np.diff(Apsd.indptr)
    cn = np.asarray((Apsd != 0).sum(axis=0)).ravel()
    colnorm = np.sqrt(np.asarray(Apsd.multiply(Apsd).sum(axis=0)).ravel())
    rownorm = np.sqrt(np.asarray(Apsd.multiply(Apsd).sum(axis=1)).ravel())
    res["global"] = {
        "Apsd_shape": list(Apsd.shape),
        "Apsd_nnz": int(Apsd.nnz),
        "Apsd_explicit_zeros": int((Apsd.data == 0).sum()),
        "Apsd_density": float(Apsd.nnz / (Apsd.shape[0] * Apsd.shape[1])),
        "Aineq_shape": list(Aineq.shape),
        "Aineq_nnz": int(Aineq.nnz),
        "Apsd_zero_rows": int(np.sum(rn == 0)),
        "Apsd_rows": int(Apsd.shape[0]),
        "Apsd_active_rows": int(Apsd.shape[0] - np.sum(rn == 0)),
        "Apsd_zero_cols": int(np.sum(cn == 0)),
        "col_nnz": qstats(cn),
        "row_nnz_nonzero": qstats(rn[rn > 0]),
        "col_norm": qstats(colnorm),
        "row_norm_nonzero": qstats(rownorm[rownorm > 0]),
        "Aineq_row_norms": qstats(np.sqrt(np.asarray(Aineq.multiply(Aineq).sum(axis=1)).ravel())),
        "Aineq_col_norms": qstats(np.sqrt(np.asarray(Aineq.multiply(Aineq).sum(axis=0)).ravel())),
        "nnz_bytes_csc_estimate_MB": float((Apsd.nnz * 12 + Apsd.shape[1] * 4) / 1e6),
        "dense_KKT_nxn_plus_m": int(nvar + Apsd.shape[0] + Aineq.shape[0]),
        "dense_KKT_GB_if_dense": float((nvar + Apsd.shape[0] + Aineq.shape[0]) ** 2 * 8 / 1e9),
    }
    # column norm by original variable-family via T (map z column -> original free variable)
    try:
        with np.load(MODEL / "VQ_T_4208_float.npz") as zf:
            raw = {k: zf[k] for k in zf.files}
        Tmat = sp.csr_matrix((raw["data"], raw["indices"], raw["indptr"]), shape=tuple(int(v) for v in raw["shape"]))
        res["T_npz_keys"] = sorted(raw.keys())
        # find the original var index for each z (columns with single entry in row)
        Tcsr = Tmat.tocsr()
        col_orig = np.full(nvar, -1, dtype=int)
        for j in range(nvar):
            a, b2 = Tcsr.indptr[j], Tcsr.indptr[j + 1]
            if b2 - a == 1:
                col_orig[j] = int(Tcsr.indices[a])
        fam = np.full(nvar, "other", dtype=object)
        for nm, lo, hi in [("old", 0, 392), ("X", 392, 412), ("E", 412, 1875), ("T", 1875, 4957)]:
            fam[(col_orig >= lo) & (col_orig < hi)] = nm
        res["T_map"] = {
            "T_shape": list(Tmat.shape),
            "T_nnz": int(Tmat.nnz),
            "z_cols_identified_single_entry": int(np.sum(col_orig >= 0)),
            "family_counts": {nm: int(np.sum(fam == nm)) for nm in ("old", "X", "E", "T", "other")},
            "col_norm_by_family": {nm: qstats(colnorm[fam == nm]) for nm in ("old", "X", "E", "T", "other") if np.any(fam == nm)},
        }
    except Exception as exc:  # noqa: BLE001
        res["T_map_error"] = f"{type(exc).__name__}: {exc}"

    # ---------------- per-block structural scan ----------------
    blocks = []
    tri_col = []  # for column-major: order (j outer, i<=j)
    for k, (d, lab) in enumerate(zip(dims, labels)):
        d = int(d)
        cnt = d * (d + 1) // 2
        a, b2 = int(offs[k]), int(offs[k + 1])
        rk = rn[a:b2]
        active = rk > 0
        # diagonal rows in column-major: position of (i,i) is i*(i+1)//2 + i = i*(i+3)//2
        diag_pos = np.array([i * (i + 3) // 2 for i in range(d)])
        diag_active = active[diag_pos]
        diag_zero = int(np.sum(~diag_active))
        # used indices: those with an active entry in their column or row range
        used = set()
        # enumerate active entries positions -> convert to (i,j)
        pos = np.nonzero(active)[0]
        # quick convert: build mapping pos->(i,j) by loop over j (only up to d^2)
        p2ij = []
        for j in range(d):
            for i in range(j + 1):
                p2ij.append((i, j))
        for p in pos:
            i, j = p2ij[int(p)]
            used.add(i); used.add(j)
        unused = int(d - len(used))
        blocks.append({
            "k": int(k), "label": lab, "nreal": d, "svec_rows": int(cnt),
            "nnz": int(Apsd[a:b2].nnz),
            "nnz_per_active_row": float(Apsd[a:b2].nnz / max(1, int(active.sum()))),
            "active_rows": int(active.sum()),
            "zero_rows": int(cnt - active.sum()),
            "diag_zero_indices": diag_zero,
            "unused_indices": unused,
            "reduced_dim_if_remove_unused": int(d - unused),
            "reduced_svec_rows": int((d - unused) * (d - unused + 1) // 2),
        })
    res["blocks"] = blocks
    res["block_totals"] = {
        "n_blocks": len(blocks),
        "psd_rows": int(sum(b["svec_rows"] for b in blocks)),
        "active_rows": int(sum(b["active_rows"] for b in blocks)),
        "zero_rows": int(sum(b["zero_rows"] for b in blocks)),
        "unused_indices_total": int(sum(b["unused_indices"] for b in blocks)),
        "reduced_dim_sum": int(sum(b["reduced_dim_if_remove_unused"] for b in blocks)),
        "reduced_svec_rows_sum": int(sum(b["reduced_svec_rows"] for b in blocks)),
        "orig_dim_sum": int(sum(b["nreal"] for b in blocks)),
    }

    # ---------------- equilibration experiments ----------------
    # 1) column equilibration on PSD+ineq: z_j = y_j / c_j
    cn_all = np.sqrt(np.asarray(A_all.multiply(A_all).sum(axis=0)).ravel())
    c = 1.0 / np.maximum(cn_all, 1e-12)
    A_col = A_all @ sp.diags(c)
    Ac_psd = Apsd @ sp.diags(c)
    rn_col = np.diff(Ac_psd.tocsr().indptr)
    rown_col = np.sqrt(np.asarray(Ac_psd.multiply(Ac_psd).sum(axis=1)).ravel())
    cn_col = np.sqrt(np.asarray(Ac_psd.multiply(Ac_psd).sum(axis=0)).ravel())
    res["column_equilibration"] = {
        "definition": "z = diag(s) y with s_j = 1/||A_col_j||_2 over [Aineq; Apsd]",
        "col_norm_before": qstats(cn_all),
        "col_norm_after": qstats(cn_col),
        "row_norm_after_active": qstats(rown_col[rown_col > 0]),
        "s_min_max": [float(c.min()), float(c.max())],
        "max_abs_entry": float(abs(A_col).max()),
    }

    # 2) PSD diagonal-congruence row normalization (valid: S_k -> D_k S_k D_k)
    #    choose d_{k,i} so that the diagonal svec row (i,i) has typical norm 1.
    #    work on the column-equilibrated matrix Ac_psd; svec rows are per block col-major.
    diag_scale = np.ones(int(sum(dims)))
    idx_off = 0
    d_vec = {}
    rown_col_csr = np.asarray(Ac_psd.multiply(Ac_psd).sum(axis=1)).ravel()  # squared
    for k, (d, lab) in enumerate(zip(dims, labels)):
        d = int(d)
        a = int(offs[k])
        # diagonal (i,i) position in col-major: i*(i+3)//2
        diagpos = np.array([a + i * (i + 3) // 2 for i in range(d)])
        sq = rown_col_csr[diagpos]
        # scale factor for index i: target diag row norm 1 -> factor = 1/sqrt(sq) for d_i^2
        di = np.where(sq > 1e-24, 1.0 / np.sqrt(np.sqrt(np.maximum(sq, 1e-300))), 1.0)
        d_vec[lab] = [float(x) for x in di]
    # Apply congruence: svec row (i,j), i<=j gets d_i*d_j (in-place per block)
    # Build row multiplier array in col-major order
    row_mult = np.ones(Apsd.shape[0])
    for k, (d, lab) in enumerate(zip(dims, labels)):
        d = int(d)
        a = int(offs[k])
        di = np.array(d_vec[lab])
        r = a
        for j in range(d):
            for i in range(j + 1):
                row_mult[r] = di[i] * di[j]
                r += 1
    A_cong = sp.diags(row_mult) @ Ac_psd
    rn_cong = np.sqrt(np.asarray(A_cong.multiply(A_cong).sum(axis=1)).ravel())
    res["psd_diagonal_congruence"] = {
        "definition": "block congruence D_k S_k D_k; svec entry (i,j) scaled by d_i d_j; d_i chosen to make diagonal svec row norms 1 on column-equilibrated matrix",
        "d_min_max": [float(min(min(v) for v in d_vec.values())), float(max(max(v) for v in d_vec.values()))],
        "row_norm_before_active": qstats(rown_col[rown_col > 0]),
        "row_norm_after_active": qstats(rn_cong[rn_cong > 0]),
        "max_abs_entry": float(abs(A_cong).max()),
        "note": "generic per-row Ruiz is NOT cone-valid for PSD rows; only diagonal congruence is used here.",
    }

    # 3) linear inequality row normalization (valid positive row scalings)
    rn_ineq = np.sqrt(np.asarray(Aineq.multiply(Aineq).sum(axis=1)).ravel())
    res["ineq_row_scaling"] = {
        "row_norm_before": qstats(rn_ineq),
        "row_norm_after": "all 1 after dividing each row by its norm (valid positive scaling)",
    }

    res["elapsed_s"] = float(time.perf_counter() - t0)
    outp = OUT / "vq_conditioning.json"
    outp.write_text(json.dumps(res, indent=1, default=str))
    print("wrote", outp, "elapsed", res["elapsed_s"])
    print(json.dumps(res["global"], indent=1)[:1800])
    print(json.dumps(res["block_totals"], indent=1))


if __name__ == "__main__":
    main()
