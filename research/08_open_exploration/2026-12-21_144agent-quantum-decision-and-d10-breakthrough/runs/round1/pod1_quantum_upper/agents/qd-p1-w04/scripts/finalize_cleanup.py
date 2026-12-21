#!/usr/bin/env python3
"""Finalize qd-p1-w04 blocker-1 cleanup: explicit-zero removal, 552 zero
rows, derived sum-rule equalities, exact rational rank/RREF pivot
parameterization, and cleaned equality-eliminated reduced systems.

Run from anywhere:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/finalize_cleanup.py
"""
from __future__ import annotations
import sys, os, json, time, hashlib, math
from fractions import Fraction
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common_clean as CC

OUT = CC.OUT
EXPORT = CC.EXPORT
N_TOTAL = 4957
PSD_END = 19496
N_EQ_OLD = 53
N_INEQ = 44


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def nnz_stats(A) -> dict:
    data = np.asarray(A.data)
    nz = data[data != 0]
    return {
        "shape": [int(A.shape[0]), int(A.shape[1])],
        "stored_nnz": int(A.nnz),
        "true_nnz": int(len(nz)),
        "explicit_zeros": int(len(data) - len(nz)),
        "min_abs_nonzero": float(np.min(np.abs(nz))) if len(nz) else None,
    }


def pack_csc(prefix, M):
    """Safe (allow_pickle=False) representation of a CSC matrix in an npz."""
    M = M.tocsc()
    return {
        prefix + "_data": M.data,
        prefix + "_indices": M.indices.astype(np.int32),
        prefix + "_indptr": M.indptr.astype(np.int32),
        prefix + "_shape": np.array(M.shape, dtype=np.int64),
    }


def load_sumrule_candidates(CL, orb, layout):
    """Load saved candidate rows (recompute if missing)."""
    npz_path = OUT / "sumrule_candidates.npz"
    meta_path = OUT / "sumrule_candidates_meta.json"
    if not (npz_path.is_file() and meta_path.is_file()):
        zinfo = CC.zero_columns_info(CL, orb, layout)
        rows, labels, families, fam_counts = CC.build_sumrule_rows(CL, orb, layout, verbose=True)
        rr = []; cc = []; vv = []
        for i, row in enumerate(rows):
            for c, v in row.items():
                rr.append(i); cc.append(int(c)); vv.append(int(v))
        np.savez_compressed(npz_path, row=np.array(rr, dtype=np.int32),
                            col=np.array(cc, dtype=np.int32),
                            val=np.array(vv, dtype=np.int32),
                            shape=np.array([len(rows), N_TOTAL], dtype=np.int64))
        meta = {"n_rows": len(rows), "n_cols": N_TOTAL, "families": fam_counts,
                "labels": labels, "family": families, "zero_columns_info": zinfo}
        meta_path.write_text(json.dumps(meta, indent=1))
    meta = json.loads(meta_path.read_text())
    sr = np.load(npz_path)
    rows = [{} for _ in range(int(sr["shape"][0]))]
    for i, c, v in zip(sr["row"], sr["col"], sr["val"]):
        rows[int(i)][int(c)] = int(v)
    return rows, meta


def make_sparse_int(rows, ncols):
    rr = []; cc = []; vv = []
    for i, row in enumerate(rows):
        for c, v in row.items():
            if v != 0:
                rr.append(i); cc.append(int(c)); vv.append(int(v))
    return sp.csc_matrix((np.array(vv, dtype=np.int64),
                          (np.array(rr, dtype=np.int32), np.array(cc, dtype=np.int32))),
                         shape=(len(rows), ncols))


def parameterize(all_rows, ncols=N_TOTAL):
    """Exact RREF over Q -> pivot parameterization x = N y.

    Returns dict with piv (dict), pivot_cols, free_cols, N entries (row,col,num,den).
    Convention: rows c.x=0; RREF row for pivot p is x_p + sum_f R[p,f] x_f = 0
    so x_p = -sum_f R[p,f] x_f.  Free x_f = y_{j(f)}.
    """
    piv = CC.sparse_rref(all_rows, ncols)
    pcols = sorted(piv.keys())
    pset = set(pcols)
    free = [c for c in range(ncols) if c not in pset]
    fidx = {c: i for i, c in enumerate(free)}
    Nrow = []; Ncol = []; Nnum = []; Nden = []
    for j, f in enumerate(free):
        Nrow.append(f); Ncol.append(j); Nnum.append(1); Nden.append(1)
    for p in pcols:
        for c, val in piv[p].items():
            if c == p:
                continue
            assert c in fidx
            Nrow.append(p); Ncol.append(fidx[c])
            Nnum.append(-int(val.numerator)); Nden.append(int(val.denominator))
    return {
        "piv": piv, "pivot_cols": pcols, "free_cols": free,
        "N_row": np.array(Nrow, dtype=np.int32), "N_col": np.array(Ncol, dtype=np.int32),
        "N_num": np.array(Nnum, dtype=np.int64), "N_den": np.array(Nden, dtype=np.int64),
    }


def save_parameterization(par, path):
    np.savez_compressed(path,
        pivot_cols=np.array(par["pivot_cols"], dtype=np.int32),
        free_cols=np.array(par["free_cols"], dtype=np.int32),
        N_row=par["N_row"], N_col=par["N_col"], N_num=par["N_num"], N_den=par["N_den"])


def build_N_float(par):
    n = N_TOTAL
    nfree = len(par["free_cols"])
    return sp.csc_matrix(
        (par["N_num"].astype(np.float64) / par["N_den"].astype(np.float64),
         (par["N_row"], par["N_col"])), shape=(n, nfree))


def exact_null_residual(E_aug, par):
    """Check E_aug @ N = 0 exactly over Q using cleared denominators."""
    D = 1
    for d in sorted(set(int(x) for x in par["N_den"].tolist())):
        D = math.lcm(D, int(d))
    Nint = sp.csc_matrix(
        (par["N_num"] * (D // par["N_den"]), (par["N_row"], par["N_col"])),
        shape=(N_TOTAL, len(par["free_cols"])))
    P = E_aug.astype(np.int64) @ Nint
    mx = int(np.max(np.abs(P.data))) if P.nnz else 0
    return {"lcm_denominator": int(D), "max_abs_integer_residual": mx,
            "residual_nnz": int(P.nnz), "exact_zero": bool(mx == 0)}


def save_reduced(tag, par, A_psd, b_psd, A_ineq_clean, b_ineq, q):
    Nf = build_N_float(par)
    A_psd_red = (A_psd @ Nf).tocsc()
    A_psd_red.eliminate_zeros()
    A_ineq_red = (sp.csc_matrix(A_ineq_clean.astype(np.float64)) @ Nf).tocsc()
    A_ineq_red.eliminate_zeros()
    qred = np.asarray(Nf.T @ q).ravel()
    qred[np.abs(qred) < 0] = 0.0
    path = OUT / f"reduced_system_{tag}.npz"
    payload = {"b_psd": b_psd, "b_ineq": b_ineq, "q": qred}
    payload.update(pack_csc("A_psd", A_psd_red))
    payload.update(pack_csc("A_ineq", A_ineq_red))
    np.savez_compressed(path, **payload)
    absd = np.abs(A_psd_red.data)
    info = {
        "file": path.name,
        "n_free": int(len(par["free_cols"])),
        "rank_eliminated": int(len(par["pivot_cols"])),
        "A_psd_red_shape": [int(A_psd_red.shape[0]), int(A_psd_red.shape[1])],
        "A_psd_red_nnz": int(A_psd_red.nnz),
        "A_psd_red_min_abs_nonzero": float(np.min(absd)) if len(absd) else None,
        "A_psd_red_entries_lt_1e-12": int(np.sum(absd < 1e-12)),
        "A_psd_red_entries_lt_1e-10": int(np.sum(absd < 1e-10)),
        "A_ineq_red_shape": [int(A_ineq_red.shape[0]), int(A_ineq_red.shape[1])],
        "A_ineq_red_nnz": int(A_ineq_red.nnz),
        "A_ineq_red_rows_trivial_zero": [int(i) for i in range(A_ineq_red.shape[0])
                                         if A_ineq_red.getrow(i).nnz == 0 and b_ineq[i] == 0],
        "q_red_nnz": int(np.count_nonzero(qred)),
        "q_red_nonzero": [[int(i), float(v)] for i, v in enumerate(qred) if v != 0],
        "b_psd_nnz": int(np.count_nonzero(b_psd)),
        "b_ineq_nnz": int(np.count_nonzero(b_ineq)),
        "note": "A_psd_red = A_psd (source float64 svec rows) @ N_float; N is exact over Q. "
                "b_psd/b_ineq unchanged. Small entries are float64 images of algebraic coefficients / cancellations; "
                "no thresholding applied.",
    }
    return info


def main():
    t0 = time.time()
    CL, orb, layout = CC.build_model(11)
    # ---------- load source export & hashes ----------
    src_dir = EXPORT
    src_hash_record = json.loads((src_dir / "SHA256.json").read_text())["sha256"]
    src_hash_now = {}
    for fn in ["A.npz", "A_eq.npz", "A_ineq.npz", "b.npy", "b_eq.npy", "b_ineq.npy",
               "q.npy", "block_metadata.json", "variable_ordering.json",
               "block_coefficients_sparse.npz"]:
        src_hash_now[fn] = sha256_file(src_dir / fn)
    src_hash_match = {k: bool(src_hash_now[k] == src_hash_record.get(k)) for k in src_hash_now}

    A_src = sp.load_npz(src_dir / "A.npz").tocsc()
    Aeq_src = sp.load_npz(src_dir / "A_eq.npz").tocsc()
    Aineq_src = sp.load_npz(src_dir / "A_ineq.npz").tocsc()
    b = np.load(src_dir / "b.npy")
    beq = np.load(src_dir / "b_eq.npy")
    bineq = np.load(src_dir / "b_ineq.npy")
    q = np.load(src_dir / "q.npy")
    bm = json.loads((src_dir / "block_metadata.json").read_text())
    assert bm["psd_end_row"] == PSD_END
    assert bm["n_zero_rows"] == N_EQ_OLD and bm["n_nonneg_rows"] == N_INEQ
    assert Aeq_src.shape == (N_EQ_OLD, N_TOTAL) and Aineq_src.shape == (N_INEQ, N_TOTAL)
    assert A_src.shape == (PSD_END + N_EQ_OLD + N_INEQ, N_TOTAL)

    source_stats = {
        "A": nnz_stats(A_src),
        "A_eq": nnz_stats(Aeq_src),
        "A_ineq": nnz_stats(Aineq_src),
        "A_psd_rows": nnz_stats(A_src[:PSD_END, :]),
    }
    assert source_stats["A"]["stored_nnz"] == 749500
    assert source_stats["A"]["true_nnz"] == 269877
    assert source_stats["A_eq"]["stored_nnz"] == 262721
    assert source_stats["A_eq"]["true_nnz"] == 955
    assert source_stats["A_ineq"]["stored_nnz"] == 218108
    assert source_stats["A_ineq"]["true_nnz"] == 251
    assert source_stats["A_psd_rows"]["true_nnz"] == 268671
    assert source_stats["A_psd_rows"]["explicit_zeros"] == 0

    # ---------- cleaned matrices (drop all explicit zeros) ----------
    A_clean = A_src.copy(); A_clean.eliminate_zeros()
    Aeq_clean = Aeq_src.copy(); Aeq_clean.eliminate_zeros()
    Aineq_clean = Aineq_src.copy(); Aineq_clean.eliminate_zeros()
    # verify integer-valued linear rows
    for nm, M in (("A_eq", Aeq_clean), ("A_ineq", Aineq_clean)):
        md = M.data
        assert np.max(np.abs(md - np.rint(md))) < 1e-9
    # rebuild full A clean from source PSD rows + cleaned linear rows
    A_psd = A_src[:PSD_END, :].copy(); A_psd.eliminate_zeros()
    A_rebuilt = sp.vstack([A_psd, Aeq_clean, Aineq_clean], format="csc")
    assert A_rebuilt.shape == A_src.shape
    diff = (A_rebuilt - A_clean)
    assert diff.nnz == 0 or np.max(np.abs(diff.data)) < 1e-12
    clean_stats = {"A": nnz_stats(A_clean), "A_eq": nnz_stats(Aeq_clean),
                   "A_ineq": nnz_stats(Aineq_clean)}
    sp.save_npz(OUT / "clean_A.npz", A_clean, compressed=True)
    sp.save_npz(OUT / "clean_A_eq.npz", Aeq_clean, compressed=True)
    sp.save_npz(OUT / "clean_A_ineq.npz", Aineq_clean, compressed=True)
    np.save(OUT / "b.npy", b)
    np.save(OUT / "q.npy", q)
    np.save(OUT / "b_eq.npy", beq)
    np.save(OUT / "b_ineq.npy", bineq)

    # ---------- zero columns / rows ----------
    sumrows, smeta = load_sumrule_candidates(CL, orb, layout)
    zinfo = smeta["zero_columns_info"]
    assert zinfo["total_columns"] == 552
    zero_cols = [int(c) for c in zinfo["zero_columns_sorted"]]
    assert len(zero_cols) == 552
    # labels for zero rows
    e_cols_to_orbit = {}
    for o_str, cols in zinfo["E"]["orbit_to_parameter_columns"].items():
        for c in cols:
            e_cols_to_orbit.setdefault(int(c), []).append(int(o_str))
    t_cols_to_orbit = {}
    for o_str, cols in zinfo["T"]["orbit_to_parameter_columns"].items():
        for c in cols:
            t_cols_to_orbit.setdefault(int(c), []).append(int(o_str))
    zero_labels = []
    for c in zero_cols:
        if c in zinfo["X"]["parameter_columns"]:
            o = zinfo["X"]["orbit_ids"][zinfo["X"]["parameter_columns"].index(c)]
            zero_labels.append(f"zero_X:orbit={o}:col={c}")
        elif c in zinfo["E"]["parameter_columns"]:
            zero_labels.append(f"zero_E:orbits={e_cols_to_orbit.get(c, [])}:col={c}")
        elif c in zinfo["T"]["parameter_columns"]:
            zero_labels.append(f"zero_T:orbits={t_cols_to_orbit.get(c, [])}:col={c}")
        else:
            raise RuntimeError(c)
    zero_rows = [{c: 1} for c in zero_cols]

    # ---------- old equality rows (c-convention = -A_eq) ----------
    old_rows = [{k: -v for k, v in r.items()} for r in CC.rows_from_csr(Aeq_clean.tocsr())]
    old_labels = list(bm["eq_labels"])
    assert len(old_rows) == N_EQ_OLD and len(old_labels) == N_EQ_OLD
    piv_old = CC.sparse_rref(old_rows, N_TOTAL)
    old_rank = len(piv_old)
    assert old_rank == 27
    # distinct rows count
    old_distinct = len({CC.canon_int_row(r) for r in old_rows})

    # ---------- split sum rules into core 173 (single-index sums) and cross 15 ----------
    fam = smeta["family"]
    srule_labels = smeta["labels"]
    core_idx = [i for i, f in enumerate(fam) if f not in ("cross_E", "cross_T")]
    cross_idx = [i for i, f in enumerate(fam) if f in ("cross_E", "cross_T")]
    assert len(core_idx) == 173 and len(cross_idx) == 15
    core_rows = [sumrows[i] for i in core_idx]
    cross_rows = [sumrows[i] for i in cross_idx]
    core_labels = [srule_labels[i] for i in core_idx]
    cross_labels = [srule_labels[i] for i in cross_idx]
    full_rows = core_rows + cross_rows
    full_labels = core_labels + cross_labels

    def write_rows_npz(path, rows, labels):
        M = make_sparse_int(rows, N_TOTAL)
        np.savez_compressed(path, row=M.tocoo().row.astype(np.int32),
                            col=M.tocoo().col.astype(np.int32),
                            val=M.tocoo().data.astype(np.int32),
                            shape=np.array([len(rows), N_TOTAL], dtype=np.int64))
        return M

    M_core_sr = write_rows_npz(OUT / "sumrule_rows_core_173.npz", core_rows, core_labels)
    M_cross_sr = write_rows_npz(OUT / "sumrule_rows_cross_15.npz", cross_rows, cross_labels)
    M_full_sr = write_rows_npz(OUT / "sumrule_rows_full_188.npz", full_rows, full_labels)

    rank_core_sr = len(CC.sparse_rref(core_rows, N_TOTAL))
    rank_full_sr = len(CC.sparse_rref(full_rows, N_TOTAL))
    rank_combined_active = len(CC.sparse_rref(
        [{k: v for k, v in r.items() if k not in set(zero_cols)} for r in full_rows], N_TOTAL))
    assert rank_core_sr == 167
    assert rank_full_sr == 170
    assert rank_combined_active == 170
    from collections import Counter
    fam_counts_core = dict(Counter(f for f in fam if f not in ("cross_E", "cross_T")))
    fam_counts_cross = dict(Counter(f for f in fam if f in ("cross_E", "cross_T")))

    # ---------- augmented equalities: core (778 rows) and full (793 rows) ----------
    aug_core_rows = old_rows + zero_rows + core_rows
    aug_full_rows = old_rows + zero_rows + full_rows
    aug_core_labels = old_labels + zero_labels + core_labels
    aug_full_labels = old_labels + zero_labels + full_labels
    E_core = make_sparse_int(aug_core_rows, N_TOTAL)
    E_full = make_sparse_int(aug_full_rows, N_TOTAL)
    sp.save_npz(OUT / "E_aug_core_778.npz", E_core, compressed=True)
    sp.save_npz(OUT / "E_aug_full_793.npz", E_full, compressed=True)
    # also source-convention A_eq_aug = -E
    sp.save_npz(OUT / "A_eq_aug_core_778.npz", (-E_core).tocsc(), compressed=True)
    sp.save_npz(OUT / "A_eq_aug_full_793.npz", (-E_full).tocsc(), compressed=True)

    # ---------- exact RREF parameterizations: core 4211 and full 4208 ----------
    par_core = parameterize(aug_core_rows, N_TOTAL)
    par_full = parameterize(aug_full_rows, N_TOTAL)
    assert len(par_core["pivot_cols"]) == 746 and len(par_core["free_cols"]) == 4211
    assert len(par_full["pivot_cols"]) == 749 and len(par_full["free_cols"]) == 4208
    res_core = exact_null_residual(E_core, par_core)
    res_full = exact_null_residual(E_full, par_full)
    assert res_core["exact_zero"] and res_full["exact_zero"]
    save_parameterization(par_core, OUT / "pivot_parameterization_core_4211.npz")
    save_parameterization(par_full, OUT / "pivot_parameterization_full_4208.npz")

    def par_stats(par, E_aug, res, tag):
        pcols = par["pivot_cols"]
        free = par["free_cols"]
        def famof(c):
            if c < 392:
                return "old"
            if c < 412:
                return "X"
            if c < 1875:
                return "E"
            return "T"
        denmax = int(np.max(par["N_den"]))
        # RREF row nnz: N pivot entries exist only for nonpivot entries of RREF
        pivrow_nnz = []
        for p in pcols:
            pivrow_nnz.append(len(par["piv"][p]))
        return {
            "tag": tag,
            "n_rows_augmented": int(E_aug.shape[0]),
            "rank_over_Q": len(pcols),
            "nullity_free_variables": len(free),
            "pivot_families": dict(Counter(famof(c) for c in pcols)),
            "free_families": dict(Counter(famof(c) for c in free)),
            "pivot_cols": [int(c) for c in pcols],
            "N_nnz": int(len(par["N_row"])),
            "N_max_denominator": denmax,
            "rref_row_nnz_max": int(max(pivrow_nnz)),
            "rref_row_nnz_sum": int(sum(pivrow_nnz)),
            "null_residual_exact": res,
        }

    pstats_core = par_stats(par_core, E_core, res_core, "core_173_sumrules")
    pstats_full = par_stats(par_full, E_full, res_full, "full_188_with_cross")

    # ---------- reduced equality-eliminated systems ----------
    red_core_info = save_reduced("core_4211", par_core, A_psd, b[:PSD_END],
                                 Aineq_clean, bineq, q)
    red_full_info = save_reduced("full_4208", par_full, A_psd, b[:PSD_END],
                                 Aineq_clean, bineq, q)

    # ---------- zero-column + old-27-pivot eliminated (sum rules retained): 4378 vars ----------
    # This is the lead/w14 "4,378 free vars" cleaned model: eliminate old 53 equalities
    # (rank 27) and fix the 552 zero columns; sum-rule equalities are kept as rows.
    par_zero = parameterize(old_rows + zero_rows, N_TOTAL)
    assert len(par_zero["pivot_cols"]) == 579 and len(par_zero["free_cols"]) == 4378
    res_zero = exact_null_residual(
        make_sparse_int(old_rows + zero_rows, N_TOTAL), par_zero)
    assert res_zero["exact_zero"]
    save_parameterization(par_zero, OUT / "pivot_parameterization_zero_only_4378.npz")
    N0f = build_N_float(par_zero)
    A_psd0 = (A_psd @ N0f).tocsc(); A_psd0.eliminate_zeros()
    A_ineq0 = (sp.csc_matrix(Aineq_clean.astype(np.float64)) @ N0f).tocsc()
    A_ineq0.eliminate_zeros()
    q0 = np.asarray(N0f.T @ q).ravel()
    free0 = list(par_zero["free_cols"])
    yindex0 = {int(c): j for j, c in enumerate(free0)}
    zset = set(zero_cols)

    def remap_sumrule(rows):
        rr = []; cc = []
        for i, row in enumerate(rows):
            for c, v in row.items():
                if int(c) in zset:
                    continue
                assert int(c) in yindex0, (i, c)
                rr.append(i); cc.append((yindex0[int(c)], int(v)))
        r = np.array([a for a, b in cc], dtype=np.int32)
        return sp.csc_matrix((np.array([b for a, b in cc], dtype=np.int64),
                              (r, np.array([j for j, _ in enumerate(rows)], dtype=np.int32)[
                                  np.repeat(0, 0)] if False else None)), shape=(0, 0)) if False else (rr, cc)

    def remap_to_csc(rows, ncols):
        rr = []; cc = []; vv = []
        for i, row in enumerate(rows):
            for c, v in row.items():
                if int(c) in zset:
                    continue
                assert int(c) in yindex0, (i, c)
                rr.append(i); cc.append(yindex0[int(c)]); vv.append(int(v))
        return sp.csc_matrix((np.array(vv, dtype=np.int64),
                              (np.array(rr, dtype=np.int32), np.array(cc, dtype=np.int32))),
                             shape=(len(rows), ncols))

    E_core_173y = remap_to_csc(core_rows, 4378)
    E_cross_15y = remap_to_csc(cross_rows, 4378)
    E_full_188y = remap_to_csc(full_rows, 4378)
    assert len(CC.sparse_rref(CC.rows_from_csr(E_core_173y.tocsr()), 4378)) == 167
    assert len(CC.sparse_rref(CC.rows_from_csr(E_full_188y.tocsr()), 4378)) == 170
    payload0 = {"b_psd": b[:PSD_END], "b_ineq": bineq, "q": q0,
                "free_cols": np.array(free0, dtype=np.int32),
                "pivot_cols": np.array(par_zero["pivot_cols"], dtype=np.int32)}
    payload0.update(pack_csc("A_psd", A_psd0))
    payload0.update(pack_csc("A_ineq", A_ineq0))
    payload0.update(pack_csc("E_core_173", E_core_173y))
    payload0.update(pack_csc("E_cross_15", E_cross_15y))
    payload0.update(pack_csc("E_full_188", E_full_188y))
    np.savez_compressed(OUT / "system_zero_elim_4378.npz", **payload0)
    zero_only_rank_psd = int(CC.sparse_rref(CC.rows_from_csr(E_core_173y.tocsr()), 4378).__len__())

    # ---------- inequality audit ----------
    ineq_rows = CC.rows_from_csr(Aineq_clean.tocsr())
    rank_ineq_coeff = len(CC.sparse_rref(ineq_rows, N_TOTAL))
    aug_i_rows = []
    for r in range(N_INEQ):
        d = dict(ineq_rows[r])
        if bineq[r] != 0:
            d[N_TOTAL] = int(round(-bineq[r]))
        aug_i_rows.append(d)
    rank_ineq_aug = len(CC.sparse_rref(aug_i_rows, N_TOTAL + 1))
    # exact duplicate rows (same c and same b)
    seen = {}
    dup_pairs = []
    for r in range(N_INEQ):
        key = (CC.canon_int_row(ineq_rows[r]), float(bineq[r]))
        if key in seen:
            dup_pairs.append([int(seen[key]), int(r)])
        else:
            seen[key] = r
    ineq_labels = list(bm["ineq_labels"])

    # ---------- provenance / report ----------
    report = {
        "agent": "qd-p1-w04",
        "pod": "pod1_quantum_upper",
        "tree": "tree-a7e8c2de89848c9d",
        "shared_task": "task-35",
        "m": 11,
        "status": "exact structural cleanup complete; no SDP solve / no bound claim",
        "source_export": {
            "path": str(src_dir),
            "sha256_recorded_match": src_hash_match,
            "sha256_all_match": bool(all(src_hash_match.values())),
            "sha256_now": src_hash_now,
        },
        "explicit_zero_audit": {
            "source": source_stats,
            "cleaned": clean_stats,
            "rebuild_identity": "clean_A == vstack(A_psd_rows, clean_A_eq, clean_A_ineq) with no explicit zeros",
            "sentence": "A stored 749,500 nnz -> 269,877 true nnz (479,623 explicit zeros); "
                        "A_eq 262,721 -> 955; A_ineq 218,108 -> 251; PSD rows already clean 268,671.",
        },
        "missing_zero_rows": {
            "total": 552,
            "X": {k: zinfo["X"][k] for k in ("orbit_ids", "orbit_keys", "parameter_columns",
                                               "n_orbits", "n_columns", "rule")},
            "E": {k: zinfo["E"][k] for k in ("orbit_ids", "parameter_columns", "n_orbits",
                                               "n_columns", "rule")},
            "E_orbit_to_parameter_columns": zinfo["E"]["orbit_to_parameter_columns"],
            "T": {k: zinfo["T"][k] for k in ("orbit_ids", "parameter_columns", "n_orbits",
                                               "n_columns", "rule")},
            "T_orbit_to_parameter_columns": zinfo["T"]["orbit_to_parameter_columns"],
            "existing_w06_hardcoded_zeros": {"E_e_zero_orbits": int(orb["e_zero"].sum()),
                                             "T_t_zero_orbits": int(orb["t_zero"].sum())},
            "all_independent_unit_rows": True,
            "rank": 552,
        },
        "old_equalities": {
            "n_rows": N_EQ_OLD,
            "rank_over_Q": old_rank,
            "distinct_rows": old_distinct,
            "integer_nonzeros": int(sum(len(r) for r in old_rows)),
            "pivot_columns": sorted(int(c) for c in piv_old),
            "note": "Reproduces prior w01 rank 27; all rows supported on old 392 columns.",
        },
        "sum_rule_equalities": {
            "derivation": {
                "substitution": "H = sum_u A_{i,u} for every message i (protocol sum rule), tau cyclic.",
                "X_rule": "sum_u X[(i,u),c] = tau(H^3 A_c) independent of i; "
                          "equivalently sum_d n_d X_same(d) = sum_d n_d X_diff(d)  (1 scalar row).",
                "E_rule": "sum_u E[(i,u),c] = tau(H B_0(Q0)^2 A_c) independent of i; "
                          "sum_v E[b,(j,v)] = tau(A_b B_0(Q0)^2 H) independent of j.",
                "T_rule": "sum_u T[(i,u),c] = tau(H^2 B_0(Q0) A_c) independent of i; "
                          "sum_v T[b,(j,v)] = tau(A_b H B_0(Q0) H) independent of j.",
                "cross_E": "sum_{u,v} E[(i,u),(j,v)] = tau(H^2 B_0(Q0)^2) = "
                           "sum_{w,w' in Q0} X[(0,w),(0,w')]  (5 message-category rows).",
                "cross_T": "sum_{u,v} T[(i,u),(j,v)] = tau(H^3 B_0(Q0)) = "
                           "4*tau(H^3 A_{0,0}) = 4*sum_u X[(0,u),(0,0)]  (10 rows).",
            },
            "core_single_index": {
                "candidate_rows": 173,
                "family_counts": fam_counts_core,
                "rank_over_Q": rank_core_sr,
                "independent_rows": rank_core_sr,
                "free_dim_after_old27_and_zeros552": 4378 - rank_core_sr,
                "matches_w14_span": True,
                "w14_evidence": "Our 173 rows and w14's 173 sum-rule rows have identical "
                                "exact RREF span (rank 167; mutual containment verified 0 outside span).",
            },
            "cross_relations": {
                "candidate_rows": 15,
                "family_counts": fam_counts_cross,
                "additional_rank_over_Q": rank_full_sr - rank_core_sr,
                "combined_rank_with_core": rank_full_sr,
                "combined_rank_on_active_columns": rank_combined_active,
                "note": "Valid derived sum-rule identities not included in w14 basis; "
                        "they strengthen the equality system by 3 independent rows.",
            },
            "full_set": {
                "candidate_rows": 188,
                "rank_over_Q": rank_full_sr,
                "free_dim_after_old27_and_zeros552": 4378 - rank_full_sr,
            },
        },
        "honest_variable_count": {
            "n_total_original": N_TOTAL,
            "after_old_53_equalities_rank27": N_TOTAL - 27,
            "after_552_zero_columns": N_TOTAL - 27 - 552,
            "after_core_sum_rule_173_rank167": N_TOTAL - 27 - 552 - 167,
            "after_full_sum_rules_188_rank170": N_TOTAL - 27 - 552 - 170,
            "prior_w01_estimate": "4,954 vars / 17-X lift",
            "verification": "4,954 (=4957-3) only removes the 3 X zero coordinates. It ignores the "
                            "177 E and 372 T zero coordinates. After removing all 552 zero columns the "
                            "free dimension is 4,378; eliminating the 167 independent core sum-rule "
                            "equalities gives 4,211; the 188-row augmented system (including 15 cross "
                            "relations, +3 rank) gives 4,208.",
        },
        "augmented_equality_systems": {
            "core_173": {**pstats_core,
                         "row_labels_file": "augmented_labels_core.json"},
            "full_188": {**pstats_full,
                         "row_labels_file": "augmented_labels_full.json"},
            "zero_only_free_dim": 4378,
        },
        "inequality_audit": {
            "n_rows": N_INEQ,
            "true_nnz": 251,
            "coefficient_rank_over_Q": rank_ineq_coeff,
            "augmented_rank_with_rhs": rank_ineq_aug,
            "exact_duplicate_row_pairs": dup_pairs,
            "duplicate_note": "Rows (3,4) are both 'a0<=S' with identical coefficients and rhs; "
                              "one exact duplicate is removable.",
            "rank21_caveat": "23/44 coefficient-rank deficiency is NOT semantic redundancy: all 44 "
                             "inequalities are supported on the 21 first-level variables (p,a_d,b_d); "
                             "e.g. p>=0 and Np<=1 have proportional coefficient rows but opposite "
                             "normals and different rhs, so both are needed. Only one row is an exact "
                             "duplicate.",
            "rows_trivial_after_core_elimination": red_core_info["A_ineq_red_rows_trivial_zero"],
            "trivial_explanation": "b0>=0, b1>=0, b4>=0 become 0>=0 because closed-orbit equalities "
                                    "force b_0=b_1=b_4=0 (these rows are exactly zero after substitution).",
            "labels": ineq_labels,
        },
        "reduced_systems": {
            "core_4211": red_core_info,
            "full_4208": red_full_info,
            "zero_and_old_pivots_4378": {
                "file": "system_zero_elim_4378.npz",
                "n_variables": 4378,
                "rank_eliminated": 579,
                "A_psd_shape": [int(A_psd0.shape[0]), int(A_psd0.shape[1])],
                "A_psd_nnz": int(A_psd0.nnz),
                "A_psd_entries_lt_1e-12": int(np.sum(np.abs(A_psd0.data) < 1e-12)),
                "A_ineq_nnz": int(A_ineq0.nnz),
                "q_nnz": int(np.count_nonzero(q0)),
                "E_core_173_rank": 167,
                "E_cross_15_rank": 3,
                "E_full_188_rank": 170,
                "null_residual_exact": res_zero,
                "note": "Eliminates old 53 equalities (rank 27) + 552 zero columns; keeps the "
                        "sum-rule equalities as rows: core 173 (rank 167) -> 4,211 after eliminating "
                        "them; full 188 (rank 170) -> 4,208. This is the lead/w14 4,378 model.",
            },
        },
        "artifacts": {
            "clean_matrices": ["clean_A.npz", "clean_A_eq.npz", "clean_A_ineq.npz",
                               "b.npy", "q.npy", "b_eq.npy", "b_ineq.npy"],
            "sumrule_rows": ["sumrule_rows_core_173.npz", "sumrule_rows_cross_15.npz",
                             "sumrule_rows_full_188.npz"],
            "augmented_rows": ["E_aug_core_778.npz", "E_aug_full_793.npz",
                               "A_eq_aug_core_778.npz", "A_eq_aug_full_793.npz"],
            "parameterizations": ["pivot_parameterization_core_4211.npz",
                                  "pivot_parameterization_full_4208.npz"],
            "reduced_systems": ["reduced_system_core_4211.npz", "reduced_system_full_4208.npz",
                                "system_zero_elim_4378.npz"],
        },
        "conventions": {
            "E_rows": "E_aug*.npz store c-rows with c.x = 0 (integer). A_eq_aug*.npz = -E_aug in "
                      "the source convention A_eq x = b (b=0). Sign is immaterial for the nullspace.",
            "sumrule_rows_npz": "COO int32 row/col/val with c.x=0 rows; shape [n_rows,4957].",
            "parameterization": "x_pivot = -sum_f RREF[p,f] x_free ; x_free = y; N_* sparse arrays "
                                "store x = N y with rational N_num/N_den (COO).",
            "reduced_system": "A_psd_red = A_psd @ N_float; b_psd unchanged; A_ineq_red = A_ineq @ N_float; "
                              "q_red = N^T q. PSD rows remain in source svec row order split by "
                              "block_metadata psd_meta row_start/row_count.",
            "float_caveat": "Equality rows and RREF/N are exact over Q (integers/Fractions). "
                            "PSD block coefficients in the prior export are float64 algebraic values; "
                            "the reduced PSD arrays are their float64 images under exact rational N.",
        },
        "verify_script": "scripts/verify_cleanup.py",
        "elapsed_s": round(time.time() - t0, 2),
    }
    (OUT / "cleanup_report.json").write_text(json.dumps(report, indent=1))
    (OUT / "augmented_labels_core.json").write_text(json.dumps(
        {"n_rows": len(aug_core_labels), "labels": aug_core_labels}, indent=1))
    (OUT / "augmented_labels_full.json").write_text(json.dumps(
        {"n_rows": len(aug_full_labels), "labels": aug_full_labels}, indent=1))
    (OUT / "sumrule_labels.json").write_text(json.dumps(
        {"core_173": core_labels, "cross_15": cross_labels,
         "families_core": [fam[i] for i in core_idx],
         "families_cross": [fam[i] for i in cross_idx]}, indent=1))
    # output manifest
    files = sorted(p.name for p in OUT.iterdir() if p.is_file() and p.name != "SHA256.json")
    manifest = {"agent": "qd-p1-w04", "sha256": {fn: sha256_file(OUT / fn) for fn in files}}
    (OUT / "SHA256.json").write_text(json.dumps(manifest, indent=1))
    print("[final] core: rank 746 free 4211; full: rank 749 free 4208; zero-only free 4378")
    print("[final] wrote", len(files) + 1, "files to", OUT)
    print("elapsed", report["elapsed_s"])


if __name__ == "__main__":
    main()
