#!/usr/bin/env python3
"""
qd-p4-w05 (Round 2, task-44) -- independent rebuild of the baseline (non-V_Q)
cleaned degree-4 m=11 K-lift SDP and a difference ledger against the Round-2
V_Q-strengthened export.

Read-only inputs:
  * prior-campaign raw w06 m=11 export (2026-12-21_144agent-lower-and-quantum-breakthrough)
  * Round-1 Pod1 artifacts: qd-pod1 (cleaned/reduced/VQ blocks), qd-p1-w04 (cleanup)
  * Round-2 Pod1 VQ model export + VQ_MODEL_INTERFACE.md

Writes only inside this agent's directory.

Exact arithmetic:
  * all equality / inequality ranks are computed over Q with sparse Fraction RREF;
  * equality/inequality rows are integer-valued (asserted);
  * reduced parameterization T is checked as an exact rational nullspace map
    (common denominator 8; Aeq793 @ N == 0 exactly over int64);
  * PSD coefficient matrices and VQ block arrays are float64/float32 as exported;
    we verify their byte/array equality, shapes, block dimensions and sparse
    row-major -> column-major permutation exactly (float equality), and report
    max abs residuals for float matrix products.
"""
import hashlib
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
OUT = HERE

# ---------------------------------------------------------------------------
# Paths (relative to checkout root; resolved absolutely, never written)
# ---------------------------------------------------------------------------
# resolve via known anchor instead of brittle parents count
def find_repo_root(start: Path) -> Path:
    p = start
    while p != p.parent:
        if (p / "research").is_dir() and (p / ".git").exists():
            return p
        if (p / "research" / "08_open_exploration").is_dir():
            return p
        p = p.parent
    return start

CANDIDATES = []
p = HERE
while p != p.parent:
    if (p / "research" / "08_open_exploration").is_dir():
        CANDIDATES.append(p)
    p = p.parent
REPO = CANDIDATES[-1] if CANDIDATES else Path(".").resolve()
CAMPAIGN = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
PRIOR = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
RAW = PRIOR / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
R1_POD1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
R1_W04 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-p1-w04/outputs"
R2_VQ = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq"

CHECKS = []


def check(cid, cond, detail=""):
    ok = bool(cond)
    CHECKS.append({"id": cid, "passed": ok, "detail": str(detail)})
    if not ok:
        print(f"FAIL {cid}: {detail}", flush=True)
    return ok


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(path):
    with open(path, "r") as fh:
        return json.load(fh)


def load_npz_sparse(path):
    return sp.load_npz(str(path))


def sparse_rank_fraction(M):
    """Exact row rank of a sparse integer/rational matrix over Q (sparse RREF)."""
    M = M.tocsr()
    piv = {}
    rank = 0
    for i in range(M.shape[0]):
        row = M.getrow(i)
        cur = {}
        for c, v in zip(row.indices, row.data):
            fv = float(v)
            iv = int(round(fv))
            assert abs(fv - iv) <= 1e-12, ("non-integer entry", i, int(c), fv)
            if iv:
                cur[int(c)] = Fraction(iv, 1)
        while cur:
            j = min(cur)
            if j in piv:
                f = cur[j]
                pr = piv[j]
                for k, v in pr.items():
                    nv = cur.get(k, 0) - f * v
                    if nv:
                        cur[k] = nv
                    elif k in cur:
                        del cur[k]
            else:
                inv = Fraction(1, cur[j])
                piv[j] = {k: v * inv for k, v in cur.items()}
                rank += 1
                break
    return rank


def sparse_rank_mod(M, p=1000000007):
    """Independent modular rank cross-check."""
    M = M.tocsr()
    piv = {}
    rank = 0
    for i in range(M.shape[0]):
        row = M.getrow(i)
        cur = {}
        for c, v in zip(row.indices, row.data):
            iv = int(round(float(v))) % p
            if iv:
                cur[int(c)] = iv
        while cur:
            j = min(cur)
            if j in piv:
                f = cur[j]
                pr = piv[j]
                for k, v in pr.items():
                    nv = (cur.get(k, 0) - f * v) % p
                    if nv:
                        cur[k] = nv
                    elif k in cur:
                        del cur[k]
            else:
                inv = pow(cur[j], p - 2, p)
                piv[j] = {k: (v * inv) % p for k, v in cur.items()}
                rank += 1
                break
    return rank


def max_abs_diff(A, B):
    """max |A-B| over union of sparse entries (scipy sparse, same shape)."""
    D = (A.astype(np.float64) if A.dtype.kind in "iu" else A) - (B.astype(np.float64) if B.dtype.kind in "iu" else B)
    D = D.tocoo()
    if D.nnz == 0:
        return 0.0
    return float(np.max(np.abs(D.data)))


def sparse_equal(A, B):
    if A.shape != B.shape:
        return False
    D = A.tocsr() - B.tocsr()
    D.sum_duplicates()
    D.eliminate_zeros()
    return D.nnz == 0


def nnz_diff_report(A, B):
    D = (A - B).tocsr()
    D.sum_duplicates()
    D.eliminate_zeros()
    return {"shape_A": list(A.shape), "shape_B": list(B.shape), "diff_nnz": int(D.nnz),
            "max_abs": float(np.max(np.abs(D.data))) if D.nnz else 0.0}


def main():
    t_start = time.time()
    report = {
        "meta": {
            "agent": "qd-p4-w05",
            "task": "task-44 Round-2: independent baseline rebuild + V_Q difference ledger",
            "repo": str(REPO),
            "raw_export": str(RAW.relative_to(REPO)),
            "round1_pod1": str(R1_POD1.relative_to(REPO)),
            "round1_w04": str(R1_W04.relative_to(REPO)),
            "round2_vq": str(R2_VQ.relative_to(REPO)),
            "arithmetic": "exact Q ranks (sparse Fraction RREF); exact integer nullspace N; float64/float32 array equality for PSD/VQ coefficients",
        }
    }
    model_dir = R2_VQ / "model"
    assert (R2_VQ / "VQ_MODEL_INTERFACE.md").is_file()

    # ======================================================================
    # 1. Raw w06 export and cleaned model (269,877 nnz)
    # ======================================================================
    Araw = load_npz_sparse(RAW / "A.npz")
    braw = np.load(str(RAW / "b.npy"))
    qraw = np.load(str(RAW / "q.npy"))
    meta_raw = load_json(str(RAW / "block_metadata.json"))

    raw_nnz_stored = int(Araw.nnz)
    raw_explicit_zeros = int(np.sum(Araw.data == 0))
    raw_true_nnz = int(np.sum(Araw.data != 0))
    psd_meta = meta_raw["psd_meta"]
    dims_prior = [int(p["nreal"]) for p in psd_meta]
    rows_psd = int(sum(int(p["row_count"]) for p in psd_meta))
    neq = int(meta_raw["n_zero_rows"])
    nineq = int(meta_raw["n_nonneg_rows"])
    nvars = int(Araw.shape[1])

    check("raw.shape", Araw.shape == (19593, 4957), Araw.shape)
    check("raw.stored_nnz", raw_nnz_stored == 749500, raw_nnz_stored)
    check("raw.explicit_zeros", raw_explicit_zeros == 479623, raw_explicit_zeros)
    check("raw.true_nnz", raw_true_nnz == 269877, raw_true_nnz)
    check("raw.meta_counts", (neq, nineq, len(psd_meta), rows_psd, nvars) == (53, 44, 22, 19496, 4957),
          (neq, nineq, len(psd_meta), rows_psd, nvars))
    check("raw.psd_rows_formula", rows_psd == sum(d * (d + 1) // 2 for d in dims_prior),
          {"rows_sum": rows_psd, "sum_d_d1_over_2": sum(d * (d + 1) // 2 for d in dims_prior)})
    check("raw.dims_match_interface",
          dims_prior == [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48],
          dims_prior)
    check("raw.b_nnz", int(np.count_nonzero(braw)) == 2, int(np.count_nonzero(braw)))
    check("raw.q_nnz", int(np.count_nonzero(qraw)) == 1 and int(np.flatnonzero(qraw)[0]) == 0 and float(qraw[0]) == -1.0,
          {"nz": int(np.count_nonzero(qraw)), "idx": np.flatnonzero(qraw).tolist(), "vals": qraw[qraw != 0].tolist()})

    # Independent row reorder: eq (old zero rows), ineq (nonneg rows), PSD
    psd_end = rows_psd
    assert psd_end == 19496
    perm = np.concatenate([np.arange(psd_end, psd_end + neq),
                           np.arange(psd_end + neq, psd_end + neq + nineq),
                           np.arange(0, psd_end)])
    Aord = Araw[perm, :].tocsc()
    Aord.eliminate_zeros()
    Aord_csr = Aord.tocsr()
    eq53 = Aord_csr[:neq]
    ineq44 = Aord_csr[neq:neq + nineq]
    psd19496 = Aord_csr[neq + nineq:]
    nnz_eq = int(eq53.nnz)
    nnz_ineq = int(ineq44.nnz)
    nnz_psd = int(psd19496.nnz)
    check("clean.total_nnz_269877", int(Aord_csr.nnz) == 269877, int(Aord_csr.nnz))
    check("clean.block_nnz", (nnz_eq, nnz_ineq, nnz_psd) == (955, 251, 268671), (nnz_eq, nnz_ineq, nnz_psd))
    raw_psd_zeros = int(np.sum(Araw[:psd_end].data == 0))
    raw_eq_zeros = int(np.sum(Araw[psd_end:psd_end + neq].data == 0))
    raw_ineq_zeros = int(np.sum(Araw[psd_end + neq:psd_end + neq + nineq].data == 0))
    check("clean.explicit_zero_split", (raw_psd_zeros, raw_eq_zeros, raw_ineq_zeros) == (0, 261766, 217857),
          {"psd": raw_psd_zeros, "eq": raw_eq_zeros, "ineq": raw_ineq_zeros})
    # compare with round1 qd-pod1 Aord_clean and w04 clean_A / clean_A_eq / clean_A_ineq
    Aord_r1 = load_npz_sparse(R1_POD1 / "Aord_clean.npz")
    check("clean.equals_pod1_Aord_clean", sparse_equal(Aord_csr, Aord_r1), nnz_diff_report(Aord_csr, Aord_r1))
    clean_A = load_npz_sparse(R1_W04 / "clean_A.npz")
    clean_A_eq = load_npz_sparse(R1_W04 / "clean_A_eq.npz")
    clean_A_ineq = load_npz_sparse(R1_W04 / "clean_A_ineq.npz")
    check("clean.equals_w04_block_eq", sparse_equal(eq53, clean_A_eq), nnz_diff_report(eq53, clean_A_eq))
    check("clean.equals_w04_block_ineq", sparse_equal(ineq44, clean_A_ineq), nnz_diff_report(ineq44, clean_A_ineq))
    # w04 clean_A = vstack(PSD, eq, ineq)
    clean_A_rebuilt = sp.vstack([psd19496, eq53, ineq44], format="csr")
    check("clean.equals_w04_clean_A_reordered", sparse_equal(clean_A_rebuilt, clean_A), nnz_diff_report(clean_A_rebuilt, clean_A))
    # explicit zeros removed in w04 clean objects
    check("clean.w04_clean_A_nnz", clean_A.nnz == 269877, int(clean_A.nnz))

    # b / q facts
    b_psd_prior = braw[:rows_psd].copy()
    b_ineq = braw[psd_end + neq:psd_end + neq + nineq].copy()
    check("rhs.bpsd_nnz", int(np.count_nonzero(b_psd_prior)) == 1 and int(np.flatnonzero(b_psd_prior)[0]) == 3444
          and float(b_psd_prior[3444]) == 1.0,
          {"idx": np.flatnonzero(b_psd_prior).tolist(), "vals": b_psd_prior[b_psd_prior != 0].tolist()})
    check("rhs.bineq", int(np.count_nonzero(b_ineq)) == 1 and int(np.flatnonzero(b_ineq)[0]) == 1
          and float(b_ineq[1]) == 1.0,
          {"idx": np.flatnonzero(b_ineq).tolist(), "vals": b_ineq[b_ineq != 0].tolist()})
    check("rhs.b_eq_zero", int(np.count_nonzero(braw[psd_end:psd_end + neq])) == 0,
          int(np.count_nonzero(braw[psd_end:psd_end + neq])))
    report["raw_and_cleaned"] = {
        "raw_shape": list(Araw.shape), "raw_stored_nnz": raw_nnz_stored,
        "raw_explicit_zeros": raw_explicit_zeros, "raw_true_nnz": raw_true_nnz,
        "cleaned_nnz": int(Aord_csr.nnz), "eq53_nnz": nnz_eq, "ineq44_nnz": nnz_ineq, "psd19496_nnz": nnz_psd,
        "explicit_zero_saved": {"total": raw_nnz_stored - raw_true_nnz,
                                "eq": 262721 - 955, "ineq": 218108 - 251, "psd": 0},
        "psd_block_dims_prior": dims_prior, "psd_rows_prior": rows_psd,
        "b_psd_nonzero": [3444], "b_ineq_nonzero": [1], "q_nonzero": [0], "q_value": -1.0,
    }

    # ======================================================================
    # 2. Equality/zero elimination ranks (exact over Q)
    # ======================================================================
    zmap = np.load(str(R1_POD1 / "reduction_map.npz"))
    zero_cols_red = np.sort(zmap["zero_cols"].astype(np.int64))
    pivot_cols_red = np.sort(zmap["pivot_cols"].astype(np.int64))
    free_cols_red = np.sort(zmap["free_cols"].astype(np.int64))
    check("zeros.count_552", len(zero_cols_red) == 552 and len(pivot_cols_red) == 27 and len(free_cols_red) == 4378,
          (len(zero_cols_red), len(pivot_cols_red), len(free_cols_red)))
    allcols = np.sort(np.concatenate([zero_cols_red, pivot_cols_red, free_cols_red]))
    check("zeros.partition_4957", np.array_equal(allcols, np.arange(nvars)), len(allcols))
    # Aord_clean has NO zero columns; the 552 variables are forced zero by the 552
    # new unit equality rows (important terminology consistency note).
    colnnz_Aord = np.diff(Aord_csr.tocsc().indptr)
    check("zeros.Aord_clean_has_no_zero_columns", int(np.sum(colnnz_Aord == 0)) == 0, int(np.sum(colnnz_Aord == 0)))

    E778 = load_npz_sparse(R1_W04 / "E_aug_core_778.npz").tocsr()
    E793 = load_npz_sparse(R1_W04 / "E_aug_full_793.npz").tocsr()
    A_aug_rows = load_npz_sparse(R1_POD1 / "A_aug_rows.npz").tocsr()
    # unit rows among E793: find rows with exactly one nonzero = +-1
    unit_cols = []
    unit_rows_count = 0
    for i in range(E793.shape[0]):
        row = E793.getrow(i)
        if row.nnz == 1 and abs(float(row.data[0])) == 1.0:
            unit_rows_count += 1
            unit_cols.append(int(row.indices[0]))
    unit_cols = np.sort(np.array(unit_cols, dtype=np.int64))
    unit_set = set(int(x) for x in unit_cols)
    zero_set = set(int(x) for x in zero_cols_red)
    extra_unit_cols = sorted(unit_set - zero_set)
    missing_unit_cols = sorted(zero_set - unit_set)
    check("zeros.unit_rows_552_in_E793", (len(zero_set & unit_set) == 552 and missing_unit_cols == []
                                           and len(extra_unit_cols) == 3),
          {"unit_rows_total": unit_rows_count, "match_zero_cols_count": len(zero_set & unit_set),
           "extra_unit_cols": extra_unit_cols, "missing_unit_cols": missing_unit_cols})
    # breakdown by family
    br = {
        "X": int(np.sum((zero_cols_red >= 392) & (zero_cols_red < 412))),
        "E": int(np.sum((zero_cols_red >= 412) & (zero_cols_red < 1875))),
        "T": int(np.sum((zero_cols_red >= 1875) & (zero_cols_red < 4957))),
        "old": int(np.sum((zero_cols_red >= 0) & (zero_cols_red < 392))),
    }
    check("zeros.breakdown_X3_E177_T372", br == {"old": 0, "X": 3, "E": 177, "T": 372}, br)

    # Exact ranks over Q
    rank_eq53 = sparse_rank_fraction(eq53)
    # unit rows for all 552 zeros
    Z552 = sp.csr_matrix((np.ones(552, dtype=np.int64), (np.arange(552), zero_cols_red)), shape=(552, nvars))
    old_plus_zero = sp.vstack([eq53, Z552], format="csr")
    rank_old_zero = sparse_rank_fraction(old_plus_zero)
    rank_E778 = sparse_rank_fraction(E778)
    rank_E793 = sparse_rank_fraction(E793)
    rank_Aaug746 = sparse_rank_fraction(A_aug_rows)
    rank_E793_mod = sparse_rank_mod(E793, 1000000007)
    check("rank.eq53_27", rank_eq53 == 27, rank_eq53)
    check("rank.old_plus_552zeros_579", rank_old_zero == 579, rank_old_zero)
    check("rank.E778_746", rank_E778 == 746, rank_E778)
    check("rank.E793_749", rank_E793 == 749, rank_E793)
    check("rank.E793_mod_crosscheck", rank_E793_mod == rank_E793, rank_E793_mod)
    check("rank.A_aug_rows_746", rank_Aaug746 == 746, rank_Aaug746)
    check("nullity.from_53", nvars - rank_eq53 == 4930, nvars - rank_eq53)
    check("nullity.from_579", nvars - rank_old_zero == 4378, nvars - rank_old_zero)
    check("nullity.from_746", nvars - rank_E778 == 4211, nvars - rank_E778)
    check("nullity.from_749", nvars - rank_E793 == 4208, nvars - rank_E793)

    # row-space inclusions
    rank_stack_old_749 = sparse_rank_fraction(sp.vstack([E793, eq53], format="csr"))
    rank_stack_746_793 = sparse_rank_fraction(sp.vstack([E793, A_aug_rows], format="csr"))
    check("rowspace.old53_subset_Aeq793", rank_stack_old_749 == 749, rank_stack_old_749)
    check("rowspace.Aaug746_subset_Aeq793", rank_stack_746_793 == 749, rank_stack_746_793)
    # 746-basis + 15 cross = 749: verify 3 independent rows added
    check("rank.core_to_full_adds_3", rank_E793 - rank_E778 == 3, rank_E793 - rank_E778)

    report["zero_elimination_and_ranks"] = {
        "n_vars": nvars,
        "zero_cols_count": 552, "zero_cols_breakdown": br,
        "note": "the 552 variables are NOT zero columns of the as-built A (Aord_clean has 0 zero columns); "
                "they are forced to zero by 552 valid unit equality rows e_c^T x = 0 present in E_aug_full_793 / Aeq793 / Aeq749",
        "unit_rows_total_in_E793": unit_rows_count,
        "extra_old_unit_cols": extra_unit_cols,
        "note_unit_rows": "555 unit rows total in E793 = 552 new zero-variable unit rows + 3 old closed-orbit b_d=0 rows (columns in extra_old_unit_cols)",
        "pivot_cols_count": 27, "free_cols_after_zero_and_pivots": 4378,
        "exact_rank_Q": {
            "old_53_equalities": rank_eq53,
            "old53_plus_552_unit_zero_rows": rank_old_zero,
            "E_aug_core_778": rank_E778,
            "E_aug_full_793": rank_E793,
            "A_aug_rows_746_basis": rank_Aaug746,
            "E_aug_full_793_mod_1e9_7_crosscheck": rank_E793_mod,
        },
        "nullities": {"from_old53": 4930, "from_605": 4378, "from_778": 4211, "from_793": 4208},
        "rowspace_checks": {"old53_in_E793_rank": rank_stack_old_749,
                            "Aaug746_in_E793_rank": rank_stack_746_793},
        "E_aug_nnz": {"core_778": int(E778.nnz), "full_793": int(E793.nnz)},
    }

    # ======================================================================
    # 3. 44 inequality rows and rank / redundancy claims
    # ======================================================================
    rank_ineq = sparse_rank_fraction(ineq44)
    aug_ineq = sp.hstack([ineq44, sp.csr_matrix(b_ineq[:, None])], format="csr")
    rank_ineq_aug = sparse_rank_fraction(aug_ineq)
    check("ineq.rank_coeff_21", rank_ineq == 21, rank_ineq)
    check("ineq.rank_aug_22", rank_ineq_aug == 22, rank_ineq_aug)
    # exact duplicate pairs among the 44 rows (coeff and rhs)
    row_keys = []
    for i in range(44):
        row = ineq44.getrow(i).tocsr()
        key = tuple((int(c), int(round(float(v)))) for c, v in zip(row.indices, row.data))
        row_keys.append((key, float(b_ineq[i])))
    dup_pairs = []
    for i in range(44):
        for j in range(i + 1, 44):
            if row_keys[i] == row_keys[j]:
                dup_pairs.append((i, j))
    check("ineq.only_duplicate_pair_3_4", dup_pairs == [(3, 4)], dup_pairs)
    # rows 3,4 exact equality
    check("ineq.rows3_4_equal", sparse_equal(ineq44.getrow(3), ineq44.getrow(4))
          and float(b_ineq[3]) == float(b_ineq[4]), True)
    # no rows dropped: 44 rows all present in baseline Aineq
    report["inequality_audit"] = {
        "rows": 44, "nnz": int(ineq44.nnz), "rank_coeff_Q": rank_ineq, "rank_augmented_Q": rank_ineq_aug,
        "exact_duplicate_pairs": dup_pairs,
        "b_ineq_nonzero": {"index": 1, "value": 1.0},
        "interpretation": "rank deficiency 44-21=23 is coefficient dependence, NOT 23 removable rows: "
                          "only pair (3,4) is an exact duplicate; the revised w04/SYNC_01 claim is consistent.",
    }

    # ======================================================================
    # 4. Round-2 VQ export: components, PSD block dims, b/q
    # ======================================================================
    Aeq749_r2 = load_npz_sparse(model_dir / "VQ_full_Aeq749.npz").tocsr()
    Aeq793_r2 = load_npz_sparse(model_dir / "VQ_full_Aeq793_all.npz").tocsr()
    Aineq_r2 = load_npz_sparse(model_dir / "VQ_full_Aineq44.npz").tocsr()
    Apsd_full_row = load_npz_sparse(model_dir / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Apsd_full_col = load_npz_sparse(model_dir / "VQ_full_Apsd_colmajor.npz").tocsr()
    bpsd_r2 = np.load(str(model_dir / "VQ_full_bpsd.npy"))
    bineq_r2 = np.load(str(model_dir / "VQ_full_bineq.npy"))
    q_r2 = np.load(str(model_dir / "VQ_full_q.npy"))
    dims_r2 = np.load(str(model_dir / "VQ_psd_dims.npy"))
    perm_col_row = np.load(str(model_dir / "VQ_svec_col_row_perm.npy"))
    VQblocks_r2 = np.load(str(model_dir / "VQ_blocks_rowmajor.npz"))
    meta_vq = load_json(str(model_dir / "VQ_blocks_meta.json"))
    labels = load_json(str(model_dir / "VQ_psd_labels.json"))
    VQblocks_r1 = np.load(str(R1_POD1 / "vq_blocks.npz"))

    check("vq.E793_r2_equals_w04_E793", sparse_equal(Aeq793_r2, E793), nnz_diff_report(Aeq793_r2, E793))
    # Aeq749 rows are a subset selected by eq749_row_indices from Aeq793_all
    idx749 = np.load(str(model_dir / "VQ_eq749_row_indices.npy"))
    sel = Aeq793_r2[idx749, :].tocsr()
    check("vq.Aeq749_is_row_subset_of_Aeq793", sparse_equal(Aeq749_r2, sel),
          {"shape": list(Aeq749_r2.shape), "diff": nnz_diff_report(Aeq749_r2, sel)})
    rank_Aeq749 = sparse_rank_fraction(Aeq749_r2)
    check("vq.Aeq749_rank_749_Q", rank_Aeq749 == 749, rank_Aeq749)
    check("vq.Aeq749_nnz", int(Aeq749_r2.nnz) == 12864, int(Aeq749_r2.nnz))
    check("vq.Aeq793_nnz", int(Aeq793_r2.nnz) == 16548, int(Aeq793_r2.nnz))
    check("vq.Aineq_eq_clean_ineq", sparse_equal(Aineq_r2, ineq44), nnz_diff_report(Aineq_r2, ineq44))
    check("vq.rhs_bpsd", bpsd_r2.shape == (33048,) and int(np.count_nonzero(bpsd_r2)) == 1
          and int(np.flatnonzero(bpsd_r2)[0]) == 3444 and float(bpsd_r2[3444]) == 1.0,
          {"shape": bpsd_r2.shape, "nz": np.flatnonzero(bpsd_r2).tolist()})
    check("vq.rhs_bineq", bineq_r2.shape == (44,) and int(np.count_nonzero(bineq_r2)) == 1
          and int(np.flatnonzero(bineq_r2)[0]) == 1 and float(bineq_r2[1]) == 1.0, np.flatnonzero(bineq_r2).tolist())
    check("vq.q_equals_raw_q", np.array_equal(q_r2, qraw), {"shape": q_r2.shape, "nz": np.flatnonzero(q_r2).tolist()})
    check("vq.psd_dims_len32", dims_r2.shape == (32,), dims_r2.shape)
    check("vq.psd_dims_first22_prior", list(map(int, dims_r2[:22])) == dims_prior, list(map(int, dims_r2[:22])))
    vq_dims_meta = [int(b["nreal"]) for b in meta_vq["blocks"]]
    check("vq.psd_dims_last10_vq", list(map(int, dims_r2[22:])) == [84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
          and vq_dims_meta == [84, 40, 24, 12, 48, 24, 48, 24, 96, 48], {"dims": list(map(int, dims_r2[22:])), "meta": vq_dims_meta})
    check("vq.total_psd_rows_33048", sum(int(d) * (int(d) + 1) // 2 for d in dims_r2) == 33048,
          sum(int(d) * (int(d) + 1) // 2 for d in dims_r2))
    check("vq.meta_total_rows_13552", int(meta_vq["total_rows"]) == 13552
          and sum(int(b["rows"]) for b in meta_vq["blocks"]) == 13552,
          {"total_rows": meta_vq.get("total_rows"), "sum_block_rows": sum(int(b["rows"]) for b in meta_vq["blocks"])})
    check("vq.psd_labels_count32_prefixes",
          labels.get("n_blocks") == 32 and labels.get("old_k_blocks") == 22 and labels.get("vq_blocks") == 10
          and labels.get("dims") == list(map(int, dims_r2)),
          {"n_blocks": labels.get("n_blocks"), "old_k_blocks": labels.get("old_k_blocks"), "vq_blocks": labels.get("vq_blocks")})
    # VQ blocks identical to Round-1 lead vq_blocks
    vq_identical = True
    detailed_vq = []
    for k in range(10):
        a = VQblocks_r1[f"R{k}"]
        b = VQblocks_r2[f"R{k}"]
        same = (a.dtype == b.dtype) and (a.shape == b.shape) and np.array_equal(a, b)
        vq_identical &= bool(same)
        detailed_vq.append({"block": k, "name": meta_vq["blocks"][k]["name"], "shape": list(b.shape),
                            "dtype": str(b.dtype), "rows": int(b.shape[0]), "nreal": int(meta_vq["blocks"][k]["nreal"]),
                            "meta_rows_match_d_d1_over_2": int(b.shape[0]) == int(meta_vq["blocks"][k]["nreal"]) * (int(meta_vq["blocks"][k]["nreal"]) + 1) // 2,
                            "equals_round1": bool(same),
                            "nnz": int(np.count_nonzero(b)), "finite": bool(np.isfinite(b).all()),
                            "min": float(b.min()), "max": float(b.max())})
    check("vq.blocks_equal_round1_lead_exactly", vq_identical, True)
    check("vq.blocks_all_finite_and_meta", all(d["finite"] and d["meta_rows_match_d_d1_over_2"] for d in detailed_vq), True)
    VQ_stack = sp.vstack([VQblocks_r2[f"R{k}"].astype(np.float64) for k in range(10)], format="csr")
    check("vq.blocks_stack_rows_13552_nnz_3194867", VQ_stack.shape == (13552, 4957) and int(VQ_stack.nnz) == 3194867,
          {"shape": list(VQ_stack.shape), "nnz": int(VQ_stack.nnz)})
    # bpsd prefix / suffix
    check("vq.bpsd_prefix_matches_raw", np.array_equal(bpsd_r2[:19496], b_psd_prior), True)
    check("vq.bpsd_suffix_zero", int(np.count_nonzero(bpsd_r2[19496:])) == 0, int(np.count_nonzero(bpsd_r2[19496:])))

    # ======================================================================
    # 5. Baseline (non-V_Q) model rebuilt from Round-1 artifacts
    # ======================================================================
    # Baseline 749-equality cleared model:
    #   variables n=4957
    #   equalities Aeq749 (749 rows), rhs 0
    #   inequalities Aineq44 (44 rows), rhs b_ineq
    #   PSD: 22 blocks, dims dims_prior, 19,496 svec rows, rhs b_psd_prior
    #   objective q = -e_p
    baseline = {
        "name": "B749 non-V_Q cleaned degree-4 K-lift (22 prior PSD blocks)",
        "n_vars": nvars,
        "Aeq": Aeq749_r2, "Aineq": Aineq_r2, "Apsd": Apsd_full_row[:19496],
        "b_psd": bpsd_r2[:19496], "b_ineq": bineq_r2, "q": q_r2,
        "psd_dims": list(map(int, dims_r2[:22])),
    }
    strengthened = {
        "name": "S749 V_Q-strengthened model (22 prior + 10 V_Q PSD blocks)",
        "n_vars": nvars,
        "Aeq": Aeq749_r2, "Aineq": Aineq_r2, "Apsd": Apsd_full_row,
        "b_psd": bpsd_r2, "b_ineq": bineq_r2, "q": q_r2,
        "psd_dims": list(map(int, dims_r2)),
    }
    check("baseline.Apsd_equals_cleaned_psd19496", sparse_equal(baseline["Apsd"], psd19496),
          nnz_diff_report(baseline["Apsd"], psd19496))
    check("baseline.Aineq_equals_cleaned_ineq44", sparse_equal(baseline["Aineq"], ineq44), True)
    check("baseline.bpsd_equals_raw_bpsd", np.array_equal(baseline["b_psd"], b_psd_prior), True)
    check("baseline.bineq_equals_raw_bineq", np.array_equal(baseline["b_ineq"], b_ineq), True)
    check("baseline.q_equals_raw_q", np.array_equal(baseline["q"], qraw), True)
    check("baseline.psd_dims_22", baseline["psd_dims"] == dims_prior, baseline["psd_dims"])

    # Strengthened = baseline + VQ rows? Verify exact stacking.
    # SIGN FINDING: Round-1 vq_blocks.npz stores R rows (R x = svec(K_V(x)));
    # the conic convention is A=-R. Round-2 export negates them: tail = -VQ_stack.
    neg_VQ_stack = (-VQ_stack).tocsr()
    check("strengthened.Apsd_tail_equals_negated_VQstack", sparse_equal(Apsd_full_row[19496:], neg_VQ_stack),
          nnz_diff_report(Apsd_full_row[19496:], neg_VQ_stack))
    check("strengthened.Apsd_tail_is_NOT_plus_VQstack", not sparse_equal(Apsd_full_row[19496:], VQ_stack),
          nnz_diff_report(Apsd_full_row[19496:], VQ_stack))
    Apsd_expected = sp.vstack([baseline["Apsd"], neg_VQ_stack], format="csr")
    check("strengthened.Apsd_equals_prior_plus_negated_VQstack", sparse_equal(Apsd_full_row, Apsd_expected),
          nnz_diff_report(Apsd_full_row, Apsd_expected))
    check("strengthened.bpsd_prefix_and_suffix", np.array_equal(bpsd_r2[:19496], baseline["b_psd"])
          and int(np.count_nonzero(bpsd_r2[19496:])) == 0, True)
    check("strengthened.same_variables_4957", Apsd_full_row.shape[1] == nvars and Aeq749_r2.shape[1] == nvars
          and Aineq_r2.shape[1] == nvars, nvars)
    check("strengthened.same_Aeq_and_Aineq_objects",
          sparse_equal(Aeq749_r2, baseline["Aeq"]) and sparse_equal(Aineq_r2, baseline["Aineq"])
          and np.array_equal(q_r2, baseline["q"]) and np.array_equal(bineq_r2, baseline["b_ineq"]), True)
    # column-major permutation check (full)
    check("colmajor.perm_is_permutation", np.array_equal(np.sort(perm_col_row), np.arange(33048)), True)
    Ac_check = Apsd_full_row[perm_col_row, :].tocsr()
    check("colmajor.full_equals_rowmajor_permuted", sparse_equal(Apsd_full_col, Ac_check),
          nnz_diff_report(Apsd_full_col, Ac_check))

    # ======================================================================
    # 6. Reduced 4208-variable model T and relations
    # ======================================================================
    T_red = load_npz_sparse(model_dir / "VQ_T_4208_float.npz").tocsr()
    piv_full = np.load(str(R1_W04 / "pivot_parameterization_full_4208.npz"))
    piv_cols = piv_full["pivot_cols"].astype(np.int64)
    free_cols = piv_full["free_cols"].astype(np.int64)
    N_row = piv_full["N_row"]; N_col = piv_full["N_col"]
    N_num = piv_full["N_num"]; N_den = piv_full["N_den"]
    check("reduced.T_shape_4957x4208", T_red.shape == (4957, 4208), list(T_red.shape))
    check("reduced.pivot_free_partition", len(piv_cols) == 749 and len(free_cols) == 4208
          and np.array_equal(np.sort(np.concatenate([piv_cols, free_cols])), np.arange(4957)),
          {"piv": len(piv_cols), "free": len(free_cols)})
    # build N rational matrix from arrays; compare T_red exactly
    Nmat = sp.csr_matrix((N_num / N_den, (N_row, N_col)), shape=(4957, 4208))
    check("reduced.T_equals_w04_N_float", max_abs_diff(T_red, Nmat) == 0.0,
          max_abs_diff(T_red, Nmat))
    check("reduced.T_nnz_18745", int(T_red.nnz) == 18745, int(T_red.nnz))
    # common denominator 8 integer N
    D = 8
    scale = (D // N_den).astype(np.int64)
    assert np.all(D % N_den == 0)
    Nint = sp.csr_matrix((N_num * scale, (N_row, N_col)), shape=(4957, 4208)).astype(np.int64)
    prod = (E793.astype(np.int64) @ Nint).tocsr()
    prod.data = np.abs(prod.data)
    prod.eliminate_zeros()
    check("reduced.Aeq793_at_Nint_exactly_zero", prod.nnz == 0, {"residual_nnz": int(prod.nnz),
          "max_abs": int(prod.data.max()) if prod.nnz else 0})
    prod2 = (Aeq749_r2.astype(np.int64) @ Nint).tocsr()
    prod2.data = np.abs(prod2.data)
    prod2.eliminate_zeros()
    check("reduced.Aeq749_at_Nint_exactly_zero", prod2.nnz == 0, {"residual_nnz": int(prod2.nnz)})

    Apsd_red_row = load_npz_sparse(model_dir / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
    Apsd_red_col = load_npz_sparse(model_dir / "VQ_red4208_Apsd_colmajor.npz").tocsr()
    Aineq_red = load_npz_sparse(model_dir / "VQ_red4208_Aineq44.npz").tocsr()
    q_red = np.load(str(model_dir / "VQ_red4208_q.npy"))
    bpsd_red = np.load(str(model_dir / "VQ_red4208_bpsd.npy"))
    bineq_red = np.load(str(model_dir / "VQ_red4208_bineq.npy"))
    dev_psd = max_abs_diff(Apsd_red_row, Apsd_full_row @ T_red)
    dev_ineq = max_abs_diff(Aineq_red, Aineq_r2 @ T_red)
    dev_q = float(np.max(np.abs(q_red - np.asarray(T_red.T @ q_r2).ravel())))
    check("reduced.Apsd_red_equals_full_at_T", dev_psd < 1e-9, dev_psd)
    check("reduced.Aineq_red_equals_full_at_T", dev_ineq < 1e-9, dev_ineq)
    check("reduced.qred_equals_Tt_q", dev_q < 1e-12, dev_q)
    check("reduced.bpsd_bineq_unchanged", np.array_equal(bpsd_red, bpsd_r2) and np.array_equal(bineq_red, bineq_r2), True)
    check("reduced.Apsd_red_nnz_6811320", int(Apsd_red_row.nnz) == 6811320 and int(Apsd_red_col.nnz) == 6811320,
          (int(Apsd_red_row.nnz), int(Apsd_red_col.nnz)))
    check("reduced.Aineq_red_nnz_202", int(Aineq_red.nnz) == 202, int(Aineq_red.nnz))
    # colmajor red permutation
    Acr = Apsd_red_row[perm_col_row, :].tocsr()
    check("colmajor.red_equals_rowmajor_permuted", sparse_equal(Apsd_red_col, Acr),
          nnz_diff_report(Apsd_red_col, Acr))
    # cross-check against w04 reduced_system_full_4208.npz
    w04_red = np.load(str(R1_W04 / "reduced_system_full_4208.npz"))
    # w04 reduced_system_* stores CSC (indptr length = ncols+1)
    Apsd_w04 = sp.csc_matrix((w04_red["A_psd_data"], w04_red["A_psd_indices"], w04_red["A_psd_indptr"]),
                             shape=tuple(int(x) for x in w04_red["A_psd_shape"])).tocsr()
    Aineq_w04 = sp.csc_matrix((w04_red["A_ineq_data"], w04_red["A_ineq_indices"], w04_red["A_ineq_indptr"]),
                              shape=tuple(int(x) for x in w04_red["A_ineq_shape"])).tocsr()
    check("reduced.w04_Apsd_nnz_867404", Apsd_w04.shape == (19496, 4208) and int(Apsd_w04.nnz) == 867404,
          {"shape": list(Apsd_w04.shape), "nnz": int(Apsd_w04.nnz)})
    check("reduced.red_first19496_matches_w04_reduced", sparse_equal(Apsd_red_row[:19496], Apsd_w04),
          nnz_diff_report(Apsd_red_row[:19496], Apsd_w04))
    check("reduced.w04_Aineq_matches", sparse_equal(Aineq_red, Aineq_w04), nnz_diff_report(Aineq_red, Aineq_w04))
    check("reduced.w04_q_matches", np.array_equal(q_red, w04_red["q"]), float(np.max(np.abs(q_red - w04_red["q"]))))
    check("reduced.w04_bpsd_matches", np.array_equal(bpsd_red[:19496], w04_red["b_psd"]), True)
    # Aineq @ T zero rows
    Aineq_T = (Aineq_r2 @ T_red).tocsr()
    zero_rows_T = [i for i in range(44) if Aineq_T.getrow(i).nnz == 0]
    report["ineq_reduced_zero_rows"] = zero_rows_T

    # ======================================================================
    # 7. Difference ledger
    # ======================================================================
    base_rows_total = 749 + 44 + 19496
    strength_rows_total = 749 + 44 + 33048
    base_nnz = int(Aeq749_r2.nnz) + int(Aineq_r2.nnz) + int(baseline["Apsd"].nnz)
    strength_nnz = int(Aeq749_r2.nnz) + int(Aineq_r2.nnz) + int(Apsd_full_row.nnz)
    ledger = {
        "baseline": {
            "description": "non-V_Q cleaned degree-4 K-lift, 749-equality basis, full 4957 variables",
            "variables": nvars,
            "equality_rows": 749, "equality_nnz": int(Aeq749_r2.nnz),
            "inequality_rows": 44, "inequality_nnz": int(Aineq_r2.nnz), "inequality_rhs_nnz": int(np.count_nonzero(bineq_r2)),
            "psd_blocks": 22, "psd_svec_rows": 19496,
            "psd_dims": list(map(int, dims_r2[:22])),
            "psd_nnz": int(baseline["Apsd"].nnz),
            "total_constraint_rows": base_rows_total,
            "total_matrix_nnz": base_nnz,
            "rhs_bpsd_nnz": int(np.count_nonzero(baseline["b_psd"])),
            "objective_q_nnz": int(np.count_nonzero(q_r2)),
            "cone_layout_if_stacked_Aeq_Aineq_Apsd": {"z": 749, "l": 44, "s": list(map(int, dims_r2[:22]))},
        },
        "strengthened": {
            "description": "same + 10 V_Q Gram localizer PSD blocks",
            "variables": nvars,
            "equality_rows": 749, "equality_nnz": int(Aeq749_r2.nnz),
            "inequality_rows": 44, "inequality_nnz": int(Aineq_r2.nnz),
            "psd_blocks": 32, "psd_svec_rows": 33048,
            "psd_dims": list(map(int, dims_r2)),
            "psd_nnz": int(Apsd_full_row.nnz),
            "total_constraint_rows": strength_rows_total,
            "total_matrix_nnz": strength_nnz,
            "rhs_bpsd_nnz": int(np.count_nonzero(bpsd_r2)),
            "objective_q_nnz": int(np.count_nonzero(q_r2)),
            "cone_layout_if_stacked_Aeq_Aineq_Apsd": {"z": 749, "l": 44, "s": list(map(int, dims_r2))},
        },
        "difference": {
            "variables_changed": 0,
            "equality_rows_added_or_removed": 0,
            "inequality_rows_added_or_removed": 0,
            "prior_psd_rows_modified": 0,
            "prior_psd_blocks_count_unchanged": 22,
            "psd_blocks_added": 10,
            "psd_svec_rows_added": 13552,
            "psd_rows_added_per_block": detailed_vq,
            "psd_nnz_added": int(VQ_stack.nnz),
            "total_rows_added": 13552,
            "total_nnz_added": int(VQ_stack.nnz),
            "rhs_added": "13,552 zeros (bpsd suffix); bineq, q unchanged",
            "objective_changed": False,
            "cones_added": "10 symmetric PSD blocks appended: dims [84,40,24,12,48,24,48,24,96,48]; "
                           "z=749,l=44 unchanged",
            "column_major_permutation_reorder_only": True,
            "sign": "added rows are the negated Round-1 R-blocks (-Rstack), matching the A=-R conic convention; "
                    "raw R-blocks themselves are byte-identical to Round-1",
        },
        "checks": {
            "shared_rows_exact_equal": {
                "Aeq749": sparse_equal(Aeq749_r2, baseline["Aeq"]),
                "Aineq44": sparse_equal(Aineq_r2, baseline["Aineq"]),
                "Apsd_rows_0_19495": sparse_equal(Apsd_full_row[:19496], baseline["Apsd"]),
                "b_psd_0_19495": bool(np.array_equal(bpsd_r2[:19496], baseline["b_psd"])),
                "b_ineq": bool(np.array_equal(bineq_r2, baseline["b_ineq"])),
                "q": bool(np.array_equal(q_r2, baseline["q"])),
            },
            "appended_VQ_rows_equal_negated_blocks_R0_to_R9": sparse_equal(Apsd_full_row[19496:], neg_VQ_stack),
            "appended_VQ_rows_are_NOT_positive_blocks_R0_to_R9": not sparse_equal(Apsd_full_row[19496:], VQ_stack),
            "round2_VQ_raw_blocks_equal_round1_lead_blocks": bool(vq_identical),
        },
        "sign_convention_finding": {
            "round1_vq_blocks_npz_stores": "R rows with R x = svec(K_V(x)) (positive svec coefficient map; helper _svec_rows_complex_psd returns R, not -R)",
            "round1_scs_vq_probe_py_usage": "stacked V[f'R{k}'] directly as A rows alongside prior Apsd rows (which use A=-R) -> inconsistent sign; under conic form A x + s=b this imposed svec(K_V(x)) <= 0 (K_V(x) <= 0) rather than K_V(x) >= 0",
            "round2_export_usage": "Apsd_vq = -vstack(vrows), restoring A=-R; verified Apsd_full[19496:] == -vstack(R0..R9) exactly (0 diff nnz) and != +vstack",
            "round2_export_comment": "export_vq_model.py line 'SIGN: R x = svec(K_V(x)); prior convention A=-R ... VQ rows corrected to -R (initial export had +R; erratum).'",
            "consequence": "Round-1 SCS diagnostic p=0.00016974 on the V_Q probe used the opposite-sign VQ PSD rows (not a valid V_Q-strengthened model); it is diagnostic only and must not be cited as a valid strengthened-model solve. Round-2 exported model has the corrected sign and is internally consistent.",
        },
        "reconciliation_with_round1_746_probe": {
            "round1_lead_tightened_basis": "A_aug_rows.npz 746 rows (exact rank 746; 27 old + 552 zero + 167 sum-rule basis, no cross rules)",
            "round2_interface_basis": "VQ_full_Aeq749.npz 749 rows (exact rank 749; adds 3 independent cross sum-rule rows)",
            "rank_746_basis": rank_Aaug746,
            "rank_749_basis": rank_Aeq749,
            "Aaug746_rowspace_subset_Aeq749": bool(rank_stack_746_793 == 749),
            "VQ_blocks_identical_between_round1_probe_and_round2_export": bool(vq_identical),
            "note": "The 10 VQ blocks are identical across Round 1 and Round 2. Round 1 SCS probe used the 746-equality basis; "
                    "Round 2 export uses the 749-equality basis. Both contain the 552 zero-variable unit rows; the difference is +3 valid cross sum rules.",
        },
        "verdict": "The strengthened V_Q model equals the independently rebuilt non-V_Q baseline in variables, "
                   "Aeq749, Aineq44, prior 19,496 PSD rows, bineq/q, and differs ONLY by appending the 10 V_Q PSD blocks "
                   "(13,552 svec rows, 3,194,867 nnz) and their 13,552 zero PSD rhs entries.",
    }
    check("ledger.no_unexpected_differences",
          ledger["checks"]["shared_rows_exact_equal"]["Aeq749"]
          and ledger["checks"]["shared_rows_exact_equal"]["Aineq44"]
          and ledger["checks"]["shared_rows_exact_equal"]["Apsd_rows_0_19495"]
          and ledger["checks"]["shared_rows_exact_equal"]["b_psd_0_19495"]
          and ledger["checks"]["shared_rows_exact_equal"]["b_ineq"]
          and ledger["checks"]["shared_rows_exact_equal"]["q"]
          and ledger["checks"]["appended_VQ_rows_equal_negated_blocks_R0_to_R9"]
          and ledger["checks"]["appended_VQ_rows_are_NOT_positive_blocks_R0_to_R9"]
          and ledger["checks"]["round2_VQ_raw_blocks_equal_round1_lead_blocks"], True)
    report["difference_ledger"] = ledger

    # ======================================================================
    # 8. Hash manifest verification of round2 model
    # ======================================================================
    sha_manifest = load_json(str(model_dir / "VQ_MODEL_SHA256.json"))
    hash_details = {}
    hash_all_ok = True
    entries = dict(sha_manifest.get("files", {}))
    entries.update(sha_manifest.get("extra_files", {}))
    for fname, rec in sorted(entries.items()):
        fp = model_dir / fname
        exists = fp.is_file()
        actual_sha = sha256_file(fp) if exists else None
        actual_bytes = fp.stat().st_size if exists else None
        ok = exists and actual_sha == rec.get("sha256") and actual_bytes == rec.get("bytes")
        hash_all_ok &= bool(ok)
        hash_details[fname] = {"exists": bool(exists), "sha_match": actual_sha == rec.get("sha256"),
                               "bytes_match": actual_bytes == rec.get("bytes"),
                               "actual_sha256": actual_sha, "actual_bytes": actual_bytes}
    check("hash.round2_model_manifest_all_match", hash_all_ok and len(entries) > 0, len(entries))
    report["hash_audit"] = {"entries_checked": len(entries), "all_match": bool(hash_all_ok), "files": hash_details}

    # ======================================================================
    # 9. Extra report sections for readability
    # ======================================================================
    report["vq_blocks_detail"] = detailed_vq
    report["reduced_4208_audit"] = {
        "T_shape": list(T_red.shape), "T_nnz": int(T_red.nnz),
        "T_equals_w04_rational_N_float_max_abs": 0.0,
        "Nint_common_denominator": 8,
        "Aeq793_at_Nint_residual_nnz": int(prod.nnz),
        "Aeq749_at_Nint_residual_nnz": int(prod2.nnz),
        "Apsd_red_shape": list(Apsd_red_row.shape), "Apsd_red_nnz": int(Apsd_red_row.nnz),
        "Apsd_red_colmajor_nnz": int(Apsd_red_col.nnz),
        "Aineq_red_shape": list(Aineq_red.shape), "Aineq_red_nnz": int(Aineq_red.nnz),
        "max_abs_Apsd_red_minus_full_at_T": dev_psd,
        "max_abs_Aineq_red_minus_full_at_T": dev_ineq,
        "max_abs_qred_minus_Tt_q": dev_q,
        "Aineq_at_T_zero_rows": zero_rows_T,
        "qred_nnz": int(np.count_nonzero(q_red)), "qred_nonzero_index": np.flatnonzero(q_red).tolist(),
        "bpsd_red_equals_full": bool(np.array_equal(bpsd_red, bpsd_r2)),
        "bineq_red_equals_full": bool(np.array_equal(bineq_red, bineq_r2)),
        "rowmajor_colmajor_exact": bool(sparse_equal(Apsd_full_col, Ac_check) and sparse_equal(Apsd_red_col, Acr)),
        "w04_reduced_cross_check": {
            "Apsd_w04_shape": list(Apsd_w04.shape), "Apsd_w04_nnz": int(Apsd_w04.nnz),
            "red_first19496_equals_w04_Apsd": bool(sparse_equal(Apsd_red_row[:19496], Apsd_w04)),
            "Aineq_red_equals_w04_Aineq": bool(sparse_equal(Aineq_red, Aineq_w04)),
            "qred_equals_w04_q": bool(np.array_equal(q_red, w04_red["q"])),
            "bpsd_red_prior_equals_w04_bpsd": bool(np.array_equal(bpsd_red[:19496], w04_red["b_psd"])),
        },
    }

    n_pass = sum(1 for c in CHECKS if c["passed"])
    n_fail = sum(1 for c in CHECKS if not c["passed"])
    report["checks_summary"] = {"total": len(CHECKS), "passed": n_pass, "failed": n_fail,
                                "failures": [c for c in CHECKS if not c["passed"]]}
    report["all_checks"] = CHECKS
    report["runtime_s"] = time.time() - t_start

    with open(OUT / "verification_report.json", "w") as fh:
        json.dump(report, fh, indent=2)
    with open(OUT / "difference_ledger.json", "w") as fh:
        json.dump(ledger, fh, indent=2)

    print("=== qd-p4-w05 Round-2: baseline rebuild + V_Q difference ledger ===")
    print(f"repo root        : {REPO}")
    print(f"raw export       : {RAW.relative_to(REPO)}")
    print(f"round2 VQ model  : {model_dir.relative_to(REPO)}")
    print(f"checks           : {n_pass}/{len(CHECKS)} passed, {n_fail} failed")
    print("\n[cleaned degree-4 model]")
    print(f"  raw A {Araw.shape}, stored nnz {raw_nnz_stored}, explicit zeros {raw_explicit_zeros}, true nnz {raw_true_nnz}")
    print(f"  cleaned: eq53 nnz {nnz_eq} (955 expected), ineq44 nnz {nnz_ineq} (251), psd19496 nnz {nnz_psd} (268671), total {int(Aord_csr.nnz)}")
    print(f"  Aord_clean zero columns: {int(np.sum(colnnz_Aord == 0))} (the 552 are forced-zero variables via unit equality rows, not zero columns of A)")
    print("\n[552 zero-variable elimination and exact Q ranks]")
    print(f"  zero cols {len(zero_cols_red)} breakdown {br}; unit rows in E793: {unit_rows_count} (= 552 new zero-variable unit rows + 3 old closed-orbit unit rows {extra_unit_cols}); "
          f"all 552 zero cols present as unit rows: {len(zero_set & unit_set) == 552 and not missing_unit_cols}")
    print(f"  rank old53 = {rank_eq53}; old53+552 = {rank_old_zero}; E778 = {rank_E778}; E793 = {rank_E793}; A_aug746 = {rank_Aaug746}")
    print(f"  nullities 4930 -> 4378 -> 4211 -> 4208")
    print("\n[44 inequality rows]")
    print(f"  rank coeff {rank_ineq}, rank augmented {rank_ineq_aug}, exact duplicate pairs {dup_pairs}")
    print("\n[baseline B749 vs strengthened S749]")
    print(f"  baseline    : vars {nvars}, rows {base_rows_total} = 749 eq + 44 ineq + 19496 PSD (22 blocks), nnz {base_nnz}")
    print(f"  strengthened: vars {nvars}, rows {strength_rows_total} = 749 eq + 44 ineq + 33048 PSD (32 blocks), nnz {strength_nnz}")
    print(f"  difference  : +10 PSD blocks, +13552 svec rows, +{int(VQ_stack.nnz)} nnz, RHS suffix zeros, objective/equalities/inequalities unchanged")
    print(f"  VQ raw R-blocks identical to Round-1 lead blocks: {bool(vq_identical)}; Round-2 appends -Rstack (sign-corrected A=-R convention)")
    print("  SIGN ERRATUM: Round-1 scs_vq_probe.py stacked +R rows with A=-R prior rows (opposite-sign VQ constraint); Round-2 export fixes to -R.")
    print(f"  corrected-sign tail == -Rstack: {sparse_equal(Apsd_full_row[19496:], neg_VQ_stack)}; tail == +Rstack: {sparse_equal(Apsd_full_row[19496:], VQ_stack)}")
    print("\n[reduced 4208 model]")
    print(f"  T shape {T_red.shape}, nnz {int(T_red.nnz)}; Aeq793 @ Nint == 0: residual_nnz {int(prod.nnz)}")
    print(f"  max|Apsd_red - Apsd_full@T| = {dev_psd:.3e}; max|Aineq_red - Aineq@T| = {dev_ineq:.3e}; max|qred - T^T q| = {dev_q:.3e}")
    print(f"  rowmajor/colmajor permutation exact for full and reduced; w04 reduced Apsd/Aineq/q/bpsd cross-check passed")
    print(f"  Aineq@T zero rows: {zero_rows_T}")
    print("\n[round2 model hash manifest]")
    print(f"  files checked {len(entries)}, all sha256+bytes match: {bool(hash_all_ok)}")
    print(f"\nreport: {OUT / 'verification_report.json'}")
    print(f"ledger: {OUT / 'difference_ledger.json'}")
    if n_fail:
        print("FAILURES:")
        for c in CHECKS:
            if not c["passed"]:
                print("  -", c["id"], c["detail"])
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
