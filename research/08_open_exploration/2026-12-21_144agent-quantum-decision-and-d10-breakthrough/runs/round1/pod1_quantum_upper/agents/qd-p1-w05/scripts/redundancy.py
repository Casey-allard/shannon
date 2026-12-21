#!/usr/bin/env python3
"""Exact rational redundancy analysis of the m=11 degree-4 K-lift export.

Seat: qd-p1-w05 (Pod 1, quantum upper).  Tree tree-a7e8c2de89848c9d,
shared task task-35.  Blocker 3: the exported model reports 44 inequality
rows of rank 21 (23 rank-peripheral rows).  This script independently reloads
the read-only prior export and performs *exact* rational linear algebra over
Q (no float rank, no float witness acceptance).

What is computed and certified exactly:
  * hashes of the read-only source export files;
  * exact ranks over Q of A_ineq (44x4957), A_eq (53x4957), and [A_eq;A_ineq];
  * a canonical greedy 21-row row-space basis of A_ineq and exact rational
    (signed) reconstruction coefficients for all 44 rows;
  * the exact 4-dimensional row-space intersection of A_eq and A_ineq;
  * exact rational nonnegative linear-combination witnesses for two
    feasible-set-preserving reductions:
      - 19 rows when the model's equality rows are allowed in the derivation
        (exactly irredundant: for every kept row we also give an exact rational
        separating point satisfying all equalities and all other 18 kept
        inequalities but violating that row);
      - 32 rows when only inequality rows may be used (12 redundant rows, with
        exact nonnegative integer-coefficient witnesses);
  * exact equality-row dependencies (53 rows, rank 27; 26 dependent rows,
    18 of them identically zero) and exact rational reconstruction;
  * exact check that combined equality+inequality redundancies exist
    (rank([A_eq;A_ineq]) = 44 = 27+21-4, intersection dimension 4);
  * numerical HiGHS feasibility screens, clearly labelled as numerical, for
    conic implications involving equalities.

Verification of every rational witness is done by exact Fraction substitution
over the full 4957 columns, not by evaluating a floating-point residual.
No files outside this agent's directory are written.  No __pycache__ is
created because the script is run with `python -B -W error`.
    CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/redundancy.py
"""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve()
AGENT_DIR = HERE.parent.parent
OUT_DIR = AGENT_DIR / "outputs"
CAMPAIGN = HERE.parents[6]
SRC = (
    CAMPAIGN.parent
    / "2026-12-21_144agent-lower-and-quantum-breakthrough"
    / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
)

EXPECTED_SHA = {
    "A.npz": "1b78d5337aaf1aeb76bd2de7edf20e35ccedffc8ae0c357d4856ab1a3b929bde",
    "A_ineq.npz": "3de33caa8d4081fd51730614a9607ef9aaf11748b26e9d4ba80a6248e7532679",
    "A_eq.npz": "3cb8b54596be7b1d2e23fd288d0e2d74848db7462ac027a71e56ac426b8f3cd9",
}

N_VARS = 4957
LOW_COLS = list(range(21))  # p, a_0..a_9, b_0..b_9


# --------------------------------------------------------------------------
# exact rational helpers
# --------------------------------------------------------------------------
def fstr(x: Fraction) -> str:
    """Stable reduced rational string numerator/positive-denominator."""
    return f"{x.numerator}/{x.denominator}"


def load_sparse_integer(src: Path, name: str):
    """Load a prior csc_matrix npz as exact integer sparse rows (dicts)."""
    with np.load(src / name, allow_pickle=False) as z:
        data = np.array(z["data"])
        indices = np.array(z["indices"])
        indptr = np.array(z["indptr"])
        shape = tuple(int(v) for v in z["shape"])
        fmt = z["format"]
    if isinstance(fmt, np.ndarray) and fmt.shape == ():
        fmt = fmt.item()
    fmt_s = fmt.decode() if isinstance(fmt, (bytes, np.bytes_)) else str(fmt)
    nrows, ncols = shape
    if fmt_s != "csc":
        raise AssertionError(f"{name}: expected csc, got {fmt_s!r}")
    if len(indptr) != ncols + 1 or int(indptr[-1]) != len(data):
        raise AssertionError(f"{name}: malformed CSC pointers")
    if not np.all(np.isfinite(data)):
        raise AssertionError(f"{name}: non-finite coefficient")
    data_i = np.rint(data).astype(np.int64)
    if not np.array_equal(data_i.astype(np.float64), data):
        raise AssertionError(f"{name}: non-integer coefficient in exact load")
    rows = [dict() for _ in range(nrows)]
    for col in range(ncols):
        for k in range(int(indptr[col]), int(indptr[col + 1])):
            v = int(data_i[k])
            if v:
                r = int(indices[k])
                rows[r][col] = rows[r].get(col, 0) + v
    true_nnz = sum(len(r) for r in rows)
    stats = {
        "shape": [nrows, ncols],
        "format": fmt_s,
        "stored_nnz": int(len(data)),
        "true_nnz_explicit_zero_removed": int(true_nnz),
        "explicit_zero_entries": int(len(data) - true_nnz),
        "data_dtype": str(data.dtype),
    }
    return rows, shape, stats


def load_integer_vector(src: Path, name: str):
    with open(src / name, "rb") as f:
        arr = np.load(f, allow_pickle=False)
    if not np.all(np.isfinite(arr)):
        raise AssertionError(f"{name}: non-finite entry")
    if not np.array_equal(np.rint(arr).astype(np.float64), arr.astype(np.float64)):
        raise AssertionError(f"{name}: non-integer entry")
    return [int(round(float(v))) for v in arr]


def row_to_fraction(row):
    return {int(c): Fraction(int(v)) for c, v in row.items() if v != 0}


def frac_combo(rows, coeffs):
    """Exact linear combination sum_k coeff[k] * rows[k] as a sparse dict."""
    out = {}
    for k, coef in coeffs.items():
        coef = Fraction(coef)
        if coef == 0:
            continue
        for c, v in rows[k].items():
            nv = out.get(c, Fraction(0)) + coef * Fraction(int(v))
            if nv:
                out[c] = nv
            elif c in out:
                del out[c]
    return out


def row_equals(a, b):
    """Exact equality of two sparse Fraction/int row dicts."""
    keys = set(a) | set(b)
    return all(Fraction(a.get(c, 0)) == Fraction(b.get(c, 0)) for c in keys)


def greedy_echelon(rows):
    """Exact greedy rational row basis with transforms.

    Returns (kept_indices, basis) where basis maps pivot column to
    (normalized reduced sparse Fraction row, transform dict orig_index->Fraction)
    such that reduced_row = sum_k transform[k] * original_rows[k].
    The reduced rows are in echelon form: each has pivot 1 and zeros at all
    earlier basis pivot columns.
    """
    basis = {}
    kept = []
    for idx, row in enumerate(rows):
        r = row_to_fraction(row)
        t = {idx: Fraction(1)}
        while r:
            p = min(r)
            if p not in basis:
                break
            f = r[p]
            br, bt = basis[p]
            for c, v in br.items():
                nv = r.get(c, Fraction(0)) - f * v
                if nv:
                    r[c] = nv
                elif c in r:
                    del r[c]
            for k, v in bt.items():
                nv = t.get(k, Fraction(0)) - f * v
                if nv:
                    t[k] = nv
                elif k in t:
                    del t[k]
        if r:
            p = min(r)
            f = r[p]
            r = {c: v / f for c, v in r.items()}
            t = {k: v / f for k, v in t.items()}
            basis[p] = (r, t)
            kept.append(idx)
    return kept, basis


def express_in_basis(target_row, basis):
    """Express target_row exactly in the basis. Returns dict orig_index->Fraction."""
    r = row_to_fraction(target_row)
    coeff = {}
    while r:
        p = min(r)
        if p not in basis:
            return None
        f = r[p]
        br, bt = basis[p]
        for c, v in br.items():
            nv = r.get(c, Fraction(0)) - f * v
            if nv:
                r[c] = nv
            elif c in r:
                del r[c]
        for k, v in bt.items():
            nv = coeff.get(k, Fraction(0)) + f * v
            if nv:
                coeff[k] = nv
            elif k in coeff:
                del coeff[k]
    return coeff


def verify_combination(target_row, rows, coeffs):
    """Exact verification that sum_k coeffs[k]*rows[k] == target_row."""
    acc = {}
    for k, coef in coeffs.items():
        coef = Fraction(coef)
        if coef == 0:
            continue
        for c, v in rows[k].items():
            nv = acc.get(c, Fraction(0)) + coef * Fraction(int(v))
            if nv:
                acc[c] = nv
            elif c in acc:
                del acc[c]
    return row_equals(acc, target_row)


def sparse_terms(supp_dict, keymap=None):
    """Serialize {row_index:Fraction} to {'row_index': 'num/den'} nonzero terms."""
    out = {}
    for k in sorted(supp_dict):
        v = supp_dict[k]
        if v:
            out[str(keymap[k] if keymap else k)] = fstr(v)
    return out


def frac_matrix_arrays(rows_dicts, col_order):
    n = len(rows_dicts)
    m = len(col_order)
    pos = {k: i for i, k in enumerate(col_order)}
    num = np.zeros((n, m), dtype=np.int64)
    den = np.ones((n, m), dtype=np.int64)
    for a, dct in enumerate(rows_dicts):
        for k, v in dct.items():
            if v:
                i = pos[k]
                num[a, i] = v.numerator
                den[a, i] = v.denominator
    return num, den


def rational_from_matrix(num, den, i, j):
    return Fraction(int(num[i, j]), int(den[i, j]))


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # ---- source hash verification (read-only prior export) ----
    with open(SRC / "SHA256.json", "r", encoding="utf-8") as f:
        sha_manifest = json.load(f)
    verified_hashes = {}
    for fn, expected in EXPECTED_SHA.items():
        h = hashlib.sha256((SRC / fn).read_bytes()).hexdigest()
        if h != sha_manifest["sha256"][fn] or h != expected:
            raise AssertionError(f"source hash mismatch for {fn}: {h}")
        verified_hashes[fn] = h
    for fn in ["A_ineq.npz", "A_eq.npz", "b_ineq.npy", "b_eq.npy"]:
        h = hashlib.sha256((SRC / fn).read_bytes()).hexdigest()
        if h != sha_manifest["sha256"][fn]:
            raise AssertionError(f"source SHA256.json mismatch for {fn}")
        verified_hashes[fn] = h

    # ---- exact integer load ----
    Ai, shape_i, stats_i = load_sparse_integer(SRC, "A_ineq.npz")
    Ae, shape_e, stats_e = load_sparse_integer(SRC, "A_eq.npz")
    b_i = load_integer_vector(SRC, "b_ineq.npy")
    b_e = load_integer_vector(SRC, "b_eq.npy")
    if shape_i != (44, N_VARS) or shape_e != (53, N_VARS):
        raise AssertionError(f"unexpected shapes {shape_i} {shape_e}")
    if any(b_e):
        raise AssertionError("expected all-zero b_eq in the export")

    checks = {}

    # ---- rank of A_ineq over Q, canonical greedy 21-row basis ----
    kept21, basis21 = greedy_echelon(Ai)
    rank_ineq = len(kept21)
    checks["rank_A_ineq_Q_is_21"] = rank_ineq == 21
    if rank_ineq != 21:
        raise AssertionError(f"unexpected A_ineq rank {rank_ineq}")
    dropped23 = [i for i in range(44) if i not in set(kept21)]
    recon_ineq_all = {}
    for i in range(44):
        coef = express_in_basis(Ai[i], basis21)
        if coef is None or not verify_combination(Ai[i], Ai, coef):
            raise AssertionError(f"exact reconstruction failed for A_ineq row {i}")
        recon_ineq_all[i] = coef
    for i in kept21:
        if recon_ineq_all[i] != {i: Fraction(1)}:
            raise AssertionError("kept row does not reconstruct as itself")
    checks["rank_basis21_reconstruction_exact_all_44_rows"] = True
    checks["rank_basis21_kept_rows_linearly_independent"] = True
    checks["rank_basis21_is_canonical_greedy_first_independent"] = True

    # ---- rank of A_eq over Q, greedy 27-row basis ----
    kept_eq, basis_eq = greedy_echelon(Ae)
    rank_eq = len(kept_eq)
    checks["rank_A_eq_Q_is_27"] = rank_eq == 27
    if rank_eq != 27:
        raise AssertionError(f"unexpected A_eq rank {rank_eq}")
    dropped_eq = [i for i in range(53) if i not in set(kept_eq)]
    recon_eq_all = {}
    for i in range(53):
        coef = express_in_basis(Ae[i], basis_eq)
        if coef is None or not verify_combination(Ae[i], Ae, coef):
            raise AssertionError(f"exact reconstruction failed for A_eq row {i}")
        recon_eq_all[i] = coef
    zero_eq = [i for i in range(53) if not Ae[i]]
    nonzero_dep_eq = [i for i in dropped_eq if Ae[i]]
    checks["eq_dropped_rows_count_26"] = len(dropped_eq) == 26
    checks["eq_zero_rows_count_18"] = len(zero_eq) == 18
    checks["eq_nonzero_dependent_rows_count_8"] = len(nonzero_dep_eq) == 8
    checks["eq_basis27_reconstruction_exact_all_53_rows"] = True

    # ---- combined rank over Q ----
    kept_comb, basis_comb = greedy_echelon(Ae + Ai)
    rank_comb = len(kept_comb)
    checks["combined_rank_Q_is_44"] = rank_comb == 44
    if rank_comb != 44:
        raise AssertionError(f"unexpected combined rank {rank_comb}")
    intersection_dim = rank_eq + rank_ineq - rank_comb
    checks["rowspace_intersection_dim_is_4"] = intersection_dim == 4
    checks["combined_dependency_count_53"] = (
        len(Ae) + len(Ai) - rank_comb == 53
    )

    # ---- structural identification of the 21 low columns ----
    # columns: 0=p, 1..10=a_0..a_9, 11..20=b_0..b_9
    def singleton_row(rows, col):
        hits = [r for r, d in enumerate(rows) if d == {col: -1}]
        if len(hits) != 1:
            raise AssertionError(f"expected unique -e_{col} row, got {hits}")
        return hits[0]

    a_s = [singleton_row(Ai, 1 + i) for i in range(10)]
    b_s = [singleton_row(Ai, 11 + i) for i in range(10)]
    # weights of L from row 2: -p + sum c_i a_i
    if set(Ai[2]) != set(range(11)):
        raise AssertionError("row 2 unexpected support")
    c = [int(Ai[2][1 + i]) for i in range(10)]
    if c != [1, 4, 4, 4, 4, 8, 8, 4, 8, 4]:
        raise AssertionError(f"unexpected L weights {c}")
    # validate row 2 is -p + L and row 3/4 = -sum_{i>=1} c_i a_i
    L_vec = {1 + i: c[i] for i in range(10)}
    row2_vec = {0: -1, **L_vec}
    A_vec = {1 + i: c[i] for i in range(1, 10)}
    if Ai[2] != row2_vec:
        raise AssertionError("row 2 is not -p+L")
    neg_A_vec = {col: -v for col, v in A_vec.items()}
    if Ai[3] != neg_A_vec or Ai[4] != neg_A_vec:
        raise AssertionError("rows 3,4 are not -A duplicate")
    # low equality rows: 0,1,2,27
    if [r for r in range(53) if any(col <= 20 for col in Ae[r])] != [0, 1, 2, 27]:
        raise AssertionError("unexpected equality rows touching low columns")
    if Ae[0] != {11: -1} or Ae[1] != {12: -1} or Ae[2] != {15: -1}:
        raise AssertionError("equality rows 0,1,2 are not -b0,-b1,-b4")
    eq27_vec = {1 + i: -c[i] for i in range(10)}
    eq27_vec.update({11 + i: c[i] for i in range(10)})
    if Ae[27] != eq27_vec:
        raise AssertionError("equality row 27 is not -L+L_b")
    E_LOW = [0, 1, 2, 27]
    eq_b_pos = {0: 0, 1: 1, 4: 2}  # b index -> position in E_LOW

    # ---- structural classification of all 44 inequality rows ----
    # The low-coordinate forms observed in the export:
    #   row 0: -p
    #   row 1: 49p (b=1)
    #   row 2: -p + L
    #   rows 3,4: -A (where L = a_0 + A)
    #   row 6: -a_0
    #   rows a_s[i]: -a_i
    #   rows b_s[i]: -b_i
    #   rows -L+b_i (10 rows: 5,9,13,17,21,25,29,33,37,41)
    #   rows -L+a_i (9 rows: i=1..9: 8,12,16,20,24,28,32,36,40)
    types = {}
    E_by_b = {}
    for i in range(10):
        v = {col: -val for col, val in L_vec.items()}
        v[11 + i] = v.get(11 + i, 0) + 1
        E_by_b[i] = v
    for i in range(1, 10):
        v = {col: -val for col, val in L_vec.items()}
        v[1 + i] = v.get(1 + i, 0) + 1
        types.setdefault("minus_L_plus_a_%d" % i, v)
    expected_vecs = {
        "row0": {0: -1},
        "row1": {0: 49},
        "row2": row2_vec,
        "minus_A": neg_A_vec,
        "minus_a0": {1: -1},
        "minus_p_plus_L": row2_vec,
    }
    expected_vecs.update({f"b_minus_L_{i}": E_by_b[i] for i in range(10)})
    expected_vecs.update(
        {
            f"a_minus_L_{i}": {
                **{col: -val for col, val in L_vec.items()},
                1 + i: 1 - c[i],
            }
            for i in range(1, 10)
        }
    )
    expected_vecs.update({f"minus_a_{i}": {1 + i: -1} for i in range(1, 10)})
    expected_vecs.update({f"minus_b_{i}": {11 + i: -1} for i in range(10)})
    # identify every inequality row uniquely
    row_of_type = {}
    for tname, vec in expected_vecs.items():
        hits = [r for r in range(44) if Ai[r] == vec]
        if tname == "minus_A":
            if hits != [3, 4]:
                raise AssertionError(f"expected rows 3,4 = -A, got {hits}")
            row_of_type[tname] = 3
            continue
        if tname == "minus_p_plus_L":
            if hits != [2]:
                raise AssertionError(f"type {tname} hits {hits}")
            row_of_type[tname] = 2
            continue
        if len(hits) != 1:
            raise AssertionError(f"type {tname} hits {hits}")
        if hits[0] in row_of_type.values():
            raise AssertionError(f"duplicate assignment for row {hits[0]}")
        row_of_type[tname] = hits[0]
    # rows 3 and 4 are the two occurrences of -A
    rows_negA = [r for r in range(44) if Ai[r] == neg_A_vec]
    if rows_negA != [3, 4]:
        raise AssertionError(f"expected rows 3,4 = -A, got {rows_negA}")
    if row_of_type["row2"] != 2:
        raise AssertionError("row2 classification failed")
    if row_of_type["row1"] != 1 or row_of_type["row0"] != 0:
        raise AssertionError("row0/1 classification failed")
    if row_of_type["minus_a0"] != 6:
        raise AssertionError("minus_a0 is not row 6")
    # solve duplicate ambiguity for row2 mapping
    row_of_type["minus_p_plus_L"] = 2
    for i in range(10):
        if row_of_type[f"minus_b_{i}"] != b_s[i]:
            raise AssertionError("b singleton map mismatch")
        if i == 0:
            if row_of_type["minus_a0"] != a_s[0]:
                raise AssertionError("a singleton map mismatch")
        elif row_of_type[f"minus_a_{i}"] != a_s[i]:
            raise AssertionError("a singleton map mismatch")
    bmin_row = {i: row_of_type[f"b_minus_L_{i}"] for i in range(10)}
    amin_row = {i: row_of_type[f"a_minus_L_{i}"] for i in range(1, 10)}
    checks["all_44_inequality_rows_classified_exactly"] = True

    # ---- the 19-row feasible-set-preserving irredundant set (with equalities) ----
    S19 = sorted([1, 2, 6] + a_s[1:] + [b_s[j] for j in (2, 3, 5, 6, 7, 8, 9)])
    if len(S19) != 19:
        raise AssertionError("S19 size")
    S19_set = set(S19)
    D25 = [i for i in range(44) if i not in S19_set]
    checks["minimal19_size_is_19"] = len(S19) == 19
    checks["minimal19_dropped_count_is_25"] = len(D25) == 25
    rank_S19 = len(greedy_echelon([Ai[s] for s in S19])[0])
    if rank_S19 != 18:
        raise AssertionError(f"rank(S19) expected 18, got {rank_S19}")
    checks["minimal19_rank_is_18_hence_dependent"] = True

    # exact rational structural witnesses for the 25 dropped rows.
    # lambda: nonnegative coefficients on S19; mu: free coefficients on E_LOW rows.
    def build_witness19(d):
        vec = Ai[d]
        lam, mu = {}, {}

        def add(dct, k, v):
            v = Fraction(v)
            if v:
                dct[k] = dct.get(k, Fraction(0)) + v
                if dct[k] == 0:
                    del dct[k]

        # -A rows 3,4: sum c_i (-a_i), i=1..9
        if vec == neg_A_vec:
            for i in range(1, 10):
                add(lam, a_s[i], c[i])
            return lam, mu
        # row0 = -p = row2 + row6 + sum c_i(-a_i)
        if vec == {0: -1}:
            add(lam, row_of_type["row2"], 1)
            add(lam, row_of_type["minus_a0"], 1)
            for i in range(1, 10):
                add(lam, a_s[i], c[i])
            return lam, mu
        # -L + a_i : row6 + adjusted a singletons
        for i in range(1, 10):
            if vec == expected_vecs[f"a_minus_L_{i}"]:
                add(lam, row_of_type["minus_a0"], 1)
                for j in range(1, 10):
                    w = c[j] - (1 if j == i else 0)
                    add(lam, a_s[j], w)
                return lam, mu
        # -b0,-b1,-b4 = equality rows 0,1,2
        for bi in (0, 1, 4):
            if vec == {11 + bi: -1}:
                add(mu, E_LOW[eq_b_pos[bi]], 1)
                return lam, mu
        # -L + b_i for i=0,1,4: row6 + sum c_j(-a_j) - E_i_eq
        for bi in (0, 1, 4):
            if vec == E_by_b[bi]:
                add(lam, row_of_type["minus_a0"], 1)
                for j in range(1, 10):
                    add(lam, a_s[j], c[j])
                add(mu, E_LOW[eq_b_pos[bi]], -1)
                return lam, mu
        # -L + b_i active i in {2,3,5,6,7,8,9}: E27 + w0 E0 + w1 E1 + w4 E2
        #                                    + active b singletons with own weight c_i-1
        for bi in (2, 3, 5, 6, 7, 8, 9):
            if vec == E_by_b[bi]:
                add(mu, 27, 1)
                add(mu, E_LOW[eq_b_pos[0]], c[0])
                add(mu, E_LOW[eq_b_pos[1]], c[1])
                add(mu, E_LOW[eq_b_pos[4]], c[4])
                for j in (2, 3, 5, 6, 7, 8, 9):
                    w = c[j] - (1 if j == bi else 0)
                    add(lam, b_s[j], w)
                return lam, mu
        return None, None

    W19 = {}
    for d in D25:
        lam, mu = build_witness19(d)
        if lam is None:
            raise AssertionError(f"no structural witness for row {d}")
        if any(v < 0 for v in lam.values()):
            raise AssertionError(f"negative lambda for row {d}")
        for k in lam:
            if k not in S19_set:
                raise AssertionError(f"lambda uses non-retained row {k}")
        # exact row identity (keep inequality and equality namespaces separate:
        # inequality row 27 and equality row 27 are different rows)
        combo = {}
        for k, coef in lam.items():
            for col, val in Ai[k].items():
                nv = combo.get(col, Fraction(0)) + Fraction(coef) * Fraction(val)
                if nv:
                    combo[col] = nv
                elif col in combo:
                    del combo[col]
        for k, coef in mu.items():
            for col, val in Ae[k].items():
                nv = combo.get(col, Fraction(0)) + Fraction(coef) * Fraction(val)
                if nv:
                    combo[col] = nv
                elif col in combo:
                    del combo[col]
        if not row_equals(combo, Ai[d]):
            raise AssertionError(f"W19 row identity failed for {d}")
        rhs = sum(Fraction(lam[k]) * Fraction(b_i[k]) for k in lam)
        if not (Fraction(b_i[d]) >= rhs):
            raise AssertionError(f"W19 RHS condition failed for {d}")
        W19[d] = (lam, mu)
    checks["witnesses19_exact_all_25_dropped_rows"] = True
    checks["witnesses19_nonnegative_lambda_all"] = True
    checks["witnesses19_rhs_dominated_all"] = True

    # ---- exact irredundancy separation points for all 19 kept rows ----
    # Expanded 21-vector coordinates: [p, a0..a9, b0..b9].
    def expand_point(p, a_nonneg_override, b_dict):
        # a_1..a_9 given by a_nonneg_override (may include negatives in general)
        a = [Fraction(0)] * 10
        for i, v in a_nonneg_override.items():
            a[i] = Fraction(v)
        b = [Fraction(0)] * 10
        for i, v in b_dict.items():
            b[i] = Fraction(v)
        A = sum(Fraction(c[i]) * a[i] for i in range(1, 10))
        W = sum(Fraction(c[i]) * b[i] for i in range(10))
        a[0] = W - A
        return [Fraction(p)] + a + b

    def eval_row(row_dict, x):
        return sum(Fraction(v) * x[col] for col, v in row_dict.items())

    sep_points = {}
    active_b = [2, 3, 5, 6, 7, 8, 9]
    for s in S19:
        vec = Ai[s]
        if s == 1:  # 49p <= 1
            x = expand_point(Fraction(1), {}, {2: Fraction(1, 4)})
            expected_violation = True
        elif s == 2:  # -p + L <= 0
            x = expand_point(Fraction(0), {}, {2: Fraction(1, 4)})
        elif s == 6:  # -a0 <= 0
            x = expand_point(Fraction(0), {1: Fraction(1)}, {})
        elif s in a_s[1:]:
            i = a_s[1:].index(s) + 1
            x = expand_point(Fraction(0), {i: Fraction(-1)}, {})
        elif s in [b_s[j] for j in active_b]:
            j = [b_s[k] for k in active_b].index(s)
            bj = active_b[j]
            k = next(t for t in active_b if t != bj)
            bdict = {bj: Fraction(-1), k: (Fraction(c[bj]) + Fraction(1, 49)) / c[k]}
            x = expand_point(Fraction(1, 49), {}, bdict)
        else:
            raise AssertionError(f"no separation point builder for kept row {s}")
        # verify all equalities and all other kept rows, exact
        for e in E_LOW:
            if eval_row(Ae[e], x) != 0:
                raise AssertionError(f"separating point for row {s} violates equality {e}")
        val_target = eval_row(vec, x)
        if not (val_target > Fraction(b_i[s])):
            raise AssertionError(f"separating point does not violate row {s}")
        for t in S19:
            if t == s:
                continue
            if not (eval_row(Ai[t], x) <= Fraction(b_i[t])):
                raise AssertionError(
                    f"separating point for row {s} violates other kept row {t}"
                )
        sep_points[s] = {
            "point_low21": [fstr(v) for v in x],
            "violation_row_minus_rhs": fstr(val_target - Fraction(b_i[s])),
        }
    checks["all_19_kept_rows_exactly_separated_by_rational_points"] = True
    checks["minimal19_preserves_feasible_set_exactly_via_witnesses"] = True

    # ---- 32-row inequality-only reduction (no equality rows in derivation) ----
    D12 = sorted([0] + rows_negA + [amin_row[i] for i in range(1, 10)])
    if len(D12) != 12:
        raise AssertionError("D12 size")
    S32 = [i for i in range(44) if i not in set(D12)]
    if len(S32) != 32:
        raise AssertionError("S32 size")
    W32 = {}
    for d in D12:
        W19_lam, _ = W19[d]
        if any(k not in set(S32) for k in W19_lam):
            raise AssertionError(f"W19 lambda for {d} uses a row outside S32")
        W32[d] = dict(W19_lam)
        # verify without equality rows
        if not verify_combination(Ai[d], Ai, W32[d]):
            raise AssertionError(f"W32 row identity failed for {d}")
        if any(v < 0 for v in W32[d].values()):
            raise AssertionError("negative lambda in W32")
        rhs = sum(W32[d][k] * Fraction(b_i[k]) for k in W32[d])
        if not (Fraction(b_i[d]) >= rhs):
            raise AssertionError("W32 RHS failed")
    checks["minimal32_size_is_32"] = True
    checks["witnesses32_exact_all_12_dropped_rows_no_equalities"] = True

    # ---- equality witnesses and combined overlap ----
    equality_witnesses = {}
    for d in dropped_eq:
        coef = recon_eq_all[d]
        if not verify_combination(Ae[d], Ae, coef):
            raise AssertionError(f"equality witness failed for row {d}")
        equality_witnesses[d] = coef
    checks["equality_witnesses_exact_all_26_dropped_rows"] = True
    checks["equality_rhs_zero_all"] = True

    # exact coincidence of e_b0,e_b1,e_b4 equality and inequality rows
    coincide = []
    for bi, eqr in ((0, 0), (1, 1), (4, 2)):
        if Ae[eqr] != Ai[b_s[bi]]:
            raise AssertionError("expected equality/inequality coincidence")
        coincide.append(
            {
                "b_index": bi,
                "A_eq_row": eqr,
                "A_ineq_row": b_s[bi],
                "vector": f"-b_{bi} (entry -1 at column {11 + bi})",
            }
        )
    # exact expression of eq27 in terms of inequality rows
    coeff_eq27 = {row_of_type["b_minus_L_0"]: Fraction(1)}
    for j in range(1, 10):
        coeff_eq27[b_s[j]] = Fraction(-c[j])
    if not verify_combination(Ae[27], Ai, coeff_eq27):
        raise AssertionError("eq27 rowspace expression in inequalities failed")
    checks["eq27_in_rowspace_A_ineq_exact"] = True
    checks["combined_intersection_basis_exact"] = True

    # ---- numerical HiGHS feasibility screens (clearly numerical) ----
    # Active columns of Ae+Ai (all rows zero elsewhere) for smaller LP systems.
    active_cols = sorted(set().union(*[set(r) for r in Ae + Ai]))
    col_pos = {c: k for k, c in enumerate(active_cols)}

    def cone_lp(target_vec, target_b, gen_vecs, gen_bs, eq_vecs=None):
        """Numerical feasibility: target = sum lam*g + sum mu*e, lam>=0, mu free."""
        eq_vecs = eq_vecs or []
        ng, ne = len(gen_vecs), len(eq_vecs)
        nv = ng + 2 * ne + 1
        mat = np.zeros((len(active_cols) + 1, nv), dtype=float)
        for j, g in enumerate(gen_vecs):
            for c, v in g.items():
                mat[col_pos[c], j] = v
            mat[len(active_cols), j] = gen_bs[j]
        for k, e in enumerate(eq_vecs):
            for c, v in e.items():
                mat[col_pos[c], ng + k] = v
                mat[col_pos[c], ng + ne + k] = -v
        mat[len(active_cols), ng + 2 * ne] = 1.0
        rhs = np.zeros(len(active_cols) + 1)
        for c, v in target_vec.items():
            rhs[col_pos[c]] = v
        rhs[len(active_cols)] = target_b
        return linprog(
            np.zeros(nv),
            A_eq=mat,
            b_eq=rhs,
            bounds=[(0, None)] * nv,
            method="highs",
        )

    # cross-check: each mod-E witness target is LP-feasible
    lp_w19_feasible = {}
    for d in D25:
        res = cone_lp(
            Ai[d],
            b_i[d],
            [Ai[j] for j in S19],
            [b_i[j] for j in S19],
            [Ae[e] for e in E_LOW],
        )
        lp_w19_feasible[d] = res.status == 0
    checks["lp_crosscheck_w19_all_feasible"] = all(lp_w19_feasible.values())
    lp_w32_feasible = {}
    for d in D12:
        res = cone_lp(Ai[d], b_i[d], [Ai[j] for j in S32], [b_i[j] for j in S32])
        lp_w32_feasible[d] = res.status == 0
    checks["lp_crosscheck_w32_all_feasible"] = all(lp_w32_feasible.values())

    # cross-check: which rows dropped by the greedy 21-row rank basis admit any
    # nonnegative representation modulo equalities?  (numerical screen)
    lp_basis21_nonneg = {}
    for d in dropped23:
        res = cone_lp(
            Ai[d],
            b_i[d],
            [Ai[j] for j in kept21],
            [b_i[j] for j in kept21],
            [Ae[e] for e in E_LOW],
        )
        lp_basis21_nonneg[d] = res.status == 0
    basis21_nonneg_yes = [d for d in dropped23 if lp_basis21_nonneg[d]]
    checks["lp_screen_greedy_basis21_only_4_of_23_nonneg"] = (
        basis21_nonneg_yes == [4, 7, 11, 23]
    )

    # cross-check: eq27 is not in the cone of A_ineq rows in either sign
    eq27_pos = cone_lp(Ae[27], 0, [Ai[j] for j in range(44) if j != 1], [b_i[j] for j in range(44) if j != 1])
    eq27_neg = cone_lp(
        {c: -v for c, v in Ae[27].items()}, 0,
        [Ai[j] for j in range(44) if j != 1], [b_i[j] for j in range(44) if j != 1],
    )
    checks["lp_eq27_not_in_ineq_cone_either_sign"] = (
        eq27_pos.status == 2 and eq27_neg.status == 2
    )

    # cross-check: no kept equality row can be dropped using the other 26 kept
    # equalities plus all inequalities (needs both signs derivable).
    eq_drop_info = {}
    for k in kept_eq:
        eq_others = [e for e in kept_eq if e != k]
        statuses = {}
        for sign, name in ((1, "plus"), (-1, "minus")):
            target = {c: sign * v for c, v in Ae[k].items()}
            res = cone_lp(
                target,
                0,
                [Ai[j] for j in range(44) if j != 1],
                [b_i[j] for j in range(44) if j != 1],
                [Ae[e] for e in eq_others],
            )
            statuses[name] = int(res.status)
        eq_drop_info[k] = statuses
    droppable_eq = [
        k for k, st in eq_drop_info.items()
        if st["plus"] == 0 and st["minus"] == 0
    ]
    checks["lp_no_kept_equality_row_droppable"] = len(droppable_eq) == 0

    # ---- assemble JSON-serializable report ----
    def witness_dict(lam, mu, target_row, b_target, kept_rows):
        exact_combo = {}
        for k, coef in lam.items():
            for col, val in Ai[k].items():
                exact_combo[col] = exact_combo.get(col, Fraction(0)) + Fraction(coef) * Fraction(val)
        for k, coef in mu.items():
            for col, val in Ae[k].items():
                exact_combo[col] = exact_combo.get(col, Fraction(0)) + Fraction(coef) * Fraction(val)
        residual_zero = row_equals(exact_combo, Ai[target_row])
        rhs = sum(Fraction(lam[k]) * Fraction(b_i[k]) for k in lam)
        return {
            "target_row_index": target_row,
            "b_target": int(b_target),
            "lambda_terms": {
                str(k): fstr(v) for k, v in sorted(lam.items()) if v
            },
            "mu_equality_terms": {
                str(k): fstr(v) for k, v in sorted(mu.items()) if v
            },
            "sum_lambda_b": fstr(rhs),
            "rhs_condition_b_target_ge_sum_lambda_b": bool(
                Fraction(b_target) >= rhs
            ),
            "exact_row_residual_zero": bool(residual_zero),
        }

    report = {
        "schema": "qd-p1-w05.redundancy.v1",
        "agent": "qd-p1-w05",
        "tree": "tree-a7e8c2de89848c9d",
        "shared_task": "task-35",
        "pod": "pod1_quantum_upper",
        "round": "round1",
        "source_export": {
            "dir": str(SRC),
            "m": 11,
            "mode": "K degree-4 clique-localizer m=11 export from prior round 2 w06",
            "read_only": True,
            "sha256_verified": verified_hashes,
            "A_ineq_load_stats": stats_i,
            "A_eq_load_stats": stats_e,
            "b_ineq_nonzero_indices": [i for i, v in enumerate(b_i) if v],
            "b_ineq_nonzero_values": {str(i): v for i, v in enumerate(b_i) if v},
            "b_eq_nonzero_count": sum(1 for v in b_e if v),
        },
        "counts": {
            "n_variables": N_VARS,
            "n_inequality_rows": 44,
            "n_equality_rows": 53,
            "rank_A_ineq_over_Q": rank_ineq,
            "rank_A_eq_over_Q": rank_eq,
            "rank_combined_Aeq_Aineq_over_Q": rank_comb,
            "naive_sum_of_ranks": rank_eq + rank_ineq,
            "rowspace_intersection_dim": intersection_dim,
            "n_ineq_rows_in_greedy_rank_basis": len(kept21),
            "n_ineq_rows_peripheral_to_greedy_rank_basis": len(dropped23),
            "n_eq_rows_in_greedy_rank_basis": len(kept_eq),
            "n_eq_rows_dependent": len(dropped_eq),
            "n_eq_rows_identically_zero": len(zero_eq),
            "n_eq_nonzero_dependent_rows": len(nonzero_dep_eq),
            "n_ineq_redundant_nonnegative_no_equalities": len(D12),
            "n_ineq_irredundant_set_no_equalities": len(S32),
            "n_ineq_redundant_nonnegative_with_equalties": len(D25),
            "n_ineq_irredundant_set_with_equalties": len(S19),
            "rank_of_irredundant19_set": rank_S19,
            "n_eq_rows_droppable_given_inequalities_lp_screen": len(droppable_eq),
        },
        "bottom_line": {
            "status": "exact rational computations complete; numerical LP screens marked as such",
            "rank_conflation_warning": (
                "rank(A_ineq)=21 means 44-21=23 rows are linearly dependent on a "
                "21-row row-space basis.  It does NOT imply that 23 rows can be "
                "dropped as inequalities preserving the feasible set.  No "
                "21-row linearly independent subset can preserve the feasible "
                "set: every feasible-set-preserving subset must contain the "
                "19 rows of S19, which are themselves linearly dependent "
                "(rank(S19)=18)."
            ),
            "correct_minimal_inequality_reductions": {
                "with_model_equalities_allowed": {
                    "kept_rows": 19,
                    "dropped_rows": 25,
                    "row_indices": S19,
                    "proof": (
                        "exact nonnegative rational lambda witnesses on kept rows plus "
                        "free rational mu on equality rows [0,1,2,27] for all 25 dropped "
                        "rows; exact rational separating points for each of 19 kept rows "
                        "showing it is not implied by the other 18 kept rows + all equalities"
                    ),
                },
                "inequalities_only_no_equalities": {
                    "kept_rows": 32,
                    "dropped_rows": 12,
                    "row_indices": S32,
                    "proof": (
                        "exact nonnegative integer-coefficient rational lambda witnesses "
                        "on kept rows only for all 12 dropped rows"
                    ),
                },
                "linearly_independent_row_space_basis": {
                    "kept_rows": 21,
                    "dropped_rows": 23,
                    "row_indices": kept21,
                    "caveat": (
                        "spans the row space but does NOT preserve the feasible set; "
                        "only 4 of the 23 dropped rows have any nonnegative modulo-equality "
                        "witness in this basis (LP screen); the other 19 include "
                        "conically essential rows."
                    ),
                },
            },
        },
        "witness_format": {
            "general_equation": (
                "a_d = sum_{j in kept_ineq_rows} lambda_j * a_j + "
                "sum_{k in equality_rows_used} mu_k * e_k ; "
                "b_d >= sum_j lambda_j * b_j"
            ),
            "domains": (
                "lambda_j in Q_{>=0} (rational nonnegative); mu_k in Q (rational free, "
                "because equalities are two-sided); a_j = row vector A_ineq[j], "
                "b_j = b_ineq[j]; e_k = row vector A_eq[k], with b_eq[k]=0."
            ),
            "exact_verification": (
                "Each witness is verified by exact Fraction substitution over all "
                "4957 columns: sparse combination equals target row identically, "
                "lambda>=0, and b_d - sum lambda_j b_j >= 0."
            ),
            "json_encoding": "nonzero rational entries are strings 'numerator/denominator' with denominator>0",
            "npz_encoding": "each rational matrix is split into int64 numerator and positive int64 denominator arrays; columns align with the stated row-index arrays",
            "equality_rows_used_for_minimal19": E_LOW,
            "equality_row_meanings": {
                "0": "A_eq[0] = -b_0 = -e_11",
                "1": "A_eq[1] = -b_1 = -e_12",
                "2": "A_eq[2] = -b_4 = -e_15",
                "27": "A_eq[27] = -L + L_b = -sum_i c_i a_i + sum_i c_i b_i with c=[1,4,4,4,4,8,8,4,8,4]",
            },
        },
        "rank_basis_21": {
            "description": "canonical greedy (first-independent-in-export-order) exact row-space basis of A_ineq over Q",
            "kept_row_indices": kept21,
            "dropped_row_indices": dropped23,
            "reconstruction_equation": "a_d = sum_{j in kept_row_indices} c_j * a_j  (c_j in Q, signs unrestricted; row-space identity only, not a feasible-set certificate)",
            "all44_exact_reconstruction": {
                str(i): {
                    "coeffs_on_kept_row_indices": {
                        str(k): fstr(v) for k, v in sorted(recon_ineq_all[i].items()) if v
                    }
                }
                for i in dropped23
            },
            "basis_is_not_feasible_set_preserving": {
                "lp_nonnegative_witness_exists_for_dropped": basis21_nonneg_yes,
                "lp_no_nonnegative_witness_for_dropped": [
                    d for d in dropped23 if not lp_basis21_nonneg[d]
                ],
                "count_with_nonnegative_witness": len(basis21_nonneg_yes),
                "exact_reason": (
                    "all 19 rows of S19 are needed (exact separation points), but "
                    "rank(S19)=18<19, so no linearly independent subset can contain S19."
                ),
            },
        },
        "minimal19_with_equalities": {
            "description": (
                "V2: exact irredundant subset preserving the feasible set of the "
                "full linear system using the model's equalities.  Any x satisfying "
                "A_eq x=0 and the 19 kept inequalities automatically satisfies all "
                "44 original inequalities; conversely the 19 are a subset."
            ),
            "kept_row_indices": S19,
            "dropped_row_indices": D25,
            "kept_rows_rank_over_Q": rank_S19,
            "witnesses": {
                str(d): witness_dict(W19[d][0], W19[d][1], d, b_i[d], S19)
                for d in D25
            },
            "irredundancy_exact_separating_points": {
                str(s): sep_points[s] for s in S19
            },
            "equality_rows_used": E_LOW,
        },
        "minimal32_inequalities_only": {
            "description": (
                "V3: exact nonnegative reduction using inequality rows only "
                "(no equality rows in witnesses).  This preserves the inequality "
                "polyhedron {x: A_ineq x <= b_ineq}."
            ),
            "kept_row_indices": S32,
            "dropped_row_indices": D12,
            "witnesses": {
                str(d): witness_dict(W32[d], {}, d, b_i[d], S32) for d in D12
            },
        },
        "equalities": {
            "description": "exact dependency analysis of A_eq (53 rows, rank 27 over Q)",
            "kept_row_indices": kept_eq,
            "dropped_row_indices": dropped_eq,
            "identically_zero_rows": zero_eq,
            "nonzero_dependent_rows": nonzero_dep_eq,
            "witness_equation": "e_d = sum_{j in kept_row_indices} c_j * e_j  (c_j in Q; b_eq=0 so RHS automatically 0=0)",
            "witnesses": {
                str(d): {
                    "coeffs_on_kept_eq_row_indices": {
                        str(k): fstr(v)
                        for k, v in sorted(equality_witnesses[d].items())
                        if v
                    },
                    "is_zero_row": bool(not Ae[d]),
                    "exact_row_residual_zero": True,
                }
                for d in dropped_eq
            },
        },
        "combined_equalities_and_inequalities": {
            "exact_rowspace_intersection_dim": intersection_dim,
            "intersection_basis": coincide
            + [
                {
                    "B_eq_row": 27,
                    "expression_in_A_ineq_rows": {
                        str(k): fstr(v) for k, v in sorted(coeff_eq27.items()) if v
                    },
                    "note": "eq27 = A_ineq[5] - sum_{j=1..9} c_j * A_ineq[b_singleton_j]; mixed-sign row-space identity, not a conic implication",
                }
            ],
            "exact_dependency_count_decomposition": {
                "equality_only_dependencies": len(dropped_eq),
                "inequality_only_dependencies": len(dropped23),
                "mixed_intersection_dimension": intersection_dim,
                "total_dependencies_97_minus_44": len(Ae) + len(Ai) - rank_comb,
            },
            "numerical_lp_screens_only": {
                "solver": "scipy.optimize.linprog method=highs, feasibility statuses (0 feasible, 2 infeasible)",
                "eq27_in_A_ineq_cone_plus_sign_status": int(eq27_pos.status),
                "eq27_in_A_ineq_cone_minus_sign_status": int(eq27_neg.status),
                "kept_equality_rows_irredundancy_statuses": {
                    str(k): st for k, st in eq_drop_info.items()
                },
                "kept_equality_rows_droppable_both_signs": droppable_eq,
                "note": (
                    "Rows 0,1,2 have one conic direction feasible (their negative is "
                    "the coinciding inequality -b_i<=0) but the opposite direction "
                    "infeasible; all other kept equality rows are infeasible in both "
                    "directions modulo the other 26 equalities and the inequalities. "
                    "No equality row is droppable. These feasibility statuses are "
                    "numerical screens; the rowspace intersection statements above "
                    "are exact over Q."
                ),
            },
        },
        "checks": checks,
        "outputs": {
            "report": str(OUT_DIR / "redundancy_report.json"),
            "minimal_inequalities_npz": str(OUT_DIR / "minimal_inequalities.npz"),
        },
    }

    # ---- NPZ ----
    def dense_rows(row_indices):
        arr = np.zeros((len(row_indices), N_VARS), dtype=np.int16)
        for a, r in enumerate(row_indices):
            for col, val in Ai[r].items():
                if not (-32768 <= val <= 32767):
                    raise AssertionError("int16 overflow")
                arr[a, col] = val
        return arr

    def dense_eq_rows(row_indices):
        arr = np.zeros((len(row_indices), N_VARS), dtype=np.int16)
        for a, r in enumerate(row_indices):
            for col, val in Ae[r].items():
                if not (-32768 <= val <= 32767):
                    raise AssertionError("int16 overflow")
                arr[a, col] = val
        return arr

    # reconstruction arrays
    recon21_all = [recon_ineq_all[i] for i in range(44)]
    num_r21_all, den_r21_all = frac_matrix_arrays(recon21_all, kept21)
    recon21_dropped = [recon_ineq_all[d] for d in dropped23]
    num_r21_drop, den_r21_drop = frac_matrix_arrays(recon21_dropped, kept21)
    recon_eq_all_list = [recon_eq_all[i] for i in range(53)]
    num_eq_all, den_eq_all = frac_matrix_arrays(recon_eq_all_list, kept_eq)
    recon_eq_drop_list = [recon_eq_all[d] for d in dropped_eq]
    num_eq_drop, den_eq_drop = frac_matrix_arrays(recon_eq_drop_list, kept_eq)

    lam19_drop = [W19[d][0] for d in D25]
    mu19_drop = [W19[d][1] for d in D25]
    num_l19, den_l19 = frac_matrix_arrays(lam19_drop, S19)
    num_m19, den_m19 = frac_matrix_arrays(mu19_drop, E_LOW)
    lam32_drop = [W32[d] for d in D12]
    num_l32, den_l32 = frac_matrix_arrays(lam32_drop, S32)

    sep_num = np.zeros((len(S19), 21), dtype=np.int64)
    sep_den = np.ones((len(S19), 21), dtype=np.int64)
    sep_v_num = np.zeros(len(S19), dtype=np.int64)
    sep_v_den = np.ones(len(S19), dtype=np.int64)
    for a, s in enumerate(S19):
        pt = [Fraction(x) for x in sep_points[s]["point_low21"]]
        for j, v in enumerate(pt):
            sep_num[a, j] = v.numerator
            sep_den[a, j] = v.denominator
        viol = Fraction(sep_points[s]["violation_row_minus_rhs"])
        sep_v_num[a] = viol.numerator
        sep_v_den[a] = viol.denominator

    npz_path = OUT_DIR / "minimal_inequalities.npz"
    np.savez_compressed(
        npz_path,
        n_variables=np.int64(N_VARS),
        rank_A_ineq=np.int64(rank_ineq),
        rank_A_eq=np.int64(rank_eq),
        rank_combined=np.int64(rank_comb),
        intersection_dim=np.int64(intersection_dim),
        # canonical greedy 21-row row-space basis of A_ineq
        rank_basis21_row_indices=np.array(kept21, dtype=np.int64),
        rank_basis21_rows=dense_rows(kept21),
        rank_basis21_b=np.array([b_i[s] for s in kept21], dtype=np.int64),
        rank_basis21_peripheral_row_indices=np.array(dropped23, dtype=np.int64),
        rank_basis21_recon_all_num=num_r21_all,
        rank_basis21_recon_all_den=den_r21_all,
        rank_basis21_recon_dropped_num=num_r21_drop,
        rank_basis21_recon_dropped_den=den_r21_drop,
        # 19-row exact irredundant set preserving feasible set with equalities
        minimal19_row_indices=np.array(S19, dtype=np.int64),
        minimal19_rows=dense_rows(S19),
        minimal19_b=np.array([b_i[s] for s in S19], dtype=np.int64),
        minimal19_dropped_row_indices=np.array(D25, dtype=np.int64),
        minimal19_witness_lambda_num=num_l19,
        minimal19_witness_lambda_den=den_l19,
        minimal19_witness_mu_num=num_m19,
        minimal19_witness_mu_den=den_m19,
        minimal19_equality_row_indices=np.array(E_LOW, dtype=np.int64),
        minimal19_separating_points_num=sep_num,
        minimal19_separating_points_den=sep_den,
        minimal19_separating_violation_num=sep_v_num,
        minimal19_separating_violation_den=sep_v_den,
        # 32-row inequality-only nonnegative reduction
        minimal32_row_indices=np.array(S32, dtype=np.int64),
        minimal32_rows=dense_rows(S32),
        minimal32_b=np.array([b_i[s] for s in S32], dtype=np.int64),
        minimal32_dropped_row_indices=np.array(D12, dtype=np.int64),
        minimal32_witness_lambda_num=num_l32,
        minimal32_witness_lambda_den=den_l32,
        # equality basis
        eq_basis_row_indices=np.array(kept_eq, dtype=np.int64),
        eq_basis_rows=dense_eq_rows(kept_eq),
        eq_basis_b=np.array([b_e[s] for s in kept_eq], dtype=np.int64),
        eq_dropped_row_indices=np.array(dropped_eq, dtype=np.int64),
        eq_recon_all_num=num_eq_all,
        eq_recon_all_den=den_eq_all,
        eq_recon_dropped_num=num_eq_drop,
        eq_recon_dropped_den=den_eq_drop,
        eq_zero_row_indices=np.array(zero_eq, dtype=np.int64),
    )
    npz_sha = hashlib.sha256(npz_path.read_bytes()).hexdigest()
    report["outputs"]["minimal_inequalities_npz_sha256"] = npz_sha
    report["npz_key_conventions"] = {
        "row_order_all_arrays": "columns of rational matrices align with the corresponding *_row_indices / kept row-index array; rows align with *_dropped_row_indices in the order stored (ascending).",
        "dense_row_matrices": "shape (n_rows, 4957), dtype int16, exact integer coefficients; columns are export variable indices 0..4956.",
        "rank_basis21_recon_all": "shape (44,21) in export row order 0..43; columns align rank_basis21_row_indices; signed rational coefficients.",
        "rank_basis21_recon_dropped": "shape (23,21); rows align rank_basis21_peripheral_row_indices.",
        "eq_recon_all": "shape (53,27) in export row order 0..52; columns align eq_basis_row_indices; signed rational coefficients.",
        "eq_recon_dropped": "shape (26,27); rows align eq_dropped_row_indices.",
        "minimal19_witness_lambda": "shape (25,19); rows align minimal19_dropped_row_indices; columns align minimal19_row_indices; entries >=0.",
        "minimal19_witness_mu": "shape (25,4); columns align minimal19_equality_row_indices=[0,1,2,27]; signed entries allowed.",
        "minimal32_witness_lambda": "shape (12,32); rows align minimal32_dropped_row_indices; columns align minimal32_row_indices; entries >=0.",
        "minimal19_separating_points": "shape (19,21); rows align minimal19_row_indices; columns are low variables [p,a0..a9,b0..b9]; rational num/den. For row i the point satisfies all equalities A_eq[e]x=0 for e in equality_row_indices and all other kept inequalities, and violates row i by minimal19_separating_violation (>0).",
    }
    report_path = OUT_DIR / "redundancy_report.json"
    with open(report_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=False)
        f.write("\n")

    # final self-summary
    if not all(checks.values()):
        failed = [k for k, v in checks.items() if not v]
        raise AssertionError(f"failed checks: {failed}")
    print("qd-p1-w05 redundancy analysis: ALL EXACT CHECKS PASS")
    print(f"source export: {SRC}")
    print(f"ranks over Q: A_ineq={rank_ineq}, A_eq={rank_eq}, combined={rank_comb}, intersection_dim={intersection_dim}")
    print(f"21-row greedy basis: kept={len(kept21)}, dropped={len(dropped23)}")
    print(f"19-row feasible-set-preserving irredundant set (with equalities): kept={len(S19)}, exact nonneg witnesses for {len(D25)} dropped, exact sep points for {len(S19)} kept")
    print(f"32-row inequality-only nonnegative reduction: kept={len(S32)}, exact nonneg witnesses for {len(D12)} dropped")
    print(f"equality basis: kept={len(kept_eq)}, dependent={len(dropped_eq)} (zero={len(zero_eq)}, nonzero_dep={len(nonzero_dep_eq)})")
    print(f"report: {report_path} sha256={hashlib.sha256(report_path.read_bytes()).hexdigest()}")
    print(f"npz:    {npz_path} sha256={npz_sha}")


if __name__ == "__main__":
    main()
