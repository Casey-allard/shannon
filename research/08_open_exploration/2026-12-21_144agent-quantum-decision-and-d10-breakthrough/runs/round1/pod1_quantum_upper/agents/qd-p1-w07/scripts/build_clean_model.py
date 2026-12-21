#!/usr/bin/env python3
"""qd-p1-w07: PROTOTYPE builder for the cleaned, explicit-zero-free, tightened
m=10/m=11 K-lift SDP. NOT executed end-to-end in Round 1 (lead FINALIZE): the
exact rational RREF/nullspace model build was superseded by the lead's
exported Ared/A_aug_dense_int data and SCS diagnostics. The modular rank counts
that this builder relies on are verified in scripts/finalize_receipt.py.

Inputs (read-only): prior lq-p4u-w06 sdp_export/m{10,11}/ (A,b,q,block_metadata).
Steps:
  1. load export A (PSD rows + 53 zero rows + 44 nonneg rows), drop explicit zeros;
  2. add the 552 valid exact-zero rows (X 3, E 177, T 372) and the degree-4
     sum-rule identities (X 1, E 54, T 112 extra rows; rank 746 total eq rank);
  3. exact rational RREF of the equality system, block-diagonal per variable
     family, and nullspace parameterization x = P y (4957 -> 4211 free vars);
  4. substitute into PSD + inequality rows, drop LP-redundant inequalities;
  5. export clean sparse model + P mapping + hashes.

Writes only under this agent's outputs/.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
PRIOR = Path(
    "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
    "runs/round2/pod4_upper_round2/agents/lq-p4u-w06"
)
EXPORT = PRIOR / "outputs" / "sdp_export"
sys.path.insert(0, str(PRIOR / "scripts"))
import clique_localizers as CL  # noqa: E402
sys.path.insert(0, str(HERE))
import identities as ID  # noqa: E402


def sha_file(p: Path):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rref_fraction(rows, label=""):
    """Exact RREF over Q of sparse integer/float rows given as list of dict col->val.

    Returns dict pivot_col -> reduced row dict {col: Fraction} with row[pivot]=1.
    """
    t0 = time.time()
    basis = {}
    for ri, raw in enumerate(rows):
        row = {}
        for c, v in raw.items():
            fv = Fraction(v).limit_denominator(10**12) if not isinstance(v, Fraction) else v
            if fv:
                row[int(c)] = fv
        while row:
            c = min(row)
            if c in basis:
                b = basis[c]
                f = row[c]
                for k, v in b.items():
                    nv = row.get(k, Fraction(0)) - f * v
                    if nv:
                        row[k] = nv
                    else:
                        row.pop(k, None)
            else:
                inv = Fraction(1, 1) / row[c]
                row = {k: v * inv for k, v in row.items()}
                # back-eliminate this pivot column from existing basis rows
                for c2 in list(basis.keys()):
                    b = basis[c2]
                    if c in b:
                        f = b[c]
                        nb = {}
                        for k, v in b.items():
                            nv = v - f * row.get(k, Fraction(0))
                            if nv:
                                nb[k] = nv
                        basis[c2] = nb
                basis[c] = row
                break
        if (ri + 1) % 200 == 0:
            print(f"    rref {label}: {ri+1}/{len(rows)} rows, rank {len(basis)}, {time.time()-t0:.1f}s", flush=True)
    print(f"  rref {label}: rank {len(basis)} from {len(rows)} rows in {time.time()-t0:.1f}s", flush=True)
    return basis


def main():
    t_all = time.time()
    for m in (10, 11):
        print(f"===== m={m} =====", flush=True)
        exp = EXPORT / f"m{m:02d}"
        meta = json.loads((exp / "block_metadata.json").read_text())
        A_raw = sp.load_npz(exp / "A.npz").tocsc()
        b = np.load(exp / "b.npy")
        q = np.load(exp / "q.npy")
        A = A_raw.copy()
        A.eliminate_zeros()
        psd_end = int(sum(pm["row_count"] for pm in meta["psd_meta"]))
        neq, nineq = meta["n_zero_rows"], meta["n_nonneg_rows"]
        assert A.shape[0] == psd_end + neq + nineq
        # check psd_meta row ranges are contiguous and ordered
        off = 0
        for pm in meta["psd_meta"]:
            assert pm["row_start"] == off, (pm["label"], pm["row_start"], off)
            off += pm["row_count"]
        assert off == psd_end
        A_psd = A[:psd_end, :]
        A_eq = A[psd_end:psd_end + neq, :]
        A_ineq = A[psd_end + neq:psd_end + neq + nineq, :]
        b_psd = b[:psd_end].copy()
        b_ineq = b[psd_end + neq:psd_end + neq + nineq].copy()
        print(f"  loaded export: A {A.shape} nnz {A.nnz} (raw {A_raw.nnz}); psd rows {psd_end}; neq {neq}; nineq {nineq}", flush=True)
        orb = CL.build_orbits(m)
        layout = CL.build_layout(m, orb)
        npar = layout["npar"]
        assert npar == 4957
        ident = ID.build_sum_rows(m, orb, layout)
        # full equality rows: prior export rows + identity rows (new families; old rows from export)
        rows_all = []
        labels_all = []
        Aeq = A_eq.tocsr()
        for i in range(neq):
            st, en = Aeq.indptr[i], Aeq.indptr[i + 1]
            d = {int(c): Fraction(-float(v)).limit_denominator(10**9)
                 for c, v in zip(Aeq.indices[st:en], Aeq.data[st:en]) if abs(v) > 1e-14}
            if d:
                rows_all.append(d)
                labels_all.append(f"prior_eq_{i}")
        n_prior = len(rows_all)
        for fam in ("X", "E", "T"):
            for d, lab in ident[fam]:
                dd = {int(c): Fraction(float(v)).limit_denominator(10**9) for c, v in d.items()
                      if abs(v) > 1e-13}
                if dd:
                    rows_all.append(dd)
                    labels_all.append(lab)
        # split rows by family support; verify no row mixes families
        fams = {
            "old": (0, layout["nold"]),
            "X": (layout["offset_X"], layout["offset_X"] + layout["nX"]),
            "E": (layout["offset_E"], layout["offset_E"] + layout["nE_real"]),
            "T": (layout["offset_T"], layout["offset_T"] + layout["nT_real"]),
        }
        basis_by_fam = {}
        for fam, (lo, hi) in fams.items():
            fr = [r for r in rows_all if all(lo <= c < hi for c in r)]
            bad = [r for r in rows_all if any(c < lo or c >= hi for c in r) and any(lo <= c < hi for c in r)]
            assert not bad, f"mixed family rows {fam}: {len(bad)}"
            # shift columns to local
            local = [{(c - lo): v for c, v in r.items()} for r in fr]
            basis = rref_fraction(local, fam)
            basis_by_fam[fam] = basis
        n_piv = sum(len(v) for v in basis_by_fam.values())
        print(f"  equality rank total {n_piv}; free vars {npar - n_piv}", flush=True)
        # Build P mapping: global x = P y; free cols in global order
        pivot_cols = set()
        for fam, (lo, hi) in fams.items():
            for c in basis_by_fam[fam]:
                pivot_cols.add(lo + c)
        free_cols = [j for j in range(npar) if j not in pivot_cols]
        col_of_free = {j: i for i, j in enumerate(free_cols)}
        nfree = len(free_cols)
        P_rows, P_cols, P_vals = [], [], []
        for j in free_cols:
            P_rows.append(j); P_cols.append(col_of_free[j]); P_vals.append(1.0)
        for fam, (lo, hi) in fams.items():
            for c, row in basis_by_fam[fam].items():
                gp = lo + c
                for lc, v in row.items():
                    if lc == c:
                        continue
                    gk = lo + lc
                    assert gk in col_of_free, (fam, c, lc)
                    fv = float(v)
                    if abs(fv) > 1e-14:
                        P_rows.append(gp); P_cols.append(col_of_free[gk]); P_vals.append(-fv)
        P = sp.csc_matrix((P_vals, (P_rows, P_cols)), shape=(npar, nfree))
        # verify: exact equality residuals E_ext P ~ 0 (using all rows_all, float)
        max_res = 0.0
        for r in rows_all:
            # r @ P: sum over cols
            acc = np.zeros(nfree)
            for c, v in r.items():
                acc += float(v) * P.getrow(c).toarray().ravel()
            if acc.size:
                max_res = max(max_res, float(np.max(np.abs(acc))))
        print(f"  P built: {P.shape} nnz {P.nnz}; max|E P| = {max_res:.3e}", flush=True)
        # substitute
        A_psd_y = (A_psd @ P).tocsc()
        A_psd_y.eliminate_zeros()
        A_ineq_y = (A_ineq @ P).tocsc()
        A_ineq_y.eliminate_zeros()
        q_y = np.asarray((P.T @ q)).ravel()
        q_y[np.abs(q_y) < 1e-15] = 0.0
        print(f"  substituted: A_psd {A_psd_y.shape} nnz {A_psd_y.nnz}; A_ineq {A_ineq_y.shape} nnz {A_ineq_y.nnz}; q nonzero {np.flatnonzero(q_y)}", flush=True)
        # LP redundancy removal on inequalities (on reduced y model)
        nineq_eff = A_ineq_y.shape[0]
        D = A_ineq_y.toarray()
        a_form = -D  # a_i y + b_i >= 0
        b_form = b_ineq.copy()
        dropped = []
        for i in range(nineq_eff):
            others = [j for j in range(nineq_eff) if j != i]
            # vars: c_j (len others), s >= 0 ; min s
            nv = len(others) + 1
            Aeq = np.zeros((nfree + 1, nv))
            Aeq[:nfree, :len(others)] = a_form[others].T
            Aeq[nfree, :len(others)] = -b_form[others]
            Aeq[nfree, -1] = 1.0
            beq = np.concatenate([a_form[i], [-b_form[i]]])
            cobj = np.zeros(nv); cobj[-1] = 1.0
            bounds = [(0, None)] * nv
            res = linprog(cobj, A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
            if res.success and res.fun <= 1e-10:
                dropped.append(i)
        keep = [j for j in range(nineq_eff) if j not in dropped]
        print(f"  inequalities: {nineq_eff} -> {len(keep)} (dropped {len(dropped)}: {dropped})", flush=True)
        A_ineq_keep = A_ineq_y[keep, :].tocsc()
        b_ineq_keep = b_ineq[keep]
        ineq_labels = [meta["ineq_labels"][k] for k in keep] if len(meta["ineq_labels"]) == nineq_eff else [str(k) for k in keep]
        # save
        outnpz = OUT / f"clean_model_m{m}.npz"
        sp.save_npz(OUT / f"clean_m{m}_A_psd.npz", A_psd_y, compressed=True)
        sp.save_npz(OUT / f"clean_m{m}_A_ineq.npz", A_ineq_keep, compressed=True)
        sp.save_npz(OUT / f"clean_m{m}_P.npz", P, compressed=True)
        np.save(OUT / f"clean_m{m}_b_psd.npy", b_psd)
        np.save(OUT / f"clean_m{m}_b_ineq.npy", b_ineq_keep)
        np.save(OUT / f"clean_m{m}_q.npy", q_y)
        meta_clean = {
            "m": m,
            "npar_original": npar,
            "nfree": nfree,
            "equality_rank": n_piv,
            "equality_rank_by_family": {k: len(v) for k, v in basis_by_fam.items()},
            "prior_eq_rows": int(neq),
            "added_identity_rows": len(rows_all) - n_prior,
            "pivot_cols": sorted(int(x) for x in pivot_cols),
            "free_cols": [int(x) for x in free_cols],
            "psd_rows": int(psd_end),
            "psd_meta": meta["psd_meta"],
            "ineq_original": int(nineq),
            "ineq_kept": int(len(keep)),
            "ineq_dropped": [int(x) for x in dropped],
            "ineq_keep_labels": ineq_labels,
            "q_nonzero_idx": [int(x) for x in np.flatnonzero(q_y)],
            "q_nonzero_val": [float(x) for x in q_y[np.flatnonzero(q_y)]],
            "b_psd_nonzero_idx": [int(x) for x in np.flatnonzero(np.abs(b_psd) > 1e-14)],
            "b_psd_nonzero_val": [float(x) for x in b_psd[np.abs(b_psd) > 1e-14]],
            "max_equality_residual_P": max_res,
            "nnz_A_psd": int(A_psd_y.nnz),
            "nnz_A_ineq": int(A_ineq_keep.nnz),
            "nnz_P": int(P.nnz),
            "p_original_idx": int(layout["par_old"]["idx_p"]),
            "time_s": time.time() - t_all,
        }
        (OUT / f"clean_m{m}_meta.json").write_text(json.dumps(meta_clean, indent=2))
        # hashes
        hashes = {}
        for fn in [f"clean_m{m}_A_psd.npz", f"clean_m{m}_A_ineq.npz", f"clean_m{m}_P.npz",
                   f"clean_m{m}_b_psd.npy", f"clean_m{m}_b_ineq.npy", f"clean_m{m}_q.npy",
                   f"clean_m{m}_meta.json"]:
            hashes[fn] = sha_file(OUT / fn)
        (OUT / f"clean_m{m}_SHA256.json").write_text(json.dumps(hashes, indent=2))
        print(f"  wrote clean model m={m}; elapsed {time.time()-t_all:.1f}s", flush=True)
    print("DONE", time.time() - t_all, flush=True)


if __name__ == "__main__":
    main()
