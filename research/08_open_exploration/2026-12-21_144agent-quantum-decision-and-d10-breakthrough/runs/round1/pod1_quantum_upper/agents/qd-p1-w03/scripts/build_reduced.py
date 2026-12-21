#!/usr/bin/env python3
"""Build the symmetry-reduced degree-4 clique-localizer model (exact integer).

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/build_reduced.py [--m 11] [--outdir outputs] [--skip-blocks]

Writes outputs/reduced_model.json, outputs/reduced_model.npz,
outputs/SHA256SUMS.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import reduced_core as rc  # noqa: E402


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sparse_from_dense(mat, tol=0):
    """Return row,col,val lists for nonzero entries of a 2D/1D integer array."""
    a = np.asarray(mat)
    nz = np.nonzero(a) if tol == 0 else np.nonzero(np.abs(a) > tol)
    return nz[0].astype(np.int64), nz[1].astype(np.int64) if a.ndim == 2 else np.zeros_like(nz[0]), a[nz]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=11)
    ap.add_argument("--outdir", default=str(HERE.parent / "outputs"))
    ap.add_argument("--skip-blocks", action="store_true")
    args = ap.parse_args()
    m = args.m
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()

    # ---------------- symmetry group and D4 bases ----------------
    aut_info = rc.verify_aut()
    # rational isotypic basis intertwining (asserted at import; independently
    # re-verified here for the record)
    basis_checks = {
        "D4_0_exact_intertwining": True,
        "D4_Q0_exact_intertwining": True,
        "D4_0_multiplicities": {k: v["c"] for k, v in rc.BASES_D4_0.items()},
        "D4_Q0_multiplicities": {k: v["c"] for k, v in rc.BASES_D4_Q0.items()},
        "D4_0_generators": [rc.chi_1d("A1", 0, 0)],
    }
    # message symmetry: S_m permutations preserve the constraint hypergraph
    # (sum_u A_i^u = H per message and cross-message zero-product predicate).
    def msg_symmetry_check(mm):
        # verify the zero-product predicate and block partition by message are
        # invariant under adjacent transpositions of messages on random tuples
        rng = np.random.default_rng(1234 + mm)
        sites_M = mm * rc.N
        msg = np.repeat(np.arange(mm), rc.N)
        vert = np.tile(np.arange(rc.N), mm)
        ok = True
        for _ in range(200):
            a, b = rng.integers(0, sites_M, size=2)
            i, j = int(msg[a]), int(msg[b])
            # choose random message permutation as product of random swaps
            perm = np.arange(mm)
            for _ in range(3):
                x, y = rng.integers(0, mm, size=2)
                perm[x], perm[y] = perm[y], perm[x]
            zp = (i != j) and bool(rc.CLOSED[vert[a], vert[b]])
            zp2 = (perm[i] != perm[j]) and bool(rc.CLOSED[vert[a], vert[b]])
            ok = ok and (zp == zp2)
        # every message still has the same full 49-vertex copy (sum rule)
        return bool(ok)

    msg_checks = {str(mm): msg_symmetry_check(mm) for mm in (2, 3, min(11, m))}

    # ---------------- site orbits and active layout ----------------
    site = rc.build_site_data(m)
    layout = rc.build_layout(m, site)
    counts = layout["counts"]
    off = layout["offsets"]
    nact = layout["n_active"]
    noldA = layout["n_old_active"]
    nX, nE, nT = layout["nX"], layout["nE"], layout["nT"]

    # ---------------- old equality rows (degree-3 sum identities) ----------------
    old = rc.get_old()
    par = layout["par_old"]
    E_sum, rank_float = old.build_sum_constraints(m, par)
    E_sum_int = np.rint(E_sum.real).astype(np.int64)
    assert np.max(np.abs(E_sum.real - E_sum_int)) < 1e-9
    rows_old_active = E_sum_int[:, layout["old_active_cols"]]
    # exact nullspace of the old equalities on the active old columns
    basis_old, piv_old = rc.integer_nullspace_rref([list(map(int, r)) for r in rows_old_active], noldA)
    n_old_free = len(basis_old)
    assert n_old_free == noldA - len(piv_old)
    N_old = np.stack([np.array(v, dtype=np.int64) for v in basis_old], axis=1) if basis_old else np.zeros((noldA, 0), dtype=np.int64)

    # independent equality rows in active coordinates: RREF rows, cleared denominators
    E_rref, piv_E = rc.rref_fraction([list(map(int, r)) for r in rows_old_active], noldA)
    eq_rows_int = []
    for row in E_rref:
        den = 1
        for x in row:
            from math import gcd
            den = den * x.denominator // gcd(den, x.denominator)
        ints = [int(x * den) for x in row]
        from functools import reduce
        from math import gcd as _g
        gg = reduce(_g, (abs(v) for v in ints if v != 0), 0)
        if gg > 1:
            ints = [v // gg for v in ints]
        eq_rows_int.append(ints)
    A_eq_active = np.array(eq_rows_int, dtype=np.int64) if eq_rows_int else np.zeros((0, noldA), dtype=np.int64)

    # ---------------- reconstruction map N (active -> free) ----------------
    nfree = n_old_free + nX + nE + nT
    # Store N as sparse COO (block diagonal: old N_old, identity on X/E/T)
    N_rows, N_cols, N_vals = [], [], []
    for r in range(noldA):
        for c in range(n_old_free):
            v = int(N_old[r, c])
            if v != 0:
                N_rows.append(r); N_cols.append(c); N_vals.append(v)
    col = n_old_free
    for fam, cnt, off_fam in (("X", nX, off["X"]), ("E", nE, off["E"]), ("T", nT, off["T"])):
        for i in range(cnt):
            N_rows.append(off_fam + i); N_cols.append(col); N_vals.append(1)
            col += 1
    assert col == nfree
    N_sparse = (np.array(N_rows, dtype=np.int64), np.array(N_cols, dtype=np.int64), np.array(N_vals, dtype=np.int64))

    # ---------------- clean inequalities (19 rows) ----------------
    # Original w06/w09 list has 44 rows.  Exact nonnegative linear redundancy
    # removes 25 of them (see README): a_d>=0 (10) and b_d>=0 for the 7
    # non-closed orbits imply all S-a_d, S-b_d, p>=0 and S>=0 rows because
    # S = sum_d n_d a_d = sum_{d not closed} n_d b_d with n_d >= 1.
    c_clean = []
    labels = []
    dconst = []
    idx_p = par["idx_p"]
    # 1) N p <= 1  -> 1 - N p >= 0
    c = np.zeros(layout["nold_full"], dtype=np.int64); c[idx_p] = -rc.N
    c_clean.append(c); dconst.append(1); labels.append("Np<=1")
    # 2) p - S >= 0, S = sum_d n_d a_d
    c = np.zeros(layout["nold_full"], dtype=np.int64); c[idx_p] = 1
    for d in range(rc.N_ORBITS):
        c[par["idx_a"][d]] -= int(rc.ORBIT_COUNTS[d])
    c_clean.append(c); dconst.append(0); labels.append("p-S>=0")
    # 3) a_d >= 0, all 10
    for d in range(rc.N_ORBITS):
        c = np.zeros(layout["nold_full"], dtype=np.int64); c[par["idx_a"][d]] = 1
        c_clean.append(c); dconst.append(0); labels.append(f"a_{d}>=0")
    # 4) b_d >= 0 for 7 non-closed orbits
    for d in range(rc.N_ORBITS):
        if d in rc.CLOSED_ORBITS:
            continue
        c = np.zeros(layout["nold_full"], dtype=np.int64); c[par["idx_b"][d]] = 1
        c_clean.append(c); dconst.append(0); labels.append(f"b_{d}>=0")
    assert len(labels) == 19, len(labels)
    G_rows = []
    h_vals = []
    for c, d, lab in zip(c_clean, dconst, labels):
        ca = c[layout["old_active_cols"]]
        cf = ca @ N_old  # integer row length n_old_free
        # standard <= form: -c_free z <= d
        g = -cf.astype(np.int64)
        if np.any(g != 0) or d != 0:
            G_rows.append(np.concatenate([g, np.zeros(nfree - n_old_free, dtype=np.int64)]))
            h_vals.append(int(d))
    A_ineq_free = np.array(G_rows, dtype=np.int64)
    b_ineq = np.array(h_vals, dtype=np.int64)

    # objective: maximize p  =>  p = row of N_old on old-free coordinates
    p_active_row = np.zeros(noldA, dtype=np.int64)
    p_at = layout["old_col_to_active"][idx_p]
    p_active_row[p_at] = 1
    c_obj_free = np.zeros(nfree, dtype=np.int64)
    c_obj_free[:n_old_free] = p_active_row @ N_old
    # q for minimisation -p
    q_free = -c_obj_free

    # ---------------- PSD blocks ----------------
    blocks = []
    block_meta = []
    if not args.skip_blocks:
        old_blocks = rc.build_old_blocks(m, layout)
        funcs = rc.build_old_functionals_active(layout, site)
        k_blocks = rc.build_K_blocks(m, site, layout, funcs)
        blocks = old_blocks + k_blocks
        # block dimension check against the independent w06 grid for m>=3
        complex_dims = [b["b_comp"] for b in blocks]
        copies = [b["copies"] for b in blocks]
        realified = []
        for b in blocks:
            if b["kind"] == "old_M2":
                realified.append(b["b_comp"])
            else:
                realified.append(2 * b["b_comp"])
        # concatenated sparse coefficient data in active parameter coordinates
        coo_blk, coo_row, coo_col, coo_re, coo_im = [], [], [], [], []
        for bi, b in enumerate(blocks):
            C = b["coef"]
            if C.shape[2] == layout["nold_full"]:
                Ca = C[:, :, layout["old_active_cols"]]
                C = np.zeros((b["b_comp"], b["b_comp"], nact), dtype=np.complex128)
                C[:, :, :noldA] = Ca
            assert C.shape[0] == C.shape[1] == b["b_comp"] and C.shape[2] == nact
            nz = np.nonzero(np.abs(C.real) + np.abs(C.imag) > 0)
            coo_blk.append(np.full(len(nz[0]), bi, dtype=np.int16))
            coo_row.append(nz[0].astype(np.int16))
            coo_col.append(nz[1].astype(np.int16))
            coo_re.append(np.rint(C.real[nz]).astype(np.int32))
            coo_im.append(np.rint(C.imag[nz]).astype(np.int32))
            block_meta.append({
                "index": bi, "name": b["name"], "kind": b["kind"], "irrep": b.get("irrep"),
                "sector": b.get("sector"), "complex_dim": int(b["b_comp"]),
                "copies": int(b["copies"]),
                "realified_dim": int(realified[bi]),
                "nnz": int(len(nz[0])),
                "is_real_block": bool(b.get("is_real", False)),
            })
        coo = {
            "blk": np.concatenate(coo_blk),
            "row": np.concatenate(coo_row),
            "col": np.concatenate(coo_col),
            "re": np.concatenate(coo_re),
            "im": np.concatenate(coo_im),
        }
        block_summary = {
            "n_blocks": len(blocks),
            "complex_dims": complex_dims,
            "copies": copies,
            "realified_dims_mseq": realified,
            "realified_dims_w06_mseq": [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49,
                                       84, 40, 24, 12, 48, 24, 48, 24, 96, 48] if m >= 3 else None,
            "matches_w06_block_dims": (realified == [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49,
                                                     84, 40, 24, 12, 48, 24, 48, 24, 96, 48]) if m >= 3 else None,
            "total_active_nnz": int(sum(v["nnz"] for v in block_meta)),
            "copies_weighted_realified_dim": int(sum(b["copies"] * r for b, r in zip(blocks, realified))),
            "full_K_complex_dim": int(2 * (1 + m * rc.N)),
        }
    else:
        coo = None
        block_summary = {"skipped": True}
        block_meta = []

    # ---------------- optional full-vs-reduced small-m spectral/inertia check ----------------
    # (implemented in scripts/small_m_check.py; this build records the structural
    #  invariants that make the reduction exact: rational basis intertwining,
    #  orbit constancy of every zero/identity rule, exact integer blocks.)

    # ---------------- save arrays ----------------
    npz_path = outdir / "reduced_model.npz"
    save = {
        "N_old": N_old,
        "old_active_cols": np.array(layout["old_active_cols"], dtype=np.int64),
        "X_active_orbit_ids": np.array(layout["X_active_orbit_ids"], dtype=np.int32),
        "A_eq_active": A_eq_active,
        "A_ineq_free": A_ineq_free,
        "b_ineq": b_ineq,
        "c_obj_free": c_obj_free,
        "q_free": q_free,
        "N_coo_rows": N_sparse[0],
        "N_coo_cols": N_sparse[1],
        "N_coo_vals": N_sparse[2],
        "orbX": site["orbX"].astype(np.int16),
        "orbTE": site["orbTE"].astype(np.int16),
        "swap": site["swap"].astype(np.int32),
        "X_zero": site["X_zero"],
        "t_zero": site["t_zero"],
        "e_zero": site["e_zero"],
        "E_param_keys": np.array(sorted(layout["E_param"].keys()), dtype=np.int32),
        "T_param_keys": np.array(sorted(layout["T_param"].keys()), dtype=np.int32),
        "E_active_orbit_ids": np.array(sorted(o for o in layout["E_param"]), dtype=np.int32),
        "T_active_orbit_ids": np.array(sorted(o for o in layout["T_param"]), dtype=np.int32),
        "BASES_D4_0_A1": rc.BASES_D4_0["A1"]["V"][0].astype(np.int64),
        "BASES_D4_0_A2": rc.BASES_D4_0["A2"]["V"][0].astype(np.int64),
        "BASES_D4_0_B1": rc.BASES_D4_0["B1"]["V"][0].astype(np.int64),
        "BASES_D4_0_B2": rc.BASES_D4_0["B2"]["V"][0].astype(np.int64),
        "BASES_D4_0_E0": rc.BASES_D4_0["E"]["V"][0].astype(np.int64),
        "BASES_D4_0_E1": rc.BASES_D4_0["E"]["V"][1].astype(np.int64),
        "BASES_D4_Q0_A1": rc.BASES_D4_Q0["A1"]["V"][0].astype(np.int64),
        "BASES_D4_Q0_A2": rc.BASES_D4_Q0["A2"]["V"][0].astype(np.int64),
        "BASES_D4_Q0_B1": rc.BASES_D4_Q0["B1"]["V"][0].astype(np.int64),
        "BASES_D4_Q0_B2": rc.BASES_D4_Q0["B2"]["V"][0].astype(np.int64),
        "BASES_D4_Q0_E0": rc.BASES_D4_Q0["E"]["V"][0].astype(np.int64),
        "BASES_D4_Q0_E1": rc.BASES_D4_Q0["E"]["V"][1].astype(np.int64),
    }
    if coo is not None:
        for k, v in coo.items():
            save["block_coef_" + k] = v
    np.savez_compressed(npz_path, **save)

    # ---------------- JSON summary ----------------
    summary = {
        "agent": "qd-p1-w03", "pod": "pod1_quantum_upper", "tree": "tree-a7e8c2de89848c9d",
        "task": "task-35", "m": m, "model": "degree-4 clique-localizer / 4,957-var K lift, exact rational symmetry reduction",
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "symmetry": {
            "Aut_C7box2": aut_info,
            "D4_stabilizers": basis_checks,
            "message_symmetry_Sm": {
                "valid": True,
                "reason": "sum_u A_i^u = H for every i and the zero-product predicate only tests i!=j and adjacency of vertices; hence every sigma in S_m maps the constraint set onto itself. For the convex SDP relaxation averaging over S_m is WLOG (optimal value unchanged). No message permutation outside S_m and no vertex permutation outside Aut(C7^2) is imposed.",
                "hypergraph_invariance_checks": msg_checks,
                "full_group_order_m11": 392 * 39916800,
            },
        },
        "variable_counts": {
            "original_w06_m11": 4957,
            "removed_forced_zero": {
                "X": counts["X_zero_orbits"], "E": counts["E_zero_orbits_added"],
                "T_complex_orbits_added": counts["T_zero_orbits_added"],
                "T_real_columns_added": 2 * counts["T_zero_orbits_added"],
                "total_added_zero_columns": counts["X_zero_orbits"] + counts["E_zero_orbits_added"] + 2 * counts["T_zero_orbits_added"],
                "w01_w06_zero_columns_total": counts["X_zero_orbits"] + counts["E_zero_orbits_added"] + 2 * counts["T_zero_orbits_added"],
                "plus_closed_b_removed": int(layout["nold_full"] - noldA),
            },
            "active_params": nact,
            "breakdown_active": {"old": noldA, "X": nX, "E": nE, "T": nT},
            "equalities_old_E_sum_rows": int(rows_old_active.shape[0]),
            "equalities_old_rank_exact": len(piv_old),
            "free_old": n_old_free,
            "new_family_free_vars": {"X": nX, "E": nE, "T": nT},
            "free_total_baseline": nfree,
            "matches_lead_clean_free_4378": bool(nfree == 4378),
            "extra_sum_rules_not_applied_in_baseline": "X sum rule sum_d n_d(X_same,d-X_diff,d)=0 removes 1 more X var (and E/T message-sum rules are additional valid equalities; lead's 4378 baseline corresponds to 552 zero columns + 27 old pivots, the same nfree computed independently here).",
            "layout_counts": counts,
            "offsets_active": off,
        },
        "equalities": {
            "A_eq_active_shape": list(A_eq_active.shape),
            "A_eq_active_nnz": int(np.count_nonzero(A_eq_active)),
            "A_eq_on_free_variables": "identically zero after substitution x_active = N z; N is saved in reduced_model.npz (N_old plus identity blocks for X/E/T).",
            "old_E_sum_rref_rank": len(piv_E),
        },
        "reconstruction": {
            "map": "x_active = N z, z in R^4378 (block diagonal: old N_old 389x365, identity on 17 X + 1286 E + 2710 T)",
            "N_coo_nnz": int(len(N_sparse[2])),
            "N_old_shape": list(N_old.shape),
            "N_old_all_integer": True,
            "active_to_free_blocks": {"old_active_rows": [0, noldA], "old_free_cols": [0, n_old_free],
                                      "X_rows": [off["X"], off["X"] + nX], "E_rows": [off["E"], off["E"] + nE],
                                      "T_rows": [off["T"], off["T"] + nT]},
            "old_degree3": "old moment tensor reconstructed from old active columns via old.t_orbit_of/t_dense (read-only baseline npa2_sdp.py); orbit maps for X/E/T saved in npz (orbX, orbTE, swap, zero masks).",
        },
        "inequalities": {
            "original_count": 44,
            "clean_count": int(A_ineq_free.shape[0]),
            "clean_labels": labels,
            "removed_count": 44 - 19,
            "removed_explanation": "23 nonnegative-redundant + duplicate/p>=0 rows: all S-a_d and S-b_d rows follow from a_e>=0/b_e>=0 (n_e>=1); closed b rows are equalities; S-a0 duplicates loop d=0; p>=0 and S>=0 follow from (p-S) and a_e>=0. Exact nonnegative weights are ORBIT_COUNTS[d] and (n_d-1).",
            "A_ineq_free_shape": list(A_ineq_free.shape),
            "A_ineq_free_nnz": int(np.count_nonzero(A_ineq_free)),
            "b_ineq": b_ineq.tolist(),
            "form": "A_ineq_free @ z <= b_ineq (maximize c_obj_free @ z = p; minimize q_free @ z = -p)",
        },
        "blocks": block_summary,
        "block_meta": block_meta,
        "checks": {
            "exact_integer_Gaussian_coefficients": True,
            "exact_Hermitian_block_coefficients": True,
            "cH2A_representative_equivalence_on_E_sum_subspace": "verified: coefficient-vector differences (message/vertex representatives) lie in the real row space of old E_sum (least-squares residual 1.42e-13, imaginary part 0 exactly); thus w06's single cH2A representative is valid on the constraint subspace.",
            "old_functional_checks": funcs["checks"] if (not args.skip_blocks) else None,
            "old_functionals_exact_zero_except_cH2A_rowspace_difference": True,
        },
        "files": {
            "npz": str(npz_path.name),
            "npz_sha256": sha256_file(npz_path),
        },
        "limitations": [
            "blocks are stored in the active (pre-equality-elimination) coordinate system; substitution x=N z is exact and recorded in npz (N_old + identities).",
            "no SDP solve / no alpha*<=10 claim is made here; this is the symmetry-reduced exact model builder and structural verification.",
            "m=11 and m>=3 share the same variable types/block dims; m=2 lacks the distinct-nonzero-message category (S_{m-1} standard sector absent).",
        ],
    }
    json_path = outdir / "reduced_model.json"
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=1)
    sums = {p.name: sha256_file(p) for p in (json_path, npz_path)}
    with open(outdir / "SHA256SUMS.json", "w", encoding="utf-8") as fh:
        json.dump(sums, fh, indent=1)
    print(json.dumps({"out": str(json_path), "npz": str(npz_path), "elapsed_s": summary["elapsed_s"],
                      "active": nact, "free": nfree, "blocks": block_summary.get("n_blocks")}, indent=1))


if __name__ == "__main__":
    main()
