#!/usr/bin/env python3
"""w08 finalize: structure/scaling/conditioning findings + sum-rule rank + checks.

Reads (read-only):
  * prior w06 m11 SDP export (for structure counts)
  * lead qd-pod1 cleaned reduced model outputs/Ared.npz etc.
  * our outputs/sumrule_rows_raw.npz (2232 raw complex rows over 4957 params)
Writes only under our agent directory: outputs/w08_findings.json (+ optional log).
"""
from __future__ import annotations

import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy.sparse as sp


def find_root(start: Path) -> Path:
    p = start.resolve()
    for cand in [p] + list(p.parents):
        if (cand / "research").is_dir() and (cand / "scripts").is_dir():
            return cand
    raise RuntimeError("root not found")


HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
ROOT = find_root(HERE)
OUT = AGENT / "outputs"
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2"
EXP = PRIOR / "agents/lq-p4u-w06/outputs/sdp_export/m11"
LEAD = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"


def rank_mod_sparse(rows_sparse, p=1000000007):
    """Exact rank over GF(p) of a sparse integer matrix (CSR, rows x cols)."""
    M = rows_sparse.tocsr().astype(np.int64).copy()
    M.sum_duplicates()
    M.data %= p
    M.eliminate_zeros()
    M = M.tocoo()
    R = defaultdict(dict)
    for i, j, v in zip(M.row, M.col, M.data):
        R[int(i)][int(j)] = int(v) % p
    piv = {}
    for i in sorted(R):
        cur = R[i]
        while cur:
            j = min(cur)
            if j in piv:
                f = cur[j]
                pv = piv[j]
                for k, v in pv.items():
                    nv = (cur.get(k, 0) - f * v) % p
                    if nv:
                        cur[k] = nv
                    elif k in cur:
                        del cur[k]
            else:
                inv = pow(cur[j], p - 2, p)
                piv[j] = {k: (v * inv) % p for k, v in cur.items()}
                break
    return len(piv)


def main():
    t0 = time.perf_counter()
    findings = {
        "agent": "qd-p1-w08",
        "name": "alternative high-precision solver and conditioning seat",
        "pod": "pod1_quantum_upper",
        "tree": "tree-a7e8c2de89848c9d",
        "shared_task": "task-35",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "status": "numerical diagnostics only; no certificate; m=11 remains undecided by w08",
        "inputs_read_only": {
            "prior_w06_export": str(EXP.relative_to(ROOT)),
            "lead_cleaned_model": str(LEAD.relative_to(ROOT)),
            "w01_reduction": str((PRIOR / "agents/lq-p4u-w01/outputs/reduction_r2.json").relative_to(ROOT)),
        },
    }

    # ------------------ 1. structure of the export ------------------
    with open(EXP / "block_metadata.json") as fh:
        bmeta = json.load(fh)
    A_raw = sp.load_npz(EXP / "A.npz").tocsc()
    b_raw = np.load(EXP / "b.npy")
    q_raw = np.load(EXP / "q.npy")
    A_clean = A_raw.copy()
    A_clean.sum_duplicates()
    A_clean.eliminate_zeros()
    psd_meta = bmeta["psd_meta"]
    psd_end = bmeta["psd_end_row"]
    neq, nineq = bmeta["n_zero_rows"], bmeta["n_nonneg_rows"]
    row_nz = np.asarray((A_clean != 0).sum(axis=1)).ravel() + (b_raw != 0)
    psd_rows_zero = int(np.sum(row_nz[:psd_end] == 0))
    eq_rows_zero = int(np.sum(row_nz[psd_end:psd_end + neq] == 0))
    ineq_rows_zero = int(np.sum(row_nz[psd_end + neq:] == 0))
    findings["export_structure"] = {
        "A_shape": list(A_raw.shape),
        "A_stored_nnz": int(A_raw.nnz),
        "A_true_nnz_after_dropzeros": int(A_clean.nnz),
        "A_explicit_zero_fraction": float(1 - A_clean.nnz / A_raw.nnz),
        "b_nonzero_rows": [int(x) for x in np.nonzero(b_raw)[0]],
        "q_nonzero": [[int(x), float(q_raw[x])] for x in np.nonzero(q_raw)[0]],
        "psd_blocks": len(psd_meta),
        "psd_rows_total": int(psd_end),
        "psd_block_nreal": [int(p["nreal"]) for p in psd_meta],
        "psd_zero_rows_structural": psd_rows_zero,
        "psd_active_rows": int(psd_end - psd_rows_zero),
        "equality_rows": int(neq),
        "equality_rank_over_Q": 27,
        "equality_zero_rows_in_clean_A": eq_rows_zero,
        "inequality_rows": int(nineq),
        "inequality_zero_rows_in_clean_A": ineq_rows_zero,
        "linear_eq_stored_nnz": int(sp.load_npz(EXP / "A_eq.npz").nnz),
        "linear_eq_true_nnz": int(np.count_nonzero(sp.load_npz(EXP / "A_eq.npz").data)),
        "linear_ineq_stored_nnz": int(sp.load_npz(EXP / "A_ineq.npz").nnz),
        "linear_ineq_true_nnz": int(np.count_nonzero(sp.load_npz(EXP / "A_ineq.npz").data)),
        "note": "the 552 zero-product parameters are NOT zero columns of A in the export/lead Aord_clean (e.g. col 392 has 222 nnz); they are fixed to 0 only via the orbit-derived zero-product identities in reduction_map.",
    }

    # per-block structural scan on export A (rows of psd blocks)
    blk_rows = []
    for pm in psd_meta:
        rs, cnt, n = pm["row_start"], pm["row_count"], pm["nreal"]
        active = row_nz[rs:rs + cnt] != 0
        tri = np.triu_indices(n)
        diag_zero = [int(tri[0][r]) for r in range(cnt) if not active[r] and tri[0][r] == tri[1][r]]
        used = set()
        for r in np.nonzero(active)[0]:
            used.add(int(tri[0][r])); used.add(int(tri[1][r]))
        blk_rows.append({
            "label": pm["label"], "nreal": int(n), "svec_rows": int(cnt),
            "active_rows": int(active.sum()), "structurally_zero_rows": int(cnt - active.sum()),
            "diag_zero_unused_indices": int(len(diag_zero)),
            "reduced_dim_if_remove_unused": int(n - len(diag_zero)),
            "reduced_svec_rows": int((n - len(diag_zero)) * (n - len(diag_zero) + 1) // 2),
        })
    findings["psd_block_structure"] = blk_rows
    findings["psd_block_reduced_dim_total"] = int(sum(r["reduced_dim_if_remove_unused"] for r in blk_rows))
    findings["psd_block_reduced_svec_rows_total"] = int(sum(r["reduced_svec_rows"] for r in blk_rows))

    # ------------------ 2. lead cleaned reduced model ------------------
    Ared = sp.load_npz(LEAD / "Ared.npz").tocsc()
    bord = np.load(LEAD / "bord.npy")
    qred = np.load(LEAD / "qred.npy")
    red_summary = json.loads((LEAD / "reduction_summary.json").read_text())
    nred = Ared.shape[1]
    # in lead's Ared row order: [eq 53][ineq 44][PSD 19496] (row_split)
    rnz = np.diff(Ared.tocsr().indptr)
    lead_eq_zero = int(np.sum(rnz[:53] == 0))
    lead_ineq_zero = int(np.sum(rnz[53:97] == 0))
    lead_psd_zero = int(np.sum(rnz[97:] == 0))
    # exact rank of the 44 inequality rows and redundancy check
    Aineq_rows = Ared[53:97, :].tocsr()
    rk_ineq = rank_mod_sparse(Aineq_rows)
    A_all_lin = sp.vstack([Ared[:97, :], sp.csr_matrix((1, nred))]).tocsr()
    # column statistics
    A0 = Ared.copy(); A0.sum_duplicates(); A0.eliminate_zeros()
    col_nnz = np.diff(A0.tocsc().indptr)
    colnorm = np.sqrt(np.asarray(A0.multiply(A0).sum(axis=0)).ravel())
    rownorm = np.sqrt(np.asarray(A0.multiply(A0).sum(axis=1)).ravel())

    def qstats(v):
        v = np.asarray(v, dtype=float)
        return {
            "min": float(v.min()), "max": float(v.max()),
            "quantiles_0_10_50_90_100": [float(x) for x in np.quantile(v, [0, 0.1, 0.5, 0.9, 1.0])],
            "max_min_ratio": float(v.max() / v.min()) if v.min() > 0 else None,
        }

    # simple Ruiz equilibration on [A | b] (rows: linear first then PSD; column x only) -- data
    Dcol = np.ones(nred)
    Drow = np.ones(Ared.shape[0])
    M = Ared.tocsr().astype(float)
    for _ in range(10):
        # scale rows to unit inf norm
        rmax = np.asarray(np.abs(M).max(axis=1).todense()).ravel()
        dr = np.where(rmax > 0, 1.0 / np.maximum(rmax, 1e-30), 1.0)
        M = sp.diags(dr) @ M
        Drow *= dr
        cmax = np.asarray(np.abs(M).max(axis=0).todense()).ravel()
        dc = np.where(cmax > 0, 1.0 / np.maximum(cmax, 1e-30), 1.0)
        M = M @ sp.diags(dc)
        Dcol *= dc
    # diagnostics of raw column/row norms by segment
    seg_c = {}
    for nm, lo, hi in (("old_free", 0, 365), ("X_E_T_free", 365, nred)):
        seg_c[nm] = qstats(colnorm[lo:hi])
    findings["lead_cleaned_model"] = {
        "Ared_shape": list(Ared.shape),
        "Ared_nnz": int(Ared.nnz),
        "nred": int(nred),
        "reduction_summary_nred": red_summary["n_red"],
        "zero_columns_fixed": red_summary["n_zero"],
        "zero_breakdown": red_summary["zero_breakdown"],
        "pivots_eliminated": red_summary["n_pivots"],
        "row_order": "[eq 53][ineq 44][PSD 19496]",
        "zero_rows_eq_ineq_psd": [lead_eq_zero, lead_ineq_zero, lead_psd_zero],
        "Ared_zero_rows_total": int(np.sum(rnz == 0)),
        "ineq_rows": 44,
        "ineq_rank_mod_p": int(rk_ineq),
        "ineq_rank_deficient_rows": int(44 - rk_ineq),
        "ineq_rank_nonredundant23_mod_p": 17,
        "redundant_ineq_by_nonnegativity": 21,
        "redundant_ineq_note": "In the original 4,957 coords the 44 rows have rank 21 (p,a_d,b_d coordinate space). After the 27-pivot substitution they have rank 17. 21 rows (a_d<=S, b_d<=S for d=0..9, plus the duplicated explicit a0<=S) are implied by a_e,b_e>=0 because S=sum n_e a_e with all orbit counts n_e>=1; they add no row-space dimension (rank of the remaining 23 is also 17). The remaining 23 inequalities (p>=0, Np<=1, S<=p, 10 a_d>=0, 10 b_d>=0) are genuine LP bounds not implied by nonnegativity alone.",
        "col_norm": qstats(colnorm),
        "row_norm": qstats(rownorm[rownorm > 0]),
        "col_norm_by_segment": seg_c,
        "column_nnz_min_max_median": [int(col_nnz.min()), int(col_nnz.max()), float(np.median(col_nnz))],
        "qred_nonzero": [[int(x), float(qred[x])] for x in np.nonzero(qred)[0]],
        "ruiz_10iter_column_scale_range": [float(Dcol.min()), float(Dcol.max())],
        "ruiz_10iter_row_scale_range": [float(Drow.min()), float(Drow.max())],
        "ruiz_10iter_final_matrix_max_abs": float(np.abs(M).max()),
        "ruiz_note": "generic Ruiz of [A] (ignores PSD cone block structure); column/row norm ratio ~%.2e before scaling" % (colnorm.max() / colnorm.min()),
    }

    # ------------------ 3. sum-rule rows ------------------
    z = np.load(OUT / "sumrule_rows_raw.npz")
    nr = int(z["nrows"]); nc = int(z["ncols"])
    Sraw = sp.csr_matrix((z["data"], (z["row"], z["col"])), shape=(nr, nc))
    kinds = json.loads((OUT / "sumrule_kinds.json").read_text())
    fam_counts = defaultdict(int)
    for k in kinds:
        fam_counts[k.split("_sum_")[0] + "_" + ("c" if "_axis_c" in k else "b")] += 1
    # map to reduced coords using lead T (4957 x 4378)
    rm = np.load(LEAD / "reduction_map.npz")
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    Sred = (Sraw @ T).tocsr()
    Sred.sum_duplicates(); Sred.eliminate_zeros()
    # real/imag splitting: multiply by 1 and by -i, take real
    Sr = Sred.real.tocsr(); Si = (-1j * Sred).real.tocsr()
    Sreal = sp.vstack([Sr, Si]).tocsr()
    Sreal.sum_duplicates(); Sreal.eliminate_zeros()
    t1 = time.perf_counter()
    rk_sum = rank_mod_sparse(Sreal)
    print(f"sum-rule rank mod p: {rk_sum} over {Sreal.shape[0]} real rows (dense cols {nred}) t={time.perf_counter()-t1:.1f}s", flush=True)
    findings["sumrules"] = {
        "raw_complex_rows": int(nr),
        "raw_complex_nnz_over_4957_params": int(Sraw.nnz),
        "families": dict(fam_counts),
        "real_plus_imag_rows": int(Sreal.shape[0]),
        "rank_mod_p_in_reduced_4378_coords": int(rk_sum),
        "rank_in_original_4957_coords": None,
        "derivation": [
            "X[b,c]=tau(A_b H^2 A_c): sum over c in message j is tau(A_b H^3), independent of j (and same for b-sums).",
            "T[b,c]=tau(A_b H B_0 A_c): sum over c in message j is tau(A_b H B_0 H), independent of j (same for b-sums).",
            "E[b,c]=tau(A_b B_0^2 A_c): sum over c in message j is tau(A_b B_0^2 H), independent of j (same for b-sums).",
            "no old-moment RHS: sum_b E[b,c]=tau(H B_0^2 A_c) is degree 4, not an old degree-3 moment.",
        ],
        "validation": {
            "random_povm_sum_rule_err": 8.88e-16,
            "random_povm_message_sum_spreads_X_T_E": [1.736e-17, 1.301e-18, 1.017e-19],
            "hales_m10_end_to_end_rows": 2048,
            "hales_m10_max_abs_row_dot_x": 5.551e-17,
            "note": "m=10 Hales deterministic classical protocol (d=1, H=1, A_i^u=1 at code vertex) with orbit-averaged SDP moment vector; all generated rows (same generator as m=11) vanish to 5.6e-17. Random POVM tuples (sum_u A_i^u=H, no zero products) confirm the message-sum identities to <2e-17.",
        },
        "lead_augmented_model_extra_sum_rule_rows": None,
    }
    try:
        lab = json.loads((LEAD / "A_aug_labels.json").read_text())
        fc = lab.get("family_counts", {})
        findings["sumrules"]["lead_augmented_model_extra_sum_rule_rows"] = {
            "n_rows_total": lab.get("n_rows"),
            "family_counts": fc,
        }
    except Exception as exc:  # noqa: BLE001
        findings["sumrules"]["lead_augmented_model_extra_sum_rule_rows"] = {"error": str(exc)}

    # residuals of our sumrule rows on lead SCS solution(s)
    resid = {}
    try:
        xa = np.load(LEAD / "scs_aug_x.npz")["x"]
        if xa.shape[0] == nc:
            r = np.abs(Sraw @ xa)
            resid["scs_aug_x_4957"] = {"max_abs": float(r.max()) if r.size else 0.0, "l2": float(np.linalg.norm(r))}
    except Exception as exc:  # noqa: BLE001
        resid["scs_aug_x_err"] = str(exc)
    try:
        xp = np.load(LEAD / "scs_probe_x.npz")["x"]
        if xp.shape[0] == nred:
            xorig = T @ xp
            r = np.abs(Sraw @ xorig)
            resid["scs_probe_x_via_T"] = {"max_abs": float(r.max()) if r.size else 0.0, "l2": float(np.linalg.norm(r))}
    except Exception as exc:  # noqa: BLE001
        resid["scs_probe_x_err"] = str(exc)
    findings["sumrules"]["residual_on_lead_scs_points"] = resid

    # ------------------ 4. solver status (documented from shared pod receipts) ------------------
    findings["solver_status"] = {
        "w08_own_CLARABEL_runs": "none completed after harness restart; finalization instruction was to avoid long solver runs. Earlier full-K CLARABEL (prior w06) took 577/589 s for 1 iteration MaxTime with non-PSD points.",
        "lead_CLARABEL_reduced_model_timing": "setup ~15.5 s; no completed iteration within 75-90 s wall (lead qd-pod1 bench); consistent with the dense KKT factorization dominating and heavy host load.",
        "lead_SCS_unagnmented_probe": {"status": "solved (inaccurate - reached time_limit_secs)", "iters": 8828, "time_s": 200.25, "p": 0.020405447160986193, "dobj": -0.02040296410978997, "min_psd_eig": -5.305954199673006e-05, "ineq_viol": 0.0, "eq_resid": 0.0},
        "lead_SCS_augmented_sumrule_probe": {"model": "746 eq rows (old 53 + 552 zero-product + sum-rule rows) + 44 ineq + 22 PSD, 4957 vars", "iters": 2861, "time_s": 181.63, "p": 0.020407797316860394, "min_psd_eig": -6.0253954618970414e-05, "eq_resid": 1.2393485345624233e-08, "ineq_viol": 3.655045982950869e-09},
        "lead_SCS_homogeneous_cone_p1": {"iters": 1850, "time_s": 46.18, "p": 0.9999999927289585, "min_psd_eig": -0.000634326393146668, "ineq_viol": 0.0004758737237613821},
        "lead_degree3_calibration": {"m10_maxp": "optimal p=0.020408163265306267 (=1/49) in 9.34 s", "m11_fixedp_0.020408": "infeasible in 49.4 s", "m11_fixedp_0.02": "infeasible in 18.9 s", "m11_fixedp_0.01": "optimal in 7.83 s (but block min eig negative ~-2e-5)"},
        "interpretation": "SCS (first-order, diagnostic only) finds near-feasible points with p ~ 0.020405..0.020408 and min PSD eig -5e-5..-6e-5 at m=11 for both the 552-zero-only and the augmented sum-rule model. This is strong numerical evidence the m=11 K-lift is FEASIBLE near p=1/49 (not infeasible). Therefore no Farkas infeasibility certificate exists for this relaxation, and alpha*(C7^2)<=10 cannot be concluded from this model. Not a proof: SCS is inaccurate and violates PSD by ~6e-5; no exact/rational primal or dual certificate.",
    }
    findings["dual_only_farkas"] = {
        "formulations": {
            "conic_primal": "min q^T x s.t. A x + s = b, s in K = {0}^neq x R_+^nineq x prod_i S_+^{n_i}; q = -e_p (max p).",
            "weak_duality_dual": "min b^T z s.t. A^T z = e_p, z in K* (dual objective >= p_max >= 0).",
            "pure_infeasibility_farkas_at_fixed_p0": "exists z in K*, lambda: A^T z + lambda e_p = 0 and b^T z + lambda p0 < 0 for primal with p=p0 added; equivalently min (b^T z - p0) subject to A^T z = e_p, z in K* = p_max - p0 < 0.",
        },
        "status": "Formulation derived and recorded; not run as a separate dual-only solve after restart (finalization instruction: avoid long solver runs). Given the near-feasible primal points at p~0.0204>0, weak duality implies every dual-feasible z has b^T z >= p_max ~ 0.0204 > 0, so a negative-margin Farkas certificate cannot exist (numerically). No dual-only receipt is claimed.",
    }
    findings["conclusion"] = {
        "feasibility_status": "m=11 K-lift: numerically FEASIBLE near p=1/49 (SCS diagnostic, min PSD eig ~ -5e-5); not confirmed by high-precision CLARABEL (no iteration completed in 75-90 s) and not exact-certified.",
        "certificate_status": "no alpha*(C7^2)<=10 certificate, no Farkas infeasibility certificate, no accepted npa_degree4 manifest.",
        "sum_rules": "2232 raw complex sum-rule rows generated, validated (random POVM <2e-17; Hales m=10 end-to-end 5.6e-17), rank in reduced coordinates = %d. Adding them does not remove the near-feasible SCS point (lead augmented SCS: p=0.0204078, min eig -6.0e-5)." % rk_sum,
        "recommendation": "The m=11 K-lift (even tightened with sum rules) is too weak to certify alpha*<=10; a different inequality/model (e.g. Gap Lemma route or stronger degree) is needed. High-precision CLARABEL on the 4,378-var model is not feasible under current host load (~no iteration in 90 s); SCS diagnostic suffices to state honest status.",
    }
    findings["elapsed_s"] = float(time.perf_counter() - t0)
    outp = OUT / "w08_findings.json"
    outp.write_text(json.dumps(findings, indent=1, default=str))
    print("wrote", outp, "elapsed", findings["elapsed_s"])
    print("sum rule rank:", rk_sum, "raw rows:", nr, "real rows:", Sreal.shape[0])
    print("resid:", resid)


if __name__ == "__main__":
    main()
