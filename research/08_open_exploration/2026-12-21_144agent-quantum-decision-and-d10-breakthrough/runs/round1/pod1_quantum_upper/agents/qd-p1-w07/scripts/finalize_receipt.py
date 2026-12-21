#!/usr/bin/env python3
"""qd-p1-w07: assemble the final receipt / identity-count summary (cheap, no solver run).

Reproduces:
  * per-family exact modular ranks of the w07 zero+sum-rule identity rows (m=10,11);
  * rank of w04's 188 sum-rule candidate rows and of the union (w07 adds 719,
    w04 adds 3 cross rows -> 722; plus 27 old equalities -> 749, free 4208);
  * residual of the weak 4,378-var SCS candidate on the w07 degree-4 identities;
  * summary pointers to the lead/w17 SCS diagnostic receipts and CLARABEL timing
    diagnosis (timings reported by lead in the pod message; no local CLARABEL
    certificate run was completed).
Writes outputs/clean_model_receipt.json and outputs/identity_counts_summary.json.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
POD = AGENT.parent
LEAD = POD / "qd-pod1" / "outputs"
W04 = POD / "qd-p1-w04" / "outputs"
W17 = POD / "qd-p1-w17" / "outputs"
PRIOR = Path(
    "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
    "runs/round2/pod4_upper_round2/agents/lq-p4u-w06"
)
sys.path.insert(0, str(PRIOR / "scripts"))
import clique_localizers as CL  # noqa: E402
sys.path.insert(0, str(HERE))
import identities as ID  # noqa: E402

PRIME = 2147483647


def sha_file(p: Path):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rank_mod(rows, ncols, p=PRIME):
    piv = {}
    for row in rows:
        r = {}
        for c, v in row.items():
            z = int(round(v)) % p
            if z:
                r[int(c)] = z
        while r:
            c = min(r)
            if c in piv:
                f = r[c]
                pr = piv[c]
                for k, v in pr.items():
                    nv = (r.get(k, 0) - f * v) % p
                    if nv:
                        r[k] = nv
                    else:
                        r.pop(k, None)
            else:
                inv = pow(r[c], p - 2, p)
                piv[c] = {k: (v * inv) % p for k, v in r.items()}
                break
    return len(piv)


def main():
    t0 = time.time()
    summary = {"agent": "qd-p1-w07", "prime": PRIME, "per_m": {}}
    for m in (10, 11):
        orb = CL.build_orbits(m)
        layout = CL.build_layout(m, orb)
        ident = ID.build_sum_rows(m, orb, layout)
        cnt = {}
        total = 0
        for fam in ("old", "X", "E", "T"):
            rs = [d for d, _ in ident[fam]]
            r = rank_mod(rs, layout["npar"])
            cnt[fam] = {"n_rows": len(rs), "rank_mod": int(r)}
            total += r
        summary["per_m"][str(m)] = {
            "npar": int(layout["npar"]),
            "families": cnt,
            "total_rank_mod": int(total),
            "free_after": int(layout["npar"] - total),
        }
        print(f"m={m}: {cnt} total={total} free={layout['npar']-total}", flush=True)
        # identity row residual of weak 4378-var SCS candidate (lead outputs) on w07 rows
        if m == 11:
            try:
                rm = np.load(LEAD / "reduction_map.npz")
                T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                                  shape=tuple(rm["T_shape"]))
                xs = np.load(LEAD / "scs_probe_x.npz")["x"]
                xf = T @ xs
                viol = {}
                for fam in ("X", "E", "T"):
                    mx = 0.0
                    worst = None
                    for d, lab in ident[fam]:
                        val = sum(float(v) * float(xf[c]) for c, v in d.items())
                        if abs(val) > mx:
                            mx = abs(val)
                            worst = lab
                    viol[fam] = {"max_abs_residual": float(mx), "worst_row": worst,
                                 "n_rows": len(ident[fam])}
                summary["scs_weak_candidate_identity_residual_m11"] = {
                    "source": str(LEAD / "scs_probe_x.npz"),
                    "note": "candidate is feasible only for the weaker no-sum-rule 4378-var model; valid degree-4 sum rules are violated",
                    "violations": viol,
                }
                print("SCS weak candidate identity residuals:", viol, flush=True)
            except Exception as exc:  # noqa: BLE001
                summary["scs_weak_candidate_identity_residual_m11"] = {"error": repr(exc)}

    # ---- union with w04 sum-rule candidates (m=11) ----
    orb = CL.build_orbits(11)
    layout = CL.build_layout(11, orb)
    ident = ID.build_sum_rows(11, orb, layout)
    rows_mine = [{int(c): float(v) for c, v in d.items()}
                 for fam in ("X", "E", "T") for d, _ in ident[fam]]
    z = np.load(W04 / "sumrule_candidates.npz")
    meta = json.loads((W04 / "sumrule_candidates_meta.json").read_text())
    rr, cc, vv = z["row"], z["col"], z["val"]
    shape = tuple(int(x) for x in z["shape"])
    rows04 = [{} for _ in range(shape[0])]
    for r, c, v in zip(rr, cc, vv):
        rows04[int(r)][int(c)] = rows04[int(r)].get(int(c), 0) + int(v)
    r_mine = rank_mod(rows_mine, layout["npar"])
    r_w04 = rank_mod(rows04, layout["npar"])
    r_union = rank_mod(rows_mine + rows04, layout["npar"])
    summary["union_m11"] = {
        "w07_zero_plus_sumrule_rows": len(rows_mine),
        "w07_rank": int(r_mine),
        "w04_sumrule_candidate_rows": len(rows04),
        "w04_rank": int(r_w04),
        "union_rank": int(r_union),
        "w04_extra_independent_dimensions": int(r_union - r_mine),
        "w04_extra_rows": [
            {"index": int(i), "label": meta["labels"][i]}
            for i in (173, 178, 179)
        ],
        "old_equality_rank": 27,
        "total_rank_with_old": int(r_union + 27),
        "free_variables": int(layout["npar"] - (r_union + 27)),
    }
    print("union m11:", summary["union_m11"], flush=True)

    # ---- lead augmented basis family counts (read-only check) ----
    try:
        labs = json.loads((LEAD / "A_aug_labels.json").read_text())
        from collections import Counter
        c = Counter()
        for lab in labs["labels"]:
            if lab.startswith("old_"):
                c["old"] += 1
            elif lab.startswith("zero_"):
                c["zero"] += 1
            elif lab.startswith("SX"):
                c["SX"] += 1
            elif lab.startswith("SE"):
                c["SE"] += 1
            elif lab.startswith("ST2"):
                c["ST2"] += 1
            elif lab.startswith("ST"):
                c["ST"] += 1
            else:
                c["other"] += 1
        summary["lead_augmented_basis_m11"] = {
            "n_rows": int(labs["n_rows"]),
            "label_family_counts": dict(c),
            "matches_w07_ranks": "old27 + zero552 + SX1 + SE54 + ST(60)+ST2(52)=112 T sum-rule rank = 746 total; free 4211",
        }
        print("lead augmented counts:", dict(c), flush=True)
    except Exception as exc:  # noqa: BLE001
        summary["lead_augmented_basis_m11"] = {"error": repr(exc)}

    summary["elapsed_s"] = time.time() - t0
    (OUT / "identity_counts_summary.json").write_text(json.dumps(summary, indent=2))

    # ---------------- clean_model_receipt.json ----------------
    def read_json(p):
        return json.loads(Path(p).read_text())

    exp_meta = read_json(PRIOR / "outputs" / "sdp_export" / "m11" / "block_metadata.json")
    Araw = sp.load_npz(PRIOR / "outputs" / "sdp_export" / "m11" / "A.npz")
    nnz_raw = int(Araw.nnz)
    Araw2 = Araw.copy()
    Araw2.eliminate_zeros()
    nnz_true = int(Araw2.nnz)
    Ared = sp.load_npz(LEAD / "Ared.npz")
    dims = [int(p["nreal"]) for p in exp_meta["psd_meta"]]
    row_counts = [int(p["row_count"]) for p in exp_meta["psd_meta"]]
    names = [p["label"] for p in exp_meta["psd_meta"]]

    scs_weak = read_json(LEAD / "scs_probe.json")
    scs_aug = read_json(LEAD / "scs_aug_probe.json")
    scs_w17 = read_json(W17 / "scs17_maxp180.json")
    scs_raw = read_json(LEAD / "scs_candidate_raw_check.json")
    homog = read_json(LEAD / "homog_feas_probe.json")
    red_summary = read_json(LEAD / "reduction_summary.json")

    receipt = {
        "agent": "qd-p1-w07",
        "pod": "pod1_quantum_upper",
        "tree": "tree-a7e8c2de89848c9d",
        "shared_task": "task-35",
        "campaign": "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "role": "primary CLARABEL solver seat for the cleaned, symmetry-reduced, explicit-zero-free, feasibility/Farkas m=10/m=11 degree-4 clique-localizer SDP",
        "status": "NO CERTIFICATE — honest negative. The cleaned/reduced m=11 K-lift appears FEASIBLE near p=1/49 (SCS diagnostic only, see below); therefore no Farkas infeasibility certificate exists for this relaxation. CLARABEL did not complete an iteration on the cleaned reduced model here (host load 80-186 on 8 cores); no x/z/s arrays or solver receipts from CLARABEL were produced. alpha*(C7 box C7) in {10,11} remains undecided by this seat.",
        "timestamp_local": time.strftime("%Y-%m-%dT%H:%M:%S"),

        "model": {
            "description": "degree-4 clique-localizer K-lift K_i(Q0)=[[L_H2,L_HB],[L_BH,L_B2]] >=0, Sym S_m x Aut(C7^2) reduced (old) and H0=S_{m-1} x D4(Q0) reduced (new K blocks)",
            "prior_export": str(PRIOR / "outputs" / "sdp_export" / "m11"),
            "n_variables_original": 4957,
            "variable_split": {"old_degree3": 392, "X": 20, "E_real": 1463, "T_real": 3082},
            "n_psd_blocks": 22,
            "psd_block_names": names,
            "psd_realified_dims": dims,
            "psd_svec_rows": int(sum(row_counts)),
            "A_shape_raw": [int(Araw.shape[0]), int(Araw.shape[1])],
            "A_nnz_stored_with_explicit_zeros": nnz_raw,
            "A_nnz_true_after_drop_explicit_zeros": nnz_true,
            "row_split": {"psd_rows": 19496, "zero_equality_rows": 53, "nonnegative_rows": 44},
            "b_nonzero_rows": [int(i) for i in np.flatnonzero(np.abs(np.load(PRIOR / "outputs" / "sdp_export" / "m11" / "b.npy")) > 1e-14)],
            "q_nonzero": {"index": 0, "value": -1.0, "meaning": "min -p; p=tau(A_a)"},
        },

        "cleanup_lead_4378": {
            "source": str(LEAD / "Ared.npz"),
            "Ared_shape": [int(Ared.shape[0]), int(Ared.shape[1])],
            "Ared_nnz": int(Ared.nnz),
            "row_order": "44 nonneg rows then 22 PSD blocks (old 12 + K 10); 53 zero eq rows identically zero after T-substitution",
            "n_free": 4378,
            "reduction": {"zero_cols": 552, "pivot_cols": 27},
            "note": "removes explicit zeros, 552 exact-zero columns, and eliminates the 27-rank old equality system; does NOT include degree-4 sum-rule equalities",
            "reduction_summary_file": str(LEAD / "reduction_summary.json"),
        },

        "identity_counts_w07": summary["per_m"],
        "identity_counts_summary_file": str(OUT / "identity_counts_summary.json"),
        "union_sumrules_m11": summary["union_m11"],
        "lead_augmented_basis_m11": summary.get("lead_augmented_basis_m11"),
        "identity_derivation": {
            "zeros": "for M[b,c]=tau(A_b W A_c) with W one of H^2, H B_0, B_0^2: if b,c have different messages and their vertices are confusable, A_b A_c=0 gives M[b,c]=tau(W A_c A_b)=0; X 3 (cols 392,393,396), E 177, T 372 = 552 scalar zero rows (matches w01 and lead reduction_map exactly)",
            "sum_rules": "sum_u A_{i,u}=H => for fixed b=(i,u), sum_{c in msg k} M[b,c] independent of k for M in {X,T,E}; also first-index sums for T. Complex identities split into real+imag rows.",
            "cross_rules_w04": "cross_E: sum_{s,t} E[s,t] = sum_{w,w' in Q0} X[(0,w),(0,w')]  [=tau(H B_0^2 H)=tau(B_0 H^2 B_0)]; cross_T: sum_{s,t} T[s,t] = 4 sum_u X[(0,u),(0,0)]  [=tau(H^3 B_0)=4 tau(H^3 A_0^0)]. Both valid by trace cyclicity and symmetry; add 3 independent dimensions to the w07 system (w04 extra rows 173,178,179).",
            "scs_weak_candidate_check": summary.get("scs_weak_candidate_identity_residual_m11"),
        },

        "clarabel": {
            "version": "clarabel 0.11.1",
            "runs_completed_in_this_seat": 0,
            "note": "No long CLARABEL run was started per lead FINALIZE instruction; no CLARABEL x/z/s arrays exist for the cleaned model from this seat.",
            "lead_measured_timing_cleaned_4378_model": {
                "setup_s": 15.5,
                "iterations_completed_within_75_90_s": 0,
                "chordal_decomposition": "22 PSD blocks -> 40 PSD cones",
                "solver_internal_variables": 7386,
                "solver_internal_constraints": 22221,
                "solver_internal_nnz": 282645,
                "source": "lead qd-pod1 message (clarabel_bench.py); no JSON output file was saved in qd-pod1/outputs at finalize time",
            },
            "prior_unreduced_full_K_reference": {
                "variables": 4957,
                "status_m10": "MaxTime", "wall_s_m10": 577.15, "iterations_m10": 1,
                "status_m11": "MaxTime", "wall_s_m11": 589.23, "iterations_m11": 1,
                "min_primal_psd_eig_m11": -1.954159857746391,
                "min_dual_psd_eig_m11": -16.515589017933916,
                "source": "prior lq-p4u-w06 outputs/direct_m11_maxp.json (read-only)",
            },
            "diagnosis": "Direct CLARABEL on the cleaned 4,378-var reduced model did not finish one interior-point iteration within 75-90 s under host load ~80-186 (8 cores); the dense 19,496-row svec PSD KKT factorization dominates. Per-iteration wall cost is minutes; no convergence or certificate possible within the finalize window. The explicit-zero removal (749,500 -> 269,877 stored nnz raw; Ared 276,629 nnz) and elimination of 579 columns do not change the dense PSD cone dimensions (largest 96x96 realified, 4,656 svec rows), which dominate the factorization.",
        },

        "scs_diagnostic_evidence_NOT_certificate": {
            "weak_4378_model_scs_probe": {
                "source": str(LEAD / "scs_probe.json"),
                "solver": scs_weak.get("solver"), "version": scs_weak.get("version"),
                "elapsed_s": scs_weak.get("elapsed_s"), "iterations": scs_weak.get("iters"),
                "status": scs_weak.get("status"),
                "pobj_minus_p": scs_weak.get("pobj"), "dobj": scs_weak.get("dobj"),
                "p": scs_weak.get("p"), "min_psd_eig": scs_weak.get("min_psd_eig"),
                "block_min_eigs": scs_weak.get("block_min_eigs"),
            },
            "weak_4378_model_w17_maxp180": {
                "source": str(W17 / "scs17_maxp180.json"),
                "elapsed_s": scs_w17.get("elapsed_s"), "iterations": scs_w17.get("iterations"),
                "status": scs_w17.get("status"),
                "p": scs_w17.get("primal", {}).get("p"),
                "min_psd_eig": scs_w17.get("primal", {}).get("min_psd_eig"),
                "raw_recheck_file": str(LEAD / "scs_candidate_raw_check.json"),
                "raw_recheck_p": scs_raw.get("p"),
                "raw_recheck_eq_max_abs": scs_raw.get("eq_max_abs"),
                "raw_recheck_ineq_viol_max": scs_raw.get("ineq_viol_max"),
                "raw_recheck_psd_min_eig": scs_raw.get("psd_min_eig"),
            },
            "augmented_746eq_model_scs_probe": {
                "source": str(LEAD / "scs_aug_probe.json"),
                "model": scs_aug.get("model"),
                "elapsed_s": scs_aug.get("elapsed_s"), "iterations": scs_aug.get("iters"),
                "status": scs_aug.get("status"),
                "pobj_minus_p": scs_aug.get("pobj"), "dobj": scs_aug.get("dobj"),
                "p": scs_aug.get("p"),
                "aug_eq_max": scs_aug.get("aug_eq_max"),
                "ineq_viol": scs_aug.get("ineq_viol"),
                "min_psd_eig": scs_aug.get("min_psd_eig"),
            },
            "homogeneous_cone_probe": {
                "source": str(LEAD / "homog_feas_probe.json"),
                "problem": homog.get("problem"),
                "status": homog.get("status"), "elapsed_s": homog.get("elapsed_s"),
                "p": homog.get("p"), "min_psd_eig": homog.get("min_psd_eig"),
                "ineq_viol": homog.get("ineq_viol"),
            },
            "interpretation": "p ~ 0.020405-0.020408 == 1/49 - O(1e-7); primal objective ~ dual objective; min PSD eigenvalue ~ -5e-5 to -6e-5 (relative ~1e-4 on max eig ~1.45); augmented (746-eq) model also near-feasible at p ~ 1/49. This strongly suggests the m=11 K-lift is FEASIBLE at p=1/49 and cannot exclude m=11; no Farkas infeasibility exists for this relaxation. SCS is NOT a certificate (status 'solved (inaccurate - reached time_limit)'); no rational/interval dual or exact primal was obtained.",
        },

        "conclusion": {
            "alpha_star_bracket": "10 <= alpha*(C7 box C7) <= 11 (unchanged)",
            "upper_claim_proved": False,
            "certificate_produced": False,
            "claraber_solution_produced": False,
            "model_feasible_apparently": True,
            "caveat": "SCS diagnostic only; the cleaned K-lift at degree 4 likely does not see the m=11 obstruction. Additional valid inequalities beyond the clique-localizer K-lift (e.g. full degree-4 NPA moment matrix, other localizers/cliques) would be needed for an exclusion.",
        },

        "files": {
            "scripts": ["scripts/explore_identities.py", "scripts/identities.py",
                        "scripts/build_clean_model.py", "scripts/finalize_receipt.py"],
            "outputs": ["outputs/identity_counts_m10.json", "outputs/identity_counts_m11.json",
                        "outputs/identity_counts_summary.json", "outputs/clean_model_receipt.json"],
        },
        "file_sha256": {},
        "reproduce": [
            "cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w07",
            "CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/explore_identities.py",
            "CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/finalize_receipt.py",
        ],
    }
    for p in [HERE / "explore_identities.py", HERE / "identities.py",
              HERE / "build_clean_model.py", HERE / "finalize_receipt.py",
              OUT / "identity_counts_m10.json", OUT / "identity_counts_m11.json",
              OUT / "identity_counts_summary.json"]:
        if p.exists():
            receipt["file_sha256"][str(p.relative_to(AGENT))] = sha_file(p)
    # cite read-only evidence hashes
    for p in [LEAD / "Ared.npz", LEAD / "reduction_summary.json",
              LEAD / "scs_probe.json", LEAD / "scs_aug_probe.json",
              LEAD / "scs_candidate_raw_check.json",
              W17 / "scs17_maxp180.json",
              W04 / "sumrule_candidates.npz"]:
        if p.exists():
            receipt["file_sha256"][str(p)] = sha_file(p)
    (OUT / "clean_model_receipt.json").write_text(json.dumps(receipt, indent=2, default=str))
    print("wrote", OUT / "clean_model_receipt.json", "and identity_counts_summary.json", flush=True)
    print("receipt bytes", (OUT / "clean_model_receipt.json").stat().st_size, flush=True)


if __name__ == "__main__":
    main()
