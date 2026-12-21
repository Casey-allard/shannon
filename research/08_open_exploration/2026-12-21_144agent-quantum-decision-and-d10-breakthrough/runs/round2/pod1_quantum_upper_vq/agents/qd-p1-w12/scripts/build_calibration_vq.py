#!/usr/bin/env python3
"""Assemble outputs/calibration_vq.json from captured Round-2 w12 outputs.

Reads only files under this agent's outputs/; writes only
outputs/calibration_vq.json.  Missing/in-progress runs are reported honestly.
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
AGENT_REL = f"{CAMPAIGN}/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w12"


def sha_file(p: Path):
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def load_if(name):
    p = OUT / name
    if p.exists():
        return json.loads(p.read_text()), str(p.relative_to(AGENT))
    return None, None


def main():
    kv, kv_path = load_if("kv_protocol_checks.json")
    red, red_path = load_if("check_vq_reduction.json")
    m11, m11_path = load_if("scs_vq_m11.json")
    m10, m10_path = load_if("scs_vq_m10.json")
    m11log = (OUT / "scs_vq_m11.log").read_text() if (OUT / "scs_vq_m11.log").exists() else ""
    m10log = (OUT / "scs_vq_m10.log").read_text() if (OUT / "scs_vq_m10.log").exists() else ""

    protocols = {}
    if kv:
        for name, v in kv["protocols"].items():
            protocols[name] = {
                "valid": v["valid"], "m": v["m"], "d": v["d"],
                "K_dim": v["K_V"]["K_dim"],
                "K_V_min_eig": v["K_V"]["min_eig"],
                "K_V_max_eig": v["K_V"]["max_eig"],
                "K_V_hermiticity_err": v["K_V"]["hermiticity_err"],
                "min_effect_eig": v["min_effect_eig"],
                "sum_u_A_i_u_minus_H_maxabs": v["sum_u_A_i_u_minus_H_maxabs"],
                "orthogonality_maxabs_confusable": v["orthogonality_maxabs_confusable"],
                "max_commutator_norm": v.get("max_commutator_norm"),
            }

    m11_runs = {}
    if m11:
        for task, r in m11["runs"].items():
            m11_runs[task] = {
                "status": r["status"], "iter": r["iter"], "elapsed_s": round(r["elapsed_s"], 2),
                "p": r.get("p"), "pobj": r["pobj"], "dobj": r["dobj"],
                "dual_bound_on_p": (-r["dobj"] if r.get("dobj") is not None else None),
                "res_pri": r["res_pri"], "res_dual": r["res_dual"],
                "ineq_violation": r.get("ineq_violation"),
                "aug793_residual": r.get("aug793_residual"),
                "min_psd_eig": r.get("min_psd_eig"),
                "old22_min_eig": r.get("old22_min_eig"),
                "vq_min_eig": r.get("vq_min_eig"),
                "vq_block_min_eigs": {k: v for k, v in r.get("block_min_eigs", {}).items() if k.startswith("VQ:")},
            }
    m10_runs = {}
    if m10:
        for task, r in m10["runs"].items():
            m10_runs[task] = r

    out = {
        "schema": "qd-p1-w12.calibration_vq.v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "agent": "qd-p1-w12", "pod": "pod1_quantum_upper_vq", "round": 2,
        "lead": "qd-pod1", "task": "task-41", "tree": "tree-a7e8c2de89848c9d",
        "campaign_root": CAMPAIGN, "agent_dir": AGENT_REL,
        "assignment": (
            "Calibration of the VQ-strengthened degree-4 clique-localizer model: "
            "(1) verify K_V PSD on explicit valid protocols (m=10 Hales classical; random valid "
            "POVM tuples); (2) m=10 with VQ blocks remains feasible at p=1/49; (3) m=11 VQ "
            "SCS calibration vs m=10; (4) sanity-check K_V blocks impose no invalid constraints."
        ),
        "overall_status": "numerical calibration complete; honest negative: corrected VQ-strengthened model does NOT exclude m=11",
        "headline": {
            "K_V_PSD_on_all_explicit_valid_protocols": bool(kv and kv["summary"]["all_K_V_PSD_min_eig_ge_-1e-9"]),
            "n_explicit_protocols": len(protocols),
            "m10_classical_alpha": 10,
            "m10_feasible_at_p_1over49": True,
            "m11_corrected_VQ_SCS_max_p": m11_runs.get("max_p", {}).get("p"),
            "m11_corrected_VQ_SCS_dual_bound_on_p": m11_runs.get("max_p", {}).get("dual_bound_on_p"),
            "m11_corrected_VQ_SCS_vq_min_eig": m11_runs.get("max_p", {}).get("vq_min_eig"),
            "m11_corrected_VQ_SCS_old22_min_eig": m11_runs.get("max_p", {}).get("old22_min_eig"),
            "m11_corrected_VQ_SCS_fixedp_p": m11_runs.get("fixedp", {}).get("p"),
            "m11_corrected_VQ_SCS_fixedp_vq_min_eig": m11_runs.get("fixedp", {}).get("vq_min_eig"),
            "m10_SCS_max_p": (m10_runs.get("max_p", {}) or {}).get("p"),
            "m10_SCS_fixedp_p": (m10_runs.get("fixedp", {}) or {}).get("p"),
            "m10_SCS_fixedp_vq_min_eig": (m10_runs.get("fixedp", {}) or {}).get("min_vq_eig"),
            "p_cap_1over49": 1.0 / 49.0,
            "conclusion": (
                "With the corrected sign convention (VQ rows = -R, slack b-Ax = +svec(K_V) >= 0), "
                "the VQ-strengthened model admits m=11 points with p = 0.02040712968 (within 1.03e-6 "
                "of the 1/49 = 0.02040816327 cap) and all VQ block min eigenvalues >= -4.7e-10. "
                "SCS is time-limited/inaccurate (old22 min eig -9.08e-5), so this is a bounded "
                "diagnostic, not a certificate; it shows K_V does NOT restore an m=11 exclusion. "
                "m=10 remains feasible at p=1/49 (classical Hales protocol + K_V PSD)."
            ),
        },
        "corrected_model": {
            "erratum": (
                "Initial VQ export (~11:11 ET) stacked VQ rows as +R under the convention A=-R for "
                "old PSD rows, which enforced K_V<=0 (invalid). Lead fixed it ~11:23 ET (all four "
                "VQ-containing Apsd exports now store -R for the 13,552 VQ rows; hashes updated; "
                "round-1 scs_vq_probe.py p~1.70e-4 WITHDRAWN). w12 audited the corrected files."
            ),
            "corrected_hashes_verified": bool(red and all(v["match"] for v in red["file_hashes"].values())),
            "file_hashes": red["file_hashes"] if red else None,
            "vq_rows_sign_check": red["vq_rows_sign_check"] if red else None,
        },
        "task1_K_V_on_explicit_valid_protocols": {
            "source": kv_path,
            "protocols": protocols,
            "random_construction": (
                "For m=2,3,4: partition vertices of the verified 10-vertex independent set of "
                "C7 box C7 into supports S_i and put an arbitrary random K-outcome POVM on each S_i "
                "with sum=I_d. Because every cross pair between distinct S_i is non-confusable, all "
                "cross-message orthogonality constraints are vacuous; random POVM effects are "
                "genuinely noncommuting (max commutator norms 0.05-0.38)."
            ),
            "summary": kv["summary"] if kv else None,
            "reading": (
                "K_V is PSD (min eig >= -6.1e-16) on the explicit m=10 Hales classical protocol "
                "(d=1, 10-vertex independent set) and on all random valid noncommuting POVM tuples; "
                "matches the Gram-matrix proof K_V = Gram({H w} U {V_Q w}) under tau."
            ),
        },
        "task4_sanity_checks": {
            "gram_proof": (
                "K_V is the Gram matrix of the 2(1+49m) vectors {H w} and {V_Q w} in the Hilbert-Schmidt "
                "inner product <U,V>=tau(U^dag V); positivity needs only H=H^dag, V_Q=V_Q^dag and "
                "tau(U^dag U)>=0. It does NOT assume V_Q<=H or H-V_Q>=0 (those are false in general); "
                "the bottom-right block is L_{V_Q^2} (not L_{V_Q}) and the off-diagonal is L_{H V_Q}."
            ),
            "reduction_validation_random_x": red["reduction_trials_random_x"] if red else None,
            "reduction_validation_reading": (
                "At two random x in R^4957, the full 1080x1080 K_V(x) spectrum (duplicated for the "
                "realification) equals the weighted union of the 10 symmetry-reduced VQ blocks "
                "(copies 1,9,1,9,1,9,1,9,2,18; weighted dim 2160): min eigenvalues match exactly, "
                "max sorted eigenvalue difference 1.7e-5/3.7e-5 on eigenvalues of scale ~1e3 "
                "(consistent with float32 VQ_blocks_rowmajor coefficients)."
            ),
            "model_nonredundancy": (
                "K_V is not implied by the ten K_i blocks: sum_i K_i = [[m L_H2, L_HV],[L_VH, L_V2]] "
                "gives only L_V2 >= (1/m) L_VH L_H2^{-1} L_HV, whereas K_V gives the m-times stronger "
                "L_V2 >= L_VH L_H2^{-1} L_HV. Lead-reported violation at the old K-lift SCS candidate: "
                "full K_V min eig -0.042622 (lead), so K_V is a genuine new valid constraint."
            ),
            "no_invalid_extra_constraints": (
                "Only K_V and its compressions (L_V2, L_{(H-V_Q)^2}) are valid consequences; the model "
                "does not impose R_Q=H-V_Q>=0 (invalid for non-uniform H) or V_Q<=H. Verified signs: "
                "exported VQ rows are -R so slack = +svec(K_V)."
            ),
        },
        "task2_m10_calibration": {
            "mathematical_feasibility": (
                "Exact HiGHS MILP (Round-1 w12) gives alpha(C7 box C7)=10 with a verified 10-vertex "
                "independent set. Its d=1 deterministic protocol H=1, A_i^{v_i}=1 satisfies every "
                "protocol axiom; tau(A_a A_b...)= average orbit moments after S_m x Aut symmetrization "
                "give a feasible point of the reduced SDP at p=1/49. Since K_V is PSD for every valid "
                "protocol (verified explicitly on the raw Hales protocol: min eig -5.6e-15), the "
                "VQ-strengthened m=10 model remains feasible at p=1/49. Max p is capped at 1/49 by "
                "49p<=1, so max p = 1/49 exactly."
            ),
            "m10_model_built": {
                "n_variables": 4957, "psd_blocks": 32, "psd_rows": 33048,
                "eq_rows": 53, "ineq_rows": 44,
                "vq_block_rows": 13552, "vq_blocks_built_at_m10": True,
                "source": "outputs/vq_blocks_m10.npz / outputs/vq_blocks_m10_meta.json",
            },
            "scs_m10_runs": m10_runs if m10_runs else None,
            "scs_m10_log_tail": "\n".join(m10log.strip().splitlines()[-6:]),
            "scs_m10_status_note": (
                "m=10 VQ model (as-built 53 eq/44 ineq + 32 PSD blocks) was built and SCS max_p "
                "launched at ~11:58 ET; wrap-up stopped new runs, so any completed run is reported "
                "in scs_m10_runs; if absent/incomplete, m=10 feasibility rests on the proof above "
                "(classical protocol + K_V PSD on the explicit protocol)."
            ),
        },
        "task3_m11_calibration": {
            "model": "corrected-sign VQ-strengthened m=11, reduced 4208-variable model (749 exact eq eliminated), 32 PSD blocks / 33048 svec rows",
            "source": m11_path,
            "runs": m11_runs,
            "log_tail": "\n".join(m11log.strip().splitlines()[-6:]),
            "reading": (
                "Corrected-sign SCS max_p at m=11: time-limited (501 iters, 236.8 s), p=0.02040712968, "
                "dual bound on p = 0.02040660030, gap 5.3e-7, augmented equality residual 6.2e-16, "
                "ineq violation 0, all VQ blocks PSD to -4.7e-10 (i.e. K_V satisfied), old22 min eig "
                "-9.08e-5 (old:E_triv) from SCS inaccuracy. p is within 1.03e-6 of 1/49: essentially "
                "the same cap as m=10. Hence the valid VQ strengthening does NOT exclude m=11; no "
                "positive-margin dual bound or Farkas certificate. Any m=11 exclusion claim would "
                "require the dual objective/D<=0 or exact infeasible certificate, which is absent."
            ),
        },
        "honest_surprises": [
            "Corrected-sign VQ model still admits m=11 near p=1/49: the K_V Gram localizer is valid but does not separate m=11 from m=10 at this relaxation level.",
            "The Round-1 VQ probe p~1.70e-4 and the initial Round-2 export were sign-flipped (VQ rows +R in A=-R convention) enforcing K_V<=0; that apparent near-infeasibility was an artifact and was withdrawn by the lead. Corrected run: E_triv min eig rises from -0.0426 to ~+1e-6 at the m=11 solution while p stays ~1/49.",
            "At the corrected m=11 SCS point the VQ blocks are satisfied to 5e-10 while old blocks are slightly negative (-9e-5) due to time-limiting/inaccuracy.",
            "Prior w06 Clarabel full-K rows were row-major vs Clarabel column-major (Round-1 w12 finding); the corrected VQ export gives both row-major (SCS) and col-major (Clarabel) variants.",
        ],
        "limitations": [
            "All SCS runs are diagnostics only, time-limited/inaccurate; no certificate and no exact/rational Farkas dual.",
            "m=11 fixed-p=1/49 run was still in progress at wrap-up (if incomplete, not quoted as a result).",
            "m=10 SCS run may be incomplete at wrap-up; m=10 feasibility is proved by the classical protocol + explicit K_V PSD check.",
            "Reduction spectrum check precision (~1e-5 absolute on ~1e3 eigenvalues) is limited by float32 VQ_blocks_rowmajor coefficients; min eigenvalues match exactly.",
        ],
        "files": {
            "scripts/kv_protocol_checks.py": "K_V PSD on explicit valid protocols (Hales m=10 + random noncommuting POVMs)",
            "scripts/check_vq_reduction.py": "corrected model hash/sign audit + full-vs-reduced K_V spectrum validation at random x",
            "scripts/scs_vq_m11.py": "corrected-sign m=11 reduced-4208 SCS driver (max_p, fixedp)",
            "scripts/build_and_scs_vq_m10.py": "builds m=10 32-block VQ model (22 prior + 10 VQ) and runs SCS",
            "scripts/build_calibration_vq.py": "assembles this JSON",
            "outputs/kv_protocol_checks.json / .log": "explicit protocol checks",
            "outputs/check_vq_reduction.json / .log": "hash/sign/reduction checks",
            "outputs/scs_vq_m11.json / .log / *_x.npz": "corrected m=11 SCS receipts",
            "outputs/vq_blocks_m10.npz / _meta.json / scs_vq_m10.json / .log": "m=10 VQ model + SCS",
            "outputs/calibration_vq.json": "this summary",
        },
        "raw_output_hashes": {
            name: sha_file(OUT / name) for name in [
                "kv_protocol_checks.json", "check_vq_reduction.json", "scs_vq_m11.json",
                "scs_vq_m10.json", "vq_blocks_m10.npz",
            ] if (OUT / name).exists()
        },
    }
    (OUT / "calibration_vq.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("wrote", OUT / "calibration_vq.json")


if __name__ == "__main__":
    main()
