#!/usr/bin/env python3
"""Assemble outputs/calibration_small_m.json from captured raw outputs.

Deterministic, reads only files in this agent's outputs/; writes only
outputs/calibration_small_m.json.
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
AGENT_REL = f"{CAMPAIGN}/runs/round1/pod1_quantum_upper/agents/qd-p1-w12"


def sha256_file(p: Path):
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def main():
    old = json.loads((OUT / "old_degree3_scs.json").read_text())
    ind = json.loads((OUT / "independent_set_m10.json").read_text())
    svec = json.loads((OUT / "svec_convention_check.json").read_text())

    deg3 = {}
    for m, entry in old["runs"].items():
        runs = {}
        for label, r in entry["runs"].items():
            pr = r.get("primal", {})
            du = r.get("dual", {})
            info = r.get("info", {})
            runs[label] = {
                "status": r["status"],
                "elapsed_s": round(r["elapsed_s"], 2),
                "objective": r["objective"],
                "p_fixed": r["p_fixed"],
                "p": pr.get("p"),
                "min_block_eig": pr.get("min_block_eig"),
                "eq_max_abs": pr.get("eq_max_abs"),
                "ineq_max_violation": pr.get("ineq_max_violation"),
                "pobj": info.get("pobj"),
                "dobj": info.get("dobj"),
                "res_pri": info.get("res_pri"),
                "res_dual": info.get("res_dual"),
                "iters": info.get("iter"),
                "dual_stationarity_linf": du.get("stationarity_linf"),
                "bTy": du.get("bTy"),
            }
        deg3[m] = {
            "n_variables": entry["build"]["n"],
            "n_psd_blocks": entry["build"]["n_blocks"],
            "block_sizes": entry["build"]["block_sizes"],
            "eq_rows": entry["build"]["eq_rows"],
            "ineq_rows": entry["build"]["ineq_rows"],
            "runs": runs,
        }

    out = {
        "schema": "qd-p1-w12.calibration_small_m.v1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "agent": "qd-p1-w12",
        "pod": "pod1_quantum_upper",
        "lead": "qd-pod1",
        "tree": "tree-a7e8c2de89848c9d",
        "shared_task": "task-35",
        "campaign_root": CAMPAIGN,
        "agent_dir": AGENT_REL,
        "assignment": (
            "Calibration of the degree-4 clique-localizer/NPA model on small m "
            "(m=2..10, especially 3,4,5,10): semantic correctness / valid relaxation, "
            "m=10 classical feasibility, m=11 target, direct-feasibility formulation and "
            "Farkas dual on small m, reduced vs full comparison, honest assessment."
        ),
        "overall_status": "numerical calibration complete (honest negative: model admits m=11 at p~1/49)",
        "headline": {
            "alpha_C7boxC7_classical": ind["alpha_C7boxC7_milp"],
            "m10_max_p_solved": 1.0 / 49.0,
            "m11_degree3_max_p_reached": deg3["11"]["runs"]["max_p"]["p"],
            "m11_degree3_p1over49_feasibility": deg3["11"]["runs"]["feas_p_1over49"]["status"],
            "m11_degree4_K_lift_lead_reported_max_p": 0.020405,
            "conclusion": (
                "The old degree-3 NPA relaxation and (per lead SCS diagnostic) the degree-4 "
                "clique-localizer K-lift both admit pseudo-moments at m=11 with p ~ 1/49, the "
                "same value attained by the classical m=10 optimum. Therefore the degree-4 "
                "K-lift does NOT exclude alpha*(C7^2) >= 11; it provides no m=11 infeasibility "
                "or Farkas certificate. The relaxation is too weak at this normalization."
            ),
        },
        "independent_set_m10": {
            "source_file": "outputs/independent_set_m10.json",
            "alpha_C7boxC7_milp": ind["alpha_C7boxC7_milp"],
            "n_confusable_pairs": ind["n_confusable_pairs"],
            "witness_size": ind["witness_size"],
            "witness_vertices": ind["witness_vertices"],
            "witness_independent_verified": ind["witness_independent_verified"],
            "elapsed_s": ind["elapsed_s"],
            "interpretation": (
                "alpha(C7 box C7)=10 by exact HiGHS MILP (optimal). The listed 10 vertices are "
                "pairwise non-confusable. This gives a classical d=1 feasible point for m=10 "
                "with p=1/49, saturating N*p<=1; no classical 11-set exists, so an m=11 "
                "strategy must be genuinely quantum (or a pseudomoment of the relaxation)."
            ),
        },
        "svec_convention_check": {
            "source_file": "outputs/svec_convention_check.json",
            "tests": svec["tests"],
            "w02_direct_sdp_svec_is_colmajor": svec.get("w02_svec_is_colmajor"),
            "w06_svec_rows_are_rowmajor": svec.get("w06_rows_are_rowmajor"),
            "w06_svec_rows_are_colmajor": svec.get("w06_rows_are_colmajor"),
            "conclusion": svec["conclusion"],
            "impact": (
                "CLARABEL PSDTriangleConeT expects column-major upper-triangle svec; SCS 3.4 "
                "expects row-major. w02/direct_sdp SvecBlocks are column-major (consistent with "
                "Clarabel); the prior w06 clique_localizers._svec_rows_* helpers are row-major, "
                "so the prior w06 full-K direct CLARABEL run handed Clarabel permuted PSD rows "
                "(NOT the intended PSD matrices) for blocks of size >=3. Any cleaned/reduced "
                "model must match the solver convention (Clarabel: column-major; SCS: row-major)."
            ),
        },
        "degree3_scs": {
            "model": "old degree-3 NPA-2 reduced model (392 vars, 12 PSD blocks, 53 eq, 44 ineq; npa3_data.build_npa3)",
            "solver": "SCS 3.4.0 via scripts/scs_adapter.py (diagnostic only; not a certificate)",
            "settings": {"eps_abs": 1e-8, "eps_rel": 1e-8, "max_iters": 300000, "time_limit_secs": 300.0},
            "raw_file": "outputs/old_degree3_scs.json",
            "results": deg3,
            "reading": [
                "m=3,4,5,10 max_p: solved accurately; p equals 1/49=0.0204081632653 within ~1e-15; min block eig >= -3.1e-11; equality residual <= 1e-13.",
                "m=11 max_p: SCS hits the 300 s time limit, status 'solved (inaccurate - reached time_limit_secs)', p=0.0204026650 (~1/49 - 5.5e-6), min eig -6.3e-5, res_pri 2.7e-4, res_dual 1.1e-4. This is a near-max-p pseudo-moment at m=11, essentially the same cap as m=10.",
                "m=11 fixed p=1/49 feasibility: reaches p=0.0204081632603 (within 5e-12 of 1/49), min eig -5.7e-5, eq residual 1.7e-9, ineq violation 3.3e-10; SCS hits the time limit and reports inaccurate but strongly consistent with feasibility.",
                "m=11 fixed p=0.0005 feasibility: solved accurately (p=0.0005, min eig -1.8e-9, res_pri 2.8e-9). Expected: the zero pseudo-moment (p=0, all non-identity moments 0, M00=1) is always feasible, and convex mixing with it yields arbitrary small p; such small-p feasibility was never evidence for or against m=11.",
            ],
        },
        "degree4_k_lift": {
            "independently_reproduced_by_w12": False,
            "lead_reported_diagnostic": {
                "source": "lead qd-pod1 messages (2026-12-21), same pod",
                "cleaned_reduced_K_lift_m11_SCS_max_p": 0.020405,
                "cleaned_reduced_K_lift_m11_SCS_dual": -0.020403,
                "tightened_746eq_model_m11_p": 0.020408,
                "comment": (
                    "Lead's cleaned reduced K-lift SCS diagnostic at m=11 reaches p ~ 0.020405, "
                    "within ~3e-6 of 1/49, and the tightened 746-equality version p ~ 0.020408. "
                    "This is consistent with feasibility at the p=1/49 slice and does not exclude m=11. "
                    "w12 did not finish an independent K-lift build/solve after the harness restart."
                ),
            },
            "prior_w06_full_K_status": {
                "m10_status": "MaxTime after 1 iteration (CLARABEL, from prior R2 report)",
                "m11_status": "MaxTime after 1 iteration (CLARABEL, from prior R2 report)",
                "semantic_bug_found": (
                    "w06 full-K CLARABEL assembly used row-major svec rows while CLARABEL's "
                    "PSDTriangleConeT expects column-major svec; therefore the prior full-K "
                    "Clarabel receipts did not enforce the intended PSD blocks. Mode X/E via "
                    "w02/direct_sdp used column-major SvecBlocks and are semantically aligned "
                    "with CLARABEL (but were numerically non-convergent: NumericalError/inaccurate)."
                ),
            },
        },
        "semantic_assessment": {
            "is_valid_relaxation": (
                "Yes, structurally: the old degree-3 moment/localizer system and the degree-4 "
                "clique localizer blocks K_i(Q)=[[L_{H^2},L_{H B_i(Q)}],[L_{B_i(Q)H},L_{B_i(Q)^2}]] "
                "are valid consequences of any true POVM protocol (0<=B_i(Q)<=H, A_i(Q)A_j(Q)=0). "
                "The symmetry reduction by S_m x Aut(C7^2) and the isotypic block decomposition "
                "preserve the PSD conditions when computed in the matching svec convention."
            ),
            "normalization_and_direct_feasibility": (
                "With tau(X)=Tr(X)/d, tau(1)=1, H=sum_u A_i^u <= I, p=tau(A_a) and N*p=tau(H)<=1. "
                "For a true standard POVM (H=I_d) by symmetry N*p=1 so p=1/49 exactly. Thus p=1/49 "
                "is a complete (WLOG) direct-feasibility slice for true protocols: if the relaxed "
                "system is infeasible at p=1/49, no m-message protocol exists. Conversely the SDP "
                "always contains the zero pseudomoment (p=0, all non-identity moments zero, M00=1), "
                "and the feasible set is star-shaped around it (convex combination with the "
                "evaluation-at-zero positive functional), so raw feasibility without a p>0 slice is "
                "trivial for every m, and fixed small-p witnesses (e.g. p=0.0005) are expected."
            ),
            "does_degree4_model_exclude_m11": (
                "No, not on this evidence. To exclude m=11 the p=1/49 normalized system would need "
                "to be infeasible and admit a Farkas dual certificate. Instead the old degree-3 "
                "model already admits m=11 pseudo-moments with p ~ 1/49 (SCS diagnostic), and the "
                "lead's degree-4 K-lift reaches p ~ 0.020405 (~1/49). So the degree-4 localizer "
                "model only supplies valid upper-bound inequalities; it cannot by itself prove "
                "alpha*(C7^2) <= 10. Any upper-bound conclusion needs an additional argument "
                "(e.g. the Gap Lemma strip inequality Tr V_P <= 3, still open) or an infeasibility "
                "certificate at p=1/49, which was not found."
            ),
            "farkas_dual_small_m": (
                "For m<=10 a feasible primal point exists at p=1/49 (classical independent set / "
                "symmetrized moments), so NO Farkas infeasibility certificate can exist there; any "
                "dual y with A^T y = 0, y in dual cone must satisfy -b^T y >= 0 (weak duality). "
                "At m=11 the old degree-3 SCS solutions at p=1/49 have dual objective ~1e-7 ~ 0 "
                "(feasibility problem), i.e. no dual ray with b^T y < 0 certifying infeasibility "
                "was found; the solve ends time-limited/inaccurate. The fixed-p feasibility problem "
                "is not a Farkas certificate generator unless infeasible."
            ),
            "max_p_is_not_alpha_star": (
                "max p is not alpha* and is not a monotone upper bound on alpha*: padding a "
                "protocol with extra zero dimensions scales all non-identity moments by c<1 "
                "(convex mix with delta_0), so any genuine strategy has feasible pseudo-moments "
                "with p in (0,1/49]. The fact that max p ~ 1/49 at m=11 is therefore a statement "
                "about the relaxation admitting a 'd=1-like' pseudo-moment, not about alpha*."
            ),
        },
        "honest_surprises": [
            "Degree-3 max-p does not distinguish m=10 from m=11: both relax to p ~ 1/49 (m=11 time-limited at 0.020402665).",
            "Fixed p=1/49 is feasible/inaccurate at m=11 already in the degree-3 model; the degree-4 K-lift does not remove this pseudo-moment (lead SCS p~0.020405).",
            "The prior fixed-p=0.0005 SCS witness was a small-p near-zero point, not a max-p optimum; zero is always feasible, so such witnesses are uninformative.",
            "Prior w06 clique_localizers svec rows are row-major while CLARABEL expects column-major: the prior full-K CLARABEL SDP enforced permuted PSD blocks. SCS uses row-major; Clarabel-facing code must use column-major (direct_sdp/w02 SvecBlock is correct).",
            "alpha(C7 box C7)=10 verified exactly by HiGHS MILP (witness 10 vertices saved).",
        ],
        "not_done_limitations": [
            "No independent degree-4 K-lift SCS/CLARABEL solve by w12 after the harness restart (lead-reported numbers used, labelled as such).",
            "Degree-3 m=11 results are SCS diagnostic time-limited/inaccurate; not certificates.",
            "No Farkas rational/interval dual constructed (none can exist for m<=10; m=11 appears feasible at p=1/49).",
            "m=2 was not calibrated with the clique-localizer code (old npar=338; reduced block code requires m>=3 because OOdiff category is empty); this does not affect m>=3 conclusions.",
            "Gap Lemma strip inequality not addressed here (other workers).",
        ],
        "files": {
            "scripts/scs_adapter.py": "SCS 3.4 adapter for SDPData (row-major svec); verified conventions",
            "scripts/run_old_degree3_scs.py": "degree-3 SCS calibration driver",
            "scripts/check_svec_convention.py": "Clarabel vs SCS svec ordering check + prior helper check",
            "scripts/find_independent_set.py": "exact MILP alpha(C7 box C7)=10 witness",
            "scripts/build_calibration_report.py": "assembles this JSON",
            "outputs/old_degree3_scs.json": "raw SCS receipts for m=3,4,5,10,11",
            "outputs/old_degree3_scs.log": "captured log",
            "outputs/independent_set_m10.json": "alpha=10 witness + verification",
            "outputs/svec_convention_check.json": "svec convention tests",
            "outputs/calibration_small_m.json": "this summary",
            "README.md": "human-readable report",
            "submission.json": "structured submission",
        },
        "sha256_of_raw_outputs": {
            "old_degree3_scs.json": sha256_file(OUT / "old_degree3_scs.json"),
            "independent_set_m10.json": sha256_file(OUT / "independent_set_m10.json"),
            "svec_convention_check.json": sha256_file(OUT / "svec_convention_check.json"),
        },
    }
    (OUT / "calibration_small_m.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("wrote", OUT / "calibration_small_m.json")


if __name__ == "__main__":
    main()
