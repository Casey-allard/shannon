#!/usr/bin/env python3
r"""Move 43C (M43-C — STRICTLY ZERO-MATMUL, local single-threaded):
  Cross-Branch Unification Audit & Updated Distance-to-Proof Scorecard.
  Reads actual JSON receipts from Convocation 10, Move 40, Move 41, Move 42,
  and Move 43A/B, verifies internal cross-move consistency, and outputs
  `m43c_scorecard_out.json`.
"""
from __future__ import annotations

import ast
import json
import math
import os
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
REPO = EXP.parent.parent

BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
VT_CBAR7 = 7.0 / VT_C7


def ast_check(p: Path) -> int:
    t = ast.parse(p.read_text())
    vs = [
        n.lineno for n in ast.walk(t)
        if isinstance(n, ast.MatMult)
        or (isinstance(n, ast.Name) and n.id in BANNED_IDS)
        or (isinstance(n, ast.Attribute) and n.attr in BANNED_IDS)
    ]
    assert not vs, f"AST violation in {p.name}: {vs}"
    return sum(1 for _ in ast.walk(t))


def load_j(rel_from_exp: str) -> dict:
    return json.loads((EXP / rel_from_exp).read_text())


def main() -> None:
    t0 = time.perf_counter()
    nodes = ast_check(Path(__file__).resolve())
    print(f"[Gate] AST ZERO-MATMUL CHECK PASSED ({nodes} nodes, 0 viol)", flush=True)

    c10 = load_j("2026-12-24_convocation10-flt-contradiction-frey-object-review-board/checks/a1_conv10_probes.json")
    m40b = load_j("2026-12-24_move40-zero-matmul-trackm-d8-qh-switching-and-c77-allorbit-h9cube/move40b_qh_2out3in_and_jsr_switching_wick_out.json")
    m41a = load_j("2026-12-24_move41-frey-first-strike/m41a_qhp_anatomy_out.json")
    m41a_nc = load_j("2026-12-24_move41-frey-first-strike/m41a_b49_nochordal_out.json")
    m41b_rlt = load_j("2026-12-24_move41-frey-first-strike/m41b_rlt3_row_relaxed_out.json")
    m41b_p23 = load_j("2026-12-24_move41-frey-first-strike/m41b_part23_out.json")
    m41c_cp = load_j("2026-12-24_move41-frey-first-strike/m41c_cayley_cutplane_out.json")
    m41c_h9 = load_j("2026-12-24_move41-frey-first-strike/m41c_cayley_s7_and_h9_z2_out.json")
    m42a = load_j("2026-12-24_move42-frey-contradiction-sharpening/m42a_tracial_w323_b49_out.json")
    m42b = load_j("2026-12-24_move42-frey-contradiction-sharpening/m42b_trackm_multifiber_and_karp_out.json")
    m42c = load_j("2026-12-24_move42-frey-contradiction-sharpening/m42c_twoscale_slice_census_out.json")
    m43a = json.loads((HERE / "m43a_branch_a_dual_cert_out.json").read_text())
    m43b = json.loads((HERE / "m43b_h9_pow4_oddf1_and_b49_out.json").read_text())

    # Cross-move consistency checks
    checks = {}
    checks["vt_c7_match_m42a"] = abs(m42a["part2_b46"]["vt_c7"] - VT_C7) < 1e-12
    checks["qhp_vt_match_c10_m41a"] = abs(c10["T3"]["T3_1b_QH"]["vt_QHp"] - m41a["qh7"]["vt_qhp"]) < 1e-10
    checks["qhp_deg_32"] = (m41a["qh7"]["deg_qhp"] == 32 and c10["T3"]["T3_1b_QH"]["QHp_deg"] == 32)
    checks["qhp_b49_monotone"] = bool(m41a_nc["monotone_qhp_le_qh_verified"])
    checks["rlt3_decay_monotone"] = (
        m41b_rlt["C_7_2"]["delta_over_x0"] > m41b_rlt["C_7_3"]["delta_over_x0"] > m41b_rlt["C_7_4"]["delta_over_x0"]
    )
    checks["rader_l2_all_le_1"] = all(
        m41b_p23["part3_rader_l2"][k]["ratio_vs_q2d3"] <= 1.0 + 1e-12
        for k in ("C7_d3_ctrl", "C7_d4_full", "C7_d4_stat", "C7_d5_full", "C7_d5_stat")
    )
    checks["cayley_s7_no_gap"] = m41c_cp["C7_full"]["lp_lb"] >= 629.9999
    checks["h9_vt_match_m41c_m43b"] = abs(m41c_h9["part2_h9_z2_graded"]["vt_h9"] - m43b["part1_h9_dual1p"]["vt_h9"]) < 1e-8
    checks["h9_odd_f1_nonpos_auto"] = bool(m43b["part1_h9_dual1p"]["odd_F1_nonpos_auto"])
    checks["b49_cbar7_2_tight_lt_vt"] = m43b["part2_b49_tight"]["Cbar_7_2_tight"]["root_ub"] < VT_CBAR7
    checks["b49_cbar7_2_consistent_m42a"] = (
        m42a["part1_b49_w323"]["Cbar_7_2"]["lb"] <= m43b["part2_b49_tight"]["Cbar_7_2_tight"]["lb"]
        and m43b["part2_b49_tight"]["Cbar_7_2_tight"]["ub"] <= m42a["part1_b49_w323"]["Cbar_7_2"]["ub"]
    )
    checks["trackm_beta1_exact_1"] = all(
        abs(r["ratio_vs_m40a1"] - 1.0) < 1e-10 for r in m42b["part1_trackm"]["beta_1"]
    )
    checks["karp_m1_eq_2_both"] = (
        m42b["part2_karp"]["Q_H"]["lam_max"] == 2.0
        and m42b["part2_karp"]["Q_H"]["bf_dual_max_viol"] == 0.0
        and m42b["part2_karp"]["Q_H_plus"]["lam_max"] == 2.0
        and m42b["part2_karp"]["Q_H_plus"]["bf_dual_max_viol"] == 0.0
    )
    checks["m43a_sup_hyp_both"] = (
        bool(m43a["part1_dual_multipliers"]["dual_I5"]["is_exact_sup_hyperplane"])
        and bool(m43a["part1_dual_multipliers"]["dual_H3"]["is_exact_sup_hyperplane"])
    )
    checks["m43a_ribet1_c5_zero"] = max(
        m43a["part2_ribet1_a3"][k]["max_res"] for k in ("C5_I5", "C5_4_KF", "C5_4_KF_chiral", "C5_6_I3f")
    ) <= 1e-15
    checks["m43a_ribet1_c7_le_1"] = max(
        m43a["part2_ribet1_a3"][k]["max_res_over_bnd"] for k in ("I_10", "I_33", "I_108", "I_367", "I_1109", "I_1120")
    ) <= 1.0
    checks["m42c_c5_qorth_zero"] = max(
        m42c["sets"][k]["t42_sanitized"]["tau_0.5"]["Q_orth_max"]
        for k in ("C5_4_KF", "C5_4_KF_chiral", "C5_6_I3f")
    ) <= 1e-30
    checks["lean4_specs_exists"] = (HERE / "LEAN4_SPECS.md").exists()

    all_ok = all(checks.values())
    assert all_ok, f"Consistency check failed: {[k for k, v in checks.items() if not v]}"

    # Updated Distance-to-Proof Scorecard (Conv 10 §2.5 -> Post-Move 43)
    scorecard = [
        {
            "component": "Existence & Galois Non-Integrality (F_A, T1-A2)",
            "pre_move41": "PROVED (100%)",
            "post_move43": "PROVED",
            "key_evidence": "t^3+7t^2-49t+49=0; delta_n > 0 for all n >= 1; Lean-4 spec in LEAN4_SPECS.md §1.",
            "receipt": "conv10/checks/a1_conv10_probes.json",
        },
        {
            "component": "Keyed-Flat Immunity Audit (T3-STRESS)",
            "pre_move41": "PROVED (100%)",
            "post_move43": "PROVED",
            "key_evidence": "I_3(f) (125v, H_cyl_k/k=ln 5); Ribet-1 max_res=8.33e-17, Q_orth(0.5)=3.94e-33.",
            "receipt": "move43/m43a_branch_a_dual_cert_out.json",
        },
        {
            "component": "Branch A: RLT-3 + edge_zero delta_n^min (A2)",
            "pre_move41": "OPEN (d=2,3,4 delta=0 infeas)",
            "post_move43": "KILLED",
            "key_evidence": "delta/x0 decays exponentially: 0.007544 (d=2) -> 0.000569 (d=3) -> 0.000012 (d=4); C_5=0.",
            "receipt": "move41/m41b_rlt3_row_relaxed_out.json",
        },
        {
            "component": "Branch A: Rader-7 ||p||_2^2 <= 7^{-2n/3} & Phi(eta) > ln vt_7 (S1, A1)",
            "pre_move41": "OPEN (16/16 at eta=0, d<=4)",
            "post_move43": "PASS (finite n<=5) / OPEN (all-n, eta>0)",
            "key_evidence": "P_4 full=0.6330x/stat=0.6701x, P_5 full=0.4328x/stat=0.5205x; B_n p(0)=vt_7^{-n}; H_3/I_5 exact sup hyperplanes t*=1.0.",
            "receipt": "move41/m41b_part23_out.json + move43/m43a_branch_a_dual_cert_out.json",
        },
        {
            "component": "Branch A: T2-Ribet-1 Disjoint-Slice Defect (A3)",
            "pre_move41": "WOUND (prior art noted)",
            "post_move43": "PASS (finite) / OPEN (all-n)",
            "key_evidence": "Exact C_5 controls <=8.33e-17; C_7 witnesses I_10..I_1120 res/bnd in [0.0633, 0.1458] << 1.0.",
            "receipt": "move43/m43a_branch_a_dual_cert_out.json",
        },
        {
            "component": "Branch A: T4-2 Slice-Descent & T4-3A Winding",
            "pre_move41": "WOUND",
            "post_move43": "KILLED",
            "key_evidence": "E_1_frac (I_367=0.111, I_1120=0.120 vs rand=0.129; only I_1109 spikes 0.229); M_U2 decays 0.700->0.602; IS3_w matches random.",
            "receipt": "move42/m42c_twoscale_slice_census_out.json",
        },
        {
            "component": "Branch B: Q_H^+ Tighter Hyperplane (T3-1b)",
            "pre_move41": "Structure PROVED (0 prior hits)",
            "post_move43": "WOUND (structure proved; alpha^2 in [17,21])",
            "key_evidence": "deg=32, non=16, alpha=4, vt=vt'=5.216755; Z_7^4 LP vt=27.214530; alpha_qc(Q_H)=alpha_qc(Q_H^+)=4.000 (chordal=False); 17<=alpha^2<=21 (661.99M BnB).",
            "receipt": "move41/m41a_qhp_anatomy_out.json + move41/m41a_b49_nochordal_out.json",
        },
        {
            "component": "Branch B: H_9^k odd-F_1 Limit (T1-B1)",
            "pre_move41": "OPEN (k=2,3 = 99.0%)",
            "post_move43": "PASS (analytic M_k(1/k) >= J proved; full k=4 SDP OPEN)",
            "key_evidence": "Full Z_2^k SDP k*gap: 0.005020->0.009775->0.014306 (98.2-99.0% gap); H_0[diag+E]>=0.065580>0 proves M_k(1/k)>=J_{9^k} (k*gap->0.005020); DE_2 probe b2=0 optimal; k=4 Lanczos unconverged (res=0.257).",
            "receipt": "move41/m41c_cayley_s7_and_h9_z2_out.json + move43/m43b_h9_pow4_oddf1_and_b49_out.json",
        },
        {
            "component": "Branch B: Cay(S_7, S_30) Shift-Gap Universality (T1-A3)",
            "pre_move41": "Exact K_8 PROVED; dual OPEN",
            "post_move43": "KILLED (universality); K_8/shift structure PROVED",
            "key_evidence": "CutPlane LP: Cay(S_5) 29.0018/30.0 (3.33% gap), Cay(S_7) lp_lb=629.999979 (drop=False) vs 629.999999 (drop=True), res=0.0.",
            "receipt": "move41/m41c_cayley_cutplane_out.json",
        },
        {
            "component": "Branch B: B49 / Theta_tr / NPA-omega & W32.3 (S2 x S3)",
            "pre_move41": "OPEN (alpha_qc(C_7^2)=10, C_7^3<=35)",
            "post_move43": "PASS (finite d=1,2 W32.3) / OPEN (all-d)",
            "key_evidence": "Cbar_7^1=2.0, Cbar_7^2 tight=[4.2400638, 4.2400639] (root=2.0591415 < vt=2.1099163), C_7^2=10.4507, H_9^1=H_8^1=3.0; B46 p*=0.1238182.",
            "receipt": "move42/m42a_tracial_w323_b49_out.json + move43/m43b_h9_pow4_oddf1_and_b49_out.json",
        },
        {
            "component": "Branch B: Track M Multi-Fiber (S6, Conj T2-M3)",
            "pre_move41": "Demoted by M40A-1 to neutral",
            "post_move43": "KILLED",
            "key_evidence": "M40A-1-corrected (6,5),(7,5),(8,5): beta=1 ratio=[1.0,1.0,1.0], beta=100 flat [1.000052..3] (E=-5.8e-5).",
            "receipt": "move42/m42b_trackm_multifiber_and_karp_out.json",
        },
        {
            "component": "Branch B: Tropical Karp M_1 Escape (T4-3B)",
            "pre_move41": "OPEN (M_0 Perron clarified = 2.0)",
            "post_move43": "KILLED (at weight <= 2)",
            "key_evidence": "Q_H (588 states, 13,720 edges) & Q_H^+ (441 states, 6,370 edges): exact Bellman-Ford dual lam_max=2.0, bf_viol=0.0.",
            "receipt": "move42/m42b_trackm_multifiber_and_karp_out.json",
        },
    ]

    key_metrics = {
        "vt_c7": VT_C7,
        "vt_cbar7": VT_CBAR7,
        "m40b_c7_3_qh_lb": m40b.get("part1_c73_qh", {}).get("best_total", None),
        "m41a_qhp_deg": m41a["qh7"]["deg_qhp"],
        "m41a_qhp_sq_alpha_lb": m41a["qhp_sq_exact"]["alpha_lb"],
        "m41b_rlt3_c7_4_delta_over_x0": m41b_rlt["C_7_4"]["delta_over_x0"],
        "m41b_rader_c7_5_full_ratio": m41b_p23["part3_rader_l2"]["C7_d5_full"]["ratio_vs_q2d3"],
        "m41b_rader_c7_5_stat_ratio": m41b_p23["part3_rader_l2"]["C7_d5_stat"]["ratio_vs_q2d3"],
        "m41c_cayley_s7_full_lp_lb": m41c_cp["C7_full"]["lp_lb"],
        "m41c_h9_sq_kgap_full": m41c_h9["part2_h9_z2_graded"]["h9_sq"]["k_times_gap_full"],
        "m41c_h9_cube_kgap_full": m41c_h9["part2_h9_z2_graded"]["h9_cube"]["k_times_gap_full"],
        "m42a_b46_p_cross": m42a["part2_b46"]["p_cross"],
        "m42b_karp_qh_lam": m42b["part2_karp"]["Q_H"]["lam_max"],
        "m42b_karp_qhp_lam": m42b["part2_karp"]["Q_H_plus"]["lam_max"],
        "m43a_dual_h3_max_p": m43a["part1_dual_multipliers"]["dual_H3"]["max_p_of_S"],
        "m43a_dual_i5_max_p": m43a["part1_dual_multipliers"]["dual_I5"]["max_p_of_S"],
        "m43b_h0_min_e": m43b["part1_h9_dual1p"]["min_h0_e"],
        "m43b_b49_cbar7_2_tight_lb": m43b["part2_b49_tight"]["Cbar_7_2_tight"]["lb"],
        "m43b_b49_cbar7_2_tight_ub": m43b["part2_b49_tight"]["Cbar_7_2_tight"]["ub"],
        "m43b_b49_cbar7_2_tight_root_ub": m43b["part2_b49_tight"]["Cbar_7_2_tight"]["root_ub"],
    }

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "ast_nodes": nodes,
        "consistency_checks": checks,
        "n_checks_passed": sum(1 for v in checks.values() if v),
        "n_checks_total": len(checks),
        "key_metrics": key_metrics,
        "scorecard_post_move43": scorecard,
    }
    (HERE / "m43c_scorecard_out.json").write_text(json.dumps(out, indent=2))
    print(f"  [Consistency] {out['n_checks_passed']}/{out['n_checks_total']} PASS", flush=True)
    print(f"  [Scorecard] {len(scorecard)} rows updated -> m43c_scorecard_out.json", flush=True)
    print(f"Move 43C complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
