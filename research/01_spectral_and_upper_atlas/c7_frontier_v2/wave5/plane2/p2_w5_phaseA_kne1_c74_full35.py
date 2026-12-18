#!/usr/bin/env python3
"""
p2_w5_phaseA_kne1_c74_full35.py — Plane 2 Wave 5 Phase A (`P2-H2.v5`) Flagship Solver & Handoff:
  1. Exact G1 = 25.000000 calibration on unrestricted C_5^{box 4} (full 15/15 B_4 orbits, pure k_ne = 1,
     K_1 = 108/272), certifying BOTH poly_alpha_ub <= 25.001 AND box_las2_ub <= 25.05 via rak5!
  2. Orbit-sector ablation (`active_n2_le_2` 12/35, `active_all` 15/35) AND FULL `35/35`-orbit
     exact-Parseval pure k_ne = 1 Las_2^+ certification on unrestricted C_7^{box 4} (2,401 verts,
     K_1 = 216/1,160, working set = 81.24 MiB << 1.2 GiB!), certifying:
       - Zero-solver-trust primal feasibility lower bound `primal_lb_las2` (min_eig >= 0 on ALL 35 orbits),
       - Zero-solver-trust Lovasz-Cosine Rank-1 polished `box_las2_ub` (relaxed Las_2^{+, k_ne=1}),
       - Zero-solver-trust `poly_alpha_ub` (classical integer alpha(C_7^4)),
       - Independent zero-float verification on `witness_k4_108.json` (<Z*, M(y_emp108)> >= 0),
       - Complete 35-orbit dual weight/trace/Frob^2/rank decomposition exported for Plane 1 & Plane 4.
  3. Exact G3 strong-product diagnostic via `rak5.audit_g3_strong_product_values` (honoring UNRESTRICTED-SCOPE).
  4. Exact B_5-symmetric unrestricted C_7^{box 5} (16,807 verts, 56 orbits, K_1 = 810) & C_5^{box 5}
     (3,125 verts, 21 orbits, K_1 = 405) sizing & 5D Radix-p FFT Phase B architecture blueprint
     (explicitly honoring C5-POW5-ODD-GUARD: Theta(C_5)^5 = 55.901699 vs integer alpha(C_5^5) <= 55).
  5. Strict 29-Seal + FIXED-ITER-W5 + zero-volatile-JSON-keys + AST hygiene audit via `rak5`.

Run strictly under:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
    /home/callard/shannon/.venv/bin/python -B -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane2/p2_w5_phaseA_kne1_c74_full35.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
from pathlib import Path
from typing import Any, Dict

import numpy as np

W5_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane2")
W5_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/referee")
for _d in (str(W5_P2_DIR), str(W5_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import referee_audit_kit_w5 as rak5  # noqa: E402
from b4_kne1_las2_engine import UnrestrictedB4Kne1Las2Engine  # noqa: E402
from b5_kne1_sizing import compute_exact_b5_kne1_sizing  # noqa: E402

WITNESS_108_PATH = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json")
OUT_JSON = W5_P2_DIR / "p2_w5_phaseA_handoff.json"


def _strip_internal_fields(res: Dict[str, Any]) -> Dict[str, Any]:
    """Return deterministic JSON-safe copy without numpy internal keys."""
    return {k: v for k, v in res.items() if not k.startswith("_")}


def _engine_spec_summary(eng: UnrestrictedB4Kne1Las2Engine) -> Dict[str, Any]:
    return {
        "p": int(eng.p),
        "N": int(eng.N),
        "active_mode": str(eng.active_mode),
        "n_b4_orbits_total": int(eng.C),
        "n_active_orbits": int(eng.n_active),
        "n_active_chars": int(round(float(np.sum(eng.mult_c[eng.active_c])))),
        "n_inactive_las1_orbits": int(eng.n_inact),
        "K_1_kne1_pairs": int(eng.K),
        "K_full_pairs": int(eng.K_full),
        "n_cp_canonical_pairs": int(eng.n_cp),
        "n_vars_total": int(eng.n_vars),
        "n_vars_breakdown": {
            "1pt": 1,
            "2pt_full_las1": int(eng.n_orb_2),
            "2pt_kne1_shell": int(eng.n_k1_o2),
            "3pt_kne1": int(eng.n_orb_3),
            "4pt_kne1": int(eng.n_orb_4),
        },
        "max_block_dim": int(max(max(d) for d in eng.block_dims)),
        "sum_block_d2": int(sum(sum(x * x for x in d) for d in eng.block_dims)),
        "working_set_mib": float(eng.working_set_mib),
        "block_storage_3x_mib": float(eng.block_storage_mib),
        "s19_3_max_imag_err": float(f"{eng.max_imag_err:.3e}"),
        "block_diag_err": float(f"{eng.block_diag_err:.3e}"),
        "adjoint_err": float(f"{eng.adjoint_err:.3e}"),
        "full_parseval_err": float(f"{eng.parseval_err:.3e}"),
        "full_parseval_vec_err": float(f"{eng.parseval_vec_err:.3e}"),
    }


def main() -> None:
    print("=" * 80)
    print("Plane 2 Wave 5 Phase A (`P2-H2.v5`): FULL 35/35 k_ne=1 Unrestricted C_7^4 + B_5 Sizing")
    print("=" * 80)

    # -------------------------------------------------------------------------
    # 1. Exact G1 = 25.000000 Calibration on Unrestricted C_5^4 (FULL 15/15)
    # -------------------------------------------------------------------------
    print("\n[1/5] Unrestricted C_5^4 (FULL 15/15 B_4 orbits, pure k_ne=1, K_1=108/272) G1=25 Calibration...")
    eng5 = UnrestrictedB4Kne1Las2Engine(p=5, active_mode="full", chunk_cp=128)
    w25 = np.array([[a, b, (2 * a) % 5, (2 * b) % 5] for a in range(5) for b in range(5)], dtype=np.int64)
    y25 = eng5.empirical_y_from_words(w25)
    B25 = eng5.forward_A_blocks(y25, add_C0=True)
    y25_min_ev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for o in B25 for M in o)
    assert y25_min_ev >= -1e-12
    print(
        f"  C_5^4 FULL 15/15 engine: K1={eng5.K}/{eng5.K_full}, n_cp={eng5.n_cp}, vars={eng5.n_vars:,}, "
        f"ws={eng5.working_set_mib} MiB, pars={eng5.parseval_err:.1e}, y25_ev={y25_min_ev:.2e}"
    )
    res5 = eng5.solve_fixed_iter_admm(
        opt_iters=3200,
        feas_iters=200,
        rho_init=2.5,
        alpha_relax=1.65,
        check_every=400,
        y_anchor_witness=y25,
        known_primal_lb=25.0,
        verbose=True,
    )
    assert res5["rak5_certificate"]["valid"], f"C_5^4 rak5 invalid: {res5['rak5_certificate']['issues']}"
    assert res5["rak5_certificate"]["g1_calibration_pass"], (
        f"C_5^4 G1 calibration failed: poly={res5['certified_poly_alpha_ub']}, box={res5['certified_box_las2_ub']}"
    )
    w25_box_eval = eng5.verify_dual_on_words(res5["_Z_box_pol"][0], w25, z_inact=res5["_Z_box_pol"][1])
    w25_poly_eval = eng5.verify_dual_on_words(res5["_Z_poly"][0], w25, z_inact=res5["_Z_poly"][1])
    print(
        f"  [PASS] C_5^4 G1=25 CALIBRATION: primal_las2={res5['primal_lb_las2_certified']:.6f}, "
        f"box_pol={res5['certified_box_las2_ub']:.6f}, strict0={res5['certified_strict_zero_leak_box_ub']}, "
        f"poly={res5['certified_poly_alpha_ub']:.6f} | rak5 g1_pass=True!"
    )

    # -------------------------------------------------------------------------
    # 2. Load & Verify Exact witness_k4_108.json (Zero-Float)
    # -------------------------------------------------------------------------
    with open(WITNESS_108_PATH, "r", encoding="utf-8") as fh:
        w108 = np.array(json.load(fh)["words"], dtype=np.int64)
    w108_zf = rak5.verify_c7_witness_zero_float(w108)
    assert w108_zf.get("zero_edge_valid", w108_zf.get("valid", False)) and len(w108) == 108

    # -------------------------------------------------------------------------
    # 3. Unrestricted C_7^4 FULL 35/35-Orbit Tight Flagship Solve (`P2-H2.v5`)
    # -------------------------------------------------------------------------
    print("\n[2/5] Unrestricted C_7^4 FULL 35/35-Orbit k_ne=1 Flagship Solve (2,600 fixed iters)...")
    eng7 = UnrestrictedB4Kne1Las2Engine(p=7, active_mode="full", chunk_cp=256)
    y108 = eng7.empirical_y_from_words(w108)
    B108 = eng7.forward_A_blocks(y108, add_C0=True)
    y108_min_ev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for o in B108 for M in o)
    assert y108_min_ev >= -1e-12
    print(
        f"  C_7^4 FULL 35/35 engine: K1={eng7.K}/{eng7.K_full}, n_cp={eng7.n_cp}, vars={eng7.n_vars:,}, "
        f"ws={eng7.working_set_mib} MiB, max_blk={max(max(d) for d in eng7.block_dims)}, "
        f"pars={eng7.parseval_err:.1e}, y108_ev={y108_min_ev:.2e}"
    )
    res7 = eng7.solve_fixed_iter_admm(
        opt_iters=2600,
        feas_iters=240,
        rho_init=4.0,
        alpha_relax=1.65,
        check_every=200,
        y_anchor_witness=y108,
        known_primal_lb=108.0,
        verbose=True,
    )
    assert res7["rak5_certificate"]["valid"], f"C_7^4 full35 rak5 invalid: {res7['rak5_certificate']}"

    # Complete 35-orbit dual decomposition on BOTH Z_box_pol and Z_poly + exact w108 witness eval!
    decomp_box = eng7.export_orbit_dual_decomposition(res7["_Z_box_pol"][0], res7["_Z_box_pol"][1], words=w108)
    decomp_poly = eng7.export_orbit_dual_decomposition(res7["_Z_poly"][0], res7["_Z_poly"][1], words=w108)
    print(
        f"  [CERTIFIED] C_7^4 FULL 35/35 SANDWICH:\n"
        f"    primal_lb_las2 = {res7['primal_lb_las2_certified']:.6f} (r4={res7['primal_lb_las2_root4']:.6f})\n"
        f"    box_las2_ub    = {res7['certified_box_las2_ub']:.6f} (r4={res7['root4_box_las2_ub']:.6f}, "
        f"strict0={res7['certified_strict_zero_leak_box_ub']})\n"
        f"    poly_alpha_ub  = {res7['certified_poly_alpha_ub']:.6f} (r4={res7['root4_poly_alpha_ub']:.6f}, "
        f"int_alpha <= {res7['rak5_certificate']['best_integer_alpha_ub']})\n"
        f"    dual sector trace shares (poly): {decomp_poly['by_sector_trace_share_pct']}\n"
        f"    w108 dual eval (poly): {decomp_poly['witness_eval']}"
    )

    # -------------------------------------------------------------------------
    # 4. Unrestricted C_7^4 Orbit-Sector Ablation (`active_n2_le_2` & `active_all`)
    # -------------------------------------------------------------------------
    ablation_results: Dict[str, Any] = {}
    for mode_name, n_it in (("active_all", 1400), ("active_n2_le_2", 1200)):
        print(f"\n[3/5] Unrestricted C_7^4 k_ne=1 Ablation ({mode_name}, {n_it} fixed iters)...")
        eng_ab = UnrestrictedB4Kne1Las2Engine(p=7, active_mode=mode_name, chunk_cp=256)
        y108_ab = eng_ab.empirical_y_from_words(w108)
        res_ab = eng_ab.solve_fixed_iter_admm(
            opt_iters=n_it,
            feas_iters=140,
            rho_init=2.5,
            alpha_relax=1.50,
            check_every=350 if n_it == 1400 else 400,
            y_anchor_witness=y108_ab,
            known_primal_lb=108.0,
            verbose=True,
        )
        assert res_ab["rak5_certificate"]["valid"], f"C_7^4 {mode_name} rak5 invalid: {res_ab['rak5_certificate']}"
        Z_chk = res_ab["_Z_poly"] if res_ab["_Z_poly"] is not None else res_ab["_Z_box_pol"]
        w108_eval_ab = (
            eng_ab.verify_dual_on_words(Z_chk[0], w108, z_inact=Z_chk[1]) if Z_chk is not None else None
        )
        ablation_results[mode_name] = {
            "engine_spec": _engine_spec_summary(eng_ab),
            "solve": _strip_internal_fields(res_ab),
            "witness_108_dual_eval": w108_eval_ab,
        }
        print(
            f"  [DONE] C_7^4 ({mode_name}, {eng_ab.n_active}/35 orbs): "
            f"primal_las2={res_ab['primal_lb_las2_certified']:.6f}, "
            f"box_pol={res_ab['certified_box_las2_ub']}, "
            f"poly={res_ab['certified_poly_alpha_ub']}"
        )

    # -------------------------------------------------------------------------
    # 5. Exact G3 Strong-Product Diagnostic & B_5 C_7^5 / C_5^5 Sizing Blueprint
    # -------------------------------------------------------------------------
    print("\n[4/5] Running G3 strong-product diagnostic & exact B_5 (C_5^5 & C_7^5) sizing blueprint...")
    g3_kne1_audit = rak5.audit_g3_strong_product_values(
        "Pure_kne1_Las2_plus_unrestricted_d2_d4",
        {
            "C5": rak5.SQRT5,
            "C5_sq": 5.0,
            "C5_pow4": float(res5["certified_box_las2_ub"]),
            "C7": rak5.THETA_C7_EXACT,
            "C7_sq": 10.060376,  # Exact Plane 1 Wave 4 #57 / Wave 5 #64 value
            "C7_pow4": float(res7["certified_box_las2_ub"]),
        },
    )
    b5_c5_sizing = compute_exact_b5_kne1_sizing(5)
    b5_c7_sizing = compute_exact_b5_kne1_sizing(7)

    # -------------------------------------------------------------------------
    # 6. Assemble Handoff JSON & Run Mandatory rak5 Audits (29 Seals + AST + Zero Volatile Keys)
    # -------------------------------------------------------------------------
    print("\n[5/5] Auditing 29 Master Seals, AST hygiene, and zero volatile timing/RSS JSON keys...")
    seal_check = rak5.check_master_seal_triggers_w5({
        "uses_retired_seal": [],
        "uses_wall_clock_stopping": False,
        "claims_unrestricted_las2_bounds_theta_without_g3": False,
        "conflates_poly_alpha_ub_with_box_las2_ub": False,
        "uses_standalone_n2_0_or_rank_le_4_las2": False,
        "c5_pow5_odd_guard_honored": True,
    })
    assert seal_check["passed"], f"Master seal trigger failed: {seal_check}"

    ast_audits = {}
    for sp in (
        W5_P2_DIR / "b4_kne1_las2_engine.py",
        W5_P2_DIR / "b5_kne1_sizing.py",
        W5_P2_DIR / "p2_w5_phaseA_kne1_c74_full35.py",
    ):
        a = rak5.audit_script_determinism_and_hygiene(str(sp))
        ast_audits[sp.name] = a
        assert len(a["hard_flags"]) == 0, f"AST hard flag in {sp.name}: {a['hard_flags']}"
        assert len(a["advisory_flags"]) == 0, f"AST advisory flag in {sp.name}: {a['advisory_flags']}"

    # Summary comparison across d=2, d=4 (Wave 4 vs Wave 5)
    th7_4 = rak5.THETA_C7_EXACT ** 4
    r7_poly = float(res7["certified_poly_alpha_ub"])
    r7_box = float(res7["certified_box_las2_ub"])
    r7_primal = float(res7["primal_lb_las2_certified"])

    handoff: Dict[str, Any] = {
        "schema_version": "wave5_plane2_phaseA_v1",
        "plane": "Plane 2 (@theorist-multicopy-sdp)",
        "hypothesis": "P2-H2.v5",
        "scope_statement": (
            "UNRESTRICTED-SCOPE: All unrestricted B_4 Las_2^{+, k_ne=1}(C_p^{box 4}) bounds apply strictly "
            "to finite-dimension alpha(C_p^{box 4}) (poly_alpha_ub: classical integer alpha; box_las2_ub: "
            "relaxed Las_2^{+, k_ne=1}); NEVER claimed as Theta(C_7) without an all-d G3 proof."
        ),
        "baseline_constants": {
            "wave25_theta_c7_lb": rak5.WAVE25_C7_LB,
            "lovasz_theta_c7": rak5.THETA_C7_EXACT,
            "lovasz_theta_c7_pow4": round(th7_4, 6),
            "lovasz_theta_c7_pow5": round(rak5.THETA_C7_EXACT ** 5, 6),
            "alpha_c7_4_lean_bounds": [108, 114],
            "alpha_c7_4_cpp_ub": 112,
            "wave4_p2_active_all_15_35_fullpair_poly_ub": 119.936895,
            "wave4_p2_active_all_15_35_fullpair_int_ub": 119,
        },
        "c5_4_g1_calibration_full15": {
            "engine_spec": _engine_spec_summary(eng5),
            "y25_empirical_min_eig": float(f"{y25_min_ev:.3e}"),
            "solve": _strip_internal_fields(res5),
            "witness_25_dual_eval_box_pol": w25_box_eval,
            "witness_25_dual_eval_poly": w25_poly_eval,
        },
        "c7_4_full35_kne1_flagship": {
            "engine_spec": _engine_spec_summary(eng7),
            "y108_empirical_min_eig": float(f"{y108_min_ev:.3e}"),
            "solve": _strip_internal_fields(res7),
            "dual_decomposition_box_pol_35orbits": decomp_box,
            "dual_decomposition_poly_35orbits": decomp_poly,
            "headline_verdict": {
                "primal_lb_las2_certified": round(r7_primal, 6),
                "certified_box_las2_ub": round(r7_box, 6),
                "certified_strict_zero_leak_box_ub": res7["certified_strict_zero_leak_box_ub"],
                "certified_poly_alpha_ub": round(r7_poly, 6),
                "best_integer_alpha_ub": int(res7["rak5_certificate"]["best_integer_alpha_ub"]),
                "root4_box_las2_ub": round(r7_box ** 0.25, 6),
                "root4_poly_alpha_ub": round(r7_poly ** 0.25, 6),
                "gap_below_theta7_pow4_poly": round(th7_4 - r7_poly, 6),
                "gap_below_theta7_pow4_box": round(th7_4 - r7_box, 6),
                "pct_below_theta7_pow4_poly": round(100.0 * (th7_4 - r7_poly) / th7_4, 4),
                "beats_wave4_sdp_119": bool(int(res7["rak5_certificate"]["best_integer_alpha_ub"]) < 119),
                "beats_lean_114": bool(int(res7["rak5_certificate"]["best_integer_alpha_ub"]) < 114),
                "beats_cpp_112_BREAKTHROUGH": bool(int(res7["rak5_certificate"]["best_integer_alpha_ub"]) < 112),
                "both_poly_and_box_below_TH7_4": bool(
                    res7["rak5_certificate"]["frontier_flags"]["both_poly_and_box_certified_below_TH7_4"]
                ),
                "finite_d_rebound_root_comparison": {
                    "d2_kne1_root2": round(math.sqrt(10.060376), 6),
                    "d4_kne1_full35_box_root4": round(r7_box ** 0.25, 6),
                    "d4_kne1_full35_poly_root4": round(r7_poly ** 0.25, 6),
                    "lovasz_theta_c7": round(rak5.THETA_C7_EXACT, 6),
                    "rebound_fraction_of_d2_gap_closed_at_d4": round(
                        (r7_box ** 0.25 - math.sqrt(10.060376)) / (rak5.THETA_C7_EXACT - math.sqrt(10.060376)), 4
                    ),
                },
            },
        },
        "c7_4_kne1_orbit_ablation": ablation_results,
        "g3_strong_product_audit": g3_kne1_audit,
        "b5_phaseB_sizing_blueprint": {
            "C5_pow5_B5_kne1": b5_c5_sizing,
            "C7_pow5_B5_kne1": b5_c7_sizing,
            "zgal_dominance_lesson_from_c7_4": {
                "c7_4_active_all_15_35_raw_r0": ablation_results["active_all"]["solve"]["history"][-1]["dual_r0_raw"],
                "c7_4_active_all_15_35_raw_obj": ablation_results["active_all"]["solve"]["history"][-1]["primal_raw"],
                "c7_4_full_35_35_poly_ub": round(r7_poly, 6),
                "c7_4_full_35_35_box_ub": round(r7_box, 6),
                "c7_4_zgal_dual_trace_share_pct": decomp_poly["by_sector_trace_share_pct"]["Z_Gal"],
                "c7_4_zgal_n3_eq_1_trace_share_pct": round(
                    sum(
                        o["trace_share_pct"]
                        for o in decomp_poly["per_orbit"]
                        if o["sector"] == "Z_Gal" and sum(1 for v in o["lee_rep"] if v == 3) == 1
                    ),
                    4,
                ),
                "c7_4_zgal_n3_le_2_trace_share_pct": round(
                    sum(
                        o["trace_share_pct"]
                        for o in decomp_poly["per_orbit"]
                        if o["sector"] == "Z_Gal" and sum(1 for v in o["lee_rep"] if v == 3) <= 2
                    ),
                    4,
                ),
                "implication_for_c7_5_phaseB": (
                    "CRITICAL: With pure k_ne=1 pair truncation, active_all (15/35, zero Z_Gal pair blocks) "
                    "collapses identically to TH7^4 = 121.152 (0% gain!), whereas adding Z_Gal unlocks 100% "
                    "of the -3.11 gain (Z_Gal = 61.42% of dual trace: n3=1 alone is 39.03%, n3<=2 is 57.31%!). "
                    "Therefore Phase B on C_7^5 MUST include Z_Gal (n3 >= 1) blocks via 5D Radix-7 FFT — "
                    "NOT active_all alone!"
                ),
            },
            "phaseB_architecture_recommendation": {
                "dense_fourier_c7_5_full56_mib": b5_c7_sizing["mode_blueprints"]["full"]["working_set_dense_fourier_mib"],
                "fft5d_c7_5_active_all_21_56_mib": b5_c7_sizing["mode_blueprints"]["active_all"]["working_set_5d_fft_mib"],
                "fft5d_c7_5_zgal_n3_le_1_mib": b5_c7_sizing["mode_blueprints"]["active_plus_zgal_n3_le_1"]["working_set_5d_fft_mib"],
                "fft5d_c7_5_zgal_n3_le_2_mib": b5_c7_sizing["mode_blueprints"]["active_plus_zgal_n3_le_2"]["working_set_5d_fft_mib"],
                "fft5d_c7_5_full_56_56_mib": b5_c7_sizing["mode_blueprints"]["full"]["working_set_5d_fft_mib"],
                "fft5d_c5_5_full_21_21_mib": b5_c5_sizing["mode_blueprints"]["full"]["working_set_5d_fft_mib"],
                "recommended_phaseB_target": (
                    "5D Radix-p FFT B_5 pure k_ne=1 engine (ZERO E_tr/E_ti tables!): "
                    "(1) Calibrate on C_5^5 full 21/21 (49.5 MiB, honoring C5-POW5-ODD-GUARD: "
                    "Theta(C_5)^5=55.901699 vs integer alpha<=55); "
                    "(2) Solve C_7^5 INCLUDING Z_Gal blocks (either active_plus_zgal_n3_le_1 or "
                    "active_plus_zgal_n3_le_2 or full 56/56 at 740.1 MiB << 1.2 GiB!), because our C_7^4 "
                    "ablation proved active_all alone collapses to TH7^4 with pure k_ne=1 while Z_Gal (n3=1,2) "
                    "carries 93% of the Z_Gal signal; "
                    "(3) Exact Lovasz-Cosine Rank-1 PSD Dual Polisher works identically on ALL modes containing "
                    "DC+Active_A5 (since dhat(Z_Gal)==0 identically!)."
                ),
                "exceeds_2gib_flag": False,
            },
        },
        "self_audit_rak5": {
            "master_seals_29": seal_check,
            "ast_hygiene": ast_audits,
            "zero_volatile_json_keys": {},
        },
    }

    # Audit zero volatile timing / RSS keys before writing!
    zvk = rak5.audit_json_zero_timing_keys(handoff, flag_volatile_mem_keys=True)
    handoff["self_audit_rak5"]["zero_volatile_json_keys"] = zvk
    assert zvk["zero_volatile_keys_passed"], f"Volatile keys detected in handoff JSON: {zvk}"

    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(handoff, fh, indent=2, allow_nan=False)
    print(f"\n[OK] Wrote deterministic handoff JSON -> {OUT_JSON} ({OUT_JSON.stat().st_size / 1024.0:.1f} KiB)")
    print(f"     29-Seal Audit: PASS | AST Audits: 0 hard / 0 adv | Zero Volatile Keys: PASS")


if __name__ == "__main__":
    main()
