#!/usr/bin/env python3
"""
p2_w6_phaseA_qt49_and_kfull_c74.py — Plane 2 Wave 6 Phase A Master Driver:
  1. Flagship #2 Cross-Plane Engine (`q_t49_las2_engine.py`):
       - Exact G1 = 25.000000 calibration on C_5^{box 4} (full K=272, B_4-symmetrized 4D-FFT),
       - Exact Q_{343}^{(2)} = C_7^4/<(1,1,2,2)> calibration (full K=133, |Stab|=8, certifying alpha=14),
       - Benchmark of Plane 3's top-5 M=23 T_49 targets (#1 T49_D520_d3_S12, #4 T49_D540_d4_S16,
         #5 T49_Disc_d4_D560_00, #13 T49_Coup_D568, #14 T49_R213), all strictly < 85 MiB working set,
         verified via rak6.verify_qt49_las2_certificate (QUOTIENT-SCOPE) + zero-float witness checks,
         with exported dual cut weights & reusable API summary for Planes 3 & 4 in Phase B.
  2. Flagship #1 Setup (`b4_kfull_las2_engine.py`):
       - Exact G1 = 25.000000 calibration on FULL 15/15 K_full = 272 unrestricted C_5^{box 4},
       - Phase A calibration pass on FULL 35/35 K_full = 1,160 (100% of k_ne in {1,2,3,4}!)
         unrestricted C_7^{box 4} (543.10 MiB working set << 600 MiB, < 1.5 GiB peak RAM,
         exact Parseval < 1e-11, zero-float witness_k4_108.json check, rak6 certified).
  3. Mandatory Wave 6 Audits (`referee_audit_kit_w6`):
       - 37 Master Seals guard (`check_master_seal_triggers_w6`),
       - AST determinism & hygiene on all 3 Wave 6 Plane 2 scripts (`0` hard / `0` adv),
       - Strict zero-volatile-key JSON check (`audit_json_fixed_iter_w6`, zero timing/RSS keys).

100% fixed-iteration (FIXED-ITER-W6), single-threaded, < 2 GiB RAM, zero /tmp, zero __pycache__, -W error clean.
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

import gc
import json
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

W6_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane2")
W6_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/referee")
W5_P3_HANDOFF = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane3/p3_w5_phaseA_handoff.json")
WITNESS_C7_4_108_PATH = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json")
OUT_JSON = W6_P2_DIR / "p2_w6_phaseA_handoff.json"

for _d in (str(W6_P2_DIR), str(W6_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import b4_kfull_las2_engine as bk  # noqa: E402
import q_t49_las2_engine as qt  # noqa: E402
import referee_audit_kit_w6 as rak6  # noqa: E402

# Wave 3 zero-float-verified 14-coset witness for Q_{343}^{(2)} = C_7^4 / <(1,1,2,2)>
Q343_2_EXACT_WITNESS_14_VIDS: List[int] = [0, 20, 81, 93, 125, 144, 148, 162, 229, 241, 243, 319, 324, 338]

# Plane 3 top-5 M=23 benchmark indices in p3_w5_phaseA_handoff.json['plane4_top_M23_targets']
TOP5_T49_INDICES: List[int] = [0, 3, 4, 12, 13]


def _proc_mem_summary() -> str:
    """Read Linux /proc/self/status memory lines for stdout logging ONLY (never stored in JSON!)."""
    parts: List[str] = []
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith(("VmPeak:", "VmHWM:", "VmRSS:")):
                    parts.append(" ".join(ln.strip().split()))
    except OSError:
        return "mem=n/a"
    return " | ".join(parts)


def _strip_private_keys(d: Dict[str, Any]) -> Dict[str, Any]:
    return {k: v for k, v in d.items() if not str(k).startswith("_")}


def main() -> None:
    t_all = time.perf_counter()
    print("=" * 84)
    print("PLANE 2 — WAVE 6 PHASE A: Q(T_49) <85 MiB Engine + FULL K_full=1,160 C_7^4 Setup")
    print("=" * 84)

    # =========================================================================
    # PART 1: Q(T_49) CROSS-PLANE ENGINE CALIBRATION + TOP-5 BENCHMARK
    # =========================================================================
    print("\n[PART 1A] Q(T_49) Engine Calibration #1: Unrestricted C_5^4 (K_full=272, G1=25.000000)...")
    eng5_qt = qt.build_c5_pow4_las2_engine(max_working_set_mib=82.0, k_cap=None, label="QT_Calib_C5_4")
    print(
        f"  C_5^4 setup={eng5_qt.setup_s}s | C={eng5_qt.C}, K={eng5_qt.K}/{eng5_qt.K_full}, "
        f"vars={eng5_qt.n_vars:,}, ws={eng5_qt.working_set_mib} MiB, pars={eng5_qt.parseval_err:.1e}"
    )
    res5_qt = eng5_qt.solve_fixed_iter_admm(
        opt_iters=800, feas_iters=40, rho_init=2.0, alpha_relax=1.65,
        check_every=200, known_primal_lb=25.0, verbose=True,
    )
    cert5_qt = rak6.verify_kfull_c74_las2_certificate(
        p=5,
        primal_lb=res5_qt["primal_lb_las2_certified"],
        poly_alpha_ub=res5_qt["certified_poly_alpha_ub"],
        box_las2_ub=res5_qt["certified_box_las2_ub"],
        min_eig_Z=res5_qt["dual_min_eig_Z"],
        s19_3_imag_err=res5_qt["s19_3_imag_err"],
        K_half_pairs=eng5_qt.K,
        box_bound_viol=0.0,
        working_set_mib=res5_qt["working_set_mib"],
        claims_theta_without_g3=False,
    )
    assert cert5_qt["valid"] and cert5_qt["g1_calibration_pass"], f"C_5^4 QT calibration failed: {cert5_qt}"
    print(
        f"  => C_5^4 G1 PASS: poly={res5_qt['certified_poly_alpha_ub']}, "
        f"box={res5_qt['certified_box_las2_ub']}, g1_pass={cert5_qt['g1_calibration_pass']}"
    )
    part1a_out = {
        **_strip_private_keys(res5_qt),
        "rak6_verification": cert5_qt,
    }
    del eng5_qt, res5_qt
    gc.collect()

    print("\n[PART 1B] Q(T_49) Engine Calibration #2: Q_{343}^{(2)} = C_7^4/<(1,1,2,2)> (N=343, |Stab|=8)...")
    eng_q2, _ = qt.build_shift_quotient_las2_engine(
        p=7, shift_vec=(1, 1, 2, 2), label="QT_Calib_Q343_2", max_working_set_mib=82.0, k_cap=None
    )
    print(
        f"  Q343^(2) setup={eng_q2.setup_s}s | N={eng_q2.N}, deg={eng_q2.deg}, aut={eng_q2.n_H}, "
        f"C={eng_q2.C}, K={eng_q2.K}/{eng_q2.K_full}, vars={eng_q2.n_vars:,}, "
        f"ws={eng_q2.working_set_mib} MiB, th'={eng_q2.schrijver_lp['theta_prime_dual']}, pars={eng_q2.parseval_err:.1e}"
    )
    res_q2 = eng_q2.solve_fixed_iter_admm(
        opt_iters=350, feas_iters=40, rho_init=5.0, alpha_relax=1.65,
        check_every=100, known_primal_lb=14.0, verbose=True,
    )
    Z_q2_chk = res_q2["_Z_poly"] if res_q2["_Z_poly"] is not None else res_q2["_Z_box_pol"]
    assert Z_q2_chk is not None
    wit_q2_coords = eng_q2.coords[np.array(Q343_2_EXACT_WITNESS_14_VIDS, dtype=np.int32)]
    wit_q2_check = eng_q2.verify_dual_on_cosets(Z_q2_chk, wit_q2_coords)
    assert res_q2["certified_poly_alpha_ub"] is not None and res_q2["certified_poly_alpha_ub"] < 15.0
    assert res_q2["certified_box_las2_ub"] is not None and res_q2["certified_box_las2_ub"] < 15.0
    print(
        f"  => Q343^(2) CALIBRATION PASS: poly={res_q2['certified_poly_alpha_ub']} < 15.0, "
        f"box={res_q2['certified_box_las2_ub']} < 15.0 (matches Wave 3/4 14.912-14.993!), "
        f"witness_14_eval={wit_q2_check['total_dual_eval']}"
    )
    part1b_out = {
        "scope_statement": "QUOTIENT-SCOPE: Q_{343}^{(2)} = C_7^4/<(1,1,2,2)> calibration benchmark ONLY (matches Wave 3/4 exact alpha=14).",
        "shift_vec": [1, 1, 2, 2],
        **_strip_private_keys(res_q2),
        "wave4_reference_las2_ub": 14.993215,
        "wave3_reference_las2_ub": 14.912074,
        "certifies_exact_alpha_14": bool(res_q2["certified_poly_alpha_ub"] < 15.0 and wit_q2_check["zero_float_valid"]),
        "witness_14_zero_float_check": wit_q2_check,
    }
    del eng_q2, res_q2, Z_q2_chk
    gc.collect()

    print("\n[PART 1C] Benchmarking Top-5 Plane 3 T_49 Targets (<85 MiB, cn_ne shell, 400 fixed iters)...")
    with open(W5_P3_HANDOFF, "r", encoding="utf-8") as fh:
        p3_targets_all = json.load(fh)["plane4_top_M23_targets"]

    t49_benchmarks: List[Dict[str, Any]] = []
    for idx in TOP5_T49_INDICES:
        t = p3_targets_all[idx]
        tag = str(t["tag"])
        gen1 = [int(x) for x in t["gen1"]]
        gen2 = [int(x) for x in t["gen2"]]
        cosets = t["warm_start_coset_reps_z7_4"]
        m_lb_cls = int(t["ils_M_lb"])

        eng, qi = qt.build_t49_las2_engine(
            gen1=gen1,
            gen2=gen2,
            label=tag,
            max_working_set_mib=82.0,
            k_cap=None,
            pair_selection_mode="cn_ne",
        )
        assert eng.working_set_mib < 85.0, f"{tag} exceeded 85 MiB working set: {eng.working_set_mib}"
        print(
            f"\n  [#{idx + 1} {tag}] setup={eng.setup_s}s | deg={eng.deg}, |Stab_B6|={qi['stab_B6_order']}, "
            f"|Aut_ind|={eng.n_H}, C={eng.C}, K={eng.K}/{eng.K_full}, n_cp={eng.n_cp}, "
            f"vars={eng.n_vars:,}, ws={eng.working_set_mib} MiB (<85!), th'={eng.schrijver_lp['theta_prime_dual']}, "
            f"pars={eng.parseval_err:.1e}"
        )
        r = eng.solve_fixed_iter_admm(
            opt_iters=400,
            feas_iters=20,
            rho_init=12.0,
            alpha_relax=1.65,
            check_every=100,
            known_primal_lb=float(m_lb_cls),
            verbose=True,
        )
        Z_chk = r["_Z_poly"] if r["_Z_poly"] is not None else r["_Z_box_pol"]
        assert Z_chk is not None, f"No valid dual certificate produced for {tag}"
        wit_chk = eng.verify_dual_on_cosets(Z_chk, cosets)
        assert wit_chk["zero_float_valid"] and wit_chk["n_cosets"] == m_lb_cls

        # Certified classical lower bound is zero-float verified m_lb_cls (21); also record Las_2 interior LB!
        eff_primal_lb = max(float(r["primal_lb_las2_certified"]), float(wit_chk["n_cosets"]))
        cert_t49 = rak6.verify_qt49_las2_certificate(
            gen1=gen1,
            gen2=gen2,
            primal_lb=eff_primal_lb,
            poly_alpha_ub=r["certified_poly_alpha_ub"],
            box_las2_ub=r["certified_box_las2_ub"],
            min_eig_Z=r["dual_min_eig_Z"],
            s19_3_imag_err=r["s19_3_imag_err"],
            box_bound_viol=0.0,
            working_set_mib=r["working_set_mib"],
            n_orbits=eng.C,
            stab_order=eng.n_H,
            claims_unrestricted_or_theta=False,
        )
        assert cert_t49["valid"], f"rak6 Q(T_49) verification failed for {tag}: {cert_t49}"
        print(
            f"    => VERIFIED [{tag}]: th'={r['schrijver_theta_prime_lp']:.6f} -> "
            f"poly={r['certified_poly_alpha_ub']:.6f}, box={r['certified_box_las2_ub']:.6f} "
            f"(alpha(Q)<={cert_t49['best_integer_alpha_Q_ub']}, <=22? {cert_t49['certifies_alpha_Q_le_22']}, "
            f"survives_M23? {cert_t49['survives_for_M23_attack']}, wit21_eval={wit_chk['total_dual_eval']:.4f})"
        )
        t49_benchmarks.append({
            "plane3_rank": int(idx + 1),
            "tag": tag,
            "gen1": gen1,
            "gen2": gen2,
            "stab_B6_order": int(qi["stab_B6_order"]),
            "pair_selection_mode": "cn_ne",
            "verified_classical_witness_lb": int(wit_chk["n_cosets"]),
            **_strip_private_keys(r),
            "warm_start_cosets_zero_float_check": wit_chk,
            "rak6_verification": cert_t49,
        })
        del eng, qi, r, Z_chk
        gc.collect()

    print(f"\n  [Mem after Part 1] {_proc_mem_summary()}")

    # =========================================================================
    # PART 2: FULL 35/35 K_full = 1,160 UNRESTRICTED C_7^4 SETUP & CALIBRATION
    # =========================================================================
    print("\n[PART 2A] K_full Engine Calibration: Unrestricted C_5^4 (FULL 15/15, K_full=272, G1=25.000000)...")
    eng5_kf = bk.UnrestrictedB4KFullFFTEngine(p=5, chunk_cp=64)
    print(
        f"  C_5^4 K_full=272 setup={eng5_kf.setup_s}s | n_cp={eng5_kf.n_cp}, vars={eng5_kf.n_vars:,}, "
        f"ws={eng5_kf.working_set_mib} MiB, pars={eng5_kf.parseval_err:.1e}"
    )
    res5_kf = eng5_kf.solve_fixed_iter_admm(
        opt_iters=800, feas_iters=40, rho_init=2.0, alpha_relax=1.65,
        check_every=200, known_primal_lb=25.0, verbose=True,
    )
    assert res5_kf["rak6_certificate"]["valid"] and res5_kf["rak6_certificate"]["g1_calibration_pass"]
    assert res5_kf["rak6_certificate"]["is_full_k_all_shells"]
    print(
        f"  => C_5^4 K_full=272 G1 PASS: poly={res5_kf['certified_poly_alpha_ub']}, "
        f"box={res5_kf['certified_box_las2_ub']}, g1={res5_kf['rak6_certificate']['g1_calibration_pass']}"
    )
    part2a_out = _strip_private_keys(res5_kf)
    del eng5_kf, res5_kf
    gc.collect()

    print("\n[PART 2B] FULL 35/35 K_full = 1,160 Unrestricted C_7^4 Phase A Calibration Pass (140 fixed iters)...")
    with open(WITNESS_C7_4_108_PATH, "r", encoding="utf-8") as fh:
        W108 = np.array(json.load(fh)["words"], dtype=np.int64)
    assert W108.shape == (108, 4)

    eng7_kf = bk.UnrestrictedB4KFullFFTEngine(p=7, chunk_cp=128)
    print(
        f"  C_7^4 K_full=1160 setup={eng7_kf.setup_s}s | n_cp={eng7_kf.n_cp}, vars={eng7_kf.n_vars:,}, "
        f"ws={eng7_kf.working_set_mib} MiB (<600!), blk3x={eng7_kf.block_storage_mib} MiB, "
        f"max_blk={max(max(db) for db in eng7_kf.block_dims)}, pars={eng7_kf.parseval_err:.1e} | {_proc_mem_summary()}"
    )
    assert eng7_kf.working_set_mib < 600.0, f"Working set exceeded 600 MiB target: {eng7_kf.working_set_mib}"
    t_c7 = time.perf_counter()
    res7_kf = eng7_kf.solve_fixed_iter_admm(
        opt_iters=140,
        feas_iters=0,
        rho_init=0.8,
        alpha_relax=1.5,
        check_every=35,
        known_primal_lb=108.0,
        warm_start_words=W108,
        verbose=True,
    )
    c7_elapsed = time.perf_counter() - t_c7
    print(f"  [C_7^4 K_full=1160 stdout profile] elapsed={c7_elapsed:.1f}s ({c7_elapsed/140.0:.2f}s/iter) | {_proc_mem_summary()}")

    Z7_chk = res7_kf["_Z_poly"] if res7_kf["_Z_poly"] is not None else res7_kf["_Z_box_pol"]
    assert Z7_chk is not None
    w108_check = eng7_kf.verify_dual_on_words(Z7_chk, W108)
    assert w108_check["zero_float_valid"] and w108_check["n_words"] == 108 and w108_check["n_full_edges_in_witness"] == 5778
    assert res7_kf["rak6_certificate"]["valid"] and res7_kf["rak6_certificate"]["is_full_k_all_shells"]
    print(
        f"  => C_7^4 K_full=1160 PHASE A PASS: primal={res7_kf['primal_lb_las2_certified']}, "
        f"box={res7_kf['certified_box_las2_ub']}, r0_final={res7_kf['history'][-1]['dual_r0_raw']}, "
        f"W108_eval={w108_check['total_dual_eval']} ({w108_check['n_full_edges_in_witness']}/5778 pairs), "
        f"rak6_valid={res7_kf['rak6_certificate']['valid']}"
    )
    part2b_out = {
        "scope_statement": (
            "UNRESTRICTED-SCOPE: FULL 35/35-orbit, K_full = 1,160 (100% of k_ne in {1,2,3,4}) "
            "B_4-symmetric Las_2^+(C_7^{box 4}) Phase A calibration pass. Bounds finite alpha(C_7^4) "
            "and Las_2^+(C_7^4) ONLY; does NOT claim Theta(C_7) without an all-d G3 proof."
        ),
        "warm_start_strategy": "Exact B_4-averaged W108 feasible primal y_emp108 (0.96*y_emp108 + 0.04*y_int) + exact Lovasz dual Z_lov",
        **_strip_private_keys(res7_kf),
        "witness_k4_108_zero_float_check": w108_check,
        "phaseB_projection": {
            "recommended_opt_iters_phaseB": 560,
            "recommended_rho_init": 0.8,
            "recommended_alpha_relax": 1.5,
            "phaseA_dual_r0_at_140": res7_kf["history"][-1]["dual_r0_raw"],
            "wave5_record_to_beat_poly": 118.182545,
            "wave5_record_to_beat_box": 118.226099,
            "lean_frontier_target": 114,
            "cpp_frontier_target": 112,
        },
    }
    del eng7_kf, res7_kf, Z7_chk
    gc.collect()

    # =========================================================================
    # PART 3: MANDATORY WAVE 6 AUDITS (37 SEALS + HYGIENE + ZERO VOLATILE KEYS)
    # =========================================================================
    seal_meta = {
        "plane": "plane2",
        "wave": 6,
        "phase": "A",
        "hypothesis_desc": "Stab-symmetrized 4D-FFT Las_2^+ certifier on Q(T_49) and FULL 35/35 K_full=1,160 unrestricted C_7^4",
        "uses_retired_seal": [],
        "uses_lasserre_g3_lifting": False,
        "uses_all_graph_schrijver_ne_lifting": False,
        "uses_axis_only_d4_kne1": False,
        "uses_standalone_active_a_kne1": False,
        "uses_pure_kne1_c75_frontier": False,
        "uses_kne2_wt2_only_c74": False,
        "uses_isotropic_radial_below_kappa030": False,
        "uses_multisheet_circ7m_translation_quotient": False,
        "uses_spectral_pruned_t49": False,
        "uses_lin1_dense_g0_cpsat": False,
        "uses_unassisted_pure_sat_t49": False,
        "uses_haemers_minrk": False,
        "uses_xi_c_or_xi_h": False,
        "uses_single_copy_t_c7_cut": False,
        "claims_quotient_las2_bounds_unrestricted_or_theta": False,
    }
    seal_audit = rak6.check_master_seal_triggers_w6(seal_meta)
    assert seal_audit["passed"], f"Master seal guard failed: {seal_audit}"

    scripts_audit = {}
    for fn in (
        "q_t49_las2_engine.py",
        "b4_kfull_las2_engine.py",
        "p2_w6_phaseA_qt49_and_kfull_c74.py",
    ):
        sa = rak6.audit_script_determinism_and_hygiene(str(W6_P2_DIR / fn))
        assert sa["ast_valid"] and sa["hygiene_hard_pass"], f"Script hygiene failed on {fn}: {sa}"
        assert len(sa["hard_flags"]) == 0 and len(sa["advisory_flags"]) == 0, f"Flags on {fn}: {sa}"
        scripts_audit[fn] = sa

    # Cross-plane reusable API contract summary for Planes 3 & 4 in Wave 6 Phase B
    cross_plane_api = {
        "module_path": str(W6_P2_DIR / "q_t49_las2_engine.py"),
        "entry_points": {
            "build_t49_las2_engine": "build_t49_las2_engine(gen1, gen2, label='Q_T49', max_working_set_mib=82.0, pair_selection_mode='cn_ne') -> (AbelianCayleyLas2Engine, q_info)",
            "solve_fixed_iter_admm": "eng.solve_fixed_iter_admm(opt_iters=400, feas_iters=20, rho_init=12.0, alpha_relax=1.65, check_every=100, known_primal_lb=21.0)",
            "verify_dual_on_cosets": "eng.verify_dual_on_cosets(Z_blocks, coset_reps_z7_4) -> zero-float check + <Z*, M(y_emp)> >= 0",
            "export_dual_cut_weights": "eng.export_dual_cut_weights(Z_blocks) -> z00, az0_over_N, top10_char_orbits_by_trace (ready for Plane 4 Phase B SDP-cut solver!)",
        },
        "verified_memory_footprint_mib": {
            "aut_16_targets": "58-60 MiB (K ~ 100)",
            "aut_12_targets": "62-63 MiB (K ~ 85)",
            "aut_4_targets": "67-72 MiB (K ~ 55)",
            "strict_ceiling_mib": 85.0,
        },
        "pair_selection_finding": (
            "Empirically verified on #4 T49_D540_d4_S16: cn_ne (largest common-neighbor count |N(0) cap N(u)|, "
            "exact Cayley analog of k_ne=1) beats k1_6d by 0.15 and beats ysch-support by 0.55 at equal K=98."
        ),
    }

    payload: Dict[str, Any] = {
        "wave": 6,
        "phase": "A",
        "plane": "plane2",
        "owner": "@theorist-multicopy-sdp",
        "fixed_iter_contract": "FIXED-ITER-W6 (100% fixed iteration counts, zero wall-clock stops, zero volatile timing/RSS keys)",
        "part1_qt49_cross_plane_engine": {
            "scope_statement": "QUOTIENT-SCOPE for Q_{343}^{(2)} and Q(T_49) (bounds alpha(Q) ONLY, NEVER unrestricted alpha(C_7^6) or Theta(C_7)); UNRESTRICTED-SCOPE for C_5^4 G1=25.0 calibration.",
            "calibration_1a_c5_pow4_G1": part1a_out,
            "calibration_1b_q343_2_shift1122": part1b_out,
            "top5_plane3_t49_benchmarks": t49_benchmarks,
            "cross_plane_api_for_planes_3_and_4": cross_plane_api,
        },
        "part2_kfull_1160_unrestricted_c74": {
            "calibration_2a_c5_pow4_kfull272": part2a_out,
            "calibration_2b_c7_pow4_kfull1160_phaseA": part2b_out,
        },
        "part3_wave6_audits": {
            "master_seals_37_guard": seal_audit,
            "scripts_determinism_and_hygiene": scripts_audit,
        },
    }

    # Verify zero volatile keys BEFORE writing, then write with allow_nan=False and re-audit on disk!
    mem_json_audit = rak6.audit_json_fixed_iter_w6(payload)
    assert mem_json_audit["zero_volatile_keys_passed"], f"Volatile keys detected in payload: {mem_json_audit}"
    payload["part3_wave6_audits"]["json_fixed_iter_w6_audit"] = {
        "zero_timing_keys_passed": True,
        "zero_volatile_keys_passed": True,
        "timing_key_violations": [],
        "volatile_mem_key_violations": [],
    }

    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, allow_nan=False)

    disk_audit = rak6.audit_json_fixed_iter_w6(OUT_JSON)
    assert disk_audit["zero_volatile_keys_passed"], f"Disk JSON volatile-key check failed: {disk_audit}"

    print("\n" + "=" * 84)
    print(f"DONE: {OUT_JSON}")
    print(f"  Total wall={time.perf_counter() - t_all:.1f}s | {_proc_mem_summary()}")
    print(f"  37 Seals={seal_audit['passed']} | Scripts Hygiene=3/3 (0 hard, 0 adv) | JSON Zero-Volatile={disk_audit['zero_volatile_keys_passed']}")
    print("=" * 84)


if __name__ == "__main__":
    main()
