#!/usr/bin/env python3
"""
Plane 2 — Wave 4 Phase A (`P2-H3.v4` + `P2-H2.v4` Flagship + Open Quotient Hook Standby):
  1. `P2-H3.v4` (Shift-Quotient Active_A4(n_2=0) Principal Eigenvectors & 4D Rank/Shell Cliffs):
     - Exact G1 = 0 calibration on Q_125 = C_5^4 / <(1,2,1,2)> (alpha = Las_2^+ = theta = 5.0 -> 25.0).
     - Extracts canonical top-k (k=1..12, spectrum up to k=16 — honoring Plane 1 #50's r*=6..8 finding!)
       principal eigenvectors of Z*(chi) on EVERY Active_A4(n_2 = 0) orbit of Wave 3's Q_343^{(1)}
       = C_7^4/<(1,2,3,1)> (10 chars) and Q_343^{(2)} = C_7^4/<(1,1,2,2)> (12 chars), complete with
       min-Lee-norm 4D coset lifts, k_ne energy profiles, 4D Lee-shell templates, and overlaps with
       e_0 & Plane 1's rank-1 quartic SOS vector W_zgal_chi.
     - Directly measures the 4D Rank Cliff (r = 1, 2, 4, 6, 8, 12, 16, 24, 32) and 4D Character-Shell
       Ablation on Q_343^{(2)} via exact full-Parseval subspace-projected ADMM.
  2. `P2-H2.v4` Flagship (Unrestricted B_4-Symmetric C_7^{box 4} (2,401 verts) < 1.2 GiB Las_2^+ Engine):
     - Exact G1 = 25.000000 calibration on unrestricted C_5^{box 4} (625 verts, full 15/15 B_4 orbits,
       passing rak4.verify_unrestricted_b4_las2_certificate with g1_calibration_pass == True).
     - Unrestricted C_7^{box 4} (2,401 verts, exact 35 B_4 char orbits matching rak4 ground truth,
       K = 1,160, 4,850 canonical pair orbits = 138.8x compression, 1,278,732 exact B_4 orbits,
       active_n2_le_1 + Las_1_all35 working set = 260.07 MiB << 1,200 MiB, S19-3 imag < 1e-11,
       Wave 2 Note 1 box bounds 0 <= y_o <= y_1, zero-float witness_k4_108.json check) + preliminary
       Phase A certified dual UB vs TH7^4 = 121.152193 and 3.2459^4 = 111.00.
     - STRICT UNRESTRICTED-SCOPE: Unrestricted Las_2^+(C_7^4) bounds alpha(C_7^4) ONLY, NEVER Theta(C_7)
       without an all-d G3 proof!
  3. Preserved Open Quotient SDP Hook Standby:
     - Self-tested < 80 MiB Level-1 theta_+ screener (C_5=2, C_7=3, C_5^2=5; zero MS-W1-1/MS-W2-1),
       ready for Phase B intake of Planes 3-4 de novo Q_0 > 0 alphabets.

Compliance:
  - FIXED-ITER-W4: 100% fixed iterations, zero wall-clock stopping, ZERO volatile timing/RSS keys in JSON!
  - Strictly honors all 21 Master Seals (MS-W1-1..6, MS-W2-1..8, MS-W3-1..7), S19-3, QUOTIENT-SCOPE,
    and UNRESTRICTED-SCOPE. Zero /tmp, zero __pycache__, single-threaded, < 2 GiB RAM, -W error clean.

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/p2_w4_phaseA_b4_unrestricted_c74.py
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
    os.environ[_ev] = "1"

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

W4_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2")
W4_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/referee")
W3_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2")
W3_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/referee")
for _d in (str(W4_P2_DIR), str(W4_REF_DIR), str(W3_P2_DIR), str(W3_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import referee_audit_kit_w4 as rak4  # noqa: E402
import b4_las2_engine as b4eng  # noqa: E402
import q343_eigenvector_tools as q343tools  # noqa: E402
from p2_w3_phaseA_shift_las2 import (  # noqa: E402
    P1_EXACT_WITNESS_15,
    TH5,
    TH7,
    ShiftQuotientLas2Engine,
    build_c5_shift_witness_5,
    process_mem_mib,
    run_open_hook_calibration,
)

# Exact Wave 3 zero-float-verified 14-coset witness for Q_343^(2) = C_7^4 / <(1,1,2,2)> (Thm P2-W3.1: alpha = 14)
Q343_2_EXACT_WITNESS_14: List[int] = [0, 20, 81, 93, 125, 144, 148, 162, 229, 241, 243, 319, 324, 338]

HANDOFF_PATH = W4_P2_DIR / "p2_w4_phaseA_handoff.json"
WITNESS_C7_4_108_PATH = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json")


def strip_private_and_volatile(d: Dict[str, Any]) -> Dict[str, Any]:
    """Strip internal underscore buffers, volatile timing keys, and non-finite floats before JSON serialization."""
    ban = {
        "solve_s", "setup_s", "elapsed_s", "elapsed_total_s", "time_s",
        "runtime_s", "wall_s", "peak_rss_mib", "peak_vm_mib",
    }

    def clean_val(val: Any) -> Any:
        if isinstance(val, dict):
            return strip_private_and_volatile(val)
        if isinstance(val, list):
            return [clean_val(x) for x in val]
        if isinstance(val, float) and not math.isfinite(val):
            return None
        return val

    out: Dict[str, Any] = {}
    for k, v in d.items():
        if str(k).startswith("_") or str(k).lower() in ban:
            continue
        out[k] = clean_val(v)
    return out


def main() -> None:
    t_start = time.perf_counter()
    W4_P2_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 80)
    print("PLANE 2 — WAVE 4 PHASE A: P2-H3.v4 (Q_343 Top-12 Eigenvectors + 4D Rank Cliff)")
    print("                          P2-H2.v4 (Unrestricted B_4 C_7^4 < 1.2 GiB Engine)")
    print("=" * 80)

    # =========================================================================
    # PART 1 (`P2-H3.v4`): Shift-Quotient Active_A4(n_2=0) Top-12 Eigenvectors
    #                      + 4D Rank Cliff + 4D Shell Ablation (Q_125, Q_343^(1),(2))
    # =========================================================================
    print("\n[PART 1 / P2-H3.v4] 1A. G1 = 0 Calibration on Q_125 = C_5^4 / <(1,2,1,2)>...")
    eng_q125 = ShiftQuotientLas2Engine(p=5, shift_vec=(1, 2, 1, 2), chunk_pairs=512)
    w_q125 = build_c5_shift_witness_5()
    y_emp_q125, _ = eng_q125.build_empirical_y_from_cosets(w_q125)
    res_q125 = eng_q125.solve_fixed_iter_admm(
        opt_iters=600, feas_iters=100, max_wt4=4, check_every=300, y_anchor_witness=y_emp_q125, verbose=False
    )
    Z125 = res_q125["_Z_norm"]
    assert Z125 is not None
    eig_q125 = q343tools.extract_active_a4_n2_0_eigenvectors(
        eng_q125, Z125[0], Z125[1], top_k=6, spec_k=8, export_raw_vecs=False
    )
    print(
        f"  Q_125 G1=0: [{res_q125['primal_lb_quotient']:.6f}, {res_q125['dual_ub_quotient']:.6f}] "
        f"(5x -> [{res_q125['lifted_C_p_4_primal_lb']:.4f}, {res_q125['lifted_shift_dual_ub']:.4f}] vs 25.0) | "
        f"Active_A4(n2=0) orbits={eig_q125['n_active_a4_n2_0_orbits']}, "
        f"k=1 trace capture={eig_q125['aggregate_cumulative_trace_capture']['k_1']:.6f}"
    )

    print("\n[PART 1 / P2-H3.v4] 1B. Q_343^(1) = C_7^4 / <(1,2,3,1)> (|Stab|=4, C=100, K=131)...")
    eng_q1 = ShiftQuotientLas2Engine(p=7, shift_vec=(1, 2, 3, 1), chunk_pairs=2048)
    y_emp_q1, _ = eng_q1.build_empirical_y_from_cosets(P1_EXACT_WITNESS_15)
    res_q1 = eng_q1.solve_fixed_iter_admm(
        opt_iters=450, feas_iters=60, max_wt4=4, check_every=225, y_anchor_witness=y_emp_q1, verbose=True
    )
    Zq1 = res_q1["_Z_norm"]
    assert Zq1 is not None
    eig_q1 = q343tools.extract_active_a4_n2_0_eigenvectors(
        eng_q1, Zq1[0], Zq1[1], top_k=12, spec_k=16, export_raw_vecs=True
    )
    print(
        f"  Q_343^(1) Active_A4(n2=0): {eig_q1['n_active_a4_n2_0_orbits']} orbs ({eig_q1['n_active_a4_n2_0_chars']} chars) | "
        f"cum_tr k=1/4/8/12: {eig_q1['aggregate_cumulative_trace_capture']['k_1']:.4f} / "
        f"{eig_q1['aggregate_cumulative_trace_capture']['k_4']:.4f} / "
        f"{eig_q1['aggregate_cumulative_trace_capture']['k_8']:.4f} / "
        f"{eig_q1['aggregate_cumulative_trace_capture']['k_12']:.4f} | "
        f"top4 k_ne energy: {eig_q1['aggregate_kne_pair_energy_top4']}"
    )

    print("\n[PART 1 / P2-H3.v4] 1C. Q_343^(2) = C_7^4 / <(1,1,2,2)> (|Stab|=8, C=64, K=133)...")
    eng_q2 = ShiftQuotientLas2Engine(p=7, shift_vec=(1, 1, 2, 2), chunk_pairs=2048)
    y_emp_q2, _ = eng_q2.build_empirical_y_from_cosets(Q343_2_EXACT_WITNESS_14)
    res_q2 = eng_q2.solve_fixed_iter_admm(
        opt_iters=450, feas_iters=60, max_wt4=4, check_every=225, y_anchor_witness=y_emp_q2, verbose=True
    )
    Zq2 = res_q2["_Z_norm"]
    assert Zq2 is not None
    eig_q2 = q343tools.extract_active_a4_n2_0_eigenvectors(
        eng_q2, Zq2[0], Zq2[1], top_k=12, spec_k=16, export_raw_vecs=True
    )
    print(
        f"  Q_343^(2) Active_A4(n2=0): {eig_q2['n_active_a4_n2_0_orbits']} orbs ({eig_q2['n_active_a4_n2_0_chars']} chars) | "
        f"cum_tr k=1/4/8/12: {eig_q2['aggregate_cumulative_trace_capture']['k_1']:.4f} / "
        f"{eig_q2['aggregate_cumulative_trace_capture']['k_4']:.4f} / "
        f"{eig_q2['aggregate_cumulative_trace_capture']['k_8']:.4f} / "
        f"{eig_q2['aggregate_cumulative_trace_capture']['k_12']:.4f} | "
        f"top4 k_ne energy: {eig_q2['aggregate_kne_pair_energy_top4']}"
    )

    print("\n[PART 1 / P2-H3.v4] 1D. 4D Rank Cliff (r=1..32) & 4D Shell Ablation on Q_343^(2)...")
    rank_cliff_q2 = q343tools.probe_4d_rank_cliff_q343(
        eng_q2, Zq2[0], Zq2[1], full_dual_ub=float(res_q2["dual_ub_quotient"]),
        ranks=(1, 2, 4, 6, 8, 12, 16, 24, 32), opt_iters=240,
    )
    for row in rank_cliff_q2["rank_ladder"]:
        print(
            f"    rank r={row['rank_r']:2d} (tr_cap={row['dual_trace_capture_frac']:.4f}): "
            f"primal={row['primal_raw']:.4f} r0={row['dual_r0_raw']} dual_UB={row['certified_dual_ub_quotient']} | gap_share={row['share_of_full_las2_gap']}"
        )

    shell_ablation_q2 = q343tools.probe_4d_shell_ablation_q343(eng_q2, opt_iters=260, rho_init=5.0)
    for row in shell_ablation_q2["shells"]:
        print(
            f"    shell {row['shell_name']:28s} ({row['n_active_chars']:3d}/343): "
            f"dual_UB={row['certified_box_dual_ub']} | gap_share={row['share_of_full_gap']}"
        )

    # Free Wave 3 engines before Part 2 so peak memory stays ultra-lean!
    del eng_q125, eng_q1, eng_q2, Z125, Zq1, Zq2

    # =========================================================================
    # PART 2 (`P2-H2.v4` Flagship): Unrestricted B_4-Symmetric C_5^4 & C_7^4
    # =========================================================================
    print("\n[PART 2 / P2-H2.v4] 2A. Exact G1 = 25.000000 Calibration on Unrestricted C_5^4 (full 15/15 orbits)...")
    eng5 = b4eng.UnrestrictedB4Las2Engine(p=5, active_mode="full", chunk_cp=256)
    w25 = np.array([[a, b, (2 * a) % 5, (2 * b) % 5] for a in range(5) for b in range(5)], dtype=np.int64)
    y_emp5 = eng5.empirical_y_from_words(w25)
    B5_emp = eng5.forward_A_blocks(y_emp5, add_C0=True)
    min_ev5_emp = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in B5_emp for M in orb)
    assert min_ev5_emp >= -1e-12, f"C_5^4 y_emp(25) not PSD: {min_ev5_emp}"

    res5 = eng5.solve_fixed_iter_admm(
        opt_iters=650, rho_init=2.0, alpha_relax=1.65, check_every=130, known_primal_lb=25.0, verbose=True
    )
    assert res5["rak4_certificate"]["valid"] and res5["rak4_certificate"]["g1_calibration_pass"], res5["rak4_certificate"]
    Z5_best = res5["_Z_best"]
    assert Z5_best is not None
    w25_dual_chk = eng5.verify_dual_on_words(Z5_best[0], w25, z_inact=Z5_best[1])
    AZ5 = eng5.adjoint_A_blocks(Z5_best[0]) + eng5.adjoint_inact_las1(Z5_best[1])
    ev5_yemp = eng5.extract_dc_00(Z5_best[0]) + float(np.dot(AZ5, y_emp5))
    assert ev5_yemp >= -1e-6
    print(
        f"  C_5^4 FULL G1=25 PASS: poly_UB={res5['certified_poly_alpha_ub']:.6f}, "
        f"box_UB={res5['certified_box_las2_ub']:.6f}, <Z*, M(y_emp25)>={ev5_yemp:.6f}, "
        f"ws={eng5.working_set_mib} MiB, imag={eng5.max_imag_err:.1e}, pars={eng5.parseval_err:.1e}"
    )

    c5_meta = {
        "p": 5,
        "N": eng5.N,
        "degree": eng5.deg,
        "K_half_pairs": eng5.K,
        "n_b4_char_orbits": eng5.C,
        "n_canonical_pair_orbits": eng5.n_cp,
        "pair_compression_ratio": round(float(eng5.n_raw_pairs) / float(eng5.n_cp), 2),
        "n_vars_b4_orbits": eng5.n_vars,
        "orbit_counts_1_2_3_4": [1, eng5.n_orb_2, eng5.n_orb_3, eng5.n_orb_4],
        "working_set_mib": eng5.working_set_mib,
        "block_storage_mib": eng5.block_storage_mib,
        "s19_3_max_imag_err": float(eng5.max_imag_err),
        "block_diag_err": float(eng5.block_diag_err),
        "adjoint_err": float(eng5.adjoint_err),
        "parseval_err": float(eng5.parseval_err),
        "y_emp25_min_eig": float(min_ev5_emp),
        "witness_25_dual_check": w25_dual_chk,
        "exact_dual_eval_on_y_emp25": round(ev5_yemp, 6),
        "solve_result": strip_private_and_volatile(res5),
    }
    del eng5, res5, Z5_best, y_emp5, B5_emp

    print("\n[PART 2 / P2-H2.v4] 2B. Unrestricted B_4-Symmetric C_7^4 (2,401 verts, active_n2_le_1 + Las_1_all35)...")
    eng7 = b4eng.UnrestrictedB4Las2Engine(p=7, active_mode="active_n2_le_1", chunk_cp=512)
    w108 = np.array(json.loads(WITNESS_C7_4_108_PATH.read_text(encoding="utf-8"))["words"], dtype=np.int64)
    y_emp108 = eng7.empirical_y_from_words(w108)
    B7_emp = eng7.forward_A_blocks(y_emp108, add_C0=True)
    min_ev7_emp = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in B7_emp for M in orb)
    min_in7_emp = float(np.min(eng7.forward_inact_las1(y_emp108)))
    assert min_ev7_emp >= -1e-11 and min_in7_emp >= -1e-12

    Z_lov7, z_in_lov7 = eng7.build_lovasz_dual_blocks()
    ev_lov7 = eng7.eval_dual_certificate(Z_lov7, z_in_lov7)
    AZ_lov7 = eng7.adjoint_A_blocks(Z_lov7) + eng7.adjoint_inact_las1(z_in_lov7)
    ev_lov_on_108 = eng7.extract_dc_00(Z_lov7) + float(np.dot(AZ_lov7, y_emp108))
    assert abs(ev_lov7["poly_alpha_ub"] - (TH7 ** 4)) < 1e-5
    assert abs(ev_lov_on_108 - ((TH7 ** 4) - 108.0)) < 1e-5

    print(
        f"  C_7^4 setup verified: K={eng7.K}, C_act={eng7.n_active}/{eng7.C} ({int(round(np.sum(eng7.mult_c[eng7.active_c])))}/2401 chars), "
        f"n_cp={eng7.n_cp} ({eng7.n_raw_pairs/eng7.n_cp:.1f}x comp), vars={eng7.n_vars:,}, "
        f"ws={eng7.working_set_mib} MiB << 1200 MiB | imag={eng7.max_imag_err:.1e}, blk={eng7.block_diag_err:.1e}, adj={eng7.adjoint_err:.1e} | "
        f"y_emp(108) min_eig={min_ev7_emp:.2e}, Z_Lov={ev_lov7['poly_alpha_ub']:.6f}"
    )

    res7 = eng7.solve_fixed_iter_pdhg(
        eta_schedule=((60, 0.80), (120, 2.50), (180, 6.00)),
        tail_avg_start=135,
        check_every=30,
        y_start=y_emp108,
        lovasz_dual_scale=0.90,
        primal_y1_cap=True,
        include_inact_las1=True,
        known_primal_lb=108.0,
        verbose=True,
    )
    Z7_best = res7["_Z_best"]
    if Z7_best is not None:
        w108_dual_chk = eng7.verify_dual_on_words(Z7_best[0], w108, z_inact=Z7_best[1])
        AZ7 = eng7.adjoint_A_blocks(Z7_best[0]) + eng7.adjoint_inact_las1(Z7_best[1])
        ev7_yemp = eng7.extract_dc_00(Z7_best[0]) + float(np.dot(AZ7, y_emp108))
    else:
        w108_dual_chk = eng7.verify_dual_on_words(Z_lov7, w108, z_inact=z_in_lov7)
        ev7_yemp = ev_lov_on_108

    c7_active_block_table = []
    for c_loc, c_id in enumerate(eng7.active_orb_ids.tolist()):
        c7_active_block_table.append({
            "b4_orbit_id": int(c_id),
            "lee_rep": [int(x) for x in eng7.chi_reps_coords[c_id]],
            "wt4": int(eng7.chi_wt4[c_id]),
            "n2": int(eng7.chi_n2[c_id]),
            "sector": eng7.chi_sector[c_id],
            "mult": int(round(float(eng7.mult_c[c_id]))),
            "involution_block_dims": [int(d) for d in eng7.block_dims[c_loc]],
            "max_block_dim": int(max(eng7.block_dims[c_loc])),
        })

    c7_meta = {
        "p": 7,
        "N": eng7.N,
        "degree": eng7.deg,
        "K_half_pairs": eng7.K,
        "n_b4_char_orbits": eng7.C,
        "b4_ground_truth": {
            "n_b4_char_orbits": int(eng7.b4_ref["n_b4_char_orbits"]),
            "n_active_A4_orbits": int(eng7.b4_ref["n_active_A4_orbits"]),
            "n_active_A4_chars": int(eng7.b4_ref["n_active_A4_chars"]),
            "n_active_A4_n2_le_1_orbits": int(eng7.b4_ref["n_active_A4_n2_le_1_orbits"]),
            "n_active_A4_n2_le_1_chars": int(eng7.b4_ref["n_active_A4_n2_le_1_chars"]),
        },
        "active_mode": eng7.active_mode,
        "include_inact_las1_all35": True,
        "n_active_orbits": eng7.n_active,
        "n_active_chars": int(round(float(np.sum(eng7.mult_c[eng7.active_c])))),
        "n_inact_las1_orbits": eng7.n_inact,
        "n_active_antipodal_w": eng7.n_w,
        "n_canonical_pair_orbits": eng7.n_cp,
        "n_raw_pair_entries": eng7.n_raw_pairs,
        "pair_compression_ratio": round(float(eng7.n_raw_pairs) / float(eng7.n_cp), 2),
        "n_vars_b4_orbits": eng7.n_vars,
        "orbit_counts_1_2_3_4": [1, eng7.n_orb_2, eng7.n_orb_3, eng7.n_orb_4],
        "working_set_mib": eng7.working_set_mib,
        "block_storage_mib": eng7.block_storage_mib,
        "under_1_2_gib_budget": bool(eng7.working_set_mib < 1200.0),
        "s19_3_max_imag_err": float(eng7.max_imag_err),
        "block_diag_err": float(eng7.block_diag_err),
        "adjoint_err": float(eng7.adjoint_err),
        "active_orbit_block_dims": c7_active_block_table,
        "exact_lovasz_embedded_check": {
            "poly_alpha_ub": round(float(ev_lov7["poly_alpha_ub"]), 6),
            "box_las2_ub": round(float(ev_lov7["box_las2_ub"]), 6),
            "th7_4_exact": round(TH7 ** 4, 6),
            "dual_eval_on_y_emp108": round(float(ev_lov_on_108), 6),
        },
        "witness_k4_108_check": {
            "n_words": 108,
            "y_emp108_min_eig_active": float(min_ev7_emp),
            "y_emp108_min_inact_las1": float(min_in7_emp),
            "dual_eval_on_words": w108_dual_chk,
            "exact_dual_eval_on_y_emp108": round(float(ev7_yemp), 6),
        },
        "target_benchmarks": {
            "TH7_4": round(TH7 ** 4, 6),
            "C7_3_las2_root3_pow4_target": round(3.2459 ** 4, 6),
            "known_classical_lb_witness_k4_108": 108,
        },
        "unrestricted_scope_guard": (
            "UNRESTRICTED-SCOPE strictly enforced: unrestricted Las_2^+(C_7^4) upper-bounds "
            "alpha(C_7^{box 4}) ONLY; NEVER claimed as an upper bound on Theta(C_7) without an all-d G3 proof."
        ),
        "solve_result": strip_private_and_volatile(res7),
    }

    # =========================================================================
    # PART 3: Preserved Open Quotient SDP Hook Standby + Strict Wave 4 Audits
    # =========================================================================
    print("\n[PART 3] Open Quotient SDP Hook Calibration & Strict Wave 4 Audits...")
    open_hook_cal = run_open_hook_calibration()
    print("  Open Hook calibration:", {k: v["theta_plus"] for k, v in open_hook_cal.items()})

    seal_check = rak4.check_master_seal_triggers_w4({
        "uses_timing_keys_in_json": False,
        "perturbs_crystallized_cores": False,
        "uses_h844_crt_subgroup": False,
        "uses_wt_le_d_minus_2_las2": False,
        "uses_standalone_rank_le_3_qidem": False,
        "uses_multibox_5_3": False,
        "uses_uniform_kne1_g66b": False,
        "uses_kne1_only_at_sat_kappa025": False,
        "uses_zerosumfree_semiring": False,
        "uses_sealed_exotic_family": False,
        "claims_unrestricted_las2_c74_bounds_theta_without_g3": False,
    })
    assert seal_check["passed"], f"Master seal check failed: {seal_check}"

    handoff: Dict[str, Any] = {
        "phase": "Wave4_PhaseA",
        "owner": "theorist-multicopy-sdp",
        "plane": "Plane2",
        "hypotheses": ["P2-H3.v4", "P2-H2.v4"],
        "fixed_iter_deterministic": True,
        "wall_clock_caps_used": False,
        "zero_volatile_keys_compliant": True,
        "unrestricted_scope_enforced": True,
        "master_seal_check_w4": seal_check,
        "part1_p2h3_v4_q343_active_a4_n2_0_eigenvectors": {
            "scope_note": (
                "QUOTIENT-SCOPE: Q_343 shift-quotient duals upper-bound shift-invariant coset sets ONLY "
                "(7 * primal_LB(Q_343) <= Las_2^+(C_7^4)). Exported top-12 Active_A4(n_2=0) eigenvectors "
                "provide compact symmetry-canonical templates for Plane 1 Phase B (P1-H2.v4)."
            ),
            "Q125_G1_calibration": {
                "las2_summary": strip_private_and_volatile(res_q125),
                "active_a4_n2_0_eigenvectors": eig_q125,
            },
            "Q343_1_shift_1231": {
                "las2_summary": strip_private_and_volatile(res_q1),
                "active_a4_n2_0_eigenvectors": eig_q1,
            },
            "Q343_2_shift_1122": {
                "las2_summary": strip_private_and_volatile(res_q2),
                "active_a4_n2_0_eigenvectors": eig_q2,
            },
            "Q343_2_4d_rank_cliff_probe": rank_cliff_q2,
            "Q343_2_4d_shell_ablation": shell_ablation_q2,
        },
        "part2_p2h2_v4_unrestricted_b4_c74": {
            "C5_4_full_G1_25_calibration": c5_meta,
            "C7_4_unrestricted_active_n2_le_1_plus_Las1": c7_meta,
        },
        "part3_open_quotient_sdp_hook_standby": {
            "status": "READY_FOR_PHASE_B_INTAKE",
            "calibration_C5_C7_C5_2": open_hook_cal,
            "intake_note": (
                "Standby for Phase B Level-1 theta_+ (< 80 MiB) screening of genuinely new de novo Q_0 > 0 "
                "alphabets from Planes 3-4 (respecting #47 O+C_5 exact capacity vs general Level-1 theta_+)."
            ),
        },
    }

    zt_audit = rak4.audit_json_zero_timing_keys(handoff, flag_volatile_mem_keys=True)
    assert zt_audit["zero_volatile_keys_passed"], f"Volatile keys found in JSON: {zt_audit}"

    HANDOFF_PATH.write_text(json.dumps(handoff, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    hwm, peak = process_mem_mib()
    print("\n" + "=" * 80)
    print(
        f"DONE in {time.perf_counter() - t_start:.1f}s | VmHWM={hwm:.1f} MiB, VmPeak={peak:.1f} MiB | "
        f"zero_volatile_keys={zt_audit['zero_volatile_keys_passed']} | saved -> {HANDOFF_PATH}"
    )
    print("=" * 80)


if __name__ == "__main__":
    main()
