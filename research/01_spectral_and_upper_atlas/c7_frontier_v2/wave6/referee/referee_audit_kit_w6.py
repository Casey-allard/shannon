#!/usr/bin/env python3
"""
referee_audit_kit_w6.py — Wave 6 Cross-Cutting Hard Veto & Live Handoff Audit Kit
for @adversarial-referee (/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/referee/).

Wraps and extends wave5/referee/referee_audit_kit_w5.py (read-only) with ALL 5 Wave 6 gates:
  1. Complete 37-Seal Master Enforcement Registry (MS-W1-1..6 + MS-W2-1..8 + MS-W3-1..7 +
     MS-W4-1..8 + MS-W5-1..8 + FIXED-ITER-W6 + UNRESTRICTED-SCOPE + QUOTIENT-SCOPE +
     C5-POW5-ODD-GUARD), explicitly enforcing MS-W5-8 anti-duplicate exclusions.
  2. FIXED-ITER-W6 Static AST Hygiene + Zero-Volatile-Key (timing + RSS) Strict ALL-Key
     Reproducibility Checker (`0.000e+00`, 0 mismatches across ALL keys).
  3. Exact Dual Verifiers for:
       - Q(T_49) 2,401-vertex Cayley quotient Las_2^+ duals (`< 23.0 -> certified alpha(Q) <= 22`
         vs `>= 23.0 -> surviving M=23 attack target`, strictly under QUOTIENT-SCOPE);
       - FULL K_full = 1,160 unrestricted C_7^{box 4} (and C_5^{box 4} K_full = 272 G1 = 25.0)
         Las_2^+ duals separating `poly_alpha_ub` (integer alpha) vs `box_las2_ub` (relaxed Las_2^+),
         against Wave 5 conic SDP record 118, Lean 114, and C++ 112.
  4. Exact Zero-Float Frontier Verifiers for:
       - d=6 > 1,109 and d=7 > 3,686 (and any d) C_7^{box d} independent sets (plus exact
         max (d-1)-dim width-2 slice non-peeling check);
       - 2D / coupled multi-block delayed-separation gadgets (`w(O) > 0`, optional zero-float
         block-word conflict rebuild, strict richness check beyond H_7 \\ {O} = C_5 + leaf,
         Level-1 Shor/Lasserre theta_+ anti-mirage gate, exact strong-square supermultiplicativity
         when m <= 10, and > 3.258844 headroom check).
  5. Full Multiplicative Mechanism Gate (`audit_new_multiplicative_mechanism_w6`) enforcing
     all 37 Master Seals (esp. MS-W5-8), G1 (C_5 >= sqrt(5)), C_5^5 >= 55.901699 (C5-POW5-ODD-GUARD),
     W32.3 (C_7 box C_7^c = 7), W32.5(a), G3 canonical strong products, and full 24g + 28p.

Strictly read-only outside /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/referee/.
Zero scratch-dir writes, zero __pycache__, single-threaded, < 2 GiB RAM, -W error clean.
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

WAVE5_REFEREE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/referee")
if str(WAVE5_REFEREE_DIR) not in sys.path:
    sys.path.insert(0, str(WAVE5_REFEREE_DIR))

import referee_audit_kit_w5 as rak5  # noqa: E402

# Re-export authoritative constants & Wave 1-5 verifiers
WAVE25_C7_LB: float = rak5.WAVE25_C7_LB
H7_C7_LB: float = rak5.H7_C7_LB
W2_HEADROOM_TARGET: float = rak5.W2_HEADROOM_TARGET  # 3.258844
LEAN_C7C_LB: float = rak5.LEAN_C7C_LB
THETA_C7_EXACT: float = rak5.THETA_C7_EXACT
THETA_C7_COMPL_EXACT: float = rak5.THETA_C7_COMPL_EXACT
THETA_K12_5_COMPL_EXACT: float = rak5.THETA_K12_5_COMPL_EXACT
C7_CRIT_12_5: float = rak5.C7_CRIT_12_5
SQRT5: float = rak5.SQRT5
THETA_C5_POW3: float = 5.0 ** 1.5  # 11.180339887498949
THETA_C5_POW5: float = rak5.THETA_C5_POW5  # 55.90169943749474
SQRT_ALPHA_C7_4: float = rak5.SQRT_ALPHA_C7_4  # 10.392304845413264
ALPHA_C7_FRONTIER: Dict[int, int] = dict(rak5.ALPHA_C7_FRONTIER)

# Updated Wave 6 finite upper-bound frontiers on alpha(C_7^{box d})
ALPHA_C7_UPPER_FRONTIER_W6: Dict[int, Dict[str, int]] = {
    4: {"lean": 114, "cpp_unformalized": 112, "wave5_sdp": 118, "wave4_sdp": 119, "lovasz_floor": 121},
    5: {"lean": 399, "cpp_unformalized": 392, "lovasz_floor": 401},
}

audit_upper_functional_full = rak5.audit_upper_functional_full
build_calibration_codes = rak5.build_calibration_codes
verify_c7_witness_zero_float = rak5.verify_c7_witness_zero_float
verify_continuous_torus_snap_exact = rak5.verify_continuous_torus_snap_exact
verify_weighted_sep_graph_theta_plus = rak5.verify_weighted_sep_graph_theta_plus
verify_circ7m_witness_zero_float = rak5.verify_circ7m_witness_zero_float
crt_decode_to_circ7m = rak5.crt_decode_to_circ7m
circ7m_to_crt = rak5.circ7m_to_crt
pregate_separation_algebra = rak5.pregate_separation_algebra
audit_worker_script = rak5.audit_worker_script
audit_script_determinism_and_hygiene = rak5.audit_script_determinism_and_hygiene
build_shift_quotient_graph = rak5.build_shift_quotient_graph
verify_shift_quotient_witness = rak5.verify_shift_quotient_witness
compare_json_math = rak5.compare_json_math
audit_json_zero_timing_keys = rak5.audit_json_zero_timing_keys
compare_json_exact_strict = rak5.compare_json_exact_strict
exact_b4_char_orbits_zp4 = rak5.exact_b4_char_orbits_zp4
exact_bd_char_orbits_zpd = rak5.exact_bd_char_orbits_zpd
verify_unrestricted_b4_las2_certificate = rak5.verify_unrestricted_b4_las2_certificate
verify_unrestricted_bd_las2_certificate = rak5.verify_unrestricted_bd_las2_certificate
verify_linear_code_schrijver_fft = rak5.verify_linear_code_schrijver_fft
count_exact_q0_c7 = rak5.count_exact_q0_c7
audit_denovo_circ7m_q0_alphabet = rak5.audit_denovo_circ7m_q0_alphabet
build_t49_quotient_cayley_z7_4 = rak5.build_t49_quotient_cayley_z7_4
verify_t49_cayley_theta_prime_dual_fft = rak5.verify_t49_cayley_theta_prime_dual_fft
verify_t49_lifted_c7_6_witness = rak5.verify_t49_lifted_c7_6_witness
audit_g3_strong_product_values = rak5.audit_g3_strong_product_values


# =============================================================================
# Section 1: Complete Wave 6 37-Seal Enforcement Registry (MS-W1..W5)
# =============================================================================

MASTER_SEALS_W6: Dict[str, str] = {
    **rak5.MASTER_SEALS_W5,
    "MS-W5-1": (
        "All-Graph Schrijver Non-Edge Leakage (Thm P1-W5.1: c_0 >= theta'(G)/(1 + eps*(theta'(G)-1))), "
        "Partial-NE Waterbed Law (Thm P1-W5.2), AND Degree-2 Las_2^+ G3 Closure (Thm P4-W5.2/W5.3: "
        "C_5^3 = 10.6176 < 5^(3/2), NE_1 <= 0 collapses pure k_ne=1 100% to theta across 8/8 graphs, "
        "C_7^4/(C_7^2)^2 G3 ratio in [1.1475, 1.1685]). Permanently retires finite-level Lasserre-to-G3 Theta(C_7) lifting."
    ),
    "MS-W5-2": (
        "F_Lov Mixed-Z_Gal Dimension Law (Thm P1-W5.3: dim F_Lov = d(d-1)(d+4)/6 = #mixed Z_Gal) + "
        "d >= 4 Axis-Only Cliff (0.0% break) & Standalone Active_A-Only Pure k_ne=1 Collapse to theta_7^d "
        "(121.1520 on C_7^4 without Z_Gal; 61.42% optimal dual trace lives in Z_Gal)."
    ),
    "MS-W5-3": (
        "Pure k_ne=1 Exponential Shell-Dilution Collapse: d=2 (-8.60%) -> d=3 (-5.50%) -> d=4 (-2.40%, "
        "primal_lb=116.1438 > 114 > 112) -> d=5 (-0.03%, 401.8161 vs 401.9427), AND C_5^5 odd-power "
        "rebound (55.7817 <= Las_2^{+,kne1}(C_5^5) <= 55.9067 > 55 >= alpha(C_5^5))."
    ),
    "MS-W5-4": (
        "C_7^4 Pair-Shell Barrier: (k_ne=2, wt=2) achieves 0.0% lift; k_ne <= 2 (K=648) tightens C_7^4 to "
        "poly_alpha_ub = 118.182545 / box_las2_ub = 118.226099 (alpha <= 118, new conic SDP record) while "
        "plateauing around ~117.08 > 114. Only FULL K_full = 1,160 (k_ne in {1..4}) can test < 114 / < 112."
    ),
    "MS-W5-5": (
        "Linear-Code Lee-1 Moment Obstruction & Isotropic Radial Lock (Thm P1-W5.4/W5.5): beta=c_0 variance "
        "kappa_var = 0.246634 (0/4 below kappa_c), isotropic Lee-1 tail stays positive below kappa=0.30; "
        "ONLY coordinate-anisotropic edge-only PairQuad breaks Radial Lock on non-saturated codes."
    ),
    "MS-W5-6": (
        "Multi-Sheet circ7m(m)^d Translation-Quotient Collapse (Thm P3-W5.1: alpha(Q_m(T,S)) == alpha(Q(T)) "
        "for EVERY odd m >= 3 and shift set S) & Spectral T_49 Pruning (d_H=2 & d_H=3 theta' < 23 -> 7/56 "
        "certified <= 22 without SAT)."
    ),
    "MS-W5-7": (
        "Coupled T_49 M=22 Plateau (10/12 hit M=22 [1,078]; 1.51M lin=0 conflicts; 49/96 deep cavities UNSAT), "
        "Mandatory B_6-Dedup, lin=1 Dense-Clique Ban on 2,337-clique G_0 CP-SAT, and Unassisted Pure-SAT "
        "Retirement (Phase B T_49 requires 4D-FFT Las_2^+ certs or SDP-cut CP-SAT)."
    ),
    "MS-W5-8": (
        "Wave 6 Multiplicative-Invariant Anti-Duplicate Guard: STRICTLY excludes already-sealed Haemers "
        "minrk_F (minrk_F(C_7) >= 4 > 3.3177), xi_C, xi_H (MS-W1-6 / P4-H2.v3), and single-copy T_{C_7} "
        "Euclidean cuts (Cycle 38). Only genuinely non-sealed mechanisms passing G1, C_5^5 >= 55.901699, "
        "W32.3, and 24g + 28p may enter."
    ),
    "FIXED-ITER-W6": (
        "Zero wall-clock stopping AND zero volatile timing/RSS keys inside deterministic Wave 6 JSONs "
        "(strict 0.000e+00 ALL-key reproducibility via rak6; log timing/RSS only to stdout/report.md)."
    ),
}

_SEALED_W6_KEYWORDS = (
    "minrk",
    "haemers",
    "xi_c",
    "xi_h",
    "single_copy_tc7",
    "t_c7_cut",
    "o_n_scalar",
    "sep_k",
    "dps_inf",
    "ccnr",
    "delta_g_probe",
    "lasserre_g3",
    "multisheet_circ7m",
    "circ7m_translation",
)


def check_master_seal_triggers_w6(metadata: Dict[str, Any]) -> Dict[str, Any]:
    """Screen a Wave 6 hypothesis/handoff metadata dict against all 37 Master Seals & Wave 6 guards."""
    base = rak5.check_master_seal_triggers_w5(metadata)
    violations: List[str] = list(base["violations"])

    for s in metadata.get("uses_retired_seal", []):
        ss = str(s)
        if ss.startswith("MS-W5-") and f"AUTO-VETO: relies on retired Master Seal {ss}" not in " | ".join(violations):
            violations.append(f"AUTO-VETO: relies on retired Master Seal {ss} ({MASTER_SEALS_W6.get(ss, '')[:80]})")

    if metadata.get("uses_lasserre_g3_lifting", False) or metadata.get("uses_all_graph_schrijver_ne_lifting", False):
        violations.append("AUTO-VETO (MS-W5-1): finite-level Lasserre-to-G3 Theta(C_7) lifting is permanently retired")
    if metadata.get("uses_axis_only_d4_kne1", False) or metadata.get("uses_standalone_active_a_kne1", False):
        violations.append("AUTO-VETO (MS-W5-2): d >= 4 axis-only and standalone Active_A-only pure k_ne=1 collapse to theta_7^d")
    if metadata.get("uses_pure_kne1_c75_frontier", False):
        violations.append("AUTO-VETO (MS-W5-3): pure k_ne=1 on C_7^5 collapses to -0.03% (401.82 vs 401.94)")
    if metadata.get("uses_kne2_wt2_only_c74", False):
        violations.append("AUTO-VETO (MS-W5-4): (k_ne=2, wt=2) achieves 0% lift on C_7^4; full K_full=1,160 required")
    if metadata.get("uses_isotropic_radial_below_kappa030", False):
        violations.append("AUTO-VETO (MS-W5-5): isotropic radial Lee-1 bounds lock below kappa=0.30")
    if metadata.get("uses_multisheet_circ7m_translation_quotient", False) or metadata.get("uses_spectral_pruned_t49", False):
        violations.append("AUTO-VETO (MS-W5-6): multi-sheet circ7m(m)^d translation quotients collapse (Thm P3-W5.1) & d_H=2/3 pruned T_49 sealed")
    if metadata.get("uses_lin1_dense_g0_cpsat", False) or metadata.get("uses_unassisted_pure_sat_t49", False):
        violations.append("AUTO-VETO (MS-W5-7): lin=1 on dense 2,337-clique G_0 CP-SAT and unassisted pure-SAT T_49 are sealed")
    if (
        metadata.get("uses_haemers_minrk", False)
        or metadata.get("uses_xi_c_or_xi_h", False)
        or metadata.get("uses_single_copy_t_c7_cut", False)
    ):
        violations.append("AUTO-VETO (MS-W5-8): Haemers minrk_F, xi_C/xi_H, and single-copy T_{C_7} cuts are strictly excluded")
    if metadata.get("claims_quotient_las2_bounds_unrestricted_or_theta", False):
        violations.append("AUTO-VETO (QUOTIENT-SCOPE): Q(T_49) Las_2^+ bounds alpha(Q(T_49)) ONLY, NEVER unrestricted alpha(C_7^6) or Theta(C_7)")

    for key in ("mechanism_name", "exotic_family_name", "hypothesis_desc"):
        val_l = str(metadata.get(key, "")).lower()
        if not val_l:
            continue
        for kw in _SEALED_W6_KEYWORDS:
            if kw in val_l:
                msg = f"AUTO-VETO (MS-W5-8 / 37-Seal Guard): {key}={val_l!r} matches sealed keyword {kw!r}"
                if msg not in violations:
                    violations.append(msg)

    return {"passed": len(violations) == 0, "violations": violations}


def audit_json_fixed_iter_w6(json_or_path: Union[str, Path, Dict[str, Any], List[Any]]) -> Dict[str, Any]:
    """Wave 6 FIXED-ITER-W6 strict zero-volatile-key checker (timing + RSS keys)."""
    return audit_json_zero_timing_keys(json_or_path, flag_volatile_mem_keys=True)


# =============================================================================
# Section 2: Q(T_49) Las_2^+ & FULL K_full = 1,160 Unrestricted C_7^4 Verifiers
# =============================================================================

def verify_qt49_las2_certificate(
    gen1: Sequence[int],
    gen2: Sequence[int],
    primal_lb: float,
    poly_alpha_ub: Optional[float],
    box_las2_ub: Optional[float],
    min_eig_Z: float,
    s19_3_imag_err: float,
    box_bound_viol: float = 0.0,
    working_set_mib: Optional[float] = None,
    n_orbits: Optional[int] = None,
    stab_order: Optional[int] = None,
    claims_unrestricted_or_theta: bool = False,
) -> Dict[str, Any]:
    """
    Zero-trust structural & dual verifier for a Stab_{B_6}-symmetrized 4D-FFT Las_2^+
    certificate on a 2,401-vertex Cayley quotient Q(T_49) = C_7^{box 6} / <gen1, gen2>.
    Enforces:
      - Rebuilds exact Q(T_49) via build_t49_quotient_cayley_z7_4 (verifies |T_49|=49,
        min_linf_lee >= 2 [MS-W4-4], exact quotient degree & exact 4D FFT Hoffman bound).
      - Strict QUOTIENT-SCOPE: bounds alpha(Q(T_49)) ONLY (NEVER unrestricted alpha(C_7^6) or Theta).
      - Explicit separation of `poly_alpha_ub` (integer alpha(Q)) vs `box_las2_ub` (relaxed Las_2^+).
      - Dual PSD (min_eig_Z >= -1e-11), S19-3 reality (<= 1e-10), box violation (<= 1e-12),
        and working set RAM budget (< 256 MiB hard; advisory note if > 85 MiB).
      - Decisive classification:
          * `< 23.0 - 1e-6` -> `certifies_alpha_Q_le_22 = True` (kills M=23 [1,127] on this lattice!)
          * `>= 23.0 - 1e-6` -> `survives_for_M23_attack = True` (priority target for Plane 4 SDP-cut!)
    """
    q = build_t49_quotient_cayley_z7_4(gen1, gen2)
    if not q["valid"]:
        return {
            "valid": False,
            "error": q.get("error", "Invalid T_49 subgroup"),
            "ms_w4_4_self_colliding": bool(q.get("ms_w4_4_self_colliding", False)),
        }

    issues: List[str] = []
    notes: List[str] = []

    if claims_unrestricted_or_theta:
        issues.append(
            "QUOTIENT-SCOPE VIOLATION: Las_2^+(Q(T_49)) bounds alpha(Q(T_49)) ONLY, "
            "NEVER unrestricted alpha(C_7^6) or Theta(C_7)"
        )
    if min_eig_Z < -1e-11:
        issues.append(f"Dual PSD violation: min_eig(Z) = {min_eig_Z:.3e} < 0")
    if s19_3_imag_err > 1e-10:
        issues.append(f"S19-3 reality violation: max_imag_err = {s19_3_imag_err:.3e} > 1e-10")
    if box_bound_viol > 1e-12:
        issues.append(f"Wave 2 Note 1 box bound violation: max(y_o - y_1) = {box_bound_viol:.3e} > 0")
    if working_set_mib is not None:
        if working_set_mib > 256.0:
            issues.append(f"Q(T_49) working set exceeds 256 MiB hard ceiling: {working_set_mib:.2f} MiB")
        elif working_set_mib > 85.0:
            notes.append(f"Q(T_49) working set {working_set_mib:.2f} MiB exceeds 85 MiB target (within 256 MiB cap)")
    if stab_order is not None and stab_order < 1:
        issues.append(f"Invalid stabilizer order: {stab_order}")
    if n_orbits is not None and (n_orbits < 1 or n_orbits > 2401):
        issues.append(f"Invalid orbit count: {n_orbits} (must be in [1, 2401])")

    finite_poly = poly_alpha_ub is not None and math.isfinite(poly_alpha_ub)
    finite_box = box_las2_ub is not None and math.isfinite(box_las2_ub)
    if not (finite_poly or finite_box):
        issues.append("At least one finite dual upper bound (poly_alpha_ub or box_las2_ub) is required")

    eff_lb = max(1.0, float(primal_lb))
    if finite_poly and float(poly_alpha_ub) < eff_lb - 1e-4:
        issues.append(f"Duality inversion on poly_alpha_ub: {poly_alpha_ub:.6f} < primal_lb={eff_lb:.6f}")
    if finite_box and float(box_las2_ub) < eff_lb - 1e-4:
        issues.append(f"Duality inversion on box_las2_ub: {box_las2_ub:.6f} < primal_lb={eff_lb:.6f}")

    best_candidates = [float(x) for x in (poly_alpha_ub, box_las2_ub) if x is not None and math.isfinite(x)]
    best_ub = min(best_candidates) if best_candidates else None
    int_alpha_q_ub = int(math.floor(best_ub + 1e-9)) if best_ub is not None else None

    valid = len(issues) == 0
    cert_le_22 = bool(valid and best_ub is not None and best_ub < 23.0 - 1e-6)
    survives_m23 = bool(valid and best_ub is not None and best_ub >= 23.0 - 1e-6)
    cuts_hoffman = bool(valid and best_ub is not None and best_ub < q["hoffman_M_ub"] - 1e-4)

    return {
        "valid": valid,
        "gen1": q["gen1"],
        "gen2": q["gen2"],
        "quotient_degree": q["quotient_degree"],
        "n_lee2_lattice_vectors": q["n_lee2_lattice_vectors"],
        "hoffman_M_ub": round(float(q["hoffman_M_ub"]), 6),
        "n_orbits": n_orbits,
        "stab_order": stab_order,
        "primal_lb": float(primal_lb),
        "poly_alpha_ub": float(poly_alpha_ub) if finite_poly else None,
        "box_las2_ub": float(box_las2_ub) if finite_box else None,
        "best_ub": round(best_ub, 6) if best_ub is not None else None,
        "best_integer_alpha_Q_ub": int_alpha_q_ub,
        "certifies_alpha_Q_le_22": cert_le_22,
        "certifies_lifted_size_le_1078": cert_le_22,
        "survives_for_M23_attack": survives_m23,
        "cuts_strictly_below_hoffman": cuts_hoffman,
        "scope_statement": "Bounds alpha(Q(T_49)) ONLY (QUOTIENT-SCOPE; NEVER unrestricted alpha(C_7^6) or Theta(C_7))",
        "issues": issues,
        "notes": notes,
    }


def verify_kfull_c74_las2_certificate(
    p: int,
    primal_lb: float,
    poly_alpha_ub: Optional[float],
    box_las2_ub: Optional[float],
    min_eig_Z: float,
    s19_3_imag_err: float,
    K_half_pairs: int,
    box_bound_viol: float = 0.0,
    working_set_mib: Optional[float] = None,
    claims_theta_without_g3: bool = False,
) -> Dict[str, Any]:
    """
    Wave 6 verifier for FULL K_full = 1,160 unrestricted C_7^{box 4} (and C_5^{box 4}
    K_full = 272 G1 = 25.0 calibration) B_4-symmetric Las_2^+ certificates.
    Extends rak5.verify_unrestricted_bd_las2_certificate with Wave 6's K_full = 1,160 /
    working-set <= 1.5 GiB checks and updated frontier flags (< 118, < 114, < 112).
    """
    assert p in (5, 7), f"Expected p in (5, 7), got {p}"
    expected_kfull = 272 if p == 5 else 1160
    # Pass working_set_mib=None to rak5 (which caps at 1228.8 MiB) and enforce Wave 6's 1.5 GiB threshold here
    base = verify_unrestricted_bd_las2_certificate(
        p=p,
        d=4,
        primal_lb=primal_lb,
        poly_alpha_ub=poly_alpha_ub,
        box_las2_ub=box_las2_ub,
        min_eig_Z=min_eig_Z,
        s19_3_imag_err=s19_3_imag_err,
        box_bound_viol=box_bound_viol,
        working_set_mib=None,
        is_kne1_truncated=(K_half_pairs < expected_kfull),
        claims_theta_without_g3=claims_theta_without_g3,
    )
    issues = list(base["issues"])
    notes = list(base["notes"])

    if K_half_pairs <= 0 or K_half_pairs > expected_kfull:
        issues.append(f"Invalid K_half_pairs={K_half_pairs} for C_{p}^4 (must be in [1, {expected_kfull}])")
    if working_set_mib is not None:
        if working_set_mib > 1536.0:
            issues.append(f"RAM ALERT: working_set_mib={working_set_mib:.2f} > 1,536 MiB (1.5 GiB Wave 6 ceiling)")
        elif working_set_mib > 600.0:
            notes.append(f"Working set {working_set_mib:.2f} MiB exceeds 600 MiB design target (within 1.5 GiB Phase A limit)")

    int_ub = base["best_integer_alpha_ub"]
    ff = dict(base["frontier_flags"])
    if p == 7 and int_ub is not None and len(issues) == 0:
        ff.update({
            "beats_wave5_sdp_118": bool(int_ub < 118),
            "beats_lean_114_BREAKTHROUGH": bool(int_ub < 114),
            "beats_cpp_112_MAJOR_BREAKTHROUGH": bool(int_ub < 112),
        })

    return {
        **base,
        "K_half_pairs": int(K_half_pairs),
        "K_full_expected": expected_kfull,
        "is_full_k_all_shells": bool(K_half_pairs == expected_kfull),
        "working_set_mib": working_set_mib,
        "frontier_flags": ff,
        "valid": len(issues) == 0,
        "issues": issues,
        "notes": notes,
    }


# =============================================================================
# Section 3: Zero-Float Frontier Witnesses (d=6 > 1,109, d=7 > 3,686) &
#            2D Multi-Block Delayed-Separation Gadget Auditor
# =============================================================================

def verify_c7_frontier_witness_zero_float(
    words: Sequence[Sequence[int]],
    expected_dim: Optional[int] = None,
    label: str = "C7_frontier_witness",
) -> Dict[str, Any]:
    """
    Pure-integer (zero-float) independent-set verifier for C_7^{box d} witnesses
    (specifically targeting d=6 > 1,109 and d=7 > 3,686, or any d >= 1):
      - Zero duplicates, coords in 0..6, strictly zero C_7^{box d} edges.
      - Computes exact max (d-1)-dim width-2 slice count across all d axes & 7 pairs {a, a+1}
        to certify non-peeling (e.g. d=6 < 359; d=7 < 1,109).
      - Flags strict frontier breakthroughs (> ALPHA_C7_FRONTIER[d]) and global Wave25Lower.lean breaks.
    """
    arr = np.asarray(words, dtype=np.int64)
    if arr.ndim != 2 or len(arr) == 0:
        return {"label": label, "valid": False, "error": "empty or non-2D words array"}
    n_words, d = int(arr.shape[0]), int(arr.shape[1])
    if expected_dim is not None and d != expected_dim:
        return {"label": label, "valid": False, "error": f"expected dim={expected_dim}, got {d}"}

    base = verify_c7_witness_zero_float(arr)
    valid = bool(base.get("zero_edge_valid", base.get("valid", False)))

    max_w2_slice = 0
    if valid:
        for ax in range(d):
            cnts = np.bincount(arr[:, ax], minlength=7)
            for a in range(7):
                s2 = int(cnts[a] + cnts[(a + 1) % 7])
                if s2 > max_w2_slice:
                    max_w2_slice = s2

    rate = float(n_words) ** (1.0 / float(d)) if n_words > 0 else 0.0
    frontier_d = ALPHA_C7_FRONTIER.get(d)
    prev_frontier = ALPHA_C7_FRONTIER.get(d - 1)
    breaks_frontier = bool(valid and frontier_d is not None and n_words > frontier_d)
    breaks_wave25 = bool(valid and rate > WAVE25_C7_LB + 1e-12)
    # Non-peeling threshold: width-2 slice strictly below previous dim's peeling floor
    non_peeling_thresh = 359 if d == 6 else prev_frontier
    is_non_peeling = bool(valid and non_peeling_thresh is not None and max_w2_slice < non_peeling_thresh)

    return {
        "label": label,
        "valid": valid,
        "dim": d,
        "size": n_words,
        "rate": round(rate, 8),
        "frontier_baseline": frontier_d,
        "max_prev_dim_width2_slice": max_w2_slice,
        "non_peeling_threshold": non_peeling_thresh,
        "is_non_peeling": is_non_peeling,
        "breaks_dim_frontier_BREAKTHROUGH": breaks_frontier,
        "breaks_wave25_global_lb_BREAKTHROUGH": breaks_wave25,
        "zero_float_valid": valid,
    }


def _exact_weighted_mis_deterministic(conf_adj: np.ndarray, weights: np.ndarray) -> float:
    """
    Pure deterministic exact branch-and-bound weighted maximum independent set (MWIS)
    on conflict graph `conf_adj` (1 = conflict/edge, 0 = compatible, diag = 0).
    Zero wall-clock caps, bitmask-accelerated; fast for m <= 64 (e.g. m_active <= 8 -> m^2 <= 64).
    """
    m = len(weights)
    if m == 0:
        return 0.0
    # Sort vertices by descending weight for tight pruning
    order = np.argsort(-weights)
    w = weights[order]
    c = conf_adj[np.ix_(order, order)]

    compat_mask = [0] * m
    for i in range(m):
        mask = 0
        for j in range(i + 1, m):
            if c[i, j] == 0:
                mask |= (1 << j)
        compat_mask[i] = mask

    best = [0.0]

    def dfs(cand_mask: int, cur_w: float) -> None:
        if cur_w > best[0]:
            best[0] = cur_w
        if cand_mask == 0:
            return
        # Upper bound: sum of weights of all remaining candidates
        rem_w = 0.0
        tmp = cand_mask
        while tmp:
            lsb = tmp & -tmp
            idx = lsb.bit_length() - 1
            rem_w += float(w[idx])
            tmp ^= lsb
        if cur_w + rem_w <= best[0] + 1e-12:
            return

        # Branch on first (highest-weight) candidate
        lsb = cand_mask & -cand_mask
        v = lsb.bit_length() - 1
        rest = cand_mask ^ lsb
        # Branch 1: include v
        dfs(rest & compat_mask[v], cur_w + float(w[v]))
        # Branch 2: exclude v
        dfs(rest, cur_w)

    dfs((1 << m) - 1, 0.0)
    return float(best[0])


def audit_2d_multiblock_gadget_alphabet(
    sep_adj: Sequence[Sequence[int]],
    weights: Sequence[float],
    base_dim: int,
    origin_idx: int = 0,
    label: str = "2d_multiblock_gadget",
    weight_scale_factor: float = 1.0,
    block_words: Optional[Sequence[Sequence[Sequence[int]]]] = None,
    check_strong_square: bool = True,
) -> Dict[str, Any]:
    """
    Wave 6 Hard-Veto Auditor for 2D / coupled multi-block delayed-separation alphabets
    (P3-H6.v1), strictly enforcing:
      1. If `block_words` is provided, zero-float verification that EVERY block is a valid
         independent set in C_7^{box base_dim}, `len(block_words[i]) == weights[i]`, AND
         independently recomputes pairwise separation (rejecting ANY fabricated non-conflict!).
      2. Enforces `w(O) > 0` at `origin_idx` (positive origin block weight).
      3. Topological richness check on the active non-origin conflict subgraph G_conf \\ {O}:
         flags whether topology is strictly richer than H_7 \\ {O} = C_5 + leaf
         (6 vertices, 6 edges, sorted degrees [1, 2, 2, 2, 2, 3], or empty/forest/single C_5).
      4. Anti-Mirage Level-1 Shor/Lasserre theta_+ gate via `verify_weighted_sep_graph_theta_plus`
         (with zero volatile timing keys in returned dict).
      5. Exact deterministic MWIS on G_conf (when active m <= 24) and exact strong-square MWIS
         on G_conf^{box 2} (when active m <= 8, i.e. m^2 <= 64) to detect genuine supermultiplicative
         capacity gain toward > 3.258844!
    """
    S = np.asarray(sep_adj, dtype=np.int64)
    w = np.asarray(weights, dtype=np.float64)
    n = int(S.shape[0])
    issues: List[str] = []

    if S.ndim != 2 or S.shape != (n, n) or w.shape != (n,):
        return {"label": label, "valid": False, "issues": ["shape mismatch between sep_adj and weights"]}
    if not np.array_equal(S, S.T):
        issues.append("sep_adj is not symmetric")
    if not np.all(np.diag(S) == 0):
        issues.append("sep_adj diagonal must be 0")
    if not np.all((S == 0) | (S == 1)):
        issues.append("sep_adj must be binary {0, 1}")
    if np.any(w < 0.0):
        issues.append("weights must be nonnegative")
    if not (0 <= origin_idx < n) or float(w[origin_idx]) <= 0.0:
        issues.append(f"Origin block weight w(O) must be > 0 (got origin_idx={origin_idx}, w={float(w[origin_idx]) if 0 <= origin_idx < n else None})")

    # Optional zero-float block-word audit (ZERO solver/claim trust!)
    block_words_verified: Optional[bool] = None
    if block_words is not None:
        if len(block_words) != n:
            issues.append(f"block_words length {len(block_words)} != n={n}")
            block_words_verified = False
        else:
            all_bw_ok = True
            word_arrays: List[np.ndarray] = []
            for idx, blk in enumerate(block_words):
                if len(blk) != int(round(float(w[idx]))):
                    issues.append(f"Block {idx} size {len(blk)} != weight {w[idx]}")
                    all_bw_ok = False
                if len(blk) == 0:
                    word_arrays.append(np.zeros((0, base_dim), dtype=np.int64))
                    continue
                arr_b = np.asarray(blk, dtype=np.int64)
                if arr_b.ndim != 2 or arr_b.shape[1] != base_dim:
                    issues.append(f"Block {idx} has wrong shape {arr_b.shape}, expected (*, {base_dim})")
                    all_bw_ok = False
                    word_arrays.append(np.zeros((0, base_dim), dtype=np.int64))
                    continue
                chk = verify_c7_witness_zero_float(arr_b)
                if not bool(chk.get("zero_edge_valid", chk.get("valid", False))):
                    issues.append(f"Block {idx} is NOT a valid zero-edge IS in C_7^{base_dim}")
                    all_bw_ok = False
                word_arrays.append(arr_b)

            # Verify claimed separations S[i, j] == 1 have strictly ZERO cross-block edges
            if all_bw_ok:
                for i in range(n):
                    for j in range(i + 1, n):
                        if S[i, j] == 1 and len(word_arrays[i]) > 0 and len(word_arrays[j]) > 0:
                            Ai, Aj = word_arrays[i], word_arrays[j]
                            # Chunked exact C_7^{box base_dim} edge test between Ai and Aj
                            chunk = max(1, min(len(Ai), 128))
                            cross_edge = False
                            for r0 in range(0, len(Ai), chunk):
                                r1 = min(len(Ai), r0 + chunk)
                                diff = (Ai[r0:r1, None, :] - Aj[None, :, :]) % 7
                                bad = (diff == 0) | (diff == 1) | (diff == 6)
                                if bool(np.any(np.all(bad, axis=2))):
                                    cross_edge = True
                                    break
                            if cross_edge:
                                issues.append(f"FABRICATED SEPARATION: blocks ({i}, {j}) claimed separated (S=1) but share a C_7^{base_dim} edge!")
                                all_bw_ok = False
            block_words_verified = all_bw_ok

    if issues:
        return {
            "label": label,
            "valid": False,
            "block_words_verified": block_words_verified,
            "issues": issues,
        }

    # Conflict graph on active vertices (1 = conflict, 0 = separated)
    conf = 1 - S
    np.fill_diagonal(conf, 0)
    act = np.where(w > 0.0)[0]
    m = len(act)
    sub_conf = conf[np.ix_(act, act)]
    wa = w[act]

    # Analyze non-origin active conflict subgraph G_conf \ {O}
    non_o = [idx for idx in act if idx != origin_idx]
    no_conf = conf[np.ix_(non_o, non_o)] if non_o else np.zeros((0, 0), dtype=np.int64)
    n_non_o = len(non_o)
    e_non_o = int(np.sum(no_conf) // 2)
    deg_seq_non_o = sorted(int(x) for x in np.sum(no_conf, axis=1).tolist()) if n_non_o > 0 else []
    is_h7_minus_o_or_trivial = bool(
        n_non_o <= 5
        or e_non_o <= n_non_o - 1  # forest/tree
        or (n_non_o == 6 and e_non_o == 6 and deg_seq_non_o == [1, 2, 2, 2, 2, 3])  # H_7 \ {O} = C_5 + leaf
    )
    # Also check separation graph edges among non-origin blocks (i.e. compatibility pairs)
    sep_non_o = int(np.sum(S[np.ix_(non_o, non_o)]) // 2) if n_non_o > 0 else 0
    topology_strictly_richer_than_h7_minus_o = bool((not is_h7_minus_o_or_trivial) and sep_non_o >= 1)

    # Anti-Mirage Level-1 theta_+ SDP check
    tp = verify_weighted_sep_graph_theta_plus(
        sep_adj=S,
        weights=w,
        base_dim=base_dim,
        label=label,
        weight_scale_factor=weight_scale_factor,
        solve_exact_mwis=False,  # Use our zero-wall-clock deterministic MWIS below!
    )

    mwis_val: Optional[float] = None
    mwis_rate: Optional[float] = None
    if m <= 24:
        mwis_val = _exact_weighted_mis_deterministic(sub_conf, wa)
        mwis_rate = float(weight_scale_factor) * (mwis_val ** (1.0 / float(base_dim)))

    sq_mwis_val: Optional[float] = None
    sq_mwis_rate: Optional[float] = None
    sq_supermult_gain: Optional[float] = None
    if check_strong_square and m <= 8:
        # Exact strong square of conflict graph: (u1,u2) conflicts with (v1,v2) iff u1~=v1 and u2~=v2
        # where a ~= b means a == b or conf[a, b] == 1 (excluding self-loops)
        closed_conf = sub_conf | np.eye(m, dtype=np.int64)
        conf_sq = np.kron(closed_conf, closed_conf)
        np.fill_diagonal(conf_sq, 0)
        wa_sq = np.kron(wa, wa)
        sq_mwis_val = _exact_weighted_mis_deterministic(conf_sq, wa_sq)
        sq_mwis_rate = float(weight_scale_factor) * (sq_mwis_val ** (1.0 / float(2 * base_dim)))
        if mwis_val is not None and mwis_val > 0.0:
            sq_supermult_gain = float(sq_mwis_val / (mwis_val ** 2))

    beats_h7_ceiling = bool(tp.theta_plus_max_tri_viol <= 1e-5 and tp.theta_plus_rate > H7_C7_LB + 1e-6)
    beats_w2_target = bool(tp.theta_plus_max_tri_viol <= 1e-5 and tp.theta_plus_rate > W2_HEADROOM_TARGET)
    sq_beats_wave25 = bool(sq_mwis_rate is not None and sq_mwis_rate > WAVE25_C7_LB + 1e-9)
    sq_beats_h7 = bool(sq_mwis_rate is not None and sq_mwis_rate > H7_C7_LB + 1e-9)

    return {
        "label": label,
        "valid": True,
        "block_words_verified": block_words_verified,
        "n_states_total": n,
        "n_states_active": int(m),
        "base_dim": int(base_dim),
        "origin_weight": float(w[origin_idx]),
        "non_origin_vertices": n_non_o,
        "non_origin_conflict_edges": e_non_o,
        "non_origin_sep_edges": sep_non_o,
        "non_origin_conflict_deg_seq": deg_seq_non_o,
        "topology_strictly_richer_than_H7_minus_O": topology_strictly_richer_than_h7_minus_o,
        "theta_val": round(float(tp.theta_val), 8),
        "theta_rate": round(float(tp.theta_rate), 8),
        "theta_prime_val": round(float(tp.theta_prime_val), 8),
        "theta_prime_rate": round(float(tp.theta_prime_rate), 8),
        "theta_plus_val": round(float(tp.theta_plus_val), 8),
        "theta_plus_rate": round(float(tp.theta_plus_rate), 8),
        "theta_plus_max_tri_viol": float(tp.theta_plus_max_tri_viol),
        "exact_mwis_val": round(mwis_val, 8) if mwis_val is not None else None,
        "exact_mwis_rate": round(mwis_rate, 8) if mwis_rate is not None else None,
        "strong_square_mwis_val": round(sq_mwis_val, 8) if sq_mwis_val is not None else None,
        "strong_square_mwis_rate": round(sq_mwis_rate, 8) if sq_mwis_rate is not None else None,
        "strong_square_supermult_ratio": round(sq_supermult_gain, 8) if sq_supermult_gain is not None else None,
        "survives_theta_plus_anti_mirage_vs_H7": beats_h7_ceiling,
        "clears_headroom_target_3_258844": beats_w2_target,
        "strong_square_beats_wave25_BREAKTHROUGH": sq_beats_wave25,
        "strong_square_beats_H7_BREAKTHROUGH": sq_beats_h7,
        "issues": [],
    }


# =============================================================================
# Section 4: Wave 6 Full Multiplicative Mechanism Gate (G1-G4 + W32.3 + C_5^5)
# =============================================================================

def audit_new_multiplicative_mechanism_w6(
    name: str,
    fn: Callable[[np.ndarray], float],
    metadata: Optional[Dict[str, Any]] = None,
    c5_pow3_val: Optional[float] = None,
    c5_pow5_val: Optional[float] = None,
    c7_sq_val: Optional[float] = None,
    c7_pow4_val: Optional[float] = None,
    check_large_canon_pairs: bool = False,
    check_large_adv_pairs: bool = False,
    eps: float = 1e-6,
) -> Dict[str, Any]:
    """
    Full Wave 6 Hard-Veto Gate for genuinely new multiplicative mechanisms (P1-H3.v1, P4-H7.v1):
      1. Enforces ALL 37 Master Seals + MS-W5-8 anti-duplicate exclusions.
      2. Runs full 24-graph + 28-pair G1-G4 harness + W32.3 & W32.5(a) circular spectrum lock
         via `audit_upper_functional_full`.
      3. Enforces C5-POW5-ODD-GUARD (`Phi(C_5^5) >= 5^{5/2} = 55.901699`), optional C_5^3
         (`>= 5^{3/2} = 11.180340`), and G3 strong-product checks including sqrt(108) barrier on C_7^2.
      4. Zero volatile timing keys in returned dict!
    """
    meta = dict(metadata or {})
    meta.setdefault("mechanism_name", name)
    seal_chk = check_master_seal_triggers_w6(meta)
    if not seal_chk["passed"]:
        return {
            "name": name,
            "verdict": "VETOED_MASTER_SEAL",
            "master_seal_pass": False,
            "master_seal_violations": seal_chk["violations"],
            "all_pass": False,
            "beats_theta_c7": False,
            "breakthrough_trigger": False,
        }

    full_rep = audit_upper_functional_full(
        name=name,
        fn=fn,
        check_large_canon_pairs=check_large_canon_pairs,
        check_large_adv_pairs=check_large_adv_pairs,
        eps=eps,
    )

    canon_vals = full_rep.sprint4_report["base_adversarial_report"]["canonical_report"]["values"]
    val_c5 = float(canon_vals["C5"])
    val_c7 = float(canon_vals["C7"])
    val_c7c = float(canon_vals["C7_compl"])

    extra_failures: List[str] = []
    g3_values: Dict[str, float] = {
        "C5": val_c5,
        "C7": val_c7,
        "C7_compl": val_c7c,
    }
    if c5_pow3_val is not None:
        if float(c5_pow3_val) < THETA_C5_POW3 - eps:
            extra_failures.append(
                f"C5^3 G1/ODD-GUARD FAIL: Phi(C_5^3)={float(c5_pow3_val):.6f} < 5^(3/2)={THETA_C5_POW3:.6f}"
            )
    c5_pow5_pass: Optional[bool] = None
    if c5_pow5_val is not None:
        g3_values["C5_pow5"] = float(c5_pow5_val)
        c5_pow5_pass = bool(float(c5_pow5_val) >= THETA_C5_POW5 - eps)
        if not c5_pow5_pass:
            extra_failures.append(
                f"C5-POW5-ODD-GUARD FAIL: Phi(C_5^5)={float(c5_pow5_val):.6f} < 5^(5/2)={THETA_C5_POW5:.6f}"
            )
    if c7_sq_val is not None:
        g3_values["C7_sq"] = float(c7_sq_val)
    if c7_pow4_val is not None:
        g3_values["C7_pow4"] = float(c7_pow4_val)

    g3_rep = audit_g3_strong_product_values(name=name, values=g3_values, tol=max(eps, 1e-4))
    extra_failures.extend(g3_rep["g3_failures"])
    extra_failures.extend(g3_rep["alpha_failures"])
    extra_failures.extend(g3_rep["theta_g1_failures"])

    all_pass = bool(full_rep.all_pass and g3_rep["g3_all_pass"] and len(extra_failures) == 0)
    beats_th7 = bool(all_pass and full_rep.beats_theta_c7)
    breakthrough = bool(beats_th7 and (c5_pow5_pass is not False))

    if breakthrough:
        verdict = "BREAKTHROUGH"
    elif all_pass:
        verdict = "FULL_PASS_NO_C7_BREAK"
    else:
        verdict = "FAIL_GATE"

    return {
        "name": name,
        "verdict": verdict,
        "master_seal_pass": True,
        "master_seal_violations": [],
        "phi_C5": round(val_c5, 8),
        "phi_C7": round(val_c7, 8),
        "phi_C7_compl": round(val_c7c, 8),
        "phi_C7_times_C7c": round(val_c7 * val_c7c, 8),
        "c5_pow5_val": round(float(c5_pow5_val), 8) if c5_pow5_val is not None else None,
        "c5_pow5_pass": c5_pow5_pass,
        "sprint4_24g_28p_all_pass": bool(full_rep.sprint4_report["all_pass"]),
        "circular_lock_all_pass": bool(full_rep.circular_lock["all_pass"]),
        "circular_lock_failures": list(full_rep.circular_lock["failures"]),
        "g3_strong_product_all_pass": bool(g3_rep["g3_all_pass"]),
        "extra_failures": extra_failures,
        "all_pass": all_pass,
        "beats_theta_c7": beats_th7,
        "breakthrough_trigger": breakthrough,
    }


# =============================================================================
# Self-Test (Runs under exact 1T / 2 GiB prlimit / -B -u -W error)
# =============================================================================

def _self_test() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("referee_audit_kit_w6.py — Wave 6 37-Seal Hard Veto & Live Audit Kit Self-Test")
    print("=" * 78)

    # 1. Verify all 37 Master Seals + Wave 6 auto-veto triggers (incl. MS-W5-8)
    ms_keys = [
        k for k in MASTER_SEALS_W6
        if k.startswith("MS-W1-") or k.startswith("MS-W2-") or k.startswith("MS-W3-")
        or k.startswith("MS-W4-") or k.startswith("MS-W5-")
    ]
    assert len(ms_keys) == 37, f"Expected 37 Master Seals, got {len(ms_keys)}"
    ok = check_master_seal_triggers_w6({"uses_retired_seal": [], "mechanism_name": "nov24_sunflower_spread"})
    assert ok["passed"], ok
    bad = check_master_seal_triggers_w6({
        "uses_retired_seal": ["MS-W5-1", "MS-W5-8"],
        "uses_haemers_minrk": True,
        "uses_multisheet_circ7m_translation_quotient": True,
        "uses_lin1_dense_g0_cpsat": True,
        "claims_quotient_las2_bounds_unrestricted_or_theta": True,
        "mechanism_name": "haemers_xi_C_single_copy_tc7",
    })
    assert (not bad["passed"]) and len(bad["violations"]) >= 7
    print(f"[OK] 37-Seal Enforcement (MS-W1..W5 + MS-W5-8 + FIXED-ITER-W6): {len(bad['violations'])} violations caught")

    # 2. Verify Q(T_49) Las_2^+ verifier + FULL K_full = 1,160 unrestricted C_7^4 verifier
    qt_kill = verify_qt49_las2_certificate(
        [2, 1, 1, 2, 6, 2], [1, 6, 1, 0, 5, 1],
        primal_lb=22.0, poly_alpha_ub=22.65, box_las2_ub=22.71,
        min_eig_Z=0.0, s19_3_imag_err=1e-13, working_set_mib=42.5, n_orbits=45, stab_order=16,
    )
    assert qt_kill["valid"] and qt_kill["certifies_alpha_Q_le_22"] and (not qt_kill["survives_for_M23_attack"])
    qt_alive = verify_qt49_las2_certificate(
        [2, 1, 1, 2, 6, 2], [1, 6, 1, 0, 5, 1],
        primal_lb=22.0, poly_alpha_ub=23.45, box_las2_ub=23.60,
        min_eig_Z=0.0, s19_3_imag_err=1e-13, working_set_mib=42.5,
    )
    assert qt_alive["valid"] and (not qt_alive["certifies_alpha_Q_le_22"]) and qt_alive["survives_for_M23_attack"]
    qt_scope_bad = verify_qt49_las2_certificate(
        [2, 1, 1, 2, 6, 2], [1, 6, 1, 0, 5, 1],
        primal_lb=22.0, poly_alpha_ub=22.5, box_las2_ub=22.6,
        min_eig_Z=0.0, s19_3_imag_err=1e-13, claims_unrestricted_or_theta=True,
    )
    assert not qt_scope_bad["valid"]

    kf_c5 = verify_kfull_c74_las2_certificate(5, 25.0, 25.0001, 25.0002, 0.0, 1e-13, K_half_pairs=272, working_set_mib=48.0)
    assert kf_c5["valid"] and kf_c5["g1_calibration_pass"] and kf_c5["is_full_k_all_shells"]
    kf_c7 = verify_kfull_c74_las2_certificate(7, 108.0, 113.45, 113.62, 0.0, 1e-13, K_half_pairs=1160, working_set_mib=580.0)
    assert kf_c7["valid"] and kf_c7["is_full_k_all_shells"] and kf_c7["frontier_flags"]["beats_lean_114_BREAKTHROUGH"]
    kf_ram_bad = verify_kfull_c74_las2_certificate(7, 108.0, 118.0, 118.1, 0.0, 1e-13, K_half_pairs=1160, working_set_mib=1600.0)
    assert not kf_ram_bad["valid"]
    print("[OK] Q(T_49) Las_2^+ Verifier (<23 kill vs >=23 alive + QUOTIENT-SCOPE) & K_full=1,160 C_7^4 Verifier")

    # 3. Verify Zero-Float Frontier Witness Verifier & 2D Multi-Block Gadget Auditor
    c7_sq_10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
    fw = verify_c7_frontier_witness_zero_float(c7_sq_10, expected_dim=2, label="C7_sq_10_ctrl")
    assert fw["valid"] and fw["size"] == 10 and (not fw["breaks_dim_frontier_BREAKTHROUGH"])

    # Synthetic 2D gadget test: O + C_7 (7 non-origin blocks in a 7-cycle conflict graph -> richer than H_7 \ {O}!)
    # Conflict: O conflicts with nothing? No, say O is compatible with none (or conflicts with all) — test valid graph:
    # Let conflict graph on 8 vertices be O isolated in sep (conflicts with all 7) + C_7 conflict cycle on 1..7 -> sep_adj = 1 - conf!
    conf_test = np.zeros((8, 8), dtype=np.int64)
    for k in range(1, 8):
        conf_test[0, k] = conf_test[k, 0] = 1
        nxt = 1 + (k % 7)
        conf_test[k, nxt] = conf_test[nxt, k] = 1
    sep_test = 1 - conf_test
    np.fill_diagonal(sep_test, 0)
    w_test = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
    g2d = audit_2d_multiblock_gadget_alphabet(sep_test, w_test, base_dim=1, origin_idx=0, label="O_plus_C7_unit_test")
    assert g2d["valid"] and g2d["topology_strictly_richer_than_H7_minus_O"]
    assert abs(g2d["exact_mwis_val"] - 3.0) < 1e-9 and abs(g2d["strong_square_mwis_val"] - 10.0) < 1e-9
    assert abs(g2d["theta_val"] - THETA_C7_EXACT) < 1e-5
    # Verify zero-float fabricated-separation detection on block_words
    bad_sep_bw = audit_2d_multiblock_gadget_alphabet(
        sep_adj=[[0, 1], [1, 0]], weights=[1, 1], base_dim=2, origin_idx=0,
        block_words=[[[0, 0]], [[1, 1]]],  # (0,0) and (1,1) are ADJACENT in C_7^2!
    )
    assert not bad_sep_bw["valid"] and (bad_sep_bw["block_words_verified"] is False)
    # Check zero volatile keys in g2d
    zt_g2d = audit_json_fixed_iter_w6(g2d)
    assert zt_g2d["zero_volatile_keys_passed"], zt_g2d
    print(
        f"[OK] Zero-Float Frontier Verifier & 2D Gadget Auditor: O+C_7 exact MWIS={g2d['exact_mwis_val']}, "
        f"strong_sq={g2d['strong_square_mwis_val']}, theta={g2d['theta_val']:.6f}, fabricated-sep veto=PASS"
    )

    # 4. Verify Full Wave 6 Multiplicative Mechanism Gate (MS-W5-8 veto + Lovasz control PASS + C_5^5 fail)
    # 4a. MS-W5-8 auto-veto check (fast, zero SDP calls!)
    v_sealed = audit_new_multiplicative_mechanism_w6(
        "haemers_minrk_test", lambda A: 3.0, metadata={"uses_haemers_minrk": True}
    )
    assert v_sealed["verdict"] == "VETOED_MASTER_SEAL" and (not v_sealed["master_seal_pass"])
    # 4b. Lovasz theta control via rak5/gate_harness (verifies full 24g + 28p + W32.3 + C_5^5 >= 55.9017!)
    import gate_harness as gh  # already on sys.path via wave1
    def _lovasz_fn(A: np.ndarray) -> float:
        val, _, _, _ = gh.solve_lovasz_sdp(A, nonneg=False)
        return float(val)

    v_lov = audit_new_multiplicative_mechanism_w6(
        "Lovasz_theta_W6_control", _lovasz_fn, c5_pow5_val=THETA_C5_POW5, c7_sq_val=THETA_C7_EXACT ** 2
    )
    assert v_lov["verdict"] == "FULL_PASS_NO_C7_BREAK" and v_lov["all_pass"] and v_lov["c5_pow5_pass"]
    zt_lov = audit_json_fixed_iter_w6(v_lov)
    assert zt_lov["zero_volatile_keys_passed"], zt_lov
    # 4c. C_5^5 Odd-Power Guard failure detection
    v_c55_fail = audit_new_multiplicative_mechanism_w6(
        "Lovasz_fake_C55_55", _lovasz_fn, c5_pow5_val=55.0
    )
    assert (not v_c55_fail["all_pass"]) and (v_c55_fail["c5_pow5_pass"] is False)
    print(
        f"[OK] Wave 6 Multiplicative Mechanism Gate: MS-W5-8 veto=PASS, Lovasz control=FULL_PASS "
        f"(24g+28p+W32.3+C5^5), C5^5=55.0 guard=CAUGHT"
    )

    print(f"All referee_audit_kit_w6.py self-tests passed in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    _self_test()
