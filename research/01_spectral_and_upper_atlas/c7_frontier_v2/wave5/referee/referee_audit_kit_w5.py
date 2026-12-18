#!/usr/bin/env python3
"""
referee_audit_kit_w5.py — Wave 5 Cross-Cutting Hard Veto & Live Handoff Audit Kit
for @adversarial-referee (/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/referee/).

Wraps and extends wave4/referee/referee_audit_kit_w4.py (read-only) with ALL 5 Wave 5 gates:
  1. Complete 29-Seal Master Enforcement Registry (MS-W1-1..6 + MS-W2-1..8 + MS-W3-1..7 +
     MS-W4-1..8 + FIXED-ITER-W5 + UNRESTRICTED-SCOPE + QUOTIENT-SCOPE + C5-POW5-ODD-GUARD).
  2. FIXED-ITER-W5 Static AST Hygiene + Zero-Volatile-Key (timing + RSS) Strict ALL-Key
     Reproducibility Checker (`0.000e+00`, 0 mismatches across ALL keys).
  3. k_ne = 1-Truncated FULL 35/35 C_7^{box 4} AND B_5-Symmetric C_7^{box 5} Dual Verifiers:
     exact B_d (d in {4, 5}) character orbit & K_1(p, d) ground truth, explicit separation of
     `poly_alpha_ub` (classical integer alpha) vs `box_las2_ub` (relaxed Las_2^+), C_5^4 G1=25.0
     calibration, AND C_5^5 odd-power guard (Theta(C_5)^5 = 5^{5/2} = 55.901699 vs integer alpha <= 55).
  4. Exact Abelian Cayley Z_7^4 FFT Q(T_49) Builder, Zero-Solver-Trust theta'(Q(T_49)) Dual FFT
     Verifier, & Zero-Edge C_7^{box 6} (|I| >= 1,127 > 1,109) Lifted Witness Verifier.
  5. G3 Strong-Product Submultiplicativity Gate across canonical pairs (C_5 x C_5, C_7 x C_5,
     C_7 x C_7, C_7^2 x C_7^2 with sqrt(108) = 10.392305 barrier, and C_7 x C_7^c W32.3 lock).

Strictly read-only outside /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/referee/.
Zero /tmp usage, zero __pycache__, single-threaded, < 2 GiB RAM, -W error clean.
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
from scipy.fft import fftn

WAVE4_REFEREE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/referee")
if str(WAVE4_REFEREE_DIR) not in sys.path:
    sys.path.insert(0, str(WAVE4_REFEREE_DIR))

import referee_audit_kit_w4 as rak4  # noqa: E402

# Re-export authoritative constants & Wave 1-4 verifiers
WAVE25_C7_LB: float = rak4.WAVE25_C7_LB
H7_C7_LB: float = rak4.H7_C7_LB
W2_HEADROOM_TARGET: float = rak4.W2_HEADROOM_TARGET
LEAN_C7C_LB: float = rak4.LEAN_C7C_LB
THETA_C7_EXACT: float = rak4.THETA_C7_EXACT
THETA_C7_COMPL_EXACT: float = rak4.THETA_C7_COMPL_EXACT
THETA_K12_5_COMPL_EXACT: float = rak4.THETA_K12_5_COMPL_EXACT
C7_CRIT_12_5: float = rak4.C7_CRIT_12_5
SQRT5: float = rak4.SQRT5
THETA_C5_POW5: float = 5.0 ** 2.5  # 55.90169943749474
SQRT_ALPHA_C7_4: float = math.sqrt(108.0)  # 10.392304845413264
ALPHA_C7_FRONTIER: Dict[int, int] = dict(rak4.ALPHA_C7_FRONTIER)

# Reference finite upper-bound frontiers on alpha(C_7^{box d})
ALPHA_C7_UPPER_FRONTIER: Dict[int, Dict[str, int]] = {
    4: {"lean": 114, "cpp_unformalized": 112, "wave4_sdp": 119, "lovasz_floor": 121},
    5: {"lean": 399, "cpp_unformalized": 392, "lovasz_floor": 401},
}

audit_upper_functional_full = rak4.audit_upper_functional_full
build_calibration_codes = rak4.build_calibration_codes
verify_c7_witness_zero_float = rak4.verify_c7_witness_zero_float
verify_continuous_torus_snap_exact = rak4.verify_continuous_torus_snap_exact
verify_weighted_sep_graph_theta_plus = rak4.verify_weighted_sep_graph_theta_plus
verify_circ7m_witness_zero_float = rak4.verify_circ7m_witness_zero_float
crt_decode_to_circ7m = rak4.crt_decode_to_circ7m
circ7m_to_crt = rak4.circ7m_to_crt
pregate_separation_algebra = rak4.pregate_separation_algebra
audit_worker_script = rak4.audit_worker_script
audit_script_determinism_and_hygiene = rak4.audit_script_determinism_and_hygiene
build_shift_quotient_graph = rak4.build_shift_quotient_graph
verify_shift_quotient_witness = rak4.verify_shift_quotient_witness
compare_json_math = rak4.compare_json_math
audit_json_zero_timing_keys = rak4.audit_json_zero_timing_keys
compare_json_exact_strict = rak4.compare_json_exact_strict
exact_b4_char_orbits_zp4 = rak4.exact_b4_char_orbits_zp4
verify_unrestricted_b4_las2_certificate = rak4.verify_unrestricted_b4_las2_certificate
verify_linear_code_schrijver_fft = rak4.verify_linear_code_schrijver_fft
count_exact_q0_c7 = rak4.count_exact_q0_c7
audit_denovo_circ7m_q0_alphabet = rak4.audit_denovo_circ7m_q0_alphabet


# =============================================================================
# Section 1: Complete Wave 5 29-Seal Enforcement Registry (MS-W1..W4)
# =============================================================================

MASTER_SEALS_W5: Dict[str, str] = {
    **rak4.MASTER_SEALS_W4,
    "MS-W4-1": "Thm P1-W4.1 Coordinate-Character Spectral Floor: unweighted/centered W2-19 Hoffman and ALL beta > c_0 product-weighted Hoffman/moment bounds on linear codes with d*(U^perp) >= 2 and mean_wt_beta / n > 1/(1+cos(pi/7)) = 0.52605355 are unconditionally sealed as asymptotic kappa < kappa_c closures (only beta = c_0 annihilates the 3 e_j floor).",
    "MS-W4-2": "Active_A(n_2 = 0) standalone closure (0.0% Las_2^+ Lovasz break in both d=2 and d=4 via Galois convolution Lee-1 + Lee-1 = Lee-2) AND 4D rank r <= 4 non-DC cliff (0.0% break even with exact optimal SDP eigenvectors; extends MS-W3-2). Any d-dim Las_2^+ ansatz MUST retain n_2 <= d/2 shells and rank r >= 6..12 (or k_ne=1 pair-row truncation).",
    "MS-W4-3": "Thm P3-W4.1 Universal O + C_5 Frustration Wall & 4.236x Leverage: zero-frustration (Delta_{C_5}=0) O + C_5 packings are universally INFEASIBLE across C_7^2, circ7m(m)^2, and T_{3.5}^2 (max 1+4*sqrt(5)=9.944272 < 10); naive O + C_5 carving and high-frustration quotient lifts (e.g. d5_Q343_49b c_B >= 3 INFEASIBLE <= 366.135 < 367.5513) are sealed unless Delta_{C_5} <= 7 (d=4) or <= 11 (d=5).",
    "MS-W4-4": "Thm P3-W4.2 De Novo K <= 56 Crystalline Jamming (50/50 EXACT OPTIMAL delta=0 on de novo C_7^6 1,078; extends MS-W3-5) AND self-colliding quotient subgroups containing any Lee-1 nonzero vector (alpha = 0). Permanently sealed.",
    "MS-W4-5": "Global unpinned |S| = N continuous L_inf packing on T_{3.5}^d (14/14 runs across smoothmax, multi-temp BH, non-uniform LS radii, Lp->L_inf homotopy at d=4,5) universally jams at the 4-cycle winding-1 r_global = 0.8750 glass wall. Permanently sealed.",
    "MS-W4-6": "Thm P4-W4.4 Universal Full-SEP / DPS-inf / PPT / CCNR Collapse: for EVERY graph G (Cayley or non-Cayley) and k >= 2, X_Lov(G)^{otimes k} in SEP_k <= DPS_inf <= PPT cap CCNR forces Phi = theta(G) identically. ALL entanglement/separability cone relaxations on G^{box k} are sealed.",
    "MS-W4-7": "Signed/Clifford/Catalytic-C_5/Mean-Width Closure (Thm P4-W4.1, W4.2, W4.3, W4.5): Clifford Cl(0,n) collapses to theta(G); Nov 24 mean-width fails G3; Sep 26 signed Young entropy fails W32.3; catalytic C_5 Schrijver locks C_7 = theta_7 and fails G1 on Gilbert32 (4.0 < sqrt(20)). Plane 4 heuristic Delta(G) upper-bound probe line is RETIRED.",
    "MS-W4-8": "FIXED-ITER-W5 Zero-Volatile-Key Standard & UNRESTRICTED-SCOPE Precision Guard: zero wall-clock caps AND zero volatile timing/RSS keys inside JSONs (strict 0.000e+00 ALL-key repro via rak5), AND explicit separation of poly_alpha_ub (classical integer alpha) vs box_las2_ub (relaxed Las_2^+) with ZERO Theta(C_7) claims without all-d G3.",
    "FIXED-ITER-W5": "Zero wall-clock stopping AND zero volatile timing/RSS keys inside deterministic Wave 5 JSONs (strict 0.000e+00 ALL-key reproducibility).",
    "C5-POW5-ODD-GUARD": "On C_5^{box 5}, Theta(C_5)^5 = 5^{5/2} = 55.901699 while integer alpha(C_5^{box 5}) <= 55: poly_alpha_ub bounds integer alpha ONLY, whereas any G3-valid Theta-upper functional MUST satisfy Phi(C_5^{box 5}) >= 5^{5/2} = 55.901699.",
}


def check_master_seal_triggers_w5(metadata: Dict[str, Any]) -> Dict[str, Any]:
    """Screen a Wave 5 hypothesis/handoff metadata dict against all 29 Master Seals & Wave 5 guards."""
    base = rak4.check_master_seal_triggers_w4(metadata)
    violations: List[str] = list(base["violations"])

    for s in metadata.get("uses_retired_seal", []):
        ss = str(s)
        if ss.startswith("MS-W4-") and f"AUTO-VETO: relies on retired Master Seal {ss}" not in " | ".join(violations):
            violations.append(f"AUTO-VETO: relies on retired Master Seal {ss} ({MASTER_SEALS_W5.get(ss, '')[:80]})")

    if metadata.get("uses_unweighted_or_beta_gt_c0_hoffman", False):
        violations.append("AUTO-VETO (MS-W4-1): unweighted/centered W2-19 or beta > c_0 Hoffman/moment bounds are sealed")
    if metadata.get("uses_standalone_n2_0_or_rank_le_4_las2", False):
        violations.append("AUTO-VETO (MS-W4-2): standalone Active_A(n_2=0) or 4D rank <= 4 Las_2^+ templates are sealed")
    if metadata.get("uses_naive_oc5_carving", False):
        violations.append("AUTO-VETO (MS-W4-3): naive O + C_5 carving / high-frustration quotient lifts are sealed")
    if metadata.get("uses_local_cavity_lns_k_le_56", False) or metadata.get("uses_self_colliding_subgroup", False):
        violations.append("AUTO-VETO (MS-W4-4): K <= 56 local cavity LNS and Lee-1 self-colliding quotient subgroups are sealed")
    if metadata.get("uses_global_unpinned_continuous_torus", False):
        violations.append("AUTO-VETO (MS-W4-5): global unpinned |S|=N continuous torus relaxation is sealed (7/8 glass wall)")
    if metadata.get("uses_entanglement_sep_dps_ppt_ccnr", False):
        violations.append("AUTO-VETO (MS-W4-6): SEP / DPS-inf / PPT / CCNR entanglement-cone relaxations are sealed")
    if (
        metadata.get("uses_heuristic_delta_g_probe", False)
        or metadata.get("uses_clifford_or_catalytic_c5_or_mean_width", False)
    ):
        violations.append("AUTO-VETO (MS-W4-7): heuristic Delta(G) / Clifford / catalytic-C_5 / mean-width probes are RETIRED")
    if metadata.get("uses_volatile_keys_in_json", False):
        violations.append("AUTO-VETO (MS-W4-8 / FIXED-ITER-W5): volatile timing/RSS keys forbidden inside deterministic JSONs")
    if metadata.get("conflates_poly_alpha_ub_with_box_las2_ub", False):
        violations.append("AUTO-VETO (MS-W4-8): must explicitly separate poly_alpha_ub (integer alpha) from box_las2_ub (relaxed Las_2^+)")
    if metadata.get("claims_unrestricted_las2_bounds_theta_without_g3", False):
        violations.append("AUTO-VETO (UNRESTRICTED-SCOPE): unrestricted Las_2^+(C_7^d) bounds alpha(C_7^d) ONLY without all-d G3 proof")

    return {"passed": len(violations) == 0, "violations": violations}


# =============================================================================
# Section 2: Exact B_d (d=4, 5) Orbits, K_1(p, d) Truncation, & C_5^5 Odd-Power Verifier
# =============================================================================

def exact_bd_char_orbits_zpd(p: int, d: int) -> Dict[str, Any]:
    """
    Exact B_d (signed coordinate permutations, |B_d| = 2^d d!) character orbit ground truth
    on unrestricted Z_p^d (p in {5, 7}, d in {2, 3, 4, 5}) plus exact pure k_ne = 1 half-pair count:
      K_total(p, d) = (p^d - 3^d) // 2
      K_1(p, d)     = ((p - 3) // 2) * d * 3^{d - 1}
    Ground truth:
      - Z_5^4: 15 B_4 orbs (625 chars), K_total=272, K_1=108
      - Z_7^4: 35 B_4 orbs (2,401 chars: 1 DC + 14 Active_A4 [624] + 20 Z_Gal [1,776]), K_total=1,160, K_1=216
      - Z_5^5: 21 B_5 orbs (3,125 chars), K_total=1,441, K_1=405
      - Z_7^5: 56 B_5 orbs (16,807 chars: 1 DC + 20 Active_A5 [3,124] + 35 Z_Gal [13,682]), K_total=8,282, K_1=810
    """
    assert p in (5, 7) and d in (2, 3, 4, 5), f"Expected p in (5,7), d in (2..5), got p={p}, d={d}"
    max_lee = p // 2
    # Enumerate sorted Lee tuples of length d over {0..max_lee} directly (exact multinomial multiplicity!)
    fact = [math.factorial(k) for k in range(d + 1)]
    orbits: List[Dict[str, Any]] = []
    n_active_all = 0
    chars_active_all = 0
    n_active_n2_le_half = 0
    chars_active_n2_le_half = 0
    n_zgal = 0
    chars_zgal = 0

    for lee_rep in itertools.combinations_with_replacement(range(max_lee + 1), d):
        counts = [0] * (max_lee + 1)
        for v in lee_rep:
            counts[v] += 1
        perm_mult = fact[d]
        for c in counts:
            perm_mult //= fact[c]
        wtd = d - counts[0]
        sign_mult = 2 ** wtd
        mult = perm_mult * sign_mult
        n_max = counts[max_lee]
        n2 = counts[2] if p == 7 else 0
        is_dc = (wtd == 0)
        is_active = (not is_dc) and (n_max == 0)
        sector = "DC" if is_dc else (f"Active_A{d}" if is_active else "Z_Gal")
        if is_active:
            n_active_all += 1
            chars_active_all += mult
            if n2 <= (d // 2):
                n_active_n2_le_half += 1
                chars_active_n2_le_half += mult
        elif not is_dc:
            n_zgal += 1
            chars_zgal += mult
        orbits.append({
            "lee_rep": list(lee_rep),
            "mult": int(mult),
            "wt": int(wtd),
            "n2": int(n2),
            "sector": sector,
        })

    assert sum(o["mult"] for o in orbits) == p ** d
    k_tot = (p ** d - 3 ** d) // 2
    k_1 = ((p - 3) // 2) * d * (3 ** (d - 1))
    dim_ratio = float(k_1 + 1) / float(k_tot + 1)
    return {
        "p": p,
        "d": d,
        "N_vertices": p ** d,
        "B_d_order": (2 ** d) * fact[d],
        "n_bd_char_orbits": len(orbits),
        "n_active_orbits": n_active_all,
        "n_active_chars": chars_active_all,
        "n_active_n2_le_d_over_2_orbits": n_active_n2_le_half,
        "n_active_n2_le_d_over_2_chars": chars_active_n2_le_half,
        "n_zgal_orbits": n_zgal,
        "n_zgal_chars": chars_zgal,
        "K_total_half_pairs": int(k_tot),
        "K_1_kne1_half_pairs": int(k_1),
        "kne1_ram_reduction": round(1.0 / (dim_ratio ** 2), 2),
        "kne1_eigh_reduction": round(1.0 / (dim_ratio ** 3), 2),
        "orbits": orbits,
    }


def verify_unrestricted_bd_las2_certificate(
    p: int,
    d: int,
    primal_lb: float,
    poly_alpha_ub: Optional[float],
    box_las2_ub: Optional[float],
    min_eig_Z: float,
    s19_3_imag_err: float,
    box_bound_viol: float = 0.0,
    working_set_mib: Optional[float] = None,
    is_kne1_truncated: bool = True,
    claims_theta_without_g3: bool = False,
) -> Dict[str, Any]:
    """
    Wave 5 verifier for unrestricted B_d-symmetric Las_2^+(C_p^{box d}) (full or k_ne=1 truncated,
    d in {4, 5}, p in {5, 7}).
    Enforces:
      - Explicit separation of `poly_alpha_ub` (classical integer alpha) vs `box_las2_ub` (relaxed Las_2^+).
      - C_5^4 exact G1=25.000000 calibration on BOTH poly_alpha_ub and box_las2_ub.
      - C_5^5 Odd-Power Guard: Theta(C_5)^5 = 5^{5/2} = 55.901699 vs integer alpha(C_5^5) <= 55.
      - Strict UNRESTRICTED-SCOPE: NEVER claims Theta(C_7) without all-d G3 proof.
      - Automatic frontier breakthrough flags (C_7^4: <119 / <114 / <112 / <111.00; C_7^5: <399 / <392).
    """
    assert p in (5, 7) and d in (4, 5)
    th_p = SQRT5 if p == 5 else THETA_C7_EXACT
    th_pd = th_p ** d
    issues: List[str] = []
    notes: List[str] = []

    if claims_theta_without_g3:
        issues.append(
            f"UNRESTRICTED-SCOPE VIOLATION: Las_2^+(C_{p}^{d}) bounds alpha(C_{p}^{d}), NOT Theta(C_{p}) without all-d G3 proof"
        )
    if min_eig_Z < -1e-11:
        issues.append(f"Dual PSD violation: min_eig(Z) = {min_eig_Z:.3e} < 0")
    if s19_3_imag_err > 1e-10:
        issues.append(f"S19-3 reality violation: max_imag_err = {s19_3_imag_err:.3e} > 1e-10")
    if box_bound_viol > 1e-12:
        issues.append(f"Wave 2 Note 1 box bound violation: max(y_o - y_1) = {box_bound_viol:.3e} > 0")
    if working_set_mib is not None and working_set_mib > 1228.8:
        issues.append(f"Working set exceeds 1.2 GiB target: {working_set_mib:.2f} MiB")

    # Sanity check against known classical lower bounds
    known_alpha_lb = {
        (5, 4): 25.0,
        (5, 5): 50.0,  # I_5^2 x I_10^3 = 50 (strict lower bound on alpha(C_5^5))
        (7, 4): 108.0,
        (7, 5): 367.0,
    }[(p, d)]
    eff_lb = max(float(primal_lb), known_alpha_lb)

    finite_poly = poly_alpha_ub is not None and math.isfinite(poly_alpha_ub)
    finite_box = box_las2_ub is not None and math.isfinite(box_las2_ub)
    if finite_poly and float(poly_alpha_ub) < eff_lb - 1e-4:
        issues.append(f"Duality inversion on poly_alpha_ub: {poly_alpha_ub:.6f} < alpha_lb={eff_lb}")
    if finite_box and float(box_las2_ub) < eff_lb - 1e-4:
        issues.append(f"Duality inversion on box_las2_ub: {box_las2_ub:.6f} < alpha_lb={eff_lb}")

    g1_pass = True
    c5_pow5_odd_guard_triggered = False
    if p == 5 and d == 4:
        if (not finite_poly) or abs(float(poly_alpha_ub) - 25.0) > 1e-3:
            g1_pass = False
            issues.append(f"C_5^4 G1=25 calibration failed on poly_alpha_ub={poly_alpha_ub}")
        if finite_box and (float(box_las2_ub) < 25.0 - 1e-4 or float(box_las2_ub) > 25.05):
            g1_pass = False
            issues.append(f"C_5^4 G1=25 calibration failed on box_las2_ub={box_las2_ub}")
    elif p == 5 and d == 5:
        # Odd-power guard: alpha(C_5^5) <= 55 < 5^{5/2} = 55.901699 = Theta(C_5)^5
        if finite_poly and float(poly_alpha_ub) < THETA_C5_POW5 - 1e-4:
            c5_pow5_odd_guard_triggered = True
            notes.append(
                f"C5-POW5-ODD-GUARD: poly_alpha_ub={poly_alpha_ub:.6f} < 5^(5/2)={THETA_C5_POW5:.6f} "
                f"(valid for integer alpha(C_5^5) <= 55 ONLY; proves non-G3 for Theta without modification)"
            )
        if finite_box and float(box_las2_ub) < THETA_C5_POW5 - 1e-4:
            c5_pow5_odd_guard_triggered = True
            notes.append(
                f"C5-POW5-ODD-GUARD: box_las2_ub={box_las2_ub:.6f} < 5^(5/2)={THETA_C5_POW5:.6f} "
                f"(relaxed Las_2^+ already drops below Theta(C_5)^5 on odd power d=5!)"
            )

    best_ub_candidates = [float(x) for x in (poly_alpha_ub, box_las2_ub) if x is not None and math.isfinite(x)]
    best_ub = min(best_ub_candidates) if best_ub_candidates else None
    int_alpha_ub = int(math.floor(best_ub + 1e-9)) if best_ub is not None else None
    root_d_ub = (best_ub ** (1.0 / float(d))) if best_ub is not None else None

    frontier_flags: Dict[str, Any] = {}
    if p == 7 and d == 4 and best_ub is not None and len(issues) == 0:
        frontier_flags = {
            "beats_TH7_4_121_152": bool(best_ub < th_pd - 1e-4),
            "beats_wave4_sdp_119": bool(int_alpha_ub < 119),
            "beats_lean_114": bool(int_alpha_ub < 114),
            "beats_cpp_112_BREAKTHROUGH": bool(int_alpha_ub < 112),
            "beats_c7_3_root3_pow4_111_00": bool(best_ub < (3.2459 ** 4)),
            "both_poly_and_box_certified_below_TH7_4": bool(
                finite_poly and finite_box and float(poly_alpha_ub) < th_pd - 1e-4 and float(box_las2_ub) < th_pd - 1e-4
            ),
        }
    elif p == 7 and d == 5 and best_ub is not None and len(issues) == 0:
        frontier_flags = {
            "beats_TH7_5_401_943": bool(best_ub < th_pd - 1e-4),
            "beats_lean_399": bool(int_alpha_ub < 399),
            "beats_cpp_392_BREAKTHROUGH": bool(int_alpha_ub < 392),
            "both_poly_and_box_certified_below_TH7_5": bool(
                finite_poly and finite_box and float(poly_alpha_ub) < th_pd - 1e-4 and float(box_las2_ub) < th_pd - 1e-4
            ),
        }

    return {
        "p": p,
        "d": d,
        "N": p ** d,
        "is_kne1_truncated": bool(is_kne1_truncated),
        "primal_lb": float(primal_lb),
        "poly_alpha_ub": float(poly_alpha_ub) if finite_poly else None,
        "box_las2_ub": float(box_las2_ub) if finite_box else None,
        "best_integer_alpha_ub": int_alpha_ub,
        "root_d_best_ub": round(root_d_ub, 6) if root_d_ub is not None else None,
        "theta_p_d": round(th_pd, 6),
        "g1_calibration_pass": g1_pass,
        "c5_pow5_odd_guard_triggered": c5_pow5_odd_guard_triggered,
        "frontier_flags": frontier_flags,
        "scope_statement": f"Bounds alpha(C_{p}^{d}) ONLY (poly_alpha_ub: integer alpha; box_las2_ub: relaxed Las_2^+; NEVER Theta without G3)",
        "valid": len(issues) == 0,
        "issues": issues,
        "notes": notes,
    }


# =============================================================================
# Section 3: Exact Abelian Cayley Z_7^4 FFT Q(T_49) & C_7^6 >= 1,127 Verifier
# =============================================================================

def _nullspace_f7_parity_check(gen1: Sequence[int], gen2: Sequence[int]) -> Tuple[np.ndarray, np.ndarray]:
    """
    Given two linearly independent vectors gen1, gen2 in Z_7^6 spanning T_49 (|T_49| = 49),
    compute an exact 4 x 6 parity-check matrix P over F_7 (rank 4, P @ G.T == 0 mod 7)
    AND a 6 x 4 right-inverse R over F_7 (P @ R == I_4 mod 7), giving an exact isomorphism
    Z_7^6 / T_49 <-> Z_7^4.
    """
    G = np.array([list(gen1), list(gen2)], dtype=np.int64) % 7
    assert G.shape == (2, 6)
    M = G.copy()
    piv_cols: List[int] = []
    row = 0
    for col in range(6):
        piv = None
        for r in range(row, 2):
            if M[r, col] % 7 != 0:
                piv = r
                break
        if piv is None:
            continue
        if piv != row:
            M[[row, piv]] = M[[piv, row]]
        inv = pow(int(M[row, col]), -1, 7)
        M[row] = (M[row] * inv) % 7
        for r in range(2):
            if r != row and M[r, col] != 0:
                M[r] = (M[r] - M[r, col] * M[row]) % 7
        piv_cols.append(col)
        row += 1
        if row == 2:
            break
    assert len(piv_cols) == 2, f"Generators are linearly dependent over F_7: {gen1}, {gen2}"
    free_cols = [c for c in range(6) if c not in piv_cols]
    # Standard nullspace basis P (4 x 6): rows indexed by free_cols
    P = np.zeros((4, 6), dtype=np.int64)
    R = np.zeros((6, 4), dtype=np.int64)
    for i, fc in enumerate(free_cols):
        P[i, fc] = 1
        for r_idx, pc in enumerate(piv_cols):
            P[i, pc] = (-M[r_idx, fc]) % 7
        R[fc, i] = 1
    assert np.all((P @ G.T) % 7 == 0), "Parity-check P failed P @ G^T = 0 mod 7"
    assert np.all((P @ R) % 7 == np.eye(4, dtype=np.int64)), "Right-inverse R failed P @ R = I_4 mod 7"
    return P, R


def build_t49_quotient_cayley_z7_4(gen1: Sequence[int], gen2: Sequence[int]) -> Dict[str, Any]:
    """
    Build the exact abelian Cayley graph Q(T_49) = C_7^{box 6} / <gen1, gen2> on Z_7^4 (N = 2,401):
      - Checks |T_49| == 49 and strictly ZERO Lee-1 self-collisions (MS-W4-4 guard).
      - Computes exact 4 x 6 F_7 isomorphism P: Z_7^6 / T_49 -> Z_7^4.
      - Maps all 728 nonzero Lee-1 neighbors of 0 in C_7^6 to the exact Cayley connection set S in Z_7^4.
      - Computes exact 4D Radix-7 FFT spectrum and Hoffman bound in < 2 ms!
    """
    g1 = np.asarray(gen1, dtype=np.int64) % 7
    g2 = np.asarray(gen2, dtype=np.int64) % 7
    assert g1.shape == (6,) and g2.shape == (6,)

    # Enumerate all 49 subgroup elements & verify min-Lee >= 2 (zero Lee-1 collisions!)
    H_elems = np.array([((a * g1 + b * g2) % 7) for a in range(7) for b in range(7)], dtype=np.int64)
    unique_H = np.unique(H_elems, axis=0)
    if len(unique_H) != 49:
        return {"valid": False, "error": f"Subgroup order {len(unique_H)} != 49"}
    lee_H = np.minimum(unique_H, 7 - unique_H)
    linf_H = np.max(lee_H, axis=1)
    nz_linf = linf_H[linf_H > 0]
    min_lee_H = int(np.min(nz_linf))
    if min_lee_H <= 1:
        return {
            "valid": False,
            "ms_w4_4_self_colliding": True,
            "min_linf_lee_H": min_lee_H,
            "error": "MS-W4-4 AUTO-VETO: T_49 contains a Lee-1 nonzero vector (self-colliding, alpha = 0)",
        }

    P, R = _nullspace_f7_parity_check(g1, g2)
    # Map all 728 nonzero Lee-1 vectors in Z_7^6 through P into Z_7^4
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64) % 7
    nz_mask = np.any(offs != 0, axis=1)
    offs_nz = offs[nz_mask]  # (728, 6)
    imgs = (offs_nz @ P.T) % 7  # (728, 4)
    # Verify 0 is never hit (equivalent to zero Lee-1 collisions)
    assert not bool(np.any(np.all(imgs == 0, axis=1)))
    S_unique = np.unique(imgs, axis=0)  # (deg, 4)
    deg = int(len(S_unique))

    # Build 4D indicator array on (7, 7, 7, 7) and run exact 4D Radix-7 FFT
    ind = np.zeros((7, 7, 7, 7), dtype=np.float64)
    ind[S_unique[:, 0], S_unique[:, 1], S_unique[:, 2], S_unique[:, 3]] = 1.0
    spec = fftn(ind, workers=1)
    max_imag = float(np.max(np.abs(spec.imag)))
    assert max_imag < 1e-10, f"Non-symmetric Cayley set S: max_imag={max_imag}"
    eigs = spec.real
    lam_min = float(np.min(eigs))
    hoffman_M_ub = float(2401.0 / (1.0 - float(deg) / lam_min)) if lam_min < -1e-12 else 2401.0

    # Canonical half-edge pairs in S_unique (s < -s lex)
    pows4 = np.array([343, 49, 7, 1], dtype=np.int64)
    s_vids = S_unique @ pows4
    neg_vids = ((-S_unique) % 7) @ pows4
    half_S = S_unique[s_vids < neg_vids]
    assert len(half_S) * 2 == deg

    return {
        "valid": True,
        "gen1": g1.tolist(),
        "gen2": g2.tolist(),
        "H_order": 49,
        "N_quotient": 2401,
        "min_linf_lee_H": min_lee_H,
        "n_lee2_lattice_vectors": int(np.sum(nz_linf == 2)),
        "quotient_degree": deg,
        "n_half_edge_pairs": int(len(half_S)),
        "fft_lam_min": lam_min,
        "fft_max_imag": max_imag,
        "hoffman_M_ub": hoffman_M_ub,
        "parity_matrix_P": P.tolist(),
        "right_inverse_R": R.tolist(),
        "edge_half_pairs_z7_4": half_S.tolist(),
    }


def verify_t49_cayley_theta_prime_dual_fft(
    gen1: Sequence[int],
    gen2: Sequence[int],
    edge_half_pairs: Sequence[Sequence[int]],
    d_edges: Sequence[float],
    nonedge_half_pairs: Optional[Sequence[Sequence[int]]] = None,
    d_nonedges: Optional[Sequence[float]] = None,
    d0: float = 1.0,
) -> Dict[str, Any]:
    """
    Zero-solver-trust 4D Radix-7 FFT verifier for a Lovasz theta or Schrijver theta' dual
    certificate on Q(T_49) = C_7^{box 6} / <gen1, gen2> (abelian Cayley graph on Z_7^4):
      - Rebuilds exact Cayley edge set S from (gen1, gen2) directly (ignoring untrusted edge labels).
      - Verifies every supplied edge pair is in S, every non-edge pair is NOT in S and != 0,
        and every d_nonedges <= 0 (Schrijver feasibility).
      - Evaluates exact 4D Radix-7 FFT over all 2,401 characters of Z_7^4, verifying min_chi > 0.
      - Certifies alpha(Q(T_49)) <= 2401 / hat(d)(0). If < 23.0, instantly certifies alpha(Q) <= 22!
    """
    q = build_t49_quotient_cayley_z7_4(gen1, gen2)
    if not q["valid"]:
        return {"valid": False, "error": q.get("error", "Invalid T_49 subgroup")}

    pows4 = np.array([343, 49, 7, 1], dtype=np.int64)
    half_S = np.asarray(q["edge_half_pairs_z7_4"], dtype=np.int64)
    S_set = set((half_S @ pows4).tolist()) | set((((-half_S) % 7) @ pows4).tolist())

    E = np.asarray(edge_half_pairs, dtype=np.int64) % 7
    d_e = np.asarray(d_edges, dtype=np.float64)
    if len(E) != len(d_e):
        return {"valid": False, "error": "edge_half_pairs / d_edges length mismatch"}
    for row in E:
        v = int(row @ pows4)
        if v not in S_set:
            return {"valid": False, "error": f"Supplied edge {row.tolist()} is NOT in Q(T_49) edge set S!"}

    grid = np.zeros((7, 7, 7, 7), dtype=np.float64)
    grid[0, 0, 0, 0] = float(d0)
    for row, w in zip(E, d_e):
        r0, r1, r2, r3 = int(row[0]), int(row[1]), int(row[2]), int(row[3])
        n0, n1, n2, n3 = (-r0) % 7, (-r1) % 7, (-r2) % 7, (-r3) % 7
        grid[r0, r1, r2, r3] += float(w)
        grid[n0, n1, n2, n3] += float(w)

    bound_kind = "lovasz_theta"
    if nonedge_half_pairs is not None and len(nonedge_half_pairs) > 0:
        NE = np.asarray(nonedge_half_pairs, dtype=np.int64) % 7
        d_ne = np.asarray(d_nonedges, dtype=np.float64)
        if len(NE) != len(d_ne):
            return {"valid": False, "error": "nonedge_half_pairs / d_nonedges length mismatch"}
        if float(np.max(d_ne)) > 1e-12:
            return {"valid": False, "error": f"Positive non-edge weight {float(np.max(d_ne)):.3e} violates Schrijver d_NE <= 0"}
        for row, w in zip(NE, d_ne):
            v = int(row @ pows4)
            if v == 0 or v in S_set:
                return {"valid": False, "error": f"Supplied non-edge {row.tolist()} is 0 or an edge of Q(T_49)!"}
            r0, r1, r2, r3 = int(row[0]), int(row[1]), int(row[2]), int(row[3])
            n0, n1, n2, n3 = (-r0) % 7, (-r1) % 7, (-r2) % 7, (-r3) % 7
            grid[r0, r1, r2, r3] += float(w)
            grid[n0, n1, n2, n3] += float(w)
        bound_kind = "schrijver_theta_prime"

    spec = fftn(grid, workers=1)
    max_imag = float(np.max(np.abs(spec.imag)))
    re = spec.real
    dc_val = float(re[0, 0, 0, 0])
    min_char = float(np.min(re))
    valid = bool(min_char > 0.0 and dc_val > 0.0 and max_imag < 1e-9)
    alpha_ub = (2401.0 / dc_val) if valid else float("inf")
    return {
        "valid": valid,
        "bound_kind": bound_kind,
        "quotient_degree": q["quotient_degree"],
        "dc_val": dc_val,
        "min_char_val": min_char,
        "max_imag_err": max_imag,
        "alpha_Q_ub": alpha_ub,
        "certifies_alpha_Q_le_22": bool(valid and alpha_ub < 23.0 - 1e-9),
        "certifies_lifted_size_le_1078": bool(valid and alpha_ub < 23.0 - 1e-9),
    }


def verify_t49_lifted_c7_6_witness(
    gen1: Sequence[int],
    gen2: Sequence[int],
    coset_reps: Sequence[Sequence[int]],
    reps_are_z7_4: bool = False,
    label: str = "T49_lifted_C7_6",
) -> Dict[str, Any]:
    """
    Zero-float exact C_7^{box 6} verification of a T_49-invariant lifted independent set
    of size |I| = 49 * M (checking M >= 23 -> |I| >= 1,127 > 1,109 frontier breakthrough!).
    Also computes exact max_5d_width2_slice (verifying < 359 non-peeling!).
    """
    q = build_t49_quotient_cayley_z7_4(gen1, gen2)
    if not q["valid"]:
        return {"valid": False, "error": q.get("error", "Invalid T_49")}

    g1 = np.asarray(gen1, dtype=np.int64) % 7
    g2 = np.asarray(gen2, dtype=np.int64) % 7
    H_elems = np.array([((a * g1 + b * g2) % 7) for a in range(7) for b in range(7)], dtype=np.int64)

    reps_arr = np.asarray(coset_reps, dtype=np.int64) % 7
    if reps_are_z7_4:
        assert reps_arr.shape[1] == 4
        R = np.asarray(q["right_inverse_R"], dtype=np.int64)
        reps_6 = (reps_arr @ R.T) % 7
    else:
        assert reps_arr.shape[1] == 6
        reps_6 = reps_arr

    M = len(reps_6)
    lifted = ((reps_6[:, None, :] + H_elems[None, :, :]) % 7).reshape(-1, 6)
    base = verify_c7_witness_zero_float(lifted)
    valid = bool(base.get("zero_edge_valid", base.get("valid", False)) and len(lifted) == 49 * M)

    # Exact max 5D width-2 slice count across all 6 axes and 7 consecutive pairs {a, a+1}
    max_5d_w2 = 0
    if valid:
        for ax in range(6):
            counts_ax = np.bincount(lifted[:, ax], minlength=7)
            for a in range(7):
                s2 = int(counts_ax[a] + counts_ax[(a + 1) % 7])
                if s2 > max_5d_w2:
                    max_5d_w2 = s2

    size = len(lifted)
    rate = float(size) ** (1.0 / 6.0) if size > 0 else 0.0
    breaks_1109 = bool(valid and size > ALPHA_C7_FRONTIER[6])
    return {
        "label": label,
        "valid": valid,
        "M_cosets": int(M),
        "H_order": 49,
        "lifted_size": int(size),
        "rate_c7_6": round(rate, 8),
        "max_5d_width2_slice": int(max_5d_w2),
        "is_non_peeling_lt_359": bool(valid and max_5d_w2 < 359),
        "breaks_d6_frontier_1109_BREAKTHROUGH": breaks_1109,
        "breaks_wave25_global_lb": bool(valid and rate > WAVE25_C7_LB + 1e-12),
        "zero_float_audit": base,
    }


# =============================================================================
# Section 4: G3 Strong-Product Submultiplicativity Gate
# =============================================================================

def audit_g3_strong_product_values(
    name: str,
    values: Dict[str, float],
    tol: float = 1e-4,
) -> Dict[str, Any]:
    """
    Audit a candidate functional Phi on canonical strong-product pairs for G3 submultiplicativity,
    alpha soundness, G1 C_5 calibration, and W32.3 circular lock.

    Expected keys in `values` (all optional; every supplied pair is strictly audited):
      Single/base graphs: "C5", "C7", "C7_compl"
      Products: "C5_sq", "C7_x_C5", "C7_sq", "C7_pow4", "C7_x_C7_compl", "C5_pow4", "C5_pow5"
    """
    known_alpha_min = {
        "C5": 2.0,
        "C5_sq": 5.0,
        "C5_pow4": 25.0,
        "C5_pow5": 50.0,
        "C7": 3.0,
        "C7_x_C5": 7.0,   # alpha(C_7 box C_5) >= 7 (in fact 7; Lovasz = 7.4185)
        "C7_sq": 10.0,
        "C7_pow4": 108.0,
        "C7_compl": 2.0,
        "C7_x_C7_compl": 7.0,
    }
    known_theta_min = {
        "C5": SQRT5,
        "C5_sq": 5.0,
        "C5_pow4": 25.0,
        "C5_pow5": THETA_C5_POW5,
        "C7": WAVE25_C7_LB,
        "C7_sq": WAVE25_C7_LB ** 2,
        "C7_pow4": WAVE25_C7_LB ** 4,
    }

    alpha_failures: List[str] = []
    theta_g1_failures: List[str] = []
    g3_checks: List[Dict[str, Any]] = []
    g3_failures: List[str] = []

    for g, val in values.items():
        if g in known_alpha_min and val < known_alpha_min[g] - tol:
            alpha_failures.append(f"{g}: {val:.6f} < alpha={known_alpha_min[g]:.6f}")
        if g in known_theta_min and val < known_theta_min[g] - tol:
            theta_g1_failures.append(f"{g}: {val:.6f} < Theta_lb={known_theta_min[g]:.6f}")

    # Exact strong-product pairs (G, H, G box H)
    pair_specs = [
        ("C5", "C5", "C5_sq"),
        ("C7", "C5", "C7_x_C5"),
        ("C7", "C7", "C7_sq"),
        ("C7_sq", "C7_sq", "C7_pow4"),
        ("C5_sq", "C5_sq", "C5_pow4"),
        ("C7", "C7_compl", "C7_x_C7_compl"),
    ]
    for g1, g2, gprod in pair_specs:
        if g1 in values and g2 in values and gprod in values:
            lhs = float(values[gprod])
            rhs = float(values[g1]) * float(values[g2])
            ok = bool(lhs <= rhs + tol)
            rec = {
                "pair": f"{g1} box {g2}",
                "phi_prod": round(lhs, 6),
                "phi_g1_times_phi_g2": round(rhs, 6),
                "ratio_prod_over_factors": round(lhs / max(rhs, 1e-12), 6),
                "g3_submult_pass": ok,
            }
            g3_checks.append(rec)
            if not ok:
                g3_failures.append(
                    f"G3 VIOLATION on {g1} box {g2}: Phi({gprod})={lhs:.6f} > Phi({g1})*Phi({g2})={rhs:.6f}"
                )

    # Automatic sqrt(108) barrier diagnostic on C_7^2:
    c7_sq_sub_sqrt108 = bool("C7_sq" in values and float(values["C7_sq"]) < SQRT_ALPHA_C7_4 - tol)
    if c7_sq_sub_sqrt108:
        g3_failures.append(
            f"AUTOMATIC G3 OBSTRUCTION: Phi(C_7^2)={values['C7_sq']:.6f} < sqrt(108)={SQRT_ALPHA_C7_4:.6f} "
            f"=> Phi(C_7^2)^2 = {values['C7_sq']**2:.4f} < 108 = alpha(C_7^4)!"
        )

    # W32.3 circular lock check on C_7 * C_7^c >= 7
    w32_3_ok = True
    if "C7" in values and "C7_compl" in values:
        prod_cc = float(values["C7"]) * float(values["C7_compl"])
        if prod_cc < 7.0 - tol:
            w32_3_ok = False
            g3_failures.append(f"W32.3 CIRCULAR LOCK FAIL: Phi(C_7)*Phi(C_7^c) = {prod_cc:.6f} < 7.0")

    g3_all_pass = bool(len(g3_failures) == 0 and len(alpha_failures) == 0 and len(theta_g1_failures) == 0 and w32_3_ok)
    beats_th7 = bool(g3_all_pass and "C7" in values and float(values["C7"]) < THETA_C7_EXACT - 1e-6)
    return {
        "name": name,
        "g3_all_pass": g3_all_pass,
        "beats_TH7_globally_BREAKTHROUGH": beats_th7,
        "c7_sq_below_sqrt108_automatic_g3_fail": c7_sq_sub_sqrt108,
        "w32_3_circular_lock_pass": w32_3_ok,
        "g3_pair_checks": g3_checks,
        "g3_failures": g3_failures,
        "alpha_failures": alpha_failures,
        "theta_g1_failures": theta_g1_failures,
    }


# =============================================================================
# Self-Test (Runs under exact 1T / 2 GiB prlimit / -B -u -W error)
# =============================================================================

def _self_test() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("referee_audit_kit_w5.py — Wave 5 29-Seal Hard Veto & Live Audit Kit Self-Test")
    print("=" * 78)

    # 1. Verify all 29 Master Seals + Wave 5 auto-veto triggers
    ms_keys = [
        k for k in MASTER_SEALS_W5
        if k.startswith("MS-W1-") or k.startswith("MS-W2-") or k.startswith("MS-W3-") or k.startswith("MS-W4-")
    ]
    assert len(ms_keys) == 29, f"Expected 29 Master Seals, got {len(ms_keys)}"
    ok = check_master_seal_triggers_w5({"uses_retired_seal": []})
    assert ok["passed"], ok
    bad = check_master_seal_triggers_w5({
        "uses_retired_seal": ["MS-W4-1", "MS-W4-6"],
        "uses_heuristic_delta_g_probe": True,
        "uses_global_unpinned_continuous_torus": True,
        "uses_local_cavity_lns_k_le_56": True,
        "uses_naive_oc5_carving": True,
        "uses_standalone_n2_0_or_rank_le_4_las2": True,
        "conflates_poly_alpha_ub_with_box_las2_ub": True,
        "claims_unrestricted_las2_bounds_theta_without_g3": True,
    })
    assert (not bad["passed"]) and len(bad["violations"]) >= 9
    print(f"[OK] 29-Seal Enforcement (MS-W1..W4 + FIXED-ITER-W5 + C5-POW5-ODD-GUARD): {len(bad['violations'])} violations caught")

    # 2. Exact B_4 & B_5 character orbits + K_1(p, d) ground truth
    b4_5 = exact_bd_char_orbits_zpd(5, 4)
    b4_7 = exact_bd_char_orbits_zpd(7, 4)
    b5_5 = exact_bd_char_orbits_zpd(5, 5)
    b5_7 = exact_bd_char_orbits_zpd(7, 5)
    assert b4_5["n_bd_char_orbits"] == 15 and b4_5["K_1_kne1_half_pairs"] == 108
    assert b4_7["n_bd_char_orbits"] == 35 and b4_7["n_active_orbits"] == 14 and b4_7["K_1_kne1_half_pairs"] == 216
    assert b5_5["n_bd_char_orbits"] == 21 and b5_5["K_1_kne1_half_pairs"] == 405
    assert b5_7["n_bd_char_orbits"] == 56 and b5_7["n_active_orbits"] == 20 and b5_7["K_1_kne1_half_pairs"] == 810
    print(
        f"[OK] Exact B_4/B_5 Orbits & K_1: Z_7^4={b4_7['n_bd_char_orbits']} orbs (K_1={b4_7['K_1_kne1_half_pairs']}/{b4_7['K_total_half_pairs']}, "
        f"{b4_7['kne1_eigh_reduction']}x eigh) | Z_7^5={b5_7['n_bd_char_orbits']} orbs (K_1={b5_7['K_1_kne1_half_pairs']}/{b5_7['K_total_half_pairs']}, "
        f"{b5_7['kne1_eigh_reduction']}x eigh)"
    )

    # 3. Unrestricted B_4/B_5 verifier + C_5^5 Odd-Power Guard
    v4_c5 = verify_unrestricted_bd_las2_certificate(5, 4, 25.0, 25.000199, 25.017272, 0.0, 2.3e-13, 0.0, 18.42)
    assert v4_c5["valid"] and v4_c5["g1_calibration_pass"]
    v4_c7 = verify_unrestricted_bd_las2_certificate(7, 4, 108.0, 119.936895, None, 0.0, 2.8e-12, 0.0, 345.62)
    assert v4_c7["valid"] and v4_c7["frontier_flags"]["beats_TH7_4_121_152"] and v4_c7["best_integer_alpha_ub"] == 119
    v5_c5 = verify_unrestricted_bd_las2_certificate(5, 5, 50.0, 55.0, 55.9017, 0.0, 1e-13, 0.0, 120.0)
    assert v5_c5["valid"] and v5_c5["c5_pow5_odd_guard_triggered"]
    v4_bad = verify_unrestricted_bd_las2_certificate(7, 4, 108.0, 115.0, 115.0, 0.0, 1e-13, 0.0, 50.0, claims_theta_without_g3=True)
    assert not v4_bad["valid"]
    print("[OK] Unrestricted B_4/B_5 Certificate Verifier + C_5^5 Odd-Power Guard verified")

    # 4. Exact Abelian Cayley Z_7^4 FFT Q(T_49) Builder + Dual FFT Verifier + Lifted C_7^6 Witness Verifier
    # Test on Plane 3's Wave 4 T49_R213 lattice: g1=[2,1,1,2,6,2], g2=[1,6,1,0,5,1]
    q_r213 = build_t49_quotient_cayley_z7_4([2, 1, 1, 2, 6, 2], [1, 6, 1, 0, 5, 1])
    assert q_r213["valid"] and q_r213["quotient_degree"] == 600 and q_r213["n_lee2_lattice_vectors"] == 10
    # Verify uniform Hoffman dual via 4D FFT!
    alpha_hoff = -1.0 / q_r213["fft_lam_min"] * (1.0 - 1e-9)
    half_S = q_r213["edge_half_pairs_z7_4"]
    dv = verify_t49_cayley_theta_prime_dual_fft([2, 1, 1, 2, 6, 2], [1, 6, 1, 0, 5, 1], half_S, [alpha_hoff] * len(half_S))
    assert dv["valid"] and abs(dv["alpha_Q_ub"] - q_r213["hoffman_M_ub"]) < 1e-4
    # Verify self-colliding T_49 auto-veto (MS-W4-4)
    q_bad = build_t49_quotient_cayley_z7_4([1, 1, 0, 0, 0, 0], [0, 0, 2, 0, 0, 0])
    assert (not q_bad["valid"]) and q_bad.get("ms_w4_4_self_colliding", False)
    # Verify trivial M=1 lifted witness (49 words in C_7^6)
    lw = verify_t49_lifted_c7_6_witness([2, 1, 1, 2, 6, 2], [1, 6, 1, 0, 5, 1], [[0, 0, 0, 0, 0, 0]])
    assert lw["valid"] and lw["lifted_size"] == 49
    print(
        f"[OK] Exact Z_7^4 Cayley FFT Q(T49_R213): deg={q_r213['quotient_degree']}, "
        f"lam_min={q_r213['fft_lam_min']:.4f}, Hoffman_M={q_r213['hoffman_M_ub']:.3f}, "
        f"FFT_dual_verify={dv['valid']}, MS-W4-4 self-collision veto=PASS"
    )

    # 5. G3 Strong-Product Submultiplicativity Gate
    g3_lov = audit_g3_strong_product_values("Lovasz_theta_control", {
        "C5": SQRT5, "C5_sq": 5.0, "C7": THETA_C7_EXACT, "C7_sq": THETA_C7_EXACT ** 2,
        "C7_pow4": THETA_C7_EXACT ** 4, "C7_x_C5": THETA_C7_EXACT * SQRT5,
        "C7_compl": THETA_C7_COMPL_EXACT, "C7_x_C7_compl": 7.0,
    })
    assert g3_lov["g3_all_pass"] and (not g3_lov["beats_TH7_globally_BREAKTHROUGH"])
    g3_kne1 = audit_g3_strong_product_values("Bare_kne1_Las2_C7sq_demo", {
        "C5": SQRT5, "C5_sq": 5.0, "C7": THETA_C7_EXACT, "C7_sq": 10.060376, "C7_pow4": 115.0,
    })
    assert (not g3_kne1["g3_all_pass"]) and g3_kne1["c7_sq_below_sqrt108_automatic_g3_fail"]
    print(
        f"[OK] G3 Strong-Product Gate: Lovasz_theta=PASS, Bare_kne1(10.0604 < sqrt(108))="
        f"AUTOMATIC_G3_FAIL ({len(g3_kne1['g3_failures'])} violations caught)"
    )

    print(f"All referee_audit_kit_w5.py self-tests passed in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    _self_test()
