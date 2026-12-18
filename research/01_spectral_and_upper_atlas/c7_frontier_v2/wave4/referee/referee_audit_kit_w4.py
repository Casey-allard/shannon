#!/usr/bin/env python3
"""
referee_audit_kit_w4.py — Wave 4 Cross-Cutting Hard Veto & Live Handoff Audit Kit
for @adversarial-referee (/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/referee/).

Wraps and extends wave3/referee/referee_audit_kit_w3.py (read-only) with ALL 6 Wave 4 gates:
  1. Complete 21-Seal Master Enforcement Registry (MS-W1-1..6 + MS-W2-1..8 + MS-W3-1..7 +
     FIXED-ITER-W4 + ZERO-TIMING-KEYS + QUOTIENT-SCOPE + UNRESTRICTED-SCOPE).
  2. FIXED-ITER-W4 Static AST Hygiene + Zero-Timing-Key Deterministic JSON Checker
     (0 diffs across ALL keys — no elapsed_s / solve_s / stage1_s / timestamps / RSS in JSONs).
  3. Unrestricted B_4-Symmetric C_7^{box 4} (2,401 verts) Las_2^+ Certificate & Exact B_4 Orbit
     Ground-Truth Verifier + G1 = 25.000000 (C_5^{box 4}) Calibration Check (strictly enforcing
     that unrestricted Las_2^+(C_7^4) bounds alpha(C_7^4), NOT automatically Theta(C_7) without G3).
  4. Centered W2-19 / k_ne >= 2 Full-7^d-FFT Linear Code Verifier (alpha(G_U) <= theta'(G_U)).
  5. De Novo Q_0 > 0 circ7m(2) Zero-Float Lean Quotient (u // 2^k mod 7) + Exact C_7^{4,5} Q_0
     Exhaustive Counter + Level-1 theta_+ Anti-Mirage & C_7^6 > 1,109 Verifier.
  6. SC1–SC3 Signed/Complex Functional Gate (G1 + 24g + 28p + W32.3 / W32.5(a)).

Strictly read-only outside /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/referee/.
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
import re
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from scipy.fft import fftn

WAVE3_REFEREE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/referee")
if str(WAVE3_REFEREE_DIR) not in sys.path:
    sys.path.insert(0, str(WAVE3_REFEREE_DIR))

import referee_audit_kit_w3 as rak3  # noqa: E402

# Re-export authoritative constants & Wave 1/2/3 verifiers
WAVE25_C7_LB: float = rak3.WAVE25_C7_LB
H7_C7_LB: float = rak3.H7_C7_LB
W2_HEADROOM_TARGET: float = rak3.W2_HEADROOM_TARGET
LEAN_C7C_LB: float = rak3.LEAN_C7C_LB
THETA_C7_EXACT: float = rak3.THETA_C7_EXACT
THETA_C7_COMPL_EXACT: float = rak3.THETA_C7_COMPL_EXACT
THETA_K12_5_COMPL_EXACT: float = rak3.THETA_K12_5_COMPL_EXACT
C7_CRIT_12_5: float = rak3.C7_CRIT_12_5
SQRT5: float = rak3.SQRT5
ALPHA_C7_FRONTIER: Dict[int, int] = dict(rak3.ALPHA_C7_FRONTIER)

audit_upper_functional_full = rak3.audit_upper_functional_full
build_calibration_codes = rak3.build_calibration_codes
verify_c7_witness_zero_float = rak3.verify_c7_witness_zero_float
verify_continuous_torus_snap_exact = rak3.verify_continuous_torus_snap_exact
verify_weighted_sep_graph_theta_plus = rak3.verify_weighted_sep_graph_theta_plus
verify_circ7m_witness_zero_float = rak3.verify_circ7m_witness_zero_float
crt_decode_to_circ7m = rak3.crt_decode_to_circ7m
circ7m_to_crt = rak3.circ7m_to_crt
pregate_separation_algebra = rak3.pregate_separation_algebra
audit_torus_chamber_move = rak3.audit_torus_chamber_move
audit_hub_star_chamber_move = rak3.audit_hub_star_chamber_move
audit_spinor_lns_move_circ7m = rak3.audit_spinor_lns_move_circ7m
audit_lp_cone_direction = rak3.audit_lp_cone_direction
audit_worker_script = rak3.audit_worker_script
audit_script_determinism_and_hygiene = rak3.audit_script_determinism_and_hygiene
build_shift_quotient_graph = rak3.build_shift_quotient_graph
verify_shift_quotient_witness = rak3.verify_shift_quotient_witness
compare_json_math = rak3.compare_json_math


# =============================================================================
# Section 1: Complete Wave 4 21-Seal Enforcement Registry (MS-W1..W3)
# =============================================================================

MASTER_SEALS_W4: Dict[str, str] = {
    **rak3.MASTER_SEALS_W3,
    "MS-W3-1": "Uniform ambient-type low-weight (k_ne=1, wt<=7) G66(b) bulk non-edge damping (0/4 improve; unif_z >= +0.970 on 7/7 codes) AND k_ne=1, wt<=7 alone at Lovasz-saturated kappa=0.25 corners (min_dir = -3.57/-3.25). Permanently retired.",
    "MS-W3-2": "Standalone low-rank (rank <= 3) quartic Q_idem / (f, g_Z) SOS upper bounds (0.0% Lovasz break even on C_7^2; 4.84%-5.02% dual trace capture on Q_343; raw Q_idem decays as (5/7)^d under Rule #1). Permanently retired.",
    "MS-W3-3": "ALL (5,3) multi-box averaged and 2-origin overlapping Lovasz-projection local-load bounds (constructively falsified 5/5 by zero-edge 1T CP-SAT integer IS in C_7^5: 11.567..52.126 >> 11.0069; extends MS-W1-5). Permanently retired.",
    "MS-W3-4": "Constant-weight wt <= d-2 Las_2^+ duals through d=4 shift quotients (zero-solver-trust PD primal certifies 20.000000 <= Las_2^(+, wt_4<=2+box)(Q_343^(1)) <= 22.733873 >> 17.307456; extends MS-W2-2). Any d-dim Las_2^+ dual MUST retain wt >= d-1.",
    "MS-W3-5": "Mesoscopic |S| <= 40 local chamber cuts (frozen, winding-chain, and marginal exterior slack-corridor; 14/14 d=6,7,8 cuts globally certified r_global=0.8750, lazy=+0, incl. d7 exterior-correlation wall; extends MS-W2-6/W2-8). Permanently retired.",
    "MS-W3-6": "K <= 64 multi-fiber and rigid-core circ7m(2)/(4) LNS cavity repacks around 1109/3686/12127 cores (31/31 delta=0, Q_0=0 Lean-verified; 0/64 movable total crystalline freeze of d=8 rigid core; extends MS-W2-7). Permanently retired.",
    "MS-W3-7": "Non-conic/non-fitting/non-cover obstructions C1-C5 (unshifted l_p->l_q >= |V|, odd-cycle CG-1 LP, Gurvits-Sinkhorn polarity split, 3-clique Renyi, and ALL zerosumfree semiring ranks over B, R_+, T collapsing identically to chi_bar / chi_bar_f). Permanently retired.",
    "FIXED-ITER-W4": "Zero wall-clock stopping (time_cap_s, elapsed >=) AND zero volatile timing/telemetry keys inside deterministic result JSON files (0 diffs across ALL JSON keys).",
    "UNRESTRICTED-SCOPE": "Unrestricted Las_2^+(C_7^4) bounds alpha(C_7^{box 4}) ONLY; NEVER claimed as an upper bound on Theta(C_7) without an all-d G3 submultiplicativity proof.",
}

_SEALED_EXOTIC_KEYWORDS = (
    "minrk_f",
    "haemers_minrank",
    "xi_c",
    "xi_h",
    "npa_1_ab",
    "npa-(1+ab)",
    "theta_ea_single",
    "o_n_invariant_scalar",
    "zerosumfree",
    "boolean_semiring",
    "tropical_semiring",
)


def check_master_seal_triggers_w4(metadata: Dict[str, Any]) -> Dict[str, Any]:
    """Screen a Wave 4 hypothesis/handoff metadata dict against all 21 Master Seals & Wave 4 rules."""
    base = rak3.check_master_seal_triggers_w3(metadata)
    violations: List[str] = list(base["violations"])

    # Also catch any MS-W3-* listed in uses_retired_seal
    for s in metadata.get("uses_retired_seal", []):
        if str(s).startswith("MS-W3-") and f"AUTO-VETO: relies on retired Master Seal {s}" not in " | ".join(violations):
            violations.append(f"AUTO-VETO: relies on retired Master Seal {s} ({MASTER_SEALS_W4.get(str(s), '')[:80]})")

    if metadata.get("uses_timing_keys_in_json", False):
        violations.append("AUTO-VETO (FIXED-ITER-W4): volatile timing/telemetry keys forbidden inside deterministic result JSONs")
    if metadata.get("perturbs_crystallized_cores", False):
        violations.append("AUTO-VETO (MS-W3-5/6): perturbations around crystallized 367/1109/3686/12127 cores are permanently sealed")
    if metadata.get("uses_h844_crt_subgroup", False):
        violations.append("AUTO-VETO (MS-W2-6): H[8,4,4]-invariant CRT subgroups are permanently sealed")
    if metadata.get("uses_wt_le_d_minus_2_las2", False):
        violations.append("AUTO-VETO (MS-W3-4): wt <= d-2 Las_2^+ duals are permanently sealed")
    if metadata.get("uses_standalone_rank_le_3_qidem", False):
        violations.append("AUTO-VETO (MS-W3-2): standalone rank <= 3 Q_idem / (f, g_Z) SOS UBs are permanently sealed")
    if metadata.get("uses_multibox_5_3", False):
        violations.append("AUTO-VETO (MS-W3-3): ALL (5,3) multi-box and 2-origin overlapping local-load bounds are permanently sealed")
    if metadata.get("uses_uniform_kne1_g66b", False) or metadata.get("uses_kne1_only_at_sat_kappa025", False):
        violations.append("AUTO-VETO (MS-W3-1): uniform ambient k_ne=1, wt<=7 G66(b) and k_ne=1 alone at sat kappa=0.25 are sealed")
    if metadata.get("uses_zerosumfree_semiring", False):
        violations.append("AUTO-VETO (MS-W3-7): zerosumfree semirings {B, R_+, T} and C1-C5 are permanently sealed")
    if metadata.get("uses_sealed_exotic_family", False):
        violations.append("AUTO-VETO (P4-H2.v3): sealed minrk_F / xi_C / xi_H / NPA-(1+AB) / single-party Theta_EA / O(N)-scalar cones")
    if metadata.get("claims_unrestricted_las2_c74_bounds_theta_without_g3", False):
        violations.append("AUTO-VETO (UNRESTRICTED-SCOPE): unrestricted Las_2^+(C_7^4) bounds alpha(C_7^4), NOT Theta(C_7) without G3")

    fam_name = str(metadata.get("exotic_family_name", "")).lower()
    for kw in _SEALED_EXOTIC_KEYWORDS:
        if kw in fam_name:
            violations.append(f"AUTO-VETO (MS-W3-7 / Sealed Exotic): family {fam_name!r} matches sealed keyword {kw!r}")

    return {"passed": len(violations) == 0, "violations": violations}


# =============================================================================
# Section 2: FIXED-ITER-W4 Zero-Timing-Key & Exact Strict JSON Reproducibility
# =============================================================================

_VOLATILE_TIMING_KEYS = {
    "elapsed_s",
    "elapsed_total_s",
    "solve_s",
    "setup_s",
    "time_s",
    "runtime_s",
    "wall_s",
    "stage1_s",
    "stage2_s",
    "cpsat_solve_s",
    "timestamp",
    "created_at",
    "run_time",
    "wall_time_s",
}

_VOLATILE_TIMING_SUFFIXES = (
    "_elapsed_s",
    "_solve_s",
    "_setup_s",
    "_time_s",
    "_wall_s",
    "_timestamp",
)

_VOLATILE_MEM_KEYS = {
    "peak_rss_mib",
    "peak_vm_mib",
    "vmhwm",
    "vmpeak",
    "memory_mib",
    "rss_mib",
    "vm_mib",
}


def audit_json_zero_timing_keys(
    json_or_path: Union[str, Path, Dict[str, Any], List[Any]],
    flag_volatile_mem_keys: bool = True,
) -> Dict[str, Any]:
    """
    Enforce Wave 4 Rule #3 (FIXED-ITER-W4):
      ZERO volatile timing keys (elapsed_s, solve_s, stage1_s, stage2_s, timestamps, etc.)
      inside deterministic result JSON files (print timing/RSS to stdout or report.md only).
    Note: Deterministic algorithmic fields like `working_set_mib` (computed purely from array
    dimensions) and `max_deterministic_time` (input budget) are ALLOWED.
    """
    if isinstance(json_or_path, (str, Path)):
        p = Path(json_or_path)
        data = json.loads(p.read_text(encoding="utf-8"))
        src_name = str(p)
    else:
        data = json_or_path
        src_name = "<in-memory>"

    timing_hits: List[str] = []
    mem_hits: List[str] = []

    def walk(obj: Any, path: str) -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                kl = str(k).lower()
                child_path = f"{path}.{k}"
                if kl in _VOLATILE_TIMING_KEYS or any(kl.endswith(sfx) for sfx in _VOLATILE_TIMING_SUFFIXES):
                    # Allow explicit deterministic budget names
                    if "deterministic" not in kl and "budget" not in kl:
                        timing_hits.append(child_path)
                elif flag_volatile_mem_keys and kl in _VOLATILE_MEM_KEYS:
                    mem_hits.append(child_path)
                walk(v, child_path)
        elif isinstance(obj, list):
            for idx, v in enumerate(obj):
                walk(v, f"{path}[{idx}]")

    walk(data, "$")
    return {
        "source": src_name,
        "zero_timing_keys_passed": len(timing_hits) == 0,
        "zero_volatile_keys_passed": len(timing_hits) == 0 and len(mem_hits) == 0,
        "timing_key_violations": timing_hits,
        "volatile_mem_key_violations": mem_hits,
    }


def compare_json_exact_strict(
    old_obj: Any,
    new_obj: Any,
    rtol: float = 1e-9,
    atol: float = 1e-9,
) -> Tuple[float, List[str]]:
    """
    Wave 4 strict JSON reproducibility check across ALL keys (ZERO ignored keys!).
    Returns (max_abs_diff, list_of_mismatches).
    """
    max_diff = 0.0
    mismatches: List[str] = []

    def rec(a: Any, b: Any, path: str) -> None:
        nonlocal max_diff
        if type(a) is bool or type(b) is bool:
            if a != b:
                mismatches.append(f"{path}: {a!r} != {b!r}")
            return
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            fa, fb = float(a), float(b)
            if math.isnan(fa) and math.isnan(fb):
                return
            if fa == fb:
                return
            diff = abs(fa - fb)
            if not math.isfinite(diff):
                mismatches.append(f"{path}: {fa} != {fb}")
                return
            if diff > max_diff:
                max_diff = diff
            if diff > atol + rtol * max(abs(fa), abs(fb)):
                mismatches.append(f"{path}: {fa} != {fb} (diff={diff:.3e})")
            return
        if type(a) is not type(b):
            mismatches.append(f"{path}: type {type(a).__name__} != {type(b).__name__}")
            return
        if isinstance(a, dict):
            ka, kb = set(a.keys()), set(b.keys())
            for k in sorted(ka - kb):
                mismatches.append(f"{path}.{k}: missing in rerun")
            for k in sorted(kb - ka):
                mismatches.append(f"{path}.{k}: extra in rerun")
            for k in sorted(ka & kb):
                rec(a[k], b[k], f"{path}.{k}")
            return
        if isinstance(a, list):
            if len(a) != len(b):
                mismatches.append(f"{path}: len {len(a)} != {len(b)}")
                return
            for i, (va, vb) in enumerate(zip(a, b)):
                rec(va, vb, f"{path}[{i}]")
            return
        if a != b:
            mismatches.append(f"{path}: {a!r} != {b!r}")

    rec(old_obj, new_obj, "$")
    return max_diff, mismatches


# =============================================================================
# Section 3: Unrestricted B_4-Symmetric C_p^{box 4} Las_2^+ & G1=25 Verifier
# =============================================================================

def exact_b4_char_orbits_zp4(p: int) -> Dict[str, Any]:
    """
    Compute exact B_4 (|B_4| = 384: signed coordinate permutations) character orbit structure
    on unrestricted Z_p^4 (p = 5 -> 625 chars, 15 orbits; p = 7 -> 2,401 chars, 35 orbits).
    Provides independent ground truth for Plane 2's P2-H2.v4 B_4-symmetric solver!
    """
    assert p in (5, 7), f"Expected p in (5, 7), got {p}"
    max_lee = p // 2
    orbit_counts: Dict[Tuple[int, int, int, int], int] = {}
    for tup in itertools.product(range(p), repeat=4):
        lee = tuple(sorted(min(x, p - x) for x in tup))
        orbit_counts[lee] = orbit_counts.get(lee, 0) + 1

    orbits = []
    n_active_all = 0
    n_active_n2_le_1 = 0
    chars_active_all = 0
    chars_active_n2_le_1 = 0
    for lee_rep in sorted(orbit_counts.keys()):
        mult = orbit_counts[lee_rep]
        wt4 = sum(1 for x in lee_rep if x != 0)
        n_max = sum(1 for x in lee_rep if x == max_lee)
        n2 = sum(1 for x in lee_rep if x == 2) if p == 7 else 0
        is_dc = (wt4 == 0)
        is_active = (not is_dc) and (n_max == 0)
        sector = "DC" if is_dc else ("Active_A4" if is_active else "Z_Gal")
        if is_active:
            n_active_all += 1
            chars_active_all += mult
            if n2 <= 1:
                n_active_n2_le_1 += 1
                chars_active_n2_le_1 += mult
        orbits.append({
            "lee_rep": list(lee_rep),
            "mult": mult,
            "wt4": wt4,
            "n2": n2,
            "sector": sector,
        })

    assert sum(o["mult"] for o in orbits) == p ** 4
    return {
        "p": p,
        "N_vertices": p ** 4,
        "n_b4_char_orbits": len(orbits),
        "n_active_A4_orbits": n_active_all,
        "n_active_A4_chars": chars_active_all,
        "n_active_A4_n2_le_1_orbits": n_active_n2_le_1,
        "n_active_A4_n2_le_1_chars": chars_active_n2_le_1,
        "orbits": orbits,
    }


def verify_unrestricted_b4_las2_certificate(
    p: int,
    primal_lb: float,
    dual_ub: float,
    min_eig_Z: float,
    s19_3_imag_err: float,
    box_bound_viol: float = 0.0,
    working_set_mib: Optional[float] = None,
    claims_theta_without_g3: bool = False,
) -> Dict[str, Any]:
    """
    Verify an unrestricted B_4-symmetric Las_2^+(C_p^{box 4}) certificate (p=5 G1=25.000000
    calibration or p=7 unrestricted C_7^4, 2,401 vertices).
    Strictly enforces UNRESTRICTED-SCOPE: bounds alpha(C_7^4), NOT Theta(C_7) without G3!
    """
    assert p in (5, 7)
    th_p = SQRT5 if p == 5 else THETA_C7_EXACT
    th_p4 = th_p ** 4
    issues: List[str] = []

    if claims_theta_without_g3:
        issues.append("UNRESTRICTED-SCOPE VIOLATION: Las_2^+(C_7^4) bounds alpha(C_7^4), NOT Theta(C_7) without all-d G3 proof")
    if min_eig_Z < -1e-11:
        issues.append(f"Dual PSD violation: min_eig(Z) = {min_eig_Z:.3e} < 0")
    if s19_3_imag_err > 1e-10:
        issues.append(f"S19-3 reality violation: max_imag_err = {s19_3_imag_err:.3e} > 1e-10")
    if box_bound_viol > 1e-12:
        issues.append(f"Wave 2 Note 1 box bound violation: max(y_o - y_1) = {box_bound_viol:.3e} > 0")
    if primal_lb > dual_ub + 1e-5:
        issues.append(f"Duality inversion: primal_lb={primal_lb} > dual_ub={dual_ub}")
    if working_set_mib is not None and working_set_mib > 1228.8:
        issues.append(f"Working set exceeds 1.2 GiB target: {working_set_mib:.2f} MiB")

    g1_pass = True
    if p == 5:
        if dual_ub < 25.0 - 1e-4 or dual_ub > 25.0 + 1e-3 or primal_lb > 25.0 + 1e-4:
            g1_pass = False
            issues.append(f"G1=25 calibration failed on C_5^4: [{primal_lb:.6f}, {dual_ub:.6f}]")

    root4_ub = float(dual_ub) ** 0.25 if dual_ub > 0 else 0.0
    beats_th7_4 = bool(p == 7 and len(issues) == 0 and dual_ub < th_p4 - 1e-4)
    beats_c7_3_rate = bool(p == 7 and len(issues) == 0 and root4_ub < 3.2459)

    return {
        "p": p,
        "N": p ** 4,
        "primal_lb": float(primal_lb),
        "dual_ub": float(dual_ub),
        "root4_dual_ub": root4_ub,
        "theta_p_4": float(th_p4),
        "gap_below_theta_p_4": float(th_p4 - dual_ub),
        "g1_calibration_pass": g1_pass,
        "beats_TH7_4_for_alpha_C7_4": beats_th7_4,
        "beats_C7_3_las2_root3_3_2459": beats_c7_3_rate,
        "scope_statement": f"Bounds alpha(C_{p}^4) ONLY (NOT Theta(C_{p}) without G3 proof)",
        "valid": len(issues) == 0,
        "issues": issues,
    }


# =============================================================================
# Section 4: Centered W2-19 / k_ne >= 2 Full-7^d-FFT Linear Code Verifier
# =============================================================================

def verify_linear_code_schrijver_fft(
    n: int,
    dim: int,
    C_edges: np.ndarray,
    d_edges: np.ndarray,
    C_nonedges: Optional[np.ndarray] = None,
    d_nonedges: Optional[np.ndarray] = None,
    d0: float = 1.0,
    inner_dim_cap: int = 6,
) -> Dict[str, Any]:
    """
    Zero-solver-trust exact slice-streaming Radix-7 FFT verifier for linear code G_U (|U| = 7^dim)
    inside C_7^{box n}:
      - Verifies d(v) <= 0 on all supplied non-edges (strict Schrijver theta' feasibility).
      - Evaluates hat(d)(chi) across ALL 7^dim characters, verifying min_chi hat(d)(chi) > 0
        and max_imag_err < 1e-8.
      - Computes exact certified upper bound alpha(G_U)^{1/n} <= (7^dim / hat(d)(0))^{1/n}
        (NEVER claimed as Theta(G_U) <= theta'(G_U)!).
    """
    C_e = np.asarray(C_edges, dtype=np.int64)
    d_e = np.asarray(d_edges, dtype=np.float64)
    if C_nonedges is not None and len(C_nonedges) > 0:
        C_ne = np.asarray(C_nonedges, dtype=np.int64)
        d_ne = np.asarray(d_nonedges, dtype=np.float64)
        max_ne_pos = float(np.max(d_ne))
        if max_ne_pos > 1e-12:
            return {"valid": False, "error": f"Positive non-edge weight {max_ne_pos:.3e} violates Schrijver d_NE <= 0"}
        C_comb = np.vstack([C_e, C_ne])
        d_vals = np.concatenate([d_e, d_ne])
        bound_kind = "schrijver_theta_prime"
    else:
        C_comb = C_e
        d_vals = d_e
        max_ne_pos = 0.0
        bound_kind = "lovasz_theta"

    b = min(dim, inner_dim_cap)
    s = dim - b
    N_in = 7 ** b
    shape_b = (7,) * b
    pow_b = 7 ** np.arange(b - 1, -1, -1, dtype=np.int64)
    exp7 = np.exp(-2j * math.pi * np.arange(7) / 7.0)
    cos7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)

    C_out = C_comb[:, :s] if s > 0 else np.zeros((len(C_comb), 0), dtype=np.int64)
    C_in = C_comb[:, s:]
    idx_pos = (C_in @ pow_b).astype(np.int64)
    idx_neg = (((-C_in) % 7) @ pow_b).astype(np.int64)

    # Canonical half outer tuples mod +-
    if s == 0:
        outer_reps = np.zeros((1, 0), dtype=np.int64)
    else:
        all_t = np.array(list(itertools.product(range(7), repeat=s)), dtype=np.int64)
        keep = [0]
        for idx in range(1, len(all_t)):
            for vv in all_t[idx]:
                if vv != 0:
                    if vv in (1, 2, 3):
                        keep.append(idx)
                    break
        outer_reps = all_t[keep]

    buf = np.empty(N_in, dtype=np.complex128)
    min_val = float("inf")
    min_non_dc = float("inf")
    max_imag = 0.0
    dc_val = 0.0
    argmin_chi: Optional[np.ndarray] = None

    for rep_idx in range(len(outer_reps)):
        chi_out = outer_reps[rep_idx]
        buf.fill(0.0j)
        buf[0] = complex(d0, 0.0)
        if len(d_vals) > 0:
            if s > 0:
                ang = (C_out @ chi_out) % 7
                w_pos = d_vals * exp7[ang]
                w_neg = d_vals * exp7[(-ang) % 7]
            else:
                w_pos = d_vals.astype(np.complex128)
                w_neg = w_pos
            np.add.at(buf, idx_pos, w_pos)
            np.add.at(buf, idx_neg, w_neg)
        spec = fftn(buf.reshape(shape_b), overwrite_x=True, workers=1)
        ie = float(np.max(np.abs(spec.imag)))
        if ie > max_imag:
            max_imag = ie
        re = spec.real.ravel()
        if rep_idx == 0:
            dc_val = float(re[0])
        sl_i = int(np.argmin(re))
        sl_v = float(re[sl_i])
        if sl_v < min_val:
            min_val = sl_v
            ci = np.array(np.unravel_index(sl_i, shape_b), dtype=np.int64)
            argmin_chi = np.concatenate([chi_out, ci]) if s > 0 else ci
        m_nd = float(np.min(re[1:])) if rep_idx == 0 else sl_v
        if m_nd < min_non_dc:
            min_non_dc = m_nd

    direct_dc = float(d0 + 2.0 * np.sum(d_vals))
    direct_min = (
        float(d0 + 2.0 * np.sum(d_vals * cos7[(C_comb @ argmin_chi) % 7]))
        if (len(d_vals) > 0 and argmin_chi is not None)
        else float(d0)
    )
    valid = bool(direct_min > 0.0 and direct_dc > 0.0 and max_imag < 1e-8 and max_ne_pos <= 1e-12)
    alpha_ub = (float(7 ** dim) / direct_dc) if valid else float("inf")
    rate_ub = (alpha_ub ** (1.0 / float(n))) if valid else float("inf")
    return {
        "valid": valid,
        "bound_kind": bound_kind,
        "semantics": "alpha(G_U)^(1/n) <= bound_rate (NEVER Theta(G_U) <= theta'(G_U))",
        "n": int(n),
        "dim": int(dim),
        "dc_val": direct_dc,
        "min_char_val": direct_min,
        "min_non_dc_val": float(min_non_dc),
        "max_imag_err": max_imag,
        "alpha_ub": alpha_ub,
        "rate_ub": rate_ub,
        "beats_TH7": bool(valid and rate_ub < THETA_C7_EXACT - 1e-9),
    }


# =============================================================================
# Section 5: De Novo Q_0 > 0 circ7m(2) + Lean Quotient + C_7^6 > 1,109 Verifier
# =============================================================================

def count_exact_q0_c7(words_c7: Sequence[Sequence[int]]) -> Dict[str, Any]:
    """
    Exact exhaustive Q_0 (number of addable free vertices in Z_7^d non-adjacent to ALL words)
    for d <= 5 (7^4 = 2,401; 7^5 = 16,807). Zero-float integer arithmetic only!
    """
    W = np.asarray(words_c7, dtype=np.int64) % 7
    n, d = W.shape
    if d > 5:
        return {"exact_exhaustive": False, "dim": d, "note": "Exhaustive Q_0 supported for d <= 5"}
    N_all = 7 ** d
    pows = (7 ** np.arange(d - 1, -1, -1, dtype=np.int64))
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    blocked = np.zeros(N_all, dtype=bool)
    for row in W:
        nbs = ((row[None, :] + offs) % 7) @ pows
        blocked[nbs] = True
    free_idxs = np.flatnonzero(~blocked)
    return {
        "exact_exhaustive": True,
        "dim": d,
        "n_words": n,
        "Q0_free_addable": int(len(free_idxs)),
        "is_non_maximal": bool(len(free_idxs) > 0),
        "sample_free_indices": [int(i) for i in free_idxs[:10]],
    }


def audit_denovo_circ7m_q0_alphabet(
    words_7m: Sequence[Sequence[int]],
    m: int = 2,
    label: str = "denovo_circ7m",
    sep_graph_adj: Optional[np.ndarray] = None,
    sep_graph_weights: Optional[Sequence[float]] = None,
) -> Dict[str, Any]:
    """
    Full Wave 4 de novo circ7m(m) (default m=2, Z/14Z) verifier:
      1. Zero-float circ7m(m) conflict check (min L_inf >= 2*m mod 7m) + Lean quotient u // m mod 7.
      2. Exact Q_0 non-maximality check on snapped C_7^d (for d <= 5).
      3. Frontier breakthrough check against ALPHA_C7_FRONTIER (d=4:108, d=5:367, d=6:1109, d=7:3686, d=8:12127).
      4. Optional Level-1 theta_+ anti-mirage audit of weighted separation graph (H, w),
         explicitly verifying w(O) > 0 non-degeneracy and headroom > 3.258844!
    """
    W = np.asarray(words_7m, dtype=np.int64)
    n, d = W.shape
    base = verify_circ7m_witness_zero_float(W, m=m, label=label, check_c7_quotient=True)
    snapped = (W // m) % 7
    q0_info = count_exact_q0_c7(snapped) if (base.get("valid", False) and d <= 5) else {"exact_exhaustive": False, "dim": d}

    frontier = ALPHA_C7_FRONTIER.get(d)
    breaks_finite_frontier = bool(base.get("valid", False) and frontier is not None and n > frontier)
    rate_c7 = float(n) ** (1.0 / float(d)) if n > 0 else 0.0
    breaks_wave25_lb = bool(base.get("valid", False) and rate_c7 > WAVE25_C7_LB + 1e-12)

    sep_audit = None
    if sep_graph_adj is not None and sep_graph_weights is not None:
        sep_audit = pregate_separation_algebra(
            sep_adj=np.asarray(sep_graph_adj, dtype=np.int64).tolist(),
            weights=[float(w) for w in sep_graph_weights],
            base_dim=d,
            label=f"{label}_sepH",
            check_strong_square_if_small=(len(sep_graph_weights) <= 10),
        )

    return {
        "label": label,
        "m": m,
        "dim": d,
        "n_words": n,
        "rate_c7": rate_c7,
        "valid_circ7m_and_lean_quotient": bool(base.get("valid", False) and base.get("lean_quotient_c7_verified", False)),
        "circ7m_audit": base,
        "q0_audit": q0_info,
        "frontier_baseline": frontier,
        "breaks_finite_frontier": breaks_finite_frontier,
        "breaks_wave25_global_lb": breaks_wave25_lb,
        "sep_graph_theta_plus_audit": sep_audit,
    }


# =============================================================================
# Section 6: SC1–SC3 Signed/Complex Functional Gate (G1 + 24g + 28p + W32.3)
# =============================================================================

def audit_signed_complex_functional_w4(
    name: str,
    phi_fn: Callable[[np.ndarray], float],
    metadata: Optional[Dict[str, Any]] = None,
    note: str = "",
) -> Dict[str, Any]:
    """
    Wave 4 gate for Plane 4 SC1–SC3 signed/complex functional probes:
      1. Screens metadata against all 21 Master Seals + sealed exotic list (minrk_F, xi_C, etc.).
      2. Runs immediate G1 C_5 pre-check (phi(C_5) >= sqrt(5) - 1e-6).
      3. Runs full 24-graph + 28-pair + W32.3 / W32.5(a) circular-lock audit.
    """
    seal_chk = check_master_seal_triggers_w4(metadata or {"exotic_family_name": name})
    if not seal_chk["passed"]:
        return {
            "name": name,
            "verdict": "VETOED_MASTER_SEAL",
            "seal_violations": seal_chk["violations"],
            "all_pass": False,
            "beats_theta_c7": False,
        }

    # Immediate C_5 G1 check
    A_c5 = np.zeros((5, 5), dtype=np.int64)
    for i in range(5):
        A_c5[i, (i + 1) % 5] = 1
        A_c5[i, (i - 1) % 5] = 1
    val_c5 = float(phi_fn(A_c5))
    g1_lb_ok = bool(val_c5 >= SQRT5 - 1e-5)

    rep = audit_upper_functional_full(name, phi_fn, note=note)
    can = rep.sprint4_report["base_adversarial_report"]["canonical_report"]
    cl = rep.circular_lock
    return {
        "name": name,
        "verdict": rep.verdict,
        "all_pass": bool(rep.all_pass and g1_lb_ok),
        "beats_theta_c7": bool(rep.beats_theta_c7),
        "g1_c5_ge_sqrt5": g1_lb_ok,
        "C5": float(can["values"]["C5"]),
        "C7": float(can["values"]["C7"]),
        "C7_compl": float(can["values"]["C7_compl"]),
        "bar_K_12_5": float(cl["values"]["bar_K_12_5"]),
        "C7_sq": float(can["values"]["C7_sq"]),
        "w32_3_all_pass": bool(cl["all_pass"]),
        "w32_3_failures": list(cl["failures"][:6]),
        "pair_failures": int(len(rep.sprint4_report["base_adversarial_report"].get("adv_pair_failures", []))),
    }


# =============================================================================
# Self-Test (Runs under exact 1T / 2 GiB prlimit / -B -u -W error)
# =============================================================================

def _self_test() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("referee_audit_kit_w4.py — Wave 4 21-Seal Hard Veto & Live Audit Kit Self-Test")
    print("=" * 78)

    # 1. Verify all 21 Master Seals + Wave 4 auto-veto triggers
    ms_keys = [k for k in MASTER_SEALS_W4 if k.startswith("MS-W1-") or k.startswith("MS-W2-") or k.startswith("MS-W3-")]
    assert len(ms_keys) == 21, f"Expected 21 Master Seals, got {len(ms_keys)}"
    ok = check_master_seal_triggers_w4({"uses_retired_seal": [], "exotic_family_name": "SC2_wedge_signed"})
    assert ok["passed"], ok
    bad = check_master_seal_triggers_w4({
        "uses_retired_seal": ["MS-W3-1", "MS-W3-6"],
        "uses_timing_keys_in_json": True,
        "perturbs_crystallized_cores": True,
        "claims_unrestricted_las2_c74_bounds_theta_without_g3": True,
        "uses_zerosumfree_semiring": True,
        "exotic_family_name": "haemers_minrank_probe",
    })
    assert (not bad["passed"]) and len(bad["violations"]) >= 7
    print(f"[OK] 21-Seal Enforcement (MS-W1..W3 + FIXED-ITER-W4 + UNRESTRICTED-SCOPE): {len(bad['violations'])} violations caught")

    # 2. Zero-Timing-Key & Strict Exact JSON Comparer
    zt_clean = audit_json_zero_timing_keys({"alpha": 14, "working_set_mib": 71.63, "max_deterministic_time": 5.0})
    assert zt_clean["zero_volatile_keys_passed"], zt_clean
    zt_dirty = audit_json_zero_timing_keys({"elapsed_s": 1.2, "nested": {"stage1_s": 0.5, "peak_rss_mib": 120.0}})
    assert (not zt_dirty["zero_timing_keys_passed"]) and len(zt_dirty["timing_key_violations"]) == 2 and len(zt_dirty["volatile_mem_key_violations"]) == 1
    d0, m0 = compare_json_exact_strict({"a": 1.0, "b": [2, 3]}, {"a": 1.0, "b": [2, 3]})
    assert d0 == 0.0 and len(m0) == 0
    print("[OK] FIXED-ITER-W4 Zero-Timing-Key & Strict Exact JSON Checker verified")

    # 3. Exact B_4 character orbits on unrestricted Z_5^4 & Z_7^4 + Certificate Verifier
    b4_5 = exact_b4_char_orbits_zp4(5)
    b4_7 = exact_b4_char_orbits_zp4(7)
    assert b4_5["n_b4_char_orbits"] == 15 and b4_7["n_b4_char_orbits"] == 35
    assert b4_7["n_active_A4_orbits"] == 14 and b4_7["n_active_A4_n2_le_1_orbits"] == 8
    c_g1 = verify_unrestricted_b4_las2_certificate(5, 25.0, 25.0, 1e-14, 1e-15, 0.0, working_set_mib=40.0)
    assert c_g1["valid"] and c_g1["g1_calibration_pass"]
    c_bad = verify_unrestricted_b4_las2_certificate(7, 108.0, 115.0, 1e-14, 1e-15, 0.0, claims_theta_without_g3=True)
    assert not c_bad["valid"]
    print(f"[OK] Unrestricted B_4 Orbits: Z_5^4={b4_5['n_b4_char_orbits']} orbs, Z_7^4={b4_7['n_b4_char_orbits']} orbs "
          f"(Active_A4={b4_7['n_active_A4_orbits']}, n2<=1={b4_7['n_active_A4_n2_le_1_orbits']} / {b4_7['n_active_A4_n2_le_1_chars']} chars)")

    # 4. Full-7^d-FFT Linear Code Verifier on C_7^1 (d=1, 1 edge pair e=1, d1=c0_7)
    c0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    lv = verify_linear_code_schrijver_fft(1, 1, np.array([[1]]), np.array([c0_7 * (1.0 - 1e-10)]))
    assert lv["valid"] and abs(lv["rate_ub"] - THETA_C7_EXACT) < 1e-8
    print(f"[OK] Full-7^d-FFT Linear Code Verifier: C_7 exact rate={lv['rate_ub']:.9f} (TH7={THETA_C7_EXACT:.9f})")

    # 5. De Novo circ7m(2) + Exact Q_0 Verifier (10-word maximal I_2 in C_7^2 vs 9-word non-maximal Q_0 > 0!)
    w_c7_sq = np.array([(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)], dtype=np.int64)
    a_max = audit_denovo_circ7m_q0_alphabet(2 * w_c7_sq, m=2, label="I2_10_max")
    a_non = audit_denovo_circ7m_q0_alphabet(2 * w_c7_sq[:-1], m=2, label="I2_9_nonmax")
    assert a_max["valid_circ7m_and_lean_quotient"] and a_max["q0_audit"]["Q0_free_addable"] == 0
    assert a_non["valid_circ7m_and_lean_quotient"] and a_non["q0_audit"]["Q0_free_addable"] >= 1
    print(f"[OK] De Novo circ7m(2) + Exhaustive Q_0 Verifier: max I2 Q_0={a_max['q0_audit']['Q0_free_addable']}, "
          f"non-max I2-1 Q_0={a_non['q0_audit']['Q0_free_addable']}")

    # 6. SC1-SC3 Sealed Exotic Veto check
    v_ex = audit_signed_complex_functional_w4("haemers_minrank_test", lambda A: float(A.shape[0]))
    assert v_ex["verdict"] == "VETOED_MASTER_SEAL"
    print(f"[OK] SC1-SC3 Sealed Exotic Veto verified ({v_ex['verdict']})")

    print(f"All referee_audit_kit_w4.py self-tests passed in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    _self_test()
