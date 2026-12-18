#!/usr/bin/env python3
"""
referee_audit_kit_w2.py — Wave 2 Cross-Cutting Hard Veto & Live Handoff Audit Kit
for @adversarial-referee (/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/).

Wraps and extends wave1/referee/referee_audit_kit.py (read-only) with Wave 2 gates:
  1. Master Seal Enforcement Registry (Wave 1 legacy seals + MS-W1-1 through MS-W1-6,
     Rule #1, W32.3 / W32.5(a), S19-3 complex-LMI hygiene, outer-SDP alpha_q terminology).
  2. Zero-Loss Dyadic CRT / Rational-Grid circ7m(m) Verifier matching
     ShannonC7/ContinuousTorusAndCatalytic.lean verbatim:
       - G(7*m, 2*m - 1) on (Z / (7*m)Z)^d: non-adjacent iff max_j cyc_dist_{7m}(x_j, y_j) >= 2*m
       - Exact CRT bijection Z/(7*2^k)Z <-> Z_7 x Z/(2^k)Z (with explicit warning against
         conflating CRT residue u mod 7 with Lean quotient hom u // 2^k mod 7)
       - Belt-and-suspenders Lean circ7mComplHomC7 quotient check (words // m mod 7 in C_7^{box d})
  3. Level-1 vartheta_+ Anti-Mirage Pre-Gate for H_Fano / H_CD8 & weighted separation algebras
     (CLARABEL exact cutting-plane + O(m^3) violation audit + CP-SAT MWIS + H_7/Wave25 headroom
     target > 3.258844 + optional exact strong-square alpha(H^{box 2}) check when m <= 10).
  4. Lazy dist >= 1.45 Separation-Chamber LP & Torus Wall-Crossing Auditor:
       - Exact ALL-PAIRS zero-cutoff L_inf verification on T_{3.5}^d / T_7^d (chunked < 150 MiB)
       - Explicit detection of missed pairs initially >= 1.45 that cross < 1.0 or < r*
       - Exact Lean floor(2x) mod 7 integer snap & 0-edge verification
       - LP-cone projection (s_ab (dx_a - dx_b) >= 0) & dual bottleneck 8-cycle certificate check
  5. Phase A Live Handoff & Standalone Wave 2 Script / Math-Reproducibility Auditor.

Strictly read-only outside /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/.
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

import json
import math
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from ortools.sat.python import cp_model

WAVE1_REFEREE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee")
if str(WAVE1_REFEREE_DIR) not in sys.path:
    sys.path.insert(0, str(WAVE1_REFEREE_DIR))

import referee_audit_kit as rak  # noqa: E402

# Re-export authoritative constants & Wave 1 primitives
WAVE25_C7_LB: float = rak.WAVE25_C7_LB
H7_C7_LB: float = rak.H7_C7_LB
W2_HEADROOM_TARGET: float = 3.258844
LEAN_C7C_LB: float = rak.LEAN_C7C_LB
THETA_C7_EXACT: float = rak.THETA_C7_EXACT
THETA_C7_COMPL_EXACT: float = rak.THETA_C7_COMPL_EXACT
THETA_K12_5_COMPL_EXACT: float = rak.THETA_K12_5_COMPL_EXACT
C7_CRIT_12_5: float = rak.C7_CRIT_12_5
SQRT5: float = rak.SQRT5
ALPHA_C7_FRONTIER: Dict[int, int] = dict(rak.ALPHA_C7_FRONTIER)

audit_upper_functional_full = rak.audit_upper_functional_full
build_calibration_codes = rak.build_calibration_codes
verify_c7_witness_zero_float = rak.verify_c7_witness_zero_float
verify_continuous_torus_snap_exact = rak.verify_continuous_torus_snap_exact
verify_weighted_sep_graph_theta_plus = rak.verify_weighted_sep_graph_theta_plus
audit_worker_script = rak.audit_worker_script


# =============================================================================
# Section 1: Wave 2 Master Seal Enforcement Registry (Legacy + MS-W1-1..6)
# =============================================================================

MASTER_SEALS_W2: Dict[str, str] = {
    "MS-W1-1": "Gamma_15 / Gamma_fine_41 single-copy weighted separation graphs collapse 100% under Level-1 theta_+ (367.0 -> 3.2578659 < Wave25). Auto-veto bare-theta/theta' Option 2 lifts without Level-1 theta_+ > 3.258844.",
    "MS-W1-2": "NPA-(1+AB) on C_7^m collapses in r->inf to commutative 3-pt DC cone and rebounds toward theta(C_7). Permanently retired; outer SDP bounds must never be mislabeled as exact alpha_q.",
    "MS-W1-3": "Thm P4-1a exact supermultiplicativity of 3-pt PSD cone forces B_3pt(C_7^m)^(1/m) -> theta(C_7) while G78(c)/Psi_3^(n-1) explode. 3-pt PSD G78(c) permanently retired.",
    "MS-W1-4": "Thm P2-H2.1 (codim-2 H_12 trace-sum lock on hard k_ne>=2 G_{d,2}) & Thm P2-H2.2 (Cauchy-Schwarz 1D product-y_3 barrier 1.088875 > 1 on C_7). 1D product-y_3 edge-masking & single-block wt=1 Kronecker Las_2 retired.",
    "MS-W1-5": "Single-box supercritical (5,3) aliasing obstructed across 5/5 classes by |U| <= floor(TH7^8) = 14,677/16,807. Retired.",
    "MS-W1-6": "Thm P4-2a..2d seal fixed-Lovasz ell_p umbrellas, fractional basis covers (G2 fail), analytic independence-root potentials (collapse to alpha), Hashimoto/p-Motzkin-Straus (W32/G1/G2 fail), and signed finite Hom^circ polynomials.",
    "RULE-1": "All Option 1 linear/Fourier/Z_Gal bounds must respect I_2^{box k} scaling and pass C5^4/C5^6 linear & nonlinear G1 exact controls + C7^4_shift(105) calibration.",
    "S19-3": "All complex Kronecker / Las_2^+ Hermitian LMIs must use 2p x 2p real-block lifting and true complex SVD (never premature .real projection).",
    "W32-LOCK": "Any G1-G3 upper bound beating 3.3176672074 MUST satisfy phi(C_7^c) in (2.109916, sqrt(5)] and (if < 3.265544) phi(K_{12/5}^c) > 2.143594.",
    "LAZY-LP": "Any continuous T_{3.5}^d chamber LP using pair cutoff (e.g. 1.45) MUST run lazy pair-violation separation (dist >= cutoff) inside the LP loop plus zero-cutoff all-pairs + floor(2x) mod 7 integer verification.",
}


def check_master_seal_triggers(metadata: Dict[str, Any]) -> Dict[str, Any]:
    """
    Screen a hypothesis/handoff metadata dict against Wave 2 auto-veto triggers.
    Expected optional boolean/numeric fields:
      - uses_retired_seal: list[str]
      - claims_g3_from_unregularized_finite_d: bool
      - option2_claims_sep_headroom: bool
      - theta_plus_rate: Optional[float]
      - theta_plus_max_tri_viol: Optional[float]
      - uses_complex_lmi: bool
      - s19_3_real_block_verified: Optional[bool]
      - uses_chamber_lp_cutoff: bool
      - lazy_cutoff_separation_verified: Optional[bool]
    """
    violations: List[str] = []
    for seal_id in metadata.get("uses_retired_seal", []):
        violations.append(f"AUTO-VETO: touches retired seal {seal_id}: {MASTER_SEALS_W2.get(seal_id, 'unknown')}")
    if metadata.get("claims_g3_from_unregularized_finite_d", False):
        violations.append("AUTO-VETO: unregularized finite-d bound claimed as G3-sound (violates W30.1/B26.2/B28.2)")
    if metadata.get("option2_claims_sep_headroom", False):
        tp = metadata.get("theta_plus_rate")
        tv = metadata.get("theta_plus_max_tri_viol")
        if tp is None or tv is None:
            violations.append("AUTO-VETO (MS-W1-1): Option 2 separation headroom claimed without Level-1 theta_+ gate")
        elif float(tv) > 1e-5 or float(tp) <= W2_HEADROOM_TARGET:
            violations.append(
                f"AUTO-VETO (MS-W1-1): Level-1 theta_+ failed headroom target "
                f"(rate={tp}, target>{W2_HEADROOM_TARGET}, max_tri_viol={tv})"
            )
    if metadata.get("uses_complex_lmi", False) and not metadata.get("s19_3_real_block_verified", False):
        violations.append("AUTO-VETO (S19-3): complex LMI without 2p x 2p real-block Hermitian lifting verification")
    if metadata.get("uses_chamber_lp_cutoff", False) and not metadata.get("lazy_cutoff_separation_verified", False):
        violations.append("AUTO-VETO (LAZY-LP): chamber LP uses pair cutoff without verified lazy separation loop")
    return {"passed": len(violations) == 0, "violations": violations}


# =============================================================================
# Section 2: Zero-Loss Dyadic CRT / Rational-Grid circ7m(m) Exact Verifier
# =============================================================================

def crt_decode_to_circ7m(a_mod7: np.ndarray, b_mod_m: np.ndarray, m: int) -> np.ndarray:
    """
    Exact integer CRT lift: (a in Z_7, b in Z/mZ) -> u in Z/(7*m)Z with
    u = a (mod 7) and u = b (mod m), for any m >= 1 with gcd(7, m) == 1 (e.g. m = 2^k).
    NOTE: CRT residue u % 7 is NOT the Lean quotient homomorphism u // m % 7!
    """
    if m < 1 or math.gcd(7, m) != 1:
        raise ValueError(f"CRT requires m >= 1 and gcd(7, m) == 1; got m={m}")
    a = np.asarray(a_mod7, dtype=np.int64) % 7
    b = np.asarray(b_mod_m, dtype=np.int64) % m
    if a.shape != b.shape:
        raise ValueError(f"Shape mismatch: a={a.shape}, b={b.shape}")
    mod_tot = 7 * m
    if m == 1:
        return a
    inv_m_mod7 = pow(m % 7, -1, 7)
    inv_7_modm = pow(7 % m, -1, m)
    u = (a * (m * inv_m_mod7) + b * (7 * inv_7_modm)) % mod_tot
    return u.astype(np.int64)


def circ7m_to_crt(u: np.ndarray, m: int) -> Tuple[np.ndarray, np.ndarray]:
    """Inverse CRT map: u in Z/(7*m)Z -> (u % 7, u % m)."""
    if m < 1 or math.gcd(7, m) != 1:
        raise ValueError(f"CRT requires m >= 1 and gcd(7, m) == 1; got m={m}")
    arr = np.asarray(u, dtype=np.int64) % (7 * m)
    return arr % 7, arr % m


def verify_circ7m_witness_zero_float(
    words: Sequence[Sequence[int]],
    m: int,
    label: str = "circ7m_witness",
    check_c7_quotient: bool = True,
    chunk_size: int = 256,
) -> Dict[str, Any]:
    """
    Exact ZERO-FLOAT integer verifier for independent sets in (circ7m m)^{box d}
    matching ShannonC7/ContinuousTorusAndCatalytic.lean verbatim:
      - Modulus N = 7 * m (e.g. m = 2^k -> N = 14, 28, 56, 112).
      - Distinct u, v in Fin(7*m) are adjacent in circ7m(m) iff
          finCyclicDist(u, v) = min((u-v)%N, (v-u)%N) <= 2*m - 1.
      - Distinct words x, y in (Fin(7*m))^d are INDEPENDENT iff
          max_j finCyclicDist(x_j, y_j) >= 2*m.
      - By Lean theorem circ7mComplHomC7, q = x // m (in Z_7^d) is ALWAYS an
        independent set of identical cardinality in C_7^{box d}.
    Memory-safe chunked integer arithmetic (< 100 MiB even for N=20,000, d=8).
    """
    t0 = time.perf_counter()
    if not isinstance(m, (int, np.integer)) or int(m) < 1:
        raise ValueError(f"m must be a positive integer, got {m}")
    m = int(m)
    mod_n = 7 * m
    sep_req = 2 * m

    arr = np.asarray(words)
    if arr.ndim != 2 or arr.shape[0] == 0:
        raise ValueError(f"words must be a non-empty 2D integer array, got shape {arr.shape}")
    if not np.issubdtype(arr.dtype, np.integer):
        raise ValueError(f"ZERO-FLOAT VIOLATION: words dtype must be integer, got {arr.dtype}")
    arr = arr.astype(np.int64, copy=False)
    n_words, d = int(arr.shape[0]), int(arr.shape[1])

    out_of_range = bool(np.any((arr < 0) | (arr >= mod_n)))
    if out_of_range:
        return {
            "label": label,
            "m": m,
            "modulus": mod_n,
            "sep_threshold": sep_req,
            "n_words": n_words,
            "dim": d,
            "valid": False,
            "error": f"coordinates out of range [0, {mod_n - 1}]",
            "elapsed_s": time.perf_counter() - t0,
        }

    # Exact duplicate check via lexicographic sort
    order = np.lexsort(arr.T[::-1])
    sorted_arr = arr[order]
    n_dups = int(np.sum(np.all(sorted_arr[1:] == sorted_arr[:-1], axis=1)))

    # Chunked exact all-pairs L_inf cyclic distance mod (7*m)
    conflict_edges = 0
    first_conflict: Optional[Tuple[int, int, int]] = None
    min_linf = mod_n

    for i0 in range(0, n_words, chunk_size):
        i1 = min(n_words, i0 + chunk_size)
        A = arr[i0:i1]  # (ba, d)
        for j0 in range(i0, n_words, chunk_size):
            j1 = min(n_words, j0 + chunk_size)
            B = arr[j0:j1]  # (bb, d)
            diff = np.abs(A[:, None, :] - B[None, :, :])
            cyc = np.minimum(diff, mod_n - diff)
            linf = np.max(cyc, axis=2)  # (ba, bb)
            if i0 == j0:
                iu, ju = np.triu_indices(i1 - i0, k=1)
                if iu.size == 0:
                    continue
                vals = linf[iu, ju]
                cur_min = int(np.min(vals))
                if cur_min < min_linf:
                    min_linf = cur_min
                bad_mask = vals < sep_req
                n_bad = int(np.sum(bad_mask))
                if n_bad > 0:
                    conflict_edges += n_bad
                    if first_conflict is None:
                        k_bad = int(np.nonzero(bad_mask)[0][0])
                        first_conflict = (i0 + int(iu[k_bad]), j0 + int(ju[k_bad]), int(vals[k_bad]))
            else:
                cur_min = int(np.min(linf))
                if cur_min < min_linf:
                    min_linf = cur_min
                bad_mask = linf < sep_req
                n_bad = int(np.sum(bad_mask))
                if n_bad > 0:
                    conflict_edges += n_bad
                    if first_conflict is None:
                        bi, bj = np.nonzero(bad_mask)
                        first_conflict = (i0 + int(bi[0]), j0 + int(bj[0]), int(linf[bi[0], bj[0]]))

    if n_words == 1:
        min_linf = mod_n

    valid_circ7m = (n_dups == 0) and (conflict_edges == 0)
    rate = float(n_words) ** (1.0 / d)

    # Belt-and-suspenders Lean circ7mComplHomC7 quotient check: q = arr // m in C_7^{box d}
    quotient_c7_ok: Optional[bool] = None
    quotient_c7_error: Optional[str] = None
    if check_c7_quotient and valid_circ7m:
        q_words = (arr // m).tolist()
        # Verify q_words directly via exact C_7 zero-float verifier
        q_chk = verify_c7_witness_zero_float(q_words)
        quotient_c7_ok = bool(q_chk["valid"] and q_chk["n_words"] == n_words)
        quotient_c7_error = q_chk.get("error")
        if not quotient_c7_ok:
            raise AssertionError(
                f"INTERNAL THEOREM VIOLATION: circ7m({m}) valid witness failed circ7mComplHomC7 quotient: {q_chk}"
            )

    frontier_d = ALPHA_C7_FRONTIER.get(d)
    beats_frontier_d = bool(valid_circ7m and frontier_d is not None and n_words > frontier_d)
    beats_wave25 = bool(valid_circ7m and rate > WAVE25_C7_LB)
    beats_h7 = bool(valid_circ7m and rate > H7_C7_LB)

    return {
        "label": label,
        "m": m,
        "modulus": mod_n,
        "sep_threshold": sep_req,
        "n_words": n_words,
        "dim": d,
        "n_duplicates": n_dups,
        "n_conflict_edges": conflict_edges,
        "first_conflict": first_conflict,
        "min_linf_mod_7m": min_linf,
        "valid": valid_circ7m,
        "lean_quotient_c7_verified": quotient_c7_ok,
        "lean_quotient_c7_error": quotient_c7_error,
        "rate": rate,
        "frontier_d": frontier_d,
        "beats_frontier_d": beats_frontier_d,
        "beats_wave25_lean": beats_wave25,
        "beats_h7_ceiling": beats_h7,
        "elapsed_s": time.perf_counter() - t0,
    }


# =============================================================================
# Section 3: Level-1 vartheta_+ Pre-Gate for H_Fano / H_CD8 & Separation Algebras
# =============================================================================

def _exact_alpha_unweighted_cpsat(conf_adj: np.ndarray, time_limit_s: float = 5.0) -> Optional[int]:
    """Exact independence number via CP-SAT for small conflict graphs (n <= 80)."""
    n = int(conf_adj.shape[0])
    if n > 80:
        return None
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if conf_adj[i, j]:
                model.Add(xs[i] + xs[j] <= 1)
    model.Maximize(sum(xs))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = time_limit_s
    st = solver.Solve(model)
    if st == cp_model.OPTIMAL:
        return int(round(solver.ObjectiveValue()))
    return None


def pregate_separation_algebra(
    sep_adj: Sequence[Sequence[int]],
    weights: Sequence[float],
    base_dim: int,
    label: str = "H_sep",
    weight_scale_factor: float = 1.0,
    check_strong_square_if_small: bool = True,
) -> Dict[str, Any]:
    """
    Wave 2 Pre-Gate for H_Fano, H_CD8, and any Option 2 weighted separation graph.
    Enforces MS-W1-1 upfront:
      - Exact theta, theta', Level-1 theta_+ (CLARABEL + full O(m^3) violation check),
      - Exact CP-SAT MWIS (m <= 60),
      - Strict headroom gate: theta_+ rate > 3.258844 AND max_tri_viol <= 1e-6,
      - Optional strong-square exact MWIS check when m <= 10 (e.g. m=7 H_Fano, m=8 H_CD8)
        to detect immediate multi-copy collapse vs genuine supermultiplicative gain.
    """
    rep = verify_weighted_sep_graph_theta_plus(
        sep_adj=sep_adj,
        weights=weights,
        base_dim=base_dim,
        label=label,
        weight_scale_factor=weight_scale_factor,
        solve_exact_mwis=True,
    )
    out = asdict(rep)
    out["passes_w2_headroom_3258844"] = bool(
        (rep.theta_plus_max_tri_viol <= 1e-6) and (rep.theta_plus_rate > W2_HEADROOM_TARGET)
    )
    out["delta_vs_w2_target"] = float(rep.theta_plus_rate - W2_HEADROOM_TARGET)
    out["mirage_gap_theta_minus_thetaplus"] = float(rep.theta_rate - rep.theta_plus_rate)
    out["collapses_to_single_copy_mwis"] = bool(
        rep.exact_mwis_val is not None and abs(rep.theta_plus_val - rep.exact_mwis_val) <= 1e-4 * max(1.0, rep.exact_mwis_val)
    )

    S = np.asarray(sep_adj, dtype=np.int64)
    w = np.asarray(weights, dtype=np.float64)
    n = int(S.shape[0])
    if check_strong_square_if_small and n <= 10 and np.all(w > 0):
        # Conflict graph C = 1 - S - I; strong product C^{box 2} has non-adj iff separated in >=1 coord
        C = 1 - S
        np.fill_diagonal(C, 0)
        I_n = np.eye(n, dtype=np.int64)
        C_bar_plus_I = C + I_n
        C2 = np.kron(C_bar_plus_I, C_bar_plus_I) - np.eye(n * n, dtype=np.int64)
        w2 = np.kron(w, w)
        # Solve exact weighted MWIS on C2 via CP-SAT
        w2_scale = float(np.max(w2))
        w2_int = [int(round(float(x / w2_scale) * 10**8)) for x in w2]
        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"x_{i}") for i in range(n * n)]
        for i in range(n * n):
            for j in range(i + 1, n * n):
                if C2[i, j]:
                    model.Add(xs[i] + xs[j] <= 1)
        model.Maximize(sum(w2_int[i] * xs[i] for i in range(n * n)))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        solver.parameters.max_time_in_seconds = 5.0
        st = solver.Solve(model)
        if st == cp_model.OPTIMAL:
            chosen = [i for i in range(n * n) if solver.Value(xs[i]) == 1]
            mwis2 = float(sum(w2[i] for i in chosen))
            rate2 = weight_scale_factor * (mwis2 ** (1.0 / (2 * base_dim)))
            out["strong_square_exact_mwis"] = mwis2
            out["strong_square_rate"] = rate2
            out["strong_square_supermult_gain"] = (
                float(mwis2 - (rep.exact_mwis_val ** 2)) if rep.exact_mwis_val is not None else None
            )
    return out


# =============================================================================
# Section 4: Lazy dist >= 1.45 Separation-Chamber LP & Torus Wall-Crossing Audit
# =============================================================================

def audit_torus_chamber_move(
    base_pts: Sequence[Sequence[float]],
    new_pts: Sequence[Sequence[float]],
    period: float = 3.5,
    lp_cutoff: float = 1.45,
    claimed_r_star: Optional[float] = None,
    kiss_tol: float = 1e-6,
    chunk_size: int = 256,
) -> Dict[str, Any]:
    """
    Independent ZERO-CUTOFF all-pairs audit of a continuous torus displacement
    base_pts -> new_pts on T_{period}^d (period = 3.5 => sep = 1.0, period = 7.0 => sep = 2.0):
      1. Computes exact ALL-PAIRS torus L_inf distances before & after move (no cutoff!).
      2. Explicitly checks whether ANY pair initially with L_inf >= lp_cutoff crossed below
         sep_req (or below claimed_r_star), auditing lazy cutoff separation soundness!
      3. Runs exact Lean floor-snap (floor(2x) mod 7 for period=3.5; floor(x) mod 7 for period=7.0)
         and zero-float C_7^{box d} 0-edge verification.
    """
    t0 = time.perf_counter()
    P0 = np.asarray(base_pts, dtype=np.float64) % period
    P1 = np.asarray(new_pts, dtype=np.float64) % period
    if P0.ndim != 2 or P1.ndim != 2 or P0.shape != P1.shape:
        raise ValueError(f"Shape mismatch: base={P0.shape}, new={P1.shape}")
    n, d = P0.shape
    sep_req = 1.0 if abs(period - 3.5) < 1e-12 else (2.0 if abs(period - 7.0) < 1e-12 else period / 3.5)

    # Shortest periodic displacement vector dx in (-period/2, period/2]
    dx = (P1 - P0 + 0.5 * period) % period - 0.5 * period
    max_abs_disp = float(np.max(np.abs(dx)))

    min_linf_before = float(period)
    min_linf_after = float(period)
    n_viol_sep_after = 0
    n_missed_cutoff_below_sep = 0
    n_missed_cutoff_below_rstar = 0
    min_dist_of_ge_cutoff_pairs = float(period)
    worst_missed_pair: Optional[Tuple[int, int, float, float]] = None

    for i0 in range(0, n, chunk_size):
        i1 = min(n, i0 + chunk_size)
        A0, A1 = P0[i0:i1], P1[i0:i1]
        for j0 in range(i0, n, chunk_size):
            j1 = min(n, j0 + chunk_size)
            B0, B1 = P0[j0:j1], P1[j0:j1]

            d0 = np.abs(A0[:, None, :] - B0[None, :, :])
            d0 = np.minimum(d0, period - d0)
            l0 = np.max(d0, axis=2)

            d1 = np.abs(A1[:, None, :] - B1[None, :, :])
            d1 = np.minimum(d1, period - d1)
            l1 = np.max(d1, axis=2)

            if i0 == j0:
                iu, ju = np.triu_indices(i1 - i0, k=1)
                if iu.size == 0:
                    continue
                v0 = l0[iu, ju]
                v1 = l1[iu, ju]
                min_linf_before = min(min_linf_before, float(np.min(v0)))
                min_linf_after = min(min_linf_after, float(np.min(v1)))
                n_viol_sep_after += int(np.sum(v1 < sep_req - kiss_tol))

                far = v0 >= lp_cutoff - 1e-12
                if np.any(far):
                    v1_far = v1[far]
                    fmin = float(np.min(v1_far))
                    if fmin < min_dist_of_ge_cutoff_pairs:
                        min_dist_of_ge_cutoff_pairs = fmin
                        k_rel = int(np.argmin(v1_far))
                        idx_far = np.nonzero(far)[0][k_rel]
                        worst_missed_pair = (
                            i0 + int(iu[idx_far]),
                            j0 + int(ju[idx_far]),
                            float(v0[idx_far]),
                            float(v1[idx_far]),
                        )
                    n_missed_cutoff_below_sep += int(np.sum(v1_far < sep_req - kiss_tol))
                    if claimed_r_star is not None:
                        n_missed_cutoff_below_rstar += int(np.sum(v1_far < claimed_r_star - kiss_tol))
            else:
                min_linf_before = min(min_linf_before, float(np.min(l0)))
                min_linf_after = min(min_linf_after, float(np.min(l1)))
                n_viol_sep_after += int(np.sum(l1 < sep_req - kiss_tol))

                far = l0 >= lp_cutoff - 1e-12
                if np.any(far):
                    l1_far = l1[far]
                    fmin = float(np.min(l1_far))
                    if fmin < min_dist_of_ge_cutoff_pairs:
                        min_dist_of_ge_cutoff_pairs = fmin
                        bi, bj = np.nonzero(far)
                        k_rel = int(np.argmin(l1_far))
                        worst_missed_pair = (
                            i0 + int(bi[k_rel]),
                            j0 + int(bj[k_rel]),
                            float(l0[bi[k_rel], bj[k_rel]]),
                            float(l1[bi[k_rel], bj[k_rel]]),
                        )
                    n_missed_cutoff_below_sep += int(np.sum(l1_far < sep_req - kiss_tol))
                    if claimed_r_star is not None:
                        n_missed_cutoff_below_rstar += int(np.sum(l1_far < claimed_r_star - kiss_tol))

    # Exact Lean floor-snap check
    snap = verify_continuous_torus_snap_exact(P1, period=period)
    r_star_matches = True
    if claimed_r_star is not None:
        r_star_matches = abs(min_linf_after - claimed_r_star) <= 1e-5 or (min_linf_after >= claimed_r_star - 1e-5)

    return {
        "n_pts": n,
        "dim": d,
        "period": period,
        "sep_req": sep_req,
        "lp_cutoff": lp_cutoff,
        "max_abs_disp": max_abs_disp,
        "min_linf_before": min_linf_before,
        "min_linf_after_exact_allpairs": min_linf_after,
        "n_viol_sep_after": n_viol_sep_after,
        "min_dist_of_ge_cutoff_pairs": min_dist_of_ge_cutoff_pairs,
        "n_missed_cutoff_below_sep": n_missed_cutoff_below_sep,
        "n_missed_cutoff_below_rstar": n_missed_cutoff_below_rstar,
        "worst_missed_ge_cutoff_pair": worst_missed_pair,
        "lazy_cutoff_audit_clean": bool(n_missed_cutoff_below_rstar == 0 and n_missed_cutoff_below_sep == 0),
        "r_star_verified": bool(r_star_matches and n_missed_cutoff_below_rstar == 0),
        "valid_continuous_packing": bool(min_linf_after >= sep_req - kiss_tol and n_viol_sep_after == 0),
        "valid_snapped_c7": bool(snap["valid_snapped_c7"]),
        "snapped_c7_error": snap["c7_audit"].get("error"),
        "elapsed_s": time.perf_counter() - t0,
    }


def audit_lp_cone_direction(
    base_pts: Sequence[Sequence[float]],
    direction: Sequence[Sequence[float]],
    period: float = 3.5,
    kiss_tol: float = 1e-5,
    cone_tol: float = 1e-6,
    chunk_size: int = 256,
) -> Dict[str, Any]:
    """
    Verify Plane 4's LP-cone projection condition on T_{period}^d:
      For every kissing pair (a, b) with L_inf(x_a, x_b) in [sep_req - kiss_tol, sep_req + kiss_tol],
      at least one active separating coordinate j (|x_a[j] - x_b[j]|_T >= sep_req - kiss_tol)
      must satisfy s_ab[j] * (dx_a[j] - dx_b[j]) >= -cone_tol, where s_ab[j] = sign_T(x_a[j] - x_b[j]).
    """
    P = np.asarray(base_pts, dtype=np.float64) % period
    V = np.asarray(direction, dtype=np.float64)
    if P.shape != V.shape:
        raise ValueError(f"Shape mismatch: pts={P.shape}, dir={V.shape}")
    n, d = P.shape
    sep_req = 1.0 if abs(period - 3.5) < 1e-12 else 2.0

    n_kiss = 0
    n_cone_viol = 0
    worst_cone_slack = float("inf")

    for i0 in range(0, n, chunk_size):
        i1 = min(n, i0 + chunk_size)
        A, VA = P[i0:i1], V[i0:i1]
        for j0 in range(i0, n, chunk_size):
            j1 = min(n, j0 + chunk_size)
            B, VB = P[j0:j1], V[j0:j1]
            # Signed shortest difference (A - B) in (-period/2, period/2]
            sdiff = (A[:, None, :] - B[None, :, :] + 0.5 * period) % period - 0.5 * period
            adiff = np.abs(sdiff)
            linf = np.max(adiff, axis=2)

            if i0 == j0:
                iu, ju = np.triu_indices(i1 - i0, k=1)
                if iu.size == 0:
                    continue
                l_pair = linf[iu, ju]
                kiss_idx = np.nonzero(np.abs(l_pair - sep_req) <= kiss_tol)[0]
                if kiss_idx.size == 0:
                    continue
                ai, bi = iu[kiss_idx], ju[kiss_idx]
            else:
                ai, bi = np.nonzero(np.abs(linf - sep_req) <= kiss_tol)
                if ai.size == 0:
                    continue

            n_kiss += int(ai.size)
            # Active coordinates for each kissing pair
            sd = sdiff[ai, bi, :]  # (K, d)
            ad = np.abs(sd)
            act = ad >= (sep_req - kiss_tol)  # (K, d)
            sgn = np.sign(sd)
            dv = VA[ai, :] - VB[bi, :]  # (K, d)
            # Directional derivative along each active separating coord: sgn * dv
            rates = np.where(act, sgn * dv, -np.inf)
            best_rate = np.max(rates, axis=1)  # pair stays separated if max over active coords >= 0
            cur_min = float(np.min(best_rate))
            if cur_min < worst_cone_slack:
                worst_cone_slack = cur_min
            n_cone_viol += int(np.sum(best_rate < -cone_tol))

    return {
        "n_pts": n,
        "dim": d,
        "n_kissing_pairs": n_kiss,
        "n_cone_violations": n_cone_viol,
        "worst_cone_slack": (0.0 if n_kiss == 0 else worst_cone_slack),
        "lp_cone_valid": bool(n_cone_viol == 0),
    }


# =============================================================================
# Section 5: Math-Only JSON Reproducibility Diff (Ignoring Telemetry)
# =============================================================================

_TELEMETRY_SUBSTRINGS = (
    "elapsed",
    "runtime",
    "time_s",
    "setup_s",
    "solve_s",
    "vm_hwm",
    "vm_peak",
    "vmhwm",
    "vmpeak",
    "peak_rss",
    "peak_vm",
    "timestamp",
)


def compare_json_math(
    old: Any,
    new: Any,
    path: str = "$",
    rtol: float = 1e-7,
    atol: float = 1e-9,
) -> Tuple[float, List[str]]:
    """Recursive numerical diff ignoring OS timing/memory telemetry fields."""
    if type(old) is not type(new):
        if isinstance(old, (int, float)) and isinstance(new, (int, float)) and not isinstance(old, bool) and not isinstance(new, bool):
            diff = abs(float(old) - float(new))
            if diff <= max(atol, rtol * max(abs(float(old)), abs(float(new)))):
                return diff, []
            return diff, [f"{path}: {old} != {new} (diff={diff:.3e})"]
        return float("inf"), [f"{path}: type {type(old).__name__} != {type(new).__name__}"]

    if isinstance(old, dict):
        max_d = 0.0
        mism: List[str] = []
        all_keys = sorted(set(old.keys()) | set(new.keys()))
        for k in all_keys:
            kl = str(k).lower()
            if any(sub in kl for sub in _TELEMETRY_SUBSTRINGS):
                continue
            if k not in old or k not in new:
                mism.append(f"{path}.{k}: missing key")
                continue
            d_k, m_k = compare_json_math(old[k], new[k], f"{path}.{k}", rtol=rtol, atol=atol)
            max_d = max(max_d, d_k)
            mism.extend(m_k)
        return max_d, mism

    if isinstance(old, list):
        if len(old) != len(new):
            return float("inf"), [f"{path}: list len {len(old)} != {len(new)}"]
        max_d = 0.0
        mism = []
        for idx, (a, b) in enumerate(zip(old, new)):
            d_i, m_i = compare_json_math(a, b, f"{path}[{idx}]", rtol=rtol, atol=atol)
            max_d = max(max_d, d_i)
            mism.extend(m_i)
        return max_d, mism

    if isinstance(old, float):
        if old == new or (math.isnan(old) and math.isnan(new)):
            return 0.0, []
        diff = abs(old - new)
        if diff <= max(atol, rtol * max(abs(old), abs(new))):
            return diff, []
        return diff, [f"{path}: {old} != {new} (diff={diff:.3e})"]

    if old != new:
        return float("inf"), [f"{path}: {old!r} != {new!r}"]
    return 0.0, []


# =============================================================================
# Self-Test (Runs under exact 1T / 2 GiB prlimit / -B -u -W error)
# =============================================================================

def _self_test() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("referee_audit_kit_w2.py — Wave 2 Hard Veto & Live Handoff Kit Self-Test")
    print("=" * 78)

    # 1. Master seal enforcement checks
    ok_meta = check_master_seal_triggers({
        "uses_retired_seal": [],
        "claims_g3_from_unregularized_finite_d": False,
        "option2_claims_sep_headroom": False,
        "uses_complex_lmi": True,
        "s19_3_real_block_verified": True,
        "uses_chamber_lp_cutoff": True,
        "lazy_cutoff_separation_verified": True,
    })
    assert ok_meta["passed"], f"Expected pass: {ok_meta}"
    bad_meta = check_master_seal_triggers({
        "uses_retired_seal": ["MS-W1-2"],
        "option2_claims_sep_headroom": True,
        "theta_plus_rate": 3.257866,
        "theta_plus_max_tri_viol": 0.0,
        "uses_chamber_lp_cutoff": True,
        "lazy_cutoff_separation_verified": False,
    })
    assert (not bad_meta["passed"]) and len(bad_meta["violations"]) == 3
    print(f"[OK] Master Seal Enforcement (MS-W1-1..6 + S19-3 + LAZY-LP): valid passed, 3/3 violations vetoed")

    # 2. Zero-Loss Dyadic CRT & circ7m(m) exact integer verifier (k=1,2,3 -> m=2,4,8; N=14,28,56)
    w_c7_sq = np.array([(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)], dtype=np.int64)
    for k in (1, 2, 3):
        m = 1 << k  # 2, 4, 8
        # Verify CRT bijection exhaustively on Z/(7*m)Z
        u_all = np.arange(7 * m, dtype=np.int64)
        a_r, b_r = circ7m_to_crt(u_all, m)
        u_back = crt_decode_to_circ7m(a_r, b_r, m)
        assert np.array_equal(u_all, u_back), f"CRT bijection failed for m={m}"
        # Verify Lean induced embedding x -> x*m preserves C_7^2 (10 words) and passes Lean quotient
        lifted = w_c7_sq * m
        chk = verify_circ7m_witness_zero_float(lifted, m=m, label=f"C7^2_circ7m_{m}")
        assert chk["valid"] and chk["lean_quotient_c7_verified"] and chk["min_linf_mod_7m"] == 2 * m
        # Verify shifted sub-grid witness with boundary sep = 2*m passes, and sep = 2*m - 1 is REJECTED
        bad_pair = np.array([[0, 0], [2 * m - 1, 2 * m - 1]], dtype=np.int64)
        chk_bad = verify_circ7m_witness_zero_float(bad_pair, m=m, label=f"bad_sep_{m}")
        assert (not chk_bad["valid"]) and chk_bad["n_conflict_edges"] == 1
    print("[OK] Zero-Loss CRT & circ7m(2,4,8) (N=14,28,56): CRT bijection exact, Lean quotient exact, boundary 2m-1 rejected")

    # 3. Level-1 vartheta_+ Pre-Gate for small separation algebra (C_7 control: m=7, strong square alpha=10)
    A_c7 = rak.gh.adj_cycle(7)
    sep_c7 = rak.gh.adj_complement(A_c7)
    pg_c7 = pregate_separation_algebra(sep_c7, np.ones(7), base_dim=1, label="C7_7letter_control")
    assert abs(pg_c7["theta_val"] - THETA_C7_EXACT) < 1e-6
    assert abs(pg_c7["theta_plus_val"] - 3.0) < 1e-6  # Level-1 theta_+(C_7) == alpha(C_7) == 3
    assert pg_c7["exact_mwis_val"] == 3.0
    assert pg_c7["strong_square_exact_mwis"] == 10.0
    assert pg_c7["strong_square_supermult_gain"] == 1.0  # 10 - 3^2 = +1
    assert not pg_c7["passes_w2_headroom_3258844"]
    print(f"[OK] Level-1 theta_+ Pre-Gate on 7-letter C_7 control: theta={pg_c7['theta_val']:.6f} -> "
          f"theta_+={pg_c7['theta_plus_val']:.6f}, alpha(H^2)={pg_c7['strong_square_exact_mwis']:.0f} (gain=+1)")

    # 4. Lazy dist >= 1.45 Separation-Chamber LP & LP-Cone Projection Auditor
    base_t35 = (w_c7_sq.astype(np.float64) + 0.25) / 2.0
    # Valid tiny rigid shift -> zero missed pairs, valid snap
    good_t35 = (base_t35 + 0.05) % 3.5
    aud_ok = audit_torus_chamber_move(base_t35, good_t35, period=3.5, lp_cutoff=1.45, claimed_r_star=1.0)
    assert aud_ok["valid_continuous_packing"] and aud_ok["lazy_cutoff_audit_clean"] and aud_ok["valid_snapped_c7"]
    # Adversarial missed-cutoff test: two points initially at L_inf = 1.60 (>= 1.45) pushed to L_inf = 0.80 (< 1.0)
    p_far0 = np.array([[0.0, 0.0], [1.60, 1.60]], dtype=np.float64)
    p_far1 = np.array([[0.40, 0.40], [1.20, 1.20]], dtype=np.float64)  # |dx|=0.40 each, new dist=0.80 < 1.0!
    aud_bad = audit_torus_chamber_move(p_far0, p_far1, period=3.5, lp_cutoff=1.45, claimed_r_star=1.0)
    assert (not aud_bad["lazy_cutoff_audit_clean"]) and aud_bad["n_missed_cutoff_below_sep"] == 1
    # LP-cone projection test: two kissing points at dist 1.0 pushed apart vs pushed together
    p_kiss = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    c_ok = audit_lp_cone_direction(p_kiss, np.array([[-0.1, 0.0], [0.1, 0.0]]), period=3.5)
    c_bad = audit_lp_cone_direction(p_kiss, np.array([[0.1, 0.0], [-0.1, 0.0]]), period=3.5)
    assert c_ok["lp_cone_valid"] and (not c_bad["lp_cone_valid"]) and c_bad["n_cone_violations"] == 1
    print(f"[OK] Lazy cutoff >= 1.45 & LP-cone auditor: valid move passed, missed far-pair (1.60->0.80) caught, "
          f"LP-cone violation caught")

    print(f"All referee_audit_kit_w2.py self-tests passed in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    _self_test()
