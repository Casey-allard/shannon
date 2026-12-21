#!/usr/bin/env python3
"""p6_w21 — Species 1 Audit Protocol & Automated Validator (Pod 6 Red Team).

Standalone, zero-shared-code validator checking Species 1 (d-asymptotic obstruction)
claims against:
  (a) Global all-7^d validity (not O(1)-vertex deletion, codim-r slab, degree-2 saturation,
      or empirical fixed-record measurement).
  (b) No false kill of C_5^2, C_5^4 (linear, nonlinear keyed-flat, two-slope), or
      C_5^6 (linear, nonlinear keyed-flat, nested, full).
  (c) Explicit exact-rational separation from (3/7)^d at d=5,6,7 AND anti-constant-multiple
      scaling detection (catching C*(3/7)^d bounds that bypass verify_candidate.py v7!).

Does NOT import verify_candidate.py, calibration_suite.py, or any candidate evaluator.
Uses exact fractions.Fraction arithmetic for rational thresholds and exact integer
zero-conflict verification for all C_5 controls and staged C_7 record codes.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

PROTOCOL_VERSION = "p6_w21-species1-audit-v1"
REPO_ROOT = Path(__file__).resolve().parents[7]

# Exact algebraic/floating-point ground-truth constants (computed independently)
SQRT5 = math.sqrt(5.0)
COS_PI_7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

# Strict relative margin matching verify_candidate.py v7 (Fraction(1e-9) >= 1/10^9)
STRICT_REL_MARGIN_FLOAT = 1e-9
STRICT_REL_MARGIN_EXACT = max(Fraction(1, 10**9), Fraction(STRICT_REL_MARGIN_FLOAT))

VALID_STATUS_VOCAB = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}

AUTO_REJECTED_MECHANISMS = {
    "fixed_level_lasserre_terwilliger",
    "l2_hilbert_norm",
    "haemers_rank_submodular",
    "degree_2_rlt_shor",
    "scalar_3_tensor_functor",
}

REFUTED_STRUCTURAL_PREMISES = {
    "universal_full_rank_heavy_modes_R1",
    "universal_heavy_peak_bohr_concentration_R2",
    "universal_positive_1d_slices_R3",
}

STAGED_C7_FILES = {
    "d4_108": (4, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", "json"),
    "d5_367": (5, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", "json"),
    "d6_1109": (6, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", "txt"),
    "d7_3670": (7, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", "txt"),
    "d7_3686": (7, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", "txt"),
}

# Verified floor records used for C5 upper-bound sanity (staged + map E3 note)
MIN_VERIFIED_ALPHA_C7 = {4: 108, 5: 367, 6: 1109, 7: 3686}
MAP_E3_RECORD_NOTE = {6: 1118}  # cited in MASTER_OBSTRUCTION_MAP §6 E3; no staged file path in prompt


# ---------------------------------------------------------------------------
# Exact graph verification & C_5 control bank
# ---------------------------------------------------------------------------

def verify_cycle_independent_set(pts: list[tuple[int, ...]] | np.ndarray, q: int, d: int) -> np.ndarray:
    """Exact zero-conflict check in C_q^{box d} using integer modular arithmetic."""
    arr = np.asarray(pts, dtype=np.int16)
    if arr.ndim != 2 or arr.shape[1] != d:
        raise ValueError(f"Expected shape (M, {d}), got {arr.shape}")
    if np.any(arr < 0) or np.any(arr >= q):
        raise ValueError(f"Coordinates out of range [0, {q - 1}]")
    seen = {tuple(int(x) for x in row) for row in arr}
    if len(seen) != len(arr):
        raise ValueError("Duplicate vertices found in independent set")

    n = len(arr)
    chunk = 256
    for i in range(0, n, chunk):
        a = arr[i : i + chunk, None, :]
        b = arr[None, :, :]
        diff = np.abs(a - b)
        cdist = np.minimum(diff, q - diff)
        adj = np.all(cdist <= 1, axis=2)
        for off in range(len(a)):
            adj[off, i + off] = False
        if np.any(adj):
            r, c = np.argwhere(adj)[0]
            raise ValueError(f"Conflict in C_{q}^{d} between idx {i + int(r)} and {int(c)}")
    return arr


def _f5_affine_rank(arr: np.ndarray) -> int:
    """Exact affine rank over F_5 of (arr - arr[0]) mod 5."""
    mat = ((arr - arr[0]) % 5).astype(int)
    rows, cols = mat.shape
    rank = 0
    for col in range(cols):
        piv = None
        for r in range(rank, rows):
            if mat[r, col] % 5 != 0:
                piv = r
                break
        if piv is None:
            continue
        mat[[rank, piv]] = mat[[piv, rank]]
        inv = pow(int(mat[rank, col]), -1, 5)
        mat[rank] = (mat[rank] * inv) % 5
        for r in range(rows):
            if r != rank and mat[r, col] != 0:
                mat[r] = (mat[r] - mat[r, col] * mat[rank]) % 5
        rank += 1
    return rank


def _is_additive_coset_z5(arr: np.ndarray, d: int) -> bool:
    """Exact check whether arr is a coset of a subgroup of Z_5^d."""
    base = {tuple(int(x) for x in ((row - arr[0]) % 5)) for row in arr}
    for a in base:
        for b in base:
            if tuple((a[k] + b[k]) % 5 for k in range(d)) not in base:
                return False
    return True


def _translation_stabilizer_order_z5(arr: np.ndarray, d: int) -> int:
    """Exact order of {s in Z_5^d : s + S = S} in O(|S|^2 * d) time."""
    s_set = {tuple(int(x) for x in row) for row in arr}
    anchor = tuple(int(x) for x in arr[0])
    # Any stabilizer element s must map anchor -> some element of S
    count = 0
    for target in s_set:
        shift = tuple((target[k] - anchor[k]) % 5 for k in range(d))
        if all(tuple((p[k] + shift[k]) % 5 for k in range(d)) in s_set for p in s_set):
            count += 1
    return count


def _analyze_c5_code(name: str, family: str, pts: list[tuple[int, ...]], d: int) -> dict[str, Any]:
    arr = verify_cycle_independent_set(pts, q=5, d=d)
    m = int(len(arr))
    expected_optimal = 5 ** (d // 2)
    assert d % 2 == 0 and m == expected_optimal, f"{name}: M={m} != {expected_optimal}"

    shape = (5,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for row in arr:
        ind[tuple(int(x) for x in row)] = 1.0

    fft = np.fft.fftn(ind)
    mag = np.abs(fft)
    power = mag**2
    dc_power = float(power[(0,) * d])
    total_non_dc = float(np.sum(power) - dc_power)

    mag_nc = mag.copy()
    mag_nc[(0,) * d] = 0.0
    max_nc_over_m = float(mag_nc.max() / m)
    heavy_gt_05m = int(np.sum(mag_nc > 0.5 * m + 1e-12))
    heavy_eq_1m = int(np.sum(mag_nc > (1.0 - 1e-9) * m))

    # Additive energy E_add = (1/5^d) sum |xhat|^4
    e_add = float(np.sum(power**2) / (5**d))
    add_energy_ratio = e_add / (m**3)

    # Hamming weight shells (nonzero coordinates) & B_0 = {chi : chi_j in {2,3} for all j}
    ham_power: dict[int, float] = {}
    b0_power = 0.0
    for idx in np.ndindex(shape):
        if all(c in (2, 3) for c in idx):
            b0_power += float(power[idx])
        if idx == (0,) * d:
            continue
        wt = sum(1 for c in idx if c != 0)
        ham_power[wt] = ham_power.get(wt, 0.0) + float(power[idx])

    ham_share = {str(k): round(v / total_non_dc, 8) for k, v in sorted(ham_power.items())}
    wt1_share = ham_power.get(1, 0.0) / total_non_dc
    wt_le3_share = sum(ham_power.get(w, 0.0) for w in (1, 2, 3)) / total_non_dc

    # Optimal-face Booleanity quantities at rho = sqrt(5): y = 1_{0,1}^d * x
    k1 = np.zeros(5, dtype=np.float64)
    k1[0] = 1.0
    k1[1] = 1.0
    k_fft = np.fft.fft(k1)
    k_full = k_fft
    for _ in range(d - 1):
        k_full = np.multiply.outer(k_full, k_fft)
    y = np.real(np.fft.ifftn(fft * k_full))
    phi_d = float(np.sum(ind**2) / (SQRT5**d))
    psi_d = float(np.sum(y**2) / ((2.0 * SQRT5) ** d))
    e_edge = psi_d - phi_d

    return {
        "name": name,
        "family": family,
        "d": d,
        "M": m,
        "optimal_sqrt5_pow_d": expected_optimal,
        "zero_conflict_verified": True,
        "is_coset": _is_additive_coset_z5(arr, d),
        "f5_affine_rank": _f5_affine_rank(arr),
        "translation_stabilizer_order": _translation_stabilizer_order_z5(arr, d),
        "max_abs_xhat_over_M": round(max_nc_over_m, 8),
        "heavy_gt_0_5M_count": heavy_gt_05m,
        "heavy_gt_0_5M_over_M": round(heavy_gt_05m / m, 8),
        "heavy_eq_1_0M_count": heavy_eq_1m,
        "add_energy_over_M3": round(add_energy_ratio, 8),
        "ham_wt1_share": round(wt1_share, 8),
        "ham_wt_le3_share": round(wt_le3_share, 8),
        "ham_shell_shares": ham_share,
        "b0_power": round(b0_power, 10),
        "Phi_d_at_vartheta": round(phi_d, 8),
        "Psi_d_at_vartheta": round(psi_d, 8),
        "E_edge_at_vartheta": round(e_edge, 8),
        "y_max": round(float(y.max()), 8),
    }


def build_c5_control_bank() -> list[dict[str, Any]]:
    """Construct and exact-verify 9 C_5^{2,4,6} optimal independent sets."""
    c5_2_lin = [(u, (2 * u) % 5) for u in range(5)]
    c5_4_lin = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    # Exact nonlinear keyed-flat C_5^4 from calibration_suite.py
    c5_4_kf_cal = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_4_kf_double = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v + u * u * u) % 5)
        for u in range(5)
        for v in range(5)
    ]
    # Exact two-slope C_5^4 (trivial translation stabilizer = 1)
    c5_4_two_slope = [
        (u, (2 * u) % 5, v, ((3 if u == 0 else 2) * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    c5_6_lin = [
        (u, (2 * u) % 5, v, (2 * v) % 5, w, (2 * w) % 5)
        for u in range(5)
        for v in range(5)
        for w in range(5)
    ]
    c5_6_kf_prod = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5, w, (2 * w) % 5)
        for u in range(5)
        for v in range(5)
        for w in range(5)
    ]
    c5_6_kf_nested = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5, (w + v * v + u * v) % 5, (2 * w) % 5)
        for u in range(5)
        for v in range(5)
        for w in range(5)
    ]
    c5_6_kf_full = [
        (
            u,
            (2 * u) % 5,
            (v + u * u) % 5,
            (2 * v + u * u * u) % 5,
            (w + u * u + 2 * u * v + 3 * v * v) % 5,
            (2 * w + u * u * u + v * v * v) % 5,
        )
        for u in range(5)
        for v in range(5)
        for w in range(5)
    ]

    specs = [
        ("C5^2_linear", "C5_2", c5_2_lin, 2),
        ("C5^4_linear", "C5_4_linear", c5_4_lin, 4),
        ("C5^4_keyed_flat_cal", "C5_4_keyed_flat", c5_4_kf_cal, 4),
        ("C5^4_keyed_flat_double", "C5_4_keyed_flat", c5_4_kf_double, 4),
        ("C5^4_two_slope", "C5_4_two_slope", c5_4_two_slope, 4),
        ("C5^6_linear", "C5_6_linear", c5_6_lin, 6),
        ("C5^6_keyed_flat_prod", "C5_6_keyed_flat", c5_6_kf_prod, 6),
        ("C5^6_keyed_flat_nested", "C5_6_keyed_flat", c5_6_kf_nested, 6),
        ("C5^6_keyed_flat_full", "C5_6_keyed_flat", c5_6_kf_full, 6),
    ]
    return [_analyze_c5_code(name, fam, pts, d) for name, fam, pts, d in specs]


def verify_staged_c7_records() -> dict[str, dict[str, Any]]:
    """Verify all 5 staged read-only C_7 record codes are exact 0-conflict independent sets."""
    results: dict[str, dict[str, Any]] = {}
    for label, (d, rel_path, fmt) in STAGED_C7_FILES.items():
        path = REPO_ROOT / rel_path
        if fmt == "json":
            pts = json.loads(path.read_text(encoding="utf-8"))["vertices"]
        else:
            pts = [
                [int(x) for x in line.split()]
                for line in path.read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
        arr = verify_cycle_independent_set(pts, q=7, d=d)
        m = int(len(arr))
        vt_d = VARTHETA_C7**d
        results[label] = {
            "d": d,
            "path": rel_path,
            "M": m,
            "zero_conflict_verified": True,
            "rate": round(m ** (1.0 / d), 12),
            "M_over_vartheta_pow_d": round(m / vt_d, 10),
            "floor_vartheta_pow_d": int(math.floor(vt_d)),
        }
    return results


def build_local_deletion_table() -> dict[str, Any]:
    """Exact GLS restriction lower bound table for O(1)-vertex deletion on C_7^{box d}.

    Proof: For vertex-transitive G = C_7^{box d}, y = (vartheta(G)/7^d) * 1 lies in TH(G).
    Deleting any D with |D| <= (k-1)*3^d and restricting the PSD moment matrix to S = V\\D
    yields y|_S in TH(G[S]), so:
        vartheta(G[S]) >= (1 - |D|/7^d) * vartheta(G) >= (1 - (k-1)*(3/7)^d) * vartheta(G).
    """
    rows = []
    for d in range(1, 8):
        b = Fraction(3, 7) ** d
        vt_d = VARTHETA_C7**d
        by_del: dict[str, dict[str, Any]] = {}
        for deleted_verts in (1, 2, 3, 5):
            frac = max(Fraction(0, 1), 1 - deleted_verts * b)
            lb = float(frac) * vt_d
            by_del[f"del_{deleted_verts}"] = {
                "ratio_lower_exact": str(frac),
                "ratio_lower_float": round(float(frac), 12),
                "max_margin_fraction_exact": str(min(Fraction(1, 1), deleted_verts * b)),
                "vartheta_sub_lower": round(lb, 6),
            }
        rows.append(
            {
                "d": d,
                "three_over_seven_exact": str(b),
                "three_over_seven_float": round(float(b), 12),
                "three_over_seven_strict_threshold_float": round(
                    float(b * (1 + STRICT_REL_MARGIN_EXACT)), 12
                ),
                "vartheta_pow_d": round(vt_d, 6),
                "floor_vartheta_pow_d": int(math.floor(vt_d)),
                "gls_deletion_bounds": by_del,
            }
        )
    return {
        "theorem": "GLS restriction: vartheta(C_7^d \\ D) >= (1 - |D|/7^d) * vartheta(C_7)^d for |D| <= (k-1)*3^d",
        "map_E1_check_del1_d2_d3_d4": [
            rows[1]["gls_deletion_bounds"]["del_1"]["vartheta_sub_lower"],
            rows[2]["gls_deletion_bounds"]["del_1"]["vartheta_sub_lower"],
            rows[3]["gls_deletion_bounds"]["del_1"]["vartheta_sub_lower"],
        ],
        "rows": rows,
    }


# ---------------------------------------------------------------------------
# Executable C_5 property tester & automated Species 1 claim auditor
# ---------------------------------------------------------------------------

def _test_c5_property(prop: str, threshold: float | None, c5_bank: list[dict[str, Any]]) -> tuple[bool, list[dict[str, Any]]]:
    """Run a claimed universal Species 1 property against all 9 exact C_5 controls.

    Returns (all_survive, counterexamples).
    """
    if prop == "none_graph_specific_c7_only":
        return True, []

    counterexamples: list[dict[str, Any]] = []
    for entry in c5_bank:
        ok = True
        observed: Any = None
        if prop == "is_coset":
            ok = bool(entry["is_coset"])
            observed = entry["is_coset"]
        elif prop == "nontrivial_stabilizer":
            ok = int(entry["translation_stabilizer_order"]) > 1
            observed = entry["translation_stabilizer_order"]
        elif prop == "add_energy_ge_threshold":
            thr = 0.5 if threshold is None else float(threshold)
            ok = float(entry["add_energy_over_M3"]) >= thr - 1e-12
            observed = entry["add_energy_over_M3"]
        elif prop == "ham_wt1_mass_positive":
            ok = float(entry["ham_wt1_share"]) > 1e-12
            observed = entry["ham_wt1_share"]
        elif prop == "ham_wt_le_3_mass_ge_threshold":
            thr = 0.5 if threshold is None else float(threshold)
            ok = float(entry["ham_wt_le3_share"]) >= thr - 1e-12
            observed = entry["ham_wt_le3_share"]
        elif prop == "heavy_gt_0_5M_ge_fraction":
            thr = 0.25 if threshold is None else float(threshold)
            ok = float(entry["heavy_gt_0_5M_over_M"]) >= thr - 1e-12
            observed = entry["heavy_gt_0_5M_over_M"]
        elif prop == "phi_d_strictly_below_1_at_vartheta":
            ok = float(entry["Phi_d_at_vartheta"]) < 1.0 - 1e-9
            observed = entry["Phi_d_at_vartheta"]
        elif prop == "b0_leakage_positive":
            ok = float(entry["b0_power"]) > 1e-12
            observed = entry["b0_power"]
        else:
            return False, [{"code": "UNKNOWN_PROPERTY", "property": prop}]

        if not ok:
            counterexamples.append(
                {
                    "code": entry["name"],
                    "d": entry["d"],
                    "M": entry["M"],
                    "property": prop,
                    "observed": observed,
                    "threshold": threshold,
                }
            )
    return len(counterexamples) == 0, counterexamples


def _finite_num(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _record(checks: list[dict[str, Any]], cid: str, severity: str, passed: bool, observed: Any, required: str) -> None:
    checks.append(
        {
            "id": cid,
            "severity": severity,
            "passed": bool(passed),
            "observed": observed,
            "required": required,
        }
    )


def audit_species1_claim(claim: dict[str, Any], c5_bank: list[dict[str, Any]]) -> dict[str, Any]:
    """Audit one Species 1 claim dict against Pillars A–E."""
    checks: list[dict[str, Any]] = []
    cid = str(claim.get("claim_id", "unnamed"))

    # --- Pillar A: Global all-7^d validity ---
    scope = str(claim.get("scope", "")).strip().lower()
    _record(
        checks,
        "A1_scope_all_7d_certified",
        "HARD_KILL",
        scope == "all_7d_certified",
        scope,
        "scope == 'all_7d_certified' (not empirical_record_only or sampled_subset)",
    )

    mechanism = str(claim.get("mechanism", "")).strip().lower()
    k_deleted = claim.get("o1_vertices_deleted", 0)
    uses_o1_del = (
        mechanism in {"o1_vertex_deletion", "fixed_level_lasserre_terwilliger"}
        or (isinstance(k_deleted, (int, float)) and not isinstance(k_deleted, bool) and k_deleted > 0)
    )
    _record(
        checks,
        "A2_no_o1_vertex_deletion",
        "HARD_KILL",
        not uses_o1_del,
        {"mechanism": mechanism, "o1_vertices_deleted": k_deleted},
        "must not derive from O(1)-vertex deletion / fixed-level conditioning",
    )

    uses_codim_r = bool(claim.get("uses_codim_r_slab_only", False)) or mechanism == "codim_r_slab_only"
    _record(
        checks,
        "A3_no_codim_r_slab_only",
        "HARD_KILL",
        not uses_codim_r,
        uses_codim_r,
        "must not derive solely from fixing r=O(1) coordinates",
    )

    uses_deg2 = bool(claim.get("degree_2_only", False)) or mechanism == "degree_2_rlt_shor"
    _record(
        checks,
        "A4_not_degree2_saturated",
        "HARD_KILL",
        not uses_deg2,
        uses_deg2,
        "must break degree-2 RLT/Shor/2-point LP saturation wall (d>=4)",
    )

    all_d_cert = bool(claim.get("all_d_certified", False))
    breaks_d5 = bool(claim.get("addresses_d5_sign_flip", False))
    _record(
        checks,
        "A5_beyond_d5_sign_flip_or_labeled_finite",
        "HARD_KILL",
        (not all_d_cert) or breaks_d5,
        {"all_d_certified": all_d_cert, "addresses_d5_sign_flip": breaks_d5},
        "all_d_certified=true requires explicitly handling the d=5 w(chi)>2^d sign flip",
    )

    # --- Pillar B: C_5 over-kill immunity ---
    prop = str(claim.get("c5_property_tested", "")).strip()
    thr = claim.get("c5_property_threshold")
    c5_ok, c5_cx = _test_c5_property(prop, thr, c5_bank) if prop else (False, [{"code": "MISSING_PROPERTY"}])

    def _family_ok(fam_prefix: str) -> bool:
        return not any(cx.get("code", "").startswith(fam_prefix) for cx in c5_cx)

    def _exact_ok(code_name: str) -> bool:
        return not any(cx.get("code") == code_name for cx in c5_cx)

    _record(checks, "B1_c5_2_linear_survives", "HARD_KILL", bool(prop) and _exact_ok("C5^2_linear"),
            [c for c in c5_cx if c.get("code") == "C5^2_linear"], "no false kill on C5^2_linear")
    _record(checks, "B2_c5_4_linear_survives", "HARD_KILL", bool(prop) and _exact_ok("C5^4_linear"),
            [c for c in c5_cx if c.get("code") == "C5^4_linear"], "no false kill on C5^4_linear")
    _record(checks, "B3_c5_4_keyed_flat_survives", "HARD_KILL",
            bool(prop) and _exact_ok("C5^4_keyed_flat_cal") and _exact_ok("C5^4_keyed_flat_double"),
            [c for c in c5_cx if "C5^4_keyed_flat" in c.get("code", "")],
            "no false kill on C5^4 nonlinear keyed-flat")
    _record(checks, "B4_c5_4_two_slope_survives", "HARD_KILL", bool(prop) and _exact_ok("C5^4_two_slope"),
            [c for c in c5_cx if c.get("code") == "C5^4_two_slope"],
            "no false kill on C5^4_two_slope (stab=1)")
    _record(checks, "B5_c5_6_linear_survives", "HARD_KILL", bool(prop) and _exact_ok("C5^6_linear"),
            [c for c in c5_cx if c.get("code") == "C5^6_linear"], "no false kill on C5^6_linear")
    _record(checks, "B6_c5_6_keyed_flat_survives", "HARD_KILL",
            bool(prop) and _exact_ok("C5^6_keyed_flat_prod")
            and _exact_ok("C5^6_keyed_flat_nested")
            and _exact_ok("C5^6_keyed_flat_full"),
            [c for c in c5_cx if "C5^6_keyed_flat" in c.get("code", "")],
            "no false kill on C5^6 nonlinear keyed-flat")
    _record(checks, "B7_no_universal_c5_violated_premise", "HARD_KILL", bool(prop) and c5_ok,
            {"property": prop, "counterexample_count": len(c5_cx), "counterexamples": c5_cx[:4]},
            "0 counterexamples across all 9 exact C_5^{2,4,6} benchmark codes")

    # --- Pillar C: Exact rational separation from (3/7)^d at d=5,6,7 ---
    vals = claim.get("values")
    metric_name = claim.get("metric_name", "")
    direction = str(claim.get("direction", "")).strip().lower()
    dims_ok = (
        isinstance(vals, dict)
        and isinstance(metric_name, str)
        and len(metric_name.strip()) >= 5
        and direction == "higher_is_better"
        and all(_finite_num(vals.get(f"d{d}")) for d in (4, 5, 6, 7))
    )
    _record(
        checks,
        "C1_finite_higher_is_better_d4_d5_d6_d7",
        "HARD_KILL",
        dims_ok,
        {"metric_name": metric_name, "direction": direction, "values": vals},
        "named higher_is_better metric with finite values at d=4,5,6,7",
    )

    if dims_ok:
        ratios: dict[str, float] = {}
        exact_beats: dict[str, bool] = {}
        rounding_ok = True
        for d in (4, 5, 6, 7):
            vf = Fraction(str(float(vals[f"d{d}"])))
            base = Fraction(3, 7) ** d
            ratios[f"d{d}"] = float(vf / base)
            if d in (5, 6, 7):
                strict_thr = base * (1 + STRICT_REL_MARGIN_EXACT)
                exact_beats[f"d{d}"] = vf > strict_thr
                if abs(float(vf - base)) / float(base) <= STRICT_REL_MARGIN_FLOAT:
                    rounding_ok = False
        _record(
            checks,
            "C2_exact_rational_beat_d5_d6_d7",
            "HARD_KILL",
            all(exact_beats.values()),
            {"beats": exact_beats, "ratio_to_3_over_7_pow_d": {k: round(v, 8) for k, v in ratios.items()}},
            "exact Fraction(str(val)) > (3/7)^d * (1 + 1e-9) at d=5,6,7",
        )
        # Scaling diagnostic: catches constant-multiple C * (3/7)^d bypasses!
        # Check if ratio r_d = m_d / (3/7)^d is strictly growing across d=5 -> 6 -> 7
        r4, r5, r6, r7 = ratios["d4"], ratios["d5"], ratios["d6"], ratios["d7"]
        growth_5_to_7 = (r6 > r5 * 1.05) and (r7 > r6 * 1.05)
        flat_or_decaying = (r7 <= r5 * 1.05)
        _record(
            checks,
            "C3_anti_constant_multiple_scaling",
            "SOFT_WARNING",
            growth_5_to_7 and not flat_or_decaying,
            {
                "ratios_d4_d5_d6_d7": {k: round(v, 6) for k, v in ratios.items()},
                "step_ratios_m_d_over_m_dm1": {
                    "d5_over_d4": round(float(vals["d5"]) / float(vals["d4"]), 6) if float(vals["d4"]) > 0 else None,
                    "d6_over_d5": round(float(vals["d6"]) / float(vals["d5"]), 6) if float(vals["d5"]) > 0 else None,
                    "d7_over_d6": round(float(vals["d7"]) / float(vals["d6"]), 6) if float(vals["d6"]) > 0 else None,
                },
                "local_decay_step": round(3.0 / 7.0, 6),
            },
            "r_d = m_d/(3/7)^d should grow across d=5,6,7 (flat r_d flags C*(3/7)^d O(1)-deletion signature)",
        )
        _record(
            checks,
            "C4_no_rounding_cheat",
            "HARD_KILL",
            rounding_ok,
            {f"d{d}": float(vals[f"d{d}"]) for d in (5, 6, 7)},
            "values must clear (3/7)^d by relative > 1e-9",
        )
    else:
        for cid_c, sev_c in (
            ("C2_exact_rational_beat_d5_d6_d7", "HARD_KILL"),
            ("C3_anti_constant_multiple_scaling", "SOFT_WARNING"),
            ("C4_no_rounding_cheat", "HARD_KILL"),
        ):
            _record(checks, cid_c, sev_c, False, "skipped_invalid_values", "requires valid C1")

    alpha_ub = claim.get("claimed_alpha_upper_bounds")
    if isinstance(alpha_ub, dict) and alpha_ub:
        conflicts = {}
        for d in (4, 5, 6, 7):
            key = f"d{d}"
            if key in alpha_ub and _finite_num(alpha_ub[key]):
                if float(alpha_ub[key]) < MIN_VERIFIED_ALPHA_C7[d] - 1e-9:
                    conflicts[key] = {"claimed_ub": alpha_ub[key], "verified_record": MIN_VERIFIED_ALPHA_C7[d]}
        _record(
            checks,
            "C5_no_record_code_conflict",
            "HARD_KILL",
            len(conflicts) == 0,
            conflicts or "no conflicts with staged verified records",
            f"alpha_ub >= {MIN_VERIFIED_ALPHA_C7} (note map E3 d6=1118)",
        )
    else:
        _record(
            checks,
            "C5_no_record_code_conflict",
            "HARD_KILL",
            True,
            "no_explicit_alpha_ub_claimed",
            "if explicit alpha_ub given, must not contradict verified 0-conflict records",
        )

    # --- Pillar D: Bucket closure & refuted premises ---
    buckets = claim.get("closest_buckets")
    why_not = claim.get("why_not_closed", "")
    b_ok = (
        isinstance(buckets, list)
        and len(buckets) > 0
        and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= 28 for x in buckets)
        and isinstance(why_not, str)
        and len(why_not.strip()) >= 40
    )
    _record(
        checks,
        "D1_bucket_attestation",
        "HARD_KILL",
        b_ok,
        {"closest_buckets": buckets, "why_not_closed_len": len(why_not) if isinstance(why_not, str) else 0},
        "non-empty closest_buckets in 1..28 + why_not_closed >= 40 chars",
    )

    _record(
        checks,
        "D2_not_auto_rejected_family",
        "HARD_KILL",
        mechanism not in AUTO_REJECTED_MECHANISMS,
        mechanism,
        f"mechanism not in {sorted(AUTO_REJECTED_MECHANISMS)}",
    )

    premises = claim.get("relies_on_premises", [])
    bad_premises = [p for p in (premises if isinstance(premises, list) else []) if p in REFUTED_STRUCTURAL_PREMISES]
    _record(
        checks,
        "D3_no_refuted_r1_r2_r3_premise",
        "HARD_KILL",
        len(bad_premises) == 0,
        bad_premises,
        "must not rely on refuted universal claims R1, R2, or R3",
    )

    # --- Pillar E: Evidence classification & falsifier ---
    status = claim.get("status", "")
    _record(
        checks,
        "E1_evidence_classification",
        "HARD_KILL",
        status in VALID_STATUS_VOCAB,
        status,
        f"one of {sorted(VALID_STATUS_VOCAB)}",
    )
    falsifier = claim.get("falsifier", "")
    _record(
        checks,
        "E2_falsifier_present",
        "HARD_KILL",
        isinstance(falsifier, str) and len(falsifier.strip()) >= 15,
        falsifier,
        "concrete falsifier string (>= 15 chars)",
    )

    hard_fails = [c["id"] for c in checks if not c["passed"] and c["severity"] == "HARD_KILL"]
    soft_warns = [c["id"] for c in checks if not c["passed"] and c["severity"] == "SOFT_WARNING"]
    return {
        "claim_id": cid,
        "verdict": "PASS" if not hard_fails else "FAIL",
        "hard_failures": hard_fails,
        "soft_warnings": soft_warns,
        "checks": checks,
    }


def _verify_candidate_v7_bypass_demo() -> dict[str, Any]:
    """Demonstrate that m_d = 2*(3/7)^d passes verify_candidate.py's (3/7)^d inequality
    at d=5,6,7 despite being an O(1)-vertex-deletion bound that vanishes as d -> inf."""
    entries = []
    for d in (4, 5, 6, 7):
        base = Fraction(3, 7) ** d
        two_base = 2 * base
        thr = base * (1 + STRICT_REL_MARGIN_EXACT)
        entries.append(
            {
                "d": d,
                "baseline_3_7_pow_d": float(base),
                "two_times_baseline": float(two_base),
                "passes_v7_inequality": two_base > thr,
                "ratio_to_baseline": 2.0,
            }
        )
    return {
        "formula": "m_d = 2 * (3/7)^d (e.g. conditioning on k-1=2 vertices -> vartheta_k / vartheta^d >= 1 - 2*(3/7)^d -> 1)",
        "passes_v7_at_d5_d6_d7": all(e["passes_v7_inequality"] for e in entries if e["d"] >= 5),
        "asymptotic_limit": 0.0,
        "entries": entries,
    }


def run_synthetic_selftests(c5_bank: list[dict[str, Any]]) -> dict[str, Any]:
    """14 synthetic adversarial test cases verifying every audit rule fires accurately."""
    def _base(**overrides: Any) -> dict[str, Any]:
        obj: dict[str, Any] = {
            "claim_id": "synthetic_base",
            "metric_name": "synthetic_global_margin",
            "direction": "higher_is_better",
            "scope": "all_7d_certified",
            "mechanism": "growing_degree_global_bound",
            "o1_vertices_deleted": 0,
            "uses_codim_r_slab_only": False,
            "degree_2_only": False,
            "all_d_certified": True,
            "addresses_d5_sign_flip": True,
            "c5_property_tested": "none_graph_specific_c7_only",
            "values": {"d4": 0.05, "d5": 0.05, "d6": 0.05, "d7": 0.05},
            "closest_buckets": [20, 27],
            "why_not_closed": "Synthetic positive-control schema breaking both degree-2 saturation and fixed-level conditioning.",
            "relies_on_premises": [],
            "status": "conjecture",
            "falsifier": "Exhibit a valid point in P_d(rho) with margin below 0.05.",
        }
        obj.update(overrides)
        return obj

    b = {d: float(Fraction(3, 7) ** d) for d in (4, 5, 6, 7)}
    cases = [
        (
            "trap_01_o1_vertex_deletion_k2_exact_boundary",
            _base(
                claim_id="trap_01",
                mechanism="o1_vertex_deletion",
                o1_vertices_deleted=1,
                values={f"d{d}": b[d] for d in (4, 5, 6, 7)},
            ),
            "FAIL",
            ["A2_no_o1_vertex_deletion", "C2_exact_rational_beat_d5_d6_d7", "C4_no_rounding_cheat"],
        ),
        (
            "trap_02_o1_vertex_deletion_k3_v7_bypass",
            _base(
                claim_id="trap_02",
                mechanism="o1_vertex_deletion",
                o1_vertices_deleted=2,
                values={f"d{d}": 2.0 * b[d] for d in (4, 5, 6, 7)},
            ),
            "FAIL",
            ["A2_no_o1_vertex_deletion"],
        ),
        (
            "trap_03_rounding_epsilon_cheat",
            _base(
                claim_id="trap_03",
                values={f"d{d}": b[d] * (1.0 + 1e-12) for d in (4, 5, 6, 7)},
            ),
            "FAIL",
            ["C2_exact_rational_beat_d5_d6_d7", "C4_no_rounding_cheat"],
        ),
        (
            "trap_04_empirical_record_only_mislabel",
            _base(
                claim_id="trap_04",
                scope="empirical_record_only",
                all_d_certified=True,
                addresses_d5_sign_flip=False,
            ),
            "FAIL",
            ["A1_scope_all_7d_certified", "A5_beyond_d5_sign_flip_or_labeled_finite"],
        ),
        (
            "trap_05_degree2_rlt2_saturation_claim",
            _base(
                claim_id="trap_05",
                mechanism="degree_2_rlt_shor",
                degree_2_only=True,
            ),
            "FAIL",
            ["A4_not_degree2_saturated", "D2_not_auto_rejected_family"],
        ),
        (
            "trap_06_c5_coset_linearity_overkill",
            _base(claim_id="trap_06", c5_property_tested="is_coset"),
            "FAIL",
            ["B3_c5_4_keyed_flat_survives", "B4_c5_4_two_slope_survives", "B6_c5_6_keyed_flat_survives", "B7_no_universal_c5_violated_premise"],
        ),
        (
            "trap_07_c5_add_energy_overkill",
            _base(claim_id="trap_07", c5_property_tested="add_energy_ge_threshold", c5_property_threshold=0.25),
            "FAIL",
            ["B6_c5_6_keyed_flat_survives", "B7_no_universal_c5_violated_premise"],
        ),
        (
            "trap_08_c5_stabilizer_overkill",
            _base(claim_id="trap_08", c5_property_tested="nontrivial_stabilizer"),
            "FAIL",
            ["B4_c5_4_two_slope_survives", "B7_no_universal_c5_violated_premise"],
        ),
        (
            "trap_09_c5_wt1_mass_overkill",
            _base(claim_id="trap_09", c5_property_tested="ham_wt1_mass_positive"),
            "FAIL",
            ["B1_c5_2_linear_survives", "B3_c5_4_keyed_flat_survives", "B6_c5_6_keyed_flat_survives", "B7_no_universal_c5_violated_premise"],
        ),
        (
            "trap_10_refuted_r1_full_rank_premise",
            _base(claim_id="trap_10", relies_on_premises=["universal_full_rank_heavy_modes_R1"]),
            "FAIL",
            ["D3_no_refuted_r1_r2_r3_premise"],
        ),
        (
            "trap_11_c5_b0_leakage_overkill",
            _base(claim_id="trap_11", c5_property_tested="b0_leakage_positive"),
            "FAIL",
            ["B1_c5_2_linear_survives", "B3_c5_4_keyed_flat_survives", "B6_c5_6_keyed_flat_survives", "B7_no_universal_c5_violated_premise"],
        ),
        (
            "trap_12_record_code_conflict_d7",
            _base(claim_id="trap_12", claimed_alpha_upper_bounds={"d7": 3600}),
            "FAIL",
            ["C5_no_record_code_conflict"],
        ),
        (
            "trap_13_c5_heavy_mode_fraction_overkill",
            _base(claim_id="trap_13", c5_property_tested="heavy_gt_0_5M_ge_fraction", c5_property_threshold=0.2),
            "FAIL",
            ["B3_c5_4_keyed_flat_survives", "B6_c5_6_keyed_flat_survives", "B7_no_universal_c5_violated_premise"],
        ),
        (
            "positive_control_compliant_schema_only",
            _base(claim_id="positive_control_schema_only"),
            "PASS",
            [],
        ),
    ]

    results = []
    all_ok = True
    for name, claim, exp_verdict, exp_hard in cases:
        res = audit_species1_claim(claim, c5_bank)
        verdict_ok = res["verdict"] == exp_verdict
        hard_ok = all(h in res["hard_failures"] for h in exp_hard)
        if exp_verdict == "PASS":
            hard_ok = len(res["hard_failures"]) == 0 and len(res["soft_warnings"]) == 0
        passed = verdict_ok and hard_ok
        if not passed:
            all_ok = False
        results.append(
            {
                "test": name,
                "expected_verdict": exp_verdict,
                "observed_verdict": res["verdict"],
                "expected_hard_failures": exp_hard,
                "observed_hard_failures": res["hard_failures"],
                "soft_warnings": res["soft_warnings"],
                "test_passed": passed,
            }
        )
    # Also verify trap_02 triggers the C3 soft warning specifically
    t2 = next(r for r in results if r["test"] == "trap_02_o1_vertex_deletion_k3_v7_bypass")
    c3_caught_t2 = "C3_anti_constant_multiple_scaling" in t2["soft_warnings"]
    if not c3_caught_t2:
        all_ok = False
    return {
        "total": len(results),
        "passed": sum(1 for r in results if r["test_passed"]),
        "all_passed": all_ok,
        "trap_02_c3_scaling_warning_fired": c3_caught_t2,
        "cases": results,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", help="Audit an external Species 1 claim JSON file against Pillars A-E")
    parser.add_argument("--out", help="Write JSON output to this file path")
    args = parser.parse_args(argv)

    c5_bank = build_c5_control_bank()

    if args.audit:
        claim_path = Path(args.audit)
        claim = json.loads(claim_path.read_text(encoding="utf-8"))
        report = {
            "protocol_version": PROTOCOL_VERSION,
            "audited_file": str(claim_path),
            "evaluated_at_utc": datetime.now(timezone.utc).isoformat(),
            "result": audit_species1_claim(claim, c5_bank),
        }
        text = json.dumps(report, indent=2)
        if args.out:
            Path(args.out).write_text(text + "\n", encoding="utf-8")
        print(text)
        return 0 if report["result"]["verdict"] == "PASS" else 2

    c7_records = verify_staged_c7_records()
    local_table = build_local_deletion_table()
    bypass_demo = _verify_candidate_v7_bypass_demo()
    selftests = run_synthetic_selftests(c5_bank)

    # Cross-check exact GLS del_1 lower bounds against MASTER_OBSTRUCTION_MAP §6 E1
    e1_vals = local_table["map_E1_check_del1_d2_d3_d4"]
    e1_expected = [8.985237, 33.642745, 117.065010]
    e1_match = all(abs(a - b) < 1e-6 for a, b in zip(e1_vals, e1_expected))
    assert e1_match, f"E1 mismatch: {e1_vals} vs {e1_expected}"
    assert selftests["all_passed"], "One or more synthetic self-tests failed"

    report = {
        "protocol_version": PROTOCOL_VERSION,
        "agent": "p6_w21",
        "pod": "pod6_redteam",
        "evaluated_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": "computer-assisted (exact arithmetic)",
        "is_candidate": False,
        "gate_passed": False,
        "summary": {
            "c5_controls_verified": len(c5_bank),
            "staged_c7_records_verified": len(c7_records),
            "selftests_passed": f"{selftests['passed']}/{selftests['total']}",
            "map_E1_gls_bounds_exact_match": e1_match,
            "v7_constant_multiple_bypass_confirmed": bypass_demo["passes_v7_at_d5_d6_d7"],
            "map_E3_note": f"Staged d=6 witness is M=1109; map §6 E3 records M=1118 elsewhere (not staged in prompt list).",
        },
        "v7_bypass_demonstration": bypass_demo,
        "local_deletion_gls_table": local_table,
        "c5_control_bank": c5_bank,
        "staged_c7_records_verified": c7_records,
        "synthetic_selftests": selftests,
    }

    text = json.dumps(report, indent=2)
    if args.out:
        Path(args.out).write_text(text + "\n", encoding="utf-8")
    print(json.dumps(report["summary"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
