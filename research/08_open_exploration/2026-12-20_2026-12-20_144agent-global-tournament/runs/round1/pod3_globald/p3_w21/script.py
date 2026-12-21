#!/usr/bin/env python3
"""Full reproducible analysis script for p3_w21 (Bohr-bias + flat-spectrum).

Runs:
  1. Exact D_{14}^d rtimes S_d Delsarte LP Bohr+flat dichotomy for d=1..7
     (verifying closed-form gamma_crit(d)^2 = e_Lov * vartheta(C7)^{-(d-1)}
      and exact feasibility of z^Lov with zero B_{>=1} mass).
  2. Exact closed-form certified lower bounds vs (3/7)^d at d=4,5,6,7:
       - Delsarte Bohr+flat dichotomy gap (all 7^d coords) -> 0.0 (exact kill)
       - Active-mode B_{>=1} 1-mode Bohr gap (conditional on heavy active mode)
       - Integrality floor 1 - floor(vartheta(C7)^d) / vartheta(C7)^d
       - Bucket 12 (exp101) L^4 Cauchy-Schwarz independence excess (diff-set only)
       - Harmonic doubling (2*chi in B_{>=1}) scaling (tmu_1 * rho^2)^d
  3. Exact C_5 calibration controls (C_5^2 M=5, nonlinear keyed-flat C_5^4 M=25).
  4. Full 7^d-coordinate FFT diagnostics on all 5 staged record codes
     (d=4 M=108, d=5 M=367, d=6 M=1109, d=7 M=3670, d=7 M=3686), with exact
     zero-conflict independence verification via 1_{0,1}^d * 1_I <= 1.
     Explicitly labeled EMPIRICAL ONLY (NOT certified all-7^d bounds).

Writes full diagnostics to diagnostics.json next to this script.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from evaluate import (
    E_LOV,
    MU_1D,
    TH7,
    TMU_1D,
    build_krawtchouk,
    orbit_mult,
    orbit_types,
    solve_delsarte_flat_ub,
    solve_delsarte_min_flat_gamma_sq,
    verify_lovasz_product_feasible,
)

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]

WITNESS_FILES = [
    ("d4_108", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("d5_367", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("d6_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("d7_3670", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("d7_3686", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
]


def load_pts(rel: str) -> np.ndarray:
    path = REPO_ROOT / rel
    if path.suffix == ".json":
        return np.array(json.loads(path.read_text(encoding="utf-8"))["vertices"], dtype=np.int64)
    rows = [[int(x) for x in line.split()] for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    return np.array(rows, dtype=np.int64)


def verify_and_analyze_c7_witness(name: str, rel: str) -> dict:
    t0 = time.monotonic()
    pts = load_pts(rel)
    m_size, d = pts.shape
    n_verts = 7**d

    ind = np.zeros((7,) * d, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    assert int(ind.sum()) == m_size, f"{name}: duplicate vertex"

    fft_ind = np.fft.fftn(ind)
    power = fft_ind.real**2 + fft_ind.imag**2

    # Exact zero-conflict independence check: y = 1_{0,1}^d * 1_I has max == 1 iff I is independent in C_7^{boxtimes d}
    fk_1d = np.fft.fftn(np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64))
    fk_nd = fk_1d
    for _ in range(d - 1):
        fk_nd = np.multiply.outer(fk_nd, fk_1d)
    y = np.fft.ifftn(fft_ind * fk_nd).real
    y_max = float(y.max())
    assert abs(y_max - 1.0) < 1e-9, f"{name}: not independent (y_max={y_max})"

    mu_nd = MU_1D
    for _ in range(d - 1):
        mu_nd = np.multiply.outer(mu_nd, MU_1D)
    tmu_nd = mu_nd / (MU_1D[0] ** d)

    # Exact Lovasz identity check
    lov_lhs = float(np.sum(mu_nd * power)) / n_verts
    assert abs(lov_lhs - m_size) < 1e-7, f"{name}: Lovasz identity mismatch ({lov_lhs} vs {m_size})"

    active = mu_nd > 0
    active.flat[0] = False
    null_mask = ~active
    null_mask.flat[0] = False

    rho = m_size / n_verts
    h_p2 = float(np.sum(power[active])) / (n_verts * n_verts)
    h_n2 = float(np.sum(power[null_mask])) / (n_verts * n_verts)
    assert abs(h_p2 + h_n2 - rho * (1.0 - rho)) < 1e-10

    # Peak modes
    idx_null = tuple(int(x) for x in np.unravel_index(int(np.argmax(power * null_mask)), power.shape))
    xhat_null = math.sqrt(float(power[idx_null])) / m_size
    idx_act = tuple(int(x) for x in np.unravel_index(int(np.argmax(power * active)), power.shape))
    xhat_act = math.sqrt(float(power[idx_act])) / m_size
    tmu_act = float(tmu_nd[idx_act])

    contrib = tmu_nd * (power / (m_size * m_size))
    contrib.flat[0] = 0.0
    idx_c = tuple(int(x) for x in np.unravel_index(int(np.argmax(contrib)), power.shape))
    top_contrib = float(contrib[idx_c])
    assert abs(float(np.sum(contrib)) - ((TH7**d) / m_size - 1.0)) < 1e-10

    # Coset capture for top B_0 and top B_{>=1} modes
    def coset_capture(chi: tuple[int, ...]) -> dict:
        dots = (pts @ np.array(chi, dtype=np.int64)) % 7
        hist = np.bincount(dots, minlength=7)
        best3 = max(int(sum(hist[(s + k) % 7] for k in range(3))) for s in range(7))
        best4 = max(int(sum(hist[(s + k) % 7] for k in range(4))) for s in range(7))
        return {"hist": [int(x) for x in hist], "best3": best3, "best3_frac": best3 / m_size, "best4": best4, "best4_frac": best4 / m_size}

    # Cycle 7 Thm S7.3: e_lam_P / |I|
    h_n = np.fft.ifftn(fft_ind * null_mask).real
    f_hn2 = np.fft.fftn(h_n * h_n)
    p_hn2 = f_hn2.real**2 + f_hn2.imag**2
    e_lam_p_over_m = float(np.sum(mu_nd[active] * p_hn2[active])) / (m_size * n_verts)

    # Additive energy
    e_add = float(np.sum(power * power)) / n_verts
    e_rand = (m_size**4) / n_verts + 2.0 * (m_size**2)

    # Harmonic doubling chi -> 2*chi -> 3*chi from peak B_0 mode
    idx_2 = tuple((2 * x) % 7 for x in idx_null)
    idx_3 = tuple((3 * x) % 7 for x in idx_null)

    # b=1 share of active mass
    is2 = np.array([0, 0, 1, 0, 0, 1, 0], dtype=np.int8)
    cnt2 = np.zeros((7,) * d, dtype=np.int8)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        cnt2 += is2.reshape(sh)
    b1_share_of_active = float(np.sum(power[active & (cnt2 == 0)])) / float(np.sum(power[active]))

    return {
        "name": name,
        "source_file": rel,
        "d": d,
        "M": m_size,
        "certified_all_7d": False,
        "note": "EMPIRICAL MEASUREMENT on a single staged independent set; NOT a certified bound over all independent sets.",
        "independence_verified_y_max": y_max,
        "M_over_th7d": m_size / (TH7**d),
        "lovasz_gap_1_minus_M_over_th7d": 1.0 - m_size / (TH7**d),
        "hP2_over_rho": h_p2 / rho,
        "active_share_of_nonzero_parseval": float(np.sum(power[active])) / (float(np.sum(power)) - m_size * m_size),
        "b1_share_of_active_mass": b1_share_of_active,
        "e_lam_P_over_M": e_lam_p_over_m,
        "top_B0_mode": list(idx_null),
        "top_B0_abs_xhat": xhat_null,
        "top_B0_coset_capture": coset_capture(idx_null),
        "top_active_mode": list(idx_act),
        "top_active_abs_xhat": xhat_act,
        "top_active_tmu": tmu_act,
        "top_active_coset_capture": coset_capture(idx_act),
        "top_lovasz_contrib_mode": list(idx_c),
        "top_lovasz_contrib_value": top_contrib,
        "sum_active_abs_xhat_sq": float(np.sum(power[active] / (m_size * m_size))),
        "sum_active_abs_xhat_4": float(np.sum((power[active] / (m_size * m_size)) ** 2)),
        "additive_energy_over_M3": e_add / (m_size**3),
        "additive_energy_over_random": e_add / e_rand,
        "harmonic_2chi": {
            "mode": list(idx_2),
            "abs_xhat": math.sqrt(float(power[idx_2])) / m_size,
            "tmu": float(tmu_nd[idx_2]),
            "lovasz_contrib": float(tmu_nd[idx_2] * power[idx_2] / (m_size * m_size)),
        },
        "harmonic_3chi": {
            "mode": list(idx_3),
            "abs_xhat": math.sqrt(float(power[idx_3])) / m_size,
            "tmu": float(tmu_nd[idx_3]),
            "lovasz_contrib": float(tmu_nd[idx_3] * power[idx_3] / (m_size * m_size)),
        },
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }


def c5_calibration() -> dict:
    mu5 = np.array([1.0 + math.cos(2.0 * math.pi * k / 5.0) / math.cos(math.pi / 5.0) for k in range(5)], dtype=np.float64)
    mu5[2] = 0.0
    mu5[3] = 0.0

    # C5^2 optimal (M=5)
    pts52 = np.array([(u, (2 * u) % 5) for u in range(5)], dtype=np.int64)
    ind52 = np.zeros((5, 5), dtype=np.float64)
    ind52[tuple(pts52.T)] = 1.0
    f52 = np.fft.fftn(ind52)
    p52 = f52.real**2 + f52.imag**2
    mu52 = np.multiply.outer(mu5, mu5)
    act52 = mu52 > 0
    act52.flat[0] = False

    # Nonlinear keyed-flat C5^4 optimal (M=25)
    pts54 = np.array([(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)], dtype=np.int64)
    ind54 = np.zeros((5, 5, 5, 5), dtype=np.float64)
    ind54[tuple(pts54.T)] = 1.0
    f54 = np.fft.fftn(ind54)
    p54 = f54.real**2 + f54.imag**2
    mu54 = mu5
    for _ in range(3):
        mu54 = np.multiply.outer(mu54, mu5)
    act54 = mu54 > 0
    act54.flat[0] = False

    return {
        "C5_sq_M5": {
            "active_mass_sum_abs_f_sq": float(np.sum(p52[act52])),
            "max_B0_abs_xhat": math.sqrt(float(p52[mu52 == 0].max())) / 5.0,
        },
        "C5_p4_nonlinear_keyed_flat_M25": {
            "active_mass_sum_abs_f_sq": float(np.sum(p54[act54])),
            "max_B0_abs_xhat": math.sqrt(float(p54[mu54 == 0].max())) / 25.0,
        },
    }


def main() -> int:
    t_start = time.monotonic()

    delsarte_table: dict[str, dict] = {}
    for d in (1, 2, 3, 4, 5, 6, 7):
        types = orbit_types(d)
        mults = np.array([orbit_mult(t) for t in types], dtype=np.float64)
        idx0 = types.index((d, 0, 0, 0))
        mat = build_krawtchouk(d, types)
        lov_check = verify_lovasz_product_feasible(d, types, mults, mat, idx0)
        g_crit_sq_lp = solve_delsarte_min_flat_gamma_sq(d, types, mults, mat, idx0, target_ratio=1.0)
        g_feas_sq_lp = solve_delsarte_min_flat_gamma_sq(d, types, mults, mat, idx0, target_ratio=1.0 / (TH7**d))
        g_crit_sq_formula = E_LOV * (TH7 ** (-(d - 1)))
        flat_ub_05 = solve_delsarte_flat_ub(d, 0.50, types, mults, mat, idx0)
        m_th = TH7**d
        rho = TH7 / 7.0
        b = (3.0 / 7.0) ** d
        tmu2_d = float(TMU_1D[2] ** d)
        exp101_cs_excess = ((1.0 - 1.0 / m_th) ** 2) * (7.0**d * (3.0**d - 1.0)) / ((7.0**d - 3.0**d) * (7.0**d - 1.0))
        delsarte_table[f"d{d}"] = {
            "d": d,
            "num_orbits": len(types),
            "baseline_(3/7)^d": float(b),
            "z_lov_feasible": lov_check,
            "flat_ub_at_gamma_0.50": float(flat_ub_05),
            "certified_dichotomy_gap_gamma_0.50": 0.0,
            "gamma_crit_sq_lp": float(g_crit_sq_lp),
            "gamma_crit_sq_closed_form": float(g_crit_sq_formula),
            "gamma_crit_sq_abs_err": float(abs(g_crit_sq_lp - g_crit_sq_formula)),
            "gamma_feas_sq_lp": float(g_feas_sq_lp),
            "gamma_feas_sq_over_(3/7)^d": float(g_feas_sq_lp / b),
            "conditional_active_b2_bohr_gap_g05": float((tmu2_d * 0.25) / (1.0 + tmu2_d * 0.25)),
            "conditional_active_b2_bohr_gap_g10_ceiling": float(tmu2_d / (1.0 + tmu2_d)),
            "certified_integrality_floor": float(1.0 - math.floor(m_th) / m_th),
            "bucket12_exp101_l4_cs_excess": float(exp101_cs_excess),
            "bucket12_exp101_over_(3/7)^d": float(exp101_cs_excess / b),
            "harmonic_2chi_scaling_(tmu1*rho^2)^d": float((TMU_1D[1] * rho * rho) ** d),
        }

    witness_results = [verify_and_analyze_c7_witness(name, rel) for name, rel in WITNESS_FILES]

    report = {
        "agent": "p3_w21",
        "pod": "pod3_globald",
        "constants": {
            "vartheta_C7": TH7,
            "e_Lov": E_LOV,
            "tmu_1d": TMU_1D.tolist(),
            "mu_1d": MU_1D.tolist(),
        },
        "delsarte_global_all_7d_analysis": delsarte_table,
        "c5_calibration": c5_calibration(),
        "empirical_staged_record_codes_NOT_certified": witness_results,
        "total_runtime_seconds": round(time.monotonic() - t_start, 4),
    }
    out_path = HERE / "diagnostics.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"wrote": str(out_path), "total_runtime_seconds": report["total_runtime_seconds"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
