#!/usr/bin/env python3
"""Species-1 evaluator for p3_w21: Bohr-bias + flat-spectrum global-in-d metric.

Computes the exact certified all-7^d-coordinate lower bound on the Lovasz gap
    gap(I) = 1 - |I| / vartheta(C_7)^d
given by the D_{14}^d rtimes S_d orbit-reduced Delsarte LP coupled with the
Bohr-bias vs flat-spectrum dichotomy at threshold gamma in (0, 1):
  - Flat branch: max_{chi != 0} |xhat(chi)| <= gamma
  - Bohr branch: exists chi* != 0 with |xhat(chi*)| >= gamma

Also computes the exact closed-form & LP-verified flat-spectrum critical
threshold gamma_crit(d)^2 = e_Lov * vartheta(C_7)^{-(d-1)}, the exact
conditional 1-mode active (B_{>=1}) Bohr-bias lower bounds, and the exact
integrality floor. Every number returned in ``values`` is a TRUE certified
all-7^d-coordinate bound (never an empirical witness measurement and never
an amplitude square-root rescaling).
"""
from __future__ import annotations

import json
import math
import numpy as np
from scipy.optimize import linprog

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
E_LOV = 1.0 / (2.0 * math.cos(math.pi / 7.0))
MU_1D = np.array(
    [1.0 + math.cos(2.0 * math.pi * k / 7.0) / math.cos(math.pi / 7.0) for k in range(7)],
    dtype=np.float64,
)
MU_1D[3] = 0.0
MU_1D[4] = 0.0
TMU_1D = MU_1D / MU_1D[0]

REPS = ((0,), (1, 6), (2, 5), (3, 4))
C1 = np.array(
    [
        [sum(math.cos(2.0 * math.pi * REPS[i][0] * chi / 7.0) for chi in REPS[j]) for j in range(4)]
        for i in range(4)
    ],
    dtype=np.float64,
)


def orbit_types(d: int) -> list[tuple[int, int, int, int]]:
    return [
        (n0, n1, n2, d - n0 - n1 - n2)
        for n0 in range(d + 1)
        for n1 in range(d - n0 + 1)
        for n2 in range(d - n0 - n1 + 1)
    ]


def orbit_mult(t: tuple[int, int, int, int]) -> int:
    d = sum(t)
    m = math.factorial(d)
    for k in t:
        m //= math.factorial(k)
    return m * (2 ** (t[1] + t[2] + t[3]))


def build_krawtchouk(d: int, types: list[tuple[int, int, int, int]]) -> np.ndarray:
    t_count = len(types)
    idx_map = {t: i for i, t in enumerate(types)}
    mat = np.zeros((t_count, t_count), dtype=np.float64)
    for mi, m in enumerate(types):
        poly: dict[tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
        for i in range(4):
            for _ in range(m[i]):
                new_poly: dict[tuple[int, int, int, int], float] = {}
                for k, val in poly.items():
                    for j in range(4):
                        nk = list(k)
                        nk[j] += 1
                        nt = (nk[0], nk[1], nk[2], nk[3])
                        new_poly[nt] = new_poly.get(nt, 0.0) + val * C1[i, j]
                poly = new_poly
        for n, val in poly.items():
            mat[mi, idx_map[n]] = val
    return mat


def _base_constraints(
    d: int, types: list[tuple[int, int, int, int]], mults: np.ndarray, mat: np.ndarray, idx0: int
) -> tuple[list[np.ndarray], list[float], list[np.ndarray], list[float]]:
    a_eq = [mults.copy()]
    b_eq = [float(7**d)]
    a_ub: list[np.ndarray] = []
    b_ub: list[float] = []
    for mi, m in enumerate(types):
        if mi == idx0:
            continue
        if m[2] == 0 and m[3] == 0:
            a_eq.append(mat[mi, :].copy())
            b_eq.append(0.0)
        else:
            a_ub.append(-mat[mi, :].copy())
            b_ub.append(0.0)
    return a_eq, b_eq, a_ub, b_ub


def verify_lovasz_product_feasible(d: int, types: list[tuple[int, int, int, int]], mults: np.ndarray, mat: np.ndarray, idx0: int) -> dict[str, float]:
    """Verify exact Lovasz tensor-product distribution z^Lov achieves M = vartheta(C7)^d
    with zero B_{>=1} mass and max single-mode |xhat(chi)| = sqrt(e_Lov)."""
    z_lov = np.array(
        [(TH7**d) * (E_LOV ** t[3]) if (t[1] == 0 and t[2] == 0) else 0.0 for t in types],
        dtype=np.float64,
    )
    a_eq, b_eq, a_ub, b_ub = _base_constraints(d, types, mults, mat, idx0)
    eq_err = max(abs(float(np.dot(a, z_lov)) - b) for a, b in zip(a_eq, b_eq))
    ub_viol = max(0.0, max(float(np.dot(a, z_lov)) - b for a, b in zip(a_ub, b_ub)))
    max_single_mode_sq = max(float(z_lov[i] / z_lov[idx0]) for i in range(len(types)) if i != idx0)
    return {
        "z0_over_th7d": float(z_lov[idx0] / (TH7**d)),
        "max_eq_err": eq_err,
        "max_ub_viol": ub_viol,
        "max_single_mode_xhat_sq": max_single_mode_sq,
    }


def solve_delsarte_flat_ub(d: int, gamma: float, types: list[tuple[int, int, int, int]], mults: np.ndarray, mat: np.ndarray, idx0: int) -> float:
    t_count = len(types)
    c = np.zeros(t_count, dtype=np.float64)
    c[idx0] = -1.0
    a_eq, b_eq, a_ub, b_ub = _base_constraints(d, types, mults, mat, idx0)
    for ni in range(t_count):
        if ni == idx0:
            continue
        row = np.zeros(t_count, dtype=np.float64)
        row[ni] = 1.0
        row[idx0] = -(gamma**2)
        a_ub.append(row)
        b_ub.append(0.0)
    res = linprog(
        c,
        A_ub=np.array(a_ub, dtype=np.float64),
        b_ub=np.array(b_ub, dtype=np.float64),
        A_eq=np.array(a_eq, dtype=np.float64),
        b_eq=np.array(b_eq, dtype=np.float64),
        bounds=[(0.0, None)] * t_count,
        method="highs",
    )
    if not res.success:
        return 0.0
    return float(-res.fun / (TH7**d))


def solve_delsarte_min_flat_gamma_sq(
    d: int,
    types: list[tuple[int, int, int, int]],
    mults: np.ndarray,
    mat: np.ndarray,
    idx0: int,
    target_ratio: float = 1.0,
) -> float:
    t_count = len(types)
    c = np.zeros(t_count + 1, dtype=np.float64)
    c[t_count] = 1.0
    r0 = np.zeros(t_count + 1, dtype=np.float64)
    r0[idx0] = 1.0
    a_eq = [r0]
    b_eq = [1.0]
    a_ub: list[np.ndarray] = []
    b_ub: list[float] = []
    rm = np.zeros(t_count + 1, dtype=np.float64)
    rm[:t_count] = mults
    a_ub.append(rm)
    b_ub.append((7.0**d) / (target_ratio * (TH7**d)))
    for mi, m in enumerate(types):
        if mi == idx0:
            continue
        row = np.zeros(t_count + 1, dtype=np.float64)
        row[:t_count] = mat[mi, :]
        if m[2] == 0 and m[3] == 0:
            a_eq.append(row)
            b_eq.append(0.0)
        else:
            a_ub.append(-row)
            b_ub.append(0.0)
    for ni in range(t_count):
        if ni == idx0:
            continue
        row = np.zeros(t_count + 1, dtype=np.float64)
        row[ni] = 1.0
        row[t_count] = -1.0
        a_ub.append(row)
        b_ub.append(0.0)
    res = linprog(
        c,
        A_ub=np.array(a_ub, dtype=np.float64),
        b_ub=np.array(b_ub, dtype=np.float64),
        A_eq=np.array(a_eq, dtype=np.float64),
        b_eq=np.array(b_eq, dtype=np.float64),
        bounds=[(0.0, None)] * (t_count + 1),
        method="highs",
    )
    if not res.success:
        raise RuntimeError(f"LP failed at d={d}: {res.message}")
    return float(res.fun)


def main() -> int:
    gamma = 0.50
    values: dict[str, float] = {}
    details: dict[str, dict[str, float]] = {}

    for d in (4, 5, 6, 7):
        types = orbit_types(d)
        mults = np.array([orbit_mult(t) for t in types], dtype=np.float64)
        idx0 = types.index((d, 0, 0, 0))
        mat = build_krawtchouk(d, types)
        assert np.allclose(mat[idx0, :], mults)

        lov_check = verify_lovasz_product_feasible(d, types, mults, mat, idx0)
        assert abs(lov_check["z0_over_th7d"] - 1.0) < 1e-12
        assert lov_check["max_eq_err"] < 1e-9
        assert lov_check["max_ub_viol"] < 1e-9

        # Flat branch at gamma = 0.50
        flat_ub = solve_delsarte_flat_ub(d, gamma, types, mults, mat, idx0)
        flat_gap = max(0.0, 1.0 - flat_ub)

        # Bohr branch at gamma = 0.50: z^Lov satisfies z_{(3,0,...,0)}/z_0 = e_Lov = 0.554958 >= 0.25
        # and achieves M = vartheta(C7)^d identically (bohr_gap = 0.0).
        bohr_gap_all = 0.0 if lov_check["max_single_mode_xhat_sq"] >= gamma**2 else -1.0
        assert bohr_gap_all == 0.0

        # Exact dichotomy lower bound on 1 - |I| / vartheta(C7)^d over all 7^d coordinates
        dichotomy_gap = min(flat_gap, bohr_gap_all)

        # Exact LP-verified flat-spectrum critical threshold gamma_crit(d)^2
        g_crit_sq_lp = solve_delsarte_min_flat_gamma_sq(d, types, mults, mat, idx0, target_ratio=1.0)
        g_crit_sq_formula = E_LOV * (TH7 ** (-(d - 1)))
        assert abs(g_crit_sq_lp - g_crit_sq_formula) < 1e-8

        # Conditional 1-mode active (B_{>=1}) worst-case (b=2) Bohr-bias bound at gamma=0.50 and gamma=1.00
        tmu2_d = float(TMU_1D[2] ** d)
        active_bohr_gap_g05 = (tmu2_d * (gamma**2)) / (1.0 + tmu2_d * (gamma**2))
        active_bohr_gap_g10_ceiling = tmu2_d / (1.0 + tmu2_d)

        # Exact integrality floor 1 - floor(th7^d) / th7^d
        int_floor = 1.0 - math.floor(TH7**d) / (TH7**d)

        values[f"d{d}"] = float(dichotomy_gap)
        details[f"d{d}"] = {
            "baseline_local_decay_(3/7)^d": float((3.0 / 7.0) ** d),
            "certified_dichotomy_gap_all_7d": float(dichotomy_gap),
            "flat_branch_gap_at_gamma_0.50": float(flat_gap),
            "bohr_branch_gap_at_gamma_0.50": float(bohr_gap_all),
            "flat_critical_gamma_sq_lp": float(g_crit_sq_lp),
            "flat_critical_gamma_sq_closed_form": float(g_crit_sq_formula),
            "z_lov_max_single_mode_xhat_sq": float(lov_check["max_single_mode_xhat_sq"]),
            "conditional_active_b2_bohr_gap_gamma_0.50": float(active_bohr_gap_g05),
            "conditional_active_b2_bohr_gap_gamma_1.00_ceiling": float(active_bohr_gap_g10_ceiling),
            "certified_integrality_floor": float(int_floor),
            "beats_local_decay": bool(dichotomy_gap > (3.0 / 7.0) ** d),
        }

    out = {
        "candidate_id": "P3-W21-BOHR-FLAT-DICHOTOMY",
        "species": "species1",
        "metric_name": "delsarte_bohr_flat_dichotomy_lovasz_gap",
        "direction": "higher_is_better",
        "certified_all_7d": True,
        "gate_expectation": "FAIL (all d=4,5,6,7 certified dichotomy gaps equal 0.0 <= (3/7)^d)",
        "gamma_threshold": gamma,
        "values": values,
        "diagnostics": details,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
