#!/usr/bin/env python3
"""Exact Fraction cross-check of OptimalFacePsi.lean witnesses and d=1..3 identities."""

from fractions import Fraction
import itertools
import json
import math
import random


def z7_sub(a: int, b: int) -> int:
    return (a - b) % 7


def c7_closed_adj(a: int, b: int) -> bool:
    d = z7_sub(b, a)
    return d in (0, 1, 6)


def c7_pow_adj(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
    return a != b and all(c7_closed_adj(ai, bi) for ai, bi in zip(a, b))


def ham_dist(a: tuple[int, ...], b: tuple[int, ...]) -> int:
    return sum(1 for ai, bi in zip(a, b) if ai != bi)


def is_indep_c7_pow(supp: list[tuple[int, ...]]) -> bool:
    for i, a in enumerate(supp):
        for j, b in enumerate(supp):
            if i != j and c7_pow_adj(a, b):
                return False
    return True


def evaluate_exact(d: int, rho: Fraction, x_map: dict[tuple[int, ...], Fraction]) -> dict:
    bits = list(itertools.product((0, 1), repeat=d))
    y_map: dict[tuple[int, ...], Fraction] = {}
    for a, val in x_map.items():
        if val == 0:
            continue
        for k in bits:
            v = tuple((ai + ki) % 7 for ai, ki in zip(a, k))
            y_map[v] = y_map.get(v, Fraction(0)) + val

    sum_x = sum(x_map.values(), Fraction(0))
    sum_sq_x = sum((v * v for v in x_map.values()), Fraction(0))
    sum_sq_y = sum((v * v for v in y_map.values()), Fraction(0))
    raw_edge = Fraction(0)
    nonzero = [(a, v) for a, v in x_map.items() if v != 0]
    for a, xa in nonzero:
        for b, xb in nonzero:
            if c7_pow_adj(a, b):
                w = 2 ** (d - ham_dist(a, b))
                raw_edge += Fraction(w) * xa * xb

    int_decomp_ok = sum_sq_y == (2 ** d) * sum_sq_x + raw_edge
    psi = sum_sq_y / ((2 * rho) ** d)
    phi = sum_sq_x / (rho ** d)
    edge = raw_edge / ((2 * rho) ** d)
    rat_decomp_ok = psi == phi + edge
    all_nonneg = all(v >= 0 for v in x_map.values())
    indep = is_indep_c7_pow([a for a, _ in nonzero])
    edge_zero_iff_indep_ok = (not all_nonneg) or ((edge == 0) == indep)
    max_y = max(y_map.values(), default=Fraction(0))

    assert int_decomp_ok, f"Integer decomposition failed at d={d}"
    assert rat_decomp_ok, f"Rational decomposition failed at d={d}"
    assert edge_zero_iff_indep_ok, f"Indep characterization failed at d={d}"

    return {
        "d": d,
        "rho": str(rho),
        "sum_x": str(sum_x),
        "sum_sq_x": str(sum_sq_x),
        "raw_edge": str(raw_edge),
        "sum_sq_y": str(sum_sq_y),
        "Phi_d": str(phi),
        "E_edge": str(edge),
        "Psi_d": str(psi),
        "max_y": str(max_y),
        "is_indep": indep,
        "int_decomp_exact": int_decomp_ok,
        "rat_decomp_exact": rat_decomp_ok,
        "edge_zero_iff_indep": edge_zero_iff_indep_ok,
    }


def main() -> None:
    results = {}

    # Exact Lean-witness mirrors (d=1 and d=2)
    results["indep3_d1"] = evaluate_exact(
        1, Fraction(3), {(0,): Fraction(1), (2,): Fraction(1), (4,): Fraction(1)}
    )
    results["adjPair_d1"] = evaluate_exact(
        1, Fraction(2), {(0,): Fraction(1), (1,): Fraction(1)}
    )
    results["uniform3_d1"] = evaluate_exact(
        1, Fraction(3), {(i,): Fraction(3, 7) for i in range(7)}
    )
    results["indep10_d2"] = evaluate_exact(
        2,
        Fraction(10, 1),
        {
            (0, 0): Fraction(1),
            (0, 2): Fraction(1),
            (1, 4): Fraction(1),
            (2, 0): Fraction(1),
            (2, 2): Fraction(1),
            (3, 4): Fraction(1),
            (4, 1): Fraction(1),
            (4, 6): Fraction(1),
            (5, 3): Fraction(1),
            (6, 5): Fraction(1),
        },
    )
    results["axisPair_d2"] = evaluate_exact(
        2, Fraction(2), {(0, 0): Fraction(1), (0, 1): Fraction(1)}
    )
    results["diagPair_d2"] = evaluate_exact(
        2, Fraction(2), {(0, 0): Fraction(1), (1, 1): Fraction(1)}
    )

    # Extra exact random Fraction stress tests for d=1, 2, 3
    rng = random.Random(20261220)
    random_checks = []
    for d in (1, 2, 3):
        verts = list(itertools.product(range(7), repeat=d))
        sample = rng.sample(verts, min(len(verts), 18))
        x_map = {v: Fraction(rng.randint(0, 5), rng.randint(1, 4)) for v in sample}
        rho = Fraction(rng.randint(1, 5), rng.randint(1, 3))
        random_checks.append(evaluate_exact(d, rho, x_map))
    results["random_exact_fraction_checks"] = random_checks

    # Numerical cross-check of MASTER_OBSTRUCTION_MAP d=1 P_1(theta) values (NOT a Lean theorem)
    theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    c = [math.cos(2.0 * math.pi * 3.0 * v / 7.0) for v in range(7)]
    s = [math.sin(2.0 * math.pi * 3.0 * v / 7.0) for v in range(7)]
    best_phi = -1.0
    best_triple = None
    for idx in range(720):
        ang = 2.0 * math.pi * idx / 720.0
        dv = [math.cos(ang) * c[i] + math.sin(ang) * s[i] for i in range(7)]
        dy = [dv[i] + dv[(i - 1) % 7] for i in range(7)]
        t_max = math.inf
        for i in range(7):
            if dv[i] < -1e-15:
                t_max = min(t_max, -(theta / 7.0) / dv[i])
            if dy[i] > 1e-15:
                t_max = min(t_max, (1.0 - 2.0 * theta / 7.0) / dy[i])
        x = [theta / 7.0 + t_max * dv[i] for i in range(7)]
        y = [x[i] + x[(i - 1) % 7] for i in range(7)]
        phi = sum(xi * xi for xi in x) / theta
        psi = sum(yi * yi for yi in y) / (2.0 * theta)
        edge = sum(x[i] * x[(i + 1) % 7] for i in range(7)) / theta
        if phi > best_phi:
            best_phi = phi
            best_triple = (psi, phi, edge, abs(psi - (phi + edge)))

    results["numerical_p1_theta_crosscheck"] = {
        "note": "Numerical cross-check only (float64); not a Lean theorem or all-d bound.",
        "theta_C7": theta,
        "max_Phi_1_approx": best_triple[1],
        "Psi_1_at_max_Phi_1": best_triple[0],
        "E_edge_at_max_Phi_1": best_triple[2],
        "abs_residual_psi_minus_phi_plus_edge": best_triple[3],
    }

    with open(
        "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
        "runs/round1/pod5_lean/p5_w09/output.json",
        "w",
        encoding="utf-8",
    ) as fh:
        json.dump(results, fh, indent=2)
    print(json.dumps(results["indep10_d2"], indent=2))
    print(json.dumps(results["uniform3_d1"], indent=2))
    print(json.dumps(results["numerical_p1_theta_crosscheck"], indent=2))


if __name__ == "__main__":
    main()
