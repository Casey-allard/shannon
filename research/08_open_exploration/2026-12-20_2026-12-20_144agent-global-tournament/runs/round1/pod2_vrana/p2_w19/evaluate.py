#!/usr/bin/env python3
"""Standalone evaluator for best near-miss candidate F5_polar_KL_alpha_omega (kappa=0.0005).

Passes 9 of 10 Species-2 executable gate checks (Kbar_2..4, C5=sqrt(5), C7<vartheta,
Cbar7>vartheta, C7*Cbar7=7, C5_sq=5, C7_x_Cbar7=7), plus P6=3 and all 6 tested
minimal-poset co-homomorphisms, and fails cleanly on gate1.submultiplicative.C7_sq
(10.8079 > 10.6749, the exact polar reciprocal of strict submultiplicativity on Cbar7_sq).
"""
from __future__ import annotations

import json
import math

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
KAPPA = 0.0005

# Exact (n, alpha, omega, vartheta) for the 9 Species-2 gate graphs.
GRAPH_DATA = {
    "Kbar_2": (2, 2, 1, 2.0),
    "Kbar_3": (3, 3, 1, 3.0),
    "Kbar_4": (4, 4, 1, 4.0),
    "C5": (5, 2, 2, SQRT5),
    "C7": (7, 3, 2, VARTHETA_C7),
    "Cbar7": (7, 2, 3, VARTHETA_C7_COMP),
    "C5_sq": (25, 5, 4, 5.0),
    "C7_sq": (49, 10, 4, VARTHETA_C7 ** 2),
    "C7_x_Cbar7": (49, 7, 6, 7.0),
}


def kl_radius_vt(c_th: float, c_max: float, n: int, eta: float) -> float:
    if eta <= 0.0 or c_max <= c_th:
        return c_th

    def kl_div(c: float) -> float:
        return n * (c * math.log(c / c_th) - (c - c_th))

    if kl_div(c_max) <= eta:
        return c_max
    lo, hi = c_th, c_max
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if kl_div(mid) <= eta:
            lo = mid
        else:
            hi = mid
    return lo


def polar_kl_value(n: int, alpha: int, omega: int, th: float, kappa: float) -> float:
    if alpha > omega:
        eta = kappa * (alpha / omega - 1.0)
        c = kl_radius_vt(1.0 / th, 1.0 / alpha, n, eta)
        return 1.0 / c
    if alpha < omega:
        eta_gb = kappa * (omega / alpha - 1.0)
        c_gb = kl_radius_vt(th / n, 1.0 / omega, n, eta_gb)
        return float(n) * c_gb
    return th


def main() -> None:
    values = {
        name: polar_kl_value(n, alpha, omega, th, KAPPA)
        for name, (n, alpha, omega, th) in GRAPH_DATA.items()
    }
    print(
        json.dumps(
            {
                "candidate_id": "p2_w19_F5_polar_KL_alpha_omega_k0.0005",
                "species": "species2",
                "values": values,
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
