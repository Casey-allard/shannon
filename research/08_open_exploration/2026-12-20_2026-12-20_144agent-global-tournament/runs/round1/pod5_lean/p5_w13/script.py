#!/usr/bin/env python3
"""Independent verification of the exp119 x3 mod 7 dual-subspace isomorphism
and the exact Cay(Z_7, {3, 4}) vs Cbar_7 distinction formalized in
runs/round1/pod5_lean/staging/DualSubspaceMul3.lean.
"""

from __future__ import annotations

import itertools
import json
import math
from pathlib import Path
import numpy as np


def mul_mod7(k: int, x: int) -> int:
    return (k * x) % 7


def proj_lines(d: int) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []
    for vec in itertools.product(range(7), repeat=d):
        first_nz = next((x for x in vec if x != 0), None)
        if first_nz == 1:
            out.append(vec)
    return out


def line_avoids(v: tuple[int, ...], allowed_coords: set[int]) -> bool:
    for c in range(1, 7):
        cv = tuple((c * x) % 7 for x in v)
        if all(x in allowed_coords for x in cv):
            return False
    return True


def max_indep_d1(closed_nbhd: set[int]) -> int:
    best = 0
    for r in range(1, 8):
        for comb in itertools.combinations(range(7), r):
            ok = True
            for i in range(r):
                for j in range(i + 1, r):
                    if (comb[i] - comb[j]) % 7 in closed_nbhd:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                best = max(best, r)
    return best


def main() -> None:
    c7_closed = {0, 1, 6}
    c7_edges = {1, 6}
    b0_coords = {0, 3, 4}
    step3_edges = {3, 4}
    c25_closed = {0, 2, 5}
    step2_edges = {2, 5}
    cbar7_edges = {2, 3, 4, 5}
    cbar7_closed = {0, 2, 3, 4, 5}

    fin7 = {
        "mul3_table": [mul_mod7(3, x) for x in range(7)],
        "mul5_table": [mul_mod7(5, x) for x in range(7)],
        "mul2_table": [mul_mod7(2, x) for x in range(7)],
        "mul4_table": [mul_mod7(4, x) for x in range(7)],
        "mul5_mul3_identity": all(mul_mod7(5, mul_mod7(3, x)) == x for x in range(7)),
        "mul3_mul5_identity": all(mul_mod7(3, mul_mod7(5, x)) == x for x in range(7)),
        "mul3_of_016": sorted(mul_mod7(3, x) for x in c7_closed),
        "mul5_of_034": sorted(mul_mod7(5, x) for x in b0_coords),
        "mul3_of_16": sorted(mul_mod7(3, x) for x in c7_edges),
        "mul2_of_016": sorted(mul_mod7(2, x) for x in c7_closed),
        "mul3_of_cbar7_edges": sorted(mul_mod7(3, x) for x in cbar7_edges),
        "mul5_of_cbar7_closed": sorted(mul_mod7(5, x) for x in cbar7_closed),
        "cbar7_edges_eq_step2_union_step3": (step2_edges | step3_edges) == cbar7_edges,
        "step2_step3_disjoint": len(step2_edges & step3_edges) == 0,
        "step3_strict_subset_cbar7": step3_edges < cbar7_edges,
        "alpha_C7": max_indep_d1(c7_closed),
        "alpha_Cay_Z7_34": max_indep_d1(b0_coords),
        "alpha_Cbar7": max_indep_d1(cbar7_closed),
    }

    assert fin7["mul5_mul3_identity"] and fin7["mul3_mul5_identity"]
    assert fin7["mul3_of_016"] == sorted(b0_coords)
    assert fin7["mul5_of_034"] == sorted(c7_closed)
    assert fin7["mul3_of_16"] == sorted(step3_edges)
    assert fin7["mul2_of_016"] == sorted(c25_closed)
    assert fin7["cbar7_edges_eq_step2_union_step3"] and fin7["step2_step3_disjoint"]
    assert fin7["step3_strict_subset_cbar7"]
    assert fin7["alpha_C7"] == 3 and fin7["alpha_Cay_Z7_34"] == 3 and fin7["alpha_Cbar7"] == 2

    censuses = {}
    for d in (1, 2, 3):
        lines = proj_lines(d)
        av_b0 = [v for v in lines if line_avoids(v, b0_coords)]
        av_c7 = [v for v in lines if line_avoids(v, c7_closed)]
        av_c25 = [v for v in lines if line_avoids(v, c25_closed)]
        av_cbar7 = [v for v in lines if line_avoids(v, cbar7_closed)]
        assert set(av_b0) == set(av_c7) == set(av_c25)
        assert set(av_cbar7) <= set(av_b0)
        censuses[f"d{d}"] = {
            "total_1d_subspaces": len(lines),
            "avoids_B0": len(av_b0),
            "avoids_C7_016": len(av_c7),
            "avoids_C25_025": len(av_c25),
            "indep_Cbar7": len(av_cbar7),
        }

    assert censuses["d1"] == {"total_1d_subspaces": 1, "avoids_B0": 0, "avoids_C7_016": 0, "avoids_C25_025": 0, "indep_Cbar7": 0}
    assert censuses["d2"] == {"total_1d_subspaces": 8, "avoids_B0": 4, "avoids_C7_016": 4, "avoids_C25_025": 4, "indep_Cbar7": 0}
    assert censuses["d3"] == {"total_1d_subspaces": 57, "avoids_B0": 44, "avoids_C7_016": 44, "avoids_C25_025": 44, "indep_Cbar7": 8}

    # Explicit Lovasz zero-eigenvalue check for C_7
    theta_c7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
    e_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    lam_c7 = [1.0 + 2.0 * e_lov * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]

    # exp119 d=3 witness H3 = span((1,2,3)), K3 = H3^perp (size 49)
    gen3 = (1, 2, 3)
    k3 = [p for p in itertools.product(range(7), repeat=3) if (p[0] + 2 * p[1] + 3 * p[2]) % 7 == 0]
    assert len(k3) == 49
    arr = np.zeros((7, 7, 7), dtype=np.float64)
    for p in k3:
        arr[p] = (theta_c7 ** 3) / 49.0
    ker = np.zeros((7, 7, 7), dtype=np.float64)
    for p in itertools.product((0, 1), repeat=3):
        ker[p] = 1.0
    y = np.fft.ifftn(np.fft.fftn(arr) * np.fft.fftn(ker)).real
    phi3 = float(np.sum(arr ** 2) / (theta_c7 ** 3))
    psi3 = float(np.sum(y ** 2) / ((2.0 * theta_c7) ** 3))

    # d=2 counterexample H2 = span((1,2))
    h2 = [(c % 7, (2 * c) % 7) for c in range(7)]
    h2_cbar_edges_from_0 = [p for p in h2 if p != (0, 0) and all(x in cbar7_closed for x in p)]
    assert line_avoids((1, 2), b0_coords)
    assert not line_avoids((1, 2), cbar7_closed)

    result = {
        "agent": "p5_w13",
        "lean_module": "runs/round1/pod5_lean/staging/DualSubspaceMul3.lean",
        "lean_audit_log": "runs/round1/pod5_lean/p5_w13/lean_audit.log",
        "fin7_exact": fin7,
        "subspace_censuses": censuses,
        "lovasz_c7_eigenvalues": {
            "theta_C7": theta_c7,
            "e_lov": e_lov,
            "lam_C7": lam_c7,
            "zero_modes": [3, 4],
        },
        "d2_counterexample_span_1_2": {
            "elements": h2,
            "avoids_B0_034": True,
            "indep_C7_sq": True,
            "indep_Cbar7_sq": False,
            "cbar7_sq_edges_from_0": h2_cbar_edges_from_0,
        },
        "d3_exp119_witness_span_1_2_3": {
            "generator": list(gen3),
            "indep_Cbar7_cube": line_avoids(gen3, cbar7_closed),
            "avoids_B0_034": line_avoids(gen3, b0_coords),
            "ortho_comp_size": len(k3),
            "numerical_Phi3_at_theta": phi3,
            "numerical_Psi3_at_theta": psi3,
            "numerical_max_y": float(y.max()),
            "numerical_min_y": float(y.min()),
            "killed_by_C3_y_le_1": bool(y.max() > 1.0),
        },
    }

    out_path = Path(__file__).with_name("output.json")
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
