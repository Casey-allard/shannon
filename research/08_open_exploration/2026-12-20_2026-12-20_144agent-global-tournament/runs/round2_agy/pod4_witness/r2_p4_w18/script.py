#!/opt/homebrew/opt/python@3.15/bin/python3
"""Construct and double-verify exact independent-set witnesses for C_13^2 (M=39)
and C_15^2 (M=52), certify optimality via the row-pair double-counting upper
bound alpha(C_n^2) <= floor(n * ((n-1)//2) / 2), check the algebraic family
I_m = {(i, (2i + 4j) mod (4m+1)) : 0 <= i < 4m+1, 0 <= j < m}, and refute
P2-W15-THETA-REFLECT-T097 on C_13 and C_15.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

from checker import verify_witness_dict


def build_c4m1_sq_witness(m: int) -> list[list[int]]:
    """Exact algebraic witness achieving alpha(C_{4m+1}^2) = m*(4m+1)."""
    n = 4 * m + 1
    pts = sorted((i, (2 * i + 4 * j) % n) for i in range(n) for j in range(m))
    return [[x, y] for x, y in pts]


def solve_c_n_sq_milp(n: int) -> tuple[list[list[int]], dict]:
    """Exact HiGHS MILP for max independent set in C_n^2 using all 2x2 cliques."""
    nv = n * n
    mat = lil_matrix((nv, nv), dtype=float)
    for x in range(n):
        for y in range(n):
            r = x * n + y
            for dx in (0, 1):
                for dy in (0, 1):
                    c_idx = ((x + dx) % n) * n + ((y + dy) % n)
                    mat[r, c_idx] = 1.0
    res = milp(
        c=-np.ones(nv),
        integrality=np.ones(nv),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(mat.tocsc(), -np.inf, 1.0),
    )
    if res.status != 0 or res.x is None:
        raise RuntimeError(f"MILP failed for C_{n}^2: status={res.status}, msg={res.message}")
    pts = [[idx // n, idx % n] for idx, val in enumerate(res.x) if val > 0.5]
    meta = {
        "solver": "scipy.optimize.milp (HiGHS)",
        "status": int(res.status),
        "message": str(res.message),
        "objective": float(-res.fun),
    }
    return sorted(pts), meta


def theta_odd_cycle(n: int) -> float:
    c = math.cos(math.pi / n)
    return n * c / (1.0 + c)


def phi_theta_reflect_t097(n: int, t: float = 0.97) -> float:
    th = theta_odd_cycle(n)
    th_comp = n / th
    alpha_cn = (n - 1) / 2.0
    return max(alpha_cn, (th ** t) * (th_comp ** (1.0 - t)))


def main() -> int:
    out_dir = Path(__file__).resolve().parent

    # 1. Exact algebraic C_13^2 witness (M=39)
    c13_verts = build_c4m1_sq_witness(3)
    c13_data = {
        "graph": "C_13^2",
        "n": 13,
        "size": len(c13_verts),
        "construction": "algebraic: {(i, (2*i + 4*j) mod 13) : 0 <= i < 13, 0 <= j < 3}",
        "family_theorem": "alpha(C_{4m+1}^2) = m*(4m+1) for all integers m >= 1",
        "upper_bound_proof": "row-pair double counting: |I_i|+|I_{i+1}| <= alpha(C_13)=6 => 2|I| <= 13*6 => |I| <= 39",
        "status": "computer-assisted (exact arithmetic)",
        "vertices": c13_verts,
    }
    c13_check = verify_witness_dict(c13_data)
    assert c13_check["all_checks_passed"] and c13_check["is_optimal_alpha"], c13_check

    # 2. Exact C_15^2 witness (M=52) via HiGHS MILP + independent exact checks
    c15_verts, c15_milp_meta = solve_c_n_sq_milp(15)
    c15_data = {
        "graph": "C_15^2",
        "n": 15,
        "size": len(c15_verts),
        "construction": "HiGHS 2x2-clique MILP (exact optimal solution, independently verified by 5 exact integer checks)",
        "upper_bound_proof": "row-pair double counting: |I_i|+|I_{i+1}| <= alpha(C_15)=7 => 2|I| <= 15*7 = 105 => |I| <= 52",
        "milp_meta": c15_milp_meta,
        "status": "computer-assisted (exact arithmetic)",
        "vertices": c15_verts,
    }
    c15_check = verify_witness_dict(c15_data)
    assert c15_check["all_checks_passed"] and c15_check["is_optimal_alpha"], c15_check

    # Save clean standalone witness JSON files
    (out_dir / "witness_c13_sq_39.json").write_text(json.dumps(c13_data, indent=2) + "\n", encoding="utf-8")
    (out_dir / "witness_c15_sq_52.json").write_text(json.dumps(c15_data, indent=2) + "\n", encoding="utf-8")

    # 3. Cross-check algebraic family I_m for m = 1..6 (n = 5, 9, 13, 17, 21, 25)
    family_checks = []
    for m in range(1, 7):
        n = 4 * m + 1
        verts = build_c4m1_sq_witness(m)
        chk = verify_witness_dict({"n": n, "size": len(verts), "vertices": verts})
        assert chk["all_checks_passed"] and chk["is_optimal_alpha"], chk
        family_checks.append(
            {
                "m": m,
                "n": n,
                "size": chk["size"],
                "row_pair_upper_bound": chk["row_pair_upper_bound"],
                "is_maximal": chk["is_maximal"],
                "pair_conflicts": chk["pair_conflicts"],
                "clique_overlaps": chk["clique_overlaps"],
                "bitmask_conflicts": chk["bitmask_conflicts"],
            }
        )

    # 4. Verify refutation of P2-W15-THETA-REFLECT-T097 against exact witnesses
    refutations = []
    for n, alpha_sq, wit_name in [(13, c13_check["size"], "witness_c13_sq_39.json"), (15, c15_check["size"], "witness_c15_sq_52.json")]:
        phi = phi_theta_reflect_t097(n, t=0.97)
        phi_sq = phi * phi
        sqrt_alpha = math.sqrt(alpha_sq)
        refutations.append(
            {
                "candidate_id": "P2-W15-THETA-REFLECT-T097",
                "graph": f"C_{n}",
                "witness_file": wit_name,
                "vartheta_Cn": theta_odd_cycle(n),
                "phi_T097_Cn": phi,
                "phi_T097_Cn_sq": phi_sq,
                "alpha_Cn_sq": alpha_sq,
                "sqrt_alpha_Cn_sq": sqrt_alpha,
                "violation_phi_minus_sqrt_alpha": phi - sqrt_alpha,
                "violation_phi_sq_minus_alpha": phi_sq - alpha_sq,
                "killed": phi < sqrt_alpha and phi_sq < alpha_sq,
            }
        )

    output = {
        "agent": "r2_p4_w18",
        "pod": "pod4_witness",
        "task": "Gate v8 CE: exact C_13^2 (M=39) & C_15^2 (M=52) witnesses",
        "witnesses": {
            "C_13^2": {"file": "witness_c13_sq_39.json", "verification": c13_check},
            "C_15^2": {"file": "witness_c15_sq_52.json", "verification": c15_check},
        },
        "c15_milp_meta": c15_milp_meta,
        "c4m1_algebraic_family_checks": family_checks,
        "p2_w15_theta_reflect_t097_refutations": refutations,
        "all_checks_passed": True,
        "all_refutations_confirmed": all(r["killed"] for r in refutations),
    }
    (out_dir / "output.json").write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(output, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
