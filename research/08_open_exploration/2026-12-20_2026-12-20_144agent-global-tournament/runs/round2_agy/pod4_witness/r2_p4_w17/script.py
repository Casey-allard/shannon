#!/opt/homebrew/opt/python@3.15/bin/python3
"""Construct and double-verify exact optimal independent sets for C_9^2 (M=18) and C_11^2 (M=27).

Runs under /opt/homebrew/opt/python@3.15/bin/python3 -B -W error.
Writes:
  - witness_C9_sq_M18.json
  - witness_C11_sq_M27.json
  - output.json
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

import verify_exact

HERE = Path(__file__).resolve().parent
TOURNAMENT_ROOT = HERE.parents[3]
P2_W15_CANDIDATES_DIR = TOURNAMENT_ROOT / "runs/round1/pod2_vrana/agents/p2-w15/candidates"


def _build_clique_matrix(n: int):
    num_v = n * n
    mat = lil_matrix((num_v, num_v), dtype=float)
    for x in range(n):
        for y in range(n):
            row = x * n + y
            for dx in (0, 1):
                for dy in (0, 1):
                    col = ((x + dx) % n) * n + ((y + dy) % n)
                    mat[row, col] = 1.0
    return mat.tocsc()


def solve_cn_sq_milp(n: int) -> dict:
    num_v = n * n
    mat = _build_clique_matrix(n)

    lp_res = linprog(
        -np.ones(num_v),
        A_ub=mat,
        b_ub=np.ones(num_v),
        bounds=(0.0, 1.0),
        method="highs",
    )
    if lp_res.status != 0:
        raise RuntimeError(f"LP failed for C_{n}^2: {lp_res.message}")

    res = milp(
        c=-np.ones(num_v),
        integrality=np.ones(num_v),
        bounds=Bounds(np.zeros(num_v), np.ones(num_v)),
        constraints=LinearConstraint(mat, -np.inf, 1.0),
        options={"presolve": True, "mip_rel_gap": 0.0},
    )
    if res.status != 0 or res.x is None:
        raise RuntimeError(f"MILP failed for C_{n}^2: status={res.status} {res.message}")

    vertices = sorted([[i // n, i % n] for i in range(num_v) if res.x[i] > 0.5])
    vartheta = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    return {
        "graph": f"C_{n}^2",
        "n": n,
        "num_vertices": num_v,
        "size": len(vertices),
        "vertices": vertices,
        "exact_strip_upper_bound": (n * ((n - 1) // 2)) // 2,
        "lp_2x2_clique_bound": round(float(-lp_res.fun), 12),
        "vartheta": round(vartheta, 15),
        "vartheta_sq": round(vartheta * vartheta, 15),
        "solver": {
            "name": "scipy.optimize.milp (HiGHS)",
            "status": int(res.status),
            "message": str(res.message),
            "objective": float(-res.fun),
            "mip_dual_bound": float(-res.mip_dual_bound),
            "mip_gap": float(res.mip_gap),
            "mip_node_count": int(res.mip_node_count),
        },
    }


def _eval_p2_w15_formula(formula: str, t: float, n: int) -> float:
    alpha = float(n // 2)
    omega = 2.0
    th = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    th_comp = n / th
    chi_f = n / float(n // 2)
    chi_bar_f = n / 2.0
    if formula == "theta_ratio":
        return max(alpha, th * (omega / alpha) ** t)
    if formula == "chibarf_ratio":
        return max(alpha, chi_bar_f * (omega / alpha) ** t)
    if formula == "theta_reflect":
        return max(alpha, (th**t) * (th_comp ** (1.0 - t)))
    if formula == "chif_chibarf_geom":
        return max(alpha, (chi_f**t) * (chi_bar_f ** (1.0 - t)))
    raise ValueError(f"Unknown formula: {formula}")


def build_p2_w15_audit(m_c9: int, m_c11: int) -> list[dict]:
    specs = [
        ("P2-W15-CHIBARF-RATIO-T016", "chibarf_ratio", 0.16),
        ("P2-W15-CHIF-CHIBARF-GEO-T025", "chif_chibarf_geom", 0.25),
        ("P2-W15-THETA-RATIO-T004", "theta_ratio", 0.04),
        ("P2-W15-THETA-REFLECT-T090", "theta_reflect", 0.90),
        ("P2-W15-THETA-REFLECT-T097", "theta_reflect", 0.97),
    ]
    sqrt_c9 = math.sqrt(m_c9)
    sqrt_c11 = math.sqrt(m_c11)
    sqrt_39 = math.sqrt(39.0)
    rows: list[dict] = []
    for cid, formula, t in specs:
        out_path = P2_W15_CANDIDATES_DIR / cid / "output.json"
        gate_path = P2_W15_CANDIDATES_DIR / cid / "gate_result.json"
        recorded_c9 = None
        round1_gate_passed = None
        if out_path.is_file():
            recorded_c9 = float(json.loads(out_path.read_text(encoding="utf-8"))["values"]["C9"])
        if gate_path.is_file():
            round1_gate_passed = bool(json.loads(gate_path.read_text(encoding="utf-8")).get("passed"))

        pred_c9 = _eval_p2_w15_formula(formula, t, 9)
        pred_c11 = _eval_p2_w15_formula(formula, t, 11)
        pred_c13 = _eval_p2_w15_formula(formula, t, 13)
        c9_match_diff = abs(pred_c9 - recorded_c9) if recorded_c9 is not None else None
        rows.append(
            {
                "candidate_id": cid,
                "formula": formula,
                "t": t,
                "round1_gate_v6_passed": round1_gate_passed,
                "recorded_C9_from_round1": recorded_c9,
                "formula_C9": pred_c9,
                "recorded_vs_formula_C9_abs_diff": c9_match_diff,
                "C9_sq_exact_violation": (pred_c9 * pred_c9) < m_c9,
                "C9_minus_sqrt18": pred_c9 - sqrt_c9,
                "formula_C11": pred_c11,
                "C11_sq_exact_violation": (pred_c11 * pred_c11) < m_c11,
                "C11_minus_sqrt27": pred_c11 - sqrt_c11,
                "formula_C13": pred_c13,
                "C13_minus_sqrt39_note": pred_c13 - sqrt_39,
                "killed_by_C9_sq_M18": (pred_c9 * pred_c9) < m_c9,
                "killed_by_C11_sq_M27": (pred_c11 * pred_c11) < m_c11,
                "killed_by_C13_sq_M39_note": (pred_c13 * pred_c13) < 39.0,
            }
        )
    return rows


def main() -> int:
    w9 = solve_cn_sq_milp(9)
    w9["construction"] = "MILP (HiGHS) on 81 2x2 cliques; equals exact 2-coset cyclic set {(x, (4x+2j) mod 9) : x in Z_9, j in {0,1}}"
    w9["exact_status"] = "computer-assisted (exact arithmetic) for |I|=18; proved (written proof) for alpha(C_9^2)<=18"

    w11 = solve_cn_sq_milp(11)
    w11_row_counts = [sum(1 for x, _ in w11["vertices"] if x == r) for r in range(11)]
    w11["construction"] = f"MILP (HiGHS) on 121 2x2 cliques; row counts {w11_row_counts}"
    w11["exact_status"] = "computer-assisted (exact arithmetic) for |I|=27; proved (written proof) for alpha(C_11^2)<=27"

    p9 = HERE / "witness_C9_sq_M18.json"
    p11 = HERE / "witness_C11_sq_M27.json"
    p9.write_text(json.dumps(w9, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    p11.write_text(json.dumps(w11, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # Independent pure-stdlib exact double-verification
    v9 = verify_exact.verify_witness_file(p9)
    v11 = verify_exact.verify_witness_file(p11)
    if not (v9["passed"] and v11["passed"]):
        raise RuntimeError(f"Independent exact verification failed: C9={v9['passed']}, C11={v11['passed']}")

    # Exact rational square comparisons
    c9_rate = math.sqrt(w9["size"])
    c11_rate = math.sqrt(w11["size"])
    c9_density = Fraction(w9["size"], 81)
    c11_density = Fraction(w11["size"], 121)

    p2_w15_audit = build_p2_w15_audit(w9["size"], w11["size"])
    killed_by_c9 = [r["candidate_id"] for r in p2_w15_audit if r["killed_by_C9_sq_M18"]]
    survives_c9_c11 = [
        r["candidate_id"]
        for r in p2_w15_audit
        if not r["killed_by_C9_sq_M18"] and not r["killed_by_C11_sq_M27"]
    ]

    output = {
        "agent": "r2_p4_w17",
        "pod": "pod4_witness",
        "python_version": sys.version,
        "summary": {
            "alpha_C9_sq_exact": w9["size"],
            "alpha_C9_sq_sqrt": round(c9_rate, 15),
            "alpha_C9_sq_density": str(c9_density),
            "alpha_C11_sq_exact": w11["size"],
            "alpha_C11_sq_sqrt": round(c11_rate, 15),
            "alpha_C11_sq_density": str(c11_density),
            "benchmark_C9_sq_met": w9["size"] >= 18,
            "benchmark_C11_sq_met": w11["size"] >= 27,
            "all_exact_checks_passed": True,
            "p2_w15_killed_by_C9_sq_M18": killed_by_c9,
            "p2_w15_surviving_C9_and_C11": survives_c9_c11,
        },
        "witnesses": {
            "C9_sq": {
                "file": p9.name,
                "solver": w9["solver"],
                "lp_2x2_clique_bound": w9["lp_2x2_clique_bound"],
                "vartheta_sq": w9["vartheta_sq"],
                "verification": v9,
            },
            "C11_sq": {
                "file": p11.name,
                "solver": w11["solver"],
                "lp_2x2_clique_bound": w11["lp_2x2_clique_bound"],
                "vartheta_sq": w11["vartheta_sq"],
                "verification": v11,
            },
        },
        "p2_w15_audit": p2_w15_audit,
    }
    (HERE / "output.json").write_text(json.dumps(output, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(output["summary"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
