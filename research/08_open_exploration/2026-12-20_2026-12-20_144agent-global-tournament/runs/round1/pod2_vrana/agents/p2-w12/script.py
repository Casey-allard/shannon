#!/usr/bin/env python3
"""p2-w12 (asymmetric_norms) master reproducible script.

Runs every candidate evaluator on the nine+five gate graphs, runs the shared
checks/verify_candidate.py gate on every candidate manifest, and writes the
agent-level output.json summary.

Run from anywhere:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CANDIDATES = HERE / "candidates"
CAMPAIGN = HERE.parents[4]
VERIFIER = CAMPAIGN / "checks" / "verify_candidate.py"
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LOWER_LEAN = 3.258840066218353
STANDARD_KEYS = [
    "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
    "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7",
]
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def run(cmd, cwd):
    proc = subprocess.run(cmd, cwd=str(cwd), env=ENV, capture_output=True, text=True)
    return proc.returncode, proc.stdout, proc.stderr


def main() -> int:
    summary = {
        "agent": "p2-w12",
        "pod": "pod2_vrana",
        "subteam": "asymmetric_norms",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": 7.0 / VARTHETA_C7,
            "theta_lower_lean": THETA_LOWER_LEAN,
            "alphas": {"Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4, "P3": 2, "C4": 2,
                        "P6": 3, "C9": 4, "Pet": 4, "C5": 2, "C7": 3, "Cbar7": 2,
                        "C5_sq": 5, "C7_sq": 10, "C7_x_Cbar7": 7},
        },
        "candidates": {},
    }
    for d in sorted(p for p in CANDIDATES.iterdir() if p.is_dir()):
        cid = d.name
        ec, out, err = run([sys.executable, "-B", "-W", "error", "evaluate.py"], d)
        if ec != 0:
            summary["candidates"][cid] = {"evaluator_exit": ec, "evaluator_stderr": err[-2000:]}
            continue
        parsed = json.loads(out)
        (d / "output.json").write_text(json.dumps(parsed, indent=2) + "\n", encoding="utf-8")
        values = parsed["values"]
        vec_ec, vec_out, vec_err = run(
            [sys.executable, "-B", "-W", "error", str(VERIFIER),
             "--manifest", str(d / "manifest.json"),
             "--json-out", str(d / "gate_result.json")], CAMPAIGN)
        gate = json.loads((d / "gate_result.json").read_text(encoding="utf-8"))
        summary["candidates"][cid] = {
            "evaluator_exit": ec,
            "verifier_exit": vec_ec,
            "gate_version": gate.get("gate_version"),
            "gate_passed": gate.get("passed"),
            "failed_checks": gate.get("failed_checks"),
            "runtime_seconds": gate.get("run", {}).get("runtime_seconds"),
            "values": values,
            "margins": {
                "C7_vartheta_minus_value": VARTHETA_C7 - float(values["C7"]),
                "Cbar7_value_minus_vartheta": float(values["Cbar7"]) - 7.0 / VARTHETA_C7,
                "C5_minus_sqrt5": float(values["C5"]) - SQRT5,
                "C5_minus_Cbar7": float(values["C5"]) - float(values["Cbar7"]),
                "C5_sq_excess": float(values["C5_sq"]) - float(values["C5"]) ** 2,
                "C7_sq_excess": float(values["C7_sq"]) - float(values["C7"]) ** 2,
                "C7_x_Cbar7_excess": float(values["C7_x_Cbar7"]) - float(values["C7"]) * float(values["Cbar7"]),
            },
        }
    # explicit smallest falsifying witnesses
    A = [[1.0, 0.0], [0.0, 0.6]]
    summary["kills_and_witnesses"] = {
        "weak_schatten_tensor_witness_p1": {
            "A": A,
            "nu_1_infty_A": 1.2,
            "nu_1_infty_A_tensor_A": 1.8,
            "product_of_norms": 1.44,
            "ratio": 1.25,
            "note": "max_i i*sigma_i is not tensor-submultiplicative even on 2x2 diagonal matrices.",
        },
        "hyperbolic_rounding_false_positive": {
            "original_candidate": "p2_w12_nonhermitian_hyperbolic_pencil",
            "original_C7": 3.317667207394095,
            "vartheta_C7": 3.317667207394096,
            "original_C7_margin_below_vartheta": 8.881784197001252e-16,
            "required_strict_margin": 1e-9,
            "honest_margin": 0.0,
            "note": "Equality at vartheta is not a strict improvement; recorded as KILLED.",
        },
        "cohomomorphism_chain": {
            "required": "phi(Cbar7) <= phi(C5) <= phi(C7)",
            "note": "Every non-vartheta candidate here has Cbar7 > C5 and fails gate0.monotonicity.Cbar7_le_C5.",
        },
        "twosided_factor_collapse": {
            "identity": "inf_{M=UV^T} ||U||_{S_p}||V||_{S_q} = ||M||_* for 1/p+1/q=1",
            "consequence": "E-fitting trace gives ||M||_* >= |V|; equality at I; phi(G)=|V|.",
        },
        "cutnorm_symmetrization": {
            "identity": "D_m-averaging + convexity: min over all real E-fitting M of ||M||_{infty->1} equals n on C5,C7,Cbar7",
            "values": {"C5": 5.0, "C7": 7.0, "Cbar7": 7.0},
        },
    }
    (HERE / "output.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
