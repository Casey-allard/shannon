#!/usr/bin/env python3
"""Lead independent refutation-audit reproduction (gate v7 + co-hom + C7 tensor witness)."""
from __future__ import annotations

import itertools
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = Path(__file__).resolve().parents[5]
VERIFY = CAMPAIGN / "checks" / "verify_candidate.py"
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def check_hom_complement():
    """Explicit homs bar(lower) -> bar(upper) for the four v7 co-homomorphisms."""
    # graphs as (n, undirected edge set); we hom the complement of lower into the complement of upper
    def comp_edges(n, edges):
        es = {(min(i, j), max(i, j)) for i, j in edges}
        return [((i, j)) for i in range(n) for j in range(i + 1, n) if (i, j) not in es]

    def path(n):
        return [(i, i + 1) for i in range(n - 1)]

    def cycle(n):
        return [(i, (i + 1) % n) for i in range(n)] if n > 2 else []

    specs = {
        "P3_le_Kbar2": (3, path(3), [0, 0, 1], 2, []),
        "C4_le_Kbar2": (4, cycle(4), [0, 0, 1, 1], 2, []),
        "P6_le_Kbar3": (6, path(6), [0, 0, 1, 1, 2, 2], 3, []),
        "P6_le_C7": (6, path(6), [0, 0, 4, 4, 2, 2], 7, cycle(7)),
    }
    results = {}
    for name, (n, low_g, f, m, up_g) in specs.items():
        low = comp_edges(n, low_g)             # bar(lower)
        up = set(comp_edges(m, up_g))          # bar(upper)
        ok = all((min(f[i], f[j]), max(f[i], f[j])) in up for i, j in low)
        results[name] = {"map": f, "source_complement_edges": len(low), "hom_verified": ok}
    return results


def main() -> int:
    # 1. Rerun shared gate v7 on copies of the two frozen Round-1 candidates.
    gates = {}
    for cid in ("P2-W04-CLOSEDWALK-FCC", "P2-W22-MS-QUAD-47"):
        d = HERE / cid
        out = d / "gate_result.json"
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(VERIFY),
             "--manifest", str(d / "manifest.json"), "--json-out", str(out)],
            cwd=str(CAMPAIGN), env=ENV, capture_output=True, text=True, timeout=120, check=False,
        )
        with open(out, encoding="utf-8") as fh:
            g = json.load(fh)
        gates[cid] = {
            "exit_code": proc.returncode,
            "gate_version": g.get("gate_version"),
            "passed": g.get("passed"),
            "failed_checks": g.get("failed_checks"),
            "observed": {c["id"]: c["observed"] for c in g.get("checks", []) if not c["passed"]},
            "values": (g.get("raw_output") or {}).get("values"),
        }

    # 2. Hom verification.
    homs = check_hom_complement()

    # 3. Independent exact C7 tensor-closure counterexample from p2-w11 (lead recheck).
    a = 6859**100
    b = 51**223
    exact = {
        "w_gt_1": a > b,
        "w_lt_6over5": 5**100 * a < 6**100 * b,
    }
    J = [(0, 2), (0, 5), (1, 0), (2, 2), (2, 4), (3, 6), (4, 1), (5, 3), (5, 5), (6, 0)]

    def adj(u, v):
        di = (u[0] - v[0]) % 7
        dj = (u[1] - v[1]) % 7
        return (di in (0, 1, 6)) and (dj in (0, 1, 6)) and (u != v)

    exact["J_size"] = len(J)
    exact["J_independent"] = not any(adj(u, v) for u, v in itertools.combinations(J, 2))
    exact["J_weight_formula"] = "1+4*(w-1)^2 > 1 (since w>1)"
    exact["w_gt_1_implies_weight_gt_1"] = exact["w_gt_1"]

    # 4. v7 monotonicity contradictions from the two reported 14-key value tables.
    w04 = gates["P2-W04-CLOSEDWALK-FCC"]["values"]
    msq = gates["P2-W22-MS-QUAD-47"]["values"]
    contradictions = {
        "W04_P3_gt_Kbar2": w04["P3"] > w04["Kbar_2"],
        "W04_C4_gt_Kbar2": w04["C4"] > w04["Kbar_2"],
        "W04_P6_gt_Kbar3": w04["P6"] > w04["Kbar_3"],
        "W04_P6_gt_C7": w04["P6"] > w04["C7"],
        "MSQUAD_P6_gt_Kbar3": msq["P6"] > msq["Kbar_3"],
        "MSQUAD_P6_eq_C7": abs(msq["P6"] - msq["C7"]) < 1e-12,
    }
    result = {
        "agent": "pod2-vrana",
        "role": "Round-2 lead independent refutation audit",
        "gate_v7": gates,
        "cohom_homs": homs,
        "c7_tensor_counterexample": exact,
        "monotonicity_contradictions": contradictions,
        "verdict": "Both Round-1 provisional candidates are refuted as Vrana spectral points. "
                   "P2-W04-CLOSEDWALK-FCC fails four v7 co-hom checks (and tensor closure at C7/C17); "
                   "P2-W22-MS-QUAD-47 fails P6<=Kbar_3 (201/61>3).",
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
