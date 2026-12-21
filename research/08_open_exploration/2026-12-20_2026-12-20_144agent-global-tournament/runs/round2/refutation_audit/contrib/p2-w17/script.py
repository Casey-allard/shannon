#!/usr/bin/env python3
"""p2-w17 Round-2 refutation-audit reproduction.

Task (ROUND2_REDIRECT.md, p2-w17):
  1. Independently copy both Round-1 provisional candidates
     (P2-W04-CLOSEDWALK-FCC and P2-W22-MS-QUAD-47) into this contrib dir,
     rerun the shared GATE v7 verifier on the copies, and record exact
     failed-check lists.
  2. Verify the co-homomorphism hom(P6bar -> K3), map [0,0,1,1,2,2].
  3. Extra exact-arithmetic check for the MS-QUAD failure: q(P6)=61/201,
     q(Kbar3)=1/3, phi(P6)=201/61 > 3=phi(Kbar3), via exact rational
     support enumeration of the simplex QP.

Run from this directory:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]
VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_candidate.py"
ROUND1_CANDIDATES = CAMPAIGN_ROOT / "runs" / "round1" / "pod2_vrana" / "candidates"
CANDIDATE_IDS = ("P2-W04-CLOSEDWALK-FCC", "P2-W22-MS-QUAD-47")
EXPECTED_FAILED = {
    "P2-W04-CLOSEDWALK-FCC": [
        "gate0.monotonicity.P3_le_Kbar_2",
        "gate0.monotonicity.C4_le_Kbar_2",
        "gate0.monotonicity.P6_le_Kbar_3",
        "gate0.monotonicity.P6_le_C7",
    ],
    "P2-W22-MS-QUAD-47": [
        "gate0.monotonicity.P6_le_Kbar_3",
    ],
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve_fraction(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction] | None:
    """Exact Gaussian elimination over Q; returns None if singular."""
    n = len(A)
    aug = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [v / pv for v in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][j] - fac * aug[col][j] for j in range(n + 1)]
    return [aug[i][n] for i in range(n)]


def q_exact_support(adj: list[list[int]], t: Fraction = Fraction(4, 7)) -> dict:
    """Global min of x^T (I+tA) x over the simplex, by exact support enumeration.

    For any graph with integer adjacency, -1/t = -7/4 is not an integer, hence
    not an eigenvalue of any induced subgraph adjacency matrix (rational
    eigenvalues of symmetric integer matrices are integers). Therefore every
    principal submatrix M_S is invertible over Q and every KKT support is
    enumerated by solving M_S y = 1 exactly.
    """
    n = len(adj)
    M = [
        [Fraction(1) if i == j else (t * Fraction(adj[i][j])) for j in range(n)]
        for i in range(n)
    ]
    best = None
    candidates = []
    for mask in range(1, 1 << n):
        S = [i for i in range(n) if (mask >> i) & 1]
        MS = [[M[i][j] for j in S] for i in S]
        y = solve_fraction(MS, [Fraction(1)] * len(S))
        if y is None:
            continue
        if any(v <= 0 for v in y):
            continue
        sy = sum(y)
        q = Fraction(1) / sy
        # normalized x on S
        x = {S[k]: y[k] / sy for k in range(len(S))}
        # dual condition: (M x)_i >= q for all i (equal on S by construction)
        dual = {}
        ok = True
        for i in range(n):
            val = sum(M[i][j] * x[j] for j in S)
            dual[i] = val
            if val < q:
                ok = False
                break
        if not ok:
            continue
        rec = {
            "support": S,
            "q": q,
            "x": x,
            "dual_values": dual,
        }
        candidates.append(rec)
        if best is None or q < best["q"]:
            best = rec
    if best is None:
        raise RuntimeError("no KKT support found")
    q = best["q"]
    x = best["x"]
    # exact verification of the winning certificate x^T M x = q
    fval = sum(x[i] * M[i][j] * x[j] for i in x for j in x)
    assert fval == q, (fval, q)
    assert sum(x.values()) == 1
    assert min(best["dual_values"].values()) == q
    return {
        "n": n,
        "q": str(q),
        "q_float": float(q),
        "phi": str(Fraction(1) / q),
        "phi_float": float(Fraction(1) / q),
        "support_zero_based": best["support"],
        "x_on_support": {str(k): str(v) for k, v in x.items()},
        "x_on_support_float": {str(k): float(v) for k, v in x.items()},
        "dual_min": str(min(best["dual_values"].values())),
        "dual_on_vertices": {str(k): str(v) for k, v in best["dual_values"].items()},
        "quadratic_value_exact": str(fval),
        "num_kkt_candidate_supports": len(candidates),
        "all_principal_M_S_nonsingular_argument": (
            "-1/t=-7/4 is not an integer; rational eigenvalues of symmetric "
            "integer matrices are integers, so no induced-subgraph adjacency "
            "has eigenvalue -1/t and every M_S is invertible."
        ),
    }


def path_adj(n: int) -> list[list[int]]:
    A = [[0] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = 1
    return A


def complement_adj(A: list[list[int]]) -> list[list[int]]:
    n = len(A)
    return [[0 if (i == j or A[i][j]) else 1 for j in range(n)] for i in range(n)]


def complete_adj(n: int) -> list[list[int]]:
    return [[0 if i == j else 1 for j in range(n)] for i in range(n)]


def main() -> int:
    out: dict = {
        "agent": "p2-w17",
        "pod": "pod2_vrana",
        "round": 2,
        "workstream": "refutation_audit",
        "task": (
            "Independent copy + shared-v7 rerun of P2-W04-CLOSEDWALK-FCC and "
            "P2-W22-MS-QUAD-47; exact failed-check lists; verify hom P6bar->K3; "
            "exact rational MS-QUAD q(P6)=61/201 and q(Kbar3)=1/3."
        ),
        "gate_verifier": str(VERIFIER),
        "campaign_root": str(CAMPAIGN_ROOT),
    }

    # ------------------------------------------------------------------
    # 1. Fresh copies of both frozen Round-1 candidate dirs, then v7 rerun.
    # ------------------------------------------------------------------
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    (HERE / "candidates").mkdir(parents=True, exist_ok=True)
    (HERE / "logs").mkdir(parents=True, exist_ok=True)

    gate_results: dict = {}
    for cid in CANDIDATE_IDS:
        src = ROUND1_CANDIDATES / cid
        dst = HERE / "candidates" / cid
        frozen_hashes = {
            f: sha256(src / f) for f in ("manifest.json", "evaluate.py", "output.json")
        }
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(src, dst)
        copied_hashes = {
            f: sha256(dst / f) for f in ("manifest.json", "evaluate.py", "output.json")
        }
        assert frozen_hashes == copied_hashes

        # Direct rerun of copied evaluator (also done inside the shared verifier).
        eval_proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", "evaluate.py"],
            cwd=str(dst),
            env=env,
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        (HERE / "logs" / f"{cid}_evaluate_stdout.json").write_text(
            eval_proc.stdout, encoding="utf-8"
        )
        (HERE / "logs" / f"{cid}_evaluate_stderr.txt").write_text(
            eval_proc.stderr, encoding="utf-8"
        )
        eval_parsed = json.loads(eval_proc.stdout)

        gate_out = dst / "gate_result.json"
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-W",
                "error",
                str(VERIFIER),
                "--manifest",
                str(dst / "manifest.json"),
                "--json-out",
                str(gate_out),
            ],
            cwd=str(CAMPAIGN_ROOT),
            env=env,
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        (HERE / "logs" / f"{cid}_verifier_stdout.json").write_text(proc.stdout, encoding="utf-8")
        (HERE / "logs" / f"{cid}_verifier_stderr.txt").write_text(proc.stderr, encoding="utf-8")
        gate = json.loads(gate_out.read_text(encoding="utf-8"))
        failed_checks = list(gate.get("failed_checks", []))
        failed_details = [
            c for c in gate.get("checks", []) if not c.get("passed", True)
        ]
        expected = EXPECTED_FAILED[cid]
        gate_results[cid] = {
            "source_frozen_dir": str(src),
            "copied_dir": str(dst),
            "copy_hashes_sha256": frozen_hashes,
            "copy_hashes_match": frozen_hashes == copied_hashes,
            "evaluator_rerun_exit_code": eval_proc.returncode,
            "evaluator_rerun_values": eval_parsed.get("values"),
            "verifier_returncode": proc.returncode,
            "gate_version": gate.get("gate_version"),
            "passed": gate.get("passed"),
            "failed_checks": failed_checks,
            "expected_failed_checks": expected,
            "failed_checks_match_expected": failed_checks == expected,
            "n_failed_checks": len(failed_checks),
            "failed_check_details": failed_details,
            "runtime_seconds": gate.get("run", {}).get("runtime_seconds"),
            "raw_output_matches_evaluator_rerun": (
                gate.get("raw_output", {}).get("values") == eval_parsed.get("values")
            ),
        }

    assert gate_results["P2-W04-CLOSEDWALK-FCC"]["failed_checks_match_expected"]
    assert gate_results["P2-W22-MS-QUAD-47"]["failed_checks_match_expected"]
    out["v7_gate_reruns"] = gate_results

    # ------------------------------------------------------------------
    # 2. Exact verification of the co-homomorphism hom(P6bar -> K3).
    # ------------------------------------------------------------------
    P6 = path_adj(6)
    P6bar = complement_adj(P6)
    K3 = complete_adj(3)
    # colour classes {0,1}->0, {2,3}->1, {4,5}->2
    f = [0, 0, 1, 1, 2, 2]
    edges_p6bar = [(i, j) for i in range(6) for j in range(i + 1, 6) if P6bar[i][j]]
    mapped_edges = [(f[i], f[j]) for i, j in edges_p6bar]
    all_distinct_and_k3_edges = all(
        f[i] != f[j] and K3[f[i]][f[j]] == 1 for i, j in edges_p6bar
    )
    classes_independent_in_p6bar = all(
        P6bar[i][j] == 0
        for cls in ([0, 1], [2, 3], [4, 5])
        for i in cls
        for j in cls
        if i < j
    )
    out["hom_P6bar_to_K3"] = {
        "definition": "G<=H co-hom iff there is a graph homomorphism bar(G)->bar(H).",
        "domain": "bar(P6)",
        "codomain": "K3 (complete graph on 3 vertices = bar(Kbar_3))",
        "map_vertex_to_color": {str(i): f[i] for i in range(6)},
        "map_list": f,
        "color_classes": [[0, 1], [2, 3], [4, 5]],
        "classes_are_edges_of_P6_hence_independent_in_P6bar": classes_independent_in_p6bar,
        "n_edges_P6bar": len(edges_p6bar),
        "edges_P6bar": edges_p6bar,
        "image_edges": mapped_edges,
        "all_domain_edges_map_to_K3_edges": all_distinct_and_k3_edges,
        "hom_verified": bool(all_distinct_and_k3_edges and classes_independent_in_p6bar),
        "induced_inequality_for_cohom_monotone_spectral_point": "phi(P6) <= phi(Kbar_3)",
    }
    assert out["hom_P6bar_to_K3"]["hom_verified"]

    # ------------------------------------------------------------------
    # 3. Exact rational support verification for MS-QUAD.
    # ------------------------------------------------------------------
    qP6 = q_exact_support(P6)
    qKbar3 = q_exact_support([[0] * 3 for _ in range(3)])
    assert qP6["q"] == "61/201"
    assert qKbar3["q"] == "1/3"
    phiP6 = Fraction(qP6["phi"])
    phiKbar3 = Fraction(qKbar3["phi"])
    violation = phiP6 > phiKbar3
    assert violation
    out["MS_QUAD_exact"] = {
        "definition": "q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x; phi(G)=1/q(G).",
        "q_P6": qP6,
        "q_Kbar3": qKbar3,
        "phi_P6_exact": str(phiP6),
        "phi_P6_float": float(phiP6),
        "phi_Kbar3_exact": str(phiKbar3),
        "phi_Kbar3_float": float(phiKbar3),
        "strict_violation_phi_P6_gt_phi_Kbar3": violation,
        "margin_exact": str(phiP6 - phiKbar3),
        "margin_float": float(phiP6 - phiKbar3),
        "gate_check_id": "gate0.monotonicity.P6_le_Kbar_3",
        "required_by_v7": "phi(P6) <= phi(Kbar_3)",
        "satisfied": False,
        "float_values_from_copied_evaluator": {
            "P6": gate_results["P2-W22-MS-QUAD-47"]["evaluator_rerun_values"]["P6"],
            "Kbar_3": gate_results["P2-W22-MS-QUAD-47"]["evaluator_rerun_values"]["Kbar_3"],
        },
    }

    # Compact conclusion.
    out["conclusion"] = {
        "W04_failed_checks": gate_results["P2-W04-CLOSEDWALK-FCC"]["failed_checks"],
        "MS_QUAD_failed_checks": gate_results["P2-W22-MS-QUAD-47"]["failed_checks"],
        "MS_QUAD_only_failure": (
            len(gate_results["P2-W22-MS-QUAD-47"]["failed_checks"]) == 1
            and gate_results["P2-W22-MS-QUAD-47"]["failed_checks"]
            == ["gate0.monotonicity.P6_le_Kbar_3"]
        ),
        "hom_P6bar_to_K3_verified": out["hom_P6bar_to_K3"]["hom_verified"],
        "exact_P6_phi_gt_Kbar3_phi": violation,
        "status": "computer-assisted (exact arithmetic) refutation reproduction",
    }

    text = json.dumps(out, indent=2, sort_keys=True)
    (HERE / "output.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
