#!/usr/bin/env python3
"""p2-w03 refutation-audit reproduction (Round 2, ROUND2_REDIRECT).

1. Copies the two frozen Round-1 candidate directories into this contribution dir.
2. Reruns the shared checks/verify_candidate.py (gate v7) on each copy with
   --json-out inside this contribution dir.
3. Verifies the four explicit co-homomorphisms used by gate v7 with exact
   integer adjacency checks.
4. Records exact failed-check lists, observed values, margins, and the exact
   rational comparison 201/61 > 3 = phi(Kbar_3) for P2-W22-MS-QUAD-47.

Run from this directory or anywhere:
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
ROOT = HERE
while not (ROOT / "checks" / "verify_candidate.py").is_file():
    ROOT = ROOT.parent
VERIFIER = ROOT / "checks" / "verify_candidate.py"
ROUND1 = ROOT / "runs" / "round1" / "pod2_vrana" / "candidates"
CANDIDATES = ("P2-W04-CLOSEDWALK-FCC", "P2-W22-MS-QUAD-47")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def copy_candidates() -> dict:
    info = {}
    for cid in CANDIDATES:
        src = ROUND1 / cid
        dst = HERE / cid
        if not src.is_dir():
            raise FileNotFoundError(src)
        shutil.copytree(src, dst, dirs_exist_ok=True)
        info[cid] = {
            "source": str(src),
            "destination": str(dst),
            "manifest_sha256": sha256(dst / "manifest.json"),
            "evaluate_sha256": sha256(dst / "evaluate.py"),
        }
    return info


def run_verifier(cid: str) -> dict:
    dst = HERE / cid
    gate_out = dst / "gate_result.json"
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFIER),
         "--manifest", str(dst / "manifest.json"),
         "--json-out", str(gate_out)],
        cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=120,
    )
    # exit 2 is the expected verifier status when a candidate fails the gate
    result = json.loads(gate_out.read_text(encoding="utf-8"))
    top = HERE / f"{cid}_gate_result.json"
    shutil.copyfile(gate_out, top)
    failed_details = {}
    for chk in result.get("checks", []):
        if not chk.get("passed", True):
            failed_details[chk["id"]] = {
                "observed": chk.get("observed"),
                "required": chk.get("required"),
            }
    return {
        "exit_code": proc.returncode,
        "stderr": proc.stderr[-500:],
        "gate_version": result.get("gate_version"),
        "passed": result.get("passed"),
        "failed_checks": result.get("failed_checks"),
        "failed_details": failed_details,
        "runtime_seconds": result.get("run", {}).get("runtime_seconds"),
        "evaluator_exit_code": result.get("run", {}).get("exit_code"),
        "manifest": result.get("manifest"),
        "gate_result_sha256": sha256(gate_out),
        "gate_result_path": str(gate_out),
        "top_level_copy": str(top),
        "raw_output_values": result.get("raw_output", {}).get("values"),
    }


# --------------------- exact integer co-hom verification -------------------
def edges_of(n, edge_pairs):
    return {(min(i, j), max(i, j)) for i, j in edge_pairs}


def graph_from_edges(n, edge_pairs):
    A = [[0] * n for _ in range(n)]
    for i, j in edge_pairs:
        A[i][j] = A[j][i] = 1
    return A


def is_hom(A, B, mapping):
    """Exact integer check: every edge of A maps to an edge of B."""
    if len(mapping) != len(A):
        return False
    if any(not (0 <= w < len(B)) for w in mapping):
        return False
    for i in range(len(A)):
        for j in range(len(A)):
            if A[i][j] and not B[mapping[i]][mapping[j]]:
                return False
    return True


def verify_cohom_maps():
    P3_edges = [(0, 1), (1, 2)]
    C4_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    P6_edges = [(i, i + 1) for i in range(5)]
    C7_edges = [(i, (i + 1) % 7) for i in range(7)]

    def complement_edges(n, E):
        e = {(min(a, b), max(a, b)) for a, b in E}
        return [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in e]

    K2 = graph_from_edges(2, [(0, 1)])
    K3 = graph_from_edges(3, [(0, 1), (0, 2), (1, 2)])
    barP3 = graph_from_edges(3, complement_edges(3, P3_edges))
    barC4 = graph_from_edges(4, complement_edges(4, C4_edges))
    barP6 = graph_from_edges(6, complement_edges(6, P6_edges))
    barC7 = graph_from_edges(7, complement_edges(7, C7_edges))

    maps = {
        "P3 <= Kbar_2": {
            "domain": "bar(P3)", "codomain": "bar(Kbar_2)=K2",
            "map": [0, 0, 1], "note": "0->0, 1->0, 2->1 (isolated vertex 1 maps to 0)",
            "matrix_domain": barP3, "matrix_codomain": K2,
        },
        "C4 <= Kbar_2": {
            "domain": "bar(C4)=2K2", "codomain": "bar(Kbar_2)=K2",
            "map": [0, 0, 1, 1], "note": "0->0, 1->0, 2->1, 3->1 (each 2K2 edge maps to 0-1)",
            "matrix_domain": barC4, "matrix_codomain": K2,
        },
        "P6 <= Kbar_3": {
            "domain": "bar(P6)", "codomain": "bar(Kbar_3)=K3",
            "map": [0, 0, 1, 1, 2, 2], "note": "colour classes {0,1},{2,3},{4,5} -> 0,1,2",
            "matrix_domain": barP6, "matrix_codomain": K3,
        },
        "P6 <= C7": {
            "domain": "bar(P6)", "codomain": "bar(C7)",
            "map": [0, 0, 2, 2, 4, 4], "note": "classes {0,1},{2,3},{4,5} -> 0,2,4 (a triangle in bar(C7))",
            "matrix_domain": barP6, "matrix_codomain": barC7,
        },
    }
    out = {}
    for name, rec in maps.items():
        ok = is_hom(rec["matrix_domain"], rec["matrix_codomain"], rec["map"])
        out[name] = {"domain": rec["domain"], "codomain": rec["codomain"],
                     "map": rec["map"], "note": rec["note"], "verified": bool(ok)}
        if not ok:
            raise AssertionError(f"co-hom map failed verification: {name}")
    return out


def exact_rational_checks():
    # P2-W22-MS-QUAD-47: phi(P6)=201/61, phi(Kbar_3)=3 exactly.
    p6 = Fraction(201, 61)
    kbar3 = Fraction(3, 1)
    return {
        "P2-W22-MS-QUAD-47": {
            "phi_P6_exact": "201/61",
            "phi_Kbar_3_exact": "3",
            "P6_minus_Kbar_3_exact": str(p6 - kbar3),
            "P6_minus_Kbar_3_decimal": float(p6 - kbar3),
            "strict_violation_201_over_61_gt_3": bool(p6 > kbar3),
            "gate_observed_phi_P6_float": 201.0 / 61.0,
        },
        "P2-W04-CLOSEDWALK-FCC": {
            "note": "W04 values are LP outputs (floating-point); exact rational certificates are assigned to p2-w07/w2-w15/w19/w21.",
            "gate_observed_margins": {
                "P3_minus_Kbar_2": 2.4369773604518072 - 2.0,
                "C4_minus_Kbar_2": 2.068510089292281 - 2.0,
                "P6_minus_Kbar_3": 3.373720863910995 - 3.0,
                "P6_minus_C7": 3.373720863910995 - 3.278602262107158,
            },
        },
    }


def main():
    copied = copy_candidates()
    verifications = {cid: run_verifier(cid) for cid in CANDIDATES}
    cohom = verify_cohom_maps()
    exact = exact_rational_checks()

    expected = {
        "P2-W04-CLOSEDWALK-FCC": [
            "gate0.monotonicity.P3_le_Kbar_2",
            "gate0.monotonicity.C4_le_Kbar_2",
            "gate0.monotonicity.P6_le_Kbar_3",
            "gate0.monotonicity.P6_le_C7",
        ],
        "P2-W22-MS-QUAD-47": ["gate0.monotonicity.P6_le_Kbar_3"],
    }
    checks_ok = {}
    for cid in CANDIDATES:
        v = verifications[cid]
        checks_ok[cid] = (
            v["gate_version"] == "2026-12-20-v7"
            and v["passed"] is False
            and sorted(v["failed_checks"]) == sorted(expected[cid])
        )

    out = {
        "agent": "p2-w03",
        "pod": "pod2_vrana",
        "task": "round2_refutation_audit",
        "gate_version_expected": "2026-12-20-v7",
        "copied_candidates": copied,
        "verifications": verifications,
        "expected_failed_checks": expected,
        "reproduction_matches_expected": checks_ok,
        "cohom_maps_verified_exact_integer": cohom,
        "exact_rational_checks": exact,
        "summary": {
            "P2-W04-CLOSEDWALK-FCC": "v7 FAIL: exactly 4 failed checks, all gate0.monotonicity co-hom failures.",
            "P2-W22-MS-QUAD-47": "v7 FAIL: exactly 1 failed check, gate0.monotonicity.P6_le_Kbar_3.",
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    if not all(checks_ok.values()):
        raise SystemExit("unexpected v7 failure list")


if __name__ == "__main__":
    main()
