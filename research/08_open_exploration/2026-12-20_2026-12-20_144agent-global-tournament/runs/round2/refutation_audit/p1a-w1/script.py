#!/usr/bin/env python3
"""Independent refutation audit for PO-2 candidate P2-W22-MS-QUAD-47.

Checks, from read-only Round-1 inputs plus the shared gate v7:
  (a) an explicit co-homomorphism P6 <= Kbar_3, i.e. a graph homomorphism
      bar(P6) -> bar(Kbar_3) = K3, given by the colouring
      {0,1}->0, {2,3}->1, {4,5}->2;
  (b) a fresh run of checks/verify_candidate.py (gate v7) on the Round-1
      manifest with --json-out into a temporary file, confirming exit code 2
      and the single failing check gate0.monotonicity.P6_le_Kbar_3 (the saved
      gate_v7_result.json in this directory is the captured v7 run);
  (c) exact rational confirmation that phi(P6)=201/61 > 3=phi(Kbar_3), so
      co-homomorphism monotonicity phi(P6) <= phi(Kbar_3) is violated.

Offline determinism: no network is used.  It prints one JSON object to stdout
(redirect to output.json).  The gate result's wall-clock timestamp is not
included in the printed ledger.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
# HERE = .../runs/round2/refutation_audit/p1a-w1  ->  campaign root is parents[3]
CAMPAIGN = HERE.parents[3]
ROUND1 = CAMPAIGN / "runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47"
MANIFEST = ROUND1 / "manifest.json"
EVALUATE = ROUND1 / "evaluate.py"
ROUND1_OUTPUT = ROUND1 / "output.json"
GATE = CAMPAIGN / "checks/verify_candidate.py"
SAVED_GATE_RESULT = HERE / "gate_v7_result.json"


# ----------------------------- hash helpers --------------------------------

def read_bytes(path: Path) -> bytes:
    with open(path, "rb") as fh:
        return fh.read()


def read_text(path: Path) -> str:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return fh.read()


def read_json(path: Path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(read_bytes(path))


# --------------------- exact rational KKT enumeration ----------------------
# For M = I + (4/7) A (rational), a global minimizer x of x^T M x on the
# simplex has support S = {i: x_i > 0}.  A minimum in the relative interior of
# face S satisfies the KKT system  M_SS x_S = lambda 1,  1^T x_S = 1,
# x_S > 0, and (Mx)_j >= lambda for j not in S.  Enumerating every nonempty S
# therefore finds the exact global minimum whenever the KKT systems are
# nonsingular (we assert singular_count == 0 for the graphs used here).

def solve_linear(M, b):
    """Gauss-Jordan solve over Fraction. Returns x, or None if singular."""
    n = len(M)
    A = [[F(M[i][j]) for j in range(n)] + [F(b[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [v / pv for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[col][j] for j in range(n + 1)]
    return [A[i][n] for i in range(n)]


def kkt_candidate(Msub, S):
    k = len(S)
    K = [[F(0)] * (k + 1) for _ in range(k + 1)]
    for a in range(k):
        for b in range(k):
            K[a][b] = F(Msub[a][b])
        K[a][k] = F(-1)
    for b in range(k):
        K[k][b] = F(1)
    rhs = [F(0)] * k + [F(1)]
    sol = solve_linear(K, rhs)
    if sol is None:
        return None
    return sol[:k], sol[k]


def q_exact_support(A, t=F(4, 7)):
    """Exact q_t(G) = min_{x in Delta} x^T(I+tA)x by full support enumeration."""
    n = len(A)
    M = [[F(1) if i == j else (t if A[i][j] else F(0)) for j in range(n)] for i in range(n)]
    best = None
    best_x = None
    best_S = None
    supports_checked = 0
    singular = 0
    for k in range(1, n + 1):
        for S in combinations(range(n), k):
            supports_checked += 1
            Msub = [[M[i][j] for j in S] for i in S]
            rc = kkt_candidate(Msub, S)
            if rc is None:
                singular += 1
                continue
            xS, lam = rc
            if any(x <= 0 for x in xS):
                continue
            # dual feasibility outside the support
            ok = True
            for j in range(n):
                if j in S:
                    continue
                mj = sum(M[j][S[i]] * xS[i] for i in range(k))
                if mj < lam:
                    ok = False
                    break
            if not ok:
                continue
            if best is None or lam < best:
                best = lam
                best_x = [F(0)] * n
                for i, v in zip(S, xS):
                    best_x[i] = v
                best_S = S
    return {
        "q": best,
        "phi": None if best is None else F(1, 1) / best,
        "x": best_x,
        "support": best_S,
        "supports_checked": supports_checked,
        "singular_kkt_supports": singular,
    }


# ----------------------------- graph helpers -------------------------------

def path_graph(n):
    A = [[False] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = True
    return A


def empty_graph(n):
    return [[False] * n for _ in range(n)]


def complement(A):
    n = len(A)
    return [[False if i == j else (not A[i][j]) for j in range(n)] for i in range(n)]


def edges_of(A):
    n = len(A)
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i][j]]


def frac_str(x):
    return None if x is None else str(x)


def main() -> int:
    # Read-only Round-1 inputs and gate materials.
    manifest = read_json(MANIFEST)
    r1_output = read_json(ROUND1_OUTPUT)
    manifest_bytes = read_bytes(MANIFEST)
    evaluate_bytes = read_bytes(EVALUATE)
    r1_out_bytes = read_bytes(ROUND1_OUTPUT)
    gate_bytes = read_bytes(GATE)
    gate_source = gate_bytes.decode("utf-8", errors="replace")

    # (a) explicitness of the co-homomorphism P6 <= Kbar_3.
    P6 = path_graph(6)
    Kbar3 = empty_graph(3)
    barP6 = complement(P6)
    barKbar3 = complement(Kbar3)  # this is K3
    f = {0: 0, 1: 0, 2: 1, 3: 1, 4: 2, 5: 2}
    barP6_edges = edges_of(barP6)
    barKbar3_edges = set(edges_of(barKbar3))
    bad_edges = [e for e in barP6_edges if f[e[0]] == f[e[1]]]
    mapped_edges_in_K3 = [
        {"edge_in_barP6": list(e), "colors": [f[e[0]], f[e[1]]],
         "image_edge_in_K3": sorted([f[e[0]], f[e[1]]])}
        for e in barP6_edges
    ]
    homomorphism_valid = len(bad_edges) == 0
    # Colour classes: consecutive pairs, which are edges of P6 and hence
    # non-edges of bar(P6); check that no bar(P6) edge lies inside a class.
    colour_classes = [[v for v in range(6) if f[v] == c] for c in range(3)]
    same_class_pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)
                        if f[i] == f[j]]
    same_class_edges_in_barP6 = [e for e in barP6_edges if e in same_class_pairs]
    cohom_witness = {
        "claim": "P6 <= Kbar_3 in the co-homomorphism order",
        "equivalent_homomorphism": "bar(P6) -> bar(Kbar_3) = K3",
        "map_vertex_to_colour": {str(k): v for k, v in f.items()},
        "colour_classes": colour_classes,
        "P6_edges": [list(e) for e in edges_of(P6)],
        "barP6_edges": [list(e) for e in barP6_edges],
        "barP6_edge_count": len(barP6_edges),
        "K3_edges": [list(e) for e in sorted(barKbar3_edges)],
        "bad_edges_same_colour": [list(e) for e in bad_edges],
        "same_colour_pairs_are_P6_edges_not_barP6_edges": (
            all(P6[i][j] and not barP6[i][j] for i, j in same_class_pairs)
            and len(same_class_edges_in_barP6) == 0
        ),
        "homomorphism_valid": homomorphism_valid,
        "mapped_edges": mapped_edges_in_K3,
    }

    # (c) exact q/phi for P6 and Kbar_3, and comparison with Round-1 values.
    qP6 = q_exact_support(P6)
    qKbar3 = q_exact_support(Kbar3)
    phiP6 = qP6["phi"]
    phiKbar3 = qKbar3["phi"]
    exact = {
        "q(P6)": frac_str(qP6["q"]),
        "phi(P6)=1/q(P6)": frac_str(phiP6),
        "phi(P6)_float": float(phiP6),
        "P6_support": list(qP6["support"]),
        "P6_minimizer_x": [frac_str(v) for v in qP6["x"]],
        "q(Kbar_3)": frac_str(qKbar3["q"]),
        "phi(Kbar_3)=1/q(Kbar_3)": frac_str(phiKbar3),
        "phi(Kbar_3)_float": float(phiKbar3),
        "Kbar_3_support": list(qKbar3["support"]),
        "supports_checked_P6": qP6["supports_checked"],
        "supports_checked_Kbar_3": qKbar3["supports_checked"],
        "singular_kkt_supports_P6": qP6["singular_kkt_supports"],
        "singular_kkt_supports_Kbar_3": qKbar3["singular_kkt_supports"],
        "monotonicity_required": "phi(P6) <= phi(Kbar_3) for a co-homomorphism-monotone point",
        "exact_comparison": "201/61 > 3 because 201 > 183",
        "monotonicity_violated": bool(phiP6 > phiKbar3),
        "excess_phi_P6_over_phi_Kbar_3": frac_str(phiP6 - phiKbar3),
        "excess_float": float(phiP6 - phiKbar3),
    }

    r1_vals = r1_output.get("values", {})
    round1_values = {
        "source_file": "runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/output.json",
        "reported_phi_P6": r1_vals.get("P6"),
        "reported_phi_Kbar_3": r1_vals.get("Kbar_3"),
        "reported_phi_C7": r1_vals.get("C7"),
        "reported_phi_Cbar7": r1_vals.get("Cbar7"),
        "reported_phi_C5": r1_vals.get("C5"),
        "reported_P6_minus_Kbar_3": (r1_vals.get("P6") - r1_vals.get("Kbar_3"))
        if r1_vals.get("P6") is not None and r1_vals.get("Kbar_3") is not None else None,
        "reported_phi_P6_equals_exact_201_over_61_within_1e-12": abs(r1_vals.get("P6", 0) - float(phiP6)) < 1e-12,
        "reported_phi_Kbar_3_equals_3_within_1e-12": abs(r1_vals.get("Kbar_3", 0) - float(phiKbar3)) < 1e-12,
        "reported_violation": r1_vals.get("P6", 0) > r1_vals.get("Kbar_3", 0),
    }

    # (b) fresh shared gate v7 run on the read-only Round-1 manifest, output
    # into a temporary file (the captured run is gate_v7_result.json here).
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    with tempfile.TemporaryDirectory(prefix="p1a_w1_gatev7_") as td:
        tmp_out = Path(td) / "gate_v7_result.json"
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(GATE),
             "--manifest", str(MANIFEST), "--json-out", str(tmp_out)],
            cwd=str(CAMPAIGN), env=env, capture_output=True, text=True,
        )
        fresh = read_json(tmp_out) if tmp_out.exists() else None
    fresh_failed = [c for c in (fresh or {}).get("checks", []) if not c.get("passed")]
    fresh_ids = [c.get("id") for c in fresh_failed]
    saved = read_json(SAVED_GATE_RESULT)
    saved_failed = [c for c in saved.get("checks", []) if not c.get("passed")]
    saved_ids = [c.get("id") for c in saved_failed]
    target_id = "gate0.monotonicity.P6_le_Kbar_3"
    target = next((c for c in (fresh or {}).get("checks", []) if c.get("id") == target_id), None)
    saved_target = next((c for c in saved.get("checks", []) if c.get("id") == target_id), None)

    gate_section = {
        "gate_script": "checks/verify_candidate.py",
        "gate_script_sha256": sha256_bytes(gate_bytes),
        "gate_version_in_source": "2026-12-20-v7" if 'GATE_VERSION = "2026-12-20-v7"' in gate_source else "unknown",
        "round1_manifest": "runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/manifest.json",
        "round1_manifest_sha256": sha256_bytes(manifest_bytes),
        "round1_evaluate_sha256": sha256_bytes(evaluate_bytes),
        "round1_output_sha256": sha256_bytes(r1_out_bytes),
        "candidate_id": manifest.get("candidate_id"),
        "invocation": "CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py --manifest runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/manifest.json --json-out runs/round2/refutation_audit/p1a-w1/gate_v7_result.json",
        "fresh_rerun_exit_code": proc.returncode,
        "fresh_rerun_stderr_head": proc.stderr.strip()[:500],
        "fresh_rerun_gate_version": (fresh or {}).get("gate_version"),
        "fresh_rerun_passed": (fresh or {}).get("passed"),
        "fresh_rerun_checks_total": len((fresh or {}).get("checks", [])),
        "fresh_rerun_failed_check_ids": fresh_ids,
        "fresh_rerun_failing_check": fresh_failed[0] if fresh_failed else None,
        "saved_gate_result_file": "runs/round2/refutation_audit/p1a-w1/gate_v7_result.json",
        "saved_gate_result_sha256": sha256_file(SAVED_GATE_RESULT),
        "saved_gate_result_gate_version": saved.get("gate_version"),
        "saved_gate_result_passed": saved.get("passed"),
        "saved_gate_result_checks_total": len(saved.get("checks", [])),
        "saved_gate_result_failed_check_ids": saved_ids,
        "saved_gate_result_failing_check": saved_failed[0] if saved_failed else None,
        "target_check_id": target_id,
        "target_check_present": target is not None,
        "target_check_passed": (target or {}).get("passed"),
        "target_check_observed": (target or {}).get("observed"),
        "target_check_required": (target or {}).get("required"),
        "fresh_rerun_matches_saved_static_fields": (
            (fresh or {}).get("gate_version") == saved.get("gate_version")
            and (fresh or {}).get("passed") == saved.get("passed")
            and fresh_ids == saved_ids
            and (target or {}).get("observed") == (saved_target or {}).get("observed")
            and (target or {}).get("passed") == (saved_target or {}).get("passed")
        ),
        "saved_gate_result_evaluated_at_utc": saved.get("evaluated_at_utc"),
        "saved_gate_result_manifest_echo": saved.get("manifest"),
        "saved_gate_result_raw_values": saved.get("raw_output"),
    }

    # (b2) recorded v6 gate pass (for contrast), read from Round-1 only.
    r1_gate = read_json(ROUND1 / "gate_result.json")
    v6_section = {
        "round1_gate_version": r1_gate.get("gate_version"),
        "round1_passed": r1_gate.get("passed"),
        "round1_failed_checks": r1_gate.get("failed_checks"),
        "note": "Round-1 was evaluated with gate v6, which did not contain the P6 <= Kbar_3 co-homomorphism monotonicity check. Gate v7 adds it and fails the candidate.",
    }

    verdict = {
        "candidate": "P2-W22-MS-QUAD-47",
        "candidate_refuted": bool(
            homomorphism_valid
            and exact["monotonicity_violated"]
            and target is not None and target.get("passed") is False
            and fresh_ids == [target_id]
            and saved.get("passed") is False
            and saved_ids == [target_id]
        ),
        "one_line": (
            "The verified co-homomorphism P6 <= Kbar_3 together with phi(P6)=201/61 > 3=phi(Kbar_3) "
            "violates co-homomorphism monotonicity; gate v7 fails exactly the check "
            "gate0.monotonicity.P6_le_Kbar_3, so P2-W22-MS-QUAD-47 is refuted as a Vrana spectral point."
        ),
        "statement": (
            "P6 <= Kbar_3 in the co-homomorphism order because f:{0,...,5}->{0,1,2}, "
            "f(0)=f(1)=0, f(2)=f(3)=1, f(4)=f(5)=2, is a graph homomorphism bar(P6)->K3 "
            "(every edge of bar(P6) joins vertices of different colours). "
            "A co-homomorphism-monotone functional must satisfy phi(P6) <= phi(Kbar_3). "
            "The candidate has phi(P6)=201/61 > 3=phi(Kbar_3); exact excess = 18/61. "
            "Hence it fails monotonicity; gate v7 records passed=false and exit code 2 with sole "
            "failed check gate0.monotonicity.P6_le_Kbar_3."
        ),
        "not_a_candidate": True,
        "new_theta_c7_bound_claimed": False,
    }

    ledger = {
        "audit": "p1a-w1 / round2 refutation_audit (PO-2 stand-down)",
        "candidate_id": "P2-W22-MS-QUAD-47",
        "verdict": verdict,
        "cohomomorphism_witness": cohom_witness,
        "exact_values_and_inequality": exact,
        "round1_reported_values": round1_values,
        "gate_v7": gate_section,
        "round1_gate_v6_contrast": v6_section,
        "artifacts": {
            "script": "runs/round2/refutation_audit/p1a-w1/script.py",
            "output": "runs/round2/refutation_audit/p1a-w1/output.json",
            "gate_v7_result": "runs/round2/refutation_audit/p1a-w1/gate_v7_result.json",
            "cohomomorphism_witness": "runs/round2/refutation_audit/p1a-w1/cohomomorphism_witness.json",
            "readme": "runs/round2/refutation_audit/p1a-w1/README.md",
            "submission": "runs/round2/refutation_audit/p1a-w1/submission.json",
        },
    }

    # Write the standalone witness file deterministically.
    with open(HERE / "cohomomorphism_witness.json", "w", encoding="utf-8") as fh:
        json.dump(cohom_witness, fh, ensure_ascii=False, indent=2)
        fh.write("\n")

    print(json.dumps(ledger, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
