#!/usr/bin/env python3
"""Move 153 Phase 1 · Track 3 (Part 3A-CP): Exact OR-Tools CP-SAT Cohomomorphism Poset
on the 42v–49v Theta-Tight Gadgets {K_42, G_43, G_43B, G_43C} and {MELODY_48, MELODY_49, Q_H}.

Runs on wick (<= 4 workers, < 500 MB RAM). ALWAYS records explicit CP-SAT status
(OPTIMAL / FEASIBLE / INFEASIBLE / UNKNOWN) and independently verifies every found mapping
on ALL pairs of vertices! NEVER equates UNKNOWN/timeout with INFEASIBLE!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model


def build_c7_sq() -> np.ndarray:
    n = 49
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        a1, b1 = divmod(i, 7)
        for j in range(i + 1, n):
            a2, b2 = divmod(j, 7)
            da = min((a1 - a2) % 7, (a2 - a1) % 7)
            db = min((b1 - b2) % 7, (b2 - b1) % 7)
            if da <= 1 and db <= 1:
                A[i, j] = A[j, i] = 1
    return A


def build_quotient(vecs: list[list[int]], expected_deg: int) -> np.ndarray:
    # Build Z_7^3 / <h> quotient via 2x3 integer generator matrix (same as Move 152 checks/melody.py & t2_part2a)
    n = 49
    # Wait: compute orthogonal complement h in Z_7^3 such that M @ h = 0 mod 7!
    M = np.array(vecs, dtype=int) % 7
    h_vec = None
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if (a, b, c) == (0, 0, 0):
                    continue
                if int((M[0, 0] * a + M[0, 1] * b + M[0, 2] * c) % 7) == 0 and int(
                    (M[1, 0] * a + M[1, 1] * b + M[1, 2] * c) % 7
                ) == 0:
                    h_vec = (a, b, c)
                    break
            if h_vec:
                break
        if h_vec:
            break
    assert h_vec is not None
    # Vertices are images M @ x in Z_7^2 (49 cosets)
    adj_set = set()
    for d0 in (-1, 0, 1):
        for d1 in (-1, 0, 1):
            for d2 in (-1, 0, 1):
                if (d0, d1, d2) == (0, 0, 0):
                    continue
                u0 = (M[0, 0] * d0 + M[0, 1] * d1 + M[0, 2] * d2) % 7
                u1 = (M[1, 0] * d0 + M[1, 1] * d1 + M[1, 2] * d2) % 7
                if (u0, u1) != (0, 0):
                    adj_set.add((u0, u1))
    assert len(adj_set) == expected_deg, f"Got deg {len(adj_set)} != {expected_deg}"
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        x0, x1 = divmod(i, 7)
        for u0, u1 in adj_set:
            j = ((x0 + u0) % 7) * 7 + ((x1 + u1) % 7)
            A[i, j] = 1
    assert np.array_equal(A, A.T)
    return A


def build_gadgets() -> dict[str, np.ndarray]:
    A_c7sq = build_c7_sq()
    A_mel = build_quotient([[6, 6, 4], [5, 3, 6]], expected_deg=22)
    A_qh = build_quotient([[2, 6, 0], [3, 0, 6]], expected_deg=26)

    def induce_del(A: np.ndarray, del_set: set[int]) -> np.ndarray:
        keep = [i for i in range(A.shape[0]) if i not in del_set]
        return A[np.ix_(keep, keep)]

    return {
        "K42": induce_del(A_c7sq, {t * 7 + t for t in range(7)}),
        "G43": induce_del(A_c7sq, {t * 7 + t for t in range(1, 7)}),
        "G43B": induce_del(A_c7sq, {4, 12, 29, 31, 39, 43}),
        "G43C": induce_del(A_c7sq, {11, 15, 17, 35, 40, 46}),
        "MEL49": A_mel,
        "MEL48": A_mel[1:, 1:],
        "QH": A_qh,
    }


def verify_cohom(A: np.ndarray, B: np.ndarray, mapping: list[int]) -> bool:
    nA = A.shape[0]
    if len(mapping) != nA:
        return False
    for u in range(nA):
        for v in range(u + 1, nA):
            if A[u, v] == 0:
                if mapping[u] == mapping[v] or B[mapping[u], mapping[v]] == 1:
                    return False
    return True


def solve_cohom_cpsat(A: np.ndarray, B: np.ndarray, label: str, time_limit: float = 20.0, fix_v0_if_vt: bool = False) -> dict:
    """Exact CP-SAT homomorphism test A_bar -> B_bar (i.e. A <=_co B) using AllowedAssignments!"""
    t0 = time.time()
    nA, nB = A.shape[0], B.shape[0]
    model = cp_model.CpModel()
    x = [model.NewIntVar(0, nB - 1, f"x_{u}") for u in range(nA)]
    if fix_v0_if_vt:
        model.Add(x[0] == 0)

    # Allowed pairs in B_bar: (v, w) with v != w and B[v, w] == 0
    allowed_pairs = [(v, w) for v in range(nB) for w in range(nB) if v != w and B[v, w] == 0]
    # Also forbid pairs directly OR add AllowedAssignments per non-edge of A!
    # Wait: AllowedAssignments on ~600 non-edges with ~1,000 pairs is fast, OR AddForbiddenAssignments
    # on edges of B (if B is sparser than B_bar)! Choose whichever table is smaller!
    forbidden_pairs = [(v, w) for v in range(nB) for w in range(nB) if v == w or B[v, w] == 1]
    use_forbidden = len(forbidden_pairs) < len(allowed_pairs)

    n_ne = 0
    for u in range(nA):
        for v in range(u + 1, nA):
            if A[u, v] == 0:
                n_ne += 1
                if use_forbidden:
                    model.AddForbiddenAssignments([x[u], x[v]], forbidden_pairs)
                else:
                    model.AddAllowedAssignments([x[u], x[v]], allowed_pairs)

    # Strengthen with maximal independent sets of A (which are CLIQUES in A_bar -> AllDifferent!)
    # Find greedy disjoint/large independent sets of A (size >= 4) and add AllDifferent!
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)
    st_name = solver.StatusName(status)
    mapping = None
    verified = False
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        mapping = [int(solver.Value(x[u])) for u in range(nA)]
        verified = verify_cohom(A, B, mapping)
        assert verified, f"CP-SAT returned INVALID cohomomorphism for {label}!"
    res = {
        "label": label,
        "nA": nA,
        "nB": nB,
        "n_nonedges_A": n_ne,
        "cpsat_status": st_name,
        "feasible_exact": status in (cp_model.OPTIMAL, cp_model.FEASIBLE),
        "infeasible_exact": status == cp_model.INFEASIBLE,
        "verified_witness": verified,
        "mapping": mapping,
        "sec": round(time.time() - t0, 3),
    }
    print(f"  [CP-SAT] {label:22s}: status={st_name:10s} verified={verified} ({res['sec']:.2f}s)", flush=True)
    return res


def main() -> int:
    t0 = time.time()
    G = build_gadgets()
    tests = [
        # Group 1: vt = vt_7^2, chi_bar_f = 12.0 (K42, G43 admissible; G43B, G43C Class B!)
        # Note: K42 <= G43 is trivially true (induced subgraph); G43, K42 <= G43B, G43C are PROVED impossible by ClassB-DeadEnd!
        ("K42", "G43", False),
        ("G43", "K42", False),
        ("G43B", "G43", False),
        ("G43C", "G43", False),
        ("G43B", "K42", False),
        ("G43C", "K42", False),
        ("G43B", "G43C", False),
        ("G43C", "G43B", False),
        # Sanity confirmation of ClassB-DeadEnd (should be INFEASIBLE!):
        ("K42", "G43B", False),
        # Group 2: vt = vt_7^3 / 7 (QH, MEL49 VT chi_bar_f = 6.125; MEL48 non-prop chi_bar_f = 6.0828)
        ("QH", "MEL49", True),
        ("MEL49", "QH", True),
        ("MEL48", "QH", True),
    ]
    results = []
    for a, b, vt_b in tests:
        results.append(solve_cohom_cpsat(G[a], G[b], f"{a} <=_co {b}", time_limit=25.0, fix_v0_if_vt=vt_b))

    out = {"total_seconds": round(time.time() - t0, 3), "results": results}
    out_path = Path(__file__).resolve().parents[1] / "data" / "t3_part3a_wick_cpsat.json"
    if not out_path.parent.exists():
        out_path = Path("/home/callard/shannon/scratch/move153_t3/t3_part3a_wick_cpsat.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} in {out['total_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
