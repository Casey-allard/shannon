#!/usr/bin/env python3
"""PO-2 stand-down verification: exact refutation of P2-W22-MS-QUAD-47 via gate v7.

Object: phi(G) = 1/q(G), q(G) = min_{x in Delta(V)} x^T (I + (4/7) A_G) x.
Exact checks (Fraction arithmetic):
  - q(P3)=1/2, q(C4)=1/2, q(C5)=3/7, q(P6)=61/201, q(C7)=61/201, q(Cbar7)=61/140,
    q(Kbar3)=1/3  (global minima by exhaustive KKT/support enumeration over all subsets;
    all systems below are non-singular).
  - phi(P6)=201/61 > 3 = phi(Kbar3), while P6 <= Kbar3 in Vrana's co-homomorphism order:
    the complement of P6 maps homomorphically to the complement of Kbar3 = K3 via
    {0,1}->0, {2,3}->1, {4,5}->2 (a proper 3-colouring of bar(P6)).
  - Therefore phi violates co-homomorphism monotonicity and is NOT a Vrana spectral point.
    Gate v7 rerun kills the Round-1 candidate P2-W22-MS-QUAD-47.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from fractions import Fraction
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
T = Fraction(4, 7)
OUT = ROOT / "output.json"


def solve_linear(A, b):
    """Exact Gaussian elimination over Fractions; returns None if singular."""
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][k] - fac * M[col][k] for k in range(n + 1)]
    return [M[i][n] for i in range(n)]


def build_M(n, edges):
    M = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        M[i][i] = Fraction(1)
    for i, j in edges:
        M[i][j] = T
        M[j][i] = T
    return M


def q_exact(n, edges):
    """Global minimum of x^T M x over the simplex via exhaustive KKT/support enumeration."""
    if n == 1:
        return {"q": Fraction(1), "support": [0], "weights": [Fraction(1)], "n_kkt": 1, "n_singular": 0}
    M = build_M(n, edges)
    best = None
    best_support = None
    best_weights = None
    n_kkt = 0
    n_singular = 0
    for r in range(1, n + 1):
        for S in combinations(range(n), r):
            A = [[M[i][j] for j in S] + [Fraction(-1)] for i in S]
            A.append([Fraction(1)] * r + [Fraction(0)])
            b = [Fraction(0)] * r + [Fraction(1)]
            sol = solve_linear(A, b)
            if sol is None:
                n_singular += 1
                continue
            xs = sol[:r]
            mu = sol[r]
            if any(v <= 0 for v in xs):
                continue
            ok = True
            for j in range(n):
                if j in S:
                    continue
                g = sum(M[j][i] * xs[k] for k, i in enumerate(S))
                if g < mu:
                    ok = False
                    break
            if not ok:
                continue
            n_kkt += 1
            val = sum(xs[a] * M[S[a]][S[b]] * xs[b] for a in range(r) for b in range(r))
            assert val == mu
            if best is None or val < best:
                best = val
                best_support = list(S)
                best_weights = xs
    assert best is not None
    return {"q": best, "support": best_support, "weights": best_weights, "n_kkt": n_kkt, "n_singular": n_singular}


def cycle(n):
    return [(i, (i + 1) % n) for i in range(n)]


def path(n):
    return [(i, i + 1) for i in range(n - 1)]


def complement_edges(n, edges):
    es = {tuple(sorted(e)) for e in edges}
    return [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in es]


# P6 <= Kbar3 in Vrana's co-homomorphism order: hom bar(P6) -> bar(Kbar3)=K3.
P6_EDGES = path(6)
P6_COMP_EDGES = complement_edges(6, P6_EDGES)
HOM_MAP = {0: 0, 1: 0, 2: 1, 3: 1, 4: 2, 5: 2}
# K3 adjacency is complete, so a homomorphism just needs distinct images on every bar(P6) edge.
HOM_EDGES_OK = all(HOM_MAP[u] != HOM_MAP[v] for (u, v) in P6_COMP_EDGES)
SAME_COLOR_CLASSES = [[0, 1], [2, 3], [4, 5]]
# each colour class must be independent in bar(P6) (i.e. a clique in P6)
COLOR_CLASSES_CLIQUES_IN_P6 = all(
    (min(a, b), max(a, b)) in {tuple(sorted(e)) for e in P6_EDGES}
    for cls in SAME_COLOR_CLASSES for a, b in combinations(cls, 2)
)

GRAPHS = {
    "Kbar_2": (2, []),
    "Kbar_3": (3, []),
    "Kbar_4": (4, []),
    "P3": (3, path(3)),
    "C4": (4, cycle(4)),
    "C5": (5, cycle(5)),
    "P6": (6, path(6)),
    "C7": (7, cycle(7)),
    "Cbar7": (7, complement_edges(7, cycle(7))),
}


def main():
    values = {}
    for name, (n, edges) in GRAPHS.items():
        r = q_exact(n, edges)
        q = r["q"]
        phi = Fraction(1) / q
        values[name] = {
            "n": n,
            "n_edges": len(edges),
            "q": str(q),
            "q_float": float(q),
            "phi": str(phi),
            "phi_float": float(phi),
            "minimizer_support": r["support"],
            "minimizer_weights": [str(w) for w in r["weights"]],
            "n_feasible_Kkt_candidates": r["n_kkt"],
            "n_singular_faces": r["n_singular"],
        }

    phi_p6 = Fraction(values["P6"]["phi"])
    phi_kbar3 = Fraction(values["Kbar_3"]["phi"])
    gap = phi_p6 - phi_kbar3
    assert phi_p6 == Fraction(201, 61)
    assert phi_kbar3 == Fraction(3, 1)
    assert gap == Fraction(18, 61) and gap > 0
    assert HOM_EDGES_OK and COLOR_CLASSES_CLIQUES_IN_P6

    out = {
        "meta": {
            "agent": "p1f-w1",
            "round": 2,
            "workstream": "PO-2 / runs/round2/po2_msquad",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "python": sys.version,
            "platform": platform.platform(),
            "run_command": 'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py',
        },
        "status": "refuted",
        "stand_down": True,
        "why_stand_down": "Lead notice: gate v7 cold rerun kills P2-W22-MS-QUAD-47 via co-homomorphism monotonicity; PO-2 proof obligation is moot. Search stopped; only this exact verification is recorded.",
        "object": {
            "candidate_id": "P2-W22-MS-QUAD-47",
            "t": "4/7",
            "definition": "phi(G)=1/q(G), q(G)=min_{x in Delta(V)} x^T (I + (4/7) A_G) x",
            "validity_note": "phi(G)>=alpha(G) was proved in Round 1; the kill is NOT validity but co-homomorphism monotonicity (Vrana P4/co-hom contravariance).",
        },
        "exact_values": values,
        "monotonicity_violation": {
            "order_used": "Vrana co-homomorphism order: G <= H iff there is a graph homomorphism bar(G) -> bar(H). A spectral point/functional must be monotone: G<=H => phi(G)<=phi(H).",
            "G": "P6",
            "H": "Kbar_3",
            "complement_of_G": "bar(P6)",
            "complement_of_H": "bar(Kbar_3) = K3",
            "homomorphism_bar_P6_to_K3": {str(k): v for k, v in HOM_MAP.items()},
            "colour_classes": SAME_COLOR_CLASSES,
            "explanation": "Partition V(P6) into the three edges {0,1},{2,3},{4,5}; each is a clique in P6 hence independent in bar(P6), so assigning one K3-colour per edge is a proper 3-colouring of bar(P6), i.e. a homomorphism bar(P6)->K3.",
            "n_edges_bar_P6": len(P6_COMP_EDGES),
            "all_barP6_edges_map_to_K3_edges": HOM_EDGES_OK,
            "colour_classes_are_cliques_in_P6": COLOR_CLASSES_CLIQUES_IN_P6,
            "phi_P6": str(phi_p6),
            "phi_P6_float": float(phi_p6),
            "alpha_P6": 3,
            "phi_Kbar3": str(phi_kbar3),
            "phi_Kbar3_float": float(phi_kbar3),
            "violation_gap": str(gap),
            "violation_gap_float": float(gap),
            "inequality_violated": "phi(P6)=201/61 > 3=phi(Kbar3) while P6 <= Kbar3",
            "verdict": "phi is not monotone under Vrana's co-homomorphism order; P2-W22-MS-QUAD-47 is refuted/killed by gate v7. (Note alpha(P6)=3 <= 201/61, so the validity inequality phi>=alpha is not the failing check.)",
        },
        "gate_v7_kill_statement": "P6 = 201/61 = 3.295081967... > 3 = alpha(P6) = phi(Kbar3), with P6 <= Kbar3 co-homomorphism => fails Vrana P4/co-hom monotonicity.",
        "round1_reported_values_reproduced": {
            "P3": "2",
            "C4": "2",
            "P6": "201/61",
            "C7": "201/61",
            "Cbar7": "140/61",
            "C5": "7/3",
            "Kbar_2": "2",
            "Kbar_3": "3",
            "Kbar_4": "4",
        },
        "limitations": "This is a stand-down verification of the already-known gate-v7 kill, not a counterexample to submultiplicativity q(G⊠H)>=q(G)q(H). No submultiplicativity search result is claimed; exploratory tools were stopped/removed.",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    # sha256 of output for reporting
    with open(OUT, "rb") as fh:
        h = hashlib.sha256(fh.read()).hexdigest()

    print("=== PO-2 stand-down: exact kill verification (P2-W22-MS-QUAD-47) ===")
    for name in ["P3", "C4", "C5", "P6", "C7", "Cbar7", "Kbar_2", "Kbar_3", "Kbar_4"]:
        v = values[name]
        print(f"{name:7s} q={v['q']:>10s}  phi={v['phi']:>10s}  ({v['phi_float']:.10f})  support={v['minimizer_support']}")
    print()
    print("co-hom P6 <= Kbar3: hom bar(P6)->bar(Kbar3)=K3")
    print("  map:", HOM_MAP, " colour classes:", SAME_COLOR_CLASSES)
    print("  bar(P6) edges:", P6_COMP_EDGES)
    print("  all bar(P6) edges map to K3 edges:", HOM_EDGES_OK)
    print("  colour classes are cliques in P6:", COLOR_CLASSES_CLIQUES_IN_P6)
    print()
    print(f"phi(P6) = {phi_p6} = {float(phi_p6):.10f}  >  3 = phi(Kbar3)")
    print(f"violation gap = {gap} = {float(gap):.10f}")
    print("VERDICT: phi not monotone under Vrana co-homomorphism order -> candidate refuted/killed; PO-2 stood down.")
    print("output.json sha256:", h)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
