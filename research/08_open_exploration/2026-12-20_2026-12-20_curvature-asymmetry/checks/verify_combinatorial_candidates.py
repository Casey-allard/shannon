#!/usr/bin/env python3
"""Executable gate screen for the two combinatorial candidates in
notes/theory_combinatorial.md.

Candidate A: phi_OH = clique + induced-odd-hole LP (odd holes of length >=5).
Candidate B: phi_rect = full-support fractional biclique cover of I+A.

The script reproduces the exact n<=7 values, the all-n formula checks needed
for Gate 1, the P4 vs 2K1 monotonicity counterexample for B, and fixed-seed
random small-graph stress checks for B. HiGHS is used as LP oracle; the
identities in the critical rows are exact rationals.
"""
from __future__ import annotations

import itertools
import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT.parent / "results"


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i - 1) % n] = A[i, (i + 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    return 1 - A - np.eye(len(A), dtype=int)


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    M = A + np.eye(len(A), dtype=int)
    N = B + np.eye(len(B), dtype=int)
    return ((np.kron(M, N) - np.eye(len(A) * len(B))) > 0).astype(int)


def alpha_small(A: np.ndarray) -> int:
    n = len(A)
    best = 0
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            if all(A[u, v] == 0 for u, v in itertools.combinations(S, 2)):
                best = r
    return best


def phi_oh_small(A: np.ndarray) -> float:
    """Clique + induced odd-hole LP for n <= 7."""
    n = len(A)
    rows: list[np.ndarray] = []
    rhs: list[float] = []
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            if all(A[u, v] for u, v in itertools.combinations(S, 2)):
                x = np.zeros(n)
                x[list(S)] = 1
                rows.append(x)
                rhs.append(1.0)
    for L in range(5, n + 1, 2):
        for S in itertools.combinations(range(n), L):
            deg = [sum(A[v, w] for w in S if w != v) for v in S]
            if any(t != 2 for t in deg):
                continue
            seen = {S[0]}
            st = [S[0]]
            while st:
                u = st.pop()
                for w in S:
                    if w not in seen and A[u, w]:
                        seen.add(w)
                        st.append(w)
            if len(seen) == L:
                x = np.zeros(n)
                x[list(S)] = 1
                rows.append(x)
                rhs.append((L - 1) / 2)
    res = linprog(
        -np.ones(n),
        A_ub=np.array(rows),
        b_ub=np.array(rhs),
        bounds=[(0, 1)] * n,
        method="highs",
    )
    assert res.success, res.message
    return float(-res.fun)


def phi_rect(A: np.ndarray) -> tuple[float, int, int]:
    """Full-support fractional biclique cover number of M = I + A."""
    n = len(A)
    M = ((A > 0) | np.eye(n, dtype=bool)).astype(int)
    rows = [sum(1 << v for v in range(n) if M[u, v]) for u in range(n)]
    Bs = set(rows)
    stack = list(rows)
    while stack:
        b = stack.pop()
        for r in set(rows):
            nb = b & r
            if nb and nb not in Bs:
                Bs.add(nb)
                stack.append(nb)
    rects = set()
    for B in Bs:
        Am = sum(1 << u for u in range(n) if rows[u] & B == B)
        B2 = (1 << n) - 1
        for u in range(n):
            if (Am >> u) & 1:
                B2 &= rows[u]
        rects.add((Am, B2))
    rects = sorted(rects)
    ones = [(u, v) for u in range(n) for v in range(n) if M[u, v]]
    C = np.array(
        [
            [
                1.0 if (Am >> u & 1 and Bm >> v & 1) else 0.0
                for Am, Bm in rects
            ]
            for u, v in ones
        ]
    )
    res = linprog(
        np.ones(len(rects)),
        A_ub=-C,
        b_ub=-np.ones(len(ones)),
        bounds=(0, None),
        method="highs",
    )
    assert res.success, res.message
    return float(res.fun), len(rects), len(ones)


def random_graph(n: int, p: float, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    A = np.zeros((n, n), dtype=int)
    for u in range(n):
        for v in range(u):
            if rng.random() < p:
                A[u, v] = A[v, u] = 1
    return A


def main() -> None:
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    C5sq, C7sq, C7prodC7b = strong(C5, C5), strong(C7, C7), strong(C7, C7b)

    out: dict[str, object] = {}

    # Candidate A: n=1 values by exhaustive LP.
    out["A_phi_OH_1"] = {
        "C5": phi_oh_small(C5),
        "C7": phi_oh_small(C7),
        "C7bar": phi_oh_small(C7b),
    }
    assert abs(out["A_phi_OH_1"]["C5"] - 2.0) < 1e-9
    assert abs(out["A_phi_OH_1"]["C7"] - 3.0) < 1e-9
    assert abs(out["A_phi_OH_1"]["C7bar"] - 7 / 3) < 1e-9

    # Candidate A: all-n collapse theorem, checked analytically against the
    # clique-only uniform/covers on the three required products.
    # For C5^2, C7^2 and C7 x C7bar.  The C7 x C7bar entry is hard-coded from
    # the proof (uniform x=1/6 plus fractional-clique-cover dual 49/6), not
    # obtained by an n=49 LP enumeration; the other two are exact formulas.
    A_formula = {
        "C5sq": F(5, 2) ** 2,
        "C7sq": F(7, 2) ** 2,
        "C7prodC7b": F(49, 6),
    }
    A_assess = {
        "Gate2_C5_ge_sqrt5": bool(2.0 >= np.sqrt(5)),
        "Gate3_C7_lt_theta": bool(3.0 < 3.3176672073940954),
        "Gate3_C7bar_gt_thetabar": bool((7 / 3) > 2.1099162641747427),
        "Gate3_product_ge_7": bool(3.0 * (7 / 3) >= 7),
        "submult_C5sq": bool(float(A_formula["C5sq"]) <= 2.0**2),
        "submult_C7sq": bool(float(A_formula["C7sq"]) <= 3.0**2),
        "submult_C7prodC7b": bool(float(A_formula["C7prodC7b"]) <= 3.0 * (7 / 3)),
    }
    out["A_all_n_values"] = {k: str(v) for k, v in A_formula.items()}
    out["A_gates"] = A_assess
    assert A_assess["Gate2_C5_ge_sqrt5"] is False
    assert A_assess["submult_C5sq"] is False
    assert A_assess["submult_C7sq"] is False
    assert A_assess["submult_C7prodC7b"] is False

    # Candidate B: exact rectangle-cover values on all required graphs.
    B_graphs = {
        "C5": C5,
        "C7": C7,
        "C7bar": C7b,
        "C5sq": C5sq,
        "C7sq": C7sq,
        "C7prodC7b": C7prodC7b,
        "C7bar_sq": strong(C7b, C7b),
    }
    B_vals = {}
    for name, A in B_graphs.items():
        val, nr, no = phi_rect(A)
        B_vals[name] = val
        print(f"B {name}: {val:.9f} ({nr} maximal rectangles, {no} ones)", flush=True)
    out["B_phi_rect"] = B_vals
    for key, expect in {
        "C5": 5.0,
        "C7": 7.0,
        "C7bar": 14 / 3,
        "C5sq": 25.0,
        "C7sq": 49.0,
        "C7prodC7b": 98 / 3,
        "C7bar_sq": 196 / 9,
    }.items():
        assert abs(B_vals[key] - expect) < 1e-7, (key, B_vals[key], expect)

    B_assess = {
        "Gate2_C5_ge_sqrt5": bool(B_vals["C5"] >= np.sqrt(5)),
        "Gate3_C7_lt_theta": bool(B_vals["C7"] < 3.3176672073940954),
        "Gate3_C7bar_gt_thetabar": bool(B_vals["C7bar"] > 2.1099162641747427),
        "Gate3_product_ge_7": bool(B_vals["C7"] * B_vals["C7bar"] >= 7),
        "submult_C5sq": bool(B_vals["C5sq"] <= B_vals["C5"] ** 2 + 1e-7),
        "submult_C7sq": bool(B_vals["C7sq"] <= B_vals["C7"] ** 2 + 1e-7),
        "submult_C7prodC7b": bool(B_vals["C7prodC7b"]
        <= B_vals["C7"] * B_vals["C7bar"] + 1e-7),
    }
    out["B_gates"] = B_assess
    assert B_assess["Gate2_C5_ge_sqrt5"] is True
    assert B_assess["submult_C5sq"] is True
    assert B_assess["submult_C7sq"] is True
    assert B_assess["submult_C7prodC7b"] is True
    assert B_assess["Gate3_C7_lt_theta"] is False  # 7 is far above theta

    # B is not a spectral point: co-homomorphism monotonicity counterexample.
    P4 = np.zeros((4, 4), dtype=int)
    for u, v in [(0, 1), (1, 2), (2, 3)]:
        P4[u, v] = P4[v, u] = 1
    K2b = np.zeros((2, 2), dtype=int)
    vP4, _, _ = phi_rect(P4)
    vK2b, _, _ = phi_rect(K2b)
    out["B_monotonicity_counterexample"] = {
        "phi_rect_P4": vP4,
        "phi_rect_2K1": vK2b,
        "note": "P4 -> K2 is a homomorphism of complements, so P4 <= 2K1, but 3 > 2.",
    }
    assert abs(vP4 - 3.0) < 1e-7 and abs(vK2b - 2.0) < 1e-7

    # Fixed-seed random small-graph stress checks for B validity/submult.
    random_checks = []
    for seed, (n1, n2, p) in enumerate([(4, 3, 0.5), (5, 4, 0.4), (4, 4, 0.6)], start=1):
        G1 = random_graph(n1, p, 1000 + seed)
        G2 = random_graph(n2, p, 2000 + seed)
        v1, _, _ = phi_rect(G1)
        v2, _, _ = phi_rect(G2)
        v12, _, _ = phi_rect(strong(G1, G2))
        a1, a2 = alpha_small(G1), alpha_small(G2)
        random_checks.append(
            {
                "seed": seed,
                "n1": n1,
                "n2": n2,
                "p": p,
                "alpha1": a1,
                "alpha2": a2,
                "phi1": v1,
                "phi2": v2,
                "phi12": v12,
                "valid1": v1 + 1e-7 >= a1,
                "valid2": v2 + 1e-7 >= a2,
                "submult": v12 <= v1 * v2 + 1e-7,
            }
        )
    out["B_random_stress"] = random_checks
    assert all(r["valid1"] and r["valid2"] and r["submult"] for r in random_checks)

    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / "combinatorial_candidates_results.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(out, indent=2, sort_keys=True))
    print(f"WROTE {path}")
    print("VERDICT A: fails Gate 2 and Gate 1; asymmetric only at n=1, collapses for n>=2.")
    print("VERDICT B: passes Gate 1-3 formal scales but f(C7)=7 >> theta; not spectral (monotonicity fails).")


if __name__ == "__main__":
    main()
