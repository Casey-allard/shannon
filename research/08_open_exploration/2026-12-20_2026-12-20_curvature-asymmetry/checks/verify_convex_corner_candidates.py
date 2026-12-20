#!/usr/bin/env python3
"""Executable gates for the two convex-corner candidates in
notes/theory_convex_corner.md.

I. Complement-reflection theta mixture F_t = (1-t)F_theta(G)+t F_theta(Gbar).
   It is concave and passes the C5/C7/complement scalar window, but violates
   Gate 1 normalization on Kbar_2 and validity on P6.
II. Induced-perfect-subgraph saturation corner C_loc.
   It fails the C5 calibration and the lower tensor inclusion C2 on C5^2.

All critical numbers are elementary/logarithmic or exact rational LP radii.
"""
from __future__ import annotations

import itertools
import json
import math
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


def is_clique(S, A):
    return all(A[u, v] for u, v in itertools.combinations(S, 2))


def clique_list(A, S):
    out = []
    for r in range(1, len(S) + 1):
        for T in itertools.combinations(S, r):
            if is_clique(T, A):
                out.append(T)
    return out


def induced_is_cycle(A, T):
    """Check whether A[T] is an induced cycle C_|T| (or its complement)."""
    m = len(T)
    if m < 5:
        return False
    for mode in (0, 1):
        # mode 0: A[T] is a cycle; mode 1: complement of A[T] is a cycle.
        deg = []
        for i, v in enumerate(T):
            d = 0
            for j, w in enumerate(T):
                if i == j:
                    continue
                e = bool(A[v, w]) if mode == 0 else not bool(A[v, w])
                if e:
                    d += 1
            deg.append(d)
        if any(d != 2 for d in deg):
            continue
        # connectedness
        seen = {0}
        st = [0]
        while st:
            i = st.pop()
            for j, w in enumerate(T):
                if j in seen or j == i:
                    continue
                e = bool(A[T[i], w]) if mode == 0 else not bool(A[T[i], w])
                if e:
                    seen.add(j)
                    st.append(j)
        if len(seen) == m:
            return True
    return False


def is_perfect_induced(A, S):
    """Strong perfect graph theorem for small graphs: no induced odd hole/antihole >=5."""
    m = len(S)
    for L in (5, 7):
        if L > m:
            continue
        for T in itertools.combinations(S, L):
            if induced_is_cycle(A, T):
                return False
    return True


def c_for_subset(A, S):
    """max c such that c*1_S is in VP(overline{G[S]}).

    VP(overline{G[S]}) is the convex hull of characteristic vectors of
    **cliques of G[S]** (independent sets of the complement).
    """
    if not S:
        return 1.0
    cliques = clique_list(A, S)
    idx = {v: i for i, v in enumerate(S)}
    C = np.zeros((len(S), len(cliques)))
    for j, T in enumerate(cliques):
        for v in T:
            C[idx[v], j] = 1.0
    # maximize c subject to C w >= c 1, sum w =1, w>=0
    # variables [w_0..w_{m-1}, c]
    m = len(cliques)
    cobj = np.zeros(m + 1)
    cobj[-1] = -1.0
    A_ub = np.zeros((len(S), m + 1))
    A_ub[:, :m] = -C
    A_ub[:, -1] = 1.0
    b_ub = np.zeros(len(S))
    A_eq = np.zeros((1, m + 1))
    A_eq[0, :m] = 1.0
    b_eq = np.array([1.0])
    bounds = [(0.0, None)] * m + [(0.0, 1.0)]
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                  bounds=bounds, method="highs")
    assert res.success, res.message
    return float(res.x[-1])


def c_loc(A):
    n = len(A)
    best = 1.0
    bestS = None
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            if not is_perfect_induced(A, S):
                continue
            val = c_for_subset(A, S)
            if val < best:
                best, bestS = val, S
    return best, bestS


def find_independent(A, size):
    n = len(A)
    for S in itertools.combinations(range(n), size):
        if all(A[u, v] == 0 for u, v in itertools.combinations(S, 2)):
            return S
    return None


def main() -> None:
    c = math.cos(math.pi / 7)
    th7 = 7 * c / (1 + c)
    th7b = 1 + 1 / c
    out = {}

    # Candidate I: exact scalar family; choose t=0.01.
    t = 0.01
    f5 = math.sqrt(5)
    f7 = 2 ** ((1 - t) * math.log2(th7) + t * math.log2(th7b))
    fb = 2 ** ((1 - t) * math.log2(th7b) + t * math.log2(th7))
    fP6 = 2 ** ((1 - t) * math.log2(3) + t * math.log2(2))
    fKbar2 = 2 ** ((1 - t) * math.log2(2) + t * math.log2(1))
    tmax = (math.log2(th7) - math.log2(3.2588407547461085)) / (
        math.log2(th7) - math.log2(th7b)
    )
    candI = {
        "t": t,
        "tmax_approx": tmax,
        "f_C5": f5,
        "f_C7": f7,
        "f_C7bar": fb,
        "f_P6": fP6,
        "f_Kbar2": fKbar2,
        "jump_C7": math.log2(f7 / 3),
        "jump_C7bar": math.log2(fb / 2),
        "Gate2_C5": bool(f5 >= math.sqrt(5)),
        "Gate3_C7_lt_theta": bool(f7 < th7),
        "Gate3_C7bar_gt_thetabar": bool(fb > th7b),
        "Gate3_product": bool(f7 * fb >= 7),
        "Gate1_normalization_Kbar2": bool(fKbar2 >= 2.0),
        "Gate1_validity_P6": bool(fP6 >= 3.0),
        "P3_witness": "F_t(Kbar_2,u)=(1-t)*1 != 1=h(1/2)",
    }
    out["candidate_I_reflection_mixture"] = candI
    assert candI["Gate2_C5"] is True
    assert candI["Gate3_C7_lt_theta"] is True
    assert candI["Gate3_C7bar_gt_thetabar"] is True
    assert candI["Gate3_product"] is True
    assert candI["Gate1_normalization_Kbar2"] is False
    assert candI["Gate1_validity_P6"] is False

    # Candidate II: exact uniform radii from all subsets n<=7.
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    loc = {}
    for name, A in [("C5", C5), ("C7", C7), ("C7bar", C7b)]:
        val, S = c_loc(A)
        loc[name] = {"c_loc": val, "witness_subset": list(S)}
    out["candidate_II_local_saturation"] = loc
    assert abs(loc["C5"]["c_loc"] - 0.5) < 1e-8
    assert abs(loc["C7"]["c_loc"] - 1 / 3) < 1e-8
    assert abs(loc["C7bar"]["c_loc"] - 0.5) < 1e-8

    # C2 falsifier: x=1/2 1_5 in C_loc(C5); x tensor x =1/4 1_25 is outside
    # C_loc(C5^2), because an independent 5-set S induces Kbar_5 and forces
    # sum_{S} x <=1, while its mass is 5/4.
    C5sq = strong(C5, C5)
    S5 = find_independent(C5sq, 5)
    assert S5 is not None
    out["candidate_II_C2_falsifier"] = {
        "independent_5_set": [list(map(int, x)) for x in [S5]] if S5 else None,
        "mass_on_S": 5 / 4,
        "required_bound": 1.0,
        "violation": 5 / 4 > 1,
    }
    assert out["candidate_II_C2_falsifier"]["violation"] is True

    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / "convex_corner_candidates_results.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(out, indent=2, sort_keys=True))
    print(f"WROTE {path}")
    print("VERDICT I: scalar target passes; Gate 1 normalization/validity fails (Kbar2, P6).")
    print("VERDICT II: fails C5 calibration and C2 lower tensor inclusion on C5^2.")


if __name__ == "__main__":
    main()
