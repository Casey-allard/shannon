#!/usr/bin/env python3
"""p2-w18 Round-2 refutation audit: explicit co-homomorphism maps, induced P4
inequalities, and reproduction of the W04 / MS-QUAD gate-v7 failures.

Co-homomorphisms verified by explicit maps (hom bar(A) -> bar(B)):
  P3 <= Kbar2 : bar(P3)  -> K2     [0,0,1]
  C4 <= Kbar2 : bar(C4)  -> K2     [0,0,1,1]        (bar(C4)=2K2)
  P6 <= Kbar3 : bar(P6)  -> K3     [0,0,1,1,2,2]
  P6 <= C7    : bar(P6)  -> bar(C7)[0,0,4,4,2,2]
  Cbar7 <= C5 : C7       -> C5     [0,1,0,1,2,3,4]
  C5 <= C7    : C5       -> bar(C7)[0,2,0,2,4]
  Cbar7 <= C7 : C7       -> bar(C7)[0,2,0,2,0,2,4]  (composition / direct)

Induced P4 inequalities:
  phi(P3)<=phi(Kbar2), phi(C4)<=phi(Kbar2), phi(P6)<=phi(Kbar3),
  phi(P6)<=phi(C7), phi(Cbar7)<=phi(C5)<=phi(C7).

W04 = P2-W04-CLOSEDWALK-FCC:
  N=I+A, c_j(v)=(N^j)_vv, w_v=c4^3 c5^{-2.23},
  C(G)=D_w QSTAB(G)^o cap STAB(G)^o, phi=1/max_{b in C} min_v b_v.
  Values reproduced independently by LP from the definition.

MS-QUAD = P2-W22-MS-QUAD-47:
  phi(G)=1/min_{x in Delta} x^T (I+(4/7)A_G) x.
  Values reproduced exactly with rational arithmetic by enumerating every
  nonempty support and solving M_S y = 1 exactly (Fraction), taking
  q = min 1/(1^T y) over supports with y>0 (global minimiser must be such a
  stationary point on its support; here every support is nonsingular).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Writes output.json next to this file.
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
TILT = Fraction(4, 7)

# ---------------------------------------------------------------------------
# Graphs
# ---------------------------------------------------------------------------

def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = True
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=bool)


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def is_hom(A: np.ndarray, B: np.ndarray, mapping: list[int]) -> bool:
    if len(mapping) != A.shape[0]:
        return False
    for i in range(A.shape[0]):
        if not (0 <= mapping[i] < B.shape[0]):
            return False
        for j in range(A.shape[0]):
            if A[i, j] and not B[mapping[i], mapping[j]]:
                return False
    return True


def edges_of(A: np.ndarray) -> list[tuple[int, int]]:
    return [(i, j) for i in range(A.shape[0])
            for j in range(i + 1, A.shape[0]) if A[i, j]]


# ---------------------------------------------------------------------------
# PO-1 / W04: independent LP implementation
# ---------------------------------------------------------------------------
def maximal_cliques(A: np.ndarray) -> list[list[int]]:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out: list[list[int]] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            out.append([i for i in range(n) if R >> i & 1])
            return
        ux = P | X
        bu, bc = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            u &= ~b
            c = (P & nbr[v]).bit_count()
            if c > bc:
                bc, bu = c, v
        cand = P & ~nbr[bu] if bu >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def c4_c5_exact(A: np.ndarray) -> tuple[list[int], list[int]]:
    n = A.shape[0]
    N = A.astype(object) + np.eye(n, dtype=object)
    N2 = N @ N
    N4 = N2 @ N2
    N5 = N4 @ N
    return [int(N4[i, i]) for i in range(n)], [int(N5[i, i]) for i in range(n)]


def w04_value(A: np.ndarray) -> dict:
    """LP for phi_1(G)=1/max_{b in C(G)} min_v b_v, from the definition."""
    n = A.shape[0]
    c4, c5 = c4_c5_exact(A)
    w = np.array([(c4[i] ** 3) * (float(c5[i]) ** (-2.23)) for i in range(n)])
    cliques = [c for c in maximal_cliques(A) if c]
    mis = [c for c in maximal_cliques(complement(A)) if c]
    m = len(cliques)
    Nvar = m + n + 1
    c = np.zeros(Nvar)
    c[-1] = -1.0
    A_ub, b_ub = [], []
    row = np.zeros(Nvar)
    row[:m] = 1.0
    A_ub.append(row)
    b_ub.append(1.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = -float(w[v])
        row[-1] = 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    for I in mis:
        row = np.zeros(Nvar)
        for v in I:
            row[m + v] = float(w[v])
        A_ub.append(row)
        b_ub.append(1.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(f"W04 LP failed: {res.message}")
    return {"phi": float(1.0 / res.x[-1]), "c4": c4, "c5": c5,
            "weights": [float(v) for v in w]}


# ---------------------------------------------------------------------------
# PO-2 / MS-QUAD: exact rational support stationary enumeration
# ---------------------------------------------------------------------------
def _solve_fraction(M: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    n = len(b)
    aug = [list(M[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("singular matrix")
        aug[col], aug[piv] = aug[piv], aug[col]
        p = aug[col][col]
        for j in range(col, n + 1):
            aug[col][j] /= p
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                for j in range(col, n + 1):
                    aug[r][j] -= f * aug[col][j]
    return [aug[i][n] for i in range(n)]


def msquad_exact(A: np.ndarray) -> dict:
    n = A.shape[0]
    best = None
    best_support = None
    best_x = None
    n_stationary = 0
    singular = 0
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        k = len(idx)
        M = [[Fraction(1) if i == j else
              (TILT if A[idx[i], idx[j]] else Fraction(0))
              for j in range(k)] for i in range(k)]
        try:
            y = _solve_fraction(M, [Fraction(1)] * k)
        except ZeroDivisionError:
            singular += 1
            continue
        s = sum(y)
        if s <= 0:
            continue
        x = [v / s for v in y]
        if min(x) <= 0:
            continue
        n_stationary += 1
        q = Fraction(1) / s
        if best is None or q < best:
            best, best_support, best_x = q, idx, x
    assert best is not None
    return {
        "q_exact": str(best), "phi_exact": str(1 / best),
        "q_float": float(best), "phi_float": float(1 / best),
        "support": best_support, "x_exact": [str(v) for v in best_x],
        "n_positive_stationary_supports": n_stationary,
        "singular_supports": singular,
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    t0 = time.time()
    P3 = path(3)
    P3b = complement(P3)
    C4 = cycle(4)
    C4b = complement(C4)
    P6 = path(6)
    P6b = complement(P6)
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    K1 = empty(1)
    K2 = np.array([[False, True], [True, False]], dtype=bool)
    K2b = complement(K2)
    K3 = complete(3)
    Kbar2 = empty(2)
    Kbar3 = empty(3)

    G = {
        "K1": K1, "K2": K2, "Kbar2": Kbar2, "Kbar3": Kbar3,
        "K3": K3, "P3": P3, "Pbar3": P3b, "C4": C4, "C4bar": C4b,
        "P6": P6, "Pbar6": P6b, "C5": C5, "C7": C7, "Cbar7": C7b,
    }

    # ---- explicit co-homomorphism maps -----------------------------------
    cohoms = [
        {
            "name": "P3 <= Kbar2",
            "bar_source": "Pbar3", "bar_target": "K2", "map": [0, 0, 1],
            "inequality": "phi(P3) <= phi(Kbar2)",
        },
        {
            "name": "C4 <= Kbar2",
            "bar_source": "C4bar", "bar_target": "K2", "map": [0, 0, 1, 1],
            "inequality": "phi(C4) <= phi(Kbar2)",
        },
        {
            "name": "P6 <= Kbar3",
            "bar_source": "Pbar6", "bar_target": "K3", "map": [0, 0, 1, 1, 2, 2],
            "inequality": "phi(P6) <= phi(Kbar3)",
        },
        {
            "name": "P6 <= C7",
            "bar_source": "Pbar6", "bar_target": "Cbar7", "map": [0, 0, 4, 4, 2, 2],
            "inequality": "phi(P6) <= phi(C7)",
        },
        {
            "name": "Cbar7 <= C5",
            "bar_source": "C7", "bar_target": "C5", "map": [0, 1, 0, 1, 2, 3, 4],
            "inequality": "phi(Cbar7) <= phi(C5)",
        },
        {
            "name": "C5 <= C7",
            "bar_source": "C5", "bar_target": "Cbar7", "map": [0, 2, 0, 2, 4],
            "inequality": "phi(C5) <= phi(C7)",
        },
        {
            "name": "Cbar7 <= C7",
            "bar_source": "C7", "bar_target": "Cbar7", "map": [0, 2, 0, 2, 0, 2, 4],
            "inequality": "phi(Cbar7) <= phi(C7)",
        },
    ]
    for c in cohoms:
        A = G[c["bar_source"]]
        B = G[c["bar_target"]]
        c["source_edges"] = edges_of(A)
        c["target_edges"] = edges_of(B)
        c["hom_verified"] = is_hom(A, B, c["map"])
        c["mapped_edges"] = [[c["map"][i], c["map"][j]] for i, j in edges_of(A)]
        # check every mapped source edge is a target edge
        c["all_source_edges_map_to_target_edges"] = all(
            B[c["map"][i], c["map"][j]] for i, j in edges_of(A))
        assert c["hom_verified"] == c["all_source_edges_map_to_target_edges"]
        assert c["hom_verified"], c["name"]

    # ---- W04 values by independent LP ------------------------------------
    w04 = {k: w04_value(G[k]) for k in
           ["K1", "K2", "Kbar2", "Kbar3", "P3", "C4", "P6", "C7", "Cbar7",
            "C5", "Pbar6"]}
    # cross-check vertex-transitive closed forms phi=chi_bar_f/w
    closed_checks = {}
    for name, chi in [("C5", Fraction(5, 2)), ("C7", Fraction(7, 2)),
                      ("Cbar7", Fraction(7, 3))]:
        c4 = w04[name]["c4"]
        c5 = w04[name]["c5"]
        assert len(set(c4)) == 1 and len(set(c5)) == 1
        w = (c4[0] ** 3) * float(c5[0]) ** (-2.23)
        closed = float(chi) / w
        closed_checks[name] = {
            "chi_bar_f": str(chi), "c4": c4[0], "c5": c5[0],
            "closed_form": closed, "lp_value": w04[name]["phi"],
            "abs_diff": abs(closed - w04[name]["phi"]),
            "match": abs(closed - w04[name]["phi"]) < 1e-10,
        }
    assert all(v["match"] for v in closed_checks.values())

    # ---- MS-QUAD exact values --------------------------------------------
    ms = {k: msquad_exact(G[k]) for k in
          ["K1", "K2", "Kbar2", "Kbar3", "K3", "P3", "C4", "P6", "C7",
           "Cbar7", "C5", "Pbar6"]}
    assert Fraction(ms["P6"]["phi_exact"]) == Fraction(201, 61)
    assert Fraction(ms["Kbar3"]["phi_exact"]) == Fraction(3, 1)

    # ---- induced inequalities and reproduced violations -----------------
    relation_checks = []
    for c in cohoms:
        name = c["name"]
        # W04
        if name.startswith("P3"):
            lhs_g, rhs_g = "P3", "Kbar2"
        elif name.startswith("C4"):
            lhs_g, rhs_g = "C4", "Kbar2"
        elif name.startswith("P6 <= Kbar3"):
            lhs_g, rhs_g = "P6", "Kbar3"
        elif name.startswith("P6 <= C7"):
            lhs_g, rhs_g = "P6", "C7"
        elif name.startswith("Cbar7 <= C5"):
            lhs_g, rhs_g = "Cbar7", "C5"
        elif name.startswith("C5 <= C7"):
            lhs_g, rhs_g = "C5", "C7"
        else:
            lhs_g, rhs_g = "Cbar7", "C7"
        wl, wr = w04[lhs_g]["phi"], w04[rhs_g]["phi"]
        ml = Fraction(ms[lhs_g]["phi_exact"])
        mr = Fraction(ms[rhs_g]["phi_exact"])
        relation_checks.append({
            "cohom": name, "bar_hom": f"{c['bar_source']} -> {c['bar_target']}",
            "map": c["map"], "hom_verified": c["hom_verified"],
            "inequality": c["inequality"],
            "W04": {
                "lhs_graph": lhs_g, "rhs_graph": rhs_g,
                "lhs": wl, "rhs": wr, "margin_lhs_minus_rhs": wl - wr,
                "violated": wl > wr + 1e-9,
            },
            "MSQUAD": {
                "lhs_graph": lhs_g, "rhs_graph": rhs_g,
                "lhs_exact": str(ml), "rhs_exact": str(mr),
                "lhs_float": float(ml), "rhs_float": float(mr),
                "margin_exact": str(ml - mr),
                "margin_float": float(ml - mr),
                "violated": ml > mr,
            },
        })

    w04_failures = [r for r in relation_checks if r["W04"]["violated"]]
    ms_failures = [r for r in relation_checks if r["MSQUAD"]["violated"]]

    # W04 Pbar6 > Kbar2 supplement (from the support contrib exact proof)
    supplement = {
        "W04_Pbar6_gt_Kbar2": {
            "witness_hom": "P6 -> K2", "map": [0, 1, 0, 1, 0, 1],
            "W04_phi_Pbar6_lp": w04["Pbar6"]["phi"],
            "W04_phi_Kbar2": w04["Kbar2"]["phi"],
            "violated": w04["Pbar6"]["phi"] > w04["Kbar2"]["phi"] + 1e-9,
            "exact_proof_note": "phi_1(Pbar6)>2 proved by integer-root bound 14713932341/12940900956>1 and QSTAB separator x=(0,1,1,0,0,0); see runs/round2/pod2_vrana/contrib/p2-w18/.",
        },
        "MSQUAD_Pbar6_gt_Kbar2": {
            "witness_x": ["3/20", "7/20", "7/20", "3/20", "0", "0"],
            "xTMx_exact": "61/140", "phi_lower_bound": "140/61",
            "phi_Kbar2": "2",
            "violated": Fraction(140, 61) > 2,
        },
        "MSQUAD_K2_gt_K1": {
            "witness_hom": "Kbar2 -> K1", "map": [0, 0],
            "phi_K2_exact": ms["K2"]["phi_exact"],
            "phi_K1_exact": ms["K1"]["phi_exact"],
            "violated": Fraction(ms["K2"]["phi_exact"]) > Fraction(ms["K1"]["phi_exact"]),
        },
        "MSQUAD_P6_gt_Kbar3_gate_failure": {
            "phi_P6_exact": "201/61", "phi_Kbar3_exact": "3",
            "difference_exact": "18/61", "difference_float": 18.0 / 61.0,
            "violated": Fraction(201, 61) > 3,
        },
    }

    result = {
        "agent": "p2-w18", "pod": "pod2_vrana", "round": 2,
        "task": "refutation_audit: explicit co-hom maps/inequalities and reproduction of W04/MS-QUAD gate-v7 failures",
        "cohomomorphisms_verified": all(c["hom_verified"] for c in cohoms),
        "cohom_relations": cohoms,
        "induced_p4_inequalities_and_violations": relation_checks,
        "W04_values": {k: {"phi": v["phi"], "c4": v["c4"], "c5": v["c5"]}
                       for k, v in w04.items()},
        "W04_vertex_transitive_closed_form_crosscheck": closed_checks,
        "MSQUAD_values_exact": {k: {"q_exact": v["q_exact"],
                                    "phi_exact": v["phi_exact"],
                                    "q_float": v["q_float"],
                                    "phi_float": v["phi_float"],
                                    "support": v["support"],
                                    "x_exact": v["x_exact"],
                                    "n_positive_stationary_supports": v["n_positive_stationary_supports"],
                                    "singular_supports": v["singular_supports"]}
                                for k, v in ms.items()},
        "W04_failed_inequalities": [r["cohom"] for r in w04_failures],
        "W04_failed_count": len(w04_failures),
        "MSQUAD_failed_inequalities": [r["cohom"] for r in ms_failures],
        "MSQUAD_failed_count": len(ms_failures),
        "expected_W04_failed": ["P3 <= Kbar2", "C4 <= Kbar2", "P6 <= Kbar3", "P6 <= C7"],
        "expected_MSQUAD_failed": ["P6 <= Kbar3"],
        "supplement": supplement,
        "runtime_seconds": None,
    }
    assert result["W04_failed_inequalities"] == result["expected_W04_failed"], result["W04_failed_inequalities"]
    assert result["MSQUAD_failed_inequalities"] == result["expected_MSQUAD_failed"], result["MSQUAD_failed_inequalities"]
    result["runtime_seconds"] = round(time.time() - t0, 3)
    with open(HERE / "output.json", "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)
        fh.write("\n")

    print(json.dumps({
        "wrote": str(HERE / "output.json"),
        "runtime_seconds": result["runtime_seconds"],
        "all_hom_maps_verified": result["cohomomorphisms_verified"],
        "W04_failed": result["W04_failed_inequalities"],
        "MSQUAD_failed": result["MSQUAD_failed_inequalities"],
        "W04_P3": w04["P3"]["phi"], "W04_C4": w04["C4"]["phi"],
        "W04_P6": w04["P6"]["phi"], "W04_C7": w04["C7"]["phi"],
        "W04_Cbar7": w04["Cbar7"]["phi"], "W04_C5": w04["C5"]["phi"],
        "W04_Kbar2": w04["Kbar2"]["phi"], "W04_Kbar3": w04["Kbar3"]["phi"],
        "MSQUAD_P6": ms["P6"]["phi_exact"], "MSQUAD_Kbar3": ms["Kbar3"]["phi_exact"],
        "MSQUAD_P3": ms["P3"]["phi_exact"], "MSQUAD_C4": ms["C4"]["phi_exact"],
        "MSQUAD_C7": ms["C7"]["phi_exact"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
