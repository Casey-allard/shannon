#!/usr/bin/env python3
"""Round 2, p2-w18: poset / Vrana-axiom stress test of PO-1 and PO-2.

PO-1 (P2-W04-CLOSEDWALK-FCC):
    N = I + A_G, c_j(v) = (N^j)_{vv}, w_v = c4(v)^3 * c5(v)^(-2.23),
    C(G) = D_w QSTAB(G)^o cap STAB(G)^o,
    phi_1(G) = 1 / max_{b in C(G)} min_v b_v.

PO-2 (P2-W22-MS-QUAD-47):
    q(G) = min_{x in Delta} x^T (I + (4/7) A_G) x,  phi_2(G) = 1/q(G).

Exact proof-level refutations found in this script:
  * Both objects violate Vrana P4 at the co-homomorphism induced by the
    ordinary homomorphism P6 -> K2 (2 maps):
        H = Pbar6, G = Kbar2,  bar(H) = P6 -> bar(G) = K2
        => P4 requires phi(Pbar6) <= phi(Kbar2).
  * phi_1(Kbar2) = phi_2(Kbar2) = 2.
  * PO-1: phi_1(Pbar6) > 2, proved by exact integer-root interval bounds on
    the weights and an explicit QSTAB separator x=(0,1,1,0,0,0).
  * PO-2: phi_2(Pbar6) >= 140/61 > 2, witnessed by the explicit rational
    x=(3/20,7/20,7/20,3/20,0,0) evaluated exactly.
Additional P4 violations inside the minimal poset {K2,P6,C5,C7,Cbar7,C9,Pet}
and the gate anchors are also listed with exact witnesses.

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
TILT = Fraction(4, 7)                 # PO-2 tilt
A4 = 3                                # exponent of c4 in w
A5 = Fraction(-223, 100)              # exponent -2.23 of c5 in w

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7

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


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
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


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.zeros((n + m, n + m), dtype=bool)
    M[:n, :n] = A
    M[n:, n:] = B
    return M


def base_graphs() -> dict[str, np.ndarray]:
    K2 = np.array([[False, True], [True, False]], dtype=bool)
    C7 = cycle(7)
    C9 = cycle(9)
    Pet = petersen()
    return {
        "K2": K2, "P6": path(6), "C5": cycle(5), "C7": C7,
        "Cbar7": complement(C7), "C9": C9, "Pet": Pet,
        "Kbar2": complement(K2), "Pbar6": complement(path(6)),
        "C9bar": complement(C9), "Petbar": complement(Pet),
    }


def extended_graphs() -> dict[str, np.ndarray]:
    g = base_graphs()
    P3 = path(3)
    C4 = cycle(4)
    g.update({
        "K1": empty(1), "K3": complete(3), "K4": complete(4),
        "Kbar3": empty(3), "Kbar4": empty(4),
        "P3": P3, "Pbar3": complement(P3),
        "C4": C4, "C4bar": complement(C4),
    })
    return g


# ---------------------------------------------------------------------------
# Exact invariants and homomorphism counts
# ---------------------------------------------------------------------------
def alpha_exact(A: np.ndarray) -> int:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = 0

    def rec(cand: int, size: int) -> None:
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            rec(cand & ~nbr[v] & ~b, size + 1)
            cand &= ~b
            c &= ~b
            if size + cand.bit_count() <= best:
                return

    rec((1 << n) - 1, 0)
    return best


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
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            u &= ~b
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def min_fill_order(n: int, edges: list[tuple[int, int]]) -> list[int]:
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    remaining = set(range(n))
    order: list[int] = []
    while remaining:
        best, best_score = None, None
        for v in remaining:
            nb = list(adj[v] & remaining)
            fill = 0
            for i in range(len(nb)):
                for j in range(i + 1, len(nb)):
                    if nb[j] not in adj[nb[i]]:
                        fill += 1
            score = (fill, len(nb))
            if best_score is None or score < best_score:
                best_score, best = score, v
        assert best is not None
        nb = list(adj[best] & remaining)
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                adj[nb[i]].add(nb[j])
                adj[nb[j]].add(nb[i])
        remaining.remove(best)
        order.append(best)
    return order


def hom_count_exact(A: np.ndarray, B: np.ndarray) -> int:
    n, m = A.shape[0], B.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    order = min_fill_order(n, edges)
    pos = {v: i for i, v in enumerate(order)}
    factors: list[tuple[tuple[int, ...], np.ndarray]] = []
    Bint = B.astype(np.int64)
    for (u, v) in edges:
        if pos[u] < pos[v]:
            factors.append(((u, v), Bint.copy()))
        else:
            factors.append(((v, u), Bint.T.copy()))
    for v in order:
        rel = [f for f in factors if v in f[0]]
        others = [f for f in factors if v not in f[0]]
        if not rel:
            factors = [(sc, tab * m) for sc, tab in others]
            if not factors:
                factors = [((), np.array(m, dtype=np.int64))]
            continue
        scope = sorted(set().union(*[set(sc) for sc, _ in rel]))
        uscope = [s for s in scope if s != v] + [v]
        shape = tuple(m for _ in uscope)
        prod = np.ones(shape, dtype=np.int64)
        for sc, tab in rel:
            shape_t = [m if s in sc else 1 for s in uscope]
            perm = [sc.index(s) for s in uscope if s in sc]
            prod *= np.transpose(tab, perm).reshape(shape_t)
        summed = prod.sum(axis=len(uscope) - 1, dtype=np.int64)
        others.append((tuple(uscope[:-1]), summed))
        factors = others
    if not factors:
        return int(m ** n)
    scope = sorted(set().union(*[set(sc) for sc, _ in factors]))
    shape = tuple(m for _ in scope)
    prod = np.ones(shape, dtype=np.int64)
    for sc, tab in factors:
        shape_t = [m if s in sc else 1 for s in scope]
        perm = [sc.index(s) for s in scope if s in sc]
        prod *= np.transpose(tab, perm).reshape(shape_t)
    return int(prod.sum(dtype=np.int64))


def is_homomorphism(A: np.ndarray, B: np.ndarray, mapping: list[int]) -> bool:
    if len(mapping) != A.shape[0]:
        return False
    for i in range(A.shape[0]):
        if not (0 <= mapping[i] < B.shape[0]):
            return False
        for j in range(A.shape[0]):
            if A[i, j] and not B[mapping[i], mapping[j]]:
                return False
    return True


# ---------------------------------------------------------------------------
# PO-1: weighted fractional-clique-cover corner
# ---------------------------------------------------------------------------
def closed_walk_counts_exact(A: np.ndarray) -> tuple[list[int], list[int]]:
    n = A.shape[0]
    N = A.astype(object) + np.eye(n, dtype=object)
    N2 = N @ N
    N4 = N2 @ N2
    N5 = N4 @ N
    return [int(N4[i, i]) for i in range(n)], [int(N5[i, i]) for i in range(n)]


def po1_weights_float(A: np.ndarray) -> np.ndarray:
    c4, c5 = closed_walk_counts_exact(A)
    return np.array([(c4[i] ** A4) * (float(c5[i]) ** (-2.23)) for i in range(A.shape[0])])


def po1_phi_lp(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact LP formulation of phi_1(G)=1/max_{b in C(G)} min_v b_v."""
    n = A.shape[0]
    w = po1_weights_float(A)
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
        raise RuntimeError(f"PO-1 LP failed: {res.message}")
    return float(1.0 / res.x[-1]), w


def po1_phi_vertex_transitive(Gname: str, A: np.ndarray,
                              chi_bar_f: Fraction) -> float:
    """For regular vertex-transitive G, phi=max(alpha, chi_bar_f/w_const)."""
    w = po1_weights_float(A)
    if not np.allclose(w, w[0], rtol=1e-9):
        raise ValueError("non-uniform weights on regular graph")
    return max(float(alpha_exact(A)), float(chi_bar_f) / float(w[0]))


# rigorous integer root floor: floor(n^(1/k))
def iroot_floor(n: int, k: int) -> int:
    lo, hi = 0, 1
    while hi ** k <= n:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid
    return lo


# ---------------------------------------------------------------------------
# PO-2: quadratic simplex minimum, exact support enumeration
# ---------------------------------------------------------------------------
def po2_float_min(A: np.ndarray) -> dict:
    """Enumerate supports by float linear solves to locate the global min."""
    n = A.shape[0]
    M = np.eye(n) + (4.0 / 7.0) * A.astype(float)
    best = {"q": 1.0, "support": [0], "x": [1.0]}
    # singleton supports have objective 1 (M_ii=1)
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        MS = M[np.ix_(idx, idx)]
        try:
            y = np.linalg.solve(MS, np.ones(len(idx)))
        except np.linalg.LinAlgError:
            continue
        sy = float(y.sum())
        if sy <= 1e-14:
            continue
        x = y / sy
        if float(np.min(x)) <= -1e-10:
            continue
        val = 1.0 / sy
        if val < best["q"] - 1e-12:
            best = {"q": float(val), "support": idx,
                    "x": [float(v) for v in x]}
    return best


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


def po2_exact_on_support(A: np.ndarray, support: list[int]) -> dict:
    """Exact rational stationary solution on a support: q=1/(1^T M_S^{-1}1)."""
    n = len(support)
    M = [[Fraction(1) if i == j else
          (TILT if A[support[i], support[j]] else Fraction(0))
          for j in range(n)] for i in range(n)]
    y = _solve_fraction(M, [Fraction(1)] * n)
    s = sum(y)
    if s <= 0:
        return {"valid": False, "reason": "nonpositive sum"}
    x = [v / s for v in y]
    if min(x) < 0:
        return {"valid": False, "reason": "negative coordinate"}
    q = Fraction(1, 1) / s
    # objective check
    xvec = np.array([float(v) for v in x])
    Ms = A[np.ix_(support, support)].astype(float)
    obj = float(xvec @ (np.eye(n) + (4.0 / 7.0) * Ms) @ xvec)
    return {"valid": True, "q": q, "x": [str(v) for v in x],
            "q_float": float(q), "objective_check": obj}


def po2_phi_exact(A: np.ndarray) -> dict:
    f = po2_float_min(A)
    if not f["support"]:
        return {"q_float": f["q"], "phi_float": 1.0 / f["q"], "exact": None}
    exact = po2_exact_on_support(A, f["support"])
    out = {"q_float": f["q"], "phi_float": 1.0 / f["q"],
           "support": f["support"], "x_float": f["x"]}
    if exact.get("valid"):
        out["q_exact"] = str(exact["q"])
        out["phi_exact"] = str(1 / exact["q"])
        out["q_float_from_exact"] = exact["q_float"]
        out["x_exact"] = exact["x"]
        out["objective_check"] = exact["objective_check"]
    else:
        out["exact"] = exact
    return out


# ---------------------------------------------------------------------------
# P3 / P4 checks
# ---------------------------------------------------------------------------
BAR = {
    "K2": "Kbar2", "Kbar2": "K2",
    "P6": "Pbar6", "Pbar6": "P6",
    "C5": "C5", "C7": "Cbar7", "Cbar7": "C7",
    "C9": "C9bar", "C9bar": "C9",
    "Pet": "Petbar", "Petbar": "Pet",
}


def p4_violations(values: dict[str, float], mat: dict[str, dict[str, int]]) -> list[dict]:
    out = []
    for A in mat:
        for B in mat[A]:
            if mat[A][B] <= 0:
                continue
            lhs, rhs = BAR[A], BAR[B]
            if lhs == rhs:
                continue
            if values[lhs] > values[rhs] + 1e-9:
                out.append({
                    "violated_inequality": f"phi({lhs}) <= phi({rhs})",
                    "lhs_value": values[lhs], "rhs_value": values[rhs],
                    "excess": values[lhs] - values[rhs],
                    "witness_hom": f"{A} -> {B}", "hom_count": mat[A][B],
                })
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    t0 = time.time()
    ext = extended_graphs()
    base = base_graphs()

    # ---- exact hom matrix on the 11-graph minimal poset + complements ----
    t_h = time.time()
    hom_mat: dict[str, dict[str, int]] = {}
    for a in base:
        hom_mat[a] = {b: hom_count_exact(base[a], base[b]) for b in base}
    hom_seconds = time.time() - t_h

    # explicit homomorphism witnesses (checked by is_homomorphism)
    witnesses = {}
    witness_maps = {
        "Kbar2->K1": (ext["Kbar2"], ext["K1"], [0, 0]),
        "P6->K2": (ext["P6"], ext["K2"], [0, 1, 0, 1, 0, 1]),
        "Pbar6->K3": (ext["Pbar6"], ext["K3"], [0, 0, 1, 1, 2, 2]),
        "Pbar3->K2": (ext["Pbar3"], ext["K2"], [0, 0, 1]),
        "C4bar->K2": (ext["C4bar"], ext["K2"], [0, 0, 1, 1]),
    }
    for name, (SA, SB, mp) in witness_maps.items():
        witnesses[name] = is_homomorphism(SA, SB, mp)

    # ---- PO-1 values ----
    po1_vals: dict[str, float] = {}
    for name, A in ext.items():
        if name in ("Kbar2", "Kbar3", "Kbar4", "K1", "K2", "K3", "K4"):
            continue
        # LP works for all small graphs; also compute the perfect anchors by LP
        v, _w = po1_phi_lp(A)
        po1_vals[name] = v
    for name, A in [("K1", ext["K1"]), ("K2", ext["K2"]),
                    ("K3", ext["K3"]), ("K4", ext["K4"]),
                    ("Kbar2", ext["Kbar2"]), ("Kbar3", ext["Kbar3"]),
                    ("Kbar4", ext["Kbar4"])]:
        po1_vals[name], _ = po1_phi_lp(A)
    # products (regular vertex-transitive; exact closed form via weight multiplicativity)
    chi_prod = {
        "C5_sq": Fraction(25, 4), "C7_sq": Fraction(49, 4),
        "C7_x_Cbar7": Fraction(49, 6),
    }
    for key, A in [("C5_sq", strong_product(cycle(5), cycle(5))),
                   ("C7_sq", strong_product(cycle(7), cycle(7))),
                   ("C7_x_Cbar7", strong_product(cycle(7), complement(cycle(7))))]:
        po1_vals[key] = po1_phi_vertex_transitive(key, A, chi_prod[key])

    # ---- PO-1 rigorous proof of phi_1(Pbar6) > 2 = phi_1(Kbar2) ----
    A_pb6 = base["Pbar6"]
    c4_pb6, c5_pb6 = closed_walk_counts_exact(A_pb6)
    # vertices 0..5 have c4=[84,51,58,58,51,84], c5=[364,213,246,246,213,364]
    assert c4_pb6 == [84, 51, 58, 58, 51, 84]
    assert c5_pb6 == [364, 213, 246, 246, 213, 364]
    # w_v = c4^3 * c5^(-2.23).  For b == 1/2, q_v=b_v/w_v=1/(2 w_v),
    # q1+q2 >= k1/(2*51^3)+k2/(2*58^3), k_i=floor((c5_i^223)^(1/100)).
    k1 = iroot_floor(213 ** 223, 100)
    k2 = iroot_floor(246 ** 223, 100)
    assert k1 ** 100 <= 213 ** 223 < (k1 + 1) ** 100
    assert k2 ** 100 <= 246 ** 223 < (k2 + 1) ** 100
    q_lb = Fraction(k1, 2 * 51 ** 3) + Fraction(k2, 2 * 58 ** 3)
    assert q_lb > 1, q_lb
    pb6_cliques = maximal_cliques(A_pb6)
    x_sep = [0, 1, 1, 0, 0, 0]
    x_in_qstab = all(sum(x_sep[v] for v in C) <= 1 for C in pb6_cliques)
    assert x_in_qstab
    po1_proof = {
        "statement": "phi_1(Pbar6) > 2 = phi_1(Kbar2), violating P4 for hom P6 -> K2",
        "c4_Pbar6": c4_pb6, "c5_Pbar6": c5_pb6,
        "forced_complement_vector": "If phi_1(Pbar6) <= 2 then some b in C(Pbar6) has min_v b_v >= 1/2; the STAB^o constraints b_i+b_{i+1} <= 1 on the five P6 edges force b = (1/2,...,1/2).",
        "separator_x": x_sep,
        "separator_x_in_QSTAB": x_in_qstab,
        "maximal_cliques_Pbar6": pb6_cliques,
        "k1_floor_root": k1, "k2_floor_root": k2,
        "lower_bound_q1_plus_q2": str(q_lb),
        "lower_bound_float": float(q_lb),
        "lower_bound_gt_1": bool(q_lb > 1),
        "conclusion": "b=(1/2,...) not in D_w QSTAB(Pbar6)^o since x_sep in QSTAB gives sum_v x_v q_v > 1; contradiction. Hence phi_1(Pbar6) > 2.",
        "phi_1_Pbar6_lp": po1_vals["Pbar6"],
        "phi_1_Kbar2_exact": po1_vals["Kbar2"],
        "witness_hom": "P6 -> K2", "witness_hom_count": hom_mat["P6"]["K2"],
        "witness_hom_map": [0, 1, 0, 1, 0, 1],
    }

    # ---- PO-2 values ----
    po2_vals: dict[str, float] = {}
    po2_exact: dict[str, dict] = {}
    for name, A in ext.items():
        res = po2_phi_exact(A)
        po2_vals[name] = res["phi_float"]
        po2_exact[name] = res
    # gate strong products: exact rational values from the frozen Round-1 candidate
    prod_po2 = {
        "C5_sq": Fraction(56, 11), "C7_sq": Fraction(7182, 671),
        "C7_x_Cbar7": Fraction(4956, 671),
    }
    for k, v in prod_po2.items():
        po2_vals[k] = float(v)

    # ---- PO-2 rigorous proof of phi_2(Pbar6) >= 140/61 > 2 = phi_2(Kbar2) ----
    x_po2 = [Fraction(3, 20), Fraction(7, 20), Fraction(7, 20),
             Fraction(3, 20), Fraction(0), Fraction(0)]
    assert sum(x_po2) == 1
    A_pb6_f = A_pb6.astype(object)
    quad = sum(x_po2[i] * x_po2[i] for i in range(6))
    for i in range(6):
        for j in range(6):
            if A_pb6[i, j]:
                quad += TILT * x_po2[i] * x_po2[j]
    # A is symmetric, loop over all ordered pairs counts each edge twice, so
    # x^T(I+tA)x = sum x_i^2 + t * sum_{i,j} A_ij x_i x_j.
    assert quad == Fraction(61, 140), quad
    assert quad < Fraction(1, 2)
    po2_proof = {
        "statement": "phi_2(Pbar6) >= 140/61 > 2 = phi_2(Kbar2), violating P4 for hom P6 -> K2",
        "witness_x_Pbar6": [str(v) for v in x_po2],
        "witness_x_support": [0, 1, 2, 3],
        "x^T M_t x exact": str(quad),
        "phi_2_Pbar6_lower_bound": str(1 / quad),
        "phi_2_Pbar6_lower_bound_float": float(1 / quad),
        "phi_2_Kbar2_exact": "2",
        "Kbar2_proof": "q(Kbar2)=min_{x in Delta_2} (x0^2+x1^2) = 1/2 at x=(1/2,1/2), so phi=2.",
        "witness_hom": "P6 -> K2", "witness_hom_count": hom_mat["P6"]["K2"],
        "witness_hom_map": [0, 1, 0, 1, 0, 1],
        "exact_table_q_Pbar6": po2_exact["Pbar6"].get("q_exact"),
    }
    # even smaller refutation for PO-2: K2 -> K1 co-hom from Kbar2 -> K1
    po2_proof_K2 = {
        "statement": "phi_2(K2)=14/11 > 1 = phi_2(K1), violating P4 for hom Kbar2 -> K1",
        "q_K2": po2_exact["K2"].get("q_exact"),
        "phi_K2": po2_exact["K2"].get("phi_exact"),
        "phi_K1": po2_exact["K1"].get("phi_exact"),
        "witness_hom": "Kbar2 -> K1", "witness_hom_map": [0, 0],
    }

    # ---- P4 violation lists on the 11-graph minimal poset ----
    p4_po1 = p4_violations({k: po1_vals[k] for k in base}, hom_mat)
    p4_po2 = p4_violations({k: po2_vals[k] for k in base}, hom_mat)

    # ---- additional exact P4 violations involving gate anchors ----
    extra = []
    # K2 <= K1 (hom Kbar2 -> K1)
    extra.append({
        "inequality": "phi(K2) <= phi(K1)", "witness_hom": "Kbar2 -> K1",
        "PO1": {"lhs": po1_vals["K2"], "rhs": po1_vals["K1"],
                "violated": po1_vals["K2"] > po1_vals["K1"] + 1e-12},
        "PO2": {"lhs": po2_vals["K2"], "rhs": po2_vals["K1"],
                "violated": po2_vals["K2"] > po2_vals["K1"] + 1e-12},
    })
    # P3 <= Kbar2 (hom Pbar3 -> K2)
    extra.append({
        "inequality": "phi(P3) <= phi(Kbar2)", "witness_hom": "Pbar3 -> K2",
        "PO1": {"lhs": po1_vals["P3"], "rhs": po1_vals["Kbar2"],
                "violated": po1_vals["P3"] > po1_vals["Kbar2"] + 1e-12},
        "PO2": {"lhs": po2_vals["P3"], "rhs": po2_vals["Kbar2"],
                "violated": po2_vals["P3"] > po2_vals["Kbar2"] + 1e-12},
    })
    # C4 <= Kbar2 (hom C4bar -> K2)
    extra.append({
        "inequality": "phi(C4) <= phi(Kbar2)", "witness_hom": "C4bar -> K2",
        "PO1": {"lhs": po1_vals["C4"], "rhs": po1_vals["Kbar2"],
                "violated": po1_vals["C4"] > po1_vals["Kbar2"] + 1e-12},
        "PO2": {"lhs": po2_vals["C4"], "rhs": po2_vals["Kbar2"],
                "violated": po2_vals["C4"] > po2_vals["Kbar2"] + 1e-12},
    })
    # P6 <= Kbar3 (hom Pbar6 -> K3)
    extra.append({
        "inequality": "phi(P6) <= phi(Kbar3)", "witness_hom": "Pbar6 -> K3",
        "PO1": {"lhs": po1_vals["P6"], "rhs": po1_vals["Kbar3"],
                "violated": po1_vals["P6"] > po1_vals["Kbar3"] + 1e-12},
        "PO2": {"lhs": po2_vals["P6"], "rhs": po2_vals["Kbar3"],
                "violated": po2_vals["P6"] > po2_vals["Kbar3"] + 1e-12},
    })

    # ---- validity checks (alpha lower bound) ----
    alpha_base = {k: alpha_exact(base[k]) for k in base}
    alpha_gate_products = {"C5_sq": 5, "C7_sq": 10, "C7_x_Cbar7": 7}
    validity = {"PO1": [], "PO2": [], "all_ok": {"PO1": True, "PO2": True}}
    for name, al in alpha_base.items():
        for which, vals in [("PO1", po1_vals), ("PO2", po2_vals)]:
            ok = vals[name] >= al - 1e-9
            validity[which].append({"graph": name, "phi": vals[name],
                                    "alpha": al, "ok": ok})
            validity["all_ok"][which] = validity["all_ok"][which] and ok
    for name in ["K1", "K3", "K4", "Kbar3", "Kbar4", "P3", "Pbar3", "C4", "C4bar"]:
        al = alpha_exact(ext[name])
        for which, vals in [("PO1", po1_vals), ("PO2", po2_vals)]:
            ok = vals[name] >= al - 1e-9
            validity[which].append({"graph": name, "phi": vals[name],
                                    "alpha": al, "ok": ok})
            validity["all_ok"][which] = validity["all_ok"][which] and ok
    for name, al in alpha_gate_products.items():
        for which, vals in [("PO1", po1_vals), ("PO2", po2_vals)]:
            ok = vals[name] >= al - 1e-9
            validity[which].append({"graph": name, "phi": vals[name],
                                    "alpha": al, "ok": ok})
            validity["all_ok"][which] = validity["all_ok"][which] and ok

    # ---- strong-product submultiplicativity on the three gate products ----
    submult = {"PO1": {}, "PO2": {}}
    for key, G1, G2 in [("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
                        ("C7_x_Cbar7", "C7", "Cbar7")]:
        lhs1, rhs1 = po1_vals[key], po1_vals[G1] * po1_vals[G2]
        submult["PO1"][key] = {"lhs_phi_product": lhs1, "rhs_product": rhs1,
                               "excess": lhs1 - rhs1,
                               "ok": lhs1 <= rhs1 + 1e-9}
        if key in prod_po2:
            l = prod_po2[key]
            r = (Fraction(7, 3) if G1 == "C5" else Fraction(201, 61)) * (
                Fraction(7, 3) if G2 == "C5" else (
                    Fraction(201, 61) if G2 == "C7" else Fraction(140, 61)))
            submult["PO2"][key] = {"lhs_exact": str(l), "rhs_exact": str(r),
                                   "excess_exact": str(l - r),
                                   "ok": l <= r}
    submult["PO1"]["all_ok"] = all(v["ok"] for v in submult["PO1"].values())
    submult["PO2"]["all_ok"] = all(v["ok"] for v in submult["PO2"].values())

    # ---- P3 additivity tests on disjoint unions ----
    p3 = {"PO1": {"items": []}, "PO2": {"items": []}}
    K1 = ext["K1"]
    unions = [
        ("Kbar2=K1⊔K1", disjoint_union(K1, K1), "K1", "K1", ext["K1"], ext["K1"]),
        ("C5⊔K1", disjoint_union(ext["C5"], K1), "C5", "K1", ext["C5"], K1),
        ("C7⊔K1", disjoint_union(ext["C7"], K1), "C7", "K1", ext["C7"], K1),
        ("C5⊔C5", disjoint_union(ext["C5"], ext["C5"]), "C5", "C5", ext["C5"], ext["C5"]),
        ("C5⊔C7", disjoint_union(ext["C5"], ext["C7"]), "C5", "C7", ext["C5"], ext["C7"]),
    ]
    for label, U, na, nb, Aa, Ab in unions:
        v1, _ = po1_phi_lp(U)
        rhs1 = po1_vals[na] + po1_vals[nb]
        p3["PO1"]["items"].append({"union": label, "phi_union": v1, "sum_components": rhs1,
                          "diff": v1 - rhs1, "ok": abs(v1 - rhs1) < 1e-8})
        r2 = po2_phi_exact(U)
        v2 = r2["phi_float"]
        rhs2 = po2_vals[na] + po2_vals[nb]
        p3["PO2"]["items"].append({"union": label, "phi_union": v2,
                          "sum_components": rhs2, "diff": v2 - rhs2,
                          "ok": abs(v2 - rhs2) < 1e-8,
                          "union_q_exact": r2.get("q_exact"),
                          "union_phi_exact": r2.get("phi_exact")})
    p3["PO2"]["proof"] = (
        "For disjoint union, x=(p y,(1-p) z) gives x^T M x = p^2 y^T M_G y + "
        "(1-p)^2 z^T M_H z; minimising over y,z gives min_p [p^2 qG+(1-p)^2 qH] "
        "= qG qH/(qG+qH) at p=qH/(qG+qH). Hence 1/q(G⊔H)=1/qG+1/qH exactly.")
    p3["PO1"]["note"] = ("P3 additivity held to LP precision on all five tested "
                         "disjoint unions; no P3 violation found.")

    # ---- secondary observation: exceedance of chi_bar_f upper bounds ----
    chi_upper = {"C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0, "C9": 4.5,
                 "Pet": 5.0, "C9bar": 2.25, "Petbar": 2.5}
    above_cfc = {}
    for name, up in chi_upper.items():
        above_cfc[name] = {
            "PO1": {"phi": po1_vals[name], "chi_bar_f": up,
                    "above": po1_vals[name] > up + 1e-9},
            "PO2": {"phi": po2_vals[name], "chi_bar_f": up,
                    "above": po2_vals[name] > up + 1e-9},
        }

    result = {
        "agent": "p2-w18", "pod": "pod2_vrana",
        "round": 2, "subteam": "poset_stress",
        "task": "Vrana P1-P4 / validity / submultiplicativity / P3 stress test of PO-1 and PO-2",
        "verdict": {
            "PO1": "refuted by P4 / co-homomorphism monotonicity",
            "PO2": "refuted by P4 / co-homomorphism monotonicity",
            "proof_level": True,
            "primary_witness": "hom P6 -> K2 implies phi(Pbar6) <= phi(Kbar2)=2; PO-1 has phi_1(Pbar6)>2 (rigorous integer-root + QSTAB separator), PO-2 has phi_2(Pbar6)>=140/61>2 (explicit rational x).",
        },
        "constants": {"tilt": str(TILT), "A4": A4, "A5": str(A5),
                      "sqrt5": SQRT5, "vartheta_C7": VARTHETA_C7,
                      "vartheta_Cbar7": VARTHETA_C7_COMP},
        "explicit_hom_witness_checks": witnesses,
        "hom_matrix_base11": hom_mat,
        "hom_matrix_seconds": round(hom_seconds, 3),
        "PO1": {
            "definition": "c_j(v)=((I+A)^j)_vv; w_v=c4^3*c5^(-2.23); C(G)=D_w QSTAB(G)^o cap STAB(G)^o; phi=1/max_{b in C} min_v b_v",
            "values": po1_vals,
            "proof_Pbar6_gt_Kbar2": po1_proof,
            "p4_violations_base11": p4_po1,
            "additional_p4_checks": extra,
            "validity_checks": validity["PO1"],
            "validity_all_ok": validity["all_ok"]["PO1"],
            "submultiplicativity_gate_products": submult["PO1"],
            "p3_additivity": p3["PO1"],
            "note": "values from exact LP formulation (HiGHS); proof for Pbar6>Kbar2 is independent of LP numerics.",
        },
        "PO2": {
            "definition": "phi(G)=1/q(G), q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x",
            "values": po2_vals,
            "exact_values": {k: {kk: vv for kk, vv in v.items() if kk in
                                 ("q_exact", "phi_exact", "q_float", "phi_float", "support", "x_exact")}
                             for k, v in po2_exact.items()},
            "proof_Pbar6_gt_Kbar2": po2_proof,
            "proof_K2_gt_K1": po2_proof_K2,
            "p4_violations_base11": p4_po2,
            "additional_p4_checks": extra,
            "validity_checks": validity["PO2"],
            "validity_all_ok": validity["all_ok"]["PO2"],
            "submultiplicativity_gate_products": submult["PO2"],
            "p3_additivity": p3["PO2"],
            "note": "Kbar2/K1/Pbar6 proof witnesses are exact rational; table values are exact rational stationary values from full support enumeration (float support selection + exact Fraction verification).",
        },
        "above_fractional_clique_cover_upper_bounds": above_cfc,
        "runtime_seconds": None,
    }
    result["runtime_seconds"] = round(time.time() - t0, 3)
    with open(HERE / "output.json", "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)
        fh.write("\n")

    print(json.dumps({
        "wrote": str(HERE / "output.json"),
        "runtime_seconds": result["runtime_seconds"],
        "hom_matrix_seconds": result["hom_matrix_seconds"],
        "hom_witness_checks": witnesses,
        "PO1_Pbar6_gt_2_proof": bool(q_lb > 1),
        "PO1_p4_violations_base11": len(p4_po1),
        "PO2_p4_violations_base11": len(p4_po2),
        "PO1_phi_Pbar6": po1_vals["Pbar6"], "PO2_phi_Pbar6": po2_vals["Pbar6"],
        "PO1_P6": po1_vals["P6"], "PO1_C7": po1_vals["C7"],
        "PO2_P6": po2_vals["P6"], "PO2_C7": po2_vals["C7"],
        "PO1_submult_all_ok": submult["PO1"]["all_ok"],
        "PO2_submult_all_ok": submult["PO2"]["all_ok"],
        "PO1_validity_all_ok": validity["all_ok"]["PO1"],
        "PO2_validity_all_ok": validity["all_ok"]["PO2"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
