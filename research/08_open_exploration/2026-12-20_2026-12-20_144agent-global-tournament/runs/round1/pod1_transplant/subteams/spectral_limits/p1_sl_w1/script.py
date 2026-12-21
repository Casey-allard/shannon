#!/usr/bin/env python3
"""p1_sl_w1: Vrana asymptotic spectrum Delta(G, <=) geometry on
{K_2, P_6, C_5, C_7, Cbar_7, C_9, Pet} (+ Pbar_6 anchor), exact P_6 -> u_7
tangent cones / boundary faces / directional derivatives, formal flat-vs-contracting
dichotomy linked to the +0.145207/+0.077186 curvature split, and tests of concrete
non-Hilbert interpolation curves.

Environment: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, minimize

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "output.json"

# Certified ground-truth constants (from RESULTS.md / scripts/calibration_suite.py)
SQRT5 = math.sqrt(5.0)
COS_PI_7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
VARTHETA_C7_COMP = 1.0 + 1.0 / COS_PI_7  # = 7.0 / VARTHETA_C7
THETA_C7_LOWER_LEAN = 3.258840066218353
THETA_C7_LOWER_D700 = 3.2588407547461085
THETA_C7_COMPL_LOWER_LEAN = 2.036699207167477
COS_PI_9 = math.cos(math.pi / 9.0)
VARTHETA_C9 = 9.0 * COS_PI_9 / (1.0 + COS_PI_9)
LOG2_3 = math.log2(3.0)
LOG2_7_6 = math.log2(7.0 / 6.0)


def binary_entropy(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def shannon_entropy(p: Sequence[float]) -> float:
    return -sum(x * math.log2(x) for x in p if x > 0.0)


def p_lambda(lam: float) -> np.ndarray:
    """Distribution (1 - lam) * u_{0..5} + lam * delta_6 on 7 vertices."""
    w = (1.0 - lam) / 6.0
    return np.array([w, w, w, w, w, w, lam], dtype=float)


# ---------------------------------------------------------------------------
# Graph constructors
# ---------------------------------------------------------------------------

def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def complement_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)


def petersen_adj() -> np.ndarray:
    """Petersen graph KG(5,2): 10 vertices = 2-subsets of {0..4}, adjacent iff disjoint."""
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    # Verify SRG(10,3,0,1)
    assert np.all(A.sum(axis=1) == 3)
    A2 = A @ A
    assert np.all(np.diag(A2) == 3)
    assert np.all(A2[A == 1] == 0)
    non_adj = (A == 0) & (~np.eye(n, dtype=bool))
    assert np.all(A2[non_adj] == 1)
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=int)
    IB = np.eye(B.shape[0], dtype=int)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=int)
    return (P > 0).astype(int)


def all_cliques(A: np.ndarray) -> List[Tuple[int, ...]]:
    """All non-empty cliques of A (for small graphs n <= 10)."""
    n = A.shape[0]
    cliques: List[Tuple[int, ...]] = []

    def bt(curr: List[int], candidates: List[int]) -> None:
        if curr:
            cliques.append(tuple(curr))
        for idx, v in enumerate(candidates):
            nxt = [u for u in candidates[idx + 1 :] if A[v, u] == 1]
            bt(curr + [v], nxt)

    bt([], list(range(n)))
    return cliques


def maximal_cliques(A: np.ndarray) -> List[Tuple[int, ...]]:
    """Bron-Kerbosch maximal cliques."""
    n = A.shape[0]
    adj = [set(int(j) for j in np.where(A[i] == 1)[0]) for i in range(n)]
    out: List[Tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        pivot = max(P | X, key=lambda u: len(P & adj[u]))
        for v in list(P - adj[pivot]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return out


def alpha_exact(A: np.ndarray) -> int:
    mc = maximal_cliques(complement_adj(A))
    return max((len(c) for c in mc), default=0)


def chromatic_number_exact(A: np.ndarray) -> int:
    """Exact chromatic number via backtracking (n <= 10)."""
    n = A.shape[0]
    if A.sum() == 0:
        return 1
    adj = [np.where(A[i] == 1)[0] for i in range(n)]
    order = sorted(range(n), key=lambda i: -len(adj[i]))

    for k in range(2, n + 1):
        color = [-1] * n

        def bt(pos: int, max_used: int) -> bool:
            if pos == n:
                return True
            v = order[pos]
            used = {color[u] for u in adj[v] if color[u] != -1}
            upper = min(k, max_used + 2)
            for c in range(upper):
                if c not in used:
                    color[v] = c
                    if bt(pos + 1, max(max_used, c)):
                        return True
                    color[v] = -1
            return False

        if bt(0, -1):
            return k
    return n


def frac_clique_cover(A: np.ndarray) -> Tuple[float, np.ndarray, List[Tuple[int, ...]]]:
    """Exact fractional clique cover chi_bar_f(G) via HiGHS LP over maximal cliques."""
    n = A.shape[0]
    mcs = maximal_cliques(A)
    m = len(mcs)
    c = np.ones(m, dtype=float)
    A_ub = np.zeros((n, m), dtype=float)
    for j, cl in enumerate(mcs):
        for v in cl:
            A_ub[v, j] = -1.0
    b_ub = -np.ones(n, dtype=float)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert res.success, f"LP failed: {res.message}"
    return float(res.fun), res.x, mcs


def lovasz_vartheta(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
    return float(prob.value)


def has_homomorphism(G: np.ndarray, H: np.ndarray) -> Optional[List[int]]:
    """Exact search for a graph homomorphism phi: G -> H.
    Returns witness mapping list of length |V(G)|, or None if none exists.
    """
    n = G.shape[0]
    m = H.shape[0]
    adj_G = [np.where(G[i] == 1)[0].tolist() for i in range(n)]
    adj_H_sets = [set(np.where(H[j] == 1)[0].tolist()) for j in range(m)]
    deg_H = [len(s) for s in adj_H_sets]

    # Order vertices by decreasing degree, then most neighbors already placed
    placed: List[int] = []
    remaining = set(range(n))
    while remaining:
        v = max(
            remaining,
            key=lambda u: (
                sum(1 for w in adj_G[u] if w in placed),
                len(adj_G[u]),
            ),
        )
        placed.append(v)
        remaining.remove(v)
    order = placed
    pos_of = {v: idx for idx, v in enumerate(order)}
    prev_nbrs = [[w for w in adj_G[v] if pos_of[w] < pos_of[v]] for v in range(n)]

    # Fast prune: if G has an edge and H has none, no hom
    if G.sum() > 0 and H.sum() == 0:
        return None
    # If G is edgeless and H is non-empty, map all to 0
    if G.sum() == 0:
        return [0] * n

    phi = [-1] * n
    # Domain constraints for forward checking
    nonzero_H = [j for j in range(m) if deg_H[j] > 0]

    def bt(idx: int) -> bool:
        if idx == n:
            return True
        v = order[idx]
        pns = prev_nbrs[v]
        if not pns:
            cands = nonzero_H if adj_G[v] else list(range(m))
        else:
            cands_set = set(adj_H_sets[phi[pns[0]]])
            for w in pns[1:]:
                cands_set &= adj_H_sets[phi[w]]
                if not cands_set:
                    return False
            cands = sorted(cands_set)
        for u in cands:
            phi[v] = u
            if bt(idx + 1):
                return True
            phi[v] = -1
        return False

    if bt(0):
        # Independently verify every edge of G is mapped to an edge of H
        for i in range(n):
            for j in range(i + 1, n):
                if G[i, j] == 1:
                    assert H[phi[i], phi[j]] == 1, "Invalid homomorphism witness!"
        return phi
    return None


def haemers_a21_2_lb(A: np.ndarray) -> Tuple[float, Tuple[int, int], int, int]:
    """Cycle 21 Theorem A21.2 universal field-independent H_f^F lower bound:
    H_f^F(G) >= 1 + max_{u != v} (alpha(Nbar(u) cap Nbar(v)) + alpha(Nbar(u) cup Nbar(v))) / 2.
    """
    n = A.shape[0]
    best = 0.0
    best_pair = (0, 1)
    best_ac = 0
    best_au = 0
    for u in range(n):
        nu = {w for w in range(n) if w != u and A[u, w] == 0}
        for v in range(u + 1, n):
            nv = {w for w in range(n) if w != v and A[v, w] == 0}
            s_cap = sorted(nu & nv)
            s_cup = sorted(nu | nv)
            a_cap = alpha_exact(A[np.ix_(s_cap, s_cap)]) if s_cap else 0
            a_cup = alpha_exact(A[np.ix_(s_cup, s_cup)]) if s_cup else 0
            val = 1.0 + 0.5 * (a_cap + a_cup)
            if val > best:
                best = val
                best_pair = (u, v)
                best_ac = a_cap
                best_au = a_cup
    return best, best_pair, best_ac, best_au


def haemers_rank_f2_exact(A: np.ndarray, max_rank: int) -> Optional[int]:
    """Small exact search for minrk_{F_2}(G) only on trivial cases; for G in our poset,
    check explicit known matrices (e.g., I + A, I - A over R, and clique-cover rank).
    """
    return None


# ---------------------------------------------------------------------------
# Section 1: Poset analysis
# ---------------------------------------------------------------------------

def build_poset_section() -> Dict:
    graphs: Dict[str, np.ndarray] = {
        "K_2": cycle_adj(2) if False else np.array([[0, 1], [1, 0]], dtype=int),
        "P_6": path_adj(6),
        "C_5": cycle_adj(5),
        "C_7": cycle_adj(7),
        "Cbar_7": complement_adj(cycle_adj(7)),
        "C_9": cycle_adj(9),
        "Pet": petersen_adj(),
    }
    anchors: Dict[str, np.ndarray] = {
        "Pbar_6": complement_adj(path_adj(6)),
    }
    names = list(graphs.keys())

    # Exact invariants
    invariants: Dict[str, Dict] = {}
    for nm, A in {**graphs, **anchors}.items():
        n = int(A.shape[0])
        m = int(A.sum() // 2)
        alp = alpha_exact(A)
        omg = alpha_exact(complement_adj(A))
        chi_bar = chromatic_number_exact(complement_adj(A))
        chi_bar_f, _, _ = frac_clique_cover(A)
        vth = lovasz_vartheta(A)
        hf_lb, hf_pair, a_cap, a_cup = haemers_a21_2_lb(A)
        # Note: real matrix rank of (I - A) for Pet (eigenvalues 3, 1^5, (-2)^4) is 5
        inv = {
            "n": n,
            "m": m,
            "alpha": alp,
            "omega": omg,
            "chi_bar": chi_bar,
            "chi_bar_f": round(chi_bar_f, 12),
            "vartheta": round(vth, 12),
            "H_f_A21_2_lb": round(hf_lb, 12),
            "H_f_A21_2_witness": {"pair": list(hf_pair), "alpha_cap": a_cap, "alpha_cup": a_cup},
        }
        # Exact known spectral/capacity facts
        if nm == "Pet":
            # Verify real minrank upper bound from eigenvalues of Pet: I - A has rank 5
            rk_im_a = int(np.linalg.matrix_rank(np.eye(10) - A.astype(float)))
            inv["rk_R_I_minus_A"] = rk_im_a
            inv["Theta_exact"] = 4.0
            inv["note"] = "SRG(10,3,0,1); Theta = alpha = vartheta = 4 < 5 = chi_bar_f"
        elif nm == "C_7":
            inv["vartheta_exact"] = VARTHETA_C7
            inv["Theta_certified_interval"] = [THETA_C7_LOWER_LEAN, VARTHETA_C7]
            inv["Theta_d700_checkpoint"] = THETA_C7_LOWER_D700
            inv["H_f_exact_all_fields"] = 3.5
        elif nm == "Cbar_7":
            inv["vartheta_exact"] = VARTHETA_C7_COMP
            inv["Theta_certified_interval"] = [THETA_C7_COMPL_LOWER_LEAN, VARTHETA_C7_COMP]
            inv["H_f_lower_bound_all_fields"] = 7.0 / 3.0  # via H_f(Cbar_7) <= chi_bar_f = 7/3; exact A21.2 gives 2.0
            inv["H_f_note"] = "chi_bar_f = 7/3 upper bound; Thm A21.2 gives 2.0; map Bucket 16 cites >= 7/3"
        elif nm == "C_5":
            inv["Theta_exact"] = SQRT5
            inv["H_f_exact_all_fields"] = 2.5
        elif nm == "C_9":
            inv["vartheta_exact"] = VARTHETA_C9
            inv["H_f_exact_all_fields"] = 4.5
        elif nm in ("K_2", "P_6", "Pbar_6"):
            inv["Theta_exact"] = float(alp)
            inv["H_f_exact_all_fields"] = float(alp)
            inv["perfect"] = True
        invariants[nm] = inv

    # Co-homomorphism order G <= H <=> exists hom Gbar -> Hbar
    # Store witnesses for true edges
    complements = {nm: complement_adj(A) for nm, A in graphs.items()}
    leq: Dict[str, Dict[str, bool]] = {g: {} for g in names}
    witnesses: Dict[str, List[int]] = {}
    for g in names:
        for h in names:
            if g == h:
                leq[g][h] = True
                continue
            w = has_homomorphism(complements[g], complements[h])
            ok = w is not None
            leq[g][h] = ok
            if ok:
                witnesses[f"{g}<={h}"] = w  # type: ignore[assignment]
                # Cross-check monotonicity of vartheta, chi_bar_f, alpha
                assert invariants[g]["alpha"] <= invariants[h]["alpha"], f"alpha fail {g}<={h}"
                assert invariants[g]["vartheta"] <= invariants[h]["vartheta"] + 1e-8, f"vth fail {g}<={h}"
                assert invariants[g]["chi_bar_f"] <= invariants[h]["chi_bar_f"] + 1e-8, f"cbf fail {g}<={h}"

    # Check equivalence classes (G <= H and H <= G)
    equiv_pairs = [(g, h) for i, g in enumerate(names) for h in names[i + 1 :] if leq[g][h] and leq[h][g]]

    # Transitive reduction (Hasse cover relations) on quotient (all 7 distinct if equiv_pairs == [])
    covers: List[Tuple[str, str]] = []
    for g in names:
        for h in names:
            if g == h or not leq[g][h] or leq[h][g]:
                continue
            has_mid = any(
                m not in (g, h) and leq[g][m] and leq[m][h] and not (leq[m][g] or leq[h][m])
                for m in names
            )
            if not has_mid:
                covers.append((g, h))

    # Also check Pbar_6 vs all elements
    pbar6_pos = {}
    pbar6_c = path_adj(6)  # complement of Pbar_6 is P_6
    for h in names:
        pbar6_pos[f"Pbar_6<={h}"] = has_homomorphism(pbar6_c, complements[h]) is not None
        pbar6_pos[f"{h}<=Pbar_6"] = has_homomorphism(complements[h], pbar6_c) is not None

    # Compute exact fractional Haemers / submodular lower bound on Pet via C_5 subgraphs
    pet = graphs["Pet"]
    c5_subgraphs = []
    for combo in itertools.combinations(range(10), 5):
        sub = pet[np.ix_(combo, combo)]
        if sub.sum() == 10 and np.all(sub.sum(axis=1) == 2):
            c5_subgraphs.append(combo)
    v_in_c5 = [sum(1 for c in c5_subgraphs if v in c) for v in range(10)]
    invariants["Pet"]["induced_C5_count"] = len(c5_subgraphs)
    invariants["Pet"]["vertex_in_C5_count"] = v_in_c5

    return {
        "poset_elements": names,
        "anchor_extra": ["Pbar_6"],
        "co_order_definition": "G <= H iff there exists a graph homomorphism phi: Gbar -> Hbar",
        "invariants": invariants,
        "leq_matrix": leq,
        "homomorphism_witnesses": witnesses,
        "equivalent_pairs": equiv_pairs,
        "hasse_covers": covers,
        "pbar6_relations": pbar6_pos,
    }


# ---------------------------------------------------------------------------
# Section 2: Convex-corner entropies along P_lambda (P_6 -> u_7)
# ---------------------------------------------------------------------------

def th_corner_entropy(A: np.ndarray, P: np.ndarray) -> Tuple[float, np.ndarray]:
    """Compute H_{TH(Gbar)}(P) = min_{a in TH(Gbar)} sum_v P_v log2(1/a_v) via CLARABEL.
    For Lovasz vartheta refinement F_vartheta(G, P) = H_{TH(Gbar)}(P),
    TH(Gbar) = {a >= 0 : exists X >> 0, X_{00}=1, X_{0i}=X_{ii}=a_i, X_{ij}=0 for ij in E(Gbar)}.
    Equivalently X_{ij}=0 on NON-edges of G (edges of Gbar), so cliques of G lie in TH(Gbar).
    """
    n = A.shape[0]
    supp = np.where(P > 0)[0]
    if len(supp) == 1:
        a_out = np.zeros(n, dtype=float)
        a_out[supp[0]] = 1.0
        return 0.0, a_out
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    a = cp.Variable(n, nonneg=True)
    cons = [X >> 0, X[0, 0] == 1.0]
    for i in range(n):
        cons.append(X[0, i + 1] == a[i])
        cons.append(X[i + 1, i + 1] == a[i])
    non_edges = np.argwhere(np.triu(complement_adj(A), k=1) == 1)
    for i, j in non_edges:
        cons.append(X[i + 1, j + 1] == 0.0)
    # Only include positive P_i in log term
    obj = cp.sum(cp.multiply(-P[supp], cp.log(a[supp]))) / math.log(2.0)
    prob = cp.Problem(cp.Minimize(obj), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, prob.status
    return float(prob.value), np.asarray(a.value, dtype=float)


def vp_corner_entropy(A: np.ndarray, P: np.ndarray) -> Tuple[float, np.ndarray]:
    """Compute F_{chi_bar_f}(G, P) = H_{VP(Gbar)}(P) = min_{a in conv(cliques(G))} sum P_v log2(1/a_v).
    VP(Gbar) is the convex hull of incidence vectors of cliques of G (down-closed).
    """
    n = A.shape[0]
    mcs = maximal_cliques(A)
    m = len(mcs)
    B = np.zeros((n, m), dtype=float)
    for j, cl in enumerate(mcs):
        for v in cl:
            B[v, j] = 1.0
    supp = np.where(P > 0)[0]
    if len(supp) == 1:
        a_out = np.zeros(n, dtype=float)
        a_out[supp[0]] = 1.0
        return 0.0, a_out
    w = cp.Variable(m, nonneg=True)
    a = cp.Variable(n, nonneg=True)
    cons = [cp.sum(w) <= 1.0, a <= B @ w]
    obj = cp.sum(cp.multiply(-P[supp], cp.log(a[supp]))) / math.log(2.0)
    prob = cp.Problem(cp.Minimize(obj), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, prob.status
    return float(prob.value), np.asarray(a.value, dtype=float)


_TH_CACHE: Dict[Tuple[bool, float], Tuple[float, np.ndarray]] = {}


def th_corner_entropy_sym7(is_complement: bool, lam: float) -> Tuple[float, np.ndarray]:
    """Exact TH(Gbar) entropy SDP on C_7 / Cbar_7 at P_lambda via CLARABEL.
    Verifies Z_2 reflection symmetry (0<->5, 1<->4, 2<->3) from strict convexity
    without introducing redundant equality rows into the KKT system.
    """
    key = (is_complement, round(lam, 12))
    if key in _TH_CACHE:
        return _TH_CACHE[key]
    A = complement_adj(cycle_adj(7)) if is_complement else cycle_adj(7)
    if lam <= 0.0:
        f6, a6 = th_corner_entropy(A[:6, :6], np.full(6, 1.0 / 6.0))
        a_full = np.zeros(7, dtype=float)
        a_full[:6] = a6
        _TH_CACHE[key] = (f6, a_full)
        return f6, a_full
    f_val, a_full = th_corner_entropy(A, p_lambda(lam))
    assert abs(a_full[0] - a_full[5]) < 1e-4, a_full
    assert abs(a_full[1] - a_full[4]) < 1e-4, a_full
    assert abs(a_full[2] - a_full[3]) < 1e-4, a_full
    _TH_CACHE[key] = (f_val, a_full)
    return f_val, a_full


def envelope_deriv(a_full: np.ndarray) -> float:
    """Envelope theorem derivative d/dlam [sum P_lambda(i) log2(1/a_i)] at optimal a*."""
    if np.any(a_full <= 0.0):
        return float("inf")
    log_inv = -np.log2(a_full)
    return float(log_inv[6] - np.mean(log_inv[:6]))


def quantum_renyi_on_p_lambda(A: np.ndarray, P: np.ndarray, betas: Sequence[float]) -> Dict[str, float]:
    """Petz-Renyi / quantum-channel entropy S_beta(D_P^{1/2} M D_P^{1/2})
    minimized over Gram matrices M >> 0, M_{ii}=1, M_{ij}=0 on non-edges of G.
    Note: at beta = inf and P = u_n, this equals log2(vartheta(G)) exactly.
    For general P, this is a non-corner Rényi curve; check P_6 anchor and monotonicity!
    """
    n = A.shape[0]
    supp = np.where(P > 0)[0]
    A_sub = A[np.ix_(supp, supp)]
    P_sub = P[supp]
    ns = len(supp)
    non_edges = np.argwhere(np.triu(1 - A_sub - np.eye(ns, dtype=int), k=1) == 1)
    # Parameterize M_{ij} for edges of A_sub
    edges = np.argwhere(np.triu(A_sub, k=1) == 1)
    sqrtP = np.sqrt(P_sub)
    D_outer = np.outer(sqrtP, sqrtP)

    def make_M(x: np.ndarray) -> np.ndarray:
        M = np.eye(ns, dtype=float)
        for idx, (i, j) in enumerate(edges):
            M[i, j] = M[j, i] = x[idx]
        return M

    def eigvals_rho(x: np.ndarray) -> np.ndarray:
        rho = D_outer * make_M(x)
        return np.linalg.eigvalsh(rho)

    # First optimize S_inf = -log2(lam_max(rho)) (via SDP on exact dual Lovasz!)
    out: Dict[str, float] = {}
    if len(edges) == 0:
        for b in betas:
            if math.isinf(b):
                out["inf"] = -math.log2(float(np.max(P_sub)))
            elif abs(b - 1.0) < 1e-12:
                out["1"] = shannon_entropy(P_sub)
            else:
                out[str(b)] = math.log2(float(np.sum(P_sub ** b))) / (1.0 - b)
        return out

    # Solve exact Lovasz primal SDP on Gbar to get the optimal umbrella density rho_inf = X
    # max sum_{i,j} sqrt(P_i P_j) X_{ij}  s.t. X >> 0, tr(X) = 1, X_{ij} = 0 on non-edges of G
    X_var = cp.Variable((ns, ns), symmetric=True)
    cons = [cp.trace(X_var) == 1.0, X_var >> 0]
    for i, j in non_edges:
        cons.append(X_var[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(D_outer, X_var))), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, prob.status
    # Note: at uniform P = u_n, max lam_max(D_outer * M) = vartheta(Gbar)/n = 1/vartheta(G),
    # and X_var = (1/n) * M_opt has entries X_{ii}=1/n, X_{ij} = M_{ij}/n!
    X_val = np.asarray(X_var.value, dtype=float)
    d_inv_sqrt = 1.0 / np.sqrt(np.maximum(np.diag(X_val), 1e-12))
    M_lov = (d_inv_sqrt[:, None] * X_val) * d_inv_sqrt[None, :]
    x_inf = np.array([float(np.clip(M_lov[i, j], -0.999, 0.999)) for i, j in edges], dtype=float)
    ev_inf = np.linalg.eigvalsh(D_outer * make_M(x_inf))
    val_inf = -math.log2(float(np.max(ev_inf)))
    # At uniform P, val_inf = log2(vartheta(G)) exactly!
    if np.allclose(P_sub, 1.0 / ns):
        val_inf = math.log2(float(ns) / float(np.max(np.linalg.eigvalsh(M_lov))))

    for b in betas:
        if math.isinf(b):
            out["inf"] = val_inf
            continue
        def obj_and_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
            rho = D_outer * make_M(x)
            ev, U = np.linalg.eigh(rho)
            if ev[0] <= 1e-11:
                return 1e4 + float(1e-11 - ev[0]) * 1e6, np.zeros_like(x)
            if abs(b - 1.0) < 1e-12:
                val = float(-np.sum(ev * np.log2(ev)))
                G_ev = -(np.log(ev) + 1.0) / math.log(2.0)
            else:
                tr_b = float(np.sum(ev ** b))
                val = float(math.log2(tr_b) / (1.0 - b))
                G_ev = (b / ((1.0 - b) * math.log(2.0) * tr_b)) * (ev ** (b - 1.0))
            G_rho = (U * G_ev) @ U.T
            grad = np.array([2.0 * G_rho[i, j] * D_outer[i, j] for i, j in edges], dtype=float)
            return val, grad

        # Also evaluate directly at the Lovasz umbrella M_lov (the exact comparison point in Thm B8.2)
        best = 1e9
        for x0 in (x_inf, 0.9 * x_inf, 0.5 * x_inf, np.zeros(len(edges))):
            r = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", bounds=[(-0.999, 0.999)] * len(edges), options={"maxiter": 150, "ftol": 1e-11})
            if r.fun < best:
                best = float(r.fun)
        key = "1" if abs(b - 1.0) < 1e-12 else str(b)
        out[key] = best
        # Also record the umbrella-fixed value S_beta(D_P^{1/2} M_lov D_P^{1/2})
        ev_m = np.maximum(np.linalg.eigvalsh(D_outer * make_M(x_inf)), 1e-15)
        if abs(b - 1.0) < 1e-12:
            out["umbrella_fixed_1"] = float(-np.sum(ev_m * np.log2(ev_m)))
        else:
            out[f"umbrella_fixed_{key}"] = float(math.log2(np.sum(ev_m ** b)) / (1.0 - b))
    return out


def haemers_polymatroid_p_lambda(A: np.ndarray, lam: float) -> Tuple[float, List[float]]:
    """Lower bound on any k-block Haemers representation's Edmonds greedy entropy
    along P_lambda using Theorem A21.1/A21.2 subspace rank inequalities:
      r(empty) = 0
      r(I) = |I| for independent sets I
      r(S) <= r(T) for S subset T (monotonicity)
      r(S cup {v}) - r(S) <= 1 (normalized block rank dim(U_v) = k)
      r(A) + r(B) >= r(A cup B) + r(A cap B) (submodularity)
      r(A cup B) >= r(A) + r(B) whenever no edges of G between A and B (block-diag zero!)
      r(C_{2m+1}) >= (2m+1)/2 for any induced odd cycle >= 5 (Thm A21.1)
    Given a descending ordering pi of P_lambda (for lam <= 1/7: 0..5 first, then 6;
    for lam > 1/7: 6 first, then 0..5), the Edmonds greedy value for any normalized
    polymatroid is sum_j P_{pi(j)} log2(1 / (r(S_j) - r(S_{j-1}))).
    Here we compute exact tight upper/lower bounds on the increment vector
    delta_6 = r(V) - r(P_6) for every valid submodular rank function on C_7 / Cbar_7!
    """
    n = A.shape[0]
    assert n == 7
    # Build minimal constraints on r(S) for all S subset {0..6} (128 vars)
    # Wait: use exact LP to minimize r(V) and maximize r(P_6), and compute min delta_6 = r(V) - r(P_6)!
    # Indices 0..127
    num_vars = 1 << n
    # Precompute independent sets
    indep_masks = set()
    for mask in range(num_vars):
        verts = [i for i in range(n) if (mask >> i) & 1]
        sub = A[np.ix_(verts, verts)] if verts else np.zeros((0, 0), dtype=int)
        if sub.sum() == 0:
            indep_masks.add(mask)

    A_rows = []
    b_rows = []

    def add_le(coeffs: Dict[int, float], rhs: float) -> None:
        row = np.zeros(num_vars, dtype=float)
        for k, v in coeffs.items():
            row[k] = v
        A_rows.append(row)
        b_rows.append(rhs)

    # r(empty) = 0, r(I) = |I| for independent I
    A_eq = []
    b_eq = []
    for mask in indep_masks:
        row = np.zeros(num_vars, dtype=float)
        row[mask] = 1.0
        A_eq.append(row)
        b_eq.append(float(bin(mask).count("1")))

    # Monotonicity and unit-step: 0 <= r(S | v) <= 1
    for mask in range(num_vars):
        for v in range(n):
            if not ((mask >> v) & 1):
                mv = mask | (1 << v)
                add_le({mask: 1.0, mv: -1.0}, 0.0)   # r(S) <= r(S U v)
                add_le({mv: 1.0, mask: -1.0}, 1.0)   # r(S U v) - r(S) <= 1

    # Submodularity (local equivalent form): r(S U u) + r(S U v) >= r(S U u U v) + r(S)
    for mask in range(num_vars):
        for u in range(n):
            if (mask >> u) & 1:
                continue
            for v in range(u + 1, n):
                if (mask >> v) & 1:
                    continue
                add_le({mask | (1 << u) | (1 << v): 1.0, mask: 1.0, mask | (1 << u): -1.0, mask | (1 << v): -1.0}, 0.0)

    # Block-diagonal superadditivity: if no edge between A and B (disjoint), r(A U B) >= r(A) + r(B)
    # Specifically, for every vertex v and non-neighbor independent set? Even stronger:
    # For any S and v, if v has NO edges to S, r(S U v) = r(S) + 1!
    for mask in range(num_vars):
        verts = [i for i in range(n) if (mask >> i) & 1]
        for v in range(n):
            if (mask >> v) & 1:
                continue
            if all(A[v, u] == 0 for u in verts):
                mv = mask | (1 << v)
                add_le({mask: 1.0, mv: -1.0}, -1.0)  # r(S U v) - r(S) >= 1

    # Also enforce Theorem A21.2 subspace modular identity on ALL pairs (u != v)
    # 2(r(V) - 1) >= r(Nbar(u) cap Nbar(v)) + r(Nbar(u) cup Nbar(v))
    full = num_vars - 1
    for u in range(n):
        nu = {w for w in range(n) if w != u and A[u, w] == 0}
        for v in range(u + 1, n):
            nv = {w for w in range(n) if w != v and A[v, w] == 0}
            m_cap = sum(1 << w for w in (nu & nv))
            m_cup = sum(1 << w for w in (nu | nv))
            # r(m_cap) + r(m_cup) - 2*r(full) <= -2
            add_le({m_cap: 1.0, m_cup: 1.0, full: -2.0}, -2.0)

    A_ub_arr = np.vstack(A_rows)
    b_ub_arr = np.array(b_rows, dtype=float)
    A_eq_arr = np.vstack(A_eq)
    b_eq_arr = np.array(b_eq, dtype=float)

    # Objective 1: minimize r(V)
    c_v = np.zeros(num_vars, dtype=float)
    c_v[full] = 1.0
    res_v = linprog(c_v, A_ub=A_ub_arr, b_ub=b_ub_arr, A_eq=A_eq_arr, b_eq=b_eq_arr, bounds=(0.0, n), method="highs")
    assert res_v.success, res_v.message
    min_rv = float(res_v.fun)

    # Objective 2: minimize r(V) - r(P_6) with r(P_6) = alpha(P_6)
    p6_mask = (1 << 6) - 1
    c_diff = np.zeros(num_vars, dtype=float)
    c_diff[full] = 1.0
    c_diff[p6_mask] = -1.0
    res_d = linprog(c_diff, A_ub=A_ub_arr, b_ub=b_ub_arr, A_eq=A_eq_arr, b_eq=b_eq_arr, bounds=(0.0, n), method="highs")
    assert res_d.success, res_d.message
    min_delta = float(res_d.fun)
    return min_rv, [min_delta, float(res_d.x[p6_mask]), float(res_d.x[full])]


def build_p_lambda_section() -> Dict:
    A7 = cycle_adj(7)
    A7c = complement_adj(A7)
    A5 = cycle_adj(5)

    # Closed-form check for chi_bar_f on C_7 and Cbar_7
    lams_grid = [0.0, 1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 0.02, 0.05, 0.1, 1.0 / 7.0, 0.2, 0.3, 0.5]
    c7_curve = []
    c7c_curve = []
    for lam in lams_grid:
        P = p_lambda(lam)
        H_P = shannon_entropy(P)
        h_lam = binary_entropy(lam)

        f_th_7, a_th_7 = th_corner_entropy_sym7(False, lam)
        f_th_7c, a_th_7c = th_corner_entropy_sym7(True, lam)
        f_vp_7, a_vp_7 = vp_corner_entropy(A7, P)
        f_vp_7c, a_vp_7c = vp_corner_entropy(A7c, P)

        # Anchor / uniform ground-truth assertions
        if lam == 0.0:
            assert abs(f_th_7 - LOG2_3) < 1e-6, f"P6 TH mismatch: {f_th_7}"
            assert abs(f_th_7c - 1.0) < 1e-6, f"Pbar6 TH mismatch: {f_th_7c}"
            assert abs(f_vp_7 - LOG2_3) < 1e-6, f"P6 VP mismatch: {f_vp_7}"
            assert abs(f_vp_7c - 1.0) < 1e-6, f"Pbar6 VP mismatch: {f_vp_7c}"
        if abs(lam - 1.0 / 7.0) < 1e-12:
            assert abs(f_th_7 - math.log2(VARTHETA_C7)) < 1e-6, f"C7 u7 TH mismatch: {f_th_7}"
            assert abs(f_th_7c - math.log2(VARTHETA_C7_COMP)) < 1e-6, f"Cbar7 u7 TH mismatch: {f_th_7c}"
            assert abs(f_vp_7 - math.log2(3.5)) < 1e-6, f"C7 u7 VP mismatch: {f_vp_7}"
            assert abs(f_vp_7c - math.log2(7.0 / 3.0)) < 1e-6, f"Cbar7 u7 VP mismatch: {f_vp_7c}"
        # Marton complement splitting exact for vartheta along ENTIRE P_lambda!
        assert abs((f_th_7 + f_th_7c) - H_P) < 1e-5, f"Marton split failed lam={lam}: {f_th_7 + f_th_7c - H_P}"

        # Analytic chi_bar_f formulas (check against LP!)
        # C_7: (1-lam)*log2(3) - lam + h(lam) for lam in [0, 1/4]
        vp7_analytic = (1.0 - lam) * LOG2_3 - lam + h_lam if lam <= 0.25 else None
        # Cbar_7: test (1-lam)*log2(2) - lam*log2(3) + h(lam) for lam in [0, 1/3]
        vp7c_analytic = (1.0 - lam) * 1.0 - lam * LOG2_3 + h_lam if lam <= 1.0 / 3.0 else None

        if vp7_analytic is not None:
            assert abs(f_vp_7 - vp7_analytic) < 1e-7, f"C7 VP mismatch lam={lam}: {f_vp_7} vs {vp7_analytic}"
        if vp7c_analytic is not None and abs(f_vp_7c - vp7c_analytic) > 1e-6:
            vp7c_exact_match = False
        else:
            vp7c_exact_match = (vp7c_analytic is not None)

        # Envelope theorem derivatives (exact where lam > 0)
        df_th_7 = envelope_deriv(a_th_7) if lam > 0 else None
        df_th_7c = envelope_deriv(a_th_7c) if lam > 0 else None
        df_vp_7 = envelope_deriv(a_vp_7) if lam > 0 else None
        df_vp_7c = envelope_deriv(a_vp_7c) if lam > 0 else None

        # Normalized secant excess g(G, lam) and Shannon concavity fraction kappa(G, lam)
        g_th_7 = f_th_7 - (1.0 - lam) * LOG2_3
        g_th_7c = f_th_7c - (1.0 - lam) * 1.0
        g_vp_7 = f_vp_7 - (1.0 - lam) * LOG2_3
        g_vp_7c = f_vp_7c - (1.0 - lam) * 1.0

        c7_curve.append({
            "lambda": lam,
            "H_P": H_P,
            "h_lambda": h_lam,
            "F_vartheta": f_th_7,
            "a_vartheta": [float(a_th_7[0]), float(a_th_7[1]), float(a_th_7[2]), float(a_th_7[6])],
            "dF_dlam_vartheta": df_th_7,
            "g_vartheta": g_th_7,
            "kappa_vartheta": (g_th_7 / h_lam) if h_lam > 0 else None,
            "F_chi_bar_f": f_vp_7,
            "F_chi_bar_f_analytic": vp7_analytic,
            "a_chi_bar_f": [float(a_vp_7[0]), float(a_vp_7[1]), float(a_vp_7[2]), float(a_vp_7[6])],
            "dF_dlam_chi_bar_f": df_vp_7,
            "g_chi_bar_f": g_vp_7,
            "kappa_chi_bar_f": (g_vp_7 / h_lam) if h_lam > 0 else None,
        })
        c7c_curve.append({
            "lambda": lam,
            "H_P": H_P,
            "h_lambda": h_lam,
            "F_vartheta": f_th_7c,
            "a_vartheta": [float(a_th_7c[0]), float(a_th_7c[1]), float(a_th_7c[2]), float(a_th_7c[6])],
            "dF_dlam_vartheta": df_th_7c,
            "g_vartheta": g_th_7c,
            "kappa_vartheta": (g_th_7c / h_lam) if h_lam > 0 else None,
            "F_chi_bar_f": f_vp_7c,
            "F_chi_bar_f_analytic_candidate": vp7c_analytic,
            "analytic_matches_lp": vp7c_exact_match,
            "a_chi_bar_f": [float(a_vp_7c[0]), float(a_vp_7c[1]), float(a_vp_7c[2]), float(a_vp_7c[6])],
            "dF_dlam_chi_bar_f": df_vp_7c,
            "g_chi_bar_f": g_vp_7c,
            "kappa_chi_bar_f": (g_vp_7c / h_lam) if h_lam > 0 else None,
            "defect_vartheta": f_th_7 + f_th_7c - H_P,
            "defect_chi_bar_f": f_vp_7 + f_vp_7c - H_P,
        })

    # Asymptotic fit of F_vartheta(G, P_lambda) - F(G, P_0) as lambda -> 0+
    # Model: delta_F = c_log * lambda * log2(1/lambda) + c_lin * lambda
    # Also fit log(a_6) = log(c) + gamma * log(lambda)
    small_lams = [1e-5, 3e-5, 1e-4, 3e-4, 1e-3]
    asymp_fits = {}
    for label, is_comp, f0 in [("C_7", False, LOG2_3), ("Cbar_7", True, 1.0)]:
        X_mat = []
        y_vec = []
        log_l = []
        log_a6 = []
        rows = []
        for lam in small_lams:
            fv, af = th_corner_entropy_sym7(is_comp, lam)
            df = fv - f0
            X_mat.append([lam * math.log2(1.0 / lam), lam])
            y_vec.append(df)
            log_l.append(math.log(lam))
            log_a6.append(math.log(af[6]))
            rows.append({"lambda": lam, "delta_F": df, "a6": float(af[6]), "dF_dlam": envelope_deriv(af)})
        coef_F, *_ = np.linalg.lstsq(np.array(X_mat), np.array(y_vec), rcond=None)
        gamma_fit, log_c_fit = np.polyfit(np.array(log_l), np.array(log_a6), 1)
        # Check residual of the 2-term fit
        resid = float(np.max(np.abs(np.array(X_mat) @ coef_F - np.array(y_vec))))
        # Check finite-difference derivative at lambda = 1/7 vs envelope theorem
        eps = 1e-4
        fp, _ = th_corner_entropy_sym7(is_comp, 1.0 / 7.0 + eps)
        fm, _ = th_corner_entropy_sym7(is_comp, 1.0 / 7.0 - eps)
        f0_u, a0_u = th_corner_entropy_sym7(is_comp, 1.0 / 7.0)
        d_fd = (fp - fm) / (2.0 * eps)
        d_env = envelope_deriv(a0_u)
        assert abs(d_fd - d_env) < 1e-3, f"deriv mismatch {label}: fd={d_fd} env={d_env}"
        # Second derivative at lambda = 1/7 (concavity)
        d2_fd = (fp - 2.0 * f0_u + fm) / (eps * eps)
        H_d2 = -(1.0 / (math.log(2.0) * (1.0 / 7.0) * (6.0 / 7.0)))  # H''(p) = h''(p) = -1/(ln2 * p * (1-p))
        asymp_fits[label] = {
            "small_lambda_samples": rows,
            "c_log_lam_log2_inv_lam": float(coef_F[0]),
            "c_lin_lam": float(coef_F[1]),
            "max_fit_residual": resid,
            "a6_scaling_exponent_gamma": float(gamma_fit),
            "a6_prefactor_c": float(math.exp(log_c_fit)),
            "at_uniform_lambda_1_7": {
                "F": f0_u,
                "dF_dlam_envelope": d_env,
                "dF_dlam_fd": d_fd,
                "d2F_dlam2_fd": d2_fd,
                "H_d2_at_1_7": H_d2,
                "ratio_d2F_to_d2H": d2_fd / H_d2,
            },
        }

    # Finite-difference check on C_5 (P_4 -> u_5, lambda = 1/5)
    eps = 1e-4
    P5_u = np.full(5, 0.2)
    P5_p = np.array([(0.8 - eps) / 4] * 4 + [0.2 + eps])
    P5_m = np.array([(0.8 + eps) / 4] * 4 + [0.2 - eps])
    f5_0, a5_0 = th_corner_entropy(A5, P5_u)
    f5_p, _ = th_corner_entropy(A5, P5_p)
    f5_m, _ = th_corner_entropy(A5, P5_m)
    c5_u_check = {
        "F_P4_u4": 1.0,  # log2(alpha(P_4)) = log2(2) = 1
        "F_C5_u5": f5_0,
        "jump_P4_to_u5": f5_0 - 1.0,
        "dF_dlam_at_1_5": (f5_p - f5_m) / (2.0 * eps),
        "d2F_dlam2_at_1_5": (f5_p - 2.0 * f5_0 + f5_m) / (eps * eps),
    }

    # Quantum Renyi / Petz-Renyi continuum at u_7 and selected P_lambda
    betas = [1.0, 2.0, 4.0, float("inf")]
    renyi_summary = {}
    for nm, A in [("C_5", A5), ("C_7", A7), ("Cbar_7", A7c)]:
        n = A.shape[0]
        renyi_summary[nm] = {
            "at_uniform": quantum_renyi_on_p_lambda(A, np.full(n, 1.0 / n), betas),
        }
    for lam in [0.0, 0.05, 1.0 / 7.0]:
        tag = f"lam_{lam:.4f}"
        renyi_summary["C_7"][tag] = quantum_renyi_on_p_lambda(A7, p_lambda(lam), betas)
        renyi_summary["Cbar_7"][tag] = quantum_renyi_on_p_lambda(A7c, p_lambda(lam), betas)

    # Haemers submodular polymatroid LP on C_7 and Cbar_7
    hf_rv_7, hf_det_7 = haemers_polymatroid_p_lambda(A7, 1.0 / 7.0)
    hf_rv_7c, hf_det_7c = haemers_polymatroid_p_lambda(A7c, 1.0 / 7.0)
    # Exact 10-constraint algebraic certificate proving H_f^F(Cbar_7) >= 7/3 over every field/skew field/II_1 factor
    from collections import Counter

    def _s(*xs: int) -> Tuple[int, ...]:
        return tuple(sorted(xs))

    V7 = _s(0, 1, 2, 3, 4, 5, 6)
    cert_cons = [
        ({_s(1): 1, _s(1, 3, 6): 1, V7: -2}, -2),          # A21.2(0,2)
        ({_s(6): 1, _s(1, 4, 6): 1, V7: -2}, -2),          # A21.2(0,5)
        ({_s(4): 1, _s(2, 4, 6): 1, V7: -2}, -2),          # A21.2(3,5)
        ({_s(1, 2, 6): 1, _s(6): 1, _s(1, 6): -1, _s(2, 6): -1}, 0),         # submod({6},1,2)
        ({_s(1, 3, 4, 6): 1, _s(1, 6): 1, _s(1, 3, 6): -1, _s(1, 4, 6): -1}, 0),  # submod({1,6},3,4)
        ({_s(2, 4, 5, 6): 1, _s(2, 6): 1, _s(2, 4, 6): -1, _s(2, 5, 6): -1}, 0),  # submod({2,6},4,5)
        ({_s(1, 2): 1, _s(1, 2, 6): -1}, 0),               # mono
        ({_s(3, 4): 1, _s(1, 3, 4): -1}, 0),               # mono
        ({_s(1, 3, 4): 1, _s(1, 3, 4, 6): -1}, 0),         # mono
        ({_s(2, 5, 6): 1, _s(2, 4, 5, 6): -1}, 0),         # mono
    ]
    tot: Counter = Counter()
    rhs_sum = 0
    for d_row, b_val in cert_cons:
        for k_set, coef in d_row.items():
            tot[k_set] += coef
        rhs_sum += b_val
    nonzero = {k: v for k, v in tot.items() if v != 0}
    assert nonzero[V7] == -6
    indep_sum = 0
    for k_set, coef in nonzero.items():
        if k_set != V7:
            assert len(k_set) <= 1 or (len(k_set) == 2 and ((k_set[1] - k_set[0]) % 7 in (1, 6)))
            indep_sum += coef * len(k_set)
    cert_lb = (indep_sum - rhs_sum) / (-nonzero[V7])
    assert abs(cert_lb - 7.0 / 3.0) < 1e-12

    haemers_poly = {
        "C_7": {"min_r_V": hf_rv_7, "min_delta_6_at_P6_to_C7": hf_det_7[0], "r_P6_at_min": hf_det_7[1], "r_V_at_min": hf_det_7[2]},
        "Cbar_7": {
            "min_r_V": hf_rv_7c,
            "min_delta_6_at_Pbar6_to_Cbar7": hf_det_7c[0],
            "r_Pbar6_at_min": hf_det_7c[1],
            "r_V_at_min": hf_det_7c[2],
            "exact_10_row_certificate_lb": cert_lb,
            "exact_certificate_verified": True,
        },
    }

    return {
        "C_7_curve": c7_curve,
        "Cbar_7_curve": c7c_curve,
        "asymptotic_fits_vartheta": asymp_fits,
        "C_5_P4_to_u5_check": c5_u_check,
        "quantum_renyi_continuum": renyi_summary,
        "haemers_polymatroid_LP": haemers_poly,
        "closed_form_derivs_chi_bar_f_at_1_7": {
            "C_7_dF_dlam": math.log2(6.0) - LOG2_3 - 1.0,  # d/dlam[(1-lam)log2(3) - lam + h(lam)] = -log2(3)-1+log2((1-lam)/lam) = log2(6)-log2(3)-1 = 0!
            "Cbar_7_dF_dlam_candidate": math.log2(6.0) - LOG2_3 - 1.0,
            "note": "Because u_7 is the unique maximum of F(G, P) on vertex-transitive G, dF/dlam = 0 at lam = 1/7 for EVERY spectral point!",
        },
    }


# ---------------------------------------------------------------------------
# Section 3: Tangent cone, boundary faces, and flat-vs-contracting dichotomy
# ---------------------------------------------------------------------------

def build_tangent_cone_section() -> Dict:
    """Model the projected Vrana affine cone in 8-dim scalar coordinates:
      x = [F(K_2), F(P_6), F(Pbar_6), F(C_5), F(C_7), F(Cbar_7), F(C_9), F(Pet)]
    with exact equalities (universal pins) and all exact linear inequalities
    from co-homomorphisms, complement duality, and certified lower/upper bounds.
    """
    labels = ["F(K_2)", "F(P_6)", "F(Pbar_6)", "F(C_5)", "F(C_7)", "F(Cbar_7)", "F(C_9)", "F(Pet)"]
    idx = {k: i for i, k in enumerate(labels)}

    # Equalities: universal pins on perfect graphs
    eqs = [
        ("pin_K2", {idx["F(K_2)"]: 1.0}, 0.0),          # F(K_2) = log2(1) = 0
        ("pin_P6", {idx["F(P_6)"]: 1.0}, LOG2_3),       # F(P_6) = log2(3)
        ("pin_Pbar6", {idx["F(Pbar_6)"]: 1.0}, 1.0),    # F(Pbar_6) = log2(2) = 1
    ]

    # Inequalities of the form a^T x <= b
    ineqs: List[Tuple[str, Dict[int, float], float]] = [
        # Poset co-homomorphism inequalities (exact from Section 1)
        ("poset_Cbar7_le_C5", {idx["F(Cbar_7)"]: 1.0, idx["F(C_5)"]: -1.0}, 0.0),
        ("poset_C5_le_C7", {idx["F(C_5)"]: 1.0, idx["F(C_7)"]: -1.0}, 0.0),
        ("poset_P6_le_C7", {idx["F(P_6)"]: 1.0, idx["F(C_7)"]: -1.0}, 0.0),
        ("poset_C7_le_C9", {idx["F(C_7)"]: 1.0, idx["F(C_9)"]: -1.0}, 0.0),
        ("poset_C7_le_Pet", {idx["F(C_7)"]: 1.0, idx["F(Pet)"]: -1.0}, 0.0),
        # Complement duality (Vrana Prop 4.2 at uniform u_7, u_5)
        ("comp_C7_Cbar7", {idx["F(C_7)"]: -1.0, idx["F(Cbar_7)"]: -1.0}, -math.log2(7.0)),
        ("comp_C5_self", {idx["F(C_5)"]: -2.0}, -math.log2(5.0)),
        # Certified lower bounds (Theta_lo <= f <= chi_bar_f)
        ("lb_C7_lean", {idx["F(C_7)"]: -1.0}, -math.log2(THETA_C7_LOWER_LEAN)),
        ("lb_Cbar7_lean", {idx["F(Cbar_7)"]: -1.0}, -math.log2(THETA_C7_COMPL_LOWER_LEAN)),
        ("lb_C9_alpha4", {idx["F(C_9)"]: -1.0}, -2.0),
        ("lb_Pet_alpha4", {idx["F(Pet)"]: -1.0}, -2.0),
        # Fractional clique cover universal upper bounds (maximum point of Delta)
        ("ub_C5_cbf", {idx["F(C_5)"]: 1.0}, math.log2(2.5)),
        ("ub_C7_cbf", {idx["F(C_7)"]: 1.0}, math.log2(3.5)),
        ("ub_Cbar7_cbf", {idx["F(Cbar_7)"]: 1.0}, math.log2(7.0 / 3.0)),
        ("ub_C9_cbf", {idx["F(C_9)"]: 1.0}, math.log2(4.5)),
        ("ub_Pet_cbf", {idx["F(Pet)"]: 1.0}, math.log2(5.0)),
    ]

    # Note: F(C_7, u_7) <= log2(vartheta(C_7)) is NOT an axiom of Delta; it defines the target half-space!
    # Also note: F(C_7) <= log2(7/2), etc.
    def analyze_point(name: str, vals: Dict[str, float]) -> Dict:
        x = np.array([vals[k] for k in labels], dtype=float)
        eq_res = {}
        for ename, coef, rhs in eqs:
            lhs = sum(c * x[i] for i, c in coef.items())
            eq_res[ename] = float(lhs - rhs)
        active = []
        slacks = {}
        violated = []
        for iname, coef, rhs in ineqs:
            lhs = sum(c * x[i] for i, c in coef.items())
            slack = float(rhs - lhs)
            slacks[iname] = slack
            if slack < -1e-9:
                violated.append({"name": iname, "violation": -slack})
            elif abs(slack) <= 1e-8:
                active.append(iname)

        # Jump decomposition and flat-vs-contracting signature
        j = vals["F(C_7)"] - LOG2_3
        jbar = vals["F(Cbar_7)"] - 1.0
        j_v = math.log2(VARTHETA_C7) - LOG2_3
        jbar_v = math.log2(VARTHETA_C7_COMP) - 1.0
        defect_u7 = vals["F(C_7)"] + vals["F(Cbar_7)"] - math.log2(7.0)
        h_1_7 = binary_entropy(1.0 / 7.0)
        g7 = j + LOG2_3 / 7.0
        g7c = jbar + 1.0 / 7.0
        kappa7 = g7 / h_1_7
        kappa7c = g7c / h_1_7

        # Tangent cone inequalities in the 5 free coordinates [C_5, C_7, Cbar_7, C_9, Pet]
        free_labels = ["F(C_5)", "F(C_7)", "F(Cbar_7)", "F(C_9)", "F(Pet)"]
        tangent_ineqs = []
        for iname in active:
            coef = next(c for nm, c, _ in ineqs if nm == iname)
            parts = []
            for fl in free_labels:
                v = coef.get(idx[fl], 0.0)
                if abs(v) > 0:
                    parts.append(f"{v:+.0f}*d[{fl}]")
            tangent_ineqs.append(f"{iname}: {' '.join(parts)} <= 0")

        # Classification on the (dj, djbar) plane relative to vartheta
        dj = j - j_v
        djbar = jbar - jbar_v
        if abs(dj) < 1e-9 and abs(djbar) < 1e-9:
            regime = "self_dual_boundary (vartheta)"
        elif dj < -1e-9 and djbar > 1e-9:
            regime = "flat_C7_vs_contracting_Cbar7 (TARGET QUADRANT)"
        elif dj > 1e-9 and djbar > 1e-9:
            regime = "contracting_both (above vartheta on both)"
        else:
            regime = "complement_duality_violated_or_other"

        return {
            "name": name,
            "coords_bits": vals,
            "eq_residuals": eq_res,
            "active_boundary_faces": active,
            "violated_inequalities": violated,
            "tangent_cone_inequalities": tangent_ineqs,
            "min_slack": min(slacks.values()),
            "curvature_split": {
                "j_C7": j,
                "jbar_Cbar7": jbar,
                "j_plus_jbar": j + jbar,
                "defect_D_u7": defect_u7,
                "dj_vs_vartheta": dj,
                "djbar_vs_vartheta": djbar,
                "kappa_C7_at_1_7": kappa7,
                "kappa_Cbar7_at_1_7": kappa7c,
                "kappa_sum": kappa7 + kappa7c,
                "regime": regime,
            },
        }

    points = [
        ("vartheta", {
            "F(K_2)": 0.0, "F(P_6)": LOG2_3, "F(Pbar_6)": 1.0,
            "F(C_5)": math.log2(SQRT5), "F(C_7)": math.log2(VARTHETA_C7),
            "F(Cbar_7)": math.log2(VARTHETA_C7_COMP), "F(C_9)": math.log2(VARTHETA_C9),
            "F(Pet)": 2.0,
        }),
        ("chi_bar_f", {
            "F(K_2)": 0.0, "F(P_6)": LOG2_3, "F(Pbar_6)": 1.0,
            "F(C_5)": math.log2(2.5), "F(C_7)": math.log2(3.5),
            "F(Cbar_7)": math.log2(7.0 / 3.0), "F(C_9)": math.log2(4.5),
            "F(Pet)": math.log2(5.0),
        }),
        ("Haemers_all_fields_map_row", {
            "F(K_2)": 0.0, "F(P_6)": LOG2_3, "F(Pbar_6)": 1.0,
            "F(C_5)": math.log2(2.5), "F(C_7)": math.log2(3.5),
            "F(Cbar_7)": math.log2(7.0 / 3.0), "F(C_9)": math.log2(4.5),
            "F(Pet)": math.log2(5.0),
        }),
        ("hypothetical_3.29_tight", {
            "F(K_2)": 0.0, "F(P_6)": LOG2_3, "F(Pbar_6)": 1.0,
            "F(C_5)": math.log2(SQRT5), "F(C_7)": math.log2(3.29),
            "F(Cbar_7)": math.log2(7.0 / 3.29), "F(C_9)": math.log2(VARTHETA_C9),
            "F(Pet)": 2.0,
        }),
        ("hypothetical_d700_lower_tight", {
            "F(K_2)": 0.0, "F(P_6)": LOG2_3, "F(Pbar_6)": 1.0,
            "F(C_5)": math.log2(SQRT5), "F(C_7)": math.log2(THETA_C7_LOWER_D700),
            "F(Cbar_7)": math.log2(7.0 / THETA_C7_LOWER_D700), "F(C_9)": math.log2(VARTHETA_C9),
            "F(Pet)": 2.0,
        }),
    ]
    analyzed = [analyze_point(nm, v) for nm, v in points]

    # Exact directional check for beating vartheta along tangent cone at vartheta:
    # Active faces at vartheta are: comp_C5_self (-2*dC5 <= 0 => dC5 >= 0),
    # comp_C7_Cbar7 (-dC7 - dCbar7 <= 0 => dC7 + dCbar7 >= 0),
    # lb_Pet_alpha4 (-dPet <= 0 => dPet >= 0).
    # Therefore any tangent vector d moving into F(C_7) < log2(vartheta(C_7)) satisfies:
    #   dC7 < 0,  dCbar7 >= -dC7 > 0,  dC5 >= 0,  dPet >= 0.
    return {
        "labels": labels,
        "points": analyzed,
        "map_section4_direction_audit": {
            "j_vartheta": math.log2(VARTHETA_C7) - LOG2_3,
            "jbar_vartheta": math.log2(VARTHETA_C7_COMP) - 1.0,
            "sum_exact": LOG2_7_6,
            "at_3.25884": {
                "j": math.log2(3.25884) - LOG2_3,
                "jbar_min_forced": math.log2(7.0 / (2.0 * 3.25884)),
                "jbar_max_if_C5_sqrt5": math.log2(SQRT5 / 2.0),
                "jbar_max_unconditional": LOG2_7_6,
                "note": "0.102996 is a FORCED MINIMUM on jbar(Cbar_7), not an upper bound (confirms theory_audit.md correction).",
            },
        },
        "tangent_cone_at_vartheta_target_ray": "d[F(C_7)] < 0 => d[F(Cbar_7)] >= -d[F(C_7)] > 0, d[F(C_5)] >= 0, d[F(Pet)] >= 0",
    }


# ---------------------------------------------------------------------------
# Section 4: Concrete Non-Hilbert Interpolation Curves
# ---------------------------------------------------------------------------

def evaluate_p_mean_corner_radius(a_th: float, a_vp: float, p: float, t: float) -> float:
    """Elementwise p-mean interpolation between scalar radii a_th and a_vp."""
    if abs(p) < 1e-12:
        return (a_th ** (1.0 - t)) * (a_vp ** t)
    return ((1.0 - t) * (a_th ** p) + t * (a_vp ** p)) ** (1.0 / p)


def build_interpolation_curves_section() -> Dict:
    A5 = cycle_adj(5)
    A7 = cycle_adj(7)
    A7c = complement_adj(A7)

    # Curve 1: Vrana log-convex mixture F_t = (1-t) F_vartheta + t F_{chi_bar_f}
    # including negative extrapolation t < 0
    curve1 = []
    for t in [-0.25, -0.10, -0.05, 0.0, 0.25, 0.5, 1.0]:
        f_c5 = (SQRT5 ** (1.0 - t)) * (2.5 ** t)
        f_c7 = (VARTHETA_C7 ** (1.0 - t)) * (3.5 ** t)
        f_c7c = (VARTHETA_C7_COMP ** (1.0 - t)) * ((7.0 / 3.0) ** t)
        curve1.append({
            "t": t,
            "C5": f_c5,
            "C7": f_c7,
            "Cbar7": f_c7c,
            "C7_x_Cbar7": f_c7 * f_c7c,
            "gate2_C5_ge_sqrt5": f_c5 >= SQRT5 - 1e-12,
            "gate3_C7_lt_v": f_c7 < VARTHETA_C7 - 1e-12,
            "comp_ge_7": f_c7 * f_c7c >= 7.0 - 1e-12,
            "verdict": (
                "valid spectral point, >= vartheta(C7)" if t >= 0
                else "violates Gate 2 (C5 < sqrt5) AND complement duality (C7*Cbar7 < 7)"
            ),
        })

    # Curve 2: Differential asymmetric extrapolation along F(C_7)*F(Cbar_7) = 7
    # Use t7 < 0 on C_7, t7c > 0 on Cbar_7 such that log(C7) + log(Cbar7) = log(7)
    # Note: log2(3.5/v7) == log2((7/3)/v7c) identically! Wait: check!
    #   (7/2) * (7/3) / 7 = 7/6 => both gaps equal log2(7/6) - j_v or log2(7/6) - jbar_v!
    gap7 = math.log2(3.5 / VARTHETA_C7)
    gap7c = math.log2((7.0 / 3.0) / VARTHETA_C7_COMP)
    curve2 = []
    for t7 in [-0.05, -0.10, -0.20, -0.33]:
        t7c = -t7 * (gap7 / gap7c)
        f_c7 = (VARTHETA_C7 ** (1.0 - t7)) * (3.5 ** t7)
        f_c7c = (VARTHETA_C7_COMP ** (1.0 - t7c)) * ((7.0 / 3.0) ** t7c)
        # Check P_lambda concavity/excess at lam = 1/7 vs lam = 0.05:
        lam = 0.05
        f_th_7, _ = th_corner_entropy_sym7(False, lam)
        f_vp_7, _ = vp_corner_entropy(A7, p_lambda(lam))
        f_ext_7 = (1.0 - t7) * f_th_7 + t7 * f_vp_7
        f_th_7c, _ = th_corner_entropy_sym7(True, lam)
        f_vp_7c, _ = vp_corner_entropy(A7c, p_lambda(lam))
        f_ext_7c = (1.0 - t7c) * f_th_7c + t7c * f_vp_7c
        # Also test P_lambda = 1e-4 derivative/concavity blowup!
        lam_tiny = 1e-4
        ft_tiny, _ = th_corner_entropy_sym7(False, lam_tiny)
        fv_tiny, _ = vp_corner_entropy(A7, p_lambda(lam_tiny))
        fext_tiny = (1.0 - t7) * ft_tiny + t7 * fv_tiny
        secant_lb = (1.0 - lam_tiny) * LOG2_3
        curve2.append({
            "t_C7": t7,
            "t_Cbar7": t7c,
            "C7": f_c7,
            "Cbar7": f_c7c,
            "C7_x_Cbar7": f_c7 * f_c7c,
            "Cbar7_le_sqrt5": f_c7c <= SQRT5 + 1e-12,
            "F_C7_at_lam_0.05": f_ext_7,
            "F_C7_at_lam_1e-4": fext_tiny,
            "secant_lb_at_1e-4": secant_lb,
            "violates_P1_concavity_at_1e-4": fext_tiny < secant_lb - 1e-12,
            "defect_at_lam_0.05": f_ext_7 + f_ext_7c - shannon_entropy(p_lambda(lam)),
        })

    # Curve 3: Elementwise p-mean interpolation between TH(Gbar) and VP(G)^o (expanding direction!)
    # Radii on uniform:
    #   C_5: r_TH = 1/sqrt(5), r_VP^o = 1/alpha(C_5) = 1/2
    #   C_5^2: r_TH = 1/5, r_VP^o = 1/5 (TOUCHES! C_5^2 is tight!)
    #   C_7: r_TH = 1/v7, r_VP^o = 1/3
    #   C_7^2: r_TH = 1/v7^2, r_VP^o = 1/10
    #   C_7 x Cbar_7: r_TH = 1/7, r_VP^o = 1/7 (TOUCHES!)
    curve3 = []
    for p in [-1.0, 0.0, 0.5, 1.0, 2.0]:
        for t in [0.0, 0.1, 0.2, 0.35]:
            r_c5 = evaluate_p_mean_corner_radius(1.0 / SQRT5, 0.5, p, t)
            r_c7 = evaluate_p_mean_corner_radius(1.0 / VARTHETA_C7, 1.0 / 3.0, p, t)
            r_c7c = evaluate_p_mean_corner_radius(1.0 / VARTHETA_C7_COMP, 0.5, p, t)
            # Check tensor inclusion on C_5^2 (indep 5-set: need 5 * r_c5^2 <= 1)
            c5sq_mass = 5.0 * (r_c5 ** 2)
            # Check tensor inclusion on C_7^2 (indep 10-set: need 10 * r_c7^2 <= 1)
            c7sq_mass = 10.0 * (r_c7 ** 2)
            # Check tensor inclusion on C_7 x Cbar_7 (diagonal 7-set: need 7 * r_c7 * r_c7c <= 1)
            c7c7c_mass = 7.0 * r_c7 * r_c7c
            curve3.append({
                "p": p,
                "t": t,
                "C5": 1.0 / r_c5,
                "C7": 1.0 / r_c7,
                "Cbar7": 1.0 / r_c7c,
                "C5sq_I5_mass": c5sq_mass,
                "C7sq_I10_mass": c7sq_mass,
                "C7xCbar7_I7_mass": c7c7c_mass,
                "passes_C5_gate2": (1.0 / r_c5) >= SQRT5 - 1e-12,
                "passes_tensor_C5sq": c5sq_mass <= 1.0 + 1e-12,
                "passes_tensor_C7sq": c7sq_mass <= 1.0 + 1e-12,
                "passes_tensor_C7xCbar7": c7c7c_mass <= 1.0 + 1e-12,
            })

    # Curve 4: Non-Shannon Renyi-alpha / Tsallis entropy evaluated on the TH(Gbar) corner
    # H_alpha(P, a) = (1/(1-alpha)) * log2(sum P_i * a_i^{alpha-1}) -> for uniform a = r*1, equals log2(1/r)!
    # Check non-uniform P_lambda (curvature distortion) and Kbar_2 at P=(0.2, 0.8) (P3 check!)
    curve4 = []
    for alpha in [0.5, 0.75, 1.0, 1.5, 2.0]:
        # On Kbar_2, TH(K_2) = {a >= 0 : a_0 + a_1 <= 1}
        p_test = np.array([0.2, 0.8])
        # Minimize H_alpha(p_test, a) over a_0 + a_1 = 1
        def h_alpha(a: np.ndarray, p: np.ndarray, al: float) -> float:
            if abs(al - 1.0) < 1e-12:
                return float(-np.sum(p * np.log2(a)))
            return float(math.log2(np.sum(p * (a ** (al - 1.0)))) / (1.0 - al))

        res_k2 = minimize(lambda s: h_alpha(np.array([s[0], 1.0 - s[0]]), p_test, alpha), [0.2], bounds=[(1e-9, 1.0 - 1e-9)])
        val_k2 = float(res_k2.fun)
        h_k2 = shannon_entropy(p_test)
        # Also evaluate on C_7 at lam = 0.05 using the true optimal a* from TH (or re-optimize on a_0,a_1,a_2,a_6)
        # Wait: on uniform P = u_7, min is at a = (1/v7)*1 regardless of alpha!
        # On non-uniform P_lambda, check if it gives a valid entropy with H_alpha(Kbar_2, p) == h(p) (P3!)
        curve4.append({
            "alpha": alpha,
            "Kbar2_p0.2_val": val_k2,
            "Shannon_h_0.2": h_k2,
            "P3_error_bits": val_k2 - h_k2,
            "C5_uniform": SQRT5,
            "C7_uniform": VARTHETA_C7,
            "Cbar7_uniform": VARTHETA_C7_COMP,
            "passes_P3_normalization": bool(abs(val_k2 - h_k2) < 1e-6),
            "verdict": (
                "Shannon (alpha=1): exact P3, equals vartheta" if abs(alpha - 1.0) < 1e-12
                else "Non-Shannon Renyi-alpha on TH: leaves uniform values unchanged at vartheta AND breaks Vrana P3 on Kbar_2"
            ),
        })

    # Curve 5: Linear-in-h(lambda) matched-curvature ansatz vs exact F_vartheta(G, P_lambda)
    # F_kappa(G, P_lambda) = (1 - lam) * F(G, u_S) + kappa * h(lam)
    dense_lams = [0.0, 1e-4, 1e-3, 5e-3, 1e-2, 0.02, 0.04, 0.07, 0.1, 1.0 / 7.0, 0.25, 0.5, 0.75, 0.9]
    h_1_7 = binary_entropy(1.0 / 7.0)
    kappa7_v = (math.log2(VARTHETA_C7) - (6.0 / 7.0) * LOG2_3) / h_1_7
    kappa7c_v = (math.log2(VARTHETA_C7_COMP) - (6.0 / 7.0) * 1.0) / h_1_7
    c5_compare_7 = []
    c5_compare_7c = []
    for lam in dense_lams:
        f7, _ = th_corner_entropy_sym7(False, lam)
        f7c, _ = th_corner_entropy_sym7(True, lam)
        hl = binary_entropy(lam)
        ans7 = (1.0 - lam) * LOG2_3 + kappa7_v * hl
        ans7c = (1.0 - lam) * 1.0 + kappa7c_v * hl
        c5_compare_7.append({"lambda": lam, "F_vartheta": f7, "F_linear_h": ans7, "diff": f7 - ans7})
        c5_compare_7c.append({"lambda": lam, "F_vartheta": f7c, "F_linear_h": ans7c, "diff": f7c - ans7c})
    max_abs_diff_7 = max(abs(r["diff"]) for r in c5_compare_7)
    max_abs_diff_7c = max(abs(r["diff"]) for r in c5_compare_7c)

    # Curve 6: Crossed (t, s) anti-blocking corner curve on C_7 vs Cbar_7
    # C_t(C_7) = (1-t)*TH(Cbar_7) + t*VP(C_7)^o (expanding C_7)
    # C_s(Cbar_7) = (1-s)*TH(C_7) + s*VP(C_7) (contracting Cbar_7)
    # Solve for s(t) such that f_t(C_7) * f_s(Cbar_7) = 7 EXACTLY, then check C_7^2 and Cbar_7^2!
    curve6 = []
    for target_c7 in [3.30, 3.29, 3.27, THETA_C7_LOWER_D700]:
        r7_target = 1.0 / target_c7
        r7c_target = target_c7 / 7.0
        t_param = (r7_target - 1.0 / VARTHETA_C7) / (1.0 / 3.0 - 1.0 / VARTHETA_C7)
        s_param = (r7c_target - 1.0 / VARTHETA_C7_COMP) / (3.0 / 7.0 - 1.0 / VARTHETA_C7_COMP)
        # Check C_7^2 tensor inclusion (I_10 mass: 10 * r7^2 <= 1)
        c7sq_i10 = 10.0 * (r7_target ** 2)
        # Check Cbar_7^2 tensor inclusion (I_4 mass: 4 * r7c^2 <= 1)
        c7csq_i4 = 4.0 * (r7c_target ** 2)
        # Check C_7 x Cbar_7 diagonal (I_7 mass: 7 * r7 * r7c == 1)
        diag_i7 = 7.0 * r7_target * r7c_target
        # Check C_7^3 (I_33 mass: 33 * r7^3 <= 1)
        c7cube_i33 = 33.0 * (r7_target ** 3)
        # Check C_7^4 (I_108 mass: 108 * r7^4 <= 1)
        c7p4_i108 = 108.0 * (r7_target ** 4)
        # Check C_7^5 (I_367 mass: 367 * r7^5 <= 1)
        c7p5_i367 = 367.0 * (r7_target ** 5)
        curve6.append({
            "target_C7": target_c7,
            "forced_Cbar7": 7.0 / target_c7,
            "t_expand_C7": t_param,
            "s_contract_Cbar7": s_param,
            "C7_x_Cbar7_I7_mass": diag_i7,
            "C7sq_I10_mass": c7sq_i10,
            "Cbar7sq_I4_mass": c7csq_i4,
            "C7cube_I33_mass": c7cube_i33,
            "C7p4_I108_mass": c7p4_i108,
            "C7p5_I367_mass": c7p5_i367,
            "j_C7": math.log2(target_c7 / 3.0),
            "jbar_Cbar7": math.log2(7.0 / (2.0 * target_c7)),
            "note": (
                "Scalar C7*Cbar7=7 and low-power I_m masses <= 1 hold because target_c7 >= Theta_lo, "
                "but extending (t, s) to C_5 / all-power C2 tensor closure has NO known construction."
            ),
        })

    return {
        "curve1_vrana_log_convex_mixture_and_extrap": curve1,
        "curve2_differential_asymmetric_extrap": curve2,
        "curve3_p_mean_corner_interpolation": curve3,
        "curve4_renyi_alpha_non_shannon_on_TH": curve4,
        "curve5_linear_in_h_vs_vartheta": {
            "kappa_C7_vartheta": kappa7_v,
            "kappa_Cbar7_vartheta": kappa7c_v,
            "max_abs_diff_C7_bits": max_abs_diff_7,
            "max_abs_diff_Cbar7_bits": max_abs_diff_7c,
            "C_7_samples": c5_compare_7,
            "Cbar_7_samples": c5_compare_7c,
        },
        "curve6_crossed_antiblocking_homotopy": curve6,
    }


def main() -> None:
    print("Section 1: poset...", flush=True)
    poset = build_poset_section()
    print("Section 2: P_lambda curves...", flush=True)
    p_lam = build_p_lambda_section()
    print("Section 3: tangent cone...", flush=True)
    tcone = build_tangent_cone_section()
    print("Section 4: interpolation curves...", flush=True)
    curves = build_interpolation_curves_section()

    # Exact summary checks
    assert poset["leq_matrix"]["Cbar_7"]["C_5"] is True
    assert poset["leq_matrix"]["C_5"]["C_7"] is True
    assert poset["leq_matrix"]["P_6"]["C_7"] is True
    assert poset["leq_matrix"]["K_2"]["Cbar_7"] is True

    out = {
        "agent": "p1_sl_w1",
        "pod": "pod1_transplant",
        "subteam": "spectral_limits",
        "section1_vrana_poset": poset,
        "section2_p_lambda_curves": p_lam,
        "section3_tangent_cone_and_dichotomy": tcone,
        "section4_non_hilbert_interpolation_curves": curves,
    }
    OUT_JSON.write_text(
        json.dumps(out, indent=2, default=lambda o: o.item() if isinstance(o, np.generic) else str(o)) + "\n",
        encoding="utf-8",
    )

    # Concise stdout digest
    print("=== Section 1: Hasse Covers ===")
    print(poset["hasse_covers"])
    print("Equiv pairs:", poset["equivalent_pairs"])
    for nm in poset["poset_elements"]:
        iv = poset["invariants"][nm]
        print(f"  {nm:7s}: n={iv['n']:2d} a={iv['alpha']} w={iv['omega']} vth={iv['vartheta']:.6f} cbf={iv['chi_bar_f']:.6f} A21.2={iv['H_f_A21_2_lb']:.4f}")
    print("\n=== Section 2: Asymptotic lambda->0+ fits for vartheta ===")
    for lbl in ("C_7", "Cbar_7"):
        af = p_lam["asymptotic_fits_vartheta"][lbl]
        print(f"  {lbl:7s}: c_log={af['c_log_lam_log2_inv_lam']:.6f}, c_lin={af['c_lin_lam']:.6f}, gamma(a6)={af['a6_scaling_exponent_gamma']:.6f}, resid={af['max_fit_residual']:.2e}")
    print("  Haemers polymatroid LP:", p_lam["haemers_polymatroid_LP"])
    print("  Quantum Renyi at uniform:", p_lam["quantum_renyi_continuum"]["C_7"]["at_uniform"])
    print("\n=== Section 3: Curvature split & tangent cone ===")
    for pt in tcone["points"]:
        cs = pt["curvature_split"]
        print(f"  {pt['name']:28s}: j={cs['j_C7']:.6f} jbar={cs['jbar_Cbar7']:.6f} D={cs['defect_D_u7']:.6f} active={pt['active_boundary_faces']}")
    print("\n=== Section 4: Curve 5 linear-in-h max diffs ===")
    print(f"  C_7: {curves['curve5_linear_in_h_vs_vartheta']['max_abs_diff_C7_bits']:.6f} bits, Cbar_7: {curves['curve5_linear_in_h_vs_vartheta']['max_abs_diff_Cbar7_bits']:.6f} bits")
    print(f"Wrote {OUT_JSON}")


if __name__ == "__main__":
    main()
