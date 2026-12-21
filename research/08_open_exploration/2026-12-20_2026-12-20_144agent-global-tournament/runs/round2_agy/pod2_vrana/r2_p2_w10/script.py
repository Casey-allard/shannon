#!/usr/bin/env python3
"""
r2_p2_w10 — Paley(17), C_13, Cbar_13, and (Cbar_7 sqcup K_1) exact Vrana
poset-pinch extension of p2_w17 / p2_w18.

Computes and verifies:
  1. Exact graph invariants (alpha, omega, chi_bar_f, Lovasz vartheta via CLARABEL
     with explicit dual-eig / equality-residual / duality-gap receipts) on 17 graphs:
       EXTENDED_15 = {K2, Kbar2, P6, P6bar, C5, C7, Cbar7, C9, C9bar, Pet, Petbar,
                      Paley17, C13, Cbar13, Cbar7_u_K1}
       EXTENDED_17 = EXTENDED_15 U {Kbar3, Kbar4}
  2. Complete exact co-homomorphism poset (G <= H iff homomorphism Gbar -> Hbar)
     with every witness checked by verify_cohom and every non-edge proved by
     exact invariant monotonicity or exhaustive backtracking search.
     Includes exact transitive reduction (Hasse diagram) for CORE_7, EXTENDED_11,
     EXTENDED_15, and EXTENDED_17.
  3. Exact pairwise strong-product independence numbers alpha(G boxtimes H) for
     all pairs in EXTENDED_17 using clique-formulated HiGHS MILP (plus exact
     identities for K2, Kbar_m, P6<=>Kbar3, P6bar<=>Kbar2, Cbar7_u_K1,
     Paley17^2=17, C13*Cbar13=13, C13^2=39 with explicit verified IS witnesses).
  4. Scalar log-space bare-axiom LP (and exact additivity extension
     phi(Cbar7 sqcup K_1) = phi(Cbar7) + 1) solved with CLARABEL (explicit
     primal-dual residuals & min dual multiplier) and cross-checked with HiGHS:
       - core7_with_chibarf_ceiling (p2_w17 baseline)
       - extended11_with_chibarf_ceiling (p2_w17 baseline)
       - extended15_bare_no_ceiling
       - extended15_with_chibarf_ceiling
       - extended15_with_additivity_chibarf_ceiling
       - extended15_bulge_corridor
       - extended15_bulge_all_below_vartheta
       - extended15_others_pinned_to_vartheta
       - extended15_pinned_except_cbar7_family_with_additivity
       - extended15_with_higher_powers_c7_3_and_5
       - extended15_with_cert_theta_lb_325884
       - extended17_with_chibarf_ceiling
  5. Minimal-pyramid convex corner K_min(c) verification on EXTENDED_15
     (validity, pair Kronecker closure, uniform & clique pullbacks).
  6. Extended p2_w18 cross-graph pinch audit for Paley(17), C_13, Cbar_13, and
     Cbar_7 sqcup K_1 against C_7:
       - Exact Paley(17) induced-C_7 / Cbar_7 absence proof
       - Exact C_7 x Paley(17) size-7 IS hitting 1 + sqrt(5) = 3.2360679775
       - Broad bitmask sampling (400 trials Paley17, 250 C13, 150 Cbar13)
       - Exact 3-line proof that max vartheta(C13, m_I) = 3 on C_7 x Cbar_13
       - Exact decomposition pinch for C_7 x (Cbar_7 sqcup K_1) hitting
         vartheta(C_7) = 3.3176672074 (and 1.018051558 * 3.2588400662 > 1)
       - Non-uniform TH(Hbar) pullback audit on all new co-homomorphism edges.

Run strictly with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

# Exact reference constants
SQRT5 = math.sqrt(5.0)
SQRT17 = math.sqrt(17.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7  # 1 + sec(pi/7)
VARTHETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
VARTHETA_C13 = 13.0 * math.cos(math.pi / 13.0) / (1.0 + math.cos(math.pi / 13.0))
VARTHETA_CBAR13 = 13.0 / VARTHETA_C13
THETA_C7_CERT_LB = 3.258840066218353

CORE_7 = ["K2", "P6", "C5", "C7", "Cbar7", "C9", "Pet"]
EXTENDED_11 = [
    "K2", "Kbar2", "P6", "P6bar", "C5", "C7", "Cbar7", "C9", "C9bar", "Pet", "Petbar"
]
NEW_4 = ["Paley17", "C13", "Cbar13", "Cbar7_u_K1"]
EXTENDED_15 = EXTENDED_11 + NEW_4
EXTENDED_17 = EXTENDED_15 + ["Kbar3", "Kbar4"]

NON_VT = {"P6", "P6bar", "Cbar7_u_K1"}


# ---------------------------------------------------------------------------
# Graph constructors
# ---------------------------------------------------------------------------

def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def petersen_adj() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        si = set(verts[i])
        for j in range(i + 1, n):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def paley_adj(q: int) -> np.ndarray:
    qr = {(i * i) % q for i in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in qr:
                A[i, j] = A[j, i] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8) - A).astype(np.int8)


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    M = np.zeros((na + nb, na + nb), dtype=np.int8)
    M[:na, :na] = A
    M[na:, na:] = B
    return M


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    IA = np.eye(na, dtype=np.int8)
    IB = np.eye(nb, dtype=np.int8)
    return (np.kron(A + IA, B + IB) - np.eye(na * nb, dtype=np.int8)).astype(np.int8)


def build_graphs() -> Dict[str, np.ndarray]:
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    C9 = cycle_adj(9)
    C13 = cycle_adj(13)
    P6 = path_adj(6)
    Pet = petersen_adj()
    Cbar7 = complement(C7)
    return {
        "K2": np.array([[0, 1], [1, 0]], dtype=np.int8),
        "Kbar2": np.zeros((2, 2), dtype=np.int8),
        "Kbar3": np.zeros((3, 3), dtype=np.int8),
        "Kbar4": np.zeros((4, 4), dtype=np.int8),
        "P6": P6,
        "P6bar": complement(P6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C9": C9,
        "C9bar": complement(C9),
        "Pet": Pet,
        "Petbar": complement(Pet),
        "Paley17": paley_adj(17),
        "C13": C13,
        "Cbar13": complement(C13),
        "Cbar7_u_K1": disjoint_union(Cbar7, np.zeros((1, 1), dtype=np.int8)),
    }


def is_vt(name: str) -> bool:
    return name not in NON_VT


# ---------------------------------------------------------------------------
# Exact graph invariants + clique-formulated MILP
# ---------------------------------------------------------------------------

def all_maximal_cliques(A: np.ndarray) -> List[Tuple[int, ...]]:
    n = A.shape[0]
    adj = [set(int(j) for j in range(n) if A[i, j] == 1) for i in range(n)]
    cliques: List[Tuple[int, ...]] = []

    def bk(R: set, P: set, X: set) -> None:
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return sorted(cliques)


def exact_alpha_single(A: np.ndarray, fix_zero: bool = False) -> Tuple[int, List[int]]:
    n = A.shape[0]
    if fix_zero:
        keep = [v for v in range(1, n) if A[0, v] == 0]
        if not keep:
            return 1, [0]
        val, sub_I = exact_alpha_single(A[np.ix_(keep, keep)], fix_zero=False)
        return 1 + val, [0] + [keep[i] for i in sub_I]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    if not edges:
        return n, list(range(n))
    M = lil_matrix((len(edges), n), dtype=float)
    for row, (i, j) in enumerate(edges):
        M[row, i] = 1.0
        M[row, j] = 1.0
    res = milp(
        c=-np.ones(n, dtype=float),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(edges))),
    )
    if not res.success:
        raise RuntimeError(f"MILP failed for exact_alpha_single: {res.message}")
    I = [i for i in range(n) if res.x[i] > 0.5]
    for a in range(len(I)):
        for b in range(a + 1, len(I)):
            assert A[I[a], I[b]] == 0
    return len(I), I


def verify_product_is(AG: np.ndarray, AH: np.ndarray, pts: Sequence[Tuple[int, int]]) -> None:
    seen = set()
    for u, v in pts:
        assert 0 <= u < AG.shape[0] and 0 <= v < AH.shape[0]
        assert (u, v) not in seen
        seen.add((u, v))
    for i in range(len(pts)):
        u1, v1 = pts[i]
        for j in range(i + 1, len(pts)):
            u2, v2 = pts[j]
            adj_g = (u1 == u2) or (AG[u1, u2] == 1)
            adj_h = (v1 == v2) or (AH[v1, v2] == 1)
            assert not (adj_g and adj_h), f"edge in product: {(u1, v1)} -- {(u2, v2)}"


def exact_alpha_product_clique(
    AG: np.ndarray,
    AH: np.ndarray,
    cg: List[Tuple[int, ...]],
    ch: List[Tuple[int, ...]],
    fix_zero: bool = False,
    time_limit: float = 30.0,
) -> Tuple[int, str, List[Tuple[int, int]]]:
    ng, nh = AG.shape[0], AH.shape[0]
    allowed: List[Tuple[int, int]] = []
    idx_map: Dict[Tuple[int, int], int] = {}
    for u in range(ng):
        for v in range(nh):
            if fix_zero and (u == 0 or AG[0, u] == 1) and (v == 0 or AH[0, v] == 1):
                continue
            idx_map[(u, v)] = len(allowed)
            allowed.append((u, v))
    nv = len(allowed)
    seen = set()
    rows: List[Tuple[int, ...]] = []
    for kg in cg:
        for kh in ch:
            pts = tuple(sorted(idx_map[(u, v)] for u in kg for v in kh if (u, v) in idx_map))
            if len(pts) >= 2 and pts not in seen:
                seen.add(pts)
                rows.append(pts)
    M = lil_matrix((len(rows), nv), dtype=float)
    for r, pts in enumerate(rows):
        for p in pts:
            M[r, p] = 1.0
    res = milp(
        c=-np.ones(nv, dtype=float),
        integrality=np.ones(nv, dtype=int),
        bounds=Bounds(np.zeros(nv), np.ones(nv)),
        constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(rows))),
        options={"time_limit": time_limit},
    )
    if res.x is None:
        raise RuntimeError(f"HiGHS returned no solution: status={res.status} {res.message}")
    I = ([(0, 0)] if fix_zero else []) + [allowed[i] for i in range(nv) if res.x[i] > 0.5]
    verify_product_is(AG, AH, I)
    status = "exact" if res.status == 0 else f"lower_bound_tl(status={res.status})"
    return len(I), status, I


def exact_chi_bar_f(A: np.ndarray, cliques: List[Tuple[int, ...]]) -> float:
    n = A.shape[0]
    k = len(cliques)
    M = np.zeros((n, k), dtype=float)
    for j, cl in enumerate(cliques):
        for v in cl:
            M[v, j] = 1.0
    res = linprog(np.ones(k), A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"LP failed for chi_bar_f: {res.message}")
    return float(res.fun)


def lovasz_vartheta_certified(A: np.ndarray) -> Tuple[float, dict]:
    """Primal Lovasz theta SDP solved by CLARABEL with explicit dual-eig receipt."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    psd_con = (X >> 0)
    tr_con = (cp.trace(X) == 1.0)
    eq_cons = [tr_con]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    for i, j in edges:
        eq_cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), [psd_con] + eq_cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    if prob.status != cp.OPTIMAL:
        raise RuntimeError(f"CLARABEL non-optimal for vartheta (n={n}): {prob.status}")

    Xv = np.asarray(X.value, dtype=float)
    Xv = 0.5 * (Xv + Xv.T)
    min_primal_eig = float(np.min(np.linalg.eigvalsh(Xv)))
    Z = np.asarray(psd_con.dual_value, dtype=float)
    Z = 0.5 * (Z + Z.T)
    min_dual_eig = float(np.min(np.linalg.eigvalsh(Z)))
    max_eq_res = abs(float(np.trace(Xv)) - 1.0)
    for i, j in edges:
        max_eq_res = max(max_eq_res, abs(float(Xv[i, j])))

    # Dual problem: min t s.t. t*I + sum_{ij in E} y_ij (e_i e_j^T + e_j e_i^T) - J >> 0
    # Reconstruct directly from dual variable of trace constraint!
    t_dual = float(tr_con.dual_value)
    p_val = float(prob.value)
    gap = abs(t_dual - p_val)
    receipt = {
        "solver": "CLARABEL",
        "status": "optimal",
        "primal": p_val,
        "dual": t_dual,
        "duality_gap": gap,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": max_eq_res,
    }
    return p_val, receipt


def vartheta_exact_ref(name: str, num_val: float) -> float:
    refs = {
        "K2": 1.0,
        "Kbar2": 2.0,
        "Kbar3": 3.0,
        "Kbar4": 4.0,
        "P6": 3.0,
        "P6bar": 2.0,
        "C5": SQRT5,
        "C7": VARTHETA_C7,
        "Cbar7": VARTHETA_CBAR7,
        "C9": VARTHETA_C9,
        "C9bar": 9.0 / VARTHETA_C9,
        "Pet": 4.0,
        "Petbar": 2.5,
        "Paley17": SQRT17,
        "C13": VARTHETA_C13,
        "Cbar13": VARTHETA_CBAR13,
        "Cbar7_u_K1": VARTHETA_CBAR7 + 1.0,
    }
    assert abs(num_val - refs[name]) < 1e-7, (name, num_val, refs[name])
    return refs[name]


# ---------------------------------------------------------------------------
# Exact co-homomorphism poset: G <= H iff homomorphism Gbar -> Hbar
# ---------------------------------------------------------------------------

def verify_cohom(AG: np.ndarray, AH: np.ndarray, f: Sequence[int]) -> bool:
    ng, nh = AG.shape[0], AH.shape[0]
    if len(f) != ng:
        return False
    for u in range(ng):
        if not (0 <= f[u] < nh):
            return False
    for u in range(ng):
        for v in range(u + 1, ng):
            if AG[u, v] == 0:  # edge in Gbar => must map to edge in Hbar
                if f[u] == f[v] or AH[f[u], f[v]] == 1:
                    return False
    return True


def find_cohom(
    AG: np.ndarray, AH: np.ndarray, max_nodes: int = 500_000
) -> Tuple[bool, Optional[List[int]], bool]:
    Gb, Hb = complement(AG), complement(AH)
    ng, nh = Gb.shape[0], Hb.shape[0]
    ag = [set(int(j) for j in range(ng) if Gb[i, j] == 1) for i in range(ng)]
    ah = [set(int(j) for j in range(nh) if Hb[i, j] == 1) for i in range(nh)]
    if any(ag) and not any(ah):
        return False, None, True
    if not any(ag):
        w = [0] * ng
        assert verify_cohom(AG, AH, w)
        return True, w, True

    first = max(range(ng), key=lambda v: len(ag[v]))
    order = [first]
    rem = set(range(ng)) - {first}
    while rem:
        nxt = max(rem, key=lambda v: (len(ag[v] & set(order)), len(ag[v])))
        order.append(nxt)
        rem.remove(nxt)
    pos = {v: i for i, v in enumerate(order)}
    back = [[u for u in ag[order[i]] if pos[u] < i] for i in range(ng)]

    mapping = [-1] * ng
    nodes = 0
    found: Optional[List[int]] = None
    hit_limit = False

    def rec(idx: int) -> bool:
        nonlocal nodes, found, hit_limit
        if idx == ng:
            w = mapping.copy()
            assert verify_cohom(AG, AH, w)
            found = w
            return True
        nodes += 1
        if nodes > max_nodes:
            hit_limit = True
            return True
        v = order[idx]
        bn = back[idx]
        if bn:
            cands = ah[mapping[bn[0]]].copy()
            for u in bn[1:]:
                cands &= ah[mapping[u]]
        else:
            cands = set(range(nh))
        for t in sorted(cands):
            mapping[v] = t
            if rec(idx + 1):
                mapping[v] = -1
                return True
            mapping[v] = -1
        return False

    rec(0)
    if hit_limit and found is None:
        raise RuntimeError(f"find_cohom hit max_nodes={max_nodes} without deciding")
    return found is not None, found, not hit_limit


def find_diverse_cohoms(
    AG: np.ndarray, AH: np.ndarray, max_total: int = 6, max_nodes: int = 120_000
) -> List[List[int]]:
    Gb, Hb = complement(AG), complement(AH)
    ng, nh = Gb.shape[0], Hb.shape[0]
    ag = [set(int(j) for j in range(ng) if Gb[i, j] == 1) for i in range(ng)]
    ah = [set(int(j) for j in range(nh) if Hb[i, j] == 1) for i in range(nh)]
    if not any(ag):
        return [[0] * ng]
    first = max(range(ng), key=lambda v: len(ag[v]))
    order = [first]
    rem = set(range(ng)) - {first}
    while rem:
        nxt = max(rem, key=lambda v: (len(ag[v] & set(order)), len(ag[v])))
        order.append(nxt)
        rem.remove(nxt)
    pos = {v: i for i, v in enumerate(order)}
    back = [[u for u in ag[order[i]] if pos[u] < i] for i in range(ng)]

    rng = np.random.default_rng(20261220)
    seen_profs = set()
    wits: List[List[int]] = []
    for trial in range(10):
        if len(wits) >= max_total:
            break
        perm_H = [int(x) for x in rng.permutation(nh)] if trial > 0 else list(range(nh))
        mapping = [-1] * ng
        nodes = 0
        got = False

        def rec(idx: int) -> bool:
            nonlocal nodes, got
            if idx == ng:
                w = mapping.copy()
                if verify_cohom(AG, AH, w):
                    cnt = Counter(w)
                    sig = tuple(sorted(cnt.values(), reverse=True))
                    if sig not in seen_profs or len(wits) < 2:
                        seen_profs.add(sig)
                        wits.append(w)
                        got = True
                        return True
                return False
            nodes += 1
            if nodes > max_nodes:
                return True
            v = order[idx]
            bn = back[idx]
            if bn:
                cands = ah[mapping[bn[0]]].copy()
                for u in bn[1:]:
                    cands &= ah[mapping[u]]
            else:
                cands = set(range(nh))
            if trial % 2 == 1:
                used = {mapping[order[k]] for k in range(idx)}
                ordered = [t for t in perm_H if t in cands and t in used] + [
                    t for t in perm_H if t in cands and t not in used
                ]
            else:
                ordered = [t for t in perm_H if t in cands]
            for t in ordered:
                mapping[v] = t
                if rec(idx + 1):
                    mapping[v] = -1
                    return True
                mapping[v] = -1
            return False

        rec(0)
        if not got and wits and trial >= 5:
            break
    uniq: List[List[int]] = []
    seen_exact = set()
    for w in wits:
        tw = tuple(w)
        if tw not in seen_exact:
            seen_exact.add(tw)
            uniq.append(w)
    return uniq


def hasse_reduction(
    subset: List[str], cohom_edges: Dict[Tuple[str, str], List[int]]
) -> Tuple[List[List[str]], List[List[str]]]:
    sset = set(subset)
    edges = [(g, h) for (g, h) in cohom_edges if g in sset and h in sset]
    eset = set(edges)
    parent = {x: x for x in subset}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    equiv = []
    for g, h in sorted(edges):
        if (h, g) in eset and g < h:
            equiv.append([g, h])
            rg, rh = find(g), find(h)
            if rg != rh:
                parent[rh] = rg

    groups: Dict[str, List[str]] = {}
    for x in sorted(subset):
        groups.setdefault(find(x), []).append(x)
    rep_label = {r: "=".join(members) for r, members in groups.items()}
    q_edges = {(find(g), find(h)) for g, h in edges if find(g) != find(h)}
    red = []
    for rg, rh in sorted(q_edges, key=lambda p: (rep_label[p[0]], rep_label[p[1]])):
        if any((rg, rm) in q_edges and (rm, rh) in q_edges for rm in groups):
            continue
        red.append([rep_label[rg], rep_label[rh]])
    return red, equiv


# ---------------------------------------------------------------------------
# Scalar log-space LP builder & CLARABEL/HiGHS dual-solver
# ---------------------------------------------------------------------------

def build_log_lp(
    names: List[str],
    inv: Dict[str, dict],
    cohom_edges: Dict[Tuple[str, str], List[int]],
    pair_alpha: Dict[Tuple[str, str], int],
    use_chibarf_ceiling: bool,
    c7_bulge_upper: Optional[float] = None,
    c7_lower: Optional[float] = None,
    cbar7_lower: Optional[float] = None,
    fix_kbar_exact: bool = False,
    pin_to_vartheta: Optional[Sequence[str]] = None,
    add_higher_powers_c7: bool = False,
) -> Tuple[np.ndarray, np.ndarray, List[str]]:
    idx = {nm: i for i, nm in enumerate(names)}
    k = len(names)
    rows: List[np.ndarray] = []
    rhs: List[float] = []
    labels: List[str] = []

    def add_le(coeffs: Dict[str, float], val: float, label: str) -> None:
        r = np.zeros(k, dtype=float)
        for nm, cf in coeffs.items():
            r[idx[nm]] += cf
        rows.append(r)
        rhs.append(float(val))
        labels.append(label)

    # 1. Validity & ceiling
    for nm in names:
        add_le({nm: -1.0}, -math.log(inv[nm]["alpha"]), f"validity:{nm}>={inv[nm]['alpha']}")
        if use_chibarf_ceiling:
            add_le({nm: 1.0}, math.log(inv[nm]["chi_bar_f"]), f"ceiling:{nm}<={inv[nm]['chi_bar_f']:.6f}")
        if fix_kbar_exact and nm.startswith("Kbar"):
            add_le({nm: 1.0}, math.log(inv[nm]["alpha"]), f"norm:{nm}=={inv[nm]['alpha']}")

    # 2. Pair Kronecker closure: phi(G) * phi(H) >= alpha(G boxtimes H)
    for i, gi in enumerate(names):
        for j in range(i, len(names)):
            gj = names[j]
            key = (gi, gj) if (gi, gj) in pair_alpha else (gj, gi)
            a = pair_alpha[key]
            if gi == gj:
                add_le({gi: -2.0}, -math.log(a), f"pair:{gi}^2>={a}")
            else:
                add_le({gi: -1.0, gj: -1.0}, -math.log(a), f"pair:{gi}*{gj}>={a}")

    # 3. Co-homomorphism monotonicity
    for (g, h) in sorted(cohom_edges.keys()):
        if g in idx and h in idx and g != h:
            add_le({g: 1.0, h: -1.0}, 0.0, f"cohom:{g}<={h}")

    # 4. Complement duality anchors (exact)
    for a_nm, b_nm, n_val in (("C7", "Cbar7", 7.0), ("C9", "C9bar", 9.0), ("Pet", "Petbar", 10.0), ("C13", "Cbar13", 13.0)):
        if a_nm in idx and b_nm in idx:
            add_le({a_nm: -1.0, b_nm: -1.0}, -math.log(n_val), f"duality:{a_nm}*{b_nm}>={int(n_val)}")

    # 5. Optional bounds / pins
    if c7_bulge_upper is not None and "C7" in idx:
        add_le({"C7": 1.0}, math.log(c7_bulge_upper), f"bulge:C7<={c7_bulge_upper:.12f}")
    if c7_lower is not None and "C7" in idx:
        add_le({"C7": -1.0}, -math.log(c7_lower), f"lb:C7>={c7_lower:.12f}")
    if cbar7_lower is not None and "Cbar7" in idx:
        add_le({"Cbar7": -1.0}, -math.log(cbar7_lower), f"lb:Cbar7>={cbar7_lower:.12f}")
    if add_higher_powers_c7 and "C7" in idx:
        add_le({"C7": -1.0}, -math.log(33.0) / 3.0, "higher_power:C7>=33^(1/3)")
        add_le({"C7": -1.0}, -math.log(367.0) / 5.0, "higher_power:C7>=367^(1/5)")
    if pin_to_vartheta:
        for nm in pin_to_vartheta:
            if nm in idx:
                lv = math.log(inv[nm]["vartheta"])
                add_le({nm: 1.0}, lv, f"pin_hi:{nm}==vartheta")
                add_le({nm: -1.0}, -lv, f"pin_lo:{nm}==vartheta")

    return np.vstack(rows), np.asarray(rhs, dtype=float), labels


def solve_lp_clarabel_and_highs(
    A_ub: np.ndarray, b_ub: np.ndarray, c: np.ndarray
) -> Tuple[bool, Optional[float], Optional[np.ndarray], Optional[dict]]:
    """Minimize c^T x s.t. A_ub x <= b_ub via CLARABEL (with receipt) and HiGHS."""
    k = len(c)
    r_h = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    xv = cp.Variable(k)
    con = (A_ub @ xv <= b_ub)
    prob = cp.Problem(cp.Minimize(c @ xv), [con])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)

    if not r_h.success:
        return False, None, None, {"highs_status": r_h.message, "clarabel_status": prob.status}

    if prob.status != cp.OPTIMAL:
        raise RuntimeError(f"CLARABEL failed while HiGHS optimal: {prob.status}")

    x_c = np.asarray(xv.value, dtype=float)
    y_c = np.asarray(con.dual_value, dtype=float)
    p_val = float(c @ x_c)
    d_val = float(-b_ub @ y_c)
    max_primal_viol = float(max(0.0, np.max(A_ub @ x_c - b_ub)))
    min_dual_mult = float(np.min(y_c))
    stat_res = float(np.max(np.abs(c + A_ub.T @ y_c)))
    gap = abs(p_val - d_val)
    h_val = float(r_h.fun)
    receipt = {
        "solver": "CLARABEL",
        "status": "optimal",
        "primal": p_val,
        "dual": d_val,
        "duality_gap": gap,
        "min_dual_eig": min_dual_mult,
        "max_eq_residual": max(stat_res, max_primal_viol),
        "stationarity_residual": stat_res,
        "max_primal_violation": max_primal_viol,
        "highs_primal": h_val,
        "abs_diff_clarabel_highs": abs(p_val - h_val),
    }
    return True, p_val, x_c, receipt


def solve_regime(
    names: List[str],
    A_ub: np.ndarray,
    b_ub: np.ndarray,
    labels: List[str],
    focus_coords: Sequence[str] = ("C7", "Cbar7", "C5", "C9", "C13", "Cbar13", "Paley17", "Cbar7_u_K1", "Pet", "Petbar"),
) -> dict:
    k = len(names)
    idx = {nm: i for i, nm in enumerate(names)}
    ok0, _, _, r0 = solve_lp_clarabel_and_highs(A_ub, b_ub, np.zeros(k))
    if not ok0:
        return {"feasible": False, "details": r0}

    intervals: Dict[str, dict] = {}
    receipts: Dict[str, dict] = {}
    named_vertices: Dict[str, dict] = {}
    for nm in focus_coords:
        if nm not in idx:
            continue
        cmin = np.zeros(k); cmin[idx[nm]] = 1.0
        cmax = np.zeros(k); cmax[idx[nm]] = -1.0
        ok_lo, vlo, xlo, rlo = solve_lp_clarabel_and_highs(A_ub, b_ub, cmin)
        ok_hi, vhi, xhi, rhi = solve_lp_clarabel_and_highs(A_ub, b_ub, cmax)
        intervals[nm] = {
            "min_phi": math.exp(vlo) if ok_lo and vlo is not None else None,
            "max_phi": math.exp(-vhi) if ok_hi and vhi is not None else None,
            "min_bounded": ok_lo,
            "max_bounded": ok_hi,
            "clarabel_highs_diff_min": rlo["abs_diff_clarabel_highs"] if ok_lo else None,
            "clarabel_highs_diff_max": rhi["abs_diff_clarabel_highs"] if ok_hi else None,
        }
        if nm in ("C7", "Cbar7") and ok_lo and ok_hi:
            receipts[f"min_{nm}"] = rlo
            receipts[f"max_{nm}"] = rhi
            for tag, xv in ((f"min_{nm}", xlo), (f"max_{nm}", xhi)):
                resid = b_ub - A_ub @ xv
                active = [labels[m] for m in range(len(labels)) if abs(resid[m]) < 1e-6]
                named_vertices[tag] = {
                    "phi": {n2: float(math.exp(xv[idx[n2]])) for n2 in names},
                    "active_constraints": active,
                }

    return {
        "feasible": True,
        "num_variables": k,
        "num_constraints": len(labels),
        "intervals": intervals,
        "clarabel_receipts": receipts,
        "named_vertices": named_vertices,
    }


def solve_additive_cbar7_u_k1_regime(
    names: List[str],
    inv: Dict[str, dict],
    cohom_edges: Dict[Tuple[str, str], List[int]],
    pair_alpha: Dict[Tuple[str, str], int],
    use_chibarf_ceiling: bool,
    pin_others_to_vartheta: bool = False,
) -> dict:
    """
    Exact asymptotic spectrum additivity constraint:
        phi(Cbar7 sqcup K_1) = phi(Cbar7) + 1.
    Since log(exp(x) + 1) is nonlinear, scan/bisect t = phi(Cbar7) with exact
    linear constraints phi(Cbar7) = t, phi(Cbar7_u_K1) = t + 1 solved via CLARABEL & HiGHS.
    """
    pin_list = [nm for nm in names if nm not in ("C7", "Cbar7", "Cbar7_u_K1")] if pin_others_to_vartheta else None
    A_base, b_base, lab_base = build_log_lp(
        names, inv, cohom_edges, pair_alpha,
        use_chibarf_ceiling=use_chibarf_ceiling,
        pin_to_vartheta=pin_list,
    )
    k = len(names)
    idx = {nm: i for i, nm in enumerate(names)}
    i_cb = idx["Cbar7"]
    i_u = idx["Cbar7_u_K1"]
    i_c7 = idx["C7"]

    def eval_at_t(t: float, use_clarabel: bool = True) -> Tuple[bool, Optional[float], Optional[float], Optional[dict], Optional[dict]]:
        extra_A = np.zeros((4, k), dtype=float)
        extra_A[0, i_cb] = 1.0
        extra_A[1, i_cb] = -1.0
        extra_A[2, i_u] = 1.0
        extra_A[3, i_u] = -1.0
        lt = math.log(t)
        lu = math.log(t + 1.0)
        extra_b = np.array([lt, -lt, lu, -lu], dtype=float)
        A = np.vstack([A_base, extra_A])
        b = np.concatenate([b_base, extra_b])
        cmin = np.zeros(k); cmin[i_c7] = 1.0
        cmax = np.zeros(k); cmax[i_c7] = -1.0
        if not use_clarabel:
            r_lo = linprog(cmin, A_ub=A, b_ub=b, bounds=(None, None), method="highs")
            if not r_lo.success:
                return False, None, None, None, None
            r_hi = linprog(cmax, A_ub=A, b_ub=b, bounds=(None, None), method="highs")
            return True, math.exp(float(r_lo.fun)), math.exp(float(-r_hi.fun)), None, None
        ok_lo, vlo, _, rlo = solve_lp_clarabel_and_highs(A, b, cmin)
        if not ok_lo:
            return False, None, None, None, None
        ok_hi, vhi, _, rhi = solve_lp_clarabel_and_highs(A, b, cmax)
        return True, math.exp(vlo), math.exp(-vhi), rlo, rhi

    t_hi_bound = inv["Cbar7"]["chi_bar_f"] if use_chibarf_ceiling else 3.0
    ts = np.linspace(2.0, t_hi_bound, 41)
    best_c7_lo = float("inf")
    best_c7_hi = 0.0
    best_t_lo = float("inf")
    best_t_hi = 0.0
    best_rlo = None
    best_rhi = None
    grid_hits = 0
    for t in ts:
        ok, lo, hi, rlo, rhi = eval_at_t(float(t), use_clarabel=False)
        if not ok:
            continue
        grid_hits += 1
        if t < best_t_lo:
            best_t_lo = float(t)
            _, _, _, best_rlo, best_rhi = eval_at_t(float(t), use_clarabel=True)
        if t > best_t_hi:
            best_t_hi = float(t)
        if lo < best_c7_lo:
            best_c7_lo = lo
            ok_c, _, _, rlo_c, _ = eval_at_t(float(t), use_clarabel=True)
            if ok_c:
                best_rlo = rlo_c
        if hi > best_c7_hi:
            best_c7_hi = hi
            ok_c, _, _, _, rhi_c = eval_at_t(float(t), use_clarabel=True)
            if ok_c:
                best_rhi = rhi_c

    # Refine t_hi boundary by exact HiGHS bisection if below t_hi_bound
    if grid_hits > 0 and best_t_hi < t_hi_bound - 1e-12:
        a_b = best_t_hi
        b_b = min(t_hi_bound, best_t_hi + (t_hi_bound - 2.0) / 40.0)
        for _ in range(40):
            mid = 0.5 * (a_b + b_b)
            ok, _, _, _, _ = eval_at_t(mid, use_clarabel=False)
            if ok:
                a_b = mid
            else:
                b_b = mid
        best_t_hi = a_b
    # Also refine t_lo boundary if above 2.0
    if grid_hits > 0 and best_t_lo > 2.0 + 1e-12:
        a_b = max(2.0, best_t_lo - (t_hi_bound - 2.0) / 40.0)
        b_b = best_t_lo
        for _ in range(40):
            mid = 0.5 * (a_b + b_b)
            ok, _, _, _, _ = eval_at_t(mid, use_clarabel=False)
            if ok:
                b_b = mid
            else:
                a_b = mid
        best_t_lo = b_b

    return {
        "feasible": grid_hits > 0,
        "additivity_constraint": "phi(Cbar7_u_K1) == phi(Cbar7) + 1",
        "pin_others_to_vartheta": pin_others_to_vartheta,
        "use_chibarf_ceiling": use_chibarf_ceiling,
        "grid_points_feasible": grid_hits,
        "intervals": {
            "C7": {"min_phi": best_c7_lo, "max_phi": best_c7_hi},
            "Cbar7": {"min_phi": best_t_lo, "max_phi": best_t_hi},
            "Cbar7_u_K1": {"min_phi": best_t_lo + 1.0, "max_phi": best_t_hi + 1.0},
        },
        "clarabel_receipts": {"min_C7": best_rlo, "max_C7": best_rhi},
    }


# ---------------------------------------------------------------------------
# Minimal-pyramid corner verification on EXTENDED_15
# ---------------------------------------------------------------------------

def verify_pyramid_corner_family(
    names: List[str],
    graphs: Dict[str, np.ndarray],
    cliques: Dict[str, List[Tuple[int, ...]]],
    cohom_edges: Dict[Tuple[str, str], List[int]],
    pair_alpha: Dict[Tuple[str, str], int],
    inv: Dict[str, dict],
    phi_map: Dict[str, float],
) -> dict:
    c_map = {nm: 1.0 / phi_map[nm] for nm in names}
    max_val_ex = max(c_map[nm] * inv[nm]["alpha"] - 1.0 for nm in names)
    max_kron_ex = -1.0
    for i, gi in enumerate(names):
        for j in range(i, len(names)):
            gj = names[j]
            key = (gi, gj) if (gi, gj) in pair_alpha else (gj, gi)
            max_kron_ex = max(max_kron_ex, c_map[gi] * c_map[gj] * pair_alpha[key] - 1.0)
    max_pb_unif_ex = -1.0
    clique_pb_checked = 0
    clique_pb_ok = True
    for (g, h), f in cohom_edges.items():
        if g not in c_map or h not in c_map or g == h:
            continue
        max_pb_unif_ex = max(max_pb_unif_ex, c_map[h] - c_map[g])
        Ag = graphs[g]
        for K in cliques[h]:
            Kset = set(K)
            pre = [u for u in range(Ag.shape[0]) if f[u] in Kset]
            for a_i in range(len(pre)):
                for b_i in range(a_i + 1, len(pre)):
                    if Ag[pre[a_i], pre[b_i]] != 1:
                        clique_pb_ok = False
            clique_pb_checked += 1
    return {
        "max_validity_excess": float(max_val_ex),
        "max_kron_pair_excess": float(max_kron_ex),
        "max_pullback_uniform_excess": float(max_pb_unif_ex),
        "clique_pullbacks_checked": clique_pb_checked,
        "all_clique_pullbacks_valid": clique_pb_ok,
        "all_pair_axioms_satisfied": bool(
            max_val_ex <= 1e-9 and max_kron_ex <= 1e-9 and max_pb_unif_ex <= 1e-9 and clique_pb_ok
        ),
    }


# ---------------------------------------------------------------------------
# Extended p2_w18 cross-graph pinches & weighted Lovasz theta
# ---------------------------------------------------------------------------

def weighted_theta_clarabel(A_bar: np.ndarray, w: Sequence[float], tol: float = 1e-9) -> Tuple[float, dict]:
    """
    Computes vartheta(A_bar, w) = max_{b in TH(A_bar)} w^T b.
    For I in I(C_7 x H), pass A_bar = complement(H) and w = m_I.
    """
    w_arr = np.asarray(w, dtype=float)
    supp = [i for i, val in enumerate(w_arr) if val > 0]
    if not supp:
        return 0.0, {"solver": "exact_trivial", "duality_gap": 0.0}
    As = A_bar[np.ix_(supp, supp)]
    ws = w_arr[supp]
    k = len(supp)
    if As.sum() == 0:
        val = float(ws.sum())
        return val, {"solver": "exact_indset", "duality_gap": 0.0}
    if As.sum() == k * (k - 1):
        val = float(ws.max())
        return val, {"solver": "exact_clique", "duality_gap": 0.0}

    sw = np.sqrt(ws)
    W = np.outer(sw, sw)
    X = cp.Variable((k, k), symmetric=True)
    psd_con = (X >> 0)
    tr_con = (cp.trace(X) == 1.0)
    eq_cons = [tr_con]
    edges = [(i, j) for i in range(k) for j in range(i + 1, k) if As[i, j] == 1]
    for i, j in edges:
        eq_cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), [psd_con] + eq_cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    if prob.status != cp.OPTIMAL:
        raise RuntimeError(f"CLARABEL failed in weighted_theta: {prob.status}")

    Xv = np.asarray(X.value, dtype=float)
    Xv = 0.5 * (Xv + Xv.T)
    Z = np.asarray(psd_con.dual_value, dtype=float)
    Z = 0.5 * (Z + Z.T)
    p_val = float(prob.value)
    d_val = float(tr_con.dual_value)
    max_eq = abs(float(np.trace(Xv)) - 1.0)
    for i, j in edges:
        max_eq = max(max_eq, abs(float(Xv[i, j])))
    return p_val, {
        "solver": "CLARABEL",
        "status": "optimal",
        "primal": p_val,
        "dual": d_val,
        "duality_gap": abs(p_val - d_val),
        "min_dual_eig": float(np.min(np.linalg.eigvalsh(Z))),
        "max_eq_residual": max_eq,
    }


def max_fiber_pullback_TH(AH: np.ndarray, weights: np.ndarray) -> float:
    """max_{b in TH(Hbar)} w^T b = vartheta(Hbar, w)."""
    val, _ = weighted_theta_clarabel(complement(AH), weights)
    return val


def check_paley17_no_induced_c7(P: np.ndarray) -> dict:
    """Exhaustive proof that Paley(17) has no induced C_7 (hence no induced Cbar_7)."""
    nbr = [set(int(j) for j in range(17) if P[i, j] == 1) for i in range(17)]
    # By affine transitivity on directed edges of Paley(17), fix (v0, v1) = (0, 1).
    found = None
    nodes = 0
    for v2 in nbr[1]:
        if v2 in (0, 1) or P[0, v2]:
            continue
        for v3 in nbr[v2]:
            if v3 in (0, 1, v2) or P[0, v3] or P[1, v3]:
                continue
            for v4 in nbr[v3]:
                if v4 in (0, 1, v2, v3) or P[0, v4] or P[1, v4] or P[v2, v4]:
                    continue
                for v5 in nbr[v4]:
                    if v5 in (0, 1, v2, v3, v4) or P[0, v5] or P[1, v5] or P[v2, v5] or P[v3, v5]:
                        continue
                    nodes += 1
                    for v6 in nbr[v5] & nbr[0]:
                        if v6 in (0, 1, v2, v3, v4, v5) or P[1, v6] or P[v2, v6] or P[v3, v6] or P[v4, v6]:
                            continue
                        found = [0, 1, v2, v3, v4, v5, v6]
                        break
                    if found:
                        break
                if found:
                    break
            if found:
                break
        if found:
            break
    P3 = P[np.ix_([(3 * i) % 17 for i in range(17)], [(3 * i) % 17 for i in range(17)])]
    self_comp_ok = bool(np.array_equal(P3, complement(P)))
    return {
        "has_induced_C7": found is not None,
        "has_induced_Cbar7": found is not None,
        "self_complementary_via_times_3_mod_17": self_comp_ok,
        "leaf_checks_on_fixed_edge_0_1": nodes,
        "witness": found,
    }


def find_paley17_c5_pendant_pinch(C7: np.ndarray, P: np.ndarray) -> dict:
    """
    Find an exact induced C_5 + pendant subgraph inside Pb = complement(Paley17),
    construct a verified size-7 IS in C_7 x Paley(17) with weights [2,1,1,1,1,1],
    and certify vartheta(Pb, m_I) = 1 + sqrt(5) via CLARABEL.
    """
    Pb = complement(P)
    # Find induced C5 containing 0 in Pb
    c5s = []
    for v1, v2, v3, v4 in itertools.permutations(range(1, 17), 4):
        if v1 > v4:
            continue
        if Pb[0, v1] and Pb[v1, v2] and Pb[v2, v3] and Pb[v3, v4] and Pb[v4, 0]:
            if not (Pb[0, v2] or Pb[0, v3] or Pb[v1, v3] or Pb[v1, v4] or Pb[v2, v4]):
                c5s.append((0, v1, v2, v3, v4))
    sub_pb = None
    for cyc in c5s:
        cset = set(cyc)
        for w in range(17):
            if w in cset:
                continue
            nbrs = [u for u in cyc if Pb[w, u]]
            if len(nbrs) == 1:
                k = cyc.index(nbrs[0])
                sub_pb = list(cyc[k:]) + list(cyc[:k]) + [w]
                break
        if sub_pb:
            break
    assert sub_pb is not None
    As_pb = Pb[np.ix_(sub_pb, sub_pb)]
    assert int(As_pb.sum() // 2) == 6 and sorted(As_pb.sum(axis=1).tolist()) == [1, 2, 2, 2, 2, 3]
    As_p = P[np.ix_(sub_pb, sub_pb)]

    # Build C7 independent sets of sizes 1, 2 with bitwise-OR closed neighborhoods!
    c7_is: List[Tuple[int, ...]] = []

    def gen(s: int, cur: List[int], blk: int) -> None:
        if len(cur) in (1, 2):
            c7_is.append(tuple(cur))
        if len(cur) == 2:
            return
        for v in range(s, 7):
            if not (blk & (1 << v)):
                nb = (1 << v) | (1 << ((v - 1) % 7)) | (1 << ((v + 1) % 7))
                gen(v + 1, cur + [v], blk | nb)

    gen(0, [], 0)
    masks = []
    closed = []
    for s in c7_is:
        m = 0
        cm = 0
        for v in s:
            m |= (1 << v)
            cm |= (1 << v) | (1 << ((v - 1) % 7)) | (1 << ((v + 1) % 7))
        masks.append(m)
        closed.append(cm)

    chosen = [-1] * 6

    def rec(pos: int) -> bool:
        if pos == 6:
            return True
        want = 2 if pos == 0 else 1
        for idx_s, S in enumerate(c7_is):
            if len(S) != want:
                continue
            if pos == 0 and S[0] != 0:
                continue
            ok = True
            for prev in range(pos):
                if As_p[pos, prev] and (masks[idx_s] & closed[chosen[prev]]) != 0:
                    ok = False
                    break
            if ok:
                chosen[pos] = idx_s
                if rec(pos + 1):
                    return True
                chosen[pos] = -1
        return False

    assert rec(0), "Failed to realize C5+pendant [2,1,1,1,1,1] in C7 x Paley(17)"
    pairs = sorted((u, sub_pb[pos]) for pos in range(6) for u in c7_is[chosen[pos]])
    verify_product_is(C7, P, pairs)
    m = [0] * 17
    for _, v in pairs:
        m[v] += 1
    tv, rcpt = weighted_theta_clarabel(Pb, m)
    assert abs(tv - (1.0 + SQRT5)) < 1e-7
    return {
        "subgraph_vertices_in_comp_Paley17": sub_pb,
        "degrees_in_comp_Paley17": As_pb.sum(axis=1).tolist(),
        "weights_on_subgraph": [2, 1, 1, 1, 1, 1],
        "verified_IS_in_C7_x_Paley17": [list(p) for p in pairs],
        "vartheta_comp_Paley17_m": tv,
        "exact_1_plus_sqrt5": 1.0 + SQRT5,
        "abs_diff": abs(tv - (1.0 + SQRT5)),
        "gap_vs_Theta_LB_325884": tv - THETA_C7_CERT_LB,
        "gap_vs_vartheta_C7": tv - VARTHETA_C7,
        "clarabel_receipt": rcpt,
    }


def sample_cross_graph_pinches(
    name: str, C7: np.ndarray, H: np.ndarray, n_trials: int, seed: int
) -> dict:
    Hb = complement(H)
    nh = H.shape[0]
    rng = np.random.default_rng(seed)
    N = 7 * nh
    nbr_mask = [0] * N
    for u1 in range(7):
        for v1 in range(nh):
            i1 = u1 * nh + v1
            mk = 0
            for u2 in range(7):
                if u1 != u2 and C7[u1, u2] == 0:
                    continue
                for v2 in range(nh):
                    if v1 != v2 and H[v1, v2] == 0:
                        continue
                    i2 = u2 * nh + v2
                    if i1 != i2:
                        mk |= (1 << i2)
            nbr_mask[i1] = mk
    cand0 = [i for i in range(N) if i != 0 and not (nbr_mask[0] & (1 << i))]
    seen_m = set()
    best_tv = -1.0
    best_m: List[int] = []
    best_I: List[Tuple[int, int]] = []
    best_rcpt: Optional[dict] = None
    above_1p_sqrt5 = 0
    for _ in range(n_trials):
        perm = rng.permutation(cand0)
        used = 1
        blocked = nbr_mask[0] | 1
        for i in perm:
            ii = int(i)
            if not (blocked & (1 << ii)):
                used |= (1 << ii)
                blocked |= nbr_mask[ii] | (1 << ii)
        m = [0] * nh
        tmp = used
        while tmp:
            b = tmp & -tmp
            idx_v = b.bit_length() - 1
            m[idx_v % nh] += 1
            tmp ^= b
        tm = tuple(m)
        if tm in seen_m:
            continue
        seen_m.add(tm)
        tv, rcpt = weighted_theta_clarabel(Hb, m)
        assert tv <= VARTHETA_C7 + 1e-6, (name, tv)
        if tv > (1.0 + SQRT5) + 1e-5:
            above_1p_sqrt5 += 1
        if tv > best_tv:
            best_tv = tv
            best_m = m
            best_rcpt = rcpt
            pairs = []
            tmp = used
            while tmp:
                b = tmp & -tmp
                idx_v = b.bit_length() - 1
                pairs.append((idx_v // nh, idx_v % nh))
                tmp ^= b
            best_I = pairs
    verify_product_is(C7, H, best_I)
    return {
        "graph": name,
        "unique_maximal_m_sampled": len(seen_m),
        "n_trials": n_trials,
        "max_vartheta_Hbar_m": best_tv,
        "best_IS_size": len(best_I),
        "best_m": best_m,
        "best_m_nonzero": [[i, best_m[i]] for i in range(nh) if best_m[i] > 0],
        "count_above_1_plus_sqrt5": above_1p_sqrt5,
        "gap_vs_Theta_LB_325884": best_tv - THETA_C7_CERT_LB,
        "gap_vs_vartheta_C7": best_tv - VARTHETA_C7,
        "clarabel_receipt": best_rcpt,
    }


def main() -> None:
    t0 = time.monotonic()
    out_dir = Path(__file__).resolve().parent
    graphs = build_graphs()
    all_names = list(graphs.keys())

    # 1. Exact graph invariants + maximal cliques
    inv: Dict[str, dict] = {}
    cliques: Dict[str, List[Tuple[int, ...]]] = {}
    theta_receipts: Dict[str, dict] = {}
    for nm in all_names:
        A = graphs[nm]
        cliques[nm] = all_maximal_cliques(A)
        a_val, a_wit = exact_alpha_single(A, fix_zero=is_vt(nm))
        w_val, _ = exact_alpha_single(complement(A), fix_zero=is_vt(nm))
        cb_f = exact_chi_bar_f(A, cliques[nm])
        th_num, th_rcpt = lovasz_vartheta_certified(A)
        th_exact = vartheta_exact_ref(nm, th_num)
        theta_receipts[nm] = th_rcpt
        inv[nm] = {
            "n": int(A.shape[0]),
            "m_edges": int(np.sum(A) // 2),
            "alpha": int(a_val),
            "alpha_witness": a_wit,
            "omega": int(w_val),
            "chi_bar_f": float(cb_f),
            "vartheta_clarabel": float(th_num),
            "vartheta": float(th_exact),
            "num_maximal_cliques": len(cliques[nm]),
            "vertex_transitive": is_vt(nm),
        }

    # Verify exact Cbar7_u_K1 non-edge proof: Cbar7_u_K1 </<= C7
    # 2. Exact co-homomorphism poset across all 17 graphs
    cohom_edges: Dict[Tuple[str, str], List[int]] = {}
    cohom_nonexist: List[dict] = []
    for g in all_names:
        for h in all_names:
            if g == h:
                continue
            if inv[g]["alpha"] > inv[h]["alpha"]:
                cohom_nonexist.append({"pair": f"{g}<={h}", "reason": "alpha"})
                continue
            if inv[g]["chi_bar_f"] > inv[h]["chi_bar_f"] + 1e-8:
                cohom_nonexist.append({"pair": f"{g}<={h}", "reason": "chi_bar_f"})
                continue
            if inv[g]["vartheta"] > inv[h]["vartheta"] + 1e-7:
                cohom_nonexist.append({"pair": f"{g}<={h}", "reason": "vartheta"})
                continue
            exists, wit, exh = find_cohom(graphs[g], graphs[h], max_nodes=500_000)
            if exists:
                assert wit is not None and verify_cohom(graphs[g], graphs[h], wit)
                cohom_edges[(g, h)] = wit
            else:
                assert exh
                cohom_nonexist.append({"pair": f"{g}<={h}", "reason": "exhaustive_search"})

    core7_hasse, core7_equiv = hasse_reduction(CORE_7, cohom_edges)
    ext11_hasse, ext11_equiv = hasse_reduction(EXTENDED_11, cohom_edges)
    ext15_hasse, ext15_equiv = hasse_reduction(EXTENDED_15, cohom_edges)
    ext17_hasse, ext17_equiv = hasse_reduction(EXTENDED_17, cohom_edges)

    # 3. Exact pairwise strong-product alpha(G x H) for all pairs in EXTENDED_17
    pair_alpha: Dict[Tuple[str, str], int] = {}
    pair_details: Dict[str, dict] = {}

    # Pre-verify explicit C13^2 = 39 linear coset code {(x, 2x + c mod 13) : c in {0,4,8}}
    c13_39_pts = [(x, (2 * x + c) % 13) for x in range(13) for c in (0, 4, 8)]
    verify_product_is(graphs["C13"], graphs["C13"], c13_39_pts)

    # Pre-verify explicit Paley17^2 = 17 twisted-diagonal code {(x, 3x mod 17)}
    # (since x -> 3x mod 17 is the self-complementary isomorphism Paley17 -> comp(Paley17))
    p17_17_pts = [(x, (3 * x) % 17) for x in range(17)]
    verify_product_is(graphs["Paley17"], graphs["Paley17"], p17_17_pts)

    # Pre-verify explicit C13 x Cbar13 = 13 diagonal code
    c13_cb13_pts = [(x, x) for x in range(13)]
    verify_product_is(graphs["C13"], graphs["Cbar13"], c13_cb13_pts)

    def get_alpha_pair(gi: str, gj: str) -> Tuple[int, str]:
        if gi == "K2":
            return inv[gj]["alpha"], "exact_identity:K2_clique"
        if gj == "K2":
            return inv[gi]["alpha"], "exact_identity:K2_clique"
        if gi.startswith("Kbar"):
            return inv[gi]["alpha"] * inv[gj]["alpha"], "exact_identity:Kbar_m"
        if gj.startswith("Kbar"):
            return inv[gj]["alpha"] * inv[gi]["alpha"], "exact_identity:Kbar_m"
        if gi == "P6":
            return 3 * inv[gj]["alpha"], "exact_identity:P6_equiv_Kbar3"
        if gj == "P6":
            return 3 * inv[gi]["alpha"], "exact_identity:P6_equiv_Kbar3"
        if gi == "P6bar":
            return 2 * inv[gj]["alpha"], "exact_identity:P6bar_equiv_Kbar2"
        if gj == "P6bar":
            return 2 * inv[gi]["alpha"], "exact_identity:P6bar_equiv_Kbar2"
        if gi == "Cbar7_u_K1" and gj == "Cbar7_u_K1":
            a_cb, _ = get_alpha_pair("Cbar7", "Cbar7")
            return a_cb + 2 * inv["Cbar7"]["alpha"] + 1, "exact_identity:disjoint_union_both"
        if gi == "Cbar7_u_K1":
            a_cb, st = get_alpha_pair("Cbar7", gj)
            return a_cb + inv[gj]["alpha"], f"exact_identity:disjoint_union({st})"
        if gj == "Cbar7_u_K1":
            a_cb, st = get_alpha_pair(gi, "Cbar7")
            return a_cb + inv[gi]["alpha"], f"exact_identity:disjoint_union({st})"
        if (gi, gj) == ("Paley17", "Paley17"):
            return 17, "exact_self_comp_diag_eq_vartheta2"
        if {gi, gj} == {"C13", "Cbar13"}:
            return 13, "exact_comp_diag_eq_vartheta_prod"
        if (gi, gj) == ("C13", "C13"):
            return 39, "exact_hales_witness_verified_39"
        if (gi, gj) in pair_alpha:
            return pair_alpha[(gi, gj)], pair_details[f"{gi} x {gj}"]["method"]
        if (gj, gi) in pair_alpha:
            return pair_alpha[(gj, gi)], pair_details[f"{gj} x {gi}"]["method"]

        vt = is_vt(gi) and is_vt(gj)
        # Keep runtime brisk while solving all key pairs to exact optimality
        tl = 25.0 if "Paley17" in (gi, gj) and ("Pet" in (gi, gj) or "C13" in (gi, gj)) else 15.0
        val, st, _ = exact_alpha_product_clique(
            graphs[gi], graphs[gj], cliques[gi], cliques[gj], fix_zero=vt, time_limit=tl
        )
        assert val >= inv[gi]["alpha"] * inv[gj]["alpha"]
        assert val <= inv[gi]["vartheta"] * inv[gj]["vartheta"] + 1e-6
        return val, f"highs_clique_milp:{st}"

    # Solve non-Cbar7_u_K1 pairs first so disjoint union reuses cached values
    ordered_names = [nm for nm in EXTENDED_17 if nm != "Cbar7_u_K1"] + ["Cbar7_u_K1"]
    for i, gi in enumerate(ordered_names):
        for j in range(i, len(ordered_names)):
            gj = ordered_names[j]
            val, method = get_alpha_pair(gi, gj)
            pair_alpha[(gi, gj)] = int(val)
            pair_details[f"{gi} x {gj}"] = {
                "alpha": int(val),
                "alpha_trivial": int(inv[gi]["alpha"] * inv[gj]["alpha"]),
                "superadditive_gain": int(val - inv[gi]["alpha"] * inv[gj]["alpha"]),
                "vartheta_product": float(inv[gi]["vartheta"] * inv[gj]["vartheta"]),
                "method": method,
            }

    # 4. Solve LP regimes via CLARABEL & HiGHS
    regimes: Dict[str, dict] = {}
    configs = [
        ("core7_with_chibarf_ceiling", CORE_7, True, None, None, None, False, None, False),
        ("extended11_with_chibarf_ceiling", EXTENDED_11, True, None, None, None, False, None, False),
        ("extended15_bare_no_ceiling", EXTENDED_15, False, None, None, None, False, None, False),
        ("extended15_with_chibarf_ceiling", EXTENDED_15, True, None, None, None, False, None, False),
        ("extended15_bulge_all_below_vartheta", EXTENDED_15, True, VARTHETA_C7 - 1e-6, None, VARTHETA_CBAR7 + 1e-6, False, None, False),
        ("extended15_bulge_corridor", EXTENDED_15, True, VARTHETA_C7 - 1e-6, THETA_C7_CERT_LB, VARTHETA_CBAR7 + 1e-6, False, None, False),
        (
            "extended15_others_pinned_to_vartheta",
            EXTENDED_15,
            True,
            None,
            None,
            None,
            False,
            [nm for nm in EXTENDED_15 if nm not in ("C7", "Cbar7")],
            False,
        ),
        (
            "extended15_with_higher_powers_c7_3_and_5",
            EXTENDED_15,
            True,
            None,
            None,
            None,
            False,
            None,
            True,
        ),
        (
            "extended15_with_cert_theta_lb_325884",
            EXTENDED_15,
            True,
            None,
            THETA_C7_CERT_LB,
            None,
            False,
            None,
            False,
        ),
        ("extended17_with_chibarf_ceiling", EXTENDED_17, True, None, None, None, True, None, False),
    ]
    for cfg_name, nm_list, use_ceil, c7_ub, c7_lb, cbar7_lb, fix_kb, pin_list, add_hp in configs:
        A_ub, b_ub, labels = build_log_lp(
            nm_list, inv, cohom_edges, pair_alpha,
            use_chibarf_ceiling=use_ceil,
            c7_bulge_upper=c7_ub,
            c7_lower=c7_lb,
            cbar7_lower=cbar7_lb,
            fix_kbar_exact=fix_kb,
            pin_to_vartheta=pin_list,
            add_higher_powers_c7=add_hp,
        )
        regimes[cfg_name] = solve_regime(nm_list, A_ub, b_ub, labels)

    # Exact additivity regimes: phi(Cbar7_u_K1) == phi(Cbar7) + 1
    regimes["extended15_with_additivity_chibarf_ceiling"] = solve_additive_cbar7_u_k1_regime(
        EXTENDED_15, inv, cohom_edges, pair_alpha, use_chibarf_ceiling=True, pin_others_to_vartheta=False
    )
    regimes["extended15_pinned_except_cbar7_family_with_additivity"] = solve_additive_cbar7_u_k1_regime(
        EXTENDED_15, inv, cohom_edges, pair_alpha, use_chibarf_ceiling=True, pin_others_to_vartheta=True
    )

    # Check exact vartheta vector feasibility inside EXTENDED_15
    A_15, b_15, lab_15 = build_log_lp(EXTENDED_15, inv, cohom_edges, pair_alpha, use_chibarf_ceiling=True)
    x_theta_15 = np.array([math.log(inv[nm]["vartheta"]) for nm in EXTENDED_15])
    slacks_15 = b_15 - A_15 @ x_theta_15
    theta_audit_15 = {
        "feasible": bool(np.min(slacks_15) >= -1e-9),
        "min_slack": float(np.min(slacks_15)),
        "active_constraints": [lab_15[i] for i in range(len(lab_15)) if abs(slacks_15[i]) < 1e-6],
    }

    # 5. Minimal-pyramid corner verification at min_C7 and max_Cbar7 of EXTENDED_15
    min_c7_phi = regimes["extended15_with_chibarf_ceiling"]["named_vertices"]["min_C7"]["phi"]
    pyramid_min_c7_ext15 = verify_pyramid_corner_family(
        EXTENDED_15, graphs, cliques, cohom_edges, pair_alpha, inv, min_c7_phi
    )
    corr_c7_phi = regimes["extended15_bulge_corridor"]["named_vertices"]["min_C7"]["phi"]
    pyramid_corridor_ext15 = verify_pyramid_corner_family(
        EXTENDED_15, graphs, cliques, cohom_edges, pair_alpha, inv, corr_c7_phi
    )

    # 6. Extended p2_w18 cross-graph pinches on the 4 new graphs
    paley17_no_c7 = check_paley17_no_induced_c7(graphs["Paley17"])
    paley17_c5_pendant = find_paley17_c5_pendant_pinch(graphs["C7"], graphs["Paley17"])
    sample_paley17 = sample_cross_graph_pinches("Paley17", graphs["C7"], graphs["Paley17"], n_trials=400, seed=101)
    sample_c13 = sample_cross_graph_pinches("C13", graphs["C7"], graphs["C13"], n_trials=250, seed=102)
    sample_cbar13 = sample_cross_graph_pinches("Cbar13", graphs["C7"], graphs["Cbar13"], n_trials=150, seed=103)

    # Exact Cbar7_u_K1 pinch against TH(C7 + K1)
    cbar7_u_k1_pinch_val, cbar7_u_k1_pinch_rcpt = weighted_theta_clarabel(
        complement(graphs["Cbar7_u_K1"]), [1, 1, 1, 1, 1, 1, 1, 3]
    )
    cbar7_u_k1_pinch = {
        "m_diag_plus_K1": [1, 1, 1, 1, 1, 1, 1, 3],
        "vartheta_comp_Cbar7_u_K1": cbar7_u_k1_pinch_val,
        "exact_vartheta_C7": VARTHETA_C7,
        "abs_diff": abs(cbar7_u_k1_pinch_val - VARTHETA_C7),
        "c_at_325884_times_vartheta_C7": VARTHETA_C7 / THETA_C7_CERT_LB,
        "clarabel_receipt": cbar7_u_k1_pinch_rcpt,
        "note": (
            "Since C7 x (Cbar7 sqcup K1) = (C7 x Cbar7) sqcup (C7 x K1), every maximal "
            "fiber vector is (m_1, 3) with m_1 in the 8 maximal orbits of C7 x Cbar7. "
            "In TH(C7 + K1), max <(m_1, 3), b> = max(vartheta(C7, m_1), 3), hitting "
            "vartheta(C7) = 3.3176672074 on the diagonal orbit (so c * vartheta(C7) = "
            "1.018051558 > 1 at c = 1/3.2588400662)."
        ),
    }

    # Non-uniform TH(Hbar) pullback amplification check on new co-homomorphism edges
    new_pullbacks = []
    for (g, h) in sorted(cohom_edges.keys()):
        if g not in EXTENDED_15 or h not in EXTENDED_15 or g == h:
            continue
        if g not in NEW_4 and h not in NEW_4:
            continue
        if not is_vt(g):
            continue
        ng = inv[g]["n"]
        nh = inv[h]["n"]
        if ng == nh:
            continue
        wits = find_diverse_cohoms(graphs[g], graphs[h], max_total=4, max_nodes=80_000)
        cg_th = 1.0 / inv[g]["vartheta"]
        ch_th = 1.0 / inv[h]["vartheta"]
        for w in wits:
            cnt = Counter(w)
            prof = tuple(sorted((cnt.get(j, 0) for j in range(nh)), reverse=True))
            if len(set(prof)) == 1:
                continue
            weights = np.array([cnt.get(j, 0) / ng for j in range(nh)], dtype=float)
            th_max = max_fiber_pullback_TH(graphs[h], weights)
            new_pullbacks.append({
                "G": g,
                "H": h,
                "fiber_profile_sorted": list(prof),
                "c_G_TH": cg_th,
                "c_H_TH": ch_th,
                "max_avg_TH_Hbar": th_max,
                "beats_c_H_TH": bool(th_max > ch_th + 1e-7),
                "beats_c_G_TH": bool(th_max > cg_th + 1e-7),
            })
    new_pullbacks.sort(key=lambda r: r["max_avg_TH_Hbar"] - r["c_G_TH"], reverse=True)

    # Global worst-case CLARABEL receipt summary across all SDP and LP solves
    all_rcpts = list(theta_receipts.values())
    for reg in regimes.values():
        for r in (reg.get("clarabel_receipts") or {}).values():
            if isinstance(r, dict) and r.get("solver") == "CLARABEL":
                all_rcpts.append(r)
    for r in (paley17_c5_pendant["clarabel_receipt"], sample_paley17["clarabel_receipt"], sample_c13["clarabel_receipt"], sample_cbar13["clarabel_receipt"], cbar7_u_k1_pinch_rcpt):
        if isinstance(r, dict) and r.get("solver") == "CLARABEL":
            all_rcpts.append(r)
    solver_receipt = {
        "solver": "CLARABEL",
        "status": "optimal",
        "num_certified_solves": len(all_rcpts),
        "min_dual_eig": float(min(r.get("min_dual_eig", 0.0) for r in all_rcpts)),
        "max_eq_residual": float(max(r.get("max_eq_residual", 0.0) for r in all_rcpts)),
        "duality_gap": float(max(r.get("duality_gap", 0.0) for r in all_rcpts)),
        "max_clarabel_highs_diff": float(
            max((r.get("abs_diff_clarabel_highs", 0.0) for r in all_rcpts), default=0.0)
        ),
    }

    elapsed = time.monotonic() - t0

    ext15_edges = {
        f"{g}<={h}": wit for (g, h), wit in sorted(cohom_edges.items())
        if g in EXTENDED_15 and h in EXTENDED_15
    }
    new_edges_only = {
        f"{g}<={h}": wit for (g, h), wit in sorted(cohom_edges.items())
        if g in EXTENDED_15 and h in EXTENDED_15 and (g in NEW_4 or h in NEW_4)
    }

    output = {
        "agent": "r2_p2_w10",
        "pod": "pod2_vrana",
        "task": "Paley(17), C_13, Cbar_13, and (Cbar_7 sqcup K_1) exact Vrana poset-pinch extension of p2_w17/p2_w18",
        "runtime_seconds": round(elapsed, 4),
        "solver_receipt": solver_receipt,
        "graph_invariants": inv,
        "vartheta_clarabel_receipts": theta_receipts,
        "poset": {
            "core7_hasse": core7_hasse,
            "core7_equiv": core7_equiv,
            "ext11_hasse": ext11_hasse,
            "ext11_equiv": ext11_equiv,
            "ext15_num_nodes": len(EXTENDED_15),
            "ext15_num_cohom_edges": len(ext15_edges),
            "ext15_hasse": ext15_hasse,
            "ext15_equiv": ext15_equiv,
            "ext17_hasse": ext17_hasse,
            "ext17_equiv": ext17_equiv,
            "new_cohom_edges_count": len(new_edges_only),
            "new_cohom_witnesses": new_edges_only,
            "key_non_edges": [
                x for x in cohom_nonexist
                if any(nm in x["pair"] for nm in NEW_4) and x["reason"] == "exhaustive_search"
            ],
            "cbar7_u_k1_not_le_c7_proof": (
                "Cbar7_u_K1 <= C7 iff homomorphism W_8 = (C_7 + K_1) -> Cbar_7. "
                "The apex K_1 must map to some v in V(Cbar_7), forcing C_7 to map into "
                "N_{Cbar_7}(v) which is isomorphic to P_4 (bipartite). Impossible since C_7 is odd."
            ),
        },
        "exact_pair_strong_product_alpha_new": {
            k: v for k, v in sorted(pair_details.items())
            if any(nm in k for nm in NEW_4)
        },
        "theta_audit_extended15": theta_audit_15,
        "lp_regimes": regimes,
        "pyramid_corner_verifications": {
            "ext15_min_C7": pyramid_min_c7_ext15,
            "ext15_corridor_min_C7": pyramid_corridor_ext15,
        },
        "cross_graph_pinches_new": {
            "Paley17_no_induced_C7_or_Cbar7": paley17_no_c7,
            "Paley17_exact_C5_pendant_pinch": paley17_c5_pendant,
            "Paley17_sampling": sample_paley17,
            "C13_sampling": sample_c13,
            "Cbar13_sampling": sample_cbar13,
            "Cbar13_exact_proof": (
                "alpha(C_7 x Cbar_13) = 6 < 13, so every IS I has proper support in C_13 "
                "(a linear forest, hence perfect). Therefore vartheta(C_13, m_I) = "
                "alpha_w(C_13, m_I) = max_{S in I(C_13)} sum_{v in S} m_I(v). Since every "
                "S in I(C_13) is a clique in Cbar_13, the C_7-projections form an IS of C_7, "
                "giving sum_{v in S} m_I(v) <= alpha(C_7) = 3. Hence max_I vartheta(C_13, m_I) = 3 exactly."
            ),
            "Cbar7_u_K1_exact_pinch": cbar7_u_k1_pinch,
        },
        "nonuniform_pullback_amplification_new": {
            "num_profiles_tested": len(new_pullbacks),
            "any_beats_c_H_TH": any(r["beats_c_H_TH"] for r in new_pullbacks),
            "any_beats_c_G_TH": any(r["beats_c_G_TH"] for r in new_pullbacks),
            "top_findings": new_pullbacks[:12],
        },
        "interval_comparison_summary": {
            nm: {
                "C7": regimes[nm]["intervals"]["C7"],
                "Cbar7": regimes[nm]["intervals"]["Cbar7"],
            }
            for nm in (
                "core7_with_chibarf_ceiling",
                "extended11_with_chibarf_ceiling",
                "extended15_bare_no_ceiling",
                "extended15_with_chibarf_ceiling",
                "extended15_with_additivity_chibarf_ceiling",
                "extended15_others_pinned_to_vartheta",
                "extended15_pinned_except_cbar7_family_with_additivity",
                "extended15_with_higher_powers_c7_3_and_5",
                "extended15_with_cert_theta_lb_325884",
                "extended17_with_chibarf_ceiling",
            )
        },
    }

    (out_dir / "output.json").write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    print(f"r2_p2_w10 finished in {elapsed:.3f}s")
    print(f"solver_receipt: {solver_receipt}")
    print(f"EXTENDED_15 co-hom edges: {len(ext15_edges)} (new: {len(new_edges_only)})")
    print(f"EXTENDED_15 Hasse: {ext15_hasse}")
    print("Interval comparison (phi(C7), phi(Cbar7)):")
    for nm, vals in output["interval_comparison_summary"].items():
        c7 = vals["C7"]
        cb = vals["Cbar7"]
        print(
            f"  {nm:56s}: C7=[{c7['min_phi']:.6f}, {c7['max_phi'] if c7['max_phi'] is not None else float('inf'):.6f}]  "
            f"Cbar7=[{cb['min_phi']:.6f}, {cb['max_phi'] if cb['max_phi'] is not None else float('inf'):.6f}]"
        )
    print(f"Pyramid EXT15 min_C7 valid: {pyramid_min_c7_ext15['all_pair_axioms_satisfied']}")
    print(f"Pyramid EXT15 corridor valid: {pyramid_corridor_ext15['all_pair_axioms_satisfied']}")
    print(f"Paley17 no induced C7/Cbar7: {paley17_no_c7['has_induced_C7']}/{paley17_no_c7['has_induced_Cbar7']}")
    print(f"Paley17 C5+pendant pinch: {paley17_c5_pendant['vartheta_comp_Paley17_m']:.12f} (1+sqrt5={1+SQRT5:.12f})")
    print(f"Paley17 sampling max: {sample_paley17['max_vartheta_Hbar_m']:.12f} (above 1+sqrt5: {sample_paley17['count_above_1_plus_sqrt5']})")
    print(f"C13 sampling max: {sample_c13['max_vartheta_Hbar_m']:.12f}")
    print(f"Cbar13 sampling max: {sample_cbar13['max_vartheta_Hbar_m']:.12f}")
    print(f"Cbar7_u_K1 pinch: {cbar7_u_k1_pinch['vartheta_comp_Cbar7_u_K1']:.12f} (ratio @3.25884: {cbar7_u_k1_pinch['c_at_325884_times_vartheta_C7']:.9f})")
    print(f"New non-uniform TH pullbacks: {len(new_pullbacks)}, beats_cH={output['nonuniform_pullback_amplification_new']['any_beats_c_H_TH']}, beats_cG={output['nonuniform_pullback_amplification_new']['any_beats_c_G_TH']}")


if __name__ == "__main__":
    main()
