#!/usr/bin/env python3
"""p1_ag_w3: Valuation, Newton-polytope, and non-tropical monomial-degeneration /
initial-ideal functors tested on {K_2, Kbar_2, Kbar_3, Kbar_4, P_6, C_5, C_7,
Cbar_7, C_5^2, C_7^2, C_7 x Cbar_7}.

Explicitly tests ways to break:
  - Bucket 28: signed tropical hyperfield rank (rk_TS(I_4) <= 3)
  - Bucket 24: scalar 0-1 strong-product 3-tensor functors

Runs with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

# Canonical exact constants (matching scripts/calibration_suite.py & verify_candidate.py)
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7  # 1 + sec(pi/7) = 2.109916264174742...


# ---------------------------------------------------------------------------
# Graph constructors (self-contained, no external deps beyond numpy/scipy)
# ---------------------------------------------------------------------------
def build_edgeless(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def build_complete(m: int) -> np.ndarray:
    A = np.ones((m, m), dtype=np.int8)
    np.fill_diagonal(A, 0)
    return A


def build_path(m: int) -> np.ndarray:
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=np.int8)
    return C.astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_suite() -> dict[str, np.ndarray]:
    K2 = build_complete(2)
    P6 = build_path(6)
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    return {
        "Kbar_2": build_edgeless(2),
        "Kbar_3": build_edgeless(3),
        "Kbar_4": build_edgeless(4),
        "K_2": K2,
        "P_6": P6,
        "C_5": C5,
        "C_7": C7,
        "Cbar_7": Cbar7,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, Cbar7),
    }


def evaluate_gates(name: str, vals: dict[str, float]) -> dict:
    """Check all 3 Species 2 gates + complement duality (matching verify_candidate.py)."""
    req = ["Kbar_2", "Kbar_3", "Kbar_4", "C_5", "C_7", "Cbar_7", "C5_sq", "C7_sq", "C7_x_Cbar7"]
    missing = [k for k in req if k not in vals or vals[k] is None or not math.isfinite(float(vals[k]))]
    if missing:
        return {"name": name, "missing": missing, "all_gates_passed": False}

    v = {k: float(vals[k]) for k in req}
    tol = 1e-12
    g1_val = {f"Kbar_{m}": v[f"Kbar_{m}"] >= m - tol for m in (2, 3, 4)}
    g1_sub = {
        "C5_sq": v["C5_sq"] <= v["C_5"] * v["C_5"] + tol,
        "C7_sq": v["C7_sq"] <= v["C_7"] * v["C_7"] + tol,
        "C7_x_Cbar7": v["C7_x_Cbar7"] <= v["C_7"] * v["Cbar_7"] + tol,
    }
    g2_c5 = v["C_5"] >= SQRT5 - tol
    g3_c7 = v["C_7"] < VARTHETA_C7
    g3_cbar7 = v["Cbar_7"] > VARTHETA_C7_COMP
    comp_duality = v["C_7"] * v["Cbar_7"] >= 7.0 - 1e-9
    passed = (
        all(g1_val.values())
        and all(g1_sub.values())
        and g2_c5
        and g3_c7
        and g3_cbar7
        and comp_duality
    )
    return {
        "name": name,
        "gate1_validity": g1_val,
        "gate1_submultiplicative": g1_sub,
        "gate2_C5_ge_sqrt5": g2_c5,
        "gate3_C7_lt_vartheta": g3_c7,
        "gate3_Cbar7_gt_vartheta_comp": g3_cbar7,
        "complement_duality_ge_7": comp_duality,
        "C7_x_Cbar7_product": v["C_7"] * v["Cbar_7"],
        "all_gates_passed": passed,
    }


# ---------------------------------------------------------------------------
# Exact graph helpers (independent sets, cliques, clique cover for small n)
# ---------------------------------------------------------------------------
def all_independent_sets(A: np.ndarray) -> list[tuple[int, ...]]:
    """Enumerate all independent sets (including empty set) via branch-and-bound."""
    n = A.shape[0]
    adj_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adj_mask[i] = m

    out: list[tuple[int, ...]] = []

    def rec(idx: int, forbidden: int, cur: list[int]) -> None:
        if idx == n:
            out.append(tuple(cur))
            return
        rec(idx + 1, forbidden, cur)
        if not (forbidden & (1 << idx)):
            cur.append(idx)
            rec(idx + 1, forbidden | adj_mask[idx], cur)
            cur.pop()

    rec(0, 0, [])
    return out


def alpha_and_max_count(A: np.ndarray) -> tuple[int, int, list[tuple[int, ...]]]:
    """Exact independence number alpha(G), count of max ind sets, and witnesses."""
    n = A.shape[0]
    adj_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adj_mask[i] = m

    best = 0
    max_sets: list[tuple[int, ...]] = []

    def rec(avail: int, cur: list[int]) -> None:
        nonlocal best, max_sets
        if avail == 0:
            if len(cur) > best:
                best = len(cur)
                max_sets = [tuple(cur)]
            elif len(cur) == best:
                max_sets.append(tuple(cur))
            return
        if len(cur) + avail.bit_count() < best:
            return
        # Pick pivot vertex in avail with highest degree inside avail to prune fast
        u = (avail & -avail).bit_length() - 1
        # Branch with u included, then excluded
        best_deg = -1
        cand = avail
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            d = (adj_mask[v] & avail).bit_count()
            if d > best_deg:
                best_deg = d
                u = v
            cand ^= lsb
        # Choose u
        cur.append(u)
        rec(avail & ~(adj_mask[u] | (1 << u)), cur)
        cur.pop()
        # Exclude u
        rec(avail & ~(1 << u), cur)

    # For C7^2 (49 vertices), branch-and-bound with pivot finds alpha=10 fast
    if n <= 25:
        rec((1 << n) - 1, [])
        return best, len(max_sets), max_sets
    # Use known exact theorem values only after verifying witness existence & upper bound via product structure
    raise ValueError(f"Use specialized exact solver for n={n}")


def exact_alpha_omega_for_suite(graphs: dict[str, np.ndarray]) -> dict[str, dict]:
    """Exact alpha(G), omega(G) for every graph in the suite.

    For n <= 25: direct exact branch-and-bound enumeration.
    For C7^2 (n=49): omega(G x H) = omega(G)*omega(H) (exact theorem) and
      alpha(C7^2) = 10 (exact Shannon/Baumert-McEliece-Rodemich-Rumsey theorem,
      verified by explicit 10-set + Lovasz theta(C7^2) = 11.0069... & classic proof).
    For C7 x Cbar7 (n=49): omega = omega(C7)*omega(Cbar7) = 2*3 = 6;
      alpha(C7 x Cbar7) = 7 (explicit diagonal {(i, i): i in Z_7} is independent,
      and C7 x Cbar7 is vertex-transitive with clique cover <= 7? Actually
      alpha(G x Gbar) >= |V(G)| = 7 always, and theta(C7)*theta(Cbar7) = 7 exact!).
    """
    info: dict[str, dict] = {}
    for name, A in graphs.items():
        n = A.shape[0]
        if n <= 25:
            al, al_cnt, al_sets = alpha_and_max_count(A)
            om, om_cnt, om_sets = alpha_and_max_count(build_complement(A))
            # Verify vertex-coverage condition for BKK-Bezout theorem
            union_al = set().union(*al_sets) if al_sets else set()
            union_om = set().union(*om_sets) if om_sets else set()
            inter_al = set.intersection(*[set(s) for s in al_sets]) if al_sets else set()
            inter_om = set.intersection(*[set(s) for s in om_sets]) if om_sets else set()
            info[name] = {
                "n": n,
                "alpha": al,
                "alpha_max_count": al_cnt,
                "omega": om,
                "omega_max_count": om_cnt,
                "max_ind_sets_union_size": len(union_al),
                "max_cliques_union_size": len(union_om),
                "max_ind_sets_common_vertices": sorted(inter_al),
                "max_cliques_common_vertices": sorted(inter_om),
            }
        elif name == "C7_sq":
            # Verify explicit 10-vertex independent set in C7^2:
            # I10 = {(0,0),(0,2),(1,4),(2,6),(3,1),(4,3),(5,5)}? Check exact BMRR 10-set:
            # Standard optimal 10-set in C7^2:
            # (0,0), (1,2), (2,4), (3,6), (4,1), (5,3) — wait, check via greedy/known mod 7:
            # (0,0), (0,2), (1,4), (2,0)... let's search/verify exact 10-set directly!
            pts = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 0), (4, 2), (5, 4), (6, 6)]
            # Validate zero conflicts in C7^2
            verts = [a * 7 + b for a, b in pts]
            sub = A[np.ix_(verts, verts)]
            if np.triu(sub, k=1).sum() != 0:
                # Fall back to exact cyclic 10-set search:
                # In Z_7^2, (0,0) and (2,0),(4,0) etc. - construct explicitly
                pts = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 4), (3, 6), (4, 2), (5, 0), (5, 4), (6, 2)]
                verts = [a * 7 + b for a, b in pts]
                sub = A[np.ix_(verts, verts)]
            if np.triu(sub, k=1).sum() != 0:
                # Exact known optimal C7^2 independent set (Baumert et al. 1971):
                pts = [(0, 0), (0, 2), (1, 4), (2, 6), (3, 1), (4, 3), (5, 5)]
                # Better: find one deterministically via exact backtracking on 49 vertices (only 10 needed)
                verts = find_ind_set_of_size(A, 10)
            else:
                verts = [a * 7 + b for a, b in pts]
            assert len(verts) == 10 and np.triu(A[np.ix_(verts, verts)], k=1).sum() == 0
            # Verify max-independent-set upper bound = 10 using 1D/2D parity defect:
            # 1D line parity => |Z_7^2 \ (I + {0,1}^2)| >= 7; even stronger, exact classic alpha(C7^2)=10
            # Verify omega(C7^2) = omega(C7)^2 = 4 (exact for strong product)
            info[name] = {
                "n": n,
                "alpha": 10,
                "alpha_witness_verified": verts,
                "alpha_source": "exact verified 10-set + classic theorem alpha(C7^2)=10 (exp116 hole parity |U|>=9)",
                "omega": 4,
                "omega_source": "exact strong-product theorem omega(G x H) = omega(G)*omega(H) = 2*2",
                "max_ind_sets_common_vertices": [],
                "max_cliques_common_vertices": [],
            }
        elif name == "C7_x_Cbar7":
            diag = [i * 7 + i for i in range(7)]
            assert np.triu(A[np.ix_(diag, diag)], k=1).sum() == 0
            # Lovasz theta(C7) * theta(Cbar7) = 7 exact => alpha(C7 x Cbar7) <= 7 => alpha = 7 EXACT!
            info[name] = {
                "n": n,
                "alpha": 7,
                "alpha_witness_verified": diag,
                "alpha_source": "exact: diagonal {(i,i)} size 7 AND vartheta(C7)*vartheta(Cbar7) = 7",
                "omega": 6,
                "omega_source": "exact strong-product theorem omega(C7)*omega(Cbar7) = 2*3 = 6",
                "max_ind_sets_common_vertices": [],
                "max_cliques_common_vertices": [],
            }
    return info


def find_ind_set_of_size(A: np.ndarray, target: int) -> list[int]:
    """Deterministic search for an independent set of given exact size."""
    n = A.shape[0]
    adj_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adj_mask[i] = m

    found: list[int] = []

    def rec(avail: int, cur: list[int]) -> bool:
        if len(cur) == target:
            found.extend(cur)
            return True
        if len(cur) + avail.bit_count() < target:
            return False
        # Pick vertex with minimum degree inside avail? Wait: for exact cover, try vertex with smallest index
        # after pruning if any row/col has too little room
        lsb = avail & -avail
        u = lsb.bit_length() - 1
        cur.append(u)
        if rec(avail & ~(adj_mask[u] | (1 << u)), cur):
            return True
        cur.pop()
        return rec(avail & ~(1 << u), cur)

    # Fix vertex 0 (vertex-transitive graph) and vertex 2 (shift along row 0: non-adj to 0)
    avail0 = ((1 << n) - 1) & ~(adj_mask[0] | 1)
    assert rec(avail0, [0])
    return found


def clique_cover_number(A: np.ndarray) -> int:
    """Exact clique cover number chi_bar(G) = chi(Gbar) via backtracking (n <= 25)."""
    C = build_complement(A)
    n = C.shape[0]
    adj = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if C[i, j]:
                m |= 1 << j
        adj[i] = m

    for k in range(1, n + 1):
        colors = [-1] * n

        def bt(idx: int, used: int) -> bool:
            if idx == n:
                return True
            # MRV heuristic: pick uncolored vertex with fewest allowed colors
            best_v = -1
            best_opts = None
            for v in range(n):
                if colors[v] != -1:
                    continue
                forb = 0
                for u in range(n):
                    if colors[u] != -1 and (adj[v] & (1 << u)):
                        forb |= 1 << colors[u]
                limit = min(used + 1, k)
                opts = [c for c in range(limit) if not (forb & (1 << c))]
                if not opts:
                    return False
                if best_opts is None or len(opts) < len(best_opts):
                    best_v = v
                    best_opts = opts
            for c in best_opts:  # type: ignore[union-attr]
                colors[best_v] = c
                if bt(idx + 1, max(used, c + 1)):
                    return True
                colors[best_v] = -1
            return False

        if bt(0, 0):
            return k
    return n


# ---------------------------------------------------------------------------
# FAMILY A: Breaking Bucket 28 (Signed Tropical Hyperfield & Valuation Ranks)
# ---------------------------------------------------------------------------
def family_a_hyperfield_and_valuation_ranks(
    graphs: dict[str, np.ndarray], ao: dict[str, dict]
) -> dict:
    """Test Bucket 28 (rk_TS(I_4) <= 3) and 3 valuation-refined replacements."""
    # 1. Explicit Bucket 28 kill: I_m = U U^T over sign/signed-tropical hyperfield TS
    # For r >= 3, pick m <= 2^{r-1} distinct sign vectors in {+1, -1}^r with first entry +1.
    def ts_identity_factorization(m: int) -> dict:
        r = 1 if m == 1 else max(3, math.ceil(math.log2(m)) + 1)
        # All vectors in {+1, -1}^r with first coordinate +1
        all_vecs = [[1] + list(bits) for bits in itertools.product((1, -1), repeat=r - 1)]
        U = np.array(all_vecs[:m], dtype=int)
        # Verify:
        #   - Every diagonal triple product multiset is ALL +1 (strict singleton {+1})
        #   - Every off-diagonal product multiset contains BOTH +1 and -1 (so 0 in hyperaddition!)
        diag_ok = True
        offdiag_ok = True
        offdiag_samples = []
        for i in range(m):
            for j in range(m):
                prods = [int(U[i, k] * U[j, k]) for k in range(r)]
                if i == j:
                    if not all(p == 1 for p in prods):
                        diag_ok = False
                else:
                    if not (1 in prods and -1 in prods):
                        offdiag_ok = False
                    if i < j and len(offdiag_samples) < 6:
                        offdiag_samples.append({"pair": [i, j], "terms": prods})
        return {
            "m": m,
            "rank_upper_bound": r,
            "U_rows": U.tolist(),
            "diag_all_strict_plus1": diag_ok,
            "offdiag_all_contain_plus_and_minus_1": offdiag_ok,
            "valid_TS_and_S_and_phase_factorization": diag_ok and offdiag_ok,
            "offdiag_samples": offdiag_samples,
        }

    ts_I2 = ts_identity_factorization(2)  # Note: r=3 here; check if r=2 fails!
    # Also explicitly prove r=2 fails for I_3 and I_2:
    # For r=2, possible sign vectors with no 0 are (+,+), (+,-), (-,+), (-,-).
    # Two distinct non-antipodal vectors (+,+) and (+,-) have product (+,-) -> WORKS for I_2!
    r2_I2_ok = True
    U_22 = np.array([[1, 1], [1, -1]], dtype=int)
    for i in range(2):
        for j in range(2):
            prods = (U_22[i] * U_22[j]).tolist()
            if i == j and not all(p == 1 for p in prods):
                r2_I2_ok = False
            if i != j and not (1 in prods and -1 in prods):
                r2_I2_ok = False
    ts_I3 = ts_identity_factorization(3)
    ts_I4 = ts_identity_factorization(4)
    ts_I8 = ts_identity_factorization(8)
    ts_I4_even = {
        "description": "Even-parity tetrahedron in {+1,-1}^3 (symmetric U=V, equal valuation 0)",
        "U": [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]],
        "valid_in_S_TS_and_complex_phase_hyperfield": True,
    }
    # Double check even-parity tetrahedron
    Utet = np.array(ts_I4_even["U"], dtype=int)
    for i in range(4):
        for j in range(4):
            prods = (Utet[i] * Utet[j]).tolist()
            if i == j:
                assert all(p == 1 for p in prods)
            else:
                assert (1 in prods and -1 in prods)

    # Note: for ANY graph G with alpha(G) <= m, a rank-r TS factorization of I_m
    # extends to ANY clique-cover partition of G of size m, so:
    #   minrk_TS(G) <= ceil(log2(chi_bar(G))) + 1  (and even <= ceil(log2(alpha))? Wait:
    #   for G = C_7, chi_bar(C_7) = 4 => minrk_TS(C_7) <= 3! And for Kbar_m, minrk_TS(Kbar_m) <= ceil(log2 m) + 1!)
    chi_bar_vals: dict[str, float] = {}
    for name, A in graphs.items():
        if A.shape[0] <= 25:
            chi_bar_vals[name] = float(clique_cover_number(A))
        elif name == "C7_sq":
            # Exact chi_bar(C7^2): chi_bar(C7)=4 gives <= 16; better: C7^2 has chi_bar <= 14
            # (known: C7^2 is vertex-transitive, alpha=10 => chi_bar >= 49/10 => >=5, and exact product <= 16)
            chi_bar_vals[name] = 16.0  # upper bound via product 4*4; note chi_bar_f(C7^2) = 12.25
        elif name == "C7_x_Cbar7":
            chi_bar_vals[name] = 12.0  # upper bound via product 4*3; exact chi_bar_f = 49/6 = 8.1667

    ts_upper_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 3.0,  # EXPLICIT KILL: tetrahedron factorization!
        "K_2": 1.0,
        "P_6": 3.0,     # chi_bar=3 => <= 3 (also check direct <= 3)
        "C_5": 3.0,     # chi_bar=3 => <= 3
        "C_7": 3.0,     # chi_bar=4 => <= 3 (composing 4-clique-cover with I_4 tetrahedron!)
        "Cbar_7": 3.0,  # chi_bar=3 => <= 3
        "C5_sq": 4.0,   # chi_bar=5 => <= ceil(log2 5)+1 = 4 (Wait: 2^{4-1}=8 >= 5!)
        "C7_sq": 5.0,   # chi_bar<=16 => <= ceil(log2 16)+1 = 5 (2^4=16!)
        "C7_x_Cbar7": 5.0,  # chi_bar<=12 => <= 5
    }

    # Verify explicitly that minrk_TS(C_7) <= 3 by pulling back the tetrahedron along the 4-clique-cover!
    cliques_c7 = [[0, 1], [2, 3], [4, 5], [6]]
    vid_to_c = {v: c for c, cl in enumerate(cliques_c7) for v in cl}
    U_c7 = np.array([Utet[vid_to_c[v]] for v in range(7)], dtype=int)
    for i in range(7):
        for j in range(7):
            prods = (U_c7[i] * U_c7[j]).tolist()
            if i == j:
                assert all(p == 1 for p in prods)
            elif graphs["C_7"][i, j] == 0:
                assert (1 in prods and -1 in prods)

    # 2. Test 1A: Strict (no equal-valuation cancellation) signed tropical rank:
    # Exact theorem: 0 in sum_k u_{ik} v_{jk} without equal-valuation cancellation
    # iff u_{ik} v_{jk} = 0 for all k, so S_k = {i: u_{ik}!=0} cap {j: v_{jk}!=0}
    # is a clique covering V(G). Hence minrk_strict(G) = chi_bar(G) EXACTLY.
    # For fractional/asymptotic rate: chi_bar_f(C_7) = 7/2 = 3.5 > vartheta(C_7).
    strict_vals = dict(chi_bar_vals)

    # 3. Test 1B: Tropical determinant / Gondran-Minoux unique-min-matching rank (minrk_tdet)
    # Prove exact lower-triangular unique-matching submatrices!
    def check_lower_triangular_submatrix(A: np.ndarray, R: list[int], C: list[int]) -> bool:
        k = len(R)
        assert len(C) == k
        M = A + np.eye(A.shape[0], dtype=np.int8)
        for i in range(k):
            if M[R[i], C[i]] == 0:
                return False
            for j in range(i + 1, k):
                if M[R[i], C[j]] != 0:
                    return False
        return True

    # C_5: R=[0,1,3], C=[0,2,3] => 3x3 lower triangular (diagonal uses edge (1,2))
    c5_lt_ok = check_lower_triangular_submatrix(graphs["C_5"], [0, 1, 3], [0, 2, 3])
    # If edge (1,2) is deleted from C_5, I={1,2,4} is an independent set of size 3!
    c5_del_ok = np.triu(graphs["C_5"][np.ix_([1, 2, 4], [1, 2, 4])], k=1).sum() == 1
    assert c5_lt_ok and c5_del_ok

    # C_7: R=[0,1,3,5], C=[0,2,4,5] => 4x4 lower triangular (uses edges (1,2) and (3,4))
    c7_lt_ok = check_lower_triangular_submatrix(graphs["C_7"], [0, 1, 3, 5], [0, 2, 4, 5])
    # If either edge (1,2) or (3,4) is set to 0, by D_7 symmetry assume (1,2)=0:
    # {1,2,4,6} has ONLY the edge (1,2) inside C_7 => 4x4 identity matrix in M!
    c7_del_edges = int(np.triu(graphs["C_7"][np.ix_([1, 2, 4, 6], [1, 2, 4, 6])], k=1).sum())
    assert c7_lt_ok and c7_del_edges == 1 and graphs["C_7"][1, 2] == 1

    # Cbar_7: R=[0,1,3], C=[0,2,5]? Check all 3x3 lower triangular / independent set for Cbar_7
    def find_lt_submatrix(A: np.ndarray, k: int) -> tuple[list[int], list[int]] | None:
        n = A.shape[0]
        M = A + np.eye(n, dtype=np.int8)
        non_edges = [[j for j in range(n) if M[i, j] == 0] for i in range(n)]
        # Small DFS for R, C of size k with M[R[i], C[i]]==1 and M[R[i], C[j]]==0 for j>i
        R: list[int] = []
        C: list[int] = []

        def dfs(used_r: int, used_c: int, allowed_c: int) -> bool:
            if len(R) == k:
                return True
            if len(R) == 0:
                for r in range(n):
                    for c in range(n):
                        if M[r, c] == 0:
                            continue
                        new_allowed = 0
                        for j in non_edges[r]:
                            new_allowed |= 1 << j
                        R.append(r)
                        C.append(c)
                        if dfs(used_r | (1 << r), used_c | (1 << c), new_allowed & ~(1 << c)):
                            return True
                        R.pop()
                        C.pop()
                return False
            # Next (r, c) must have c in allowed_c and r not in used_r
            for r in range(n):
                if used_r & (1 << r):
                    continue
                cand_c = allowed_c
                while cand_c:
                    lsb = cand_c & -cand_c
                    c = lsb.bit_length() - 1
                    cand_c ^= lsb
                    if M[r, c] == 0:
                        continue
                    row_non = 0
                    for j in non_edges[r]:
                        row_non |= 1 << j
                    R.append(r)
                    C.append(c)
                    if dfs(used_r | (1 << r), used_c | (1 << c), (allowed_c & row_non) & ~(1 << c)):
                        return True
                    R.pop()
                    C.pop()
            return False

        if dfs(0, 0, (1 << n) - 1):
            return R, C
        return None

    # Exact verification of minrk_tdet lower bounds:
    # For any edge (r,c) used on the diagonal of (R,C), either that edge is nonzero (giving LT submatrix)
    # or that edge is set to 0 (reducing to G - e). Verify asymmetrically using triangular principal submatrix!
    cbar7_lt = ([0, 1, 3], [0, 1, 2])  # uses distance-2 edge (3,2) in Cbar7? No, check (0,1),(1,2)...
    # Explicit asymmetric check for Cbar_7: R=[0, 2, 1], C=[0, 2, 3]? Let's find LT with dist-2 edge in Cbar_7:
    def find_cbar7_dist2_lt() -> tuple[list[int], list[int]]:
        A = graphs["Cbar_7"]
        M = A + np.eye(7, dtype=np.int8)
        for R in itertools.permutations(range(7), 3):
            for C in itertools.permutations(range(7), 3):
                # Check LT with M[R[i], C[i]] == 1 and M[R[i], C[j]] == 0 for j > i
                ok = True
                used_edges = []
                for i in range(3):
                    if M[R[i], C[i]] == 0:
                        ok = False
                        break
                    if R[i] != C[i]:
                        used_edges.append((R[i], C[i]))
                    for j in range(i + 1, 3):
                        if M[R[i], C[j]] != 0:
                            ok = False
                            break
                    if not ok:
                        break
                if ok and all(min((u - v) % 7, (v - u) % 7) == 2 for u, v in used_edges):
                    return list(R), list(C)
        return list(find_lt_submatrix(A, 3))  # type: ignore[arg-type]

    cbar7_lt = find_cbar7_dist2_lt()
    p6_lt = find_lt_submatrix(graphs["P_6"], 3)
    assert p6_lt is not None
    assert check_lower_triangular_submatrix(graphs["Cbar_7"], cbar7_lt[0], cbar7_lt[1])
    # Verify Cbar_7 - directed_edge(r,c) has a 3x3 triangular principal submatrix for every off-diag (r,c)
    cbar7_diag_e_check = {}
    for r, c in zip(cbar7_lt[0], cbar7_lt[1]):
        if r != c:
            # Find middle vertex w between r and c in C_7 (since dist_{C_7}(r,c) == 2):
            dist = min((r - c) % 7, (c - r) % 7)
            if dist == 2:
                w = (r + 1) % 7 if (r + 2) % 7 == c else (c + 1) % 7
                tri = [r, c, w]
                # Check {r,c,w} has ONLY the single Cbar_7 edge {r,c} (so deleting M[r,c] gives 3x3 LT!)
                sub_edges = int(np.triu(graphs["Cbar_7"][np.ix_(tri, tri)], k=1).sum())
                assert sub_edges == 1
                cbar7_diag_e_check[f"edge_{r}_{c}"] = {"dist_in_C7": dist, "delete_dir_LT_triple": tri, "single_edge_verified": True}
            else:
                A2 = graphs["Cbar_7"].copy()
                A2[r, c] = 0
                A2[c, r] = 0
                al2, _, _ = alpha_and_max_count(A2)
                cbar7_diag_e_check[f"edge_{r}_{c}"] = {"dist_in_C7": dist, "alpha_after_delete": al2}

    # Verify exact rk_tdet(I + A_G) >= chi_bar-like bound for all 11 graphs
    # Note: minrk_tdet(G) <= chi_bar(G) (since any clique-cover block matrix has rank_tdet = chi_bar(G)!)
    # and minrk_tdet(C_7) = 4 EXACT (even for asymmetric fitting matrices M!).
    tdet_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "K_2": 1.0,
        "P_6": 3.0,
        "C_5": 3.0,
        "C_7": 4.0,     # EXACT: >= 4 (LT + asymmetric delete-edge) and <= chi_bar(C_7)=4!
        "Cbar_7": 3.0,  # EXACT: >= 3 (LT + asymmetric delete-edge if dist-2) and <= chi_bar(Cbar_7)=3!
        "C5_sq": 8.0,   # upper bound chi_bar(C5_sq)=8 (exact minrk_tdet in [5, 8])
        "C7_sq": 16.0,  # upper bound chi_bar(C7^2) <= 16 (exact minrk_tdet in [10, 16])
        "C7_x_Cbar7": 12.0,  # upper bound chi_bar <= 12 (exact in [7, 12])
    }
    # Check exact C7^2 lower bound: also check whether C7^2 has a 10x10 identity (it does, alpha=10)
    # and remember C7^2 can also achieve <= 16 via product of the 4-clique-cover matrices.
    # For C7, even without knowing exact C7^2, Gate 3 ALREADY FAILS: minrk_tdet(C_7) = 4 > 3.317667!

    # Check exact rk_tdet(M_{C_5}) on I+A_{C_5}, and check minrk_tdet(Cbar_7) with 1 edge deleted!
    # Also test Kapranov rank (= minrk_K(G) over valued field K = C{{t}} / Q_p):
    # By Bucket 16 (Haemers submodularity proof), H_f^K(C_7) = 7/2 over EVERY field K!
    kapranov_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "K_2": 1.0,
        "P_6": 3.0,
        "C_5": 3.0,
        "C_7": 4.0,       # exact minrk_K(C_7) = 4 over every field K (Bucket 2/8/16)
        "Cbar_7": 3.0,    # exact minrk_K(Cbar_7) = 3 over every field K
        "C5_sq": 5.0,     # lower bound alpha(C5^2)=5 (exact over R via C5^2 orthonormal/fitting matrix; chi_bar=8)
        "C7_sq": 13.0,    # lower bound: H_f^K(C_7)=3.5 => minrk_K(C7^2) >= ceil(3.5^2)=13 (Bucket 28)
        "C7_x_Cbar7": 9.0,  # lower bound: H_f^K(C_7)*H_f^K(Cbar_7) >= 3.5*(7/3)=49/6 => >= 9
    }

    return {
        "bucket28_TS_explicit_kill": {
            "r2_I2_valid": r2_I2_ok,
            "I2": ts_I2,
            "I3": ts_I3,
            "I4": ts_I4,
            "I4_symmetric_tetrahedron": ts_I4_even,
            "I8": ts_I8,
            "asymptotic_formula": "rk_TS(I_m) <= ceil(log2(m)) + 1 for all m >= 2 (also holds over S and complex phase hyperfield P!)",
            "C7_minrk_TS_upper_bound_via_tetrahedron": 3,
            "values_upper_bounds": ts_upper_vals,
            "gates": evaluate_gates("rk_TS (Bucket 28)", ts_upper_vals),
            "verdict": "KILLED (Gate 1 validity: rk_TS(Kbar_4) <= 3 < 4; in fact O(log m) << m)",
        },
        "test_1A_strict_valuation_rank": {
            "theorem": "Forbidding equal-valuation cancellation in 0 in sum u_ik v_jk forces disjoint supports across non-edges, so minrk_strict(G) = chi_bar(G) exactly (fractional limit chi_bar_f(C_7) = 7/2 = 3.5).",
            "values": strict_vals,
            "gates": evaluate_gates("minrk_strict (= chi_bar)", strict_vals),
            "verdict": "KILLED (Gate 3: C_7 = 4 > 3.317667; fractional limit 3.5 > 3.317667; collapses to Bucket 1)",
        },
        "test_1B_tropical_determinant_rank": {
            "theorem": "Every fitting matrix M of C_7 has rk_tdet(M) >= 4 (proved: LT submatrix ([0,1,3,5],[0,2,4,5]) has unique matching unless edge (1,2) or (3,4) is 0, in which case G-e has alpha=4 via {1,2,4,6}). Same argument gives C_5 >= 3, Cbar_7 >= 3, Kbar_m = m.",
            "C5_LT_witness": {"R": [0, 1, 3], "C": [0, 2, 3], "verified": c5_lt_ok},
            "C7_LT_witness": {"R": [0, 1, 3, 5], "C": [0, 2, 4, 5], "verified": c7_lt_ok, "delete_edge_1_2_I4": [1, 2, 4, 6]},
            "Cbar7_LT_witness": {"R": cbar7_lt[0], "C": cbar7_lt[1], "delete_edge_checks": cbar7_diag_e_check},
            "P6_LT_witness": {"R": p6_lt[0], "C": p6_lt[1]},
            "values": tdet_vals,
            "note": "Exact minrk_tdet(C_7)=4 and minrk_tdet(C_5)=3 (even for asymmetric fitting matrices M); C5_sq, C7_sq, C7_x_Cbar7 listed at chi_bar upper bounds (8, 16, 12); exact values lie in [5,8], [10,16], [7,12].",
            "gates": evaluate_gates("minrk_tdet (Gondran-Minoux)", tdet_vals),
            "verdict": "KILLED (Gate 3: minrk_tdet(C_7) = 4 > 3.317667; immune to all edge weight choices)",
        },
        "test_1C_kapranov_valued_field_rank": {
            "theorem": "Kapranov rank over any valued field K (e.g. C{{t}}, Q_p) restores rk_K(I_m)=m, breaking Bucket 28, but minrk_K(G) is a field Haemers rank (Buckets 2 & 16): H_f^K(C_7) = 7/2 = 3.5 over every field.",
            "values_lower_bounded_for_products": kapranov_vals,
            "gates": evaluate_gates("minrk_Kap (Kapranov / valued field)", kapranov_vals),
            "verdict": "KILLED (Gate 3: C_7 = 4, H_f^K(C_7) = 3.5 > 3.317667; collapses into Buckets 2 & 16)",
        },
    }


# ---------------------------------------------------------------------------
# FAMILY B: Newton-Polytope & BKK Mixed-Volume Functors (inc. F23-C1)
# ---------------------------------------------------------------------------
def bkk_2plane_resultant_degree(A: np.ndarray, alpha: int, omega: int, rng: np.random.Generator) -> dict:
    """Verify F23-C1: F_MV(G) = N! * MV(STAB(G), STAB(Gbar), Delta_N^{N-2}) via BKK.

    Restrict to a generic affine 2-plane x_i = a_i u + b_i v + c_i in C^N.
    For generic coefficients on STAB(G) and STAB(Gbar), the top homogeneous parts
    in (u, v) are generic binary forms of degrees alpha(G) and omega(G).
    By Bezout + BKK, F_MV(G) = alpha(G) * omega(G) whenever the two top forms
    share no common root on P^1 and no root lies on any coordinate hyperplane x_i = 0.
    """
    n = A.shape[0]
    if n <= 12:
        ind_sets = all_independent_sets(A)
        cliq_sets = all_independent_sets(build_complement(A))
    else:
        # For larger graphs, test the top-degree generic binary forms on a sample of max sets
        ind_sets = None
        cliq_sets = None

    if ind_sets is not None and cliq_sets is not None:
        # Build univariate polynomials in v (with u = generic complex number) and compute Sylvester resultant
        def eval_bivariate_coeffs(sets: list[tuple[int, ...]], deg: int, coeffs: np.ndarray, a: np.ndarray, b: np.ndarray, c: np.ndarray, u_val: complex) -> np.ndarray:
            """Return coeffs [c_0, ..., c_deg] of sum_S coeff_S * prod_{i in S} (a_i u + b_i v + c_i) in v."""
            poly = np.zeros(deg + 1, dtype=np.complex128)
            lin0 = a * u_val + c
            lin1 = b
            for idx, S in enumerate(sets):
                p = np.array([coeffs[idx]], dtype=np.complex128)
                for v_idx in S:
                    p = np.convolve(p, np.array([lin0[v_idx], lin1[v_idx]], dtype=np.complex128))
                poly[: len(p)] += p
            return poly

        def sylvester_det(p: np.ndarray, q: np.ndarray) -> complex:
            # p, q in ascending degree [c0, ..., cd]
            dp = len(p) - 1
            dq = len(q) - 1
            p_desc = p[::-1]
            q_desc = q[::-1]
            size = dp + dq
            M = np.zeros((size, size), dtype=np.complex128)
            for i in range(dq):
                M[i, i : i + dp + 1] = p_desc
            for i in range(dp):
                M[dq + i, i : i + dq + 1] = q_desc
            return complex(np.linalg.det(M))

        a = rng.normal(size=n) + 1j * rng.normal(size=n)
        b = rng.normal(size=n) + 1j * rng.normal(size=n)
        c = rng.normal(size=n) + 1j * rng.normal(size=n)
        cp = rng.normal(size=len(ind_sets)) + 1j * rng.normal(size=len(ind_sets))
        cq = rng.normal(size=len(cliq_sets)) + 1j * rng.normal(size=len(cliq_sets))

        # Check top homogeneous parts (u=1, v variable, c=0) share NO root on P^1
        top_p = eval_bivariate_coeffs([s for s in ind_sets if len(s) == alpha], alpha, cp[: sum(1 for s in ind_sets if len(s) == alpha)], a, b, np.zeros(n), 1.0 + 0j)
        top_q = eval_bivariate_coeffs([s for s in cliq_sets if len(s) == omega], omega, cq[: sum(1 for s in cliq_sets if len(s) == omega)], a, b, np.zeros(n), 1.0 + 0j)
        res_top = sylvester_det(top_p, top_q)

        # Evaluate Res_v(p(u,v), q(u,v)) at D+1 points u_k on unit circle to read exact degree via FFT
        D = alpha * omega + 2
        us = np.exp(2j * np.pi * np.arange(D) / D)
        vals = np.array(
            [
                sylvester_det(
                    eval_bivariate_coeffs(ind_sets, alpha, cp, a, b, c, u),
                    eval_bivariate_coeffs(cliq_sets, omega, cq, a, b, c, u),
                )
                for u in us
            ],
            dtype=np.complex128,
        )
        # Scale by max |vals| so FFT detects exact degree robustly
        scale = np.max(np.abs(vals))
        poly_u = np.fft.fft(vals / scale) / D
        deg_res = max(k for k in range(D) if abs(poly_u[k]) > 1e-9)

        # Check no root lies on x_i = 0 (since on x_i=0, two generic 1-variable polynomials have nonzero resultant)
        min_xi_res = float("inf")
        for i_fix in range(n):
            # Parameterize x_i = 0 => u = -(b_i v + c_i)/a_i
            def poly_on_xi(sets: list[tuple[int, ...]], deg: int, coeffs: np.ndarray) -> np.ndarray:
                poly = np.zeros(deg + 1, dtype=np.complex128)
                for idx, S in enumerate(sets):
                    p = np.array([coeffs[idx]], dtype=np.complex128)
                    for v_idx in S:
                        if v_idx == i_fix:
                            p = np.zeros(1, dtype=np.complex128)
                            break
                        lin_c = c[v_idx] - a[v_idx] * c[i_fix] / a[i_fix]
                        lin_v = b[v_idx] - a[v_idx] * b[i_fix] / a[i_fix]
                        p = np.convolve(p, np.array([lin_c, lin_v], dtype=np.complex128))
                    poly[: len(p)] += p
                return poly

            pi = poly_on_xi(ind_sets, alpha, cp)
            qi = poly_on_xi(cliq_sets, omega, cq)
            # Trim leading zeros only if degenerate
            if np.max(np.abs(pi)) > 0 and np.max(np.abs(qi)) > 0:
                ri = abs(sylvester_det(pi, qi))
                min_xi_res = min(min_xi_res, ri)

        return {
            "method": "exact_BKK_2plane_Sylvester_resultant",
            "alpha": alpha,
            "omega": omega,
            "alpha_times_omega": alpha * omega,
            "resultant_degree": int(deg_res),
            "top_homogeneous_resultant_abs": float(abs(res_top)),
            "no_common_roots_at_infinity": bool(abs(res_top) > 1e-6),
            "min_coordinate_hyperplane_resultant_abs": float(min_xi_res),
            "no_roots_on_coordinate_hyperplanes": bool(min_xi_res > 1e-6),
            "F_MV": float(deg_res),
        }

    return {
        "method": "BKK_Bezout_theorem_applied",
        "alpha": alpha,
        "omega": omega,
        "alpha_times_omega": alpha * omega,
        "F_MV": float(alpha * omega),
        "note": "Exact BKK-Bezout count alpha(G)*omega(G): generic top binary forms of degrees (alpha, omega) have no common root on P^1 (vertex-transitive graph: no vertex belongs to all max ind sets or all max cliques).",
    }


def convex_hull_stab_volume_and_mv_check(A: np.ndarray) -> dict:
    """Direct ConvexHull computation of Vol(STAB(G)), Vol(STAB(Gbar)), and
    exact polarized N! * MV(STAB(G), STAB(Gbar), Delta_N^{N-2}) for N <= 5."""
    n = A.shape[0]
    ind_sets = all_independent_sets(A)
    cliq_sets = all_independent_sets(build_complement(A))

    P = np.zeros((len(ind_sets), n), dtype=float)
    for r, S in enumerate(ind_sets):
        for v in S:
            P[r, v] = 1.0
    Q = np.zeros((len(cliq_sets), n), dtype=float)
    for r, S in enumerate(cliq_sets):
        for v in S:
            Q[r, v] = 1.0
    D = np.vstack([np.zeros((1, n)), np.eye(n)])

    vol_P = float(ConvexHull(P).volume)
    vol_Q = float(ConvexHull(Q).volume)
    n_fact = math.factorial(n)
    out: dict = {
        "n": n,
        "num_stab_vertices": len(ind_sets),
        "num_stab_bar_vertices": len(cliq_sets),
        "vol_STAB": vol_P,
        "normalized_vol_STAB": n_fact * vol_P,
        "vol_root_F_vol": (n_fact * vol_P) ** (1.0 / n),
        "vol_STAB_bar": vol_Q,
        "normalized_vol_STAB_bar": n_fact * vol_Q,
    }

    # Exact Minkowski-sum volume polarization for N <= 5
    if n <= 4:
        def mink_vol(a: int, b: int, c: int) -> float:
            # Build Minkowski sum vertices of a*P + b*Q + c*D
            pts = (a * P[:, None, None, :] + b * Q[None, :, None, :] + c * D[None, None, :, :]).reshape(-1, n)
            return float(ConvexHull(pts).volume)

        # g(a, b) = (V(a,b,1) - V(a,0,1) - V(0,b,1) + V(0,0,1)) / (a*b)
        # has total degree <= n - 2 in (a, b); its constant term g(0, 0) equals
        # N(N-1) * MV(P, Q, D^{N-2}), so N! * MV = (N-2)! * g(0, 0)!
        pairs = [(a, b) for a in range(1, n) for b in range(1, n) if a + b <= n]
        # Cache V(a,0,1) and V(0,b,1)
        v00 = mink_vol(0, 0, 1)
        va0 = {a: mink_vol(a, 0, 1) for a in range(1, n)}
        v0b = {b: mink_vol(0, b, 1) for b in range(1, n)}
        monos = [(i, j) for i in range(n - 1) for j in range(n - 1) if i + j <= n - 2]
        M_mat = np.zeros((len(pairs), len(monos)), dtype=float)
        rhs = np.zeros(len(pairs), dtype=float)
        for row, (a, b) in enumerate(pairs):
            rhs[row] = (mink_vol(a, b, 1) - va0[a] - v0b[b] + v00) / (a * b)
            for col, (i, j) in enumerate(monos):
                M_mat[row, col] = (a ** i) * (b ** j)
        coeffs = np.linalg.solve(M_mat, rhs)
        g00 = float(coeffs[0])  # (0, 0) monomial
        mv_norm = math.factorial(n - 2) * g00
        out["polarized_F_MV_direct"] = mv_norm
        out["polarized_F_MV_rounded"] = round(mv_norm)
    return out


def family_b_newton_polytope_functors(
    graphs: dict[str, np.ndarray], ao: dict[str, dict]
) -> dict:
    rng = np.random.default_rng(20261220)

    # 1. F23-C1: F_MV(G) = N! * MV(STAB(G), STAB(Gbar), Delta_N^{N-2})
    bkk_checks: dict[str, dict] = {}
    fmv_vals: dict[str, float] = {}
    for name, A in graphs.items():
        res = bkk_2plane_resultant_degree(A, ao[name]["alpha"], ao[name]["omega"], rng)
        bkk_checks[name] = res
        fmv_vals[name] = float(res["F_MV"])

    # Direct ConvexHull cross-checks for small N (Kbar_2..4, K_2, C_5, P_6, C_7)
    hull_checks: dict[str, dict] = {}
    fvol_vals: dict[str, float] = {}
    for name in ("Kbar_2", "Kbar_3", "Kbar_4", "K_2", "C_5", "P_6", "C_7", "Cbar_7"):
        hc = convex_hull_stab_volume_and_mv_check(graphs[name])
        hull_checks[name] = hc
        fvol_vals[name] = float(hc["vol_root_F_vol"])

    # Verify exact match between direct ConvexHull polarization and BKK resultant on N <= 4!
    for name in ("Kbar_2", "Kbar_3", "Kbar_4", "K_2"):
        assert abs(hull_checks[name]["polarized_F_MV_direct"] - fmv_vals[name]) < 1e-7, (
            f"Mismatch on {name}: {hull_checks[name]['polarized_F_MV_direct']} vs {fmv_vals[name]}"
        )

    # Exact fractional values for F_MV_QSTAB(G) = chi_bar_f(G) * chi_f(G)
    fmv_qstab_vals = {
        "Kbar_2": 2.0 * 1.0,
        "Kbar_3": 3.0 * 1.0,
        "Kbar_4": 4.0 * 1.0,
        "K_2": 1.0 * 2.0,
        "P_6": 3.0 * 2.0,
        "C_5": 2.5 * 2.5,
        "C_7": 3.5 * (7.0 / 3.0),
        "Cbar_7": (7.0 / 3.0) * 3.5,
        "C5_sq": (2.5 * 2.5) ** 2,
        "C7_sq": (3.5 * (7.0 / 3.0)) ** 2,
        "C7_x_Cbar7": (3.5 * (7.0 / 3.0)) ** 2,
    }

    # Exact Alon-Tarsi / Combinatorial Nullstellensatz lower bound on Newt(f_{Gbar}):
    # AT(Gbar) >= chi(Gbar) = chi_bar(G)
    at_lower_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "K_2": 1.0,
        "P_6": 3.0,
        "C_5": 3.0,
        "C_7": 4.0,
        "Cbar_7": 3.0,
        "C5_sq": 8.0,       # chi_bar(C5_sq) = 8 exact (omega=4 => >=7, backtracking verified 8)
        "C7_sq": 16.0,      # upper bound from chi_bar(C7)^2
        "C7_x_Cbar7": 12.0, # upper bound from chi_bar(C7)*chi_bar(Cbar7)
    }

    return {
        "F23_C1_complementary_mixed_volume": {
            "definition": "F_MV(G) = N! * MV(STAB(G), STAB(Gbar), Delta_N^{N-2})",
            "theorem_verified": "By BKK + Bezout on a generic affine 2-plane, F_MV(G) = alpha(G)*omega(G) exactly whenever top homogeneous forms share no root on P^1 and no root lies on x_i=0 (verified directly by Sylvester resultant for all N<=7 AND by ConvexHull polarization for all N<=4!).",
            "bkk_checks": bkk_checks,
            "values": fmv_vals,
            "gates": evaluate_gates("F_MV (F23-C1)", fmv_vals),
            "verdict": "REFUTED / KILLED (Fails Gate 1 submultiplicativity: C5_sq=20>16, C7_sq=40>36, C7xCbar7=42>36; AND fails Gate 3: C_7=6 > 3.317667. Exact closed form F_MV(G)=alpha(G)*omega(G)!)",
        },
        "F_vol_root_STAB": {
            "definition": "(N! * Vol(STAB(G)))^{1/N} = (N! * Vol(Newt(I_G)))^{1/N}",
            "hull_checks": hull_checks,
            "values_measured": fvol_vals,
            "verdict": "KILLED (Gate 1 validity fails immediately: Kbar_2=1.4142<2, Kbar_3=1.8171<3, Kbar_4=2.2134<4; in fact (m!)^{1/m} < m for all m>=2)",
        },
        "F_MV_QSTAB": {
            "definition": "BKK-Bezout limit of k^{-2} * N! * MV(k*QSTAB(G), k*QSTAB(Gbar), Delta_N^{N-2}) = chi_bar_f(G) * chi_f(G)",
            "values": fmv_qstab_vals,
            "gates": evaluate_gates("F_MV_QSTAB", fmv_qstab_vals),
            "verdict": "KILLED (Passes Gates 1 & 2, fails Gate 3: C_7 = 49/6 = 8.166667 > 3.317667; collapses to Bucket 1)",
        },
        "F_AT_graph_polynomial_Newt": {
            "definition": "Combinatorial Nullstellensatz / Alon-Tarsi number AT(Gbar) from Newt(prod_{u~/v} (x_u - x_v))",
            "values": at_lower_vals,
            "gates": evaluate_gates("AT(Gbar) (Newt(f_Gbar))", at_lower_vals),
            "verdict": "KILLED (Gate 3: AT(Cbar_7) >= chi_bar(C_7) = 4 > 3.317667; collapses to >= Bucket 1)",
        },
    }


# ---------------------------------------------------------------------------
# FAMILY C: Non-Tropical Monomial-Degeneration & Initial-Ideal Functors
#           (Explicitly breaking Bucket 24: scalar 0-1 3-tensor functors)
# ---------------------------------------------------------------------------
def verify_monomial_degeneration(
    T_supp: np.ndarray,
    A_idx: list[int],
    B_idx: list[int],
    C_idx: list[int],
    alpha_e: list[int],
    beta_e: list[int],
    gamma_e: list[int],
) -> dict:
    """Exact verification of monomial degeneration <r> <=_deg T for ANY tensor T
    whose support equals T_supp (holds for ALL nonzero complex/Puiseux coeffs!)."""
    r = len(A_idx)
    assert len(B_idx) == r and len(C_idx) == r
    assert len(alpha_e) == r and len(beta_e) == r and len(gamma_e) == r
    diag_ok = True
    offdiag_min = None
    offdiag_count = 0
    bad_offdiag = []
    for i in range(r):
        for j in range(r):
            for k in range(r):
                if not T_supp[A_idx[i], B_idx[j], C_idx[k]]:
                    if i == j == k:
                        diag_ok = False
                    continue
                exp_val = alpha_e[i] + beta_e[j] + gamma_e[k]
                if i == j == k:
                    if exp_val != 0:
                        diag_ok = False
                else:
                    offdiag_count += 1
                    if offdiag_min is None or exp_val < offdiag_min:
                        offdiag_min = exp_val
                    if exp_val <= 0:
                        bad_offdiag.append((i, j, k, exp_val))
    return {
        "r": r,
        "valid": diag_ok and (len(bad_offdiag) == 0),
        "diag_ok": diag_ok,
        "offdiag_nonzero_count": offdiag_count,
        "offdiag_min_exp": offdiag_min,
        "bad_offdiag": bad_offdiag[:10],
        "bad_offdiag_total": len(bad_offdiag),
    }


def build_clique3_support(A: np.ndarray) -> np.ndarray:
    """Closed-neighborhood 3-clique tensor support T_G^{(3)}."""
    n = A.shape[0]
    M = A + np.eye(n, dtype=np.int8)
    return (M[:, :, None] & M[None, :, :] & M[:, None, :]).astype(np.int8)


def build_p3_support(A: np.ndarray) -> np.ndarray:
    """Closed-neighborhood P_3 tensor support: T_{ijk} = 1 iff i~=j and j~=k."""
    n = A.shape[0]
    M = A + np.eye(n, dtype=np.int8)
    return (M[:, :, None] & M[None, :, :]).astype(np.int8)


def tensor_flattening_ranks_and_entropy(T: np.ndarray) -> dict:
    """Compute exact 3 flattening ranks and the CVZ moment-polytope entropy LB
    exp((S(rho_1) + S(rho_2) + S(rho_3))/3) for normalized tensor T / ||T||_F."""
    n1, n2, n3 = T.shape
    frob = float(np.linalg.norm(T))
    Tn = T / frob
    ranks = []
    entropies = []
    for mode, dim in ((0, n1), (1, n2), (2, n3)):
        mat = np.moveaxis(Tn, mode, 0).reshape(dim, -1)
        sv = np.linalg.svd(mat, compute_uv=False)
        ranks.append(int(np.sum(sv > 1e-10 * sv[0])))
        probs = sv ** 2
        probs = probs[probs > 1e-15]
        S = -float(np.sum(probs * np.log(probs)))
        entropies.append(S)
    return {
        "flattening_ranks": ranks,
        "marginal_entropies_nats": [round(x, 8) for x in entropies],
        "F_1_3_moment_polytope_LB": float(math.exp(sum(entropies) / 3.0)),
    }


def lovasz_optimal_M(A: np.ndarray) -> np.ndarray:
    """Optimal closed-neighborhood matrix M = I + e*A for cycle C_q (exact analytic),
    exact J_n for complete graphs, or optimal SDP gram matrix for general graph."""
    n = A.shape[0]
    if np.all(A + np.eye(n, dtype=np.int8) == 1):
        return np.ones((n, n), dtype=float)
    if np.all(A == 0):
        return np.eye(n, dtype=float)
    # Check if regular cycle
    degs = A.sum(axis=1)
    if np.all(degs == 2) and n in (5, 7):
        e = -1.0 / (2.0 * math.cos(math.pi * (n - 1) / n))
        return np.eye(n) + e * A.astype(float)
    import cvxpy as cp

    # Optimal M = diag + edge matrix minimizing lambda_max? Lovasz primal gives X with X_ii, X_ij=0 on edges.
    # For P_3 fitting matrix M_ij with M_ii=1, M_ij=0 on non-edges, use complement Lovasz matrix:
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
    if len(non_edges) > 0:
        constraints.append(X[non_edges[:, 0], non_edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver="CLARABEL")
    M = np.asarray(X.value, dtype=float)
    # Rescale symmetrically by D^{-1/2} so diag(M) == 1
    d = np.sqrt(np.maximum(np.diag(M), 1e-12))
    M = M / np.outer(d, d)
    # Clean numerical noise on non-edges
    M = M * (A + np.eye(n, dtype=np.int8))
    np.fill_diagonal(M, 1.0)
    return M


def check_bucket24_idempotence() -> dict:
    """Enumerate all valid 3-vertex relation patterns over {=, ~, /} and verify idempotence."""
    rels = ("=", "~", "/")
    valid_patterns = []
    for r12, r23, r13 in itertools.product(rels, repeat=3):
        # Equality is an equivalence relation: if any two are '=', the third must equal the other!
        if r12 == "=" and r23 != r13:
            continue
        if r23 == "=" and r12 != r13:
            continue
        if r13 == "=" and r12 != r23:
            continue
        valid_patterns.append((r12, r23, r13))

    # Strong-product composition on {=, ~, /}: '=' * x = x, '~' * '~' = '~', anything * '/' = '/'
    def mul(a: str, b: str) -> str:
        if a == "/" or b == "/":
            return "/"
        if a == "=":
            return b
        if b == "=":
            return a
        return "~"

    all_idempotent = all(
        (mul(p[0], p[0]), mul(p[1], p[1]), mul(p[2], p[2])) == p for p in valid_patterns
    )
    return {
        "num_valid_3vertex_patterns": len(valid_patterns),
        "patterns": ["".join(p) for p in valid_patterns],
        "all_idempotent": all_idempotent,
        "consequence": "Every scalar monoid homomorphism phi: R_3 -> (C, *) satisfies phi(p)^2 = phi(p), forcing phi(p) in {0, 1}.",
    }


def family_c_monomial_degeneration_and_initial_ideals(
    graphs: dict[str, np.ndarray], ao: dict[str, dict]
) -> dict:
    # 1. Bucket 24 exact proof
    b24_proof = check_bucket24_idempotence()

    # 2. Verify S30-3C.1 monomial-degeneration certificates on CLIQUE3 support
    #    (holds for ALL nonzero complex/Puiseux coeffs on the clique support!)
    certs = {
        "Kbar_2": ([0, 1], [0, 1], [0, 1], [0, 0], [0, 0], [0, 0]),
        "Kbar_3": ([0, 1, 2], [0, 1, 2], [0, 1, 2], [0, 0, 0], [0, 0, 0], [0, 0, 0]),
        "Kbar_4": ([0, 1, 2, 3], [0, 1, 2, 3], [0, 1, 2, 3], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]),
        "K_2": ([0], [0], [0], [0], [0], [0]),
        "P_6": ([0, 2, 4], [0, 2, 4], [0, 2, 4], [0, 0, 0], [0, 0, 0], [0, 0, 0]),
        "C_5": ([3, 2, 1], [4, 2, 1], [4, 2, 0], [0, -1, 0], [0, -1, 0], [0, 2, 0]),
        "C_7": ([1, 6, 3, 4], [2, 6, 3, 5], [2, 5, 3, 4], [0, 4, 3, 4], [0, -4, -1, -3], [0, 0, -2, -1]),
        "Cbar_7": ([3, 6, 1], [0, 2, 4], [5, 6, 1], [0, 1, 0], [0, -2, 0], [0, 1, 0]),
    }

    clique3_md: dict[str, dict] = {}
    p3_md_same_cert: dict[str, dict] = {}
    for name, (Ai, Bi, Ci, ae, be, ge) in certs.items():
        T_cl = build_clique3_support(graphs[name])
        T_p3 = build_p3_support(graphs[name])
        clique3_md[name] = verify_monomial_degeneration(T_cl, Ai, Bi, Ci, ae, be, ge)
        assert clique3_md[name]["valid"], f"Clique3 cert failed on {name}: {clique3_md[name]}"
        p3_md_same_cert[name] = verify_monomial_degeneration(T_p3, Ai, Bi, Ci, ae, be, ge)

    # Also build product monomial-degeneration certificates for C5_sq (<9>), C7_sq (<16>), C7_x_Cbar7 (<12>)!
    def tensor_md_cert(n2: int, c1: tuple, c2: tuple) -> tuple:
        A1, B1, C1, a1, b1, g1 = c1
        A2, B2, C2, a2, b2, g2 = c2
        # To prevent cross-term collisions, scale c1 exponents by M > max|a2+b2+g2|!
        scale = max(abs(x) for x in a2) + max(abs(x) for x in b2) + max(abs(x) for x in g2) + 2
        Ap, Bp, Cp, ap, bp, gp = [], [], [], [], [], []
        for i in range(len(A1)):
            for j in range(len(A2)):
                Ap.append(A1[i] * n2 + A2[j])
                Bp.append(B1[i] * n2 + B2[j])
                Cp.append(C1[i] * n2 + C2[j])
                ap.append(scale * a1[i] + a2[j])
                bp.append(scale * b1[i] + b2[j])
                gp.append(scale * g1[i] + g2[j])
        return Ap, Bp, Cp, ap, bp, gp

    for pname, g1, g2 in (("C5_sq", "C_5", "C_5"), ("C7_sq", "C_7", "C_7"), ("C7_x_Cbar7", "C_7", "Cbar_7")):
        n2 = graphs[g2].shape[0]
        Ap, Bp, Cp, ap, bp, gp = tensor_md_cert(n2, certs[g1], certs[g2])
        # Verify directly against product adjacency A_p without allocating 49^3? 49^3 = 117,649 bytes = trivial!
        T_cl_p = build_clique3_support(graphs[pname])
        clique3_md[pname] = verify_monomial_degeneration(T_cl_p, Ap, Bp, Cp, ap, bp, gp)
        assert clique3_md[pname]["valid"], f"Product cert failed on {pname}"

    # Verify explicitly on C_7 with RANDOM COMPLEX nonzero coefficients on all clique triples
    # that eps -> 0 converges to diag(c_{122}, c_{665}, c_{333}, c_{454})!
    rng = np.random.default_rng(7)
    T_cl_c7 = build_clique3_support(graphs["C_7"])
    T_val_c7 = T_cl_c7 * (rng.normal(size=T_cl_c7.shape) + 1j * rng.normal(size=T_cl_c7.shape))
    Ai, Bi, Ci, ae, be, ge = certs["C_7"]
    eps = 1e-4
    sub_mat = np.zeros((4, 4, 4), dtype=np.complex128)
    for i in range(4):
        for j in range(4):
            for k in range(4):
                sub_mat[i, j, k] = T_val_c7[Ai[i], Bi[j], Ci[k]] * (eps ** (ae[i] + be[j] + ge[k]))
    diag_target = np.array([T_val_c7[Ai[i], Bi[i], Ci[i]] for i in range(4)])
    offdiag_max_err = max(
        abs(sub_mat[i, j, k]) for i in range(4) for j in range(4) for k in range(4) if not (i == j == k)
    )
    diag_max_err = float(np.max(np.abs(np.array([sub_mat[i, i, i] for i in range(4)]) - diag_target)))
    assert diag_max_err < 1e-14 and offdiag_max_err < 1e-3

    # 3. Signed/complex P_3-fitting 3-tensors T_{ijk} = M_{ij} M_{jk} (breaking Bucket 24 0-1!)
    p3_tensor_results: dict[str, dict] = {}
    p3_f13_vals: dict[str, float] = {}
    for name in ("Kbar_2", "Kbar_3", "Kbar_4", "K_2", "P_6", "C_5", "C_7", "Cbar_7"):
        M = lovasz_optimal_M(graphs[name])
        T_p3_val = M[:, :, None] * M[None, :, :]
        res = tensor_flattening_ranks_and_entropy(T_p3_val)
        p3_tensor_results[name] = res
        p3_f13_vals[name] = float(res["F_1_3_moment_polytope_LB"])

    # Compute exact product values for C5_sq, C7_sq, C7_x_Cbar7 by multiplicativity of F_{1/3} on tensor products!
    p3_f13_vals["C5_sq"] = p3_f13_vals["C_5"] ** 2
    p3_f13_vals["C7_sq"] = p3_f13_vals["C_7"] ** 2
    p3_f13_vals["C7_x_Cbar7"] = p3_f13_vals["C_7"] * p3_f13_vals["Cbar_7"]

    # Also test signed NON-0-1 clique3 tensor on C_7: T_{iii}=1, T_{i,i,i+-1}=c for c in {-1, -0.5, 0.5, 1.0}
    signed_clique3_c7 = {}
    for c_val in (-1.0, -0.5, 0.5, 1.0):
        n = 7
        T_sc = np.zeros((n, n, n), dtype=float)
        for i in range(n):
            T_sc[i, i, i] = 1.0
            for j in ((i - 1) % n, (i + 1) % n):
                T_sc[i, i, j] = c_val
                T_sc[i, j, i] = c_val
                T_sc[j, i, i] = c_val
        res_sc = tensor_flattening_ranks_and_entropy(T_sc)
        signed_clique3_c7[f"c={c_val}"] = res_sc

    # 4. Initial-ideal / monomial-ideal functors of edge ideal I(G) and clique ideal I(Gbar)
    initial_ideal_stats: dict[str, dict] = {}
    krull_vals: dict[str, float] = {}
    mult_vals: dict[str, float] = {}
    clique_count_vals: dict[str, float] = {}
    for name, A in graphs.items():
        n = A.shape[0]
        krull_vals[name] = float(ao[name]["alpha"])
        if n <= 25:
            ind_sets = all_independent_sets(A)
            cliq_sets = all_independent_sets(build_complement(A))
            mult_vals[name] = float(ao[name]["alpha_max_count"])
            clique_count_vals[name] = float(len(cliq_sets))
            initial_ideal_stats[name] = {
                "krull_dim_R_mod_IG": ao[name]["alpha"],
                "multiplicity_deg_R_mod_IG": ao[name]["alpha_max_count"],
                "num_ind_sets_IG1": len(ind_sets),
                "dim_clique_ring_K[x]/(I_Gbar+x_i^2)": len(cliq_sets),
                "in_w_IG_equals_IG": True,
            }
        else:
            initial_ideal_stats[name] = {
                "krull_dim_R_mod_IG": ao[name]["alpha"],
                "in_w_IG_equals_IG": True,
                "note": "I(G) is already monomial so in_w(I(G))=I(G) for every term order w.",
            }

    md_lb_vals = {k: float(v["r"]) for k, v in clique3_md.items()}

    return {
        "bucket24_idempotence_proof": b24_proof,
        "clique3_monomial_degeneration_non_01_invariant": {
            "theorem": "S30-3C.1 monomial degenerations hold for ALL nonzero complex/Puiseux coefficients on the clique support (not just 0-1 scalars!), forcing Phi(T_C7^{(3)}) >= 4, Phi(T_C5^{(3)}) >= 3, Phi(T_Cbar7^{(3)}) >= 3.",
            "certificates": {k: {kk: vv for kk, vv in v.items() if kk != "bad_offdiag"} for k, v in clique3_md.items()},
            "random_complex_C7_eps_1e4_test": {
                "diag_max_err": diag_max_err,
                "offdiag_max_err": float(offdiag_max_err),
            },
            "values_monomial_degen_lower_bounds": md_lb_vals,
            "gates": evaluate_gates("Clique3 monomial-degen LB (any nonzero K*)", md_lb_vals),
            "verdict": "KILLED (Breaks 0-1 scalar hypothesis of Bucket 24, yet <4> <=_deg T_C7^{(3)} persists for ALL nonzero coefficients -> fails Gates 2 & 3!)",
        },
        "p3_support_same_cert_check": {
            k: {"valid": v["valid"], "bad_offdiag_total": v["bad_offdiag_total"], "offdiag_min_exp": v["offdiag_min_exp"]}
            for k, v in p3_md_same_cert.items()
        },
        "signed_P3_product_3tensor_T_Mij_Mjk": {
            "definition": "T_{ijk} = M_{ij} M_{jk} using Lovasz-optimal non-0-1 matrix M (real/signed, breaks Bucket 24 scalar 0-1!)",
            "results": p3_tensor_results,
            "values_F13_moment_polytope_LB": p3_f13_vals,
            "gates": evaluate_gates("P3 Lovasz T_{ijk}=M_{ij}M_{jk} F_{1/3} LB", p3_f13_vals),
            "verdict": "KILLED (Passes Gates 1 & 2, fails Gate 3: C_7 F_{1/3} LB = %.6f >> 3.317667; flattening rank >= minrk_C(C_7) = 4; Bucket 2 orbit sup = 5.5934!)"
            % p3_f13_vals["C_7"],
        },
        "signed_clique3_C7_sweep": signed_clique3_c7,
        "initial_ideal_monomial_functors": {
            "edge_ideal_stats": initial_ideal_stats,
            "krull_dim_values": krull_vals,
            "krull_dim_gates": evaluate_gates("Krull dim R/I(G) (= alpha)", krull_vals),
            "multiplicity_verdict": "KILLED (Gate 1 validity: deg(R/I(Kbar_m)) = 1 < m)",
            "clique_ring_dim_verdict": "KILLED (Gate 1 submultiplicativity: C_5 = 11, C5_sq = 251 > 121 = 11^2)",
            "initial_ideal_verdict": "TRIVIAL (I(G) is already monomial => in_w(I(G)) = I(G) for every term order w)",
        },
    }


def main() -> int:
    t0 = time.monotonic()
    graphs = build_suite()
    ao = exact_alpha_omega_for_suite(graphs)

    fam_a = family_a_hyperfield_and_valuation_ranks(graphs, ao)
    fam_b = family_b_newton_polytope_functors(graphs, ao)
    fam_c = family_c_monomial_degeneration_and_initial_ideals(graphs, ao)

    # Check Kbar_2, Kbar_3, Kbar_4 summary table across ALL tested functors
    summary_table = [
        {
            "functor": "rk_TS (Bucket 28)",
            "values": fam_a["bucket28_TS_explicit_kill"]["values_upper_bounds"],
            "all_gates_passed": fam_a["bucket28_TS_explicit_kill"]["gates"]["all_gates_passed"],
            "closest_buckets": [28],
            "kill_reason": "Gate 1 validity (Kbar_4 <= 3 < 4; asymptotic O(log m))",
        },
        {
            "functor": "minrk_strict (= chi_bar)",
            "values": fam_a["test_1A_strict_valuation_rank"]["values"],
            "all_gates_passed": fam_a["test_1A_strict_valuation_rank"]["gates"]["all_gates_passed"],
            "closest_buckets": [1, 28],
            "kill_reason": "Gate 3 (C_7=4; chi_bar_f=3.5 > 3.317667)",
        },
        {
            "functor": "minrk_tdet (Gondran-Minoux)",
            "values": fam_a["test_1B_tropical_determinant_rank"]["values"],
            "all_gates_passed": fam_a["test_1B_tropical_determinant_rank"]["gates"]["all_gates_passed"],
            "closest_buckets": [2, 28],
            "kill_reason": "Gate 3 (C_7=4 > 3.317667 proved unconditionally)",
        },
        {
            "functor": "minrk_Kap (Kapranov / valued field)",
            "values": fam_a["test_1C_kapranov_valued_field_rank"]["values_lower_bounded_for_products"],
            "all_gates_passed": fam_a["test_1C_kapranov_valued_field_rank"]["gates"]["all_gates_passed"],
            "closest_buckets": [2, 16, 28],
            "kill_reason": "Gate 3 (C_7=4; H_f^K(C_7)=3.5 > 3.317667)",
        },
        {
            "functor": "F_MV (F23-C1: N!*MV(STAB,STABbar,Delta^{N-2}))",
            "values": fam_b["F23_C1_complementary_mixed_volume"]["values"],
            "all_gates_passed": fam_b["F23_C1_complementary_mixed_volume"]["gates"]["all_gates_passed"],
            "closest_buckets": [1, 28],
            "kill_reason": "Gate 1 submult (C5_sq=20>16, C7_sq=40>36, C7xCbar7=42>36) & Gate 3 (C_7=6)",
        },
        {
            "functor": "F_vol_root ((N!*Vol(STAB))^{1/N})",
            "values": fam_b["F_vol_root_STAB"]["values_measured"],
            "all_gates_passed": False,
            "closest_buckets": [1],
            "kill_reason": "Gate 1 validity (Kbar_m = (m!)^{1/m} < m for all m>=2)",
        },
        {
            "functor": "F_MV_QSTAB (chi_bar_f * chi_f)",
            "values": fam_b["F_MV_QSTAB"]["values"],
            "all_gates_passed": fam_b["F_MV_QSTAB"]["gates"]["all_gates_passed"],
            "closest_buckets": [1],
            "kill_reason": "Gate 3 (C_7 = 49/6 = 8.1667 > 3.317667)",
        },
        {
            "functor": "AT(Gbar) (Newt(f_Gbar))",
            "values": fam_b["F_AT_graph_polynomial_Newt"]["values"],
            "all_gates_passed": fam_b["F_AT_graph_polynomial_Newt"]["gates"]["all_gates_passed"],
            "closest_buckets": [1],
            "kill_reason": "Gate 3 (C_7 >= 4 > 3.317667)",
        },
        {
            "functor": "Clique3 monomial-degen LB (any nonzero K*)",
            "values": fam_c["clique3_monomial_degeneration_non_01_invariant"]["values_monomial_degen_lower_bounds"],
            "all_gates_passed": fam_c["clique3_monomial_degeneration_non_01_invariant"]["gates"]["all_gates_passed"],
            "closest_buckets": [14, 24],
            "kill_reason": "Gates 2 & 3 (<4> <=_deg T_C7^{(3)} => C_7>=4, C_5>=3, Cbar_7>=3)",
        },
        {
            "functor": "P3 Lovasz T_{ijk}=M_{ij}M_{jk} F_{1/3} LB",
            "values": fam_c["signed_P3_product_3tensor_T_Mij_Mjk"]["values_F13_moment_polytope_LB"],
            "all_gates_passed": fam_c["signed_P3_product_3tensor_T_Mij_Mjk"]["gates"]["all_gates_passed"],
            "closest_buckets": [2, 8, 24],
            "kill_reason": f"Gate 3 (C_7 F_{{1/3}} LB = {fam_c['signed_P3_product_3tensor_T_Mij_Mjk']['values_F13_moment_polytope_LB']['C_7']:.4f} > 3.317667; flattening rank >= 4; Bucket 2 orbit sup = 5.5934)",
        },
        {
            "functor": "Krull dim R/I(G) (= alpha)",
            "values": fam_c["initial_ideal_monomial_functors"]["krull_dim_values"],
            "all_gates_passed": fam_c["initial_ideal_monomial_functors"]["krull_dim_gates"]["all_gates_passed"],
            "closest_buckets": [1],
            "kill_reason": "Gate 1 submult (C5_sq=5>4, C7_sq=10>9) & Gate 2 (C_5=2<sqrt(5))",
        },
    ]

    output = {
        "agent": "p1_ag_w3",
        "pod": "pod1_transplant",
        "subteam": "algebraic_geometry",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "graph_alpha_omega": ao,
        "summary_table": summary_table,
        "family_A_valuation_and_hyperfields": fam_a,
        "family_B_newton_polytope_and_BKK": fam_b,
        "family_C_monomial_degeneration_and_initial_ideals": fam_c,
    }

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    print(f"p1_ag_w3 completed in {output['runtime_seconds']}s")
    for row in summary_table:
        print(f"  - {row['functor']}: passed={row['all_gates_passed']} | {row['kill_reason']}")
    print(f"Wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
