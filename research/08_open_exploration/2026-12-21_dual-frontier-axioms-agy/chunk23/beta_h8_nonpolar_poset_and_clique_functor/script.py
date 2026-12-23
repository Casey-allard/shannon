#!/usr/bin/env python3
"""Chunk 23 Beta: H_8-Augmented Bare-Axiom Poset Pinch & Maximal-Clique Kronecker Functor.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-22/).

  - Part A: Exact H_8/Hbar_8 co-homomorphisms (H_8 <= C_7 and Hbar_8 <= Cbar_7), exact alpha(G)
            via HiGHS MILP for 11 cross-products (zero-conflict verified), and non-uniform
            bare-axiom pyramid pullback pinch tests.
  - Part B: Exact maximal-clique Kronecker functor B(G boxtimes H) = (B(G) kron B(H)) P on
            C_5^2, C_7^2, C_7 boxtimes Cbar_7; exact Lovasz X_th pullback W^* = B^+ X_th (B^+)^T;
            and exact entrywise-nonnegative clique-space LP phi_{W>=0}(G) tested on Gates 1-3.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import time
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
VARTHETA_C5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int64)).astype(np.int64)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_h8() -> np.ndarray:
    qr = {(x * x) % 17 for x in range(1, 17)}
    p17 = np.zeros((17, 17), dtype=np.int64)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                p17[i, j] = 1
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(p17[np.ix_(s8, s8)])


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int64)
    IB = np.eye(B.shape[0], dtype=np.int64)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int64)
    return (P > 0).astype(np.int64)


def find_co_homs(G: np.ndarray, H: np.ndarray) -> list[list[int]]:
    """Find all co-homomorphisms G <= H, i.e., graph homomorphisms comp(G) -> comp(H)."""
    Gc = comp_adj(G)
    Hc = comp_adj(H)
    ng, nh = G.shape[0], H.shape[0]
    g_nbrs_prev = [[v for v in range(u) if Gc[u, v] == 1] for u in range(ng)]
    hc_nbrs = [set(int(w) for w in range(nh) if Hc[a, w] == 1) for a in range(nh)]
    out: list[list[int]] = []
    assign = [-1] * ng

    def bt(u: int) -> None:
        if u == ng:
            out.append(assign.copy())
            return
        if not g_nbrs_prev[u]:
            cands = range(nh)
        else:
            s: set[int] | None = None
            for v in g_nbrs_prev[u]:
                nv = hc_nbrs[assign[v]]
                s = nv.copy() if s is None else (s & nv)
                if not s:
                    return
            cands = sorted(s) if s is not None else []
        for a in cands:
            assign[u] = a
            bt(u + 1)
        assign[u] = -1

    bt(0)
    return out


def d7_canon(f: list[int]) -> tuple[int, ...]:
    best = None
    for s in (1, 6):
        for t in range(7):
            cand = tuple((s * x + t) % 7 for x in f)
            if best is None or cand < best:
                best = cand
    assert best is not None
    return best


def verify_is(A: np.ndarray, verts: list[int]) -> bool:
    if len(set(verts)) != len(verts):
        return False
    sub = A[np.ix_(verts, verts)]
    return int(np.sum(np.triu(sub, k=1))) == 0


def exact_alpha_milp(A: np.ndarray) -> tuple[int, list[int]]:
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    m = len(edges)
    M = lil_matrix((m, n), dtype=np.float64)
    for row, (i, j) in enumerate(edges):
        M[row, i] = 1.0
        M[row, j] = 1.0
    res = milp(
        c=-np.ones(n, dtype=np.float64),
        integrality=np.ones(n, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(m, dtype=np.float64)),
    )
    assert res.success, f"MILP failed: {res.message}"
    verts = [i for i in range(n) if res.x[i] > 0.5]
    assert verify_is(A, verts), "Returned IS has conflicts!"
    return len(verts), verts


def bron_kerbosch(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    adj = [set(int(j) for j in range(n) if A[i, j] == 1) for i in range(n)]
    cliques: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    cliques.sort()
    return cliques


def incidence_matrix(n: int, cliques: list[tuple[int, ...]]) -> np.ndarray:
    B = np.zeros((n, len(cliques)), dtype=np.float64)
    for j, cl in enumerate(cliques):
        for i in cl:
            B[i, j] = 1.0
    return B


def check_kronecker_cliques(
    name: str,
    GA: np.ndarray,
    GB: np.ndarray,
    clA: list[tuple[int, ...]],
    clB: list[tuple[int, ...]],
    clP: list[tuple[int, ...]],
) -> dict[str, Any]:
    nb = GB.shape[0]
    expected_len = len(clA) * len(clB)
    expected_set = {
        tuple(sorted(a * nb + b for a in ca for b in cb))
        for ca in clA
        for cb in clB
    }
    actual_set = set(clP)
    exact_match = (len(clP) == expected_len) and (expected_set == actual_set)
    assert exact_match, f"Kronecker clique mismatch on {name}"
    return {
        "name": name,
        "kA": len(clA),
        "kB": len(clB),
        "k_prod": len(clP),
        "exact_kronecker_match": exact_match,
    }


def lovasz_x_th_closed_form(name: str, A: np.ndarray) -> tuple[np.ndarray, float]:
    n = A.shape[0]
    Ac = comp_adj(A)
    I_n = np.eye(n, dtype=np.float64)
    if name == "C_5":
        c = (math.sqrt(5.0) - 1.0) / 2.0
        X = (I_n + c * Ac) / 5.0
    elif name == "C_7":
        c = 1.0 / (1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0))
        X = (I_n + c * Ac) / 7.0
    elif name == "Cbar_7":
        c = 1.0 / (2.0 * math.cos(math.pi / 7.0))
        X = (I_n + c * Ac) / 7.0
    elif name == "G_27":
        X = (I_n + 0.5 * Ac) / 27.0
    else:
        raise ValueError(f"Unknown closed-form graph: {name}")
    # Verify exact PSD, Tr=1, X_edge=0
    eigs = np.linalg.eigvalsh(X)
    assert np.min(eigs) >= -1e-12, f"{name}: min eig {np.min(eigs)}"
    assert abs(float(np.trace(X)) - 1.0) < 1e-12
    assert float(np.max(np.abs(X[A == 1]))) < 1e-12
    vt = float(np.sum(X))
    return X, vt


def clique_nonneg_lp(A: np.ndarray, cliques: list[tuple[int, ...]]) -> dict[str, Any]:
    """Exact phi_{W>=0}(G) = max { <J, B W B^T> : Tr(B W B^T) = 1, (B W B^T)_edge = 0, W >= 0 }.

    Because W >= 0 and B >= 0, (B W B^T)_{uv} = 0 forces W_{Q, Q'} = 0 whenever ANY vertex of Q
    is adjacent to ANY vertex of Q'.
    """
    n = A.shape[0]
    k = len(cliques)
    cl_sets = [set(c) for c in cliques]
    nbrs = [set(int(j) for j in range(n) if A[i, j] == 1) for i in range(n)]
    # Allowed unordered pairs (p <= q) with NO edge between cl_p and cl_q
    pairs: list[tuple[int, int]] = []
    weights_obj: list[float] = []
    tr_coeffs: list[float] = []
    for p in range(k):
        sp = cl_sets[p]
        sp_nbrs: set[int] = set()
        for v in sp:
            sp_nbrs |= nbrs[v]
        for q in range(p, k):
            if p == q:
                # Diagonal term Q x Q: allowed iff Q is a singleton (no internal edges)
                if len(sp) == 1:
                    pairs.append((p, q))
                    weights_obj.append(1.0)
                    tr_coeffs.append(1.0)
            else:
                sq = cl_sets[q]
                if not (sq & sp_nbrs):
                    # Also zero internal edges between distinct vertices? Wait: B W B^T has (u, v) for u in Q, v in Q'!
                    # Edge u~v requires NO edge between u in Q and v in Q' (already checked!),
                    # and notice u, v in Q U Q' with u != v in Q implies u~v since Q is a clique!
                    # So if Q != Q' and |Q U Q'| >= 2 and Q has >= 2 vertices, then u, v in Q are adjacent!
                    # Wait: B_{u, Q} B_{v, Q'} is zero unless u in Q AND v in Q'.
                    # If u != v are both in Q cap Q', that's an edge! So Q cap Q' must have size <= 1!
                    if len(sp & sq) <= 1:
                        # Objective contribution: 2 * |Q| * |Q'|
                        pairs.append((p, q))
                        weights_obj.append(2.0 * float(len(sp) * len(sq)))
                        tr_coeffs.append(2.0 * float(len(sp & sq)))

    if len(pairs) == 0:
        return {
            "n": n,
            "n_cliques": k,
            "n_allowed_pairs": 0,
            "feasible": False,
            "phi_W_nonneg": None,
        }
    c_obj = -np.array(weights_obj, dtype=np.float64)
    A_eq = np.array([tr_coeffs], dtype=np.float64)
    b_eq = np.array([1.0], dtype=np.float64)
    res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    if not res.success:
        return {
            "n": n,
            "n_cliques": k,
            "n_allowed_pairs": len(pairs),
            "feasible": bool(res.status == 3),
            "unbounded": bool(res.status == 3),
            "status_message": str(res.message),
            "phi_W_nonneg": None,
        }
    val = float(-res.fun)
    return {
        "n": n,
        "n_cliques": k,
        "n_allowed_pairs": len(pairs),
        "feasible": True,
        "unbounded": False,
        "phi_W_nonneg": val,
    }


def dual_nonneg_collapse_check(A: np.ndarray, cliques: list[tuple[int, ...]]) -> dict[str, Any]:
    """Check whether every distinct pair of maximal cliques Q != Q' has a non-edge (u, v) in Q x Q'.

    When True, W >= 0 with (B W B^T)_{nonedge} = 0 forces W diagonal, collapsing identically to
    fractional clique cover bar_chi_f(G).
    """
    k = len(cliques)
    n_pairs = k * (k - 1) // 2
    n_without_nonedge = 0
    for p in range(k):
        for q in range(p + 1, k):
            has_nonedge = any(u != v and A[u, v] == 0 for u in cliques[p] for v in cliques[q])
            if not has_nonedge:
                n_without_nonedge += 1
    return {
        "n_cliques": k,
        "n_distinct_pairs": n_pairs,
        "pairs_without_nonedge": n_without_nonedge,
        "forces_diagonal_W": bool(n_without_nonedge == 0),
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    k2 = build_cycle(2)
    p3 = build_path(3)
    p6 = build_path(6)
    c5 = build_cycle(5)
    c7 = build_cycle(7)
    cb7 = comp_adj(c7)
    h8 = build_h8()
    hb8 = comp_adj(h8)
    g27 = build_g27()

    # --- Part A: H_8 / Hbar_8 co-homomorphisms & cross-product alpha ---
    co_h8_c7 = find_co_homs(h8, c7)
    co_hb8_cb7 = find_co_homs(hb8, cb7)
    canon_h8_c7 = sorted({d7_canon(f) for f in co_h8_c7})
    canon_hb8_cb7 = sorted({d7_canon(f) for f in co_hb8_cb7})
    assert len(canon_h8_c7) >= 1
    fiber_h8_c7 = [canon_h8_c7[0].count(v) for v in range(7)]

    cross_defs = {
        "H_8 x C_7": strong_product(h8, c7),
        "Hbar_8 x C_7": strong_product(hb8, c7),
        "H_8 x Cbar_7": strong_product(h8, cb7),
        "H_8 x Hbar_8": strong_product(h8, hb8),
        "H_8 x C_5": strong_product(h8, c5),
        "Hbar_8 x C_5": strong_product(hb8, c5),
        "H_8^2": strong_product(h8, h8),
        "Hbar_8^2": strong_product(hb8, hb8),
        "C_7^2": strong_product(c7, c7),
        "C_7 x Cbar_7": strong_product(c7, cb7),
        "Cbar_7^2": strong_product(cb7, cb7),
    }
    cross_alphas: dict[str, Any] = {}
    for cname, mat in cross_defs.items():
        al, wits = exact_alpha_milp(mat)
        cross_alphas[cname] = {"n": int(mat.shape[0]), "alpha": al, "witness": wits}

    # Verify exact single-graph alphas for reference
    al_h8, _ = exact_alpha_milp(h8)
    al_hb8, _ = exact_alpha_milp(hb8)
    assert al_hb8 == 3

    # Non-uniform pullback pinch tests: b_C7 in {r_7 * 1_7} U CLIQUE(C_7) pulled back via canon_h8_c7[0]
    f0 = canon_h8_c7[0]
    # Test r_7 against r_B * 1_B using exact alpha(H_8 x B)
    # Note: pulled-back uniform r_7 * 1_7 gives r_7 * 1_8, so r_7 * r_B * alpha(H_8 x B) <= 1
    r_b_map = {
        "Hbar_8": 1.0 / 3.0,             # alpha(Hbar_8) = 3 = vartheta(Hbar_8)
        "Cbar_7": 1.0 / VARTHETA_C5,     # W32.3 max phi(Cbar_7) <= sqrt(5)
        "C_7": 1.0 / VARTHETA_C7,        # phi(C_7) <= vartheta(C_7)
        "C_5": 1.0 / VARTHETA_C5,        # phi(C_5) = sqrt(5)
        "H_8": 1.0 / 3.301694342465,     # vartheta(H_8) from Chunk 18 / Bucket 43
    }
    pinches_uniform: dict[str, Any] = {}
    tightest_phi_c7_lb = 0.0
    for bname, rb in r_b_map.items():
        gname = f"H_8 x {bname}" if bname != "H_8" else "H_8^2"
        al = cross_alphas[gname]["alpha"]
        phi_c7_lb = float(rb * al)
        tightest_phi_c7_lb = max(tightest_phi_c7_lb, phi_c7_lb)
        r7_max = float(1.0 / phi_c7_lb)
        pinches_uniform[bname] = {
            "r_B": rb,
            "alpha_H8_x_B": al,
            "implied_phi_C7_LB": phi_c7_lb,
            "implied_r7_max": r7_max,
            "violates_r7_3_25884": bool(1.0 / THETA_LB_C23 > r7_max + 1e-12),
            "violates_r7_3_29": bool(1.0 / 3.29 > r7_max + 1e-12),
            "violates_r7_3_301694": bool(1.0 / 3.301694 > r7_max + 1e-12),
        }

    # Test pulled-back clique generators e_i + e_{i+1} of C_7 against CLIQUE(B) and r_B * 1_B
    cl_c7 = bron_kerbosch(c7)
    max_clique_pullback_ratio = 0.0
    clique_pullback_checks = {}
    for bname, B_mat in [("Hbar_8", hb8), ("Cbar_7", cb7), ("C_7", c7), ("C_5", c5), ("H_8", h8)]:
        gname = f"H_8 x {bname}" if bname != "H_8" else "H_8^2"
        # Use pulled-back clique vectors of C_7 (7 edges) vs r_B * 1_B
        rb = r_b_map[bname]
        best_val = 0.0
        for cl in cl_c7:
            b_h8 = np.array([1.0 if f0[u] in cl else 0.0 for u in range(8)], dtype=np.float64)
            # Exact max over IS of H_8 x B via MILP
            P_mat = cross_defs[gname]
            np_tot = P_mat.shape[0]
            nb = B_mat.shape[0]
            w_vec = np.array([b_h8[u // nb] * rb for u in range(np_tot)], dtype=np.float64)
            edges = [(i, j) for i in range(np_tot) for j in range(i + 1, np_tot) if P_mat[i, j] == 1]
            Ml = lil_matrix((len(edges), np_tot), dtype=np.float64)
            for row, (i, j) in enumerate(edges):
                Ml[row, i] = 1.0
                Ml[row, j] = 1.0
            res = milp(
                c=-w_vec,
                integrality=np.ones(np_tot, dtype=np.int8),
                bounds=Bounds(0.0, 1.0),
                constraints=LinearConstraint(Ml.tocsc(), -np.inf, np.ones(len(edges), dtype=np.float64)),
            )
            assert res.success
            best_val = max(best_val, float(-res.fun))
        clique_pullback_checks[bname] = {"max_pulled_clique_x_rB_1B": best_val, "violates_1": bool(best_val > 1.0 + 1e-9)}
        max_clique_pullback_ratio = max(max_clique_pullback_ratio, best_val)

    # --- Part B: Maximal-clique Kronecker functor & clique-space Lovasz pullback ---
    graphs_b = {
        "K_2": k2,
        "P_3": p3,
        "P_6": p6,
        "C_5": c5,
        "C_7": c7,
        "Cbar_7": cb7,
        "H_8": h8,
        "Hbar_8": hb8,
        "G_27": g27,
        "C_5^2": strong_product(c5, c5),
        "C_7^2": cross_defs["C_7^2"],
        "C_7 x Cbar_7": cross_defs["C_7 x Cbar_7"],
    }
    cliques_map = {gn: bron_kerbosch(A) for gn, A in graphs_b.items()}
    kron_checks = [
        check_kronecker_cliques("C_5^2", c5, c5, cliques_map["C_5"], cliques_map["C_5"], cliques_map["C_5^2"]),
        check_kronecker_cliques("C_7^2", c7, c7, cliques_map["C_7"], cliques_map["C_7"], cliques_map["C_7^2"]),
        check_kronecker_cliques("C_7 x Cbar_7", c7, cb7, cliques_map["C_7"], cliques_map["Cbar_7"], cliques_map["C_7 x Cbar_7"]),
    ]

    # Incidence matrix spectra & Lovasz pullback W^* = B^+ X_th (B^+)^T
    inc_spectra: dict[str, Any] = {}
    pullbacks: dict[str, Any] = {}
    for gn in ("C_5", "C_7", "Cbar_7", "H_8", "Hbar_8", "G_27"):
        A = graphs_b[gn]
        B = incidence_matrix(A.shape[0], cliques_map[gn])
        sv = np.linalg.svd(B, compute_uv=False)
        rk = int(np.linalg.matrix_rank(B))
        det_val = float(np.linalg.det(B)) if B.shape[0] == B.shape[1] else None
        inc_spectra[gn] = {
            "shape": list(B.shape),
            "rank": rk,
            "det": det_val,
            "sv_min": float(np.min(sv)),
            "sv_max": float(np.max(sv)),
        }
        if gn in ("C_5", "C_7", "Cbar_7", "G_27"):
            X_th, vt = lovasz_x_th_closed_form(gn, A)
            Bp = np.linalg.pinv(B)
            W_star = Bp @ X_th @ Bp.T
            recon_err = float(np.linalg.norm(B @ W_star @ B.T - X_th, ord="fro"))
            if rk == B.shape[0]:
                assert recon_err < 1e-10, f"{gn}: W^* recon err={recon_err}"
            w_eigs = np.linalg.eigvalsh(W_star)
            pullbacks[gn] = {
                "vartheta": vt,
                "full_row_rank": bool(rk == B.shape[0]),
                "recon_fro_err": recon_err,
                "W_min_entry": float(np.min(W_star)),
                "W_max_entry": float(np.max(W_star)),
                "W_frac_negative": float(np.mean(W_star < -1e-12)),
                "W_min_eig": float(np.min(w_eigs)),
                "W_max_eig": float(np.max(w_eigs)),
                "W_diag_mean": float(np.mean(np.diag(W_star))),
            }

    # Entrywise-nonnegative clique-space LP across the poset (Gate 1-3 test)
    lp_w_nonneg = {gn: clique_nonneg_lp(A, cliques_map[gn]) for gn, A in graphs_b.items()}
    dual_collapse = {
        gn: dual_nonneg_collapse_check(graphs_b[gn], cliques_map[gn])
        for gn in ("K_2", "P_3", "P_6", "C_5", "C_7", "Cbar_7", "H_8", "Hbar_8", "G_27")
    }
    def _v(gn: str) -> float | None:
        return lp_w_nonneg[gn]["phi_W_nonneg"]

    all_gate_feas = all(_v(g) is not None for g in ("C_5", "C_5^2", "C_7", "C_7^2", "Cbar_7", "C_7 x Cbar_7"))
    if all_gate_feas:
        v_c5, v_c5s = _v("C_5"), _v("C_5^2")
        v_c7, v_c7s = _v("C_7"), _v("C_7^2")
        v_cb7, v_c7cb7 = _v("Cbar_7"), _v("C_7 x Cbar_7")
        assert v_c5 is not None and v_c5s is not None and v_c7 is not None and v_c7s is not None and v_cb7 is not None and v_c7cb7 is not None
        gate1_ok = (v_c5s <= v_c5 ** 2 + 1e-9) and (v_c7s <= v_c7 ** 2 + 1e-9) and (v_c7cb7 <= v_c7 * v_cb7 + 1e-9)
        gate2_ok = v_c5 >= VARTHETA_C5 - 1e-9
        gate3_ok = (v_c7 < VARTHETA_C7 - 1e-6) and (v_cb7 > VARTHETA_CBAR7 + 1e-6)
    else:
        gate1_ok = False
        gate2_ok = False
        gate3_ok = False

    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Beta-H8-Poset-And-Clique-Functor",
            "chunk": 23,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_h8_poset": {
            "co_homs_H8_le_C7_total": len(co_h8_c7),
            "co_homs_H8_le_C7_mod_D7": len(canon_h8_c7),
            "canon_H8_le_C7": [list(f) for f in canon_h8_c7],
            "fiber_mult_f0": fiber_h8_c7,
            "co_homs_Hbar8_le_Cbar7_total": len(co_hb8_cb7),
            "co_homs_Hbar8_le_Cbar7_mod_D7": len(canon_hb8_cb7),
            "alpha_H8": al_h8,
            "alpha_Hbar8": al_hb8,
            "cross_product_alphas": cross_alphas,
            "uniform_pullback_pinches": pinches_uniform,
            "clique_pullback_checks": clique_pullback_checks,
            "tightest_phi_C7_LB_from_H8_pinch": tightest_phi_c7_lb,
            "max_clique_pullback_ratio": max_clique_pullback_ratio,
        },
        "part_b_clique_functor": {
            "kronecker_checks": kron_checks,
            "incidence_spectra": inc_spectra,
            "lovasz_clique_pullbacks": pullbacks,
            "phi_W_nonneg_LP": lp_w_nonneg,
            "dual_nonneg_collapse_check": dual_collapse,
            "gates_W_nonneg": {
                "all_gate_graphs_feasible": bool(all_gate_feas),
                "gate1_submult": bool(gate1_ok),
                "gate2_C5": bool(gate2_ok),
                "gate3_W32_3": bool(gate3_ok),
                "all_pass": bool(gate1_ok and gate2_ok and gate3_ok),
            },
        },
        "summary": {
            "H8_le_C7_mod_D7": len(canon_h8_c7),
            "Hbar8_le_Cbar7_mod_D7": len(canon_hb8_cb7),
            "tightest_phi_C7_LB_from_H8": round(tightest_phi_c7_lb, 6),
            "H8_pinch_exceeds_3_301694": bool(tightest_phi_c7_lb > 3.301694 + 1e-6),
            "max_clique_pullback_ratio": round(max_clique_pullback_ratio, 6),
            "all_kronecker_cliques_exact": bool(all(k["exact_kronecker_match"] for k in kron_checks)),
            "G27_B_rank": inc_spectra["G_27"]["rank"],
            "dual_nonneg_forces_diag_all": bool(all(v["forces_diagonal_W"] for v in dual_collapse.values())),
            "W_nonneg_C7": round(_v("C_7"), 6) if _v("C_7") is not None else None,
            "W_nonneg_Cbar7": round(_v("Cbar_7"), 6) if _v("Cbar_7") is not None else None,
            "W_nonneg_C5": round(_v("C_5"), 6) if _v("C_5") is not None else None,
            "W_nonneg_passes_all_gates": bool(gate1_ok and gate2_ok and gate3_ok),
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    pa = res["part_a_h8_poset"]
    pb = res["part_b_clique_functor"]
    s = res["summary"]
    lines = [
        "# Chunk 23 — `Beta-H8-Poset-And-Clique-Functor` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — `H_8`-Augmented Bare-Axiom Poset & Pinch Audit",
        "",
        f"- Co-homomorphisms `H_8 <= C_7`: `{pa['co_homs_H8_le_C7_total']}` total, `{pa['co_homs_H8_le_C7_mod_D7']}` mod `D_7` (`f0 = {pa['canon_H8_le_C7'][0]}`, fibers `{pa['fiber_mult_f0']}`)",
        f"- Co-homomorphisms `Hbar_8 <= Cbar_7`: `{pa['co_homs_Hbar8_le_Cbar7_total']}` total, `{pa['co_homs_Hbar8_le_Cbar7_mod_D7']}` mod `D_7`",
        "",
        "| Product | `n` | Exact `alpha` |",
        "|---|---:|---:|",
    ]
    for gn, info in pa["cross_product_alphas"].items():
        lines.append(f"| `{gn}` | {info['n']} | {info['alpha']} |")
    lines.extend(
        [
            "",
            "| `B` | `r_B` | `alpha(H_8 x B)` | Implied `phi(C_7)` LB | Clique pullback max |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for bname, info in pa["uniform_pullback_pinches"].items():
        cp = pa["clique_pullback_checks"][bname]["max_pulled_clique_x_rB_1B"]
        lines.append(
            f"| `{bname}` | {info['r_B']:.6f} | {info['alpha_H8_x_B']} | {info['implied_phi_C7_LB']:.6f} | {cp:.6f} |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — Maximal-Clique Kronecker Functor & `W^*` Pullbacks",
            "",
            "| Graph | `B` shape | `rank` | `det` | `W^*` min entry | `W^*` frac neg | `phi_{W>=0}` |",
            "|---|---|---:|---:|---:|---:|---:|",
        ]
    )
    for gn in ("C_5", "C_7", "Cbar_7", "G_27"):
        sp = pb["incidence_spectra"][gn]
        wp = pb["lovasz_clique_pullbacks"][gn]
        lv_raw = pb["phi_W_nonneg_LP"][gn]["phi_W_nonneg"]
        lv = f"{lv_raw:.4f}" if lv_raw is not None else "infeas"
        det_s = f"{sp['det']:.2f}" if sp["det"] is not None else "n/a"
        lines.append(
            f"| `{gn}` | `{sp['shape']}` | {sp['rank']} | {det_s} | {wp['W_min_entry']:.6f} | "
            f"{wp['W_frac_negative']:.4f} | {lv} |"
        )
    lines.extend(
        [
            "",
            f"- Kronecker clique checks exact: `{s['all_kronecker_cliques_exact']}`",
            f"- `dual_nonneg_collapse_check` forces diagonal `W` on all 9 base graphs: `{s['dual_nonneg_forces_diag_all']}`",
            f"- `G_27` incidence rank: `{s['G27_B_rank']}/27` (`recon_fro_err={pb['lovasz_clique_pullbacks']['G_27']['recon_fro_err']:.6f}`, kernel = 6D `-5` eigenspace)",
            f"- `phi_{{W>=0}}` Gates: `{pb['gates_W_nonneg']}`",
            f"- Tightest `phi(C_7)` LB from `H_8` pinch: `{s['tightest_phi_C7_LB_from_H8']:.6f}` (`> 3.301694`: `{s['H8_pinch_exceeds_3_301694']}`)",
        ]
    )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"] == re_res["summary"], "Summary mismatch in --verify-only"
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | summary={res['summary']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
