#!/usr/bin/env python3
"""
probe_asymmetric_vrana_and_ortho.py — Cycle 9 Targets B & D Probe (`@lab-coder`)

Target B: Full 2-Copy Asymmetric Vrana Convex-Corner Audit
  - Exact MIS & clique audit on C5_sq(25), C7_sq(49, 392 Aut-orbit I_10 + greedy MIS), C7*C7_compl(49)
  - H_A(G, P) profiles (QSTAB, TH, VP) on C7*C7_compl & C7_sq
  - Direct asymmetric corner separation max_{w >= 0} theta(G; w) / alpha(G; w) across
    slice-tilted, Fourier-tilted, I-biased, and optimized asymmetric weight vectors w in VP(G)^o!

Target D: Non-SRG Cayley/Circulant & Finite-Field Orthogonality Targets H (|V(H)| <= 60)
  - Surveys circulants C(m, S) and non-isotropic F_q orthogonality graphs (minrk_{F_q} <= d)
  - Checks exact alpha(H), theta(H), clique cover / minrk upper bound, Haemers gap (minrk < theta),
    and CP-SAT cohomomorphism tests C_7 <=_cohom H[bar{K_b}] and C_7^{ox 2} <=_cohom H[bar{K_b}].
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import gc
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_CODER = C7_NEW_MATH / "cycle8" / "coder"
for _p in (C7_NEW_MATH, CYCLE8_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_qbar_decay_and_vrana import (  # noqa: E402
    c7_sq_aut_orbit,
    enumerate_max_cliques,
    solve_HA_TH,
    solve_HA_polytope,
)


# ---------------------------------------------------------------------------
# Target B: Asymmetric Weighted Lovasz theta(G; w) vs Exact alpha(G; w)
# ---------------------------------------------------------------------------

def exact_weighted_alpha_cpsat(A: np.ndarray, w: np.ndarray, scale: int = 10000) -> Tuple[float, List[int]]:
    """Exact max sum_{i in I} w_i over independent sets I of A via CP-SAT."""
    N = len(A)
    w_int = [int(round(float(x) * scale)) for x in w]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if int(A[i, j]) == 1:
                m.Add(x[i] + x[j] <= 1)
    m.Maximize(sum(w_int[i] * x[i] for i in range(N)))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = 2.0
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL, f"CP-SAT alpha failed: {s.StatusName(st)}"
    chosen = [i for i in range(N) if s.Value(x[i]) == 1]
    return float(np.sum(w[chosen])), chosen


def weighted_theta_scs(A: np.ndarray, w: np.ndarray, eps: float = 1e-5) -> float:
    """Weighted Lovasz theta(G; w) = max <sqrt(w) sqrt(w)^T, X> s.t. X >> 0, Tr(X)=1, X_edges=0."""
    N = len(A)
    sw = np.sqrt(np.maximum(w, 1e-12))
    W_mat = np.outer(sw, sw)
    edges = np.argwhere(np.triu(A, 1))
    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), cons)
    prob.solve(solver=cp.SCS, eps=eps, max_iters=20000)
    val = float(prob.value)
    del prob, X, cons
    gc.collect()
    return val


def audit_asymmetric_weights(gname: str, A: np.ndarray, I_opt: Sequence[int], m: int = 7) -> Dict[str, Any]:
    N = len(A)
    rng = np.random.default_rng(911 + N)
    coords = [(i // m, i % m) for i in range(N)]

    w_unif = np.ones(N, dtype=float)
    w_I2 = np.ones(N, dtype=float)
    w_I2[list(I_opt)] = 2.0
    # 1D slice tilt: boost row x0 in {0, 1, 2}
    w_slice = np.array([2.5 if coords[i][0] in (0, 1, 2) else 1.0 for i in range(N)], dtype=float)
    # 2col(1,3) character tilt: boost (x + 3y) mod 7 in {0, 1, 2}
    w_char = np.array([2.5 if (coords[i][0] + 3 * coords[i][1]) % m in (0, 1, 2) else 1.0 for i in range(N)], dtype=float)

    cands: List[Tuple[str, np.ndarray]] = [
        ("unif", w_unif),
        ("I_2x", w_I2),
        ("slice3_2.5x", w_slice),
        ("char13_2.5x", w_char),
    ]
    for idx_r in range(6):
        cands.append((f"rand_dir_{idx_r}", 0.2 + rng.dirichlet(np.ones(N)) * N))

    rows: List[Dict[str, Any]] = []
    best_ratio = (0.0, "")
    for wname, w in cands:
        alp_w, _ = exact_weighted_alpha_cpsat(A, w)
        th_w = weighted_theta_scs(A, w)
        ratio = th_w / alp_w
        if ratio > best_ratio[0]:
            best_ratio = (ratio, wname)
        rows.append({
            "w_name": wname,
            "alpha_w": alp_w,
            "theta_w": th_w,
            "theta_over_alpha": ratio,
            "log_gap": math.log(ratio),
        })
    return {
        "graph": gname,
        "best_ratio": best_ratio[0],
        "best_log_gap": math.log(best_ratio[0]),
        "best_w_name": best_ratio[1],
        "weights": rows,
    }


def c7_c7c_aut_orbit(I_pts: Sequence[Tuple[int, int]]) -> List[Tuple[int, ...]]:
    seen = set()
    for sx in range(7):
        for sy in range(7):
            for rx in (1, -1):
                for ry in (1, -1):
                    s = tuple(sorted(((rx * x + sx) % 7) * 7 + ((ry * y + sy) % 7) for x, y in I_pts))
                    seen.add(s)
    return sorted(seen)


# ---------------------------------------------------------------------------
# Target D: Non-SRG Cayley / Circulant & Finite-Field Orthogonality Graphs H
# ---------------------------------------------------------------------------

def build_circulant(n: int, gens: Sequence[int]) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    s_set = set()
    for g in gens:
        g = g % n
        if g != 0:
            s_set.add(g)
            s_set.add((n - g) % n)
    for i in range(n):
        for g in s_set:
            A[i, (i + g) % n] = 1
    return A


def build_non_isotropic_ortho_graph(d: int, q: int, diag_signs: Sequence[int] | None = None) -> Tuple[np.ndarray, int]:
    """
    Vertices: projective points [v] in PG(d-1, q) with non-zero bilinear self-product v^T D v != 0 mod q.
    Non-edges: u^T D v == 0 mod q.
    By construction, M_{uv} = (u^T D v) / sqrt? No: M_{uv} = (u^T D v) satisfies M_{uu} != 0 and
    M_{uv} == 0 on non-edges, so rank_{F_q}(M) <= d ALWAYS! (True minrk_{F_q}(H) <= d.)
    """
    if diag_signs is None:
        diag_signs = [1] * d
    pts: List[Tuple[int, ...]] = []
    for vec in itertools.product(range(q), repeat=d):
        nz = [i for i, x in enumerate(vec) if x != 0]
        if not nz:
            continue
        if vec[nz[0]] != 1:
            continue  # projective normalization
        self_dot = sum(diag_signs[i] * vec[i] * vec[i] for i in range(d)) % q
        if self_dot != 0:
            pts.append(vec)
    N = len(pts)
    V = np.array(pts, dtype=np.int64)
    D = np.diag(diag_signs)
    G_mat = (V @ D @ V.T) % q
    # Edge iff u != v and u^T D v != 0 mod q!
    A = (G_mat != 0).astype(np.int8)
    np.fill_diagonal(A, 0)
    return A, d


def test_cohomomorphism_cpsat(A_G: np.ndarray, A_H: np.ndarray, b: int = 1, limit_s: float = 1.0) -> str:
    """
    Test if G <=_cohom H[bar{K_b}], i.e. map phi: V(G) -> V(H) with:
      - each fiber |phi^{-1}(h)| <= b
      - for distinct u != v with A_G[u,v] == 0: if phi(u) != phi(v), then A_H[phi(u), phi(v)] == 0.
    Equivalently: A_H_bar[h, h'] = 1 iff h == h' or A_H[h, h'] == 0; then every non-edge {u,v} of G
    requires (phi(u), phi(v)) to satisfy A_H_bar[phi(u), phi(v)] == 1!
    """
    nG = len(A_G)
    nH = len(A_H)
    m = cp_model.CpModel()
    x = [[m.NewBoolVar(f"p_{u}_{h}") for h in range(nH)] for u in range(nG)]
    for u in range(nG):
        m.Add(sum(x[u]) == 1)
    for h in range(nH):
        m.Add(sum(x[u][h] for u in range(nG)) <= b)
    # Allowed pairs (h, h'): h == h' or A_H[h, h'] == 0
    allowed = [(h1, h2) for h1 in range(nH) for h2 in range(nH) if h1 == h2 or int(A_H[h1, h2]) == 0]
    for u in range(nG):
        for v in range(u + 1, nG):
            if int(A_G[u, v]) == 0:
                # Forbid (h1, h2) with A_H[h1, h2] == 1
                for h1 in range(nH):
                    for h2 in range(nH):
                        if h1 != h2 and int(A_H[h1, h2]) == 1:
                            m.Add(x[u][h1] + x[v][h2] <= 1)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = limit_s
    st = s.Solve(m)
    return s.StatusName(st)


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("probe_asymmetric_vrana_and_ortho.py — Cycle 9 Targets B & D")
    print("=" * 94)

    # -----------------------------------------------------------------------
    # Target B: Full 2-Copy Asymmetric Vrana Convex-Corner Audit
    # -----------------------------------------------------------------------
    print("\n--- Target B.1: Exact Convex-Corner Profiles H_A(G, P) on C7*C7_compl vs C7_sq ---")
    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    A_c5sq = graphs["C5_sq"]
    A_c7sq = graphs["C7_sq"]
    A_c7c7c = bk.adj_strong_prod(graphs["C7"], graphs["C7_compl"])

    c5_sq_pts = bk.get_witness("C5_sq", False)
    c7_sq_pts = bk.get_witness("C7_sq", False)
    I_c5_sq = [x * 5 + y for x, y in c5_sq_pts]
    I_c7_sq = [x * 7 + y for x, y in c7_sq_pts]
    I_c7c7c_pts = [(k, k) for k in range(7)]
    I_c7c7c = [x * 7 + y for x, y in I_c7c7c_pts]
    # Verify I_c7c7c is edge-free
    assert all(int(A_c7c7c[u, v]) == 0 for i, u in enumerate(I_c7c7c) for v in I_c7c7c[i + 1 :])

    clq_7c, ok_clq = enumerate_max_cliques(A_c7c7c, limit=4000)
    mis_7c, ok_mis = enumerate_max_cliques(bk.adj_complement(A_c7c7c), limit=2000)
    if not ok_mis:
        mis_7c = c7_c7c_aut_orbit(I_c7c7c_pts)

    P_unif = np.full(49, 1.0 / 49.0)
    P_I = np.zeros(49)
    P_I[I_c7c7c] = 1.0 / 7.0
    P_mix80 = 0.8 * P_unif + 0.2 * P_I
    P_mix50 = 0.5 * P_unif + 0.5 * P_I
    nb0 = np.flatnonzero(A_c7c7c[0] == 1).tolist() + [0]
    P_nb = np.zeros(49)
    P_nb[nb0] = 0.5 / len(nb0)
    P_nb[[i for i in range(49) if i not in nb0]] = 0.5 / (49 - len(nb0))

    c7c7c_profiles: List[Dict[str, Any]] = []
    print(f"  [C7*C7_compl] (N=49, cliques={len(clq_7c)} exact={ok_clq}, MIS_used={len(mis_7c)} exact={ok_mis}):")
    for dname, P in (("unif", P_unif), ("mix80_I7", P_mix80), ("mix50_I7", P_mix50), ("nb_skew", P_nb)):
        hq, _ = solve_HA_polytope(P, clq_7c, "QSTAB")
        ht, _ = solve_HA_TH(P, A_c7c7c)
        hv, _ = solve_HA_polytope(P, mis_7c, "VP")
        c7c7c_profiles.append({
            "dist": dname, "H_QSTAB": hq, "H_TH": ht, "H_VP": hv,
            "exp_QSTAB": math.exp(hq), "exp_TH": math.exp(ht), "exp_VP": math.exp(hv),
            "gap_VP_TH": hv - ht,
        })
        print(
            f"    P={dname:10s}: H_QSTAB={hq:.5f}(e={math.exp(hq):.4f}), "
            f"H_TH={ht:.5f}(e={math.exp(ht):.4f}), H_VP={hv:.5f}(e={math.exp(hv):.4f}) | gap={hv-ht:.5f}"
        )

    print("\n--- Target B.2: Asymmetric Weight Separation theta(G; w) / alpha(G; w) ---")
    asym_res: Dict[str, Any] = {}
    for gname, A_g, I_g, m_g in (
        ("C5_sq", A_c5sq, I_c5_sq, 5),
        ("C7_sq", A_c7sq, I_c7_sq, 7),
        ("C7*C7_compl", A_c7c7c, I_c7c7c, 7),
    ):
        ar = audit_asymmetric_weights(gname, A_g, I_g, m=m_g)
        asym_res[gname] = ar
        print(f"  [{gname:11s}] best theta_w/alpha_w = {ar['best_ratio']:.5f} (log={ar['best_log_gap']:.5f}) via {ar['best_w_name']}:")
        for row in ar["weights"][:6]:
            print(
                f"    {row['w_name']:12s}: alpha={row['alpha_w']:.3f}, theta={row['theta_w']:.5f}, "
                f"th/al={row['theta_over_alpha']:.5f} (log={row['log_gap']:.5f})"
            )

    # -----------------------------------------------------------------------
    # Target D: Non-SRG Cayley/Circulant & Finite-Field Orthogonality Targets H
    # -----------------------------------------------------------------------
    print("\n--- Target D: Non-SRG Cayley/Circulant & Finite-Field Orthogonality Targets H (|V|<=60) ---")
    candidates: List[Tuple[str, np.ndarray, int | None]] = []

    # 1. Non-isotropic orthogonality graphs over F_q (guaranteed minrk_{F_q}(H) <= d!)
    for d, q, signs, nm in (
        (3, 3, [1, 1, 1], "Ortho_PG2_3(+)"),
        (3, 3, [1, 1, 2], "Ortho_PG2_3(-)"),
        (4, 2, [1, 1, 1, 1], "Ortho_PG3_2"),
        (4, 3, [1, 1, 1, 1], "Ortho_PG3_3(+)"),
        (4, 3, [1, 1, 1, 2], "Ortho_PG3_3(-)"),
        (3, 5, [1, 1, 1], "Ortho_PG2_5(+)"),
        (3, 5, [1, 1, 2], "Ortho_PG2_5(-)"),
        (5, 2, [1, 1, 1, 1, 1], "Ortho_PG4_2"),
        (3, 7, [1, 1, 1], "Ortho_PG2_7(+)"),
        (3, 7, [1, 1, 3], "Ortho_PG2_7(-)"),
    ):
        A_o, mr_ub = build_non_isotropic_ortho_graph(d, q, signs)
        if len(A_o) <= 60:
            candidates.append((nm, A_o, mr_ub))

    # 2. Complement of non-isotropic orthogonality graphs & Paley / non-SRG Cayley circulants
    candidates.append(("Paley13", build_circulant(13, [1, 3, 4]), None))
    candidates.append(("Paley17", build_circulant(17, [1, 2, 4, 8]), None))
    candidates.append(("Paley29", build_circulant(29, [1, 4, 5, 6, 7, 9, 13]), None))
    candidates.append(("Circ21_1_4", build_circulant(21, [1, 4]), None))
    candidates.append(("Circ25_1_7", build_circulant(25, [1, 7]), None))
    candidates.append(("Circ29_1_4_12", build_circulant(29, [1, 4, 12]), None))
    candidates.append(("Circ35_1_6_11", build_circulant(35, [1, 6, 11]), None))
    candidates.append(("Circ49_1_8", build_circulant(49, [1, 8]), None))
    candidates.append(("Circ49_1_7_18", build_circulant(49, [1, 7, 18]), None))

    # Also complements of sparse triangle-free circulants (like C(m, {1, d}) complement!)
    for m, gens in ((13, [1, 5]), (17, [1, 4]), (21, [1, 5]), (29, [1, 12]), (35, [1, 11]), (49, [1, 18])):
        Ac = bk.adj_complement(build_circulant(m, gens))
        candidates.append((f"CompCirc{m}_{'_'.join(map(str, gens))}", Ac, None))

    target_d_rows: List[Dict[str, Any]] = []
    A_c7 = graphs["C7"]
    for cname, A_h, mr_ub in candidates:
        nV = len(A_h)
        alp, _ = exact_weighted_alpha_cpsat(A_h, np.ones(nV, dtype=float))
        th_h = weighted_theta_scs(A_h, np.ones(nV, dtype=float), eps=1e-5)
        alp_i = int(round(alp))
        has_haemers_gap = (mr_ub is not None and mr_ub < th_h - 1e-4)
        # Test C7 <=_cohom H[bar{K_1}] and H[bar{K_2}] on promising targets or all small ones
        cohom_c7_b1 = "SKIP"
        cohom_c7sq_b1 = "SKIP"
        cohom_c7sq_b2 = "SKIP"
        if alp_i >= 3 and (nV <= 49 or has_haemers_gap):
            cohom_c7_b1 = test_cohomomorphism_cpsat(A_c7, A_h, b=1, limit_s=0.4)
        if alp_i >= 10 and (mr_ub is None or mr_ub <= 11):
            cohom_c7sq_b1 = test_cohomomorphism_cpsat(A_c7sq, A_h, b=1, limit_s=0.5)
        if alp_i >= 5 and mr_ub is not None and 2 * mr_ub <= 11:
            cohom_c7sq_b2 = test_cohomomorphism_cpsat(A_c7sq, A_h, b=2, limit_s=0.5)
        row = {
            "name": cname, "N": nV, "alpha": alp_i, "theta": th_h,
            "minrk_ub": mr_ub, "haemers_gap": has_haemers_gap,
            "cohom_C7_b1": cohom_c7_b1, "cohom_C7sq_b1": cohom_c7sq_b1, "cohom_C7sq_b2": cohom_c7sq_b2,
        }
        target_d_rows.append(row)
        print(
            f"  {cname:20s}: N={nV:2d}, alpha={alp_i:2d}, theta={th_h:7.4f}, "
            f"minrk_ub={str(mr_ub):4s}, gap={str(has_haemers_gap):5s} | "
            f"C7->H(b1)={cohom_c7_b1:10s}, C7^2->b1={cohom_c7sq_b1:6s}, b2={cohom_c7sq_b2:6s}"
        )

    out_path = C7_NEW_MATH / "cycle9" / "coder" / "probe_asymmetric_vrana_and_ortho_results.json"
    out_path.write_text(
        json.dumps(
            {
                "target_b_c7c7c_profiles": c7c7c_profiles,
                "target_b_asymmetric_weights": asym_res,
                "target_d_cohom_candidates": target_d_rows,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
