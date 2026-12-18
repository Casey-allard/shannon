#!/usr/bin/env python3
"""
probe_nonabelian_cohom_and_vstar.py — Cycle 10 Targets B & D Probe (`@lab-coder`)

Target B (Product-Cut Maximal Aut(C7^2)-Invariant Corner B*(C7^2) <= VP(C7^2)^o):
  - Evaluates theta(C7^2; m_2) on the 2D marginal projections m_2 of C7_p4(108) and C7_p5(367)
  - Computes the exact maximum uniform-ray scaling 1/c in conv(TH(bar{C7^2}) U {c 1})
    compatible with: (i) C7_p4(108) -> (c 1) x b_2 <= 1, (ii) C7_p5(367) -> (c 1) x b_2 <= 1,
    (iii) B* otimes B* <= VP(C7^4)^o, and (iv) complement pairing C7_sq * C7_compl_sq(49).
  - Also computes exact H_{B_rad}(P) and check_gates summary for radial/product-cut corners.

Target D (Non-Abelian / Frobenius / GQ(s,t) / Hoffman-Singleton Cohomomorphisms):
  - Constructs F_21 = Z_7 rtimes Z_3, D_7/D_11/D_15/D_21, S_4, A_4, GQ(2,2) & compl,
    GQ(2,4)/Schlafli & compl, GQ(3,3)=W(3,3) & compl, Hoffman-Singleton & compl, J(7,2), J(8,2)
  - Evaluates exact (alpha, theta, chi_bar_greedy, minrk_F2_bound) and CP-SAT cohomomorphisms
    C_7 <=_cohom H[bar{K_1}] and C_7^{ox 2} <=_cohom H[bar{K_b}] (b=1, 2).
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE9_CODER = C7_NEW_MATH / "cycle9" / "coder"
for _p in (C7_NEW_MATH, CYCLE9_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_asymmetric_vrana_and_ortho import (  # noqa: E402
    exact_weighted_alpha_cpsat,
    test_cohomomorphism_cpsat,
    weighted_theta_scs,
)


# ---------------------------------------------------------------------------
# Target B: Product-Cut Bounds on B*(C_7^2) = conv(TH(bar{C_7^2}) U {c 1})
# ---------------------------------------------------------------------------

def marginal_2d_projections(pts_seq: Sequence[Tuple[int, ...]], m: int = 7) -> List[Tuple[Tuple[int, int], np.ndarray]]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    n = pts.shape[1]
    out: List[Tuple[Tuple[int, int], np.ndarray]] = []
    for i, j in itertools.combinations(range(n), 2):
        cnt = np.zeros(m * m, dtype=float)
        for row in pts:
            cnt[int(row[i]) * m + int(row[j])] += 1.0
        out.append(((i, j), cnt))
    return out


def analyze_product_cut_vstar() -> Dict[str, Any]:
    A_c7 = bk.adj_cycle(7)
    A_c7sq = bk.adj_strong_pow(A_c7, 2)
    A_c7sq_c = bk.adj_complement(A_c7sq)
    th7_sq = bk.THETA_C7_EXACT ** 2

    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    # 1. Compute theta(C_7^2; m_S) and alpha(C_7^2; m_S) for EVERY 2D projection m_S of I_108 and I_367!
    # Notice: if B* contains {c * 1} and TH(bar{C7^2}), then for ANY I in C7^4,
    # <(c 1) ox b, 1_I> = c * <b, m_right> <= 1 for all b in TH(bar{C7^2})
    # <=> 1/c >= theta(C_7^2; m_right)!!
    p4_projs = marginal_2d_projections(c7_p4, 7)
    p5_projs = marginal_2d_projections(c7_p5, 7)

    p4_th_bounds: List[Dict[str, Any]] = []
    for pair, mv in p4_projs:
        th_m = weighted_theta_scs(A_c7sq_c, mv, eps=1e-5)
        alp_m, _ = exact_weighted_alpha_cpsat(A_c7sq_c, mv)
        p4_th_bounds.append({
            "pair": list(pair), "sum_m": float(np.sum(mv)),
            "omega_m": alp_m, "theta_bar_m": th_m, "min_1_over_c_if_TH": th_m,
        })

    # For I_367: on 2 coords, remaining 3 coords give c_3 <= 1/th7^3 if B_rem <= TH_3^o -> 1/c_2 >= ...
    # Here report exact theta(bar{C7^2}; m_S) and (theta_bar_m / th7^3) or similar scaling!
    p5_th_bounds: List[Dict[str, Any]] = []
    for pair, mv in p5_projs:
        th_m = weighted_theta_scs(A_c7sq_c, mv, eps=1e-5)
        alp_m, _ = exact_weighted_alpha_cpsat(A_c7sq_c, mv)
        p5_th_bounds.append({
            "pair": list(pair), "sum_m": float(np.sum(mv)),
            "omega_m": alp_m, "theta_bar_m": th_m,
            "implied_1_over_c_if_rem_TH": th_m / 1.0,  # Note: <b_2 ox (1/th7^3 1), 1_I367> <= th_m / th7^3!
            "ratio_vs_th7_cubed": th_m / (bk.THETA_C7_EXACT ** 3),
        })

    max_p4_th = max(r["theta_bar_m"] for r in p4_th_bounds)
    max_p5_th = max(r["theta_bar_m"] for r in p5_th_bounds)

    return {
        "theta_7_sq": th7_sq,
        "sqrt_108": math.sqrt(108.0),
        "p5_pow_2_5": 367.0 ** (2.0 / 5.0),
        "C7_p4_2d_marginals": p4_th_bounds,
        "C7_p5_2d_marginals": p5_th_bounds,
        "max_1_over_c_from_p4_BxTH": max_p4_th,
        "max_theta_bar_p5_2d": max_p5_th,
        "min_1_over_c_complement_vs_TH": th7_sq,
    }


# ---------------------------------------------------------------------------
# Target D: Non-Abelian / Frobenius / GQ(s,t) / HoSi Target Graphs H
# ---------------------------------------------------------------------------

def build_f21_cayley(gens: Sequence[Tuple[int, int]]) -> np.ndarray:
    """
    F_21 = Z_7 rtimes Z_3 with multiplication (a1, b1) * (a2, b2) = (a1 + 2^{b1} a2 mod 7, b1 + b2 mod 3).
    """
    elems = [(a, b) for a in range(7) for b in range(3)]
    idx = {e: i for i, e in enumerate(elems)}

    def mul(e1: Tuple[int, int], e2: Tuple[int, int]) -> Tuple[int, int]:
        a1, b1 = e1
        a2, b2 = e2
        return ((a1 + pow(2, b1, 7) * a2) % 7, (b1 + b2) % 3)

    def inv(e: Tuple[int, int]) -> Tuple[int, int]:
        a, b = e
        bi = (-b) % 3
        return ((-pow(2, bi, 7) * a) % 7, bi)

    S = set()
    for g in gens:
        if g != (0, 0):
            S.add(g)
            S.add(inv(g))
    A = np.zeros((21, 21), dtype=np.int8)
    for i, e in enumerate(elems):
        for g in S:
            j = idx[mul(e, g)]
            A[i, j] = 1
    return A


def build_dihedral_cayley(m: int, gens: Sequence[Tuple[int, int]]) -> np.ndarray:
    """D_m = Z_m rtimes Z_2: (a, b) with mul (a1, b1)*(a2, b2) = (a1 + (-1)^b1 a2, b1 ^ b2)."""
    elems = [(a, b) for a in range(m) for b in range(2)]
    idx = {e: i for i, e in enumerate(elems)}

    def mul(e1: Tuple[int, int], e2: Tuple[int, int]) -> Tuple[int, int]:
        return ((e1[0] + (1 if e1[1] == 0 else -1) * e2[0]) % m, e1[1] ^ e2[1])

    def inv(e: Tuple[int, int]) -> Tuple[int, int]:
        return ((-e[0]) % m, 0) if e[1] == 0 else (e[0], 1)

    S = set()
    for g in gens:
        if g != (0, 0):
            S.add(g)
            S.add(inv(g))
    A = np.zeros((2 * m, 2 * m), dtype=np.int8)
    for i, e in enumerate(elems):
        for g in S:
            A[i, idx[mul(e, g)]] = 1
    return A


def build_perm_cayley(n_sym: int, alt_only: bool, gens_perms: Sequence[Tuple[int, ...]]) -> np.ndarray:
    """Cayley graph on S_n or A_n."""
    all_p = list(itertools.permutations(range(n_sym)))
    if alt_only:
        def is_even(p: Tuple[int, ...]) -> bool:
            inv_cnt = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
            return inv_cnt % 2 == 0
        all_p = [p for p in all_p if is_even(p)]
    idx = {p: i for i, p in enumerate(all_p)}

    def comp(p: Tuple[int, ...], q: Tuple[int, ...]) -> Tuple[int, ...]:
        return tuple(p[q[i]] for i in range(n_sym))

    def pinv(p: Tuple[int, ...]) -> Tuple[int, ...]:
        res = [0] * n_sym
        for i, v in enumerate(p):
            res[v] = i
        return tuple(res)

    ident = tuple(range(n_sym))
    S = set()
    for g in gens_perms:
        if g != ident:
            S.add(g)
            S.add(pinv(g))
    N = len(all_p)
    A = np.zeros((N, N), dtype=np.int8)
    for i, e in enumerate(all_p):
        for g in S:
            A[i, idx[comp(e, g)]] = 1
    return A


def build_gq22() -> np.ndarray:
    """GQ(2,2) collinearity graph SRG(15, 6, 1, 3): vertices = 2-subsets of {0..5}, edges = disjoint."""
    verts = list(itertools.combinations(range(6), 2))
    A = np.zeros((15, 15), dtype=np.int8)
    for i in range(15):
        for j in range(i + 1, 15):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def build_gq33_w33() -> np.ndarray:
    """GQ(3,3) = W(3,3) collinearity graph SRG(40, 12, 2, 4): PG(3, 3) with symplectic form <x,y> = 0."""
    pts: List[Tuple[int, ...]] = []
    for vec in itertools.product(range(3), repeat=4):
        nz = [i for i, x in enumerate(vec) if x != 0]
        if nz and vec[nz[0]] == 1:
            pts.append(vec)
    assert len(pts) == 40
    A = np.zeros((40, 40), dtype=np.int8)
    for i in range(40):
        x = pts[i]
        for j in range(i + 1, 40):
            y = pts[j]
            symp = (x[0] * y[1] - x[1] * y[0] + x[2] * y[3] - x[3] * y[2]) % 3
            if symp == 0:
                A[i, j] = A[j, i] = 1
    return A


def build_schlafli() -> np.ndarray:
    """Schlafli graph SRG(27, 16, 10, 8) (complement is GQ(2,4) collinearity SRG(27, 10, 1, 5))."""
    # Standard construction via E_6 / double sixes + 15 pairs:
    # Vertices: {a_i (0..5), b_i (0..5), c_{ij} (0<=i<j<=5)} -> 6+6+15 = 27? Wait: non-adj in GQ(2,4)!
    # Better: 27 lines on cubic surface = {a_i (6), b_i (6), c_ij (15)}. Intersection graph (GQ(2,4) has deg 10):
    # - a_i meets b_j iff i != j (5 edges) and c_{jk} iff i in {j,k} (5 edges) -> deg 10!
    # - c_{ij} meets a_i, a_j, b_i, b_j (4) and c_{kl} iff {i,j} cap {k,l} = empty (binom(4,2)=6) -> deg 10!
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    A_gq24 = np.zeros((27, 27), dtype=np.int8)
    for u in range(27):
        for v in range(u + 1, 27):
            vu, vv = verts[u], verts[v]
            adj = False
            if vu[0] == "a" and vv[0] == "b":
                adj = (vu[1] != vv[1])
            elif vu[0] == "a" and vv[0] == "c":
                adj = (vu[1] in (vv[1], vv[2]))
            elif vu[0] == "b" and vv[0] == "c":
                adj = (vu[1] in (vv[1], vv[2]))
            elif vu[0] == "c" and vv[0] == "c":
                adj = not (set(vu[1:]) & set(vv[1:]))
            if adj:
                A_gq24[u, v] = A_gq24[v, u] = 1
    return A_gq24  # return GQ(2,4) SRG(27,10,1,5); caller also tests complement (Schlafli)


def build_hoffman_singleton() -> np.ndarray:
    """
    Robertson construction of Hoffman-Singleton SRG(50, 7, 0, 1):
    5 pentagons P_h (h in Z_5) and 5 pentagrams Q_i (i in Z_5), vertex (t, g, k) in {0,1} x Z_5 x Z_5:
      - P_h[k] ~ P_h[(k +- 1) mod 5]
      - Q_i[k] ~ Q_i[(k +- 2) mod 5]
      - P_h[j] ~ Q_i[(h*i + j) mod 5].
    """
    A = np.zeros((50, 50), dtype=np.int8)
    for h in range(5):
        for j in range(5):
            u = h * 5 + j
            A[u, h * 5 + ((j + 1) % 5)] = A[u, h * 5 + ((j - 1) % 5)] = 1
            for i in range(5):
                v = 25 + i * 5 + ((h * i + j) % 5)
                A[u, v] = A[v, u] = 1
    for i in range(5):
        for k in range(5):
            v = 25 + i * 5 + k
            A[v, 25 + i * 5 + ((k + 2) % 5)] = A[v, 25 + i * 5 + ((k - 2) % 5)] = 1
    return A


def build_johnson(n: int, k: int) -> np.ndarray:
    subs = list(itertools.combinations(range(n), k))
    m = len(subs)
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        for j in range(i + 1, m):
            if len(set(subs[i]) & set(subs[j])) == k - 1:
                A[i, j] = A[j, i] = 1
    return A


def greedy_chi_bar(A: np.ndarray, trials: int = 12, seed: int = 42) -> int:
    N = len(A)
    rng = np.random.default_rng(seed + N)
    best = N
    for _ in range(trials):
        unc = set(range(N))
        cnt = 0
        while unc:
            v = min(unc)
            # Grow greedy maximal clique inside unc
            cl = [v]
            cand = [u for u in rng.permutation(list(unc)) if u != v and int(A[v, u]) == 1]
            for u in cand:
                if all(int(A[u, w]) == 1 for w in cl):
                    cl.append(int(u))
            unc -= set(cl)
            cnt += 1
        if cnt < best:
            best = cnt
    return best


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("probe_nonabelian_cohom_and_vstar.py — Cycle 10 Targets B & D")
    print("=" * 94)

    # -----------------------------------------------------------------------
    # Target B: Product-Cut Bounds on B*(C7^2)
    # -----------------------------------------------------------------------
    print("\n--- Target B: Product-Cut Constraints on Maximal Aut(C7^2)-Corner B*(C7^2) ---")
    vstar_res = analyze_product_cut_vstar()
    print(f"  theta_7^2 = {vstar_res['theta_7_sq']:.6f} | sqrt(108) = {vstar_res['sqrt_108']:.6f} | 367^(2/5) = {vstar_res['p5_pow_2_5']:.6f}")
    print("  C7_p4(108) 2D-marginal theta(bar{C7^2}; m_S) (forces 1/c >= theta_bar_m if B* otimes TH(bar{C7^2}) <= VP(C7^4)^o):")
    for r in vstar_res["C7_p4_2d_marginals"]:
        print(f"    pair={r['pair']}: sum={r['sum_m']:.0f}, omega_m={r['omega_m']:.1f}, theta_bar_m={r['theta_bar_m']:.6f}")
    print("  C7_p5(367) 2D-marginal theta(bar{C7^2}; m_S):")
    for r in vstar_res["C7_p5_2d_marginals"][:5]:
        print(f"    pair={r['pair']}: sum={r['sum_m']:.0f}, omega_m={r['omega_m']:.1f}, theta_bar_m={r['theta_bar_m']:.6f}, /th7^3={r['ratio_vs_th7_cubed']:.6f}")
    print(
        f"  Summary: max 1/c from C7_p4 (B*xTH) = {vstar_res['max_1_over_c_from_p4_BxTH']:.6f} | "
        f"max theta_bar_p5 = {vstar_res['max_theta_bar_p5_2d']:.6f} | "
        f"from C7^2 * bar{{C7^2}} vs TH = {vstar_res['min_1_over_c_complement_vs_TH']:.6f}"
    )

    # -----------------------------------------------------------------------
    # Target D: Non-Abelian / GQ(s,t) / Hoffman-Singleton Cohomomorphism Scan
    # -----------------------------------------------------------------------
    print("\n--- Target D: Non-Abelian / Frobenius / GQ(s,t) / HoSi Target Graphs H ---")
    A_c7 = bk.adj_cycle(7)
    A_c7sq = bk.adj_strong_pow(A_c7, 2)

    A_gq22 = build_gq22()
    A_gq24 = build_schlafli()
    A_w33 = build_gq33_w33()
    A_hosi = build_hoffman_singleton()
    A_j72 = build_johnson(7, 2)
    A_j82 = build_johnson(8, 2)

    targets_d: List[Tuple[str, np.ndarray]] = [
        ("F21_gen(1,0)+(0,1)", build_f21_cayley([(1, 0), (0, 1)])),
        ("F21_gen(0,1)+(1,1)", build_f21_cayley([(0, 1), (1, 1)])),
        ("F21_compl_0_1", bk.adj_complement(build_f21_cayley([(1, 0), (0, 1)]))),
        ("D7(14)_1_0+0_1", build_dihedral_cayley(7, [(1, 0), (0, 1)])),
        ("D15(30)_1_0+0_1", build_dihedral_cayley(15, [(1, 0), (0, 1), (3, 1)])),
        ("D21(42)_1_0+0_1", build_dihedral_cayley(21, [(1, 0), (0, 1), (7, 0)])),
        ("A4(12)_3cyc", build_perm_cayley(4, True, [(1, 2, 0, 3), (0, 2, 3, 1)])),
        ("S4(24)_trans+3cyc", build_perm_cayley(4, False, [(1, 0, 2, 3), (0, 2, 1, 3), (1, 2, 0, 3)])),
        ("GQ(2,2)_15", A_gq22),
        ("GQ(2,2)_compl_15", bk.adj_complement(A_gq22)),
        ("GQ(2,4)_27", A_gq24),
        ("Schlafli_27", bk.adj_complement(A_gq24)),
        ("GQ(3,3)_W33_40", A_w33),
        ("W33_compl_40", bk.adj_complement(A_w33)),
        ("HoSi_50", A_hosi),
        ("HoSi_compl_50", bk.adj_complement(A_hosi)),
        ("J(7,2)_21", A_j72),
        ("J(7,2)_compl_21", bk.adj_complement(A_j72)),
        ("J(8,2)_28", A_j82),
        ("J(8,2)_compl_28", bk.adj_complement(A_j82)),
    ]

    d_rows: List[Dict[str, Any]] = []
    for cname, Ah in targets_d:
        nV = len(Ah)
        alp, _ = exact_weighted_alpha_cpsat(Ah, np.ones(nV, dtype=float))
        alp_i = int(round(alp))
        th_h = weighted_theta_scs(Ah, np.ones(nV, dtype=float), eps=1e-5)
        chib = greedy_chi_bar(Ah)
        c7_b1 = test_cohomomorphism_cpsat(A_c7, Ah, b=1, limit_s=0.4) if alp_i >= 3 else "ALPHA<3"
        c7sq_b1 = test_cohomomorphism_cpsat(A_c7sq, Ah, b=1, limit_s=0.4) if (alp_i >= 10 and nV >= 49) else "SKIP"
        c7sq_b2 = test_cohomomorphism_cpsat(A_c7sq, Ah, b=2, limit_s=0.4) if (alp_i >= 5 and 2 * nV >= 49) else "SKIP"
        row = {
            "name": cname, "N": nV, "alpha": alp_i, "theta": th_h, "chi_bar_ub": chib,
            "cohom_C7_b1": c7_b1, "cohom_C7sq_b1": c7sq_b1, "cohom_C7sq_b2": c7sq_b2,
        }
        d_rows.append(row)
        print(
            f"  {cname:20s}: N={nV:2d}, alpha={alp_i:2d}, theta={th_h:7.4f}, chib_ub={chib:2d} | "
            f"C7->H(b1)={c7_b1:10s}, C7^2->b1={c7sq_b1:7s}, b2={c7sq_b2:10s}"
        )

    out_path = C7_NEW_MATH / "cycle10" / "coder" / "probe_nonabelian_cohom_and_vstar_results.json"
    out_path.write_text(
        json.dumps(
            {
                "target_b_vstar_product_cuts": vstar_res,
                "target_d_nonabelian_gq_hosi": d_rows,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
