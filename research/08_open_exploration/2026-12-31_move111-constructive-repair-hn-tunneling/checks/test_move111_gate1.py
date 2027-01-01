#!/usr/bin/env python3
"""Independent black-box acceptance & Gate 1 verification script for Move 111.

Shares ZERO code with checks/check_track*.py or scripts/calibration_suite.py.

Constraints enforced:
  - Asserts `if not __debug__: raise RuntimeError("Run without -O")`
  - Discovers repo root via `lakefile.toml`
  - Single-threaded local execution, zero multiprocessing, zero sympy, zero ortools
  - Dense float64 matrices strictly N <= 500
  - Sparse word-tuple checks for C5_tree7 (250v), C5_tree9 (1250v), d=20 trees,
    C_9^3 (729v), and I_367 (7^5 = 16,807v ambient)
  - Clean under `python3 -B -W error`

Usage:
  - Full Gate 1 (requires M1-M4 deliverables):
      python3 -B -W error .../checks/test_move111_gate1.py
  - Pre-gate scaffold/baseline check (passes before M1-M4 land):
      python3 -B -W error .../checks/test_move111_gate1.py --pre-gate
"""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Run without -O")

import argparse
import itertools
import json
import math
import re
import subprocess
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
MOVE111_DIR = (
    ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-31_move111-constructive-repair-hn-tunneling"
)
MOVE111_REL = "research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling"
BASELINE_COMMIT = "06ac76462b21a1e65c8bc2abcf6b9774dedc042f"
MAX_DENSE_N = 500

CANONICAL_RIGOR_LABELS = frozenset(
    {
        "proved (Lean)",
        "proved (written proof, independently reviewed)",
        "computer-assisted (exact arithmetic)",
        "numerical",
        "refuted",
        "conjecture",
    }
)

REQUIRED_MATRIX_BUCKET_KEYS = frozenset(
    {
        "id",
        "name",
        "domain",
        "status",
        "primitives",
        "killed_mechanism",
        "failed_assumption",
        "escape_condition",
        "key_paths",
    }
)


# ---------------------------------------------------------------------------
# Independent Graph, Exact Arithmetic, & SDP Primitives (Zero Shared Code)
# ---------------------------------------------------------------------------


def make_empty_graph(m: int) -> np.ndarray:
    assert 1 <= m <= MAX_DENSE_N
    return np.zeros((m, m), dtype=np.int8)


def make_complete_graph(m: int) -> np.ndarray:
    assert 1 <= m <= MAX_DENSE_N
    adj = np.ones((m, m), dtype=np.int8)
    np.fill_diagonal(adj, 0)
    return adj


def make_cycle_graph(q: int) -> np.ndarray:
    assert 3 <= q <= MAX_DENSE_N
    adj = np.zeros((q, q), dtype=np.int8)
    for v in range(q):
        adj[v, (v + 1) % q] = 1
        adj[v, (v - 1) % q] = 1
    return adj


def make_path_graph(n: int) -> np.ndarray:
    assert 2 <= n <= MAX_DENSE_N
    adj = np.zeros((n, n), dtype=np.int8)
    for v in range(n - 1):
        adj[v, v + 1] = 1
        adj[v + 1, v] = 1
    return adj


def make_paley_graph(p: int) -> np.ndarray:
    assert 5 <= p <= MAX_DENSE_N and p % 4 == 1
    qres = {(t * t) % p for t in range(1, p)}
    adj = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(i + 1, p):
            if (i - j) % p in qres:
                adj[i, j] = 1
                adj[j, i] = 1
    return adj


def make_complement_graph(adj: np.ndarray) -> np.ndarray:
    n = adj.shape[0]
    assert n <= MAX_DENSE_N
    return (1 - adj - np.eye(n, dtype=np.int8)).astype(np.int8)


def make_disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    assert na + nb <= MAX_DENSE_N
    out = np.zeros((na + nb, na + nb), dtype=np.int8)
    out[:na, :na] = A
    out[na:, na:] = B
    return out


def make_strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    assert na * nb <= MAX_DENSE_N
    ca = A.astype(np.int8) + np.eye(na, dtype=np.int8)
    cb = B.astype(np.int8) + np.eye(nb, dtype=np.int8)
    prod = np.kron(ca, cb) - np.eye(na * nb, dtype=np.int8)
    return (prod > 0).astype(np.int8)


def make_h8_paley17() -> np.ndarray:
    pts = (0, 1, 3, 4, 5, 8, 13, 16)
    qres = {(t * t) % 17 for t in range(1, 17)}
    n = len(pts)
    sub = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if (pts[i] - pts[j]) % 17 in qres:
                sub[i, j] = 1
                sub[j, i] = 1
    return make_complement_graph(sub)


def make_g27_srg() -> np.ndarray:
    """Independent SRG(27,10,1,5) from the 27 lines on a cubic surface."""
    verts = (
        [("A", i) for i in range(6)]
        + [("B", i) for i in range(6)]
        + [("C", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27
    adj = np.zeros((27, 27), dtype=np.int8)
    for i, u in enumerate(verts):
        for j in range(i + 1, 27):
            v = verts[j]
            tu, tv = u[0], v[0]
            hit = False
            if (tu, tv) in (("A", "B"), ("B", "A")):
                hit = u[1] != v[1]
            elif tu in ("A", "B") and tv == "C":
                hit = u[1] in (v[1], v[2])
            elif tu == "C" and tv in ("A", "B"):
                hit = v[1] in (u[1], u[2])
            elif tu == "C" and tv == "C":
                hit = not ({u[1], u[2]} & {v[1], v[2]})
            if hit:
                adj[i, j] = 1
                adj[j, i] = 1
    return adj


def solve_lovasz_theta_dual_sdp(adj: np.ndarray) -> float:
    """Independent dual Lovasz theta SDP: min t s.t. t I - J - B >> 0, B_ii=0, B_nonedge=0."""
    n = adj.shape[0]
    assert n <= MAX_DENSE_N
    t_var = cp.Variable()
    B = cp.Variable((n, n), symmetric=True)
    cons_dual = [cp.diag(B) == 0, t_var * np.eye(n) - np.ones((n, n)) - B >> 0]
    rr, cc = np.where((adj == 0) & (np.triu(np.ones((n, n), dtype=np.int8), k=1) == 1))
    if len(rr) > 0:
        cons_dual.append(B[rr, cc] == 0)
    prob = cp.Problem(cp.Minimize(t_var), cons_dual)
    prob.solve(solver="CLARABEL")
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Dual SDP failed: {prob.status}"
    return float(prob.value)


def exact_rational_rank(rows: list[list[int]]) -> int:
    m = len(rows)
    n = len(rows[0])
    A = [[Fraction(val) for val in row] for row in rows]
    rank = 0
    for col in range(n):
        piv = next((r for r in range(rank, m) if A[r][col] != 0), None)
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = Fraction(1, 1) / A[rank][col]
        for j in range(col, n):
            A[rank][j] *= inv
        for r in range(m):
            if r != rank and A[r][col] != 0:
                factor = A[r][col]
                for j in range(col, n):
                    A[r][j] -= factor * A[rank][j]
        rank += 1
        if rank == m:
            break
    return rank


def exact_rational_det(rows: list[list[int]]) -> Fraction:
    n = len(rows)
    A = [[Fraction(val) for val in row] for row in rows]
    det = Fraction(1, 1)
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return Fraction(0, 1)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        piv_val = A[col][col]
        det *= piv_val
        for r in range(col + 1, n):
            if A[r][col] != 0:
                fac = A[r][col] / piv_val
                for j in range(col, n):
                    A[r][j] -= fac * A[col][j]
    return det


def exact_alpha_branch_and_bound(adj: np.ndarray) -> int:
    n = adj.shape[0]
    assert n <= 40
    nbr = [0] * n
    for i in range(n):
        mask = 0
        for j in range(n):
            if adj[i, j]:
                mask |= 1 << j
        nbr[i] = mask
    best = 0

    def search(cur: int, cand: int) -> None:
        nonlocal best
        if cur + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, cur)
            return
        lsb = cand & -cand
        v = lsb.bit_length() - 1
        search(cur + 1, cand & ~(nbr[v] | lsb))
        search(cur, cand & ~lsb)

    search(0, (1 << n) - 1)
    return best


def verify_sparse_cycle_product_is(
    words: list[tuple[int, ...]], moduli: tuple[int, ...]
) -> None:
    """Sparse word-tuple zero-conflict verifier for C_{m_1} x ... x C_{m_d}."""
    seen = set(words)
    assert len(seen) == len(words), "Duplicate word in independent set"
    d = len(moduli)
    m = len(words)
    for w in words:
        assert len(w) == d
        for ax in range(d):
            assert 0 <= w[ax] < moduli[ax]
    for i in range(m - 1):
        wi = words[i]
        for j in range(i + 1, m):
            wj = words[j]
            conflict = True
            for ax in range(d):
                mod = moduli[ax]
                diff = abs(wi[ax] - wj[ax]) % mod
                if min(diff, mod - diff) >= 2:
                    conflict = False
                    break
            if conflict:
                raise AssertionError(f"Conflict between words {wi} and {wj} on moduli {moduli}")


def verify_cohomomorphism(
    src_adj: np.ndarray, dst_adj: np.ndarray, mapping: list[int]
) -> None:
    """Verify non-edge preservation f: V(src) -> V(dst) (src <=_co dst)."""
    n_src = src_adj.shape[0]
    assert len(mapping) == n_src
    for i in range(n_src):
        for j in range(i + 1, n_src):
            if src_adj[i, j] == 0:
                u, v = mapping[i], mapping[j]
                assert u != v and dst_adj[u, v] == 0, f"Co-hom failure on ({i},{j}) -> ({u},{v})"


# ---------------------------------------------------------------------------
# Canonical Datasets (C_7^{1..5} and C_5 Calibration Controls)
# ---------------------------------------------------------------------------


def load_canonical_c7_sets() -> dict[str, list[tuple[int, ...]]]:
    I_3 = [(0,), (2,), (4,)]
    I_10 = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
    I_33 = [
        (0, 1, 1), (0, 4, 2), (0, 4, 4), (0, 6, 0), (0, 6, 5),
        (1, 1, 4), (1, 1, 6), (1, 3, 0), (1, 6, 3),
        (2, 1, 2), (2, 3, 3), (2, 3, 5), (2, 5, 6), (2, 6, 1),
        (3, 0, 4), (3, 0, 6), (3, 2, 0), (3, 4, 1), (3, 5, 4),
        (4, 0, 2), (4, 2, 5), (4, 3, 3), (4, 4, 6),
        (5, 0, 5), (5, 1, 0), (5, 3, 1), (5, 5, 2), (5, 5, 4), (5, 6, 0),
        (6, 0, 3), (6, 2, 3), (6, 2, 5), (6, 4, 6),
    ]
    d4_path = (
        ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "euler_d4_108.json"
    )
    I_108 = [tuple(int(x) for x in p) for p in json.loads(d4_path.read_text(encoding="utf-8"))["vertices"]]
    assert len(I_108) == 108

    d5_path = (
        ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "d5_chiral_367_champion.json"
    )
    I_367 = [tuple(int(x) for x in p) for p in json.loads(d5_path.read_text(encoding="utf-8"))["vertices"]]
    assert len(I_367) == 367
    return {"I_3": I_3, "I_10": I_10, "I_33": I_33, "I_108": I_108, "I_367": I_367}


def build_c5_calibration_sets() -> dict[str, list[tuple[int, ...]]]:
    c5_2 = [(u, (2 * u) % 5) for u in range(5)]
    c5_4_kf = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    c5_tree5 = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, t)
        for u in range(5)
        for v in range(5)
        for t in (0, 2)
    ]
    c5_tree7 = [
        (
            u,
            (2 * u) % 5,
            (v + u * u) % 5,
            (2 * v + (u % 2)) % 5,
            (w + (v % 2)) % 5,
            (2 * w + (u % 2)) % 5,
            t,
        )
        for u in range(5)
        for v in range(5)
        for w in range(5)
        for t in (0, 2)
    ]
    c5_tree9 = [
        (
            u,
            (2 * u) % 5,
            (v + u * u) % 5,
            (2 * v + (u % 2)) % 5,
            (w + (v % 2)) % 5,
            (2 * w + (u % 2)) % 5,
            (z + (w % 2)) % 5,
            (2 * z + (v % 2)) % 5,
            t,
        )
        for u in range(5)
        for v in range(5)
        for w in range(5)
        for z in range(5)
        for t in (0, 2)
    ]
    return {
        "C5_2": c5_2,
        "C5_4_KF": c5_4_kf,
        "C5_tree5": c5_tree5,
        "C5_tree7": c5_tree7,
        "C5_tree9": c5_tree9,
    }


# ---------------------------------------------------------------------------
# A3 Calibration Gauntlet
# ---------------------------------------------------------------------------


def run_a3_calibration_gauntlet(
    c5_sets: dict[str, list[tuple[int, ...]]],
    c7_sets: dict[str, list[tuple[int, ...]]],
) -> dict:
    # 1. K_1 = 1 and K_m_bar = m (m=1..6)
    K1 = make_complete_graph(1)
    assert exact_alpha_branch_and_bound(K1) == 1
    assert abs(solve_lovasz_theta_dual_sdp(K1) - 1.0) < 1e-6
    km_bars = {}
    for m in range(1, 7):
        Km_bar = make_empty_graph(m)
        a_m = exact_alpha_branch_and_bound(Km_bar)
        v_m = solve_lovasz_theta_dual_sdp(Km_bar)
        assert a_m == m and abs(v_m - float(m)) < 1e-6
        km_bars[str(m)] = round(v_m, 7)

    # 2. C_5 = sqrt(5), C5_4_KF (25v), C5_tree5/7/9, d=20 RADIUS tree
    C5 = make_cycle_graph(5)
    vt_c5 = solve_lovasz_theta_dual_sdp(C5)
    assert abs(vt_c5 - math.sqrt(5.0)) < 1e-6
    assert exact_alpha_branch_and_bound(C5) == 2

    assert len(c5_sets["C5_2"]) == 5
    assert len(c5_sets["C5_4_KF"]) == 25
    assert len(c5_sets["C5_tree5"]) == 50
    assert len(c5_sets["C5_tree7"]) == 250
    assert len(c5_sets["C5_tree9"]) == 1250
    for words in c5_sets.values():
        verify_sparse_cycle_product_is(words, (5,) * len(words[0]))
    for words in c7_sets.values():
        verify_sparse_cycle_product_is(words, (7,) * len(words[0]))

    ball_v = sum(math.comb(20, j) * (2 ** (20 - j)) * (3 ** j) for j in range(2))
    mu_d20 = Fraction(ball_v, 5 ** 10)
    assert mu_d20 == Fraction(32_505_856, 9_765_625) and mu_d20 > 1
    d20_tree_slice = [w * 4 for w in c5_sets["C5_tree5"]]
    verify_sparse_cycle_product_is(d20_tree_slice, (5,) * 20)

    # 3. Haemers G_27: SRG(27,10,1,5), alpha=6, Q-rank(I-A)=7, unimodular minor, vt=9
    G27 = make_g27_srg()
    assert np.all(G27.sum(axis=1) == 10)
    G27_sq = G27.astype(int) @ G27.astype(int)
    assert np.all(G27_sq[G27 == 1] == 1)
    assert np.all(G27_sq[(G27 == 0) & (~np.eye(27, dtype=bool))] == 5)
    alpha_g27 = exact_alpha_branch_and_bound(G27)
    assert alpha_g27 == 6
    I_minus_G27 = (np.eye(27, dtype=int) - G27.astype(int)).tolist()
    rk_g27 = exact_rational_rank(I_minus_G27)
    assert rk_g27 == 7
    minor_idx = [0, 1, 2, 3, 4, 5, 12]
    det_7 = exact_rational_det([[I_minus_G27[r][c] for c in minor_idx] for r in minor_idx])
    assert abs(det_7) == 1
    vt_g27 = solve_lovasz_theta_dual_sdp(G27)
    assert abs(vt_g27 - 9.0) < 1e-6

    # 4. P_6 ===_co K_3_bar (=3), H_8 <=_co C_7, and W32.3 window
    P6 = make_path_graph(6)
    K3b = make_empty_graph(3)
    verify_cohomomorphism(P6, K3b, [0, 0, 1, 1, 2, 2])
    verify_cohomomorphism(K3b, P6, [0, 2, 4])
    vt_p6 = solve_lovasz_theta_dual_sdp(P6)
    assert abs(vt_p6 - 3.0) < 1e-6

    H8 = make_h8_paley17()
    C7 = make_cycle_graph(7)
    verify_cohomomorphism(H8, C7, [0, 3, 1, 4, 6, 2, 2, 5])
    vt_h8 = solve_lovasz_theta_dual_sdp(H8)
    assert abs(vt_h8 - 3.3016943425) < 1e-5 and vt_h8 <= 3.30169438

    vt_c7_exact = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt_c7 = solve_lovasz_theta_dual_sdp(C7)
    vt_c7c = solve_lovasz_theta_dual_sdp(make_complement_graph(C7))
    assert abs(vt_c7 - vt_c7_exact) < 1e-6
    assert abs(vt_c7 * vt_c7c - 7.0) < 1e-5
    assert 2.109916264 < vt_c7c <= math.sqrt(5.0) + 1e-12

    # 5. Strong product and disjoint union laws
    vt_c5_sq = solve_lovasz_theta_dual_sdp(make_strong_product(C5, C5))
    vt_c5_u_k1 = solve_lovasz_theta_dual_sdp(make_disjoint_union(C5, K1))
    assert abs(vt_c5_sq - 5.0) < 1e-5
    assert abs(vt_c5_u_k1 - (vt_c5 + 1.0)) < 1e-5

    # 6. Paley P_13 and P_17 (alpha=3, vt=sqrt(p))
    P13 = make_paley_graph(13)
    P17 = make_paley_graph(17)
    assert exact_alpha_branch_and_bound(P13) == 3
    assert exact_alpha_branch_and_bound(P17) == 3
    vt_p13 = solve_lovasz_theta_dual_sdp(P13)
    vt_p17 = solve_lovasz_theta_dual_sdp(P17)
    assert abs(vt_p13 - math.sqrt(13.0)) < 1e-6
    assert abs(vt_p17 - math.sqrt(17.0)) < 1e-6

    return {
        "K1": 1,
        "Km_bar": km_bars,
        "vt_C5": round(vt_c5, 8),
        "C5_4_KF_size": len(c5_sets["C5_4_KF"]),
        "C5_tree_sizes": [len(c5_sets["C5_tree5"]), len(c5_sets["C5_tree7"]), len(c5_sets["C5_tree9"])],
        "C5_d20_mu": str(mu_d20),
        "G27": {"alpha": alpha_g27, "haemers_Q_rank": rk_g27, "vartheta": round(vt_g27, 8)},
        "vt_P6": round(vt_p6, 8),
        "vt_H8": round(vt_h8, 8),
        "vt_C7": round(vt_c7, 8),
        "vt_C7_comp": round(vt_c7c, 8),
        "vt_P13": round(vt_p13, 8),
        "vt_P17": round(vt_p17, 8),
    }


# ---------------------------------------------------------------------------
# Track 1 Independent Verifier: Hadwiger-Nelson Thms P1.1-P1.4 & Conservation
# ---------------------------------------------------------------------------


def verify_track1_p1_theorems(
    c7_sets: dict[str, list[tuple[int, ...]]],
    c5_sets: dict[str, list[tuple[int, ...]]],
) -> dict:
    """From-scratch sparse & Fourier verifier for Thms P1.1-P1.4 across C_7^{1..5} vs C_5 controls."""
    alpha_bound_k = {5: {1: 2, 2: 5}, 7: {1: 3, 2: 10}}
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    cons_floor_7 = vt_7 - 1.0 - 4.0 * u1_7
    assert abs(cons_floor_7 - 0.09783468) < 1e-6

    def analyze_code(words: list[tuple[int, ...]], q: int) -> dict:
        d = len(words[0])
        M = len(words)
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))

        # --- Thm P1.1: Fourier mu_S(xi_K = 0) & tube-box palettes M_K(u) ---
        # Ambient shape q^d is <= 5^7 = 78,125 (1D/flat tensor for FFT, zero dense N x N matrices).
        ind = np.zeros((q,) * d, dtype=np.float64)
        for w in words:
            ind[w] = 1.0
        mu_f = (np.abs(np.fft.fftn(ind)) ** 2) / ((q ** d) * M)
        ks = np.arange(q)
        lam_half = 1.0 + np.cos(2.0 * math.pi * ks / q)
        Lam_half = np.ones((q,) * d, dtype=np.float64)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = q
            Lam_half *= lam_half.reshape(sh)
        mu_S = Lam_half * mu_f
        assert abs(float(mu_S.sum()) - 1.0) < 1e-10

        p11_k_probs: dict[str, float] = {}
        for k in (1, 2):
            if d < k:
                continue
            max_prob = 0.0
            for K in itertools.combinations(range(d), k):
                sl = [slice(None)] * d
                for ax in K:
                    sl[ax] = 0
                prob_k = float(mu_S[tuple(sl)].sum())
                cap = alpha_bound_k[q][k] / ((q / 2.0) ** k)
                assert prob_k <= cap + 1e-10, f"P1.1 cap exceeded for q={q}, d={d}, K={K}: {prob_k} > {cap}"
                max_prob = max(max_prob, prob_k)
            p11_k_probs[f"k{k}_max_prob"] = round(max_prob, 6)

        # Verify k=2 sparse box palettes M_K(u) are actual IS in C_q^2 (for d >= 2)
        if d >= 2 and M <= 400:
            for K in itertools.combinations(range(d), 2):
                rest = [ax for ax in range(d) if ax not in K]
                boxes: dict[tuple[int, ...], list[tuple[int, int]]] = {}
                for y in words:
                    for shifts in itertools.product((0, -1), repeat=len(rest)):
                        u = tuple((y[rest[idx]] + shifts[idx]) % q for idx in range(len(rest)))
                        boxes.setdefault(u, []).append((y[K[0]], y[K[1]]))
                for pts in boxes.values():
                    assert len(pts) <= alpha_bound_k[q][2]
                    if len(pts) >= 2:
                        verify_sparse_cycle_product_is(pts, (q, q))

        # --- Thm P1.2 & P1.4: Sparse 1D Tube-Boxes U_3(j), 3N_3-N_1, 7-Rings, Plaquette Curvature ---
        p2_vals = []
        F_half_vals = []
        n3_vals = []
        ring_max_sum = 0
        wall_hist = {0: 0, 1: 0, 2: 0, 3: 0}
        plaq_total = 0
        plaq_nz_curv = 0
        plaq_nz_hol_z = 0
        plaq_hol_z_weak_wall = 0

        for j in range(d):
            axes = [ax for ax in range(d) if ax != j]
            box_pts: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
            for y in words:
                for shifts in itertools.product((0, -1), repeat=d - 1):
                    u = tuple((y[axes[idx]] + shifts[idx]) % q for idx in range(d - 1))
                    box_pts.setdefault(u, []).append(y)

            c_hist = {1: 0, 2: 0, 3: 0}
            U3_chi: dict[tuple[int, ...], int] = {}
            for u, pts in box_pts.items():
                cnt = len(pts)
                assert 1 <= cnt <= alpha_bound_k[q][1], f"Invalid box occupancy {cnt} for q={q}"
                c_hist[cnt] += 1
                if cnt == 3:
                    assert q == 7, "3-cluster box impossible for C_5"
                    vals = [p[j] for p in pts]
                    chi = None
                    for cand in vals:
                        if {(cand - 2) % 7, cand, (cand + 2) % 7} == set(vals):
                            chi = cand
                            break
                    assert chi is not None, f"3-cluster {vals} is not a gap-(2,2,3) triple"
                    U3_chi[u] = chi

            # Exact F(1/2; j) via pairwise formula
            f_half_j = 0.0
            for x in words:
                for y in words:
                    if x == y:
                        continue
                    r = 0
                    ok = True
                    for ax in axes:
                        df = abs(y[ax] - x[ax]) % q
                        cd = min(df, q - df)
                        if cd > 1:
                            ok = False
                            break
                        if cd == 1:
                            r += 1
                    if ok:
                        f_half_j += 2.0 ** (-r)
            f_half_j /= M

            denom = (2 ** (d - 1)) * M
            n1, n2, n3 = c_hist[1], c_hist[2], c_hist[3]
            assert n1 + 2 * n2 + 3 * n3 == denom
            assert 3 * n3 - n1 == round(denom * (f_half_j - 1.0))
            assert 2 * n2 + 2 * n1 == round(denom * (2.0 - f_half_j))
            p2_j = (3.0 * n3) / denom
            assert p2_j >= f_half_j - 1.0 - 1e-12
            if q == 5:
                assert n3 == 0 and p2_j == 0.0
            p2_vals.append(p2_j)
            F_half_vals.append(f_half_j)
            n3_vals.append(n3)

            # Thm P1.4 checks on U_3(j) and q-rings (only non-empty rings can have sum > 0)
            if d >= 2:
                seen_rings: set[tuple[int, tuple[int, ...]]] = set()
                for u in box_pts:
                    for i in range(d - 1):
                        key = (i, u[:i] + u[i + 1 :])
                        if key in seen_rings:
                            continue
                        seen_rings.add(key)
                        r_sum = 0
                        for t in range(q):
                            ut = list(u)
                            ut[i] = t
                            r_sum += len(box_pts.get(tuple(ut), ()))
                        ring_max_sum = max(ring_max_sum, r_sum)
                        if q == 7:
                            assert r_sum <= 20, f"7-ring sum {r_sum} > 20!"

            if q == 7 and U3_chi and d >= 2:
                for u, chi_u in U3_chi.items():
                    for i in range(d - 1):
                        v = list(u)
                        v[i] = (v[i] + 1) % 7
                        vt = tuple(v)
                        if vt not in U3_chi:
                            continue
                        shared = set(box_pts[u]) & set(box_pts[vt])
                        k_sh = len(shared)
                        wall_hist[k_sh] += 1
                        dchi = (U3_chi[vt] - chi_u) % 7
                        if k_sh >= 1:
                            assert dchi not in (1, 6), f"Forbidden wall jump dchi={dchi} at k={k_sh}"
                        if k_sh >= 2:
                            assert dchi in (0, 2, 5), f"Forbidden k>=2 wall jump dchi={dchi}"
                        if k_sh == 3:
                            assert dchi == 0, f"Locked k=3 wall jump dchi={dchi}"

                if d >= 3:
                    for u in U3_chi:
                        for a in range(d - 1):
                            for b in range(a + 1, d - 1):
                                b1 = list(u); b1[a] = (b1[a] + 1) % 7
                                b2 = list(u); b2[a] = (b2[a] + 1) % 7; b2[b] = (b2[b] + 1) % 7
                                b3 = list(u); b3[b] = (b3[b] + 1) % 7
                                p = (u, tuple(b1), tuple(b2), tuple(b3))
                                if all(x in U3_chi for x in p):
                                    plaq_total += 1
                                    c = [U3_chi[x] for x in p]
                                    if (c[0] - c[1] + c[2] - c[3]) % 7 != 0:
                                        plaq_nz_curv += 1
                                    hol_z = 0
                                    for t in range(4):
                                        dt = (c[(t + 1) % 4] - c[t]) % 7
                                        hol_z += dt if dt <= 3 else dt - 7
                                    assert hol_z in (-7, 0, 7)
                                    if hol_z != 0:
                                        plaq_nz_hol_z += 1
                                        min_k = min(len(set(box_pts[p[t]]) & set(box_pts[p[(t + 1) % 4]])) for t in range(4))
                                        if min_k <= 1:
                                            plaq_hol_z_weak_wall += 1

        # --- Thm P1.3: qbar(r) tail, sum r*qbar(r), wall-drop rate, & Conservation Law ---
        lam_u1 = 1.0 + 2.0 * u1 * np.cos(2.0 * np.pi * ks / q)
        Lam_u1 = np.ones((q,) * d, dtype=np.float64)
        n0 = np.zeros((q,) * d, dtype=np.float64)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = q
            Lam_u1 *= lam_u1.reshape(sh)
            n0 += (ks == 0).astype(np.float64).reshape(sh)
        eta = 1.0 - float((Lam_u1 * mu_f * (n0 / d)).sum())

        qbar = [0.0] * d
        for j in range(d):
            for x in words:
                for y in words:
                    if y[j] == x[j]:
                        continue
                    r = 0
                    ok = True
                    for ax in range(d):
                        if ax == j:
                            continue
                        df = abs(y[ax] - x[ax]) % q
                        cd = min(df, q - df)
                        if cd > 1:
                            ok = False
                            break
                        if cd == 1:
                            r += 1
                    if ok:
                        qbar[r] += 2.0 ** (-r)
        qbar = [val / (M * d) for val in qbar]
        F_u1 = sum(((2.0 * u1) ** r) * qbar[r] for r in range(d))
        F_half = sum(qbar)
        assert abs(F_half - (sum(F_half_vals) / d)) < 1e-11
        if q == 7:
            assert F_u1 <= vt_7 - 1.0 + 1e-9
            for r in range(d):
                assert qbar[r] <= (vt_7 - 1.0) * ((2.0 * u1) ** (-r)) + 1e-12
            sum_r_qbar = sum(r * qbar[r] for r in range(1, d))
            p13_ub = (vt_7 - 1.0 - F_half) / math.log(2.0 * u1)
            assert sum_r_qbar <= p13_ub + 1e-9 and p13_ub <= 22.224
            cons_lhs = vt_7 * eta + sum((((2.0 * u1) ** r) - 2.0 * u1) * qbar[r] for r in range(2, d))
            assert cons_lhs >= cons_floor_7 - 1e-9
        else:
            sum_r_qbar = sum(r * qbar[r] for r in range(1, d))
            cons_lhs = vt_q * eta + sum((((2.0 * u1) ** r) - 2.0 * u1) * qbar[r] for r in range(2, d))
            assert cons_lhs >= -1e-11

        return {
            "q": q,
            "d": d,
            "M": M,
            "F_half": round(F_half, 6),
            "p2_mean": round(sum(p2_vals) / d, 6),
            "N3_mean": round(sum(n3_vals) / d, 4),
            "p11": p11_k_probs,
            "sum_r_qbar": round(sum_r_qbar, 6),
            "wall_drop": round(sum_r_qbar / (d - 1), 6) if d >= 2 else 0.0,
            "ring_max_sum": ring_max_sum,
            "plaq_total": plaq_total,
            "plaq_nz_curv": plaq_nz_curv,
            "plaq_nz_hol_z": plaq_nz_hol_z,
            "plaq_hol_z_weak_wall": plaq_hol_z_weak_wall,
            "cons_lhs": round(cons_lhs, 8),
        }

    c7_rep = {name: analyze_code(words, 7) for name, words in c7_sets.items()}
    c5_rep = {
        name: analyze_code(c5_sets[name], 5)
        for name in ("C5_2", "C5_4_KF", "C5_tree5", "C5_tree7")
    }

    # Verify I_33..I_367 have nonzero plaquette holonomy and 100% weak-wall vortices vs 0 on C_5
    for name in ("I_33", "I_108", "I_367"):
        assert c7_rep[name]["plaq_total"] > 0 and c7_rep[name]["plaq_nz_curv"] > 0
        assert c7_rep[name]["plaq_nz_hol_z"] > 0
        assert c7_rep[name]["plaq_hol_z_weak_wall"] == c7_rep[name]["plaq_nz_hol_z"]
    for name, r in c5_rep.items():
        assert r["p2_mean"] == 0.0 and r["N3_mean"] == 0.0 and r["plaq_total"] == 0

    # Verify I_10 x I_3 (30 > 27) IS, Odd-Cycle Overlap-Choking on I_10..I_367, and d=6 integer target 1198
    i10_x_i3 = [w + (z,) for w in c7_sets["I_10"] for z in (0, 2, 4)]
    assert len(i10_x_i3) == 30
    verify_sparse_cycle_product_is(i10_x_i3, (7, 7, 7))
    for name in ("I_10", "I_33", "I_108", "I_367"):
        words = c7_sets[name]
        slices = [{w[1:] for w in words if w[0] == t} for t in range(7)]
        step2_overlap = sum(len(slices[t] & slices[(t + 2) % 7]) for t in range(7))
        assert step2_overlap <= (2 * len(words)) / 3.0 + 1e-9
    assert math.ceil(3.258858884021 ** 6) == 1198

    return {"C7": c7_rep, "C5": c5_rep, "I10_x_I3_size": 30, "d6_target": 1198}


# ---------------------------------------------------------------------------
# Track 2 Independent Verifier: Paper 2 J_s^box, Split-Wake, & Galois Non-Tiling
# ---------------------------------------------------------------------------


def verify_track2_jsbox_and_split_wake(
    c7_sets: dict[str, list[tuple[int, ...]]],
    c5_sets: dict[str, list[tuple[int, ...]]],
) -> dict:
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    u1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    vt_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt_5 = math.sqrt(5.0)
    assert abs(u1_7 - 0.55495813) < 1e-6 and abs(u1_5 - 0.61803399) < 1e-6

    # 1. Paper 2 sandwich alpha <= -J_s^box(n) <= 1/m_n(s) <= vt^n and signed perturbation on I_sep
    def make_W_cycle(q: int, s: float) -> np.ndarray:
        return np.eye(q, dtype=np.float64) + s * make_cycle_graph(q).astype(np.float64)

    def kron_power(W: np.ndarray, d: int) -> np.ndarray:
        Wn = W.copy()
        for _ in range(d - 1):
            Wn = np.kron(Wn, W)
        assert Wn.shape[0] <= MAX_DENSE_N
        return Wn

    def solve_m_and_jsbox(q: int, d: int, s: float) -> tuple[float, float, float, float, np.ndarray]:
        Wn = kron_power(make_W_cycle(q, s), d)
        N = q ** d
        rng = np.random.default_rng(2027 + q * 10 + d)
        best_val = float("inf")
        best_p = None
        for r in range(20):
            x0 = np.ones(N) / N if r == 0 else rng.dirichlet(np.ones(N) * 0.5)
            p_init = x0.copy()
            for _ in range(50):
                p_init = p_init / np.maximum(Wn @ p_init, 1e-15)
                p_init /= p_init.sum()
            res = minimize(
                lambda p: float(p @ Wn @ p),
                p_init,
                jac=lambda p: 2.0 * (Wn @ p),
                bounds=[(0.0, 1.0)] * N,
                constraints={"type": "eq", "fun": lambda p: float(np.sum(p)) - 1.0, "jac": lambda p: np.ones(N)},
                method="SLSQP",
                options={"ftol": 1e-14, "maxiter": 500},
            )
            if res.fun < best_val:
                best_val = float(res.fun)
                best_p = res.x
        assert best_p is not None
        best_p = np.maximum(best_p, 0.0)
        best_p /= best_p.sum()
        m_val = float(best_p @ Wn @ best_p)
        supp = best_p > 1e-8
        Wp = Wn @ best_p
        assert np.max(np.abs(Wp[supp] - m_val)) < 1e-6
        if np.any(~supp):
            assert np.min(Wp[~supp]) >= m_val - 1e-6
        f_star = best_p / m_val
        assert float(f_star.max()) <= 1.0 + 1e-5
        J_val = float(f_star @ Wn @ f_star - 2.0 * f_star.sum())
        delta_ent = float(np.sum(best_p[supp] * (-np.log(f_star[supp]))))
        return m_val, J_val, float(f_star.max()), delta_ent / d, Wn

    m_71, j_71, fmax_71, dent_71, _ = solve_m_and_jsbox(7, 1, 0.60)
    assert 3.0 <= -j_71 <= (1.0 / m_71) + 1e-6 <= vt_7 + 1e-6
    assert abs(-j_71 - 101.0 / 31.0) < 1e-6 and dent_71 > 0.30

    m_72, j_72, fmax_72, dent_72, Wn_72 = solve_m_and_jsbox(7, 2, 0.60)
    assert 10.0 <= -j_72 <= (1.0 / m_72) + 1e-6 <= (vt_7 ** 2) + 1e-6
    assert fmax_72 < 0.99 and dent_72 > 0.15

    # Signed box-feasible perturbation v = -a*1_{I_10} + b*1_{V\I_10} reduces J_{0.60} below -10
    ind_72 = np.zeros(49, dtype=np.float64)
    for w in c7_sets["I_10"]:
        ind_72[w[0] * 7 + w[1]] = 1.0
    psi_72 = Wn_72 @ ind_72
    holes_72 = (ind_72 == 0) & (psi_72 < 1.0 - 1e-9)
    assert int(holes_72.sum()) > 0
    v_signed = -0.3 * ind_72 + 0.5 * holes_72.astype(np.float64)
    lin_term = 2.0 * float(v_signed @ (psi_72 - 1.0))
    quad_term = float(v_signed @ Wn_72 @ v_signed)
    assert lin_term < 0.0
    eps_opt = min(1.0, -lin_term / (2.0 * quad_term)) if quad_term > 0.0 else 1.0
    f_pert = ind_72 + eps_opt * v_signed
    assert np.all((f_pert >= -1e-12) & (f_pert <= 1.0 + 1e-12))
    j_pert = float(f_pert @ Wn_72 @ f_pert - 2.0 * f_pert.sum())
    assert j_pert < -10.0, f"Signed box perturbation failed to beat -10: {j_pert}"

    # Calibration: C5_2 at s=0.65 > u1(C5) has J_s^box = -5, Delta_ent = 0, and psi >= 1.07 off I_5
    m_52, j_52, fmax_52, dent_52, Wn_52 = solve_m_and_jsbox(5, 2, 0.65)
    assert abs(-j_52 - 5.0) < 1e-6 and abs(dent_52) < 1e-9
    ind_52 = np.zeros(25, dtype=np.float64)
    for w in c5_sets["C5_2"]:
        ind_52[w[0] * 5 + w[1]] = 1.0
    psi_52 = Wn_52 @ ind_52
    assert float(np.min(psi_52[ind_52 == 0])) > 1.05

    # 2. Split-Wake Conservation Law + Galois Non-Tiling across C_5, Paley P_13^2, P_17^2, C_7^{1..5}, C_9^3
    def split_wake_cycle(words: list[tuple[int, ...]], q: int) -> dict:
        d = len(words[0])
        M = len(words)
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        psi: dict[tuple[int, ...], float] = {}
        for x in words:
            for deltas in itertools.product((-1, 0, 1), repeat=d):
                nz = sum(1 for dt in deltas if dt != 0)
                z = tuple((x[i] + deltas[i]) % q for i in range(d))
                psi[z] = psi.get(z, 0.0) + (u1 ** nz)
        Z_norm = M * ((q / vt_q) ** d)
        assert abs(sum(psi.values()) - Z_norm) < 1e-7
        H_Y = 0.0
        E_ln_psi = 0.0
        for val in psi.values():
            nu = val / Z_norm
            H_Y -= nu * math.log(nu)
            E_ln_psi += nu * math.log(val)
        V_wake = math.log(q) - H_Y / d
        Delta_dec = -E_ln_psi / d
        gap = math.log(vt_q) - math.log(M) / d
        assert abs((V_wake + Delta_dec) - gap) < 1e-9

        word_set = set(words)
        min_ext_gap = 1.0
        for z, val in psi.items():
            if z not in word_set:
                min_ext_gap = min(min_ext_gap, abs(val - 1.0))
        if q == 7:
            galois_floor = 0.25 * ((u1 / 4.0) ** d)
            assert min_ext_gap >= galois_floor - 1e-12
        return {
            "gap": round(gap, 6),
            "V_wake": round(V_wake, 6),
            "Delta_dec": round(Delta_dec, 6),
            "min_ext_abs_psi_minus_1": round(min_ext_gap, 6),
        }

    sw_c7 = {name: split_wake_cycle(words, 7) for name, words in c7_sets.items()}
    assert sw_c7["I_367"]["Delta_dec"] > 0.90 * sw_c7["I_367"]["gap"]

    sw_c5 = {}
    for name in ("C5_2", "C5_4_KF", "C5_tree5", "C5_tree7"):
        sw_c5[name] = split_wake_cycle(c5_sets[name], 5)
    assert abs(sw_c5["C5_2"]["gap"]) < 1e-10 and abs(sw_c5["C5_4_KF"]["gap"]) < 1e-10
    # O(1/d) decay on odd C_5 RADIUS trees
    assert sw_c5["C5_tree5"]["gap"] > sw_c5["C5_tree7"]["gap"] > 0.0

    # Paley P_13^2 (169v <= 500) and P_17^2 (289v <= 500): alpha=p, psi=1 identically, V_wake=Delta_dec=0
    sw_paley = {}
    for p in (13, 17):
        Ap = make_paley_graph(p)
        qres = {(t * t) % p for t in range(1, p)}
        a_qnr = next(t for t in range(2, p) if t not in qres)
        u1_p = 2.0 / (math.sqrt(p) + 1.0)
        Wp = np.eye(p, dtype=np.float64) + u1_p * Ap.astype(np.float64)
        Wp2 = np.kron(Wp, Wp)
        Ap2 = make_strong_product(Ap, Ap)
        ind_p = np.zeros(p * p, dtype=np.float64)
        for x in range(p):
            ind_p[x * p + (a_qnr * x) % p] = 1.0
        assert float(ind_p @ Ap2.astype(np.float64) @ ind_p) == 0.0
        psi_p = Wp2 @ ind_p
        max_dev = float(np.max(np.abs(psi_p - 1.0)))
        assert max_dev < 1e-12
        Z_norm = p * ((p / math.sqrt(p)) ** 2)
        nu_p = psi_p / Z_norm
        H_Y = -float(np.sum(nu_p * np.log(nu_p)))
        V_wake = math.log(p) - H_Y / 2.0
        Delta_dec = -float(np.sum(nu_p * np.log(psi_p))) / 2.0
        assert abs(V_wake) < 1e-12 and abs(Delta_dec) < 1e-12
        sw_paley[f"P_{p}^2"] = {"max_abs_psi_minus_1": max_dev, "V_wake": round(V_wake, 12), "Delta_dec": round(Delta_dec, 12)}

    # Sparse C_9^3 (729v > 500) witness refuting odd-k Galois non-tiling for k=9 + I_64 IS check
    c9_i64 = [(a, b, c) for a in (0, 2, 4, 6) for b in (0, 2, 4, 6) for c in (0, 2, 4, 6)]
    assert len(c9_i64) == 64
    verify_sparse_cycle_product_is(c9_i64, (9, 9, 9))
    c9_witness = [(1, 1, 0), (8, 0, 1), (0, 8, 8), (8, 1, 8)]
    verify_sparse_cycle_product_is(c9_witness, (9, 9, 9))
    u9 = 1.0 / (2.0 * math.cos(math.pi / 9.0))
    psi9_at_0 = 0.0
    for w in c9_witness:
        term = 1.0
        ok = True
        for coord in w:
            if coord == 0:
                pass
            elif coord in (1, 8):
                term *= u9
            else:
                ok = False
                break
        if ok:
            psi9_at_0 += term
    assert abs(psi9_at_0 - 1.0) < 1e-12

    # Track 2 Repair B s-tilting & s_2 = 1/(2 cos(3*pi/7)) > 1 check
    s2_galois = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    assert abs(s2_galois - 2.2469796) < 1e-6 and s2_galois > 1.0

    # Track 3 analytical bounds verification
    assert abs((1.0 + 3.0 * math.sqrt(2.0)) - 5.24264069) < 1e-6
    assert abs((5.0 + 4.0 * math.sqrt(2.0)) - 10.65685425) < 1e-6
    assert abs((4.0 + 5.0 * math.sqrt(2.0)) - 11.07106781) < 1e-6

    return {
        "Jsbox_C7_1_0.60": round(j_71, 6),
        "Jsbox_C7_2_0.60": round(j_72, 6),
        "Jsbox_C7_2_signed_pert": round(j_pert, 6),
        "Jsbox_C5_2_0.65": round(j_52, 6),
        "s2_galois": round(s2_galois, 7),
        "split_wake_C7": sw_c7,
        "split_wake_C5": sw_c5,
        "split_wake_Paley": sw_paley,
        "C9_3_psi_at_0": round(psi9_at_0, 12),
    }


# ---------------------------------------------------------------------------
# JSON Certificate, Witness, README, Governance, & Hygiene Validators
# ---------------------------------------------------------------------------


def _reject_nonfinite(const_str: str) -> None:
    raise ValueError(f"Non-finite JSON constant not allowed: {const_str}")


def validate_track_json(path: Path, expected_track: str) -> dict:
    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw, parse_constant=_reject_nonfinite)
    assert isinstance(data, dict), f"{path.name} root must be a JSON object"
    for req_key in ("status", "track", "baseline_commit", "calibration_controls", "claims", "results"):
        assert req_key in data, f"{path.name} missing required key: {req_key}"

    assert data["status"] == "PASS", f"{path.name} status must be PASS, got {data['status']}"
    assert data["track"] == expected_track, f"{path.name} track must be {expected_track}, got {data['track']}"
    assert data["baseline_commit"] == BASELINE_COMMIT, f"{path.name} baseline_commit mismatch"
    assert isinstance(data["calibration_controls"], dict) and len(data["calibration_controls"]) > 0
    assert isinstance(data["results"], dict) and len(data["results"]) > 0

    claims = data["claims"]
    assert isinstance(claims, list) and len(claims) > 0, f"{path.name} claims must be a non-empty list"
    rigor_counts: dict[str, int] = {}
    for idx, cl in enumerate(claims):
        assert isinstance(cl, dict), f"{path.name} claim[{idx}] must be an object"
        for k in ("id", "rigor", "verified", "summary"):
            assert k in cl, f"{path.name} claim[{idx}] missing {k}"
        assert isinstance(cl["id"], str) and cl["id"].strip()
        assert isinstance(cl["summary"], str) and cl["summary"].strip()
        assert isinstance(cl["verified"], bool)
        rigor = cl["rigor"]
        assert rigor in CANONICAL_RIGOR_LABELS, (
            f"{path.name} claim {cl['id']} uses non-canonical rigor label {rigor!r}"
        )
        rigor_counts[rigor] = rigor_counts.get(rigor, 0) + 1

    witness_checks = 0

    def _walk_witnesses(obj: object) -> None:
        nonlocal witness_checks
        if isinstance(obj, dict):
            if (
                "vertices" in obj
                and "moduli" in obj
                and isinstance(obj["vertices"], list)
                and isinstance(obj["moduli"], list)
            ):
                pts = [tuple(int(v) for v in p) for p in obj["vertices"]]
                mods = tuple(int(m) for m in obj["moduli"])
                if pts and all(isinstance(p, (list, tuple)) for p in obj["vertices"]):
                    verify_sparse_cycle_product_is(pts, mods)
                    witness_checks += 1
            for val in obj.values():
                _walk_witnesses(val)
        elif isinstance(obj, list):
            for item in obj:
                _walk_witnesses(item)

    _walk_witnesses(data["results"])

    return {
        "file": path.name,
        "status": data["status"],
        "claim_count": len(claims),
        "rigor_counts": rigor_counts,
        "witnesses_verified": witness_checks,
    }


def _split_md_row(line: str) -> list[str]:
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells: list[str] = []
    cur: list[str] = []
    in_math = False
    in_code = False
    for ch in s:
        if ch == "`":
            in_code = not in_code
            cur.append(ch)
        elif ch == "$" and not in_code:
            in_math = not in_math
            cur.append(ch)
        elif ch == "|" and not in_math and not in_code:
            cells.append("".join(cur).strip().strip("`"))
            cur = []
        else:
            cur.append(ch)
    cells.append("".join(cur).strip().strip("`"))
    return cells


def validate_readme_and_governance(pre_gate: bool) -> dict:
    readme_path = MOVE111_DIR / "README.md"
    assert readme_path.is_file(), f"Missing {readme_path}"
    readme = readme_path.read_text(encoding="utf-8")

    # Parse ## Claims table whenever rows exist
    table_rows = []
    if "## Claims" in readme:
        claims_sec = readme.split("## Claims", 1)[1]
        if "## Reproduction" in claims_sec:
            claims_sec = claims_sec.split("## Reproduction", 1)[0]
        elif "## Closing summary" in claims_sec:
            claims_sec = claims_sec.split("## Closing summary", 1)[0]
        for line in claims_sec.splitlines():
            s = line.strip()
            if not s.startswith("|"):
                continue
            cells = _split_md_row(s)
            if not cells or cells[0] in ("Claim", ":---", "---") or all(set(c) <= set("-: ") for c in cells):
                continue
            assert len(cells) >= 2, f"Malformed Claims row: {line}"
            status_label = cells[1]
            assert status_label in CANONICAL_RIGOR_LABELS, (
                f"Non-canonical rigor label in README.md Claims table: {status_label!r}"
            )
            table_rows.append({"claim": cells[0], "status": status_label})

    if not pre_gate:
        required_headings = [
            "## Capacity status",
            "## Current decision",
            "### Independent question",
            "## Cross-Pollination Synthesis",
            "## Folder layout",
            "## Evidence",
            "## Claims",
            "## Reproduction",
            "## Closing summary",
        ]
        for h in required_headings:
            assert h in readme, f"Move 111 README.md missing section: {h}"
        assert len(table_rows) >= 1, "Full Gate 1 requires at least 1 populated row in README.md ## Claims"
        evidence_sec = readme.split("## Evidence", 1)[1].split("## Claims", 1)[0]
        assert re.search(r"M111\.\d+", evidence_sec), "Full Gate 1 requires M111.k entries in README.md ## Evidence"

        # Required deliverables across M1-M4
        for rel in (
            "phase1_moves/TRACK1_HN_TUNNELING_REPAIR.md",
            "phase1_moves/TRACK2_SPLIT_WAKE_JSBOX_EXTERIOR_KKT.md",
            "phase1_moves/TRACK3_S3_ASSOCIATIVE_NONPSD.md",
            "phase1_moves/HN_CHI7_INGESTION_INDEX.md",
            "checks/README.md",
            "runs/track1_summary.md",
            "runs/track2_summary.md",
            "runs/track3_summary.md",
            "runs/SUMMARY.md",
        ):
            assert (MOVE111_DIR / rel).is_file(), f"Missing Move 111 deliverable: {rel}"

    # WORKING_STATE.md < 6,000 bytes
    ws_path = ROOT / "memory" / "WORKING_STATE.md"
    ws_bytes = len(ws_path.read_bytes())
    assert ws_bytes < 6000, f"WORKING_STATE.md must be < 6000 bytes (got {ws_bytes})"

    # Full-depth dataless == 0 check (find . -flags +dataless)
    dl_proc = subprocess.run(
        ["find", ".", "-flags", "+dataless"],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    dataless_lines = [ln for ln in dl_proc.stdout.splitlines() if ln.strip()]
    assert len(dataless_lines) == 0, f"Found iCloud dataless stubs: {dataless_lines}"

    # scratch/ clean check (.gitkeep only)
    scratch_dir = ROOT / "scratch"
    scratch_extra = (
        [p.name for p in scratch_dir.iterdir() if p.name != ".gitkeep"]
        if scratch_dir.is_dir()
        else []
    )
    assert len(scratch_extra) == 0, f"scratch/ must be empty except .gitkeep, found: {scratch_extra}"

    # Move 111 tree hygiene
    disallowed_suffixes = (".o", ".so", ".dylib", ".out", ".exe", ".bin", ".npz", ".npy", ".log", ".stdout", ".stderr", ".err")
    for p in MOVE111_DIR.rglob("*"):
        assert p.name != ".DS_Store", f"Disallowed .DS_Store at {p}"
        assert "__pycache__" not in p.parts, f"Disallowed __pycache__ at {p}"
        assert p.suffix not in disallowed_suffixes, f"Disallowed artifact at {p}"
        assert "transcript" not in p.name.lower(), f"Disallowed raw transcript at {p}"

    # Registry, board, & OBSTRUCTION_MATRIX.json checks
    campaigns = json.loads((ROOT / "research" / "campaigns.json").read_text(encoding="utf-8"))
    by_name = {c["name"]: c for c in campaigns["campaigns"]}
    assert by_name["2026-12-31_move111-constructive-repair-hn-tunneling"]["status"] == "active"

    matrix = json.loads((ROOT / "docs" / "OBSTRUCTION_MATRIX.json").read_text(encoding="utf-8"), parse_constant=_reject_nonfinite)
    meta = matrix["metadata"]
    buckets = matrix["buckets"]
    assert meta["total_buckets"] == len(buckets), "OBSTRUCTION_MATRIX total_buckets mismatch"
    assert sorted(b["id"] for b in buckets) == list(range(1, len(buckets) + 1)), "OBSTRUCTION_MATRIX IDs not contiguous"
    domain_set = set(meta["domains"])
    for b in buckets:
        assert REQUIRED_MATRIX_BUCKET_KEYS <= set(b.keys()), f"Bucket {b.get('id')} missing required keys"
        assert b["domain"] in domain_set, f"Bucket {b.get('id')} invalid domain {b['domain']!r}"
        assert len(b["key_paths"]) > 0
        for rel in b["key_paths"]:
            assert (ROOT / rel).exists(), f"Bucket {b['id']} missing path on disk: {rel}"

    board_txt = (ROOT / "docs" / "RESEARCH_BOARD.md").read_text(encoding="utf-8")
    if not pre_gate:
        assert by_name["2026-12-31_move110-split-octonion-action-wake"]["status"] == "closed", (
            "Move 110 must be closed in campaigns.json for full Gate 1"
        )
        m111_entries = set(by_name["2026-12-31_move111-constructive-repair-hn-tunneling"].get("entry", []))
        for req_entry in (
            "README.md",
            "phase1_moves/TRACK1_HN_TUNNELING_REPAIR.md",
            "phase1_moves/TRACK2_SPLIT_WAKE_JSBOX_EXTERIOR_KKT.md",
            "phase1_moves/TRACK3_S3_ASSOCIATIVE_NONPSD.md",
            "phase1_moves/HN_CHI7_INGESTION_INDEX.md",
            "runs/SUMMARY.md",
        ):
            assert req_entry in m111_entries, f"Move 111 entry missing {req_entry} in campaigns.json"
        assert f"[Active campaign](../{MOVE111_REL}/README.md)" in board_txt, (
            "RESEARCH_BOARD.md must point [Active campaign] to Move 111 for full Gate 1"
        )
        hn_idx_rel = f"{MOVE111_REL}/phase1_moves/HN_CHI7_INGESTION_INDEX.md"
        assert len(buckets) >= 182, f"Expected >= 182 buckets in OBSTRUCTION_MATRIX.json, got {len(buckets)}"
        assert any(hn_idx_rel in b["key_paths"] for b in buckets), (
            f"OBSTRUCTION_MATRIX.json must reference {hn_idx_rel} in a bucket key_paths"
        )

    return {
        "readme_claim_rows": table_rows,
        "working_state_bytes": ws_bytes,
        "dataless_count": len(dataless_lines),
        "scratch_extra": scratch_extra,
        "matrix_total_buckets": len(buckets),
        "move111_status": by_name["2026-12-31_move111-constructive-repair-hn-tunneling"]["status"],
        "move110_status": by_name["2026-12-31_move110-split-octonion-action-wake"]["status"],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Move 111 Independent Gate 1 Black-Box Verifier")
    ap.add_argument(
        "--pre-gate",
        action="store_true",
        help="Run calibration, theorem, governance, and any present Track JSON checks before M1-M4 land",
    )
    args = ap.parse_args()

    c5_sets = build_c5_calibration_sets()
    c7_sets = load_canonical_c7_sets()

    a3_summary = run_a3_calibration_gauntlet(c5_sets, c7_sets)
    t1_summary = verify_track1_p1_theorems(c7_sets, c5_sets)
    t2_summary = verify_track2_jsbox_and_split_wake(c7_sets, c5_sets)
    gov_summary = validate_readme_and_governance(pre_gate=args.pre_gate)

    track_specs = [
        ("track1", MOVE111_DIR / "data" / "track1_hn_tunneling.json", "Track 1"),
        ("track2", MOVE111_DIR / "data" / "track2_split_wake_jsbox.json", "Track 2"),
        ("track3", MOVE111_DIR / "data" / "track3_s3_associative.json", "Track 3"),
    ]
    track_reports: dict[str, dict] = {}
    json_claims_by_id: dict[str, str] = {}
    for key, tpath, expected_track in track_specs:
        if tpath.is_file():
            track_reports[key] = validate_track_json(tpath, expected_track)
            tdata = json.loads(tpath.read_text(encoding="utf-8"), parse_constant=_reject_nonfinite)
            for cl in tdata["claims"]:
                json_claims_by_id[cl["id"]] = cl["rigor"]
        elif not args.pre_gate:
            raise FileNotFoundError(f"Missing required Gate 1 certificate: {tpath}")
        else:
            track_reports[key] = {"present": False}

    if not args.pre_gate:
        readme_claims: dict[str, str] = {}
        for row in gov_summary["readme_claim_rows"]:
            m = re.search(r"(M111\.T\d+\.\d+)", row["claim"])
            assert m, f"README.md Claims row missing M111.Tx.y ID: {row['claim']}"
            readme_claims[m.group(1)] = row["status"]
        assert readme_claims == json_claims_by_id, (
            f"Mismatch between README.md Claims table and JSON claims: {readme_claims} vs {json_claims_by_id}"
        )

    gov_summary["readme_claim_rows"] = len(gov_summary["readme_claim_rows"])

    report = {
        "status": "PASS",
        "mode": "pre-gate" if args.pre_gate else "full-gate1",
        "baseline_commit": BASELINE_COMMIT,
        "a3_calibration_gauntlet": a3_summary,
        "track1_p1_theorems": t1_summary,
        "track2_jsbox_and_split_wake": t2_summary,
        "governance": gov_summary,
        "tracks": track_reports,
    }
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
