#!/usr/bin/env python3
"""Independent black-box acceptance & Gate 1 verification suite for Move 112.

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
      python3 -B -W error .../checks/test_move112_gate1.py
  - Pre-gate scaffold/baseline check (passes before M1-M4 land):
      python3 -B -W error .../checks/test_move112_gate1.py --pre-gate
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
from scipy.optimize import linprog, minimize

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
MOVE112_REL = "research/08_open_exploration/2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7"
MOVE112_DIR = ROOT / MOVE112_REL
MOVE111_SLUG = "2026-12-31_move111-constructive-repair-hn-tunneling"
MOVE112_SLUG = "2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7"
BASELINE_COMMIT = "40693fd44f7a832b426c8334ca342daae3004b3b"
MAX_DENSE_N = 500
OCEAN_RATE = 3.258858884021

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

REQUIRED_MATRIX_KEYS = frozenset(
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
# Independent Graph, Exact Arithmetic, & SDP Primitives
# ---------------------------------------------------------------------------


def build_empty_graph(m: int) -> np.ndarray:
    assert 1 <= m <= MAX_DENSE_N
    return np.zeros((m, m), dtype=np.int8)


def build_complete_graph(m: int) -> np.ndarray:
    assert 1 <= m <= MAX_DENSE_N
    adj = np.ones((m, m), dtype=np.int8)
    np.fill_diagonal(adj, 0)
    return adj


def build_cycle_graph(q: int) -> np.ndarray:
    assert 3 <= q <= MAX_DENSE_N
    adj = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        adj[i, (i + 1) % q] = 1
        adj[i, (i - 1) % q] = 1
    return adj


def build_path_graph(n: int) -> np.ndarray:
    assert 2 <= n <= MAX_DENSE_N
    adj = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        adj[i, i + 1] = 1
        adj[i + 1, i] = 1
    return adj


def build_paley_graph(p: int) -> np.ndarray:
    assert 5 <= p <= MAX_DENSE_N and p % 4 == 1
    qr = {(t * t) % p for t in range(1, p)}
    adj = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(i + 1, p):
            if (j - i) % p in qr:
                adj[i, j] = 1
                adj[j, i] = 1
    return adj


def build_complement(adj: np.ndarray) -> np.ndarray:
    n = adj.shape[0]
    assert n <= MAX_DENSE_N
    return (1 - adj - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    assert na + nb <= MAX_DENSE_N
    out = np.zeros((na + nb, na + nb), dtype=np.int8)
    out[:na, :na] = A
    out[na:, na:] = B
    return out


def build_strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    assert na * nb <= MAX_DENSE_N
    ca = A.astype(np.int8) + np.eye(na, dtype=np.int8)
    cb = B.astype(np.int8) + np.eye(nb, dtype=np.int8)
    prod = np.kron(ca, cb) - np.eye(na * nb, dtype=np.int8)
    return (prod > 0).astype(np.int8)


def build_h8_graph() -> np.ndarray:
    pts = (0, 1, 3, 4, 5, 8, 13, 16)
    qr = {(t * t) % 17 for t in range(1, 17)}
    n = len(pts)
    sub = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if (pts[i] - pts[j]) % 17 in qr:
                sub[i, j] = 1
                sub[j, i] = 1
    return build_complement(sub)


def build_g27_srg() -> np.ndarray:
    """Construct Schlafli complement SRG(27,10,1,5) from 27 lines on a cubic surface."""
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
            edge = False
            if u[0] in ("A", "B") and v[0] in ("A", "B") and u[0] != v[0]:
                edge = u[1] != v[1]
            elif u[0] in ("A", "B") and v[0] == "C":
                edge = u[1] in (v[1], v[2])
            elif u[0] == "C" and v[0] in ("A", "B"):
                edge = v[1] in (u[1], u[2])
            elif u[0] == "C" and v[0] == "C":
                edge = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if edge:
                adj[i, j] = 1
                adj[j, i] = 1
    return adj


def lovasz_theta_primal_sdp(adj: np.ndarray) -> float:
    """Primal Lovasz theta SDP: max sum(X) s.t. tr(X)=1, X_edge=0, X >> 0."""
    n = adj.shape[0]
    assert n <= MAX_DENSE_N
    X = cp.Variable((n, n), PSD=True)
    cons = [cp.trace(X) == 1.0]
    rr, cc = np.where(np.triu(adj, k=1) == 1)
    if len(rr) > 0:
        cons.append(X[rr, cc] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Primal SDP failed: {prob.status}"
    return float(prob.value)


def lovasz_theta_dual_sdp(adj: np.ndarray) -> float:
    """Dual Lovasz theta SDP: min t s.t. t I - J - B >> 0, B_ii=0, B_nonedge=0."""
    n = adj.shape[0]
    assert n <= MAX_DENSE_N
    t_var = cp.Variable()
    B = cp.Variable((n, n), symmetric=True)
    cons = [cp.diag(B) == 0.0, t_var * np.eye(n) - np.ones((n, n)) - B >> 0]
    rr, cc = np.where((adj == 0) & (np.triu(np.ones((n, n), dtype=np.int8), k=1) == 1))
    if len(rr) > 0:
        cons.append(B[rr, cc] == 0.0)
    prob = cp.Problem(cp.Minimize(t_var), cons)
    prob.solve(solver="CLARABEL")
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Dual SDP failed: {prob.status}"
    return float(prob.value)


def rational_rank(rows: list[list[int]]) -> int:
    m = len(rows)
    n = len(rows[0])
    mat = [[Fraction(v) for v in row] for row in rows]
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if mat[i][c] != 0), None)
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = Fraction(1, 1) / mat[r][c]
        for j in range(c, n):
            mat[r][j] *= inv
        for i in range(m):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                for j in range(c, n):
                    mat[i][j] -= fac * mat[r][j]
        r += 1
        if r == m:
            break
    return r


def rational_det(rows: list[list[int]]) -> Fraction:
    n = len(rows)
    mat = [[Fraction(v) for v in row] for row in rows]
    det = Fraction(1, 1)
    for c in range(n):
        piv = next((i for i in range(c, n) if mat[i][c] != 0), None)
        if piv is None:
            return Fraction(0, 1)
        if piv != c:
            mat[c], mat[piv] = mat[piv], mat[c]
            det = -det
        pv = mat[c][c]
        det *= pv
        for i in range(c + 1, n):
            if mat[i][c] != 0:
                fac = mat[i][c] / pv
                for j in range(c, n):
                    mat[i][j] -= fac * mat[c][j]
    return det


def exact_alpha_bnb(adj: np.ndarray) -> int:
    n = adj.shape[0]
    assert n <= 40
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if adj[i, j]:
                m |= 1 << j
        nbr[i] = m
    best = 0

    def rec(cur: int, cand: int) -> None:
        nonlocal best
        if cur + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, cur)
            return
        lsb = cand & -cand
        v = lsb.bit_length() - 1
        rec(cur + 1, cand & ~(nbr[v] | lsb))
        rec(cur, cand & ~lsb)

    rec(0, (1 << n) - 1)
    return best


def verify_sparse_cycle_is(words: list[tuple[int, ...]], moduli: tuple[int, ...]) -> None:
    """Exact sparse zero-conflict verifier for strong product C_{m_1} x ... x C_{m_d}."""
    assert len(set(words)) == len(words), "Duplicate word in IS"
    d = len(moduli)
    for w in words:
        assert len(w) == d, f"Word dimension mismatch: {len(w)} != {d}"
        for ax in range(d):
            assert 0 <= w[ax] < moduli[ax], f"Coordinate out of range: {w[ax]} not in [0, {moduli[ax]})"
    m = len(words)
    for i in range(m - 1):
        wi = words[i]
        for j in range(i + 1, m):
            wj = words[j]
            adj_all = True
            for ax in range(d):
                mod = moduli[ax]
                df = abs(wi[ax] - wj[ax]) % mod
                if min(df, mod - df) >= 2:
                    adj_all = False
                    break
            if adj_all:
                raise AssertionError(f"Strong-product conflict between {wi} and {wj} on moduli {moduli}")


def verify_cohom(src_adj: np.ndarray, dst_adj: np.ndarray, mapping: list[int]) -> None:
    n = src_adj.shape[0]
    assert len(mapping) == n
    for i in range(n):
        for j in range(i + 1, n):
            if src_adj[i, j] == 0:
                u, v = mapping[i], mapping[j]
                assert u != v and dst_adj[u, v] == 0, f"Cohom violation ({i},{j}) -> ({u},{v})"


# ---------------------------------------------------------------------------
# Canonical Datasets (C_7^{1..5}, C_5 Controls, C_9^3)
# ---------------------------------------------------------------------------


def load_c7_benchmarks() -> dict[str, list[tuple[int, ...]]]:
    i3 = [(0,), (2,), (4,)]
    i10 = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
    i33 = [
        (0, 1, 1), (0, 4, 2), (0, 4, 4), (0, 6, 0), (0, 6, 5),
        (1, 1, 4), (1, 1, 6), (1, 3, 0), (1, 6, 3),
        (2, 1, 2), (2, 3, 3), (2, 3, 5), (2, 5, 6), (2, 6, 1),
        (3, 0, 4), (3, 0, 6), (3, 2, 0), (3, 4, 1), (3, 5, 4),
        (4, 0, 2), (4, 2, 5), (4, 3, 3), (4, 4, 6),
        (5, 0, 5), (5, 1, 0), (5, 3, 1), (5, 5, 2), (5, 5, 4), (5, 6, 0),
        (6, 0, 3), (6, 2, 3), (6, 2, 5), (6, 4, 6),
    ]
    p108 = ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "euler_d4_108.json"
    i108 = [tuple(int(x) for x in v) for v in json.loads(p108.read_text(encoding="utf-8"))["vertices"]]
    assert len(i108) == 108

    p367 = ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "d5_chiral_367_champion.json"
    i367 = [tuple(int(x) for x in v) for v in json.loads(p367.read_text(encoding="utf-8"))["vertices"]]
    assert len(i367) == 367
    return {"I_3": i3, "I_10": i10, "I_33": i33, "I_108": i108, "I_367": i367}


def build_c5_benchmarks() -> dict[str, list[tuple[int, ...]]]:
    c5_2 = [(u, (2 * u) % 5) for u in range(5)]
    c5_4_kf = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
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
# Section 5.2.1: Full A3 Calibration Gauntlet
# ---------------------------------------------------------------------------


def run_a3_gauntlet(
    c5_sets: dict[str, list[tuple[int, ...]]],
    c7_sets: dict[str, list[tuple[int, ...]]],
) -> dict:
    # 1. K_1 = 1 and K_m_bar = m (m = 1..6)
    K1 = build_complete_graph(1)
    assert exact_alpha_bnb(K1) == 1
    assert abs(lovasz_theta_dual_sdp(K1) - 1.0) < 1e-6
    km_bars: dict[str, float] = {}
    for m in range(1, 7):
        Kmb = build_empty_graph(m)
        assert exact_alpha_bnb(Kmb) == m
        vp = lovasz_theta_primal_sdp(Kmb)
        vd = lovasz_theta_dual_sdp(Kmb)
        assert abs(vp - float(m)) < 1e-6 and abs(vd - float(m)) < 1e-6
        km_bars[str(m)] = round(vd, 7)

    # 2. C_5 = sqrt(5), C5_4_KF (25v), C5_tree5/7/9 (sparse), d=20 tree
    C5 = build_cycle_graph(5)
    vt_c5 = lovasz_theta_dual_sdp(C5)
    assert abs(vt_c5 - math.sqrt(5.0)) < 1e-6
    assert exact_alpha_bnb(C5) == 2

    assert len(c5_sets["C5_2"]) == 5
    assert len(c5_sets["C5_4_KF"]) == 25
    assert len(c5_sets["C5_tree5"]) == 50
    assert len(c5_sets["C5_tree7"]) == 250
    assert len(c5_sets["C5_tree9"]) == 1250
    for words in c5_sets.values():
        verify_sparse_cycle_is(words, (5,) * len(words[0]))
    for words in c7_sets.values():
        verify_sparse_cycle_is(words, (7,) * len(words[0]))

    ball_d20 = sum(math.comb(20, j) * (2 ** (20 - j)) * (3 ** j) for j in range(2))
    mu_d20 = Fraction(ball_d20, 5 ** 10)
    assert mu_d20 == Fraction(32_505_856, 9_765_625) and mu_d20 > 1
    d20_slice = [w * 4 for w in c5_sets["C5_tree5"]]
    verify_sparse_cycle_is(d20_slice, (5,) * 20)

    # 3. G_27: SRG(27,10,1,5), alpha=6, Q-rank(I-A)=7, unimodular 7x7 minor, vt=9
    G27 = build_g27_srg()
    assert np.all(G27.sum(axis=1) == 10)
    G27_sq = G27.astype(int) @ G27.astype(int)
    assert np.all(G27_sq[G27 == 1] == 1)
    assert np.all(G27_sq[(G27 == 0) & (~np.eye(27, dtype=bool))] == 5)
    alpha_g27 = exact_alpha_bnb(G27)
    assert alpha_g27 == 6
    I_minus_G27 = (np.eye(27, dtype=int) - G27.astype(int)).tolist()
    rk_g27 = rational_rank(I_minus_G27)
    assert rk_g27 == 7
    minor_idx = [0, 1, 2, 3, 4, 5, 12]
    det_7 = rational_det([[I_minus_G27[r][c] for c in minor_idx] for r in minor_idx])
    assert abs(det_7) == 1
    vt_g27 = lovasz_theta_dual_sdp(G27)
    assert abs(vt_g27 - 9.0) < 1e-6

    # 4. P_6 = 3, H_8 <= 3.301694, W32.3
    P6 = build_path_graph(6)
    K3b = build_empty_graph(3)
    verify_cohom(P6, K3b, [0, 0, 1, 1, 2, 2])
    verify_cohom(K3b, P6, [0, 2, 4])
    vt_p6 = lovasz_theta_dual_sdp(P6)
    assert abs(vt_p6 - 3.0) < 1e-6

    H8 = build_h8_graph()
    C7 = build_cycle_graph(7)
    verify_cohom(H8, C7, [0, 3, 1, 4, 6, 2, 2, 5])
    vt_h8 = lovasz_theta_dual_sdp(H8)
    assert abs(vt_h8 - 3.3016943425) < 1e-5 and vt_h8 <= 3.30169438

    vt_c7_exact = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt_c7 = lovasz_theta_dual_sdp(C7)
    vt_c7c = lovasz_theta_dual_sdp(build_complement(C7))
    assert abs(vt_c7 - vt_c7_exact) < 1e-6
    assert abs(vt_c7 * vt_c7c - 7.0) < 1e-5
    assert 2.109916264 < vt_c7c <= math.sqrt(5.0) + 1e-12

    # 5. Strong product & disjoint union laws
    vt_c5_sq = lovasz_theta_dual_sdp(build_strong_product(C5, C5))
    vt_c5_u_k1 = lovasz_theta_dual_sdp(build_disjoint_union(C5, K1))
    assert abs(vt_c5_sq - 5.0) < 1e-5
    assert abs(vt_c5_u_k1 - (vt_c5 + 1.0)) < 1e-5

    # 6. Paley P_13 / P_13^2 (169v) & P_17 / P_17^2 (289v)
    paley_rep = {}
    for p in (13, 17):
        Ap = build_paley_graph(p)
        assert exact_alpha_bnb(Ap) == 3
        vt_p = lovasz_theta_dual_sdp(Ap)
        assert abs(vt_p - math.sqrt(float(p))) < 1e-6
        Ap2 = build_strong_product(Ap, Ap)
        assert Ap2.shape[0] == p * p <= MAX_DENSE_N
        # Exact Lovasz dual certificate M1 = sqrt(p) I + (2*sqrt(p)/(sqrt(p)+1)) A_p >> J
        c_pal = 2.0 * math.sqrt(float(p)) / (math.sqrt(float(p)) + 1.0)
        M1 = math.sqrt(float(p)) * np.eye(p) + c_pal * Ap.astype(np.float64)
        M2 = np.kron(M1, M1)
        assert float(np.min(np.linalg.eigvalsh(M2 - np.ones((p * p, p * p))))) > -1e-10
        assert np.max(np.abs(np.diag(M2) - float(p))) < 1e-10
        non_edge_mask = (Ap2 == 0) & (~np.eye(p * p, dtype=bool))
        assert float(np.max(np.abs(M2[non_edge_mask]))) < 1e-10
        vt_p2 = float(p)
        qr = {(t * t) % p for t in range(1, p)}
        qnr = next(t for t in range(2, p) if t not in qr)
        is_p2 = [(x, (qnr * x) % p) for x in range(p)]
        for i in range(p):
            for j in range(i + 1, p):
                u = is_p2[i][0] * p + is_p2[i][1]
                v = is_p2[j][0] * p + is_p2[j][1]
                assert Ap2[u, v] == 0
        paley_rep[f"P_{p}"] = {"vt_1": round(vt_p, 8), "vt_2": round(vt_p2, 8), "alpha_2_witness": p}

    # 7. Sparse C_9^3 (729v): I_64 + 4-pt psi^(9)(0)=1 witness
    c9_i64 = [(a, b, c) for a in (0, 2, 4, 6) for b in (0, 2, 4, 6) for c in (0, 2, 4, 6)]
    assert len(c9_i64) == 64
    verify_sparse_cycle_is(c9_i64, (9, 9, 9))
    c9_4pt = [(1, 1, 0), (8, 0, 1), (0, 8, 8), (8, 1, 8)]
    verify_sparse_cycle_is(c9_4pt, (9, 9, 9))
    u9 = 1.0 / (2.0 * math.cos(math.pi / 9.0))
    psi9_0 = 0.0
    for w in c9_4pt:
        t = 1.0
        ok = True
        for c in w:
            if c == 0:
                pass
            elif c in (1, 8):
                t *= u9
            else:
                ok = False
                break
        if ok:
            psi9_0 += t
    assert abs(psi9_0 - 1.0) < 1e-12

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
        "paley": paley_rep,
        "C9_3_I64_size": len(c9_i64),
        "C9_3_psi_at_0": round(psi9_0, 12),
    }


# ---------------------------------------------------------------------------
# Independent Move 112 Anchor Invariants (Tracks 1, 2, 3)
# ---------------------------------------------------------------------------


def _kron_power(mat: np.ndarray, n: int) -> np.ndarray:
    out = mat.copy()
    for _ in range(n - 1):
        out = np.kron(out, mat)
    assert out.shape[0] <= MAX_DENSE_N
    return out


def _solve_kkt_simplex(Ks_n: np.ndarray, seed: int, extra_seeds: list[np.ndarray] | None = None) -> tuple[float, np.ndarray]:
    N = Ks_n.shape[0]
    assert N <= MAX_DENSE_N
    rng = np.random.default_rng(seed)
    cands: list[tuple[float, np.ndarray]] = []
    starts = [np.ones(N) / N]
    if extra_seeds:
        starts.extend(extra_seeds)
    starts.extend(rng.dirichlet(np.ones(N) * 0.5) for _ in range(16 if N <= 60 else 12))

    # Fast multiplicative/mirror-descent pre-conditioning + SLSQP only on top seeds
    for x0 in starts:
        p_cur = np.maximum(x0, 0.0)
        p_cur /= p_cur.sum()
        if N <= 60:
            for _ in range(40):
                p_cur = p_cur / np.maximum(Ks_n @ p_cur, 1e-15)
                p_cur /= p_cur.sum()
            cands.append((float(p_cur @ Ks_n @ p_cur), p_cur))
        else:
            # Mirror-descent / Frank-Wolfe + exact support polish for larger N (still <= 500)
            for step in range(250):
                grad = 2.0 * (Ks_n @ p_cur)
                eta = 0.25 / math.sqrt(step + 1.0)
                p_cur = p_cur * np.exp(-eta * (grad - float(grad.min())))
                p_cur /= p_cur.sum()
            cands.append((float(p_cur @ Ks_n @ p_cur), p_cur))

    cands.sort(key=lambda item: item[0])
    top_k = len(cands) if N <= 60 else 3
    best_val = float("inf")
    best_p = None
    for _, p_init in cands[:top_k]:
        res = minimize(
            lambda p: float(p @ Ks_n @ p),
            p_init,
            jac=lambda p: 2.0 * (Ks_n @ p),
            bounds=[(0.0, 1.0)] * N,
            constraints={"type": "eq", "fun": lambda p: float(np.sum(p)) - 1.0, "jac": lambda p: np.ones(N)},
            method="SLSQP",
            options={"ftol": 1e-14, "maxiter": 500},
        )
        if res.fun < best_val:
            best_val = float(res.fun)
            best_p = res.x
    assert best_p is not None
    p = np.maximum(best_p, 0.0)
    p /= p.sum()
    m_val = float(p @ Ks_n @ p)
    supp = p > 1e-8
    wp = Ks_n @ p
    assert np.max(np.abs(wp[supp] - m_val)) < 1e-6
    if np.any(~supp):
        assert np.min(wp[~supp]) >= m_val - 1e-6
    return m_val, p


def verify_track1_anchor_invariants(
    c7_sets: dict[str, list[tuple[int, ...]]],
) -> dict:
    """Verify Repair B s-tilting identity, C7^3 s=29/50 rational witness, Paley/C5 controls, and G-a / T_MDS."""
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    s2_7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    vt_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    assert abs(u1_7 - 0.55495813) < 1e-6
    assert abs(s2_7 - 2.24697960) < 1e-6

    A7 = build_cycle_graph(7).astype(np.float64)
    Ku_7 = np.eye(7) + u1_7 * A7

    tilting_rep = {}
    for n, s in ((1, 0.58), (1, 1.05), (2, 0.58), (2, 1.05), (3, 0.58)):
        Ks_n = _kron_power(np.eye(7) + s * A7, n)
        Ku_n = _kron_power(Ku_7, n)
        extra = None
        if n == 3 and abs(s - 0.58) < 1e-9:
            ind_33 = np.zeros(7 ** 3, dtype=np.float64)
            for w in c7_sets["I_33"]:
                ind_33[w[0] * 49 + w[1] * 7 + w[2]] = 1.0
            holes_33 = ((Ks_n @ ind_33) < 1.0 - 1e-9).astype(np.float64)
            extra = [ind_33 + 0.05 * holes_33]
        m_val, p = _solve_kkt_simplex(Ks_n, seed=11200 + n * 100 + int(round(s * 100)), extra_seeds=extra)
        psi_u = Ku_n @ p
        psi_s = Ks_n @ p
        nu_u = ((vt_7 / 7.0) ** n) * psi_u
        assert abs(float(nu_u.sum()) - 1.0) < 1e-9

        sgap = math.log(vt_7) + math.log(m_val) / n
        g_s = psi_s / m_val
        E_ext = float(np.sum(nu_u * np.log(g_s))) / n
        Phi_s = float(np.sum(nu_u * np.log(psi_s / psi_u))) / n
        D_cov = math.log(7.0) + float(np.sum(nu_u * np.log(nu_u))) / n
        mu_u = float(p @ Ku_n @ p)
        lnRs_n = math.log(m_val / mu_u) / n

        tilt_res = abs((sgap + E_ext) - (Phi_s + D_cov))
        assert tilt_res < 1e-10, f"s-tilting identity residual {tilt_res} at n={n}, s={s}"
        assert sgap >= D_cov + lnRs_n - 1e-10, f"Spectral floor violated at n={n}, s={s}"

        supp_idx = np.where(p > 1e-7)[0]
        if s > 1.0:
            # Verify support is exact independent set in C7^n
            A7_n = _kron_power(np.eye(7) + A7, n) - np.eye(7 ** n)
            sub_adj = A7_n[np.ix_(supp_idx, supp_idx)]
            assert float(np.max(np.abs(sub_adj))) == 0.0, f"s={s}>1 support is not an IS!"

        H_p = -float(np.sum(p[p > 1e-15] * np.log(p[p > 1e-15])))
        delta_dec = math.log(vt_7) - H_p / n - D_cov
        if n == 1 and abs(s - 0.58) < 1e-9:
            assert delta_dec < -0.31, f"Expected negative Delta_dec at n=1, s=0.58, got {delta_dec}"
        if n == 3 and abs(s - 0.58) < 1e-9:
            # Exact rational Fraction evaluation on the discrete support
            p_rat = [Fraction(0, 1)] * (7 ** 3)
            # Round p on support to exact rational and re-normalize exactly
            ints = [round(float(p[idx]) * 10**9) for idx in supp_idx]
            tot = sum(ints)
            for idx, num in zip(supp_idx, ints):
                p_rat[int(idx)] = Fraction(num, tot)
            s_rat = Fraction(29, 50)
            m3_num = Fraction(0, 1)
            # Sparse exact evaluation using C7^3 adjacency
            nz_list = [(int(idx), p_rat[int(idx)]) for idx in supp_idx if p_rat[int(idx)] > 0]
            for i_idx, pi in nz_list:
                xi = ((i_idx // 49) % 7, (i_idx // 7) % 7, i_idx % 7)
                for j_idx, pj in nz_list:
                    xj = ((j_idx // 49) % 7, (j_idx // 7) % 7, j_idx % 7)
                    w_ij = Fraction(1, 1)
                    ok = True
                    for ax in range(3):
                        df = abs(xi[ax] - xj[ax]) % 7
                        cd = min(df, 7 - df)
                        if cd > 1:
                            ok = False
                            break
                        if cd == 1:
                            w_ij *= s_rat
                    if ok:
                        m3_num += pi * pj * w_ij
            inv_m3 = Fraction(1, 1) / m3_num
            assert float(inv_m3) >= 35.5586, f"Expected 1/m3 >= 35.5586, got {float(inv_m3)}"

        tilting_rep[f"n{n}_s{s}"] = {
            "inv_m": round(1.0 / m_val, 8),
            "sgap": round(sgap, 8),
            "E_ext": round(E_ext, 8),
            "Phi_s": round(Phi_s, 8),
            "D_cov": round(D_cov, 8),
            "Delta_dec": round(delta_dec, 6),
            "tilt_res": tilt_res,
            "supp_size": int(len(supp_idx)),
        }

    # 1-point beta-expansion O(u1^n) decay check
    over_3 = (u1_7 + u1_7 ** 2 + u1_7 ** 3) - 1.0
    over_5 = (u1_7 + u1_7 ** 2 + u1_7 ** 4 + u1_7 ** 5) - 1.0
    assert 0.0 < over_3 < 0.034 and over_3 < u1_7 ** 3
    assert 0.0 < over_5 < 0.011 and over_5 < u1_7 ** 5

    # Paley P_13^2, P_17^2 g_s^* = s + ((p-1)/4) s^2 > 1 at s=0.58 & C5^2 at s=0.65
    for p_pal in (13, 17):
        g_pal = 0.58 + ((p_pal - 1) / 4.0) * (0.58 ** 2)
        assert g_pal > 1.5
    A5 = build_cycle_graph(5).astype(np.float64)
    Ks_52 = _kron_power(np.eye(5) + 0.65 * A5, 2)
    m_52, _ = _solve_kkt_simplex(Ks_52, seed=5265)
    assert abs((1.0 / m_52) - 5.0) < 1e-6

    # G-a anchor: {0,2,4}^((1-lam)n) x I_{367}^m rate at delta=0.01 vs 3*exp(0.23378*delta)
    r_367 = 367.0 ** 0.2
    f_367 = 1.6472814
    lam = 0.01 / (2.0 - f_367)
    ga_rate = (3.0 ** (1.0 - lam)) * (r_367 ** lam)
    assert ga_rate >= 3.0 * math.exp(0.23378 * 0.01) - 1e-5

    # T_MDS(I_3, 3) deterministic parity code: 9 vertices in C7^3, every slice x_K=c has c_j^slice <= 1
    t_mds = [(2 * a % 7, 2 * b % 7, 2 * ((-a - b) % 3) % 7) for a in range(3) for b in range(3)]
    verify_sparse_cycle_is(t_mds, (7, 7, 7))
    for k_ax in (0, 1, 2):
        for val in (0, 2, 4):
            sl = [w for w in t_mds if w[k_ax] == val]
            assert len(sl) == 3
            for j_ax in (0, 1, 2):
                if j_ax == k_ax:
                    continue
                other = next(ax for ax in (0, 1, 2) if ax not in (k_ax, j_ax))
                for i in range(len(sl)):
                    for m in range(i + 1, len(sl)):
                        df = abs(sl[i][other] - sl[m][other]) % 7
                        assert min(df, 7 - df) >= 2

    return {
        "u1_C7": round(u1_7, 8),
        "s2_C7": round(s2_7, 8),
        "tilting": tilting_rep,
        "beta_overshoot_n3_n5": [round(over_3, 6), round(over_5, 6)],
        "ga_rate_delta0.01": round(ga_rate, 6),
        "T_MDS_I3_3_size": len(t_mds),
    }


def verify_track2_anchor_and_witness(track2_data: dict | None) -> dict:
    """Verify Class U m=2 floor constants and independently audit any positive S3 4-tensor witness."""
    vt_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt_7_sq = vt_7 ** 2
    c7_floor = 5.0 + 4.0 * math.sqrt(2.0)
    c7_29blue = 4.0 + 5.0 * math.sqrt(2.0)
    c5_m2_unif = 1.0 + 3.0 * math.sqrt(2.0)
    g27_blue = 5.0 * math.sqrt(2.0)
    assert c7_floor < vt_7_sq < c7_29blue
    assert c5_m2_unif > 5.0 and g27_blue > 7.0

    # Independent Bukh-Cox 2^5-subset monotone elemental-submodular LP on C_5 -> 2.500000
    n_c5 = 5
    n_sub = 1 << n_c5
    c_obj = np.zeros(n_sub, dtype=np.float64)
    c_obj[n_sub - 1] = -1.0
    lp_rows = []
    lp_rhs = []
    for mask in range(n_sub):
        for i in range(n_c5):
            if not (mask & (1 << i)):
                row = np.zeros(n_sub, dtype=np.float64)
                row[mask] = 1.0
                row[mask | (1 << i)] = -1.0
                lp_rows.append(row)
                lp_rhs.append(0.0)
        for i in range(n_c5):
            if mask & (1 << i):
                continue
            for j in range(i + 1, n_c5):
                if mask & (1 << j):
                    continue
                row = np.zeros(n_sub, dtype=np.float64)
                row[mask] = 1.0
                row[mask | (1 << i) | (1 << j)] = 1.0
                row[mask | (1 << i)] = -1.0
                row[mask | (1 << j)] = -1.0
                lp_rows.append(row)
                lp_rhs.append(0.0)
    for i in range(n_c5):
        r1 = np.zeros(n_sub, dtype=np.float64)
        r1[1 << i] = 1.0
        lp_rows.append(r1)
        lp_rhs.append(1.0)
        r2 = np.zeros(n_sub, dtype=np.float64)
        r2[(1 << i) | (1 << ((i + 1) % n_c5))] = 1.0
        lp_rows.append(r2)
        lp_rhs.append(1.0)
    a_eq = np.zeros((1, n_sub), dtype=np.float64)
    a_eq[0, 0] = 1.0
    bc_res = linprog(
        c_obj,
        A_ub=np.array(lp_rows, dtype=np.float64),
        b_ub=np.array(lp_rhs, dtype=np.float64),
        A_eq=a_eq,
        b_eq=np.array([0.0], dtype=np.float64),
        bounds=(0.0, None),
        method="highs",
    )
    assert bc_res.success
    bc_c5 = -float(bc_res.fun)
    assert abs(bc_c5 - 2.5) < 1e-5, f"Bukh-Cox C5 LP expected 2.5, got {bc_c5}"

    witness_audit = {"positive_witness_checked": False}
    if track2_data is not None:
        res = track2_data.get("results", {})
        # Check if Track 2 claims a positive S3 witness on C7^2 / G27 / C5^2
        for key in ("positive_s3_witness", "s3_witness", "tensor_witness"):
            w = res.get(key)
            if isinstance(w, dict) and w.get("present", True) and "entries" in w:
                # Independent clique-fitting check: entries = [[x0,x1,x2,x3,re,im], ...] or nested
                graph_name = w.get("graph", "C7^2")
                if graph_name == "C7^2":
                    C7 = build_cycle_graph(7)
                    adj = build_strong_product(C7, C7)
                elif graph_name == "G27":
                    adj = build_g27_srg()
                elif graph_name == "C5^2":
                    C5 = build_cycle_graph(5)
                    adj = build_strong_product(C5, C5)
                else:
                    raise AssertionError(f"Unsupported witness graph {graph_name!r}")
                n = adj.shape[0]
                diag_seen = set()
                for item in w["entries"]:
                    x0, x1, x2, x3 = int(item[0]), int(item[1]), int(item[2]), int(item[3])
                    val = complex(float(item[4]), float(item[5]) if len(item) > 5 else 0.0)
                    assert all(0 <= x < n for x in (x0, x1, x2, x3))
                    if x0 == x1 == x2 == x3:
                        assert abs(val - 1.0) < 1e-9, f"T_vvvv != 1 at {x0}: {val}"
                        diag_seen.add(x0)
                    elif abs(val) > 1e-12:
                        pts = (x0, x1, x2, x3)
                        for a in range(4):
                            for b in range(a + 1, 4):
                                u, v = pts[a], pts[b]
                                assert u == v or adj[u, v] == 1, f"Non-clique support {pts} in {graph_name}"
                assert len(diag_seen) == n, f"Missing diagonal 1s in witness ({len(diag_seen)} != {n})"
                witness_audit = {"positive_witness_checked": True, "graph": graph_name, "vertices": n}

    return {
        "c7_m2_floor": round(c7_floor, 6),
        "vt7_sq": round(vt_7_sq, 6),
        "c7_29blue": round(c7_29blue, 6),
        "c5_m2_unif": round(c5_m2_unif, 6),
        "g27_allblue": round(g27_blue, 6),
        "bukh_cox_C5": round(bc_c5, 6),
        "witness_audit": witness_audit,
    }


def verify_track3_anchor_invariants(
    c7_sets: dict[str, list[tuple[int, ...]]],
    track3_data: dict | None,
) -> dict:
    """Verify d=6 target 1198, Odd-Cycle Overlap-Choking, I_367 seam, and any d=6 witness."""
    assert math.ceil(OCEAN_RATE ** 6) == 1198
    assert (1198 ** (1.0 / 6.0)) > OCEAN_RATE
    assert (1197 ** (1.0 / 6.0)) < OCEAN_RATE

    # Independent enumeration of 50 canonical shifts v in {0,1,2,3}^5 (sorted, max v_j >= 2)
    canon_shifts = [
        v
        for v in itertools.combinations_with_replacement((0, 1, 2, 3), 5)
        if max(v) >= 2
    ]
    assert len(canon_shifts) == 50
    wt_1 = sum(1 for v in canon_shifts if sum(1 for x in v if x != 0) == 1)
    wt_2 = sum(1 for v in canon_shifts if sum(1 for x in v if x != 0) == 2)
    wt_ge_3 = sum(1 for v in canon_shifts if sum(1 for x in v if x != 0) >= 3)
    assert (wt_1, wt_2, wt_ge_3) == (2, 5, 43)

    overlap_rep = {}
    for name in ("I_10", "I_33", "I_108", "I_367"):
        words = c7_sets[name]
        slices = [{w[1:] for w in words if w[0] == t} for t in range(7)]
        step2_inter = sum(len(slices[t] & slices[(t + 2) % 7]) for t in range(7))
        step2_sym = sum(len(slices[t] ^ slices[(t + 2) % 7]) for t in range(7))
        assert step2_inter <= (2.0 * len(words)) / 3.0 + 1e-9
        assert step2_sym >= (2.0 * len(words)) / 3.0 - 1e-9
        # Verify cyclic 7-chain adjacency condition: A_t \cap A_{t+1} == empty and A_t U A_{t+1} IS
        for t in range(7):
            a0 = slices[t]
            a1 = slices[(t + 1) % 7]
            assert len(a0 & a1) == 0
            union_pts = sorted(a0 | a1)
            if len(union_pts) >= 2:
                verify_sparse_cycle_is(union_pts, (7,) * (len(words[0]) - 1))
        overlap_rep[name] = {
            "slice_sizes": [len(s) for s in slices],
            "step2_inter": step2_inter,
            "step2_symdiff": step2_sym,
        }

    assert sum(overlap_rep["I_367"]["slice_sizes"]) == 367
    # Across all 5 axes of I_367, verify every adjacent pair A_t U A_{t+1} has size <= alpha(C7^4)=108 and min pair == 100
    min_pair_367 = 367
    for ax in range(5):
        ax_slices = [sum(1 for w in c7_sets["I_367"] if w[ax] == t) for t in range(7)]
        for t in range(7):
            ps = ax_slices[t] + ax_slices[(t + 1) % 7]
            assert ps <= 108
            min_pair_367 = min(min_pair_367, ps)
    assert min_pair_367 == 100

    # Verify I_33 and I_367 weak-wall (k <= 1) 100% vortex invariant on d=3 (fast, exact)
    for name in ("I_33", "I_108", "I_367"):
        words = c7_sets[name]
        d = len(words[0])
        nz_hol = 0
        weak_hol = 0
        for j in range(d):
            axes = [ax for ax in range(d) if ax != j]
            boxes: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
            for y in words:
                for sh in itertools.product((0, -1), repeat=d - 1):
                    u = tuple((y[axes[k]] + sh[k]) % 7 for k in range(d - 1))
                    boxes.setdefault(u, []).append(y)
            u3_chi: dict[tuple[int, ...], int] = {}
            for u, pts in boxes.items():
                if len(pts) == 3:
                    vals = [p[j] for p in pts]
                    chi = next(c for c in vals if {(c - 2) % 7, c, (c + 2) % 7} == set(vals))
                    u3_chi[u] = chi
            if d >= 3:
                for u in u3_chi:
                    for a in range(d - 1):
                        for b in range(a + 1, d - 1):
                            b1 = list(u); b1[a] = (b1[a] + 1) % 7
                            b2 = list(u); b2[a] = (b2[a] + 1) % 7; b2[b] = (b2[b] + 1) % 7
                            b3 = list(u); b3[b] = (b3[b] + 1) % 7
                            plaq = (u, tuple(b1), tuple(b2), tuple(b3))
                            if all(x in u3_chi for x in plaq):
                                c = [u3_chi[x] for x in plaq]
                                hol = 0
                                for t in range(4):
                                    dt = (c[(t + 1) % 4] - c[t]) % 7
                                    hol += dt if dt <= 3 else dt - 7
                                assert hol in (-7, 0, 7)
                                if hol != 0:
                                    nz_hol += 1
                                    min_k = min(
                                        len(set(boxes[plaq[t]]) & set(boxes[plaq[(t + 1) % 4]]))
                                        for t in range(4)
                                    )
                                    if min_k <= 1:
                                        weak_hol += 1
        assert nz_hol > 0 and weak_hol == nz_hol

    # Also check any d=6 witness found in track3_data if present
    d6_witness_checked = None
    if track3_data is not None:
        def _find_d6(obj: object) -> list[tuple[int, ...]] | None:
            if isinstance(obj, dict):
                if obj.get("moduli") == [7, 7, 7, 7, 7, 7] and isinstance(obj.get("vertices"), list):
                    return [tuple(int(x) for x in v) for v in obj["vertices"]]
                for val in obj.values():
                    hit = _find_d6(val)
                    if hit is not None:
                        return hit
            elif isinstance(obj, list):
                for item in obj:
                    hit = _find_d6(item)
                    if hit is not None:
                        return hit
            return None

        d6_pts = _find_d6(track3_data.get("results", {}))
        if d6_pts is not None:
            verify_sparse_cycle_is(d6_pts, (7, 7, 7, 7, 7, 7))
            slices = [{w[1:] for w in d6_pts if w[0] == t} for t in range(7)]
            inter2 = sum(len(slices[t] & slices[(t + 2) % 7]) for t in range(7))
            assert inter2 <= (2.0 * len(d6_pts)) / 3.0 + 1e-9
            d6_witness_checked = {"size": len(d6_pts), "slice_sizes": [len(s) for s in slices], "step2_inter": inter2}

    return {
        "d6_ocean_target": 1198,
        "canonical_shift_weights": {"total": 50, "wt_1": wt_1, "wt_2": wt_2, "wt_ge_3": wt_ge_3},
        "canonical_overlaps": overlap_rep,
        "d6_witness": d6_witness_checked,
    }


def verify_move112_regressions(parsed_tracks: dict[str, dict | None]) -> dict:
    """Permanent Gate 1 / Gate 2 regression assertions on Move 112 JSON outputs and Track 3 verifier source."""
    t1 = parsed_tracks["track1"]
    t2 = parsed_tracks["track2"]
    t3 = parsed_tracks["track3"]
    assert t1 is not None and t2 is not None and t3 is not None

    # 1. Track 1 regression: exact K49_1 value and claims[2] summary consistency
    k49_1 = float(t1["results"]["goal_a_open_lemma_t2"]["parrilo_sos_bounds"]["s_1.0000"]["K49_1"])
    assert abs(k49_1 - 10.26908621) < 1e-5, f"Unexpected K49_1={k49_1}"
    c2_sum = t1["claims"][2]["summary"]
    assert "10.26908621" in c2_sum and "10.269117" not in c2_sum, (
        f"Track 1 claims[2] summary stale or mismatched: {c2_sum!r}"
    )

    # 2. Track 2 regression: G27_T_spread and factored rank losses
    g27_sp = t2["results"]["c7_sq_and_g27_windows"]["G27_T_spread"]
    f_unif_val = float(g27_sp.get("F_theta_unif", g27_sp.get("F_unif")))
    assert abs(f_unif_val - 9.0) < 1e-6, f"G27_T_spread F_theta_unif != 9.0 ({f_unif_val})"

    c5_losses = t2["results"]["c5_sq_asymmetric_theta"]["C5_sq_factored_rank_losses"]
    assert isinstance(c5_losses, dict) and {"R=7", "R=8", "R=9", "R=10"} <= set(c5_losses.keys())
    c5_min_loss = min(float(v) for v in c5_losses.values())
    assert c5_min_loss > 10.0, f"C5_sq_factored_rank_losses min <= 10: {c5_min_loss}"

    g27_losses = t2["results"]["c7_sq_and_g27_windows"]["G27_factored_rank_losses"]
    assert isinstance(g27_losses, dict) and {"R=7", "R=8", "R=10", "R=12"} <= set(g27_losses.keys())
    g27_min_loss = min(float(v) for v in g27_losses.values())
    assert g27_min_loss > 10.0, f"G27_factored_rank_losses min <= 10: {g27_min_loss}"

    # 3. Track 3 regression: canonical_weight_counts, Q_{v,w} 980-vertex witness, and no tautological guards
    sc = t3["results"]["shift_chains"]
    cwc = sc["canonical_weight_counts"]
    assert (int(cwc["wt_1"]), int(cwc["wt_2"]), int(cwc["wt_ge_3"])) == (2, 5, 43), (
        f"Unexpected canonical_weight_counts: {cwc}"
    )
    qvw_checks = sc["qvw_2d_quotient_checks"]
    assert isinstance(qvw_checks, list) and len(qvw_checks) >= 1
    for entry in qvw_checks:
        assert int(entry["lifted_size"]) == 980
    w980 = sc["witness_d6_qvw_2d_quotient"]
    assert tuple(int(m) for m in w980["moduli"]) == (7, 7, 7, 7, 7, 7)
    pts_980 = [tuple(int(x) for x in v) for v in w980["vertices"]]
    assert len(pts_980) == 980
    verify_sparse_cycle_is(pts_980, (7, 7, 7, 7, 7, 7))

    t3_src = (MOVE112_DIR / "checks" / "check_track3_tunneling_7chain_s4.py").read_text(encoding="utf-8")
    assert re.search(r"\bor\s+True\b", t3_src) is None, "Disallowed tautology `or True` in check_track3"
    assert re.search(r"\bif\s+False\b", t3_src) is None, "Disallowed dead branch `if False` in check_track3"

    return {
        "track1_K49_1": round(k49_1, 8),
        "track2_G27_F_unif": round(f_unif_val, 8),
        "track2_c5_min_loss": round(c5_min_loss, 4),
        "track2_g27_min_loss": round(g27_min_loss, 4),
        "track3_qvw_checks": len(qvw_checks),
        "track3_witness_980": len(pts_980),
        "track3_source_clean": True,
    }


# ---------------------------------------------------------------------------
# JSON Schema, Witness, README, Governance, & Hygiene Validators
# ---------------------------------------------------------------------------


def _reject_nonfinite(const_str: str) -> None:
    raise ValueError(f"Non-finite JSON constant rejected: {const_str}")


def validate_track_json(path: Path, expected_track: str, expected_prefix: str) -> tuple[dict, dict]:
    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw, parse_constant=_reject_nonfinite)
    assert isinstance(data, dict), f"{path.name} must be a JSON object"
    for k in ("status", "track", "baseline_commit", "calibration_controls", "claims", "results"):
        assert k in data, f"{path.name} missing key {k!r}"

    assert data["status"] == "PASS", f"{path.name} status != PASS ({data['status']!r})"
    assert data["track"] == expected_track, f"{path.name} track != {expected_track!r}"
    assert data["baseline_commit"] == BASELINE_COMMIT, f"{path.name} baseline_commit mismatch"
    assert isinstance(data["calibration_controls"], dict) and len(data["calibration_controls"]) > 0
    assert isinstance(data["results"], dict) and len(data["results"]) > 0

    claims = data["claims"]
    assert isinstance(claims, list) and len(claims) > 0, f"{path.name} claims must be non-empty list"
    rigor_counts: dict[str, int] = {}
    id_pat = re.compile(rf"^{re.escape(expected_prefix)}\.\d+$")
    for idx, cl in enumerate(claims):
        assert isinstance(cl, dict), f"{path.name} claim[{idx}] must be object"
        for k in ("id", "rigor", "verified", "summary"):
            assert k in cl, f"{path.name} claim[{idx}] missing {k}"
        assert isinstance(cl["id"], str) and id_pat.match(cl["id"]), (
            f"{path.name} invalid claim ID {cl['id']!r} (expected {expected_prefix}.k)"
        )
        assert isinstance(cl["verified"], bool)
        assert isinstance(cl["summary"], str) and cl["summary"].strip()
        rigor = cl["rigor"]
        assert rigor in CANONICAL_RIGOR_LABELS, f"{path.name} non-canonical rigor {rigor!r}"
        rigor_counts[rigor] = rigor_counts.get(rigor, 0) + 1

    witness_checks = 0

    def _walk(obj: object) -> None:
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
                    verify_sparse_cycle_is(pts, mods)
                    witness_checks += 1
            for val in obj.values():
                _walk(val)
        elif isinstance(obj, list):
            for item in obj:
                _walk(item)

    _walk(data["results"])

    summary = {
        "file": path.name,
        "status": data["status"],
        "claim_count": len(claims),
        "rigor_counts": rigor_counts,
        "witnesses_verified": witness_checks,
    }
    return summary, data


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


def validate_governance_and_hygiene(pre_gate: bool) -> dict:
    readme_path = MOVE112_DIR / "README.md"
    assert readme_path.is_file(), f"Missing {readme_path}"
    readme = readme_path.read_text(encoding="utf-8")

    table_rows = []
    if "## Claims" in readme:
        sec = readme.split("## Claims", 1)[1]
        if "## Reproduction" in sec:
            sec = sec.split("## Reproduction", 1)[0]
        elif "## Closing summary" in sec:
            sec = sec.split("## Closing summary", 1)[0]
        for line in sec.splitlines():
            s = line.strip()
            if not s.startswith("|"):
                continue
            cells = _split_md_row(s)
            if not cells or cells[0] in ("Claim", ":---", "---") or all(set(c) <= set("-: ") for c in cells):
                continue
            assert len(cells) >= 2, f"Malformed Claims row: {line}"
            rigor = cells[1]
            assert rigor in CANONICAL_RIGOR_LABELS, f"Non-canonical rigor in README.md: {rigor!r}"
            table_rows.append({"claim": cells[0], "status": rigor})

    if not pre_gate:
        req_headings = [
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
        for h in req_headings:
            assert h in readme, f"Move 112 README.md missing heading: {h}"
        assert len(table_rows) >= 1, "Full Gate 1 requires populated ## Claims table in README.md"
        ev_sec = readme.split("## Evidence", 1)[1].split("## Claims", 1)[0]
        assert re.search(r"M112\.\d+", ev_sec), "Full Gate 1 requires M112.k entries in ## Evidence"

        for rel in (
            "phase1_moves/TRACK1_OPEN_LEMMA_T2_GA.md",
            "phase1_moves/TRACK2_CLASSU_M2_S3.md",
            "phase1_moves/TRACK3_TUNNELING_7CHAIN_S4.md",
            "checks/README.md",
            "runs/track1_summary.md",
            "runs/track2_summary.md",
            "runs/track3_summary.md",
            "runs/SUMMARY.md",
        ):
            assert (MOVE112_DIR / rel).is_file(), f"Missing Move 112 deliverable: {rel}"

    # WORKING_STATE.md < 6,000 bytes
    ws_path = ROOT / "memory" / "WORKING_STATE.md"
    ws_bytes = len(ws_path.read_bytes())
    assert ws_bytes < 6000, f"WORKING_STATE.md must be < 6000 bytes (got {ws_bytes})"

    # 0 dataless stubs
    dl_proc = subprocess.run(
        ["find", ".", "-flags", "+dataless"],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    dataless = [ln for ln in dl_proc.stdout.splitlines() if ln.strip()]
    assert len(dataless) == 0, f"Found dataless stubs: {dataless}"

    # scratch/ empty except .gitkeep
    scratch_dir = ROOT / "scratch"
    scratch_extra = (
        [p.name for p in scratch_dir.iterdir() if p.name != ".gitkeep"]
        if scratch_dir.is_dir()
        else []
    )
    assert len(scratch_extra) == 0, f"scratch/ must contain only .gitkeep, found: {scratch_extra}"

    # Move 112 tree hygiene
    bad_suffixes = (".o", ".so", ".dylib", ".out", ".exe", ".bin", ".npz", ".npy", ".log", ".stdout", ".stderr", ".err")
    for p in MOVE112_DIR.rglob("*"):
        assert p.name != ".DS_Store", f"Disallowed .DS_Store: {p}"
        assert "__pycache__" not in p.parts, f"Disallowed __pycache__: {p}"
        assert p.suffix not in bad_suffixes, f"Disallowed artifact suffix: {p}"
        assert "transcript" not in p.name.lower(), f"Disallowed raw transcript: {p}"

    # campaigns.json, RESEARCH_BOARD.md, OBSTRUCTION_MATRIX.json consistency
    campaigns = json.loads((ROOT / "research" / "campaigns.json").read_text(encoding="utf-8"))
    by_name = {c["name"]: c for c in campaigns["campaigns"]}
    assert MOVE112_SLUG in by_name, f"Missing {MOVE112_SLUG} in research/campaigns.json"
    assert by_name[MOVE112_SLUG]["status"] == "active", f"{MOVE112_SLUG} must have status='active'"

    matrix = json.loads((ROOT / "docs" / "OBSTRUCTION_MATRIX.json").read_text(encoding="utf-8"), parse_constant=_reject_nonfinite)
    meta = matrix["metadata"]
    buckets = matrix["buckets"]
    assert meta["total_buckets"] == len(buckets), "OBSTRUCTION_MATRIX total_buckets mismatch"
    assert sorted(b["id"] for b in buckets) == list(range(1, len(buckets) + 1)), "OBSTRUCTION_MATRIX IDs not contiguous"
    domains = set(meta["domains"])
    for b in buckets:
        assert REQUIRED_MATRIX_KEYS <= set(b.keys()), f"Bucket {b.get('id')} missing required keys"
        assert b["domain"] in domains, f"Bucket {b.get('id')} invalid domain {b['domain']!r}"
        assert len(b["key_paths"]) > 0
        for rel in b["key_paths"]:
            assert (ROOT / rel).exists(), f"Bucket {b['id']} missing key_path on disk: {rel}"

    board_txt = (ROOT / "docs" / "RESEARCH_BOARD.md").read_text(encoding="utf-8")
    if not pre_gate:
        assert by_name[MOVE111_SLUG]["status"] == "closed", (
            f"{MOVE111_SLUG} must be closed in campaigns.json for full Gate 1"
        )
        m112_entry = by_name[MOVE112_SLUG]
        for req_field in ("summary", "result", "next_action"):
            val = m112_entry.get(req_field)
            assert isinstance(val, str) and val.strip(), f"{MOVE112_SLUG} missing {req_field} in campaigns.json"
        m112_entries = set(m112_entry.get("entry", []))
        for req_ep in (
            "README.md",
            "phase1_moves/TRACK1_OPEN_LEMMA_T2_GA.md",
            "phase1_moves/TRACK2_CLASSU_M2_S3.md",
            "phase1_moves/TRACK3_TUNNELING_7CHAIN_S4.md",
            "runs/SUMMARY.md",
        ):
            assert req_ep in m112_entries, f"{MOVE112_SLUG} entry missing {req_ep} in campaigns.json"
        assert f"[Active campaign](../{MOVE112_REL}/README.md)" in board_txt, (
            "RESEARCH_BOARD.md must point [Active campaign] to Move 112 for full Gate 1"
        )

    return {
        "readme_claim_rows": table_rows,
        "working_state_bytes": ws_bytes,
        "dataless_count": len(dataless),
        "scratch_extra": scratch_extra,
        "matrix_total_buckets": len(buckets),
        "move112_status": by_name[MOVE112_SLUG]["status"],
        "move111_status": by_name[MOVE111_SLUG]["status"],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Move 112 Independent Gate 1 Black-Box Verifier")
    ap.add_argument(
        "--pre-gate",
        action="store_true",
        help="Run A3 gauntlet, Move 112 anchor invariants, governance/hygiene, and any present JSON checks before M1-M4 land",
    )
    args = ap.parse_args()

    c5_sets = build_c5_benchmarks()
    c7_sets = load_c7_benchmarks()

    a3_summary = run_a3_gauntlet(c5_sets, c7_sets)
    t1_anchor = verify_track1_anchor_invariants(c7_sets)
    gov_summary = validate_governance_and_hygiene(pre_gate=args.pre_gate)

    track_specs = [
        ("track1", MOVE112_DIR / "data" / "track1_open_lemma_t2_ga.json", "Track 1", "M112.T1"),
        ("track2", MOVE112_DIR / "data" / "track2_classu_m2_s3.json", "Track 2", "M112.T2"),
        ("track3", MOVE112_DIR / "data" / "track3_tunneling_7chain_s4.json", "Track 3", "M112.T3"),
    ]
    track_reports: dict[str, dict] = {}
    parsed_tracks: dict[str, dict | None] = {}
    json_claims_by_id: dict[str, str] = {}

    for key, tpath, expected_track, prefix in track_specs:
        if tpath.is_file():
            summary, data = validate_track_json(tpath, expected_track, prefix)
            track_reports[key] = summary
            parsed_tracks[key] = data
            for cl in data["claims"]:
                json_claims_by_id[cl["id"]] = cl["rigor"]
        elif not args.pre_gate:
            raise FileNotFoundError(f"Missing required Gate 1 certificate: {tpath}")
        else:
            track_reports[key] = {"present": False}
            parsed_tracks[key] = None

    t2_anchor = verify_track2_anchor_and_witness(parsed_tracks["track2"])
    t3_anchor = verify_track3_anchor_invariants(c7_sets, parsed_tracks["track3"])

    regressions = None
    if not args.pre_gate:
        regressions = verify_move112_regressions(parsed_tracks)
        readme_claims: dict[str, str] = {}
        for row in gov_summary["readme_claim_rows"]:
            m = re.search(r"(M112\.T\d+\.\d+)", row["claim"])
            assert m, f"README.md Claims row missing M112.Tx.y ID: {row['claim']}"
            readme_claims[m.group(1)] = row["status"]
        assert readme_claims == json_claims_by_id, (
            f"README.md Claims table != JSON claims: {readme_claims} vs {json_claims_by_id}"
        )

    gov_summary["readme_claim_rows"] = len(gov_summary["readme_claim_rows"])

    report = {
        "status": "PASS",
        "mode": "pre-gate" if args.pre_gate else "full-gate1",
        "baseline_commit": BASELINE_COMMIT,
        "a3_calibration_gauntlet": a3_summary,
        "track1_anchors": t1_anchor,
        "track2_anchors": t2_anchor,
        "track3_anchors": t3_anchor,
        "regressions": regressions,
        "governance": gov_summary,
        "tracks": track_reports,
    }
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
