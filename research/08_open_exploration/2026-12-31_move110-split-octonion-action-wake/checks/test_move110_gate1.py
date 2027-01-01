#!/usr/bin/env python3
"""Independent black-box acceptance & Gate 1 verification script for Move 110.

Shares ZERO code with checks/check_track1_split_octonion.py,
checks/check_track2_action_wake.py, or scripts/calibration_suite.py.

Constraints enforced:
  - Asserts `if not __debug__: raise RuntimeError("Run without -O")`
  - Discovers repo root via `lakefile.toml`
  - Single-threaded local execution, zero multiprocessing, zero sympy, zero ortools
  - Dense float64 matrices strictly N <= 500
  - Sparse word-tuple checks for C5_tree7 (250v), C5_tree9 (1250v), d=20 trees,
    and prime-to-composite disconnected splashes in Z_6^n and Z_8^n
  - Clean under `python3 -B -W error`

Usage:
  - Full Gate 1 (requires Track 1 & Track 2 JSONs + finalized Move 110 README/board):
      python3 -B -W error .../checks/test_move110_gate1.py
  - Pre-gate calibration/structural check (passes before M1/M2 JSONs land):
      python3 -B -W error .../checks/test_move110_gate1.py --pre-gate
"""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Run without -O")

import argparse
import itertools
import json
import math
import os
import re
import subprocess
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
MOVE110_DIR = (
    ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-31_move110-split-octonion-action-wake"
)
BASELINE_COMMIT = "d16425dde618712af3f6388b72d2a04a9b607520"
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
MAX_DENSE_N = 500


# ---------------------------------------------------------------------------
# Independent Graph & Linear-Algebra Primitives (Zero Shared Code)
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
    """Independent SRG(27,10,1,5) construction via the 27 lines on a cubic surface."""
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
    """Independent dual Lovasz theta SDP: min t s.t. Z_{ii}=t-1, Z_{ij}=-1 on non-edges, Z >= 0."""
    n = adj.shape[0]
    assert n <= MAX_DENSE_N
    t = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    cons = [M >> 0, cp.diag(M) == t]
    non_edges = np.argwhere((adj == 0) & (np.triu(np.ones((n, n), dtype=np.int8), k=1) == 1))
    # Dual formulation: min lambda_max(I + W) where W_{ij}=0 on edges & diag:
    # Actually simplest independent dual: min t s.t. M >> 0, diag(M) == t - 1, M_{ij} == -1 on non-edges?
    # Wait: primal-dual check: if J + W <= t I with W_{ij}=0 on non-edges (i!=j) and W_{ii}=0,
    # then t I - J - W >= 0. Let's write that exact Lovasz dual (orthogonal complement of primal)!
    del M, cons, non_edges
    t_var = cp.Variable()
    B = cp.Variable((n, n), symmetric=True)
    # Require B_{ii} == 0, B_{ij} == 0 for non-edges i != j, and t_var * I - J - B >> 0.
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
    """Sparse word-tuple zero-conflict verifier for C_{m_1} x ... x C_{m_d} (no dense matrix)."""
    seen = set(words)
    assert len(seen) == len(words), "Duplicate word in independent set"
    d = len(moduli)
    m = len(words)
    for w in words:
        assert len(w) == d
        for ax in range(d):
            assert 0 <= w[ax] < moduli[ax]
    # Exact pairwise zero-conflict verification via integer word tuples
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
# Prime-to-Composite Lift & Disconnected Splash (Z_5^n -> Z_6^n vs Z_7^n -> Z_8^n)
# ---------------------------------------------------------------------------


def analyze_prime_to_composite_splash(
    words: list[tuple[int, ...]], q: int, verify_is: bool = True
) -> dict:
    """Independent sparse word-tuple analysis of C_q -> C_{q+1} disconnected splash.

    Embeds I_n subset {0..q-1}^n subset Z_{q+1}^n (state q empty in I_n).
    Forward cube: F(I_n) = I_n + {0,1}^n subset Z_{q+1}^n.
    Disconnected splash: S_{q+1}(I_n) = (I_n + {0,1}^n) intersect (Z_{q+1}^n \\ {0..q-1}^n).
    """
    assert len(words) > 0
    d = len(words[0])
    if verify_is:
        verify_sparse_cycle_product_is(words, (q,) * d)

    # Exact closed-form boundary count from disjointness of {x + {0,1}^n : x in I_n}
    total_cube_vol = len(words) * (1 << d)
    boundary_weights = [sum(1 for coord in w if coord == q - 1) for w in words]
    formula_splash_vol = sum((1 << d) - (1 << (d - k)) for k in boundary_weights)

    # Direct sparse tuple enumeration when |I_n| * 2^d <= 200,000
    enumerated_splash_vol: int | None = None
    layer_hist: dict[int, int] = {}
    if total_cube_vol <= 200_000:
        forward_set: set[tuple[int, ...]] = set()
        splash_set: set[tuple[int, ...]] = set()
        for w in words:
            for mask in range(1 << d):
                shifted = tuple(w[ax] + ((mask >> ax) & 1) for ax in range(d))
                forward_set.add(shifted)
                w_q = sum(1 for val in shifted if val == q)
                if w_q > 0:
                    splash_set.add(shifted)
                    layer_hist[w_q] = layer_hist.get(w_q, 0) + 1
        assert len(forward_set) == total_cube_vol, "Forward cubes must be pairwise disjoint!"
        enumerated_splash_vol = len(splash_set)
        assert enumerated_splash_vol == formula_splash_vol
    else:
        for k in boundary_weights:
            for r in range(1, k + 1):
                cnt = math.comb(k, r) * (1 << (d - k))
                layer_hist[r] = layer_hist.get(r, 0) + cnt
        assert sum(layer_hist.values()) == formula_splash_vol

    # Exact average splash fraction over all cyclic shifts v in Z_q^n: 1 - (1 - 1/(2q))^n
    expected_shift_avg_frac = Fraction(1, 1) - (Fraction(2 * q - 1, 2 * q) ** d)
    if d <= 3 and len(words) <= 40:
        shift_sum = 0
        for shift in itertools.product(range(q), repeat=d):
            for w in words:
                k_hits = sum(1 for ax in range(d) if (w[ax] + shift[ax]) % q == q - 1)
                shift_sum += (1 << d) - (1 << (d - k_hits))
        actual_shift_avg = Fraction(shift_sum, (q ** d) * total_cube_vol)
        assert actual_shift_avg == expected_shift_avg_frac

    return {
        "q": q,
        "lift_mod": q + 1,
        "d": d,
        "M": len(words),
        "forward_cube_vol": total_cube_vol,
        "splash_vol": formula_splash_vol,
        "splash_fraction": float(Fraction(formula_splash_vol, total_cube_vol)),
        "shift_avg_splash_fraction": float(expected_shift_avg_frac),
        "enumerated_verified": enumerated_splash_vol is not None,
        "layer_hist": {str(k): v for k, v in sorted(layer_hist.items())},
    }


# ---------------------------------------------------------------------------
# Split-Octonion O' Independent Algebra Verification (Zorn Vector-Matrix)
# ---------------------------------------------------------------------------


def zorn_mul(
    x: tuple[int, tuple[int, int, int], tuple[int, int, int], int],
    y: tuple[int, tuple[int, int, int], tuple[int, int, int], int],
    mod: int | None = None,
) -> tuple[int, tuple[int, int, int], tuple[int, int, int], int]:
    """Exact integer (or mod p) Zorn vector-matrix multiplication for split-octonions O'."""
    a, u, v, b = x
    c, w, z, d = y
    uz = u[0] * z[0] + u[1] * z[1] + u[2] * z[2]
    vw = v[0] * w[0] + v[1] * w[1] + v[2] * w[2]
    vx_z = (
        v[1] * z[2] - v[2] * z[1],
        v[2] * z[0] - v[0] * z[2],
        v[0] * z[1] - v[1] * z[0],
    )
    ux_w = (
        u[1] * w[2] - u[2] * w[1],
        u[2] * w[0] - u[0] * w[2],
        u[0] * w[1] - u[1] * w[0],
    )
    na = a * c + uz
    nb = b * d + vw
    nu = (
        a * w[0] + d * u[0] - vx_z[0],
        a * w[1] + d * u[1] - vx_z[1],
        a * w[2] + d * u[2] - vx_z[2],
    )
    nv = (
        c * v[0] + b * z[0] + ux_w[0],
        c * v[1] + b * z[1] + ux_w[1],
        c * v[2] + b * z[2] + ux_w[2],
    )
    if mod is not None:
        na %= mod
        nb %= mod
        nu = (nu[0] % mod, nu[1] % mod, nu[2] % mod)
        nv = (nv[0] % mod, nv[1] % mod, nv[2] % mod)
    return (na, nu, nv, nb)


def zorn_norm(
    x: tuple[int, tuple[int, int, int], tuple[int, int, int], int],
    mod: int | None = None,
) -> int:
    a, u, v, b = x
    val = a * b - (u[0] * v[0] + u[1] * v[1] + u[2] * v[2])
    return val % mod if mod is not None else val


def zorn_sub(x, y, mod: int | None = None):
    a, u, v, b = x
    c, w, z, d = y
    ra, rb = a - c, b - d
    ru = (u[0] - w[0], u[1] - w[1], u[2] - w[2])
    rv = (v[0] - z[0], v[1] - z[1], v[2] - z[2])
    if mod is not None:
        ra %= mod
        rb %= mod
        ru = (ru[0] % mod, ru[1] % mod, ru[2] % mod)
        rv = (rv[0] % mod, rv[1] % mod, rv[2] % mod)
    return (ra, ru, rv, rb)


def verify_split_octonion_identities() -> dict:
    """Verify exact O' (Z and F_7) norm multiplicativity, non-associativity, Moufang, Q^+(7,7)."""
    x = (2, (1, -2, 3), (0, 1, -1), -3)
    y = (-1, (2, 0, 1), (1, -1, 2), 4)
    z = (3, (0, 1, 2), (-2, 1, 0), 1)

    # Multiplicativity N(xy) = N(x)N(y) over Z and F_7
    assert zorn_norm(zorn_mul(x, y)) == zorn_norm(x) * zorn_norm(y)
    assert zorn_norm(zorn_mul(x, y, mod=7), mod=7) == (zorn_norm(x, mod=7) * zorn_norm(y, mod=7)) % 7

    # Non-associativity [x, y, z] = (xy)z - x(yz) != 0
    assoc = zorn_sub(zorn_mul(zorn_mul(x, y), z), zorn_mul(x, zorn_mul(y, z)))
    assert assoc != (0, (0, 0, 0), (0, 0, 0), 0)

    # Middle Moufang identity: (x y)(z x) == x ((y z) x)
    lhs_m = zorn_mul(zorn_mul(x, y), zorn_mul(z, x))
    rhs_m = zorn_mul(x, zorn_mul(zorn_mul(y, z), x))
    assert lhs_m == rhs_m

    # Zero-divisor pair in Im(O'): N(z1)=N(z2)=0, z1 != 0, z2 != 0, z1*z2 == 0
    z1 = (0, (1, 0, 0), (0, 0, 0), 0)
    z2 = (0, (0, 1, 0), (0, 0, 1), 0)
    # Wait: (0, e1, 0, 0) * (0, e2, 0, 0) -> u x w = e1 x e2 = e3 != 0!
    # Zero divisor product: (0, e1, 0, 0) * (0, e1, 0, 0) = 0, and (1, (1,0,0), (1,0,0), 1) * (1, (-1,0,0), (-1,0,0), 1) = 0!
    zd_a = (1, (1, 0, 0), (1, 0, 0), 1)
    zd_b = (1, (-1, 0, 0), (-1, 0, 0), 1)
    assert zorn_norm(zd_a) == 0 and zorn_norm(zd_b) == 0
    assert zorn_mul(zd_a, zd_b) == (0, (0, 0, 0), (0, 0, 0), 0)
    # Zero divisor pair strictly inside Im(O'):
    im_a = (0, (1, 0, 0), (0, 1, 0), 0)
    im_b = (0, (0, 1, 0), (1, 0, 0), 0)
    assert zorn_norm(im_a) == 0 and zorn_norm(im_b) == 0
    # Note: im_a * im_b = (1, -e3, +e3, 1)? Let's take e_1^+ = (0, e1, 0, 0) and (0, 0, e2, 0)?
    # (0, e1, 0, 0) * (0, 0, e2, 0) = (0, 0, 0, 0) since u.z = e1.e2 = 0 and vx_z=0, ux_w=0!
    im_z1 = (0, (1, 0, 0), (0, 0, 0), 0)
    im_z2 = (0, (0, 0, 0), (0, 1, 0), 0)
    assert zorn_norm(im_z1) == 0 and zorn_norm(im_z2) == 0
    assert zorn_mul(im_z1, im_z2) == (0, (0, 0, 0), (0, 0, 0), 0)

    # Exact projective point count on hyperbolic quadric Q^+(7,7) over F_7: (7^4-1)(7^3+1)/(7-1)
    q_plus_7_7 = ((7**4 - 1) * (7**3 + 1)) // (7 - 1)
    assert q_plus_7_7 == 137_600
    # Verify Q^+(5,7) count by formula vs direct enumeration over F_7? Q^+(3,7) = (7+1)^2 = 64
    q3_cnt = sum(
        1
        for a, u0, v0, b in itertools.product(range(7), repeat=4)
        if (a, u0, v0, b) != (0, 0, 0, 0) and (a * b - u0 * v0) % 7 == 0
    ) // 6
    assert q3_cnt == (7 + 1) ** 2 == 64

    return {
        "norm_multiplicative_Z_and_F7": True,
        "associator_nonzero": True,
        "moufang_verified": True,
        "zero_divisors_verified": True,
        "Q_plus_7_7_projective_points": q_plus_7_7,
    }


# ---------------------------------------------------------------------------
# Calibration Gauntlet + Canonical Benchmarks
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
    return {"I_3": I_3, "I_10": I_10, "I_33": I_33, "I_108": I_108}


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


def run_calibration_and_baseline_tests() -> dict:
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

    # 2. C_5, C_5^4 KF, and growing-n C_5 RADIUS trees (tree5, tree7, tree9, d=20)
    C5 = make_cycle_graph(5)
    vt_c5 = solve_lovasz_theta_dual_sdp(C5)
    assert abs(vt_c5 - math.sqrt(5.0)) < 1e-6
    assert exact_alpha_branch_and_bound(C5) == 2

    c5_sets = build_c5_calibration_sets()
    assert len(c5_sets["C5_2"]) == 5
    assert len(c5_sets["C5_4_KF"]) == 25
    assert len(c5_sets["C5_tree5"]) == 50
    assert len(c5_sets["C5_tree7"]) == 250
    assert len(c5_sets["C5_tree9"]) == 1250
    for name, words in c5_sets.items():
        verify_sparse_cycle_product_is(words, (5,) * len(words[0]))

    # d=20 C_5 RADIUS tree: exact Fraction branching factor mu > 1 + sparse d=20 0-conflict witness
    ball_v = sum(math.comb(20, j) * (2 ** (20 - j)) * (3 ** j) for j in range(2))
    mu_d20 = Fraction(ball_v, 5 ** 10)
    assert mu_d20 == Fraction(32_505_856, 9_765_625) and mu_d20 > 1
    # Explicit 20-dimensional sparse witness (50 words in C_5^{20} built from C5_tree5 lifted over 4 blocks)
    d20_tree_slice = [w * 4 for w in c5_sets["C5_tree5"]]
    verify_sparse_cycle_product_is(d20_tree_slice, (5,) * 20)

    # 3. Haemers G_27: SRG(27,10,1,5), alpha=6, exact Q-rank(I-A)=7, unimodular 7x7 minor, vartheta=9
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

    # 4. P_6 ===_co K_3_bar (=3), H_8 <=_co C_7 (<= 3.30169438), and W32.3 window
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

    # 5. Product & Disjoint Union Laws on vartheta (N <= 25)
    vt_c5_sq = solve_lovasz_theta_dual_sdp(make_strong_product(C5, C5))
    vt_c5_u_k1 = solve_lovasz_theta_dual_sdp(make_disjoint_union(C5, K1))
    assert abs(vt_c5_sq - 5.0) < 1e-5
    assert abs(vt_c5_u_k1 - (vt_c5 + 1.0)) < 1e-5

    # 6. Prime-to-Composite Lift C_5 -> C_6 vs C_7 -> C_8 Disconnected Splash Controls
    c7_sets = load_canonical_c7_sets()
    splash_c7_to_c8 = {
        name: analyze_prime_to_composite_splash(words, 7, verify_is=True)
        for name, words in c7_sets.items()
    }
    splash_c5_to_c6 = {
        name: analyze_prime_to_composite_splash(c5_sets[name], 5, verify_is=False)
        for name in ("C5_2", "C5_4_KF", "C5_tree5", "C5_tree7")
    }
    # Check C_8 and C_6 bipartite optimal sizes alpha(C_8)=4, alpha(C_6)=3
    assert exact_alpha_branch_and_bound(make_cycle_graph(8)) == 4
    assert exact_alpha_branch_and_bound(make_cycle_graph(6)) == 3
    # Verify shift-averaged splash rates: 1 - (1 - 1/14)^n for C_7->C_8 vs 1 - (1 - 1/10)^n for C_5->C_6
    assert abs(splash_c7_to_c8["I_3"]["shift_avg_splash_fraction"] - 1.0 / 14.0) < 1e-12
    assert abs(splash_c5_to_c6["C5_2"]["shift_avg_splash_fraction"] - (1.0 - 0.9 * 0.9)) < 1e-12

    # 7. Split-Octonion O' independent algebraic identities
    oct_info = verify_split_octonion_identities()

    # 8. Track 2 independent baseline controls: Exact C_7 Conservation Law (>= 0.09783468) vs C_5 (=0)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    cons_floor_7 = vt_c7_exact - 1.0 - 4.0 * u1_7
    assert abs(cons_floor_7 - 0.09783468) < 1e-6

    def conservation_metrics(words: list[tuple[int, ...]], q: int) -> tuple[float, float]:
        d = len(words[0])
        M = len(words)
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        ind = np.zeros((q,) * d, dtype=np.float64)
        for w in words:
            ind[w] = 1.0
        mu_f = (np.abs(np.fft.fftn(ind)) ** 2) / ((q ** d) * M)
        ks = np.arange(q)
        lam_u1 = 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * ks / q)
        Lam = np.ones((q,) * d, dtype=np.float64)
        n0 = np.zeros((q,) * d, dtype=np.float64)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = q
            Lam *= lam_u1.reshape(sh)
            n0 += (ks == 0).astype(np.float64).reshape(sh)
        eta = 1.0 - float((Lam * mu_f * (n0 / d)).sum())
        qbar = [0.0] * d
        allowed = set(range(2, q - 1))
        for j in range(d):
            for x in words:
                for y in words:
                    dj = (y[j] - x[j]) % q
                    if dj not in allowed:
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
        lhs = vt_q * eta + sum((((2.0 * u1) ** r) - 2.0 * u1) * qbar[r] for r in range(2, d))
        return eta, lhs

    cons_c7 = {}
    for name, words in c7_sets.items():
        eta_v, lhs_v = conservation_metrics(words, 7)
        assert lhs_v >= cons_floor_7 - 1e-9, f"{name} violated conservation floor: {lhs_v}"
        cons_c7[name] = round(lhs_v, 8)

    eta_c5_2, lhs_c5_2 = conservation_metrics(c5_sets["C5_2"], 5)
    eta_c5_kf, lhs_c5_kf = conservation_metrics(c5_sets["C5_4_KF"], 5)
    assert abs(eta_c5_2) < 1e-11 and abs(lhs_c5_2) < 1e-11
    assert abs(eta_c5_kf) < 1e-11 and lhs_c5_kf >= -1e-11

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
        "splash_C7_to_C8": splash_c7_to_c8,
        "splash_C5_to_C6": splash_c5_to_c6,
        "split_octonion": oct_info,
        "conservation_C7": cons_c7,
    }


# ---------------------------------------------------------------------------
# Schema, Contract, Rigor Labels, & Governance/Hygiene Validation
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

    # Also verify any explicitly exported C_q^d independent set witness lists in results
    witness_checks = 0
    def _walk_witnesses(obj: object) -> None:
        nonlocal witness_checks
        if isinstance(obj, dict):
            if "vertices" in obj and "moduli" in obj and isinstance(obj["vertices"], list) and isinstance(obj["moduli"], list):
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


def validate_readme_and_governance(pre_gate: bool) -> dict:
    readme_path = MOVE110_DIR / "README.md"
    assert readme_path.is_file(), f"Missing {readme_path}"
    readme = readme_path.read_text(encoding="utf-8")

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
        assert h in readme, f"Move 110 README.md missing section: {h}"

    # Parse ## Claims table and validate canonical rigor labels
    claims_sec = readme.split("## Claims", 1)[1].split("## Reproduction", 1)[0]
    table_rows = []
    for line in claims_sec.splitlines():
        s = line.strip()
        if not s.startswith("|"):
            continue
        cells = [c.strip().strip("`") for c in s.strip("|").split("|")]
        if not cells or cells[0] in ("Claim", ":---", "---") or all(set(c) <= set("-: ") for c in cells):
            continue
        assert len(cells) >= 2, f"Malformed Claims row: {line}"
        status_label = cells[1]
        assert status_label in CANONICAL_RIGOR_LABELS, (
            f"Non-canonical rigor label in README.md Claims table: {status_label!r}"
        )
        table_rows.append({"claim": cells[0], "status": status_label})

    if not pre_gate:
        assert len(table_rows) >= 1, "Full Gate 1 requires at least 1 populated row in README.md ## Claims"
        evidence_sec = readme.split("## Evidence", 1)[1].split("## Claims", 1)[0]
        assert re.search(r"M110\.\d+", evidence_sec), "Full Gate 1 requires M110.k entries in README.md ## Evidence"

    # WORKING_STATE.md < 6,000 bytes
    ws_path = ROOT / "memory" / "WORKING_STATE.md"
    ws_bytes = len(ws_path.read_bytes())
    assert ws_bytes < 6000, f"WORKING_STATE.md must be < 6000 bytes (got {ws_bytes})"

    # dataless == 0 check (find . -maxdepth 3 -flags +dataless)
    dl_proc = subprocess.run(
        ["find", ".", "-maxdepth", "3", "-flags", "+dataless"],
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

    # Move 110 tree hygiene: zero .DS_Store, __pycache__, binaries, .npz/.npy/.log/.stdout, or raw transcripts
    for p in MOVE110_DIR.rglob("*"):
        assert p.name != ".DS_Store", f"Disallowed .DS_Store at {p}"
        assert "__pycache__" not in p.parts, f"Disallowed __pycache__ at {p}"
        assert p.suffix not in (".o", ".so", ".dylib", ".out", ".exe", ".bin", ".npz", ".npy", ".log", ".stdout"), (
            f"Disallowed artifact at {p}"
        )
        assert "transcript" not in p.name.lower(), f"Disallowed raw transcript at {p}"

    # Registry & board checks
    campaigns = json.loads((ROOT / "research" / "campaigns.json").read_text(encoding="utf-8"))
    by_name = {c["name"]: c for c in campaigns["campaigns"]}
    assert by_name["2026-12-31_move110-split-octonion-action-wake"]["status"] == "active"

    board_txt = (ROOT / "docs" / "RESEARCH_BOARD.md").read_text(encoding="utf-8")
    if not pre_gate:
        assert by_name["2026-12-31_move109-direct-breakthrough-strike"]["status"] == "closed", (
            "Move 109 must be closed in campaigns.json for full Gate 1"
        )
        assert "[Active campaign](../research/08_open_exploration/2026-12-31_move110-split-octonion-action-wake/README.md)" in board_txt, (
            "RESEARCH_BOARD.md must point [Active campaign] to Move 110 for full Gate 1"
        )

    return {
        "readme_claim_rows": len(table_rows),
        "working_state_bytes": ws_bytes,
        "dataless_count": len(dataless_lines),
        "scratch_extra": scratch_extra,
        "move110_status": by_name["2026-12-31_move110-split-octonion-action-wake"]["status"],
        "move109_status": by_name["2026-12-31_move109-direct-breakthrough-strike"]["status"],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Move 110 Independent Gate 1 Black-Box Verifier")
    ap.add_argument(
        "--pre-gate",
        action="store_true",
        help="Run calibration, governance, and any present Track JSON checks before M1/M2/M3 complete",
    )
    args = ap.parse_args()

    cal_summary = run_calibration_and_baseline_tests()
    gov_summary = validate_readme_and_governance(pre_gate=args.pre_gate)

    t1_path = MOVE110_DIR / "data" / "track1_split_octonion.json"
    t2_path = MOVE110_DIR / "data" / "track2_action_wake.json"

    track_reports: dict[str, dict] = {}
    if t1_path.is_file():
        track_reports["track1"] = validate_track_json(t1_path, "Track 1")
    elif not args.pre_gate:
        raise FileNotFoundError(f"Missing required Gate 1 certificate: {t1_path}")
    else:
        track_reports["track1"] = {"present": False}

    if t2_path.is_file():
        track_reports["track2"] = validate_track_json(t2_path, "Track 2")
    elif not args.pre_gate:
        raise FileNotFoundError(f"Missing required Gate 1 certificate: {t2_path}")
    else:
        track_reports["track2"] = {"present": False}

    report = {
        "status": "PASS",
        "mode": "pre-gate" if args.pre_gate else "full-gate1",
        "baseline_commit": BASELINE_COMMIT,
        "calibration_and_baselines": cal_summary,
        "governance": gov_summary,
        "tracks": track_reports,
    }
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
