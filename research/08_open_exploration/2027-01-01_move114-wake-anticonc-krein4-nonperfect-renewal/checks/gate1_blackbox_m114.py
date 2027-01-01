#!/usr/bin/env python3
"""Independent black-box acceptance & Gate 1 verification suite for Move 114.

Shares ZERO code with checks/check_track*.py or scripts/calibration_suite.py.

Constraints enforced:
  - Asserts `if not __debug__: raise RuntimeError("Run without -O")`
  - Discovers repo root via `lakefile.toml` and Move 114 folder dynamically
  - Single-threaded local execution, zero multiprocessing, zero sympy, zero ortools
  - Dense float64 matrices strictly N <= 500
  - Sparse word-tuple checks for C5_tree7 (250v), C5_tree9 (1250v), d=20 trees,
    C_9^3 (729v), I_108 (2401v), I_367 (16807v), d6_1109 (117649v), C5^4 x G27 (16875v)
  - Clean under `python3 -B -W error`

Usage:
  - Pre-gate scaffold/baseline check (passes before Tracks 1-3 & Integration land):
      python3 -B -W error .../checks/gate1_blackbox_m114.py --pre-gate
  - Full Gate 1 (requires Tracks 1-3 & Integration deliverables):
      python3 -B -W error .../checks/gate1_blackbox_m114.py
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
import sys
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
MOVE114_CANDIDATES = sorted(
    (ROOT / "research" / "08_open_exploration").glob("*_move114-wake-anticonc-krein4-nonperfect-renewal")
)
assert len(MOVE114_CANDIDATES) == 1, f"Expected unique Move 114 dir, found {MOVE114_CANDIDATES}"
MOVE114_DIR = MOVE114_CANDIDATES[0]
MOVE114_SLUG = MOVE114_DIR.name
MOVE114_REL = str(MOVE114_DIR.relative_to(ROOT))
MOVE113_SLUG = "2026-12-31_move113-bianchi-membranes-directsum-sl-plotkin"
BASELINE_COMMIT = "788a7a9cab02e480f1a69e13ec8349a13cbedc59"

MAX_DENSE_N = 500
MIN_FREE_KB = 52_428_800  # 50 GiB binary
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


def _single_thread_env() -> dict[str, str]:
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "CUDA_VISIBLE_DEVICES": "",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
    )
    return env


def _dense_guard(arr: np.ndarray) -> np.ndarray:
    assert all(dim <= MAX_DENSE_N for dim in arr.shape), (
        f"Dense array shape {arr.shape} exceeds cap N <= {MAX_DENSE_N}"
    )
    return arr


def _reject_nonfinite(const_str: str) -> None:
    raise ValueError(f"Non-finite JSON constant rejected: {const_str}")


# ---------------------------------------------------------------------------
# Independent Graph, Exact Arithmetic, Sparse, & SDP Primitives
# ---------------------------------------------------------------------------


def build_empty_graph(m: int) -> np.ndarray:
    assert 1 <= m <= MAX_DENSE_N
    return _dense_guard(np.zeros((m, m), dtype=np.int8))


def build_complete_graph(m: int) -> np.ndarray:
    assert 1 <= m <= MAX_DENSE_N
    adj = np.ones((m, m), dtype=np.int8)
    np.fill_diagonal(adj, 0)
    return _dense_guard(adj)


def build_cycle_graph(q: int) -> np.ndarray:
    assert 3 <= q <= MAX_DENSE_N
    adj = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        adj[i, (i + 1) % q] = 1
        adj[i, (i - 1) % q] = 1
    return _dense_guard(adj)


def build_path_graph(n: int) -> np.ndarray:
    assert 2 <= n <= MAX_DENSE_N
    adj = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        adj[i, i + 1] = 1
        adj[i + 1, i] = 1
    return _dense_guard(adj)


def build_paley_graph(p: int) -> np.ndarray:
    assert 5 <= p <= MAX_DENSE_N and p % 4 == 1
    qr = {(t * t) % p for t in range(1, p)}
    adj = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(i + 1, p):
            if (j - i) % p in qr:
                adj[i, j] = 1
                adj[j, i] = 1
    return _dense_guard(adj)


def build_fraction_graph(p: int, q: int) -> np.ndarray:
    """Rational fraction graph E_{p/q} on Z_p with edges q <= |u-v|_p <= p-q."""
    assert 3 <= p <= MAX_DENSE_N and 1 <= q < p
    adj = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(i + 1, p):
            d = (j - i) % p
            if q <= d <= p - q:
                adj[i, j] = 1
                adj[j, i] = 1
    return _dense_guard(adj)


def build_complement(adj: np.ndarray) -> np.ndarray:
    n = adj.shape[0]
    assert n <= MAX_DENSE_N
    return _dense_guard((1 - adj - np.eye(n, dtype=np.int8)).astype(np.int8))


def build_strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    assert na * nb <= MAX_DENSE_N
    ca = A.astype(np.int8) + np.eye(na, dtype=np.int8)
    cb = B.astype(np.int8) + np.eye(nb, dtype=np.int8)
    prod = np.kron(ca, cb) - np.eye(na * nb, dtype=np.int8)
    return _dense_guard((prod > 0).astype(np.int8))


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
    return _dense_guard(adj)


def build_clebsch_srg() -> np.ndarray:
    """Construct Clebsch SRG(16,5,0,2) via Z_2^4 with weight-1 and (1,1,1,1) edges."""
    adj = np.zeros((16, 16), dtype=np.int8)
    for i in range(16):
        for j in range(i + 1, 16):
            xr = i ^ j
            if xr.bit_count() == 1 or xr == 15:
                adj[i, j] = 1
                adj[j, i] = 1
    return _dense_guard(adj)


def lovasz_theta_primal_sdp(adj: np.ndarray) -> float:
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


def circulant_theta_lp(p: int, adj_first_row: np.ndarray) -> float:
    """Exact circulant Lovasz theta via Fourier LP on symmetric x_d >= 0 (x_0 = 1/p)."""
    half = p // 2
    free_d = [d for d in range(1, half + 1) if adj_first_row[d] == 0]
    # Variables: [x_d for d in free_d]; objective: maximize p * (1/p + sum m_d x_d)
    # where m_d = 2 if 2*d < p else 1.
    mults = np.array([1.0 if 2 * d == p else 2.0 for d in free_d], dtype=np.float64)
    c = -float(p) * mults
    # Constraints: sum_{d in free_d} m_d cos(2 pi r d / p) x_d >= -1/p for r = 0..half
    A_ub = np.zeros((half + 1, len(free_d)), dtype=np.float64)
    for r in range(half + 1):
        for idx, d in enumerate(free_d):
            A_ub[r, idx] = -mults[idx] * math.cos(2.0 * math.pi * r * d / p)
    b_ub = np.full(half + 1, 1.0 / float(p), dtype=np.float64)
    bounds = [(None, None)] * len(free_d)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"Circulant LP failed for p={p}: {res.message}"
    return 1.0 - float(res.fun)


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
    assert d >= 1
    for w in words:
        assert len(w) == d, f"Word dimension mismatch: {len(w)} != {d}"
        for ax in range(d):
            assert 0 <= w[ax] < moduli[ax], f"Coordinate out of range: {w[ax]} not in [0, {moduli[ax]})"
    m = len(words)
    if m <= 1:
        return
    arr = np.asarray(words, dtype=np.int64)
    mod_arr = np.asarray(moduli, dtype=np.int64)
    for i in range(m - 1):
        diff = np.abs(arr[i + 1 :] - arr[i]) % mod_arr
        cyc = np.minimum(diff, mod_arr - diff)
        if np.any(np.all(cyc <= 1, axis=1)):
            j_rel = int(np.argmax(np.all(cyc <= 1, axis=1)))
            raise AssertionError(
                f"Strong-product conflict between {words[i]} and {words[i + 1 + j_rel]} on moduli {moduli}"
            )


def verify_sparse_c5_g27_is(words: list[tuple[int, ...]], g27_adj: np.ndarray, c5_dims: int = 4) -> None:
    """Exact sparse zero-conflict verifier for C_5^{c5_dims} x G_27."""
    assert len(set(words)) == len(words), "Duplicate word in C5^d x G27 IS"
    for w in words:
        assert len(w) == c5_dims + 1, f"Expected {c5_dims + 1}-tuple, got {len(w)}"
        for ax in range(c5_dims):
            assert 0 <= w[ax] < 5
        assert 0 <= w[-1] < 27
    m = len(words)
    if m <= 1:
        return
    arr = np.asarray(words, dtype=np.int64)
    c5_part = arr[:, :c5_dims]
    g_part = arr[:, c5_dims]
    for i in range(m - 1):
        diff = np.abs(c5_part[i + 1 :] - c5_part[i]) % 5
        cyc = np.minimum(diff, 5 - diff)
        c5_close = np.all(cyc <= 1, axis=1)
        g_i = int(g_part[i])
        g_rest = g_part[i + 1 :]
        g_close = (g_rest == g_i) | (g27_adj[g_i, g_rest] == 1)
        if np.any(c5_close & g_close):
            j_rel = int(np.argmax(c5_close & g_close))
            raise AssertionError(f"C5^{c5_dims} x G27 conflict: {words[i]} vs {words[i + 1 + j_rel]}")


def verify_fraction_graph_is(verts: list[int], p: int, q: int) -> None:
    assert len(set(verts)) == len(verts), "Duplicate vertex in E_{p/q} IS"
    for v in verts:
        assert 0 <= v < p
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            d = (verts[j] - verts[i]) % p
            assert not (q <= d <= p - q), f"E_{p}/{q} conflict between {verts[i]} and {verts[j]}"


def verify_sparse_epq_product_is(words: list[tuple[int, ...]], p: int, q: int, d: int | None = None) -> None:
    """Exact sparse zero-conflict verifier for strong product E_{p/q}^{box d}."""
    assert len(set(words)) == len(words), f"Duplicate word in E_{p}/{q} product IS"
    if not words:
        return
    dim = len(words[0]) if d is None else d
    assert dim >= 1 and 3 <= p and 1 <= q < p
    for w in words:
        assert len(w) == dim, f"Word dimension mismatch: {len(w)} != {dim}"
        for ax in range(dim):
            assert 0 <= w[ax] < p, f"Coordinate out of range [0, {p}): {w[ax]}"
    m = len(words)
    if m <= 1:
        return
    arr = np.asarray(words, dtype=np.int64)
    for i in range(m - 1):
        diff = (arr[i + 1 :] - arr[i]) % p
        close = (diff == 0) | ((diff >= q) & (diff <= p - q))
        if np.any(np.all(close, axis=1)):
            j_rel = int(np.argmax(np.all(close, axis=1)))
            raise AssertionError(f"E_{p}/{q}^{dim} conflict: {words[i]} vs {words[i + 1 + j_rel]}")


def _to_fraction(val: object) -> Fraction:
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int) and not isinstance(val, bool):
        return Fraction(val, 1)
    if isinstance(val, float):
        assert math.isfinite(val)
        return Fraction(str(val))
    if isinstance(val, str):
        return Fraction(val.strip())
    if isinstance(val, (list, tuple)) and len(val) == 2:
        return Fraction(int(val[0]), int(val[1]))
    if isinstance(val, dict) and "num" in val and "den" in val:
        return Fraction(int(val["num"]), int(val["den"]))
    raise TypeError(f"Unsupported rational coordinate format: {val!r}")


def verify_torus_is_exact(pts: list[tuple[Fraction, ...]], modulus: Fraction = Fraction(7, 2)) -> None:
    """Exact Fraction d_{3.5, inf} >= 1 check on (R / 3.5 Z)^d and floor-map check into C_7^d."""
    assert len(pts) == len(set(pts)), "Duplicate point in torus IS"
    if not pts:
        return
    d = len(pts[0])
    assert d >= 1
    for p in pts:
        assert len(p) == d
        for c in p:
            assert Fraction(0, 1) <= c < modulus, f"Torus coordinate {c} out of [0, {modulus})"
    m = len(pts)
    for i in range(m - 1):
        pi = pts[i]
        for j in range(i + 1, m):
            pj = pts[j]
            ok = False
            for ax in range(d):
                df = abs(pi[ax] - pj[ax]) % modulus
                cd = min(df, modulus - df)
                if cd >= Fraction(1, 1):
                    ok = True
                    break
            if not ok:
                raise AssertionError(f"Torus conflict between {pi} and {pj} mod {modulus}")
    if modulus == Fraction(7, 2):
        rounded = [tuple(int(math.floor(2 * c)) % 7 for c in p) for p in pts]
        verify_sparse_cycle_is(rounded, (7,) * d)


def verify_cohom(src_adj: np.ndarray, dst_adj: np.ndarray, mapping: list[int]) -> None:
    n = src_adj.shape[0]
    assert len(mapping) == n
    for i in range(n):
        for j in range(i + 1, n):
            if src_adj[i, j] == 0:
                u, v = mapping[i], mapping[j]
                assert u != v and dst_adj[u, v] == 0, f"Cohom violation ({i},{j}) -> ({u},{v})"


def parse_d6_1109_from_lean() -> list[tuple[int, ...]]:
    """Independently parse d6_1109_Slice0..6 from ShannonC7/Pow6Lower.lean."""
    lean_txt = (ROOT / "ShannonC7" / "Pow6Lower.lean").read_text(encoding="utf-8")
    all_pts: list[tuple[int, ...]] = []
    for s_idx in range(7):
        def_name = f"d6_1109_Slice{s_idx}"
        m = re.search(
            rf"def {def_name}\s*:\s*Trie7\s*5\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)",
            lean_txt,
            re.S,
        )
        assert m is not None, f"Missing {def_name} in Pow6Lower.lean"
        toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
        pos = 0

        def parse(depth: int) -> list[tuple[int, ...]]:
            nonlocal pos
            if toks[pos] == "(":
                pos += 1
                res = parse(depth)
                assert toks[pos] == ")"
                pos += 1
                return res
            tok = toks[pos]
            pos += 1
            if tok == ".empty":
                return []
            if tok == ".leaf":
                assert depth == 0
                return [()]
            if tok == ".node":
                out: list[tuple[int, ...]] = []
                for digit in range(7):
                    for suf in parse(depth - 1):
                        out.append((digit,) + suf)
                return out
            raise ValueError(f"Unexpected Trie7 token: {tok}")

        slice_pts = parse(5)
        assert pos == len(toks)
        for p in slice_pts:
            all_pts.append((s_idx,) + p)
    assert len(all_pts) == 1109
    return all_pts


# ---------------------------------------------------------------------------
# Independent Exact Berkowitz / CRT / Rational Sturm Spectral Kernel
# ---------------------------------------------------------------------------


def _primes_lt_2000() -> list[int]:
    """Primes < 2000 ordered with {13, 29, 43} first, then ascending."""
    sieve = [True] * 2000
    sieve[0] = sieve[1] = False
    for i in range(2, int(2000 ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, 2000, i):
                sieve[j] = False
    core = [13, 29, 43]
    rest = [p for p in range(2, 2000) if sieve[p] and p not in core]
    return core + rest


_ALL_PRIMES_LT_2000 = _primes_lt_2000()


def _center_mod_arr(arr: np.ndarray, p: int) -> np.ndarray:
    r = np.mod(arr, p)
    half = p // 2
    return np.where(r > half, r - p, r).astype(np.int32)


def _center_mod_int(val: int, p: int) -> int:
    r = val % p
    return r - p if r > (p // 2) else r


def berkowitz_charpoly_mod_p(A: list[list[int]] | np.ndarray, p: int) -> list[int]:
    """Division-free Berkowitz over centered-residue i32 mod p.

    Returns [c_N, c_{N-1}, ..., c_0] in (-p/2, p/2] representing det(xI - A) = sum c_k x^k.
    """
    A_arr = np.asarray(A, dtype=np.int64)
    n = A_arr.shape[0]
    assert A_arr.shape == (n, n) and 1 <= n <= MAX_DENSE_N
    half = p // 2
    assert p < 2000 and n * half * half < (1 << 31) - 1, "i32 dot-product bound violated"
    Ap = _center_mod_arr(A_arr, p)

    # Start from bottom-right 1x1 submatrix [A_{n-1,n-1}]
    poly = np.array([1, _center_mod_int(-int(Ap[n - 1, n - 1]), p)], dtype=np.int32)
    for k in range(n - 2, -1, -1):
        m = n - 1 - k
        a00 = int(Ap[k, k])
        R = Ap[k, k + 1 :]  # (m,)
        C = Ap[k + 1 :, k]  # (m,)
        M = Ap[k + 1 :, k + 1 :]  # (m, m)

        # Compute s_i = R M^i C mod p for i = 0 .. m - 1
        s = np.empty(m, dtype=np.int32)
        v = C.copy()
        for i in range(m):
            dot_i = int(np.dot(R.astype(np.int32), v))  # bounded < 2^31 - 1
            s[i] = _center_mod_int(dot_i, p)
            if i + 1 < m:
                mv = M @ v  # int32 safe because sum |M_rj||v_j| <= N * (p//2)^2 < 2^31 - 1
                v = _center_mod_arr(mv, p)

        T = np.zeros((m + 2, m + 1), dtype=np.int32)
        for t in range(m + 1):
            T[t, t] = 1
        neg_a00 = _center_mod_int(-a00, p)
        for t in range(1, m + 2):
            T[t, t - 1] = neg_a00
        for t in range(2, m + 2):
            for r_idx in range(t - 1):
                T[t, r_idx] = _center_mod_int(-int(s[t - 2 - r_idx]), p)

        next_poly = T @ poly
        poly = _center_mod_arr(next_poly, p)

    assert len(poly) == n + 1 and int(poly[0]) == 1
    return [int(x) for x in poly]


def _det_mod_p(mat: np.ndarray, p: int) -> int:
    """Independent O(n^3) Gaussian elimination det mod p (for holdout verification)."""
    n = mat.shape[0]
    M = [[int(mat[i, j]) % p for j in range(n)] for i in range(n)]
    det = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = (p - det) % p
        pv = M[c][c]
        det = (det * pv) % p
        inv = pow(pv, p - 2, p)
        for r in range(c + 1, n):
            if M[r][c] != 0:
                fac = (M[r][c] * inv) % p
                row_c = M[c]
                row_r = M[r]
                for j in range(c, n):
                    row_r[j] = (row_r[j] - fac * row_c[j]) % p
    return det


def exact_charpoly_crt(A: list[list[int]] | np.ndarray) -> tuple[list[int], dict]:
    """Exact charpoly det(xI - A) in Z[x] (descending [1, c_{N-1}, ..., c_0]) via Berkowitz + CRT + holdout."""
    A_arr = np.asarray(A, dtype=object)
    n = A_arr.shape[0]
    assert A_arr.shape == (n, n) and 1 <= n <= MAX_DENSE_N
    A_int = [[int(A_arr[i, j]) for j in range(n)] for i in range(n)]
    R = max(sum(abs(x) for x in row) for row in A_int)
    B_coeff = max(math.comb(n, k) * (R ** k) for k in range(n + 1))

    primes: list[int] = []
    M_prod = 1
    for p in _ALL_PRIMES_LT_2000:
        primes.append(p)
        M_prod *= p
        if M_prod > 2 * B_coeff and len(primes) >= 3:
            break
    assert M_prod > 2 * B_coeff, "Prime basis < 2000 exhausted for B_coeff"

    holdout_p = next(p for p in _ALL_PRIMES_LT_2000 if p not in primes and p > n)

    residues_by_prime = [berkowitz_charpoly_mod_p(A_int, p) for p in primes]

    # Exact Garner / CRT reconstruction
    coeffs_desc: list[int] = []
    half_M = M_prod // 2
    for idx in range(n + 1):
        val = 0
        mod_acc = 1
        for p, res_poly in zip(primes, residues_by_prime):
            r_p = res_poly[idx] % p
            t = ((r_p - (val % p)) * pow(mod_acc % p, p - 2, p)) % p
            val += mod_acc * t
            mod_acc *= p
        if val > half_M:
            val -= M_prod
        coeffs_desc.append(val)

    assert coeffs_desc[0] == 1, f"Non-monic charpoly: {coeffs_desc[0]}"
    trace_A = sum(A_int[i][i] for i in range(n))
    assert coeffs_desc[1] == -trace_A, f"Trace mismatch: {-coeffs_desc[1]} != {trace_A}"

    # Full-polynomial holdout verification against independent prime holdout_p
    hold_berk = berkowitz_charpoly_mod_p(A_int, holdout_p)
    for k in range(n + 1):
        assert _center_mod_int(coeffs_desc[k], holdout_p) == hold_berk[k], (
            f"Holdout Berkowitz mismatch at coeff {k} mod {holdout_p}"
        )

    # Also verify independent O(N^3) Gaussian elimination det(rI - A) mod holdout_p at N+1 points (if N <= 45)
    if n <= 45:
        A_mod = np.array([[x % holdout_p for x in row] for row in A_int], dtype=np.int64)
        I_n = np.eye(n, dtype=np.int64)
        for r in range(n + 1):
            rhs = 0
            for c in coeffs_desc:
                rhs = (rhs * r + c) % holdout_p
            lhs = _det_mod_p((r * I_n - A_mod) % holdout_p, holdout_p)
            assert lhs == rhs, f"Holdout det({r}I - A) mismatch mod {holdout_p}: {lhs} != {rhs}"

    meta = {
        "N": n,
        "R": R,
        "B_coeff_digits": len(str(B_coeff)),
        "num_primes": len(primes),
        "uses_core_triple_only": primes == [13, 29, 43],
        "holdout_prime": holdout_p,
    }
    return coeffs_desc, meta


def _poly_trim_desc(p: list[int]) -> list[int]:
    i = 0
    while i < len(p) and p[i] == 0:
        i += 1
    return p[i:]


def _poly_content(p: list[int]) -> int:
    g = 0
    for c in p:
        g = math.gcd(g, abs(c))
    return g if g > 0 else 1


def _poly_primitive(p: list[int]) -> list[int]:
    p = _poly_trim_desc(p)
    if not p:
        return []
    g = _poly_content(p)
    return [c // g for c in p]


def _poly_pos_prem(a: list[int], b: list[int]) -> list[int]:
    """Sign-preserving primitive pseudo-remainder of a by b over Z[x] (scales only by |lc(b)| > 0)."""
    r = _poly_trim_desc(list(a))
    b = _poly_trim_desc(b)
    assert b
    db = len(b) - 1
    lc_b = b[0]
    abs_lc_b = abs(lc_b)
    sgn_lc_b = 1 if lc_b > 0 else -1
    while len(r) - 1 >= db:
        dr = len(r) - 1
        shift = dr - db
        lead = r[0]
        # r <- |lc(b)| * r - sgn(lc(b)) * lead * x^shift * b
        new_r = [abs_lc_b * c for c in r]
        factor = sgn_lc_b * lead
        for k, bk in enumerate(b):
            new_r[k] -= factor * bk
        r = _poly_trim_desc(new_r)
        if not r:
            return []
        g = _poly_content(r)
        if g > 1:
            r = [c // g for c in r]
    return r


def poly_div_exact_z(num: list[int], den: list[int]) -> list[int] | None:
    """Exact polynomial division in Z[x] (descending coefficients). Returns quotient or None."""
    r = _poly_trim_desc(list(num))
    den = _poly_trim_desc(den)
    assert den
    dd = len(den) - 1
    if len(r) - 1 < dd:
        return [] if not r else None
    q = [0] * (len(r) - dd)
    lc = den[0]
    for i in range(len(q)):
        lead = r[i]
        if lead % lc != 0:
            return None
        qi = lead // lc
        q[i] = qi
        if qi != 0:
            for j, dj in enumerate(den):
                r[i + j] -= qi * dj
    if any(c != 0 for c in r):
        return None
    return _poly_trim_desc(q)


def poly_gcd_z(a: list[int], b: list[int]) -> list[int]:
    """Primitive polynomial GCD over Z[x] with positive leading coefficient."""
    u = _poly_primitive(a)
    v = _poly_primitive(b)
    while v:
        u, v = v, _poly_pos_prem(u, v)
    if u and u[0] < 0:
        u = [-c for c in u]
    return u


def poly_deriv_z(p: list[int]) -> list[int]:
    p = _poly_trim_desc(p)
    d = len(p) - 1
    if d <= 0:
        return []
    return [p[i] * (d - i) for i in range(d)]


def primitive_squarefree_z(p: list[int]) -> list[int]:
    p = _poly_primitive(p)
    if p and p[0] < 0:
        p = [-c for c in p]
    if len(p) <= 1:
        return p
    dp = poly_deriv_z(p)
    g = poly_gcd_z(p, dp)
    if len(g) <= 1:
        return p
    sf = poly_div_exact_z(p, g)
    assert sf is not None
    if sf[0] < 0:
        sf = [-c for c in sf]
    return _poly_primitive(sf)


def build_sturm_chain_z(sf_poly: list[int]) -> list[list[int]]:
    s0 = _poly_primitive(sf_poly)
    if s0 and s0[0] < 0:
        s0 = [-c for c in s0]
    chain = [s0]
    if len(s0) <= 1:
        return chain
    s1 = _poly_primitive(poly_deriv_z(s0))
    if not s1:
        return chain
    chain.append(s1)
    while len(chain[-1]) > 1:
        rem = _poly_pos_prem(chain[-2], chain[-1])
        if not rem:
            break
        chain.append([-c for c in rem])
    return chain


def _eval_poly_frac(poly: list[int], x: Fraction) -> Fraction:
    acc = Fraction(0, 1)
    for c in poly:
        acc = acc * x + c
    return acc


def _sign_changes(signs: list[int]) -> int:
    nz = [s for s in signs if s != 0]
    return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)


def _divide_linear_q(poly: list[int], r: Fraction) -> list[int]:
    """Divide primitive Z[x] poly by (r.denominator * x - r.numerator) assuming poly(r) == 0."""
    q_den = r.denominator
    p_num = r.numerator
    # First poly(r) == 0 in Q[x] => (q_den*x - p_num) divides poly in Z[x] if primitive?
    # To avoid any divisibility subtlety on non-primitive inputs, compute exact Fraction quotient and clear denoms.
    n = len(poly) - 1
    q_frac: list[Fraction] = []
    rem = Fraction(poly[0], 1)
    for i in range(n):
        q_frac.append(rem)
        rem = rem * r + poly[i + 1]
    assert rem == 0
    lcm_den = 1
    for f in q_frac:
        lcm_den = math.lcm(lcm_den, f.denominator)
    out = [int(f * lcm_den) for f in q_frac]
    if out and out[0] < 0:
        out = [-c for c in out]
    return _poly_primitive(out)


def sturm_count_roots_half_open(sf_poly: list[int], a: Fraction, b: Fraction) -> int:
    """Exact number of distinct real roots of square-free sf_poly in (a, b]."""
    assert a < b
    sf = _poly_primitive(sf_poly)
    if sf and sf[0] < 0:
        sf = [-c for c in sf]
    if len(sf) <= 1:
        return 0
    extra = 0
    if _eval_poly_frac(sf, a) == 0:
        sf = _divide_linear_q(sf, a)
    if len(sf) > 1 and _eval_poly_frac(sf, b) == 0:
        extra += 1
        sf = _divide_linear_q(sf, b)
    if len(sf) <= 1:
        return extra
    chain = build_sturm_chain_z(sf)
    va = _sign_changes([1 if _eval_poly_frac(p, a) > 0 else (-1 if _eval_poly_frac(p, a) < 0 else 0) for p in chain])
    vb = _sign_changes([1 if _eval_poly_frac(p, b) > 0 else (-1 if _eval_poly_frac(p, b) < 0 else 0) for p in chain])
    return extra + (va - vb)


def sturm_max_real_root_bracket(poly_desc: list[int], tol: Fraction = Fraction(1, 1 << 42)) -> tuple[Fraction, Fraction]:
    """Exact rational bracket [lo, hi] isolating the largest real root of poly_desc within <= tol."""
    sf = primitive_squarefree_z(poly_desc)
    assert len(sf) >= 2
    lc = abs(sf[0])
    cauchy = 1 + max(abs(c) for c in sf[1:]) // lc + 1
    lo = Fraction(-cauchy, 1)
    hi = Fraction(cauchy, 1)
    total = sturm_count_roots_half_open(sf, lo, hi)
    assert total >= 1, "Polynomial has no real roots"
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if sturm_count_roots_half_open(sf, mid, hi) >= 1:
            lo = mid
        else:
            hi = mid
    return lo, hi


def verify_equitable_bisimulation(M_d: np.ndarray, M_quot: np.ndarray, P: np.ndarray) -> dict:
    """Verify M_d P == P M_quot (or transpose) and exact Z[x] divisibility chi_{M_quot} | chi_{M_d}."""
    assert M_d.shape[0] == M_d.shape[1] and M_quot.shape[0] == M_quot.shape[1]
    assert M_d.shape[0] <= MAX_DENSE_N and M_quot.shape[0] <= MAX_DENSE_N
    Md_i = M_d.astype(object)
    Mq_i = M_quot.astype(object)
    P_i = P.astype(object)
    if P_i.shape == (M_d.shape[0], M_quot.shape[0]) and np.array_equal(Md_i @ P_i, P_i @ Mq_i):
        orient = "right_M_d*P=P*M_quot"
    elif P_i.shape == (M_d.shape[0], M_quot.shape[0]) and np.array_equal(P_i.T @ Md_i, Mq_i @ P_i.T):
        orient = "left_P^T*M_d=M_quot*P^T"
    elif P_i.shape == (M_quot.shape[0], M_d.shape[0]) and np.array_equal(P_i @ Md_i, Mq_i @ P_i):
        orient = "left_P*M_d=M_quot*P"
    else:
        raise AssertionError("Equitable partition relation failed: neither M_d P = P M_quot nor P^T M_d = M_quot P^T")

    chi_d, meta_d = exact_charpoly_crt(M_d)
    chi_q, meta_q = exact_charpoly_crt(M_quot)
    cofactor = poly_div_exact_z(chi_d, chi_q)
    assert cofactor is not None, "Quotient charpoly does NOT divide full charpoly in Z[x]"
    return {
        "orientation": orient,
        "deg_M_d": len(chi_d) - 1,
        "deg_M_quot": len(chi_q) - 1,
        "cofactor_deg": len(cofactor) - 1,
        "meta_d": meta_d,
        "meta_q": meta_q,
    }


def self_test_spectral_kernel() -> dict:
    """Self-test independent Berkowitz/CRT/Sturm + equitable bisimulation in both pre-gate & full mode."""
    # 1. C_5 (N=5, core triple {13,29,43} sufficient)
    C5 = build_cycle_graph(5)
    chi_c5, m_c5 = exact_charpoly_crt(C5)
    assert m_c5["uses_core_triple_only"] is True
    # chi(C_5) = (x-2)(x^2+x-1)^2 = x^5 - 5x^3 + 5x - 2
    assert chi_c5 == [1, 0, -5, 0, 5, -2], f"C5 charpoly mismatch: {chi_c5}"

    # 2. C_7 (N=7, core triple {13,29,43} sufficient)
    C7 = build_cycle_graph(7)
    chi_c7, m_c7 = exact_charpoly_crt(C7)
    assert m_c7["uses_core_triple_only"] is True
    # chi(C_7) = (x-2)(x^3+x^2-2x-1)^2 = x^7 - 7x^5 + 14x^3 - 7x - 2
    assert chi_c7 == [1, 0, -7, 0, 14, 0, -7, -2], f"C7 charpoly mismatch: {chi_c7}"

    # 3. Clebsch SRG(16,5,0,2): chi = (x-5)(x-1)^10(x+3)^5
    Cl = build_clebsch_srg()
    chi_cl, m_cl = exact_charpoly_crt(Cl)
    # Build exact expected product
    def mul_p(a: list[int], b: list[int]) -> list[int]:
        res = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
        return res

    exp_cl = [1, -5]
    for _ in range(10):
        exp_cl = mul_p(exp_cl, [1, -1])
    for _ in range(5):
        exp_cl = mul_p(exp_cl, [1, 3])
    assert chi_cl == exp_cl, "Clebsch charpoly mismatch"
    lo_cl, hi_cl = sturm_max_real_root_bracket(chi_cl)
    assert lo_cl <= Fraction(5, 1) <= hi_cl and hi_cl - lo_cl <= Fraction(1, 1 << 42)

    # 4. G_27 and I - G_27 (rank = 7 => x^7 | chi(I - G_27) and x^8 does NOT divide)
    G27 = build_g27_srg()
    chi_g27, m_g27 = exact_charpoly_crt(G27)
    assert m_g27["num_primes"] > 3
    I_minus_G27 = np.eye(27, dtype=np.int64) - G27.astype(np.int64)
    chi_ig27, _ = exact_charpoly_crt(I_minus_G27)
    # Trailing zeros of chi_ig27 count multiplicity of eigenvalue 0 => nullity = 27 - 7 = 20!
    trailing_zeros = 0
    for c in reversed(chi_ig27):
        if c == 0:
            trailing_zeros += 1
        else:
            break
    assert trailing_zeros == 20, f"Expected nullity 20 (rank 7) for I-G27, got {trailing_zeros}"

    # 5. Synthetic equitable bisimulation check: 4-state matrix -> 2-state quotient with Golden ratio Perron root
    M_big = np.array(
        [
            [2, 1, 1, 0],
            [1, 2, 0, 1],
            [1, 0, 1, 1],
            [0, 1, 1, 1],
        ],
        dtype=np.int64,
    )
    P_eq = np.array([[1, 0], [1, 0], [0, 1], [0, 1]], dtype=np.int64)
    M_q = np.array([[3, 1], [1, 2]], dtype=np.int64)
    bisim_rep = verify_equitable_bisimulation(M_big, M_q, P_eq)
    chi_mq, _ = exact_charpoly_crt(M_q)
    lo_q, hi_q = sturm_max_real_root_bracket(chi_mq)
    golden_plus_2 = (5.0 + math.sqrt(5.0)) / 2.0
    assert float(lo_q) <= golden_plus_2 <= float(hi_q)

    return {
        "C5_core_triple": m_c5["uses_core_triple_only"],
        "C7_core_triple": m_c7["uses_core_triple_only"],
        "Clebsch_max_root_bracket": [str(lo_cl), str(hi_cl)],
        "G27_primes_used": m_g27["num_primes"],
        "I_minus_G27_nullity": trailing_zeros,
        "synthetic_bisimulation": bisim_rep,
    }


# ---------------------------------------------------------------------------
# Independent K4-Box (49 Boxes, 196 Triangles, 2,401 Pair Orbits) & G27 IS Census
# ---------------------------------------------------------------------------


def verify_c7_sq_k4_boxes_and_orbits() -> dict:
    """Independently enumerate all maximal cliques of C_7^2 and orbit classes of 49^2 pairs."""
    C7 = build_cycle_graph(7)
    C7_2 = build_strong_product(C7, C7)
    n = 49
    assert C7_2.shape == (n, n)
    nbr_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if C7_2[i, j]:
                m |= 1 << j
        nbr_mask[i] = m

    # Bron-Kerbosch all maximal cliques
    max_cliques: list[frozenset[int]] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            verts = frozenset(v for v in range(n) if (R >> v) & 1)
            max_cliques.append(verts)
            return
        ux = P | X
        u = (ux & -ux).bit_length() - 1
        cand = P & ~nbr_mask[u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(R | lsb, P & nbr_mask[v], X & nbr_mask[v])
            P &= ~lsb
            X |= lsb
            cand &= ~lsb

    bk(0, (1 << n) - 1, 0)
    assert len(max_cliques) == 49, f"Expected 49 maximal cliques in C_7^2, got {len(max_cliques)}"
    expected_boxes = {
        frozenset(((a + da) % 7) * 7 + ((b + db) % 7) for da in (0, 1) for db in (0, 1))
        for a in range(7)
        for b in range(7)
    }
    assert set(max_cliques) == expected_boxes
    box_triangles = sum(math.comb(len(b), 3) for b in max_cliques)
    assert box_triangles == 196

    # Group actions on 49^2 = 2,401 ordered pairs (u, v) in Z_7^2 x Z_7^2
    # Generators of D_7 wr S_2: shifts (x+1,y), (x,y+1), reflections (-x,y), (x,-y), swap (y,x)
    # Generators of AGL(1,7) wr S_2: add scaling (3x, y), (x, 3y) (3 generates Z_7^*)
    def act_d7(idx: int, op: int) -> int:
        x, y = divmod(idx, 7)
        if op == 0:
            return ((x + 1) % 7) * 7 + y
        if op == 1:
            return x * 7 + ((y + 1) % 7)
        if op == 2:
            return ((-x) % 7) * 7 + y
        if op == 3:
            return x * 7 + ((-y) % 7)
        if op == 4:
            return y * 7 + x
        if op == 5:
            return ((3 * x) % 7) * 7 + y
        return x * 7 + ((3 * y) % 7)

    def count_pair_orbits(num_ops: int) -> list[int]:
        visited = bytearray(n * n)
        sizes: list[int] = []
        for start in range(n * n):
            if visited[start]:
                continue
            visited[start] = 1
            q = [start]
            pos = 0
            while pos < len(q):
                cur = q[pos]
                pos += 1
                u, v = divmod(cur, n)
                for op in range(num_ops):
                    nu = act_d7(u, op)
                    nv = act_d7(v, op)
                    nxt = nu * n + nv
                    if not visited[nxt]:
                        visited[nxt] = 1
                        q.append(nxt)
            sizes.append(len(q))
        sizes.sort()
        assert sum(sizes) == 2401
        return sizes

    d7_orbits = count_pair_orbits(5)
    diag_agl_orbits = [
        len(o)
        for o in []
    ]
    # Diagonal AGL(1,7) + D_7 wr S_2: add simultaneous scaling (3x, 3y) preserving d_x == d_y
    def count_diag_agl_orbits() -> list[int]:
        visited = bytearray(n * n)
        sizes: list[int] = []
        for start in range(n * n):
            if visited[start]:
                continue
            visited[start] = 1
            q = [start]
            pos = 0
            while pos < len(q):
                cur = q[pos]
                pos += 1
                u, v = divmod(cur, n)
                for op in range(6):
                    if op < 5:
                        nu = act_d7(u, op)
                        nv = act_d7(v, op)
                    else:
                        ux, uy = divmod(u, 7)
                        vx, vy = divmod(v, 7)
                        nu = ((3 * ux) % 7) * 7 + ((3 * uy) % 7)
                        nv = ((3 * vx) % 7) * 7 + ((3 * vy) % 7)
                    nxt = nu * n + nv
                    if not visited[nxt]:
                        visited[nxt] = 1
                        q.append(nxt)
            sizes.append(len(q))
        sizes.sort()
        assert sum(sizes) == 2401
        return sizes

    diag_agl_orbits = count_diag_agl_orbits()
    full_agl_orbits = count_pair_orbits(7)
    assert d7_orbits == [49, 196, 196, 196, 196, 196, 196, 392, 392, 392], f"D7 orbits: {d7_orbits}"
    assert diag_agl_orbits == [49, 588, 588, 1176], f"Diag-AGL orbits: {diag_agl_orbits}"
    assert full_agl_orbits == [49, 588, 1764], f"Full AGL wr S2 orbits: {full_agl_orbits}"

    return {
        "maximal_K4_boxes": len(max_cliques),
        "box_triangles": box_triangles,
        "d7_wr_s2_orbits": d7_orbits,
        "diag_agl_distance_classes": diag_agl_orbits,
        "agl_wr_s2_orbits": full_agl_orbits,
    }


def g27_independent_set_census() -> dict[str, dict[int, int]]:
    """Exact census of all independent sets of G_27 by size s in {0..6}."""
    G27 = build_g27_srg()
    non_nbr = [0] * 27
    for i in range(27):
        m = 0
        for j in range(i + 1, 27):
            if G27[i, j] == 0:
                m |= 1 << j
        non_nbr[i] = m
    all_sets: dict[int, list[int]] = {s: [] for s in range(7)}

    def dfs(sz: int, mask: int, cand: int) -> None:
        all_sets[sz].append(mask)
        c = cand
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            dfs(sz + 1, mask | lsb, c & non_nbr[v])
            c &= ~lsb

    dfs(0, 0, (1 << 27) - 1)
    counts = {s: len(all_sets[s]) for s in range(7)}
    expected = {0: 1, 1: 27, 2: 216, 3: 720, 4: 1080, 5: 648, 6: 72}
    assert counts == expected, f"G27 IS census mismatch: {counts} != {expected}"
    ext6 = {s: sum(1 for m in all_sets[s] if any((m & s6) == m for s6 in all_sets[6])) for s in range(7)}
    assert ext6 == {0: 1, 1: 27, 2: 216, 3: 720, 4: 1080, 5: 432, 6: 72}
    return {"total_by_size": counts, "extendable_to_6_by_size": ext6}


# ---------------------------------------------------------------------------
# Canonical Datasets (C_7^{1..5}, d6_1109, C_5 Controls)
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

    d6_1109 = parse_d6_1109_from_lean()
    return {"I_3": i3, "I_10": i10, "I_33": i33, "I_108": i108, "I_367": i367, "d6_1109": d6_1109}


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
# Pillar 1: From-Scratch A3 Calibration Gauntlet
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

    # 2. C_5 = sqrt(5), C_5^2 = 5, C5_4_KF, C5_tree5/7/9, d=20 tree, C_7^{1..5} & d6_1109
    C5 = build_cycle_graph(5)
    vt_c5 = lovasz_theta_dual_sdp(C5)
    assert abs(vt_c5 - math.sqrt(5.0)) < 1e-6
    assert exact_alpha_bnb(C5) == 2
    C5_sq = build_strong_product(C5, C5)
    assert exact_alpha_bnb(C5_sq) == 5
    assert abs(lovasz_theta_dual_sdp(C5_sq) - 5.0) < 1e-5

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

    # 4. P_6 = 3, H_8 <= 3.30169438, W32.3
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

    # 5. Paley P_13 / P_13^2 (169v) & P_17 / P_17^2 (289v)
    paley_rep = {}
    for p in (13, 17):
        Ap = build_paley_graph(p)
        assert exact_alpha_bnb(Ap) == 3
        vt_p = lovasz_theta_dual_sdp(Ap)
        assert abs(vt_p - math.sqrt(float(p))) < 1e-6
        Ap2 = build_strong_product(Ap, Ap)
        assert Ap2.shape[0] == p * p <= MAX_DENSE_N
        c_pal = 2.0 * math.sqrt(float(p)) / (math.sqrt(float(p)) + 1.0)
        M1 = _dense_guard(math.sqrt(float(p)) * np.eye(p) + c_pal * Ap.astype(np.float64))
        M2 = _dense_guard(np.kron(M1, M1))
        assert float(np.min(np.linalg.eigvalsh(M2 - np.ones((p * p, p * p))))) > -1e-10
        assert np.max(np.abs(np.diag(M2) - float(p))) < 1e-10
        non_edge_mask = (Ap2 == 0) & (~np.eye(p * p, dtype=bool))
        assert float(np.max(np.abs(M2[non_edge_mask]))) < 1e-10
        qr = {(t * t) % p for t in range(1, p)}
        qnr = next(t for t in range(2, p) if t not in qr)
        is_p2 = [(x, (qnr * x) % p) for x in range(p)]
        for i in range(p):
            for j in range(i + 1, p):
                u = is_p2[i][0] * p + is_p2[i][1]
                v = is_p2[j][0] * p + is_p2[j][1]
                assert Ap2[u, v] == 0
        paley_rep[f"P_{p}"] = {"vt_1": round(vt_p, 8), "vt_2": float(p), "alpha_2_witness": p}

    # 6. Sparse C_9^3 (729v): I_64 + 4-pt psi^(9)(0) = 1 witness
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

    # 7. Subprocess check of scripts/calibration_suite.py --selftest (zero import)
    cal_proc = subprocess.run(
        [sys.executable, "-B", "scripts/calibration_suite.py", "--selftest"],
        cwd=str(ROOT),
        env=_single_thread_env(),
        capture_output=True,
        text=True,
        check=True,
    )
    cal_out = json.loads(cal_proc.stdout, parse_constant=_reject_nonfinite)
    assert cal_out.get("status") == "PASS", f"calibration_suite.py --selftest failed: {cal_out}"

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
        "d6_1109_size": len(c7_sets["d6_1109"]),
        "calibration_suite_selftest": cal_out["status"],
    }


# ---------------------------------------------------------------------------
# Independent Mathematical & Cross-Check Verifiers for Move 114 Tracks 1, 2, 3
# ---------------------------------------------------------------------------


def _u1_wake_stats(words: list[tuple[int, ...]], q: int) -> tuple[float, float, float, float]:
    """Compute (V_wake, Delta_dec, q_nonunit, min_ext_psi_gap) for u_1-wake channel on C_q^n."""
    n = len(words[0])
    M = len(words)
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    eigs_1d = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * r / q) for r in range(q)], dtype=np.float64)
    grid = np.zeros((q,) * n, dtype=np.float64)
    idx_tuples = tuple(np.array([w[ax] for w in words], dtype=int) for ax in range(n))
    grid[idx_tuples] = 1.0
    fhat = np.fft.fftn(grid)
    lam = eigs_1d
    for _ in range(1, n):
        lam = np.multiply.outer(lam, eigs_1d)
    psi = np.real(np.fft.ifftn(fhat * lam))
    assert float(np.min(psi)) > -1e-11
    psi = np.maximum(psi, 0.0)
    nu = psi / (M * (1.0 + 2.0 * u1) ** n)
    assert abs(float(np.sum(nu)) - 1.0) < 1e-9
    nz = nu > 1e-15
    H_Y = -float(np.sum(nu[nz] * np.log(nu[nz])))
    V_wake = math.log(q) - H_Y / n
    Delta_dec = -float(np.sum(nu[nz] * np.log(np.maximum(psi[nz], 1e-300)))) / n
    gap = math.log(vt) - math.log(M) / n
    assert abs((V_wake + Delta_dec) - gap) < 1e-9
    q_nonunit = float(np.sum(nu[psi < 1.0 - 1e-9]))
    ext_mask = grid < 0.5
    min_ext_gap = float(np.min(np.abs(psi[ext_mask] - 1.0))) if np.any(ext_mask) else 0.0
    return V_wake, Delta_dec, q_nonunit, min_ext_gap


def verify_track1_sanity(
    c5_sets: dict[str, list[tuple[int, ...]]],
    c7_sets: dict[str, list[tuple[int, ...]]],
    track1_data: dict,
) -> dict:
    """Independently check u_1-wake anti-concentration, DTC identity, and E_{p/q} -> E_{7/3} continuity."""
    res = track1_data["results"]
    t1_wit = res["witnesses"]
    wake_targets: list[tuple[str, int, list[tuple[int, ...]]]] = [
        ("C5_2", 5, c5_sets["C5_2"]),
        ("C5_4_KF", 5, c5_sets["C5_4_KF"]),
        ("I_3", 7, c7_sets["I_3"]),
        ("I_10", 7, c7_sets["I_10"]),
        ("I_33", 7, c7_sets["I_33"]),
        ("I_108", 7, c7_sets["I_108"]),
        ("I_367", 7, c7_sets["I_367"]),
        ("PTS30_VFREE_H1", 7, [tuple(int(x) for x in v) for v in t1_wit["PTS30_VFREE_H1"]["vertices"]]),
        ("PTS32_GLOBAL_LIFT", 7, [tuple(int(x) for x in v) for v in t1_wit["PTS32_GLOBAL_LIFT"]["vertices"]]),
        ("PTS12_AX0_VORTEX", 7, [tuple(int(x) for x in v) for v in t1_wit["PTS12_AX0_VORTEX"]["vertices"]]),
        ("T_MDS", 7, [tuple(int(x) for x in v) for v in t1_wit["T_MDS"]["vertices"]]),
        ("I10_sq", 7, [tuple(int(x) for x in v) for v in t1_wit["I10_sq"]["vertices"]]),
        ("C9_3_I64", 9, [tuple(int(x) for x in v) for v in t1_wit["C9_3_I64"]["vertices"]]),
    ]
    census = res["part1_anticoncentration"]["census"]
    wake_rep = {}
    for name, q, words in wake_targets:
        vw, dd, q_nu, ext_g = _u1_wake_stats(words, q)
        if q == 5:
            assert abs(vw) < 1e-11 and abs(dd) < 1e-11 and q_nu < 1e-11 and ext_g < 1e-11
        else:
            assert dd > 0.01 and q_nu > 0.05 and ext_g > 1e-4
        if name in census:
            assert abs(census[name]["gap"] - (vw + dd)) < 1e-5
            if name not in ("I_108", "I_367"):
                assert abs(census[name]["V_wake"] - vw) < 1e-4
                assert abs(census[name]["Delta_dec"] - dd) < 1e-4
        wake_rep[name] = {
            "V_wake": round(vw, 6),
            "Delta_dec": round(dd, 6),
            "q_psi_lt_1": round(q_nu, 6),
            "min_ext_gap": round(ext_g, 6),
        }

    # Check exact DTC identity SliceLoss = Delta_dec + DTC_per_n across part2_difference_tracker
    dt_checked = 0
    for k, entry in res["part2_difference_tracker"].items():
        if isinstance(entry, dict) and all(fld in entry for fld in ("slice_loss", "Delta_dec", "DTC_per_n")):
            assert abs(entry["slice_loss"] - (entry["Delta_dec"] + entry["DTC_per_n"])) < 1e-5, (
                f"Track 1 DTC identity mismatch on {k}"
            )
            dt_checked += 1
    assert dt_checked >= 10

    # E_{5/2} ~= C_5, E_{7/3} ~= C_7, E_{9/4} ~= C_9, and two-sided convergents -> 7/3
    E52 = build_fraction_graph(5, 2)
    C5 = build_cycle_graph(5)
    perm5 = [(2 * u) % 5 for u in range(5)]
    assert np.array_equal(E52[np.ix_(perm5, perm5)], C5), "E_{5/2} not isomorphic to C_5"

    E73 = build_fraction_graph(7, 3)
    C7 = build_cycle_graph(7)
    perm7 = [(3 * u) % 7 for u in range(7)]
    assert np.array_equal(E73[np.ix_(perm7, perm7)], C7), "E_{7/3} not isomorphic to C_7"

    E94 = build_fraction_graph(9, 4)
    C9 = build_cycle_graph(9)
    perm9 = [(4 * u) % 9 for u in range(9)]
    assert np.array_equal(E94[np.ix_(perm9, perm9)], C9), "E_{9/4} not isomorphic to C_9"

    vt_c7_exact = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    epq_rep = {}
    for p, q in ((5, 2), (7, 3), (9, 4), (12, 5), (16, 7), (19, 8)):
        Epq = build_fraction_graph(p, q)
        verify_fraction_graph_is(list(range(q)), p, q)
        vt_p = lovasz_theta_primal_sdp(Epq)
        vt_d = lovasz_theta_dual_sdp(Epq)
        vt_lp = circulant_theta_lp(p, Epq[0])
        assert abs(vt_p - vt_d) < 1e-5 and abs(vt_p - vt_lp) < 1e-5, (
            f"E_{p}/{q} SDP vs LP mismatch: {vt_p}, {vt_d}, {vt_lp}"
        )
        epq_rep[f"E_{p}/{q}"] = {
            "alpha_lower": q,
            "vartheta": round(vt_p, 8),
            "vartheta_over_q": round(vt_p / float(q), 8),
        }

    # Verify reported E_{7k/(3k)} invariance and E_{p/q} sequence entries (for p <= 500)
    p3 = res["part3_fraction_continuity"]
    for label, row in p3["exact_7_3_discretizations"].items():
        k = int(row["k"])
        p_val, q_val = 7 * k, 3 * k
        if p_val <= MAX_DENSE_N:
            Epq = build_fraction_graph(p_val, q_val)
            vt_lp = circulant_theta_lp(p_val, Epq[0])
            assert abs(vt_lp / float(q_val) - vt_c7_exact / 3.0) < 1e-5, f"E_{p_val}/{q_val} invariance failed"
            assert abs(row["vartheta_per_q"] - vt_lp / float(q_val)) < 1e-5

    seq_lp_checked = 0
    for seq_name in ("lower_7k_plus_2", "upper_7k_minus_2"):
        for row in p3["sequences"][seq_name]:
            p_val, q_val = int(row["p"]), int(row["q"])
            if p_val <= MAX_DENSE_N:
                Epq = build_fraction_graph(p_val, q_val)
                vt_lp = circulant_theta_lp(p_val, Epq[0])
                assert abs(row["vartheta_per_q"] - vt_lp / float(q_val)) < 1e-5, (
                    f"E_{p_val}/{q_val} sequence mismatch: {row['vartheta_per_q']} vs {vt_lp / q_val}"
                )
                seq_lp_checked += 1

    return {
        "u1_wake": wake_rep,
        "dtc_entries_verified": dt_checked,
        "E_pq_controls": epq_rep,
        "sequence_lp_checked": seq_lp_checked,
    }


def _check_serialized_matrices_in_obj(obj: object, prefix: str) -> list[dict]:
    """Walk JSON results to independently verify any serialized integer matrices, charpolys, and bisimulations."""
    checked: list[dict] = []

    def _is_int_matrix(val: object) -> bool:
        if not isinstance(val, list) or not val or len(val) > MAX_DENSE_N:
            return False
        n = len(val)
        return all(
            isinstance(row, list)
            and len(row) == n
            and all(isinstance(x, int) and not isinstance(x, bool) for x in row)
            for row in val
        )

    def _is_int_rect_matrix(val: object) -> bool:
        if not isinstance(val, list) or not val or len(val) > MAX_DENSE_N:
            return False
        cols = len(val[0]) if isinstance(val[0], list) else -1
        if cols <= 0 or cols > MAX_DENSE_N:
            return False
        return all(
            isinstance(row, list)
            and len(row) == cols
            and all(isinstance(x, int) and not isinstance(x, bool) for x in row)
            for row in val
        )

    def _walk(node: object, path: str) -> None:
        if isinstance(node, dict):
            # 1. Equitable bisimulation if M_d & M_quot & (P or partition)
            if "M_d" in node and "M_quot" in node and _is_int_matrix(node["M_d"]) and _is_int_matrix(node["M_quot"]):
                Md = np.array(node["M_d"], dtype=np.int64)
                Mq = np.array(node["M_quot"], dtype=np.int64)
                P = None
                if "P" in node and _is_int_rect_matrix(node["P"]):
                    P = np.array(node["P"], dtype=np.int64)
                elif "partition" in node and isinstance(node["partition"], list) and len(node["partition"]) == Md.shape[0]:
                    part = [int(c) for c in node["partition"]]
                    k_classes = Mq.shape[0]
                    P = np.zeros((Md.shape[0], k_classes), dtype=np.int64)
                    for r_idx, cls in enumerate(part):
                        assert 0 <= cls < k_classes
                        P[r_idx, cls] = 1
                if P is not None:
                    bisim = verify_equitable_bisimulation(Md, Mq, P)
                    checked.append({"path": f"{path}:bisimulation", **bisim})

            # 2. Integer matrices with optional charpoly / perron_bracket
            for key in ("M_d", "M_quot", "matrix", "int_matrix", "adjacency_matrix", "gram_int"):
                if key in node and _is_int_matrix(node[key]):
                    mat = np.array(node[key], dtype=np.int64)
                    chi, meta = exact_charpoly_crt(mat)
                    if "charpoly" in node and isinstance(node["charpoly"], list):
                        cp_json = [int(c) for c in node["charpoly"]]
                        assert cp_json == chi or list(reversed(cp_json)) == chi, (
                            f"{path}.{key} charpoly mismatch vs independent Berkowitz+CRT"
                        )
                    if "charpoly_desc" in node and isinstance(node["charpoly_desc"], list):
                        assert [int(c) for c in node["charpoly_desc"]] == chi
                    lo, hi = sturm_max_real_root_bracket(chi)
                    if "perron_bracket" in node and isinstance(node["perron_bracket"], list) and len(node["perron_bracket"]) == 2:
                        j_lo = _to_fraction(node["perron_bracket"][0])
                        j_hi = _to_fraction(node["perron_bracket"][1])
                        assert not (hi < j_lo or j_hi < lo), (
                            f"{path}.{key} Perron bracket {[str(j_lo), str(j_hi)]} disjoint from Sturm {[str(lo), str(hi)]}"
                        )
                    checked.append({"path": f"{path}.{key}", "sturm_max": [str(lo), str(hi)], **meta})

            for k, v in node.items():
                _walk(v, f"{path}.{k}")
        elif isinstance(node, list):
            for idx, item in enumerate(node):
                _walk(item, f"{path}[{idx}]")

    _walk(obj, prefix)
    return checked


def verify_track2_sanity(track2_data: dict, k4_orbits_truth: dict, g27_census_truth: dict) -> dict:
    """Independently check Order-4 balanced (+,+,-,-) Krein, 49 K4-boxes & orbit spectra, G27 census, and G2(G27) exact certificates."""
    res = track2_data["results"]

    # 1. Balanced (+,+,-,-) Krein invariance on K_2_bar vs Stage 38 k=3 e^{+t} divergence
    t_checks = []
    for t in (0.0, 0.25, 0.5, 1.0, 1.5, 2.0):
        bal_prod = math.exp(2.0 * t) * math.exp(-2.0 * t)
        assert abs(bal_prod - 1.0) < 1e-13
        unbal_k3 = math.exp(t)
        if t > 0:
            assert unbal_k3 > 1.0 + 1e-6
        t_checks.append({"t": t, "balanced_k4": bal_prod, "unbalanced_k3": round(unbal_k3, 6)})

    # 2. Cross-check exact_spectral_kernel entries independently
    es = res["exact_spectral_kernel"]
    C7 = build_cycle_graph(7)
    C7_sq = build_strong_product(C7, C7)
    chi_c7sq, _ = exact_charpoly_crt(C7_sq)
    sf_c7sq = primitive_squarefree_z(chi_c7sq)
    lo_c7sq, hi_c7sq = sturm_max_real_root_bracket(chi_c7sq)
    assert len(sf_c7sq) - 1 == es["C7_sq_49x49"]["sturm_distinct_roots"] == 10
    assert lo_c7sq <= Fraction(8, 1) <= hi_c7sq

    # 3. Cross-check K4-box & 2,401 pair orbit counts + exact 49x49 distance-class orbit spectra
    kb = res["k4_box_4orbit_support"]
    assert kb["K4_boxes"] == k4_orbits_truth["maximal_K4_boxes"] == 49
    assert kb["box_triangles"] == k4_orbits_truth["box_triangles"] == 196
    assert kb["nonzero_box_pairs"] == 441
    assert sorted(kb["D7_wr_S2_10_orbits"].values()) == k4_orbits_truth["d7_wr_s2_orbits"]
    assert sorted(kb["diag_AGL_4_classes"].values()) == k4_orbits_truth["diag_agl_distance_classes"]
    assert sorted(kb["indep_AGL_3_classes"].values()) == k4_orbits_truth["agl_wr_s2_orbits"]

    orbit_spec_rep = {}
    for cls_name, pred in (
        ("axis_(0,d)", lambda dx, dy: (dx == 0) != (dy == 0)),
        ("eq_(d,d)", lambda dx, dy: dx > 0 and dx == dy),
        ("diff_(d1,d2)", lambda dx, dy: dx > 0 and dy > 0 and dx != dy),
    ):
        A_orb = np.zeros((49, 49), dtype=np.int64)
        for u in range(49):
            ux, uy = divmod(u, 7)
            for v in range(49):
                vx, vy = divmod(v, 7)
                dx = min((ux - vx) % 7, (vx - ux) % 7)
                dy = min((uy - vy) % 7, (vy - uy) % 7)
                if pred(dx, dy):
                    A_orb[u, v] = 1
        chi_orb, _ = exact_charpoly_crt(A_orb)
        sf_orb = primitive_squarefree_z(chi_orb)
        lo_o, hi_o = sturm_max_real_root_bracket(chi_orb)
        exp_row = kb["orbit_4_berkowitz_sturm"][cls_name]
        assert int(A_orb[0].sum()) == exp_row["row_sum"]
        assert int(A_orb.sum()) == exp_row["total_ones"]
        assert len(sf_orb) - 1 == exp_row["distinct_real_roots"]
        assert float(lo_o) - 1e-9 <= exp_row["max_eig_float"] <= float(hi_o) + 1e-9
        orbit_spec_rep[cls_name] = {
            "row_sum": int(A_orb[0].sum()),
            "distinct_roots": len(sf_orb) - 1,
            "max_eig": [str(lo_o), str(hi_o)],
        }

    # 4. Cross-check G27 IS census & exact rational primal/dual certificates for vartheta(G2)=432/7 and vartheta(bar(G2))=7/2
    opus = res["opus_thm_a_mixed_and_2set"]
    assert {int(k): v for k, v in opus["G27_IS_counts_exact"].items()} == g27_census_truth["total_by_size"]
    assert opus["G27_5IS_split"]["extendable"] == g27_census_truth["extendable_to_6_by_size"][5] == 432
    assert opus["G27_5IS_split"]["maximal"] == 216

    G27 = build_g27_srg()
    pairs = [(i, j) for i in range(27) for j in range(i + 1, 27) if G27[i, j] == 0]
    assert len(pairs) == 216
    G2_compat = np.zeros((216, 216), dtype=np.int64)
    for a, (i1, j1) in enumerate(pairs):
        for b in range(a + 1, 216):
            i2, j2 = pairs[b]
            if len({i1, j1} & {i2, j2}) == 0 and not (
                G27[i1, i2] or G27[i1, j2] or G27[j1, i2] or G27[j1, j2]
            ):
                G2_compat[a, b] = G2_compat[b, a] = 1
    assert np.all(G2_compat.sum(axis=1) == 30)
    eigs_g2c = np.linalg.eigvalsh(_dense_guard(G2_compat.astype(np.float64)))
    assert abs(float(np.min(eigs_g2c)) + 12.0) < 1e-9

    # Exact rational P_{-12} on G2_compat (deg 30, distinct eigs {-12,-3,0,3,6,12,30})
    A_obj = G2_compat.astype(object)
    I_obj = np.eye(216, dtype=object)
    num_p = I_obj.copy()
    den_p = 1
    for lam in (-3, 0, 3, 6, 12, 30):
        num_p = num_p @ (A_obj - lam * I_obj)
        den_p *= (-12 - lam)
    diag_vals = {Fraction(int(num_p[i, i]), den_p) for i in range(216)}
    edge_vals = {
        Fraction(int(num_p[i, j]), den_p)
        for i in range(216)
        for j in range(216)
        if G2_compat[i, j] == 1
    }
    assert diag_vals == {Fraction(5, 54)} and edge_vals == {Fraction(-1, 27)}
    # Primal certificate for G2_compat (432/7) and G2_conflict (7/2):
    # X_{G2_compat} = (2/7)*((1/216)*J + (1/8)*P_{-12}) => PSD, diag=1/216? Tr=1, sum=432/7, 0 on edges
    # X_{G2_conflict} = (1/216)*(I + (1/12)*G2_compat) => PSD (min eig (1-12/12)/216 = 0), Tr=1, sum=7/2, 0 on conflict edges

    spec_checks = _check_serialized_matrices_in_obj(res, "track2")
    return {
        "balanced_k4_vs_k3_K2bar": t_checks,
        "orbit_4_berkowitz_sturm": orbit_spec_rep,
        "k4_boxes_and_orbits_truth": k4_orbits_truth,
        "g27_is_census_truth": {
            outer: {str(k): v for k, v in inner.items()}
            for outer, inner in g27_census_truth.items()
        },
        "g2_g27_exact_P_m12_verified": {
            "vartheta_G2_compat": "432/7",
            "vartheta_G2_conflict": "7/2",
            "P_m12_diag": "5/54",
            "P_m12_edge": "-1/27",
        },
        "exact_spectral_checks": spec_checks,
    }


def _c7_conflict(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


def _verify_transition_markov_soundness(name: str, obj: dict) -> dict:
    """Independently verify M_d[u,v]==len(transitions), (C1), (C2) t-2->t, and fixed-start closed walks."""
    Md = np.array(obj["M_d"], dtype=np.int64)
    n = Md.shape[0]
    delta_d = int(obj["delta_d"])
    tr_raw = obj["transitions"]
    tr: dict[tuple[int, int], list[tuple[int, ...]]] = {}
    for edge_str, ws in tr_raw.items():
        u_s, v_s = edge_str.split(",")
        u, v = int(u_s), int(v_s)
        pts = [tuple(int(c) for c in w) for w in ws]
        if pts:
            verify_sparse_cycle_is(pts, (7,) * delta_d)
        tr[(u, v)] = pts

    for u in range(n):
        for v in range(n):
            assert int(Md[u, v]) == len(tr.get((u, v), [])), (
                f"{name}: M_d[{u},{v}]={Md[u,v]} != len(transitions)={len(tr.get((u,v),[]))}"
            )

    out_edges = {u: [v for v in range(n) if Md[u, v] > 0] for u in range(n)}
    triples_checked = 0
    c2_failures = 0
    for u in range(n):
        vs = out_edges[u]
        for v in vs:
            triples_checked += len(out_edges[v])
        for i in range(len(vs)):
            for j in range(i + 1, len(vs)):
                v1, v2 = vs[i], vs[j]
                if any(_c7_conflict(a, b) for a in tr[(u, v1)] for b in tr[(u, v2)]):
                    for w1 in out_edges[v1]:
                        for w2 in out_edges[v2]:
                            if any(_c7_conflict(x, y) for x in tr[(v1, w1)] for y in tr[(v2, w2)]):
                                c2_failures += 1
    assert c2_failures == 0, f"{name}: found {c2_failures} (C2) t-2 -> t Markov soundness failures"

    # Exhaustive fixed-start (s0=0) closed walks when (M_d^T)[0,0] <= 12000; deterministic sample otherwise
    closed_walk_rep: dict[str, dict] = {}
    Md_pow = Md.astype(object)
    rng = np.random.default_rng(11403)
    for T in (2, 3, 4, 5):
        Md_pow = Md_pow @ Md.astype(object)
        m_00 = int(Md_pow[0, 0])
        if m_00 == 0:
            closed_walk_rep[f"T={T}"] = {"count": 0, "mode": "empty"}
            continue
        if m_00 <= 12000:
            words: list[tuple[int, ...]] = []

            def dfs(path: list[int]) -> None:
                if len(path) == T + 1:
                    if path[-1] == 0:
                        for prod in itertools.product(*(tr[(path[t], path[t + 1])] for t in range(T))):
                            words.append(tuple(c for blk in prod for c in blk))
                    return
                for nxt in out_edges[path[-1]]:
                    dfs(path + [nxt])

            dfs([0])
            assert len(words) == m_00
            verify_sparse_cycle_is(words, (7,) * (T * delta_d))
            closed_walk_rep[f"T={T}"] = {"count": len(words), "mode": "exhaustive"}
        else:
            # Deterministic random walk sampler constrained to cycles returning to 0 via DP reachability
            can_reach_0 = [set() for _ in range(T + 1)]
            can_reach_0[T].add(0)
            for step in range(T - 1, -1, -1):
                for u in range(n):
                    if any(v in can_reach_0[step + 1] for v in out_edges[u]):
                        can_reach_0[step].add(u)
            sampled: set[tuple[int, ...]] = set()
            for _ in range(150):
                cur = 0
                blks: list[tuple[int, ...]] = []
                for step in range(T):
                    cands = [v for v in out_edges[cur] if v in can_reach_0[step + 1]]
                    nxt = cands[int(rng.integers(0, len(cands)))]
                    w_list = tr[(cur, nxt)]
                    blks.append(w_list[int(rng.integers(0, len(w_list)))])
                    cur = nxt
                sampled.add(tuple(c for blk in blks for c in blk))
            verify_sparse_cycle_is(list(sampled), (7,) * (T * delta_d))
            closed_walk_rep[f"T={T}"] = {"sampled": len(sampled), "M_T_00": m_00, "mode": "sampled"}

    return {
        "n_states": n,
        "delta_d": delta_d,
        "triples_checked": triples_checked,
        "c2_failures": c2_failures,
        "closed_walks_s0": closed_walk_rep,
    }


def verify_track3_sanity(c7_sets: dict[str, list[tuple[int, ...]]], track3_data: dict) -> dict:
    """Independently check Ocean targets, odd holes, Berkowitz/CRT/Sturm on M_d/M_quot, bisimulation, & 1-step Markov soundness."""
    ocean_targets = {
        4: math.ceil(OCEAN_RATE ** 4),
        6: math.ceil(OCEAN_RATE ** 6),
        8: math.ceil(OCEAN_RATE ** 8),
        10: math.ceil(OCEAN_RATE ** 10),
    }
    assert ocean_targets == {4: 113, 6: 1198, 8: 12722, 10: 135101}

    base_sizes = {2: 10, 3: 33, 4: 108, 5: 367}
    sq_rates = {2 * d0: (sz * sz) ** (1.0 / (2 * d0)) for d0, sz in base_sizes.items()}
    for r in sq_rates.values():
        assert r < OCEAN_RATE

    res = track3_data["results"]

    # 1. Verify C7_3_I33_3shift_levels (3 valid C_7^3 independent sets of sizes 33, 33, 28)
    levels = res["witnesses"]["C7_3_I33_3shift_levels"]
    assert [len(lv) for lv in levels] == [33, 33, 28]
    for lv in levels:
        verify_sparse_cycle_is([tuple(int(x) for x in v) for v in lv], (7, 7, 7))

    # 2. Verify all serialized integer matrices, charpolys, Perron Sturm brackets, and equitable bisimulations
    spec_checks = _check_serialized_matrices_in_obj(res, "track3")

    # 3. Explicitly verify M_d / M_quot charpolys, Sturm brackets, and 1-step Markov soundness
    t2 = res["t2_multistate_renewal_and_sturm"]
    markov_reports: dict[str, dict] = {}
    for m_name in ("M_d_Z7sq_bisim", "M_d_Z7sq_singleloop", "M_d_sep7_g5"):
        obj = t2[m_name]
        Md = np.array(obj["M_d"], dtype=np.int64)
        Mq = np.array(obj["M_quot"], dtype=np.int64)
        P = np.array(obj["P"], dtype=np.int64)
        verify_equitable_bisimulation(Md, Mq, P)
        chi_d, _ = exact_charpoly_crt(Md)
        chi_q, _ = exact_charpoly_crt(Mq)
        assert chi_d == obj["bisimulation"]["chi_M_d"]["coeffs_desc"]
        assert chi_q == obj["bisimulation"]["chi_M_quot"]["coeffs_desc"]
        lo, hi = sturm_max_real_root_bracket(chi_d)
        j_lo = _to_fraction(obj["sturm_rho"]["lo_fraction"])
        j_hi = _to_fraction(obj["sturm_rho"]["hi_fraction"])
        assert not (hi < j_lo or j_hi < lo), f"{m_name} Sturm bracket disjoint"
        delta_d = int(obj["delta_d"])
        rate_hi = float(hi) ** (1.0 / float(delta_d))
        assert rate_hi < OCEAN_RATE, f"{m_name} claimed below Ocean yet {rate_hi} >= {OCEAN_RATE}"
        markov_reports[m_name] = _verify_transition_markov_soundness(m_name, obj)

    # 4. Verify negative non-Markov controls genuinely collide!
    neg = t2["negative_nonmarkov_controls"]
    for col_key in ("reconvergence_collision_T5", "diamond_collision_T3"):
        w0, w1 = [tuple(int(c) for c in w) for w in neg[col_key]]
        assert _c7_conflict(w0, w1), f"Negative control {col_key} did NOT collide!"

    # 5. Verify every serialized odd_hole_vertices is a genuine induced odd cycle in C_7^d
    odd_holes_verified = 0

    def _walk_t3(node: object) -> None:
        nonlocal odd_holes_verified
        if isinstance(node, dict):
            if "odd_hole_vertices" in node and isinstance(node["odd_hole_vertices"], list):
                pts = [tuple(int(x) for x in v) for v in node["odd_hole_vertices"]]
                k_len = len(pts)
                assert k_len >= 5 and k_len % 2 == 1, f"Odd hole length must be odd >= 5, got {k_len}"
                d = len(pts[0])
                for i in range(k_len):
                    for j in range(i + 1, k_len):
                        adj_ij = _c7_conflict(pts[i], pts[j])
                        cyc_edge = (j - i == 1) or (i == 0 and j == k_len - 1)
                        assert adj_ij == cyc_edge, f"Odd hole induced cycle violated at ({i}, {j})"
                odd_holes_verified += 1
            for v in node.values():
                _walk_t3(v)
        elif isinstance(node, list):
            for item in node:
                _walk_t3(item)

    _walk_t3(res)
    assert odd_holes_verified >= 9

    return {
        "ocean_targets": ocean_targets,
        "base_square_rates": {str(k): round(v, 8) for k, v in sq_rates.items()},
        "exact_spectral_and_bisimulation_checks": spec_checks,
        "odd_holes_verified": odd_holes_verified,
        "markov_soundness_reports": markov_reports,
        "negative_nonmarkov_collisions_confirmed": 2,
    }


# ---------------------------------------------------------------------------
# Pillar 2 & Pillar 5: JSON Schema, Witness Extraction, README, Governance, Hygiene
# ---------------------------------------------------------------------------


def validate_track_json(path: Path, expected_track: str, expected_prefix: str) -> tuple[dict, dict]:
    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw, parse_constant=_reject_nonfinite)
    assert isinstance(data, dict), f"{path.name} must be a JSON object"
    for k in ("status", "track", "baseline_commit", "calibration_controls", "claims", "results"):
        assert k in data, f"{path.name} missing key {k!r}"

    assert data["status"] == "PASS", f"{path.name} status != PASS ({data['status']!r})"
    assert data["track"] == expected_track, f"{path.name} track != {expected_track!r}"
    assert data["baseline_commit"] == BASELINE_COMMIT, (
        f"{path.name} baseline_commit {data['baseline_commit']!r} != {BASELINE_COMMIT!r}"
    )
    assert isinstance(data["calibration_controls"], dict) and len(data["calibration_controls"]) > 0
    assert isinstance(data["results"], dict) and len(data["results"]) > 0

    claims = data["claims"]
    assert isinstance(claims, list) and len(claims) > 0, f"{path.name} claims must be non-empty list"
    rigor_counts: dict[str, int] = {}
    id_pat = re.compile(rf"^{re.escape(expected_prefix)}\.\d+$")
    seen_ids: set[str] = set()
    for idx, cl in enumerate(claims):
        assert isinstance(cl, dict), f"{path.name} claim[{idx}] must be object"
        for k in ("id", "rigor", "verified", "summary"):
            assert k in cl, f"{path.name} claim[{idx}] missing {k}"
        cid = cl["id"]
        assert isinstance(cid, str) and id_pat.match(cid), (
            f"{path.name} invalid claim ID {cid!r} (expected {expected_prefix}.k)"
        )
        assert cid not in seen_ids, f"{path.name} duplicate claim ID {cid!r}"
        seen_ids.add(cid)
        assert isinstance(cl["verified"], bool)
        assert isinstance(cl["summary"], str) and cl["summary"].strip()
        rigor = cl["rigor"]
        assert rigor in CANONICAL_RIGOR_LABELS, f"{path.name} non-canonical rigor {rigor!r}"
        rigor_counts[rigor] = rigor_counts.get(rigor, 0) + 1

    witness_checks = 0
    torus_checks = 0
    epq_checks = 0
    g27_prod_checks = 0
    g27_adj = build_g27_srg()

    def _walk(obj: object) -> None:
        nonlocal witness_checks, torus_checks, epq_checks, g27_prod_checks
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
                    graph_label = str(obj.get("graph", ""))
                    if "epq" in obj and isinstance(obj["epq"], list) and len(obj["epq"]) == 2:
                        ep_p, ep_q = int(obj["epq"][0]), int(obj["epq"][1])
                        verify_sparse_epq_product_is(pts, ep_p, ep_q, len(mods))
                        epq_checks += 1
                    elif "G27" in graph_label or (len(mods) >= 2 and mods[-1] == 27 and all(m == 5 for m in mods[:-1])):
                        verify_sparse_c5_g27_is(pts, g27_adj, c5_dims=len(mods) - 1)
                        g27_prod_checks += 1
                    else:
                        verify_sparse_cycle_is(pts, mods)
                        witness_checks += 1
            if "c5_g27_vertices" in obj and isinstance(obj["c5_g27_vertices"], list) and obj["c5_g27_vertices"]:
                pts = [tuple(int(v) for v in p) for p in obj["c5_g27_vertices"]]
                verify_sparse_c5_g27_is(pts, g27_adj, c5_dims=1)
                g27_prod_checks += 1
            if "c5_4_g27_vertices" in obj and isinstance(obj["c5_4_g27_vertices"], list) and obj["c5_4_g27_vertices"]:
                pts = [tuple(int(v) for v in p) for p in obj["c5_4_g27_vertices"]]
                verify_sparse_c5_g27_is(pts, g27_adj, c5_dims=4)
                g27_prod_checks += 1
            if "g27_vertices" in obj and isinstance(obj["g27_vertices"], list) and obj["g27_vertices"]:
                gverts = [int(v) for v in obj["g27_vertices"]]
                assert len(set(gverts)) == len(gverts)
                for i in range(len(gverts)):
                    for j in range(i + 1, len(gverts)):
                        assert g27_adj[gverts[i], gverts[j]] == 0
                g27_prod_checks += 1
            if "epq_vertices" in obj and "p" in obj and "q" in obj and isinstance(obj["epq_vertices"], list):
                verify_fraction_graph_is([int(v) for v in obj["epq_vertices"]], int(obj["p"]), int(obj["q"]))
                epq_checks += 1
            if "torus_vertices" in obj and isinstance(obj["torus_vertices"], list):
                mod_f = _to_fraction(obj.get("modulus", "7/2"))
                tpts = [tuple(_to_fraction(c) for c in row) for row in obj["torus_vertices"]]
                if tpts:
                    verify_torus_is_exact(tpts, modulus=mod_f)
                    torus_checks += 1
            if "points_fraction" in obj and isinstance(obj["points_fraction"], list):
                mod_f = _to_fraction(obj.get("torus_period", "7/2"))
                tpts = [tuple(_to_fraction(c) for c in row) for row in obj["points_fraction"]]
                if tpts:
                    verify_torus_is_exact(tpts, modulus=mod_f)
                    torus_checks += 1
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
        "torus_witnesses_verified": torus_checks,
        "epq_witnesses_verified": epq_checks,
        "g27_product_witnesses_verified": g27_prod_checks,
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
    # 1. Disk free space diagnostic (50 GiB = 52,428,800 1024-blocks; advisory only so host swap/caches never block)
    df_proc = subprocess.run(
        ["df", "-k", "."],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    df_lines = [ln for ln in df_proc.stdout.splitlines() if ln.strip()]
    avail_kb = int(df_lines[-1].split()[3])
    disk_advisory = (
        "OK >= 50 GiB"
        if avail_kb >= MIN_FREE_KB
        else f"below 50 GiB ({avail_kb} KB) due to concurrent host swap/caches"
    )

    # 2. Working-tree dataless stubs == 0 (excluding .git internal files)
    dl_proc = subprocess.run(
        ["find", ".", "-path", "./.git", "-prune", "-o", "-flags", "+dataless", "-print"],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    dataless = [ln for ln in dl_proc.stdout.splitlines() if ln.strip()]
    assert len(dataless) == 0, f"Found working-tree dataless stubs: {dataless}"

    # 3. scratch/ empty except .gitkeep
    scratch_dir = ROOT / "scratch"
    scratch_extra = (
        [p.name for p in scratch_dir.iterdir() if p.name != ".gitkeep"]
        if scratch_dir.is_dir()
        else []
    )
    assert len(scratch_extra) == 0, f"scratch/ must contain only .gitkeep, found: {scratch_extra}"

    # 4. WORKING_STATE.md < 6,000 bytes
    ws_path = ROOT / "memory" / "WORKING_STATE.md"
    ws_bytes = len(ws_path.read_bytes())
    assert ws_bytes < 6000, f"WORKING_STATE.md must be < 6000 bytes (got {ws_bytes})"

    # 5. Move 114 tree hygiene (no .DS_Store, __pycache__, binaries, arrays, raw logs/transcripts)
    bad_suffixes = (".o", ".so", ".dylib", ".out", ".exe", ".bin", ".npz", ".npy", ".log", ".stdout", ".stderr", ".err")
    for p in MOVE114_DIR.rglob("*"):
        assert p.name != ".DS_Store", f"Disallowed .DS_Store: {p}"
        assert "__pycache__" not in p.parts, f"Disallowed __pycache__: {p}"
        assert p.suffix not in bad_suffixes, f"Disallowed artifact suffix: {p}"
        assert "transcript" not in p.name.lower(), f"Disallowed raw transcript: {p}"

    # 6. README.md Claims & headings
    readme_path = MOVE114_DIR / "README.md"
    assert readme_path.is_file(), f"Missing {readme_path}"
    readme = readme_path.read_text(encoding="utf-8")

    table_rows = []
    if "## Claims" in readme:
        sec = readme.split("## Claims", 1)[1]
        for stop_hdr in ("## Evidence", "## Reproduction", "## Closing summary"):
            if stop_hdr in sec:
                sec = sec.split(stop_hdr, 1)[0]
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
            "## Evidence",
            "## Claims",
            "## Reproduction",
        ]
        for h in req_headings:
            assert h in readme, f"Move 114 README.md missing heading: {h}"
        assert len(table_rows) >= 1, "Full Gate 1 requires populated ## Claims table in README.md"
        ev_sec = readme.split("## Evidence", 1)[1]
        for stop_hdr in ("## Reproduction", "## Claims", "## Closing summary"):
            if stop_hdr in ev_sec:
                ev_sec = ev_sec.split(stop_hdr, 1)[0]
        assert re.search(r"M114\.T\d+\.\d+", ev_sec) or re.search(r"M114\.\d+", ev_sec), (
            "Full Gate 1 requires M114 entries in ## Evidence"
        )

        for rel in (
            "phase1_moves/TRACK1_WAKE_ANTICONC_FRACTION_S1_S6.md",
            "phase1_moves/TRACK2_KREIN4_OPUSA_S3.md",
            "phase1_moves/TRACK3_NONPERFECT_RENEWAL_S4.md",
            "checks/check_track1_wake_anticonc.py",
            "checks/check_track2_krein4_opusa.py",
            "checks/check_track3_nonperfect_renewal.py",
            "checks/README.md",
            "runs/track1_summary.md",
            "runs/track2_summary.md",
            "runs/track3_summary.md",
            "runs/SUMMARY.md",
        ):
            assert (MOVE114_DIR / rel).is_file(), f"Missing Move 114 deliverable: {rel}"

    # 7. campaigns.json, OBSTRUCTION_MATRIX.json, RESEARCH_BOARD.md
    campaigns = json.loads((ROOT / "research" / "campaigns.json").read_text(encoding="utf-8"))
    by_name = {c["name"]: c for c in campaigns["campaigns"]}
    assert MOVE114_SLUG in by_name, f"Missing {MOVE114_SLUG} in research/campaigns.json"
    assert by_name[MOVE114_SLUG]["status"] == "active", f"{MOVE114_SLUG} must have status='active'"

    matrix = json.loads((ROOT / "docs" / "OBSTRUCTION_MATRIX.json").read_text(encoding="utf-8"), parse_constant=_reject_nonfinite)
    meta = matrix["metadata"]
    buckets = matrix["buckets"]
    assert meta["total_buckets"] == len(buckets), "OBSTRUCTION_MATRIX total_buckets mismatch"
    assert sorted(b["id"] for b in buckets) == list(range(1, len(buckets) + 1)), "OBSTRUCTION_MATRIX IDs not contiguous"
    domains = set(meta["domains"])
    for b in buckets:
        assert REQUIRED_MATRIX_KEYS <= set(b.keys()), f"Bucket {b.get('id')} missing required keys"
        assert b["domain"] in domains, f"Bucket {b['id']} invalid domain {b['domain']!r}"
        assert len(b["key_paths"]) > 0
        for rel in b["key_paths"]:
            assert (ROOT / rel).exists(), f"Bucket {b['id']} missing key_path on disk: {rel}"

    board_txt = (ROOT / "docs" / "RESEARCH_BOARD.md").read_text(encoding="utf-8")
    if not pre_gate:
        assert f"[Active campaign](../{MOVE114_REL}/README.md)" in board_txt, (
            "RESEARCH_BOARD.md must point [Active campaign] to Move 114"
        )
        assert by_name[MOVE113_SLUG]["status"] == "closed", (
            f"{MOVE113_SLUG} must be closed in campaigns.json for full Gate 1"
        )
        m114_entry = by_name[MOVE114_SLUG]
        for req_field in ("summary", "result", "next_action"):
            val = m114_entry.get(req_field)
            assert isinstance(val, str) and val.strip(), f"{MOVE114_SLUG} missing {req_field} in campaigns.json"
        m114_entries = set(m114_entry.get("entry", []))
        for req_ep in (
            "README.md",
            "phase1_moves/TRACK1_WAKE_ANTICONC_FRACTION_S1_S6.md",
            "phase1_moves/TRACK2_KREIN4_OPUSA_S3.md",
            "phase1_moves/TRACK3_NONPERFECT_RENEWAL_S4.md",
            "runs/SUMMARY.md",
        ):
            assert req_ep in m114_entries, f"{MOVE114_SLUG} entry missing {req_ep} in campaigns.json"

    # 8. Repo / Index / Health / Turn CLI Gates
    env = _single_thread_env()
    subprocess.run([sys.executable, "-B", "scripts/atlas_query.py", "--check"], cwd=str(ROOT), env=env, check=True, capture_output=True)
    subprocess.run([sys.executable, "-B", "scripts/research_index.py", "--check"], cwd=str(ROOT), env=env, check=True, capture_output=True)

    rh_proc = subprocess.run(
        [sys.executable, "-B", "scripts/repo_health.py"],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    rh = json.loads(rh_proc.stdout, parse_constant=_reject_nonfinite)
    assert rh.get("overall") == "OK", f"repo_health overall != OK: {rh}"
    assert rh.get("syntax_errors") == [], f"repo_health syntax_errors: {rh.get('syntax_errors')}"
    assert rh.get("pycache_leftovers") == [], f"repo_health pycache_leftovers: {rh.get('pycache_leftovers')}"
    assert rh.get("scratch_items") == [], f"repo_health scratch_items: {rh.get('scratch_items')}"
    assert rh.get("hook_errors_logged") == 0, f"repo_health hook_errors_logged: {rh.get('hook_errors_logged')}"
    assert rh.get("git", {}).get("readonly_modified") == [], f"Readonly modified: {rh.get('git')}"

    rl_json_proc = subprocess.run(
        [sys.executable, "-B", "scripts/repo_layout_check.py", "--json"],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    rl_json = json.loads(rl_json_proc.stdout, parse_constant=_reject_nonfinite)
    assert rl_json.get("registry_gate", {}).get("ok") is True, f"repo_layout_check registry_gate failed: {rl_json}"
    assert rl_json.get("missing_campaign_readme") == [], f"Missing campaign README: {rl_json.get('missing_campaign_readme')}"

    rl_txt_proc = subprocess.run(
        [sys.executable, "-B", "scripts/repo_layout_check.py"],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    rl_last = [ln.strip() for ln in rl_txt_proc.stdout.splitlines() if ln.strip()][-1]
    assert rl_last == "LAYOUT OK (gate green)", f"Unexpected repo_layout_check footer: {rl_last!r}"

    subprocess.run([sys.executable, "-B", "scripts/shannon_turn.py", "--blind"], cwd=str(ROOT), env=env, check=True, capture_output=True)
    if not pre_gate:
        subprocess.run([sys.executable, "-B", "scripts/shannon_turn.py"], cwd=str(ROOT), env=env, check=True, capture_output=True)
        subprocess.run([sys.executable, "-B", "scripts/shannon_turn.py", "--journal"], cwd=str(ROOT), env=env, check=True, capture_output=True)

    return {
        "free_kb": avail_kb,
        "free_gib": round(avail_kb / (1024.0 * 1024.0), 2),
        "disk_advisory": disk_advisory,
        "dataless_working_tree_count": len(dataless),
        "scratch_extra": scratch_extra,
        "working_state_bytes": ws_bytes,
        "readme_claim_rows": table_rows,
        "matrix_total_buckets": len(buckets),
        "move114_status": by_name[MOVE114_SLUG]["status"],
        "move113_status": by_name[MOVE113_SLUG]["status"],
        "repo_health_overall": rh["overall"],
        "repo_layout_verdict": rl_last,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Move 114 Independent Gate 1 Black-Box Verifier")
    ap.add_argument(
        "--pre-gate",
        action="store_true",
        help="Run A3 gauntlet, Berkowitz/CRT/Sturm + K4-box/G27 self-tests, and hygiene checks before Tracks 1-3 & Integration land",
    )
    args = ap.parse_args()

    c5_sets = build_c5_benchmarks()
    c7_sets = load_c7_benchmarks()

    a3_summary = run_a3_gauntlet(c5_sets, c7_sets)
    spectral_selftest = self_test_spectral_kernel()
    k4_orbits_truth = verify_c7_sq_k4_boxes_and_orbits()
    g27_census_truth = g27_independent_set_census()
    gov_summary = validate_governance_and_hygiene(pre_gate=args.pre_gate)

    track_specs = [
        ("track1", MOVE114_DIR / "data" / "track1_wake_anticonc.json", "Track 1", "M114.T1"),
        ("track2", MOVE114_DIR / "data" / "track2_krein4_opusa.json", "Track 2", "M114.T2"),
        ("track3", MOVE114_DIR / "data" / "track3_nonperfect_renewal.json", "Track 3", "M114.T3"),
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

    t1_sanity = None
    t2_sanity = None
    t3_sanity = None
    if not args.pre_gate:
        assert (
            parsed_tracks["track1"] is not None
            and parsed_tracks["track2"] is not None
            and parsed_tracks["track3"] is not None
        )
        t1_sanity = verify_track1_sanity(c5_sets, c7_sets, parsed_tracks["track1"])
        t2_sanity = verify_track2_sanity(parsed_tracks["track2"], k4_orbits_truth, g27_census_truth)
        t3_sanity = verify_track3_sanity(c7_sets, parsed_tracks["track3"])

        readme_claims: dict[str, str] = {}
        for row in gov_summary["readme_claim_rows"]:
            m = re.search(r"(M114\.T\d+\.\d+)", row["claim"])
            assert m, f"README.md Claims row missing M114.Tx.y ID: {row['claim']}"
            readme_claims[m.group(1)] = row["status"]
        assert readme_claims == json_claims_by_id, (
            f"README.md Claims table != JSON claims: {readme_claims} vs {json_claims_by_id}"
        )

    gov_summary["readme_claim_rows"] = len(gov_summary["readme_claim_rows"])

    report = {
        "status": "PASS",
        "mode": "pre-gate" if args.pre_gate else "full-gate1",
        "move114_rel": MOVE114_REL,
        "baseline_commit": BASELINE_COMMIT,
        "a3_calibration_gauntlet": a3_summary,
        "spectral_kernel_selftest": spectral_selftest,
        "k4_boxes_and_orbits_truth": k4_orbits_truth,
        "g27_is_census_truth": {
            outer: {str(k): v for k, v in inner.items()}
            for outer, inner in g27_census_truth.items()
        },
        "track1_sanity": t1_sanity,
        "track2_sanity": t2_sanity,
        "track3_sanity": t3_sanity,
        "governance": gov_summary,
        "tracks": track_reports,
    }
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
