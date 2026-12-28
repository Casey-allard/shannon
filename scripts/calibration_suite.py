#!/usr/bin/env python3
"""Canonical Shannon C7 Calibration Compass library & self-test CLI.

Provides exact, self-verifying graph constructors and benchmark diagnostics so any
candidate upper-bound, asymptotic-spectrum functional, or structural hypothesis
can be calibrated immediately without duplicating graph boilerplate:
  1. W32.3 Complement-Sacrifice Window (C_7 vs complement(C_7) vs C_5)
  2. C_5 control (exact Theta(C_5) = sqrt(5), including nonlinear keyed-flat C_5^4)
  3. Positive control: Haemers G_27 = SRG(27, 10, 1, 5) (Theta <= 7 < 9 = vartheta)
  4. Exact zero-conflict verifier + exact Lovasz vartheta dual solver check
"""
from __future__ import annotations

import argparse
import json
import math
import numpy as np

# Exact certified ground-truth constants (through Stage 41, commit 3fae8c6)
THETA_LOWER_LEAN = 3.258840066218353
THETA_LOWER_C23 = 3.2588407547461085
# Move 100, Champagne sixty-round partial code, audited outside Lean.
THETA_LOWER_CHAMPAGNE = 3.2588576710968
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_C5 = math.sqrt(5.0)
W32_C7C_MIN = VARTHETA_C7_COMP  # 2.109916264174742...
W32_C7C_MAX = THETA_C5          # 2.23606797749979...
HAEMERS_G27_UB = 7.0
VARTHETA_G27 = 9.0


def build_cycle(q: int) -> np.ndarray:
    """Adjacency matrix of C_q (0-1 symmetric, zero diagonal)."""
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    """Graph complement adjacency matrix (zero diagonal)."""
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=np.int8)
    return C.astype(np.int8)


def build_g27() -> tuple[list[tuple], np.ndarray]:
    """Exact Haemers G_27 = complement of Schlafli = SRG(27, 10, 1, 5) from the 27 lines."""
    verts: list[tuple] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1

    # Self-verify SRG(27, 10, 1, 5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    non_adj = (A == 0) & (~np.eye(27, dtype=bool))
    assert np.all(A2[non_adj] == 5)
    return verts, A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Adjacency matrix of the strong graph product G ⊠ H."""
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def strong_power(A: np.ndarray, n: int) -> np.ndarray:
    """Adjacency matrix of G^{⊠ n} for n >= 1."""
    assert n >= 1
    out = A.copy()
    for _ in range(n - 1):
        out = strong_product(out, A)
    return out


def verify_independent_set(A: np.ndarray, vertices: list[int]) -> tuple[bool, int]:
    """Verify exact zero-conflict independence of a vertex subset. Returns (ok, conflicts)."""
    idx = np.asarray(vertices, dtype=int)
    if len(set(vertices)) != len(vertices):
        return False, -1
    sub = A[np.ix_(idx, idx)]
    conflicts = int(np.triu(sub, k=1).sum())
    return conflicts == 0, conflicts


def c5_nonlinear_keyed_flat_4d() -> list[tuple[int, int, int, int]]:
    """Exact 25-vertex optimal nonlinear independent set in C_5^{⊠ 4} (achieves sqrt(5)^4 = 25).

    Uses the standard optimal C_5^2 code C0 = {(t, 2t mod 5)} on block 1, keyed by
    a nonlinear quadratic shift on block 2 (t -> t^2 mod 5), breaking linear structure
    while preserving exact zero-conflict independence in C_5^4.
    """
    pts: list[tuple[int, int, int, int]] = []
    for u in range(5):
        shift = (u * u) % 5  # nonlinear shift breaks F_5-subspace structure
        for v in range(5):
            pts.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    # Verify exact zero conflicts in C_5^4
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            diffs = [min((pts[i][k] - pts[j][k]) % 5, (pts[j][k] - pts[i][k]) % 5) for k in range(4)]
            assert any(d >= 2 for d in diffs), f"Conflict between {pts[i]} and {pts[j]}"
    return pts


def check_w32_window(phi_c7: float, phi_c7c: float, phi_c5: float = THETA_C5) -> dict:
    """Evaluate W32.3 Complement-Sacrifice Window diagnostics for a multiplicative functional."""
    prod_ok = phi_c7 * phi_c7c >= 7.0 - 1e-12
    beats_vartheta = phi_c7 < VARTHETA_C7 - 1e-12
    c5_ok = phi_c5 >= THETA_C5 - 1e-12
    in_window = (W32_C7C_MIN < phi_c7c <= W32_C7C_MAX + 1e-12)
    return {
        "phi_c7": phi_c7,
        "phi_c7c": phi_c7c,
        "phi_c5": phi_c5,
        "product_c7_c7c": phi_c7 * phi_c7c,
        "product_ge_7": prod_ok,
        "beats_vartheta_c7": beats_vartheta,
        "c5_sound": c5_ok,
        "c7c_in_W32_3_window": in_window,
        "w32_3_window": [W32_C7C_MIN, W32_C7C_MAX],
    }


def lovasz_vartheta_sdp(A: np.ndarray, solver: str = "CLARABEL") -> float:
    """Exact Lovasz vartheta(G) via primal SDP (requires cvxpy + solver)."""
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=solver)
    return float(prob.value)


def run_selftest() -> dict:
    A5 = build_cycle(5)
    A7 = build_cycle(7)
    A7c = build_complement(A7)
    _, G27 = build_g27()
    kf = c5_nonlinear_keyed_flat_4d()

    # Exact Lovasz vartheta cross-check via CLARABEL
    v5 = lovasz_vartheta_sdp(A5)
    v7 = lovasz_vartheta_sdp(A7)
    v7c = lovasz_vartheta_sdp(A7c)
    v27 = lovasz_vartheta_sdp(G27)

    assert abs(v5 - THETA_C5) < 1e-7, f"v5={v5}"
    assert abs(v7 - VARTHETA_C7) < 1e-7, f"v7={v7}"
    assert abs(v7c - VARTHETA_C7_COMP) < 1e-7, f"v7c={v7c}"
    assert abs(v27 - VARTHETA_G27) < 1e-7, f"v27={v27}"

    # Verify Haemers rank-7 witness on G_27: rank(I + A_bar) or exact eigenvalues of G_27
    eigs_g27 = np.linalg.eigvalsh(G27.astype(float))
    # SRG(27,10,1,5) spectrum: 10^1, 1^20, (-5)^6 -> I - G27 has eigenvalues -9^1, 0^20, 6^6 => rank = 7!
    rank_I_minus_A = int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float)))
    assert rank_I_minus_A == 7, f"Expected Haemers rank 7, got {rank_I_minus_A}"

    return {
        "status": "PASS",
        "vartheta_C5": round(v5, 10),
        "vartheta_C7": round(v7, 10),
        "vartheta_C7_comp": round(v7c, 10),
        "vartheta_G27": round(v27, 10),
        "haemers_rank_G27": rank_I_minus_A,
        "c5_4d_nonlinear_keyed_flat_size": len(kf),
        "corridor": [THETA_LOWER_CHAMPAGNE, VARTHETA_C7],
        "w32_3_window": [round(W32_C7C_MIN, 10), round(W32_C7C_MAX, 10)],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Shannon C7 Calibration Compass self-test & utilities")
    ap.add_argument("--selftest", action="store_true", help="Run exact verification of all benchmarks")
    args = ap.parse_args()
    if args.selftest or True:
        print(json.dumps(run_selftest(), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
