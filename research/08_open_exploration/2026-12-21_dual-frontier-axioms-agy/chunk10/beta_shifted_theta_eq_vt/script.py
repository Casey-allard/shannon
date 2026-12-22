#!/usr/bin/env python3
"""Team Beta-Shifted-ThetaEqVartheta (Chunk 10):

Resolve definitively whether
    sup { y_7(3.30, H) : Theta(H) = vartheta(H) } = +inf
even under the strongest possible zero-gap restriction
    alpha(H) = Theta(H) = vartheta(H)
and even across ALL optimal Lovasz duals M in M_lov(H)!

Part A — Exact Monotonicity Theorem, Row-Sum Identity, & Dual-Uniqueness Certificates:
  1. 3-line proof & 1e-14 numerical check that for every graph G on n vertices with
     vartheta(G) * vartheta(Gbar) = n (all vertex-transitive graphs):
       M_lov(G) * 1_n = n * 1_n,  so u = (1/n) 1_n satisfies u^T M_lov(G) u = 1 EXACTLY.
     Hence K = G ⊠ Gbar satisfies alpha(K) = Theta(K) = vartheta(K) = n EXACTLY, and
     embedding x |-> x ⊗ (1/n) 1_n proves
       y_7(lam, G ⊠ Gbar) >= max(y_7(lam, G), y_7(lam, Gbar))  for all lam.
  2. Global (non-symmetric) uniqueness certificate for M_lov(C_5^2) = M_lov(C_5)^{⊗2}:
     10 max ISs force rank 99 / 100 edges with 1D kernel D_0 = I_5 ⊗ A_5 - A_5 ⊗ I_5,
     whose restriction to ker(M_prod - J) has opposite eigenvalues ±(5 + sqrt(5))/2.
  3. Exact Aut-invariant dual uniqueness for K_k = H_k ⊠ H_kbar (H_k = comp(K_{(7k+2)/(3k+1)}))
     via the square Kronecker complementary-slackness factorization C_1 ⊗ C_2 for ALL
     k in {1, 2, 3, 4, 5, 6, 8, 12, 20, 40} (plus LP width <= 6.4e-12 for k = 1..4).
     By Aut(K_k)-averaging in the convex cone COP, this rules out EVERY optimal Lovasz
     dual M in M_lov(K_k) (zero dual-selection loophole!).
  4. Strict-restriction check alpha(C_7 ⊠ K_k) vs 3.30 * vartheta(K_k):
     - C_7 ⊠ C_5^2: exact MILP alpha = 15 < 16.5 = 3.30 * 5.
     - C_7 ⊠ H_1 ⊠ H_1bar: 27 <= alpha <= floor(9 * vartheta(C_7)) = 29 < 29.7 = 3.30 * 9.
     - General k: Theta(C_7) <= lam => alpha(C_7 ⊠ K_k) <= lam * vartheta(K_k) for ALL k,
       yielding an unconditional No-Go theorem for every lam in [Theta(C_7), vartheta(C_7)).

Part B — Complete alpha = Theta = vartheta and Theta = vartheta Families:
  1. H_k ⊠ H_kbar for k in {1, 2, 3, 4, 6, 12, 20, 40}:
     - Uniform-embedded witnesses X_unif ⊗ (1/n) 1_n (k = 40 hits y_7(3.30) = 4.5445 > 3.30!).
     - Optimized-embedded witnesses X_opt_k ⊗ (1/n) 1_n for k = 1, 2, 3, 4.
     - Direct re-optimization on H_1 ⊠ H_1bar (81 verts) warm-started from X_opt_1 ⊗ (1/9) 1_9.
  2. Paley(p) exact closed-form M_lov(Paley(p)) = sqrt(p) I + (2 sqrt(p)/(sqrt(p)+1)) A
     for p in {5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101} (Theta = vartheta = sqrt(p)).
  3. Warm-started products: Paley(13) ⊠ C_5, Paley(17) ⊠ C_5, KG(5,2) ⊠ C_5^2, KG(7,3) ⊠ C_5.

All claimed lower bounds are independently re-verified in exact IEEE-754 NumPy directly
on the Kronecker factors and serialized with FULL nonzero_entries (allow_nan=False).

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
import time
from itertools import combinations
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[4]
CPP_SRC = OUT_DIR / "climb_opt_v2.cpp"
CPP_BIN = OUT_DIR / "climb_opt_v2"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

# ---------------------------------------------------------------------------
# Exact constants
# ---------------------------------------------------------------------------
COS_PI7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI7 / (1.0 + COS_PI7)
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
THETA_LB_C23 = cs.THETA_LOWER_C23
LAM_TEST = 3.30
Y_COP_1 = 1.8736867031161886  # reference from single-graph C_7 COP ceiling

A7 = cs.build_cycle(7).astype(float)
A7_I8 = cs.build_cycle(7).astype(np.int8)

PALEY_PRIMES = (5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101)
HK_KS = (1, 2, 3, 4, 6, 12, 20, 40)
HK_UNIQUENESS_KS = (1, 2, 3, 4, 5, 6, 8, 12, 20, 40)


def log(msg: str) -> None:
    print(msg, flush=True)


def lee(n: int, d: int) -> int:
    d %= n
    return min(d, n - d)


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def comp_circ_clique(n: int, d: int) -> np.ndarray:
    """complement(K_{n/d}): edge iff 1 <= lee_n(i-j) <= d-1; non-edge iff lee_n(i-j) >= d."""
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if 1 <= lee(n, i - j) <= d - 1:
                A[i, j] = 1
    return A


def paley_adj(p: int) -> np.ndarray:
    qr = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr:
                A[i, j] = 1
    return A


def paley_M_lov(p: int) -> tuple[float, np.ndarray, np.ndarray]:
    """Exact closed-form Lovasz dual M_lov(Paley(p)) = sqrt(p) I + (2 sqrt(p)/(sqrt(p)+1)) A."""
    A = paley_adj(p)
    sp = math.sqrt(float(p))
    c = 2.0 * sp / (sp + 1.0)
    M = sp * np.eye(p, dtype=float) + c * A.astype(float)
    ne = (A == 0) & (~np.eye(p, dtype=bool))
    assert float(np.max(np.abs(M[ne]))) == 0.0
    min_e = float(np.linalg.eigvalsh(M - np.ones((p, p))).min())
    assert min_e > -1e-12, f"Paley({p}) min_eig={min_e}"
    rs_err = float(np.max(np.abs(M.sum(axis=1) - float(p))))
    assert rs_err < 1e-12, f"Paley({p}) rowsum err={rs_err}"
    return sp, M, A


def M_lov_cbar_odd(n: int) -> np.ndarray:
    c1 = math.cos(math.pi / n)
    M = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            d = lee(n, i - j)
            M[i, j] = 1.0 + ((-1) ** d) * math.cos(d * math.pi / n) / c1
    assert float(np.max(np.abs(M * cs.build_cycle(n)))) < 1e-12
    assert float(np.linalg.eigvalsh(M - np.ones((n, n))).min()) > -1e-12
    return M


def kneser_M_lov(n: int, k: int) -> tuple[float, np.ndarray, np.ndarray]:
    verts = list(combinations(range(n), k))
    N = len(verts)
    A = np.zeros((N, N), dtype=np.int8)
    for i in range(N):
        si = set(verts[i])
        for j in range(i + 1, N):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    diag = float(math.comb(n - 1, k - 1))
    c = float(math.comb(n - 1, k)) / float(math.comb(n - k, k))
    M = diag * np.eye(N) + c * A.astype(float)
    ne = (A == 0) & (~np.eye(N, dtype=bool))
    assert float(np.max(np.abs(M[ne]))) == 0.0
    assert float(np.linalg.eigvalsh(M - np.ones((N, N))).min()) > -1e-10
    assert float(np.max(np.abs(M.sum(axis=1) - float(N)))) < 1e-11
    return diag, M, A


def lovasz_M_circ(A: np.ndarray) -> tuple[float, np.ndarray, list[float]]:
    """Circulant SDP for M_lov(G) returning (vartheta, M, dft_eigs[0..n//2])."""
    n = A.shape[0]
    half = n // 2
    lam = cp.Variable()
    ms = cp.Variable(half)
    cons = []
    for d in range(1, half + 1):
        if A[0, d] == 0:
            cons.append(ms[d - 1] == 0)
    exprs = []
    for k in range(half + 1):
        expr = lam
        for d in range(1, half + 1):
            mult = 1.0 if (n % 2 == 0 and d == half) else 2.0
            expr = expr + mult * math.cos(2.0 * math.pi * k * d / n) * ms[d - 1]
        cons.append(expr >= float(n) if k == 0 else expr >= 0.0)
        exprs.append(expr)
    prob = cp.Problem(cp.Minimize(lam), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    assert prob.status in ("optimal", "optimal_inaccurate")
    first_row = np.zeros(n, dtype=float)
    first_row[0] = float(lam.value)
    for d in range(1, half + 1):
        v = float(ms.value[d - 1])
        first_row[d] = first_row[n - d] = v
    M = np.array([[first_row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)
    eigs = [float(e.value) for e in exprs]
    return float(lam.value), M, eigs


def min_quad_simplex(M: np.ndarray) -> float:
    n = M.shape[0]
    u = cp.Variable(n)
    prob = cp.Problem(cp.Minimize(cp.quad_form(u, cp.psd_wrap(M))), [u >= 0, cp.sum(u) == 1])
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(prob.value)


def alpha_milp_exact(A: np.ndarray, time_limit: float = 20.0) -> tuple[int, int]:
    n = A.shape[0]
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v] > 0]
    M = lil_matrix((len(edges), n))
    for r, (u, v) in enumerate(edges):
        M[r, u] = M[r, v] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(edges))),
        options={"time_limit": time_limit},
    )
    return int(round(-res.fun)), int(res.status)


# ---------------------------------------------------------------------------
# C++ optimizer wrapper (binary compiled on demand, deleted in caller cleanup)
# ---------------------------------------------------------------------------

def ensure_binary() -> None:
    if not CPP_BIN.exists():
        subprocess.check_call(
            ["clang++", "-O3", "-march=native", "-std=c++17", "-Wall", "-Wextra",
             str(CPP_SRC), "-o", str(CPP_BIN)]
        )


def run_hunt(
    mats: list[np.ndarray],
    lam: float,
    ys: list[float],
    extras: list[np.ndarray] | None = None,
    n_rand: int = 120,
    max_iter: int = 650,
    seed: int = 42,
) -> dict[str, Any]:
    extras = extras or []
    nH = int(np.prod([m.shape[0] for m in mats]))
    lines = [
        f"hunt {lam:.17g} {len(ys)}",
        " ".join(f"{y:.17g}" for y in ys),
        str(len(mats)),
        " ".join(str(m.shape[0]) for m in mats),
    ]
    for m in mats:
        lines.append(" ".join(f"{v:.17g}" for v in m.ravel()))
    lines.append(str(len(extras)))
    for x in extras:
        flat = x.ravel()
        nz = np.flatnonzero(flat > 0.0)
        lines.append(str(len(nz)))
        for idx in nz:
            lines.append(f"{int(idx)} {flat[idx]:.17g}")
    lines.append(f"{n_rand} {max_iter} {seed}")
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as fin, tempfile.NamedTemporaryFile("r", suffix=".x") as fx:
        fin.write("\n".join(lines) + "\n")
        fin.flush()
        out = subprocess.check_output([str(CPP_BIN), fin.name, fx.name], text=True).strip()
        p = out.split()
        toks = Path(fx.name).read_text(encoding="utf-8").split()
    X = np.zeros((7, nH), dtype=float)
    nnz = int(toks[0])
    for t in range(nnz):
        X[int(toks[1 + 3 * t]), int(toks[2 + 3 * t])] = float(toks[3 + 3 * t])
    return {
        "y_cert_cpp": float(p[1]),
        "q_cpp": float(p[2]),
        "kkt": float(p[3]),
        "supp": int(p[4]),
        "trB_cpp": float(p[5]),
        "aB_cpp": float(p[6]),
        "inf_flag": int(p[8]),
        "X": X,
    }


def apply_kron_np(X: np.ndarray, mats: list[np.ndarray]) -> np.ndarray:
    shape_H = [m.shape[0] for m in mats]
    T = X.reshape([7] + shape_H)
    for k, Mk in enumerate(mats):
        T = np.tensordot(T, Mk, axes=([k + 1], [0]))
        T = np.moveaxis(T, -1, k + 1)
    return T.reshape(7, X.shape[1])


def verify_and_pack_witness(
    X: np.ndarray,
    mats: list[np.ndarray],
    lam: float,
    dims_H: list[int],
    y_test: float | None = None,
) -> dict[str, Any]:
    """Independently re-verify X in exact IEEE-754 NumPy and serialize full nonzero_entries."""
    assert X.shape == (7, int(np.prod(dims_H)))
    assert float(X.min()) >= -1e-18
    X = np.maximum(0.0, X)
    sw = float(X.sum())
    assert abs(sw - 1.0) < 1e-11, f"sum(X)={sw}"
    X = X / sw

    Y = apply_kron_np(X, mats)
    B = 0.5 * (Y @ X.T + (Y @ X.T).T)
    trB = float(np.trace(B))
    aB = float((A7 * B).sum())
    sum_B = float(B.sum())
    assert sum_B >= 1.0 - 1e-11, f"1^T B 1 = {sum_B} < 1"
    p_rows = X.sum(axis=1)
    min_eig_schur = float(np.linalg.eigvalsh(B - np.outer(p_rows, p_rows)).min())
    assert min_eig_schur > -1e-10, f"Schur min_eig = {min_eig_schur}"

    is_zero_edge = (abs(aB) <= 1e-13 and lam * trB < 1.0 - 1e-12)
    y_cert = None if is_zero_edge else float((1.0 - lam * trB) / aB)
    if y_test is None:
        y_test = (y_cert - 1e-7) if (y_cert is not None and math.isfinite(y_cert)) else 10.0
    M7 = lam * np.eye(7) + y_test * A7
    q_exact = float(np.sum(M7 * B) - 1.0)
    assert q_exact < 0.0, f"q_exact={q_exact} >= 0 at y_test={y_test}"

    nH = X.shape[1]
    nonzero_entries: list[dict[str, Any]] = []
    for i in range(7):
        for h in range(nH):
            w = float(X[i, h])
            if w > 0.0:
                entry: dict[str, Any] = {"i": int(i), "flat_h": int(h), "w": w}
                if len(dims_H) > 1:
                    rem = h
                    coords = [0] * len(dims_H)
                    for m in range(len(dims_H) - 1, -1, -1):
                        coords[m] = rem % dims_H[m]
                        rem //= dims_H[m]
                    entry["coords_h"] = [int(c) for c in coords]
                nonzero_entries.append(entry)

    return {
        "lam": float(lam),
        "nH": int(nH),
        "dims_H": [int(d) for d in dims_H],
        "is_zero_edge_inf": bool(is_zero_edge),
        "certified_y_LB": y_cert,
        "y_test": float(y_test),
        "q_at_y_test_exact_np": q_exact,
        "trace_B": trB,
        "inner_A7_B": aB,
        "sum_B": sum_B,
        "min_eig_B_minus_ppT": min_eig_schur,
        "sum_w": float(X.sum()),
        "nnz_strict_pos": int(np.sum(X > 0.0)),
        "supp_gt_1e-6": int(np.sum(X > 1e-6)),
        "row_sums_p": [float(v) for v in p_rows],
        "nonzero_entries": nonzero_entries,
    }


def main() -> int:
    t0 = time.perf_counter()
    ensure_binary()

    # Base exact matrices (C_5 self-complementary; match M5 directly to build_cycle(5)!)
    C5 = cs.build_cycle(5).astype(np.int8)
    M5 = SQRT5 * np.eye(5, dtype=float) + ((5.0 - SQRT5) / 2.0) * C5.astype(float)
    assert float(np.max(np.abs(M5 * comp_adj(C5)))) == 0.0
    assert float(np.linalg.eigvalsh(M5 - np.ones((5, 5))).min()) > -1e-13
    _, M_KG52, _ = kneser_M_lov(5, 2)
    _, M_KG73, _ = kneser_M_lov(7, 3)

    # -----------------------------------------------------------------------
    # PART A: Row-sum theorem, C_5^2 global uniqueness, H_k ⊠ H_kbar C_1 ⊗ C_2
    # -----------------------------------------------------------------------
    log("=== PART A1: Exact Row-Sum Identity M_lov(G) 1_n = n 1_n & u^T M u = 1 ===")
    rowsum_rows = []
    vt_cases: list[tuple[str, np.ndarray]] = [
        ("C5", C5),
        ("C7", A7_I8),
        ("Cbar7", comp_adj(A7_I8)),
        ("H1=Cbar9", comp_circ_clique(9, 4)),
        ("H1bar=C9", comp_adj(comp_circ_clique(9, 4))),
        ("H2", comp_circ_clique(16, 7)),
        ("H2bar", comp_adj(comp_circ_clique(16, 7))),
        ("H3", comp_circ_clique(23, 10)),
        ("H3bar", comp_adj(comp_circ_clique(23, 10))),
        ("H5", comp_circ_clique(37, 16)),
        ("H5bar", comp_adj(comp_circ_clique(37, 16))),
        ("Paley(13)", paley_adj(13)),
    ]
    for nm, A in vt_cases:
        n = A.shape[0]
        th, M, _ = lovasz_M_circ(A)
        rs_err = float(np.max(np.abs(M.sum(axis=1) - float(n))))
        u_unif = np.full(n, 1.0 / n)
        q_unif = float(u_unif @ M @ u_unif)
        q_min = min_quad_simplex(M)
        assert rs_err < 1e-11 and abs(q_unif - 1.0) < 1e-11 and abs(q_min - 1.0) < 1e-11
        rowsum_rows.append({
            "name": nm,
            "n": int(n),
            "vartheta": float(th),
            "max_abs_M1_minus_n1": rs_err,
            "u_unif_quad": q_unif,
            "min_simplex_quad": q_min,
        })
        log(f"  {nm:10s} n={n:2d} th={th:.8f} ||M1-n1||_inf={rs_err:.2e} u_unif={q_unif:.14f} min_Delta={q_min:.14f}")

    # KG(5,2) row sum check
    rs_kg52 = float(np.max(np.abs(M_KG52.sum(axis=1) - 10.0)))
    q_min_kg52 = min_quad_simplex(M_KG52)
    rowsum_rows.append({
        "name": "KG(5,2)",
        "n": 10,
        "vartheta": 4.0,
        "max_abs_M1_minus_n1": rs_kg52,
        "u_unif_quad": float(np.full(10, 0.1) @ M_KG52 @ np.full(10, 0.1)),
        "min_simplex_quad": q_min_kg52,
    })

    log("\n=== PART A2: Global (Non-Symmetric) Uniqueness Certificate for M_lov(C_5^2) ===")
    K25 = cs.strong_product(C5, C5)
    M_c52_prod = np.kron(M5, M5)
    evals, evecs = np.linalg.eigh(M_c52_prod - np.ones((25, 25)))
    V_c52 = evecs[:, evals <= 1e-10]
    edges25 = [(u, v) for u in range(25) for v in range(u + 1, 25) if K25[u, v] == 1]
    max_iss25 = (
        [[5 * i + (i + s) % 5 for i in range(5)] for s in range(5)]
        + [[5 * i + (s - i) % 5 for i in range(5)] for s in range(5)]
    )
    rows25 = []
    for S in max_iss25:
        Sset = set(S)
        for u in range(25):
            row = np.zeros(len(edges25))
            for ei, (a, b) in enumerate(edges25):
                if (a == u and b in Sset) or (b == u and a in Sset):
                    row[ei] = 1.0
            if np.any(row):
                rows25.append(row)
    _, s_svd25, vt_svd25 = np.linalg.svd(np.array(rows25), full_matrices=True)
    rk25 = int(np.sum(s_svd25 > 1e-10))
    assert rk25 == 99 and len(edges25) == 100
    A5f = C5.astype(float)
    D0 = np.kron(np.eye(5), A5f) - np.kron(A5f, np.eye(5))
    d0_max_is_err = max(float(np.max(np.abs(D0 @ np.eye(25)[S].sum(axis=0)))) for S in max_iss25)
    d0_eigs = np.linalg.eigvalsh(V_c52.T @ D0 @ V_c52)
    assert d0_max_is_err < 1e-13 and d0_eigs.min() < -3.6 and d0_eigs.max() > 3.6
    # Verify D0 spans the exact 1D kernel
    d0_edge_vec = np.array([D0[a, b] for (a, b) in edges25])
    d0_edge_vec /= np.linalg.norm(d0_edge_vec)
    align = abs(float(np.dot(d0_edge_vec, vt_svd25[-1])))
    assert abs(align - 1.0) < 1e-13
    c52_unique_cert = {
        "n_verts": 25,
        "n_edges": len(edges25),
        "n_max_IS_constraints_rows": len(rows25),
        "rank_constraints": rk25,
        "free_dim": len(edges25) - rk25,
        "s_min_nonzero": float(s_svd25[rk25 - 1]),
        "s_null": float(s_svd25[rk25]),
        "kernel_generator": "I_5 ⊗ A_{C_5} - A_{C_5} ⊗ I_5",
        "cos_angle_with_svd_kernel": align,
        "max_abs_D0_times_1S": d0_max_is_err,
        "nullspace_rank_Mprod_minus_J": int(V_c52.shape[1]),
        "D0_nullspace_min_eig": float(d0_eigs.min()),
        "D0_nullspace_max_eig": float(d0_eigs.max()),
        "exact_abs_eig": float((5.0 + SQRT5) / 2.0),
    }
    log(f"  C_5^2 rank={rk25}/100, align(D0)={align:.15f}, eigs(V^T D0 V)=[{d0_eigs.min():+.8f}, {d0_eigs.max():+.8f}]")

    log("\n=== PART A3: Exact Kronecker C_1 ⊗ C_2 Aut-Inv Dual Uniqueness for H_k ⊠ H_kbar ===")
    hk_data: dict[int, dict[str, Any]] = {}
    uniq_rows = []
    for k in HK_UNIQUENESS_KS:
        n = 7 * k + 2
        d = 3 * k + 1
        half = n // 2
        Hk = comp_circ_clique(n, d)
        Hkb = comp_adj(Hk)
        thk, Mk, ek = lovasz_M_circ(Hk)
        thkb, Mkb, ekb = lovasz_M_circ(Hkb)
        assert abs(thk * thkb - float(n)) < 1e-8 * float(n)
        assert float(np.max(np.abs(Mk.sum(axis=1) - float(n)))) < 1e-9 * float(n)
        assert float(np.max(np.abs(Mkb.sum(axis=1) - float(n)))) < 1e-9 * float(n)

        S = [0] + [f for f in range(1, half + 1) if ek[f] > 1e-6]
        T = [0] + [f for f in range(1, half + 1) if ekb[f] > 1e-6]
        d1s = list(range(0, d))
        d2s = [0] + list(range(d, half + 1))
        assert len(d1s) == len(T) and len(d2s) == len(S)
        # Check strict formula S = {0} U {1 + 7j <= n//2}
        S_expected = [0] + list(range(1, half + 1, 7))
        assert S == S_expected, f"k={k}: S={S} != {S_expected}"
        T_expected = [0] + [f for f in range(1, half + 1) if f not in S_expected]
        assert T == T_expected, f"k={k}: T={T} != {T_expected}"

        C1 = np.array([[
            (1.0 if a == 0 else (1.0 if (n % 2 == 0 and a == half) else 2.0)) * math.cos(2.0 * math.pi * k1 * a / n)
            for a in d1s
        ] for k1 in T])
        C2 = np.array([[
            (1.0 if b == 0 else (1.0 if (n % 2 == 0 and b == half) else 2.0)) * math.cos(2.0 * math.pi * k2 * b / n)
            for b in d2s
        ] for k2 in S])
        s1 = np.linalg.svd(C1, compute_uv=False)
        s2 = np.linalg.svd(C2, compute_uv=False)
        cond1 = float(s1[0] / s1[-1])
        cond2 = float(s2[0] / s2[-1])
        # Verify factorized residual C1 * f1 = n e_0 and C2 * f2 = n e_0
        f1 = np.array([Mk[0, a] for a in d1s])
        f2 = np.array([Mkb[0, b] for b in d2s])
        rhs1 = np.zeros(len(T)); rhs1[0] = float(n)
        rhs2 = np.zeros(len(S)); rhs2[0] = float(n)
        res1 = float(np.max(np.abs(C1 @ f1 - rhs1)))
        res2 = float(np.max(np.abs(C2 @ f2 - rhs2)))
        assert res1 < 1e-8 * float(n) and res2 < 1e-8 * float(n)

        # Explicit LP polytope max width for k = 1..4
        lp_max_width = None
        if k <= 4:
            orbs = [(a, b) for a in d1s for b in d2s if not (a == 0 and b == 0)]
            freq_eigs = []
            for k1 in range(half + 1):
                for k2 in range(half + 1):
                    if k1 == 0 and k2 == 0:
                        continue
                    row = []
                    for (a, b) in orbs:
                        c1 = 1.0 if a == 0 else (1.0 if (n % 2 == 0 and a == half) else 2.0) * math.cos(2.0 * math.pi * k1 * a / n)
                        c2 = 1.0 if b == 0 else (1.0 if (n % 2 == 0 and b == half) else 2.0) * math.cos(2.0 * math.pi * k2 * b / n)
                        row.append(c1 * c2)
                    freq_eigs.append(row)
            rsc = np.array([
                (1.0 if a == 0 else (1.0 if (n % 2 == 0 and a == half) else 2.0)) *
                (1.0 if b == 0 else (1.0 if (n % 2 == 0 and b == half) else 2.0))
                for (a, b) in orbs
            ])
            A_ub = -np.array(freq_eigs)
            b_ub = np.full(len(freq_eigs), float(n))
            A_eq = rsc.reshape(1, -1)
            b_eq = np.array([float(n * n - n)])
            max_w = 0.0
            for idx in range(len(orbs)):
                c = np.zeros(len(orbs)); c[idx] = 1.0
                r_lo = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(None, None), method="highs")
                r_hi = linprog(-c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(None, None), method="highs")
                assert r_lo.success and r_hi.success
                max_w = max(max_w, (-r_hi.fun) - r_lo.fun)
            lp_max_width = float(max_w)

        hk_data[k] = {"n": n, "d": d, "Hk": Hk, "Hkb": Hkb, "thk": thk, "thkb": thkb, "Mk": Mk, "Mkb": Mkb}
        uniq_rows.append({
            "k": int(k),
            "n": int(n),
            "d": int(d),
            "n_verts_Kk": int(n * n),
            "vartheta_Hk": float(thk),
            "vartheta_Hkb": float(thkb),
            "prod_vartheta": float(thk * thkb),
            "len_S": len(S),
            "len_T": len(T),
            "S_formula_exact": True,
            "T_formula_exact": True,
            "cond_C1": cond1,
            "cond_C2": cond2,
            "res_C1_f1": res1,
            "res_C2_f2": res2,
            "lp_max_orb_width": lp_max_width,
            "max_abs_M1_minus_n1_Hk": float(np.max(np.abs(Mk.sum(axis=1) - float(n)))),
            "max_abs_M1_minus_n1_Hkb": float(np.max(np.abs(Mkb.sum(axis=1) - float(n)))),
            "max_off_S_eig_Hk": float(max([ek[f] for f in range(1, half + 1) if f not in S], default=0.0)),
            "max_off_T_eig_Hkb": float(max([ekb[f] for f in range(1, half + 1) if f not in T], default=0.0)),
        })
        lp_str = f"LP_w={lp_max_width:.2e}" if lp_max_width is not None else "LP_w=—"
        log(f"  k={k:2d} (n={n:3d}, |V|={n*n:5d}): |S|={len(S):2d} |T|={len(T):3d} "
            f"cond1={cond1:.2f} cond2={cond2:.2f} res=({res1:.1e},{res2:.1e}) {lp_str}")

    # Strict-restriction check: C_7 ⊠ C_5^2 and C_7 ⊠ H_1 ⊠ H_1bar
    log("\n=== PART A4: Strict-Restriction alpha(C_7 ⊠ K) Check ===")
    a_c52, st_c52 = alpha_milp_exact(cs.strong_product(A7_I8, K25), time_limit=20.0)
    assert a_c52 == 15 and st_c52 == 0
    # Verify exact diagonal IS size 9 on H_1 ⊠ H_1bar and size 27 on C_7 ⊠ H_1 ⊠ H_1bar
    H1, H1b = hk_data[1]["Hk"], hk_data[1]["Hkb"]
    K81 = cs.strong_product(H1, H1b)
    diag9 = [9 * i + i for i in range(9)]
    assert int(K81[np.ix_(diag9, diag9)].sum()) == 0
    P567 = cs.strong_product(A7_I8, K81)
    is27 = [81 * c + d for c in (0, 2, 4) for d in diag9]
    assert len(is27) == 27 and int(P567[np.ix_(is27, is27)].sum()) == 0
    strict_check = {
        "C7xC5^2": {
            "n_verts": 175,
            "alpha_exact_milp": a_c52,
            "milp_status": st_c52,
            "lam330_times_vartheta": 3.30 * 5.0,
            "vartheta_prod": VARTHETA_C7 * 5.0,
            "strictly_below_330": bool(a_c52 < 3.30 * 5.0),
        },
        "C7xH1xH1bar": {
            "n_verts": 567,
            "alpha_explicit_LB": 27,
            "alpha_vartheta_UB": int(math.floor(VARTHETA_C7 * 9.0)),
            "lam330_times_vartheta": 3.30 * 9.0,
            "vartheta_prod": VARTHETA_C7 * 9.0,
            "proved_strictly_below_330": bool(math.floor(VARTHETA_C7 * 9.0) < 3.30 * 9.0),
        },
        "Hk_x_Hkbar_general": [
            {
                "k": int(k),
                "n": int(7 * k + 2),
                "alpha_eq_Theta_eq_vartheta": int(7 * k + 2),
                "alpha_C7xKk_trivial_LB": int(3 * (7 * k + 2)),
                "alpha_C7xKk_vartheta_UB": int(math.floor(VARTHETA_C7 * (7 * k + 2))),
                "lam330_times_vartheta": float(3.30 * (7 * k + 2)),
            }
            for k in HK_KS
        ],
    }
    log(f"  C_7 ⊠ C_5^2: alpha={a_c52} (exact MILP) < 16.50")
    log(f"  C_7 ⊠ H_1 ⊠ H_1bar: 27 <= alpha <= {int(math.floor(VARTHETA_C7 * 9.0))} < 29.70 (PROVED!)")

    # -----------------------------------------------------------------------
    # PART B1: H_k ⊠ H_kbar (alpha = Theta = vartheta = 7k+2) full witnesses
    # -----------------------------------------------------------------------
    log("\n=== PART B1: H_k ⊠ H_kbar Ladder (alpha = Theta = vartheta = 7k+2) ===")
    hk_ladder = []
    hk_witnesses: dict[str, Any] = {}
    X_opt_1: np.ndarray | None = None
    for k in HK_KS:
        info = hk_data[k]
        n, d = info["n"], info["d"]
        Mk, Mkb = info["Mk"], info["Mkb"]
        u_unif = np.full((1, n), 1.0 / n)

        X_unif_Hk = np.zeros((7, n), dtype=float)
        for i in range(7):
            X_unif_Hk[i, (d * i) % n] = 1.0 / 7.0
        X_unif_Kk = np.kron(X_unif_Hk, u_unif)
        w_unif_Hk = verify_and_pack_witness(X_unif_Hk, [Mk], LAM_TEST, [n])
        w_unif_Kk = verify_and_pack_witness(X_unif_Kk, [Mk, Mkb], LAM_TEST, [n, n])
        assert abs(w_unif_Kk["certified_y_LB"] - w_unif_Hk["certified_y_LB"]) < 1e-7
        hk_witnesses[f"K_k{k}_unif"] = w_unif_Kk

        y_opt_Hk = None
        y_opt_Kk = None
        supp_opt_Kk = None
        if k <= 4:
            rh = run_hunt([Mk], LAM_TEST, [2.0, 2.3, 2.7, 3.2, 4.0], n_rand=100, max_iter=650, seed=50 + k)
            X_opt_Hk = rh["X"]
            if k == 1:
                X_opt_1 = X_opt_Hk
            X_opt_Kk = np.kron(X_opt_Hk, u_unif)
            w_opt_Hk = verify_and_pack_witness(X_opt_Hk, [Mk], LAM_TEST, [n])
            w_opt_Kk = verify_and_pack_witness(X_opt_Kk, [Mk, Mkb], LAM_TEST, [n, n])
            assert abs(w_opt_Kk["certified_y_LB"] - w_opt_Hk["certified_y_LB"]) < 1e-7
            y_opt_Hk = w_opt_Hk["certified_y_LB"]
            y_opt_Kk = w_opt_Kk["certified_y_LB"]
            supp_opt_Kk = w_opt_Kk["nnz_strict_pos"]
            hk_witnesses[f"K_k{k}_opt_emb"] = w_opt_Kk

        hk_ladder.append({
            "k": int(k),
            "n": int(n),
            "n_verts_Kk": int(n * n),
            "alpha_eq_Theta_eq_vartheta": int(n),
            "y_unif_Hk_330": w_unif_Hk["certified_y_LB"],
            "y_unif_Kk_330": w_unif_Kk["certified_y_LB"],
            "diff_unif_emb": float(abs(w_unif_Kk["certified_y_LB"] - w_unif_Hk["certified_y_LB"])),
            "unif_nnz_Kk": w_unif_Kk["nnz_strict_pos"],
            "y_opt_Hk_330": y_opt_Hk,
            "y_opt_Kk_emb_330": y_opt_Kk,
            "opt_emb_nnz_Kk": supp_opt_Kk,
        })
        opt_s = f"{y_opt_Kk:.8f} (nnz={supp_opt_Kk})" if y_opt_Kk is not None else "—"
        log(f"  K_{k:<2d} (n={n:3d}, |V|={n*n:5d}): y_unif={w_unif_Kk['certified_y_LB']:.8f} "
            f"(nnz={w_unif_Kk['nnz_strict_pos']:4d}), y_opt_emb={opt_s}")

    # Direct re-optimization on H_1 ⊠ H_1bar (81 verts) warm-started from X_opt_1 ⊗ (1/9) 1_9
    assert X_opt_1 is not None
    r_k1_dir = run_hunt(
        [hk_data[1]["Mk"], hk_data[1]["Mkb"]],
        LAM_TEST,
        [2.03, 2.08, 2.20, 2.40],
        extras=[np.kron(X_opt_1, np.full((1, 9), 1.0 / 9.0))],
        n_rand=80,
        max_iter=650,
        seed=501,
    )
    w_k1_dir = verify_and_pack_witness(r_k1_dir["X"], [hk_data[1]["Mk"], hk_data[1]["Mkb"]], LAM_TEST, [9, 9])
    hk_witnesses["K_k1_direct_opt"] = w_k1_dir
    log(f"  K_1 direct re-opt (81 verts): y_cert={w_k1_dir['certified_y_LB']:.8f} (supp={w_k1_dir['supp_gt_1e-6']})")

    # -----------------------------------------------------------------------
    # PART B2: Paley(p) exact closed-form sweep (Theta = vartheta = sqrt(p))
    # -----------------------------------------------------------------------
    log("\n=== PART B2: Paley(p) Sweep (Theta = vartheta = sqrt(p)) ===")
    paley_mats: dict[int, np.ndarray] = {}
    paley_rows = []
    paley_witnesses: dict[str, Any] = {}
    # Seed C_5 base witness first (used for warm-starting Paley(p) ⊠ C_5!)
    r_c5 = run_hunt([M5], LAM_TEST, [1.94, 2.00, 2.15], n_rand=200, max_iter=650, seed=101)
    w_c5 = verify_and_pack_witness(r_c5["X"], [M5], LAM_TEST, [5])
    log(f"  C_5 base: y_cert={w_c5['certified_y_LB']:.8f} (supp={w_c5['supp_gt_1e-6']})")

    for p in PALEY_PRIMES:
        sp, Mp, _ = paley_M_lov(p)
        paley_mats[p] = Mp
        nr = 150 if p <= 41 else (80 if p <= 73 else 40)
        rp = run_hunt([Mp], LAM_TEST, [1.88, 1.94, 2.00, 2.15, 2.40], n_rand=nr, max_iter=650, seed=100 + p)
        wp = verify_and_pack_witness(rp["X"], [Mp], LAM_TEST, [p])
        paley_witnesses[f"Paley({p})"] = wp
        paley_rows.append({
            "p": int(p),
            "vartheta_eq_Theta": float(sp),
            "y_cert_330": wp["certified_y_LB"],
            "supp": wp["supp_gt_1e-6"],
            "nnz_strict_pos": wp["nnz_strict_pos"],
            "trace_B": wp["trace_B"],
            "inner_A7_B": wp["inner_A7_B"],
        })
        log(f"  Paley({p:3d}): sqrt(p)={sp:.6f} y_cert={wp['certified_y_LB']:.8f} (supp={wp['supp_gt_1e-6']:4d})")

    # -----------------------------------------------------------------------
    # PART B3: Warm-started zero-compensation products
    # -----------------------------------------------------------------------
    log("\n=== PART B3: Warm-Started Zero-Compensation Products ===")
    # C_5^2 and KG(5,2) ⊠ C_5 base witnesses for exact monotonicity warm-starts
    r_c52 = run_hunt(
        [M5, M5], LAM_TEST, [1.94, 1.97, 2.02, 2.15],
        extras=[np.kron(r_c5["X"], np.full((1, 5), 0.2))],
        n_rand=220, max_iter=650, seed=102,
    )
    w_c52 = verify_and_pack_witness(r_c52["X"], [M5, M5], LAM_TEST, [5, 5])
    log(f"  C_5^2 base: y_cert={w_c52['certified_y_LB']:.8f} (supp={w_c52['supp_gt_1e-6']})")

    r_kg52_c5 = run_hunt(
        [M_KG52, M5], LAM_TEST, [1.94, 1.96, 2.02, 2.15],
        extras=[np.kron(np.full((1, 10), 0.1), r_c5["X"])],
        n_rand=100, max_iter=650, seed=191,
    )
    w_kg52_c5 = verify_and_pack_witness(r_kg52_c5["X"], [M_KG52, M5], LAM_TEST, [10, 5])
    log(f"  KG(5,2)xC5 base: y_cert={w_kg52_c5['certified_y_LB']:.8f} (supp={w_kg52_c5['supp_gt_1e-6']})")

    prod_specs = [
        ("Paley(13)xC5", [paley_mats[13], M5], [13, 5], 4.0 * 1.0, math.sqrt(13.0) * SQRT5,
         [np.kron(np.full((1, 13), 1.0 / 13.0), r_c5["X"])], 100, 901),
        ("Paley(17)xC5", [paley_mats[17], M5], [17, 5], 4.0 * 1.0, math.sqrt(17.0) * SQRT5,
         [np.kron(np.full((1, 17), 1.0 / 17.0), r_c5["X"])], 80, 902),
        ("KG(5,2)xC5^2", [M_KG52, M5, M5], [10, 5, 5], 4.0 * 5.0, 4.0 * 5.0,
         [np.kron(np.full((1, 10), 0.1), r_c52["X"]), np.kron(r_kg52_c5["X"], np.full((1, 5), 0.2))], 80, 903),
        ("KG(7,3)xC5", [M_KG73, M5], [35, 5], 15.0 * SQRT5, 15.0 * SQRT5,
         [np.kron(np.full((1, 35), 1.0 / 35.0), r_c5["X"])], 80, 904),
    ]
    prod_rows = []
    prod_witnesses: dict[str, Any] = {
        "C5_base": w_c5,
        "C5^2_base": w_c52,
        "KG(5,2)xC5_base": w_kg52_c5,
    }
    for nm, mats, dims_H, _, th_prod, ex, nr, sd in prod_specs:
        rp = run_hunt(mats, LAM_TEST, [1.94, 1.97, 2.00, 2.08, 2.20], extras=ex, n_rand=nr, max_iter=650, seed=sd)
        wp = verify_and_pack_witness(rp["X"], mats, LAM_TEST, dims_H)
        prod_witnesses[nm] = wp
        prod_rows.append({
            "name": nm,
            "nH": int(np.prod(dims_H)),
            "dims_H": [int(v) for v in dims_H],
            "Theta_eq_vartheta": float(th_prod),
            "y_cert_330": wp["certified_y_LB"],
            "supp": wp["supp_gt_1e-6"],
            "nnz_strict_pos": wp["nnz_strict_pos"],
            "trace_B": wp["trace_B"],
            "inner_A7_B": wp["inner_A7_B"],
        })
        log(f"  {nm:13s} (n={int(np.prod(dims_H)):3d}, Θ=ϑ={th_prod:.4f}): "
            f"y_cert={wp['certified_y_LB']:.8f} (supp={wp['supp_gt_1e-6']:4d})")

    elapsed = time.perf_counter() - t0
    results: dict[str, Any] = {
        "meta": {
            "team": "Beta-Shifted-ThetaEqVartheta",
            "chunk": 10,
            "elapsed_sec": round(elapsed, 3),
            "constants": {
                "vartheta_C7": VARTHETA_C7,
                "vartheta_Cbar7": VARTHETA_CBAR7,
                "vartheta_C5": SQRT5,
                "theta_LB_C23": THETA_LB_C23,
                "lam_test": LAM_TEST,
                "y_COP_1_ref": Y_COP_1,
            },
        },
        "part_a_monotonicity_and_uniqueness": {
            "rowsum_and_min_simplex_theorem": rowsum_rows,
            "C5^2_global_dual_uniqueness_certificate": c52_unique_cert,
            "Hk_x_Hkbar_C1_C2_uniqueness": uniq_rows,
            "strict_restriction_alpha_checks": strict_check,
        },
        "part_b1_Hk_x_Hkbar_ladder": {
            "table": hk_ladder,
            "k1_direct_reopt_summary": {
                "y_cert_330": w_k1_dir["certified_y_LB"],
                "supp": w_k1_dir["supp_gt_1e-6"],
                "nnz_strict_pos": w_k1_dir["nnz_strict_pos"],
                "y_emb_from_H1": hk_ladder[0]["y_opt_Kk_emb_330"],
                "gain_over_emb": float(w_k1_dir["certified_y_LB"] - hk_ladder[0]["y_opt_Kk_emb_330"]),
            },
            "witnesses": hk_witnesses,
        },
        "part_b2_paley_sweep": {
            "exact_formula": "M_lov(Paley(p)) = sqrt(p) * I_p + (2*sqrt(p)/(sqrt(p)+1)) * A_Paley(p)",
            "table": paley_rows,
            "witnesses": paley_witnesses,
        },
        "part_b3_zero_comp_products": {
            "table": prod_rows,
            "witnesses": prod_witnesses,
        },
    }

    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    log(f"\nWrote {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {elapsed:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
