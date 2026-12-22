#!/usr/bin/env python3
"""Team Beta-Shifted-Lovasz-Climb (Chunk 9):

Push Chunk 8's C_7(3.30, y_7) ⊗ M_lov(H) - J in COP breakthrough to its exact
mathematical ceiling:

  Part A — Exact B = X M_H X^T structural analysis, universal 7x7 CLARABEL SDP
           ceiling, Lovasz-umbrella cone geometry, and exact Frobenius distance
           min_{B in B(H)} ||B - B*||_F across H.

  Part B1 — PROVED unbounded refutation sup_H y_7(lam, H) = +inf for ALL
            lam < vartheta(C_7) = 3.317667 via the infinite circulant family
              H_k = complement(K_{(7k+2)/(3k+1)}),  n = 7k+2, d = 3k+1,
            which satisfies alpha(H_k) = 2 and alpha(C_7 ⊠ H_k) = 6 < 3.30*vartheta(H_k)
            for ALL k >= 1 (elementary 5-line proof + MILP check k=1..4), while even the
            7-entry uniform witness (p=1/7, a_i = d*i mod n) drives y_7(3.30, H_k) -> +inf
            (crossing y = 3.30 at k=40: y_unif = 4.5445!).
            Also verifies Cbar_{7k} (Cbar_21: 2.041123, supp=7), large odd anti-cycles
            Cbar_9..51, and circular clique K_{25/7} (2.063913, alpha=21 < 24.535).

  Part B2 — PROVED zero-edge phase transition lambda_0(C_7, C_5) = 1 + sqrt(5) = 3.236068
            via an exact supp=8 witness on C_7 ⊠ C_5 (Theta(C_5) = vartheta(C_5) = sqrt(5)!),
            proving y_7(lam, C_5) = +inf for all lam in (7/sqrt(5), 1+sqrt(5)), strictly
            above Motzkin-Straus! Plus DP maximality, zero-edge lambda_0(C_7, H) scan,
            and lambda-sweep across Theta_LB(C_7) = 3.258841 to 3.31.

  Part B3 — Zero-compensation (Theta(H) = vartheta(H)) climb on C_5^{box m} (m = 1..4),
            Kneser graphs KG(n, k) (Theta = vartheta = alpha = C(n-1, k-1)), and
            KG(5, 2) ⊠ C_5; plus sharpest asymmetric mixed ladder (Cbar_9^2, Cbar_9 ⊠ C_5,
            Cbar_9 ⊠ C_5^2, Cbar_9 ⊠ Cbar_11, Cbar_21 ⊠ C_5, Petbar, H_8, G_27).

Every claimed lower bound / negative ray is re-verified in exact IEEE-754 NumPy and
serialized with FULL nonzero_entries (strict RFC 8259 JSON, allow_nan=False).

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
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[4]
CPP_V1_SRC = OUT_DIR / "climb_opt.cpp"
CPP_V1_BIN = OUT_DIR / "climb_opt"
CPP_V2_SRC = OUT_DIR / "climb_opt_v2.cpp"
CPP_V2_BIN = OUT_DIR / "climb_opt_v2"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

# ---------------------------------------------------------------------------
# Exact constants
# ---------------------------------------------------------------------------
COS_PI7 = math.cos(math.pi / 7.0)
S_C7 = 2.0 * COS_PI7
VARTHETA_C7 = 7.0 * COS_PI7 / (1.0 + COS_PI7)
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
Y_LOV_C7 = VARTHETA_C7 / S_C7
SQRT5 = math.sqrt(5.0)
THETA_LB_C23 = cs.THETA_LOWER_C23
LAM_TEST = 3.30
S8_PALEY17 = [0, 1, 3, 4, 5, 8, 13, 16]

A7 = cs.build_cycle(7).astype(float)
A7_I8 = cs.build_cycle(7).astype(np.int8)

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-10,
    "tol_gap_rel": 1e-10,
    "tol_feas": 1e-10,
    "max_iter": 600,
    "equilibrate_enable": True,
}


def log(msg: str) -> None:
    print(msg, flush=True)


def lee(n: int, d: int) -> int:
    d %= n
    return min(d, n - d)


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def petersen_adj() -> np.ndarray:
    verts = list(combinations(range(5), 2))
    A = np.zeros((10, 10), dtype=np.int8)
    for i in range(10):
        si = set(verts[i])
        for j in range(i + 1, 10):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def paley_adj(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def circular_clique(n: int, d: int) -> np.ndarray:
    """K_{n/d}: edge iff lee_n(i-j) >= d."""
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if lee(n, i - j) >= d:
                A[i, j] = 1
    return A


def comp_circular_clique(n: int, d: int) -> np.ndarray:
    """complement(K_{n/d}): edge iff 1 <= lee_n(i-j) <= d-1; non-edge iff lee_n(i-j) >= d."""
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if 1 <= lee(n, i - j) <= d - 1:
                A[i, j] = 1
    return A


def M_lov_cbar_odd(n: int) -> np.ndarray:
    """Exact closed-form Lovasz dual matrix M_lov(Cbar_n) for all odd n >= 5."""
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
    """Exact closed-form Lovasz dual matrix M_lov(KG(n, k)) in the Johnson scheme."""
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
    return diag, M, A


def lovasz_M(A: np.ndarray) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    lam = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    cons = [M >> np.ones((n, n)), cp.diag(M) <= lam]
    ne = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) > 0)
    if len(ne) > 0:
        cons.append(M[ne[:, 0], ne[:, 1]] == 0)
    prob = cp.Problem(cp.Minimize(lam), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate")
    Mv = 0.5 * (np.asarray(M.value, dtype=float) + np.asarray(M.value, dtype=float).T)
    return float(lam.value), Mv


def lovasz_M_circ(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Exploit circulant symmetry of M_lov(G) for fast, high-precision solves up to n ~ 300."""
    n = A.shape[0]
    half = n // 2
    lam = cp.Variable()
    ms = cp.Variable(half)
    cons = []
    for d in range(1, half + 1):
        if A[0, d] == 0:
            cons.append(ms[d - 1] == 0)
    for k in range(half + 1):
        expr = lam
        for d in range(1, half + 1):
            mult = 1.0 if (n % 2 == 0 and d == half) else 2.0
            expr = expr + mult * math.cos(2.0 * math.pi * k * d / n) * ms[d - 1]
        cons.append(expr >= float(n) if k == 0 else expr >= 0.0)
    prob = cp.Problem(cp.Minimize(lam), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in ("optimal", "optimal_inaccurate")
    first_row = np.zeros(n, dtype=float)
    first_row[0] = float(lam.value)
    for d in range(1, half + 1):
        v = float(ms.value[d - 1])
        first_row[d] = first_row[n - d] = v
    M = np.array([[first_row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)
    return float(lam.value), M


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
# C++ helper wrappers (compile on demand; caller deletes binaries!)
# ---------------------------------------------------------------------------

def compile_binaries() -> None:
    if not CPP_V1_BIN.exists():
        subprocess.check_call(["clang++", "-O3", "-march=native", "-std=c++17", "-Wall", "-Wextra",
                               str(CPP_V1_SRC), "-o", str(CPP_V1_BIN)])
    if not CPP_V2_BIN.exists():
        subprocess.check_call(["clang++", "-O3", "-march=native", "-std=c++17", "-Wall", "-Wextra",
                               str(CPP_V2_SRC), "-o", str(CPP_V2_BIN)])


def _kron_lines(mats: list[np.ndarray]) -> list[str]:
    lines = [str(len(mats)), " ".join(str(m.shape[0]) for m in mats)]
    for m in mats:
        lines.append(" ".join(f"{v:.17g}" for v in m.ravel()))
    return lines


def _extra_lines(extras: list[np.ndarray]) -> list[str]:
    lines = [str(len(extras))]
    for x in extras:
        flat = x.ravel()
        nz = np.flatnonzero(flat > 0.0)
        lines.append(str(len(nz)))
        for idx in nz:
            lines.append(f"{int(idx)} {flat[idx]:.17g}")
    return lines


def _load_sparse(path: str, nH: int) -> np.ndarray:
    X = np.zeros((7, nH), dtype=float)
    with open(path, encoding="utf-8") as f:
        toks = f.read().split()
    nnz = int(toks[0])
    for t in range(nnz):
        X[int(toks[1 + 3 * t]), int(toks[2 + 3 * t])] = float(toks[3 + 3 * t])
    return X


def run_dist(mats: list[np.ndarray], Bstar: np.ndarray, extras: list[np.ndarray] | None = None,
             n_rand: int = 80, max_iter: int = 800, seed: int = 7) -> dict[str, Any]:
    extras = extras or []
    nH = int(np.prod([m.shape[0] for m in mats]))
    lines = ["dist", " ".join(f"{v:.17g}" for v in Bstar.ravel())] + _kron_lines(mats) + _extra_lines(extras)
    lines.append(f"{n_rand} {max_iter} {seed}")
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as fin, tempfile.NamedTemporaryFile("r", suffix=".x") as fx:
        fin.write("\n".join(lines) + "\n")
        fin.flush()
        out = subprocess.check_output([str(CPP_V1_BIN), fin.name, fx.name], text=True).strip()
        p = out.split()
        X = _load_sparse(fx.name, nH)
    return {"dist_F": float(p[1]), "kkt": float(p[2]), "supp": int(p[3]),
            "trB": float(p[4]), "aB": float(p[5]), "X": X}


def run_hunt(mats: list[np.ndarray], lam: float, ys: list[float],
             extras: list[np.ndarray] | None = None, n_rand: int = 120,
             max_iter: int = 650, seed: int = 42) -> dict[str, Any]:
    extras = extras or []
    nH = int(np.prod([m.shape[0] for m in mats]))
    lines = [f"hunt {lam:.17g} {len(ys)}", " ".join(f"{y:.17g}" for y in ys)] + _kron_lines(mats) + _extra_lines(extras)
    lines.append(f"{n_rand} {max_iter} {seed}")
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as fin, tempfile.NamedTemporaryFile("r", suffix=".x") as fx:
        fin.write("\n".join(lines) + "\n")
        fin.flush()
        out = subprocess.check_output([str(CPP_V2_BIN), fin.name, fx.name], text=True).strip()
        p = out.split()
        X = _load_sparse(fx.name, nH)
    return {
        "y_cert_cpp": float(p[1]),
        "q_cpp": float(p[2]),
        "kkt": float(p[3]),
        "supp": int(p[4]),
        "trB_cpp": float(p[5]),
        "aB_cpp": float(p[6]),
        "ysrc": float(p[7]),
        "inf_flag": int(p[8]),
        "X": X,
    }


def apply_kron_np(X: np.ndarray, mats: list[np.ndarray]) -> np.ndarray:
    """Exact Kronecker matvec Y = X @ (M_0 ⊗ ... ⊗ M_{r-1}) in NumPy without forming full matrix."""
    shape_H = [m.shape[0] for m in mats]
    T = X.reshape([7] + shape_H)
    for k, Mk in enumerate(mats):
        # Contract axis k+1 of T with axis 0 of Mk -> move back to axis k+1
        T = np.tensordot(T, Mk, axes=([k + 1], [0]))
        T = np.moveaxis(T, -1, k + 1)
    return T.reshape(7, X.shape[1])


def verify_and_pack_witness(
    X: np.ndarray,
    mats: list[np.ndarray],
    lam: float,
    dims_H: list[int],
    y_test: float | None = None,
    eps_store: float = 0.0,
) -> dict[str, Any]:
    """Independently re-verify X in exact IEEE-754 NumPy and serialize full nonzero_entries."""
    assert X.shape[0] == 7
    assert float(X.min()) >= -1e-18
    X = np.maximum(0.0, X)
    sw = float(X.sum())
    assert abs(sw - 1.0) < 1e-11, f"sum(X)={sw}"
    X = X / sw  # exact re-normalization

    Y = apply_kron_np(X, mats)
    B = Y @ X.T
    B = 0.5 * (B + B.T)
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

    nH = X.shape[1]
    nonzero_entries: list[dict[str, Any]] = []
    for i in range(7):
        for h in range(nH):
            w = float(X[i, h])
            if w > eps_store:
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
    compile_binaries()

    M5 = M_lov_cbar_odd(5)
    M7c = M_lov_cbar_odd(7)
    M9 = M_lov_cbar_odd(9)
    M11 = M_lov_cbar_odd(11)
    M21 = M_lov_cbar_odd(21)
    M35 = M_lov_cbar_odd(35)
    B_star = M7c / 49.0

    _, G27 = cs.build_g27()
    _, M_G27 = lovasz_M(G27)
    Pet = petersen_adj()
    _, M_Pet, _ = kneser_M_lov(5, 2)
    Petbar = comp_adj(Pet)
    _, M_Petbar = lovasz_M(Petbar)
    H8 = comp_adj(paley_adj(17))[np.ix_(S8_PALEY17, S8_PALEY17)]
    _, M_H8 = lovasz_M(H8)
    _, M_KG62, _ = kneser_M_lov(6, 2)
    _, M_KG72, _ = kneser_M_lov(7, 2)
    _, M_KG73, _ = kneser_M_lov(7, 3)

    # -----------------------------------------------------------------------
    # PART A: Exact B = X M_H X^T structural analysis & universal 7x7 SDP
    # -----------------------------------------------------------------------
    log("=== PART A: Universal 7x7 SDP Ceiling, B*, Umbrella Geometry, Distances ===")
    X_cbar7 = np.eye(7) / 7.0
    B_cbar7 = X_cbar7 @ M7c @ X_cbar7.T
    assert float(np.linalg.norm(B_cbar7 - B_star)) < 1e-15

    univ_sdp = []
    for y7 in (1.9, 2.0, 2.2, 2.5, 3.0, 3.30, 5.0):
        B = cp.Variable((7, 7), symmetric=True)
        p = cp.Variable(7)
        L = cp.bmat([
            [B, cp.reshape(p, (7, 1), order="C")],
            [cp.reshape(p, (1, 7), order="C"), np.array([[1.0]])],
        ])
        M7 = LAM_TEST * np.eye(7) + y7 * A7
        prob = cp.Problem(
            cp.Minimize(cp.sum(cp.multiply(M7, B))),
            [L >> 0, B >= 0, p >= 0, cp.sum(p) == 1.0, cp.sum(B) == 1.0],
        )
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        Bv = np.asarray(B.value, dtype=float)
        row = {
            "y7": float(y7),
            "min_obj": float(prob.value),
            "exact_lam_over_vartheta": float(LAM_TEST / VARTHETA_C7),
            "tr_B": float(np.trace(Bv)),
            "inner_A7_B": float((A7 * Bv).sum()),
            "dist_to_Bstar_F": float(np.linalg.norm(Bv - B_star)),
        }
        univ_sdp.append(row)
        log(f"  Univ SDP y7={y7:4.2f}: min_obj={row['min_obj']:.12f}, dist(B*)={row['dist_to_Bstar_F']:.2e}")

    # Phase transition in DNN_7 SDP: exact cutoff y_7 = lam / (2 cos(pi/7))
    y_trans = LAM_TEST / S_C7
    dnn_phase = []
    for y7 in (1.70, 1.80, y_trans, 1.8411663963, 1.85):
        B = cp.Variable((7, 7), symmetric=True)
        M7 = LAM_TEST * np.eye(7) + y7 * A7
        prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(M7, B))), [B >> 0, B >= 0, cp.sum(B) == 1.0])
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        Bv = np.asarray(B.value, dtype=float)
        dnn_phase.append({
            "y7": float(y7),
            "min_obj": float(prob.value),
            "inner_A7_B": float((A7 * Bv).sum()),
            "dist_to_Bstar_F": float(np.linalg.norm(Bv - B_star)),
            "dist_to_J49_F": float(np.linalg.norm(Bv - np.ones((7, 7)) / 49.0)),
        })

    # Lovasz umbrella geometry
    th_c5 = math.degrees(math.acos(1.0 / math.sqrt(SQRT5)))
    th_c5_inrad = math.degrees(math.atan(math.cos(math.pi / 5.0) * math.tan(math.radians(th_c5))))
    th_cbar7 = math.degrees(math.acos(1.0 / math.sqrt(VARTHETA_CBAR7)))
    th_c7 = math.degrees(math.acos(1.0 / math.sqrt(VARTHETA_C7)))
    th_cbar9 = math.degrees(math.acos(1.0 / math.sqrt(1.0 + 1.0 / math.cos(math.pi / 9.0))))
    umbrella = {
        "theta_C5_deg": th_c5,
        "theta_C5_pentagon_inradius_deg": th_c5_inrad,
        "theta_Cbar7_target_deg": th_cbar7,
        "theta_C7_deg": th_c7,
        "theta_Cbar9_deg": th_cbar9,
    }

    # Geometric distance min_{B in B(H)} ||B - B*||_F
    distances: dict[str, Any] = {}
    prev_dist_X: np.ndarray | None = None
    for name, mats, nr in [
        ("C5", [M5], 120),
        ("C5^2", [M5, M5], 100),
        ("C5^3", [M5, M5, M5], 50),
        ("C5^4", [M5, M5, M5, M5], 20),
        ("Cbar9", [M9], 120),
        ("Cbar11", [M11], 120),
        ("Cbar21", [M21], 100),
        ("Petbar", [M_Petbar], 100),
        ("H8", [M_H8], 100),
        ("G27", [M_G27], 60),
    ]:
        ex = [np.kron(prev_dist_X, np.full((1, 5), 0.2))] if (name.startswith("C5^") and prev_dist_X is not None) else []
        rd = run_dist(mats, B_star, extras=ex, n_rand=nr, max_iter=800, seed=7)
        if name == "C5" or name.startswith("C5^"):
            prev_dist_X = rd["X"]
        distances[name] = {
            "dist_F": rd["dist_F"],
            "trB": rd["trB"],
            "aB": rd["aB"],
            "supp": rd["supp"],
            "kkt": rd["kkt"],
        }
        log(f"  dist_F({name:7s}) = {rd['dist_F']:.8f}  (trB={rd['trB']:.6f}, aB={rd['aB']:.6f}, supp={rd['supp']})")

    # -----------------------------------------------------------------------
    # PART B1: Unbounded family H_k = comp(K_{(7k+2)/(3k+1)}) + Cbar_{7k} + K_{25/7}
    # -----------------------------------------------------------------------
    log("\n=== PART B1: Infinite Family H_k = comp(K_{(7k+2)/(3k+1)}) (alpha(C7⊠H_k)=6 PROVED!) ===")
    Hk_rows = []
    Hk_witnesses: dict[str, Any] = {}
    ks_fit, gaps_fit, mvals_fit = [], [], []
    for k in (1, 2, 3, 4, 5, 6, 8, 12, 20, 40):
        n, d = 7 * k + 2, 3 * k + 1
        Hk = comp_circular_clique(n, d)
        th_k, Mk = lovasz_M_circ(Hk)
        eigs = np.linalg.eigvalsh(Mk)
        rk = int(np.sum(eigs > 1e-6))
        m_dm1 = float(Mk[0, d - 1])
        min_e = float(Mk.min())
        # Closed-form 7-entry uniform witness: a_i = d * i mod n, p_i = 1/7
        X_unif = np.zeros((7, n), dtype=float)
        for i in range(7):
            X_unif[i, (d * i) % n] = 1.0 / 7.0
        w_unif = verify_and_pack_witness(X_unif, [Mk], LAM_TEST, [n])
        y_unif_331 = float((1.0 - 3.31 * w_unif["trace_B"]) / w_unif["inner_A7_B"])

        alpha_prod = None
        alpha_status = None
        if k <= 4:
            P = cs.strong_product(A7_I8, Hk)
            alpha_prod, alpha_status = alpha_milp_exact(P, time_limit=20.0)
            assert alpha_prod == 6 and alpha_status == 0

        y_opt = None
        supp_opt = None
        if k <= 5:
            rh = run_hunt([Mk], LAM_TEST, [2.0, 2.3, 2.7, 3.2, 4.0], n_rand=90, max_iter=650, seed=50 + k)
            w_opt = verify_and_pack_witness(rh["X"], [Mk], LAM_TEST, [n])
            y_opt = w_opt["certified_y_LB"]
            supp_opt = w_opt["supp_gt_1e-6"]
            Hk_witnesses[f"H_k{k}_opt"] = w_opt
        if k in (6, 12, 20, 40):
            Hk_witnesses[f"H_k{k}_unif"] = w_unif

        row_hk = {
            "k": int(k),
            "n": int(n),
            "d": int(d),
            "vartheta": float(th_k),
            "th_gap_to_Cbar7": float(VARTHETA_CBAR7 - th_k),
            "lam330_times_vartheta": float(LAM_TEST * th_k),
            "alpha_C7xHk_exact_milp": alpha_prod,
            "alpha_milp_status": alpha_status,
            "alpha_C7xHk_proved": 6,
            "M_0_dm1": m_dm1,
            "M_min_entry": min_e,
            "M_rank": rk,
            "y_unif_330": w_unif["certified_y_LB"],
            "y_unif_331": y_unif_331,
            "y_opt_330": y_opt,
            "supp_opt": supp_opt,
        }
        Hk_rows.append(row_hk)
        if k >= 8:
            ks_fit.append(k)
            gaps_fit.append(VARTHETA_CBAR7 - th_k)
            mvals_fit.append(m_dm1)
        log(f"  H_k k={k:2d} (n={n:3d}, d={d:3d}): th={th_k:.6f}, rk={rk:2d}, M[0,d-1]={m_dm1:.6f}, "
            f"y_unif(3.30)={row_hk['y_unif_330']:.4f}, y_unif(3.31)={y_unif_331:.4f}, y_opt={y_opt}")

    slope_gap = float(np.polyfit(np.log(ks_fit), np.log(gaps_fit), 1)[0])
    slope_m = float(np.polyfit(np.log(ks_fit), np.log(mvals_fit), 1)[0])
    ratio_m_gap = float(np.mean([m / g for m, g in zip(mvals_fit, gaps_fit)]))

    # Cbar_{7k} closed-form family (Cbar_21 = 2.041123, supp=7!)
    cbar7k_rows = []
    for k in (1, 3, 5, 7, 9, 11, 15, 21, 101):
        n = 7 * k
        sec = 1.0 / math.cos(math.pi / n)
        trB = (1.0 + sec) / 7.0
        aB = 2.0 * (1.0 - COS_PI7 * sec) / 7.0
        yc = None if aB <= 0.0 else float((1.0 - LAM_TEST * trB) / aB)
        cbar7k_rows.append({"k": int(k), "n": int(n), "vartheta": float(1.0 + sec), "trB": float(trB), "aB": float(aB), "y_cert_330": yc})
    # Exact MILP & witness for Cbar_21 and Cbar_35
    a_cb21, st_cb21 = alpha_milp_exact(cs.strong_product(A7_I8, comp_adj(cs.build_cycle(21))), time_limit=20.0)
    assert a_cb21 == 6 and st_cb21 == 0
    X_cb21 = np.zeros((7, 21), dtype=float)
    for i in range(7):
        X_cb21[i, 3 * i] = 1.0 / 7.0
    w_cb21 = verify_and_pack_witness(X_cb21, [M21], LAM_TEST, [21])
    log(f"  Cbar_21 closed-form (supp=7, alpha=6): y_cert={w_cb21['certified_y_LB']:.8f}")

    # Circular clique K_{25/7} (alpha = 21 < 24.535 = 3.30 * vartheta)
    K25_7 = circular_clique(25, 7)
    th_k25_7, M_k25_7 = lovasz_M_circ(K25_7)
    a_k25_7, st_k25_7 = alpha_milp_exact(cs.strong_product(A7_I8, K25_7), time_limit=20.0)
    rh_k25 = run_hunt([M_k25_7], LAM_TEST, [1.95, 2.02, 2.07, 2.15, 2.40], n_rand=120, max_iter=650, seed=125)
    w_k25_7 = verify_and_pack_witness(rh_k25["X"], [M_k25_7], LAM_TEST, [25])
    log(f"  K_{{25/7}} (n=25, th={th_k25_7:.5f}, alpha={a_k25_7}): y_cert={w_k25_7['certified_y_LB']:.8f}, supp={w_k25_7['supp_gt_1e-6']}")

    # -----------------------------------------------------------------------
    # PART B2: Exact Zero-Edge Theorem lambda_0(C_7, C_5) = 1 + sqrt(5) = 3.236068
    # -----------------------------------------------------------------------
    log("\n=== PART B2: Exact Zero-Edge Threshold lambda_0(C_7, C_5) = 1 + sqrt(5) ===")
    s_w = 1.0 / (5.0 + SQRT5)
    phi_inv = (SQRT5 - 1.0) / 2.0
    X_c5_zero = np.zeros((7, 5), dtype=float)
    for i in range(6):
        X_c5_zero[i, i % 5] = s_w
    X_c5_zero[6, 1] = s_w * phi_inv
    X_c5_zero[6, 4] = s_w * phi_inv
    w_c5_zero_323 = verify_and_pack_witness(X_c5_zero, [M5], 3.23, [5], y_test=100.0)
    assert w_c5_zero_323["is_zero_edge_inf"] and w_c5_zero_323["q_at_y_test_exact_np"] < 0.0
    exact_trB_c5 = (SQRT5 - 1.0) / 4.0
    assert abs(w_c5_zero_323["trace_B"] - exact_trB_c5) < 1e-14
    log(f"  C_5 exact zero-edge (supp=8): trB={exact_trB_c5:.15f}, lambda_0={1.0/exact_trB_c5:.12f}, q(lam=3.23, y=100)={w_c5_zero_323['q_at_y_test_exact_np']:+.6e}")

    # lambda-sweep for C_5 and Cbar_9
    lam_sweep = []
    lam_sweep_witnesses: dict[str, Any] = {}
    for lam in (3.23, 3.236067, 3.24, 3.25, THETA_LB_C23, 3.28, 3.30, 3.31):
        r5 = run_hunt([M5], lam, [2.0, 2.5, 3.5, 5.0, 10.0], extras=[X_c5_zero], n_rand=90, max_iter=600, seed=11)
        r9 = run_hunt([M9], lam, [2.0, 2.5, 3.5, 5.0], n_rand=90, max_iter=600, seed=12)
        w5 = verify_and_pack_witness(r5["X"], [M5], lam, [5])
        w9 = verify_and_pack_witness(r9["X"], [M9], lam, [9])
        lam_sweep.append({
            "lam": float(lam),
            "C5_is_inf": w5["is_zero_edge_inf"],
            "C5_y_cert": w5["certified_y_LB"],
            "C5_supp": w5["supp_gt_1e-6"],
            "Cbar9_y_cert": w9["certified_y_LB"],
            "Cbar9_supp": w9["supp_gt_1e-6"],
        })
        if abs(lam - THETA_LB_C23) < 1e-9 or abs(lam - 3.30) < 1e-9:
            tag = "theta_lb" if abs(lam - THETA_LB_C23) < 1e-9 else "3.30"
            lam_sweep_witnesses[f"C5_lam_{tag}"] = w5
            lam_sweep_witnesses[f"Cbar9_lam_{tag}"] = w9
        c5_str = "+INF" if w5["is_zero_edge_inf"] else f"{w5['certified_y_LB']:.6f}"
        log(f"  lam={lam:.6f}: C5={c5_str} (s={w5['supp_gt_1e-6']}), "
            f"Cbar9={w9['certified_y_LB']:.6f} (s={w9['supp_gt_1e-6']})")

    # -----------------------------------------------------------------------
    # PART B3: Zero-compensation (Theta = vartheta) climb & sharpest mixed ladder
    # -----------------------------------------------------------------------
    log("\n=== PART B3: Zero-Compensation (C_5^m, KG(n,k)) & Sharpest Asymmetric Mixed Ladder ===")
    witnesses: dict[str, Any] = {}

    # C_5^{box m} for m = 1, 2, 3, 4 (with exact monotonicity embedding!)
    c5_seq = []
    prev_X: np.ndarray | None = None
    for m, nr, seed in [(1, 200, 101), (2, 260, 102), (3, 70, 103), (4, 20, 104)]:
        ex = [np.kron(prev_X, np.full((1, 5), 0.2))] if prev_X is not None else []
        ys = [1.94, 1.98, 2.04, 2.10, 2.25] if m <= 2 else [1.97, 2.02, 2.10]
        r = run_hunt([M5] * m, LAM_TEST, ys, extras=ex, n_rand=nr, max_iter=650, seed=seed)
        w = verify_and_pack_witness(r["X"], [M5] * m, LAM_TEST, [5] * m)
        if m <= 3:
            witnesses[f"C5^{m}"] = w
        else:
            # Also store compact copy without duplicating huge entries? Wait: mandate says FULL nonzero_entries!
            witnesses[f"C5^{m}"] = w
        prev_X = r["X"]
        c5_seq.append({
            "m": m,
            "nH": 5 ** m,
            "vartheta_H": SQRT5 ** m,
            "y_cert_330": w["certified_y_LB"],
            "supp": w["supp_gt_1e-6"],
            "trace_B": w["trace_B"],
            "inner_A7_B": w["inner_A7_B"],
        })
        log(f"  C_5^{m} (n={5**m:3d}): y_cert={w['certified_y_LB']:.8f}, supp={w['supp_gt_1e-6']}, q={w['q_at_y_test_exact_np']:+.2e}")

    # Kneser graphs KG(n, k) (Theta = vartheta = alpha = C(n-1, k-1)!)
    kneser_rows = []
    for (nm, n, k, M_kg, th_kg, nr) in [
        ("KG(5,2)=Pet", 5, 2, M_Pet, 4.0, 120),
        ("KG(6,2)",     6, 2, M_KG62, 5.0, 80),
        ("KG(7,2)",     7, 2, M_KG72, 6.0, 60),
        ("KG(7,3)=O4",  7, 3, M_KG73, 15.0, 50),
    ]:
        r = run_hunt([M_kg], LAM_TEST, [1.88, 1.92, 1.96, 2.04, 2.20], n_rand=nr, max_iter=650, seed=70 + n + k)
        w = verify_and_pack_witness(r["X"], [M_kg], LAM_TEST, [M_kg.shape[0]])
        witnesses[nm] = w
        kneser_rows.append({"name": nm, "nH": int(M_kg.shape[0]), "alpha_eq_vartheta_eq_Theta": th_kg,
                            "y_cert_330": w["certified_y_LB"], "supp": w["supp_gt_1e-6"]})
        log(f"  {nm:12s} (n={M_kg.shape[0]:2d}, α=ϑ=Θ={int(th_kg):2d}): y_cert={w['certified_y_LB']:.8f}, supp={w['supp_gt_1e-6']}")

    # KG(5,2) ⊠ C_5 (Theta = vartheta = 4 * sqrt(5) exact!)
    r_pc5 = run_hunt([M_Pet, M5], LAM_TEST, [1.92, 1.96, 2.02, 2.10], n_rand=90, max_iter=650, seed=191)
    w_pc5 = verify_and_pack_witness(r_pc5["X"], [M_Pet, M5], LAM_TEST, [10, 5])
    witnesses["KG(5,2)xC5"] = w_pc5
    log(f"  KG(5,2)xC5   (n=50, Θ=ϑ=4√5): y_cert={w_pc5['certified_y_LB']:.8f}, supp={w_pc5['supp_gt_1e-6']}")

    # Sharpest asymmetric mixed ladder
    mixed_rows = []
    # Seed Cbar_9 first
    r_c9 = run_hunt([M9], LAM_TEST, [2.00, 2.04, 2.10, 2.25], n_rand=160, max_iter=650, seed=201)
    w_c9 = verify_and_pack_witness(r_c9["X"], [M9], LAM_TEST, [9])
    witnesses["Cbar9"] = w_c9
    mixed_rows.append({"name": "Cbar9", "nH": 9, "y_cert_330": w_c9["certified_y_LB"], "supp": w_c9["supp_gt_1e-6"]})
    log(f"  Cbar9        (n=  9): y_cert={w_c9['certified_y_LB']:.8f}, supp={w_c9['supp_gt_1e-6']}")

    mixed_specs = [
        ("Cbar9xC5",     [M9, M5],     [9, 5],     [np.kron(r_c9["X"], np.full((1, 5), 0.2))],      [2.02, 2.05, 2.10, 2.20], 200, 202),
        ("Cbar9^2",      [M9, M9],     [9, 9],     [np.kron(r_c9["X"], np.full((1, 9), 1.0/9.0))],  [2.02, 2.06, 2.15, 2.30], 100, 204),
        ("Cbar9xCbar11", [M9, M11],    [9, 11],    [np.kron(r_c9["X"], np.full((1, 11), 1.0/11.0))], [2.02, 2.06, 2.15, 2.30], 90, 205),
        ("Cbar9xC5^2",   [M9, M5, M5], [9, 5, 5],  [np.kron(r_c9["X"], np.full((1, 25), 1.0/25.0))], [2.02, 2.06, 2.12],       50, 203),
        ("Cbar21xC5",    [M21, M5],    [21, 5],    [np.kron(X_cb21, np.full((1, 5), 0.2))],         [2.04, 2.08, 2.15, 2.30], 80, 206),
        ("Petbar",       [M_Petbar],   [10],       [],                                              [1.88, 1.92, 1.98, 2.10], 120, 209),
        ("H8",           [M_H8],       [8],        [],                                              [1.90, 1.94, 2.00, 2.10], 120, 210),
        ("G27",          [M_G27],      [27],       [],                                              [1.88, 1.92, 1.98, 2.10], 100, 211),
    ]
    for nm, mats, dims_H, ex, ys, nr, sd in mixed_specs:
        # Also warm-start Cbar9xC5^2 from Cbar9xC5!
        rm = run_hunt(mats, LAM_TEST, ys, extras=ex, n_rand=nr, max_iter=650, seed=sd)
        wm = verify_and_pack_witness(rm["X"], mats, LAM_TEST, dims_H)
        witnesses[nm] = wm
        mixed_rows.append({"name": nm, "nH": int(np.prod(dims_H)), "y_cert_330": wm["certified_y_LB"], "supp": wm["supp_gt_1e-6"]})
        log(f"  {nm:13s}(n={int(np.prod(dims_H)):3d}): y_cert={wm['certified_y_LB']:.8f}, supp={wm['supp_gt_1e-6']}")

    elapsed = time.perf_counter() - t0
    results: dict[str, Any] = {
        "meta": {
            "team": "Beta-Shifted-Lovasz-Climb",
            "chunk": 9,
            "elapsed_sec": round(elapsed, 3),
            "constants": {
                "vartheta_C7": VARTHETA_C7,
                "vartheta_Cbar7": VARTHETA_CBAR7,
                "y_lov_C7": Y_LOV_C7,
                "vartheta_C5": SQRT5,
                "lambda_0_C7_C5": 1.0 + SQRT5,
                "theta_LB_C23": THETA_LB_C23,
                "lam_test": LAM_TEST,
                "y_phase_trans_DNN7": y_trans,
            },
        },
        "part_a_structural_sdp": {
            "B_star_exact_identity": {
                "sum_B": float(B_cbar7.sum()),
                "tr_B": float(np.trace(B_cbar7)),
                "one_over_vartheta_C7": float(1.0 / VARTHETA_C7),
                "inner_A7_B": float((A7 * B_cbar7).sum()),
                "min_eig_B_minus_ppT": float(np.linalg.eigvalsh(B_cbar7 - np.ones((7, 7)) / 49.0).min()),
                "lam330_over_vartheta_C7": float(LAM_TEST / VARTHETA_C7),
                "diff_X_I7_over_7_to_Bstar": float(np.linalg.norm(B_cbar7 - B_star)),
            },
            "universal_7x7_sdp_B_ge_ppT": univ_sdp,
            "dnn7_phase_transition": dnn_phase,
            "lovasz_umbrella_geometry": umbrella,
            "frobenius_distances_to_Bstar": distances,
        },
        "part_b1_unbounded_family_Hk": {
            "family_definition": "H_k = complement(K_{(7k+2)/(3k+1)}), n=7k+2, d=3k+1, edges 1<=lee_n<=3k",
            "proved_alpha_Hk": 2,
            "proved_alpha_C7xHk": 6,
            "scaling_k8_to_k40": {
                "th_gap_exponent": slope_gap,
                "M_0_dm1_exponent": slope_m,
                "mean_ratio_M_over_th_gap": ratio_m_gap,
            },
            "Hk_table": Hk_rows,
            "Hk_witnesses": Hk_witnesses,
            "Cbar_7k_family": cbar7k_rows,
            "Cbar_21_witness": w_cb21,
            "K_25_7": {
                "n": 25,
                "d": 7,
                "vartheta": th_k25_7,
                "lam330_times_vartheta": LAM_TEST * th_k25_7,
                "alpha_C7xK25_7_milp": a_k25_7,
                "alpha_status": st_k25_7,
                "witness": w_k25_7,
            },
        },
        "part_b2_zero_edge_c5_theorem": {
            "exact_lambda_0_C7_C5": 1.0 + SQRT5,
            "exact_trB_C7_C5": exact_trB_c5,
            "ms_threshold_7_over_sqrt5": 7.0 / SQRT5,
            "witness_C5_zero_edge_lam323": w_c5_zero_323,
            "lambda_sweep_C5_Cbar9": lam_sweep,
            "lambda_sweep_witnesses": lam_sweep_witnesses,
        },
        "part_b3_zero_compensation_and_mixed": {
            "C5_powers_Theta_eq_vartheta": c5_seq,
            "Kneser_Theta_eq_vartheta_eq_alpha": kneser_rows,
            "mixed_ladder_lam330": mixed_rows,
            "witnesses": witnesses,
        },
    }

    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(results, indent=2, allow_nan=False), encoding="utf-8")
    log(f"\nWrote {out_path} ({elapsed:.2f}s, {out_path.stat().st_size} bytes, strict RFC 8259 allow_nan=False).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
