#!/usr/bin/env python3
"""r2_p3_w12: Dual certificate extractor & independent eig verifier harness.

STRICT SEPARATION:
  - This driver (script.py) extracts explicit dual matrix blocks Z_i >= 0 and
    unscaled equality/inequality multipliers (y, lam) from actual CLARABEL solves
    of Pod 3's Terwilliger SDPs, saves them to certificates/*.npz, and invokes
    the completely independent, zero-solver module dual_verifier.py.
  - dual_verifier.py imports ZERO solvers (no cvxpy/clarabel/scs/scipy.optimize)
    and ZERO Pod 3 builder scripts.
"""

from __future__ import annotations

import importlib.util
import json
import math
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import clarabel as cl
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
POD3_DIR = HERE.parent
CERT_DIR = HERE / "certificates"
VERIFIER_PATH = HERE / "dual_verifier.py"

sys.path.insert(0, str(HERE))
import dual_verifier as dv  # noqa: E402


def _load_module(mod_name: str, file_path: Path):
    spec = importlib.util.spec_from_file_location(mod_name, str(file_path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load module spec for {file_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _svec_to_sym(v: np.ndarray, m: int, *, correct_sqrt2: bool = True) -> np.ndarray:
    """Convert CLARABEL upper-triangular column-major svec vector to (m, m) symmetric matrix."""
    M = np.zeros((m, m), dtype=np.float64)
    inv_s2 = (1.0 / math.sqrt(2.0)) if correct_sqrt2 else 1.0
    k = 0
    for col in range(m):
        for row in range(col + 1):
            if row == col:
                M[row, col] = v[k]
            else:
                val = v[k] * inv_s2
                M[row, col] = val
                M[col, row] = val
            k += 1
    return M


def solve_and_extract_clarabel(
    *,
    name: str,
    sense: str,
    c: np.ndarray,
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    A_ub: np.ndarray,
    b_ub: np.ndarray,
    psd_F: list[np.ndarray],
    psd_C: list[np.ndarray | None] | None = None,
    block_dims: list[int],
    normalize_rows: bool = True,
    tol_gap: float = 1e-10,
    tol_feas: float = 1e-10,
    max_iter: int = 250,
    correct_svec_sqrt2: bool = True,
) -> dict[str, Any]:
    """Solve block SDP via CLARABEL and extract UNSCALED (y_eq, lam_ub, Z_blocks, x_primal).

    Handles both sense='max' and sense='min' with exact Lagrangian matching dual_verifier.py:
      max c^T x s.t. A_eq x = b_eq, A_ub x <= b_ub, C_i + B_i(x) >= 0
      min c^T x s.t. A_eq x = b_eq, A_ub x <= b_ub, C_i + B_i(x) >= 0
    """
    t0 = time.perf_counter()
    c = np.asarray(c, dtype=np.float64)
    n_vars = c.shape[0]
    A_eq = np.asarray(A_eq, dtype=np.float64).reshape((-1, n_vars))
    b_eq = np.asarray(b_eq, dtype=np.float64).reshape((A_eq.shape[0],))
    A_ub = np.asarray(A_ub, dtype=np.float64).reshape((-1, n_vars))
    b_ub = np.asarray(b_ub, dtype=np.float64).reshape((A_ub.shape[0],))
    K = len(psd_F)
    if psd_C is None:
        psd_C = [None] * K

    q = -c.copy() if sense == "max" else c.copy()

    if normalize_rows and A_eq.shape[0] > 0:
        enrm = np.maximum(np.linalg.norm(A_eq, axis=1), 1e-12)
        A_eq_s = A_eq / enrm[:, None]
        b_eq_s = b_eq / enrm
    else:
        enrm = np.ones(A_eq.shape[0], dtype=np.float64)
        A_eq_s, b_eq_s = A_eq, b_eq

    if normalize_rows and A_ub.shape[0] > 0:
        unrm = np.maximum(np.linalg.norm(A_ub, axis=1), 1e-12)
        A_ub_s = A_ub / unrm[:, None]
        b_ub_s = b_ub / unrm
    else:
        unrm = np.ones(A_ub.shape[0], dtype=np.float64)
        A_ub_s, b_ub_s = A_ub, b_ub

    rows_list: list[sp.csc_matrix] = []
    b_list: list[np.ndarray] = []
    cones: list[Any] = []

    if A_eq_s.shape[0] > 0:
        rows_list.append(sp.csc_matrix(A_eq_s))
        b_list.append(b_eq_s)
        cones.append(cl.ZeroConeT(A_eq_s.shape[0]))
    if A_ub_s.shape[0] > 0:
        rows_list.append(sp.csc_matrix(A_ub_s))
        b_list.append(b_ub_s)
        cones.append(cl.NonnegativeConeT(A_ub_s.shape[0]))

    s2 = math.sqrt(2.0)
    active_idx: list[int] = []
    active_dims: list[int] = []
    for i, (F, Ci, m) in enumerate(zip(psd_F, psd_C, block_dims)):
        if m == 0:
            continue
        active_idx.append(i)
        active_dims.append(m)
        sz = m * (m + 1) // 2
        S = np.zeros((sz, n_vars), dtype=np.float64)
        bc = np.zeros(sz, dtype=np.float64)
        k = 0
        for col in range(m):
            for row in range(col + 1):
                flat_idx = row * m + col
                scale = 1.0 if row == col else s2
                S[k, :] = -scale * F[flat_idx, :]
                if Ci is not None:
                    bc[k] = scale * float(Ci[row, col])
                k += 1
        rows_list.append(sp.csc_matrix(S))
        b_list.append(bc)
        cones.append(cl.PSDTriangleConeT(m))

    A_conic = sp.vstack(rows_list, format="csc")
    b_conic = np.concatenate(b_list)
    P_zero = sp.csc_matrix((n_vars, n_vars))

    settings = cl.DefaultSettings()
    settings.tol_gap_abs = tol_gap
    settings.tol_gap_rel = tol_gap
    settings.tol_feas = tol_feas
    settings.max_iter = max_iter
    settings.verbose = False

    solver = cl.DefaultSolver(P_zero, q, A_conic, b_conic, cones, settings)
    sol = solver.solve()
    raw_status = str(sol.status)
    solve_s = time.perf_counter() - t0

    x = np.asarray(sol.x, dtype=np.float64)
    z = np.asarray(sol.z, dtype=np.float64)
    n_eq = A_eq.shape[0]
    n_ub = A_ub.shape[0]

    # Unscale multipliers back to ORIGINAL unnormalized problem coordinates!
    # For sense="max": CLARABEL gives A_eq_s^T z_eq + A_ub_s^T z_ub - sum B_i^*(Z_i) - c = 0
    #   => y_eq = z_eq / enrm, lam_ub = z_ub / unrm >= 0, Z_i >= 0
    # For sense="min": CLARABEL gives A_eq_s^T z_eq + A_ub_s^T z_ub - sum B_i^*(Z_i) + c = 0
    #   => y_eq = -z_eq / enrm, lam_ub = z_ub / unrm >= 0, Z_i >= 0
    z_eq_raw = z[:n_eq] if n_eq > 0 else np.zeros(0, dtype=np.float64)
    z_ub_raw = z[n_eq:n_eq + n_ub] if n_ub > 0 else np.zeros(0, dtype=np.float64)
    if sense == "max":
        y_eq = z_eq_raw / enrm
        lam_ub = z_ub_raw / unrm
    else:
        y_eq = -z_eq_raw / enrm
        lam_ub = z_ub_raw / unrm

    offset = n_eq + n_ub
    Z_blocks: list[np.ndarray] = [np.zeros((m, m), dtype=np.float64) for m in block_dims]
    for i, m in zip(active_idx, active_dims):
        sz = m * (m + 1) // 2
        zv = z[offset:offset + sz]
        offset += sz
        Z_blocks[i] = _svec_to_sym(zv, m, correct_sqrt2=correct_svec_sqrt2)

    return {
        "name": name,
        "sense": sense,
        "raw_status": raw_status,
        "iterations": int(sol.iterations),
        "solve_time_s": round(solve_s, 4),
        "conic_nnz": int(A_conic.nnz),
        "n_vars": int(n_vars),
        "n_eq": int(n_eq),
        "n_ub": int(n_ub),
        "psd_dims": active_dims,
        "c": c,
        "A_eq": A_eq,
        "b_eq": b_eq,
        "A_ub": A_ub,
        "b_ub": b_ub,
        "psd_F": psd_F,
        "psd_C": psd_C,
        "Z_blocks": Z_blocks,
        "y_eq": y_eq,
        "lam_ub": lam_ub,
        "x_primal": x,
    }


def _compact_report(rep: dict[str, Any]) -> dict[str, Any]:
    """Strip per-block lists only when huge, keeping worst-case + summary stats clean."""
    out = dict(rep)
    blocks = out.pop("blocks", [])
    out["block_min_eigs"] = [round(b["min_eig"], 16) if "min_eig" in b else None for b in blocks]
    out["block_min_eigs_sp"] = [round(b["min_eig_sp_dsyevr"], 16) if "min_eig_sp_dsyevr" in b else None for b in blocks]
    out["block_max_eigs"] = [round(b["max_eig"], 8) if "max_eig" in b else None for b in blocks]
    out["block_all_chol_shifted_pd"] = all(b.get("cholesky_shifted_pd", False) for b in blocks)
    out["block_n_strict_pd"] = sum(1 for b in blocks if b.get("cholesky_strict_pd", False))
    out["block_worst_gershgorin_min"] = min((b.get("gershgorin_min", 0.0) for b in blocks), default=0.0)
    return out


# ---------------------------------------------------------------------------
# Part B: Synthetic adversarial test suite (14 tests)
# ---------------------------------------------------------------------------
def _make_analytic_max_sdp() -> dict[str, Any]:
    """Analytic 2-var 2x2 SDP:
        max x0 + x1
        s.t. x0 + x1 = 2   (wait: make it non-trivial!)
        max 2 x0 + x1
        s.t. x0 + x1 = 1,  x0 <= 0.8,  [[1 - x0, x1], [x1, 1 + x0]] >= 0
    Let's pick an even cleaner exact analytic SDP:
        max x0
        s.t. x0 <= 2,  x1 = 1,  [[x1, x0], [x0, x1]] >= 0
    Exact opt: x* = (1, 1), p* = 1.
    Dual: y_eq = 0, lam_ub = 0, Z = [[1/2, -1/2], [-1/2, 1/2]] >= 0 (eigs 0, 1).
    Wait: B_0 = [[0,1],[1,0]], <B_0, Z> = -1 => c0 - y0*0 - lam*1 + (-1) = 1 - 1 = 0!
          B_1 = [[1,0],[0,1]], <B_1, Z> = 1  => c1 - y_eq*1 + 1 = 0 => y_eq = 1!
          Dual obj = b_eq * y_eq = 1 * 1 = 1 = p*!
    """
    c = np.array([1.0, 0.0])
    A_eq = np.array([[0.0, 1.0]])
    b_eq = np.array([1.0])
    A_ub = np.array([[1.0, 0.0]])
    b_ub = np.array([2.0])
    B0 = np.array([[0.0, 1.0], [1.0, 0.0]])
    B1 = np.array([[1.0, 0.0], [0.0, 1.0]])
    F = np.column_stack([B0.reshape(4), B1.reshape(4)])
    Z = np.array([[0.5, -0.5], [-0.5, 0.5]])
    return {
        "sense": "max",
        "c": c,
        "A_eq": A_eq,
        "b_eq": b_eq,
        "A_ub": A_ub,
        "b_ub": b_ub,
        "psd_F": [F],
        "psd_C": [None],
        "Z_blocks": [Z],
        "y_eq": np.array([1.0]),
        "lam_ub": np.array([0.0]),
        "x_primal": np.array([1.0, 1.0]),
    }


def _make_analytic_min_sdp_with_affine() -> dict[str, Any]:
    """Analytic 1-var 2x2 affine MIN SDP:
        min x0
        s.t. [[x0, 1], [1, x0]] >= 0  (Wait: C_0 = [[0, 1], [1, 0]], B_0 = I_2)
    Exact opt: x0* = 1, p* = 1.
    Dual (sense='min'):
      r_stat = c0 - <B_0, Z> = 1 - Tr(Z) = 0 => Tr(Z) = 1.
      Z = [[0.5, -0.5], [-0.5, 0.5]] >= 0.
      d_obj = -<C_0, Z> = -(-1) = 1 = p*!
    """
    c = np.array([1.0])
    A_eq = np.zeros((0, 1))
    b_eq = np.zeros(0)
    A_ub = np.zeros((0, 1))
    b_ub = np.zeros(0)
    C0 = np.array([[0.0, 1.0], [1.0, 0.0]])
    B0 = np.eye(2)
    F = B0.reshape(4, 1)
    Z = np.array([[0.5, -0.5], [-0.5, 0.5]])
    return {
        "sense": "min",
        "c": c,
        "A_eq": A_eq,
        "b_eq": b_eq,
        "A_ub": A_ub,
        "b_ub": b_ub,
        "psd_F": [F],
        "psd_C": [C0],
        "Z_blocks": [Z],
        "y_eq": np.zeros(0),
        "lam_ub": np.zeros(0),
        "x_primal": np.array([1.0]),
    }


def run_synthetic_tests() -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []

    def check(test_id: str, expect_pass: bool, rep: dict[str, Any], must_contain: str | None = None) -> None:
        ok = (rep["verified"] == expect_pass)
        if must_contain is not None and not expect_pass:
            ok = ok and any(must_contain in r for r in rep["failure_reasons"])
        results.append({
            "test_id": test_id,
            "expected_pass": expect_pass,
            "actual_pass": rep["verified"],
            "ok": ok,
            "worst_dual_eig": rep["worst_dual_eig"],
            "stat_linf": rep["dual_stationarity_linf"],
            "gap": rep["primal"]["primal_dual_gap"] if rep["primal"] else None,
            "failure_reasons": rep["failure_reasons"],
        })
        assert ok, f"Synthetic test {test_id} FAILED: expected={expect_pass}, got={rep['verified']}, reasons={rep['failure_reasons']}"

    # 1. Exact analytic max-SDP (pass)
    base = _make_analytic_max_sdp()
    check("01_analytic_max_valid", True, dv.verify_dual_certificate(name="01", **base))

    # 2. Exact analytic min-SDP with affine C_0 != 0 (pass)
    mbase = _make_analytic_min_sdp_with_affine()
    check("02_analytic_min_affine_valid", True, dv.verify_dual_certificate(name="02", **mbase))

    # 3. Exact analytic max-SDP with nonzero affine C_0 and active inequality (pass)
    rng = np.random.default_rng(20261220)
    n, m = 5, 4
    c_r = rng.normal(size=n)
    # Build feasible bounded random SDP via CLARABEL
    A_eq_r = rng.normal(size=(2, n))
    x_feas = rng.normal(size=n)
    b_eq_r = A_eq_r @ x_feas
    A_ub_r = np.vstack([np.eye(n), -np.eye(n)])
    b_ub_r = np.concatenate([np.full(n, 3.0), np.full(n, 3.0)])
    # PSD block: C_0 = 2 I - B(x_feas) so strictly feasible!
    Bs = [0.5 * (M + M.T) for M in rng.normal(size=(n, m, m))]
    F_r = np.column_stack([B.reshape(m * m) for B in Bs])
    C_r = 2.5 * np.eye(m) - sum(x_feas[j] * Bs[j] for j in range(n))
    sol_ok = solve_and_extract_clarabel(
        name="03_random_clarabel_max",
        sense="max", c=c_r, A_eq=A_eq_r, b_eq=b_eq_r, A_ub=A_ub_r, b_ub=b_ub_r,
        psd_F=[F_r], psd_C=[C_r], block_dims=[m], correct_svec_sqrt2=True,
    )
    check(
        "03_random_clarabel_max_valid", True,
        dv.verify_dual_certificate(
            name="03", sense="max", c=c_r, A_eq=A_eq_r, b_eq=b_eq_r, A_ub=A_ub_r, b_ub=b_ub_r,
            psd_F=[F_r], psd_C=[C_r], Z_blocks=sol_ok["Z_blocks"],
            y_eq=sol_ok["y_eq"], lam_ub=sol_ok["lam_ub"], x_primal=sol_ok["x_primal"],
        ),
    )

    # 4. Random CLARABEL MIN SDP with affine C_0 != 0 (pass)
    sol_min = solve_and_extract_clarabel(
        name="04_random_clarabel_min",
        sense="min", c=c_r, A_eq=A_eq_r, b_eq=b_eq_r, A_ub=A_ub_r, b_ub=b_ub_r,
        psd_F=[F_r], psd_C=[C_r], block_dims=[m], correct_svec_sqrt2=True,
    )
    check(
        "04_random_clarabel_min_valid", True,
        dv.verify_dual_certificate(
            name="04", sense="min", c=c_r, A_eq=A_eq_r, b_eq=b_eq_r, A_ub=A_ub_r, b_ub=b_ub_r,
            psd_F=[F_r], psd_C=[C_r], Z_blocks=sol_min["Z_blocks"],
            y_eq=sol_min["y_eq"], lam_ub=sol_min["lam_ub"], x_primal=sol_min["x_primal"],
        ),
    )

    # 5. Wrong svec off-diagonal scaling (1.0 instead of 1/sqrt(2)) -> MUST REJECT
    sol_bad_svec = solve_and_extract_clarabel(
        name="05_wrong_svec",
        sense="max", c=c_r, A_eq=A_eq_r, b_eq=b_eq_r, A_ub=A_ub_r, b_ub=b_ub_r,
        psd_F=[F_r], psd_C=[C_r], block_dims=[m], correct_svec_sqrt2=False,
    )
    check(
        "05_wrong_svec_rejected", False,
        dv.verify_dual_certificate(
            name="05", sense="max", c=c_r, A_eq=A_eq_r, b_eq=b_eq_r, A_ub=A_ub_r, b_ub=b_ub_r,
            psd_F=[F_r], psd_C=[C_r], Z_blocks=sol_bad_svec["Z_blocks"],
            y_eq=sol_bad_svec["y_eq"], lam_ub=sol_bad_svec["lam_ub"], x_primal=sol_bad_svec["x_primal"],
        ),
        must_contain="dual_stationarity",
    )

    # 6. Negative dual eig -2e-10 (just past -1e-10 threshold) -> MUST REJECT
    d6 = _make_analytic_max_sdp()
    d6["Z_blocks"] = [d6["Z_blocks"][0] - 2.0e-10 * np.eye(2)]
    check("06_min_eig_minus_2e10_rejected", False, dv.verify_dual_certificate(name="06", **d6), must_contain="min_eig")

    # 7. p6_w03 SCS fake-optimal dual eig -1.742e-9 -> MUST REJECT
    d7 = _make_analytic_max_sdp()
    d7["Z_blocks"] = [d7["Z_blocks"][0] - 1.742e-9 * np.eye(2)]
    check("07_p6w03_scs_fake_opt_rejected", False, dv.verify_dual_certificate(name="07", **d7), must_contain="min_eig")

    # 8. Acceptable floating-point eig noise -5e-11 (above -1e-10) -> PASS
    d8 = _make_analytic_max_sdp()
    d8["Z_blocks"] = [d8["Z_blocks"][0] - 5.0e-11 * np.eye(2)]
    check("08_min_eig_minus_5e11_accepted", True, dv.verify_dual_certificate(name="08", **d8))

    # 9. Asymmetric dual matrix Z_i (skew 1e-8) -> MUST REJECT
    d9 = _make_analytic_max_sdp()
    Z9 = d9["Z_blocks"][0].copy()
    Z9[0, 1] += 1.0e-8
    d9["Z_blocks"] = [Z9]
    check("09_asymmetric_Z_rejected", False, dv.verify_dual_certificate(name="09", **d9), must_contain="asym")

    # 10. Perturbed equality multiplier y (+1e-6) -> MUST REJECT
    d10 = _make_analytic_max_sdp()
    d10["y_eq"] = d10["y_eq"] + 1.0e-6
    check("10_perturbed_y_rejected", False, dv.verify_dual_certificate(name="10", **d10), must_contain="dual_stationarity")

    # 11. Sign-flipped equality multiplier y -> -y -> MUST REJECT
    d11 = _make_analytic_max_sdp()
    d11["y_eq"] = -d11["y_eq"]
    check("11_sign_flipped_y_rejected", False, dv.verify_dual_certificate(name="11", **d11), must_contain="dual_stationarity")

    # 12. Negative inequality multiplier lam = -1e-7 -> MUST REJECT
    d12 = _make_analytic_max_sdp()
    d12["lam_ub"] = np.array([-1.0e-7])
    check("12_negative_lam_rejected", False, dv.verify_dual_certificate(name="12", **d12), must_contain="lam_negative")

    # 13. Suboptimal feasible primal x (gap = 5e-7 > 1e-8) -> MUST REJECT
    d13 = _make_analytic_max_sdp()
    d13["x_primal"] = np.array([1.0 - 5.0e-7, 1.0])
    check("13_gap_5e7_rejected", False, dv.verify_dual_certificate(name="13", **d13), must_contain="duality_gap")

    # 14. Scale-disparity trap (1e-6 scaled row hiding 1e-4 unscaled violation, mimicking p6_w03) -> MUST REJECT
    d14 = _make_analytic_max_sdp()
    d14["A_eq"] = 1.0e-6 * d14["A_eq"]
    d14["b_eq"] = 1.0e-6 * d14["b_eq"]
    # Dual y_eq is 1e6 for exact optimality; perturb by 1e2 so scaled residual looks 1e-4, gap = 1e-4!
    d14["y_eq"] = np.array([1.0e6 + 1.0e2])
    rep14 = dv.verify_dual_certificate(name="14", **d14)
    check("14_scale_disparity_trap_rejected", False, rep14, must_contain="duality_gap")
    assert rep14["dual_cancellation_ratio"] >= 1e5 or rep14["max_scale_ratio"] >= 1e5 or rep14["failure_reasons"]

    return results


# ---------------------------------------------------------------------------
# Part C1: Real Pod 3 d=4 C_5^{boxtimes 4} Terwilliger SDP dual extraction
# ---------------------------------------------------------------------------
def _build_w06_reduced_problem(
    w06: Any,
    blocks: list[dict[str, Any]],
    B2: list[np.ndarray],
    B3: list[np.ndarray],
    orb: dict[str, Any],
    lin: dict[str, Any],
    *,
    mode: str,
    sigma_val: float,
    enforce_b0_zero: bool,
    enforce_edge_zero: bool,
    enforce_boolean: bool,
    include_m0bar: bool = False,
) -> dict[str, Any]:
    """Reproduce r2_p3_w06's exact unscaled (c_red, A_eq, b_eq, A_ub, b_ub, psd_mats, psd_dims, T)."""
    n2 = len(orb["o2_list"])
    n3 = len(orb["o3_list"])
    n_tot = n2 + n3
    c_val = sigma_val / w06.N
    i0 = int(np.nonzero(orb["o2_is_zero"])[0][0])

    eq_A: list[np.ndarray] = []
    eq_b: list[float] = []

    def add_eq(r2: np.ndarray, r3: np.ndarray, rhs: float) -> None:
        eq_A.append(np.concatenate([r2, r3]))
        eq_b.append(rhs)

    if mode == "phi4":
        add_eq(lin["sum_m2_row"], np.zeros(n3), sigma_val)
    elif mode == "vartheta3":
        r0 = np.zeros(n2); r0[i0] = 1.0
        add_eq(r0, np.zeros(n3), 1.0)
    else:
        raise ValueError(mode)

    if enforce_b0_zero:
        for r in lin["b0_P2"]:
            add_eq(r, np.zeros(n3), 0.0)

    scale_sig = sigma_val / w06.SIGMA
    for r2, r3 in lin["sum_m3_rows"]:
        add_eq(r2 * scale_sig, r3, 0.0)

    zero_mask = np.zeros(n_tot, dtype=bool)
    if enforce_edge_zero:
        for idx in np.nonzero(orb["o2_is_edge"])[0]:
            r2 = np.zeros(n2); r2[idx] = 1.0
            add_eq(r2, np.zeros(n3), 0.0)
            zero_mask[idx] = True
        for idx in np.nonzero(orb["o3_has_edge"])[0]:
            r3 = np.zeros(n3); r3[idx] = 1.0
            add_eq(np.zeros(n2), r3, 0.0)
            zero_mask[n2 + idx] = True

    if enforce_boolean:
        for idx, o2i in zip(np.nonzero(orb["o3_is_diag"])[0], orb["o3_diag_o2"][orb["o3_is_diag"]]):
            r2 = np.zeros(n2); r2[o2i] = -1.0
            r3 = np.zeros(n3); r3[idx] = 1.0
            add_eq(r2, r3, 0.0)

    A_eq_full = np.array(eq_A, dtype=np.float64)
    b_eq_full = np.array(eq_b, dtype=np.float64)

    ub_A: list[np.ndarray] = []
    ub_b: list[float] = []

    def add_ub(r2: np.ndarray, r3: np.ndarray, rhs: float) -> None:
        ub_A.append(np.concatenate([r2, r3]))
        ub_b.append(rhs)

    for i in range(n2):
        r2 = np.zeros(n2); r2[i] = -1.0
        add_ub(r2, np.zeros(n3), 0.0)
        r2u = np.zeros(n2); r2u[i] = 1.0
        add_ub(r2u, np.zeros(n3), 1.0)
    for i in range(n3):
        r3 = np.zeros(n3); r3[i] = -1.0
        add_ub(np.zeros(n2), r3, 0.0)
    for r2 in lin["c2_mat"]:
        add_ub(r2, np.zeros(n3), 1.0)
        if mode == "phi4":
            add_ub(-r2, np.zeros(n3), -(17.0 - 1.0 / c_val))
    if not include_m0bar:
        for r in lin["P2_all"]:
            add_ub(-r, np.zeros(n3), 0.0)

    A_ub_full = np.array(ub_A, dtype=np.float64)
    b_ub_full = np.array(ub_b, dtype=np.float64)

    sub_map = np.arange(n_tot, dtype=np.int32)
    if enforce_edge_zero:
        sub_map[zero_mask] = -1
    if enforce_boolean:
        for idx, o2i in zip(np.nonzero(orb["o3_is_diag"])[0], orb["o3_diag_o2"][orb["o3_is_diag"]]):
            sub_map[n2 + idx] = sub_map[o2i]
    kept_orig = sorted({int(v) for v in sub_map if v >= 0})
    orig_to_red = {orig: i for i, orig in enumerate(kept_orig)}
    n_red = len(kept_orig)
    T = np.zeros((n_tot, n_red), dtype=np.float64)
    for orig, target in enumerate(sub_map):
        if target >= 0:
            T[orig, orig_to_red[int(target)]] = 1.0

    A_eq_red0 = A_eq_full @ T
    nz_eq = np.max(np.abs(A_eq_red0), axis=1) > 1e-13
    A_eq_pruned, b_eq_pruned = w06._prune_eq_rows(A_eq_red0[nz_eq], b_eq_full[nz_eq])

    A_ub_red0 = A_ub_full @ T
    ub_dedup: dict[tuple[float, ...], tuple[np.ndarray, float]] = {}
    for row, rhs in zip(A_ub_red0, b_ub_full):
        if float(np.max(np.abs(row))) < 1e-13:
            if rhs < -1e-12:
                ub_dedup[(0.0,) * n_red] = (row, float(rhs))
            continue
        key = tuple(round(float(v), 12) for v in row)
        if key not in ub_dedup or rhs < ub_dedup[key][1]:
            ub_dedup[key] = (row, float(rhs))
    A_ub_pruned = np.array([v[0] for v in ub_dedup.values()], dtype=np.float64)
    b_ub_pruned = np.array([v[1] for v in ub_dedup.values()], dtype=np.float64)

    if mode == "phi4":
        c_full = np.zeros(n_tot, dtype=np.float64)
        c_full[i0] = 1.0
    else:
        c_full = np.concatenate([lin["sum_m2_row"], np.zeros(n3)])
    c_red = T.T @ c_full

    psd_mats: list[np.ndarray] = []
    psd_dims: list[int] = []
    for b, b2, b3 in zip(blocks, B2, B3):
        m = b["mult"]
        Fs = [np.hstack([np.zeros((m * m, n2)), b3.reshape(n3, m * m).T]) @ T]
        if include_m0bar:
            Fs.append(np.hstack([b2.reshape(n2, m * m).T, -b3.reshape(n3, m * m).T]) @ T)
        for F in Fs:
            U = w06._active_subspace_basis(F, m)
            r = U.shape[1]
            if r == 0:
                continue
            mats = F.reshape(m, m, n_red)
            comp = np.einsum("ai,abj,bk->ikj", U, mats, U).reshape(r * r, n_red)
            psd_mats.append(comp)
            psd_dims.append(r)

    return {
        "c": c_red,
        "A_eq": A_eq_pruned,
        "b_eq": b_eq_pruned,
        "A_ub": A_ub_pruned,
        "b_ub": b_ub_pruned,
        "A_eq_full": A_eq_full,
        "b_eq_full": b_eq_full,
        "A_ub_full": A_ub_full,
        "b_ub_full": b_ub_full,
        "T": T,
        "psd_F": psd_mats,
        "psd_dims": psd_dims,
    }


def extract_c5_d4_certificates() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    w06 = _load_module("pod3_w06_src", POD3_DIR / "r2_p3_w06" / "script.py")
    verts, verts_idx = w06.build_vertices()
    orb = w06.build_orbits(verts)
    blocks = w06.build_b4_blocks()
    B2, B3 = w06.precompute_block_basis(blocks, orb)
    lin = w06.build_linear_constraints(verts, verts_idx, orb)

    configs = [
        ("c5_d4_boolean_phi4", dict(mode="phi4", sigma_val=w06.SIGMA, enforce_b0_zero=True, enforce_edge_zero=True, enforce_boolean=True)),
        ("c5_d4_fractional_phi4", dict(mode="phi4", sigma_val=w06.SIGMA, enforce_b0_zero=True, enforce_edge_zero=False, enforce_boolean=False)),
        ("c5_d4_vartheta3_size", dict(mode="vartheta3", sigma_val=w06.SIGMA, enforce_b0_zero=False, enforce_edge_zero=True, enforce_boolean=True)),
    ]

    reports: list[dict[str, Any]] = []
    mutation_tests: list[dict[str, Any]] = []

    for name, kw in configs:
        prob = _build_w06_reduced_problem(w06, blocks, B2, B3, orb, lin, **kw)
        ext = solve_and_extract_clarabel(
            name=name,
            sense="max",
            c=prob["c"],
            A_eq=prob["A_eq"],
            b_eq=prob["b_eq"],
            A_ub=prob["A_ub"],
            b_ub=prob["b_ub"],
            psd_F=prob["psd_F"],
            psd_C=[None] * len(prob["psd_F"]),
            block_dims=prob["psd_dims"],
            normalize_rows=True,
            tol_gap=1e-10,
            tol_feas=1e-10,
            max_iter=250,
        )
        # Save explicit dual certificate bundle (.npz)
        cert_path = CERT_DIR / f"{name}.npz"
        dv.save_certificate_npz(
            cert_path,
            sense="max",
            name=name,
            c=ext["c"],
            A_eq=ext["A_eq"],
            b_eq=ext["b_eq"],
            A_ub=ext["A_ub"],
            b_ub=ext["b_ub"],
            psd_F=ext["psd_F"],
            psd_C=ext["psd_C"],
            Z_blocks=ext["Z_blocks"],
            y_eq=ext["y_eq"],
            lam_ub=ext["lam_ub"],
            x_primal=ext["x_primal"],
            metadata={
                "source_problem": f"r2_p3_w06:{name}",
                "graph": "C_5^4",
                "d": 4,
                "clarabel_raw_status": ext["raw_status"],
                "iterations": ext["iterations"],
                "solve_time_s": ext["solve_time_s"],
                "conic_nnz": ext["conic_nnz"],
            },
        )
        # Independently verify via ZERO-SOLVER dual_verifier.py!
        rep = dv.verify_dual_certificate(
            name=name,
            sense="max",
            c=ext["c"],
            A_eq=ext["A_eq"],
            b_eq=ext["b_eq"],
            A_ub=ext["A_ub"],
            b_ub=ext["b_ub"],
            psd_F=ext["psd_F"],
            psd_C=ext["psd_C"],
            Z_blocks=ext["Z_blocks"],
            y_eq=ext["y_eq"],
            lam_ub=ext["lam_ub"],
            x_primal=ext["x_primal"],
            min_dual_eig_tol=-1e-10,
            gap_tol=1e-8,
            stat_tol=1e-8,
        )
        # Also verify primal against FULL unpruned constraints!
        y_full = prob["T"] @ ext["x_primal"]
        full_eq_res = float(np.max(np.abs(prob["A_eq_full"] @ y_full - prob["b_eq_full"])))
        full_ub_viol = float(max(0.0, float(np.max(prob["A_ub_full"] @ y_full - prob["b_ub_full"]))))

        comp = _compact_report(rep)
        comp.update({
            "source_problem": f"r2_p3_w06:{name}",
            "graph": "C_5^4",
            "d": 4,
            "clarabel_raw_status": ext["raw_status"],
            "iterations": ext["iterations"],
            "solve_time_s": ext["solve_time_s"],
            "conic_nnz": ext["conic_nnz"],
            "full_unpruned_eq_residual": full_eq_res,
            "full_unpruned_ub_violation": full_ub_viol,
            "cert_file": f"certificates/{name}.npz",
            "cert_size_bytes": cert_path.stat().st_size,
        })
        reports.append(comp)

        # On c5_d4_vartheta3_size, also run real-certificate adversarial mutation checks + CLI test!
        if name == "c5_d4_vartheta3_size":
            # Mutation A: perturb largest block min eig to -2e-10
            Z_mut = [Z.copy() for Z in ext["Z_blocks"]]
            Z_mut[0] -= 2.0e-10 * np.eye(Z_mut[0].shape[0])
            # Shift so min_eig definitely < -1e-10
            w_min = float(np.linalg.eigvalsh(0.5 * (Z_mut[0] + Z_mut[0].T))[0])
            if w_min >= -1e-10:
                Z_mut[0] -= (w_min + 2.0e-10) * np.eye(Z_mut[0].shape[0])
            rm = dv.verify_dual_certificate(
                name=f"{name}_mut_eig", sense="max",
                c=ext["c"], A_eq=ext["A_eq"], b_eq=ext["b_eq"], A_ub=ext["A_ub"], b_ub=ext["b_ub"],
                psd_F=ext["psd_F"], psd_C=ext["psd_C"], Z_blocks=Z_mut,
                y_eq=ext["y_eq"], lam_ub=ext["lam_ub"], x_primal=ext["x_primal"],
            )
            assert not rm["verified"]
            mutation_tests.append({
                "test_id": "real_d4_c5_mutated_neg_eig",
                "rejected": not rm["verified"],
                "worst_dual_eig": rm["worst_dual_eig"],
                "failure_reasons": rm["failure_reasons"],
            })

            # Mutation B: drop 1/sqrt(2) svec factor on real extraction
            ext_bad = solve_and_extract_clarabel(
                name=f"{name}_bad_svec", sense="max",
                c=prob["c"], A_eq=prob["A_eq"], b_eq=prob["b_eq"], A_ub=prob["A_ub"], b_ub=prob["b_ub"],
                psd_F=prob["psd_F"], psd_C=[None] * len(prob["psd_F"]), block_dims=prob["psd_dims"],
                normalize_rows=True, tol_gap=1e-10, tol_feas=1e-10, correct_svec_sqrt2=False,
            )
            rb = dv.verify_dual_certificate(
                name=f"{name}_bad_svec", sense="max",
                c=ext_bad["c"], A_eq=ext_bad["A_eq"], b_eq=ext_bad["b_eq"], A_ub=ext_bad["A_ub"], b_ub=ext_bad["b_ub"],
                psd_F=ext_bad["psd_F"], psd_C=ext_bad["psd_C"], Z_blocks=ext_bad["Z_blocks"],
                y_eq=ext_bad["y_eq"], lam_ub=ext_bad["lam_ub"], x_primal=ext_bad["x_primal"],
            )
            assert not rb["verified"]
            mutation_tests.append({
                "test_id": "real_d4_c5_wrong_svec_factor",
                "rejected": not rb["verified"],
                "stat_linf": rb["dual_stationarity_linf"],
                "failure_reasons": rb["failure_reasons"],
            })

            # Mutation C: CLI subprocess check on saved .npz
            cli = subprocess.run(
                [sys.executable, "-B", "-W", "error", str(VERIFIER_PATH), "--cert", str(cert_path)],
                capture_output=True, text=True, check=False,
            )
            mutation_tests.append({
                "test_id": "cli_subprocess_verify_c5_d4_vartheta3",
                "returncode": cli.returncode,
                "passed": cli.returncode == 0,
                "stdout_summary": json.loads(cli.stdout) if cli.stdout.strip() else None,
            })

    return reports, mutation_tests


# ---------------------------------------------------------------------------
# Part C2: Real Pod 3 C_7^{boxtimes 2} and C_7^{boxtimes 3} theta_3 dual extraction
# ---------------------------------------------------------------------------
def extract_c7_theta3_certificates() -> list[dict[str, Any]]:
    w05 = _load_module("pod3_w05_src", POD3_DIR / "r2_p3_w05" / "script.py")
    reports: list[dict[str, Any]] = []

    for d_val in (2, 3):
        geom = w05.build_cycle_power_geometry(7, d_val)
        irreps = w05.build_bd_irreps(d_val)
        m, d, N = geom["m"], geom["d"], geom["N"]
        S0 = geom["S0"]
        nS = len(S0)
        perm_V = geom["perm_V"]
        nG = perm_V.shape[0]
        sub_tab = geom["sub_tab"]
        A = geom["A"]
        orb2_id = geom["orb2_ind_id"]
        orb3_mat = geom["orb3_ind_mat"]
        n2, n3 = geom["n2_ind"], geom["n3_ind"]
        nZ = n2 + n3

        v_to_sidx = np.full(N, -1, dtype=np.int64)
        for i, v in enumerate(S0):
            v_to_sidx[v] = i + 1
        perm_Wp = np.zeros((nG, 1 + nS), dtype=np.int64)
        perm_Wp[:, 0] = 0
        for gi in range(nG):
            perm_Wp[gi, 1:] = v_to_sidx[perm_V[gi, S0]]

        blocks_p = w05.build_wedderburn_blocks(perm_Wp, irreps)
        blocks_m = w05.build_wedderburn_blocks(perm_V, irreps)

        Wp_orb = np.full((1 + nS, 1 + nS), -1, dtype=np.int64)
        Wp_orb[0, 0] = 0
        s_orbs = orb2_id[S0]
        Wp_orb[0, 1:] = s_orbs
        Wp_orb[1:, 0] = s_orbs
        np.fill_diagonal(Wp_orb[1:, 1:], s_orbs)
        sub_S0 = orb3_mat[np.ix_(S0, S0)]
        Wp_orb[1:, 1:] = np.where(sub_S0 >= 0, n2 + sub_S0, Wp_orb[1:, 1:])
        pr, pc = np.nonzero(Wp_orb >= 0)
        projs_p = w05.project_orbit_basis_to_blocks(1 + nS, pr, pc, Wp_orb[pr, pc], nZ, blocks_p)

        mm_r_pos, mm_c_pos, mm_k_pos = [], [], []
        mm_r_neg, mm_c_neg, mm_k_neg = [0], [0], [0]
        for v in range(1, N):
            for r_, c_ in ((0, v), (v, 0), (v, v)):
                mm_r_pos.append(r_); mm_c_pos.append(c_); mm_k_pos.append(0)
            if A[0, v] == 0:
                k2 = int(orb2_id[v])
                for r_, c_ in ((0, v), (v, 0), (v, v)):
                    mm_r_neg.append(r_); mm_c_neg.append(c_); mm_k_neg.append(k2)
        us, vs = np.nonzero(np.triu(1 - A, 1))
        nz_uv = (us > 0) & (vs > 0)
        us, vs = us[nz_uv], vs[nz_uv]
        k2_uv = orb2_id[sub_tab[vs, us]]
        for r_, c_, k2 in zip(us.tolist(), vs.tolist(), k2_uv.tolist()):
            mm_r_pos.append(r_); mm_c_pos.append(c_); mm_k_pos.append(k2)
            mm_r_pos.append(c_); mm_c_pos.append(r_); mm_k_pos.append(k2)
        k3_uv = orb3_mat[us, vs]
        has_k3 = k3_uv >= 0
        for r_, c_, k3 in zip(us[has_k3].tolist(), vs[has_k3].tolist(), (n2 + k3_uv[has_k3]).tolist()):
            mm_r_neg.append(r_); mm_c_neg.append(c_); mm_k_neg.append(k3)
            mm_r_neg.append(c_); mm_c_neg.append(r_); mm_k_neg.append(k3)

        projs_m_pos = w05.project_orbit_basis_to_blocks(N, np.array(mm_r_pos), np.array(mm_c_pos), np.array(mm_k_pos), nZ, blocks_m)
        projs_m_neg = w05.project_orbit_basis_to_blocks(N, np.array(mm_r_neg), np.array(mm_c_neg), np.array(mm_k_neg), nZ, blocks_m)
        projs_m = [Pp - Pn for Pp, Pn in zip(projs_m_pos, projs_m_neg)]
        m_const_blocks = [blk["U"][0:1, :].T @ blk["U"][0:1, :] for blk in blocks_m]

        # Build exact unscaled dual_verifier format:
        #   max N * z[0]  s.t.  -I z <= 0,  Mp_b(z) >= 0,  C0_b + Mm_b(z) >= 0
        c_vec = np.zeros(nZ, dtype=np.float64)
        c_vec[0] = float(N)
        A_eq = np.zeros((0, nZ), dtype=np.float64)
        b_eq = np.zeros(0, dtype=np.float64)
        A_ub = -np.eye(nZ, dtype=np.float64)
        b_ub = np.zeros(nZ, dtype=np.float64)

        psd_F: list[np.ndarray] = []
        psd_C: list[np.ndarray | None] = []
        block_dims: list[int] = []
        for blk, B in zip(blocks_p, projs_p):
            mb = blk["mult"]
            psd_F.append(B.reshape(nZ, mb * mb).T)
            psd_C.append(None)
            block_dims.append(mb)
        for blk, B, C0 in zip(blocks_m, projs_m, m_const_blocks):
            mb = blk["mult"]
            psd_F.append(B.reshape(nZ, mb * mb).T)
            psd_C.append(C0)
            block_dims.append(mb)

        name = f"c7_d{d_val}_theta3"
        ext = solve_and_extract_clarabel(
            name=name,
            sense="max",
            c=c_vec,
            A_eq=A_eq,
            b_eq=b_eq,
            A_ub=A_ub,
            b_ub=b_ub,
            psd_F=psd_F,
            psd_C=psd_C,
            block_dims=block_dims,
            normalize_rows=True,
            tol_gap=1e-10,
            tol_feas=1e-10,
            max_iter=250,
        )
        # Verify via zero-solver dual_verifier.py!
        # Note: for c7_d3 (c_max = 343), report BOTH absolute and relative stationarity!
        rep = dv.verify_dual_certificate(
            name=name,
            sense="max",
            c=ext["c"],
            A_eq=ext["A_eq"],
            b_eq=ext["b_eq"],
            A_ub=ext["A_ub"],
            b_ub=ext["b_ub"],
            psd_F=ext["psd_F"],
            psd_C=ext["psd_C"],
            Z_blocks=ext["Z_blocks"],
            y_eq=ext["y_eq"],
            lam_ub=ext["lam_ub"],
            x_primal=ext["x_primal"],
            min_dual_eig_tol=-1e-10,
            gap_tol=1e-8,
            stat_tol=1e-8,
            use_relative_stat_tol=False,
        )
        cert_path = CERT_DIR / f"{name}.npz"
        # Save c7_d2 in full; for c7_d3 save Z_blocks, lam_ub, x_primal (skip huge F if > 50 MB)
        if d_val == 2:
            dv.save_certificate_npz(
                cert_path,
                sense="max",
                name=name,
                c=ext["c"],
                A_eq=ext["A_eq"],
                b_eq=ext["b_eq"],
                A_ub=ext["A_ub"],
                b_ub=ext["b_ub"],
                psd_F=ext["psd_F"],
                psd_C=ext["psd_C"],
                Z_blocks=ext["Z_blocks"],
                y_eq=ext["y_eq"],
                lam_ub=ext["lam_ub"],
                x_primal=ext["x_primal"],
                metadata={
                    "source_problem": f"r2_p3_w05:{name}",
                    "graph": f"C_7^{d_val}",
                    "d": d_val,
                    "clarabel_raw_status": ext["raw_status"],
                    "iterations": ext["iterations"],
                    "solve_time_s": ext["solve_time_s"],
                },
            )
            saved_file = f"certificates/{name}.npz"
            saved_bytes = cert_path.stat().st_size
        else:
            # Save explicit Z_blocks + lam_ub + x_primal + C0_blocks (compact ~50 KB dual artifact)
            CERT_DIR.mkdir(parents=True, exist_ok=True)
            z_only_path = CERT_DIR / f"{name}_duals.npz"
            arrs: dict[str, np.ndarray] = {
                "n_psd_blocks": np.array([len(ext["Z_blocks"])], dtype=np.int64),
                "c": ext["c"],
                "lam_ub": ext["lam_ub"],
                "x_primal": ext["x_primal"],
            }
            for i, (Z, Ci) in enumerate(zip(ext["Z_blocks"], ext["psd_C"])):
                arrs[f"Z_{i}"] = Z
                if Ci is not None:
                    arrs[f"C_{i}"] = Ci
            np.savez_compressed(z_only_path, **arrs)
            saved_file = f"certificates/{name}_duals.npz"
            saved_bytes = z_only_path.stat().st_size

        comp = _compact_report(rep)
        comp.update({
            "source_problem": f"r2_p3_w05:{name}",
            "graph": f"C_7^{d_val}",
            "d": d_val,
            "theta_pow_d": float(geom["theta"] ** d_val),
            "clarabel_raw_status": ext["raw_status"],
            "iterations": ext["iterations"],
            "solve_time_s": ext["solve_time_s"],
            "conic_nnz": ext["conic_nnz"],
            "cert_file": saved_file,
            "cert_size_bytes": saved_bytes,
        })
        reports.append(comp)

    return reports


def main() -> None:
    t0 = time.perf_counter()
    print("=== r2_p3_w12: Dual Certificate Extractor & Independent Eig Verifier ===")

    # Part A: AST isolation audit of dual_verifier.py
    ast_audit = dv.audit_source_no_solvers(VERIFIER_PATH)
    assert ast_audit["passed"], f"AST audit failed: {ast_audit}"
    print(f"[A] AST isolation audit PASS: imports={ast_audit['imports']}")

    # Part B: 14-case synthetic adversarial test suite
    syn_tests = run_synthetic_tests()
    n_syn_ok = sum(1 for t in syn_tests if t["ok"])
    print(f"[B] Synthetic adversarial tests: {n_syn_ok}/{len(syn_tests)} PASS")

    # Part C1: Real Pod 3 d=4 C_5^4 3-point Terwilliger SDP dual extraction + verification
    c5_reports, mut_tests = extract_c5_d4_certificates()
    for r in c5_reports:
        p = r["primal"]
        print(
            f"[C1] {r['name']}: status={r['clarabel_raw_status']} verified={r['verified']} "
            f"p={p['primal_obj']:.12f} d={r['dual_obj']:.12f} gap={p['primal_dual_gap']:.3e} "
            f"min_eig={r['worst_dual_eig']:.3e} stat={r['dual_stationarity_linf']:.3e} "
            f"t={r['solve_time_s']}s reasons={r['failure_reasons']}"
        )
    print(f"[C1-mut] Real-certificate mutation & CLI tests: {sum(1 for m in mut_tests if m.get('rejected', m.get('passed', False)))}/{len(mut_tests)} PASS")

    # Part C2: Real Pod 3 C_7^2 & C_7^3 theta_3 dual extraction + verification
    c7_reports = extract_c7_theta3_certificates()
    for r in c7_reports:
        p = r["primal"]
        print(
            f"[C2] {r['name']}: status={r['clarabel_raw_status']} verified={r['verified']} "
            f"p={p['primal_obj']:.12f} d={r['dual_obj']:.12f} gap={p['primal_dual_gap']:.3e} "
            f"min_eig={r['worst_dual_eig']:.3e} stat={r['dual_stationarity_linf']:.3e} "
            f"rel_stat={r['dual_stationarity_rel']:.3e} t={r['solve_time_s']}s reasons={r['failure_reasons']}"
        )

    total_s = round(time.perf_counter() - t0, 3)
    output = {
        "agent": "r2_p3_w12",
        "pod": "pod3_globald",
        "python_version": sys.version,
        "runtime_seconds": total_s,
        "ast_isolation_audit": ast_audit,
        "synthetic_tests_summary": {
            "total": len(syn_tests),
            "passed": n_syn_ok,
        },
        "synthetic_tests": syn_tests,
        "real_certificates_d4_c5": c5_reports,
        "real_mutation_and_cli_tests": mut_tests,
        "real_certificates_c7_theta3": c7_reports,
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"=== Done in {total_s}s -> {out_path} ===")


if __name__ == "__main__":
    main()
