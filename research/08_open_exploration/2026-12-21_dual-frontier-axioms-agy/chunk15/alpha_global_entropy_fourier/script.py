#!/usr/bin/env python3
"""Chunk 15 — Team Alpha-Global-Face-Entropy-And-Fourier.

Three truly global-in-d simultaneous all-coordinate tests on Theta(C_7):
  Test 1: Exact L^p (p != 2) negative-part, oscillation & Fourier deficit of the
          Lovasz optimal-face convolutions (f_Q, f_P0, f_M, f_Z) + global Fourier L^p
          and exact additive energy E(I) / |I|^3 on C_5^d (linear & keyed-flat) and
          C_7^d (d = 2..7).
  Test 2: Global Z_n^d half-cube tiling remainder R(I) = Z_n^d \\ (I + {0,1}^d),
          exact l_1 edge-boundary & cube-kissing fraction (plus exact closed-form
          kappa(s_d)), gap run-lengths, Fourier damping of H(I), and exact alpha(R(I)) /
          vartheta(R(I)) / quotient-slice & fractional-packing checks.
  Test 3: Global higher-moment (p = 2, 3, 4) Bonami-Beckner noise stability T_rho,
          three-point stability <1_I, (T_rho 1_I)^2>, reverse hypercontractivity
          <1_I, T_rho 1_{I^c}>, Hamming-1 slice-degree variance (rho -> 1 limit),
          exact Z_n hypercontractive thresholds rho*(2, p; n), and random-IS controls.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
  ... script.py --verify-only   # fast check without overwriting results.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import optimize
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

SEED_PATHS = {
    3: REPO_ROOT / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
    4: REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt",
    5: REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt",
    6: REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d6_M1118.txt",
    7: REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt",
}

RHOS = [0.1, 0.25, 0.5, 0.7, 0.85, 0.95]
LP_VALUES = [1.0, 4.0 / 3.0, 1.5, 2.0, 3.0, 4.0]


# ---------------------------------------------------------------------------
# Helpers: graph/code construction, exact verification, strict JSON
# ---------------------------------------------------------------------------
def sha256_prefix(path: Path, n: int = 16) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:n]


def load_seed(path: Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(tok) for tok in s.split()))
    return pts


def verify_is_coords(pts: list[tuple[int, ...]], n: int, d: int) -> tuple[bool, int]:
    """Exact zero-conflict check for independent set in C_n^{boxtimes d}."""
    arr = np.asarray(pts, dtype=np.int16)
    if arr.shape != (len(pts), d):
        return False, -1
    if len(set(pts)) != len(pts):
        return False, -1
    if np.any(arr < 0) or np.any(arr >= n):
        return False, -1
    M = len(pts)
    conflicts = 0
    step = 256
    for i in range(0, M, step):
        a = arr[i : i + step, None, :]
        b = arr[None, :, :]
        diff = np.abs(a - b)
        cdist = np.minimum(diff, n - diff)
        adj = np.all(cdist <= 1, axis=2)
        for r in range(a.shape[0]):
            adj[r, i + r] = False
        conflicts += int(adj.sum())
    return conflicts == 0, conflicts // 2


def build_c5_linear(d: int) -> list[tuple[int, ...]]:
    assert d % 2 == 0
    k = d // 2
    pts: list[tuple[int, ...]] = []

    def rec(idx: int, cur: list[int]) -> None:
        if idx == k:
            pts.append(tuple(cur))
            return
        for t in range(5):
            rec(idx + 1, cur + [t, (2 * t) % 5])

    rec(0, [])
    return pts


def build_c7_d2_optimal() -> list[tuple[int, ...]]:
    """Exact alpha(C_7^{boxtimes 2}) = 10 via MILP."""
    A = cs.strong_power(cs.build_cycle(7), 2)
    N = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    m = len(edges)
    rows = lil_matrix((m, N), dtype=float)
    for k, (u, v) in enumerate(edges):
        rows[k, u] = 1.0
        rows[k, v] = 1.0
    res = optimize.milp(
        c=-np.ones(N),
        integrality=np.ones(N),
        bounds=optimize.Bounds(0, 1),
        constraints=optimize.LinearConstraint(rows.tocsc(), -np.inf, 1.0),
    )
    assert res.success, f"C7^2 MILP failed: {res.message}"
    idxs = np.where(res.x > 0.5)[0]
    pts = [(int(i // 7), int(i % 7)) for i in idxs]
    assert len(pts) == 10, f"Expected 10, got {len(pts)}"
    ok, conf = verify_is_coords(pts, 7, 2)
    assert ok, f"C7^2 conflict={conf}"
    return pts


def random_greedy_maximal_is(n: int, d: int, seed: int) -> list[tuple[int, ...]]:
    """Unstructured random greedy maximal IS control in C_n^{boxtimes d}."""
    rng = np.random.default_rng(seed)
    N = n**d
    order = rng.permutation(N)
    blocked = np.zeros((n,) * d, dtype=bool)
    pts: list[tuple[int, ...]] = []
    offsets = np.array(
        np.meshgrid(*[np.array([-1, 0, 1])] * d, indexing="ij"),
        dtype=np.int16,
    ).reshape(d, -1).T
    for flat in order:
        coord = np.unravel_index(int(flat), (n,) * d)
        if not blocked[coord]:
            pts.append(tuple(int(c) for c in coord))
            nbrs = (np.asarray(coord, dtype=np.int16) + offsets) % n
            blocked[tuple(nbrs.T)] = True
    ok, conf = verify_is_coords(pts, n, d)
    assert ok, f"random IS conflict={conf}"
    return pts


def indicator_tensor(n: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    x = np.zeros((n,) * d, dtype=np.float64)
    arr = np.asarray(pts, dtype=np.intp)
    x[tuple(arr.T)] = 1.0
    return x


def tensor_mult_1d(vals_1d: np.ndarray, d: int) -> np.ndarray:
    out = vals_1d
    for _ in range(d - 1):
        out = np.multiply.outer(out, vals_1d)
    return out


def rfft_mult_1d(vals_1d: np.ndarray, n: int, d: int) -> np.ndarray:
    """Tensor product of a symmetric real 1D multiplier in rfftn frequency layout."""
    rlen = n // 2 + 1
    out = vals_1d
    for _ in range(d - 2):
        out = np.multiply.outer(out, vals_1d)
    return np.multiply.outer(out, vals_1d[:rlen]) if d >= 2 else vals_1d[:rlen]


def rfftn_conv_1d_tensor(fx: np.ndarray, shape: tuple[int, ...], vals_1d: np.ndarray) -> np.ndarray:
    """Exact convolution with vals_1d^{otimes d} (given in 1D DFT domain) via irfftn."""
    n = shape[0]
    d = len(shape)
    mult = rfft_mult_1d(vals_1d, n, d)
    return np.fft.irfftn(fx * mult, s=shape, axes=tuple(range(d)))


def full_fft_from_rfft(fx: np.ndarray, n: int, d: int) -> np.ndarray:
    """Return full |x_hat(xi)|^p sums accurately using rfftn Hermitian symmetry."""
    # Last axis has length n//2 + 1; index 0 has weight 1, indices 1..n//2 have weight 2 (n odd).
    assert n % 2 == 1
    w = np.full(n // 2 + 1, 2.0, dtype=np.float64)
    w[0] = 1.0
    return w  # broadcast along last axis


def lp_norms(arr: np.ndarray, ps: list[float]) -> dict[str, float]:
    abs_a = np.abs(arr)
    out: dict[str, float] = {}
    for p in ps:
        key = _p_label(p)
        out[key] = float(np.mean(abs_a**p) ** (1.0 / p))
    out["inf"] = float(np.max(abs_a))
    return out


def _p_label(p: float) -> str:
    if abs(p - 4.0 / 3.0) < 1e-9:
        return "4/3"
    if abs(p - 1.5) < 1e-9:
        return "3/2"
    if abs(p - round(p)) < 1e-9:
        return str(int(round(p)))
    return f"{p:.4g}"


def fit_exp_base(ds: list[int], ys: list[float]) -> dict[str, float] | None:
    pairs = [(d, y) for d, y in zip(ds, ys) if y > 0.0 and math.isfinite(y)]
    if len(pairs) < 2:
        return None
    xd = np.array([p[0] for p in pairs], dtype=np.float64)
    ly = np.array([math.log(p[1]) for p in pairs], dtype=np.float64)
    slope, intercept = np.polyfit(xd, ly, 1)
    pred = slope * xd + intercept
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {"base": float(math.exp(slope)), "intercept": float(math.exp(intercept)), "r2_log": float(r2)}


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float encountered: {val}")
        return val
    return obj


# ---------------------------------------------------------------------------
# Lovasz primal-dual derivation & exact CLARABEL certification for C_5, C_7
# ---------------------------------------------------------------------------
def derive_lovasz_kernels(n: int) -> dict[str, Any]:
    import cvxpy as cp

    A = cs.build_cycle(n)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)

    Z = cp.Variable((n, n), symmetric=True)
    prob_p = cp.Problem(
        cp.Maximize(cp.sum(Z)),
        [Z >> 0, cp.trace(Z) == 1, Z[edges[:, 0], edges[:, 1]] == 0],
    )
    prob_p.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    Zv = 0.5 * (Z.value + Z.value.T)

    t = cp.Variable()
    Y = cp.Variable((n, n), symmetric=True)
    M = t * np.eye(n) - np.ones((n, n)) + Y
    prob_d = cp.Problem(
        cp.Minimize(t),
        [M >> 0, cp.diag(Y) == 0, Y[non_edges[:, 0], non_edges[:, 1]] == 0],
    )
    prob_d.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    Mv = 0.5 * (M.value + M.value.T)
    theta_sdp = float(prob_p.value)
    theta_dual = float(t.value)
    theta_exact = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    comp_slack = float(np.sum(Zv * Mv))

    # Exact closed-form kernels verified against CLARABEL:
    # 1) Q = I + (1 / (2 cos(pi/n))) A  (nonnegative; Q_ij = 0 on non-edges; Q 1 = (n/theta) 1; Q_hat(±(n-1)/2) = 0)
    Q_row = np.zeros(n, dtype=np.float64)
    Q_row[0] = 1.0
    Q_row[1] = 1.0 / (2.0 * math.cos(math.pi / n))
    Q_row[n - 1] = Q_row[1]
    Q_fft = np.fft.fft(Q_row).real

    # 2) P_0: signed orthogonal projector onto {k : k != ±(n-1)/2} (scaled by n/theta so P0_scaled 1 = (n/theta) 1)
    half = (n - 1) // 2
    P0_fft = np.ones(n, dtype=np.float64)
    P0_fft[half] = 0.0
    P0_fft[n - half] = 0.0
    P0_row = np.fft.ifft(P0_fft).real
    P0_scaled_fft = (n / theta_exact) * P0_fft

    # 3) M_dual: exact dual matrix M* = theta*I - J + Y (signed; M* 1 = 0; M*_hat(0)=M*_hat(±(n-1)/2)=0)
    M_row = np.full(n, -1.0, dtype=np.float64)
    M_row[0] = theta_exact - 1.0
    M_row[1] = 0.5 * (n - theta_exact) - 1.0
    M_row[n - 1] = M_row[1]
    M_fft = np.fft.fft(M_row).real

    # 4) n*Z*: exact primal matrix (nonnegative; (nZ*)_ii=1, (nZ*)_±1=0; Fourier support {0, ±(n-1)/2})
    nZ_row = n * Zv[0].copy()
    nZ_row = 0.5 * (nZ_row + np.roll(nZ_row[::-1], 1))
    nZ_fft = np.fft.fft(nZ_row).real
    gamma = 0.5 * (n - 2.0 - theta_exact)
    nZ_fft_exact = np.zeros(n, dtype=np.float64)
    nZ_fft_exact[0] = theta_exact
    nZ_fft_exact[half] = 1.0 + gamma  # == (n - theta_exact) / 2
    nZ_fft_exact[n - half] = 1.0 + gamma
    nZ_row_exact = np.fft.ifft(nZ_fft_exact).real

    # 5) Check exact residual between CLARABEL and closed forms
    res_M = float(np.max(np.abs(Mv[0] - M_row)))
    res_Z = float(np.max(np.abs(n * Zv[0] - nZ_row_exact)))
    res_Q_eig0 = float(abs(Q_fft[0] - n / theta_exact))
    res_Q_ker = float(max(abs(Q_fft[half]), abs(Q_fft[n - half])))
    res_M_ker = float(max(abs(M_fft[0]), abs(M_fft[half]), abs(M_fft[n - half])))
    res_nZ_edge = float(max(abs(nZ_row_exact[1]), abs(nZ_row_exact[n - 1])))

    # Check exact g_1 from Chunk 5 (for C_7: s_d(u) = delta_0(u) + (theta/n)^d (1 - prod g_1(u_j)))
    g1_fft = np.full(n, n / theta_exact, dtype=np.float64)
    g1_fft[half] = -n * gamma / theta_exact
    g1_fft[n - half] = g1_fft[half]
    g1_row = np.fft.ifft(g1_fft).real

    return {
        "n": n,
        "theta_exact": theta_exact,
        "theta_primal_sdp": theta_sdp,
        "theta_dual_sdp": theta_dual,
        "duality_gap": float(abs(theta_sdp - theta_dual)),
        "theta_exact_err": float(abs(theta_sdp - theta_exact)),
        "complementary_slackness_ZM": comp_slack,
        "gamma": gamma,
        "Q_row": Q_row.tolist(),
        "Q_fft": Q_fft.tolist(),
        "P0_row": P0_row.tolist(),
        "P0_scaled_fft": P0_scaled_fft.tolist(),
        "M_row": M_row.tolist(),
        "M_fft": M_fft.tolist(),
        "nZ_row": nZ_row_exact.tolist(),
        "nZ_fft": nZ_fft_exact.tolist(),
        "g1_row": g1_row.tolist(),
        "residuals": {
            "max_abs_M_vs_exact": res_M,
            "max_abs_nZ_vs_exact": res_Z,
            "Q_eig0_err": res_Q_eig0,
            "Q_ker_err": res_Q_ker,
            "M_ker_err": res_M_ker,
            "nZ_edge_err": res_nZ_edge,
            "eig_min_Z": float(np.min(np.linalg.eigvalsh(Zv))),
            "eig_min_M": float(np.min(np.linalg.eigvalsh(Mv))),
            "eig_min_Q": float(np.min(Q_fft)),
        },
        "_arrays": {
            "Q_fft": Q_fft,
            "P0_scaled_fft": P0_scaled_fft,
            "M_fft": M_fft,
            "nZ_fft": nZ_fft_exact,
            "g1_row": g1_row,
        },
    }


# ---------------------------------------------------------------------------
# Test 1: Lovasz Optimal-Face Convolution L^p & Global Fourier L^p / E(I)
# ---------------------------------------------------------------------------
def run_test1_code(
    name: str,
    n: int,
    d: int,
    pts: list[tuple[int, ...]],
    kern: dict[str, Any],
    do_direct_energy: bool,
) -> dict[str, Any]:
    M = len(pts)
    N = n**d
    theta = kern["theta_exact"]
    arrs = kern["_arrays"]
    shape = (n,) * d
    x = indicator_tensor(n, d, pts)
    fx = np.fft.rfftn(x)
    w_last = full_fft_from_rfft(fx, n, d)
    half = (n - 1) // 2

    # 1(a) Convolutions:
    # f_Q(x)  = (Q^{otimes d} * 1_I)(x)         [>= 0 everywhere; mean |I|/theta^d; =1 on I]
    # f_P0(x) = (n/theta)^d (P_0^{otimes d} * 1_I)(x)  [SIGNED; mean |I|/theta^d]
    # f_M(x)  = 1 + (1/theta^d)(M*^{otimes d} * 1_I)(x) [SIGNED; mean 1]
    # f_Z(x)  = (nZ*)^{otimes d} * 1_I          [>= 0; mean (theta/n)^d |I|; =1 on opt C_5^d]
    f_Q = rfftn_conv_1d_tensor(fx, shape, arrs["Q_fft"])
    f_P0 = rfftn_conv_1d_tensor(fx, shape, arrs["P0_scaled_fft"])
    f_M = 1.0 + rfftn_conv_1d_tensor(fx, shape, arrs["M_fft"] / theta)
    f_Z = rfftn_conv_1d_tensor(fx, shape, arrs["nZ_fft"])

    mu_Q = M / (theta**d)
    g_Q = f_Q / mu_Q
    g_P0 = f_P0 / mu_Q

    # Residual checks on exact identities for f_Q
    fQ_on_I = f_Q[tuple(np.asarray(pts, dtype=np.intp).T)]
    fQ_on_I_err = float(np.max(np.abs(fQ_on_I - 1.0)))
    fQ_mean_err = float(abs(np.mean(f_Q) - mu_Q))
    fP0_mean_err = float(abs(np.mean(f_P0) - mu_Q))
    fM_mean_err = float(abs(np.mean(f_M) - 1.0))
    fZ_mean_expected = ((theta / n) ** d) * M
    fZ_mean_err = float(abs(np.mean(f_Z) - fZ_mean_expected))

    # Cauchy-Schwarz bound check for f_Q: E[f_Q^2] <= M / theta^d = mu_Q
    EfQ2 = float(np.mean(f_Q**2))
    cs_slack_fQ = float(mu_Q - EfQ2)

    def stats_for_field(f: np.ndarray, ref: float = 1.0) -> dict[str, Any]:
        diff = f - ref
        neg = np.maximum(-f, 0.0)
        return {
            "min": float(np.min(f)),
            "max": float(np.max(f)),
            "mean": float(np.mean(f)),
            "neg_frac": float(np.mean(f < -1e-12)),
            "lp_diff": lp_norms(diff, LP_VALUES),
            "lp_neg": lp_norms(neg, LP_VALUES),
            "lp_abs": lp_norms(f, LP_VALUES),
        }

    # Also compute f_Q values strictly off I (x not in I)
    mask_off = x == 0.0
    fQ_off_max = float(np.max(f_Q[mask_off])) if np.any(mask_off) else 0.0

    # 1(b) Exact global Fourier L^p and additive energy using Hermitian weights
    abs_fx = np.abs(fx)
    fourier_lp_sum_over_M: dict[str, float] = {}
    fourier_lp_mean_over_M: dict[str, float] = {}
    for p in (1.0, 2.0, 3.0, 4.0):
        s_p = float(np.sum((abs_fx**p) * w_last))
        lbl = _p_label(p)
        fourier_lp_sum_over_M[lbl] = float((s_p ** (1.0 / p)) / M)
        fourier_lp_mean_over_M[lbl] = float(((s_p / N) ** (1.0 / p)) / M)
    # Nonzero Fourier L^p normalized by |I|
    nz_abs = abs_fx.copy()
    nz_abs[(0,) * d] = 0.0
    max_nz_fx = float(np.max(nz_abs))
    fourier_lp_sum_over_M["inf"] = float(np.max(abs_fx) / M)
    fourier_lp_mean_over_M["inf"] = float(np.max(abs_fx) / M)

    # Exact Parseval: sum_x x^2 = (1/N) sum_xi |fx|^2 = M
    parseval_L2 = float(np.sum((abs_fx**2) * w_last) / N)
    parseval_L2_rel_err = float(abs(parseval_L2 - M) / M)

    # Exact additive energy E(I) = sum_u r_{I-I}(u)^2 = (1/N) sum_xi |fx(xi)|^4
    sum_fx4 = float(np.sum((abs_fx**4) * w_last))
    E_fourier = sum_fx4 / N
    E_over_M3 = E_fourier / (M**3)
    E_over_M2 = E_fourier / (M**2)
    # Cauchy-Schwarz floor for non-edges (|non-edges| = n^d - 3^d)
    E_cs_floor = M**2 + (M**2) * ((M - 1) ** 2) / (N - 3**d)
    E_over_cs = E_fourier / E_cs_floor

    # Optional direct integer verification of additive energy via exact autocorrelation
    E_direct = None
    E_rel_err = None
    if do_direct_energy:
        r_ii = np.rint(np.fft.irfftn(abs_fx**2, s=shape, axes=tuple(range(d)))).astype(np.int64)
        assert int(r_ii[(0,) * d]) == M
        assert int(np.sum(r_ii)) == M * M
        E_direct = float(np.sum(r_ii.astype(np.float64) ** 2))
        E_rel_err = float(abs(E_fourier - E_direct) / max(E_direct, 1.0))

    # Shell max |x_hat| and p_hat energy share by b(xi) = #{j : xi_j in {±(n-1)/2}}
    # Build shell index cleanly without huge memory overhead
    b_1d = np.zeros(n, dtype=np.int8)
    b_1d[half] = 1
    b_1d[n - half] = 1
    b_arr = np.zeros(fx.shape, dtype=np.int8)
    for ax in range(d):
        sl = [1] * d
        sl[ax] = n if ax < d - 1 else (n // 2 + 1)
        vals = b_1d[: sl[ax]].reshape(sl)
        b_arr += vals
    max_fx_by_b: dict[str, float] = {}
    p_hat_share_by_b: dict[str, float] = {}
    total_nz_p = float(N - M)
    fx2_w = (abs_fx**2) * w_last / M  # p_hat * weight
    for b in range(d + 1):
        mask = b_arr == b
        if b == 0:
            max_fx_by_b["0_with_dc"] = float(np.max(abs_fx[mask]))
            mask_nz = mask.copy()
            mask_nz[(0,) * d] = False
            max_fx_by_b["0_nz"] = float(np.max(abs_fx[mask_nz])) if np.any(mask_nz) else 0.0
            p_hat_share_by_b["0_nz"] = float(np.sum(fx2_w[mask_nz]) / total_nz_p)
        else:
            max_fx_by_b[str(b)] = float(np.max(abs_fx[mask]))
            p_hat_share_by_b[str(b)] = float(np.sum(fx2_w[mask]) / total_nz_p)

    # Exact b=0 identity check: E[(g_P0 - 1)^2] == (1/M^2) * sum_{b=0, xi!=0} |x_hat|^2
    b0_mask_nz = b_arr == 0
    b0_mask_nz[(0,) * d] = False
    b0_fx2_sum = float(np.sum((abs_fx[b0_mask_nz] ** 2) * np.broadcast_to(w_last, fx.shape)[b0_mask_nz]))
    gP0_var_fourier = b0_fx2_sum / (M**2)
    gP0_var_phys = float(np.mean((g_P0 - 1.0) ** 2))
    gP0_var_err = float(abs(gP0_var_fourier - gP0_var_phys))

    # Peak nonzero Fourier mode
    peak_idx = tuple(int(i) for i in np.unravel_index(int(np.argmax(nz_abs)), fx.shape))
    peak_val = float(nz_abs[peak_idx])
    peak_p_hat = (peak_val**2) / M
    peak_b = int(b_arr[peak_idx])

    return {
        "name": name,
        "n": n,
        "d": d,
        "M": M,
        "N": N,
        "rho": float(M ** (1.0 / d)),
        "mu": float(M / N),
        "mu_Q": float(mu_Q),
        "f_Q": stats_for_field(f_Q, 1.0),
        "g_Q": stats_for_field(g_Q, 1.0),
        "f_P0": stats_for_field(f_P0, 1.0),
        "g_P0": stats_for_field(g_P0, 1.0),
        "f_M": stats_for_field(f_M, 1.0),
        "f_Z": stats_for_field(f_Z, 1.0),
        "f_Q_off_I_max": fQ_off_max,
        "f_Q_cs_slack": cs_slack_fQ,
        "f_Q_on_I_err": fQ_on_I_err,
        "residuals": {
            "fQ_mean_err": fQ_mean_err,
            "fP0_mean_err": fP0_mean_err,
            "fM_mean_err": fM_mean_err,
            "fZ_mean_err": fZ_mean_err,
            "parseval_L2_rel_err": parseval_L2_rel_err,
            "gP0_var_parseval_err": gP0_var_err,
            "E_direct_rel_err": E_rel_err,
        },
        "fourier_lp_sum_over_M": fourier_lp_sum_over_M,
        "fourier_lp_mean_over_M": fourier_lp_mean_over_M,
        "E_fourier": E_fourier,
        "E_direct": E_direct,
        "E_over_M3": E_over_M3,
        "E_over_M2": E_over_M2,
        "E_cs_floor": E_cs_floor,
        "E_over_cs": E_over_cs,
        "peak_nz_mode": {
            "xi": list(peak_idx),
            "b": peak_b,
            "abs_x_hat": peak_val,
            "p_hat": peak_p_hat,
            "p_hat_over_M": float(peak_p_hat / M),
        },
        "max_abs_x_hat_by_b": max_fx_by_b,
        "p_hat_share_by_b": p_hat_share_by_b,
    }


def s_d_test1_metrics(d: int, kern7: dict[str, Any]) -> dict[str, Any]:
    """Exact closed-form Test 1 metrics for Chunk 5's 2-point pseudodistribution s_d(vartheta)."""
    theta = kern7["theta_exact"]
    gamma = kern7["gamma"]
    M = theta**d
    N = 7**d
    # E_+(s_d) / M^2 = (theta^2 / 7)^d + 1 + ((5 + 2*gamma^2)/7)^d - 2*(theta/7)^d
    E_over_M2 = (theta**2 / 7.0) ** d + 1.0 + ((5.0 + 2.0 * gamma**2) / 7.0) ** d - 2.0 * (theta / 7.0) ** d
    E_over_M3 = E_over_M2 / M
    E_cs_floor = M**2 + (M**2) * ((M - 1.0) ** 2) / (N - 3**d)
    E_over_cs = (E_over_M2 * M**2) / E_cs_floor
    # Exact sum_{xi} |x_hat(xi)|^p using shell distribution: b ~ Bin(d, 2/7)
    # p_hat(xi) = 1 - (-gamma)^b for b >= 1, 0 for b=0 (xi!=0), theta^d for xi=0
    fourier_lp_sum_over_M: dict[str, float] = {}
    for p in (1.0, 2.0, 3.0, 4.0):
        s_p = (M**p)  # xi = 0
        for b in range(1, d + 1):
            cnt = math.comb(d, b) * (2**b) * (5 ** (d - b))
            ph = 1.0 - ((-gamma) ** b)
            s_p += cnt * ((M * ph) ** (p / 2.0))
        fourier_lp_sum_over_M[_p_label(p)] = float((s_p ** (1.0 / p)) / M)
    fourier_lp_sum_over_M["inf"] = 1.0
    return {
        "d": d,
        "M_eff": M,
        "N": N,
        "f_Q_minus_1_all_lp": 0.0,
        "f_P0_minus_1_all_lp": 0.0,
        "f_M_minus_1_all_lp": 0.0,
        "max_nz_p_hat": 1.0 + gamma,
        "E_over_M2": E_over_M2,
        "E_over_M3": E_over_M3,
        "E_over_cs": E_over_cs,
        "fourier_lp_sum_over_M": fourier_lp_sum_over_M,
    }


# ---------------------------------------------------------------------------
# Test 2: Half-Cube Tiling Remainder R(I) = Z_n^d \ (I + {0,1}^d)
# ---------------------------------------------------------------------------
def exact_axis_gap_stats(H: np.ndarray, n: int, d: int) -> dict[str, Any]:
    """Exact cyclic gap run-lengths of R = Z_n^d \\ H along all d coordinate axes."""
    all_runs: list[int] = []
    empty_lines = 0
    total_lines = d * (n ** (d - 1))
    min_run = n
    max_run = 0
    sum_run = 0
    cnt_run = 0
    per_axis: list[dict[str, float]] = []

    for ax in range(d):
        # Move axis ax to last dim, reshape to (-1, n)
        mat = np.moveaxis(H, ax, -1).reshape(-1, n)
        ax_min = n
        ax_max = 0
        ax_sum = 0
        ax_cnt = 0
        ax_empty = 0
        # Vectorized cyclic run-length extraction on small n (5 or 7)
        row_sums = mat.sum(axis=1)
        ax_empty = int(np.sum(row_sums == 0))
        empty_lines += ax_empty
        # Rows with at least one 1: compute gaps between consecutive 1s (cyclic)
        non_empty = mat[row_sums > 0]
        if len(non_empty) > 0:
            # Find indices of 1s per row
            # Since n is 5 or 7, iterating over rows is fast up to ~120k lines? At d=7, 7^6=117649 per axis.
            # Vectorize using bit-shifts/rotations for exact speed!
            # A gap of length g >= 1 starting after a 1 at j means:
            # H[j]==1, H[j+1]==0, ..., H[j+g]==0, H[j+g+1]==1
            for g in range(1, n):
                cond = (non_empty == 1)
                for step in range(1, g + 1):
                    cond &= (np.roll(non_empty, -step, axis=1) == 0)
                cond &= (np.roll(non_empty, -(g + 1), axis=1) == 1)
                c = int(cond.sum())
                if c > 0:
                    ax_min = min(ax_min, g)
                    ax_max = max(ax_max, g)
                    ax_sum += c * g
                    ax_cnt += c
        if ax_empty > 0:
            ax_max = max(ax_max, n)
        if ax_cnt > 0:
            min_run = min(min_run, ax_min)
        max_run = max(max_run, ax_max)
        sum_run += ax_sum
        cnt_run += ax_cnt
        per_axis.append({
            "axis": ax,
            "empty_lines": ax_empty,
            "n_nonzero_gaps": ax_cnt,
            "min_gap": int(ax_min) if ax_cnt > 0 else n,
            "avg_gap": float(ax_sum / ax_cnt) if ax_cnt > 0 else float(n),
            "max_gap": int(ax_max),
        })

    # Overall mean gap including empty lines (each empty line is a full cycle of length n)
    total_runs_incl_empty = cnt_run + empty_lines
    avg_gap_nonempty = float(sum_run / cnt_run) if cnt_run > 0 else float(n)
    avg_gap_all = float((sum_run + empty_lines * n) / total_runs_incl_empty) if total_runs_incl_empty > 0 else float(n)
    return {
        "total_lines": total_lines,
        "empty_lines": empty_lines,
        "empty_line_frac": float(empty_lines / total_lines),
        "n_gaps_between_H_blocks": cnt_run,
        "min_gap_nonempty": int(min_run) if cnt_run > 0 else n,
        "avg_gap_nonempty": avg_gap_nonempty,
        "avg_gap_incl_empty": avg_gap_all,
        "max_gap_incl_empty": int(max_run),
        "per_axis": per_axis,
    }


def exact_alpha_and_vartheta_subset(n: int, d: int, subset_coords: np.ndarray, do_vartheta: bool) -> dict[str, Any]:
    """Exact alpha(R) via MILP and exact vartheta(R) via CLARABEL SDP on induced subgraph C_n^{boxtimes d}[R]."""
    k = len(subset_coords)
    out: dict[str, Any] = {"subset_size": int(k)}
    if k == 0:
        out["alpha"] = 0
        out["vartheta"] = 0.0
        return out
    diff = np.abs(subset_coords[:, None, :] - subset_coords[None, :, :])
    cdist = np.minimum(diff, n - diff)
    A = np.all(cdist <= 1, axis=2).astype(np.int8)
    np.fill_diagonal(A, 0)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    m = len(edges)
    out["n_edges"] = int(m)
    out["density"] = float(2.0 * m / (k * (k - 1))) if k > 1 else 0.0

    # MILP for alpha(R)
    rows = lil_matrix((m, k), dtype=float)
    for idx, (u, v) in enumerate(edges):
        rows[idx, u] = 1.0
        rows[idx, v] = 1.0
    if m == 0:
        out["alpha"] = int(k)
        out["alpha_status"] = "OPTIMAL_EMPTY_EDGES"
    else:
        res = optimize.milp(
            c=-np.ones(k),
            integrality=np.ones(k),
            bounds=optimize.Bounds(0, 1),
            constraints=optimize.LinearConstraint(rows.tocsc(), -np.inf, 1.0),
        )
        out["alpha_status"] = "OPTIMAL" if res.success else str(res.message)
        if res.success:
            sol = np.where(res.x > 0.5)[0]
            assert int(np.triu(A[np.ix_(sol, sol)], k=1).sum()) == 0
            out["alpha"] = int(len(sol))
        else:
            out["alpha"] = None

    if do_vartheta:
        out["vartheta"] = float(cs.lovasz_vartheta_sdp(A, solver="CLARABEL"))
    else:
        out["vartheta"] = None
    return out


def kappa_s_d_closed_form(d: int, kern7: dict[str, Any]) -> dict[str, float]:
    """Exact kissing fraction kappa(s_d) for Chunk 5's 2-point pseudodistribution s_d(vartheta).

    For u in Z_7^d with ||u||_inf <= 2, u != 0, if u_r = ±2 and |u_s| <= 1 for all s != r,
    then x + {0,1}^d and (x+u) + {0,1}^d share exactly prod_{s != r} (2 - |u_s|) undirected l_1 edges.
    Each coordinate s != r sums (2 - |u_s|) * g_1(u_s) over u_s in {-1, 0, 1}.
    Since g_1(0) = g_1(±1) = 1? Wait: check exact g_1(u) values from Chunk 5!
    """
    theta = kern7["theta_exact"]
    g1 = kern7["_arrays"]["g1_row"]
    # s_d(u) = (theta/7)^d * (1 - prod_j g_1(u_j)) for ALL u != 0!
    # Sum over r in 1..d, u_r in {+2, -2}, u_s in {-1, 0, 1} of prod_{s!=r}(2-|u_s|) * s_d(u):
    # = d * 2 * (theta/7)^d * [ (sum_{v in {-1,0,1}} (2-|v|))^(d-1) - g_1(2) * (sum_{v in {-1,0,1}} (2-|v|) g_1(v))^(d-1) ]
    # Note: sum_{v in {-1,0,1}} (2 - |v|) = 1 + 2 + 1 = 4!
    # And the undirected shared-edge count divides by 2 (each shared pair (x, y) counted twice in sum over u = x - y)!
    # Total H(I) size is 2^d M, so d * |H| = d * 2^d * M.
    # Therefore kappa = [ (1/2) * d * 2 * (theta/7)^d * (4^(d-1) - g_1(2) * S_g^(d-1)) ] / (d * 2^d)
    #                 = (theta/7)^d * (4^(d-1) - g_1(2) * S_g^(d-1)) / 2^d
    # Wait: double check! Is |d_1 H| = d * 2^d * M - 2 * (# undirected shared l_1 edges)?
    # Each pair of touching cubes (x, y) has E_xy edges between H_x and H_y. Neither cube pays those E_xy
    # boundary edges to R! So H_x loses E_xy AND H_y loses E_xy => total |d_1 H| drops by 2 * E_xy = sum_{u != 0} E_u!
    # Wait: each ordered pair (x, y) gives u = x - y, and sum_x sum_{y != x} E(x-y) = M * sum_{u!=0} E(u) * p(u)
    # where E(u) = #{(a,b) in {0,1}^2d : u+a-b in {±e_r}} = sum_r 1_{u_r in {±2}} prod_{s!=r} (2 - |u_s|).
    # So total boundary drop is M * sum_{u!=0} E(u) * p(u) => kappa = (sum_{u!=0} E(u) * p(u)) / (d * 2^d)!
    S_g = float(2.0 * g1[0] + g1[1] + g1[-1])
    g2 = float(g1[2])
    term1 = 4.0 ** (d - 1)
    term2 = g2 * (S_g ** (d - 1))
    # Factor 2 for u_r in {+2, -2}, factor d cancels with denominator d:
    kappa = 2.0 * ((theta / 7.0) ** d) * (term1 - term2) / (2.0**d)
    # Exact boundary per vertex of H: d * (1 - kappa)
    return {
        "d": d,
        "g1_0": float(g1[0]),
        "g1_1": float(g1[1]),
        "g1_2": g2,
        "S_g": S_g,
        "kappa_s_d": float(kappa),
        "avg_l1_boundary_over_dH_s_d": float(1.0 - kappa),
    }


def run_test2_code(
    name: str,
    n: int,
    d: int,
    pts: list[tuple[int, ...]],
    do_alpha_R: bool,
    do_vartheta_R: bool,
) -> dict[str, Any]:
    M = len(pts)
    N = n**d
    shape = (n,) * d
    arr_pts = np.asarray(pts, dtype=np.intp)

    # Construct H = I + {0,1}^d and verify exact pairwise disjointness
    offsets = np.array(
        np.meshgrid(*[np.array([0, 1], dtype=np.intp)] * d, indexing="ij"),
        dtype=np.intp,
    ).reshape(d, -1).T  # (2^d, d)

    H_count = np.zeros(shape, dtype=np.int32)
    for off in offsets:
        shifted = (arr_pts + off) % n
        np.add.at(H_count, tuple(shifted.T), 1)
    max_overlap = int(np.max(H_count))
    assert max_overlap == 1, f"Overlap {max_overlap} in {name}!"
    H = H_count.astype(np.int8)
    H_size = int(H.sum())
    assert H_size == (2**d) * M
    R_mask = H == 0
    R_size = int(R_mask.sum())
    assert R_size == N - H_size

    # Exact undirected l_1 edge boundary between H and R in C_n^{box d}
    # Count pairs (u, u+e_r) with H[u] != H[u+e_r]
    l1_boundary_edges = 0
    for ax in range(d):
        l1_boundary_edges += int(np.sum(H != np.roll(H, -1, axis=ax)))
    # Check: isolated cube has d * 2^d boundary edges (2 faces per axis * 2^{d-1} vertices)
    isolated_edges = d * H_size
    shared_face_edges_sum = isolated_edges - l1_boundary_edges
    assert shared_face_edges_sum >= 0 and shared_face_edges_sum % 2 == 0
    kappa = float(shared_face_edges_sum / isolated_edges)

    # Verify kappa via direct autocorrelation formula on d <= 5
    kappa_autocorr_err = None
    if d <= 5:
        x = indicator_tensor(n, d, pts)
        fx = np.fft.rfftn(x)
        r_ii = np.rint(np.fft.irfftn(np.abs(fx) ** 2, s=shape, axes=tuple(range(d)))).astype(np.int64)
        # Sum over u_r in {±2}, u_s in {-1, 0, 1}
        sub_vals = [-1, 0, 1]
        sub_offs = np.array(
            np.meshgrid(*[np.array(sub_vals)] * (d - 1), indexing="ij"),
            dtype=np.intp,
        ).reshape(d - 1, -1).T
        weights = np.prod(2 - np.abs(sub_offs), axis=1)
        total_shared = 0
        for ax in range(d):
            for sgn in (2, -2):
                coords = np.zeros((len(sub_offs), d), dtype=np.intp)
                coords[:, ax] = sgn % n
                other = [j for j in range(d) if j != ax]
                coords[:, other] = sub_offs % n
                total_shared += int(np.sum(weights * r_ii[tuple(coords.T)]))
        kappa_ac = float(total_shared / isolated_edges)
        kappa_autocorr_err = float(abs(kappa - kappa_ac))

    # Vertex boundary of H inside R: vertices v in R adjacent (l_1) to some u in H
    nbr_in_H = np.zeros(shape, dtype=bool)
    for ax in range(d):
        nbr_in_H |= (np.roll(H, 1, axis=ax) == 1) | (np.roll(H, -1, axis=ax) == 1)
    v_boundary = int(np.sum(R_mask & nbr_in_H))

    # Strong-product closed neighborhood N_boxtimes[I] = I + {-1, 0, 1}^d
    nb_mask = np.zeros(shape, dtype=bool)
    nb_offs = np.array(
        np.meshgrid(*[np.array([-1, 0, 1], dtype=np.intp)] * d, indexing="ij"),
        dtype=np.intp,
    ).reshape(d, -1).T
    for off in nb_offs:
        shifted = (arr_pts + off) % n
        nb_mask[tuple(shifted.T)] = True
    N_closed_size = int(nb_mask.sum())

    # Exact axis-aligned gap run-lengths of R(I)
    gaps = exact_axis_gap_stats(H, n, d)

    # Exact Fourier damping of H(I)
    fH = np.fft.rfftn(H.astype(np.float64))
    w_last = full_fft_from_rfft(fH, n, d)
    abs_fH2 = np.abs(fH) ** 2
    sum_fH2_nz = float(np.sum(abs_fH2 * w_last) - abs_fH2[(0,) * d])
    # Identity: sum_{xi!=0} |fH|^2 = N * |H| - |H|^2
    fourier_H_err = float(abs(sum_fH2_nz - (N * H_size - H_size**2)) / max(N * H_size, 1))
    # Compare ratio of nonzero Fourier mass of H vs I:
    # (sum_{xi!=0} |fH|^2) / (4^d * sum_{xi!=0} |fI|^2)
    sum_fI2_nz = float(N * M - M**2)
    damping_ratio = float(sum_fH2_nz / ((4**d) * sum_fI2_nz))
    # Compare against optimal-cube-damping on b=1 mode: (2 sin(pi/(2n)))^2 / 4 = sin^2(pi/(2n))
    sin2_mode = math.sin(math.pi / (2.0 * n)) ** 2

    # Codimension-1 fiber packing stats of H and R
    fiber_H_counts: list[int] = []
    for ax in range(d):
        s = H.sum(axis=tuple(j for j in range(d) if j != ax))
        fiber_H_counts.extend(int(v) for v in s)
    fiber_N = n ** (d - 1)
    fiber_R_fracs = [(fiber_N - c) / fiber_N for c in fiber_H_counts]

    # Exact alpha(R) and vartheta(R) for small remainders
    R_graph = None
    if do_alpha_R:
        R_coords = np.argwhere(R_mask).astype(np.int16)
        R_graph = exact_alpha_and_vartheta_subset(n, d, R_coords, do_vartheta=do_vartheta_R)

    return {
        "name": name,
        "n": n,
        "d": d,
        "M": M,
        "N": N,
        "H_size": H_size,
        "R_size": R_size,
        "H_density": float(H_size / N),
        "R_density": float(R_size / N),
        "half_cube_max_overlap": max_overlap,
        "l1_boundary_edges": l1_boundary_edges,
        "l1_boundary_over_H": float(l1_boundary_edges / H_size),
        "l1_boundary_over_dH": float(l1_boundary_edges / isolated_edges),
        "shared_face_edges_sum": shared_face_edges_sum,
        "kissing_fraction_kappa": kappa,
        "kappa_autocorr_err": kappa_autocorr_err,
        "vertex_boundary_size": v_boundary,
        "vertex_boundary_over_H": float(v_boundary / H_size),
        "vertex_boundary_over_R": float(v_boundary / R_size) if R_size > 0 else 0.0,
        "strong_closed_nbr_size": N_closed_size,
        "strong_closed_nbr_density": float(N_closed_size / N),
        "strong_nbr_saturation_ratio": float(N_closed_size / ((3**d) * M)),
        "gap_run_lengths_R": gaps,
        "fourier_H_nz_damping_ratio": damping_ratio,
        "fourier_H_identity_rel_err": fourier_H_err,
        "single_coord_b1_damping_sin2": sin2_mode,
        "codim1_fiber_R_frac": {
            "min": float(min(fiber_R_fracs)),
            "avg": float(sum(fiber_R_fracs) / len(fiber_R_fracs)),
            "max": float(max(fiber_R_fracs)),
        },
        "R_graph": R_graph,
    }


def check_enlarged_body_packing(n: int) -> dict[str, Any]:
    """Check whether any simple translation-invariant packing body in Z_n^d beats vartheta(C_n)."""
    # Exact optimal fractional packing of a single-coordinate-nonnegative kernel B >= 0 with
    # B(0) = 1, B(x) = 0 on non-edges? No: if B >= 0 and (B*B^T)(u) = 0 for all u in non-edges,
    # wait: for independent sets, distinct x, y in I satisfy x - y NOT in {-1,0,1}^d.
    # For a kernel b on Z_n with supp(b*b_rev) subseteq {-1,0,1}, wait:
    # b(0) > 0, b(1) > 0 => (b*b_rev)(±1) = b(0)b(1), (b*b_rev)(±2) = 0 -> supp(b) subseteq {0, 1}!
    # What about continuous box I + [0, w]^d in (R/nZ)^d? Disjoint iff w <= 1 -> vol 1 -> bound (n/2)^d.
    # Check exact fractional cube packing for B = {0,1}^d:
    #   max sum w_x s.t. (w * 1_B)(z) <= 1 for all z  =>  sum w_x <= n^d / 2^d (exact, no tighter!).
    # Check exact Lovasz dual body bound:
    #   max sum w_x s.t. sum_{x,y} w_x w_y M(x,y) >= 0 (or Q_hat >= 0) => vartheta(C_n)^d.
    theta = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    half_cube_base = n / 2.0
    # Check 1D continuous triangle/hat density: for 2-shift {0, 1}, density = 2/n.
    # Check exact weighted 2-point half-cube autocorrelation bound via CLARABEL on 1D C_n:
    # Maximize (1^T v)^2 / ||v||_2^2? No: B_1(x) = 1_B(x) has hat B_1(k) = 1 + exp(-2 pi i k / n).
    # For a general subset B of Z_n with (B - B) subseteq {-1, 0, 1}, |B| <= 2.
    # For a nonnegative measure mu on Z_n with (supp mu - supp mu) subseteq {-1, 0, 1}, max (sum mu)^2 / max_z (mu * mu_rev)(z) = 2.
    # Wait: what about a *signed* or *multi-coord* body B in Z_n^2? Any B with (B - B) subseteq {-1,0,1}^2 has B subseteq a + {0,1}^2, |B| <= 4!
    return {
        "n": n,
        "half_cube_base_n_over_2": half_cube_base,
        "theta_exact": theta,
        "gap_half_cube_minus_theta": half_cube_base - theta,
        "proof_note": (
            f"Any set B in Z_{n}^d with (B - B) subseteq {{-1,0,1}}^d has diameter <= 1 in every "
            f"coordinate (for {n} >= 4), so B is contained in some translate a + {{0,1}}^d and |B| <= 2^d. "
            f"Thus unweighted/weighted disjoint-translate packing in Z_{n}^d yields at best |I| <= ({n}/2)^d "
            f"= {half_cube_base:.6f}^d, strictly weaker than vartheta(C_{n})^d = {theta:.6f}^d."
        ),
    }


# ---------------------------------------------------------------------------
# Test 3: Higher-Moment (p = 2, 3, 4) Bonami-Beckner Noise Stability T_rho
# ---------------------------------------------------------------------------
def bernoulli_noise_moments(mu1: float, d: int, rho: float) -> dict[str, float]:
    """Exact moments for Ber(mu1)^{otimes d} under depolarizing channel T_rho."""
    v1 = rho + (1.0 - rho) * mu1
    v0 = (1.0 - rho) * mu1
    m2_1 = mu1 * (v1**2) + (1.0 - mu1) * (v0**2)
    m3_1 = mu1 * (v1**3) + (1.0 - mu1) * (v0**3)
    m4_1 = mu1 * (v1**4) + (1.0 - mu1) * (v0**4)
    t3_1 = mu1 * (v1**2)
    s_rho_1 = mu1 * v1  # == mu1^2 + rho * mu1 * (1 - mu1)
    m2 = m2_1**d
    m3 = m3_1**d
    m4 = m4_1**d
    t3 = t3_1**d
    s_rho = s_rho_1**d
    mu = mu1**d
    return {
        "L2": float(m2 ** 0.5),
        "L3": float(m3 ** (1.0 / 3.0)),
        "L4": float(m4 ** 0.25),
        "M2_L2sq": float(m2),
        "S_rho": float(s_rho),
        "M3": float(m3),
        "M4": float(m4),
        "T3_star": float(t3),
        "rev_hc_escape": float(mu - s_rho),
    }


def exact_zn_hypercontractive_rho_2_to_q(n: int, q: float) -> dict[str, float]:
    """Exact hypercontractive threshold rho*(2, q; n) for depolarizing T_rho on uniform Z_n.

    Maximizes ||T_rho f||_q / ||f||_2 over f in R^n \\ {0}. By convexity/symmetry, we search
    both 2-valued functions (1 atom vs n-1 atoms) and general n-vectors with multi-start optimization.
    """
    def ratio_for_rho(rho: float) -> float:
        def neg_ratio_2val(a: float) -> float:
            # f = [1 + a*(n-1), 1 - a, ..., 1 - a] (mean 1)
            v_hi = 1.0 + a * (n - 1)
            v_lo = 1.0 - a
            t_hi = rho * v_hi + (1.0 - rho)
            t_lo = rho * v_lo + (1.0 - rho)
            num = ((abs(t_hi) ** q + (n - 1) * (abs(t_lo) ** q)) / n) ** (1.0 / q)
            den = ((v_hi**2 + (n - 1) * (v_lo**2)) / n) ** 0.5
            return -float(num / den)

        # Dense grid + brent refinement over a in [-2, 10]
        best = 1.0
        for a in np.linspace(-1.0 / (n - 1) + 1e-6, 15.0, 200):
            best = max(best, -neg_ratio_2val(float(a)))
        for lo, hi in [(0.0, 2.0), (0.0, 1.0), (1.0, 10.0), (-1.0 / (n - 1) + 1e-6, 0.0)]:
            r = optimize.minimize_scalar(neg_ratio_2val, bounds=(lo, hi), method="bounded")
            best = max(best, -float(r.fun))
        # Multi-start full n-dimensional check
        rng = np.random.default_rng(100 * n + int(round(10 * q)))
        for _ in range(12):
            f0 = rng.normal(size=n)
            f0[0] += 2.0

            def obj(f: np.ndarray) -> float:
                mean = np.mean(f)
                tf = rho * f + (1.0 - rho) * mean
                num = np.mean(np.abs(tf) ** q) ** (1.0 / q)
                den = np.mean(f**2) ** 0.5
                return -float(num / max(den, 1e-15))

            r = optimize.minimize(obj, f0, method="BFGS")
            best = max(best, -float(r.fun))
        return best

    # Binary search largest rho in (0, 1) with ratio_for_rho(rho) <= 1 + 1e-10
    lo, hi = 0.05, 0.999
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if ratio_for_rho(mid) <= 1.0 + 1e-9:
            lo = mid
        else:
            hi = mid
    # Check Oleszkiewicz (2003) closed form for p=2, q=4 on Ber(1/n):
    # (1 - 2/n) / (2/n) ... for q=4, exact 2-point formula:
    # rho^*(2, 4; alpha) = sqrt((alpha*(1-alpha)) / (alpha^3 + (1-alpha)^3))?
    # Let's report exact residual at lo and hi without assuming an unverified formula!
    return {
        "n": n,
        "q": q,
        "rho_star": float(lo),
        "ratio_at_lo": float(ratio_for_rho(lo)),
        "ratio_at_hi": float(ratio_for_rho(hi)),
    }


def run_test3_code(
    name: str,
    n: int,
    d: int,
    pts: list[tuple[int, ...]],
    theta_1: float,
) -> dict[str, Any]:
    M = len(pts)
    N = n**d
    mu = M / N
    mu1 = mu ** (1.0 / d)
    mu1_theta = theta_1 / n
    shape = (n,) * d
    x = indicator_tensor(n, d, pts)
    fx = np.fft.rfftn(x)

    # Exact Hamming-1 slice degree distribution (the rho -> 1 limit of T_3!)
    # For each axis ax, count fibers of x along axis ax; a vertex v in I gets (fiber_count - 1) H=1 neighbors on axis ax.
    deg_h1 = np.zeros(shape, dtype=np.int32)
    for ax in range(d):
        s = x.sum(axis=ax, keepdims=True)
        deg_h1 += np.rint(s).astype(np.int32) - np.rint(x).astype(np.int32)
    arr_pts = np.asarray(pts, dtype=np.intp)
    deg_on_I = deg_h1[tuple(arr_pts.T)].astype(np.float64)
    h1_deg_mean = float(np.mean(deg_on_I))
    h1_deg_var = float(np.var(deg_on_I))
    h1_deg_max = float(np.max(deg_on_I))
    h1_deg_min = float(np.min(deg_on_I))

    rows: list[dict[str, Any]] = []
    for rho in RHOS:
        # T_rho 1D DFT multiplier: [1, rho, rho, ..., rho]
        t1d = np.full(n, rho, dtype=np.float64)
        t1d[0] = 1.0
        Tr = rfftn_conv_1d_tensor(fx, shape, t1d)

        # Verify direct formula on small C_5^2 / C_7^2
        direct_err = None
        if N <= 50:
            # Direct kernel (rho + (1-rho)/n)^{d - dH} * ((1-rho)/n)^{dH}
            p_same = rho + (1.0 - rho) / n
            p_diff = (1.0 - rho) / n
            grid = np.argwhere(np.ones(shape, dtype=bool))
            diff = grid[:, None, :] != arr_pts[None, :, :]
            dH = np.sum(diff, axis=2)
            Tr_dir = np.sum((p_same ** (d - dH)) * (p_diff**dH), axis=1).reshape(shape)
            direct_err = float(np.max(np.abs(Tr - Tr_dir)))
            assert direct_err < 1e-13, f"T_rho mismatch {direct_err}"

        # Moments under uniform probability measure E[.]
        L2 = float(np.mean(Tr**2) ** 0.5)
        L3 = float(np.mean(Tr**3) ** (1.0 / 3.0))
        L4 = float(np.mean(Tr**4) ** 0.25)
        S_rho = float(np.mean(x * Tr))
        # Semigroup check: E[1_I * T_{rho^2} 1_I] == E[(T_rho 1_I)^2]
        # (We check E[(T_rho 1_I)^2] == S_{rho^2} by computing S_{rho} separately!)
        T3_star = float(np.mean(x * (Tr**2)))
        rev_escape = float(np.mean(x * (1.0 - Tr)))  # == <1_I, T_rho 1_{I^c}>
        rev_err = float(abs(rev_escape - (mu - S_rho)))

        # Comparisons against Ber(mu1)^d and Ber(theta_1/n)^d
        b_mu = bernoulli_noise_moments(mu1, d, rho)
        b_th = bernoulli_noise_moments(mu1_theta, d, rho)

        # Reverse hypercontractivity reference: mu^alpha * (1 - mu)^beta with alpha = beta = 1/(1 - rho)
        # Note: for standard Boolean reverse HC, (1-p)(1-q) >= rho^2 => with p = q = 1 - rho, 1/p = 1/(1-rho)
        p_rev = 1.0 - rho
        rev_hc_ref_sym = float((mu ** (1.0 / p_rev)) * ((1.0 - mu) ** (1.0 / p_rev)))
        rev_hc_ratio_indep = float(rev_escape / (mu * (1.0 - mu)))

        # Per-coordinate base ratios (exponent ratios!)
        rows.append({
            "rho": rho,
            "L2": L2,
            "L3": L3,
            "L4": L4,
            "S_rho": S_rho,
            "T3_star": T3_star,
            "rev_escape": rev_escape,
            "rev_escape_over_mu": float(rev_escape / mu),
            "rev_escape_over_mu_1m_mu": rev_hc_ratio_indep,
            "rev_hc_sym_ref": rev_hc_ref_sym,
            "rev_escape_over_sym_ref": float(rev_escape / rev_hc_ref_sym) if rev_hc_ref_sym > 0 else None,
            "direct_err": direct_err,
            "rev_identity_err": rev_err,
            "vs_Ber_mu": {
                "L2_base_ratio": float((L2 / b_mu["L2"]) ** (1.0 / d)),
                "L3_base_ratio": float((L3 / b_mu["L3"]) ** (1.0 / d)),
                "L4_base_ratio": float((L4 / b_mu["L4"]) ** (1.0 / d)),
                "T3_base_ratio": float((T3_star / b_mu["T3_star"]) ** (1.0 / d)),
                "S_rho_base_ratio": float((S_rho / b_mu["S_rho"]) ** (1.0 / d)),
                "rev_escape_ratio": float(rev_escape / b_mu["rev_hc_escape"]),
                "L3_raw_ratio": float(L3 / b_mu["L3"]),
                "L4_raw_ratio": float(L4 / b_mu["L4"]),
                "T3_raw_ratio": float(T3_star / b_mu["T3_star"]),
            },
            "vs_Ber_theta": {
                "L2_base_ratio": float((L2 / b_th["L2"]) ** (1.0 / d)),
                "L3_base_ratio": float((L3 / b_th["L3"]) ** (1.0 / d)),
                "L4_base_ratio": float((L4 / b_th["L4"]) ** (1.0 / d)),
                "T3_base_ratio": float((T3_star / b_th["T3_star"]) ** (1.0 / d)),
                "S_rho_base_ratio": float((S_rho / b_th["S_rho"]) ** (1.0 / d)),
                "rev_escape_ratio": float(rev_escape / b_th["rev_hc_escape"]),
            },
            "Ber_mu_ref": b_mu,
            "Ber_theta_ref": b_th,
        })

    # Verify T_rho semigroup property: E[(T_0.5 1_I)^2] == S_{0.25}
    t05 = np.full(n, 0.5, dtype=np.float64); t05[0] = 1.0
    t025 = np.full(n, 0.25, dtype=np.float64); t025[0] = 1.0
    Tr05 = rfftn_conv_1d_tensor(fx, shape, t05)
    Tr025 = rfftn_conv_1d_tensor(fx, shape, t025)
    semigroup_err = float(abs(np.mean(Tr05**2) - np.mean(x * Tr025)))

    return {
        "name": name,
        "n": n,
        "d": d,
        "M": M,
        "N": N,
        "rho_code": float(M ** (1.0 / d)),
        "mu": float(mu),
        "mu1": float(mu1),
        "semigroup_err_05_025": semigroup_err,
        "h1_slice_degree": {
            "min": h1_deg_min,
            "mean": h1_deg_mean,
            "max": h1_deg_max,
            "var": h1_deg_var,
            "mean_over_d": float(h1_deg_mean / d),
            "second_moment_over_d2": float(np.mean(deg_on_I**2) / (d**2)),
        },
        "by_rho": rows,
    }


# ---------------------------------------------------------------------------
# Main runner
# ---------------------------------------------------------------------------
def run_all(verify_only: bool = False) -> dict[str, Any]:
    t_start = time.perf_counter()

    # 1. Exact Lovasz primal-dual derivation & verification
    kern5 = derive_lovasz_kernels(5)
    kern7 = derive_lovasz_kernels(7)
    assert kern5["duality_gap"] < 1e-10
    assert kern7["duality_gap"] < 1e-10
    assert kern5["residuals"]["max_abs_M_vs_exact"] < 1e-9
    assert kern7["residuals"]["max_abs_M_vs_exact"] < 1e-9
    assert kern5["residuals"]["max_abs_nZ_vs_exact"] < 1e-9
    assert kern7["residuals"]["max_abs_nZ_vs_exact"] < 1e-9

    # 2. Load & verify ALL codes
    c5_2_lin = build_c5_linear(2)
    c5_4_lin = build_c5_linear(4)
    c5_4_kf = cs.c5_nonlinear_keyed_flat_4d()
    assert verify_is_coords(c5_2_lin, 5, 2)[0]
    assert verify_is_coords(c5_4_lin, 5, 4)[0]
    assert verify_is_coords(c5_4_kf, 5, 4)[0]

    c7_2_pts = build_c7_d2_optimal()
    c7_codes: list[tuple[str, int, list[tuple[int, ...]], str]] = [
        ("C7_d2_M10", 2, c7_2_pts, "MILP_exact"),
    ]
    seed_manifest: dict[str, dict[str, Any]] = {}
    for d in (3, 4, 5, 6, 7):
        p = SEED_PATHS[d]
        pts = load_seed(p)
        ok, conf = verify_is_coords(pts, 7, d)
        assert ok, f"Seed {p} failed verification (conflicts={conf})"
        name = f"C7_d{d}_M{len(pts)}"
        c7_codes.append((name, d, pts, str(p.relative_to(REPO_ROOT))))
        seed_manifest[name] = {
            "path": str(p.relative_to(REPO_ROOT)),
            "sha256_prefix": sha256_prefix(p),
            "d": d,
            "M": len(pts),
            "conflicts": conf,
        }

    # Unstructured random greedy maximal IS controls (for distinguishing universal vs code-specific)
    rand_c7_d4 = random_greedy_maximal_is(7, 4, seed=42)
    rand_c7_d5 = random_greedy_maximal_is(7, 5, seed=42)

    all_c5 = [
        ("C5_d2_lin", 2, c5_2_lin),
        ("C5_d4_lin", 4, c5_4_lin),
        ("C5_d4_kf", 4, c5_4_kf),
    ]

    if verify_only:
        res_path = HERE / "results.json"
        if not res_path.exists():
            raise FileNotFoundError(f"Missing {res_path}; run without --verify-only first.")
        saved = json.loads(res_path.read_text())
        # Verify strict JSON roundtrip + re-verify seeds + spot-check exact numbers on C5_4_kf & C7_d4_M108
        t1_kf = run_test1_code("C5_d4_kf", 5, 4, c5_4_kf, kern5, do_direct_energy=True)
        t1_d4 = run_test1_code("C7_d4_M108", 7, 4, c7_codes[2][2], kern7, do_direct_energy=True)
        t2_d3 = run_test2_code("C7_d3_M33", 7, 3, c7_codes[1][2], do_alpha_R=True, do_vartheta_R=True)
        t3_d4 = run_test3_code("C7_d4_M108", 7, 4, c7_codes[2][2], kern7["theta_exact"])

        saved_t1_kf = next(r for r in saved["test1"]["c5_codes"] if r["name"] == "C5_d4_kf")
        saved_t1_d4 = next(r for r in saved["test1"]["c7_codes"] if r["name"] == "C7_d4_M108")
        saved_t2_d3 = next(r for r in saved["test2"]["c7_codes"] if r["name"] == "C7_d3_M33")
        saved_t3_d4 = next(r for r in saved["test3"]["c7_codes"] if r["name"] == "C7_d4_M108")

        checks = {
            "kf_fQ_inf_diff": abs(t1_kf["f_Q"]["lp_diff"]["inf"] - saved_t1_kf["f_Q"]["lp_diff"]["inf"]),
            "kf_fP0_inf_diff": abs(t1_kf["f_P0"]["lp_diff"]["inf"] - saved_t1_kf["f_P0"]["lp_diff"]["inf"]),
            "d4_E_fourier_diff": abs(t1_d4["E_fourier"] - saved_t1_d4["E_fourier"]),
            "d4_gP0_L2_diff": abs(t1_d4["g_P0"]["lp_diff"]["2"] - saved_t1_d4["g_P0"]["lp_diff"]["2"]),
            "d3_R_alpha_match": t2_d3["R_graph"]["alpha"] == saved_t2_d3["R_graph"]["alpha"],
            "d3_R_vartheta_diff": abs(t2_d3["R_graph"]["vartheta"] - saved_t2_d3["R_graph"]["vartheta"]),
            "d4_T3_rho05_diff": abs(t3_d4["by_rho"][2]["T3_star"] - saved_t3_d4["by_rho"][2]["T3_star"]),
            "d4_rev_rho05_diff": abs(t3_d4["by_rho"][2]["rev_escape"] - saved_t3_d4["by_rho"][2]["rev_escape"]),
        }
        assert checks["kf_fQ_inf_diff"] < 1e-13
        assert checks["kf_fP0_inf_diff"] < 1e-13
        assert checks["d4_E_fourier_diff"] < 1e-6
        assert checks["d4_gP0_L2_diff"] < 1e-13
        assert checks["d3_R_alpha_match"]
        assert checks["d3_R_vartheta_diff"] < 1e-9
        assert checks["d4_T3_rho05_diff"] < 1e-13
        assert checks["d4_rev_rho05_diff"] < 1e-13
        print(json.dumps({"verify_only": "PASS", "checks": checks, "elapsed_s": round(time.perf_counter() - t_start, 3)}, indent=2))
        return checks

    # 3. Full Test 1
    t1_c5 = [run_test1_code(nm, 5, d, pts, kern5, do_direct_energy=True) for nm, d, pts in all_c5]
    t1_c7 = [
        run_test1_code(nm, 7, d, pts, kern7, do_direct_energy=(d <= 5))
        for nm, d, pts, _ in c7_codes
    ]
    t1_rand = [
        run_test1_code("rand_IS_C7_d4", 7, 4, rand_c7_d4, kern7, do_direct_energy=True),
        run_test1_code("rand_IS_C7_d5", 7, 5, rand_c7_d5, kern7, do_direct_energy=True),
    ]
    t1_sd = [s_d_test1_metrics(d, kern7) for d in (2, 3, 4, 5, 6, 7)]

    # Scaling rates on C_7^d (d = 2..7 and d = 4..7)
    ds_all = [r["d"] for r in t1_c7]
    ds_hi = [r["d"] for r in t1_c7 if r["d"] >= 4]
    t1_scaling = {
        "d_range_all": ds_all,
        "d_range_hi": ds_hi,
        "f_Q_lp_diff_2_all": fit_exp_base(ds_all, [r["f_Q"]["lp_diff"]["2"] for r in t1_c7]),
        "f_Q_lp_diff_inf_all": fit_exp_base(ds_all, [r["f_Q"]["lp_diff"]["inf"] for r in t1_c7]),
        "g_Q_lp_diff_2_all": fit_exp_base(ds_all, [r["g_Q"]["lp_diff"]["2"] for r in t1_c7]),
        "g_Q_lp_diff_2_hi": fit_exp_base(ds_hi, [r["g_Q"]["lp_diff"]["2"] for r in t1_c7 if r["d"] >= 4]),
        "g_Q_lp_diff_inf_all": fit_exp_base(ds_all, [r["g_Q"]["lp_diff"]["inf"] for r in t1_c7]),
        "g_P0_lp_diff_2_all": fit_exp_base(ds_all, [r["g_P0"]["lp_diff"]["2"] for r in t1_c7]),
        "g_P0_lp_diff_2_hi": fit_exp_base(ds_hi, [r["g_P0"]["lp_diff"]["2"] for r in t1_c7 if r["d"] >= 4]),
        "g_P0_lp_neg_2_all": fit_exp_base(ds_all, [r["g_P0"]["lp_neg"]["2"] for r in t1_c7]),
        "g_P0_lp_neg_1_all": fit_exp_base(ds_all, [r["g_P0"]["lp_neg"]["1"] for r in t1_c7]),
        "g_P0_lp_neg_inf_all": fit_exp_base(ds_all, [r["g_P0"]["lp_neg"]["inf"] for r in t1_c7]),
        "f_M_lp_diff_2_all": fit_exp_base(ds_all, [r["f_M"]["lp_diff"]["2"] for r in t1_c7]),
        "f_M_lp_neg_2_all": fit_exp_base(ds_all, [r["f_M"]["lp_neg"]["2"] for r in t1_c7]),
        "E_over_M3_all": fit_exp_base(ds_all, [r["E_over_M3"] for r in t1_c7]),
        "E_over_M2_all": fit_exp_base(ds_all, [r["E_over_M2"] for r in t1_c7]),
        "E_over_cs_hi": fit_exp_base(ds_hi, [r["E_over_cs"] for r in t1_c7 if r["d"] >= 4]),
        "fourier_L1_sum_over_M_all": fit_exp_base(ds_all, [r["fourier_lp_sum_over_M"]["1"] for r in t1_c7]),
        "fourier_L3_sum_over_M_all": fit_exp_base(ds_all, [r["fourier_lp_sum_over_M"]["3"] for r in t1_c7]),
        "fourier_L4_sum_over_M_all": fit_exp_base(ds_all, [r["fourier_lp_sum_over_M"]["4"] for r in t1_c7]),
        "peak_p_hat_over_M_hi": fit_exp_base(ds_hi, [r["peak_nz_mode"]["p_hat_over_M"] for r in t1_c7 if r["d"] >= 4]),
        "sd_E_over_M3_all": fit_exp_base(ds_all, [r["E_over_M3"] for r in t1_sd]),
        "sd_fourier_L1_sum_over_M_all": fit_exp_base(ds_all, [r["fourier_lp_sum_over_M"]["1"] for r in t1_sd]),
    }

    # 4. Full Test 2
    t2_c5 = [
        run_test2_code("C5_d2_lin", 5, 2, c5_2_lin, do_alpha_R=True, do_vartheta_R=True),
        run_test2_code("C5_d4_lin", 5, 4, c5_4_lin, do_alpha_R=True, do_vartheta_R=False),
        run_test2_code("C5_d4_kf", 5, 4, c5_4_kf, do_alpha_R=True, do_vartheta_R=False),
    ]
    t2_c7 = [
        run_test2_code(nm, 7, d, pts, do_alpha_R=(d <= 3), do_vartheta_R=(d <= 3))
        for nm, d, pts, _ in c7_codes
    ]
    t2_rand = [
        run_test2_code("rand_IS_C7_d4", 7, 4, rand_c7_d4, do_alpha_R=False, do_vartheta_R=False),
        run_test2_code("rand_IS_C7_d5", 7, 5, rand_c7_d5, do_alpha_R=False, do_vartheta_R=False),
    ]
    t2_sd = [kappa_s_d_closed_form(d, kern7) for d in (2, 3, 4, 5, 6, 7)]
    t2_packing_notes = {
        "C5": check_enlarged_body_packing(5),
        "C7": check_enlarged_body_packing(7),
    }

    # 5. Full Test 3
    t3_c5 = [run_test3_code(nm, 5, d, pts, kern5["theta_exact"]) for nm, d, pts in all_c5]
    t3_c7 = [run_test3_code(nm, 7, d, pts, kern7["theta_exact"]) for nm, d, pts, _ in c7_codes]
    t3_rand = [
        run_test3_code("rand_IS_C7_d4", 7, 4, rand_c7_d4, kern7["theta_exact"]),
        run_test3_code("rand_IS_C7_d5", 7, 5, rand_c7_d5, kern7["theta_exact"]),
    ]
    hc_thresholds = {
        "C5_rho_2_3": exact_zn_hypercontractive_rho_2_to_q(5, 3.0),
        "C5_rho_2_4": exact_zn_hypercontractive_rho_2_to_q(5, 4.0),
        "C7_rho_2_3": exact_zn_hypercontractive_rho_2_to_q(7, 3.0),
        "C7_rho_2_4": exact_zn_hypercontractive_rho_2_to_q(7, 4.0),
    }

    # Strip internal numpy arrays before saving JSON
    def strip_arrays(k: dict[str, Any]) -> dict[str, Any]:
        return {kk: vv for kk, vv in k.items() if kk != "_arrays"}

    payload = {
        "meta": {
            "team": "Alpha-Global-Face-Entropy-And-Fourier",
            "chunk": 15,
            "elapsed_s": float(time.perf_counter() - t_start),
            "python": sys.version,
            "numpy": np.__version__,
            "seeds_verified": seed_manifest,
            "c7_d2_optimal_witness": [list(p) for p in c7_2_pts],
            "c5_4d_keyed_flat_witness": [list(p) for p in c5_4_kf],
            "rhos": RHOS,
            "lp_values": LP_VALUES,
        },
        "lovasz_kernels": {
            "C5": strip_arrays(kern5),
            "C7": strip_arrays(kern7),
        },
        "test1": {
            "c5_codes": t1_c5,
            "c7_codes": t1_c7,
            "random_is_controls": t1_rand,
            "s_d_vartheta": t1_sd,
            "scaling_rates": t1_scaling,
        },
        "test2": {
            "c5_codes": t2_c5,
            "c7_codes": t2_c7,
            "random_is_controls": t2_rand,
            "s_d_vartheta_kissing": t2_sd,
            "packing_bounds": t2_packing_notes,
        },
        "test3": {
            "c5_codes": t3_c5,
            "c7_codes": t3_c7,
            "random_is_controls": t3_rand,
            "zn_hypercontractive_thresholds": hc_thresholds,
        },
    }

    clean = sanitize_json(payload)
    out_path = HERE / "results.json"
    out_path.write_text(json.dumps(clean, indent=2, allow_nan=False) + "\n")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes) in {time.perf_counter() - t_start:.2f}s")
    return clean


def main() -> int:
    ap = argparse.ArgumentParser(description="Chunk 15 Alpha-Global-Face-Entropy-And-Fourier")
    ap.add_argument("--verify-only", action="store_true", help="Spot-verify saved results.json without overwriting")
    args = ap.parse_args()
    run_all(verify_only=args.verify_only)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
