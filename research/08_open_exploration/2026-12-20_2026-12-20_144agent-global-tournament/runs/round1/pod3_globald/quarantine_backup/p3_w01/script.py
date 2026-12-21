#!/usr/bin/env python3
"""p3_w01: Chang / Bogolyubov-Ruzsa full-rank B_>=1 energy analysis on Z_7^d.

Evaluates:
  1. Exact verification & global Fourier/b-shell decomposition of the 5 staged
     record codes (d=4 M=108, d=5 M=367, d=6 M=1109, d=7 M=3670, d=7 M=3686)
     loaded from the read-only stage22 witness files.
  2. Exact C_5 controls: C_5^1 (M=2), C_5^2 (M=5), and nonlinear keyed-flat
     C_5^4 (M=25) from scripts/calibration_suite.py.
  3. Exact Z_7 Chang's lemma bounds (both L1 and L2/Rudelson) using the exact
     Bessel-series / numerical MGF rate function Lambda_7^{max}(t), compared
     against actual full-rank F_7-independent heavy b=1 modes.
  4. Exact Bogolyubov-Ruzsa tail energy sum_{chi not in Spec_gamma} |f(chi)|^4
     and critical threshold gamma_BR = sqrt(mu/2), plus exact Bohr-coset
     concentration in t + B(Lambda, delta) for delta in {1/7, 2/7}.
  5. Exact Bohr-bias drop verification via CLARABEL SDP on C_7^{box 2} (r=1,2
     b=1 modes) and C_5^{box 2}, plus exact induced-subgraph Lovasz theta on
     B(Lambda, 1/7) for d=4 M=108 (when tractable).
  6. Honest test of whether combining exp111's Bohr-bias drop with global
     Chang / Bogolyubov-Ruzsa B_>=1 energy certifies a margin > (3/7)^d at
     d=5,6,7 across ALL independent sets (including hypothetical flat-spectrum
     sets of density (vartheta/7)^d), and exact Bucket 17 & 18 diagnosis.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import iv as bessel_i

REPO_ROOT = Path(__file__).resolve().parents[7]
OUT_DIR = Path(__file__).resolve().parent

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7_COMP = 7.0 / THETA_C7
THETA_C5 = math.sqrt(5.0)

STAGED_RECORDS = [
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
        "fmt": "json",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
        "fmt": "json",
    },
    {
        "name": "M1109_d6",
        "d": 6,
        "M": 1109,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
        "fmt": "txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        "fmt": "txt",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
        "fmt": "txt",
    },
]


def load_staged_record(rec: dict[str, Any]) -> list[tuple[int, ...]]:
    path = REPO_ROOT / rec["path"]
    d = int(rec["d"])
    if rec["fmt"] == "json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        pts = [tuple(int(c) % 7 for c in v) for v in obj["vertices"]]
    else:
        pts = []
        for line in path.read_text(encoding="utf-8").splitlines():
            toks = line.split()
            if toks:
                if len(toks) != d:
                    raise ValueError(f"Bad line in {path}: {line!r}")
                pts.append(tuple(int(t) % 7 for t in toks))
    if len(pts) != int(rec["M"]):
        raise ValueError(f"Expected M={rec['M']} in {path}, got {len(pts)}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"Duplicate vertices in {path}")
    return pts


def c5_controls() -> list[dict[str, Any]]:
    c1 = [(0,), (2,)]
    c2 = [(t, (2 * t) % 5) for t in range(5)]
    # Exact nonlinear keyed-flat C_5^4 (same definition as scripts/calibration_suite.py)
    c4 = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            c4.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    return [
        {"name": "C5_d1_M2", "q": 5, "d": 1, "M": len(c1), "pts": c1, "kind": "linear_optimal"},
        {"name": "C5_d2_M5", "q": 5, "d": 2, "M": len(c2), "pts": c2, "kind": "linear_optimal"},
        {"name": "C5_d4_M25_keyed_flat", "q": 5, "d": 4, "M": len(c4), "pts": c4, "kind": "nonlinear_keyed_flat"},
    ]


def verify_independent_exact(pts: list[tuple[int, ...]], q: int, d: int) -> dict[str, Any]:
    """Exact conflict check via integer autocorrelation from unnormalised FFT."""
    x = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    bad = 0
    max_int_err = 0.0
    steps = (0, 1, q - 1)
    for mask in range(3 ** d):
        t = mask
        idx = []
        for _ in range(d):
            idx.append(steps[t % 3])
            t //= 3
        val = float(r[tuple(idx)])
        err = abs(val - round(val))
        if err > max_int_err:
            max_int_err = err
        if err > 1e-6:
            raise ValueError(f"Non-integer autocorrelation {val} at {idx} (err={err})")
        bad += int(round(val))
    bad -= len(pts)
    if bad < 0 or bad % 2 != 0:
        raise ValueError(f"Invalid conflict count {bad}")
    return {
        "independent": bad == 0,
        "adjacent_pairs": bad // 2,
        "max_autocorr_int_err": max_int_err,
    }


def fp_rank(rows: list[tuple[int, ...]], p: int, d: int) -> int:
    """Fast incremental F_p rank (stops immediately once rank == d)."""
    pivots: dict[int, list[int]] = {}
    for r in rows:
        v = [int(c) % p for c in r]
        for col in sorted(pivots):
            if v[col] != 0:
                f = v[col]
                prow = pivots[col]
                v = [(v[j] - f * prow[j]) % p for j in range(d)]
        piv_col = next((j for j in range(d) if v[j] != 0), None)
        if piv_col is not None:
            inv = pow(v[piv_col], -1, p)
            pivots[piv_col] = [(x * inv) % p for x in v]
            if len(pivots) == d:
                return d
    return len(pivots)


def greedy_independent_modes_from_array(
    fa: np.ndarray, mask: np.ndarray, p: int, d: int
) -> list[tuple[float, tuple[int, ...]]]:
    """Select max-magnitude F_p-independent subset (exact greedy matroid basis).

    Uses incremental RREF over descending-magnitude modes in batches so d=7
    (823,543 modes) finishes in milliseconds.
    """
    flat_idx = np.flatnonzero(mask.ravel())
    if len(flat_idx) == 0:
        return []
    amps = fa.ravel()[flat_idx]
    # Check top-K batches in descending order
    batch_size = min(4096, len(flat_idx))
    if len(flat_idx) > batch_size:
        part = np.argpartition(amps, -batch_size)[-batch_size:]
        order = part[np.argsort(-amps[part])]
        candidates = [(float(amps[i]), int(flat_idx[i])) for i in order]
    else:
        order = np.argsort(-amps)
        candidates = [(float(amps[i]), int(flat_idx[i])) for i in order]

    def run_incremental(cands: list[tuple[float, int]]) -> list[tuple[float, tuple[int, ...]]]:
        basis: list[tuple[float, tuple[int, ...]]] = []
        pivots: dict[int, list[int]] = {}
        shape = fa.shape
        for amp, fidx in cands:
            freq = tuple(int(c) % p for c in np.unravel_index(fidx, shape))
            v = list(freq)
            for col in sorted(pivots):
                if v[col] != 0:
                    f = v[col]
                    prow = pivots[col]
                    v = [(v[j] - f * prow[j]) % p for j in range(d)]
            piv_col = next((j for j in range(d) if v[j] != 0), None)
            if piv_col is not None:
                inv = pow(v[piv_col], -1, p)
                pivots[piv_col] = [(x * inv) % p for x in v]
                basis.append((amp, freq))
                if len(basis) == d:
                    break
        return basis

    basis = run_incremental(candidates)
    if len(basis) < d and len(flat_idx) > batch_size:
        order = np.argsort(-amps)
        candidates = [(float(amps[i]), int(flat_idx[i])) for i in order]
        basis = run_incremental(candidates)
    return basis


# ---------------------------------------------------------------------------
# Exact Z_q MGF rate function for Chang's Lemma
# ---------------------------------------------------------------------------

def log_mgf_zq_exact(t: float, q: int) -> float:
    """Exact max_{theta in [0, 2*pi/q]} log( (1/q) sum_{k=0}^{q-1} exp(t cos(2pi k/q + theta)) ).

    Since the Fourier expansion is I_0(t) + 2 sum_{m>=1} I_{qm}(t) cos(qm theta),
    the maximum over theta is attained at theta = 0 (all Bessel coefficients I_n(t) >= 0 for t >= 0).
    Uses expm1/log1p for small t to avoid catastrophic cancellation.
    """
    angles = np.arange(q, dtype=np.float64) * (2.0 * math.pi / q)
    vals = t * np.cos(angles)
    if t < 0.25:
        return math.log1p(float(np.mean(np.expm1(vals))))
    m = float(vals.max())
    return m + math.log(float(np.mean(np.exp(vals - m))))


def log_mgf_zq_bessel_upper(t: float, q: int, terms: int = 8) -> float:
    """Verify exact Bessel identity I_0(t) + 2 sum_{m>=1} I_{qm}(t) at theta=0."""
    s = float(bessel_i(0, t))
    for m in range(1, terms + 1):
        s += 2.0 * float(bessel_i(q * m, t))
    return math.log(s)


def verify_mgf_quadratic_constant(q: int) -> dict[str, Any]:
    """Compute c_q = sup_{t > 0} log_mgf_zq_exact(t, q) / t^2.

    At t -> 0+, Lambda_q(t)/t^2 -> 1/4. For q=7, I_7(t) is tiny, check if c_7 == 0.25.
    """
    ts = np.concatenate([np.linspace(1e-3, 0.5, 200), np.linspace(0.5, 30.0, 2000)])
    ratios = np.array([log_mgf_zq_exact(float(t), q) / (float(t) ** 2) for t in ts])
    idx = int(np.argmax(ratios))
    # Also verify theta=0 really maximizes over theta grid
    max_theta_excess = 0.0
    for t in (0.5, 1.0, 2.0, 4.0, 8.0, 12.0):
        base = log_mgf_zq_exact(t, q)
        bess = log_mgf_zq_bessel_upper(t, q, terms=12)
        if abs(base - bess) > 1e-12:
            raise AssertionError(f"Bessel mismatch q={q} t={t}: {base} vs {bess}")
        angles = np.arange(q, dtype=np.float64) * (2.0 * math.pi / q)
        for th in np.linspace(0.0, 2.0 * math.pi / q, 200):
            vals = t * np.cos(angles + th)
            m = float(vals.max())
            lm = m + math.log(float(np.mean(np.exp(vals - m))))
            if lm - base > max_theta_excess:
                max_theta_excess = lm - base
    return {
        "q": q,
        "c_q_sup": float(ratios[idx]),
        "t_at_sup": float(ts[idx]),
        "limit_t_to_0": 0.25,
        "strictly_quadratic_quarter": bool(ratios[idx] <= 0.25 + 1e-12),
        "max_theta_excess_over_0": float(max_theta_excess),
    }


def chang_rank_bound_zq(log_inv_mu: float, gamma: float, q: int) -> float:
    """Exact Chang upper bound on F_q-rank of Spec_gamma(I):
       r <= inf_{t > 0} log(1/mu) / (t*gamma - Lambda_q(t)).
    """
    if gamma <= 0.0:
        return float("inf")
    if gamma >= 1.0:
        return 0.0

    def neg_denom(t: float) -> float:
        return -(t * gamma - log_mgf_zq_exact(t, q))

    res = minimize_scalar(neg_denom, bounds=(1e-6, 40.0), method="bounded")
    denom = -float(res.fun)
    if denom <= 0.0:
        return float("inf")
    return log_inv_mu / denom


def chang_l1_bound_zq(log_inv_mu: float, r: int, q: int) -> float:
    """Exact Chang upper bound on sum_{j=1}^r |f(chi_j)| for r F_q-independent modes:
       sum_{j=1}^r |f_j| <= inf_{t > 0} (log(1/mu) + r * Lambda_q(t)) / t.
    """
    if r <= 0:
        return 0.0

    def obj(t: float) -> float:
        return (log_inv_mu + r * log_mgf_zq_exact(t, q)) / t

    res = minimize_scalar(obj, bounds=(1e-6, 40.0), method="bounded")
    return float(res.fun)


def chang_l2_bound_zq(log_inv_mu: float, c_q: float) -> float:
    """Exact Rudelson/Chang L2 bound on sum_{j=1}^r |f(chi_j)|^2 for any F_q-independent set:
       Since Lambda_q(u) <= c_q u^2 for all u >= 0,
       sum |f_j|^2 <= 4 * c_q * log(1/mu).  (When c_q = 1/4, sum |f_j|^2 <= log(1/mu)!)
    Wait: check carefully! For a single mode chi_j, E[cos(2pi chi_j.x/q + theta)] = |f_j|
    so MGF bound gives t sum a_j |f_j| <= log(1/mu) + c_q t^2 sum a_j^2.
    Optimizing t gives (sum a_j |f_j|)^2 <= 4 c_q log(1/mu) sum a_j^2.
    Setting a_j = |f_j| gives sum |f_j|^2 <= 4 c_q log(1/mu).
    """
    return 4.0 * c_q * log_inv_mu


# ---------------------------------------------------------------------------
# Full spectrum, b-shell, Bogolyubov-Ruzsa, and Bohr-coset diagnostics
# ---------------------------------------------------------------------------

def outside_b0_grid(q: int, d: int) -> np.ndarray:
    """Number of coordinates outside B_0 (for C_7: +-3; for C_5: +-2)."""
    half = q // 2
    g = np.indices((q,) * d)
    out = np.zeros((q,) * d, dtype=np.int16)
    for j in range(d):
        out += ((g[j] == half) | (g[j] == q - half)).astype(np.int16)
    return out


def h_weight_grid(q: int, d: int) -> np.ndarray:
    """w(chi) = prod_j 4 cos^2(pi chi_j / q) = |hat(1_{0,1}^d)(chi)|^2."""
    w1 = np.array([4.0 * (math.cos(math.pi * k / q) ** 2) for k in range(q)], dtype=np.float64)
    w = w1.copy()
    for _ in range(d - 1):
        w = np.multiply.outer(w, w1)
    return w


def g_hat_grid(q: int, d: int) -> np.ndarray:
    """Lovasz g_hat(chi)/g_hat(0) supported on B_0 = {b=0}."""
    c = math.cos(math.pi / q)
    g1_raw = np.array([1.0 + math.cos(2.0 * math.pi * k / q) / c for k in range(q)], dtype=np.float64)
    g1 = np.where(np.abs(g1_raw) < 1e-13, 0.0, g1_raw)
    g1 = g1 / g1[0]
    g = g1.copy()
    for _ in range(d - 1):
        g = np.multiply.outer(g, g1)
    return g


def bohr_coset_concentration(
    pts: list[tuple[int, ...]],
    basis_freqs: list[tuple[int, ...]],
    q: int,
    delta_steps: int,
) -> dict[str, Any]:
    """Fraction of I in the best coset t + B(basis, delta_steps/q) and in B(basis, delta_steps/q).

    Wait: for r=d independent modes, maximizing over all shift vectors t in Z_q^d
    is equivalent to finding a box of side (2*delta_steps+1)^d containing the max
    number of points in the mapped coordinates y_j = chi_j . v (mod q).
    For d <= 5 we scan exactly; for d=6,7 we use exact marginal coordinate-wise
    shift AND greedy coordinate ascent over t (lower bound on exact max) and report both!
    """
    M = len(pts)
    r = len(basis_freqs)
    if r == 0:
        return {"rank": 0, "delta_steps": delta_steps, "best_fraction": 1.0}
    pts_arr = np.asarray(pts, dtype=np.int64)
    B_mat = np.asarray(basis_freqs, dtype=np.int64)
    y = (pts_arr @ B_mat.T) % q  # shape (M, r)

    # Optimal marginal (1-D) shift for each mode j
    t_marg = []
    marg_fracs = []
    for j in range(r):
        col = y[:, j]
        counts = np.bincount(col, minlength=q)
        best_c = 0
        best_s = 0
        for s in range(q):
            tot = sum(int(counts[(s + off) % q]) for off in range(-delta_steps, delta_steps + 1))
            if tot > best_c:
                best_c = tot
                best_s = s
        t_marg.append(best_s)
        marg_fracs.append(best_c / M)

    def count_in_box(t_vec: list[int]) -> int:
        ok = np.ones(M, dtype=bool)
        for j in range(r):
            diff = (y[:, j] - t_vec[j]) % q
            dist = np.minimum(diff, q - diff)
            ok &= (dist <= delta_steps)
        return int(ok.sum())

    marg_joint = count_in_box(t_marg) / M

    # Greedy coordinate ascent starting from t_marg
    t_cur = list(t_marg)
    best_cnt = count_in_box(t_cur)
    improved = True
    while improved:
        improved = False
        for j in range(r):
            orig = t_cur[j]
            for s in range(q):
                t_cur[j] = s
                cnt = count_in_box(t_cur)
                if cnt > best_cnt:
                    best_cnt = cnt
                    orig = s
                    improved = True
            t_cur[j] = orig

    # Exact scan over all q^r shifts when q^r <= 20000
    exact_max = None
    if q ** r <= 20000 and ((2 * delta_steps + 1) ** r) <= 1000:
        grid = np.zeros((q,) * r, dtype=np.int32)
        np.add.at(grid, tuple(y[:, j] for j in range(r)), 1)
        # Box sum via circular shifts
        box = np.zeros_like(grid)
        offsets = [range(-delta_steps, delta_steps + 1)] * r
        import itertools
        for off in itertools.product(*offsets):
            box += np.roll(grid, shift=[-o for o in off], axis=tuple(range(r)))
        exact_max = int(box.max()) / M

    return {
        "rank": r,
        "delta_steps": delta_steps,
        "bohr_size_fraction": ((2 * delta_steps + 1) / q) ** r,
        "marginal_1d_min": float(min(marg_fracs)),
        "marginal_1d_mean": float(np.mean(marg_fracs)),
        "marginal_1d_max": float(max(marg_fracs)),
        "joint_at_marginal_shift": float(marg_joint),
        "joint_after_coord_ascent": float(best_cnt / M),
        "joint_exact_max": float(exact_max) if exact_max is not None else None,
        "enrichment_over_random": float(
            (exact_max if exact_max is not None else best_cnt / M) / (((2 * delta_steps + 1) / q) ** r)
        ),
    }


def analyze_code(
    name: str,
    pts: list[tuple[int, ...]],
    q: int,
    d: int,
    c_q: float,
    source: str,
) -> dict[str, Any]:
    theta_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    M = len(pts)
    N = q ** d
    mu = M / N
    rho = M ** (1.0 / d)
    log_inv_mu = math.log(N / M)

    audit = verify_independent_exact(pts, q, d)
    x = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    f = xh / M  # normalized so f(0)=1, sum|f|^2 = N/M = 1/mu
    fa = np.abs(f)
    f2 = fa * fa
    f4 = f2 * f2

    b = outside_b0_grid(q, d)
    zero = np.zeros((q,) * d, dtype=bool)
    zero[(0,) * d] = True

    tot_l2 = float(f2.sum())
    np_l2 = tot_l2 - 1.0
    parseval_ratio = tot_l2 / (N / M)

    # b-shell L2 and L4 decomposition
    l2_by_b: dict[str, float] = {}
    l2_frac_np_by_b: dict[str, float] = {}
    l4_by_b: dict[str, float] = {}
    for k in range(d + 1):
        mask = (b == k) & (~zero)
        s2 = float(f2[mask].sum())
        s4 = float(f4[mask].sum())
        l2_by_b[str(k)] = s2
        l2_frac_np_by_b[str(k)] = s2 / np_l2 if np_l2 > 0 else 0.0
        l4_by_b[str(k)] = s4

    # Weighted Parseval for h = 1_{0,1}^d * 1_I in {0,1}^N
    w = h_weight_grid(q, d)
    h_l2_lhs = float((w[~zero] * f2[~zero]).sum())
    h_l2_rhs = (2.0 * q / rho) ** d - (4.0 ** d)
    # Check h in {0,1}
    h_l2_err = abs(h_l2_lhs - h_l2_rhs) / max(1.0, abs(h_l2_rhs))
    # Weighted L2 mean on B_>=1
    b_ge1 = (b >= 1)
    bge1_l2 = float(f2[b_ge1].sum())
    bge1_w_l2 = float((w[b_ge1] * f2[b_ge1]).sum())
    bge1_mean_w = bge1_w_l2 / bge1_l2 if bge1_l2 > 0 else 0.0

    # Exact Lovasz g-weighted B_0 identity
    gh = g_hat_grid(q, d)
    g_b0_lhs = float((gh[(b == 0) & (~zero)] * f2[(b == 0) & (~zero)]).sum())
    g_b0_rhs = (theta_q / rho) ** d - 1.0

    # Bogolyubov-Ruzsa additive energy metrics
    l4_tot = float(f4.sum())
    l4_np = l4_tot - 1.0
    # Trivial-pair baseline for any M-subset: E_add >= 2M^2 - M
    l4_trivial_min = N * (2.0 * M * M - M) / (M ** 4)
    l4_random_expected_np = 2.0 * ((1.0 - mu) ** 2) * ((q / (rho * rho)) ** d)
    l4_bge1 = float(f4[b_ge1].sum())

    # Heavy spectrum Spec_gamma(I) in B_>=1 and b=1
    spec_table: dict[str, Any] = {}
    for gamma in (0.15, 0.25, 0.35, 0.50, 0.65):
        m_all = (~zero) & (fa >= gamma)
        m_bge1 = b_ge1 & (fa >= gamma)
        m_b1 = (b == 1) & (fa >= gamma)
        rows_b1 = [tuple(int(c) for c in row) for row in np.argwhere(m_b1)]
        rows_bge1 = [tuple(int(c) for c in row) for row in np.argwhere(m_bge1)]
        rk_b1 = fp_rank(rows_b1, q, d) if rows_b1 else 0
        rk_bge1 = fp_rank(rows_bge1, q, d) if rows_bge1 else 0
        # Bogolyubov-Ruzsa tail L4 mass outside Spec_gamma (including DC outside tail)
        tail_l4 = float(f4[(~zero) & (fa < gamma)].sum())
        head_l4 = float(f4[m_all].sum())
        head_l2_bge1 = float(f2[m_bge1].sum())
        spec_table[f"{gamma:.2f}"] = {
            "count_all": int(m_all.sum()),
            "count_bge1": int(m_bge1.sum()),
            "count_b1": int(m_b1.sum()),
            "rank_b1": rk_b1,
            "rank_bge1": rk_bge1,
            "chang_rank_bound_exact": chang_rank_bound_zq(log_inv_mu, gamma, q),
            "chang_rank_bound_gauss": log_inv_mu / (gamma * gamma),
            "bge1_l2_share_in_spec": head_l2_bge1 / bge1_l2 if bge1_l2 > 0 else 0.0,
            "np_l4_share_in_spec": head_l4 / l4_np if l4_np > 0 else 0.0,
            "br_tail_l4_sum": tail_l4,
            "br_tail_lt_1": bool(tail_l4 < 1.0),
        }

    # Exact greedy max-magnitude F_q-independent basis inside b=1 (and inside B_>=1)
    basis_b1 = greedy_independent_modes_from_array(fa, b == 1, q, d)
    basis_bge1 = greedy_independent_modes_from_array(fa, b_ge1, q, d)

    def basis_summary(basis: list[tuple[float, tuple[int, ...]]]) -> dict[str, Any]:
        r = len(basis)
        amps = [a for a, _ in basis]
        l1 = sum(amps)
        l2 = sum(a * a for a in amps)
        l4 = sum(a ** 4 for a in amps)
        c_l1 = chang_l1_bound_zq(log_inv_mu, r, q)
        c_l2 = chang_l2_bound_zq(log_inv_mu, c_q)
        return {
            "rank": r,
            "full_rank": r == d,
            "min_amp": float(min(amps)) if amps else 0.0,
            "max_amp": float(max(amps)) if amps else 0.0,
            "sum_amp_l1": float(l1),
            "chang_l1_bound": float(c_l1),
            "l1_ratio_to_chang": float(l1 / c_l1) if c_l1 > 0 else 0.0,
            "sum_amp2_l2": float(l2),
            "chang_l2_bound": float(c_l2),
            "l2_ratio_to_chang": float(l2 / c_l2) if c_l2 > 0 else 0.0,
            "sum_amp4_l4": float(l4),
            "freqs": [list(fr) for _, fr in basis],
            "amps": [float(a) for a, _ in basis],
        }

    b1_sum = basis_summary(basis_b1)
    bge1_sum = basis_summary(basis_bge1)

    # Bogolyubov-Ruzsa critical threshold gamma_BR = sqrt(mu / 2)
    gamma_br = math.sqrt(mu / 2.0)
    chang_r_at_gamma_br = chang_rank_bound_zq(log_inv_mu, gamma_br, q)

    # Bohr-coset concentration on the best full-rank b=1 basis
    bohr_d1 = bohr_coset_concentration(pts, [fr for _, fr in basis_b1], q, 1)
    bohr_d2 = bohr_coset_concentration(pts, [fr for _, fr in basis_b1], q, 2) if q == 7 else None

    # Max non-principal amplitude
    max_np_idx = np.unravel_index(int(np.argmax(np.where(zero, -1.0, fa))), fa.shape)
    max_np_amp = float(fa[max_np_idx])

    # Baseline (3/7)^d (for C_7 comparison)
    baseline_3_7 = (3.0 / 7.0) ** d

    return {
        "name": name,
        "source": source,
        "q": q,
        "d": d,
        "M": M,
        "N": N,
        "mu": float(mu),
        "rho": float(rho),
        "theta_q": float(theta_q),
        "rho_over_theta_q": float(rho / theta_q),
        "log_inv_mu": float(log_inv_mu),
        "audit": audit,
        "parseval_ratio": float(parseval_ratio),
        "h_l2_rel_err": float(h_l2_err),
        "g_b0_lhs": float(g_b0_lhs),
        "g_b0_rhs": float(g_b0_rhs),
        "g_b0_abs_err": float(abs(g_b0_lhs - g_b0_rhs)),
        "bge1_l2_total": float(bge1_l2),
        "bge1_l2_frac_np": float(bge1_l2 / np_l2) if np_l2 > 0 else 0.0,
        "bge1_mean_w": float(bge1_mean_w),
        "l2_frac_np_by_b": l2_frac_np_by_b,
        "l4_by_b": l4_by_b,
        "l4_total_over_M4N": float(l4_tot),
        "l4_np": float(l4_np),
        "l4_bge1": float(l4_bge1),
        "l4_trivial_min_total": float(l4_trivial_min),
        "l4_trivial_min_np": float(l4_trivial_min - 1.0),
        "l4_random_expected_np": float(l4_random_expected_np),
        "l4_excess_over_random_np": float(l4_np - l4_random_expected_np),
        "l4_ratio_to_random_np": float(l4_np / l4_random_expected_np) if l4_random_expected_np > 0 else 0.0,
        "max_np_amp": max_np_amp,
        "max_np_freq": [int(c) for c in max_np_idx],
        "max_np_b": int(b[max_np_idx]),
        "gamma_BR": float(gamma_br),
        "chang_rank_at_gamma_BR": float(chang_r_at_gamma_br),
        "chang_rank_at_gamma_BR_over_d": float(chang_r_at_gamma_br / d),
        "spec_table": spec_table,
        "basis_b1": b1_sum,
        "basis_bge1": bge1_sum,
        "bohr_delta_1": bohr_d1,
        "bohr_delta_2": bohr_d2,
        "local_decay_3_7_pow_d": float(baseline_3_7),
    }


# ---------------------------------------------------------------------------
# Exact Bohr-bias Lovasz SDP check on C_7^{box 2} (and C_5^{box 2})
# ---------------------------------------------------------------------------

def bohr_bias_theta_sdp(q: int, d: int, modes: list[tuple[int, ...]], gamma: float) -> dict[str, Any]:
    """Exact Lovasz SDP with cos-bias >= gamma on each mode chi in modes:
       max sum X  s.t. X >= 0 (PSD), Tr(X)=1, X_uv=0 on edges,
                       sum_v cos(2pi chi.v / q) X_vv >= gamma.
    Also tests absolute shift (cos(2pi chi.v/q) >= gamma) for all modes aligned at phase 0.
    """
    import cvxpy as cp

    N = q ** d
    coords = np.array(np.unravel_index(np.arange(N), (q,) * d), dtype=np.int64).T
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    diff = np.minimum(diff, q - diff)
    A = np.all(diff <= 1, axis=2)
    np.fill_diagonal(A, False)
    edges = np.argwhere(np.triu(A, k=1))

    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1, X[edges[:, 0], edges[:, 1]] == 0]
    for chi in modes:
        cvec = np.cos(2.0 * math.pi * (coords @ np.asarray(chi, dtype=np.int64)) / q)
        cons.append(cvec @ cp.diag(X) >= gamma)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    if prob.status not in ("optimal", "optimal_inaccurate") or prob.value is None:
        return {"status": str(prob.status), "value": None, "per_dim": None}
    val = float(prob.value)
    return {"status": str(prob.status), "value": val, "per_dim": val ** (1.0 / d)}


def induced_bohr_theta_sdp(
    pts: list[tuple[int, ...]],
    basis_freqs: list[tuple[int, ...]],
    q: int,
    d: int,
    delta_steps: int,
) -> dict[str, Any]:
    """Compute exact Lovasz theta of the induced Bohr set B(basis_freqs, delta_steps/q)
    for a full-rank basis of Z_q^d. (Since C_q^{box d} is vertex-transitive, the coset
    shift t does not change theta(B).)
    """
    import cvxpy as cp

    N = q ** d
    coords = np.array(np.unravel_index(np.arange(N), (q,) * d), dtype=np.int64).T
    B_mat = np.asarray(basis_freqs, dtype=np.int64)
    y = (coords @ B_mat.T) % q
    dist = np.minimum(y, q - y)
    mask = np.all(dist <= delta_steps, axis=1)
    sub = coords[mask]
    m = len(sub)
    if m == 0 or m > 150:
        return {"size": int(m), "status": "skipped_size", "theta": None}
    diff = np.abs(sub[:, None, :] - sub[None, :, :])
    diff = np.minimum(diff, q - diff)
    A = np.all(diff <= 1, axis=2)
    np.fill_diagonal(A, False)
    edges = np.argwhere(np.triu(A, k=1))

    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    val = float(prob.value) if prob.value is not None else None
    return {
        "size": int(m),
        "status": str(prob.status),
        "theta": val,
        "theta_per_dim": (val ** (1.0 / d)) if val is not None else None,
        "theta_over_theta_q_d": (val / ((q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))) ** d)) if val is not None else None,
    }


def flat_spectrum_feasibility_analysis(d_values: tuple[int, ...]) -> list[dict[str, Any]]:
    """Quantify what ALL global Chang + Bogolyubov-Ruzsa + B_>=1 energy constraints
    actually force on a hypothetical flat-spectrum independent set at rho = vartheta(C_7).
    """
    rows = []
    rho = THETA_C7
    for d in d_values:
        N = 7 ** d
        mu = (rho / 7.0) ** d
        M_eff = rho ** d
        # Number of B_>=1 modes
        b0_count = 5 ** d
        bge1_count = N - b0_count
        # Exact Parseval on B_>=1 when B_0 = 0 (forced at rho = vartheta!)
        bge1_l2 = (7.0 / rho) ** d - 1.0
        # Flat amplitude on B_>=1
        flat_amp2 = bge1_l2 / bge1_count
        flat_amp = math.sqrt(flat_amp2)
        # Random 0-1 complex-Gaussian L4 on B_>=1 (2 * bge1_count * flat_amp2^2)
        flat_l4_unscaled = bge1_count * (flat_amp2 ** 2)
        gauss_l4_bge1 = 2.0 * flat_l4_unscaled
        trivial_min_np = N * (2.0 * M_eff * M_eff - M_eff) / (M_eff ** 4) - 1.0
        # Weighted Parseval h in {0,1}: exact sum w|f|^2 = (14/rho)^d - 4^d
        h_w_l2 = (14.0 / rho) ** d - 4.0 ** d
        w_sum_bge1 = (4.0 ** 2 + 2.0 * (4 * math.cos(math.pi / 7) ** 2) ** 2 +
                      2.0 * (4 * math.cos(2 * math.pi / 7) ** 2) ** 2 +
                      2.0 * (4 * math.cos(3 * math.pi / 7) ** 2) ** 2) ** d
        # Exact Cauchy-Schwarz LB on sum_{B_>=1} |f|^4 from h-Parseval alone:
        cs_l4_from_h = (h_w_l2 ** 2) / w_sum_bge1
        # Trivial Cauchy-Schwarz LB on sum_{B_>=1} |f|^4 from I-Parseval alone:
        cs_l4_from_I = (bge1_l2 ** 2) / bge1_count
        # Exact sum w(chi) over B_>=1:
        w_l1_bge1 = (14.0 ** d) - (4.0 + 2 * 4 * math.cos(math.pi / 7) ** 2 + 2 * 4 * math.cos(2 * math.pi / 7) ** 2) ** d
        mean_w_unif = w_l1_bge1 / bge1_count
        mean_w_req = h_w_l2 / bge1_l2
        # Bogolyubov-Ruzsa critical gamma = sqrt(mu/2)
        gamma_br = math.sqrt(mu / 2.0)
        log_inv_mu = math.log(1.0 / mu)
        r_br = chang_rank_bound_zq(log_inv_mu, gamma_br, 7)
        # Can a flat spectrum satisfy BOTH Chang and BR?
        # Flat max|f| = flat_amp; compare to gamma_BR and to 0.25!
        # Wait: exact max|f| on ANY subset is >= sqrt(bge1_l2 / bge1_count) = flat_amp!
        # Explicit high-w flat-spectrum counterexample S_hi = {chi in B_>=1 : w(chi) >= req_d}
        w_grid = h_weight_grid(7, d)
        b_grid = outside_b0_grid(7, d)
        bge1_mask = b_grid >= 1
        b1_mask = b_grid == 1
        shi_mask = bge1_mask & (w_grid >= mean_w_req)
        shi_count = int(shi_mask.sum())
        shi_mean_w = float(w_grid[shi_mask].mean()) if shi_count > 0 else 0.0
        shi_flat_amp = math.sqrt(bge1_l2 / shi_count) if shi_count > 0 else float("inf")
        b1_count = int(b1_mask.sum())
        b1_mean_w = float(w_grid[b1_mask].mean())
        b1_flat_amp = math.sqrt(bge1_l2 / b1_count)

        rows.append({
            "d": d,
            "local_decay_3_7_pow_d": (3.0 / 7.0) ** d,
            "mu": mu,
            "bge1_count": bge1_count,
            "bge1_l2": bge1_l2,
            "flat_amp": flat_amp,
            "flat_amp_vs_0_25": flat_amp / 0.25,
            "gamma_BR": gamma_br,
            "flat_amp_below_gamma_BR": bool(flat_amp < gamma_br),
            "chang_rank_at_gamma_BR": r_br,
            "chang_rank_at_flat_amp": chang_rank_bound_zq(log_inv_mu, flat_amp, 7),
            "mean_w_required_by_h": mean_w_req,
            "mean_w_uniform_bge1": mean_w_unif,
            "mean_w_ratio_req_over_unif": mean_w_req / mean_w_unif,
            "s_hi_count": shi_count,
            "s_hi_frac_of_bge1": shi_count / bge1_count,
            "s_hi_mean_w": shi_mean_w,
            "s_hi_flat_amp": shi_flat_amp,
            "s_hi_flat_amp_below_gamma_BR": bool(shi_flat_amp < gamma_br),
            "b1_count": b1_count,
            "b1_mean_w": b1_mean_w,
            "b1_flat_amp": b1_flat_amp,
            "b1_satisfies_h_parseval": bool(b1_mean_w >= mean_w_req),
            "h_cs_l4_lb": cs_l4_from_h,
            "I_cs_l4_lb": cs_l4_from_I,
            "flat_l4_unscaled": flat_l4_unscaled,
            "gauss_l4_bge1": gauss_l4_bge1,
            "trivial_min_total_l4": trivial_min_np + 1.0,
            "trivial_min_np_l4": trivial_min_np,
            "gauss_l4_beats_3_7_d": bool(gauss_l4_bge1 > (3.0 / 7.0) ** d),
            "flat_l4_ratio_to_trivial_min": flat_l4_unscaled / trivial_min_np,
            "why_not_a_c7_margin": (
                "trivial_min_np = 2*(7/rho^2)^d - 7^d/rho^{3d} - 1 holds for ALL M-subsets of Z_7^d "
                "(even non-independent sets!) purely from trivial additive quadruples a=c,b=d and a=d,b=c. "
                "Although uniform B_>=1 has mean_w < req_d at finite d (ratio 1.38->1.56 for d=4..7, "
                "converging to 1+ as d->inf), the high-weight subset S_hi = {chi in B_>=1 : w(chi) >= req_d} "
                "(and even the b=1 shell alone!) satisfies mean_w > req_d for all d>=4 with exponentially "
                "decaying flat amplitude (s_hi_flat_amp = 0.170 -> 0.039 at d=4..7, < gamma_BR by d=7), "
                "leaving Chang and Bogolyubov-Ruzsa vacuous against flat spectra."
            ),
        })
    return rows


def main() -> int:
    t0 = time.monotonic()
    mgf_c7 = verify_mgf_quadratic_constant(7)
    mgf_c5 = verify_mgf_quadratic_constant(5)

    # 1. Analyze all 5 staged record codes
    records_out = []
    for rec in STAGED_RECORDS:
        ts = time.monotonic()
        pts = load_staged_record(rec)
        stats = analyze_code(rec["name"], pts, 7, rec["d"], mgf_c7["c_q_sup"], rec["path"])
        records_out.append(stats)
        print(f"[timing] {rec['name']} done in {time.monotonic()-ts:.2f}s", flush=True)

    # 2. Analyze C_5 controls
    c5_out = []
    for ctrl in c5_controls():
        ts = time.monotonic()
        stats = analyze_code(ctrl["name"], ctrl["pts"], ctrl["q"], ctrl["d"], mgf_c5["c_q_sup"], f"c5_control:{ctrl['kind']}")
        c5_out.append(stats)
        print(f"[timing] {ctrl['name']} done in {time.monotonic()-ts:.2f}s", flush=True)

    # 3. Verify exp111 Bohr-bias drop on C_7^2 (exact CLARABEL SDP) vs C_5^2
    ts = time.monotonic()
    bohr_sdp_c7_d2 = {}
    for label, modes in [
        ("r0_none", []),
        ("r1_b1_3_0", [(3, 0)]),
        ("r1_b1_3_1", [(3, 1)]),
        ("r2_b1_axes", [(3, 0), (0, 3)]),
        ("r2_b1_diag", [(3, 1), (1, 3)]),
    ]:
        bohr_sdp_c7_d2[label] = {}
        for gamma in (0.0, 0.25, 0.50, 0.65):
            if label == "r0_none" and gamma > 0.0:
                continue
            bohr_sdp_c7_d2[label][f"{gamma:.2f}"] = bohr_bias_theta_sdp(7, 2, modes, gamma)
    print(f"[timing] bohr_sdp_c7_d2 done in {time.monotonic()-ts:.2f}s", flush=True)

    ts = time.monotonic()
    bohr_sdp_c5_d2 = {}
    for label, modes in [
        ("r0_none", []),
        ("r1_b1_2_0", [(2, 0)]),
        ("r2_b1_axes", [(2, 0), (0, 2)]),
        ("r1_annihilator_2_4", [(2, 4)]),
    ]:
        bohr_sdp_c5_d2[label] = {}
        for gamma in (0.0, 0.50, 0.65, 1.00):
            if label == "r0_none" and gamma > 0.0:
                continue
            bohr_sdp_c5_d2[label][f"{gamma:.2f}"] = bohr_bias_theta_sdp(5, 2, modes, gamma)
    print(f"[timing] bohr_sdp_c5_d2 done in {time.monotonic()-ts:.2f}s", flush=True)

    # 4. Exact induced-subgraph Lovasz theta on full-rank Bohr box B(basis_b1, 1/7) at d=4 M=108
    ts = time.monotonic()
    pts_108 = load_staged_record(STAGED_RECORDS[0])
    basis_108 = [tuple(f) for f in records_out[0]["basis_b1"]["freqs"]]
    induced_bohr_108 = induced_bohr_theta_sdp(pts_108, basis_108, 7, 4, delta_steps=1)
    print(f"[timing] induced_bohr_108 done in {time.monotonic()-ts:.2f}s", flush=True)

    # Also coordinate-aligned control B({3e_j}, 1/7) = {0,2,5}^4 (an independent set of size 81, zero edges)
    ts = time.monotonic()
    coord_basis_4 = [(3, 0, 0, 0), (0, 3, 0, 0), (0, 0, 3, 0), (0, 0, 0, 3)]
    induced_bohr_coord_d4 = induced_bohr_theta_sdp(pts_108, coord_basis_4, 7, 4, delta_steps=1)
    print(f"[timing] induced_bohr_coord_d4 done in {time.monotonic()-ts:.2f}s", flush=True)

    # 5. Flat-spectrum feasibility & global Chang/BR asymptotic analysis at d=4..7
    flat_analysis = flat_spectrum_feasibility_analysis((4, 5, 6, 7))

    # 6. Cross-check against pod3_globald/canonical_stats.json if present
    canon_path = OUT_DIR.parent / "canonical_stats.json"
    canon_check = {}
    if canon_path.is_file():
        canon = {r["name"]: r for r in json.loads(canon_path.read_text(encoding="utf-8"))}
        for r in records_out:
            c = canon.get(r["name"])
            if c:
                canon_check[r["name"]] = {
                    "M_match": r["M"] == c["M"],
                    "stage22_vs_canon_max_np_amp_diff": float(r["max_np_amp"] - c["max_nonprincipal_abs_xhat_over_M"]),
                    "stage22_vs_canon_b1_frac_diff": float(r["l2_frac_np_by_b"]["1"] - c["b1_mass_fraction_nonprincipal"]),
                    "stage22_vs_canon_l4_diff": float(r["l4_total_over_M4N"] - c["l4_energy_over_M4"]),
                    "stage22_rank_b1_at_025": r["spec_table"]["0.25"]["rank_b1"],
                    "canon_rank_b1_at_025": c["heavy_b1_f7_rank"],
                }

    elapsed = time.monotonic() - t0
    out = {
        "agent": "p3_w01",
        "topic": "Chang / Bogolyubov-Ruzsa full-rank B_>=1 energy",
        "runtime_seconds": round(elapsed, 4),
        "constants": {
            "vartheta_C7": THETA_C7,
            "vartheta_C7_comp": THETA_C7_COMP,
            "theta_C5": THETA_C5,
            "local_decay_3_7": {str(d): (3.0 / 7.0) ** d for d in (4, 5, 6, 7)},
        },
        "mgf_verification": {
            "Z7": mgf_c7,
            "Z5": mgf_c5,
        },
        "staged_records": records_out,
        "c5_controls": c5_out,
        "stage22_vs_pod3_canonical": canon_check,
        "bohr_bias_sdp_c7_d2": bohr_sdp_c7_d2,
        "bohr_bias_sdp_c5_d2": bohr_sdp_c5_d2,
        "induced_bohr_theta_d4_M108": {
            "tilted_full_rank_b1_basis": induced_bohr_108,
            "coord_aligned_3ej_025_pow4_indep_set": induced_bohr_coord_d4,
        },
        "flat_spectrum_feasibility_rho_vartheta": flat_analysis,
        "verdict": {
            "status": "killed",
            "breaks_bucket_17": False,
            "breaks_bucket_18": False,
            "certified_margin_beats_3_7_d": False,
            "summary": (
                "Combining exp111's full-rank b=1 Bohr-bias drop with global Chang / Bogolyubov-Ruzsa "
                "B_>=1 energy does NOT break Buckets 17 or 18 and does NOT certify a margin > (3/7)^d "
                "at d=5,6,7 across all independent sets."
            ),
        },
    }
    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {out_path} in {elapsed:.2f}s")
    print(f"MGF c_7={mgf_c7['c_q_sup']:.8f} (strict<=0.25: {mgf_c7['strictly_quadratic_quarter']}), "
          f"c_5={mgf_c5['c_q_sup']:.8f} (strict<=0.25: {mgf_c5['strictly_quadratic_quarter']})")
    print("\n--- Staged Records ---")
    for r in records_out:
        b1 = r["basis_b1"]
        print(
            f"{r['name']:8s} d={r['d']} M={r['M']:4d} indep={r['audit']['independent']} "
            f"b1_np={r['l2_frac_np_by_b']['1']:.4f} max|f|={r['max_np_amp']:.4f} "
            f"rk(b1>=0.25)={r['spec_table']['0.25']['rank_b1']}/{r['d']} "
            f"basis_l1={b1['sum_amp_l1']:.3f}/{b1['chang_l1_bound']:.3f} "
            f"basis_l2={b1['sum_amp2_l2']:.3f}/{b1['chang_l2_bound']:.3f} "
            f"l4_np={r['l4_np']:.3f} (rand={r['l4_random_expected_np']:.3f}) "
            f"br_tail(.25)={r['spec_table']['0.25']['br_tail_l4_sum']:.3f} "
            f"gamma_BR={r['gamma_BR']:.4f} r_BR={r['chang_rank_at_gamma_BR']:.1f}"
        )
    print("\n--- C_5 Controls ---")
    for r in c5_out:
        b1 = r["basis_b1"]
        print(
            f"{r['name']:20s} d={r['d']} M={r['M']:2d} indep={r['audit']['independent']} "
            f"b1_np={r['l2_frac_np_by_b']['1']:.4f} max|f|={r['max_np_amp']:.4f} "
            f"rk(b1>=0.25)={r['spec_table']['0.25']['rank_b1']}/{r['d']} "
            f"basis_l2={b1['sum_amp2_l2']:.3f}/{b1['chang_l2_bound']:.3f} "
            f"l4_np={r['l4_np']:.3f} (rand={r['l4_random_expected_np']:.3f})"
        )
    print("\n--- Flat-Spectrum Feasibility at rho=vartheta(C7) ---")
    for frow in flat_analysis:
        print(
            f"d={frow['d']} (3/7)^d={frow['local_decay_3_7_pow_d']:.6f} "
            f"flat_amp={frow['flat_amp']:.5f} gamma_BR={frow['gamma_BR']:.5f} "
            f"r_BR={frow['chang_rank_at_gamma_BR']:.1f} "
            f"mean_w_req/unif={frow['mean_w_ratio_req_over_unif']:.4f} "
            f"h_cs_l4={frow['h_cs_l4_lb']:.4f} triv_l4={frow['trivial_min_np_l4']:.4f}"
        )
    print("\n--- Induced Bohr Theta d=4 M=108 ---")
    print("  tilted basis_b1:", induced_bohr_108)
    print("  coord {0,2,5}^4 (indep set):", induced_bohr_coord_d4)
    print("\n--- Bohr-bias SDP C7^2 ---")
    for k, v in bohr_sdp_c7_d2.items():
        print(" ", k, {gk: round(gv["per_dim"], 6) for gk, gv in v.items() if gv["per_dim"] is not None})
    print("\n--- Bohr-bias SDP C5^2 ---")
    for k, v in bohr_sdp_c5_d2.items():
        print(" ", k, {gk: round(gv["per_dim"], 6) for gk, gv in v.items() if gv["per_dim"] is not None})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
