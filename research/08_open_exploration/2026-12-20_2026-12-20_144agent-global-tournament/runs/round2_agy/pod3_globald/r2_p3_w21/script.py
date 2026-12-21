#!/opt/homebrew/opt/python@3.15/bin/python3
"""Full verification suite for r2_p3_w21:
3-point / S_3-coupled bispectrum extension of the Donsker-Varadhan Gibbs KL dual
for integer M = ceil(vartheta^d) and floor(vartheta^d) at d=4..7, with explicit
C_5 @ sqrt(5) null-separation checks and staged record-code verification.
"""
from __future__ import annotations

import cmath
import importlib.util
import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
REPO_ROOT = Path(__file__).resolve().parents[7]


def build_type_table(q: int, d: int) -> tuple[np.ndarray, np.ndarray, list[float]]:
    m = (q - 1) // 2 + 1
    mult = [1] + [2] * (m - 1)
    cos_vals = [2.0 * math.cos(2.0 * math.pi * k / q) for k in range(m)]
    lfact = [math.lgamma(i + 1) for i in range(d + 1)]
    lmult = [math.log(c) for c in mult]
    types: list[tuple[int, ...]] = []
    lcs: list[float] = []
    cur = [0] * m

    def rec(i: int, rem: int, lc: float) -> None:
        if i == m - 1:
            cur[i] = rem
            types.append(tuple(cur))
            lcs.append(lc - lfact[rem] + rem * lmult[i])
            return
        for c in range(rem + 1):
            cur[i] = c
            rec(i + 1, rem - c, lc - lfact[c] + c * lmult[i])

    rec(0, d, lfact[d])
    return np.array(types, dtype=np.int64), np.array(lcs, dtype=np.float64), cos_vals


def elem_sym_matrix(types: np.ndarray, cos_vals: list[float], d: int) -> np.ndarray:
    n, m = types.shape
    dp = np.zeros((n, d + 1), dtype=np.float64)
    dp[:, 0] = 1.0
    for j in range(m):
        val = cos_vals[j]
        for t in range(n):
            c = int(types[t, j])
            if c == 0:
                continue
            row = dp[t]
            for _ in range(c):
                row[1:] += val * row[:-1]
    return dp[:, 1:]


def lovasz_expectation(q: int, d: int, m_size: float) -> float:
    th = 5.0 ** 0.5 if q == 5 else VARTHETA_C7
    n_total = q ** d
    r_val = n_total / m_size - 1.0
    return (n_total / m_size) * (1.0 - m_size / (th ** d)) / r_val


def solve_deg2_gibbs(q: int, d: int, m_size: float, band: str = "full") -> dict[str, Any]:
    types, lcs, cos_vals = build_type_table(q, d)
    if band == "b1":
        keep = types[:, (q - 1) // 2] >= 1
        log_vol = d * math.log(q) + math.log1p(-((q - 2) / q) ** d)
    else:
        keep = types[:, 0] < d
        log_vol = math.log(q ** d - 1)
    types = types[keep]
    lcs = lcs[keep]
    n_total = q ** d
    r_val = n_total / float(m_size) - 1.0
    e_mat = elem_sym_matrix(types, cos_vals, d)
    targets = np.array([-(math.comb(d, r) * (2.0 ** r)) / r_val for r in range(1, d + 1)], dtype=np.float64)
    fc = e_mat - targets[None, :]
    scale = np.maximum(np.max(np.abs(fc), axis=0), 1.0)
    u, sv, vt = np.linalg.svd(fc / scale[None, :], full_matrices=False)
    ks = sv > 1e-12 * sv[0]
    fb = u[:, ks]

    def obj_grad(lam: np.ndarray) -> tuple[float, np.ndarray]:
        z = lcs + fb @ lam
        zm = float(z.max())
        ez = np.exp(z - zm)
        se = float(ez.sum())
        return zm + math.log(se) - log_vol, (ez @ fb) / se

    def hess(lam: np.ndarray) -> np.ndarray:
        z = lcs + fb @ lam
        zm = float(z.max())
        ez = np.exp(z - zm)
        p = ez / ez.sum()
        c = fb - p @ fb
        return (c.T * p) @ c

    res = minimize(
        obj_grad,
        np.zeros(fb.shape[1], dtype=np.float64),
        jac=True,
        hess=hess,
        method="trust-ncg",
        options={"gtol": 1e-13, "maxiter": 200},
    )
    lam_raw = (vt[ks].T @ (res.x / sv[ks])) / scale
    z = lcs + fc @ lam_raw
    zm = float(z.max())
    ez = np.exp(z - zm)
    se = float(ez.sum())
    log_p_orb = z - zm - math.log(se)
    p_orb = np.exp(log_p_orb)
    p_per = np.exp(log_p_orb - lcs)
    dkl_dual = -(zm + math.log(se) - log_vol)
    dkl_primal = float(np.sum(p_orb * (log_p_orb + log_vol - lcs)))
    max_eq_err = float(np.max(np.abs(p_orb @ fc)))
    return {
        "dkl_dual": dkl_dual,
        "dkl_primal": dkl_primal,
        "duality_gap": abs(dkl_primal - dkl_dual),
        "max_eq_err": max_eq_err,
        "rank": int(ks.sum()),
        "feasible": max_eq_err < 1e-6 and abs(dkl_primal - dkl_dual) < 1e-6,
        "types": types,
        "lcs": lcs,
        "cos_vals": cos_vals,
        "p_orb": p_orb,
        "p_per": p_per,
        "fc": fc,
        "fb": fb,
        "lam_eq": res.x,
        "lam_raw": lam_raw,
        "log_vol": log_vol,
        "R": r_val,
    }


def expand_orbit_to_grid(q: int, d: int, types: np.ndarray, p_per: np.ndarray) -> np.ndarray:
    m = (q - 1) // 2 + 1
    orb_map = [0 if k == 0 else min(k, q - k) for k in range(q)]
    base = d + 1
    mults = np.array([base ** j for j in range(m)], dtype=np.int64)
    tbl = np.zeros(base ** m, dtype=np.float64)
    for i in range(types.shape[0]):
        tbl[int(types[i] @ mults)] = float(p_per[i])
    key_grid = np.zeros((q,) * d, dtype=np.int64)
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        key_grid += np.array([int(mults[orb_map[k]]) for k in range(q)], dtype=np.int64).reshape(shp)
    return tbl[key_grid]


def krawtchouk_single_coord(types: np.ndarray, q: int, step: int) -> np.ndarray:
    m = types.shape[1]
    cvals = np.array([2.0 * math.cos(2.0 * math.pi * j * step / q) for j in range(m)], dtype=np.float64)
    return types @ cvals


def solve_delsarte_ablation(q: int, d: int, m_size: float, band: str, steps: tuple[int, ...]) -> dict[str, Any]:
    sol = solve_deg2_gibbs(q, d, m_size, band=band)
    types = sol["types"]
    lcs = sol["lcs"]
    fb = sol["fb"]
    r_val = sol["R"]
    log_vol = sol["log_vol"]
    p2 = sol["p_orb"]
    ineq_cols = [krawtchouk_single_coord(types, q, s) + (2.0 * d) / r_val for s in steps]
    init_vals = {f"step{s}": float(p2 @ col) for s, col in zip(steps, ineq_cols)}
    G = np.column_stack(ineq_cols)
    G_scale = np.maximum(np.max(np.abs(G), axis=0), 1.0)
    Gb = G / G_scale[None, :]
    m_eq = fb.shape[1]
    m_in = Gb.shape[1]
    FG = np.hstack([fb, Gb])

    def obj_fg(x: np.ndarray) -> tuple[float, np.ndarray]:
        z = lcs + FG @ x
        zm = float(z.max())
        ez = np.exp(z - zm)
        se = float(ez.sum())
        return zm + math.log(se) - log_vol, (ez @ FG) / se

    bounds = [(None, None)] * m_eq + [(0.0, None)] * m_in
    x0 = np.concatenate([sol["lam_eq"], np.zeros(m_in, dtype=np.float64)])
    res = minimize(obj_fg, x0, jac=True, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-15, "gtol": 1e-13, "maxiter": 500})
    z = lcs + FG @ res.x
    zm = float(z.max())
    ez = np.exp(z - zm)
    se = float(ez.sum())
    d_ext = -(zm + math.log(se) - log_vol)
    return {
        "d2": sol["dkl_dual"],
        "d_delsarte": max(sol["dkl_dual"], d_ext),
        "delta": max(0.0, d_ext - sol["dkl_dual"]),
        "init_nonedge_krawtchouk": init_vals,
    }


def evaluate_3pt_s3_on_q2(q: int, d: int, m_size: float, band: str) -> dict[str, Any]:
    sol = solve_deg2_gibbs(q, d, m_size, band=band)
    n_total = q ** d
    r_val = sol["R"]
    q_grid = expand_orbit_to_grid(q, d, sol["types"], sol["p_per"])
    assert abs(float(q_grid.sum()) - 1.0) < 1e-9

    # Autocorrelation r(t) = ifft(|phat|^2)
    ps = r_val * q_grid
    ps[(0,) * d] = 1.0
    r_phys = np.real(np.fft.ifftn(ps))
    is_c = np.ones((q,) * d, dtype=bool)
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        is_c &= np.array([c in (0, 1, q - 1) for c in range(q)]).reshape(shp)
    is_c[(0,) * d] = False
    edge_max = float(np.max(np.abs(r_phys[is_c])))
    nonedge_min = float(np.min(r_phys[~is_c]))

    # L4 (r^2) and L6 (r^3) triple bounds
    r2_obs = n_total * float(np.sum(r_phys ** 2))
    r2_lb = n_total * (1.0 / (m_size ** 2) + ((1.0 - 1.0 / m_size) ** 2) / (n_total - 3 ** d))
    r3_obs = (n_total ** 2) * float(np.sum(r_phys ** 3))
    r3_lb = (n_total ** 2) * (1.0 / (m_size ** 3) + ((1.0 - 1.0 / m_size) ** 3) / ((n_total - 3 ** d) ** 2))

    # Build e_1..e_d
    mu1 = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    e1 = np.zeros((q,) * d, dtype=np.float64)
    dp = np.zeros((n_total, d + 1), dtype=np.float64)
    dp[:, 0] = 1.0
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        e1 += mu1.reshape(shp)
        mu_ax = np.broadcast_to(mu1.reshape(shp), (q,) * d).ravel()
        dp[:, 1:] += mu_ax[:, None] * dp[:, :-1]
    e_all = dp[:, 1:]

    # 3-point weighted autocorrelation positivity
    r_a1 = np.real(np.fft.ifftn(ps * e1))
    r_ra1_sq = float(np.sum(r_phys * (r_a1 ** 2)))
    ra1_cubed = float(np.sum(r_a1 ** 3))

    # Exact S3 modulus ratios: rhs / lhs > 1.0 <=> VIOLATES q_2^*!
    sq = np.sqrt(q_grid)
    sq_flat = sq.ravel()
    q_flat = q_grid.ravel()
    sq_phys = np.real(np.fft.ifftn(sq))
    s3_ratios: dict[str, float] = {}

    lhs_1 = (n_total ** 2) * float(np.sum(sq_phys ** 3))
    rhs_1 = abs(r_val * (r_val - 1.0)) / (r_val ** 1.5)
    s3_ratios["1"] = rhs_1 / lhs_1

    # e_r and (e_r, e_r)
    for r in range(1, d + 1):
        er = e_all[:, r - 1]
        aer_phys = np.real(np.fft.ifftn((np.abs(er) * sq_flat).reshape((q,) * d)))
        lhs_er = (n_total ** 2) * float(np.sum(aer_phys * (sq_phys ** 2)))
        rhs_er = abs(math.comb(d, r) * (2.0 ** r) * (r_val - 1.0)) / (r_val ** 1.5)
        s3_ratios[f"e{r}"] = rhs_er / lhs_er if lhs_er > 0.0 else 0.0

        lhs_er2 = (n_total ** 2) * float(np.sum((aer_phys ** 2) * sq_phys))
        eq_er2 = float(np.sum(q_flat * (er ** 2)))
        rhs_er2 = abs((math.comb(d, r) * (2.0 ** r)) ** 2 - r_val * eq_er2) / (r_val ** 1.5)
        s3_ratios[f"e{r}_e{r}"] = rhs_er2 / lhs_er2 if lhs_er2 > 0.0 else 0.0

    # Complex clique-weighted a_v = alpha^|v| on {0,1}^d
    alphas = (
        [("1.0", 1.0 + 0j), ("zeta3", cmath.exp(2j * math.pi / 3))]
        + [(f"exp(i*{k}pi/{q})", cmath.exp(1j * k * math.pi / q)) for k in range(1, q)]
    )
    alpha_ratios: dict[str, float] = {}
    for aname, alpha in alphas:
        a1 = np.array([1.0 + alpha * cmath.exp(-2j * math.pi * k / q) for k in range(q)], dtype=np.complex128)
        ahat = np.ones((q,) * d, dtype=np.complex128)
        for ax in range(d):
            shp = [1] * d
            shp[ax] = q
            ahat *= a1.reshape(shp)
        a0 = (1.0 + alpha) ** d
        sum_nz_2 = (n_total / m_size) * ((1.0 + alpha ** 2) ** d) - (a0 ** 2)
        s3_a = (n_total ** 2) / (m_size ** 2) * ((1.0 + alpha ** 3) ** d) - (a0 ** 3) - 3.0 * a0 * sum_nz_2
        sa_phys = np.real(np.fft.ifftn(np.abs(ahat) * sq))
        lhs_a = (n_total ** 2) * float(np.sum(sa_phys ** 3))
        alpha_ratios[aname] = (abs(s3_a) / (r_val ** 1.5)) / lhs_a

    best_key, best_val = max(
        list(s3_ratios.items()) + [(f"alpha:{k}", v) for k, v in alpha_ratios.items()],
        key=lambda kv: kv[1],
    )
    return {
        "dkl_d2": sol["dkl_dual"],
        "duality_gap": sol["duality_gap"],
        "max_eq_err": sol["max_eq_err"],
        "edge_r_max": edge_max,
        "nonedge_r_min": nonedge_min,
        "r2_over_lb": r2_obs / r2_lb,
        "r3_over_lb": r3_obs / r3_lb,
        "r_rA1_sq": r_ra1_sq,
        "rA1_cubed": ra1_cubed,
        "s3_modulus_ratios": s3_ratios,
        "alpha_bispectrum_ratios": alpha_ratios,
        "max_ratio_key": best_key,
        "max_ratio_value": best_val,
        "any_3pt_violation": bool(best_val > 1.0 or r2_obs < r2_lb or r3_obs < r3_lb or r_ra1_sq < 0.0 or ra1_cubed < 0.0),
    }


def solve_d2_active_s3(q: int, m_size: float, band: str, alpha: complex) -> dict[str, Any]:
    d = 2
    n_total = q ** d
    sol = solve_deg2_gibbs(q, d, m_size, band=band)
    q_grid = expand_orbit_to_grid(q, d, sol["types"], sol["p_per"])
    r_val = sol["R"]
    if band == "b1":
        bad_set = {3, 4} if q == 7 else {2, 3}
        pts = [(i, j) for i in range(q) for j in range(q) if (i in bad_set or j in bad_set)]
    else:
        pts = [(i, j) for i in range(q) for j in range(q) if not (i == 0 and j == 0)]
    n_om = len(pts)
    idx_map = {p: k for k, p in enumerate(pts)}
    log_vol = math.log(n_om)
    q0 = np.array([q_grid[i, j] for i, j in pts], dtype=np.float64)
    mu1 = [2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    e1 = np.array([mu1[i] + mu1[j] + 4.0 / r_val for i, j in pts], dtype=np.float64)
    e2 = np.array([mu1[i] * mu1[j] + 4.0 / r_val for i, j in pts], dtype=np.float64)
    triples = []
    for ai, (i1, j1) in enumerate(pts):
        for bi, (i2, j2) in enumerate(pts):
            ci = idx_map.get(((-i1 - i2) % q, (-j1 - j2) % q))
            if ci is not None:
                triples.append((ai, bi, ci))
    ti = np.array([t[0] for t in triples], dtype=np.int64)
    tj = np.array([t[1] for t in triples], dtype=np.int64)
    tk = np.array([t[2] for t in triples], dtype=np.int64)

    a1 = [1.0 + alpha * cmath.exp(-2j * math.pi * k / q) for k in range(q)]
    abs_a = np.array([abs(a1[i] * a1[j]) for i, j in pts], dtype=np.float64)
    a0 = (1.0 + alpha) ** d
    sum_nz_2 = (n_total / m_size) * ((1.0 + alpha ** 2) ** d) - (a0 ** 2)
    s3_a = (n_total ** 2) / (m_size ** 2) * ((1.0 + alpha ** 3) ** d) - (a0 ** 3) - 3.0 * a0 * sum_nz_2
    rhs_a = abs(s3_a) / (r_val ** 1.5)
    wt = abs_a[ti] * abs_a[tj] * abs_a[tk]

    def kl_q(qv: np.ndarray) -> tuple[float, np.ndarray]:
        qs = np.maximum(qv, 1e-300)
        return float(np.sum(qs * np.log(qs)) + log_vol), np.log(qs) + 1.0

    def s3_val(qv: np.ndarray) -> float:
        sq = np.sqrt(np.maximum(qv, 1e-300))
        return float(np.sum(wt * sq[ti] * sq[tj] * sq[tk])) / rhs_a - 1.0

    def s3_grad(qv: np.ndarray) -> np.ndarray:
        sq = np.sqrt(np.maximum(qv, 1e-300))
        inv2sq = 0.5 / sq
        g = np.zeros(n_om, dtype=np.float64)
        np.add.at(g, ti, wt * sq[tj] * sq[tk])
        np.add.at(g, tj, wt * sq[ti] * sq[tk])
        np.add.at(g, tk, wt * sq[ti] * sq[tj])
        return (g * inv2sq) / rhs_a

    cons = [
        {"type": "eq", "fun": lambda qv: float(np.sum(qv) - 1.0), "jac": lambda qv: np.ones(n_om)},
        {"type": "eq", "fun": lambda qv: float(e1 @ qv), "jac": lambda qv: e1},
    ]
    if band == "full":
        cons.append({"type": "eq", "fun": lambda qv: float(e2 @ qv), "jac": lambda qv: e2})
    cons.append({"type": "ineq", "fun": s3_val, "jac": s3_grad})
    init_s3 = s3_val(q0)
    res = minimize(kl_q, q0, jac=True, method="SLSQP", bounds=[(1e-12, 1.0)] * n_om, constraints=cons, options={"ftol": 1e-12, "maxiter": 600})
    return {
        "d2": sol["dkl_dual"],
        "d_2_plus_s3": float(res.fun),
        "delta": float(res.fun - sol["dkl_dual"]),
        "init_s3_slack": init_s3,
        "final_s3_slack": s3_val(res.x),
        "max_eq_err": float(max(abs(e1 @ res.x), abs(e2 @ res.x))),
        "converged": bool(res.success),
    }


def asymptotic_rates() -> dict[str, Any]:
    out: dict[str, Any] = {}
    for q, th, name in [(7, VARTHETA_C7, "C7"), (5, SQRT5, "C5")]:
        # Single-coordinate max |1 + alpha^3| / E[|1 + alpha*omega^-k|]^3
        best_1d = max(
            (
                (
                    abs(1.0 + a ** 3) / ((sum(abs(1.0 + a * cmath.exp(-2j * math.pi * k / q)) for k in range(q)) / q) ** 3),
                    float(rr),
                    float(td),
                )
                for rr in np.linspace(0.0, 2.0, 41)
                for td in range(0, 360, 5)
                for a in [rr * cmath.exp(1j * math.radians(td))]
            ),
            key=lambda x: x[0],
        )
        # Non-product 2D clique {0,1}^2 check
        pts = [(0, 0), (0, 1), (1, 0), (1, 1)]
        ks = [(k0, k1) for k0 in range(q) for k1 in range(q)]
        m_mat = np.array([[cmath.exp(-2j * math.pi * (k0 * p0 + k1 * p1) / q) for p0, p1 in pts] for k0, k1 in ks])
        rng = np.random.default_rng(42)

        def neg_ratio(x: np.ndarray) -> float:
            a = x[:4] + 1j * x[4:]
            if np.linalg.norm(a) < 1e-12:
                return 0.0
            return -(abs(np.sum(a ** 3)) / (float(np.mean(np.abs(m_mat @ a))) ** 3))

        best_2d = 0.0
        for seed in range(20):
            x0 = np.array([1, 1, 1, 1, 0, 0, 0, 0], dtype=float) if seed == 0 else rng.normal(size=8)
            r_opt = minimize(neg_ratio, x0, method="Nelder-Mead", options={"maxiter": 2000})
            if -r_opt.fun > best_2d:
                best_2d = float(-r_opt.fun)

        out[name] = {
            "sqrt_theta_needed_per_dim": math.sqrt(th),
            "best_1d_clique_factor": best_1d[0],
            "best_1d_r": best_1d[1],
            "best_1d_theta_deg": best_1d[2],
            "best_1d_asymptotic_decay_per_dim": best_1d[0] / math.sqrt(th),
            "phi1_asymptotic_decay_per_dim": 1.0 / math.sqrt(th),
            "best_2d_clique_factor": best_2d,
            "best_2d_ratio_vs_theta": best_2d / th,
        }
    return out


def physical_r3_support_kl() -> dict[str, Any]:
    out: dict[str, Any] = {}
    for q, name in [(7, "C7"), (5, "C5")]:
        rows = []
        for d in range(1, 8):
            c = 3 ** d - 1
            n_tot = q ** d
            e123 = 7 ** d - 3 * (3 ** d) + 2
            bad = 3 * n_tot * c - 3 * (c ** 2) + e123
            valid = n_tot ** 2 - bad
            kl_r2 = math.log(n_tot / (n_tot - c))
            kl_r3 = math.log((n_tot ** 2) / valid)
            base = (3.0 / q) ** d
            rows.append(
                {
                    "d": d,
                    "valid_fraction": valid / (n_tot ** 2),
                    "kl_r2": kl_r2,
                    "kl_r3": kl_r3,
                    "kl_r3_over_base": kl_r3 / base,
                    "kl_r3_over_kl_r2": kl_r3 / kl_r2,
                }
            )
        out[name] = rows
    return out


def load_json_code(rel: str) -> list[tuple[int, ...]]:
    data = json.loads((REPO_ROOT / rel).read_text(encoding="utf-8"))
    return [tuple(int(c) for c in v) for v in data["vertices"]]


def load_txt_code(rel: str) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for line in (REPO_ROOT / rel).read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s and not s.startswith("#"):
            pts.append(tuple(int(c) for c in s.split()))
    return pts


def load_c5_keyed_flat_4d() -> list[tuple[int, ...]]:
    spec = importlib.util.spec_from_file_location("cal_suite", REPO_ROOT / "scripts" / "calibration_suite.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return [tuple(int(c) for c in v) for v in mod.c5_nonlinear_keyed_flat_4d()]


def audit_code(name: str, q: int, pts: list[tuple[int, ...]]) -> dict[str, Any]:
    d = len(pts[0])
    m_size = len(pts)
    n_tot = q ** d
    assert len(set(pts)) == m_size
    arr = np.zeros((q,) * d, dtype=np.float64)
    arr[tuple(np.array([p[k] for p in pts], dtype=np.int64) for k in range(d))] = 1.0
    box = np.zeros((q,) * d, dtype=np.float64)
    for bits in range(1 << d):
        box[tuple((bits >> k) & 1 for k in range(d))] = 1.0
    fhat = np.fft.fftn(arr)
    y = np.real(np.fft.ifftn(fhat * np.fft.fftn(box)))
    assert float(np.max(np.abs(y - np.rint(y)))) < 1e-8
    assert int(np.rint(y).max()) == 1

    phat = fhat / m_size
    ps = np.abs(phat) ** 2
    r_val = n_tot / float(m_size) - 1.0
    m_nz = np.ones((q,) * d, dtype=np.float64)
    m_nz[(0,) * d] = 0.0
    phat_nz = phat * m_nz

    mu1 = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    e1 = np.zeros((q,) * d, dtype=np.float64)
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        e1 += mu1.reshape(shp)

    p_nz_phys = np.real(np.fft.ifftn(phat_nz))
    s3_obs = (n_tot ** 2) * float(np.sum(p_nz_phys ** 3))
    s3_exact = r_val * (r_val - 1.0)

    e1_nz_phys = np.real(np.fft.ifftn(e1 * phat_nz))
    s3_e1_obs = (n_tot ** 2) * float(np.sum(e1_nz_phys * (p_nz_phys ** 2)))
    s3_e1_exact = -(2.0 * d) * (r_val - 1.0)

    s3_e1e1_obs = (n_tot ** 2) * float(np.sum((e1_nz_phys ** 2) * p_nz_phys))
    eq_e1_sq = float(np.sum(ps * m_nz * (e1 ** 2))) / r_val
    s3_e1e1_exact = (2.0 * d) ** 2 - r_val * eq_e1_sq

    alpha = cmath.exp(1j * math.pi / q)
    a1 = np.array([1.0 + alpha * cmath.exp(-2j * math.pi * k / q) for k in range(q)], dtype=np.complex128)
    ahat = np.ones((q,) * d, dtype=np.complex128)
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        ahat *= a1.reshape(shp)
    a0 = (1.0 + alpha) ** d
    s3_a_obs = (n_tot ** 2) * np.sum(np.fft.ifftn(ahat * phat_nz) ** 3)
    sum_nz_2 = (n_tot / m_size) * ((1.0 + alpha ** 2) ** d) - (a0 ** 2)
    s3_a_exact = (n_tot ** 2) / (m_size ** 2) * ((1.0 + alpha ** 3) ** d) - (a0 ** 3) - 3.0 * a0 * sum_nz_2

    s3_abs = (n_tot ** 2) * float(np.sum(np.real(np.fft.ifftn(np.abs(phat_nz))) ** 3))
    r_phys = np.real(np.fft.ifftn(ps))
    r_nz = np.real(np.fft.ifftn(ps * m_nz))
    t3_full = (n_tot ** 2) * float(np.sum(r_nz ** 3))
    r3_obs = (n_tot ** 2) * float(np.sum(r_phys ** 3))
    r3_lb = (n_tot ** 2) * (1.0 / (m_size ** 3) + ((1.0 - 1.0 / m_size) ** 3) / ((n_tot - 3 ** d) ** 2))

    # Actual KL divergence D_KL(q || u_{Z_q^d \ {0}})
    q_nz = (ps * m_nz).ravel() / r_val
    nz_pos = q_nz > 0.0
    dkl_obs = math.log(n_tot - 1) + float(np.sum(q_nz[nz_pos] * np.log(q_nz[nz_pos])))

    return {
        "name": name,
        "q": q,
        "d": d,
        "M": m_size,
        "zero_conflict": True,
        "dkl_obs_full_band": dkl_obs,
        "s3_identity_err": abs(s3_obs - s3_exact),
        "s3_e1_identity_err": abs(s3_e1_obs - s3_e1_exact),
        "s3_e1e1_identity_err": abs(s3_e1e1_obs - s3_e1e1_exact),
        "s3_alpha_identity_err": float(abs(s3_a_obs - s3_a_exact)),
        "s3_efficiency": s3_obs / s3_abs,
        "t3_over_random": (t3_full / (r_val ** 3)) * (n_tot - 1),
        "r3_over_lb": r3_obs / r3_lb,
    }


def main() -> None:
    t0 = time.monotonic()

    # 1. Exact Lovasz feasibility test for integer M = ceil(th^d) and floor(th^d)
    lovasz_table: dict[str, list[dict[str, Any]]] = {"C7": [], "C5": []}
    for q, th, name in [(7, VARTHETA_C7, "C7"), (5, SQRT5, "C5")]:
        for d in (4, 5, 6, 7):
            for kind, m_val in [
                ("exact_th", th ** d),
                ("floor", float(math.floor(th ** d))),
                ("ceil", float(math.ceil(th ** d))),
            ]:
                ek = lovasz_expectation(q, d, m_val)
                sol_full = solve_deg2_gibbs(q, d, m_val, band="full")
                sol_b1 = solve_deg2_gibbs(q, d, m_val, band="b1")
                lovasz_table[name].append(
                    {
                        "d": d,
                        "kind": kind,
                        "M": m_val,
                        "E_q_K_Lov": ek,
                        "full_feasible_deg2": ek >= -1e-14 and sol_full["feasible"],
                        "b1_feasible_deg2": abs(ek) <= 1e-12 and sol_b1["feasible"],
                        "D2_full": sol_full["dkl_dual"] if sol_full["feasible"] else None,
                        "D2_b1": sol_b1["dkl_dual"] if sol_b1["feasible"] else None,
                        "D2_full_gap": sol_full["duality_gap"] if sol_full["feasible"] else None,
                        "D2_b1_gap": sol_b1["duality_gap"] if sol_b1["feasible"] else None,
                    }
                )

    # 2. 2-point Delsarte ablation (step-2, step-3 Krawtchouk)
    delsarte_ablation: dict[str, list[dict[str, Any]]] = {"C7_floor_full": [], "C7_th_b1": [], "C5_th_full": []}
    for d in (4, 5, 6, 7):
        delsarte_ablation["C7_floor_full"].append({"d": d, **solve_delsarte_ablation(7, d, float(math.floor(VARTHETA_C7 ** d)), "full", (2, 3))})
        delsarte_ablation["C7_th_b1"].append({"d": d, **solve_delsarte_ablation(7, d, VARTHETA_C7 ** d, "b1", (2, 3))})
        delsarte_ablation["C5_th_full"].append({"d": d, **solve_delsarte_ablation(5, d, SQRT5 ** d, "full", (2,))})

    # 3. 3-point / S3 bispectrum checks on q_2^* for d=2..7
    s3_checks: dict[str, list[dict[str, Any]]] = {"C7_floor_full": [], "C7_th_b1": [], "C5_th_full": [], "C5_th_b1": []}
    for d in (2, 3, 4, 5, 6, 7):
        s3_checks["C7_floor_full"].append({"d": d, **evaluate_3pt_s3_on_q2(7, d, float(math.floor(VARTHETA_C7 ** d)), "full")})
        s3_checks["C7_th_b1"].append({"d": d, **evaluate_3pt_s3_on_q2(7, d, VARTHETA_C7 ** d, "b1")})
        s3_checks["C5_th_full"].append({"d": d, **evaluate_3pt_s3_on_q2(5, d, SQRT5 ** d, "full")})
        s3_checks["C5_th_b1"].append({"d": d, **evaluate_3pt_s3_on_q2(5, d, SQRT5 ** d, "b1")})

    # 4. Exact d=2 active S3 solve (showing genuine active cut at d=2 ONLY)
    d2_active = {
        "C7_th2_b1_exp_i_pi_7": solve_d2_active_s3(7, VARTHETA_C7 ** 2, "b1", cmath.exp(1j * math.pi / 7)),
        "C5_M5_b1_alpha_1": solve_d2_active_s3(5, 5.0, "b1", 1.0 + 0j),
        "C5_M5_b1_exp_i_pi_5": solve_d2_active_s3(5, 5.0, "b1", cmath.exp(1j * math.pi / 5)),
    }

    # 5. Asymptotic exponential-slack rates and physical r_3 support KL
    asymp = asymptotic_rates()
    r3_kl = physical_r3_support_kl()

    # 6. Staged record-code identity & zero-conflict audit
    codes = [
        ("C5_d2_M5", 5, [(t, (2 * t) % 5) for t in range(5)]),
        ("C5_d4_keyed_flat_M25", 5, load_c5_keyed_flat_4d()),
        ("C7_d4_M108", 7, load_json_code("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json")),
        ("C7_d5_M367", 7, load_json_code("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json")),
        ("C7_d6_M1109", 7, load_txt_code("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt")),
        ("C7_d6_M1118", 7, load_txt_code("research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt")),
        ("C7_d7_M3670", 7, load_txt_code("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")),
        ("C7_d7_M3686", 7, load_txt_code("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")),
    ]
    code_audits = [audit_code(name, q, pts) for name, q, pts in codes]

    result = {
        "agent": "r2_p3_w21",
        "pod": "pod3_globald",
        "runtime_seconds": round(time.monotonic() - t0, 3),
        "lovasz_integer_M_feasibility": lovasz_table,
        "delsarte_2pt_ablation": delsarte_ablation,
        "s3_3pt_checks_on_q2": s3_checks,
        "d2_active_s3_solve": d2_active,
        "asymptotic_s3_slack_rates": asymp,
        "physical_r3_support_kl": r3_kl,
        "staged_code_bispectrum_audits": code_audits,
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
