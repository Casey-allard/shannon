#!/opt/homebrew/opt/python@3.15/bin/python3
r"""Gate v8 Species 1 evaluator for r2_p3_w21 (honest kill record).

Evaluates the full-band (Z_q^d \ {0}) Donsker-Varadhan Gibbs KL bound extended
with 3-point / S_3 bispectrum modulus checks at valid integer M = floor(vartheta^d)
(note: M = ceil(vartheta^d) is already infeasible at degree 2 via Lovasz K_Lov >= 0).

Explicitly reports C_5 @ sqrt(5) null-separation control values, which are
strictly positive (~0.034..0.153 nats >> 1e-9), so Gate v8 REJECTS this extension
under species1.c5_null_separation.
"""
from __future__ import annotations

import cmath
import json
import math
import numpy as np
from scipy.optimize import minimize

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)


def _build_type_table(q: int, d: int) -> tuple[np.ndarray, np.ndarray, list[float]]:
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


def _elem_sym_matrix(types: np.ndarray, cos_vals: list[float], d: int) -> np.ndarray:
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


def _full_band_gibbs_with_s3_check(q: int, d: int, m_size: float) -> tuple[float, float, float]:
    types, lcs, cos_vals = _build_type_table(q, d)
    keep = types[:, 0] < d
    types = types[keep]
    lcs = lcs[keep]
    n_tot = q ** d
    log_vol = math.log(n_tot - 1)
    r_val = n_tot / m_size - 1.0

    e_mat = _elem_sym_matrix(types, cos_vals, d)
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

    res = minimize(obj_grad, np.zeros(fb.shape[1]), jac=True, hess=hess, method="trust-ncg", options={"gtol": 1e-13, "maxiter": 200})
    lam_raw = (vt[ks].T @ (res.x / sv[ks])) / scale
    z = lcs + fc @ lam_raw
    zm = float(z.max())
    ez = np.exp(z - zm)
    se = float(ez.sum())
    dkl_dual = -(zm + math.log(se) - log_vol)
    log_p_orb = z - zm - math.log(se)
    p_per = np.exp(log_p_orb - lcs)

    # Expand to full q^d grid and check strongest S_3 modulus constraint ratio (1 and exp(i*5pi/7) / exp(i*3pi/5))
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
    sq = np.sqrt(tbl[key_grid])

    max_s3_ratio = 0.0
    for alpha in (1.0 + 0j, cmath.exp(1j * (5 if q == 7 else 3) * math.pi / q)):
        a1 = np.array([1.0 + alpha * cmath.exp(-2j * math.pi * k / q) for k in range(q)], dtype=np.complex128)
        ahat = np.ones((q,) * d, dtype=np.complex128)
        for ax in range(d):
            shp = [1] * d
            shp[ax] = q
            ahat *= a1.reshape(shp)
        a0 = (1.0 + alpha) ** d
        sum_nz_2 = (n_tot / m_size) * ((1.0 + alpha ** 2) ** d) - (a0 ** 2)
        s3_a = (n_tot ** 2) / (m_size ** 2) * ((1.0 + alpha ** 3) ** d) - (a0 ** 3) - 3.0 * a0 * sum_nz_2
        sa_phys = np.real(np.fft.ifftn(np.abs(ahat) * sq))
        lhs_a = (n_tot ** 2) * float(np.sum(sa_phys ** 3))
        max_s3_ratio = max(max_s3_ratio, (abs(s3_a) / (r_val ** 1.5)) / lhs_a)

    # Pure 3-point increment is 0.0 whenever max_s3_ratio <= 1.0 (all constraints slack)
    delta_3pt = 0.0 if max_s3_ratio <= 1.0 else float("nan")
    return dkl_dual, delta_3pt, max_s3_ratio


def main() -> None:
    vals: dict[str, float] = {}
    c5_ctrl: dict[str, float] = {}
    details: dict[str, dict[str, float]] = {}
    for d in (4, 5, 6, 7):
        m7_floor = float(math.floor(VARTHETA_C7 ** d))
        d7, inc7, rat7 = _full_band_gibbs_with_s3_check(7, d, m7_floor)
        vals[f"d{d}"] = d7 + inc7
        d5, inc5, rat5 = _full_band_gibbs_with_s3_check(5, d, SQRT5 ** d)
        c5_ctrl[f"d{d}"] = d5 + inc5
        details[f"d{d}"] = {
            "C7_M_floor": m7_floor,
            "C7_M_ceil_infeasible_deg2": float(math.ceil(VARTHETA_C7 ** d)),
            "C7_max_s3_ratio": rat7,
            "C7_delta_3pt": inc7,
            "C5_max_s3_ratio": rat5,
            "C5_delta_3pt": inc5,
        }
    out = {
        "candidate_id": "R2-P3-W21-S3-GIBBS-KL",
        "species": "species1",
        "metric_name": "full_band_d2_plus_s3_bispectrum_gibbs_kl_nats",
        "direction": "higher_is_better",
        "values": vals,
        "c5_control": c5_ctrl,
        "is_certified_all_coords": True,
        "assumes_irrational_integer_size": False,
        "details": details,
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
