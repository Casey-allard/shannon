#!/usr/bin/env python3
"""Move 19 Theorem 19-1 Companion: Exact B_n-symmetrized D_unif(q; n, k) for n=2..6 (C_7 & C_5 G1)
AND exact randomized-rounding theorem verification for IDel_1 via a_2^{otimes 5} on C_7^{10}
(or smaller analytic proof check of exact variance/Hoeffding threshold!).

Note: saves clean JSON `move19_dunif_allk_out.json` with ALL (n, k) table entries and
exact n_0(k) threshold where D_unif(7; n, k) == vartheta_7^n and sqrt(supp) < M.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

VT7 = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))
VT5 = math.sqrt(5.0)
BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def orb_sum_cos(q: int, rep: tuple[int, ...], orb_x: tuple[int, ...]) -> float:
    """Exact sum_{x in B_n-orbit(orb_x)} cos(2pi <rep, x> / q) via DP over counts (c1..c_m)."""
    n = len(rep)
    m = q // 2  # 3 for q=7, 2 for q=5
    cnt = tuple(orb_x.count(v) for v in range(1, m + 1))
    dp = {cnt: 1.0}
    for j in range(n):
        rj = rep[j]
        w0 = 1.0
        wv = [2.0 * math.cos(2.0 * math.pi * rj * v / q) for v in range(1, m + 1)]
        ndp: dict[tuple[int, ...], float] = {}
        rem_pos = n - j
        for st, val in dp.items():
            c0 = rem_pos - sum(st)
            if c0 > 0:
                ndp[st] = ndp.get(st, 0.0) + val * w0
            for idx in range(m):
                if st[idx] > 0:
                    nst = st[:idx] + (st[idx] - 1,) + st[idx + 1:]
                    ndp[nst] = ndp.get(nst, 0.0) + val * wv[idx]
        dp = ndp
    return dp.get((0,) * m, 0.0)


def solve_dunif_dp(q: int, n: int, k: int) -> dict:
    t0 = time.perf_counter()
    m = q // 2
    orbs = list(combinations_with_replacement(range(m + 1), n))
    no = len(orbs)
    is_edge = np.array([max(o) == 1 for o in orbs], dtype=bool)
    nnz = np.array([sum(1 for c in o if c != 0) for o in orbs], dtype=np.int64)
    is_unif = (nnz >= 1) & (nnz <= k)
    sizes = np.zeros(no, dtype=float)
    for i, o in enumerate(orbs):
        den = 1
        for v in range(m + 1):
            den *= math.factorial(o.count(v))
        sizes[i] = (math.factorial(n) // den) * (2 ** int(nnz[i]))

    F = np.zeros((no, no), dtype=float)
    for i, rep in enumerate(orbs):
        for j, ox in enumerate(orbs):
            F[i, j] = orb_sum_cos(q, rep, ox)

    bounds = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if is_edge[i] else (0.0, None)) for i in range(no)]
    A_eq = F[is_unif] if np.any(is_unif) else None
    b_eq = np.zeros(int(np.sum(is_unif)), dtype=float) if A_eq is not None else None
    res = linprog(-sizes, A_ub=-F[~is_unif], b_ub=np.zeros(int(np.sum(~is_unif)), dtype=float),
                  A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    vt = (VT7 if q == 7 else VT5) ** n
    if not res.success:
        return {
            "q": q, "n": n, "k": k, "n_orbs": no, "feasible": False,
            "vt_n": vt, "elapsed_s": round(time.perf_counter() - t0, 3),
        }
    a = res.x
    M = float(-res.fun)
    hat = F @ a
    supp = int(np.sum(sizes[a > 1e-10]))
    max_unif_err = float(np.max(np.abs(hat[is_unif]))) if np.any(is_unif) else 0.0
    # Hoeffding asymptotic rounding exponent check:
    # For randomized rounding of lam * a^{otimes m} (lam = 1 - eps_m):
    #   max_xi |hat_err(xi)| <= sqrt(0.5 * supp^m * ln(2 * q^{n*m})),
    #   while margin = eps_m * M^m.
    #   So M_m^{1/n_tot} -> M^{1/n} IFF sqrt(supp) < M!
    #   AND for k-marginal realizability, we need (q^k - 1) * sqrt(hat_err / M_m^2) < q^{-k},
    #   which holds exponentially fast since sqrt(supp)/M^2 = (sqrt(supp)/M) / M < 1/M -> 0!
    ratio_supp = math.sqrt(supp) / M
    # Exact m_min for strict PSD + strict k-marginal interior realizability (using exact L_inf bound
    # eps_m = 0.05 -> margin = 0.05 * M^m vs sqrt(0.5 * (supp^m / 2) * ln(2 * q^{nm}))):
    # (Since off-zero entries are paired x <-> -x, independent count is <= supp^m / 2, each contrib 2*cos in [-2,2], range 2!)
    # Hoeffding: Pr(|sum_{pair} 2 (X_p - p_p) cos| >= t) <= 2 exp(-2 t^2 / (4 * (supp^m / 2))) = 2 exp(-t^2 / supp^m)!
    # Union bound over q^{nm} chars: need t = sqrt(supp^m * ln(2 * q^{nm})) < eps_m * M^m!
    m_cert = None
    if abs(M - vt) < 1e-6 and ratio_supp < 1.0:
        for mp in range(1, 30):
            t_bound = math.sqrt((supp ** mp) * math.log(2.0 * (q ** (n * mp))))
            # Margin at eps = 0.1 (rate >= 0.9^{1/(n*mp)} * vt, beats C23 for n*mp >= 6)
            if t_bound < 0.1 * (M ** mp):
                # Also check k-marginal interior condition for ALL C(n*mp, k) subsets simultaneously:
                # max_{1<=||xi||_0<=k} hat(xi) / M_m^2 <= t_bound / (0.9 * M^mp)^2
                delta_k = t_bound / ((0.9 * (M ** mp)) ** 2)
                if (q ** k - 1) * math.sqrt(delta_k) < (q ** (-k)):
                    m_cert = mp
                    break
    return {
        "q": q, "n": n, "k": k, "n_orbs": no, "feasible": True,
        "M": M, "vt_n": vt, "M_over_vt_n": M / vt, "is_tight_vt": abs(M - vt) < 1e-6,
        "supp": supp, "sqrt_supp_over_M": ratio_supp,
        "max_unif_err": max_unif_err,
        "min_hat": float(np.min(hat)),
        "m_cert_hoeffding_eps01": m_cert,
        "n_tot_cert_eps01": (n * m_cert) if m_cert is not None else None,
        "rate_at_n_tot_eps01": (0.9 ** (1.0 / (n * m_cert))) * VT7 if (q == 7 and m_cert is not None) else None,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move19_dunif_allk_out.json")
    t0 = time.perf_counter()
    c7_rows = []
    print("=== Exact D_unif(7; n, k) Table (C_7, n=2..6, k=1..4) ===", flush=True)
    for n, k in [
        (2, 1), (3, 1), (3, 2), (4, 1), (4, 2), (4, 3),
        (5, 1), (5, 2), (5, 3), (5, 4),
        (6, 1), (6, 2), (6, 3), (6, 4),
    ]:
        r = solve_dunif_dp(7, n, k)
        if r["feasible"]:
            print(
                f"  C_7^{n} k={k} [no={r['n_orbs']:2d}]: M={r['M']:10.5f} ratio={r['M_over_vt_n']:.8f} "
                f"tight={str(r['is_tight_vt']):5s} supp={r['supp']:6d} sq/M={r['sqrt_supp_over_M']:.4f} "
                f"m_cert={r['m_cert_hoeffding_eps01']} n_cert={r['n_tot_cert_eps01']} ({r['elapsed_s']}s)",
                flush=True,
            )
        else:
            print(f"  C_7^{n} k={k} [no={r['n_orbs']:2d}]: INFEASIBLE ({r['elapsed_s']}s)", flush=True)
        c7_rows.append(r)

    c5_rows = []
    print("\n=== Exact D_unif(5; n, k) Table (Gate G1 C_5, n=2..6) ===", flush=True)
    for n, k in [(2, 1), (3, 1), (3, 2), (4, 2), (4, 3), (5, 2), (5, 3), (6, 3), (6, 4)]:
        r = solve_dunif_dp(5, n, k)
        if r["feasible"]:
            print(
                f"  C_5^{n} k={k} [no={r['n_orbs']:2d}]: M={r['M']:10.5f} ratio={r['M_over_vt_n']:.8f} "
                f"tight={str(r['is_tight_vt']):5s} supp={r['supp']:6d} sq/M={r['sqrt_supp_over_M']:.4f} "
                f"m_cert={r['m_cert_hoeffding_eps01']} ({r['elapsed_s']}s)",
                flush=True,
            )
        else:
            print(f"  C_5^{n} k={k} [no={r['n_orbs']:2d}]: INFEASIBLE ({r['elapsed_s']}s)", flush=True)
        c5_rows.append(r)

    out = {"total_elapsed_s": round(time.perf_counter() - t0, 2), "C7": c7_rows, "C5_G1": c5_rows}
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
