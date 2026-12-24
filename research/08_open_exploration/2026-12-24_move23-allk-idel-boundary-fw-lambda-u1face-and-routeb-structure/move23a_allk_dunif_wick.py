#!/usr/bin/env python3
"""Move 23A: All-k IDel_k phase law (n=2..12) on C_7 and C_5 (Gate G1), plus
exact algebraic verification of the closed-form C_7 (n=2, k=1) kernel.

Uses exact B_n-symmetrized D_unif(q; n, k) DP LPs (HiGHS) with log-space
3x sum-adjusted Hoeffding rounding threshold m_rig_3x (overflow-safe for all n, mp).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
VT7 = 7.0 / VBAR_7
VT5 = math.sqrt(5.0)


def verify_closed_form_c7_2_1() -> dict:
    """Verify exact closed-form C_7 (n=2, k=1) kernel:
    hat_a(xi)/M = 1_{(0,0)} + (beta_0/2) 1_{orb(1,3)} + (beta_0^2/2) 1_{orb(2,3)}.
    """
    M = VT7 ** 2
    hat = np.zeros((7, 7), dtype=np.float64)
    hat[0, 0] = M
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            for (u, v) in [(1, 3), (3, 1)]:
                hat[(s1 * u) % 7, (s2 * v) % 7] = M * (BETA0_7 / 2.0)
            for (u, v) in [(2, 3), (3, 2)]:
                hat[(s1 * u) % 7, (s2 * v) % 7] = M * ((BETA0_7 ** 2) / 2.0)
    a = np.fft.ifftn(hat).real
    # 1-marginal frequencies: ||xi||_0 == 1
    unif_vals = [float(hat[i, 0]) for i in range(1, 7)] + [float(hat[0, j]) for j in range(1, 7)]
    edges = [(0, 1), (0, 6), (1, 0), (6, 0), (1, 1), (1, 6), (6, 1), (6, 6)]
    edge_vals = [abs(float(a[x, y])) for x, y in edges]
    sum_hat_over_M = float(np.sum(hat) / M)
    vbar2 = VBAR_7 ** 2
    return {
        "M": M,
        "vbar_7_sq": vbar2,
        "sum_hat_over_M": sum_hat_over_M,
        "sum_hat_formula_err": abs(sum_hat_over_M - vbar2),
        "a0": float(a[0, 0]),
        "a0_err": abs(float(a[0, 0]) - 1.0),
        "max_edge_abs": max(edge_vals),
        "min_a": float(np.min(a)),
        "max_off_a": float(max(a[x, y] for x in range(7) for y in range(7) if (x, y) != (0, 0))),
        "max_1marg_hat": max(abs(v) for v in unif_vals),
        "sum_a": float(np.sum(a)),
        "sum_a_err": abs(float(np.sum(a)) - M),
        "supp": int(np.sum(a > 1e-12)),
        "valid": (
            abs(float(a[0, 0]) - 1.0) < 1e-13
            and max(edge_vals) < 1e-13
            and float(np.min(a)) > -1e-13
            and max(abs(v) for v in unif_vals) < 1e-15
            and abs(float(np.sum(a)) - M) < 1e-12
        ),
    }


def orb_sum_cos_row(args: tuple[int, tuple[int, ...], list[tuple[int, ...]], list[tuple[int, ...]]]) -> list[float]:
    q, rep, orbs, orb_cnts = args
    n, m = len(rep), q // 2
    # Precompute cos weights for each coordinate position j of rep
    wv_all = [[2.0 * math.cos(2.0 * math.pi * rep[j] * v / q) for v in range(1, m + 1)] for j in range(n)]
    # Memoize DP by target cnt? Compute direct per orb_x (fast for small m=2,3!)
    row = []
    # Reverse DP from bottom up? Actually cache DP states per (j, cnt) across all orb_x?
    # Simpler: forward DP per orb_x takes tiny time in CPython when skipping exact zero-sum branches.
    for cnt in orb_cnts:
        dp = {cnt: 1.0}
        for j in range(n):
            wv = wv_all[j]
            ndp: dict[tuple[int, ...], float] = {}
            rem_pos = n - j
            for st, val in dp.items():
                s_st = sum(st)
                c0 = rem_pos - s_st
                if c0 > 0:
                    ndp[st] = ndp.get(st, 0.0) + val
                for idx in range(m):
                    si = st[idx]
                    if si > 0:
                        nst = st[:idx] + (si - 1,) + st[idx + 1:]
                        ndp[nst] = ndp.get(nst, 0.0) + val * wv[idx]
            dp = ndp
        row.append(dp.get((0,) * m, 0.0))
    return row


def compute_m_rig_3x_log(q: int, n: int, k: int, M0: float, supp: int, max_mp: int = 80) -> int | None:
    """Overflow-safe log-space 3x sum-adjusted Hoeffding check for D_unif^m."""
    ln_M0 = math.log(M0)
    ln_supp = math.log(supp)
    ln_q = math.log(q)
    ln_qk_minus_1 = math.log(q ** k - 1)
    target_neg_k = -k * ln_q
    ln_005 = math.log(0.05)
    ln_095 = math.log(0.95)
    for mp in range(1, max_mp + 1):
        ln_Mm = ln_095 + mp * ln_M0
        if ln_Mm <= math.log(3.0):
            continue
        ln_err3 = math.log(3.0) + 0.5 * (mp * ln_supp + math.log(math.log(2.0) + n * mp * ln_q))
        ln_ratio = ln_err3 - ln_Mm
        # Need err3 < 0.05 * Mm - 1.0  <=>  err3/Mm < 0.05 - 1/Mm
        rhs_eps = 0.05 - (math.exp(-ln_Mm) if ln_Mm < 50.0 else 0.0)
        if rhs_eps <= 0.0 or ln_ratio >= math.log(rhs_eps):
            continue
        # delta_k = (0.05 * Mm + err3) / Mm^2 = (0.05 + err3/Mm) / Mm
        ln_delta_k = math.log(0.05 + math.exp(ln_ratio)) - ln_Mm
        if ln_qk_minus_1 + 0.5 * ln_delta_k < target_neg_k:
            return mp
    return None


def solve_fourier_matrix(q: int, n: int, pool: ProcessPoolExecutor) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    m = q // 2
    orbs = list(combinations_with_replacement(range(m + 1), n))
    orb_cnts = [tuple(o.count(v) for v in range(1, m + 1)) for o in orbs]
    is_edge = np.array([max(o) == 1 for o in orbs], dtype=bool)
    nnz = np.array([sum(1 for c in o if c != 0) for o in orbs], dtype=np.int64)
    sizes = np.array(
        [(math.factorial(n) // math.prod(math.factorial(o.count(v)) for v in range(m + 1))) * (2 ** int(nnz[i])) for i, o in enumerate(orbs)],
        dtype=np.float64,
    )
    if len(orbs) <= 80:
        F = np.array([orb_sum_cos_row((q, r, orbs, orb_cnts)) for r in orbs], dtype=np.float64)
    else:
        rows = list(pool.map(orb_sum_cos_row, [(q, r, orbs, orb_cnts) for r in orbs], chunksize=4))
        F = np.array(rows, dtype=np.float64)
    return orbs, F, sizes, is_edge, nnz


def solve_k_from_F(q: int, n: int, k: int, orbs: list[tuple[int, ...]], F: np.ndarray, sizes: np.ndarray,
                   is_edge: np.ndarray, nnz: np.ndarray, record_spec: bool = False) -> dict:
    t0 = time.perf_counter()
    no = len(orbs)
    is_unif = (nnz >= 1) & (nnz <= k)
    bounds = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if is_edge[i] else (0.0, None)) for i in range(no)]
    # Scale both constraint rows and objective by max abs for exact HiGHS conditioning at large n
    row_scale = np.maximum(np.max(np.abs(F), axis=1), 1.0)
    F_sc = F / row_scale[:, None]
    obj_scale = float(np.max(sizes))
    c_sc = -sizes / obj_scale
    A_eq = F_sc[is_unif] if np.any(is_unif) else None
    b_eq = np.zeros(int(np.sum(is_unif)), dtype=np.float64) if A_eq is not None else None
    res = linprog(c_sc, A_ub=-F_sc[~is_unif], b_ub=np.zeros(int(np.sum(~is_unif))),
                  A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs",
                  options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
    vt = (VT7 if q == 7 else VT5) ** n
    it_ceil = math.floor(n * math.log(VT7 if q == 7 else VT5, q))
    base = {"q": q, "n": n, "k": k, "n_orbs": no, "k_ceil_info": it_ceil, "k_over_n": k / n, "vt_n": vt}
    if not res.success:
        base.update({"feasible": False, "status": str(res.message), "elapsed_s": round(time.perf_counter() - t0, 3)})
        return base
    a = res.x
    M0 = float(np.dot(sizes, a))
    hat = F @ a
    supp = int(np.sum(sizes[a > 1e-10]))
    max_off = float(np.max(a[1:])) if no > 1 else 0.0
    sq_over_M = math.sqrt(supp) / M0
    m_rig = compute_m_rig_3x_log(q, n, k, M0, supp, max_mp=80) if (abs(M0 - vt) / vt < 1e-7 and sq_over_M < 1.0 and max_off < 1.0) else None
    spec_nz = [
        {"orb": list(orbs[i]), "size": int(sizes[i]), "hat_over_M": float(hat[i] / M0)}
        for i in range(no) if hat[i] / M0 > 1e-8
    ]
    # Also check exact unscaled relative feasibility for reporting
    rel_hat = (F @ a) / np.maximum(row_scale, 1.0)
    out = {
        **base,
        "feasible": True,
        "M0": M0,
        "ratio": M0 / vt,
        "is_tight_vt": abs(M0 - vt) / vt < 1e-7,
        "supp": supp,
        "max_off": max_off,
        "sq_over_M": sq_over_M,
        "max_unif_err": float(np.max(np.abs(hat[is_unif]))) if np.any(is_unif) else 0.0,
        "max_unif_rel_err": float(np.max(np.abs(rel_hat[is_unif]))) if np.any(is_unif) else 0.0,
        "min_hat": float(np.min(hat)),
        "min_rel_hat": float(np.min(rel_hat)),
        "m_rig_3x": m_rig,
        "n_rig_3x": (n * m_rig) if m_rig is not None else None,
        "spec_nonzero_count": len(spec_nz),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    if record_spec:
        spec_sorted = sorted(spec_nz, key=lambda x: (-x["hat_over_M"] * x["size"], x["orb"]))
        out["spec_nonzero_top"] = spec_sorted[:8]
    return out


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move23a_allk_dunif_wick_out.json")
    t0 = time.perf_counter()

    cf = verify_closed_form_c7_2_1()
    print(f"=== Closed-form C_7 (2,1): valid={cf['valid']} a0_err={cf['a0_err']:.2e} max_edge={cf['max_edge_abs']:.2e} min_a={cf['min_a']:.2e} max_1marg={cf['max_1marg_hat']:.2e} ===", flush=True)
    assert cf["valid"], f"Closed-form C_7 (2,1) failed: {cf}"

    log7_vt7 = math.log(VT7, 7.0)
    log5_vt5 = math.log(VT5, 5.0)
    print(f"Information-theoretic ceilings: log_7(vt_7)={log7_vt7:.8f}, log_5(vt_5)={log5_vt5:.8f}\n", flush=True)

    c7_rows = []
    c5_rows = []
    with ProcessPoolExecutor(max_workers=16) as pool:
        print("=== C_7 D_unif(7; n, k) Phase Law (n=2..12) ===", flush=True)
        for n in range(2, 13):
            tf = time.perf_counter()
            orbs, F, sizes, is_edge, nnz = solve_fourier_matrix(7, n, pool)
            k_star = math.floor(n * log7_vt7)
            ks = sorted({max(1, k_star - 1), k_star, k_star + 1})
            print(f"  [n={n:2d}, no={len(orbs):3d}, k*={k_star}, F built in {time.perf_counter()-tf:.2f}s]", flush=True)
            for k in ks:
                if k >= n:
                    continue
                rec_spec = (k == k_star and n in {2, 4, 5, 7, 9, 10, 12})
                r = solve_k_from_F(7, n, k, orbs, F, sizes, is_edge, nnz, record_spec=rec_spec)
                if r["feasible"]:
                    print(f"    ({n:2d},{k}) M0/vt^n={r['ratio']:.8f} supp={r['supp']:10d} sq/M={r['sq_over_M']:.4f} m_rig={str(r['m_rig_3x']):>4s} spec_nz={r['spec_nonzero_count']:3d} ({r['elapsed_s']}s)", flush=True)
                else:
                    print(f"    ({n:2d},{k}) INFEASIBLE ({r['elapsed_s']}s)", flush=True)
                c7_rows.append(r)

        print("\n=== Gate G1: C_5 D_unif(5; n, k) Phase Law (n=2..12) ===", flush=True)
        for n in range(2, 13):
            tf = time.perf_counter()
            orbs, F, sizes, is_edge, nnz = solve_fourier_matrix(5, n, pool)
            k_star = n // 2
            ks = sorted({max(1, k_star - 1), k_star, k_star + 1})
            print(f"  [n={n:2d}, no={len(orbs):3d}, k*={k_star}, F built in {time.perf_counter()-tf:.2f}s]", flush=True)
            for k in ks:
                if k >= n:
                    continue
                rec_spec = (k == k_star and n in {2, 4, 6, 8, 10, 12})
                r = solve_k_from_F(5, n, k, orbs, F, sizes, is_edge, nnz, record_spec=rec_spec)
                if r["feasible"]:
                    print(f"    ({n:2d},{k}) M0/vt^n={r['ratio']:.8f} supp={r['supp']:10d} sq/M={r['sq_over_M']:.4f} m_rig={str(r['m_rig_3x']):>4s} spec_nz={r['spec_nonzero_count']:3d} ({r['elapsed_s']}s)", flush=True)
                else:
                    print(f"    ({n:2d},{k}) INFEASIBLE ({r['elapsed_s']}s)", flush=True)
                c5_rows.append(r)

    out = {
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "log7_vt7": log7_vt7,
        "log5_vt5": log5_vt5,
        "closed_form_c7_2_1": cf,
        "C7": c7_rows,
        "C5_G1": c5_rows,
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
