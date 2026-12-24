#!/usr/bin/env python3
"""Move 21A: IDel_4 boundary — exact B_n-symmetrized D_unif(q; n, k) DP LPs for n = 7, 8
on C_7 and n = 6, 7, 8 on C_5 (Gate G1), with rigorous 3x sum-adjusted Hoeffding check.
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


def orb_sum_cos(q: int, rep: tuple[int, ...], orb_x: tuple[int, ...]) -> float:
    n, m = len(rep), q // 2
    cnt = tuple(orb_x.count(v) for v in range(1, m + 1))
    dp = {cnt: 1.0}
    for j in range(n):
        rj = rep[j]
        wv = [2.0 * math.cos(2.0 * math.pi * rj * v / q) for v in range(1, m + 1)]
        ndp: dict[tuple[int, ...], float] = {}
        rem_pos = n - j
        for st, val in dp.items():
            c0 = rem_pos - sum(st)
            if c0 > 0:
                ndp[st] = ndp.get(st, 0.0) + val
            for idx in range(m):
                if st[idx] > 0:
                    nst = st[:idx] + (st[idx] - 1,) + st[idx + 1:]
                    ndp[nst] = ndp.get(nst, 0.0) + val * wv[idx]
        dp = ndp
    return dp.get((0,) * m, 0.0)


def solve_dunif(q: int, n: int, k: int) -> dict:
    t0 = time.perf_counter()
    m = q // 2
    orbs = list(combinations_with_replacement(range(m + 1), n))
    no = len(orbs)
    is_edge = np.array([max(o) == 1 for o in orbs], dtype=bool)
    nnz = np.array([sum(1 for c in o if c != 0) for o in orbs], dtype=np.int64)
    is_unif = (nnz >= 1) & (nnz <= k)
    sizes = np.array(
        [(math.factorial(n) // math.prod(math.factorial(o.count(v)) for v in range(m + 1))) * (2 ** int(nnz[i])) for i, o in enumerate(orbs)],
        dtype=float,
    )
    F = np.array([[orb_sum_cos(q, r, o) for o in orbs] for r in orbs], dtype=float)
    bounds = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if is_edge[i] else (0.0, None)) for i in range(no)]
    A_eq = F[is_unif] if np.any(is_unif) else None
    b_eq = np.zeros(int(np.sum(is_unif)), dtype=float) if A_eq is not None else None
    res = linprog(-sizes, A_ub=-F[~is_unif], b_ub=np.zeros(int(np.sum(~is_unif))),
                  A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    vt = (VT7 if q == 7 else VT5) ** n
    if not res.success:
        return {"q": q, "n": n, "k": k, "n_orbs": no, "feasible": False, "vt_n": vt, "elapsed_s": round(time.perf_counter() - t0, 3)}
    a = res.x
    M0 = float(-res.fun)
    hat = F @ a
    supp = int(np.sum(sizes[a > 1e-10]))
    max_off = float(np.max(a[1:]))
    sq_over_M = math.sqrt(supp) / M0
    m_rig = None
    if abs(M0 - vt) < 1e-4 and sq_over_M < 1.0 and max_off < 1.0:
        for mp in range(1, 45):
            Mm = math.floor(0.95 * (M0 ** mp))
            err3 = 3.0 * math.sqrt((supp ** mp) * math.log(2.0 * (q ** (n * mp))))
            if Mm > 2 and err3 < 0.05 * Mm - 1.0:
                delta_k = (0.05 * Mm + err3) / (Mm * Mm)
                if (q ** k - 1) * math.sqrt(delta_k) < (q ** (-k)):
                    m_rig = mp
                    break
    return {
        "q": q, "n": n, "k": k, "n_orbs": no, "feasible": True,
        "M0": M0, "vt_n": vt, "ratio": M0 / vt, "is_tight_vt": abs(M0 - vt) < 1e-4,
        "supp": supp, "max_off": max_off, "sq_over_M": sq_over_M,
        "max_unif_err": float(np.max(np.abs(hat[is_unif]))) if np.any(is_unif) else 0.0,
        "min_hat": float(np.min(hat)),
        "m_rig_3x": m_rig, "n_rig_3x": (n * m_rig) if m_rig is not None else None,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move21a_idel4_boundary_wick_out.json")
    t0 = time.perf_counter()
    c7 = []
    print("=== Move 21A: IDel_4 Boundary — D_unif(7; 7..8, 3..5) ===", flush=True)
    for n, k in [(7, 3), (7, 4), (7, 5), (8, 3), (8, 4), (8, 5)]:
        r = solve_dunif(7, n, k)
        if r["feasible"]:
            print(f"  C_7^{n} k={k} [no={r['n_orbs']:3d}]: M0={r['M0']:11.4f} ratio={r['ratio']:.8f} supp={r['supp']:7d} max_off={r['max_off']:.4f} sq/M={r['sq_over_M']:.4f} m_rig={r['m_rig_3x']} ({r['elapsed_s']}s)", flush=True)
        else:
            print(f"  C_7^{n} k={k} [no={r['n_orbs']:3d}]: INFEASIBLE ({r['elapsed_s']}s)", flush=True)
        c7.append(r)

    c5 = []
    print("\n=== Gate G1: D_unif(5; 6..8, 3..4) ===", flush=True)
    for n, k in [(6, 3), (7, 3), (7, 4), (8, 4)]:
        r = solve_dunif(5, n, k)
        if r["feasible"]:
            print(f"  C_5^{n} k={k} [no={r['n_orbs']:3d}]: M0={r['M0']:11.4f} ratio={r['ratio']:.8f} supp={r['supp']:7d} max_off={r['max_off']:.4f} sq/M={r['sq_over_M']:.4f} m_rig={r['m_rig_3x']} ({r['elapsed_s']}s)", flush=True)
        else:
            print(f"  C_5^{n} k={k} [no={r['n_orbs']:3d}]: INFEASIBLE ({r['elapsed_s']}s)", flush=True)
        c5.append(r)

    out = {"total_elapsed_s": round(time.perf_counter() - t0, 2), "C7": c7, "C5_G1": c5}
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
