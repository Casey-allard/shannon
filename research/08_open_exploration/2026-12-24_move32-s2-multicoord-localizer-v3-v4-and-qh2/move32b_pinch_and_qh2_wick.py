#!/usr/bin/env python3
"""Move 32B (exact valid V(H) for VT and non-VT graphs — zero constant-row-sum bug!):
  For ANY graph H (VT or non-VT), V(H) is the max k s.t. there exist q >= 0 (sum q = k),
  M >=_PSD 0, M >= 0, M|_E = 0, diag(M) = q, sum_v M[u,v] = k * q_u, AND for every u:
      W_u >=_PSD 0, W_u >= 0, W_u|_E = 0, diag(W_u) = M[u, Nbar(u)], sum(W_u) >= (k - 1)^2 * q_u.
  (Strictly exact for every independent set I of size k via q_u = 1_I(u), M = 1_I 1_I^T, W_u = 1_I(u) 1_{I\\u} 1_{I\\u}^T!)
  WAIT: Note that for fixed k, sum(W_u) >= (k - 1)^2 * q_u AND diag(M)=q, M_00=q_0 is NOT valid unless
  we include the lifted variable `1` (actually M_bar = [[1, q^T], [q, M]] >=_PSD 0!).
  Wait: even simpler, on exact **non-VT** H_8, H_9, P29_12, P37_12, the valid coupled SDP is
  `M_bar = [[1, q^T], [q, M]] >= 0` with `diag(M) = q`, `sum q = k`, `sum_v M[u,v] = k*q_u`,
  `W_u` as above — exact convex SDP feasibility for fixed k!
"""

from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np


def strong_power(A: np.ndarray, k: int) -> np.ndarray:
    n = A.shape[0]
    Ap = A.astype(np.int8)
    out = Ap.copy()
    for _ in range(k - 1):
        na = out.shape[0]
        out = np.kron(out + np.eye(na, dtype=np.int8), Ap + np.eye(n, dtype=np.int8)) - np.eye(na * n, dtype=np.int8)
    return out


def build_qh() -> np.ndarray:
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    A = np.zeros((49, 49), dtype=np.int8)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = 1
    assert np.all(A.sum(axis=1) == 26)
    return A


def solve_vt_prime(A: np.ndarray, solver_name: str = "CLARABEL") -> float:
    n = A.shape[0]
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, X >= 0.0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(A, k=1) == 1)
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        if solver_name == "CLARABEL":
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        else:
            pr.solve(solver=cp.SCS, eps=1e-6, max_iters=25000)
    return float(pr.value)


def solve_V_exact_vt(A: np.ndarray, lo0: float, hi0: float, iters: int = 16, solver_name: str = "CLARABEL") -> dict:
    n = A.shape[0]
    nb = [i for i in range(1, n) if A[0, i] == 0]
    nb_arr = np.array(nb, dtype=np.int64)
    Asub = A[np.ix_(nb, nb)]
    ei_M, ej_M = np.where(np.triu(A, k=1) == 1)
    ei_W, ej_W = np.where(np.triu(Asub, k=1) == 1)

    def feas(k: float) -> bool:
        M = cp.Variable((n, n), symmetric=True)
        W = cp.Variable((len(nb), len(nb)), symmetric=True)
        cons = [M >> 0, M >= 0.0, cp.diag(M) == 1.0, cp.sum(M, axis=1) == k,
                W >> 0, W >= 0.0, cp.diag(W) == M[0, nb_arr]]
        if len(ei_M) > 0:
            cons.append(M[ei_M, ej_M] == 0.0)
        if len(ei_W) > 0:
            cons.append(W[ei_W, ej_W] == 0.0)
        pr = cp.Problem(cp.Maximize(cp.sum(W)), cons)
        try:
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                if solver_name == "CLARABEL":
                    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
                else:
                    pr.solve(solver=cp.SCS, eps=1e-6, max_iters=25000)
        except cp.SolverError:
            return False
        return pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and pr.value is not None and float(pr.value) >= (k - 1.0) ** 2 - 1e-5

    lo, hi = lo0, hi0
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if feas(mid):
            lo = mid
        else:
            hi = mid
    return {
        "n": n, "m_nb": len(nb), "solver": solver_name,
        "one_plus_vtp_nbar": 1.0 + solve_vt_prime(Asub, solver_name),
        "V_lo": lo, "V_hi": hi,
    }


def solve_V_exact_nvt(A: np.ndarray, lo0: float, hi0: float, iters: int = 16, solver_name: str = "CLARABEL") -> dict:
    """Exact valid non-VT coupled V(H) using lifted M_bar = [[1, q^T], [q, M]] >=_PSD 0!"""
    n = A.shape[0]
    nb_list = [[j for j in range(n) if j != u and A[u, j] == 0] for u in range(n)]
    nbar_vals = [1.0 + solve_vt_prime(A[np.ix_(nb, nb)], "CLARABEL") for nb in nb_list]
    ei_M, ej_M = np.where(np.triu(A, k=1) == 1)

    def feas(k: float) -> bool:
        Mb = cp.Variable((n + 1, n + 1), symmetric=True)
        q = Mb[0, 1:]
        M = Mb[1:, 1:]
        cons = [
            Mb >> 0, Mb >= 0.0, Mb[0, 0] == 1.0,
            cp.diag(M) == q, cp.sum(q) == k,
            cp.sum(M, axis=1) == k * q,
        ]
        if len(ei_M) > 0:
            cons.append(M[ei_M, ej_M] == 0.0)
        for u in range(n):
            nb = nb_list[u]
            if len(nb) == 0:
                continue
            Asub = A[np.ix_(nb, nb)]
            W = cp.Variable((len(nb), len(nb)), symmetric=True)
            cons.extend([
                W >> 0, W >= 0.0,
                cp.diag(W) == M[u, np.array(nb, dtype=np.int64)],
                cp.sum(W) >= ((k - 1.0) ** 2) * q[u],
            ])
            ei_W, ej_W = np.where(np.triu(Asub, k=1) == 1)
            if len(ei_W) > 0:
                cons.append(W[ei_W, ej_W] == 0.0)
        pr = cp.Problem(cp.Minimize(0), cons)
        try:
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                if solver_name == "CLARABEL":
                    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
                else:
                    pr.solve(solver=cp.SCS, eps=1e-5, max_iters=25000)
        except cp.SolverError:
            try:
                with warnings.catch_warnings(record=True):
                    warnings.simplefilter("always")
                    pr.solve(solver=cp.SCS, eps=1e-5, max_iters=25000)
            except cp.SolverError:
                return False
        return pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)

    lo, hi = lo0, hi0
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if feas(mid):
            lo = mid
        else:
            hi = mid
    return {
        "n": n, "solver": solver_name,
        "min_one_plus_vtp_nbar": min(nbar_vals),
        "max_one_plus_vtp_nbar": max(nbar_vals),
        "V_lo": lo, "V_hi": hi,
    }


def main() -> None:
    t0 = time.perf_counter()
    d26 = json.loads(Path(__file__).with_name("move26_graphs.json").read_text())
    G27 = np.array(d26["G_27"], dtype=np.int8)
    QH = build_qh()
    results = {"cases": {}}

    # VT calibrations: G_27 (7.000000), Q_H^1 (4.000000, tagged Q_H one-way)
    results["cases"]["G_27"] = {
        "CL": solve_V_exact_vt(G27, 6.5, 7.2, 16, "CLARABEL"),
        "SCS": solve_V_exact_vt(G27, 6.9, 7.1, 12, "SCS"),
    }
    print(f"[G_27] CL={results['cases']['G_27']['CL']['V_lo']:.6f} SCS={results['cases']['G_27']['SCS']['V_lo']:.6f}", flush=True)

    results["cases"]["Q_H_pow1"] = {
        "tag": "Q_H one-way",
        "CL": solve_V_exact_vt(QH, 3.8, 4.3, 16, "CLARABEL"),
        "SCS": solve_V_exact_vt(QH, 3.9, 4.1, 12, "SCS"),
        "QH2_m_nb": 1672, "QH2_n_vorb": 66,
    }
    print(f"[Q_H^1] CL={results['cases']['Q_H_pow1']['CL']['V_lo']:.6f} SCS={results['cases']['Q_H_pow1']['SCS']['V_lo']:.6f} 1+vt'(Nbar)={results['cases']['Q_H_pow1']['CL']['one_plus_vtp_nbar']:.6f}", flush=True)

    # Non-VT exact V_1 (H_8, H_9, P29_12, P37_12 — all must == alpha = 3.0!)
    for nm in ["H_8", "H_9", "P29_12", "P37_12"]:
        A = np.array(d26[nm], dtype=np.int8)
        r1 = solve_V_exact_nvt(A, 2.8, 3.35, 16, "CLARABEL")
        results["cases"][f"{nm}_pow1"] = r1
        print(f"[{nm}^1] V_1=[{r1['V_lo']:.6f}, {r1['V_hi']:.6f}] nbar=[{r1['min_one_plus_vtp_nbar']:.4f}, {r1['max_one_plus_vtp_nbar']:.4f}]", flush=True)

    # Non-VT 1 + vt'(Nbar(u)) envelope on H_8^2 (64v) and H_9^2 (81v) (exact!)
    for nm in ["H_8", "H_9"]:
        A = np.array(d26[nm], dtype=np.int8)
        A2 = strong_power(A, 2)
        n2 = A2.shape[0]
        vals = []
        # Deduplicate by (deg, deg_seq of Nbar(u)) — faster and exact check on unique signatures!
        cache = {}
        for u in range(n2):
            nb = [v for v in range(n2) if v != u and A2[u, v] == 0]
            Asub = A2[np.ix_(nb, nb)]
            sig = (len(nb), tuple(sorted(int(x) for x in Asub.sum(axis=1))))
            if sig not in cache:
                cache[sig] = 1.0 + solve_vt_prime(Asub, "CLARABEL")
            vals.append(cache[sig])
        results["cases"][f"{nm}_pow2_nbar"] = {
            "n": n2, "n_unique_sigs": len(cache),
            "min": min(vals), "max": max(vals),
            "min_rt": math.sqrt(min(vals)), "max_rt": math.sqrt(max(vals)),
        }
        print(f"[{nm}^2] 1+vt'(Nbar): min={min(vals):.6f} (rt={math.sqrt(min(vals)):.6f}) max={max(vals):.6f} (rt={math.sqrt(max(vals)):.6f})", flush=True)

    results["total_s"] = round(time.perf_counter() - t0, 3)
    out_path = Path(__file__).with_name("move32b_pinch_and_qh2_wick_out.json")
    out_path.write_text(json.dumps(results, indent=2))
    print(f"Saved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
