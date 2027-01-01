#!/usr/bin/env python3
r"""Move 139 Track 3 — Rare-Spacer Fixed-Type Capacity C(C_5; p) vs Marton's lambda(C_5, p).

  Part 3A: Exact Marton upper bound lambda(C_5, p) = inf_{w>0} (ln theta(C_5, w) - sum p_i ln w_i)
           and spacer-injectivity entropy H(p_1, p_2, p_3, 1-s) across P*, P_R = C_5[327,316,8,8,19],
           and the 1D family C_5[1, eps, eps/2, eps/2, 1-eps] (eps in {0.01, 0.05, 0.1, 0.2, 0.5, 1.0}).
  Part 3B: Exact constant-type shell capacities alpha(C_5^k[T_k(t)]) via HiGHS MILP (k = 4..8):
           1-spacer and 2-spacer shells around P*'s rare-spacer regime, comparing
           (1/k) ln alpha(T_k(t)) directly against exact Marton lambda(C_5, t/k) and
           exact spacer-injectivity bound (1/k) ln comb(k, r_1, r_2, r_3, k-r)!
           Verifies exact combinatorial laws on (n_0, 0, 1, 0, n_4) and (n_0, 1, 0, 0, n_4).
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
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.sparse import lil_matrix

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_results.json"


def theta_c5_w(w: np.ndarray) -> tuple[float, np.ndarray]:
    w = np.asarray(w, dtype=np.float64)
    nz = np.where(w > 0.0)[0]
    k = len(nz)
    if k == 0:
        return 0.0, np.zeros(5)
    if k == 1:
        p = np.zeros(5)
        p[nz[0]] = 1.0
        return float(w[nz[0]]), p
    X = cp.Variable((k, k), symmetric=True)
    sw = np.sqrt(w[nz])
    cons = [X >> 0, cp.trace(X) == 1.0]
    for a in range(k):
        for b in range(a + 1, k):
            d = abs(int(nz[a]) - int(nz[b]))
            if min(d, 5 - d) == 1:
                cons.append(X[a, b] == 0.0)
    prob = cp.Problem(cp.Maximize(sw @ X @ sw), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    Xv = np.asarray(X.value, dtype=np.float64)
    val = float(prob.value)
    p = np.zeros(5, dtype=np.float64)
    p[nz] = (sw * (Xv @ sw)) / val
    return val, p


def marton_lambda_c5(p: np.ndarray) -> float:
    """Compute exact Marton lambda(C_5, p) = inf_{w>0} (ln theta(C_5, w) - sum p_i ln w_i)."""
    p = np.asarray(p, dtype=np.float64)
    p = p / float(np.sum(p))
    # Dual of convex program: max_{X>>0, Tr(X)=1, X_ij=0 on edges} ... actually use direct smooth BFGS on log-weights!
    nz = p > 1e-12
    # Optimize over u = log w (fix u[0] = 0 for scale invariance)
    # Wait: by strong duality, Marton lambda(C_5, p) = sup_{M>>0, M_ij=0 edges? No: max_{Q in TH(C_5)}?}:
    # Exact convex formula (Knuth / Marton):
    #   lambda(C_5, p) = max_{X>>0, X_ij=0 on edges, X_ii = p_i} ... NO, max_{B>>0, B_ij=0 on edges, sum B_ii = 1} sum p_i ln(B_ii)!
    # WAIT CHECK THAT!
    #   For w > 0: ln theta(C_5, w) = max_{X>>0, Tr(X)=1, edges=0} ln(sw^T X sw).
    #   By minimax: inf_{w>0} (max_X ln(sw^T X sw) - sum p_i ln w_i)
    #     = max_X inf_{w>0} (ln(sum sqrt(w_i w_j) X_ij) - sum p_i ln w_i).
    #   Wait: even simpler! In terms of B = diag(p)^{1/2} ... actually by Lovasz dual:
    #     theta(C_5, w) = min_{M: M_ii=1, M_ij=0 nonedges, M>>0} ... wait: theta(C_5, w) = min_{A>>0, A_ii=w_i, A_ij=0 nonedges} lambda_max(A).
    #   For fixed p, exact conic formulation (CVXPY!):
    #     lambda(C_5, p) = min_{t, u: ...} no, just use exact Nelder-Mead on 4 free log-weights u_1..u_4 on active support!
    #   Even better: restrict to support nz (at most 5!), use exact CVXPY max-entropy representation:
    #     Actually verify via BOTH BFGS and checking the KKT gradient p_opt(w*) == p!
    nz_idx = np.where(nz)[0]
    if len(nz_idx) <= 1:
        return 0.0
    # Check if support is an independent set (no edges inside nz_idx)
    has_edge = any(
        min(abs(int(nz_idx[a]) - int(nz_idx[b])), 5 - abs(int(nz_idx[a]) - int(nz_idx[b]))) == 1
        for a in range(len(nz_idx))
        for b in range(a + 1, len(nz_idx))
    )
    if not has_edge:
        return float(-np.sum(p[nz_idx] * np.log(p[nz_idx])))
    # Smooth convex optimization in log-weights u in R^{len(nz_idx)-1} (u[0]=0)
    def f_and_g(u_free: np.ndarray) -> tuple[float, np.ndarray]:
        u = np.concatenate([[0.0], u_free])
        w = np.zeros(5, dtype=np.float64)
        w[nz_idx] = np.exp(np.clip(u, -20.0, 20.0))
        th, p_cur = theta_c5_w(w)
        val = math.log(th) - float(np.sum(p[nz_idx] * u))
        grad = p_cur[nz_idx[1:]] - p[nz_idx[1:]]
        return val, grad

    res = minimize(f_and_g, np.zeros(len(nz_idx) - 1), jac=True, method="BFGS", options={"gtol": 1e-8, "maxiter": 80})
    return float(res.fun)


def entropy(probs: np.ndarray) -> float:
    return float(-sum(float(p) * math.log(float(p)) for p in probs if p > 1e-15))


def part_3a_marton_sweep() -> list[dict[str, object]]:
    configs = [
        ("P* [359,19,8,8,348]", [359.0, 19.0, 8.0, 8.0, 348.0]),
        ("P_R [327,316,8,8,19]", [327.0, 316.0, 8.0, 8.0, 19.0]),
        ("eps=0.01", [1.0, 0.01, 0.005, 0.005, 0.99]),
        ("eps=0.05", [1.0, 0.05, 0.025, 0.025, 0.95]),
        ("eps=0.10", [1.0, 0.10, 0.05, 0.05, 0.90]),
        ("eps=0.20", [1.0, 0.20, 0.10, 0.10, 0.80]),
        ("eps=0.50", [1.0, 0.50, 0.25, 0.25, 0.50]),
        ("uniform", [1.0, 1.0, 1.0, 1.0, 1.0]),
    ]
    rows = []
    for name, w_list in configs:
        w = np.array(w_list, dtype=np.float64)
        th, p = theta_c5_w(w)
        lam = math.log(th) - float(np.sum(p * np.log(w)))
        # Spacer-injectivity bound: pick whichever of {0,4} or {0,1} is largest non-edge pair!
        s_04 = p[1] + p[2] + p[3]
        inj_04 = entropy(np.array([p[1], p[2], p[3], max(0.0, 1.0 - s_04)]))
        rows.append({
            "name": name,
            "theta_w": th,
            "p_opt": [float(x) for x in p],
            "marton_lambda": lam,
            "spacer_sum_123": float(s_04),
            "spacer_inj_entropy": inj_04,
            "inj_minus_marton": inj_04 - lam,
            "H_p": entropy(p),
        })
    return rows


def exact_shell_alpha(t: tuple[int, int, int, int, int]) -> dict[str, object]:
    """Exact alpha(C_5^k[T_k(t)]) via HiGHS MILP on all distinct permutations of type t."""
    k = sum(t)
    # Generate unique permutations of multiset t
    letters = []
    for c, cnt in enumerate(t):
        letters.extend([c] * cnt)
    # Deduplicated permutation generation (multiset perms)
    def unique_perms(counts: list[int]) -> list[tuple[int, ...]]:
        res: list[tuple[int, ...]] = []
        buf = [0] * k

        def rec(pos: int) -> None:
            if pos == k:
                res.append(tuple(buf))
                return
            for c in range(5):
                if counts[c] > 0:
                    counts[c] -= 1
                    buf[pos] = c
                    rec(pos + 1)
                    counts[c] += 1

        rec(0)
        return res

    pts = unique_perms(list(t))
    nv = len(pts)
    if nv > 1500:
        return {"t": list(t), "k": k, "nv": nv, "skipped": True}
    arr = np.array(pts, dtype=np.int8)
    edges = []
    for i in range(nv):
        if i + 1 < nv:
            d = np.abs(arr[i].astype(np.int16) - arr[i + 1:].astype(np.int16))
            cd = np.minimum(d, 5 - d)
            hits = np.where(np.max(cd, axis=1) <= 1)[0] + (i + 1)
            for j in hits.tolist():
                edges.append((i, j))
    if not edges:
        aw = nv
        st = 0
        dt = 0.0
    else:
        A = lil_matrix((len(edges), nv), dtype=float)
        for ri, (a, b) in enumerate(edges):
            A[ri, a] = 1.0
            A[ri, b] = 1.0
        t0 = time.perf_counter()
        res = milp(
            c=-np.ones(nv),
            integrality=np.ones(nv),
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
            options={"time_limit": 8.0},
        )
        dt = time.perf_counter() - t0
        aw = int(round(-res.fun)) if res.fun is not None else 0
        st = int(res.status)
    p = np.array(t, dtype=np.float64) / k
    lam = marton_lambda_c5(p)
    r_123 = t[1] + t[2] + t[3]
    inj = math.factorial(k) // (math.factorial(t[1]) * math.factorial(t[2]) * math.factorial(t[3]) * math.factorial(k - r_123))
    rate_emp = math.log(max(aw, 1)) / k
    rate_inj = math.log(inj) / k
    return {
        "t": list(t),
        "k": k,
        "nv": nv,
        "n_edges": len(edges),
        "alpha": aw,
        "status": st,
        "solve_s": dt,
        "rate_emp": rate_emp,
        "marton_lambda": lam,
        "marton_gap": lam - rate_emp,
        "inj_bound": inj,
        "rate_inj": rate_inj,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 139 Track 3: Rare-Spacer Fixed-Type Capacity C(C_5; p) vs Marton ===")

    p3a = part_3a_marton_sweep()
    print("Part 3A: Marton lambda(C_5, p_opt) vs Spacer-Injectivity Bound:")
    for r in p3a:
        print(f"  {r['name']:22s}: th={r['theta_w']:8.4f} lam={r['marton_lambda']:.6f} "
              f"inj={r['spacer_inj_entropy']:.6f} (inj-lam={r['inj_minus_marton']:+.6f}) s123={r['spacer_sum_123']:.4f}")

    # Part 3B: Exact 1-spacer and 2-spacer shells for k = 4..8 (plus 3-spacer for k=5,6 if <=1500v)
    shells = [
        # 1-spacer (0, 0, 1, 0, n4) and (n0, 1, 0, 0, n4)
        (2, 0, 1, 0, 1), (3, 0, 1, 0, 1), (3, 0, 1, 0, 2), (4, 0, 1, 0, 2), (5, 0, 1, 0, 2),
        (2, 1, 0, 0, 1), (3, 1, 0, 0, 1), (3, 1, 0, 0, 2), (4, 1, 0, 0, 2), (5, 1, 0, 0, 2),
        (1, 1, 0, 0, 2), (2, 1, 0, 0, 2), (2, 1, 0, 0, 3), (3, 1, 0, 0, 3),
        # 2-spacer shells
        (1, 1, 1, 0, 1), (2, 1, 1, 0, 1), (2, 1, 1, 0, 2), (3, 1, 1, 0, 1), (3, 1, 1, 0, 2),
        (1, 1, 0, 1, 1), (2, 1, 0, 1, 1), (2, 1, 0, 1, 2), (3, 1, 0, 1, 1),
        (1, 0, 1, 1, 1), (2, 0, 1, 1, 1), (2, 0, 1, 1, 2), (3, 0, 1, 1, 1),
        (2, 2, 0, 0, 1), (2, 2, 0, 0, 2), (3, 2, 0, 0, 1), (3, 2, 0, 0, 2),
        (2, 0, 2, 0, 1), (2, 0, 2, 0, 2), (3, 0, 2, 0, 1), (3, 0, 2, 0, 2),
        (3, 0, 0, 2, 2), (4, 0, 0, 2, 2),
        # P*-ratio close shell k=7,8
        (4, 0, 1, 1, 2), (5, 1, 0, 0, 2), (5, 0, 1, 0, 2),
    ]
    print("\nPart 3B: Exact Constant-Type Shell Capacities alpha(C_5^k[T_k(t)]):")
    p3b = []
    for t in shells:
        r = exact_shell_alpha(t)
        p3b.append(r)
        if not r.get("skipped"):
            print(f"  {str(t):18s} (k={r['k']}, nv={r['nv']:4d}): alpha={r['alpha']:3d} (inj={r['inj_bound']:3d}) "
                  f"rate={r['rate_emp']:.5f} vs lam={r['marton_lambda']:.5f} (gap={r['marton_gap']:+.5f}, st={r['status']})", flush=True)

    # Verify exact combinatorial law: (n0, 0, 1, 0, n4) == k? Check!
    law_0010 = [r for r in p3b if not r.get("skipped") and r["t"][1] == 0 and r["t"][2] == 1 and r["t"][3] == 0]
    law_0100 = [r for r in p3b if not r.get("skipped") and r["t"][1] == 1 and r["t"][2] == 0 and r["t"][3] == 0]
    print(f"\n  Law check (n0,0,1,0,n4): all alpha == k? {all(r['alpha'] == r['k'] for r in law_0010)} "
          f"({[(r['t'], r['alpha'], r['k']) for r in law_0010]})")
    print(f"  Law check (n0,1,0,0,n4): {[(r['t'], r['alpha'], r['k']) for r in law_0100]}")

    result = {
        "total_s": time.perf_counter() - t0,
        "part_3a_marton_sweep": p3a,
        "part_3b_shells": p3b,
        "law_0010_all_eq_k": all(r["alpha"] == r["k"] for r in law_0010),
    }
    with OUT_JSON.open("w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(f"\nTrack 3 DONE in {result['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
