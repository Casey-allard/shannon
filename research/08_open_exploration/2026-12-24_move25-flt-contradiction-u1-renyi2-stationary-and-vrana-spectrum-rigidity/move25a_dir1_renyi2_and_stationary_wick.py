#!/usr/bin/env python3
"""Move 25A (FLT Direction 1 — Assume Theta(C_7) = vartheta(C_7)):
  Sub-exp 1: Exact Frank-Wolfe maximization of Rényi-2 collision ||p||_2^2 = sum_x p(x)^2
             (testing the PHASE 8 unproved collision floor ||p||_2^2 <= 7^{-2n/3})
             on full unsymmetrized P_n (C_7^1..3, C_5^2..4 G1) AND orbit-reduced
             G_n^neg (C_7^2..4, C_5^2..4), S_n (C_7^2..4), and B_n (C_7^2..8, C_5^2..8).
  Sub-exp 2: Exact stationary shift-invariant cylinder polytope P_k^stat
             (k=2, 3 full unsymmetrized; k=4 C_4-shift + inversion invariant)
             on C_7 and C_5 (G1): maximize ||mu_k||_2^2, minimize H(mu_k)/k - ln vt,
             and minimize exact conditional entropy rate h_k = H(mu_k) - H(mu_{k-1}).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix


def cycle_consts(q: int) -> dict:
    m = q // 2
    beta0 = 1.0 / (2.0 * math.cos(math.pi / q))
    vbar = 1.0 + 2.0 * beta0
    vt = q / vbar
    return {"q": q, "m": m, "beta0": beta0, "vbar": vbar, "vt": vt, "ln_vt": math.log(vt)}


def build_b0_eqs(q: int, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    m = q // 2
    N = q ** n
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    rows = [np.ones(N, dtype=np.float64)]
    seen = set()
    for xi in np.where(is_b0)[0]:
        if int(xi) in seen:
            continue
        xv = pts[xi]
        neg_xi = int(((-xv) % q) @ pows)
        seen.add(int(xi))
        seen.add(neg_xi)
        ang = (2.0 * math.pi / q) * ((pts @ xv) % q)
        rows.append(np.cos(ang))
        if neg_xi != int(xi):
            rows.append(np.sin(ang))
    A_eq = np.vstack(rows)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0
    return A_eq, b_eq, is_b0


def build_orbits_explicit(q: int, n: int, group: str) -> tuple[list[np.ndarray], np.ndarray, np.ndarray]:
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    N = q ** n
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    parent = list(range(N))

    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    if group == "G_neg":
        gen = np.empty_like(pts); gen[:, 0] = (-pts[:, n - 1]) % q; gen[:, 1:] = pts[:, :n - 1]
        gi = gen @ pows
        for i in range(N):
            union(i, int(gi[i]))
    elif group == "S_n":
        for k in range(n - 1):
            sw = pts.copy(); sw[:, k], sw[:, k + 1] = pts[:, k + 1], pts[:, k]
            si = sw @ pows
            for i in range(N):
                union(i, int(si[i]))
    elif group == "C_n_inv":
        # Cyclic shift (x_0,...,x_{n-1}) -> (x_1,...,x_{n-1},x_0) + central inversion x -> -x
        gen = np.empty_like(pts); gen[:, :-1] = pts[:, 1:]; gen[:, -1] = pts[:, 0]
        gi = gen @ pows
        ni = ((-pts) % q) @ pows
        for i in range(N):
            union(i, int(gi[i]))
            union(i, int(ni[i]))
    else:
        raise ValueError(group)

    grps: dict[int, list[int]] = {}
    for i in range(N):
        grps.setdefault(find(i), []).append(i)
    orbits = [np.array(grps[r], dtype=np.int64) for r in sorted(grps)]
    sizes = np.array([len(o) for o in orbits], dtype=np.float64)
    orb_of = np.empty(N, dtype=np.int64)
    for oi, o in enumerate(orbits):
        orb_of[o] = oi
    return orbits, sizes, orb_of


def build_orb_case_explicit(q: int, n: int, group: str) -> dict:
    m = q // 2
    N = q ** n
    orbits, sizes, orb_of = build_orbits_explicit(q, n, group)
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    rows = [np.ones(len(orbits), dtype=np.float64)]
    seen = set()
    for xi in np.where(is_b0)[0]:
        ox = int(orb_of[xi])
        neg_xi = int(((-pts[xi]) % q) @ pows)
        on = int(orb_of[neg_xi])
        if ox in seen or on in seen:
            continue
        seen.add(ox); seen.add(on)
        ang = (2.0 * math.pi / q) * ((pts @ pts[xi]) % q)
        ca, sa = np.cos(ang), np.sin(ang)
        rc = np.array([float(np.mean(ca[o])) for o in orbits], dtype=np.float64)
        rs = np.array([float(np.mean(sa[o])) for o in orbits], dtype=np.float64)
        if float(np.max(np.abs(rc))) > 1e-12:
            rows.append(rc)
        if float(np.max(np.abs(rs))) > 1e-12:
            rows.append(rs)
    A_eq = np.vstack(rows)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0
    return {
        "kind": "explicit", "q": q, "n": n, "group": group, "N": N,
        "orbits": orbits, "sizes": sizes, "A_eq": A_eq, "b_eq": b_eq, "is_b0": is_b0,
    }


def orb_sum_cos_row(q: int, rep: tuple[int, ...], orb_cnts: list[tuple[int, ...]]) -> list[float]:
    n, m = len(rep), q // 2
    wv_all = [[2.0 * math.cos(2.0 * math.pi * rep[j] * v / q) for v in range(1, m + 1)] for j in range(n)]
    row = []
    for cnt in orb_cnts:
        dp = {cnt: 1.0}
        for j in range(n):
            wv = wv_all[j]
            ndp: dict[tuple[int, ...], float] = {}
            rem = n - j
            for st, val in dp.items():
                if rem - sum(st) > 0:
                    ndp[st] = ndp.get(st, 0.0) + val
                for idx in range(m):
                    si = st[idx]
                    if si > 0:
                        nst = st[:idx] + (si - 1,) + st[idx + 1:]
                        ndp[nst] = ndp.get(nst, 0.0) + val * wv[idx]
            dp = ndp
        row.append(dp.get((0,) * m, 0.0))
    return row


def build_bn_case(q: int, n: int) -> dict:
    m = q // 2
    orbs = list(combinations_with_replacement(range(m + 1), n))
    no = len(orbs)
    orb_cnts = [tuple(o.count(v) for v in range(1, m + 1)) for o in orbs]
    nnz = np.array([sum(1 for x in o if x != 0) for o in orbs], dtype=np.int64)
    sizes = np.array(
        [(math.factorial(n) // math.prod(math.factorial(o.count(v)) for v in range(m + 1))) * (2 ** int(nnz[i])) for i, o in enumerate(orbs)],
        dtype=np.float64,
    )
    F_orb = np.array([orb_sum_cos_row(q, r, orb_cnts) for r in orbs], dtype=np.float64)
    P_mat = F_orb / sizes[None, :]
    is_b0 = np.array([max(o) < m and o != (0,) * n for o in orbs], dtype=bool)
    rows = [np.ones(no, dtype=np.float64)]
    for fi in np.where(is_b0)[0]:
        r = P_mat[fi]
        rows.append(r / max(float(np.max(np.abs(r))), 1.0))
    A_eq = np.vstack(rows)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0
    return {
        "kind": "bn", "q": q, "n": n, "group": "B_n", "N": q ** n,
        "orbs": [list(o) for o in orbs], "sizes": sizes, "P_mat": P_mat,
        "A_eq": A_eq, "b_eq": b_eq, "is_b0": is_b0,
    }


def _fw_l2_worker(args: tuple) -> tuple[float, np.ndarray]:
    """Exact vertex-hopping Frank-Wolfe maximizing sum_i y_i^2 / s_i over {A_eq y = b_eq, y >= 0}."""
    seed, A_eq_in, b_eq, sizes, y_init, max_iters = args
    no = len(sizes)
    A_eq = csc_matrix(A_eq_in) if (no >= 300 and A_eq_in.shape[0] >= 100) else A_eq_in
    rng = np.random.default_rng(seed)
    if y_init is None:
        g0 = rng.standard_normal(no)
        res = linprog(g0, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        y = np.maximum(res.x, 0.0) if res.success else sizes / float(np.sum(sizes))
        y /= float(np.sum(y))
    else:
        y = y_init.copy()

    def obj(x: np.ndarray) -> float:
        return float(np.sum((x * x) / sizes))

    best_val = obj(y)
    best_y = y.copy()
    for _ in range(max_iters):
        grad = 2.0 * y / sizes
        res = linprog(-grad, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not res.success:
            break
        v = np.maximum(res.x, 0.0)
        v /= float(np.sum(v))
        if float(np.dot(grad, v - y)) <= 1e-12:
            break
        vv = obj(v)
        if vv <= best_val + 1e-14:
            break
        y, best_val = v, vv
        best_y = y.copy()
    return best_val, best_y


def solve_l2_case(label: str, q: int, n: int, group: str, A_eq: np.ndarray, b_eq: np.ndarray,
                  sizes: np.ndarray, warm: list[np.ndarray], n_starts: int,
                  check_b0_fn, pool: ProcessPoolExecutor) -> dict:
    t0 = time.perf_counter()
    c = cycle_consts(q)
    tasks = [(25000 + 1000 * q + 100 * n + s, A_eq, b_eq, sizes, None, 60) for s in range(n_starts)]
    for wi, w in enumerate(warm):
        tasks.append((99000 + wi, A_eq, b_eq, sizes, w, 60))
    res = list(pool.map(_fw_l2_worker, tasks))
    res.sort(key=lambda t: -t[0])
    val, y = res[0]
    merr = check_b0_fn(y)
    h2_n = -math.log(max(val, 1e-300)) / float(n)
    thr = float(q) ** (-2.0 * n / 3.0)
    supp = int(np.sum(sizes[y > 1e-9]))
    dt = round(time.perf_counter() - t0, 2)
    print(f"  [{label:16s}] max||p||^2={val:.8f} (vs {q}^(-2n/3)={val/thr:.5f}) H2/n={h2_n:.6f} (gap={h2_n-c['ln_vt']:+.6f}) supp={supp:7d} merr={merr:.1e} [{dt}s]", flush=True)
    return {
        "label": label, "q": q, "n": n, "group": group, "n_vars": len(sizes), "n_eq": int(A_eq.shape[0]),
        "max_norm2_sq": float(val),
        "threshold_q_neg2n3": thr,
        "ratio_vs_q_neg2n3": float(val / thr),
        "beats_q_neg2n3_floor": bool(val > thr + 1e-9),
        "H2_per_dim": h2_n,
        "H2_gap_vs_lnvt": h2_n - c["ln_vt"],
        "supp_size": supp,
        "marg_err": float(merr),
        "sum_err": abs(float(np.sum(y)) - 1.0),
        "elapsed_s": dt,
        "y": [float(x) for x in y],
    }


# ---------------- Sub-exp 2: Stationary Cylinder Polytope P_k^stat ----------------
def build_stat_eqs(q: int, k: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    A_b0, b_b0, is_b0 = build_b0_eqs(q, k)
    N = q ** k
    M = q ** (k - 1)
    # Stationarity: sum_{x_0} p(x_0, u) - sum_{x_{k-1}} p(u, x_{k-1}) = 0 for all u in Z_q^{k-1}
    # Drop last row (redundant given sum=1)
    S_rows = np.zeros((M - 1, N), dtype=np.float64)
    for u in range(M - 1):
        # (u, x_{k-1}): indices u*q .. u*q+q-1
        for xk in range(q):
            S_rows[u, u * q + xk] += 1.0
        # (x_0, u): indices x0*M + u
        for x0 in range(q):
            S_rows[u, x0 * M + u] -= 1.0
    A_eq = np.vstack([A_b0, S_rows])
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0
    return A_eq, b_eq, is_b0


def _fw_conc_worker(args: tuple) -> tuple[float, np.ndarray]:
    """Frank-Wolfe minimizing concave H(p) or conditional entropy h_k(p) = H(p) - H(marg_left)."""
    mode, seed, A_eq_in, b_eq, q, k, orbits, sizes, y_init, max_iters = args
    no = len(sizes)
    N = q ** k
    M = q ** (k - 1)
    A_eq = csc_matrix(A_eq_in) if (no >= 250 and A_eq_in.shape[0] >= 80) else A_eq_in
    rng = np.random.default_rng(seed)
    if y_init is None:
        g0 = rng.standard_normal(no)
        res = linprog(g0, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        y = np.maximum(res.x, 0.0) if res.success else sizes / float(np.sum(sizes))
        y /= float(np.sum(y))
    else:
        y = y_init.copy()

    def expand(yv: np.ndarray) -> np.ndarray:
        if orbits is None:
            return yv
        p = np.zeros(N, dtype=np.float64)
        for oi, o in enumerate(orbits):
            p[o] = yv[oi] / sizes[oi]
        return p

    def H_full(p: np.ndarray) -> float:
        mk = p > 1e-15
        return float(-np.sum(p[mk] * np.log(p[mk])))

    def obj_and_grad(yv: np.ndarray) -> tuple[float, np.ndarray]:
        if mode == "min_H":
            mk = yv > 1e-15
            val = float(-np.sum(yv[mk] * np.log(yv[mk] / sizes[mk])))
            g = -(np.log(np.maximum(yv / sizes, 1e-13)) + 1.0)
            return val, g
        else:
            p = expand(yv)
            p2 = p.reshape(M, q)
            ml = np.sum(p2, axis=1)
            val = H_full(p) - H_full(ml)
            gp = -(np.log(np.maximum(p, 1e-13)) - np.repeat(np.log(np.maximum(ml, 1e-13)), q))
            if orbits is None:
                return val, gp
            gy = np.array([float(np.mean(gp[o])) for o in orbits], dtype=np.float64)
            return val, gy

    best_val, g = obj_and_grad(y)
    best_y = y.copy()
    for _ in range(max_iters):
        res = linprog(g, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not res.success:
            break
        v = np.maximum(res.x, 0.0)
        v /= float(np.sum(v))
        dv = v - y
        if float(np.dot(g, dv)) >= -1e-10:
            break
        a_best = 0.0
        v_best = best_val
        for alpha in (1.0, 0.8, 0.5, 0.25, 0.1, 0.05, 0.02, 0.005):
            cand = y + alpha * dv
            vc, _ = obj_and_grad(cand)
            if vc < v_best:
                v_best = vc
                a_best = alpha
        if a_best == 0.0:
            break
        y = y + a_best * dv
        best_val, g = obj_and_grad(y)
        best_y = y.copy()
    return best_val, best_y


def solve_stat_case(label: str, q: int, k: int, A_eq: np.ndarray, b_eq: np.ndarray, is_b0: np.ndarray,
                    orbits: list[np.ndarray] | None, sizes: np.ndarray, warm: list[np.ndarray],
                    n_starts: int, pool: ProcessPoolExecutor) -> dict:
    t0 = time.perf_counter()
    c = cycle_consts(q)
    N = q ** k
    M = q ** (k - 1)

    def expand(yv: np.ndarray) -> np.ndarray:
        if orbits is None:
            return yv
        p = np.zeros(N, dtype=np.float64)
        for oi, o in enumerate(orbits):
            p[o] = yv[oi] / sizes[oi]
        return p

    def stats_of(yv: np.ndarray) -> dict:
        p = expand(yv)
        ph = np.fft.fftn(p.reshape((q,) * k)).ravel()
        merr = float(np.max(np.abs(ph[is_b0])))
        p2 = p.reshape(M, q)
        ml = np.sum(p2, axis=1)
        mr = np.sum(p.reshape(q, M), axis=0)
        stat_err = float(np.max(np.abs(ml - mr)))
        l2 = float(np.sum(p * p))
        h2_n = -math.log(max(l2, 1e-300)) / k
        Hk = float(-np.sum(p[p > 1e-15] * np.log(p[p > 1e-15])))
        Hkm1 = float(-np.sum(ml[ml > 1e-15] * np.log(ml[ml > 1e-15])))
        hk = Hk - Hkm1
        return {
            "norm2_sq": l2, "H2_per_dim": h2_n, "ratio_vs_q_neg2k3": l2 / (q ** (-2.0 * k / 3.0)),
            "H_gap_per_dim": Hk / k - c["ln_vt"],
            "h_cond": hk, "h_cond_minus_lnvt": hk - c["ln_vt"],
            "supp_size": int(np.sum(p > 1e-9)),
            "marg_err": merr, "stat_err": stat_err, "sum_err": abs(float(np.sum(p)) - 1.0),
            "y": [float(x) for x in yv],
        }

    # 1. max ||p||_2^2
    tasks_l2 = [(35000 + 1000 * q + 100 * k + s, A_eq, b_eq, sizes, None, 60) for s in range(n_starts)]
    for wi, w in enumerate(warm):
        tasks_l2.append((91000 + wi, A_eq, b_eq, sizes, w, 60))
    rl2 = list(pool.map(_fw_l2_worker, tasks_l2)); rl2.sort(key=lambda t: -t[0])
    s_l2 = stats_of(rl2[0][1])

    # 2. min H(mu_k)/k
    tasks_H = [("min_H", 55000 + 1000 * q + 100 * k + s, A_eq, b_eq, q, k, orbits, sizes, None, 60) for s in range(n_starts)]
    for wi, w in enumerate(warm + [rl2[0][1]]):
        tasks_H.append(("min_H", 92000 + wi, A_eq, b_eq, q, k, orbits, sizes, w, 60))
    rH = list(pool.map(_fw_conc_worker, tasks_H)); rH.sort(key=lambda t: t[0])
    s_H = stats_of(rH[0][1])

    # 3. min conditional entropy rate h_k = H(mu_k) - H(mu_{k-1})
    tasks_h = [("min_h", 75000 + 1000 * q + 100 * k + s, A_eq, b_eq, q, k, orbits, sizes, None, 60) for s in range(n_starts)]
    for wi, w in enumerate(warm + [rl2[0][1], rH[0][1]]):
        tasks_h.append(("min_h", 93000 + wi, A_eq, b_eq, q, k, orbits, sizes, w, 60))
    rh = list(pool.map(_fw_conc_worker, tasks_h)); rh.sort(key=lambda t: t[0])
    s_h = stats_of(rh[0][1])

    dt = round(time.perf_counter() - t0, 2)
    print(f"  [{label:18s}] max||p||^2={s_l2['norm2_sq']:.6f} ({s_l2['ratio_vs_q_neg2k3']:.4f}x) | min H/k-lnvt={s_H['H_gap_per_dim']:.6f} (supp={s_H['supp_size']:4d}) | min h_k={s_h['h_cond']:.6f} (vs lnvt={s_h['h_cond_minus_lnvt']:+.6f}, supp={s_h['supp_size']:4d}) stat={max(s_l2['stat_err'],s_H['stat_err'],s_h['stat_err']):.1e} [{dt}s]", flush=True)
    return {
        "label": label, "q": q, "k": k, "sym": ("C_n_inv" if orbits is not None else "full"),
        "n_vars": len(sizes), "n_eq": int(A_eq.shape[0]), "elapsed_s": dt,
        "best_max_L2": s_l2, "best_min_H": s_H, "best_min_hcond": s_h,
    }


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move25a_dir1_renyi2_and_stationary_wick_out.json")
    t0 = time.perf_counter()

    c7 = cycle_consts(7); c5 = cycle_consts(5)
    p1_7 = np.array([(1.0 + 2.0 * c7["beta0"] * math.cos(6.0 * math.pi * x / 7.0)) / 7.0 for x in range(7)])
    p1_5 = np.array([(1.0 + 2.0 * c5["beta0"] * math.cos(4.0 * math.pi * x / 5.0)) / 5.0 for x in range(5)])
    # Exact closed-form p_2* (C_7^2)
    s2 = c7["vt"] / 49.0; b = c7["beta0"]
    p2s = np.zeros((7, 7))
    for val, pts in [
        (s2 * (2 * b - 1), [(0, 0), (3, 3), (3, 4), (4, 3), (4, 4)]),
        (s2 * b, [(1, 5), (2, 1), (5, 6), (6, 2)]),
        (s2 * (1 - b + b * b), [(0, 3), (0, 4), (3, 0), (4, 0)]),
        (s2 * 1.0, [(1, 1), (1, 6), (6, 1), (6, 6)]),
        (s2 * (1 + b - b * b), [(2, 3), (3, 5), (4, 2), (5, 4)]),
    ]:
        for x, y in pts:
            p2s[x, y] = val
    p2s_flat = p2s.ravel()
    # Exact H_3 (49-vertex subgroup of C_7^3: x_0 + 2*x_1 + 4*x_2 == 0 mod 7? Check exact G_3^neg invariant!)
    # H_3 = {(x, y, z) : (1, 2, 4)? Check cyclic shift invariance: {(x, y, z): x + 2y + 4z == 0}}
    # Check: 2*(x+2y+4z) = 2x+4y+z == 0 -> cyclic shift OK! Check edges: if (x,y,z) in {-1,0,1}^3, |x+2y+4z| <= 7, only 0 or +-7 -> (1,1,1) and (-1,-1,-1)! Wait, shift by negacyclic!
    h3 = np.zeros(343)
    for x, y, z in product(range(7), repeat=3):
        if (x + 2 * y + 4 * z) % 7 == 0:
            h3[x * 49 + y * 7 + z] = 1.0 / 49.0
    # Verify if h3 is in P_3; if not, test negacyclic [1, 2, 3] or [1, 3, 2]
    A3_7, b3_7, b03_7 = build_b0_eqs(7, 3)
    if float(np.max(np.abs(np.fft.fftn(h3.reshape(7, 7, 7)).ravel()[b03_7]))) > 1e-10:
        for coeffs in product(range(1, 7), repeat=3):
            cand = np.zeros(343)
            for x, y, z in product(range(7), repeat=3):
                if (coeffs[0] * x + coeffs[1] * y + coeffs[2] * z) % 7 == 0:
                    cand[x * 49 + y * 7 + z] = 1.0 / 49.0
            if float(np.max(np.abs(np.fft.fftn(cand.reshape(7, 7, 7)).ravel()[b03_7]))) < 1e-12:
                h3 = cand
                print(f"Found exact H_3 hyperplane coeffs: {coeffs}", flush=True)
                break
    p5_I5 = np.zeros(25)
    for t in range(5):
        p5_I5[t * 5 + (2 * t) % 5] = 0.2

    l2_res = []
    stat_res = []
    with ProcessPoolExecutor(max_workers=14) as pool:
        print("=== Sub-exp 1A: Unsymmetrized Exact HiGHS_FW max ||p||_2^2 ===", flush=True)
        for q, n, ns, wlist in [
            (7, 1, 20, [p1_7]),
            (7, 2, 120, [np.kron(p1_7, p1_7), p2s_flat]),
            (7, 3, 100, [np.kron(np.kron(p1_7, p1_7), p1_7), np.kron(p2s_flat, p1_7), h3]),
            (5, 2, 20, [p5_I5]),
            (5, 3, 40, []),
            (5, 4, 16, [np.kron(p5_I5, p5_I5)]),
        ]:
            Ae, be, ib = build_b0_eqs(q, n)
            fn = lambda yv, q=q, n=n, ib=ib: float(np.max(np.abs(np.fft.fftn(yv.reshape((q,) * n)).ravel()[ib])))
            l2_res.append(solve_l2_case(f"full_C{q}^{n}", q, n, "full", Ae, be, np.ones(q ** n), wlist, ns, fn, pool))

        print("\n=== Sub-exp 1B: Orbit-Reduced Exact HiGHS_FW max ||p||_2^2 ===", flush=True)
        for grp, q, ns_list in [
            ("G_neg", 7, [(2, 60), (3, 80), (4, 80)]),
            ("G_neg", 5, [(2, 40), (3, 40), (4, 40)]),
            ("S_n", 7, [(2, 60), (3, 60), (4, 60)]),
        ]:
            p1 = p1_7 if q == 7 else p1_5
            for n, ns in ns_list:
                cs = build_orb_case_explicit(q, n, grp)
                pn = p1
                for _ in range(n - 1):
                    pn = np.kron(pn, p1)
                yw = np.array([float(np.sum(pn[o])) for o in cs["orbits"]], dtype=np.float64)
                warms = [yw]
                if q == 7 and n == 2 and grp == "G_neg":
                    warms.append(np.array([float(np.sum(p2s_flat[o])) for o in cs["orbits"]], dtype=np.float64))
                def b0_fn(yv, cs=cs):
                    p = np.zeros(cs["N"]);
                    for oi, o in enumerate(cs["orbits"]): p[o] = yv[oi] / cs["sizes"][oi]
                    return float(np.max(np.abs(np.fft.fftn(p.reshape((cs["q"],) * cs["n"])).ravel()[cs["is_b0"]])))
                r = solve_l2_case(f"{grp}_C{q}^{n}", q, n, grp, cs["A_eq"], cs["b_eq"], cs["sizes"], warms, ns, b0_fn, pool)
                l2_res.append(r)

        for q, nmax, ns in [(7, 8, 60), (5, 8, 40)]:
            p1 = p1_7 if q == 7 else p1_5
            for n in range(2, nmax + 1):
                cs = build_bn_case(q, n)
                yw = np.array([float(cs["sizes"][i]) * math.prod(float(p1[v]) for v in o) for i, o in enumerate(cs["orbs"])], dtype=np.float64)
                b0_fn = lambda yv, cs=cs: float(np.max(np.abs((cs["P_mat"] @ yv)[cs["is_b0"]])))
                r = solve_l2_case(f"Bn_C{q}^{n}", q, n, "B_n", cs["A_eq"], cs["b_eq"], cs["sizes"], [yw], ns, b0_fn, pool)
                r["orbs"] = cs["orbs"]; r["sizes"] = [int(x) for x in cs["sizes"]]
                l2_res.append(r)

        print("\n=== Sub-exp 2: Stationary Cylinder Polytope P_k^stat ===", flush=True)
        for q, k, ns, wlist in [
            (7, 2, 80, [np.kron(p1_7, p1_7), p2s_flat]),
            (7, 3, 60, [np.kron(np.kron(p1_7, p1_7), p1_7), h3]),
            (5, 2, 40, [p5_I5]),
            (5, 3, 40, []),
        ]:
            Ae, be, ib = build_stat_eqs(q, k)
            # Only keep warm starts that are actually shift-stationary!
            M = q ** (k - 1)
            w_ok = [w for w in wlist if float(np.max(np.abs(np.sum(w.reshape(M, q), axis=1) - np.sum(w.reshape(q, M), axis=0)))) < 1e-10]
            stat_res.append(solve_stat_case(f"stat_full_C{q}^{k}", q, k, Ae, be, ib, None, np.ones(q ** k), w_ok, ns, pool))

        # k=4 C_4-shift + inversion invariant (automatically stationary!)
        for q, ns in [(7, 40), (5, 30)]:
            p1 = p1_7 if q == 7 else p1_5
            cs = build_orb_case_explicit(q, 4, "C_n_inv")
            pn = np.kron(np.kron(p1, p1), np.kron(p1, p1))
            yw = np.array([float(np.sum(pn[o])) for o in cs["orbits"]], dtype=np.float64)
            stat_res.append(solve_stat_case(f"stat_C4inv_C{q}^4", q, 4, cs["A_eq"], cs["b_eq"], cs["is_b0"], cs["orbits"], cs["sizes"], [yw], ns, pool))

    out = {
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "subexp1_renyi2_collision": l2_res,
        "subexp2_stationary_polytope": stat_res,
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
