#!/usr/bin/env python3
"""Move 27A Scaling: Exact B_n x S_3 Trans-RLT3 (C_7^1..4, C_5^1..3) and
Exact B_n x S_4 Trans-RLT4 (C_7^1..2, C_5^2) with exact O(n log n) canonicalization.

Tests whether RLT-3's 0.82607x (n=1) -> 0.82629x (n=2) improvement over vartheta(C_7)^{-n}
is a CONSTANT-FACTOR tightening or an EXPONENTIAL decay as n grows!
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix


def cycle_vt(q: int) -> float:
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    return q / (1.0 + 2.0 * u1)


def canon_bn_x(v: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple(sorted(min(x, (q - x) % q) for x in v))


def canon_bn_pair(a: tuple[int, ...], b: tuple[int, ...], q: int) -> tuple[tuple[int, int], ...]:
    return tuple(sorted(min((x, y), ((q - x) % q, (q - y) % q)) for x, y in zip(a, b)))


def canon_bn_triple(a: tuple[int, ...], b: tuple[int, ...], c: tuple[int, ...], q: int) -> tuple[tuple[int, int, int], ...]:
    return tuple(sorted(min((x, y, z), ((q - x) % q, (q - y) % q, (q - z) % q)) for x, y, z in zip(a, b, c)))


def canon_bn_s3(u: tuple[int, ...], v: tuple[int, ...], q: int) -> tuple[tuple[int, int], ...]:
    n = len(u)
    zero = (0,) * n
    mu = tuple((q - x) % q for x in u)
    mv = tuple((q - x) % q for x in v)
    vmu = tuple((y - x) % q for x, y in zip(u, v))
    umv = tuple((x - y) % q for x, y in zip(u, v))
    cands = [
        canon_bn_pair(u, v, q),
        canon_bn_pair(v, u, q),
        canon_bn_pair(mu, vmu, q),
        canon_bn_pair(vmu, mu, q),
        canon_bn_pair(mv, umv, q),
        canon_bn_pair(umv, mv, q),
    ]
    return min(cands)


def canon_bn_s4(u: tuple[int, ...], v: tuple[int, ...], w: tuple[int, ...], q: int) -> tuple[tuple[int, int, int], ...]:
    n = len(u)
    pts4 = ((0,) * n, u, v, w)
    best = None
    for p in permutations(range(4)):
        o = pts4[p[0]]
        a = tuple((pts4[p[1]][j] - o[j]) % q for j in range(n))
        b = tuple((pts4[p[2]][j] - o[j]) % q for j in range(n))
        c = tuple((pts4[p[3]][j] - o[j]) % q for j in range(n))
        k = canon_bn_triple(a, b, c, q)
        if best is None or k < best:
            best = k
    assert best is not None
    return best


def solve_bn_s3_rlt3(q: int, n: int) -> dict:
    t0 = time.perf_counter()
    m = q // 2
    N = q ** n
    pts = list(product(range(q), repeat=n))
    x_orbs = sorted(set(combinations_with_replacement(range(m + 1), n)))
    x_id = {o: i for i, o in enumerate(x_orbs)}
    nx = len(x_orbs)
    x_sizes = np.zeros(nx, dtype=np.float64)
    for e in pts:
        x_sizes[x_id[canon_bn_x(e, q)]] += 1.0

    # Build t-orbits lazily from each u in x_orbs
    t_id: dict[tuple[tuple[int, int], ...], int] = {}
    t_map_per_u: list[list[int]] = []
    for u in x_orbs:
        mp = []
        for v in pts:
            k = canon_bn_s3(u, v, q)
            oid = t_id.get(k)
            if oid is None:
                oid = len(t_id)
                t_id[k] = oid
            mp.append(oid)
        t_map_per_u.append(mp)
    nt = len(t_id)
    n_vars = nx + nt

    pts_arr = np.array(pts, dtype=np.int64)
    idx_map = {e: i for i, e in enumerate(pts)}
    is_b0 = np.all(np.minimum(pts_arr, q - pts_arr) < m, axis=1)
    is_b0[0] = False

    # Unique {w, -w} in B_0 \ {0}
    seen_w = set()
    b0_cos: list[np.ndarray] = []
    b0_sin: list[np.ndarray] = []
    for wi in np.where(is_b0)[0]:
        if int(wi) in seen_w:
            continue
        nw = idx_map[tuple((q - int(x)) % q for x in pts_arr[wi])]
        seen_w.add(int(wi))
        seen_w.add(nw)
        ang = (2.0 * math.pi / q) * ((pts_arr @ pts_arr[wi]) % q)
        b0_cos.append(np.cos(ang))
        if nw != int(wi):
            b0_sin.append(np.sin(ang))

    # B_0 orbits for x (only 1 cos row per B_n-orbit in B_0 \ {0}!)
    b0_x_reps = [o for o in x_orbs if max(o) < m and o != (0,) * n]

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    rhs: list[float] = []
    rc = 0

    def add_eq(ent: dict[int, float], b: float) -> None:
        nonlocal rc
        kept = [(c, v) for c, v in ent.items() if abs(v) > 1e-13]
        if not kept:
            return
        for c, v in kept:
            rows.append(rc)
            cols.append(c)
            vals.append(v)
        rhs.append(b)
        rc += 1

    # sum_d x[d] = 1/N
    add_eq({i: float(x_sizes[i]) for i in range(nx)}, 1.0 / N)
    # hat(x)(w) = 0 for each B_n-orbit w in B_0 \ {0}
    for w in b0_x_reps:
        wa = np.array(w, dtype=np.int64)
        ca = np.cos((2.0 * math.pi / q) * ((pts_arr @ wa) % q))
        ent: dict[int, float] = {}
        for i, e in enumerate(pts):
            xo = x_id[canon_bn_x(e, q)]
            ent[xo] = ent.get(xo, 0.0) + float(ca[i])
        add_eq(ent, 0.0)

    # For each u-orbit rep, add sum_v t[u, v] = x[u] and hat_v(t[u, .])(w) = 0
    for xo in range(nx):
        mp = t_map_per_u[xo]
        ent_s: dict[int, float] = {xo: -1.0}
        for iv in range(N):
            to = nx + mp[iv]
            ent_s[to] = ent_s.get(to, 0.0) + 1.0
        add_eq(ent_s, 0.0)
        mp_arr = np.array(mp, dtype=np.int64)
        for ca in b0_cos:
            bc = np.bincount(mp_arr, weights=ca, minlength=nt)
            nz = np.where(np.abs(bc) > 1e-13)[0]
            if nz.size > 0:
                add_eq({nx + int(k): float(bc[k]) for k in nz}, 0.0)
        for sa in b0_sin:
            bc = np.bincount(mp_arr, weights=sa, minlength=nt)
            nz = np.where(np.abs(bc) > 1e-13)[0]
            if nz.size > 0:
                add_eq({nx + int(k): float(bc[k]) for k in nz}, 0.0)

    tb = time.perf_counter()
    A_eq = csc_matrix((vals, (rows, cols)), shape=(rc, n_vars))
    b_eq = np.array(rhs, dtype=np.float64)
    obj = np.zeros(n_vars, dtype=np.float64)
    obj[x_id[(0,) * n]] = -float(N)
    res = linprog(obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    dt_solve = time.perf_counter() - tb
    vt_neg = cycle_vt(q) ** (-n)
    val = float(-res.fun) if res.success else None
    out = {
        "kind": "RLT3_BnS3", "q": q, "n": n, "N": N,
        "nx": nx, "nt": nt, "n_vars": n_vars, "n_eq": rc,
        "build_s": round(tb - t0, 3), "solve_s": round(dt_solve, 3),
        "status": int(res.status), "value": val,
        "vt_neg_n": vt_neg,
        "ratio_vs_vt_neg_n": (val / vt_neg) if val is not None else None,
        "root": (val ** (1.0 / n)) if (val is not None and val > 0) else None,
        "H2_per_dim_lb": (-math.log(val) / n) if (val is not None and val > 0) else None,
        "q_neg_2n3": float(q ** (-2.0 * n / 3.0)),
        "ratio_vs_q_neg_2n3": (val / (q ** (-2.0 * n / 3.0))) if val is not None else None,
    }
    if res.success:
        out["primal_eq_res"] = float(np.max(np.abs(A_eq @ res.x - b_eq)))
        if hasattr(res, "eqlin") and res.eqlin is not None:
            y_eq = res.eqlin.marginals
            out["dual_obj"] = float(-np.dot(y_eq, b_eq))
            out["dual_min_slack"] = float(np.min(obj - A_eq.T @ y_eq))
            out["duality_gap"] = abs(out["value"] - out["dual_obj"])
    return out


def solve_bn_s4_rlt4(q: int, n: int) -> dict:
    """Exact B_n x S_4 reduced Trans-RLT4 LP (q=7, n=1,2; q=5, n=2)."""
    t0 = time.perf_counter()
    m = q // 2
    N = q ** n
    pts = list(product(range(q), repeat=n))
    x_orbs = sorted(set(combinations_with_replacement(range(m + 1), n)))
    x_id = {o: i for i, o in enumerate(x_orbs)}
    nx = len(x_orbs)
    x_sizes = np.zeros(nx, dtype=np.float64)
    for e in pts:
        x_sizes[x_id[canon_bn_x(e, q)]] += 1.0

    # t-orbits + one rep (u, v) per orbit
    t_id: dict[tuple[tuple[int, int], ...], int] = {}
    t_reps: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    t_map_per_u: list[list[int]] = []
    for u in x_orbs:
        mp = []
        for v in pts:
            k = canon_bn_s3(u, v, q)
            oid = t_id.get(k)
            if oid is None:
                oid = len(t_id)
                t_id[k] = oid
                t_reps.append((u, v))
            mp.append(oid)
        t_map_per_u.append(mp)
    nt = len(t_id)

    # q4-orbits lazily from each (u, v) in t_reps
    q4_id: dict[tuple[tuple[int, int, int], ...], int] = {}
    q4_map_per_t: list[list[int]] = []
    for u, v in t_reps:
        mp4 = []
        for w in pts:
            k = canon_bn_s4(u, v, w, q)
            oid = q4_id.get(k)
            if oid is None:
                oid = len(q4_id)
                q4_id[k] = oid
            mp4.append(oid)
        q4_map_per_t.append(mp4)
    nq = len(q4_id)
    n_vars = nx + nt + nq

    pts_arr = np.array(pts, dtype=np.int64)
    idx_map = {e: i for i, e in enumerate(pts)}
    is_b0 = np.all(np.minimum(pts_arr, q - pts_arr) < m, axis=1)
    is_b0[0] = False
    seen_w = set()
    b0_cos, b0_sin = [], []
    for wi in np.where(is_b0)[0]:
        if int(wi) in seen_w:
            continue
        nw = idx_map[tuple((q - int(x)) % q for x in pts_arr[wi])]
        seen_w.add(int(wi)); seen_w.add(nw)
        ang = (2.0 * math.pi / q) * ((pts_arr @ pts_arr[wi]) % q)
        b0_cos.append(np.cos(ang))
        if nw != int(wi):
            b0_sin.append(np.sin(ang))
    b0_x_reps = [o for o in x_orbs if max(o) < m and o != (0,) * n]

    rows, cols, vals, rhs = [], [], [], []
    rc = 0

    def add_eq(ent: dict[int, float], b: float) -> None:
        nonlocal rc
        kept = [(c, v) for c, v in ent.items() if abs(v) > 1e-13]
        if not kept:
            return
        for c, v in kept:
            rows.append(rc); cols.append(c); vals.append(v)
        rhs.append(b); rc += 1

    # Level 2
    add_eq({i: float(x_sizes[i]) for i in range(nx)}, 1.0 / N)
    for w in b0_x_reps:
        wa = np.array(w, dtype=np.int64)
        ca = np.cos((2.0 * math.pi / q) * ((pts_arr @ wa) % q))
        ent: dict[int, float] = {}
        for i, e in enumerate(pts):
            xo = x_id[canon_bn_x(e, q)]
            ent[xo] = ent.get(xo, 0.0) + float(ca[i])
        add_eq(ent, 0.0)

    # Level 3
    for xo in range(nx):
        mp = t_map_per_u[xo]
        ent_s: dict[int, float] = {xo: -1.0}
        for iv in range(N):
            to = nx + mp[iv]
            ent_s[to] = ent_s.get(to, 0.0) + 1.0
        add_eq(ent_s, 0.0)
        mp_arr = np.array(mp, dtype=np.int64)
        for arr in b0_cos + b0_sin:
            bc = np.bincount(mp_arr, weights=arr, minlength=nt)
            nz = np.where(np.abs(bc) > 1e-13)[0]
            if nz.size > 0:
                add_eq({nx + int(k): float(bc[k]) for k in nz}, 0.0)

    # Level 4
    off_q = nx + nt
    for to in range(nt):
        mp4 = q4_map_per_t[to]
        ent_s = {nx + to: -1.0}
        for iw in range(N):
            qo = off_q + mp4[iw]
            ent_s[qo] = ent_s.get(qo, 0.0) + 1.0
        add_eq(ent_s, 0.0)
        mp4_arr = np.array(mp4, dtype=np.int64)
        for arr in b0_cos + b0_sin:
            bc = np.bincount(mp4_arr, weights=arr, minlength=nq)
            nz = np.where(np.abs(bc) > 1e-13)[0]
            if nz.size > 0:
                add_eq({off_q + int(k): float(bc[k]) for k in nz}, 0.0)

    tb = time.perf_counter()
    A_eq = csc_matrix((vals, (rows, cols)), shape=(rc, n_vars))
    b_eq = np.array(rhs, dtype=np.float64)
    obj = np.zeros(n_vars, dtype=np.float64)
    obj[x_id[(0,) * n]] = -float(N)
    res = linprog(obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    dt_solve = time.perf_counter() - tb
    vt_neg = cycle_vt(q) ** (-n)
    val = float(-res.fun) if res.success else None
    out = {
        "kind": "RLT4_BnS4", "q": q, "n": n, "N": N,
        "nx": nx, "nt": nt, "nq": nq, "n_vars": n_vars, "n_eq": rc,
        "build_s": round(tb - t0, 3), "solve_s": round(dt_solve, 3),
        "status": int(res.status), "value": val,
        "vt_neg_n": vt_neg,
        "ratio_vs_vt_neg_n": (val / vt_neg) if val is not None else None,
        "root": (val ** (1.0 / n)) if (val is not None and val > 0) else None,
        "H2_per_dim_lb": (-math.log(val) / n) if (val is not None and val > 0) else None,
        "q_neg_2n3": float(q ** (-2.0 * n / 3.0)),
        "ratio_vs_q_neg_2n3": (val / (q ** (-2.0 * n / 3.0))) if val is not None else None,
    }
    if res.success:
        out["primal_eq_res"] = float(np.max(np.abs(A_eq @ res.x - b_eq)))
        if hasattr(res, "eqlin") and res.eqlin is not None:
            y_eq = res.eqlin.marginals
            out["dual_obj"] = float(-np.dot(y_eq, b_eq))
            out["dual_min_slack"] = float(np.min(obj - A_eq.T @ y_eq))
            out["duality_gap"] = abs(out["value"] - out["dual_obj"])
    return out


def main() -> None:
    t0 = time.perf_counter()
    out_path = Path(__file__).resolve().parent / "move27a_rlt_scaling_wick_out.json"
    out: dict = {"rlt3": {}, "rlt4": {}}

    def save() -> None:
        out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    print("=== RLT-3 (B_n x S_3) Scaling ===", flush=True)
    for q, n in [(5, 1), (5, 2), (5, 3), (7, 1), (7, 2), (7, 3), (7, 4)]:
        r = solve_bn_s3_rlt3(q, n)
        out["rlt3"][f"C{q}_{n}"] = r
        save()
        print(
            f"  RLT-3 C_{q}^{n}: val={r['value']:.10f} root={r['root']:.7f} "
            f"vs_vt={r['ratio_vs_vt_neg_n']:.7f} vs_q^-2n/3={r['ratio_vs_q_neg_2n3']:.6f} "
            f"H2/n>={r['H2_per_dim_lb']:.6f} (vars={r['n_vars']}, eq={r['n_eq']}, bld={r['build_s']}s, slv={r['solve_s']}s)",
            flush=True,
        )

    print("\n=== RLT-4 (B_n x S_4) Scaling ===", flush=True)
    for q, n in [(5, 2), (7, 1), (7, 2)]:
        r = solve_bn_s4_rlt4(q, n)
        out["rlt4"][f"C{q}_{n}"] = r
        save()
        print(
            f"  RLT-4 C_{q}^{n}: val={r['value']:.10f} root={r['root']:.7f} "
            f"vs_vt={r['ratio_vs_vt_neg_n']:.7f} vs_q^-2n/3={r['ratio_vs_q_neg_2n3']:.6f} "
            f"H2/n>={r['H2_per_dim_lb']:.6f} (vars={r['n_vars']}, eq={r['n_eq']}, bld={r['build_s']}s, slv={r['solve_s']}s)",
            flush=True,
        )

    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
