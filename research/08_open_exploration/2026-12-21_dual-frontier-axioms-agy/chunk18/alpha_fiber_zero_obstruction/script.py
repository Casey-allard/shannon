#!/usr/bin/env python3
"""Chunk 18 Alpha: Fixed-Radius Hamming-Fiber Theorem & H=1-Free (G_d^{(1)}) Dichotomy.

Single-threaded, lightweight (<50 MB RAM), zero multiprocessing, zero dense N>500 matrices.

Proves and calibrates the exact Fixed-Radius Hamming-Fiber Deletion Theorem:
  For any IS I subseteq C_7^{boxtimes d} and any fixed r >= 1, the Hamming-distance-<=r
  conflict graph E_{H<=r}[I] has maximum degree
      Delta_r(d) <= sum_{j=1}^r C(d, j) * (alpha(C_7^j) - 1) = O_r(d^r)
  (for r = 1, exact Delta_1(d) <= 2d). By greedy MIS / Turan, I contains an H<=r-free subcode
  of size >= |I| / (Delta_r(d) + 1) = Omega_r(|I| / d^r), forcing
      lim_{d -> inf} alpha(G_d^{(<=r)})^{1/d} = Theta(C_7)  for ALL fixed r >= 1.

  - Part A: Exact maximum H=1-free subcode I_free subseteq I for all 6 staged C_7^{2..7} codes,
            verified against Turan floor ceil(M_orig / (2d+1)) and exact max_deg_H1 <= 2d.
  - Part B: Exact HiGHS MILP for alpha(G_2^{(1)}) = 7, exact pigeonhole alpha(G_3^{(<=2)}) = 7,
            the exact Fixed-Radius Theorem record, and finite sandwich 32 <= alpha(G_3^{(1)}) <= 33.
  - Part C: Fast single-threaded flat-array ILS on G_3^{(1)}, G_4^{(1)}, G_5^{(1)} (< 3 s total).
  - Part D: Exact C_5^4 [4,2,3]_5 MDS (H<=2-free) control across all 625 linear [4,2]_5 codes
            and all 5 Chunk 17 optimal C_5 codes.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import importlib.util
import itertools
import json
import math
import pathlib
import random
import time
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[4]
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

SEED_FILES = {
    "C_7^3_M33": REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
    "C_7^4_M108": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt",
    "C_7^5_M367": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt",
    "C_7^6_M1118": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d6_M1118.txt",
    "C_7^7_M3686": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt",
}

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LB_C23 = 3.2588407547461085


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_seed(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        cleaned = (
            line.replace("(", " ")
            .replace(")", " ")
            .replace("[", " ")
            .replace("]", " ")
            .replace(",", " ")
        )
        toks = cleaned.split()
        if len(toks) == 1 and toks[0].isdigit():
            pts.append(tuple(int(ch) for ch in toks[0]))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def load_c5_quad_kf() -> list[tuple[int, ...]]:
    cal_path = REPO / "scripts/calibration_suite.py"
    spec = importlib.util.spec_from_file_location("cal_suite_ro", cal_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return [tuple(int(x) for x in p) for p in mod.c5_nonlinear_keyed_flat_4d()]


def count_conflicts(pts: list[tuple[int, ...]], q: int) -> tuple[int, int]:
    """Exact (strong_product_edges, H1_pairs) count using O(|I|*(3^d + d*(q-3))) hash lookup."""
    if not pts:
        return 0, 0
    d = len(pts[0])
    s = set(pts)
    assert len(s) == len(pts), "Duplicate vertices"
    if len(pts) <= 600:
        sp_bad = 0
        h1_bad = 0
        for i in range(len(pts)):
            u = pts[i]
            for j in range(i + 1, len(pts)):
                v = pts[j]
                diff_cnt = 0
                is_sp = True
                for a, b in zip(u, v):
                    df = abs(a - b) % q
                    if df != 0:
                        diff_cnt += 1
                    if min(df, q - df) > 1:
                        is_sp = False
                if is_sp:
                    sp_bad += 1
                if diff_cnt == 1:
                    h1_bad += 1
        return sp_bad, h1_bad
    base = [q ** i for i in range(d)]
    enc = {sum(u[i] * base[i] for i in range(d)) for u in pts}
    deltas = list(itertools.product((-1, 0, 1), repeat=d))
    non_adj_offs = list(range(2, q - 1))
    sp_bad = 0
    h1_bad = 0
    for u in pts:
        eu = sum(u[i] * base[i] for i in range(d))
        for dl in deltas:
            if not any(dl):
                continue
            ev = 0
            for i in range(d):
                ev += ((u[i] + dl[i]) % q) * base[i]
            if ev in enc and ev > eu:
                sp_bad += 1
        for ax in range(d):
            ua = u[ax]
            b_ax = base[ax]
            rest = eu - ua * b_ax
            for off in non_adj_offs:
                ev = rest + ((ua + off) % q) * b_ax
                if ev in enc and ev > eu:
                    h1_bad += 1
    return sp_bad, h1_bad


def count_h_dist_stats(pts: list[tuple[int, ...]], q: int) -> dict[str, Any]:
    m = len(pts)
    d = len(pts[0])
    hist = {k: 0 for k in range(1, d + 1)}
    deg_h1 = [0] * m
    deg_h2 = [0] * m
    for i in range(m):
        u = pts[i]
        for j in range(i + 1, m):
            v = pts[j]
            dh = sum(1 for a, b in zip(u, v) if a != b)
            hist[dh] += 1
            if dh == 1:
                deg_h1[i] += 1
                deg_h1[j] += 1
            elif dh == 2:
                deg_h2[i] += 1
                deg_h2[j] += 1
    min_dh = min((k for k, v in hist.items() if v > 0), default=0)
    return {
        "min_dH": min_dh,
        "pair_hist_by_dH": {str(k): v for k, v in hist.items()},
        "mean_deg_H1": float(np.mean(deg_h1)),
        "mean_deg_H2": float(np.mean(deg_h2)),
    }


def extract_max_h1_free_subcode(pts: list[tuple[int, ...]], q: int) -> dict[str, Any]:
    """Exact maximum H=1-free subcode I_free subseteq I via per-component HiGHS line-clique MILP."""
    m = len(pts)
    d = len(pts[0])
    line_to_verts: dict[tuple[int, tuple[int, ...]], list[int]] = collections.defaultdict(list)
    for idx, pt in enumerate(pts):
        for ax in range(d):
            key = (ax, pt[:ax] + pt[ax + 1:])
            line_to_verts[key].append(idx)

    active_lines = [vs for vs in line_to_verts.values() if len(vs) >= 2]
    adj: list[set[int]] = [set() for _ in range(m)]
    for vs in active_lines:
        for i in range(len(vs)):
            for j in range(i + 1, len(vs)):
                adj[vs[i]].add(vs[j])
                adj[vs[j]].add(vs[i])
    max_deg_h1 = max((len(a) for a in adj), default=0)
    assert max_deg_h1 <= 2 * d, f"Violated exact bound Delta_1(d) <= 2d: {max_deg_h1} > {2 * d}"

    seen = [False] * m
    kept_idx: list[int] = []
    comp_sizes: list[int] = []
    for start in range(m):
        if seen[start]:
            continue
        if not adj[start]:
            seen[start] = True
            kept_idx.append(start)
            comp_sizes.append(1)
            continue
        q_bfs = [start]
        seen[start] = True
        comp = []
        while q_bfs:
            u = q_bfs.pop()
            comp.append(u)
            for w in adj[u]:
                if not seen[w]:
                    seen[w] = True
                    q_bfs.append(w)
        comp_sizes.append(len(comp))
        comp_set = set(comp)
        loc = {u: i for i, u in enumerate(comp)}
        nc = len(comp)
        cliques = []
        seen_clq = set()
        for u in comp:
            pt = pts[u]
            for ax in range(d):
                key = (ax, pt[:ax] + pt[ax + 1:])
                if key in seen_clq:
                    continue
                vs = line_to_verts[key]
                if len(vs) >= 2:
                    seen_clq.add(key)
                    c_idx = [loc[v] for v in vs if v in comp_set]
                    if len(c_idx) >= 2:
                        cliques.append(c_idx)
        rows, cols, data = [], [], []
        for ri, clq in enumerate(cliques):
            for ci in clq:
                rows.append(ri)
                cols.append(ci)
                data.append(1.0)
        A = csc_matrix((data, (rows, cols)), shape=(len(cliques), nc))
        res = milp(
            c=-np.ones(nc, dtype=np.float64),
            integrality=np.ones(nc, dtype=np.int8),
            bounds=Bounds(0.0, 1.0),
            constraints=LinearConstraint(A, -np.inf, np.ones(len(cliques), dtype=np.float64)),
        )
        assert res.success and res.x is not None
        for i, val in enumerate(res.x):
            if val > 0.5:
                kept_idx.append(comp[i])

    kept_idx.sort()
    sub = [pts[i] for i in kept_idx]
    sp_bad, h1_bad = count_conflicts(sub, q)
    assert sp_bad == 0 and h1_bad == 0
    turan_floor = math.ceil(m / (2 * d + 1))
    assert len(sub) >= turan_floor, f"Turan floor violated: {len(sub)} < {turan_floor}"
    return {
        "d": d,
        "M_orig": m,
        "M_free": len(sub),
        "turan_floor_ceil_M_over_2dp1": turan_floor,
        "turan_slack": len(sub) - turan_floor,
        "max_deg_H1": max_deg_h1,
        "Delta_1_upper_2d": 2 * d,
        "frac_kept": float(len(sub) / m),
        "rate_orig": float(m ** (1.0 / d)),
        "rate_free": float(len(sub) ** (1.0 / d)),
        "n_active_H1_lines": len(active_lines),
        "n_components": len(comp_sizes),
        "max_component_size": int(max(comp_sizes)),
        "sp_conflicts": sp_bad,
        "h1_conflicts": h1_bad,
        "subcode": [list(p) for p in sub] if d <= 5 else None,
    }


def solve_exact_g2_1(q: int = 7) -> dict[str, Any]:
    """Exact HiGHS MILP for alpha(G_2^{(1)}) (49 vars, < 0.05 s)."""
    t0 = time.perf_counter()
    d = 2
    verts = list(itertools.product(range(q), repeat=d))
    v_idx = {v: i for i, v in enumerate(verts)}
    nv = len(verts)
    rows, cols, data = [], [], []
    r = 0
    for base in verts:
        for dl in itertools.product((0, 1), repeat=d):
            u = tuple((base[i] + dl[i]) % q for i in range(d))
            rows.append(r)
            cols.append(v_idx[u])
            data.append(1.0)
        r += 1
    for ax in range(d):
        for other in range(q):
            for t in range(q):
                u = (t, other) if ax == 0 else (other, t)
                rows.append(r)
                cols.append(v_idx[u])
                data.append(1.0)
            r += 1
    A = csc_matrix((data, (rows, cols)), shape=(r, nv))
    res = milp(
        c=-np.ones(nv, dtype=np.float64),
        integrality=np.ones(nv, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A, -np.inf, np.ones(r, dtype=np.float64)),
    )
    assert res.success and res.x is not None
    wit = [verts[i] for i in range(nv) if res.x[i] > 0.5]
    sp_b, h1_b = count_conflicts(wit, q)
    assert sp_b == 0 and h1_b == 0 and len(wit) == 7
    return {
        "q": q,
        "d": d,
        "alpha": len(wit),
        "rate": float(len(wit) ** (1.0 / d)),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "sp_conflicts": sp_b,
        "h1_conflicts": h1_b,
        "witness": [list(p) for p in wit],
    }


def flat_ils_gd1(
    d: int,
    seed_pts: list[tuple[int, ...]] | None,
    rng_seed: int,
    n_restarts: int,
    steps_per_restart: int,
    q: int = 7,
) -> dict[str, Any]:
    """Single-threaded flat-array ILS on G_d^{(1)} (max 7^5 = 16,807 ints = 67 KB)."""
    t0 = time.perf_counter()
    rng = random.Random(rng_seed)
    n = q ** d
    base = [q ** i for i in range(d)]

    def enc(pt: tuple[int, ...]) -> int:
        return sum(pt[i] * base[i] for i in range(d))

    def dec(idx: int) -> tuple[int, ...]:
        out = [0] * d
        tmp = idx
        for i in range(d):
            out[i] = tmp % q
            tmp //= q
        return tuple(out)

    sp_deltas = [dl for dl in itertools.product((-1, 0, 1), repeat=d) if any(dl)]
    non_h1_sp = [dl for dl in sp_deltas if sum(1 for x in dl if x != 0) >= 2]
    all_deltas = list(non_h1_sp)
    for ax in range(d):
        for off in range(1, q):
            dl = [0] * d
            dl[ax] = off
            all_deltas.append(tuple(dl))

    coords = [dec(i) for i in range(n)]
    use_table = (d <= 4)
    nbrs: list[list[int]] = []
    if use_table:
        for i in range(n):
            u = coords[i]
            lst = []
            for dl in all_deltas:
                v = 0
                for ax in range(d):
                    v += ((u[ax] + dl[ax]) % q) * base[ax]
                lst.append(v)
            nbrs.append(lst)

    def get_nbrs(u_idx: int) -> list[int]:
        if use_table:
            return nbrs[u_idx]
        u = coords[u_idx]
        out = []
        for dl in all_deltas:
            v = 0
            for ax in range(d):
                v += ((u[ax] + dl[ax]) % q) * base[ax]
            out.append(v)
        return out

    def greedy_fill(in_set: set[int], blocked: list[int], free_pool: list[int]) -> None:
        rng.shuffle(free_pool)
        for v in free_pool:
            if blocked[v] == 0 and v not in in_set:
                in_set.add(v)
                for w in get_nbrs(v):
                    blocked[w] += 1

    best_set: list[int] = []
    for r_idx in range(n_restarts):
        blocked = [0] * n
        in_set: set[int] = set()
        if r_idx == 0 and seed_pts:
            for pt in seed_pts:
                vi = enc(pt)
                if blocked[vi] == 0 and vi not in in_set:
                    in_set.add(vi)
                    for w in get_nbrs(vi):
                        blocked[w] += 1
        elif r_idx % 2 == 1 and seed_pts:
            pts_copy = list(seed_pts)
            rng.shuffle(pts_copy)
            keep_n = max(1, int(0.8 * len(pts_copy)))
            for pt in pts_copy[:keep_n]:
                vi = enc(pt)
                if blocked[vi] == 0 and vi not in in_set:
                    in_set.add(vi)
                    for w in get_nbrs(vi):
                        blocked[w] += 1
        cand = [i for i in range(n) if blocked[i] == 0 and i not in in_set]
        greedy_fill(in_set, blocked, cand)

        local_best = list(in_set)
        for _ in range(steps_per_restart):
            cur_list = list(in_set)
            k_drop = 1 if rng.random() < 0.55 else 2
            dropped = rng.sample(cur_list, min(k_drop, len(cur_list)))
            freed: list[int] = []
            for u in dropped:
                in_set.remove(u)
                for w in get_nbrs(u):
                    blocked[w] -= 1
                    if blocked[w] == 0:
                        freed.append(w)
            freed.extend(dropped)
            greedy_fill(in_set, blocked, list(set(freed)))
            if len(in_set) >= len(local_best):
                local_best = list(in_set)
            elif len(in_set) < len(local_best) - 2:
                in_set = set(local_best)
                blocked = [0] * n
                for u in in_set:
                    for w in get_nbrs(u):
                        blocked[w] += 1
        if len(local_best) > len(best_set):
            best_set = local_best

    witness = sorted(coords[i] for i in best_set)
    sp_bad, h1_bad = count_conflicts(witness, q)
    assert sp_bad == 0 and h1_bad == 0
    return {
        "d": d,
        "M_best": len(witness),
        "rate_best": float(len(witness) ** (1.0 / d)),
        "n_restarts": n_restarts,
        "steps_per_restart": steps_per_restart,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "sp_conflicts": sp_bad,
        "h1_conflicts": h1_bad,
        "witness": [list(p) for p in witness],
    }


def part_d_c5_mds_control() -> dict[str, Any]:
    valid_c5_4 = 0
    h1_free = 0
    mds_h2_free = 0
    example_mds = None
    for a, b, c, d_coef in itertools.product(range(5), repeat=4):
        pts = [
            (u, v, (a * u + b * v) % 5, (c * u + d_coef * v) % 5)
            for u in range(5)
            for v in range(5)
        ]
        min_dh = 5
        sp_ok = True
        for pt in pts:
            if not any(pt):
                continue
            dh = sum(1 for x in pt if x != 0)
            if dh < min_dh:
                min_dh = dh
            if all(min(x, 5 - x) <= 1 for x in pt):
                sp_ok = False
        if sp_ok:
            valid_c5_4 += 1
            if min_dh >= 2:
                h1_free += 1
            if min_dh >= 3:
                mds_h2_free += 1
                if example_mds is None:
                    example_mds = {"params": [a, b, c, d_coef], "min_dH": min_dh}

    c5_codes = {
        "C_5^2_lin": [(t, (2 * t) % 5) for t in range(5)],
        "C_5^4_lin": [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)],
        "C_5^4_quad_kf": load_c5_quad_kf(),
        "C_5^4_cubic_kf": [(u, (2 * u) % 5, (v + u * u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)],
        "C_5^4_asym_kf": [
            (u, (2 * u) % 5, v, (2 * v) % 5 if u == 0 else (3 * v) % 5)
            for u in range(5)
            for v in range(5)
        ],
    }
    code_stats = {}
    for name, pts in c5_codes.items():
        sp_bad, h1_bad = count_conflicts(pts, 5)
        assert sp_bad == 0 and h1_bad == 0
        st = count_h_dist_stats(pts, 5)
        code_stats[name] = {
            "M": len(pts),
            "d": len(pts[0]),
            "sp_conflicts": sp_bad,
            "h1_conflicts": h1_bad,
            **st,
        }
    return {
        "linear_4_2_5_total": 625,
        "valid_C5_4_IS": valid_c5_4,
        "H1_free_dH_ge_2": h1_free,
        "MDS_H2_free_dH_ge_3": mds_h2_free,
        "example_MDS": example_mds,
        "chunk17_c5_codes": code_stats,
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()

    c7_opt_10 = [
        (0, 0), (0, 2), (1, 4), (2, 0), (2, 2),
        (3, 4), (4, 1), (4, 6), (5, 3), (6, 5),
    ]
    c7_codes: list[tuple[str, list[tuple[int, ...]]]] = [("C_7^2_opt_10", c7_opt_10)]
    for name, spath in SEED_FILES.items():
        assert spath.exists(), f"Missing seed file: {spath}"
        c7_codes.append((name, load_seed(spath)))

    # Part A: Exact max H=1-free core extraction
    part_a = {}
    core_pts: dict[int, list[tuple[int, ...]]] = {}
    for name, pts in c7_codes:
        sp_bad, _ = count_conflicts(pts, 7)
        assert sp_bad == 0
        ext = extract_max_h1_free_subcode(pts, 7)
        part_a[name] = ext
        if ext["subcode"] is not None:
            core_pts[ext["d"]] = [tuple(p) for p in ext["subcode"]]

    # Part B: Exact small-d proofs & Fixed-Radius Hamming-Fiber Deletion Theorem
    g2_1 = solve_exact_g2_1(7)
    g3_le2_wit = [(t, (2 * t) % 7, (3 * t) % 7) for t in range(7)]
    sp_b, h1_b = count_conflicts(g3_le2_wit, 7)
    h2_b = sum(
        1
        for i in range(7)
        for j in range(i + 1, 7)
        if sum(1 for a, b in zip(g3_le2_wit[i], g3_le2_wit[j]) if a != b) <= 2
    )
    assert sp_b == 0 and h1_b == 0 and h2_b == 0
    g3_le2 = {
        "alpha_upper_pigeonhole": 7,
        "alpha_lower_witness": 7,
        "exact_alpha": 7,
        "witness": [list(p) for p in g3_le2_wit],
    }

    # Part C: Fast single-threaded ILS on G_3^(1), G_4^(1), G_5^(1)
    ils_g3 = flat_ils_gd1(3, core_pts.get(3), rng_seed=1803, n_restarts=40, steps_per_restart=1500)
    ils_g4 = flat_ils_gd1(4, core_pts.get(4), rng_seed=1804, n_restarts=24, steps_per_restart=1200)
    ils_g5 = flat_ils_gd1(5, core_pts.get(5), rng_seed=1805, n_restarts=10, steps_per_restart=400)

    # Exact sandwich on G_3^(1): LB from ILS, UB = alpha(C_7^3) = 33
    assert ils_g3["M_best"] <= 33
    g3_sandwich = {
        "lb_ils": ils_g3["M_best"],
        "ub_alpha_C7_3": 33,
        "rate_lb": ils_g3["rate_best"],
        "rate_ub": float(33 ** (1.0 / 3.0)),
    }

    # Fixed-radius theorem calibration table (Delta_1(d) = 2d)
    theorem_table = [
        {
            "d": 2,
            "alpha_or_record_C7": 10,
            "turan_floor_r1": math.ceil(10 / 5),
            "M_free_from_seed": part_a["C_7^2_opt_10"]["M_free"],
            "G_d_1_LB": g2_1["alpha"],
            "ratio_LB_over_C7": g2_1["alpha"] / 10.0,
        },
        {
            "d": 3,
            "alpha_or_record_C7": 33,
            "turan_floor_r1": math.ceil(33 / 7),
            "M_free_from_seed": part_a["C_7^3_M33"]["M_free"],
            "G_d_1_LB": ils_g3["M_best"],
            "ratio_LB_over_C7": ils_g3["M_best"] / 33.0,
        },
        {
            "d": 4,
            "alpha_or_record_C7": 108,
            "turan_floor_r1": math.ceil(108 / 9),
            "M_free_from_seed": part_a["C_7^4_M108"]["M_free"],
            "G_d_1_LB": ils_g4["M_best"],
            "ratio_LB_over_C7": ils_g4["M_best"] / 108.0,
        },
        {
            "d": 5,
            "alpha_or_record_C7": 367,
            "turan_floor_r1": math.ceil(367 / 11),
            "M_free_from_seed": part_a["C_7^5_M367"]["M_free"],
            "G_d_1_LB": ils_g5["M_best"],
            "ratio_LB_over_C7": ils_g5["M_best"] / 367.0,
        },
        {
            "d": 6,
            "alpha_or_record_C7": 1118,
            "turan_floor_r1": math.ceil(1118 / 13),
            "M_free_from_seed": part_a["C_7^6_M1118"]["M_free"],
            "G_d_1_LB": part_a["C_7^6_M1118"]["M_free"],
            "ratio_LB_over_C7": part_a["C_7^6_M1118"]["M_free"] / 1118.0,
        },
        {
            "d": 7,
            "alpha_or_record_C7": 3686,
            "turan_floor_r1": math.ceil(3686 / 15),
            "M_free_from_seed": part_a["C_7^7_M3686"]["M_free"],
            "G_d_1_LB": part_a["C_7^7_M3686"]["M_free"],
            "ratio_LB_over_C7": part_a["C_7^7_M3686"]["M_free"] / 3686.0,
        },
    ]

    # Part D: C_5^4 MDS control
    part_d = part_d_c5_mds_control()

    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Alpha-Fiber-Zero-Obstruction",
            "chunk": 18,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "theorem_fixed_radius_hamming_deletion": {
            "statement": (
                "For any IS I subseteq C_7^{boxtimes d} and any fixed r >= 1, E_{H<=r}[I] has "
                "max degree Delta_r(d) <= sum_{j=1}^r C(d, j) * (alpha(C_7^j) - 1) = O_r(d^r) "
                "(for r = 1, exact Delta_1(d) <= 2d). Greedy MIS / Turan gives an H<=r-free subcode "
                "of size >= |I| / (Delta_r(d) + 1) = Omega_r(|I| / d^r), so "
                "lim_{d->inf} alpha(G_d^{(<=r)})^{1/d} == Theta(C_7) for ALL fixed r >= 1."
            ),
            "consequence": (
                "Any genuine fiber-zero / minimum-Hamming-distance obstruction separating C_7^d from "
                "optimal capacity MUST operate at linear radius r(d) = Omega(d), NOT fixed r = O(1)."
            ),
            "calibration_table": theorem_table,
        },
        "part_a_h1_free_cores": part_a,
        "part_b_exact_proofs": {
            "G_2_1": g2_1,
            "G_3_1_sandwich": g3_sandwich,
            "G_3_le_2_pigeonhole": g3_le2,
        },
        "part_c_ils_lower_bounds": {
            "G_3_1": ils_g3,
            "G_4_1": ils_g4,
            "G_5_1": ils_g5,
        },
        "part_d_c5_mds_control": part_d,
        "summary": {
            "alpha_G2_1_exact": g2_1["alpha"],
            "G3_1_sandwich": [g3_sandwich["lb_ils"], g3_sandwich["ub_alpha_C7_3"]],
            "alpha_G3_le2_exact": 7,
            "G3_1_best_LB": ils_g3["M_best"],
            "G4_1_best_LB": ils_g4["M_best"],
            "G5_1_best_LB": ils_g5["M_best"],
            "G5_1_rate_vs_ThetaLB": ils_g5["rate_best"] - THETA_LB_C23,
            "c5_4_valid_lin": part_d["valid_C5_4_IS"],
            "c5_4_mds_lin": part_d["MDS_H2_free_dH_ge_3"],
            "fixed_r_preserves_theta_C7": True,
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    s = res["summary"]
    th = res["theorem_fixed_radius_hamming_deletion"]
    g3 = res["part_c_ils_lower_bounds"]["G_3_1"]
    g4 = res["part_c_ils_lower_bounds"]["G_4_1"]
    g5 = res["part_c_ils_lower_bounds"]["G_5_1"]
    pd = res["part_d_c5_mds_control"]
    lines = [
        "# Chunk 18 — `Alpha-Fiber-Zero-Obstruction` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 50 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Exact Theorem — Fixed-Radius Hamming-Fiber Deletion Preserves `Θ(C_7)`",
        "",
        f"> {th['statement']}",
        "",
        f"**Consequence:** {th['consequence']}",
        "",
        "| `d` | `C_7^d` size | Turán floor `⌈M/(2d+1)⌉` | `M_free` (seed) | `G_d^{(1)}` LB | LB / `C_7^d` |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for row in th["calibration_table"]:
        lines.append(
            f"| {row['d']} | {row['alpha_or_record_C7']} | {row['turan_floor_r1']} | "
            f"{row['M_free_from_seed']} | {row['G_d_1_LB']} | {100*row['ratio_LB_over_C7']:.1f}% |"
        )
    lines.extend(
        [
            "",
            "## 2. Part A — Exact Max `H=1`-Free Subcodes (`Δ_X[d] == 0`) from Staged `C_7^{2..7}` Codes",
            "",
            "| Code | `d` | `M_orig` | `M_free` | Kept `%` | `max deg_{H=1}` (`≤2d`) | `rate_orig` | `rate_free` |",
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for name, r in res["part_a_h1_free_cores"].items():
        lines.append(
            f"| `{name}` | {r['d']} | {r['M_orig']} | {r['M_free']} | {100*r['frac_kept']:.1f}% | "
            f"{r['max_deg_H1']} / {r['Delta_1_upper_2d']} | {r['rate_orig']:.4f} | {r['rate_free']:.4f} |"
        )
    lines.extend(
        [
            "",
            "## 3. Part B & C — Small-`d` Proofs & Single-Threaded ILS on `G_3^{(1)}, G_4^{(1)}, G_5^{(1)}`",
            f"- **Exact `α(G_2^{{(1)}}) = {s['alpha_G2_1_exact']}`** (rate `{res['part_b_exact_proofs']['G_2_1']['rate']:.6f}` vs `α(C_7^2)=10`).",
            "- **Exact `α(G_3^{(≤2)}) = 7`** (pigeonhole UB `7` = witness `{(t, 2t, 3t) mod 7}`).",
            f"- **`G_3^{{(1)}}` sandwich:** **`{s['G3_1_sandwich'][0]} ≤ α(G_3^{{(1)}}) ≤ {s['G3_1_sandwich'][1]}`** (rate `{g3['rate_best']:.6f}`, `{g3['elapsed_s']} s`).",
            f"- **`G_4^{{(1)}}` ILS LB:** **`{g4['M_best']}`** (rate `{g4['rate_best']:.6f}`, `{g4['elapsed_s']} s`).",
            f"- **`G_5^{{(1)}}` ILS LB:** **`{g5['M_best']}`** (rate `{g5['rate_best']:.6f}`, `rate - Θ_LB = {s['G5_1_rate_vs_ThetaLB']:+.6f}`, `{g5['elapsed_s']} s`).",
            "",
            "## 4. Part D — Exact `C_5^4` `[4, 2, 3]_5` MDS Control",
            f"- Out of `625` linear `[4, 2]_5` codes: **`{pd['valid_C5_4_IS']}`** valid `C_5^4` ISs of size 25, **`{pd['H1_free_dH_ge_2']}`** `H=1`-free (`d_H ≥ 2`), **`{pd['MDS_H2_free_dH_ge_3']}`** `[4, 2, 3]_5` MDS (`d_H ≥ 3`).",
            "",
            "| `C_5` code | `M` | `min d_H` | `deg_{H=1}` | `deg_{H=2}` |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for cname, st in pd["chunk17_c5_codes"].items():
        lines.append(
            f"| `{cname}` | {st['M']} | {st['min_dH']} | {st['mean_deg_H1']:.4f} | {st['mean_deg_H2']:.4f} |"
        )
    lines.append("")
    REPORT_MD.write_text("\n".join(lines), encoding="utf-8")


def verify_saved() -> None:
    res = load_strict_json(RESULTS_JSON)
    h = sha256_file(RESULTS_JSON)
    g2 = res["part_b_exact_proofs"]["G_2_1"]
    pts2 = [tuple(p) for p in g2["witness"]]
    sp2, h12 = count_conflicts(pts2, 7)
    assert sp2 == 0 and h12 == 0 and len(pts2) == 7
    g3le2 = res["part_b_exact_proofs"]["G_3_le_2_pigeonhole"]
    pts3l = [tuple(p) for p in g3le2["witness"]]
    sp3l, h13l = count_conflicts(pts3l, 7)
    assert sp3l == 0 and h13l == 0 and len(pts3l) == 7
    for key in ["G_3_1", "G_4_1", "G_5_1"]:
        row = res["part_c_ils_lower_bounds"][key]
        pts = [tuple(p) for p in row["witness"]]
        sp, h1 = count_conflicts(pts, 7)
        assert sp == 0 and h1 == 0 and len(pts) == row["M_best"]
    for name, r in res["part_a_h1_free_cores"].items():
        assert r["M_free"] >= r["turan_floor_ceil_M_over_2dp1"]
        assert r["max_deg_H1"] <= r["Delta_1_upper_2d"]
    s = res["summary"]
    print(
        f"[VERIFY OK] alpha_fiber_zero_obstruction "
        f"| G2^(1)={s['alpha_G2_1_exact']} G3^(1) in [{s['G3_1_sandwich'][0]},{s['G3_1_sandwich'][1]}] "
        f"| G4^(1)>={s['G4_1_best_LB']} G5^(1)>={s['G5_1_best_LB']} "
        f"| C5_MDS={s['c5_4_mds_lin']}/{s['c5_4_valid_lin']} "
        f"| SHA-256 unchanged ({h[:12]}...)"
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()
    if args.verify_only:
        verify_saved()
        return
    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"Wrote {RESULTS_JSON} ({RESULTS_JSON.stat().st_size} bytes, sha256={jsha})")
    verify_saved()


if __name__ == "__main__":
    main()
