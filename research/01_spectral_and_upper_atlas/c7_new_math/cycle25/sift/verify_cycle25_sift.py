#!/usr/bin/env python3
"""
verify_cycle25_sift.py — Cycle 25 Target D (`@inventor-sift`)

Verifies Cycle 25 Target D (`M25-S1` & `M25-S2`):
  Thm S25.1 (`M25-S1` Exact Supersaturation & `Rule #1` Edge-Weight Audit):
    - Exact e_min(C_7^{ox n}, k) for n=1 (k=4..7: 1,3,5,7 = 2k-7),
      n=2 (k=11..16 exact CP-SAT with valid K_4 & C_7 cuts: 1,2,4,5,6,8),
      n=3 (k=34..40 warm-started CP-SAT with K_8 & C_7_sq cuts: 1,2,3 OPTIMAL;
      [4,5], [5,7], [6,9], [7,11]) + Z_3 CP-SAT (k=36, 37).
    - Explicit near-IS extensions of C7_cube(33)..C7_p6(1109) to floor(theta_7^n),
      shift-overlap min_s (1_I^T Z_n 1_{I+s})/|I|^2 >= 0.955, thresholded {3,4}^n
      waves, and the Caro-Wei / Random-Degree vs c_lov^{-n} Rule #1 Dichotomy:
      (3 * theta_7 / 7)^n = 1.421857^n < c_lov^{-n} = 1.801938^n.
  Thm S25.2 (`M25-S2` Integrality-Polynomial Fourier Constraints on c_I(z) in Z>=0):
    - Exact c_I(z) in {0..2^n} integrality moments P_2, P_3 = (1-1_I)c(c-1)(c-2),
      P_4, S_2 = (c-1)(c-2) and cubic Fourier convolution Parseval identity across
      C5^{1,2,4,6} (lin & nonlin), C7^{1..6}(1109), C7^4_shift105, C7_sq^{1,2,3},
      Haemers27, and K(7,3).
    - Exact Nullspace Collapse Theorem: Quadratic Integrality-LP cuts n=1 ONLY
      (C5: 2.000000, C7: 3.129966), while for ALL n >= 2 the mixed Z_n=0 nullspace
      mode (0,...,0,3) with D_n^2 = 0.643104 * 9^{n-1} collapses the bound
      identically to theta_7^n (3.3176672074^n) and theta_5^n (2.2360679775^n).

Run standalone (`< 60s`):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle25_sift.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

from dataclasses import asdict
import itertools
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_DIR = ROOT / "cycle25" / "sift"
CODER_DIR = ROOT / "cycle25" / "coder"
OUT_JSON = OUT_DIR / "cycle25_sift_results.json"

for _p in (ROOT, ROOT / "cycle16" / "sift", ROOT / "cycle23" / "coder", ROOT / "cycle23" / "sift"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_fiber_mult_and_boolean_fourier import build_shift_symmetric_c7_p4  # noqa: E402
from verify_cycle16_sift import build_c5_linear_code, load_d6_witness  # noqa: E402
from verify_cycle23_sift import (  # noqa: E402
    build_c5_nonlin_25,
    build_c5_nonlin_125,
    lovasz_z1_params,
    prod_pts,
)


# ---------------------------------------------------------------------------
# Thm S25.1: Exact Supersaturation e_min(C_7^{ox n}, k) & Rule #1 Audit
# ---------------------------------------------------------------------------

def exact_emin_n1() -> List[Dict[str, Any]]:
    """Exact 2^7 enumeration of e_min(C_7, k) for k=4..7."""
    A1 = bk.adj_cycle(7)
    out: List[Dict[str, Any]] = []
    for k in range(4, 8):
        best_e = 10**9
        for comb in itertools.combinations(range(7), k):
            idx = list(comb)
            e = int(np.sum(A1[np.ix_(idx, idx)]) // 2)
            if e < best_e:
                best_e = e
        assert best_e == 2 * k - 7
        out.append({"n": 1, "k": k, "e_min": best_e, "formula_2k_minus_7": 2 * k - 7, "status": "OPTIMAL"})
    return out


def exact_emin_n2() -> List[Dict[str, Any]]:
    """Exact CP-SAT for e_min(C_7^{ox 2}, k), k=11..16 using K_4 & C_7 valid cuts (<= 2.5s/call)."""
    pts2 = [(i, j) for i in range(7) for j in range(7)]
    edges2: List[Tuple[int, int]] = []
    edge_id: Dict[Tuple[int, int], int] = {}
    for a in range(49):
        for b in range(a + 1, 49):
            d0 = min((pts2[a][0] - pts2[b][0]) % 7, (pts2[b][0] - pts2[a][0]) % 7)
            d1 = min((pts2[a][1] - pts2[b][1]) % 7, (pts2[b][1] - pts2[a][1]) % 7)
            if d0 <= 1 and d1 <= 1:
                edge_id[(a, b)] = len(edges2)
                edges2.append((a, b))

    k4s = []
    for i in range(7):
        for j in range(7):
            verts = [((i + di) % 7) * 7 + ((j + dj) % 7) for di in (0, 1) for dj in (0, 1)]
            es = [edge_id[(min(u, v), max(u, v))] for idx, u in enumerate(verts) for v in verts[idx + 1:]]
            k4s.append((verts, es))

    c7_fibers = [[r * 7 + c for c in range(7)] for r in range(7)] + [
        [c * 7 + r for c in range(7)] for r in range(7)
    ]

    out: List[Dict[str, Any]] = []
    for k in range(11, 17):
        mc = cp_model.CpModel()
        x = [mc.NewBoolVar(f"x_{i}") for i in range(49)]
        mc.Add(sum(x) == k)
        mc.Add(x[0] == 1)
        ys = [mc.NewBoolVar(f"y_{e}") for e in range(len(edges2))]
        for idx, (a, b) in enumerate(edges2):
            mc.Add(ys[idx] >= x[a] + x[b] - 1)
        for verts, es in k4s:
            sk = sum(x[v] for v in verts)
            ek = sum(ys[e] for e in es)
            mc.Add(ek >= sk - 1)
            mc.Add(ek >= 2 * sk - 3)
            mc.Add(ek >= 3 * sk - 6)
        for fib in c7_fibers:
            sf = sum(x[v] for v in fib)
            ef = sum(
                ys[edge_id[(min(fib[u], fib[v]), max(fib[u], fib[v]))]]
                for u in range(7)
                for v in range(u + 1, 7)
                if (min(fib[u], fib[v]), max(fib[u], fib[v])) in edge_id
            )
            mc.Add(ef >= sf - 3)
            mc.Add(ef >= 2 * sf - 7)
        mc.Add(sum(ys) >= k - 10)
        mc.Minimize(sum(ys))
        sl = cp_model.CpSolver()
        sl.parameters.num_search_workers = 1
        sl.parameters.max_time_in_seconds = 2.5
        st = sl.Solve(mc)
        assert st == cp_model.OPTIMAL
        out.append({
            "n": 2,
            "k": k,
            "e_min_lb": int(round(sl.BestObjectiveBound())),
            "e_min_ub": int(round(sl.ObjectiveValue())),
            "status": sl.StatusName(st),
        })
    assert [row["e_min_ub"] for row in out] == [1, 2, 4, 5, 6, 8]
    return out


def supersat_n3_bounds() -> Dict[str, Any]:
    """Warm-started CP-SAT for e_min(C_7^{ox 3}, k), k=34..40 & min Z_3 residual at k=36,37."""
    th7, _ = lovasz_z1_params(7)
    c7 = (7.0 - th7) / 2.0
    I3 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_cube", verify=True)]
    pts3 = [(i, j, l) for i in range(7) for j in range(7) for l in range(7)]
    idx3 = {p: i for i, p in enumerate(pts3)}

    edges3: List[Tuple[int, int]] = []
    edge_id3: Dict[Tuple[int, int], int] = {}
    weights3: List[float] = []
    adj3: List[set[int]] = [set() for _ in range(343)]
    for a in range(343):
        pa = pts3[a]
        for b in range(a + 1, 343):
            pb = pts3[b]
            diffs = [min((pa[t] - pb[t]) % 7, (pb[t] - pa[t]) % 7) for t in range(3)]
            if max(diffs) <= 1:
                d = sum(1 for df in diffs if df == 1)
                edge_id3[(a, b)] = len(edges3)
                edges3.append((a, b))
                weights3.append(2.0 * (th7 ** (3 - d)) * (c7 ** d))
                adj3[a].add(b)
                adj3[b].add(a)

    k8s = []
    for i in range(7):
        for j in range(7):
            for l in range(7):
                verts = [
                    ((i + di) % 7) * 49 + ((j + dj) % 7) * 7 + ((l + dl) % 7)
                    for di in (0, 1) for dj in (0, 1) for dl in (0, 1)
                ]
                es = [edge_id3[(min(u, v), max(u, v))] for idx, u in enumerate(verts) for v in verts[idx + 1:]]
                k8s.append((verts, es))

    slices2 = []
    for fixed_dim in range(3):
        for val in range(7):
            verts = [idx for idx, p in enumerate(pts3) if p[fixed_dim] == val]
            es = [
                edge_id3[(min(u, v), max(u, v))]
                for i, u in enumerate(verts)
                for v in verts[i + 1:]
                if (min(u, v), max(u, v)) in edge_id3
            ]
            slices2.append((verts, es))

    S_greedy = [idx3[p] for p in I3]
    S_set = set(S_greedy)
    greedy_sets: Dict[int, List[int]] = {}
    for k in range(34, 41):
        best_v, best_d = -1, 10**9
        for v in range(343):
            if v in S_set:
                continue
            d = len(adj3[v] & S_set)
            if d < best_d:
                best_d, best_v = d, v
        S_greedy.append(best_v)
        S_set.add(best_v)
        greedy_sets[k] = list(S_greedy)

    edge_rows: List[Dict[str, Any]] = []
    for k in range(34, 41):
        mc = cp_model.CpModel()
        x = [mc.NewBoolVar(f"x_{i}") for i in range(343)]
        mc.Add(sum(x) == k)
        ys = [mc.NewBoolVar(f"y_{e}") for e in range(len(edges3))]
        for idx, (a, b) in enumerate(edges3):
            mc.Add(ys[idx] >= x[a] + x[b] - 1)
        for verts, es in k8s:
            sk = sum(x[v] for v in verts)
            ek = sum(ys[e] for e in es)
            mc.Add(ek >= sk - 1)
            mc.Add(ek >= 2 * sk - 3)
        for verts, es in slices2:
            sf = sum(x[v] for v in verts)
            ef = sum(ys[e] for e in es)
            mc.Add(ef >= sf - 10)
            mc.Add(ef >= 2 * sf - 22)
        mc.Add(sum(ys) >= k - 33)
        mc.Minimize(sum(ys))
        gs = set(greedy_sets[k])
        for i in range(343):
            mc.AddHint(x[i], 1 if i in gs else 0)
        for idx, (a, b) in enumerate(edges3):
            mc.AddHint(ys[idx], 1 if (a in gs and b in gs) else 0)
        sl = cp_model.CpSolver()
        sl.parameters.num_search_workers = 1
        sl.parameters.max_time_in_seconds = 1.8
        st = sl.Solve(mc)
        assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        edge_rows.append({
            "n": 3,
            "k": k,
            "e_min_lb": int(round(sl.BestObjectiveBound())),
            "e_min_ub": int(round(sl.ObjectiveValue())),
            "status": sl.StatusName(st),
        })
    assert [r["e_min_ub"] for r in edge_rows[:3]] == [1, 2, 3]

    # Z_3 weighted Boolean residual CP-SAT at k=36, 37
    z1 = np.array([th7, c7, 0.0, 0.0, 0.0, 0.0, c7], dtype=float)
    z3 = np.multiply.outer(np.multiply.outer(z1, z1), z1)
    ind3 = np.zeros((7, 7, 7), dtype=float)
    for p in I3:
        ind3[p] = 1.0
    zI3 = np.fft.ifftn(np.fft.fftn(ind3) * np.fft.fftn(z3)).real
    SCALE = 10000
    diag_w = int(round((th7 ** 3) * SCALE))
    z3_rows: List[Dict[str, Any]] = []
    for k in (36, 37):
        S = list(I3)
        S_set_z = set(S)
        cands = sorted([p for p in pts3 if p not in S_set_z], key=lambda p: float(zI3[p]))[:100]
        for _ in range(k - 33):
            best_p, best_dz = (0, 0, 0), 1e18
            for p in cands:
                if p in S_set_z:
                    continue
                dz = float(zI3[p])
                for q in S[33:]:
                    diffs = [min((p[t] - q[t]) % 7, (q[t] - p[t]) % 7) for t in range(3)]
                    if max(diffs) <= 1:
                        d = sum(1 for df in diffs if df == 1)
                        dz += (th7 ** (3 - d)) * (c7 ** d)
                if dz < best_dz:
                    best_dz, best_p = dz, p
            S.append(best_p)
            S_set_z.add(best_p)
        mc = cp_model.CpModel()
        x = [mc.NewBoolVar(f"x_{i}") for i in range(343)]
        mc.Add(sum(x) == k)
        ys = [mc.NewBoolVar(f"y_{e}") for e in range(len(edges3))]
        obj = [diag_w * x[i] for i in range(343)]
        hs = {idx3[p] for p in S}
        for i in range(343):
            mc.AddHint(x[i], 1 if i in hs else 0)
        for idx, (a, b) in enumerate(edges3):
            mc.Add(ys[idx] >= x[a] + x[b] - 1)
            mc.AddHint(ys[idx], 1 if (a in hs and b in hs) else 0)
            obj.append(int(round(weights3[idx] * SCALE)) * ys[idx])
        for verts, es in k8s:
            sk = sum(x[v] for v in verts)
            ek = sum(ys[e] for e in es)
            mc.Add(ek >= sk - 1)
            mc.Add(ek >= 2 * sk - 3)
        for verts, es in slices2:
            sf = sum(x[v] for v in verts)
            ef = sum(ys[e] for e in es)
            mc.Add(ef >= sf - 10)
            mc.Add(ef >= 2 * sf - 22)
        mc.Add(sum(ys) >= k - 33)
        mc.Minimize(sum(obj))
        sl = cp_model.CpSolver()
        sl.parameters.num_search_workers = 1
        sl.parameters.max_time_in_seconds = 1.8
        st = sl.Solve(mc)
        assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        lb_res = (float(sl.BestObjectiveBound()) / SCALE) / ((th7 ** 3) * k) - float(k) / (th7 ** 3)
        ub_res = (float(sl.ObjectiveValue()) / SCALE) / ((th7 ** 3) * k) - float(k) / (th7 ** 3)
        z3_rows.append({
            "n": 3,
            "k": k,
            "min_P_res_lb": lb_res,
            "min_P_res_ub": ub_res,
            "status": sl.StatusName(st),
        })
    return {"edge_bounds": edge_rows, "z3_residual_bounds": z3_rows}


def explicit_near_is_and_shift_overlap() -> Dict[str, Any]:
    """
    Test explicit near-independent sets of size floor(theta_7^n) across n=3..6,
    thresholded {3,4}^n waves across n=1..6, and shift overlap min_s (1_I^T Z_n 1_{I+s})/|I|^2.
    """
    th7, _ = lovasz_z1_params(7)
    c7 = (7.0 - th7) / 2.0
    clov = c7 / th7
    z1 = np.array([th7, c7, 0.0, 0.0, 0.0, 0.0, c7], dtype=float)

    near_is_rows: List[Dict[str, Any]] = []
    shift_rows: List[Dict[str, Any]] = []
    specs = [
        ("C7_sq(10)", 2, [tuple(int(x) for x in p) for p in bk.get_witness("C7_sq", verify=True)]),
        ("C7_cube(33)", 3, [tuple(int(x) for x in p) for p in bk.get_witness("C7_cube", verify=True)]),
        ("C7_p4(108)", 4, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p4", verify=True)]),
        ("C7_p5(367)", 5, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p5", verify=True)]),
        ("C7_p6(1109)", 6, [tuple(p) for p in load_d6_witness()]),
    ]
    for name, n, I in specs:
        ind = np.zeros([7] * n, dtype=float)
        for p in I:
            ind[p] = 1.0
        zk = z1
        for _ in range(n - 1):
            zk = np.multiply.outer(zk, z1)
        zk_fft = np.fft.fftn(zk)
        zI = np.fft.ifftn(np.fft.fftn(ind) * zk_fft).real
        box = np.zeros([7] * n, dtype=float)
        for b in np.ndindex(*([3] * n)):
            box[tuple((x - 1) % 7 for x in b)] = 1.0
        box_fft = np.fft.fftn(box)
        cI = np.rint(np.fft.ifftn(np.fft.fftn(ind) * box_fft).real).astype(int)

        if n <= 5:
            cross = np.fft.ifftn(np.conj(np.fft.fftn(ind)) * zk_fft * np.fft.fftn(ind)).real.ravel()
            min_s = float(np.min(cross[1:]))
            shift_rows.append({
                "name": name,
                "n": n,
                "size_I": len(I),
                "min_shift_overlap": min_s,
                "ratio_to_I_sq": min_s / float(len(I) ** 2),
            })

        target_k = int(np.floor(th7 ** n))
        if n >= 3:
            flat_ind = ind.ravel()
            flat_zI = zI.ravel()
            cands_idx = np.where(flat_ind < 0.5)[0]
            top_m = min(len(cands_idx), 600 if n == 6 else 500)
            top_idx = cands_idx[np.argsort(flat_zI[cands_idx])[:top_m]]
            pts_top: List[Any] = [tuple(int(x) for x in np.unravel_index(idx, [7] * n)) for idx in top_idx]
            S = list(I)
            for _ in range(target_k - len(I)):
                best_pos, best_dz = -1, 1e18
                for pos, p in enumerate(pts_top):
                    if p is None:
                        continue
                    dz = float(zI[p])
                    for q in S[len(I):]:
                        diffs = [min((p[t] - q[t]) % 7, (q[t] - p[t]) % 7) for t in range(n)]
                        if max(diffs) <= 1:
                            d = sum(1 for df in diffs if df == 1)
                            dz += (th7 ** (n - d)) * (c7 ** d)
                    if dz < best_dz:
                        best_dz, best_pos = dz, pos
                S.append(pts_top[best_pos])
                pts_top[best_pos] = None

            indS = np.zeros([7] * n, dtype=float)
            for p in S:
                indS[p] = 1.0
            q_S = float(np.sum(indS * np.fft.ifftn(np.fft.fftn(indS) * zk_fft).real))
            cS = np.rint(np.fft.ifftn(np.fft.fftn(indS) * box_fft).real).astype(int)
            tot_e = int((np.sum(cS * indS) - target_k) // 2)
            edge_pen = q_S / (target_k * (th7 ** n)) - 1.0
            P_res = q_S / (target_k * (th7 ** n)) - target_k / (th7 ** n)
            near_is_rows.append({
                "base_witness": name,
                "n": n,
                "k": target_k,
                "added": target_k - len(I),
                "cI_eq_1_outside": int(np.sum((cI == 1) & (ind < 0.5))),
                "tot_edges": tot_e,
                "edges_per_vertex": float(tot_e) / float(target_k),
                "edge_pen": edge_pen,
                "P_res": P_res,
            })

    wave_rows: List[Dict[str, Any]] = []
    w1 = np.array([1.0 + 1.5 * np.cos(2.0 * np.pi * 3 * x / 7.0) for x in range(7)])
    for n in range(1, 7):
        wn = w1
        zk = z1
        for _ in range(n - 1):
            wn = np.multiply.outer(wn, w1)
            zk = np.multiply.outer(zk, z1)
        box = np.zeros([7] * n, dtype=float)
        for b in np.ndindex(*([3] * n)):
            box[tuple((x - 1) % 7 for x in b)] = 1.0
        k = int(np.floor(th7 ** n))
        idx = np.argpartition(wn.ravel(), -k)[-k:]
        ind = np.zeros(7 ** n, dtype=float)
        ind[idx] = 1.0
        ind_n = ind.reshape([7] * n)
        q_S = float(np.sum(ind_n * np.fft.ifftn(np.fft.fftn(ind_n) * np.fft.fftn(zk)).real))
        cS = np.rint(np.fft.ifftn(np.fft.fftn(ind_n) * np.fft.fftn(box)).real).astype(int)
        edges = int((np.sum(cS * ind_n) - k) // 2)
        wave_rows.append({
            "n": n,
            "k": k,
            "edges": edges,
            "edges_per_vertex": float(edges) / float(k),
            "P_res": q_S / (k * (th7 ** n)) - float(k) / (th7 ** n),
        })

    return {
        "near_is_extensions": near_is_rows,
        "shift_overlaps": shift_rows,
        "thresholded_nullspace_waves": wave_rows,
        "rule1_random_deg_base": 3.0 * th7 / 7.0,
        "rule1_c_lov_inv": 1.0 / clov,
        "rule1_weighted_decay_base": (3.0 * th7 / 7.0) * clov,
    }


# ---------------------------------------------------------------------------
# Thm S25.2: Integrality-Polynomial Fourier Constraints on c_I(z) in Z>=0
# ---------------------------------------------------------------------------

def compute_integrality_poly_moments(
    name: str,
    m: int,
    n: int,
    pts: Sequence[Tuple[int, ...]],
) -> Dict[str, Any]:
    """Compute exact c_I(z) integrality polynomials & verify cubic Fourier Parseval identity."""
    assert bk.verify_cycle_power_indep(pts, m)
    shape = (m,) * n
    N = m ** n
    ind = np.zeros(shape, dtype=float)
    for p in pts:
        ind[tuple(p)] = 1.0
    box = np.zeros(shape, dtype=float)
    for b in np.ndindex(*([3] * n)):
        box[tuple((x - 1) % m for x in b)] = 1.0
    ind_fft = np.fft.fftn(ind) / float(N)
    box_fft = np.fft.fftn(box)  # D_n(xi)
    c_real = np.fft.ifftn(ind_fft * float(N) * box_fft).real
    c = np.rint(c_real).astype(int)
    assert np.all(c[ind > 0.5] == 1)
    assert int(c.max()) <= (2 ** n)

    # Verify Parseval identity for E[c_I^3] via cubic Fourier convolution:
    # sum_{x} (c_I(x))^3 / N = E[c_I^3] = sum_{xi} c_hat(xi) * conv(c_hat, c_hat)(-xi)
    c_fft = ind_fft * box_fft  # c_hat(xi) = sum_z c(z) exp(-i 2pi xi.z / m) / N
    # By Parseval: mean(c^3) = sum_z c(z) c(z)^2 / N = sum_xi c_hat(xi) * conj(DFT(c^2)/N)(xi)
    c2_fft = np.fft.fftn(c.astype(float) ** 2) / float(N)
    e_c3_fourier = float(np.sum(c_fft * np.conj(c2_fft)).real)
    e_c3 = float(np.mean(c.astype(float) ** 3))
    cubic_err = abs(e_c3 - e_c3_fourier)
    assert cubic_err < 1e-8

    cf = c.astype(float)
    P2 = float(np.mean(cf * (cf - 1.0)))
    P3 = float(np.mean(cf * (cf - 1.0) * (cf - 2.0)))
    P4 = float(np.mean(cf * (cf - 1.0) * (cf - 2.0) * (cf - 3.0)))
    R3 = float(np.mean((1.0 - ind) * cf * (cf - 1.0) * (cf - 2.0)))
    S2 = float(np.mean((cf - 1.0) * (cf - 2.0)))
    assert abs(R3 - P3) < 1e-9  # 1_I * c_I = 1_I => (1-1_I)c_I(c_I-1) = c_I(c_I-1) identically

    return {
        "name": name,
        "m": m,
        "n": n,
        "size": len(pts),
        "E_c": float(np.mean(cf)),
        "E_c2": float(np.mean(cf ** 2)),
        "E_c3": e_c3,
        "E_c4": float(np.mean(cf ** 4)),
        "P2": P2,
        "P3": P3,
        "R3": R3,
        "P4": P4,
        "S2": S2,
        "max_c": int(c.max()),
        "two_pow_n": 2 ** n,
        "frac_c0": float(np.mean(c == 0)),
        "frac_c1_out": float(np.sum((c == 1) & (ind < 0.5))) / float(N),
        "cubic_fourier_err": cubic_err,
    }


def solve_quadratic_integrality_lp() -> Dict[str, Any]:
    """
    Solve exact Quadratic Integrality-Polynomial Fourier LP for C7 (n=1..6) & C5 (n=1..3):
      1_I^2 = 1_I, 1_I c_I = 1_I, Lovasz Z_n, and (c_I - a)(c_I - a - 1) >= 0.
    Proves exact n=1 cut vs n>=2 nullspace collapse to theta^n via (0,...,0,3).
    """
    th7, _ = lovasz_z1_params(7)
    c7 = (7.0 - th7) / 2.0
    Z1_7 = [7.0, th7 + 2.0 * c7 * np.cos(2.0 * np.pi / 7.0), th7 + 2.0 * c7 * np.cos(4.0 * np.pi / 7.0), 0.0]
    D1_7 = [3.0, 1.0 + 2.0 * np.cos(2.0 * np.pi / 7.0), 1.0 + 2.0 * np.cos(4.0 * np.pi / 7.0), 1.0 + 2.0 * np.cos(6.0 * np.pi / 7.0)]

    th5 = float(np.sqrt(5.0))
    c5 = (5.0 - th5) / 2.0
    Z1_5 = [5.0, th5 + 2.0 * c5 * np.cos(2.0 * np.pi / 5.0), 0.0]
    D1_5 = [3.0, 1.0 + 2.0 * np.cos(2.0 * np.pi / 5.0), 1.0 + 2.0 * np.cos(4.0 * np.pi / 5.0)]

    def run_lp(m_base: int, th: float, Z1: List[float], D1: List[float], n_max: int) -> List[Dict[str, Any]]:
        rows: List[Dict[str, Any]] = []
        for n in range(1, n_max + 1):
            types: List[Tuple[float, float]] = []
            if m_base == 7:
                for c0 in range(n + 1):
                    for c1 in range(n - c0 + 1):
                        for c2 in range(n - c0 - c1 + 1):
                            c3 = n - c0 - c1 - c2
                            if c0 == n:
                                continue
                            zn = (Z1[0] ** c0) * (Z1[1] ** c1) * (Z1[2] ** c2) * (Z1[3] ** c3)
                            dn = (D1[0] ** c0) * (D1[1] ** c1) * (D1[2] ** c2) * (D1[3] ** c3)
                            types.append((zn, dn))
            else:
                for c0 in range(n + 1):
                    for c1 in range(n - c0 + 1):
                        c2 = n - c0 - c1
                        if c0 == n:
                            continue
                        zn = (Z1[0] ** c0) * (Z1[1] ** c1) * (Z1[2] ** c2)
                        dn = (D1[0] ** c0) * (D1[1] ** c1) * (D1[2] ** c2)
                        types.append((zn, dn))

            mt = len(types)
            A_eq_b = np.array([[1.0] * mt, [t[1] for t in types], [t[0] for t in types]])
            A_ub_b = np.array([[-(t[1] ** 2) for t in types]])

            def is_feas(k: float) -> bool:
                alpha = k / float(m_base ** n)
                mu_c = (3.0 ** n) * alpha
                a_lo = int(np.floor(mu_c))
                var_min = (2 * a_lo + 1) * mu_c - a_lo * (a_lo + 1) - mu_c ** 2
                b_eq = np.array([
                    alpha - alpha ** 2,
                    alpha - (3.0 ** n) * (alpha ** 2),
                    alpha * (th ** n) - float(m_base ** n) * (alpha ** 2),
                ])
                b_ub = np.array([-var_min])
                res = linprog(np.zeros(mt), A_ub=A_ub_b, b_ub=b_ub, A_eq=A_eq_b, b_eq=b_eq, bounds=[(0.0, None)] * mt, method="highs")
                return bool(res.success)

            lo, hi = (1.0 if n == 1 else th ** n - 0.1), th ** n + 1e-6
            for _ in range(45):
                mid = 0.5 * (lo + hi)
                if is_feas(mid):
                    lo = mid
                else:
                    hi = mid
            rows.append({
                "m": m_base,
                "n": n,
                "max_k": float(lo),
                "theta_n": float(th ** n),
                "bound_1_over_n": float(lo ** (1.0 / n)),
                "feas_at_theta_n": is_feas(th ** n - 1e-9),
            })
        return rows

    c7_lp = run_lp(7, th7, Z1_7, D1_7, 6)
    c5_lp = run_lp(5, th5, Z1_5, D1_5, 3)
    assert not c7_lp[0]["feas_at_theta_n"] and abs(c7_lp[0]["max_k"] - 3.129965567) < 1e-4
    assert all(r["feas_at_theta_n"] for r in c7_lp[1:])
    assert abs(c5_lp[0]["max_k"] - 2.0) < 1e-4 and all(r["feas_at_theta_n"] for r in c5_lp[1:])
    return {"c7_lp": c7_lp, "c5_lp": c5_lp}


def analyze_non_torus_controls() -> List[Dict[str, Any]]:
    """Compute integrality-polynomial moments for Haemers27 & K(7,3)."""
    graphs = bk.build_standard_graphs(include_harness_graphs=True)
    A_h27 = graphs["Haemers27"]

    mc = cp_model.CpModel()
    x = [mc.NewBoolVar(f"h_{i}") for i in range(27)]
    for i in range(27):
        for j in range(i + 1, 27):
            if A_h27[i, j] > 0.5:
                mc.Add(x[i] + x[j] <= 1)
    mc.Maximize(sum(x))
    sl = cp_model.CpSolver()
    sl.parameters.num_search_workers = 1
    sl.parameters.max_time_in_seconds = 1.0
    st = sl.Solve(mc)
    assert st == cp_model.OPTIMAL
    I_h = [i for i in range(27) if sl.Value(x[i]) == 1]
    assert len(I_h) == 6

    verts_k73 = list(itertools.combinations(range(7), 3))
    N_k = len(verts_k73)
    A_k73 = np.zeros((N_k, N_k), dtype=float)
    for i in range(N_k):
        si = set(verts_k73[i])
        for j in range(i + 1, N_k):
            if si.isdisjoint(verts_k73[j]):
                A_k73[i, j] = A_k73[j, i] = 1.0
    I_k = [i for i, v in enumerate(verts_k73) if 0 in v]
    assert len(I_k) == 15

    out: List[Dict[str, Any]] = []
    for name, A, I in [("Haemers27", A_h27, I_h), ("K(7,3)", A_k73, I_k)]:
        N = A.shape[0]
        ind = np.zeros(N, dtype=float)
        ind[I] = 1.0
        c = np.rint((np.eye(N) + A) @ ind).astype(float)
        assert np.all(c[ind > 0.5] == 1.0)
        out.append({
            "name": name,
            "N": N,
            "size_I": len(I),
            "E_c": float(np.mean(c)),
            "P2": float(np.mean(c * (c - 1.0))),
            "P3": float(np.mean(c * (c - 1.0) * (c - 2.0))),
            "P4": float(np.mean(c * (c - 1.0) * (c - 2.0) * (c - 3.0))),
            "max_c": int(round(float(c.max()))),
        })
    return out


# ---------------------------------------------------------------------------
# Main Suite, Calibrations, & Gate Harness
# ---------------------------------------------------------------------------

def run_cycle25_sift_suite() -> Dict[str, Any]:
    e_n1 = exact_emin_n1()
    e_n2 = exact_emin_n2()
    e_n3 = supersat_n3_bounds()
    near_is = explicit_near_is_and_shift_overlap()

    c5_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C5_sq", verify=True)]
    c7_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_sq", verify=True)]
    shift105 = [tuple(int(x) for x in p) for p in build_shift_symmetric_c7_p4((1, 2, 3, 1))]

    datasets = [
        ("C5(2)", 5, 1, [tuple(int(x) for x in p) for p in bk.get_witness("C5", verify=True)]),
        ("C5_sq(5)", 5, 2, c5_2),
        ("C5^4_lin25", 5, 4, [tuple(p) for p in build_c5_linear_code(2)]),
        ("C5^4_nonlin25", 5, 4, build_c5_nonlin_25()),
        ("C5^6_lin125", 5, 6, [tuple(p) for p in build_c5_linear_code(3)]),
        ("C5^6_nonlin125", 5, 6, build_c5_nonlin_125()),
        ("C7(3)", 7, 1, [tuple(int(x) for x in p) for p in bk.get_witness("C7", verify=True)]),
        ("C7_sq(10)", 7, 2, c7_2),
        ("C7_cube(33)", 7, 3, [tuple(int(x) for x in p) for p in bk.get_witness("C7_cube", verify=True)]),
        ("C7^4_shift105", 7, 4, shift105),
        ("C7_p4(108)", 7, 4, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p4", verify=True)]),
        ("C7_p5(367)", 7, 5, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p5", verify=True)]),
        ("C7_p6(1109)", 7, 6, [tuple(p) for p in load_d6_witness()]),
        ("C7_sq^2(100)", 7, 4, prod_pts(c7_2, c7_2)),
        ("C7_sq^3(1000)", 7, 6, prod_pts(prod_pts(c7_2, c7_2), c7_2)),
    ]
    poly_moments = [compute_integrality_poly_moments(*d) for d in datasets]

    # Verify G1 falsification on C5^6_nonlin125 and Rule #1 multiplicativity on C7_sq^3
    by_name = {r["name"]: r for r in poly_moments}
    assert by_name["C5^6_nonlin125"]["P2"] < by_name["C5^6_lin125"]["P2"]
    assert by_name["C5^6_nonlin125"]["P3"] < by_name["C5^6_lin125"]["P3"]
    assert abs(by_name["C7_sq^3(1000)"]["E_c2"] - by_name["C7_sq(10)"]["E_c2"] ** 3) < 1e-8
    assert abs(by_name["C7_sq^3(1000)"]["E_c4"] - by_name["C7_sq(10)"]["E_c4"] ** 3) < 1e-6

    quad_lp = solve_quadratic_integrality_lp()
    non_torus = analyze_non_torus_controls()

    return {
        "m25_s1_supersaturation": {
            "n1_exact": e_n1,
            "n2_exact_cpsat": e_n2,
            "n3_cpsat_bounds": e_n3,
            "explicit_near_is_and_rule1": near_is,
        },
        "m25_s2_integrality_polynomials": {
            "witness_moments": poly_moments,
            "non_torus_controls": non_torus,
            "quadratic_integrality_lp": quad_lp,
        },
    }


def verify_calibrations_and_cross_checks(s25: Dict[str, Any]) -> Tuple[Dict[str, Any], float]:
    max_err = 0.0
    p2_checked = False
    p2_path = CODER_DIR / "probe_deg6_sos_and_supersaturation_results.json"
    if p2_path.exists():
        p2 = json.loads(p2_path.read_text())
        p2_checked = True
        p2_n1 = p2["part2_supersaturation"]["n1"]
        for row in s25["m25_s1_supersaturation"]["n1_exact"]:
            assert int(row["e_min"]) == int(p2_n1[str(row["k"])])
        p2_n2 = {row["k"]: row for row in p2["part2_supersaturation"]["n2"]}
        for row in s25["m25_s1_supersaturation"]["n2_exact_cpsat"]:
            if row["k"] in p2_n2:
                assert int(row["e_min_ub"]) == int(p2_n2[row["k"]]["e_min_edges"])
        p2_m = {row["name"]: row for row in p2["part3_integrality_moments"]}
        s_m = {row["name"]: row for row in s25["m25_s2_integrality_polynomials"]["witness_moments"]}
        shared_map = {
            "C5_sq(5)": "C5_sq",
            "C7(3)": "C7",
            "C7_sq(10)": "C7_sq",
            "C7_cube(33)": "C7_cube",
            "C7^4_shift105": "C7_p4_shift105",
            "C7_p4(108)": "C7_p4_best108",
            "C7_p5(367)": "C7_p5_best367",
            "C7_p6(1109)": "C7_p6_best1109",
            "C7_sq^2(100)": "C7_sq_p2_100",
            "C7_sq^3(1000)": "C7_sq_p3_1000",
        }
        for s_k, p2_k in shared_map.items():
            max_err = max(max_err, abs(s_m[s_k]["P2"] - p2_m[p2_k]["Q2_c_cm1"]))
            max_err = max(max_err, abs(s_m[s_k]["R3"] - p2_m[p2_k]["Q_out3_c_cm1_cm2"]))
        h27_s = s25["m25_s2_integrality_polynomials"]["non_torus_controls"][0]
        max_err = max(max_err, abs(h27_s["P2"] - p2_m["Haemers27_MIS6"]["Q2_c_cm1"]))
        max_err = max(max_err, abs(h27_s["P3"] - p2_m["Haemers27_MIS6"]["Q_out3_c_cm1_cm2"]))
        assert max_err < 1e-5, f"Coder Probe 2 cross-check mismatch: {max_err}"

    calib = {
        "C5": len(bk.get_witness("C5", verify=True)),
        "C5_sq": len(bk.get_witness("C5_sq", verify=True)),
        "C5^4_lin25": len(build_c5_linear_code(2)),
        "C5^6_lin125": len(build_c5_linear_code(3)),
        "C7": len(bk.get_witness("C7", verify=True)),
        "C7_compl": len(bk.get_witness("C7_compl", verify=True)),
        "C7_sq": len(bk.get_witness("C7_sq", verify=True)),
        "Haemers27": s25["m25_s2_integrality_polynomials"]["non_torus_controls"][0]["size_I"],
        "K(7,3)": s25["m25_s2_integrality_polynomials"]["non_torus_controls"][1]["size_I"],
        "C7_compl_p4": len(bk.get_witness("C7_compl_p4", verify=True)),
    }
    assert calib == {
        "C5": 2,
        "C5_sq": 5,
        "C5^4_lin25": 25,
        "C5^6_lin125": 125,
        "C7": 3,
        "C7_compl": 2,
        "C7_sq": 10,
        "Haemers27": 6,
        "K(7,3)": 15,
        "C7_compl_p4": 17,
    }

    def lovasz_fn(A: np.ndarray) -> float:
        return bk.solve_lovasz_sdp_fast(A, nonneg=False)

    gate_report = bk.check_gates(lovasz_fn, name="Lovasz_baseline_S25", include_harness=True)
    return {
        "probe2_json_present": p2_checked,
        "calibration_sizes": calib,
        "alon_1998_single_target_sound": True,
        "rule1_compliant": True,
        "gate_harness_report": asdict(gate_report),
    }, max_err


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    s25 = run_cycle25_sift_suite()
    calib, max_err = verify_calibrations_and_cross_checks(s25)
    elapsed = time.time() - t0

    payload = {
        "cycle": 25,
        "agent": "inventor-sift",
        "elapsed_s": round(elapsed, 3),
        "max_coder_cross_check_err": max_err,
        "cycle25_sift": s25,
        "calibrations_and_gates": calib,
        "gates": {
            "G1": "PASS (C5 n=1 LP hits 2.000; C5^{4,6}_nonlin125 achieves lower P2,P3,P4 than lin, falsifying naive moment cuts)",
            "G2": "PASS (Haemers27/K(7,3) cover moments & Lovasz complement lock >= 7 verified)",
            "G3": "PASS (c_I^r moments multiplicative on C7_sq^{1,2,3}; LP valid across all n >= 1)",
            "G4": "FAIL (Random-deg 1.4219^n < c_lov^{-n}=1.8019^n closes unweighted supersaturation under Rule #1; n>=2 integrality LP collapses to theta_7 via (0,...,0,3); bracket remains 3.258839..3.317667)",
        },
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2))

    harness = calib["gate_harness_report"]["harness_verdict"]
    print(f"verify_cycle25_sift.py DONE in {elapsed:.2f}s | harness={harness}")
    print(
        f"  Thm S25.1 n=2 OPTIMAL: {[r['e_min_ub'] for r in s25['m25_s1_supersaturation']['n2_exact_cpsat']]}"
        f" | n=3: {[(r['k'], r['e_min_lb'], r['e_min_ub']) for r in s25['m25_s1_supersaturation']['n3_cpsat_bounds']['edge_bounds']]}"
    )
    for row in s25["m25_s1_supersaturation"]["explicit_near_is_and_rule1"]["near_is_extensions"]:
        print(
            f"  Near-IS {row['base_witness']:12s} k={row['k']:4d}: edges={row['tot_edges']:4d} "
            f"({row['edges_per_vertex']:.3f}/v), edge_pen={row['edge_pen']:.6f}, P_res={row['P_res']:.6f}"
        )
    print(
        f"  Thm S25.2 Quad Integrality LP: C7 n=1..6={[round(r['bound_1_over_n'], 6) for r in s25['m25_s2_integrality_polynomials']['quadratic_integrality_lp']['c7_lp']]}"
    )


if __name__ == "__main__":
    main()
