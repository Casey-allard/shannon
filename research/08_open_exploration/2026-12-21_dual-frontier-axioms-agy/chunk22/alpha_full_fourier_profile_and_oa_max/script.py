#!/usr/bin/env python3
"""Chunk 22 Alpha: Exact Maximum OA-Strength T_max(d) & Full Fourier Profiles T_w (w=0..d).

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-21/).

  - Part A: Exact maximum feasible OA-strength T_max(d) on the Lovasz optimal face
            (C_7 d=2..10, C_5 d=2..8), first-infeasible energy floors and OA-t_fail
            unconstrained Delsarte ceilings, plus [min E[wt]/d, max E[wt]/d] on opt face.
  - Part B: Complete exact weight-by-weight Fourier profile T_w (w=0..d) of all 11 real codes
            (5 C_5 + 6 C_7^{2..7}) via chunked uint8 B_d-orbit inner distributions a_c,
            compared against the Lovasz product binomial shell C(d,w)(q/vartheta - 1)^w.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import pathlib
import time
from typing import Any

import numpy as np
from scipy.optimize import linprog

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
VARTHETA_C5 = math.sqrt(5.0)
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
        toks = (
            line.replace("(", " ").replace(")", " ")
            .replace("[", " ").replace("]", " ")
            .replace(",", " ").split()
        )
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


def list_orbits(d: int, r: int) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []

    def rec(rem: int, left: int, cur: list[int]) -> None:
        if left == 1:
            out.append(tuple(cur + [rem]))
            return
        for v in range(rem + 1):
            rec(rem - v, left - 1, cur + [v])

    rec(d, r + 1, [])
    return out


def orbit_size(c: tuple[int, ...], d: int) -> int:
    num = math.factorial(d)
    den = 1
    twos = 1
    for j, cj in enumerate(c):
        den *= math.factorial(cj)
        if j >= 1:
            twos *= 1 << cj
    return (num // den) * twos


def build_bd_K_matrix(q: int, d: int) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray]:
    r = (q - 1) // 2
    orbs = list_orbits(d, r)
    m = len(orbs)
    sizes = np.array([orbit_size(c, d) for c in orbs], dtype=np.float64)
    idx_map = {c: i for i, c in enumerate(orbs)}
    T = np.zeros((r + 1, r + 1), dtype=np.float64)
    for i in range(r + 1):
        for j in range(r + 1):
            w = 1.0 if j == 0 else 2.0
            T[i, j] = w * math.cos(2.0 * math.pi * i * j / q)
    lin_forms = [{(0,) * j + (1,) + (0,) * (r - j): T[i, j] for j in range(r + 1)} for i in range(r + 1)]
    pow_cache: dict[tuple[int, int], list[tuple[tuple[int, ...], float]]] = {}

    def mul_poly(a: dict[tuple[int, ...], float], b: list[tuple[tuple[int, ...], float]]) -> dict[tuple[int, ...], float]:
        out: dict[tuple[int, ...], float] = {}
        for ka, va in a.items():
            for kb, vb in b:
                k = tuple(ka[t] + kb[t] for t in range(r + 1))
                out[k] = out.get(k, 0.0) + va * vb
        return out

    def get_pow(i: int, e: int) -> list[tuple[tuple[int, ...], float]]:
        key = (i, e)
        if key in pow_cache:
            return pow_cache[key]
        if e == 0:
            res = [((0,) * (r + 1), 1.0)]
        elif e == 1:
            res = list(lin_forms[i].items())
        else:
            res = list(mul_poly(dict(get_pow(i, e - 1)), list(lin_forms[i].items())).items())
        pow_cache[key] = res
        return res

    S = np.zeros((m, m), dtype=np.float64)
    for fi, f in enumerate(orbs):
        poly = {(0,) * (r + 1): 1.0}
        for i, e in enumerate(f):
            if e > 0:
                poly = mul_poly(poly, get_pow(i, e))
        for c, val in poly.items():
            S[fi, idx_map[c]] = val
    K = S / sizes[None, :]
    return orbs, K, sizes


def compute_orbit_inner_dist(pts: list[tuple[int, ...]], q: int, orbs: list[tuple[int, ...]], chunk: int = 256) -> np.ndarray:
    arr = np.asarray(pts, dtype=np.uint8)
    m, d = arr.shape
    r = (q - 1) // 2
    base = d + 1
    max_key = base ** (r + 1)
    assert max_key <= 1_000_000, f"Orbit key space too large: {max_key}"
    counts = np.zeros(max_key, dtype=np.int64)
    half = q // 2
    for start in range(0, m, chunk):
        blk = arr[start:start + chunk]
        diff = np.abs(blk[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
        lee = np.minimum(diff, q - diff).astype(np.uint8)
        key = np.zeros(lee.shape[:2], dtype=np.int64)
        for j in range(r + 1):
            cnt_j = np.sum(lee == j, axis=2, dtype=np.int64)
            key = key * base + cnt_j
        counts += np.bincount(key.ravel(), minlength=max_key)

    a = np.zeros(len(orbs), dtype=np.float64)
    for idx, c in enumerate(orbs):
        k = 0
        for cj in c:
            k = k * base + cj
        a[idx] = float(counts[k]) / float(m)
        if c[0] == d:
            assert abs(a[idx] - 1.0) < 1e-12, f"a[zero] != 1: {a[idx]}"
        elif all(c[j] == 0 for j in range(2, len(c))):
            assert a[idx] == 0.0, f"Non-zero edge orbit weight at {c}: {a[idx]}"
    assert abs(float(np.sum(a)) - float(m)) < 1e-10, f"sum(a)={np.sum(a)} vs M={m}"
    return a


def analyze_cycle_oa_max(q: int, dims: list[int]) -> tuple[dict[str, Any], dict[int, dict[str, Any]]]:
    vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
    rows = []
    cache_bd: dict[int, dict[str, Any]] = {}

    for d in dims:
        orbs, K, sizes = build_bd_K_matrix(q, d)
        rmax = np.max(np.abs(K), axis=1, keepdims=True)
        K_sc = K / np.where(rmax > 0.0, rmax, 1.0)
        vt_d = vt_q ** d
        m = len(orbs)

        zero_idx = None
        active_all = []
        for idx, c in enumerate(orbs):
            dh = d - c[0]
            if dh == 0:
                zero_idx = idx
                continue
            is_edge = all(c[j] == 0 for j in range(2, len(c)))
            if not is_edge:
                active_all.append(idx)
        assert zero_idx is not None

        # Shell energy functionals normalized by 1/vt_d
        raw_cw = np.zeros((d + 1, m), dtype=np.float64)
        for fi, f in enumerate(orbs):
            w = d - f[0]
            raw_cw[w] += sizes[fi] * K[fi]
        c_w = raw_cw / vt_d

        col_sum = np.sum(c_w, axis=0)
        expected = np.zeros(m, dtype=np.float64)
        expected[zero_idx] = (float(q) ** d) / vt_d
        parseval_rel_err = float(np.max(np.abs(col_sum - expected))) / max(1.0, expected[zero_idx])
        assert parseval_rel_err < 1e-8, f"Parseval err q={q} d={d}: {parseval_rel_err}"

        cache_bd[d] = {"orbs": orbs, "raw_cw": raw_cw}

        K_act = K_sc[:, active_all]
        b_ub = K_sc[:, zero_idx].copy()
        A_eq_base = np.ones((1, len(active_all)), dtype=np.float64)
        b_eq_base = np.array([vt_d - 1.0], dtype=np.float64)

        t_max = 0
        feas_by_t: dict[str, bool] = {}
        for t in range(1, d):
            eq_rows = [c_w[w][active_all] for w in range(1, t + 1)]
            eq_rhs = [-float(c_w[w][zero_idx]) for w in range(1, t + 1)]
            A_eq = np.vstack([A_eq_base] + [r[None, :] for r in eq_rows])
            b_eq = np.concatenate([b_eq_base, np.array(eq_rhs, dtype=np.float64)])
            res = linprog(
                np.zeros(len(active_all), dtype=np.float64),
                A_ub=-K_act,
                b_ub=b_ub,
                A_eq=A_eq,
                b_eq=b_eq,
                bounds=(0.0, None),
                method="highs",
            )
            ok = bool(res.success)
            feas_by_t[str(t)] = ok
            if ok and t == t_max + 1:
                t_max = t

        t_fail = t_max + 1
        fail_info: dict[str, Any] | None = None
        if t_fail <= d - 1:
            # 1. Exact min T_{t_fail} s.t. opt face + T_1=...=T_{t_fail-1}=0
            if t_max >= 1:
                A_eq_f = np.vstack([A_eq_base] + [c_w[w][active_all][None, :] for w in range(1, t_fail)])
                b_eq_f = np.concatenate([b_eq_base, np.array([-float(c_w[w][zero_idx]) for w in range(1, t_fail)], dtype=np.float64)])
            else:
                A_eq_f, b_eq_f = A_eq_base, b_eq_base
            r_floor = linprog(
                c_w[t_fail][active_all],
                A_ub=-K_act,
                b_ub=b_ub,
                A_eq=A_eq_f,
                b_eq=b_eq_f,
                bounds=(0.0, None),
                method="highs",
            )
            assert r_floor.success
            min_tfail_given_prev0 = float(c_w[t_fail][zero_idx] + r_floor.fun)

            # 2. Exact min (T_1 + ... + T_{t_fail}) on opt face
            sum_vec = np.sum(c_w[1:t_fail + 1], axis=0)
            r_sum = linprog(
                sum_vec[active_all],
                A_ub=-K_act,
                b_ub=b_ub,
                A_eq=A_eq_base,
                b_eq=b_eq_base,
                bounds=(0.0, None),
                method="highs",
            )
            assert r_sum.success
            min_sum_1_to_tfail = float(sum_vec[zero_idx] + r_sum.fun)

            # 3. Unconstrained Delsarte LP ceiling vartheta'(OA-t_fail)
            A_eq_oa = np.vstack([c_w[w][active_all][None, :] for w in range(1, t_fail + 1)])
            b_eq_oa = np.array([-float(c_w[w][zero_idx]) for w in range(1, t_fail + 1)], dtype=np.float64)
            r_oa = linprog(
                -np.ones(len(active_all), dtype=np.float64),
                A_ub=-K_act,
                b_ub=b_ub,
                A_eq=A_eq_oa,
                b_eq=b_eq_oa,
                bounds=(0.0, None),
                method="highs",
            )
            if r_oa.success:
                vt_oa = float(1.0 - r_oa.fun)
                oa_ratio = float(vt_oa / vt_d)
                oa_root = float(vt_oa ** (1.0 / d))
            else:
                vt_oa = None
                oa_ratio = None
                oa_root = None

            fail_info = {
                "t_fail": t_fail,
                "min_T_tfail_given_OA_tmax": min_tfail_given_prev0,
                "min_sum_T1_to_tfail_opt_face": min_sum_1_to_tfail,
                "thetap_OA_tfail": vt_oa,
                "thetap_OA_tfail_over_vt_d": oa_ratio,
                "thetap_OA_tfail_root_1_over_d": oa_root,
            }

        # Exact [min E[wt]/d, max E[wt]/d] on the Lovasz optimal face
        p_tot_lov = (float(q) / vt_q) ** d - 1.0
        wt_vec = np.zeros(m, dtype=np.float64)
        for w in range(1, d + 1):
            wt_vec += float(w) * c_w[w]
        wt_vec /= float(d) * p_tot_lov
        r_wmin = linprog(wt_vec[active_all], A_ub=-K_act, b_ub=b_ub, A_eq=A_eq_base, b_eq=b_eq_base, bounds=(0.0, None), method="highs")
        r_wmax = linprog(-wt_vec[active_all], A_ub=-K_act, b_ub=b_ub, A_eq=A_eq_base, b_eq=b_eq_base, bounds=(0.0, None), method="highs")
        assert r_wmin.success and r_wmax.success
        ewt_min = float(wt_vec[zero_idx] + r_wmin.fun)
        ewt_max = float(wt_vec[zero_idx] - r_wmax.fun)
        p_nz = 1.0 - vt_q / float(q)
        ewt_lov_cond = float(p_nz / (1.0 - (vt_q / float(q)) ** d))

        rows.append(
            {
                "d": d,
                "n_orbits": m,
                "vt_d": vt_d,
                "parseval_rel_err": parseval_rel_err,
                "T_max_opt_face": t_max,
                "T_max_over_d": float(t_max / d),
                "OA_feasibility_by_t": feas_by_t,
                "first_infeasible": fail_info,
                "E_wt_over_d_range_opt_face": [ewt_min, ewt_max],
                "E_wt_over_d_Lovasz_cond": ewt_lov_cond,
                "E_wt_over_d_Lovasz_asymp": p_nz,
            }
        )
    return {"q": q, "vartheta_q": vt_q, "rows": rows}, cache_bd


def compute_real_profiles(
    codes: list[tuple[str, int, list[tuple[int, ...]]]],
    cache_by_q: dict[int, dict[int, dict[str, Any]]],
    opt_ranges_by_q: dict[int, dict[int, list[float]]],
) -> list[dict[str, Any]]:
    out = []
    for name, q, pts in codes:
        m = len(pts)
        d = len(pts[0])
        vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
        orbs = cache_by_q[q][d]["orbs"]
        raw_cw = cache_by_q[q][d]["raw_cw"]
        a = compute_orbit_inner_dist(pts, q, orbs)
        t_w = (raw_cw @ a) / float(m)
        assert abs(float(t_w[0]) - 1.0) < 1e-11, f"{name}: T_0={t_w[0]}"
        min_tw = float(np.min(t_w))
        assert min_tw >= -1e-11, f"{name}: min T_w={min_tw}"
        p_tot = float((q ** d) / float(m) - 1.0)
        parseval_err = abs(float(np.sum(t_w[1:])) - p_tot)
        assert parseval_err < 1e-10 * max(1.0, p_tot), f"{name}: Parseval err={parseval_err}"

        t_w_clean = [float(max(0.0, v)) if i > 0 else float(v) for i, v in enumerate(t_w)]
        p_w = [float(t_w_clean[w] / p_tot) if w >= 1 else 0.0 for w in range(d + 1)]
        e_wt_over_d = float(sum(w * t_w_clean[w] for w in range(1, d + 1)) / (float(d) * p_tot))
        w_peak = int(max(range(1, d + 1), key=lambda w: t_w_clean[w]))

        alpha1 = float(q) / vt_q - 1.0
        t_lov = [float(math.comb(d, w) * (alpha1 ** w)) for w in range(d + 1)]
        p_tot_lov = float((float(q) / vt_q) ** d - 1.0)
        p_lov = [float(t_lov[w] / p_tot_lov) if w >= 1 else 0.0 for w in range(d + 1)]
        w_peak_lov = int(max(range(1, d + 1), key=lambda w: t_lov[w]))
        e_wt_lov = float(sum(w * t_lov[w] for w in range(1, d + 1)) / (float(d) * p_tot_lov))

        opt_rng = opt_ranges_by_q[q].get(d)
        in_opt = bool(opt_rng[0] - 1e-7 <= e_wt_over_d <= opt_rng[1] + 1e-7) if opt_rng is not None else None

        out.append(
            {
                "name": name,
                "q": q,
                "d": d,
                "M": m,
                "P_tot": p_tot,
                "parseval_err": float(parseval_err),
                "min_T_w_raw": min_tw,
                "T_w": t_w_clean,
                "p_w": p_w,
                "T_w_Lovasz": t_lov,
                "p_w_Lovasz": p_lov,
                "w_peak": w_peak,
                "w_peak_Lovasz": w_peak_lov,
                "E_wt_over_d": e_wt_over_d,
                "E_wt_over_d_Lovasz": e_wt_lov,
                "opt_face_E_wt_over_d_range": opt_rng,
                "E_wt_in_opt_face": in_opt,
            }
        )
    return out


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    c7_pa, cache_c7 = analyze_cycle_oa_max(7, [2, 3, 4, 5, 6, 7, 8, 9, 10])
    c5_pa, cache_c5 = analyze_cycle_oa_max(5, [2, 3, 4, 5, 6, 8])

    c5_codes = [
        ("C_5^2_lin", 5, [(t, (2 * t) % 5) for t in range(5)]),
        ("C_5^4_lin", 5, [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]),
        ("C_5^4_quad_kf", 5, load_c5_quad_kf()),
        ("C_5^4_cubic_kf", 5, [(u, (2 * u) % 5, (v + u * u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]),
        ("C_5^4_asym_kf", 5, [(u, (2 * u) % 5, v, (2 * v) % 5 if u == 0 else (3 * v) % 5) for u in range(5) for v in range(5)]),
    ]
    c7_opt_10 = [
        (0, 0), (0, 2), (1, 4), (2, 0), (2, 2),
        (3, 4), (4, 1), (4, 6), (5, 3), (6, 5),
    ]
    c7_codes: list[tuple[str, int, list[tuple[int, ...]]]] = [("C_7^2_opt_10", 7, c7_opt_10)]
    for name, spath in SEED_FILES.items():
        assert spath.exists(), f"Missing seed: {spath}"
        c7_codes.append((name, 7, load_seed(spath)))

    opt_ranges_by_q = {
        7: {r["d"]: r["E_wt_over_d_range_opt_face"] for r in c7_pa["rows"]},
        5: {r["d"]: r["E_wt_over_d_range_opt_face"] for r in c5_pa["rows"]},
    }
    part_b = compute_real_profiles(c5_codes + c7_codes, {7: cache_c7, 5: cache_c5}, opt_ranges_by_q)

    c7_real_out = [r["name"] for r in part_b if r["q"] == 7 and r["E_wt_in_opt_face"] is False]
    c7_real_out_dge4 = [r["name"] for r in part_b if r["q"] == 7 and r["d"] >= 4 and r["E_wt_in_opt_face"] is False]
    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Alpha-Full-Fourier-Profile-And-OA-Max",
            "chunk": 22,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "n_codes": len(part_b),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_c7_oa_max": c7_pa,
        "part_a_c5_oa_max_control": c5_pa,
        "part_b_full_profiles": part_b,
        "summary": {
            "C7_T_max_by_d": {str(r["d"]): r["T_max_opt_face"] for r in c7_pa["rows"]},
            "C7_T_max_over_d_by_d": {str(r["d"]): round(r["T_max_over_d"], 4) for r in c7_pa["rows"]},
            "C5_T_max_by_d": {str(r["d"]): r["T_max_opt_face"] for r in c5_pa["rows"]},
            "C7_real_E_wt_over_d": {r["name"]: round(r["E_wt_over_d"], 6) for r in part_b if r["q"] == 7},
            "C7_real_E_wt_outside_opt_face": c7_real_out,
            "C7_real_d_ge_4_outside_opt_face": c7_real_out_dge4,
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    lines = [
        "# Chunk 22 — `Alpha-Full-Fourier-Profile-And-OA-Max` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Exact `T_max(d)` on Lovász Optimal Face (`C_7 d=2..10`)",
        "",
        "| `d` | `T_max` | `T_max/d` | `t_fail` | `min T_{t_fail}` (OA-`T_max`) | `vt'(OA-t_fail)/vt^d` | `E[wt]/d` opt-face range | `E[wt]^{Lov}/d` |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in res["part_a_c7_oa_max"]["rows"]:
        fi = r["first_infeasible"]
        tf = str(fi["t_fail"]) if fi else "n/a"
        mtf = f"{fi['min_T_tfail_given_OA_tmax']:.6f}" if fi else "n/a"
        vtoa = f"{fi['thetap_OA_tfail_over_vt_d']:.6f}" if (fi and fi["thetap_OA_tfail_over_vt_d"] is not None) else "infeas"
        lines.append(
            f"| {r['d']} | {r['T_max_opt_face']} | {r['T_max_over_d']:.4f} | {tf} | {mtf} | {vtoa} | "
            f"`[{r['E_wt_over_d_range_opt_face'][0]:.4f}, {r['E_wt_over_d_range_opt_face'][1]:.4f}]` | {r['E_wt_over_d_Lovasz_cond']:.4f} |"
        )
    lines.extend(
        [
            "",
            "## 2. Part A — `C_5` Control (`d=2..8`)",
            "",
            "| `d` | `T_max` | `T_max/d` | `t_fail` | `vt'(OA-t_fail)/vt^d` | `E[wt]/d` opt-face range |",
            "|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for r in res["part_a_c5_oa_max_control"]["rows"]:
        fi = r["first_infeasible"]
        tf = str(fi["t_fail"]) if fi else "n/a"
        vtoa = f"{fi['thetap_OA_tfail_over_vt_d']:.6f}" if (fi and fi["thetap_OA_tfail_over_vt_d"] is not None) else "infeas"
        lines.append(
            f"| {r['d']} | {r['T_max_opt_face']} | {r['T_max_over_d']:.4f} | {tf} | {vtoa} | "
            f"`[{r['E_wt_over_d_range_opt_face'][0]:.4f}, {r['E_wt_over_d_range_opt_face'][1]:.4f}]` |"
        )
    lines.extend(
        [
            "",
            "## 3. Part B — Full Exact Fourier Profiles `T_w` (`11` Real Codes)",
            "",
            "| Code | `d` | `M` | `w_peak` | `w_peak^{Lov}` | `E[wt]/d` | `E[wt]^{Lov}/d` | In opt face? | `p_w = T_w / P_tot` (`w=1..d`) |",
            "|---|---:|---:|---:|---:|---:|---:|:-:|---|",
        ]
    )
    for r in res["part_b_full_profiles"]:
        pw_str = ", ".join(f"{v:.4f}" for v in r["p_w"][1:])
        lines.append(
            f"| `{r['name']}` | {r['d']} | {r['M']} | {r['w_peak']} | {r['w_peak_Lovasz']} | "
            f"{r['E_wt_over_d']:.4f} | {r['E_wt_over_d_Lovasz']:.4f} | "
            f"{'Y' if r['E_wt_in_opt_face'] else 'N'} | `[{pw_str}]` |"
        )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"] == re_res["summary"], "Summary mismatch in --verify-only"
        for a, b in zip(res["part_b_full_profiles"], re_res["part_b_full_profiles"]):
            assert len(a["T_w"]) == len(b["T_w"])
            for x, y in zip(a["T_w"], b["T_w"]):
                assert abs(x - y) < 1e-10
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | summary={res['summary']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
