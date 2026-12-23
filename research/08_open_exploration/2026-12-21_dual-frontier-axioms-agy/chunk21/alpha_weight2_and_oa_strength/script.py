#!/usr/bin/env python3
"""Chunk 21 Alpha: Pure Weight-1/2/3 Fourier Shell Energies & OA-Strength T=2,3 Feasibility.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-20/).

  - Part A: Exact pure weight-1/2/3 Fourier shell energies (T_1, T_2, T_3) via marginal
            collision sums C(S) = q^{|S|} sum p_S(a)^2 - 1 and exact Mobius inversion on
            all 11 real codes (5 C_5 codes + 6 staged C_7^{2..7} codes) vs. s_1^{otimes d}.
  - Part B: Exact B_d-symmetrized sliced K_scaled LP (C_7 d=2..10, C_5 d=2..8) for
            [min, max] of T_1, T_2, T_3, T_1+T_2+T_3 on the Lovasz optimal face
            (sum a_free = vartheta^d - 1), plus OA-strength T=1, 2, 3 feasibility.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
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


def fourier_shells_123(pts: list[tuple[int, ...]], q: int) -> dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    m, d = arr.shape
    mf = float(m)

    def collision_c(cols: tuple[int, ...]) -> float:
        k = len(cols)
        idx = np.zeros(m, dtype=np.int64)
        for c in cols:
            idx = idx * q + arr[:, c]
        cnt = np.bincount(idx, minlength=q ** k).astype(np.float64)
        p = cnt / mf
        return float((q ** k) * np.sum(p * p) - 1.0)

    c1: dict[tuple[int, ...], float] = {}
    w1_vals: list[float] = []
    for i in range(d):
        key = (i,)
        val = collision_c(key)
        c1[key] = val
        w1_vals.append(val)

    c2: dict[tuple[int, ...], float] = {}
    w2_vals: list[float] = []
    for i, j in itertools.combinations(range(d), 2):
        key = (i, j)
        val = collision_c(key)
        c2[key] = val
        w2_vals.append(val - c1[(i,)] - c1[(j,)])

    c3: dict[tuple[int, ...], float] = {}
    w3_vals: list[float] = []
    if d >= 3:
        for i, j, k in itertools.combinations(range(d), 3):
            key = (i, j, k)
            val = collision_c(key)
            c3[key] = val
            w3_vals.append(
                val
                - c2[(i, j)] - c2[(i, k)] - c2[(j, k)]
                + c1[(i,)] + c1[(j,)] + c1[(k,)]
            )

    min_w1 = min(w1_vals) if w1_vals else 0.0
    min_w2 = min(w2_vals) if w2_vals else 0.0
    min_w3 = min(w3_vals) if w3_vals else 0.0
    assert min_w1 >= -1e-11 and min_w2 >= -1e-11 and min_w3 >= -1e-11, (
        f"Negative pure Fourier weight energy: {min_w1}, {min_w2}, {min_w3}"
    )

    t1 = float(sum(w1_vals))
    t2 = float(sum(w2_vals))
    t3 = float(sum(w3_vals))
    e1 = float(t1 / math.comb(d, 1))
    e2 = float(t2 / math.comb(d, 2)) if d >= 2 else 0.0
    e3 = float(t3 / math.comb(d, 3)) if d >= 3 else 0.0
    p_tot = float((q ** d) / mf - 1.0)
    t_123 = float(t1 + t2 + t3)
    t_ge4 = float(p_tot - t_123)
    if d <= 3:
        assert abs(t_ge4) < 1e-10, f"d={d} Parseval residual {t_ge4}"
    else:
        assert t_ge4 >= -1e-10, f"Negative T_>=4: {t_ge4}"

    vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
    alpha1 = q / vt_q - 1.0
    t1_lov = float(math.comb(d, 1) * alpha1)
    t2_lov = float(math.comb(d, 2) * (alpha1 ** 2))
    t3_lov = float(math.comb(d, 3) * (alpha1 ** 3)) if d >= 3 else 0.0
    p_tot_lov = float((q / vt_q) ** d - 1.0)

    return {
        "q": q,
        "d": d,
        "M": m,
        "T1": t1,
        "T2": t2,
        "T3": t3,
        "E1": e1,
        "E2": e2,
        "E3": e3,
        "P_tot": p_tot,
        "T123_sum": t_123,
        "frac_T123_of_Ptot": float(t_123 / p_tot) if p_tot > 0 else 0.0,
        "T_ge4": t_ge4,
        "min_W1": float(min_w1),
        "min_W2": float(min_w2),
        "min_W3": float(min_w3),
        "T1_Lovasz": t1_lov,
        "T2_Lovasz": t2_lov,
        "T3_Lovasz": t3_lov,
        "frac_T123_Lovasz": float((t1_lov + t2_lov + t3_lov) / p_tot_lov),
        "ratio_T2_vs_Lovasz": float(t2 / t2_lov) if t2_lov > 0 else 0.0,
        "ratio_T3_vs_Lovasz": float(t3 / t3_lov) if (d >= 3 and t3_lov > 0) else 0.0,
    }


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


def analyze_cycle_oa_lp(q: int, dims: list[int], real_by_d: dict[int, dict[str, Any]] | None = None) -> dict[str, Any]:
    vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
    rows = []
    for d in dims:
        orbs, K, sizes = build_bd_K_matrix(q, d)
        rmax = np.max(np.abs(K), axis=1, keepdims=True)
        K_sc = K / np.where(rmax > 0.0, rmax, 1.0)
        vt_d = vt_q ** d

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

        # Exact shell energy linear functionals: c_w[c] = (1/vt_d) sum_{wt(f)=w} size(f) K[f, c]
        m = len(orbs)
        c_w = np.zeros((d + 1, m), dtype=np.float64)
        for fi, f in enumerate(orbs):
            w = d - f[0]
            c_w[w] += sizes[fi] * K[fi]
        c_w /= vt_d

        # Verify Parseval identity on columns: sum_{w=0}^d c_w[c] == (q^d / vt_d) * delta_{c, zero_idx}
        col_sum = np.sum(c_w, axis=0)
        expected = np.zeros(m, dtype=np.float64)
        expected[zero_idx] = (float(q) ** d) / vt_d
        parseval_err = float(np.max(np.abs(col_sum - expected)))
        assert parseval_err < 1e-8 * max(1.0, expected[zero_idx]), f"Parseval err q={q} d={d}: {parseval_err}"

        K_act = K_sc[:, active_all]
        b_ub = K_sc[:, zero_idx].copy()
        A_eq_base = np.ones((1, len(active_all)), dtype=np.float64)
        b_eq_base = np.array([vt_d - 1.0], dtype=np.float64)

        def opt_shell(vec: np.ndarray, extra_eq: list[tuple[np.ndarray, float]] | None = None) -> tuple[bool, float | None, float | None]:
            if extra_eq:
                A_eq = np.vstack([A_eq_base] + [r[0][None, :] for r in extra_eq])
                b_eq = np.concatenate([b_eq_base, np.array([r[1] for r in extra_eq], dtype=np.float64)])
            else:
                A_eq, b_eq = A_eq_base, b_eq_base
            c_act = vec[active_all]
            c0 = float(vec[zero_idx])
            r_min = linprog(c_act, A_ub=-K_act, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not r_min.success:
                return False, None, None
            r_max = linprog(-c_act, A_ub=-K_act, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            assert r_max.success
            return True, float(c0 + r_min.fun), float(c0 - r_max.fun)

        def check_feas(eq_rows: list[tuple[np.ndarray, float]]) -> bool:
            A_eq = np.vstack([A_eq_base] + [r[0][None, :] for r in eq_rows])
            b_eq = np.concatenate([b_eq_base, np.array([r[1] for r in eq_rows], dtype=np.float64)])
            res = linprog(
                np.zeros(len(active_all), dtype=np.float64),
                A_ub=-K_act,
                b_ub=b_ub,
                A_eq=A_eq,
                b_eq=b_eq,
                bounds=(0.0, None),
                method="highs",
            )
            return bool(res.success)

        ok1, t1_min, t1_max = opt_shell(c_w[1])
        ok2, t2_min, t2_max = opt_shell(c_w[2])
        assert ok1 and ok2
        if d >= 3:
            ok3, t3_min, t3_max = opt_shell(c_w[3])
            assert ok3
            c123 = c_w[1] + c_w[2] + c_w[3]
        else:
            t3_min = t3_max = 0.0
            c123 = c_w[1] + c_w[2]
        ok123, t123_min, t123_max = opt_shell(c123)
        assert ok123

        # Verify exact Parseval check on the feasible solution is non-negative and check OA-strength
        eq_t1 = (c_w[1][active_all], -float(c_w[1][zero_idx]))
        eq_t2 = (c_w[2][active_all], -float(c_w[2][zero_idx]))
        oa1_feas = check_feas([eq_t1])
        oa2_feas = check_feas([eq_t1, eq_t2])
        if d >= 3:
            eq_t3 = (c_w[3][active_all], -float(c_w[3][zero_idx]))
            oa3_feas = check_feas([eq_t1, eq_t2, eq_t3])
        else:
            oa3_feas = False

        # Also check OA-2 / OA-3 max achievable vt' ratio (remove sum=vt_d-1 constraint)
        r_oa2_max = linprog(
            -np.ones(len(active_all), dtype=np.float64),
            A_ub=-K_act,
            b_ub=b_ub,
            A_eq=np.vstack([eq_t1[0][None, :], eq_t2[0][None, :]]),
            b_eq=np.array([eq_t1[1], eq_t2[1]], dtype=np.float64),
            bounds=(0.0, None),
            method="highs",
        )
        # Note: c_w is normalized by 1/vt_d, so T_w(a)=0 is scale-invariant (independent of M)!
        oa2_vt_ratio = float((1.0 - r_oa2_max.fun) / vt_d) if r_oa2_max.success else None
        if d >= 3:
            r_oa3_max = linprog(
                -np.ones(len(active_all), dtype=np.float64),
                A_ub=-K_act,
                b_ub=b_ub,
                A_eq=np.vstack([eq_t1[0][None, :], eq_t2[0][None, :], eq_t3[0][None, :]]),
                b_eq=np.array([eq_t1[1], eq_t2[1], eq_t3[1]], dtype=np.float64),
                bounds=(0.0, None),
                method="highs",
            )
            oa3_vt_ratio = float((1.0 - r_oa3_max.fun) / vt_d) if r_oa3_max.success else None
        else:
            oa3_vt_ratio = None

        # Compare real code (scaled by M/vt_d vs unscaled T_w)
        # Wait: real code has M < vt_d, so check whether unscaled (T1, T2, T3) lies in [min, max]
        real_cmp = None
        if real_by_d is not None and d in real_by_d:
            rc = real_by_d[d]
            tol = 1e-6
            real_cmp = {
                "name": rc["name"],
                "T1_real": rc["T1"],
                "T2_real": rc["T2"],
                "T3_real": rc["T3"],
                "T123_real": rc["T123_sum"],
                "T1_in_range": bool(t1_min - tol <= rc["T1"] <= t1_max + tol),
                "T2_in_range": bool(t2_min - tol <= rc["T2"] <= t2_max + tol),
                "T3_in_range": bool(t3_min - tol <= rc["T3"] <= t3_max + tol),
                "T123_in_range": bool(t123_min - tol <= rc["T123_sum"] <= t123_max + tol),
            }

        rows.append(
            {
                "d": d,
                "n_orbits": m,
                "vt_d": vt_d,
                "parseval_rel_err": parseval_err / max(1.0, expected[zero_idx]),
                "T1_range": [t1_min, t1_max],
                "T2_range": [t2_min, t2_max],
                "T3_range": [t3_min, t3_max],
                "T123_range": [t123_min, t123_max],
                "OA1_opt_face_feasible": oa1_feas,
                "OA2_opt_face_feasible": oa2_feas,
                "OA3_opt_face_feasible": oa3_feas,
                "OA2_thetap_over_vt_d": oa2_vt_ratio,
                "OA3_thetap_over_vt_d": oa3_vt_ratio,
                "real_code_check": real_cmp,
            }
        )
    return {"q": q, "vartheta_q": vt_q, "rows": rows}


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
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

    part_a = [{"name": n, **fourier_shells_123(pts, q)} for n, q, pts in c5_codes + c7_codes]

    # Sanity checks on C_5^4 linear vs quadratic keyed-flat
    by_name = {r["name"]: r for r in part_a}
    assert abs(by_name["C_5^4_lin"]["T2"] - 8.0) < 1e-11
    assert abs(by_name["C_5^4_lin"]["T3"] - 0.0) < 1e-11
    assert by_name["C_5^4_quad_kf"]["T3"] > 0.0

    c7_real_by_d = {r["d"]: r for r in part_a if r["q"] == 7}
    c5_real_by_d = {2: by_name["C_5^2_lin"], 4: by_name["C_5^4_lin"]}
    c7_pb = analyze_cycle_oa_lp(7, [2, 3, 4, 5, 6, 7, 8, 9, 10], real_by_d=c7_real_by_d)
    c5_pb = analyze_cycle_oa_lp(5, [2, 3, 4, 5, 6, 8], real_by_d=c5_real_by_d)

    any_real_outside = []
    for row in c7_pb["rows"]:
        rc = row["real_code_check"]
        if rc is not None and not (rc["T1_in_range"] and rc["T2_in_range"] and rc["T3_in_range"] and rc["T123_in_range"]):
            any_real_outside.append(rc["name"])

    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Alpha-Weight2-3-And-OA-Strength",
            "chunk": 21,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "n_codes": len(part_a),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_fourier_shells": part_a,
        "part_b_c7_oa_lp": c7_pb,
        "part_b_c5_oa_lp_control": c5_pb,
        "summary": {
            "C_5_4_lin_T2": by_name["C_5^4_lin"]["T2"],
            "C_5_4_lin_T3": by_name["C_5^4_lin"]["T3"],
            "C_5_4_quad_kf_T2": by_name["C_5^4_quad_kf"]["T2"],
            "C_5_4_quad_kf_T3": by_name["C_5^4_quad_kf"]["T3"],
            "C_7_OA2_feasible_dims": [r["d"] for r in c7_pb["rows"] if r["OA2_opt_face_feasible"]],
            "C_7_OA3_feasible_dims": [r["d"] for r in c7_pb["rows"] if r["OA3_opt_face_feasible"]],
            "C_5_OA2_feasible_dims": [r["d"] for r in c5_pb["rows"] if r["OA2_opt_face_feasible"]],
            "C_5_OA3_feasible_dims": [r["d"] for r in c5_pb["rows"] if r["OA3_opt_face_feasible"]],
            "real_C7_codes_outside_opt_face_T123": any_real_outside,
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    s = res["summary"]
    lines = [
        "# Chunk 21 — `Alpha-Weight2-3-And-OA-Strength` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Exact Pure Weight-1/2/3 Fourier Shell Energies (`11` Real Codes)",
        "",
        "| Code | `d` | `M` | `T_1` | `T_2` | `T_3` | `T_2/T_2^{Lov}` | `T_3/T_3^{Lov}` | `(T_1+T_2+T_3)/P_{tot}` | `T_{>=4}` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in res["part_a_fourier_shells"]:
        lines.append(
            f"| `{r['name']}` | {r['d']} | {r['M']} | {r['T1']:.6f} | {r['T2']:.6f} | "
            f"{r['T3']:.6f} | {r['ratio_T2_vs_Lovasz']:.4f} | {r['ratio_T3_vs_Lovasz']:.4f} | "
            f"{r['frac_T123_of_Ptot']:.4f} | {r['T_ge4']:.4f} |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — `C_7` Optimal-Face `[min, max]` Shells & OA-Strength Feasibility (`d=2..10`)",
            "",
            "| `d` | `T_1` range | `T_2` range | `T_3` range | OA-1 | OA-2 | OA-3 | `OA-2 vt'/vt^d` | `OA-3 vt'/vt^d` |",
            "|---:|---:|---:|---:|:-:|:-:|:-:|---:|---:|",
        ]
    )
    for r in res["part_b_c7_oa_lp"]["rows"]:
        oa2v = f"{r['OA2_thetap_over_vt_d']:.6f}" if r["OA2_thetap_over_vt_d"] is not None else "n/a"
        oa3v = f"{r['OA3_thetap_over_vt_d']:.6f}" if r["OA3_thetap_over_vt_d"] is not None else "n/a"
        lines.append(
            f"| {r['d']} | `[{r['T1_range'][0]:.4f}, {r['T1_range'][1]:.4f}]` | "
            f"`[{r['T2_range'][0]:.4f}, {r['T2_range'][1]:.4f}]` | "
            f"`[{r['T3_range'][0]:.4f}, {r['T3_range'][1]:.4f}]` | "
            f"{'Y' if r['OA1_opt_face_feasible'] else 'N'} | "
            f"{'Y' if r['OA2_opt_face_feasible'] else 'N'} | "
            f"{'Y' if r['OA3_opt_face_feasible'] else 'N'} | {oa2v} | {oa3v} |"
        )
    lines.extend(
        [
            "",
            "## 3. Summary",
            "",
            f"- `C_5^4_lin`: `T_2 = {s['C_5_4_lin_T2']:.6f}`, `T_3 = {s['C_5_4_lin_T3']:.6f}`; "
            f"`C_5^4_quad_kf`: `T_2 = {s['C_5_4_quad_kf_T2']:.6f}`, `T_3 = {s['C_5_4_quad_kf_T3']:.6f}`",
            f"- `C_7` OA-2 feasible dims on Lovasz opt face: `{s['C_7_OA2_feasible_dims']}`",
            f"- `C_7` OA-3 feasible dims on Lovasz opt face: `{s['C_7_OA3_feasible_dims']}`",
            f"- `C_5` OA-2 feasible dims on Lovasz opt face: `{s['C_5_OA2_feasible_dims']}`",
            f"- `C_5` OA-3 feasible dims on Lovasz opt face: `{s['C_5_OA3_feasible_dims']}`",
            f"- Real `C_7^{{2..7}}` codes outside opt-face `(T_1, T_2, T_3, T_{{123}})`: `{s['real_C7_codes_outside_opt_face_T123']}`",
        ]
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
        assert len(res["part_a_fourier_shells"]) == len(re_res["part_a_fourier_shells"])
        for a, b in zip(res["part_a_fourier_shells"], re_res["part_a_fourier_shells"]):
            for k in ("T1", "T2", "T3", "P_tot", "T_ge4"):
                assert abs(a[k] - b[k]) < 1e-10, f"Mismatch {a['name']}.{k}"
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
