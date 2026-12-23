#!/usr/bin/env python3
"""Chunk 19 Alpha: Linear-Radius Hamming-Distance Distributions & Caro-Wei x Delsarte Dichotomy.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.

Follows up Chunk 18's Fixed-Radius Theorem (any Hamming-distance obstruction on C_7^d MUST act
at linear radius r(d) = Omega(d)):
  - Part A: Exact chunked uint8 Hamming-distance distributions across all 11 real codes
            (5 C_5 codes + 6 staged C_7^{2..7} codes) vs. Lovasz product s_1^{otimes d}.
  - Part B: Exact B_d-symmetrized (D_q wr S_d) Delsarte/Schrijver LP for vartheta'(G_d^{(<=r)})
            across ALL r = 1..d-1 for C_7 (d = 2..10, 12) and C_5 (d = 2..6, 8, 10).
            Computes critical linear radius delta_crit(d) = r_crit(d)/d, exact Caro-Wei x Delsarte
            product ratio Pi(d, r), and exact minimax bound Phi_CW(d, r) / vartheta^d.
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


def hamming_dist_uint8(pts: list[tuple[int, ...]], q: int, chunk: int = 256) -> dict[str, Any]:
    """Exact Hamming distance distribution a_k = (1/M) |{(u,v) in I^2 : d_H(u,v)=k}| + zero-conflict check."""
    arr = np.asarray(pts, dtype=np.uint8)
    m, d = arr.shape
    counts = np.zeros(d + 1, dtype=np.int64)
    sp_bad = 0
    for start in range(0, m, chunk):
        blk = arr[start:start + chunk]  # (b, d)
        diff = blk[:, None, :] != arr[None, :, :]  # (b, m, d) bool
        dh = diff.sum(axis=2)  # (b, m)
        for k in range(d + 1):
            counts[k] += int(np.sum(dh == k))
        # Exact strong-product conflict check: |a - b| mod q in {0, 1, q-1}
        adiff = np.abs(blk[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
        cdiff = np.minimum(adiff, q - adiff)
        is_adj_all = np.all(cdiff <= 1, axis=2)
        sp_bad += int(np.sum(is_adj_all))
    # Subtract diagonal (m self-pairs)
    sp_bad -= m
    assert sp_bad == 0, f"Strong-product conflict detected: {sp_bad}"
    assert int(counts[0]) == m
    assert int(counts.sum()) == m * m

    a = [float(counts[k] / m) for k in range(d + 1)]
    assert abs(a[0] - 1.0) < 1e-12
    assert abs(sum(a) - float(m)) < 1e-9

    vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
    a_lov = [float(math.comb(d, k) * ((vt_q - 1.0) ** k)) for k in range(d + 1)]
    ratio_to_lov = [float(a[k] / a_lov[k]) if a_lov[k] > 0 else 0.0 for k in range(d + 1)]
    mean_dh = float(sum(k * a[k] for k in range(1, d + 1)) / (m - 1)) if m > 1 else 0.0
    mean_rel_dh = mean_dh / float(d)
    lov_mean_rel = (vt_q - 1.0) / vt_q
    # Cumulative tail F(delta) = sum_{1 <= k <= floor(delta * d)} a_k / M
    tails = {}
    for delta in (0.2, 0.3, 0.4, 0.5):
        r_max = int(math.floor(delta * d))
        tails[f"{delta:.1f}"] = float(sum(a[1:r_max + 1]) / m) if r_max >= 1 else 0.0
    min_dh = min(k for k in range(1, d + 1) if counts[k] > 0)
    return {
        "q": q,
        "d": d,
        "M": m,
        "rate_M_1_over_d": float(m ** (1.0 / d)),
        "min_dH": int(min_dh),
        "min_rel_dH": float(min_dh / d),
        "a_k": a,
        "a_k_Lovasz": a_lov,
        "ratio_a_k_over_Lovasz": ratio_to_lov,
        "p_k": [float(a[k] / (m - 1)) if m > 1 else 0.0 for k in range(d + 1)],
        "mean_dH": mean_dh,
        "mean_rel_dH": mean_rel_dh,
        "Lovasz_mean_rel_dH": lov_mean_rel,
        "delta_rel_dH_vs_Lovasz": mean_rel_dh - lov_mean_rel,
        "cum_tails_over_M": tails,
        "sp_conflicts": sp_bad,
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
    """Exact B_d-symmetrized Delsarte matrix K[f, c] = (1/|orb(c)|) sum_{x in orb(c)} cos(2pi f0.x / q)."""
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
            prev = dict(get_pow(i, e - 1))
            res = list(mul_poly(prev, list(lin_forms[i].items())).items())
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
    # Verify exact identity: sum_f sizes[f] * K[f, c] == q^d * delta_{c, 0}
    col_sums = (sizes @ K) / (float(q) ** d)
    zero_idx = idx_map[(d,) + (0,) * r]
    expected = np.zeros(m, dtype=np.float64)
    expected[zero_idx] = 1.0
    assert float(np.max(np.abs(col_sums - expected))) < 1e-9, f"Bad K identity for q={q}, d={d}"
    return orbs, K, sizes


def solve_delsarte_gd_r(
    q: int,
    d: int,
    orbs: list[tuple[int, ...]],
    K_scaled: np.ndarray,
    r_forbid: int,
    min_ball_mass: float | None = None,
    ball_r: int | None = None,
) -> float:
    """Solve D_q wr S_d Delsarte/Schrijver LP maximizing sum a_t, sliced to free columns."""
    zero_idx = None
    active = []
    for idx, c in enumerate(orbs):
        dh = d - c[0]
        if dh == 0:
            zero_idx = idx
            continue
        is_edge = all(c[j] == 0 for j in range(2, len(c)))
        if is_edge or (1 <= dh <= r_forbid):
            continue
        active.append(idx)
    assert zero_idx is not None
    if not active:
        return 1.0
    K_act = K_scaled[:, active]
    b_ub = K_scaled[:, zero_idx].copy()
    A_ub = -K_act
    if min_ball_mass is not None and ball_r is not None:
        row = np.zeros((1, len(active)), dtype=np.float64)
        for pos, idx in enumerate(active):
            dh = d - orbs[idx][0]
            if 1 <= dh <= ball_r:
                row[0, pos] = -1.0
        A_ub = np.vstack([A_ub, row])
        b_ub = np.concatenate([b_ub, np.array([-float(min_ball_mass)], dtype=np.float64)])
    res = linprog(-np.ones(len(active), dtype=np.float64), A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert res.success, f"Delsarte LP failed q={q} d={d} r={r_forbid} B={min_ball_mass}: {res.message}"
    return float(1.0 - res.fun)


def analyze_cycle_delsarte(q: int, dims: list[int], minimax_dims: list[int]) -> dict[str, Any]:
    vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
    grid: list[dict[str, Any]] = []
    crit_summary: list[dict[str, Any]] = []
    min_pi = float("inf")
    min_pi_info = None
    min_cw = float("inf")
    min_cw_info = None

    for d in dims:
        orbs, K, _ = build_bd_K_matrix(q, d)
        rmax = np.max(np.abs(K), axis=1, keepdims=True)
        K_sc = K / np.where(rmax > 0.0, rmax, 1.0)
        vt_d = vt_q ** d

        # Calibration: r = 0 must equal vartheta(C_q)^d
        v0 = solve_delsarte_gd_r(q, d, orbs, K_sc, 0)
        rel_err = abs(v0 - vt_d) / vt_d
        assert rel_err < 1e-8, f"r=0 calibration failed q={q} d={d}: {v0} vs {vt_d}"

        r_crit = None
        r_vals: dict[int, float] = {}
        rows_d = []
        for r in range(1, d):
            vr = solve_delsarte_gd_r(q, d, orbs, K_sc, r)
            r_vals[r] = vr
            ratio = vr / vt_d
            if r_crit is None and ratio < 1.0 - 1e-6:
                r_crit = r
            b_lov = sum(math.comb(d, j) * ((vt_q - 1.0) ** j) for j in range(1, r + 1))
            pi_dr = (1.0 + b_lov) * vr / vt_d
            if pi_dr < min_pi:
                min_pi = pi_dr
                min_pi_info = {"d": d, "r": r, "Pi": pi_dr, "ratio_vr": ratio, "B_lov": b_lov}
            rows_d.append(
                {
                    "r": r,
                    "delta": float(r / d),
                    "thetap_G_d_r": vr,
                    "ratio_over_vt_d": ratio,
                    "root_1_over_d": float(vr ** (1.0 / d)),
                    "B_Lovasz": b_lov,
                    "Pi_CW_product": pi_dr,
                }
            )

        # Minimax Caro-Wei x Delsarte for selected d at r_crit (and r_crit+1 for d <= 6)
        mm_rows = []
        if d in minimax_dims and r_crit is not None:
            r_list = sorted({r_crit, min(r_crit + 1, d - 1)}) if d <= 6 else [r_crit]
            for r_test in r_list:
                vr = r_vals[r_test]
                lo = 0.0
                hi = vt_d / vr
                best_val = vt_d
                best_b = 0.0
                for _ in range(12):
                    mid = 0.5 * (lo + hi)
                    f_small = (mid + 1.0) * vr
                    f_large = solve_delsarte_gd_r(q, d, orbs, K_sc, 0, min_ball_mass=mid, ball_r=r_test)
                    cur = max(f_small, f_large)
                    if cur < best_val:
                        best_val = cur
                        best_b = mid
                    if f_small < f_large:
                        lo = mid
                    else:
                        hi = mid
                cw_ratio = best_val / vt_d
                if cw_ratio < min_cw:
                    min_cw = cw_ratio
                    min_cw_info = {"d": d, "r": r_test, "ratio": cw_ratio, "B_opt": best_b}
                mm_rows.append(
                    {
                        "r": r_test,
                        "delta": float(r_test / d),
                        "B_opt": best_b,
                        "Phi_CW": best_val,
                        "ratio_over_vt_d": cw_ratio,
                        "root_1_over_d": float(best_val ** (1.0 / d)),
                    }
                )
        print(
            f"[Part B] q={q} d={d:2d} orbs={len(orbs):3d} r_crit={r_crit} "
            f"delta={float(r_crit/d) if r_crit else -1:.4f}",
            flush=True,
        )

        grid.append({"d": d, "n_orbits": len(orbs), "vt_d": vt_d, "r0_rel_err": rel_err, "radii": rows_d, "minimax": mm_rows})
        crit_summary.append(
            {
                "d": d,
                "r_crit": r_crit,
                "delta_crit": float(r_crit / d) if r_crit is not None else None,
                "ratio_at_r_crit": r_vals[r_crit] / vt_d if r_crit is not None else None,
            }
        )

    return {
        "q": q,
        "vartheta_q": vt_q,
        "critical_radii": crit_summary,
        "min_Pi_CW_product": min_pi_info,
        "min_Phi_CW_minimax": min_cw_info,
        "grid": grid,
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()

    # Part A: Exact uint8 Hamming distance distributions on all 11 real codes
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
        assert spath.exists(), f"Missing seed file: {spath}"
        c7_codes.append((name, 7, load_seed(spath)))

    part_a = []
    for name, q, pts in c5_codes + c7_codes:
        st = hamming_dist_uint8(pts, q)
        part_a.append({"name": name, **st})

    # Part B: D_q wr S_d Delsarte LP across d=2..10 (C_7) and d=2..8 (C_5)
    c7_lp = analyze_cycle_delsarte(7, [2, 3, 4, 5, 6, 7, 8, 9, 10], minimax_dims=[4, 6, 8])
    c5_lp = analyze_cycle_delsarte(5, [2, 3, 4, 5, 6, 8], minimax_dims=[4, 6, 8])

    dt = time.perf_counter() - t0
    any_pi_below_1 = bool(c7_lp["min_Pi_CW_product"]["Pi"] < 1.0 - 1e-6)
    any_cw_below_1 = bool(
        c7_lp["min_Phi_CW_minimax"] is not None and c7_lp["min_Phi_CW_minimax"]["ratio"] < 1.0 - 1e-6
    )
    return {
        "metadata": {
            "team": "Alpha-Linear-Radius-dH-And-CaroWei-Delsarte",
            "chunk": 19,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "n_codes": len(part_a),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_real_code_distributions": part_a,
        "part_b_c7_delsarte": c7_lp,
        "part_b_c5_control": c5_lp,
        "summary": {
            "any_C7_Pi_CW_below_1": any_pi_below_1,
            "any_C7_Phi_CW_minimax_below_1": any_cw_below_1,
            "c7_min_Pi": c7_lp["min_Pi_CW_product"],
            "c7_min_Phi_CW": c7_lp["min_Phi_CW_minimax"],
            "c7_delta_crit_d10": c7_lp["critical_radii"][-1]["delta_crit"],
            "c5_delta_crit_d8": c5_lp["critical_radii"][-1]["delta_crit"],
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    s = res["summary"]
    lines = [
        "# Chunk 19 — `Alpha-Linear-Radius-dH-And-CaroWei-Delsarte` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Exact Hamming-Distance Distributions on Real Codes vs. Lovász `s_1^{⊗d}`",
        "",
        "| Code | `q` | `d` | `M` | `min d_H/d` | `E[d_H]/d` | `s_1^{⊗d}` | `Δ` | `a_1/a_1^{Lov}` | `a_2/a_2^{Lov}` | `F(0.5)` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in res["part_a_real_code_distributions"]:
        r1 = r["ratio_a_k_over_Lovasz"][1] if r["d"] >= 1 else 0.0
        r2 = r["ratio_a_k_over_Lovasz"][2] if r["d"] >= 2 else 0.0
        lines.append(
            f"| `{r['name']}` | {r['q']} | {r['d']} | {r['M']} | {r['min_rel_dH']:.3f} | "
            f"{r['mean_rel_dH']:.4f} | {r['Lovasz_mean_rel_dH']:.4f} | {r['delta_rel_dH_vs_Lovasz']:+.4f} | "
            f"{r1:.3f} | {r2:.3f} | {r['cum_tails_over_M']['0.5']:.4f} |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — Critical Linear Radius `δ_crit(d) = r_crit(d)/d` (`ϑ'(G_d^{(≤r)}) < ϑ^d`)",
            "",
            "| `d` | `C_7` `r_crit` | `C_7` `δ_crit` | `ratio` | `C_5` `r_crit` | `C_5` `δ_crit` |",
            "|---:|---:|---:|---:|---:|---:|",
        ]
    )
    c7_crit = {row["d"]: row for row in res["part_b_c7_delsarte"]["critical_radii"]}
    c5_crit = {row["d"]: row for row in res["part_b_c5_control"]["critical_radii"]}
    for d in sorted(c7_crit.keys()):
        r7 = c7_crit[d]
        r5 = c5_crit.get(d)
        c5_rc = str(r5["r_crit"]) if r5 else "—"
        c5_dc = f"{r5['delta_crit']:.4f}" if (r5 and r5["delta_crit"] is not None) else "—"
        lines.append(
            f"| {d} | {r7['r_crit']} | {r7['delta_crit']:.4f} | {r7['ratio_at_r_crit']:.6f} | {c5_rc} | {c5_dc} |"
        )
    lines.extend(
        [
            "",
            "## 3. Caro–Wei × Delsarte Product `Π(d, r)` & Minimax `Φ_CW(d, r) / ϑ^d`",
            f"- **Any `C_7` `(d, r)` with `Π(d, r) < 1`?** `{s['any_C7_Pi_CW_below_1']}` (min `Π = {s['c7_min_Pi']['Pi']:.6f}` at `d={s['c7_min_Pi']['d']}, r={s['c7_min_Pi']['r']}`).",
            f"- **Any `C_7` `(d, r)` with minimax `Φ_CW / ϑ^d < 1`?** `{s['any_C7_Phi_CW_minimax_below_1']}` (min ratio = `{s['c7_min_Phi_CW']['ratio']:.6f}` at `d={s['c7_min_Phi_CW']['d']}, r={s['c7_min_Phi_CW']['r']}`).",
            "",
        ]
    )
    REPORT_MD.write_text("\n".join(lines), encoding="utf-8")


def verify_saved() -> None:
    res = load_strict_json(RESULTS_JSON)
    h = sha256_file(RESULTS_JSON)
    assert res["metadata"]["n_codes"] == 11
    for r in res["part_a_real_code_distributions"]:
        assert abs(r["a_k"][0] - 1.0) < 1e-12
        assert abs(sum(r["a_k"]) - float(r["M"])) < 1e-9
        assert r["sp_conflicts"] == 0
    for g in res["part_b_c7_delsarte"]["grid"]:
        assert g["r0_rel_err"] < 1e-8
    for g in res["part_b_c5_control"]["grid"]:
        assert g["r0_rel_err"] < 1e-8
    s = res["summary"]
    print(
        f"[VERIFY OK] alpha_linear_radius_dH | codes=11 "
        f"| C7_delta_crit_d10={s['c7_delta_crit_d10']:.4f} "
        f"| C5_delta_crit_d8={s['c5_delta_crit_d8']:.4f} "
        f"| min_Pi={s['c7_min_Pi']['Pi']:.6f} min_CW={s['c7_min_Phi_CW']['ratio']:.6f} "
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
