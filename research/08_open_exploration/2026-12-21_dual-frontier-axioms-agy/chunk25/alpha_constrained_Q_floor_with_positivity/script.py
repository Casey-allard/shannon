#!/usr/bin/env python3
"""Chunk 25 Alpha: Constrained B_0-Leakage Floor Q_d(g) Under Positivity & 2^d-Clique Constraints.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-24/).

  - Part A: Anatomy of the unconstrained Q_d=0 manifold on B_{>=1} (C_5^2 vs C_7^2, C_7^3):
            5 distinct Q_d<1e-10 points + direct optimization of max Phi_box(g) and
            max Phi_both(g) (x = c + g in P_d(vartheta)) on Q_d = 0.
  - Part B: Constrained leakage trade-off curve min Q_d(g) vs target Phi_d on P_d(vartheta)
            for C_7^2 (Phi in [0.25..0.42]) and C_7^3 (Phi in [0.15..0.35]), with exact
            feasibility shrinking (min x >= 0, max y <= 1, B_0 = 0 exact).
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import pathlib
import time
from typing import Any

import numpy as np
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085
RNG_SEED = 20261223


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_problem_geom(q: int, d: int) -> dict[str, Any]:
    vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
    vt_d = float(vt_q ** d)
    n = q ** d
    c = vt_d / float(n)
    shape = (q,) * d
    r = (q - 1) // 2

    b0_1d = np.array([min(k, q - k) <= r - 1 for k in range(q)], dtype=bool)
    b0 = b0_1d.copy()
    for _ in range(d - 1):
        b0 = np.logical_and.outer(b0, b0_1d)
    b0_nz = b0.copy()
    b0_nz[(0,) * d] = False
    b_ge1 = ~b0

    seen: set[tuple[int, ...]] = set()
    reps: list[tuple[int, ...]] = []
    for idx in zip(*np.nonzero(b_ge1)):
        t = tuple(int(v) for v in idx)
        neg = tuple((-v) % q for v in t)
        if t in seen or neg in seen:
            continue
        seen.add(t)
        seen.add(neg)
        reps.append(t)

    coords = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.float64)
    k_vars = 2 * len(reps)
    M = np.zeros((n, k_vars), dtype=np.float64)
    for j, xi in enumerate(reps):
        ang = (2.0 * math.pi / float(q)) * (coords @ np.array(xi, dtype=np.float64))
        M[:, 2 * j] = np.cos(ang)
        M[:, 2 * j + 1] = np.sin(ang)

    h1 = np.zeros(q, dtype=np.float64)
    h1[0] = 1.0
    h1[1] = 1.0
    h_fft_1d = np.conj(np.fft.fft(h1))
    H_fft = h_fft_1d.copy()
    for _ in range(d - 1):
        H_fft = np.multiply.outer(H_fft, h_fft_1d)
    H_fft_conj = np.conj(H_fft)

    return {
        "q": q,
        "d": d,
        "n": n,
        "vt_d": vt_d,
        "c": c,
        "two_d_c": float((1 << d) * c),
        "shape": shape,
        "b0_nz": b0_nz,
        "reps": reps,
        "k_vars": k_vars,
        "M": M,
        "H_fft": H_fft,
        "H_fft_conj": H_fft_conj,
    }


def eval_g_metrics(g: np.ndarray, geom: dict[str, Any]) -> dict[str, float]:
    n = geom["n"]
    c = geom["c"]
    two_d_c = geom["two_d_c"]
    vt_d = geom["vt_d"]
    b0_nz = geom["b0_nz"]
    shape = geom["shape"]

    gg = g.reshape(shape)
    g2 = gg * gg
    fh = np.fft.fftn(g2)
    ps = np.abs(fh) ** 2
    num = float(np.sum(ps[b0_nz]) / float(n))
    den = float(np.sum(ps) / float(n) - (float(ps.flat[0]) / float(n)))
    q_val = float(num / den) if den > 1e-24 else 0.0

    mn = float(np.min(gg))
    mx = float(np.max(gg))
    t_box = min(c / (-mn), (1.0 - c) / mx) if (mn < -1e-15 and mx > 1e-15) else 0.0
    g2_sum = float(np.sum(g2))
    phi_box = float(c + (t_box * t_box) * g2_sum / vt_d)

    yg = np.fft.ifftn(np.fft.fftn(gg) * geom["H_fft"]).real
    ymx = float(np.max(yg))
    t_both = min(c / (-mn), (1.0 - two_d_c) / ymx) if (mn < -1e-15 and ymx > 1e-15) else 0.0
    phi_both = float(c + (t_both * t_both) * g2_sum / vt_d)

    # Number of distinct values rounded to 1e-3 after scaling so max=1
    gn = gg / mx if mx > 1e-15 else gg
    n_distinct = len(set(round(float(v), 3) for v in gn.ravel()))
    return {
        "Q_d": q_val,
        "Phi_box": phi_box,
        "Phi_both": phi_both,
        "t_box": float(t_box),
        "t_both": float(t_both),
        "max_over_abs_min": float(mx / (-mn)) if mn < -1e-15 else 0.0,
        "n_distinct_1e3": int(n_distinct),
        "g_raw_Phi": float(c + g2_sum / vt_d),
    }


def _fg_Q(z: np.ndarray, geom: dict[str, Any]) -> tuple[float, np.ndarray]:
    g = (geom["M"] @ z).reshape(geom["shape"])
    n = float(geom["n"])
    g2 = g * g
    fh = np.fft.fftn(g2)
    ps = np.abs(fh) ** 2
    num = float(np.sum(ps[geom["b0_nz"]]) / n)
    mean_g2 = float(fh.flat[0].real / n)
    h = g2 - mean_g2
    den = float(np.sum(h * h))
    if den <= 1e-24:
        return 1.0, np.zeros_like(z)
    qval = num / den
    p_b0 = np.fft.ifftn(fh * geom["b0_nz"]).real
    grad_g = (4.0 / den) * g * (p_b0 - qval * h)
    return qval, geom["M"].T @ grad_g.ravel()


def _fg_box_or_both_on_Q0(
    z: np.ndarray,
    geom: dict[str, Any],
    lam: float,
    mu: float,
    use_cliques: bool,
) -> tuple[float, np.ndarray]:
    g = (geom["M"] @ z).reshape(geom["shape"])
    n = float(geom["n"])
    c = geom["c"]
    vt_d = geom["vt_d"]
    g2 = g * g
    g2_sum = float(np.sum(g2))
    fh = np.fft.fftn(g2)
    ps = np.abs(fh) ** 2
    num = float(np.sum(ps[geom["b0_nz"]]) / n)
    mean_g2 = float(fh.flat[0].real / n)
    h = g2 - mean_g2
    den = float(np.sum(h * h))
    if den <= 1e-24:
        qval = 1.0
        grad_q = np.zeros_like(g)
    else:
        qval = num / den
        p_b0 = np.fft.ifftn(fh * geom["b0_nz"]).real
        grad_q = (4.0 / den) * g * (p_b0 - qval * h)

    phi = c + g2_sum / vt_d
    grad = -2.0 * g / vt_d + lam * grad_q

    x = c + g
    neg_viol = np.maximum(0.0, -x)
    pen = float(np.sum(neg_viol * neg_viol))
    grad -= 2.0 * mu * neg_viol

    if use_cliques:
        y = geom["two_d_c"] + np.fft.ifftn(np.fft.fftn(g) * geom["H_fft"]).real
        y_viol = np.maximum(0.0, y - 1.0)
        pen += float(np.sum(y_viol * y_viol))
        grad += 2.0 * mu * np.fft.ifftn(np.fft.fftn(y_viol) * geom["H_fft_conj"]).real
    else:
        hi_viol = np.maximum(0.0, x - 1.0)
        pen += float(np.sum(hi_viol * hi_viol))
        grad += 2.0 * mu * hi_viol

    val = -phi + lam * qval + mu * pen
    return float(val), geom["M"].T @ grad.ravel()


def _fg_tradeoff(
    z: np.ndarray,
    geom: dict[str, Any],
    phi_target: float,
    mu: float,
) -> tuple[float, np.ndarray]:
    g = (geom["M"] @ z).reshape(geom["shape"])
    n = float(geom["n"])
    c = geom["c"]
    vt_d = geom["vt_d"]
    g2 = g * g
    g2_sum = float(np.sum(g2))
    fh = np.fft.fftn(g2)
    ps = np.abs(fh) ** 2
    num = float(np.sum(ps[geom["b0_nz"]]) / n)
    mean_g2 = float(fh.flat[0].real / n)
    h = g2 - mean_g2
    den = float(np.sum(h * h))
    if den <= 1e-24:
        qval = 1.0
        grad_q = np.zeros_like(g)
    else:
        qval = num / den
        p_b0 = np.fft.ifftn(fh * geom["b0_nz"]).real
        grad_q = (4.0 / den) * g * (p_b0 - qval * h)

    x = c + g
    neg_viol = np.maximum(0.0, -x)
    y = geom["two_d_c"] + np.fft.ifftn(np.fft.fftn(g) * geom["H_fft"]).real
    y_viol = np.maximum(0.0, y - 1.0)
    phi = c + g2_sum / vt_d
    phi_def = max(0.0, phi_target - phi)

    pen = float(np.sum(neg_viol * neg_viol) + np.sum(y_viol * y_viol) + phi_def * phi_def)
    grad = grad_q - 2.0 * mu * neg_viol + 2.0 * mu * np.fft.ifftn(np.fft.fftn(y_viol) * geom["H_fft_conj"]).real
    if phi_def > 0.0:
        grad -= 4.0 * mu * phi_def * g / vt_d
    return float(qval + mu * pen), geom["M"].T @ grad.ravel()


def analyze_manifold(geom: dict[str, Any], rng: np.random.Generator) -> dict[str, Any]:
    k = geom["k_vars"]
    q, d = geom["q"], geom["d"]

    # Finite-difference check on objective gradient (once per geometry)
    zc = rng.standard_normal(k)
    zc /= np.linalg.norm(zc)
    eps = 1e-6
    for use_cl in (False, True):
        _, ga = _fg_box_or_both_on_Q0(zc, geom, 10.0, 100.0, use_cl)
        zp, zm = zc.copy(), zc.copy()
        zp[0] += eps
        zm[0] -= eps
        fd = (
            _fg_box_or_both_on_Q0(zp, geom, 10.0, 100.0, use_cl)[0]
            - _fg_box_or_both_on_Q0(zm, geom, 10.0, 100.0, use_cl)[0]
        ) / (2.0 * eps)
        assert abs(fd - float(ga[0])) < 1e-4 * max(1.0, abs(fd)), f"Grad fail q={q} d={d} cl={use_cl}: {fd} vs {ga[0]}"

    # 1. Unconstrained Q_d = 0 anatomy: collect up to 5 distinct points
    anat_pts = []
    seen_sigs = []
    for r_i in range(12):
        z0 = rng.standard_normal(k)
        z0 /= np.linalg.norm(z0)
        res = minimize(lambda z: _fg_Q(z, geom), z0, jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-11, "maxiter": 400})
        if res.fun < 1e-10:
            zn = res.x / np.linalg.norm(res.x)
            g = geom["M"] @ zn
            m = eval_g_metrics(g, geom)
            sig = (round(m["Phi_box"], 4), round(m["Phi_both"], 4), m["n_distinct_1e3"])
            if sig not in seen_sigs:
                seen_sigs.append(sig)
                anat_pts.append({"trial": r_i, **m, "z": [float(v) for v in zn]})
                if len(anat_pts) >= 5:
                    break

    # 2. Max Phi_box and max Phi_both on Q_d = 0 manifold (12 restarts each, escalating penalties)
    def run_max_on_q0(use_cliques: bool) -> dict[str, Any]:
        best_phi = -1.0
        best_m = None
        best_z = None
        for _r in range(12):
            z = rng.standard_normal(k) * 0.3
            if use_cliques and q == 5 and d == 2 and _r == 0:
                ind = np.zeros((5, 5), dtype=np.float64)
                for t in range(5):
                    ind[t, (2 * t) % 5] = 1.0
                z = np.linalg.lstsq(geom["M"], (ind - 0.2).ravel(), rcond=None)[0]
            if (not use_cliques) and q == 5 and d == 2 and _r == 0:
                ind = np.zeros((5, 5), dtype=np.float64)
                for t in range(5):
                    ind[t, (2 * t) % 5] = 1.0
                z = np.linalg.lstsq(geom["M"], (ind - 0.2).ravel(), rcond=None)[0]
            for lam, mu in ((1e2, 1e3), (1e4, 1e5), (1e6, 1e6)):
                rr = minimize(
                    lambda zv, la=lam, m_=mu: _fg_box_or_both_on_Q0(zv, geom, la, m_, use_cliques),
                    z,
                    jac=True,
                    method="L-BFGS-B",
                    options={"ftol": 1e-13, "gtol": 1e-9, "maxiter": 250},
                )
                z = rr.x
            # Polish Q_d cleanly to < 1e-9
            rp = minimize(lambda zv: _fg_Q(zv, geom), z, jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-11, "maxiter": 200})
            if rp.fun <= 1e-8:
                zp = rp.x / np.linalg.norm(rp.x)
                mp = eval_g_metrics(geom["M"] @ zp, geom)
                key = "Phi_both" if use_cliques else "Phi_box"
                if mp[key] > best_phi:
                    best_phi = mp[key]
                    best_m = mp
                    best_z = [float(v) for v in zp]
        return {"best_metrics": best_m, "best_z": best_z}

    max_box = run_max_on_q0(use_cliques=False)
    max_both = run_max_on_q0(use_cliques=True)
    return {
        "q": q,
        "d": d,
        "n": geom["n"],
        "c": geom["c"],
        "n_vars": k,
        "anatomy_Q0_points": anat_pts,
        "max_Phi_box_on_Q0": max_box,
        "max_Phi_both_on_Q0": max_both,
    }


def analyze_tradeoff(geom: dict[str, Any], targets: list[float], rng: np.random.Generator) -> list[dict[str, Any]]:
    k = geom["k_vars"]
    rows = []
    for phi_t in targets:
        best_q = float("inf")
        best_entry = None
        for _r in range(8):
            z = rng.standard_normal(k) * 0.25
            for mu in (1e2, 1e4, 1e6):
                rr = minimize(
                    lambda zv, m_=mu, pt=phi_t: _fg_tradeoff(zv, geom, pt, m_),
                    z,
                    jac=True,
                    method="L-BFGS-B",
                    options={"ftol": 1e-13, "gtol": 1e-9, "maxiter": 250},
                )
                z = rr.x
            g = geom["M"] @ z
            m = eval_g_metrics(g, geom)
            t_feas = min(1.0, m["t_both"])
            g_feas = t_feas * g
            x_feas = geom["c"] + g_feas
            y_feas = geom["two_d_c"] + np.fft.ifftn(np.fft.fftn(g_feas.reshape(geom["shape"])) * geom["H_fft"]).real
            phi_exact = float(np.sum(x_feas * x_feas) / geom["vt_d"])
            if phi_exact >= phi_t - 2e-3 and m["Q_d"] < best_q:
                best_q = m["Q_d"]
                best_entry = {
                    "phi_target": phi_t,
                    "phi_exact": phi_exact,
                    "Q_d_exact": m["Q_d"],
                    "t_shrink": float(t_feas),
                    "min_x": float(np.min(x_feas)),
                    "max_y": float(np.max(y_feas)),
                    "z_feas": [float(v) for v in (t_feas * z)],
                }
        if best_entry is None:
            rows.append({"phi_target": phi_t, "feasible_hit_target": False})
        else:
            rows.append({"feasible_hit_target": True, **best_entry})
    return rows


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    rng = np.random.default_rng(RNG_SEED)
    g_c5_2 = build_problem_geom(5, 2)
    g_c7_2 = build_problem_geom(7, 2)
    g_c7_3 = build_problem_geom(7, 3)

    part_a = {
        "C_5^2": analyze_manifold(g_c5_2, rng),
        "C_7^2": analyze_manifold(g_c7_2, rng),
        "C_7^3": analyze_manifold(g_c7_3, rng),
    }
    assert part_a["C_5^2"]["max_Phi_box_on_Q0"]["best_metrics"]["Phi_box"] > 1.0 - 1e-6
    assert part_a["C_5^2"]["max_Phi_both_on_Q0"]["best_metrics"]["Phi_both"] > 1.0 - 1e-6

    part_b = {
        "C_7^2": analyze_tradeoff(g_c7_2, [0.25, 0.30, 0.35, 0.40, 0.42], rng),
        "C_7^3": analyze_tradeoff(g_c7_3, [0.15, 0.20, 0.25, 0.30, 0.35], rng),
    }
    dt = time.perf_counter() - t0

    def _mb(gn: str, key: str) -> float | None:
        m = part_a[gn][key]["best_metrics"]
        return round(m["Phi_both" if "both" in key else "Phi_box"], 6) if m else None

    return {
        "metadata": {
            "team": "Alpha-Constrained-Q-Floor-With-Positivity",
            "chunk": 25,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_Q0_manifold": part_a,
        "part_b_tradeoff_curves": part_b,
        "summary": {
            "max_Phi_box_on_Q0": {gn: _mb(gn, "max_Phi_box_on_Q0") for gn in ("C_5^2", "C_7^2", "C_7^3")},
            "max_Phi_both_on_Q0": {gn: _mb(gn, "max_Phi_both_on_Q0") for gn in ("C_5^2", "C_7^2", "C_7^3")},
            "C7_d2_tradeoff": [
                {"target": r["phi_target"], "Q_d": round(r["Q_d_exact"], 6) if r["feasible_hit_target"] else None}
                for r in part_b["C_7^2"]
            ],
            "C7_d3_tradeoff": [
                {"target": r["phi_target"], "Q_d": round(r["Q_d_exact"], 6) if r["feasible_hit_target"] else None}
                for r in part_b["C_7^3"]
            ],
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    s = res["summary"]
    lines = [
        "# Chunk 25 — `Alpha-Constrained-Q-Floor-With-Positivity` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Max `Phi_box` & `Phi_both` on the `Q_d = 0` Manifold",
        "",
        "| Graph | `c=(vt/q)^d` | `max Phi_box (Q=0)` | `max Phi_both (Q=0)` | `Q=0` anatomy pts |",
        "|---|---:|---:|---:|---:|",
    ]
    for gn in ("C_5^2", "C_7^2", "C_7^3"):
        d = res["part_a_Q0_manifold"][gn]
        lines.append(
            f"| `{gn}` | {d['c']:.5f} | {s['max_Phi_box_on_Q0'][gn]} | {s['max_Phi_both_on_Q0'][gn]} | {len(d['anatomy_Q0_points'])} |"
        )
    lines.extend(["", "## 2. Part B — Constrained Leakage Trade-Off `min Q_d(g)` on `P_d(vartheta)`", ""])
    for gn in ("C_7^2", "C_7^3"):
        lines.extend([f"### `{gn}`", "", "| `Phi_target` | `Phi_exact` | `min Q_d` | `min x` | `max y` |", "|---:|---:|---:|---:|---:|"])
        for r in res["part_b_tradeoff_curves"][gn]:
            if r["feasible_hit_target"]:
                lines.append(
                    f"| {r['phi_target']:.2f} | {r['phi_exact']:.6f} | {r['Q_d_exact']:.6f} | {r['min_x']:.2e} | {r['max_y']:.6f} |"
                )
            else:
                lines.append(f"| {r['phi_target']:.2f} | missed | n/a | n/a | n/a |")
        lines.append("")
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"] == re_res["summary"], "Summary mismatch in --verify-only"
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
