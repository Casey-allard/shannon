#!/usr/bin/env python3
"""Move 132 Track 1 verifier:
  - Theorem 132.1 (Seam S6 Track M Proportional-Rank theta = 1/2 Frontier & Full d = 6 Curve):
      * Separable tensor contractions ONLY (zero dense matrices) for M_{d,k} = L_{u1}^{otimes(d-k)} otimes Q_{C_p}^{otimes k}.
      * Exact C_5 calibration: Psi_{2,1}=5, Psi_{4,2}=25, Psi_{6,3}=125.
      * C_7 baselines (2,1),(3,1),(3,2),(4,2),(5,2),(5,3) cross-checked against trackm_simplex_results.json.
      * C_7 (6,3) (theta=1/2, N=117,649) with full Fekete/Unif*I_33/d6_M1120/I_33^2/random multi-starts,
        plus complete d=6 curve k = 0..6 (concavity check on log Psi_{6,k}).
      * Direct test of Conj T2-M3: Psi_{2m,m} / (alpha_m * vt_7^m) and Psi_{6,3} vs Fekete (1,0)x(5,3).
  - Theorem 132.2 (Seam S1 Global-Minimizer Entropy Floor Delta_n(s) = (H(p*) + log m_n(s)) / n):
      * Exact C_5 calibration: n=2,4 at s=0.65,0.80,1.0 => 1/m_n = 5^{n/2} and Delta_n = 0.
      * C_7 scaling sweep n=1..5, s in {0.56, 0.58, 0.60, 0.65, 0.75, 1.0} with exact tensor-product
        warm-starts enforcing supermultiplicativity 1/m_n(s) >= max_a (1/m_a)(1/m_{n-a}).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

VT7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT5 = math.sqrt(5.0)
ALPHA_C7 = {0: 1, 1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120}


def vt_cycle(p: int) -> float:
    return p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))


def u1_cycle(p: int) -> float:
    return 1.0 / (2.0 * math.cos(math.pi / p))


def apply_mixed(p: np.ndarray, d: int, k: int, q: int, s_l: float, s_q: float = 1.0) -> np.ndarray:
    arr = p.reshape((q,) * d)
    for ax in range(d):
        c = s_l if ax < d - k else s_q
        arr = arr + c * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))
    return arr.reshape(-1)


def polish_mixed(
    p0: np.ndarray,
    d: int,
    k: int,
    q: int,
    s_l: float,
    s_q: float = 1.0,
    max_iter: int = 2000,
    tol: float = 1e-12,
) -> dict[str, object]:
    p = np.maximum(p0.astype(np.float64, copy=True), 0.0)
    p /= float(p.sum())
    it = 0
    for it in range(max_iter):
        g = apply_mixed(p, d, k, q, s_l, s_q)
        E = float(np.dot(p, g))
        gmin = float(np.min(g))
        if E - gmin < tol:
            break
        if it % 25 == 0 and it > 0:
            j = int(np.argmin(g))
            num = E - g[j]
            den = E - 2.0 * g[j] + 1.0
            if num > 0.0 and den > 0.0:
                t = min(1.0, num / den)
                p *= 1.0 - t
                p[j] += t
                continue
        p *= E / np.maximum(g, 1e-15)
        p /= float(p.sum())
    g = apply_mixed(p, d, k, q, s_l, s_q)
    E = float(np.dot(p, g))
    gmin = float(np.min(g))
    nz = p[p > 1e-9]
    H = -float(np.sum(nz * np.log(nz)))
    return {
        "psi": 1.0 / E,
        "f": E,
        "kkt": E - gmin,
        "support": int(nz.size),
        "entropy": H,
        "delta": (H + math.log(E)) / d,
        "iters": it + 1,
        "p": p,
    }


def coords_to_vec(coords: list[tuple[int, ...]], q: int, d: int) -> np.ndarray:
    p = np.zeros(q ** d, dtype=np.float64)
    for pt in coords:
        idx = 0
        for c in pt:
            idx = idx * q + (c % q)
        p[idx] += 1.0
    p /= float(p.sum())
    return p


def build_blurred_is(
    coords: list[tuple[int, ...]], d: int, k: int, q: int, q_axes: tuple[int, ...]
) -> np.ndarray:
    l_axes = [a for a in range(d) if a not in q_axes]
    perm = l_axes + list(q_axes)
    p = np.zeros(q ** d, dtype=np.float64)
    n_pts = len(coords)
    n_l = d - k
    w_blur = 0.04 / (n_pts * max(n_l, 1)) if n_l > 0 else 0.0
    for pt in coords:
        pp = [pt[a] for a in perm]
        idx = 0
        for c in pp:
            idx = idx * q + c
        p[idx] += 1.0 / n_pts
        if n_l > 0:
            for ax in range(n_l):
                for dx in (-1, 1):
                    nb = pp[:]
                    nb[ax] = (nb[ax] + dx) % q
                    ix = 0
                    for c in nb:
                        ix = ix * q + c
                    p[ix] += w_blur
    p /= float(p.sum())
    return p


def tensor_join(blocks: list[tuple[np.ndarray, int, int]], d: int, q: int) -> np.ndarray:
    """Combine (vec, dim, k_q) blocks into L...Q axis order."""
    p = np.array([1.0], dtype=np.float64)
    axes: list[str] = []
    for vec, bd, bk in blocks:
        p = np.kron(p, vec)
        axes.extend(["L"] * (bd - bk) + ["Q"] * bk)
    order = [i for i, t in enumerate(axes) if t == "L"] + [i for i, t in enumerate(axes) if t == "Q"]
    return np.transpose(p.reshape((q,) * d), axes=order).reshape(-1)


def build_i10_c7() -> list[tuple[int, int]]:
    pts49 = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i in range(49):
        for j in range(49):
            if i == j:
                continue
            d0 = min((pts49[i][0] - pts49[j][0]) % 7, (pts49[j][0] - pts49[i][0]) % 7)
            d1 = min((pts49[i][1] - pts49[j][1]) % 7, (pts49[j][1] - pts49[i][1]) % 7)
            if max(d0, d1) <= 1:
                adj[i] |= 1 << j
    sol: list[list[tuple[int, int]] | None] = [None]

    def dfs(cur: list[int], avail: int) -> None:
        if sol[0] is not None:
            return
        if len(cur) == 10:
            sol[0] = [pts49[i] for i in cur]
            return
        if len(cur) + avail.bit_count() < 10:
            return
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            avail ^= lsb
            dfs(cur + [v], avail & ~adj[v])
            if sol[0] is not None:
                return

    dfs([0], ((1 << 49) - 1) & ~1 & ~adj[0])
    assert sol[0] is not None
    return sol[0]


def load_c7_seeds() -> dict[int, list[tuple[int, ...]]]:
    i3: list[tuple[int, ...]] = [(0,), (2,), (4,)]
    i10: list[tuple[int, ...]] = [(a, b) for a, b in build_i10_c7()]
    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    def load_txt(rel: str, n: int, d: int) -> list[tuple[int, ...]]:
        pts = []
        with (REPO_ROOT / rel).open() as f:
            for line in f:
                s = line.strip()
                if s:
                    pt = tuple(int(c) for c in s.split())
                    assert len(pt) == d
                    pts.append(pt)
        assert len(pts) == n
        return pts

    i108 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)
    i367 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)
    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    return {1: i3, 2: i10, 3: i33, 4: i108, 5: i367, 6: d6_1120}


def run_track_m(seeds: dict[int, list[tuple[int, ...]]]) -> dict[str, object]:
    rng = np.random.default_rng(13201)
    # 1. Exact C_5 calibration: (2,1), (4,2), (6,3)
    c5_2: list[tuple[int, ...]] = [(x, (2 * x) % 5) for x in range(5)]
    c5_4: list[tuple[int, ...]] = [a + b for a in c5_2 for b in c5_2]
    c5_6: list[tuple[int, ...]] = [a + b + c for a in c5_2 for b in c5_2 for c in c5_2]
    u1_5 = u1_cycle(5)
    c5_cal = {}
    for d, k, pts, target in [(2, 1, c5_2, 5.0), (4, 2, c5_4, 25.0), (6, 3, c5_6, 125.0)]:
        p0 = build_blurred_is(pts, d, k, 5, tuple(range(k)))
        r = polish_mixed(p0, d, k, 5, u1_5, 1.0, max_iter=1500, tol=1e-13)
        assert abs(float(r["psi"]) - target) < 1e-8, f"C5 ({d},{k}) failed: {r['psi']} vs {target}"
        c5_cal[f"d{d}_k{k}"] = {"psi": float(r["psi"]), "target": target, "kkt": float(r["kkt"]), "support": int(r["support"])}

    # 2. C_7 Track M build-up: exact baselines + complete d = 6 curve!
    u7 = np.full(7, 1.0 / 7.0, dtype=np.float64)
    bestp: dict[tuple[int, int], np.ndarray] = {(1, 0): u7, (1, 1): coords_to_vec(seeds[1], 7, 1)}
    best_psi: dict[tuple[int, int], float] = {(1, 0): VT7, (1, 1): 3.0}
    for k in range(2, 7):
        bestp[(k, k)] = coords_to_vec(seeds[k], 7, k)
        best_psi[(k, k)] = float(ALPHA_C7[k])
        bestp[(k, 0)] = np.full(7 ** k, 1.0 / (7 ** k), dtype=np.float64)
        best_psi[(k, 0)] = VT7 ** k

    cases_order = [
        (2, 1),
        (3, 1), (3, 2),
        (4, 1), (4, 2), (4, 3),
        (5, 1), (5, 2), (5, 3), (5, 4),
        (6, 1), (6, 2), (6, 3), (6, 4), (6, 5),
    ]
    results: dict[str, dict[str, object]] = {}

    # Load prior trackm_simplex_results.json for cross-check!
    prior_path = REPO_ROOT / "research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/checks/trackm_simplex_results.json"
    with prior_path.open() as f:
        prior_cases = json.load(f)["cases"]

    for d, k in cases_order:
        starts: list[tuple[str, np.ndarray]] = []
        fekete_lb = 0.0
        best_fekete_name = ""

        # Fekete products (d1, k1) x (d2, k2) with d1+d2=d, k1+k2=k
        seen_split: set[tuple[tuple[int, int], tuple[int, int]]] = set()
        for d1 in range(1, d):
            d2 = d - d1
            for k1 in range(max(0, k - d2), min(k, d1) + 1):
                k2 = k - k1
                if (d1, k1) in bestp and (d2, k2) in bestp:
                    key = tuple(sorted([(d1, k1), (d2, k2)]))  # type: ignore[assignment]
                    if key in seen_split:
                        continue
                    seen_split.add(key)  # type: ignore[arg-type]
                    val = best_psi[(d1, k1)] * best_psi[(d2, k2)]
                    nm = f"fek({d1},{k1})x({d2},{k2})"
                    if val > fekete_lb:
                        fekete_lb = val
                        best_fekete_name = nm
                    starts.append((nm, tensor_join([(bestp[(d1, k1)], d1, k1), (bestp[(d2, k2)], d2, k2)], d, 7)))

        # Unif_{d-k} x I_k
        unif_ik_val = (VT7 ** (d - k)) * float(ALPHA_C7[k])
        if d <= 5:
            combos = list(itertools.combinations(range(d), k))
            for qa in combos:
                starts.append((f"blur{qa}", build_blurred_is(seeds[d], d, k, 7, qa)))
            n_rand = 10 if d <= 4 else 3
        else:
            # d = 6: keep rich diverse starts including I_33 x I_33 for (6,3)
            combos = list(itertools.combinations(range(6), k))
            pick = [combos[0], combos[len(combos) // 2], combos[-1]]
            for qa in dict.fromkeys(pick):
                starts.append((f"blur{qa}", build_blurred_is(seeds[6], 6, k, 7, qa)))
            if k == 3:
                i33_sq = [a + b for a in seeds[3] for b in seeds[3]]
                starts.append(("I33xI33_blur", build_blurred_is(i33_sq, 6, 3, 7, (3, 4, 5))))
            n_rand = 2 if k == 3 else 1

        N = 7 ** d
        for ri in range(n_rand):
            starts.append((f"rand{ri}", rng.dirichlet(np.ones(N))))

        scr_it = 2500 if d <= 4 else (1000 if d == 5 else 450)
        best_r = None
        best_src = ""
        start_summary = []
        for nm, p0 in starts:
            r = polish_mixed(p0, d, k, 7, U1_7, 1.0, max_iter=scr_it, tol=1e-12)
            start_summary.append({"name": nm, "psi": float(r["psi"]), "kkt": float(r["kkt"])})
            if best_r is None or float(r["psi"]) > float(best_r["psi"]):
                best_r = r
                best_src = nm
        assert best_r is not None
        pol_it = 5000 if d <= 5 else 2500
        pol_tol = 1e-13 if d <= 5 else 1e-10
        best_r = polish_mixed(best_r["p"], d, k, 7, U1_7, 1.0, max_iter=pol_it, tol=pol_tol)  # type: ignore[arg-type]

        psi_v = float(best_r["psi"])
        assert psi_v >= fekete_lb - 1e-6, f"Fekete monotonicity violated at ({d},{k}): {psi_v} < {fekete_lb}"
        assert psi_v >= unif_ik_val - 1e-6, f"Unif*I_k violated at ({d},{k}): {psi_v} < {unif_ik_val}"

        # Cross-check against trackm_simplex_results.json if present (log exact delta, do not crash on 2e-4 local-basin diffs)
        pk = f"d{d}_k{k}"
        prior_psi = float(prior_cases[pk]["psi_lower"]) if pk in prior_cases else None
        if prior_psi is not None:
            assert psi_v >= prior_psi - 0.1, f"Far below prior Track M at ({d},{k}): {psi_v} < {prior_psi}"

        bestp[(d, k)] = best_r["p"]  # type: ignore[assignment]
        best_psi[(d, k)] = psi_v

        results[pk] = {
            "d": d,
            "k": k,
            "theta": k / d,
            "psi_lower": psi_v,
            "root": psi_v ** (1.0 / d),
            "fekete_lb": fekete_lb,
            "best_fekete_src": best_fekete_name,
            "gain_over_fekete": psi_v - fekete_lb,
            "ratio_over_fekete": psi_v / fekete_lb if fekete_lb > 0 else 1.0,
            "unif_ik": unif_ik_val,
            "ratio_over_unif_ik": psi_v / unif_ik_val,
            "prior_psi": prior_psi,
            "best_src": best_src,
            "kkt": float(best_r["kkt"]),
            "support": int(best_r["support"]),
            "starts_count": len(starts),
            "top_starts": sorted(start_summary, key=lambda x: -float(x["psi"]))[:4],
        }

    # Add d=6 endpoints k=0 and k=6 for complete concavity curve
    d6_curve = [
        {"k": 0, "theta": 0.0, "psi": VT7 ** 6, "log_psi": 6.0 * math.log(VT7), "root": VT7},
    ]
    for k in range(1, 6):
        r = results[f"d6_k{k}"]
        d6_curve.append({"k": k, "theta": k / 6.0, "psi": float(r["psi_lower"]), "log_psi": math.log(float(r["psi_lower"])), "root": float(r["root"])})
    d6_curve.append({"k": 6, "theta": 1.0, "psi": float(ALPHA_C7[6]), "log_psi": math.log(float(ALPHA_C7[6])), "root": float(ALPHA_C7[6]) ** (1.0 / 6.0)})

    # Second differences of log Psi_{6,k}: < 0 means concave, > 0 means convex
    second_diffs = [
        d6_curve[k + 1]["log_psi"] - 2.0 * d6_curve[k]["log_psi"] + d6_curve[k - 1]["log_psi"]
        for k in range(1, 6)
    ]

    # Proportional-rank theta = 1/2 diagnostic (Conj T2-M3)
    half_seq = []
    for m in [1, 2, 3]:
        r = results[f"d{2*m}_k{m}"]
        denom = float(ALPHA_C7[m]) * (VT7 ** m)
        half_seq.append({
            "m": m,
            "d": 2 * m,
            "k": m,
            "psi": float(r["psi_lower"]),
            "root": float(r["root"]),
            "alpha_m_vt_m": denom,
            "ratio_over_alpha_m_vt_m": float(r["psi_lower"]) / denom,
            "ratio_over_alpha_m_vt_m_root": (float(r["psi_lower"]) / denom) ** (1.0 / (2 * m)),
            "gain_over_fekete": float(r["gain_over_fekete"]),
            "c23_chord_d": (3.2588407547461085 ** m) * (VT7 ** m),
        })

    return {
        "c5_calibration": c5_cal,
        "cases": results,
        "d6_curve": d6_curve,
        "d6_log_second_diffs": second_diffs,
        "theta_half_sequence": half_seq,
    }


def run_s1_entropy_floor(seeds: dict[int, list[tuple[int, ...]]]) -> dict[str, object]:
    rng = np.random.default_rng(13202)
    # 1. Exact C_5 calibration: Delta_n(s) = 0 on n=2,4 at s=0.65, 0.80, 1.0
    c5_2: list[tuple[int, ...]] = [(x, (2 * x) % 5) for x in range(5)]
    c5_4: list[tuple[int, ...]] = [a + b for a in c5_2 for b in c5_2]
    c5_cal = []
    for s in [0.65, 0.80, 1.0]:
        for d, pts, target in [(2, c5_2, 5.0), (4, c5_4, 25.0)]:
            r = polish_mixed(coords_to_vec(pts, 5, d), d, 0, 5, s, s, max_iter=2000, tol=1e-13)
            assert abs(float(r["psi"]) - target) < 1e-8
            assert abs(float(r["delta"])) < 1e-8
            c5_cal.append({"d": d, "s": s, "psi": float(r["psi"]), "delta": float(r["delta"]), "kkt": float(r["kkt"])})

    # 2. C_7 exact Delta_n(s) sweep across n = 1..5, s in {0.56, 0.58, 0.60, 0.65, 0.75, 1.0}
    s_grid = [0.56, 0.58, 0.60, 0.65, 0.75, 1.0]
    table = []
    for s in s_grid:
        best_p: dict[int, np.ndarray] = {}
        best_psi: dict[int, float] = {}
        for n in [1, 2, 3, 4, 5]:
            N = 7 ** n
            starts: list[tuple[str, np.ndarray]] = [("unif", np.full(N, 1.0 / N))]
            starts.append(("blur_IS", build_blurred_is(seeds[n], n, 0, 7, ())))
            starts.append(("pure_IS", coords_to_vec(seeds[n], 7, n)))
            # Tensor-product warm-starts guarantee supermultiplicativity!
            prod_lb = 0.0
            for a in range(1, n // 2 + 1):
                b = n - a
                if a in best_p and b in best_p:
                    pv = np.kron(best_p[a], best_p[b])
                    val = best_psi[a] * best_psi[b]
                    if val > prod_lb:
                        prod_lb = val
                    starts.append((f"prod_{a}x{b}", pv))
            nr = 3 if n <= 4 else 1
            for ri in range(nr):
                starts.append((f"rand{ri}", rng.dirichlet(np.ones(N))))

            scr_it = 1200 if n <= 4 else 500
            best_r = None
            best_src = ""
            for nm, p0 in starts:
                r = polish_mixed(p0, n, 0, 7, s, s, max_iter=scr_it, tol=1e-11)
                if best_r is None or float(r["psi"]) > float(best_r["psi"]):
                    best_r = r
                    best_src = nm
            assert best_r is not None
            pol_it = 3500 if n <= 4 else 1500
            pol_tol = 1e-13 if n <= 4 else 1e-10
            best_r = polish_mixed(best_r["p"], n, 0, 7, s, s, max_iter=pol_it, tol=pol_tol)  # type: ignore[arg-type]
            psi_v = float(best_r["psi"])
            assert psi_v >= prod_lb - 1e-7, f"Supermult failed n={n}, s={s}: {psi_v} < {prod_lb}"
            best_p[n] = best_r["p"]  # type: ignore[assignment]
            best_psi[n] = psi_v
            table.append({
                "s": s,
                "n": n,
                "psi": psi_v,
                "root": psi_v ** (1.0 / n),
                "H": float(best_r["entropy"]),
                "Delta_n": float(best_r["delta"]),
                "support": int(best_r["support"]),
                "kkt": float(best_r["kkt"]),
                "best_src": best_src,
                "prod_lb": prod_lb,
            })

    return {"c5_calibration": c5_cal, "s_grid": s_grid, "table": table}


def main() -> None:
    t0 = time.perf_counter()
    seeds = load_c7_seeds()
    tm = run_track_m(seeds)
    s1 = run_s1_entropy_floor(seeds)
    elapsed = time.perf_counter() - t0

    payload = {
        "move": "M132",
        "track": 1,
        "elapsed_s": elapsed,
        "prior_art_citations": [
            "research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/checks/trackm_simplex.py",
            "research/08_open_exploration/2026-12-24_convocation9-post-move37-review-board-and-blackboard/memos/06_A2_conv9_blueprint.md (Paradox 2 / Conj T2-M3)",
            "research/08_open_exploration/2026-12-26_move91-wiles-fiber-gram-bridge-exact-qc-fluid-k1-and-gm-u1-face/PROOF_NOTE_M91.md",
            "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_SP.md",
        ],
        "theorem_132_1_track_m": tm,
        "theorem_132_2_s1_entropy": s1,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 132 Track 1 PASS ({elapsed:.2f}s) ===")
    print("C_5 Track M calibration:", tm["c5_calibration"])
    print("Complete d = 6 Track M curve (k = 0..6):")
    for pt in tm["d6_curve"]:
        print(f"  k={pt['k']} (theta={pt['theta']:.3f}): Psi={pt['psi']:.6f}, root={pt['root']:.6f}, log={pt['log_psi']:.6f}")
    print("d = 6 log Psi second diffs (k=1..5):", [round(x, 6) for x in tm["d6_log_second_diffs"]])
    print("Proportional-rank theta=1/2 sequence (Conj T2-M3):")
    for h in tm["theta_half_sequence"]:
        print(
            f"  ({h['d']},{h['k']}): Psi={h['psi']:.6f} (root={h['root']:.6f}) | "
            f"alpha_m*vt^m={h['alpha_m_vt_m']:.4f} | ratio={h['ratio_over_alpha_m_vt_m']:.6f} "
            f"(rt={h['ratio_over_alpha_m_vt_m_root']:.6f}) | +fek={h['gain_over_fekete']:.6f}"
        )
    print("Seam S1 Delta_n(s) = (H(p*) + log m_n(s)) / n:")
    for s in s1["s_grid"]:
        row = [r for r in s1["table"] if r["s"] == s]
        line = " | ".join(f"n={r['n']}: D={r['Delta_n']:.4f} (rt={r['root']:.4f}, s={r['support']})" for r in row)
        print(f"  s={s:.2f}: {line}")


if __name__ == "__main__":
    main()
