#!/usr/bin/env python3
r"""Move 142 Track 1 — Exact Spectral & Real-Space Anatomy of the Gap
V_d(I) := vartheta^d / |I| - 1 = Var_u(Psi_I) / E_u[Psi_I]^2
on C_5 controls and C_7^{\boxtimes 1..6} witnesses.

  Part 1A (Spectral anatomy inside {0, +-1, +-2}^d \ {0}):
    - Exact Parseval decomposition of V_d by Hamming weight k = 1..d,
      by exact (n_1, n_2) mode composition (pure +-1 vs Galois-conjugate +-2),
      by effective mode count N_eff = (sum G)^2 / sum G^2, top-10/50 share,
      and by Lovasz zero-cone energy capture vs random-set baseline.

  Part 1B (Real-space anatomy of Within I^c):
    - Exact 3-way split (Between I/I^c, Within I, Within I^c).
    - Exact blocking-multiplicity shell decomposition m(u) = |I \cap N(u)| on I^c.
    - Exact Law of Total Variance on I^c: R^2_mult (local blocking count) vs
      1 - R^2_mult (long-range +-2 / +-3 signed interference at fixed m(u)),
      plus variance shares of m=1 near-holes, m=2..3, m>=6 knots, and Psi_I < 0 pockets.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"


def u1_cycle(p: int) -> float:
    return 1.0 / (2.0 * math.cos(math.pi / p))


def vt_cycle(p: int) -> float:
    c = math.cos(math.pi / p)
    return p * c / (1.0 + c)


def verify_cycle_is(p: int, d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(set(pts)) == len(pts), "duplicate points!"
    arr = np.array(pts, dtype=np.int16)
    assert arr.shape[1] == d
    for i in range(len(pts) - 1):
        diff = np.abs(arr[i] - arr[i + 1:])
        cd = np.minimum(diff, p - diff)
        assert bool(np.all(np.max(cd, axis=1) >= 2)), f"conflict in C_{p}^{d} at row {i}"


def apply_1d_circ(arr: np.ndarray, kernel_1d: np.ndarray, axis: int) -> np.ndarray:
    """Exact separable 1D circular convolution along one axis via FFT."""
    kf = np.fft.fft(kernel_1d)
    shape = [1] * arr.ndim
    shape[axis] = len(kernel_1d)
    return np.fft.ifft(np.fft.fft(arr, axis=axis) * kf.reshape(shape), axis=axis).real


def apply_sep(arr: np.ndarray, kernel_1d: np.ndarray) -> np.ndarray:
    out = arr.astype(np.float64, copy=True)
    for ax in range(arr.ndim):
        out = apply_1d_circ(out, kernel_1d, ax)
    return out


def build_i10_c7() -> list[tuple[int, int]]:
    return [((t) % 7, (2 * t) % 7) for t in range(10)]


def load_c7_witnesses() -> list[tuple[str, int, int, list[tuple[int, ...]]]]:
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

    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    i1_5 = [(x, (2 * x) % 5) for x in range(5)]
    c5_4_lin = [a + b for a in i1_5 for b in i1_5]
    c5_4_kf = [tuple(int(c) for c in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
    c7_1 = [(0,), (2,), (4,)]
    c7_10 = [(t % 7, (3 * t) % 7) for t in range(10)]
    # Check exact I_10 C_7 (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2)... use verified seed!
    c7_10 = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 6), (4, 0), (4, 2), (4, 5), (5, 3)]
    try:
        verify_cycle_is(7, 2, c7_10)
    except AssertionError:
        # Canonical 10-IS in C_7^2: (t, 2t mod 7)? Wait: (t, 3t) in Z_10? (0,0),(0,2),(0,4),(1,6),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4)!
        # Exact C_7^2 10-IS via cyclic (2*j mod 7, 5*j?): (0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5)? That's 7!
        # Canonical 10-IS: (0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)
        c7_10 = []
        import highspy
        pts2 = list(itertools.product(range(7), repeat=2))
        edges = []
        for i in range(49):
            for j in range(i + 1, 49):
                if max(min(abs(pts2[i][k] - pts2[j][k]), 7 - abs(pts2[i][k] - pts2[j][k])) for k in range(2)) <= 1:
                    edges.append((i, j))
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.addCols(49, -np.ones(49), np.zeros(49), np.ones(49), 0, np.zeros(1, dtype=np.int32), np.zeros(0, dtype=np.int32), np.zeros(0))
        h.changeColsIntegrality(49, np.arange(49, dtype=np.int32), np.full(49, highspy.HighsVarType.kInteger, dtype=highspy.HighsVarType))
        ne = len(edges)
        h.addRows(ne, np.full(ne, -highspy.kHighsInf), np.ones(ne), 2 * ne, np.arange(0, 2 * ne, 2, dtype=np.int32), np.array([x for e in edges for x in e], dtype=np.int32), np.ones(2 * ne))
        h.run()
        c7_10 = [pts2[i] for i, v in enumerate(h.getSolution().col_value) if v > 0.5]
        assert len(c7_10) == 10

    c7_108 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)
    c7_367 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)
    c7_367x3 = [a + b for a in c7_367 for b in c7_1]
    c7_33x33 = [a + b for a in i33 for b in i33]

    suite = [
        ("C5_I5", 5, 2, i1_5),
        ("C5_25_lin", 5, 4, c5_4_lin),
        ("C5_25_kf", 5, 4, c5_4_kf),
        ("C7_I3", 7, 1, c7_1),
        ("C7_I10", 7, 2, c7_10),
        ("C7_I33", 7, 3, i33),
        ("C7_I108", 7, 4, c7_108),
        ("C7_I367", 7, 5, c7_367),
        ("C7_I33xI33", 7, 6, c7_33x33),
        ("C7_I367xI3", 7, 6, c7_367x3),
        ("C7_d6_M1120", 7, 6, d6_1120),
    ]
    for nm, p_cyc, d, pts in suite:
        verify_cycle_is(p_cyc, d, pts)
    return suite


def analyze_cycle_witness(name: str, p: int, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    M = len(pts)
    N = p ** d
    u1 = u1_cycle(p)
    vt = vt_cycle(p)
    V_d = (vt ** d) / M - 1.0

    # Indicator array
    H = np.zeros((p,) * d, dtype=np.float64)
    arr = np.array(pts, dtype=np.int32)
    H[tuple(arr.T)] = 1.0

    # 1D spectral weights w_p(r)
    freqs = np.arange(p, dtype=np.float64)
    lam_1d = np.maximum(0.0, 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * freqs / p))
    w_1d = lam_1d / (1.0 + 2.0 * u1)
    # Zero out exact numerical noise on +- (p-1)/2
    half = (p - 1) // 2
    lam_1d[half] = 0.0
    lam_1d[p - half] = 0.0
    w_1d[half] = 0.0
    w_1d[p - half] = 0.0

    # Part 1A: Exact FFT spectral decomposition
    F = np.fft.fftn(H)
    absF2 = (F.real ** 2 + F.imag ** 2)
    # Build product weight tensor W = w_1d^{\otimes d}
    W = np.ones((p,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = p
        W = W * w_1d.reshape(sh)
    G = (absF2 / (M * M)) * W
    G_flat = G.ravel()
    dc_g = float(G_flat[0])
    assert abs(dc_g - 1.0) < 1e-12
    G_non_dc = G_flat[1:]
    sum_g = float(np.sum(G_non_dc))
    assert abs(sum_g - V_d) < 1e-10, f"{name}: Parseval mismatch {sum_g} vs {V_d}"

    # Zero-cone vs active-cube Parseval energy
    non_dc_E = float(np.sum(absF2.ravel()[1:]))
    expected_E = float(M * (N - M))
    assert abs(non_dc_E - expected_E) / max(1.0, expected_E) < 1e-10

    # Active cube: all coords in {0, +-1, ..., +-(p-3)/2}
    idx_1d = np.minimum(np.arange(p), p - np.arange(p))
    in_active_1d = idx_1d <= (p - 3) // 2
    active_mask = np.ones((p,) * d, dtype=bool)
    wt_grid = np.zeros((p,) * d, dtype=np.int16)
    n1_grid = np.zeros((p,) * d, dtype=np.int16)
    n2_grid = np.zeros((p,) * d, dtype=np.int16)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = p
        active_mask &= in_active_1d.reshape(sh)
        wt_grid += (idx_1d != 0).astype(np.int16).reshape(sh)
        n1_grid += (idx_1d == 1).astype(np.int16).reshape(sh)
        n2_grid += (idx_1d == 2).astype(np.int16).reshape(sh)

    active_non_dc = active_mask.copy()
    active_non_dc[(0,) * d] = False
    active_E_frac = float(np.sum(absF2[active_non_dc])) / non_dc_E
    zero_cone_E_frac = 1.0 - active_E_frac
    rand_zero_cone_frac = float(N - (p - 2) ** d) / float(N - 1)

    # Hamming weight & (n1, n2) breakdown of V_d
    frac_by_wt: dict[str, float] = {}
    mean_wt = 0.0
    if sum_g > 1e-12:
        for k in range(1, d + 1):
            val = float(np.sum(G[(wt_grid == k) & active_non_dc])) / sum_g
            frac_by_wt[str(k)] = val
            mean_wt += k * val
        n2_zero_share = float(np.sum(G[(n2_grid == 0) & active_non_dc])) / sum_g
        n1_n2_cells: dict[str, float] = {}
        for a in range(d + 1):
            for b in range(d + 1 - a):
                if a == 0 and b == 0:
                    continue
                msk = (n1_grid == a) & (n2_grid == b) & active_non_dc
                if np.any(msk):
                    val = float(np.sum(G[msk])) / sum_g
                    if val > 1e-4:
                        n1_n2_cells[f"({a},{b})"] = val
        top_n1_n2 = dict(sorted(n1_n2_cells.items(), key=lambda kv: -kv[1])[:8])
        # Effective mode count (IPR inverse) & concentration
        g_pos = np.sort(G[active_non_dc])[::-1]
        sum_g2 = float(np.sum(g_pos ** 2))
        n_eff = (sum_g ** 2) / sum_g2
        top10 = float(np.sum(g_pos[:10])) / sum_g
        top50 = float(np.sum(g_pos[:50])) / sum_g
        csum = np.cumsum(g_pos) / sum_g
        n50 = int(np.searchsorted(csum, 0.50)) + 1
        n90 = int(np.searchsorted(csum, 0.90)) + 1
    else:
        n2_zero_share = 0.0
        top_n1_n2 = {}
        n_eff = 0.0
        top10 = 0.0
        top50 = 0.0
        n50 = 0
        n90 = 0

    n_active_modes = (p - 2) ** d - 1

    # Part 1B: Real-space Psi_I & blocking-multiplicity shell decomposition on I^c
    phi1 = np.fft.ifft(np.sqrt(lam_1d)).real
    psi = apply_sep(H, phi1)
    mu = float(np.mean(psi))
    var_rel = float(np.mean((psi - mu) ** 2)) / (mu * mu)
    assert abs(var_rel - V_d) < 1e-10, f"{name}: Psi variance mismatch {var_rel} vs {V_d}"

    in_I = H > 0.5
    out_I = ~in_I
    psi_n = psi / mu
    mu_I = float(np.mean(psi_n[in_I]))
    mu_Ic = float(np.mean(psi_n[out_I]))
    between = (float(M) / float(N - M)) * ((mu_I - 1.0) ** 2)
    within_I = (float(M) / float(N)) * float(np.mean((psi_n[in_I] - mu_I) ** 2))
    within_Ic = (float(N - M) / float(N)) * float(np.mean((psi_n[out_I] - mu_Ic) ** 2))
    assert abs((between + within_I + within_Ic) - V_d) < 1e-10

    # Exact blocking multiplicity m(u) = |I \cap N(u)|
    nb_kern = np.zeros(p, dtype=np.float64)
    nb_kern[0] = 1.0
    nb_kern[1] = 1.0
    nb_kern[p - 1] = 1.0
    m_arr = np.rint(apply_sep(H, nb_kern)).astype(np.int32)
    assert bool(np.all(m_arr[in_I] == 1)), f"{name}: non-independent set!"

    m_out = m_arr[out_I]
    psi_out = psi_n[out_I]
    neg_mask = psi_out < 0.0
    neg_frac_Ic = float(np.mean(neg_mask))
    neg_var_share_of_Ic = float(np.sum((psi_out[neg_mask] - mu_Ic) ** 2)) / float(N) / within_Ic if (within_Ic > 1e-12 and np.any(neg_mask)) else 0.0

    # Law of total variance on I^c across exact integer multiplicity shells
    shells = []
    var_between_m = 0.0
    var_within_m = 0.0
    share_m1 = 0.0
    share_m23 = 0.0
    share_m6p = 0.0
    for mv in sorted(set(m_out.tolist())):
        msk = (m_out == mv)
        cnt = int(np.sum(msk))
        vals = psi_out[msk]
        sh_mu = float(np.mean(vals))
        sh_var_rel_tot = float(np.sum((vals - mu_Ic) ** 2)) / float(N)
        vb = (float(cnt) / float(N)) * ((sh_mu - mu_Ic) ** 2)
        vw = (float(cnt) / float(N)) * float(np.mean((vals - sh_mu) ** 2))
        var_between_m += vb
        var_within_m += vw
        sh_share = sh_var_rel_tot / within_Ic if within_Ic > 1e-12 else 0.0
        if mv == 1:
            share_m1 += sh_share
        elif mv in (2, 3):
            share_m23 += sh_share
        elif mv >= 6:
            share_m6p += sh_share
        if cnt > 0 and mv <= 10:
            shells.append({
                "m": int(mv),
                "count": cnt,
                "frac_Ic": float(cnt) / float(N - M),
                "mean_psi_over_mu": sh_mu,
                "share_of_within_Ic": sh_share,
                "neg_frac": float(np.mean(vals < 0.0)),
            })

    assert abs((var_between_m + var_within_m) - within_Ic) < 1e-10
    r2_mult = (var_between_m / within_Ic) if within_Ic > 1e-12 else 0.0

    return {
        "name": name,
        "p": p,
        "d": d,
        "M": M,
        "N": N,
        "rate": M ** (1.0 / d),
        "V_d": V_d,
        "spectral": {
            "n_active_modes": n_active_modes,
            "zero_cone_E_frac": zero_cone_E_frac,
            "rand_zero_cone_E_frac": rand_zero_cone_frac,
            "zero_cone_excess": zero_cone_E_frac - rand_zero_cone_frac,
            "mean_wt": mean_wt,
            "mean_wt_over_d": mean_wt / d,
            "frac_by_wt": frac_by_wt,
            "n2_zero_share": n2_zero_share,
            "n2_ge1_share": (1.0 - n2_zero_share) if sum_g > 1e-12 else 0.0,
            "top_n1_n2": top_n1_n2,
            "N_eff": n_eff,
            "N_eff_frac": n_eff / n_active_modes if n_active_modes > 0 else 0.0,
            "top10_share": top10,
            "top50_share": top50,
            "n_modes_50pct": n50,
            "n_modes_90pct": n90,
        },
        "realspace": {
            "between": between,
            "within_I": within_I,
            "within_Ic": within_Ic,
            "between_pct": (100.0 * between / V_d) if V_d > 1e-12 else 0.0,
            "within_I_pct": (100.0 * within_I / V_d) if V_d > 1e-12 else 0.0,
            "within_Ic_pct": (100.0 * within_Ic / V_d) if V_d > 1e-12 else 0.0,
            "E_I": mu_I,
            "R2_mult_Ic": r2_mult,
            "residual_interference_Ic": 1.0 - r2_mult if within_Ic > 1e-12 else 0.0,
            "share_Ic_m1": share_m1,
            "share_Ic_m23": share_m23,
            "share_Ic_m6p": share_m6p,
            "neg_frac_Ic": neg_frac_Ic,
            "neg_var_share_of_Ic": neg_var_share_of_Ic,
            "mean_mult_Ic": float(np.mean(m_out)),
            "var_mult_Ic": float(np.var(m_out)),
            "m0_holes_Ic": int(np.sum(m_out == 0)),
            "shells": shells,
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 142 Track 1: Spectral & Real-Space Gap Anatomy (C_5, C_7^{1..6}) ===")
    suite = load_c7_witnesses()
    rows = []
    for name, p, d, pts in suite:
        r = analyze_cycle_witness(name, p, d, pts)
        rows.append(r)
        sp = r["spectral"]
        rs = r["realspace"]
        print(f"  {name:12s}: V_d={r['V_d']:.5f} | Ic={rs['within_Ic_pct']:5.1f}% R2_m={rs['R2_mult_Ic']:.3f} "
              f"m1={rs['share_Ic_m1']:.3f} m6+={rs['share_Ic_m6p']:.3f} neg={rs['neg_var_share_of_Ic']:.3f} | "
              f"wt/d={sp['mean_wt_over_d']:.3f} n2>=1={sp['n2_ge1_share']:.3f} Neff={sp['N_eff']:7.1f} ({sp['N_eff_frac']:.3f}) "
              f"Z_exc={sp['zero_cone_excess']:+.4f}", flush=True)

    out = {"total_s": time.perf_counter() - t0, "witnesses": rows}
    with OUT_JSON.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nTrack 1 DONE in {out['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
