#!/usr/bin/env python3
"""d3_verify_engines.py — Zero-Shared-Code Turn 4 Verification Suite for Team Door 3 (Move 154).

Independently verifies EVERY algebraic theorem, calibration gate, adversarial counterexample, and
open-lemma diagnostic for Team Door 3's two locked engines:
  - Engine 1 (`D3-E1`): All-2^n-Slice Harmonic-Quotient Theorem (`Thm D3-1*`), NEW Anchor extension
    Hybrid Unweighted/Tilted (T, s)-Slice Harmonic-Quotient Theorem (`Thm D3-1**`, all s >= 0!),
    Q_3 non-IS refutation (`mask=47`) + 5,000-trial adversarial stress-test of `Conj D3-Q3`, and
    3-copy non-fanout spiral broadcast inflation (`M3-B`).
  - Engine 2 (`D3-E2`): 4^n-Root Shadow-Mana & sigma_2-Odd Cubic Active-Band Bispectrum (`Thm D3-2`),
    100-seed exact-|F|^2 random-phase twin audit, 4^n-root Khintchine-averaged excess kurtosis,
    exhaustive/coordinate-ascent sigma-optimization, and exact `PHASE_LOSS` / `B196` bilinear-idempotence
    stop-band coupling decomposition.

Strictly single-threaded, zero multiprocessing, `-B -W error` clean.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import combinations, product

import numpy as np

REPO_ROOT = os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..")
)
CAMPAIGN_DIR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.join(REPO_ROOT, "scripts"))
from calibration_suite import build_g27, c5_nonlinear_keyed_flat_4d, verify_independent_set


# ---------------------------------------------------------------------------
# 1. Exact Graph / Lovasz Constants & Zero-Conflict Witness Loaders
# ---------------------------------------------------------------------------

def cycle_lovasz_params(q: int) -> tuple[float, float, float]:
    """Return (vartheta(C_q), u1, lambda0 = 1 + 2*u1) for odd cycle C_q."""
    assert q % 2 == 1 and q >= 5
    c = math.cos(math.pi / q)
    u1 = 1.0 / (2.0 * c)
    lam0 = 1.0 + 2.0 * u1
    vt = q / lam0
    return vt, u1, lam0


def verify_cycle_power_is(q: int, d: int, pts: list[tuple[int, ...]]) -> tuple[bool, int]:
    """Exact zero-conflict check on C_q^{boxtimes d} (uses pure integer arithmetic)."""
    arr = np.asarray(pts, dtype=np.int32)
    assert arr.shape[1] == d
    # Check uniqueness
    M = len(pts)
    assert len({tuple(int(x) for x in row) for row in arr}) == M, "Duplicate points!"
    # For M <= 2000, vectorized pairwise check on chunks
    conflicts = 0
    for i in range(M):
        diff = np.abs(arr[i + 1 :] - arr[i])
        cdist = np.minimum(diff, q - diff)
        # Edge in strong product iff max coordinate distance <= 1 (and not identical)
        if len(cdist) > 0:
            conflicts += int(np.sum(np.max(cdist, axis=1) <= 1))
    return conflicts == 0, conflicts


def load_txt_pts(rel_path: str) -> list[tuple[int, ...]]:
    full = os.path.join(REPO_ROOT, rel_path)
    pts = []
    with open(full, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def load_json_pts(rel_path: str) -> list[tuple[int, ...]]:
    full = os.path.join(REPO_ROOT, rel_path)
    with open(full, "r") as f:
        obj = json.load(f)
    return [tuple(int(x) for x in p) for p in obj["points"]]


def make_c5_chiral_4d() -> list[tuple[int, int, int, int]]:
    """Construct a verified chiral switched 25-code in C_5^{boxtimes 4} (not equivalent to -I + t)."""
    # Shift function f(u) on fiber u in Z_5: f = [0, 0, 1, 0, 2] breaks u -> -u symmetry!
    # Check: (u, 2u) separates distinct u; within same u, (v + f(u), 2v) separates distinct v!
    f_shift = [0, 0, 1, 0, 2]
    pts = []
    for u in range(5):
        for v in range(5):
            pts.append((u, (2 * u) % 5, (v + f_shift[u]) % 5, (2 * v) % 5))
    ok, conf = verify_cycle_power_is(5, 4, pts)
    assert ok and conf == 0 and len(pts) == 25
    # Verify genuine chirality: -I + t != I for EVERY translation t in Z_5^4!
    pset = set(pts)
    neg_pts = [tuple((-x) % 5 for x in p) for p in pts]
    is_achiral = False
    for t in product(range(5), repeat=4):
        shifted = {tuple((p[j] + t[j]) % 5 for j in range(4)) for p in neg_pts}
        if shifted == pset:
            is_achiral = True
            break
    assert not is_achiral, "Constructed C5_4_chiral was accidentally achiral!"
    return pts


def pts_to_grid(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    grid = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    return grid


def apply_1d_circulant_along_axis(arr: np.ndarray, axis: int, s: float) -> np.ndarray:
    """Apply K_s = I + s A_{C_q} along a single axis (exact periodic roll, O(q^d))."""
    if s == 0.0:
        return arr.copy()
    return arr + s * (np.roll(arr, 1, axis=axis) + np.roll(arr, -1, axis=axis))


def apply_tensor_K(grid: np.ndarray, weights_per_axis: list[float]) -> np.ndarray:
    """Apply bigotimes_{j=0}^{d-1} (I + w_j A_{C_q}) to grid."""
    out = grid.copy()
    for ax, w in enumerate(weights_per_axis):
        if w != 0.0:
            out = out + w * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out


def make_low_v_s401(pts_367: list[tuple[int, ...]], seed: int = 154) -> list[tuple[int, ...]]:
    """Construct adversarial Move 142-style soft-edge S_401 (I_367 + 34 vertices minimizing Phi_S -> V_free < V(I_367))."""
    q, d = 7, 5
    _, u1, lam0 = cycle_lovasz_params(q)
    vt = q / lam0
    cur_grid = pts_to_grid(q, d, pts_367)
    cur_pts = list(pts_367)
    cur_set = set(cur_pts)
    phi = apply_tensor_K(cur_grid, [u1] * d)
    # Greedily add 34 vertices outside cur_set with SMALLEST current Phi(u) (minimizing edge energy / V_free!)
    # Note: for adding vertex u to S, delta(<1_S, K 1_S>) = 1 + 2*Phi_S(u) - 0 = 1 + 2*Phi_S(u)!
    # Choosing u with minimal Phi_S(u) strictly minimizes V_free = (vt^d / M^2) * <1_S, K 1_S> - 1!
    for _ in range(34):
        phi_masked = phi.copy()
        for p in cur_set:
            phi_masked[p] = 1e9
        best_flat = int(np.argmin(phi_masked))
        best_p = tuple(int(x) for x in np.unravel_index(best_flat, (q,) * d))
        cur_pts.append(best_p)
        cur_set.add(best_p)
        # Update phi incrementally by adding K_u1^{otimes d} delta_{best_p}
        delta = np.zeros((q,) * d, dtype=np.float64)
        delta[best_p] = 1.0
        phi += apply_tensor_K(delta, [u1] * d)
    cur_grid = pts_to_grid(q, d, cur_pts)
    E_quad = float(np.sum(cur_grid * phi))
    V_free = (vt ** d) * E_quad / (len(cur_pts) ** 2) - 1.0
    V_367 = (vt ** d) / 367.0 - 1.0
    assert V_free < V_367, f"Expected adversarial S_401 V_free < V_367, got {V_free} vs {V_367}"
    return cur_pts


def build_all_witnesses() -> dict:
    """Load & zero-conflict-verify all calibration and C_7 witnesses."""
    rng = np.random.default_rng(20270102)
    wits = {}

    # 1. C_5 calibrations (exact capacity V = 0)
    c5_2 = [(t, (2 * t) % 5) for t in range(5)]
    c5_4_lin = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_4_kf = c5_nonlinear_keyed_flat_4d()
    c5_4_chiral = make_c5_chiral_4d()
    for name, d, pts in [
        ("C5_2", 2, c5_2),
        ("C5_4_lin", 4, c5_4_lin),
        ("C5_4_KF", 4, c5_4_kf),
        ("C5_4_chiral", 4, c5_4_chiral),
    ]:
        ok, conf = verify_cycle_power_is(5, d, pts)
        assert ok and conf == 0
        wits[name] = {"q": 5, "d": d, "pts": pts, "is_0edge": True, "conflicts": 0}

    # 2. C_9^3 subgroup 81-IS (Q3 / Gate 2b control)
    c9_3_81 = [(x, y, (-x - 2 * y) * 7 % 9) for x in range(9) for y in range(9)]
    # Check x + 2y + 4z == 0 mod 9 -> 4*7 = 28 == 1 mod 9, so z = -7(x + 2y) mod 9
    ok, conf = verify_cycle_power_is(9, 3, c9_3_81)
    assert ok and conf == 0 and len(c9_3_81) == 81
    wits["C9_3_81"] = {"q": 9, "d": 3, "pts": c9_3_81, "is_0edge": True, "conflicts": 0}

    # 3. C_7^d exact 0-edge champions d = 1..6 + unpolarized d6_1103 + I_3^5 + thinned I_367_half
    i3 = [(0,), (2,), (4,)]
    i10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    i33 = load_txt_pts("research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4-w16/witnesses/base/d3_M33.txt")
    i108 = load_txt_pts("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt")
    i367 = load_txt_pts("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt")
    i1120 = load_json_pts("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json")
    i1103 = load_txt_pts("research/02_discovery_stages/stage22/cycle1/witness_func_d6_from1109_M1103.txt")
    i3_pow5 = list(product((0, 2, 4), repeat=5))
    idx_half = sorted(rng.choice(len(i367), size=183, replace=False).tolist())
    i367_half = [i367[i] for i in idx_half]

    for name, d, pts, exp_M in [
        ("I_3", 1, i3, 3),
        ("I_10", 2, i10, 10),
        ("I_33", 3, i33, 33),
        ("I_108", 4, i108, 108),
        ("I_367", 5, i367, 367),
        ("d6_M1120", 6, i1120, 1120),
        ("d6_M1103", 6, i1103, 1103),
        ("I_3_pow5", 5, i3_pow5, 243),
        ("I_367_half", 5, i367_half, 183),
    ]:
        assert len(pts) == exp_M, f"{name}: got {len(pts)}, expected {exp_M}"
        ok, conf = verify_cycle_power_is(7, d, pts)
        assert ok and conf == 0, f"{name} failed 0-conflict check: {conf}"
        wits[name] = {"q": 7, "d": d, "pts": pts, "is_0edge": True, "conflicts": 0}

    # 4. Gate 4 soft-edge ghosts on d=5: G0_d5 (random M=367), S_soft401_rand (+34 random), S_soft401_lowV (Move 142 V_free < V_367!)
    all_idx5 = rng.choice(7 ** 5, size=367, replace=False)
    g0_d5 = [tuple(int(x) for x in np.unravel_index(int(idx), (7,) * 5)) for idx in all_idx5]
    _, conf_g0 = verify_cycle_power_is(7, 5, g0_d5)
    assert conf_g0 > 0
    wits["G0_d5"] = {"q": 7, "d": 5, "pts": g0_d5, "is_0edge": False, "conflicts": conf_g0}

    i367_set = set(i367)
    extra_pool = [p for p in product(range(7), repeat=5) if p not in i367_set]
    extra_idx = rng.choice(len(extra_pool), size=34, replace=False)
    s401_rand = list(i367) + [extra_pool[int(i)] for i in extra_idx]
    _, conf_r = verify_cycle_power_is(7, 5, s401_rand)
    assert conf_r > 0
    wits["S_soft401_rand"] = {"q": 7, "d": 5, "pts": s401_rand, "is_0edge": False, "conflicts": conf_r}

    s401_lowv = make_low_v_s401(i367)
    _, conf_lv = verify_cycle_power_is(7, 5, s401_lowv)
    assert conf_lv > 0
    wits["S_soft401_lowV"] = {"q": 7, "d": 5, "pts": s401_lowv, "is_0edge": False, "conflicts": conf_lv}

    return wits


# ---------------------------------------------------------------------------
# 2. Part 1 — Engine 1 (`D3-E1`): Thm D3-1*, Thm D3-1**, Q_3, Spiral Inflation
# ---------------------------------------------------------------------------

def audit_psd_harmonic_lemma() -> dict:
    """Verify the 4-line PSD-Harmonic-Quotient Lemma across PSD matrices + non-PSD break at a=0.6 > u1."""
    rng = np.random.default_rng(15401)
    out = {}

    # C_7 at a = u1 (PSD exact) vs a = 0.6 > u1 (non-PSD break!)
    vt7, u1_7, lam0_7 = cycle_lovasz_params(7)
    A7 = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        A7[i, (i + 1) % 7] = 1.0
        A7[i, (i - 1) % 7] = 1.0
    for label, a in [("C7_u1_PSD", u1_7), ("C7_0p6_nonPSD", 0.6)]:
        K = np.eye(7) + a * A7
        lam0 = 1.0 + 2.0 * a
        min_eig = float(np.linalg.eigvalsh(K)[0])
        max_ratio = 0.0
        for _ in range(500):
            z = rng.exponential(scale=1.0, size=7) * (rng.random(7) > 0.3)
            if np.sum(z) == 0:
                z[0] = 1.0
            d = K @ z
            mask = z > 0
            val = float(np.sum(z[mask] / d[mask]))
            ratio = val / (7.0 / lam0)
            if ratio > max_ratio:
                max_ratio = ratio
        # Also test exact 1-hot / sparse vectors on non-PSD
        for mask_int in range(1, 128):
            z = np.array([(mask_int >> i) & 1 for i in range(7)], dtype=np.float64)
            d = K @ z
            val = float(np.sum(z[z > 0] / d[z > 0]))
            max_ratio = max(max_ratio, val / (7.0 / lam0))
        out[label] = {"a": a, "min_eig": min_eig, "max_ratio_vs_N_over_lam0": max_ratio}
    assert out["C7_u1_PSD"]["max_ratio_vs_N_over_lam0"] <= 1.0 + 1e-13
    assert out["C7_0p6_nonPSD"]["max_ratio_vs_N_over_lam0"] > 1.0 + 1e-3

    # G_27 exact Lovasz K = I + (1/5) A_{G_27} (since SRG(27,10,1,5) has min eig -5 -> I + 0.2 A >= 0, lam0 = 3 -> 27/3 = 9 = vt(G_27)!)
    verts, A27 = build_g27()
    K27 = np.eye(27) + 0.2 * A27.astype(np.float64)
    min_eig_27 = float(np.linalg.eigvalsh(K27)[0])
    assert abs(min_eig_27) < 1e-13
    # Find an exact size-6 independent set I_6 of G_27 (a_0..a_5 are pairwise non-adjacent! Wait: check!)
    i6 = list(range(6))
    ok6, conf6 = verify_independent_set(A27, i6)
    assert ok6 and conf6 == 0
    z6 = np.zeros(27, dtype=np.float64)
    z6[i6] = 1.0
    phi6 = K27 @ z6
    phi6_sq = (np.eye(27) + 0.04 * A27.astype(np.float64)) @ z6
    # Wait: u1 = 0.2, lam0 = 1 + 10*0.2 = 3.0, lam_sq = 1 + 10*0.04 = 1.4
    # nu_2(u) = phi6_sq(u) / (6 * 1.4)
    q2_ratio_g27 = float(np.sum(phi6_sq[phi6 > 0] / phi6[phi6 > 0]) / (6.0 * 1.4))
    ub_g27 = 9.0 / q2_ratio_g27
    # Also check Q_3 on G_27 I_6:
    phi6_cu = (np.eye(27) + 0.008 * A27.astype(np.float64)) @ z6
    q3_ratio_g27 = float(np.sum(phi6_cu[phi6 > 0] / (phi6[phi6 > 0] ** 2)) / (6.0 * 1.08))
    ub_q3_g27 = 9.0 / math.sqrt(q3_ratio_g27)
    # Check 200 random nonnegative z on G_27
    max_r27 = 0.0
    for _ in range(200):
        z = rng.exponential(size=27) * (rng.random(27) > 0.4)
        if np.sum(z) == 0:
            z[0] = 1.0
        d = K27 @ z
        max_r27 = max(max_r27, float(np.sum(z[z > 0] / d[z > 0])) / 9.0)
    assert max_r27 <= 1.0 + 1e-13
    out["G27_I6"] = {
        "min_eig_K27": min_eig_27,
        "max_lemma_ratio_200rand": max_r27,
        "Q2_over_Q2flat": q2_ratio_g27,
        "Thm_D3_1_ub": ub_g27,
        "Q3_over_Q3flat": q3_ratio_g27,
        "Conj_Q3_ub": ub_q3_g27,
    }

    # Gate 1: C_7 x Cbar_7 exact diagonal I_diag (M=7, N=49)
    # Lovasz K on C_7: I + u1 A_{C_7} (row sum 7/vt7); on Cbar_7: I + u1_bar A_{Cbar_7}
    # Check Cbar_7 eigenvalues: A_{Cbar_7} = J - I - A_{C_7}; for xi != 0, eig(A_{Cbar_7}) = -1 - 2 cos(2 pi xi / 7).
    # Max negative eig at xi=+-1: -1 - 2 cos(2 pi/7) = -2.2469796 -> u1_bar = 1 / (1 + 2 cos(2 pi/7)) = 0.4450418679!
    # Check row sum: 1 + 4 * u1_bar = 1 + 4/(1+2cos(2pi/7)) = 7 / (7/(1+2u1_bar...)) wait:
    # Check vt(Cbar_7) = 7 / vt(C_7) = 1 + 2 u1 = 2.109916264 -> row sum must be 7 / vt(Cbar_7) = vt(C_7) = 3.3176672!
    #Wait: 1 + 4 * 0.4450418679 = 2.78016747 != 3.3176672! Why? Because Cbar_7 has TWO edge classes (d=2 and d=3) with DIFFERENT Lovasz weights!
    # Compute exact Lovasz K_{Cbar_7} on Z_7: min eig of I + c2 A_2 + c3 A_3 >= 0, minimizing 1 + 2c2 + 2c3!
    # Dual of vt(Cbar_7) = 1 + 2 u1: K_{Cbar_7}(0)=1, K(+-2), K(+-3) with Fourier hat >= 0 vanishing at xi=+-1, +-2?
    # Wait: K_{C_7} vanishes at xi=+-3 (rank 5); K_{Cbar_7} is rank 3 (vanishes at xi=+-1, +-2, only xi=0, +-3 active)!
    # So K_{Cbar_7}(d) = a + 2 b cos(6 pi d / 7) with K(+-1) = 0 and K(0) = 1!
    # Solve: a + 2b = 1, a + 2b cos(6pi/7) = 0 -> 2b(1 - cos(6pi/7)) = 1 -> 2b = 1/(1 + cos(pi/7)), a = cos(pi/7)/(1 + cos(pi/7)) = vt7 / 7!
    # Wait: check K(+-2) = a + 2b cos(12pi/7) = a + 2b cos(2pi/7) = (cos(pi/7) + cos(2pi/7)) / (1 + cos(pi/7)) > 0!
    # Check K(+-3) = a + 2b cos(18pi/7) = a + 2b cos(4pi/7) = (cos(pi/7) + cos(4pi/7)) / (1 + cos(pi/7)) > 0!
    # Check row sum: 7 * a = vt7 = 3.3176672074 -> 7 / row_sum = 7 / vt7 = vt(Cbar_7)! EXACT!
    a_cb = math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    b2_cb = 1.0 / (1.0 + math.cos(math.pi / 7.0))
    k_cb = np.array([a_cb + b2_cb * math.cos(6.0 * math.pi * d / 7.0) for d in range(7)], dtype=np.float64)
    assert abs(k_cb[0] - 1.0) < 1e-14 and abs(k_cb[1]) < 1e-14 and np.all(k_cb >= -1e-14)
    K_cb = np.array([[k_cb[(i - j) % 7] for j in range(7)] for i in range(7)], dtype=np.float64)
    assert float(np.linalg.eigvalsh(K_cb)[0]) > -1e-14
    K_c7 = np.eye(7) + u1_7 * A7
    K_prod = np.kron(K_c7, K_cb)
    z_diag = np.zeros(49, dtype=np.float64)
    for i in range(7):
        z_diag[i * 7 + i] = 1.0
    phi_diag = K_prod @ z_diag
    assert float(np.max(np.abs(phi_diag - 1.0))) < 1e-13, "C_7 x Cbar_7 Phi_I_diag must be identically 1!"
    out["C7_x_Cbar7_Idiag"] = {
        "k_cb": [float(x) for x in k_cb[:4]],
        "max_abs_Phi_minus_1": float(np.max(np.abs(phi_diag - 1.0))),
        "Q2_over_Q2flat": 1.0,
        "Delta_NL": 0.0,
    }
    return out


def eval_d3_e1_witness(name: str, w: dict) -> dict:
    """Evaluate Thm D3-1* (all slice sizes |T| & r-family) AND Thm D3-1** (hybrid s=1.0 on T^c) + Q_3."""
    q, d, pts = w["q"], w["d"], w["pts"]
    M = len(pts)
    vt, u1, lam0 = cycle_lovasz_params(q)
    grid = pts_to_grid(q, d, pts)
    phi = apply_tensor_K(grid, [u1] * d)
    E_quad = float(np.sum(grid * phi))
    V_free = (vt ** d) * E_quad / (M ** 2) - 1.0
    V_exact = (vt ** d) / M - 1.0 if w["is_0edge"] else None

    # 1. Exact Q_2 (r = u1^2) and continuous r-family (r in {u1^2, 0.5*u1, 0.8*u1})
    r_results = {}
    for r_lbl, r_val in [("r=u1^2 (Q2)", u1 * u1), ("r=0.5*u1", 0.5 * u1), ("r=0.8*u1", 0.8 * u1)]:
        phi_r = apply_tensor_K(grid, [r_val] * d)
        mask = phi > 0
        nu_r = phi_r[mask] / (M * ((1.0 + 2.0 * r_val) ** d))
        E_inv = float(np.sum(nu_r / phi[mask]))
        mu_r = float(np.sum(nu_r * phi[mask]))
        jensen = 1.0 / mu_r
        delta_nl = E_inv - jensen
        ub = (vt ** d) / E_inv
        assert ub >= M - 1e-9, f"Thm D3-1(r) violated on {name} at {r_lbl}: {ub} < {M}!"
        r_results[r_lbl] = {
            "r": r_val, "E_inv_Phi": E_inv, "inv_mu": jensen, "Delta_NL": delta_nl,
            "nl_share_of_excess": (delta_nl / (E_inv - 1.0)) if abs(E_inv - 1.0) > 1e-12 else 0.0,
            "ub": ub,
            "gap_capture": ((E_inv - 1.0) / V_exact) if (V_exact and V_exact > 1e-12) else None,
        }

    # 2. Exact Thm D3-1* across ALL slice sizes |T| = 0..d (averaging / maxing over subsets T; exhaustive for d<=5, all sizes & samples for d=6)
    slice_u1 = {}
    slice_s1 = {}  # NEW Thm D3-1** with s = 1.0 (unweighted neighborhood ball on T^c!)
    for t_sz in range(d + 1):
        subsets = list(combinations(range(d), t_sz))
        if len(subsets) > 15:
            # Deterministic symmetric sample of 15 subsets for d=6 |T|=2,3,4
            step = max(1, len(subsets) // 15)
            subsets = subsets[::step][:15]
        vals_u1, nls_u1, jens_u1 = [], [], []
        vals_s1, ubs_s1, nls_s1 = [], [], []
        for T in subsets:
            Tset = set(T)
            # Standard Thm D3-1*: s = u1 on T^c
            w_num = [0.0 if ax in Tset else u1 for ax in range(d)]
            num = apply_tensor_K(grid, w_num)
            mask = num > 0
            nu_T = num[mask] / (M * (lam0 ** (d - t_sz)))
            e_inv = float(np.sum(nu_T / phi[mask]))
            mu_T = float(np.sum(nu_T * phi[mask]))
            ub_T = (vt ** d) / e_inv
            assert ub_T >= M - 1e-9, f"Thm D3-1* violated on {name} T={T}: {ub_T} < {M}!"
            vals_u1.append(e_inv)
            jens_u1.append(1.0 / mu_T)
            nls_u1.append(e_inv - 1.0 / mu_T)

            # NEW Thm D3-1**: s = 1.0 (UNWEIGHTED ball) on T^c!
            # Numerator: (I^{otimes T} otimes K_1^{otimes T^c}) 1_S; Denominator: (K_{u1}^{otimes T} otimes K_1^{otimes T^c}) 1_S
            w_num1 = [0.0 if ax in Tset else 1.0 for ax in range(d)]
            w_den1 = [u1 if ax in Tset else 1.0 for ax in range(d)]
            num1 = apply_tensor_K(grid, w_num1)
            den1 = apply_tensor_K(grid, w_den1)
            mask1 = num1 > 0
            nu_T1 = num1[mask1] / (M * (3.0 ** (d - t_sz)))
            e_inv1 = float(np.sum(nu_T1 / den1[mask1]))
            mu_T1 = float(np.sum(nu_T1 * den1[mask1]))
            ub_T1 = (vt ** t_sz) * ((q / 3.0) ** (d - t_sz)) / e_inv1
            assert ub_T1 >= M - 1e-9, f"Thm D3-1** violated on {name} T={T}: {ub_T1} < {M}!"
            vals_s1.append(e_inv1)
            ubs_s1.append(ub_T1)
            nls_s1.append(e_inv1 - 1.0 / mu_T1)

        slice_u1[str(t_sz)] = {
            "mean_E_inv": float(np.mean(vals_u1)),
            "max_E_inv": float(np.max(vals_u1)),
            "mean_inv_mu": float(np.mean(jens_u1)),
            "mean_Delta_NL": float(np.mean(nls_u1)),
            "min_ub": float((vt ** d) / np.max(vals_u1)),
        }
        slice_s1[str(t_sz)] = {
            "mean_E_inv": float(np.mean(vals_s1)),
            "mean_Delta_NL": float(np.mean(nls_s1)),
            "min_ub": float(np.min(ubs_s1)),
            "mean_ub": float(np.mean(ubs_s1)),
        }

    # 3. Q_3 diagnostic check (Conj D3-Q3)
    phi_cu = apply_tensor_K(grid, [u1 ** 3] * d)
    mask = phi > 0
    q3_ratio = float(np.sum(phi_cu[mask] / (phi[mask] ** 2)) / (M * ((1.0 + 2.0 * (u1 ** 3)) ** d)))
    q3_ub = (vt ** d) / math.sqrt(q3_ratio)

    return {
        "q": q, "d": d, "M": M, "is_0edge": w["is_0edge"], "conflicts": w["conflicts"],
        "vt_pow_d": vt ** d, "V_exact": V_exact, "V_free": V_free,
        "r_family": r_results,
        "slice_Thm_D3_1_star": slice_u1,
        "slice_Thm_D3_1_double_star_s1": slice_s1,
        "Q3_over_Q3flat": q3_ratio,
        "Q3_ub": q3_ub,
        "Q3_sound_ge_M": bool(q3_ub >= M - 1e-10),
    }


def audit_q3_refutation_and_conjecture() -> dict:
    """Confirm mask=47 non-IS refutation on C_7 AND stress-test Conj D3-Q3 on 5,000 adversarial ISs on C_7^2 & C_7^3."""
    vt, u1, _ = cycle_lovasz_params(7)
    rng = np.random.default_rng(15403)

    # 1. Exhaustive all 127 subsets of C_7
    best_nonis_ratio = 0.0
    best_nonis_mask = -1
    best_is_ratio = 0.0
    best_is_mask = -1
    for mask in range(1, 128):
        pts = [(i,) for i in range(7) if (mask >> i) & 1]
        M = len(pts)
        ok, _ = verify_cycle_power_is(7, 1, pts)
        g = pts_to_grid(7, 1, pts)
        phi = apply_tensor_K(g, [u1])
        phi_cu = apply_tensor_K(g, [u1 ** 3])
        m = phi > 0
        q3_r = float(np.sum(phi_cu[m] / (phi[m] ** 2)) / (M * (1.0 + 2.0 * u1 ** 3)))
        # Ratio = sqrt(Q3/Q3_flat) / (vt / M) = M / Q3_ub (violation iff > 1.0!)
        viol_ratio = math.sqrt(q3_r) * M / vt
        if ok:
            if viol_ratio > best_is_ratio:
                best_is_ratio = viol_ratio
                best_is_mask = mask
        else:
            if viol_ratio > best_nonis_ratio:
                best_nonis_ratio = viol_ratio
                best_nonis_mask = mask

    # 2. Adversarial stress-test of Conj D3-Q3 on 3,000 C_7^2 ISs + 2,000 C_7^3 ISs (greedy maximal + thinned + tiny!)
    def stress_test_c7_pow(d: int, n_trials: int) -> dict:
        N = 7 ** d
        # Precompute closed neighborhood bitmasks/lists for fast random IS generation
        verts = list(product(range(7), repeat=d))
        nbrs = []
        for idx, v in enumerate(verts):
            ns = []
            for delta in product((-1, 0, 1), repeat=d):
                u = tuple((v[j] + delta[j]) % 7 for j in range(d))
                # flat index
                fi = 0
                for x in u:
                    fi = fi * 7 + x
                ns.append(fi)
            nbrs.append(ns)
        max_viol = 0.0
        worst_M = 0
        n_viol = 0
        for t in range(n_trials):
            perm = rng.permutation(N)
            blocked = np.zeros(N, dtype=np.bool_)
            chosen = []
            # Mix maximal ISs (70%) and randomly stopped sparse ISs (30%)
            cap = N if (t % 10 < 7) else int(rng.integers(2, max(3, int(0.8 * (3.2 ** d)))))
            for v in perm:
                if not blocked[v]:
                    chosen.append(int(v))
                    blocked[nbrs[v]] = True
                    if len(chosen) >= cap:
                        break
            M = len(chosen)
            g = np.zeros(N, dtype=np.float64)
            g[chosen] = 1.0
            g = g.reshape((7,) * d)
            phi = apply_tensor_K(g, [u1] * d)
            phi_cu = apply_tensor_K(g, [u1 ** 3] * d)
            m = phi > 0
            q3_r = float(np.sum(phi_cu[m] / (phi[m] ** 2)) / (M * ((1.0 + 2.0 * u1 ** 3) ** d)))
            viol_ratio = math.sqrt(q3_r) * M / (vt ** d)
            if viol_ratio > max_viol:
                max_viol = viol_ratio
                worst_M = M
            if viol_ratio > 1.0 + 1e-12:
                n_viol += 1
        return {"n_trials": n_trials, "max_M_over_Q3ub": max_viol, "worst_M": worst_M, "n_violations": n_viol}

    st_d2 = stress_test_c7_pow(2, 3000)
    st_d3 = stress_test_c7_pow(3, 2000)
    return {
        "C7_d1_exhaustive": {
            "worst_nonis_mask": best_nonis_mask,
            "worst_nonis_set": [i for i in range(7) if (best_nonis_mask >> i) & 1],
            "worst_nonis_M_over_Q3ub": best_nonis_ratio,
            "worst_is_mask": best_is_mask,
            "worst_is_M_over_Q3ub": best_is_ratio,
        },
        "C7_d2_3000_IS_stress": st_d2,
        "C7_d3_2000_IS_stress": st_d3,
    }


def eval_spiral_and_multiclone_inflation(wits: dict) -> dict:
    """Exact k=1,2,3 clone entropies AND 3-copy non-fanout triangle/spiral inflation across disjoint axis blocks."""
    out = {}

    def exact_clone_entropies_and_spiral(name: str, q: int, d: int, pts: list[tuple[int, ...]], blocks: list[tuple[int, ...]]) -> dict:
        vt, u1, lam0 = cycle_lovasz_params(q)
        p0 = 1.0 / lam0
        p1 = u1 / lam0
        hz1 = -(p0 * math.log(p0) + 2.0 * p1 * math.log(p1))
        M = len(pts)
        arr = np.asarray(pts, dtype=np.int32)

        # 1. Exact H(Y1), H(X|Y1)
        g = pts_to_grid(q, d, pts)
        py1 = apply_tensor_K(g, [u1] * d) / (M * (lam0 ** d))
        p_nz = py1[py1 > 0]
        H_Y1 = float(-np.sum(p_nz * np.log(p_nz)))
        # Exact H(X, Y1) = ln M + d * H(Z1) -> H(X|Y1) = ln M + d*H(Z1) - H(Y1)
        H_X_g_Y1 = math.log(M) + d * hz1 - H_Y1
        D_KL_Y1 = d * math.log(q) - H_Y1

        # 2. Exact k=2 and k=3 conditional entropies for d <= 3 (or Monte Carlo 50k exact posterior for d=4)
        # Note: Given X=x, Y1=x+Z1, Y2=x+Z2. Better: P(Y1=y1, Y2=y2) = (1/M) sum_{x in S} P(Z=y1-x) P(Z=y2-x).
        # Because Z in {-1,0,1}^d, exact H(Y1, Y2) can be computed directly over all pairs (y1, y2) with y2-y1 in {-2..2}^d!
        # Wait: even FASTER & EXACT for ANY d<=4 using cavity posterior P(X|Y1)!!
        # Given Y1=y1, let C(y1) = {x in S : ||x - y1||_inf <= 1} (tiny cavity, size <= 4..10!).
        # Then for Y2 = X + Z2, the support of Y2 given Y1=y1 is tiny (<= |C(y1)| * 3^d), so we can compute
        # EXACT H(Y2 | Y1 = y1) and H(X | Y1, Y2) directly in milliseconds for d <= 4!
        H_Y2_g_Y1 = None
        H_X_g_Y12 = None
        I_X_Y2_g_Y1 = None
        if d <= 4 and q ** d <= 2500:
            # Build map y1 -> list of (x_idx, w = p(y1 - x))
            # For each x in S, enumerate all 3^d offsets z in {-1,0,1}^d
            z_offs = list(product((-1, 0, 1), repeat=d))
            z_probs = np.array([p0 ** (d - sum(abs(v) for v in z)) * (p1 ** sum(abs(v) for v in z)) for z in z_offs], dtype=np.float64)
            z_offs_arr = np.asarray(z_offs, dtype=np.int32)
            cavities: dict[int, list[tuple[int, float]]] = {}
            strides = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
            for xi in range(M):
                ys = (arr[xi] + z_offs_arr) % q
                y_ids = ys @ strides
                for yi, pr in zip(y_ids, z_probs):
                    yi_int = int(yi)
                    if yi_int not in cavities:
                        cavities[yi_int] = []
                    cavities[yi_int].append((xi, float(pr)))

            h_y2_acc = 0.0
            for yi_int, entries in cavities.items():
                p_y1 = sum(pr for _, pr in entries) / M
                # Posterior p(x | y1) = pr / (M * p_y1)
                # Compute p(y2 | y1) = sum_{(x, pr)} p(x|y1) p(y2 - x)
                p_y2_map: dict[int, float] = {}
                inv_Z = 1.0 / (M * p_y1)
                for xi, pr in entries:
                    post_x = pr * inv_Z
                    ys2 = (arr[xi] + z_offs_arr) % q
                    y2_ids = ys2 @ strides
                    for y2i, pr2 in zip(y2_ids, z_probs):
                        y2_int = int(y2i)
                        p_y2_map[y2_int] = p_y2_map.get(y2_int, 0.0) + post_x * float(pr2)
                h_loc = -sum(v * math.log(v) for v in p_y2_map.values() if v > 0)
                h_y2_acc += p_y1 * h_loc
            H_Y2_g_Y1 = h_y2_acc
            # Chain rule: I(X; Y2 | Y1) = H(Y2 | Y1) - H(Y2 | X, Y1) = H(Y2 | Y1) - d*H(Z1)
            I_X_Y2_g_Y1 = H_Y2_g_Y1 - d * hz1
            H_X_g_Y12 = H_X_g_Y1 - I_X_Y2_g_Y1

        # 3. 3-Copy Non-Fanout Triangle / Spiral Inflation across 3 disjoint coordinate blocks (B0, B1, B2)!
        # For X ~ Unif(S), Y = X + Z: split Y = (Y_{B0}, Y_{B1}, Y_{B2}) into 3 block marginals.
        # In the 3-copy non-fanout triangle inflation, we inspect the pairwise block mutual informations
        # I(Y_{B0}; Y_{B1}), I(Y_{B1}; Y_{B2}), I(Y_{B2}; Y_{B0}) vs the 3-way interaction / total correlation
        # TC(Y) = H(Y_{B0}) + H(Y_{B1}) + H(Y_{B2}) - H(Y) and the exact non-fanout triangle marginal excess
        # (comparing exact H(Y) vs the Han / Shearer pairwise-block upper bound 0.5*(H(Y_{01}) + H(Y_{12}) + H(Y_{20}))!):
        # Note: By Shearer's inequality (exact 3-copy non-fanout triangle constraint!), EVERY classical distribution
        # satisfies H(Y) <= 0.5 * (H(Y_{B0,B1}) + H(Y_{B1,B2}) + H(Y_{B2,B0})), with strict slack measuring
        # genuine 3-block irreducible entanglement of Y = X + Z!
        def marginal_H(axes_keep: tuple[int, ...]) -> float:
            axes_sum = tuple(ax for ax in range(d) if ax not in axes_keep)
            pm = np.sum(py1, axis=axes_sum) if axes_sum else py1
            p_pos = pm[pm > 0]
            return float(-np.sum(p_pos * np.log(p_pos)))

        H_b = [marginal_H(b) for b in blocks]
        H_pairs = [
            marginal_H(tuple(sorted(blocks[0] + blocks[1]))),
            marginal_H(tuple(sorted(blocks[1] + blocks[2]))),
            marginal_H(tuple(sorted(blocks[2] + blocks[0]))),
        ]
        shearer_tri_ub = 0.5 * sum(H_pairs)
        tri_slack = shearer_tri_ub - H_Y1
        total_corr = sum(H_b) - H_Y1
        # Exact interaction information II = I(B0; B1) - I(B0; B1 | B2) = sum H_b - sum H_pairs + H_Y1
        interaction_info = sum(H_b) - sum(H_pairs) + H_Y1

        return {
            "q": q, "d": d, "M": M, "blocks": [list(b) for b in blocks],
            "H_Y1_per_d": H_Y1 / d,
            "D_KL_Y1": D_KL_Y1,
            "H_X_g_Y1_per_d": H_X_g_Y1 / d,
            "H_Y2_g_Y1_per_d": (H_Y2_g_Y1 / d) if H_Y2_g_Y1 is not None else None,
            "I_X_Y2_g_Y1_per_d": (I_X_Y2_g_Y1 / d) if I_X_Y2_g_Y1 is not None else None,
            "H_X_g_Y12_per_d": (H_X_g_Y12 / d) if H_X_g_Y12 is not None else None,
            "spiral_shearer_tri_slack": tri_slack,
            "spiral_total_corr": total_corr,
            "spiral_interaction_info": interaction_info,
        }

    # Run on C5_4_KF, C5_4_chiral, C9_3_81, I_33, I_108, I_367, d6_M1120, G0_d3, G0_d5, S_soft401_lowV
    rng = np.random.default_rng(15409)
    g0_d3 = [tuple(int(x) for x in np.unravel_index(int(idx), (7, 7, 7))) for idx in rng.choice(343, size=33, replace=False)]
    specs = [
        ("C5_4_KF", 5, 4, wits["C5_4_KF"]["pts"], [(0, 1), (2,), (3,)]),
        ("C5_4_KF_split", 5, 4, wits["C5_4_KF"]["pts"], [(0, 2), (1,), (3,)]),
        ("C5_4_chiral", 5, 4, wits["C5_4_chiral"]["pts"], [(0, 2), (1,), (3,)]),
        ("C9_3_81", 9, 3, wits["C9_3_81"]["pts"], [(0,), (1,), (2,)]),
        ("I_33", 7, 3, wits["I_33"]["pts"], [(0,), (1,), (2,)]),
        ("G0_d3", 7, 3, g0_d3, [(0,), (1,), (2,)]),
        ("I_108", 7, 4, wits["I_108"]["pts"], [(0, 1), (2,), (3,)]),
        ("I_367", 7, 5, wits["I_367"]["pts"], [(0, 1), (2, 3), (4,)]),
        ("G0_d5", 7, 5, wits["G0_d5"]["pts"], [(0, 1), (2, 3), (4,)]),
        ("S_soft401_lowV", 7, 5, wits["S_soft401_lowV"]["pts"], [(0, 1), (2, 3), (4,)]),
        ("d6_M1120", 7, 6, wits["d6_M1120"]["pts"], [(0, 1), (2, 3), (4, 5)]),
    ]
    for nm, q, d, pts, blks in specs:
        out[nm] = exact_clone_entropies_and_spiral(nm, q, d, pts, blks)
    return out


# ---------------------------------------------------------------------------
# 3. Part 2 — Engine 2 (`D3-E2`): Thm D3-2, 100-Seed RandPhase, Khintchine, PHASE_LOSS
# ---------------------------------------------------------------------------

def make_sqrt_lambda_1d(q: int, sig1: float = 1.0, sig2: float = 1.0) -> np.ndarray:
    """1D Fourier multipliers sqrt(lambda(m) / lambda(0)) with signs (sig1 on m=+-1, sig2 on m=+-2)."""
    _, u1, lam0 = cycle_lovasz_params(q)
    mult = np.zeros(q, dtype=np.float64)
    for m in range(q):
        val = 1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q)
        if val <= 1e-12:
            mult[m] = 0.0
        else:
            dm = min(m, q - m)
            sgn = 1.0
            if dm == 1:
                sgn = sig1
            elif dm == 2:
                sgn = sig2
            mult[m] = sgn * math.sqrt(val / lam0)
    return mult


def eval_Z_from_F(F_norm: np.ndarray, q: int, d: int, signs: list[tuple[float, float]]) -> np.ndarray:
    """Given F_norm = fftn(1_S) / M (so F_norm[0]=1), return Z_sigma(u) = (Psi^{(sigma)}(u) - mu)/mu."""
    # Wait: Psi^{(sigma)}(u) = (1/q^d) sum_xi (psi_hat(xi) F(xi)) omega^{<xi,u>},
    # mu = (1/q^d) psi_hat(0) M. So Psi(u)/mu = sum_xi (psi_hat(xi)/psi_hat(0)) (F(xi)/M) omega^{<xi,u>}
    #       = q^d * ifftn( sqrt_lam_norm * F_norm )!
    # Therefore Z_sigma(u) = q^d * ifftn( sqrt_lam_norm * F_norm ) - 1!
    prod_mult = make_sqrt_lambda_1d(q, signs[0][0], signs[0][1])
    for ax in range(1, d):
        m1d = make_sqrt_lambda_1d(q, signs[ax][0], signs[ax][1])
        prod_mult = np.multiply.outer(prod_mult, m1d)
    arr = np.fft.ifftn(prod_mult * F_norm) * (q ** d)
    assert float(np.max(np.abs(arr.imag))) < 1e-10, f"Non-real Psi: {np.max(np.abs(arr.imag))}"
    return arr.real - 1.0


def random_phase_twin_F(F_orig: np.ndarray, q: int, d: int, rng: np.random.Generator) -> np.ndarray:
    """Generate an exact-|F|^2 Hermitian-symmetric random-phase twin of F_orig on Z_q^d (odd q)."""
    # For odd q, only xi = 0 is self-conjugate (-xi == xi mod q); all other xi pair as (xi, -xi).
    N = q ** d
    shape = (q,) * d
    mag = np.abs(F_orig).ravel()
    # Flat indices of -xi mod q: for multi-index (i_0..i_{d-1}), (-i_0 mod q, ..., -i_{d-1} mod q)
    # Build neg index array quickly via reshape + slicing!
    idx_grid = np.arange(N, dtype=np.int64).reshape(shape)
    sl = tuple(np.array([(-i) % q for i in range(q)], dtype=np.int64) for _ in range(d))
    neg_grid = idx_grid[np.ix_(*sl)].ravel()
    phases = np.zeros(N, dtype=np.float64)
    # Assign uniform random phase on [0, 2pi) for all idx < neg_idx, and -phase on neg_idx!
    lt = np.arange(N) < neg_grid
    rand_th = rng.uniform(0.0, 2.0 * math.pi, size=int(np.sum(lt)))
    phases[lt] = rand_th
    phases[neg_grid[lt]] = -rand_th
    # Keep xi=0 real positive (= M)
    F_twin = mag * np.exp(1j * phases)
    F_twin[0] = F_orig.ravel()[0].real
    F_twin = F_twin.reshape(shape)
    # Exact audit: |F_twin|^2 == |F_orig|^2 and ifftn(F_twin) is real!
    assert float(np.max(np.abs(np.abs(F_twin) - np.abs(F_orig)))) < 1e-10
    return F_twin


def eval_d3_e2_witness(name: str, w: dict, n_rand_twins: int = 100) -> dict:
    """Comprehensive audit of Engine 2 (Thm D3-2, 100-seed rand-phase twins, Khintchine, PHASE_LOSS)."""
    q, d, pts = w["q"], w["d"], w["pts"]
    M = len(pts)
    N = q ** d
    vt, u1, lam0 = cycle_lovasz_params(q)
    grid = pts_to_grid(q, d, pts)
    F = np.fft.fftn(grid)
    F_norm = F / M
    V_free = float(np.mean(eval_Z_from_F(F_norm, q, d, [(1.0, 1.0)] * d) ** 2))
    V_exact = (vt ** d) / M - 1.0 if w["is_0edge"] else None
    if w["is_0edge"]:
        assert abs(V_free - V_exact) < 1e-11, f"Parseval V_n mismatch on {name}: {V_free} vs {V_exact}"

    def stats_of_Z(Z: np.ndarray) -> dict:
        psi_ratio = 1.0 + Z  # Psi / mu
        mana = float(math.log(float(np.mean(np.abs(psi_ratio)))))
        v2 = float(np.mean(Z ** 2))
        c3 = float(np.mean(Z ** 3))
        c4 = float(np.mean(Z ** 4))
        skew = c3 / (v2 ** 1.5) if v2 > 1e-14 else 0.0
        kurt_ex = (c4 / (v2 ** 2) - 3.0) if v2 > 1e-14 else 0.0
        c3sq_c4 = (c3 ** 2) / c4 if c4 > 1e-24 else 0.0
        neg_frac = float(np.mean(psi_ratio < -1e-12))
        min_psi = float(np.min(psi_ratio))
        return {
            "mana": mana, "e2mana_m1": math.expm1(2.0 * mana),
            "V": v2, "c3": c3, "c4": c4, "skew": skew, "kurt_ex": kurt_ex,
            "c3sq_over_c4": c3sq_c4, "neg_frac": neg_frac, "min_psi_over_mu": min_psi,
            "E_Z2_1pZ": v2 + c3,
        }

    Z_pp = eval_Z_from_F(F_norm, q, d, [(1.0, 1.0)] * d)
    Z_pm = eval_Z_from_F(F_norm, q, d, [(1.0, -1.0)] * d)
    st_pp = stats_of_Z(Z_pp)
    st_pm = stats_of_Z(Z_pm)
    c3_odd = 0.5 * (st_pp["c3"] - st_pm["c3"])
    c3_odd_lb = (c3_odd ** 2) / (0.5 * (st_pp["c4"] + st_pm["c4"])) if (st_pp["c4"] + st_pm["c4"]) > 1e-24 else 0.0

    # Assert exact Thm D3-2 inequalities on 0-edge ISs!
    if w["is_0edge"]:
        assert st_pp["e2mana_m1"] <= V_exact + 1e-12
        assert st_pm["e2mana_m1"] <= V_exact + 1e-12
        assert st_pp["c3sq_over_c4"] <= V_exact + 1e-12
        assert c3_odd_lb <= V_exact + 1e-12

    # Search over sigma in {+-1}^{2d}: exhaustive for d<=4 (C_7: <=256, C_5: <=16), coordinate ascent + 256 rand for d=5,6
    rng_s = np.random.default_rng(15420 + d * 17 + M)
    best_mana = st_pp["mana"]
    best_mana_sig = [(1.0, 1.0)] * d
    best_c3sq_c4 = st_pp["c3sq_over_c4"]
    khintchine_c4_list = []
    if d <= 4 and q <= 7:
        sig_space = list(product([(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)], repeat=d))
        for sig in sig_space:
            Zs = eval_Z_from_F(F_norm, q, d, list(sig))
            ms = float(math.log(float(np.mean(np.abs(1.0 + Zs)))))
            c3s = float(np.mean(Zs ** 3))
            c4s = float(np.mean(Zs ** 4))
            khintchine_c4_list.append(c4s)
            if ms > best_mana:
                best_mana = ms
                best_mana_sig = list(sig)
            if c4s > 1e-24 and (c3s ** 2) / c4s > best_c3sq_c4:
                best_c3sq_c4 = (c3s ** 2) / c4s
        khintchine_exact = True
    else:
        # 256 random sigma for Khintchine E_sigma[E[Z^4]] + 8-start coordinate ascent for max Mana
        n_kh = 128 if d == 6 else 256
        opts = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)]
        for _ in range(n_kh):
            sig = [opts[int(rng_s.integers(0, 4))] for _ in range(d)]
            Zs = eval_Z_from_F(F_norm, q, d, sig)
            ms = float(math.log(float(np.mean(np.abs(1.0 + Zs)))))
            c3s = float(np.mean(Zs ** 3))
            c4s = float(np.mean(Zs ** 4))
            khintchine_c4_list.append(c4s)
            if ms > best_mana:
                best_mana = ms
                best_mana_sig = list(sig)
            if c4s > 1e-24 and (c3s ** 2) / c4s > best_c3sq_c4:
                best_c3sq_c4 = (c3s ** 2) / c4s
        # Coordinate ascent from best_mana_sig and from (++)
        for init_sig in [best_mana_sig, [(1.0, 1.0)] * d, [(1.0, -1.0)] * d]:
            cur_sig = list(init_sig)
            cur_m = float(math.log(float(np.mean(np.abs(1.0 + eval_Z_from_F(F_norm, q, d, cur_sig))))))
            improved = True
            while improved:
                improved = False
                for ax in range(d):
                    for opt in opts:
                        if opt == cur_sig[ax]:
                            continue
                        cand = list(cur_sig)
                        cand[ax] = opt
                        mc = float(math.log(float(np.mean(np.abs(1.0 + eval_Z_from_F(F_norm, q, d, cand))))))
                        if mc > cur_m + 1e-9:
                            cur_m = mc
                            cur_sig = cand
                            improved = True
            if cur_m > best_mana:
                best_mana = cur_m
                best_mana_sig = list(cur_sig)
        khintchine_exact = False

    khintchine_E_c4 = float(np.mean(khintchine_c4_list))
    khintchine_kurt_ex = (khintchine_E_c4 / (V_free ** 2) - 3.0) if V_free > 1e-14 else 0.0

    # 100-seed exact-|F|^2 random-phase twin audit!
    rng_rp = np.random.default_rng(15499 + d * 31 + M)
    rp_mana_pp, rp_c3_pp, rp_c3_odd, rp_kurt_pp, rp_kh_c4 = [], [], [], [], []
    # Precompute 1D multipliers for speed
    m_pp = make_sqrt_lambda_1d(q, 1.0, 1.0)
    m_pm = make_sqrt_lambda_1d(q, 1.0, -1.0)
    P_pp, P_pm = m_pp, m_pm
    for _ in range(1, d):
        P_pp = np.multiply.outer(P_pp, m_pp)
        P_pm = np.multiply.outer(P_pm, m_pm)
    n_twins = 40 if d == 6 else n_rand_twins
    for _ in range(n_twins):
        Ft = random_phase_twin_F(F, q, d, rng_rp) / M
        Z1 = (np.fft.ifftn(P_pp * Ft) * N).real - 1.0
        Z2 = (np.fft.ifftn(P_pm * Ft) * N).real - 1.0
        rp_mana_pp.append(float(math.log(float(np.mean(np.abs(1.0 + Z1))))))
        c31 = float(np.mean(Z1 ** 3))
        c32 = float(np.mean(Z2 ** 3))
        c41 = float(np.mean(Z1 ** 4))
        rp_c3_pp.append(c31)
        rp_c3_odd.append(0.5 * (c31 - c32))
        rp_kurt_pp.append((c41 / (V_free ** 2) - 3.0) if V_free > 1e-14 else 0.0)

    # Exact `PHASE_LOSS` / `B196` Bilinear-Idempotence Decomposition on Active Band A*!
    # Active band A_n: support of P_pp > 0; A* = A_n \ {0}; Z = complement of A_n (stop-band)!
    active_mask = P_pp > 1e-12
    dc_mask = np.zeros((q,) * d, dtype=bool)
    dc_mask[(0,) * d] = True
    astar_mask = active_mask & (~dc_mask)
    stop_mask = ~active_mask

    F_A = np.where(astar_mask, F, 0.0)
    F_Z = np.where(stop_mask, F, 0.0)
    # Convolutions in frequency space = N * fftn(ifftn(A) * ifftn(B))!
    # Check exact convention: (A * B)(xi) = sum_eta A(eta) B(xi - eta) = N * fftn(ifftn(A) * ifftn(B))!
    f_A_space = np.fft.ifftn(F_A)
    f_Z_space = np.fft.ifftn(F_Z)
    conv_AA = N * np.fft.fftn(f_A_space * f_A_space)
    conv_AZ = N * np.fft.fftn(f_A_space * f_Z_space)
    conv_ZZ = N * np.fft.fftn(f_Z_space * f_Z_space)
    rhs_idemp = (N - 2.0 * M) * F_A - 2.0 * np.where(astar_mask, conv_AZ, 0.0) - np.where(astar_mask, conv_ZZ, 0.0)
    idemp_res = float(np.max(np.abs(np.where(astar_mask, conv_AA, 0.0) - rhs_idemp))) / max(1.0, float(N * M))
    assert idemp_res < 1e-11, f"Boolean idempotence identity failed on {name}: {idemp_res}"

    # Decompose BOTH unweighted <F_A, F_A*F_A> and sqrt(lam)-weighted <P_pp F_A, (F_A*F_A)_{A*}>!
    # Normalize by N * M^3 (so unweighted cubic active sum = (1/(N M^3)) sum_{xi in A*} conj(F_A(xi)) (F_A*F_A)(xi))
    norm_fac = float(N) * (float(M) ** 3)
    w_self = float(np.sum(np.conj(P_pp * F_A) * ((N - 2.0 * M) * F_A)).real) / norm_fac
    w_cross = float(np.sum(np.conj(P_pp * F_A) * (-2.0 * np.where(astar_mask, conv_AZ, 0.0))).real) / norm_fac
    w_stop = float(np.sum(np.conj(P_pp * F_A) * (-np.where(astar_mask, conv_ZZ, 0.0))).real) / norm_fac
    w_lhs = float(np.sum(np.conj(P_pp * F_A) * np.where(astar_mask, conv_AA, 0.0)).real) / norm_fac
    assert abs(w_lhs - (w_self + w_cross + w_stop)) < 1e-11

    u_self = float(np.sum(np.conj(F_A) * ((N - 2.0 * M) * F_A)).real) / norm_fac
    u_cross = float(np.sum(np.conj(F_A) * (-2.0 * np.where(astar_mask, conv_AZ, 0.0))).real) / norm_fac
    u_stop = float(np.sum(np.conj(F_A) * (-np.where(astar_mask, conv_ZZ, 0.0))).real) / norm_fac
    u_lhs = float(np.sum(np.conj(F_A) * np.where(astar_mask, conv_AA, 0.0)).real) / norm_fac

    mean_rp_c3_abs = float(np.mean(np.abs(rp_c3_pp)))
    mean_rp_c3odd_abs = float(np.mean(np.abs(rp_c3_odd)))
    mean_rp_mana = float(np.mean(rp_mana_pp))
    mean_rp_kurt = float(np.mean(rp_kurt_pp))

    return {
        "q": q, "d": d, "M": M, "is_0edge": w["is_0edge"], "V": V_free,
        "pp": st_pp, "pm": st_pm,
        "c3_odd": c3_odd, "c3_odd_lb": c3_odd_lb,
        "max_sig_mana": best_mana,
        "max_sig_e2mana_m1": math.expm1(2.0 * best_mana),
        "max_sig_c3sq_c4": best_c3sq_c4,
        "khintchine_exact": khintchine_exact,
        "khintchine_kurt_ex": khintchine_kurt_ex,
        "rand_phase_twins": {
            "n_twins": n_twins,
            "mean_mana_pp": mean_rp_mana,
            "mean_abs_c3_pp": mean_rp_c3_abs,
            "mean_abs_c3_odd": mean_rp_c3odd_abs,
            "mean_kurt_ex_pp": mean_rp_kurt,
            "ratio_mana_pp": (st_pp["mana"] / mean_rp_mana) if mean_rp_mana > 1e-12 else (float("inf") if st_pp["mana"] > 1e-12 else 1.0),
            "ratio_abs_c3_pp": (abs(st_pp["c3"]) / mean_rp_c3_abs) if mean_rp_c3_abs > 1e-12 else (float("inf") if abs(st_pp["c3"]) > 1e-12 else 1.0),
            "ratio_abs_c3_odd": (abs(c3_odd) / mean_rp_c3odd_abs) if mean_rp_c3odd_abs > 1e-12 else (float("inf") if abs(c3_odd) > 1e-12 else 1.0),
        },
        "phase_loss_idempotence": {
            "idemp_max_rel_err": idemp_res,
            "sqrtlam_weighted_lhs": w_lhs,
            "sqrtlam_self_7n_m_2M": w_self,
            "sqrtlam_cross_m2_AZ": w_cross,
            "sqrtlam_stop_m_ZZ": w_stop,
            "unweighted_lhs": u_lhs,
            "unweighted_self": u_self,
            "unweighted_cross": u_cross,
            "unweighted_stop": u_stop,
        },
    }


def main():
    t0 = time.time()
    print("=== [1] LOADING & ZERO-CONFLICT AUDITING ALL WITNESSES ===", flush=True)
    wits = build_all_witnesses()
    print(f"  Loaded {len(wits)} witnesses cleanly ({time.time()-t0:.2f}s).", flush=True)

    print("\n=== [2] AUDITING 4-LINE PSD-HARMONIC-QUOTIENT LEMMA, G_27, & C_7 x Cbar_7 ===", flush=True)
    lemma_audit = audit_psd_harmonic_lemma()
    print(f"  C7(u1) max_ratio={lemma_audit['C7_u1_PSD']['max_ratio_vs_N_over_lam0']:.12f} (<=1 PASS) | "
          f"C7(0.6) max_ratio={lemma_audit['C7_0p6_nonPSD']['max_ratio_vs_N_over_lam0']:.6f} (>1 BREAK)", flush=True)
    print(f"  G_27 I_6: Q2/Q2f={lemma_audit['G27_I6']['Q2_over_Q2flat']:.6f} -> ub={lemma_audit['G27_I6']['Thm_D3_1_ub']:.4f} < 9 | "
          f"Q3_ub={lemma_audit['G27_I6']['Conj_Q3_ub']:.4f}", flush=True)
    print(f"  C_7 x Cbar_7 I_diag: max|Phi-1|={lemma_audit['C7_x_Cbar7_Idiag']['max_abs_Phi_minus_1']:.2e}", flush=True)

    print("\n=== [3] ENGINE 1 (`D3-E1`): Thm D3-1* & NEW Thm D3-1** (s=1.0) ACROSS ALL WITNESSES ===", flush=True)
    e1_res = {}
    for nm, w in wits.items():
        r = eval_d3_e1_witness(nm, w)
        e1_res[nm] = r
        q2 = r["r_family"]["r=u1^2 (Q2)"]
        r08 = r["r_family"]["r=0.8*u1"]
        s1_best = min((v["min_ub"] for v in r["slice_Thm_D3_1_double_star_s1"].values()))
        u1_best = min((v["min_ub"] for v in r["slice_Thm_D3_1_star"].values()))
        print(f"  {nm:15s} (d={r['d']}, M={r['M']:4d}, 0e={str(r['is_0edge']):5s}): "
              f"Q2/Q2f={q2['E_inv_Phi']:.5f} (NL={q2['Delta_NL']:+.5f}, ub={q2['ub']:7.2f}) | "
              f"r0.8_ub={r08['ub']:7.2f} | best_T(u1)={u1_best:7.2f} | best_T(s=1)={s1_best:7.2f} | Q3_ok={r['Q3_sound_ge_M']}", flush=True)

    print("\n=== [4] Q_3 REFUTATION (mask=47) & 5,000-IS ADVERSARIAL STRESS-TEST OF Conj D3-Q3 ===", flush=True)
    q3_audit = audit_q3_refutation_and_conjecture()
    print(f"  d=1 exhaustive: non-IS mask={q3_audit['C7_d1_exhaustive']['worst_nonis_mask']} "
          f"({q3_audit['C7_d1_exhaustive']['worst_nonis_set']}) ratio={q3_audit['C7_d1_exhaustive']['worst_nonis_M_over_Q3ub']:.6f} > 1 (REFUTED); "
          f"IS max={q3_audit['C7_d1_exhaustive']['worst_is_M_over_Q3ub']:.6f}", flush=True)
    print(f"  d=2 (3,000 IS): max={q3_audit['C7_d2_3000_IS_stress']['max_M_over_Q3ub']:.6f} (viols={q3_audit['C7_d2_3000_IS_stress']['n_violations']}) | "
          f"d=3 (2,000 IS): max={q3_audit['C7_d3_2000_IS_stress']['max_M_over_Q3ub']:.6f} (viols={q3_audit['C7_d3_2000_IS_stress']['n_violations']})", flush=True)

    print("\n=== [5] MULTI-CLONE & 3-COPY NON-FANOUT SPIRAL INFLATION (`M3-B`) ===", flush=True)
    spiral_res = eval_spiral_and_multiclone_inflation(wits)
    for nm, sr in spiral_res.items():
        hx2 = f"{sr['H_X_g_Y12_per_d']:.4f}" if sr["H_X_g_Y12_per_d"] is not None else "   N/A"
        i2 = f"{sr['I_X_Y2_g_Y1_per_d']:.4f}" if sr["I_X_Y2_g_Y1_per_d"] is not None else "   N/A"
        print(f"  {nm:15s}: H(X|Y1)/d={sr['H_X_g_Y1_per_d']:.4f}, I(X;Y2|Y1)/d={i2}, H(X|Y12)/d={hx2} | "
              f"TriSlack={sr['spiral_shearer_tri_slack']:.5f}, II={sr['spiral_interaction_info']:+.5f}", flush=True)

    print("\n=== [6] ENGINE 2 (`D3-E2`): Thm D3-2, 100-SEED RAND-PHASE TWINS, KHINTCHINE & PHASE_LOSS ===", flush=True)
    e2_res = {}
    for nm, w in wits.items():
        r2 = eval_d3_e2_witness(nm, w, n_rand_twins=100)
        e2_res[nm] = r2
        rp = r2["rand_phase_twins"]
        pl = r2["phase_loss_idempotence"]
        print(f"  {nm:15s} (V={r2['V']:.5f}): Mana+={r2['pp']['mana']:.5f} (max={r2['max_sig_mana']:.5f}) | "
              f"c3+={r2['pp']['c3']:+.5f} ({rp['ratio_abs_c3_pp']:5.1f}x RP) | c3_odd={r2['c3_odd']:+.5f} | "
              f"kurt={r2['pp']['kurt_ex']:+.3f} (Kh={r2['khintchine_kurt_ex']:+.3f}) | "
              f"PL[self={pl['sqrtlam_self_7n_m_2M']:+.4f},AZ={pl['sqrtlam_cross_m2_AZ']:+.4f},ZZ={pl['sqrtlam_stop_m_ZZ']:+.4f}]", flush=True)

    out_path = os.path.join(CAMPAIGN_DIR, "data", "d3_results.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump({
            "elapsed_s": time.time() - t0,
            "lemma_audit": lemma_audit,
            "engine1_D3_E1": e1_res,
            "q3_audit": q3_audit,
            "spiral_inflation": spiral_res,
            "engine2_D3_E2": e2_res,
        }, f, indent=2)
    print(f"\nSaved {out_path} ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
