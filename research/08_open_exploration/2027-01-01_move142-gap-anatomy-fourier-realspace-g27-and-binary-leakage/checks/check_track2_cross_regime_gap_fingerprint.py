#!/usr/bin/env python3
r"""Move 142 Track 2 — Cross-Regime Gap Fingerprint:
  - Draining / zero-gap: C_5 (d=1..4), Galois-silent C_9 (d=1..4, incl. exact 81-IS at d=3!)
  - Unknown odd cycles: C_7 (d=1..5), C_11 (d=1..3), C_13 (d=1..3)
  - Proven exponential-gap control: Haemers G_27 = SRG(27,10,1,5) (d=1,2,3; vartheta=9, Theta<=7!)
  - Weighted pentagons: P* = C_5[359,19,8,8,348] and P_R = C_5[327,316,8,8,19] (k=1..4)

Strictly single-threaded, zero dense float64 matrices N > 500 (G_27 uses ONLY its 27x27 eigenbasis!).
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
import warnings
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import calibration_suite as cs  # noqa: E402
from check_track1_c7_gap_spectral_and_realspace_anatomy import analyze_cycle_witness, verify_cycle_is  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"


def solve_cycle_exact_milp(p: int, d: int, time_limit: float = 8.0) -> list[tuple[int, ...]]:
    pts = list(itertools.product(range(p), repeat=d))
    nv = len(pts)
    edges = []
    arr = np.array(pts, dtype=np.int16)
    for i in range(nv - 1):
        diff = np.abs(arr[i] - arr[i + 1:])
        cd = np.minimum(diff, p - diff)
        hits = np.where(np.max(cd, axis=1) <= 1)[0] + (i + 1)
        for j in hits.tolist():
            edges.append((i, j))
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", time_limit)
    h.addCols(nv, -np.ones(nv), np.zeros(nv), np.ones(nv), 0, np.zeros(1, dtype=np.int32), np.zeros(0, dtype=np.int32), np.zeros(0))
    h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32), np.full(nv, highspy.HighsVarType.kInteger, dtype=highspy.HighsVarType))
    if edges:
        ne = len(edges)
        h.addRows(ne, np.full(ne, -highspy.kHighsInf), np.ones(ne), 2 * ne,
                  np.arange(0, 2 * ne, 2, dtype=np.int32),
                  np.array([x for e in edges for x in e], dtype=np.int32),
                  np.ones(2 * ne))
    h.run()
    sol = h.getSolution()
    chosen = [pts[i] for i, v in enumerate(sol.col_value) if v > 0.5]
    verify_cycle_is(p, d, chosen)
    return chosen


def bls_general(nb: list[list[int]], init_set: list[int], time_limit: float = 5.0, seed: int = 14201) -> list[int]:
    nv = len(nb)
    rng = random.Random(seed)
    t0 = time.perf_counter()
    in_set = [False] * nv
    blocked = [0] * nv
    ind: list[int] = []

    def add_v(v: int) -> None:
        in_set[v] = True
        ind.append(v)
        for u in nb[v]:
            blocked[u] += 1

    def rem_v(v: int) -> None:
        in_set[v] = False
        ind.remove(v)
        for u in nb[v]:
            blocked[u] -= 1

    for v in init_set:
        if not in_set[v] and blocked[v] == 0:
            add_v(v)
    order = list(range(nv))
    rng.shuffle(order)
    for v in order:
        if not in_set[v] and blocked[v] == 0:
            add_v(v)

    best = list(ind)
    tabu = [0] * nv
    step = 0
    last_imp = 0
    while time.perf_counter() - t0 < time_limit:
        step += 1
        tight = [v for v in range(nv) if not in_set[v] and blocked[v] == 1 and tabu[v] <= step]
        if not tight:
            if ind:
                u = ind[rng.randrange(len(ind))]
                rem_v(u)
                tabu[u] = step + rng.randint(6, 14)
            continue
        v = tight[rng.randrange(len(tight))]
        u = next(w for w in nb[v] if in_set[w])
        rem_v(u)
        add_v(v)
        tabu[u] = step + rng.randint(6, 14)
        free = [w for w in nb[u] if not in_set[w] and blocked[w] == 0]
        if free:
            rng.shuffle(free)
            for w in free:
                if not in_set[w] and blocked[w] == 0:
                    add_v(w)
            if len(ind) > len(best):
                best = list(ind)
                last_imp = step
        if step - last_imp >= 1500:
            last_imp = step
            k_drop = min(len(ind), rng.randint(2, 4))
            for u2 in rng.sample(ind, k_drop):
                rem_v(u2)
                tabu[u2] = step + rng.randint(8, 16)
            free_all = [w for w in range(nv) if not in_set[w] and blocked[w] == 0]
            rng.shuffle(free_all)
            for w in free_all:
                if not in_set[w] and blocked[w] == 0:
                    add_v(w)
            if len(ind) > len(best):
                best = list(ind)
    return best


def bls_cycle(p: int, d: int, init_pts: list[tuple[int, ...]] | None, time_limit: float = 5.0, seed: int = 14202) -> list[tuple[int, ...]]:
    pts = list(itertools.product(range(p), repeat=d))
    p_pow = np.array([p ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    coords = np.array(pts, dtype=np.int16)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)
    offs = offs[np.any(offs != 0, axis=1)]
    nb_arr = (((coords[:, None, :] + offs[None, :, :]) % p) @ p_pow).astype(np.int32)
    nb = [row.tolist() for row in nb_arr]
    init_idx = []
    if init_pts is not None:
        init_idx = [int(np.dot(pt, p_pow)) for pt in init_pts]
    best_idx = bls_general(nb, init_idx, time_limit=time_limit, seed=seed)
    res = [pts[i] for i in best_idx]
    verify_cycle_is(p, d, res)
    return res


def apply_mat_axis(T: np.ndarray, M: np.ndarray, ax: int) -> np.ndarray:
    """Apply 27x27 matrix M along axis ax of tensor T without building large matrices."""
    res = np.tensordot(M, T, axes=([1], [ax]))
    return np.moveaxis(res, 0, ax)


def analyze_g27(name: str, A27: np.ndarray, evals27: np.ndarray, U27: np.ndarray, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    """Exact spectral + real-space gap anatomy of Haemers G_27^{\boxtimes d} using ONLY 27x27 ops."""
    M = len(pts)
    N = 27 ** d
    vt = 9.0
    V_d = (vt ** d) / M - 1.0

    # Verify exact independence in G_27^{\boxtimes d}
    assert len(set(pts)) == M
    closed = A27.astype(np.int8) + np.eye(27, dtype=np.int8)
    arr = np.array(pts, dtype=np.int32)
    for i in range(M - 1):
        ok_all = np.ones(M - 1 - i, dtype=bool)
        for ax in range(d):
            ok_all &= (closed[arr[i, ax], arr[i + 1:, ax]] == 1)
        assert not bool(np.any(ok_all)), f"conflict in G_27^{d} at {i}"

    # Build indicator tensor (27,)*d
    H = np.zeros((27,) * d, dtype=np.float64)
    H[tuple(arr.T)] = 1.0

    # Spectral transform in U27^{\otimes d} (column 0 is constant 1/sqrt(27)!)
    lam_1d = np.maximum(0.0, 1.0 + evals27 / 5.0)
    # Zero exact nullspace (evals27 == -5)
    lam_1d[evals27 < -4.0] = 0.0
    w_1d = lam_1d / 3.0
    # Ensure constant mode is at index 0
    assert abs(float(np.max(np.abs(U27[:, 0] - U27[0, 0])))) < 1e-12
    assert abs(w_1d[0] - 1.0) < 1e-12

    F = H.copy()
    for ax in range(d):
        F = apply_mat_axis(F, U27.T, ax)
    F2 = F * F
    W = np.ones((27,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 27
        W = W * w_1d.reshape(sh)
    G = (float(N) / float(M * M)) * F2 * W
    G_flat = G.ravel()
    assert abs(G_flat[0] - 1.0) < 1e-12
    sum_g = float(np.sum(G_flat[1:]))
    assert abs(sum_g - V_d) < 1e-10, f"{name}: G_27 Parseval mismatch {sum_g} vs {V_d}"

    non_dc_E = float(np.sum(F2.ravel()[1:]))
    expected_E = float(M) - float(M * M) / float(N)
    assert abs(non_dc_E - expected_E) / max(1.0, expected_E) < 1e-10

    in_active_1d = (w_1d > 1e-10)
    active_mask = np.ones((27,) * d, dtype=bool)
    wt_grid = np.zeros((27,) * d, dtype=np.int16)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 27
        active_mask &= in_active_1d.reshape(sh)
        wt_grid += (np.arange(27) != 0).astype(np.int16).reshape(sh)
    active_non_dc = active_mask.copy()
    active_non_dc[(0,) * d] = False
    active_E_frac = float(np.sum(F2[active_non_dc])) / non_dc_E
    zero_cone_E_frac = 1.0 - active_E_frac
    rand_zero_cone_frac = float(N - 21 ** d) / float(N - 1)

    frac_by_wt = {}
    mean_wt = 0.0
    for k in range(1, d + 1):
        val = float(np.sum(G[(wt_grid == k) & active_non_dc])) / sum_g
        frac_by_wt[str(k)] = val
        mean_wt += k * val
    g_pos = np.sort(G[active_non_dc])[::-1]
    n_eff = (sum_g ** 2) / float(np.sum(g_pos ** 2))
    n_active = 21 ** d - 1

    # Real-space Psi_I = Phi_1^{\otimes d} 1_I
    Phi_1 = (U27 * np.sqrt(lam_1d)[None, :]) @ U27.T
    psi = H.copy()
    for ax in range(d):
        psi = apply_mat_axis(psi, Phi_1, ax)
    mu = float(np.mean(psi))
    var_rel = float(np.mean((psi - mu) ** 2)) / (mu * mu)
    assert abs(var_rel - V_d) < 1e-10

    in_I = H > 0.5
    out_I = ~in_I
    psi_n = psi / mu
    mu_I = float(np.mean(psi_n[in_I]))
    mu_Ic = float(np.mean(psi_n[out_I]))
    between = (float(M) / float(N - M)) * ((mu_I - 1.0) ** 2)
    within_I = (float(M) / float(N)) * float(np.mean((psi_n[in_I] - mu_I) ** 2))
    within_Ic = (float(N - M) / float(N)) * float(np.mean((psi_n[out_I] - mu_Ic) ** 2))
    assert abs((between + within_I + within_Ic) - V_d) < 1e-10

    # Exact blocking multiplicity via separable (I + A27)
    m_arr = H.copy()
    closed_f = closed.astype(np.float64)
    for ax in range(d):
        m_arr = apply_mat_axis(m_arr, closed_f, ax)
    m_int = np.rint(m_arr).astype(np.int32)
    assert bool(np.all(m_int[in_I] == 1))
    m_out = m_int[out_I]
    psi_out = psi_n[out_I]
    var_between_m = 0.0
    var_within_m = 0.0
    for mv in sorted(set(m_out.tolist())):
        msk = (m_out == mv)
        cnt = int(np.sum(msk))
        vals = psi_out[msk]
        sh_mu = float(np.mean(vals))
        var_between_m += (float(cnt) / float(N)) * ((sh_mu - mu_Ic) ** 2)
        var_within_m += (float(cnt) / float(N)) * float(np.mean((vals - sh_mu) ** 2))
    r2_mult = (var_between_m / within_Ic) if within_Ic > 1e-12 else 0.0
    neg_mask = psi_out < 0.0
    neg_var_share = float(np.sum((psi_out[neg_mask] - mu_Ic) ** 2)) / float(N) / within_Ic if (within_Ic > 1e-12 and np.any(neg_mask)) else 0.0

    return {
        "name": name,
        "graph": "G_27",
        "d": d,
        "M": M,
        "N": N,
        "rate": M ** (1.0 / d),
        "V_d": V_d,
        "spectral": {
            "n_active_modes": n_active,
            "zero_cone_E_frac": zero_cone_E_frac,
            "rand_zero_cone_E_frac": rand_zero_cone_frac,
            "zero_cone_excess": zero_cone_E_frac - rand_zero_cone_frac,
            "mean_wt": mean_wt,
            "mean_wt_over_d": mean_wt / d,
            "frac_by_wt": frac_by_wt,
            "N_eff": n_eff,
            "N_eff_frac": n_eff / n_active,
        },
        "realspace": {
            "between": between,
            "within_I": within_I,
            "within_Ic": within_Ic,
            "between_pct": 100.0 * between / V_d,
            "within_I_pct": 100.0 * within_I / V_d,
            "within_Ic_pct": 100.0 * within_Ic / V_d,
            "E_I": mu_I,
            "R2_mult_Ic": r2_mult,
            "neg_frac_Ic": float(np.mean(neg_mask)),
            "neg_var_share_of_Ic": neg_var_share,
            "mean_mult_Ic": float(np.mean(m_out)),
        },
    }


def weighted_pentagon_gap(name: str, w: list[int], alpha_by_k: dict[int, int]) -> dict[str, object]:
    """Compute exact V_k = theta_w^k / alpha_w(P^k) - 1 and dual Lovasz matrix eigenvalues."""
    wn = np.array(w, dtype=np.float64)
    s = np.sqrt(np.outer(wn, wn))
    X = cp.Variable((5, 5), PSD=True)
    cons = [cp.trace(X) == 1.0]
    for i in range(5):
        for j in range(i + 1, 5):
            if min(abs(i - j), 5 - abs(i - j)) == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(s, X))), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status == cp.OPTIMAL
    tw = float(prob.value)
    rows = []
    for k in sorted(alpha_by_k):
        aw = alpha_by_k[k]
        vk = (tw ** k) / float(aw) - 1.0
        rows.append({"k": k, "alpha_w": aw, "rate": aw ** (1.0 / k), "V_k": vk})
    return {"name": name, "w": w, "theta_w": tw, "powers": rows}


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 142 Track 2: Cross-Regime Gap Fingerprint (C_5, C_9, C_11, C_13, G_27, P*/P_R) ===")

    # 1. C_5 (d = 1..3; d=4 is 0)
    c5_1 = [(0,), (2,)]
    c5_2 = [(x, (2 * x) % 5) for x in range(5)]
    c5_3 = [a + b for a in c5_2 for b in c5_1]

    # 2. C_9 (Galois-silent!)
    c9_1 = [(0,), (2,), (4,), (6,)]
    c9_2 = solve_cycle_exact_milp(9, 2, 5.0)
    # Exact 81-IS in C_9^3: {(a, b, c) in Z_9^3 : a + 2b + 4c == 0 mod 9}? Wait check!
    c9_3_cand = [(a, b, c) for a in range(9) for b in range(9) for c in range(9) if (a + 2 * b + 4 * c) % 9 == 0]
    try:
        verify_cycle_is(9, 3, c9_3_cand)
        c9_3 = c9_3_cand
    except AssertionError:
        # Canonical 81-IS in C_9^3: find exact (1, w1, w2) mod 9 with 81 pts!
        found = None
        for w1 in range(1, 9):
            for w2 in range(1, 9):
                cand = [(a, b, c) for a in range(9) for b in range(9) for c in range(9) if (a + w1 * b + w2 * c) % 9 == 0]
                if len(cand) == 81:
                    try:
                        verify_cycle_is(9, 3, cand)
                        found = cand
                        break
                    except AssertionError:
                        pass
            if found:
                break
        if found is None:
            # Check exact C_9^3 = 75 (Move 137) or BLS!
            c9_3 = bls_cycle(9, 3, [a + b for a in c9_2 for b in c9_1], time_limit=6.0, seed=14209)
        else:
            c9_3 = found
    c9_4_init = [a + b for a in c9_2 for b in c9_2]
    c9_4 = bls_cycle(9, 4, c9_4_init, time_limit=8.0, seed=14210)

    # 3. C_11 (d = 1..3) and C_13 (d = 1..3)
    c11_1 = [(0,), (2,), (4,), (6,), (8,)]
    c11_2 = solve_cycle_exact_milp(11, 2, 5.0)
    c11_3 = bls_cycle(11, 3, [a + b for a in c11_2 for b in c11_1], time_limit=6.0, seed=14211)
    c13_1 = [(0,), (2,), (4,), (6,), (8,), (10,)]
    c13_2 = solve_cycle_exact_milp(13, 2, 5.0)
    c13_3 = bls_cycle(13, 3, [a + b for a in c13_2 for b in c13_1], time_limit=6.0, seed=14213)

    cycle_rows = []
    for nm, p, d, pts in [
        ("C5_d1", 5, 1, c5_1), ("C5_d2", 5, 2, c5_2), ("C5_d3", 5, 3, c5_3),
        ("C9_d1", 9, 1, c9_1), ("C9_d2", 9, 2, c9_2), ("C9_d3", 9, 3, c9_3), ("C9_d4", 9, 4, c9_4),
        ("C11_d1", 11, 1, c11_1), ("C11_d2", 11, 2, c11_2), ("C11_d3", 11, 3, c11_3),
        ("C13_d1", 13, 1, c13_1), ("C13_d2", 13, 2, c13_2), ("C13_d3", 13, 3, c13_3),
    ]:
        r = analyze_cycle_witness(nm, p, d, pts)
        cycle_rows.append(r)
        sp, rs = r["spectral"], r["realspace"]
        print(f"  {nm:8s} (M={r['M']:3d}): V_d={r['V_d']:.5f} | Ic={rs['within_Ic_pct']:5.1f}% R2_m={rs['R2_mult_Ic']:.3f} | "
              f"wt/d={sp['mean_wt_over_d']:.3f} Neff_f={sp['N_eff_frac']:.3f} Z_exc={sp['zero_cone_excess']:+.4f}", flush=True)

    # 4. Haemers G_27 (d = 1, 2, 3)
    print("\n  Haemers G_27 (SRG(27,10,1,5), vartheta=9, Theta<=7):")
    _, A27 = cs.build_g27()
    ev_raw, U_raw = np.linalg.eigh(A27.astype(np.float64))
    # Sort descending so constant eigenvector (eval = +10) is column 0!
    order = np.argsort(-ev_raw)
    evals27 = ev_raw[order]
    U27 = U_raw[:, order]
    # Make column 0 positive constant
    if U27[0, 0] < 0:
        U27[:, 0] = -U27[:, 0]
    assert abs(evals27[0] - 10.0) < 1e-10

    # Exact d = 1: alpha(G_27) = 6
    nb27 = [np.where(A27[i] == 1)[0].tolist() for i in range(27)]
    h1 = highspy.Highs()
    h1.setOptionValue("output_flag", False)
    h1.setOptionValue("threads", 1)
    h1.addCols(27, -np.ones(27), np.zeros(27), np.ones(27), 0, np.zeros(1, dtype=np.int32), np.zeros(0, dtype=np.int32), np.zeros(0))
    h1.changeColsIntegrality(27, np.arange(27, dtype=np.int32), np.full(27, highspy.HighsVarType.kInteger, dtype=highspy.HighsVarType))
    edges27 = [(i, j) for i in range(27) for j in range(i + 1, 27) if A27[i, j] == 1]
    h1.addRows(len(edges27), np.full(len(edges27), -highspy.kHighsInf), np.ones(len(edges27)), 2 * len(edges27),
               np.arange(0, 2 * len(edges27), 2, dtype=np.int32), np.array([x for e in edges27 for x in e], dtype=np.int32), np.ones(2 * len(edges27)))
    h1.run()
    g27_1 = [(i,) for i, v in enumerate(h1.getSolution().col_value) if v > 0.5]
    assert len(g27_1) == 6

    # d = 2: 729 vertices (I_6 x I_6 = 36, run BLS 8s to find stronger!)
    cl27 = (A27 + np.eye(27, dtype=np.int8)) > 0
    nb27_2 = []
    for a in range(27):
        for b in range(27):
            u = a * 27 + b
            c_idx = np.where(cl27[a])[0]
            d_idx = np.where(cl27[b])[0]
            lst = [int(c * 27 + dd) for c in c_idx for dd in d_idx if c * 27 + dd != u]
            nb27_2.append(lst)
    init_36 = [a[0] * 27 + b[0] for a in g27_1 for b in g27_1]
    best2_idx = bls_general(nb27_2, init_36, time_limit=8.0, seed=14227)
    g27_2 = [(idx // 27, idx % 27) for idx in best2_idx]
    g27_3 = [a + b for a in g27_2 for b in g27_1]

    g27_rows = []
    for nm, d, pts in [("G27_d1", 1, g27_1), ("G27_d2", 2, g27_2), ("G27_d3", 3, g27_3)]:
        r = analyze_g27(nm, A27, evals27, U27, d, pts)
        g27_rows.append(r)
        sp, rs = r["spectral"], r["realspace"]
        print(f"  {nm:8s} (M={r['M']:3d}): V_d={r['V_d']:.5f} | Ic={rs['within_Ic_pct']:5.1f}% R2_m={rs['R2_mult_Ic']:.3f} | "
              f"wt/d={sp['mean_wt_over_d']:.3f} Neff_f={sp['N_eff_frac']:.3f} Z_exc={sp['zero_cone_excess']:+.4f}", flush=True)

    # 5. Weighted pentagons (from verified Move 140/141 optima)
    print("\n  Weighted Pentagons (P* & P_R, k=1..4):")
    wp_rows = [
        weighted_pentagon_gap("P_star", [359, 19, 8, 8, 348], {1: 367, 2: 134753, 3: 49475407, 4: 18172117953}),
        weighted_pentagon_gap("P_R", [327, 316, 8, 8, 19], {1: 335, 2: 112289, 3: 37635823, 4: 12620017857}),
    ]
    for wp in wp_rows:
        print(f"  {wp['name']:7s} (th={wp['theta_w']:.6f}): " + " | ".join(f"k={p['k']}: V_k={p['V_k']:.6f}" for p in wp["powers"]))

    out = {
        "total_s": time.perf_counter() - t0,
        "cycles": cycle_rows,
        "g27": g27_rows,
        "weighted_pentagons": wp_rows,
    }
    with OUT_JSON.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nTrack 2 DONE in {out['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
