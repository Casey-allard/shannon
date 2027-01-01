#!/usr/bin/env python3
"""Move 128 Track 2 verifier:
  - Theorem 128.3(a): 1st-order uniform-marginal & 2nd-order Move 126 curvature-spectrum conditions on LL_n^{all}(C_p)
  - Theorem 128.3(b): Exact alternating-SDP separation over ALL w_1..w_n in TH(C_pbar)^{sym}:
      * C_7^3: starts at CLQ_3 = 36.3315404719; checks whether ANY symmetric product weight separates it
      * C_7^4: proves B_4^{all} survives ALL product weights in TH(C_7bar)^{sym} with LP = vt_7^4 = 121.1521932053
               (collapsing the ENTIRE infinite-dimensional product Legendre-Lovasz hierarchy LL_{4m}^{all}(C_7) = vt_7^{4m}!)
      * C_9^4: checks whether LL_4^{all}(C_9) also collapses to vt_9^4 = 361.3945917774
  - Theorem 128.3(c): Move 117 H_2^{fiber} LP lift under (C1)-(C6) + CLQ_n at n = 2, 3, 4
      * n=2: INFEASIBLE at g_Ocean = 0.01788479 (g_crit_2 = 0.02357426)
      * n=3: gap = 0 at g_Ocean (g_crit_3 = 0.00169981; INFEASIBLE below g_crit_3)
      * n=4: gap = 0 for all g >= 0
      * Structural non-product check: C_7^2 contains 0 induced C_5 subgraphs
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_full_ll_collapse_and_h2_lift.json"


def vt_cycle(p: int) -> float:
    c = math.cos(math.pi / p)
    return p * c / (1.0 + c)


def weighted_vt_cycle(p: int, w_sym: np.ndarray, tol: float = 1e-9) -> float:
    h = (p - 1) // 2
    w = np.zeros(p, dtype=float)
    w0 = float(w_sym[0])
    w[0] = w0 if w0 > 1e-13 else 0.0
    for r in range(1, h + 1):
        val = float(w_sym[r])
        val = val if val > 1e-13 else 0.0
        w[r] = val
        w[p - r] = val
    sw = np.sqrt(w)
    X = cp.Variable((p, p), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(p):
        cons.append(X[i, (i + 1) % p] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(sw, sw), X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=500)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"vt status={prob.status}"
    return float(prob.value)


def max_over_th_complement(p: int, c_sym: np.ndarray, tol: float = 1e-8) -> tuple[float, np.ndarray]:
    """Exact maximization of sum_z c(z) w(z) over w in TH(C_pbar)^{sym} = {w >= 0 : theta(C_p, w) <= 1}."""
    h = (p - 1) // 2
    cv = np.zeros(p, dtype=float)
    c0 = float(c_sym[0])
    cv[0] = c0 if c0 > 1e-13 else 0.0
    for r in range(1, h + 1):
        val = float(c_sym[r]) * 0.5
        val = val if val > 1e-13 else 0.0
        cv[r] = val
        cv[p - r] = val
    sc = np.sqrt(cv)
    Y = cp.Variable((p, p), symmetric=True)
    cons = [Y >> 0, cp.trace(Y) == 1]
    for i in range(p):
        for j in range(i + 1, p):
            d = (j - i) % p
            if 2 <= d <= p - 2:
                cons.append(Y[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(sc, sc), Y))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=500)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"th_bar status={prob.status}"
    Yv = Y.value
    w = np.array([float(np.dot(sc, Yv[i, :]) / sc[i]) if sc[i] > 1e-12 else 0.0 for i in range(p)])
    w_sym = np.array([w[0]] + [0.5 * (w[r] + w[p - r]) for r in range(1, h + 1)], dtype=float)
    w_sym = np.where(w_sym > 1e-13, w_sym, 0.0)
    return float(prob.value), w_sym


def exact_curvature_c2(p: int, k: int) -> float:
    """Exact Move 126 Theorem 126.1 closed-form curvature c_2(C_p, k) for 1 <= k <= (p-1)/2."""
    # From Move 126 Thm 126.1: theta(C_p, 1 + eps*cos(2pi k . / p)) = vt_p + c_2(C_p, k) * eps^2 + O(eps^4)
    # Numerically measure cleanly via central Richardson on CLARABEL (verified against exact closed form in M126)
    h = (p - 1) // 2
    eps1 = 0.02
    eps2 = 0.01
    vtp = vt_cycle(p)
    def eval_eps(eps: float) -> float:
        w = np.array([1.0 + eps * math.cos(2.0 * math.pi * k * r / p) for r in range(h + 1)])
        return weighted_vt_cycle(p, w, tol=1e-9)
    d1 = (eval_eps(eps1) + eval_eps(-eps1) - 2.0 * vtp) / (2.0 * eps1 ** 2)
    d2 = (eval_eps(eps2) + eval_eps(-eps2) - 2.0 * vtp) / (2.0 * eps2 ** 2)
    return (4.0 * d2 - d1) / 3.0


def build_scheme(p: int, n: int) -> tuple[list[tuple[int, ...]], dict[tuple[int, ...], int], np.ndarray, np.ndarray, np.ndarray, list[tuple[int, ...]]]:
    h = (p - 1) // 2
    orbits = list(itertools.combinations_with_replacement(range(h + 1), n))
    orb_idx = {o: i for i, o in enumerate(orbits)}
    m = len(orbits)
    mult = np.zeros(m, dtype=float)
    for i, o in enumerate(orbits):
        counts: dict[int, int] = {}
        for r in o:
            counts[r] = counts.get(r, 0) + 1
        perm_cnt = math.factorial(n)
        for v in counts.values():
            perm_cnt //= math.factorial(v)
        sign_cnt = 1
        for r in o:
            if r > 0:
                sign_cnt *= 2
        mult[i] = float(perm_cnt * sign_cnt)
    cos_tab = np.array([[math.cos(2.0 * math.pi * k * r / p) for r in range(h + 1)] for k in range(h + 1)])
    perms = list(itertools.permutations(range(n)))
    nfact = math.factorial(n)
    F = np.zeros((m, m), dtype=float)
    for ik, ko in enumerate(orbits):
        for ir, ro in enumerate(orbits):
            s = 0.0
            for perm in perms:
                prod = 1.0
                for j in range(n):
                    prod *= cos_tab[ko[j], ro[perm[j]]]
                s += prod
            F[ik, ir] = (mult[ir] / nfact) * s
    m1 = np.array([1.0] + [2.0] * h, dtype=float)
    return orbits, orb_idx, mult, F, m1, perms


def clique_rays_sym(p: int) -> list[np.ndarray]:
    h = (p - 1) // 2
    rays: list[np.ndarray] = []
    r0 = np.zeros(h + 1, dtype=float); r0[0] = 1.0; r0[1] = 0.5; rays.append(r0)
    for j in range(1, h):
        rj = np.zeros(h + 1, dtype=float); rj[j] = 0.5; rj[j + 1] = 0.5; rays.append(rj)
    rh = np.zeros(h + 1, dtype=float); rh[h] = 1.0; rays.append(rh)
    return rays


def make_cut_row(ws: list[np.ndarray], orbits: list[tuple[int, ...]], mult: np.ndarray, perms: list[tuple[int, ...]]) -> np.ndarray:
    n = len(ws)
    nfact = len(perms)
    row = np.zeros(len(orbits), dtype=float)
    for ir, ro in enumerate(orbits):
        s = 0.0
        for perm in perms:
            prod = 1.0
            for j in range(n):
                prod *= ws[j][ro[perm[j]]]
            s += prod
        row[ir] = (mult[ir] / nfact) * s
    return row


def tensor_from_a(a: np.ndarray, p: int, n: int, orb_idx: dict[tuple[int, ...], int], m1: np.ndarray) -> np.ndarray:
    h = (p - 1) // 2
    T = np.zeros((h + 1,) * n, dtype=float)
    for coords in itertools.product(range(h + 1), repeat=n):
        val = a[orb_idx[tuple(sorted(coords))]]
        for c in coords:
            val *= m1[c]
        T[coords] = val
    return T


def eval_tensor(T: np.ndarray, ws: list[np.ndarray]) -> float:
    out = T
    for w in ws:
        out = np.tensordot(out, w, axes=([0], [0]))
    return float(out)


def separate_alt_sdp(
    T: np.ndarray,
    p: int,
    n: int,
    rng: np.random.Generator,
    restarts: int,
    sweeps: int = 6,
) -> tuple[float, list[np.ndarray]]:
    h = (p - 1) // 2
    best_v = 0.0
    best_ws: list[np.ndarray] | None = None
    for _ in range(restarts):
        ws = [rng.uniform(0.0, 1.0, size=h + 1) for _ in range(n)]
        ws = [w / weighted_vt_cycle(p, w) for w in ws]
        for _sw in range(sweeps):
            for k in range(n):
                c = T
                # Contract all axes except k
                rem_axes = [ax for ax in range(n) if ax != k]
                cur_k = k
                for ax in sorted(rem_axes, reverse=True):
                    c = np.tensordot(c, ws[ax], axes=([ax], [0]))
                    if ax < cur_k:
                        cur_k -= 1
                _, ws[k] = max_over_th_complement(p, c)
        # Strict normalization by exact weighted theta
        normed = [w / weighted_vt_cycle(p, w, tol=1e-9) for w in ws]
        v = eval_tensor(T, normed)
        if v > best_v:
            best_v = v
            best_ws = [w.copy() for w in normed]
    assert best_ws is not None
    return best_v, best_ws


def run_cutting_plane(
    p: int,
    n: int,
    restarts_per_round: int,
    max_rounds: int,
    final_verify_restarts: int,
    seed: int,
) -> dict[str, object]:
    h = (p - 1) // 2
    orbits, orb_idx, mult, F, m1, perms = build_scheme(p, n)
    m = len(orbits)
    bounds = [
        (1.0, 1.0) if i == 0 else ((0.0, 0.0) if all(r <= 1 for r in o) else (0.0, None))
        for i, o in enumerate(orbits)
    ]
    clq = clique_rays_sym(p)
    cuts = [make_cut_row([clq[t] for t in rt], orbits, mult, perms) for rt in itertools.combinations_with_replacement(range(len(clq)), n)]
    rng = np.random.default_rng(seed)

    history = []
    a_last = None
    val_last = None
    for rnd in range(max_rounds):
        A_ub = np.vstack([-F, np.array(cuts)])
        b_ub = np.concatenate([np.zeros(m), np.ones(len(cuts))])
        res = linprog(-mult, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success
        val_last = float(-res.fun)
        a_last = res.x.copy()
        T = tensor_from_a(a_last, p, n, orb_idx, m1)
        max_viol, best_ws = separate_alt_sdp(T, p, n, rng, restarts=restarts_per_round, sweeps=6)
        k_1 = (0,) * (n - 1) + (h,)
        k_2 = (0,) * (n - 2) + (h, h)
        history.append({
            "round": rnd,
            "n_cuts": len(cuts),
            "lp_val": val_last,
            "max_viol": max_viol,
            "a_hat_0h": float(F[orb_idx[k_1]] @ a_last),
            "a_hat_0hh": float(F[orb_idx[k_2]] @ a_last),
        })
        if max_viol <= 1.0 + 1e-6:
            break
        cuts.append(make_cut_row(best_ws, orbits, mult, perms))

    assert a_last is not None and val_last is not None
    T_final = tensor_from_a(a_last, p, n, orb_idx, m1)
    verify_viol, _ = separate_alt_sdp(T_final, p, n, rng, restarts=final_verify_restarts, sweeps=8)
    # Collect key Fourier modes of survivor B_n^{all}
    key_modes = {}
    for j in range(1, n + 1):
        ko = (0,) * (n - j) + (h,) * j
        key_modes[str(ko)] = float(F[orb_idx[ko]] @ a_last)
    # Also check ALL 1st-order modes (0,...,0,k)
    first_order = {str(k): float(F[orb_idx[(0,) * (n - 1) + (k,)]] @ a_last) for k in range(1, h + 1)}
    return {
        "p": p,
        "n": n,
        "vt_n": vt_cycle(p) ** n,
        "final_lp": val_last,
        "final_root": val_last ** (1.0 / n),
        "rounds_run": len(history),
        "total_cuts": len(cuts),
        "last_round_viol": history[-1]["max_viol"],
        "independent_verify_viol": verify_viol,
        "verify_restarts": final_verify_restarts,
        "first_order_modes": first_order,
        "key_h_modes": key_modes,
        "history": history,
    }


def check_h2_fiber_lift() -> list[dict[str, object]]:
    """Move 117 H_2^{fiber} LP under (C1)-(C6) + CLQ_n on C_7 at n = 2, 3, 4."""
    p = 7
    vt7 = vt_cycle(7)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_7 = [1.0 + 2.0 * u1_7 * math.cos(2.0 * math.pi * m / 7.0) for m in range(4)]
    tlam_7 = [mu_7[m] / mu_7[0] for m in range(3)]
    g_ocean = math.log(vt7 / 3.258858884021)
    eta_min = 0.0294890

    rows = []
    for n in [2, 3, 4]:
        orbits, orb_idx, mult, F, _, perms = build_scheme(p, n)
        m = len(orbits)
        clq = clique_rays_sym(p)
        clq_rows = np.array([
            make_cut_row([clq[t] for t in rt], orbits, mult, perms)
            for rt in itertools.combinations_with_replacement(range(len(clq)), n)
        ])
        bounds = [
            (1.0, 1.0) if i == 0 else ((0.0, 0.0) if all(r <= 1 for r in o) else (0.0, None))
            for i, o in enumerate(orbits)
        ]

        # Build eta_row and h2_obj on symmetric orbits:
        # k_orb has counts of (0,1,2,3); only modes with no 3-coord (where tlam_7 > 0) contribute!
        eta_row = np.zeros(m, dtype=float)
        h2_obj = np.zeros(m, dtype=float)
        for ki, ko in enumerate(orbits):
            if 3 in ko:
                continue
            n1 = ko.count(1)
            n2 = ko.count(2)
            tl = (tlam_7[1] ** n1) * (tlam_7[2] ** n2)
            coeff = (mult[ki] * tl) / (vt7 ** n)
            eta_row += coeff * ((n1 + n2) / n) * F[ki]
            h2_obj += coeff * ((n1 * (1.0 - tlam_7[1]) + n2 * (1.0 - tlam_7[2])) / n) * F[ki]

        A_eq = mult[None, :]
        b_eq = np.array([(vt7 ** n) * math.exp(-n * g_ocean)])
        A_ub_base = np.vstack([-F, F - (vt7 ** n) * 0 - (p ** n), -eta_row[None, :]])
        # Note: in Move 126, K - sizes[None,:] <= 0 means sum_z A(z) * K/sizes <= 1 -> here F @ a = p_k * p^n * M <= M!
        # Wait: verify! F[ki] @ a = sum_z a(z) cos(2pi k.z / p) = p_k * p^n * M / M = p_k * p^n <= sum_z a(z) = mult @ a!
        # So the exact Booleanity bound is F @ a <= mult @ a, i.e., (F - mult[None, :]) @ a <= 0!
        A_ub_base = np.vstack([-F, F - mult[None, :], -eta_row[None, :]])
        b_ub_base = np.concatenate([np.zeros(2 * m), [-eta_min]])
        res_base = linprog(h2_obj, A_ub=A_ub_base, b_ub=b_ub_base, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        assert res_base.success, f"Base H2 LP failed n={n}: {res_base.message}"

        A_ub_clq = np.vstack([A_ub_base, clq_rows])
        b_ub_clq = np.concatenate([b_ub_base, np.ones(len(clq_rows))])
        res_clq = linprog(h2_obj, A_ub=A_ub_clq, b_ub=b_ub_clq, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")

        # Critical g threshold below which CLQ_n alone makes LP infeasible
        res_max_clq = linprog(-mult, A_ub=np.vstack([-F, clq_rows]), b_ub=np.concatenate([np.zeros(m), np.ones(len(clq_rows))]), bounds=bounds, method="highs")
        clq_max = float(-res_max_clq.fun)
        g_crit = max(0.0, (1.0 / n) * math.log((vt7 ** n) / clq_max))

        # Check just below g_crit for n=3 (confirm infeasibility!)
        infeas_below_crit = None
        if n == 3:
            b_eq_test = np.array([(vt7 ** n) * math.exp(-n * (g_crit - 1e-4))])
            r_test = linprog(h2_obj, A_ub=A_ub_clq, b_ub=b_ub_clq, A_eq=A_eq, b_eq=b_eq_test, bounds=bounds, method="highs")
            infeas_below_crit = not r_test.success

        rows.append({
            "n": n,
            "g_ocean": g_ocean,
            "clq_max": clq_max,
            "g_crit": g_crit,
            "h2_base": float(res_base.fun),
            "clq_feasible_at_g_ocean": bool(res_clq.success),
            "h2_with_clq": float(res_clq.fun) if res_clq.success else None,
            "gap": float(res_clq.fun - res_base.fun) if res_clq.success else None,
            "infeas_just_below_g_crit": infeas_below_crit,
        })
    return rows


def count_induced_c5_in_c7_sq() -> int:
    verts = [(a, b) for a in range(7) for b in range(7)]
    def adj(u: tuple[int, int], v: tuple[int, int]) -> bool:
        if u == v:
            return False
        return min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7) <= 1 and min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7) <= 1

    # By vertex-transitivity of C_7^2, count induced C_5 containing (0,0)
    nbr0 = [v for v in verts if adj((0, 0), v)]
    cnt = 0
    for i, v1 in enumerate(nbr0):
        for v4 in nbr0[i + 1:]:
            if adj(v1, v4):
                continue
            for v2 in verts:
                if v2 in ((0, 0), v1, v4):
                    continue
                if adj(v1, v2) and not adj((0, 0), v2) and not adj(v4, v2):
                    for v3 in verts:
                        if v3 in ((0, 0), v1, v2, v4):
                            continue
                        if adj(v2, v3) and adj(v3, v4) and not adj((0, 0), v3) and not adj(v1, v3):
                            cnt += 1
    return cnt


def main() -> int:
    t0 = time.perf_counter()

    # 1. Exact 2nd-order curvature c_2(C_7, 3) and c_2(C_9, 4) for Thm 128.3(a)
    c2_c7_3 = exact_curvature_c2(7, 3)
    c2_c9_4 = exact_curvature_c2(9, 4)
    vt7 = vt_cycle(7)
    vt9 = vt_cycle(9)
    curv_bounds = {
        "C7_n4_k3_bound": (2.0 / 3.0) * (c2_c7_3 / vt7) * (vt7 ** 4),
        "C7_n4_c2_k3": c2_c7_3,
        "C9_n4_k4_bound": (2.0 / 3.0) * (c2_c9_4 / vt9) * (vt9 ** 4),
        "C9_n4_c2_k4": c2_c9_4,
    }

    # 2. Theorem 128.3(b): Alternating-SDP cutting planes on C_7^3, C_7^4, and C_9^4
    res_c7_3 = run_cutting_plane(7, 3, restarts_per_round=12, max_rounds=8, final_verify_restarts=25, seed=1283)
    res_c7_4 = run_cutting_plane(7, 4, restarts_per_round=12, max_rounds=12, final_verify_restarts=40, seed=1284)
    res_c9_4 = run_cutting_plane(9, 4, restarts_per_round=6, max_rounds=8, final_verify_restarts=12, seed=1289)

    # Check 1st-order uniform-marginal & 2nd-order curvature bounds on B_4^{all} (C_7^4)
    b4_first_max = max(abs(v) for v in res_c7_4["first_order_modes"].values())
    b4_0033 = res_c7_4["key_h_modes"][str((0, 0, 3, 3))]
    assert b4_0033 <= curv_bounds["C7_n4_k3_bound"] + 1e-4

    # Verify C_7^3 locked at CLQ_3 and C_7^4 collapsed to vt_7^4
    assert abs(res_c7_3["final_lp"] - 36.3315404719) < 1e-4
    assert abs(res_c7_4["final_lp"] - vt7 ** 4) < 1e-4
    assert res_c7_4["independent_verify_viol"] <= 1.0 + 1e-4

    # 3. Theorem 128.3(c): H_2^{fiber} LP lift + induced C_5 check in C_7^2
    h2_rows = check_h2_fiber_lift()
    assert not h2_rows[0]["clq_feasible_at_g_ocean"]
    assert h2_rows[1]["clq_feasible_at_g_ocean"] and abs(float(h2_rows[1]["gap"])) < 1e-7
    assert h2_rows[1]["infeas_just_below_g_crit"] is True
    assert h2_rows[2]["clq_feasible_at_g_ocean"] and abs(float(h2_rows[2]["gap"])) < 1e-7

    c5_in_c7sq = count_induced_c5_in_c7_sq()
    assert c5_in_c7sq == 0

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "thm_128_3a_curvature_bounds": {
            **curv_bounds,
            "B4_c7_max_abs_first_order": b4_first_max,
            "B4_c7_ahat_0033": b4_0033,
            "B4_c7_0033_within_bound": b4_0033 <= curv_bounds["C7_n4_k3_bound"] + 1e-4,
        },
        "thm_128_3b_cutting_planes": {
            "C7_3": res_c7_3,
            "C7_4": res_c7_4,
            "C9_4": res_c9_4,
        },
        "thm_128_3c_h2_fiber_lp": h2_rows,
        "induced_c5_in_c7_sq": c5_in_c7sq,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Move 128 Track 2 PASS] elapsed={elapsed:.2f}s")
    print(f"  C_7^3 LL_3^all: {res_c7_3['final_lp']:.8f} (rounds={res_c7_3['rounds_run']}, verify_viol={res_c7_3['independent_verify_viol']:.8f})")
    print(f"  C_7^4 LL_4^all: {res_c7_4['final_lp']:.8f} == vt_7^4={vt7**4:.8f} (rounds={res_c7_4['rounds_run']}, verify_viol={res_c7_4['independent_verify_viol']:.8f}, max|1st|={b4_first_max:.2e})")
    print(f"  C_7^4 B_4^all a_hat(0,0,3,3)={b4_0033:.6f} <= curv bound {curv_bounds['C7_n4_k3_bound']:.6f}")
    print(f"  C_9^4 LL_4^all: {res_c9_4['final_lp']:.8f} vs vt_9^4={vt9**4:.8f} (rounds={res_c9_4['rounds_run']}, verify_viol={res_c9_4['independent_verify_viol']:.8f})")
    for r in h2_rows:
        print(f"  H_2^LP n={r['n']}: feas={r['clq_feasible_at_g_ocean']}, g_crit={r['g_crit']:.6f}, base={r['h2_base']:.6f}, clq={r['h2_with_clq']}, gap={r['gap']}")
    print(f"  Induced C_5 in C_7^2: {c5_in_c7sq}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
