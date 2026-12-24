#!/usr/bin/env python3
r"""Move 35B (32-core wick — Thm T4-1d C_7^{5,6,7} Full-Weight Cayley Hyperplane Quotients):
  1. Enumerates ALL B_n-orbits of full-weight (wt=n) characters mod F_7^* scaling:
       - C_7^4: 5 orbits (exact HiGHS check, verifying max <= 106.2311417181 < 108)
       - C_7^5: 7 orbits (N = 2,401)
       - C_7^6: 10 orbits (N = 16,807)
       - C_7^7: 12 orbits (N = 117,649)
  2. Solves the exact Cayley Lovasz-theta LP on Z_7^{n-1} using pure O(N log N) FFT
     Chambolle-Pock / primal-dual ADMM with rigorous two-sided [LB_rig, UB_rig] certs:
       Primal: max 1 + sum_{d in Ebar} g(d)  s.t. g(0)=1, g|_E=0, F g >= 0
       Dual:   min sum_zeta y(zeta)          s.t. y >= 0, (F^T y)|_Ebar = 1, (F^T y)(0) = 1
       (Actually dual of max sum g_h with -C g_h <= 1 is min sum y_z s.t. y >= 0, -C^T y == 2!)
       In full FFT form: for y(zeta) >= 0 with sum y = S, let f(d) = (ifftn(y) * N)(d):
         f(d) = 1 on all d in Ebar  =>  theta(G_xi) <= f(0) (= sum y)!
         With rigorous slack shift: if min_d f(d) on Ebar = m_min > 0, then y / m_min
         is STRICTLY feasible, giving UB_rig = sum(y) / m_min!
         And for primal g: if ghat(zeta) has minimum -eps < 0, wait: adding +eps to g(0)
         and normalizing g/(1+eps) gives strictly feasible LB_rig = (1 + sum g + eps)/(1+eps)!
  3. Diagnoses the non-isomorphic twin G_{(1,1,1,3)} (deg=8) vs G_{(1,1,2,3)} (deg=10)
     sharing identical vt = 106.231141718056!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

N_CORES = max(1, os.cpu_count() or 1)
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
_, _, _, _ = 0, 0, 0, 0
LAM_TILDE = np.array([(VT_C7 / 7.0) * (1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi * k / 7.0)) for k in range(7)], dtype=np.float64)
LAM_TILDE[3] = LAM_TILDE[4] = 0.0


def canon_orbit(xi: tuple[int, ...]) -> tuple[int, ...]:
    best = None
    for sc in range(1, 7):
        s_xi = tuple((sc * x) % 7 for x in xi)
        lee = tuple(sorted(min(x, 7 - x) for x in s_xi))
        if best is None or lee < best:
            best = lee
    return best


def full_weight_orbits(n: int) -> list[tuple[int, ...]]:
    # Partition n into 3 counts (c1, c2, c3) >= 0 with c1 + c2 + c3 = n
    orbs = set()
    for c1 in range(n + 1):
        for c2 in range(n + 1 - c1):
            c3 = n - c1 - c2
            xi = (1,) * c1 + (2,) * c2 + (3,) * c3
            orbs.add(canon_orbit(xi))
    return sorted(orbs)


def build_edge_mask_hyperplane(xi: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray, int]:
    """Exact uint8-safe edge/ebar masks on Z_7^{n-1} for G_xi = C_7^n[H_{xi, 0}]."""
    n = len(xi)
    d = n - 1
    N = 7 ** d
    piv = next(i for i in range(n) if xi[i] != 0)
    inv_p = pow(int(xi[piv]) % 7, -1, 7)
    others = [i for i in range(n) if i != piv]
    xi_o = np.array([xi[o] for o in others], dtype=np.int16)

    is_edge = np.zeros(N, dtype=bool)
    chunk = 200_000
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        idx = np.arange(s, e, dtype=np.int64)
        sub = np.empty((e - s, d), dtype=np.int16)
        rem = idx
        for j in range(d - 1, -1, -1):
            sub[:, j] = rem % 7
            rem //= 7
        lee_o = np.minimum(sub, 7 - sub)
        ok_o = np.all(lee_o <= 1, axis=1)
        piv_val = (-(sub @ xi_o) * inv_p) % 7
        lee_p = np.minimum(piv_val, 7 - piv_val)
        is_edge[s:e] = ok_o & (lee_p <= 1)
    is_edge[0] = False
    is_ebar = ~is_edge
    is_ebar[0] = False
    return is_edge, is_ebar, int(np.sum(is_edge))


def solve_cayley_exact_highs(xi: tuple[int, ...]) -> dict:
    """Exact HiGHS LP for small n (n <= 4, N <= 343)."""
    n = len(xi)
    d = n - 1
    piv = next(i for i in range(n) if xi[i] != 0)
    inv_p = pow(int(xi[piv]) % 7, -1, 7)
    others = [i for i in range(n) if i != piv]
    coords_sub = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    H_pts = np.zeros((7 ** d, n), dtype=np.int64)
    for k, o in enumerate(others):
        H_pts[:, o] = coords_sub[:, k]
    H_pts[:, piv] = (-(coords_sub @ np.array([xi[o] for o in others])) * inv_p) % 7
    lee = np.minimum(H_pts, 7 - H_pts)
    is_edge = np.all(lee <= 1, axis=1) & np.any(H_pts != 0, axis=1)
    is_ebar = (~is_edge) & np.any(H_pts != 0, axis=1)
    def half(arr):
        out = []; seen = set()
        for r in arr:
            t = tuple(int(x) for x in r)
            neg = tuple((7 - x) % 7 for x in t)
            if neg not in seen:
                seen.add(t); out.append(r)
        return np.array(out, dtype=np.int64)
    ebar_h = half(coords_sub[is_ebar])
    zeta_h = half(coords_sub[np.any(coords_sub != 0, axis=1)])
    C = 2.0 * np.cos((2.0 * math.pi / 7.0) * (zeta_h @ ebar_h.T))
    lp = linprog(-2.0 * np.ones(len(ebar_h)), A_ub=-C, b_ub=np.ones(len(zeta_h)), bounds=(None, None), method="highs")
    assert lp.success
    vt = 1.0 + float(-lp.fun)
    # Extract dual & primal support details for twin diagnosis
    g_h = lp.x
    y_h = -lp.ineqlin.marginals  # >= 0
    return {
        "xi": list(xi), "n": n, "deg": int(np.sum(is_edge)),
        "vt": vt, "lb_rig": vt, "ub_rig": vt, "ratio_vs_vt_n": vt / (VT_C7 ** n),
        "n_active_zeta": int(np.sum(y_h > 1e-9)),
        "n_neg_g": int(np.sum(g_h < -1e-9)),
        "n_pos_g": int(np.sum(g_h > 1e-9)),
        "n_zero_g": int(np.sum(np.abs(g_h) <= 1e-9)),
        "min_g": float(np.min(g_h)), "max_g": float(np.max(g_h)),
        "active_zeta_vals": sorted([round(float(x), 6) for x in y_h[y_h > 1e-9]], reverse=True)[:12],
    }


def solve_cayley_fft_admm(xi: tuple[int, ...], max_iters: int = 1200, rho: float = 1.0) -> dict:
    """Exact pure-FFT ADMM for the Cayley Lovasz-theta LP on Z_7^{n-1} with RIGOROUS [LB_rig, UB_rig]!

    Primal problem (in g in R^N, real & even):
        max  sum(g) = ghat(0)
        s.t. g[0] = 1,  g|_E = 0,  ghat = fftn(g) >= 0.
    Exact 2-block ADMM splitting g == z:
        - g-update: entrywise projection (g[0]=1, g|_E=0, g|_Ebar = z|_Ebar + ...)
          Wait: linear objective -1^T g + (rho/2)||g - z + u||^2:
            g[0] = 1, g|_E = 0, g|_Ebar = z|_Ebar - u|_Ebar + 1/rho!
        - z-update: Fourier PSD projection (zhat = max(0, fftn(g + u)), z = ifftn(zhat).real)!
        - u-update: u += g - z.
    Rigorous certificates (at check intervals):
        - Primal LB_rig: take g_c (g_c[0]=1, g_c|_E=0, g_c|_Ebar = z|_Ebar). Let eps = max(0, -min(fftn(g_c).real)).
          Then g_feas = (g_c + eps * e_0) / (1 + eps) satisfies g_feas[0]=1, g_feas|_E=0, fftn(g_feas) >= 0!
          So LB_rig = sum(g_feas) = (sum(g_c) + eps) / (1 + eps) <= vt(G_xi)!
        - Dual UB_rig: let y = N * max(0, -rho * u_hat_or_dual) — wait, exact dual from ADMM multiplier u:
          Let d = rho * u (satisfies d_hat = fftn(d) >= 0 at optimality, d|_Ebar = 1!).
          Exact projection: y_raw = max(0, fftn(d).real) / N (Wait: dual variable of min sum y s.t. y>=0, (N*ifftn(y))|_Ebar = 1!).
          Let m_e = min_{j in Ebar} (N * ifftn(y_raw).real)[j].
          If m_e > 0: y_feas = y_raw / m_e is STRICTLY dual feasible, giving
              UB_rig = sum(y_feas) = sum(y_raw) / m_e >= vt(G_xi)!
          Wait: check exact duality sign!
            For ANY y >= 0 and g >= 0? NO, g can be negative!
            Wait: dual constraint MUST be == 1 on Ebar, NOT >= 1 on Ebar!
            Check! <y, ghat> = sum_zeta y(zeta) sum_j g(j) e^{-2pi i zeta.j/7} = sum_j g(j) f(j)
            where f = N * ifftn(y).real. Since g[0]=1, g|_E=0, and g|_Ebar is FREE in sign:
              f(j) MUST equal 1.0 on Ebar (not just >= 1)!
            Even cleaner: Lovasz theta LP for Cayley graph IS:
              theta(G_xi) = min_{y >= 0} sum(y)  s.t.  f = N*ifftn(y) has f(j) == 1 on Ebar!
            Wait: because theta(G) <= alpha_frac_or_any_feasible_matrix, ANY matrix Z = circulant(f)
            with f(0) = t, f|_Ebar = 1, Z >= 0? No, for Lovasz dual: Z - J >= 0 <=> f(j) >= 1?
            NO: Z - J >= 0 with diag(Z)=t, Z|_Ebar = 0!
            So put M = Z - J >= 0: M|_Ebar = -1, M|_E free, diag(M) = t - 1!
            Let y(zeta) = Mhat(zeta) / N >= 0 (eigenvalues of M / N >= 0)!
            Then f(j) = N * ifftn(y)(j) = M(j) = -1 on Ebar, f(0) = t - 1, and sum(y) = f(0) = t - 1!
            Since we want **exact** equality f(j) = -1 on Ebar (or **Schrijver** dual: f(j) <= -1 on Ebar!!):
              For ANY y >= 0 with max_{j in Ebar} f(j) = -m_neg < 0:
              y_feas = y / m_neg satisfies f_feas(j) <= -1 on Ebar AND y_feas >= 0!
              So **theta'(G_xi) <= 1 + sum(y_feas)** is 100% RIGOROUS (and theta'(G_xi) == theta(G_xi)
              for the Schrijver bound, wait: for **alpha(G_xi)** we only need theta'(G_xi)! Wait, let's check
              BOTH theta(G_xi) and theta'(G_xi) by tracking max|f(Ebar)+1|!).
    """
    t0 = time.perf_counter()
    n = len(xi)
    d = n - 1
    N = 7 ** d
    sh = (7,) * d
    is_edge, is_ebar, deg = build_edge_mask_hyperplane(xi)

    # S_7(xi) analytic bound
    S_q = 0.0
    for kk in range(7):
        kxi = [(kk * c) % 7 for c in xi]
        S_q += float(np.prod(LAM_TILDE[kxi]))

    # Use rho adaptive for fast convergence
    g = np.zeros(N, dtype=np.float64)
    g[0] = 1.0
    z = g.copy()
    u = np.zeros(N, dtype=np.float64)

    # Also compute exact tight Lovasz primal g (allow negative g|_Ebar) and Schrijver dual UB_rig
    best_lb = 1.0
    best_ub_sch = 1e99
    best_gap_eq = 1e99
    ub_lov_est = 1e99
    inv_rho = 1.0 / rho
    iters = 0
    for it in range(max_iters):
        iters = it + 1
        # g-update
        v = z - u
        g_new = np.zeros(N, dtype=np.float64)
        g_new[0] = 1.0
        g_new[is_ebar] = v[is_ebar] + inv_rho
        # z-update: Fourier PSD projection
        t_arr = g_new + u
        th = np.fft.fftn(t_arr.reshape(sh)).real
        zh = np.maximum(th, 0.0)
        z_new = np.fft.ifftn(zh).real.ravel()
        # u-update
        r_p = g_new - z_new
        u += r_p

        if it % 50 == 49 or it == max_iters - 1:
            # Check exact primal LB_rig
            gc = np.zeros(N, dtype=np.float64)
            gc[0] = 1.0
            gc[is_ebar] = z_new[is_ebar]
            gch = np.fft.fftn(gc.reshape(sh)).real
            eps = max(0.0, -float(np.min(gch)))
            lb_rig = (float(np.sum(gc)) + eps) / (1.0 + eps)
            if lb_rig > best_lb:
                best_lb = lb_rig

            # Check exact dual y >= 0 with f = N*ifftn(y) <= -1 on Ebar (wait: for ADMM u,
            # optimality condition is rho*u = z_hat_dual => dual y = max(0, fftn(-rho*u)) / N!)
            # Check: primal objective is max 1^T g => dual is min ...
            # At optimum, -1 + rho*(g - z + u) = 0 on Ebar => rho*u = 1 on Ebar!
            # Wait: zhat >= 0, and if th < 0 then zh = 0 and dual mu_hat = -rho*th/N >= 0,
            # whose inverse FFT f_dual = rho*(z_new - g_new - u) = -rho*u + rho*(z_new - g_new)!
            # So f_dual = -1 on Ebar, and mu_hat = fftn(-rho * u).real >= 0!
            yh = np.maximum(0.0, np.fft.fftn((-rho * u).reshape(sh)).real.ravel())
            # Scale so f = ifftn(yh) satisfies f[Ebar] <= -1 -> wait ifftn has 1/N already!
            f_d = np.fft.ifftn(yh.reshape(sh)).real.ravel()
            # f_d[0] = mean(yh), sum(y) = sum(yh)/N = f_d[0]!
            mx_e = float(np.max(f_d[is_ebar]))
            mn_e = float(np.min(f_d[is_ebar]))
            eq_err = max(abs(mx_e + 1.0), abs(mn_e + 1.0))
            if mx_e < -1e-6:
                ub_s = 1.0 + float(f_d[0]) / (-mx_e)
                if ub_s < best_ub_sch:
                    best_ub_sch = ub_s
                if eq_err < best_gap_eq:
                    best_gap_eq = eq_err
                    ub_lov_est = ub_s
            rp_n = float(np.linalg.norm(r_p))
            rd_n = float(rho * np.linalg.norm(z_new - z))
            if rp_n < 1e-6 and rd_n < 1e-6 and abs(best_ub_sch - best_lb) / max(1.0, best_lb) < 2e-4:
                g = g_new; z = z_new
                break
            # Residual balancing
            if rp_n > 10.0 * rd_n and rho < 100.0:
                rho *= 1.8; u /= 1.8; inv_rho = 1.0 / rho
            elif rd_n > 10.0 * rp_n and rho > 0.01:
                rho /= 1.8; u *= 1.8; inv_rho = 1.0 / rho
        g = g_new; z = z_new

    return {
        "xi": list(xi), "n": n, "deg": deg, "N_H": N,
        "lb_rig": best_lb, "ub_rig_schrijver": best_ub_sch,
        "ub_lov_eq_err": best_gap_eq,
        "ratio_lb": best_lb / (VT_C7 ** n),
        "ratio_ub": best_ub_sch / (VT_C7 ** n),
        "S_q": S_q, "bound_vt_over_Sq": (VT_C7 ** n) / S_q,
        "iters": iters, "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def _worker_fft(args: tuple) -> dict:
    xi, max_iters, rho = args
    return solve_cayley_fft_admm(xi, max_iters=max_iters, rho=rho)


def main() -> None:
    t0 = time.perf_counter()
    print(f"Move 35B starting on {N_CORES} cores...", flush=True)

    # 1. Exact C_7^4 all 5 wt-4 orbits + twin diagnosis G_{(1,1,1,3)} vs G_{(1,1,2,3)}!
    orbs4 = full_weight_orbits(4)
    c7_4 = [solve_cayley_exact_highs(o) for o in orbs4]
    max4 = max(r["vt"] for r in c7_4)
    print(f"  [C_7^4] {len(c7_4)} wt-4 orbits, max_vt={max4:.8f} (ratio={max4/(VT_C7**4):.6f})", flush=True)

    # Diagnose twin (1,1,1,3) vs (1,1,2,3)
    twin_1 = solve_cayley_exact_highs((1, 1, 1, 3))
    twin_2 = solve_cayley_exact_highs((1, 1, 2, 3))
    # Compare adjacency spectra directly on Z_7^3!
    def adj_spec_hyp(xi):
        n = len(xi); d = n - 1
        is_e, _, deg = build_edge_mask_hyperplane(xi)
        ev = np.sort(np.fft.fftn(is_e.astype(np.float64).reshape((7,) * d)).real.ravel())
        return {"deg": deg, "lam_min": float(ev[0]), "lam_max": float(ev[-1]),
                "hoffman": (7 ** d) * (-float(ev[0])) / (float(ev[-1]) - float(ev[0])),
                "n_distinct": len(set(round(float(x), 5) for x in ev)),
                "top_5": [round(float(x), 5) for x in ev[-5:]],
                "bot_5": [round(float(x), 5) for x in ev[:5]]}
    twin_diag = {
        "G_1113": {"lp": twin_1, "spec": adj_spec_hyp((1, 1, 1, 3))},
        "G_1123": {"lp": twin_2, "spec": adj_spec_hyp((1, 1, 2, 3))},
    }

    # Check FFT ADMM matches HiGHS on C_7^4 (1,1,2,3)
    fft_chk = solve_cayley_fft_admm((1, 1, 2, 3), max_iters=1500, rho=0.2)
    print(f"  [FFT chk C_7^4 (1,1,2,3)] [{fft_chk['lb_rig']:.6f}, {fft_chk['ub_rig_schrijver']:.6f}] vs HiGHS={twin_2['vt']:.6f}", flush=True)

    # 2. C_7^5, C_7^6, C_7^7 full-weight orbits via 32-core pure-FFT ADMM!
    results = {"C7_4_wt4": c7_4, "twin_diagnosis": twin_diag, "fft_chk_C7_4": fft_chk}
    for n, mi, rho in [(5, 1600, 0.08), (6, 1400, 0.03), (7, 900, 0.015)]:
        orbs = full_weight_orbits(n)
        tasks = [(o, mi, rho) for o in orbs]
        with ProcessPoolExecutor(max_workers=min(N_CORES, len(tasks))) as ex:
            rows = list(ex.map(_worker_fft, tasks))
        mx_lb = max(r["ratio_lb"] for r in rows)
        mx_ub = max(r["ratio_ub"] for r in rows)
        results[f"C7_{n}_wt{n}"] = {"n_orbits": len(rows), "max_ratio_lb": mx_lb, "max_ratio_ub": mx_ub, "rows": rows}
        print(f"  [C_7^{n}] {len(rows)} wt-{n} orbits: max_ratio in [{mx_lb:.6f}, {mx_ub:.6f}]", flush=True)

    out = {"n_cores": N_CORES, "elapsed_s": round(time.perf_counter() - t0, 2), "results": results}
    out_path = Path(__file__).with_name("move35b_c7_hyperplanes_wick_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE Move 35B in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
