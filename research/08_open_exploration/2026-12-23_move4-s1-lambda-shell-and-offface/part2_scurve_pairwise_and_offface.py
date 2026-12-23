#!/usr/bin/env python3
"""Move 4 Part 2: f_p(k) S-curve / pairwise-drop tangent audit & off-face s in [u_1, 0.90]
sweep of S_n-averaged R_lin^{(2 ln 2)}(p_s; s) and rho_avg(p_s; s) on C_7^{1,2,3} (+ C_5^2 control).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[2]

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
LN2 = math.log(2.0)
SLOPE_R = 2.0 * LN2


def build_W1(q: int, s: float) -> np.ndarray:
    W = np.eye(q, dtype=np.float64)
    for i in range(q):
        W[i, (i + 1) % q] = s
        W[i, (i - 1) % q] = s
    return W


def matvec_Ws(p: np.ndarray, W1: np.ndarray, q: int, n: int) -> np.ndarray:
    """Exact Kronecker matvec W_s^{otimes n} p in O(n * q^{n+1})."""
    arr = p.reshape((q,) * n)
    for ax in range(n):
        arr = np.tensordot(W1, arr, axes=([1], [ax]))
        arr = np.moveaxis(arr, 0, ax)
    return arr.reshape(-1)


def minimize_mn_s(q: int, n: int, s: float, seeds: list[np.ndarray], rng: np.random.Generator, n_rand: int = 10) -> dict:
    """Find global minimizer p_s in Delta(Z_q^n) of m_n(s) = p^T W_s^{otimes n} p with KKT check."""
    N = q ** n
    W1 = build_W1(q, s)

    def obj_and_grad(p: np.ndarray) -> tuple[float, np.ndarray]:
        Wp = matvec_Ws(p, W1, q, n)
        return float(np.dot(p, Wp)), 2.0 * Wp

    def exact_line_step(p: np.ndarray, v: np.ndarray) -> float:
        Wp = matvec_Ws(p, W1, q, n)
        Wv = matvec_Ws(v, W1, q, n)
        d = v - p
        Wd = Wv - Wp
        denom = float(np.dot(d, Wd))
        numer = float(np.dot(p, Wd))
        if denom > 1e-18:
            alpha = -numer / denom
            alpha = max(0.0, min(1.0, alpha))
            return alpha
        # Negative or zero curvature: minimum is at an endpoint
        return 1.0 if float(np.dot(v, Wv)) < float(np.dot(p, Wp)) else 0.0

    def fast_fw_polish(p0: np.ndarray, iters: int = 40) -> np.ndarray:
        p = np.maximum(0.0, p0)
        p /= p.sum()
        for _ in range(iters):
            Wp = matvec_Ws(p, W1, q, n)
            idx_min = int(np.argmin(Wp))
            v = np.zeros(N, dtype=np.float64)
            v[idx_min] = 1.0
            a = exact_line_step(p, v)
            if a <= 1e-12:
                break
            p = (1.0 - a) * p + a * v
        return p

    all_seeds = list(seeds)
    # Add pure uniform + random Dirichlet seeds
    all_seeds.append(np.full(N, 1.0 / N))
    for _ in range(n_rand):
        all_seeds.append(rng.dirichlet(np.ones(N) * 0.5))

    best_val = float("inf")
    best_p = None
    for p0 in all_seeds:
        p_fw = fast_fw_polish(p0, iters=30)
        # SLSQP polish for tight KKT residual
        if N <= 49:
            res = minimize(
                obj_and_grad, p_fw, jac=True, method="SLSQP",
                bounds=[(0.0, 1.0)] * N,
                constraints=[{"type": "eq", "fun": lambda x: np.sum(x) - 1.0, "jac": lambda x: np.ones(N)}],
                options={"ftol": 1e-13, "maxiter": 200},
            )
            p_cand = np.maximum(0.0, res.x)
            p_cand /= p_cand.sum()
        else:
            # For N=343, use projected multiplicative-weights + FW pairwise polish (exact & ultra-fast!)
            p_cand = p_fw.copy()
            for _ in range(1500):
                Wp = matvec_Ws(p_cand, W1, q, n)
                # Pairwise away-step FW: move mass from max-Wp active vertex to min-Wp vertex!
                act = p_cand > 1e-12
                if not np.any(act):
                    break
                i_min = int(np.argmin(Wp))
                Wp_act = np.where(act, Wp, -np.inf)
                i_max = int(np.argmax(Wp_act))
                gap = float(Wp[i_max] - Wp[i_min])
                if gap < 1e-10:
                    break
                # Compute exact optimal step t in [0, p_cand[i_max]] moving mass i_max -> i_min
                d = np.zeros(N, dtype=np.float64)
                d[i_min] = 1.0
                d[i_max] = -1.0
                Wd = matvec_Ws(d, W1, q, n)
                denom = float(np.dot(d, Wd))
                numer = float(np.dot(p_cand, Wd))
                max_t = float(p_cand[i_max])
                if denom > 1e-18:
                    t = max(0.0, min(max_t, -numer / denom))
                else:
                    t = max_t
                if t <= 1e-15:
                    break
                p_cand[i_min] += t
                p_cand[i_max] -= t
                if p_cand[i_max] < 1e-15:
                    p_cand[i_max] = 0.0
        val = float(np.dot(p_cand, matvec_Ws(p_cand, W1, q, n)))
        if val < best_val:
            best_val = val
            best_p = p_cand.copy()

    Wp = matvec_Ws(best_p, W1, q, n)
    mn = float(np.dot(best_p, Wp))
    kkt_viol = float(max(0.0, mn - float(np.min(Wp))))
    return {"m_n": mn, "inv_m_n_root": (1.0 / mn) ** (1.0 / n), "kkt_viol": kkt_viol, "p": best_p}


def phi3_scalar(c: float) -> float:
    c = min(1.0, max(1.0 / 3.0, c))
    if c >= 0.5:
        p = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * c - 1.0)))
        return 0.0 if p in (0.0, 1.0) else -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))
    a = (2.0 + math.sqrt(max(0.0, 6.0 * c - 2.0))) / 6.0
    b = max(0.0, 1.0 - 2.0 * a)
    return (-2.0 * a * math.log(a) if a > 0 else 0.0) + (-b * math.log(b) if b > 0 else 0.0)


def eval_offface_metrics(p: np.ndarray, q: int, n: int, s: float) -> dict:
    """Exact S_n-averaged R_lin^{(2 ln 2)}, R_2, R_phi, rho_avg, w_eff, Delta_n(s), Lambda_n(s)."""
    p = np.maximum(0.0, p)
    p /= p.sum()
    ln_inv_s = math.log(1.0 / s)
    rho_crit = ln_inv_s / SLOPE_R

    coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int64)
    act = np.nonzero(p > 1e-13)[0]
    m = len(act)
    qx_l, qd_l, qw_l = [], [], []
    for d in itertools.product((-1, 0, 1), repeat=n):
        dv = np.array(d, dtype=np.int64)
        uw = s ** int(np.count_nonzero(dv))
        yc = (coords[act] + dv) % q
        yi = np.zeros(m, dtype=np.int64)
        for j in range(n):
            yi = yi * q + yc[:, j]
        pw = p[act] * p[yi] * uw
        nz = pw > 1e-28
        if np.any(nz):
            qx_l.append(coords[act][nz])
            qd_l.append(np.tile(dv, (int(np.sum(nz)), 1)))
            qw_l.append(pw[nz])
    qx = np.vstack(qx_l)
    qd = np.vstack(qd_l)
    qw = np.concatenate(qw_l)
    mn = float(qw.sum())
    qw /= mn
    ea = float(np.dot(qw, np.count_nonzero(qd, axis=1)))
    t_tot = ea * ln_inv_s

    x_code = np.zeros(len(qw), dtype=np.int64)
    for j in range(n):
        x_code = x_code * q + qx[:, j]

    f_sum = np.zeros(n, dtype=np.float64)
    r2_sum = np.zeros(n, dtype=np.float64)
    phi_sum = np.zeros(n, dtype=np.float64)
    cnt = np.zeros(n, dtype=np.int64)

    for k in range(n):
        for S in itertools.combinations(range(n), k):
            gkey = x_code.copy()
            for sc in S:
                gkey = gkey * 3 + (qd[:, sc] + 1)
            for i in range(n):
                if i in S:
                    continue
                fk = gkey * 3 + (qd[:, i] + 1)
                uk, inv = np.unique(fk, return_inverse=True)
                km = np.bincount(inv, weights=qw)
                pg = uk // 3
                _, pinv = np.unique(pg, return_inverse=True)
                gm = np.bincount(pinv, weights=km)
                ps = km / gm[pinv]
                c_i = np.bincount(pinv, weights=ps * ps)
                ec = float(np.dot(gm, c_i))
                f_sum[k] += 1.0 - ec
                r2_sum[k] += float(np.dot(gm, -np.log(c_i)))
                phi_sum[k] += float(np.dot(gm, np.array([phi3_scalar(float(c)) for c in c_i])))
                cnt[k] += 1

    f_k = f_sum / cnt
    sum_f = float(np.sum(f_k))
    H_p = float(-np.sum(p[p > 1e-18] * np.log(p[p > 1e-18])))
    delta_n = (H_p + math.log(mn)) / n
    r_lin = SLOPE_R * sum_f - t_tot
    r_2 = float(np.sum(r2_sum / cnt)) - t_tot
    r_phi = float(np.sum(phi_sum / cnt)) - t_tot
    rho_avg = (sum_f / ea) if ea > 1e-12 else None
    w_eff = float(np.mean(f_k) / f_k[0]) if f_k[0] > 1e-12 else 0.0
    return {
        "s": s,
        "m_n": mn,
        "inv_m_n_root": (1.0 / mn) ** (1.0 / n),
        "support": int(np.sum(p > 1e-8)),
        "H": H_p,
        "Delta_n": delta_n,
        "Lambda_n": ea / n,
        "E_a": ea,
        "rho_crit": rho_crit,
        "rho_avg": rho_avg,
        "rho_over_crit": (rho_avg / rho_crit) if (rho_avg is not None and rho_crit > 0) else None,
        "w_eff": w_eff,
        "R_lin_avg": r_lin,
        "R_2_avg": r_2,
        "R_phi_avg": r_phi,
    }


def analyze_scurve(name: str, f_k: list[float]) -> dict:
    n = len(f_k)
    f = np.array(f_k, dtype=np.float64)
    f0 = float(f[0])
    if n <= 1 or f0 <= 1e-14:
        return {"n": n, "f0": f0, "degenerate": True}
    fn = f / f0
    d1 = f[:-1] - f[1:]
    k_star = int(np.argmax(d1))
    # Linear tangent bound from k=0, 1 only: f_tan(k) = max(0, f_0 - k*(f_0 - f_1))
    slope01 = float(f[0] - f[1])
    f_tan = np.maximum(0.0, f[0] - np.arange(n, dtype=np.float64) * slope01)
    # Check whether f_tan(k) <= f(k) for ALL k (valid lower bound!)
    max_tan_overshoot = float(np.max(f_tan - f))
    tan_area_ratio = float(np.sum(f_tan) / np.sum(f))
    # Best power-law fit gamma for (1 - k/n)^gamma <= f_k/f_0
    gammas = []
    for k in range(1, n):
        if fn[k] > 1e-12:
            gammas.append(math.log(fn[k]) / math.log(1.0 - k / n))
    min_gamma_lb = float(max(gammas)) if gammas else None
    return {
        "n": n,
        "f0": f0,
        "w_eff": float(np.mean(fn)),
        "drop_01_norm": float(1.0 - fn[1]),
        "inflection_k": k_star,
        "inflection_frac": k_star / n,
        "max_tan_overshoot_norm": max_tan_overshoot / f0,
        "tan_is_valid_lb": bool(max_tan_overshoot <= 1e-12),
        "tan_area_ratio": tan_area_ratio,
        "min_gamma_power_lb": min_gamma_lb,
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026122306)

    # 1. S-curve & pairwise-drop tangent audit on Move 3b + Move 3c curves
    print("=== 1. f_p(k) S-Curve Inflection & Pairwise-Drop Tangent Audit ===", flush=True)
    m3b_p2 = json.loads((REPO_ROOT / "research/08_open_exploration/2026-12-23_move3b-rlin-anneal-and-fk-curve/results_part2.json").read_text(encoding="utf-8"))
    m3c_p1 = json.loads((REPO_ROOT / "research/08_open_exploration/2026-12-23_move3c-is-projection-and-noncrystal-weff/results_part1.json").read_text(encoding="utf-8"))
    m3c_p2 = json.loads((REPO_ROOT / "research/08_open_exploration/2026-12-23_move3c-is-projection-and-noncrystal-weff/results_part2.json").read_text(encoding="utf-8"))

    scurves = {}
    for k, v in m3b_p2["fk_curves"].items():
        sc = analyze_scurve(k, v["f_k"])
        scurves[k] = sc
        g_str = f"{sc['min_gamma_power_lb']:.2f}" if sc["min_gamma_power_lb"] is not None else "n/a"
        print(
            f"  [{k:12s}] n={sc['n']:2d} w_eff={sc['w_eff']:.4f} drop01={sc['drop_01_norm']:.3f} "
            f"infl={sc['inflection_k']}/{sc['n']} ({sc['inflection_frac']:.2f}) "
            f"tan_valid={str(sc['tan_is_valid_lb']):5s} overshoot={sc['max_tan_overshoot_norm']:.4f} "
            f"tan_area/true={sc['tan_area_ratio']:.3f} min_gamma={g_str}",
            flush=True,
        )
    for k in ("P2_max_norm", "P3_proj_I33_orb103"):
        sc = analyze_scurve(k, m3c_p2["results"][k]["f_k"])
        scurves[k] = sc
        print(
            f"  [{k:12s}] n={sc['n']:2d} w_eff={sc['w_eff']:.4f} drop01={sc['drop_01_norm']:.3f} "
            f"tan_valid={str(sc['tan_is_valid_lb']):5s} overshoot={sc['max_tan_overshoot_norm']:.4f} "
            f"tan_area/true={sc['tan_area_ratio']:.3f}",
            flush=True,
        )

    # 2. Off-face s in [u_1, 0.90] sweep
    print("\n=== 2. Off-Face s in [u_1, 0.90] Global-Minimizer Sweep ===", flush=True)
    s_grid = [U1_C7, 0.57, 0.60, 0.65, 0.70, 0.75, 0.80, 0.90]

    # Build IS seeds for n=2, 3
    I10 = m3c_p1["C7_sq"]["I10"]
    p_i10_u = np.zeros(49)
    p_i10_u[I10] = 0.1
    I33_0 = m3c_p1["C7_cube"]["I33_orb0"]
    p_i33_0_u = np.zeros(343)
    p_i33_0_u[I33_0] = 1.0 / 33.0
    I33_103 = m3c_p1["C7_cube"]["I33_orb103"]
    p_i33_103_u = np.zeros(343)
    p_i33_103_u[I33_103] = 1.0 / 33.0

    offface: dict[str, list[dict]] = {}
    saved_s065: dict[str, list[float]] = {}

    # C_5^2 control
    I5 = m3c_p1["C5_sq_I5"]["verts"]
    p5_u = np.zeros(25)
    p5_u[I5] = 0.2
    c5_rows = []
    for s in [U1_C5, 0.65, 0.75, 0.90, 1.0]:
        r = eval_offface_metrics(p5_u, 5, 2, s)
        assert abs(r["Delta_n"]) < 1e-12 and abs(r["Lambda_n"]) < 1e-12
        c5_rows.append(r)
    offface["C5_sq_ctrl"] = c5_rows
    print(f"  [C_5^2 ctrl] Delta_2 = Lambda_2 = 0 exact for all s in [u1(C5), 1.0]", flush=True)

    for n, seeds, n_rand in [
        (1, [np.array([0.2] * 5 + [0.0, 0.0]), np.array([1.0 / 3.0, 0, 1.0 / 3.0, 0, 1.0 / 3.0, 0, 0])], 6),
        (2, [p_i10_u, np.array(m3c_p1["C7_sq"]["hunt"]["max_norm2"]["p"]), np.array(m3c_p1["C7_sq"]["proj_I10"]["p"])], 10),
        (3, [p_i33_0_u, p_i33_103_u, np.array(m3c_p1["C7_cube"]["n3_base"]["p"]), np.array(m3c_p1["C7_cube"]["proj_I33_orb103"]["p"])], 6),
    ]:
        rows = []
        print(f"  --- C_7^{n} ---", flush=True)
        for s in s_grid:
            opt = minimize_mn_s(7, n, s, seeds, rng, n_rand=n_rand)
            m = eval_offface_metrics(opt["p"], 7, n, s)
            m["kkt_viol"] = opt["kkt_viol"]
            rows.append(m)
            if abs(s - 0.65) < 1e-12:
                saved_s065[str(n)] = opt["p"].tolist()
            rho_s = f"{m['rho_avg']:.4f}" if m["rho_avg"] is not None else "n/a"
            rat_s = f"{m['rho_over_crit']:.3f}" if m["rho_over_crit"] is not None else "n/a"
            print(
                f"    s={s:.4f} 1/m^1/n={m['inv_m_n_root']:.5f} supp={m['support']:3d} "
                f"Del={m['Delta_n']:.5f} Lam={m['Lambda_n']:.5f} w_eff={m['w_eff']:.4f} "
                f"rho={rho_s} (/{m['rho_crit']:.4f}={rat_s}) "
                f"R_lin={m['R_lin_avg']:+.5f} R_phi={m['R_phi_avg']:+.5f} kkt={opt['kkt_viol']:.1e}",
                flush=True,
            )
        offface[f"C7_{n}"] = rows

    # Global off-face check
    all_c7 = offface["C7_1"] + offface["C7_2"] + offface["C7_3"]
    min_rl = min(r["R_lin_avg"] for r in all_c7)
    min_rphi = min(r["R_phi_avg"] for r in all_c7)
    ratios = [r["rho_over_crit"] for r in all_c7 if r["rho_over_crit"] is not None]
    min_ratio = min(ratios) if ratios else None

    payload = {
        "schema": "move4_part2_scurve_and_offface/1",
        "scurves": scurves,
        "offface": offface,
        "saved_s065_p": saved_s065,
        "summary": {
            "any_tan_valid_lb_n_ge_6": any(scurves[k]["tan_is_valid_lb"] for k in ("n6_K", "n6_Kstar", "n9_sa_best", "n12_A", "n12_B", "n12_D153", "n12_sa_best")),
            "min_R_lin_avg_offface": min_rl,
            "min_R_phi_avg_offface": min_rphi,
            "min_rho_over_crit_offface": min_ratio,
            "R_lin_avg_survives_offface": bool(min_rl > 0.0),
            "elapsed_sec": time.perf_counter() - t0,
        },
    }
    out_path = OUT_DIR / "results_part2.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\n[Part 2] min_R_lin_avg={min_rl:+.6f} min_rho/crit={min_ratio:.3f} elapsed={payload['summary']['elapsed_sec']:.2f}s", flush=True)
    print(f"[Part 2] wrote {out_path}")


if __name__ == "__main__":
    main()
