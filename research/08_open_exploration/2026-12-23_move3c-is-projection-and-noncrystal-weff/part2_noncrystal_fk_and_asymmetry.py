#!/usr/bin/env python3
"""Move 3c Part 2: Exact 2^n subset-averaged f_p(k), w_eff, asymmetry loss, stay/move-chiral
split, k_3(xi)=1 Fourier identity, and algebraic norm check (1+2u_1)^3 = 7(-1+2u_1+4u_1^2).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

OUT_DIR = Path(__file__).resolve().parent

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_INV_U1_C7 = math.log(1.0 / U1_C7)

U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
LN_INV_U1_C5 = math.log(1.0 / U1_C5)

LN2 = math.log(2.0)
LN3 = math.log(3.0)
SLOPE_R = 2.0 * LN2
SLOPE_L = 6.0 * math.log(1.5)
RHO_CRIT_C7 = LN_INV_U1_C7 / SLOPE_R

LAM0_C7 = 7.0 / VT_C7
LR_C7 = {
    0: 1.0,
    1: (1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi / 7.0)) / LAM0_C7,
    6: (1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi / 7.0)) / LAM0_C7,
    2: (1.0 + 2.0 * U1_C7 * math.cos(4.0 * math.pi / 7.0)) / LAM0_C7,
    5: (1.0 + 2.0 * U1_C7 * math.cos(4.0 * math.pi / 7.0)) / LAM0_C7,
    3: 0.0,
    4: 0.0,
}


def phi3_scalar(c: float) -> float:
    c = min(1.0, max(1.0 / 3.0, c))
    if c >= 0.5:
        p = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * c - 1.0)))
        return 0.0 if p in (0.0, 1.0) else -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))
    a = (2.0 + math.sqrt(max(0.0, 6.0 * c - 2.0))) / 6.0
    b = max(0.0, 1.0 - 2.0 * a)
    return (-2.0 * a * math.log(a) if a > 0 else 0.0) + (-b * math.log(b) if b > 0 else 0.0)


def analyze_dist(p_list: list[float], q: int, n: int, u1: float, vt: float, ln_inv_u1: float) -> dict:
    p = np.maximum(0.0, np.array(p_list, dtype=np.float64))
    p /= p.sum()
    coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int64)
    act = np.nonzero(p > 1e-15)[0]
    m = len(act)
    qx_l, qd_l, qw_l = [], [], []
    for d in itertools.product((-1, 0, 1), repeat=n):
        dv = np.array(d, dtype=np.int64)
        uw = u1 ** int(np.count_nonzero(dv))
        yc = (coords[act] + dv) % q
        yi = np.zeros(m, dtype=np.int64)
        for j in range(n):
            yi = yi * q + yc[:, j]
        pw = p[act] * p[yi] * uw
        nz = pw > 1e-30
        if np.any(nz):
            qx_l.append(coords[act][nz])
            qd_l.append(np.tile(dv, (int(np.sum(nz)), 1)))
            qw_l.append(pw[nz])
    qx = np.vstack(qx_l)
    qd = np.vstack(qd_l)
    qw = np.concatenate(qw_l)
    Z = float(qw.sum())
    assert abs(Z - vt ** (-n)) < 1e-8
    qw /= Z
    ea = float(np.dot(qw, np.count_nonzero(qd, axis=1)))
    t_tot = ea * ln_inv_u1

    # Encode x base-q
    x_code = np.zeros(len(qw), dtype=np.int64)
    for j in range(n):
        x_code = x_code * q + qx[:, j]

    f_sum = np.zeros(n, dtype=np.float64)
    r2_sum = np.zeros(n, dtype=np.float64)
    cv_sum = np.zeros(n, dtype=np.float64)
    phi_sum = np.zeros(n, dtype=np.float64)
    s_sum = np.zeros(n, dtype=np.float64)
    chi_sum = np.zeros(n, dtype=np.float64)
    cnt = np.zeros(n, dtype=np.int64)

    # Also track per-coordinate marginal alpha_i & q_+/q_- asymmetry at k=0
    alphas = np.zeros(n, dtype=np.float64)
    f0_per_coord = np.zeros(n, dtype=np.float64)
    asym_gap_k0 = np.zeros(n, dtype=np.float64)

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
                up, pinv = np.unique(pg, return_inverse=True)
                gm = np.bincount(pinv, weights=km)
                ps = km / gm[pinv]
                c_i = np.bincount(pinv, weights=ps * ps)
                ec = float(np.dot(gm, c_i))

                f_sum[k] += 1.0 - ec
                r2_sum[k] += float(np.dot(gm, -np.log(c_i)))
                cv_sum[k] += float(np.dot(gm, np.maximum(SLOPE_R * (1.0 - c_i), LN3 - SLOPE_L * (c_i - 1.0 / 3.0))))
                phi_sum[k] += float(np.dot(gm, np.array([phi3_scalar(float(c)) for c in c_i])))

                syms_u = uk % 3
                p3 = np.zeros((len(up), 3), dtype=np.float64)
                p3[pinv, syms_u] = ps
                alpha = p3[:, 0] + p3[:, 2]
                hb = np.zeros_like(alpha)
                ma = (alpha > 0.0) & (alpha < 1.0)
                am = alpha[ma]
                hb[ma] = -(am * np.log(am) + (1.0 - am) * np.log(1.0 - am))
                s_sum[k] += float(np.dot(gm, hb - alpha * ln_inv_u1))
                mp = alpha > 0.0
                rp = p3[mp, 2] / alpha[mp]
                hc = np.zeros_like(rp)
                mr = (rp > 0.0) & (rp < 1.0)
                rm = rp[mr]
                hc[mr] = -(rm * np.log(rm) + (1.0 - rm) * np.log(1.0 - rm))
                chi_sum[k] += float(np.dot(gm[mp], alpha[mp] * hc))
                cnt[k] += 1

                if k == 0:
                    alphas[i] = float(np.dot(gm, alpha))
                    f0_per_coord[i] = 1.0 - ec
                    # Asymmetry = 2 * E_q[(q_+ - q_-)^2 / 4] = (1/2) * E_q[(q_+ - q_-)^2]
                    asym_gap_k0[i] = 0.5 * float(np.dot(gm, (p3[:, 2] - p3[:, 0]) ** 2))

    f_k = f_sum / cnt
    max_mono_viol = float(max(0.0, *(f_k[k + 1] - f_k[k] for k in range(n - 1)))) if n > 1 else 0.0
    assert max_mono_viol < 1e-12, f"Non-monotone f_p: {max_mono_viol}"

    sum_f = float(np.sum(f_k))
    R_lin_avg = SLOPE_R * sum_f - t_tot
    R_2_avg = float(np.sum(r2_sum / cnt)) - t_tot
    R_conv_avg = float(np.sum(cv_sum / cnt)) - t_tot
    R_phi_avg = float(np.sum(phi_sum / cnt)) - t_tot
    sum_S_avg = float(np.sum(s_sum / cnt))
    sum_chi_avg = float(np.sum(chi_sum / cnt))
    H_p = float(-np.sum(p[p > 1e-18] * np.log(p[p > 1e-18])))
    H_minus_L = H_p - n * math.log(vt)
    id_err = abs((sum_S_avg + sum_chi_avg) - H_minus_L)
    assert id_err < 1e-9, f"Stay/move-chiral avg err: {id_err}"

    # Asymmetry comparison at k = 0
    bar_alpha = float(np.mean(alphas))
    sym_f0_mean = float(np.mean(2.0 * alphas - 1.5 * alphas * alphas))
    onesided_f0_mean = float(np.mean(2.0 * alphas * (1.0 - alphas)))

    # Optional k_3(xi)=1 identity check for C_7
    k3_err = None
    if q == 7:
        base_a = (2.0 * U1_C7) / (1.0 + 2.0 * U1_C7)
        theo_a = np.full(n, base_a, dtype=np.float64)
        for xi in itertools.product(range(7), repeat=n):
            if sum(1 for x in xi if x in (3, 4)) != 1:
                continue
            pos3 = next(j for j, x in enumerate(xi) if x in (3, 4))
            ang = 2.0 * math.pi * (coords @ np.array(xi, dtype=np.int64)) / 7.0
            ph2 = float(np.dot(p, np.cos(ang)) ** 2 + np.dot(p, np.sin(ang)) ** 2)
            if ph2 < 1e-24:
                continue
            prod = 1.0
            for j in range(n):
                if j != pos3:
                    prod *= LR_C7[xi[j]]
            theo_a[pos3] -= (1.0 / LAM0_C7) * prod * ph2
        k3_err = float(np.max(np.abs(alphas - theo_a)))
        assert k3_err < 1e-7, f"k3=1 err: {k3_err}"

    return {
        "q": q,
        "n": n,
        "support": int(np.sum(p > 1e-10)),
        "H": H_p,
        "H_minus_L": H_minus_L,
        "norm2_sq": float(np.dot(p, p)),
        "E_a": ea,
        "bar_alpha": bar_alpha,
        "f_k": f_k.tolist(),
        "f_k_norm": (f_k / f_k[0]).tolist() if f_k[0] > 1e-14 else [0.0] * n,
        "w_eff": float(np.mean(f_k) / f_k[0]) if f_k[0] > 1e-14 else 0.0,
        "rho_avg": (sum_f / ea) if ea > 1e-14 else 0.0,
        "R_lin_avg": R_lin_avg,
        "R_2_avg": R_2_avg,
        "R_conv_avg": R_conv_avg,
        "R_phi_avg": R_phi_avg,
        "sum_S_avg": sum_S_avg,
        "sum_chi_avg": sum_chi_avg,
        "sm_ch_err": id_err,
        "f0_true": float(f_k[0]),
        "f0_sym_formula": sym_f0_mean,
        "f0_onesided_lb": onesided_f0_mean,
        "f0_over_alpha": float(f_k[0] / bar_alpha) if bar_alpha > 1e-14 else 0.0,
        "asym_gap_k0_mean": float(np.mean(asym_gap_k0)),
        "max_mono_viol": max_mono_viol,
        "k3_err": k3_err,
    }


def main() -> None:
    t0 = time.perf_counter()
    p1 = json.loads((OUT_DIR / "results_part1.json").read_text(encoding="utf-8"))

    # Algebraic identity check: (1 + 2u_1)^3 = 7(-1 + 2u_1 + 4u_1^2), unit norm -1
    # Minimal poly of u_1: u_1^3 = 2u_1^2 + u_1 - 1
    lhs = (1.0 + 2.0 * U1_C7) ** 3
    rhs = 7.0 * (-1.0 + 2.0 * U1_C7 + 4.0 * U1_C7 * U1_C7)
    assert abs(lhs - rhs) < 1e-13
    # Galois conjugates of u_1: 1/(2 cos(pi*k/7)) for k = 1, 3, 5
    unit_norm = 1.0
    for k in (1, 3, 5):
        uk = 1.0 / (2.0 * math.cos(math.pi * k / 7.0))
        unit_norm *= (-1.0 + 2.0 * uk + 4.0 * uk * uk)
    assert abs(unit_norm - (-1.0)) < 1e-11
    print(f"[Algebraic check] (1+2u1)^3 - 7(-1+2u1+4u1^2) = {lhs-rhs:.2e}, N(unit) = {unit_norm:.12f}", flush=True)

    targets = [
        ("C5_sq_I5", p1["C5_sq_I5"]["p"], 5, 2, U1_C5, VT_C5, LN_INV_U1_C5),
        ("P2_proj_I10", p1["C7_sq"]["proj_I10"]["p"], 7, 2, U1_C7, VT_C7, LN_INV_U1_C7),
        ("P2_max_norm", p1["C7_sq"]["hunt"]["max_norm2"]["p"], 7, 2, U1_C7, VT_C7, LN_INV_U1_C7),
        ("P2_min_H", p1["C7_sq"]["hunt"]["min_H"]["p"], 7, 2, U1_C7, VT_C7, LN_INV_U1_C7),
        ("P2_min_Rlin_avg", p1["C7_sq"]["hunt"]["min_Rlin_avg"]["p"], 7, 2, U1_C7, VT_C7, LN_INV_U1_C7),
        ("P3_n3_base", p1["C7_cube"]["n3_base"]["p"], 7, 3, U1_C7, VT_C7, LN_INV_U1_C7),
        ("P3_proj_I33_orb0", p1["C7_cube"]["proj_I33_orb0"]["p"], 7, 3, U1_C7, VT_C7, LN_INV_U1_C7),
        ("P3_proj_I33_orb103", p1["C7_cube"]["proj_I33_orb103"]["p"], 7, 3, U1_C7, VT_C7, LN_INV_U1_C7),
        ("P3_max_norm", p1["C7_cube"]["hunt"]["max_norm2"]["p"], 7, 3, U1_C7, VT_C7, LN_INV_U1_C7),
        ("P3_min_H", p1["C7_cube"]["hunt"]["min_H"]["p"], 7, 3, U1_C7, VT_C7, LN_INV_U1_C7),
        ("P3_min_Rlin_avg", p1["C7_cube"]["hunt"]["min_Rlin_avg"]["p"], 7, 3, U1_C7, VT_C7, LN_INV_U1_C7),
    ]

    results = {}
    print("\n=== Exact S_n-Averaged f_p(k), w_eff, Asymmetry & k_3=1 Check ===", flush=True)
    for name, plist, q, n, u1, vt, liu in targets:
        r = analyze_dist(plist, q, n, u1, vt, liu)
        results[name] = r
        k3_str = f"{r['k3_err']:.1e}" if r["k3_err"] is not None else "n/a"
        print(
            f"  [{name:18s}] supp={r['support']:3d} H={r['H']:.5f} ||p||^2={r['norm2_sq']:.6f} "
            f"w_eff={r['w_eff']:.4f} rho_avg={r['rho_avg']:.5f} "
            f"R_lin_avg={r['R_lin_avg']:+.5f} R_2_avg={r['R_2_avg']:+.5f} R_phi_avg={r['R_phi_avg']:+.5f} "
            f"f0/a={r['f0_over_alpha']:.4f} asym={r['asym_gap_k0_mean']:.5f} "
            f"k3={k3_str}",
            flush=True,
        )

    c7_entries = [v for k, v in results.items() if k.startswith("P")]
    payload = {
        "schema": "move3c_part2_noncrystal_fk_and_asymmetry/1",
        "ramified_norm_check": {"lhs_minus_rhs": lhs - rhs, "unit_norm": unit_norm, "prior_art": "Gen 4-5 Thm G13/G15 & exp16"},
        "results": results,
        "summary": {
            "all_monotone": all(v["max_mono_viol"] < 1e-12 for v in results.values()),
            "all_k3_exact": all(v["k3_err"] < 1e-7 for v in c7_entries),
            "min_R_lin_avg_C7": min(v["R_lin_avg"] for v in c7_entries),
            "min_R_2_avg_C7": min(v["R_2_avg"] for v in c7_entries),
            "min_R_phi_avg_C7": min(v["R_phi_avg"] for v in c7_entries),
            "min_rho_avg_C7": min(v["rho_avg"] for v in c7_entries),
            "min_w_eff_C7": min(v["w_eff"] for v in c7_entries),
            "elapsed_sec": time.perf_counter() - t0,
        },
    }
    out_path = OUT_DIR / "results_part2.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\n[Part 2] min_R_lin_avg={payload['summary']['min_R_lin_avg_C7']:+.6f} min_rho_avg={payload['summary']['min_rho_avg_C7']:.5f} min_w_eff={payload['summary']['min_w_eff_C7']:.4f} elapsed={payload['summary']['elapsed_sec']:.2f}s", flush=True)
    print(f"[Part 2] wrote {out_path}")


if __name__ == "__main__":
    main()
