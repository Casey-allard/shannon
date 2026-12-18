#!/usr/bin/env python3
"""
Stage 6 Exp 6A-2 Part C:
Complete exact WH-3 / Conditioned-Slice Identity (#165) / WH-2 S_ax diagnostic suite
across:
  - C_5^{2, 4} (|I| = 5, 25)
  - C_7^{1..5} (|I| = 3, 10, 33, 108, and all 3 non-isomorphic 367-crystals: ref367, C367_B, WIT_CAL5)
  - (C_7^c)^{2, 3} (|I| = 4, 8)
Checking every identity to < 1e-12!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
from pathlib import Path
from typing import Dict, List, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np

DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow")
STAGE5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5")
LOG_PATH = DIR / "exp6a2_wh3.log"
RES_PATH = DIR / "exp6a2_wh3_results.json"


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


def decode_coords(ids: List[int], n: int, d: int) -> np.ndarray:
    arr = np.empty((len(ids), d), dtype=np.int16)
    rem = np.array(ids, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        arr[:, j] = rem % n
        rem //= n
    return arr


def encode_coords(coords: np.ndarray, n: int) -> np.ndarray:
    weights = np.array([n ** (coords.shape[1] - 1 - j) for j in range(coords.shape[1])], dtype=np.int64)
    return coords.astype(np.int64) @ weights


def graph_kernel(kind: str) -> Tuple[int, np.ndarray, np.ndarray, float, float]:
    """
    Returns (n, f1_unnorm, w_prob, vartheta, C_ent).
      - f1_unnorm[0] = 1, w_prob = f1_unnorm / sum(f1_unnorm),
      - sum(f1_unnorm) = n / vartheta(G),
      - C_ent(G) = -sum_z w_prob[z] * ln(f1_unnorm[z]) (with 0*ln(0)=0).
    """
    if kind == "C5":
        n = 5
        gam = 0.5 * (math.sqrt(5.0) - 1.0)
        f1 = np.array([1.0, gam, 0.0, 0.0, gam], dtype=np.float64)
        th = math.sqrt(5.0)
    elif kind == "C7":
        n = 7
        gam = 1.0 / (2.0 * math.cos(math.pi / 7.0))
        f1 = np.array([1.0, gam, 0.0, 0.0, 0.0, 0.0, gam], dtype=np.float64)
        th = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    elif kind == "C7c":
        n = 7
        gam7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
        c2 = 1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
        c3 = gam7 / (1.0 + gam7)
        f1 = np.array([1.0, 0.0, c2, c3, c3, c2, 0.0], dtype=np.float64)
        th = 7.0 / (1.0 + 2.0 * c2 + 2.0 * c3)
    else:
        raise ValueError(kind)

    w = f1 / f1.sum()
    assert abs(float(f1.sum()) - n / th) < 1e-13
    nz = f1 > 0.0
    c_ent = float(-np.sum(w[nz] * np.log(f1[nz])))
    return n, f1, w, th, c_ent


def circular_conv_nd(arr: np.ndarray, ker_1d: np.ndarray) -> np.ndarray:
    """Exact separable circular convolution by ker_1d along every axis of arr."""
    d = arr.ndim
    n = len(ker_1d)
    out = arr
    for ax in range(d):
        nxt = np.zeros_like(out)
        for k in range(n):
            val = ker_1d[k]
            if val != 0.0:
                nxt += val * np.roll(out, shift=k, axis=ax)
        out = nxt
    return out


def verify_is_graph(coords: np.ndarray, f1: np.ndarray, n: int) -> None:
    """Verify pairwise independence in G^{box d} (no pair x != y has prod_j f1[(x_j-y_j)%n] > 0)."""
    d = coords.shape[1]
    grid = np.zeros((n,) * d, dtype=np.float64)
    grid[tuple(coords[:, j] for j in range(d))] = 1.0
    assert abs(float(grid.sum()) - coords.shape[0]) < 1e-12, "Duplicate vertex"
    nz_ker = (f1 > 0).astype(np.float64)
    cov = circular_conv_nd(grid, nz_ker)
    self_cov = cov[tuple(coords[:, j] for j in range(d))]
    assert np.all(np.abs(self_cov - 1.0) < 1e-12), f"Edges inside IS! max cov={self_cov.max()}"


def exact_hxy_direct(coords: np.ndarray, w: np.ndarray, n: int) -> Tuple[float, float, float]:
    """
    Independent direct evaluation of H(X | Y), D_KL(P_Y || U), D_2(P_Y || U)
    by iterating over non-zero support of P_Y and computing exact posterior P(X | Y = y).
    """
    m = coords.shape[0]
    d = coords.shape[1]
    px = np.zeros((n,) * d, dtype=np.float64)
    px[tuple(coords[:, j] for j in range(d))] = 1.0 / m
    py = circular_conv_nd(px, w)

    # D_KL and D_2
    py_flat = py.reshape(-1)
    nz_y = py_flat > 1e-300
    h_py = float(-np.sum(py_flat[nz_y] * np.log(py_flat[nz_y])))
    d_kl = d * math.log(n) - h_py
    d_2 = math.log((n ** d) * float(np.sum(py_flat * py_flat)))

    # Cross-check D_2 via w*w convolution
    w_conv = np.array([sum(w[a] * w[(k - a) % n] for a in range(n)) for k in range(n)], dtype=np.float64)
    # note w is symmetric (w[-a] == w[a]), so w*w equals sum w[a]w[a+k]
    py2_alt = float(np.sum(px * circular_conv_nd(px, w_conv)))
    d_2_alt = math.log((n ** d) * py2_alt)
    assert abs(d_2 - d_2_alt) < 1e-12, f"D_2 cross-check mismatch: {d_2} vs {d_2_alt}"

    # Direct posterior H(X | Y)
    y_idx = np.where(nz_y)[0]
    y_coords = decode_coords(y_idx.tolist(), n, d)
    # Chunked exact P(y | x) matrix (|Y_nz| x |I|)
    h_xy_direct = 0.0
    chunk = 512
    for s in range(0, len(y_coords), chunk):
        yc = y_coords[s : s + chunk]
        diff = (yc[:, None, :] - coords[None, :, :]) % n  # (B, m, d)
        weights = np.prod(w[diff], axis=2)  # (B, m)
        py_chk = weights.sum(axis=1) / m
        assert np.allclose(py_chk, py_flat[y_idx[s : s + chunk]], atol=1e-13)
        post = weights / np.maximum(weights.sum(axis=1, keepdims=True), 1e-300)
        nz_p = post > 1e-300
        ent = np.zeros_like(post)
        ent[nz_p] = -post[nz_p] * np.log(post[nz_p])
        h_xy_direct += float(np.sum(py_chk * ent.sum(axis=1)))

    # Information identity cross-check: H(X | Y) = H(X) + d*H(w) - H(P_Y)
    w_nz = w > 0.0
    hw = float(-np.sum(w[w_nz] * np.log(w[w_nz])))
    h_xy_info = math.log(m) + d * hw - h_py
    assert abs(h_xy_direct - h_xy_info) < 1e-12, f"H(X|Y) mismatch: {h_xy_direct} vs {h_xy_info}"

    return d_kl, d_2, h_xy_direct


def analyze_instance(label: str, kind: str, ids: List[int], d: int) -> Dict[str, object]:
    n, f1, w, th, c_ent = graph_kernel(kind)
    coords = decode_coords(ids, n, d)
    verify_is_graph(coords, f1, n)
    m = len(ids)
    hx = math.log(m)
    eta = math.log(th) - hx / d

    w_nz = w > 0.0
    hw = float(-np.sum(w[w_nz] * np.log(w[w_nz])))

    # 1. Full WH-3 checks at theta = 0
    d_kl, d_2, h_xy = exact_hxy_direct(coords, w, n)
    d_kl_rate = d_kl / d
    d_2_rate = d_2 / d
    h_xy_rate = h_xy / d

    # Check UB-SR1 and WH-3 sandwich to 1e-12!
    sr1_rhs = d_kl_rate + (c_ent - h_xy_rate)
    sr1_err = abs(eta - sr1_rhs)
    assert sr1_err < 1e-12, f"{label} UB-SR1 error {sr1_err}"
    assert d_kl_rate <= d_2_rate + 1e-12, f"{label} D_KL > D_2"
    assert d_2_rate <= eta + 1e-12, f"{label} D_2 > eta"
    assert h_xy_rate <= c_ent + 1e-12, f"{label} H(X|Y)/d > C_ent"

    # 2. Exact Reveal Field h(theta) and Conditioned-Slice Identity (#165) across all k = 0..d
    reveal_profile = []
    max_id165_err = 0.0
    for k in range(d + 1):
        theta_k = k / d
        subsets = list(itertools.combinations(range(d), k))
        h_sum = 0.0
        dkl_cond_sum = 0.0
        hxs_sum = 0.0
        rem_d = d - k

        for S in subsets:
            S_bar = [j for j in range(d) if j not in S]
            if k == 0:
                groups = {(): coords}
            else:
                groups: Dict[Tuple[int, ...], List[np.ndarray]] = {}
                for row in coords:
                    key = tuple(int(row[j]) for j in S)
                    groups.setdefault(key, []).append(row[S_bar])
            h_xs = 0.0
            e_hxy_s = 0.0
            e_dkl_s = 0.0
            for key, sub_rows in groups.items():
                cnt = len(sub_rows)
                p_xs = cnt / m
                h_xs -= p_xs * math.log(p_xs)
                if rem_d == 0:
                    continue
                sub_arr = np.asarray(sub_rows, dtype=np.int16)
                px_s = np.zeros((n,) * rem_d, dtype=np.float64)
                px_s[tuple(sub_arr[:, j] for j in range(rem_d))] = 1.0 / cnt
                py_s = circular_conv_nd(px_s, w)
                py_s_flat = py_s.reshape(-1)
                nz = py_s_flat > 1e-300
                h_pys = float(-np.sum(py_s_flat[nz] * np.log(py_s_flat[nz])))
                dkl_s = rem_d * math.log(n) - h_pys
                hxy_s = math.log(cnt) + rem_d * hw - h_pys
                e_dkl_s += p_xs * dkl_s
                e_hxy_s += p_xs * hxy_s
            h_sum += e_hxy_s / d
            dkl_cond_sum += e_dkl_s / d
            hxs_sum += (h_xs - theta_k * hx) / d

        ns = len(subsets)
        h_k = h_sum / ns
        e_dkl_rate = dkl_cond_sum / ns
        e_hxs_diff_rate = hxs_sum / ns

        # Check Conditioned-Slice Identity (#165):
        # e_dkl_rate - e_hxs_diff_rate == (1 - theta_k)*eta - (1 - theta_k)*c_ent + h_k
        rhs_165 = (1.0 - theta_k) * eta - (1.0 - theta_k) * c_ent + h_k
        err_165 = abs((e_dkl_rate - e_hxs_diff_rate) - rhs_165)
        max_id165_err = max(max_id165_err, err_165)
        assert err_165 < 1e-12, f"{label} k={k} #165 identity err {err_165}"

        reveal_profile.append({
            "k": k,
            "theta": theta_k,
            "h_theta": h_k,
            "E_Dkl_cond_rate": e_dkl_rate,
            "E_Hxs_minus_thetaH_rate": e_hxs_diff_rate,
            "id165_err": err_165,
        })

    # Discrete slopes -h'(theta) = d * (h(k/d) - h((k+1)/d)) and integral check
    slopes = []
    integral = 0.0
    for k in range(d):
        sl = d * (reveal_profile[k]["h_theta"] - reveal_profile[k + 1]["h_theta"])
        slopes.append(sl)
        integral += sl / d
    int_err = abs(integral - h_xy_rate)
    assert int_err < 1e-12, f"{label} integral error {int_err}"

    # 3. Exact WH-2 S_ax, S_kn, S_diag diagnostics (for C_5 and C_7 with d >= 2)
    wh2_stats = None
    if kind in ("C5", "C7") and d >= 2:
        gam = float(f1[1])
        c2_k = 1.0 / gam - 1.0
        # Full d-dim wavefield V_full = (f_1^{otimes d} * 1_I)
        grid_full = np.zeros((n,) * d, dtype=np.float64)
        grid_full[tuple(coords[:, j] for j in range(d))] = 1.0
        V_full = circular_conv_nd(grid_full, f1)

        s_ax_list, s_kn_list, s_diag_list = [], [], []
        max_wh2_ax_err = 0.0
        max_wh2_cor_err = 0.0

        for i in range(d):
            for j in range(i + 1, d):
                # Group by (x_i, x_j) and convolve remaining d-2 axes!
                rem = [ax for ax in range(d) if ax not in (i, j)]
                # Precompute W^{(d-2)} for every (a, b) slice: shape (n, n, *(n,)*(d-2))
                slice_grid = np.zeros((n, n) + (n,) * (d - 2), dtype=np.float64)
                for row in coords:
                    idx_r = (int(row[i]), int(row[j])) + tuple(int(row[ax]) for ax in rem)
                    slice_grid[idx_r] = 1.0
                if d > 2:
                    # convolve along axes 2..d-1
                    W_all = slice_grid
                    for ax in range(2, d):
                        nxt = np.zeros_like(W_all)
                        for k_sh in range(n):
                            if f1[k_sh] != 0.0:
                                nxt += f1[k_sh] * np.roll(W_all, shift=k_sh, axis=ax)
                        W_all = nxt
                else:
                    W_all = slice_grid

                for row in coords:
                    xi, xj = int(row[i]), int(row[j])
                    rem_tup = tuple(int(row[ax]) for ax in rem)
                    A = np.zeros((n, n), dtype=np.float64)
                    V = np.zeros((n, n), dtype=np.float64)
                    for s in range(n):
                        for t in range(n):
                            si = (xi + (s if s <= n // 2 else s - n)) % n
                            tj = (xj + (t if t <= n // 2 else t - n)) % n
                            A[s, t] = W_all[(si, tj) + rem_tup]
                            v_idx = list(row)
                            v_idx[i] = si
                            v_idx[j] = tj
                            V[s, t] = V_full[tuple(v_idx)]
                    # Map offsets: +1 -> 1, -1 -> n-1, +2 -> 2, -2 -> n-2
                    s_ax = float(A[2, 0] + A[n - 2, 0] + A[0, 2] + A[0, n - 2])
                    kn_offs = [(2, 1), (2, n - 1), (n - 2, 1), (n - 2, n - 1), (1, 2), (n - 1, 2), (1, n - 2), (n - 1, n - 2)]
                    s_kn = float(sum(A[p, q] for p, q in kn_offs))
                    diag_offs = [(2, 2), (2, n - 2), (n - 2, 2), (n - 2, n - 2)]
                    s_diag = float(sum(A[p, q] for p, q in diag_offs))

                    sum_V_ax = float(V[1, 0] + V[n - 1, 0] + V[0, 1] + V[0, n - 1])
                    sum_V_cor = float(V[1, 1] + V[1, n - 1] + V[n - 1, 1] + V[n - 1, n - 1])

                    # Note on C5: +2 and -2 are distinct mod 5 (2 and 3), EXCEPT wait:
                    # on C5, does (2, 0) also neighbor (n-1, 1) = (4, 1)? Check |2 - 4| = 2 (no!),
                    # and |2 - 1| = 1 (yes, (2,0) neighbors (1,1) and (1,-1)!).
                    # Does (2, 1) neighbor (-1, 1)? |2 - 4| = 2 (no).
                    # Wait: on C5, DOES (2, 0) neighbor (-2, 0)? |2 - 3| = 1!
                    # That affects V_{+-2, 0}, NOT V_{+-1, 0} or V_{+-1, +-1}!
                    # Check V_{1, 1} on C5: neighbors of 1 in C5 are {0, 1, 2}, NOT 3=-2!
                    # So BOTH exact WH-2 identities hold identically on BOTH C5 and C7!!
                    err_ax = abs((s_ax + gam * s_kn) - (sum_V_ax / gam - 4.0))
                    err_cor = abs(((1.0 / gam - 2.0 * gam) * s_kn + s_diag) - (sum_V_cor / (gam ** 2) - 2.0 * sum_V_ax / gam + 4.0))
                    max_wh2_ax_err = max(max_wh2_ax_err, err_ax)
                    max_wh2_cor_err = max(max_wh2_cor_err, err_cor)
                    assert err_ax < 1e-12 and err_cor < 1e-12, f"{label} WH-2 err: {err_ax}, {err_cor}"
                    s_ax_list.append(s_ax)
                    s_kn_list.append(s_kn)
                    s_diag_list.append(s_diag)

        wh2_stats = {
            "n_pairs": len(s_ax_list),
            "S_ax_min": float(np.min(s_ax_list)),
            "S_ax_mean": float(np.mean(s_ax_list)),
            "S_ax_max": float(np.max(s_ax_list)),
            "S_kn_min": float(np.min(s_kn_list)),
            "S_kn_mean": float(np.mean(s_kn_list)),
            "S_kn_max": float(np.max(s_kn_list)),
            "S_diag_min": float(np.min(s_diag_list)),
            "S_diag_mean": float(np.mean(s_diag_list)),
            "S_diag_max": float(np.max(s_diag_list)),
            "max_wh2_ax_err": max_wh2_ax_err,
            "max_wh2_cor_err": max_wh2_cor_err,
            "theoretical_flat_Sax_floor": 4.0 * c2_k * (gam / (1.0 + gam)) if kind == "C7" else 0.0,
        }

    log(
        f"[{label:14s}] d={d} |I|={m:3d} eta={eta:.8f} | Dkl/d={d_kl_rate:.8f} <= D2/d={d_2_rate:.8f} <= eta | "
        f"H(X|Y)/d={h_xy_rate:.8f} <= C_ent={c_ent:.8f} | slopes={[round(s,4) for s in slopes]} | "
        f"errs=(sr1:{sr1_err:.1e}, 165:{max_id165_err:.1e}, int:{int_err:.1e})"
        + (f" | Sax_mean={wh2_stats['S_ax_mean']:.4f}, Skn_mean={wh2_stats['S_kn_mean']:.4f}, wh2_err={max(wh2_stats['max_wh2_ax_err'], wh2_stats['max_wh2_cor_err']):.1e}" if wh2_stats else "")
    )
    return {
        "label": label,
        "kind": kind,
        "d": d,
        "alpha": m,
        "vartheta": th,
        "C_ent": c_ent,
        "eta": eta,
        "D_KL_rate": d_kl_rate,
        "D_2_rate": d_2_rate,
        "H_X_given_Y_rate": h_xy_rate,
        "sr1_err": sr1_err,
        "int_err": int_err,
        "max_id165_err": max_id165_err,
        "slopes_neg_hprime": slopes,
        "reveal_profile": reveal_profile,
        "wh2_stats": wh2_stats,
    }


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== STAGE 6 EXP 6A-2 PART C: EXACT WH-3 / #165 / WH-2 DIAGNOSTIC SUITE ===")

    # Load all witnesses
    from run_part_a_gpu_flow import find_opt_d3, load_idx_txt

    I_c5_2 = [0, 7, 14, 16, 23]
    I_c5_4 = [a * 25 + b for a in I_c5_2 for b in I_c5_2]

    I_c7_1 = [0, 2, 4]
    I_c7_2 = [a * 7 + b for a, b in [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]]
    I_c7_3 = find_opt_d3()
    I_c7_4 = load_idx_txt(STAGE5 / "track1d_gpu_e8/WIT_CAL4_d4_sz108.txt")
    I_c7_5_ref = load_idx_txt(STAGE5 / "track1a_q2/base_X.txt")
    I_c7_5_B = load_idx_txt(STAGE5 / "track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt")
    I_c7_5_cal = load_idx_txt(STAGE5 / "track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")

    I_c7c_2 = [0, 1, 7, 8]
    I_c7c_3 = [3, 4, 11, 12, 49, 50, 56, 342]

    cases = [
        ("C5^2", "C5", I_c5_2, 2),
        ("C5^4", "C5", I_c5_4, 4),
        ("C7^1", "C7", I_c7_1, 1),
        ("C7^2", "C7", I_c7_2, 2),
        ("C7^3", "C7", I_c7_3, 3),
        ("C7^4", "C7", I_c7_4, 4),
        ("C7^5_ref367", "C7", I_c7_5_ref, 5),
        ("C7^5_C367_B", "C7", I_c7_5_B, 5),
        ("C7^5_WIT_CAL5", "C7", I_c7_5_cal, 5),
        ("(C7^c)^2", "C7c", I_c7c_2, 2),
        ("(C7^c)^3", "C7c", I_c7c_3, 3),
    ]

    results = {}
    for label, kind, ids, d in cases:
        results[label] = analyze_instance(label, kind, ids, d)

    RES_PATH.write_text(json.dumps(results, indent=2))
    log(f"=== EXP 6A-2 PART C COMPLETE -> {RES_PATH} (ALL IDENTITIES VERIFIED < 1e-12) ===")


if __name__ == "__main__":
    main()
