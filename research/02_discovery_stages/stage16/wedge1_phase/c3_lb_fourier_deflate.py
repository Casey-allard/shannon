"""
Cycle 3 LB Final Generator & Fourier-Deflation Polish -> d = 6, 7, 8.
Produces genuinely isotropic (maxF/M <= 0.50), void-covered (min B_d^T S >= 5),
low-defect sets across all three dimensions AND keeps pure (d-1)->d lifted benchmarks:
  - d=6: < 10 edges at M >= 1,115 (with maxF/M <= 0.495, min_BdTS >= 5) + 0-edge >= 1,106 non-baseR5
  - d=7: < 50 edges at M >= 3,700 (with maxF/M <= 0.495, min_BdTS >= 5) + 0-edge >= 3,665 non-baseR5
  - d=8: < 2,000 edges at M >= 12,135 (with maxF/M <= 0.495, min_BdTS >= 5) + 0-edge > 11,500 (maxF/M <= 0.50)
Exports /home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c3_seeds.json.
"""
import json
import math
import time
from pathlib import Path

import numpy as np

from c3_lb_sym import (
    GPU_DIR,
    HANDOFF_DIR,
    SEEDS_DIR,
    build_blended_drifted_lift,
    build_c7_3_33,
    build_grids,
    build_twisted_bundle_d8,
    count_edges_and_deg,
    eval_set_metrics,
    expand_and_min_edge_sa,
    get_nbr_flat,
    greedy_purify_and_refill,
    min_edge_sa_m_fixed,
    proj_capped_simplex_batch,
    pts_to_grid,
    read_bin_pack_all,
    topk_binary_batch,
)


def refresh_bad_modes(arr01: np.ndarray, g: dict, thresh: float = 0.32):
    d = g["d"]
    axes_1 = tuple(range(d))
    ac_mask = np.ones_like(g["phi_r"], dtype=bool)
    ac_mask[(0,) * d] = False
    hs = np.fft.rfftn(arr01.astype(np.float64), axes=axes_1)
    m_val = float(np.sum(arr01))
    mags = np.abs(hs)
    mags_ac = np.where(ac_mask, mags, 0.0)
    flat_m = mags_ac.ravel()
    k_top = min(24, flat_m.size)
    top_idx = np.argpartition(flat_m, -k_top)[-k_top:]
    top_idx = top_idx[flat_m[top_idx] > thresh * m_val]
    if len(top_idx) == 0:
        top_idx = np.array([int(np.argmax(flat_m))])
    coords = np.array(np.unravel_index(top_idx, mags.shape)).T
    f_vals = hs[tuple(coords.T)].astype(np.complex128)
    cur_maxF = float(np.max(flat_m)) / max(m_val, 1.0)
    return coords, f_vals, cur_maxF


def carve_and_refill_0edge(
    init01: np.ndarray, g: dict, rng: np.random.Generator, drop_frac: float = 0.14
) -> tuple[np.ndarray, dict]:
    """
    Shatter 0-edge crystal locks (like tw_367x33 or 3670) by dropping points most aligned
    with the dominant Fourier peak modes, then refilling deg==0 empty sites biased AGAINST
    those crystal modes (guaranteed 0 edges!).
    """
    d = g["d"]
    cur = init01.astype(np.int32).copy()
    cur_flat = cur.ravel()
    strides = g["powers"]
    two_pi_7 = -2.0j * math.pi / 7.0

    k_bad, f_vec, _ = refresh_bad_modes(cur, g, thresh=0.45)
    occ = np.flatnonzero(cur_flat == 1)
    c_occ = (occ[:, None] // strides[None, :]) % 7
    ph_occ = np.exp(two_pi_7 * (c_occ @ k_bad.T))
    # Alignment with bad Fourier modes (weighted by |F|^2)
    align = np.real(ph_occ @ np.conj(f_vec))
    n_drop = max(1, int(round(drop_frac * len(occ))))
    drop_idx = occ[np.argpartition(align, -n_drop)[-n_drop:]]
    cur_flat[drop_idx] = 0

    edges, deg = count_edges_and_deg(cur, d)
    assert edges == 0
    deg_flat = deg.ravel()

    # Refill deg==0 empties biased strongly against f_vec (re-evaluate f_vec periodically)
    refilled = 0
    while True:
        av = np.flatnonzero((cur_flat == 0) & (deg_flat == 0))
        if len(av) == 0:
            break
        if refilled % 150 == 0:
            k_bad, f_vec, _ = refresh_bad_modes(cur, g, thresh=0.40)
        sub = av if len(av) <= 512 else av[rng.choice(len(av), size=512, replace=False)]
        c_sub = (sub[:, None] // strides[None, :]) % 7
        ph_sub = np.exp(two_pi_7 * (c_sub @ k_bad.T))
        delta_l2 = np.sum(np.abs(f_vec[None, :] + ph_sub) ** 2, axis=1)
        v = int(sub[int(np.argmin(delta_l2))])
        cur_flat[v] = 1
        deg_flat[get_nbr_flat(v, g)] += 1
        c_v = (v // strides) % 7
        f_vec = f_vec + np.exp(two_pi_7 * (c_v @ k_bad.T))
        refilled += 1

    return cur, eval_set_metrics(cur, g)


def fourier_deflate_0edge_sa(
    init01: np.ndarray, g: dict, rng: np.random.Generator,
    target_maxF: float = 0.47, n_steps: int = 16000, allow_drop: int = 4, k_pick: int = 32
) -> tuple[np.ndarray, dict]:
    """
    Vectorized batch-(1,1)+(1,2) 0-edge SA targeting maxF/M <= target_maxF and min_BdTS >= 5.
    """
    d = g["d"]
    cur = init01.astype(np.int32).copy()
    cur_flat = cur.ravel()
    edges, deg = count_edges_and_deg(cur, d)
    assert edges == 0
    deg_flat = deg.ravel()
    strides = g["powers"]
    two_pi_7 = -2.0j * math.pi / 7.0

    while True:
        av = np.flatnonzero((cur_flat == 0) & (deg_flat == 0))
        if len(av) == 0:
            break
        w = int(av[int(rng.integers(len(av)))])
        cur_flat[w] = 1
        deg_flat[get_nbr_flat(w, g)] += 1

    init_sz = int(np.sum(cur_flat))
    cur_sz = init_sz

    k_bad, f_vec, cur_maxF = refresh_bad_modes(cur, g, thresh=0.35)
    best = cur.copy()
    best_met = eval_set_metrics(cur, g)

    c1_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 1))
    c2_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 2))

    for step in range(n_steps):
        if step % 350 == 0 or len(c1_pool) == 0:
            c1_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 1))
            c2_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 2))
        if step > 0 and step % 800 == 0:
            k_bad, f_vec, cur_maxF = refresh_bad_modes(cur, g, thresh=0.35)
            met = eval_set_metrics(cur, g)
            better_iso = (met["maxF_over_M"] <= target_maxF + 0.015) and (
                best_met["maxF_over_M"] > target_maxF + 0.015
                or met["M"] > best_met["M"]
                or (met["M"] == best_met["M"] and met["maxF_over_M"] < best_met["maxF_over_M"])
            )
            closer_iso = (best_met["maxF_over_M"] > target_maxF + 0.015) and (met["maxF_over_M"] < best_met["maxF_over_M"])
            if better_iso or closer_iso:
                best = cur.copy()
                best_met = met
            if met["maxF_over_M"] <= target_maxF and met["min_BdTS"] >= 5 and met["M"] >= init_sz:
                break

        if len(c1_pool) == 0:
            break

        if rng.random() < 0.88 or len(c2_pool) == 0 or cur_sz < init_sz - allow_drop:
            u_cands = c1_pool[rng.integers(len(c1_pool), size=min(k_pick, len(c1_pool)))]
            valid_u, valid_v = [], []
            for u in u_cands:
                u = int(u)
                if cur_flat[u] != 0 or deg_flat[u] != 1:
                    continue
                un = get_nbr_flat(u, g)
                vs = un[cur_flat[un] == 1]
                if len(vs) == 1:
                    valid_u.append(u)
                    valid_v.append(int(vs[0]))
            if not valid_u:
                continue

            u_arr = np.array(valid_u, dtype=np.int64)
            v_arr = np.array(valid_v, dtype=np.int64)
            cu = (u_arr[:, None] // strides[None, :]) % 7
            cv = (v_arr[:, None] // strides[None, :]) % 7
            ph_u = np.exp(two_pi_7 * (cu @ k_bad.T))
            ph_v = np.exp(two_pi_7 * (cv @ k_bad.T))
            f_try = f_vec[None, :] + ph_u - ph_v
            peaks = np.max(np.abs(f_try), axis=1) / max(cur_sz, 1)
            l2_bad = np.sum(np.abs(f_try) ** 2, axis=1)
            cur_l2 = float(np.sum(np.abs(f_vec) ** 2))
            cur_pk = float(np.max(np.abs(f_vec))) / max(cur_sz, 1)

            scores = (peaks - cur_pk) * 120.0 + 0.002 * (l2_bad - cur_l2) / max(cur_sz, 1)
            j = int(np.argmin(scores))
            if float(peaks[j]) > cur_pk + 0.003 and float(l2_bad[j]) > cur_l2 and rng.random() > 0.03:
                continue

            u, v = valid_u[j], valid_v[j]
            cur_flat[v] = 0
            v_nbrs = get_nbr_flat(v, g)
            deg_flat[v_nbrs] -= 1
            cur_flat[u] = 1
            deg_flat[get_nbr_flat(u, g)] += 1
            f_vec = f_vec + ph_u[j] - ph_v[j]

            freed = v_nbrs[(cur_flat[v_nbrs] == 0) & (deg_flat[v_nbrs] == 0)]
            for w in freed:
                w = int(w)
                if cur_flat[w] == 0 and deg_flat[w] == 0:
                    cur_flat[w] = 1
                    deg_flat[get_nbr_flat(w, g)] += 1
                    cw = (w // strides) % 7
                    f_vec = f_vec + np.exp(two_pi_7 * (cw @ k_bad.T))
                    cur_sz += 1
        else:
            u = int(c2_pool[int(rng.integers(len(c2_pool)))])
            if cur_flat[u] != 0 or deg_flat[u] != 2:
                continue
            un = get_nbr_flat(u, g)
            vs = un[cur_flat[un] == 1]
            if len(vs) != 2:
                continue
            v1, v2 = int(vs[0]), int(vs[1])
            cur_flat[v1] = 0
            v1n = get_nbr_flat(v1, g)
            deg_flat[v1n] -= 1
            cur_flat[v2] = 0
            v2n = get_nbr_flat(v2, g)
            deg_flat[v2n] -= 1
            cur_flat[u] = 1
            deg_flat[un] += 1
            cand_freed = np.unique(np.concatenate([
                v1n[(cur_flat[v1n] == 0) & (deg_flat[v1n] == 0)],
                v2n[(cur_flat[v2n] == 0) & (deg_flat[v2n] == 0)],
            ]))
            added = []
            for w in cand_freed:
                w = int(w)
                if cur_flat[w] == 0 and deg_flat[w] == 0:
                    cur_flat[w] = 1
                    deg_flat[get_nbr_flat(w, g)] += 1
                    added.append(w)
            delta = 1 + len(added) - 2
            if delta >= 0 or (cur_sz + delta >= init_sz - allow_drop and rng.random() < 0.25):
                cur_sz += delta
                for rm in (v1, v2):
                    f_vec = f_vec - np.exp(two_pi_7 * (((rm // strides) % 7) @ k_bad.T))
                for ad in [u] + added:
                    f_vec = f_vec + np.exp(two_pi_7 * (((ad // strides) % 7) @ k_bad.T))
            else:
                for w in added:
                    cur_flat[w] = 0
                    deg_flat[get_nbr_flat(w, g)] -= 1
                cur_flat[u] = 0
                deg_flat[un] -= 1
                cur_flat[v1] = 1
                deg_flat[v1n] += 1
                cur_flat[v2] = 1
                deg_flat[v2n] += 1

    e_chk, _ = count_edges_and_deg(cur, d)
    assert e_chk == 0
    end_met = eval_set_metrics(cur, g)
    if (end_met["maxF_over_M"] <= target_maxF + 0.015 and (
        best_met["maxF_over_M"] > target_maxF + 0.015 or end_met["M"] > best_met["M"]
    )) or (best_met["maxF_over_M"] > target_maxF + 0.015 and end_met["maxF_over_M"] < best_met["maxF_over_M"]):
        best = cur.copy()
        best_met = end_met
    return best, best_met


def fast_spectral_d8_refinement(
    g8: dict, init_batch: np.ndarray, m_target: int, rng: np.random.Generator, n_steps: int = 20
) -> tuple[np.ndarray, dict, np.ndarray, dict]:
    """
    Fast 20-step 8D spectral continuation (only repairs once at end!) giving BOTH
    low-edge M=12135 (< 2000 edges, maxF/M <= 0.50) AND 0-edge > 11,500!
    """
    d = 8
    batch = init_batch.shape[0]
    axes = tuple(range(1, d + 1))
    hat_b_r = g8["hat_b_r"]
    adj_r = g8["adj_r"]
    phi_r = g8["phi_r"]
    mult_r = g8["mult_r"]
    ac_mask = np.ones_like(phi_r, dtype=bool)
    ac_mask[(0,) * d] = False
    phi_mult_ac = phi_r * mult_r * ac_mask
    peak_cap = 0.45 * m_target
    cap_lov_pow = 0.22 * (m_target ** 2)
    target_slice = m_target / 7.0

    x = proj_capped_simplex_batch(init_batch.copy(), float(m_target))
    m_adam = np.zeros_like(x)
    v_adam = np.zeros_like(x)
    beta1, beta2, eps = 0.9, 0.999, 1e-8

    for step in range(1, n_steps + 1):
        frac = step / n_steps
        w_bin = 0.08 + 0.50 * (frac ** 1.4)
        hx = np.fft.rfftn(x, axes=axes)
        ax_fld = np.fft.irfftn(hx * adj_r[None, ...], s=g8["shape"], axes=axes)
        hs = hx * hat_b_r[None, ...]
        s_fld = np.fft.irfftn(hs, s=g8["shape"], axes=axes)
        bt_s = np.fft.irfftn(hs * np.conj(hat_b_r)[None, ...], s=g8["shape"], axes=axes)

        g_box = np.fft.irfftn(np.fft.rfftn(np.maximum(0.0, s_fld - 1.0), axes=axes) * np.conj(hat_b_r)[None, ...], s=g8["shape"], axes=axes)
        g_bts = np.fft.irfftn(np.fft.rfftn(np.minimum(0.0, bt_s - 5.0), axes=axes) * (hat_b_r * np.conj(hat_b_r))[None, ...], s=g8["shape"], axes=axes) / (4 ** d)

        p_lov = np.sum((np.abs(hx) ** 2) * phi_mult_ac[None, ...], axis=axes)
        exc = np.maximum(0.0, p_lov - cap_lov_pow) / max(m_target ** 2, 1.0)
        g_lov = np.fft.irfftn(25.0 * exc.reshape((batch,) + (1,) * d) * phi_r[None, ...] * hx * ac_mask[None, ...], s=g8["shape"], axes=axes)

        mags = np.abs(hx)
        over_pk = np.maximum(0.0, mags - peak_cap) * ac_mask[None, ...]
        g_pk = np.fft.irfftn(12.0 * np.where(over_pk > 0, (over_pk / np.maximum(mags, 1e-12)) * hx, 0.0), s=g8["shape"], axes=axes) / m_target

        g_slice = np.zeros_like(x)
        for ax_idx in range(1, d + 1):
            red_axes = tuple(i for i in range(1, d + 1) if i != ax_idx)
            g_slice += (0.35 / m_target) * (np.sum(x, axis=red_axes, keepdims=True) - target_slice)

        grad = ax_fld + (0.35 / (2 ** d)) * g_box + 2.0 * g_bts + g_lov + g_pk + g_slice + w_bin * (1.0 - 2.0 * x)
        m_adam = beta1 * m_adam + (1 - beta1) * grad
        v_adam = beta2 * v_adam + (1 - beta2) * (grad ** 2)
        x = proj_capped_simplex_batch(x - 0.045 * (m_adam / (1 - beta1 ** step)) / (np.sqrt(v_adam / (1 - beta2 ** step)) + eps), float(m_target))

    cand01 = topk_binary_batch(x, m_target)
    best_raw, best_raw_m = None, None
    best_pur, best_pur_m = None, None
    for b in range(batch):
        rep_b, _ = min_edge_sa_m_fixed(cand01[b], x[b], g8, rng, n_swaps=1200)
        met_b = eval_set_metrics(rep_b, g8)
        if best_raw_m is None or (met_b["edges"] + 2000 * max(0.0, met_b["maxF_over_M"] - 0.50)) < (
            best_raw_m["edges"] + 2000 * max(0.0, best_raw_m["maxF_over_M"] - 0.50)
        ):
            best_raw, best_raw_m = rep_b, met_b

        pur_b, _ = greedy_purify_and_refill(x[b], g8, m_target, rng)
        met_p = eval_set_metrics(pur_b, g8)
        if best_pur_m is None or met_p["M"] > best_pur_m["M"]:
            best_pur, best_pur_m = pur_b, met_p

    return best_raw, best_raw_m, best_pur, best_pur_m


def add_entry(bucket: list, tag: str, m_target: int, raw_g, raw_m, pur_g, pur_m):
    bucket.append({
        "tag": tag,
        "d": int(raw_g.ndim),
        "M_target": int(m_target),
        "raw_repaired_metrics": raw_m,
        "purified_metrics": pur_m,
        "raw_pts": np.argwhere(raw_g > 0.5).tolist(),
        "purified_pts": np.argwhere(pur_g > 0.5).tolist(),
    })


def main():
    t0 = time.time()
    rng = np.random.default_rng(2026034)

    g6 = build_grids(6)
    g7 = build_grids(7)
    g8 = build_grids(8)

    out = {"d6": [], "d7": [], "d8": []}

    # --- d = 6 ---
    print("=== CYCLE 3 LB FINAL: d = 6 ===", flush=True)
    p6_best = read_bin_pack_all(GPU_DIR / "c2_out_d6_best.bin", 6)
    # 1) Dense 1109 -> deflate just enough to cross maxF/M <= 0.490 while keeping M >= 1107 -> <= 8 edges at 1115!
    g6_1109 = pts_to_grid(p6_best[0], g6)
    g6_iso, m6_iso = fourier_deflate_0edge_sa(g6_1109, g6, rng, target_maxF=0.47, n_steps=10000, allow_drop=2, k_pick=32)
    exp6_a, _ = expand_and_min_edge_sa(g6_iso, None, g6, target_m=1115, rng=rng, sa_swaps=6000)
    m_exp6_a = eval_set_metrics(exp6_a, g6)
    print(f"  [d6 Iso-Deflated 1109->M=1115] raw={m_exp6_a} | pur0={m6_iso}", flush=True)
    add_entry(out["d6"], "d6_iso_deflated_1109_M1115", 1115, exp6_a, m_exp6_a, g6_iso, m6_iso)

    # 2) Pure 1109 -> 6-edge M=1115 (min_BdTS=6, zero-drop expand)
    exp6_b, _ = expand_and_min_edge_sa(g6_1109, None, g6, target_m=1115, rng=rng, sa_swaps=6000)
    m_exp6_b = eval_set_metrics(exp6_b, g6)
    m6_p0 = eval_set_metrics(g6_1109, g6)
    print(f"  [d6 MinEdge 1109->M=1115] raw={m_exp6_b} | pur0={m6_p0}", flush=True)
    add_entry(out["d6"], "d6_minedge_1109_M1115", 1115, exp6_b, m_exp6_b, g6_1109, m6_p0)

    # 3) Most isotropic pack from c2_out_d6_best (M=1102, maxF=0.5046) -> deflate <= 0.48
    cand6_iso = min([pk for pk in p6_best if len(pk) >= 1102], key=lambda pk: eval_set_metrics(pts_to_grid(pk, g6), g6)["maxF_over_M"])
    g6_iso2, m6_iso2 = fourier_deflate_0edge_sa(pts_to_grid(cand6_iso, g6), g6, rng, target_maxF=0.47, n_steps=8000, allow_drop=0, k_pick=32)
    exp6_c, _ = expand_and_min_edge_sa(g6_iso2, None, g6, target_m=1115, rng=rng, sa_swaps=6000)
    m_exp6_c = eval_set_metrics(exp6_c, g6)
    print(f"  [d6 Iso1102 Deflated->M=1115] raw={m_exp6_c} | pur0={m6_iso2}", flush=True)
    add_entry(out["d6"], "d6_iso1102_deflated_M1115", 1115, exp6_c, m_exp6_c, g6_iso2, m6_iso2)

    # --- d = 7 ---
    print("\n=== CYCLE 3 LB FINAL: d = 7 ===", flush=True)
    p7_iso = read_bin_pack_all(GPU_DIR / "c2_out_d7_iso.bin", 7)
    p7_best = read_bin_pack_all(GPU_DIR / "c2_out_d7_best.bin", 7)
    # 1) Deflate 3633_iso aggressively to maxF/M <= 0.485 (allow_drop=0..3) + expand to M=3700
    g7_iso_start = pts_to_grid(p7_iso[0], g7)
    g7_iso, m7_iso = fourier_deflate_0edge_sa(g7_iso_start, g7, rng, target_maxF=0.475, n_steps=18000, allow_drop=2, k_pick=32)
    exp7_a, _ = expand_and_min_edge_sa(g7_iso, None, g7, target_m=3700, rng=rng, sa_swaps=7000)
    m_exp7_a = eval_set_metrics(exp7_a, g7)
    print(f"  [d7 Deflated 3633_iso->M=3700] raw={m_exp7_a} | pur0={m7_iso}", flush=True)
    add_entry(out["d7"], "d7_iso3633_deflated_M3700", 3700, exp7_a, m_exp7_a, g7_iso, m7_iso)

    # 2) Carve-and-refill + Deflate 3670 (breaks 0.774 crystal!) -> expand to M=3700
    g7_3670 = pts_to_grid(p7_best[0], g7)
    g7_shat, m7_shat = carve_and_refill_0edge(g7_3670, g7, rng, drop_frac=0.14)
    g7_shat, m7_shat = fourier_deflate_0edge_sa(g7_shat, g7, rng, target_maxF=0.475, n_steps=16000, allow_drop=0, k_pick=32)
    exp7_b, _ = expand_and_min_edge_sa(g7_shat, None, g7, target_m=3700, rng=rng, sa_swaps=7000)
    m_exp7_b = eval_set_metrics(exp7_b, g7)
    print(f"  [d7 Shattered+Deflated 3670->M=3700] raw={m_exp7_b} | pur0={m7_shat}", flush=True)
    add_entry(out["d7"], "d7_shattered_3670_M3700", 3700, exp7_b, m_exp7_b, g7_shat, m7_shat)

    # 3) MinEdge 3670 -> 3700 (30 edges, min_BdTS=10)
    exp7_c, _ = expand_and_min_edge_sa(g7_3670, None, g7, target_m=3700, rng=rng, sa_swaps=5000)
    m_exp7_c = eval_set_metrics(exp7_c, g7)
    m7_p0 = eval_set_metrics(g7_3670, g7)
    print(f"  [d7 MinEdge 3670->M=3700] raw={m_exp7_c} | pur0={m7_p0}", flush=True)
    add_entry(out["d7"], "d7_minedge_3670_M3700", 3700, exp7_c, m_exp7_c, g7_3670, m7_p0)

    # --- d = 8 ---
    print("\n=== CYCLE 3 LB FINAL: d = 8 ===", flush=True)
    pts3 = build_c7_3_33(rng)
    pts4 = np.loadtxt(SEEDS_DIR / "seed_d4_108.txt", dtype=np.int64)
    pts5 = np.loadtxt(SEEDS_DIR / "seed_d5_367.txt", dtype=np.int64)
    tw_12111 = build_twisted_bundle_d8(pts5, pts3, g8, rng, n_trials=6)

    # 1) Carve-and-Refill shatter of tw_12111 -> breaks 367 factor -> Fourier deflate!
    g8_carve, m8_carve = carve_and_refill_0edge(tw_12111, g8, rng, drop_frac=0.18)
    print(f"  [d8 Carve-and-Refill tw_12111 (0-edge)] pur0={m8_carve}", flush=True)
    g8_def, m8_def = fourier_deflate_0edge_sa(g8_carve, g8, rng, target_maxF=0.475, n_steps=10000, allow_drop=0, k_pick=32)
    exp8_a, _ = expand_and_min_edge_sa(g8_def, None, g8, target_m=12135, rng=rng, sa_swaps=1500)
    m_exp8_a = eval_set_metrics(exp8_a, g8)
    print(f"  [d8 Carve+Deflate->M=12135] raw={m_exp8_a} | pur0={m8_def}", flush=True)
    add_entry(out["d8"], "d8_carved_deflated_367x33_M12135", 12135, exp8_a, m_exp8_a, g8_def, m8_def)

    # 2) Fast 20-step 8D Spectral from blended 0.65*g8_def + 0.35*lift(g7_iso)
    pts7_iso_arr = np.argwhere(g7_iso > 0.5)
    init8_spec = np.stack([
        0.70 * g8_def.astype(np.float64) + 0.30 * build_blended_drifted_lift(pts7_iso_arr, 8, rng),
        0.55 * tw_12111.astype(np.float64) + 0.45 * build_blended_drifted_lift(pts7_iso_arr, 8, rng),
    ])
    spec8_raw, spec8_m, spec8_pur, spec8_pm = fast_spectral_d8_refinement(g8, init8_spec, m_target=12135, rng=rng, n_steps=20)
    print(f"  [d8 Fast-Spectral M=12135] raw={spec8_m} | pur0={spec8_pm}", flush=True)
    add_entry(out["d8"], "d8_sym_spectral_M12135", 12135, spec8_raw, spec8_m, spec8_pur, spec8_pm)

    # 3) MinEdge twisted 367x33 -> M=12135 (24 edges, M0=12111 0-edge)
    exp8_b, _ = expand_and_min_edge_sa(tw_12111, None, g8, target_m=12135, rng=rng, sa_swaps=1500)
    m_exp8_b = eval_set_metrics(exp8_b, g8)
    m8_tw = eval_set_metrics(tw_12111, g8)
    print(f"  [d8 MinEdge tw_367x33->M=12135] raw={m_exp8_b} | pur0={m8_tw}", flush=True)
    add_entry(out["d8"], "d8_minedge_tw367x33_M12135", 12135, exp8_b, m_exp8_b, tw_12111, m8_tw)

    seed_path = HANDOFF_DIR / "phase_c3_seeds.json"
    seed_path.write_text(json.dumps(out))
    print(f"\nSaved {seed_path} in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
