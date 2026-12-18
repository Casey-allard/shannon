"""
Cycle 1 UB Edge: Ghost Spectrum Exact Phase Retrieval & Extremizer-Seeded M-Sweep.
Exports exact invBoxMap negative-lobe anatomy to shared_handoffs/phase_c1_lobes.json.
"""
import json
import math
import time
from pathlib import Path
import numpy as np

HANDOFF_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs")
SEEDS_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds")

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
PHI_1 = np.array([
    1.0,
    (1.0 + math.cos(2 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / (1.0 + 1.0 / math.cos(math.pi / 7.0)),
    (1.0 + math.cos(4 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / (1.0 + 1.0 / math.cos(math.pi / 7.0)),
    0.0,
    0.0,
    (1.0 + math.cos(4 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / (1.0 + 1.0 / math.cos(math.pi / 7.0)),
    (1.0 + math.cos(2 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / (1.0 + 1.0 / math.cos(math.pi / 7.0)),
], dtype=np.float64)
B1_HAT = np.array([1.0 + np.exp(-2j * np.pi * k / 7.0) for k in range(7)], dtype=np.complex128)


def build_grids(d: int) -> dict:
    hat_b = B1_HAT.copy()
    phi = PHI_1.copy()
    n3_1d = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int32)
    p_vec = np.array([0.70, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05], dtype=np.float64)
    n3 = n3_1d.copy()
    prob = p_vec.copy()
    for _ in range(d - 1):
        hat_b = np.multiply.outer(hat_b, B1_HAT)
        phi = np.multiply.outer(phi, PHI_1)
        n3 = np.add.outer(n3, n3_1d)
        prob = np.multiply.outer(prob, p_vec)

    hat_b_r = hat_b[..., :4].copy()
    phi_r = phi[..., :4].copy()
    n3_r = n3[..., :4].copy()
    prob_r = prob[..., :4].copy()
    mult_r = np.ones_like(phi_r, dtype=np.float64)
    mult_r[..., 1:] = 2.0

    return {
        "d": d,
        "N": 7 ** d,
        "shape": (7,) * d,
        "hat_b_r": hat_b_r,
        "b2_r": np.abs(hat_b_r) ** 2,
        "phi_r": phi_r,
        "n3_r": n3_r,
        "prob_r": prob_r,
        "mult_r": mult_r,
    }


def make_ghost_mag_r(g: dict, m_target: float) -> np.ndarray:
    d = g["d"]
    n3_r, b2_r, mult_r, prob_r = g["n3_r"], g["b2_r"], g["mult_r"], g["prob_r"]
    ac_mask = np.ones_like(n3_r, dtype=bool)
    ac_mask[(0,) * d] = False
    z_mask = (n3_r >= 1) & ac_mask
    n3d_mask = n3_r == d

    tot_sig_ac = (7 ** d) * m_target - m_target ** 2
    tot_s_ac = (7 ** d) * (2 ** d) * m_target - ((2 ** d) * m_target) ** 2
    target_ratio = tot_s_ac / tot_sig_ac

    w1_s = np.where(z_mask, prob_r, 0.0)
    w1_s /= np.sum(w1_s * mult_r)
    g1 = 1.0 / float(np.sum((w1_s[z_mask] * mult_r[z_mask]) / b2_r[z_mask]))
    if g1 < target_ratio:
        high_mask = z_mask & (b2_r > target_ratio * 1.1)
        w1_s = np.where(high_mask, prob_r, 0.0)
        w1_s /= np.sum(w1_s * mult_r)
        g1 = 1.0 / float(np.sum((w1_s[high_mask] * mult_r[high_mask]) / b2_r[high_mask]))
        z_use = high_mask
    else:
        z_use = z_mask

    g2 = float(np.sum(b2_r[n3d_mask] * mult_r[n3d_mask]) / np.sum(mult_r[n3d_mask]))
    theta = max(0.0, min(1.0, (target_ratio - g2) / (g1 - g2)))

    pow_sig = np.zeros_like(b2_r)
    pow_sig[(0,) * d] = m_target ** 2
    w1_sig = np.where(z_use, w1_s / b2_r, 0.0)
    w1_sig /= np.sum(w1_sig * mult_r)
    pow_sig += (theta * tot_sig_ac) * w1_sig

    w2_sig = np.where(n3d_mask, 1.0, 0.0)
    w2_sig /= np.sum(w2_sig * mult_r)
    pow_sig += ((1.0 - theta) * tot_sig_ac) * w2_sig
    return np.sqrt(pow_sig)


def topk_binary_batch(arr: np.ndarray, k: int) -> np.ndarray:
    b = arr.shape[0]
    flat = arr.reshape(b, -1)
    out = np.zeros_like(flat)
    idx = np.argpartition(flat, -k, axis=1)[:, -k:]
    rows = np.arange(b)[:, None]
    out[rows, idx] = 1.0
    return out.reshape(arr.shape)


def lobe_anatomy_summary(sig: np.ndarray, s01: np.ndarray, g: dict, mode: str, spec_err: float) -> dict:
    d = g["d"]
    axes = tuple(range(d))
    hs = np.fft.rfftn(s01, axes=axes)
    hsig = hs / g["hat_b_r"]
    pow_sig = np.abs(hsig) ** 2
    pow_s = np.abs(hs) ** 2
    m_eff = float(np.sum(sig))
    ac_mask = np.ones_like(g["n3_r"], dtype=bool)
    ac_mask[(0,) * d] = False
    z_mask = (g["n3_r"] >= 1) & ac_mask

    e_lov = float(np.sum((pow_sig * g["phi_r"] * g["mult_r"])[ac_mask]) / (m_eff ** 2))
    z_sig_pct = float(np.sum((pow_sig * g["mult_r"])[z_mask]) / np.sum((pow_sig * g["mult_r"])[ac_mask]))
    z_s_pct = float(np.sum((pow_s * g["mult_r"])[z_mask]) / np.sum((pow_s * g["mult_r"])[ac_mask]))

    neg_l1 = float(np.sum(np.maximum(0.0, -sig)))
    neg = sig < -1e-6
    neg_cnt = int(np.sum(neg))

    l1_nbr = np.zeros(g["shape"], dtype=np.int32)
    for ax in range(d):
        l1_nbr += np.roll(neg, 1, axis=ax) + np.roll(neg, -1, axis=ax)
    box_sum = neg.astype(np.int32)
    for ax in range(d):
        box_sum = np.roll(box_sum, -1, axis=ax) + box_sum + np.roll(box_sum, 1, axis=ax)
    linf_nbr = box_sum - 1

    neg_on_s0 = int(np.sum(neg & (s01 < 0.5)))
    neg_l1_on_s0 = float(np.sum(np.maximum(0.0, -sig[s01 < 0.5])))
    coords = np.indices(g["shape"])
    parity = np.sum(coords, axis=0) % 2
    neg_even_parity_frac = float(np.mean(parity[neg] == 0)) if neg_cnt > 0 else 0.0
    sl = np.sum(np.maximum(0.0, -sig), axis=tuple(range(2, d))) if d >= 4 else np.zeros((7, 7))
    slice_cv = float(np.std(sl) / (np.mean(sl) + 1e-12))
    checker = np.where(parity == 0, 1.0, -1.0)
    checker_corr = float(np.sum(sig * checker) / (np.linalg.norm(sig) * math.sqrt(g["N"]) + 1e-12))

    # Also compute B_d^T S minimum (empty 2^d-box check)
    # Note: (B_d^T S)(x) = sum_{q in {0,1}^d} S(x + q)
    bt_s = np.fft.irfftn(hs * np.conj(g["hat_b_r"]), s=g["shape"], axes=axes)
    min_bt_s = float(np.min(bt_s))

    return {
        "mode": mode,
        "d": d,
        "M_eff": round(m_eff, 4),
        "spec_rel_err": round(spec_err, 5),
        "neg_L1": round(neg_l1, 4),
        "Lambda_1": round(2.0 * neg_l1 / max(m_eff, 1e-9), 5),
        "min_sigma": round(float(np.min(sig)), 5),
        "max_sigma": round(float(np.max(sig)), 5),
        "E_Lov": round(e_lov, 5),
        "Z_sig_pct": round(z_sig_pct, 5),
        "Z_S_pct": round(z_s_pct, 5),
        "min_BdT_S": round(min_bt_s, 3),
        "neg_count": neg_cnt,
        "neg_frac": round(neg_cnt / g["N"], 5),
        "l1_has_neg_nbr_frac": round(float(np.mean(l1_nbr[neg] > 0)), 5) if neg_cnt > 0 else 0.0,
        "mean_neg_l1_nbrs": round(float(np.mean(l1_nbr[neg])), 5) if neg_cnt > 0 else 0.0,
        "mean_neg_linf_nbrs": round(float(np.mean(linf_nbr[neg])), 3) if neg_cnt > 0 else 0.0,
        "expected_linf_iid": round((3 ** d - 1) * (neg_cnt / g["N"]), 3),
        "neg_on_S0_frac": round(neg_on_s0 / max(neg_cnt, 1), 5),
        "neg_L1_on_S0_frac": round(neg_l1_on_s0 / max(neg_l1, 1e-12), 5),
        "neg_even_parity_frac": round(neg_even_parity_frac, 5),
        "checkerboard_corr": round(checker_corr, 5),
        "slice_2d_negL1_cv": round(slice_cv, 5),
    }


def run_ub_ghost_phase_adam(g: dict, m_target: float, batch: int = 8, n_steps: int = 240,
                            lr: float = 0.15, seed: int = 77) -> tuple[dict, dict, np.ndarray, np.ndarray]:
    d = g["d"]
    axes = tuple(range(1, d + 1))
    hat_b_r = g["hat_b_r"]
    mag_sig = make_ghost_mag_r(g, m_target)
    rng = np.random.default_rng(seed)

    noise = rng.standard_normal((batch,) + g["shape"])
    theta = np.angle(np.fft.rfftn(noise, axes=axes))
    theta[(slice(None),) + (0,) * d] = 0.0
    m_adam = np.zeros_like(theta)
    v_adam = np.zeros_like(theta)
    beta1, beta2, eps = 0.9, 0.999, 1e-8

    best_loss = 1e30
    best_sig = None
    best_s = None

    for step in range(1, n_steps + 1):
        hsig = mag_sig[None, ...] * np.exp(1j * theta)
        hsig[(slice(None),) + (0,) * d] = m_target
        sig = np.fft.irfftn(hsig, s=g["shape"], axes=axes)
        s_fld = np.fft.irfftn(hsig * hat_b_r[None, ...], s=g["shape"], axes=axes)

        sig_neg = np.minimum(sig, 0.0)
        sig_over = np.maximum(sig - 1.0, 0.0)
        s_neg = np.minimum(s_fld, 0.0)
        s_over = np.maximum(s_fld - 1.0, 0.0)
        loss_vec = (
            4.0 * np.sum(sig_neg ** 2, axis=axes)
            + 4.0 * np.sum(sig_over ** 2, axis=axes)
            + 2.0 * np.sum(s_neg ** 2 + s_over ** 2, axis=axes)
            + 1.0 * np.sum((s_fld ** 2) * ((1.0 - s_fld) ** 2), axis=axes)
            + 0.25 * np.sum((sig ** 2) * ((1.0 - sig) ** 2), axis=axes)
        )
        g_sig = 8.0 * sig_neg + 8.0 * sig_over + 0.5 * sig * (1.0 - sig) * (1.0 - 2.0 * sig)
        g_s = 4.0 * s_neg + 4.0 * s_over + 2.0 * s_fld * (1.0 - s_fld) * (1.0 - 2.0 * s_fld)
        ghat_sig = np.fft.rfftn(g_sig, axes=axes) + np.conj(hat_b_r)[None, ...] * np.fft.rfftn(g_s, axes=axes)
        grad_theta = np.imag(ghat_sig * np.conj(hsig)) * (g["mult_r"][None, ...] / g["N"])
        grad_theta[(slice(None),) + (0,) * d] = 0.0

        m_adam = beta1 * m_adam + (1 - beta1) * grad_theta
        v_adam = beta2 * v_adam + (1 - beta2) * (grad_theta ** 2)
        m_hat = m_adam / (1 - beta1 ** step)
        v_hat = v_adam / (1 - beta2 ** step)
        theta -= lr * m_hat / (np.sqrt(v_hat) + eps)

        j = int(np.argmin(loss_vec))
        if float(loss_vec[j]) < best_loss:
            best_loss = float(loss_vec[j])
            best_sig = sig[j].copy()
            best_s = s_fld[j].copy()

    k_s = int(round((2 ** d) * m_target))
    s01 = np.zeros_like(best_s)
    idx = np.argpartition(best_s.ravel(), -k_s)[-k_s:]
    s01.ravel()[idx] = 1.0
    spec_err = float(np.linalg.norm(best_s - s01) / math.sqrt(k_s))
    sig_from_s01 = np.fft.irfftn(np.fft.rfftn(s01, axes=tuple(range(d))) / hat_b_r, s=g["shape"], axes=tuple(range(d)))

    cont_info = {
        "mode": "ghost_phase_adam_continuous",
        "d": d,
        "M_target": round(m_target, 4),
        "loss": round(best_loss, 4),
        "cont_neg_L1": round(float(np.sum(np.maximum(0.0, -best_sig))), 4),
        "cont_Lambda1": round(2.0 * float(np.sum(np.maximum(0.0, -best_sig))) / m_target, 5),
        "cont_min_sig": round(float(np.min(best_sig)), 5),
        "cont_max_sig": round(float(np.max(best_sig)), 5),
        "cont_S_in_01_rms": round(float(np.sqrt(np.mean(np.minimum(best_s ** 2, (1.0 - best_s) ** 2)))), 5),
        "cont_sig_in_01_rms": round(float(np.sqrt(np.mean(np.minimum(best_sig ** 2, (1.0 - best_sig) ** 2)))), 5),
    }
    snap_info = lobe_anatomy_summary(sig_from_s01, s01, g, "ghost_adam_snapped_S01", spec_err)
    return cont_info, snap_info, sig_from_s01, s01


def run_ub_sigma_space_msweep(g: dict, m_val: float, e_lov_cap: float,
                              seed_pts: np.ndarray | None = None,
                              batch: int = 8, n_steps: int = 200, seed: int = 99) -> tuple[dict, np.ndarray, np.ndarray]:
    d = g["d"]
    axes = tuple(range(1, d + 1))
    hat_b_r = g["hat_b_r"]
    phi_r = g["phi_r"]
    mult_r = g["mult_r"]
    ac_mask = np.ones_like(phi_r, dtype=bool)
    ac_mask[(0,) * d] = False
    phi_mult_ac = phi_r * mult_r * ac_mask
    k_s = int(round((2 ** d) * m_val))
    m_eff = k_s / (2 ** d)
    cap_lov_pow = e_lov_cap * (m_eff ** 2)

    rng = np.random.default_rng(seed)
    sig = rng.uniform(0.0, 2.0 * m_eff / g["N"], size=(batch,) + g["shape"])
    if seed_pts is not None:
        base = np.zeros(g["shape"], dtype=np.float64)
        base[tuple(seed_pts.T)] = 1.0
        for b in range(batch // 2):
            sig[b] = base + (m_eff - len(seed_pts)) / g["N"] + 0.02 * rng.standard_normal(g["shape"])
            sig[b] = np.maximum(0.0, sig[b])
    sig *= (m_eff / np.sum(sig, axis=axes, keepdims=True))

    m_adam = np.zeros_like(sig)
    v_adam = np.zeros_like(sig)
    beta1, beta2, eps = 0.9, 0.999, 1e-8

    best_score = 1e30
    best_cont_s_err = 1e30
    best_sig_snap = None
    best_s01 = None
    best_e_lov_cont = 0.0

    for step in range(1, n_steps + 1):
        w_s_bin = 0.5 + 2.0 * (step / n_steps)
        hsig = np.fft.rfftn(sig, axes=axes)
        hs = hsig * hat_b_r[None, ...]
        s_fld = np.fft.irfftn(hs, s=g["shape"], axes=axes)

        sig_neg = np.minimum(sig, 0.0)
        sig_over = np.maximum(sig - 1.0, 0.0)
        g_sig_pos = 16.0 * sig_neg + 8.0 * sig_over

        p_lov = np.sum((np.abs(hsig) ** 2) * phi_mult_ac[None, ...], axis=axes)
        exc = np.maximum(0.0, p_lov - cap_lov_pow) / max(m_eff ** 2, 1.0)
        g_hsig_lov = 8.0 * exc.reshape((batch,) + (1,) * d) * phi_r[None, ...] * hsig * ac_mask[None, ...]
        g_sig_lov = np.fft.irfftn(g_hsig_lov, s=g["shape"], axes=axes)

        s_neg = np.minimum(s_fld, 0.0)
        s_over = np.maximum(s_fld - 1.0, 0.0)
        g_s = 8.0 * s_neg + 8.0 * s_over + w_s_bin * 2.0 * s_fld * (1.0 - s_fld) * (1.0 - 2.0 * s_fld)
        g_sig_s = np.fft.irfftn(np.fft.rfftn(g_s, axes=axes) * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)

        grad = g_sig_pos + g_sig_lov + (g_sig_s / (2 ** d))
        grad -= np.mean(grad, axis=axes, keepdims=True)

        m_adam = beta1 * m_adam + (1 - beta1) * grad
        v_adam = beta2 * v_adam + (1 - beta2) * (grad ** 2)
        m_hat = m_adam / (1 - beta1 ** step)
        v_hat = v_adam / (1 - beta2 ** step)
        sig = sig - 0.04 * m_hat / (np.sqrt(v_hat) + eps)
        sig += (m_eff - np.sum(sig, axis=axes, keepdims=True)) / g["N"]

        if step >= n_steps // 2 and (step % 40 == 0 or step == n_steps):
            sig_pos = np.maximum(0.0, sig)
            sig_pos *= (m_eff / np.sum(sig_pos, axis=axes, keepdims=True))
            hsig_p = np.fft.rfftn(sig_pos, axes=axes)
            s_p = np.fft.irfftn(hsig_p * hat_b_r[None, ...], s=g["shape"], axes=axes)
            s_err_vec = np.sqrt(np.mean(np.minimum(s_p ** 2, (1.0 - s_p) ** 2), axis=axes))
            e_lov_p = np.sum((np.abs(hsig_p) ** 2) * phi_mult_ac[None, ...], axis=axes) / (m_eff ** 2)
            for b in range(batch):
                if float(s_err_vec[b]) < best_cont_s_err and float(e_lov_p[b]) <= e_lov_cap + 0.02:
                    best_cont_s_err = float(s_err_vec[b])
                    best_e_lov_cont = float(e_lov_p[b])

            s01 = topk_binary_batch(s_fld, k_s)
            hsig01 = np.fft.rfftn(s01, axes=axes) / hat_b_r[None, ...]
            sig01 = np.fft.irfftn(hsig01, s=g["shape"], axes=axes)
            neg_l1 = np.sum(np.maximum(0.0, -sig01), axis=axes)
            e_lov01 = np.sum((np.abs(hsig01) ** 2) * phi_mult_ac[None, ...], axis=axes) / (m_eff ** 2)
            lov_exc = np.maximum(0.0, e_lov01 - e_lov_cap) * m_eff * 4.0
            sc = neg_l1 + lov_exc
            j = int(np.argmin(sc))
            if float(sc[j]) < best_score:
                best_score = float(sc[j])
                best_sig_snap = sig01[j].copy()
                best_s01 = s01[j].copy()

    anat = lobe_anatomy_summary(best_sig_snap, best_s01, g, f"sigma_adam_M{m_val:.1f}", 0.0)
    anat["lov_budget"] = round(e_lov_cap, 5)
    anat["lov_excess"] = round(max(0.0, anat["E_Lov"] - e_lov_cap), 5)
    anat["cont_pos_S01_rms"] = round(best_cont_s_err, 5) if best_cont_s_err < 1e20 else None
    anat["cont_pos_E_Lov"] = round(best_e_lov_cont, 5) if best_cont_s_err < 1e20 else None
    return anat, best_sig_snap, best_s01


def main():
    t0 = time.time()
    lobe_telemetry = {"ub_ghost_phase_adam": [], "ub_sigma_msweep": [], "d4_worst_lobes_sample": []}

    print("=== PART A: UB Ghost Spectrum Exact Phase Retrieval (d=4..7) ===", flush=True)
    for d in [4, 5, 6, 7]:
        g = build_grids(d)
        m_th = THETA_C7 ** d
        batch = {4: 16, 5: 10, 6: 6, 7: 3}[d]
        n_steps = {4: 240, 5: 220, 6: 180, 7: 120}[d]
        cont, snap, sig_s01, s01 = run_ub_ghost_phase_adam(g, m_th, batch=batch, n_steps=n_steps, lr=0.15, seed=10 + d)
        if d == 4:
            neg_idx = np.argwhere(sig_s01 < -1e-6)
            neg_vals = sig_s01[sig_s01 < -1e-6]
            order = np.argsort(neg_vals)[:30]
            lobe_telemetry["d4_worst_lobes_sample"].append({
                "source": "ghost_adam_snapped_S01_d4",
                "worst_30": [
                    {"coord": neg_idx[i].tolist(), "sigma": round(float(neg_vals[i]), 5), "S01": int(s01[tuple(neg_idx[i])])}
                    for i in order
                ],
            })
        lobe_telemetry["ub_ghost_phase_adam"].append({"continuous": cont, "snapped_S01": snap})
        print(f"[GHOST-ADAM d={d}] cont_negL1={cont['cont_neg_L1']:.2f} cont_min={cont['cont_min_sig']:.4f} "
              f"S_01_rms={cont['cont_S_in_01_rms']:.4f} | snap_negL1={snap['neg_L1']:.2f} "
              f"Lambda1={snap['Lambda_1']:.3f} l1_clust={snap['l1_has_neg_nbr_frac']:.3f} min_BdTS={snap['min_BdT_S']}", flush=True)

    print("\n=== PART B: Direct sigma-Space M-Sweep (d=4,5,6) ===", flush=True)
    seed_map = {
        4: np.loadtxt(SEEDS_DIR / "seed_d4_108.txt", dtype=np.int64),
        5: np.loadtxt(SEEDS_DIR / "seed_d5_367.txt", dtype=np.int64),
        6: np.loadtxt(SEEDS_DIR / "seed_d6_1109.txt", dtype=np.int64),
    }

    for d, m_list in [
        (4, [108, 109, 112, 115, 118, 121.152]),
        (5, [367, 370, 380, 390, 401.943]),
        (6, [1109, 1200, 1333.512]),
    ]:
        g = build_grids(d)
        batch = {4: 12, 5: 8, 6: 4}[d]
        steps = {4: 220, 5: 180, 6: 120}[d]
        for m_val in m_list:
            e_cap = max(0.0, (THETA_C7 ** d) / m_val - 1.0)
            anat, sig_s01, s01 = run_ub_sigma_space_msweep(
                g, m_val, e_cap, seed_pts=seed_map[d], batch=batch, n_steps=steps, seed=100 + int(m_val)
            )
            if d == 4 and abs(m_val - 121.152) < 0.1:
                neg_idx = np.argwhere(sig_s01 < -1e-6)
                neg_vals = sig_s01[sig_s01 < -1e-6]
                order = np.argsort(neg_vals)[:30]
                lobe_telemetry["d4_worst_lobes_sample"].append({
                    "source": "sigma_adam_M121.2_snapped_S01_d4",
                    "worst_30": [
                        {"coord": neg_idx[i].tolist(), "sigma": round(float(neg_vals[i]), 5), "S01": int(s01[tuple(neg_idx[i])])}
                        for i in order
                    ],
                })
            lobe_telemetry["ub_sigma_msweep"].append(anat)
            print(f"[SIG-SWEEP d={d} M={m_val:.1f} cap={e_cap:.4f}] neg_L1={anat['neg_L1']:.2f} "
                  f"Lambda1={anat['Lambda_1']:.4f} min_sig={anat['min_sigma']:.4f} "
                  f"cont_S_rms={anat['cont_pos_S01_rms']} lov_exc={anat['lov_excess']:.4f} "
                  f"S0_neg={anat['neg_on_S0_frac']:.3f} l1_clust={anat['l1_has_neg_nbr_frac']:.3f} min_BdTS={anat['min_BdT_S']}", flush=True)

    lobe_path = HANDOFF_DIR / "phase_c1_lobes.json"
    lobe_path.write_text(json.dumps(lobe_telemetry, indent=2))
    print(f"Saved {lobe_path} in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
