"""
Cycle 1 Complete Two-Edged Spectrum Weapon (CPU FFT + Spectral Phase Retrieval):
1. UB Edge:
   - Exact Fourier-phase Adam on Stage 15 Ghost Spectrum p=(0.70,0.10^3)+{+-3}^d (d=4..7).
   - Direct sigma-space Adam M-sweep (random & extremizer-seeded) under E_Lov <= budget and
     S -> {0,1} snapping across d=4 (108..121.15), d=5 (367..401.94), d=6 (1109..1333.51).
   - Exports detailed invBoxMap negative-lobe anatomy to shared_handoffs/phase_c1_lobes.json.
2. LB Edge:
   - Capped-Simplex {x in [0,1]^N : sum x = M} Spectral-Conditioned Phase Retrieval
     (exact A_{C7^d} + box S<=1 + Lovasz budget + anti-baseR5 Fourier peak cap)
     followed by greedy purify + full (1,2)-swap + spectral ruin-and-recreate in d=6, 7.
   - Verifies 0 edges on purified sets and exports to shared_handoffs/phase_c1_seeds.json.
"""
import json
import math
import time
from pathlib import Path
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase")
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
K3_1 = np.array([1.0 + 2.0 * math.cos(2 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)


def build_grids(d: int) -> dict:
    hat_b = B1_HAT.copy()
    phi = PHI_1.copy()
    k3 = K3_1.copy()
    n3_1d = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int32)
    p_vec = np.array([0.70, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05], dtype=np.float64)
    n3 = n3_1d.copy()
    prob = p_vec.copy()
    for _ in range(d - 1):
        hat_b = np.multiply.outer(hat_b, B1_HAT)
        phi = np.multiply.outer(phi, PHI_1)
        k3 = np.multiply.outer(k3, K3_1)
        n3 = np.add.outer(n3, n3_1d)
        prob = np.multiply.outer(prob, p_vec)

    hat_b_r = hat_b[..., :4].copy()
    phi_r = phi[..., :4].copy()
    adj_r = (k3[..., :4] - 1.0).copy()
    n3_r = n3[..., :4].copy()
    prob_r = prob[..., :4].copy()
    mult_r = np.ones_like(phi_r, dtype=np.float64)
    mult_r[..., 1:] = 2.0

    deltas = np.array(np.meshgrid(*([[-1, 0, 1]] * d), indexing="ij")).reshape(d, -1).T
    nbr_deltas = deltas[np.any(deltas != 0, axis=1)]
    powers = 7 ** np.arange(d - 1, -1, -1)

    return {
        "d": d,
        "N": 7 ** d,
        "shape": (7,) * d,
        "hat_b_r": hat_b_r,
        "b2_r": np.abs(hat_b_r) ** 2,
        "phi_r": phi_r,
        "adj_r": adj_r,
        "n3_r": n3_r,
        "prob_r": prob_r,
        "mult_r": mult_r,
        "nbr_deltas": nbr_deltas,
        "powers": powers,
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


def proj_capped_simplex_batch(x: np.ndarray, m_sum: float) -> np.ndarray:
    """Project each row in batch (B, ...) onto {0 <= y <= 1, sum y = m_sum} via vectorized bisection."""
    b = x.shape[0]
    flat = x.reshape(b, -1)
    lo = np.min(flat, axis=1, keepdims=True) - 1.0
    hi = np.max(flat, axis=1, keepdims=True)
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        s = np.sum(np.clip(flat - mid, 0.0, 1.0), axis=1, keepdims=True)
        lo = np.where(s > m_sum, mid, lo)
        hi = np.where(s <= m_sum, mid, hi)
    return np.clip(flat - 0.5 * (lo + hi), 0.0, 1.0).reshape(x.shape)


def topk_binary_batch(arr: np.ndarray, k: int) -> np.ndarray:
    b = arr.shape[0]
    flat = arr.reshape(b, -1)
    out = np.zeros_like(flat)
    idx = np.argpartition(flat, -k, axis=1)[:, -k:]
    rows = np.arange(b)[:, None]
    out[rows, idx] = 1.0
    return out.reshape(arr.shape)


def count_edges_and_deg(sig01: np.ndarray, d: int) -> tuple[int, np.ndarray]:
    deg = sig01.astype(np.int32)
    for ax in range(d):
        deg = np.roll(deg, -1, axis=ax) + deg + np.roll(deg, 1, axis=ax)
    deg -= sig01.astype(np.int32)
    edges = int(np.sum(deg[sig01 > 0.5])) // 2
    return edges, deg


def update_deg_local(deg_flat: np.ndarray, flat_idx: int, g: dict, delta_sign: int) -> None:
    coord = np.unravel_index(flat_idx, g["shape"])
    nbr_coords = (np.array(coord)[None, :] + g["nbr_deltas"]) % 7
    nbr_flat = nbr_coords @ g["powers"]
    deg_flat[nbr_flat] += delta_sign


def refill_c0(cur_flat: np.ndarray, deg_flat: np.ndarray, g: dict, rng: np.random.Generator,
              score_flat: np.ndarray | None = None) -> int:
    added = 0
    while True:
        avail = np.flatnonzero((cur_flat == 0) & (deg_flat == 0))
        if len(avail) == 0:
            break
        if score_flat is not None:
            v = int(avail[int(np.argmax(score_flat[avail] + 1e-4 * rng.random(len(avail))))])
        else:
            v = int(avail[int(rng.integers(len(avail)))])
        cur_flat[v] = 1
        update_deg_local(deg_flat, v, g, +1)
        added += 1
    return added


def full_swap_12_polish(cur: np.ndarray, g: dict, rng: np.random.Generator,
                        max_sweeps: int = 8) -> tuple[np.ndarray, int]:
    """Full (1,2)-swap + c==0 refill sweeps until convergence (no early break)."""
    d = g["d"]
    cur = cur.copy().astype(np.int32)
    cur_flat = cur.ravel()
    edges, deg = count_edges_and_deg(cur, d)
    assert edges == 0
    deg_flat = deg.ravel()
    nbr_deltas = g["nbr_deltas"]
    powers = g["powers"]

    refill_c0(cur_flat, deg_flat, g, rng)
    for _ in range(max_sweeps):
        swaps = 0
        in_verts = np.flatnonzero(cur_flat == 1)
        rng.shuffle(in_verts)
        for v in in_verts:
            if cur_flat[v] == 0:
                continue
            coord = np.unravel_index(int(v), g["shape"])
            nbr_coords = (np.array(coord)[None, :] + nbr_deltas) % 7
            nbr_flat = nbr_coords @ powers
            mask_c1 = deg_flat[nbr_flat] == 1
            c1 = nbr_flat[mask_c1]
            if len(c1) < 2:
                continue
            c1_coords = nbr_coords[mask_c1]
            found = None
            lim = min(len(c1), 24)
            for i in range(lim):
                diffs = np.abs(c1_coords[i + 1:lim] - c1_coords[i])
                diffs = np.minimum(diffs, 7 - diffs)
                non_adj = np.nonzero(np.max(diffs, axis=1) > 1)[0]
                if len(non_adj) > 0:
                    j = i + 1 + int(non_adj[0])
                    found = (int(c1[i]), int(c1[j]))
                    break
            if found is not None:
                u1, u2 = found
                cur_flat[int(v)] = 0
                update_deg_local(deg_flat, int(v), g, -1)
                cur_flat[u1] = 1
                update_deg_local(deg_flat, u1, g, +1)
                cur_flat[u2] = 1
                update_deg_local(deg_flat, u2, g, +1)
                refill_c0(cur_flat, deg_flat, g, rng)
                swaps += 1
        if swaps == 0:
            break

    edges_chk, _ = count_edges_and_deg(cur, d)
    assert edges_chk == 0
    return cur, int(np.sum(cur_flat))


def greedy_purify_and_refill(score: np.ndarray, g: dict, target_k: int, rng: np.random.Generator) -> tuple[np.ndarray, int]:
    d = g["d"]
    flat = score.ravel()
    idx = np.argpartition(flat, -target_k)[-target_k:]
    cur = np.zeros(g["shape"], dtype=np.int32)
    cur_flat = cur.ravel()
    cur_flat[idx] = 1
    edges, deg = count_edges_and_deg(cur, d)
    deg_flat = deg.ravel()

    while edges > 40:
        in_coords = np.flatnonzero(cur_flat == 1)
        conf = deg_flat[in_coords]
        max_c = int(np.max(conf))
        cand = in_coords[conf == max_c]
        if len(cand) > 2 and max_c >= 2:
            drop_n = max(1, min(len(cand) // 2, edges // max_c))
            if drop_n > 1:
                worst = cand[np.argpartition(flat[cand], drop_n - 1)[:drop_n]]
                cur_flat[worst] = 0
                edges, deg = count_edges_and_deg(cur, d)
                deg_flat = deg.ravel()
                continue
        worst_v = int(cand[int(np.argmin(flat[cand]))])
        edges -= int(deg_flat[worst_v])
        cur_flat[worst_v] = 0
        update_deg_local(deg_flat, worst_v, g, -1)

    while edges > 0:
        in_coords = np.flatnonzero(cur_flat == 1)
        conf = deg_flat[in_coords]
        max_c = int(np.max(conf))
        cand = in_coords[conf == max_c]
        worst_v = int(cand[int(np.argmin(flat[cand]))])
        edges -= int(deg_flat[worst_v])
        cur_flat[worst_v] = 0
        update_deg_local(deg_flat, worst_v, g, -1)

    refill_c0(cur_flat, deg_flat, g, rng, score_flat=flat)
    return cur, int(np.sum(cur_flat))


def ruin_and_recreate_polish(init_cur: np.ndarray, score: np.ndarray, g: dict, rng: np.random.Generator,
                             n_rounds: int = 12, ruin_frac: float = 0.08) -> tuple[np.ndarray, int]:
    """Spectral-guided ruin-and-recreate + (1,2)-swap polish on CPU."""
    best = init_cur.copy()
    best_sz = int(np.sum(best))
    best, best_sz = full_swap_12_polish(best, g, rng, max_sweeps=8)
    score_flat = score.ravel()

    cur = best.copy()
    for r in range(n_rounds):
        cand = cur.copy()
        cand_flat = cand.ravel()
        in_v = np.flatnonzero(cand_flat == 1)
        # Drop either random subset or hyperplane slice
        if r % 3 == 2:
            ax = int(rng.integers(g["d"]))
            val = int(rng.integers(7))
            sl = [slice(None)] * g["d"]
            sl[ax] = val
            cand[tuple(sl)] = 0
        else:
            drop_n = max(5, int(len(in_v) * ruin_frac))
            drop_v = rng.choice(in_v, size=drop_n, replace=False)
            cand_flat[drop_v] = 0
        _, deg = count_edges_and_deg(cand, g["d"])
        deg_flat = deg.ravel()
        # Refill biased by spectral score + random perturbation
        noisy_score = score_flat + 0.3 * rng.random(g["N"])
        refill_c0(cand_flat, deg_flat, g, rng, score_flat=noisy_score)
        cand, sz = full_swap_12_polish(cand, g, rng, max_sweeps=6)
        if sz >= best_sz:
            cur = cand
            if sz > best_sz:
                best = cand.copy()
                best_sz = sz
    return best, best_sz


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
    """
    Direct sigma-space Adam optimization (never divides by small |hat_B|!):
    Keeps sum(sigma) = M, enforces sigma >= 0 (soft barrier) + E_Lov <= cap,
    pushes S = B_d sigma -> {0,1} (annealed double-well), then evaluates snapped S_{01}
    AND also measures continuous S_{01} error under exact sigma >= 0, E_Lov <= cap!
    """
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
        # Seed half the batch with extremizer + uniform/random perturbation to reach m_eff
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

        # 1) Positivity on sigma: sum max(0, -sig)^2 + max(0, sig - 1)^2
        sig_neg = np.minimum(sig, 0.0)
        sig_over = np.maximum(sig - 1.0, 0.0)
        g_sig_pos = 16.0 * sig_neg + 8.0 * sig_over

        # 2) Lovasz budget: max(0, P_lov - cap_lov_pow)^2
        p_lov = np.sum((np.abs(hsig) ** 2) * phi_mult_ac[None, ...], axis=axes)
        exc = np.maximum(0.0, p_lov - cap_lov_pow) / max(m_eff ** 2, 1.0)
        g_hsig_lov = 8.0 * exc.reshape((batch,) + (1,) * d) * phi_r[None, ...] * hsig * ac_mask[None, ...]
        g_sig_lov = np.fft.irfftn(g_hsig_lov, s=g["shape"], axes=axes)

        # 3) Box S in {0,1}: S^2*(1-S)^2 + penalty outside [0,1]
        s_neg = np.minimum(s_fld, 0.0)
        s_over = np.maximum(s_fld - 1.0, 0.0)
        g_s = 8.0 * s_neg + 8.0 * s_over + w_s_bin * 2.0 * s_fld * (1.0 - s_fld) * (1.0 - 2.0 * s_fld)
        g_sig_s = np.fft.irfftn(np.fft.rfftn(g_s, axes=axes) * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)

        # Normalize g_sig_s wrt 2^d so it doesn't overpower positivity
        grad = g_sig_pos + g_sig_lov + (g_sig_s / (2 ** d))
        # Zero mean gradient to preserve sum(sigma) = m_eff
        grad -= np.mean(grad, axis=axes, keepdims=True)

        m_adam = beta1 * m_adam + (1 - beta1) * grad
        v_adam = beta2 * v_adam + (1 - beta2) * (grad ** 2)
        m_hat = m_adam / (1 - beta1 ** step)
        v_hat = v_adam / (1 - beta2 ** step)
        sig = sig - 0.04 * m_hat / (np.sqrt(v_hat) + eps)
        sig += (m_eff - np.sum(sig, axis=axes, keepdims=True)) / g["N"]

        if step >= n_steps // 2 and (step % 40 == 0 or step == n_steps):
            # Continuous check: project sig>=0 strictly and check S in {0,1} err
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

            # Snap S -> {0,1} and measure exact invBoxMap negative lobes!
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


def run_lb_capped_simplex_solver(g: dict, m_target: int, max_ac_ratio: float = 0.68,
                                 batch: int = 8, n_steps: int = 180, seed: int = 500) -> dict:
    """
    Capped-Simplex {x in [0,1]^N : sum x = M} Spectral-Conditioned Phase Retrieval:
    Stage 1: Convex/spectral warmup (adj + box + Lovasz + peak cap) with sum x = M.
    Stage 2: Graduated -gamma * ||x||_2^2 binary crystallization while preserving sum x = M.
    Stage 3: Greedy purify + full (1,2)-swap + spectral ruin-and-recreate polish!
    """
    d = g["d"]
    axes = tuple(range(1, d + 1))
    hat_b_r = g["hat_b_r"]
    adj_r = g["adj_r"]
    phi_r = g["phi_r"]
    mult_r = g["mult_r"]
    ac_mask = np.ones_like(phi_r, dtype=bool)
    ac_mask[(0,) * d] = False
    phi_mult_ac = phi_r * mult_r * ac_mask
    e_lov_cap = max(0.0, (THETA_C7 ** d) / m_target - 1.0)
    cap_lov_pow = e_lov_cap * (m_target ** 2)
    peak_cap = max_ac_ratio * m_target

    rng = np.random.default_rng(seed)
    x = rng.uniform(0.0, 2.0 * m_target / g["N"], size=(batch,) + g["shape"])
    x = proj_capped_simplex_batch(x, float(m_target))

    m_adam = np.zeros_like(x)
    v_adam = np.zeros_like(x)
    beta1, beta2, eps = 0.9, 0.999, 1e-8

    best_raw = None
    best_raw_edges = 10**9
    best_raw_score = -1e9
    best_x_snap = None

    for step in range(1, n_steps + 1):
        frac = step / n_steps
        w_bin = 0.0 if frac < 0.25 else 0.85 * ((frac - 0.25) / 0.75) ** 1.4
        w_box = 0.5 / (2 ** d)

        hx = np.fft.rfftn(x, axes=axes)
        # 1) Exact adjacency gradient A * x
        ax_fld = np.fft.irfftn(hx * adj_r[None, ...], s=g["shape"], axes=axes)
        # 2) Box violation S = B_d x <= 1
        s_fld = np.fft.irfftn(hx * hat_b_r[None, ...], s=g["shape"], axes=axes)
        s_over = np.maximum(0.0, s_fld - 1.0)
        g_box = np.fft.irfftn(np.fft.rfftn(s_over, axes=axes) * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)
        # 3) Lovasz excess gradient
        p_lov = np.sum((np.abs(hx) ** 2) * phi_mult_ac[None, ...], axis=axes)
        exc = np.maximum(0.0, p_lov - cap_lov_pow) / max(m_target ** 2, 1.0)
        g_lov = np.fft.irfftn(
            4.0 * exc.reshape((batch,) + (1,) * d) * phi_r[None, ...] * hx * ac_mask[None, ...],
            s=g["shape"], axes=axes
        )
        # 4) Anti-baseR5 Fourier peak cap
        mags = np.abs(hx)
        over_pk = np.maximum(0.0, mags - peak_cap) * ac_mask[None, ...]
        g_pk = np.fft.irfftn(
            np.where(over_pk > 0, (over_pk / np.maximum(mags, 1e-12)) * hx, 0.0),
            s=g["shape"], axes=axes
        ) * (2.0 / max(m_target, 1.0))
        # 5) Binary crystallization: -w_bin * 2 * x
        g_bin = w_bin * (1.0 - 2.0 * x)

        grad = ax_fld + w_box * g_box + g_lov + 0.5 * g_pk + g_bin

        m_adam = beta1 * m_adam + (1 - beta1) * grad
        v_adam = beta2 * v_adam + (1 - beta2) * (grad ** 2)
        m_hat = m_adam / (1 - beta1 ** step)
        v_hat = v_adam / (1 - beta2 ** step)
        x = proj_capped_simplex_batch(x - 0.05 * m_hat / (np.sqrt(v_hat) + eps), float(m_target))

        if step >= n_steps // 2 and (step % 30 == 0 or step == n_steps):
            cand01 = topk_binary_batch(x, m_target)
            for b in range(batch):
                edges, _ = count_edges_and_deg(cand01[b], d)
                sc = m_target - 0.5 * edges
                if sc > best_raw_score:
                    best_raw_score = sc
                    best_raw = cand01[b].astype(np.int32)
                    best_raw_edges = edges
                    best_x_snap = x[b].copy()

    # Purify ALL batch states + best_x_snap and run ruin-and-recreate + (1,2)-swap on top 2!
    pur_list = []
    cands = [x[b] for b in range(batch)]
    if best_x_snap is not None:
        cands.append(best_x_snap)
    for sc_arr in cands:
        pur, psz = greedy_purify_and_refill(sc_arr, g, m_target, rng)
        pur_list.append((psz, pur, sc_arr))
    pur_list.sort(key=lambda t: -t[0])

    best_purified = None
    best_purified_sz = 0
    for _, pur_init, sc_arr in pur_list[:2]:
        pol, sz = ruin_and_recreate_polish(pur_init, sc_arr, g, rng, n_rounds=10 if d == 6 else 6)
        if sz > best_purified_sz:
            best_purified_sz = sz
            best_purified = pol

    edges_chk, _ = count_edges_and_deg(best_purified, d)
    assert edges_chk == 0
    hs_pur = np.fft.rfftn(best_purified.astype(np.float64), axes=tuple(range(d)))
    max_f_over_m = float(np.max(np.abs(hs_pur)[ac_mask])) / best_purified_sz
    e_lov_pur = float(np.sum(((np.abs(hs_pur) ** 2) * phi_mult_ac))) / (best_purified_sz ** 2)

    return {
        "d": d,
        "M_target": m_target,
        "max_ac_cap": max_ac_ratio,
        "best_raw_edges": best_raw_edges,
        "best_purified_size": best_purified_sz,
        "purified_maxF_over_M": round(max_f_over_m, 5),
        "purified_E_Lov": round(e_lov_pur, 5),
        "raw_pts": np.argwhere(best_raw > 0.5).tolist() if best_raw is not None else [],
        "purified_pts": np.argwhere(best_purified > 0.5).tolist() if best_purified is not None else [],
    }


def main():
    t0 = time.time()
    lobe_telemetry = {"ub_ghost_phase_adam": [], "ub_sigma_msweep": [], "d4_worst_lobes_sample": []}
    lb_candidates = {"d6": [], "d7": []}

    print("=== PART A: UB Ghost Spectrum Exact Phase Retrieval (Adam on Fourier Phases) ===", flush=True)
    for d in [4, 5, 6, 7]:
        g = build_grids(d)
        m_th = THETA_C7 ** d
        batch = {4: 16, 5: 10, 6: 6, 7: 3}[d]
        n_steps = {4: 260, 5: 240, 6: 200, 7: 140}[d]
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
              f"Lambda1={snap['Lambda_1']:.3f} l1_clust={snap['l1_has_neg_nbr_frac']:.3f}", flush=True)

    print("\n=== PART B: Direct sigma-Space M-Sweep (Extremizer-Seeded + Random, d=4,5,6) ===", flush=True)
    pts4 = np.loadtxt(SEEDS_DIR / "seed_d4_108.txt", dtype=np.int64)
    pts5 = np.loadtxt(SEEDS_DIR / "seed_d5_367.txt", dtype=np.int64)
    pts6 = np.loadtxt(SEEDS_DIR / "seed_d6_1109.txt", dtype=np.int64)
    seed_map = {4: pts4, 5: pts5, 6: pts6}

    for d, m_list in [
        (4, [108, 109, 112, 115, 118, 121.152]),
        (5, [367, 370, 380, 390, 401.943]),
        (6, [1109, 1200, 1333.512]),
    ]:
        g = build_grids(d)
        batch = {4: 12, 5: 8, 6: 4}[d]
        steps = {4: 220, 5: 180, 6: 140}[d]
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
                  f"S0_neg={anat['neg_on_S0_frac']:.3f} l1_clust={anat['l1_has_neg_nbr_frac']:.3f}", flush=True)

    print("\n=== PART C: LB Capped-Simplex Spectral Retrieval + Ruin-Recreate + (1,2)-Swap (d=6,7) ===", flush=True)
    g6 = build_grids(6)
    for m_tgt, max_ac, sd in [(1112, 0.70, 501), (1125, 0.65, 502), (1145, 0.60, 503)]:
        res6 = run_lb_capped_simplex_solver(g6, m_tgt, max_ac_ratio=max_ac, batch=6, n_steps=160, seed=sd)
        print(f"[LB d=6 M_tgt={m_tgt} cap={max_ac}] raw_edges={res6['best_raw_edges']} "
              f"purified={res6['best_purified_size']} maxF/M={res6['purified_maxF_over_M']:.4f} "
              f"E_Lov={res6['purified_E_Lov']:.4f}", flush=True)
        lb_candidates["d6"].append(res6)

    g7 = build_grids(7)
    for m_tgt, max_ac, sd in [(3690, 0.70, 601), (3730, 0.65, 602)]:
        res7 = run_lb_capped_simplex_solver(g7, m_tgt, max_ac_ratio=max_ac, batch=3, n_steps=100, seed=sd)
        print(f"[LB d=7 M_tgt={m_tgt} cap={max_ac}] raw_edges={res7['best_raw_edges']} "
              f"purified={res7['best_purified_size']} maxF/M={res7['purified_maxF_over_M']:.4f} "
              f"E_Lov={res7['purified_E_Lov']:.4f}", flush=True)
        lb_candidates["d7"].append(res7)

    lobe_path = HANDOFF_DIR / "phase_c1_lobes.json"
    lobe_path.write_text(json.dumps(lobe_telemetry, indent=2))
    seed_path = HANDOFF_DIR / "phase_c1_seeds.json"
    seed_path.write_text(json.dumps(lb_candidates))
    print(f"Finished Cycle 1 Weapon in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
