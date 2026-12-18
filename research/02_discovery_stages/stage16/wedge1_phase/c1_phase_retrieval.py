"""
Cycle 1 Step 2 & 3: Batched RRR / Douglas-Rachford / Alternating Projections Phase Retrieval
on (Z/7Z)^d for d = 4, 5, 6, 7.

Two-Edged Spectrum Weapon:
- UB Edge: Jamming & invBoxMap negative-lobe anatomy under Delta_Lov = 0 and ghost p=(0.70,0.10^3)+{+-3}^d
  across d = 4..7 and M sweep (alpha_d .. theta^d). Exports `shared_handoffs/phase_c1_lobes.json`.
- LB Edge: Non-periodic spectral-constrained RRR + conflict-prune/c==0 refill for d = 6, 7.
  Exports `shared_handoffs/phase_c1_seeds.json` for @brick-forge.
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


def build_grids(d: int) -> dict:
    hat_b = B1_HAT.copy()
    phi = PHI_1.copy()
    n3_1d = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int32)
    c0_1d = np.array([1, 0, 0, 0, 0, 0, 0], dtype=np.int32)
    p_vec = np.array([0.70, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05], dtype=np.float64)

    n3 = n3_1d.copy()
    c0 = c0_1d.copy()
    prob = p_vec.copy()
    for _ in range(d - 1):
        hat_b = np.multiply.outer(hat_b, B1_HAT)
        phi = np.multiply.outer(phi, PHI_1)
        n3 = np.add.outer(n3, n3_1d)
        c0 = np.add.outer(c0, c0_1d)
        prob = np.multiply.outer(prob, p_vec)

    # Slice along rfftn last axis (0..3)
    hat_b_r = hat_b[..., :4].copy()
    phi_r = phi[..., :4].copy()
    n3_r = n3[..., :4].copy()
    c0_r = c0[..., :4].copy()
    prob_r = prob[..., :4].copy()
    # Multiplicity of rfftn modes on last axis: 1 if k_last==0, else 2 (since 7 is odd, k=1,2,3 each pair with 6,5,4)
    mult_r = np.ones_like(phi_r, dtype=np.float64)
    mult_r[..., 1:] = 2.0

    return {
        "d": d,
        "N": 7 ** d,
        "shape": (7,) * d,
        "hat_b": hat_b,
        "hat_b_r": hat_b_r,
        "b2_r": np.abs(hat_b_r) ** 2,
        "phi_r": phi_r,
        "n3_r": n3_r,
        "c0_r": c0_r,
        "prob_r": prob_r,
        "mult_r": mult_r,
        "phi": phi,
        "n3": n3,
        "b2": np.abs(hat_b) ** 2,
    }


def make_ghost_mag_r(g: dict, m_target: float) -> np.ndarray:
    """Target |hat_sigma| on rfftn grid for p=(0.70,0.10^3)+{+-3}^d with Delta_Lov = 0."""
    d = g["d"]
    n3_r = g["n3_r"]
    b2_r = g["b2_r"]
    mult_r = g["mult_r"]
    prob_r = g["prob_r"]

    ac_mask = np.ones_like(n3_r, dtype=bool)
    ac_mask[(0,) * d] = False
    z_mask = (n3_r >= 1) & ac_mask
    n3d_mask = (n3_r == d)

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
    """Project each element in batch (B, ...) onto {0,1}^N with exact sum k."""
    b = arr.shape[0]
    flat = arr.reshape(b, -1)
    out = np.zeros_like(flat)
    idx = np.argpartition(flat, -k, axis=1)[:, -k:]
    rows = np.arange(b)[:, None]
    out[rows, idx] = 1.0
    return out.reshape(arr.shape)


def count_edges_and_deg(sig01: np.ndarray, d: int) -> tuple[int, np.ndarray]:
    """Exact C_7^d adjacency degree for binary array sig01 (shape (7,)*d)."""
    deg = sig01.astype(np.int32)
    for ax in range(d):
        deg = np.roll(deg, -1, axis=ax) + deg + np.roll(deg, 1, axis=ax)
    deg -= sig01.astype(np.int32)
    edges = int(np.sum(deg[sig01 > 0.5])) // 2
    return edges, deg


def get_nbr_flat_offsets(d: int) -> np.ndarray:
    """Precompute flat index steps (or mod-7 coordinate deltas) for 3^d - 1 neighbors."""
    deltas = np.array(np.meshgrid(*([[-1, 0, 1]] * d), indexing="ij")).reshape(d, -1).T
    nonzero = np.any(deltas != 0, axis=1)
    return deltas[nonzero]  # shape (3^d - 1, d)


def update_deg_local(deg_flat: np.ndarray, flat_idx: int, d: int, nbr_deltas: np.ndarray, delta_sign: int) -> None:
    """Increment/decrement deg_flat on the 3^d-1 C_7^d neighbors of flat_idx in O(3^d) time."""
    coord = np.unravel_index(flat_idx, (7,) * d)
    nbr_coords = (np.array(coord)[None, :] + nbr_deltas) % 7
    powers = (7 ** np.arange(d - 1, -1, -1))
    nbr_flat = nbr_coords @ powers
    deg_flat[nbr_flat] += delta_sign


def greedy_purify_and_refill(score: np.ndarray, d: int, target_k: int, rng: np.random.Generator) -> tuple[np.ndarray, int]:
    """
    Starting from top-target_k by score, greedily drop highest-conflict vertices until 0 edges,
    then greedily add c==0 vertices prioritized by score + tiny noise (fast O(3^d) local updates).
    """
    flat = score.ravel()
    idx = np.argpartition(flat, -target_k)[-target_k:]
    cur = np.zeros(score.shape, dtype=np.int32)
    cur_flat = cur.ravel()
    cur_flat[idx] = 1

    nbr_deltas = get_nbr_flat_offsets(d)
    edges, deg = count_edges_and_deg(cur, d)
    deg_flat = deg.ravel()

    # Batch-drop if edges is huge, then exact 1-by-1 local drop
    while edges > 30:
        in_coords = np.flatnonzero(cur_flat == 1)
        conf = deg_flat[in_coords]
        max_c = int(np.max(conf))
        cand = in_coords[conf == max_c]
        if len(cand) > 1 and max_c >= 2:
            drop_n = max(1, min(len(cand) // 3, edges // max_c))
            if drop_n > 1:
                worst = cand[np.argpartition(flat[cand], drop_n - 1)[:drop_n]]
                cur_flat[worst] = 0
                edges, deg = count_edges_and_deg(cur, d)
                deg_flat = deg.ravel()
                continue
        worst_v = int(cand[int(np.argmin(flat[cand]))])
        edges -= int(deg_flat[worst_v])
        cur_flat[worst_v] = 0
        update_deg_local(deg_flat, worst_v, d, nbr_deltas, -1)

    while edges > 0:
        in_coords = np.flatnonzero(cur_flat == 1)
        conf = deg_flat[in_coords]
        max_c = int(np.max(conf))
        cand = in_coords[conf == max_c]
        worst_v = int(cand[int(np.argmin(flat[cand]))])
        edges -= int(deg_flat[worst_v])
        cur_flat[worst_v] = 0
        update_deg_local(deg_flat, worst_v, d, nbr_deltas, -1)

    # Exact O(3^d) local refill of c == 0 vertices!
    while True:
        avail = np.flatnonzero((cur_flat == 0) & (deg_flat == 0))
        if len(avail) == 0:
            break
        best_v = int(avail[int(np.argmax(flat[avail] + 1e-6 * rng.random(len(avail))))])
        cur_flat[best_v] = 1
        update_deg_local(deg_flat, best_v, d, nbr_deltas, +1)

    return cur, int(np.sum(cur_flat))


def run_ub_ghost_s_retrieval(g: dict, m_target: float, batch: int = 24, n_iter: int = 300,
                             mode: str = "ghost_fixed", beta: float = 0.75, seed: int = 7) -> dict:
    """
    Phase retrieval in S-space against ghost_fixed OR free Delta_Lov=0 spectral target,
    alternating with S in {0,1} (exact sum round(2^d * M)).
    Measures where invBoxMap(S_01) develops negative lobes!
    """
    d = g["d"]
    axes = tuple(range(1, d + 1))
    hat_b_r = g["hat_b_r"]
    b2_r = g["b2_r"]
    n3_r = g["n3_r"]
    mult_r = g["mult_r"]
    k_s = int(round((2 ** d) * m_target))
    k_s = min(k_s, g["N"] - 1)
    m_eff = k_s / (2 ** d)

    mag_sig_target = make_ghost_mag_r(g, m_eff)
    mag_s_target = mag_sig_target * np.abs(hat_b_r)

    rng = np.random.default_rng(seed)
    # Initialize batch of random binary S with sum k_s
    s_cur = np.zeros((batch,) + g["shape"], dtype=np.float64)
    for b in range(batch):
        perm = rng.choice(g["N"], size=k_s, replace=False)
        s_cur[b].ravel()[perm] = 1.0

    ac_mask = np.ones_like(n3_r, dtype=bool)
    ac_mask[(0,) * d] = False
    z_mask = (n3_r >= 1) & ac_mask

    phi_r = g["phi_r"]
    phi_mult_ac = phi_r * mult_r * ac_mask
    e_lov_cap = max(0.0, (THETA_C7 ** d) / m_eff - 1.0)
    max_lov_pow = e_lov_cap * (m_eff ** 2) * (4 ** d)

    tot_sig_ac = (7 ** d) * m_eff - m_eff ** 2
    tot_s_ac = (7 ** d) * (2 ** d) * m_eff - ((2 ** d) * m_eff) ** 2

    def proj_spec(s_in: np.ndarray) -> np.ndarray:
        hs = np.fft.rfftn(s_in, axes=axes)
        if mode == "ghost_fixed":
            ang = np.where(np.abs(hs) > 1e-12, hs / np.abs(hs), 1.0 + 0j)
            hs_new = mag_s_target[None, ...] * ang
            hs_new[(slice(None),) + (0,) * d] = k_s
        elif mode == "lov0_free":
            hs_new = hs.copy()
            hs_new[:, ~z_mask] = 0.0
            hs_new[(slice(None),) + (0,) * d] = k_s
            p_s = np.sum((np.abs(hs_new) ** 2) * mult_r[None, ...], axis=axes) - (k_s ** 2)
            scale = np.sqrt(np.maximum(tot_s_ac, 1.0) / np.maximum(p_s, 1e-12))
            hs_new *= scale.reshape((s_in.shape[0],) + (1,) * d)
            hs_new[(slice(None),) + (0,) * d] = k_s
        elif mode == "lov_budget":
            hs_new = hs.copy()
            hs_new[(slice(None),) + (0,) * d] = k_s
            # Enforce sum_{AC} Phi * |hsig|^2 <= e_lov_cap * M^2 using hsig = hs / hat_b_r
            hsig = hs_new / hat_b_r[None, ...]
            p_lov = np.sum((np.abs(hsig) ** 2) * phi_mult_ac[None, ...], axis=axes)
            cap_sig_lov = e_lov_cap * (m_eff ** 2)
            for b in range(s_in.shape[0]):
                if p_lov[b] > cap_sig_lov:
                    lo, hi = 0.0, 1000.0
                    p_b = np.abs(hsig[b]) ** 2
                    for _ in range(14):
                        mid = 0.5 * (lo + hi)
                        sc = 1.0 / (1.0 + mid * phi_r)
                        if float(np.sum(p_b * (sc ** 2) * phi_mult_ac)) > cap_sig_lov:
                            lo = mid
                        else:
                            hi = mid
                    hsig[b] = np.where(ac_mask, hsig[b] / (1.0 + hi * phi_r), hsig[b])
            hs_new = hsig * hat_b_r[None, ...]
            # Rescale AC to match ||S||_2^2 = k_s
            p_s = np.sum((np.abs(hs_new) ** 2) * mult_r[None, ...], axis=axes) - (k_s ** 2)
            scale = np.sqrt(np.maximum(tot_s_ac, 1.0) / np.maximum(p_s, 1e-12))
            hs_new *= scale.reshape((s_in.shape[0],) + (1,) * d)
            hs_new[(slice(None),) + (0,) * d] = k_s
        else:
            raise ValueError(mode)
        return np.fft.irfftn(hs_new, s=g["shape"], axes=axes)

    # RRR loop in S-space
    z = s_cur.copy()
    best_neg_l1 = 1e30
    best_idx = 0
    best_s01 = None
    best_spec_err = 1e30

    for it in range(n_iter):
        x1 = topk_binary_batch(z, k_s)
        x2 = proj_spec(2.0 * x1 - z)
        z = z + beta * (x2 - x1)
        if (it + 1) % 50 == 0 or it == n_iter - 1:
            s01_cand = topk_binary_batch(z, k_s)
            s_spec = proj_spec(s01_cand)
            spec_errs = np.linalg.norm((s_spec - s01_cand).reshape(batch, -1), axis=1) / math.sqrt(k_s)
            # Compute invBoxMap for batch
            hs01 = np.fft.rfftn(s01_cand, axes=axes)
            sig01 = np.fft.irfftn(hs01 / hat_b_r[None, ...], s=g["shape"], axes=axes)
            neg_l1s = np.sum(np.maximum(0.0, -sig01), axis=axes)
            j = int(np.argmin(neg_l1s))
            if float(neg_l1s[j]) < best_neg_l1:
                best_neg_l1 = float(neg_l1s[j])
                best_s01 = s01_cand[j].copy()
                best_spec_err = float(spec_errs[j])

    # Also evaluate continuous s_spec of best_s01
    hs_best = np.fft.rfftn(best_s01)
    sig_best = np.fft.irfftn(hs_best / hat_b_r, s=g["shape"])
    pow_sig = np.abs(hs_best / hat_b_r) ** 2
    pow_s = np.abs(hs_best) ** 2
    e_lov = float(np.sum((pow_sig * g["phi_r"] * g["mult_r"])[ac_mask]) / (m_eff ** 2))
    z_sig_pct = float(np.sum((pow_sig * g["mult_r"])[z_mask]) / np.sum((pow_sig * g["mult_r"])[ac_mask]))
    z_s_pct = float(np.sum((pow_s * g["mult_r"])[z_mask]) / np.sum((pow_s * g["mult_r"])[ac_mask]))

    # Negative lobe spatial anatomy
    neg = sig_best < -1e-6
    neg_cnt = int(np.sum(neg))
    l1_nbr = np.zeros(g["shape"], dtype=np.int32)
    for ax in range(d):
        l1_nbr += np.roll(neg, 1, axis=ax) + np.roll(neg, -1, axis=ax)
    box_sum = neg.astype(np.int32)
    for ax in range(d):
        box_sum = np.roll(box_sum, -1, axis=ax) + box_sum + np.roll(box_sum, 1, axis=ax)
    linf_nbr = box_sum - 1

    # Check how negative lobes correlate with S==1 vs S==0 and box parity!
    # Wait: S(x) = sum_{q in {0,1}^d} sigma(x - q). What is sigma(x) where S(x)==0 vs S(x)==1?
    neg_on_s0 = int(np.sum(neg & (best_s01 < 0.5)))
    neg_on_s1 = int(np.sum(neg & (best_s01 > 0.5)))
    neg_l1_on_s0 = float(np.sum(np.maximum(0.0, -sig_best[best_s01 < 0.5])))
    neg_l1_on_s1 = float(np.sum(np.maximum(0.0, -sig_best[best_s01 > 0.5])))

    # Parity (-1)^(sum x_i) of negative lobes vs positive lobes
    coords = np.indices(g["shape"])
    parity = np.sum(coords, axis=0) % 2
    neg_even_parity_frac = float(np.mean(parity[neg] == 0)) if neg_cnt > 0 else 0.0

    # Check 2D slice concentration of negative lobes (max/min neg_L1 across 7x7 slices of last d-2 coords)
    if d >= 4:
        sl = np.sum(np.maximum(0.0, -sig_best), axis=tuple(range(2, d)))
        slice_cv = float(np.std(sl) / (np.mean(sl) + 1e-12))
    else:
        slice_cv = 0.0

    res = {
        "mode": mode,
        "d": d,
        "M_target": round(m_eff, 4),
        "k_S": k_s,
        "best_spec_rel_err": round(best_spec_err, 5),
        "neg_L1": round(best_neg_l1, 4),
        "Lambda_1": round(2.0 * best_neg_l1 / m_eff, 5),
        "min_sigma": round(float(np.min(sig_best)), 5),
        "max_sigma": round(float(np.max(sig_best)), 5),
        "sum_sig_sq": round(float(np.sum(sig_best ** 2)), 4),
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
        "neg_L1_on_S0_frac": round(neg_l1_on_s0 / max(best_neg_l1, 1e-12), 5),
        "neg_even_parity_frac": round(neg_even_parity_frac, 5),
        "slice_2d_negL1_cv": round(slice_cv, 5),
    }
    return res, sig_best, best_s01


def run_joint_sigma_s_rrr(g: dict, m_target: int, e_lov_cap: float | None = None,
                          batch: int = 16, n_iter: int = 350, beta: float = 0.70,
                          max_ac_ratio: float = 0.72, seed: int = 123,
                          allow_soft_box: bool = True) -> dict:
    """
    Joint (sigma, S) RRR phase retrieval!
    State z = (z_sig, z_s).
    P_real: sigma -> top-M binary (or [0,1] during warm-up if soft, then top-M), S -> clip(S, 0, 1).
    P_spec: exact Fourier projection onto S = B_d sigma, sum(sigma) = M,
            E_Lov <= e_lov_cap (optional), max_{xi!=0}|hat_sig| <= max_ac_ratio * M.
    """
    d = g["d"]
    axes = tuple(range(1, d + 1))
    hat_b_r = g["hat_b_r"]
    b2_r = g["b2_r"]
    phi_r = g["phi_r"]
    mult_r = g["mult_r"]
    ac_mask = np.ones_like(b2_r, dtype=bool)
    ac_mask[(0,) * d] = False
    phi_mult_ac = phi_r * mult_r * ac_mask
    denom = 1.0 + b2_r

    rng = np.random.default_rng(seed)
    z_sig = rng.uniform(0.0, 0.2, size=(batch,) + g["shape"])
    for b in range(batch):
        perm = rng.choice(g["N"], size=m_target, replace=False)
        z_sig[b].ravel()[perm] += 0.8
    z_s = np.fft.irfftn(np.fft.rfftn(z_sig, axes=axes) * hat_b_r[None, ...], s=g["shape"], axes=axes)
    z_s = np.clip(z_s, 0.0, 1.0)

    def proj_spec(sig_in: np.ndarray, s_in: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        hsig = np.fft.rfftn(sig_in, axes=axes)
        hs = np.fft.rfftn(s_in, axes=axes)
        # Exact L2 projection onto S = B_d sigma
        hsig_p = (hsig + np.conj(hat_b_r)[None, ...] * hs) / denom[None, ...]
        # Fix DC = m_target
        hsig_p[(slice(None),) + (0,) * d] = m_target

        # Cap Fourier peak (anti-periodicity / non-baseR5!)
        if max_ac_ratio is not None:
            cap = max_ac_ratio * m_target
            mags = np.abs(hsig_p)
            over = (mags > cap) & ac_mask[None, ...]
            hsig_p = np.where(over, hsig_p * (cap / np.maximum(mags, 1e-12)), hsig_p)

        # Enforce E_Lov <= e_lov_cap via spectral Lagrange scaling on Phi > 0 modes
        if e_lov_cap is not None:
            max_lov_pow = e_lov_cap * (m_target ** 2)
            p_lov = np.sum((np.abs(hsig_p) ** 2) * phi_mult_ac[None, ...], axis=axes)
            for b in range(batch):
                if p_lov[b] > max_lov_pow:
                    lo, hi = 0.0, 1000.0
                    p_b = np.abs(hsig_p[b]) ** 2
                    for _ in range(14):
                        mid = 0.5 * (lo + hi)
                        sc = 1.0 / (1.0 + mid * phi_r)
                        val = float(np.sum(p_b * (sc ** 2) * phi_mult_ac))
                        if val > max_lov_pow:
                            lo = mid
                        else:
                            hi = mid
                    hsig_p[b] = np.where(ac_mask, hsig_p[b] / (1.0 + hi * phi_r), hsig_p[b])

        hs_p = hsig_p * hat_b_r[None, ...]
        return (
            np.fft.irfftn(hsig_p, s=g["shape"], axes=axes),
            np.fft.irfftn(hs_p, s=g["shape"], axes=axes),
        )

    best_score = -1e9
    best_raw = None
    best_raw_edges = 10**9
    best_purified = None
    best_purified_sz = 0
    best_raw_sig_float = None

    for it in range(n_iter):
        # Real-space projection
        if allow_soft_box and it < n_iter // 2:
            # Soft cardinality + [0,1] box during warm-up
            x1_sig = np.clip(z_sig, 0.0, 1.0)
            # Shift slightly to preserve mean M/N
            cur_sum = np.sum(x1_sig, axis=axes, keepdims=True)
            x1_sig = np.clip(x1_sig + (m_target - cur_sum) / g["N"], 0.0, 1.0)
        else:
            x1_sig = topk_binary_batch(z_sig, m_target)
        x1_s = np.clip(z_s, 0.0, 1.0)

        x2_sig, x2_s = proj_spec(2.0 * x1_sig - z_sig, 2.0 * x1_s - z_s)
        z_sig = z_sig + beta * (x2_sig - x1_sig)
        z_s = z_s + beta * (x2_s - x1_s)

        if (it + 1) >= n_iter // 2 and ((it + 1) % 35 == 0 or it == n_iter - 1):
            cand_sig01 = topk_binary_batch(z_sig, m_target)
            for b in range(batch):
                edges, _ = count_edges_and_deg(cand_sig01[b], d)
                sc = m_target - 0.5 * edges
                if sc > best_score:
                    best_score = sc
                    best_raw = cand_sig01[b].astype(np.int32)
                    best_raw_edges = edges
                    best_raw_sig_float = z_sig[b].copy()

    # Purify top candidates from final batch and best_raw_sig_float
    pur_cands = []
    if best_raw_sig_float is not None:
        pur_cands.append(best_raw_sig_float)
    for b in range(min(batch, 4)):
        pur_cands.append(z_sig[b])

    for sc_arr in pur_cands:
        pur, psz = greedy_purify_and_refill(sc_arr, d, m_target, rng)
        if psz > best_purified_sz:
            best_purified_sz = psz
            best_purified = pur

    # Compute spectral stats of best_purified
    p_edges, _ = count_edges_and_deg(best_purified, d)
    assert p_edges == 0
    hs_pur = np.fft.rfftn(best_purified.astype(np.float64))
    ac_mask = np.ones_like(b2_r, dtype=bool)
    ac_mask[(0,) * d] = False
    max_f_over_m = float(np.max(np.abs(hs_pur)[ac_mask])) / best_purified_sz
    e_lov_pur = float(np.sum(((np.abs(hs_pur) ** 2) * phi_r * mult_r)[ac_mask])) / (best_purified_sz ** 2)

    return {
        "d": d,
        "M_target": m_target,
        "best_raw_edges": best_raw_edges,
        "best_purified_size": best_purified_sz,
        "purified_maxF_over_M": round(max_f_over_m, 5),
        "purified_E_Lov": round(e_lov_pur, 5),
        "raw_pts": np.argwhere(best_raw > 0.5).tolist() if best_raw is not None else [],
        "purified_pts": np.argwhere(best_purified > 0.5).tolist() if best_purified is not None else [],
    }


def main():
    t0 = time.time()
    lobe_telemetry = {"ub_ghost_and_lov0": [], "d4_d5_m_sweep": []}
    lb_candidates = {"d6": [], "d7": []}

    print("=== PART A: UB Phase Retrieval Jamming & invBoxMap Anatomy (d=4,5,6,7) ===")
    for d in [4, 5, 6, 7]:
        g = build_grids(d)
        m_th = THETA_C7 ** d
        batch = {4: 32, 5: 20, 6: 10, 7: 4}[d]
        n_iter = {4: 300, 5: 250, 6: 200, 7: 150}[d]
        for mode in ["ghost_fixed", "lov0_free"]:
            res, sig_b, s01_b = run_ub_ghost_s_retrieval(g, m_th, batch=batch, n_iter=n_iter, mode=mode, seed=10 + d)
            # Export detailed d=4 lobe sample coordinates/histogram for @d4-anatomist
            if d == 4:
                neg_idx = np.argwhere(sig_b < -1e-6)
                neg_vals = sig_b[sig_b < -1e-6]
                order = np.argsort(neg_vals)[:30]
                res["worst_30_lobes"] = [
                    {"coord": neg_idx[i].tolist(), "sigma": round(float(neg_vals[i]), 5), "S01": int(s01_b[tuple(neg_idx[i])])}
                    for i in order
                ]
            lobe_telemetry["ub_ghost_and_lov0"].append(res)
            print(f"[UB {mode} d={d} k_S={res['k_S']}] spec_err={res['best_spec_rel_err']:.4f} "
                  f"neg_L1={res['neg_L1']:.2f} Lambda_1={res['Lambda_1']:.4f} min_sig={res['min_sigma']:.4f} "
                  f"l1_clust={res['l1_has_neg_nbr_frac']:.3f} S0_neg_frac={res['neg_on_S0_frac']:.3f}")

    print("\n=== PART B: d=4,5 M-Sweep (alpha_d .. theta^d) Phase Transition ===", flush=True)
    for d, m_list in [(4, [108, 109, 112, 115, 118, 121]), (5, [367, 368, 375, 385, 401])]:
        g = build_grids(d)
        for m_val in m_list:
            # 1) S-space lov0_free retrieval (forces Delta_Lov ~ 0)
            res_s0, _, _ = run_ub_ghost_s_retrieval(g, float(m_val), batch=16, n_iter=250, mode="lov0_free", seed=200 + m_val)
            # 2) S-space lov_budget retrieval (allows E_Lov <= theta^d/M - 1)
            res_sb, _, _ = run_ub_ghost_s_retrieval(g, float(m_val), batch=16, n_iter=250, mode="lov_budget", seed=250 + m_val)
            # 3) Joint (sigma, S) with exact E_Lov <= theta^d/M - 1
            e_cap = max(0.0, (THETA_C7 ** d) / m_val - 1.0)
            res_j = run_joint_sigma_s_rrr(g, m_val, e_lov_cap=e_cap, batch=12, n_iter=250, max_ac_ratio=0.75, seed=300 + m_val)
            row = {
                "d": d,
                "M": m_val,
                "E_Lov_budget": round(e_cap, 5),
                "S_lov0_neg_L1": res_s0["neg_L1"],
                "S_lov0_min_sig": res_s0["min_sigma"],
                "S_lov_budget_neg_L1": res_sb["neg_L1"],
                "S_lov_budget_Lambda1": res_sb["Lambda_1"],
                "S_lov_budget_min_sig": res_sb["min_sigma"],
                "joint_raw_edges": res_j["best_raw_edges"],
                "joint_purified_size": res_j["best_purified_size"],
            }
            lobe_telemetry["d4_d5_m_sweep"].append(row)
            print(f"[SWEEP d={d} M={m_val}] lov0 negL1={row['S_lov0_neg_L1']:.2f} | "
                  f"lovB negL1={row['S_lov_budget_neg_L1']:.2f} min_sig={row['S_lov_budget_min_sig']:.4f} | "
                  f"joint_edges={row['joint_raw_edges']} pur={row['joint_purified_size']}", flush=True)

    print("\n=== PART C: LB Phase-Retrieval Search (d=6,7) -> @brick-forge ===", flush=True)
    g6 = build_grids(6)
    for m_tgt, max_ac, sd in [(1115, 0.70, 501), (1125, 0.72, 502), (1140, 0.68, 503)]:
        e_cap = (THETA_C7 ** 6) / m_tgt - 1.0
        res6 = run_joint_sigma_s_rrr(g6, m_tgt, e_lov_cap=e_cap, batch=10, n_iter=260, max_ac_ratio=max_ac, seed=sd)
        print(f"[LB d=6 M_tgt={m_tgt} maxAC={max_ac}] raw_edges={res6['best_raw_edges']} "
              f"purified={res6['best_purified_size']} maxF/M={res6['purified_maxF_over_M']:.4f}", flush=True)
        lb_candidates["d6"].append(res6)

    g7 = build_grids(7)
    for m_tgt, max_ac, sd in [(3700, 0.70, 601), (3740, 0.72, 602)]:
        e_cap = (THETA_C7 ** 7) / m_tgt - 1.0
        res7 = run_joint_sigma_s_rrr(g7, m_tgt, e_lov_cap=e_cap, batch=4, n_iter=120, max_ac_ratio=max_ac, seed=sd)
        print(f"[LB d=7 M_tgt={m_tgt} maxAC={max_ac}] raw_edges={res7['best_raw_edges']} "
              f"purified={res7['best_purified_size']} maxF/M={res7['purified_maxF_over_M']:.4f}", flush=True)
        lb_candidates["d7"].append(res7)

    lobe_path = HANDOFF_DIR / "phase_c1_lobes.json"
    lobe_path.write_text(json.dumps(lobe_telemetry, indent=2))
    seed_path = HANDOFF_DIR / "phase_c1_seeds.json"
    seed_path.write_text(json.dumps(lb_candidates))
    print(f"Done in {time.time() - t0:.2f}s. Exported {lobe_path} and {seed_path}")


if __name__ == "__main__":
    main()
