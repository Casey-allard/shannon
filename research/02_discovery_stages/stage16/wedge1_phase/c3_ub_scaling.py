"""
Cycle 3 UB-1 Final Analytical & Optimization Probe (phase-engine):
1. Sum-free {+-3}^d cubic-skewness law & exact Fourier triad bound across d = 4..7
   for Ghost_rand, Ghost_n3dm1, D4_115.5, and certified extremizers (108, 367, 1109, 3686).
2. Non-O(d)-moment coupled observables (0-excess on C_5^{2,4} & C_7 witnesses):
   - Lambda_1, lobe_couple_defect, MGF_05
   - D_KL(p_sig || p_S) - d ln 2  ("KL_sig_S")
   - Box-cover entropy deficit H(p_S) - H(p_sig) - d ln 2  ("H_box_def")
   - Gibbs lobe barrier G_lobe = (1/M) sum [ S_+ (exp(max(0,-sig))-1) + |sig*(1-S_+)| ]
   - Cubic non-negativity gap (M - sum sig^3) / M and weighted lobe sum_x sig_- (sig-1)^2 / M
3. Smoothed log-barrier / softplus-annealed Adam + Frank-Wolfe LMO phase optimization
   measuring min_phases(Lambda_1), min_phases(lobeDef), and exponential scaling rates c^d
   across d = 4, 5, 6, 7 on Ghost_rand, Ghost_n3dm1, and D4_115.5 (1,3,3,3).
Exports /home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c3_lobes.json.
"""
import json
import math
import struct
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HANDOFF_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs")
SEEDS_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds")
GPU_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C5 = math.sqrt(5.0)


def read_bin_pack_first(path: Path, d: int) -> np.ndarray:
    data = path.read_bytes()
    n = struct.unpack_from("<i", data, 0)[0]
    assert n >= 1
    l = struct.unpack_from("<i", data, 4)[0]
    ids = np.array(struct.unpack_from(f"<{l}i", data, 8), dtype=np.int64)
    pts = np.empty((l, d), dtype=np.int64)
    for k in range(d - 1, -1, -1):
        pts[:, k] = ids % 7
        ids //= 7
    return pts


def build_grids_n(n: int, d: int) -> dict:
    b1 = np.array([1.0 + np.exp(-2j * np.pi * k / n) for k in range(n)], dtype=np.complex128)
    c = math.cos(math.pi / n)
    phi1 = np.array([
        1.0 if k == 0 else (1.0 + math.cos(2 * math.pi * k / n) / c) / (1.0 + 1.0 / c)
        for k in range(n)
    ], dtype=np.float64)
    ntop_1d = np.array([1 if (k == n // 2 or k == n - n // 2) else 0 for k in range(n)], dtype=np.int32)
    c0_1d = np.array([1 if k == 0 else 0 for k in range(n)], dtype=np.int32)

    hat_b = b1.copy()
    phi = phi1.copy()
    ntop = ntop_1d.copy()
    c0 = c0_1d.copy()
    for _ in range(d - 1):
        hat_b = np.multiply.outer(hat_b, b1)
        phi = np.multiply.outer(phi, phi1)
        ntop = np.add.outer(ntop, ntop_1d)
        c0 = np.add.outer(c0, c0_1d)

    last_len = n // 2 + 1
    hat_b_r = hat_b[..., :last_len].copy()
    phi_r = phi[..., :last_len].copy()
    ntop_r = ntop[..., :last_len].copy()
    c0_r = c0[..., :last_len].copy()
    mult_r = np.ones_like(phi_r, dtype=np.float64)
    mult_r[..., 1:] = 2.0  # n is odd (5 or 7)

    return {
        "n": n,
        "d": d,
        "N": n ** d,
        "shape": (n,) * d,
        "hat_b_r": hat_b_r,
        "b2_r": np.abs(hat_b_r) ** 2,
        "phi_r": phi_r,
        "ntop_r": ntop_r,
        "c0_r": c0_r,
        "mult_r": mult_r,
    }


def make_c5_2_5() -> np.ndarray:
    grid = np.zeros((5, 5), dtype=np.float64)
    for x in range(5):
        grid[x, (2 * x) % 5] = 1.0
    return grid


def make_c5_4_25() -> np.ndarray:
    g2 = make_c5_2_5()
    return np.einsum("ij,kl->ijkl", g2, g2).reshape((5, 5, 5, 5))


def make_s3_real(g3: dict) -> np.ndarray:
    """Exact Stage 15 S_3 witness in Z_7^3: S = 1_{x0 + 2 x1 + 3 x2 != 0}, sig = B_3^{-1} S."""
    idx = np.arange(7)
    s3 = np.ones((7, 7, 7), dtype=np.float64)
    s3[(idx[:, None, None] + 2 * idx[None, :, None] + 3 * idx[None, None, :]) % 7 == 0] = 0.0
    sig3 = np.fft.irfftn(np.fft.rfftn(s3, axes=(0, 1, 2)) / g3["hat_b_r"], s=(7, 7, 7), axes=(0, 1, 2))
    return sig3


def make_ghost_mag_r(g: dict, m_target: float, tail_mode: str = "n3d") -> np.ndarray:
    """
    Construct Delta_Lov = 0 spectral magnitude |hat_sigma(xi)| on Z_7^d:
      - tail_mode == 'n3d': p=(0.70, 0.10^3) + {+-3}^d (n_3 = d)
      - tail_mode == 'n3dm1': p=(0.70, 0.10^3) + {n_3 = d - 1}
    Normalized to exact sum sigma = M and sum sigma^2 = M (sum_ac |hat_sig|^2 = 7^d M - M^2).
    """
    n, d = g["n"], g["d"]
    assert n == 7
    ntop_r, b2_r, mult_r = g["ntop_r"], g["b2_r"], g["mult_r"]
    p_vec = np.array([0.70, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05], dtype=np.float64)
    prob = p_vec.copy()
    for _ in range(d - 1):
        prob = np.multiply.outer(prob, p_vec)
    prob_r = prob[..., :4].copy()

    ac_mask = np.ones_like(ntop_r, dtype=bool)
    ac_mask[(0,) * d] = False
    z_mask = (ntop_r >= 1) & ac_mask
    tail_mask = (ntop_r == d) if tail_mode == "n3d" else ((ntop_r == d - 1) & ac_mask)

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

    g2 = float(np.sum(b2_r[tail_mask] * mult_r[tail_mask]) / np.sum(mult_r[tail_mask]))
    theta = max(0.0, min(1.0, (target_ratio - g2) / (g1 - g2)))

    pow_sig = np.zeros_like(b2_r)
    pow_sig[(0,) * d] = m_target ** 2
    w1_sig = np.where(z_use, w1_s / b2_r, 0.0)
    w1_sig /= np.sum(w1_sig * mult_r)
    pow_sig += (theta * tot_sig_ac) * w1_sig

    w2_sig = np.where(tail_mask, 1.0, 0.0)
    w2_sig /= np.sum(w2_sig * mult_r)
    pow_sig += ((1.0 - theta) * tot_sig_ac) * w2_sig
    return np.sqrt(pow_sig)


def make_115_surrogate_d4() -> tuple[np.ndarray, np.ndarray]:
    orbits = {}
    orb_pts = []
    for pt in product(range(7), repeat=4):
        sig_key = tuple(sorted(min(x, 7 - x) for x in pt))
        if sig_key not in orbits:
            orbits[sig_key] = len(orb_pts)
            orb_pts.append([])
        orb_pts[orbits[sig_key]].append(pt)
    sigs = [None] * len(orb_pts)
    for k, v in orbits.items():
        sigs[v] = k
    m = len(sigs)
    mults = np.array([len(ps) for ps in orb_pts], dtype=np.float64)
    K = np.zeros((m, m), dtype=np.float64)
    for o_xi in range(m):
        xi = orb_pts[o_xi][0]
        for o_z in range(m):
            K[o_xi, o_z] = sum(
                math.cos(2 * math.pi * (sum(xi[i] * z[i] for i in range(4)) % 7) / 7)
                for z in orb_pts[o_z]
            )
    bounds = []
    for o in range(m):
        if sigs[o] == (0, 0, 0, 0):
            bounds.append((1.0, 1.0))
        elif all(c <= 1 for c in sigs[o]):
            bounds.append((0.0, 0.0))
        else:
            bounds.append((0.0, 1.0))
    c_slab = np.array([sum(1.0 for pt in orb_pts[o] if pt[0] in (0, 1)) for o in range(m)])
    A_ub = np.vstack([-K, c_slab[None, :]])
    b_ub = np.concatenate([np.zeros(m), [33.0]])
    res = linprog(-mults, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, res.message
    f_full = np.zeros((7, 7, 7, 7), dtype=np.float64)
    for o in range(m):
        for pt in orb_pts[o]:
            f_full[pt] = res.x[o]
    m_val = float(np.sum(f_full))
    pow_sig = np.maximum(0.0, m_val * np.fft.fftn(f_full).real)
    rng = np.random.default_rng(115)
    ph = np.fft.fftn(rng.standard_normal((7, 7, 7, 7)))
    unit_ph = np.where(np.abs(ph) > 1e-12, ph / np.abs(ph), 1.0 + 0j)
    unit_ph[0, 0, 0, 0] = 1.0 + 0j
    sig_real = np.fft.ifftn(np.sqrt(pow_sig) * unit_ph).real
    return sig_real, f_full


def rand_phases_like(mag_r: np.ndarray, d: int, batch: int, rng: np.random.Generator) -> np.ndarray:
    n = mag_r.shape[0]
    axes = tuple(range(1, d + 1))
    noise = rng.standard_normal((batch,) + (n,) * d)
    ph = np.fft.rfftn(noise, axes=axes)
    unit_ph = np.where(np.abs(ph) > 1e-12, ph / np.abs(ph), 1.0 + 0j)
    unit_ph[(slice(None),) + (0,) * d] = 1.0 + 0j
    return unit_ph


def evaluate_all_observables(name: str, sig: np.ndarray, g: dict, f_auto_override: np.ndarray | None = None) -> dict:
    n, d, N = g["n"], g["d"], g["N"]
    axes = tuple(range(d))
    hat_b_r = g["hat_b_r"]
    phi_r = g["phi_r"]
    ntop_r = g["ntop_r"]
    c0_r = g["c0_r"]
    mult_r = g["mult_r"]
    ac_mask = np.ones_like(phi_r, dtype=bool)
    ac_mask[(0,) * d] = False

    hsig = np.fft.rfftn(sig, axes=axes)
    hs = hsig * hat_b_r
    s_fld = np.fft.irfftn(hs, s=g["shape"], axes=axes)

    m_val = float(np.sum(sig))
    mu = m_val / N
    sum_s = float(np.sum(s_fld))
    pow_sig = np.abs(hsig) ** 2
    pow_s = np.abs(hs) ** 2

    if f_auto_override is not None:
        f_z = f_auto_override
        pow_sig_full = np.maximum(0.0, m_val * np.fft.rfftn(f_z, axes=axes).real)
        pow_s_full = pow_sig_full * g["b2_r"]
        g_s = np.fft.irfftn(pow_s_full / m_val, s=g["shape"], axes=axes)
    else:
        f_z = np.fft.irfftn(pow_sig, s=g["shape"], axes=axes) / m_val
        g_s = np.fft.irfftn(pow_s, s=g["shape"], axes=axes) / m_val

    g_v = float(N) / m_val - 2.0 * (2 ** d) + g_s
    min_gv = float(np.min(g_v))

    # Lobe & non-negativity observables
    sig_neg = np.maximum(0.0, -sig)
    l1_sig = float(np.sum(np.abs(sig)))
    lambda1 = l1_sig / m_val - 1.0
    s_pos = np.clip(s_fld, 0.0, 1.0)
    lobe_def = float((np.sum(np.abs(sig * (1.0 - s_pos))) + np.sum(s_pos * sig_neg)) / m_val)

    # Gibbs lobe barrier: G_lobe := (1/M) sum_x [ S_+(x) * (exp(min(sig_-(x), 6.0)) - 1) + |sig(x) * (1 - S_+(x))| ]
    g_lobe = float((np.sum(s_pos * (np.exp(np.minimum(sig_neg, 6.0)) - 1.0)) + np.sum(np.abs(sig * (1.0 - s_pos)))) / m_val)

    # Coupled KL divergence D_KL(p_sig || p_S) - d ln 2 and box-cover entropy deficit H(p_S) - H(p_sig) - d ln 2
    eps = 1e-12
    p_sig = np.abs(sig) / max(l1_sig, eps)
    s_nonneg = np.maximum(0.0, s_fld)
    p_s = s_nonneg / max(float(np.sum(s_nonneg)), eps)
    nz_sig = p_sig > eps
    # If p_sig has weight where p_S == 0 -> smoothed with eps to keep finite diagnostic
    p_s_safe = np.maximum(p_s, 1e-12)
    kl_sig_s = float(np.sum(p_sig[nz_sig] * np.log(p_sig[nz_sig] / p_s_safe[nz_sig])) - d * math.log(2.0))
    nz_s = p_s > eps
    h_sig = float(-np.sum(p_sig[nz_sig] * np.log(p_sig[nz_sig])))
    h_s = float(-np.sum(p_s[nz_s] * np.log(p_s[nz_s])))
    h_box_def = float(h_s - h_sig - d * math.log(2.0))
    # Note: on any {0,1} independent set, sigma in {0,1} with M ones inside S in {0,1} with 2^d M ones:
    # h_sig = ln M, h_s = ln(2^d M) = ln M + d ln 2 => h_box_def = 0 and kl_sig_s = 0!

    # Cubic non-negativity gap & weighted lobe bound:
    # sum max(0, sig)(sig-1)^2 = sum sig(sig-1)^2 + sum sig_-(sig-1)^2 >= 0
    cubic_sig_def = float(-np.sum(sig * ((sig - 1.0) ** 2)) / m_val)
    cubic_lobe_rhs = float(np.sum(sig_neg * ((sig - 1.0) ** 2)) / m_val)
    sum_sig2_over_m = float(np.sum(sig ** 2) / m_val)
    sum_sig3_over_m = float(np.sum(sig ** 3) / m_val)
    t_cent = sig - mu
    sum_t3_over_m = float(np.sum(t_cent ** 3) / m_val)
    # Exact Fourier triad UB: sum_{xi1+xi2+xi3=0, xi_i != 0} |hsig(xi1)||hsig(xi2)||hsig(xi3)| / N^2
    mag_ac = np.where(ac_mask, np.abs(hsig), 0.0)
    a_ac_real = np.fft.irfftn(mag_ac, s=g["shape"], axes=axes)
    triad_ub_over_m = float(np.sum(a_ac_real ** 3) / m_val)

    # Sum-free decomposition (for n == 7)
    top_d_mask = ntop_r == d
    p_mask = (c0_r > (d // 2)) & ac_mask
    mid_mask = (~top_d_mask) & (~p_mask) & ac_mask
    sig_tail = np.fft.irfftn(np.where(top_d_mask, hsig, 0.0), s=g["shape"], axes=axes)
    sig_p = np.fft.irfftn(np.where(p_mask, hsig, 0.0), s=g["shape"], axes=axes)
    sig_mid = np.fft.irfftn(np.where(mid_mask, hsig, 0.0), s=g["shape"], axes=axes)
    ttt = float(np.sum(sig_tail ** 3) / m_val)
    ptt = float(np.sum(sig_p * (sig_tail ** 2)) / m_val)
    ppt = float(np.sum((sig_p ** 2) * sig_tail) / m_val)
    var_tot = float(np.sum(t_cent ** 2)) + 1e-18
    tail_var_pct = float(np.sum(sig_tail ** 2) / var_tot)
    p_var_pct = float(np.sum(sig_p ** 2) / var_tot)

    # Box MGF at t=0.5
    delta = sum_s / N
    mgf_05 = float(np.mean(np.exp(0.5 * np.clip(s_fld, -5.0, 10.0))) / (1.0 + delta * (math.exp(0.5) - 1.0)))
    e_lov = float(np.sum((pow_sig * phi_r * mult_r)[ac_mask]) / (m_val ** 2))

    return {
        "name": name,
        "n": n,
        "d": d,
        "M": round(m_val, 3),
        "Delta_Lov": round(e_lov - ((THETA_C5 if n == 5 else THETA_C7) ** d / m_val - 1.0), 6),
        "Lambda_1": round(lambda1, 4),
        "lobeDef": round(lobe_def, 4),
        "G_lobe": round(g_lobe, 4),
        "KL_sig_S": round(kl_sig_s, 4),
        "H_box_def": round(h_box_def, 4),
        "MGF_05": round(mgf_05, 5),
        "min_GV": round(min_gv, 4),
        "sum_sig2_over_M": round(sum_sig2_over_m, 4),
        "sum_sig3_over_M": round(sum_sig3_over_m, 4),
        "sum_T3_over_M": round(sum_t3_over_m, 5),
        "triad_UB_over_M": round(triad_ub_over_m, 3),
        "cubic_sig_def": round(cubic_sig_def, 4),
        "cubic_lobe_rhs": round(cubic_lobe_rhs, 4),
        "tail_var_pct": round(tail_var_pct, 4),
        "p_var_pct": round(p_var_pct, 4),
        "TTT_over_M": round(ttt, 12),
        "PTT_over_M": round(ptt, 12),
        "PPT_over_M": round(ppt, 12),
    }


def optimize_phases_barrier_fw(
    mag_r: np.ndarray,
    g: dict,
    target_mode: str,  # "lambda1" or "lobes"
    batch: int,
    n_adam: int,
    n_fw: int,
    seed: int,
) -> dict:
    """
    Smoothed softplus / log-barrier Adam on Fourier phases theta(xi), followed by
    exact Frank-Wolfe LMO + backtracking line search on the unit phase circle |u(xi)| = 1.
    """
    n, d, N = g["n"], g["d"], g["N"]
    axes = tuple(range(1, d + 1))
    hat_b_r = g["hat_b_r"][None, ...]
    mult_r = g["mult_r"][None, ...]
    rng = np.random.default_rng(seed)

    # Exact Hermitian projection helper on k_{d-1} == 0 plane so irfftn preserves 100% Parseval energy
    prefix_axes = tuple(range(1, d)) if d > 1 else ()

    def enforce_hermitian_phases(u_arr: np.ndarray) -> np.ndarray:
        if d <= 1:
            u_arr[..., 0] = 1.0 + 0j
            return u_arr
        u0_real = np.fft.ifftn(u_arr[..., 0], axes=prefix_axes).real
        u0_h = np.fft.fftn(u0_real, axes=prefix_axes)
        n0 = np.abs(u0_h)
        u_arr[..., 0] = np.where(n0 > 1e-18, u0_h / np.maximum(n0, 1e-18), 1.0 + 0j)
        u_arr[(slice(None),) + (0,) * d] = 1.0 + 0j
        return u_arr

    u_r = enforce_hermitian_phases(rand_phases_like(mag_r, d, batch, rng))
    theta = np.angle(u_r)
    m_adam = np.zeros_like(theta)
    v_adam = np.zeros_like(theta)
    beta1, beta2, eps = 0.9, 0.999, 1e-8
    lr_max = 0.25 if d <= 5 else 0.22

    # Enforce real Hermitian self-conjugate safety at DC (and Nyquist unused since n=7 odd)
    mag_b = mag_r[None, ...]
    m_val = float(mag_r[(0,) * d])

    def loss_and_grad_real(sig: np.ndarray, s_fld: np.ndarray, beta_sp: float):
        # Smooth softplus(-sig) approx max(0, -sig)
        # tau = 1/beta_sp; sp(z) = (1/beta) log(1 + exp(beta z))
        z_neg = np.clip(-beta_sp * sig, -40.0, 40.0)
        sig_neg_sp = np.where(-sig > 40.0 / beta_sp, -sig, np.log1p(np.exp(z_neg)) / beta_sp)
        dsig_neg = -1.0 / (1.0 + np.exp(-z_neg))  # d/dsig

        if target_mode == "lambda1":
            # Minimize sum(sig_neg_sp) / M
            l_val = np.sum(sig_neg_sp, axis=axes) / m_val
            g_sig = dsig_neg / m_val
            return l_val, g_sig

        # target_mode == "lobes": minimize smoothed lobeDef
        # Smooth clip(S, 0, 1) with sigmoid(beta_sp * S) * ... or soft clip:
        # Use smooth S_pos = 0.5*(sp(S) - sp(S-1))? Actually: S_pos = S - sp(S-1) + sp(-S)!
        # Check: sp(S) - sp(S-1) approx clip(S, 0, 1) cleanly, derivative = sigmoid(beta S) - sigmoid(beta(S-1))!
        z_s0 = np.clip(beta_sp * s_fld, -40.0, 40.0)
        z_s1 = np.clip(beta_sp * (s_fld - 1.0), -40.0, 40.0)
        sp_s0 = np.where(s_fld > 40.0 / beta_sp, s_fld, np.log1p(np.exp(z_s0)) / beta_sp)
        sp_s1 = np.where(s_fld - 1.0 > 40.0 / beta_sp, s_fld - 1.0, np.log1p(np.exp(z_s1)) / beta_sp)
        s_pos = sp_s0 - sp_s1
        ds_pos = 1.0 / (1.0 + np.exp(-z_s0)) - 1.0 / (1.0 + np.exp(-z_s1))

        # Smooth |sig * (1 - s_pos)| via sqrt((sig*(1-s_pos))^2 + delta^2)
        delta_abs = 1e-4
        prod = sig * (1.0 - s_pos)
        abs_prod = np.sqrt(prod ** 2 + delta_abs ** 2)
        dabs = prod / abs_prod

        term = abs_prod + s_pos * sig_neg_sp
        l_val = np.sum(term, axis=axes) / m_val
        g_sig = (dabs * (1.0 - s_pos) + s_pos * dsig_neg) / m_val
        g_s = (dabs * (-sig) + sig_neg_sp) * ds_pos / m_val
        return l_val, g_sig, g_s

    best_lam1 = np.full(batch, 1e9)
    best_lobe = np.full(batch, 1e9)
    best_sig = None

    for step in range(1, n_adam + 1):
        frac = step / n_adam
        beta_sp = 8.0 * ((200.0 / 8.0) ** frac)  # anneal smoothness 8 -> 200
        lr = lr_max * 0.5 * (1.0 + math.cos(math.pi * frac))

        hsig = mag_b * np.exp(1j * theta)
        sig = np.fft.irfftn(hsig, s=g["shape"], axes=axes)
        if target_mode == "lambda1":
            l_val, g_sig = loss_and_grad_real(sig, None, beta_sp)
            grad_hsig = np.fft.rfftn(g_sig, axes=axes)
        else:
            s_fld = np.fft.irfftn(hsig * hat_b_r, s=g["shape"], axes=axes)
            l_val, g_sig, g_s = loss_and_grad_real(sig, s_fld, beta_sp)
            grad_hsig = np.fft.rfftn(g_sig, axes=axes) + np.fft.rfftn(g_s, axes=axes) * np.conj(hat_b_r)

        # Exact metric check
        exact_lam1 = np.sum(np.abs(sig), axis=axes) / m_val - 1.0
        s_fld_chk = np.fft.irfftn(hsig * hat_b_r, s=g["shape"], axes=axes) if target_mode == "lambda1" else s_fld
        s_clip = np.clip(s_fld_chk, 0.0, 1.0)
        exact_lobe = (
            np.sum(np.abs(sig * (1.0 - s_clip)), axis=axes)
            + np.sum(s_clip * np.maximum(0.0, -sig), axis=axes)
        ) / m_val

        cur_metric = exact_lam1 if target_mode == "lambda1" else exact_lobe
        prev_best = best_lam1 if target_mode == "lambda1" else best_lobe
        better = cur_metric < prev_best
        if np.any(better):
            if best_sig is None:
                best_sig = sig.copy()
                best_u = np.exp(1j * theta).copy()
            else:
                best_sig[better] = sig[better]
                best_u[better] = np.exp(1j * theta[better])
            best_lam1 = np.where(better, exact_lam1, best_lam1)
            best_lobe = np.where(better, exact_lobe, best_lobe)

        # Correct Wirtinger gradient for L(u) = (1/N) Re sum mult * conj(grad_hsig) * mag * exp(i theta)
        # Note: irfftn sums DFT with 1/N factor.
        # dL/dtheta = -(1/N) * mult * mag * Im(conj(grad_hsig) * exp(i theta))?
        # Check: <g_sig, delta_sig>_x = (1/N) sum_xi Re(conj(grad_hsig) * mag * i * exp(i theta) * dtheta)
        #      = -(1/N) sum_xi Im(conj(grad_hsig) * hsig) * dtheta = (1/N) sum_xi Im(grad_hsig * conj(hsig)) * dtheta!
        grad_theta = mult_r * np.imag(grad_hsig * np.conj(hsig)) / N
        grad_theta[(slice(None),) + (0,) * d] = 0.0

        m_adam = beta1 * m_adam + (1.0 - beta1) * grad_theta
        v_adam = beta2 * v_adam + (1.0 - beta2) * (grad_theta ** 2)
        m_hat = m_adam / (1.0 - beta1 ** step)
        v_hat = v_adam / (1.0 - beta2 ** step)
        theta -= lr * m_hat / (np.sqrt(v_hat) + eps)
        u_proj = enforce_hermitian_phases(np.exp(1j * theta))
        theta = np.angle(u_proj)

    # Frank-Wolfe LMO polish on unit circle |u(xi)| = 1 from best_u
    u_fw = enforce_hermitian_phases(best_u.copy())
    beta_fw = 250.0
    for fw_step in range(n_fw):
        hsig = mag_b * u_fw
        sig = np.fft.irfftn(hsig, s=g["shape"], axes=axes)
        if target_mode == "lambda1":
            _, g_sig = loss_and_grad_real(sig, None, beta_fw)
            grad_hsig = np.fft.rfftn(g_sig, axes=axes)
        else:
            s_fld = np.fft.irfftn(hsig * hat_b_r, s=g["shape"], axes=axes)
            _, g_sig, g_s = loss_and_grad_real(sig, s_fld, beta_fw)
            grad_hsig = np.fft.rfftn(g_sig, axes=axes) + np.fft.rfftn(g_s, axes=axes) * np.conj(hat_b_r)

        # LMO minimizing Re(conj(grad_hsig) * mag * v) over |v| <= 1 => v_lmo = -grad_hsig / |grad_hsig|
        g_norm = np.abs(grad_hsig)
        v_lmo = np.where(g_norm > 1e-18, -grad_hsig / np.maximum(g_norm, 1e-18), u_fw)
        v_lmo[(slice(None),) + (0,) * d] = 1.0 + 0j

        # Backtracking along geodesic blend on unit circle
        cur_val = best_lam1 if target_mode == "lambda1" else best_lobe
        gamma = 0.25 * (0.85 ** fw_step)
        for _ in range(5):
            u_try = (1.0 - gamma) * u_fw + gamma * v_lmo
            u_norm = np.abs(u_try)
            u_try = np.where(u_norm > 1e-12, u_try / np.maximum(u_norm, 1e-12), u_fw)
            u_try = enforce_hermitian_phases(u_try)
            hs_try = mag_b * u_try
            sig_try = np.fft.irfftn(hs_try, s=g["shape"], axes=axes)
            lam_try = np.sum(np.abs(sig_try), axis=axes) / m_val - 1.0
            if target_mode == "lambda1":
                s_try = np.fft.irfftn(hs_try * hat_b_r, s=g["shape"], axes=axes)
            else:
                s_try = np.fft.irfftn(hs_try * hat_b_r, s=g["shape"], axes=axes)
            sc_try = np.clip(s_try, 0.0, 1.0)
            lobe_try = (
                np.sum(np.abs(sig_try * (1.0 - sc_try)), axis=axes)
                + np.sum(sc_try * np.maximum(0.0, -sig_try), axis=axes)
            ) / m_val
            val_try = lam_try if target_mode == "lambda1" else lobe_try
            acc = val_try < cur_val
            if np.any(acc):
                u_fw[acc] = u_try[acc]
                best_sig[acc] = sig_try[acc]
                best_lam1 = np.where(acc, lam_try, best_lam1)
                best_lobe = np.where(acc, lobe_try, best_lobe)
                cur_val = np.where(acc, val_try, cur_val)
            gamma *= 0.5

    # Pick overall best member in batch
    idx = int(np.argmin(best_lam1 if target_mode == "lambda1" else best_lobe))
    obs = evaluate_all_observables(f"opt_{target_mode}_d{d}", best_sig[idx], g)
    return {
        "best_idx": idx,
        "batch": batch,
        "min_Lambda1": round(float(np.min(best_lam1)), 4),
        "med_Lambda1": round(float(np.median(best_lam1)), 4),
        "min_lobeDef": round(float(np.min(best_lobe)), 4),
        "med_lobeDef": round(float(np.median(best_lobe)), 4),
        "best_obs": obs,
    }


def fit_exp_rate(ds: list[int], vals: list[float]) -> dict:
    # Fit log(val) = alpha * d + beta => base = exp(alpha)
    xs = np.array(ds, dtype=np.float64)
    ys = np.log(np.maximum(np.array(vals, dtype=np.float64), 1e-12))
    slope, intercept = np.polyfit(xs, ys, 1)
    return {
        "base": round(float(math.exp(slope)), 4),
        "prefactor": round(float(math.exp(intercept)), 4),
        "vals": [round(float(v), 4) for v in vals],
    }


def main():
    t0 = time.time()
    print("=== CYCLE 3 UB-1: SUM-FREE CUBIC LAW + COUPLED OBSERVABLES + SCALING LAWS ===", flush=True)

    g5_2 = build_grids_n(5, 2)
    g5_4 = build_grids_n(5, 4)
    g7 = {d: build_grids_n(7, d) for d in (3, 4, 5, 6, 7)}

    # 1. Baseline witnesses + adversaries
    baselines = []
    baselines.append(evaluate_all_observables("C5^2 (5)", make_c5_2_5(), g5_2))
    baselines.append(evaluate_all_observables("C5^4 (25)", make_c5_4_25(), g5_4))

    for d, fname, label in [
        (4, SEEDS_DIR / "seed_d4_108.txt", "C7^4_seed108"),
        (5, SEEDS_DIR / "seed_d5_367.txt", "C7^5_seed367"),
        (6, SEEDS_DIR / "seed_d6_1109.txt", "C7^6_seed1109"),
        (7, SEEDS_DIR / "seed_d7_3686.txt", "C7^7_seed3686"),
    ]:
        pts = np.loadtxt(fname, dtype=np.int64)
        grid = np.zeros(g7[d]["shape"], dtype=np.float64)
        grid[tuple(pts.T)] = 1.0
        baselines.append(evaluate_all_observables(label, grid, g7[d]))

    # Non-baseR5 GPU sets
    pts_1107 = read_bin_pack_first(GPU_DIR / "c1_out_d6_best.bin", 6)
    grid_1107 = np.zeros(g7[6]["shape"], dtype=np.float64)
    grid_1107[tuple(pts_1107.T)] = 1.0
    baselines.append(evaluate_all_observables("C7^6_gpu1107", grid_1107, g7[6]))

    pts_3670 = read_bin_pack_first(GPU_DIR / "c1_out_d7_best.bin", 7)
    grid_3670 = np.zeros(g7[7]["shape"], dtype=np.float64)
    grid_3670[tuple(pts_3670.T)] = 1.0
    baselines.append(evaluate_all_observables("C7^7_gpu3670", grid_3670, g7[7]))

    # S_3 in C_7^3 and S_3^{otimes 2} in C_7^6
    sig_s3 = make_s3_real(g7[3])
    baselines.append(evaluate_all_observables("S3_d3 (36.75)", sig_s3, g7[3]))
    sig_s3_sq = np.multiply.outer(sig_s3, sig_s3)
    baselines.append(evaluate_all_observables("S3^2_d6 (1350.56)", sig_s3_sq, g7[6]))

    # Bernoulli((theta/7)^d)
    for d in (4, 5, 6):
        rng_b = np.random.default_rng(800 + d)
        p_b = (THETA_C7 / 7.0) ** d
        sig_b = (rng_b.random(g7[d]["shape"]) < p_b).astype(np.float64)
        baselines.append(evaluate_all_observables(f"Bernoulli_d{d}", sig_b, g7[d]))

    # D4_115.5 (1,3,3,3)
    sig_115, f_115 = make_115_surrogate_d4()
    baselines.append(evaluate_all_observables("D4_115.5_rand", sig_115, g7[4], f_auto_override=f_115))

    # Ghost random realizations (d = 4..7)
    ghost_mags_n3d = {}
    ghost_mags_n3dm1 = {}
    for d in (4, 5, 6, 7):
        mag_r = make_ghost_mag_r(g7[d], THETA_C7 ** d, tail_mode="n3d")
        ghost_mags_n3d[d] = mag_r
        rng_g = np.random.default_rng(900 + d)
        u_r = rand_phases_like(mag_r, d, 1, rng_g)[0]
        sig_g = np.fft.irfftn(mag_r * u_r, s=g7[d]["shape"], axes=tuple(range(d)))
        baselines.append(evaluate_all_observables(f"Ghost_rand_d{d}", sig_g, g7[d]))

        mag_m1 = make_ghost_mag_r(g7[d], THETA_C7 ** d, tail_mode="n3dm1")
        ghost_mags_n3dm1[d] = mag_m1
        u_m1 = rand_phases_like(mag_m1, d, 1, rng_g)[0]
        sig_m1 = np.fft.irfftn(mag_m1 * u_m1, s=g7[d]["shape"], axes=tuple(range(d)))
        baselines.append(evaluate_all_observables(f"Ghost_n3dm1_d{d}", sig_m1, g7[d]))

    print("\n--- Baseline Observable Table ---", flush=True)
    hdr = f"{'Name':<18} {'Lam1':>7} {'lobeDef':>8} {'G_lobe':>8} {'KL_S':>7} {'H_box':>7} {'MGF05':>8} {'triadUB':>8} {'TTT':>9} {'PTT':>9}"
    print(hdr, flush=True)
    for b in baselines:
        print(
            f"{b['name']:<18} {b['Lambda_1']:>7.4f} {b['lobeDef']:>8.4f} {b['G_lobe']:>8.4f} "
            f"{b['KL_sig_S']:>7.3f} {b['H_box_def']:>7.3f} {b['MGF_05']:>8.4f} "
            f"{b['triad_UB_over_M']:>8.3f} {b['TTT_over_M']:>9.2e} {b['PTT_over_M']:>9.2e}",
            flush=True,
        )

    # 2. Smoothed log-barrier Adam + Frank-Wolfe Phase Scaling Sweeps (d=4..7)
    cfgs = {
        4: (8, 160, 35),
        5: (6, 130, 30),
        6: (4, 100, 25),
        7: (3, 70, 15),
    }

    scaling_results = {"Ghost_rand": {}, "Ghost_n3dm1": {}, "D4_115.5": {}}
    for d in (4, 5, 6, 7):
        batch, n_adam, n_fw = cfgs[d]
        t_s = time.time()
        r_g_lam = optimize_phases_barrier_fw(ghost_mags_n3d[d], g7[d], "lambda1", batch, n_adam, n_fw, seed=100 + d)
        r_g_lob = optimize_phases_barrier_fw(ghost_mags_n3d[d], g7[d], "lobes", batch, n_adam, n_fw, seed=200 + d)
        r_m1_lam = optimize_phases_barrier_fw(ghost_mags_n3dm1[d], g7[d], "lambda1", batch, n_adam, n_fw, seed=300 + d)
        r_m1_lob = optimize_phases_barrier_fw(ghost_mags_n3dm1[d], g7[d], "lobes", batch, n_adam, n_fw, seed=400 + d)
        scaling_results["Ghost_rand"][str(d)] = {"opt_lambda1": r_g_lam, "opt_lobes": r_g_lob}
        scaling_results["Ghost_n3dm1"][str(d)] = {"opt_lambda1": r_m1_lam, "opt_lobes": r_m1_lob}
        print(
            f"[d={d}, {time.time()-t_s:.1f}s] Ghost_rand: min_Lam1={r_g_lam['min_Lambda1']:.4f}, "
            f"min_lobeDef={r_g_lob['min_lobeDef']:.4f} | "
            f"Ghost_n3dm1: min_Lam1={r_m1_lam['min_Lambda1']:.4f}, min_lobeDef={r_m1_lob['min_lobeDef']:.4f}",
            flush=True,
        )

    # Also optimize phases for D4_115.5 (1,3,3,3) and S3^2_d6!
    mag_115_r = np.sqrt(np.maximum(0.0, float(np.sum(f_115)) * np.fft.rfftn(f_115, axes=tuple(range(4))).real))
    r_115_lam = optimize_phases_barrier_fw(mag_115_r, g7[4], "lambda1", 8, 180, 40, seed=515)
    r_115_lob = optimize_phases_barrier_fw(mag_115_r, g7[4], "lobes", 8, 180, 40, seed=615)
    scaling_results["D4_115.5"] = {"opt_lambda1": r_115_lam, "opt_lobes": r_115_lob}
    print(
        f"[D4_115.5 (1,3,3,3)] min_Lam1={r_115_lam['min_Lambda1']:.4f}, min_lobeDef={r_115_lob['min_lobeDef']:.4f}",
        flush=True,
    )

    # Also optimize phases for S3_d3 and S3^2_d6 spectral magnitudes to test phase-torus freedom!
    mag_s3_r = np.abs(np.fft.rfftn(sig_s3, axes=(0, 1, 2)))
    r_s3_lam = optimize_phases_barrier_fw(mag_s3_r, g7[3], "lambda1", 8, 160, 35, seed=715)
    r_s3_lob = optimize_phases_barrier_fw(mag_s3_r, g7[3], "lobes", 8, 160, 35, seed=815)
    mag_s3sq_r = np.abs(np.fft.rfftn(sig_s3_sq, axes=tuple(range(6))))
    r_s3sq_lam = optimize_phases_barrier_fw(mag_s3sq_r, g7[6], "lambda1", 4, 90, 20, seed=716)
    r_s3sq_lob = optimize_phases_barrier_fw(mag_s3sq_r, g7[6], "lobes", 4, 90, 20, seed=816)
    scaling_results["S3_d3"] = {"opt_lambda1": r_s3_lam, "opt_lobes": r_s3_lob}
    scaling_results["S3^2_d6"] = {"opt_lambda1": r_s3sq_lam, "opt_lobes": r_s3sq_lob}
    print(
        f"[S3_d3] min_Lam1={r_s3_lam['min_Lambda1']:.4f}, min_lobeDef={r_s3_lob['min_lobeDef']:.4f} | "
        f"[S3^2_d6] min_Lam1={r_s3sq_lam['min_Lambda1']:.4f}, min_lobeDef={r_s3sq_lob['min_lobeDef']:.4f}",
        flush=True,
    )

    # Fit exponential growth slopes across d=4..7
    ds = [4, 5, 6, 7]
    fits = {
        "Ghost_rand_min_Lam1": fit_exp_rate(ds, [scaling_results["Ghost_rand"][str(d)]["opt_lambda1"]["min_Lambda1"] for d in ds]),
        "Ghost_rand_min_lobeDef": fit_exp_rate(ds, [scaling_results["Ghost_rand"][str(d)]["opt_lobes"]["min_lobeDef"] for d in ds]),
        "Ghost_n3dm1_min_Lam1": fit_exp_rate(ds, [scaling_results["Ghost_n3dm1"][str(d)]["opt_lambda1"]["min_Lambda1"] for d in ds]),
        "Ghost_n3dm1_min_lobeDef": fit_exp_rate(ds, [scaling_results["Ghost_n3dm1"][str(d)]["opt_lobes"]["min_lobeDef"] for d in ds]),
    }
    print("\n--- Exponential Scaling Fits (d=4..7) ---", flush=True)
    for k, v in fits.items():
        print(f"  {k:<26}: {v['prefactor']} * ({v['base']})^d  vals={v['vals']}", flush=True)

    out = {
        "elapsed_s": round(time.time() - t0, 2),
        "sqrt_7_over_theta": round(math.sqrt(7.0 / THETA_C7), 5),
        "baselines": baselines,
        "phase_opt_scaling": scaling_results,
        "exp_fits": fits,
    }
    out_path = HANDOFF_DIR / "phase_c3_lobes.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nExported {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
