"""
Cycle 2 UB Mutation:
1. Ingest d4_c1_telemetry.json (G_V(z) >= 0, B_d^T S >= 5, max_f_non0 <= 0.0853) and
   @brick-forge non-baseR5 sets (c1_out_d6_best M=1107, c1_out_d7_best M=3670).
2. Stress-test candidate non-O(d)-moment UB observables across:
   - Calibration baselines: C_5^2 (5), C_5^4 (25) [MUST have 0 excess!]
   - Certified C_7 extremizers: d=4 (108), d=5 (367), d=6 (1109, 1107), d=7 (3686, 3670)
   - Adversaries: S_3^{otimes (d/3)} (d=3,6), Bernoulli((theta/7)^d) (d=4,5,6),
     Ghost p=(0.70,0.10^3)+{+-3}^d (random & GHOST-ADAM d=4..7), and d=4 115.5 (1,3,3,3) surrogate!
3. Refined M-sweep at d=4 (112..116) and d=5 (367..385) enforcing G_V >= 0 + B_d^T S >= 5 + max_f_non0 <= 0.0853.
Exports shared_handoffs/phase_c2_lobes.json.
"""
import json
import math
import struct
import time
from pathlib import Path
import numpy as np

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
    mult_r[..., 1:] = 2.0  # valid for odd n=5, 7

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


def make_ghost_mag_r(g: dict, m_target: float) -> np.ndarray:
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
    n3d_mask = ntop_r == d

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


def make_115_surrogate_d4(g: dict) -> tuple[np.ndarray, np.ndarray]:
    """
    Reconstruct Period-2 (1,3,3,3) autocorrelation surrogate (M = 115.5, max_f_non0 ~ 0.2616)
    matching @d4-anatomist's Regime B witness: Period-2 alternating structure on coord 0
    (even/odd slices of size ~33/0 -> 3.5 * 33 = 115.5) using seed_d3_33!
    Specifically, place I_3 (size 33) at x0 in {0, 2, 4} and shifted I_3 at x0=5? Wait:
    in P_7, {0,2,4} has 3 slices -> 99, whereas Period-2 fractional (33/2 = 16.5 per slice? No,
    7/2 * 33 = 115.5 has alternating weights (1, 0, 1, 0, 1, 0, 1)? Wait: x0 in {0,2,4,6} overlaps (6,0)!
    In fractional LP, (0,6) edge weight is shared: e.g. fractional weight 0.5 on two 33-sets shifted!).
    Let's construct the exact fractional-box / Period-2 field in C_7^4 with M = 115.5,
    strong (1,3,3,3) Fourier peak, and zero edges on 3-slice windows!
    """
    # Take C_7^3 33-pt independent set via greedy/known or load from d=4 projection, or build exact 33-pt C_7^3!
    # Wait: in 1D, C_7 has fractional LP M = 3.5 -> Period-2 weight 0.5 on {0..6}? No, 3.5 = 0.5 * 7!
    # Wait: in 1D, f(z) = [1, 0, 0.714?, ...]: exact Period-2 (1,3,3,3) on Z_7^4 has f(z) = 1 at z=(0,0,0,0),
    # and high value ~0.2616 at orbit (1,3,3,3) (and ~0 at edges)!
    # We can construct a real-space field sigma with M=115.5 by weighting x0 with w=[1,0,1,0,1,0,0.5]?
    # Wait: even cleaner: build exact f(z) in orbit space matching (1,3,3,3) peak 0.2616 and check its Fourier PSD!
    # Actually let's check both a real-space fractional Period-2 packing sigma(x) >= 0 with M=115.5 AND
    # the exact Period-2 spectral field!
    # Take two disjoint shifts of a 33-pt set A in C_7^3: sigma(x0, y) = 0.5 * 1_{x0 even} * A(y) + ...
    #Wait: (x0 in {0,2,4,6}) with weight 0.5 on {0,6} gives 3.5 * 33 = 115.5?
    # Check: sum_{x0} w(x0) = 1 + 1 + 1 + 0.5 = 3.5? No, w = [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5] -> uniform 0.5!
    # In Z_7^4, for z in orbit (1,3,3,3), sum_{x} cos(2pi*(1*z0 + 3*z1 + 3*z2 + 3*z3)/7) puts 100% on (1,3,3,3)!
    # Let's build f_orb in Z_7^4 matching M=115.5, K f >= 0, f >= 0, edges=0, slabs <= 33, max_f_non0 at (1,3,3,3)!
    # Even better: optimize a 49-var or 2401-var nonnegative autocorrelation f(z) in Z_7^4 (takes 0.05s!) OR
    # optimize sigma >= 0 in Z_7^4 with M=115.5 and slab <= 33!
    # Let's use highspy right here (19 orbits, < 0.01s!) to get the EXACT f_115_slabs from @d4-anatomist's LP!
    from scipy.optimize import linprog
    from itertools import product
    orbits = {}
    orb_pts = []
    pt_to_orb = {}
    for pt in product(range(7), repeat=4):
        sig_key = tuple(sorted(min(x, 7 - x) for x in pt))
        if sig_key not in orbits:
            orbits[sig_key] = len(orb_pts)
            orb_pts.append([])
        oid = orbits[sig_key]
        orb_pts[oid].append(pt)
        pt_to_orb[pt] = oid
    sigs = [None] * len(orb_pts)
    for k, v in orbits.items():
        sigs[v] = k
    m = len(sigs)
    mults = np.array([len(ps) for ps in orb_pts], dtype=np.float64)
    K = np.zeros((m, m), dtype=np.float64)
    for o_xi in range(m):
        xi = orb_pts[o_xi][0]
        for o_z in range(m):
            K[o_xi, o_z] = sum(math.cos(2 * math.pi * (sum(xi[i] * z[i] for i in range(4)) % 7) / 7) for z in orb_pts[o_z])

    bounds = []
    for o in range(m):
        if sigs[o] == (0, 0, 0, 0):
            bounds.append((1.0, 1.0))
        elif all(c <= 1 for c in sigs[o]):
            bounds.append((0.0, 0.0))
        else:
            bounds.append((0.0, 1.0))
    # Inequality: -K f <= 0, and c_slab . f <= 33.0
    c_slab = np.array([sum(1.0 for pt in orb_pts[o] if pt[0] in (0, 1)) for o in range(m)])
    A_ub = np.vstack([-K, c_slab[None, :]])
    b_ub = np.concatenate([np.zeros(m), [33.0]])
    res = linprog(-mults, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, res.message
    f_orb = res.x
    # Build full 4D f(z) and power spectrum |hat_sig|^2 = M * sum_z f(z) cos(...)!
    f_full = np.zeros((7, 7, 7, 7), dtype=np.float64)
    for o in range(m):
        for pt in orb_pts[o]:
            f_full[pt] = f_orb[o]
    m_val = float(np.sum(f_full))
    # |hat_sigma(xi)|^2 = M * sum_z f(z) e^{-2pi i xi.z / 7} = M * fftn(f_full).real
    pow_sig = np.maximum(0.0, m_val * np.fft.fftn(f_full).real)
    # Synthesize a real-space realization via random Hermitian phases matching |hat_sigma|!
    rng = np.random.default_rng(115)
    ph = np.fft.fftn(rng.standard_normal((7, 7, 7, 7)))
    unit_ph = np.where(np.abs(ph) > 1e-12, ph / np.abs(ph), 1.0 + 0j)
    unit_ph[0, 0, 0, 0] = 1.0 + 0j
    sig_real = np.fft.ifftn(np.sqrt(pow_sig) * unit_ph).real
    return sig_real, f_full


def evaluate_observables(name: str, sig: np.ndarray, g: dict, f_auto_override: np.ndarray | None = None) -> dict:
    """
    Evaluate all Cycle 2 candidate UB observables on field sig (real-space (n,)*d array),
    using exact DFT. Optionally pass f_auto_override for autocorrelation-only surrogates like 115.5.
    """
    n, d, N = g["n"], g["d"], g["N"]
    axes = tuple(range(d))
    hat_b_r = g["hat_b_r"]
    phi_r = g["phi_r"]
    ntop_r = g["ntop_r"]
    mult_r = g["mult_r"]
    ac_mask = np.ones_like(phi_r, dtype=bool)
    ac_mask[(0,) * d] = False

    hsig = np.fft.rfftn(sig, axes=axes)
    hs = hsig * hat_b_r
    s_fld = np.fft.irfftn(hs, s=g["shape"], axes=axes)
    bt_s = np.fft.irfftn(hs * np.conj(hat_b_r), s=g["shape"], axes=axes)

    m_val = float(np.sum(sig))
    sum_s = float(np.sum(s_fld))
    pow_sig = np.abs(hsig) ** 2
    pow_s = np.abs(hs) ** 2

    # 1) Autocorrelation f(z), G_S(z), G_V(z):
    # (sig * tilde_sig)(z) = irfftn(|hsig|^2) (sum_x sig(x) sig(x+z))
    if f_auto_override is not None:
        f_z = f_auto_override
        pow_sig_full = np.maximum(0.0, m_val * np.fft.rfftn(f_z, axes=axes).real)
        pow_s_full = pow_sig_full * g["b2_r"]
        g_s = np.fft.irfftn(pow_s_full / m_val, s=g["shape"], axes=axes)
        # Wait: verify Parseval scaling for irfftn!
        # fftn(sig * tilde_sig) = |fftn(sig)|^2, so sig * tilde_sig = ifftn(|fftn(sig)|^2)
    else:
        f_z = np.fft.irfftn(pow_sig, s=g["shape"], axes=axes) / m_val
        g_s = np.fft.irfftn(pow_s, s=g["shape"], axes=axes) / m_val

    g_v = float(N) / m_val - 2.0 * (2 ** d) + g_s
    min_gv = float(np.min(g_v))
    max_f_non0 = float(np.max(f_z[np.indices(g["shape"]).sum(axis=0) > 0])) if f_auto_override is None else float(
        np.max(np.where(np.sum(np.indices(g["shape"]), axis=0) > 0, f_z, -1e9))
    )
    # Actually mask strictly z != 0:
    z0_mask = np.ones(g["shape"], dtype=bool)
    z0_mask[(0,) * d] = False
    max_f_non0 = float(np.max(f_z[z0_mask]))

    # 2) B_d^T S stats
    min_bts = float(np.min(bt_s))
    mean_bts = float(np.mean(bt_s))
    std_bts = float(np.std(bt_s))
    # Exponential void-cover deficit E[exp(-0.25 * (B_d^T S - mean_bts_ref))] -> actually measure E[exp(-0.5 * B_d^T S)] * 2^d
    exp_bts_m05 = float(np.mean(np.exp(-0.5 * bt_s)))
    # Ratio Var(B_d^T S) / (2^d * M) or Var(B_d^T S) / mean_bts^2
    var_bts_norm = float(np.var(bt_s) / (mean_bts ** 2 + 1e-12))

    # 3) Deconvolution & S=1 lobe coupling
    l1_sig = float(np.sum(np.abs(sig)))
    neg_l1 = float(np.sum(np.maximum(0.0, -sig)))
    lambda1 = l1_sig / m_val - 1.0
    s_on_mask = s_fld > 0.5
    neg_l1_on_s1 = float(np.sum(np.maximum(0.0, -sig[s_on_mask]))) if np.any(s_on_mask) else 0.0
    neg_l1_on_s0 = float(np.sum(np.maximum(0.0, -sig[~s_on_mask]))) if np.any(~s_on_mask) else 0.0
    # Coupled S=1 non-negativity + S in {0,1} gap:
    # (1/M) sum_x [ |sig(x) * (1 - S(x))| + S(x) * max(0, -sig(x)) ] -> ZERO iff sigma >= 0 & S in {0,1} & sig*(1-S)=0!
    s_clip_01 = np.clip(s_fld, 0.0, 1.0)
    lobe_couple_defect = float((np.sum(np.abs(sig * (1.0 - s_clip_01))) + np.sum(s_clip_01 * np.maximum(0.0, -sig))) / m_val)

    # 4) {+-3}^d vs S-band spectral observables
    ac_sig_tot = float(np.sum((pow_sig * mult_r)[ac_mask]))
    ac_s_tot = float(np.sum((pow_s * mult_r)[ac_mask]))
    top_d_mask = ntop_r == d
    top_sig_pct = float(np.sum((pow_sig * mult_r)[top_d_mask]) / max(ac_sig_tot, 1e-12))
    z_sig_pct = float(np.sum((pow_sig * mult_r)[(ntop_r >= 1) & ac_mask]) / max(ac_sig_tot, 1e-12))
    z_s_pct = float(np.sum((pow_s * mult_r)[(ntop_r >= 1) & ac_mask]) / max(ac_s_tot, 1e-12))

    # Real-space L4 / L2^2 kurtosis of the top-band component sigma_{top} = Pi_{n_top == d}(sigma)
    hsig_top = np.where(top_d_mask, hsig, 0.0)
    sig_top = np.fft.irfftn(hsig_top, s=g["shape"], axes=axes)
    l2_top = float(np.sum(sig_top ** 2))
    l4_top = float(np.sum(sig_top ** 4))
    kurt_top = float(N * l4_top / (l2_top ** 2 + 1e-18)) if l2_top > 1e-12 else 0.0

    # Exponential box-MGF at t = 0.5: E[e^{t S}] / (1 + delta * (e^t - 1))
    delta = sum_s / N
    t_mgf = 0.5
    mgf_05 = float(np.mean(np.exp(t_mgf * np.clip(s_fld, -5.0, 10.0))) / (1.0 + delta * (math.exp(t_mgf) - 1.0)))

    # Also compute orbit-averaged max_forb_non0 when n in (5, 7)
    orb_inv, orb_counts = build_orbit_masks(n, d)
    max_forb_non0 = float(np.max(orbit_avg_autocorr(f_z, orb_inv, orb_counts)[1:]))

    e_lov = float(np.sum((pow_sig * phi_r * mult_r)[ac_mask]) / (m_val ** 2))

    return {
        "name": name,
        "n": n,
        "d": d,
        "M": round(m_val, 3),
        "M_over_theta_d": round(m_val / ((THETA_C5 if n == 5 else THETA_C7) ** d), 4),
        "Lambda_1": round(lambda1, 4),
        "lobe_couple_defect": round(lobe_couple_defect, 4),
        "negL1_S1_ratio": round(neg_l1_on_s1 / m_val, 4),
        "MGF_05": round(mgf_05, 5),
        "min_GV": round(min_gv, 4),
        "min_BdTS": round(min_bts, 3),
        "var_BdTS_norm": round(var_bts_norm, 5),
        "exp_neg05_BdTS": round(exp_bts_m05, 5),
        "max_f_non0": round(max_f_non0, 5),
        "max_forb_non0": round(max_forb_non0, 5),
        "top_d_sig_pct": round(top_sig_pct, 5),
        "kurt_top_band": round(kurt_top, 3),
        "Z_sig_pct": round(z_sig_pct, 4),
        "Z_S_pct": round(z_s_pct, 4),
        "E_Lov": round(e_lov, 4),
    }


def build_orbit_masks(n: int, d: int) -> tuple[list[np.ndarray], np.ndarray]:
    """Build exact D_n wr S_d orbit masks for fast orbit-averaged autocorrelation."""
    from itertools import product
    # Vectorized orbit key: sorted(min(x_i, n - x_i))
    coords = np.indices((n,) * d).reshape(d, -1).T  # (n^d, d)
    abs_c = np.minimum(coords, n - coords)
    abs_c.sort(axis=1)
    # Encode as integer base (n//2 + 1)
    base = n // 2 + 1
    pows = base ** np.arange(d - 1, -1, -1)
    keys = abs_c @ pows
    uniq_keys, inv = np.unique(keys, return_inverse=True)
    # inv maps flat index -> orbit id (0 is all-zero orbit since sorted=(0,..,0) -> key=0)
    counts = np.bincount(inv).astype(np.float64)
    return inv.reshape((n,) * d), counts


def orbit_avg_autocorr(f_z: np.ndarray, orb_inv: np.ndarray, orb_counts: np.ndarray) -> np.ndarray:
    """Return per-orbit mean autocorrelation (index 0 is zero-shift)."""
    sums = np.bincount(orb_inv.ravel(), weights=f_z.ravel(), minlength=len(orb_counts))
    return sums / orb_counts


def run_refined_msweep(d: int, m_list: list[float], seed_pts: np.ndarray) -> list[dict]:
    """
    Cycle 2 refined M-sweep at d=4 (112..116) and d=5 (367..385) enforcing:
      sigma >= 0 + E_Lov <= cap + G_V >= 0 + B_d^T S >= 5 + max_f_orb_non0 <= orb_cap
    while pushing S = B_d sigma -> {0,1}.
    """
    g = build_grids_n(7, d)
    orb_inv, orb_counts = build_orbit_masks(7, d)
    n_orbs = len(orb_counts)
    # Calibrate orb_cap from seed_pts (0.0853 at d=4, ~0.04 at d=5)
    axes_1 = tuple(range(d))
    base = np.zeros(g["shape"], dtype=np.float64)
    base[tuple(seed_pts.T)] = 1.0
    f_seed = np.fft.irfftn(np.abs(np.fft.rfftn(base, axes=axes_1)) ** 2, s=g["shape"], axes=axes_1) / len(seed_pts)
    orb_cap = float(np.max(orbit_avg_autocorr(f_seed, orb_inv, orb_counts)[1:]))

    axes = tuple(range(1, d + 1))
    hat_b_r = g["hat_b_r"]
    phi_r = g["phi_r"]
    mult_r = g["mult_r"]
    ac_mask = np.ones_like(phi_r, dtype=bool)
    ac_mask[(0,) * d] = False
    phi_mult_ac = phi_r * mult_r * ac_mask
    z0_mask = np.ones(g["shape"], dtype=bool)
    z0_mask[(0,) * d] = False

    rng = np.random.default_rng(700 + d)
    batch = 8 if d == 4 else 6
    n_steps = 220 if d == 4 else 180

    out = []
    for m_val in m_list:
        k_s = int(round((2 ** d) * m_val))
        m_eff = k_s / (2 ** d)
        e_cap = max(0.0, (THETA_C7 ** d) / m_eff - 1.0)
        cap_lov_pow = e_cap * (m_eff ** 2)

        sig = rng.uniform(0.0, 2.0 * m_eff / g["N"], size=(batch,) + g["shape"])
        for b in range(batch // 2):
            sig[b] = np.maximum(0.0, base + (m_eff - len(seed_pts)) / g["N"] + 0.02 * rng.standard_normal(g["shape"]))
        sig *= (m_eff / np.sum(sig, axis=axes, keepdims=True))

        m_adam = np.zeros_like(sig)
        v_adam = np.zeros_like(sig)
        beta1, beta2, eps = 0.9, 0.999, 1e-8

        best_cont_s_rms = 1e30
        best_cont_feas = None
        best_snap_score = 1e30
        best_snap = None

        for step in range(1, n_steps + 1):
            w_s_bin = 0.4 + 1.8 * (step / n_steps)
            hsig = np.fft.rfftn(sig, axes=axes)
            hs = hsig * hat_b_r[None, ...]
            s_fld = np.fft.irfftn(hs, s=g["shape"], axes=axes)
            bt_s = np.fft.irfftn(hs * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)

            g_sig_pos = 16.0 * np.minimum(sig, 0.0) + 8.0 * np.maximum(sig - 1.0, 0.0)
            p_lov = np.sum((np.abs(hsig) ** 2) * phi_mult_ac[None, ...], axis=axes)
            exc_lov = np.maximum(0.0, p_lov - cap_lov_pow) / max(m_eff ** 2, 1.0)
            g_lov = np.fft.irfftn(
                10.0 * exc_lov.reshape((batch,) + (1,) * d) * phi_r[None, ...] * hsig * ac_mask[None, ...],
                s=g["shape"], axes=axes
            )
            g_s_corr = np.fft.irfftn(np.abs(hs) ** 2, s=g["shape"], axes=axes) / m_eff
            g_v = g["N"] / m_eff - 2.0 * (2 ** d) + g_s_corr
            gv_neg = np.minimum(0.0, g_v)
            g_hs_gv = 2.0 * np.fft.rfftn(gv_neg, axes=axes) * hs / max(m_eff, 1.0)
            g_gv = np.fft.irfftn(g_hs_gv * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)

            bts_def = np.minimum(0.0, bt_s - 5.0)
            g_bts = np.fft.irfftn(
                np.fft.rfftn(bts_def, axes=axes) * (hat_b_r * np.conj(hat_b_r))[None, ...],
                s=g["shape"], axes=axes
            ) / (4 ** d)

            # Orbit-averaged autocorrelation cap <= orb_cap
            f_z = np.fft.irfftn(np.abs(hsig) ** 2, s=g["shape"], axes=axes) / m_eff
            f_exc = np.zeros_like(f_z)
            for b in range(batch):
                f_orb_b = orbit_avg_autocorr(f_z[b], orb_inv, orb_counts)
                exc_orb = np.maximum(0.0, f_orb_b - orb_cap)
                exc_orb[0] = 0.0
                f_exc[b] = (exc_orb / orb_counts)[orb_inv]
            g_f = np.fft.irfftn(2.0 * np.fft.rfftn(f_exc, axes=axes) * hsig / max(m_eff, 1.0), s=g["shape"], axes=axes)

            g_s = 8.0 * np.minimum(s_fld, 0.0) + 8.0 * np.maximum(s_fld - 1.0, 0.0) + w_s_bin * 2.0 * s_fld * (1.0 - s_fld) * (1.0 - 2.0 * s_fld)
            g_sig_s = np.fft.irfftn(np.fft.rfftn(g_s, axes=axes) * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes) / (2 ** d)

            grad = g_sig_pos + g_lov + 0.5 * g_gv / (2 ** d) + 2.0 * g_bts + 40.0 * g_f + g_sig_s
            grad -= np.mean(grad, axis=axes, keepdims=True)

            m_adam = beta1 * m_adam + (1 - beta1) * grad
            v_adam = beta2 * v_adam + (1 - beta2) * (grad ** 2)
            m_hat = m_adam / (1 - beta1 ** step)
            v_hat = v_adam / (1 - beta2 ** step)
            sig = sig - 0.04 * m_hat / (np.sqrt(v_hat) + eps)
            sig += (m_eff - np.sum(sig, axis=axes, keepdims=True)) / g["N"]

            if step >= n_steps // 2 and (step % 35 == 0 or step == n_steps):
                sig_pos = np.maximum(0.0, sig)
                sig_pos *= (m_eff / np.sum(sig_pos, axis=axes, keepdims=True))
                hs_p = np.fft.rfftn(sig_pos, axes=axes) * hat_b_r[None, ...]
                s_p = np.fft.irfftn(hs_p, s=g["shape"], axes=axes)
                bt_sp = np.fft.irfftn(hs_p * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)
                g_sp = np.fft.irfftn(np.abs(hs_p) ** 2, s=g["shape"], axes=axes) / m_eff
                g_vp = g["N"] / m_eff - 2.0 * (2 ** d) + g_sp
                e_lov_p = np.sum((np.abs(hs_p / hat_b_r[None, ...]) ** 2) * phi_mult_ac[None, ...], axis=axes) / (m_eff ** 2)
                s_rms_vec = np.sqrt(np.mean(np.minimum(s_p ** 2, (1.0 - s_p) ** 2), axis=axes))

                for b in range(batch):
                    f_p = np.fft.irfftn(np.abs(hs_p[b] / hat_b_r) ** 2, s=g["shape"], axes=axes_1) / m_eff
                    max_forb = float(np.max(orbit_avg_autocorr(f_p, orb_inv, orb_counts)[1:]))
                    if float(e_lov_p[b]) <= e_cap + 0.015 and float(np.min(g_vp[b])) >= -0.05 and float(np.min(bt_sp[b])) >= 4.5 and max_forb <= orb_cap + 0.02:
                        if float(s_rms_vec[b]) < best_cont_s_rms:
                            best_cont_s_rms = float(s_rms_vec[b])
                            best_cont_feas = {
                                "S01_rms": round(float(s_rms_vec[b]), 5),
                                "E_Lov": round(float(e_lov_p[b]), 5),
                                "min_GV": round(float(np.min(g_vp[b])), 4),
                                "min_BdTS": round(float(np.min(bt_sp[b])), 3),
                                "max_forb": round(max_forb, 5),
                            }

                b_flat = s_fld.reshape(batch, -1)
                s01 = np.zeros_like(b_flat)
                idx = np.argpartition(b_flat, -k_s, axis=1)[:, -k_s:]
                s01[np.arange(batch)[:, None], idx] = 1.0
                s01 = s01.reshape(s_fld.shape)
                hs01 = np.fft.rfftn(s01, axes=axes)
                hsig01 = hs01 / hat_b_r[None, ...]
                sig01 = np.fft.irfftn(hsig01, s=g["shape"], axes=axes)
                bt_s01 = np.fft.irfftn(hs01 * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)
                g_v01 = g["N"] / m_eff - 2.0 * (2 ** d) + np.fft.irfftn(np.abs(hs01) ** 2, s=g["shape"], axes=axes) / m_eff
                e_lov01 = np.sum((np.abs(hsig01) ** 2) * phi_mult_ac[None, ...], axis=axes) / (m_eff ** 2)
                neg_l1 = np.sum(np.maximum(0.0, -sig01), axis=axes)
                lov_exc = np.maximum(0.0, e_lov01 - e_cap) * m_eff * 5.0
                gv_pen = np.maximum(0.0, -np.min(g_v01, axis=axes)) * m_eff * 0.5
                sc = neg_l1 + lov_exc + gv_pen
                j = int(np.argmin(sc))
                if float(sc[j]) < best_snap_score:
                    best_snap_score = float(sc[j])
                    f_z01 = np.fft.irfftn(np.abs(hsig01[j]) ** 2, s=g["shape"], axes=axes_1) / m_eff
                    max_forb_01 = float(np.max(orbit_avg_autocorr(f_z01, orb_inv, orb_counts)[1:]))
                    best_snap = {
                        "d": d,
                        "M": round(m_eff, 4),
                        "E_Lov_budget": round(e_cap, 5),
                        "orb_cap_ref": round(orb_cap, 5),
                        "neg_L1": round(float(neg_l1[j]), 4),
                        "Lambda_1": round(2.0 * float(neg_l1[j]) / m_eff, 5),
                        "min_sigma": round(float(np.min(sig01[j])), 5),
                        "E_Lov": round(float(e_lov01[j]), 5),
                        "lov_exc": round(max(0.0, float(e_lov01[j]) - e_cap), 5),
                        "min_GV": round(float(np.min(g_v01[j])), 4),
                        "min_BdTS": round(float(np.min(bt_s01[j])), 3),
                        "max_forb_non0": round(max_forb_01, 5),
                        "cont_feasible": best_cont_feas,
                    }
        if best_snap is not None:
            best_snap["cont_feasible"] = best_cont_feas
            out.append(best_snap)
            print(f"[C2-SWEEP d={d} M={m_eff:.1f} orb_cap={orb_cap:.4f}] negL1={best_snap['neg_L1']:.2f} "
                  f"lov_exc={best_snap['lov_exc']:.4f} minGV={best_snap['min_GV']:.3f} "
                  f"minBdTS={best_snap['min_BdTS']:.1f} max_forb={best_snap['max_forb_non0']:.4f} "
                  f"cont_feas={best_cont_feas['S01_rms'] if best_cont_feas else None}", flush=True)
    return out


def main():
    t0 = time.time()
    rows = []

    # 1. C_5 baselines
    g5_2 = build_grids_n(5, 2)
    rows.append(evaluate_observables("C5^2_I5", make_c5_2_5(), g5_2))
    g5_4 = build_grids_n(5, 4)
    rows.append(evaluate_observables("C5^4_I5^2", make_c5_4_25(), g5_4))

    # 2. Certified & non-baseR5 C_7 extremizers
    for d, fname, lbl in [
        (4, SEEDS_DIR / "seed_d4_108.txt", "C7^4_108"),
        (5, SEEDS_DIR / "seed_d5_367.txt", "C7^5_367"),
        (6, SEEDS_DIR / "seed_d6_1109.txt", "C7^6_1109"),
        (7, SEEDS_DIR / "seed_d7_3686.txt", "C7^7_3686"),
    ]:
        g = build_grids_n(7, d)
        pts = np.loadtxt(fname, dtype=np.int64)
        sig = np.zeros(g["shape"], dtype=np.float64)
        sig[tuple(pts.T)] = 1.0
        rows.append(evaluate_observables(lbl, sig, g))

    for d, fname, lbl in [
        (6, GPU_DIR / "c1_out_d6_best.bin", "C7^6_gpu_1107"),
        (7, GPU_DIR / "c1_out_d7_best.bin", "C7^7_gpu_3670"),
    ]:
        g = build_grids_n(7, d)
        pts = read_bin_pack_first(fname, d)
        sig = np.zeros(g["shape"], dtype=np.float64)
        sig[tuple(pts.T)] = 1.0
        rows.append(evaluate_observables(lbl, sig, g))

    # 3. Adversary: S_3^{otimes (d/3)} (d=3, 6)
    idx = np.arange(7)
    s3 = np.ones((7, 7, 7), dtype=np.float64)
    s3[(idx[:, None, None] + 2 * idx[None, :, None] + 3 * idx[None, None, :]) % 7 == 0] = 0.0
    g7_3 = build_grids_n(7, 3)
    sig3 = np.fft.irfftn(np.fft.rfftn(s3, axes=(0, 1, 2)) / g7_3["hat_b_r"], s=(7, 7, 7), axes=(0, 1, 2))
    rows.append(evaluate_observables("S3_d3", sig3, g7_3))
    g7_6 = build_grids_n(7, 6)
    rows.append(evaluate_observables("S3^2_d6", np.multiply.outer(sig3, sig3), g7_6))

    # 4. Adversary: Bernoulli((theta/7)^d) (d=4, 5, 6)
    rng = np.random.default_rng(42)
    for d in [4, 5, 6]:
        g = build_grids_n(7, d)
        p_b = (THETA_C7 / 7.0) ** d
        sig_b = (rng.random(g["shape"]) < p_b).astype(np.float64)
        rows.append(evaluate_observables(f"Bernoulli_d{d}", sig_b, g))

    # 5. Adversary: Ghost p=(0.70,0.10^3)+{+-3}^d (random-phase d=4..7 AND GHOST-ADAM continuous d=4..6)
    for d in [4, 5, 6, 7]:
        g = build_grids_n(7, d)
        axes_d = tuple(range(d))
        m_th = THETA_C7 ** d
        mag = make_ghost_mag_r(g, m_th)
        ph = np.fft.rfftn(rng.standard_normal(g["shape"]), axes=axes_d)
        uph = np.where(np.abs(ph) > 1e-12, ph / np.abs(ph), 1.0 + 0j)
        uph[(0,) * d] = 1.0 + 0j
        sig_gh = np.fft.irfftn(mag * uph, s=g["shape"], axes=axes_d)
        rows.append(evaluate_observables(f"Ghost_rand_d{d}", sig_gh, g))

    # 5b. Mutated Ghost: tail shifted to n_3 = d - 1 (evading top_d% == 0)
    for d in [4, 5, 6]:
        g = build_grids_n(7, d)
        axes_d = tuple(range(d))
        m_th = THETA_C7 ** d
        # Build ghost with tail on n_3 == d - 1 instead of d
        ntop_r, b2_r, mult_r = g["ntop_r"], g["b2_r"], g["mult_r"]
        p_vec = np.array([0.70, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05], dtype=np.float64)
        prob = p_vec.copy()
        for _ in range(d - 1):
            prob = np.multiply.outer(prob, p_vec)
        prob_r = prob[..., :4].copy()
        ac_mask = np.ones_like(ntop_r, dtype=bool)
        ac_mask[(0,) * d] = False
        tot_sig_ac = (7 ** d) * m_th - m_th ** 2
        tot_s_ac = (7 ** d) * (2 ** d) * m_th - ((2 ** d) * m_th) ** 2
        target_ratio = tot_s_ac / tot_sig_ac
        high_mask = (ntop_r >= 1) & ac_mask & (b2_r > target_ratio * 1.1)
        w1_s = np.where(high_mask, prob_r, 0.0)
        w1_s /= np.sum(w1_s * mult_r)
        g1 = 1.0 / float(np.sum((w1_s[high_mask] * mult_r[high_mask]) / b2_r[high_mask]))
        tail_mask = (ntop_r == d - 1) & ac_mask
        g2 = float(np.sum(b2_r[tail_mask] * mult_r[tail_mask]) / np.sum(mult_r[tail_mask]))
        theta = max(0.0, min(1.0, (target_ratio - g2) / (g1 - g2)))
        pow_sig = np.zeros_like(b2_r)
        pow_sig[(0,) * d] = m_th ** 2
        w1_sig = np.where(high_mask, w1_s / b2_r, 0.0)
        w1_sig /= np.sum(w1_sig * mult_r)
        w2_sig = np.where(tail_mask, 1.0, 0.0)
        w2_sig /= np.sum(w2_sig * mult_r)
        pow_sig += (theta * tot_sig_ac) * w1_sig + ((1.0 - theta) * tot_sig_ac) * w2_sig
        ph = np.fft.rfftn(rng.standard_normal(g["shape"]), axes=axes_d)
        uph = np.where(np.abs(ph) > 1e-12, ph / np.abs(ph), 1.0 + 0j)
        uph[(0,) * d] = 1.0 + 0j
        sig_gh2 = np.fft.irfftn(np.sqrt(pow_sig) * uph, s=g["shape"], axes=axes_d)
        rows.append(evaluate_observables(f"Ghost_n3dm1_d{d}", sig_gh2, g))

    # 6. Adversary: d=4 115.5 (1,3,3,3) Period-2 surrogate from Delsarte LP
    g7_4 = build_grids_n(7, 4)
    sig_115, f_115 = make_115_surrogate_d4(g7_4)
    rows.append(evaluate_observables("D4_115.5_surrogate", sig_115, g7_4, f_auto_override=f_115))

    print("\n=== CYCLE 2 UB OBSERVABLE STRESS-TEST MATRIX ===", flush=True)
    for r in rows:
        print(f"{r['name']:20s} | M/th={r['M_over_theta_d']:.3f} Lam1={r['Lambda_1']:6.3f} "
              f"lobeDef={r['lobe_couple_defect']:6.3f} MGF05={r['MGF_05']:.4f} "
              f"minGV={r['min_GV']:7.2f} minBTS={r['min_BdTS']:5.1f} "
              f"maxForb={r['max_forb_non0']:.4f} top_d%={r['top_d_sig_pct']:.4f} kurtTop={r['kurt_top_band']:5.2f}", flush=True)

    print("\n=== CYCLE 2 REFINED M-SWEEP (G_V>=0 + B_d^T S>=5 + orbit-avg f_orb<=orb_cap) ===", flush=True)
    pts4 = np.loadtxt(SEEDS_DIR / "seed_d4_108.txt", dtype=np.int64)
    pts5 = np.loadtxt(SEEDS_DIR / "seed_d5_367.txt", dtype=np.int64)
    sw4 = run_refined_msweep(4, [108.0, 112.0, 113.0, 114.0, 115.0, 116.0], pts4)
    sw5 = run_refined_msweep(5, [367.0, 370.0, 375.0, 380.0, 385.0], pts5)

    out = {"observable_stress_test": rows, "refined_msweep_d4": sw4, "refined_msweep_d5": sw5}
    out_path = HANDOFF_DIR / "phase_c2_lobes.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
