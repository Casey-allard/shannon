"""
Cycle 1 Step 1: Exact Spectral & invBoxMap Anatomy of C_7^d Extremizers vs Adversaries.
Compares certified extremizers (d=4: 108, d=5: 367, d=6: 1109, d=7: 3686) against
S_3^{otimes (d/3)} and random-phase p=(0.70, 0.10, 0.10, 0.10) + {+-3}^d targets.
"""
import json
import math
import time
from pathlib import Path
import numpy as np

SEEDS_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds")
OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase")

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


def build_tensor_hat_b(d: int) -> np.ndarray:
    arr = B1_HAT.copy()
    for _ in range(d - 1):
        arr = np.multiply.outer(arr, B1_HAT)
    return arr


def build_tensor_phi(d: int) -> np.ndarray:
    arr = PHI_1.copy()
    for _ in range(d - 1):
        arr = np.multiply.outer(arr, PHI_1)
    return arr


def build_n3_grid(d: int) -> np.ndarray:
    n3_1d = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int32)
    arr = n3_1d.copy()
    for _ in range(d - 1):
        arr = np.add.outer(arr, n3_1d)
    return arr


def build_c0_grid(d: int) -> np.ndarray:
    c0_1d = np.array([1, 0, 0, 0, 0, 0, 0], dtype=np.int32)
    arr = c0_1d.copy()
    for _ in range(d - 1):
        arr = np.add.outer(arr, c0_1d)
    return arr


def load_seed_points(path: Path, d: int) -> np.ndarray:
    pts = np.loadtxt(path, dtype=np.int64)
    assert pts.ndim == 2 and pts.shape[1] == d
    return pts


def verify_indep_set_and_sigma(pts: np.ndarray, d: int) -> tuple[np.ndarray, int]:
    """Build sigma = 1_I, S = B_d sigma, verify 0 edges via S in {0,1}."""
    sigma = np.zeros((7,) * d, dtype=np.float64)
    sigma[tuple(pts.T)] = 1.0
    hat_b = build_tensor_hat_b(d)
    hat_sig = np.fft.fftn(sigma)
    s_field = np.fft.ifftn(hat_sig * hat_b).real
    s_round = np.rint(s_field)
    max_err = np.max(np.abs(s_field - s_round))
    assert max_err < 1e-8, f"FFT boxMap error {max_err}"
    edge_overlap = int(np.sum(np.maximum(0, s_round.astype(np.int64) - 1)))
    return sigma, edge_overlap


def negative_lobe_clustering(sigma: np.ndarray, d: int, thresh: float = -1e-9) -> dict:
    neg = sigma < thresh
    neg_cnt = int(np.sum(neg))
    if neg_cnt == 0:
        return {
            "neg_count": 0,
            "neg_frac": 0.0,
            "l1_adj_pair_frac": 0.0,
            "linf1_has_neg_nbr_frac": 0.0,
            "mean_neg_linf_nbrs": 0.0,
        }
    # L1 adjacency (single coord +/- 1 mod 7)
    l1_nbr_counts = np.zeros_like(sigma, dtype=np.int32)
    for ax in range(d):
        l1_nbr_counts += np.roll(neg, 1, axis=ax) + np.roll(neg, -1, axis=ax)
    neg_l1_nbrs = l1_nbr_counts[neg]
    l1_pair_frac = float(np.mean(neg_l1_nbrs > 0))

    # L_inf <= 1 neighbor count (3^d - 1 neighbors, fast via 1D max/sum box filter)
    box_sum = neg.astype(np.int32)
    for ax in range(d):
        box_sum = np.roll(box_sum, -1, axis=ax) + box_sum + np.roll(box_sum, 1, axis=ax)
    linf_nbrs = box_sum[neg] - 1
    return {
        "neg_count": neg_cnt,
        "neg_frac": float(neg_cnt / sigma.size),
        "l1_has_neg_nbr_frac": l1_pair_frac,
        "mean_neg_l1_nbrs": float(np.mean(neg_l1_nbrs)),
        "linf1_has_neg_nbr_frac": float(np.mean(linf_nbrs > 0)),
        "mean_neg_linf_nbrs": float(np.mean(linf_nbrs)),
        "expected_linf_nbrs_if_iid": float((3**d - 1) * (neg_cnt / sigma.size)),
    }


def analyze_field(name: str, sigma: np.ndarray, s_field: np.ndarray, d: int) -> dict:
    hat_sig = np.fft.fftn(sigma)
    hat_s = np.fft.fftn(s_field)
    pow_sig = np.abs(hat_sig) ** 2
    pow_s = np.abs(hat_s) ** 2

    m_val = float(np.sum(sigma))
    sum_s = float(np.sum(s_field))
    l1_sig = float(np.sum(np.abs(sigma)))
    neg_l1 = float(np.sum(np.maximum(0.0, -sigma)))
    min_sig = float(np.min(sigma))
    max_sig = float(np.max(sigma))
    lambda1 = l1_sig / m_val - 1.0 if m_val > 0 else float("nan")

    phi_d = build_tensor_phi(d)
    n3_grid = build_n3_grid(d)
    c0_grid = build_c0_grid(d)

    dc_sig = float(pow_sig[(0,) * d])
    dc_s = float(pow_s[(0,) * d])
    ac_sig_tot = float(np.sum(pow_sig) - dc_sig)
    ac_s_tot = float(np.sum(pow_s) - dc_s)

    ac_mask = np.ones((7,) * d, dtype=bool)
    ac_mask[(0,) * d] = False
    z_mask = n3_grid >= 1
    n3d_mask = n3_grid == d

    z_sig_pct = float(np.sum(pow_sig[z_mask & ac_mask]) / ac_sig_tot) if ac_sig_tot > 0 else 0.0
    z_s_pct = float(np.sum(pow_s[z_mask & ac_mask]) / ac_s_tot) if ac_s_tot > 0 else 0.0
    n3d_sig_pct = float(np.sum(pow_sig[n3d_mask]) / ac_sig_tot) if ac_sig_tot > 0 else 0.0
    n3d_s_pct = float(np.sum(pow_s[n3d_mask]) / ac_s_tot) if ac_s_tot > 0 else 0.0

    # n3 band breakdown
    n3_sig_bands = {}
    n3_s_bands = {}
    for k in range(d + 1):
        mk = (n3_grid == k) & ac_mask
        n3_sig_bands[str(k)] = round(float(np.sum(pow_sig[mk]) / ac_sig_tot), 6) if ac_sig_tot > 0 else 0.0
        n3_s_bands[str(k)] = round(float(np.sum(pow_s[mk]) / ac_s_tot), 6) if ac_s_tot > 0 else 0.0

    # c0 band breakdown (mean c0 weighted by AC power)
    mean_c0_sig = float(np.sum(c0_grid[ac_mask] * pow_sig[ac_mask]) / ac_sig_tot) / d if ac_sig_tot > 0 else 0.0
    mean_c0_s = float(np.sum(c0_grid[ac_mask] * pow_s[ac_mask]) / ac_s_tot) / d if ac_s_tot > 0 else 0.0
    mean_n3_sig = float(np.sum(n3_grid[ac_mask] * pow_sig[ac_mask]) / ac_sig_tot) / d if ac_sig_tot > 0 else 0.0
    mean_n3_s = float(np.sum(n3_grid[ac_mask] * pow_s[ac_mask]) / ac_s_tot) / d if ac_s_tot > 0 else 0.0

    # Lovasz discrepancy: sum_{xi != 0} Phi_d(xi) |hat_sig(xi)|^2 / M^2 vs theta^d / M - 1
    e_lov = float(np.sum(phi_d[ac_mask] * pow_sig[ac_mask]) / (m_val ** 2))
    delta_lov = float(np.sum(phi_d * pow_sig) / (THETA_C7 ** d) - m_val)
    max_hat_sig_ac = float(np.sqrt(np.max(pow_sig[ac_mask])))
    max_hat_s_ac = float(np.sqrt(np.max(pow_s[ac_mask])))

    # Composition-class energy distribution (c0, c1, c2, c3)
    # Build c1, c2 grids quickly
    c1_1d = np.array([0, 1, 0, 0, 0, 0, 1], dtype=np.int32)
    c2_1d = np.array([0, 0, 1, 0, 0, 1, 0], dtype=np.int32)
    c1_grid = c1_1d.copy()
    c2_grid = c2_1d.copy()
    for _ in range(d - 1):
        c1_grid = np.add.outer(c1_grid, c1_1d)
        c2_grid = np.add.outer(c2_grid, c2_1d)

    comp_rows = []
    for k0 in range(d + 1):
        for k1 in range(d - k0 + 1):
            for k2 in range(d - k0 - k1 + 1):
                k3 = d - k0 - k1 - k2
                if k0 == d:
                    continue
                mk = (c0_grid == k0) & (c1_grid == k1) & (c2_grid == k2)
                s_frac = float(np.sum(pow_s[mk]) / ac_s_tot) if ac_s_tot > 0 else 0.0
                sig_frac = float(np.sum(pow_sig[mk]) / ac_sig_tot) if ac_sig_tot > 0 else 0.0
                if s_frac > 0.01 or sig_frac > 0.01:
                    comp_rows.append({
                        "comp": [k0, k1, k2, k3],
                        "n_modes": int(np.sum(mk)),
                        "S_ac_frac": round(s_frac, 5),
                        "sig_ac_frac": round(sig_frac, 5),
                    })
    comp_rows.sort(key=lambda r: -r["S_ac_frac"])

    clust = negative_lobe_clustering(sigma, d)

    return {
        "name": name,
        "d": d,
        "M": round(m_val, 6),
        "M_over_theta_d": round(m_val / (THETA_C7 ** d), 6),
        "sum_S": round(sum_s, 6),
        "S_in_01_err": round(float(np.max(np.minimum(np.abs(s_field), np.abs(s_field - 1.0)))), 9),
        "sigma_in_01_err": round(float(np.max(np.minimum(np.abs(sigma), np.abs(sigma - 1.0)))), 9),
        "neg_L1": round(neg_l1, 6),
        "Lambda_1": round(lambda1, 6),
        "min_sigma": round(min_sig, 6),
        "max_sigma": round(max_sig, 6),
        "neg_clustering": clust,
        "Z_sig_pct": round(z_sig_pct, 6),
        "Z_S_pct": round(z_s_pct, 6),
        "n3_eq_d_sig_pct": round(n3d_sig_pct, 6),
        "n3_eq_d_S_pct": round(n3d_s_pct, 6),
        "mean_c0_frac_sig": round(mean_c0_sig, 6),
        "mean_c0_frac_S": round(mean_c0_s, 6),
        "mean_n3_frac_sig": round(mean_n3_sig, 6),
        "mean_n3_frac_S": round(mean_n3_s, 6),
        "E_Lov": round(e_lov, 6),
        "Delta_Lov": round(delta_lov, 6),
        "max_hat_sig_ac_over_M": round(max_hat_sig_ac / m_val, 6),
        "max_hat_S_ac_over_2dM": round(max_hat_s_ac / sum_s, 6),
        "n3_sig_bands": n3_sig_bands,
        "n3_S_bands": n3_s_bands,
        "top_compositions": comp_rows[:12],
    }


def make_s3_field(d: int) -> tuple[np.ndarray, np.ndarray]:
    """Construct S_3^{otimes (d/3)} for 3|d, or S_3^{otimes floor(d/3)} otimes I_{d mod 3}."""
    s3 = np.ones((7, 7, 7), dtype=np.float64)
    idx = np.arange(7)
    g = (idx[:, None, None] + 2 * idx[None, :, None] + 3 * idx[None, None, :]) % 7
    s3[g == 0] = 0.0
    hat_b3 = build_tensor_hat_b(3)
    sig3 = np.fft.ifftn(np.fft.fftn(s3) / hat_b3).real

    if d == 6:
        sig = np.multiply.outer(sig3, sig3)
        s = np.multiply.outer(s3, s3)
        return sig, s
    elif d == 4:
        # S_3 otimes I_1 ({0,2,4})
        i1 = np.zeros(7, dtype=np.float64)
        i1[[0, 2, 4]] = 1.0
        b1 = np.fft.ifft(np.fft.fft(i1) * B1_HAT).real
        return np.multiply.outer(sig3, i1), np.multiply.outer(s3, b1)
    elif d == 5:
        # S_3 otimes I_2 (d=2 size 10 optimal IS)
        pts2 = [(0,0),(0,2),(0,4),(1,6),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4)]
        # Verify or just build greedy/known 10-pt set: (0,0),(0,2),(0,4),(1,6),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4)? Wait (5,4) and (0,4) ok, (5,4) and (4,2)? dist (1,2) nonadj! (5,4)-(0,4): d=2,0 nonadj! Let's verify 0 edges!
        i2 = np.zeros((7, 7), dtype=np.float64)
        # Standard 10-pt set in C_7^2: {(x, y): x*2 + y ...} or {(0,0),(0,2),(0,4),(1,6),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4)}? Wait (1,6) and (0,0) are adjacent! (1-0=1, 6-0=-1)!
        # Valid 10-pt set in C_7^2:
        pts2 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,4)]
        # Wait let's build by quick check:
        valid2 = []
        for x in range(7):
            for y in range(7):
                # Check standard shift 3x+y:
                pass
        # Explicit certified 10-pt set in C_7^2:
        # Row 0: 0,2,4; Row 1: 6? No (0,0)-(1,6) adj! Row 1: nothing?
        # Wait: (0,0),(0,2),(0,5); (2,0),(2,3),(2,5); (4,1),(4,3),(4,6); (5,4)?
        # Let's just use (0,0),(0,2),(1,4),(2,6),(3,1),(3,3),(4,5),(5,0),(5,2),(6,4) -> x_i: 2x+y? Check:
        cand2 = [(0,0),(0,2),(1,4),(2,6),(3,1),(3,3),(4,5),(5,0),(6,2),(6,4)]
        # Check edges: (6,4)-(0,0): d=(-1,4) ok. (6,2)-(0,2): d=(-1,0) EDGE!
        # Let's generate one cleanly with backtracking in <1ms!
        def get_c7_2_10():
            best = []
            verts = [(x, y) for x in range(7) for y in range(7)]
            def adj(u, v):
                dx = min((u[0]-v[0])%7, (v[0]-u[0])%7)
                dy = min((u[1]-v[1])%7, (v[1]-u[1])%7)
                return u != v and dx <= 1 and dy <= 1
            for start in [(0,0)]:
                # known 10-pt: 2x + y in {0, 2, 4} mod 7? Size 21, no.
                # 5y + 2x:
                pass
            # Exact branch & bound for 10 pts in 49 verts:
            adj_mask = [0]*49
            for i in range(49):
                for j in range(49):
                    if adj(verts[i], verts[j]):
                        adj_mask[i] |= (1<<j)
            def search(idx, avail, cur):
                nonlocal best
                if len(cur) + avail.bit_count() <= len(best):
                    return
                if len(cur) >= 10:
                    best = cur[:]
                    return
                m = avail
                while m:
                    lb = m & -m
                    v = lb.bit_length() - 1
                    m ^= lb
                    if len(cur) + m.bit_count() + 1 <= len(best):
                        break
                    search(v+1, m & ~adj_mask[v], cur + [v])
            search(0, (1<<49)-1, [])
            return [verts[v] for v in best]
        pts2 = get_c7_2_10()
        for x, y in pts2:
            i2[x, y] = 1.0
        b2 = np.fft.ifftn(np.fft.fftn(i2) * build_tensor_hat_b(2)).real
        return np.multiply.outer(sig3, i2), np.multiply.outer(s3, b2)
    elif d == 7:
        i1 = np.zeros(7, dtype=np.float64)
        i1[[0, 2, 4]] = 1.0
        b1 = np.fft.ifft(np.fft.fft(i1) * B1_HAT).real
        sig6 = np.multiply.outer(sig3, sig3)
        s6 = np.multiply.outer(s3, s3)
        return np.multiply.outer(sig6, i1), np.multiply.outer(s6, b1)
    raise ValueError(d)


def make_ghost_spectrum_field(d: int, m_target: float, seed: int = 42) -> tuple[np.ndarray, np.ndarray, dict]:
    """
    Construct a random-phase realization matching Stage 15's exact ghost spectrum:
    p = (0.70, 0.10, 0.10, 0.10) in Z_7^d (n_3 >= 1, so Delta_Lov = 0) + {+-3}^d tail
    such that DC(sigma)=M, sum sigma^2 = M (sum |hat_sigma|^2 = 7^d M),
    and sum S^2 = 2^d M (sum |hat_S|^2 = 7^d 2^d M), exact Delta_Lov = 0!
    """
    rng = np.random.default_rng(seed)
    c0_grid = build_c0_grid(d)
    c1_1d = np.array([0, 1, 0, 0, 0, 0, 1], dtype=np.int32)
    c2_1d = np.array([0, 0, 1, 0, 0, 1, 0], dtype=np.int32)
    n3_grid = build_n3_grid(d)
    c1_grid = c1_1d.copy()
    c2_grid = c2_1d.copy()
    for _ in range(d - 1):
        c1_grid = np.add.outer(c1_grid, c1_1d)
        c2_grid = np.add.outer(c2_grid, c2_1d)

    hat_b = build_tensor_hat_b(d)
    b2 = np.abs(hat_b) ** 2

    # Multinomial weights p=(0.70, 0.10, 0.10, 0.10) conditioned on n3 >= 1
    p_vec = np.array([0.70, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05], dtype=np.float64)
    prob_grid = p_vec.copy()
    for _ in range(d - 1):
        prob_grid = np.multiply.outer(prob_grid, p_vec)

    ac_mask = np.ones((7,) * d, dtype=bool)
    ac_mask[(0,) * d] = False
    z_mask = (n3_grid >= 1) & ac_mask
    n3d_mask = (n3_grid == d)

    # Target AC powers
    tot_sig_ac = (7 ** d) * m_target - m_target ** 2
    tot_s_ac = (7 ** d) * (2 ** d) * m_target - ((2 ** d) * m_target) ** 2
    target_ratio = tot_s_ac / tot_sig_ac  # = sum |hat_S|^2 / sum |hat_sig|^2

    # Base profile w1 on Z_7^d (specifically c0-weighted multinomial p=(0.70,0.10^3) on n3>=1)
    # Note: in Stage 15, p=(0.70,0.10,0.10,0.10) has expected ratio E[|B_d|^2] under p:
    # Let's check both pure p-multinomial restricted to n3>=1 AND balanced band + {+-3}^d tail!
    w1_s = np.where(z_mask, prob_grid, 0.0)
    # Wait: w1 is S-energy density! Then sigma-energy density from w1 is w1_s / b2!
    # Check effective G1 = sum w1_s / sum (w1_s / b2)
    w1_s /= np.sum(w1_s)
    g1 = 1.0 / float(np.sum(w1_s[z_mask] / b2[z_mask]))
    g2 = float(np.mean(b2[n3d_mask]))  # uniform on {+-3}^d

    # If g1 < target_ratio (which can happen at small d if tail of prob_grid hits small b2),
    # shift Band 1 to balanced high-c0 n3>=1 shells (like c1=c2=c3>=1 or n3=1 high c0)
    used_band = "multinomial_p0.7_0.1^3_n3ge1"
    if g1 < target_ratio:
        # Select highest-|B_d|^2 modes within n3 >= 1 (e.g., n3=1 with c0=d-1 or balanced)
        # Specifically take modes with b2 >= target_ratio * 1.2 within n3>=1, weighted by prob_grid
        high_mask = z_mask & (b2 > target_ratio * 1.1)
        w1_s = np.where(high_mask, prob_grid, 0.0)
        w1_s /= np.sum(w1_s)
        g1 = 1.0 / float(np.sum(w1_s[high_mask] / b2[high_mask]))
        used_band = "high_gain_p0.7_n3ge1"

    # Solve theta * g1 + (1 - theta) * g2 = target_ratio  (where theta is fraction of sigma-AC energy in Band 1!)
    # Wait: if sigma-AC in Band 1 is theta * tot_sig_ac, and in Band 2 ({+-3}^d) is (1-theta) * tot_sig_ac,
    # then S-AC = theta * tot_sig_ac * g1 + (1 - theta) * tot_sig_ac * g2 = tot_s_ac!
    theta = (target_ratio - g2) / (g1 - g2)
    theta = max(0.0, min(1.0, theta))

    pow_sig_target = np.zeros((7,) * d, dtype=np.float64)
    pow_sig_target[(0,) * d] = m_target ** 2

    # Band 1: w1_sig proportional to w1_s / b2
    w1_sig = np.where(z_mask, w1_s / b2, 0.0)
    w1_sig /= np.sum(w1_sig)
    pow_sig_target += (theta * tot_sig_ac) * w1_sig

    # Band 2: uniform on {+-3}^d
    w2_sig = np.where(n3d_mask, 1.0, 0.0)
    w2_sig /= np.sum(w2_sig)
    pow_sig_target += ((1.0 - theta) * tot_sig_ac) * w2_sig

    # Random Hermitian phases
    noise = rng.standard_normal((7,) * d)
    phases = np.fft.fftn(noise)
    # Normalize phases to unit circle (avoid zero)
    abs_p = np.abs(phases)
    unit_phases = np.where(abs_p > 1e-12, phases / abs_p, 1.0 + 0j)
    unit_phases[(0,) * d] = 1.0 + 0j

    hat_sig = np.sqrt(pow_sig_target) * unit_phases
    sigma = np.fft.ifftn(hat_sig).real
    s_field = np.fft.ifftn(hat_sig * hat_b).real
    meta = {
        "band1_type": used_band,
        "theta_sig_band1": round(theta, 6),
        "G1": round(g1, 6),
        "G2": round(g2, 6),
        "target_S_over_sig_AC": round(target_ratio, 6),
    }
    return sigma, s_field, meta


def main():
    t0 = time.time()
    results = {"certified_extremizers": [], "s3_adversaries": [], "ghost_spectra": []}

    for d, m_exp, fname in [
        (4, 108, "seed_d4_108.txt"),
        (5, 367, "seed_d5_367.txt"),
        (6, 1109, "seed_d6_1109.txt"),
        (7, 3686, "seed_d7_3686.txt"),
    ]:
        pts = load_seed_points(SEEDS_DIR / fname, d)
        assert len(pts) == m_exp
        sigma, edge_ov = verify_indep_set_and_sigma(pts, d)
        assert edge_ov == 0, f"Seed {fname} has edge overlap {edge_ov}"
        s_field = np.fft.ifftn(np.fft.fftn(sigma) * build_tensor_hat_b(d)).real
        res = analyze_field(f"extremizer_d{d}_{m_exp}", sigma, s_field, d)
        results["certified_extremizers"].append(res)
        print(f"[EXT d={d} M={m_exp}] Z_sig={res['Z_sig_pct']:.4f} Z_S={res['Z_S_pct']:.4f} "
              f"mean_c0(sig/S)=({res['mean_c0_frac_sig']:.4f}/{res['mean_c0_frac_S']:.4f}) "
              f"mean_n3(sig/S)=({res['mean_n3_frac_sig']:.4f}/{res['mean_n3_frac_S']:.4f}) "
              f"E_Lov={res['E_Lov']:.5f}")

    for d in [3, 4, 5, 6, 7]:
        if d == 3:
            s3 = np.ones((7, 7, 7), dtype=np.float64)
            idx = np.arange(7)
            s3[(idx[:, None, None] + 2 * idx[None, :, None] + 3 * idx[None, None, :]) % 7 == 0] = 0.0
            sig3 = np.fft.ifftn(np.fft.fftn(s3) / build_tensor_hat_b(3)).real
            res = analyze_field("S3_d3", sig3, s3, 3)
        else:
            sig, s = make_s3_field(d)
            label = "S3_otimes_S3_d6" if d == 6 else f"S3_x_I{d-3}_d{d}"
            res = analyze_field(label, sig, s, d)
        results["s3_adversaries"].append(res)
        print(f"[S3 d={d}] M={res['M']:.2f} Lambda_1={res['Lambda_1']:.4f} "
              f"neg_L1={res['neg_L1']:.2f} min_sig={res['min_sigma']:.4f} "
              f"l1_clust={res['neg_clustering']['l1_has_neg_nbr_frac']:.4f} "
              f"Z_sig={res['Z_sig_pct']:.4f} Z_S={res['Z_S_pct']:.4f}")

    for d in [4, 5, 6, 7]:
        m_th = THETA_C7 ** d
        sig, s, meta = make_ghost_spectrum_field(d, m_th, seed=100 + d)
        res = analyze_field(f"ghost_theta_d{d}", sig, s, d)
        res["ghost_meta"] = meta
        results["ghost_spectra"].append(res)
        print(f"[GHOST d={d} M=theta^{d}={m_th:.2f}] Lambda_1={res['Lambda_1']:.4f} "
              f"neg_L1={res['neg_L1']:.2f} min_sig={res['min_sigma']:.4f} "
              f"l1_clust={res['neg_clustering']['l1_has_neg_nbr_frac']:.4f} "
              f"Z_sig={res['Z_sig_pct']:.4f} Z_S={res['Z_S_pct']:.4f} Delta_Lov={res['Delta_Lov']:.2e}")

    out_path = OUT_DIR / "c1_spectra_comparison.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"Saved {out_path} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
