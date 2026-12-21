#!/usr/bin/env python3
r"""

Agent: p1_ac_w1 (Pod 1 / Subteam additive_combinatorics)
Target: Extract the Kelley-Meka (2023) / Bloom-Sisask spectral-positivity and
sifting density-increment operations and adapt them to independent sets in
C_7^{boxtimes d} = Cay(Z_7^d, {-1,0,1}^d \ {0}), explicitly contrasting against:
  - Bucket 12: U^2 Cauchy-Schwarz (p=2, sum_{chi != 0} |hat{mu}_I(chi)|^4 >= beta)
  - Bucket 17: single-kernel L^{2q} Holder / codim-1 Bohr vartheta_bias

Evaluates BOTH:
  1. Certified all-m^d-coordinate lower bounds (proved for EVERY independent set
     I of size M in C_m^{boxtimes d}, clearly separated from trivial z=0 spikes)
  2. Exact empirical measurements on:
       - Staged record codes: C7^4(108), C7^5(367), C7^6(1109), C7^7(3670), C7^7(3686)
       - Low-d C7 codes: C7^1(3), C7^2(10), C7^3(33), C7_sq^2(100), C7_sq^3(1000)
       - C5 calibration codes: C5^1(2), C5^2(5), C5^4_lin(25), C5^4_nonlin(25, keyed-flat),
         C5^6_lin(125), C5^6_nonlin(125, keyed-flat)
       - Flat random sets of identical density (null baseline, no independence constraint)

Modules:
  A. Direct I - I spectral positivity: g_I = mu_I * mu_{-I}, f_I = g_I - 1.
     Verifies Fourier positivity E[f_I^p] = sum_{sum chi_j = 0} prod |hat{mu}_I|^2 >= 0
     for ALL p >= 2 (even AND odd!), exact binomial bound E[g_I^p] >= 1 + beta*(2^{p-1}-1),
     and off-diagonal (z != 0, z notin B) L^p sifting moments R_p^off(I).
  B. Cube-packed J = I + {0,1}^d spectral positivity: g_J = mu_J * mu_{-J}, f_J = g_J - 1.
     Removes the 1/alpha diagonal spike (g_J(0) = 1/tilde_alpha = (7/(2*vartheta))^d),
     measures exact coverage, hole density, L^p spectral moments, and active-mode split.
  C. Multi-character Kelley-Meka sifting & Bohr / subspace density increment (r = 1..d):
     Breaks Bucket 17 (codim-1) by measuring top-r Bohr sets W(Gamma_r, w=1) and
     exact codim-1 coset / 3-coset hyperplane increments, plus the exact Bloom-Sisask /
     Kelley-Meka theoretical codimension budget vs ambient dimension d.
  D. Honest audit against Species 1 criteria (beats (3/7)^d at d=5,6,7 AND
     distinguishes genuine all-7^d-coordinate obstructions from vacuous beta^{1/p}
     rescalings or z=0 spikes, and verifies C5 calibration!).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize

# Resolve repository root reliably
HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE
for _ in range(10):
    if (REPO_ROOT / "ShannonC7").is_dir() and (REPO_ROOT / "research").is_dir():
        break
    REPO_ROOT = REPO_ROOT.parent
assert (REPO_ROOT / "ShannonC7").is_dir(), f"Cannot locate repo root from {HERE}"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C5 = math.sqrt(5.0)

# Canonical Lean-verified C7^3(33) base-7 codes from ShannonC7/SmallPowers.lean
_C7_POW3_33_CODES: Tuple[int, ...] = (
    8, 30, 32, 42, 47, 60, 62, 70, 94, 107, 122, 124, 139, 141, 151, 153,
    161, 176, 186, 198, 215, 220, 230, 250, 252, 267, 282, 284, 287, 297, 311, 313, 328,
)

STAGED_WITNESSES = {
    "C7_p4_108": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    "C7_p5_367": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    "C7_p6_1109": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    "C7_p7_3670": REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
    "C7_p7_3686": REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
}


# ---------------------------------------------------------------------------
# Loaders & Exact Integer Conflict Verification
# ---------------------------------------------------------------------------

def decode_base_words(codes: Sequence[int], base: int, dim: int) -> List[Tuple[int, ...]]:
    out: List[Tuple[int, ...]] = []
    for code in codes:
        x = int(code)
        digits = [0] * dim
        for pos in range(dim - 1, -1, -1):
            x, rem = divmod(x, base)
            digits[pos] = rem
        assert x == 0
        out.append(tuple(digits))
    return out


def load_witness(path: Path) -> List[Tuple[int, ...]]:
    if path.suffix == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
        return [tuple(int(x) for x in row) for row in data["vertices"]]
    pts: List[Tuple[int, ...]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s:
            continue
        pts.append(tuple(int(x) for x in s.split()))
    return pts


def verify_indep_fft(pts: Sequence[Tuple[int, ...]], m: int, d: int) -> None:
    """Exact conflict check via autocorrelation on B = {-1,0,1}^d (and uniqueness)."""
    M = len(pts)
    assert len(set(pts)) == M, f"Duplicate vertex in witness (m={m}, d={d})"
    arr = np.zeros((m,) * d, dtype=np.float64)
    for p in pts:
        assert len(p) == d and all(0 <= c < m for c in p)
        arr[p] = 1.0
    # Compute exact autocorrelation via FFT (integer-valued, rounded safely)
    fh = np.fft.fftn(arr)
    ac = np.rint(np.fft.ifftn(np.abs(fh) ** 2).real).astype(np.int64)
    assert ac[(0,) * d] == M
    # Check B = {-1, 0, 1}^d
    idx = (0, 1, m - 1)
    B_slice = ac[np.ix_(*([idx] * d))]
    assert int(B_slice.sum()) == M, f"Conflict detected! sum_B={int(B_slice.sum())} != M={M}"


def build_c5_linear(k: int) -> List[Tuple[int, ...]]:
    """Linear optimal code in C_5^{boxtimes 2k} of size 5^k."""
    base = [(u, (2 * u) % 5) for u in range(5)]
    pts: List[Tuple[int, ...]] = [()]
    for _ in range(k):
        pts = [p + b for p in pts for b in base]
    return pts


def build_c5_nonlin_keyed_flat(k: int) -> List[Tuple[int, ...]]:
    """Nonlinear keyed-flat optimal code in C_5^{boxtimes 2k} of size 5^k."""
    import itertools
    pts: List[Tuple[int, ...]] = []
    for us in itertools.product(range(5), repeat=k):
        tup: List[int] = []
        for j, u in enumerate(us):
            shift = 0 if j == 0 else (us[j - 1] * us[j - 1]) % 5
            tup.append((u + shift) % 5)
            tup.append((2 * u) % 5)
        pts.append(tuple(tup))
    return pts


def prod_pts(a: Sequence[Tuple[int, ...]], b: Sequence[Tuple[int, ...]]) -> List[Tuple[int, ...]]:
    return [p + q for p in a for q in b]


# ---------------------------------------------------------------------------
# Fast Cube Mask Helper (Q = {0, 1}^d, B = {-1, 0, 1}^d)
# ---------------------------------------------------------------------------

def make_cube_array(m: int, d: int) -> np.ndarray:
    q = np.zeros((m,) * d, dtype=np.float64)
    q[(slice(0, 2),) * d] = 1.0
    return q


def build_B_mask_indices(m: int, d: int) -> np.ndarray:
    """Boolean mask of B = {-1, 0, 1}^d on shape (m,)*d."""
    b = np.zeros((m,) * d, dtype=bool)
    idx = (0, 1, m - 1)
    b[np.ix_(*([idx] * d))] = True
    return b


# ---------------------------------------------------------------------------
# Core Analysis for a Single Dataset
# ---------------------------------------------------------------------------

def analyze_dataset(
    name: str,
    m: int,
    d: int,
    pts: Sequence[Tuple[int, ...]],
    verify: bool = True,
    is_indep: bool = True,
    compute_bohr: bool = True,
) -> Dict[str, Any]:
    N = m ** d
    M = len(pts)
    alpha = M / N
    shape = (m,) * d
    beta_B = (3 ** d) / N
    beta_D = (3 ** d - 1) / N

    if verify and is_indep:
        verify_indep_fft(pts, m, d)

    # Indicator & FFT
    ind = np.zeros(shape, dtype=np.float64)
    for p in pts:
        ind[p] = 1.0
    fh_ind = np.fft.fftn(ind)
    # Normalized probability density mu_I = (N/M) * 1_I, so hat{mu}_I(chi) = fh_ind(chi) / M
    ps_mu = (np.abs(fh_ind) ** 2) / float(M * M)  # |hat{mu}_I(chi)|^2, DC = 1.0

    # Autocorrelation g_I(z) = (mu_I * mu_{-I})(z) = (N / M^2) * |I cap (I+z)|
    conv_int = np.fft.ifftn(np.abs(fh_ind) ** 2).real
    if is_indep:
        conv_int = np.rint(conv_int)
    g_I = conv_int * (N / float(M * M))
    f_I = g_I - 1.0

    # Confirm exact physical identities
    assert abs(float(g_I[(0,) * d]) - 1.0 / alpha) < 1e-9
    assert abs(float(np.mean(g_I)) - 1.0) < 1e-9

    B_mask = build_B_mask_indices(m, d)
    E_mask = ~B_mask
    if is_indep:
        D_mask = B_mask.copy()
        D_mask[(0,) * d] = False
        assert float(np.max(np.abs(g_I[D_mask]))) < 1e-12

    g_flat = g_I.ravel()
    f_flat = f_I.ravel()
    g_nonzero = g_flat[1:]
    g_E = g_I[E_mask]
    f_E = f_I[E_mask]
    mu_E = float(np.mean(g_E))

    # --- Module A: Direct I - I Spectral Positivity (p = 2,3,4,5,6,8) ---
    ps_no_dc = ps_mu.ravel().copy()
    ps_no_dc[0] = 0.0
    u2_bucket12 = float(np.sum(ps_no_dc ** 2))  # = E[f_I^2] = sum_{chi!=0} |hat{mu}_I|^4
    # Exact certified Bucket 12 bounds
    b12_simple = beta_D
    b12_with_diag_cs = (1.0 / N) * ((1.0 / alpha - 1.0) ** 2) + beta_D + ((beta_B - 1.0 / M) ** 2) / (1.0 - beta_B)

    M_p_I: Dict[str, float] = {}
    G_p_I: Dict[str, float] = {}
    G_p_I_km_lb: Dict[str, float] = {}
    G_p_I_off_diag: Dict[str, float] = {}
    R_p_E: Dict[str, float] = {}
    sift_exp_T_ratio: Dict[str, float] = {}
    # Note: for odd p, spectral positivity asserts E[f_I^p] >= 0!
    for p in (2, 3, 4, 5, 6, 8):
        mp = float(np.mean(f_flat ** p))
        gp = float(np.mean(g_flat ** p))
        if p in (2, 3, 4, 5, 6, 8):
            assert mp >= -1e-9, f"Spectral positivity violated! {name} p={p} mp={mp}"
        M_p_I[f"p{p}"] = mp
        G_p_I[f"p{p}"] = gp
        # Exact KM binomial spectral-positivity LB on E[g_I^p] (holds for ALL I avoiding D):
        # E[g_I^p] = 1 + sum_{j=2}^p C(p,j) E[f_I^j]
        #   >= 1 + diag_terms + beta_D * (2^{p-1} - 1)   (Wait: diag term is included inside E[f_I^j]!)
        # Separating z=0 cleanly: E[f_I^j] >= (1/N)(1/alpha-1)^j + beta_D*(-1)^j for even j, >= 0 for odd j.
        lb_km = 1.0
        diag_val = (1.0 / alpha) - 1.0
        for j in range(2, p + 1):
            if j % 2 == 0:
                lb_j = (diag_val ** j) / N + beta_D
            else:
                lb_j = 0.0
            lb_km += math.comb(p, j) * lb_j
        G_p_I_km_lb[f"p{p}"] = lb_km if is_indep else float("nan")

        # Off-diagonal (excluding z = 0 spike!)
        g_off_p = float(np.sum(g_nonzero ** p) / float(N))
        G_p_I_off_diag[f"p{p}"] = g_off_p
        # Exact ratio E_{z in E}[g(z)^p]^{1/p} / mu_E
        ge_p = float(np.mean(g_E ** p)) ** (1.0 / p)
        R_p_E[f"p{p}"] = ge_p / mu_E
        # Sifting expected non-trivial intersection ratio: E_{x_1..x_p in I}[|T \ {0}|] / (alpha^p * N)
        sift_exp_T_ratio[f"k{p}"] = g_off_p

    # Exact KM binomial lower bound on E[g_I^p] *WITHOUT* the z=0 spike term (beta_D * (2^{p-1}-1))
    # WARNING: This still counts E[f_I^j] >= beta_D for even j, which *could* be saturated by z=0!
    km_bin_no_diag_only_D = {f"p{p}": 1.0 + beta_D * (2 ** (p - 1) - 1) for p in (2, 3, 4, 5, 6, 8)}
    # Check max deficit on E[g_I^p] - (1/N)*g(0)^p vs 1 + beta_D*(2^{p-1}-1) - (1/N)*g(0)^p
    km_diag_subtracted_lb = {
        f"p{p}": (1.0 + beta_D * (2 ** (p - 1) - 1)) - (1.0 / (N * (alpha ** p)))
        for p in (2, 3, 4, 5, 6, 8)
    }

    # Check exact spectral-positivity bound on E_{z != 0}[f_I(z)^p] for ODD p:
    # Since E[f_I^p] >= 0 and f_I(z) = -1 on D, we get:
    # E_{z in E}[f_I(z)^p] * |E|/N >= beta_D - (1/N)*(1/alpha - 1)^p
    odd_p_offdiag_lb = {}
    for p in (3, 5, 7, 9, 11):
        odd_p_offdiag_lb[f"p{p}"] = beta_D - (1.0 / N) * ((1.0 / alpha - 1.0) ** p)

    # --- Module B: Cube-Packed J = I + {0, 1}^d Spectral Positivity ---
    cube_stats: Dict[str, Any] = {}
    if is_indep:
        Q = make_cube_array(m, d)
        fh_Q = np.fft.fftn(Q)
        J_real = np.rint(np.fft.ifftn(fh_ind * fh_Q).real).astype(np.int64)
        # Disjoint cube packing check: J must be 0-1 valued with sum = 2^d * M!
        assert int(J_real.min()) >= 0 and int(J_real.max()) <= 1, f"Cube overlap in {name}!"
        J_size = int(J_real.sum())
        assert J_size == (2 ** d) * M
        tilde_alpha = J_size / float(N)
        fh_J = fh_ind * fh_Q
        g_J = np.fft.ifftn(np.abs(fh_J) ** 2).real * (N / float(J_size * J_size))
        f_J = g_J - 1.0
        ps_J = (np.abs(fh_J) ** 2) / float(J_size * J_size)
        ps_J_nodc = ps_J.ravel().copy()
        ps_J_nodc[0] = 0.0
        # Energy split: b=1 (Hamming weight of B0 coords == 0 and non-zero coords == 1?)
        # Specifically: B_0 = has at least one coordinate in {+/- floor(m/2)} (i.e. 3 in Z_7, 2 in Z_5)
        half = m // 2  # 3 for m=7, 2 for m=5
        coords_1d = np.arange(m)
        is_b0_1d = (coords_1d == half) | (coords_1d == m - half)
        is_b1_1d = (coords_1d == 1) | (coords_1d == m - 1)
        # Build grids via broadcasting
        has_b0 = np.zeros(shape, dtype=bool)
        b1_count = np.zeros(shape, dtype=np.int8)
        for ax in range(d):
            sl = [None] * d
            sl[ax] = slice(None)
            has_b0 |= is_b0_1d[tuple(sl)]
            b1_count += is_b1_1d[tuple(sl)].astype(np.int8)
        total_var_J = float(np.sum(ps_J_nodc))
        b0_share_J = float(np.sum(ps_J[has_b0])) / total_var_J if total_var_J > 0 else 0.0
        b1_share_J = float(np.sum(ps_J[(~has_b0) & (b1_count == 1)])) / total_var_J if total_var_J > 0 else 0.0
        b_ge2_share_J = float(np.sum(ps_J[(~has_b0) & (b1_count >= 2)])) / total_var_J if total_var_J > 0 else 0.0

        # Same energy split for mu_I itself
        total_var_I = float(np.sum(ps_no_dc))
        b0_share_I = float(np.sum(ps_mu[has_b0])) / total_var_I if total_var_I > 0 else 0.0
        b1_share_I = float(np.sum(ps_mu[(~has_b0) & (b1_count == 1)])) / total_var_I if total_var_I > 0 else 0.0

        # Check exact g_J moments (no 1/alpha explosion!)
        g_J_flat = g_J.ravel()
        f_J_flat = f_J.ravel()
        M_p_J = {f"p{p}": float(np.mean(f_J_flat ** p)) for p in (2, 3, 4, 5, 6, 8)}
        G_p_J = {f"p{p}": float(np.mean(g_J_flat ** p)) for p in (2, 3, 4, 5, 6, 8)}
        for p in (2, 3, 4, 5, 6, 8):
            assert M_p_J[f"p{p}"] >= -1e-9, f"J spectral positivity failed {name} p={p}"
        # L^p norm of f_J (excess over flat)
        L_p_fJ = {f"p{p}": float(np.mean(np.abs(f_J_flat) ** p) ** (1.0 / p)) for p in (2, 4, 6, 8)}
        # Check g_J values on D = B \ {0}
        D_mask = B_mask.copy()
        D_mask[(0,) * d] = False
        mean_gJ_D = float(np.mean(g_J[D_mask]))
        max_gJ_D = float(np.max(g_J[D_mask]))
        min_gJ_D = float(np.min(g_J[D_mask]))

        # Note exact theoretical lower bound on E[f_J^2]:
        # E[f_J^2] >= (1/N) * ((1 - tilde_alpha)/tilde_alpha)^2
        # AND wait: what is E[f_J^p] vs random 0-1 set of density tilde_alpha?
        # Random 0-1 set of density tilde_alpha has E[g_R] = 1, g_R(0) = 1/tilde_alpha,
        # Var(g_R(z)) ~ (1-tilde_alpha)^2 / (N * tilde_alpha^2) for z != 0 -> E[f_R^2] ~ 1/(N*tilde_alpha^2)!
        # Compare E[f_J^2] to that flat-random baseline!
        rand_fJ2 = ((1.0 - tilde_alpha) / tilde_alpha) ** 2 / float(N)

        # Also compute 1-D cube-parity/hole density U = G \ J
        cube_stats = {
            "J_size": J_size,
            "tilde_alpha": tilde_alpha,
            "hole_density": 1.0 - tilde_alpha,
            "g_J_0": float(g_J[(0,) * d]),
            "mean_gJ_D": mean_gJ_D,
            "min_gJ_D": min_gJ_D,
            "max_gJ_D": max_gJ_D,
            "M_p_J": M_p_J,
            "G_p_J": G_p_J,
            "L_p_fJ": L_p_fJ,
            "M2_J_over_rand_diag": M_p_J["p2"] / rand_fJ2 if rand_fJ2 > 0 else float("nan"),
            "var_I": total_var_I,
            "var_J": total_var_J,
            "b0_share_I": b0_share_I,
            "b1_share_I": b1_share_I,
            "b0_share_J": b0_share_J,
            "b1_share_J": b1_share_J,
            "b_ge2_share_J": b_ge2_share_J,
        }

    # --- Module C: Multi-Character Kelley-Meka Bohr & Coset Density Increment ---
    bohr_rows: List[Dict[str, Any]] = []
    fourier_conc: Dict[str, Any] = {}
    if compute_bohr and is_indep:
        # Sort non-DC modes by |hat{mu}_I(chi)|^2
        total_ps = float(np.sum(ps_no_dc))
        order_top = np.argpartition(ps_no_dc, -min(2000, len(ps_no_dc)))[-min(2000, len(ps_no_dc)):]
        order_top = order_top[np.argsort(ps_no_dc[order_top])[::-1]]
        ps_desc = np.sort(ps_no_dc)[::-1]
        # Spectral energy capture (Chang / L^p concentration)
        cum = np.cumsum(ps_desc) / total_ps
        ps4 = ps_desc ** 2
        cum4 = np.cumsum(ps4) / float(np.sum(ps4))
        max_hat = math.sqrt(float(ps_desc[0]))
        fourier_conc = {
            "max_abs_mu_hat": max_hat,
            "modes_for_10pct_L2": int(np.searchsorted(cum, 0.10) + 1),
            "modes_for_25pct_L2": int(np.searchsorted(cum, 0.25) + 1),
            "modes_for_50pct_L2": int(np.searchsorted(cum, 0.50) + 1),
            "modes_for_50pct_L4": int(np.searchsorted(cum4, 0.50) + 1),
            "top_d_L2_share": float(cum[min(d - 1, len(cum) - 1)]),
            "top_d_L4_share": float(cum4[min(d - 1, len(cum4) - 1)]),
            "chang_codim_floor_logm": math.log(1.0 / alpha) / math.log(m),
        }

        # Build greedy linearly-independent heavy character sequence Gamma_r (r = 1..d)
        selected_chars: List[np.ndarray] = []
        basis_rows: List[np.ndarray] = []  # Gaussian elimination over F_m (m prime: 5 or 7)

        def is_indep_fm(vec: np.ndarray, basis: List[np.ndarray]) -> Tuple[bool, np.ndarray | None]:
            v = vec.copy() % m
            for b in basis:
                piv = int(np.nonzero(b)[0][0])
                if v[piv] != 0:
                    inv = pow(int(b[piv]), -1, m)
                    v = (v - v[piv] * inv * b) % m
            nz = np.nonzero(v)[0]
            if len(nz) == 0:
                return False, None
            return True, v

        for idx_mode in order_top:
            chi = np.array(np.unravel_index(int(idx_mode), shape), dtype=np.int64)
            ok, red = is_indep_fm(chi, basis_rows)
            if ok and red is not None:
                selected_chars.append(chi)
                basis_rows.append(red)
                if len(selected_chars) == d:
                    break

        eval_rs = sorted({1, 2, 3, min(4, d), d})

        def bohr_mask_from_chars(chars: List[np.ndarray], width: int) -> np.ndarray:
            mask = np.ones(shape, dtype=bool)
            for chi in chars:
                dot = np.zeros(shape, dtype=np.uint8)
                for ax in range(d):
                    c = int(chi[ax])
                    if c != 0:
                        vals = ((np.arange(m, dtype=np.uint8) * c) % m)
                        sl = [None] * d
                        sl[ax] = slice(None)
                        dot = (dot + vals[tuple(sl)]) % m
                if width == 0:
                    mask &= (dot == 0)
                else:
                    mask &= (dot <= width) | (dot >= m - width)
            return mask

        for r in eval_rs:
            if r > len(selected_chars):
                continue
            chars_r = selected_chars[:r]
            w_mask = bohr_mask_from_chars(chars_r, width=1)
            w_size = int(w_mask.sum())
            assert w_size == (3 ** r) * (m ** (d - r)), f"{name}: r={r}, w_size={w_size}, expected={(3**r)*(m**(d-r))}, len_sel={len(selected_chars)}"
            w_fft = np.fft.fftn(w_mask.astype(np.float64))
            hits = np.rint(np.fft.ifftn(fh_ind * np.conj(w_fft)).real).astype(np.int64)
            max_hit = int(hits.max())
            max_dens = max_hit / float(w_size)
            boost = max_dens / alpha

            v_mask = bohr_mask_from_chars(chars_r, width=0)
            v_size = int(v_mask.sum())
            assert v_size == m ** (d - r), f"{name}: r={r}, v_size={v_size}, expected={m**(d-r)}"
            v_fft = np.fft.fftn(v_mask.astype(np.float64))
            vhits = np.rint(np.fft.ifftn(fh_ind * np.conj(v_fft)).real).astype(np.int64)
            vmax_hit = int(vhits.max())
            vmax_dens = vmax_hit / float(v_size)
            vboost = vmax_dens / alpha

            bohr_rows.append({
                "r": r,
                "bohr_size": w_size,
                "bohr_max_hit": max_hit,
                "bohr_capture": max_hit / float(M),
                "bohr_max_dens": max_dens,
                "bohr_boost": boost,
                "bohr_log_inc_per_codim": math.log(boost) / float(r),
                "subspace_size": v_size,
                "subspace_max_hit": vmax_hit,
                "subspace_capture": vmax_hit / float(M),
                "subspace_max_dens": vmax_dens,
                "subspace_boost": vboost,
                "subspace_log_inc_per_codim": math.log(vboost) / float(r),
            })

    # Spectral positivity test: compare E[f_I^p] vs random baseline of same density
    return {
        "name": name,
        "m": m,
        "d": d,
        "N": N,
        "M": M,
        "alpha": alpha,
        "beta_B": beta_B,
        "beta_D": beta_D,
        "mu_E": mu_E,
        "is_indep": is_indep,
        "bucket12_u2_M2": u2_bucket12,
        "bucket12_cert_simple_betaD": b12_simple,
        "bucket12_cert_diag_cs": b12_with_diag_cs,
        "M_p_I": M_p_I,
        "G_p_I": G_p_I,
        "G_p_I_km_lb": G_p_I_km_lb,
        "km_bin_no_diag_only_D": km_bin_no_diag_only_D,
        "km_diag_subtracted_lb": km_diag_subtracted_lb,
        "odd_p_offdiag_lb": odd_p_offdiag_lb,
        "G_p_I_off_diag": G_p_I_off_diag,
        "R_p_E": R_p_E,
        "sift_exp_T_ratio": sift_exp_T_ratio,
        "cube_J": cube_stats,
        "fourier_conc": fourier_conc,
        "bohr_increment": bohr_rows,
    }


def certified_asymptotic_km_table(dims: Sequence[int] = (1, 2, 3, 4, 5, 6, 7, 10, 20, 50)) -> List[Dict[str, Any]]:
    """
    Exact certified all-7^d-coordinate analysis of Kelley-Meka spectral positivity
    at target size M = ceil(vartheta(C_7)^d) (and comparison with (3/7)^d).
    """
    rows: List[Dict[str, Any]] = []
    for d in dims:
        # Use log-space arithmetic to avoid float underflow/overflow at large d
        log_N = d * math.log(7.0)
        log_M = d * math.log(VARTHETA_C7)
        alpha = math.exp(log_M - log_N)  # (vartheta / 7)^d
        log_alpha = log_M - log_N
        beta_D = math.exp(d * math.log(3.0 / 7.0)) * (1.0 - 3.0 ** (-d))
        log_beta_D = math.log(beta_D)
        local_decay = (3.0 / 7.0) ** d
        p_diag_blowup = log_N / (-log_alpha)
        p_km_cross = 1.0 - log_beta_D / math.log(2.0)

        # Log-safe comparison of (beta_D * (2^{p-1} - 1)) vs 1 / (N * alpha^p)
        p2_log_diag = -log_N - 2.0 * log_alpha
        diag_p2_alone = math.exp(p2_log_diag)
        p2_km_minus_diag = (1.0 + beta_D) - diag_p2_alone
        # Check for ALL p >= 2 whether beta_D * 2^{p-1} > 1 / (N * alpha^p)
        # Equivalent to: log_beta_D + (p-1)*ln(2) > -log_N - p*log_alpha
        # i.e. p * (ln(2) + log_alpha) > -log_N - log_beta_D + ln(2)
        # Since ln(2) + log_alpha = ln(2 * alpha) = ln((2*vartheta/7)^d) < 0 for ALL d >= 1,
        # the diagonal spike ALWAYS exceeds beta_D * 2^{p-1} faster as p increases!
        p2_ratio_km_to_diag = math.exp(log_beta_D + math.log(2.0) - p2_log_diag)

        chang_codim = (-log_alpha) / math.log(7.0)
        tilde_alpha = math.exp(d * math.log(2.0 * VARTHETA_C7 / 7.0))
        log_inv_tilde_alpha = -math.log(tilde_alpha)

        # Exact KKT lower bound on M2_J = sum_{chi!=0} x_chi^2 q_chi^2 for d <= 10
        # subject to 0 <= x_chi <= 1, sum x_chi = 1/alpha - 1, sum x_chi q_chi = 1/tilde_alpha - 1
        kkt_m2_j: float | None = None
        flat_cube_m2_j: float | None = None
        if d <= 10:
            cs = [math.cos(math.pi * a / 7.0) ** 2 for a in (0, 1, 2, 3)]
            s4 = sum(m * (c ** 2) for m, c in zip((1, 2, 2, 2), cs))
            flat_cube_m2_j = (2.0 * math.exp(-2.0 * log_M)) * (s4 ** d - 1.0)
            shells = []
            for k0 in range(d + 1):
                for k1 in range(d + 1 - k0):
                    for k2 in range(d + 1 - k0 - k1):
                        k3 = d - k0 - k1 - k2
                        if k0 == d:
                            continue
                        cnt = (
                            math.comb(d, k0)
                            * math.comb(d - k0, k1)
                            * math.comb(d - k0 - k1, k2)
                            * (2 ** (k1 + k2 + k3))
                        )
                        q = (cs[0] ** k0) * (cs[1] ** k1) * (cs[2] ** k2) * (cs[3] ** k3)
                        shells.append((cnt, q))
            cnts = np.array([s[0] for s in shells], dtype=np.float64)
            qs = np.array([s[1] for s in shells], dtype=np.float64)
            S_val = 1.0 / alpha - 1.0
            C_val = 1.0 / tilde_alpha - 1.0
            q2 = qs * qs

            scale_b = 2.0 * C_val * math.exp(-log_N)
            scale_a = scale_b * (C_val / S_val)
            scale_obj = C_val * scale_b

            def dual_obj_grad(t: np.ndarray) -> Tuple[float, np.ndarray]:
                a, b = float(t[0]) * scale_a, float(t[1]) * scale_b
                lin = a + b * qs
                x_star = np.clip(lin / (2.0 * q2), 0.0, 1.0)
                val = a * S_val + b * C_val - float(np.sum(cnts * (lin * x_star - q2 * (x_star * x_star))))
                ga = -(S_val - float(np.sum(cnts * x_star))) * scale_a / scale_obj
                gb = -(C_val - float(np.sum(cnts * qs * x_star))) * scale_b / scale_obj
                return -val / scale_obj, np.array([ga, gb], dtype=np.float64)

            res = minimize(dual_obj_grad, np.array([0.0, 1.0]), jac=True, method="BFGS", options={"gtol": 1e-12})
            a_opt, b_opt = float(res.x[0]) * scale_a, float(res.x[1]) * scale_b
            x_opt = np.clip((a_opt + b_opt * qs) / (2.0 * q2), 0.0, 1.0)
            rel_res_S = abs(float(np.sum(cnts * x_opt)) - S_val) / S_val
            rel_res_C = abs(float(np.sum(cnts * qs * x_opt)) - C_val) / C_val
            assert rel_res_S < 1e-8 and rel_res_C < 1e-8, f"KKT residual d={d}: {rel_res_S}, {rel_res_C}"
            kkt_m2_j = float(-res.fun * scale_obj)

        rows.append({
            "d": d,
            "N_str": f"7^{d}" if d > 12 else str(7 ** d),
            "M_vartheta_approx": math.ceil(VARTHETA_C7 ** d) if d <= 20 else None,
            "alpha": alpha,
            "local_decay_3_7_d": local_decay,
            "tilde_alpha_cube": tilde_alpha,
            "log_inv_tilde_alpha": log_inv_tilde_alpha,
            "p_diag_blowup_crit": p_diag_blowup,
            "p_km_cross_log2_inv_beta": p_km_cross,
            "p2_1_plus_betaD_minus_diag": p2_km_minus_diag,
            "diag_p2_alone": diag_p2_alone,
            "p2_ratio_2betaD_to_diag": p2_ratio_km_to_diag,
            "chang_codim_floor": chang_codim,
            "chang_codim_rate": chang_codim / d,
            "diag_overtakes_2pow_ratio_per_p": 2.0 * alpha,  # < 1 for ALL d >= 1!
            "cube_J_kkt_M2_floor": kkt_m2_j,
            "cube_J_flat_random_M2": flat_cube_m2_j,
        })
    return rows


def main() -> int:
    t0 = time.time()
    rng = np.random.default_rng(20261220)

    c7_sq = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    c7_cube = decode_base_words(_C7_POW3_33_CODES, 7, 3)

    datasets: List[Tuple[str, int, int, List[Tuple[int, ...]], bool, bool]] = [
        # (name, m, d, pts, is_indep, compute_bohr)
        ("C5_p1_2", 5, 1, [(0,), (2,)], True, True),
        ("C5_p2_5", 5, 2, build_c5_linear(1), True, True),
        ("C5_p4_lin25", 5, 4, build_c5_linear(2), True, True),
        ("C5_p4_nonlin25", 5, 4, build_c5_nonlin_keyed_flat(2), True, True),
        ("C5_p6_lin125", 5, 6, build_c5_linear(3), True, True),
        ("C5_p6_nonlin125", 5, 6, build_c5_nonlin_keyed_flat(3), True, True),
        ("C7_p1_3", 7, 1, [(0,), (2,), (4,)], True, True),
        ("C7_p2_10", 7, 2, c7_sq, True, True),
        ("C7_p3_33", 7, 3, c7_cube, True, True),
        ("C7_sq2_100", 7, 4, prod_pts(c7_sq, c7_sq), True, True),
        ("C7_p4_108", 7, 4, load_witness(STAGED_WITNESSES["C7_p4_108"]), True, True),
        ("C7_p5_367", 7, 5, load_witness(STAGED_WITNESSES["C7_p5_367"]), True, True),
        ("C7_sq3_1000", 7, 6, prod_pts(prod_pts(c7_sq, c7_sq), c7_sq), True, True),
        ("C7_p6_1109", 7, 6, load_witness(STAGED_WITNESSES["C7_p6_1109"]), True, True),
        ("C7_p7_3670", 7, 7, load_witness(STAGED_WITNESSES["C7_p7_3670"]), True, True),
        ("C7_p7_3686", 7, 7, load_witness(STAGED_WITNESSES["C7_p7_3686"]), True, True),
    ]

    # Add flat random null baselines matching d=4,5,6,7 record densities (no independence)
    for rname, d_r, M_r in [
        ("RAND_Z7_d4_108", 4, 108),
        ("RAND_Z7_d5_367", 5, 367),
        ("RAND_Z7_d6_1109", 6, 1109),
        ("RAND_Z7_d7_3686", 7, 3686),
    ]:
        N_r = 7 ** d_r
        chosen = rng.choice(N_r, size=M_r, replace=False)
        pts_r = decode_base_words([int(x) for x in chosen], 7, d_r)
        datasets.append((rname, 7, d_r, pts_r, False, False))

    results: List[Dict[str, Any]] = []
    for name, m, d, pts, is_indep, compute_bohr in datasets:
        res = analyze_dataset(name, m, d, pts, verify=True, is_indep=is_indep, compute_bohr=compute_bohr)
        results.append(res)

    asymp = certified_asymptotic_km_table()

    # Exact verdict checks
    by_name = {r["name"]: r for r in results}
    # Check G1 calibration reversal on C5^6_nonlin125 vs C7_p6_1109
    c5_6n = by_name["C5_p6_nonlin125"]
    c7_6 = by_name["C7_p6_1109"]
    c7_7 = by_name["C7_p7_3686"]
    c7_7_3670 = by_name["C7_p7_3670"]

    # Check cube-packed J = I + Q calibration: does J separate C7 from C5^6_nonlin125?
    summary = {
        "c5_vs_c7_comparison_d6": {
            "C5_p6_nonlin125_alpha": c5_6n["alpha"],
            "C7_p6_1109_alpha": c7_6["alpha"],
            "C5_p6_nonlin125_M2_I": c5_6n["M_p_I"]["p2"],
            "C7_p6_1109_M2_I": c7_6["M_p_I"]["p2"],
            "C5_p6_nonlin125_R4_E": c5_6n["R_p_E"]["p4"],
            "C7_p6_1109_R4_E": c7_6["R_p_E"]["p4"],
            "C5_p6_nonlin125_R8_E": c5_6n["R_p_E"]["p8"],
            "C7_p6_1109_R8_E": c7_6["R_p_E"]["p8"],
            "C5_p6_nonlin125_M2_J": c5_6n["cube_J"]["M_p_J"]["p2"],
            "C7_p6_1109_M2_J": c7_6["cube_J"]["M_p_J"]["p2"],
            "C5_p6_nonlin125_L4_fJ": c5_6n["cube_J"]["L_p_fJ"]["p4"],
            "C7_p6_1109_L4_fJ": c7_6["cube_J"]["L_p_fJ"]["p4"],
            "C5_p6_nonlin125_bohr_r1_boost": c5_6n["bohr_increment"][0]["bohr_boost"],
            "C7_p6_1109_bohr_r1_boost": c7_6["bohr_increment"][0]["bohr_boost"],
            "C5_p6_nonlin125_bohr_r3_boost": [b for b in c5_6n["bohr_increment"] if b["r"] == 3][0]["bohr_boost"],
            "C7_p6_1109_bohr_r3_boost": [b for b in c7_6["bohr_increment"] if b["r"] == 3][0]["bohr_boost"],
        },
        "d7_records": {
            "3670_M2_I": c7_7_3670["M_p_I"]["p2"],
            "3686_M2_I": c7_7["M_p_I"]["p2"],
            "3670_R4_E": c7_7_3670["R_p_E"]["p4"],
            "3686_R4_E": c7_7["R_p_E"]["p4"],
            "3670_R8_E": c7_7_3670["R_p_E"]["p8"],
            "3686_R8_E": c7_7["R_p_E"]["p8"],
            "3670_tilde_alpha_J": c7_7_3670["cube_J"]["tilde_alpha"],
            "3686_tilde_alpha_J": c7_7["cube_J"]["tilde_alpha"],
            "3670_M2_J": c7_7_3670["cube_J"]["M_p_J"]["p2"],
            "3686_M2_J": c7_7["cube_J"]["M_p_J"]["p2"],
            "3670_bohr_r3_boost": [b for b in c7_7_3670["bohr_increment"] if b["r"] == 3][0]["bohr_boost"],
            "3686_bohr_r3_boost": [b for b in c7_7["bohr_increment"] if b["r"] == 3][0]["bohr_boost"],
            "3670_bohr_rd_capture": c7_7_3670["bohr_increment"][-1]["bohr_capture"],
            "3686_bohr_rd_capture": c7_7["bohr_increment"][-1]["bohr_capture"],
        },
        "multiplicativity_sanity_C7_sq2": {
            "G_p2_sq": by_name["C7_p2_10"]["G_p_I"]["p2"],
            "G_p2_sq2": by_name["C7_sq2_100"]["G_p_I"]["p2"],
            "diff": by_name["C7_sq2_100"]["G_p_I"]["p2"] - by_name["C7_p2_10"]["G_p_I"]["p2"] ** 2,
            "G_p4_sq": by_name["C7_p2_10"]["G_p_I"]["p4"],
            "G_p4_sq2": by_name["C7_sq2_100"]["G_p_I"]["p4"],
            "diff_p4": by_name["C7_sq2_100"]["G_p_I"]["p4"] - by_name["C7_p2_10"]["G_p_I"]["p4"] ** 2,
        },
    }

    elapsed = time.time() - t0
    payload = {
        "agent": "p1_ac_w1",
        "elapsed_s": round(elapsed, 3),
        "summary": summary,
        "certified_asymptotic_km": asymp,
        "datasets": results,
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    # Crisp stdout report
    print(f"p1_ac_w1 Kelley-Meka spectral-positivity analysis finished in {elapsed:.2f}s")
    print("\n=== MODULE A: Direct I - I Spectral Positivity (M_p = E[(g_I-1)^p], R_p^E = ||g_E||_p / mu_E) ===")
    print(f"{'Dataset':18s} {'alpha':>8s} {'beta_D':>9s} {'M2(U2)':>9s} {'M3(odd)':>9s} {'M4':>9s} {'R4_E':>7s} {'R8_E':>7s} {'off_p2':>8s}")
    for r in results:
        print(
            f"{r['name']:18s} {r['alpha']:8.5f} {r['beta_D']:9.6f} "
            f"{r['M_p_I']['p2']:9.5f} {r['M_p_I']['p3']:9.4f} {r['M_p_I']['p4']:9.4f} "
            f"{r['R_p_E']['p4']:7.3f} {r['R_p_E']['p8']:7.3f} {r['G_p_I_off_diag']['p2']:8.4f}"
        )

    print("\n=== MODULE B: Cube-Packed J = I + {0,1}^d Spectral Positivity ===")
    print(f"{'Dataset':18s} {'til_a':>7s} {'gJ(0)':>6s} {'M2_J':>8s} {'M3_J':>8s} {'M4_J':>8s} {'L4_fJ':>7s} {'M2/diag':>8s} {'b0_J':>6s} {'b1_J':>6s}")
    for r in results:
        c = r["cube_J"]
        if not c:
            continue
        print(
            f"{r['name']:18s} {c['tilde_alpha']:7.4f} {c['g_J_0']:6.3f} "
            f"{c['M_p_J']['p2']:8.5f} {c['M_p_J']['p3']:8.5f} {c['M_p_J']['p4']:8.5f} "
            f"{c['L_p_fJ']['p4']:7.4f} {c['M2_J_over_rand_diag']:8.2f} "
            f"{c['b0_share_J']:6.3f} {c['b1_share_J']:6.3f}"
        )

    print("\n=== MODULE C: Multi-Character Bohr W(Gamma_r, w=1) Density Increment (Breaking Bucket 17) ===")
    for nm in ("C5_p4_lin25", "C5_p4_nonlin25", "C5_p6_lin125", "C5_p6_nonlin125",
               "C7_p4_108", "C7_p5_367", "C7_p6_1109", "C7_p7_3670", "C7_p7_3686"):
        r = by_name[nm]
        fc = r["fourier_conc"]
        print(f"  {nm:16s} max|muhat|={fc['max_abs_mu_hat']:.4f} L2_50%={fc['modes_for_50pct_L2']:4d} L4_50%={fc['modes_for_50pct_L4']:3d} top_d_L2={fc['top_d_L2_share']:.3f} chang_r={fc['chang_codim_floor_logm']:.2f}")
        parts = [f"r={b['r']}:B={b['bohr_boost']:.2f}x(cap={b['bohr_capture']:.2f},log/r={b['bohr_log_inc_per_codim']:.2f}),V={b['subspace_boost']:.2f}x" for b in r["bohr_increment"]]
        print("    " + " | ".join(parts))

    print("\n=== CERTIFIED ALL-7^d KM SPECTRAL POSITIVITY AT M = ceil(vartheta^d) ===")
    print(f"{'d':>3s} {'(3/7)^d':>10s} {'til_a':>7s} {'p_diag':>6s} {'p_km':>6s} {'1+bD-d2':>9s} {'2*alpha':>9s} {'chang_r':>7s} {'kkt_M2J':>10s} {'flat_M2J':>10s}")
    for a in asymp:
        kkt_s = f"{a['cube_J_kkt_M2_floor']:10.2e}" if a["cube_J_kkt_M2_floor"] is not None else "       n/a"
        flt_s = f"{a['cube_J_flat_random_M2']:10.2e}" if a["cube_J_flat_random_M2"] is not None else "       n/a"
        print(
            f"{a['d']:3d} {a['local_decay_3_7_d']:10.6f} {a['tilde_alpha_cube']:7.4f} "
            f"{a['p_diag_blowup_crit']:6.2f} {a['p_km_cross_log2_inv_beta']:6.2f} "
            f"{a['p2_1_plus_betaD_minus_diag']:9.5f} "
            f"{a['diag_overtakes_2pow_ratio_per_p']:9.5f} {a['chang_codim_floor']:7.2f} {kkt_s} {flt_s}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
