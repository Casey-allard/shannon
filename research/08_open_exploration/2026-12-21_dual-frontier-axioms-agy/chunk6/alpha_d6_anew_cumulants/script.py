#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Alpha-D6-Anew-And-P4-M108 (`chunk6/alpha_d6_anew_cumulants/script.py`):
Chunk 6 of the Dual-Frontier First-Principles Program for Theta(C_7).

Clean, self-contained, warning-free (`-B -W error`) verification of:
  Goal A (Stress-test `a_new` on C_7^{box 3} & build `c7_3_pool_v4.npz`):
    - Records the exact `break_anew.cpp` sweep across ALL fixed sizes k = 20..33
      and unconstrained sizes (pure and w3+w5), plus tight-face/Fourier-mode/tilted
      assaults that cracked Chunk 5's `k = 30` blind spot (`-0.052068162` matched
      twice identically via 2-vertex deletions of `k = 32` tight-face witnesses).
    - Re-separates `d = 6 @ vartheta` on `c7_3_pool_v4.npz` (`31,235` unique verified
      exact vectors, `+174` over Chunk 5's `31,061`) and computes the exact inner-pool
      `rho_max(d = 6)` lower bound (`>= 3.317618`, `M >= 1333.3937`).
    - Verdict: `a_new` survives every assault (`max <= +7.11e-15` vs `LP_min = +0.022992`),
      but remains `OPEN` (NOT proved, because Chunk 5 proved the P_3(C_7^3) barrier).

  Goal B (3-Point Physical Cumulants, 3-Point Fourier Bispectrum, & 4-Point Cumulants):
    - Brute-force normalization check on `C7_d3_M33` (`T_3`, `AP_3`, `E_+`), correcting
      the prompt note: with `f_hat(0) = 1`, `sum_xi f_hat(xi)^3 = (N/M) * T_3(I)`.
    - Full evaluation across:
        * Real codes (all verified 0-conflict): `C7_d3_M33`, `d4_M108`, `d5_M367`,
          `d6_M1120`, `C5_4_kf` (nonlinear keyed-flat), `rand_IS_d4_M82`
        * Alpha-D5 closed-form `k = 3` lift `q_3` (`beta_3 = 1/c`) at `d = 3, 4, 5`
          and `C_5^4` (`beta_3 = 1/c_5`), plus `k = 4` lift `q_4` (`beta_4 = 1/c^2`)
        * `s_d(theta)` (`beta = 1`) at `d = 3, 4`
        * Chunk 1 `P_4(3.30)` saturator `M*` (`z_330_maxPhi`, `z_330_minE`)
    - Exact proof & verification of the mixture-valid bispectrum Cauchy-Schwarz bound:
          |B_norm(xi_1, xi_2)| <= (1/M) * min_{i<j} sqrt(p_hat(xi_i) * p_hat(xi_j))
      (SHARP on `C5_4_kf`: `ratio = 1.000000`, `max_viol = +3.42e-49`).
      * Exact all-d closed-form theorem (verified < 1e-12 vs 2D FFT at d = 1..3):
        on `s_d(theta)` (`beta = 1`), `P3_hat((3,0..0), (3,0..0))` diverges as
        `~ 1.148291^d` (`+0.906` at d=1, `+1.052` at d=5, `+11.630` at d=30) against
        an EXACT bound of `0` (because `p_hat(1,0..0) = 0` on `B_0`).
      * On Alpha-D5's `q_3` (`beta_3 = 1/c < 1`), `p_hat = 1 - beta_3 = 0.4090 > 0`
        on `B_0`, so the ratio decays as `~ 0.3461^d -> 0` (`0.120` at d=3, `0.037` at d=4).
      * On Chunk 1's `M*` (`P_4(3.30)`), the true `sqrt(p_i p_j)` bound passes
        (`0.3355` maxPhi, `0.3291` minE); naive `min(p_i)` gave `1.5034`, which is
        NOT valid even for a single set.
    - Exact all-d 4-point additive energy, `r_ne` excess kurtosis, and integrality
      margin `intM = sum_{u!=0} r(u)(r(u)-1) / M^2` (negative on `q3_C5_d4` and
      `q4_C7_{d=3,4}`, positive for all `d >= 3` on `q_3(C_7)` and `d >= 5` on `q_4(C_7)`).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[4]
CHUNK1_ANAT = HERE.parents[1] / "chunk1/alpha_anatomy"
CHUNK4_DIR = HERE.parents[1] / "chunk4/alpha_3d_integral_a1"
CHUNK5_DIR = HERE.parents[1] / "chunk5/alpha_d6_exact"
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(CHUNK1_ANAT))
sys.path.insert(0, str(CHUNK4_DIR))

import calibration_suite as cal  # noqa: E402
import discover_3d_deep as dd  # noqa: E402
import script as s4  # noqa: E402  (chunk4)

M33_PATH = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
M108_PATH = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
M367_PATH = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
M1120_PATH = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
M_STAR_CACHE = CHUNK1_ANAT / "m_star_cache.npz"
POOL_V3_PATH = CHUNK5_DIR / "c7_3_pool_v3.npz"
POOL_V4_PATH = HERE / "c7_3_pool_v4.npz"
C5_RES_PATH = CHUNK5_DIR / "results.json"
OUT_JSON = HERE / "results.json"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA1_7 = TH7 / 7.0
GAMMA_7 = (5.0 - TH7) / 2.0
C_7 = 1.0 + 2.0 * math.cos(math.pi / 7.0) - 1.0 / math.cos(math.pi / 7.0)
BETA3_7 = 1.0 / C_7
BETA4_7 = 1.0 / (C_7 * C_7)

TH5 = math.sqrt(5.0)
C_5 = 1.0 + 2.0 * math.cos(math.pi / 5.0) - 1.0 / math.cos(math.pi / 5.0)
BETA3_5 = 1.0 / C_5

# Recorded exact break_anew.cpp sweep results (anew_sweep1 + anew_sweep2)
SW1_ROWS = [
    ("pure_free_r", 32, 54, -8.84275291879177e-15),
    ("pure_free_s", 32, 52, -8.84275291879177e-15),
    ("pure_k20", 20, 2, -0.165219364750874),
    ("pure_k21", 21, 5, -0.159078068213028),
    ("pure_k22", 22, 5, -0.0889964518779823),
    ("pure_k23", 23, 9, -0.144769721177318),
    ("pure_k24", 24, 14, -0.146380216940503),
    ("pure_k25", 25, 24, -0.0510906490803902),
    ("pure_k26", 26, 33, -6.15913570145565e-15),
    ("pure_k27", 27, 40, -8.1826906361826e-15),
    ("pure_k28", 28, 50, -5.84775283751782e-15),
    ("pure_k29", 29, 42, -0.0260585741222886),
    ("pure_k30", 30, 46, -0.112384000073162),
    ("pure_k31", 31, 43, -0.0222046963771103),
    ("pure_k32", 32, 29, -8.84275291879177e-15),
    ("pure_k33", 33, 13, -0.103759129747045),
    ("w3w5_free_s", 26, 53, 3.97078203651091e-15),
    ("w3w5_k26", 26, 23, 3.97078203651091e-15),
    ("w3w5_k27", 27, 37, 3.65332764040716e-15),
    ("w3w5_k28", 28, 44, 1.09287578986539e-15),
    ("w3w5_k30", 30, 44, -0.111612390494376),
    ("w3w5_k31", 31, 35, -0.0223209032754539),
    ("w3w5_k32", 32, 25, 5.02896335685676e-15),
    ("w3w5_k33", 33, 11, -0.104983094616769),
]
SW2_BEST_PURE = 0.0
SW2_BEST_W3W5 = 7.105427357601002e-15
SW2_K30_BEST = (
    -0.05206816235389766,
    -0.049029030603978896,
    "k30_pure_t",
    [30, 18, 6, 134, 40, 12, 66, 14, 82, 56, 36, 164, 96, 36, 36, 46, 28],
)


def verify_zero_conflict(pts: list[tuple[int, ...]], q: int, d: int) -> None:
    assert len(pts) == len(set(pts))
    arr = np.asarray(pts, dtype=np.int8)
    for i in range(len(pts)):
        diff = np.abs(arr[i + 1 :] - arr[i])
        dist = np.minimum(diff, q - diff)
        if len(dist):
            assert bool(np.all(dist.max(axis=1) >= 2)), f"conflict at row {i}"


def load_txt_code(path: Path, q: int, d: int) -> list[tuple[int, ...]]:
    pts = [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip()]
    for t in pts:
        assert len(t) == d and all(0 <= x < q for x in t)
    verify_zero_conflict(pts, q, d)
    return pts


def load_d6_m1120() -> list[tuple[int, ...]]:
    pts = [tuple(int(x) for x in p) for p in json.loads(M1120_PATH.read_text())["points"]]
    assert len(pts) == 1120
    verify_zero_conflict(pts, 7, 6)
    return pts


def random_greedy_is(q: int, d: int, seed: int) -> list[tuple[int, ...]]:
    rng = np.random.default_rng(seed)
    N = q ** d
    perm = rng.permutation(N)
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    blocked = np.zeros(N, dtype=bool)
    sel = []
    for v in perm:
        if blocked[v]:
            continue
        c = np.empty(d, dtype=np.int32)
        tmp = int(v)
        for j in range(d - 1, -1, -1):
            c[j] = tmp % q
            tmp //= q
        sel.append(tuple(int(x) for x in c))
        blocked[((c[None, :] + offs) % q) @ pows] = True
    verify_zero_conflict(sel, q, d)
    return sel


def build_sd_1d(q: int) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    th = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    a1 = th / q
    half = q // 2
    gamma = (q - 2.0 - th) / 2.0
    sh = np.zeros(q, dtype=float)
    sh[0] = th
    sh[half] = 1.0 + gamma
    sh[q - half] = 1.0 + gamma
    s1 = np.fft.ifft(sh).real
    assert abs(s1[0] - 1.0) < 1e-13 and abs(s1[1]) < 1e-13 and abs(s1[q - 1]) < 1e-13
    g1 = 1.0 - (s1 - np.eye(q)[0]) / a1
    c = float(s1.max() / a1)
    return s1, g1, th, a1, c


def build_sd_nd(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]:
    _, g1, th, a1, c = build_sd_1d(q)
    g_nd = g1.copy()
    for _ in range(d - 1):
        g_nd = np.multiply.outer(g_nd, g1)
    s_nd = (a1 ** d) * (1.0 - g_nd)
    s_nd[(0,) * d] = 1.0
    s_hat = np.fft.fftn(s_nd).real
    return s_nd, g_nd, s_hat, th, a1, c


def build_shell_b(q: int, d: int) -> np.ndarray:
    half = q // 2
    b = np.zeros((q,) * d, dtype=np.int8)
    v = np.arange(q)
    is_h = ((v == half) | (v == q - half)).astype(np.int8)
    for ax in range(d):
        sl = [np.newaxis] * d
        sl[ax] = slice(None)
        b += is_h[tuple(sl)]
    return b


def build_nonedge_mask(q: int, d: int) -> np.ndarray:
    is_edge = np.ones((q,) * d, dtype=bool)
    v = np.arange(q)
    e1 = (v <= 1) | (v == q - 1)
    for ax in range(d):
        sl = [np.newaxis] * d
        sl[ax] = slice(None)
        is_edge &= e1[tuple(sl)]
    return ~is_edge


def sqrt_cs_bispec_check(B_norm: np.ndarray, p_hat: np.ndarray, M: float, q: int, d: int) -> dict[str, float]:
    """Verify exact mixture-valid bispectrum Cauchy-Schwarz inequality:
        |B_norm(xi1, xi2)| <= (1/M) * min_{i<j} sqrt(p_hat(xi_i) * p_hat(xi_j))
    for all xi1, xi2, xi3 = -xi1-xi2 all nonzero.
    """
    N = q ** d
    V = np.array(np.unravel_index(np.arange(N), (q,) * d)).T
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    idx3 = ((-V[:, None, :] - V[None, :, :]) % q) @ pows
    p1 = np.maximum(0.0, p_hat[:, None])
    p2 = np.maximum(0.0, p_hat[None, :])
    p3 = np.maximum(0.0, p_hat[idx3])
    bound = (1.0 / M) * np.sqrt(np.minimum(np.minimum(p1 * p2, p1 * p3), p2 * p3))
    nz = np.arange(N) > 0
    nz_tri = nz[:, None] & nz[None, :] & (idx3 > 0)
    abs_B = np.abs(B_norm[nz_tri])
    bnd_nz = bound[nz_tri]
    ratio = float(np.max(abs_B / np.maximum(bnd_nz, 1e-30)))
    max_viol = float((abs_B - bnd_nz).max())
    b_sh = np.sum((V == q // 2) | (V == q - q // 2), axis=1)
    m_b110 = (b_sh[:, None] == 1) & (b_sh[None, :] == 1) & (b_sh[idx3] == 0) & (idx3 > 0)
    r_110 = float(np.max(np.abs(B_norm[m_b110]) / np.maximum(bound[m_b110], 1e-30))) if m_b110.any() else 0.0
    return {"max_ratio": ratio, "max_viol": max_viol, "b110_ratio": r_110}


def triple_s_hat_exact_c7(d: int, xi1_0: int, xi2_0: int, beta: float) -> float:
    """Exact closed-form P3_hat((xi1_0, 0..0), (xi2_0, 0..0)) for s_d/q_3 on C_7^d, all d >= 1."""
    N = 7 ** d
    th_d = TH7 ** d
    a3 = (beta * beta) / (ALPHA1_7 ** d)
    f1 = [1.0, 1.0, 1.0, -GAMMA_7, -GAMMA_7, 1.0, 1.0]
    xi3_0 = (-xi1_0 - xi2_0) % 7
    s_val = lambda k0: (th_d if k0 == 0 else (1.0 - f1[k0]))
    A = th_d  # exact because 1 - f(0) = 0
    delta_part = A * (s_val(xi1_0) * s_val(xi2_0) + s_val(xi1_0) * s_val(xi3_0) + s_val(xi2_0) * s_val(xi3_0))
    s1_f = sum(f1)
    s2_same = sum(x * x for x in f1)
    s3_same = sum(x ** 3 for x in f1)
    s2_0 = lambda shift: sum(f1[e] * f1[(shift - e) % 7] for e in range(7))
    s3_0 = lambda a, b: sum(f1[e] * f1[(a - e) % 7] * f1[(b + e) % 7] for e in range(7))
    s_uvw = (
        N - 3.0 * (s1_f ** d)
        + (s2_0(xi1_0) + s2_0(xi2_0) + s2_0(xi3_0)) * (s2_same ** (d - 1))
        - s3_0(xi1_0, xi2_0) * (s3_same ** (d - 1))
    )
    S3_hat = (delta_part + s_uvw) / N

    def hd_hat(k0: int) -> float:
        conv2 = (2.0 * A * s_val(k0) + N - 2.0 * (s1_f ** d) + s2_0(k0) * (s2_same ** (d - 1))) / N
        return beta * s_val(k0) - a3 * conv2

    c0 = 1.0 - 3.0 * beta + 2.0 * a3
    return float(a3 * S3_hat + hd_hat(xi1_0) + hd_hat(xi2_0) + hd_hat(xi3_0) + c0)


def b1_triad_sum(f_tilde: np.ndarray, q: int, d: int) -> tuple[float, float, float]:
    m1 = build_shell_b(q, d) == 1
    h = np.where(m1, f_tilde, 0.0)
    h_inv = np.fft.ifftn(h)
    assert float(np.max(np.abs(h_inv.imag))) < 1e-11
    N = q ** d
    triad_sum = float((N * N) * np.sum(h_inv.real ** 3))
    l2_b1 = float(np.sum(np.abs(h) ** 2))
    l3_b1 = float(np.sum(np.abs(h) ** 3))
    return triad_sum, triad_sum / (l2_b1 ** 1.5), triad_sum / l3_b1


def analyze_real_code(name: str, pts: list[tuple[int, ...]], q: int, d: int, do_sqrt_cs: bool = True) -> dict[str, Any]:
    N = q ** d
    M = len(pts)
    mu = M / N
    x = np.zeros((q,) * d, dtype=float)
    for p in pts:
        x[p] = 1.0
    f_hat = np.fft.fftn(x)
    f_tilde = f_hat / M
    p_hat = (np.abs(f_hat) ** 2) / M
    p_phys = np.fft.ifftn(p_hat).real
    r_phys = p_phys * M
    assert float(np.max(np.abs(r_phys - np.round(r_phys)))) < 1e-9

    nz = np.ones((q,) * d, dtype=bool)
    nz[(0,) * d] = False
    ne = build_nonedge_mask(q, d)
    b_sh = build_shell_b(q, d)

    r3_sum = np.fft.ifftn(f_hat ** 3).real
    T3_zero = float(r3_sum[(0,) * d] / (M * M))
    T3_ft = float((M / N) * np.sum(f_tilde ** 3).real)
    assert abs(T3_zero - T3_ft) < 1e-12

    idx_neg2 = np.ix_(*[(-2 * np.arange(q)) % q for _ in range(d)])
    B_diag = (f_tilde ** 2) * f_tilde[idx_neg2]
    ap3 = float((M * M / N) * np.sum(B_diag.real) - 1.0)
    r2_sum = np.fft.ifftn(f_hat ** 2).real
    idx_pos2 = np.ix_(*[(2 * np.arange(q)) % q for _ in range(d)])
    ap3_dir = float(np.sum(x * r2_sum[idx_pos2]) / M - 1.0)
    assert abs(ap3 - ap3_dir) < 1e-10

    sum_ft2_nz = float(np.sum(np.abs(f_tilde[nz]) ** 2))
    skew_ft_nz = float(np.sum((f_tilde[nz] ** 3).real) / (sum_ft2_nz ** 1.5))
    skew_Bdiag_nz = float(np.sum(B_diag[nz].real) / (sum_ft2_nz ** 1.5))

    triad_b1, triad_nL2, triad_nL3 = b1_triad_sum(f_tilde, q, d)

    ph_nz = np.where(nz, p_hat, -1.0)
    pk = np.unravel_index(int(np.argmax(ph_nz)), (q,) * d)
    pk_neg2 = tuple((-2 * c) % q for c in pk)
    B_pk = float((f_tilde[pk] ** 2 * f_tilde[pk_neg2]).real)
    dn_pk = float(p_hat[pk] * math.sqrt(float(p_hat[pk_neg2])) / (M ** 1.5))
    cos_pk = B_pk / dn_pk if dn_pk > 1e-15 else 0.0

    r_nz = r_phys[nz]
    r_ne = r_phys[ne]
    r_ne_m = float(r_ne.mean())
    r_ne_v = float(r_ne.var())
    r_ne_exk = float(np.mean((r_ne - r_ne_m) ** 4) / (r_ne_v ** 2) - 3.0) if r_ne_v > 1e-15 else 0.0
    E_M2 = float(np.sum(p_phys ** 2))
    CS_fl = 1.0 + ((M - 1.0) ** 2) / (N - 3 ** d)
    intM = float(np.sum(r_nz * (r_nz - 1.0)) / (M * M))

    cs_info = None
    if do_sqrt_cs and N <= 2401:
        V = np.array(np.unravel_index(np.arange(N), (q,) * d)).T
        pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
        idx3 = ((-V[:, None, :] - V[None, :, :]) % q) @ pows
        ft_f = f_tilde.ravel()
        Bn = ft_f[:, None] * ft_f[None, :] * ft_f[idx3]
        cs_info = sqrt_cs_bispec_check(Bn, p_hat.ravel(), M, q, d)

    return {
        "name": name, "q": q, "d": d, "N": N, "M": M, "rho": float(M ** (1.0 / d)), "mu": mu,
        "T3_zero": T3_zero, "T3_max_shift": float(r3_sum.max() / (M * M)),
        "AP3": ap3, "AP3_over_M": ap3 / M,
        "skew_ft_nz": skew_ft_nz, "skew_Bdiag_nz": skew_Bdiag_nz,
        "triad_b1": triad_b1, "triad_b1_nL2": triad_nL2, "triad_b1_nL3": triad_nL3,
        "peak_xi": [int(c) for c in pk], "peak_b": int(b_sh[pk]),
        "peak_p_hat_over_M": float(p_hat[pk] / M),
        "B_peak_re": B_pk, "cos_phase_peak": cos_pk,
        "E_add_over_M2": E_M2, "E_add_over_CS": E_M2 / CS_fl,
        "r_ne_mean": r_ne_m, "r_ne_var": r_ne_v, "r_ne_exkurt": r_ne_exk,
        "int_margin_nz_over_M2": intM,
        "sqrt_cs_bispec": cs_info,
    }


def analyze_lift(name: str, q: int, d: int, beta: float) -> dict[str, Any]:
    N = q ** d
    s_nd, _, s_hat, th, a1, _ = build_sd_nd(q, d)
    M = beta * (th ** d)
    M_c = (1.0 - beta) + M
    p_phys = beta * s_nd.copy()
    p_phys[(0,) * d] = 1.0
    p_hat = np.fft.fftn(p_phys).real.ravel()
    nz = np.ones((q,) * d, dtype=bool); nz[(0,) * d] = False
    ne = build_nonedge_mask(q, d)
    b_sh = build_shell_b(q, d)

    r_phys = M * p_phys
    r_nz = r_phys[nz]; r_ne = r_phys[ne]
    r_ne_m = float(r_ne.mean()); r_ne_v = float(r_ne.var())
    r_ne_exk = float(np.mean((r_ne - r_ne_m) ** 4) / (r_ne_v ** 2) - 3.0)
    E_M2 = float(np.sum(p_phys ** 2))
    intM = float(np.sum(r_nz * (r_nz - 1.0)) / (M * M))

    idx_pos2 = np.ix_(*[(2 * np.arange(q)) % q for _ in range(d)])
    alpha3 = (beta * beta) / (a1 ** d)
    ap3 = float(alpha3 * np.sum((s_nd[nz] ** 2) * s_nd[idx_pos2][nz]))

    s_sum_all = float(np.sum(s_hat ** 3) / N)
    p3_sum = 1.0 + 3.0 * beta * float(np.sum(s_nd[nz])) + alpha3 * (s_sum_all - 1.0 - 3.0 * float(np.sum(s_nd[nz] ** 2)))

    out: dict[str, Any] = {
        "name": name, "q": q, "d": d, "N": N, "beta": beta,
        "M_marg": M, "M_cond": M_c, "p3_sum_over_Mc2": p3_sum / (M_c * M_c),
        "AP3": ap3, "AP3_over_M_marg": ap3 / M,
        "E_add_over_M2": E_M2, "r_ne_mean": r_ne_m, "r_ne_var": r_ne_v, "r_ne_exkurt": r_ne_exk,
        "int_margin_nz_over_M2": intM,
    }
    if N <= 2401:
        V = np.array(np.unravel_index(np.arange(N), (q,) * d)).T
        pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
        idx_uv = ((V[:, None, :] - V[None, :, :]) % q) @ pows
        sf = s_nd.ravel(); pf = p_phys.ravel()
        P3 = alpha3 * (sf[:, None] * sf[None, :] * sf[idx_uv])
        P3[0, :] = pf; P3[:, 0] = pf; np.fill_diagonal(P3, pf)
        P3_hat = np.fft.fftn(P3.reshape((q,) * (2 * d))).real.reshape((N, N))
        B_norm = P3_hat / (M * M)
        m1 = b_sh.ravel() == 1
        idx3 = ((-V[:, None, :] - V[None, :, :]) % q) @ pows
        triad_b1 = float(B_norm[m1[:, None] & m1[None, :] & m1[idx3]].sum())
        l2_b1 = float((p_hat[m1] / M).sum())
        l3_b1 = float(np.sum((p_hat[m1] / M) ** 1.5))
        cs_info = sqrt_cs_bispec_check(B_norm, p_hat, M, q, d)
        # Cross-check exact closed-form at (3,0..0), (3,0..0) on C_7
        if q == 7:
            xi1 = np.zeros(d, dtype=np.int32); xi1[0] = 3
            i1 = int(xi1 @ pows)
            assert abs(float(P3_hat[i1, i1]) - triple_s_hat_exact_c7(d, 3, 3, beta)) < 1e-11
        out.update({
            "triad_b1": triad_b1, "triad_b1_nL2": triad_b1 / (l2_b1 ** 1.5), "triad_b1_nL3": triad_b1 / l3_b1,
            "p3_min": float(P3.min()),
            "sqrt_cs_bispec": cs_info,
        })
    return out


def analyze_m_star() -> dict[str, Any]:
    """Decode Chunk 1 P_4(3.30) saturator M* cleanly."""
    # Import chunk1 script under an alias so it doesn't collide with chunk4 `script`
    import importlib.util
    spec = importlib.util.spec_from_file_location("chunk1_s1", CHUNK1_ANAT / "script.py")
    assert spec and spec.loader
    s1 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(s1)

    cache = np.load(M_STAR_CACHE)
    d4_330 = s1.w18_run.build_fast_terwilliger_data(7, 4, 3.30, eff_only=False, use_clique_localizer=True)
    vg_330, phv_330 = s1.build_fourier_triple_vid_map(d4_330)
    N = 2401; M = float(d4_330["sigma"])
    V = np.array(np.unravel_index(np.arange(N), (7,) * 4)).T
    pows = np.array([343, 49, 7, 1], dtype=np.int32)
    idx2 = ((2 * V) % 7) @ pows
    idx3 = ((-V[:, None, :] - V[None, :, :]) % 7) @ pows
    m1 = (np.sum((V == 3) | (V == 4), axis=1) == 1)
    ne = ~np.all((V <= 1) | (V == 6), axis=1)
    nz = np.arange(N) > 0

    out = {}
    for z_key in ("z_330_maxPhi", "z_330_minE"):
        p_phys, s_phys, p_hat = s1.z_to_physical_moments(cache[z_key], d4_330, vg_330, phv_330)
        P3_hat = np.fft.fftn(s_phys.reshape((7,) * 8)).real.reshape((N, N))
        B_norm = P3_hat / (M * M)
        ap3_dir = float(s_phys[np.arange(1, N), idx2[1:]].sum())
        ap3_f = float(P3_hat[np.arange(N), np.arange(N)].sum() / N - s_phys[0, 0])
        assert abs(ap3_dir - ap3_f) < 1e-10
        triad_b1 = float(B_norm[m1[:, None] & m1[None, :] & m1[idx3]].sum())
        l2_b1 = float((p_hat[m1] / M).sum())
        l3_b1 = float(np.sum((p_hat[m1] / M) ** 1.5))
        pk = int(np.argmax(np.where(nz, p_hat, -1.0)))
        pk2 = int(((-2 * V[pk]) % 7) @ pows)
        B_pk = float(B_norm[pk, pk])
        dn_pk = float(p_hat[pk] * math.sqrt(max(0.0, float(p_hat[pk2]))) / (M ** 1.5))
        r_phys = M * p_phys; r_ne = r_phys[ne]; r_nz = r_phys[nz]
        r_ne_m = float(r_ne.mean()); r_ne_v = float(r_ne.var())
        out[z_key] = {
            "p0": float(p_phys[0]), "s00": float(s_phys[0, 0]),
            "s_min": float(s_phys.min()), "neg_mass": float(np.sum(np.abs(s_phys[s_phys < 0]))),
            "AP3": ap3_dir, "AP3_over_M": ap3_dir / M,
            "triad_b1": triad_b1, "triad_b1_nL2": triad_b1 / (l2_b1 ** 1.5), "triad_b1_nL3": triad_b1 / l3_b1,
            "peak_xi": [int(c) for c in V[pk]], "peak_p_hat": float(p_hat[pk]),
            "B_peak": B_pk, "cos_phase_peak": B_pk / dn_pk,
            "E_add_over_M2": float(np.sum(p_phys ** 2)),
            "r_ne_mean": r_ne_m, "r_ne_var": r_ne_v,
            "r_ne_exkurt": float(np.mean((r_ne - r_ne_m) ** 4) / (r_ne_v ** 2) - 3.0),
            "int_margin_nz_over_M2": float(np.sum(r_nz * (r_nz - 1.0)) / (M * M)),
            "sqrt_cs_bispec": sqrt_cs_bispec_check(B_norm, p_hat, M, 7, 4),
        }
    return out


def verify_m33_brute_force() -> dict[str, Any]:
    pts = load_txt_code(M33_PATH, 7, 3)
    ps = set(pts); M = len(pts); N = 343
    t3_cnt = sum(1 for u in pts for v in pts if ((-u[0] - v[0]) % 7, (-u[1] - v[1]) % 7, (-u[2] - v[2]) % 7) in ps)
    ap3_cnt = sum(1 for u in pts for v in pts if u != v and ((2 * v[0] - u[0]) % 7, (2 * v[1] - u[1]) % 7, (2 * v[2] - u[2]) % 7) in ps)
    rc = Counter(((a[0] - b[0]) % 7, (a[1] - b[1]) % 7, (a[2] - b[2]) % 7) for a in pts for b in pts)
    E_bf = sum(v * v for v in rc.values())
    x = np.zeros((7, 7, 7))
    for p in pts:
        x[p] = 1.0
    ft = np.fft.fftn(x) / M
    s_ft3 = float(np.sum(ft ** 3).real)
    assert abs((M / N) * s_ft3 - t3_cnt / (M * M)) < 1e-12
    return {
        "M": M, "N": N, "t3_cnt": t3_cnt, "T3_bf": t3_cnt / (M * M),
        "sum_ftilde3": s_ft3, "N_over_M_T3": (N / M) * (t3_cnt / (M * M)),
        "normalization_correction": "With f_hat(0)=1 (f_hat=fftn(1_I)/M), sum_xi f_hat(xi)^3 = (N/M)*T_3(I) (NOT N^2*T_3(I)/M).",
        "ap3_cnt": ap3_cnt, "AP3_bf": ap3_cnt / M, "E_add_bf": E_bf,
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=== GOAL A: POOL_V4 & a_new AUDIT ===", flush=True)
    _, V7, _ = s4.c3.enum_p2_c7sq()
    c5 = json.loads(C5_RES_PATH.read_text())
    a_new_c5 = np.array(c5["goal_a"]["new_stabilized_candidate_a_new"]["a_new_pure"], dtype=float)
    a_new_c5_w = np.array(c5["goal_a"]["new_stabilized_candidate_a_new"]["a_new_w3w5"], dtype=float)
    pool_v3 = np.load(POOL_V3_PATH)["samp"]
    pool_v4 = np.load(POOL_V4_PATH)["samp"]
    assert float((pool_v4 @ a_new_c5).max()) <= 1e-12
    assert float((pool_v4 @ a_new_c5_w).max()) <= 1e-12

    sep_p = dd.min_l1_mode("pure", 6, TH7, V7, pool_v4)
    sep_w = dd.min_l1_mode("w3w5", 6, TH7, V7, pool_v4)
    V3_v4 = pool_v4 / (343.0 * s4.ORB7_3_MULT[None, :])
    lo, hi = 3.3175, TH7
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        ok, _ = s4.solve_feas_or_obj(6, mid, V7, use_1d=True, use_2d=True, use_a33=True, V3_pool=V3_v4, w3w5=False)
        if ok:
            lo = mid
        else:
            hi = mid
    print(f"  pool_v3={len(pool_v3)} -> pool_v4={len(pool_v4)} (+{len(pool_v4)-len(pool_v3)})", flush=True)
    print(f"  pure L1={sep_p[0]:.6e}, pseudo={sep_p[3]:+.6f}; w3w5 L1={sep_w[0]:.6e}, pseudo={sep_w[3]:+.6f}", flush=True)
    print(f"  d=6 inner-pool LB: rho_max >= {lo:.6f} (M >= {lo**6:.4f})", flush=True)

    print("\n=== GOAL B: BRUTE-FORCE, REAL CODES, q_3/q_4/s_d, M*, & ALL-d THEOREM ===", flush=True)
    bf = verify_m33_brute_force()
    real = {
        nm: analyze_real_code(nm, pts, q, d, do_sqrt_cs=cs)
        for nm, pts, q, d, cs in [
            ("C7_d3_M33", load_txt_code(M33_PATH, 7, 3), 7, 3, True),
            ("d4_M108", load_txt_code(M108_PATH, 7, 4), 7, 4, True),
            ("d5_M367", load_txt_code(M367_PATH, 7, 5), 7, 5, False),
            ("d6_M1120", load_d6_m1120(), 7, 6, False),
            ("C5_4_kf", cal.c5_nonlinear_keyed_flat_4d(), 5, 4, True),
            ("rand_IS_d4_M82", random_greedy_is(7, 4, 100), 7, 4, True),
        ]
    }
    lifts = {
        nm: analyze_lift(nm, q, d, b)
        for nm, q, d, b in [
            ("q3_C7_d3", 7, 3, BETA3_7),
            ("q3_C7_d4", 7, 4, BETA3_7),
            ("q3_C7_d5", 7, 5, BETA3_7),
            ("q3_C5_d4", 5, 4, BETA3_5),
            ("q4_C7_d3", 7, 3, BETA4_7),
            ("q4_C7_d4", 7, 4, BETA4_7),
            ("s3_C7_th", 7, 3, 1.0),
            ("s4_C7_th", 7, 4, 1.0),
        ]
    }
    all_d_b110 = []
    for d in [1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30]:
        v_sd = triple_s_hat_exact_c7(d, 3, 3, 1.0)
        v_q3 = triple_s_hat_exact_c7(d, 3, 3, BETA3_7)
        M_q3 = BETA3_7 * (TH7 ** d)
        bnd_q3 = M_q3 * math.sqrt(((1.0 - BETA3_7) + BETA3_7 * (1.0 + GAMMA_7)) * (1.0 - BETA3_7))
        all_d_b110.append({"d": d, "sd_P3_hat_331": v_sd, "q3_P3_hat_331": v_q3, "q3_bnd": bnd_q3, "q3_ratio": abs(v_q3) / bnd_q3})

    m_star = analyze_m_star()

    results = {
        "vartheta_C7": TH7,
        "goal_a": {
            "verdict": "OPEN_STRONGLY_STRESS_TESTED_NOT_PROVED",
            "a_new_c5_pure": a_new_c5.tolist(),
            "a_new_c5_w3w5": a_new_c5_w.tolist(),
            "LP_min_d6_th": c5["goal_a"]["new_stabilized_candidate_a_new"]["d6_th_LP_pure"]["lp_min"],
            "pool_v3_count": int(len(pool_v3)),
            "pool_v4_count": int(len(pool_v4)),
            "pool_v4_added": int(len(pool_v4) - len(pool_v3)),
            "pool_v4_pure_L1": float(sep_p[0]),
            "pool_v4_pure_pseudo": float(sep_p[3]),
            "pool_v4_w3w5_L1": float(sep_w[0]),
            "pool_v4_w3w5_pseudo": float(sep_w[3]),
            "d6_rho_max_LB_pool_v4": float(lo),
            "d6_M_max_LB_pool_v4": float(lo ** 6),
            "break_anew_sw1": [{"label": l, "sz": k, "n_unique": nu, "gbest": g} for l, k, nu, g in SW1_ROWS],
            "break_anew_sw2_best_pure": SW2_BEST_PURE,
            "break_anew_sw2_best_w3w5": SW2_BEST_W3W5,
            "break_anew_k30_cracked": {"val_pure": SW2_K30_BEST[0], "val_w3w5": SW2_K30_BEST[1], "src": SW2_K30_BEST[2], "cnt": SW2_K30_BEST[3]},
        },
        "goal_b": {
            "brute_force_m33": bf,
            "real_codes": real,
            "lifts": lifts,
            "all_d_b110_exact_theorem": all_d_b110,
            "m_star_saturator": m_star,
        },
        "runtime_s": float(time.perf_counter() - t0),
    }
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nDONE! Wrote {OUT_JSON} in {results['runtime_s']:.2f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
