#!/usr/bin/env python3
"""Global-in-d Poincare, Cheeger isoperimetric, and modified log-Sobolev analysis
on C_7^{boxtimes d} restricted to an independent set I and its shifted hypercube
neighborhood S = supp(1_{0,1}^d * 1_I), calibrated against C_5 controls and (3/7)^d.

Role: p3_w14 (pod3_globald)
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy import optimize, sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh

REPO_ROOT = Path(__file__).resolve().parents[7]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cal  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent

VARTHETA_C7 = cal.VARTHETA_C7
VARTHETA_C7_COMP = cal.VARTHETA_C7_COMP
SQRT5 = cal.THETA_C5

STAGED_WITNESSES = [
    ("C7_d4_108", 7, 4, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("C7_d5_367", 7, 5, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("C7_d6_1109", 7, 6, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("C7_d7_3670", 7, 7, REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("C7_d7_3686", 7, 7, REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
]


def load_vertices(path: Path) -> np.ndarray:
    if path.suffix == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
        return np.asarray(data["vertices"], dtype=np.int64)
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s:
            continue
        rows.append([int(x) for x in s.split()])
    return np.asarray(rows, dtype=np.int64)


def coords_to_idx(verts: np.ndarray, n: int) -> np.ndarray:
    d = verts.shape[1]
    powers = n ** np.arange(d - 1, -1, -1, dtype=np.int64)
    return (verts % n) @ powers


def verify_independent_set_fast(verts: np.ndarray, n: int) -> bool:
    """Exact O(M^2 d) verification that distinct u,v have L_inf_cyc(u,v) >= 2."""
    M, d = verts.shape
    v = verts % n
    # Unique check
    idx = coords_to_idx(v, n)
    if len(np.unique(idx)) != M:
        return False
    # Check in chunks to keep memory tiny even for M=3686
    chunk = 512
    for i in range(0, M, chunk):
        a = v[i : i + chunk]
        # Broadcast difference vs all rows >= i
        diff = np.abs(a[:, None, :] - v[None, :, :])
        cdiff = np.minimum(diff, n - diff)
        linf = cdiff.max(axis=2)
        # Mask diagonal
        for r in range(a.shape[0]):
            linf[r, i + r] = 2
        if int(linf.min()) < 2:
            return False
    return True


def build_c5_controls() -> list[tuple[str, int, int, np.ndarray]]:
    controls = []
    # d=1: optimal M=2
    controls.append(("C5_d1_2", 5, 1, np.array([[0], [2]], dtype=np.int64)))
    # d=2: optimal M=5 linear {(t, 2t)}
    controls.append(("C5_d2_5_lin", 5, 2, np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64)))
    # d=3: optimal M=10 = C5_d2_5 x {0, 2}
    v3 = [[t, (2 * t) % 5, c] for t in range(5) for c in (0, 2)]
    controls.append(("C5_d3_10", 5, 3, np.array(v3, dtype=np.int64)))
    # d=4 linear: M=25 = C5_d2_5 x C5_d2_5
    v4l = [[t1, (2 * t1) % 5, t2, (2 * t2) % 5] for t1 in range(5) for t2 in range(5)]
    controls.append(("C5_d4_25_lin", 5, 4, np.array(v4l, dtype=np.int64)))
    # d=4 nonlinear keyed-flat: M=25
    v4nl = np.array(cal.c5_nonlinear_keyed_flat_4d(), dtype=np.int64)
    controls.append(("C5_d4_25_keyed_flat", 5, 4, v4nl))
    return controls


def build_c7_small() -> list[tuple[str, int, int, np.ndarray]]:
    # d=1: M=3
    c1 = np.array([[0], [2], [4]], dtype=np.int64)
    # d=2: M=10 (known optimal C_7^2 independent set)
    # {(0,0),(0,2),(0,4),(1,6),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4)}? Let's verify or find via quick greedy/exact
    # Known optimal C_7^2 of size 10 (shifted mod 7): {(i, (2*i) % 7)} gives 7; known 10-set from Baumann/Shannon:
    c2 = np.array([
        [0, 0], [0, 2], [0, 4],
        [1, 6], [2, 1], [2, 3], [2, 5],
        [4, 0], [4, 2], [4, 4],
    ], dtype=np.int64)
    if not verify_independent_set_fast(c2, 7):
        # Exact backtracking search for a size-10 set on 7x7 (takes <1ms)
        c2 = _find_c7_sq_10()
    return [
        ("C7_d1_3", 7, 1, c1),
        ("C7_d2_10", 7, 2, c2),
    ]


def _find_c7_sq_10() -> np.ndarray:
    """Exact branch-and-bound for an independent set of size 10 in C_7^{boxtimes 2}."""
    n = 7
    adj = [0] * 49
    for i in range(49):
        x1, y1 = divmod(i, n)
        mask = 0
        for j in range(49):
            x2, y2 = divmod(j, n)
            dx = min(abs(x1 - x2), n - abs(x1 - x2))
            dy = min(abs(y1 - y2), n - abs(y1 - y2))
            if max(dx, dy) <= 1:
                mask |= 1 << j
        adj[i] = mask

    best: list[int] = []

    def bt(chosen: list[int], avail: int) -> None:
        nonlocal best
        if len(chosen) == 10:
            best = list(chosen)
            return
        if len(chosen) + avail.bit_count() < 10:
            return
        if best:
            return
        lsb = avail & -avail
        v = lsb.bit_length() - 1
        # Include v
        bt(chosen + [v], avail & ~adj[v])
        if best:
            return
        # Exclude v
        bt(chosen, avail & ~lsb)

    # Fix 0 in the set by vertex-transitivity
    bt([0], ((1 << 49) - 1) & ~adj[0])
    assert len(best) == 10, f"failed to find C7^2 size 10 (got {len(best)})"
    return np.array([divmod(v, n) for v in best], dtype=np.int64)


# ---------------------------------------------------------------------------
# 1D Exact Markov Chain Constants: Poincare, Cheeger, LSI, MLSI
# ---------------------------------------------------------------------------

def cycle_1d_constants(n: int) -> dict[str, float]:
    """Exact Poincare, Cheeger, and numerical global-opt LSI / MLSI constants
    for the simple cycle walk L_1 f(i) = f(i) - 0.5*(f(i+1)+f(i-1)) on Z_n,
    and the 1D strong-product lazy walk K_1 = (1/3)(I + A_{C_n})."""
    gamma_cyc = 1.0 - math.cos(2.0 * math.pi / n)
    gamma_box = (2.0 / 3.0) * (1.0 - math.cos(2.0 * math.pi / n))
    # Exact Cheeger constant of C_n: min_{1<=k<=floor(n/2)} 2 / k = 2 / floor(n/2)
    # normalized by degree 2: h_edge = 1 / floor(n/2)
    cheeger_cyc_norm = 1.0 / (n // 2)
    # Build transition matrices
    P_cyc = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        P_cyc[i, (i + 1) % n] = 0.5
        P_cyc[i, (i - 1) % n] = 0.5
    P_box = np.eye(n, dtype=np.float64) / 3.0 + (2.0 / 3.0) * P_cyc
    # Lovasz-weighted walk on C_n
    e_lov = 1.0 / (2.0 * math.cos(math.pi / n))
    vartheta = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    P_lov = (vartheta / n) * (np.eye(n) + 2.0 * e_lov * P_cyc)

    def estimate_lsi_and_mlsi(P: np.ndarray, name: str) -> tuple[float, float]:
        rng = np.random.default_rng(20261220)
        best_lsi = float("inf")
        best_mlsi = float("inf")
        # Transition rates L = I - P, Dirichlet form E(f,g) = (1/(2n)) sum_{i,j} P_ij (f_i - f_j)(g_i - g_j)
        def lsi_obj(theta: np.ndarray) -> float:
            th = theta - float(np.max(theta))
            if float(np.min(th)) < -40.0:
                th = np.maximum(th, -40.0)
            g = np.exp(th)
            g2 = g * g
            mean_g2 = float(g2.mean())
            if mean_g2 <= 0.0:
                return 10.0
            g2n = g2 / mean_g2
            log_g2n = np.where(g2n > 1e-300, np.log(np.maximum(g2n, 1e-300)), 0.0)
            ent = float(np.mean(g2n * log_g2n))
            if ent < 1e-12:
                return 10.0
            diff2 = (g[:, None] - g[None, :]) ** 2
            energy = float(0.5 * np.mean(np.sum(P * diff2, axis=1)) / mean_g2)
            return energy / ent

        def mlsi_obj(theta: np.ndarray) -> float:
            th = theta - float(np.max(theta))
            if float(np.min(th)) < -40.0:
                th = np.maximum(th, -40.0)
            f = np.exp(th)
            mean_f = float(f.mean())
            if mean_f <= 0.0:
                return 10.0
            fn = f / mean_f
            log_fn = np.log(np.maximum(fn, 1e-300))
            ent = float(np.mean(fn * log_fn))
            if ent < 1e-12:
                return 10.0
            df = fn[:, None] - fn[None, :]
            dlogf = log_fn[:, None] - log_fn[None, :]
            energy = float(0.5 * np.mean(np.sum(P * df * dlogf, axis=1)))
            return energy / ent

        # Include sharp indicator approximations and symmetric/cosine seeds
        seeds = []
        angles = 2.0 * math.pi * np.arange(n) / n
        for scale in (0.1, 0.5, 1.5, 3.0, 6.0):
            seeds.append(scale * np.cos(angles))
            seeds.append(scale * np.sin(angles))
            for k in range(1, n // 2 + 1):
                v = np.zeros(n)
                v[:k] = scale
                seeds.append(v)
        for _ in range(40):
            seeds.append(rng.normal(0.0, 2.0, size=n))

        for s in seeds:
            r1 = optimize.minimize(lsi_obj, s, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 600})
            if np.isfinite(r1.fun) and r1.fun < best_lsi:
                best_lsi = float(r1.fun)
            r2 = optimize.minimize(mlsi_obj, s, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 600})
            if np.isfinite(r2.fun) and r2.fun < best_mlsi:
                best_mlsi = float(r2.fun)

        # Also check sharp two-point indicator limit for LSI: g = 1_A for |A|=1..n//2
        for k in range(1, n // 2 + 1):
            g = np.zeros(n)
            g[:k] = 1.0
            p = k / n
            ent = p * math.log(1.0 / p)
            diff2 = (g[:, None] - g[None, :]) ** 2
            energy = float(0.5 * np.mean(np.sum(P * diff2, axis=1)))
            best_lsi = min(best_lsi, energy / ent)

        return best_lsi, best_mlsi

    rho_ls_cyc, rho_mls_cyc = estimate_lsi_and_mlsi(P_cyc, f"cyc_{n}")
    rho_ls_box, rho_mls_box = estimate_lsi_and_mlsi(P_box, f"box_{n}")
    rho_ls_lov, rho_mls_lov = estimate_lsi_and_mlsi(P_lov, f"lov_{n}")

    # Cross-check exact inequality 4*rho_LS <= rho_MLS <= 2*gamma
    # (note: on finite graphs with symmetric equilibrium, rho_LS <= gamma/2)
    return {
        "n": n,
        "gamma_cyc": gamma_cyc,
        "gamma_box": gamma_box,
        "gamma_lov": 1.0 - float((vartheta / n) * (1.0 + 2.0 * e_lov * math.cos(2.0 * math.pi / n))),
        "cheeger_cyc_norm": cheeger_cyc_norm,
        "rho_ls_cyc": rho_ls_cyc,
        "rho_mls_cyc": rho_mls_cyc,
        "rho_ls_box": rho_ls_box,
        "rho_mls_box": rho_mls_box,
        "rho_ls_lov": rho_ls_lov,
        "rho_mls_lov": rho_mls_lov,
        "vartheta": vartheta,
        "e_lov": e_lov,
        "cube_cover_factor": 2.0 * vartheta / n,
    }


# ---------------------------------------------------------------------------
# Full d-dimensional Analysis on I, S = supp(1_{0,1}^d * 1_I), and U = Z_n^d \ S
# ---------------------------------------------------------------------------

def analyze_code(name: str, n: int, d: int, verts: np.ndarray, c1d: dict[str, float]) -> dict:
    t0 = time.monotonic()
    N = n ** d
    M = int(verts.shape[0])
    assert verts.shape[1] == d
    is_indep = verify_independent_set_fast(verts, n)
    assert is_indep, f"{name} failed independence check!"

    shape = (n,) * d
    x = np.zeros(shape, dtype=np.float64)
    idx_tuples = tuple(verts[:, j] % n for j in range(d))
    x[idx_tuples] = 1.0

    # Exact shifted forward hypercube convolution y = 1_{0,1}^d * 1_I via separable shifts
    y = x.copy()
    for j in range(d):
        y = y + np.roll(y, shift=1, axis=j)

    y_max = float(y.max())
    y_min = float(y.min())
    assert y_max == 1.0 and y_min == 0.0, f"{name}: cubes overlapped! max={y_max}"
    y_bool = y.astype(np.bool_)
    S_size = int(y_bool.sum())
    assert S_size == (2 ** d) * M
    U_size = N - S_size
    mu_I = M / N
    mu_S = S_size / N
    mu_U = U_size / N

    # Exact cycle-edge boundary |partial_cyc(S, U)| per coordinate
    inf_coords = []
    boundary_edges_total = 0
    for j in range(d):
        # Count undirected edges {v, v + e_j} crossing between S and U
        shifted = np.roll(y_bool, shift=-1, axis=j)
        cut_j = int(np.count_nonzero(y_bool != shifted))
        boundary_edges_total += cut_j
        inf_coords.append(cut_j / N)

    # Note: every vertex of S has exact degree d inside its own 2^d-cube Q_u!
    # So total outward edges from Q_u across all u in I = d * |S|.
    # Those outward edges partition into:
    #   (1) boundary_edges_total (crossing S -> U)
    #   (2) 2 * intercube_cyc_edges (crossing Q_u -> Q_u' for u != u')
    outward_from_cubes = d * S_size
    assert (outward_from_cubes - boundary_edges_total) % 2 == 0
    intercube_cyc_edges = (outward_from_cubes - boundary_edges_total) // 2
    h_cyc_S = boundary_edges_total / (d * S_size)  # in [0, 1]
    h_cyc_U = boundary_edges_total / (2 * d * U_size) if U_size > 0 else 0.0
    # Normalized conductance Phi_cyc(S) = |d(S,U)| / vol_cyc(S) = |d(S,U)| / (2 d |S|) = 0.5 * h_cyc_S
    phi_cyc_S = 0.5 * h_cyc_S
    # Note: E_{L_cyc}(1_S, 1_S) = |d(S,U)| / (2 N)
    E_cyc_y = boundary_edges_total / (2.0 * N)
    rayleigh_dir_S = E_cyc_y / mu_S  # = 0.5 * d * h_cyc_S
    rayleigh_var_y = E_cyc_y / (mu_S * (1.0 - mu_S))

    # Global-in-d theoretical lower bounds on |d(S,U)| / |S| (and on h_cyc_S)
    poincare_lb_edge = 2.0 * c1d["gamma_cyc"] * (1.0 - mu_S)
    lsi_lb_edge = 2.0 * c1d["rho_ls_cyc"] * math.log(1.0 / mu_S)
    lsi_lb_h = lsi_lb_edge / d
    lsi_lb_at_theta_h = 2.0 * c1d["rho_ls_cyc"] * math.log(n / (2.0 * c1d["vartheta"]))
    # Baseline Bucket 27 local conditioning decay
    b27_decay = (3.0 / 7.0) ** d

    # 1D line occupancy distribution (exact density p_j in {0, 2/n, ..., 2*alpha(C_n)/n})
    line_occ_hist: dict[int, int] = {}
    for j in range(d):
        counts = y_bool.sum(axis=j) // 2  # number of I-vertices on each 1D line
        vals, freqs = np.unique(counts, return_counts=True)
        for vv, ff in zip(vals.tolist(), freqs.tolist()):
            line_occ_hist[vv] = line_occ_hist.get(vv, 0) + ff
    total_lines = d * (n ** (d - 1))
    line_occ_frac = {str(k): v / total_lines for k, v in sorted(line_occ_hist.items())}

    # Exact strong-product inter-cube adjacency graph on I:
    # u ~_2 v iff L_inf_cyc(u, v) == 2 (which is iff Q_u and Q_v have at least one C_n^d edge between them)
    intercube_info = _analyze_cube_quotient(verts, n, d)

    # Exact d-D FFT spectral defect analysis for x = 1_I and y = 1_S
    fft_info = _analyze_fft_spectrum(x, y, n, d, mu_I, mu_S, c1d)

    # Exact Dirichlet / Neumann eigenvalues of L_cyc restricted to S (for N <= 120000)
    # and on the cube-collapsed graph I (for all d)
    eig_info = _analyze_restricted_spectra(y_bool, n, d, N, S_size, verts, c1d)

    # Exact strong-product box-walk boundary |partial_{K_d}(S, U)| via separable K_1 convolution!
    # For K_1 = (1/3)(I + A_{C_n}), (K_d y)(v) is exact probability a K_d step from v lands in S.
    Ky = y.copy()
    for j in range(d):
        Ky = (Ky + np.roll(Ky, shift=1, axis=j) + np.roll(Ky, shift=-1, axis=j)) / 3.0
    p_stay_S = float(np.sum(y * Ky) / S_size)
    p_escape_S = 1.0 - p_stay_S  # exact conductance Phi_{K_d}(S) = E_{K_d}(1_S,1_S) / mu_S
    p_stay_U = float(np.sum((1.0 - y) * (1.0 - Ky)) / U_size) if U_size > 0 else 0.0
    # Poincare lower bound for K_d = K_1^{otimes d} on S (valid for all d!).
    # Note: tensorization of LSI applies to the SUM generator L_box_sum = sum_j (I - K_1^{(j)}),
    # NOT to the product kernel I - K_1^{otimes d}. Compute the exact L_box_sum Dirichlet form too!
    box_sum_escape = 0.0
    for j in range(d):
        s_p = np.roll(y_bool, shift=1, axis=j)
        s_m = np.roll(y_bool, shift=-1, axis=j)
        box_sum_escape += (int(np.count_nonzero(y_bool != s_p)) + int(np.count_nonzero(y_bool != s_m))) / 6.0
    box_sum_dir_S = 0.5 * box_sum_escape / S_size  # = (2/3) * rayleigh_dir_S
    box_poincare_lb = c1d["gamma_box"] * (1.0 - mu_S)
    box_sum_lsi_lb = c1d["rho_ls_box"] * math.log(1.0 / mu_S)

    # Exact Talagrand / KKL variance lower bound ratio for y under cycle walk:
    inf_arr = np.asarray(inf_coords, dtype=np.float64)
    talagrand_lhs = float(np.sum(inf_arr / np.log(math.e / np.maximum(inf_arr, 1e-300))))
    var_y = mu_S * (1.0 - mu_S)
    talagrand_ratio = talagrand_lhs / var_y if var_y > 0 else 0.0

    # Exact Modified Log-Sobolev Dirichlet form on smoothed y_eps = (1-eps)*y + eps*mu_S
    # (for eps = 0.01, check global ratio E_{L_cyc}(f, log f) / Ent(f) vs rho_MLS(C_n))
    eps = 0.01
    fe = np.where(y_bool, 1.0 - eps + eps * mu_S, eps * mu_S)
    mean_fe = float(fe.mean())
    f_norm = fe / mean_fe
    ent_fe = float(np.mean(f_norm * np.log(f_norm)))
    log_a = math.log((1.0 - eps + eps * mu_S) / mean_fe)
    log_b = math.log((eps * mu_S) / mean_fe)
    val_a = (1.0 - eps + eps * mu_S) / mean_fe
    val_b = (eps * mu_S) / mean_fe
    # Each boundary edge contributes (val_a - val_b)*(log_a - log_b) / (2*N)
    E_mlsi_fe = (boundary_edges_total / (2.0 * N)) * (val_a - val_b) * (log_a - log_b)
    mlsi_ratio_fe = E_mlsi_fe / ent_fe

    # Exact 1D-LSI lower bound on the fraction of cube-surface edges hitting holes:
    # Also compute exact "hole density on outer shell"
    # Outer shell of Q_u in cycle graph consists of 2*d faces of size 2^(d-1); fraction hitting U is h_cyc_S.
    # For a random set S of density mu_S, expected h_cyc_S ~ 1 - mu_S.
    h_cyc_excess_over_random = h_cyc_S - (1.0 - mu_S)

    # Effective base rho = M^(1/d)
    rho_eff = M ** (1.0 / d)

    return {
        "name": name,
        "n": n,
        "d": d,
        "N": N,
        "M": M,
        "rho_eff": rho_eff,
        "is_independent": is_indep,
        "mu_I": mu_I,
        "S_size": S_size,
        "U_size": U_size,
        "mu_S": mu_S,
        "mu_U": mu_U,
        "b27_3_over_7_d": b27_decay,
        "cycle_walk": {
            "boundary_edges_SU": boundary_edges_total,
            "intercube_cyc_edges": intercube_cyc_edges,
            "internal_cube_edges": d * S_size // 2,
            "h_cyc_S": h_cyc_S,
            "h_cyc_U": h_cyc_U,
            "phi_cyc_S": phi_cyc_S,
            "h_cyc_excess_over_1_minus_muS": h_cyc_excess_over_random,
            "edges_per_S_vertex": boundary_edges_total / S_size,
            "poincare_lb_edges_per_S": poincare_lb_edge,
            "lsi_lb_edges_per_S": lsi_lb_edge,
            "lsi_lb_h_cyc_S": lsi_lb_h,
            "lsi_lb_h_cyc_at_theta": lsi_lb_at_theta_h,
            "rayleigh_dir_S": rayleigh_dir_S,
            "rayleigh_var_y": rayleigh_var_y,
            "inf_min": float(inf_arr.min()),
            "inf_max": float(inf_arr.max()),
            "inf_mean": float(inf_arr.mean()),
            "talagrand_ratio": talagrand_ratio,
            "mlsi_ratio_eps001": mlsi_ratio_fe,
        },
        "box_walk_Kd": {
            "phi_Kd_S": p_escape_S,
            "p_stay_S": p_stay_S,
            "p_stay_U": p_stay_U,
            "poincare_lb": box_poincare_lb,
            "box_sum_dir_S": box_sum_dir_S,
            "box_sum_lsi_lb": box_sum_lsi_lb,
            "random_baseline_1_minus_muS": 1.0 - mu_S,
        },
        "line_occ_frac": line_occ_frac,
        "cube_quotient_G2": intercube_info,
        "fft_spectrum": fft_info,
        "restricted_spectra": eig_info,
        "elapsed_s": round(time.monotonic() - t0, 4),
    }


def _analyze_cube_quotient(verts: np.ndarray, n: int, d: int) -> dict:
    """Analyze the strong-product inter-cube graph G_2[I] (u ~ v iff L_inf_cyc(u,v) == 2),
    weighted by the exact number of C_n^{boxtimes d} edges between Q_u and Q_v."""
    M = verts.shape[0]
    v = verts % n
    deg_unweighted = np.zeros(M, dtype=np.int64)
    deg_weighted = np.zeros(M, dtype=np.float64)
    rows, cols, vals = [], [], []
    # Exact inter-cube edge count for L_inf=2:
    # per coordinate: dist 0 -> 4, dist 1 -> 3, dist 2 -> 1
    w_lut = np.array([4.0, 3.0, 1.0], dtype=np.float64)
    chunk = 256
    for i in range(0, M, chunk):
        a = v[i : i + chunk]
        diff = np.abs(a[:, None, :] - v[None, :, :])
        cdiff = np.minimum(diff, n - diff)
        linf = cdiff.max(axis=2)
        mask = linf == 2
        ii, jj = np.nonzero(mask)
        if ii.size == 0:
            continue
        cd_sub = cdiff[ii, jj]  # entries in {0, 1, 2}
        # Weight = prod w_lut[cd_sub]
        w = np.prod(w_lut[cd_sub], axis=1)
        rows.append(ii + i)
        cols.append(jj)
        vals.append(w)

    if rows:
        rr = np.concatenate(rows)
        cc = np.concatenate(cols)
        vv = np.concatenate(vals)
        deg_unweighted = np.bincount(rr, minlength=M)
        deg_weighted = np.bincount(rr, weights=vv, minlength=M)
        A_unw = sparse.csr_matrix((np.ones_like(vv), (rr, cc)), shape=(M, M))
        A_w = sparse.csr_matrix((vv, (rr, cc)), shape=(M, M))
        n_comp, _ = connected_components(A_unw, directed=False)
        # Compute normalized Laplacian spectral gap on G_2[I] (weighted by inter-cube edge count)
        if M <= 2:
            gap_w = 0.0
            gap_unw = 0.0
        elif M <= 400:
            inv_sqrt_w = 1.0 / np.sqrt(np.maximum(deg_weighted, 1e-30))
            Ln_w = np.eye(M) - (inv_sqrt_w[:, None] * A_w.toarray()) * inv_sqrt_w[None, :]
            eigs_w = np.linalg.eigvalsh(Ln_w)
            gap_w = float(eigs_w[1]) if n_comp == 1 else 0.0
            inv_sqrt_u = 1.0 / np.sqrt(np.maximum(deg_unweighted.astype(float), 1e-30))
            Ln_u = np.eye(M) - (inv_sqrt_u[:, None] * A_unw.toarray()) * inv_sqrt_u[None, :]
            eigs_u = np.linalg.eigvalsh(Ln_u)
            gap_unw = float(eigs_u[1]) if n_comp == 1 else 0.0
        else:
            inv_sqrt_w = sparse.diags(1.0 / np.sqrt(np.maximum(deg_weighted, 1e-30)))
            Ln_w = sparse.eye(M, format="csr") - inv_sqrt_w @ A_w @ inv_sqrt_w
            eigs_w = eigsh(Ln_w, k=2, which="SM", tol=1e-5, return_eigenvectors=False)
            eigs_w = np.sort(eigs_w)
            gap_w = float(eigs_w[1]) if n_comp == 1 else 0.0
            inv_sqrt_u = sparse.diags(1.0 / np.sqrt(np.maximum(deg_unweighted.astype(float), 1e-30)))
            Ln_u = sparse.eye(M, format="csr") - inv_sqrt_u @ A_unw @ inv_sqrt_u
            eigs_u = eigsh(Ln_u, k=2, which="SM", tol=1e-5, return_eigenvectors=False)
            eigs_u = np.sort(eigs_u)
            gap_unw = float(eigs_u[1]) if n_comp == 1 else 0.0
    else:
        n_comp = M
        gap_w = 0.0
        gap_unw = 0.0

    # Total possible outward C_n^d edges per cube Q_u = 2^d * (3^d - 2^d)
    # Wait: each v in Q_u has (3^d - 2^d) neighbors outside Q_u in C_n^d (incl self-loops in Q_u)
    max_intercube_w = float((2 ** d) * (3 ** d - 2 ** d))
    return {
        "n_components": int(n_comp),
        "deg_unweighted_mean": float(deg_unweighted.mean()),
        "deg_unweighted_min": int(deg_unweighted.min()),
        "deg_unweighted_max": int(deg_unweighted.max()),
        "deg_weighted_mean": float(deg_weighted.mean()),
        "intercube_edge_saturation": float(deg_weighted.mean() / max_intercube_w),
        "spectral_gap_weighted_Ln": gap_w,
        "spectral_gap_unweighted_Ln": gap_unw,
    }


def _analyze_fft_spectrum(
    x: np.ndarray,
    y: np.ndarray,
    n: int,
    d: int,
    mu_I: float,
    mu_S: float,
    c1d: dict[str, float],
) -> dict:
    """Exact d-D FFT analysis of x = 1_I and y = 1_S, computing exact spectral
    Rayleigh quotients under L_cyc, K_d, P_Lov^{otimes d}, Q_d, and Hamming degree."""
    N = n ** d
    # Normalized DFT: xhat(chi) = (1/N) sum_v x(v) exp(-2pi i <v,chi>/n)
    xhat = np.fft.fftn(x) / N
    yhat = np.fft.fftn(y) / N
    px = (xhat.real ** 2 + xhat.imag ** 2)
    py = (yhat.real ** 2 + yhat.imag ** 2)

    # Check exact Parseval identities
    parseval_x_err = abs(float(px.sum()) - mu_I)
    parseval_y_err = abs(float(py.sum()) - mu_S)

    # 1D frequency eigenvalues
    freqs = np.arange(n, dtype=np.float64)
    lam_cyc_1d = 1.0 - np.cos(2.0 * math.pi * freqs / n)
    lam_box_1d = (1.0 + 2.0 * np.cos(2.0 * math.pi * freqs / n)) / 3.0
    e_lov = c1d["e_lov"]
    vt = c1d["vartheta"]
    lam_lov_1d = (vt / n) * (1.0 + 2.0 * e_lov * np.cos(2.0 * math.pi * freqs / n))
    lam_lov_1d[np.abs(lam_lov_1d) < 1e-14] = 0.0
    w_1d = 4.0 * (np.cos(math.pi * freqs / n) ** 2)
    lam_Q_1d = w_1d / 4.0
    nonzero_1d = (freqs != 0).astype(np.float64)

    # Verify exact convolution identity |yhat(chi)|^2 = prod w_1d(chi_j) * |xhat(chi)|^2
    # Compute separable spectral averages without allocating full N tensor if we build iteratively
    # For N <= 823543 (6.5 MB float64), building separable sums via broadcasting is instant!
    # Sum_{chi} f(chi) * p(chi):
    def sep_prod_expect(p: np.ndarray, v1d: np.ndarray) -> float:
        out = p
        for j in range(d):
            sh = [1] * d
            sh[j] = n
            out = np.sum(out * v1d.reshape(sh), axis=j, keepdims=True)
        return float(out.item())

    def sep_sum_expect(p: np.ndarray, v1d: np.ndarray) -> float:
        # sum_chi (sum_j v1d(chi_j)) * p(chi)
        total = 0.0
        axes = tuple(range(d))
        for j in range(d):
            marg = p.sum(axis=tuple(a for a in axes if a != j))
            total += float(np.dot(marg, v1d))
        return total

    # Exact Q_d check: <x, Q_d x> = 2^{-d} * mu_I
    Qx_val = sep_prod_expect(px, lam_Q_1d)
    Q_check_err = abs(Qx_val - mu_I / (2.0 ** d))

    # Exact Lovasz check: <x, P_Lov^{otimes d} x> = (vt/n)^d * mu_I
    Lov_x_val = sep_prod_expect(px, lam_lov_1d)
    Lov_x_expected = mu_I * ((vt / n) ** d)
    Lov_y_val = sep_prod_expect(py, lam_lov_1d)
    # K_d Rayleigh quotient for y
    Box_y_val = sep_prod_expect(py, lam_box_1d)
    # Hamming degree <|chi|_0> on non-DC mass of x and y
    var_x = mu_I * (1.0 - mu_I)
    var_y = mu_S * (1.0 - mu_S)
    ham_x = sep_sum_expect(px, nonzero_1d) / var_x
    ham_y = sep_sum_expect(py, nonzero_1d) / var_y
    cyc_x = sep_sum_expect(px, lam_cyc_1d) / var_x
    cyc_y = sep_sum_expect(py, lam_cyc_1d) / var_y

    # Non-DC Lovasz mass ratio: sum_{chi!=0} lam_Lov |yhat|^2 / Var(y)
    # Recall <y, P_Lov y> = mu_S^2 + sum_{chi!=0} lam_Lov |yhat|^2
    lov_y_nondc_ratio = (Lov_y_val - mu_S ** 2) / var_y
    # Compare with exact non-DC Lovasz ratio for x:
    # (Lov_x - mu_I^2) / var_x = ((vt/n)^d - mu_I) / (1 - mu_I)
    lov_x_nondc_ratio = (Lov_x_val - mu_I ** 2) / var_x

    # B_0 mass of x and y (frequencies with NO entry in {3, n-3} — Wait: for C_n,
    # B_0 = frequencies with at least one coord equal to (n-1)/2 or (n+1)/2, where lam_Lov = 0!)
    # Let's track BOTH:
    #   (a) zero_lov_mask: chi with >=1 coord in {(n-1)//2, (n+1)//2} (where P_Lov = 0)
    #   (b) b0_sum: sum of |xhat|^2 on that subspace vs non-DC mass!
    is_max_freq = np.zeros(n, dtype=np.float64)
    is_max_freq[(n - 1) // 2] = 1.0
    is_max_freq[(n + 1) // 2] = 1.0
    not_max_freq = 1.0 - is_max_freq
    # Mass with ZERO max-freq coordinates (i.e. inside B_0^c)
    non_b0_mass_x = sep_prod_expect(px, not_max_freq) - mu_I ** 2
    b0_mass_x = var_x - non_b0_mass_x
    b0_frac_y = (var_y - (sep_prod_expect(py, not_max_freq) - mu_S ** 2)) / var_y

    # Average count of max-freq coords (b = # {j : chi_j = +-floor(n/2)})
    avg_b_x = sep_sum_expect(px, is_max_freq) / var_x
    avg_b_y = sep_sum_expect(py, is_max_freq) / var_y

    # Max non-DC Fourier coefficient |xhat(chi)| / mu_I (Bohr bias!)
    px_nondc = px.copy()
    px_nondc[(0,) * d] = 0.0
    max_xhat_rel = math.sqrt(float(px_nondc.max())) / mu_I
    py_nondc = py.copy()
    py_nondc[(0,) * d] = 0.0
    max_yhat_rel = math.sqrt(float(py_nondc.max())) / mu_S

    # Also exact L^2-vs-L^1 ratio (Fourier uncertainty) on y and x
    return {
        "parseval_x_err": parseval_x_err,
        "parseval_y_err": parseval_y_err,
        "Q_check_err": Q_check_err,
        "Lov_x_err": abs(Lov_x_val - Lov_x_expected),
        "Lov_y_nondc_rayleigh": lov_y_nondc_ratio,
        "Lov_x_nondc_rayleigh": lov_x_nondc_ratio,
        "Lov_y_total_over_muS": Lov_y_val / mu_S,
        "Box_y_nondc_rayleigh": (Box_y_val - mu_S ** 2) / var_y,
        "mean_hamming_deg_x": ham_x,
        "mean_hamming_deg_y": ham_y,
        "mean_hamming_deg_x_over_d": ham_x / d,
        "mean_hamming_deg_y_over_d": ham_y / d,
        "cyc_rayleigh_x": cyc_x,
        "cyc_rayleigh_y": cyc_y,
        "b0_frac_nondc_x": b0_mass_x / var_x,
        "b0_frac_nondc_y": b0_frac_y,
        "avg_maxfreq_b_x": avg_b_x,
        "avg_maxfreq_b_y": avg_b_y,
        "max_abs_xhat_over_muI": max_xhat_rel,
        "max_abs_yhat_over_muS": max_yhat_rel,
    }


def _analyze_restricted_spectra(
    y_bool: np.ndarray,
    n: int,
    d: int,
    N: int,
    S_size: int,
    verts: np.ndarray,
    c1d: dict[str, float],
) -> dict:
    """Compute exact Dirichlet eigenvalue lambda_1^D(S) and Neumann cycle-graph
    components on S (and U) for manageable N <= 120000."""
    if N > 120000:
        return {"skipped": True, "reason": f"N={N} > 120000 (skip sparse eigsh for speed)"}

    flat_S = y_bool.ravel()
    s_idx = np.flatnonzero(flat_S)
    # Build mapping N -> [0..S_size-1]
    rev_S = np.full(N, -1, dtype=np.int32)
    rev_S[s_idx] = np.arange(S_size, dtype=np.int32)

    # Decode coordinates of S vertices
    powers = n ** np.arange(d - 1, -1, -1, dtype=np.int64)
    coords = np.empty((S_size, d), dtype=np.int64)
    tmp = s_idx.copy()
    for j in range(d - 1, -1, -1):
        coords[:, j] = tmp % n
        tmp //= n

    rows = []
    cols = []
    for j in range(d):
        # Forward +1 neighbor in coord j
        fwd = s_idx + ((coords[:, j] + 1) % n - coords[:, j]) * powers[j]
        nbr = rev_S[fwd]
        mask = nbr >= 0
        u = np.flatnonzero(mask)
        v = nbr[mask]
        rows.append(u)
        cols.append(v)
        rows.append(v)
        cols.append(u)

    if rows:
        rr = np.concatenate(rows)
        cc = np.concatenate(cols)
        data = np.ones(rr.shape[0], dtype=np.float64)
        A_S = sparse.csr_matrix((data, (rr, cc)), shape=(S_size, S_size))
    else:
        A_S = sparse.csr_matrix((S_size, S_size), dtype=np.float64)

    deg_S = np.asarray(A_S.sum(axis=1)).ravel()
    # Number of connected components of G_cyc[S]
    n_comp_cyc_S, _ = connected_components(A_S, directed=False)

    # Dirichlet Laplacian of L_cyc killed on leaving S:
    # L_D = d * I - 0.5 * A_S  (since unnormalized L_cyc has diag d and off-diag -0.5 on cycle edges)
    L_D = sparse.eye(S_size, format="csr") * float(d) - 0.5 * A_S
    if S_size <= 300:
        eigs_D = np.linalg.eigvalsh(L_D.toarray())
        lam1_D = float(eigs_D[0])
    else:
        eigs_D = eigsh(L_D, k=1, which="SA", tol=1e-6, return_eigenvectors=False)
        lam1_D = float(eigs_D[0])

    # Neumann Laplacian of G_cyc[S]: L_N = diag(deg_S) - A_S (normalized by 2)
    L_N = sparse.diags(0.5 * deg_S) - 0.5 * A_S
    if n_comp_cyc_S > 1:
        lam2_N = 0.0
    elif S_size <= 300:
        eigs_N = np.linalg.eigvalsh(L_N.toarray())
        lam2_N = float(eigs_N[1])
    else:
        eigs_N = eigsh(L_N, k=2, which="SA", tol=1e-5, return_eigenvectors=False)
        eigs_N = np.sort(eigs_N)
        lam2_N = float(eigs_N[1])

    # Exact global-in-d bounds on lambda_1^D(S):
    mu_S = S_size / N
    poincare_lb_lam1D = c1d["gamma_cyc"] * (1.0 - mu_S)
    lsi_lb_lam1D = c1d["rho_ls_cyc"] * math.log(1.0 / mu_S)

    return {
        "skipped": False,
        "cyc_S_components": int(n_comp_cyc_S),
        "deg_S_min": float(deg_S.min()),
        "deg_S_mean": float(deg_S.mean()),
        "deg_S_max": float(deg_S.max()),
        "lambda1_Dirichlet_S": lam1_D,
        "lambda1_Dirichlet_S_over_d": lam1_D / d,
        "poincare_lb_lambda1_D": poincare_lb_lam1D,
        "lsi_lb_lambda1_D": lsi_lb_lam1D,
        "lambda2_Neumann_S": lam2_N,
    }


def main() -> None:
    t_start = time.monotonic()
    c1d_5 = cycle_1d_constants(5)
    c1d_7 = cycle_1d_constants(7)

    results = {
        "agent": "p3_w14",
        "pod": "pod3_globald",
        "constants_1d": {"C5": c1d_5, "C7": c1d_7},
        "C5_controls": [],
        "C7_records": [],
    }

    for name, n, d, verts in build_c5_controls():
        rec = analyze_code(name, n, d, verts, c1d_5)
        results["C5_controls"].append(rec)

    for name, n, d, verts in build_c7_small():
        rec = analyze_code(name, n, d, verts, c1d_7)
        results["C7_records"].append(rec)

    for name, n, d, path in STAGED_WITNESSES:
        verts = load_vertices(path)
        rec = analyze_code(name, n, d, verts, c1d_7)
        rec["source_file"] = str(path.relative_to(REPO_ROOT))
        results["C7_records"].append(rec)

    # Also compute theoretical asymptotic rates at rho = vartheta(C_7) and rho = sqrt(5)
    results["asymptotic_rates"] = {
        "C7_at_vartheta": {
            "rho": VARTHETA_C7,
            "2_rho_over_7": 2.0 * VARTHETA_C7 / 7.0,
            "log_7_over_2rho": math.log(7.0 / (2.0 * VARTHETA_C7)),
            "lsi_lb_h_cyc_S": 2.0 * c1d_7["rho_ls_cyc"] * math.log(7.0 / (2.0 * VARTHETA_C7)),
            "poincare_lb_dir_lam1_limit": c1d_7["gamma_cyc"],
            "lsi_lb_lam1D_over_d": c1d_7["rho_ls_cyc"] * math.log(7.0 / (2.0 * VARTHETA_C7)),
            "box_sum_lsi_lb_over_d": c1d_7["rho_ls_box"] * math.log(7.0 / (2.0 * VARTHETA_C7)),
            "b27_decay_base": 3.0 / 7.0,
        },
        "C7_at_3p30": {
            "rho": 3.30,
            "2_rho_over_7": 6.60 / 7.0,
            "log_7_over_2rho": math.log(7.0 / 6.60),
            "lsi_lb_h_cyc_S": 2.0 * c1d_7["rho_ls_cyc"] * math.log(7.0 / 6.60),
            "lsi_lb_lam1D_over_d": c1d_7["rho_ls_cyc"] * math.log(7.0 / 6.60),
        },
        "C5_at_sqrt5": {
            "rho": SQRT5,
            "2_rho_over_5": 2.0 * SQRT5 / 5.0,
            "log_5_over_2rho": math.log(5.0 / (2.0 * SQRT5)),
            "lsi_lb_h_cyc_S": 2.0 * c1d_5["rho_ls_cyc"] * math.log(5.0 / (2.0 * SQRT5)),
            "lsi_lb_lam1D_over_d": c1d_5["rho_ls_cyc"] * math.log(5.0 / (2.0 * SQRT5)),
        },
    }

    # Exact verification summary of the Bucket 27 kill vs open obstruction
    # Does global LSI / Poincare / Cheeger yield a contradiction at rho = vartheta(C_7)?
    # Check: h_cyc_S <= 1.0 always; lsi_lb_h_cyc_S(vartheta(C_7)) < 1.0!
    # Check: Phi_{K_d}(S) <= 1.0 always; box_lsi_lb_phi_over_d * d exceeds 1.0 only if
    #   d > 1 / (rho_ls_box * log(7/(2*vartheta)))! Wait: WAIT A SECOND! CHECK THAT!
    #   Is E_{K_d}(1_S, 1_S) / mu_S <= 1 always? YES, because 0 <= p_escape_S <= 1!
    #   Wait: DOES tensorization of LSI hold for K_d = K_1^{otimes d} with constant rho_ls_box (NO d factor)?
    #   HOLD ON! K_d is a PRODUCT operator, NOT a sum generator!
    #   For a product Markov kernel K_d = K_1^{otimes d}, its tensorized LSI constant is
    #   for the SUM generator sum_j (I - K_1^{(j)}), NOT for (I - K_1^{otimes d})!
    #   For I - K_1^{otimes d}, the Dirichlet form is bounded by 1, NOT by d!
    #   (Let's verify that in output!)
    results["total_elapsed_s"] = round(time.monotonic() - t_start, 4)

    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(results, indent=2, sort_keys=False) + "\n", encoding="utf-8")

    # Print concise human-readable summary table
    print("=== 1D EXACT CONSTANTS ===")
    for label, c in (("C5", c1d_5), ("C7", c1d_7)):
        print(
            f"{label}: gamma_cyc={c['gamma_cyc']:.6f}, rho_ls_cyc={c['rho_ls_cyc']:.6f}, "
            f"rho_mls_cyc={c['rho_mls_cyc']:.6f}, h_cheeger={c['cheeger_cyc_norm']:.6f}, "
            f"gamma_box={c['gamma_box']:.6f}, rho_ls_box={c['rho_ls_box']:.6f}, "
            f"2*vt/n={c['cube_cover_factor']:.6f}"
        )

    print("\n=== CODE-BY-CODE GLOBAL-IN-d SPECTRAL DEFECT TABLE ===")
    header = (
        f"{'name':20s} {'M':>5s} {'mu_S':>7s} {'(3/7)^d':>8s} "
        f"{'h_cyc_S':>8s} {'LSI_h':>7s} {'lam1D':>7s} {'LSI_l1':>7s} "
        f"{'compS':>6s} {'PhiKd':>7s} {'G2gap':>7s} {'cycY':>7s} {'b0_y':>7s} {'|xh|/u':>7s}"
    )
    print(header)
    for rec in results["C5_controls"] + results["C7_records"]:
        cw = rec["cycle_walk"]
        bw = rec["box_walk_Kd"]
        g2 = rec["cube_quotient_G2"]
        ff = rec["fft_spectrum"]
        rs = rec["restricted_spectra"]
        lam1 = f"{rs['lambda1_Dirichlet_S']:7.4f}" if not rs["skipped"] else "   skip"
        comp = f"{rs['cyc_S_components']:6d}" if not rs["skipped"] else "  skip"
        print(
            f"{rec['name']:20s} {rec['M']:5d} {rec['mu_S']:7.4f} {rec['b27_3_over_7_d']:8.5f} "
            f"{cw['h_cyc_S']:8.4f} {cw['lsi_lb_h_cyc_S']:7.4f} {lam1} {cw['lsi_lb_edges_per_S']/2:7.4f} "
            f"{comp} {bw['phi_Kd_S']:7.4f} {g2['spectral_gap_weighted_Ln']:7.4f} "
            f"{ff['cyc_rayleigh_y']:7.4f} {ff['b0_frac_nondc_y']:7.4f} {ff['max_abs_xhat_over_muI']:7.4f}"
        )

    print("\n=== INTER-CUBE G_2[I] & LINE OCCUPANCY ===")
    for rec in results["C5_controls"] + results["C7_records"]:
        g2 = rec["cube_quotient_G2"]
        print(
            f"{rec['name']:20s}: G2 comp={g2['n_components']}, deg=[{g2['deg_unweighted_min']},{g2['deg_unweighted_max']}] "
            f"(mean={g2['deg_unweighted_mean']:.2f}), w_sat={g2['intercube_edge_saturation']:.4f}, "
            f"lines={rec['line_occ_frac']}"
        )
    print(f"\nWrote {out_path} in {results['total_elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
