#!/usr/bin/env python3
"""p4_w02: Flat-spectrum independent set synthesis in C_7^{box 5}.

Tests whether large independent sets in C_7^{box 5} (M >= 260..367) can achieve
flat 5D Fourier spectra (minimizing max_{chi!=0} |xhat(chi)| and/or b=1 Parseval
share) near (vartheta - eps)^5, or whether Bohr/b=1 concentration re-emerges as
M approaches the staged record W55555 (M=367) and vartheta(C_7)^5 = 401.9645.

All reported independent sets undergo TWO independent exact zero-conflict checks
(pairwise modular distance AND closed-neighborhood occupancy) plus exact 5D FFT
Parseval verification.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

N = 7
D = 5
VOL = N**D  # 16807
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_5 = VARTHETA_C7**5
THETA_LB_LEAN = 3.258840066218353
THETA_LB_LEAN_5 = THETA_LB_LEAN**5

# Precompute repository root relative to this script
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]
W55555_PATH = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
OUT_PATH = SCRIPT_DIR / "output.json"


# ---------------------------------------------------------------------------
# Coordinate / graph helpers
# ---------------------------------------------------------------------------
def build_coords() -> np.ndarray:
    """Array of shape (16807, 5) with base-7 digits of each index."""
    idx = np.arange(VOL, dtype=np.int32)
    coords = np.zeros((VOL, D), dtype=np.int8)
    for j in range(D - 1, -1, -1):
        coords[:, j] = idx % N
        idx //= N
    return coords


def coords_to_idx(coords: np.ndarray) -> np.ndarray:
    """Map (..., 5) int array mod 7 to flat indices in [0, 16807)."""
    c = np.asarray(coords, dtype=np.int32) % N
    return (((c[..., 0] * N + c[..., 1]) * N + c[..., 2]) * N + c[..., 3]) * N + c[..., 4]


def build_neighbors(coords: np.ndarray) -> np.ndarray:
    """Closed neighborhood table NEIGH[v] of shape (16807, 243) int32."""
    offs_1d = np.array([-1, 0, 1], dtype=np.int8)
    grid = np.stack(np.meshgrid(*([offs_1d] * D), indexing="ij"), axis=-1).reshape(-1, D)
    # grid has shape (243, 5)
    neigh_coords = (coords[:, None, :].astype(np.int16) + grid[None, :, :].astype(np.int16)) % N
    return coords_to_idx(neigh_coords).astype(np.int32)


def build_rfft_tables():
    """Precompute basis tables for fast exact incremental 5D rfftn updates."""
    omega = np.exp(-2j * np.pi / N)
    # rfftn output shape for (7,7,7,7,7) is (7,7,7,7,4)
    shape = (N, N, N, N, N // 2 + 1)
    k_full = np.arange(N, dtype=np.int32)
    k_half = np.arange(N // 2 + 1, dtype=np.int32)
    v_arr = np.arange(N, dtype=np.int32)
    # T1[v, k] = omega^(v*k)
    T_full = omega ** np.outer(v_arr, k_full)  # (7, 7) complex128
    T_half = omega ** np.outer(v_arr, k_half)  # (7, 4) complex128
    W0 = T_full[:, :, None, None, None, None]
    W1 = T_full[:, None, :, None, None, None]
    W2 = T_full[:, None, None, :, None, None]
    W3 = T_full[:, None, None, None, :, None]
    W4 = T_half[:, None, None, None, None, :]

    mult = np.full(shape, 2.0, dtype=np.float64)
    mult[..., 0] = 1.0

    # Stratum b(chi) = #{j : chi_j in {3, 4}}
    grids = np.indices(shape)
    b = sum(((g == 3) | (g == 4)).astype(np.int8) for g in grids)
    non_dc = np.ones(shape, dtype=bool)
    non_dc[(0, 0, 0, 0, 0)] = False
    b1_mask = (b == 1) & non_dc
    b0_mask = (b == 0) & non_dc
    return shape, (W0, W1, W2, W3, W4), mult, b, non_dc, b1_mask, b0_mask


def vertex_phase(coords: np.ndarray, tables, v_idx: int) -> np.ndarray:
    W0, W1, W2, W3, W4 = tables
    c0, c1, c2, c3, c4 = coords[v_idx]
    return W0[c0] * W1[c1] * W2[c2] * W3[c3] * W4[c4]


# ---------------------------------------------------------------------------
# Exact independent-set verification & full 5D FFT profile
# ---------------------------------------------------------------------------
def verify_independent_set_exact(verts: np.ndarray, neigh: np.ndarray) -> dict[str, Any]:
    """Two independent exact zero-conflict checks on vertices in C_7^{box 5}."""
    verts = np.asarray(verts, dtype=np.int8)
    M = int(verts.shape[0])
    assert verts.shape == (M, D)
    assert np.all((verts >= 0) & (verts < N))
    idx = coords_to_idx(verts)
    unique_count = int(len(np.unique(idx)))

    # Check 1: exact O(M^2) pairwise modular cyclic distance
    diffs = np.abs(verts[:, None, :].astype(np.int16) - verts[None, :, :].astype(np.int16))
    cdist = np.minimum(diffs, N - diffs)
    adj = np.all(cdist <= 1, axis=2)
    np.fill_diagonal(adj, False)
    pairwise_conflicts = int(adj.sum() // 2)

    # Check 2: exact 2^5-cube packing check (I + {0,1}^5 must be disjoint everywhere!)
    cube_offs = np.stack(
        np.meshgrid(*([np.array([0, 1], dtype=np.int16)] * D), indexing="ij"), axis=-1
    ).reshape(-1, D)
    cube_pts = (verts[:, None, :].astype(np.int16) + cube_offs[None, :, :]) % N
    cube_idx = coords_to_idx(cube_pts).ravel()
    cube_counts = np.bincount(cube_idx, minlength=VOL)
    max_cube_occ = int(cube_counts.max()) if M > 0 else 0
    cube_violations = int(np.sum(cube_counts > 1))

    # Check 3: closed-neighborhood occupancy on I itself must be 1 for every v in I
    occ = np.zeros(VOL, dtype=np.int16)
    for v in idx:
        occ[neigh[v]] += 1
    max_occ_on_I = int(occ[idx].max()) if M > 0 else 0
    occ_on_I_violations = int(np.sum(occ[idx] != 1))

    ok = (
        (unique_count == M)
        and (pairwise_conflicts == 0)
        and (cube_violations == 0)
        and (max_cube_occ <= 1)
        and (occ_on_I_violations == 0)
    )
    return {
        "ok": ok,
        "M": M,
        "unique_count": unique_count,
        "pairwise_conflicts": pairwise_conflicts,
        "max_cube_occ": max_cube_occ,
        "cube_violations": cube_violations,
        "max_closed_neighborhood_occ_on_I": max_occ_on_I,
        "occ_on_I_violations": occ_on_I_violations,
    }


def f7_rank(vectors: np.ndarray) -> int:
    """Exact rank of a matrix over F_7."""
    if vectors.size == 0:
        return 0
    A = (vectors.astype(np.int64) % 7).copy()
    m, n = A.shape
    r = 0
    for col in range(n):
        pivot = -1
        for row in range(r, m):
            if A[row, col] % 7 != 0:
                pivot = row
                break
        if pivot == -1:
            continue
        if pivot != r:
            A[[r, pivot]] = A[[pivot, r]]
        inv = pow(int(A[r, col]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for row in range(m):
            if row != r and A[row, col] != 0:
                factor = A[row, col]
                A[row] = (A[row] - factor * A[r]) % 7
        r += 1
        if r == m:
            break
    return r


def profile_witness(verts: np.ndarray, neigh: np.ndarray, name: str) -> dict[str, Any]:
    """Complete exact zero-conflict verification + full 5D FFT profile."""
    verts = np.asarray(verts, dtype=np.int8)
    M = int(verts.shape[0])
    ver = verify_independent_set_exact(verts, neigh)
    if not ver["ok"]:
        raise RuntimeError(f"Witness {name} FAILED exact zero-conflict check: {ver}")

    x = np.zeros((N,) * D, dtype=np.float64)
    x[tuple(verts.T)] = 1.0
    X = np.fft.fftn(x) / M
    mag2 = np.abs(X) ** 2
    mag = np.sqrt(mag2)

    non_dc = np.ones((N,) * D, dtype=bool)
    non_dc[(0,) * D] = False
    chi = np.indices((N,) * D)
    b = sum(((c == 3) | (c == 4)).astype(np.int8) for c in chi)

    P_tot = float(mag2.sum())
    P_expected = float(VOL / M)
    parseval_err = abs(P_tot - P_expected)
    assert parseval_err < 1e-10, f"Parseval error {parseval_err}"
    P_ndc = float(mag2[non_dc].sum())
    rms = math.sqrt(P_ndc / (VOL - 1))

    # Max non-DC mode
    mag_ndc = mag.copy()
    mag_ndc[(0,) * D] = -1.0
    max_flat = int(np.argmax(mag_ndc))
    max_idx = np.unravel_index(max_flat, mag_ndc.shape)
    max_abs = float(mag_ndc[max_idx])
    max_b = int(b[max_idx])

    # Stratum shares & maxima
    b_shares_ndc: dict[str, float] = {}
    b_shares_tot: dict[str, float] = {}
    b_max: dict[str, float] = {}
    b_counts: dict[str, int] = {}
    for k in range(D + 1):
        mask = (b == k) & non_dc
        b_counts[str(k)] = int(mask.sum())
        b_shares_ndc[str(k)] = float(mag2[mask].sum() / P_ndc)
        b_shares_tot[str(k)] = float(mag2[mask].sum() / P_tot)
        b_max[str(k)] = float(mag[mask].max())

    P_Bge1 = float(mag2[b >= 1].sum())
    b1_share_Bge1 = float(mag2[b == 1].sum() / P_Bge1) if P_Bge1 > 0 else 0.0

    # Top-2 / L4 / IPR / Additive energy
    L4_ndc = float(np.sum(mag2[non_dc] ** 2))
    ipr = L4_ndc / (P_ndc**2)
    gauss_flat_ipr = 2.0 / (VOL - 1)  # complex Gaussian non-DC modes
    gauss_flat_L4 = gauss_flat_ipr * (P_ndc**2)
    # Exact additive energy E_add = #{(a,b,c,d) in I^4 : a+b=c+d mod 7} = (1/7^5) sum |sum x e^{...}|^4
    E_add = float(np.sum((mag2 * (M * M)) ** 2) / VOL)
    E_add_round = int(round(E_add))
    assert abs(E_add - E_add_round) < 1e-3, f"Non-integer E_add: {E_add}"
    E_add_rand = (M**4) / VOL + 2.0 * (M**2)

    # Max 3-consecutive-coset concentration along axes
    max_3coset_axis = 0.0
    for j in range(D):
        cnt = np.bincount(verts[:, j], minlength=N)
        for s in range(N):
            frac = float((cnt[s] + cnt[(s + 1) % N] + cnt[(s + 2) % N]) / M)
            if frac > max_3coset_axis:
                max_3coset_axis = frac

    # Max 3-consecutive-coset concentration along heaviest non-DC mode
    chi_star = np.array(max_idx, dtype=np.int32)
    proj = (verts.astype(np.int32) @ chi_star) % N
    pcnt = np.bincount(proj, minlength=N)
    max_3coset_topmode = max(
        float((pcnt[s] + pcnt[(s + 1) % N] + pcnt[(s + 2) % N]) / M) for s in range(N)
    )

    # Heavy b=1 mode rank mod 7
    heavy_b1_ranks: dict[str, int] = {}
    heavy_b1_counts: dict[str, int] = {}
    for thr in (0.15, 0.20, 0.25, 0.40):
        pts = np.argwhere((b == 1) & (mag >= thr))
        heavy_b1_counts[f"{thr:.2f}"] = int(len(pts))
        heavy_b1_ranks[f"{thr:.2f}"] = f7_rank(pts)

    # Top-5 modes (deduped up to conjugate pair)
    seen = set()
    top_modes = []
    flat_order = np.argsort(mag_ndc.ravel())[::-1]
    for fi in flat_order:
        idx_t = tuple(int(t) for t in np.unravel_index(int(fi), mag_ndc.shape))
        conj_t = tuple((N - t) % N for t in idx_t)
        canon = min(idx_t, conj_t)
        if canon in seen:
            continue
        seen.add(canon)
        top_modes.append({
            "mode": list(idx_t),
            "b": int(b[idx_t]),
            "abs_xhat": float(mag_ndc[idx_t]),
        })
        if len(top_modes) >= 5:
            break

    # Expected flat-Gaussian max (extreme value estimate over (VOL-1)/2 conjugate pairs)
    n_pairs = (VOL - 1) // 2
    gauss_max_est = rms * math.sqrt(math.log(n_pairs))

    # Quantiles of |xhat| over non-DC modes
    vals_ndc = mag[non_dc]
    p99 = float(np.quantile(vals_ndc, 0.99))
    p95 = float(np.quantile(vals_ndc, 0.95))
    median = float(np.quantile(vals_ndc, 0.50))

    return {
        "name": name,
        "verification": ver,
        "M": M,
        "effective_base": float(M ** (1.0 / D)),
        "frac_of_vartheta5": float(M / VARTHETA_C7_5),
        "frac_of_theta_lb5": float(M / THETA_LB_LEAN_5),
        "parseval_total": P_tot,
        "parseval_expected": P_expected,
        "parseval_err": parseval_err,
        "parseval_non_dc": P_ndc,
        "rms_non_dc": rms,
        "max_abs_xhat": max_abs,
        "max_mode": [int(t) for t in max_idx],
        "max_mode_b": max_b,
        "ratio_max_to_rms": float(max_abs / rms),
        "gauss_max_estimate": float(gauss_max_est),
        "ratio_max_to_gauss_est": float(max_abs / gauss_max_est),
        "b_shares_ndc": b_shares_ndc,
        "b_shares_tot": b_shares_tot,
        "b1_share_ndc": b_shares_ndc["1"],
        "b1_share_Bge1": b1_share_Bge1,
        "b0_share_ndc": b_shares_ndc["0"],
        "b1_excess_vs_uniform_ndc": float(b_shares_ndc["1"] / (b_counts["1"] / (VOL - 1))),
        "b1_excess_vs_uniform_Bge1": float(b1_share_Bge1 / (b_counts["1"] / (VOL - 5**D))),
        "b_max": b_max,
        "L4_non_dc": L4_ndc,
        "gauss_flat_L4": float(gauss_flat_L4),
        "L4_ratio_to_gauss_flat": float(L4_ndc / gauss_flat_L4),
        "ipr": float(ipr),
        "E_add": E_add_round,
        "E_add_over_M3": float(E_add / (M**3)),
        "E_add_ratio_rand": float(E_add / E_add_rand),
        "max_3coset_axis": max_3coset_axis,
        "max_3coset_topmode": max_3coset_topmode,
        "heavy_b1_counts": heavy_b1_counts,
        "heavy_b1_ranks": heavy_b1_ranks,
        "quantiles_abs_xhat": {"median": median, "p95": p95, "p99": p99, "max": max_abs},
        "top_modes": top_modes,
    }


# ---------------------------------------------------------------------------
# Exact optimal lower-dimensional building blocks: C_7^2 (10) & C_7^3 (33)
# ---------------------------------------------------------------------------
def _find_opt_code_small(dim: int, target: int, seed: int = 0) -> np.ndarray:
    """Deterministic greedy + 1-swap / ruin-recreate solver for C_7^dim."""
    rng = np.random.default_rng(seed)
    vol = N**dim
    idx_all = np.arange(vol, dtype=np.int32)
    coords = np.zeros((vol, dim), dtype=np.int8)
    tmp = idx_all.copy()
    for j in range(dim - 1, -1, -1):
        coords[:, j] = tmp % N
        tmp //= N
    offs = np.array([-1, 0, 1], dtype=np.int8)
    grid = np.stack(np.meshgrid(*([offs] * dim), indexing="ij"), axis=-1).reshape(-1, dim)
    neigh = np.zeros((vol, 3**dim), dtype=np.int32)
    for k in range(3**dim):
        nc = (coords + grid[k]) % N
        flat = np.zeros(vol, dtype=np.int32)
        for j in range(dim):
            flat = flat * N + nc[:, j]
        neigh[:, k] = flat

    # Run greedy + 1-conflict-swap plateau walk until target reached
    for restart in range(200):
        occ = np.zeros(vol, dtype=np.int16)
        id_sum = np.zeros(vol, dtype=np.int32)
        in_set = np.zeros(vol, dtype=bool)
        members: list[int] = []

        def add_v(v: int):
            in_set[v] = True
            members.append(v)
            nv = neigh[v]
            occ[nv] += 1
            id_sum[nv] += v

        def rem_v(v: int):
            in_set[v] = False
            members.remove(v)
            nv = neigh[v]
            occ[nv] -= 1
            id_sum[nv] -= v

        # Greedy fill
        order = rng.permutation(vol)
        for v in order:
            if occ[v] == 0:
                add_v(int(v))
        if len(members) >= target:
            return coords[np.array(members[:target])]

        # Plateau 1-swaps to grow
        for _ in range(4000):
            free = np.flatnonzero(occ == 0)
            if free.size > 0:
                add_v(int(free[rng.integers(free.size)]))
                if len(members) >= target:
                    return coords[np.array(members[:target])]
                continue
            cands = np.flatnonzero((occ == 1) & (~in_set))
            if cands.size == 0:
                break
            v = int(cands[rng.integers(cands.size)])
            u = int(id_sum[v])
            rem_v(u)
            add_v(v)
    raise RuntimeError(f"Could not build C_7^{dim} code of size {target}")


def build_keyed_product_330(coords: np.ndarray, neigh: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Exact M=330 independent set in C_7^5 via nonlinearly keyed/transformed C_7^2 x C_7^3.

    I = bigcup_{u in I_2} {u} x (g_u(I_3) + s_u mod 7),
    where g_u in D_{14}^3 rtimes S_3 and s_u in Z_7^3 are independent random transforms.
    Preserves exact zero-conflict independence while destroying product Fourier spikes!
    """
    I2 = _find_opt_code_small(2, 10, seed=7)
    I3 = _find_opt_code_small(3, 33, seed=13)
    # Verify I2 and I3
    for d_sub, S in ((2, I2), (3, I3)):
        diffs = np.abs(S[:, None, :].astype(np.int16) - S[None, :, :].astype(np.int16))
        cd = np.minimum(diffs, N - diffs)
        adj = np.all(cd <= 1, axis=2)
        np.fill_diagonal(adj, False)
        assert int(adj.sum()) == 0

    pts = []
    for u in I2:
        # Random symmetry in D_14^3 rtimes S_3 + random shift in Z_7^3
        perm = rng.permutation(3)
        signs = rng.choice([-1, 1], size=3)
        shift = rng.integers(0, N, size=3)
        fiber = (I3[:, perm] * signs + shift) % N
        for w in fiber:
            pts.append(np.concatenate([u, w]).astype(np.int8))
    arr = np.array(pts, dtype=np.int8)
    assert verify_independent_set_exact(arr, neigh)["ok"]
    return arr


# ---------------------------------------------------------------------------
# Fast state manager & greedy packing / growth
# ---------------------------------------------------------------------------
class ISState:
    __slots__ = ("neigh", "in_set", "occ", "id_sum", "members", "pos")

    def __init__(self, neigh: np.ndarray, init_idx: np.ndarray | None = None):
        self.neigh = neigh
        self.in_set = np.zeros(VOL, dtype=bool)
        self.occ = np.zeros(VOL, dtype=np.int16)
        self.id_sum = np.zeros(VOL, dtype=np.int32)
        self.members: list[int] = []
        self.pos = np.full(VOL, -1, dtype=np.int32)
        if init_idx is not None:
            for v in init_idx:
                self.add(int(v))

    def add(self, v: int) -> None:
        self.pos[v] = len(self.members)
        self.members.append(v)
        self.in_set[v] = True
        nv = self.neigh[v]
        self.occ[nv] += 1
        self.id_sum[nv] += v

    def remove(self, v: int) -> None:
        p = int(self.pos[v])
        last = self.members.pop()
        if p < len(self.members):
            self.members[p] = last
            self.pos[last] = p
        self.pos[v] = -1
        self.in_set[v] = False
        nv = self.neigh[v]
        self.occ[nv] -= 1
        self.id_sum[nv] -= v

    def swap(self, u: int, v: int) -> None:
        self.remove(u)
        self.add(v)

    def copy_indices(self) -> np.ndarray:
        return np.array(self.members, dtype=np.int32)


def greedy_random_is(neigh: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Fast maximal random greedy independent set in C_7^5."""
    st = ISState(neigh)
    order = rng.permutation(VOL)
    for v in order:
        if st.occ[v] == 0:
            st.add(int(v))
    return st.copy_indices()


def grow_is_to_target(
    init_idx: np.ndarray,
    target_M: int,
    neigh: np.ndarray,
    rng: np.random.Generator,
    max_swaps: int = 8000,
) -> np.ndarray:
    """Grow an independent set via free adds + random 1-conflict plateau swaps."""
    st = ISState(neigh, init_idx)
    if len(st.members) >= target_M:
        perm = rng.permutation(len(st.members))[:target_M]
        return np.array([st.members[i] for i in perm], dtype=np.int32)
    for _ in range(max_swaps):
        free = np.flatnonzero(st.occ == 0)
        if free.size > 0:
            st.add(int(free[rng.integers(free.size)]))
            if len(st.members) >= target_M:
                return st.copy_indices()
            continue
        cands = np.flatnonzero((st.occ == 1) & (~st.in_set))
        if cands.size == 0:
            break
        v = int(cands[rng.integers(cands.size)])
        u = int(st.id_sum[v])
        st.swap(u, v)
    return st.copy_indices()


# ---------------------------------------------------------------------------
# Fast exact-delta gradient-guided Fourier-flattening SA
# ---------------------------------------------------------------------------
def optimize_spectral_sa(
    init_verts: np.ndarray,
    coords: np.ndarray,
    neigh: np.ndarray,
    tables_bundle,
    rng: np.random.Generator,
    n_iters: int = 1200,
    mode: str = "max",
    b1_weight: float = 0.0,
    top_k_eval: int = 16,
    temp_start: float = 0.008,
    temp_end: float = 0.00015,
    beta_start: float = 30.0,
    beta_end: float = 250.0,
    kick_every: int = 0,
    track_best_metric: str = "max",
) -> tuple[np.ndarray, dict[str, Any]]:
    """Gradient-guided exact-delta simulated annealing on fixed-size IS in C_7^5.

    mode:
      - 'max': minimize max_{chi!=0} |xhat(chi)| (gradient of logsumexp(beta*|xhat|^2))
      - 'b1': minimize b=1 Parseval share s_1 = sum_{B_1}|xhat|^2 / P_ndc
      - 'joint': minimize max_{chi!=0} |xhat(chi)| + b1_weight * s_1
      - 'l4': minimize L4 = sum_{chi!=0} |xhat(chi)|^4
    """
    shape, basis_tables, mult, b, non_dc, b1_mask, b0_mask = tables_bundle
    idx0 = coords_to_idx(init_verts)
    st = ISState(neigh, idx0)
    M = len(st.members)
    P_ndc = float(VOL / M - 1.0)
    inv_M = 1.0 / M
    inv_M2 = inv_M * inv_M

    # Exact rfftn state F = sum_{v in I} e^{-2pi i <chi, v>/7}
    def recompute_F() -> np.ndarray:
        x = np.zeros((N,) * D, dtype=np.float64)
        for v in st.members:
            c0, c1, c2, c3, c4 = coords[v]
            x[c0, c1, c2, c3, c4] = 1.0
        return np.fft.rfftn(x)

    F = recompute_F()

    def obj_from_F(F_arr: np.ndarray) -> tuple[float, float, float]:
        """Returns (objective, max_abs, b1_share_ndc)."""
        mag2 = (F_arr.real * F_arr.real + F_arr.imag * F_arr.imag) * inv_M2
        mag2_ndc = mag2[non_dc]
        max_abs = math.sqrt(float(mag2_ndc.max()))
        b1_s = float(np.sum(mult[b1_mask] * mag2[b1_mask]) / P_ndc)
        if mode == "max":
            return max_abs, max_abs, b1_s
        if mode == "b1":
            return b1_s, max_abs, b1_s
        if mode == "joint":
            return max_abs + b1_weight * b1_s, max_abs, b1_s
        if mode == "l4":
            l4 = float(np.sum(mult[non_dc] * (mag2_ndc * mag2_ndc)))
            return l4, max_abs, b1_s
        raise ValueError(mode)

    def metric_val(max_abs: float, b1_s: float) -> float:
        if track_best_metric == "b1":
            return b1_s
        if track_best_metric == "joint":
            return max_abs + b1_weight * b1_s
        return max_abs

    cur_obj, cur_max, cur_b1 = obj_from_F(F)
    best_max, best_b1 = cur_max, cur_b1
    best_obj = cur_obj
    best_metric = metric_val(cur_max, cur_b1)
    best_idx = st.copy_indices()
    start_max, start_b1 = cur_max, cur_b1

    # Cache vertex phases for current F members? Compute on demand (~0.04 ms)
    accepts = 0
    kicks = 0
    W_arr = np.zeros(shape, dtype=np.float64)

    for it in range(n_iters):
        frac = it / max(1, n_iters - 1)
        temp = temp_start * ((temp_end / temp_start) ** frac)
        beta = beta_start + (beta_end - beta_start) * frac

        # Optional ruin-and-recreate kick to escape rigid basins
        if kick_every > 0 and it > 0 and (it % kick_every == 0):
            # Save snapshot and attempt remove 2 + add 2 free
            u1 = st.members[int(rng.integers(M))]
            u2 = st.members[int(rng.integers(M))]
            while u2 == u1:
                u2 = st.members[int(rng.integers(M))]
            st.remove(u1)
            st.remove(u2)
            added = []
            ok_kick = True
            for _ in range(2):
                free = np.flatnonzero(st.occ == 0)
                if free.size == 0:
                    ok_kick = False
                    break
                vn = int(free[rng.integers(free.size)])
                st.add(vn)
                added.append(vn)
            if ok_kick:
                F = recompute_F()
                cur_obj, cur_max, cur_b1 = obj_from_F(F)
                kicks += 1
            else:
                for vn in added:
                    st.remove(vn)
                st.add(u1)
                st.add(u2)

        # Build per-mode gradient weights on rfftn grid.
        # NOTE: np.fft.irfftn automatically accounts for the factor-2 conjugate
        # multiplicity on the last axis (k4 in {1,2,3}), so W_arr must NOT be
        # multiplied by `mult`! (Normalization Z still uses `mult`.)
        mag2 = (F.real * F.real + F.imag * F.imag) * inv_M2
        W_arr.fill(0.0)
        if mode == "max":
            m2n = mag2[non_dc]
            mmax = float(m2n.max())
            e_ndc = np.exp(beta * (m2n - mmax))
            Z = float(np.sum(mult[non_dc] * e_ndc))
            W_arr[non_dc] = e_ndc / Z
        elif mode == "b1":
            W_arr[b1_mask] = 1.0 / P_ndc
        elif mode == "joint":
            m2n = mag2[non_dc]
            mmax = float(m2n.max())
            e_ndc = np.exp(beta * (m2n - mmax))
            Z = float(np.sum(mult[non_dc] * e_ndc))
            W_arr[non_dc] = e_ndc / Z
            # Scale b1 weight relative to max gradient magnitude (d max / d m2 = 1 / (2*max))
            W_arr[b1_mask] += (2.0 * max(cur_max, 0.05) * b1_weight / P_ndc)
        elif mode == "l4":
            W_arr[non_dc] = 2.0 * mag2[non_dc]

        # Exact linear gradient G[v] for all 16,807 vertices simultaneously (~0.4 ms)
        G = np.fft.irfftn(W_arr * F, s=(N,) * D, axes=(0, 1, 2, 3, 4)).ravel()

        # Gather legal 1-swap candidates:
        # (a) 1-conflict swaps (v with occ==1, ~in_set, paired with unique u = id_sum[v])
        c1_v = np.flatnonzero((st.occ == 1) & (~st.in_set))
        # (b) free swaps (v with occ==0, paired with top-3 worst u in members)
        free_v = np.flatnonzero(st.occ == 0)

        mem_arr = np.array(st.members, dtype=np.int32)
        u_g = G[mem_arr]

        cand_u_list = []
        cand_v_list = []
        cand_score_list = []
        if c1_v.size > 0:
            c1_u = st.id_sum[c1_v]
            cand_u_list.append(c1_u)
            cand_v_list.append(c1_v)
            cand_score_list.append(G[c1_v] - G[c1_u])
        if free_v.size > 0:
            # Top worst members to drop (up to 4)
            k_drop = min(4, mem_arr.size)
            worst_pos = np.argpartition(u_g, -k_drop)[-k_drop:]
            for wp in worst_pos:
                u_bad = int(mem_arr[wp])
                cand_u_list.append(np.full(free_v.size, u_bad, dtype=np.int32))
                cand_v_list.append(free_v)
                cand_score_list.append(G[free_v] - G[u_bad])

        if not cand_u_list:
            break
        cand_u = np.concatenate(cand_u_list)
        cand_v = np.concatenate(cand_v_list)
        cand_s = np.concatenate(cand_score_list)

        # Select top_k_eval candidates (with small Gaussian noise when exploring)
        if temp > 0 and cand_s.size > top_k_eval:
            # Mix top greedy candidates + slight randomization
            k_sel = min(top_k_eval, cand_s.size)
            noisy = cand_s + rng.normal(0.0, 0.25 * float(np.std(cand_s) + 1e-12), size=cand_s.size)
            pick = np.argpartition(noisy, k_sel - 1)[:k_sel]
        else:
            pick = np.arange(cand_s.size)

        # Evaluate exact objective on selected candidates using fast phase delta
        best_cand_obj = 1e100
        best_cand = None
        for pi in pick:
            u = int(cand_u[pi])
            v = int(cand_v[pi])
            if u == v:
                continue
            delta = vertex_phase(coords, basis_tables, v) - vertex_phase(coords, basis_tables, u)
            F_cand = F + delta
            o, ma, bs = obj_from_F(F_cand)
            if o < best_cand_obj:
                best_cand_obj = o
                best_cand = (u, v, delta, o, ma, bs)

        if best_cand is None:
            continue
        u, v, delta, o, ma, bs = best_cand
        d_obj = o - cur_obj
        # Accept if improving or Metropolis
        accept = (d_obj <= 0.0) or (temp > 0 and rng.random() < math.exp(-d_obj / max(temp, 1e-12)))
        if accept:
            st.swap(u, v)
            F = F + delta
            cur_obj, cur_max, cur_b1 = o, ma, bs
            accepts += 1
            if accepts % 300 == 0:
                F = recompute_F()
            mv = metric_val(cur_max, cur_b1)
            if mv < best_metric:
                best_metric = mv
                best_obj = cur_obj
                best_max = cur_max
                best_b1 = cur_b1
                best_idx = st.copy_indices()

    # Exact final recompute note: caller profiles best_idx with full fftn
    return coords[best_idx], {
        "mode": mode,
        "M": M,
        "n_iters": n_iters,
        "accepts": accepts,
        "kicks": kicks,
        "start_max": float(start_max),
        "start_b1_share_ndc": float(start_b1),
        "end_max": float(cur_max),
        "end_b1_share_ndc": float(cur_b1),
        "best_max": float(best_max),
        "best_b1_share_ndc": float(best_b1),
        "best_obj": float(best_obj),
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261220)
    coords = build_coords()
    neigh = build_neighbors(coords)
    tables = build_rfft_tables()

    # 1. Anchor baseline: staged W55555 (M=367)
    w_raw = json.loads(W55555_PATH.read_text(encoding="utf-8"))
    w367 = np.array(w_raw["vertices"], dtype=np.int8)
    baseline_profile = profile_witness(w367, neigh, "W55555_staged_baseline")
    print(f"[baseline] W55555 M=367 max={baseline_profile['max_abs_xhat']:.5f} "
          f"ratio_rms={baseline_profile['ratio_max_to_rms']:.2f} "
          f"b1={baseline_profile['b1_share_ndc']:.4f} b0={baseline_profile['b0_share_ndc']:.4f} "
          f"L4={baseline_profile['L4_non_dc']:.4f}", flush=True)

    # 2. Random greedy independent sets (how big can pure random greedy get?)
    greedy_sizes = []
    best_greedy = np.array([], dtype=np.int32)
    for k in range(30):
        g = greedy_random_is(neigh, rng)
        greedy_sizes.append(len(g))
        if len(g) > len(best_greedy):
            best_greedy = g
    print(f"[greedy] 30 runs: min={min(greedy_sizes)} med={int(np.median(greedy_sizes))} "
          f"max={max(greedy_sizes)}", flush=True)

    # Track experiments and best witnesses
    experiments: list[dict[str, Any]] = []
    saved_witnesses: dict[str, dict[str, Any]] = {}

    def record(tag: str, verts: np.ndarray, meta: dict[str, Any], save_verts: bool = False):
        prof = profile_witness(verts, neigh, tag)
        entry = {"profile": prof, "opt_meta": meta}
        experiments.append(entry)
        if save_verts:
            saved_witnesses[tag] = {
                "M": int(verts.shape[0]),
                "vertices": [[int(c) for c in row] for row in verts],
            }
        print(f"  [{tag}] M={prof['M']} max={prof['max_abs_xhat']:.5f} "
              f"({prof['ratio_max_to_rms']:.2f}x rms, {prof['ratio_max_to_gauss_est']:.2f}x gauss) "
              f"b1={prof['b1_share_ndc']:.4f} (B>=1:{prof['b1_share_Bge1']:.4f}) "
              f"b0={prof['b0_share_ndc']:.4f} L4={prof['L4_non_dc']:.4f} "
              f"rank_b1@0.25={prof['heavy_b1_ranks']['0.25']} "
              f"3cos_top={prof['max_3coset_topmode']:.3f}", flush=True)
        return prof

    # 3. Suite A: From-scratch independent sets (NO W55555 seed!) at M=260, 280, 300, 315, 330
    print("\n=== Suite A: From-scratch independent sets (no W55555 seed) ===", flush=True)
    # Build largest from-scratch greedy + plateau-grown sets
    grown_scratch = {}
    for target_M in (260, 280, 300, 310):
        idx_init = grow_is_to_target(best_greedy, target_M, neigh, rng, max_swaps=15000)
        if len(idx_init) < target_M:
            print(f"  [scratch] could not grow greedy to M={target_M} (got {len(idx_init)})", flush=True)
            continue
        grown_scratch[target_M] = coords[idx_init]
        v_raw = grown_scratch[target_M]
        record(f"scratch_M{target_M}_init", v_raw, {"mode": "init"})
        v_max, meta_max = optimize_spectral_sa(
            v_raw, coords, neigh, tables, rng,
            n_iters=500, mode="max", top_k_eval=12,
            temp_start=0.006, temp_end=0.0001, track_best_metric="max"
        )
        record(f"scratch_M{target_M}_min_max", v_max, meta_max, save_verts=(target_M in (260, 300, 310)))
        v_b1, meta_b1 = optimize_spectral_sa(
            v_raw, coords, neigh, tables, rng,
            n_iters=400, mode="b1", top_k_eval=12,
            temp_start=0.004, temp_end=0.0001, track_best_metric="b1"
        )
        record(f"scratch_M{target_M}_min_b1", v_b1, meta_b1, save_verts=(target_M == 300))

    # 4. Suite B: Nonlinearly keyed/transformed C_7^2 x C_7^3 (exact M=330, independent of W55555!)
    print("\n=== Suite B: Nonlinearly keyed/transformed C_7^2 x C_7^3 (M=330, + grown) ===", flush=True)
    v330_keyed = build_keyed_product_330(coords, neigh, rng)
    record("keyed330_init", v330_keyed, {"mode": "init"})
    v330_max, m330_max = optimize_spectral_sa(
        v330_keyed, coords, neigh, tables, rng,
        n_iters=900, mode="max", top_k_eval=16,
        temp_start=0.010, temp_end=0.0001, kick_every=150, track_best_metric="max"
    )
    record("keyed330_min_max", v330_max, m330_max, save_verts=True)
    v330_joint, m330_joint = optimize_spectral_sa(
        v330_max, coords, neigh, tables, rng,
        n_iters=600, mode="joint", b1_weight=0.35, top_k_eval=14,
        temp_start=0.005, temp_end=0.0001, kick_every=200, track_best_metric="joint"
    )
    record("keyed330_joint", v330_joint, m330_joint, save_verts=True)
    v330_b1, m330_b1 = optimize_spectral_sa(
        v330_keyed, coords, neigh, tables, rng,
        n_iters=700, mode="b1", top_k_eval=14,
        temp_start=0.006, temp_end=0.0001, kick_every=150, track_best_metric="b1"
    )
    record("keyed330_min_b1", v330_b1, m330_b1, save_verts=True)

    # Also try growing keyed330 to M=340 via free adds / plateau swaps (independent of W55555)
    idx340_try = grow_is_to_target(coords_to_idx(v330_max), 340, neigh, rng, max_swaps=25000)
    print(f"  [keyed330 -> grow 340] achieved M={len(idx340_try)}", flush=True)
    if len(idx340_try) >= 340:
        v340_k = coords[idx340_try[:340]]
        record("keyed340_init", v340_k, {"mode": "init"})
        v340_kmax, m340_kmax = optimize_spectral_sa(
            v340_k, coords, neigh, tables, rng,
            n_iters=700, mode="max", top_k_eval=14,
            temp_start=0.008, temp_end=0.0001, kick_every=180, track_best_metric="max"
        )
        record("keyed340_min_max", v340_kmax, m340_kmax, save_verts=True)

    # 5. Suite C: Adiabatic flattening from W55555 (M=367) and thinned W55555 (M=360, 350, 340, 330, 320, 300)
    print("\n=== Suite C: Flattening W55555 (M=367) and random subsamples (M=360..300) ===", flush=True)
    for target_M in (367, 360, 350, 340, 330, 320, 300):
        if target_M == 367:
            v_seed = w367.copy()
        else:
            perm = rng.permutation(len(w367))[:target_M]
            v_seed = w367[perm]
        n_it = 1000 if target_M >= 350 else 750
        v_max, m_max = optimize_spectral_sa(
            v_seed, coords, neigh, tables, rng,
            n_iters=n_it, mode="max", top_k_eval=16,
            temp_start=0.012, temp_end=0.00015, kick_every=180 if target_M < 367 else 0,
            track_best_metric="max"
        )
        record(f"W_M{target_M}_min_max", v_max, m_max, save_verts=(target_M in (340, 350, 360, 367)))
        v_b1, m_b1 = optimize_spectral_sa(
            v_seed, coords, neigh, tables, rng,
            n_iters=600, mode="b1", top_k_eval=14,
            temp_start=0.008, temp_end=0.0001, kick_every=180 if target_M < 367 else 0,
            track_best_metric="b1"
        )
        record(f"W_M{target_M}_min_b1", v_b1, m_b1, save_verts=(target_M in (340, 367)))

    # 6. Extra deep flattening push on M=367 (can W55555's Bohr spike be broken AT ALL at M=367?)
    print("\n=== Suite D: Deep flattening push on W55555 (M=367, l4 -> max) ===", flush=True)
    v367_l4, m367_l4 = optimize_spectral_sa(
        w367, coords, neigh, tables, rng,
        n_iters=1000, mode="l4", top_k_eval=16,
        temp_start=0.05, temp_end=0.0005, kick_every=0, track_best_metric="max"
    )
    record("W_M367_l4_pass", v367_l4, m367_l4)
    v367_deep, m367_deep = optimize_spectral_sa(
        v367_l4, coords, neigh, tables, rng,
        n_iters=1200, mode="max", top_k_eval=18,
        temp_start=0.008, temp_end=0.00008, kick_every=0, track_best_metric="max"
    )
    record("W_M367_deep_min_max", v367_deep, m367_deep, save_verts=True)

    # Also test M=340 deep joint push starting from W_M340_min_max
    w340_prof_entry = next(e for e in experiments if e["profile"]["name"] == "W_M340_min_max")
    v340_start = np.array(saved_witnesses["W_M340_min_max"]["vertices"], dtype=np.int8)
    v340_deep, m340_deep = optimize_spectral_sa(
        v340_start, coords, neigh, tables, rng,
        n_iters=1000, mode="joint", b1_weight=0.25, top_k_eval=16,
        temp_start=0.006, temp_end=0.00008, kick_every=200, track_best_metric="joint"
    )
    record("W_M340_deep_joint", v340_deep, m340_deep, save_verts=True)

    # Reference random-subset (non-IS) flat baseline for M=300, 340, 367
    rand_baselines = {}
    for rm in (260, 300, 330, 340, 350, 360, 367):
        maxes, b1s, l4s = [], [], []
        for _ in range(10):
            ri = rng.choice(VOL, size=rm, replace=False)
            x = np.zeros((N,) * D, dtype=np.float64)
            x[tuple(coords[ri].T)] = 1.0
            X = np.fft.fftn(x) / rm
            m2 = np.abs(X) ** 2
            m2[(0,) * D] = 0.0
            pndc = float(m2.sum())
            maxes.append(float(np.sqrt(m2.max())))
            chi = np.indices((N,) * D)
            bm = sum(((c == 3) | (c == 4)).astype(np.int8) for c in chi)
            b1s.append(float(m2[bm == 1].sum() / pndc))
            l4s.append(float((m2**2).sum()))
        rand_baselines[str(rm)] = {
            "mean_max_abs_xhat": float(np.mean(maxes)),
            "mean_b1_share_ndc": float(np.mean(b1s)),
            "mean_L4_non_dc": float(np.mean(l4s)),
            "uniform_b1_share_ndc": float(6250 / (VOL - 1)),
            "uniform_b1_share_Bge1": float(6250 / (VOL - 5**D)),
            "uniform_b0_share_ndc": float((5**D - 1) / (VOL - 1)),
        }

    elapsed = time.perf_counter() - t0
    out = {
        "agent": "p4_w02",
        "pod": "pod4_witness",
        "elapsed_seconds": round(elapsed, 3),
        "constants": {
            "N": N,
            "D": D,
            "VOL": VOL,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_C7_pow5": VARTHETA_C7_5,
            "theta_LB_lean": THETA_LB_LEAN,
            "theta_LB_lean_pow5": THETA_LB_LEAN_5,
            "uniform_b0_share_ndc": float((5**D - 1) / (VOL - 1)),
            "uniform_b1_share_ndc": float(6250 / (VOL - 1)),
            "uniform_b1_share_Bge1": float(6250 / (VOL - 5**D)),
        },
        "greedy_random_30_sizes": {
            "min": int(min(greedy_sizes)),
            "median": float(np.median(greedy_sizes)),
            "max": int(max(greedy_sizes)),
            "all": [int(s) for s in greedy_sizes],
        },
        "baseline_W55555": baseline_profile,
        "random_non_is_baselines": rand_baselines,
        "experiments": experiments,
        "saved_witnesses": saved_witnesses,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDone in {elapsed:.1f}s. Saved {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
