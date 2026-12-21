#!/usr/bin/env python3
"""Global Pirogov-Sinai Contour / Peierls Defect-Energy Audit on Z_7^d (p1_sm_w2).

Measures global all-d-coordinate 3-coset Bohr defect energy, ground-state core
occupation, exact shift-overlap via FFT, defect-contour percolation, and
Fourier b-weight shares across staged C_7^d records (d=4..7: 108, 367, 1109,
3670, 3686), exact small optimal codes (d=1..3: 3, 10, 33), pure 3-coset
ground-state / slab controls, C_5^4 controls (linear & nonlinear keyed-flat),
and deterministic disordered-flat (random greedy-MIS) nulls.

Also proves/verifies:
  1. Neutral-Flip Peierls Instability: around I_0 = {0,2,4}^d, |N[v] cap I_0| = 2^{m_2(v)},
     giving N_0(d) = 5^d - 3^d = ((5/3)^d - 1)|I_0| zero-energy single-vertex flips
     (Kotecky-Preiss activity diverges exponentially at every fugacity lambda > 0).
     Same instability holds on C_5^d with N_0(d) = 4^d - 2^d = (2^d - 1)|I_0|.
  2. Sanov / Hamming-ball critical defect rate delta_c where
     V(delta) = q * exp(-KL(delta || (q-r)/q)) crosses vartheta(C_7) / Theta_LB / sqrt(5).
  3. Exact Lovasz tensor-power pseudo-moment M_d^* = vartheta^d (X_1^*)^{tensor d}
     3-coset variance and dual support {0,3,4}^d (vs 98.5%-99.5% outside {0,3,4}^d
     in staged records).
  4. Explicit comparison against Bucket 19 (2^d-cube hole counting decaying as
     (2*vartheta/7)^d = 0.947905^d -> 0) and Bucket 27 (O(1) conditioning
     1 - (k-1)(3/7)^d), plus honest audit showing the pigeonhole defect floor
     1 - 3^d/|I| is a non-separating tautology.

Outputs JSON to output.json in the same directory (and prints concise summary).
"""
from __future__ import annotations

import json
import math
import re
import time
from collections import Counter
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np

# Fixed repository root (script sits at .../runs/round1/pod1_transplant/subteams/statistical_mechanics/p1_sm_w2/script.py)
HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[8]

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_C23 = 3.2588407547461085
SQRT5 = math.sqrt(5.0)
R_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))  # 0.5549581320873712
PHI_INV = (SQRT5 - 1.0) / 2.0                # 0.6180339887498949

STAGED_PATHS = {
    "C7_d4_108": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    "C7_d5_367": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    "C7_d6_1109": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    "C7_d7_3670": REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
    "C7_d7_3686": REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
}
LEAN_SMALL_POWERS = REPO_ROOT / "ShannonC7/SmallPowers.lean"


# ---------------------------------------------------------------------------
# Code loaders & independent-set verifier
# ---------------------------------------------------------------------------

def load_json_code(path: Path) -> np.ndarray:
    data = json.loads(path.read_text(encoding="utf-8"))
    return np.array(data["vertices"], dtype=np.int64)


def load_txt_code(path: Path) -> np.ndarray:
    rows = [
        [int(x) for x in line.split()]
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    return np.array(rows, dtype=np.int64)


def parse_c7_pow3_from_lean(path: Path) -> np.ndarray:
    """Read-only parser for c7Pow3Trie (33 vertices) in ShannonC7/SmallPowers.lean."""
    text = path.read_text(encoding="utf-8")
    pat = re.compile(
        r"^def\s+c7Pow3Trie\s*:[^\n]*:=\s*\n?(.*?)(?=\n(?:def|theorem|private|/--|#|\Z))",
        re.MULTILINE | re.DOTALL,
    )
    m = pat.search(text)
    if not m:
        raise RuntimeError("Could not find c7Pow3Trie in SmallPowers.lean")
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = 0

    def parse_node(depth: int) -> list[tuple[int, ...]]:
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            res = parse_node(depth)
            assert tokens[pos] == ")"
            pos += 1
            return res
        if tok == ".empty":
            pos += 1
            return []
        if tok == ".leaf":
            pos += 1
            assert depth == 0
            return [()]
        if tok == ".node":
            pos += 1
            assert depth > 0
            pts: list[tuple[int, ...]] = []
            for digit in range(7):
                for t in parse_node(depth - 1):
                    pts.append((digit,) + t)
            return pts
        raise ValueError(f"Unexpected token {tok}")

    pts = parse_node(3)
    assert len(pts) == 33, f"Expected 33, got {len(pts)}"
    return np.array(pts, dtype=np.int64)


def find_c7_pow2_exact() -> np.ndarray:
    """Deterministic backtracking for an exact 10-vertex IS in C_7^{boxtimes 2}."""
    pts = [(i, j) for i in range(7) for j in range(7)]
    adj: dict[tuple[int, int], set[tuple[int, int]]] = {}
    for u in pts:
        adj[u] = {
            v for v in pts
            if v != u and all(min((u[k] - v[k]) % 7, (v[k] - u[k]) % 7) <= 1 for k in range(2))
        }
    best: list[tuple[int, int]] = []

    def bt(cand: list[tuple[int, int]], chosen: list[tuple[int, int]]) -> bool:
        if len(chosen) == 10:
            best.extend(chosen)
            return True
        if len(chosen) + len(cand) < 10:
            return False
        for idx, u in enumerate(cand):
            nxt = [v for v in cand[idx + 1:] if v not in adj[u]]
            chosen.append(u)
            if bt(nxt, chosen):
                return True
            chosen.pop()
        return False

    cand0 = [v for v in pts if v != (0, 0) and v not in adj[(0, 0)]]
    ok = bt(cand0, [(0, 0)])
    assert ok and len(best) == 10
    return np.array(best, dtype=np.int64)


def build_product_gs(q: int, d: int) -> np.ndarray:
    """Canonical pure r-coset ground state I_0 = {0, 2, ..., 2(r-1)}^d."""
    r = q // 2
    base = [2 * t for t in range(r)]
    grid = np.meshgrid(*([base] * d), indexing="ij")
    return np.stack([g.ravel() for g in grid], axis=1).astype(np.int64)


def build_c5_linear_4d() -> np.ndarray:
    return np.array(
        [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)],
        dtype=np.int64,
    )


def build_c5_keyed_flat_4d() -> np.ndarray:
    """Canonical nonlinear keyed-flat C_5^4 matching scripts/calibration_suite.py."""
    return np.array(
        [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)],
        dtype=np.int64,
    )


def verify_indep(V: np.ndarray, q: int) -> bool:
    """Exact verification of uniqueness and pairwise Lee-L_inf distance >= 2."""
    M, d = V.shape
    if M == 0:
        return True
    if np.any(V < 0) or np.any(V >= q):
        return False
    # Uniqueness via base-q encoding (fits in int64 for q^d <= 7^7 = 823,543)
    powers = q ** np.arange(d - 1, -1, -1, dtype=np.int64)
    ids = V @ powers
    if len(np.unique(ids)) != M:
        return False
    for i in range(0, M, 250):
        B = V[i:i + 250]
        diff = np.abs(B[:, None, :] - V[None, :, :])
        lee = np.minimum(diff, q - diff)
        mx = lee.max(axis=2)
        for r in range(B.shape[0]):
            mx[r, i + r] = q
        if np.any(mx <= 1):
            return False
    return True


def random_greedy_mis(q: int, d: int, seed: int) -> np.ndarray:
    """Deterministic disordered-flat random greedy maximal independent set on C_q^d."""
    rng = np.random.default_rng(seed)
    n = q ** d
    perm = rng.permutation(n)
    blocked = np.zeros(n, dtype=bool)
    # Precompute offsets of closed ball {-1, 0, 1}^d in coordinate form
    offsets = np.indices((3,) * d).reshape(d, -1).T - 1  # (3^d, d)
    powers = q ** np.arange(d - 1, -1, -1, dtype=np.int64)
    chosen: list[np.ndarray] = []
    for idx in perm:
        if blocked[idx]:
            continue
        # Decode idx to coords
        coords = np.empty(d, dtype=np.int64)
        tmp = int(idx)
        for j in range(d - 1, -1, -1):
            coords[j] = tmp % q
            tmp //= q
        chosen.append(coords)
        nbrs = (coords[None, :] + offsets) % q
        nbr_ids = nbrs @ powers
        blocked[nbr_ids] = True
    return np.stack(chosen, axis=0)


# ---------------------------------------------------------------------------
# Linear algebra over F_q & global Bohr-defect analysis
# ---------------------------------------------------------------------------

def gf_rank(rows: list[np.ndarray], p: int) -> int:
    if not rows:
        return 0
    M = [[int(x) % p for x in r] for r in rows]
    nrows, ncols = len(M), len(M[0])
    rk = 0
    for c in range(ncols):
        piv = None
        for r in range(rk, nrows):
            if M[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = pow(M[rk][c], p - 2, p)
        M[rk] = [(x * inv) % p for x in M[rk]]
        for r in range(nrows):
            if r != rk and M[r][c] != 0:
                f = M[r][c]
                M[r] = [(M[r][j] - f * M[rk][j]) % p for j in range(ncols)]
        rk += 1
    return rk


def kl_bern(p: float, q: float) -> float:
    if p <= 0.0:
        return -math.log(1.0 - q)
    if p >= 1.0:
        return -math.log(q)
    return p * math.log(p / q) + (1.0 - p) * math.log((1.0 - p) / (1.0 - q))


def sanov_vol_rate(delta: float, q: int, r: int) -> float:
    """Asymptotic base of Hamming-ball size around an r-coset box in Z_q^d."""
    return q * math.exp(-kl_bern(delta, (q - r) / q))


def solve_delta_c(target: float, q: int, r: int) -> float:
    lo, hi = 0.0, (q - r) / q
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if sanov_vol_rate(mid, q, r) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def select_top_bohr_basis(V: np.ndarray, q: int) -> tuple[np.ndarray, list[dict[str, Any]], np.ndarray]:
    """Select rank-d greedy top-amplitude Fourier basis over F_q^d and optimal r-coset windows."""
    M, d = V.shape
    r_win = q // 2
    ind = np.zeros([q] * d, dtype=np.float64)
    ind[tuple(V.T)] = 1.0
    F = np.fft.fftn(ind) / float(M)
    absF = np.abs(F)
    absF_nondc = absF.copy()
    absF_nondc.flat[0] = 0.0
    order = np.argsort(absF_nondc.ravel())[::-1]

    basis: list[np.ndarray] = []
    info: list[dict[str, Any]] = []
    for idx in order:
        chi = tuple(int(x) for x in np.unravel_index(idx, (q,) * d))
        if all(x == 0 for x in chi):
            continue
        chi_arr = np.array(chi, dtype=np.int64)
        if gf_rank(basis + [chi_arr], q) > len(basis):
            best = (-1, -1, None, None)
            for c in range(1, q):
                ch = (chi_arr * c) % q
                vals = (V @ ch) % q
                cnt = np.bincount(vals, minlength=q)
                for a in range(q):
                    s = int(sum(cnt[(a + t) % q] for t in range(r_win)))
                    if s > best[0]:
                        best = (s, a, ch, cnt)
            cnt_arr = best[3].astype(float)
            p = cnt_arr / cnt_arr.sum()
            p_nz = p[p > 0]
            kl_bits = float(np.sum(p_nz * np.log2(p_nz * q)))
            basis.append(best[2])
            info.append(
                {
                    "chi": best[2].tolist(),
                    "amp": round(float(absF_nondc.flat[idx]), 6),
                    "in_window": best[0],
                    "window_frac": round(best[0] / M, 6),
                    "window_start": best[1],
                    "coset_counts": best[3].tolist(),
                    "kl_bits": round(kl_bits, 6),
                }
            )
            if len(basis) == d:
                break
    assert len(basis) == d
    return np.stack(basis, axis=0), info, np.abs(F) ** 2


def contour_components(pts: np.ndarray, q: int, metric: str, radius: int) -> dict[str, Any]:
    """Connected components of defect vertices under Lee L_inf<=radius or Lee L_1<=radius."""
    n = len(pts)
    if n == 0:
        return {"size": 0, "n_components": 0, "giant_size": 0, "giant_frac": 0.0, "isolated_frac": 0.0}
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    chunk = 250
    for i in range(n):
        if i + 1 >= n:
            break
        pi = pts[i]
        for j0 in range(i + 1, n, chunk):
            j1 = min(n, j0 + chunk)
            diff = np.abs(pts[j0:j1] - pi)
            lee = np.minimum(diff, q - diff)
            if metric == "linf":
                mask = lee.max(axis=1) <= radius
            elif metric == "l1":
                mask = lee.sum(axis=1) <= radius
            else:
                raise ValueError(metric)
            hits = np.where(mask)[0]
            if hits.size > 0:
                ri = find(i)
                for h in hits:
                    rj = find(j0 + int(h))
                    if ri != rj:
                        parent[rj] = ri
    cc = Counter(find(i) for i in range(n))
    giant = max(cc.values())
    isolated = sum(1 for v in cc.values() if v == 1)
    return {
        "size": n,
        "n_components": len(cc),
        "giant_size": giant,
        "giant_frac": round(giant / n, 6),
        "isolated_frac": round(isolated / n, 6),
    }


def max_shift_overlap_fft(V: np.ndarray, q: int) -> dict[str, Any]:
    """Exact max_t |V cap (I_0 + t)| over ALL q^d shifts t in Z_q^d via FFT."""
    M, d = V.shape
    r = q // 2
    ind_v = np.zeros([q] * d, dtype=np.float64)
    ind_v[tuple(V.T)] = 1.0
    I0 = build_product_gs(q, d)
    ind_0 = np.zeros([q] * d, dtype=np.float64)
    ind_0[tuple(I0.T)] = 1.0
    # Cross-correlation C[t] = sum_x ind_v[x] * ind_0[x - t] = ifft(fft(v) * conj(fft(0)))
    corr = np.fft.ifftn(np.fft.fftn(ind_v) * np.conj(np.fft.fftn(ind_0))).real
    max_ov = int(round(float(corr.max())))
    best_t = [int(x) for x in np.unravel_index(int(np.argmax(corr)), (q,) * d)]
    n_i0 = r ** d
    return {
        "I0_size": n_i0,
        "max_overlap": max_ov,
        "best_shift": best_t,
        "overlap_frac_of_I": round(max_ov / M, 6),
        "overlap_frac_of_I0": round(max_ov / n_i0, 6),
        "replacements_needed": M - max_ov,
        "replacement_frac_of_I": round((M - max_ov) / M, 6),
        "net_energy_gain_M_minus_I0": M - n_i0,
    }


def analyze_code(name: str, category: str, V: np.ndarray, q: int) -> dict[str, Any]:
    M, d = V.shape
    r_win = q // 2
    indep_ok = verify_indep(V, q)
    assert indep_ok, f"Independence verification failed for {name}"

    B, info, F2 = select_top_bohr_basis(V, q)
    Z = (V @ B.T) % q
    in_win = np.zeros((M, d), dtype=bool)
    for j in range(d):
        a = info[j]["window_start"]
        for t in range(r_win):
            in_win[:, j] |= Z[:, j] == ((a + t) % q)
    k_vec = (~in_win).sum(axis=1)
    hist = {str(k): int((k_vec == k).sum()) for k in range(d + 1) if (k_vec == k).sum() > 0}
    mean_k = float(k_vec.mean())
    delta = mean_k / d
    delta_flat = (q - r_win) / q
    energy_saving = (delta_flat - delta) / delta_flat
    vol_rate = sanov_vol_rate(delta, q, r_win)

    core_count = int((k_vec == 0).sum())
    core_frac = core_count / M
    flat_core = (r_win / q) ** d
    indep_bern_core = (1.0 - delta) ** d
    core_fill = core_count / (r_win ** d)

    # Exact Fourier Parseval shares
    non_dc = float(F2.sum()) - 1.0
    if non_dc > 0.0:
        if q == 7:
            b1 = np.array([0, 0, 0, 1, 1, 0, 0])
            supp_1 = np.array([True, False, False, True, True, False, False])  # {0,3,4}
        else:
            b1 = np.array([0, 0, 1, 1, 0])
            supp_1 = np.array([True, False, True, True, False])  # {0,2,3}
        bs = b1
        supp = supp_1
        for _ in range(d - 1):
            bs = np.add.outer(bs, b1)
            supp = np.multiply.outer(supp, supp_1)
        b_shares = {
            str(b): round(float(F2[bs == b].sum() - (1.0 if b == 0 else 0.0)) / non_dc, 6)
            for b in range(d + 1)
        }
        lovasz_supp_share = round((float(F2[supp].sum()) - 1.0) / non_dc, 6)
    else:
        b_shares = {"0": 0.0}
        lovasz_supp_share = 0.0

    # Contour percolation on excited vertices D = {x in I : k(x) >= 1}
    D_pts = V[k_vec >= 1]
    linf2 = contour_components(D_pts, q, "linf", 2)
    l1_2 = contour_components(D_pts, q, "l1", 2)

    # Exact shift-overlap against canonical I_0 = {0,2,...,2(r-1)}^d
    shift_ov = max_shift_overlap_fft(V, q)

    # Bucket 19 comparison (2^d-cube covered fraction)
    cube_cov = (2.0 ** d) * M / (q ** d)
    # Non-separating pigeonhole defect floor 1 - r^d / M
    pigeonhole_box_defect_lb = max(0.0, 1.0 - (r_win ** d) / M)

    target_vartheta = VARTHETA_C7 if q == 7 else SQRT5
    return {
        "name": name,
        "category": category,
        "q": q,
        "d": d,
        "M": M,
        "indep_verified": indep_ok,
        "rate_M_pow_1_over_d": round(M ** (1.0 / d), 6),
        "basis_modes": info,
        "best_mode_win_frac": round(max(x["window_frac"] for x in info), 6),
        "mean_kl_bits": round(float(np.mean([x["kl_bits"] for x in info])), 6),
        "defect_k_hist": hist,
        "mean_k": round(mean_k, 6),
        "delta_per_coord": round(delta, 6),
        "delta_flat": round(delta_flat, 6),
        "energy_saving_frac": round(energy_saving, 6),
        "sanov_vol_rate_at_delta": round(vol_rate, 6),
        "sanov_exceeds_vartheta": bool(vol_rate > target_vartheta),
        "core_count_k0": core_count,
        "core_frac_k0": round(core_frac, 6),
        "flat_core_r_over_q_pow_d": round(flat_core, 8),
        "core_frac_over_flat_ratio": round(core_frac / flat_core, 4),
        "indep_bern_core_pred": round(indep_bern_core, 6),
        "core_over_bern_ratio": round(core_frac / indep_bern_core, 4) if indep_bern_core > 0 else None,
        "core_fill_over_r_pow_d": round(core_fill, 6),
        "pigeonhole_box_defect_lb_TAUTOLOGY": round(pigeonhole_box_defect_lb, 6),
        "parseval_non_dc": round(non_dc, 6),
        "lovasz_dual_support_share": lovasz_supp_share,
        "b_weight_shares": b_shares,
        "contours_linf_le_2": linf2,
        "contours_l1_le_2": l1_2,
        "shift_overlap_vs_I0": shift_ov,
        "bucket19_cube_covered_frac": round(cube_cov, 6),
        "bucket19_hole_frac": round(1.0 - cube_cov, 6),
    }


# ---------------------------------------------------------------------------
# Exact analytic / solver theorems
# ---------------------------------------------------------------------------

def neutral_flip_theorem() -> dict[str, Any]:
    """Verify |N[v] cap I_0| = 2^{m_2(v)} exhaustively (d<=4) and exact N_0(d) counts."""
    verified_dims: dict[str, bool] = {}
    for q in (5, 7):
        r = q // 2
        two_hit = {1} if q == 5 else {1, 3}
        for d in range(1, 5):
            I0 = build_product_gs(q, d)
            n = q ** d
            coords = np.indices((q,) * d).reshape(d, -1).T  # (q^d, d)
            # Exhaustive check of |N[v] cap I_0| = 2^{m_2(v)}
            # Compute per-coordinate hit count (vectorized product!)
            per_c = np.array([2 if x in two_hit else 1 for x in range(q)], dtype=np.int64)
            pred = np.prod(per_c[coords], axis=1)
            # Exact count by direct loop over I0 (fast for d<=4: I0<=81, n<=2401)
            exact = np.zeros(n, dtype=np.int64)
            for u in I0:
                diff = np.abs(coords - u[None, :])
                lee = np.minimum(diff, q - diff)
                exact += (lee.max(axis=1) <= 1)
            ok = bool(np.array_equal(pred, exact))
            assert ok, f"Mismatch for q={q}, d={d}"
            verified_dims[f"C{q}_d{d}"] = ok

    c7_table = []
    for d in range(1, 8):
        n_i0 = 3 ** d
        n0 = 5 ** d - 3 ** d
        c7_table.append(
            {
                "d": d,
                "I0_size": n_i0,
                "neutral_flips_N0": n0,
                "N0_over_I0_activity_lb": round(n0 / n_i0, 6),
                "N0_over_7_pow_d": round(n0 / (7 ** d), 6),
            }
        )
    c5_table = []
    for d in range(1, 6):
        n_i0 = 2 ** d
        n0 = 4 ** d - 2 ** d
        c5_table.append(
            {
                "d": d,
                "I0_size": n_i0,
                "neutral_flips_N0": n0,
                "N0_over_I0_activity_lb": round(n0 / n_i0, 6),
            }
        )
    return {
        "statement": (
            "For I_0 = {0,2,4}^d in C_7^{boxtimes d}, every v in Z_7^d satisfies "
            "|N[v] cap I_0| = 2^{m_2(v)} where m_2(v) = #{j : v_j in {1,3}}. "
            "Hence there are N_0(d) = 5^d - 3^d = ((5/3)^d - 1)|I_0| zero-energy "
            "single-vertex neutral flips of Boltzmann weight lambda^0 = 1, causing the "
            "single-site Kotecky-Preiss activity sum to diverge exponentially for ALL lambda > 0."
        ),
        "exhaustive_formula_checks": verified_dims,
        "C7_neutral_flips_d1_to_d7": c7_table,
        "C5_neutral_flips_d1_to_d5": c5_table,
    }


def lovasz_tensor_power_analysis() -> dict[str, Any]:
    """Exact CLARABEL solve of X_1^* for C_5 and C_7 and closed-form M_d^* 3-coset variance."""
    out: dict[str, Any] = {}
    for q in (5, 7):
        A = np.zeros((q, q), dtype=int)
        for i in range(q):
            A[i, (i + 1) % q] = A[i, (i - 1) % q] = 1
        X = cp.Variable((q, q), symmetric=True)
        edges = np.argwhere(np.triu(A, k=1) == 1)
        prob = cp.Problem(
            cp.Maximize(cp.sum(X)),
            [X >> 0, cp.trace(X) == 1, X[edges[:, 0], edges[:, 1]] == 0],
        )
        prob.solve(solver="CLARABEL")
        Xv = np.array(X.value, dtype=float)
        row0 = Xv[0]
        mu = np.real(np.fft.fft(row0))
        ratios = mu / mu[0]
        r_exact = R_C7 if q == 7 else PHI_INV
        r_win = q // 2
        # Exact Fourier coeff of 1_{0..r_win-1}/q at harmonic c=1
        f_win_1 = abs(sum(np.exp(-2j * np.pi * t / q) for t in range(r_win))) / float(q)
        # For any chi in {0,3,4}^d (q=7) or {0,2,3}^d (q=5) of Hamming weight wt >= 1,
        # only c = +-1 stay inside the dual support!
        var_wt = {
            str(wt): round(2.0 * (f_win_1 ** 2) * (r_exact ** wt), 8)
            for wt in range(1, 5)
        }
        std_wt = {str(wt): round(math.sqrt(2.0 * (f_win_1 ** 2) * (r_exact ** wt)), 6) for wt in range(1, 5)}
        out[f"C{q}"] = {
            "vartheta_clarabel": round(float(prob.value), 12),
            "row0": [round(float(x), 10) for x in row0],
            "mu_over_mu0": [round(float(x), 10) for x in ratios],
            "dual_support_residues": [0, 3, 4] if q == 7 else [0, 2, 3],
            "exact_nonzero_weight_r": round(r_exact, 12),
            "max_support_err": float(
                max(abs(ratios[c]) for c in range(q) if c not in ([0, 3, 4] if q == 7 else [0, 2, 3]))
            ),
            "f_win_c1_sq": round(f_win_1 ** 2, 8),
            "Md_star_3coset_var_by_wt_in_support": var_wt,
            "Md_star_3coset_std_by_wt_in_support": std_wt,
            "Md_star_3coset_var_outside_support": 0.0,
        }
    return out


def bucket_comparison_table() -> list[dict[str, Any]]:
    rows = []
    for d in range(1, 8):
        rows.append(
            {
                "d": d,
                "baseline_3_over_7_pow_d": round((3.0 / 7.0) ** d, 8),
                "bucket19_2vartheta_over_7_pow_d": round((2.0 * VARTHETA_C7 / 7.0) ** d, 8),
                "bucket27_k2_survival_1_minus_3_over_7_pow_d": round(1.0 - (3.0 / 7.0) ** d, 8),
                "pigeonhole_tautology_1_minus_3_over_vartheta_pow_d": round(1.0 - (3.0 / VARTHETA_C7) ** d, 8),
                "ordered_phase_density_3_over_7_pow_d": round((3.0 / 7.0) ** d, 8),
                "disordered_gas_scale_1_over_3_pow_d": round((1.0 / 3.0) ** d, 8),
                "vartheta_density_pow_d": round((VARTHETA_C7 / 7.0) ** d, 8),
            }
        )
    return rows


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> int:
    t0 = time.monotonic()

    dc_lb = solve_delta_c(THETA_LOWER_C23, 7, 3)
    dc_theta = solve_delta_c(VARTHETA_C7, 7, 3)
    dc_35 = solve_delta_c(3.5, 7, 3)
    dc_c5 = solve_delta_c(SQRT5, 5, 2)

    # Assemble all datasets
    datasets: list[tuple[str, str, np.ndarray, int]] = [
        ("C5_lin_4d", "control_c5", build_c5_linear_4d(), 5),
        ("C5_keyed_flat_4d", "control_c5", build_c5_keyed_flat_4d(), 5),
        ("C5_rand_mis_4d", "null_disordered_c5", random_greedy_mis(5, 4, 20261220), 5),
        ("C7_d1_3", "exact_small_c7", np.array([[0], [2], [4]], dtype=np.int64), 7),
        ("C7_d2_10", "exact_small_c7", find_c7_pow2_exact(), 7),
        ("C7_d3_33", "exact_small_c7", parse_c7_pow3_from_lean(LEAN_SMALL_POWERS), 7),
        ("C7_gs_d4_81", "ground_state_c7", build_product_gs(7, 4), 7),
        ("C7_gs_d5_243", "ground_state_c7", build_product_gs(7, 5), 7),
    ]
    # Single-mode 3-coset slab: {0,2,4} x C7^3(33) (M=99)
    w3 = datasets[5][2]
    slab = np.vstack([np.hstack([np.full((len(w3), 1), s, dtype=np.int64), w3]) for s in (0, 2, 4)])
    datasets.append(("C7_slab_d4_99", "control_slab_c7", slab, 7))

    # Staged record codes (read-only)
    for name, path in STAGED_PATHS.items():
        V = load_json_code(path) if path.suffix == ".json" else load_txt_code(path)
        datasets.append((name, "staged_record_c7", V, 7))

    # Deterministic disordered-flat random greedy-MIS controls (d=4, 5, 6)
    for d, seed in ((4, 20261221), (5, 20261222), (6, 20261223)):
        datasets.append((f"C7_rand_mis_d{d}", "null_disordered_c7", random_greedy_mis(7, d, seed), 7))

    results = [analyze_code(name, cat, V, q) for name, cat, V, q in datasets]
    neutral_thm = neutral_flip_theorem()
    lovasz_md = lovasz_tensor_power_analysis()
    bucket_rows = bucket_comparison_table()

    elapsed = time.monotonic() - t0

    output = {
        "agent": "p1_sm_w2",
        "pod": "pod1_transplant",
        "subteam": "statistical_mechanics",
        "status": "killed",
        "is_candidate": False,
        "gate_passed": False,
        "runtime_seconds": round(elapsed, 4),
        "constants": {
            "vartheta_C7": round(VARTHETA_C7, 16),
            "vartheta_C7_comp": round(VARTHETA_C7_COMP, 16),
            "theta_lower_c23": THETA_LOWER_C23,
            "sqrt5": round(SQRT5, 16),
            "R_C7_dual_weight": round(R_C7, 16),
        },
        "sanov_critical_defect_rates": {
            "C7_delta_c_theta_LB": round(dc_lb, 8),
            "C7_delta_c_vartheta": round(dc_theta, 8),
            "C7_delta_c_3_5": round(dc_35, 8),
            "C5_delta_c_sqrt5": round(dc_c5, 8),
            "C7_flat_delta": round(4.0 / 7.0, 8),
            "C5_flat_delta": round(3.0 / 5.0, 8),
        },
        "theorem_1_neutral_flip_instability": neutral_thm,
        "theorem_3_lovasz_Md_star": lovasz_md,
        "bucket_19_and_27_comparison": bucket_rows,
        "code_measurements": results,
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    # Concise stdout summary
    print(f"p1_sm_w2 completed in {elapsed:.2f}s -> {out_path.name}")
    print(
        f"Sanov delta_c: C7(LB)={dc_lb:.6f}, C7(vartheta)={dc_theta:.6f}, "
        f"C7(3.5)={dc_35:.6f}, C5(sqrt5)={dc_c5:.6f}"
    )
    print(f"{'Name':<20} {'d':>2} {'M':>5} {'delta':>7} {'V(del)':>7} {'core0':>8} {'ratio':>8} {'giant':>7} {'b0':>7} {'in034':>7}")
    for r in results:
        print(
            f"{r['name']:<20} {r['d']:>2} {r['M']:>5} {r['delta_per_coord']:>7.4f} "
            f"{r['sanov_vol_rate_at_delta']:>7.4f} {r['core_frac_k0']:>8.5f} "
            f"{r['core_frac_over_flat_ratio']:>7.2f}x {r['contours_linf_le_2']['giant_frac']:>7.4f} "
            f"{r['b_weight_shares']['0']:>7.4f} {r['lovasz_dual_support_share']:>7.4f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
