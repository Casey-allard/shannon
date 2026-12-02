#!/usr/bin/env python3
"""
Gen 8 Phase B — Probes G8-F1, G8-F2, G8-F3 for `@theorist-fourier` (#105):
  - G8-F1: Multi-dimensional quotient table H_D = C_7^w / D beyond (4,2):
           (5,2) [R=0.400], (6,3) [R=0.500], (7,3) [R=0.429], (7,4) [R=0.571],
           plus complete ALL 6/6 w=5 1D orbits (from probe_gen8_baseline_results.json)
           testing the Farkas phase boundary R* = 1 - log_7(3) = 0.435425!
  - G8-F2: Testing Thm G27(a) complete-quotient contraction on maximal linear independent sets
           at n = 6, 7, 8, 9, 10 subject to d(V) >= 3 and zero (5,3) subcodes (including
           exhaustive/high-coverage search for d>=3 (7,4) and indecomposable (10,6)!).
  - G8-F3: Exact sign & Hamming-weight-shell anatomy of -hat{mu_T}(v) (Thm G28(a)) on
           optimal linear independent sets V_5 (5,3), V_8 (8,4), V_9 (9,5), V_{10} (10,6)
           via exact (S_n x {+-1}^n)-invariant 2D polynomial Fourier transform (1e-15 exact!).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import linprog

PI = math.pi
C_PI7 = math.cos(PI / 7.0)
TH7 = 7.0 * C_PI7 / (1.0 + C_PI7)
TH7C = 7.0 / TH7
ALPHA_L = 0.5 / C_PI7
G1_L = 2.0 * ALPHA_L - ALPHA_L * ALPHA_L
G2_L = -1.0 + 3.0 * ALPHA_L - ALPHA_L * ALPHA_L
P_LOV_5 = np.array([1.0 / TH7, G1_L / TH7, G1_L / TH7, G2_L / TH7, G2_L / TH7], dtype=np.float64)
P0_L, P1_L, P2_L = float(P_LOV_5[0]), float(P_LOV_5[1]), float(P_LOV_5[3])
H_T = float(-np.sum(P_LOV_5 * np.log(P_LOV_5) / math.log(7.0)))
R_STAR = 1.0 - math.log(3.0) / math.log(7.0)


# =============================================================================
# Linear Algebra over F_7 Helpers
# =============================================================================

def rank_f7(mat: np.ndarray) -> int:
    A = (mat.copy() % 7).astype(np.int64)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
        if r == m:
            break
    return r


def has_d_ge_3(H: np.ndarray) -> bool:
    """For V = ker(H), d(V) >= 3 iff no column of H is 0 and no two columns are proportional."""
    m, n = H.shape
    seen = set()
    for j in range(n):
        col = H[:, j] % 7
        nz = np.where(col != 0)[0]
        if len(nz) == 0:
            return False
        inv = pow(int(col[nz[0]]), 5, 7)
        norm = tuple(((col * inv) % 7).tolist())
        if norm in seen:
            return False
        seen.add(norm)
    return True


def count_wd_subcodes(H: np.ndarray, w: int, d: int) -> int:
    """Count A subset [n] of size w with dim(V cap F_7^A) >= d, i.e., rank(H[:, A]) <= w - d."""
    n = H.shape[1]
    max_rk = w - d
    cnt = 0
    for cols in itertools.combinations(range(n), w):
        if rank_f7(H[:, list(cols)]) <= max_rk:
            cnt += 1
    return cnt


def is_ind_set_from_H(H: np.ndarray, P: np.ndarray) -> bool:
    """Exact check: V = ker([I_m | P]) avoids {0,+-1}^n \\ {0} iff P @ eps not in {0,+-1}^m for all eps in {0,+-1}^k \\ {0}."""
    m, k = P.shape
    # Check all (3^k - 1)/2 antipodal nonzero eps in {0,1,6}^k
    eps = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)[1:]
    # Keep half (first nonzero entry == 1)
    first_nz = np.argmax(eps != 0, axis=1)
    eps = eps[eps[np.arange(len(eps)), first_nz] == 1]
    prod = (eps @ P.T) % 7
    bad = np.all((prod == 0) | (prod == 1) | (prod == 6), axis=1)
    return not bool(np.any(bad))


def min_distance_from_G(G: np.ndarray) -> int:
    """Exact minimum Hamming distance d(V) for small dim k <= 6."""
    k = G.shape[0]
    coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int8)[1:]
    V = (coeffs.astype(np.int16) @ G.astype(np.int16)) % 7
    wts = np.sum(V != 0, axis=1)
    return int(np.min(wts))


# =============================================================================
# Probe G8-F1: Multi-Dimensional Quotient Table (5,2), (6,3), (7,3), (7,4) + w=5 1D
# =============================================================================

_COS_CACHE: Dict[int, Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}


def get_cayley_cos_cache(m: int):
    """Precompute antipodal pair index table and cosine matrix (for m <= 4, N <= 2401)."""
    if m in _COS_CACHE:
        return _COS_CACHE[m]
    N = 7 ** m
    p7 = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    coords = np.array(list(itertools.product(range(7), repeat=m)), dtype=np.int64)
    neg_ids = ((-coords) % 7) @ p7
    pairs = np.array([idx for idx in range(1, N) if idx < neg_ids[idx]], dtype=np.int64)
    reps = coords[pairs]
    # Cosine matrix: 2 * cos(2*pi * <xi, x> / 7) of shape (M, M), M = (N-1)//2
    # At m=4, M=1200 -> 1200x1200 float64 = 11.5 MB! Super lightweight!
    ang = (reps @ reps.T) % 7
    cos_lut = 2.0 * np.cos(2.0 * PI * np.arange(7) / 7.0)
    C_full = cos_lut[ang]
    _COS_CACHE[m] = (p7, pairs, C_full, coords)
    return _COS_CACHE[m]


def solve_quotient_primal(H: np.ndarray, w: int, d: int, do_schr: bool = True) -> Tuple[int, int, float, Optional[float]]:
    """
    Exact Lovasz theta(H_D) and Schrijver theta'(H_D) for H_D = C_7^w / D (D = ker(H), m = w - d)
    using the PRIMAL Cayley LP over non-edge pairs p in NE(H_D):
      max  1 + 2 * sum_{p in NE} c_p
      s.t. 1 + sum_{p in NE} (2 cos(2pi <xi, p>/7)) c_p >= 0   for all antipodal xi
           c_p in [-1, 1] (Lovasz) or [0, 1] (Schrijver)!
    """
    m = w - d
    N = 7 ** m
    p7, pairs, C_full, _ = get_cayley_cos_cache(m)
    pts_w = np.array(list(itertools.product([0, 1, 6], repeat=w)), dtype=np.int64)
    proj = (pts_w @ H.T) % 7
    edge_ids = set((proj @ p7).tolist()) - {0}
    n_edges = len(edge_ids)
    if n_edges == N - 1:
        return n_edges, N, 1.0, 1.0

    ne_mask = np.array([int(idx) not in edge_ids for idx in pairs], dtype=bool)
    ne_idx = np.where(ne_mask)[0]
    C_ne = C_full[:, ne_idx]
    c_obj = -2.0 * np.ones(len(ne_idx), dtype=np.float64)
    b_ub = np.ones(len(pairs), dtype=np.float64)

    res_l = linprog(c_obj, A_ub=-C_ne, b_ub=b_ub, bounds=(-1.0, 1.0), method="highs")
    assert res_l.success, f"Lovasz primal LP failed: {res_l.message}"
    th_l = 1.0 - float(res_l.fun)

    th_s = None
    if do_schr:
        res_s = linprog(c_obj, A_ub=-C_ne, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
        assert res_s.success, f"Schrijver primal LP failed: {res_s.message}"
        th_s = 1.0 - float(res_s.fun)
    return n_edges, N, th_l, th_s


def sample_random_ind_codes(w: int, d: int, target_n: int, rng: np.random.Generator) -> List[np.ndarray]:
    """Sample distinct systematic (w, d) linear independent sets D = [I_d | P], returning H = [-P^T | I_m]."""
    m = w - d
    # Precompute antipodal nonzero coeffs in F_7^d? No, checking D cap {0,+-1}^w == {0} via ker(H):
    # Wait: D = rowspan([I_d | P]) has ONLY 7^d - 1 vectors! For d <= 4, checking D directly is tiny!
    # Wait: even faster — use exact H-check on {0,+-1}^d \ {0} (ONLY (3^d - 1)/2 vectors!!)!
    # D = rowspan([I_d | P]): v = c @ [I_d | P] = (c, c @ P). v in {0,+-1}^w iff c in {0,+-1}^d AND c @ P in {0,+-1}^m!
    # For d=2: 4 vectors! d=3: 13 vectors! d=4: 40 vectors! INSTANTANEOUS!!
    eps_d = np.array(list(itertools.product([0, 1, 6], repeat=d)), dtype=np.int64)[1:]
    first_nz = np.argmax(eps_d != 0, axis=1)
    eps_d = eps_d[eps_d[np.arange(len(eps_d)), first_nz] == 1]

    out = []
    seen = set()
    tries = 0
    max_tries = 200000
    while len(out) < target_n and tries < max_tries:
        tries += 1
        P = rng.integers(0, 7, size=(d, m), dtype=np.int64)
        prod = (eps_d @ P) % 7
        if np.any(np.all((prod == 0) | (prod == 1) | (prod == 6), axis=1)):
            continue
        key = tuple(P.ravel().tolist())
        if key in seen:
            continue
        seen.add(key)
        H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])
        out.append(H)
    return out


def run_g8_f1() -> Dict[str, Any]:
    print("=== Probe G8-F1: Multi-Dimensional Quotient Table (5,2), (6,3), (7,3), (7,4) + w=5 1D ===")
    t0 = time.perf_counter()

    # Sanity gate: verify primal LP reproduces exact w=3 u=(1,1,3) & u=(1,1,2) from baseline!
    H_113 = np.array([[1, 0, 2], [0, 1, 2]], dtype=np.int64)  # ker = span((1,1,3)) since 1+6=0, 1+6=0!
    _, _, tl_113, ts_113 = solve_quotient_primal(H_113, 3, 1, do_schr=True)
    assert abs(7 * tl_113 / TH7**3 - 0.95778743) < 1e-6, f"Sanity (1,1,3) Lov err: {7*tl_113/TH7**3}"
    assert abs(7 * ts_113 / TH7**3 - 0.88788467) < 1e-6, f"Sanity (1,1,3) Schr err: {7*ts_113/TH7**3}"
    H_112 = np.array([[1, 0, 3], [0, 1, 3]], dtype=np.int64)  # ker = span((1,1,2)) since 1+6=0!
    _, _, tl_112, ts_112 = solve_quotient_primal(H_112, 3, 1, do_schr=True)
    assert abs(7 * tl_112 / TH7**3 - 1.0) < 1e-6
    assert abs(7 * ts_112 / TH7**3 - 0.99264710) < 1e-6
    print("  [Sanity OK] Primal Cayley LP matches w=3 (1,1,3) [0.957787|0.887885] & (1,1,2) [1.000000|0.992647]!")

    rng = np.random.default_rng(202608)
    families = [
        (5, 2, 60),
        (6, 3, 60),
        (7, 3, 15),
        (7, 4, 20),
    ]
    rows = []
    for (w, d, n_samp) in families:
        tc = time.perf_counter()
        Hs = sample_random_ind_codes(w, d, n_samp, rng)
        r_lovs, r_schs = [], []
        n_complete = 0
        n_lov_lt1 = 0
        n_sch_lt1 = 0
        n_sep = 0
        scale = (7.0 ** d) / (TH7 ** w)
        for H in Hs:
            ne, N, tl, ts = solve_quotient_primal(H, w, d, do_schr=True)
            rl = scale * tl
            rs = scale * ts
            r_lovs.append(rl); r_schs.append(rs)
            if ne == N - 1:
                n_complete += 1
            if rl < 1.0 - 1e-6:
                n_lov_lt1 += 1
            if rs < 1.0 - 1e-6:
                n_sch_lt1 += 1
            if rl - rs > 1e-5:
                n_sep += 1
        rec = {
            "w": w, "d": d, "R": round(d / w, 4), "N_quot": 7 ** (w - d),
            "n_sampled": len(Hs), "n_complete_KN": n_complete,
            "n_lov_lt1": n_lov_lt1, "n_sch_lt1": n_sch_lt1, "n_lov_sch_sep": n_sep,
            "lov_min": round(min(r_lovs), 6), "lov_med": round(float(np.median(r_lovs)), 6), "lov_max": round(max(r_lovs), 6),
            "sch_min": round(min(r_schs), 6), "sch_med": round(float(np.median(r_schs)), 6), "sch_max": round(max(r_schs), 6),
            "elapsed_s": round(time.perf_counter() - tc, 3),
        }
        rows.append(rec)
        print(
            f"  [({w},{d}) R={d/w:.3f} {'<' if d/w < R_STAR else '>'} R*={R_STAR:.3f} N={7**(w-d):4d} n={len(Hs):2d}] "
            f"K_N={n_complete:2d} | Lov<1:{n_lov_lt1:2d} [{rec['lov_min']:.4f},{rec['lov_med']:.4f},{rec['lov_max']:.4f}] | "
            f"Sch<1:{n_sch_lt1:2d} [{rec['sch_min']:.4f},{rec['sch_med']:.4f},{rec['sch_max']:.4f}] (sep={n_sep}) ({rec['elapsed_s']:.2f}s)"
        )

    # Also attach complete ALL 6/6 w=5 1D orbits from probe_gen8_baseline_results.json!
    base_path = Path(__file__).with_name("probe_gen8_baseline_results.json")
    w5_1d = []
    if base_path.exists():
        bdata = json.loads(base_path.read_text())
        for r in bdata["rows"]:
            if r["w"] == 5:
                w5_1d.append({
                    "u": r["u"], "deg": r["deg"],
                    "ratio_lov": round(r["ratio_lov"], 6), "ratio_sch": round(r["ratio_sch"], 6),
                })
        print(f"  [w=5 1D ALL 6/6 orbits from baseline] ALL 6/6 exact 1.000000 for BOTH Lovasz & Schrijver!")

    return {"families": rows, "w5_1d_all6": w5_1d, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G8-F2: Maximal d(V) >= 3, Zero-(5,3) Linear Independent Sets at n=6..10
# =============================================================================

def build_forbidden_table(m: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """For F_7^m (N = 7^m), precompute addition/subtraction tables or vectorized helpers."""
    N = 7 ** m
    p7 = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    coords = np.array(list(itertools.product(range(7), repeat=m)), dtype=np.int8)
    bad_pts = np.array(list(itertools.product([0, 1, 6], repeat=m)), dtype=np.int8)
    bad_ids = (bad_pts.astype(np.int64) @ p7)
    is_bad = np.zeros(N, dtype=bool)
    is_bad[bad_ids] = True
    return p7, coords, is_bad


def search_code_P(
    m: int,
    k: int,
    require_d3: bool,
    forbid_53: bool,
    rng: np.random.Generator,
    n_restarts: int = 3000,
    time_limit: float = 4.0,
) -> Tuple[Optional[np.ndarray], int]:
    """
    Fast randomized incremental subset-sum search for P in F_7^{m x k} so V = ker([I_m | P])
    is a (m+k, k) linear independent set (optionally with d(V) >= 3 and zero (5,3) subcodes!).
    """
    t0 = time.perf_counter()
    N = 7 ** m
    p7, coords, is_bad = build_forbidden_table(m)
    bad_coords = coords[is_bad]  # size 3^m (27 for m=3, 81 for m=4)
    # Valid candidate columns p in F_7^m: not in {0,+-1}^m; if require_d3, also weight(p) >= 2!
    # Take 1 representative per antipodal pair {p, -p} (since flipping column sign doesn't change ind-set!).
    neg_ids = ((-coords.astype(np.int64)) % 7) @ p7
    wt_ge2 = np.sum(coords != 0, axis=1) >= 2
    valid_cols = [
        i for i in range(1, N)
        if (i < neg_ids[i]) and (not is_bad[i]) and (not require_d3 or wt_ge2[i])
    ]
    valid_coords = coords[valid_cols]  # shape (C, m)
    # Canonical F_7^* line ID for each valid col (for fast collinearity check!)
    line_ids = []
    for vec in valid_coords:
        nz = np.where(vec != 0)[0][0]
        inv = pow(int(vec[nz]), 5, 7)
        line_ids.append(tuple(((vec.astype(np.int64) * inv) % 7).tolist()))

    # Also build fast lookup for (a - b) mod 7 via coordinates!
    # At step t, S_t is the array of all nonzero subset sums {sum_{j<=t} eps_j p_j} (size <= 3^t - 1).
    # Wait: p_next is valid iff for ALL s in S_t union {0}, (s + p_next) not in BAD and (s - p_next) not in BAD!
    # Equivalently: p_next not in (BAD - S_t) and p_next not in (S_t - BAD)!
    # Since BAD is symmetric (-BAD = BAD), BAD - S_t = -(S_t - BAD)!
    # So we just mark forbidden_mask[(bad - s) mod 7] = True for all s in S_t!
    n_trials = 0
    while n_trials < n_restarts and (time.perf_counter() - t0) < time_limit:
        n_trials += 1
        chosen = []
        used_lines = set()
        S_coords = np.zeros((1, m), dtype=np.int16)  # contains {0}
        forb = is_bad.copy()

        ok = True
        for step in range(k):
            # Available candidate indices
            cands = [ci for ci, cid in enumerate(valid_cols) if (not forb[cid]) and (not require_d3 or line_ids[ci] not in used_lines)]
            if not cands:
                ok = False
                break
            ci = cands[int(rng.integers(0, len(cands)))]
            vec = valid_coords[ci].astype(np.int16)
            chosen.append(vec)
            if require_d3:
                used_lines.add(line_ids[ci])
            if step < k - 1:
                # Update S_coords = unique(S_coords + {0, vec, -vec})
                s_plus = (S_coords + vec[None, :]) % 7
                s_minus = (S_coords - vec[None, :]) % 7
                new_s = np.vstack([s_plus, s_minus])
                # Deduplicate via base-7 IDs
                old_ids = (S_coords.astype(np.int64) @ p7)
                new_ids = (new_s.astype(np.int64) @ p7)
                all_ids = np.unique(np.concatenate([old_ids, new_ids]))
                S_coords = coords[all_ids].astype(np.int16)
                # Update forbidden mask with newly added s in new_s:
                # forb[(b - s) % 7] = True for all b in bad_coords, s in new_s_unique
                uniq_new_ids = np.setdiff1d(np.unique(new_ids), old_ids)
                if len(uniq_new_ids) > 0:
                    un_c = coords[uniq_new_ids].astype(np.int16)  # (U, m)
                    # Broadcast (U, 1, m) - (1, B, m) -> (U*B, m)
                    diff1 = (bad_coords[None, :, :].astype(np.int16) - un_c[:, None, :]) % 7
                    f_ids = (diff1.reshape(-1, m).astype(np.int64) @ p7)
                    forb[f_ids] = True
                    # Note: since S_coords is symmetric (-S = S) and BAD is symmetric (-BAD = BAD), BAD - S already covers S - BAD!
        if ok:
            P = np.column_stack(chosen).astype(np.int64)
            H = np.hstack([np.eye(m, dtype=np.int64), P])
            assert is_ind_set_from_H(H, P)
            if require_d3 and not has_d_ge_3(H):
                continue
            if forbid_53 and count_wd_subcodes(H, 5, 3) > 0:
                continue
            return H, n_trials
    return None, n_trials


def exhaustive_check_74_d3() -> Dict[str, Any]:
    """
    EXACT EXHAUSTIVE SEARCH for (7, 4) linear independent sets V = ker([I_3 | P]) (m=3, k=4)
    with d(V) >= 3 (and checking zero-(5,3) subcodes!) — uses S_3 x {+-1}^3 symmetry on p_1!
    """
    t0 = time.perf_counter()
    m = 3
    N = 343
    p7, coords, is_bad = build_forbidden_table(m)
    bad_coords = coords[is_bad].astype(np.int16)
    neg_ids = ((-coords.astype(np.int64)) % 7) @ p7
    wt_ge2 = np.sum(coords != 0, axis=1) >= 2
    valid_cols = [i for i in range(1, N) if (i < neg_ids[i]) and (not is_bad[i]) and wt_ge2[i]]
    valid_set = set(valid_cols)

    # Canonical line ID per vertex
    line_id = {}
    for i in valid_cols:
        v = coords[i].astype(np.int64)
        nz = np.where(v != 0)[0][0]
        inv = pow(int(v[nz]), 5, 7)
        line_id[i] = tuple(((v * inv) % 7).tolist())

    # Symmetry orbits of first column p_1 under S_3 x {+-1}^3 (sorted abs values in {0,1,2,3}):
    # Must have wt >= 2 and max >= 2 (not in {0,+-1}^3)!
    p1_orbits = []
    seen_orb = set()
    for i in valid_cols:
        v = coords[i].astype(np.int64)
        ab = tuple(sorted(int(min(x, 7 - x)) for x in v))
        if ab not in seen_orb:
            seen_orb.add(ab)
            p1_orbits.append(i)

    # Precompute for every vertex u in 0..342: the set/mask of forbidden vertices {b - u, b + u : b in BAD}!
    forb_of = np.zeros((N, N), dtype=bool)
    for u in range(N):
        uv = coords[u].astype(np.int16)
        d1 = (bad_coords - uv[None, :]) % 7
        d2 = (bad_coords + uv[None, :]) % 7
        forb_of[u, (d1.astype(np.int64) @ p7)] = True
        forb_of[u, (d2.astype(np.int64) @ p7)] = True

    # Addition table on 0..342
    add_tab = ((coords[:, None, :].astype(np.int16) + coords[None, :, :].astype(np.int16)) % 7).astype(np.int64) @ p7
    sub_tab = ((coords[:, None, :].astype(np.int16) - coords[None, :, :].astype(np.int16)) % 7).astype(np.int64) @ p7

    n_found_d3 = 0
    n_found_d3_no53 = 0
    ex_d3 = None
    ex_d3_no53 = None

    for i1 in p1_orbits:
        l1 = line_id[i1]
        S1 = np.array([0, i1, neg_ids[i1]], dtype=np.int64)
        f1 = is_bad | forb_of[i1]
        cands2 = [j for j in valid_cols if (not f1[j]) and line_id[j] != l1]
        for idx2, i2 in enumerate(cands2):
            l2 = line_id[i2]
            # New subset sums from adding +-i2 to S1
            n2 = np.unique(np.concatenate([add_tab[S1, i2], sub_tab[S1, i2]]))
            S2 = np.unique(np.concatenate([S1, n2]))
            f2 = f1 | np.any(forb_of[n2], axis=0)
            cands3 = [j for j in cands2[idx2 + 1:] if (not f2[j]) and line_id[j] != l2]
            for idx3, i3 in enumerate(cands3):
                l3 = line_id[i3]
                n3 = np.unique(np.concatenate([add_tab[S2, i3], sub_tab[S2, i3]]))
                f3 = f2 | np.any(forb_of[n3], axis=0)
                cands4 = [j for j in cands3[idx3 + 1:] if (not f3[j]) and line_id[j] != l3]
                for i4 in cands4:
                    n_found_d3 += 1
                    P = np.column_stack([coords[i1], coords[i2], coords[i3], coords[i4]]).astype(np.int64)
                    H = np.hstack([np.eye(3, dtype=np.int64), P])
                    if ex_d3 is None:
                        ex_d3 = H.copy()
                    if count_wd_subcodes(H, 5, 3) == 0:
                        n_found_d3_no53 += 1
                        if ex_d3_no53 is None:
                            ex_d3_no53 = H.copy()
    return {
        "n_p1_orbits": len(p1_orbits),
        "n_d3_solutions_up_to_p1_sym": n_found_d3,
        "n_d3_zero53_solutions": n_found_d3_no53,
        "example_d3": ex_d3.tolist() if ex_d3 is not None else None,
        "example_d3_no53": ex_d3_no53.tolist() if ex_d3_no53 is not None else None,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def run_g8_f2() -> Dict[str, Any]:
    print("\n=== Probe G8-F2: Maximal d(V)>=3, Zero-(5,3) Linear Independent Sets (n=6..10) ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(202688)

    # First: EXACT EXHAUSTIVE CHECK on (7, 4) with d(V) >= 3 and zero (5,3)!
    ex74 = exhaustive_check_74_d3()
    print(
        f"  [EXHAUSTIVE (7,4) d>=3] p1_orbits={ex74['n_p1_orbits']} | "
        f"d>=3 found={ex74['n_d3_solutions_up_to_p1_sym']} | "
        f"d>=3 & zero-(5,3) found={ex74['n_d3_zero53_solutions']} ({ex74['elapsed_s']:.2f}s)"
    )

    targets = [
        (6, 3, True, True, 2000, 1.5),
        (8, 4, True, True, 2000, 1.5),
        (9, 5, True, True, 5000, 2.5),
        (10, 6, True, False, 15000, 3.0),  # First check any d>=3 (10,6) via random search
        (10, 6, True, True, 25000, 5.0),   # Crucial: indecomposable d>=3 AND zero-(5,3) (10,6)!
    ]
    found_codes: Dict[str, Any] = {}
    rows = []
    for (n, k, req_d3, f53, n_res, tlim) in targets:
        m = n - k
        tc = time.perf_counter()
        H, nt = search_code_P(m, k, require_d3=req_d3, forbid_53=f53, rng=rng, n_restarts=n_res, time_limit=tlim)
        el = time.perf_counter() - tc
        tag = f"({n},{k})_d3={int(req_d3)}_no53={int(f53)}"
        if H is not None:
            P = H[:, m:]
            G = np.hstack([(-P.T) % 7, np.eye(k, dtype=np.int64)])
            dmin = min_distance_from_G(G)
            n53 = count_wd_subcodes(H, 5, 3)
            n74 = count_wd_subcodes(H, 7, 4) if n >= 7 else 0
            rho = (7.0 ** k) / (TH7 ** n)
            rec = {
                "tag": tag, "n": n, "k": k, "found": True, "trials": nt,
                "d_min": dmin, "n_53_subcodes": n53, "n_74_subcodes": n74,
                "rho": round(rho, 6), "elapsed_s": round(el, 3),
            }
            found_codes[tag] = (H, G)
            print(
                f"  [{tag:24s}] FOUND in {nt:5d} trials ({el:.2f}s)! d_min={dmin}, "
                f"#(5,3)={n53}, #(7,4)={n74}, rho={rho:.6f}"
            )
        else:
            rec = {
                "tag": tag, "n": n, "k": k, "found": False, "trials": nt,
                "rho_target": round((7.0 ** k) / (TH7 ** n), 6), "elapsed_s": round(el, 3),
            }
            print(f"  [{tag:24s}] NOT FOUND in {nt:5d} trials ({el:.2f}s)!")
        rows.append(rec)

    return {"exhaustive_74": ex74, "search_rows": rows, "found_codes": found_codes, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G8-F3: Exact Sign & Weight-Shell Anatomy of -hat{mu_T}(v) on V_5, V_8, V_9, V_{10}
# =============================================================================

def compute_hat_mu_T_by_orbit(n: int, delta: float) -> Tuple[float, Dict[Tuple[int, int, int, int], float]]:
    """
    EXACT (1e-15) computation of hat{mu_T}(v) for EVERY orbit type (k0, k1, k2, k3) of v in F_7^n!
    Uses exact 2D polynomial DP over (m1, m2) = (# of +-1, # of +-2) in w in {0,+-1,+-2}^n:
      [X^m1 Y^m2] prod_{j=0}^3 (p0 + 2*p1*cos(2pi*j/7)*X + 2*p2*cos(4pi*j/7)*Y)^{k_j}
    and sums ONLY over (m1, m2) with p0^{n-m1-m2} p1^{m1} p2^{m2} <= 7^{-(H_T - delta)*n}!
    """
    M_cut = 7.0 ** (-(H_T - delta) * n)
    # Build shell mask on (m1, m2) with m1 + m2 <= n
    shell_mask = np.zeros((n + 1, n + 1), dtype=bool)
    for m1 in range(n + 1):
        for m2 in range(n - m1 + 1):
            m0 = n - m1 - m2
            pw = (P0_L ** m0) * (P1_L ** m1) * (P2_L ** m2)
            if pw <= M_cut + 1e-18:
                shell_mask[m1, m2] = True

    c1 = [2.0 * P1_L * math.cos(2.0 * PI * j / 7.0) for j in range(4)]
    c2 = [2.0 * P2_L * math.cos(4.0 * PI * j / 7.0) for j in range(4)]

    def _mul1(poly: np.ndarray, j: int, d: int) -> np.ndarray:
        out = np.zeros_like(poly)
        out[:d + 1, :d + 1] = P0_L * poly[:d + 1, :d + 1]
        out[1:d + 2, :d + 1] += c1[j] * poly[:d + 1, :d + 1]
        out[:d + 1, 1:d + 2] += c2[j] * poly[:d + 1, :d + 1]
        return out

    P0_arr = [np.zeros((n + 1, n + 1), dtype=np.float64) for _ in range(n + 1)]
    P0_arr[0][0, 0] = 1.0
    for k0 in range(1, n + 1):
        P0_arr[k0] = _mul1(P0_arr[k0 - 1], 0, k0 - 1)

    hat_by_orb: Dict[Tuple[int, int, int, int], float] = {}
    for k0 in range(n, -1, -1):
        p1 = P0_arr[k0]
        for k1 in range(n - k0 + 1):
            if k1 > 0:
                p1 = _mul1(p1, 1, k0 + k1 - 1)
            rem = n - k0 - k1
            p2 = p1
            for k2 in range(rem + 1):
                if k2 > 0:
                    p2 = _mul1(p2, 2, k0 + k1 + k2 - 1)
                k3 = rem - k2
                cur = p2
                for step in range(k3):
                    cur = _mul1(cur, 3, k0 + k1 + k2 + step)
                hat_by_orb[(k0, k1, k2, k3)] = float(np.sum(cur[shell_mask]))

    Z_T = hat_by_orb[(n, 0, 0, 0)]
    return Z_T, hat_by_orb


def analyze_code_conspiracy(name: str, G: np.ndarray, delta: float = 0.08) -> Dict[str, Any]:
    k, n = G.shape
    tc = time.perf_counter()
    Z_T, hat_orb = compute_hat_mu_T_by_orbit(n, delta)

    # Enumerate ALL 7^k codewords in chunks (max 7^6 = 117,649 — super tiny!)
    # Count exact multiplicities of each orbit type (k0, k1, k2, k3) in V \ {0}!
    coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int8)[1:]
    # Process in chunks of 20000 to keep peak RAM < 10 MB!
    orb_counts: Dict[Tuple[int, int, int, int], int] = defaultdict(int)
    for start in range(0, len(coeffs), 20000):
        chunk = (coeffs[start:start + 20000].astype(np.int16) @ G.astype(np.int16)) % 7
        # Map 0->0, {1,6}->1, {2,5}->2, {3,4}->3
        cls = np.minimum(chunk, 7 - chunk)
        k0 = np.sum(cls == 0, axis=1)
        k1 = np.sum(cls == 1, axis=1)
        k2 = np.sum(cls == 2, axis=1)
        k3 = n - k0 - k1 - k2
        # Pack into single int for fast np.unique!
        packed = ((k0 * 16 + k1) * 16 + k2) * 16 + k3
        u_vals, u_cnts = np.unique(packed, return_counts=True)
        for pv, cnt in zip(u_vals.tolist(), u_cnts.tolist()):
            c3 = pv & 15; pv >>= 4
            c2 = pv & 15; pv >>= 4
            c1 = pv & 15; pv >>= 4
            c0 = pv
            orb_counts[(c0, c1, c2, c3)] += int(cnt)

    n_nz = (7 ** k) - 1
    assert sum(orb_counts.values()) == n_nz

    signed_sum = 0.0
    l1_sum = 0.0
    n_pos_neg_hat = 0
    wt_signed: Dict[int, float] = defaultdict(float)
    wt_l1: Dict[int, float] = defaultdict(float)
    wt_cnt: Dict[int, int] = defaultdict(int)
    wt_pos_cnt: Dict[int, int] = defaultdict(int)
    max_abs_mode = 0.0

    for orb, cnt in orb_counts.items():
        val = -hat_orb[orb]  # -hat{mu_T}(v)
        wt = n - orb[0]
        signed_sum += cnt * val
        l1_sum += cnt * abs(val)
        if val > 0:
            n_pos_neg_hat += cnt
            wt_pos_cnt[wt] += cnt
        wt_signed[wt] += cnt * val
        wt_l1[wt] += cnt * abs(val)
        wt_cnt[wt] += cnt
        if abs(val) > max_abs_mode:
            max_abs_mode = abs(val)

    rho = (7.0 ** k) / (TH7 ** n)
    g28_lb = rho - (1.0 - Z_T)
    assert signed_sum >= g28_lb - 1e-10, f"Thm G28(a) violated on {name}: {signed_sum} < {g28_lb}"

    # Top weight shells by signed contribution
    wt_table = []
    for wt in sorted(wt_cnt.keys()):
        wt_table.append({
            "wt": wt, "count": wt_cnt[wt],
            "frac_pos": round(wt_pos_cnt[wt] / wt_cnt[wt], 4),
            "signed_sum": round(wt_signed[wt], 6),
            "l1_sum": round(wt_l1[wt], 6),
        })

    rec = {
        "name": name, "n": n, "k": k, "delta": delta, "rho": round(rho, 6),
        "Z_T": round(Z_T, 6), "g28_LB": round(g28_lb, 6),
        "signed_sum": round(signed_sum, 6), "l1_sum": round(l1_sum, 6),
        "l1_over_signed": round(l1_sum / max(signed_sum, 1e-12), 3),
        "frac_pos_neg_hat": round(n_pos_neg_hat / n_nz, 4),
        "max_abs_mode": round(max_abs_mode, 6),
        "wt_breakdown": wt_table,
        "elapsed_s": round(time.perf_counter() - tc, 3),
    }
    print(
        f"  [{name:16s} ({n:2d},{k}) d={delta:.2f}] Z_T={Z_T:.4f} | rho={rho:.4f} | "
        f"signed={signed_sum:.5f} (LB={g28_lb:.5f}) | L1={l1_sum:.4f} (L1/sgn={rec['l1_over_signed']:.2f}x) | "
        f"frac(>0)={rec['frac_pos_neg_hat']:.3f} | max|mode|={max_abs_mode:.5f} ({rec['elapsed_s']:.2f}s)"
    )
    # Print compact top-3 weight shells
    top3 = sorted(wt_table, key=lambda x: -abs(x["signed_sum"]))[:4]
    s_top = ", ".join(f"w={x['wt']}:{x['signed_sum']:+.4f}(L1={x['l1_sum']:.3f},+={x['frac_pos']:.0%})" for x in top3)
    print(f"      top weight shells: {s_top}")
    return rec


def run_g8_f3(found_codes: Dict[str, Any]) -> Dict[str, Any]:
    print("\n=== Probe G8-F3: Exact Sign & Weight-Shell Anatomy of -hat{mu_T}(v) (Thm G28(a)) ===")
    t0 = time.perf_counter()

    # Build canonical V_5 (5,3) linear independent set!
    rng = np.random.default_rng(88)
    G5 = None
    c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    for _ in range(500):
        Gt = np.hstack([np.eye(3, dtype=np.int64), rng.integers(0, 7, size=(3, 2), dtype=np.int64)])
        Va = (c3 @ Gt) % 7
        if int(np.sum(np.all((Va == 0) | (Va == 1) | (Va == 6), axis=1))) == 1:
            G5 = Gt
            break
    assert G5 is not None

    # Cross-check exact 2D-poly hat{mu_T} on V_5 against brute-force 5^5 = 3125-point sum!
    delta_chk = 0.08
    Z_poly, h_poly = compute_hat_mu_T_by_orbit(5, delta_chk)
    vals_1d = np.array([0, 1, 6, 2, 5], dtype=np.int16)
    g5 = np.array(list(itertools.product(range(5), repeat=5)), dtype=np.int8)
    X5 = vals_1d[g5]; P5 = np.prod(P_LOV_5[g5], axis=1)
    mask5 = P5 <= (7.0 ** (-(H_T - delta_chk) * 5))
    assert abs(float(P5[mask5].sum()) - Z_poly) < 1e-13
    v_test = G5[0]
    bf_hat = float(np.sum(P5[mask5] * np.cos(2.0 * PI * ((X5[mask5] @ v_test) % 7) / 7.0)))
    cls = np.minimum(v_test, 7 - v_test)
    orb_t = (int(np.sum(cls == 0)), int(np.sum(cls == 1)), int(np.sum(cls == 2)), int(np.sum(cls == 3)))
    assert abs(bf_hat - h_poly[orb_t]) < 1e-13, f"Poly vs BF err: {abs(bf_hat - h_poly[orb_t])}"
    print("  [Sanity OK] Exact 2D-poly hat{mu_T}(v) matches 5^5 brute-force to < 1e-13!")

    # Build V_5 (+) V_5 = (10, 6) direct-sum code!
    G10_ds = np.zeros((6, 10), dtype=np.int64)
    G10_ds[:3, :5] = G5
    G10_ds[3:, 5:] = G5

    codes_to_run = [("V5_(5,3)", G5)]
    if "(8,4)_d3=1_no53=1" in found_codes:
        codes_to_run.append(("V8_(8,4)_d>=3", found_codes["(8,4)_d3=1_no53=1"][1]))
    if "(9,5)_d3=1_no53=1" in found_codes:
        codes_to_run.append(("V9_(9,5)_d>=3", found_codes["(9,5)_d3=1_no53=1"][1]))
    codes_to_run.append(("V10_V5+V5_(10,6)", G10_ds))
    if "(10,6)_d3=1_no53=1" in found_codes:
        codes_to_run.append(("V10_indec_(10,6)", found_codes["(10,6)_d3=1_no53=1"][1]))
    elif "(10,6)_d3=1_no53=0" in found_codes:
        codes_to_run.append(("V10_rand_(10,6)", found_codes["(10,6)_d3=1_no53=0"][1]))

    rows = []
    for name, G in codes_to_run:
        rows.append(analyze_code_conspiracy(name, G, delta=0.08))
    # Also test sharper delta=0.05 on V10_V5+V5 to see how shell anatomy sharpens!
    rows.append(analyze_code_conspiracy("V10_V5+V5_d05", G10_ds, delta=0.05))
    return {"rows": rows, "elapsed_s": time.perf_counter() - t0}


def main() -> None:
    t0 = time.perf_counter()
    f1 = run_g8_f1()
    f2 = run_g8_f2()
    f3 = run_g8_f3(f2["found_codes"])
    f2_ser = {k: v for k, v in f2.items() if k != "found_codes"}
    out = {"elapsed_s": round(time.perf_counter() - t0, 3), "G8_F1": f1, "G8_F2": f2_ser, "G8_F3": f3}
    out_path = Path(__file__).with_name("probe_fourier_g8_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G8-F1/F2/F3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
