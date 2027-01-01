#!/usr/bin/env python3
"""Move 131 Track 2 verifier:
  - Theorem 131.3 (Shifted Multi-Multiplier 2D Complex Phason Tori + Exact Conflict-Graph MIS):
      * Calibration: Polak-Schrijver d = 5, M = 382 (g_j = 7^j mod 382), verifying phase-shift
        optimization sigma in [0, 1)^d + exact/min-degree MIS polish against I_367!
      * Gaussian Z[i]/(alpha) and Kleinian Z[omega]/(alpha) (omega = (1 + i*sqrt(7))/2)
        with primitive moduli gcd(a, b) = 1 so quotient is cyclic Z_M!
      * Tests BOTH power multipliers (1, gamma, ...) AND independent multipliers (1, gamma_1, gamma_2),
        BOTH Kleinian parallelogram (u, v) AND orthogonalized Euclidean (Re, Im) coordinates,
        coordinate-wise phase-shift optimization sigma in [0, 1)^d,
        EXACT branch-and-bound MIS on d = 4 conflict graphs (M <= 160),
        min-degree greedy + 1-to-2 swap polish on d = 6, and free-vertex augmentation in Z_7^d!
      * Independent pairwise C_7^d independence check on every reported code.
"""
from __future__ import annotations

import json
import math
import random
import time
from pathlib import Path

import numpy as np

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"


def check_is_c7(pts: list[tuple[int, ...]]) -> bool:
    if not pts:
        return True
    if len(set(pts)) != len(pts):
        return False
    arr = np.array(pts, dtype=np.int8)
    for i in range(len(arr) - 1):
        diff = np.abs(arr[i + 1 :] - arr[i])
        diff = np.minimum(diff, 7 - diff)
        if np.any(np.all(diff <= 1, axis=1)):
            return False
    return True


def build_conflict_adj_bits(pts_arr: np.ndarray) -> tuple[list[int], int]:
    """Return adjacency bitmasks (1 per row) for pairs that collide or are adjacent in C_7^d."""
    M = pts_arr.shape[0]
    adj = [0] * M
    n_edges = 0
    for i in range(M - 1):
        diff = np.abs(pts_arr[i + 1 :] - pts_arr[i])
        diff = np.minimum(diff, 7 - diff)
        hits = np.flatnonzero(np.all(diff <= 1, axis=1))
        for off in hits:
            j = i + 1 + int(off)
            adj[i] |= 1 << j
            adj[j] |= 1 << i
            n_edges += 1
    return adj, n_edges


def count_conflicts_fast(pts_arr: np.ndarray) -> int:
    """Exact conflict-edge count in O(7^d) via separable {-1,0,1} box convolution on Z_7^d (no O(M^2) loop!)."""
    d = pts_arr.shape[1]
    H = np.zeros([7] * d, dtype=np.int32)
    np.add.at(H, tuple(pts_arr[:, ax] for ax in range(d)), 1)
    N = H
    for ax in range(d):
        N = N + np.roll(N, 1, axis=ax) + np.roll(N, -1, axis=ax)
    return int((int(np.sum(H * N)) - pts_arr.shape[0]) // 2)


def exact_mis_bitset(adj: list[int], max_nodes: int = 15000) -> tuple[int, list[int], bool]:
    """Exact MIS via connected-component branch-and-bound with degree-0/1 reduction."""
    M = len(adj)
    visited = 0
    best_all: list[int] = []
    all_exact = True
    for start in range(M):
        if (visited >> start) & 1:
            continue
        # BFS component
        comp_mask = 1 << start
        frontier = 1 << start
        while frontier:
            lsb = frontier & -frontier
            v = lsb.bit_length() - 1
            frontier ^= lsb
            nb = adj[v] & ~comp_mask
            comp_mask |= nb
            frontier |= nb
        visited |= comp_mask
        if comp_mask.bit_count() == 1:
            best_all.append(start)
            continue

        # Branch and bound on component
        best_comp: list[int] = []
        nodes = [0]
        hit_cap = False

        def bb(cur: list[int], avail: int) -> None:
            nonlocal best_comp, hit_cap
            # Exact reduction: take all isolated vertices and degree-1 vertices greedily
            local_cur = cur[:]
            changed = True
            while changed and avail:
                changed = False
                scan = avail
                while scan:
                    lsb = scan & -scan
                    scan ^= lsb
                    if not (avail & lsb):
                        continue
                    v = lsb.bit_length() - 1
                    deg = (adj[v] & avail).bit_count()
                    if deg == 0:
                        local_cur.append(v)
                        avail ^= lsb
                        changed = True
                    elif deg == 1:
                        local_cur.append(v)
                        avail &= ~(lsb | adj[v])
                        changed = True
            if len(local_cur) + avail.bit_count() <= len(best_comp):
                return
            if not avail:
                if len(local_cur) > len(best_comp):
                    best_comp = local_cur
                return
            nodes[0] += 1
            if nodes[0] > max_nodes:
                hit_cap = True
                # Fallback: save current greedy completion if better
                if len(local_cur) > len(best_comp):
                    best_comp = local_cur
                return
            # Branch on highest-degree vertex in avail
            best_v = -1
            best_deg = -1
            scan = avail
            while scan:
                lsb = scan & -scan
                v = lsb.bit_length() - 1
                scan ^= lsb
                deg = (adj[v] & avail).bit_count()
                if deg > best_deg:
                    best_deg = deg
                    best_v = v
            bv_bit = 1 << best_v
            # Case 1: include best_v
            bb(local_cur + [best_v], avail & ~(bv_bit | adj[best_v]))
            if hit_cap:
                return
            # Case 2: exclude best_v
            bb(local_cur, avail ^ bv_bit)

        bb([], comp_mask)
        if hit_cap:
            all_exact = False
            g_is = greedy_polish_mis(adj, comp_mask)
            if len(g_is) > len(best_comp):
                best_comp = g_is
        best_all.extend(best_comp)
    return len(best_all), best_all, all_exact


def greedy_polish_mis(adj: list[int], mask: int | None = None) -> list[int]:
    M = len(adj)
    avail = ((1 << M) - 1) if mask is None else mask
    chosen_mask = 0
    while avail:
        best_v = -1
        best_deg = M + 1
        scan = avail
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            deg = (adj[v] & avail).bit_count()
            if deg < best_deg:
                best_deg = deg
                best_v = v
                if deg == 0:
                    break
        chosen_mask |= 1 << best_v
        avail &= ~((1 << best_v) | adj[best_v])

    # 1-to-2 local swap polish!
    improved = True
    while improved:
        improved = False
        scan = chosen_mask
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            # Candidates outside chosen that only conflict with v
            without_v = chosen_mask ^ lsb
            free_mask = ((1 << M) - 1) if mask is None else mask
            # Collect neighbors of v that have no other conflict in without_v
            cands: list[int] = []
            nb = adj[v] & free_mask
            while nb:
                nl = nb & -nb
                u = nl.bit_length() - 1
                nb ^= nl
                if (adj[u] & without_v) == 0:
                    cands.append(u)
            if len(cands) >= 2:
                found = False
                for i in range(len(cands)):
                    ui = cands[i]
                    for j in range(i + 1, len(cands)):
                        uj = cands[j]
                        if not ((adj[ui] >> uj) & 1):
                            chosen_mask = without_v | (1 << ui) | (1 << uj)
                            improved = True
                            found = True
                            break
                    if found:
                        break
            if improved:
                break

    out = []
    scan = chosen_mask
    while scan:
        lsb = scan & -scan
        out.append(lsb.bit_length() - 1)
        scan ^= lsb
    return out


def free_vertex_augment_d4(code: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    """Exact scan over all 7^4 = 2401 vertices of Z_7^4 for free vertices (greedy add)."""
    arr = np.array(code, dtype=np.int8)
    grid = np.array(np.meshgrid(*[np.arange(7, dtype=np.int8)] * 4, indexing="ij")).reshape(4, -1).T
    cur = arr.copy()
    added = 0
    while True:
        # Mask all grid points free from cur
        free = np.ones(grid.shape[0], dtype=bool)
        for pt in cur:
            diff = np.abs(grid - pt)
            diff = np.minimum(diff, 7 - diff)
            free &= ~np.all(diff <= 1, axis=1)
        idx = np.flatnonzero(free)
        if idx.size == 0:
            break
        cur = np.vstack([cur, grid[idx[0] : idx[0] + 1]])
        added += 1
    out = [tuple(int(x) for x in row) for row in cur]
    assert check_is_c7(out)
    return out


def free_vertex_augment_d6(code: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    """Exact scan over all 7^6 = 117,649 vertices of Z_7^6 using fast chunked numpy check."""
    # Precompute 7^6 encoded in base 7 using 3D+3D or direct 6-tuples
    arr = np.array(code, dtype=np.int8)
    # Build lookup of covered points via boolean array [7,7,7,7,7,7] (117 KB!)
    covered = np.zeros((7, 7, 7, 7, 7, 7), dtype=bool)
    offs = (-1, 0, 1)
    for pt in arr:
        s0 = [(int(pt[0]) + o) % 7 for o in offs]
        s1 = [(int(pt[1]) + o) % 7 for o in offs]
        s2 = [(int(pt[2]) + o) % 7 for o in offs]
        s3 = [(int(pt[3]) + o) % 7 for o in offs]
        s4 = [(int(pt[4]) + o) % 7 for o in offs]
        s5 = [(int(pt[5]) + o) % 7 for o in offs]
        covered[np.ix_(s0, s1, s2, s3, s4, s5)] = True
    free_pts = [tuple(int(x) for x in row) for row in np.argwhere(~covered)]
    if not free_pts:
        return list(code)
    # Greedily add from free_pts
    cur = list(code)
    for cand in free_pts:
        if not covered[cand]:
            cur.append(cand)
            s0 = [(cand[0] + o) % 7 for o in offs]
            s1 = [(cand[1] + o) % 7 for o in offs]
            s2 = [(cand[2] + o) % 7 for o in offs]
            s3 = [(cand[3] + o) % 7 for o in offs]
            s4 = [(cand[4] + o) % 7 for o in offs]
            s5 = [(cand[5] + o) % 7 for o in offs]
            covered[np.ix_(s0, s1, s2, s3, s4, s5)] = True
    assert check_is_c7(cur)
    return cur


def project_coords(frac_mat: np.ndarray, sigma: np.ndarray) -> np.ndarray:
    """Map [0, 1)^{M x d} + sigma -> Z_7^{M x d}."""
    return np.floor(7.0 * ((frac_mat + sigma[None, :]) % 1.0)).astype(np.int8) % 7


def optimize_shift_and_mis(
    frac_mat: np.ndarray,
    d: int,
    rng: random.Random,
    n_restarts: int = 8,
    use_exact: bool = True,
    n_grid: int = 20,
    n_passes: int = 2,
) -> dict[str, object]:
    """Optimize shift sigma in [0, 1)^d to minimize conflicts, then maximize MIS."""
    M = frac_mat.shape[0]
    best_e = 10**9
    best_sigma = np.zeros(d, dtype=float)

    # Start 0: sigma = 0; others: random restarts
    starts = [np.zeros(d, dtype=float)] + [np.array([rng.random() for _ in range(d)], dtype=float) for _ in range(n_restarts)]
    # Evaluate all starts and keep best + coordinate descent
    # For fast coordinate search, test n_grid evenly spaced shifts per coord on (0, 1/7) (period 1/7!).
    grid_shifts = np.linspace(0.0, 1.0 / 7.0, n_grid, endpoint=False)
    for st in starts:
        sig = st.copy()
        cur_e = count_conflicts_fast(project_coords(frac_mat, sig))
        if cur_e < best_e:
            best_e = cur_e
            best_sigma = sig.copy()
        if cur_e == 0:
            break
        # Coordinate descent over shift mod 1/7
        for _ in range(n_passes):
            improved = False
            for ax in range(d):
                base_s = sig[ax]
                for ds in grid_shifts:
                    sig[ax] = (base_s + float(ds)) % 1.0
                    e = count_conflicts_fast(project_coords(frac_mat, sig))
                    if e < cur_e:
                        cur_e = e
                        best_ax_s = sig[ax]
                        improved = True
                        if cur_e == 0:
                            break
                if improved:
                    sig[ax] = best_ax_s if cur_e > 0 else sig[ax]
                else:
                    sig[ax] = base_s
                if cur_e == 0:
                    break
            if cur_e < best_e:
                best_e = cur_e
                best_sigma = sig.copy()
            if not improved or cur_e == 0:
                break
        if best_e == 0:
            break

    # Compute MIS at sigma=0 and at best_sigma
    pts0 = project_coords(frac_mat, np.zeros(d, dtype=float))
    adj0, e0 = build_conflict_adj_bits(pts0)
    assert e0 == count_conflicts_fast(pts0), f"Conflict counter mismatch: {e0} vs {count_conflicts_fast(pts0)}"
    if use_exact:
        sz0, idx0, ex0 = exact_mis_bitset(adj0)
    else:
        idx0 = greedy_polish_mis(adj0)
        sz0, ex0 = len(idx0), False

    pts_b = project_coords(frac_mat, best_sigma)
    adj_b, eb = build_conflict_adj_bits(pts_b)
    if use_exact:
        sz_b, idx_b, ex_b = exact_mis_bitset(adj_b)
    else:
        idx_b = greedy_polish_mis(adj_b)
        sz_b, ex_b = len(idx_b), False

    if sz_b >= sz0:
        final_pts = [tuple(int(x) for x in pts_b[i]) for i in idx_b]
        final_sz, final_e, final_ex, final_sig = sz_b, eb, ex_b, best_sigma
    else:
        final_pts = [tuple(int(x) for x in pts0[i]) for i in idx0]
        final_sz, final_e, final_ex, final_sig = sz0, e0, ex0, np.zeros(d, dtype=float)
    assert check_is_c7(final_pts)

    return {
        "M": M,
        "edges_zero_shift": e0,
        "mis_zero_shift": sz0,
        "edges_opt_shift": final_e,
        "mis_opt_shift": final_sz,
        "exact_mis": final_ex,
        "sigma": [round(float(x), 6) for x in final_sig],
        "code": final_pts,
    }


def calibrate_polak_schrijver_d5() -> dict[str, object]:
    """Calibrate shifted floor-projection + conflict-graph MIS on Polak-Schrijver d=5, M=382."""
    M = 382
    d = 5
    gs = [pow(7, j, M) for j in range(d)]
    # Construct C_{108, 382} exact verification: every t in [1, 381] has some coord >= 108
    k_min = M
    for t in range(1, M // 2 + 1):
        mx = max(min((t * g) % M, M - (t * g) % M) for g in gs)
        if mx < k_min:
            k_min = mx
    assert k_min == 108

    # Project t * g_j / 382 -> floor(7 * frac(...))
    t = np.arange(M, dtype=np.float64)[:, None]
    g = np.array(gs, dtype=np.float64)[None, :]
    frac = ((t * g) % M) / float(M)
    pts0 = project_coords(frac, np.zeros(d, dtype=float))
    adj0, e0 = build_conflict_adj_bits(pts0)
    is0 = greedy_polish_mis(adj0)
    code0 = [tuple(int(x) for x in pts0[i]) for i in is0]
    assert check_is_c7(code0)

    rng = random.Random(13105)
    opt = optimize_shift_and_mis(frac, d, rng, n_restarts=10, use_exact=False)
    # Also check exact Polak-Schrijver symmetric floor map with offset 0.5/M (or half-bin 0.5/7)
    half_sig = np.full(d, 0.5 / M)
    pts_h = project_coords(frac, half_sig)
    adj_h, eh = build_conflict_adj_bits(pts_h)
    is_h = greedy_polish_mis(adj_h)
    # Also test uniform shift scan for (s, s, s, s, s)
    best_uni = (0, 0)
    for step in range(40):
        s = step / (7.0 * 40.0)
        pts_u = project_coords(frac, np.full(d, s))
        adj_u, eu = build_conflict_adj_bits(pts_u)
        isu = greedy_polish_mis(adj_u)
        if len(isu) > best_uni[0]:
            best_uni = (len(isu), eu)

    # Note: In Z_7^5, I_367 uses a specific subset/scaling of C_{108,382}:
    # floor(7 * t*g_j / 382) achieves ~354..367 depending on rounding; record exact!
    return {
        "M": M,
        "d": d,
        "gs": gs,
        "k_min_C_k_M": k_min,
        "ratio_M_over_k": M / k_min,
        "edges_zero_shift": e0,
        "mis_zero_shift_greedy_polish": len(is0),
        "edges_half_M_shift": eh,
        "mis_half_M_shift": len(is_h),
        "best_uniform_shift_mis": best_uni[0],
        "best_uniform_shift_edges": best_uni[1],
        "edges_opt_shift": opt["edges_opt_shift"],
        "mis_opt_shift_greedy_polish": opt["mis_opt_shift"],
        "sigma_opt": opt["sigma"],
    }


def primitive_zi_moduli(m_lo: int, m_hi: int) -> list[tuple[int, int, int]]:
    out = []
    lim = int(math.isqrt(m_hi)) + 2
    for a in range(1, lim + 1):
        for b in range(1, a + 1):
            if math.gcd(a, b) != 1:
                continue
            M = a * a + b * b
            if m_lo <= M <= m_hi:
                out.append((M, a, b))
    out.sort()
    return out


def primitive_zw_moduli(m_lo: int, m_hi: int) -> list[tuple[int, int, int]]:
    out = []
    lim = int(math.isqrt(m_hi)) + 2
    for a in range(-lim, lim + 1):
        for b in range(1, lim + 1):
            if math.gcd(abs(a), b) != 1:
                continue
            M = a * a + a * b + 2 * b * b
            if m_lo <= M <= m_hi:
                # Canonicalize up to negation: already b >= 1!
                out.append((M, a, b))
    out.sort()
    return out


def zi_i_residue(a: int, b: int, M: int) -> int:
    """Return r mod M such that a + b*r == 0 mod M (so i == r in Z[i]/(a+bi) ~= Z_M)."""
    return (-a * pow(b, -1, M)) % M


def zw_w_residue(a: int, b: int, M: int) -> int:
    """Return r mod M such that a + b*r == 0 mod M (so omega == r in Z[omega]/(a+b*omega) ~= Z_M)."""
    return (-a * pow(b, -1, M)) % M


def zi_frac_from_t(M: int, a: int, b: int, gammas: list[int]) -> np.ndarray:
    """For each gamma in gammas, return paired (Re, Im) of (gamma * t) / (a + bi) mod Z[i] as [M, 2*len(gammas)]."""
    t = np.arange(M, dtype=np.int64)
    cols = []
    invM = 1.0 / float(M)
    for g in gammas:
        # (g*t) / (a+bi) = (g*t * (a - bi)) / M
        gt = (g * t) % M
        re = ((gt * a) % M) * invM
        im = ((gt * (-b % M)) % M) * invM
        cols.append(re)
        cols.append(im)
    return np.column_stack(cols)


def zw_frac_from_t(M: int, a: int, b: int, gammas: list[int], euclidean: bool = False) -> np.ndarray:
    """Kleinian Z[omega]/(a+b*omega) ~= Z_M.
    z = g*t = u + 0*w => z * conj(alpha) = gt * ((a+b) - b*w) mod M.
    Returns parallelogram (c0/M, c1/M) OR orthogonalized Euclidean (Re, Im) scaled into [0,1)^2."""
    t = np.arange(M, dtype=np.int64)
    ca = (a + b) % M
    cb = (-b) % M
    invM = 1.0 / float(M)
    cols = []
    for g in gammas:
        gt = (g * t) % M
        u = ((gt * ca) % M) * invM
        v = ((gt * cb) % M) * invM
        if euclidean:
            # Map (u, v) in parallelogram {u + v*omega} -> orthogonalized (x, y) in [0, 1)^2
            # Since omega = 0.5 + i*sqrt(7)/2, Re = u + 0.5*v, Im = v (normalized by period sqrt(7)/2)
            re = (u + 0.5 * v) % 1.0
            im = v
            cols.append(re)
            cols.append(im)
        else:
            cols.append(u)
            cols.append(v)
    return np.column_stack(cols)


def screen_d4_ring(ring: str, m_lo: int, m_hi: int, rng: random.Random, euclidean: bool = False) -> dict[str, object]:
    mods = primitive_zi_moduli(m_lo, m_hi) if ring == "Z[i]" else primitive_zw_moduli(m_lo, m_hi)
    candidates: list[tuple[int, int, int, int, int, int]] = []  # (edges, -M, M, a, b, g)
    scanned = 0
    # Use vectorized fast screening via integer buckets on a representative subset / exhaustive for small M
    for M, a, b in mods:
        # Exhaustive over ALL multipliers g in 2..M//2 (up to sign -g gives same edge count up to reflection!)
        # For speed on ~25-40 moduli, test all g in 2..M//2 with numpy? Wait: 130*65 = 8450 pairs -> fast if we filter by M <= 160!
        # Let's check exact M-grid: cap M <= 160, and test all odd/coprime? Actually 160/2 = 80; 30 moduli * 80 = 2400 -> 0.5s!
        t_arr = np.arange(M, dtype=np.int64)
        base = zi_frac_from_t(M, a, b, [1]) if ring == "Z[i]" else zw_frac_from_t(M, a, b, [1], euclidean=euclidean)
        p0 = np.floor(7.0 * base).astype(np.int8) % 7
        # Precompute pairs that ALREADY collide in plane 0 (huge speedup: only check plane 1 on those pairs!)
        d0 = np.abs(p0[:, None, 0] - p0[None, :, 0])
        d0 = np.minimum(d0, 7 - d0)
        d1 = np.abs(p0[:, None, 1] - p0[None, :, 1])
        d1 = np.minimum(d1, 7 - d1)
        ii, jj = np.nonzero(np.triu((d0 <= 1) & (d1 <= 1), k=1))
        if ii.size == 0:
            # Plane 0 alone is already conflict-free!
            candidates.append((0, -M, M, a, b, 1))
            scanned += 1
            continue
        # Difference dt = (jj - ii) % M!
        dt = (jj - ii) % M
        ca = (a % M) if ring == "Z[i]" else ((a + b) % M)
        cb = ((-b) % M)
        for g in range(2, M // 2 + 1):
            scanned += 1
            # Plane 1 coordinates for ii and jj only!
            g_ii = (g * ii) % M
            g_jj = (g * jj) % M
            u_ii = ((g_ii * ca) % M) * 7 // M
            v_ii = ((g_ii * cb) % M) * 7 // M
            u_jj = ((g_jj * ca) % M) * 7 // M
            v_jj = ((g_jj * cb) % M) * 7 // M
            if euclidean and ring == "Z[omega]":
                u_ii = (((g_ii * ca) % M) + 0.5 * ((g_ii * cb) % M)) % M * 7.0 / M
                u_jj = (((g_jj * ca) % M) + 0.5 * ((g_jj * cb) % M)) % M * 7.0 / M
                u_ii = u_ii.astype(np.int8) % 7
                u_jj = u_jj.astype(np.int8) % 7
            du = np.abs(u_ii - u_jj)
            du = np.minimum(du, 7 - du)
            dv = np.abs(v_ii - v_jj)
            dv = np.minimum(dv, 7 - dv)
            edges = int(np.sum((du <= 1) & (dv <= 1)))
            if len(candidates) < 25 or edges < candidates[-1][0] or (edges == candidates[-1][0] and M > candidates[-1][2]):
                candidates.append((edges, -M, M, a, b, g))
                candidates.sort()
                if len(candidates) > 25:
                    candidates.pop()

    # Optimize shift & compute EXACT MIS on top 15 candidates!
    best_rec = None
    top_rows = []
    for edges0, _, M, a, b, g in candidates[:15]:
        frac = zi_frac_from_t(M, a, b, [1, g]) if ring == "Z[i]" else zw_frac_from_t(M, a, b, [1, g], euclidean=euclidean)
        opt = optimize_shift_and_mis(frac, 4, rng, n_restarts=8, use_exact=True)
        aug = free_vertex_augment_d4(opt["code"])
        rec = {
            "ring": ring + ("_eucl" if (ring == "Z[omega]" and euclidean) else ""),
            "M": M,
            "alpha": f"{a}+{b}i" if ring == "Z[i]" else f"{a}+{b}w",
            "gamma": g,
            "edges_zero_shift": opt["edges_zero_shift"],
            "mis_zero_shift": opt["mis_zero_shift"],
            "edges_opt_shift": opt["edges_opt_shift"],
            "mis_opt_shift": opt["mis_opt_shift"],
            "exact_mis": opt["exact_mis"],
            "augmented_is": len(aug),
            "sigma": opt["sigma"],
        }
        top_rows.append(rec)
        if best_rec is None or (rec["augmented_is"], rec["mis_opt_shift"], -rec["edges_opt_shift"]) > (
            best_rec["augmented_is"], best_rec["mis_opt_shift"], -best_rec["edges_opt_shift"]
        ):
            best_rec = rec

    assert best_rec is not None
    assert best_rec["augmented_is"] <= 108, f"Impossible >108 in C_7^4! Bug in checker: {best_rec}"
    top_rows.sort(key=lambda r: (-r["augmented_is"], -r["mis_opt_shift"], r["edges_opt_shift"]))
    return {
        "ring": ring + ("_eucl" if (ring == "Z[omega]" and euclidean) else ""),
        "m_range": [m_lo, m_hi],
        "moduli_tested": len(mods),
        "pairs_screened": scanned,
        "best": best_rec,
        "top5": top_rows[:5],
    }


def screen_d6_ring(ring: str, m_lo: int, m_hi: int, rng: random.Random, euclidean: bool = False) -> dict[str, object]:
    mods = primitive_zi_moduli(m_lo, m_hi) if ring == "Z[i]" else primitive_zw_moduli(m_lo, m_hi)
    # Include M = 1129 (27+20i) explicitly when Gaussian!
    candidates: list[tuple[int, int, int, int, int, int, int, str]] = []
    scanned = 0
    # Sample well-distributed moduli (up to 30, always including 1129 if present)
    chosen_mods = mods
    if len(mods) > 28:
        must = [m for m in mods if m[0] in (1129, 1120, 1121, 1150, 1200, 1201, 1217, 1250)]
        step = max(1, len(mods) // 22)
        pick = mods[::step]
        seen_m = set()
        chosen_mods = []
        for x in must + pick:
            if x not in seen_m:
                seen_m.add(x)
                chosen_mods.append(x)

    def plane_pts_all(M: int, ca: int, cb: int, g: int) -> tuple[np.ndarray, np.ndarray]:
        gt = (g * np.arange(M, dtype=np.int64)) % M
        if euclidean and ring == "Z[omega]":
            uu = ((gt * ca) % M).astype(np.float64)
            vv = ((gt * cb) % M).astype(np.float64)
            u = (((uu + 0.5 * vv) % M) * (7.0 / M)).astype(np.int8) % 7
            v = ((vv * (7.0 / M))).astype(np.int8) % 7
            return u, v
        u = (((gt * ca) % M) * 7 // M).astype(np.int8)
        v = (((gt * cb) % M) * 7 // M).astype(np.int8)
        return u, v

    for M, a, b in chosen_mods:
        ca = (a % M) if ring == "Z[i]" else ((a + b) % M)
        cb = (-b) % M
        # Fast precompute plane 0 colliding pairs using 7x7 bucket grouping (O(M), NOT O(M^2)!)
        u0, v0 = plane_pts_all(M, ca, cb, 1)
        buckets: list[list[int]] = [[] for _ in range(49)]
        for i in range(M):
            buckets[int(u0[i]) * 7 + int(v0[i])].append(i)
        ii_l: list[int] = []
        jj_l: list[int] = []
        for c0 in range(7):
            for c1 in range(7):
                bi = buckets[c0 * 7 + c1]
                if not bi:
                    continue
                for d0 in (-1, 0, 1):
                    nc0 = (c0 + d0) % 7
                    for d1 in (-1, 0, 1):
                        nc1 = (c1 + d1) % 7
                        bj = buckets[nc0 * 7 + nc1]
                        if not bj:
                            continue
                        for x in bi:
                            for y in bj:
                                if x < y:
                                    ii_l.append(x)
                                    jj_l.append(y)
        ii0 = np.array(ii_l, dtype=np.int64)
        jj0 = np.array(jj_l, dtype=np.int64)

        # Build test list: (1) small-norm ring multipliers (power triples (1, g, g^2) + independent (1, g1, g2)),
        # (2) Move 130's best (1+3i on 27+20i), (3) random independent pairs.
        r_unit = zi_i_residue(a, b, M) if ring == "Z[i]" else zw_w_residue(a, b, M)
        small_gs: list[int] = []
        seen_g: set[int] = {1}
        for pg in range(0, 6):
            for qg in range(-4, 5):
                g = (pg + qg * r_unit) % M
                if g > 1 and math.gcd(g, M) == 1 and g not in seen_g:
                    seen_g.add(g)
                    small_gs.append(g)

        triples: list[tuple[int, int, str]] = []
        # Power triples (1, g, g^2) from small_gs + 60 random
        for g in small_gs[:40]:
            triples.append((g, (g * g) % M, "pow"))
        for _ in range(60):
            g = rng.randrange(2, M - 1)
            if math.gcd(g, M) == 1:
                triples.append((g, (g * g) % M, "pow"))
        # Independent triples (1, g1, g2)
        for _ in range(120):
            g1 = rng.randrange(2, M - 1)
            g2 = rng.randrange(2, M - 1)
            if g1 != g2 and math.gcd(g1, M) == 1 and math.gcd(g2, M) == 1:
                triples.append((g1, g2, "indep"))
        if len(small_gs) >= 2:
            for i in range(min(12, len(small_gs))):
                for j in range(i + 1, min(12, len(small_gs))):
                    triples.append((small_gs[i], small_gs[j], "small_indep"))

        # Screen triples strictly on surviving pairs from plane 0 -> plane 1 -> plane 2!
        cache_uv: dict[int, tuple[np.ndarray, np.ndarray]] = {}

        def get_uv(g: int) -> tuple[np.ndarray, np.ndarray]:
            if g not in cache_uv:
                cache_uv[g] = plane_pts_all(M, ca, cb, g)
            return cache_uv[g]

        for g1, g2, kind in triples:
            scanned += 1
            u1, v1 = get_uv(g1)
            du1 = np.abs(u1[ii0] - u1[jj0])
            du1 = np.minimum(du1, 7 - du1)
            dv1 = np.abs(v1[ii0] - v1[jj0])
            dv1 = np.minimum(dv1, 7 - dv1)
            keep1 = (du1 <= 1) & (dv1 <= 1)
            if not np.any(keep1):
                edges = 0
            else:
                ii1 = ii0[keep1]
                jj1 = jj0[keep1]
                u2, v2 = get_uv(g2)
                du2 = np.abs(u2[ii1] - u2[jj1])
                du2 = np.minimum(du2, 7 - du2)
                dv2 = np.abs(v2[ii1] - v2[jj1])
                dv2 = np.minimum(dv2, 7 - dv2)
                edges = int(np.sum((du2 <= 1) & (dv2 <= 1)))
            if len(candidates) < 20 or edges < candidates[-1][0] or (edges == candidates[-1][0] and M > candidates[-1][2]):
                candidates.append((edges, -M, M, a, b, g1, g2, kind))
                candidates.sort()
                if len(candidates) > 20:
                    candidates.pop()

    # Shift-optimize + greedy+1-to-2 polish + free-vertex augment on top 6!
    best_rec = None
    top_rows = []
    for edges0, _, M, a, b, g1, g2, kind in candidates[:6]:
        frac = zi_frac_from_t(M, a, b, [1, g1, g2]) if ring == "Z[i]" else zw_frac_from_t(M, a, b, [1, g1, g2], euclidean=euclidean)
        opt = optimize_shift_and_mis(frac, 6, rng, n_restarts=2, use_exact=False, n_grid=10, n_passes=1)
        aug = free_vertex_augment_d6(opt["code"])
        rec = {
            "ring": ring + ("_eucl" if (ring == "Z[omega]" and euclidean) else ""),
            "M": M,
            "alpha": f"{a}+{b}i" if ring == "Z[i]" else f"{a}+{b}w",
            "g1": g1,
            "g2": g2,
            "kind": kind,
            "edges_zero_shift": opt["edges_zero_shift"],
            "mis_zero_shift": opt["mis_zero_shift"],
            "edges_opt_shift": opt["edges_opt_shift"],
            "mis_opt_shift": opt["mis_opt_shift"],
            "augmented_is": len(aug),
            "sigma": opt["sigma"],
        }
        top_rows.append(rec)
        if best_rec is None or (rec["augmented_is"], rec["mis_opt_shift"], -rec["edges_opt_shift"]) > (
            best_rec["augmented_is"], best_rec["mis_opt_shift"], -best_rec["edges_opt_shift"]
        ):
            best_rec = rec

    assert best_rec is not None
    top_rows.sort(key=lambda r: (-r["augmented_is"], -r["mis_opt_shift"], r["edges_opt_shift"]))
    return {
        "ring": ring + ("_eucl" if (ring == "Z[omega]" and euclidean) else ""),
        "m_range": [m_lo, m_hi],
        "moduli_tested": len(chosen_mods),
        "triples_screened": scanned,
        "best": best_rec,
        "top5": top_rows[:5],
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = random.Random(13102027)

    ps_cal = calibrate_polak_schrijver_d5()
    d4_zi = screen_d4_ring("Z[i]", 108, 160, rng)
    d4_zw = screen_d4_ring("Z[omega]", 108, 160, rng, euclidean=False)
    d4_zw_e = screen_d4_ring("Z[omega]", 108, 160, rng, euclidean=True)

    d6_zi = screen_d6_ring("Z[i]", 1050, 1380, rng)
    d6_zw = screen_d6_ring("Z[omega]", 1050, 1380, rng, euclidean=False)
    d6_zw_e = screen_d6_ring("Z[omega]", 1050, 1380, rng, euclidean=True)

    elapsed = time.perf_counter() - t0
    payload = {
        "move": "M131",
        "track": 2,
        "elapsed_s": elapsed,
        "polak_schrijver_d5_calibration": ps_cal,
        "d4_results": [d4_zi, d4_zw, d4_zw_e],
        "d6_results": [d6_zi, d6_zw, d6_zw_e],
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 131 Track 2 PASS ({elapsed:.2f}s) ===")
    print(
        f"Polak-Schrijver d=5 M=382 calibration: k_min={ps_cal['k_min_C_k_M']}, "
        f"mis_zero={ps_cal['mis_zero_shift_greedy_polish']} (edges={ps_cal['edges_zero_shift']}), "
        f"mis_halfM={ps_cal['mis_half_M_shift']}, best_uni={ps_cal['best_uniform_shift_mis']}, "
        f"mis_opt={ps_cal['mis_opt_shift_greedy_polish']} (edges={ps_cal['edges_opt_shift']})"
    )
    print("d = 4 Shifted 2D Complex Phason Tori (exact MIS + free-vertex augment vs alpha=108):")
    for grp in payload["d4_results"]:
        b = grp["best"]
        print(
            f"  {b['ring']:14s} | mods={grp['moduli_tested']:2d} pairs={grp['pairs_screened']:5d} | "
            f"best M={b['M']} ({b['alpha']}, g={b['gamma']}) | edges {b['edges_zero_shift']}->{b['edges_opt_shift']} | "
            f"MIS {b['mis_zero_shift']}->{b['mis_opt_shift']} (exact={b['exact_mis']}) | +aug={b['augmented_is']}"
        )
    print("d = 6 Shifted Multi-Multiplier 2D Complex Phason Tori (greedy+1to2 polish + aug vs d6_M1120=1120):")
    for grp in payload["d6_results"]:
        b = grp["best"]
        print(
            f"  {b['ring']:14s} | mods={grp['moduli_tested']:2d} triples={grp['triples_screened']:5d} | "
            f"best M={b['M']} ({b['alpha']}, g=({b['g1']},{b['g2']}), {b['kind']}) | "
            f"edges {b['edges_zero_shift']}->{b['edges_opt_shift']} | "
            f"MIS {b['mis_zero_shift']}->{b['mis_opt_shift']} | +aug={b['augmented_is']}"
        )


if __name__ == "__main__":
    main()
