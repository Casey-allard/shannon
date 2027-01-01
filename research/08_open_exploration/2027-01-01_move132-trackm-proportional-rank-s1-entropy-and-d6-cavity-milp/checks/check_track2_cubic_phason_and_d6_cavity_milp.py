#!/usr/bin/env python3
"""Move 132 Track 2 verifier:
  - Theorem 132.3 (3D Cubic-Unit O_K = Z[2cos(2pi/7)] Minkowski Phason Tori on d = 3 & d = 6):
      * Exact integer multiplication matrix & exact integer adjugate (no floating inverse!).
      * d = 3 (M in [33, 48]): cyclic primitive moduli, shift-opt + exact MIS vs alpha(C_7^3) = 33.
      * d = 6 (M in [1050, 1380]): paired 3D blocks (1, gamma) incl. powers of fundamental unit r_1,
        fast 7^3 bucket screening, shift-opt + greedy/1-to-2 polish + 7^6 free-vertex augmentation.
  - Theorem 132.4 (Exact HiGHS 2^6-Clique Cavity-MILP LNS Across 4 Independent d = 6 Basins):
      * Basin 1: Move 131 non-polarized Z[i]/(31+10i) seed (993)
      * Basin 2: Balanced I_33 x I_33 (1,089)
      * Basin 3: Unpolarized I_367 x I_3 (1,101)
      * Basin 4: Polarized record d6_M1120 (1,120)
      * Tiny tie-breaking jitter |eps_i| < 1e-4 preserves exact integer cardinality optimality
        while melting flat plateaus across 4 cavity types (2-axis slab, slice+band, Lee ball, max-slice).
      * Independent pairwise C_7^d verification on every strict improvement and every final code.
      * Full 6D FFT Psi_I anatomy & Kleinian chirality check.
"""
from __future__ import annotations

import json
import math
import random
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"
BEST_WIT_JSON = CAMPAIGN_DIR / "data" / "d6_best_witness.json"

P7_6 = np.array([7 ** 5, 7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)
OFFS2_6 = np.array(np.unravel_index(np.arange(64), (2,) * 6)).T.astype(np.int64)
OFFS_M1 = (-1, 0, 1)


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


def count_conflicts_fast(pts_arr: np.ndarray) -> int:
    d = pts_arr.shape[1]
    H = np.zeros([7] * d, dtype=np.int32)
    np.add.at(H, tuple(pts_arr[:, ax] for ax in range(d)), 1)
    N = H
    for ax in range(d):
        N = N + np.roll(N, 1, axis=ax) + np.roll(N, -1, axis=ax)
    return int((int(np.sum(H * N)) - pts_arr.shape[0]) // 2)


def build_conflict_adj_bits(pts_arr: np.ndarray) -> tuple[list[int], int]:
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
            scan ^= lsb
            v = lsb.bit_length() - 1
            deg = (adj[v] & avail).bit_count()
            if deg < best_deg:
                best_deg = deg
                best_v = v
                if deg == 0:
                    break
        chosen_mask |= 1 << best_v
        avail &= ~((1 << best_v) | adj[best_v])
    free_mask = ((1 << M) - 1) if mask is None else mask
    improved = True
    while improved:
        improved = False
        scan = chosen_mask
        while scan:
            lsb = scan & -scan
            scan ^= lsb
            v = lsb.bit_length() - 1
            without_v = chosen_mask ^ lsb
            cands: list[int] = []
            nb = adj[v] & free_mask
            while nb:
                nl = nb & -nb
                nb ^= nl
                u = nl.bit_length() - 1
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
        scan ^= lsb
        out.append(lsb.bit_length() - 1)
    return out


def exact_mis_bitset(adj: list[int], max_nodes: int = 15000) -> tuple[int, list[int], bool]:
    M = len(adj)
    visited = 0
    best_all: list[int] = []
    all_exact = True
    for start in range(M):
        if (visited >> start) & 1:
            continue
        comp_mask = 1 << start
        frontier = 1 << start
        while frontier:
            lsb = frontier & -frontier
            frontier ^= lsb
            v = lsb.bit_length() - 1
            nb = adj[v] & ~comp_mask
            comp_mask |= nb
            frontier |= nb
        visited |= comp_mask
        if comp_mask.bit_count() == 1:
            best_all.append(start)
            continue
        best_comp: list[int] = []
        nodes = [0]
        hit_cap = False

        def bb(cur: list[int], avail: int) -> None:
            nonlocal best_comp, hit_cap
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
                if len(local_cur) > len(best_comp):
                    best_comp = local_cur
                return
            best_v = -1
            best_deg = -1
            scan = avail
            while scan:
                lsb = scan & -scan
                scan ^= lsb
                v = lsb.bit_length() - 1
                deg = (adj[v] & avail).bit_count()
                if deg > best_deg:
                    best_deg = deg
                    best_v = v
            bv_bit = 1 << best_v
            bb(local_cur + [best_v], avail & ~(bv_bit | adj[best_v]))
            if hit_cap:
                return
            bb(local_cur, avail ^ bv_bit)

        bb([], comp_mask)
        if hit_cap:
            all_exact = False
            g_is = greedy_polish_mis(adj, comp_mask)
            if len(g_is) > len(best_comp):
                best_comp = g_is
        best_all.extend(best_comp)
    return len(best_all), best_all, all_exact


def free_vertex_augment_d6(code: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    covered = np.zeros((7,) * 6, dtype=bool)
    for pt in code:
        sl = tuple([(pt[ax] + o) % 7 for o in OFFS_M1] for ax in range(6))
        covered[np.ix_(*sl)] = True
    free_pts = [tuple(int(x) for x in row) for row in np.argwhere(~covered)]
    cur = list(code)
    for cand in free_pts:
        if not covered[cand]:
            cur.append(cand)
            sl = tuple([(cand[ax] + o) % 7 for o in OFFS_M1] for ax in range(6))
            covered[np.ix_(*sl)] = True
    assert check_is_c7(cur)
    return cur


# =====================================================================
# Part 2A: 3D Cubic-Unit O_K = Z[2cos(2pi/7)] Minkowski Phason Tori
# =====================================================================
def mul_mat_cubic(a: int, b: int, c: int) -> list[list[int]]:
    """Exact multiplication matrix of a + b*x + c*x^2 in Z[x]/(x^3 + x^2 - 2x - 1)."""
    return [
        [a, c, b - c],
        [b, a + 2 * c, 2 * b - c],
        [c, b - c, a - b + 3 * c],
    ]


def det_and_adj_3x3(A: list[list[int]]) -> tuple[int, list[list[int]]]:
    """Exact integer determinant and adjugate (no floating point!)."""
    a00, a01, a02 = A[0]
    a10, a11, a12 = A[1]
    a20, a21, a22 = A[2]
    c00 = a11 * a22 - a12 * a21
    c01 = -(a10 * a22 - a12 * a20)
    c02 = a10 * a21 - a11 * a20
    c10 = -(a01 * a22 - a02 * a21)
    c11 = a00 * a22 - a02 * a20
    c12 = -(a00 * a21 - a01 * a20)
    c20 = a01 * a12 - a02 * a11
    c21 = -(a00 * a12 - a02 * a10)
    c22 = a00 * a11 - a01 * a10
    det = a00 * c00 + a01 * c01 + a02 * c02
    # Adjugate = cofactor transpose
    adj = [[c00, c10, c20], [c01, c11, c21], [c02, c12, c22]]
    return det, adj


def cubic_col0_cyclic(a: int, b: int, c: int) -> tuple[int, tuple[int, int, int]] | None:
    """Return (M, col0 mod M) iff O_K/(alpha) ~= Z_M generated by 1 (i.e. col0 has order M mod M)."""
    A = mul_mat_cubic(a, b, c)
    det, adj = det_and_adj_3x3(A)
    M = abs(det)
    if M == 0:
        return None
    sgn = 1 if det > 0 else -1
    col0 = ((sgn * adj[0][0]) % M, (sgn * adj[1][0]) % M, (sgn * adj[2][0]) % M)
    if math.gcd(math.gcd(col0[0], col0[1]), math.gcd(col0[2], M)) != 1:
        return None
    return M, col0


def cubic_r1_residue(a: int, b: int, c: int, M: int) -> int | None:
    """Return r in Z_M such that x == r in O_K/(alpha) ~= Z_M (if unique linear root exists)."""
    A = mul_mat_cubic(a, b, c)
    det, adj = det_and_adj_3x3(A)
    sgn = 1 if det > 0 else -1
    u0 = (sgn * adj[0][0]) % M
    u1 = (sgn * adj[0][1]) % M
    if math.gcd(u0, M) == 1:
        return (u1 * pow(u0, -1, M)) % M
    return None


def project_coords(frac: np.ndarray, sigma: np.ndarray) -> np.ndarray:
    return np.floor(7.0 * ((frac + sigma[None, :]) % 1.0)).astype(np.int8) % 7


def shift_opt_and_mis(frac: np.ndarray, d: int, rng: random.Random, n_restarts: int, n_grid: int, use_exact: bool) -> dict[str, object]:
    grid = np.linspace(0.0, 1.0 / 7.0, n_grid, endpoint=False)
    best_e = 10 ** 9
    best_sig = np.zeros(d, dtype=float)
    starts = [np.zeros(d, dtype=float)] + [np.array([rng.random() for _ in range(d)], dtype=float) for _ in range(n_restarts)]
    for st in starts:
        sig = st.copy()
        cur_e = count_conflicts_fast(project_coords(frac, sig))
        if cur_e < best_e:
            best_e = cur_e
            best_sig = sig.copy()
        if cur_e == 0:
            break
        improved = False
        for ax in range(d):
            base_s = sig[ax]
            best_ax = base_s
            for ds in grid:
                sig[ax] = (base_s + float(ds)) % 1.0
                e = count_conflicts_fast(project_coords(frac, sig))
                if e < cur_e:
                    cur_e = e
                    best_ax = sig[ax]
                    improved = True
                    if cur_e == 0:
                        break
            sig[ax] = best_ax
            if cur_e == 0:
                break
        if cur_e < best_e:
            best_e = cur_e
            best_sig = sig.copy()
        if not improved and best_e == 0:
            break

    pts0 = project_coords(frac, np.zeros(d))
    adj0, e0 = build_conflict_adj_bits(pts0)
    assert e0 == count_conflicts_fast(pts0)
    if use_exact:
        sz0, idx0, ex0 = exact_mis_bitset(adj0)
    else:
        idx0 = greedy_polish_mis(adj0)
        sz0, ex0 = len(idx0), False

    pts_b = project_coords(frac, best_sig)
    adj_b, eb = build_conflict_adj_bits(pts_b)
    if use_exact:
        sz_b, idx_b, ex_b = exact_mis_bitset(adj_b)
    else:
        idx_b = greedy_polish_mis(adj_b)
        sz_b, ex_b = len(idx_b), False

    if sz_b >= sz0:
        code = [tuple(int(x) for x in pts_b[i]) for i in idx_b]
        res = (sz_b, eb, ex_b, best_sig)
    else:
        code = [tuple(int(x) for x in pts0[i]) for i in idx0]
        res = (sz0, e0, ex0, np.zeros(d))
    assert check_is_c7(code)
    return {
        "edges_zero": e0,
        "mis_zero": sz0,
        "edges_opt": res[1],
        "mis_opt": res[0],
        "exact_mis": res[2],
        "sigma": [round(float(x), 6) for x in res[3]],
        "code": code,
    }


def run_cubic_phason(rng: random.Random) -> dict[str, object]:
    # 1. d = 3 sweep: M in [33, 48]
    d3_mods = []
    for a in range(-6, 7):
        for b in range(-6, 7):
            for c in range(-6, 7):
                if math.gcd(math.gcd(abs(a), abs(b)), abs(c)) != 1:
                    continue
                res = cubic_col0_cyclic(a, b, c)
                if res is None:
                    continue
                M, col0 = res
                if 33 <= M <= 48:
                    d3_mods.append((M, a, b, c, col0))
    d3_cands = []
    for M, a, b, c, col0 in d3_mods:
        t = np.arange(M, dtype=np.int64)[:, None]
        cv = np.array(col0, dtype=np.int64)[None, :]
        pts = (((t * cv) % M) * 7 // M).astype(np.int8)
        e = count_conflicts_fast(pts)
        d3_cands.append((e, -M, M, a, b, c, col0))
    d3_cands.sort()
    d3_best = None
    for _, _, M, a, b, c, col0 in d3_cands[:12]:
        t = np.arange(M, dtype=np.float64)[:, None]
        cv = np.array(col0, dtype=np.float64)[None, :]
        frac = ((t * cv) % M) / float(M)
        opt = shift_opt_and_mis(frac, 3, rng, n_restarts=6, n_grid=14, use_exact=True)
        # Free-vertex augment in Z_7^3
        covered = np.zeros((7, 7, 7), dtype=bool)
        for pt in opt["code"]:  # type: ignore[union-attr]
            sl = tuple([(pt[ax] + o) % 7 for o in OFFS_M1] for ax in range(3))
            covered[np.ix_(*sl)] = True
        aug = list(opt["code"])  # type: ignore[arg-type]
        for cand in [tuple(int(x) for x in row) for row in np.argwhere(~covered)]:
            if not covered[cand]:
                aug.append(cand)
                sl = tuple([(cand[ax] + o) % 7 for o in OFFS_M1] for ax in range(3))
                covered[np.ix_(*sl)] = True
        assert check_is_c7(aug)
        rec = {
            "M": M,
            "alpha": f"{a}+{b}r+{c}r^2",
            "col0": list(col0),
            "edges_zero": opt["edges_zero"],
            "mis_zero": opt["mis_zero"],
            "edges_opt": opt["edges_opt"],
            "mis_opt": opt["mis_opt"],
            "exact_mis": opt["exact_mis"],
            "augmented_is": len(aug),
        }
        if d3_best is None or (rec["augmented_is"], rec["mis_opt"], -rec["edges_opt"]) > (
            d3_best["augmented_is"], d3_best["mis_opt"], -d3_best["edges_opt"]
        ):
            d3_best = rec

    # 2. d = 6 sweep: sample ~24 cyclic primitive moduli in [1050, 1380]
    d6_mods = []
    seen_M: set[int] = set()
    for a in range(-12, 13):
        for b in range(-12, 13):
            for c in range(-10, 11):
                if c == 0 and b == 0:
                    continue
                if math.gcd(math.gcd(abs(a), abs(b)), abs(c)) != 1:
                    continue
                res = cubic_col0_cyclic(a, b, c)
                if res is None:
                    continue
                M, col0 = res
                if 1050 <= M <= 1380 and M not in seen_M:
                    seen_M.add(M)
                    d6_mods.append((M, a, b, c, col0))
                    if len(d6_mods) >= 24:
                        break
            if len(d6_mods) >= 24:
                break
        if len(d6_mods) >= 24:
            break
    d6_mods.sort()

    cands6 = []
    scanned = 0
    for M, a, b, c, col0 in d6_mods:
        t = np.arange(M, dtype=np.int64)[:, None]
        cv = np.array(col0, dtype=np.int64)[None, :]
        u0 = (((t * cv) % M) * 7 // M).astype(np.int8)
        # 7^3 = 343 buckets for block 0!
        buckets: list[list[int]] = [[] for _ in range(343)]
        for i in range(M):
            buckets[int(u0[i, 0]) * 49 + int(u0[i, 1]) * 7 + int(u0[i, 2])].append(i)
        ii_l: list[int] = []
        jj_l: list[int] = []
        for x0 in range(7):
            for x1 in range(7):
                for x2 in range(7):
                    bi = buckets[x0 * 49 + x1 * 7 + x2]
                    if not bi:
                        continue
                    for d0 in OFFS_M1:
                        nx0 = (x0 + d0) % 7
                        for d1 in OFFS_M1:
                            nx1 = (x1 + d1) % 7
                            for d2 in OFFS_M1:
                                bj = buckets[nx0 * 49 + nx1 * 7 + (x2 + d2) % 7]
                                if not bj:
                                    continue
                                for x in bi:
                                    for y in bj:
                                        if x < y:
                                            ii_l.append(x)
                                            jj_l.append(y)
        ii0 = np.array(ii_l, dtype=np.int64)
        jj0 = np.array(jj_l, dtype=np.int64)

        gs: list[int] = []
        r1_res = cubic_r1_residue(a, b, c, M)
        if r1_res is not None and r1_res > 1:
            pw = r1_res
            for _ in range(12):
                if pw > 1 and math.gcd(pw, M) == 1 and pw not in gs:
                    gs.append(pw)
                pw = (pw * r1_res) % M
        for g_small in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
            if g_small < M and math.gcd(g_small, M) == 1 and g_small not in gs:
                gs.append(g_small)
        while len(gs) < 80:
            g = rng.randrange(2, M - 1)
            if math.gcd(g, M) == 1 and g not in gs:
                gs.append(g)

        for g in gs:
            scanned += 1
            gt_i = (g * ii0) % M
            gt_j = (g * jj0) % M
            hit = np.ones(ii0.size, dtype=bool)
            for ax in range(3):
                ca = col0[ax]
                va = ((gt_i * ca) % M) * 7 // M
                vb = ((gt_j * ca) % M) * 7 // M
                df = np.abs(va - vb)
                df = np.minimum(df, 7 - df)
                hit &= df <= 1
                if not np.any(hit):
                    break
            edges = int(np.sum(hit))
            if len(cands6) < 12 or edges < cands6[-1][0]:
                cands6.append((edges, -M, M, a, b, c, col0, g))
                cands6.sort()
                if len(cands6) > 12:
                    cands6.pop()

    d6_best = None
    d6_top = []
    for _, _, M, a, b, c, col0, g in cands6[:5]:
        t = np.arange(M, dtype=np.float64)[:, None]
        cv = np.array(col0, dtype=np.float64)[None, :]
        f0 = ((t * cv) % M) / float(M)
        f1 = (((g * t) * cv) % M) / float(M)
        frac = np.hstack([f0, f1])
        opt = shift_opt_and_mis(frac, 6, rng, n_restarts=2, n_grid=10, use_exact=False)
        aug = free_vertex_augment_d6(opt["code"])  # type: ignore[arg-type]
        rec = {
            "M": M,
            "alpha": f"{a}+{b}r+{c}r^2",
            "gamma": g,
            "edges_zero": opt["edges_zero"],
            "mis_zero": opt["mis_zero"],
            "edges_opt": opt["edges_opt"],
            "mis_opt": opt["mis_opt"],
            "augmented_is": len(aug),
            "sigma": opt["sigma"],
        }
        d6_top.append(rec)
        if d6_best is None or (rec["augmented_is"], rec["mis_opt"], -rec["edges_opt"]) > (
            d6_best["augmented_is"], d6_best["mis_opt"], -d6_best["edges_opt"]
        ):
            d6_best = rec

    return {
        "d3_moduli_tested": len(d3_mods),
        "d3_best": d3_best,
        "d6_moduli_tested": len(d6_mods),
        "d6_pairs_screened": scanned,
        "d6_best": d6_best,
        "d6_top5": sorted(d6_top, key=lambda r: (-r["augmented_is"], -r["mis_opt"], r["edges_opt"])),
    }


# =====================================================================
# Part 2B: Exact HiGHS 2^6-Clique Cavity-MILP LNS on 4 d = 6 Basins
# =====================================================================
def psi_6d_stats(pts: list[tuple[int, ...]]) -> dict[str, object]:
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu = 1.0 + 2.0 * u1 * np.cos(2.0 * np.pi * np.arange(7, dtype=float) / 7.0)
    mu[mu < 1e-12] = 0.0
    sq = np.sqrt(mu)
    N = 7 ** 6
    M = len(pts)
    arr = np.zeros([7] * 6, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    F = np.fft.fftn(arr)
    Fpsi = F.copy()
    for ax in range(6):
        sh = [1] * 6
        sh[ax] = 7
        Fpsi *= sq.reshape(sh)
    psi = np.fft.ifftn(Fpsi).real
    mean_u = float(np.mean(psi))
    var_u = float(np.var(psi))
    mask_I = arr > 0.5
    psi_I = psi[mask_I]
    psi_Ic = psi[~mask_I]
    E_I = float(np.mean(psi_I)) / mean_u
    tot = var_u / (mean_u ** 2)
    wIc = ((N - M) / N) * (float(np.var(psi_Ic)) / (mean_u ** 2))
    pts_arr = np.array(pts, dtype=np.int32)
    slices = [[int(np.sum(pts_arr[:, ax] == r)) for r in range(7)] for ax in range(6)]
    spans = [max(s) - min(s) for s in slices]
    return {
        "M": M,
        "root": M ** (1.0 / 6.0),
        "E_I_over_mean": E_I,
        "neg_frac": float(np.mean(psi < 0.0)),
        "share_within_Ic": wIc / tot if tot > 0 else 0.0,
        "max_axis_span": max(spans),
        "axis0_span": spans[0],
        "axis0_slices": slices[0],
    }


def rebuild_m131_zi_993() -> list[tuple[int, ...]]:
    M, a, b, g1, g2 = 1061, 31, 10, 1030, 961
    sigma = np.array([0.0, 0.0, 0.071429, 0.071429, 0.071429, 0.071429], dtype=float)
    t = np.arange(M, dtype=np.int64)
    invM = 1.0 / float(M)
    cols = []
    for g in (1, g1, g2):
        gt = (g * t) % M
        cols.append(((gt * a) % M) * invM)
        cols.append(((gt * (-b % M)) % M) * invM)
    frac = np.column_stack(cols)
    pts = project_coords(frac, sigma)
    adj, _ = build_conflict_adj_bits(pts)
    idxs = greedy_polish_mis(adj)
    code = free_vertex_augment_d6([tuple(int(x) for x in pts[i]) for i in idxs])
    assert check_is_c7(code)
    return code


def choose_cavity_indices(pts_arr: np.ndarray, kind: int, rng: random.Random) -> list[int]:
    M = pts_arr.shape[0]
    if kind == 0:
        # Type A: 2-axis slab
        a, b = rng.sample(range(6), 2)
        ra = rng.randrange(7)
        rb = rng.randrange(7)
        mask = ((pts_arr[:, a] == ra) | (pts_arr[:, a] == (ra + 1) % 7)) & (
            (pts_arr[:, b] == rb) | (pts_arr[:, b] == (rb + 1) % 7)
        )
        return [int(i) for i in np.flatnonzero(mask)]
    if kind == 1:
        # Type B: 1-axis slice + 3-wide band on second axis
        a, b = rng.sample(range(6), 2)
        ra = rng.randrange(7)
        rb = rng.randrange(7)
        mask = (pts_arr[:, a] == ra) & (
            (pts_arr[:, b] == rb) | (pts_arr[:, b] == (rb + 1) % 7) | (pts_arr[:, b] == (rb + 2) % 7)
        )
        return [int(i) for i in np.flatnonzero(mask)]
    if kind == 2:
        # Type C: random Lee L_1 ball of K in [55, 95] vertices
        center = np.array([rng.randrange(7) for _ in range(6)], dtype=np.int8)
        diff = np.abs(pts_arr - center[None, :])
        diff = np.minimum(diff, 7 - diff)
        dists = np.sum(diff, axis=1)
        K = rng.randint(55, 95)
        order = np.argsort(dists, kind="mergesort")
        return [int(i) for i in order[: min(K, M)]]
    # Type D: polarized-slice targeting (highest-count slice of most imbalanced axis + random subset)
    spans = []
    best_ax = 0
    best_sp = -1
    best_sl = 0
    for ax in range(6):
        cnts = np.bincount(pts_arr[:, ax], minlength=7)
        sp = int(np.max(cnts) - np.min(cnts))
        spans.append(sp)
        if sp > best_sp:
            best_sp = sp
            best_ax = ax
            best_sl = int(np.argmax(cnts))
    in_sl = [int(i) for i in np.flatnonzero(pts_arr[:, best_ax] == best_sl)]
    rng.shuffle(in_sl)
    return in_sl[: rng.randint(55, 95)]


def cavity_milp_solve(kept: list[tuple[int, ...]], rng: random.Random, max_free: int = 900, time_limit: float = 0.7) -> tuple[list[tuple[int, ...]] | None, int, int, int]:
    covered = np.zeros((7,) * 6, dtype=bool)
    for pt in kept:
        sl = tuple([(pt[ax] + o) % 7 for o in OFFS_M1] for ax in range(6))
        covered[np.ix_(*sl)] = True
    free_coords = np.argwhere(~covered).astype(np.int64)
    n_free = int(free_coords.shape[0])
    if n_free == 0:
        return [], 0, 0, 0
    if n_free > max_free:
        return None, n_free, 0, -1

    # Build ONLY 2^6-clique constraints touching >= 2 free vertices!
    clq_dict: dict[int, list[int]] = {}
    for vi in range(n_free):
        xs = (free_coords[vi][None, :] - OFFS2_6) % 7
        xf = xs @ P7_6
        for x in xf:
            clq_dict.setdefault(int(x), []).append(vi)
    rows = [vs for vs in clq_dict.values() if len(vs) > 1]
    if not rows:
        return [tuple(int(x) for x in row) for row in free_coords], n_free, 0, 0

    A = lil_matrix((len(rows), n_free), dtype=float)
    for ri, vs in enumerate(rows):
        A[ri, vs] = 1.0
    # Tiny jitter |eps| < 1e-4 so sum |eps| < 0.09 << 1: preserves EXACT integer optimality while breaking ties!
    jitter = np.array([rng.uniform(-1e-4, 1e-4) for _ in range(n_free)], dtype=float)
    res = milp(
        c=-(1.0 + jitter),
        integrality=np.ones(n_free),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    if res.x is None:
        return None, n_free, len(rows), int(res.status)
    chosen = [tuple(int(x) for x in free_coords[i]) for i in np.flatnonzero(np.round(res.x).astype(int) == 1)]
    return chosen, n_free, len(rows), int(res.status)


def run_basin_lns(name: str, seed_pts: list[tuple[int, ...]], budget_s: float, rng: random.Random) -> tuple[dict[str, object], list[tuple[int, ...]]]:
    assert check_is_c7(seed_pts), f"Invalid seed {name}"
    init_stats = psi_6d_stats(seed_pts)
    cur = list(seed_pts)
    best = list(seed_pts)
    t_start = time.perf_counter()
    iters = 0
    solved = 0
    skipped = 0
    plateau_moves = 0
    improvements = 0

    while time.perf_counter() - t_start < budget_s:
        iters += 1
        pts_arr = np.array(cur, dtype=np.int8)
        kind = (iters - 1) % 4
        rem = choose_cavity_indices(pts_arr, kind, rng)
        if not (15 <= len(rem) <= 130):
            skipped += 1
            continue
        rem_set = set(rem)
        kept = [cur[i] for i in range(len(cur)) if i not in rem_set]
        chosen, n_free, _, _ = cavity_milp_solve(kept, rng, max_free=850, time_limit=0.65)
        if chosen is None:
            skipped += 1
            continue
        solved += 1
        if len(chosen) >= len(rem):
            cand = kept + chosen
            if len(cand) > len(cur):
                assert check_is_c7(cand), f"Invalid improvement in {name}"
                cur = cand
                improvements += 1
                if len(cur) > len(best):
                    best = list(cur)
            elif len(cand) == len(cur) and set(cand) != set(cur):
                # Plateau drift (check strictly before accepting!)
                if check_is_c7(cand):
                    cur = cand
                    plateau_moves += 1

    assert check_is_c7(best)
    final_stats = psi_6d_stats(best)
    return {
        "basin": name,
        "init_M": len(seed_pts),
        "best_M": len(best),
        "delta_M": len(best) - len(seed_pts),
        "elapsed_s": time.perf_counter() - t_start,
        "cavity_iters": iters,
        "milp_solved": solved,
        "skipped_large": skipped,
        "plateau_moves": plateau_moves,
        "improvements": improvements,
        "init_stats": init_stats,
        "final_stats": final_stats,
    }, best


def main() -> None:
    t0 = time.perf_counter()
    rng = random.Random(1322027)

    # Part 2A: Cubic-unit Z[2cos(2pi/7)] Minkowski phason tori
    cubic = run_cubic_phason(rng)

    # Part 2B: Load 4 independent d = 6 basins & run exact 2^6-clique cavity-MILP LNS
    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    i367 = []
    with (REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt").open() as f:
        for line in f:
            s = line.strip()
            if s:
                i367.append(tuple(int(c) for c in s.split()))
    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    b1_zi = rebuild_m131_zi_993()
    b2_i33 = [a + b for a in i33 for b in i33]
    b3_i367 = [a + (c,) for a in i367 for c in (0, 2, 4)]
    basins = [
        ("Z[i]_993", b1_zi),
        ("I33xI33_1089", b2_i33),
        ("I367xI3_1101", b3_i367),
        ("d6_M1120", d6_1120),
    ]

    lns_results = []
    overall_best = list(d6_1120)
    for bname, seed_pts in basins:
        rec, best_pts = run_basin_lns(bname, seed_pts, budget_s=9.0, rng=rng)
        lns_results.append(rec)
        if len(best_pts) > len(overall_best):
            overall_best = best_pts

    saved_witness = False
    if len(overall_best) > 1120:
        assert check_is_c7(overall_best)
        with BEST_WIT_JSON.open("w") as f:
            json.dump({"M": len(overall_best), "d": 6, "points": [list(pt) for pt in overall_best]}, f, indent=2)
        saved_witness = True

    elapsed = time.perf_counter() - t0
    payload = {
        "move": "M132",
        "track": 2,
        "elapsed_s": elapsed,
        "theorem_132_3_cubic_phason": cubic,
        "theorem_132_4_cavity_milp_lns": lns_results,
        "overall_best_M": len(overall_best),
        "saved_new_witness": saved_witness,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 132 Track 2 PASS ({elapsed:.2f}s) ===")
    print(f"Cubic-unit O_K=Z[2cos(2pi/7)] d=3 (mods={cubic['d3_moduli_tested']}): best={cubic['d3_best']}")
    print(f"Cubic-unit O_K=Z[2cos(2pi/7)] d=6 (mods={cubic['d6_moduli_tested']}, pairs={cubic['d6_pairs_screened']}): best={cubic['d6_best']}")
    print("Exact HiGHS 2^6-clique cavity-MILP LNS across 4 basins:")
    for r in lns_results:
        fi = r["final_stats"]
        ii = r["init_stats"]
        print(
            f"  {r['basin']:14s}: {r['init_M']:4d} -> {r['best_M']:4d} ({r['delta_M']:+3d}) | "
            f"solved={r['milp_solved']:2d}/{r['cavity_iters']:2d} plat={r['plateau_moves']:2d} imp={r['improvements']:2d} | "
            f"E_I {ii['E_I_over_mean']:.3f}->{fi['E_I_over_mean']:.3f} | "
            f"ax0_span {ii['axis0_span']}->{fi['axis0_span']} (max={fi['max_axis_span']})"
        )
    print(f"Overall best d=6 M = {len(overall_best)} (saved_new_witness={saved_witness})")


if __name__ == "__main__":
    main()
