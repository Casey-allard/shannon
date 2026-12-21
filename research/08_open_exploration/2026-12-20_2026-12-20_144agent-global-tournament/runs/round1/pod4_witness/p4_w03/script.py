#!/usr/bin/env python3
"""Anti-Bohr / low-E_add independent-set synthesis in C_7^{boxtimes 4} and C_7^{boxtimes 5}.

Synthesizes exact, verified independent sets across a density sweep at d=4 and d=5:
  - d=4: M in [85, 95, 98, 100, 101, 102, 104, 105, 106, 108]
  - d=5: M in [280, 300, 310, 320, 330, 343, 350, 360, 367]
and compares exact additive energy E_add/|I|^3, Gowers U^3 ratio C_3/|I|^4,
max_{chi!=0} |xhat(chi)|, b-shell Parseval distribution, heavy b=1 F_7-rank,
and heaviest-mode 3-coset Bohr concentration against:
  1. Staged record codes (d=4 M=108, d=5 M=367)
  2. Uniform random M-subset expectations
  3. Exact U^2 Parseval + g + [0,1] KKT water-filling lower bounds.

Also saves exact vertex sets under witnesses/ and writes full results to output.json.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
REC_D4_PATH = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
REC_D5_PATH = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LB_LEAN = 3.258840066218353


def build_graph(d: int):
    N = 7 ** d
    strides = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)
    coords = np.zeros((N, d), dtype=np.int64)
    for k in range(d):
        coords[:, k] = (idx // strides[k]) % 7
    offs = []
    for t in range(3 ** d):
        v = []
        x = t
        for _ in range(d):
            r = x % 3
            v.append(0 if r == 0 else (1 if r == 1 else 6))
            x //= 3
        if any(v):
            offs.append(v)
    offs = np.array(offs, dtype=np.int64)
    nbrs = ((coords[:, None, :] + offs[None, :, :]) % 7) @ strides
    return N, strides, coords, nbrs


def verify_independent_exact(verts: list[list[int]], d: int) -> tuple[bool, int, int]:
    """Independent O(M^2 d) verifier: returns (is_ok, n_dups, n_conflicts)."""
    seen = set()
    dups = 0
    for v in verts:
        if len(v) != d or any(not (0 <= int(c) <= 6) for c in v):
            return False, -1, -1
        t = tuple(int(c) for c in v)
        if t in seen:
            dups += 1
        seen.add(t)
    V = np.array(verts, dtype=np.int64)
    M = len(V)
    conflicts = 0
    for i in range(M):
        diffs = (V[i + 1:] - V[i]) % 7
        adj = np.all((diffs <= 1) | (diffs == 6), axis=1)
        conflicts += int(np.sum(adj))
    return (dups == 0 and conflicts == 0), dups, conflicts


def exact_e_add(verts: list[list[int]], d: int, strides: np.ndarray, N: int) -> int:
    V = np.array(verts, dtype=np.int64)
    sums = ((V[:, None, :] + V[None, :, :]) % 7) @ strides
    cnt = np.bincount(sums.ravel(), minlength=N).astype(np.int64)
    return int(np.sum(cnt * cnt))


def exact_u3_count(verts: list[list[int]], d: int, strides: np.ndarray, N: int) -> int:
    """Exact C_3(I) = sum_{h in Z_7^d} E_add(I cap (I + h))."""
    V = np.array(verts, dtype=np.int64)
    diffs = (V[:, None, :] - V[None, :, :]) % 7
    h_flat = diffs @ strides
    nh_flat = ((7 - diffs) % 7) @ strides
    # h = 0
    sums0 = ((V[:, None, :] + V[None, :, :]) % 7) @ strides
    cnt0 = np.bincount(sums0.ravel(), minlength=N).astype(np.int64)
    total = int(np.sum(cnt0 * cnt0))
    # canonical nonzero h with h_flat < (-h)_flat
    mask = h_flat < nh_flat
    hs = h_flat[mask]
    _, js = np.nonzero(mask)
    order = np.argsort(hs)
    hs = hs[order]
    js = js[order]
    splits = np.flatnonzero(np.diff(hs)) + 1
    groups = np.split(js, splits)
    for g in groups:
        m = len(g)
        if m == 1:
            total += 2
        elif m == 2:
            total += 12  # 7 odd => 2a != 2b => E_add({a,b}) = 6, times 2 for (h,-h)
        else:
            P = V[g]
            sums = ((P[:, None, :] + P[None, :, :]) % 7) @ strides
            cnt = np.bincount(sums.ravel(), minlength=N).astype(np.int64)
            total += 2 * int(np.sum(cnt * cnt))
    return total


def f7_rank(vectors: list[tuple[int, ...]], d: int) -> int:
    if not vectors:
        return 0
    rows = [list(v) for v in vectors]
    r = 0
    for col in range(d):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][col] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][col] % 7, 5, 7)  # Fermat inverse mod 7
        rows[r] = [(x * inv) % 7 for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] % 7 != 0:
                fac = rows[i][col] % 7
                rows[i] = [(rows[i][j] - fac * rows[r][j]) % 7 for j in range(d)]
        r += 1
        if r == d:
            break
    return r


def kkt_l4_floor(d: int, M: int) -> dict:
    """Exact U^2 Parseval + g + [0,1] KKT lower bound on E_add/|I|^3 and max|xhat|."""
    N = 7 ** d
    c1 = 1.0 + 2.0 * np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    g = np.ones((7,) * d)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        g = g * c1.reshape(sh)
    g_flat = g.ravel()[1:]
    S1 = N / M - 1.0
    S2 = N / M - 3.0 ** d

    def solve_a(b: float) -> float:
        lo, hi = -20.0, 20.0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            s = float(np.clip(mid + b * g_flat, 0.0, 1.0).sum())
            if s < S1:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    lo_b, hi_b = -5.0, 5.0
    for _ in range(70):
        mid_b = 0.5 * (lo_b + hi_b)
        a = solve_a(mid_b)
        s2 = float((np.clip(a + mid_b * g_flat, 0.0, 1.0) * g_flat).sum())
        if s2 < S2:
            lo_b = mid_b
        else:
            hi_b = mid_b
    b = 0.5 * (lo_b + hi_b)
    a = solve_a(b)
    p = np.clip(a + b * g_flat, 0.0, 1.0)
    l4 = float(np.sum(p ** 2))
    ea_m3 = (M / N) * (1.0 + l4)
    return {
        "kkt_L4_non_dc_lb": round(l4, 8),
        "kkt_E_add_over_M3_lb": round(ea_m3, 8),
        "kkt_min_max_xhat_lb": round(float(np.sqrt(p.max())), 8),
        "kkt_constraint_err": float(max(abs(p.sum() - S1), abs((p * g_flat).sum() - S2))),
    }


def expected_random_e_add(d: int, M: int) -> float:
    N = 7 ** d
    return float(2 * M * M - M + M * ((M - 1) ** 2) * (M - 2) / (N - 2))


def full_metrics(verts: list[list[int]], d: int, strides: np.ndarray, N: int, label: str) -> dict:
    ok, dups, confs = verify_independent_exact(verts, d)
    M = len(verts)
    arr = np.zeros((7,) * d, dtype=np.float64)
    for v in verts:
        arr[tuple(v)] = 1.0
    f = np.fft.fftn(arr) / M
    p = np.abs(f) ** 2
    non_dc = np.ones((7,) * d, dtype=bool)
    non_dc[(0,) * d] = False
    tot_p = float(p[non_dc].sum())

    # Cross-check sum p * g == 7^d / M
    c1 = 1.0 + 2.0 * np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    g = np.ones((7,) * d)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        g = g * c1.reshape(sh)
    pg_err = abs(float((p * g).sum()) - N / M)

    ea = exact_e_add(verts, d, strides, N)
    ea_fft = (M ** 4 / N) * float((p ** 2).sum())
    ea_err = abs(ea - ea_fft)
    ea_rand = expected_random_e_add(d, M)
    c3 = exact_u3_count(verts, d, strides, N)

    # b-shell shares (b = count of coords in {3, 4})
    grids = np.indices((7,) * d)
    b_arr = np.sum((grids == 3) | (grids == 4), axis=0)
    b_shares = {}
    b_max = {}
    for k in range(d + 1):
        mk = (b_arr == k) & non_dc
        b_shares[f"b{k}"] = round(float(p[mk].sum() / tot_p), 6)
        b_max[f"b{k}"] = round(float(np.sqrt(p[mk].max())) if mk.any() else 0.0, 6)

    # Top modes and heaviest-mode 3-consecutive-coset concentration
    p_nd = p.copy()
    p_nd[(0,) * d] = -1.0
    best_idx = int(np.argmax(p_nd))
    best_chi = tuple(int(x) for x in np.unravel_index(best_idx, (7,) * d))
    max_xhat = float(np.sqrt(p_nd.ravel()[best_idx]))
    # 3 consecutive cosets along best_chi
    V = np.array(verts, dtype=np.int64)
    chi_arr = np.array(best_chi, dtype=np.int64)
    proj = (V @ chi_arr) % 7
    hist = np.bincount(proj, minlength=7)
    max_3coset = int(max(hist[r] + hist[(r + 1) % 7] + hist[(r + 2) % 7] for r in range(7)))
    coset_conc = max_3coset / M

    # Heavy b=1 modes (|xhat| >= 0.35) and top-10 b=1 modes F_7 rank
    b1_mask = (b_arr == 1) & non_dc
    b1_idxs = np.flatnonzero(b1_mask.ravel())
    b1_p = p.ravel()[b1_idxs]
    b1_order = b1_idxs[np.argsort(b1_p)[::-1]]
    heavy_b1_vecs = []
    heavy_b1_035 = 0
    for idx in b1_order:
        amp = float(np.sqrt(p.ravel()[idx]))
        c = tuple(int(x) for x in np.unravel_index(int(idx), (7,) * d))
        if amp >= 0.35:
            heavy_b1_035 += 1
            heavy_b1_vecs.append(c)
    top_b1_vecs = [tuple(int(x) for x in np.unravel_index(int(i), (7,) * d)) for i in b1_order[:20]]
    kkt = kkt_l4_floor(d, M)
    l4_nd = float((p[non_dc] ** 2).sum())

    return {
        "label": label,
        "d": d,
        "M": M,
        "rho": round(M ** (1.0 / d), 6),
        "is_independent": ok,
        "duplicates": dups,
        "conflicts": confs,
        "pg_identity_err": pg_err,
        "e_add_fft_err": ea_err,
        "E_add": ea,
        "E_add_over_M3": round(ea / (M ** 3), 8),
        "E_add_over_E_rand": round(ea / ea_rand, 6),
        "E_add_over_M4_N": round(ea / (M ** 4 / N), 6),
        "E_rand_over_M3": round(ea_rand / (M ** 3), 8),
        "L2_non_dc": round(tot_p, 6),
        "L4_non_dc": round(l4_nd, 6),
        "C3_count": c3,
        "U3_ratio": round(c3 / (M ** 4), 8),
        "U3_over_M8_N4": round(c3 / (M ** 8 / N ** 4), 6),
        "max_xhat": round(max_xhat, 6),
        "heaviest_mode": list(best_chi),
        "heaviest_mode_b": int(b_arr[best_chi]),
        "heaviest_3coset_share": round(coset_conc, 6),
        "b_shell_shares": b_shares,
        "b_shell_max_xhat": b_max,
        "heavy_b1_ge_035_modes": heavy_b1_035,
        "heavy_b1_ge_035_f7_rank": f7_rank(heavy_b1_vecs, d),
        "top20_b1_f7_rank": f7_rank(top_b1_vecs, d),
        **kkt,
    }


def repair_indep(init_sel: list[int], N: int, coords: np.ndarray, nbrs: np.ndarray, steps: int, seed: int) -> tuple[list[int] | None, int]:
    rng = np.random.default_rng(seed)
    sel_arr = np.array(init_sel, dtype=np.int64)
    in_set = np.zeros(N, dtype=np.bool_)
    blocked = np.zeros(N, dtype=np.int32)
    for u in sel_arr:
        in_set[u] = True
        blocked[nbrs[u]] += 1
    n_conf = int(blocked[sel_arr].sum()) // 2
    t_start, t_end = 1.2, 0.12
    log_r = math.log(t_end / t_start)
    for step in range(steps):
        if n_conf == 0:
            return sel_arr.tolist(), step
        T = t_start * math.exp(log_r * (step / max(steps - 1, 1)))
        c_idx = np.flatnonzero(blocked[sel_arr] > 0)
        pos = int(c_idx[rng.integers(len(c_idx))])
        u = int(sel_arr[pos])
        r = rng.random()
        if r < 0.55:
            free = np.flatnonzero((blocked == 0) & (~in_set))
            if len(free) > 0:
                v = int(free[rng.integers(len(free))])
            else:
                low = np.flatnonzero((blocked <= 1) & (~in_set))
                if len(low) > 0:
                    v = int(low[rng.integers(len(low))])
                else:
                    v = int(rng.integers(N))
                    while in_set[v]:
                        v = int(rng.integers(N))
        elif r < 0.85:
            low = np.flatnonzero((blocked <= 1) & (~in_set))
            if len(low) > 0:
                v = int(low[rng.integers(len(low))])
            else:
                v = int(rng.integers(N))
                while in_set[v]:
                    v = int(rng.integers(N))
        else:
            v = int(rng.integers(N))
            while in_set[v]:
                v = int(rng.integers(N))
        bu = int(blocked[u])
        bv = int(blocked[v])
        diff = (coords[u] - coords[v]) % 7
        uv_adj = 1 if np.all((diff <= 1) | (diff == 6)) else 0
        d_conf = (bv - uv_adj) - bu
        if d_conf <= 0 or rng.random() < math.exp(-d_conf / T):
            n_conf += d_conf
            in_set[u] = False
            in_set[v] = True
            blocked[nbrs[u]] -= 1
            blocked[nbrs[v]] += 1
            sel_arr[pos] = v
    return None, n_conf


def sa_eadd(
    init_sel: list[int],
    N: int,
    strides: np.ndarray,
    coords: np.ndarray,
    nbrs: np.ndarray,
    steps: int,
    seed: int,
    t_start: float | None = None,
    t_end: float = 1.0,
    sum_idx: np.ndarray | None = None,
) -> tuple[list[int], int, float]:
    rng = np.random.default_rng(seed)
    M = len(init_sel)
    sel_arr = np.array(init_sel, dtype=np.int64)
    in_set = np.zeros(N, dtype=np.bool_)
    blocked = np.zeros(N, dtype=np.int32)
    for u in sel_arr:
        in_set[u] = True
        blocked[nbrs[u]] += 1
    if sum_idx is not None:
        sums = sum_idx[sel_arr[:, None], sel_arr[None, :]]
    else:
        I_c = coords[sel_arr]
        sums = ((I_c[:, None, :] + I_c[None, :, :]) % 7) @ strides
    r_sum = np.bincount(sums.ravel(), minlength=N).astype(np.int64)
    ea = int(np.sum(r_sum * r_sum))
    best_ea = ea
    best_sel = sel_arr.tolist()
    if t_start is None:
        t_start = 0.04 * M * M
    log_r = math.log(t_end / t_start)
    acc = 0
    for step in range(steps):
        T = t_start * math.exp(log_r * (step / max(steps - 1, 1)))
        pos = int(rng.integers(M))
        u = int(sel_arr[pos])
        if rng.random() < 0.65:
            free = np.flatnonzero((blocked == 0) & (~in_set))
            if len(free) > 0:
                v = int(free[rng.integers(len(free))])
            else:
                nu = nbrs[u]
                cands = nu[blocked[nu] == 1]
                if len(cands) == 0:
                    continue
                v = int(cands[rng.integers(len(cands))])
        else:
            nu = nbrs[u]
            cands = nu[blocked[nu] == 1]
            if len(cands) == 0:
                continue
            v = int(cands[rng.integers(len(cands))])
        if sum_idx is not None:
            os_u = sum_idx[u, sel_arr]
            uu = int(sum_idx[u, u])
            os_v = sum_idx[v, sel_arr]
            vv = int(sum_idx[v, v])
            uv = int(sum_idx[u, v])
        else:
            u_c, v_c = coords[u], coords[v]
            os_u = ((u_c + coords[sel_arr]) % 7) @ strides
            uu = int(((2 * u_c) % 7) @ strides)
            os_v = ((v_c + coords[sel_arr]) % 7) @ strides
            vv = int(((2 * v_c) % 7) @ strides)
            uv = int(((u_c + v_c) % 7) @ strides)
        old_ea = ea
        np.add.at(r_sum, os_u, -2)
        r_sum[uu] += 1
        r_sum[vv] += 1
        np.add.at(r_sum, os_v, 2)
        r_sum[uv] -= 2
        new_ea = int(np.sum(r_sum * r_sum))
        dE = new_ea - old_ea
        if dE <= 0 or rng.random() < math.exp(-dE / T):
            ea = new_ea
            in_set[u] = False
            in_set[v] = True
            blocked[nbrs[u]] -= 1
            blocked[nbrs[v]] += 1
            sel_arr[pos] = v
            acc += 1
            if ea < best_ea:
                best_ea = ea
                best_sel = sel_arr.tolist()
        else:
            r_sum[uv] += 2
            np.add.at(r_sum, os_v, -2)
            r_sum[vv] -= 1
            r_sum[uu] -= 1
            np.add.at(r_sum, os_u, 2)
    return best_sel, best_ea, acc / max(steps, 1)


def ruin_and_recreate(
    init_sel: list[int],
    M_target: int,
    N: int,
    strides: np.ndarray,
    coords: np.ndarray,
    nbrs: np.ndarray,
    cycles: int,
    drop_k: int,
    seed: int,
    sum_idx: np.ndarray | None = None,
) -> tuple[list[int], int]:
    """Escapes high-density Bohr basins by dropping drop_k vertices, walking, and refilling."""
    rng = np.random.default_rng(seed)
    cur = list(init_sel)
    # compute initial E_add
    cur_arr = np.array(cur, dtype=np.int64)
    if sum_idx is not None:
        sums = sum_idx[cur_arr[:, None], cur_arr[None, :]]
    else:
        I_c = coords[cur_arr]
        sums = ((I_c[:, None, :] + I_c[None, :, :]) % 7) @ strides
    r_sum = np.bincount(sums.ravel(), minlength=N).astype(np.int64)
    best_ea = int(np.sum(r_sum * r_sum))
    best_sel = cur.copy()
    cur_ea = best_ea

    for cyc in range(cycles):
        # drop drop_k random vertices
        drop_pos = set(rng.choice(len(cur), size=min(drop_k, len(cur)), replace=False).tolist())
        sub = [cur[i] for i in range(len(cur)) if i not in drop_pos]
        # short feasibility-preserving random walk / slight flatten
        sub, _, _ = sa_eadd(sub, N, strides, coords, nbrs, steps=3000, seed=seed + 1000 * cyc + 1, t_start=0.08 * M_target * M_target, t_end=20.0, sum_idx=sum_idx)
        # greedily refill back to M_target using blocked + low dE_add
        in_set = np.zeros(N, dtype=np.bool_)
        blocked = np.zeros(N, dtype=np.int32)
        for u in sub:
            in_set[u] = True
            blocked[nbrs[u]] += 1
        sub_arr = np.array(sub, dtype=np.int64)
        if sum_idx is not None:
            ss = sum_idx[sub_arr[:, None], sub_arr[None, :]]
        else:
            Ic = coords[sub_arr]
            ss = ((Ic[:, None, :] + Ic[None, :, :]) % 7) @ strides
        rs = np.bincount(ss.ravel(), minlength=N).astype(np.int64)
        while len(sub) < M_target:
            free = np.flatnonzero((blocked == 0) & (~in_set))
            if len(free) == 0:
                break
            cands = free if len(free) <= 48 else rng.choice(free, size=48, replace=False)
            Ic = coords[sub]
            Cc = coords[cands]
            if sum_idx is not None:
                c_sums = sum_idx[cands[:, None], np.array(sub, dtype=np.int64)[None, :]]
                two_v = sum_idx[cands, cands]
            else:
                c_sums = ((Cc[:, None, :] + Ic[None, :, :]) % 7) @ strides
                two_v = ((2 * Cc) % 7) @ strides
            deltas = 4 * rs[c_sums].sum(axis=1) + 2 * rs[two_v]
            # soft selection among top 3 lowest dE_add
            order = np.argsort(deltas)
            pick = int(cands[order[int(rng.integers(min(3, len(order))))]])
            if sum_idx is not None:
                add_s = sum_idx[pick, np.array(sub, dtype=np.int64)]
                pp = int(sum_idx[pick, pick])
            else:
                pc = coords[pick]
                add_s = ((pc + Ic) % 7) @ strides
                pp = int(((2 * pc) % 7) @ strides)
            np.add.at(rs, add_s, 2)
            rs[pp] += 1
            sub.append(pick)
            in_set[pick] = True
            blocked[nbrs[pick]] += 1
        if len(sub) < M_target:
            # try repair from sub + random free/low-conflict vertices
            needed = M_target - len(sub)
            rem = np.flatnonzero(~in_set)
            extra = rng.choice(rem, size=needed, replace=False).tolist()
            repaired, _ = repair_indep(sub + extra, N, coords, nbrs, steps=20000, seed=seed + 1000 * cyc + 2)
            if repaired is None:
                continue
            sub = repaired
        cand_sel, cand_ea, _ = sa_eadd(sub, N, strides, coords, nbrs, steps=4000, seed=seed + 1000 * cyc + 3, t_start=0.02 * M_target * M_target, t_end=1.0, sum_idx=sum_idx)
        if cand_ea < best_ea:
            best_ea = cand_ea
            best_sel = cand_sel
        if cand_ea <= cur_ea or rng.random() < 0.25:
            cur = cand_sel
            cur_ea = cand_ea
    return best_sel, best_ea


def polish_max_xhat(init_sel: list[int], d: int, N: int, coords: np.ndarray, nbrs: np.ndarray, steps: int, seed: int) -> tuple[list[int], float]:
    """Direct L_infty Fourier polishing (minimizing max_{chi!=0} |xhat(chi)|) via exact FFT."""
    rng = np.random.default_rng(seed)
    M = len(init_sel)
    sel_arr = np.array(init_sel, dtype=np.int64)
    in_set = np.zeros(N, dtype=np.bool_)
    blocked = np.zeros(N, dtype=np.int32)
    arr = np.zeros((7,) * d, dtype=np.float64)
    for u in sel_arr:
        in_set[u] = True
        blocked[nbrs[u]] += 1
        arr[tuple(coords[u])] = 1.0

    def cur_mx():
        f = np.fft.fftn(arr) / M
        p = np.abs(f).ravel()[1:]
        return float(p.max())

    mx = cur_mx()
    best_mx = mx
    best_sel = sel_arr.tolist()
    for step in range(steps):
        pos = int(rng.integers(M))
        u = int(sel_arr[pos])
        if rng.random() < 0.7:
            free = np.flatnonzero((blocked == 0) & (~in_set))
            if len(free) == 0:
                continue
            v = int(free[rng.integers(len(free))])
        else:
            nu = nbrs[u]
            cands = nu[blocked[nu] == 1]
            if len(cands) == 0:
                continue
            v = int(cands[rng.integers(len(cands))])
        uc = tuple(coords[u])
        vc = tuple(coords[v])
        arr[uc] = 0.0
        arr[vc] = 1.0
        nmx = cur_mx()
        # greedy + tiny temperature
        T = 0.005 * (1.0 - step / max(steps, 1))
        if nmx <= mx or (T > 0 and rng.random() < math.exp(-(nmx - mx) / T)):
            mx = nmx
            in_set[u] = False
            in_set[v] = True
            blocked[nbrs[u]] -= 1
            blocked[nbrs[v]] += 1
            sel_arr[pos] = v
            if mx < best_mx:
                best_mx = mx
                best_sel = sel_arr.tolist()
        else:
            arr[vc] = 0.0
            arr[uc] = 1.0
    return best_sel, best_mx


def algebraic_quadratic_seed(d: int, N: int, coords: np.ndarray, nbrs: np.ndarray, seed: int) -> list[int]:
    """Tests a quadratic-phase curve x_d = Q(x_1,...,x_{d-1}) mod 7, extracts maximal indep subset."""
    rng = np.random.default_rng(seed)
    dm = d - 1
    best_sel = []
    for _ in range(40):
        A = rng.integers(0, 7, size=(dm, dm))
        b = rng.integers(0, 7, size=dm)
        c = int(rng.integers(0, 7))
        # Generate graph points
        pts = []
        for x in coords[::7]:
            xm = x[:dm]
            y = int((xm @ A @ xm + b @ xm + c) % 7)
            pts.append(int(np.dot(np.append(xm, y), np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int64))))
        # Greedy independent subset of pts + random greedy completion
        rng.shuffle(pts)
        blocked = np.zeros(N, dtype=np.bool_)
        sel = []
        for u in pts:
            if not blocked[u]:
                sel.append(u)
                blocked[u] = True
                blocked[nbrs[u]] = True
        rem = np.flatnonzero(~blocked)
        rng.shuffle(rem)
        for u in rem:
            u = int(u)
            if not blocked[u]:
                sel.append(u)
                blocked[u] = True
                blocked[nbrs[u]] = True
        if len(sel) > len(best_sel):
            best_sel = sel
    return best_sel


def save_witness(out_dir: Path, name: str, verts: list[list[int]], metrics: dict) -> str:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{name}.json"
    payload = {
        "name": name,
        "d": metrics["d"],
        "size": metrics["M"],
        "is_independent": metrics["is_independent"],
        "metrics": metrics,
        "vertices": sorted(verts),
    }
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return str(path.relative_to(HERE))


def sel_to_verts(sel: list[int], coords: np.ndarray) -> list[list[int]]:
    return [[int(c) for c in coords[u]] for u in sel]


def main() -> None:
    t_global = time.time()
    wdir = HERE / "witnesses"
    wdir.mkdir(parents=True, exist_ok=True)

    # Sanity-check our metric functions on C_7^1 (M=3) and C_5^2 (M=5)
    st1 = np.array([1], dtype=np.int64)
    c7_1_verts = [[0], [2], [4]]
    ea1 = exact_e_add(c7_1_verts, 1, st1, 7)
    c3_1 = exact_u3_count(c7_1_verts, 1, st1, 7)
    assert ea1 == 19 and c3_1 == 33, f"C7^1 calibration failed: E_add={ea1}, C3={c3_1}"

    # Load staged records
    rec4_verts = json.loads(REC_D4_PATH.read_text(encoding="utf-8"))["vertices"]
    rec5_verts = json.loads(REC_D5_PATH.read_text(encoding="utf-8"))["vertices"]

    N4, st4, co4, nb4 = build_graph(4)
    sum4 = ((co4[:, None, :] + co4[None, :, :]) % 7) @ st4
    rec4_sel = [int(np.array(v, dtype=np.int64) @ st4) for v in rec4_verts]

    N5, st5, co5, nb5 = build_graph(5)
    rec5_sel = [int(np.array(v, dtype=np.int64) @ st5) for v in rec5_verts]

    results = {
        "calibration": {
            "C7_1_M3_E_add": ea1,
            "C7_1_M3_E_add_over_M3": ea1 / 27.0,
            "C7_1_M3_C3": c3_1,
            "C7_1_M3_U3_ratio": c3_1 / 81.0,
            "vartheta_C7": VARTHETA_C7,
            "theta_C7_lean_lb": THETA_LB_LEAN,
        },
        "staged_records": {},
        "d4_frontier": [],
        "d5_frontier": [],
        "d4_max_xhat_polished": [],
        "d5_max_xhat_polished": [],
        "algebraic_quadratic_seeds": [],
        "saved_files": [],
    }

    rec4_m = full_metrics(rec4_verts, 4, st4, N4, "staged_record_d4_M108")
    rec5_m = full_metrics(rec5_verts, 5, st5, N5, "staged_record_d5_M367")
    results["staged_records"]["d4_108"] = rec4_m
    results["staged_records"]["d5_367"] = rec5_m

    # === Algebraic quadratic seeds ===
    for d, N, st, co, nb in [(4, N4, st4, co4, nb4), (5, N5, st5, co5, nb5)]:
        qsel = algebraic_quadratic_seed(d, N, co, nb, seed=777 + d)
        qm = full_metrics(sel_to_verts(qsel, co), d, st, N, f"alg_quadratic_d{d}_M{len(qsel)}")
        results["algebraic_quadratic_seeds"].append(qm)
        results["saved_files"].append(save_witness(wdir, f"alg_quad_d{d}_M{len(qsel)}", sel_to_verts(qsel, co), qm))

    # === d=4 Frontier ===
    rng = np.random.default_rng(20261220)
    d4_specs = [
        (85, "random", 25000, 0, 0),
        (95, "random", 40000, 0, 0),
        (98, "random", 40000, 0, 0),
        (100, "random", 45000, 0, 0),
        (101, "random", 45000, 0, 0),
        (102, "random", 45000, 8, 2),
        (104, "subsample", 45000, 14, 3),
        (105, "subsample", 40000, 14, 3),
        (106, "subsample", 35000, 12, 3),
        (108, "record", 40000, 10, 3),
    ]
    for M, mode, sa_steps, rr_cycles, drop_k in d4_specs:
        seed_base = 10000 + M
        init = None
        source = mode
        if mode == "random":
            for attempt in range(3):
                r_init = rng.choice(N4, size=M, replace=False).tolist()
                cand, _ = repair_indep(r_init, N4, co4, nb4, steps=150000, seed=seed_base + attempt)
                if cand is not None:
                    init = cand
                    break
            if init is None:
                source = "subsample_fallback"
                init = rng.choice(rec4_sel, size=M, replace=False).tolist()
        elif mode == "subsample":
            init = rng.choice(rec4_sel, size=M, replace=False).tolist()
        else:
            init = rec4_sel.copy()

        best_sel, best_ea, _ = sa_eadd(init, N4, st4, co4, nb4, steps=sa_steps, seed=seed_base + 50, sum_idx=sum4)
        # Also try a second start from subsampled record for M=100,101,102!
        if M in (100, 101, 102):
            sub_init = rng.choice(rec4_sel, size=M, replace=False).tolist()
            s2, ea2, _ = sa_eadd(sub_init, N4, st4, co4, nb4, steps=sa_steps, seed=seed_base + 99, sum_idx=sum4)
            if ea2 < best_ea:
                best_sel, best_ea = s2, ea2
                source = "subsample_beat_random"
        if rr_cycles > 0:
            rr_sel, rr_ea = ruin_and_recreate(best_sel, M, N4, st4, co4, nb4, cycles=rr_cycles, drop_k=drop_k, seed=seed_base + 200, sum_idx=sum4)
            if rr_ea < best_ea:
                best_sel, best_ea = rr_sel, rr_ea

        verts = sel_to_verts(best_sel, co4)
        met = full_metrics(verts, 4, st4, N4, f"d4_M{M}_low_eadd")
        met["source_strategy"] = source
        results["d4_frontier"].append(met)
        results["saved_files"].append(save_witness(wdir, f"d4_M{M}_low_eadd", verts, met))

        # Direct max|xhat| anti-Bohr polishing at key sizes
        if M in (95, 100, 102):
            p_sel, _ = polish_max_xhat(best_sel, 4, N4, co4, nb4, steps=3000, seed=seed_base + 300)
            p_verts = sel_to_verts(p_sel, co4)
            p_met = full_metrics(p_verts, 4, st4, N4, f"d4_M{M}_min_xhat")
            results["d4_max_xhat_polished"].append(p_met)
            results["saved_files"].append(save_witness(wdir, f"d4_M{M}_min_xhat", p_verts, p_met))

    # === d=5 Frontier ===
    d5_specs = [
        (280, "random", 20000, 0, 0),
        (300, "random", 25000, 0, 0),
        (310, "random", 25000, 0, 0),
        (320, "random", 25000, 4, 2),
        (330, "subsample", 25000, 5, 3),
        (343, "subsample", 25000, 5, 3),
        (350, "subsample", 20000, 4, 3),
        (360, "subsample", 18000, 3, 2),
        (367, "record", 18000, 3, 2),
    ]
    for M, mode, sa_steps, rr_cycles, drop_k in d5_specs:
        seed_base = 20000 + M
        init = None
        source = mode
        if mode == "random":
            for attempt in range(2):
                r_init = rng.choice(N5, size=M, replace=False).tolist()
                cand, _ = repair_indep(r_init, N5, co5, nb5, steps=150000, seed=seed_base + attempt)
                if cand is not None:
                    init = cand
                    break
            if init is None:
                source = "subsample_fallback"
                init = rng.choice(rec5_sel, size=M, replace=False).tolist()
        elif mode == "subsample":
            init = rng.choice(rec5_sel, size=M, replace=False).tolist()
        else:
            init = rec5_sel.copy()

        best_sel, best_ea, _ = sa_eadd(init, N5, st5, co5, nb5, steps=sa_steps, seed=seed_base + 50, sum_idx=None)
        if M in (320, 330):
            sub_init = rng.choice(rec5_sel, size=M, replace=False).tolist()
            s2, ea2, _ = sa_eadd(sub_init, N5, st5, co5, nb5, steps=sa_steps, seed=seed_base + 99, sum_idx=None)
            if ea2 < best_ea:
                best_sel, best_ea = s2, ea2
                source = "subsample_beat_random"
        if rr_cycles > 0:
            rr_sel, rr_ea = ruin_and_recreate(best_sel, M, N5, st5, co5, nb5, cycles=rr_cycles, drop_k=drop_k, seed=seed_base + 200, sum_idx=None)
            if rr_ea < best_ea:
                best_sel, best_ea = rr_sel, rr_ea

        verts = sel_to_verts(best_sel, co5)
        met = full_metrics(verts, 5, st5, N5, f"d5_M{M}_low_eadd")
        met["source_strategy"] = source
        results["d5_frontier"].append(met)
        results["saved_files"].append(save_witness(wdir, f"d5_M{M}_low_eadd", verts, met))

        if M in (300, 320):
            p_sel, _ = polish_max_xhat(best_sel, 5, N5, co5, nb5, steps=600, seed=seed_base + 300)
            p_verts = sel_to_verts(p_sel, co5)
            p_met = full_metrics(p_verts, 5, st5, N5, f"d5_M{M}_min_xhat")
            results["d5_max_xhat_polished"].append(p_met)
            results["saved_files"].append(save_witness(wdir, f"d5_M{M}_min_xhat", p_verts, p_met))

    # Global verification invariant: every single witness must be conflict-free and match identities
    all_entries = (
        [rec4_m, rec5_m]
        + results["algebraic_quadratic_seeds"]
        + results["d4_frontier"]
        + results["d5_frontier"]
        + results["d4_max_xhat_polished"]
        + results["d5_max_xhat_polished"]
    )
    all_ok = all(e["is_independent"] and e["pg_identity_err"] < 1e-10 and e["e_add_fft_err"] < 1e-6 for e in all_entries)
    results["all_verified"] = bool(all_ok)
    results["total_runtime_seconds"] = round(time.time() - t_global, 3)

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    # Compact console summary
    print(f"ALL_VERIFIED={all_ok} runtime={results['total_runtime_seconds']}s")
    print(f"REC d4 M=108: E/M3={rec4_m['E_add_over_M3']:.5f} U3={rec4_m['U3_ratio']:.6f} mx={rec4_m['max_xhat']:.4f} 3c={rec4_m['heaviest_3coset_share']:.3f} b1={rec4_m['b_shell_shares']['b1']:.3f}")
    for e in results["d4_frontier"]:
        print(f"d4 M={e['M']:3d} ({e['source_strategy']:<21}): E/M3={e['E_add_over_M3']:.5f} (xR={e['E_add_over_E_rand']:.3f}) U3={e['U3_ratio']:.6f} L4={e['L4_non_dc']:.3f} mx={e['max_xhat']:.4f} 3c={e['heaviest_3coset_share']:.3f} b1={e['b_shell_shares']['b1']:.3f} rk={e['heavy_b1_ge_035_f7_rank']}")
    for e in results["d4_max_xhat_polished"]:
        print(f"d4*M={e['M']:3d} (min_xhat             ): E/M3={e['E_add_over_M3']:.5f} (xR={e['E_add_over_E_rand']:.3f}) U3={e['U3_ratio']:.6f} L4={e['L4_non_dc']:.3f} mx={e['max_xhat']:.4f} 3c={e['heaviest_3coset_share']:.3f}")
    print(f"REC d5 M=367: E/M3={rec5_m['E_add_over_M3']:.5f} U3={rec5_m['U3_ratio']:.6f} mx={rec5_m['max_xhat']:.4f} 3c={rec5_m['heaviest_3coset_share']:.3f} b1={rec5_m['b_shell_shares']['b1']:.3f}")
    for e in results["d5_frontier"]:
        print(f"d5 M={e['M']:3d} ({e['source_strategy']:<21}): E/M3={e['E_add_over_M3']:.5f} (xR={e['E_add_over_E_rand']:.3f}) U3={e['U3_ratio']:.6f} L4={e['L4_non_dc']:.3f} mx={e['max_xhat']:.4f} 3c={e['heaviest_3coset_share']:.3f} b1={e['b_shell_shares']['b1']:.3f} rk={e['heavy_b1_ge_035_f7_rank']}")
    for e in results["d5_max_xhat_polished"]:
        print(f"d5*M={e['M']:3d} (min_xhat             ): E/M3={e['E_add_over_M3']:.5f} (xR={e['E_add_over_E_rand']:.3f}) U3={e['U3_ratio']:.6f} L4={e['L4_non_dc']:.3f} mx={e['max_xhat']:.4f} 3c={e['heaviest_3coset_share']:.3f}")


if __name__ == "__main__":
    main()
