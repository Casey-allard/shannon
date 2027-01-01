#!/usr/bin/env python3
"""Move 133 Track 2 verifier:
  - Theorem 133.3 (d = 4 Cross-Pollination Calibration, cold random seeds [7, 42, 133]):
      Head-to-head comparison of (a) min s=1 var BLS, (b) min s=u_1 var BLS,
      (c) neutral BLS, and (d) Hybrid (neutral BLS + fault-line/u1-defect-targeted 2^4-clique cavity-MILP).
  - Theorem 133.4 (Expanded Cubic-Unit O_K = Z[2cos(2pi/7)] Shifted Sweep on d = 6):
      60 distinct cyclic primitive moduli in M in [1050, 1450], 7^3 bucket screen,
      shift-opt + greedy/1-to-2 polish + 7^6 free-vertex augmentation.
  - Theorem 133.5 (Cross-Pollinated d = 6 Hybrid: Fast Neutral BLS + Targeted 2^6-Clique Cavity-MILP):
      4 independent basins (Z[i]_993, best expanded O_K, I_367 x I_3, d6_M1120) targeting
      (1) m == 1 fault-line clusters, (2) |m_{u_1} - 1| Lovasz-defect hotspots, and (3) max_m knots.
      Every returned code verified independently pairwise in C_7^d!
"""
from __future__ import annotations

import json
import math
import random
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"
BEST_WIT_JSON = CAMPAIGN_DIR / "data" / "d6_best_witness.json"

U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
OFFS_M1 = (-1, 0, 1)

# d = 4 constants
N4 = 7 ** 4
P7_4 = np.array([343, 49, 7, 1], dtype=np.int64)
COORDS4 = np.array(np.unravel_index(np.arange(N4), (7,) * 4)).T.astype(np.int64)
OFFS2_4 = np.array(np.unravel_index(np.arange(16), (2,) * 4)).T.astype(np.int64)
B4_OFF = np.array(np.unravel_index(np.arange(81), (3,) * 4)).T - 1
B4_OFF = B4_OFF[np.any(B4_OFF != 0, axis=1)]
B4_W = [U1_7 ** int(h) for h in np.sum(np.abs(B4_OFF), axis=1)]
NB4_ARR = ((COORDS4[:, None, :] + B4_OFF[None, :, :]) % 7) @ P7_4
NB4 = [tuple(row.tolist()) for row in NB4_ARR]
NB4_SETS = [set(row.tolist()) for row in NB4_ARR]
NB4_W = [tuple((int(NB4_ARR[i, j]), B4_W[j]) for j in range(80)) for i in range(N4)]
NB4_WD = [{int(NB4_ARR[i, j]): B4_W[j] for j in range(80)} for i in range(N4)]

# d = 6 constants
N6 = 7 ** 6
P7_6 = np.array([7 ** 5, 7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)
OFFS2_6 = np.array(np.unravel_index(np.arange(64), (2,) * 6)).T.astype(np.int64)
B6_OFF = np.array(np.unravel_index(np.arange(729), (3,) * 6)).T - 1
B6_OFF = B6_OFF[np.any(B6_OFF != 0, axis=1)].astype(np.int64)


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


def cavity_milp_generic(
    free_coords: np.ndarray,
    d: int,
    rng: random.Random,
    max_free: int = 850,
    time_limit: float = 0.55,
) -> list[tuple[int, ...]] | None:
    n_free = int(free_coords.shape[0])
    if n_free == 0:
        return []
    if n_free > max_free:
        return None
    offs2 = OFFS2_4 if d == 4 else OFFS2_6
    p7 = P7_4 if d == 4 else P7_6
    clq_dict: dict[int, list[int]] = {}
    for vi in range(n_free):
        xs = (free_coords[vi][None, :] - offs2) % 7
        xf = xs @ p7
        for x in xf:
            clq_dict.setdefault(int(x), []).append(vi)
    rows = [vs for vs in clq_dict.values() if len(vs) > 1]
    if not rows:
        return [tuple(int(x) for x in row) for row in free_coords]
    A = lil_matrix((len(rows), n_free), dtype=float)
    for ri, vs in enumerate(rows):
        A[ri, vs] = 1.0
    jitter = np.array([rng.uniform(-1e-4, 1e-4) for _ in range(n_free)], dtype=float)
    res = milp(
        c=-(1.0 + jitter),
        integrality=np.ones(n_free),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    if res.x is None:
        return None
    return [tuple(int(x) for x in free_coords[i]) for i in np.flatnonzero(np.round(res.x).astype(int) == 1)]


# =====================================================================
# Part 2A: d = 4 Head-to-Head Calibration (4 modes x 3 cold seeds)
# =====================================================================
def run_4d_mode(mode: str, seed: int, time_limit: float = 3.5) -> dict[str, object]:
    rng = random.Random(seed)
    t0 = time.perf_counter()
    order = list(range(N4))
    rng.shuffle(order)
    in_set = [False] * N4
    blocked = [0] * N4
    mu1 = [0.0] * N4
    ind: list[int] = []
    for u in order:
        if blocked[u] == 0:
            in_set[u] = True
            ind.append(u)
            mu1[u] += 1.0
            for w, wt in NB4_W[u]:
                blocked[w] += 1
                mu1[w] += wt
    tight_list: list[int] = []
    tight_pos = [-1] * N4
    for v in range(N4):
        if not in_set[v] and blocked[v] == 1:
            tight_pos[v] = len(tight_list)
            tight_list.append(v)

    def add_tight(v: int) -> None:
        if tight_pos[v] == -1:
            tight_pos[v] = len(tight_list)
            tight_list.append(v)

    def rem_tight(v: int) -> None:
        pos = tight_pos[v]
        if pos != -1:
            last = tight_list.pop()
            if pos < len(tight_list):
                tight_list[pos] = last
                tight_pos[last] = pos
            tight_pos[v] = -1

    def add_v(v: int) -> None:
        in_set[v] = True
        ind.append(v)
        rem_tight(v)
        mu1[v] += 1.0
        for w, wt in NB4_W[v]:
            b = blocked[w]
            blocked[w] = b + 1
            mu1[w] += wt
            if b == 0 and not in_set[w]:
                add_tight(w)
            elif b == 1:
                rem_tight(w)

    def rem_v(u: int) -> None:
        in_set[u] = False
        ind.remove(u)
        mu1[u] -= 1.0
        if blocked[u] == 1:
            add_tight(u)
        for w, wt in NB4_W[u]:
            b = blocked[w]
            blocked[w] = b - 1
            mu1[w] -= wt
            if b == 2 and not in_set[w]:
                add_tight(w)
            elif b == 1:
                rem_tight(w)

    def eval_s1(u: int, v: int) -> tuple[int, int]:
        dE = 0
        fc = 0
        sv = NB4_SETS[v]
        su = NB4_SETS[u]
        for w in NB4[u]:
            if w != v and w not in sv:
                m = blocked[w]
                dE += 1 - 2 * m
                if m == 1:
                    fc += 1
        for w in NB4[v]:
            if w != u and w not in su:
                dE += 1 + 2 * blocked[w]
        return dE, fc

    def eval_u1(u: int, v: int) -> tuple[float, int]:
        dE = 0.0
        fc = 0
        dv_map = NB4_WD[v]
        du_map = NB4_WD[u]
        d = dv_map[u] - 1.0
        dE += d * (2.0 * mu1[u] + d)
        d = 1.0 - du_map[v]
        dE += d * (2.0 * mu1[v] + d)
        for w, wu in NB4_W[u]:
            if w == v:
                continue
            wv = dv_map.get(w, 0.0)
            if wv == 0.0:
                if blocked[w] == 1:
                    fc += 1
                dE += (-wu) * (2.0 * mu1[w] - wu)
            else:
                d = wv - wu
                if d != 0.0:
                    dE += d * (2.0 * mu1[w] + d)
        for w, wv in NB4_W[v]:
            if w == u or w in du_map:
                continue
            dE += wv * (2.0 * mu1[w] + wv)
        return dE, fc

    best_ind = list(ind)
    tabu = [0] * N4
    step = 0
    last_imp = 0
    milp_calls = 0
    milp_imps = 0

    while time.perf_counter() - t0 < time_limit:
        step += 1
        if not tight_list:
            break
        n_samp = min(10, len(tight_list))
        best_cand = None
        best_sc: tuple[int, float] = (1, 1e18)
        for _ in range(n_samp):
            v = tight_list[rng.randrange(len(tight_list))]
            if tabu[v] > step:
                continue
            u = next(w for w in NB4[v] if in_set[w])
            if mode == "min_s1":
                de, fc = eval_s1(u, v)
                sc = (0 if fc > 0 else 1, float(de))
            elif mode == "min_u1":
                de_f, fc = eval_u1(u, v)
                sc = (0 if fc > 0 else 1, de_f)
            else:
                # neutral or hybrid: check immediate 1-2 gain only!
                sv = NB4_SETS[v]
                fc = sum(1 for w in NB4[u] if w != v and w not in sv and blocked[w] == 1)
                sc = (0 if fc > 0 else 1, 0.0)
            if sc < best_sc:
                best_sc = sc
                best_cand = (u, v)
                if fc > 0:
                    break
        if best_cand is None:
            v = tight_list[rng.randrange(len(tight_list))]
            u = next(w for w in NB4[v] if in_set[w])
        else:
            u, v = best_cand
        rem_v(u)
        add_v(v)
        tabu[u] = step + rng.randint(8, 18)

        free_cands = [w for w in NB4[u] if not in_set[w] and blocked[w] == 0]
        if free_cands:
            rng.shuffle(free_cands)
            for w in free_cands:
                if not in_set[w] and blocked[w] == 0:
                    add_v(w)
            if len(ind) > len(best_ind):
                best_ind = list(ind)
                last_imp = step
                if len(best_ind) >= 108:
                    break

        if mode == "hybrid" and step % 2000 == 0 and len(best_ind) < 108:
            # Fault-line (m==1) / |m_{u1}-1| / knot (m>=6) targeted exact 2^4-clique cavity-MILP!
            milp_calls += 1
            t_pick = milp_calls % 3
            if t_pick == 0:
                cands_w = [w for w in range(N4) if not in_set[w] and blocked[w] == 1]
            elif t_pick == 1:
                cands_w = sorted([w for w in range(N4) if not in_set[w]], key=lambda w: -abs(mu1[w] - 1.0))[:60]
            else:
                cands_w = sorted([w for w in range(N4) if not in_set[w]], key=lambda w: -blocked[w])[:60]
            wc = COORDS4[cands_w[rng.randrange(len(cands_w))]] if cands_w else COORDS4[ind[rng.randrange(len(ind))]]
            # Remove 28..45 closest vertices in ind
            dists = [(int(np.sum(np.minimum(np.abs(COORDS4[x] - wc), 7 - np.abs(COORDS4[x] - wc)))), x) for x in ind]
            dists.sort()
            k_rem = rng.randint(28, 46)
            rem_list = [x for _, x in dists[:k_rem]]
            for r in rem_list:
                rem_v(r)
            free_idx = [w for w in range(N4) if not in_set[w] and blocked[w] == 0]
            sol = cavity_milp_generic(COORDS4[free_idx], 4, rng, max_free=500, time_limit=0.45)
            if sol is not None and len(sol) >= len(rem_list):
                for pt in sol:
                    add_v(int(pt[0] * 343 + pt[1] * 49 + pt[2] * 7 + pt[3]))
                if len(ind) > len(best_ind):
                    best_ind = list(ind)
                    last_imp = step
                    milp_imps += 1
                    if len(best_ind) >= 108:
                        break
            else:
                # Restore original rem_list
                for r in rem_list:
                    add_v(r)
        elif mode != "hybrid" and step - last_imp >= 2500:
            last_imp = step
            sc = COORDS4[ind[rng.randrange(len(ind))]]
            dists = [(int(np.sum(np.minimum(np.abs(COORDS4[x] - sc), 7 - np.abs(COORDS4[x] - sc)))) + rng.uniform(0, 1.5), x) for x in ind]
            dists.sort()
            for _, r in dists[: rng.randint(3, 5)]:
                rem_v(r)
                tabu[r] = step + rng.randint(12, 25)
            free_all = [w for w in range(N4) if not in_set[w] and blocked[w] == 0]
            rng.shuffle(free_all)
            for w in free_all:
                if blocked[w] == 0:
                    add_v(w)
            if len(ind) > len(best_ind):
                best_ind = list(ind)
                if len(best_ind) >= 108:
                    break

    pts = [tuple(int(c) for c in COORDS4[i]) for i in best_ind]
    assert check_is_c7(pts) and len(pts) <= 108
    # Compute final stats on best_ind
    bm_arr = np.zeros(N4, dtype=np.int32)
    bmu1_arr = np.zeros(N4, dtype=np.float64)
    in_m = np.zeros(N4, dtype=bool)
    in_m[best_ind] = True
    for u in best_ind:
        bm_arr[NB4_ARR[u]] += 1
        bmu1_arr[u] += 1.0
        for w, wt in NB4_W[u]:
            bmu1_arr[w] += wt
    bm = bm_arr[~in_m]
    bu = bmu1_arr[~in_m]
    return {
        "mode": mode,
        "seed": seed,
        "best_M": len(best_ind),
        "steps": step,
        "milp_calls": milp_calls,
        "milp_imps": milp_imps,
        "var_m": float(np.var(bm)),
        "u1_var": float(np.var(bu)),
        "m1_count": int(np.sum(bm == 1)),
        "max_m": int(np.max(bm)),
    }


# =====================================================================
# Part 2B: Expanded Cubic-Unit O_K = Z[2cos(2pi/7)] Shifted Sweep (d = 6)
# =====================================================================
def mul_mat_cubic(a: int, b: int, c: int) -> list[list[int]]:
    return [[a, c, b - c], [b, a + 2 * c, 2 * b - c], [c, b - c, a - b + 3 * c]]


def det_and_adj_3x3(A: list[list[int]]) -> tuple[int, list[list[int]]]:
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
    return det, [[c00, c10, c20], [c01, c11, c21], [c02, c12, c22]]


def count_conflicts_6d(pts_arr: np.ndarray) -> int:
    H = np.zeros((7,) * 6, dtype=np.int32)
    np.add.at(H, tuple(pts_arr[:, ax] for ax in range(6)), 1)
    N = H
    for ax in range(6):
        N = N + np.roll(N, 1, axis=ax) + np.roll(N, -1, axis=ax)
    return int((int(np.sum(H * N)) - pts_arr.shape[0]) // 2)


def build_adj_bits(pts_arr: np.ndarray) -> list[int]:
    M = pts_arr.shape[0]
    adj = [0] * M
    for i in range(M - 1):
        diff = np.abs(pts_arr[i + 1 :] - pts_arr[i])
        diff = np.minimum(diff, 7 - diff)
        for off in np.flatnonzero(np.all(diff <= 1, axis=1)):
            j = i + 1 + int(off)
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return adj


def greedy_polish_mis(adj: list[int]) -> list[int]:
    M = len(adj)
    avail = (1 << M) - 1
    chosen = 0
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
        chosen |= 1 << best_v
        avail &= ~((1 << best_v) | adj[best_v])
    improved = True
    while improved:
        improved = False
        scan = chosen
        while scan:
            lsb = scan & -scan
            scan ^= lsb
            v = lsb.bit_length() - 1
            wv = chosen ^ lsb
            cands: list[int] = []
            nb = adj[v]
            while nb:
                nl = nb & -nb
                nb ^= nl
                u = nl.bit_length() - 1
                if (adj[u] & wv) == 0:
                    cands.append(u)
            if len(cands) >= 2:
                found = False
                for i in range(len(cands)):
                    ui = cands[i]
                    for j in range(i + 1, len(cands)):
                        uj = cands[j]
                        if not ((adj[ui] >> uj) & 1):
                            chosen = wv | (1 << ui) | (1 << uj)
                            improved = True
                            found = True
                            break
                    if found:
                        break
            if improved:
                break
    out = []
    scan = chosen
    while scan:
        lsb = scan & -scan
        scan ^= lsb
        out.append(lsb.bit_length() - 1)
    return out


def free_vertex_augment_d6(code: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    cov = np.zeros((7,) * 6, dtype=bool)
    for pt in code:
        sl = tuple([(pt[ax] + o) % 7 for o in OFFS_M1] for ax in range(6))
        cov[np.ix_(*sl)] = True
    cur = list(code)
    for cand in [tuple(int(x) for x in row) for row in np.argwhere(~cov)]:
        if not cov[cand]:
            cur.append(cand)
            sl = tuple([(cand[ax] + o) % 7 for o in OFFS_M1] for ax in range(6))
            cov[np.ix_(*sl)] = True
    assert check_is_c7(cur)
    return cur


def run_expanded_cubic_ok(rng: random.Random) -> tuple[dict[str, object], list[tuple[int, ...]]]:
    mods = []
    seen_M: set[int] = set()
    for a in range(-12, 13):
        for b in range(-12, 13):
            for c in range(-10, 11):
                if c == 0 and b == 0:
                    continue
                if math.gcd(math.gcd(abs(a), abs(b)), abs(c)) != 1:
                    continue
                det, adj = det_and_adj_3x3(mul_mat_cubic(a, b, c))
                M = abs(det)
                if not (1050 <= M <= 1450) or M in seen_M:
                    continue
                sgn = 1 if det > 0 else -1
                col0 = ((sgn * adj[0][0]) % M, (sgn * adj[1][0]) % M, (sgn * adj[2][0]) % M)
                if math.gcd(math.gcd(col0[0], col0[1]), math.gcd(col0[2], M)) != 1:
                    continue
                seen_M.add(M)
                mods.append((M, a, b, c, col0, (sgn * adj[0][1]) % M, col0[0]))
                if len(mods) >= 60:
                    break
            if len(mods) >= 60:
                break
        if len(mods) >= 60:
            break
    mods.sort()

    cands = []
    scanned = 0
    for M, a, b, c, col0, u1_adj, u0_adj in mods:
        t = np.arange(M, dtype=np.int64)[:, None]
        cv = np.array(col0, dtype=np.int64)[None, :]
        u0 = (((t * cv) % M) * 7 // M).astype(np.int8)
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
        if math.gcd(u0_adj, M) == 1:
            r1 = (u1_adj * pow(u0_adj, -1, M)) % M
            pw = r1
            for _ in range(12):
                if pw > 1 and math.gcd(pw, M) == 1 and pw not in gs:
                    gs.append(pw)
                pw = (pw * r1) % M
        for g_s in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
            if g_s < M and math.gcd(g_s, M) == 1 and g_s not in gs:
                gs.append(g_s)
        while len(gs) < 60:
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
                df = np.abs(((gt_i * ca) % M) * 7 // M - ((gt_j * ca) % M) * 7 // M)
                df = np.minimum(df, 7 - df)
                hit &= df <= 1
                if not np.any(hit):
                    break
            e = int(np.sum(hit))
            if len(cands) < 10 or e < cands[-1][0]:
                cands.append((e, -M, M, a, b, c, col0, g))
                cands.sort()
                if len(cands) > 10:
                    cands.pop()

    best_rec = None
    best_code: list[tuple[int, ...]] = []
    grid = np.linspace(0.0, 1.0 / 7.0, 10, endpoint=False)
    for _, _, M, a, b, c, col0, g in cands[:6]:
        t = np.arange(M, dtype=np.float64)[:, None]
        cv = np.array(col0, dtype=np.float64)[None, :]
        frac = np.hstack([((t * cv) % M) / float(M), (((g * t) * cv) % M) / float(M)])
        # Shift opt (1 pass + 2 random starts)
        best_sig = np.zeros(6, dtype=float)
        best_e = count_conflicts_6d(np.floor(7.0 * frac).astype(np.int8) % 7)
        for st in [np.zeros(6)] + [np.array([rng.random() for _ in range(6)]) for _ in range(2)]:
            sig = st.copy()
            ce = count_conflicts_6d(np.floor(7.0 * ((frac + sig[None, :]) % 1.0)).astype(np.int8) % 7)
            for ax in range(6):
                bs = sig[ax]
                bax = bs
                for ds in grid:
                    sig[ax] = (bs + float(ds)) % 1.0
                    e = count_conflicts_6d(np.floor(7.0 * ((frac + sig[None, :]) % 1.0)).astype(np.int8) % 7)
                    if e < ce:
                        ce = e
                        bax = sig[ax]
                sig[ax] = bax
            if ce < best_e:
                best_e = ce
                best_sig = sig.copy()
        pts_opt = np.floor(7.0 * ((frac + best_sig[None, :]) % 1.0)).astype(np.int8) % 7
        idxs = greedy_polish_mis(build_adj_bits(pts_opt))
        code = free_vertex_augment_d6([tuple(int(x) for x in pts_opt[i]) for i in idxs])
        rec = {
            "M": M,
            "alpha": f"{a}+{b}r+{c}r^2",
            "gamma": g,
            "edges_opt": best_e,
            "mis_opt": len(idxs),
            "augmented_is": len(code),
            "sigma": [round(float(x), 6) for x in best_sig],
        }
        if best_rec is None or rec["augmented_is"] > best_rec["augmented_is"]:
            best_rec = rec
            best_code = code

    assert best_rec is not None and check_is_c7(best_code)
    return {
        "moduli_tested": len(mods),
        "pairs_screened": scanned,
        "best": best_rec,
    }, best_code


# =====================================================================
# Part 2C: Fast Neutral BLS + Targeted 2^6-Clique Cavity-MILP on d = 6
# =====================================================================
def d6_stats(code: list[tuple[int, ...]]) -> dict[str, object]:
    H = np.zeros((7,) * 6, dtype=np.int32)
    for pt in code:
        H[pt] = 1
    m = H.copy()
    for ax in range(6):
        m = m + np.roll(m, 1, axis=ax) + np.roll(m, -1, axis=ax)
    bm = m[H == 0]
    mu1 = H.astype(np.float64)
    for ax in range(6):
        mu1 = mu1 + U1_7 * (np.roll(mu1, 1, axis=ax) + np.roll(mu1, -1, axis=ax))
    bu1 = mu1[H == 0]
    pts_arr = np.array(code, dtype=np.int32)
    spans = [int(np.max(np.bincount(pts_arr[:, ax], minlength=7)) - np.min(np.bincount(pts_arr[:, ax], minlength=7))) for ax in range(6)]
    return {
        "M": len(code),
        "root": len(code) ** (1.0 / 6.0),
        "var_m": float(np.var(bm)),
        "u1_var": float(np.var(bu1)),
        "m1_count": int(np.sum(bm == 1)),
        "max_m": int(np.max(bm)),
        "axis0_span": spans[0],
        "max_axis_span": max(spans),
    }


def rebuild_zi_993() -> list[tuple[int, ...]]:
    M, a, b, g1, g2 = 1061, 31, 10, 1030, 961
    sigma = np.array([0.0, 0.0, 0.071429, 0.071429, 0.071429, 0.071429], dtype=float)
    t = np.arange(M, dtype=np.int64)
    invM = 1.0 / float(M)
    cols = []
    for g in (1, g1, g2):
        gt = (g * t) % M
        cols.append(((gt * a) % M) * invM)
        cols.append(((gt * (-b % M)) % M) * invM)
    pts = np.floor(7.0 * ((np.column_stack(cols) + sigma[None, :]) % 1.0)).astype(np.int8) % 7
    idxs = greedy_polish_mis(build_adj_bits(pts))
    return free_vertex_augment_d6([tuple(int(x) for x in pts[i]) for i in idxs])


def run_d6_hybrid(name: str, seed_pts: list[tuple[int, ...]], budget_s: float, rng: random.Random) -> tuple[dict[str, object], list[tuple[int, ...]]]:
    assert check_is_c7(seed_pts), f"Invalid seed {name}"
    init_st = d6_stats(seed_pts)
    t0 = time.perf_counter()

    # Maintain exact blocked[7^6] (int16) & in_set (bool)
    in_set = np.zeros(N6, dtype=bool)
    blocked = np.zeros(N6, dtype=np.int16)
    ind: list[int] = []
    for pt in seed_pts:
        fi = int(pt[0] * 16807 + pt[1] * 2401 + pt[2] * 343 + pt[3] * 49 + pt[4] * 7 + pt[5])
        in_set[fi] = True
        ind.append(fi)
        c = np.array(pt, dtype=np.int64)
        nbs = ((c[None, :] + B6_OFF) % 7) @ P7_6
        blocked[nbs] += 1

    best_ind = list(ind)
    tabu = np.zeros(N6, dtype=np.int32)
    bls_swaps = 0
    milp_calls = 0
    milp_solved = 0
    milp_imps = 0
    bls_imps = 0
    step = 0

    def flat_to_coord(fi: int) -> np.ndarray:
        out = np.empty(6, dtype=np.int64)
        x = fi
        for ax in range(5, -1, -1):
            out[ax] = x % 7
            x //= 7
        return out

    while time.perf_counter() - t0 < budget_s:
        # Phase 1: 60 fast neutral BLS 1-1 plateau swaps!
        for _ in range(60):
            step += 1
            tight = np.flatnonzero((~in_set) & (blocked == 1))
            if tight.size == 0:
                break
            v = int(tight[rng.randrange(int(tight.size))])
            if tabu[v] > step:
                continue
            vc = flat_to_coord(v)
            v_nbs = ((vc[None, :] + B6_OFF) % 7) @ P7_6
            hit_u = v_nbs[in_set[v_nbs]]
            if hit_u.size != 1:
                continue
            u = int(hit_u[0])
            uc = flat_to_coord(u)
            u_nbs = ((uc[None, :] + B6_OFF) % 7) @ P7_6
            # Swap u -> v
            in_set[u] = False
            blocked[u_nbs] -= 1
            in_set[v] = True
            blocked[v_nbs] += 1
            ind.remove(u)
            ind.append(v)
            tabu[u] = step + rng.randint(15, 35)
            bls_swaps += 1
            # Greedy-fill any newly freed m==0 sites in u_nbs!
            freed = u_nbs[(~in_set[u_nbs]) & (blocked[u_nbs] == 0)]
            if freed.size > 0:
                for wf in freed:
                    wfi = int(wf)
                    if not in_set[wfi] and blocked[wfi] == 0:
                        in_set[wfi] = True
                        ind.append(wfi)
                        wc = flat_to_coord(wfi)
                        blocked[((wc[None, :] + B6_OFF) % 7) @ P7_6] += 1
                if len(ind) > len(best_ind):
                    best_ind = list(ind)
                    bls_imps += 1

        if time.perf_counter() - t0 >= budget_s:
            break

        # Phase 2: Targeted exact 2^6-clique cavity-MILP (fault-line / |m_{u1}-1| / knot)!
        milp_calls += 1
        pick = milp_calls % 3
        if pick == 0:
            # Fault-line cluster (m == 1)
            cands = np.flatnonzero((~in_set) & (blocked == 1))
            w_flat = int(cands[rng.randrange(int(cands.size))]) if cands.size > 0 else ind[rng.randrange(len(ind))]
        elif pick == 1:
            # |m_{u1} - 1| Lovasz-defect hotspot
            H6 = in_set.reshape((7,) * 6).astype(np.float64)
            mu1 = H6
            for ax in range(6):
                mu1 = mu1 + U1_7 * (np.roll(mu1, 1, axis=ax) + np.roll(mu1, -1, axis=ax))
            dev = np.abs(mu1.reshape(-1) - 1.0)
            dev[in_set] = -1.0
            top = np.argpartition(dev, -60)[-60:]
            w_flat = int(top[rng.randrange(60)])
        else:
            # High-multiplicity knot cluster
            bcopy = blocked.copy()
            bcopy[in_set] = -1
            top = np.argpartition(bcopy, -60)[-60:]
            w_flat = int(top[rng.randrange(60)])

        wc = flat_to_coord(w_flat)
        ind_coords = np.array([flat_to_coord(x) for x in ind], dtype=np.int64)
        diff = np.abs(ind_coords - wc[None, :])
        diff = np.minimum(diff, 7 - diff)
        dists = np.sum(diff, axis=1)
        k_rem = rng.randint(58, 92)
        rem_pos = np.argsort(dists, kind="mergesort")[: min(k_rem, len(ind))]
        rem_list = [ind[int(p)] for p in rem_pos]

        # Temporarily remove rem_list
        rem_nbs: list[tuple[int, np.ndarray]] = []
        for r in rem_list:
            in_set[r] = False
            rc = flat_to_coord(r)
            rn = ((rc[None, :] + B6_OFF) % 7) @ P7_6
            blocked[rn] -= 1
            rem_nbs.append((r, rn))
        rem_set = set(rem_list)
        kept_ind = [x for x in ind if x not in rem_set]

        free_flat = np.flatnonzero((~in_set) & (blocked == 0))
        free_coords = np.array([flat_to_coord(int(x)) for x in free_flat], dtype=np.int64)
        sol = cavity_milp_generic(free_coords, 6, rng, max_free=800, time_limit=0.55)
        if sol is not None and len(sol) >= len(rem_list):
            milp_solved += 1
            ind = kept_ind
            for pt in sol:
                fi = int(pt[0] * 16807 + pt[1] * 2401 + pt[2] * 343 + pt[3] * 49 + pt[4] * 7 + pt[5])
                in_set[fi] = True
                ind.append(fi)
                pc = np.array(pt, dtype=np.int64)
                blocked[((pc[None, :] + B6_OFF) % 7) @ P7_6] += 1
            if len(ind) > len(best_ind):
                best_ind = list(ind)
                milp_imps += 1
        else:
            if sol is not None:
                milp_solved += 1
            # Restore rem_list
            for r, rn in rem_nbs:
                in_set[r] = True
                blocked[rn] += 1

    best_pts = [tuple(int(c) for c in flat_to_coord(x)) for x in best_ind]
    assert check_is_c7(best_pts), f"Invalid best code in {name}!"
    final_st = d6_stats(best_pts)
    return {
        "basin": name,
        "init_M": len(seed_pts),
        "best_M": len(best_pts),
        "delta_M": len(best_pts) - len(seed_pts),
        "bls_swaps": bls_swaps,
        "bls_imps": bls_imps,
        "milp_calls": milp_calls,
        "milp_solved": milp_solved,
        "milp_imps": milp_imps,
        "init_stats": init_st,
        "final_stats": final_st,
    }, best_pts


def main() -> None:
    t0 = time.perf_counter()
    rng = random.Random(1332027)

    # Part 2A: d = 4 head-to-head comparison
    d4_rows = []
    for mode in ["min_s1", "min_u1", "neutral", "hybrid"]:
        for sd in [7, 42, 133]:
            d4_rows.append(run_4d_mode(mode, sd, time_limit=3.0))

    # Part 2B: Expanded cubic-unit O_K sweep on d = 6
    cubic_ok, best_ok_code = run_expanded_cubic_ok(rng)

    # Part 2C: Cross-pollinated d = 6 Hybrid across 4 basins
    b1_zi = rebuild_zi_993()
    i367 = []
    with (REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt").open() as f:
        for line in f:
            s = line.strip()
            if s:
                i367.append(tuple(int(c) for c in s.split()))
    b3_367 = [a + (c,) for a in i367 for c in (0, 2, 4)]
    with (REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json").open() as f:
        b4_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    d6_hyb = []
    overall_best = list(b4_1120)
    for bname, spts in [
        ("Z[i]_993", b1_zi),
        (f"O_K_{len(best_ok_code)}", best_ok_code),
        ("I367xI3_1101", b3_367),
        ("d6_M1120", b4_1120),
    ]:
        rec, bpts = run_d6_hybrid(bname, spts, budget_s=9.0, rng=rng)
        d6_hyb.append(rec)
        if len(bpts) > len(overall_best):
            overall_best = bpts

    saved_witness = False
    if len(overall_best) > 1120:
        assert check_is_c7(overall_best)
        with BEST_WIT_JSON.open("w") as f:
            json.dump({"M": len(overall_best), "d": 6, "points": [list(pt) for pt in overall_best]}, f, indent=2)
        saved_witness = True

    elapsed = time.perf_counter() - t0
    payload = {
        "move": "M133",
        "track": 2,
        "elapsed_s": elapsed,
        "theorem_133_3_d4_comparison": d4_rows,
        "theorem_133_4_expanded_cubic_ok": cubic_ok,
        "theorem_133_5_d6_hybrid": d6_hyb,
        "overall_best_M": len(overall_best),
        "saved_new_witness": saved_witness,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 133 Track 2 PASS ({elapsed:.2f}s) ===")
    print("d = 4 Head-to-Head (3 cold random seeds, 3.0s each):")
    for mode in ["min_s1", "min_u1", "neutral", "hybrid"]:
        sub = [r for r in d4_rows if r["mode"] == mode]
        ms = [r["best_M"] for r in sub]
        print(
            f"  {mode:8s}: best_M={ms} (mean={sum(ms)/len(ms):.2f}, max={max(ms)}) | "
            f"var_m={[round(r['var_m'],3) for r in sub]} | m1={[r['m1_count'] for r in sub]}"
        )
    print(f"Expanded Cubic-Unit O_K d=6: mods={cubic_ok['moduli_tested']} pairs={cubic_ok['pairs_screened']} best={cubic_ok['best']}")
    print("d = 6 Hybrid (Neutral BLS + Fault-line/u1/Knot-Targeted 2^6-Clique Cavity-MILP):")
    for r in d6_hyb:
        print(
            f"  {r['basin']:14s}: {r['init_M']:4d} -> {r['best_M']:4d} ({r['delta_M']:+3d}) | "
            f"swaps={r['bls_swaps']:4d} milp={r['milp_solved']}/{r['milp_calls']} (bls_imp={r['bls_imps']}, milp_imp={r['milp_imps']}) | "
            f"m1 {r['init_stats']['m1_count']}->{r['final_stats']['m1_count']} | "
            f"max_m {r['init_stats']['max_m']}->{r['final_stats']['max_m']}"
        )
    print(f"Overall best d=6 M = {len(overall_best)} (saved_new_witness={saved_witness})")


if __name__ == "__main__":
    main()
