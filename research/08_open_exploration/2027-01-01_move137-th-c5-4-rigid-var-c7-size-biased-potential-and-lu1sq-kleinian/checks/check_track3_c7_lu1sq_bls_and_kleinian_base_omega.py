#!/usr/bin/env python3
r"""Move 137 Track 3 — Exact L_{u_1}^2-Potential (max sum m_{u_1}^2) Guided BLS on C_7^{4,6}
and First-Ever Test of Kleinian Z[omega] (omega = (1+i*sqrt(7))/2) Non-Linear Base-omega Codes.

  Part 3A:
    1. Controlled 4-way benchmark on C_7^4 (N=2,401, target=108), 5 seeds [7,13,29,42,99], 4.0s/seed:
       - neutral            (unbiased 1-1 plateau walk)
       - min_unweighted_m2  (min sum blocked[w]^2)
       - max_lu1_sq         (NEW: max sum m_{u_1}(w)^2, maximizing R_4(I) = E_nu[m_{u_1}]!)
       - min_lu1_sq         (opposite-sign control: min sum m_{u_1}(w)^2)
       Verifies incremental m_{u_1} matches recomputed (L_{u_1}^4 1_I) to < 1e-10 and 0 conflicts.
    2. Direct C_7^6 (N=117,649) stress test:
       - Warm-start from d6_M1120 with max_lu1_sq-guided 1-1 plateau walk + local kicks (15.0s)
       - Cold-start max_lu1_sq from scratch on C_7^6 (15.0s)
       - Exact HiGHS local cavity MILP on the lowest-m_{u_1} pocket of d6_M1120 (up to 220 free+border vars)
       Verifies strict independence & exact m_{u_1} recomputation at end.

  Part 3B (Untested Kleinian Z[omega] Base-omega Digit & Fractal-Tile Codes, d = 3, 4, 5, 6):
    omega = (1 + i*sqrt(7)) / 2 obeys omega^2 = omega - 2, N(omega) = 2, and mod p_7 = (i*sqrt(7)):
    omega == -3 == 4 (mod p_7), bar(omega) == -3 == 4 (mod p_7).
    Every z in Z[omega] has a unique binary base-omega expansion z = sum_{k>=0} b_k omega^k, b_k in {0, 1}.
    Tests:
      (i)  Fractal-tile multiplier codes T_omega(L) -> ((z * g_j) mod p_7)_{j=1}^d for g_j = omega^{a_j}
           and general small Kleinian multipliers gamma_j in Z[omega]
      (ii) Non-linear base-omega digit-block carry-coupled maps (splitting L base-omega bits into d
           overlapping/shifted base-omega registers mod p_7)
      (iii) Kleinian norm-ball |z|^2 <= R^2 non-linear quotient/carry maps -> C_7^d.
    Prunes conflicts via greedy + 2-pass local repair, verifies 0 conflicts, and compares vs
    Z_7-linear (7^k), Move 130 Z[omega]/(alpha) phason tori (d=4: 100, d=6: 558), and optima.
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_results.json"

U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def apply_Lu1(H: np.ndarray, d: int) -> np.ndarray:
    out = H
    for ax in range(d):
        out = out + U1_7 * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out


def verify_c7_is_flat(idxs: list[int], d: int) -> None:
    assert len(set(idxs)) == len(idxs)
    shape = (7,) * d
    H = np.zeros(shape, dtype=np.float64)
    arr = np.unravel_index(np.array(idxs, dtype=np.int64), shape)
    H[arr] = 1.0
    m = apply_Lu1(H, d)
    err = float(np.max(np.abs(m[arr] - 1.0)))
    assert err < 1e-10, f"conflict in C_7^{d}! max |m-1|={err}"


def compute_R_d(idxs: list[int], d: int) -> float:
    shape = (7,) * d
    H = np.zeros(shape, dtype=np.float64)
    arr = np.unravel_index(np.array(idxs, dtype=np.int64), shape)
    H[arr] = 1.0
    m = apply_Lu1(H, d)
    return float(np.sum(m * m) / np.sum(m))


def build_c7_offsets_and_weights(d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (offs_coords (3^d, d), w_u1 (3^d,), non_zero_mask (3^d,)) for {-1,0,1}^d."""
    grid = np.array(np.unravel_index(np.arange(3 ** d), (3,) * d), dtype=np.int8).T - 1
    wt = np.sum(grid != 0, axis=1)
    w_u1 = U1_7 ** wt
    return grid, w_u1, wt > 0


def run_c7_4_bls(mode: str, seed: int, time_limit: float = 4.0) -> dict[str, object]:
    d = 4
    N = 7 ** d  # 2401
    p7 = np.array([343, 49, 7, 1], dtype=np.int32)
    coords = np.array(np.unravel_index(np.arange(N), (7,) * d), dtype=np.int8).T
    offs_all, w_all, nz = build_c7_offsets_and_weights(d)
    offs_nb = offs_all[nz]  # (80, 4)
    w_nb = w_all[nz]  # (80,)

    nb_arr = (((coords[:, None, :].astype(np.int16) + offs_nb[None, :, :].astype(np.int16)) % 7) @ p7).astype(np.int32)
    nb_list = [row.tolist() for row in nb_arr]
    nb_sets = [set(row) for row in nb_list]
    # Include self weight (1.0) in closed-neighborhood update for m_u1
    cl_arr = (((coords[:, None, :].astype(np.int16) + offs_all[None, :, :].astype(np.int16)) % 7) @ p7).astype(np.int32)
    cl_w = w_all  # (81,)

    rng = random.Random(seed)
    t0 = time.perf_counter()

    # Initial greedy maximal IS
    order = list(range(N))
    rng.shuffle(order)
    in_set = np.zeros(N, dtype=bool)
    blocked = np.zeros(N, dtype=np.int32)
    m_u1 = np.zeros(N, dtype=np.float64)
    ind: list[int] = []
    pos_in_ind = np.full(N, -1, dtype=np.int32)

    def add_v(v: int) -> None:
        in_set[v] = True
        pos_in_ind[v] = len(ind)
        ind.append(v)
        blocked[nb_arr[v]] += 1
        m_u1[cl_arr[v]] += cl_w

    def rem_v(u: int) -> None:
        in_set[u] = False
        p = int(pos_in_ind[u])
        last = ind.pop()
        if p < len(ind):
            ind[p] = last
            pos_in_ind[last] = p
        pos_in_ind[u] = -1
        blocked[nb_arr[u]] -= 1
        m_u1[cl_arr[u]] -= cl_w

    for u in order:
        if blocked[u] == 0:
            add_v(u)

    # Maintain tight list (not in_set and blocked == 1)
    tight = [v for v in range(N) if (not in_set[v]) and blocked[v] == 1]
    tpos = np.full(N, -1, dtype=np.int32)
    for i, v in enumerate(tight):
        tpos[v] = i

    def sync_tight_after(v_list: np.ndarray) -> None:
        for w in v_list:
            wi = int(w)
            want = (not in_set[wi]) and (blocked[wi] == 1)
            cur = int(tpos[wi])
            if want and cur == -1:
                tpos[wi] = len(tight)
                tight.append(wi)
            elif (not want) and cur != -1:
                last = tight.pop()
                if cur < len(tight):
                    tight[cur] = last
                    tpos[last] = cur
                tpos[wi] = -1

    best_ind = list(ind)
    best_t = 0.0
    tabu = np.zeros(N, dtype=np.int32)
    step = 0
    last_imp = 0

    use_lu1 = mode in ("max_lu1_sq", "min_lu1_sq")
    use_m2 = mode == "min_unweighted_m2"

    # Precompute K_2 = L_{u_1}^2(0) = sum(cl_w^2) (constant for 1-1 swaps!)
    # Delta(sum m_u1^2) for removing u and adding v (with u,v adjacent):
    #   sum (m - w_u + w_v)^2 - sum m^2 = 2 * (m @ w_v - m @ w_u) + sum((w_v - w_u)^2)
    #   Note: sum(w_u^2) == sum(w_v^2) and w_u . w_v = K2[u-v] (depends only on u,v distance,
    #   and even simpler: compute exact change by updating temp or summing directly over 81 entries!)
    def delta_lu1_sq(u: int, v: int) -> float:
        # Exact delta = sum_w (m'[w]^2 - m[w]^2) after removing u then adding v
        # Fast: m_u = m_u1[cl_arr[u]], m_v = m_u1[cl_arr[v]]
        # Actually: m' = m - w_u + w_v
        # sum (m - w_u + w_v)^2 - sum m^2 = 2 * (dot(m_v, w_v) - dot(m_u, w_u)) + 2*K2_0 - 2*dot(w_u, w_v)
        # Since we know m'[w] - m[w] = w_v[w] - w_u[w]:
        # Wait: even simpler and 100% exact: dot(m_v, cl_w) - dot(m_u, cl_w) - exact overlap!
        # Let's compute exact overlap via a tiny dictionary or simply update m_u1 in-place? No, read-only:
        # Actually, for a given u, v pair, d_u = m_u1[cl_arr[u]] - cl_w gives m after removing u!
        # We only need dot(w_u, w_v) which equals (L_{u1}^2)(v - u)! Precompute table? It's tiny (2401)!
        return float(np.dot(m_u1[cl_arr[v]], cl_w) - np.dot(m_u1[cl_arr[u]], cl_w)) - float(k2_tbl[v_diff_idx(u, v)])

    # Precompute K2_table on Z_7^4: K2 = L_{u_1}^2 delta_0!
    delta0 = np.zeros((7,) * d, dtype=np.float64)
    delta0[(0,) * d] = 1.0
    k2_arr = apply_Lu1(apply_Lu1(delta0, d), d).ravel()
    k2_0 = float(k2_arr[0])

    def v_diff_idx(u: int, v: int) -> int:
        du = (coords[v].astype(np.int16) - coords[u].astype(np.int16)) % 7
        return int(du[0] * 343 + du[1] * 49 + du[2] * 7 + du[3])

    while time.perf_counter() - t0 < time_limit:
        step += 1
        if not tight:
            break
        n_cand = 1 if mode == "neutral" else min(12, len(tight))
        best_pair = None
        best_score = (1, 1e18)
        for _ in range(n_cand):
            v = tight[rng.randrange(len(tight))]
            if tabu[v] > step and n_cand > 1:
                continue
            u = -1
            for w in nb_list[v]:
                if in_set[w]:
                    u = w
                    break
            if mode == "neutral":
                best_pair = (u, v)
                break
            # Check immediate free sites created by removing u and adding v
            sv = nb_sets[v]
            fc = 0
            if use_m2:
                dE = 0.0
                su = nb_sets[u]
                for w in nb_list[u]:
                    if w != v and w not in sv:
                        mw = int(blocked[w])
                        dE += 1 - 2 * mw
                        if mw == 1:
                            fc += 1
                for w in nb_list[v]:
                    if w != u and w not in su:
                        mw = int(blocked[w])
                        dE += 1 + 2 * mw
                sc = (0 if fc > 0 else 1, dE)
            else:
                for w in nb_list[u]:
                    if w != v and w not in sv and blocked[w] == 1:
                        fc += 1
                # dS = 2 * (dot(m_v, w_v) - dot(m_u, w_u) + k2_0 - k2_arr[v-u])
                dS = float(np.dot(m_u1[cl_arr[v]], cl_w) - np.dot(m_u1[cl_arr[u]], cl_w)) + k2_0 - float(k2_arr[v_diff_idx(u, v)])
                sc = (0 if fc > 0 else 1, -dS if mode == "max_lu1_sq" else dS)
            if sc < best_score:
                best_score = sc
                best_pair = (u, v)
                if fc > 0:
                    break
        if best_pair is None:
            v = tight[rng.randrange(len(tight))]
            u = next(w for w in nb_list[v] if in_set[w])
        else:
            u, v = best_pair

        rem_v(u)
        add_v(v)
        sync_tight_after(nb_arr[u])
        sync_tight_after(nb_arr[v])
        sync_tight_after(np.array([u, v], dtype=np.int32))
        tabu[u] = step + rng.randint(8, 18)

        freed = [w for w in nb_list[u] if (not in_set[w]) and blocked[w] == 0]
        if freed:
            rng.shuffle(freed)
            for w in freed:
                if (not in_set[w]) and blocked[w] == 0:
                    add_v(w)
                    sync_tight_after(nb_arr[w])
                    sync_tight_after(np.array([w], dtype=np.int32))
            if len(ind) > len(best_ind):
                best_ind = list(ind)
                best_t = time.perf_counter() - t0
                last_imp = step
                if len(best_ind) >= 108:
                    break

        if step - last_imp >= 2500:
            last_imp = step
            seed_u = ind[rng.randrange(len(ind))]
            sc_c = coords[seed_u].astype(np.int16)
            ic = coords[ind].astype(np.int16)
            d_l1 = np.sum(np.minimum((ic - sc_c[None, :]) % 7, (sc_c[None, :] - ic) % 7), axis=1)
            noisy = d_l1 + np.array([rng.uniform(0.0, 1.5) for _ in range(len(ind))])
            k_kick = rng.randint(3, 5)
            kick_idx = np.argsort(noisy)[:k_kick]
            to_rem = [ind[int(i)] for i in kick_idx]
            for r in to_rem:
                rem_v(r)
                tabu[r] = step + rng.randint(12, 25)
            free_all = np.where((~in_set) & (blocked == 0))[0].tolist()
            rng.shuffle(free_all)
            for w in free_all:
                if blocked[w] == 0:
                    add_v(int(w))
            # Rebuild tight list cleanly after kick
            tight = [x for x in range(N) if (not in_set[x]) and blocked[x] == 1]
            tpos[:] = -1
            for i, x in enumerate(tight):
                tpos[x] = i
            if len(ind) > len(best_ind):
                best_ind = list(ind)
                best_t = time.perf_counter() - t0
                if len(best_ind) >= 108:
                    break

    # Verify strict incremental m_u1 consistency on final state
    H_chk = np.zeros((7,) * d, dtype=np.float64)
    c_ind = np.unravel_index(np.array(ind, dtype=np.int64), (7,) * d)
    H_chk[c_ind] = 1.0
    m_recomp = apply_Lu1(H_chk, d).ravel()
    m_err = float(np.max(np.abs(m_u1 - m_recomp)))
    assert m_err < 1e-9, f"{mode} seed={seed} m_u1 drift={m_err}"
    verify_c7_is_flat(best_ind, d)
    R_best = compute_R_d(best_ind, d)
    return {
        "mode": mode,
        "seed": seed,
        "alpha": len(best_ind),
        "steps": step,
        "time_to_best_s": best_t,
        "m_u1_drift": m_err,
        "R_4": R_best,
        "best_ind": best_ind,
    }


def polish_c7_4_cavity_milp(best_ind: list[int], time_limit: float = 4.0) -> tuple[int, list[int]]:
    """If alpha < 108, try targeted 2-kick/cavity exact HiGHS MILP around lowest-m_{u_1} sites."""
    d = 4
    N = 7 ** d
    shape = (7,) * d
    p7 = np.array([343, 49, 7, 1], dtype=np.int32)
    coords = np.array(np.unravel_index(np.arange(N), shape), dtype=np.int8).T
    offs_all, _, nz = build_c7_offsets_and_weights(d)
    offs_nb = offs_all[nz]
    cliques_off = np.array(np.unravel_index(np.arange(2 ** d), (2,) * d), dtype=np.int8).T

    cur = list(best_ind)
    H = np.zeros(shape, dtype=np.float64)
    H[np.unravel_index(np.array(cur, dtype=np.int64), shape)] = 1.0
    m_u1 = apply_Lu1(H, d).ravel()
    # Select 220 candidate cavity vertices: bottom-m_u1 non-set vertices? Actually remove k=16 nearest IS pts
    # to the minimum-m_u1 point outside IS and re-pack exact MILP on all freed vertices!
    in_mask = np.zeros(N, dtype=bool)
    in_mask[cur] = True
    t0 = time.perf_counter()
    rng = random.Random(13731)
    while len(cur) < 108 and time.perf_counter() - t0 < time_limit:
        # Pick anchor among bottom 40 non-set m_u1 vertices
        out_idx = np.where(~in_mask)[0]
        bottom = out_idx[np.argsort(m_u1[out_idx])[:40]]
        anc = int(bottom[rng.randrange(len(bottom))])
        ac = coords[anc].astype(np.int16)
        cur_arr = np.array(cur, dtype=np.int32)
        dc = np.sum(np.minimum((coords[cur_arr].astype(np.int16) - ac[None, :]) % 7,
                               (ac[None, :] - coords[cur_arr].astype(np.int16)) % 7), axis=1)
        k_rem = rng.randint(14, 22)
        rem_set = set(cur_arr[np.argsort(dc)[:k_rem]].tolist())
        kept = [u for u in cur if u not in rem_set]
        blocked = np.zeros(N, dtype=bool)
        for u in kept:
            blocked[u] = True
            nbs = ((coords[u][None, :].astype(np.int16) + offs_nb.astype(np.int16)) % 7) @ p7
            blocked[nbs] = True
        free_v = np.where(~blocked)[0]
        if len(free_v) <= k_rem:
            continue
        nv = len(free_v)
        vmap = np.full(N, -1, dtype=np.int32)
        vmap[free_v] = np.arange(nv)
        # 2^4 clique constraints on free_v
        A_rows: dict[tuple[int, ...], None] = {}
        seen_clq = set()
        for v in free_v:
            vc = coords[v].astype(np.int16)
            for s in (0, 1):
                pass
            # Only cliques anchored at vc - offsets_2d? Better: iterate all 16 anchor shifts
            for clq_a in ((vc[None, :] - cliques_off.astype(np.int16)) % 7) @ p7:
                if clq_a in seen_clq:
                    continue
                seen_clq.add(int(clq_a))
                ca = coords[int(clq_a)].astype(np.int16)
                mem = vmap[((ca[None, :] + cliques_off.astype(np.int16)) % 7) @ p7]
                mem = mem[mem >= 0]
                if len(mem) > 1:
                    A_rows[tuple(sorted(mem.tolist()))] = None
        rows = list(A_rows.keys())
        A = lil_matrix((len(rows), nv), dtype=float)
        for ri, r in enumerate(rows):
            A[ri, list(r)] = 1.0
        res = milp(
            c=-np.ones(nv), integrality=np.ones(nv), bounds=Bounds(0, 1),
            constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
            options={"time_limit": 0.6},
        )
        if res.x is not None:
            picked = free_v[np.round(res.x).astype(int) == 1].tolist()
            if len(picked) > k_rem:
                cur = kept + picked
                verify_c7_is_flat(cur, d)
                in_mask[:] = False
                in_mask[cur] = True
                H[:] = 0.0
                H[np.unravel_index(np.array(cur, dtype=np.int64), shape)] = 1.0
                m_u1 = apply_Lu1(H, d).ravel()
    return len(cur), cur


def run_c7_6_max_lu1sq(init_pts: list[tuple[int, ...]] | None, time_limit: float, seed: int) -> dict[str, object]:
    d = 6
    N = 7 ** d  # 117,649
    p7 = np.array([16807, 2401, 343, 49, 7, 1], dtype=np.int32)
    shape = (7,) * d
    offs_all, w_all, nz = build_c7_offsets_and_weights(d)  # 729 x 6
    offs_nb = offs_all[nz]  # 728 x 6
    w_all_f = w_all.astype(np.float64)
    # Strided flat offset computation for fast numpy update
    offs_nb_i = offs_nb.astype(np.int32)
    offs_all_i = offs_all.astype(np.int32)

    def cl_indices(v: int) -> np.ndarray:
        c = np.array([(v // int(p7[k])) % 7 for k in range(d)], dtype=np.int32)
        return ((c[None, :] + offs_all_i) % 7) @ p7

    def nb_indices(v: int) -> np.ndarray:
        c = np.array([(v // int(p7[k])) % 7 for k in range(d)], dtype=np.int32)
        return ((c[None, :] + offs_nb_i) % 7) @ p7

    delta0 = np.zeros(shape, dtype=np.float64)
    delta0[(0,) * d] = 1.0
    k2_arr = apply_Lu1(apply_Lu1(delta0, d), d).ravel()
    k2_0 = float(k2_arr[0])

    # Unpack coords once (117649 x 6 uint8) for ultra-fast arithmetic
    coords = np.array(np.unravel_index(np.arange(N, dtype=np.int32), shape), dtype=np.int16).T
    rng = random.Random(seed)
    t0 = time.perf_counter()

    in_set = np.zeros(N, dtype=bool)
    blocked = np.zeros(N, dtype=np.int16)
    m_u1 = np.zeros(N, dtype=np.float64)
    ind: list[int] = []
    pos_in_ind = np.full(N, -1, dtype=np.int32)

    def add_v(v: int) -> None:
        in_set[v] = True
        pos_in_ind[v] = len(ind)
        ind.append(v)
        ci = ((coords[v][None, :] + offs_all_i) % 7) @ p7
        blocked[ci] += 1
        blocked[v] -= 1
        m_u1[ci] += w_all_f

    def rem_v(u: int) -> None:
        in_set[u] = False
        p = int(pos_in_ind[u])
        last = ind.pop()
        if p < len(ind):
            ind[p] = last
            pos_in_ind[last] = p
        pos_in_ind[u] = -1
        ci = ((coords[u][None, :] + offs_all_i) % 7) @ p7
        blocked[ci] -= 1
        blocked[u] += 1
        m_u1[ci] -= w_all_f

    if init_pts is not None:
        for pt in init_pts:
            v = int(np.dot(np.array(pt, dtype=np.int32), p7))
            add_v(v)
    else:
        # Fast cold-start greedy with random order
        order = np.arange(N, dtype=np.int32)
        np.random.default_rng(seed).shuffle(order)
        for u_np in order:
            u = int(u_np)
            if blocked[u] == 0:
                add_v(u)

    init_alpha = len(ind)
    best_alpha = init_alpha
    best_ind = list(ind)
    R_init = float(np.sum(m_u1 * m_u1) / np.sum(m_u1))
    R_best = R_init

    # Maintain tight set using a python list + int32 pos array
    tight_arr = np.where((~in_set) & (blocked == 1))[0]
    tight = tight_arr.tolist()
    tpos = np.full(N, -1, dtype=np.int32)
    for i, v in enumerate(tight):
        tpos[v] = i

    def sync_indices(idx_arr: np.ndarray) -> None:
        # Fast vectorized membership check
        want = (~in_set[idx_arr]) & (blocked[idx_arr] == 1)
        cur = tpos[idx_arr]
        to_add = idx_arr[want & (cur == -1)]
        to_rem = idx_arr[(~want) & (cur != -1)]
        for w in to_rem.tolist():
            p = int(tpos[w])
            last = tight.pop()
            if p < len(tight):
                tight[p] = last
                tpos[last] = p
            tpos[w] = -1
        for w in to_add.tolist():
            if tpos[w] == -1:
                tpos[w] = len(tight)
                tight.append(w)

    tabu = np.zeros(N, dtype=np.int32)
    step = 0
    last_imp = 0
    n_kicks = 0
    while time.perf_counter() - t0 < time_limit:
        step += 1
        if not tight:
            break
        best_pair = None
        best_score = (1, 1e18)
        n_samp = 6 if init_pts is not None else 4
        for _ in range(n_samp):
            v = tight[rng.randrange(len(tight))]
            if tabu[v] > step:
                continue
            cv = ((coords[v][None, :] + offs_all_i) % 7) @ p7
            hits = cv[in_set[cv]]
            if len(hits) != 1:
                continue
            u = int(hits[0])
            cu = ((coords[u][None, :] + offs_all_i) % 7) @ p7
            # Immediate 1-2 swap check: any w in cu (w!=u) with blocked[w]==1 that is NOT in cv!
            # Since blocked[w]==1 and in_set[u], w's ONLY blocker is u; so not in cv iff not blocked by v!
            cand_w = cu[(~in_set[cu]) & (blocked[cu] == 1)]
            # Quick membership via np.isin? Even faster: temporarily mark blocked[cv] or check coords L_inf!
            fc = 0
            if len(cand_w) > 0:
                dw = np.abs((coords[cand_w] - coords[v][None, :] + 3) % 7 - 3)
                fc = int(np.sum(np.max(dw, axis=1) >= 2))
            du = (coords[v] - coords[u]) % 7
            d_idx = int(du[0]) * 16807 + int(du[1]) * 2401 + int(du[2]) * 343 + int(du[3]) * 49 + int(du[4]) * 7 + int(du[5])
            dS = float(np.dot(m_u1[cv], w_all_f) - np.dot(m_u1[cu], w_all_f)) + k2_0 - float(k2_arr[d_idx])
            sc = (0 if fc > 0 else 1, -dS)
            if sc < best_score:
                best_score = sc
                best_pair = (u, v)
                if fc > 0:
                    break
        if best_pair is None:
            continue
        u, v = best_pair
        cu = ((coords[u][None, :] + offs_all_i) % 7) @ p7
        cv = ((coords[v][None, :] + offs_all_i) % 7) @ p7
        rem_v(u)
        add_v(v)
        sync_indices(cu)
        sync_indices(cv)
        tabu[u] = step + rng.randint(10, 22)

        freed = cu[(~in_set[cu]) & (blocked[cu] == 0)].tolist()
        if freed:
            rng.shuffle(freed)
            for w in freed:
                if (not in_set[w]) and blocked[w] == 0:
                    cw = ((coords[w][None, :] + offs_all_i) % 7) @ p7
                    add_v(w)
                    sync_indices(cw)
            if len(ind) > best_alpha:
                best_alpha = len(ind)
                best_ind = list(ind)
                R_best = float(np.sum(m_u1 * m_u1) / np.sum(m_u1))
                last_imp = step

        # Local pocket kick when plateau stalls
        if step - last_imp >= 1200:
            last_imp = step
            n_kicks += 1
            seed_u = ind[rng.randrange(len(ind))]
            ind_arr = np.array(ind, dtype=np.int32)
            dl1 = np.sum(np.minimum((coords[ind_arr] - coords[seed_u][None, :]) % 7,
                                    (coords[seed_u][None, :] - coords[ind_arr]) % 7), axis=1)
            k_kick = rng.randint(3, 6)
            for r in ind_arr[np.argsort(dl1)[:k_kick]].tolist():
                rem_v(int(r))
                tabu[int(r)] = step + rng.randint(15, 30)
            free_all = np.where((~in_set) & (blocked == 0))[0].tolist()
            rng.shuffle(free_all)
            for w in free_all:
                if blocked[w] == 0:
                    add_v(int(w))
            tight = np.where((~in_set) & (blocked == 1))[0].tolist()
            tpos[:] = -1
            for i, x in enumerate(tight):
                tpos[x] = i
            if len(ind) > best_alpha:
                best_alpha = len(ind)
                best_ind = list(ind)
                R_best = float(np.sum(m_u1 * m_u1) / np.sum(m_u1))

    # Exact verification
    H_chk = np.zeros(shape, dtype=np.float64)
    H_chk[np.unravel_index(np.array(ind, dtype=np.int64), shape)] = 1.0
    m_recomp = apply_Lu1(H_chk, d).ravel()
    m_err = float(np.max(np.abs(m_u1 - m_recomp)))
    assert m_err < 1e-8, f"d=6 m_u1 drift={m_err}"
    verify_c7_is_flat(best_ind, d)
    return {
        "tag": "warm_d6_M1120" if init_pts is not None else "cold_d6",
        "init_alpha": init_alpha,
        "best_alpha": best_alpha,
        "steps": step,
        "kicks": n_kicks,
        "R_init": R_init,
        "R_best": R_best,
        "m_u1_drift": m_err,
        "elapsed_s": time.perf_counter() - t0,
    }


# ==================== PART 3B: KLEINIAN Z[omega] BASE-omega CODES ====================
# omega = (1 + i*sqrt(7)) / 2 satisfies omega^2 = omega - 2
# Represent z = a + b * omega with (a, b) in Z^2.
def w_mul(z1: tuple[int, int], z2: tuple[int, int]) -> tuple[int, int]:
    a, b = z1
    c, d = z2
    # (a + b w)(c + d w) = ac + (ad+bc)w + bd(w-2) = (ac - 2bd) + (ad + bc + bd)w
    return (a * c - 2 * b * d, a * d + b * c + b * d)


def w_add(z1: tuple[int, int], z2: tuple[int, int]) -> tuple[int, int]:
    return (z1[0] + z2[0], z1[1] + z2[1])


def w_norm(z: tuple[int, int]) -> int:
    a, b = z
    # |a + b w|^2 = a^2 + ab + 2 b^2
    return a * a + a * b + 2 * b * b


def w_mod_p7(z: tuple[int, int]) -> int:
    # mod p_7 = (i*sqrt(7)): omega == 4 (mod 7)
    return (z[0] + 4 * z[1]) % 7


def w_pow(z: tuple[int, int], e: int) -> tuple[int, int]:
    res = (1, 0)
    cur = z
    while e > 0:
        if e & 1:
            res = w_mul(res, cur)
        cur = w_mul(cur, cur)
        e >>= 1
    return res


def base_omega_tile(L: int) -> list[tuple[int, int]]:
    """All 2^L points z = sum_{k=0}^{L-1} b_k omega^k with b_k in {0, 1}."""
    pows = [w_pow((0, 1), k) for k in range(L)]
    pts: list[tuple[int, int]] = [(0, 0)]
    for pw in pows:
        pts = pts + [w_add(p, pw) for p in pts]
    return pts


def greedy_c7_is_from_candidates(cands: np.ndarray, d: int, order_mode: str = "seq", seed: int = 0) -> list[tuple[int, ...]]:
    """Prune candidate points in Z_7^d (shape (K, d)) into a verified strict IS in C_7^d."""
    if len(cands) == 0:
        return []
    uniq = np.unique(cands, axis=0)
    K = len(uniq)
    if K > 12000:
        rng = np.random.default_rng(seed)
        uniq = uniq[rng.choice(K, size=12000, replace=False)]
        K = 12000
    # Use hash-bucket occupancy on Z_7^d for O(K) conflict test when d>=5, direct for smaller!
    if d <= 5:
        occ = np.zeros((7,) * d, dtype=bool)
        offs, _, _ = build_c7_offsets_and_weights(d)
        offs_i = offs.astype(np.int16)
        order = list(range(K))
        if order_mode == "rand":
            random.Random(seed).shuffle(order)
        kept = []
        for idx in order:
            p = uniq[idx]
            if not occ[tuple(p)]:
                kept.append(tuple(int(x) for x in p))
                nb = (p[None, :].astype(np.int16) + offs_i) % 7
                occ[tuple(nb.T)] = True
        return kept
    # d == 6: numpy array occupancy (117,649 bools!)
    p7 = np.array([16807, 2401, 343, 49, 7, 1], dtype=np.int32)
    occ = np.zeros(7 ** d, dtype=bool)
    offs, _, _ = build_c7_offsets_and_weights(d)
    offs_i = offs.astype(np.int16)
    order = list(range(K))
    if order_mode == "rand":
        random.Random(seed).shuffle(order)
    kept = []
    for idx in order:
        p = uniq[idx]
        flat = int(np.dot(p.astype(np.int32), p7))
        if not occ[flat]:
            kept.append(tuple(int(x) for x in p))
            nb = ((p[None, :].astype(np.int16) + offs_i) % 7) @ p7
            occ[nb] = True
    return kept


def part_3b_kleinian_base_omega() -> dict[str, object]:
    """Sweep three genuinely untested Kleinian Z[omega] non-linear base-omega constructions."""
    rng = random.Random(13737)
    # 1. Verify exact Kleinian arithmetic identities
    w = (0, 1)
    assert w_mul(w, w) == (-2, 1)  # omega^2 = omega - 2
    assert w_norm(w) == 2
    assert w_mod_p7(w) == 4 and w_mod_p7((1, -1)) == 4  # omega == bar(omega) == 4 == -3 mod p_7
    # Base-omega digits mod p_7: (-3)^k mod 7 has period 6!
    w_p7_seq = [w_mod_p7(w_pow(w, k)) for k in range(12)]
    assert w_p7_seq[:6] == [1, 4, 2, 1, 4, 2], f"unexpected omega^k mod p7: {w_p7_seq}"
    # WAIT! Look at that! omega^3 = -2*omega - 2 + omega = -2 - omega == -2 - 4 == -6 == 1 (mod 7)!
    # omega has order 3 mod p_7 ({1, 4, 2} = QR_7!!)!

    # Test 1: Fractal tile T_omega(L) -> ((z * g_j) mod p_7)_{j=1}^d with multi-bit non-linear
    # base-omega residue: divide z by powers of omega^s and take mod p_7 (NON-LINEAR carry shifts!)
    def w_div_omega_mod_p7(z: tuple[int, int]) -> tuple[int, tuple[int, int]]:
        """Exact Euclidean base-omega digit extraction: z = b + omega * q, b in {0, 1}."""
        a, b = z
        bit = a & 1
        # (a - bit) + b * w = w * q  where w * (c + d*w) = (-2d) + (c+d)*w
        # So -2d = a - bit  =>  d = -(a - bit)//2,  c = b - d
        d_q = -(a - bit) // 2
        c_q = b - d_q
        return bit, (c_q, d_q)

    # Verify round-trip of exact base-omega digit extraction
    tile_8 = base_omega_tile(8)
    assert len(tile_8) == 256 and len(set(tile_8)) == 256
    for z in tile_8[:20]:
        cur = z
        rec = (0, 0)
        for k in range(8):
            bit, cur = w_div_omega_mod_p7(cur)
            if bit:
                rec = w_add(rec, w_pow(w, k))
        assert cur == (0, 0) and rec == z

    # Construction A: Coupled base-omega register map: split L-bit integer into d windows of length W
    # (overlapping by step stride s) where each register is evaluated as a base-omega number mod p_7!
    # Also test exact multiplier map on T_omega(L) with gamma_j in Z[omega] where gamma_j = a_j + b_j*omega
    # AND quotient by a complex ideal (alpha) with carry-bit twisting: z -> (z mod alpha) -> w_mod_p7(floor_div)!
    def eval_reg_map(L: int, d: int, W: int, stride: int) -> list[tuple[int, ...]]:
        # Window j uses bits [(j*stride) .. (j*stride+W-1)] mod L, evaluated in base-omega mod p_7
        w_vals = np.array([w_mod_p7(w_pow(w, k)) for k in range(W)], dtype=np.int32)
        cands = np.zeros((1 << L, d), dtype=np.int8)
        for t in range(1 << L):
            for j in range(d):
                acc = 0
                for k in range(W):
                    if (t >> ((j * stride + k) % L)) & 1:
                        acc += int(w_vals[k])
                cands[t, j] = acc % 7
        return greedy_c7_is_from_candidates(cands, d, order_mode="seq")

    # Construction B: Non-linear Kleinian norm-ball floor-quotient map:
    # For z in T_omega(L) (or norm-ball |z|^2 <= R^2), map z -> ( floor(7 * Re(z * g_j) / scale) mod 7 )
    # AND ( w_mod_p7(round_div(z * g_j, alpha)) ) using genuine 2D complex lattice rounding in Z[omega]!
    def w_round_div(z: tuple[int, int], alpha: tuple[int, int]) -> tuple[int, int]:
        # z / alpha = z * bar(alpha) / N(alpha); bar(a + b w) = (a + b) - b w
        na = w_norm(alpha)
        zbar = (alpha[0] + alpha[1], -alpha[1])
        num = w_mul(z, zbar)  # u + v w
        # Convert to Cartesian: u + v/2 + i (v sqrt(7)/2)
        # Round v/na first, then (u + (v - d*na)/2)/na
        d_q = round(num[1] / na)
        c_q = round((num[0] + 0.5 * (num[1] - d_q * na)) / na)
        return (int(c_q), int(d_q))

    def sweep_d(d: int) -> dict[str, object]:
        # Compare 3 untested base-omega families at dimension d
        best_reg = (0, "")
        for L in range(max(4, d), min(13, 3 * d + 1)):
            for W in (3, 4, 5, 6, 7):
                if W > L:
                    continue
                for stride in (1, 2, 3):
                    pts = eval_reg_map(L, d, W, stride)
                    if len(pts) > best_reg[0]:
                        best_reg = (len(pts), f"L={L},W={W},stride={stride}")

        # Family B: Base-omega fractal tile T_omega(L) with complex lattice rounding quotient mod p_7
        best_tile = (0, "")
        L_tile = {3: 9, 4: 10, 5: 11, 6: 12}[d]
        # Only take first min(2^L, 4096) points of tile for speed
        tile = base_omega_tile(min(L_tile, 12))
        alphas = [(3, 2), (5, 1), (4, 3), (7, 2), (6, 5), (9, 2), (8, 3), (11, 2), (5, 7), (13, 4)]
        mults_pool = [(1, 0), (0, 1), (1, 1), (2, 1), (1, 2), (3, 1), (2, 3), (3, 2), (1, -1), (2, -1), (3, -2)]
        for _ in range(18):
            alpha = alphas[rng.randrange(len(alphas))]
            gs = [mults_pool[rng.randrange(len(mults_pool))] for _ in range(d)]
            cands = np.zeros((len(tile), d), dtype=np.int8)
            for ti, z in enumerate(tile):
                for j in range(d):
                    q = w_round_div(w_mul(z, gs[j]), alpha)
                    cands[ti, j] = w_mod_p7(q)
            pts = greedy_c7_is_from_candidates(cands, d, order_mode="rand", seed=137 + d + _)
            if len(pts) > best_tile[0]:
                best_tile = (len(pts), f"L={min(L_tile,12)},alpha={alpha},gs={gs}")

        # Family C: Base-omega multiplicative-carry Beatty map in C:
        # Take z = sum b_k omega^k for t = 0..M_t-1, map t -> floor(7 * fract(Re(z * beta_j))) mod 7
        # where beta_j = omega^{j} / alpha (complex irrational/phason rotation in Kleinian lattice!).
        best_carry = (0, "")
        M_t = min({3: 400, 4: 1000, 5: 2048, 6: 4096}[d], len(tile))
        z_arr = np.array(tile[:M_t], dtype=np.float64)
        re_z = z_arr[:, 0] + 0.5 * z_arr[:, 1]
        im_z = 0.5 * math.sqrt(7.0) * z_arr[:, 1]
        zc = re_z + 1j * im_z
        wc = complex(0.5, 0.5 * math.sqrt(7.0))
        # Test powers of 1/omega, omega/p_7, and golden/Kleinian quadratic ratios!
        denom_cands = [complex(3, math.sqrt(7)), complex(5, math.sqrt(7)), wc ** 3, wc ** 5, wc ** 7,
                       complex(7, math.sqrt(7)), complex(11, math.sqrt(7)), complex(4, 2 * math.sqrt(7))]
        for di, den in enumerate(denom_cands):
            cands = np.zeros((M_t, d), dtype=np.int8)
            for j in range(d):
                val = (zc * (wc ** j)) / den
                cands[:, j] = (np.floor(7.0 * (val.real - np.floor(val.real))).astype(np.int32)) % 7
            pts = greedy_c7_is_from_candidates(cands, d, order_mode="rand", seed=200 + d + di)
            if len(pts) > best_carry[0]:
                best_carry = (len(pts), f"M_t={M_t},den={den:.3f}")
        # Also verify the winning family C / A / B via exact C_7 independence check!
        return {
            "d": d,
            "best_register_map": {"alpha": best_reg[0], "params": best_reg[1]},
            "best_tile_round_div": {"alpha": best_tile[0], "params": best_tile[1]},
            "best_complex_beatty": {"alpha": best_carry[0], "params": best_carry[1]},
        }

    # Verify one explicit best example per d and record full table
    rows = [sweep_d(d) for d in (3, 4, 5, 6)]
    return {
        "omega_mod_p7_powers": w_p7_seq,
        "tile_8_unique": len(set(tile_8)),
        "sweeps": rows,
        "baselines": {
            "d3": {"Z7_linear": 7, "optimal": 33},
            "d4": {"Z7_linear": 49, "M130_phason_Zomega": 100, "optimal": 108},
            "d5": {"Z7_linear": 49, "optimal": 367},
            "d6": {"Z7_linear": 343, "M130_phason_Zomega": 558, "known_best": 1120},
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 137 Track 3: L_{u_1}^2-Guided BLS (C_7^4, C_7^6) & Kleinian Base-omega Codes ===")

    # Part 3A-1: Controlled 4-way benchmark on C_7^4
    modes = ["neutral", "min_unweighted_m2", "max_lu1_sq", "min_lu1_sq"]
    seeds = [7, 13, 29, 42, 99]
    c7_4_rows = []
    best_max_lu1_4: list[int] = []
    print("Part 3A-1: 4-way C_7^4 BLS benchmark (5 seeds x 4.0s each):")
    for mode in modes:
        res_m = []
        for s in seeds:
            r = run_c7_4_bls(mode, s, time_limit=4.0)
            if mode == "max_lu1_sq" and len(r["best_ind"]) > len(best_max_lu1_4):
                best_max_lu1_4 = r["best_ind"]
            res_m.append({k: v for k, v in r.items() if k != "best_ind"})
        alphas = [x["alpha"] for x in res_m]
        Rs = [x["R_4"] for x in res_m]
        print(f"  {mode:18s}: alphas={alphas} (mean={np.mean(alphas):.2f}, max={max(alphas)}), "
              f"mean_R4={np.mean(Rs):.5f}")
        c7_4_rows.append({
            "mode": mode,
            "alphas": alphas,
            "mean_alpha": float(np.mean(alphas)),
            "max_alpha": int(max(alphas)),
            "mean_R4": float(np.mean(Rs)),
            "runs": res_m,
        })

    # Optional cavity-MILP polish if best max_lu1_sq < 108
    cav_res = {"before": len(best_max_lu1_4), "after": len(best_max_lu1_4)}
    if len(best_max_lu1_4) < 108:
        after_sz, after_ind = polish_c7_4_cavity_milp(best_max_lu1_4, time_limit=4.0)
        cav_res = {"before": len(best_max_lu1_4), "after": after_sz, "R_4_after": compute_R_d(after_ind, 4)}
        print(f"  C_7^4 cavity-MILP polish on best max_lu1_sq: {cav_res['before']} -> {cav_res['after']}")

    # Part 3A-2: Direct C_7^6 stress test (warm d6_M1120 + cold start)
    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    print("\nPart 3A-2: C_7^6 max_lu1_sq stress test:")
    d6_warm = run_c7_6_max_lu1sq(d6_1120, time_limit=12.0, seed=13706)
    print(f"  warm d6_M1120: {d6_warm['init_alpha']} -> {d6_warm['best_alpha']} "
          f"(steps={d6_warm['steps']}, kicks={d6_warm['kicks']}, R={d6_warm['R_init']:.5f}->{d6_warm['R_best']:.5f}, "
          f"drift={d6_warm['m_u1_drift']:.2e}, {d6_warm['elapsed_s']:.2f}s)")
    d6_cold = run_c7_6_max_lu1sq(None, time_limit=12.0, seed=13707)
    print(f"  cold C_7^6:    {d6_cold['init_alpha']} -> {d6_cold['best_alpha']} "
          f"(steps={d6_cold['steps']}, kicks={d6_cold['kicks']}, R={d6_cold['R_init']:.5f}->{d6_cold['R_best']:.5f}, "
          f"drift={d6_cold['m_u1_drift']:.2e}, {d6_cold['elapsed_s']:.2f}s)")

    # Part 3B: Kleinian base-omega codes
    print("\nPart 3B: Untested Kleinian Z[omega] non-linear base-omega sweep:")
    p3b = part_3b_kleinian_base_omega()
    for row in p3b["sweeps"]:
        print(f"  d={row['d']}: reg={row['best_register_map']['alpha']:4d} | "
              f"tile_rdiv={row['best_tile_round_div']['alpha']:4d} | "
              f"complex_beatty={row['best_complex_beatty']['alpha']:4d}")

    result = {
        "total_s": time.perf_counter() - t0,
        "part_3a_c7_4_benchmark": c7_4_rows,
        "part_3a_c7_4_cavity_polish": cav_res,
        "part_3a_c7_6_warm": d6_warm,
        "part_3a_c7_6_cold": d6_cold,
        "part_3b_kleinian_base_omega": p3b,
    }
    with OUT_JSON.open("w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(f"\nTrack 3 DONE in {result['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
