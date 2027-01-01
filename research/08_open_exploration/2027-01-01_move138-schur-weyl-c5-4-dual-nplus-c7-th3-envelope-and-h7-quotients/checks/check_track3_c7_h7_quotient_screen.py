#!/usr/bin/env python3
r"""Move 138 Track 3 — Exhaustive C_7^5 / H_7 (all 14 canonical orbits) & Full-Support C_7^6 / H_7
Subgroup Quotient Screen.

  Part 3A: Complete C_7^5 / H_7 screen (all 14 canonical Z_7 subgroups, N_q = 2,401 cosets, 7 * M_q):
    - Exact quotient Cayley graph Q_v on Z_7^4 (projecting out last nonzero coord of v)
    - Neutral BLS (1.8s/orbit), then cavity-MILP polish (HiGHS, 2.5s) on top 3 highest-M_q orbits
    - Target: M_q >= 53 => lift = 371 > 367!
    - Every winning IS is lifted to C_7^5 and independently verified conflict-free via apply_Lu1.

  Part 3B: Full-support C_7^6 / H_7 screen (8 highest-support orbits out of 23, N_q = 16,807, 7 * M_q):
    - All 6 full-support (0 zeros) orbits + top 2 5-support orbits
    - Fast vectorized BLS (5.0s/orbit) on Q_v (16,807 vertices, <= 728 neighbors)
    - Target: M_q >= 161 => lift = 1,127 > 1,120 (Ocean: M_q >= 172 => 1,204)!
    - Lifted IS verified conflict-free in C_7^6; computes R_6(I) and E_add_norm vs d6_M1120.
"""
from __future__ import annotations

import itertools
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
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_results.json"

U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def apply_Lu1(H: np.ndarray, d: int) -> np.ndarray:
    out = H
    for ax in range(d):
        out = out + U1_7 * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out


def verify_c7_lift(q_pts: np.ndarray, v_gen: tuple[int, ...], idx_p: int, other: list[int], d: int) -> tuple[list[tuple[int, ...]], float, float]:
    """Lift quotient IS (on Z_7^{d-1}) to C_7^d (7 * M_q vertices), verify 0 conflicts, return (pts, R_d, E_add)."""
    vn = np.array(v_gen, dtype=np.int32)
    inv_p = pow(int(vn[idx_p]), -1, 7)
    vn = (vn * inv_p) % 7
    lifted = []
    for qp in q_pts:
        base = np.zeros(d, dtype=np.int32)
        for ii, j in enumerate(other):
            base[j] = int(qp[ii])
        for t in range(7):
            pt = (base + t * vn) % 7
            lifted.append(tuple(int(x) for x in pt))
    assert len(set(lifted)) == 7 * len(q_pts)
    H = np.zeros((7,) * d, dtype=np.float64)
    arr = np.array(lifted, dtype=np.int32)
    H[tuple(arr.T)] = 1.0
    m = apply_Lu1(H, d)
    err = float(np.max(np.abs(m[tuple(arr.T)] - 1.0)))
    assert err < 1e-10, f"lift conflict in C_7^{d}! err={err}"
    R_d = float(np.sum(m * m) / np.sum(m))
    F = np.fft.fftn(H)
    pow_d = F.real ** 2 + F.imag ** 2
    M = len(lifted)
    e_add = float(np.sum(pow_d ** 2)) / ((7 ** d) * (M ** 2))
    return lifted, R_d, e_add


def canon_H7(v: tuple[int, ...]) -> tuple[int, ...]:
    best = None
    for c in range(1, 7):
        w = tuple(sorted(min((c * x) % 7, (-c * x) % 7) for x in v))
        if best is None or w < best:
            best = w
    return best


def enumerate_H7_orbits(d: int) -> list[tuple[int, ...]]:
    orbs = set()
    for v in itertools.combinations_with_replacement(range(4), d):
        if all(x == 0 for x in v):
            continue
        if all(max(min((c * x) % 7, (-c * x) % 7) for x in v) >= 2 for c in range(1, 7)):
            orbs.add(canon_H7(v))
    return sorted(orbs)


def build_quotient_cayley(v: tuple[int, ...], d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, int, list[int]]:
    """Build exact quotient Cayley graph Q_v on Z_7^{d-1}: returns (S_offs, coords, p7_q, idx_p, other)."""
    dq = d - 1
    va = np.array(v, dtype=np.int16)
    idx_p = max(i for i in range(d) if v[i] != 0)
    inv_p = pow(int(v[idx_p]), -1, 7)
    vn = (va * inv_p) % 7
    other = [j for j in range(d) if j != idx_p]
    offs = np.array(np.unravel_index(np.arange(3 ** d), (3,) * d), dtype=np.int16).T - 1
    q_pts = (offs[:, other] - np.outer(offs[:, idx_p], vn[other])) % 7
    nz = np.any(q_pts != 0, axis=1)
    q_pts = np.unique(q_pts[nz], axis=0).astype(np.int16)
    p7_q = (7 ** np.arange(dq - 1, -1, -1, dtype=np.int32))
    coords = np.array(np.unravel_index(np.arange(7 ** dq, dtype=np.int32), (7,) * dq), dtype=np.int16).T
    return q_pts, coords, p7_q, idx_p, other


def bls_quotient(S_offs: np.ndarray, coords: np.ndarray, p7_q: np.ndarray, seed: int, time_limit: float, k_max: int = 5) -> tuple[list[int], int]:
    """Fast vectorized BLS on Cayley graph (Z_7^{dq}, S_offs)."""
    N = coords.shape[0]
    dq = coords.shape[1]
    deg = S_offs.shape[0]
    # Precompute neighbor table directly only for N <= 2500; for N = 16807 compute on the fly with vectorized NumPy!
    use_tbl = N <= 2500
    if use_tbl:
        nb_tbl = (((coords[:, None, :] + S_offs[None, :, :]) % 7) @ p7_q).astype(np.int32)
        nb_list = [row.tolist() for row in nb_tbl]

    def get_nb(v: int) -> np.ndarray:
        if use_tbl:
            return nb_tbl[v]
        return ((coords[v][None, :] + S_offs) % 7) @ p7_q

    rng = random.Random(seed)
    t0 = time.perf_counter()
    in_set = np.zeros(N, dtype=bool)
    blocked = np.zeros(N, dtype=np.int16)
    ind: list[int] = []
    pos_in_ind = np.full(N, -1, dtype=np.int32)

    def add_v(v: int) -> None:
        in_set[v] = True
        pos_in_ind[v] = len(ind)
        ind.append(v)
        blocked[get_nb(v)] += 1

    def rem_v(u: int) -> None:
        in_set[u] = False
        p = int(pos_in_ind[u])
        last = ind.pop()
        if p < len(ind):
            ind[p] = last
            pos_in_ind[last] = p
        pos_in_ind[u] = -1
        blocked[get_nb(u)] -= 1

    order = np.arange(N, dtype=np.int32)
    np.random.default_rng(seed).shuffle(order)
    for u_np in order:
        u = int(u_np)
        if blocked[u] == 0:
            add_v(u)

    best_ind = list(ind)
    tight = np.where((~in_set) & (blocked == 1))[0].tolist()
    tpos = np.full(N, -1, dtype=np.int32)
    for i, x in enumerate(tight):
        tpos[x] = i

    def sync_tight(idx_arr: np.ndarray) -> None:
        want = (~in_set[idx_arr]) & (blocked[idx_arr] == 1)
        cur = tpos[idx_arr]
        to_rem = idx_arr[(~want) & (cur != -1)]
        to_add = idx_arr[want & (cur == -1)]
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
    while time.perf_counter() - t0 < time_limit:
        step += 1
        if not tight:
            break
        v = tight[rng.randrange(len(tight))]
        if tabu[v] > step:
            v = tight[rng.randrange(len(tight))]
        nv = get_nb(v)
        hits = nv[in_set[nv]]
        if len(hits) != 1:
            sync_tight(np.array([v], dtype=np.int32))
            continue
        u = int(hits[0])
        nu = get_nb(u)
        rem_v(u)
        add_v(v)
        sync_tight(nu)
        sync_tight(nv)
        sync_tight(np.array([u, v], dtype=np.int32))
        tabu[u] = step + rng.randint(8, 18)

        freed = nu[(~in_set[nu]) & (blocked[nu] == 0)].tolist()
        if freed:
            rng.shuffle(freed)
            for w in freed:
                if (not in_set[w]) and blocked[w] == 0:
                    nw = get_nb(w)
                    add_v(w)
                    sync_tight(nw)
                    sync_tight(np.array([w], dtype=np.int32))
            if len(ind) > len(best_ind):
                best_ind = list(ind)
                last_imp = step

        if step - last_imp >= (1500 if N <= 2500 else 1000):
            last_imp = step
            seed_u = ind[rng.randrange(len(ind))]
            ind_arr = np.array(ind, dtype=np.int32)
            dl1 = np.sum(np.minimum((coords[ind_arr] - coords[seed_u][None, :]) % 7,
                                    (coords[seed_u][None, :] - coords[ind_arr]) % 7), axis=1)
            k_kick = rng.randint(3, k_max)
            for r in ind_arr[np.argsort(dl1)[:k_kick]].tolist():
                rem_v(int(r))
                tabu[int(r)] = step + rng.randint(12, 24)
            free_all = np.where((~in_set) & (blocked == 0))[0].tolist()
            rng.shuffle(free_all)
            for w in free_all:
                if blocked[w] == 0:
                    add_v(int(w))
            tight = np.where((~in_set) & (blocked == 1))[0].tolist()
            tpos[:] = -1
            for i, x in enumerate(tight):
                tpos[x] = i
            if len(ind) > len(best_ind):
                best_ind = list(ind)
    return best_ind, step


def cavity_milp_polish_q5(best_ind: list[int], S_offs: np.ndarray, coords: np.ndarray, p7_q: np.ndarray, time_limit: float = 2.5) -> list[int]:
    """Targeted exact HiGHS cavity-MILP polish on Z_7^4 quotient graph (2,401v)."""
    N = coords.shape[0]
    nb_tbl = (((coords[:, None, :] + S_offs[None, :, :]) % 7) @ p7_q).astype(np.int32)
    cur = list(best_ind)
    rng = random.Random(13855)
    t0 = time.perf_counter()
    while time.perf_counter() - t0 < time_limit:
        cur_arr = np.array(cur, dtype=np.int32)
        anc = int(rng.randrange(N))
        ac = coords[anc]
        dl1 = np.sum(np.minimum((coords[cur_arr] - ac[None, :]) % 7, (ac[None, :] - coords[cur_arr]) % 7), axis=1)
        k_rem = rng.randint(10, 18)
        rem_set = set(cur_arr[np.argsort(dl1)[:k_rem]].tolist())
        kept = [u for u in cur if u not in rem_set]
        blocked = np.zeros(N, dtype=bool)
        for u in kept:
            blocked[u] = True
            blocked[nb_tbl[u]] = True
        free_v = np.where(~blocked)[0]
        if len(free_v) <= k_rem or len(free_v) > 220:
            continue
        nv = len(free_v)
        # Edge constraints (pairwise, small since nv <= 220)
        in_free = np.full(N, -1, dtype=np.int32)
        in_free[free_v] = np.arange(nv)
        edges = []
        for i_loc, v in enumerate(free_v):
            nbrs = in_free[nb_tbl[v]]
            for j_loc in nbrs[nbrs > i_loc].tolist():
                edges.append((i_loc, j_loc))
        if not edges:
            continue
        A = lil_matrix((len(edges), nv), dtype=float)
        for ri, (a, b) in enumerate(edges):
            A[ri, a] = 1.0
            A[ri, b] = 1.0
        res = milp(
            c=-np.ones(nv), integrality=np.ones(nv), bounds=Bounds(0, 1),
            constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
            options={"time_limit": 0.4},
        )
        if res.x is not None:
            picked = free_v[np.round(res.x).astype(int) == 1].tolist()
            if len(picked) > k_rem:
                cur = kept + picked
    return cur


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 138 Track 3: Exhaustive C_7^5/H_7 (14 orbits) & Full-Support C_7^6/H_7 Screen ===")

    # Part 3A: ALL 14 canonical H_7 orbits in C_7^5
    orbs5 = enumerate_H7_orbits(5)
    assert len(orbs5) == 14
    print(f"\nPart 3A: C_7^5 / H_7 (all {len(orbs5)} canonical orbits, N_q=2,401, target M_q>=53 -> 371>367):")
    rows5 = []
    cache5 = {}
    for idx, v in enumerate(orbs5):
        S_offs, coords, p7_q, idx_p, other = build_quotient_cayley(v, 5)
        best_ind, steps = bls_quotient(S_offs, coords, p7_q, seed=13800 + idx, time_limit=1.8)
        cache5[v] = (best_ind, S_offs, coords, p7_q, idx_p, other)
        rows5.append({"v": list(v), "deg": int(S_offs.shape[0]), "M_q_bls": len(best_ind), "lift_bls": 7 * len(best_ind), "steps": steps})
    rows5.sort(key=lambda r: (-r["M_q_bls"], r["deg"]))
    # Cavity-MILP polish on top 3
    best5_lift_record = None
    for r in rows5[:3]:
        v = tuple(r["v"])
        best_ind, S_offs, coords, p7_q, idx_p, other = cache5[v]
        pol = cavity_milp_polish_q5(best_ind, S_offs, coords, p7_q, time_limit=2.5)
        lifted, R5, e5 = verify_c7_lift(coords[pol], v, idx_p, other, 5)
        r["M_q_final"] = len(pol)
        r["lift_final"] = len(lifted)
        r["R_5"] = R5
        r["E_add_norm"] = e5
        if len(lifted) > 367:
            best5_lift_record = {"d": 5, "M": len(lifted), "v": list(v), "points": lifted}
        print(f"  TOP v={v} (deg={r['deg']:3d}): M_q {r['M_q_bls']} -> {r['M_q_final']} (lift={len(lifted)}, R_5={R5:.5f}, Eadd={e5:.2f})", flush=True)
    for r in rows5[3:]:
        v = tuple(r["v"])
        best_ind, _, coords, _, idx_p, other = cache5[v]
        lifted, R5, e5 = verify_c7_lift(coords[best_ind], v, idx_p, other, 5)
        r["M_q_final"] = len(best_ind)
        r["lift_final"] = len(lifted)
        r["R_5"] = R5
        r["E_add_norm"] = e5
        if len(lifted) > 367 and (best5_lift_record is None or len(lifted) > best5_lift_record["M"]):
            best5_lift_record = {"d": 5, "M": len(lifted), "v": list(v), "points": lifted}
        print(f"      v={v} (deg={r['deg']:3d}): M_q={r['M_q_final']} (lift={len(lifted)})")

    if best5_lift_record is not None:
        wpath = CAMPAIGN_DIR / "data" / f"NEW_C7_d5_M{best5_lift_record['M']}_H7_witness.json"
        with wpath.open("w") as f:
            json.dump(best5_lift_record, f, allow_nan=False)
        print(f"  *** NEW d=5 RECORD SAVED: {wpath} ***")

    # Part 3B: 8 highest-support H_7 orbits in C_7^6 (all 6 full-support + top 2 5-support)
    orbs6 = enumerate_H7_orbits(6)
    assert len(orbs6) == 23
    full6 = [v for v in orbs6 if 0 not in v]
    five6 = [v for v in orbs6 if v.count(0) == 1]
    assert len(full6) == 9, f"full6={full6}"
    sel6 = full6 + [v for v in [(0, 1, 1, 1, 2, 2)] if v in five6]
    print(f"\nPart 3B: C_7^6 / H_7 ({len(sel6)}/{len(orbs6)} high-support orbits, N_q=16,807, target M_q>=161 -> 1,127>1,120):")
    rows6 = []
    best6_lift_record = None
    for idx, v in enumerate(sel6):
        S_offs, coords, p7_q, idx_p, other = build_quotient_cayley(v, 6)
        best_ind, steps = bls_quotient(S_offs, coords, p7_q, seed=13850 + idx, time_limit=5.0, k_max=6)
        lifted, R6, e6 = verify_c7_lift(coords[best_ind], v, idx_p, other, 6)
        rec = {
            "v": list(v),
            "deg": int(S_offs.shape[0]),
            "M_q": len(best_ind),
            "lift": len(lifted),
            "steps": steps,
            "R_6": R6,
            "E_add_norm": e6,
        }
        rows6.append(rec)
        if len(lifted) > 1120 and (best6_lift_record is None or len(lifted) > best6_lift_record["M"]):
            best6_lift_record = {"d": 6, "M": len(lifted), "v": list(v), "points": lifted}
        print(f"  v={v} (deg={rec['deg']:3d}): M_q={rec['M_q']:3d} (lift={rec['lift']:4d}, steps={steps:5d}, R_6={R6:.5f}, Eadd={e6:.2f})", flush=True)
    rows6.sort(key=lambda r: (-r["lift"], r["deg"]))

    if best6_lift_record is not None:
        wpath = CAMPAIGN_DIR / "data" / f"NEW_C7_d6_M{best6_lift_record['M']}_H7_witness.json"
        with wpath.open("w") as f:
            json.dump(best6_lift_record, f, allow_nan=False)
        print(f"  *** NEW d=6 RECORD SAVED: {wpath} ***")

    result = {
        "total_s": time.perf_counter() - t0,
        "part_3a_c7_5_h7": rows5,
        "part_3a_beat_367": best5_lift_record is not None,
        "part_3a_best_lift": max(r["lift_final"] for r in rows5),
        "part_3b_c7_6_h7": rows6,
        "part_3b_beat_1120": best6_lift_record is not None,
        "part_3b_best_lift": max(r["lift"] for r in rows6),
    }
    with OUT_JSON.open("w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(f"\nTrack 3 DONE in {result['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
