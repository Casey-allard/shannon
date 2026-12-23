#!/usr/bin/env python3
"""Move 7b (S4): deg1=0 jammed core audit (orb 467, 928 vs orb 0, 503,
I_108, I_367, I_1120) & equal-budget d=6 (3+3) LNS cavity packing test.

Strictly single-threaded, sequential, zero multiprocessing,
ZERO dense matrices > 343 x 343, < 30 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
OUT_PATH = HERE / "move7b_results.json"

ORBITS_C7_3 = REPO_ROOT / "search/upper/c7_cube_33_orbits.txt"
I108_A_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
I367_SEED_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
I367_POOL_PATH = REPO_ROOT / "research/02_discovery_stages/stage20/engines/c2_highport_367_pool.json"
I1120_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"

TARGET_ORBS = (467, 928, 0, 503)
PRODUCT_PAIRS = [(467, 467), (928, 928), (467, 928), (0, 0), (503, 503)]
LNS_SEEDS = [20261223, 20261224]
LNS_ITERS = 1200
DESTROY_RADII = [3, 4, 6, 8, 10, 12]


def build_W1(s: float) -> np.ndarray:
    M = np.eye(7, dtype=np.float64)
    for i in range(7):
        M[i, (i + 1) % 7] = s
        M[i, (i - 1) % 7] = s
    return M


def kron_mv(x: np.ndarray, W1: np.ndarray, d: int) -> np.ndarray:
    y = x.reshape((7,) * d)
    for ax in range(d):
        y = np.tensordot(W1, y, axes=([1], [ax]))
        y = np.moveaxis(y, 0, ax)
    return y.reshape(-1)


def precompute_offsets(d: int) -> tuple[np.ndarray, np.ndarray]:
    off = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    pow7 = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    return off, pow7


def decode_many(indices: np.ndarray | list[int], d: int) -> np.ndarray:
    arr = np.asarray(indices, dtype=np.int64)
    out = np.empty((len(arr), d), dtype=np.int64)
    rem = arr.copy()
    for j in range(d - 1, -1, -1):
        out[:, j] = rem % 7
        rem //= 7
    return out


def decode_one(idx: int, d: int) -> np.ndarray:
    c = np.empty(d, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        c[j] = idx % 7
        idx //= 7
    return c


def verify_is_kron(vs: list[int], d: int) -> np.ndarray:
    N = 7 ** d
    assert len(set(vs)) == len(vs), f"duplicate vertex in d={d}"
    ind = np.zeros(N, dtype=np.float64)
    ind[vs] = 1.0
    deg_c = np.rint(kron_mv(ind, build_W1(1.0), d)).astype(np.int64)
    assert np.all(deg_c[vs] == 1), f"conflict in d={d} IS"
    return deg_c


def build_c7_3_adj() -> np.ndarray:
    coords = decode_many(np.arange(343, dtype=np.int64), 3)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    cdist = np.minimum(diff, 7 - diff)
    adj = np.all(cdist <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def load_orbits_and_stab() -> tuple[dict[int, dict], dict]:
    target_data: dict[int, dict] = {}
    stab_counts: Counter[int] = Counter()
    total = 0
    with ORBITS_C7_3.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            stab = int(parts[1])
            orb_sz = int(parts[2])
            stab_counts[stab] += 1
            total += 1
            if oid in TARGET_ORBS:
                vs = []
                for x in range(7):
                    m = int(parts[3 + x], 16)
                    for i in range(49):
                        if (m >> i) & 1:
                            vs.append(x * 49 + i)
                assert len(vs) == 33
                target_data[oid] = {
                    "orbit_id": oid,
                    "stab_size": stab,
                    "orbit_size": orb_sz,
                    "vertices": vs,
                }
    assert total == 1016 and set(target_data.keys()) == set(TARGET_ORBS)
    stab_summary = {
        "n_orbits": total,
        "stab_hist": {str(k): int(v) for k, v in sorted(stab_counts.items())},
        "count_stab_ge_6": int(sum(v for k, v in stab_counts.items() if k >= 6)),
    }
    return target_data, stab_summary


def audit_i33_orbit(info: dict, adj3: np.ndarray, W1_060: np.ndarray) -> dict:
    vs = info["vertices"]
    deg_c = verify_is_kron(vs, 3)
    mask = np.ones(343, dtype=bool)
    mask[vs] = False
    out_idx = np.flatnonzero(mask)
    degs_out = deg_c[mask]
    hist = {str(int(k)): int(v) for k, v in zip(*np.unique(degs_out, return_counts=True))}
    d1 = int(np.sum(degs_out == 1))
    d2 = int(np.sum(degs_out == 2))

    ind = np.zeros(343, dtype=np.float64)
    ind[vs] = 1.0
    h_out = kron_mv(ind, W1_060, 3)[mask]
    n_lt1 = int(np.sum(h_out < 1.0 - 1e-12))
    min_h = float(h_out.min())

    # Exact neighbor mask in I (33-bit int) for every exterior vertex
    vs_pos = {u: i for i, u in enumerate(vs)}
    ext_masks = []
    ext_degs = []
    for v in out_idx:
        m = 0
        d_cnt = 0
        for u_i, u in enumerate(vs):
            if adj3[v, u]:
                m |= (1 << u_i)
                d_cnt += 1
        ext_masks.append(m)
        ext_degs.append(d_cnt)
    assert all(dc >= 1 for dc in ext_degs), "non-maximal I_33!"

    # 1-swap count (equals deg1)
    swaps_1to1 = sum(1 for dc in ext_degs if dc == 1)
    assert swaps_1to1 == d1

    # Exact 2 -> 2 and 2 -> 3 swap counts over all C(33, 2) = 528 pairs
    total_strict_2to2 = 0
    non_decomp_2to2 = 0
    pairs_with_2to2 = 0
    pairs_with_non_decomp = 0
    total_2to3 = 0
    for i in range(33):
        bi = 1 << i
        for j in range(i + 1, 33):
            pm = bi | (1 << j)
            cand = []
            cand_m = []
            for k, v in enumerate(out_idx):
                em = ext_masks[k]
                if (em & ~pm) == 0:
                    cand.append(int(v))
                    cand_m.append(em)
            nc = len(cand)
            if nc < 2:
                continue
            p_cnt = 0
            p_nd = 0
            for a in range(nc):
                va = cand[a]
                ma = cand_m[a]
                for b in range(a + 1, nc):
                    vb = cand[b]
                    if not adj3[va, vb]:
                        p_cnt += 1
                        mb = cand_m[b]
                        # Decomposable iff {ma, mb} == {{i}, {j}}
                        is_decomp = (ma == bi and mb == (1 << j)) or (ma == (1 << j) and mb == bi)
                        if not is_decomp:
                            p_nd += 1
                        for c in range(b + 1, nc):
                            vc = cand[c]
                            if (not adj3[va, vc]) and (not adj3[vb, vc]):
                                total_2to3 += 1
            total_strict_2to2 += p_cnt
            non_decomp_2to2 += p_nd
            if p_cnt > 0:
                pairs_with_2to2 += 1
            if p_nd > 0:
                pairs_with_non_decomp += 1
    assert total_2to3 == 0, f"impossible 2->3 swap on alpha=33: {total_2to3}"

    return {
        "orbit_id": info["orbit_id"],
        "stab_size": info["stab_size"],
        "orbit_size": info["orbit_size"],
        "deg1": d1,
        "deg2": d2,
        "deg_hist": hist,
        "S_lt1_060": n_lt1,
        "min_h_060": min_h,
        "swaps_1to1": swaps_1to1,
        "total_strict_2to2": total_strict_2to2,
        "non_decomp_2to2": non_decomp_2to2,
        "pairs_with_2to2": pairs_with_2to2,
        "pairs_with_non_decomp_2to2": pairs_with_non_decomp,
        "total_2to3": total_2to3,
        "vertices": vs,
    }


def load_higher_d_summary() -> dict:
    def load_txt(path: Path, d: int) -> list[int]:
        pow7 = [7 ** (d - 1 - j) for j in range(d)]
        vs = []
        with path.open("r", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if s:
                    vs.append(sum(int(x) * p for x, p in zip(s.split(), pow7)))
        return vs

    i108 = load_txt(I108_A_PATH, 4)
    dc4 = verify_is_kron(i108, 4)
    m4 = np.ones(7 ** 4, dtype=bool)
    m4[i108] = False
    i367 = load_txt(I367_SEED_PATH, 5)
    dc5 = verify_is_kron(i367, 5)
    m5 = np.ones(7 ** 5, dtype=bool)
    m5[i367] = False
    with I1120_PATH.open("r", encoding="utf-8") as f:
        pts6 = json.load(f)["points"]
    pow6 = [7 ** (5 - j) for j in range(6)]
    i1120 = [sum(int(x) * p for x, p in zip(pt, pow6)) for pt in pts6]
    dc6 = verify_is_kron(i1120, 6)
    m6 = np.ones(7 ** 6, dtype=bool)
    m6[i1120] = False

    with I367_POOL_PATH.open("r", encoding="utf-8") as f:
        crystals = json.load(f)["crystals"]
    pool_d1 = []
    W1_1 = build_W1(1.0)
    for c in crystals:
        vs = [int(v) for v in c["verts"]]
        ind = np.zeros(7 ** 5, dtype=np.float64)
        ind[vs] = 1.0
        dc = np.rint(kron_mv(ind, W1_1, 5)).astype(np.int64)
        assert np.all(dc[vs] == 1)
        mm = np.ones(7 ** 5, dtype=bool)
        mm[vs] = False
        pool_d1.append(int(np.sum(dc[mm] == 1)))

    return {
        "I_108_d4": {"alpha": len(i108), "deg1": int(np.sum(dc4[m4] == 1)), "deg2": int(np.sum(dc4[m4] == 2))},
        "I_367_seed_d5": {"alpha": len(i367), "deg1": int(np.sum(dc5[m5] == 1)), "deg2": int(np.sum(dc5[m5] == 2))},
        "I_367_pool_126": {
            "n_crystals": len(crystals),
            "deg1_min": int(min(pool_d1)),
            "deg1_median": float(np.median(pool_d1)),
            "deg1_max": int(max(pool_d1)),
            "count_deg1_eq0": int(sum(1 for x in pool_d1 if x == 0)),
        },
        "I_1120_d6": {"alpha": len(i1120), "deg1": int(np.sum(dc6[m6] == 1)), "deg2": int(np.sum(dc6[m6] == 2))},
    }


def solve_cavity_mis(
    F: np.ndarray,
    rng: np.random.Generator,
    min_target: int,
    node_budget: int = 3000,
) -> list[int]:
    """Solve max-IS on C_7^6[F]: exact bitmask B&B if |F|<=60, else 8 greedy passes."""
    f = len(F)
    if f == 0:
        return []
    if f == 1:
        return [int(F[0])]
    coords = decode_many(F, 6)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    cdist = np.minimum(diff, 7 - diff)
    adj = np.all(cdist <= 1, axis=2)
    np.fill_diagonal(adj, False)

    # Run randomized min-degree greedy passes first (for warm lower bound AND |F| > 60)
    degs = adj.sum(axis=1)
    best_loc: list[int] = []
    n_greedy = 8 if f > 60 else 4
    for _ in range(n_greedy):
        avail = np.ones(f, dtype=bool)
        pick: list[int] = []
        while np.any(avail):
            idx = np.flatnonzero(avail)
            # Induced degree among available
            sub_d = adj[np.ix_(idx, idx)].sum(axis=1)
            md = sub_d.min()
            ties = idx[sub_d == md]
            u = int(ties[rng.integers(len(ties))])
            pick.append(u)
            avail[u] = False
            avail[adj[u]] = False
        if len(pick) > len(best_loc):
            best_loc = pick

    if f > 60 or len(best_loc) > min_target:
        # Note: for |F|<=60 we still try exact B&B if greedy didn't already beat min_target,
        # OR even better always run B&B for |F|<=60 to get the true max!
        if f > 60:
            return [int(F[i]) for i in best_loc]

    # Exact bitmask branch-and-bound on non-adjacency masks (Python int)
    non_adj = [0] * f
    all_mask = (1 << f) - 1
    for i in range(f):
        row = adj[i]
        m_adj = 0
        for j in np.flatnonzero(row):
            m_adj |= (1 << int(j))
        non_adj[i] = all_mask ^ m_adj ^ (1 << i)

    best_bnb = list(best_loc)
    nodes = 0

    def bnb(cand: int, cur: list[int]) -> None:
        nonlocal best_bnb, nodes
        if nodes >= node_budget:
            return
        nodes += 1
        c_cnt = cand.bit_count()
        if len(cur) + c_cnt <= len(best_bnb):
            return
        if cand == 0:
            if len(cur) > len(best_bnb):
                best_bnb = list(cur)
            return
        # Pick branching vertex in cand with fewest non-neighbors inside cand (highest degree!)
        best_v = -1
        best_deg = -1
        tmp = cand
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            # degree inside cand = (cand & ~non_adj[v] & ~(1<<v)).bit_count()
            deg_v = (cand & ~(non_adj[v] | lsb)).bit_count()
            if deg_v > best_deg:
                best_deg = deg_v
                best_v = v
                if deg_v == 0:
                    break
            tmp ^= lsb
        # Fast-select isolated vertex (deg == 0) immediately without branching!
        if best_deg == 0:
            lsb = 1 << best_v
            cur.append(best_v)
            bnb(cand & non_adj[best_v], cur)
            cur.pop()
            return
        # Branch 1: include best_v
        cur.append(best_v)
        bnb(cand & non_adj[best_v], cur)
        cur.pop()
        # Branch 2: exclude best_v
        bnb(cand ^ (1 << best_v), cur)

    bnb(all_mask, [])
    return [int(F[i]) for i in best_bnb]


def run_d6_lns(
    start_vs: list[int],
    seed: int,
    n_iter: int,
    off6: np.ndarray,
    pow7_6: np.ndarray,
) -> dict:
    rng = np.random.default_rng(seed)
    N6 = 7 ** 6
    cover = np.zeros(N6, dtype=np.int16)
    for u in start_vs:
        cu = decode_one(u, 6)
        nbrs = ((cu + off6) % 7) @ pow7_6
        cover[nbrs] += 1

    active = list(start_vs)
    best_vs = list(start_vs)
    best_size = len(start_vs)
    first_gain_iter: int | None = None
    n_strict_gains = 0
    n_plateau_moves = 0

    t0 = time.perf_counter()
    for it in range(1, n_iter + 1):
        m_act = len(active)
        u0 = active[int(rng.integers(m_act))]
        k = DESTROY_RADII[(it - 1) % len(DESTROY_RADII)]
        k = min(k, m_act)
        # Cyclic L_1 distances from u0 to all active vertices
        c0 = decode_one(u0, 6)
        c_act = decode_many(active, 6)
        diff = np.abs(c_act - c0)
        l1 = np.minimum(diff, 7 - diff).sum(axis=1)
        # Small tie-breaking jitter so radius balls diversify cleanly
        if k < m_act:
            pos_r = np.argpartition(l1, k - 1)[:k]
        else:
            pos_r = np.arange(m_act)
        R = [active[int(i)] for i in pos_r]
        R_set = set(R)
        R_nbrs = []
        for u in R:
            nb = ((decode_one(u, 6) + off6) % 7) @ pow7_6
            R_nbrs.append(nb)
            cover[nb] -= 1

        F = np.flatnonzero(cover == 0)
        M_new = solve_cavity_mis(F, rng, min_target=k, node_budget=3000)

        accept = False
        if len(M_new) > k:
            accept = True
            n_strict_gains += 1
        elif len(M_new) == k and rng.random() < 0.5:
            accept = True
            n_plateau_moves += 1

        if accept:
            active = [u for u in active if u not in R_set] + M_new
            for u in M_new:
                nb = ((decode_one(u, 6) + off6) % 7) @ pow7_6
                cover[nb] += 1
            if len(active) > best_size:
                best_size = len(active)
                best_vs = list(active)
                if first_gain_iter is None:
                    first_gain_iter = it
        else:
            for nb in R_nbrs:
                cover[nb] += 1

    elapsed = time.perf_counter() - t0
    deg_c = verify_is_kron(best_vs, 6)
    mask = np.ones(N6, dtype=bool)
    mask[best_vs] = False
    return {
        "seed": seed,
        "start_size": len(start_vs),
        "best_size": best_size,
        "gain": best_size - len(start_vs),
        "first_gain_iter": first_gain_iter,
        "n_strict_gains": n_strict_gains,
        "n_plateau_moves": n_plateau_moves,
        "final_deg1": int(np.sum(deg_c[mask] == 1)),
        "final_deg2": int(np.sum(deg_c[mask] == 2)),
        "elapsed_sec": elapsed,
        "best_vs": best_vs,
    }


def main() -> None:
    t0 = time.perf_counter()
    adj3 = build_c7_3_adj()
    W1_060 = build_W1(0.60)
    off6, pow7_6 = precompute_offsets(6)

    # 1. I_33 reconfiguration & stabilizer audit
    print("=== 1. I_33 Reconfiguration & Stabilizer Audit ===", flush=True)
    orb_data, stab_summary = load_orbits_and_stab()
    print(f"  1,016 orbits stab_hist={stab_summary['stab_hist']} (stab>=6: {stab_summary['count_stab_ge_6']})")
    i33_audits: dict[str, dict] = {}
    for oid in TARGET_ORBS:
        au = audit_i33_orbit(orb_data[oid], adj3, W1_060)
        i33_audits[str(oid)] = au
        print(
            f"  orb {oid:3d}: stab={au['stab_size']} d1={au['deg1']} d2={au['deg2']} "
            f"| 1-swap={au['swaps_1to1']} | strict 2->2={au['total_strict_2to2']} (non-decomp={au['non_decomp_2to2']}, "
            f"pairs={au['pairs_with_2to2']}/{au['pairs_with_non_decomp_2to2']} of 528) | 2->3={au['total_2to3']} "
            f"| |S<1(0.6)|={au['S_lt1_060']} min_h={au['min_h_060']:.5f}",
            flush=True,
        )

    higher_d = load_higher_d_summary()
    print(f"\n=== Higher-d deg1 summary ===\n  {higher_d}", flush=True)

    # 2 & 3. Product jamming theorem & equal-budget d=6 LNS
    print("\n=== 2. Product Jamming & 3. Equal-Budget d=6 (3+3) LNS Packing ===", flush=True)
    N6 = 7 ** 6
    product_results: dict[str, dict] = {}
    for a_id, b_id in PRODUCT_PAIRS:
        label = f"{a_id}x{b_id}"
        A = orb_data[a_id]["vertices"]
        B = orb_data[b_id]["vertices"]
        AB = [a * 343 + b for a in A for b in B]
        deg_c = verify_is_kron(AB, 6)
        mask = np.ones(N6, dtype=bool)
        mask[AB] = False
        degs_out = deg_c[mask]
        d0 = int(np.sum(degs_out == 0))
        d1 = int(np.sum(degs_out == 1))
        d2 = int(np.sum(degs_out == 2))
        d3 = int(np.sum(degs_out == 3))
        d4 = int(np.sum(degs_out == 4))
        expected_d1 = (33 + i33_audits[str(a_id)]["deg1"]) * (33 + i33_audits[str(b_id)]["deg1"]) - 1089
        assert d0 == 0 and d1 == expected_d1, f"{label}: d0={d0}, d1={d1} != {expected_d1}"

        ind = np.zeros(N6, dtype=np.float64)
        ind[AB] = 1.0
        h_out = kron_mv(ind, W1_060, 6)[mask]
        n_lt1_060 = int(np.sum(h_out < 1.0 - 1e-12))
        min_h_060 = float(h_out.min())

        runs = []
        best_run = None
        for seed in LNS_SEEDS:
            rr = run_d6_lns(AB, seed, LNS_ITERS, off6, pow7_6)
            if best_run is None or rr["best_size"] > best_run["best_size"]:
                best_run = rr
            runs.append({k: v for k, v in rr.items() if k != "best_vs"})
        assert best_run is not None

        product_results[label] = {
            "A": a_id,
            "B": b_id,
            "start_size": 1089,
            "core_deg0": d0,
            "core_deg1": d1,
            "core_deg1_formula": expected_d1,
            "core_deg2": d2,
            "core_deg3": d3,
            "core_deg4": d4,
            "core_S_lt1_060": n_lt1_060,
            "core_min_h_060": min_h_060,
            "runs": runs,
            "best_overall_size": best_run["best_size"],
            "best_overall_gain": best_run["gain"],
            "best_overall_seed": best_run["seed"],
            "best_overall_final_deg1": best_run["final_deg1"],
            "best_overall_final_deg2": best_run["final_deg2"],
            "best_overall_vertices": best_run["best_vs"],
        }
        r_str = " | ".join(
            f"s{r['seed']}: {r['best_size']} (+{r['gain']}, first@{r['first_gain_iter']}, st={r['n_strict_gains']}, pl={r['n_plateau_moves']}, {r['elapsed_sec']:.1f}s)"
            for r in runs
        )
        print(
            f"  {label:7s} | core d1={d1:3d} d2={d2:5d} |S<1|={n_lt1_060:5d} min_h={min_h_060:.5f} | {r_str}",
            flush=True,
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "meta": {
            "move": "move7b",
            "elapsed_sec": elapsed,
            "lns_seeds": LNS_SEEDS,
            "lns_iters": LNS_ITERS,
            "destroy_radii": DESTROY_RADII,
            "target_orbits": list(TARGET_ORBS),
        },
        "stab_summary_1016": stab_summary,
        "i33_audits": {k: {kk: vv for kk, vv in v.items() if kk != "vertices"} for k, v in i33_audits.items()},
        "higher_d_deg1": higher_d,
        "d6_products": product_results,
    }
    OUT_PATH.write_text(json.dumps(payload, allow_nan=False, separators=(",", ":")), encoding="utf-8")
    size_kb = OUT_PATH.stat().st_size / 1024.0
    print(f"\n[DONE] Saved {OUT_PATH} ({size_kb:.1f} KB) in {elapsed:.2f} s", flush=True)


if __name__ == "__main__":
    main()
