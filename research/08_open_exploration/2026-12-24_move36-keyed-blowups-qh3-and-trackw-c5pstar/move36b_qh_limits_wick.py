#!/usr/bin/env python3
r"""Move 36B (32-core wick — Q_H One-Way Limits: alpha(C_7^2; Q_Hbar) & alpha(Q_H^3)):
  Scope tag: Q_H one-way ONLY (Theta(Q_H) = vt(Q_H) => Theta(C_7) = vt(C_7); converse FALSE!).
  Exact graph: Q_H = C_7^3 / <(1,2,3)> (49 vertices on F_7^2, |S|=26, |S^c|=22,
               alpha(Q_H)=4, omega(Q_H)=8, vt(Q_H)=5.216755).
  Uses uint8 Z/256Z Cayley shift tables + uint64 XOR/popcount bitsets across 32 CPU cores:
    1. alpha(C_7^2; Q_Hbar) lower-bound search (vs A1-corrected benchmark >= 53 to beat
       C_7^5 = 367; trivial U = C_7 x {0,2,4} gives 21, lift 147!).
       Also records exact UB vt(C_7^2 x Q_H) = vt(C_7)^2 * vt(Q_H) = 57.4204.
    2. alpha(Q_H^3) (117,649 vertices!) 32-core bitset greedy+SA search vs benchmark >= 121
       (to beat C23 rate 4.944147 on Q_H^3: 121^{1/3} = 4.946087; 120^{1/3} = 4.932424).
"""
from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

N_CORES = max(1, os.cpu_count() or 1)
U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_7 = 7.0 / (1.0 + 2.0 * U1_7)


def build_qh() -> tuple[np.ndarray, np.ndarray, list[tuple[int, int]], set[tuple[int, int]], set[tuple[int, int]]]:
    H = [(t % 7, (2 * t) % 7, (3 * t) % 7) for t in range(7)]
    verts = [(x, y) for x in range(7) for y in range(7)]
    S = set()
    for x, y in verts:
        if x == 0 and y == 0:
            continue
        for hx, hy, hz in H:
            d0 = min((x + hx) % 7, (7 - (x + hx) % 7) % 7)
            d1 = min((y + hy) % 7, (7 - (y + hy) % 7) % 7)
            d2 = min(hz % 7, (7 - hz % 7) % 7)
            if d0 <= 1 and d1 <= 1 and d2 <= 1:
                S.add((x, y))
                break
    Sc = set(verts) - S - {(0, 0)}
    A = np.zeros((49, 49), dtype=np.uint8)
    for i, (x1, y1) in enumerate(verts):
        for j, (x2, y2) in enumerate(verts):
            if ((x1 - x2) % 7, (y1 - y2) % 7) in S:
                A[i, j] = 1
    A_bar = (1 - A - np.eye(49, dtype=np.uint8)).astype(np.uint8)
    return A, A_bar, verts, S, Sc


def _hom_sa_worker(args: tuple) -> dict:
    """SA search maximizing |U| for induced homomorphism phi: C_7^2[U] -> Q_Hbar."""
    A_bar, n_steps, seed = args
    rng = np.random.default_rng(seed)
    # Build C_7^2 adj list (49 verts)
    c2 = [(x, y) for x in range(7) for y in range(7)]
    adj2 = [[] for _ in range(49)]
    for i in range(49):
        for j in range(i + 1, 49):
            dx = min((c2[i][0] - c2[j][0]) % 7, (c2[j][0] - c2[i][0]) % 7)
            dy = min((c2[i][1] - c2[j][1]) % 7, (c2[j][1] - c2[i][1]) % 7)
            if dx <= 1 and dy <= 1:
                adj2[i].append(j); adj2[j].append(i)

    # Note: alpha(C_7^2; Q_Hbar) = max |U| s.t. u~v in U => A_bar[phi(u), phi(v)] == 1!
    # Also include the 7-cycle trivial start with prob 0.3
    phi = np.full(49, -1, dtype=np.int32)
    if seed % 3 == 0:
        # Start with U = C_7 x {0, 2, 4} (21)
        s0 = (1, 0)
        for u_i, (x, y) in enumerate(c2):
            if y in (0, 2, 4):
                # Map to any valid q in 0..48
                phi[u_i] = (x * 4) % 7  # dummy overwritten below if conflict
        # Clean invalid start
        for u_i in range(49):
            if phi[u_i] >= 0:
                if any(phi[v] >= 0 and A_bar[phi[u_i], phi[v]] == 0 for v in adj2[u_i]):
                    phi[u_i] = -1

    cur_sz = int(np.sum(phi >= 0))
    cur_conf = 0
    best_sz = cur_sz
    best_phi = phi.copy()
    T0, T1 = 3.0, 0.08
    pen = 5.0
    for step in range(n_steps):
        u = int(rng.integers(0, 49))
        old_p = int(phi[u])
        old_c = 0
        if old_p >= 0:
            for v in adj2[u]:
                pv = int(phi[v])
                if pv >= 0 and A_bar[old_p, pv] == 0:
                    old_c += 1
        if rng.random() < 0.1:
            new_p = -1; new_c = 0
        else:
            new_p = int(rng.integers(0, 49))
            new_c = 0
            for v in adj2[u]:
                pv = int(phi[v])
                if pv >= 0 and A_bar[new_p, pv] == 0:
                    new_c += 1
        dw = (1 if new_p >= 0 else 0) - (1 if old_p >= 0 else 0)
        ds = dw - pen * (new_c - old_c)
        temp = T0 * ((T1 / T0) ** (step / max(1, n_steps - 1)))
        if ds >= 0 or rng.random() < math.exp(ds / temp):
            phi[u] = new_p
            cur_sz += dw
            cur_conf += (new_c - old_c)
            if cur_conf == 0 and cur_sz > best_sz:
                best_sz = cur_sz
                best_phi = phi.copy()

    # Final greedy extension
    order = rng.permutation(49).tolist()
    for u in order:
        if best_phi[u] >= 0:
            continue
        for qv in rng.permutation(49).tolist():
            if all(best_phi[v] < 0 or A_bar[qv, best_phi[v]] == 1 for v in adj2[u]):
                best_phi[u] = qv
                best_sz += 1
                break
    pairs = [[int(u), int(best_phi[u])] for u in range(49) if best_phi[u] >= 0]
    return {"size": len(pairs), "pairs": pairs}


def _qh3_worker(args: tuple) -> dict:
    """Fast 32-core bitset/uint8 greedy+kick search for alpha(Q_H^3) (117,649 vertices)!

    Because Q_H is a Cayley graph on Z_7^2 (49 verts, closed nbr |N[0]|=27),
    we search INDEPENDENT sets of Q_H^3 directly using uint8 coordinate encoding
    and fast closed-neighborhood compatibility bitmasks (49^3 = 117,649)!
    """
    A_qh, seed, n_trials = args
    rng = np.random.default_rng(seed)
    # Build close matrix (A + I) as uint64 bitmask (49 bits fits in ONE uint64!!)
    close1 = np.zeros(49, dtype=np.uint64)
    for i in range(49):
        m = np.uint64(1) << np.uint64(i)
        for j in range(49):
            if A_qh[i, j]:
                m |= np.uint64(1) << np.uint64(j)
        close1[i] = m

    # Precompute Cayley shift of close1: two vertices (u0,u1,u2) and (v0,v1,v2) are close iff
    # close1[u0] has bit v0 AND close1[u1] has bit v1 AND close1[u2] has bit v2!
    # Also seed from optimal Q_H^2 (alpha = 21!) x {0} and randomized linear/Cayley lattices!
    # Fast randomized greedy with candidate pool = non-close vertices in Q_H^3:
    # Build 49x49 close1_bool for vectorized filtering!
    c1_b = ((A_qh == 1) | (np.eye(49, dtype=np.uint8) == 1))
    # Precompute Q_H^2 (2,401 verts) adjacency rows in uint64 bitsets? Just 2,401x2,401 bool (5.7 MB)!
    all_v = np.arange(49, dtype=np.uint8)
    # Precompute list of all 2,401 coords
    v2 = np.array([(i, j) for i in range(49) for j in range(49)], dtype=np.uint8)
    # Precompute linear 2D lattices in F_7^6 -> F_7^6 = (Z_7^2)^3!
    # Wait: Q_H^3 IS a Cayley graph on F_7^6! A random greedy independent set in Q_H^3 uses
    # vectorized uint8 lookups of c1_b[u0, v0] & c1_b[u1, v1] & c1_b[u2, v2] on the surviving pool!
    # Since average degree is 27^3 - 1 = 19,682 (out of 117,649), each pick kills ~1/6 of survivors!
    # So picking ~100 vertices takes < 0.05s!!
    all_c0 = np.repeat(np.arange(49, dtype=np.uint8), 2401)
    all_c1 = np.tile(np.repeat(np.arange(49, dtype=np.uint8), 49), 49)
    all_c2 = np.tile(np.arange(49, dtype=np.uint8), 2401)

    # Build Q_H^3 SA/kick starting from a maximal Q_H^2 x Q_H product (~84!) + randomized greedy!
    # First find a size-21 IS in Q_H^2 via quick greedy+kick
    v2_0 = np.repeat(np.arange(49, dtype=np.uint8), 49)
    v2_1 = np.tile(np.arange(49, dtype=np.uint8), 49)
    def greedy_qh2(r):
        al = np.ones(2401, dtype=bool); ch = []
        while True:
            rm = np.nonzero(al)[0]
            if rm.size == 0: break
            pk = int(rm[int(r.integers(0, rm.size))])
            ch.append(pk)
            p0, p1 = int(v2_0[pk]), int(v2_1[pk])
            al[rm[c1_b[p0, v2_0[rm]] & c1_b[p1, v2_1[rm]]]] = False
        return ch
    best_q2 = []
    for _ in range(40):
        c2_try = greedy_qh2(rng)
        if len(c2_try) > len(best_q2): best_q2 = c2_try
    # Size-4 IS in Q_H
    def find_qh1():
        al = np.ones(49, dtype=bool); ch = []
        for i in rng.permutation(49).tolist():
            if al[i]:
                ch.append(i); al[c1_b[i]] = False
        return ch
    q1 = find_qh1()
    while len(q1) < 4:
        q1 = find_qh1()
    prod_seed = [int(a * 49 + b) for a in best_q2 for b in q1]
    best_set = list(prod_seed)

    # Iterated local search (1-out / 2-in swaps) around best_set in Q_H^3 (117,649 verts)!
    cur = list(prod_seed)
    # Track conflict count against cur for every vertex in Q_H^3 (vectorized uint8!)
    conf_cnt = np.zeros(117649, dtype=np.int16)
    for p in cur:
        p0, p1, p2 = p // 2401, (p // 49) % 49, p % 49
        conf_cnt += (c1_b[p0, all_c0] & c1_b[p1, all_c1] & c1_b[p2, all_c2])
    cur_set = set(cur)
    for kick_round in range(25):
        # Free vertices (conf_cnt == 0, not in cur_set)
        while True:
            free = np.nonzero((conf_cnt == 0))[0]
            free = free[~np.isin(free, cur)] if free.size else free
            if free.size == 0:
                break
            pk = int(free[int(rng.integers(0, free.size))])
            cur.append(pk); cur_set.add(pk)
            p0, p1, p2 = pk // 2401, (pk // 49) % 49, pk % 49
            conf_cnt += (c1_b[p0, all_c0] & c1_b[p1, all_c1] & c1_b[p2, all_c2])
        if len(cur) > len(best_set):
            best_set = list(cur)
        # Kick k random vertices out and refill greedily!
        k_kick = int(rng.integers(2, max(3, min(14, len(cur) // 4))))
        for _ in range(k_kick):
            if not cur: break
            idx_r = int(rng.integers(0, len(cur)))
            rm_v = cur.pop(idx_r); cur_set.remove(rm_v)
            p0, p1, p2 = rm_v // 2401, (rm_v // 49) % 49, rm_v % 49
            conf_cnt -= (c1_b[p0, all_c0] & c1_b[p1, all_c1] & c1_b[p2, all_c2])
        # Refill preferring minimum-conflict additions
        for _ in range(180):
            free = np.nonzero(conf_cnt == 0)[0]
            if free.size == 0:
                break
            # Exclude already in cur (remember self adds +1 to conf_cnt, so conf_cnt==0 automatically excludes cur!)
            pk = int(free[int(rng.integers(0, free.size))])
            cur.append(pk); cur_set.add(pk)
            p0, p1, p2 = pk // 2401, (pk // 49) % 49, pk % 49
            conf_cnt += (c1_b[p0, all_c0] & c1_b[p1, all_c1] & c1_b[p2, all_c2])
        if len(cur) > len(best_set):
            best_set = list(cur)
        # Also restart from best_set periodically
        if kick_round % 6 == 5:
            cur = list(best_set); cur_set = set(cur)
            conf_cnt.fill(0)
            for p in cur:
                p0, p1, p2 = p // 2401, (p // 49) % 49, p % 49
                conf_cnt += (c1_b[p0, all_c0] & c1_b[p1, all_c1] & c1_b[p2, all_c2])

    # Also test exact cyclic/linear subgroups in F_7^6 (size 49, 343 -> check independent sets inside them!)
    # Check 30 random 2D/3D coset-shifted linear maps mod 7
    verts_qh = np.array([(x, y) for x in range(7) for y in range(7)], dtype=np.int16)
    for _ in range(120):
        # Random 2x6 matrix over F_7 -> 49 points; greedy max IS on 49*k!
        G = rng.integers(0, 7, size=(2, 6), dtype=np.int16)
        ab = np.array([(a, b) for a in range(7) for b in range(7)], dtype=np.int16)
        pts6 = (ab @ G) % 7
        ids = np.column_stack([pts6[:, 0] * 7 + pts6[:, 1], pts6[:, 2] * 7 + pts6[:, 3], pts6[:, 4] * 7 + pts6[:, 5]])
        # Check if independent!
        c_ok = (c1_b[ids[:, 0][:, None], ids[:, 0][None, :]]
                & c1_b[ids[:, 1][:, None], ids[:, 1][None, :]]
                & c1_b[ids[:, 2][:, None], ids[:, 2][None, :]])
        np.fill_diagonal(c_ok, False)
        if not np.any(c_ok):
            uniq = sorted(set(int(r[0]) * 2401 + int(r[1]) * 49 + int(r[2]) for r in ids))
            if len(uniq) > len(best_set):
                best_set = uniq
    return {"size": len(best_set), "verts": best_set}


def main() -> None:
    t0 = time.perf_counter()
    print(f"Move 36B starting on {N_CORES} cores...", flush=True)
    A_qh, A_bar, verts, S, Sc = build_qh()
    vt_qh = (VT_7 ** 3) / 7.0
    vt_ub_hom = (VT_7 ** 2) * vt_qh
    print(f"  Q_H built: |S|={len(S)}, |Sc|={len(Sc)}, vt(Q_H)={vt_qh:.6f}, vt(C_7^2 x Q_H)={vt_ub_hom:.4f}", flush=True)

    # 1. alpha(C_7^2; Q_Hbar) lower bound search (vs benchmark >= 53!)
    with ProcessPoolExecutor(max_workers=min(N_CORES, 32)) as ex:
        hom_outs = list(ex.map(_hom_sa_worker, [(A_bar, 250000, 36500 + i) for i in range(32)]))
    best_hom = max(hom_outs, key=lambda r: r["size"])
    print(f"  [alpha(C_7^2; Q_Hbar)] best={best_hom['size']} (lift={7*best_hom['size']}, benchmark>=53, trivial=21)", flush=True)

    # 2. alpha(Q_H^3) search (117,649 vertices, vs benchmark >= 121 to pass C23 rate 4.944147!)
    with ProcessPoolExecutor(max_workers=min(N_CORES, 32)) as ex:
        q3_outs = list(ex.map(_qh3_worker, [(A_qh, 36600 + i, 12) for i in range(32)]))
    best_q3 = max(q3_outs, key=lambda r: r["size"])
    # Verify best_q3 independent!
    vs = best_q3["verts"]
    c1_b = ((A_qh == 1) | (np.eye(49, dtype=np.uint8) == 1))
    u0 = np.array([v // 2401 for v in vs], dtype=np.int32)
    u1 = np.array([(v // 49) % 49 for v in vs], dtype=np.int32)
    u2 = np.array([v % 49 for v in vs], dtype=np.int32)
    bad = c1_b[u0[:, None], u0[None, :]] & c1_b[u1[:, None], u1[None, :]] & c1_b[u2[:, None], u2[None, :]]
    np.fill_diagonal(bad, False)
    assert not np.any(bad), "Q_H^3 witness invalid!"
    rate_q3 = len(vs) ** (1.0 / 3.0)
    print(f"  [alpha(Q_H^3)] best={len(vs)} (rate={rate_q3:.6f}, C23_target>=121/4.944147, valid=True)", flush=True)

    out = {
        "n_cores": N_CORES,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "scope": "Q_H one-way (Theta(Q_H)=vt(Q_H) => Theta(C_7)=vt(C_7))",
        "Q_H_invariants": {"n": 49, "S_size": len(S), "Sc_size": len(Sc), "vt_QH": vt_qh, "vt_C7sq_x_QH": vt_ub_hom},
        "alpha_C7sq_QHbar": {
            "best_lb": best_hom["size"], "trivial_lb": 21, "lift_in_C7_5": 7 * best_hom["size"],
            "benchmark_beat_367": 53, "beats_53": best_hom["size"] >= 53,
            "pairs": best_hom["pairs"],
        },
        "alpha_QH_pow3": {
            "best_lb": len(vs), "rate": rate_q3, "c23_target_size": 121, "beats_121": len(vs) >= 121,
            "valid_indep": True, "verts": vs,
        },
    }
    out_path = Path(__file__).with_name("move36b_qh_limits_wick_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE Move 36B in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
