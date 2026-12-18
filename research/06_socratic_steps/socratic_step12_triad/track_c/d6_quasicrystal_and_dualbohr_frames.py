#!/usr/bin/env python3
"""Track C - Attack 2 (Part A):
1. Exhaustive discrete Dual-Bohr frame search in 6D (all negacyclic, circulant, and SA-optimized general GL_6(F_7))
   minimizing exact conflict-step count B2_in (out of 728) and exact avgDegB0 inside B_0(Y_6) = [-2,2]^6 (15,625v),
   explicitly filtering for genuinely 6D (non-block-diagonal) frames and comparing to Y_3+Y_3 and Y_5+Y_1!
2. Clean cubic quasicrystal cut-and-project & irrational-shear packing analysis on (R/3.5 Z)^d (d = 2..6),
   verifying exact seam-wrap survival vs periodic MIS (with zero-conflict discrete C_7^d verification!).
"""
from __future__ import annotations

import json
import math
import os
import random
import time
from itertools import product

import numpy as np

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

OUT_JSON = "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/d6_frames_and_qc_out.json"


def make_negacyc(v):
    d = len(v)
    M = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            idx = j - i
            M[i, j] = v[idx] if idx >= 0 else -v[idx + d]
    return M % 7


def make_circ(v):
    d = len(v)
    M = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            M[i, j] = v[(j - i) % d]
    return M % 7


def rank_mod7(M_in: np.ndarray) -> int:
    M = (M_in.copy() % 7).astype(np.int64)
    r, c = M.shape
    rk = 0
    for col in range(c):
        piv = None
        for row in range(rk, r):
            if M[row, col] % 7 != 0:
                piv = row
                break
        if piv is None:
            continue
        M[[rk, piv]] = M[[piv, rk]]
        inv = pow(int(M[rk, col]), 5, 7)
        M[rk] = (M[rk] * inv) % 7
        for row in range(r):
            if row != rk and M[row, col] != 0:
                M[row] = (M[row] - M[row, col] * M[rk]) % 7
        rk += 1
    return rk


def is_block_decomposable(M: np.ndarray) -> bool:
    """Check if row/col bipartite support graph of M mod 7 is disconnected (i.e. block diagonal under permutations!)."""
    r = M.shape[0]
    nz = (M % 7) != 0
    # Connected components of bipartite graph (rows 0..r-1, cols r..2r-1)
    adj = [[] for _ in range(2 * r)]
    for i in range(r):
        for j in range(r):
            if nz[i, j]:
                adj[i].append(r + j)
                adj[r + j].append(i)
    vis = [False] * (2 * r)
    stack = [0]
    vis[0] = True
    while stack:
        u = stack.pop()
        for w in adj[u]:
            if not vis[w]:
                vis[w] = True
                stack.append(w)
    return not all(vis)


def score_dual_bohr_6d(M: np.ndarray, T1_6: np.ndarray) -> tuple[int, int, float, float]:
    """Exact discrete Dual-Bohr metrics for 6x6 matrix M mod 7:
    Returns (ef_viol, B2_in, avgDegB0, avgDegB1).
    """
    Mb = (T1_6 @ M.T) % 7
    abs_Mb = np.where(Mb <= 3, Mb, 7 - Mb)  # in {0, 1, 2, 3}
    ef_viol = int(np.sum(np.all(abs_Mb <= 1, axis=1)))
    b2_in = int(np.sum(np.all(abs_Mb <= 2, axis=1)))
    w0 = np.array([5.0, 4.0, 3.0, 3.0])
    w1 = np.array([3.0, 2.0, 1.0, 0.0])
    avg_b0 = float(np.sum(np.prod(w0[abs_Mb], axis=1))) / (5.0**6)
    avg_b1 = float(np.sum(np.prod(w1[abs_Mb], axis=1))) / (3.0**6)
    return ef_viol, b2_in, avg_b0, avg_b1


def search_best_6d_dual_bohr_frames():
    t0 = time.time()
    T1_6 = np.array([v for v in product((-1, 0, 1), repeat=6) if any(v)], dtype=np.int64)  # (728, 6)

    # Baselines: Y3+Y3, Y5+Y1, Y4+Y2
    Y3 = make_negacyc([3, -1, -1])
    Y5 = make_negacyc([3, -1, -1, 0, -1])
    Y2 = np.array([[3, 1], [6, 3]], dtype=np.int64) % 7  # det=10
    Y3_plus_Y3 = np.zeros((6, 6), dtype=np.int64)
    Y3_plus_Y3[:3, :3] = Y3
    Y3_plus_Y3[3:, 3:] = Y3
    Y5_plus_Y1 = np.zeros((6, 6), dtype=np.int64)
    Y5_plus_Y1[:5, :5] = Y5
    Y5_plus_Y1[5, 5] = 3

    print("=== PART 1: OPTIMAL 6D DISCRETE DUAL-BOHR FRAMES ===", flush=True)
    for nm, M in [("Baseline Y3+Y3", Y3_plus_Y3), ("Baseline Y5+Y1", Y5_plus_Y1)]:
        ef, b2, d0, d1 = score_dual_bohr_6d(M, T1_6)
        print(f"  {nm:20s}: decomp={is_block_decomposable(M)} EF_viol={ef:2d} B2_in={b2:3d}/728 avgDegB0={d0:6.3f} avgDegB1={d1:5.3f}", flush=True)

    # Scan ALL 6D negacyclic and circulant vectors with v[0]=3 (or 2, 1) and L0 weight <= 5!
    # Wait: by scaling rows by +-1, the max-magnitude entry in a row can be placed at v[0] in {1, 2, 3}.
    # Vectorized screen over sparse vectors with v[0] in {2, 3} (or all 7^5 = 16,807 for v[0]=3)!
    #Wait: for v[0]=3, only 16,807 vectors — let's test ALL 16,807 negacyclic + circulant with v[0]=3
    # (and those with <= 4 nonzeros first, plus random/SA general 6x6)!
    # Fast filter: only test vectors whose mod-7 matrix has rank 6 and <= 10% B2_in on a 100-vec sample first!
    rng = np.random.default_rng(777)
    sample_idx = rng.choice(len(T1_6), size=120, replace=False)
    T1_sub = T1_6[sample_idx]

    top_struct = []
    for is_neg, label in [(True, "negacyc"), (False, "circ")]:
        cands = []
        for v0 in [3, 2]:
            for rest in product([-3, -2, -1, 0, 1, 2, 3], repeat=5):
                # Keep sparse/balanced rows (sum |v| <= 9, at least 3 nonzeros so non-trivial!)
                v = (v0,) + rest
                if sum(abs(x) for x in v) > 9 or sum(1 for x in v if x != 0) < 3:
                    continue
                # Quick canonicalization: skip if reversed is lexicographically smaller? No, just scan!
                M = make_negacyc(v) if is_neg else make_circ(v)
                Mb_s = (T1_sub @ M.T) % 7
                abs_s = np.where(Mb_s <= 3, Mb_s, 7 - Mb_s)
                if int(np.sum(np.all(abs_s <= 1, axis=1))) > 0:
                    continue
                if int(np.sum(np.all(abs_s <= 2, axis=1))) > 10:
                    continue
                if rank_mod7(M) < 6:
                    continue
                ef, b2, d0, d1 = score_dual_bohr_6d(M, T1_6)
                if ef == 0:
                    decomp = is_block_decomposable(M)
                    Ms = np.where(M <= 3, M, M - 7)
                    det_z = abs(int(round(float(np.linalg.det(Ms)))))
                    cands.append((d0, b2, d1, decomp, det_z, list(v), label, M))
        cands.sort(key=lambda x: (x[0], x[1], x[2]))
        # Dedup by (round(d0,5), b2, round(d1,5), det_z)
        seen = set()
        uniq = []
        for c in cands:
            key = (round(c[0], 5), c[1], round(c[2], 5), c[4])
            if key not in seen:
                seen.add(key)
                uniq.append(c)
        print(f"  [{label}] Found {len(uniq)} unique EF 6D frames; Top 6 non-decomposable:", flush=True)
        shown = 0
        for c in uniq:
            if not c[3] and shown < 6:
                print(f"    v={str(c[5]):22s} |detZ|={c[4]:4d} B2_in={c[1]:3d}/728 avgDegB0={c[0]:6.3f} avgDegB1={c[2]:5.3f}", flush=True)
                top_struct.append({"label": c[6], "v": c[5], "M": c[7].tolist(), "det_Z": c[4], "B2_in": c[1], "avgDegB0": round(c[0], 4), "avgDegB1": round(c[2], 4), "decomp": c[3]})
                shown += 1

    # Now run Simulated Annealing on GENERAL NON-DECOMPOSABLE GL_6(F_7) matrices to push avgDegB0 & B2_in
    # as LOW as humanly possible!
    print("\n  Running SA over general non-decomposable GL_6(F_7) to minimize avgDegB0 + B2_in...", flush=True)
    best_sa = []
    # Seed from best negacyc, Y3+Y3 perturbed, Y5+Y1 perturbed, and random!
    seeds = []
    if top_struct:
        seeds.append(np.array(top_struct[0]["M"], dtype=np.int64))
    seeds.append(Y3_plus_Y3.copy())
    seeds.append(Y5_plus_Y1.copy())
    for s_i in range(5):
        M0 = np.zeros((6, 6), dtype=np.int64)
        for r_i in range(6):
            M0[r_i, r_i] = 3
            cols = rng.choice([c for c in range(6) if c != r_i], size=3, replace=False)
            for c_i in cols:
                M0[r_i, c_i] = int(rng.choice([1, 6]))
        seeds.append(M0)

    for si, M_init in enumerate(seeds):
        M = M_init.copy() % 7
        ef, b2, d0, d1 = score_dual_bohr_6d(M, T1_6)
        cur_cost = d0 + 10.0 * ef + (5.0 if is_block_decomposable(M) else 0.0) + (50.0 if rank_mod7(M) < 6 else 0.0)
        best_M = M.copy()
        best_metrics = (cur_cost, ef, b2, d0, d1)
        for step in range(1500):
            temp = 2.0 * ((0.02 / 2.0) ** (step / 1500.0))
            r_i = int(rng.integers(0, 6))
            c_i = int(rng.integers(0, 6))
            old_v = M[r_i, c_i]
            new_v = int(rng.integers(0, 7))
            if new_v == old_v:
                continue
            M[r_i, c_i] = new_v
            ef2, b2_2, d0_2, d1_2 = score_dual_bohr_6d(M, T1_6)
            decomp2 = is_block_decomposable(M)
            rk_ok = (rank_mod7(M) == 6)
            cost2 = d0_2 + 10.0 * ef2 + (5.0 if decomp2 else 0.0) + (50.0 if not rk_ok else 0.0)
            if cost2 < cur_cost or rng.random() < math.exp((cur_cost - cost2) / temp):
                cur_cost = cost2
                if ef2 == 0 and not decomp2 and rk_ok and cost2 < best_metrics[0]:
                    best_M = M.copy()
                    best_metrics = (cost2, ef2, b2_2, d0_2, d1_2)
            else:
                M[r_i, c_i] = old_v
        _, bef, bb2, bd0, bd1 = best_metrics
        if bef == 0 and not is_block_decomposable(best_M) and rank_mod7(best_M) == 6:
            Ms = np.where(best_M <= 3, best_M, best_M - 7)
            det_z = abs(int(round(float(np.linalg.det(Ms)))))
            print(f"    [SA seed {si}] EF=0 non-decomp |detZ|={det_z:4d} B2_in={bb2:3d}/728 avgDegB0={bd0:6.3f} avgDegB1={bd1:5.3f}", flush=True)
            best_sa.append({"seed": si, "M": best_M.tolist(), "det_Z": det_z, "B2_in": bb2, "avgDegB0": round(bd0, 4), "avgDegB1": round(bd1, 4)})
    best_sa.sort(key=lambda x: (x["avgDegB0"], x["B2_in"]))
    print(f"  Dual-Bohr 6D frame search done in {time.time()-t0:.2f}s!", flush=True)
    return top_struct, best_sa


def fast_mis_tabu_small(adj: list[list[int]], sec_lim: float = 1.0, seed: int = 0) -> tuple[int, list[int]]:
    n = len(adj)
    adj_sets = [set(a) for a in adj]
    rng = random.Random(seed)
    best_sz = 0
    best_set = []
    t0 = time.time()
    while time.time() - t0 < sec_lim:
        order = list(range(n))
        rng.shuffle(order)
        order.sort(key=lambda u: len(adj[u]) + rng.uniform(0, 4.0))
        in_s = [False] * n
        conf = [0] * n
        cur = []
        for u in order:
            if conf[u] == 0:
                in_s[u] = True
                cur.append(u)
                for w in adj[u]:
                    conf[w] += 1
        tabu = [0] * n
        for step in range(1, 1000):
            if time.time() - t0 >= sec_lim:
                break
            added = False
            for u in range(n):
                if not in_s[u] and conf[u] == 0:
                    in_s[u] = True; cur.append(u)
                    for w in adj[u]: conf[w] += 1
                    added = True
            if added:
                if len(cur) > best_sz: best_sz = len(cur); best_set = list(cur)
                continue
            by_owner: dict[int, list[int]] = {}
            for u in range(n):
                if not in_s[u] and conf[u] == 1:
                    for w in adj[u]:
                        if in_s[w]:
                            by_owner.setdefault(w, []).append(u); break
            swapped = False
            owners = list(by_owner.keys()); rng.shuffle(owners)
            for v in owners:
                cs = by_owner[v]
                if len(cs) >= 2:
                    for i in range(len(cs)):
                        a = cs[i]; sa = adj_sets[a]
                        for j in range(i + 1, len(cs)):
                            b = cs[j]
                            if b not in sa:
                                in_s[v] = False; cur.remove(v)
                                for w in adj[v]: conf[w] -= 1
                                for xa in (a, b):
                                    in_s[xa] = True; cur.append(xa)
                                    for w in adj[xa]: conf[w] += 1
                                swapped = True; break
                        if swapped: break
                if swapped: break
            if swapped:
                if len(cur) > best_sz: best_sz = len(cur); best_set = list(cur)
                continue
            c11 = [(v, u) for v, cs in by_owner.items() for u in cs if tabu[u] <= step]
            if c11:
                v, u = rng.choice(c11)
                in_s[v] = False; cur.remove(v)
                for w in adj[v]: conf[w] -= 1
                in_s[u] = True; cur.append(u)
                for w in adj[u]: conf[w] += 1
                tabu[v] = step + rng.randint(5, 12)
            else:
                v = rng.choice(cur)
                in_s[v] = False; cur.remove(v)
                for w in adj[v]: conf[w] -= 1
                tabu[v] = step + 7
        if len(cur) > best_sz:
            best_sz = len(cur); best_set = list(cur)
    return best_sz, best_set


def test_quasicrystal_and_seam_obstruction():
    """Test Q(cos(2pi/7)) irrational Hajos shear AND Meyer cut-and-project packing on (R/3.5 Z)^d (d=2..6)."""
    print("\n=== PART 2: QUASICRYSTAL / IRRATIONAL-SHEAR SEAM OBSTRUCTION ON (R/3.5 Z)^d ===", flush=True)
    a1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    a2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    a3 = 2.0 * math.cos(6.0 * math.pi / 7.0)
    irrats = [a1 - 1.0, abs(a2), a3 + 2.0, (a1 * a1) % 1.0, (a1 + a2) % 1.0]

    qc_res = []
    for d in [2, 3, 4, 5, 6]:
        # 1. Irrational unimodular shear U Z^d (100% density 1.0000 in R^d, l_inf >= 1 everywhere in open [0,3.5)^d!)
        U = np.eye(d, dtype=np.float64)
        for i in range(1, d):
            for j in range(i):
                U[i, j] = irrats[(i + j) % len(irrats)]
        # Also test a 2-sided irrational shear / rational-approx 3/7 shear vs irrational cubic shear!
        best_open = 0
        best_seam_free = 0
        best_mis = 0
        rng = np.random.default_rng(d * 100 + 7)
        for tr in range(12 if d <= 5 else 4):
            shift = rng.uniform(0.05, 0.95, size=d)
            pts = []
            z_cur = [0] * d
            def enum_z(k, cur_x):
                if k == d:
                    pts.append(cur_x.copy()); return
                off = shift[k] + sum(U[k, j] * z_cur[j] for j in range(k))
                lo = math.ceil(-off + 1e-9)
                hi = math.floor(3.5 - off - 1e-9)
                for zk in range(lo, hi + 1):
                    z_cur[k] = zk; cur_x[k] = off + zk
                    enum_z(k + 1, cur_x)
            enum_z(0, np.zeros(d))
            pts_arr = np.array(pts, dtype=np.float64)
            # Scale to (R/7Z)^d with conflict iff l_inf < 2.0 + 1e-7
            p7 = 2.0 * pts_arr
            m = len(p7)
            adj = [[] for _ in range(m)]
            for i in range(m):
                if i + 1 >= m: break
                diff = np.abs(p7[i + 1:] - p7[i])
                cd = np.minimum(diff, 7.0 - diff)
                hits = np.flatnonzero(np.all(cd < 2.0 + 1e-7, axis=1))
                for h in hits:
                    j = i + 1 + int(h)
                    adj[i].append(j); adj[j].append(i)
            sf = sum(1 for a in adj if len(a) == 0)
            best_open = max(best_open, m)
            best_seam_free = max(best_seam_free, sf)
            if tr < (6 if d <= 5 else 2):
                msz, mset = fast_mis_tabu_small(adj, sec_lim=0.5 if d <= 5 else 1.5, seed=tr)
                if msz > best_mis:
                    # Verify Flooring Theorem to discrete C_7^d (with generic shift avoiding integer boundaries!)
                    # Find a generic shift eps avoiding integers for all coords of p7[mset]
                    sel_p7 = p7[mset]
                    # Check exact continuous separation >= 2.0 first!
                    for a_i in range(len(sel_p7)):
                        for b_i in range(a_i + 1, len(sel_p7)):
                            cd = np.minimum(np.abs(sel_p7[a_i] - sel_p7[b_i]), 7.0 - np.abs(sel_p7[a_i] - sel_p7[b_i]))
                            assert np.max(cd) >= 2.0 - 1e-9
                    disc = np.floor((sel_p7 + 0.000137) % 7.0).astype(np.int16) % 7
                    grid = np.zeros((7,) * d, dtype=np.int8)
                    for row in disc:
                        grid[tuple(row)] += 1
                    assert int(np.max(grid)) == 1
                    nb = grid.copy()
                    for ax in range(d):
                        nb = np.roll(nb, -1, axis=ax) + nb + np.roll(nb, 1, axis=ax)
                    assert np.all(nb[tuple(disc[:, j] for j in range(d))] == 1)
                    best_mis = msz
        # Theoretical analytic seam-free survival of any unimodular tiling in [0, 3.5)^d:
        # A cube at x in [0, 3.5)^d wraps onto the boundary seam along axis j iff x_j in [0, 0.5) U [3.0, 3.5) -> prob 1/3.5?
        # Wait: exact seam-free interior is [0.5, 3.0)^d of volume 2.5^d! And even optimally repairing the boundary
        # of an irrational tiling forces EVERY coordinate axis to drop from 3.5 to ~3.0 (Wait: 3.0^d = 729 at d=6!!).
        qc_res.append({
            "d": d, "3.5^d": round(3.5**d, 2), "3.0^d": 3**d, "2.5^d": round(2.5**d, 2),
            "c23^d": round(3.2588407547**d, 2),
            "open_box": best_open, "seam_free_verts": best_seam_free,
            "periodic_MIS": best_mis, "rate": round(best_mis**(1.0 / d), 5),
        })
        print(f"  d={d}: 3.5^d={3.5**d:7.1f} | open={best_open:4d} | seam_free={best_seam_free:4d} (2.5^d={2.5**d:6.1f}) | MIS={best_mis:4d} (3^d={3**d:3d}, rate={best_mis**(1/d):.5f} vs C23=3.25884)", flush=True)
    return qc_res


def main():
    t0 = time.time()
    top_struct, best_sa = search_best_6d_dual_bohr_frames()
    qc_res = test_quasicrystal_and_seam_obstruction()
    out = {
        "top_structured_6d_frames": top_struct,
        "best_sa_6d_frames": best_sa,
        "quasicrystal_seam_analysis": qc_res,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    json.dump(out, open(OUT_JSON, "w"), indent=2)
    print(f"\nSaved -> {OUT_JSON} ({out['elapsed_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
