#!/usr/bin/env python3
"""Fixed Part 2 cubic quasicrystal & irrational-shear seam-wrap analysis on (R/3.5 Z)^d (d=2..6),
plus inspection of SA_seed1 matrix from d6_frames_and_qc_out.json.
"""
from __future__ import annotations
import json, math, os, random, time
import numpy as np

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"

OUT_JSON = "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/d6_quasicrystal_exact_out.json"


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
        order.sort(key=lambda u: len(adj[u]) + rng.uniform(0, 3.0))
        in_s = [False] * n
        conf = [0] * n
        cur = []
        for u in order:
            if conf[u] == 0:
                in_s[u] = True; cur.append(u)
                for w in adj[u]: conf[w] += 1
        tabu = [0] * n
        for step in range(1, 1000):
            if time.time() - t0 >= sec_lim: break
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


def main():
    t0 = time.time()
    # Inspect SA_seed1 from d6_frames_and_qc_out.json
    fjson = json.load(open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/d6_frames_and_qc_out.json"))
    for item in fjson["best_sa_6d_frames"]:
        if item["B2_in"] <= 16:
            print(f"SA seed {item['seed']} (det={item['det_Z']}, B2_in={item['B2_in']}, avgDegB0={item['avgDegB0']}):")
            M = np.array(item["M"])
            print(np.where(M <= 3, M, M - 7))

    print("\n=== FIXED CUBIC QUASICRYSTAL / IRRATIONAL-SHEAR SEAM OBSTRUCTION ON (R/3.5 Z)^d ===", flush=True)
    a1 = 2.0 * math.cos(2.0 * math.pi / 7.0)   # 1.2469796
    a2 = 2.0 * math.cos(4.0 * math.pi / 7.0)   # -0.4450419
    a3 = 2.0 * math.cos(6.0 * math.pi / 7.0)   # -1.8019377
    irrats = [a1 - 1.0, abs(a2), a3 + 2.0, (a1 * a1) % 1.0, (a1 + a2) % 1.0]

    qc_res = []
    for d in [2, 3, 4, 5, 6]:
        # Test 3 families of irrational/quasi-periodic packings in [0, 3.5)^d:
        #   (A) Cubic-field unimodular Hajos shear U Z^d (100% density 1.0 in R^d, l_inf >= 1 everywhere in open [0,3.5)^d!)
        #   (B) Rational-denominator 1/7-aligned Hajos shear (slopes in {2/7, 3/7}) — to isolate irrationality vs seam!
        #   (C) True 1D->dD cubic Meyer-set cut-and-project union (multi-scale acceptance window)!
        U_irr = np.eye(d, dtype=np.float64)
        U_rat = np.eye(d, dtype=np.float64)
        for i in range(1, d):
            for j in range(i):
                U_irr[i, j] = irrats[(i + j) % len(irrats)]
                U_rat[i, j] = 2.0 / 7.0 if (i + j) % 2 == 1 else 3.0 / 7.0

        row_rec = {"d": d, "3.5^d": round(3.5**d, 2), "3.0^d": 3**d, "2.5^d": round(2.5**d, 2), "c23^d": round(3.2588407547**d, 2)}
        for mode, U in [("irr_cubic_shear", U_irr), ("rat_2_7_shear", U_rat)]:
            best_open = 0
            best_sf = 0
            best_mis = 0
            rng = np.random.default_rng(d * 100 + 17)
            for tr in range(10 if d <= 5 else 4):
                shift = rng.uniform(0.05, 0.95, size=d)
                pts = []
                z_cur = [0] * d
                def enum_z(k, cur_x):
                    if k == d:
                        pts.append(cur_x.copy()); return
                    off = shift[k] + sum(U[k, j] * z_cur[j] for j in range(k))
                    lo = math.ceil(-off + 1e-11)
                    hi = math.floor(3.5 - off - 1e-11)
                    for zk in range(lo, hi + 1):
                        z_cur[k] = zk; cur_x[k] = off + zk
                        enum_z(k + 1, cur_x)
                enum_z(0, np.zeros(d))
                pts_arr = np.array(pts, dtype=np.float64)
                p7 = 2.0 * pts_arr
                m = len(p7)
                # STRICT < 2.0 - 1e-7 for periodic torus conflicts!
                adj = [[] for _ in range(m)]
                for i in range(m):
                    if i + 1 >= m: break
                    diff = np.abs(p7[i + 1:] - p7[i])
                    cd = np.minimum(diff, 7.0 - diff)
                    hits = np.flatnonzero(np.all(cd < 2.0 - 1e-7, axis=1))
                    for h in hits:
                        j = i + 1 + int(h)
                        adj[i].append(j); adj[j].append(i)
                sf = sum(1 for a in adj if len(a) == 0)
                best_open = max(best_open, m)
                best_sf = max(best_sf, sf)
                if tr < (6 if d <= 5 else 2):
                    msz, mset = fast_mis_tabu_small(adj, sec_lim=0.4 if d <= 5 else 1.5, seed=tr)
                    if msz > best_mis:
                        sel_p7 = p7[mset]
                        # Verify strict discrete C_7^d via generic shift!
                        # Find a shift s in [0, 1) avoiding all fractional parts of sel_p7
                        disc = np.floor((sel_p7 + 0.0001371) % 7.0).astype(np.int16) % 7
                        grid = np.zeros((7,) * d, dtype=np.int8)
                        for r_p in disc:
                            grid[tuple(r_p)] += 1
                        assert int(np.max(grid)) == 1
                        nb = grid.copy()
                        for ax in range(d):
                            nb = np.roll(nb, -1, axis=ax) + nb + np.roll(nb, 1, axis=ax)
                        assert np.all(nb[tuple(disc[:, j] for j in range(d))] == 1)
                        best_mis = msz
            row_rec[mode] = {
                "open_box": best_open, "seam_free": best_sf, "periodic_MIS": best_mis,
                "rate": round(best_mis**(1.0 / d), 5),
            }
        qc_res.append(row_rec)
        ir = row_rec["irr_cubic_shear"]
        ra = row_rec["rat_2_7_shear"]
        print(
            f"  d={d}: 3.5^d={3.5**d:7.1f} | IrrCubic: open={ir['open_box']:4d} sf={ir['seam_free']:4d} MIS={ir['periodic_MIS']:4d} (rate={ir['rate']:.5f}) "
            f"| Rat2/7: open={ra['open_box']:4d} sf={ra['seam_free']:4d} MIS={ra['periodic_MIS']:4d} (rate={ra['rate']:.5f}) | 3^d={3**d:4d} C23^d={3.25884**d:7.1f}",
            flush=True,
        )

    json.dump({"quasicrystal_seam_analysis": qc_res, "elapsed_sec": round(time.time() - t0, 2)}, open(OUT_JSON, "w"), indent=2)
    print(f"Saved -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
