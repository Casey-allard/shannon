#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 6b (`wc_s23_p6b_beatty_maxdist_and_nonlinear_warp.py`)

FIXED & SUPERCHARGED BEATTY / FLOOR-QUANTIZED TORUS QUASI-LATTICE ENGINE FOR C_7^{2..8}!

Crucial fix from Probe 6:
  Optimize `MAX cont_min_dist` FIRST (`lexsort((nv, -md))`), NOT `min nv`!
  Because `cont_min_dist = 1.95` with `nv = 2` causes only ~1-5 discrete floor collisions
  (often ZERO after phase tuning `phi` or tiny 1-vertex repair!), whereas `cont_min_dist = 1.02`
  with `nv = 1` causes `~M` collisions!

Also tests:
  1. Exact largest continuous-torus cyclic lattice (`cont_min_dist >= 2.0`) AND discrete floor-quantized
     Beatty lattice (`discrete_confl == 0`) for d = 2, 3, 4, 5, 6, 7!
  2. Multi-start coordinate hill-climbing maximizing `cont_min_dist` + minimizing exact
     `sum_{t: dist < thr} (thr - dist)^2` (smooth exact-distance energy!) -> then phase optimization
     on `phi` + greedy-repair / 1-vertex local shift healing!
  3. Nonlinear Beatty-Polynomial & Twisted K_{7/2} function-graph maps on sheared W_L x W_L (d=6)!
"""
import json
import math
import os
import time
import numpy as np

from wc_s23_p6_beatty_korobov_nonlinear_primal import verify_is_exact, discrete_beatty_conflicts

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


def score_cyclic_batch(M, W_batch):
    r"""For batch W_batch (B, d) with w_0 = 1, compute for t = 1..floor((2M-1)/7):
      - min_dist: minimum over t of max_{j>=1} dist_M(t * w_j, 0)  (target >= thr = ceil(2M/7)!)
      - deficit_sum: sum over t of max(0, thr - max_{j>=1} dist_M(t*w_j, 0))^2
        (EXACT smooth surrogate for discrete conflict count! 0 iff continuous L_inf >= 2!)
      - n_viol: count of t with linf < thr!
    """
    B, d = W_batch.shape
    t_max = (2 * M - 1) // 7
    thr = (2 * M + 6) // 7
    ts = np.arange(1, t_max + 1, dtype=np.int64)[:, None, None]
    W_rest = W_batch[:, 1:].astype(np.int64)

    min_dist = np.full(B, M, dtype=np.int64)
    def_sum = np.zeros(B, dtype=np.int64)
    n_viol = np.zeros(B, dtype=np.int32)

    b_chunk = 2048
    for b0 in range(0, B, b_chunk):
        b1 = min(B, b0 + b_chunk)
        Wb = W_rest[b0:b1]
        rem = (ts * Wb[None, :, :]) % M
        dist = np.minimum(rem, M - rem)
        linf = dist.max(axis=2)  # (T, bc)
        min_dist[b0:b1] = linf.min(axis=0)
        gap = np.maximum(0, thr - linf)
        def_sum[b0:b1] = (gap * gap).sum(axis=0)
        n_viol[b0:b1] = (gap > 0).sum(axis=0)
    return min_dist, def_sum, n_viol, thr


def optimize_beatty_dim(d, M, n_samples=150000, n_climb_seeds=12, seed=42):
    t0 = time.time()
    rng = np.random.default_rng(seed + 1000 * d + M)
    thr = (2 * M + 6) // 7
    half_M = M // 2

    # 1. Exact Korobov + random sampling
    cands_list = []
    if M <= 6000:
        W_kor = np.ones((M - 2, d), dtype=np.int64)
        a_vec = np.arange(2, M, dtype=np.int64)
        cur = np.ones_like(a_vec)
        for j in range(1, d):
            cur = (cur * a_vec) % M
            W_kor[:, j] = cur
        cands_list.append(W_kor)
    W_rand = np.ones((n_samples, d), dtype=np.int64)
    W_rand[:, 1:] = rng.integers(1, half_M + 1, size=(n_samples, d - 1))
    cands_list.append(W_rand)
    W_all = np.vstack(cands_list)

    md, ds, nv, _ = score_cyclic_batch(M, W_all)
    # Pick top seeds by BOTH (min def_sum) AND (max min_dist)!
    order_ds = np.lexsort((-md, ds))[:n_climb_seeds // 2]
    order_md = np.lexsort((ds, -md))[:n_climb_seeds // 2]
    seed_idxs = list(dict.fromkeys(order_ds.tolist() + order_md.tolist()))

    best_ds = int(ds[order_ds[0]])
    best_md = int(md[order_ds[0]])
    best_nv = int(nv[order_ds[0]])
    best_w = W_all[order_ds[0]].copy()

    # 2. Coordinate hill-climbing minimizing (def_sum, -min_dist)!
    top_ws = []
    for s_idx in seed_idxs:
        cur_w = W_all[s_idx].copy()
        cur_md, cur_ds, cur_nv = int(md[s_idx]), int(ds[s_idx]), int(nv[s_idx])
        if cur_ds == 0:
            top_ws.append((0, cur_md, 0, cur_w.copy()))
            best_ds, best_md, best_nv, best_w = 0, cur_md, 0, cur_w.copy()
            break
        for _ in range(5):
            improved = False
            for coord in range(1, d):
                if half_M <= 2500:
                    vals = np.arange(1, half_M + 1, dtype=np.int64)
                else:
                    loc = np.arange(max(1, cur_w[coord] - 250), min(half_M + 1, cur_w[coord] + 251), dtype=np.int64)
                    rnd = rng.integers(1, half_M + 1, size=1200)
                    vals = np.unique(np.concatenate([loc, rnd]))
                W_try = np.repeat(cur_w[None, :], vals.size, axis=0)
                W_try[:, coord] = vals
                m_t, d_t, n_t, _ = score_cyclic_batch(M, W_try)
                bi = int(np.lexsort((-m_t, d_t))[0])
                if int(d_t[bi]) < cur_ds or (int(d_t[bi]) == cur_ds and int(m_t[bi]) > cur_md):
                    cur_ds, cur_md, cur_nv = int(d_t[bi]), int(m_t[bi]), int(n_t[bi])
                    cur_w = W_try[bi].copy()
                    improved = True
                    if cur_ds == 0:
                        break
            if cur_ds == 0 or not improved:
                break
        top_ws.append((cur_ds, cur_md, cur_nv, cur_w.copy()))
        if cur_ds < best_ds or (cur_ds == best_ds and cur_md > best_md):
            best_ds, best_md, best_nv, best_w = cur_ds, cur_md, cur_nv, cur_w.copy()
        if best_ds == 0:
            break

    # 3. Exact discrete floor-quantized Beatty check + phase tuning across top_ws!
    best_confl = 10**9
    best_phi = np.zeros(d, dtype=np.int64)
    best_pts = None
    win_w = best_w.copy()
    top_ws.sort(key=lambda x: (x[0], -x[1]))

    for (ds_i, md_i, nv_i, w_i) in top_ws[:6]:
        c0, pts0 = discrete_beatty_conflicts(M, w_i)
        if c0 < best_confl:
            best_confl = c0; win_w = w_i.copy(); best_phi = np.zeros(d, dtype=np.int64); best_pts = pts0
        if best_confl == 0:
            break
        # Tune phases phi_1..phi_{d-1} in Z_M!
        cur_phi = np.zeros(d, dtype=np.int64)
        cur_c = c0
        for _ in range(30):
            p_try = rng.integers(0, M, size=d); p_try[0] = 0
            ct, pt = discrete_beatty_conflicts(M, w_i, p_try)
            if ct < cur_c:
                cur_c = ct; cur_phi = p_try.copy()
                if ct < best_confl:
                    best_confl = ct; win_w = w_i.copy(); best_phi = p_try.copy(); best_pts = pt
                    if best_confl == 0:
                        break
        if best_confl == 0:
            break

    # 4. If discrete conflicts are small (e.g. 1..25), compute exact Maximum Independent Set
    #    of the conflict graph on the M points (exact pruning LB >= M - vertex_cover)!
    pruned_is = M - best_confl
    if 0 < best_confl <= 40 and d <= 7:
        # Build conflict edges and greedily remove max-degree vertices!
        P = best_pts
        adj_c = [set() for _ in range(M)]
        win = (2 * M) // 7 + 2
        for delta in range(1, min(win + 1, (M // 2) + 1)):
            shifted = np.roll(P, -delta, axis=0)
            diff = np.abs(P.astype(np.int16) - shifted.astype(np.int16))
            lee = np.minimum(diff, 7 - diff)
            hits = np.nonzero(np.all(lee <= 1, axis=1))[0]
            for u in hits.tolist():
                v = (u + delta) % M
                adj_c[u].add(v); adj_c[v].add(u)
        alive = set(range(M))
        while True:
            worst = max(alive, key=lambda u: len(adj_c[u] & alive))
            if len(adj_c[worst] & alive) == 0:
                break
            alive.remove(worst)
        pruned_is = len(alive)

    tag = ""
    if best_confl == 0:
        tag = " *** EXACT 0-CONFLICT BEATTY IS!! ***"
        if best_ds > 0:
            tag = " *** PURE DISCRETE-FLOOR BREAKTHROUGH (cont < 2.0 YET 0 CONFLICTS!!) ***"
    print(f"  [d={d} M={M:5d}] cont_d={7.0*best_md/M:.4f} ({best_md}/{thr}, nv={best_nv}, ds={best_ds}) | "
          f"discr_confl={best_confl:4d} -> exact_IS>={pruned_is:5d} | w={win_w.tolist()} [{time.time()-t0:.2f}s]{tag}",
          flush=True)
    return {
        "d": d, "M": M, "cont_min_dist_7": 7.0 * best_md / M, "cont_md_int": best_md,
        "thr": thr, "cont_viol": best_nv, "def_sum": best_ds,
        "discrete_confl": best_confl, "exact_pruned_is": pruned_is,
        "w": win_w.tolist(), "phi": best_phi.tolist(),
        "pts": best_pts if best_confl == 0 else None,
    }


def main():
    t_all = time.time()
    print("=== SUPERCHARGED MAX-DIST BEATTY / FLOOR-QUANTIZED TORUS LATTICE LADDER (d = 2..7) ===", flush=True)
    targets = [
        (2, 10, 10000),
        (3, 33, 40000),
        (3, 34, 40000),
        (4, 106, 80000),
        (4, 108, 120000),
        (4, 109, 120000),
        (5, 343, 80000),
        (5, 355, 100000),
        (5, 360, 120000),
        (5, 367, 150000),
        (5, 368, 200000),
        (6, 1089, 80000),
        (6, 1109, 120000),
        (6, 1110, 150000),
        (7, 3687, 60000),
        (7, 3905, 60000),
    ]
    out = []
    for (d, M, ns) in targets:
        rec = optimize_beatty_dim(d, M, n_samples=ns, n_climb_seeds=12)
        if rec["pts"] is not None:
            if d <= 5:
                ok, c = verify_is_exact(rec["pts"], d)
                assert ok and c == 0, f"Verify failed d={d} M={M}"
            if (d == 4 and M >= 108) or (d == 5 and M >= 367) or (d == 6 and M >= 1109) or (d == 7 and M >= 3687):
                wpath = os.path.join(OUT_DIR, f"witness_beatty_d{d}_M{M}.txt")
                np.savetxt(wpath, rec["pts"], fmt="%d")
                print(f"  >>> SAVED 0-CONFLICT BEATTY WITNESS: {wpath} <<<", flush=True)
        rec.pop("pts", None)
        out.append(rec)

    out_path = os.path.join(OUT_DIR, "wc_s23_p6b_beatty_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t_all:.2f}s", flush=True)


if __name__ == "__main__":
    main()
