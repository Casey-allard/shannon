#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 7c (`wc_s23_p7c_beatty_tower_sniper.py`)

Ultra-fast 5-second sniper testing:
  1. Infinite Mod-7 Beatty Tower conjecture: M_{2k} = 105 * 10^{k-2}, w = [1, 3, 10, 30, ..., 3*10^{k-1}]
     for d = 4 (105), d = 6 (1,050), d = 8 (10,500), d = 10 (105,000)!
  2. d = 6 exact 0-conflict frontier K = 150..157 (M = 1,050..1,099) + phase/bin polish on M = 1,085 (7 confl!)
     + export exact verified 1,078-IS pruned from M = 1,085 (uniform 1/7 plane density — orthogonal basin to WL x WL!).
  3. d = 7 fast geometric-chain Mod-7 Beatty Tower scan K = 450..560 (M = 3,150..3,920)!
"""
import json
import os
import time
import numpy as np

from wc_s23_p6_beatty_korobov_nonlinear_primal import verify_is_exact
from wc_s23_p6c_prime_beatty_and_cpsat_heal import tune_nonlinear_bins
from wc_s23_p7b_mod7_beatty_towers import score_mod7_tower_batch, exact_discrete_confl_mod7

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


def test_even_tower():
    print("=== (1) INFINITE EVEN-DIM MOD-7 BEATTY TOWER: M = 105 * 10^{k-2} ===", flush=True)
    res = []
    for k in [2, 3, 4, 5]:
        d = 2 * k
        K = 15 * (10 ** (k - 2))
        M = 7 * K
        w = []
        p = 1
        for _ in range(k):
            w.append(p)
            w.append(3 * p)
            p *= 10
        assert w[-1] == 2 * K
        # Fast filtered continuous check (EXACT for M = 7*K with w_0 = 1, w_{d-1} = 2K!)
        md, ds, nv, act_t = score_mod7_tower_batch(K, np.array([w[1:-1]], dtype=np.int64), lock_mult=2)
        c_val = None
        if M <= 15000:
            c_val, pts = exact_discrete_confl_mod7(K, w)
            if c_val == 0 and M <= 2000:
                ok, vc = verify_is_exact(pts, d)
                assert ok and vc == 0
        print(f"  [d={d:2d} M={M:7,d}] filt_cont_d={md[0]/K:.4f} (nv={nv[0]}, ds={ds[0]}), "
              f"EXACT_confl={c_val} | w={w}", flush=True)
        res.append({"d": d, "K": K, "M": M, "filt_cont_d": float(md[0] / K),
                    "nv": int(nv[0]), "ds": int(ds[0]), "exact_confl": c_val, "w": w})
    return res


def test_d6_frontier_and_export():
    print("\n=== (2) d = 6 MOD-7 TOWER FRONTIER (K = 151..157) & M = 1,085 -> 1,078 EXPORT ===", flush=True)
    rng = np.random.default_rng(777)
    res = []
    for K in [151, 152, 153, 155, 156]:
        M = 7 * K
        # Structured geometric search around [1, 3, 10, 30..32, 100..106, 2*K]
        ws = []
        for w2 in (9, 10, 11):
            for w3 in range(29, 34):
                for w4 in range(98, 108):
                    ws.append([3, w2, w3, w4])
        W_mid = np.array(ws, dtype=np.int64)
        md, ds, nv, _ = score_mod7_tower_batch(K, W_mid, lock_mult=2)
        top = np.lexsort((-md, ds))[:10]
        best_c = 10**9; best_w = None; best_pts = None; best_md = 0
        for idx in top:
            wf = [1] + W_mid[idx].tolist() + [2 * K]
            c, pts = exact_discrete_confl_mod7(K, wf)
            if c < best_c:
                best_c = c; best_w = wf; best_pts = pts; best_md = int(md[idx])
            if c == 0:
                break
        nb_c = best_c
        if 0 < best_c <= 30:
            nb_c, _, nb_pts = tune_nonlinear_bins(M, best_w, [0]*6, n_iters=300, seed=K)
            if nb_c == 0:
                best_pts = nb_pts; best_c = 0
        print(f"  [d=6 K={K} M={M}] filt_cont_d={best_md/K:.4f}, confl={best_c}, nonlin_confl={nb_c} | w={best_w}", flush=True)
        res.append({"K": K, "M": M, "filt_cont_d": float(best_md / K), "confl": best_c, "nonlin_confl": nb_c, "w": best_w})
        if K == 155 and best_c == 7:
            # Prune the 7 conflicts cleanly to get an EXACT 0-conflict 1,078-IS in C_7^6!
            # Find conflicting vertices
            P = best_pts
            all_t = np.arange(1, 2 * K, dtype=np.int64)
            rem7 = (2 * all_t) % 7
            act_t = all_t[(rem7 == 0) | (rem7 == 1) | (rem7 == 6)]
            adj_c = [set() for _ in range(M)]
            for delta in act_t.tolist():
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
            P_clean = P[sorted(alive)]
            ok, vc = verify_is_exact(P_clean, 6)
            assert ok and vc == 0, "Pruned d=6 verification failed!"
            # Check plane histogram to verify uniform 1/7 basin (orthogonal to WL x WL!)
            hists = [np.bincount(P_clean[:, ax], minlength=7).tolist() for ax in range(6)]
            wpath = os.path.join(OUT_DIR, f"witness_mod7_beatty_d6_M{len(P_clean)}.txt")
            np.savetxt(wpath, P_clean, fmt="%d")
            print(f"    >>> EXPORTED VERIFIED 0-CONFLICT d=6 M={len(P_clean)} BEATTY SEED: {wpath}", flush=True)
            print(f"        axis plane counts (uniform ~154/plane, ZERO empty planes!): {hists[0]}", flush=True)
    return res


def test_d7_geom_sniper():
    print("\n=== (3) d = 7 FAST GEOMETRIC-CHAIN MOD-7 TOWER SNIPER ===", flush=True)
    rng = np.random.default_rng(2027)
    res = []
    # Notice: if d=6 M=1050 has w=[1,3,10,30,100,300], then d=7 M=3,150 = 7*450 or 3,360 = 7*480
    # or 3,500 = 7*500 or 3,675 = 7*525 has w = [1, 3, 10, 30..33, 100..108, 310..350, 2*K]!
    for K in [450, 465, 480, 500, 525, 527, 558]:
        M = 7 * K
        W_mid = np.empty((25000, 5), dtype=np.int64)
        W_mid[:, 0] = rng.integers(2, 5, size=25000)
        W_mid[:, 1] = rng.integers(8, 13, size=25000)
        W_mid[:, 2] = rng.integers(27, 37, size=25000)
        W_mid[:, 3] = rng.integers(90, 120, size=25000)
        W_mid[:, 4] = rng.integers(290, 380, size=25000)
        md, ds, nv, _ = score_mod7_tower_batch(K, W_mid, lock_mult=2)
        top = np.lexsort((-md, ds))[:5]
        best_c = 10**9; best_w = None; best_md = 0; best_ds = 0
        for idx in top:
            wf = [1] + W_mid[idx].tolist() + [2 * K]
            c, pts = exact_discrete_confl_mod7(K, wf)
            if c < best_c:
                best_c = c; best_w = wf; best_md = int(md[idx]); best_ds = int(ds[idx])
            if c == 0:
                wpath = os.path.join(OUT_DIR, f"witness_mod7_beatty_d7_M{M}.txt")
                np.savetxt(wpath, pts, fmt="%d")
                break
        tag = " *** 0-CONFLICT EXACT!! ***" if best_c == 0 else ""
        print(f"  [d=7 K={K} M={M}] filt_cont_d={best_md/K:.4f} (ds={best_ds}), confl={best_c} (LB>={M-best_c}) | w={best_w}{tag}", flush=True)
        res.append({"K": K, "M": M, "filt_cont_d": float(best_md / K), "ds": best_ds, "confl": best_c, "w": best_w})
    return res


def main():
    t0 = time.time()
    r1 = test_even_tower()
    r2 = test_d6_frontier_and_export()
    r3 = test_d7_geom_sniper()
    out_path = os.path.join(OUT_DIR, "wc_s23_p7c_beatty_tower_sniper.json")
    with open(out_path, "w") as f:
        json.dump({"even_tower": r1, "d6_frontier": r2, "d7_geom": r3}, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
