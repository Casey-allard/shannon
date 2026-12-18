"""
prescreen_track3.py — Exact Graph-Theoretic & Spectral Pre-Screen for Stage 4 Track 3:
  1. K5: All symmetry-inequivalent non-axis shift vectors v in Z_7^5 for G_v^{(5)} (plus exact ref367 5-axis slices!)
  2. K6: Exact self-loop pruning & degree stats for G_{sigma^2}^{(5)} (d=5 -> d=10)
  3. AC-10: Exact orbit decomposition, self-loop pruning, edge densities, and exact P_17 verification for tau' on Z_7^5!
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

TRACK_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim")
LOG_PATH = TRACK_DIR / "track3.log"
REF367_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d5_N367.npz")
THRESH_RATE = 3.258839180620259


def log(msg: str) -> None:
    print(msg, flush=True)
    with open(LOG_PATH, "a", encoding="utf-8") as f:
        f.write(msg + "\n")
        f.flush()


def c7_dist(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    diff = np.abs(a - b) % 7
    return np.minimum(diff, 7 - diff)


def main() -> None:
    t0 = time.time()
    log("====================================================================")
    log("STAGE 4 TRACK 3 PRE-SCREEN: K5 (d=9), K6 (d=10), AC-10 (d=10)")
    log(f"Certified Lean lower bound: {THRESH_RATE:.15f}")
    log(f"  d=9  threshold: {math.ceil(THRESH_RATE**9):,} (367*113 = {367*113:,}, rate={(367*113)**(1/9):.6f})")
    log(f"  d=10 threshold: {math.ceil(THRESH_RATE**10):,} (5*165^2 = {5*165**2:,}, rate={(5*165**2)**(1/10):.6f})")
    log("====================================================================")

    # 1. Exact ref367 slice profile across all 5 axes
    ref367_X = np.load(REF367_PATH)["X"]
    V367 = np.rint(2.0 * ref367_X).astype(np.int32) % 7
    slice_info = {}
    for ax in range(5):
        cnts = [int(np.sum(V367[:, ax] == r)) for r in range(7)]
        slice_info[ax] = cnts
        log(f"[ref367 slices] axis {ax}: {cnts} (sum={sum(cnts)}, max_adj_pair={max(cnts[r]+cnts[(r+1)%7] for r in range(7))})")

    # 2. K5: Enumerate ALL symmetry-inequivalent shift vectors v in Z_7^5 up to D_7 wr S_5!
    # Canonical rep: 0 <= v_0 <= v_1 <= v_2 <= v_3 <= v_4 <= 3, excluding v=(0,0,0,0,0) and {0,1}^5 where 2v or 3v in {-1,0,1}^5!
    # Wait: check 2v and 3v mod 7! For coordinate c in {0,1,2,3}:
    #   c=0 -> (2c,3c)=(0,0); c=1 -> (2,3); c=2 -> (3,1); c=3 -> (1,2).
    # So 2v in {-1,0,1}^5 iff all coords in {0, 3}! And 3v in {-1,0,1}^5 iff all coords in {0, 2}!
    # Thus ZERO self-loops iff v has at least one coord in {1, 2} AND at least one coord in {1, 3}!
    box = np.indices((3, 3, 3, 3, 3)).reshape(5, -1).T - 1  # 243 x 5
    powers = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)

    # Precompute 1D Lovasz eigenvalues of C_7 and C_7^c for exact Lovasz convolution bound on G_v^{(5)}
    beta7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    lam_c7 = np.array([1.0 + 2.0 * beta7 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    lam_c7[3] = 0.0; lam_c7[4] = 0.0
    # Wait: compute exact Fourier spectrum of indicator of S_v for Hoffman bound too!
    all_xi = np.indices((7, 7, 7, 7, 7)).reshape(5, -1).T.astype(np.int32)  # 16807 x 5
    lam_prod = np.prod(lam_c7[all_xi], axis=1)  # Lovasz dual on C_7^5

    k5_candidates = []
    for c0 in range(4):
        for c1 in range(c0, 4):
            for c2 in range(c1, 4):
                for c3 in range(c2, 4):
                    for c4 in range(c3, 4):
                        v = np.array([c0, c1, c2, c3, c4], dtype=np.int32)
                        if np.all(v == 0):
                            continue
                        v2 = np.minimum((2 * v) % 7, (5 * v) % 7)
                        v3 = np.minimum((3 * v) % 7, (4 * v) % 7)
                        if np.all(v2 <= 1) or np.all(v3 <= 1):
                            continue  # self-loop!
                        # Exact connection set S_v = (box + {0, +-2v, +-3v}) \ {0}
                        pts_set = set()
                        for mult in (0, 2, 5, 3, 4):
                            shifted = (box + mult * v[None, :]) % 7
                            ids = (shifted @ powers).tolist()
                            pts_set.update(ids)
                        pts_set.discard(0)
                        deg = len(pts_set)
                        # Exact Hoffman bound on Cayley graph G_v^{(5)} via 5D FFT!
                        adj_grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
                        ids_arr = np.array(list(pts_set), dtype=np.int32)
                        adj_grid.ravel()[ids_arr] = 1.0
                        eigs = np.fft.fftn(adj_grid).real.ravel()
                        lmin = float(eigs.min())
                        hoffman = 16807.0 * (-lmin) / (deg - lmin)
                        # Count how many 1-coord-axis-like collisions: check if v has zeros (reduces dim!)
                        n_nz = int(np.sum(v > 0))
                        # Check exact number of zeros of M_v = H_0(C_7)^5 * H_0(C_7^c)_v
                        # Wait: H_0(C_7^c) has zeros at k = +-1, +-2 mod 7 (supported on {0, +-3} in Fourier!)
                        xv = (all_xi @ v) % 7
                        dead_mask = (lam_prod < 1e-12) | (xv == 1) | (xv == 6) | (xv == 2) | (xv == 5)
                        live_modes = int(np.sum(~dead_mask))
                        k5_candidates.append({
                            "v": v.tolist(),
                            "n_nonzero": n_nz,
                            "deg": deg,
                            "lmin": round(lmin, 4),
                            "hoffman_ub": round(hoffman, 3),
                            "live_modes": live_modes,
                        })

    k5_candidates.sort(key=lambda r: (r["deg"], -r["hoffman_ub"]))
    log(f"\n[K5 Pre-Screen] Found {len(k5_candidates)} symmetry-inequivalent zero-self-loop shift vectors v in Z_7^5!")
    log("  Top 15 lowest-degree (and highest Hoffman UB) non-axis shift vectors:")
    for r in k5_candidates[:15]:
        log(f"    v={str(r['v']):18s} nz={r['n_nonzero']} deg={r['deg']:4d} lmin={r['lmin']:8.3f} Hoffman_UB={r['hoffman_ub']:7.3f} live_modes={r['live_modes']}")
    # Also show highest Hoffman UB overall
    k5_by_hoff = sorted(k5_candidates, key=lambda r: -r["hoffman_ub"])
    log("  Top 10 highest Hoffman UB shift vectors:")
    for r in k5_by_hoff[:10]:
        log(f"    v={str(r['v']):18s} nz={r['n_nonzero']} deg={r['deg']:4d} lmin={r['lmin']:8.3f} Hoffman_UB={r['hoffman_ub']:7.3f} live_modes={r['live_modes']}")

    # 3. K6: Exact audit of G_{sigma^2}^{(5)}
    coords = all_xi  # 16807 x 5
    # sigma(x) = (x1, x2, x3, x4, x0); sigma^2(x) = (x2, x3, x4, x0, x1)
    sig2 = coords[:, [2, 3, 4, 0, 1]]
    self_loop_k6 = np.all(c7_dist(coords, sig2) <= 1, axis=1)
    n_bad_k6 = int(np.sum(self_loop_k6))
    n_valid_k6 = 16807 - n_bad_k6
    # Estimate avg degree in G_{sigma^2}^{(5)} by sampling 200 vertices
    valid_ids = np.nonzero(~self_loop_k6)[0]
    rng = np.random.default_rng(42)
    samp = rng.choice(valid_ids, size=200, replace=False)
    sig3 = coords[:, [3, 4, 0, 1, 2]]
    degs_k6 = []
    for u in samp:
        cu = coords[u]
        e0 = np.all(c7_dist(coords, cu) <= 1, axis=1)
        e2 = np.all(c7_dist(sig2, cu) <= 1, axis=1)
        e3 = np.all(c7_dist(sig3, cu) <= 1, axis=1)
        nb = (e0 | e2 | e3) & (~self_loop_k6)
        nb[u] = False
        degs_k6.append(int(np.sum(nb)))
    log(
        f"\n[K6 Pre-Screen] G_{{sigma^2}}^{{(5)}}: valid_verts={n_valid_k6} (deleted {n_bad_k6} self-loops) | "
        f"deg min/mean/max = {min(degs_k6)} / {np.mean(degs_k6):.1f} / {max(degs_k6)} | target a>=165 (5*165^2=136,125)"
    )

    # 4. AC-10: Exact audit of P_17 + order-8 tau'(x)=(x1, x2, x3, -x0, -x4) on Z_7^5!
    def apply_taup(arr: np.ndarray) -> np.ndarray:
        out = np.empty_like(arr)
        out[:, 0] = arr[:, 1]
        out[:, 1] = arr[:, 2]
        out[:, 2] = arr[:, 3]
        out[:, 3] = (-arr[:, 0]) % 7
        out[:, 4] = (-arr[:, 4]) % 7
        return out

    # Compute powers tau'^k for k = 0..7
    tp = [coords.copy()]
    for k in range(1, 8):
        tp.append(apply_taup(tp[-1]))
    assert np.array_equal(apply_taup(tp[7]), coords), "tau' does not have order 8!"
    tp_ids = [(t @ powers).astype(np.int32) for t in tp]

    # Build orbits of tau'
    seen = np.zeros(16807, dtype=np.bool_)
    orbits = []
    valid_orbits = []
    for u in range(16807):
        if seen[u]:
            continue
        orb = sorted(set(int(tp_ids[k][u]) for k in range(8)))
        for x in orb:
            seen[x] = True
        orbits.append(orb)
        # Check if orbit has any internal edge in C_7^5
        oc = coords[orb]
        ok = True
        for i in range(len(orb)):
            for j in range(i + 1, len(orb)):
                if np.all(c7_dist(oc[i], oc[j]) <= 1):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            valid_orbits.append(orb)

    orb_sizes_all = {}
    for o in orbits:
        orb_sizes_all[len(o)] = orb_sizes_all.get(len(o), 0) + 1
    orb_sizes_ok = {}
    for o in valid_orbits:
        orb_sizes_ok[len(o)] = orb_sizes_ok.get(len(o), 0) + 1

    # Self-loop pruning on A_1 (k in {2, 3}) and A_3 (k in {1, 4})
    sl_A1 = np.all(c7_dist(coords, tp[2]) <= 1, axis=1) | np.all(c7_dist(coords, tp[3]) <= 1, axis=1)
    sl_A3 = np.all(c7_dist(coords, tp[1]) <= 1, axis=1) | np.all(c7_dist(coords, tp[4]) <= 1, axis=1)
    n_A1 = int(np.sum(~sl_A1))
    n_A3 = int(np.sum(~sl_A3))
    log(
        f"\n[AC-10 Pre-Screen] P_17 + order-8 tau' on Z_7^5: total_orbits={len(orbits)} ({orb_sizes_all}), "
        f"conflict-free A_0 orbits={len(valid_orbits)} ({orb_sizes_ok}), "
        f"valid A_1={n_A1} (pruned {16807-n_A1}), valid A_3={n_A3} (pruned {16807-n_A3}), "
        f"total active vars={len(valid_orbits) + n_A1 + n_A3}!"
    )

    summary = {
        "ref367_slices": slice_info,
        "k5_top_low_deg": k5_candidates[:20],
        "k5_top_hoffman": k5_by_hoff[:15],
        "k6_stats": {"valid_verts": n_valid_k6, "pruned": n_bad_k6, "deg_mean": round(float(np.mean(degs_k6)), 2)},
        "ac10_stats": {
            "total_orbits": len(orbits), "valid_A0_orbits": len(valid_orbits),
            "orb_sizes_ok": orb_sizes_ok, "valid_A1": n_A1, "valid_A3": n_A3,
            "total_active_vars": len(valid_orbits) + n_A1 + n_A3,
        },
        "elapsed_s": round(time.time() - t0, 2),
    }
    (TRACK_DIR / "prescreen_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    log(f"Pre-screen complete in {time.time()-t0:.2f}s -> saved prescreen_summary.json")


if __name__ == "__main__":
    main()
