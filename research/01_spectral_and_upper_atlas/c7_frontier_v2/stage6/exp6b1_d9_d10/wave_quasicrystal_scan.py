#!/usr/bin/env python3
"""
Stage 6 Option B Non-Lattice Exploration (Wave-Harmonics, CPU-only <= 1 thread):
Discrete Z_7^d Quasicrystalline Standing-Wave Thresholding (Escaping Continuous p_1 Sinc-Damping
& Single-Lattice Determinant/Fubini Obstructions!)

Key Exact Physics:
  On discrete Z_7^d, the exact Parseval edge identity is:
      |I| + 2 E(I) = (1/7^d) sum_{xi in Z_7^d} |hat(1_I)(xi)|^2 * prod_{j=1}^d c(xi_j),
  where c(0)=3, c(+-1)=2.24698, c(+-2)=0.55496, c(+-3)=-0.80194.
  Notice c(+-3) = -0.80194 is 1.91x stronger than continuous trapezoid hat(p_1)(+-3) = -0.42048!
  By thresholding a NON-LATTICE multi-star standing-wave field
      Psi(x) = sum_{xi in S} w_xi * cos(2*pi * xi.x / 7 + phi_xi)
  with K >= d modes on the maximally-negative Z_3 shell (1 entry +-3, k entries +-1, 0 entries +-2),
  we extract genuinely non-lattice sparse manifolds directly in Z_7^d (d = 5 calibration, d = 6, 7)!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
from pathlib import Path
from typing import List, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np

DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10")
LOG_PATH = DIR / "wave_quasicrystal.log"
RES_PATH = DIR / "wave_quasicrystal_results.json"

WAVE25 = 3.258839180620259
TARGETS = {5: 368, 6: 1198, 7: 3904}


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


def exact_edges_and_greedy_is(pts: np.ndarray, d: int) -> Tuple[int, int, float]:
    """
    Exact edge count & min-degree greedy IS size on a sparse subset pts (N x d) of Z_7^d.
    Fast exact bit/chunk check via 7^d lookup table (for d <= 7, 7^7 = 823,543 fits in 800 KB!).
    """
    N = len(pts)
    if N == 0:
        return 0, 0, 0.0
    # Build occupancy grid (7,)*d
    grid = np.full((7,) * d, -1, dtype=np.int32)
    idx_tuple = tuple(pts[:, j] for j in range(d))
    grid[idx_tuple] = np.arange(N, dtype=np.int32)

    # Compute exact degrees using 3^d neighborhood rolls via flat indices or separable conv
    occ = (grid >= 0).astype(np.int16)
    cov = occ.copy()
    for ax in range(d):
        cov = cov + np.roll(cov, 1, axis=ax) + np.roll(cov, -1, axis=ax)
    degs = cov[idx_tuple] - 1  # subtract self
    total_edges = int(degs.sum()) // 2
    avg_deg = float(degs.mean())

    # Fast exact min-degree greedy IS directly on the (7,)*d grid!
    # Process vertices in ascending order of degree (with slight tie-break by original Psi rank = index)
    order = np.argsort(degs * 1.0 + np.arange(N) * 1e-7)
    alive = occ.copy()
    selected = 0
    # Precompute 3^d offsets
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)
    for u in order:
        p = pts[u]
        if alive[tuple(p)] == 0:
            continue
        selected += 1
        nbrs = (p[None, :] + offs) % 7
        alive[tuple(nbrs[:, j] for j in range(d))] = 0

    return total_edges, selected, avg_deg


def eval_standing_wave(
    d: int,
    modes: np.ndarray,
    weights: np.ndarray,
    phases: np.ndarray,
    n_keep_list: List[int],
    coords_all: np.ndarray,
) -> List[Tuple[int, int, int, float]]:
    """Evaluate Psi(x) = sum_m w_m cos(2pi/7 * (modes[m].x) + phi_m) on all 7^d points."""
    # Precompute cos table for each mode: modes @ coords_all.T mod 7!
    # For d=7 (823k), modes is (K, d), doing integer dot mod 7 is ultra-fast!
    dots = (coords_all @ modes.T) % 7  # (7^d, K) int16
    psi = np.zeros(coords_all.shape[0], dtype=np.float32)
    for m in range(modes.shape[0]):
        lut = (weights[m] * np.cos(2.0 * math.pi * np.arange(7) / 7.0 + phases[m])).astype(np.float32)
        psi += lut[dots[:, m]]

    out = []
    for nk in n_keep_list:
        top_idx = np.argpartition(psi, -nk)[-nk:]
        top_idx = top_idx[np.argsort(-psi[top_idx])]
        pts = coords_all[top_idx]
        edges, gis, adeg = exact_edges_and_greedy_is(pts, d)
        out.append((nk, edges, gis, adeg))
    return out


def make_all_coords(d: int) -> np.ndarray:
    n = 7 ** d
    arr = np.empty((n, d), dtype=np.int16)
    rem = np.arange(n, dtype=np.int32)
    for j in range(d - 1, -1, -1):
        arr[:, j] = (rem % 7).astype(np.int16)
        rem //= 7
    return arr


def cyclic_star(base: List[int], negacyclic: bool = False) -> np.ndarray:
    d = len(base)
    rows = []
    for s in range(d):
        row = []
        for j in range(d):
            idx = (j - s) % d
            val = base[idx]
            if negacyclic and j < s:
                val = -val
            row.append(val % 7)
        rows.append(row)
    return np.array(rows, dtype=np.int16)


def test_d5_calibration() -> None:
    log("\n--- [CALIBRATION d=5] Recovering B_5 (367) via 5-Wave Standing-Wave Thresholding ---")
    coords = make_all_coords(5)
    modes = cyclic_star([3, 1, -1, -1, 0], negacyclic=True)
    # Test zero phase & random phases
    rng = np.random.default_rng(505)
    best_gis = 0
    best_adeg = 999.0
    for tr in range(40):
        ph = np.zeros(5) if tr == 0 else rng.uniform(0.0, 2.0 * math.pi, size=5)
        res = eval_standing_wave(5, modes, np.ones(5), ph, [382, 420], coords)
        for nk, ed, gis, adeg in res:
            if gis > best_gis or (gis == best_gis and adeg < best_adeg):
                best_gis, best_adeg = gis, adeg
    log(f"  d=5 B_5 5-wave (40 phases, greedy IS only!): best greedy_IS={best_gis} (avg_deg={best_adeg:.4f}) [target 367]")


def scan_d6_nonlattice() -> dict:
    log("\n--- [NON-LATTICE QUASICRYSTALS d=6] (7^6 = 117,649; Target W_6 = 1,198; Wall 10 = 1,091; GPU = 1,102) ---")
    coords = make_all_coords(6)
    rng = np.random.default_rng(606)

    # Candidate non-lattice Z_3-resonant stars (K = 6, 12, 15, 18 modes!)
    stars = []
    # 1. Single cyclic/negacyclic stars (baseline K=6)
    for base, neg in [
        ([3, 1, -1, -1, 0, 0], True),
        ([3, 1, -1, -1, 0, 0], False),
        ([3, 1, 1, -1, -1, 0], True),
        ([3, 1, 1, -1, 0, -1], True),
        ([3, 1, -1, 1, -1, 0], True),
        ([3, 1, -1, 0, -1, 0], True),
        ([3, 1, 0, -1, 1, 0], True),
    ]:
        stars.append((f"cyc6_{'neg' if neg else 'pos'}_{base}", cyclic_star(base, neg)))

    # 2. Double-star non-lattice K=12 quasicrystals (combining two inequivalent Z_3 stars!)
    s_a = cyclic_star([3, 1, -1, -1, 0, 0], True)
    s_b = cyclic_star([3, -1, 1, 0, -1, 0], True)
    s_c = cyclic_star([3, 1, 0, -1, 0, -1], False)
    s_d = cyclic_star([3, 1, -1, 0, 1, -1], True)
    stars.append(("quasi12_ab", np.vstack([s_a, s_b])))
    stars.append(("quasi12_ac", np.vstack([s_a, s_c])))
    stars.append(("quasi12_ad", np.vstack([s_a, s_d])))
    stars.append(("quasi12_bc", np.vstack([s_b, s_c])))

    # 3. Bell 2-of-6 / Cl(0,6) 15-mode non-lattice stars!
    # Every unordered pair {i,j} of 6 axes gets a Z_3 mode with 3 on i (or j) and +-1 on 2-3 others!
    cl15_a = []
    cl15_b = []
    for i, j in itertools.combinations(range(6), 2):
        v1 = [0] * 6
        v1[i] = 3
        v1[j] = 1
        v1[(j + 1) % 6] = (v1[(j + 1) % 6] - 1) % 7
        cl15_a.append([x % 7 for x in v1])
        v2 = [0] * 6
        v2[i] = 3
        v2[j] = 1
        # Add two other +-1 entries from complement
        others = [k for k in range(6) if k != i and k != j]
        v2[others[0]] = -1
        v2[others[1]] = 1
        cl15_b.append([x % 7 for x in v2])
    stars.append(("Cl06_15_w3", np.array(cl15_a, dtype=np.int16)))
    stars.append(("Cl06_15_w4", np.array(cl15_b, dtype=np.int16)))

    # 4. Random Z_3-resonant stars of size K=8, 10, 12 (searching for zero-live-collision stars!)
    z3_pool = []
    for pos3 in range(6):
        rem = [i for i in range(6) if i != pos3]
        for comb in itertools.combinations(rem, 3):
            for sgn in itertools.product((-1, 1), repeat=3):
                v = [0] * 6
                v[pos3] = 3
                for p, s in zip(comb, sgn):
                    v[p] = s % 7
                z3_pool.append(v)
    z3_pool = np.array(z3_pool, dtype=np.int16)
    for k_sz in (7, 8, 9, 10, 12):
        for tr in range(4):
            idx = rng.choice(len(z3_pool), size=k_sz, replace=False)
            stars.append((f"rand_Z3_K{k_sz}_{tr}", z3_pool[idx]))

    results = []
    for name, modes in stars:
        K = modes.shape[0]
        best = None
        for tr in range(15):
            if tr == 0:
                ph = np.zeros(K)
                wt = np.ones(K)
            elif tr < 8:
                ph = rng.uniform(0.0, 2.0 * math.pi, size=K)
                wt = np.ones(K)
            else:
                ph = rng.uniform(0.0, 2.0 * math.pi, size=K)
                wt = rng.uniform(0.5, 1.5, size=K)
            outs = eval_standing_wave(6, modes, wt, ph, [1260, 1450, 1800], coords)
            for nk, ed, gis, adeg in outs:
                cand = (gis, -adeg, nk, ed, adeg, ph.tolist(), wt.tolist())
                if best is None or cand[:2] > best[:2]:
                    best = cand
        gis, _, nk, ed, adeg, _, _ = best
        results.append({"name": name, "K": K, "nk": nk, "edges": ed, "greedy_is": gis, "avg_deg": adeg})

    results.sort(key=lambda r: (-r["greedy_is"], r["avg_deg"]))
    for r in results[:10]:
        log(f"  d=6 {r['name']:28s} (K={r['K']:2d}, nk={r['nk']}) -> greedy_IS={r['greedy_is']:4d}, edges={r['edges']:5d}, avg_deg={r['avg_deg']:.4f}")
    return {"top10": results[:10]}


def scan_d7_fano_nonlattice() -> dict:
    log("\n--- [NON-LATTICE FANO / PALEY QUASICRYSTALS d=7] (7^7 = 823,543; Target W_7 = 3,904; GPU = 3,670) ---")
    coords = make_all_coords(7)
    rng = np.random.default_rng(707)

    stars = []
    # 1. Exact Fano-line cyclic stars (K=7): every pairwise sum stays on Z_3!
    for base, neg in [
        ([3, 1, 0, -1, 0, 0, 0], False),      # Fano line {0,1,3}
        ([3, 1, 0, -1, 0, 0, 0], True),
        ([3, 1, -1, 0, -1, 0, 0], False),     # Paley QR {0,1,2,4}
        ([3, 1, -1, 0, -1, 0, 0], True),
        ([3, 1, 1, 0, -1, 0, 0], True),
        ([3, 1, -1, -1, 0, 0, 0], True),      # B_5-type in d=7
        ([3, 1, 1, -1, -1, 0, 0], True),      # 5-term (RMS sqrt(13))
        ([3, 1, -1, 1, -1, 0, 0], True),
        ([3, 1, 1, -1, 0, -1, 0], True),
        ([3, 1, -1, 0, 1, -1, 0], True),
        ([3, 1, 1, -1, -1, 0, 0], False),
    ]:
        stars.append((f"cyc7_{'neg' if neg else 'pos'}_{base}", cyclic_star(base, neg)))

    # 2. Non-lattice K=14 Fano + Anti-Fano / Paley-double quasicrystals!
    s_fano = cyclic_star([3, 1, 0, -1, 0, 0, 0], False)
    s_paley = cyclic_star([3, 1, -1, 0, -1, 0, 0], False)
    s_paley_n = cyclic_star([3, 1, -1, 0, -1, 0, 0], True)
    s_w5 = cyclic_star([3, 1, 1, -1, -1, 0, 0], True)
    s_w5_b = cyclic_star([3, 1, -1, 0, 1, -1, 0], True)
    stars.append(("quasi14_Fano_Paley", np.vstack([s_fano, s_paley])))
    stars.append(("quasi14_Fano_w5", np.vstack([s_fano, s_w5])))
    stars.append(("quasi14_Paley_w5", np.vstack([s_paley_n, s_w5])))
    stars.append(("quasi14_w5_pair", np.vstack([s_w5, s_w5_b])))

    results = []
    for name, modes in stars:
        K = modes.shape[0]
        best = None
        for tr in range(8):
            ph = np.zeros(K) if tr == 0 else rng.uniform(0.0, 2.0 * math.pi, size=K)
            wt = np.ones(K) if tr < 5 else rng.uniform(0.6, 1.4, size=K)
            outs = eval_standing_wave(7, modes, wt, ph, [4200, 5000], coords)
            for nk, ed, gis, adeg in outs:
                cand = (gis, -adeg, nk, ed, adeg)
                if best is None or cand[:2] > best[:2]:
                    best = cand
        gis, _, nk, ed, adeg = best
        results.append({"name": name, "K": K, "nk": nk, "edges": ed, "greedy_is": gis, "avg_deg": adeg})

    results.sort(key=lambda r: (-r["greedy_is"], r["avg_deg"]))
    for r in results[:10]:
        log(f"  d=7 {r['name']:28s} (K={r['K']:2d}, nk={r['nk']}) -> greedy_IS={r['greedy_is']:4d}, edges={r['edges']:6d}, avg_deg={r['avg_deg']:.4f}")
    return {"top10": results[:10]}


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== WAVE-HARMONICS NON-LATTICE DISCRETE Z_7^d QUASICRYSTAL STANDING-WAVE SCAN ===")
    t0 = time.time()
    test_d5_calibration()
    r6 = scan_d6_nonlattice()
    r7 = scan_d7_fano_nonlattice()
    RES_PATH.write_text(json.dumps({"d6": r6, "d7": r7, "elapsed_s": time.time() - t0}, indent=2))
    log(f"=== COMPLETE in {time.time()-t0:.2f}s -> {RES_PATH} ===")


if __name__ == "__main__":
    main()
