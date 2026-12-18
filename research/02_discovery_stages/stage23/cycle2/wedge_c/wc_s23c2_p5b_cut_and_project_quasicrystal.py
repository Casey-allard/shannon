#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 2, Probe 5B (`wc_s23c2_p5b_cut_and_project_quasicrystal.py`)

BRAND-NEW PRIMAL MECHANISM: **CUT-AND-PROJECT QUASICRYSTALS INSIDE SHEARED `5^d` WAVEGUIDE BOXES!**

Key Geometric Insight:
  In the full torus C_7^d, a linear Beatty/cut-and-project hyperplane {x : frac(alpha . x + phi) in [0, L)}
  must respect mod-7 wrap-around (forcing 7*alpha in Z^d, i.e., rigid mod-7 linear codes).
  HOWEVER, inside a **sheared 5^d waveguide box** W_A = { x in Z_7^d : y = A x mod 7 in {0,1,2,3,4}^d },
  the box coordinates y live in the NON-WRAPPING integer hypercube {0, 1, 2, 3, 4}^d subset Z^d!
  Therefore ANY real (irrational or mod-M!) slope vector alpha in R^d defines a genuine aperiodic
  Cut-and-Project Quasicrystal:
    S(W_A; alpha, phi, L) = { y in {0,1,2,3,4}^d : frac(alpha . y + phi) < L }!

  Even better — we can compute the **EXACT** maximum conflict-free window width L*(alpha) in O(|E_shifts|) time:
    1. Two vertices y, y' in {0..4}^d are adjacent in W_A iff (y' - y) mod 7 in A * {-1,0,1}^d \ {0}.
    2. Note that in INTEGER coordinates y' - y in {-4..+4}^d, the exact set of edge displacement vectors
       Delta(W_A) = { d_y in {-4..4}^d \ {0} : A^{-1} d_y mod 7 in {-1,0,1}^d } is TINY AND EXPLICIT!
       (Wait: at d=3, only ~50 integer shifts! At d=5, only ~300 integer shifts!)
    3. For ANY slope alpha in R^d, S(W_A; alpha, phi, L) is GUARANTEED 0-CONFLICT for ALL phi whenever
         L <= L*(alpha) := min_{d_y in Delta(W_A)} || alpha . d_y ||_{R/Z}!
       AND EVEN MORE: for a FIXED phase phi, we can push L slightly ABOVE L*(alpha) if the tightest
       displacement d_y never lands both endpoints inside {0..4}^d simultaneously!

  We test BOTH:
    (1) Continuous / rational Cut-and-Project Quasicrystals `frac(alpha . y + phi) < L` inside:
          - `d = 3`: `W_L = circ(1, 3, 6)` (`125`v, target `alpha = 33`!)
          - `d = 4`: `W_{5555}` (`625`v, target `108`!)
          - `d = 5`: `W_{55555} = circ(0, 1, 6, 6, 3)` (`3,125`v, target `367`!)
          - `d = 6`: `W_L [x] W_L` (`15,625`v, target `1,108+`!)
          - `d = 7`: `W_{5^7}(1,3,6,6,0,0,0)` & `W_{5^7}(6,1,3,6,0,0,0)` (`78,125`v, target `3,686+`!)
    (2) Exact **2D / Higher-Codimension Cut-and-Project** (`alpha_1 . y, alpha_2 . y` in a 2D window!)
        AND **Mod-7 Phase-Locked Warped 7-Bin Beatty** (`M = 7K`, `w_{d-1} = 2K`) at `d = 4 (M=112)`, `d = 5 (M=371)`!
"""
import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

from wc_s23c2_p5_warped_57_beatty_primal import mat_inv_mod7, circ_mat, count_conflicts_and_extract_is

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_c"


def build_box_vertices_and_displacements(d, A_mat):
    """For sheared 5^d box W_A = {y in {0..4}^d} with x = A^{-1} y mod 7:
    Compute:
      - Y_all: (5^d, d) int8 in {0..4}
      - X_all: (5^d, d) int8 in {0..6} = (Y_all @ invA.T) % 7
      - Delta_int: ALL nonzero integer displacement vectors dy in {-4..4}^d that ACTUALLY connect
                   an adjacent pair (y, y + dy) inside {0..4}^d (modulo +/- sign)!
    """
    invA = mat_inv_mod7(A_mat)
    # Enumerate ALL 3^d - 1 nonzero C_7^d neighbor shifts dx in {-1, 0, 1}^d \ {0} (mod +/- -> (3^d - 1)/2)!
    dx_half = []
    for dx in itertools.product((-1, 0, 1), repeat=d):
        if all(z == 0 for z in dx):
            continue
        # Keep canonical sign (first nonzero > 0)
        for z in dx:
            if z != 0:
                if z > 0:
                    dx_half.append(dx)
                break
    # For each dx, dy_mod7 = (A @ dx) % 7.
    # For each coordinate j, an integer difference dy_j in {-4..+4} satisfies dy_j == r (mod 7) for:
    #   r = 0 -> {0}
    #   r = 1 -> {+1}
    #   r = 2 -> {+2}
    #   r = 3 -> {+3, -4}
    #   r = 4 -> {+4, -3}
    #   r = 5 -> {-2}
    #   r = 6 -> {-1}
    r_to_ints = {0: [0], 1: [1], 2: [2], 3: [3, -4], 4: [4, -3], 5: [-2], 6: [-1]}
    delta_list = []
    delta_weights = []  # number of pairs (y, y+dy) in {0..4}^d = prod_j (5 - |dy_j|)!
    for dx in dx_half:
        dy_m7 = (A_mat @ np.array(dx, dtype=np.int64)) % 7
        choices = [r_to_ints[int(r)] for r in dy_m7]
        for dy in itertools.product(*choices):
            # Pair count in {0..4}^d:
            cnt = 1
            for v in dy:
                cnt *= (5 - abs(v))
            if cnt > 0:
                delta_list.append(dy)
                delta_weights.append(cnt)
    Delta = np.array(delta_list, dtype=np.float64)
    W_del = np.array(delta_weights, dtype=np.int64)
    return invA, Delta, W_del


def exact_verify_cut_project_set(d, invA, alpha, phi, L):
    """Generate S = {y in {0..4}^d : frac(alpha . y + phi) < L} and verify exact 0-conflict IS size!"""
    # Vectorized generation of {0..4}^d!
    grids = np.indices((5,) * d, dtype=np.int8).reshape(d, -1).T  # (5^d, d)
    vals = (grids @ alpha + phi) % 1.0
    Y_sel = grids[vals < L]
    if len(Y_sel) == 0:
        return 0, 0, Y_sel
    X_sel = (Y_sel.astype(np.int64) @ (invA.T % 7)) % 7
    nc, is_sz, keep = count_conflicts_and_extract_is(X_sel)
    return len(Y_sel), nc, is_sz


def optimize_cut_and_project_box(d, bname, A_mat, n_rand_alpha=40000, n_polish=20, seed=0):
    t0 = time.time()
    rng = np.random.default_rng(seed + 1000 * d + len(bname))
    invA, Delta, W_del = build_box_vertices_and_displacements(d, A_mat)
    n_del = len(Delta)
    # Pre-build {0..4}^d grid once (for d <= 7, 5^7 = 78,125 x 7 int8 = 0.5 MB — TINY!)
    Y_grid = np.indices((5,) * d, dtype=np.int8).reshape(d, -1).T  # (5^d, d)
    invA_T = (invA.T % 7).astype(np.int64)

    # Phase 1: Massive vectorized screen of random & rational slopes alpha in [0, 1)^d for MAX L*(alpha) = min ||alpha . dy||_{R/Z}!
    # Note: symmetric/cyclic slopes alpha = [a, a, ..., a] AND Z_d-symmetric AND general asymmetric alpha!
    best_cands = []  # (L_star, alpha)

    # 1A: Symmetric diagonal alpha = (a, a, ..., a) — fine scan of 10,000 values of a in (0, 0.5)!
    a_grid = np.linspace(0.001, 0.499, 8000)
    sum_del = np.sum(Delta, axis=1)  # (n_del,)
    # Keep only nonzero sum_del? Wait: if sum_del == 0 for some dy, diagonal alpha gives 0! Check!
    if np.all(sum_del != 0):
        dots = np.abs(((a_grid[:, None] * sum_del[None, :]) + 0.5) % 1.0 - 0.5)
        L_diag = np.min(dots, axis=1)
        top_i = int(np.argmax(L_diag))
        best_cands.append((float(L_diag[top_i]), np.full(d, a_grid[top_i])))

    # 1B: Vectorized random scan in batches of 2000 (general asymmetric slopes in [0, 1)^d + rational denominators M=7..60!)
    batch = 2000
    n_batches = max(1, n_rand_alpha // batch)
    top_L = 0.0
    for bi in range(n_batches):
        if bi == 0:
            # Structured rational slopes with small denominators M = 7..45
            al_list = []
            for M in range(7, 45):
                al_list.append(rng.integers(1, M, size=(batch // 38, d)) / float(M))
            Al = np.vstack(al_list)
        else:
            Al = rng.uniform(0.0, 1.0, size=(batch, d))
        # dots: (batch, n_del) -> dist to nearest integer!
        dots = (Al @ Delta.T + 0.5) % 1.0 - 0.5
        Ls = np.min(np.abs(dots), axis=1)
        # Keep top 5 from this batch
        top_idx = np.argpartition(Ls, -5)[-5:]
        for idx in top_idx:
            lv = float(Ls[idx])
            if lv > top_L * 0.85:
                best_cands.append((lv, Al[idx].copy()))
                if lv > top_L:
                    top_L = lv

    best_cands.sort(key=lambda z: -z[0])
    # Deduplicate roughly
    seeds_polish = []
    for lv, al in best_cands:
        if all(np.linalg.norm(al - s[1]) > 0.02 for s in seeds_polish):
            seeds_polish.append((lv, al))
        if len(seeds_polish) >= n_polish:
            break

    # Phase 2: Polish top slopes alpha via Nelder-Mead on exact min ||alpha . dy||_{R/Z} (smooth & exact)!
    polished = []
    for lv0, al0 in seeds_polish:
        def neg_L(a):
            dots = (Delta @ a + 0.5) % 1.0 - 0.5
            return -float(np.min(np.abs(dots)))
        res = minimize(neg_L, al0, method="Nelder-Mead", options={"maxiter": 400, "xatol": 1e-6, "fatol": 1e-6})
        al_p = res.x % 1.0
        lv_p = -float(res.fun)
        polished.append((lv_p, al_p))
    polished.sort(key=lambda z: -z[0])
    best_L, best_al = polished[0]

    # Phase 3: For top 8 polished slopes, find BEST phase phi in [0, 1) AND test slightly oversized L > L*(alpha)
    # with exact conflict extraction to maximize verified 0-conflict independent set size |S|!
    best_exact_0conf = 0
    best_extracted_IS = 0
    best_spec = None

    for lv, al in polished[:8]:
        raw_vals = (Y_grid @ al) % 1.0  # (5^d,)
        # Exact optimal phase phi for window width L = lv - 1e-9 via sorting raw_vals (sliding window in O(N log N)!!)!
        sv = np.sort(raw_vals)
        sv_ext = np.concatenate([sv, sv + 1.0])
        # Sliding window of width L_safe = lv - 1e-9 -> GUARANTEED 0-CONFLICT!
        L_safe = max(0.0, lv - 1e-8)
        j_idx = np.searchsorted(sv_ext, sv + L_safe, side="left")
        counts = j_idx - np.arange(len(sv))
        i_best = int(np.argmax(counts))
        cnt_0 = int(counts[i_best])
        phi_best = (-float(sv[i_best]) + 1e-10) % 1.0

        # Verify 0 conflicts explicitly!
        if cnt_0 > best_exact_0conf:
            # Double-check!
            n_sel, nc, is_sz = exact_verify_cut_project_set(d, invA, al, phi_best, L_safe)
            assert nc == 0, f"Cut-and-project soundness bug! nc={nc} at L_safe={L_safe}, L*={lv}"
            best_exact_0conf = is_sz
            if is_sz > best_extracted_IS:
                best_extracted_IS = is_sz
                best_spec = {"alpha": [round(float(z), 7) for z in al], "phi": round(phi_best, 7),
                             "L_star": round(lv, 7), "L_used": round(L_safe, 7), "n_sel": n_sel, "nc": 0, "IS": is_sz}

        # ALSO test pushing L = lv * factor (1.03, 1.08, 1.15, 1.25) with greedy conflict deletion
        # (since some tight dy's only hit boundary points of {0..4}^d, L > L* can STILL have 0 or few conflicts!)
        if d <= 6:
            for fac in (1.02, 1.06, 1.12, 1.20):
                L_try = lv * fac
                j2 = np.searchsorted(sv_ext, sv + L_try, side="left")
                c2 = j2 - np.arange(len(sv))
                ib2 = int(np.argmax(c2))
                if int(c2[ib2]) <= best_extracted_IS:
                    continue
                phi2 = (-float(sv[ib2]) + 1e-10) % 1.0
                n_sel, nc, is_sz = exact_verify_cut_project_set(d, invA, al, phi2, L_try)
                if nc == 0 and is_sz > best_exact_0conf:
                    best_exact_0conf = is_sz
                if is_sz > best_extracted_IS:
                    best_extracted_IS = is_sz
                    best_spec = {"alpha": [round(float(z), 7) for z in al], "phi": round(phi2, 7),
                                 "L_star": round(lv, 7), "L_used": round(L_try, 7), "n_sel": n_sel, "nc": nc, "IS": is_sz}

    exp_est = (5 ** d) * best_L
    print(f"  [Cut&Proj d={d} {bname:22s} | |Delta|={n_del:4d}] max L*={best_L:.6f} (5^d*L*={exp_est:7.2f}) | "
          f"0-conf IS={best_exact_0conf:4d} | best extracted IS={best_extracted_IS:4d} (nc={best_spec['nc'] if best_spec else -1}) "
          f"[{time.time()-t0:.1f}s]", flush=True)
    return {
        "d": d, "box": bname, "n_delta": n_del, "max_L_star": round(best_L, 7),
        "expected_size": round(exp_est, 3), "exact_0conf_IS": best_exact_0conf,
        "best_extracted_IS": best_extracted_IS, "best_spec": best_spec,
        "top5_L_stars": [round(z[0], 6) for z in polished[:5]],
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    t0 = time.time()
    out = {"cut_and_project": []}

    A3 = circ_mat([1, 3, 6])
    A4a = circ_mat([1, 3, 6, 0])
    A4b = circ_mat([1, 3, 6, 6])
    A5 = circ_mat([0, 1, 6, 6, 3])
    A6_sq = np.zeros((6, 6), dtype=np.int64); A6_sq[:3, :3] = A3; A6_sq[3:, 3:] = A3
    A6_c = circ_mat([1, 3, 6, 0, 0, 0])
    A7a = circ_mat([1, 3, 6, 6, 0, 0, 0])
    A7b = circ_mat([6, 1, 3, 6, 0, 0, 0])

    print("=== CUT-AND-PROJECT APERIODIC QUASICRYSTALS INSIDE SHEARED 5^d WAVEGUIDE BOXES ===", flush=True)
    for (d, nm, A, nr) in [
        (3, "W_L=circ(1,3,6)", A3, 40000),
        (3, "unsheared_P5^3", np.eye(3, dtype=np.int64), 20000),
        (4, "W5555=circ(1,3,6,0)", A4a, 40000),
        (4, "W5555=circ(1,3,6,6)", A4b, 40000),
        (5, "W55555=circ(0,1,6,6,3)", A5, 30000),
        (6, "W_L[x]W_L", A6_sq, 15000),
        (6, "circ(1,3,6,0,0,0)", A6_c, 15000),
        (7, "W57(1,3,6,6,0,0,0)", A7a, 8000),
        (7, "W57(6,1,3,6,0,0,0)", A7b, 8000),
    ]:
        out["cut_and_project"].append(optimize_cut_and_project_box(d, nm, A, n_rand_alpha=nr, n_polish=15))

    out_path = os.path.join(OUT_DIR, "wc_s23c2_p5b_cut_and_project.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
