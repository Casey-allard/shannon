#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 2, Probe 5 (`wc_s23c2_p5_warped_57_beatty_primal.py`)

C2-B PRIMAL PUSH: `5/7` RAISED-COSINE WARPED & SHEARED-`5^d`-BOX BEATTY QUASI-LATTICES!

Upgrades Cycle 1's uniform Mod-7 Phase-Locked Beatty Tower (`M_{2k} = 105 * 10^{k-2}`) by
breaking the uniform `1/7` bin-width bottleneck in TWO complementary ways:
  1. **Sheared-`5^d`-Box 5-Bin Raised-Cosine Beatty (`x(t) = A^{-1} Q_5(frac(t*w/M + phi)) mod 7`):**
     Quantizes the 1D torus R/Z into the 5 occupied Lovasz waveguide bins `{0, 1, 2, 3, 4}`
     (leaving 2 consecutive planes `{5, 6}` empty so the torus wrap `4 -> 0` is NON-ADJACENT in C_7!)
     with raised-cosine widths `p* = (0.10757, 0.24172, 0.30143, 0.24172, 0.10757)` (plus uniform
     & scanned `(a, b, 1-2a-2b, b, a)` profiles), then applies `A^{-1} mod 7` for the exact
     coherent `(1,3,6)` sheared `5^d` waveguide boxes:
       - `d = 3`: `W_L = circ(1, 3, 6)` (`125`v, target `33`)
       - `d = 4`: `W_{5555}` (`625`v, target `108/109`)
       - `d = 5`: `W_{55555} = circ(0, 1, 6, 6, 3)` (`3,125`v, target `367/368`)
       - `d = 6`: `W_L [x] W_L` (`15,625`v, target `1,109/1,110`)
       - `d = 7`: `W_{5^7}(1,3,6,6,0,0,0)` & `circ(6,1,3,6,0,0,0)` (`78,125`v, target `3,686+`)
  2. **Continuous `5/7`-Warped 7-Bin Beatty on Full `C_7^d` (`d = 3, 4, 5, 6`):**
     Interpolates bin widths `(a, b, c, b, a, eps, eps)` continuously from uniform `1/7`
     to `5/7` raised-cosine (`eps = 0`), testing whether warped 7-bin Beatty beats Cycle 1's
     `d=3: 31`, `d=4: 105`, `d=6: 1,050`!
  3. **Exact Zero-Conflict Independent-Set Extraction & Verification:**
     For every best candidate (0-conflict OR minimal-conflict with exact conflict-graph MIS
     extraction), verifies 0 conflicts directly in `C_7^d`!
"""
import itertools
import json
import math
import os
import time
import numpy as np

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_c"


def mat_inv_mod7(A):
    """Exact Gauss-Jordan inverse of square matrix A mod 7."""
    n = A.shape[0]
    M = np.hstack([A % 7, np.eye(n, dtype=np.int64)])
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if M[r, col] % 7 != 0:
                piv = r
                break
        if piv < 0:
            raise ValueError("Matrix singular mod 7!")
        if piv != col:
            M[[col, piv]] = M[[piv, col]]
        inv_p = pow(int(M[col, col]), -1, 7)
        M[col] = (M[col] * inv_p) % 7
        for r in range(n):
            if r != col and M[r, col] != 0:
                M[r] = (M[r] - M[r, col] * M[col]) % 7
    invA = M[:, n:] % 7
    assert np.array_equal((A @ invA) % 7, np.eye(n, dtype=np.int64))
    return invA


def circ_mat(row0):
    n = len(row0)
    A = np.zeros((n, n), dtype=np.int64)
    for r in range(n):
        for c in range(n):
            A[r, c] = row0[(c - r) % n] % 7
    return A


def count_conflicts_and_extract_is(X_mod7):
    """Given X (M, d) int8 in {0..6}, count exact C_7^d edges (including duplicate points!),
    and extract a 100%-verified 0-conflict independent set by greedy min-degree vertex deletion!"""
    M, d = X_mod7.shape
    # Fast vectorized conflict counting for M <= 4000 (chunked for M > 1500)!
    adj_lists = [[] for _ in range(M)]
    n_edges = 0
    chunk = 512
    for i0 in range(0, M, chunk):
        i1 = min(M, i0 + chunk)
        Xi = X_mod7[i0:i1]  # (c, d)
        # Compare against ALL j >= i0
        diff = (X_mod7[None, i0:, :] - Xi[:, None, :]) % 7
        is_adj = np.all((diff <= 1) | (diff == 6), axis=2)  # (c, M - i0)
        rs, cs = np.where(is_adj)
        for r, c in zip(rs.tolist(), cs.tolist()):
            u = i0 + r
            v = i0 + c
            if v > u:
                adj_lists[u].append(v)
                adj_lists[v].append(u)
                n_edges += 1
    if n_edges == 0:
        return 0, M, list(range(M))

    # Extract independent set by iteratively deleting highest-degree conflicted vertex!
    alive = [True] * M
    deg = [len(adj_lists[u]) for u in range(M)]
    while True:
        mx = 0
        best_u = -1
        for u in range(M):
            if alive[u] and deg[u] > mx:
                mx = deg[u]; best_u = u
        if mx == 0:
            break
        alive[best_u] = False
        for v in adj_lists[best_u]:
            if alive[v]:
                deg[v] -= 1
    keep = [u for u in range(M) if alive[u]]
    return n_edges, len(keep), keep


def fast_conflict_count_batch(X_batch):
    """X_batch: (B, M, d) int8 in {0..6}. Returns (B,) int32 edge counts!
    Uses fast pairwise check for moderate M (<= 400)!"""
    B, M, d = X_batch.shape
    out = np.zeros(B, dtype=np.int32)
    for b in range(B):
        X = X_batch[b]
        # Vectorized (M, M) for M <= 450
        diff = (X[:, None, :] - X[None, :, :]) % 7
        adj = np.all((diff <= 1) | (diff == 6), axis=2)
        out[b] = (int(adj.sum()) - M) // 2
    return out


def quantize_thresholds(u, cum_thr):
    """u: float array in [0, 1). cum_thr: sorted array of K-1 thresholds in (0, 1).
    Returns int8 bin indices in 0..K-1!"""
    return np.searchsorted(cum_thr, u, side="right").astype(np.int8)


def raised_cosine_5_cum():
    c1 = math.cos(math.pi / 7.0)
    w = np.array([
        c1 + math.cos(4 * math.pi / 7.0),
        c1 + math.cos(2 * math.pi / 7.0),
        c1 + 1.0,
        c1 + math.cos(2 * math.pi / 7.0),
        c1 + math.cos(4 * math.pi / 7.0),
    ])
    w /= np.sum(w)
    return np.cumsum(w)[:-1], w


def build_sheared_box_specs():
    """Return exact invertible shear matrices A (mod 7) and A^{-1} mod 7 for d = 3, 4, 5, 6, 7!"""
    specs = {}
    # d=3: W_L = circ(1, 3, 6)
    A3 = circ_mat([1, 3, 6])
    specs[3] = [("W_L=circ(1,3,6)", A3, mat_inv_mod7(A3))]
    # d=4: test circ(1, 3, 6, 0) and circ(1, 3, 6, 6) and W5555 lower-tri!
    for name, row in [("circ(1,3,6,0)", [1, 3, 6, 0]), ("circ(1,3,6,6)", [1, 3, 6, 6]), ("circ(1,2,4,0)", [1, 2, 4, 0])]:
        A = circ_mat(row)
        try:
            invA = mat_inv_mod7(A)
            specs.setdefault(4, []).append((name, A, invA))
        except ValueError:
            pass
    # Also add identity (unsheared P_5^4)
    specs[4].append(("unsheared_P5^4", np.eye(4, dtype=np.int64), np.eye(4, dtype=np.int64)))

    # d=5: W_{55555} = circ(0, 1, 6, 6, 3) (exact 367 box!)
    A5 = circ_mat([0, 1, 6, 6, 3])
    specs[5] = [("W55555=circ(0,1,6,6,3)", A5, mat_inv_mod7(A5))]
    # Also circ(1, 3, 6, 0, 0)
    A5b = circ_mat([1, 3, 6, 0, 0])
    specs[5].append(("circ(1,3,6,0,0)", A5b, mat_inv_mod7(A5b)))

    # d=6: W_L [x] W_L AND circ(1, 3, 6, 0, 0, 0)!
    A6_sq = np.zeros((6, 6), dtype=np.int64)
    A6_sq[:3, :3] = A3; A6_sq[3:, 3:] = A3
    specs[6] = [("W_L[x]W_L", A6_sq, mat_inv_mod7(A6_sq))]
    A6_c = circ_mat([1, 3, 6, 0, 0, 0])
    try:
        specs[6].append(("circ(1,3,6,0,0,0)", A6_c, mat_inv_mod7(A6_c)))
    except ValueError:
        pass

    # d=7: W_{5^7}(1,3,6,6,0,0,0) AND super-coherent circ(6,1,3,6,0,0,0)!
    specs[7] = []
    for name, row in [("W57(1,3,6,6,0,0,0)", [1, 3, 6, 6, 0, 0, 0]),
                      ("W57(6,1,3,6,0,0,0)", [6, 1, 3, 6, 0, 0, 0]),
                      ("W57(1,3,6,0,6,0,0)", [1, 3, 6, 0, 6, 0, 0])]:
        A = circ_mat(row)
        try:
            specs[7].append((name, A, mat_inv_mod7(A)))
        except ValueError:
            pass
    return specs


def search_sheared_beatty_d(d, M_targets, box_specs, n_random_w=3500, seed=0):
    r"""Search 5-bin raised-cosine & warped Beatty vectors w in [0..M-1]^d inside sheared 5^d boxes
    AND 7-bin warped Beatty in full C_7^d!
    Includes BOTH general random/structured w AND phase-locked w (w_0=1, Mod-5/Mod-7/Korobov powers [1, g, g^2, ...])!"""
    rng = np.random.default_rng(seed + 100 * d)
    rc5_cum, rc5_w = raised_cosine_5_cum()
    # Profile bank for 5-bin quantization in {0,1,2,3,4}:
    profiles_5 = [
        ("RC5_exact", rc5_cum),
        ("Unif5", np.array([0.2, 0.4, 0.6, 0.8])),
        ("RC5_sharp", np.cumsum([0.08, 0.25, 0.34, 0.25, 0.08])[:-1]),
        ("RC5_wide", np.cumsum([0.14, 0.22, 0.28, 0.22, 0.14])[:-1]),
        ("RC5_edge", np.cumsum([0.17, 0.21, 0.24, 0.21, 0.17])[:-1]),
    ]
    # Profile bank for 7-bin warped quantization in {0..6} (interpolating unif 1/7 -> 5/7 RC!):
    profiles_7 = [
        ("Unif7", np.arange(1, 7) / 7.0),
        ("Warp7_eps0.08", np.cumsum([0.10, 0.20, 0.24, 0.20, 0.10, 0.08, 0.08])[:-1]),
        ("Warp7_eps0.04", np.cumsum([0.105, 0.22, 0.27, 0.22, 0.105, 0.04, 0.04])[:-1]),
        ("Warp7_eps0.01", np.cumsum([0.107, 0.237, 0.292, 0.237, 0.107, 0.01, 0.01])[:-1]),
    ]

    results = []
    for M in M_targets:
        t0 = time.time()
        t_arr = np.arange(M, dtype=np.float64)[:, None]  # (M, 1)

        # Build candidate weight vectors W_cand (K, d):
        #  (a) ALL Korobov geometric progressions [1, g, g^2, ..., g^{d-1}] mod M for g in 2..M-1!
        #  (b) Mod-5 / Mod-7 phase-locked & random weights with w_0 = 1!
        cands = []
        for g in range(2, M):
            row = [1]
            cur = 1
            for _ in range(d - 1):
                cur = (cur * g) % M
                row.append(cur)
            if len(set(row)) == d and 0 not in row:
                cands.append(row)
        # Also test small-multiplier arithmetic/Beatty towers (e.g. [1, a, b, ...])
        n_rand = max(300, n_random_w - len(cands))
        if d <= 4:
            # Exhaustive-rich sampling for d=3, 4
            W_rand = rng.integers(1, M, size=(n_rand, d))
            W_rand[:, 0] = 1
            cands.extend(W_rand.tolist())
        else:
            W_rand = rng.integers(1, M, size=(n_rand, d))
            W_rand[:, 0] = 1
            cands.extend(W_rand.tolist())
            # Also add geometric-perturbed & Cycle-1-inspired ladders around 3.2^k!
            for _ in range(400):
                base = rng.uniform(2.8, 3.6)
                w_g = [1]
                for j in range(1, d):
                    w_g.append(int(round(base ** j + rng.integers(-3, 4))) % M)
                if 0 not in w_g:
                    cands.append(w_g)

        W_all = np.array(cands, dtype=np.int64)
        # Deduplicate rows
        W_all = np.unique(W_all, axis=0)
        n_c = len(W_all)

        best_overall = {"d": d, "M": M, "best_IS": 0, "min_conf": 10**9, "mode": None}

        # --- (A) SHEARED 5^d BOXES WITH 5-BIN RAISED-COSINE QUANTIZATION ---
        # Notice: for M <= 400 (d=3, 4, 5), we can evaluate fast in vectorized batches!
        # For M > 400 (d=6, 7), first pre-filter using continuous P_5-like torus spacing OR evaluate top Korobov/random!
        inv_M = 1.0 / float(M)
        for (bname, A_mat, invA) in box_specs:
            invA_T = (invA.T % 7).astype(np.int64)
            # For d >= 6 (M >= 1050), limit to fast 250 Korobov + 250 structured candidates (so total probe < 90s!)
            if M >= 1000:
                idx_sel = np.arange(min(n_c, 350))
            elif M >= 350:
                idx_sel = np.arange(min(n_c, 700))
            else:
                idx_sel = np.arange(min(n_c, 2200))
            W_use = W_all[idx_sel]

            for (pname, thr) in profiles_5:
                # Test phase phi = 0.5 / M (centered bin!)
                phi = 0.5 * inv_M
                best_c_here = 10**9
                best_w_here = None
                for wi in range(len(W_use)):
                    w = W_use[wi]
                    u = ((t_arr * w[None, :]) * inv_M + phi) % 1.0
                    Y = quantize_thresholds(u, thr)  # (M, d) in {0..4}
                    X = (Y.astype(np.int64) @ invA_T) % 7
                    # Fast conflict count!
                    if M <= 420:
                        diff = (X[:, None, :] - X[None, :, :]) % 7
                        n_conf = (int(np.all((diff <= 1) | (diff == 6), axis=2).sum()) - M) // 2
                    else:
                        # For large M (d=6, 7), check by chunked broadcast (with early abort if > best_c_here!)
                        n_conf = 0
                        # Quick sample check on first 64 vs all to reject terrible candidates in 0.1ms!
                        diff0 = (X[:64, None, :] - X[None, :, :]) % 7
                        c0 = (int(np.all((diff0 <= 1) | (diff0 == 6), axis=2).sum()) - 64)
                        if c0 > max(20, 4 * best_c_here):
                            continue
                        n_conf, _, _ = count_conflicts_and_extract_is(X)
                    if n_conf < best_c_here:
                        best_c_here = n_conf
                        best_w_here = w.tolist()
                        if n_conf == 0:
                            break
                if best_w_here is not None:
                    # Extract exact 0-conflict IS size!
                    u = ((t_arr * np.array(best_w_here)[None, :]) * inv_M + phi) % 1.0
                    Y = quantize_thresholds(u, thr)
                    X = (Y.astype(np.int64) @ invA_T) % 7
                    nc, is_sz, keep = count_conflicts_and_extract_is(X)
                    if is_sz > best_overall["best_IS"] or (is_sz == best_overall["best_IS"] and nc < best_overall["min_conf"]):
                        best_overall = {
                            "d": d, "M": M, "best_IS": is_sz, "min_conf": nc,
                            "mode": f"Sheared5({bname}|{pname})", "w": best_w_here,
                            "thr": [round(float(z), 5) for z in thr],
                        }
                    # Polish best candidate with coordinate + threshold perturbation if close to 0 conflicts!
                    if 0 < nc <= max(15, M // 12) and M <= 450:
                        # Local polish on threshold shifts & phase phi!
                        best_thr_p = thr.copy()
                        best_phi_p = phi
                        best_nc_p = nc
                        best_is_p = is_sz
                        for trial_p in range(60):
                            cand_phi = (phi + rng.uniform(-0.5, 0.5) * inv_M) % 1.0
                            delta = rng.normal(0, 0.015, size=len(thr))
                            cand_thr = np.sort(np.clip(best_thr_p + delta, 0.02, 0.98))
                            u2 = ((t_arr * np.array(best_w_here)[None, :]) * inv_M + cand_phi) % 1.0
                            Y2 = quantize_thresholds(u2, cand_thr)
                            X2 = (Y2.astype(np.int64) @ invA_T) % 7
                            diff2 = (X2[:, None, :] - X2[None, :, :]) % 7
                            nc2 = (int(np.all((diff2 <= 1) | (diff2 == 6), axis=2).sum()) - M) // 2
                            if nc2 < best_nc_p:
                                best_nc_p = nc2; best_thr_p = cand_thr; best_phi_p = cand_phi
                                _, best_is_p, _ = count_conflicts_and_extract_is(X2)
                        if best_is_p > best_overall["best_IS"] or (best_is_p == best_overall["best_IS"] and best_nc_p < best_overall["min_conf"]):
                            best_overall = {
                                "d": d, "M": M, "best_IS": best_is_p, "min_conf": best_nc_p,
                                "mode": f"Sheared5-Polished({bname}|{pname})", "w": best_w_here,
                                "thr": [round(float(z), 5) for z in best_thr_p], "phi": round(float(best_phi_p), 6),
                            }

        # --- (B) WARPED 7-BIN BEATTY ON FULL C_7^d ---
        W_use7 = W_all[:min(n_c, 1500 if M <= 150 else (500 if M <= 450 else 250))]
        for (pname, thr) in profiles_7:
            phi = 0.5 * inv_M
            best_c7 = 10**9
            best_w7 = None
            for wi in range(len(W_use7)):
                w = W_use7[wi]
                u = ((t_arr * w[None, :]) * inv_M + phi) % 1.0
                X = quantize_thresholds(u, thr).astype(np.int64)
                if M <= 420:
                    diff = (X[:, None, :] - X[None, :, :]) % 7
                    nc = (int(np.all((diff <= 1) | (diff == 6), axis=2).sum()) - M) // 2
                else:
                    diff0 = (X[:64, None, :] - X[None, :, :]) % 7
                    if (int(np.all((diff0 <= 1) | (diff0 == 6), axis=2).sum()) - 64) > max(20, 4 * best_c7):
                        continue
                    nc, _, _ = count_conflicts_and_extract_is(X)
                if nc < best_c7:
                    best_c7 = nc; best_w7 = w.tolist()
                    if nc == 0: break
            if best_w7 is not None:
                u = ((t_arr * np.array(best_w7)[None, :]) * inv_M + phi) % 1.0
                X = quantize_thresholds(u, thr).astype(np.int64)
                nc, is_sz, _ = count_conflicts_and_extract_is(X)
                if is_sz > best_overall["best_IS"] or (is_sz == best_overall["best_IS"] and nc < best_overall["min_conf"]):
                    best_overall = {
                        "d": d, "M": M, "best_IS": is_sz, "min_conf": nc,
                        "mode": f"Warp7({pname})", "w": best_w7,
                        "thr": [round(float(z), 5) for z in thr],
                    }

        best_overall["elapsed_s"] = round(time.time() - t0, 2)
        print(f"  [Beatty Push d={d} M={M:4d}] best_IS={best_overall['best_IS']:4d} (min_conf={best_overall['min_conf']:3d}) "
              f"| {best_overall['mode']} | w={best_overall.get('w')} [{best_overall['elapsed_s']}s]", flush=True)
        results.append(best_overall)
    return results


def main():
    t0 = time.time()
    specs = build_sheared_box_specs()
    print("=== SHEARED 5^d WAVEGUIDE BOXES LOADED (EXACT INVERSES MOD 7 VERIFIED) ===", flush=True)
    for d in sorted(specs.keys()):
        print(f"  d={d}: {[nm for nm, _, _ in specs[d]]}", flush=True)

    out = {"by_dim": {}}
    # d = 3: Cycle 1 uniform Beatty max = 31; target alpha(C_7^3) = 33!
    print("\n=== d = 3 (Cycle 1 Beatty = 31 | alpha = 33) ===", flush=True)
    out["by_dim"]["d=3"] = search_sheared_beatty_d(3, [32, 33, 34, 35], specs[3], n_random_w=3000)

    # d = 4: Cycle 1 uniform Beatty = 105; target alpha(C_7^4) = 108 (record 109)!
    print("\n=== d = 4 (Cycle 1 Beatty = 105 | alpha >= 108) ===", flush=True)
    out["by_dim"]["d=4"] = search_sheared_beatty_d(4, [106, 107, 108, 109, 112], specs[4], n_random_w=2200)

    # d = 5: Cycle 1 Beatty ~340; target alpha(C_7^5) = 367!
    print("\n=== d = 5 (target alpha >= 367) ===", flush=True)
    out["by_dim"]["d=5"] = search_sheared_beatty_d(5, [350, 360, 367, 370], specs[5], n_random_w=1200)

    # d = 6: Cycle 1 Beatty = 1,050 (1,078 w/ 7 conf); target 1,109!
    print("\n=== d = 6 (Cycle 1 Beatty = 1,050/1,078 | target >= 1,109) ===", flush=True)
    out["by_dim"]["d=6"] = search_sheared_beatty_d(6, [1085, 1108, 1110], specs[6], n_random_w=500)

    # d = 7: Cycle 1 Beatty = 3,150 (3,248 w/ 7 conf); target 3,686!
    print("\n=== d = 7 (Cycle 1 Beatty = 3,150/3,248 | target >= 3,686) ===", flush=True)
    out["by_dim"]["d=7"] = search_sheared_beatty_d(7, [3320, 3500], specs[7], n_random_w=350)

    out_path = os.path.join(OUT_DIR, "wc_s23c2_p5_warped_57_beatty.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
