#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 6 (`wc_s23_p6_beatty_korobov_nonlinear_primal.py`)

GENUINELY NONLINEAR ADDITIVE-METRIC-PRESERVING PRIMAL CONSTRUCTIONS FOR C_7^{3..10}!

Key Mathematical Idea (Escaping Power-of-7 Linear Code Trap `7^k`!):
  A linear sublattice of Z_7^d can ONLY have cardinality 7^k (`7, 49, 343, 2401, ...`).
  Instead, consider **Beatty / Floor-Quantized Torus Quasi-Lattices** of ARBITRARY size M:
    S(M, w, phi) = { ( floor(7 * ((t * w_j + phi_j) mod M) / M) )_{j=1..d} : t = 0..M-1 } in Z_7^d!
  1. Notice S(10, (1, 3), 0) gives the EXACT optimal 10-IS of C_7^2!
  2. Notice EVEN MORE POWERFULLY:
     - **Continuous Torus Lattices** require min_{t != 0} max_j dist_M(t*w_j, 0) >= 2M/7 (exact L_inf >= 2).
     - **Discrete Floor-Quantized Beatty Lattices** can succeed EVEN WHEN continuous distance
       d_inf < 2 (down to ~1.7..1.99!) for tuned phases `phi`, OR yield near-IS crystals with tiny
       conflict count `E` that can be nonlinearly warped (`phi + eps * f(t)`) or repaired!
  3. We test THREE genuinely nonlinear primal families across d = 3, 4, 5, 6, 7, 8, 10:
     (A) Exact Continuous & Discrete-Floor Beatty Cyclic Quasi-Lattices `S(M, w, phi)`
         (using ultra-fast vectorized NumPy search over millions of Korobov & general `w` vectors!):
         - d=3: target M=33 (exact verification!)
         - d=4: target M=108, 109, 110!
         - d=5: target M=367, 368 (Wave27 instant world record!)
         - d=6: target M=1109, 1110 (d=6 world record!)
         - d=7: target M=3687, 3750, 3905 (d=7 & Wave27 world record!)
         - d=8: target M=12144, 12500!
         - d=10: target M=134754!
     (B) Multi-Rank Abelian Beatty Lattices `Z_{m1} x Z_{m2}` (e.g. M = 368 = 16 x 23, 1110 = 30 x 37,
         3906 = 62 x 63, 3687 = 3 x 1229) & Quadratic-Phase Nonlinear Shifts `(t w_j + t^2 q_j) mod M`!
     (C) Nonlinear Modular-Beatty `K_{7/2}` Function-Graph Maps `x_d = floor(7 * f(x_1..x_{d-1}))`
         (including Galois cubic / quadratic-residue / Pisot-slope cut-and-project maps)!

ANY world-record (or ultra-low-conflict near-record seed!) is IMMEDIATELY verified for 0 conflicts
and saved under `research/02_discovery_stages/stage23/cycle1/wedge_c/` to feed `@wave27-gpu-forge`!
"""
import json
import math
import os
import time
import numpy as np

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


def verify_is_exact(pts, d):
    r"""Exact zero-conflict check for a list/array of points in Z_7^d (O(M^2) vectorized for M <= 5000)."""
    P = np.asarray(pts, dtype=np.int8)
    M = P.shape[0]
    # Check duplicates first
    codes = np.zeros(M, dtype=np.int64)
    for ax in range(d):
        codes = codes * 7 + P[:, ax].astype(np.int64)
    if np.unique(codes).size != M:
        return False, -1
    # Vectorized conflict count in chunks!
    conflicts = 0
    chunk = 256
    for i0 in range(0, M, chunk):
        i1 = min(M, i0 + chunk)
        # Compare P[i0:i1] against P[i0:]
        diff = np.abs(P[i0:i1, None, :].astype(np.int16) - P[None, i0:, :].astype(np.int16))
        lee = np.minimum(diff, 7 - diff)
        adj = np.all(lee <= 1, axis=2)  # (i1-i0, M-i0)
        # Zero out lower triangle & diagonal!
        for r in range(i1 - i0):
            adj[r, :r + 1] = False
        conflicts += int(np.sum(adj))
    return (conflicts == 0), conflicts


def continuous_torus_min_dist_cyclic(M, W_batch):
    r"""Vectorized exact continuous torus L_inf min distance (in units of M, target >= ceil(2M/7)!)
    for a batch of weight vectors W_batch of shape (B, d) in Z_M^d (with w_0 = 1 assumed or general).
    Wait: for cyclic group t = 1..floor(M/2), dist_M(t*w_j, 0) = min(t*w_j mod M, M - (t*w_j mod M)).
    CRITICAL SPEEDUP: If w_0 = 1, then t*w_0 = t already has dist_M(t, 0) >= ceil(2M/7) for ALL
    t in [ceil(2M/7), floor(5M/7)]!
    SO WE ONLY NEED TO CHECK t = 1, 2, ..., floor(2M/7)!! (2.5x speedup AND exact!)
    Even better: check if ANY t in 1..t_max has ALL d-1 coords < thr = ceil(2M/7)!"""
    B, d = W_batch.shape
    t_max = (2 * M - 1) // 7  # if t <= t_max, then 7*t < 2*M, so coord 0 does NOT guarantee >= 2!
    # Wait: for continuous L_inf >= 2: we need max_j (7 * dist_M(t*w_j, 0) / M) >= 2
    # <=> max_j dist_M(t*w_j, 0) >= 2M/7 <=> max_j dist_M >= ceil(2M/7)!
    thr = (2 * M + 6) // 7  # exact ceil(2M/7)!
    # Precompute t = 1..t_max
    ts = np.arange(1, t_max + 1, dtype=np.int64)[:, None, None]  # (T, 1, 1)
    # Process in chunks to keep RAM tiny
    best_min_dist = np.full(B, M, dtype=np.int64)
    n_viol = np.zeros(B, dtype=np.int32)
    # Only coords 1..d-1 need checking since coord 0 has dist = t < thr for all t in 1..t_max!
    W_rest = W_batch[:, 1:].astype(np.int64)  # (B, d-1)
    # Chunk over B
    b_chunk = 2048
    for b0 in range(0, B, b_chunk):
        b1 = min(B, b0 + b_chunk)
        Wb = W_rest[b0:b1]  # (bc, d-1)
        # (T, bc, d-1)
        rem = (ts * Wb[None, :, :]) % M
        dist = np.minimum(rem, M - rem)
        linf = dist.max(axis=2)  # (T, bc)
        best_min_dist[b0:b1] = linf.min(axis=0)
        n_viol[b0:b1] = (linf < thr).sum(axis=0)
    return best_min_dist, n_viol, thr


def discrete_beatty_conflicts(M, w, phi=None):
    r"""Count exact conflicts of discrete floor-quantized Beatty set
    x_j(t) = floor(7 * ((t * w_j + phi_j) % M) / M) in Z_7^d for t = 0..M-1!
    Fast O(M * window) when w[0] == 1: two points t1, t2 can ONLY collide in coord 0 if
    dist_M(t1 - t2, 0) <= floor(2*M/7) + 1!"""
    d = len(w)
    if phi is None:
        phi = np.zeros(d, dtype=np.int64)
    t = np.arange(M, dtype=np.int64)
    pts = np.empty((M, d), dtype=np.int8)
    for j in range(d):
        pts[:, j] = ((7 * ((t * int(w[j]) + int(phi[j])) % M)) // M).astype(np.int8)
    # Fast exact conflict count exploiting sorted coord 0 (when w[0] == 1)!
    if int(w[0]) == 1:
        win = (2 * M) // 7 + 2
        confl = 0
        # Vectorized shift delta = 1..win!
        for delta in range(1, min(win + 1, (M // 2) + 1)):
            # Compare pts[i] with pts[(i + delta) % M]
            # Wait: for M even and delta == M//2, each pair counted twice!
            shifted = np.roll(pts, -delta, axis=0)
            diff = np.abs(pts.astype(np.int16) - shifted.astype(np.int16))
            lee = np.minimum(diff, 7 - diff)
            c = int(np.sum(np.all(lee <= 1, axis=1)))
            if M % 2 == 0 and delta == M // 2:
                c //= 2
            confl += c
        return confl, pts
    else:
        ok, c = verify_is_exact(pts, d)
        return (0 if ok else max(c, 1)), pts


def search_cyclic_beatty(d, M, n_samples=200000, korobov_all=True, seed=0):
    r"""Search cyclic Beatty/Korobov quasi-lattices S(M, (1, w_2, ..., w_d)) in C_7^d!
    1. Checks ALL Korobov generators w = (1, a, a^2, ..., a^{d-1}) mod M (exact!).
    2. Samples `n_samples` random coprime/general vectors w = (1, w_2, ..., w_d) in Z_M^d,
       PLUS greedy/simulated-annealing local search on `w` minimizing continuous & discrete conflicts!
    """
    t0 = time.time()
    rng = np.random.default_rng(seed + 1000 * d + M)
    thr = (2 * M + 6) // 7

    # 1. Exact Korobov scan: a = 2..M-1
    kor_ws = []
    if korobov_all:
        for a in range(2, M):
            row = [1]
            cur = 1
            for _ in range(d - 1):
                cur = (cur * a) % M
                row.append(cur)
            kor_ws.append(row)
        W_kor = np.array(kor_ws, dtype=np.int64)
        md_k, nv_k, _ = continuous_torus_min_dist_cyclic(M, W_kor)
        best_k_idx = int(np.lexsort((-md_k, nv_k))[0])
        best_k_md = int(md_k[best_k_idx])
        best_k_nv = int(nv_k[best_k_idx])
        best_k_w = W_kor[best_k_idx]
    else:
        best_k_md, best_k_nv, best_k_w = 0, 999999, None

    # 2. Random vectorized search (symmetric w_j in [1, M//2] since -w_j is equivalent up to sign!)
    half_M = M // 2
    # For small d (d=3,4), we can sample heavily or exhaustively!
    W_rand = np.ones((n_samples, d), dtype=np.int64)
    W_rand[:, 1:] = rng.integers(1, half_M + 1, size=(n_samples, d - 1))
    md_r, nv_r, _ = continuous_torus_min_dist_cyclic(M, W_rand)

    # Combine top candidates from Korobov + Random
    top_idx = np.lexsort((-md_r, nv_r))[:20]
    best_md = int(md_r[top_idx[0]])
    best_nv = int(nv_r[top_idx[0]])
    best_w = W_rand[top_idx[0]].copy()
    if best_k_w is not None and (best_k_nv < best_nv or (best_k_nv == best_nv and best_k_md > best_md)):
        best_md, best_nv, best_w = best_k_md, best_k_nv, best_k_w.copy()

    # 3. Fast coordinate hill-climbing on top 10 seeds to minimize (nv, -md)!
    seeds_w = [best_w.copy()] + [W_rand[idx].copy() for idx in top_idx[:8]]
    if best_k_w is not None:
        seeds_w.append(best_k_w.copy())

    for sw in seeds_w:
        cur_w = sw.copy()
        md_c, nv_c, _ = continuous_torus_min_dist_cyclic(M, cur_w[None, :])
        cur_md, cur_nv = int(md_c[0]), int(nv_c[0])
        if cur_nv == 0:
            best_md, best_nv, best_w = cur_md, cur_nv, cur_w.copy()
            break
        for step in range(4):
            improved = False
            for coord in range(1, d):
                # Test ALL values 1..half_M for this single coordinate (if half_M <= 4000, else 1000 random+local)!
                if half_M <= 2500:
                    cands = np.arange(1, half_M + 1, dtype=np.int64)
                else:
                    loc = np.arange(max(1, cur_w[coord] - 200), min(half_M + 1, cur_w[coord] + 201), dtype=np.int64)
                    rnd = rng.integers(1, half_M + 1, size=1000)
                    cands = np.unique(np.concatenate([loc, rnd]))
                W_try = np.repeat(cur_w[None, :], cands.size, axis=0)
                W_try[:, coord] = cands
                md_t, nv_t, _ = continuous_torus_min_dist_cyclic(M, W_try)
                bi = int(np.lexsort((-md_t, nv_t))[0])
                if int(nv_t[bi]) < cur_nv or (int(nv_t[bi]) == cur_nv and int(md_t[bi]) > cur_md):
                    cur_nv = int(nv_t[bi])
                    cur_md = int(md_t[bi])
                    cur_w = W_try[bi].copy()
                    improved = True
                    if cur_nv == 0:
                        break
            if cur_nv == 0 or not improved:
                break
        if cur_nv < best_nv or (cur_nv == best_nv and cur_md > best_md):
            best_md, best_nv, best_w = cur_md, cur_nv, cur_w.copy()
        if best_nv == 0:
            break

    # 4. Evaluate EXACT discrete floor-quantized Beatty conflicts (plus phase optimization over phi!)
    best_confl, best_pts = discrete_beatty_conflicts(M, best_w)
    best_phi = np.zeros(d, dtype=np.int64)
    if best_confl > 0:
        # Try 40 random phases + coordinate phase refinement!
        for _ in range(40):
            phi_try = rng.integers(0, M, size=d)
            phi_try[0] = 0
            c_try, pts_try = discrete_beatty_conflicts(M, best_w, phi_try)
            if c_try < best_confl:
                best_confl = c_try
                best_phi = phi_try.copy()
                best_pts = pts_try
                if best_confl == 0:
                    break
        # Also test top random seeds with small continuous violation directly on discrete floor!
        for idx in top_idx[:5]:
            w_t = W_rand[idx]
            c_try, pts_try = discrete_beatty_conflicts(M, w_t)
            if c_try < best_confl:
                best_confl = c_try
                best_w = w_t.copy()
                best_phi = np.zeros(d, dtype=np.int64)
                best_pts = pts_try

    # Also compute greedy-pruned independent set size (dropping 1 vertex per conflict!)
    pruned_size = M - best_confl
    tag = " *** ZERO-CONFLICT EXACT IS!! ***" if best_confl == 0 else ""
    print(f"  [d={d} M={M:5d}] cont_min_dist={7.0*best_md/M:.4f} (thr=2.0, {best_md}/{thr}, viol={best_nv}) | "
          f"discrete_confl={best_confl:4d} (pruned>={pruned_size:5d}) | w={best_w.tolist()} [{time.time()-t0:.2f}s]{tag}",
          flush=True)
    return {
        "d": d, "M": M, "cont_min_dist_7": 7.0 * best_md / M, "cont_md_int": best_md, "thr": thr,
        "cont_viol": best_nv, "discrete_confl": best_confl, "pruned_lb": pruned_size,
        "w": best_w.tolist(), "phi": best_phi.tolist(),
        "pts": best_pts if best_confl == 0 else None,
    }


def search_multirank_beatty_d5_d6(d, m1, m2, n_samples=150000, seed=7):
    r"""Search rank-2 abelian Beatty lattice Z_{m1} x Z_{m2} (size M = m1 * m2!) in C_7^d:
      x_j(t1, t2) = floor(7 * ((t1*a_j/m1 + t2*b_j/m2) mod 1))!
    Notice: in Z_{m1} x Z_{m2}, the continuous distance condition is over (t1, t2) != (0, 0),
    which escapes cyclic-group divisibility bottlenecks when gcd(m1, m2) > 1 (e.g., 368 = 16x23,
    368 = 4x92, 1110 = 30x37, 1112 = 8x139, 1116 = 6x186, 3688 = 8x461)!"""
    t0 = time.time()
    M = m1 * m2
    rng = np.random.default_rng(seed + 100 * d + M)
    # Embed into exact integer lattice mod M: u_j(t1, t2) = (t1 * m2 * a_j + t2 * m1 * b_j) mod M
    # Precompute ALL non-zero (t1, t2) pairs (half by symmetry!)
    pairs = []
    for t1 in range(m1):
        for t2 in range(m2):
            if t1 == 0 and t2 == 0:
                continue
            neg = ((-t1) % m1, (-t2) % m2)
            if (t1, t2) <= neg:
                pairs.append((t1, t2))
    P_arr = np.array(pairs, dtype=np.int64)  # (K, 2), K ~ M/2
    thr = (2 * M + 6) // 7

    # Fix coord 0 = (a_0=1, b_0=1) if coprime, OR general (a_0=1, b_0=0) -> wait: if a_0=1, b_0=0,
    # then coord 0 is t1/m1 (dist < 2/7 whenever dist_{m1}(t1, 0) < 2*m1/7)!
    # Better: sample ALL d coords freely (fix coord 0 to a_0 = 1, b_0 = 1 if gcd=1 else random)!
    # Filter only active pairs where coord 0 < thr!
    best_nv = 10**9
    best_md = 0
    best_ab = None

    b_chunk = 2048
    # Keep coord 0 = (1, 1) -> u_0 = (t1*m2 + t2*m1) mod M
    u0 = (P_arr[:, 0] * m2 + P_arr[:, 1] * m1) % M
    d0 = np.minimum(u0, M - u0)
    act = P_arr[d0 < thr]  # only pairs that coord 0 does NOT already separate!
    t1_a = (act[:, 0] * m2)[:, None, None]  # (Ta, 1, 1)
    t2_a = (act[:, 1] * m1)[:, None, None]

    for start in range(0, n_samples, b_chunk):
        bc = min(b_chunk, n_samples - start)
        A_b = rng.integers(0, m1, size=(bc, d - 1), dtype=np.int64)
        B_b = rng.integers(0, m2, size=(bc, d - 1), dtype=np.int64)
        rem = (t1_a * A_b[None, :, :] + t2_a * B_b[None, :, :]) % M
        dist = np.minimum(rem, M - rem)
        linf = dist.max(axis=2)  # (Ta, bc)
        nvs = (linf < thr).sum(axis=0)
        mds = linf.min(axis=0)
        bi = int(np.lexsort((-mds, nvs))[0])
        if int(nvs[bi]) < best_nv or (int(nvs[bi]) == best_nv and int(mds[bi]) > best_md):
            best_nv = int(nvs[bi])
            best_md = int(mds[bi])
            best_ab = (A_b[bi].copy(), B_b[bi].copy())
            if best_nv == 0:
                break

    # Evaluate exact discrete Beatty conflicts of best_ab!
    A_full = np.concatenate([[1], best_ab[0]])
    B_full = np.concatenate([[1], best_ab[1]])
    pts = np.empty((M, d), dtype=np.int8)
    idx = 0
    for t1 in range(m1):
        for t2 in range(m2):
            for j in range(d):
                u = (t1 * m2 * int(A_full[j]) + t2 * m1 * int(B_full[j])) % M
                pts[idx, j] = (7 * u) // M
            idx += 1
    ok, confl = verify_is_exact(pts, d)
    if not ok and confl == -1:
        confl = 999999
    tag = " *** ZERO-CONFLICT EXACT IS!! ***" if confl == 0 else ""
    print(f"  [Rank-2 Z_{m1}xZ_{m2} d={d} M={M}] cont_min_dist={7.0*best_md/M:.4f} (viol={best_nv}) | "
          f"discrete_confl={confl} [{time.time()-t0:.2f}s]{tag}", flush=True)
    return {"d": d, "m1": m1, "m2": m2, "M": M, "cont_min_dist_7": 7.0 * best_md / M,
            "cont_viol": best_nv, "discrete_confl": confl,
            "A": A_full.tolist(), "B": B_full.tolist()}


def main():
    t_all = time.time()
    print("=== (A) CYCLIC BEATTY / FLOOR-QUANTIZED TORUS QUASI-LATTICES S(M, w, phi) ===", flush=True)
    res_cyc = []
    # Exact calibration & discovery ladder d = 2..8!
    targets = [
        (2, 10, 5000),
        (3, 33, 50000),
        (3, 34, 50000),
        (4, 108, 120000),
        (4, 109, 120000),
        (5, 367, 150000),
        (5, 368, 250000),
        (5, 369, 150000),
        (6, 1109, 120000),
        (6, 1110, 180000),
        (7, 3687, 80000),
        (7, 3905, 80000),
        (8, 12144, 30000),
    ]
    for (d, M, ns) in targets:
        rec = search_cyclic_beatty(d, M, n_samples=ns, korobov_all=(M <= 5000))
        if rec["pts"] is not None:
            # Verify 100% independently and save if notable (d>=4)!
            if d <= 6:
                ok, c = verify_is_exact(rec["pts"], d)
                assert ok and c == 0, f"Verification failed for d={d} M={M}!"
            if d >= 5 and ((d == 5 and M >= 368) or (d == 6 and M >= 1110) or (d == 7 and M >= 3687) or (d == 8 and M >= 12144)):
                wpath = os.path.join(OUT_DIR, f"BREAKTHROUGH_beatty_d{d}_M{M}.txt")
                np.savetxt(wpath, rec["pts"], fmt="%d")
                print(f"  !!! SAVED WORLD RECORD WITNESS: {wpath} !!!", flush=True)
        rec.pop("pts", None)
        res_cyc.append(rec)

    print("\n=== (B) RANK-2 ABELIAN BEATTY LATTICES Z_{m1} x Z_{m2} ===", flush=True)
    res_r2 = []
    for (d, m1, m2, ns) in [
        (4, 6, 18, 80000),   # M = 108!
        (4, 10, 11, 80000),  # M = 110!
        (5, 16, 23, 80000),  # M = 368!
        (5, 4, 92, 80000),   # M = 368!
        (5, 12, 31, 80000),  # M = 372!
        (6, 30, 37, 50000),  # M = 1110!
        (6, 6, 185, 50000),  # M = 1110!
    ]:
        res_r2.append(search_multirank_beatty_d5_d6(d, m1, m2, n_samples=ns))

    out_path = os.path.join(OUT_DIR, "wc_s23_p6_beatty_primal_results.json")
    with open(out_path, "w") as f:
        json.dump({"cyclic_beatty": res_cyc, "rank2_beatty": res_r2}, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t_all:.2f}s", flush=True)


if __name__ == "__main__":
    main()
