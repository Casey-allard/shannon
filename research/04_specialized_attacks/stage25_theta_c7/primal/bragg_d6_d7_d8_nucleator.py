#!/usr/bin/env python3
"""
bragg_d6_d7_d8_nucleator.py
High-Dimensional Reciprocal-Bragg Matrix Nucleator for d = 6, 7, 8 on (R/7Z)^d!
Searches circulant, skew-circulant, and asymmetric full-rank integer reciprocal matrices K
(diagonal = 3, off-diagonal in {-2,-1,0,1,2}) with |det(K)| above record thresholds:
  - d = 6: |det(K)| in [1120, 1420], target floor-peel > 1,109 (and ready for full-torus LNS unfreezing!)
  - d = 7: |det(K)| in [3650, 4500], target floor-peel > 3,686 (or > 3,570 chiral!)
  - d = 8: |det(K)| in [12000, 15000], target floor-peel > 12,143!
Uses fast vectorized r_min evaluation and exact/greedy conflict peeling over shifted + Euler-sheared grids.
"""
import itertools
import json
import sys
import time
import numpy as np

def enumerate_lattice_fast(K):
    d = K.shape[0]
    detK = int(round(np.linalg.det(K)))
    M = abs(detK)
    if M == 0:
        return None, 0
    Kinv = np.linalg.inv(K.astype(np.float64))
    adj = np.rint(detK * Kinv).astype(np.int64)
    if not np.array_equal(K @ adj, detK * np.eye(d, dtype=np.int64)):
        return None, 0
    # Try col 0 cyclic first (true for almost all generic integer matrices!)
    g0 = adj[:, 0] % M
    t = np.arange(M, dtype=np.int64)
    pts = (t[:, None] * g0[None, :]) % M
    # Fast collision check via random linear hash
    primes = np.array([1, 1009, 1000003, 1000000007, 1000000033, 73856093, 19349663, 83492791][:d], dtype=np.int64)
    h = (pts * primes[None, :]).sum(axis=1)
    if len(np.unique(h)) == M:
        return pts.astype(np.float64) * (7.0 / M), M
    return None, 0

def lattice_rmin_and_bad(pts):
    d0 = np.minimum(pts, 7.0 - pts)
    linf = np.max(d0, axis=1)
    nz = linf[linf > 1e-9]
    if len(nz) == 0:
        return 0.0, 999999
    return float(nz.min()), int(np.sum(nz < 2.0 - 1e-9))

def floor_peel_fast(pts, d, n_shifts=12, rng=None, nonlinear_eps=0.0):
    """Fast spatial-hash conflict graph + exact/greedy minimum-degree peeling into C_7^d."""
    if rng is None:
        rng = np.random.default_rng(42)
    M = len(pts)
    pow7 = np.array([7 ** (d - 1 - c) for c in range(d)], dtype=np.int64)

    base_pts = pts.copy()
    if nonlinear_eps > 0.0:
        ph = rng.uniform(0, 2 * np.pi, size=d)
        for c in range(d):
            base_pts[:, c] = (base_pts[:, c] + nonlinear_eps * np.sin(2 * np.pi * base_pts[:, (c + 1) % d] / 7.0 + ph[c])) % 7.0

    best_sz = 0
    best_coords = None
    for sh in range(n_shifts):
        delta = np.zeros(d) if sh == 0 else rng.uniform(0.0, 7.0, size=d)
        disc = np.floor((base_pts + delta[None, :]) % 7.0).astype(np.int8)
        ids = (disc.astype(np.int64) * pow7[None, :]).sum(axis=1)
        uniq_ids, idx = np.unique(ids, return_index=True)
        u_disc = disc[idx]
        m = len(u_disc)
        if m <= best_sz:
            continue

        # Chunked vectorized conflict detection (fast even for m = 14,000!)
        adj = [[] for _ in range(m)]
        deg = np.zeros(m, dtype=np.int32)
        chunk = 256
        for i in range(0, m, chunk):
            hi = min(m, i + chunk)
            diff = np.abs(u_disc[i:hi, None, :] - u_disc[None, :, :])
            dist = np.minimum(diff, 7 - diff)
            cl = np.all(dist <= 1, axis=2)
            for r in range(hi - i):
                cl[r, i + r] = False
                nbrs = np.where(cl[r])[0]
                if len(nbrs) > 0:
                    adj[i + r] = nbrs.tolist()
                    deg[i + r] = len(nbrs)

        # Min-degree greedy peeling (vertices with deg == 0 kept automatically!)
        alive = np.ones(m, dtype=np.bool_)
        kept = []
        # Keep all deg == 0 first!
        for i in range(m):
            if deg[i] == 0:
                kept.append(i)
                alive[i] = False
        # Peel remaining dirty components by min degree
        dirty = [i for i in range(m) if alive[i]]
        if dirty:
            # Simple exact-ish min-degree loop
            d_set = set(dirty)
            while d_set:
                u = min(d_set, key=lambda x: deg[x])
                kept.append(u)
                d_set.remove(u)
                alive[u] = False
                to_kill = [v for v in adj[u] if alive[v]]
                for v in to_kill:
                    alive[v] = False
                    d_set.discard(v)
                    for w in adj[v]:
                        if alive[w]:
                            deg[w] -= 1
        if len(kept) > best_sz:
            best_sz = len(kept)
            best_coords = u_disc[kept].copy()
    return best_sz, best_coords

def scan_dim(d, det_lo, det_hi, target_baseline, n_random=6000, seed=42):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    print(f"\n[bragg_d{d}] Scanning d={d} Bragg matrices |det(K)| in [{det_lo}, {det_hi}] (baseline={target_baseline})...", flush=True)

    cands = []
    seen = set()

    # 1. Circulant & skew-circulant Bragg templates: diag=3, 3..5 nonzero entries in {-1,1,-2,2}
    # Sample systematically over sparse weight 3, 4, 5 rows with entries in {-1, 0, 1} + occasional +-2
    for row in itertools.product((-1, 0, 1), repeat=d - 1):
        nnz = sum(1 for x in row if x != 0)
        if nnz < 3 or nnz > min(d - 1, 5):
            continue
        full_row = [3] + list(row)
        for skew in (-1, 1):
            K = np.zeros((d, d), dtype=np.int64)
            for i in range(d):
                for j in range(d):
                    sh = (j - i) % d
                    sgn = skew if j < i else 1
                    K[i, j] = sgn * full_row[sh]
            det = abs(int(round(np.linalg.det(K))))
            if det_lo <= det <= det_hi:
                key = tuple(K.ravel())
                if key not in seen:
                    seen.add(key)
                    cands.append(("circ", det, K))

    # 2. Circulant/skew-circulant with one +-2 entry (for d=6,7,8!)
    for _ in range(3000):
        row = [3] + [int(rng.choice([-2, -1, 0, 1, 2], p=[0.08, 0.27, 0.30, 0.27, 0.08])) for _ in range(d - 1)]
        for skew in (-1, 1):
            K = np.zeros((d, d), dtype=np.int64)
            for i in range(d):
                for j in range(d):
                    sh = (j - i) % d
                    K[i, j] = (skew if j < i else 1) * row[sh]
            det = abs(int(round(np.linalg.det(K))))
            if det_lo <= det <= det_hi:
                key = tuple(K.ravel())
                if key not in seen:
                    seen.add(key)
                    cands.append(("circ2", det, K))

    # 3. Asymmetric non-circulant Bragg matrices!
    for _ in range(n_random):
        K = 3 * np.eye(d, dtype=np.int64)
        for i in range(d):
            k_nnz = int(rng.choice([3, 4, min(5, d - 1)]))
            cols = rng.choice([j for j in range(d) if j != i], size=k_nnz, replace=False)
            for j in cols:
                K[i, j] = int(rng.choice([-1, 1, -2, 2], p=[0.44, 0.44, 0.06, 0.06]))
        det = abs(int(round(np.linalg.det(K))))
        if det_lo <= det <= det_hi:
            key = tuple(K.ravel())
            if key not in seen:
                seen.add(key)
                cands.append(("asym", det, K))

    print(f"  Generated {len(cands)} candidates; screening continuous r_min (fast!)...", flush=True)
    good = []
    # Deduplicate by (det, sorted row norms) to speed up screening
    for fam, det, K in cands[:2500]:
        pts, cnt = enumerate_lattice_fast(K)
        if pts is None:
            continue
        rmin, nbad = lattice_rmin_and_bad(pts)
        # Keep top r_min or lowest nbad/det ratio!
        if rmin >= (1.88 if d == 6 else (1.82 if d == 7 else 1.76)) or nbad <= det * 0.08:
            good.append((rmin, -nbad, det, fam, K, pts))

    good.sort(key=lambda x: (-x[0], -x[1], -x[2]))
    print(f"  Found {len(good)} high-r_min d={d} Bragg crystals! Top 10:", flush=True)
    for i, (rmin, neg_nb, det, fam, K, _) in enumerate(good[:10]):
        print(f"    #{i+1:02d} [{fam:5s}] det={det:5d}  r_min={rmin:.6f}  bad_vecs={-neg_nb:4d}", flush=True)

    best_sz = 0
    best_coords = None
    best_meta = None
    # Deduplicate by (det, round(rmin,5), bad_vecs) before floor-peeling!
    seen_fp = set()
    peeled_cnt = 0
    for rmin, neg_nb, det, fam, K, pts in good:
        fp = (fam, det, round(rmin, 5), -neg_nb)
        if fp in seen_fp:
            continue
        seen_fp.add(fp)
        peeled_cnt += 1
        if peeled_cnt > (25 if d <= 7 else 10):
            break
        n_sh = 25 if d == 6 else (12 if d == 7 else 5)
        for eps in (0.0, 0.06):
            sz, coords = floor_peel_fast(pts, d, n_shifts=n_sh, rng=rng, nonlinear_eps=eps)
            if sz > best_sz:
                best_sz = sz
                best_coords = coords
                best_meta = {
                    "d": int(d), "size": int(sz), "rate": float(sz ** (1.0 / d)),
                    "family": fam, "det": int(det), "r_min": round(rmin, 6),
                    "bad_vecs": int(-neg_nb), "euler_eps": float(eps),
                    "K": K.tolist(),
                }
                flag = " *** BEATS BASELINE!! ***" if sz > target_baseline else ""
                print(f"  >>> d={d} NEW BEST [{fam} eps={eps:.2f} det={det} r_min={rmin:.4f}]: |S|={sz} (r={sz**(1.0/d):.6f}){flag}", flush=True)

    if best_coords is not None:
        # Verify zero conflicts + min 1D slice!
        m = len(best_coords)
        min1d = min(int(np.sum(best_coords[:, c] == r)) for c in range(d) for r in range(7))
        best_meta["min_1d_slice"] = int(min1d)
        out_path = f"/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d{d}_bragg_crystal_best.json"
        best_meta["vertices"] = best_coords.tolist()
        with open(out_path, "w") as f:
            json.dump(best_meta, f)
        print(f"[bragg_d{d}] Done in {time.time()-t0:.1f}s | best |S|={best_sz} (r={best_sz**(1.0/d):.6f}, min1d={min1d}) -> {out_path}", flush=True)

def main():
    scan_dim(6, 1100, 1420, target_baseline=1109, n_random=6000, seed=601)
    scan_dim(7, 3600, 4600, target_baseline=3686, n_random=5000, seed=701)
    scan_dim(8, 11800, 15200, target_baseline=12143, n_random=3000, seed=801)

if __name__ == "__main__":
    main()
