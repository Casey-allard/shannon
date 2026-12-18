#!/usr/bin/env python3
"""
l2b_d7_cyclotomic_bragg_scan.py
Mechanism L2b (<60s Exhaustive Pre-Flight):
  Exhaustive scan of ALL 352,947 sparse 7x7 skew-circulant (negacyclic) matrices
  K = skew_circ(a_0, ..., a_6) in Z[zeta_14] (a_0 in {2,3,4}, a_{1..6} in {-3..3})
  with |det K| in [3,850, 4,650]!
  Uses exact 7-point negacyclic DFT eigenvalues omega_k = exp(i*pi*(2k+1)/7) to filter
  352,947 determinants in <0.3s, screens exact continuous L_inf packing radius r_min(7 K^{-1} Z^7),
  and peels top lattices into zero-edge C_7^7 independent sets!
  Kill-Switch (BLACKBOARD_SYNTHESIS.md): kill L2b if max r_min < 1.82 or peeled < 3,550!
"""
import itertools
import json
import multiprocessing as mp
import time
import numpy as np

POW7 = np.array([7 ** (6 - c) for c in range(7)], dtype=np.int64)
OFFS7 = np.array(list(itertools.product((-1, 0, 1), repeat=7)), dtype=np.int8)
# Small screening vectors: weight 1, 2, 3 in {-1, 0, 1}^7 (1 + 2*6 + 4*15 + ... = ~700 vectors, using skew-circ symmetry fix first nonzero at col 0 = +1!)
SCREEN_VECS = []
for w in range(1, 5):
    for cols in itertools.combinations(range(1, 7), w - 1):
        for sgns in itertools.product((-1, 1), repeat=w - 1):
            v = [0] * 7
            v[0] = 1
            for c, s in zip(cols, sgns):
                v[c] = s
            SCREEN_VECS.append(v)
SCREEN_VECS = np.array(SCREEN_VECS, dtype=np.float64)  # (1000+, 7)


def make_skew7(a):
    K = np.zeros((7, 7), dtype=np.int64)
    for r in range(7):
        for j in range(7):
            k = (j - r) % 7
            K[r, j] = (-1 if j < r else 1) * a[k]
    return K


def canonical_skew7(a):
    """Canonical orbit key under T_7 (skew-shift), negation, and reversal."""
    best = None
    cur = list(a)
    for _ in range(14):
        for v in (cur, [-x for x in cur], list(reversed(cur)), [-x for x in reversed(cur)]):
            t = tuple(v)
            if best is None or t < best:
                best = t
        cur = [-cur[-1]] + cur[:-1]
    return best


def eval_batch(args):
    batch_a = args
    hits = []
    for a, det_i in batch_a:
        K = make_skew7(a)
        Kinv_raw = np.linalg.inv(K.astype(np.float64))
        Kinv = 7.0 * Kinv_raw
        # Fast L_inf screen using SCREEN_VECS (since K is skew-circulant, every nonzero combo shifts to first_nz=0 with +1!)
        vecs = SCREEN_VECS @ Kinv.T
        td = np.abs(((vecs + 3.5) % 7.0) - 3.5)
        r_scr = float(np.min(np.max(td, axis=1)))
        if r_scr >= 1.78:
            hits.append((r_scr, det_i, list(a)))
    return hits


def exact_rmin_and_peel(a, det_i):
    K = make_skew7(a)
    det_f = np.linalg.det(K.astype(np.float64))
    adjK = np.rint(det_f * np.linalg.inv(K.astype(np.float64))).astype(np.int64)
    if det_f < 0:
        adjK = -adjK
    # Because K is skew-circulant, adjK is also skew-circulant! Enumerate Z^7 / K Z^7 via BFS!
    seen = {(0, 0, 0, 0, 0, 0, 0)}
    res = [np.zeros(7, dtype=np.int64)]
    idx = 0
    while idx < len(res) and len(seen) < det_i:
        cur = res[idx]
        idx += 1
        for col in range(7):
            nr = (cur + adjK[:, col]) % det_i
            kt = (int(nr[0]), int(nr[1]), int(nr[2]), int(nr[3]), int(nr[4]), int(nr[5]), int(nr[6]))
            if kt not in seen:
                seen.add(kt)
                res.append(nr)
    if len(res) != det_i:
        return None
    pts = np.array(res, dtype=np.float64) * (7.0 / det_i)
    nz = pts[1:]
    td = np.minimum(nz, 7.0 - nz)
    r_exact = float(np.min(np.max(td, axis=1)))
    if r_exact < 1.78:
        return r_exact, 0, None

    # Fast greedy peeling in C_7^7 via direct blocked array (823,543 entries = 1.6 MB!)
    rng = np.random.default_rng(777)
    best_sz = 0
    best_coords = None
    N7 = 7 ** 7
    for sh in [np.zeros(7), np.full(7, 0.5), rng.random(7)]:
        disc = np.floor(pts + sh[None, :]).astype(np.int64) % 7
        ids = np.unique((disc * POW7[None, :]).sum(axis=1))
        # Decode unique coords
        uc = np.zeros((len(ids), 7), dtype=np.int8)
        tmp = ids.copy()
        for c in range(7):
            uc[:, c] = tmp // POW7[c]
            tmp %= POW7[c]
        # Build conflict counts quickly via blocked array of ALL points in uc!
        blk = np.zeros(N7, dtype=np.int16)
        for row in uc:
            nb = (((row[None, :] + OFFS7) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk[nb] += 1
        alive = np.ones(len(uc), dtype=np.bool_)
        # Peel highest-degree vertices until blk[ids[i]] == 1 for all alive i!
        while True:
            degs = np.where(alive, blk[ids] - 1, -1)
            mx = int(degs.max())
            if mx <= 0:
                break
            cands = np.flatnonzero(degs == mx)
            drop = int(cands[0])
            alive[drop] = False
            nb = (((uc[drop][None, :] + OFFS7) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk[nb] -= 1
        sz = int(alive.sum())
        if sz > best_sz:
            best_sz = sz
            best_coords = uc[alive]
    return r_exact, best_sz, best_coords


def main():
    t0 = time.time()
    print("=== MECHANISM L2b: EXHAUSTIVE Z[zeta_14] 7x7 SKEW-CIRCULANT BRAGG SCAN ===", flush=True)
    # Generate all 352,947 tuples: a0 in {2,3,4}, a1..6 in {-3..3}
    grid = np.array(list(itertools.product([2, 3, 4], *([range(-3, 4)] * 6))), dtype=np.int8)
    print(f"Generated {len(grid):,} vectors in {time.time()-t0:.2f}s. Computing exact negacyclic DFT dets...", flush=True)
    ks = np.arange(7)
    js = np.arange(7)
    V = np.exp(1j * np.pi * np.outer(js, 2 * ks + 1) / 7.0)  # (7, 7)
    # Chunked matmul for low RAM
    cands_map = {}
    for start in range(0, len(grid), 50000):
        ch = grid[start:start + 50000].astype(np.float64)
        eigs = ch @ V
        dets = np.abs(np.prod(eigs, axis=1))
        mask = (dets >= 3849.5) & (dets <= 4650.5)
        for idx in np.flatnonzero(mask):
            a = grid[start + int(idx)].tolist()
            di = int(round(float(dets[idx])))
            key = canonical_skew7(a)
            if key not in cands_map:
                cands_map[key] = (a, di)
    cands = list(cands_map.values())
    print(f"Filtered to {len(cands):,} unique T_7/reversal orbits with det in [3850, 4650] in {time.time()-t0:.2f}s!", flush=True)

    # Parallel L_inf screening across 12 threads!
    chunks = [cands[i::12] for i in range(12)]
    with mp.Pool(processes=12) as pool:
        res_lists = pool.map(eval_batch, chunks)
    hits = [h for sub in res_lists for h in sub]
    hits.sort(reverse=True)
    print(f"Screen complete in {time.time()-t0:.2f}s | {len(hits)} orbits with r_scr >= 1.78!", flush=True)
    for r_scr, di, a in hits[:15]:
        print(f"  r_scr={r_scr:.5f} | det={di:4d} | a={a}", flush=True)

    # Exact BFS r_min + C_7^7 peeling on top 12 candidates!
    print("\n--- Exact BFS r_min & C_7^7 Peeling on Top 12 Candidates ---", flush=True)
    best_r = 0.0
    best_peel = 0
    top_exact = []
    for r_scr, di, a in hits[:12]:
        out = exact_rmin_and_peel(a, di)
        if out is None:
            continue
        r_ex, sz, coords = out
        if r_ex > best_r:
            best_r = r_ex
        if sz > best_peel:
            best_peel = sz
        print(f"  a={a} | det={di:4d} | EXACT r_min={r_ex:.6f} | peeled C_7^7 = {sz:4d} [{time.time()-t0:.1f}s]", flush=True)
        top_exact.append({"a": a, "det": di, "r_min": r_ex, "peeled": sz})
        if sz >= 3650 and coords is not None:
            with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_cyclotomic_bragg_seed.json", "w") as f:
                json.dump({"d": 7, "a": a, "det": di, "r_min": r_ex, "size": sz, "vertices": coords.tolist()}, f)

    verdict = "ESCALATE" if (best_r >= 1.82 and best_peel >= 3550) else "KILL_L2b"
    print(f"\n[Mechanism L2b] DONE in {time.time()-t0:.1f}s | max_r_min={best_r:.6f} | max_peeled={best_peel} | VERDICT={verdict}", flush=True)
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/l2b_d7_cyclotomic_out.json", "w") as f:
        json.dump({"elapsed_sec": time.time() - t0, "n_orbits": len(cands), "max_r_min": best_r,
                   "max_peeled": best_peel, "verdict": verdict, "top": top_exact}, f, indent=2)


if __name__ == "__main__":
    main()
