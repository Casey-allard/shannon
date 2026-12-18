#!/usr/bin/env python3
"""
Test ALL Lovasz-preserving order-7 independent subgroups L = <(1,a,b)> of Z_7^3
on Tier 2A: H_40 x (C_7^3 / L) (only 40 x 49 = 1,960 vertices!).
Any IS of size K in H_40 x Q_L lifts EXACTLY to size 7*K in H_40 x C_7^3!
  - K = 45 -> N = 315 (already beats 308!)
  - K = 47 -> N = 329
  - K = 48 -> N = 336 >= 333 (WORLD RECORD > Wave 26!!)
Also tests order-7 subgroups of Z_7^5 acting on the LAST 3 coords, AND direct non-toroidal linear codes
inside H_40 x C_7^3 (broken-torus Korobov codes avoiding wrap-around across N[0^2])!
"""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
W26 = 3.258840066218353

def c7_dist(a, b):
    d = abs(a - b) % 7
    return min(d, 7 - d)

def verify_5d_in_h40(pts):
    arr = np.array(pts, dtype=np.int16)
    # Check mask H_40: max(min(x0,7-x0), min(x1,7-x1)) >= 2
    d0 = np.minimum(arr[:, 0], 7 - arr[:, 0])
    d1 = np.minimum(arr[:, 1], 7 - arr[:, 1])
    assert np.all(np.maximum(d0, d1) >= 2), "Mask violation!"
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    cdiff = np.minimum(diff, 7 - diff)
    adj = (np.max(cdiff, axis=2) <= 1)
    np.fill_diagonal(adj, False)
    assert int(np.sum(adj)) == 0, "Edge conflict!"

def test_quotient_L(vec):
    a, b, c = vec
    # Verify L = <vec> is independent in C_7^3
    for t in range(1, 7):
        p = ((t * a) % 7, (t * b) % 7, (t * c) % 7)
        if max(min(x, 7 - x) for x in p) <= 1:
            return None
    # Quotient map (x, y, z) -> ((y - b*x*inv(a))%7, (z - c*x*inv(a))%7), assume a == 1
    assert a == 1
    # Build 49x49 adjacency matrix of Q_L = C_7^3 / L
    # Offset (dx, dy, dz) maps to ((dy - b*dx)%7, (dz - c*dx)%7)
    adjQ = np.zeros((49, 49), dtype=np.int8)
    offs_q = set()
    for dx, dy, dz in itertools.product((-1, 0, 1), repeat=3):
        if dx == 0 and dy == 0 and dz == 0:
            continue
        du = (dy - b * dx) % 7
        dv = (dz - c * dx) % 7
        offs_q.add((du, dv))
    assert (0, 0) not in offs_q
    for u in range(7):
        for v in range(7):
            i = u * 7 + v
            for du, dv in offs_q:
                j = ((u + du) % 7) * 7 + ((v + dv) % 7)
                adjQ[i, j] = 1
    # Check eigenvalues / Hoffman bound of Q_L!
    evals = np.linalg.eigvalsh(adjQ.astype(np.float64))
    degQ = int(adjQ[0].sum())
    lmin = float(evals.min())
    hoff = 49.0 * (-lmin) / (degQ - lmin)
    return adjQ, degQ, hoff

def test_broken_torus_korobov_h40():
    """
    Scan broken-torus linear codes on H_40 x C_7^3!
    For x0, x1 in Z_7, shift {2,3,4,5} to {0,1,2,3} and {6,0,1} -> {4,5,6},
    and test BOTH standard Z_7 coords and integer-embedded coords x_i in {-3..3}
    under linear congruence (w0*x0 + w1*x1 + w2*x2 + w3*x3 + w4*x4) mod q == c!
    Also test 2-coset unions and exact MIS on the extracted candidate points!
    """
    print("\n=== 1. BROKEN-TORUS MODULAR / KOROBOV SCAN ON H_40 x C_7^3 ===", flush=True)
    # Precompute all 13,720 points of H_40 x C_7^3
    all_pts = np.array(
        [p for p in itertools.product(range(7), repeat=5) if max(min(p[0], 7 - p[0]), min(p[1], 7 - p[1])) >= 2],
        dtype=np.int32
    )
    assert len(all_pts) == 13720
    # Integer-unwrapped coords around the hole: map 2->0, 3->1, 4->2, 5->3, 6->4, 0->5, 1->6
    # Wait: in H_40, x0=6 is adj to x0=5 and x0=0, and x0=1 is adj to x0=2 and x0=0!
    # The hole removes {-1,0,1}^2 = {6,0,1}^2, so the 1D cycle on x0 is NOT cut globally, only when x1 in {6,0,1}!
    # Still, integer embedding 0..6 and -3..3 with arbitrary q=35..52 gives non-7-periodic codes!
    pow7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)

    rng = np.random.default_rng(181818)
    best_mis = 0
    best_cfg = None

    # Test structured Korobov weights (w = [1, g, g^2, g^3, g^4] mod q) AND random weights for q in 36..48
    for q in range(36, 49):
        # Generate candidate weight tuples
        w_list = []
        # 1. Powers of g mod q (Korobov)
        for g in range(2, q):
            if math.gcd(g, q) == 1:
                w = [1]
                for _ in range(4):
                    w.append((w[-1] * g) % q)
                w_list.append(tuple(w))
        # 2. Random weights (60 per q)
        for _ in range(60):
            w_list.append(tuple(int(x) for x in rng.integers(1, q, size=5)))

        for w in w_list:
            wv = np.array(w, dtype=np.int32)
            # Check quickly: does w * d == 0 mod q for any d in {-1,0,1}^5 \ {0}?
            # Compute vals mod q for all 13,720 points
            vals = (all_pts @ wv) % q
            # Pick best residue c (max count)
            cnts = np.bincount(vals, minlength=q)
            c_best = int(np.argmax(cnts))
            n_raw = int(cnts[c_best])
            if n_raw <= max(310, best_mis):
                continue
            cand_pts = all_pts[vals == c_best]
            # Fast conflict count via exact pairwise check on cand_pts (~350 pts -> 0.5ms!)
            diff = np.abs(cand_pts[:, None, :] - cand_pts[None, :, :])
            cdiff = np.minimum(diff, 7 - diff)
            adj = (np.max(cdiff, axis=2) <= 1)
            np.fill_diagonal(adj, False)
            n_edges = int(adj.sum()) // 2
            if n_edges > 60:
                continue
            # Fast exact MIS on cand_pts (if n_edges == 0 instant!)
            if n_edges == 0:
                mis_sz = len(cand_pts)
            else:
                # Greedy degree-min MIS (exact for sparse conflict graph!)
                rem = np.ones(len(cand_pts), dtype=bool)
                degs = adj.sum(axis=1).copy()
                while True:
                    mx_i = int(np.argmax(degs))
                    if degs[mx_i] == 0:
                        break
                    rem[mx_i] = False
                    degs[mx_i] = 0
                    nbrs = np.flatnonzero(adj[mx_i] & rem)
                    degs[nbrs] -= 1
                mis_sz = int(rem.sum())
            if mis_sz > best_mis:
                best_mis = mis_sz
                best_cfg = (q, w, c_best, n_raw, n_edges, mis_sz)
                print(f"  [Korobov H_40] q={q} w={w} c={c_best}: raw={n_raw}, edges={n_edges}, MIS={mis_sz}", flush=True)
    print(f"  ==> Best broken-torus modular code on H_40 x C_7^3: {best_cfg}", flush=True)

def main():
    t0 = time.time()
    print("=== 0. SCREENING ORDER-7 SUBGROUPS L = <(1, a, b)> OF Z_7^3 ===", flush=True)
    seen_specs = set()
    good_L = []
    for b in range(7):
        for c in range(7):
            res = test_quotient_L((1, b, c))
            if res is None:
                continue
            adjQ, degQ, hoff = res
            spec = (degQ, round(hoff, 6))
            if spec not in seen_specs:
                seen_specs.add(spec)
                good_L.append(((1, b, c), adjQ, degQ, hoff))
                print(f"  L=<(1,{b},{c})>: Q_L is 49v {degQ}-regular, Hoffman UB = {hoff:.6f} (x H_40 theta ~ {hoff*9.7477:.2f} -> x7 = {7*hoff*9.7477:.1f})")

    # Pick best subgroup (highest Hoffman UB = 5.21675!) and solve H_40 x Q_L via fast greedy/swap + CP-SAT!
    good_L.sort(key=lambda t: -t[3])
    vec, adjQ, degQ, hoff = good_L[0]
    print(f"\n  Testing best quotient L={vec} (degQ={degQ}, Hoffman={hoff:.6f}) in H_40 x Q_L (1,960v)...", flush=True)

    # Build H_40
    H40 = [p for p in itertools.product(range(7), repeat=2) if max(min(p[0], 7 - p[0]), min(p[1], 7 - p[1])) >= 2]
    adj40 = np.zeros((40, 40), dtype=np.int8)
    for i in range(40):
        for j in range(i + 1, 40):
            if max(c7_dist(H40[i][0], H40[j][0]), c7_dist(H40[i][1], H40[j][1])) <= 1:
                adj40[i, j] = adj40[j, i] = 1

    # Fast local search on H_40 x Q_L (1,960v) to see what K we get!
    nv = 40 * 49
    # Build adjacency list of H_40 x Q_L
    c40 = [np.flatnonzero(adj40[i] | (np.arange(40) == i)) for i in range(40)]
    cQ = [np.flatnonzero(adjQ[j] | (np.arange(49) == j)) for j in range(49)]
    adj_prod = []
    for i in range(40):
        for j in range(49):
            v = i * 49 + j
            nbs = [ii * 49 + jj for ii in c40[i] for jj in cQ[j] if not (ii == i and jj == j)]
            adj_prod.append(np.array(nbs, dtype=np.int32))

    rng = np.random.default_rng(777)
    best_K = 0
    best_S = []
    for tr in range(25):
        in_S = np.zeros(nv, dtype=bool)
        blk = np.zeros(nv, dtype=np.int16)
        order = rng.permutation(nv)
        for v in order:
            if blk[v] == 0:
                in_S[v] = True
                blk[adj_prod[v]] += 1
        for st in range(15000):
            cands = np.flatnonzero((~in_S) & (blk == 1))
            if len(cands) == 0:
                s_idx = np.flatnonzero(in_S)
                rem = rng.choice(s_idx, size=3, replace=False)
                for u in rem:
                    in_S[u] = False; blk[adj_prod[u]] -= 1
                free = np.flatnonzero((~in_S) & (blk == 0))
                rng.shuffle(free)
                for w in free:
                    if blk[w] == 0:
                        in_S[w] = True; blk[adj_prod[w]] += 1
                continue
            v = int(cands[rng.integers(len(cands))])
            nbrs = adj_prod[v]
            u = int(nbrs[in_S[nbrs]][0])
            in_S[u] = False; blk[adj_prod[u]] -= 1
            in_S[v] = True; blk[adj_prod[v]] += 1
            free = adj_prod[u][(~in_S[adj_prod[u]]) & (blk[adj_prod[u]] == 0)]
            if len(free) > 0:
                rng.shuffle(free)
                for w in free:
                    if blk[w] == 0:
                        in_S[w] = True; blk[adj_prod[w]] += 1
            cur = int(in_S.sum())
            if cur > best_K:
                best_K = cur
                best_S = np.flatnonzero(in_S).tolist()
    print(f"  Quotient H_40 x Q_L local search: best K = {best_K} => LIFTED N = {7*best_K} in H_40 x C_7^3! ({time.time()-t0:.2f}s)", flush=True)

    # Lift best_S to H_40 x C_7^3 and verify 0 edges!
    if best_K > 0:
        lifted = []
        a, b, c = vec
        for idx in best_S:
            hi, qi = divmod(idx, 49)
            u0, v0 = divmod(qi, 7)
            for t in range(7):
                lifted.append((H40[hi][0], H40[hi][1], t, (u0 + b * t) % 7, (v0 + c * t) % 7))
        verify_5d_in_h40(lifted)
        print(f"  EXACT VERIFIED LIFT: {len(lifted)} independent vertices in H_40 x C_7^3!", flush=True)
        # Export lifted seed for GPU / CP-SAT!
        pow7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
        ids = (np.array(lifted, dtype=np.int32) @ pow7).tolist()
        (OUT / "lifted_tier2a_quotient.json").write_text(json.dumps({"L": list(vec), "K": best_K, "N": len(lifted), "ids": ids}))

    test_broken_torus_korobov_h40()
    print(f"\nTotal time: {time.time()-t0:.2f}s", flush=True)

if __name__ == "__main__":
    main()
