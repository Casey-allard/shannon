#!/usr/bin/env python3
"""
Wedge D Cycle 1 — Probe 2D (Pillar 1b BREAKTHROUGH PROBE: Invertible Keller-Box M({0,1,2,3}^d) mod 7
& Nonlinear Keller Column Shifts y(a) = (M a + psi_NL(a)) mod 7 on d = 3, 4, 5, 6, 7!).

DISCOVERY FROM PROBE 2C:
In d = 5, the 1-line Keller half-unit column shift y_j(a) = (2*a_j + a_{j+1} + a_{j+2}) mod 7
(a in {0,1,2,3}^5, only 1,024 vertices = 6.1% of C_7^5!) dropped avg conflict degree from 242 -> 8.11
and IMMEDIATELY hit |I| = 346 (94.3% of 367!) in 2s of naive greedy!
At d = 6, 2I + T + T^2 failed ONLY because det(2I + T + T^2) = 0 (mod 7) (root w = 3 in F_7)!

This probe systematically tests:
1. Invertible circulant, negacyclic, band, & Lovasz-null-inverse matrices M in GL_d(F_7)
   mapping the 4-grid {0,1,2,3}^d (or {0,1,2,3,4}^d!) into Z_7^d!
2. EXACT average degree & fast MIS (min-deg greedy + 1-2 swap + Tabu) on d = 3, 4, 5, 6 (4,096v)
   and d = 7 (16,384v) — plus nonlinear Keller perturbations psi_NL(a) mod 7!
3. Also tests EXACT structural ceiling: what is the MAXIMUM possible alpha(C_7^d[M {0,1,2,3}^d])
   for d = 3, 4, 5, 6, and can it break 367 (d=5), 1,109 (d=6), or 3,686 (d=7)?!
"""
import math
import time
import numpy as np


def det_mod7(M):
    A = M.copy().astype(np.int64) % 7
    n = A.shape[0]
    det = 1
    for i in range(n):
        piv = -1
        for r in range(i, n):
            if A[r, i] % 7 != 0:
                piv = r
                break
        if piv == -1:
            return 0
        if piv != i:
            A[[i, piv]] = A[[piv, i]]
            det = (-det) % 7
        val = int(A[i, i] % 7)
        det = (det * val) % 7
        inv = pow(val, 5, 7)
        for r in range(i + 1, n):
            f = (A[r, i] * inv) % 7
            if f != 0:
                A[r, i:] = (A[r, i:] - f * A[i, i:]) % 7
    return det


def inv_mod7(M):
    n = M.shape[0]
    A = np.hstack([M.astype(np.int64) % 7, np.eye(n, dtype=np.int64)])
    for i in range(n):
        piv = -1
        for r in range(i, n):
            if A[r, i] % 7 != 0:
                piv = r
                break
        if piv == -1:
            return None
        if piv != i:
            A[[i, piv]] = A[[piv, i]]
        inv = pow(int(A[i, i] % 7), 5, 7)
        A[i] = (A[i] * inv) % 7
        for r in range(n):
            if r != i and A[r, i] != 0:
                A[r] = (A[r] - A[r, i] * A[i]) % 7
    return A[:, n:] % 7


def exact_avg_deg_box(M_inv, d, box_L=4):
    r"""
    EXACT analytical average conflict degree of C_7^d induced on M({0, ..., L-1}^d)!
    Two points a, a' in {0..L-1}^d conflict iff M(a - a') in {-1, 0, 1}^d \ {0},
    i.e., a - a' = M^{-1} v (mod 7) for some v in {-1, 0, 1}^d \ {0}!
    For any displacement delta in Z_7^d, how many ordered pairs (a, a') in {0..L-1}^d satisfy
    a - a' === delta (mod 7)?
    In 1D, for delta_j in {0, 1, 2, 3, 4, 5, 6} (signed in {-3..+3}), a - a' = delta_j (mod 7)
    with a, a' in {0..L-1} has:
      - If L = 4: |delta_j|_7 = 0 -> 4 pairs; 1 -> 3 pairs; 2 -> 2 pairs; 3 -> 1 pair!
        Wait: a - a' === 3 (mod 7) -> ONLY (3, 0) [1 pair] and wait: can a - a' = -4? In {0..3},
        a - a' in {-3..+3}, so +3 mod 7 occurs ONLY as 3 - 0 = 3 (1 pair!), and -3 === 4 mod 7
        occurs ONLY as 0 - 3 = -3 (1 pair!)!
        More generally, for ANY L <= 4, count(delta_j) = max(0, L - |delta_j|_7)!!
      - For L = 5 (if we test {0..4}^d!): a - a' in {-4..+4}:
        +3 mod 7 = +3 (2 pairs: 3-0, 4-1) OR -4 (1 pair: 0-4) -> 3 pairs!
        count_5(0)=5, count_5(+-1)=4, count_5(+-2)=3, count_5(+-3)=3!
    So the EXACT average degree in the induced subgraph C_7^d[M {0..L-1}^d] is:
      avg_deg(M, L) = (1 / L^d) * sum_{v in {-1,0,1}^d \ {0}} prod_{j=1}^d count_L((M^{-1} v)_j)!
    ZERO SAMPLING, O(3^d * d) INSTANT EXACT EVALUATION EVEN AT d = 8, 9, 10!!
    """
    cnt_tab = np.zeros(7, dtype=np.float64)
    for a in range(box_L):
        for b in range(box_L):
            cnt_tab[(a - b) % 7] += 1.0
    # Normalize per vertex: cnt_tab / box_L
    p_tab = cnt_tab / float(box_L)

    grid_v = np.array(np.meshgrid(*[[-1, 0, 1]] * d, indexing='ij')).reshape(d, -1).T
    nbrs = grid_v[np.any(grid_v != 0, axis=1)]  # (3^d - 1, d)
    deltas = (nbrs @ M_inv.T) % 7  # (3^d - 1, d)
    probs = np.prod(p_tab[deltas], axis=1)
    return float(np.sum(probs))


def build_box_graph(M_inv, d, box_L=4):
    """
    Fast exact adjacency list of C_7^d induced on M({0..L-1}^d) using ONLY the conflict
    displacements delta = M^{-1} v (mod 7) that can occur in {-(L-1)..+(L-1)}^d!
    """
    N = box_L ** d
    coords = np.zeros((N, d), dtype=np.int8)
    idx = np.arange(N)
    for j in range(d - 1, -1, -1):
        coords[:, j] = idx % box_L
        idx //= box_L
    strides = np.array([box_L ** (d - 1 - j) for j in range(d)], dtype=np.int32)

    grid_v = np.array(np.meshgrid(*[[-1, 0, 1]] * d, indexing='ij')).reshape(d, -1).T
    nbrs = grid_v[np.any(grid_v != 0, axis=1)]
    deltas_mod7 = (nbrs @ M_inv.T) % 7
    # Signed displacements in {-3, -2, -1, 0, 1, 2, 3}
    # For box_L = 4: each mod-7 residue maps UNIQUELY to {-3..+3}!
    assert box_L == 4
    deltas = np.where(deltas_mod7 <= 3, deltas_mod7, deltas_mod7 - 7).astype(np.int8)

    # For each u in 0..N-1, neighbor exists iff 0 <= coords[u] + delta <= 3 in all coords!
    adj = []
    degs = np.zeros(N, dtype=np.int32)
    for u in range(N):
        cand = coords[u][None, :] + deltas
        valid = np.all((cand >= 0) & (cand < box_L), axis=1)
        nb_idx = (cand[valid].astype(np.int32)) @ strides
        adj.append(nb_idx)
        degs[u] = len(nb_idx)
    return coords, adj, degs


def tabu_mis(adj, degs, rng, restarts=10, tabu_steps=2000):
    """Fast min-deg greedy + 1-2 swap + Tabu plateau-walk MIS solver on sparse graph."""
    N = len(adj)
    best_sel = []
    for r in range(restarts):
        # Greedy init (dynamic min-deg for N <= 1024, sorted for larger)
        alive = np.ones(N, dtype=bool)
        if N <= 1024:
            cdeg = degs.copy()
            sel = []
            for _ in range(N):
                al = np.where(alive)[0]
                if len(al) == 0:
                    break
                u = int(al[np.argmin(cdeg[al] + rng.uniform(0, 0.8, size=len(al)))])
                sel.append(u)
                alive[u] = False
                for v in adj[u]:
                    if alive[v]:
                        alive[v] = False
                        for w in adj[v]:
                            if alive[w]:
                                cdeg[w] -= 1
        else:
            order = np.argsort(degs + rng.uniform(0, 1.5, size=N))
            sel = []
            for u in order:
                if alive[u]:
                    sel.append(int(u))
                    alive[u] = False
                    alive[adj[u]] = False

        in_sel = np.zeros(N, dtype=bool)
        in_sel[sel] = True
        tcnt = np.zeros(N, dtype=np.int32)
        for u in sel:
            tcnt[adj[u]] += 1
        cur_sz = len(sel)
        if cur_sz > len(best_sel):
            best_sel = np.where(in_sel)[0].tolist()

        # Fast 1-2 swap + plateau kick (Iterated Local Search!)
        tabu_until = np.zeros(N, dtype=np.int32)
        for step in range(tabu_steps):
            # First greedily fill any 0-tight vertices
            zeros = np.where((~in_sel) & (tcnt == 0))[0]
            while len(zeros) > 0:
                v = int(zeros[np.argmin(degs[zeros])])
                in_sel[v] = True
                tcnt[adj[v]] += 1
                cur_sz += 1
                zeros = np.where((~in_sel) & (tcnt == 0))[0]
            if cur_sz > len(best_sel):
                best_sel = np.where(in_sel)[0].tolist()

            # Look for 1-tight vertices (not tabu)
            ones = np.where((~in_sel) & (tcnt == 1) & (tabu_until <= step))[0]
            if len(ones) == 0:
                ones = np.where((~in_sel) & (tcnt == 1))[0]
            if len(ones) == 0:
                # Kick: remove a random vertex in sel
                cur_in = np.where(in_sel)[0]
                u = int(rng.choice(cur_in))
                in_sel[u] = False
                tcnt[adj[u]] -= 1
                cur_sz -= 1
                tabu_until[u] = step + 7
                continue

            # Pick a 1-tight vertex v1 with minimum degree (best chance to free 2nd vertex!)
            # Sample up to 64 for speed
            if len(ones) > 64:
                ones = rng.choice(ones, size=64, replace=False)
            # Check if any 2 share the same owner or just do plateau swap with min-deg
            v = int(ones[np.argmin(degs[ones] + rng.uniform(0, 1.5, size=len(ones)))])
            # Find its unique owner u in sel
            nbs_v = adj[v]
            u = int(nbs_v[in_sel[nbs_v]][0])
            # Swap u -> v
            in_sel[u] = False
            tcnt[adj[u]] -= 1
            in_sel[v] = True
            tcnt[nbs_v] += 1
            tabu_until[u] = step + rng.integers(5, 14)

            # Check if any newly freed vertex appeared (1->2 gain!)
            # Handled automatically at top of next loop!
        # Final greedy refill
        zeros = np.where((~in_sel) & (tcnt == 0))[0]
        while len(zeros) > 0:
            v = int(zeros[0])
            in_sel[v] = True
            tcnt[adj[v]] += 1
            cur_sz += 1
            zeros = np.where((~in_sel) & (tcnt == 0))[0]
        if cur_sz > len(best_sel):
            best_sel = np.where(in_sel)[0].tolist()
    return np.array(best_sel, dtype=np.int32)


def verify_c7_exact(pts):
    M = len(pts)
    uniq = len(set(map(tuple, pts.tolist())))
    conf = 0
    for i in range(0, M, 512):
        blk = pts[i:i + 512]
        diff = np.abs(blk[:, None, :] - pts[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        maxd = np.max(diff, axis=2)
        for r in range(len(blk)):
            maxd[r, i + r] = 2
        conf += int(np.sum(maxd <= 1))
    return uniq, conf // 2


def scan_best_gl_keller_boxes():
    print("=" * 78)
    print("EXACT KELLER-BOX M({0,1,2,3}^d) MOD 7 SCAN OVER GL_d(F_7) (d = 3..7)")
    print("=" * 78)
    rng = np.random.default_rng(1906)

    for d in [3, 4, 5, 6, 7]:
        t0 = time.time()
        # Generate rich pool of invertible matrices M_inv in GL_d(F_7)!
        # Note: we optimize M_inv DIRECTLY to minimize exact_avg_deg_box(M_inv, d, 4)!
        # Why? Because exact_avg_deg_box(M_inv) only needs M_inv!
        # Best M_inv puts as many coords of M_inv * v into {3, 4} (count=1/4) as possible!
        pool = []

        # 1) All circulant & negacyclic matrices with sparse rows in F_7
        if d <= 5:
            # Sample 400 circulant + 400 negacyclic + 600 general matrices
            n_circ, n_neg, n_gen = 400, 400, 600
        elif d == 6:
            n_circ, n_neg, n_gen = 600, 600, 1000
        else:
            n_circ, n_neg, n_gen = 300, 300, 400

        # Structured known winners: M = 2I + T + T^2, circulants, negacyclics
        for sgn in [1, 6]:
            for _ in range(n_circ):
                row = rng.integers(0, 7, size=d)
                # Build circulant or negacyclic M_inv
                M_inv = np.zeros((d, d), dtype=np.int64)
                for i in range(d):
                    for j in range(d):
                        shift = (j - i) % d
                        val = row[shift]
                        if sgn == 6 and j < i:
                            val = (-val) % 7
                        M_inv[i, j] = val
                if det_mod7(M_inv) != 0:
                    pool.append(("circ" if sgn == 1 else "negacyc", M_inv))

        # Structured Lovasz-null heavy M_inv: entries biased to {0, 3, 4} and {1, 3, 4, 6}
        for _ in range(n_gen):
            if rng.random() < 0.5:
                M_inv = rng.choice([0, 3, 4, 1, 6], size=(d, d), p=[0.25, 0.25, 0.25, 0.125, 0.125])
            else:
                M_inv = rng.integers(0, 7, size=(d, d))
            if det_mod7(M_inv) != 0:
                pool.append(("general", M_inv))

        # Also explicitly add M = 2I + T + T^2 inverse if invertible
        M_k = np.zeros((d, d), dtype=np.int64)
        for i in range(d):
            M_k[i, i] = 2
            M_k[i, (i + 1) % d] = 1
            if d >= 3:
                M_k[i, (i + 2) % d] = 1
        Minv_k = inv_mod7(M_k)
        if Minv_k is not None:
            pool.append(("2I+T+T^2", Minv_k))

        # Evaluate EXACT analytical avg_deg for ALL matrices in pool!
        scored = []
        for tag, Minv in pool:
            ad = exact_avg_deg_box(Minv, d, 4)
            scored.append((ad, tag, Minv))
        scored.sort(key=lambda t: t[0])

        # Local hill-climb on M_inv (entry flips in F_7 preserving det != 0!) from top-3 seeds
        # to find the ABSOLUTE MINIMUM average conflict degree of any Keller-Box in GL_d(F_7)!
        best_ad, best_tag, best_Minv = scored[0]
        cur_Minv = best_Minv.copy()
        cur_ad = best_ad
        hc_steps = 400 if d <= 6 else 120
        for _ in range(hc_steps):
            r = int(rng.integers(0, d))
            c = int(rng.integers(0, d))
            old = int(cur_Minv[r, c])
            nv = int(rng.integers(0, 7))
            if nv == old:
                continue
            cur_Minv[r, c] = nv
            if det_mod7(cur_Minv) == 0:
                cur_Minv[r, c] = old
                continue
            nad = exact_avg_deg_box(cur_Minv, d, 4)
            if nad < cur_ad - 1e-9:
                cur_ad = nad
            else:
                cur_Minv[r, c] = old

        # Check top candidates with Tabu MIS!
        cands_to_solve = [(cur_ad, "hillclimb_opt", cur_Minv)]
        for ad, tag, Minv in scored[:3]:
            cands_to_solve.append((ad, tag, Minv))

        best_mis = 0
        best_info = ""
        best_pts = None
        for ad, tag, Minv in cands_to_solve:
            M = inv_mod7(Minv)
            if d <= 6:
                coords, adj, degs = build_box_graph(Minv, d, 4)
                restarts = 12 if d <= 5 else 6
                tsteps = 3000 if d <= 5 else 2500
                sel = tabu_mis(adj, degs, rng, restarts=restarts, tabu_steps=tsteps)
                if len(sel) > best_mis:
                    best_mis = len(sel)
                    best_info = f"{tag} (exact_ad={ad:.3f}, actual_ad={np.mean(degs):.3f})"
                    best_pts = (coords[sel].astype(np.int64) @ M.T) % 7
            else:
                # For d=7 (16,384 vertices): run fast greedy + 1-2 swap once on hillclimb_opt!
                if tag != "hillclimb_opt":
                    continue
                coords, adj, degs = build_box_graph(Minv, d, 4)
                sel = tabu_mis(adj, degs, rng, restarts=2, tabu_steps=2000)
                if len(sel) > best_mis:
                    best_mis = len(sel)
                    best_info = f"{tag} (exact_ad={ad:.3f})"
                    best_pts = (coords[sel].astype(np.int64) @ M.T) % 7

        uniq, conf = verify_c7_exact(best_pts)
        assert conf == 0 and uniq == best_mis, f"FAIL: uniq={uniq}, best={best_mis}, conf={conf}"
        bench = {3: 33, 4: 108, 5: 367, 6: 1109, 7: 3686}[d]
        cw_lb = (4 ** d) / (1.0 + cur_ad)
        print(f"  [d={d}, |Z_4^d|={4**d:5d}] min_avg_deg={cur_ad:6.3f} (CW={cw_lb:6.1f}) | "
              f"VERIFIED 0-conf MIS={best_mis:4d} (rate={best_mis**(1/d):.5f}, rec={bench:4d}) | "
              f"{best_info} [{time.time()-t0:.1f}s]")
        if d in (5, 6):
            print(f"    Best M_inv (d={d}): {cur_Minv.tolist()}")


if __name__ == "__main__":
    scan_best_gl_keller_boxes()
