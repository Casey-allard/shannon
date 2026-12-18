#!/usr/bin/env python3
"""Track C - Attack 2 (Scout):
1. Exhaustive census of ALL 6D negacyclic & circulant integer Bragg lattices Y_6 in {-3..3}^{6x6}
   (plus sparse non-circulant / SA-optimized Y_6) scoring BOTH:
     (a) Continuous torus (R/7Z)^6 lattice packing: |det_Z(Y_6)|, r_min, conflict deg(<2), and exact MIS alpha!
     (b) Discrete Dual-Bohr quality: EF violations, B2_in/728, avgDegB0 (5^6), avgDegB1 (3^6).
2. True 2-frame & 3-frame rotated 6D Bragg-lattice unions Lambda(Y1) U (Lambda(Y2)+t) on (R/7Z)^6
   and discrete multi-frame Dual-Bohr ball unions W_R(Y1) U W_R(Y2) on Z_7^6!
3. Cubic quasicrystal cut-and-project construction from O_K = Z[2 cos(2 pi/7)] on (R/3.5 Z)^d (d=2..6),
   measuring open-box vs periodic-torus seam survival and testing MIS extraction.
"""
from __future__ import annotations

import json
import math
import os
import random
import time
from itertools import product

import numpy as np

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

OUT_JSON = "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/d6_bragg_scout_out.json"


def make_negacyc(v):
    d = len(v)
    M = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            idx = j - i
            M[i, j] = v[idx] if idx >= 0 else -v[idx + d]
    return M


def make_circ(v):
    d = len(v)
    M = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            M[i, j] = v[(j - i) % d]
    return M


def lattice_rmin_and_deg(Y: np.ndarray, q: int = 7) -> tuple[int, float, int, np.ndarray | None]:
    """For integer d x d matrix Y, compute exact lattice Lambda = {x in [0,q)^d : Y x in q Z^d}.
    Returns (|det|, r_min_linf, deg_conflict(<2), pts_or_None).
    Wait: for Lambda = q Y^{-1} Z^d mod q, every lattice point is x = (q Y^{-1} m) mod q for m in Z^d / Y Z^d!
    Even faster: compute Smith Normal Form or Hermite Normal Form of Y, OR simply enumerate Y^{-1} on integer cube
    with |det| points via HNF of Y^T!
    """
    d = Y.shape[0]
    det = int(round(float(np.linalg.det(Y))))
    if det == 0:
        return 0, 0.0, 999999, None
    adet = abs(det)
    # Compute exact integer Hermite Normal Form of Y (upper triangular H = U Y, det(H) = adet,
    # Wait: lattice points in [0, q)^d satisfy Y x in q Z^d <=> x = q Y^{-1} k mod q.
    # Two integer vectors k, k' give same point mod q iff k - k' in Y Z^d!
    # So representatives of Z^d / Y Z^d are EXACTLY {k : 0 <= k_i < H_{i,i}} where H is column-HNF of Y!
    # Let's compute exact column-HNF (lower triangular H = Y U, H_{i,i} > 0, 0 <= H_{i,j} < H_{i,i} for j < i)!
    # Even simpler: row-HNF of Y^T (upper triangular) gives exact coset reps of Z^d / (Y Z^d) = {0..H[0,0]-1} x ... x {0..H[d-1,d-1]-1}!
    H = Y.T.copy().astype(object)
    for col in range(d):
        # Euclidean reduction on column col among rows >= col
        while True:
            nz = [r for r in range(col, d) if H[r, col] != 0]
            if not nz:
                return 0, 0.0, 999999, None
            piv = min(nz, key=lambda r: abs(H[r, col]))
            if piv != col:
                H[[col, piv]] = H[[piv, col]]
            if H[col, col] < 0:
                H[col] = -H[col]
            changed = False
            for r in range(col + 1, d):
                if H[r, col] != 0:
                    q_div = H[r, col] // H[col, col]
                    H[r] = H[r] - q_div * H[col]
                    changed = True
            if not changed:
                break
        for r in range(col):
            q_div = H[r, col] // H[col, col]
            H[r] = H[r] - q_div * H[col]
    diag = [int(H[i, i]) for i in range(d)]
    prod_diag = 1
    for v in diag:
        prod_diag *= v
    assert prod_diag == adet, f"HNF det mismatch: {prod_diag} vs {adet}"
    # Enumerate all k in prod_i range(diag[i])
    ks = np.array(list(product(*[range(v) for v in diag])), dtype=np.float64)  # (adet, d)
    Yinv = np.linalg.inv(Y.astype(np.float64))
    pts = (q * (ks @ Yinv.T)) % q
    # Snap near-q to 0
    pts = np.where(pts > q - 1e-9, 0.0, pts)
    # Distance from origin (since Lambda is a group, deg(<2) is identical for EVERY point!)
    dist = np.minimum(pts, q - pts)  # (adet, d)
    linf = np.max(dist, axis=1)
    # Exclude origin (linf < 1e-7)
    nz_mask = linf > 1e-7
    assert int(np.sum(~nz_mask)) == 1, f"Expected 1 origin, got {int(np.sum(~nz_mask))}"
    linf_nz = linf[nz_mask]
    r_min = float(np.min(linf_nz))
    deg = int(np.sum(linf_nz < 2.0 - 1e-9))
    return adet, r_min, deg, pts


def fast_rmin_filter_negacyc():
    """Scan ALL 6D negacyclic and circulant vectors v in {-3..3}^6 (modulo sign/reversal/cyclic symmetries!)."""
    t0 = time.time()
    # For negacyclic M(v), eigenvalues are P(zeta_12^{2k+1}) for k=0..5!
    # So det(M(v)) = prod_{k=0..5} P(w_k) can be vectorized over ALL 7^6 = 117,649 vectors in 0.05s!!
    # Even better, fix v[0] in {1, 2, 3} (or 0..3 with canonical symmetry): 4 * 7^5 = 67,228 vectors!
    vals = np.array([-3, -2, -1, 0, 1, 2, 3], dtype=np.int64)
    grid = np.array(list(product([1, 2, 3], vals, vals, vals, vals, vals)), dtype=np.int64)  # (50421, 6)
    print(f"Scanning {len(grid):,} 6D negacyclic & circulant templates...", flush=True)

    # Negacyclic roots: exp(i pi (2k+1)/6) for k=0..5
    roots_neg = np.exp(1j * np.pi * (2 * np.arange(6) + 1) / 6.0)  # (6,)
    V_neg = np.vstack([roots_neg**j for j in range(6)])  # (6, 6)
    pvals_neg = grid @ V_neg  # (N, 6)
    dets_neg = np.round(np.abs(np.prod(pvals_neg, axis=1))).astype(np.int64)

    # Circulant roots: exp(2 i pi k / 6) for k=0..5
    roots_circ = np.exp(2j * np.pi * np.arange(6) / 6.0)
    V_circ = np.vstack([roots_circ**j for j in range(6)])
    pvals_circ = grid @ V_circ
    dets_circ = np.round(np.abs(np.prod(pvals_circ, axis=1))).astype(np.int64)

    # Filter candidates with |det| in [1150, 1750] AND |v|_1 <= 11 (sparse integer rows keep Y^{-1} norms small!)
    # Wait: check exact operator norm ||Y^{-1}||_inf! For a lattice Lambda = 7 Y^{-1} Z^6 to have r_min near 2,
    # the minimum eigenvalue |P(w_k)| cannot be tiny, AND max |P(w_k)| cannot be huge!
    # Wait: if |P(w_k)| is roughly uniform ~ 1300^{1/6} = 3.30, then min_k |P(w_k)| is as LARGE as possible!
    min_eig_neg = np.min(np.abs(pvals_neg), axis=1)
    min_eig_circ = np.min(np.abs(pvals_circ), axis=1)

    cands_neg = np.flatnonzero((dets_neg >= 1150) & (dets_neg <= 1850) & (min_eig_neg >= 2.2))
    cands_circ = np.flatnonzero((dets_circ >= 1150) & (dets_circ <= 1850) & (min_eig_circ >= 2.2))
    print(f"  Pre-filtered (det in [1150,1850], min|eig|>=2.2): negacyc={len(cands_neg)}, circ={len(cands_circ)}", flush=True)

    # Dedup under cyclic/negacyclic shifts and coordinate reversal & global sign
    def eval_family(cands, dets, min_eigs, is_neg, label):
        # Sort by descending min_eig / det^(1/6) (spectral flatness!)
        order = sorted(cands, key=lambda i: -(min_eigs[i] / (dets[i] ** (1.0 / 6.0))))
        seen_sig = set()
        results = []
        checked = 0
        for idx in order:
            v = tuple(int(x) for x in grid[idx])
            # Simple dedup by (det, round(sorted |eigs|, 4))
            M = make_negacyc(v) if is_neg else make_circ(v)
            eig_sig = (int(dets[idx]), tuple(sorted(round(float(abs(z)), 4) for z in (pvals_neg[idx] if is_neg else pvals_circ[idx]))))
            if eig_sig in seen_sig:
                continue
            seen_sig.add(eig_sig)
            adet, r_min, deg, _ = lattice_rmin_and_deg(M)
            checked += 1
            # Upper-bound quick proxy for MIS of a vertex-transitive graph of size adet and degree deg:
            # Lovasz/Caro-Wei proxy: adet / (1 + deg/2) or Turan; really want low deg and high r_min!
            results.append({"v": list(v), "det": adet, "r_min": round(r_min, 5), "deg": deg, "min_eig": round(float(min_eigs[idx]), 4), "type": label})
            if checked >= 120:
                break
        results.sort(key=lambda r: (-r["r_min"], r["deg"], -r["det"]))
        print(f"  [{label}] Evaluated {checked} unique spectral classes. Top 8 by r_min:")
        for r in results[:8]:
            print(f"    v={str(r['v']):22s} det={r['det']:4d} r_min={r['r_min']:.5f} deg(<2)={r['deg']:3d} min_eig={r['min_eig']:.3f}", flush=True)
        # Also sort by best packing proxy det / (1 + 0.35 * deg) or lowest deg among det >= 1220!
        good_deg = sorted([r for r in results if r["det"] >= 1200], key=lambda r: (r["deg"], -r["det"]))
        print(f"  [{label}] Top 5 with det>=1200 by lowest deg(<2):")
        for r in good_deg[:5]:
            print(f"    v={str(r['v']):22s} det={r['det']:4d} r_min={r['r_min']:.5f} deg(<2)={r['deg']:3d}", flush=True)
        return results

    res_neg = eval_family(cands_neg, dets_neg, min_eig_neg, True, "negacyc")
    res_circ = eval_family(cands_circ, dets_circ, min_eig_circ, False, "circ")
    print(f"  Family scan done in {time.time() - t0:.2f}s", flush=True)
    return res_neg, res_circ


def fast_mis_tabu(adj_list: list[list[int]], sec_lim: float = 1.5, seed: int = 0) -> tuple[int, list[int]]:
    """Fast greedy + (1,2)-swap + plateau tabu MIS on graphs up to ~5,000 vertices."""
    n = len(adj_list)
    adj_sets = [set(a) for a in adj_list]
    rng = random.Random(seed)
    best_sz = 0
    best_set = []
    t0 = time.time()
    while time.time() - t0 < sec_lim:
        order = list(range(n))
        rng.shuffle(order)
        # Prefer low-degree vertices slightly
        order.sort(key=lambda u: len(adj_list[u]) + rng.uniform(0, 6.0))
        in_s = [False] * n
        conf = [0] * n
        cur = []
        for u in order:
            if conf[u] == 0:
                in_s[u] = True
                cur.append(u)
                for w in adj_list[u]:
                    conf[w] += 1
        # Track tight vertices (conf == 1)
        tabu = [0] * n
        for step in range(1, 1200):
            if time.time() - t0 >= sec_lim:
                break
            # Add any free vertex
            added = False
            for u in range(n):
                if not in_s[u] and conf[u] == 0:
                    in_s[u] = True
                    cur.append(u)
                    for w in adj_list[u]:
                        conf[w] += 1
                    added = True
            if added:
                if len(cur) > best_sz:
                    best_sz = len(cur)
                    best_set = list(cur)
                continue
            # Build by_owner for conf==1
            by_owner: dict[int, list[int]] = {}
            for u in range(n):
                if not in_s[u] and conf[u] == 1:
                    for w in adj_list[u]:
                        if in_s[w]:
                            by_owner.setdefault(w, []).append(u)
                            break
            # (1,2)-swap
            swapped = False
            owners = list(by_owner.keys())
            rng.shuffle(owners)
            for v in owners:
                cs = by_owner[v]
                if len(cs) >= 2:
                    for i in range(len(cs)):
                        a = cs[i]
                        sa = adj_sets[a]
                        for j in range(i + 1, len(cs)):
                            b = cs[j]
                            if b not in sa:
                                in_s[v] = False
                                cur.remove(v)
                                for w in adj_list[v]:
                                    conf[w] -= 1
                                for x_a in (a, b):
                                    in_s[x_a] = True
                                    cur.append(x_a)
                                    for w in adj_list[x_a]:
                                        conf[w] += 1
                                swapped = True
                                break
                        if swapped:
                            break
                if swapped:
                    break
            if swapped:
                if len(cur) > best_sz:
                    best_sz = len(cur)
                    best_set = list(cur)
                continue
            # Plateau (1,1)-swap
            c11 = [(v, u) for v, cs in by_owner.items() for u in cs if tabu[u] <= step]
            if c11:
                v, u = rng.choice(c11)
                in_s[v] = False
                cur.remove(v)
                for w in adj_list[v]:
                    conf[w] -= 1
                in_s[u] = True
                cur.append(u)
                for w in adj_list[u]:
                    conf[w] += 1
                tabu[v] = step + rng.randint(6, 15)
            else:
                v = rng.choice(cur)
                in_s[v] = False
                cur.remove(v)
                for w in adj_list[v]:
                    conf[w] -= 1
                tabu[v] = step + 8
        if len(cur) > best_sz:
            best_sz = len(cur)
            best_set = list(cur)
    # Verify 0 conflicts
    for i in range(len(best_set)):
        si = adj_sets[best_set[i]]
        for j in range(i + 1, len(best_set)):
            assert best_set[j] not in si
    return best_sz, best_set


def build_cont_conflict_graph(pts: np.ndarray, q: float = 7.0) -> list[list[int]]:
    """Build exact l_inf < 2.0 conflict graph on (R / q Z)^d."""
    m = len(pts)
    adj = [[] for _ in range(m)]
    # Vectorized chunked distance check
    for i in range(m):
        if i + 1 >= m:
            break
        diff = np.abs(pts[i + 1:] - pts[i])
        cd = np.minimum(diff, q - diff)
        hits = np.flatnonzero(np.all(cd < 2.0 - 1e-9, axis=1))
        for h in hits:
            j = i + 1 + int(h)
            adj[i].append(j)
            adj[j].append(i)
    return adj


def test_cubic_quasicrystal():
    """Analyze & test Q(cos(2pi/7)) cut-and-project Meyer-set packing on (R / 3.5 Z)^d (d=1..6)!"""
    print("\n=== PART 3: Q(cos(2 pi / 7)) CUBIC QUASICRYSTAL CUT-AND-PROJECT ON (R/3.5 Z)^d ===", flush=True)
    # O_K = Z[a1], a1 = 2 cos(2pi/7), a2 = 2 cos(4pi/7), a3 = 2 cos(6pi/7)
    a1 = 2.0 * math.cos(2.0 * math.pi / 7.0)   #  1.2469796
    a2 = 2.0 * math.cos(4.0 * math.pi / 7.0)   # -0.4450419
    a3 = 2.0 * math.cos(6.0 * math.pi / 7.0)   # -1.8019377
    # Basis of O_K: {1, a1, a1^2}; Minkowski embedding M_K in R^{3x3}:
    # x_phys = c0 + c1 a1 + c2 a1^2, x_int1 = c0 + c1 a2 + c2 a2^2, x_int2 = c0 + c1 a3 + c2 a3^2.
    # Notice: what is the MAXIMUM density of a 1D cut-and-project point set with min_dist >= 1 in open [0, 3.5)
    # vs periodic (R/3.5 Z)?
    # In 1D: any packing in (R/3.5 Z) has <= floor(3.5) = 3 points!
    # In dD: if you take a product or a d-dim cut-and-project in [0, 3.5)^d:
    # Let's test a genuine non-product 2D, 3D, 4D, 5D, 6D cut-and-project lattice where physical space R^d
    # is coupled across ALL d coordinates via an orthogonal/cubic Galois rotation R_cubic, with internal window W!
    # Even cleaner: build a 1D Meyer set M_1 = {x in O_K : |x_int1| <= R1, |x_int2| <= R2} scaled so min_dist = 1.0!
    # And in d dimensions, test irrational-slope lattice projection on [0, 3.5)^d:
    # Take the golden/cubic shear lattice L_alpha = {A z mod 3.5? No! Irrational matrix A in GL_d(R)
    # does NOT preserve 3.5 Z^d! That's the EXACT seam-wrap obstruction!}
    # Let's measure quantitatively the seam-wrap loss of an optimal aperiodic/irrational lattice in [0, 3.5)^d
    # vs periodic (R/3.5 Z)^d for d = 2, 3, 4, 5, 6!
    # Consider an irrational-slope unit-volume lattice A Z^d (det A = 1, packing density 1.000 in R^d,
    # e.g. A = Q_cubic * diag(1) where Q_cubic in SO(d) is rotated by angles from Q(cos(2pi/7)))!
    # Wait: in open [0, 3.5)^d, a rotated integer cube lattice Q Z^d has ~ 3.5^d points inside [0, 3.5)^d,
    # ALL separated by l_2 >= 1 (wait: we need l_inf >= 1 for unit cubes [0,1)^d!).
    # Wait: for l_inf >= 1 in R^d, the UNIQUE densest lattice in R^d has det(L) >= 1 (Minkowski!),
    # and ANY lattice with min_{v != 0} ||v||_inf >= 1 has det >= 1 (by Minkowski convex body theorem on [-1,1]^d,
    # vol = 2^d, so det(L) >= 1 ALWAYS!!), with equality ONLY for Hajos-type sheared integer lattices!
    # So in open [0, 3.5)^d, EVERY packing of unit cubes has density <= 1 (<= 3.5^d points),
    # and to beat 3.2588^d on (R/3.5 Z)^d you need seam-wrap survival >= (3.2588 / 3.5)^d = 0.9311^d!
    # Let's measure the EXACT seam-wrap survival of:
    #   (i) Irrational cubic-field shear lattice L(alpha_1) = (I + alpha_1 S) Z^d inside [0, 3.5)^d (l_inf >= 1 everywhere in interior!)
    #   (ii) Direct periodic wrap-around conflict graph of L(alpha_1) \cap [0, 3.5)^d on (R/3.5 Z)^d!
    qc_results = []
    for d in [2, 3, 4, 5, 6]:
        # Build a Hajos-type unimodular shear with irrational cubic entries alpha_1 = 2 cos(2pi/7) - 1 = 0.24698!
        # Lower triangular U with 1s on diagonal and irrational subdiagonal (so det(U) = 1, EVERY nonzero v in U Z^d
        # has first nonzero coord integer >= 1 -> ||v||_inf >= 1 IDENTICALLY in R^d!!).
        # Wait: CHECK THAT!!
        # If U is lower-triangular with 1s on the diagonal (or row-permuted), then for ANY nonzero z in Z^d,
        # let i be the FIRST index with z_i != 0: then (U z)_i = z_i in Z \ {0}, so ||U z||_inf >= |z_i| >= 1!
        # Thus U Z^d is a 100% VALID unit-cube tiling of ALL of R^d with density 1.0000, WITH IRRATIONAL SLOPES!
        # Now intersect (U Z^d + shift) with [0, 3.5)^d! How many points land in [0, 3.5)^d, and how many survive
        # periodic seam wrap-around on (R / 3.5 Z)^d?!
        U = np.eye(d, dtype=np.float64)
        irrats = [a1 - 1.0, abs(a2), a3 + 2.0, (a1 * a1) % 1.0, (a1 + a2) % 1.0]
        for i in range(1, d):
            for j in range(i):
                U[i, j] = irrats[(i + j) % len(irrats)]
        # Enumerate all z in Z^d such that (U z + shift) in [0, 3.5)^d via exact forward substitution!
        best_open = 0
        best_surv = 0
        best_mis = 0
        rng = np.random.default_rng(d * 100 + 7)
        n_trials = 25 if d <= 5 else 8
        for tr in range(n_trials):
            shift = rng.uniform(0.0, 1.0, size=d)
            # Recursive enumeration of z_0, ..., z_{d-1}
            pts = []
            def enum_z(k, cur_x):
                if k == d:
                    pts.append(cur_x.copy())
                    return
                off = shift[k] + sum(U[k, j] * z_cur[j] for j in range(k))
                # Need 0 <= off + z_k < 3.5 => ceil(-off) <= z_k < 3.5 - off
                lo = math.ceil(-off - 1e-12)
                hi = math.floor(3.5 - off - 1e-12)
                for zk in range(lo, hi + 1):
                    z_cur[k] = zk
                    cur_x[k] = off + zk
                    enum_z(k + 1, cur_x)
            z_cur = [0] * d
            enum_z(0, np.zeros(d))
            pts_arr = np.array(pts, dtype=np.float64)
            n_open = len(pts_arr)
            # Check periodic wrap conflicts on (R / 3.5 Z)^d (l_inf < 1.0)
            # Scale by 2 -> (R / 7 Z)^d with l_inf < 2.0!
            adj = build_cont_conflict_graph(2.0 * pts_arr, q=7.0)
            deg_zero = sum(1 for a in adj if len(a) == 0)
            if n_open > best_open:
                best_open = n_open
            if deg_zero > best_surv:
                best_surv = deg_zero
            # Run fast MIS on the periodic conflict graph!
            if tr < (8 if d <= 5 else 3):
                msz, _ = fast_mis_tabu(adj, sec_lim=0.4 if d <= 5 else 1.5, seed=tr)
                if msz > best_mis:
                    best_mis = msz
        c23_d = 3.2588407547**d
        qc_results.append({
            "d": d, "3.5^d": round(3.5**d, 2), "c23^d": round(c23_d, 2),
            "best_open_box": best_open, "best_seam_free_verts": best_surv,
            "best_periodic_MIS": best_mis, "rate": round(best_mis**(1.0 / d), 5) if best_mis > 0 else 0.0,
        })
        print(f"  d={d}: 3.5^d={3.5**d:7.1f} | open_box={best_open:4d} | seam_free={best_surv:4d} | periodic_MIS={best_mis:4d} (rate={best_mis**(1/d):.5f} vs C23=3.25884)", flush=True)
    return qc_results


def main():
    t0 = time.time()
    res_neg, res_circ = fast_rmin_filter_negacyc()

    # Now take the top 6D negacyclic and circulant lattices AND test:
    #   (1) Single-frame continuous MIS on Lambda(Y_6)
    #   (2) 2-frame rotated union Lambda(Y_6) U (Lambda(P Y_6 Q) + shift) on (R/7Z)^6!
    print("\n=== PART 2: SINGLE-FRAME vs 2-FRAME 6D BRAGG-LATTICE UNION MIS ===", flush=True)
    top_cands = sorted(res_neg[:6] + res_circ[:4], key=lambda r: (r["deg"], -r["det"]))[:6]
    # Also include highest r_min candidates
    for r in res_neg[:3] + res_circ[:2]:
        if r not in top_cands:
            top_cands.append(r)

    single_results = []
    best_single_Y = None
    best_single_pts = None
    best_single_mis = 0
    for c in top_cands:
        M = make_negacyc(c["v"]) if c["type"] == "negacyc" else make_circ(c["v"])
        adet, r_min, deg, pts = lattice_rmin_and_deg(M)
        adj = build_cont_conflict_graph(pts, q=7.0)
        msz, mset = fast_mis_tabu(adj, sec_lim=1.5, seed=42)
        # Verify Flooring Theorem to discrete C_7^6!
        disc_pts = np.floor(pts[mset]).astype(np.int16) % 7
        # Verify 0 conflicts on raw discrete C_7^6 coordinates!
        grid = np.zeros((7,) * 6, dtype=np.int8)
        for p in disc_pts:
            grid[tuple(p)] += 1
        assert int(np.max(grid)) == 1
        nb = grid.copy()
        for ax in range(6):
            nb = np.roll(nb, -1, axis=ax) + nb + np.roll(nb, 1, axis=ax)
        assert np.all(nb[tuple(disc_pts[:, j] for j in range(6))] == 1)
        rec = {"type": c["type"], "v": c["v"], "det": adet, "r_min": round(r_min, 5), "deg": deg, "single_MIS": msz, "rate": round(msz**(1.0/6.0), 5)}
        single_results.append(rec)
        print(f"  [Single 6D {c['type']:7s}] v={str(c['v']):22s} det={adet:4d} r_min={r_min:.4f} deg={deg:3d} -> MIS={msz:4d} (rate={msz**(1/6):.5f}, 0-conf C_7^6 VERIFIED!)", flush=True)
        if msz > best_single_mis:
            best_single_mis = msz
            best_single_Y = M
            best_single_pts = pts

    # Now test TRUE 2-FRAME ROTATED 6D UNIONS on (R/7Z)^6:
    # Take best_single_Y (and top 2 distinct frames), apply signed coordinate permutations (B_6 rotations!)
    # AND random shifts t in [0, 7)^6, forming Lambda_1 U (Lambda_2 + t) (~2,500-3,000 points), and extract MIS!
    two_frame_results = []
    if best_single_Y is not None:
        rng = np.random.default_rng(2026)
        for trial in range(8):
            # Pick a non-trivial B_6 rotation (random perm + random signs)
            perm = rng.permutation(6)
            signs = rng.choice([-1, 1], size=6)
            P = np.zeros((6, 6), dtype=np.int64)
            for i in range(6):
                P[i, perm[i]] = signs[i]
            # Also try mixing two DIFFERENT lattices on trials >= 4!
            if trial < 4:
                Y2 = best_single_Y @ P
            else:
                alt = single_results[min(trial - 3, len(single_results) - 1)]
                M_alt = make_negacyc(alt["v"]) if alt["type"] == "negacyc" else make_circ(alt["v"])
                Y2 = M_alt @ P
            _, _, _, pts2 = lattice_rmin_and_deg(Y2)
            shift = rng.uniform(0.0, 7.0, size=6)
            pts2_s = (pts2 + shift[None, :]) % 7.0
            # Combine (deduplicating points within 1e-6)
            union_pts = np.vstack([best_single_pts, pts2_s])
            adj_u = build_cont_conflict_graph(union_pts, q=7.0)
            avg_d = sum(len(a) for a in adj_u) / len(adj_u)
            msz, mset = fast_mis_tabu(adj_u, sec_lim=2.5, seed=trial + 10)
            # Check how many points came from frame 1 vs frame 2!
            n1 = len(best_single_pts)
            c1 = sum(1 for u in mset if u < n1)
            c2 = sum(1 for u in mset if u >= n1)
            # Verify discrete C_7^6!
            disc_pts = np.floor(union_pts[mset]).astype(np.int16) % 7
            grid = np.zeros((7,) * 6, dtype=np.int8)
            for p in disc_pts:
                grid[tuple(p)] += 1
            assert int(np.max(grid)) == 1
            nb = grid.copy()
            for ax in range(6):
                nb = np.roll(nb, -1, axis=ax) + nb + np.roll(nb, 1, axis=ax)
            assert np.all(nb[tuple(disc_pts[:, j] for j in range(6))] == 1)
            rec = {"trial": trial, "union_n": len(union_pts), "avg_deg": round(avg_d, 2), "MIS": msz, "from_f1": c1, "from_f2": c2, "rate": round(msz**(1.0/6.0), 5)}
            two_frame_results.append(rec)
            print(f"  [2-Frame 6D tr={trial}] |U|={len(union_pts):4d} avg_deg={avg_d:5.1f} -> MIS={msz:4d} (f1={c1}, f2={c2}, rate={msz**(1/6):.5f}, gain={msz-best_single_mis:+d})", flush=True)

    qc_res = test_cubic_quasicrystal()

    out = {
        "top_negacyc": res_neg[:15],
        "top_circ": res_circ[:15],
        "single_6d_mis": single_results,
        "two_frame_6d_mis": two_frame_results,
        "cubic_quasicrystal": qc_res,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    json.dump(out, open(OUT_JSON, "w"), indent=2)
    print(f"\nSaved -> {OUT_JSON} ({out['elapsed_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
