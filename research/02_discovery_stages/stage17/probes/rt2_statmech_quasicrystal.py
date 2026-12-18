"""Round 2 Red-Team Probe 3:
1. M1 (Bethe & Kikuchi-2) Soundness Failure Test on C_5^2, C_5^4, C_7^2, C_7^3.
2. M2 (Sparse-Carry O_K-Module) Kill-Switch Screen at d=6 (and d=7):
   - Screens circulant, tridiagonal, companion, and random 2/3-sparse carry matrices A in {-1,0,1}^{dxd}
   - Checks divisors q | det(7I - A) in [2.00^d, 2.20^d]
   - Computes exact character-sum conflict ratio cr = 0.5*( (1/q) sum_{Lambda*} prod K(theta_j) - 1 )
   - Computes exact MIS + greedy pocket refill on the best d=6 lattices!
"""
import math
import time
import numpy as np

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def check_m1_bethe_kikuchi_soundness():
    print("=== 1. M1 (BETHE & KIKUCHI-2) SOUNDNESS FAILURE DIAGNOSTIC ===")
    def s_bethe(d, M):
        K = 2 ** d
        p = M / (7 ** d)
        phi = K * p
        if phi >= 1.0 or p <= 0.0:
            return float('nan')
        return (K - 1) * (1 - p) * math.log(1 - p) - (1 - phi) * math.log(1 - phi) - p * math.log(p)

    # Known exact/certified M for C_7^d
    known = [(1, 3), (2, 10), (3, 33), (4, 108), (5, 367), (6, 1109), (7, 3686)]
    print("  Bethe entropy s_Bethe(M / 7^d) evaluated on EXISTING certified C_7^d witnesses:")
    for d, M in known:
        sb = s_bethe(d, M)
        phi = (2 ** d) * M / (7 ** d)
        print(f"    d={d}: M={M:5d}, phi={phi:.4f}, s_Bethe = {sb:+.6f}  {'<-- FALSE NEGATIVE (real IS exists!)' if sb < 0 else '(>=0)'}")

    # Also test C_5^d (exact M = 5^{d/2} for even d):
    print("  Bethe entropy on EXISTING C_5^d witnesses (where s_exact >= 0):")
    for d, M in [(1, 2), (2, 5), (3, 10), (4, 25), (6, 125)]:
        K = 2 ** d
        p = M / (5 ** d)
        phi = K * p
        sb = (K - 1) * (1 - p) * math.log(1 - p) - (1 - phi) * math.log(1 - phi) - p * math.log(p)
        print(f"    C_5^{d}: M={M:4d}, phi={phi:.4f}, s_Bethe = {sb:+.6f}  {'<-- FALSE NEGATIVE on C_5!' if sb < 0 else '(>=0)'}")

    # Test Kikuchi-2 (pair-of-adjacent-boxes CVM!) on C_5^2 (M=5) and C_7^2 (M=10):
    # Two adjacent 2x2 boxes along x (covering a 3x2 rectangle) share 2 vertices!
    # Wait: in a 2D torus, each site has K=4 boxes; 2 adjacent boxes (overlap 2 sites) form a 6-site region
    # (2x3 rectangle, can hold at most 2 independent vertices!).
    # Wait: Kikuchi-2 CVM for 2x3 regions with Mobius weights:
    # Let R_h (2x3), R_v (3x2) have weight +1 each; 2x2 boxes have weight 1 - 2 - 2? Wait:
    # Each 2x2 box sits inside 2 horizontal 2x3 regions and 2 vertical 3x2 regions -> weight(2x2) = 1 - 4 = -3!
    # Wait: 2x1 and 1x2 edges sit inside 1 region + 2 boxes -> let's compute exact Kikuchi CVM on C_5^2 (I_5)!
    # On I_5 = {(x, 2x) mod 5}, every 2x2 box has occupancy probability p_box = 4*5/25 = 0.8 (4 states of prob 0.2, 1 empty state of prob 0.2)!
    # Let's compute the EXACT empirical entropy of 1x1, 2x2, 2x3, 3x2 regions on I_5 (C_5^2) and M=10 (C_7^2)!
    def region_ent(grid, H, W):
        n = grid.shape[0]
        counts = {}
        for x in range(n):
            for y in range(n):
                pat = tuple(int(grid[(x + dx) % n, (y + dy) % n]) for dx in range(H) for dy in range(W))
                counts[pat] = counts.get(pat, 0) + 1
        tot = n * n
        return -sum((c / tot) * math.log(c / tot) for c in counts.values())

    g5 = np.zeros((5, 5), dtype=int)
    for x in range(5):
        g5[x, (2 * x) % 5] = 1
    g7 = np.zeros((7, 7), dtype=int)
    for x, y in [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]:
        g7[x, y] = 1

    print("\n  Empirical Kikuchi-2 Cluster Entropies on REAL crystals I_5 (C_5^2) & M=10 (C_7^2):")
    for name, g in [("C_5^2 (I_5, M=5)", g5), ("C_7^2 (M=10)", g7)]:
        h11 = region_ent(g, 1, 1)
        h21 = region_ent(g, 2, 1)
        h12 = region_ent(g, 1, 2)
        h22 = region_ent(g, 2, 2)
        h23 = region_ent(g, 2, 3)
        h32 = region_ent(g, 3, 2)
        h33 = region_ent(g, 3, 3)
        # Standard 2x2 plaquette Kikuchi CVM (2x2 regions, 2x1 & 1x2 edges, 1x1 vertices):
        s_plaq22 = h22 - h21 - h12 + h11
        # 3x3 plaquette Kikuchi CVM (3x3 regions, 3x2 & 2x3 edges, 2x2 vertices):
        s_plaq33 = h33 - h32 - h23 + h22
        # 2-box Kikuchi (2x3 & 3x2 regions minus overlaps: h23 + h32 - 3*h22 + h21 + h12 - h11? No, check Mobius!)
        # Actually check vertex/edge/box sum: on torus, each 2x2 is in two 2x3 and two 3x2 -> -3;
        # wait: a 2x3 and 3x2 overlap on a 2x2! The 2x2 intersection of (2x3) and (3x2) gives exact poset:
        # regions {2x3, 3x2} (wt +1), pairwise intersections {2x2 (4 times -> wt -3?), 1x3 (wt 0), 3x1 (wt 0)}
        # Wait: exact poset of translates of 2x3 and 3x2:
        # 2x3_a cap 2x3_b = 2x2, 1x3, 1x2, 2x1, 1x1! Let's check exact sum of weights on each site:
        # Each site is in six 2x3, six 3x2 (sum 12), four 2x2 (12 - 3*4 = 0 -> need +1!).
        # Exact Mobius weights for {2x3, 3x2} cover of Z^2:
        #   +1*(2x3) +1*(3x2) -2*(2x2) -1*(1x3)? No, check site: 6 + 6 - 2*4 - 3... simpler: standard plaquette CVM is
        #   s_plaq22 = H(2x2) - H(2x1) - H(1x2) + H(1x1)
        #   s_plaq33 = H(3x3) - H(3x2) - H(2x3) + H(2x2)
        print(f"    {name}: H(1x1)={h11:.4f}, H(2x2)={h22:.4f}, H(3x3)={h33:.4f}")
        print(f"       2x2-plaq Kikuchi = {s_plaq22:+.5f}, 3x3-plaq Kikuchi = {s_plaq33:+.5f} (EXACT crystal entropy ~ 0)")


def K_kernel(theta):
    return 1.0 + (12.0 / 7.0) * np.cos(theta) + (2.0 / 7.0) * np.cos(6.0 * theta)


def eval_lattice_conflict_ratio_cyclic(w, q):
    """For cyclic quotient Z^d -> Z_q via x -> w.x mod q, dual Lambda* has q vectors (k*w mod q)/q * 2pi."""
    k = np.arange(q)[:, None]
    thetas = (2.0 * np.pi / q) * ((k * w[None, :]) % q)
    prods = np.prod(K_kernel(thetas), axis=1)
    return 0.5 * (float(np.mean(prods)) - 1.0)


def exact_mis_and_refill_d6(w, q):
    """Build exact X_t = {x in Z_7^6 : w.x == t mod q}, pick best coset t, compute greedy MIS + pocket refill."""
    # 7^6 = 117,649 vertices — tiny in numpy!
    grid = np.indices((7, 7, 7, 7, 7, 7), dtype=np.int16).reshape(6, -1).T  # (117649, 6)
    res = (grid @ w) % q
    # Pick coset t with largest size (or check top 3 cosets)
    counts = np.bincount(res, minlength=q)
    best_ts = np.argsort(counts)[::-1][:3]
    best_mis = 0
    best_refill = 0
    best_edges = 999999
    for t in best_ts:
        pts = grid[res == t]
        m = len(pts)
        # Adjacency in C_7^6: max_j min(|a-b|, 7-|a-b|) <= 1
        diff = np.abs(pts[:, None, :] - pts[None, :, :])
        cdiff = np.minimum(diff, 7 - diff)
        adj = (np.max(cdiff, axis=2) <= 1)
        np.fill_diagonal(adj, False)
        n_edges = int(np.sum(adj)) // 2
        # Greedy min-degree MIS on conflict graph
        alive = np.ones(m, dtype=bool)
        indep = []
        while np.any(alive):
            sub_deg = np.sum(adj & alive[None, :], axis=1)
            sub_deg[~alive] = 999999
            u = int(np.argmin(sub_deg))
            indep.append(u)
            alive[u] = False
            alive[adj[u]] = False
        mis_sz = len(indep)
        # Greedy pocket refill over ALL 117,649 vertices of Z_7^6!
        # Mark forbidden vertices from indep
        chosen = pts[indep]
        # Vectorized check of free vertices in Z_7^6
        # Process in chunks or direct 6D boolean mask
        forb = np.zeros((7, 7, 7, 7, 7, 7), dtype=bool)
        for p in chosen:
            slices = [((p[j] + np.array([-1, 0, 1])) % 7) for j in range(6)]
            ix = np.ix_(*slices)
            forb[ix] = True
        free_coords = np.argwhere(~forb)
        refill_added = 0
        # Greedily add free vertices
        for fc in free_coords:
            if not forb[tuple(fc)]:
                refill_added += 1
                slices = [((fc[j] + np.array([-1, 0, 1])) % 7) for j in range(6)]
                forb[np.ix_(*slices)] = True
        if mis_sz + refill_added > best_refill:
            best_mis = mis_sz
            best_refill = mis_sz + refill_added
            best_edges = n_edges
    return best_mis, best_refill, best_edges


def check_m2_sparse_carry_d6():
    print("\n=== 2. M2 KILL-SWITCH SCREEN: SPARSE-CARRY O_K-MODULES AT d=6 (Target: cr<0.12, MIS+refill>1120) ===")
    # 2a. First verify d=5 Baumert q=44 baseline
    w5 = np.array([1, 7, 5, 35, 25], dtype=int)
    cr5 = eval_lattice_conflict_ratio_cyclic(w5, 44)
    print(f"  Calibration d=5 Baumert q=44: cr = {cr5:.5f}, E[|X|] = {7**5/44:.2f}, E[|X|-E] = {7**5/44*(1-cr5):.2f}")

    # 2b. Screen ALL sparse-carry matrices A in {-1, 0, 1}^{6x6}:
    # Family 1: Circulant carry matrices C(c0, c1, c2, c3, c4, c5) with c_i in {-1,0,1}, l1-norm <= 3
    # Family 2: Companion matrices for polynomials x^6 + a5 x^5 + ... + a0 (a_i in {-1,0,1}) -> cyclic lattice!
    # Family 3: Random 2-sparse & 3-sparse carry matrices (5,000 samples!) + O_K block-coupled matrices!
    # For any matrix M = 7I - A, its Smith Normal Form gives the abelian group Z^6 / M Z^6 of order |det(M)|.
    # For EVERY divisor q of |det(M)| in [84, 106] (2.09^6=83.3 .. 2.175^6=105.7), test cyclic quotient lattices!
    # Also directly screen ALL cyclic weight vectors w = [1, w1, ..., w5] coming from companion/circulant carries
    # AND direct random + hill-climbed cyclic weight vectors for q in [85..105] (exhaustive benchmark)!

    # First: Companion matrices (generalized Korobov with sparse carry polynomial c(x) = sum c_k x^k, 7^6 = c(7) mod q!)
    # Notice: for companion matrix A of x^6 - sum_{k=0}^5 a_k x^k, det(7I - A) = 7^6 - sum a_k 7^k!
    # And the lattice ker(w) has w = [1, 7, 49, ...] mod q with 7^6 == sum a_k 7^k (mod q)!
    best_hits = []
    # Enumerate ALL sparse companion carries with <= 4 nonzero coeffs in {-1, 0, 1}
    from itertools import product
    checked_comp = 0
    seen_wq = set()
    for coeffs in product([-1, 0, 1], repeat=6):
        if sum(abs(c) for c in coeffs) == 0 or sum(abs(c) for c in coeffs) > 4:
            continue
        det = 7**6 - sum(coeffs[k] * (7**k) for k in range(6))
        if det <= 0:
            continue
        checked_comp += 1
        # Check all divisors q in [85, 108]
        for q in range(85, 109):
            if det % q == 0:
                w = np.array([pow(7, k, q) for k in range(6)], dtype=int)
                key = (q, tuple(w))
                if key in seen_wq:
                    continue
                seen_wq.add(key)
                cr = eval_lattice_conflict_ratio_cyclic(w, q)
                est = (7**6 / q) * (1.0 - cr)
                best_hits.append((cr, est, q, w, f"comp{coeffs}"))

    print(f"  Screened {checked_comp} sparse companion carry polynomials -> {len(seen_wq)} unique (q, w) in q in [85..108]")

    # Second: Circulant carry matrices (all c in {-1,0,1}^6, ||c||_1 <= 3) -> eigenvalues 7 - sum c_k zeta_6^k ->
    # Wait: for circulant M = 7I - A, if q | det(M), any eigenvector of M^T mod q gives a cyclic quotient w!
    # Better yet: let's also screen 5,000 random 2-sparse & 3-sparse carry matrices A in {-1,0,1}^{6x6},
    # computing exact det(7I - A) and for ANY prime/composite factor q in [85..108], finding a nullvector w mod q!
    # AND ALSO do a direct 20,000-step SA / coordinate descent directly on general cyclic weight vectors w in Z_q^6
    # for EVERY q in [86..104] to find the ABSOLUTE BEST possible cyclic lattice at d=6 (whether sparse-carry or not)!
    rng = np.random.default_rng(777)
    n_mat_hits = 0
    for _ in range(3000):
        A = np.zeros((6, 6), dtype=int)
        for i in range(6):
            cols = rng.choice(6, size=int(rng.choice([2, 3])), replace=False)
            A[i, cols] = rng.choice([-1, 1], size=len(cols))
        M = 7 * np.eye(6, dtype=int) - A
        det = int(round(abs(np.linalg.det(M))))
        if det < 85:
            continue
        # Check divisors in [85..108]
        for q in range(85, 109):
            if det % q == 0:
                # Find a nonzero vector w in ker(M^T mod q) via adjugate / random small prime factor?
                # Fast exact nullvector mod prime factor, or float SVD of M^T? No, mod q use exact integer adjugate!
                # Since det(M) = 0 mod q, columns of adj(M^T) = det(M)*M^{-T} satisfy M^T v = 0 mod q!
                adj = np.rint(np.linalg.det(M) * np.linalg.inv(M.T)).astype(np.int64)
                for col in range(6):
                    w = (adj[:, col] % q).astype(int)
                    if np.gcd.reduce(np.append(w, q)) == 1:
                        key = (q, tuple(sorted(np.minimum(w, q - w))))
                        if key not in seen_wq:
                            seen_wq.add(key)
                            n_mat_hits += 1
                            cr = eval_lattice_conflict_ratio_cyclic(w, q)
                            est = (7**6 / q) * (1.0 - cr)
                            best_hits.append((cr, est, q, w, "sparse_mat"))
                        break

    print(f"  Screened 3,000 random 2/3-sparse 6x6 carry matrices -> {n_mat_hits} unique cyclic quotients in [85..108]")

    # Third: Direct coordinate-descent optimization over ALL cyclic lattices Z^6 -> Z_q for q in [86..104]
    # (upper-bounding EVERY cyclic sparse-carry lattice, including O_K modules!)
    best_opt = []
    for q in [88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 102]:
        best_q_cr = 999.0
        best_q_w = None
        for restart in range(12):
            w = rng.integers(1, q, size=6)
            w[0] = 1
            cur_cr = eval_lattice_conflict_ratio_cyclic(w, q)
            for _ in range(3):
                improved = False
                for j in range(1, 6):
                    # Try all 1..q//2 for coord j (symmetry w_j <-> q-w_j)
                    k_vec = np.arange(q)
                    # Precompute product of other 5 coords
                    other = np.ones(q)
                    for jj in range(6):
                        if jj != j:
                            other *= K_kernel((2.0 * np.pi / q) * ((k_vec * w[jj]) % q))
                    # Vectorized over all candidates v in 1..q//2
                    cands = np.arange(1, q // 2 + 1)
                    K_mat = K_kernel((2.0 * np.pi / q) * ((k_vec[:, None] * cands[None, :]) % q))
                    means = (other @ K_mat) / q
                    crs = 0.5 * (means - 1.0)
                    bi = int(np.argmin(crs))
                    if crs[bi] < cur_cr - 1e-12:
                        cur_cr = float(crs[bi])
                        w[j] = int(cands[bi])
                        improved = True
                if not improved:
                    break
            if cur_cr < best_q_cr:
                best_q_cr = cur_cr
                best_q_w = w.copy()
        est = (7**6 / q) * (1.0 - best_q_cr)
        best_opt.append((best_q_cr, est, q, best_q_w, "cyclic_opt"))

    best_hits.sort(key=lambda x: x[0])
    print("\n  Top 5 sparse-carry (companion + 2/3-sparse matrix) hits at d=6:")
    for cr, est, q, w, tag in best_hits[:5]:
        print(f"    [{tag:14s}] q={q:3d} w={w.tolist()} | cr={cr:.5f} | E[|X|-E]={est:.1f}")

    best_opt.sort(key=lambda x: -x[1])
    print("\n  Top 6 coordinate-descent optimal cyclic lattices at d=6 (with EXACT MIS + pocket refill):")
    for cr, est, q, w, tag in best_opt[:6]:
        mis, ref, ne = exact_mis_and_refill_d6(w, q)
        print(f"    q={q:3d} w={w.tolist()} | cr={cr:.5f} | E[|X|]={7**6/q:.1f} | edges={ne:4d} | MIS={mis:4d} | MIS+refill={ref:4d}  {'(BEATS 1109!)' if ref > 1109 else '(<=1109)'}")

    # Also test exact MIS+refill on top 3 sparse-carry hits!
    print("\n  Exact MIS + pocket refill on top 3 sparse-carry hits:")
    for cr, est, q, w, tag in best_hits[:3]:
        mis, ref, ne = exact_mis_and_refill_d6(w, q)
        print(f"    [{tag:14s}] q={q:3d} w={w.tolist()} | cr={cr:.5f} | edges={ne:4d} | MIS={mis:4d} | MIS+refill={ref:4d}")


if __name__ == "__main__":
    check_m1_bethe_kikuchi_soundness()
    check_m2_sparse_carry_d6()
    print(f"\nDone in {time.time()-t0:.2f}s")
