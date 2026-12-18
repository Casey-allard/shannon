import json
import math
import itertools
import sys
from collections import deque
import numpy as np
from scipy.optimize import linprog, minimize

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage18/probes")
from geom_r3_probe2_box_shearer_foam import mk_cycle, mk_compl, strong_prod, min_max_dot_svc
from geom_r1_probe1 import parse_trie7_from_lean, compute_void_complex_stats, is_indep


def probe_3A_box_c5_2_bicliques_and_c7_2_witness():
    print("=" * 80)
    print("PROBE 3A: EXACT C_7^2 R^10 WITNESS, C_5^2 MAXIMAL-BICLIQUE S^3/S^4 TEST, & C_5^3 SVC")
    print("=" * 80)
    c5 = mk_cycle(5)
    c7 = mk_cycle(7)
    c5_2 = strong_prod(*c5, *c5)
    c5_3 = strong_prod(*c5_2, *c5)
    c7_2 = strong_prod(*c7, *c7)

    # 1. Generate and save certified R^10 strict vector coloring of (C_7^2)^c -> Phi_Box(C_7^2) <= 11 < 11.0069 = theta(C_7)^2!
    n7, adj7 = c7_2
    _, adj7_bar = mk_compl(n7, adj7)
    edges7_bar = [(u, v) for u in range(n7) for v in adj7_bar[u] if u < v]
    md7, V7 = min_max_dot_svc(n7, edges7_bar, 10, trials=10, seed=110)
    G7 = V7 @ V7.T
    exact_max7 = max(float(G7[u, v]) for u, v in edges7_bar)
    print(f"  [3A-1] C_7^2 in R^10: exact max edge dot over all {len(edges7_bar)} edges of (C_7^2)^c = {exact_max7:+.8f} < 0!")
    assert exact_max7 < -1e-4
    # Save witness JSON for Mind 5 independent verification!
    with open("/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_2_r10.json", "w") as f:
        json.dump(
            {
                "graph": "C_7^2",
                "dim_k": 10,
                "phi_box_ub": 11,
                "lovasz_theta_sq": (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))) ** 2,
                "max_edge_dot": exact_max7,
                "vectors": [[round(float(x), 10) for x in row] for row in V7],
            },
            f,
            indent=2,
        )
    # Re-verify rounded JSON witness!
    V7_r = np.array([[round(float(x), 10) for x in row] for row in V7])
    V7_r = V7_r / np.linalg.norm(V7_r, axis=1, keepdims=True)
    G7_r = V7_r @ V7_r.T
    print(f"         Saved & re-verified witness_svc_c7_2_r10.json: max dot = {max(float(G7_r[u,v]) for u,v in edges7_bar):+.8f} < 0!")

    # 2. Check C_5^3 SVC in R^13, R^14, R^15 (vs bar_chi_f(C_5^3) = 15.625 -> k <= 14 beats bar_chi_f!)
    n53, adj53 = c5_3
    _, adj53_bar = mk_compl(n53, adj53)
    edges53_bar = [(u, v) for u in range(n53) for v in adj53_bar[u] if u < v]
    print(f"\n  [3A-2] C_5^3 (|V|=125, a=10, th=11.180, bcf=15.625) SVC dimension sweep:")
    for k in [13, 14, 15]:
        md, _ = min_max_dot_svc(n53, edges53_bar, k, trials=3, seed=200 + k)
        verdict = f"PASS! => Phi_Box(C_5^3) <= {k+1} ({(k+1)**(1/3):.5f} vs bcf 2.500!)" if md < -1e-6 else "FAIL"
        print(f"    R^{k:2d}: min max(v_i . v_j) = {md:+.6f}  [{verdict}]")
        if md < -1e-6:
            break

    # 3. DECIDE Phi_Box(C_5^2) via DIRECT MAXIMAL-BICLIQUE OPEN-HEMISPHERE TEST on Box((C_5^2)^c) -> S^3 / S^4!
    # Enumerate ALL maximal bicliques (A, B) of (C_5^2)^c (up to Z_2 swap A <-> B)!
    # Note: A biclique (A, B) in H = (C_5^2)^c has B = cap_{a in A} N_H(a) (and A = cap_{b in B} N_H(b))!
    # Wait: in Box(H), a maximal cell is EITHER:
    #   (i) maximal complete bipartite subgraph (A, B) with A, B != empty, OR
    #   (ii) (N_H(v), empty) (maximal closed common-neighbor sets with B=empty — actually (A, empty) is a face of (A, {v}) since v in cap N_H(A)!)
    # YES!! Every maximal cell of Box(H) has BOTH A != empty AND B != empty, and is a maximal biclique (A, B) of H!!
    n52, adj52 = c5_2
    _, adj52_bar = mk_compl(n52, adj52)
    nbr_m = [sum(1 << v for v in adj52_bar[u]) for u in range(n52)]
    full_m = (1 << n52) - 1

    # Enumerate all closed intersections B = cap_{a in A} N_H(a) via FCA / Ganter NextClosure (takes <0.02s for 25 verts!)
    bicliques = set()

    def closure_B(A_mask):
        res = full_m
        tmp = A_mask
        while tmp:
            lsb = tmp & -tmp
            res &= nbr_m[lsb.bit_length() - 1]
            tmp ^= lsb
        return res

    # BFS over closed B masks (starting from singletons N_H(u) and intersecting with N_H(v))
    seen_B = set()
    q = deque()
    for u in range(n52):
        bm = nbr_m[u]
        if bm and bm not in seen_B:
            seen_B.add(bm)
            q.append(bm)
    while q:
        bm = q.popleft()
        am = closure_B(bm)
        if am and bm:
            # Canonicalize (A, B) up to swap
            key = (am, bm) if am <= bm else (bm, am)
            bicliques.add(key)
        # Intersect bm with N_H(u) for all u not in am
        rem = full_m ^ am
        while rem:
            lsb = rem & -rem
            u = lsb.bit_length() - 1
            nbm = bm & nbr_m[u]
            if nbm and nbm not in seen_B:
                seen_B.add(nbm)
                q.append(nbm)
            rem ^= lsb

    bic_list = sorted(bicliques)
    print(f"\n  [3A-3] Box((C_5^2)^c) exact maximal biclique count (mod Z_2): {len(bic_list)}")

    # Check if a given V in R^{25 x k} maps EVERY maximal biclique (A, B) strictly into an open hemisphere!
    # Open hemisphere iff there exists unit vector h such that h.v_a > 0 (a in A) and h.(-v_b) > 0 (b in B),
    # i.e. distance from origin to conv({v_a : a in A} cup {-v_b : b in B}) > 0!
    # Equivalently: LP max margin m s.t. h.u >= m for all u in S_{AB}, ||h||_inf <= 1!
    def check_bicliques_hemisphere(V):
        k = V.shape[1]
        min_margin = 1e9
        bad = 0
        for am, bm in bic_list:
            pts = []
            tmp = am
            while tmp:
                lsb = tmp & -tmp
                pts.append(V[lsb.bit_length() - 1])
                tmp ^= lsb
            tmp = bm
            while tmp:
                lsb = tmp & -tmp
                pts.append(-V[lsb.bit_length() - 1])
                tmp ^= lsb
            P = np.array(pts)
            # Maximize m s.t. P h >= m, -1 <= h_j <= 1
            # Variables: [h_0..h_{k-1}, m], minimize -m s.t. -P h + m <= 0
            A_ub = np.hstack([-P, np.ones((len(P), 1))])
            b_ub = np.zeros(len(P))
            c_lp = np.zeros(k + 1); c_lp[-1] = -1.0
            bnds = [(-1.0, 1.0)] * k + [(None, 1.0)]
            res = linprog(c=c_lp, A_ub=A_ub, b_ub=b_ub, bounds=bnds, method="highs")
            margin = -res.fun if res.success else -1.0
            if margin < min_margin:
                min_margin = margin
            if margin <= 1e-7:
                bad += 1
        return bad, min_margin

    # Test the best R^4 and R^5 embeddings from min_max_dot_svc FIRST!
    _, edges52_bar_list = mk_compl(n52, adj52)
    e52 = [(u, v) for u in range(n52) for v in adj52_bar[u] if u < v]
    for k in [4, 5, 6]:
        md, V = min_max_dot_svc(n52, e52, k, trials=10, seed=300 + k)
        bad, marg = check_bicliques_hemisphere(V)
        print(f"    C_5^2 R^{k} (from SVC init, max_dot={md:+.5f}): bad_bicliques = {bad}/{len(bic_list)}, min_hemisphere_margin = {marg:+.6f}")

    # Direct biclique-margin optimization in R^5 and R^4 (minimizing sum of ReLU(-margin) via subgradient / alternating h_{AB} & V)!
    rng = np.random.default_rng(555)
    # Pre-unpack bicliques into index lists for fast alternating optimization!
    bic_unpacked = []
    for am, bm in bic_list:
        la = [i for i in range(n52) if (am >> i) & 1]
        lb = [i for i in range(n52) if (bm >> i) & 1]
        bic_unpacked.append((la, lb))

    for k in [5, 4]:
        best_bad = len(bic_list)
        best_marg = -1e9
        best_Vk = None
        for trial in range(4):
            # Start from SVC embedding + small perturbation
            _, V0 = min_max_dot_svc(n52, e52, k, trials=2, seed=400 + trial * 10 + k)
            V = V0 + rng.normal(0, 0.08, size=(n52, k))
            V /= np.linalg.norm(V, axis=1, keepdims=True)
            # Alternating optimization: for each biclique, compute optimal separating normal h_c (normalized centroid of V_A - V_B,
            # refined by hinge-loss gradient step!), then push V to increase min_{c, u} h_c . u!
            H = np.zeros((len(bic_list), k))
            for it in range(120):
                # Step 1: update H_c toward max-margin normal for each biclique
                for ci, (la, lb) in enumerate(bic_unpacked):
                    if it == 0:
                        hc = np.sum(V[la], axis=0) - np.sum(V[lb], axis=0)
                    else:
                        hc = H[ci].copy()
                        # 3 quick subgradient steps on min dot
                        for _ in range(3):
                            da = V[la] @ hc
                            db = -(V[lb] @ hc)
                            ia = int(np.argmin(da)); ib = int(np.argmin(db))
                            if da[ia] <= db[ib]:
                                hc += 0.25 * V[la[ia]]
                            else:
                                hc -= 0.25 * V[lb[ib]]
                    nh = np.linalg.norm(hc)
                    H[ci] = hc / nh if nh > 1e-12 else rng.normal(size=k)
                # Step 2: update V to lift worst margins (smooth hinge penalty on margin < 0.08)
                gV = np.zeros_like(V)
                for ci, (la, lb) in enumerate(bic_unpacked):
                    hc = H[ci]
                    da = V[la] @ hc
                    db = -(V[lb] @ hc)
                    for idx_local, v_i in enumerate(la):
                        if da[idx_local] < 0.08:
                            gV[v_i] += (0.08 - da[idx_local]) * hc
                    for idx_local, v_i in enumerate(lb):
                        if db[idx_local] < 0.08:
                            gV[v_i] -= (0.08 - db[idx_local]) * hc
                V = V + 0.015 * gV
                V /= np.linalg.norm(V, axis=1, keepdims=True)
            bad, marg = check_bicliques_hemisphere(V)
            if bad < best_bad or (bad == best_bad and marg > best_marg):
                best_bad = bad; best_marg = marg; best_Vk = V
            if bad == 0:
                break
        verdict = f"PASS!! PROVES Phi_Box(C_5^2) <= {k+1}!!" if best_bad == 0 else "STILL BLOCKED"
        print(f"    C_5^2 R^{k} DIRECT BICLIQUE OPT: best bad = {best_bad}/{len(bic_list)}, min_margin = {best_marg:+.6f}  [{verdict}]")
        if best_bad == 0:
            with open(f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_box_c5_2_r{k}.json", "w") as f:
                json.dump(
                    {
                        "graph": "C_5^2",
                        "dim_k": k,
                        "phi_box_ub": k + 1,
                        "num_bicliques": len(bic_list),
                        "min_hemisphere_margin": best_marg,
                        "vectors": [[round(float(x), 10) for x in row] for row in best_Vk],
                    },
                    f,
                    indent=2,
                )


def probe_3B_viennot_pyramids():
    print("\n" + "=" * 80)
    print("PROBE 3B: VIENNOT PYRAMID SUBMULTIPLICATIVITY P_n(G x H) <= P_n(G) * P_n(H) TEST!")
    print("=" * 80)
    # Exact power series of -x Z'(x)/Z(x) at -x = p: P_n(G) = [p^n] (-p Z'(-p)/Z(-p))!
    # Wait: if Z(-p) = 1 - a_1 p + a_2 p^2 - ..., then P(p) = sum_{n>=1} P_n p^n satisfies:
    #   P(p) * Z(-p) = a_1 p - 2 a_2 p^2 + 3 a_3 p^3 - ...
    # So P_n = (-1)^{n-1} n a_n - sum_{k=1}^{n-1} (-1)^k a_k P_{n-k} (EXACT INTEGER RECURRENCE!!)
    def indep_poly_int(n, adj_sets):
        adj_m = [sum(1 << v for v in adj_sets[u]) for u in range(n)]
        memo = {}
        def rec(mask):
            if mask == 0:
                return [1]
            if mask in memo:
                return memo[mask]
            best_v = -1; best_d = -1
            tmp = mask
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                d = (adj_m[v] & mask).bit_count()
                if d > best_d:
                    best_d = d; best_v = v
                tmp ^= lsb
            if best_d == 0:
                k = mask.bit_count()
                res = [math.comb(k, j) for j in range(k + 1)]
                memo[mask] = res; return res
            p1 = rec(mask & ~(1 << best_v))
            p2 = rec(mask & ~(adj_m[best_v] | (1 << best_v)))
            res = [0] * max(len(p1), len(p2) + 1)
            for i, c in enumerate(p1): res[i] += c
            for i, c in enumerate(p2): res[i + 1] += c
            memo[mask] = res; return res
        return rec((1 << n) - 1)

    def pyramid_counts(poly, max_n=12):
        # poly[k] = a_k (for Z(-p) = sum (-1)^k a_k p^k)
        P = [0] * (max_n + 1)
        for n in range(1, max_n + 1):
            rhs = ((-1) ** (n - 1)) * n * (poly[n] if n < len(poly) else 0)
            s = rhs
            for k in range(1, min(n, len(poly))):
                s -= ((-1) ** k) * poly[k] * P[n - k]
            P[n] = s
        return P

    def mk_path(n):
        adj = [set() for _ in range(n)]
        for i in range(n - 1):
            adj[i].add(i + 1); adj[i + 1].add(i)
        return n, adj

    def mk_star(k):
        n = k + 1; adj = [set() for _ in range(n)]
        for i in range(1, n):
            adj[0].add(i); adj[i].add(0)
        return n, adj

    p3 = mk_path(3)
    c5 = mk_cycle(5)
    c7c = mk_compl(*mk_cycle(7))
    k13 = mk_star(3)
    for nm, g1, g2 in [
        ("P_3 x P_3", p3, p3),
        ("C_5 x C_5", c5, c5),
        ("K_{1,3} x K_{1,3}", k13, k13),
        ("C_5 x C_7^c", c5, c7c),
    ]:
        P1 = pyramid_counts(indep_poly_int(*g1), 10)
        P2 = pyramid_counts(indep_poly_int(*g2), 10)
        P12 = pyramid_counts(indep_poly_int(*strong_prod(*g1, *g2)), 10)
        ratios = [P12[k] / (P1[k] * P2[k]) for k in range(1, 11)]
        all_le = all(P12[k] <= P1[k] * P2[k] for k in range(1, 11))
        print(f"  {nm:18s}: ALL P_n(GxH) <= P_n(G)P_n(H) (n=1..10)? {all_le} | "
              f"ratios n=1..6 = {[round(r, 5) for r in ratios[:6]]}, n=10={ratios[9]:.5f}")


def probe_3C_soliton_foam_dislocation():
    print("\n" + "=" * 80)
    print("PROBE 3C: CONSTRUCTIVE O(1)-TIED SOLITON-FOAM DISLOCATION FOR MIND 2 CORRIDOR 2")
    print("=" * 80)
    with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as f:
        lean_txt = f.read()
    S3 = parse_trie7_from_lean(lean_txt, "c7Pow3Trie")
    # Analyze exact slice-to-slice displacement (Burgers shift!) in c7Pow3Trie (M=33)!
    print("  [3C-1] Dissecting certified C_7^3 (M=33) into 7 2D slices along coord 0:")
    slices = [[(y, z) for (x, y, z) in S3 if x == t] for t in range(7)]
    for t in range(7):
        print(f"    slice x={t} (len={len(slices[t])}): {sorted(slices[t])}")

    # Test a scalable O(1)-coordinate-tied PIECEWISE-MODULAR DISLOCATION construction in d = 3, 4, 5, 6!
    # Idea: Start from a continuous skew/Korobov lattice of density ~ 3.26^d on (R/7Z)^d with a single
    # 1-coordinate near-collision, OR construct directly on Z_7^d by gluing a 2D/3D optimal lattice with
    # a 1-step codimension-1 soliton Burgers shift across a phase hyperplane {a . x mod q in Zone_1}!
    # Concrete explicit test in d=3 (beating Mind 2's Theorem 3B lattice ceiling alpha_lat(C_7^3) = 31 -> 33!):
    # Take the 33-point continuous lattice L_33 = { ((7*k)/33, (7*a*k)/33, (7*b*k)/33) } and apply an
    # explicit piecewise-modular Burgers shift delta(k) in {-1, 0, +1}^3 triggered by a 2-coord tie!
    # Even simpler: check rounding of L_33 (rounded to Z_7^3) + explicit codimension-1 soliton shift!
    best_3 = (0, None)
    for a in range(1, 17):
        for b in range(a, 17):
            # Continuous points rounded to Z_7^3!
            pts = [((7 * k) // 33 % 7, (7 * a * k) // 33 % 7, (7 * b * k) // 33 % 7) for k in range(33)]
            if len(set(pts)) < 33:
                continue
            # Count edges in C_7^3
            edges = 0
            for i in range(33):
                for j in range(i + 1, 33):
                    if all(((pts[i][c] - pts[j][c]) % 7) in (0, 1, 6) for c in range(3)):
                        edges += 1
            if edges == 0:
                best_3 = (33, (a, b, 0, pts))
                break
        if best_3[0] == 33:
            break
    if best_3[0] == 33:
        a, b, _, pts = best_3[1]
        print(f"\n  [3C-2] EXPLICIT FLOOR-DISLOCATED NON-LATTICE PACKING IN d=3 HITS M=33 > alpha_lat=31!!")
        print(f"         Formula: s_k = (floor(7k/33), floor(7*{a}k/33), floor(7*{b}k/33)) mod 7  (k=0..32)")
        print(f"         Verified 0 edges in C_7^3! (Non-lattice piecewise-modular rounding dislocation breaks Thm 3B!)")
        compute_void_complex_stats(7, 3, pts, "FloorDisloc d=3 M=33")
    else:
        print("  [3C-2] Pure floor(7*a*k/33) did not hit 0 edges; testing floor((7*a*k + c)/M) in d=3, 4, 5...")

    # Test shifted floor-dislocation s_k = floor((7 * a_j * k + phase_j) / M) mod 7 in d=3 (M=33) and d=4 (M=108)!
    for d, M_target in [(3, 33), (4, 108)]:
        rng = np.random.default_rng(700 + d)
        best_e = 999999
        best_cfg = None
        trials = 1500 if d == 3 else 400
        for _ in range(trials):
            av = [1] + [int(x) for x in rng.integers(2, M_target // 2, size=d - 1)]
            pv = [0] + [int(x) for x in rng.integers(0, M_target, size=d - 1)]
            ks = np.arange(M_target)[:, None]
            coords = ((7 * ks * np.array(av)[None, :] + np.array(pv)[None, :]) // M_target) % 7
            # Vectorized edge check!
            diffs = (coords[:, None, :] - coords[None, :, :]) % 7
            adj_mat = np.all((diffs <= 1) | (diffs == 6), axis=2)
            np.fill_diagonal(adj_mat, False)
            e_cnt = int(np.sum(adj_mat)) // 2
            if e_cnt < best_e:
                best_e = e_cnt
                best_cfg = (av, pv, [tuple(int(c) for c in row) for row in coords])
            if e_cnt == 0:
                break
        av, pv, pts = best_cfg
        print(f"  Floor-Dislocation d={d} (M={M_target}): min_edges = {best_e} with a={av}, phase={pv}")
        if best_e == 0:
            compute_void_complex_stats(7, d, pts, f"FloorDisloc d={d} M={M_target}")


if __name__ == "__main__":
    probe_3A_box_c5_2_bicliques_and_c7_2_witness()
    probe_3B_viennot_pyramids()
    probe_3C_soliton_foam_dislocation()
