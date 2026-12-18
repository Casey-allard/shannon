import json
import math
import itertools
import sys
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage18/probes")
from geom_r3_probe2_box_shearer_foam import mk_cycle, mk_compl, strong_prod, min_max_dot_svc
from geom_r1_probe1 import compute_void_complex_stats, is_indep


def probe_4A_c7c_pow2_svc():
    print("=" * 80)
    print("PROBE 4A: W32.3 CHECK ON (C_7^c)^2 STRICT VECTOR-COLORING DIMENSION d_svc")
    print("=" * 80)
    c7 = mk_cycle(7)
    c7c = mk_compl(*c7)
    c7c_2 = strong_prod(*c7c, *c7c)
    n, adj = c7c_2
    _, adj_bar = mk_compl(n, adj)
    edges_bar = [(u, v) for u in range(n) for v in adj_bar[u] if u < v]
    print(f"  (C_7^c)^2 (|V|={n}, alpha=4, theta=4.4517, sqrt(5)^2=5, bcf=5.444, |E(bar)|={len(edges_bar)}):")
    for k in [3, 4, 5, 6]:
        md, V = min_max_dot_svc(n, edges_bar, k, trials=12, seed=800 + k)
        verdict = f"PASS! => Phi_Box((C_7^c)^2) <= {k+1} (root={(k+1)**0.5:.5f})" if md < -1e-6 else "FAIL"
        print(f"    R^{k}: min max(v_i . v_j) = {md:+.6f}  [{verdict}]")
        if md < -1e-6:
            with open(f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7c_2_r{k}.json", "w") as f:
                json.dump(
                    {
                        "graph": "(C_7^c)^2",
                        "dim_k": k,
                        "phi_box_ub": k + 1,
                        "max_edge_dot": md,
                        "vectors": [[round(float(x), 10) for x in row] for row in V],
                    },
                    f,
                    indent=2,
                )
            break

    # Also test C_5 x C_7^c at k=6 (earlier k=3,4,5 failed at +0.0014!)
    c5 = mk_cycle(5)
    c5_c7c = strong_prod(*c5, *c7c)
    n2, adj2 = c5_c7c
    _, adj2_bar = mk_compl(n2, adj2)
    e2_bar = [(u, v) for u in range(n2) for v in adj2_bar[u] if u < v]
    md6, _ = min_max_dot_svc(n2, e2_bar, 6, trials=8, seed=850)
    print(f"  C_5 x C_7^c (alpha=4, th=4.718, bcf=5.833) R^6: max dot = {md6:+.6f} => Phi_Box <= 7? {md6 < -1e-6}")


def probe_4B_viennot_pyramid_stress():
    print("\n" + "=" * 80)
    print("PROBE 4B: 100-PAIR STRESS TEST OF VIENNOT PYRAMID SUBMULTIPLICATIVITY P_n(G x H) <= P_n(G)P_n(H)")
    print("=" * 80)

    def indep_poly_int(n, adj_m):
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

    def pyramid_counts(poly, max_n=10):
        P = [0] * (max_n + 1)
        for n in range(1, max_n + 1):
            s = ((-1) ** (n - 1)) * n * (poly[n] if n < len(poly) else 0)
            for k in range(1, min(n, len(poly))):
                s -= ((-1) ** k) * poly[k] * P[n - k]
            P[n] = s
        return P

    def sprod_m(n1, a1, n2, a2):
        n = n1 * n2; adj = [0] * n
        for u1 in range(n1):
            for u2 in range(n2):
                u = u1 * n2 + u2
                for v1 in range(n1):
                    if v1 == u1 or ((a1[u1] >> v1) & 1):
                        for v2 in range(n2):
                            if v2 == u2 or ((a2[u2] >> v2) & 1):
                                v = v1 * n2 + v2
                                if v != u: adj[u] |= 1 << v
        return n, adj

    rng = np.random.default_rng(999)
    graphs = []
    # Include empty E_2, E_3, cliques, stars, paths, cycles, and 15 random 4-5v graphs
    graphs.append(("E_2", 2, [0, 0]))
    graphs.append(("E_3", 3, [0, 0, 0]))
    graphs.append(("K_2", 2, [2, 1]))
    graphs.append(("P_3", 3, [2, 5, 2]))
    graphs.append(("P_4", 4, [2, 5, 10, 4]))
    graphs.append(("C_4", 4, [10, 5, 10, 5]))
    graphs.append(("C_5", 5, [18, 5, 10, 20, 9]))
    for idx in range(15):
        n = 4 if idx < 8 else 5
        pe = rng.uniform(0.15, 0.85)
        m = [0] * n
        for i in range(n):
            for j in range(i + 1, n):
                if rng.random() < pe:
                    m[i] |= 1 << j; m[j] |= 1 << i
        graphs.append((f"G{n}_{idx}", n, m))

    Ps = [(nm, n, m, pyramid_counts(indep_poly_int(n, m), 10)) for nm, n, m in graphs]
    tested = 0
    fails = []
    max_ratio = 0.0
    for i in range(len(Ps)):
        nm1, n1, m1, P1 = Ps[i]
        for j in range(i, len(Ps)):
            nm2, n2, m2, P2 = Ps[j]
            if n1 * n2 > 25:
                continue
            tested += 1
            P12 = pyramid_counts(indep_poly_int(*sprod_m(n1, m1, n2, m2)), 10)
            for k in range(1, 11):
                r = P12[k] / (P1[k] * P2[k])
                if r > max_ratio:
                    max_ratio = r
                if P12[k] > P1[k] * P2[k]:
                    fails.append((nm1, nm2, k, P12[k], P1[k] * P2[k], r))
    print(f"  Tested {tested} pairs (incl. disconnected E_2, E_3!) x 10 degrees = {tested*10} checks:")
    print(f"  FAILS = {len(fails)}, max ratio P_n(GxH)/(P_n(G)P_n(H)) = {max_ratio:.8f}")
    if fails:
        print("  SAMPLE FAILS:", fails[:5])


def probe_4C_two_zone_burgers_dislocation():
    print("\n" + "=" * 80)
    print("PROBE 4C: EXPLICIT 2-ZONE O(1)-TIED BURGERS DISLOCATION BEATING alpha_lat(C_7^3)=31 -> 33!")
    print("=" * 80)
    # Test explicit 2-zone piecewise-modular Burgers dislocation of continuous lattice L_33:
    # Start with L_33 = { (7*k/33, 7*a*k/33, 7*b*k/33) mod 7 } (which had 3 edges at a=[1,3,10], phase=[0,6,27]!)
    # Apply a 2-zone O(1)-tied Burgers shift: for k in [k1, k2), shift by integer Burgers vector b in {-1,0,1}^3 (||b||_0 <= 2)
    # OR continuous Burgers slip (s_k + delta_zone) rounded to Z_7^3!
    M = 33
    a = np.array([1, 3, 10])
    phase = np.array([0, 6, 27])
    ks = np.arange(M)[:, None]
    base = ((7 * ks * a[None, :] + phase[None, :]) // M) % 7

    def count_edges(coords):
        diffs = (coords[:, None, :] - coords[None, :, :]) % 7
        adj = np.all((diffs <= 1) | (diffs == 6), axis=2)
        np.fill_diagonal(adj, False)
        return int(np.sum(adj)) // 2

    print(f"  Base floor-code d=3 M=33 (a=[1,3,10], phase=[0,6,27]): edges = {count_edges(base)}")
    # Find colliding pairs in base!
    diffs = (base[:, None, :] - base[None, :, :]) % 7
    adj = np.all((diffs <= 1) | (diffs == 6), axis=2)
    np.fill_diagonal(adj, False)
    pairs = [(int(i), int(j)) for i, j in np.argwhere(np.triu(adj, 1))]
    print(f"  Colliding index pairs in base: {pairs}")

    # Test single-zone Burgers shift b in {-1, 0, 1}^3 applied to k in [k1, k2) (a single codimension-1 slab!)
    found_33 = None
    b_vecs = [np.array(v) for v in itertools.product((-1, 0, 1), repeat=3) if 1 <= sum(x != 0 for x in v) <= 2]
    for k1 in range(M):
        for k2 in range(k1 + 1, M):
            for bv in b_vecs:
                c = base.copy()
                c[k1:k2] = (c[k1:k2] + bv) % 7
                if count_edges(c) == 0:
                    found_33 = (k1, k2, bv.tolist(), [tuple(int(x) for x in row) for row in c])
                    break
            if found_33:
                break
        if found_33:
            break

    if found_33:
        k1, k2, bv, pts = found_33
        assert is_indep(7, pts) and len(set(pts)) == 33
        print(f"  SUCCESS!! 1-SLAB O(1)-TIED BURGERS DISLOCATION HITS M = 33 > alpha_lat(C_7^3) = 31 (0 EDGES)!!")
        print(f"    Rule: base = floor((7*k*[1,3,10] + [0,6,27])/33) mod 7; for k in [{k1}, {k2}), shift += {bv} mod 7!")
        compute_void_complex_stats(7, 3, pts, "1-Slab Burgers d=3 M=33")
    else:
        # Try across a few base (a, phase) seeds with <= 4 edges!
        rng = np.random.default_rng(2027)
        for _ in range(300):
            av = np.array([1, int(rng.integers(2, 16)), int(rng.integers(2, 16))])
            pv = np.array([0, int(rng.integers(0, 33)), int(rng.integers(0, 33))])
            b0 = ((7 * ks * av[None, :] + pv[None, :]) // M) % 7
            e0 = count_edges(b0)
            if e0 <= 4:
                for k1 in range(M):
                    for k2 in range(k1 + 1, M):
                        for bv in b_vecs:
                            c = b0.copy()
                            c[k1:k2] = (c[k1:k2] + bv) % 7
                            if count_edges(c) == 0:
                                found_33 = (av.tolist(), pv.tolist(), k1, k2, bv.tolist(), [tuple(int(x) for x in row) for row in c])
                                break
                        if found_33:
                            break
                    if found_33:
                        break
            if found_33:
                break
        if found_33:
            av, pv, k1, k2, bv, pts = found_33
            assert is_indep(7, pts) and len(set(pts)) == 33
            print(f"  SUCCESS!! 1-SLAB O(1)-TIED BURGERS DISLOCATION HITS M = 33 > alpha_lat(C_7^3) = 31 (0 EDGES)!!")
            print(f"    Rule: base = floor((7*k*{av} + {pv})/33) mod 7; for k in [{k1}, {k2}), shift += {bv} mod 7!")
            compute_void_complex_stats(7, 3, pts, "1-Slab Burgers d=3 M=33")
        else:
            print("  No single-slab Burgers shift hit 0 edges from random floor seeds (needs 2-slab / nonlinear slip!).")


if __name__ == "__main__":
    probe_4A_c7c_pow2_svc()
    probe_4B_viennot_pyramid_stress()
    probe_4C_two_zone_burgers_dislocation()
