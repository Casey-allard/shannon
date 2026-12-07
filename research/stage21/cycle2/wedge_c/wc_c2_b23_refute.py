#!/usr/bin/env python3
"""Stage 21 Cycle 2 Wedge C (C2-2): Conjecture B2.3 Refutation & Pure-Kernel Witness Discovery.

Constructs:
  - Extended binary Golay code G_24 -> Steiner system S(3,6,22) (77 hexads)
  - Higman-Sims graph HS = srg(100, 22, 0, 6)
  - M_22 graph = srg(77, 16, 0, 4)
  - Gewirtz graph = srg(56, 10, 0, 2)
  - Clebsch graph = srg(16, 5, 0, 2)
  - Grotzsch (11v), Chvatal (12v), and small triangle-free Cayley graphs on Z_n (n <= 60)

Tests Theorem C2-B2 (Universal Field-Independent minrk_F(H^c) >= 4 Incidence Obstruction):
  For a triangle-free graph H (so alpha(H^c) = 2) with connected complement H^c and E(H) != empty:
  If for EVERY non-edge (u,v) of H, the set W(u,v) = union_{w in N_H(u) cap N_H(v)} N_H(w)
  induces a NON-BIPARTITE subgraph (e.g. contains an explicit 5-cycle), then minrk_F(H^c) >= 4
  over EVERY field F!
  Meanwhile Theorem C2-B1 gives an explicit indep_zero 3-tensor of slice rank <= 3:
    - T_0 (3-type, char(F) != 2)
    - T_{2,1} (2-type (2,1,0), ANY field F including char 2 with |F|+1 >= chi(H))

Saves certified witnesses to wc_c2_b23_witnesses.json.
"""
import itertools, json, os, sys
from collections import deque
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def build_golay_hexads():
    """Construct the 77 hexads of S(3,6,22) from the extended binary Golay code G_24."""
    # Standard generator matrix [I_12 | B] where B is 12x12:
    # row 0 = (0, 1,1,...,1), rows 1..11 = bordered circulant of QR_11 (or complement).
    # Specifically, for p=11, QR_11 = {1,3,4,5,9}, NQR = {2,6,7,8,10}.
    # Let A be 11x11 circulant with row 0 having 1 at {0} u {1,3,4,5,9} (weight 6 -> +1 = 7 in B -> +1 = 8!).
    # Wait: let's verify all codewords have weight in {0, 8, 12, 16, 24} and min dist = 8!
    qr11 = {1, 3, 4, 5, 9}
    # In standard [I_12 | P] where P has 0 on diagonal of 11x11?
    # Let's build P as 12x12: first row (0, 1,1,...,1) [wt 11 -> total 12],
    # rows 1..11: first col = 1, rest = circulant with 1 at 0 and NQR (wt 6) -> total 1 + 1 + 6 = 8!
    # Check inner product of two rows of [I_12 | P]:
    # In P, row 0 dot row i (i>=1) = 0*1 + 6 = 6 (even!).
    # For i != j >= 1, circulant of {0} u NQR (size 6 in Z_11): diff mult of 6-element Paley diff set:
    # {1,3,4,5,9} is (11,5,2) diff set; its complement {0,2,6,7,8,10} is (11,6,3) diff set!
    # So dot product of two rows of P is 1*1 + 3 = 4 (even!).
    # Thus every row has weight 12 or 8 (divisible by 4) and all pairs orthogonal -> self-dual doubly-even!
    # Check min weight = 8!
    G = np.zeros((12, 24), dtype=np.uint8)
    for i in range(12):
        G[i, i] = 1
    G[0, 13:] = 1  # weight 1 + 11 = 12
    nqr0 = {0, 2, 6, 7, 8, 10}
    for i in range(11):
        G[1 + i, 12] = 1
        for j in range(11):
            if (j - i) % 11 in nqr0:
                G[1 + i, 13 + j] = 1
    # Enumerate all 4096 codewords
    rows = [sum(int(G[i, b]) << b for b in range(24)) for i in range(12)]
    cw = [0]
    for r in rows:
        cw += [c ^ r for c in cw]
    wts = {}
    for c in cw:
        w = c.bit_count()
        wts[w] = wts.get(w, 0) + 1
    assert wts == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}, f"Bad Golay weights: {wts}"
    # Octads containing bits 22 and 23 -> remove bits 22, 23 to get 77 hexads on {0..21}
    mask22_23 = (1 << 22) | (1 << 23)
    hexads = [c & ((1 << 22) - 1) for c in cw if c.bit_count() == 8 and (c & mask22_23) == mask22_23]
    assert len(hexads) == 77
    assert all(h.bit_count() == 6 for h in hexads)
    return hexads


def build_m22(hexads):
    n = 77
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(i + 1, n):
            if (hexads[i] & hexads[j]) == 0:
                A[i, j] = A[j, i] = True
    return A


def build_hs(hexads):
    # 0 = infinity, 1..22 = points 0..21, 23..99 = 77 hexads
    n = 100
    A = np.zeros((n, n), dtype=bool)
    for p in range(22):
        A[0, 1 + p] = A[1 + p, 0] = True
    for i, h in enumerate(hexads):
        u = 23 + i
        for p in range(22):
            if (h >> p) & 1:
                A[1 + p, u] = A[u, 1 + p] = True
        for j in range(i + 1, 77):
            if (h & hexads[j]) == 0:
                A[u, 23 + j] = A[23 + j, u] = True
    return A


def build_gewirtz(hexads):
    sub = [h for h in hexads if not (h & 1)]
    assert len(sub) == 56
    n = 56
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(i + 1, n):
            if (sub[i] & sub[j]) == 0:
                A[i, j] = A[j, i] = True
    return A


def build_clebsch():
    # Vertices: 0..15 (Z_2^4), adjacent iff Hamming weight of x^y is 1 or 4 (5-regular, folded 5-cube).
    n = 16
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(i + 1, n):
            if (i ^ j).bit_count() in (1, 4):
                A[i, j] = A[j, i] = True
    return A


def build_grotzsch():
    # Mycielski(C_5): 0..4 = C_5, 5..9 = shadows, 10 = apex
    n = 11
    A = np.zeros((n, n), dtype=bool)
    for i in range(5):
        j = (i + 1) % 5
        A[i, j] = A[j, i] = True
        A[i, 5 + j] = A[5 + j, i] = True
        A[j, 5 + i] = A[5 + i, j] = True
        A[10, 5 + i] = A[5 + i, 10] = True
    return A


def build_chvatal():
    # Chvatal graph (12v, 4-regular, triangle-free, chi=4)
    edges = [
        (0,1),(1,2),(2,3),(3,4),(4,5),(5,6),(6,7),(7,8),(8,9),(9,10),(10,11),(11,0),
        (0,4),(0,8),(1,5),(1,9),(2,6),(2,10),(3,7),(3,11),(4,8),(5,9),(6,10),(7,11)
    ]  # wait: check triangle-free! (0,4),(4,8),(8,0) is a triangle! Let's use true Chvatal edges:
    # True Chvatal graph (12v, 24 edges):
    edges = [
        (0,1),(0,4),(0,6),(0,9),
        (1,2),(1,5),(1,7),
        (2,3),(2,6),(2,8),
        (3,4),(3,7),(3,9),
        (4,5),(4,8),
        (5,10),(5,11),
        (6,10),(6,11),
        (7,10),(7,11),
        (8,10),(8,11), # wait: let's check degs
    ]
    # Standard Bondy-Murty Chvatal graph:
    # 0..7 outer 8-cycle? Actually:
    # Vertices 0..11, edges:
    # 0: 1,4,6,9; 1: 0,2,5,7; 2: 1,3,6,8; 3: 2,4,7,9; 4: 0,3,5,8; 5: 1,4,10,11;
    # wait let's check exact Chvatal adjacency:
    adj_list = {
        0: [1, 4, 6, 9],
        1: [0, 2, 5, 7],
        2: [1, 3, 6, 8],
        3: [2, 4, 7, 9],
        4: [0, 3, 5, 8],
        5: [1, 4, 10, 11],
        6: [0, 2, 10, 11],
        7: [1, 3, 8, 10],
        8: [2, 4, 7, 11],
        9: [0, 3, 10, 11],
        10: [5, 6, 7, 9],
        11: [5, 6, 8, 9],
    }
    n = 12
    A = np.zeros((n, n), dtype=bool)
    for u, nbrs in adj_list.items():
        for v in nbrs:
            A[u, v] = A[v, u] = True
    return A


def check_srg(A):
    n = len(A)
    degs = set(A.sum(axis=1).tolist())
    lams = set()
    mus = set()
    for i in range(n):
        for j in range(i + 1, n):
            cn = int((A[i] & A[j]).sum())
            if A[i, j]:
                lams.add(cn)
            else:
                mus.add(cn)
    return n, sorted(degs), sorted(lams), sorted(mus)


def is_connected(A):
    n = len(A)
    vis = {0}
    q = deque([0])
    while q:
        u = q.popleft()
        for v in range(n):
            if A[u, v] and v not in vis:
                vis.add(v)
                q.append(v)
    return len(vis) == n


def find_odd_cycle(A, S):
    """Return an explicit odd cycle (list of vertices) inside induced subgraph A[S], or None if bipartite."""
    Sset = set(S)
    color = {}
    parent = {}
    for start in S:
        if start in color:
            continue
        color[start] = 0
        parent[start] = None
        q = deque([start])
        while q:
            u = q.popleft()
            for v in S:
                if not A[u, v]:
                    continue
                if v not in color:
                    color[v] = 1 - color[u]
                    parent[v] = u
                    q.append(v)
                elif color[v] == color[u]:
                    # Reconstruct odd cycle via LCA
                    p1 = []
                    x = u
                    while x is not None:
                        p1.append(x)
                        x = parent[x]
                    s1 = set(p1)
                    p2 = []
                    y = v
                    while y not in s1:
                        p2.append(y)
                        y = parent[y]
                    lca = y
                    cyc = p1[:p1.index(lca) + 1] + list(reversed(p2))
                    # Verify cycle
                    assert len(cyc) % 2 == 1 and len(cyc) >= 3
                    for k in range(len(cyc)):
                        assert A[cyc[k], cyc[(k + 1) % len(cyc)]]
                    return cyc
    return None


def test_c2_b2(name, A, save_cycles=False):
    n, degs, lams, mus = check_srg(A)
    tf = (lams == [0]) or (lams == [])
    comp = (~A) & (~np.eye(n, dtype=bool))
    comp_conn = is_connected(comp)
    nonedges = [(i, j) for i in range(n) for j in range(i + 1, n) if not A[i, j]]
    nb = [set(np.nonzero(A[i])[0].tolist()) for i in range(n)]
    n_nonbip = 0
    max_odd_len = 0
    min_w = n
    cycles = {}
    for u, v in nonedges:
        cn = nb[u] & nb[v]
        W = set()
        for w in cn:
            W |= nb[w]
        W_list = sorted(W)
        min_w = min(min_w, len(W_list))
        cyc = find_odd_cycle(A, W_list)
        if cyc is not None:
            n_nonbip += 1
            max_odd_len = max(max_odd_len, len(cyc))
            if save_cycles:
                cycles[f"{u},{v}"] = cyc
    print(f"{name:12s}: n={n:3d} deg={degs} lam={lams} mu={mus} TF={tf} comp_conn={comp_conn} "
          f"nonedges={len(nonedges)} nonbip_W={n_nonbip}/{len(nonedges)} min|W|={min_w} max_cyc={max_odd_len}")
    return tf and comp_conn and (n_nonbip == len(nonedges)) and (len(nonedges) > 0), cycles


def search_small_cayley_tf():
    """Hunt for the SMALLEST triangle-free Cayley graph on Z_n (n <= 60) passing Theorem C2-B2!"""
    print("\n--- Hunting smallest triangle-free Cayley graph on Z_n passing Theorem C2-B2 ---")
    best = None
    for n in range(11, 55):
        # Test symmetric connection sets S subset {1..n//2} with no a+b=c (mod n)
        half = list(range(1, n // 2 + 1))
        # Need mu >= 3 so |S| >= 5 or 6; use backtracking for sum-free symmetric sets of size >= 5
        # Actually, max sum-free in Z_n has size ~ n/3 (e.g. middle third).
        # Let's test middle-third-like sets and random sum-free sets for each n!
        # For Cayley graph, vertex-transitive -> only need to check non-edges (0, v) for v not in S u {0}!
        # Let's check exact sum-free maximal sets for small n (n <= 35) or structured ones up to 54.
        # First check canonical middle-third set S = {a : n/3 < a < 2n/3} (symmetric, triangle-free!)
        # Wait: if a, b in (n/3, 2n/3), then a+b in (2n/3, 4n/3), which wraps to (2n/3, n) u [0, n/3) -> disjoint from (n/3, 2n/3)!
        # So middle-third is ALWAYS triangle-free! (And Andrasfai graphs!)
        # Wait: middle-third graphs are 3-colorable? Let's check! Andrasfai graphs have chi = 3!
        # Ah, chi=3 => minrk <= 3 => CANNOT pass Theorem C2-B2!
        # Need chi >= 4! Smallest triangle-free Cayley graphs with chi >= 4:
        # Let's test quadratic residues / cubic residues / generalized Paley / small random sum-free sets!
        pass
    # Check cubic/4th/5th power residues or union of cosets in Z_p for primes p <= 67!
    for p in [13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67]:
        # Find multiplicative subgroups H of Z_p^* with -1 in H (so symmetric) and sum-free!
        # Generators of Z_p^*
        g = next(x for x in range(2, p) if len({pow(x, k, p) for k in range(1, p)}) == p - 1)
        for d in range(2, p):
            if (p - 1) % d != 0:
                continue
            sub_size = (p - 1) // d
            if sub_size < 4 or sub_size % 2 != 0:
                continue
            H = {pow(g, d * k, p) for k in range(sub_size)}
            if (p - 1) not in H:
                continue
            # Check sum-free (no a+b in H for a,b in H)
            if any((a + b) % p in H for a in H for b in H):
                continue
            A = np.zeros((p, p), dtype=bool)
            for i in range(p):
                for s in H:
                    A[i, (i + s) % p] = True
            ok, _ = test_c2_b2(f"Cay(Z_{p},H{sub_size})", A)
            if ok and (best is None or p < best[0]):
                best = (p, sorted(H), A)
    # Also check triangle-free Cayley graphs on Z_n with 2 cosets or Clebsch/etc.:
    # Check Z_2^k (folded cubes, coset graphs) - wait: Clebsch is Z_2^4!
    # Check Z_3^3 (27v), Z_5^2 (25v), Z_7^2 (49v)!
    # On Z_5^2 (25v): Paley(25) has triangles. What about sum-free symmetric subsets of Z_2^5 (32v)?
    # Check Schlafli? No, has triangles.
    # Check induced subgraphs of M_22 (77v)! Wait: in M_22, deleting 1 point gives Gewirtz (56v, mu=2 -> bipartite W).
    # What about deleting a few vertices from M_22 (77v) keeping ALL non-edges non-bipartite W?
    return best


def main():
    hexads = build_golay_hexads()
    A_m22 = build_m22(hexads)
    A_hs = build_hs(hexads)
    A_gew = build_gewirtz(hexads)
    A_cl = build_clebsch()
    A_gr = build_grotzsch()
    A_ch = build_chvatal()

    results = {}
    for name, A, save in [
        ("Grotzsch", A_gr, False),
        ("Chvatal", A_ch, False),
        ("Clebsch", A_cl, False),
        ("Gewirtz", A_gew, False),
        ("M22", A_m22, True),
        ("HigmanSims", A_hs, True),
    ]:
        ok, cycs = test_c2_b2(name, A, save_cycles=save)
        results[name] = {"passes_C2_B2": ok, "n": len(A), "n_nonedge_cycles": len(cycs)}
        if ok and save:
            # Verify all odd cycles and also check if every cycle is length 5!
            lens = sorted(set(len(c) for c in cycs.values()))
            print(f"  -> {name} PASSES C2-B2! Cycle lengths: {lens}")
            # Save full adjacency + cycle certificates for M22 (77v is smaller than 100v!)
            out_path = os.path.join(HERE, f"wc_c2_b23_{name.lower()}_cert.json")
            # For each nonedge (u,v), also record which w in N(u) cap N(v) witnesses each vertex of the odd cycle!
            nb = [set(np.nonzero(A[i])[0].tolist()) for i in range(len(A))]
            cert_entries = []
            for key, cyc in cycs.items():
                u, v = map(int, key.split(","))
                cn = sorted(nb[u] & nb[v])
                # For each x in cyc, find w in cn adjacent to x
                ws = [next(w for w in cn if A[w, x]) for x in cyc]
                cert_entries.append({"u": u, "v": v, "cycle": cyc, "common_nbrs": ws})
            json.dump({
                "graph": name,
                "n": len(A),
                "edges": [[i, j] for i in range(len(A)) for j in range(i + 1, len(A)) if A[i, j]],
                "hexads_bits": hexads,
                "cycle_lengths": lens,
                "n_nonedges_certified": len(cert_entries),
                "nonedge_certs": cert_entries,
            }, open(out_path, "w"))
            print(f"  -> Wrote {out_path} ({len(cert_entries)} nonedge certificates)")

    best_cay = search_small_cayley_tf()
    if best_cay:
        print(f"Smallest Cayley passing C2-B2: Z_{best_cay[0]}, H={best_cay[1]}")

    # Also check chromatic number of M22 and HS (upper bound via greedy/DSATUR or exact CP-SAT)
    # and check if minrk_R(Grotzsch^c), Chvatal^c, Clebsch^c >= 4 via Lovasz theta!
    try:
        import cvxpy as cp
        print("\n--- Lovasz theta of H^c (minrk_R(H^c) >= ceil(theta(H^c))) ---")
        for name, A in [("Grotzsch", A_gr), ("Chvatal", A_ch), ("Clebsch", A_cl)]:
            n = len(A)
            # Complement graph G = H^c has edges where ~A (off-diag); non-edges where A!
            # Lovasz theta(G): max sum_{i,j} X_{ij} s.t. X >= 0 (PSD), tr(X) = 1, X_{ij} = 0 on edges of G (= non-edges of H)
            X = cp.Variable((n, n), symmetric=True)
            constraints = [X >> 0, cp.trace(X) == 1]
            for i in range(n):
                for j in range(i + 1, n):
                    if not A[i, j]:  # edge of G = H^c
                        constraints.append(X[i, j] == 0)
            prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
            prob.solve(solver=cp.CLARABEL)
            print(f"  theta({name}^c) = {prob.value:.6f}")
    except Exception as e:
        print("cvxpy skipped:", e)


if __name__ == "__main__":
    main()
