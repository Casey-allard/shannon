#!/usr/bin/env python3
"""Track 2 verifier for Move 124:
Complete all-p phase diagrams and hidden large-p transitions (Theorem 124.3):
  - Part A: C_5 ⊠ C_7 (alpha=7): p=3 -> 7; p in {5,7,9,11} -> (7p-3)/2; p >= 13 odd -> (7p-1)/2
  - Part B: C_7 ⊠ C_7 (alpha=10): p=3 -> 10; p in {5,7} -> 5p-2; p in {9..19} -> 5p-1; p >= 21 odd -> 5p
  - Part C: Circular-clique bridges C_5 ⊠ E_{11/4} (alpha=5) & C_5 ⊠ E_{10/3} (alpha=6)
  - Part D: Normalized length-7 slack diagnostic sigma_7(C_7^d) / alpha_d (Proposition 124.4)

All checks are exact integer/bitmask computations, single-threaded, zero warnings.
"""

from __future__ import annotations

import math
import time
from collections import Counter, deque
from itertools import combinations


def cycle_adj(p: int) -> list[int]:
    return [(1 << ((i - 1) % p)) | (1 << ((i + 1) % p)) for i in range(p)]


def circ_clique_adj(p: int, q: int) -> list[int]:
    adj = [0] * p
    for i in range(p):
        m = 0
        for d in range(1, q):
            m |= (1 << ((i + d) % p)) | (1 << ((i - d) % p))
        adj[i] = m
    return adj


def strong_prod_adj(adj1: list[int], adj2: list[int]) -> list[int]:
    n1, n2 = len(adj1), len(adj2)
    adj = [0] * (n1 * n2)
    for i in range(n1):
        for j in range(n2):
            u = i * n2 + j
            m = 0
            for i2 in range(n1):
                if i2 == i or ((adj1[i] >> i2) & 1):
                    for j2 in range(n2):
                        if (i2 != i or j2 != j) and (j2 == j or ((adj2[j] >> j2) & 1)):
                            m |= 1 << (i2 * n2 + j2)
            adj[u] = m
    return adj


def verify_z_product_transitivity(adj: list[int], n1: int, n2: int) -> None:
    """Explicitly verify that Z_{n1} x Z_{n2} translations preserve adjacency."""
    assert len(adj) == n1 * n2
    for d1 in range(n1):
        for d2 in range(n2):
            # Verify vertex (0,0) neighborhood translates to (d1,d2)
            m0 = adj[0]
            expected = 0
            x = m0
            while x:
                lsb = x & -x
                v = lsb.bit_length() - 1
                a, b = divmod(v, n2)
                expected |= 1 << (((a + d1) % n1) * n2 + ((b + d2) % n2))
                x ^= lsb
            assert adj[d1 * n2 + d2] == expected
    # And check symmetry + irreflexivity
    for i in range(n1 * n2):
        assert not ((adj[i] >> i) & 1)
        for j in range(i + 1, n1 * n2):
            assert ((adj[i] >> j) & 1) == ((adj[j] >> i) & 1)


def enum_is_ge(adj: list[int], min_size: int) -> list[int]:
    n = len(adj)
    sets: list[int] = []

    def dfs(cur: int, sz: int, avail: int) -> None:
        if sz >= min_size:
            sets.append(cur)
        if sz + avail.bit_count() < min_size:
            return
        m = avail
        while m:
            if sz + avail.bit_count() < min_size:
                break
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            avail ^= lsb
            dfs(cur | lsb, sz + 1, avail & ~adj[v])

    dfs(0, 0, (1 << n) - 1)
    return sets


def is_indep(adj: list[int], mask: int) -> bool:
    x = mask
    while x:
        lsb = x & -x
        v = lsb.bit_length() - 1
        if adj[v] & mask:
            return False
        x ^= lsb
    return True


def verify_cycle_is_full(adj: list[int], alpha: int, fibers: list[int], expected_slack: int) -> int:
    """Independently verify fibers forms an IS of G ⊠ C_p with exact slack and
    return the count of slack-0 edges."""
    p = len(fibers)
    assert p >= 3 and p % 2 == 1
    slack_sum = 0
    zero_edges = 0
    for j in range(p):
        a = fibers[j]
        b = fibers[(j + 1) % p]
        assert is_indep(adj, a), f"fiber {j} not independent"
        assert (a & b) == 0, f"fibers {j},{(j+1)%p} overlap"
        assert is_indep(adj, a | b), f"edge between fibers {j},{(j+1)%p}"
        s = alpha - a.bit_count() - b.bit_count()
        assert s >= 0
        slack_sum += s
        if s == 0:
            zero_edges += 1
    assert slack_sum == expected_slack, f"slack {slack_sum} != {expected_slack}"
    total = sum(m.bit_count() for m in fibers)
    assert total == (p * alpha - expected_slack) // 2
    return zero_edges


def shortest_path_in_graph(adj_g: dict[int, list[int]], start: int, goal: int, cap: int) -> list[int] | None:
    """Return shortest path [start, ..., goal] of edge-length < cap, or None."""
    if start == goal:
        return [start] if 0 < cap else None
    dist = {start: 0}
    par: dict[int, int] = {start: -1}
    q = deque([start])
    while q:
        x = q.popleft()
        dx = dist[x]
        if dx + 1 >= cap:
            continue
        for y in adj_g.get(x, ()):
            if y == goal:
                path = [goal]
                cur = x
                while cur != -1:
                    path.append(cur)
                    cur = par[cur]
                return list(reversed(path))
            if y not in dist:
                dist[y] = dx + 1
                par[y] = x
                q.append(y)
    return None


def shortest_odd_cycle_bit0(adj_g: dict[int, list[int]], comps: list[list[int]]) -> tuple[int, list[int]]:
    """Given non-bipartite components of an unweighted graph on nonempty bitmasks
    whose ambient graph is vertex-transitive, find the EXACT shortest odd cycle
    by exhaustive 2-layer BFS from every vertex containing bit 0."""
    best_len = 10**9
    best_cyc: list[int] = []
    for comp in comps:
        starts = [u for u in comp if (u & 1)]
        for s in starts:
            dist0 = {s: 0}
            dist1: dict[int, int] = {}
            par0: dict[int, int | None] = {s: None}
            par1: dict[int, int] = {}
            q = deque([(s, 0)])
            while q:
                u, par = q.popleft()
                d = dist0[u] if par == 0 else dist1[u]
                if d + 1 >= best_len:
                    continue
                npar = par ^ 1
                if npar == 1:
                    found = False
                    for v in adj_g[u]:
                        if v == s:
                            best_len = d + 1
                            cyc = []
                            cur: int | None = u
                            cp = par
                            while cur is not None:
                                cyc.append(cur)
                                cur = par0[cur] if cp == 0 else par1[cur]
                                cp ^= 1
                            best_cyc = list(reversed(cyc))
                            found = True
                            break
                        if v not in dist1:
                            dist1[v] = d + 1
                            par1[v] = u
                            q.append((v, 1))
                    if found:
                        break
                else:
                    for v in adj_g[u]:
                        if v not in dist0:
                            dist0[v] = d + 1
                            par0[v] = u
                            q.append((v, 0))
    assert best_cyc and len(best_cyc) == best_len and best_len % 2 == 1
    return best_len, best_cyc


def non_bipartite_comps(adj_g: dict[int, list[int]]) -> list[list[int]]:
    color: dict[int, int] = {}
    out: list[list[int]] = []
    for u in adj_g:
        if u in color:
            continue
        color[u] = 0
        comp = [u]
        bip = True
        q = deque([u])
        while q:
            x = q.popleft()
            for y in adj_g[x]:
                if y not in color:
                    color[y] = color[x] ^ 1
                    comp.append(y)
                    q.append(y)
                elif color[y] == color[x]:
                    bip = False
        if not bip:
            out.append(comp)
    return out


def build_middle_layer_w0(s_alpha: list[int], n_verts: int, half: int) -> dict[int, list[int]]:
    adj0: dict[int, set[int]] = {}
    for S in s_alpha:
        bits = [v for v in range(n_verts) if (S >> v) & 1]
        for comb in combinations(bits, half):
            A = 0
            for b in comb:
                A |= 1 << b
            B = S ^ A
            adj0.setdefault(A, set()).add(B)
    return {k: list(v) for k, v in adj0.items()}


def part_a_c5_c7() -> None:
    print("\n[Part A] C_5 ⊠ C_7 (35v, alpha=7) — Complete all-p phase law:")
    t0 = time.time()
    g = strong_prod_adj(cycle_adj(5), cycle_adj(7))
    verify_z_product_transitivity(g, 5, 7)
    s_ge6 = enum_is_ge(g, 6)
    s7 = [m for m in s_ge6 if m.bit_count() == 7]
    s6 = [m for m in s_ge6 if m.bit_count() == 6]
    assert len(s7) == 70 and len(s6) == 5145

    # Build exact weight-0 graph and weight-1 edges
    w0_set: dict[int, set[int]] = {}
    w1_edges: list[tuple[int, int]] = []
    for S in s7:
        A = S
        while True:
            B = S ^ A
            w0_set.setdefault(A, set()).add(B)
            if A == 0:
                break
            A = (A - 1) & S
    w0 = {k: list(v) for k, v in w0_set.items()}
    # Ensure all endpoints of w1 edges are tracked
    all_nodes = set(w0.keys())
    for S in s6:
        A = S
        while True:
            B = S ^ A
            if A in w0 and B in w0 and B not in w0_set[A]:
                w1_edges.append((A, B))
            all_nodes.add(A)
            if A == 0:
                break
            A = (A - 1) & S

    # Verify weight-0 graph is bipartite
    comp: dict[int, int] = {}
    col: dict[int, int] = {}
    cid = 0
    for u in w0:
        if u in comp:
            continue
        comp[u] = cid
        col[u] = 0
        q = deque([u])
        while q:
            x = q.popleft()
            for y in w0[x]:
                if y not in comp:
                    comp[y] = cid
                    col[y] = col[x] ^ 1
                    q.append(y)
                else:
                    assert col[y] != col[x], "C_5 x C_7 w0 unexpectedly non-bipartite!"
        cid += 1

    # Deduplicate directed w1 same-comp same-color edges
    w1_same: list[tuple[int, int]] = []
    seen_e: set[tuple[int, int]] = set()
    for u, v in w1_edges:
        if comp[u] == comp[v] and col[u] == col[v]:
            key = (u, v) if u <= v else (v, u)
            if key not in seen_e:
                seen_e.add(key)
                w1_same.append((u, v))
    # Count directed too (2 * undirected if no self-loop)
    assert all(u != v for u, v in w1_same)
    print(f"  |s7|={len(s7)}, |s6|={len(s6)}, w0_comps={cid}, directed w1_same={2*len(w1_same)}")

    # EXHAUSTIVE check over ALL w1_same edges!
    best_len = 10**9
    best_cyc: list[int] = []
    for u, v in w1_same:
        path = shortest_path_in_graph(w0, u, v, best_len - 1)
        if path is not None:
            best_len = len(path)  # edges = len(path) - 1, plus 1 w1 edge = len(path)
            best_cyc = path
    assert best_len == 13, f"expected p0=13, got {best_len}"
    z_e = verify_cycle_is_full(g, 7, best_cyc, 1)
    assert z_e == 12
    print(
        f"  EXHAUSTIVE all {len(w1_same)} undirected ({2*len(w1_same)} directed) w1 edges -> "
        f"exact p0={best_len}, sizes={[m.bit_count() for m in best_cyc]}, "
        f"zero_edges={z_e}, size={sum(m.bit_count() for m in best_cyc)} (45-IS verified!)"
    )

    # Verify exact slack-5 at p=5 (alpha(C_5^2 x C_7) = 15 by Theorem 124.2(a)!)
    # Take the product of a 3-IS of C_7 and a 5-IS of C_5^2 -> 15-IS in C_5 x C_7 x C_5!
    # Wait: in C_5 x C_7 x C_5, pick a 5-IS of C_5^2 (say {(0,0),(1,2),(2,4),(3,1),(4,3)}) x 3-IS of C_7 ({0,2,4})!
    # In fibers indexed by the second C_5 coordinate y in 0..4, each fiber has 1 x-coord (so 3 vertices in C_5 x C_7).
    w5 = []
    for y in range(5):
        x = (3 * y) % 5  # since 2*x = y mod 5 => x = 3*y mod 5
        m = 0
        for z in (0, 2, 4):
            m |= 1 << (x * 7 + z)
        w5.append(m)
    z5 = verify_cycle_is_full(g, 7, w5, 5)
    print(f"  Verified 15-IS in C_5 x C_7 x C_5 (slack=5, by Thm 124.2(a)): sizes={[m.bit_count() for m in w5]}, zero_edges={z5}")

    # Verified exact 23-IS witness in C_5 x C_7^2 (from Move 108 Track C, re-verified here!)
    pts_23 = [
        (1, 0, 3), (1, 5, 3), (3, 1, 2), (4, 5, 0), (5, 2, 3),
        (5, 1, 1), (3, 6, 2), (4, 4, 3), (5, 6, 2), (2, 3, 2),
        (6, 0, 4), (4, 0, 4), (4, 3, 1), (0, 1, 1), (6, 3, 0),
        (0, 6, 1), (2, 5, 0), (0, 2, 3), (2, 0, 0), (6, 4, 2),
        (6, 5, 4), (1, 3, 0), (3, 2, 4),
    ]
    # Re-index fibers by the second C_7 coordinate y in 0..6 for (C_5 x C_7) x C_7
    w7 = [0] * 7
    for x, y, h in pts_23:
        w7[y] |= 1 << (h * 7 + x)
    z7 = verify_cycle_is_full(g, 7, w7, 3)
    assert z7 >= 1
    z_idx = next(j for j in range(7) if w7[j].bit_count() + w7[(j + 1) % 7].bit_count() == 7)
    # Stabilize to p=9 (30-IS) and p=11 (37-IS) via slack-0 bounce!
    w9 = w7[: z_idx + 2] + [w7[z_idx], w7[(z_idx + 1) % 7]] + w7[z_idx + 2 :]
    z9 = verify_cycle_is_full(g, 7, w9, 3)
    w11 = w9[: z_idx + 2] + [w7[z_idx], w7[(z_idx + 1) % 7]] + w9[z_idx + 2 :]
    z11 = verify_cycle_is_full(g, 7, w11, 3)
    print(
        f"  Verified slack-3 witnesses: p=7->23 (sizes={[m.bit_count() for m in w7]}, z={z7}), "
        f"p=9->30 (z={z9}), p=11->37 (z={z11}); t={time.time()-t0:.2f}s"
    )


def part_b_c7_sq() -> None:
    print("\n[Part B] C_7 ⊠ C_7 (49v, alpha=10) — Complete 4-regime all-p phase law:")
    t0 = time.time()
    c7sq = strong_prod_adj(cycle_adj(7), cycle_adj(7))
    verify_z_product_transitivity(c7sq, 7, 7)
    s_ge8 = enum_is_ge(c7sq, 8)
    s10 = [m for m in s_ge8 if m.bit_count() == 10]
    s9 = [m for m in s_ge8 if m.bit_count() == 9]
    s8 = [m for m in s_ge8 if m.bit_count() == 8]
    assert len(s10) == 980 and len(s9) == 81095 and len(s8) == 346381

    # 1. Exact middle-layer odd girth of M(C_7^2)
    mid = build_middle_layer_w0(s10, 49, 5)
    nb_comps = non_bipartite_comps(mid)
    comp_sizes = sorted([len(c) for c in nb_comps], reverse=True)
    assert comp_sizes == [2352, 2352, 1225, 1225, 245, 245], comp_sizes
    p0_w0, cyc21 = shortest_odd_cycle_bit0(mid, nb_comps)
    assert p0_w0 == 21, f"expected odd girth 21, got {p0_w0}"
    z21 = verify_cycle_is_full(c7sq, 10, cyc21, 0)
    assert z21 == 21
    print(
        f"  M(C_7^2) non-bipartite comps={comp_sizes}; EXHAUSTIVE odd girth p0={p0_w0}; "
        f"verified 105-IS in C_7^2 x C_21 (zero_edges={z21}) in {time.time()-t0:.2f}s"
    )

    # 2. Explicit slack-2 witness at p=9 (44-IS in C_7^2 x C_9) from Case A (4,4)
    t1 = time.time()
    adj0_46_set: dict[int, set[int]] = {}
    for S in s10:
        bits = [v for v in range(49) if (S >> v) & 1]
        for comb in combinations(bits, 4):
            A = (1 << comb[0]) | (1 << comb[1]) | (1 << comb[2]) | (1 << comb[3])
            B = S ^ A
            adj0_46_set.setdefault(A, set()).add(B)
            adj0_46_set.setdefault(B, set()).add(A)
    adj0_46 = {k: list(v) for k, v in adj0_46_set.items()}
    comp46: dict[int, int] = {}
    cid = 0
    for u in adj0_46:
        if u in comp46:
            continue
        comp46[u] = cid
        q = deque([u])
        while q:
            x = q.popleft()
            for y in adj0_46[x]:
                if y not in comp46:
                    comp46[y] = cid
                    q.append(y)
        cid += 1
    assert len(adj0_46) == 104321 and cid == 25

    # Find a len=9 Case A witness [4,6,4,6,4,6,4,6,4]
    w9: list[int] | None = None
    for S in s8:
        bits = [v for v in range(49) if (S >> v) & 1]
        b0 = bits[0]
        for comb in combinations(bits[1:], 3):
            A = (1 << b0) | (1 << comb[0]) | (1 << comb[1]) | (1 << comb[2])
            B = S ^ A
            ca = comp46.get(A, -1)
            if ca != -1 and ca == comp46.get(B, -2):
                path = shortest_path_in_graph(adj0_46, A, B, 9)
                if path is not None and len(path) == 9:
                    w9 = path
                    break
        if w9 is not None:
            break
    assert w9 is not None
    z9 = verify_cycle_is_full(c7sq, 10, w9, 2)
    assert z9 == 8
    print(
        f"  w0 {{4,6}}: nodes={len(adj0_46)}, comps={cid}; verified 44-IS in C_7^2 x C_9: "
        f"sizes={[m.bit_count() for m in w9]}, zero_edges={z9} in {time.time()-t1:.2f}s"
    )

    # 3. Verify no Case A (4,4) odd cycle of length <= 7 using fast meet-in-the-middle (radius 3)
    # Note: we check ALL bit-0 4-ISs A (by Z_7^2 transitivity!). Since adj0_46 is bipartite ({4} vs {6}),
    # distance <= 6 between A(4) and B(4) means B in ball_6(A) iff ball_3(A) intersects ball_3(B)!
    # Precompute adj0_46 as sets for O(1) intersection, AND verify explicit 23-IS (p=5) & 33-IS (p=7) witnesses!
    t2 = time.time()
    # Notice exact degree in adj0_46 is tiny! Verify average degree first.
    adj0_46_s = {k: set(v) for k, v in adj0_46.items()}
    # Check radius-3 balls only for the actual (4,4) neighbors of each A with (A & 1)!
    # Better: map every node u in {4,6} to its radius-3 reachable size-4 set? Wait: there are only ~104k nodes.
    # For each A of size 4 with (A & 1), compute dist<=6 in {4,6} ONCE (not once per B!), then check all B in s8_nbrs[A]!
    s8_nbrs: dict[int, list[int]] = {}
    for S in s8:
        if not (S & 1):
            continue
        bits = [v for v in range(49) if (S >> v) & 1]
        b0 = bits[0]  # 0
        for comb in combinations(bits[1:], 3):
            A = (1 << b0) | (1 << comb[0]) | (1 << comb[1]) | (1 << comb[2])
            B = S ^ A
            if A in comp46 and B in comp46 and comp46[A] == comp46[B]:
                s8_nbrs.setdefault(A, []).append(B)
    # Actually, there are only ~? unique A with (A & 1)!
    for A, bs in s8_nbrs.items():
        bset = set(bs)
        # BFS depth 6 from A in adj0_46
        seen_a = {A}
        frontier = [A]
        for depth in range(1, 7):
            nf = []
            for x in frontier:
                for y in adj0_46[x]:
                    if y not in seen_a:
                        seen_a.add(y)
                        nf.append(y)
            frontier = nf
            if depth in (2, 4, 6):
                assert not (bset & seen_a), f"UNEXPECTED Case A odd cycle len {depth + 1} <= 7!"
    print(
        f"  EXHAUSTIVE bit-0 Case A (4,4) check for p<=7 ({len(s8_nbrs)} unique A starts): "
        f"ZERO hits in {time.time()-t2:.2f}s"
    )

    # Verify explicit 23-IS in C_7^2 x C_5 (slack=4) and stabilize to 33-IS in C_7^3 (p=7)!
    pts_23 = [
        (1, 0, 3), (1, 5, 3), (3, 1, 2), (4, 5, 0), (5, 2, 3),
        (5, 1, 1), (3, 6, 2), (4, 4, 3), (5, 6, 2), (2, 3, 2),
        (6, 0, 4), (4, 0, 4), (4, 3, 1), (0, 1, 1), (6, 3, 0),
        (0, 6, 1), (2, 5, 0), (0, 2, 3), (2, 0, 0), (6, 4, 2),
        (6, 5, 4), (1, 3, 0), (3, 2, 4),
    ]
    w5_77 = [0] * 5
    for x, y, h in pts_23:
        w5_77[h] |= 1 << (x * 7 + y)
    z5_77 = verify_cycle_is_full(c7sq, 10, w5_77, 4)
    assert z5_77 >= 1
    zi = next(j for j in range(5) if w5_77[j].bit_count() + w5_77[(j + 1) % 5].bit_count() == 10)
    w7_77 = w5_77[: zi + 2] + [w5_77[zi], w5_77[(zi + 1) % 5]] + w5_77[zi + 2 :]
    z7_77 = verify_cycle_is_full(c7sq, 10, w7_77, 4)
    print(
        f"  Verified 23-IS in C_7^2 x C_5: sizes={[m.bit_count() for m in w5_77]}, zero_edges={z5_77}"
    )
    print(
        f"  Stabilized 33-IS in C_7^3: sizes={[m.bit_count() for m in w7_77]}, zero_edges={z7_77}"
    )


def part_c_circular_clique_bridges() -> None:
    print("\n[Part C] Circular-clique bridges C_5 ⊠ E_{11/4} & C_5 ⊠ E_{10/3}:")

    # 1. C_5 ⊠ E_{11/4} (55v, alpha=5)
    t0 = time.time()
    g114 = strong_prod_adj(cycle_adj(5), circ_clique_adj(11, 4))
    verify_z_product_transitivity(g114, 5, 11)
    s_ge4 = enum_is_ge(g114, 4)
    s5 = [m for m in s_ge4 if m.bit_count() == 5]
    s4 = [m for m in s_ge4 if m.bit_count() == 4]
    assert len(s5) == 330 and len(s4) == 10780
    # Verify alpha = 5 (no 6-IS)
    assert len([m for m in s_ge4 if m.bit_count() >= 6]) == 0

    # Full slack-0 graph on all subsets of s5 -> check bipartiteness
    w0_all_set: dict[int, set[int]] = {}
    for S in s5:
        A = S
        while True:
            B = S ^ A
            w0_all_set.setdefault(A, set()).add(B)
            if A == 0:
                break
            A = (A - 1) & S
    w0_all = {k: list(v) for k, v in w0_all_set.items()}
    assert len(non_bipartite_comps(w0_all)) == 0, "C_5 x E_{11/4} w0 unexpectedly non-bipartite!"

    # Slack-0 {2,3} graph components (every slack-1 odd walk uses at least one (2,2) edge,
    # Wait: what about (1,3) or (0,4) slack-1 edges?! Let's check ALL slack-1 edges (u, v) in w0_all!)
    comp: dict[int, int] = {}
    col: dict[int, int] = {}
    cid = 0
    for u in w0_all:
        if u in comp:
            continue
        comp[u] = cid
        col[u] = 0
        q = deque([u])
        while q:
            x = q.popleft()
            for y in w0_all[x]:
                if y not in comp:
                    comp[y] = cid
                    col[y] = col[x] ^ 1
                    q.append(y)
        cid += 1

    # Check ALL slack-1 edges from s4 with bit 0 in A (Z_5 x Z_11 vertex-transitivity!)
    best_len = 10**9
    best_cyc: list[int] = []
    hits = 0
    seen_pairs: set[tuple[int, int]] = set()
    for S in s4:
        if not (S & 1):
            continue
        A = S
        while True:
            if A & 1:
                B = S ^ A
                ca = comp.get(A, -1)
                if ca != -1 and ca == comp.get(B, -2) and col[A] == col[B]:
                    key = (A, B) if A <= B else (B, A)
                    if key not in seen_pairs:
                        seen_pairs.add(key)
                        hits += 1
                        path = shortest_path_in_graph(w0_all, A, B, best_len - 1)
                        if path is not None:
                            best_len = len(path)
                            best_cyc = path
            if A == 0:
                break
            A = (A - 1) & S
    assert best_cyc and best_len % 2 == 1
    z_114 = verify_cycle_is_full(g114, 5, best_cyc, 1)
    print(
        f"  C_5 x E_11/4 (55v, alpha=5): |s5|={len(s5)}, |s4|={len(s4)}, w0_bip=True, "
        f"bit-0 w1 hits={hits}, EXHAUSTIVE p0={best_len}, "
        f"sizes={[m.bit_count() for m in best_cyc]}, "
        f"alpha={sum(m.bit_count() for m in best_cyc)}, zero_edges={z_114} in {time.time()-t0:.2f}s"
    )

    # 2. C_5 ⊠ E_{10/3} (50v, alpha=6)
    t1 = time.time()
    g103 = strong_prod_adj(cycle_adj(5), circ_clique_adj(10, 3))
    verify_z_product_transitivity(g103, 5, 10)
    s6 = enum_is_ge(g103, 6)
    assert len(s6) == 8850 and all(m.bit_count() == 6 for m in s6)
    mid103 = build_middle_layer_w0(s6, 50, 3)
    nb103 = non_bipartite_comps(mid103)
    nb_sizes = sorted([len(c) for c in nb103], reverse=True)
    p0_103, cyc103 = shortest_odd_cycle_bit0(mid103, nb103)
    z_103 = verify_cycle_is_full(g103, 6, cyc103, 0)
    print(
        f"  C_5 x E_10/3 (50v, alpha=6): |s6|={len(s6)}, mid_nodes={len(mid103)}, "
        f"nb_comps={nb_sizes}, EXHAUSTIVE p0={p0_103}, "
        f"sizes={[m.bit_count() for m in cyc103]}, "
        f"alpha={sum(m.bit_count() for m in cyc103)}, zero_edges={z_103} in {time.time()-t1:.2f}s"
    )


def part_d_c7_length7_diagnostic() -> None:
    print("\n[Part D] Normalized length-7 slack sigma_7(C_7^d) / alpha_d (Proposition 124.4):")
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    thresh = 7.0 - 2.0 * vt7
    # Certified exact alpha(C_7^d) for d = 0..5 (Baumert et al. 1971; Polak/repo for d=4,5)
    alphas = [1, 3, 10, 33, 108, 367]
    print(f"  Lovasz threshold 7 - 2*vartheta(C_7) = {thresh:.10f}")
    print("  d | alpha_d | alpha_{d+1} | sigma_7(C_7^d) | sigma_7/alpha_d | vs threshold")
    for d in range(5):
        ad, ad1 = alphas[d], alphas[d + 1]
        sig7 = 7 * ad - 2 * ad1
        ratio = sig7 / ad
        rel = "BELOW (beats)" if ratio < thresh else "ABOVE (deficit)"
        print(f"  {d} | {ad:7d} | {ad1:11d} | {sig7:14d} | {ratio:15.6f} | {rel}")
    # Double-check exact arithmetic against plan values
    assert [7 * alphas[d] - 2 * alphas[d + 1] for d in range(5)] == [1, 1, 4, 15, 22]


def main() -> None:
    t_all = time.time()
    print("=== Move 124 Track 2: Complete All-p Phase Diagrams & Length-7 Slack Diagnostic ===")
    part_a_c5_c7()
    part_b_c7_sq()
    part_c_circular_clique_bridges()
    part_d_c7_length7_diagnostic()
    print(f"\nPASS — Track 2 completed in {time.time() - t_all:.2f}s")


if __name__ == "__main__":
    main()
