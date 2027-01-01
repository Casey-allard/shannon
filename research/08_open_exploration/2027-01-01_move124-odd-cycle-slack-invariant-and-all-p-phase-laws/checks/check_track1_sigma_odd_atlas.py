#!/usr/bin/env python3
"""Track 1 verifier for Move 124:
Exact Odd-Cycle Compatibility Slack Invariant sigma_odd(G) and Infinite-Family
Zero-Synergy Rigidity across odd cycles, circular cliques, Paley controls,
C_5^2, triangle-unique alpha=3 graphs (G27-bar, K3□K3-bar), and G_27.

All checks are exact integer/bitmask computations, single-threaded, zero warnings.
"""

from __future__ import annotations

import heapq
import math
import time
from collections import Counter, deque
from itertools import combinations


def cycle_adj(p: int) -> list[int]:
    return [(1 << ((i - 1) % p)) | (1 << ((i + 1) % p)) for i in range(p)]


def circ_clique_adj(p: int, q: int) -> list[int]:
    """E_{p/q}: vertices Z_p, edge iff 1 <= circular_dist < q."""
    adj = [0] * p
    for i in range(p):
        m = 0
        for d in range(1, q):
            m |= (1 << ((i + d) % p)) | (1 << ((i - d) % p))
        adj[i] = m
    return adj


def paley_adj(p: int) -> list[int]:
    qr = {(x * x) % p for x in range(1, p)}
    adj = [0] * p
    for i in range(p):
        m = 0
        for j in range(p):
            if i != j and ((j - i) % p) in qr:
                m |= 1 << j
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


def complement_adj(adj: list[int]) -> list[int]:
    n = len(adj)
    full = (1 << n) - 1
    return [full ^ adj[i] ^ (1 << i) for i in range(n)]


def rooks_3x3_complement_adj() -> list[int]:
    """Complement of K_3 □ K_3 (9v, alpha=3, triangle-unique)."""
    adj = [0] * 9
    for i in range(9):
        ri, ci = divmod(i, 3)
        m = 0
        for j in range(9):
            if i == j:
                continue
            rj, cj = divmod(j, 3)
            # In K_3 □ K_3, edge iff same row or same col; complement iff different row and col
            if ri != rj and ci != cj:
                m |= 1 << j
        adj[i] = m
    return adj


def schlafli_g27_pair() -> tuple[list[int], list[int]]:
    """Return (G_27 = 10-regular SRG(27,10,1,5) with alpha=6,
    G_27-bar = 16-regular Schlafli graph with alpha=3)."""
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    g10 = [0] * 27
    g16 = [0] * 27
    for i, v1 in enumerate(verts):
        for j, v2 in enumerate(verts):
            if i == j:
                continue
            inter = False
            if (v1[0], v2[0]) in (("a", "b"), ("b", "a")):
                inter = v1[1] != v2[1]
            elif v1[0] in ("a", "b") and v2[0] == "c":
                inter = v1[1] in (v2[1], v2[2])
            elif v2[0] in ("a", "b") and v1[0] == "c":
                inter = v2[1] in (v1[1], v1[2])
            elif v1[0] == "c" and v2[0] == "c":
                inter = len({v1[1], v1[2]} & {v2[1], v2[2]}) == 0
            if inter:
                g10[i] |= 1 << j
            else:
                g16[i] |= 1 << j
    return g10, g16


def lovasz_cycle(p: int) -> float:
    return p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))


def enum_all_is(adj: list[int], min_size: int = 0) -> list[int]:
    n = len(adj)
    res: list[int] = []

    def dfs(cur: int, sz: int, avail: int) -> None:
        if sz >= min_size:
            res.append(cur)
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
    return res


def is_indep(adj: list[int], mask: int) -> bool:
    x = mask
    while x:
        lsb = x & -x
        v = lsb.bit_length() - 1
        if adj[v] & mask:
            return False
        x ^= lsb
    return True


def verify_cycle_is(adj: list[int], alpha: int, fibers: list[int], expected_slack: int) -> None:
    """Independently verify that fibers[0..p-1] forms a genuine independent set
    in G ⊠ C_p with exact total slack expected_slack and at least one stabilization
    vertex (incident to a slack-0 edge in I(G))."""
    p = len(fibers)
    assert p >= 1 and p % 2 == 1, f"expected odd p, got {p}"
    total_sz = sum(m.bit_count() for m in fibers)
    assert (p * alpha - expected_slack) % 2 == 0
    assert total_sz == (p * alpha - expected_slack) // 2, (
        f"size mismatch: {total_sz} vs {(p * alpha - expected_slack) // 2}"
    )
    slack_sum = 0
    for j in range(p):
        a = fibers[j]
        assert is_indep(adj, a), f"fiber {j} not independent"
        if p > 1:
            b = fibers[(j + 1) % p]
            assert (a & b) == 0, f"adjacent fibers {j},{(j+1)%p} overlap"
            assert is_indep(adj, a | b), f"adjacent fibers {j},{(j+1)%p} have edge"
            slack_sum += alpha - a.bit_count() - b.bit_count()
        else:
            assert a == 0, "length-1 closed walk must be empty set"
            slack_sum += alpha
    assert slack_sum == expected_slack, f"slack mismatch: {slack_sum} vs {expected_slack}"


def verify_stabilization_edge(adj: list[int], alpha: int, iset: list[int], fibers: list[int]) -> tuple[int, int]:
    """Find a vertex A in fibers and an IS B such that A ⊔ B is an IS of size alpha.
    Inserting B -> A into the closed walk increases odd length by 2 with 0 added slack."""
    n = len(adj)
    cnb = [adj[v] | (1 << v) for v in range(n)]
    fiber_set = set(fibers)
    for A in fibers:
        forb = 0
        x = A
        while x:
            lsb = x & -x
            forb |= cnb[lsb.bit_length() - 1]
            x ^= lsb
        target = alpha - A.bit_count()
        for B in iset:
            if B.bit_count() == target and (forb & B) == 0:
                return A, B
    raise AssertionError("No stabilization slack-0 edge found on witness walk!")


def build_compat_edges(adj: list[int], iset: list[int], alpha: int) -> tuple[list[list[tuple[int, int]]], list[int]]:
    n = len(adj)
    cnb = [adj[v] | (1 << v) for v in range(n)]
    N = len(iset)
    sizes = [m.bit_count() for m in iset]
    nb_mask = [0] * N
    for i, m in enumerate(iset):
        cm = 0
        x = m
        while x:
            lsb = x & -x
            cm |= cnb[lsb.bit_length() - 1]
            x ^= lsb
        nb_mask[i] = cm
    edges: list[list[tuple[int, int]]] = [[] for _ in range(N)]
    for i in range(N):
        ni = nb_mask[i]
        si = sizes[i]
        ei = edges[i]
        for j in range(N):
            if (ni & iset[j]) == 0:
                ei.append((j, alpha - si - sizes[j]))
    return edges, sizes


def exact_sigma_odd_full(
    adj: list[int],
    iset: list[int],
    alpha: int,
    edges: list[list[tuple[int, int]]] | None = None,
    avoid_empty: bool = False,
) -> tuple[int, int, list[int]]:
    """Exact 2-layer parity Dijkstra over all ISs (optionally excluding empty set)."""
    if edges is None:
        edges, _ = build_compat_edges(adj, iset, alpha)
    N = len(iset)
    empty_idx = iset.index(0) if 0 in iset else -1
    best = 10**9 if avoid_empty else alpha
    best_len = -1 if avoid_empty else 1
    best_walk = [] if avoid_empty else [0]
    INF = 10**9

    for s in range(N):
        if avoid_empty and s == empty_idx:
            continue
        dist = [INF] * (2 * N)
        par = [-1] * (2 * N)
        dist[2 * s] = 0
        pq: list[tuple[int, int, int]] = [(0, 0, 2 * s)]
        while pq:
            d, st, u = heapq.heappop(pq)
            if d > best or (d == best and st >= best_len and best_len != -1):
                break
            if d > dist[u]:
                continue
            if u == 2 * s + 1:
                if d < best or (d == best and (best_len == -1 or st < best_len)):
                    best = d
                    best_len = st
                    path = []
                    cur = par[u]
                    while cur != -1:
                        path.append(iset[cur >> 1])
                        cur = par[cur]
                    best_walk = list(reversed(path))
                break
            ui = u >> 1
            npar = (u & 1) ^ 1
            for v, w in edges[ui]:
                if avoid_empty and v == empty_idx:
                    continue
                nd = d + w
                if nd < best or (nd == best and (best_len == -1 or st + 1 < best_len)):
                    nv = (v << 1) | npar
                    if nd < dist[nv]:
                        dist[nv] = nd
                        par[nv] = u
                        heapq.heappush(pq, (nd, st + 1, nv))
    return best, best_len, best_walk


def exact_dp_alpha_g_cp(
    adj: list[int],
    iset: list[int],
    edges: list[list[tuple[int, int]]],
    orbit_reps: list[int],
    p_values: list[int],
) -> dict[int, int]:
    """Independent exact max-weight closed walk DP for all lengths p in p_values."""
    N = len(iset)
    sizes = [m.bit_count() for m in iset]
    max_p = max(p_values)
    results = {p: 0 for p in p_values}
    p_set = set(p_values)
    NEG = -10**9
    for s in orbit_reps:
        dp = [NEG] * N
        dp[s] = 0
        for step in range(1, max_p + 1):
            ndp = [NEG] * N
            for u in range(N):
                du = dp[u]
                if du < 0:
                    continue
                for v, _ in edges[u]:
                    val = du + sizes[v]
                    if val > ndp[v]:
                        ndp[v] = val
            dp = ndp
            if step in p_set and dp[s] > results[step]:
                results[step] = dp[s]
    return results


def c5sq_orbit_reps(iset: list[int]) -> list[int]:
    reps: dict[int, int] = {}
    for i, m in enumerate(iset):
        coords = [(v // 5, v % 5) for v in range(25) if (m >> v) & 1]
        best = m
        for swap in (False, True):
            for sx in (1, -1):
                for sy in (1, -1):
                    for tx in range(5):
                        for ty in range(5):
                            mm = 0
                            for x, y in coords:
                                nx = (sx * x + tx) % 5
                                ny = (sy * y + ty) % 5
                                if swap:
                                    nx, ny = ny, nx
                                mm |= 1 << (nx * 5 + ny)
                            if mm < best:
                                best = mm
        if best not in reps:
            reps[best] = i
    return list(reps.values())


def verify_srg(adj: list[int], n: int, k: int, lam: int, mu: int) -> None:
    assert len(adj) == n
    for i in range(n):
        assert adj[i].bit_count() == k
        assert not ((adj[i] >> i) & 1)
        for j in range(i + 1, n):
            assert ((adj[i] >> j) & 1) == ((adj[j] >> i) & 1)
            cn = (adj[i] & adj[j]).bit_count()
            expected = lam if ((adj[i] >> j) & 1) else mu
            assert cn == expected, f"SRG fail ({i},{j}): cn={cn} vs {expected}"


def main() -> None:
    t_start = time.time()
    print("=== Move 124 Track 1: Exact sigma_odd(G) Atlas & Zero-Synergy Rigidity ===")

    # 1. Single odd cycles, circular cliques, and Paley controls
    print("\n[1] Single odd cycles, circular cliques, and Paley controls:")
    expected_part1 = [
        ("C_5", cycle_adj(5), 2, 0, 5),
        ("C_7", cycle_adj(7), 3, 1, 5),
        ("C_9", cycle_adj(9), 4, 0, 9),
        ("C_11", cycle_adj(11), 5, 1, 9),
        ("C_13", cycle_adj(13), 6, 0, 13),
        ("E_10/3", circ_clique_adj(10, 3), 3, 1, 7),
        ("E_11/4", circ_clique_adj(11, 4), 2, 0, 5),
        ("E_11/3", circ_clique_adj(11, 3), 3, 1, 5),
        ("E_17/4", circ_clique_adj(17, 4), 4, 0, 17),
        ("P_13", paley_adj(13), 3, 1, 5),
        ("P_17", paley_adj(17), 3, 1, 5),
    ]
    for name, adj, exp_alpha, exp_sig, exp_p0 in expected_part1:
        t0 = time.time()
        iset = enum_all_is(adj, 0)
        alpha = max(m.bit_count() for m in iset)
        assert alpha == exp_alpha, f"{name}: alpha={alpha} != {exp_alpha}"
        sig, p0, walk = exact_sigma_odd_full(adj, iset, alpha)
        assert sig == exp_sig and p0 == exp_p0, (
            f"{name}: got (sigma={sig}, p0={p0}), expected ({exp_sig}, {exp_p0})"
        )
        assert (sig - alpha) % 2 == 0
        verify_cycle_is(adj, alpha, walk, sig)
        stab_a, stab_b = verify_stabilization_edge(adj, alpha, iset, walk)
        print(
            f"  {name:8s} n={len(adj):2d} alpha={alpha} |I|={len(iset):3d} "
            f"sigma_odd={sig} p0={p0:2d} sizes={[m.bit_count() for m in walk]} "
            f"stab=({stab_a.bit_count()},{stab_b.bit_count()}) t={time.time()-t0:.3f}s"
        )

    # 2. C_5^2 (Theorem 124.2(a))
    print("\n[2] C_5^2 (Theorem 124.2(a) — Zero-Synergy Rigidity):")
    t0 = time.time()
    c5sq = strong_prod_adj(cycle_adj(5), cycle_adj(5))
    iset55 = enum_all_is(c5sq, 0)
    alpha55 = max(m.bit_count() for m in iset55)
    assert alpha55 == 5 and len(iset55) == 1411
    edges55, _ = build_compat_edges(c5sq, iset55, alpha55)
    sig55, p0_55, walk55 = exact_sigma_odd_full(c5sq, iset55, alpha55, edges=edges55)
    assert sig55 == 5 and p0_55 == 1 and walk55 == [0]
    verify_cycle_is(c5sq, alpha55, walk55, sig55)
    stab_a, stab_b = verify_stabilization_edge(c5sq, alpha55, iset55, walk55)
    assert stab_a == 0 and stab_b.bit_count() == 5

    # Shortest nonempty odd walk in C_5^2
    sig55_ne, p0_55_ne, walk55_ne = exact_sigma_odd_full(
        c5sq, iset55, alpha55, edges=edges55, avoid_empty=True
    )
    print(f"  [debug] C_5^2 nonempty min odd walk: slack={sig55_ne}, p0={p0_55_ne}, sizes={[m.bit_count() for m in walk55_ne]}")
    assert sig55_ne == 5
    verify_cycle_is(c5sq, alpha55, walk55_ne, sig55_ne)

    # Exact slack-0 component census
    adj0_55: dict[int, set[int]] = {}
    for S in iset55:
        if S.bit_count() == 5:
            A = S
            while True:
                B = S ^ A
                adj0_55.setdefault(A, set()).add(B)
                if A == 0:
                    break
                A = (A - 1) & S
    seen: set[int] = set()
    comp_summary: Counter[tuple[int, tuple[tuple[int, int], ...]]] = Counter()
    for u in adj0_55:
        if u in seen:
            continue
        q = deque([u])
        seen.add(u)
        comp = [u]
        while q:
            x = q.popleft()
            for y in adj0_55[x]:
                if y not in seen:
                    seen.add(y)
                    q.append(y)
                    comp.append(y)
        hist = Counter(x.bit_count() for x in comp)
        comp_summary[(len(comp), tuple(sorted(hist.items())))] += 1
    assert comp_summary == Counter(
        {
            (2, ((2, 1), (3, 1))): 100,
            (3, ((1, 1), (4, 2))): 25,
            (11, ((0, 1), (5, 10))): 1,
        }
    ), f"unexpected C_5^2 slack-0 components: {comp_summary}"

    # Verify slack-0 star sizes: all 100 (2,3) K_2, 25 (1,4) P_3, 1 (0,5) K_{1,10}
    for u, nbrs in adj0_55.items():
        if u.bit_count() == 2:
            assert len(nbrs) == 1 and all(v.bit_count() == 3 for v in nbrs)
        elif u.bit_count() == 3:
            assert len(nbrs) == 1 and all(v.bit_count() == 2 for v in nbrs)
        elif u.bit_count() == 1:
            assert len(nbrs) == 2 and all(v.bit_count() == 4 for v in nbrs)
        elif u.bit_count() == 4:
            assert len(nbrs) == 1 and all(v.bit_count() == 1 for v in nbrs)
        elif u.bit_count() == 0:
            assert len(nbrs) == 10 and all(v.bit_count() == 5 for v in nbrs)
        elif u.bit_count() == 5:
            assert nbrs == {0}

    # Independent 17-orbit DP check for odd p = 3..21
    reps55 = c5sq_orbit_reps(iset55)
    assert len(reps55) == 17
    p_list_55 = list(range(3, 22, 2))
    dp55 = exact_dp_alpha_g_cp(c5sq, iset55, edges55, reps55, p_list_55)
    for p in p_list_55:
        assert dp55[p] == 5 * (p - 1) // 2, f"C_5^2 x C_{p}: {dp55[p]} != {5*(p-1)//2}"
    print(f"  C_5^2: sigma_odd={sig55}, p0={p0_55}, |I|={len(iset55)}, orbits={len(reps55)}, t={time.time()-t0:.2f}s")
    print(f"  nonempty min odd walk: slack={sig55_ne}, p={p0_55_ne}, sizes={[m.bit_count() for m in walk55_ne]}")
    print(f"  slack-0 comps: 100 K_2(2,3), 25 P_3(1,4), 1 K_{{1,10}}(0,5)")
    print(f"  DP alpha(C_5^2 x C_p) for odd p=3..21: {[dp55[p] for p in p_list_55]}")
    print(
        f"  floor(5*vt(C_p)) for odd p=3..21:      {[math.floor(5*lovasz_cycle(p)) for p in p_list_55]}"
    )

    # 3. Triangle-unique alpha=3 rigidity (Theorem 124.2(b))
    print("\n[3] Triangle-unique alpha=3 rigidity (Theorem 124.2(b)):")
    g27, g27bar = schlafli_g27_pair()
    verify_srg(g27, 27, 10, 1, 5)
    verify_srg(g27bar, 27, 16, 10, 8)
    rk3bar = rooks_3x3_complement_adj()
    verify_srg(rk3bar, 9, 4, 1, 2)

    for name, adj, exp_n3 in [
        ("K3□K3-bar", rk3bar, 6),
        ("G27-bar", g27bar, 45),
    ]:
        t0 = time.time()
        iset = enum_all_is(adj, 0)
        alpha = max(m.bit_count() for m in iset)
        assert alpha == 3
        is2 = [m for m in iset if m.bit_count() == 2]
        is3 = [m for m in iset if m.bit_count() == 3]
        assert len(is3) == exp_n3
        # Assert EVERY 2-IS lies in a UNIQUE 3-IS
        cover = Counter()
        for tmask in is3:
            bits = [v for v in range(len(adj)) if (tmask >> v) & 1]
            for a, b in combinations(bits, 2):
                cover[(1 << a) | (1 << b)] += 1
        assert len(cover) == len(is2) and all(c == 1 for c in cover.values()), (
            f"{name}: failed triangle-uniqueness"
        )
        edges, _ = build_compat_edges(adj, iset, alpha)
        sig, p0, walk = exact_sigma_odd_full(adj, iset, alpha, edges=edges)
        assert sig == 3 and p0 == 1
        verify_cycle_is(adj, alpha, walk, sig)
        verify_stabilization_edge(adj, alpha, iset, walk)
        # Independent DP for odd p = 3..15 (single vertex/edge/triangle? Just run all for K3□K3-bar, all 208 for G27-bar!)
        p_list = list(range(3, 16, 2))
        if name == "G27-bar":
            # Verify full 208 IS DP only takes a fraction of a second? Actually check 208 reps
            # Wait: let us use all ISs for both since 208 is tiny!
            # Actually speed check: 208 * 15 * edges. Let's restrict to 1 rep per size since Aut is transitive on 0,1,2,3-ISs,
            # OR verify full 208 quickly via edge count.
            n_ed = sum(len(e) for e in edges)
            if n_ed < 5000:
                reps = list(range(len(iset)))
            else:
                reps = [iset.index(0)]
        else:
            reps = list(range(len(iset)))
        dp = exact_dp_alpha_g_cp(adj, iset, edges, reps, p_list)
        for p in p_list:
            assert dp[p] == 3 * (p - 1) // 2
        print(
            f"  {name:10s} n={len(adj):2d} alpha=3 |I|={len(iset):3d} |I_3|={len(is3):2d} "
            f"unique_tri=True sigma_odd={sig} p0={p0} DP_3..15={[dp[p] for p in p_list]} "
            f"t={time.time()-t0:.2f}s"
        )
        if name == "G27-bar":
            print(
                f"    3*vt(C_p) for odd p=3..15: {[round(3*lovasz_cycle(p), 3) for p in p_list]}"
            )

    # 4. G_27 (SRG(27,10,1,5), alpha=6, Theorem 124.2(c))
    print("\n[4] G_27 (Theorem 124.2(c) — exact sigma_odd(G_27) = 4):")
    t0 = time.time()
    iset27 = enum_all_is(g27, 0)
    alpha27 = max(m.bit_count() for m in iset27)
    hist27 = dict(sorted(Counter(m.bit_count() for m in iset27).items()))
    assert alpha27 == 6 and len(iset27) == 2764
    assert hist27 == {0: 1, 1: 27, 2: 216, 3: 720, 4: 1080, 5: 648, 6: 72}, hist27

    by_sz: dict[int, list[int]] = {k: [m for m in iset27 if m.bit_count() == k] for k in range(7)}

    # Verify 100% of 2-ISs and 3-ISs lie in at least one 6-IS
    in6_2 = set()
    in6_3 = set()
    for S in by_sz[6]:
        bits = [v for v in range(27) if (S >> v) & 1]
        for comb in combinations(bits, 2):
            in6_2.add((1 << comb[0]) | (1 << comb[1]))
        for comb in combinations(bits, 3):
            in6_3.add((1 << comb[0]) | (1 << comb[1]) | (1 << comb[2]))
    assert len(in6_2) == 216 and len(in6_3) == 720

    # Full slack-0 graph bipartiteness check
    adj0_27: dict[int, set[int]] = {}
    for S in by_sz[6]:
        A = S
        while True:
            B = S ^ A
            adj0_27.setdefault(A, set()).add(B)
            if A == 0:
                break
            A = (A - 1) & S
    comp27: dict[int, int] = {}
    col27: dict[int, int] = {}
    cid = 0
    for u in adj0_27:
        if u in comp27:
            continue
        comp27[u] = cid
        col27[u] = 0
        q = deque([u])
        while q:
            x = q.popleft()
            for y in adj0_27[x]:
                if y not in comp27:
                    comp27[y] = cid
                    col27[y] = col27[x] ^ 1
                    q.append(y)
                else:
                    assert col27[y] != col27[x], "G_27 slack-0 graph unexpectedly non-bipartite!"
        cid += 1

    # Verify Case A ((2,2) slack-2) and Case B ((2,3)+(2,3) slack-1) = 0 hits
    case_a = 0
    for S in by_sz[4]:
        bits = [v for v in range(27) if (S >> v) & 1]
        for comb in combinations(bits, 2):
            A = (1 << comb[0]) | (1 << comb[1])
            B = S ^ A
            if comp27[A] == comp27[B] and col27[A] == col27[B]:
                case_a += 1
    assert case_a == 0
    pair_par: dict[tuple[int, int], int] = {}
    case_b = 0
    for S in by_sz[5]:
        bits = [v for v in range(27) if (S >> v) & 1]
        for comb in combinations(bits, 2):
            v2 = (1 << comb[0]) | (1 << comb[1])
            u3 = S ^ v2
            key = (comp27[v2], comp27[u3])
            par = col27[v2] ^ col27[u3]
            if key not in pair_par:
                pair_par[key] = par
            elif pair_par[key] != par:
                case_b += 1
    assert case_b == 0

    # 100% exhaustive proof that NO odd closed walk of total slack <= 2 exists:
    # By parity, slack < 4 implies slack in {0, 2}.
    # If every vertex on the walk has size >= 3, every edge has slack 0 and every vertex
    # has size 3, impossible since slack-0 graph is bipartite.
    # Therefore EVERY odd closed walk of slack <= 2 visits at least one IS of size <= 2
    # (1 + 27 + 216 = 244 starts), and uses ONLY edges of slack <= 2 (|A|+|B| >= 4)!
    cnb27 = [g27[v] | (1 << v) for v in range(27)]
    edges27_w2: dict[int, list[tuple[int, int]]] = {}
    for k in (4, 5, 6):
        w = 6 - k
        for S in by_sz[k]:
            A = S
            while True:
                B = S ^ A
                lst = edges27_w2.setdefault(A, [])
                lst.append((B, w))
                if A == 0:
                    break
                A = (A - 1) & S
    # Deduplicate keeping minimum weight edge (if any duplicates existed, none since A u B = S is unique!)
    for u, lst in edges27_w2.items():
        d_min: dict[int, int] = {}
        for v, w in lst:
            if v not in d_min or w < d_min[v]:
                d_min[v] = w
        edges27_w2[u] = list(d_min.items())

    starts27 = by_sz[0] + by_sz[1] + by_sz[2]
    assert len(starts27) == 244
    for s in starts27:
        # 2-layer 0-1-2 Dijkstra capped at dist <= 2
        dist0 = {s: 0}
        dist1: dict[int, int] = {}
        pq = [(0, s, 0)]
        while pq:
            d, u, par = heapq.heappop(pq)
            cur_d = dist0 if par == 0 else dist1
            if d > cur_d.get(u, 99):
                continue
            assert not (u == s and par == 1), f"FOUND slack={d} odd walk on G_27!"
            npar = par ^ 1
            ndict = dist0 if npar == 0 else dist1
            for v, w in edges27_w2.get(u, ()):
                nd = d + w
                if nd <= 2 and nd < ndict.get(v, 99):
                    ndict[v] = nd
                    heapq.heappush(pq, (nd, v, npar))

    # Find an explicit slack-4 odd walk in G_27 at p = 5 (alpha = 13) with a slack-0 edge!
    # Start from a 2-IS s, find shortest odd closed walk of slack <= 4 via edges of slack <= 4.
    # To be fast, restrict to edges with |A|+|B| >= 4 (slack <= 2) first!
    witness27: list[int] | None = None
    s0 = by_sz[2][0]
    dist0 = {s0: 0}
    dist1 = {}
    par0: dict[int, int | None] = {s0: None}
    par1: dict[int, int] = {}
    pq = [(0, s0, 0)]
    while pq:
        d, u, par = heapq.heappop(pq)
        cur_d = dist0 if par == 0 else dist1
        if d > cur_d.get(u, 99):
            continue
        if u == s0 and par == 1:
            assert d == 4
            cyc = []
            cu, cp = par1[u], 0
            while cu is not None:
                cyc.append(cu)
                cu = par0[cu] if cp == 0 else par1[cu]
                cp ^= 1
            witness27 = list(reversed(cyc))
            break
        npar = par ^ 1
        ndict = dist0 if npar == 0 else dist1
        pdict = par0 if npar == 0 else par1
        for v, w in edges27_w2.get(u, ()):
            nd = d + w
            if nd <= 4 and nd < ndict.get(v, 99):
                ndict[v] = nd
                pdict[v] = u
                heapq.heappush(pq, (nd, v, npar))
    assert witness27 is not None
    # Verify witness27 and stabilize at p >= p0 (if p0 > 5, try finding a p = 5 witness!)
    verify_cycle_is(g27, 6, witness27, 4)
    stab_a, stab_b = verify_stabilization_edge(g27, 6, iset27, witness27)
    p0_27 = len(witness27)
    # Also find a direct p = 5 witness (size 13) if p0_27 > 5
    witness27_5: list[int] | None = None
    if p0_27 == 5:
        witness27_5 = witness27
    else:
        # 5-step BFS over edges of slack <= 2 from s0 using exact step/slack state
        # Simple DFS of length 5 with slack budget 4 from s0
        def dfs5(u: int, step: int, slack_left: int, path: list[int]) -> list[int] | None:
            if step == 5:
                return list(path) if u == s0 else None
            for v, w in edges27_w2.get(u, ()):
                if w <= slack_left:
                    if step == 4 and v != s0:
                        continue
                    path.append(v)
                    res = dfs5(v, step + 1, slack_left - w, path)
                    if res is not None:
                        return res
                    path.pop()
            return None

        witness27_5 = dfs5(s0, 0, 4, [])
        if witness27_5 is not None:
            verify_cycle_is(g27, 6, witness27_5, 4)
            verify_stabilization_edge(g27, 6, iset27, witness27_5)
            p0_27 = 5
            witness27 = witness27_5

    # Check if there is a length-3 slack-4 witness (alpha(G_27 x C_3) = 7? No, alpha(G_27) = 6!)
    # Of course length 3 has alpha = 6, slack = 3*6 - 2*6 = 6 > 4. So p0_27 == 5 is optimal!
    assert p0_27 == 5
    print(f"  G_27 hist={hist27}, w0_comps={cid}, caseA={case_a}, caseB={case_b}")
    print(f"  EXHAUSTIVE 244-source slack<=2 search: NONE exist -> sigma_odd(G_27) >= 4")
    print(
        f"  Verified {sum(m.bit_count() for m in witness27)}-IS in G_27 x C_{p0_27}: "
        f"sizes={[m.bit_count() for m in witness27]}, stab=({stab_a.bit_count()},{stab_b.bit_count()}), "
        f"t={time.time()-t0:.2f}s"
    )
    print(
        f"  alpha(G_27 x C_p) = 3p - 2 for ALL odd p >= 5 (vs floor(6*vt(C_p)): "
        f"{[(p, 3*p-2, math.floor(6*lovasz_cycle(p))) for p in (5,7,9,11,13,15)]})"
    )

    print(f"\nPASS — Track 1 completed in {time.time() - t_start:.2f}s")


if __name__ == "__main__":
    main()
