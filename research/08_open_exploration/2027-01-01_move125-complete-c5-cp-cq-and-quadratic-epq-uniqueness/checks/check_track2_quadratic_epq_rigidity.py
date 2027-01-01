#!/usr/bin/env python3
"""Track 2 verifier for Move 125 (Theorem 125.2):
Universal linear-subgroup uniqueness & infinite two-parameter odd-cycle slack
rigidity for E_{(q^2+1)/q}^{boxtimes 2} (all q >= 2):
  1. Exact permutation backtracking for q = 2, 3, 4, 5 (p = 5, 10, 17, 26):
     assert EXACT count 2p, 100% linear cosets y = +-q*x + c (mod p), and exact
     pairwise intersection histogram ({0: p-1, 1: p, p: 1} even q;
     {0: 3p//2-1, 2: p//2, p: 1} odd q).
  2. Exact full slack-0 component census for q = 2 (C_5^2) and q = 3 (E_{10/3}^2).
  3. Exact zero synergy alpha(E_{10/3}^2 ⊠ C_5) = 20 (K_3-window bound + explicit 20-IS).
  4. Exact Lovasz theta(E_{(q^2+1)/q}) via CLARABEL SDP (q = 2..6, N <= 37) and
     two-parameter comparison table against Theorem 125.2 bounds.

All checks single-threaded, zero warnings.
"""

from __future__ import annotations

import math
import time
from collections import Counter, deque
from itertools import combinations

import cvxpy as cp
import numpy as np


def circ_clique_adj_int(p: int, q: int) -> list[int]:
    adj = [0] * p
    for i in range(p):
        m = 0
        for d in range(1, q):
            m |= (1 << ((i + d) % p)) | (1 << ((i - d) % p))
        adj[i] = m
    return adj


def cycle_adj_int(p: int) -> list[int]:
    return [(1 << ((i - 1) % p)) | (1 << ((i + 1) % p)) for i in range(p)]


def strong_prod_adj_int(adj1: list[int], adj2: list[int]) -> list[int]:
    n1, n2 = len(adj1), len(adj2)
    adj = [0] * (n1 * n2)
    for i in range(n1):
        for j in range(n2):
            m = 0
            for i2 in range(n1):
                if i2 == i or ((adj1[i] >> i2) & 1):
                    for j2 in range(n2):
                        if (i2 != i or j2 != j) and (j2 == j or ((adj2[j] >> j2) & 1)):
                            m |= 1 << (i2 * n2 + j2)
            adj[i * n2 + j] = m
    return adj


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


def verify_epq_kq_window_hypotheses(q: int) -> None:
    p = q * q + 1
    assert math.gcd(q, p) == 1
    adj = circ_clique_adj_int(p, q)
    # Every q consecutive vertices form a K_q
    for i in range(p):
        window = [(i + k) % p for k in range(q)]
        for a in range(q):
            for b in range(a + 1, q):
                assert (adj[window[a]] >> window[b]) & 1
    # Check alpha(E_{p/q}) = q: p = q^2 + 1 has q*q + 1 vertices; q vertices spaced by q (0, q, 2q, ..., (q-1)q)
    # form a q-IS, and p/q = q + 1/q forces alpha <= floor(p/q) = q!
    is_q = [(k * q) % p for k in range(q)]
    for a in range(q):
        for b in range(a + 1, q):
            assert not ((adj[is_q[a]] >> is_q[b]) & 1)


def enum_epq_sq_max_is(q: int) -> list[tuple[int, ...]]:
    p = q * q + 1
    non_adj = [0] * p
    for y in range(p):
        m = 0
        for y2 in range(p):
            d = min((y - y2) % p, (y2 - y) % p)
            if d >= q:
                m |= 1 << y2
        non_adj[y] = m
    sols: list[tuple[int, ...]] = []
    pi = [-1] * p
    full = (1 << p) - 1

    def dfs(i: int, used: int) -> None:
        if i == p:
            sols.append(tuple(pi))
            return
        avail = full ^ used
        for k in range(1, q):
            if i - k >= 0:
                avail &= non_adj[pi[i - k]]
            if i + k >= p:
                avail &= non_adj[pi[(i + k) % p]]
        m = avail
        while m:
            lsb = m & -m
            y = lsb.bit_length() - 1
            m ^= lsb
            pi[i] = y
            dfs(i + 1, used | lsb)

    dfs(0, 0)
    return sols


def slack0_component_census(masks: list[int]) -> dict[tuple[int, tuple[tuple[int, int], ...]], int]:
    adj0: dict[int, set[int]] = {}
    for S in masks:
        A = S
        while True:
            B = S ^ A
            adj0.setdefault(A, set()).add(B)
            if A == 0:
                break
            A = (A - 1) & S
    seen: set[int] = set()
    summary: Counter[tuple[int, tuple[tuple[int, int], ...]]] = Counter()
    for u in adj0:
        if u in seen:
            continue
        seen.add(u)
        q = deque([u])
        comp = [u]
        while q:
            x = q.popleft()
            for y in adj0[x]:
                if y not in seen:
                    seen.add(y)
                    q.append(y)
                    comp.append(y)
        hist = tuple(sorted(Counter(x.bit_count() for x in comp).items()))
        summary[(len(comp), hist)] += 1
    return dict(summary)


def lovasz_circulant_epq(p: int, q: int) -> float:
    """Exact Lovasz theta of circulant E_{p/q} via dual eigenvalue SDP (N = p <= 37)."""
    # For a vertex-transitive circulant graph G on Z_p, vt(G) = p / lambda_max(I + M)
    # Wait: dual formulation: minimize t s.t. A_dual + I << t * I? No:
    # Standard dual: minimize t s.t. B_{0,0} = 1, B_{i,j} = 0 on non-edges, B - J/vt...
    # Simplest exact SDP: maximize sum_{i,j} X_{ij} s.t. Tr(X) = 1, X_{ij} = 0 on edges, X >> 0.
    # For circulant, X is circulant so reduce to p/2 scalar variables (exact!)!
    # Here p <= 37 is tiny, so standard p x p SDP via CLARABEL takes < 0.05s!
    X = cp.Variable((p, p), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    for i in range(p):
        for d in range(1, q):
            j = (i + d) % p
            constraints.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(prob.value)


def lovasz_cycle(r: int) -> float:
    return r * math.cos(math.pi / r) / (1.0 + math.cos(math.pi / r))


def main() -> None:
    t_all = time.time()
    print("=== Move 125 Track 2: Universal Linear-Subgroup Uniqueness of E_{(q^2+1)/q}^2 ===")

    # 1. Exact permutation-uniqueness for q = 2, 3, 4, 5
    print("\n[1] Exact permutation backtracking for q = 2, 3, 4, 5:")
    masks_by_q: dict[int, list[int]] = {}
    for q in (2, 3, 4, 5):
        t0 = time.time()
        p = q * q + 1
        verify_epq_kq_window_hypotheses(q)
        sols = enum_epq_sq_max_is(q)
        assert len(sols) == 2 * p, f"q={q}: got {len(sols)} != {2*p}"
        expected_cosets = {
            tuple((q * i + c) % p for i in range(p)) for c in range(p)
        } | {
            tuple((-q * i + c) % p for i in range(p)) for c in range(p)
        }
        assert len(expected_cosets) == 2 * p
        assert set(sols) == expected_cosets, f"q={q}: non-coset solution found!"

        # Pairwise intersection histogram (by symmetry, check ALL pairs!)
        s_sets = [set(enumerate(s)) for s in sols]
        for idx, si in enumerate(s_sets):
            hist = dict(sorted(Counter(len(si & sj) for sj in s_sets).items()))
            if q % 2 == 0:
                assert hist == {0: p - 1, 1: p, p: 1}, f"q={q}: bad even hist {hist}"
            else:
                assert hist == {0: (3 * p) // 2 - 1, 2: p // 2, p: 1}, f"q={q}: bad odd hist {hist}"
        if q in (2, 3):
            masks = []
            for pi in sols:
                m = 0
                for i, y in enumerate(pi):
                    m |= 1 << (i * p + y)
                masks.append(m)
            masks_by_q[q] = masks
        print(
            f"  q={q} (p={p:2d}): {len(sols):2d} = 2p max {p:2d}-ISs, 100% linear cosets, "
            f"ALL-pair overlap={hist}, t={time.time()-t0:.4f}s"
        )

    # 2. Full slack-0 component census for q = 2 (C_5^2) and q = 3 (E_{10/3}^2)
    print("\n[2] Exact full slack-0 component census (q = 2, 3):")
    t0 = time.time()
    c2 = slack0_component_census(masks_by_q[2])
    exp_c2 = {
        (2, ((2, 1), (3, 1))): 100,
        (3, ((1, 1), (4, 2))): 25,
        (11, ((0, 1), (5, 10))): 1,
    }
    assert c2 == exp_c2, c2
    print(f"  q=2 (C_5^2):    {c2} in {time.time()-t0:.3f}s")

    t0 = time.time()
    c3 = slack0_component_census(masks_by_q[3])
    exp_c3 = {
        (21, ((0, 1), (10, 20))): 1,
        (3, ((1, 1), (9, 2))): 100,
        (3, ((2, 1), (8, 2))): 50,
        (2, ((2, 1), (8, 1))): 800,
        (2, ((3, 1), (7, 1))): 2400,
        (2, ((4, 1), (6, 1))): 4200,
        (2, ((5, 2),)): 2520,
    }
    assert c3 == exp_c3, c3
    print(f"  q=3 (E_10/3^2): {c3} in {time.time()-t0:.3f}s")

    # 3. Exact zero synergy alpha(E_{10/3}^2 ⊠ C_5) = 20
    print("\n[3] Exact alpha(E_{10/3}^2 ⊠ C_5) = 20 (maximal slack 10 = alpha):")
    t0 = time.time()
    g103_c5 = strong_prod_adj_int(circ_clique_adj_int(10, 3), cycle_adj_int(5))
    s6 = enum_is_ge(g103_c5, 6)
    assert len(s6) == 8850 and all(m.bit_count() == 6 for m in s6)
    # K_3-window bound: 3 * alpha(E_{10/3}^2 ⊠ C_5) <= 10 * alpha(E_{10/3} ⊠ C_5) = 60 => <= 20
    upper = (10 * 6) // 3
    assert upper == 20
    # Construct explicit 20-IS: {(i, 3i mod 10, z) : i in Z_10, z in {0, 2}}
    pts20 = [(i, (3 * i) % 10, z) for i in range(10) for z in (0, 2)]
    assert len(pts20) == 20
    for a in range(20):
        x1, y1, z1 = pts20[a]
        for b in range(a + 1, 20):
            x2, y2, z2 = pts20[b]
            dx = min((x1 - x2) % 10, (x2 - x1) % 10)
            dy = min((y1 - y2) % 10, (y2 - y1) % 10)
            dz = min((z1 - z2) % 5, (z2 - z1) % 5)
            # In E_{10/3}, non-adj iff d >= 3; in C_5, non-adj iff d >= 2
            assert dx >= 3 or dy >= 3 or dz >= 2, f"conflict {pts20[a]} vs {pts20[b]}"
    print(f"  Verified alpha(E_10/3 ⊠ C_5) = 6 (|s6|=8850, |s7|=0) => K_3-window <= {upper}")
    print(f"  Verified explicit 20-IS in E_10/3^2 ⊠ C_5 => EXACT alpha = 20 (slack=10) in {time.time()-t0:.2f}s")

    # 4. Lovasz theta comparison table for q = 2..6
    print("\n[4] Exact Lovasz theta(E_{(q^2+1)/q}) & Theorem 125.2 slack lower bounds:")
    print("  q |  p | parity | sigma_odd >= |      vt(E) |      vt(E)^2 | vt^2 - p   | example r: bound vs floor(vt^2*vt(C_r))")
    for q in (2, 3, 4, 5, 6):
        p = q * q + 1
        vt = lovasz_circulant_epq(p, q)
        vt2 = vt * vt
        sig_lb = 3 if q % 2 == 0 else q + 1
        # Verify vt^2 >= p (with equality for q = 2, strict for q >= 3)
        assert vt2 >= p - 1e-7
        if q == 2:
            assert abs(vt2 - 5.0) < 1e-6
        else:
            assert vt2 > p + 1e-3
        r_ex = 13 if q == 2 else 7
        bnd = (p * r_ex - sig_lb) // 2
        lov_ex = math.floor(vt2 * lovasz_cycle(r_ex))
        print(
            f"  {q} | {p:2d} | {'even  ' if q%2==0 else 'odd   '} | {sig_lb:12d} | "
            f"{vt:12.6f} | {vt2:12.6f} | {vt2 - p:10.6f} | r={r_ex:2d}: {bnd:3d} vs {lov_ex:3d}"
        )

    print(f"\nPASS — Track 2 completed in {time.time() - t_all:.2f}s")


if __name__ == "__main__":
    main()
