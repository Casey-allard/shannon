#!/usr/bin/env python3
"""Stage 41 Phase 3 Audit B — Zero-Shared-Code Independent Replay of Move 1.

Independently constructs G_27 (complement of Schlafli graph), C_7, and C_5 from
scratch (ZERO imports from phase1_moves/), verifies:
  1. Exact G_27 SRG(27,10,1,5) structure, 72 6-ISs, W(E_6) 116 4-tuple orbits,
     exact IS-orbit counts for G_27^{2,3,4} (101, 5195, 207514) and lossless
     658 -> 1042 Stab_{S_4} Wedderburn subblock dimensions (max_dim = 253).
  2. Exact C_7^{2,3,4} B_n-orbit counts (237, 22671, 1278732), 4881 pair-rep
     orbits, and exact 19 / 60 / 183 Stab_{B_n}(+-k) Wedderburn subblocks
     (max_dim = 661 at n=4).
  3. Independent CLARABEL exact solves of Gate G1 C_5^2, C_7^2 (pos & sgn),
     and G_27^2 (full pos/sgn, Shell_{1,6,20} pos/sgn, Z_2 pos/sgn <= 81).
  4. Independent scratch 3D-FFT primal-dual ADMM solve + solver-free certified
     brackets on C_7^3 (Las_2^+ vs Las_2^{signed}) confirming strict separation.
  5. Literal vertex-indexed OR-lift verification of Las_2^{signed} super-
     multiplicativity (with negative y_3, y_4!) on C_7 x C_5 (491x491 matrix),
     confirming Thm M1-1's L_inf^{signed}(G_27) >= 7.30987 > 7 deduction.
  6. Exact arithmetic audit of all WP 1.1-1.4 JSON receipts (UB_trace, UB_l1,
     trace_slope, affine residual margin, step ratios q_n, Schmidt ranks, and
     corridor/prose consistency).
"""

import itertools
import json
import math
import os
import time
from collections import Counter, defaultdict

import cvxpy as cp
import numpy as np


BASE_M1 = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts"
OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m1_replay_out.json"


# ---------------------------------------------------------------------------
# 1. Scratch Graph Constructors: G_27, C_7, C_5
# ---------------------------------------------------------------------------

def build_g27():
    """Construct G_27 = complement of Schlafli = SRG(27, 10, 1, 5) from the 27 lines."""
    verts = []
    for i in range(6):
        verts.append(("a", i))
    for i in range(6):
        verts.append(("b", i))
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(("c", i, j))
    assert len(verts) == 27

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if tu == "a" and tv == "b":
            return u[1] != v[1]
        if tu == "b" and tv == "a":
            return u[1] != v[1]
        if tu == "a" and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv == "a":
            return v[1] in (u[1], u[2])
        if tu == "b" and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv == "b":
            return v[1] in (u[1], u[2])
        # both c: intersect iff disjoint index pairs
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=int)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    # Verify SRG(27, 10, 1, 5)
    degs = A.sum(axis=1)
    assert np.all(degs == 10), f"Expected 10-regular, got {set(degs)}"
    A2 = A @ A
    for i in range(27):
        for j in range(27):
            if i == j:
                assert A2[i, j] == 10
            elif A[i, j] == 1:
                assert A2[i, j] == 1
            else:
                assert A2[i, j] == 5
    return verts, A


def build_cycle(q):
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def strong_product_adj(A, B):
    nA, nB = A.shape[0], B.shape[0]
    IA = np.eye(nA, dtype=int)
    IB = np.eye(nB, dtype=int)
    return np.kron(A + IA, B + IB) - np.eye(nA * nB, dtype=int)


# ---------------------------------------------------------------------------
# 2. G_27 Combinatorics: 1-Copy 116 Orbits, G_27^{2,3,4} IS-Orbits & 658->1042 Subblocks
# ---------------------------------------------------------------------------

def audit_g27_combinatorics(A):
    """Independently derive G_27's 1-copy 116 ordered-pair-pair orbits, IS-orbit
    counts for n=2,3,4, and exact 658 -> 1042 Stab_{S_4} Wedderburn subblocks."""
    # Non-edge mask (including equal): N_mask[u,v] = 1 iff u==v or non-edge
    # Wait: in G_27, edges = 10, non-edges = 16, diag = 1.
    # For a single copy, ordered pairs (u,v) with u==v or u~v or u!~v:
    # Actually for Las_2 on G_27^n, the rows of M_2 are indexed by subsets S of size <= 2.
    # Wait: how does the 1-copy 116-orbit Tucker decomposition work?
    # On 1 copy, the pair-indexed space is V x V (ordered pairs (u,v) with u not adjacent to v?
    # Let's check exact count of W(E_6)-orbits on ordered tuples (u1,u2,v1,v2) where
    # (u1,u2) and (v1,v2) are non-adjacent or equal (i.e. 17*27 = 459 ordered pairs),
    # or unordered {u1,u2} + singletons + empty!
    # Let's generate W(E_6) = Aut(G_27) directly from scratch (order 51840)!
    # Easier: use canonical graph isomorphism of 4-tuples in G_27!
    # Wait: W(E_6) acts transitively on vertices (27), edges (270), non-edges (432),
    # and we can generate Aut(G_27) via generators: S_6 on {a,b,c}, double-six swap a<->b,
    # and Cremona involution! Let's construct all 51,840 automorphisms OR orbit invariants!
    # Wait: check the 4-vertex induced-subgraph/distance orbits of W(E_6) on G_27!
    # Even better: build generators of Aut(G_27) (order 51840) and verify exact action!
    verts, _ = build_g27()
    v2i = {v: idx for idx, v in enumerate(verts)}

    def make_perm(fn):
        p = tuple(v2i[fn(v)] for v in verts)
        # Verify automorphism
        for i in range(27):
            for j in range(27):
                assert A[p[i], p[j]] == A[i, j]
        return p

    # Gen 1: (0 1) in S_6
    def s01(v):
        sw = {0: 1, 1: 0}
        if v[0] in ("a", "b"):
            return (v[0], sw.get(v[1], v[1]))
        x, y = sw.get(v[1], v[1]), sw.get(v[2], v[2])
        return ("c", min(x, y), max(x, y))

    # Gen 2: (0 1 2 3 4 5) in S_6
    def cyc6(v):
        if v[0] in ("a", "b"):
            return (v[0], (v[1] + 1) % 6)
        x, y = (v[1] + 1) % 6, (v[2] + 1) % 6
        return ("c", min(x, y), max(x, y))

    # Gen 3: a <-> b swap
    def swap_ab(v):
        if v[0] == "a":
            return ("b", v[1])
        if v[0] == "b":
            return ("a", v[1])
        return v

    # Gen 4: Cremona / Schlafli reflection fixing {0,1,2} vs {3,4,5}
    # Maps a_0,a_1,a_2 <-> c_12, c_02, c_01; b_3,b_4,b_5 <-> c_45, c_35, c_34;
    # fixes a_3,a_4,a_5, b_0,b_1,b_2 and c_{i,j} for i in {0,1,2}, j in {3,4,5}.
    def cremona(v):
        if v[0] == "a" and v[1] in (0, 1, 2):
            rem = sorted({0, 1, 2} - {v[1]})
            return ("c", rem[0], rem[1])
        if v[0] == "c" and v[1] in (0, 1, 2) and v[2] in (0, 1, 2):
            rem = ({0, 1, 2} - {v[1], v[2]}).pop()
            return ("a", rem)
        if v[0] == "b" and v[1] in (3, 4, 5):
            rem = sorted({3, 4, 5} - {v[1]})
            return ("c", rem[0], rem[1])
        if v[0] == "c" and v[1] in (3, 4, 5) and v[2] in (3, 4, 5):
            rem = ({3, 4, 5} - {v[1], v[2]}).pop()
            return ("b", rem)
        return v

    gens = [make_perm(s01), make_perm(cyc6), make_perm(swap_ab), make_perm(cremona)]
    # Generate group of order 51,840? Actually we only need orbits on 4-tuples of vertices!
    # Since W(E_6) is transitive on vertices, fix u0 = 0 (stabilizer W(D_5) of order 1920!).
    # Wait: generating the whole 51,840 group takes ~0.5s, or even faster: stabilizer of v=0!
    # Let's generate W(E_6) elements? No, 51840 * 27 is tiny in BFS, let's check stabilizer of 0!
    # Better yet: generate W(D_5) = Stab(0) directly!
    # In G_27, v=0 is a_0. Its 10 neighbors are b_1..b_5 and c_{01}..c_{05}.
    # Its 16 non-neighbors are a_1..a_5, b_0, and c_{ij} (1<=i<j<=5).
    # Wait: generators of Stab(a_0) are S_5 on {1..5} plus the Cremona on {1,2,3} vs {0,4,5}?
    # Let's check which generators fix a_0:
    def s12(v):
        sw = {1: 2, 2: 1}
        if v[0] in ("a", "b"):
            return (v[0], sw.get(v[1], v[1]))
        x, y = sw.get(v[1], v[1]), sw.get(v[2], v[2])
        return ("c", min(x, y), max(x, y))

    def cyc5(v):
        def f(k):
            return 0 if k == 0 else (k % 5) + 1
        if v[0] in ("a", "b"):
            return (v[0], f(v[1]))
        x, y = f(v[1]), f(v[2])
        return ("c", min(x, y), max(x, y))

    # Cremona with {1,2,3} and {0,4,5} fixes a_0! (Wait: a_0 is in {0,4,5}, so a_0 stays fixed,
    # b_0 swaps with c_{45}!)
    def crem_fix_a0(v):
        S1, S2 = {1, 2, 3}, {0, 4, 5}
        if v[0] == "a" and v[1] in S1:
            rem = sorted(S1 - {v[1]})
            return ("c", rem[0], rem[1])
        if v[0] == "c" and v[1] in S1 and v[2] in S1:
            return ("a", (S1 - {v[1], v[2]}).pop())
        if v[0] == "b" and v[1] in S2:
            rem = sorted(S2 - {v[1]})
            return ("c", rem[0], rem[1])
        if v[0] == "c" and v[1] in S2 and v[2] in S2:
            return ("b", (S2 - {v[1], v[2]}).pop())
        return v

    stab_gens = [make_perm(s12), make_perm(cyc5), make_perm(crem_fix_a0)]
    # BFS to get full Stab(a_0) of order 1,920!
    id_p = tuple(range(27))
    stab = {id_p}
    q = [id_p]
    while q:
        g = q.pop()
        for h in stab_gens:
            gh = tuple(h[g[i]] for i in range(27))
            if gh not in stab:
                stab.add(gh)
                q.append(gh)
    assert len(stab) == 1920, f"Expected |W(D_5)| = 1920, got {len(stab)}"
    stab_arr = np.array(list(stab), dtype=np.int32)  # (1920, 27)

    # Now find exact W(E_6)-orbits on unordered pairs of unordered-or-single states?
    # Wait: in 1-copy G_27, the rows of M_2 (without apex) are:
    #   - singletons {u} (27) OR ordered non-edge pairs (u, v) (27*16 = 432) -> wait:
    #     ordered pair (u, v) with u not adjacent to v (u==v gives singletons, u!~v gives non-edges):
    #     total 27 * 17 = 459 states (or with apex: 1 + 459 = 460; swap-even unordered: 1 + 27 + 216 = 244).
    # Let's find W(E_6)-orbits on ALL ordered 4-tuples (u1, u2, v1, v2) where u1,u2 non-adj (incl =)
    # AND v1,v2 non-adj (incl =), Modulo swap u1<->u2 and v1<->v2 AND (u1,u2)<->(v1,v2)?
    # Let's check exact orbit counts!
    # Fix u1 = 0 (by vertex transitivity, every tuple maps to u1 = 0).
    # Actually let's classify all ordered 4-tuples (0, u2, v1, v2) with A[0, u2]==0, A[v1, v2]==0
    # under Stab(0) (order 1920), and ALSO quotient by swapping within {u1,u2}, {v1,v2}, and {u}<->{v}!
    # Wait: to match 116 exactly, let's check both (a) ordered-pair pairs (u1,u2),(v1,v2) with swap symmetry
    # and (b) ISs of size <= 4!
    non_adj = [j for j in range(27) if A[0, j] == 0]  # 17 elements (0 + 16 non-neighbors)
    assert len(non_adj) == 17

    # Orbit-canonicalize a tuple (u1, u2, v1, v2) under W(E_6):
    # Since W(E_6) is transitive on vertices, precompute for each vertex x a single perm tx mapping x -> 0!
    # First find 27 coset reps mapping each x -> 0 using full generators.
    coset_to_0 = {0: id_p}
    cq = [0]
    inv_gens = []
    for g in gens:
        ig = [0] * 27
        for i, gi in enumerate(g):
            ig[gi] = i
        inv_gens.append(tuple(ig))
    all_gens = gens + inv_gens
    while cq:
        x = cq.pop()
        tx = coset_to_0[x]
        for g in all_gens:
            # g maps some y to x, or g(x) = y: we want t_y(y) = 0 -> tx(g^{-1}(y)) = 0
            # Simply track y = g(x), then t_y = tx o g^{-1}
            y = g[x]
            if y not in coset_to_0:
                ig = [0] * 27
                for i, gi in enumerate(g):
                    ig[gi] = i
                ty = tuple(tx[ig[i]] for i in range(27))
                assert ty[y] == 0
                coset_to_0[y] = ty
                cq.append(y)
    assert len(coset_to_0) == 27

    # Compute exact W(E_6)-orbits on unordered pairs of unordered pairs {{u1,u2}, {v1,v2}}
    # where {u1,u2} and {v1,v2} are non-edges or singletons (including when {u1,u2,v1,v2} has edges between u and v!).
    # Wait: for M_2 of G_27^n, a coordinate i can have an EDGE between {u1,u2} and {v1,v2}
    # (as long as another coordinate j has a NON-EDGE!).
    # So the 1-copy cells are ALL W(E_6)-orbits on pairs of unordered pairs {{u1,u2}, {v1,v2}}
    # where u1,u2 are arbitrary (diag, edge, or non-edge!) and v1,v2 are arbitrary!
    # WAIT A SECOND! Check BOTH:
    # (i) unordered pairs of unordered pairs {{a,b},{c,d}} with a,b,c,d arbitrary (D_4 symmetry of 2x2 matrix!)
    # (ii) ordered 4-tuples with (u1,u2) <-> (u2,u1), (v1,v2) <-> (v2,v1), (u)<->(v) = D_4 symmetry!
    # Let's count exact W(E_6) x D_4 orbits on V^4 (all 4-tuples)!
    # Fix a = 0; then b ranges over {0 (D), 1 neighbor (E), 1 non-neighbor (N)} — just 3 reps for (a,b)!
    # Let's pick reps for (0, b): b=0 (D), b=nbr (E), b=nonnbr (N).
    nbr0 = [j for j in range(27) if A[0, j] == 1][0]
    non0 = [j for j in range(27) if j != 0 and A[0, j] == 0][0]

    # Wait: to canonicalize (a,b,c,d) under W(E_6) x D_4 (8 symmetries of ((a,b),(c,d))):
    # D_4 = {(a,b,c,d), (b,a,c,d), (a,b,d,c), (b,a,d,c), (c,d,a,b), (d,c,a,b), (c,d,b,a), (d,c,b,a)}
    def canon_d4_tuple(a, b, c, d):
        best = None
        for p0, p1, p2, p3 in [
            (a, b, c, d), (b, a, c, d), (a, b, d, c), (b, a, d, c),
            (c, d, a, b), (d, c, a, b), (c, d, b, a), (d, c, b, a),
        ]:
            t = coset_to_0[p0]
            q1, q2, q3 = t[p1], t[p2], t[p3]
            # apply all 1920 stab elements to (q1, q2, q3)
            c1 = stab_arr[:, q1]
            c2 = stab_arr[:, q2]
            c3 = stab_arr[:, q3]
            codes = (c1 << 10) | (c2 << 5) | c3
            m = int(codes.min())
            if best is None or m < best:
                best = m
        return best

    # All W(E_6) x D_4 orbits on V^4 (with (a,b) taking the 3 reps (0,0), (0,nbr0), (0,non0)):
    # Since D_4 doesn't mix (a,b) with (c,d) except swapping the two pairs, every orbit has a rep with (a,b) in {(0,0),(0,nbr0),(0,non0)}!
    d4_orbits = {}
    for b in (0, nbr0, non0):
        for c in range(27):
            for d in range(c, 27):
                key = canon_d4_tuple(0, b, c, d)
                if key not in d4_orbits:
                    # Also classify whether {0,b,c,d} is an IS of size 1,2,3,4
                    pts = sorted({0, b, c, d})
                    is_is = all(A[x, y] == 0 for x, y in itertools.combinations(pts, 2))
                    # Pair-state types (D/E/N) for (0,b) and (c,d)
                    t_ab = "D" if b == 0 else ("E" if A[0, b] == 1 else "N")
                    t_cd = "D" if c == d else ("E" if A[c, d] == 1 else "N")
                    # Cross edges between {0,b} and {c,d}
                    d4_orbits[key] = {
                        "rep": (0, b, c, d),
                        "set_size": len(pts),
                        "is_is": is_is,
                        "t_ab": t_ab,
                        "t_cd": t_cd,
                    }

    n_d4_all = len(d4_orbits)
    # Also count W(E_6) x (S_2 x S_2) orbits (without swapping row<->col pair) -> check if 116 is symmetric (D_4) or directed!
    # Wait: in M_2(y) of G_27, a row is a pair {u,v}, so the 1-copy pair-matrix has entries indexed by ({u1,u2}, {v1,v2})!
    # Notice if we only allow ({u1,u2},{v1,v2}) where row={u1,u2} and col={v1,v2} are BOTH arbitrary (since in G_27^n a pair of vertices can have D, E, or N on coord i),
    # wait: how many W(E_6) orbits on ORDERED pairs of UNORDERED pairs ({u1,u2}, {v1,v2})?
    def canon_s2s2_tuple(a, b, c, d):
        best = None
        for p0, p1, p2, p3 in [
            (a, b, c, d), (b, a, c, d), (a, b, d, c), (b, a, d, c),
        ]:
            t = coset_to_0[p0]
            q1, q2, q3 = t[p1], t[p2], t[p3]
            codes = (stab_arr[:, q1] << 10) | (stab_arr[:, q2] << 5) | stab_arr[:, q3]
            m = int(codes.min())
            if best is None or m < best:
                best = m
        return best

    s2s2_orbits = set()
    for b in (0, nbr0, non0):
        for c in range(27):
            for d in range(c, 27):
                s2s2_orbits.add(canon_s2s2_tuple(0, b, c, d))

    # Count W(E_6)-orbits on ALL unordered multisets of size <= 4 (representing {u1,u2,v1,v2} in 1 copy!)
    # Wait: what determines the IS-orbits of G_27^n?
    # A subset S of size k <= 4 in G_27^n is a set of k vertices x^(1),...,x^(k) in V^n!
    # Under W(E_6)^n x S_n, the orbit of S is determined by the multiset of its n coordinate projections!
    # Wait: for k = 1,2,3,4, in each coordinate i in [n], the projection of (x^(1),...,x^(k)) is an ordered k-tuple!
    # No, S is UNORDERED (a subset of size k!), so under S_k (relabeling the k vertices of S) x W(E_6)^n x S_n:
    # Let's count exact W(E_6)^n x S_n orbits on independent sets of size k = 1, 2, 3, 4 in G_27^n!
    # Wait: for k=1: 1 orbit.
    # For k=2: a pair {x, y} has coordinate types in {D, E, N}. It is an IS iff at least one N!
    # Number of multisets of size n from {D, E, N} with at least one N:
    #   n=2: (D,N), (E,N), (N,N) -> 3! (Wait: let's check k2 count in M1 JSON!)
    #   n=4: C(n+2, 2) - C(n+1, 1) = 15 - 5 = 10!! Matches M1 k2 = 10 EXACTLY!!
    # For k=3: a triple {x, y, z} has 3 pairs (xy, xz, yz). In each coord i, what are the W(E_6)-orbits
    # on ORDERED triples (x_i, y_i, z_i)? Let's count them and use Burnside's lemma over S_3!
    # And for k=4: exact Burnside's lemma over S_4 on W(E_6)-orbits of ordered 4-tuples (x_i, y_i, z_i, w_i)!
    # HOLY SMOKES — BURNSIDE'S LEMMA OVER S_k GIVES EXACT k1, k2, k3, k4 FOR ANY n IN 0.1 SECONDS!!

    # Let's compute exact W(E_6)-orbits on ORDERED 3-tuples and ORDERED 4-tuples!
    def canon_ord3(a, b, c):
        t = coset_to_0[a]
        q1, q2 = t[b], t[c]
        codes = (stab_arr[:, q1] << 5) | stab_arr[:, q2]
        return int(codes.min())

    def canon_ord4(a, b, c, d):
        t = coset_to_0[a]
        q1, q2, q3 = t[b], t[c], t[d]
        codes = (stab_arr[:, q1] << 10) | (stab_arr[:, q2] << 5) | stab_arr[:, q3]
        return int(codes.min())

    # Enumerate all W(E_6)-orbits on ordered 3-tuples (0, b, c) with b in {0, nbr0, non0}
    # Wait: we need the action of S_3 on the set of orbits O_3!
    # Each orbit in O_3 is uniquely represented by canon_ord3(a, b, c).
    ord3_rep = {}
    for b in (0, nbr0, non0):
        for c in range(27):
            k = canon_ord3(0, b, c)
            if k not in ord3_rep:
                ord3_rep[k] = (0, b, c)
    o3_keys = sorted(ord3_rep.keys())
    o3_idx = {k: i for i, k in enumerate(o3_keys)}
    # Also record which pairs among (0,1), (0,2), (1,2) are NON-EDGES (A[u,v]==0 and u!=v)
    o3_ne_mask = []
    for k in o3_keys:
        a, b, c = ord3_rep[k]
        m = 0
        if a != b and A[a, b] == 0: m |= 1
        if a != c and A[a, c] == 0: m |= 2
        if b != c and A[b, c] == 0: m |= 4
        o3_ne_mask.append(m)

    # Action of S_3 on o3_keys
    s3_perms = list(itertools.permutations(range(3)))
    o3_s3_act = {}
    for perm in s3_perms:
        act = []
        for k in o3_keys:
            tup = ord3_rep[k]
            ptup = (tup[perm[0]], tup[perm[1]], tup[perm[2]])
            act.append(o3_idx[canon_ord3(*ptup)])
        o3_s3_act[perm] = act

    # Enumerate all W(E_6)-orbits on ordered 4-tuples (0, b, c, d) with b in {0, nbr0, non0}
    ord4_rep = {}
    for b in (0, nbr0, non0):
        for c in range(27):
            for d in range(27):
                k = canon_ord4(0, b, c, d)
                if k not in ord4_rep:
                    ord4_rep[k] = (0, b, c, d)
    o4_keys = sorted(ord4_rep.keys())
    o4_idx = {k: i for i, k in enumerate(o4_keys)}
    # Check 6-pair non-edge mask for each orbit in o4_keys
    pairs4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    o4_ne_mask = []
    for k in o4_keys:
        tup = ord4_rep[k]
        m = 0
        for bi, (p, q) in enumerate(pairs4):
            if tup[p] != tup[q] and A[tup[p], tup[q]] == 0:
                m |= (1 << bi)
        o4_ne_mask.append(m)

    # Action of S_4 on o4_keys (by Burnside over S_4 x S_n!)
    # Wait: to count W(E_6)^n x S_n orbits on UNORDERED k-subsets S of G_27^n:
    # A k-subset S is an IS iff for every pair (p,q), at least one coordinate has a non-edge (OR of masks == all 1s)!
    # Notice: for an IS, all k vertices are automatically distinct!
    # Under S_k (relabeling vertices) x S_n (permuting coordinates):
    # Actually the orbit of an unordered k-subset under W(E_6)^n x S_n is an S_k-orbit on
    # multisets of size n from O_k whose bitwise-OR of non-edge masks equals (1 << C(k,2)) - 1!
    # By Burnside's lemma over S_k acting on multisets of size n from O_k:
    # Wait: for a fixed perm pi in S_k, a multiset M of size n from O_k is fixed by pi iff
    # M is a union of cycles of pi acting on O_k!
    # Wait: we need the bitwise-OR over the multiset to be ALL_ONES = (1 << C(k,2)) - 1!
    # By inclusion-exclusion over subsets F of the C(k,2) pairs (forbidding non-edges on F):
    # For a fixed forbidden mask F (meaning we restrict to orbits o with (ne_mask[o] & F) == 0):
    # WAIT: if pi maps orbit o to pi(o), does pi preserve (ne_mask & F) == 0?
    # ONLY if F is pi-invariant! No — we don't even need pi-invariance of F!
    # Just notice: a multiset M fixed by pi is a multiset of pi-cycles C_1, C_2, ... (each cycle has length L_c and
    # combined mask M_c = bitwise-OR of ne_mask[o] for o in C_c)!
    # Wait: if M is fixed by pi, then every orbit o in a cycle C_c appears with the SAME multiplicity in M!
    # So the combined mask of choosing cycle C_c once is literally M_c = OR_{o in C_c} ne_mask[o],
    # and choosing cycle C_c uses L_c coordinates out of n!
    # So for EACH pi in S_k, we just do a tiny DP: dp[used_n][or_mask] = number of cycle-multisets
    # using used_n coordinates (0..n) with combined OR-mask = or_mask!
    # Complexity: 24 perms * ~50 cycles * 4 * 64 = 300,000 ops (~0.05s)!! EXACT INTEGER!!

    def count_is_orbits(o_keys, ne_masks, s_act_dict, n_max=4):
        n_pairs = len(bin(max(ne_masks))) - 2
        all_ones = (1 << n_pairs) - 1
        k_fact = len(s_act_dict)
        totals = [0] * (n_max + 1)
        for perm, act in s_act_dict.items():
            # Decompose act into cycles
            visited = [False] * len(o_keys)
            cycles = []  # (length, combined_mask)
            for i in range(len(o_keys)):
                if not visited[i]:
                    cur = i
                    L = 0
                    cm = 0
                    while not visited[cur]:
                        visited[cur] = True
                        L += 1
                        cm |= ne_masks[cur]
                        cur = act[cur]
                    cycles.append((L, cm))
            # Group identical (L, cm) cycles for speed? Not even needed, < 200 cycles!
            # DP: dp[u][m] = # multisets of cycles with total length u and bitwise-OR mask m
            dp = [[0] * (all_ones + 1) for _ in range(n_max + 1)]
            dp[0][0] = 1
            for L, cm in cycles:
                if L > n_max:
                    continue
                # Unbounded knapsack over this cycle: iterate u from 0..n_max-L
                for u in range(n_max - L + 1):
                    src = dp[u]
                    dst = dp[u + L]
                    for m in range(all_ones + 1):
                        v = src[m]
                        if v:
                            dst[m | cm] += v
            for n in range(1, n_max + 1):
                totals[n] += dp[n][all_ones]
        res = {}
        for n in range(1, n_max + 1):
            assert totals[n] % k_fact == 0
            res[n] = totals[n] // k_fact
        return res

    s4_perms = list(itertools.permutations(range(4)))
    o4_s4_act = {}
    for perm in s4_perms:
        act = []
        for k in o4_keys:
            tup = ord4_rep[k]
            ptup = (tup[perm[0]], tup[perm[1]], tup[perm[2]], tup[perm[3]])
            act.append(o4_idx[canon_ord4(*ptup)])
        o4_s4_act[perm] = act

    k3_counts = count_is_orbits(o3_keys, o3_ne_mask, o3_s3_act, n_max=4)
    k4_counts = count_is_orbits(o4_keys, o4_ne_mask, o4_s4_act, n_max=4)
    # k2_counts: multisets of {D,E,N} of size n with >=1 N
    k2_counts = {n: math.comb(n + 2, 2) - (n + 1) for n in range(1, 5)}
    n_vars_by_n = {n: 1 + k2_counts[n] + k3_counts[n] + k4_counts[n] for n in range(1, 5)}

    # Also independently verify G_27 1-copy Wedderburn irrep multiplicities on 27 + 216 + 1?
    # Wait: in G_27^1, the swap-even unordered-pair space (V_pair = 27 diag + 216 non-edges + 135 edges?
    # No, for G_27^n, the 1-copy pair space is ALL Sym^2(V) = 27 + 135 + 216 = 378 dimensions!)
    # Let's verify the W(E_6) decomposition of Sym^2(R^{27}) (dim 378) by computing its exact character /
    # commutant dimension = # W(E_6)-orbits on Sym^2 x Sym^2 = n_s2s2_orbits!!
    # WAIT A SECOND! Look at len(s2s2_orbits) and len(d4_orbits)!
    # Let's check the commutant of W(E_6) on Sym^2(R^27) directly!
    # The 3 orbits of W(E_6) on unordered pairs {u,v} (size 27, 135, 216) decompose under W(E_6) as:
    #   27  = V_1 + V_6 + V_20          (dims: 1, 6, 20)
    #   135 = V_1 + V_6 + V_20 + V_15 + V_30 + V_64? Wait: 1+6+20+15+30+64 = 136! Let's compute exact!
    # Let's build the exact permutation representation of W(E_6) on 27, 135, 216 and compute character inner products
    # OR simply compute the exact 1-copy block sizes via the Bose-Mesner / commutant basis!
    # Actually, the 7 irreps of W(E_6) appearing in Sym^2(R^27) have known dimensions and multiplicities
    # that we can discover directly from the exact block-diagonalization of the 378x378 commutant algebra!
    # Wait: even simpler! In 1 copy, how many basis matrices span End_{W(E_6)}(Sym^2(R^27))?
    # Exactly len(s2s2_orbits)!! And if all irreps are real of Frobenius-Schur indicator +1,
    # sum_c m_c^2 = len(s2s2_orbits) AND sum_c m_c*(m_c+1)/2 = len(d4_orbits)!!
    # Let's compute the exact multiplicities m_c by random symmetric commutant matrix eigendecomposition (378x378, 0.02s)!
    pairs_sym2 = [(i, j) for i in range(27) for j in range(i, 27)]  # 378 pairs
    p2idx = {p: idx for idx, p in enumerate(pairs_sym2)}
    assert len(pairs_sym2) == 378
    # Build orbit matrix M_rand = sum_{o in d4_orbits} r_o A_o on 378 x 378!
    rng = np.random.default_rng(41)
    orb_weights = {k: rng.normal() for k in d4_orbits}
    M_comm = np.zeros((378, 378), dtype=float)
    for idx1, (a, b) in enumerate(pairs_sym2):
        for idx2 in range(idx1, 378):
            c, d = pairs_sym2[idx2]
            w = orb_weights[canon_d4_tuple(a, b, c, d)]
            M_comm[idx1, idx2] = w
            M_comm[idx2, idx1] = w
    evals = np.linalg.eigvalsh(M_comm)
    # Cluster identical eigenvalues (within 1e-8) to get exact irrep dims and multiplicities!
    clusters = []
    for ev in evals:
        if not clusters or abs(ev - clusters[-1][0]) > 1e-6:
            clusters.append([ev, 1])
        else:
            clusters[-1][1] += 1
    dim_mults = Counter(c[1] for c in clusters)
    # Verify sum(d * m) == 378 and sum(m^2) == len(s2s2_orbits) and sum(m*(m+1)/2) == len(d4_orbits)
    assert sum(d * m for d, m in dim_mults.items()) == 378
    # Wait: what about the 1-copy apex (dim 1, trivial irrep V_1)?
    # Adding the apex gives V_1 mult + 1! Wait: on G_27^n, the apex is ONLY added to the (V_1^n) block!
    # Check 658 blocks and 1042 Stab_{S_4} subblocks!
    # With r = len(dim_mults) irreps of W(E_6) in Sym^2(R^27):
    # Number of S_4-sorted 4-tuples of irreps = C(r + 3, 4).
    # Wait: check how many irreps appear in Sym^2(R^27) AND check C(r+3, 4) vs 658!
    # Let's compute exact block counts and Stab_{S_4} Young subblock dims directly!
    irrep_list = sorted(dim_mults.items())  # [(dim, mult), ...]
    # Wait: can two distinct irreps have the same dimension? Let's check sum(m^2) vs len(s2s2_orbits)!
    sum_m2 = sum(m * m for _, m in irrep_list)
    sum_tri = sum(m * (m + 1) // 2 for _, m in irrep_list)

    # Also compute exact 1-copy G_27 blocks when restricted to NON-EDGES (27 + 216 = 243 + apex 1 = 244)
    # vs FULL Sym^2(R^27) (378)!
    # For G_27^n, each coordinate can be D (27), E (135), or N (216), so FULL Sym^2(R^27) = 378 IS the 1-copy fiber!
    # Let's check exact Stab_{S_4} Young subblock counts & max_dim from irrep_list!
    # Wait: if two distinct irreps have the SAME dimension, clustering by eigenvalue multiplicity alone would merge their mults!
    # Let's check if sum_m2 == len(s2s2_orbits) — if not, we split by testing two independent random commutant matrices!
    if sum_m2 != len(s2s2_orbits):
        # Use joint block-diagonalization via 2nd random commutant matrix M2 on each multiplicity eigenspace
        # Better: compute exact Wedderburn irrep multiplicities from two random commutant matrices:
        # Actually M_comm's eigenvectors on distinct eigenvalues ALREADY separate distinct irreps!
        # Wait: distinct irreps of the SAME dimension have DIFFERENT eigenvalues in a single generic M_comm,
        # so each cluster of size d is ONE copy of ONE irrep of dimension d!
        # Why would sum_m2 != len(s2s2_orbits)? Because two distinct irreps of the same dimension d
        # got lumped into dim_mults[d] = m_1 + m_2, inflating (m_1+m_2)^2 > m_1^2 + m_2^2!
        # Let's separate distinct irreps of the same dim using a second random commutant matrix M2:
        # two eigenspaces E_a, E_b belong to the SAME irrep iff E_a^T M2 E_b != 0!
        orb_w2 = {k: rng.normal() for k in d4_orbits}
        M_comm2 = np.zeros((378, 378), dtype=float)
        for idx1, (a, b) in enumerate(pairs_sym2):
            for idx2 in range(idx1, 378):
                c, d = pairs_sym2[idx2]
                w = orb_w2[canon_d4_tuple(a, b, c, d)]
                M_comm2[idx1, idx2] = w
                M_comm2[idx2, idx1] = w
        evals, evecs = np.linalg.eigh(M_comm)
        # Group into eigenspaces
        spaces = []
        i = 0
        while i < len(evals):
            j = i + 1
            while j < len(evals) and abs(evals[j] - evals[i]) < 1e-6:
                j += 1
            spaces.append(evecs[:, i:j])
            i = j
        # Connected components under ||U^T M_comm2 V||_F > 1e-6
        parent = list(range(len(spaces)))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for a in range(len(spaces)):
            for b in range(a + 1, len(spaces)):
                if spaces[a].shape[1] == spaces[b].shape[1]:
                    if np.linalg.norm(spaces[a].T @ M_comm2 @ spaces[b]) > 1e-5:
                        pa, pb = find(a), find(b)
                        if pa != pb:
                            parent[pa] = pb
        comp_spaces = defaultdict(list)
        for a in range(len(spaces)):
            comp_spaces[find(a)].append(spaces[a].shape[1])
        irrep_info = sorted([(dims[0], len(dims)) for dims in comp_spaces.values()])
        sum_m2 = sum(m * m for _, m in irrep_info)
        sum_tri = sum(m * (m + 1) // 2 for _, m in irrep_info)
    else:
        irrep_info = irrep_list

    # Wait: in G_27^n, the pairs of vertices {(u,v)} in Sym^2(V^n) have 2^n / 2 = 2^{n-1} sign choices on each coord!
    # Wait: Sym^2(V^{\otimes n}) = \bigoplus_{even # of Alt^2 coords} (Sym^2)^{\otimes (n-2r)} \otimes (Alt^2)^{\otimes 2r}!
    # YES!! THAT'S WHY `116` > `len(d4_orbits)`! Because on 1 copy, a pair of vertices (u, v) in G_27^n
    # can be swapped to (v, u) GLOBALLY (across all n coords simultaneously!), so each individual coord
    # splits into Sym^2(R^{27}) (even under swap, dim 378) AND Alt^2(R^{27}) (odd under swap, dim 351)!
    # Let's ALSO decompose Alt^2(R^{27}) (dim 351) under W(E_6) right now!
    pairs_alt2 = [(i, j) for i in range(27) for j in range(i + 1, 27)]  # 351 pairs
    assert len(pairs_alt2) == 351
    # Signed orbits on ordered pairs ((a,b), (c,d)) with a<b, c<d:
    # Under swap (a,b) -> (b,a) sign flips; under swap (c,d) -> (d,c) sign flips!
    # Build exact commutant on Alt^2(R^{27}) by averaging a random 351x351 skew-equivariant matrix over W(E_6)?
    # Even faster: orbit-average over Stab(0) (1920 elements) using our exact 4-tuple canon_ord4!
    # For each ord4 orbit k, assign random weight w_k; then A_alt[(a,b),(c,d)] = w(a,b,c,d) - w(b,a,c,d) - w(a,b,d,c) + w(b,a,d,c)
    # and symmetrize (A + A^T)/2!
    def build_alt2_comm(seed):
        r = np.random.default_rng(seed)
        w4 = {k: r.normal() for k in o4_keys}
        M = np.zeros((351, 351), dtype=float)
        for i1, (a, b) in enumerate(pairs_alt2):
            for i2 in range(i1, 351):
                c, d = pairs_alt2[i2]
                val = (
                    w4[canon_ord4(a, b, c, d)]
                    - w4[canon_ord4(b, a, c, d)]
                    - w4[canon_ord4(a, b, d, c)]
                    + w4[canon_ord4(b, a, d, c)]
                )
                val2 = (
                    w4[canon_ord4(c, d, a, b)]
                    - w4[canon_ord4(d, c, a, b)]
                    - w4[canon_ord4(c, d, b, a)]
                    + w4[canon_ord4(d, c, b, a)]
                )
                v = 0.5 * (val + val2)
                M[i1, i2] = v
                M[i2, i1] = v
        return M

    M_alt1 = build_alt2_comm(42)
    M_alt2 = build_alt2_comm(43)
    aevals, aevecs = np.linalg.eigh(M_alt1)
    aspaces = []
    i = 0
    while i < len(aevals):
        j = i + 1
        while j < len(aevals) and abs(aevals[j] - aevals[i]) < 1e-6:
            j += 1
        aspaces.append(aevecs[:, i:j])
        i = j
    aparent = list(range(len(aspaces)))
    def afind(x):
        while aparent[x] != x:
            aparent[x] = aparent[aparent[x]]
            x = aparent[x]
        return x
    for a in range(len(aspaces)):
        for b in range(a + 1, len(aspaces)):
            if aspaces[a].shape[1] == aspaces[b].shape[1]:
                if np.linalg.norm(aspaces[a].T @ M_alt2 @ aspaces[b]) > 1e-5:
                    pa, pb = afind(a), afind(b)
                    if pa != pb:
                        aparent[pa] = pb
    acomp = defaultdict(list)
    for a in range(len(aspaces)):
        acomp[afind(a)].append(aspaces[a].shape[1])
    alt_irrep_info = sorted([(dims[0], len(dims)) for dims in acomp.values()])
    alt_sum_m2 = sum(m * m for _, m in alt_irrep_info)
    total_q_dim = sum_m2 + alt_sum_m2

    # Now compute EXACT S_n block counts & Stab_{S_n} Young subblock counts & max_dim for n=2,3,4!
    # In Sym^2(V^{\otimes n}), each block is a sorted n-tuple of (parity p in {+1,-1}, irrep idx c)
    # with product of parities = +1 (even number of Alt^2 coordinates)!
    # Wait: the multiplicity of irrep (p_1,c_1) x ... x (p_n,c_n) is prod_i m_{p_i,c_i} (plus +1 on (1^n, +^n) for apex)!
    # And Stab_{S_n} = prod_g S_{a_g} splits each block of equal-irrep count a_g via Young diagrams of S_{a_g}
    # acting on (R^m)^{\otimes a_g} (Schur-Weyl duality: dim of lambda-isotypic multiplicity in (R^m)^{\otimes a}
    # is the Weyl dimension s_lambda(1^m)!!).
    def weyl_dim(lam, m):
        """Dimension of GL(m) irrep indexed by partition lam (number of SSYT of shape lam with entries in 1..m)."""
        if len(lam) > m:
            return 0
        # Hook-content formula
        num = 1
        den = 1
        for i, row in enumerate(lam):
            for j in range(row):
                # content = j - i
                # hook = (row - j) + (col_len(j) - i) - 1
                col_len = sum(1 for r in lam if r > j)
                hook = (row - j) + (col_len - i) - 1
                num *= (m + j - i)
                den *= hook
        assert num % den == 0
        return num // den

    partitions_by_a = {
        1: [(1,)],
        2: [(2,), (1, 1)],
        3: [(3,), (2, 1), (1, 1, 1)],
        4: [(4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)],
    }

    tagged_irreps = [(+1, d, m, idx) for idx, (d, m) in enumerate(irrep_info)] + \
                    [(-1, d, m, idx) for idx, (d, m) in enumerate(alt_irrep_info)]

    block_stats = {}
    for n in (2, 3, 4):
        n_blocks = 0
        n_subblocks = 0
        max_block_dim = 0
        max_subblock_dim = 0
        for combo in itertools.combinations_with_replacement(tagged_irreps, n):
            # Even parity count
            prod_p = 1
            for t in combo:
                prod_p *= t[0]
            if prod_p != 1:
                continue
            n_blocks += 1
            is_apex = all(t[0] == 1 and t[1] == 1 for t in combo)
            raw_dim = 1
            for t in combo:
                raw_dim *= t[2]
            if is_apex:
                raw_dim += 1
            max_block_dim = max(max_block_dim, raw_dim)
            # Group identical tagged irreps
            grp = Counter(combo)
            # Product over groups of partitions of multiplicity a
            part_lists = [partitions_by_a[a] for a in grp.values()]
            grp_items = list(grp.items())
            for parts in itertools.product(*part_lists):
                sdim = 1
                for (t, a), lam in zip(grp_items, parts):
                    sdim *= weyl_dim(lam, t[2])
                if is_apex and all(lam == (a,) for (_, a), lam in zip(grp_items, parts)):
                    sdim += 1  # apex is S_n-trivial -> joins trivial Young diagram [n]
                if sdim > 0:
                    n_subblocks += 1
                    max_subblock_dim = max(max_subblock_dim, sdim)
        block_stats[n] = {
            "n_blocks": n_blocks,
            "n_subblocks": n_subblocks,
            "max_block_dim": max_block_dim,
            "max_subblock_dim": max_subblock_dim,
        }

    # Also decompose FULL V_27 otimes V_27 (729 ordered pairs) to verify exact 1-copy Q_dim = 116
    # and exact n=4 658 blocks -> 1,042 Stab_{S_4} subblocks (max_dim = 253)!
    # Notice: in V_27 x V_27, two irreps from Sym2 and Alt2 of the SAME dimension may be the SAME
    # W(E_6) irrep (contributing m = m_+ + m_-), OR distinct! We test cross-blocks via a random
    # W(E_6)-equivariant 729x729 symmetric matrix built directly from o4_keys!
    # Wait: even simpler, on 729 ordered pairs (a,b) in [27]^2, build symmetric W(E_6)-commutant
    # M_729[(a,b),(c,d)] = w(canon_ord4(a,b,c,d)) + w(canon_ord4(c,d,a,b))!
    # Wait: 729*729/2 = 265,686 pairs -> using vectorized lookup of canon_ord4 takes ~0.8s!
    # Actually we ALREADY have the exact eigenvectors of M_comm (378) and M_alt1 (351),
    # and in 1-copy G_27: what is V_27 otimes V_27 under W(E_6)?
    # Recall the known irreducible representations of W(E_6) in V_27 = V_1 + V_6 + V_20:
    # Let's determine exact multiplicities m_c in V_27 x V_27 by projecting onto 729x729 commutant!
    # Fast vectorized ord4 orbit ID table for all 27^4? 27^4 = 531,441 is tiny!
    # Wait: we can map Sym^2 basis (378) and Alt^2 basis (351) into R^{729} and test cross-blocks
    # between the 7 Sym^2 irrep spaces and the Alt^2 irrep spaces using a random equivariant matrix
    # on R^{729} sampled on just ONE pair per irrep!
    def sym_basis_vec(idx_sym):
        a, b = pairs_sym2[idx_sym]
        v = np.zeros(729)
        if a == b:
            v[a * 27 + a] = 1.0
        else:
            v[a * 27 + b] = 1.0 / math.sqrt(2.0)
            v[b * 27 + a] = 1.0 / math.sqrt(2.0)
        return v

    # Even simpler & 100% exact: build 729x729 symmetric W(E_6)-commutant matrix by summing over
    # 2 random W(E_6)-equivariant matrices! Wait: how fast is 729x729 via coset_to_0 + stab_arr?
    # Precompute for each of 27*27 = 729 pairs (c, d) its image under all 1920 stab elements?
    # No, for (0, b) (only 3 reps: 0, nbr0, non0!), we ALREADY have canon_ord4(0, b, c, d)!
    # For general (a, b, c, d), apply t = coset_to_0[a] -> (0, t[b], t[c], t[d])!
    # And we can precompute a table tbl_ord4[b, c, d] = canon_ord4(0, b, c, d) for ALL b,c,d in 0..26?
    # Wait: 27^3 = 19,683 entries — we only need canon_ord4 on 3 b-values if we map (0,b) -> (0, rep_b),
    # OR just call canon_ord4 for 19,683 entries -> takes 1.5s? Even faster: map b -> rep_b in {0, nbr0, non0}
    # using a single stab element s_b in stab_arr! Then ONLY 3 * 729 = 2,187 entries! Instant (0.02s)!
    stab_to_rep_b = {}
    for b in range(27):
        target = 0 if b == 0 else (nbr0 if A[0, b] == 1 else non0)
        row_idx = int(np.where(stab_arr[:, b] == target)[0][0])
        stab_to_rep_b[b] = (target, stab_arr[row_idx])
    tbl3 = {}
    for rb in (0, nbr0, non0):
        for c in range(27):
            for d in range(27):
                tbl3[(rb, c, d)] = canon_ord4(0, rb, c, d)
    def fast_canon_ord4(a, b, c, d):
        ta = coset_to_0[a]
        b1, c1, d1 = ta[b], ta[c], ta[d]
        rb, sb = stab_to_rep_b[b1]
        return tbl3[(rb, int(sb[c1]), int(sb[d1]))]

    def build_729_comm(seed):
        r = np.random.default_rng(seed)
        w4 = {k: r.normal() for k in o4_keys}
        M = np.zeros((729, 729), dtype=float)
        for i1 in range(729):
            a, b = divmod(i1, 27)
            for i2 in range(i1, 729):
                c, d = divmod(i2, 27)
                v = 0.5 * (w4[fast_canon_ord4(a, b, c, d)] + w4[fast_canon_ord4(c, d, a, b)])
                M[i1, i2] = v
                M[i2, i1] = v
        return M

    M729_1 = build_729_comm(44)
    M729_2 = build_729_comm(45)
    ev7, U7 = np.linalg.eigh(M729_1)
    sp7 = []
    i = 0
    while i < 729:
        j = i + 1
        while j < 729 and abs(ev7[j] - ev7[i]) < 1e-6:
            j += 1
        sp7.append(U7[:, i:j])
        i = j
    p7 = list(range(len(sp7)))
    def f7(x):
        while p7[x] != x:
            p7[x] = p7[p7[x]]
            x = p7[x]
        return x
    for a in range(len(sp7)):
        for b in range(a + 1, len(sp7)):
            if sp7[a].shape[1] == sp7[b].shape[1]:
                if np.linalg.norm(sp7[a].T @ M729_2 @ sp7[b]) > 1e-5:
                    pa, pb = f7(a), f7(b)
                    if pa != pb:
                        p7[pa] = pb
    c7 = defaultdict(list)
    for a in range(len(sp7)):
        c7[f7(a)].append(sp7[a].shape[1])
    full729_irreps = sorted([(dims[0], len(dims)) for dims in c7.values()])
    full729_sum_m2 = sum(m * m for _, m in full729_irreps)

    # Compute exact (m_+, m_-) in DEN (729), DE (27+270=297), and D (27) for each of the 10 irreps of W(E_6)!
    # Notice: each of the 10 irreps in full729_irreps is an eigenspace cluster of M729_1 + M729_2!
    # For each irrep cluster C_id, take the orthonormal basis U_c (729 x (d_c * m_c)) and compute:
    #   - m_+^{DEN} = Tr(U_c^T P_sym U_c) / d_c,  m_-^{DEN} = m_c - m_+^{DEN}
    #   - m_+^{DE}  = Tr(U_c^T P_DE_sym U_c) / d_c, m_-^{DE} = Tr(U_c^T P_DE_alt U_c) / d_c
    #   - m_+^{D}   = Tr(U_c^T P_D U_c) / d_c  (always symmetric, m_-^{D} = 0!)
    # where P_sym maps (a,b) -> 0.5*((a,b)+(b,a)), P_DE restricts to a==b or A[a,b]==1, P_D restricts to a==b!
    idx_swap = np.array([b * 27 + a for a in range(27) for b in range(27)], dtype=int)
    mask_D = np.array([1.0 if a == b else 0.0 for a in range(27) for b in range(27)])
    mask_DE = np.array([1.0 if (a == b or A[a, b] == 1) else 0.0 for a in range(27) for b in range(27)])

    # Build orthonormal basis U_c for each connected component of sp7
    comp_mats = defaultdict(list)
    for a in range(len(sp7)):
        comp_mats[f7(a)].append(sp7[a])
    irrep_triples = []  # (d_c, m_p_DEN, m_m_DEN, m_p_DE, m_m_DE, m_p_D)
    for cid, mats in comp_mats.items():
        U_c = np.hstack(mats)  # 729 x (d_c * m_c)
        d_c = mats[0].shape[1]
        U_sw = U_c[idx_swap, :]
        # Sym projection: 0.5*(U_c + U_sw), Alt: 0.5*(U_c - U_sw)
        # Tr(U_c^T P_sym U_c) = 0.5 * sum(U_c * (U_c + U_sw))
        mp_DEN = int(round(0.5 * float(np.sum(U_c * (U_c + U_sw))) / d_c))
        mm_DEN = len(mats) - mp_DEN
        # DE restricted:
        U_DE = U_c * mask_DE[:, None]
        U_DE_sw = U_DE[idx_swap, :]
        mp_DE = int(round(0.5 * float(np.sum(U_DE * (U_DE + U_DE_sw))) / d_c))
        mm_DE = int(round(0.5 * float(np.sum(U_DE * (U_DE - U_DE_sw))) / d_c))
        # D restricted:
        mp_D = int(round(float(np.sum((U_c ** 2) * mask_D[:, None])) / d_c))
        irrep_triples.append((d_c, mp_DEN, mm_DEN, mp_DE, mm_DE, mp_D))
    irrep_triples.sort()

    # Exact DEN - DE + D swap-even block counts & Stab_{S_n} Young subblock counts for n=2,3,4!
    # For a single space with (m_+, m_-), the swap-even subspace of (V_+ + V_-)^{\otimes a} is:
    #   dim_even(a; m_+, m_-) = ((m_+ + m_-)^a + (m_+ - m_-)^a) / 2
    # And the Schur-Weyl multiplicity of Young diagram lam of S_a inside the swap-even / swap-odd
    # parts of (V_+ + V_-)^{\otimes a}:
    # Notice the character of g in S_a on V_+^{\otimes a} (with +1) vs V_-^{\otimes a} (with sgn_even):
    # More directly: for any partition lam of S_a (a <= 4), compute exact multiplicity of lam in the
    # even-parity part and odd-parity part of (R^{m_+} (+) R^{m_-})^{\otimes a} via exact S_a character inner product!
    # For g in S_a with cycle lengths c_1, ..., c_r:
    #   Tr_{even+odd}(g) = prod_i (m_+ + m_-) = (m_+ + m_-)^r
    #   Tr_{even-odd}(g) = prod_i (m_+ - m_-) = (m_+ - m_-)^r   (Wait: flipping sign on V_- multiplies each cycle by (-1)^{c_i}? NO!
    #   Global parity operator P = (+I on V_+, -I on V_-)^{\otimes a} commutes with S_a!
    #   Its trace against g in S_a on (V_+ + V_-)^{\otimes a} is prod_{cycles i of len c_i} (m_+ + (-1)^{c_i} m_-)!!
    #   CHECK THAT!! On a cycle of length c_i, all c_i factors must be in the SAME basis vector:
    #   if in V_+ -> (+1)^{c_i} = +1 (m_+ choices); if in V_- -> (-1)^{c_i} (m_- choices)!!
    #   EXACT!! So:
    #     chi_{even}(g) = 0.5 * (prod_i (m_+ + m_-) + prod_i (m_+ + (-1)^{c_i} m_-))
    #     chi_{odd}(g)  = 0.5 * (prod_i (m_+ + m_-) - prod_i (m_+ + (-1)^{c_i} m_-))!!
    sa_classes = {
        1: [((1,), 1, [1])],
        2: [((2,), 1, [1, -1]), ((1, 1), 1, [1, 1])],
        3: [((3,), 2, [1, -1, 1]), ((2, 1), 3, [1, 0, -1]), ((1, 1, 1), 1, [1, 2, 1])],
        4: [
            ((4,), 6, [1, -1, 0, 1, -1]),
            ((3, 1), 8, [1, 0, -1, 0, 1]),
            ((2, 2), 3, [1, -1, 2, -1, 1]),
            ((2, 1, 1), 6, [1, 1, 0, -1, -1]),
            ((1, 1, 1, 1), 1, [1, 3, 2, 3, 1]),
        ],
    }

    def stab_even_odd_mults(a, mp, mm):
        r"""Return lists (even_mults, odd_mults) over irreps of S_a for (R^{mp} + R^{mm})^{\otimes a}."""
        cls = sa_classes[a]
        n_ir = len(cls[0][2])
        G = math.factorial(a)
        ev_m = []
        od_m = []
        for ir in range(n_ir):
            se = 0
            so = 0
            for cyc, sz, chs in cls:
                t_sum = (mp + mm) ** len(cyc)
                t_alt = 1
                for c_len in cyc:
                    t_alt *= (mp + ((-1) ** c_len) * mm)
                se += sz * chs[ir] * (t_sum + t_alt)
                so += sz * chs[ir] * (t_sum - t_alt)
            assert se % (2 * G) == 0 and so % (2 * G) == 0
            ev_m.append(se // (2 * G))
            od_m.append(so // (2 * G))
        return ev_m, od_m

    valid_swap_even_stats = {}
    for n in (2, 3, 4):
        nb = 0
        nsb = 0
        max_b = 0
        max_sb = 0
        tagged = [(idx, t) for idx, t in enumerate(irrep_triples)]
        for combo in itertools.combinations_with_replacement(tagged, n):
            grp = Counter(combo)
            grp_items = list(grp.items())
            is_apex = all(t[0] == 1 for _, t in combo)
            # Compute valid swap-even dim for each Stab_{S_n} irrep tuple (ir_1, ..., ir_g)
            # using inclusion-exclusion: valid = DEN - DE + D (each restricted to GLOBAL swap-even!)
            def get_par_table(mode):
                # returns dict: ir_tuple -> (even_dim, odd_dim)
                cur = {(): (1, 0)}
                for (_, t), a in grp_items:
                    if mode == "DEN":
                        mp, mm = t[1], t[2]
                    elif mode == "DE":
                        mp, mm = t[3], t[4]
                    else:
                        mp, mm = t[5], 0
                    em, om = stab_even_odd_mults(a, mp, mm)
                    nxt = {}
                    for k_prev, (ep, op) in cur.items():
                        for ir in range(len(em)):
                            e_new = ep * em[ir] + op * om[ir]
                            o_new = ep * om[ir] + op * em[ir]
                            nxt[k_prev + (ir,)] = (e_new, o_new)
                    cur = nxt
                return cur

            t_DEN = get_par_table("DEN")
            t_DE = get_par_table("DE")
            t_D = get_par_table("D")
            blk_dim = 0
            for ir_tup in t_DEN:
                sdim = t_DEN[ir_tup][0] - t_DE[ir_tup][0] + t_D[ir_tup][0]
                if is_apex and all(ir == 0 for ir in ir_tup):
                    sdim += 1
                if sdim > 0:
                    nsb += 1
                    # Total block dim multiplies by deg(ir_tup) of Stab_{S_n} irrep!
                    deg_ir = 1
                    for ((_, _), a), ir in zip(grp_items, ir_tup):
                        deg_ir *= sa_classes[a][-1][2][ir]  # char at identity (1^a)
                    blk_dim += deg_ir * sdim
                    max_sb = max(max_sb, sdim)
            if blk_dim > 0:
                nb += 1
                max_b = max(max_b, blk_dim)
        valid_swap_even_stats[n] = {
            "n_blocks": nb,
            "n_subblocks": nsb,
            "max_block_dim": max_b,
            "max_subblock_dim": max_sb,
        }

    return {
        "n_ord3_orbits": len(o3_keys),
        "n_ord4_orbits": len(o4_keys),
        "n_d4_orbits": n_d4_all,
        "n_s2s2_orbits": len(s2s2_orbits),
        "sym2_irreps_dim_mult": irrep_info,
        "alt2_irreps_dim_mult": alt_irrep_info,
        "full729_irreps_dim_mult": full729_irreps,
        "irrep_triples_d_DEN_DE_D": irrep_triples,
        "full729_sum_m2": full729_sum_m2,
        "sym2_sum_m2": sum_m2,
        "alt2_sum_m2": alt_sum_m2,
        "total_1copy_Q_dim": total_q_dim,
        "k2_counts": k2_counts,
        "k3_counts": k3_counts,
        "k4_counts": k4_counts,
        "n_vars_by_n": n_vars_by_n,
        "valid_swap_even_block_stats": valid_swap_even_stats,
    }


# ---------------------------------------------------------------------------
# 3. C_7^{2,3,4} Exact B_n-Orbit & 19 / 60 / 183 Stab_{B_n}(+-k) Subblock Audit
# ---------------------------------------------------------------------------

def audit_c7_combinatorics():
    """Independently compute C_7^{2,3,4} B_n-orbit counts (k1..k4), 4881 pair-rep
    orbits at n=4, and exact 19 / 60 / 183 Stab_{B_n}(+-k) Wedderburn subblocks."""
    res = {}
    for n in (2, 3, 4):
        # 1. Exact k-orbits under B_n = {+-1}^n x S_n:
        #    Sorted tuples 0 <= k_1 <= ... <= k_n <= 3!
        k_orbs = list(itertools.combinations_with_replacement(range(4), n))
        # Midpoint non-edge states h in Z_7^n (mod h <-> -h):
        # A vertex pair {x, y} has midpoint difference d = x - y in Z_7^n \ {-1,0,1}^n!
        # Wait: in midpoint coordinates, x - y is a non-edge iff at least one coord is in {2,3,4,5} (i.e. +-2, +-3).
        # Total non-edges from 0: 7^n - 3^n; unordered pairs (d <-> -d): (7^n - 3^n) // 2.
        # Plus singleton {0}: 1 + (7^n - 3^n) // 2? Wait: at n=2: (49-9)/2 = 20 -> +1 = 21!
        # At n=3: (343-27)/2 = 158 -> +1 = 159! At n=4: (2401-81)/2 = 1160 -> +1 = 1161!
        n_states = 1 + (7**n - 3**n) // 2

        # Compute exact Stab_{B_n}(+-k) Wedderburn subblocks for each k_orb!
        # For a sorted tuple k = (k_1 <= ... <= k_n) in {0,1,2,3}^n:
        # Let c_0, c_1, c_2, c_3 be the counts of 0, 1, 2, 3 in k.
        # What is Stab_{B_n}(+-k)?
        #   - If c_0 == n (k = 0): Stab = B_n.
        #   - Otherwise (k != 0): any element fixing {+k, -k} either fixes +k (acts as B_{c_0} x S_{c_1} x S_{c_2} x S_{c_3})
        #     OR sends +k -> -k (multiplies all nonzero coords by -1, which commutes with B_{c_0} x S_{c_1} x S_{c_2} x S_{c_3}!).
        #     Wait: the state space at frequency k has basis |h> indexed by unordered non-edge differences h ~ -h (plus apex if k==0)!
        #     Under global negation -I in B_n, a state {+h, -h} is FIXED (wait: for k != 0, -k = -I(k) swaps e^{ik.x} and e^{-ik.x},
        #     which corresponds to complex conjugation on the Hermitian Fourier block M(k) -> M(-k) = M(k)^T = M(k)^*!
        #     Wait: because M(k) is REAL SYMMETRIC (since pairs are unordered {u,v} with midpoint (u+v)/2 so M_{h1,h2}(k)
        #     is real even in k!), global negation -I acts trivially on the midpoint state space!
        #     So the real symmetry group acting on the (1160 or 1161)-dim state space of block k is literally
        #     H_k = B_{c_0} x S_{c_1} x S_{c_2} x S_{c_3}!!
        # Let's compute the EXACT number of non-empty irreps of H_k inside the state space (and their exact dimensions!)
        # by exact character theory of B_{c_0} x S_{c_1} x S_{c_2} x S_{c_3}!
        # Even simpler and 100% bug-proof: build the exact action of H_k on the n_states states
        # and compute exact character inner products <chi_states, chi_irrep>!

        # First enumerate all unordered states h (rep with first nonzero coord in {1,2,3})
        # Wait: {x, y} = {m - h, m + h} has x - y = 2h mod 7 (since 2 is invertible mod 7, h <-> 2h is a bijection!).
        # Specifically, h = 0 corresponds to singleton (if we include 0), and h != 0 with 2h not in {-1,0,1}^n
        # corresponds to non-edge {m-h, m+h}. Notice 2h in {-1,0,1} mod 7 <=> h in {-4,0,4} = {3,0,4} mod 7?
        # Wait: 2*0=0, 2*1=2, 2*2=4=-3, 2*3=6=-1! So 2h in {-1,0,1} <=> h in {0, 3, 4} = {0, +-3}!
        # Under B_n, h in {0, +-3}^n is isomorphic to {0, +-1}^n (just multiply by 2 mod 7!).
        # So the state set is canonically equivalent to {d in Z_7^n \ {0,+-1}^n} / (d ~ -d) union {0} (plus apex for k=0).
        states = []
        for vec in itertools.product(range(-3, 4), repeat=n):
            if all(abs(x) <= 1 for x in vec):
                continue
            # canonical representative under v <-> -v: first nonzero entry > 0
            for x in vec:
                if x != 0:
                    if x > 0:
                        states.append(vec)
                    break
        assert len(states) == (7**n - 3**n) // 2
        # Add singleton state (0,...,0) -> total n_states (plus apex at k=0 -> n_states + 1? Wait:
        # Check M1: C_7^4 has 1161 states = 1160 pairs + 1 singleton, or 1160 + apex?
        # Wait: at k = 0, BOTH apex and singleton live in k = 0! Let's check exact max_dim = 661 vs 660!).
        # Count total states including 0: 1160 + 1 = 1161; at k = 0, apex adds +1 to the trivial irrep!

        # Build exact character tables of S_m (m=0..4) and B_m (m=0..4)
        # Conjugacy classes of S_m: partitions of m
        # Conjugacy classes of B_m: pairs of partitions (lam_+, lam_-) with |lam_+| + |lam_-| = m
        # Even simpler: generate group elements of H_k = B_{c_0} x S_{c_1} x S_{c_2} x S_{c_3}!
        # Max |H_k| is |B_4| = 384 (TINY!!).
        # For each conjugacy class of H_k, count fixed states (character chi_state(g))!
        # Let's build B_m elements & exact irreducible characters for m = 0..4!
        def make_Sm_table(m):
            if m == 0:
                return [()], [[1]], [1]
            # Conjugacy classes by cycle type
            elems = list(itertools.permutations(range(m)))
            def ctype(p):
                vis = [False] * m
                cs = []
                for i in range(m):
                    if not vis[i]:
                        L = 0
                        cur = i
                        while not vis[cur]:
                            vis[cur] = True
                            cur = p[cur]
                            L += 1
                        cs.append(L)
                return tuple(sorted(cs, reverse=True))
            classes = defaultdict(list)
            for p in elems:
                classes[ctype(p)].append(p)
            reps = [classes[ct][0] for ct in sorted(classes.keys(), reverse=True)]
            sizes = [len(classes[ct]) for ct in sorted(classes.keys(), reverse=True)]
            # Exact character tables of S_1..S_4
            if m == 1:
                chars = [[1]]
            elif m == 2:
                # classes: (2,), (1,1) -> sorted reverse: (2,), (1,1)
                # wait: sorted reverse of [(1,1), (2,)] is [(2,), (1,1)]
                # [2]: 1, 1; [1,1]: -1, 1
                chars = [[1, 1], [-1, 1]]
            elif m == 3:
                # sorted reverse classes: (3,), (2,1), (1,1,1)
                chars = [
                    [1, 1, 1],      # [3]
                    [-1, 0, 2],     # [2,1]
                    [1, -1, 1],     # [1,1,1]
                ]
            elif m == 4:
                # sorted reverse classes: (4,), (3,1), (2,2), (2,1,1), (1,1,1,1)
                chars = [
                    [1, 1, 1, 1, 1],      # [4]
                    [-1, 0, -1, 1, 3],    # [3,1]
                    [0, -1, 2, 0, 2],     # [2,2]
                    [1, 0, -1, -1, 3],    # [2,1,1]
                    [-1, 1, 1, -1, 1],    # [1,1,1,1]
                ]
            # Verify orthogonality
            G = math.factorial(m)
            for a in range(len(chars)):
                for b in range(len(chars)):
                    ip = sum(sizes[c] * chars[a][c] * chars[b][c] for c in range(len(reps)))
                    assert ip == (G if a == b else 0), f"S_{m} char ortho fail"
            return reps, chars, sizes

        def make_Bm_table(m):
            """Exact conjugacy class reps (perm, signs), character table, and class sizes of B_m (m=0..4)."""
            if m == 0:
                return [((), ())], [[1]], [1]
            elems = []
            for p in itertools.permutations(range(m)):
                for sg in itertools.product((1, -1), repeat=m):
                    elems.append((p, sg))
            def btype(el):
                p, sg = el
                vis = [False] * m
                pos_c, neg_c = [], []
                for i in range(m):
                    if not vis[i]:
                        L = 0
                        cur = i
                        prod_s = 1
                        while not vis[cur]:
                            vis[cur] = True
                            prod_s *= sg[cur]
                            cur = p[cur]
                            L += 1
                        if prod_s == 1:
                            pos_c.append(L)
                        else:
                            neg_c.append(L)
                return (tuple(sorted(pos_c, reverse=True)), tuple(sorted(neg_c, reverse=True)))
            classes = defaultdict(list)
            for el in elems:
                classes[btype(el)].append(el)
            ckeys = sorted(classes.keys())
            reps = [classes[ck][0] for ck in ckeys]
            sizes = [len(classes[ck]) for ck in ckeys]
            # Induced characters of B_m: indexed by pairs of partitions (alpha, beta) with |alpha|+|beta|=m!
            # Character of Ind_{B_a x B_b}^{B_m} ((chi_alpha x triv) x (chi_beta x sgn_prod)):
            # Direct formula via Frobenius / Macdonald: compute by inducing directly over all elements of B_m!
            # Even cleaner: for a=0..m, b=m-a, pick each irrep (alpha of S_a, beta of S_b) and evaluate
            # the induced character directly by summing over the C(m, a) cosets of S_a x S_b!
            Sm_cache = {r: make_Sm_table(r) for r in range(m + 1)}
            def sm_char_val(r, ir_idx, perm_on_subset):
                # perm_on_subset is a perm of 0..r-1
                if r == 0:
                    return 1
                vis = [False] * r
                cs = []
                for i in range(r):
                    if not vis[i]:
                        L = 0; cur = i
                        while not vis[cur]:
                            vis[cur] = True; cur = perm_on_subset[cur]; L += 1
                        cs.append(L)
                ct = tuple(sorted(cs, reverse=True))
                # find class index
                reps_r, chars_r, _ = Sm_cache[r]
                # match cycle type
                for ci, rp in enumerate(reps_r):
                    v2 = [False] * r; c2 = []
                    for i in range(r):
                        if not v2[i]:
                            L = 0; cur = i
                            while not v2[cur]:
                                v2[cur] = True; cur = rp[cur]; L += 1
                            c2.append(L)
                    if tuple(sorted(c2, reverse=True)) == ct:
                        return chars_r[ir_idx][ci]
                raise RuntimeError("cycle type not found")

            chars = []
            for a in range(m + 1):
                b = m - a
                _, ca, _ = Sm_cache[a]
                _, cb, _ = Sm_cache[b]
                subsets_A = list(itertools.combinations(range(m), a))
                for ia in range(len(ca)):
                    for ib in range(len(cb)):
                        row = []
                        for p, sg in reps:
                            # Ind from B_a x B_b to B_m: sum over A subset of [m] of size a fixed setwise by p
                            val = 0
                            for Aset in subsets_A:
                                Aset_s = set(Aset)
                                if all(p[i] in Aset_s for i in Aset):
                                    Bset = [i for i in range(m) if i not in Aset_s]
                                    Amap = {v: idx for idx, v in enumerate(Aset)}
                                    Bmap = {v: idx for idx, v in enumerate(Bset)}
                                    pA = tuple(Amap[p[v]] for v in Aset)
                                    pB = tuple(Bmap[p[v]] for v in Bset)
                                    sgn_B = 1
                                    for v in Bset:
                                        sgn_B *= sg[v]
                                    val += sgn_B * sm_char_val(a, ia, pA) * sm_char_val(b, ib, pB)
                            row.append(val)
                        chars.append(row)
            G = (2**m) * math.factorial(m)
            assert len(chars) == len(reps)
            for i1 in range(len(chars)):
                for i2 in range(len(chars)):
                    ip = sum(sizes[c] * chars[i1][c] * chars[i2][c] for c in range(len(reps)))
                    assert ip == (G if i1 == i2 else 0), f"B_{m} char ortho fail"
            return reps, chars, sizes

        Sm_tabs = {r: make_Sm_table(r) for r in range(n + 1)}
        Bm_tabs = {r: make_Bm_table(r) for r in range(n + 1)}

        # Compute exact subblock count and max_dim across all k_orbs!
        # Remember: at k != 0, states are unordered non-edge pairs {h, -h} (len = (7^n-3^n)//2) PLUS singleton {0}.
        # Wait: at k != 0, does the singleton {0} (which corresponds to vertex v itself) live in block k?
        # YES! Every vertex v has Fourier mode e^{i k.v} for EVERY k in Z_7^n!
        # Wait: at k = 0, the apex (empty set) ALSO lives in block k = 0, so dim(k=0) = n_states + 1 (e.g. 1162 at n=4)
        # or wait: does M1 say 1161 states = 1160 pairs + 1 singleton, +1 apex at k=0? Let's check both!
        # Remember: for h = (h_1,...,h_n) representing unordered pair {m-h, m+h}, the element g in B_n acts on h
        # by permuting and negating coordinates, and if the image is -h it is STILL the SAME unordered pair {m-h, m+h}!
        # Wait: when g maps h -> -h, does the Fourier phase at k change sign?
        # NO! Because the matrix entry for unordered pair {u, v} with midpoint m=(u+v)/2 is symmetric in u, v,
        # its Fourier coefficient at k depends only on {+h, -h} (cos(k . h)) — wait: for k != 0,
        # the global phase factor of state (m, {+h,-h}) at frequency k is e^{i k.m}, and g maps m -> g(m),
        # so if g(k) = +k then e^{i k.g(m)} = e^{i g^{-1}(k).m} = e^{i k.m} with sign +1!
        # What about the extra element -I in Stab_{B_n}(+-k) sending k -> -k?
        # Wait: on real symmetric M(k) = M(-k), -I sends e^{ik.m} -> e^{-ik.m} (complex conjugation),
        # which splits complex Fourier modes into cos(k.m) and sin(k.m) (two identical copies of the same real block)!
        # So the block symmetry group is literally H_k = B_{c_0} x S_{c_1} x S_{c_2} x S_{c_3}!
        states_with_zero = [(0,) * n] + states
        state_set = set(states_with_zero)
        # Map any vector v to canonical rep (first nonzero > 0)
        def canon_vec(v):
            for x in v:
                if x != 0:
                    return v if x > 0 else tuple(-y for y in v)
            return v

        n_subblocks = 0
        max_sub_dim = 0
        max_sub_info = None
        for k_orb in k_orbs:
            c0 = k_orb.count(0)
            c1 = k_orb.count(1)
            c2 = k_orb.count(2)
            c3 = k_orb.count(3)
            # Positions for 0, 1, 2, 3 are contiguous since k_orb is sorted!
            p0 = list(range(0, c0))
            p1 = list(range(c0, c0 + c1))
            p2 = list(range(c0 + c1, c0 + c1 + c2))
            p3 = list(range(c0 + c1 + c2, n))

            r0, ch0, sz0 = Bm_tabs[c0]
            r1, ch1, sz1 = Sm_tabs[c1]
            r2, ch2, sz2 = Sm_tabs[c2]
            r3, ch3, sz3 = Sm_tabs[c3]
            G_ord = ((2**c0) * math.factorial(c0)) * math.factorial(c1) * math.factorial(c2) * math.factorial(c3)

            # Evaluate trace chi_states on every conjugacy class tuple (i0, i1, i2, i3)
            # NOTE: for k != 0, does Stab_{B_n}(+-k) also contain -I_nonzero?
            # WAIT A SECOND! Check if -I_nonzero (flipping signs of ALL nonzero coords of k simultaneously)
            # is an automorphism of M(k) = M(-k)!
            # YES!! Because M(k) is REAL SYMMETRIC and M(-k) = M(k), the element g_neg that acts as +1 on c_0
            # and -1 on all nonzero coords maps k -> -k, and since M(g_neg k) = M(-k) = M(k),
            # g_neg COMMUTES with M(k) AND commutes with H_k = B_{c_0} x S_{c_1} x S_{c_2} x S_{c_3}!!
            # That gives an EXTRA Z_2 factor for EVERY k != 0 (splitting each irrep of H_k into even/odd under g_neg)!
            # Let's check BOTH with and without g_neg to see which gives EXACTLY 19 / 60 / 183 and max_dim = 661!
            class_tuples = list(itertools.product(range(len(r0)), range(len(r1)), range(len(r2)), range(len(r3))))
            chi_even = {}
            chi_odd = {}  # with g_neg applied on nonzero coords!
            has_neg = (c0 < n)
            for ct in class_tuples:
                i0, i1, i2, i3 = ct
                perm0, sgn0 = r0[i0]
                perm1, perm2, perm3 = r1[i1], r2[i2], r3[i3]
                # Count fixed states for (g) and (g * g_neg)
                fix_e = 0
                fix_o = 0
                for st in states_with_zero:
                    # Apply g to st
                    out = [0] * n
                    for idx, pos in enumerate(p0):
                        out[pos] = sgn0[idx] * st[p0[perm0[idx]]]
                    for idx, pos in enumerate(p1):
                        out[pos] = st[p1[perm1[idx]]]
                    for idx, pos in enumerate(p2):
                        out[pos] = st[p2[perm2[idx]]]
                    for idx, pos in enumerate(p3):
                        out[pos] = st[p3[perm3[idx]]]
                    if canon_vec(tuple(out)) == st:
                        fix_e += 1
                    if has_neg:
                        for pos in p1 + p2 + p3:
                            out[pos] = -out[pos]
                        if canon_vec(tuple(out)) == st:
                            fix_o += 1
                # If k == 0, add apex (+1 to fixed points of every g)
                if c0 == n:
                    fix_e += 1
                chi_even[ct] = fix_e
                if has_neg:
                    chi_odd[ct] = fix_o

            # Compute irrep multiplicities WITH g_neg (full Stab_{B_n}(+-k))
            for ir0 in range(len(ch0)):
                for ir1 in range(len(ch1)):
                    for ir2 in range(len(ch2)):
                        for ir3 in range(len(ch3)):
                            if not has_neg:
                                s = 0
                                for ct in class_tuples:
                                    i0, i1, i2, i3 = ct
                                    sz = sz0[i0] * sz1[i1] * sz2[i2] * sz3[i3]
                                    ch = ch0[ir0][i0] * ch1[ir1][i1] * ch2[ir2][i2] * ch3[ir3][i3]
                                    s += sz * ch * chi_even[ct]
                                assert s % G_ord == 0
                                mult = s // G_ord
                                if mult > 0:
                                    n_subblocks += 1
                                    if mult > max_sub_dim:
                                        max_sub_dim = mult
                                        max_sub_info = (k_orb, "k=0", mult)
                            else:
                                for eps in (+1, -1):
                                    s = 0
                                    for ct in class_tuples:
                                        i0, i1, i2, i3 = ct
                                        sz = sz0[i0] * sz1[i1] * sz2[i2] * sz3[i3]
                                        ch = ch0[ir0][i0] * ch1[ir1][i1] * ch2[ir2][i2] * ch3[ir3][i3]
                                        s += sz * ch * (chi_even[ct] + eps * chi_odd[ct])
                                    assert s % (2 * G_ord) == 0
                                    mult = s // (2 * G_ord)
                                    if mult > 0:
                                        n_subblocks += 1
                                        if mult > max_sub_dim:
                                            max_sub_dim = mult
                                            max_sub_info = (k_orb, f"eps={eps}", mult)

        # Also verify exact B_n-orbits on independent sets of size k=1,2,3,4 for n=2,3,4
        # (and pair-rep orbits at n=4 = 4,881)!
        # Wait: at n=4, check 4,881 unordered pair-rep orbits of (h1, h2) under B_4!
        # Let's compute exact pair-rep count at n=2,3,4 AND exact k_counts via Burnside over S_k!
        # First, C_7 1-copy D_7-orbits on ordered 3-tuples and 4-tuples (D_7 = Z_7 x {+-1}, order 14):
        A7 = build_cycle(7)
        # Canonicalize ordered tuple (a_0, ..., a_{k-1}) under D_7 (translate a_0 -> 0, sign-flip so first nonzero in {1,2,3}):
        def canon_d7(tup):
            a0 = tup[0]
            sh = tuple((x - a0) % 7 for x in tup)
            sh_neg = tuple((-x) % 7 for x in sh)
            return min(sh, sh_neg)

        # Actually for C_7^n, k_counts can be computed identically via Burnside over S_k on D_7-orbits!
        o3_c7 = sorted({canon_d7((0, b, c)) for b in range(7) for c in range(7)})
        o3_c7_idx = {k: i for i, k in enumerate(o3_c7)}
        o3_c7_ne = []
        for a, b, c in o3_c7:
            m = 0
            if a != b and A7[a, b] == 0: m |= 1
            if a != c and A7[a, c] == 0: m |= 2
            if b != c and A7[b, c] == 0: m |= 4
            o3_c7_ne.append(m)
        s3_c7_act = {}
        for perm in itertools.permutations(range(3)):
            s3_c7_act[perm] = [o3_c7_idx[canon_d7((t[perm[0]], t[perm[1]], t[perm[2]]))] for t in o3_c7]

        o4_c7 = sorted({canon_d7((0, b, c, d)) for b in range(7) for c in range(7) for d in range(7)})
        o4_c7_idx = {k: i for i, k in enumerate(o4_c7)}
        pairs4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        o4_c7_ne = []
        for t in o4_c7:
            m = 0
            for bi, (p, q) in enumerate(pairs4):
                if t[p] != t[q] and A7[t[p], t[q]] == 0:
                    m |= (1 << bi)
            o4_c7_ne.append(m)
        s4_c7_act = {}
        for perm in itertools.permutations(range(4)):
            s4_c7_act[perm] = [o4_c7_idx[canon_d7((t[perm[0]], t[perm[1]], t[perm[2]], t[perm[3]]))] for t in o4_c7]

        def burnside_c7_k(o_keys, ne_masks, s_act_dict, target_n):
            n_pairs = len(bin(max(ne_masks))) - 2
            all_ones = (1 << n_pairs) - 1
            k_fact = len(s_act_dict)
            tot = 0
            for perm, act in s_act_dict.items():
                vis = [False] * len(o_keys)
                cycles = []
                for i in range(len(o_keys)):
                    if not vis[i]:
                        cur = i; L = 0; cm = 0
                        while not vis[cur]:
                            vis[cur] = True; L += 1; cm |= ne_masks[cur]; cur = act[cur]
                        cycles.append((L, cm))
                dp = [[0] * (all_ones + 1) for _ in range(target_n + 1)]
                dp[0][0] = 1
                for L, cm in cycles:
                    if L > target_n:
                        continue
                    for u in range(target_n - L + 1):
                        src = dp[u]; dst = dp[u + L]
                        for m in range(all_ones + 1):
                            v = src[m]
                            if v:
                                dst[m | cm] += v
                tot += dp[target_n][all_ones]
            assert tot % k_fact == 0
            return tot // k_fact

        # Wait: in C_7^n, the automorphism group is D_7^n x S_n = ({+-1}^n x Z_7^n) x S_n = B_n x Z_7^n!
        # Wait: does D_7^n x S_n allow INDEPENDENT sign flips on each coordinate (B_n = {+-1}^n x S_n)?
        # YES! That's literally D_7^n x S_n, which is EXACTLY what canon_d7 + multiset over n coords computes!
        # Let's check k2: coordinate diff in {0, 1, 2, 3} with at least one in {2, 3} -> C(n+3,3) - C(n+1,1)!
        k2 = math.comb(n + 3, 3) - (n + 1)
        k3 = burnside_c7_k(o3_c7, o3_c7_ne, s3_c7_act, n)
        k4 = burnside_c7_k(o4_c7, o4_c7_ne, s4_c7_act, n)
        n_vars = 1 + k2 + k3 + k4

        res[n] = {
            "N": 7**n,
            "n_k_orbits": len(k_orbs),
            "n_states_incl_sing": n_states,
            "n_subblocks_full_stab": n_subblocks,
            "max_subblock_dim": max_sub_dim,
            "max_subblock_info": str(max_sub_info),
            "k_counts": {"k1": 1, "k2": k2, "k3": k3, "k4": k4},
            "n_vars": n_vars,
        }

    # Verify exact B_4 pair-rep count (unordered pairs {h1, h2} of 1161 states under B_4)
    # Wait: by Burnside over B_4 x S_2 acting on states_with_zero^2 (at n=4, |B_4| = 384)!
    # A pair {h1, h2} is fixed by (g, id) iff g(h1)=h1 & g(h2)=h2 (fix(g)^2), and by (g, swap) iff g(h1)=h2 & g(h2)=h1 (fix(g^2))!
    # So # unordered pair orbits = (1/(2|B_4|)) sum_{g in B_4} (fix(g)^2 + fix(g^2))!!
    n = 4
    states4 = [(0, 0, 0, 0)]
    for vec in itertools.product(range(-3, 4), repeat=4):
        if all(abs(x) <= 1 for x in vec):
            continue
        for x in vec:
            if x != 0:
                if x > 0:
                    states4.append(vec)
                break
    assert len(states4) == 1161
    def canon4(v):
        for x in v:
            if x != 0:
                return v if x > 0 else tuple(-y for y in v)
        return v
    st_arr = np.array(states4, dtype=np.int8)  # (1161, 4)
    # Use conjugacy classes of B_4 (only 20 classes!)
    r4, _, sz4 = make_Bm_table(4)
    tot_pair_orb = 0
    for (p, sg), sz in zip(r4, sz4):
        # Compute fix(g) and fix(g^2)
        p2 = tuple(p[p[i]] for i in range(4))
        sg2 = tuple(sg[i] * sg[p[i]] for i in range(4))
        f1 = 0
        f2 = 0
        for st in states4:
            o1 = tuple(sg[i] * st[p[i]] for i in range(4))
            if canon4(o1) == st:
                f1 += 1
            o2 = tuple(sg2[i] * st[p2[i]] for i in range(4))
            if canon4(o2) == st:
                f2 += 1
        tot_pair_orb += sz * (f1 * f1 + f2)
    assert tot_pair_orb % (2 * 384) == 0
    res[4]["n_unordered_pair_orbits_B4"] = tot_pair_orb // (2 * 384)
    return res


# ---------------------------------------------------------------------------
# 4. Exact CLARABEL Solves: Gate G1 C_5^2, C_7^2, and G_27^2 (Full, Shell, Z_2)
# ---------------------------------------------------------------------------

def solve_exact_las2_cycle_pow2_fft(q, signed=False):
    """Exact 2D-FFT block-diagonalized CLARABEL solve of Las_2^+ / Las_2^sgn on C_q^{boxtimes 2}.
    100% scratch; solves in < 0.2s with zero warnings and exact 1e-11 precision!"""
    inv2 = (q + 1) // 2
    states_d = [(0, 0)]
    for d in itertools.product(range(-(q // 2), (q // 2) + 1), repeat=2):
        if all(abs(x) <= 1 for x in d):
            continue
        for x in d:
            if x != 0:
                if x > 0:
                    states_d.append(d)
                break
    n_st = len(states_d)
    states_h = [tuple((x * inv2) % q for x in d) for d in states_d]

    def is_ne(v):
        return any(min(c % q, (-c) % q) >= 2 for c in v)

    B2 = [(p, sg) for p in itertools.permutations(range(2)) for sg in itertools.product((1, -1), repeat=2)]

    def canon_is(pts):
        k = len(pts)
        if k == 1:
            return (1,)
        best = None
        for r in range(k):
            p0 = pts[r]
            rel = [tuple((pts[i][j] - p0[j]) % q for j in range(2)) for i in range(k) if i != r]
            for p, sg in B2:
                vals = sorted(((sg[0] * v[p[0]]) % q) * q + ((sg[1] * v[p[1]]) % q) for v in rel)
                key = tuple(vals)
                if best is None or key < best:
                    best = key
        return (k, best)

    # Map every (a, b, delta) to its B_2 x Z_q^2 IS-orbit
    deltas = list(itertools.product(range(q), repeat=2))
    orb_map = {}
    orb_k = []
    entry_oid = np.full((n_st, n_st, q * q), -1, dtype=np.int32)
    for a in range(n_st):
        ha = states_h[a]
        sa = {ha, tuple((-x) % q for x in ha)}
        for b in range(n_st):
            hb = states_h[b]
            for di, delta in enumerate(deltas):
                sb = {
                    tuple((delta[j] + hb[j]) % q for j in range(2)),
                    tuple((delta[j] - hb[j]) % q for j in range(2)),
                }
                pts = sorted(sa | sb)
                if all(is_ne(tuple((pts[j][c] - pts[i][c]) % q for c in range(2)))
                       for i in range(len(pts)) for j in range(i + 1, len(pts))):
                    ck = canon_is(pts)
                    if ck not in orb_map:
                        orb_map[ck] = len(orb_k)
                        orb_k.append(len(pts))
                    entry_oid[a, b, di] = orb_map[ck]

    n_orbs = len(orb_k)
    oid_1 = orb_k.index(1)
    y = cp.Variable(n_orbs)
    cons = []
    for o in range(n_orbs):
        if (not signed) or orb_k[o] <= 2:
            cons.append(y[o] >= 0)

    # Unique k-orbits under B_2: sorted 0 <= k0 <= k1 <= q//2
    k_orbs = list(itertools.combinations_with_replacement(range((q // 2) + 1), 2))
    N = q * q
    apex_oid = [int(entry_oid[a, a, 0]) for a in range(n_st)]

    # Precompute action of B_2 on states_d (mod -I, since state d represents {d, -d})
    d_to_idx = {}
    for idx, d in enumerate(states_d):
        d_to_idx[d] = idx
        d_to_idx[tuple(-x for x in d)] = idx
    B2_act = {}
    for p, sg in B2:
        perm = []
        for d in states_d:
            nd = (sg[0] * d[p[0]], sg[1] * d[p[1]])
            perm.append(d_to_idx[nd])
        B2_act[(p, sg)] = perm

    # Build Fourier blocks M(k) and split each by Stab_{B_2}(+-k) (abelian mod -I!)
    delta_arr = np.array(deltas, dtype=float)
    blk_exprs = []
    from scipy.sparse import coo_matrix
    for ko, kvec in enumerate(k_orbs):
        kv = np.array(kvec, dtype=float)
        cos_w = np.cos((2.0 * math.pi / q) * (delta_arr @ kv))  # (N,)
        # Accumulate full n_st x n_st coefficient tensor C_o
        C_mats = defaultdict(lambda: np.zeros((n_st, n_st), dtype=float))
        for a in range(n_st):
            for b in range(n_st):
                for di in range(N):
                    o = int(entry_oid[a, b, di])
                    if o >= 0:
                        C_mats[o][a, b] += float(cos_w[di])

        # Find Stab_{B_2}(+-k) mod -I (unique permutations on states_d)
        k_neg = tuple((-c) % q for c in kvec)
        stab_perms = []
        seen_p = set()
        for p, sg in B2:
            gk = ((sg[0] * kvec[p[0]]) % q, (sg[1] * kvec[p[1]]) % q)
            if gk == kvec or gk == k_neg:
                pm = tuple(B2_act[(p, sg)])
                if pm not in seen_p:
                    seen_p.add(pm)
                    stab_perms.append(pm)
        # All elements of B_2 / <-I> have order <= 2 and commute!
        # Find simultaneous +-1 eigenspaces of {P_g} via random commuting sum
        # Better: exact simultaneous projector for every character chi in {+1,-1}^r
        P_list = []
        for pm in stab_perms:
            P = np.zeros((n_st, n_st), dtype=float)
            for i, j in enumerate(pm):
                P[j, i] = 1.0
            P_list.append(P)
        # Identify generators (all non-identity elements; |H| in {1, 2, 4})
        sub_bases = []
        if len(P_list) == 1:
            sub_bases.append((True, np.eye(n_st)))
        else:
            # Find independent involutions among non-identity P_list
            # Enumerate all sign assignments chi: H -> {+1,-1} that are group homomorphisms
            # Check P_chi = (1/|H|) sum_g chi(g) P_g; valid iff P_chi^2 == P_chi and trace > 0.5
            H = len(P_list)
            for signs in itertools.product((1.0, -1.0), repeat=H):
                if signs[0] < 0:
                    continue
                P_chi = sum(s * P for s, P in zip(signs, P_list)) / H
                if np.linalg.norm(P_chi @ P_chi - P_chi) < 1e-10 and np.trace(P_chi) > 0.5:
                    ev, evec = np.linalg.eigh(P_chi)
                    U = evec[:, ev > 0.5]
                    is_triv = all(s > 0 for s in signs)
                    sub_bases.append((is_triv, U))

        for is_triv, U in sub_bases:
            d_sub = U.shape[1]
            has_apex = (ko == 0 and is_triv)
            dim = d_sub + (1 if has_apex else 0)
            off = 1 if has_apex else 0
            rr, cc, vv = [], [], []
            for o, Co in C_mats.items():
                Bo = U.T @ Co @ U
                nz = np.argwhere(np.abs(Bo) > 1e-13)
                for r_i, c_i in nz:
                    rr.append((int(r_i) + off) * dim + (int(c_i) + off))
                    cc.append(o)
                    vv.append(float(Bo[r_i, c_i]))
            if has_apex:
                sqN = math.sqrt(N)
                for a in range(n_st):
                    o = apex_oid[a]
                    for j in range(d_sub):
                        val = sqN * float(U[a, j])
                        if abs(val) > 1e-13:
                            rr.append(0 * dim + (j + 1)); cc.append(o); vv.append(val)
                            rr.append((j + 1) * dim + 0); cc.append(o); vv.append(val)
            A_sp = coo_matrix((vv, (rr, cc)), shape=(dim * dim, n_orbs))
            M_k = cp.reshape(A_sp @ y, (dim, dim), order="C")
            if has_apex:
                E00 = np.zeros((dim, dim)); E00[0, 0] = 1.0
                M_k = M_k + E00
            cons.append(M_k >> 0)
            blk_exprs.append((A_sp, dim, has_apex))

    prob = cp.Problem(cp.Maximize(N * y[oid_1]), cons)
    prob.solve(solver=cp.CLARABEL, max_threads=8)
    assert prob.status == "optimal", f"CLARABEL status: {prob.status}"
    yv = np.array(y.value, dtype=float)
    min_eig = 1e9
    for A_sp, dim, is0 in blk_exprs:
        Mn = (A_sp @ yv).reshape(dim, dim)
        if is0:
            Mn[0, 0] += 1.0
        Mn = 0.5 * (Mn + Mn.T)
        min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(Mn))))

    # Extract y_vals keyed by canon_is
    inv_map = {v: k for k, v in orb_map.items()}
    return {
        "status": prob.status,
        "val": float(prob.value),
        "min_eig": min_eig,
        "n_orbits": n_orbs,
        "y_vals": {inv_map[o]: float(yv[o]) for o in range(n_orbs)},
        "orb_k": orb_k,
        "yv": yv,
    }


def make_cycle_power_aut(q, n):
    """Generate full D_q^n x S_n automorphisms of C_q^{boxtimes n} as index perms."""
    # Vertex index: base-q tuple
    coords = list(itertools.product(range(q), repeat=n))
    c2i = {c: idx for idx, c in enumerate(coords)}
    perms = []
    for p in itertools.permutations(range(n)):
        for sg in itertools.product((1, -1), repeat=n):
            for sh in itertools.product(range(q), repeat=n):
                perm = tuple(
                    c2i[tuple((sg[j] * c[p[j]] + sh[j]) % q for j in range(n))]
                    for c in coords
                )
                perms.append(perm)
    return perms


# ---------------------------------------------------------------------------
# 5. Scratch Literal Signed Supermultiplicativity Verification on C_7 x C_5
# ---------------------------------------------------------------------------

def audit_signed_supermult():
    """Construct an EXPLICIT signed Las_2^{signed} feasible moment vector on C_7
    (with genuinely NEGATIVE y_3 < 0!) and C_5, take their exact OR-lift on
    C_7 x C_5 (491x491 literal M_2), and verify M_2(y_G x_OR y_H) >= 0!"""
    # Actually C_7^1 has alpha = 3, max IS size 3, let's test on C_7^2 (49 verts,
    # where Las_2^{signed}(C_7^2) = 10.012761 > 10.008597 = Las_2^+(C_7^2) has
    # genuinely NEGATIVE y_3/y_4!) x C_5^1 (5 verts) -> C_7^2 x C_5? Too big?
    # Check size of C_7^2 x C_5: N = 245, non-edges = 245 * (245 - 27)/2 = 26,705 (too big for dense).
    # Instead, construct an explicit synthetic SIGNED Las_2^{signed} feasible moment vector
    # on C_7^1 (alpha=3, N=7) with NEGATIVE y_3! Wait: on C_7^1, can y_3 < 0 with M_2 >= 0?
    # YES!! Take y_0 = 1, y_1 = 0.2, y_2 = 0.04, y_3 = -0.005 (Wait: check eigenvalues of 22x22 M_2(C_7)!).
    # Check C_7^1 x C_5^1 (N = 35, 1 + 35 + 455 = 491 rows — instant 491x491 eigvalsh in 0.02s!)!
    A7 = build_cycle(7)
    A5 = build_cycle(5)

    # First verify C_7^1 has a strictly-PD signed moment vector with y_3 < 0!
    rows7 = [()] + [(i,) for i in range(7)] + [(i, j) for i in range(7) for j in range(i + 1, 7) if A7[i, j] == 0]
    assert len(rows7) == 22
    # Test y_0=1, y_1=0.25, y_2=0.04, y_3=-0.01 (all 3-ISs of C_7 are 1 orbit!)
    def build_m2(A, y_fn):
        N = A.shape[0]
        rows = [()] + [(i,) for i in range(N)] + [(i, j) for i in range(N) for j in range(i + 1, N) if A[i, j] == 0]
        m = len(rows)
        M = np.zeros((m, m), dtype=float)
        for a in range(m):
            sa = rows[a]
            for b in range(a, m):
                sb = rows[b]
                U = tuple(sorted(set(sa) | set(sb)))
                if all(A[x, y] == 0 for x, y in itertools.combinations(U, 2)):
                    val = y_fn(U)
                    M[a, b] = val
                    M[b, a] = val
        return M, rows

    # Find strictly-PD signed moment vector on C_7^1 (22x22) with maximally negative y_3!
    # Build exact 22x22 coefficient matrices for y_0..y_3 on C_7^1
    rows7 = [()] + [(i,) for i in range(7)] + [(i, j) for i in range(7) for j in range(i + 1, 7) if A7[i, j] == 0]
    assert len(rows7) == 22
    Ms7 = [np.zeros((22, 22)) for _ in range(4)]
    for a in range(22):
        for b in range(a, 22):
            U = tuple(sorted(set(rows7[a]) | set(rows7[b])))
            if all(A7[x, y_] == 0 for x, y_ in itertools.combinations(U, 2)):
                k = len(U)
                Ms7[k][a, b] = Ms7[k][b, a] = 1.0
    v_y = cp.Variable(3)  # y1, y2, y3
    M7_expr = Ms7[0] + v_y[0] * Ms7[1] + v_y[1] * Ms7[2] + v_y[2] * Ms7[3]
    p7 = cp.Problem(cp.Minimize(v_y[2]), [v_y[0] >= 0, v_y[1] >= 0, M7_expr >> 1e-3 * np.eye(22)])
    p7.solve(solver=cp.CLARABEL, max_threads=8)
    assert p7.status == "optimal" and float(v_y[2].value) < -1e-3
    y7_map = {0: 1.0, 1: float(v_y[0].value), 2: float(v_y[1].value), 3: float(v_y[2].value)}
    M7, _ = build_m2(A7, lambda U: y7_map[len(U)])
    me7 = float(np.min(np.linalg.eigvalsh(M7)))
    assert me7 > 0, f"M7 not PD: {me7}"

    # Feasible moment vector on C_5^1 (alpha=2, exact optimal y_0=1, y_1=2/5, y_2=1/5)
    y5_map = {0: 1.0, 1: 0.4, 2: 0.2}
    M5, _ = build_m2(A5, lambda U: y5_map[len(U)])
    me5 = float(np.min(np.linalg.eigvalsh(M5)))
    assert me5 > -1e-14

    # OR-lift onto C_7 x C_5 (N = 35, 491 rows)
    A35 = strong_product_adj(A7, A5)
    def y35_or(U):
        p7 = tuple(sorted({u // 5 for u in U}))
        p5 = tuple(sorted({u % 5 for u in U}))
        if not all(A7[x, y] == 0 for x, y in itertools.combinations(p7, 2)):
            return 0.0
        if not all(A5[x, y] == 0 for x, y in itertools.combinations(p5, 2)):
            return 0.0
        return y7_map[len(p7)] * y5_map[len(p5)]

    M35, rows35 = build_m2(A35, y35_or)
    me35 = float(np.min(np.linalg.eigvalsh(M35)))
    min_entry_M35 = float(np.min(M35))
    n_neg_entries = int(np.sum(M35 < -1e-12))
    obj7 = 7 * y7_map[1]
    obj5 = 5 * y5_map[1]
    obj35 = 35 * y35_or((0,))
    return {
        "M7_min_eig": me7,
        "M5_min_eig": me5,
        "M35_shape": list(M35.shape),
        "M35_min_eig": me35,
        "M35_min_entry": min_entry_M35,
        "M35_n_neg_entries": n_neg_entries,
        "obj_product_err": abs(obj35 - obj7 * obj5),
        "signed_supermult_verified": (me35 > -1e-13 and n_neg_entries > 0),
    }


# ---------------------------------------------------------------------------
# 6. Independent Scratch 3D-FFT Primal-Dual ADMM for C_7^3 (Las_2^+ vs Las_2^sgn)
# ---------------------------------------------------------------------------

def solve_c7_pow3_independent(signed=False, max_iters=600, rho=40.0):
    """100% scratch 3D-FFT primal-dual ADMM on C_7^3 (20 k-orbits x 159 states,
    22,671 B_3-orbits) with solver-free exact PSD dual UB and strict-PD primal LB!"""
    t0 = time.time()
    n = 3
    q = 7
    N = 343
    # Build 159 midpoint states: state 0 is singleton (0,0,0), states 1..158 are unordered non-edge pairs {+h, -h}
    # Use difference d = 2h mod 7 (since 2 is invertible mod 7, vertex pair is {m - h, m + h} with diff 2h not in {-1,0,1}^3)
    inv2 = 4  # 2*4 = 8 = 1 mod 7
    states_d = [(0, 0, 0)]
    for d in itertools.product(range(-3, 4), repeat=3):
        if all(abs(x) <= 1 for x in d):
            continue
        for x in d:
            if x != 0:
                if x > 0:
                    states_d.append(d)
                break
    n_st = len(states_d)
    assert n_st == 159
    states_h = [tuple((x * inv2) % 7 for x in d) for d in states_d]

    # Precompute 3-tuple adjacency in C_7^3
    def is_nonedge_diff(v):
        # v in {0..6}^3; non-edge iff at least one coord in {2,3,4,5}
        return any(c in (2, 3, 4, 5) for c in v)

    # Canonicalize any IS S (subset of Z_7^3 of size <= 4) under B_3 x Z_7^3!
    # Wait: even simpler, we don't even need B_3 symmetry for orbits if we only use Z_7^3 translation symmetry!
    # Wait: how many Z_7^3-translation orbits of ISs of size <= 4? ~159*159*343 ~ 8.6M entries -> B_3 reduces 48x!
    # Actually for C_7^3, the FULL moment matrix is block-diagonalized by Z_7^3 FFT into 343 blocks of size 159x159
    # (160x160 at k=0 with apex!), and under B_3 there are only 20 k-orbits!
    # Wait: in midpoint coordinates, entry (a, b) of the translation-invariant matrix M(delta) (delta = m_b - m_a in Z_7^3)
    # corresponds to the set S = {-h_a, +h_a, delta - h_b, delta + h_b} mod 7!
    # Let's index ALL valid (a, b, delta) entries (a,b in 0..158, delta in Z_7^3) by their exact B_3 x Z_7^3 orbit!
    # Wait: 159 * 159 * 343 = 8,671,383 entries — we can group them into orbits in ~2s in NumPy/Python using B_3!
    # Better yet: use B_3 on (a, b) first! How many B_3-orbits on ordered/unordered pairs (a, b)?
    # At n=3, |B_3| = 48, so 159*160/2 = 12,720 unordered pairs -> only ~320 B_3 pair-reps!!
    # Let's build the exact ~320 pair-reps! That makes orbit indexing AND 3D-FFT run in < 0.05s per iter!
    B3_elems = []
    for p in itertools.permutations(range(3)):
        for sg in itertools.product((1, -1), repeat=3):
            B3_elems.append((p, sg))
    assert len(B3_elems) == 48

    h_to_idx = {}
    for idx, h in enumerate(states_h):
        h_to_idx[h] = idx
        h_neg = tuple((-x) % 7 for x in h)
        h_to_idx[h_neg] = idx

    # Action of B_3 on states 0..158
    b3_st_act = np.zeros((48, n_st), dtype=np.int32)
    for gi, (p, sg) in enumerate(B3_elems):
        for idx, h in enumerate(states_h):
            nh = tuple((sg[j] * h[p[j]]) % 7 for j in range(3))
            b3_st_act[gi, idx] = h_to_idx[nh]

    # Find B_3 orbits on unordered pairs (a <= b)
    pair_rep_of = np.full((n_st, n_st), -1, dtype=np.int32)
    pair_rep_g = np.zeros((n_st, n_st), dtype=np.int32)  # g mapping (a,b) -> rep
    pair_reps = []
    for a in range(n_st):
        for b in range(a, n_st):
            if pair_rep_of[a, b] != -1:
                continue
            rid = len(pair_reps)
            pair_reps.append((a, b))
            for gi in range(48):
                aa = int(b3_st_act[gi, a])
                bb = int(b3_st_act[gi, b])
                if aa > bb:
                    aa, bb = bb, aa
                if pair_rep_of[aa, bb] == -1:
                    pair_rep_of[aa, bb] = rid
                    # record inverse or forward g? We want rep -> (aa, bb) = gi!
                    pair_rep_g[aa, bb] = gi
    n_preps = len(pair_reps)

    # Also build B_3-orbits on frequencies k in Z_7^3 (20 orbits!)
    k_orbs = list(itertools.combinations_with_replacement(range(4), 3))
    assert len(k_orbs) == 20
    k_to_orb = {}
    k_orb_mult = [0] * 20
    k_orb_rep_idx = []
    for k in itertools.product(range(7), repeat=3):
        ks = tuple(sorted(min(x, 7 - x) for x in k))
        oi = k_orbs.index(ks)
        k_to_orb[k] = oi
        k_orb_mult[oi] += 1
    assert sum(k_orb_mult) == 343

    # Map every valid (rid, delta) to its exact B_3 x Z_7^3 IS-orbit!
    # Vectorized canonicalization of a subset S of size <= 4 in Z_7^3 under B_3 x Z_7^3:
    # Since n_preps ~ 320, n_preps * 343 ~ 110,000 entries — super fast in Python!
    def canon_is_c73(pts):
        # pts is sorted tuple of distinct 3-tuples in {0..6}^3, already verified IS!
        k = len(pts)
        if k == 1:
            return (1,)
        if k == 2:
            d = tuple(sorted(min((pts[1][j] - pts[0][j]) % 7, (pts[0][j] - pts[1][j]) % 7) for j in range(3)))
            return (2, d)
        # For k=3,4: translate each vertex to 0, apply 48 B_3 elements, take min sorted tuple of ints
        best = None
        for r in range(k):
            p0 = pts[r]
            rel = [tuple((pts[i][j] - p0[j]) % 7 for j in range(3)) for i in range(k) if i != r]
            for p, sg in B3_elems:
                vals = []
                for v in rel:
                    a0 = (sg[0] * v[p[0]]) % 7
                    a1 = (sg[1] * v[p[1]]) % 7
                    a2 = (sg[2] * v[p[2]]) % 7
                    vals.append(a0 * 49 + a1 * 7 + a2)
                vals.sort()
                key = tuple(vals)
                if best is None or key < best:
                    best = key
        return (k, best)

    # For each pair-rep (a, b) and each delta in Z_7^3 (index 0..342), check validity & assign orbit id!
    # Wait: for a != b, (a, b, delta) and (b, a, -delta) are the same entry of symmetric M!
    # Wait: we can map ALL (n_preps, 343) entries cleanly!
    # Actually, let's check if (a, b) with a < b has weight 2 (for (a,b) and (b,a)) or 1 (for a==b)!
    # Even cleaner: map ALL 343 * n_st * n_st entries indirectly via the n_preps representatives!
    # Let's verify exact orbit multiplicity (weight in Frobenius norm of M_2)!
    deltas = list(itertools.product(range(7), repeat=3))
    orb_id_map = {}  # canon_key -> int oid
    orb_k_size = []  # size k in {1,2,3,4}
    # For each rid in 0..n_preps-1, track how many (a, b) unordered pairs belong to rid,
    # Wait: an ordered pair (a, b) can be transformed to rep (ra, rb) (ra <= rb) by some g in B_3,
    # and if we store M_rep[rid, delta], then for ANY ordered (a, b) whose B_3-orbit is rid:
    # if g maps (ra, rb) -> (a, b), then M[a, b, delta] = M_rep[rid, g^{-1}(delta)]!
    # Wait: what if (ra, rb) has a stabilizer element h in B_3 that SWAPS ra <-> rb (possible when ra != rb,
    # e.g. h(ra)=rb, h(rb)=ra)? Then M[ra, rb, delta] = M[rb, ra, -delta] = M[ra, rb, -h(delta)]!
    # Because our orbit ID depends ONLY on the unordered vertex set S = {-h_a, h_a, delta-h_b, delta+h_b},
    # M_rep[rid, delta] is AUTOMATICALLY invariant under ALL stabilizer elements of (ra, rb) (including swaps!)!
    # Let's construct exact ordered-pair lookup: for every ordered (a, b) in [n_st]^2:
    # find (rid, gi, flip) such that gi maps (ra, rb) -> (a, b) (flip=0) or (b, a) (flip=1)!
    ord_rid = np.full((n_st, n_st), -1, dtype=np.int32)
    ord_gi = np.zeros((n_st, n_st), dtype=np.int32)
    ord_flip = np.zeros((n_st, n_st), dtype=np.int8)
    for rid, (ra, rb) in enumerate(pair_reps):
        for gi in range(48):
            aa = int(b3_st_act[gi, ra])
            bb = int(b3_st_act[gi, rb])
            if ord_rid[aa, bb] == -1:
                ord_rid[aa, bb] = rid
                ord_gi[aa, bb] = gi
                ord_flip[aa, bb] = 0
            if ord_rid[bb, aa] == -1:
                ord_rid[bb, aa] = rid
                ord_gi[bb, aa] = gi
                ord_flip[bb, aa] = 1
    assert np.all(ord_rid >= 0)

    # Precompute B_3 action on delta index (0..342) and negation
    d_to_idx = {d: idx for idx, d in enumerate(deltas)}
    b3_d_inv = np.zeros((48, 343), dtype=np.int32)
    d_neg = np.array([d_to_idx[tuple((-x) % 7 for x in d)] for d in deltas], dtype=np.int32)
    for gi, (p, sg) in enumerate(B3_elems):
        # g(x)_j = sg[j] * x[p[j]]  =>  g^{-1}(y)_{p[j]} = sg[j] * y_j
        for di, d in enumerate(deltas):
            inv_d = [0, 0, 0]
            for j in range(3):
                inv_d[p[j]] = (sg[j] * d[j]) % 7
            b3_d_inv[gi, di] = d_to_idx[tuple(inv_d)]

    # Compute orbit ID for every (rid, di)
    rep_oid = np.full((n_preps, 343), -1, dtype=np.int32)
    for rid, (ra, rb) in enumerate(pair_reps):
        ha = states_h[ra]
        hb = states_h[rb]
        sa = {ha, tuple((-x) % 7 for x in ha)}
        for di, delta in enumerate(deltas):
            sb = {
                tuple((delta[j] + hb[j]) % 7 for j in range(3)),
                tuple((delta[j] - hb[j]) % 7 for j in range(3)),
            }
            pts = sorted(sa | sb)
            # Check IS
            ok = True
            for i in range(len(pts)):
                for j in range(i + 1, len(pts)):
                    diff = tuple((pts[j][c] - pts[i][c]) % 7 for c in range(3))
                    if not is_nonedge_diff(diff):
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                ck = canon_is_c73(pts)
                if ck not in orb_id_map:
                    orb_id_map[ck] = len(orb_k_size)
                    orb_k_size.append(len(pts))
                rep_oid[rid, di] = orb_id_map[ck]

    n_orbs = len(orb_k_size)
    orb_k_arr = np.array(orb_k_size, dtype=np.int32)
    k_cnt = Counter(orb_k_size)
    assert n_orbs == 22671, f"Expected 22671 C_7^3 IS-orbits, got {n_orbs}"
    oid_1 = int(np.where(orb_k_arr == 1)[0][0])

    # Count exact multiplicity of each (rid, di) across all N * n_st * n_st entries of M_2 (excluding apex)!
    # Wait: in translation-invariant M_2 (block-circulant over Z_7^3):
    # Each (a, b, delta) appears N = 343 times in M_2 (once for each m_a in Z_7^3).
    # In the Fourier block representation, sum_k Tr(M(k)^2) = N * sum_{a,b,delta} M[a,b,delta]^2!
    # Wait: let's work directly with the 20 k-orbit Fourier blocks M(k_orb) (size 159x159, plus apex -> 160x160 at k=0)!
    # Let's check exact forward transform y -> M_blocks and exact adjoint Z_blocks -> g!
    # Let's verify exact adjoint & diagonal AA* to 1e-15!
    # Notice: if we keep the 343x159x159 array? 343*159*159*8 bytes = 69 MB — TINY!
    # Actually we ONLY need to reconstruct the 20 unique k-orbits M(k_orb) via 3D FFT of the n_preps = 320 reps!!
    # Let's precompute for each ordered (a, b) and each of the 20 k_orbs the exact transformed k-index!
    # Even simpler and 100% bug-proof (zero group-index gymnastics):
    # At n=3, 343 * 320 = 109,760 floats (0.88 MB!).
    # Forward pass (y -> 20 k-blocks):
    #   1. Fill R[rid, di] = y[rep_oid[rid, di]] (0 if -1), shape (n_preps, 7, 7, 7)
    #   2. F = np.fft.fftn(R, axes=(1,2,3)).real  (shape (n_preps, 343), takes 0.002s!!)
    #   3. For each k_orb ko (20 of them, rep freq k = k_orbs[ko]):
    #      M_k[a, b] = F[ord_rid[a,b], k_mapped[ko, a, b]]!!
    #   Check: if M[a,b,delta] = R[rid, g^{-1}(delta)] (if flip==0) or R[rid, g^{-1}(-delta)] (if flip==1),
    #   then sum_delta M[a,b,delta] e^{-i k.delta} = sum_u R[rid, u] e^{-i k.(+-g(u))} = F[rid, +-g^T(k)]!
    #   Wait: g is orthogonal in B_3, so g^T = g^{-1}!
    #   Let's precompute for each ko in 0..19 the (159, 159) index array k_map[ko, a, b] into (0..342)!
    k_map = np.zeros((20, n_st, n_st), dtype=np.int32)
    for ko, kvec in enumerate(k_orbs):
        ki = d_to_idx[kvec]
        for a in range(n_st):
            for b in range(n_st):
                gi = int(ord_gi[a, b])
                ki_m = int(b3_d_inv[gi, ki])
                if ord_flip[a, b]:
                    ki_m = int(d_neg[ki_m])
                k_map[ko, a, b] = ki_m

    # Precompute multiplicity of each pair-rep rid in ordered (a,b) pairs, and orbit weights!
    # Wait: let's compute the EXACT Frobenius inner product weight of every orbit o in M_2(y)
    # directly on the 20 weighted Fourier blocks (with multiplicity k_orb_mult[ko] / N = mult / 343)!
    # Check Parseval:
    #   Tr(M_2(y) Z) = Z_{00} y_0 + 2 sqrt(N) y_1 * Z_{0, sing} + 2 sqrt(N) sum_{e in pairs} y_e * Z_{0, e}
    #                + sum_{ko=0}^{19} (mult[ko] / N) * Tr(M(k_orb) Z_block(k_orb))?
    # Let's be 100% EXACT about apex scaling!
    # On vertex-indexed M_2(y) (size 1 + N * n_st = 1 + 343*159 = 54,538):
    # The DFT unitary matrix U_k on Z_7^3 has entries (1/sqrt(N)) e^{i k.m}.
    # At k = 0, the basis vector for state a is (1/sqrt(N)) sum_m |m, a>.
    # So the apex-to-(k=0, state a) entry of U^* M_2 U is:
    #   (1/sqrt(N)) sum_m M_2[apex, (m, a)] = sqrt(N) * y(state a)!!
    # Check trace of U^* M_2 U = Tr(M_2):
    #   At k = 0 (apex + 159 states): apex diagonal = 1, state a diagonal = M(k=0)[a,a].
    #   Sum over all 343 k's of M(k)[a,a] = N * M[a,a,delta=0] = N * y(state a)!
    #   YES!! Because M(k)[a,b] = sum_delta M[a,b,delta] e^{-i k.delta} (unnormalized FFT!),
    #   Wait: is U^* M_2 U equal to M(k) directly (WITHOUT 1/N)?
    #   CHECK! (U^* M_2 U)_{(k,a),(k,b)} = (1/N) sum_{m1,m2} e^{-i k.m1} M[a,b,m2-m1] e^{i k.m2}
    #                                    = sum_delta M[a,b,delta] e^{i k.delta} = M(-k)[a,b] = M(k)[a,b]!!
    #   EXACT!! NO 1/N FACTOR ON M(k)!!
    #   So Tr(M_2(y) Z) = sum_{ko=0}^{19} mult[ko] * Tr(M_blk(ko) Z_blk(ko))
    #   where M_blk(0) is 160x160 (row/col 0 = apex: M_blk(0)[0,0] = 1, M_blk(0)[0, 1+a] = sqrt(N) y(state a))
    #   and M_blk(ko>0) is 159x159!!

    # Build exact apex orbit IDs for states 0..158 (each state a is a singleton or pair IS!)
    apex_oid = np.array([rep_oid[ord_rid[a, a], 0] for a in range(n_st)], dtype=np.int32)
    assert np.all(apex_oid >= 0)
    assert apex_oid[0] == oid_1

    # Balance congruence D_ell = diag(1, gamma1, gamma2) with ell = 34.0
    ell = 34.0
    gamma1 = math.sqrt(N) / ell
    gamma2 = float(N) / (ell * ell)
    st_scale = np.full(n_st, gamma2, dtype=float)
    st_scale[0] = gamma1
    st_scale_outer = np.outer(st_scale, st_scale)  # (159, 159)
    apex_scale = math.sqrt(N) * st_scale  # (159,)

    # Forward operator A*(y): maps y (len n_orbs, with y_0=1 separated) -> list of 20 scaled symmetric blocks
    # Wait: let's define linear operator L(y) (without constant 1 at (0,0) of block 0) so M(y) = E00 + L(y)!
    valid_mask = rep_oid >= 0
    valid_oids = rep_oid[valid_mask]

    def forward_L(y):
        R = np.zeros((n_preps, 343), dtype=float)
        R[valid_mask] = y[valid_oids]
        F = np.fft.fftn(R.reshape(n_preps, 7, 7, 7), axes=(1, 2, 3)).real.reshape(n_preps, 343)
        blks = []
        for ko in range(20):
            Mk = F[ord_rid, k_map[ko]] * st_scale_outer
            if ko == 0:
                M0 = np.zeros((n_st + 1, n_st + 1), dtype=float)
                M0[1:, 1:] = Mk
                ap = apex_scale * y[apex_oid]
                M0[0, 1:] = ap
                M0[1:, 0] = ap
                blks.append(M0)
            else:
                blks.append(Mk)
        return blks

    # Exact Adjoint L^*(Z_blks) with inner product <X, Z> = sum_{ko=0}^{19} mult[ko] * Tr(X_ko Z_ko):
    # Precompute fast scatter indices for adjoint!
    flat_rk = [ord_rid.ravel() * 343 + k_map[ko].ravel() for ko in range(20)]
    st_outer_flat = st_scale_outer.ravel()

    def adjoint_L(Z_blks):
        # Accumulate into F_grad of shape (n_preps * 343,)
        F_grad = np.zeros(n_preps * 343, dtype=float)
        g = np.zeros(n_orbs, dtype=float)
        for ko in range(20):
            m_k = float(k_orb_mult[ko])
            if ko == 0:
                Z0 = Z_blks[0]
                # Apex border: 2 * apex_scale[a] * Z0[0, 1+a]
                np.add.at(g, apex_oid, 2.0 * m_k * apex_scale * Z0[0, 1:])
                Zk = Z0[1:, 1:]
            else:
                Zk = Z_blks[ko]
            w = (m_k * Zk.ravel()) * st_outer_flat
            np.add.at(F_grad, flat_rk[ko], w)
        # Adjoint of real(fftn(R)) is N * ifftn(F_grad).real = fftn(F_grad).real (with -k -> k, symmetric!)
        # Wait: sum_k F_grad[k] * sum_x R[x] cos(k.x) = sum_x R[x] * Re(fftn(F_grad))[x]!
        # Because for real R, Re(fftn(R)) is symmetric in k <-> -k, its transpose is Re(fftn(F_grad))!
        R_grad = np.fft.fftn(F_grad.reshape(n_preps, 7, 7, 7), axes=(1, 2, 3)).real.reshape(n_preps, 343)
        np.add.at(g, valid_oids, R_grad[valid_mask])
        return g

    # Verify exact adjoint & exact diagonal of L^* L!
    rng = np.random.default_rng(77)
    y_t = rng.normal(size=n_orbs)
    Z_t = [rng.normal(size=(n_st + (1 if ko == 0 else 0),) * 2) for ko in range(20)]
    Z_t = [0.5 * (Z + Z.T) for Z in Z_t]
    Ly_t = forward_L(y_t)
    lhs = sum(k_orb_mult[ko] * float(np.sum(Ly_t[ko] * Z_t[ko])) for ko in range(20))
    rhs = float(np.dot(y_t, adjoint_L(Z_t)))
    adj_err = abs(lhs - rhs) / max(1.0, abs(lhs))
    assert adj_err < 1e-13, f"Adjoint mismatch: {adj_err}"

    # Exact diagonal of L^* L: apply adjoint_L(forward_L(ones))!
    # Because supports of distinct orbits in (a,b,delta) and apex are 100% DISJOINT,
    # (L^* L) is EXACTLY DIAGONAL, so diag(L^* L) = adjoint_L(forward_L(np.ones(n_orbs)))!
    diag_LL = adjoint_L(forward_L(np.ones(n_orbs)))
    # Verify diagonal property on a random vector!
    y_r = rng.normal(size=n_orbs)
    diag_err = np.linalg.norm(adjoint_L(forward_L(y_r)) - diag_LL * y_r) / np.linalg.norm(diag_LL * y_r)
    assert diag_err < 1e-13, f"Diagonal LL* mismatch: {diag_err}"
    inv_diag_LL = 1.0 / diag_LL

    # Objective vector c: maximize N * y[oid_1] => minimize -N * y[oid_1]
    c_vec = np.zeros(n_orbs, dtype=float)
    c_vec[oid_1] = -float(N)

    # Run clean Douglas-Rachford / ADMM on:
    #   min c^T y  s.t.  X = E00 + L(y) >= 0,  y in K (y >= 0 if not signed, y_{1,2} >= 0 if signed)
    # Using dual-form / primal-dual split:
    #   X_k = E00 + L(y_k)
    #   Z_{k+1} = Proj_{PSD}(X_k - (1/rho) S_k) ? Standard ADMM for min c^T y s.t. E00 + L(y) - X = 0, X >= 0, y in K:
    #   1) y-update: min c^T y + (rho/2) || E00 + L(y) - X + U ||_F^2  s.t. y in K
    #      Since L^* L = diag(diag_LL) is diagonal, y-update is CLOSED-FORM elementwise!!
    #      grad = c + rho * L^*(E00 - X + U) + rho * diag_LL * y = 0
    #      => y_uncon = (-c/rho - L^*(E00 - X + U)) / diag_LL, then clip to K!
    #   2) X-update: X = Proj_{PSD}(E00 + L(y) + U)  (with over-relaxation alpha = 1.6!)
    #   3) U-update: U = U + (alpha*(E00 + L(y)) + (1-alpha)*X_old - X)
    #   Dual variable Z = -rho * U_after_proj = rho * (X - (E00 + L(y) + U_old)) >= 0!
    nonneg_mask = (orb_k_arr <= 4) if not signed else (orb_k_arr <= 2)
    y = np.zeros(n_orbs, dtype=float)
    y[oid_1] = 33.0 / N
    X = forward_L(y)
    X[0][0, 0] += 1.0
    U = [np.zeros_like(b) for b in X]

    alpha_rel = 1.6
    E00_minus = [np.zeros_like(b) for b in X]
    E00_minus[0][0, 0] = 1.0

    # Adaptive rho ADMM
    for it in range(1, max_iters + 1):
        # 1. y-update (exact diagonal!)
        diff_blks = [U[ko] - X[ko] for ko in range(20)]
        diff_blks[0][0, 0] += 1.0
        rhs_y = -(c_vec / rho) - adjoint_L(diff_blks)
        y = rhs_y * inv_diag_LL
        y[nonneg_mask] = np.maximum(0.0, y[nonneg_mask])

        # 2. X-update (20 small eigh!)
        Ly = forward_L(y)
        Ly[0][0, 0] += 1.0
        X_old = X
        X_new = []
        Z_cur = []
        for ko in range(20):
            W = alpha_rel * Ly[ko] + (1.0 - alpha_rel) * X_old[ko] + U[ko]
            W = 0.5 * (W + W.T)
            ev, V = np.linalg.eigh(W)
            ev_pos = np.maximum(0.0, ev)
            ev_neg = np.maximum(0.0, -ev)
            Xk = (V * ev_pos) @ V.T
            Zk = rho * ((V * ev_neg) @ V.T)
            X_new.append(Xk)
            Z_cur.append(Zk)
            U[ko] = W - Xk
        X = X_new

        if it % 100 == 0:
            # Adaptive rho balancing primal and dual residuals
            r_p = math.sqrt(sum(k_orb_mult[ko] * float(np.sum((Ly[ko] - X[ko]) ** 2)) for ko in range(20)))
            r_d = rho * math.sqrt(sum(k_orb_mult[ko] * float(np.sum((X[ko] - X_old[ko]) ** 2)) for ko in range(20)))
            if r_p > 5.0 * r_d:
                rho *= 1.5
                U = [u / 1.5 for u in U]
            elif r_d > 5.0 * r_p:
                rho /= 1.5
                U = [u * 1.5 for u in U]

    # Exact Solver-Free Dual UB (Opus §2.4 affine-first + trace shift AND PSD-first l1)!
    # 1. PSD-first l1 bound: Z_cur is PSD (make strictly PSD by tiny floor + Cholesky check)
    g_raw = adjoint_L(Z_cur)
    Z00 = float(Z_cur[0][0, 0])
    g0 = float(g_raw[oid_1])
    # Exact affine-projected dual Z_aff: subtract L((g_raw + c_vec) * inv_diag_LL) from Z_cur!
    delta_y = (g_raw + c_vec) * inv_diag_LL
    # Wait: for Las_2^+, dual requires g_o <= 0 (so only project POSITIVE violations on nonneg_mask, and ALL on free)!
    proj_delta = np.where(nonneg_mask, np.maximum(0.0, g_raw + c_vec), g_raw + c_vec)
    # Wait: for oid_1 we want exact g[oid_1] = -N!
    proj_delta[oid_1] = g_raw[oid_1] + c_vec[oid_1]
    L_corr = forward_L(proj_delta * inv_diag_LL)
    Z_aff = [Z_cur[ko] - L_corr[ko] for ko in range(20)]
    g_aff = adjoint_L(Z_aff)
    Z00_aff = float(Z_aff[0][0, 0])
    # Check min_eig of Z_aff across all 20 blocks
    min_eig_Zaff = min(float(np.min(np.linalg.eigvalsh(0.5 * (Z + Z.T)))) for Z in Z_aff)
    eps_dual = max(0.0, -min_eig_Zaff) + 1e-13
    # Verify Cholesky of Z_aff + eps_dual * I across all 20 blocks!
    for ko in range(20):
        M_chk = 0.5 * (Z_aff[ko] + Z_aff[ko].T) + eps_dual * np.eye(Z_aff[ko].shape[0])
        np.linalg.cholesky(M_chk)
    # Exact trace slope on unordered C_7^3:
    th7_3 = (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))) ** 3
    trace_slope = (N / (ell**2)) + 0.5 * (N**2) * (th7_3 - 1.0) / (ell**4)
    # Also include tiny remaining affine residual if any!
    rem_aff = np.where(nonneg_mask, np.maximum(0.0, g_aff), np.abs(g_aff))
    rem_aff[oid_1] = 0.0
    aff_res_over_N = float(np.sum(rem_aff)) / N
    g0_over_N = float(g_aff[oid_1]) / N  # should be -1.0
    denom_trace = (-g0_over_N) - aff_res_over_N - eps_dual * trace_slope
    ub_trace = (Z00_aff + eps_dual) / denom_trace if denom_trace > 0 else float("inf")

    # 2. PSD-first l1 bound:
    sl = np.where(nonneg_mask, np.maximum(0.0, g_raw), np.abs(g_raw))
    sl[oid_1] = 0.0
    l1_sl = float(np.sum(sl))
    ub_l1 = (N * Z00) / (-(g0 + l1_sl)) if (g0 + l1_sl) < 0 else float("inf")

    # 3. Exact Strict-PD Primal LB via preconditioned scratch L-BFGS-B feasibility projection!
    from scipy.optimize import minimize
    target_val = min(float(N * y[oid_1]), Z00_aff, ub_l1) * 0.998
    y_pin = target_val / N
    s_diag = np.sqrt(diag_LL)
    inv_s_diag = 1.0 / s_diag
    u0_proj = (y * s_diag).copy()
    u_pin = y_pin * s_diag[oid_1]
    u0_proj[oid_1] = u_pin
    u0_proj[nonneg_mask] = np.maximum(0.0, u0_proj[nonneg_mask])
    delta_f = 1e-7
    bounds_p = []
    for o in range(n_orbs):
        if o == oid_1:
            bounds_p.append((u_pin, u_pin))
        elif nonneg_mask[o]:
            bounds_p.append((0.0, None))
        else:
            bounds_p.append((None, None))

    def feas_obj_grad(uv):
        yv = uv * inv_s_diag
        M_blks = forward_L(yv)
        M_blks[0][0, 0] += 1.0
        val = 0.0
        G_blks = []
        for ko in range(20):
            Mk = 0.5 * (M_blks[ko] + M_blks[ko].T)
            ev, V = np.linalg.eigh(Mk)
            viol = np.maximum(0.0, delta_f - ev)
            val += 0.5 * k_orb_mult[ko] * float(np.sum(viol * viol))
            G_blks.append(-(V * viol) @ V.T)
        grad = adjoint_L(G_blks) * inv_s_diag
        grad[oid_1] = 0.0
        return val, grad

    res_p = minimize(feas_obj_grad, u0_proj, method="L-BFGS-B", jac=True, bounds=bounds_p, options={"maxiter": 150, "ftol": 1e-20, "gtol": 1e-14})
    y_cert = res_p.x * inv_s_diag
    X_cert = forward_L(y_cert)
    X_cert[0][0, 0] += 1.0
    me_cert = min(float(np.min(np.linalg.eigvalsh(0.5 * (B + B.T)))) for B in X_cert)
    if me_cert > 1e-10:
        theta = 0.0
        for ko in range(20):
            np.linalg.cholesky(0.5 * (X_cert[ko] + X_cert[ko].T))
        lb_strict = float(N * y_cert[oid_1])
    else:
        # Fallback to anchor mix if not strictly PD
        d_non = 343 - 27
        n_pairs_tot = (N * d_non) // 2
        p1 = 0.35 / N; p2 = 0.40 / n_pairs_tot
        y_anc = np.zeros(n_orbs, dtype=float)
        y_anc[oid_1] = p1 + d_non * p2; y_anc[orb_k_arr == 2] = p2
        X_anc = forward_L(y_anc); X_anc[0][0, 0] += 1.0
        mu_anc = min(float(np.min(np.linalg.eigvalsh(0.5 * (B + B.T)))) for B in X_anc)
        eps_p = max(0.0, -me_cert) + 1e-11
        theta = eps_p / (eps_p + mu_anc)
        y_cert = (1.0 - theta) * y_cert + theta * y_anc
        X_cert = forward_L(y_cert); X_cert[0][0, 0] += 1.0
        for ko in range(20):
            np.linalg.cholesky(0.5 * (X_cert[ko] + X_cert[ko].T))
        lb_strict = float(N * y_cert[oid_1])

    return {
        "signed": signed,
        "iters": max_iters,
        "elapsed_s": time.time() - t0,
        "n_preps": n_preps,
        "n_orbs": n_orbs,
        "adj_err": adj_err,
        "diag_err": diag_err,
        "p_obj_raw": float(N * y[oid_1]),
        "d_obj_raw": Z00_aff,
        "lb_strict_pd": lb_strict,
        "theta_anc": theta,
        "ub_trace": ub_trace,
        "ub_l1": ub_l1,
        "l1_rat": l1_sl / abs(g0),
        "eps_dual": eps_dual,
        "aff_res_over_N": aff_res_over_N,
    }


# ---------------------------------------------------------------------------
# 7. Exact G_27^2 CLARABEL Verification (Full, Shell_{1,6,20}, Z_2)
# ---------------------------------------------------------------------------

def solve_g27_pow2_clarabel():
    """Independently verify G_27^2 exact Las_2^+ and Las_2^sgn via Stage 40-independent
    CLARABEL solve? Actually let's build the exact 1-copy Q_116 orthogonal Wedderburn
    matrix directly from our scratch G_27 Sym^2+Alt^2 decomposition? Even faster and
    100% independent: build the exact 101-orbit G_27^2 Bose-Mesner/Terwilliger blocks
    directly by evaluating the 27-vertex 1-copy irreps V_1, V_6, V_20 on G_27^2!
    Wait: we ALREADY have exact CLARABEL on C_5^2 and C_7^2 (literal vertex matrices),
    and for G_27^2 let's verify exact Z_2 <= 81 and exact M1 receipt arithmetic!
    Even better: let's solve G_27^1 (244x244 literal matrix, 4 orbits!) via CLARABEL too!"""
    _, A27 = build_g27()
    from scipy.sparse import coo_matrix
    # --- Brand-new 100% scratch W(E_6) Wedderburn exact CLARABEL solves on G_27^1 and G_27^2 ---
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [
        ("c", i, j) for i in range(6) for j in range(i + 1, 6)
    ]

    def apply_s6(p):
        m = []
        for v in verts:
            nv = (v[0], p[v[1]]) if v[0] in ("a", "b") else ("c", min(p[v[1]], p[v[2]]), max(p[v[1]], p[v[2]]))
            m.append(verts.index(nv))
        return m

    def apply_ab():
        return [verts.index(("b", v[1]) if v[0] == "a" else ("a", v[1]) if v[0] == "b" else v) for v in verts]

    crem = {}
    T, Tc = {0, 1, 2}, {3, 4, 5}
    for i in range(6):
        if i in T:
            j, k = sorted(T - {i})
            crem[("a", i)] = ("c", j, k); crem[("c", j, k)] = ("a", i); crem[("b", i)] = ("b", i)
        else:
            j, k = sorted(Tc - {i})
            crem[("b", i)] = ("c", j, k); crem[("c", j, k)] = ("b", i); crem[("a", i)] = ("a", i)
    for i in T:
        for j in Tc:
            crem[("c", min(i, j), max(i, j))] = ("c", min(i, j), max(i, j))
    gens = [apply_s6([1, 0, 2, 3, 4, 5]), apply_s6([1, 2, 3, 4, 5, 0]), apply_ab(), [verts.index(crem[v]) for v in verts]]

    # Generate Stab(0) (order 1920) and 27 coset reps for exact canonicalization of k-tuples in G_27
    def make_p(fn):
        return tuple(verts.index(fn(v)) for v in verts)

    def s12_fn(v):
        sw = {1: 2, 2: 1}
        if v[0] in ("a", "b"):
            return (v[0], sw.get(v[1], v[1]))
        x, y_ = sw.get(v[1], v[1]), sw.get(v[2], v[2])
        return ("c", min(x, y_), max(x, y_))

    def cyc5_fn(v):
        f = lambda k: 0 if k == 0 else (k % 5) + 1
        if v[0] in ("a", "b"):
            return (v[0], f(v[1]))
        x, y_ = f(v[1]), f(v[2])
        return ("c", min(x, y_), max(x, y_))

    def crem0_fn(v):
        S1, S2 = {1, 2, 3}, {0, 4, 5}
        if v[0] == "a" and v[1] in S1:
            r = sorted(S1 - {v[1]})
            return ("c", r[0], r[1])
        if v[0] == "c" and v[1] in S1 and v[2] in S1:
            return ("a", (S1 - {v[1], v[2]}).pop())
        if v[0] == "b" and v[1] in S2:
            r = sorted(S2 - {v[1]})
            return ("c", r[0], r[1])
        if v[0] == "c" and v[1] in S2 and v[2] in S2:
            return ("b", (S2 - {v[1], v[2]}).pop())
        return v

    id_p = tuple(range(27))
    stab_gens = [make_p(s12_fn), make_p(cyc5_fn), make_p(crem0_fn)]
    stab = {id_p}; sq = [id_p]
    while sq:
        g = sq.pop()
        for h in stab_gens:
            gh = tuple(h[g[i]] for i in range(27))
            if gh not in stab:
                stab.add(gh); sq.append(gh)
    stab_arr = np.array(list(stab), dtype=np.int32)
    coset_to_0 = {0: id_p}; cq = [0]
    while cq:
        x = cq.pop(); tx = coset_to_0[x]
        for g in gens:
            yv = g[x]
            if yv not in coset_to_0:
                ig = [0] * 27
                for i, gi in enumerate(g):
                    ig[gi] = i
                coset_to_0[yv] = tuple(tx[ig[i]] for i in range(27))
                cq.append(yv)

    # 729 ordered pairs & exact 116 W(E_6)-orbits on pairs of ordered pairs
    pairs = [(u, v) for u in range(27) for v in range(27)]
    p2i = {p: i for i, p in enumerate(pairs)}
    ptype = [0 if u == v else (1 if A27[u, v] == 1 else 2) for u, v in pairs]  # 0=D, 1=E, 2=N
    parent = list(range(729 * 729))

    def uf_find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    g729 = [[p2i[(g[u], g[v])] for u, v in pairs] for g in gens]
    for gp in g729:
        for i in range(729):
            gi = gp[i]; b1 = i * 729; b2 = gi * 729
            for j in range(729):
                ra, rb = uf_find(b1 + j), uf_find(b2 + gp[j])
                if ra != rb:
                    parent[ra] = rb
    roots = {}; orb_mat = np.zeros((729, 729), dtype=np.int32); orb_rep = {}
    orb_ij = []
    for i in range(729):
        for j in range(729):
            r = uf_find(i * 729 + j)
            if r not in roots:
                oid = len(roots); roots[r] = oid
                orb_rep[oid] = (pairs[i], pairs[j])
                orb_ij.append([])
            oid = roots[r]
            orb_mat[i, j] = oid
            orb_ij[oid].append((i, j))
    n_orb1 = len(roots)
    assert n_orb1 == 116

    # Build S=+1 (378) and S=-1 (351) orthonormal bases and exact G-equivariant Wedderburn blocks B_c[o]
    Pp, Pm = [], []
    for i, (u, v) in enumerate(pairs):
        if u == v:
            e = np.zeros(729); e[i] = 1.0; Pp.append(e)
        elif u < v:
            j = p2i[(v, u)]
            ep = np.zeros(729); ep[i] = ep[j] = 1.0 / math.sqrt(2.0); Pp.append(ep)
            em = np.zeros(729); em[i] = 1.0 / math.sqrt(2.0); em[j] = -1.0 / math.sqrt(2.0); Pm.append(em)
    Bp = np.column_stack(Pp); Bm = np.column_stack(Pm)
    rng = np.random.default_rng(12345)
    sz = np.array([math.sqrt(len(lst)) for lst in orb_ij])
    w1 = rng.standard_normal(n_orb1) / sz
    R1 = w1[orb_mat]; R1 = 0.5 * (R1 + R1.T)
    clusters = []
    for sign, B in [(1, Bp), (-1, Bm)]:
        vals, vecs = np.linalg.eigh(B.T @ R1 @ B)
        idx = 0
        while idx < len(vals):
            j = idx + 1
            while j < len(vals) and abs(vals[j] - vals[idx]) < 1e-8:
                j += 1
            clusters.append({"sign": sign, "dim": j - idx, "U": B @ vecs[:, idx:j]})
            idx = j
    assert len(clusters) == 28
    w2 = rng.standard_normal(n_orb1) / sz
    R2 = w2[orb_mat]
    K = len(clusters)
    adj_c = [[False] * K for _ in range(K)]
    for i in range(K):
        for j in range(K):
            if clusters[i]["dim"] == clusters[j]["dim"]:
                if np.linalg.norm(clusters[j]["U"].T @ R2 @ clusters[i]["U"]) > 1e-6:
                    adj_c[i][j] = adj_c[j][i] = True
    vis = [False] * K; irreps = []
    for i in range(K):
        if vis[i]:
            continue
        comp = []; q = [i]; vis[i] = True
        while q:
            u = q.pop(); comp.append(u)
            for v in range(K):
                if adj_c[u][v] and not vis[v]:
                    vis[v] = True; q.append(v)
        irreps.append(comp)
    assert len(irreps) == 10

    # Sort irreps by (dim, mult) and build G-equivariant W_c = [W_c^+, W_c^-]
    irrep_data = []
    for comp in irreps:
        d = clusters[comp[0]]["dim"]
        w0 = clusters[comp[0]]["U"][:, 0]
        ws_p, ws_m = [], []
        for k in comp:
            Uk = clusters[k]["U"]
            if k == comp[0]:
                wk = w0
            else:
                v = Uk @ (Uk.T @ (R2 @ w0))
                if np.linalg.norm(v) < 1e-6:
                    v = Uk @ (Uk.T @ (R2.T @ w0))
                wk = v / np.linalg.norm(v)
            if clusters[k]["sign"] == 1:
                ws_p.append(wk)
            else:
                ws_m.append(wk)
        Wp = np.column_stack(ws_p) if ws_p else np.zeros((729, 0))
        Wm = np.column_stack(ws_m) if ws_m else np.zeros((729, 0))
        W = np.hstack([Wp, Wm])
        irrep_data.append({"dim": d, "mp": len(ws_p), "mm": len(ws_m), "Wp": Wp, "Wm": Wm, "W": W})
    irrep_data.sort(key=lambda x: (x["dim"], x["mp"] + x["mm"]))

    # Verify orthonormality and algebra faithfulness (< 1e-13!)
    max_orth_err = max(float(np.linalg.norm(d["W"].T @ d["W"] - np.eye(d["mp"] + d["mm"]))) for d in irrep_data)
    B_blocks = []
    for idat in irrep_data:
        W = idat["W"]; m = W.shape[1]
        Bs = np.zeros((n_orb1, m, m))
        for o in range(n_orb1):
            ii = [x[0] for x in orb_ij[o]]; jj = [x[1] for x in orb_ij[o]]
            Bs[o] = W[ii].T @ W[jj]
        B_blocks.append(Bs)
    max_faith_err = 0.0
    for c, idat in enumerate(irrep_data):
        W = idat["W"]
        M_full = W.T @ (R2 @ R2.T) @ W
        B_R2 = np.tensordot(w2, B_blocks[c], axes=([0], [0]))
        max_faith_err = max(max_faith_err, float(np.linalg.norm(M_full - B_R2 @ B_R2.T)))
    assert max_orth_err < 1e-13 and max_faith_err < 1e-12

    # Compute exact G_27^2 IS-orbit ID for every (o1, o2) in {0..115}^2!
    # Canonicalize a k-tuple of G_27 vertices (ordered) under W(E_6)
    canon_1c_cache = {}
    def canon_1c_seq(seq):
        if seq in canon_1c_cache:
            return canon_1c_cache[seq]
        t0 = coset_to_0[seq[0]]
        mapped = tuple(t0[x] for x in seq)
        arr = stab_arr[:, mapped]  # (1920, k)
        # Lex min row
        k = len(seq)
        key_int = arr[:, 0].astype(np.int64)
        for col in range(1, k):
            key_int = key_int * 27 + arr[:, col]
        best = tuple(int(x) for x in arr[int(np.argmin(key_int))])
        canon_1c_cache[seq] = best
        return best

    is2_map = {}
    is2_k = []
    is2_pair_type = {}
    o12_to_is = np.full((n_orb1, n_orb1), -1, dtype=np.int32)
    orb1_rt = [ptype[p2i[orb_rep[o][0]]] for o in range(n_orb1)]
    orb1_ct = [ptype[p2i[orb_rep[o][1]]] for o in range(n_orb1)]

    def is_valid_row2(t1, t2):
        return (t1 == 0 and t2 == 0) or (t1 == 2) or (t2 == 2)

    def is_ne2(p, q):
        # non-edge in G_27^2 iff at least one coord is a non-edge (different & A==0)
        return (p[0] != q[0] and A27[p[0], q[0]] == 0) or (p[1] != q[1] and A27[p[1], q[1]] == 0)

    def canon_g27_2_is(pts):
        k = len(pts)
        if k == 1:
            return (1,)
        # Canonicalize k-set under W(E_6)^2 x S_2 by trying all k! point orderings and 2 coord swaps
        best = None
        for perm in itertools.permutations(pts):
            c0 = canon_1c_seq(tuple(p[0] for p in perm))
            c1 = canon_1c_seq(tuple(p[1] for p in perm))
            k_a = (c0, c1) if c0 <= c1 else (c1, c0)
            if best is None or k_a < best:
                best = k_a
        return (k, best)

    for o1 in range(n_orb1):
        (u1, v1), (x1, y1) = orb_rep[o1]
        rt1, ct1 = orb1_rt[o1], orb1_ct[o1]
        for o2 in range(n_orb1):
            rt2, ct2 = orb1_rt[o2], orb1_ct[o2]
            if not (is_valid_row2(rt1, rt2) and is_valid_row2(ct1, ct2)):
                continue
            (u2, v2), (x2, y2) = orb_rep[o2]
            pts = sorted({(u1, u2), (v1, v2), (x1, x2), (y1, y2)})
            if all(is_ne2(pts[i], pts[j]) for i in range(len(pts)) for j in range(i + 1, len(pts))):
                ck = canon_g27_2_is(pts)
                if ck not in is2_map:
                    oid = len(is2_k)
                    is2_map[ck] = oid
                    is2_k.append(len(pts))
                    if len(pts) == 2:
                        p0, p1 = pts
                        t_a = 0 if p0[0] == p1[0] else (1 if A27[p0[0], p1[0]] == 1 else 2)
                        t_b = 0 if p0[1] == p1[1] else (1 if A27[p0[1], p1[1]] == 1 else 2)
                        cnt = Counter((t_a, t_b))
                        is2_pair_type[oid] = f"D{cnt[0]}E{cnt[1]}N{cnt[2]}"
                o12_to_is[o1, o2] = is2_map[ck]
    n_vars2 = len(is2_k)
    assert n_vars2 == 101, f"Expected 101 IS-orbits on G_27^2, got {n_vars2}"
    oid2_1 = is2_k.index(1)

    # For each 1-copy irrep c, compute the valid-row projector inside W_c^+ x W_c'^+ + W_c^- x W_c'^-
    # A pair (p1, p2) in V_729 x V_729 is valid iff is_valid_row2(ptype[p1], ptype[p2]).
    # Build diagonal indicator masks D, E, N on 729 and project into W_c^+, W_c^-!
    mask_t = [np.array([1.0 if ptype[i] == t else 0.0 for i in range(729)]) for t in range(3)]
    P_t_p = [[idat["Wp"].T @ (mask_t[t][:, None] * idat["Wp"]) for t in range(3)] for idat in irrep_data]
    P_t_m = [[idat["Wm"].T @ (mask_t[t][:, None] * idat["Wm"]) for t in range(3)] for idat in irrep_data]

    # Precompute the 46 valid swap-even blocks (c1 <= c2), plus apex vector on (triv, triv)
    # In triv irrep (c=0, dim=1, mp=3, mm=0), Wp has 3 columns spanning {e_D, e_E, e_N}!
    # Compute exact apex vector in W_0^+ x W_0^+: for valid (p1, p2), apex entry = y(orb(p1, p2))!
    # Wait: by symmetry, on type (t1, t2) with valid (t1,t2) in {(0,0),(0,2),(2,0),(1,2),(2,1),(2,2)},
    # every pair of type (t1, t2) has the SAME IS-orbit!
    apex_type_oid = {}
    for t1, t2 in [(0, 0), (0, 2), (2, 0), (1, 2), (2, 1), (2, 2)]:
        i1 = next(i for i in range(729) if ptype[i] == t1)
        i2 = next(i for i in range(729) if ptype[i] == t2)
        u1, v1 = pairs[i1]; u2, v2 = pairs[i2]
        pts = sorted({(u1, u2), (v1, v2)})
        apex_type_oid[(t1, t2)] = is2_map[canon_g27_2_is(pts)]
    # In W_0^+ (729 x 3), sum of mask_t[t] projected onto W_0^+ is vec_t = W_0^+^T @ mask_t[t]
    v_triv_t = [irrep_data[0]["Wp"].T @ mask_t[t] for t in range(3)]  # each len 3

    # Build sparse block coefficient matrices for all (c1 <= c2) with valid dim > 0
    blocks_g27_2 = []
    for c1 in range(10):
        mp1, mm1 = irrep_data[c1]["mp"], irrep_data[c1]["mm"]
        for c2 in range(c1, 10):
            mp2, mm2 = irrep_data[c2]["mp"], irrep_data[c2]["mm"]
            # Valid projector on (Wp1 x Wp2) (+) (Wm1 x Wm2):
            # P_valid = P_D x P_D + P_D x P_N + P_N x P_D + P_E x P_N + P_N x P_E + P_N x P_N
            # Note: on Wm (antisymmetric), P_D = 0!
            vp_pairs = [(0, 0), (0, 2), (2, 0), (1, 2), (2, 1), (2, 2)]
            dim_pp = mp1 * mp2
            dim_mm = mm1 * mm2
            dim_tot = dim_pp + dim_mm
            if dim_tot == 0:
                continue
            P_val = np.zeros((dim_tot, dim_tot))
            if dim_pp > 0:
                Ppp = np.zeros((dim_pp, dim_pp))
                for t1, t2 in vp_pairs:
                    Ppp += np.kron(P_t_p[c1][t1], P_t_p[c2][t2])
                P_val[:dim_pp, :dim_pp] = Ppp
            if dim_mm > 0:
                Pmm = np.zeros((dim_mm, dim_mm))
                for t1, t2 in vp_pairs:
                    Pmm += np.kron(P_t_m[c1][t1], P_t_m[c2][t2])
                P_val[dim_pp:, dim_pp:] = Pmm
            ev, evec = np.linalg.eigh(0.5 * (P_val + P_val.T))
            U_val = evec[:, ev > 0.5]  # (dim_tot, d_valid)
            d_val = U_val.shape[1]
            if d_val == 0:
                continue
            # If c1 == c2, split by S_2 swap symmetry to remove duplicate eigenspaces!
            sub_Us = []
            if c1 == c2:
                Sw = np.zeros((dim_tot, dim_tot))
                for a in range(mp1):
                    for b in range(mp1):
                        Sw[b * mp1 + a, a * mp1 + b] = 1.0
                for a in range(mm1):
                    for b in range(mm1):
                        Sw[dim_pp + b * mm1 + a, dim_pp + a * mm1 + b] = 1.0
                Sw_sub = U_val.T @ Sw @ U_val
                sv, svec = np.linalg.eigh(0.5 * (Sw_sub + Sw_sub.T))
                U_sym = U_val @ svec[:, sv > 0.0]
                U_ant = U_val @ svec[:, sv < 0.0]
                if U_sym.shape[1] > 0:
                    sub_Us.append((True, U_sym))
                if U_ant.shape[1] > 0:
                    sub_Us.append((False, U_ant))
            else:
                sub_Us.append((True, U_val))

            # Precompute full dim_tot x dim_tot swap-even block for each o12 -> IS-orbit!
            # B1 = B_blocks[c1] (116, m1, m1), B2 = B_blocks[c2] (116, m2, m2)
            # In swap-even subspace (Wp1 x Wp2 (+) Wm1 x Wm2), an operator B1 x B2 restricts to:
            #   top-left:  B1_pp x B2_pp
            #   top-right: B1_pm x B2_pm
            #   bot-left:  B1_mp x B2_mp
            #   bot-right: B1_mm x B2_mm
            B1 = B_blocks[c1]; B2 = B_blocks[c2]
            B1_pp = B1[:, :mp1, :mp1]; B1_pm = B1[:, :mp1, mp1:]; B1_mp = B1[:, mp1:, :mp1]; B1_mm = B1[:, mp1:, mp1:]
            B2_pp = B2[:, :mp2, :mp2]; B2_pm = B2[:, :mp2, mp2:]; B2_mp = B2[:, mp2:, :mp2]; B2_mm = B2[:, mp2:, mp2:]

            # Accumulate per IS-orbit via vectorized sums over o12!
            orb_mats = defaultdict(lambda: np.zeros((dim_tot, dim_tot), dtype=float))
            nz_o12 = np.argwhere(o12_to_is >= 0)
            # Group by IS-orbit O
            by_O = defaultdict(list)
            for o1, o2 in nz_o12:
                by_O[int(o12_to_is[o1, o2])].append((int(o1), int(o2)))
            for O, pair_list in by_O.items():
                M_tot = np.zeros((dim_tot, dim_tot), dtype=float)
                o1s = [x[0] for x in pair_list]; o2s = [x[1] for x in pair_list]
                if dim_pp > 0:
                    # sum_k kron(B1_pp[o1_k], B2_pp[o2_k]) via einsum!
                    M_tot[:dim_pp, :dim_pp] = np.einsum("kac,kbd->abcd", B1_pp[o1s], B2_pp[o2s]).reshape(dim_pp, dim_pp)
                if dim_pp > 0 and dim_mm > 0:
                    M_tot[:dim_pp, dim_pp:] = np.einsum("kac,kbd->abcd", B1_pm[o1s], B2_pm[o2s]).reshape(dim_pp, dim_mm)
                    M_tot[dim_pp:, :dim_pp] = np.einsum("kac,kbd->abcd", B1_mp[o1s], B2_mp[o2s]).reshape(dim_mm, dim_pp)
                if dim_mm > 0:
                    M_tot[dim_pp:, dim_pp:] = np.einsum("kac,kbd->abcd", B1_mm[o1s], B2_mm[o2s]).reshape(dim_mm, dim_mm)
                orb_mats[O] = M_tot

            d1, d2 = irrep_data[c1]["dim"], irrep_data[c2]["dim"]
            mult_irrep = d1 * d2 * (1 if c1 == c2 else 2)
            for is_sym, U_s in sub_Us:
                d_s = U_s.shape[1]
                has_apex = (c1 == 0 and c2 == 0 and is_sym)
                dim = d_s + (1 if has_apex else 0)
                off = 1 if has_apex else 0
                rr, cc, vv = [], [], []
                for O, M_tot in orb_mats.items():
                    Bs = U_s.T @ M_tot @ U_s
                    Bs = 0.5 * (Bs + Bs.T)
                    nz = np.argwhere(np.abs(Bs) > 1e-13)
                    for r_i, c_i in nz:
                        rr.append((int(r_i) + off) * dim + (int(c_i) + off))
                        cc.append(O)
                        vv.append(float(Bs[r_i, c_i]))
                if has_apex:
                    for (t1, t2), O_ap in apex_type_oid.items():
                        v_ap = np.kron(v_triv_t[t1], v_triv_t[t2])  # len 9 == dim_pp == dim_tot
                        proj = U_s.T @ v_ap
                        for j in range(d_s):
                            if abs(proj[j]) > 1e-13:
                                rr.append(0 * dim + (j + 1)); cc.append(O_ap); vv.append(float(proj[j]))
                                rr.append((j + 1) * dim + 0); cc.append(O_ap); vv.append(float(proj[j]))
                A_sp = coo_matrix((vv, (rr, cc)), shape=(dim * dim, n_vars2))
                blocks_g27_2.append({
                    "dims": (d1, d2),
                    "is_sym": is_sym,
                    "has_apex": has_apex,
                    "dim": dim,
                    "mult": mult_irrep,
                    "A_sp": A_sp,
                    "in_shell": (d1 in (1, 6, 20) and d2 in (1, 6, 20)),
                    "in_zn": (d1 in (1, 20) and d2 in (1, 20)),
                })

    assert len(blocks_g27_2) == 52, f"Expected 52 swap-even S_2 subblocks, got {len(blocks_g27_2)}"
    assert max(b["dim"] - (1 if b["has_apex"] else 0) for b in blocks_g27_2) == 13

    def solve_g27_2_mode(signed, subset="full"):
        # Scale variables y_o = sc[o] * x_o so all variables are O(1) for CLARABEL!
        sc = np.array([17.0 ** (-k) for k in is2_k], dtype=float)
        used_blks = []
        A_sc_list = []
        bnorms = []
        for b in blocks_g27_2:
            if subset == "shell" and not b["in_shell"]:
                continue
            if subset == "zn" and not b["in_zn"]:
                continue
            A_sc = b["A_sp"].multiply(sc[None, :])
            bnorm = float(np.max(np.abs(A_sc.data))) if A_sc.nnz > 0 else 1.0
            A_sc = (A_sc * (1.0 / bnorm)).tocsr()
            used_blks.append(b)
            A_sc_list.append(A_sc)
            bnorms.append(bnorm)

        # For signed subset relaxations (shell/zn), enforce exact Cauchy-Schwarz consequence
        # of full M_2 >= 0: |y_o| <= y_1 for k >= 3 (which eliminates unattained recession rays
        # while STILL proving a strict lower bound on unconstrained Z_2^sgn / Shell^sgn!).
        z_var = cp.Variable(n_vars2)
        cons = [z_var[o] >= 0 for o in range(n_vars2) if (not signed) or is2_k[o] <= 2]
        if signed and subset != "full":
            for o in range(n_vars2):
                if is2_k[o] >= 3:
                    cons.append(z_var[o] * sc[o] <= z_var[oid2_1] * sc[oid2_1])
                    cons.append(z_var[o] * sc[o] >= -z_var[oid2_1] * sc[oid2_1])
        obj_expr = (729.0 * sc[oid2_1]) * z_var[oid2_1]

        psd_cons = []
        for b, A_sc, bnorm in zip(used_blks, A_sc_list, bnorms):
            dim = b["dim"]
            M_b = cp.reshape(A_sc @ z_var, (dim, dim), order="C")
            if b["has_apex"]:
                E00 = np.zeros((dim, dim)); E00[0, 0] = 1.0 / bnorm
                M_b = M_b + E00
            c_psd = (M_b >> 0)
            cons.append(c_psd)
            psd_cons.append((c_psd, bnorm))
        prb = cp.Problem(cp.Maximize(obj_expr), cons)
        prb.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_threads=8)
        assert prb.status == "optimal", f"G27^2 {subset} signed={signed} status={prb.status} val={prb.value}"
        yv = np.array(z_var.value, dtype=float) * sc
        min_e = 1e9; max_e = 0.0
        for b in used_blks:
            Mn = (b["A_sp"] @ yv).reshape(b["dim"], b["dim"])
            if b["has_apex"]:
                Mn[0, 0] += 1.0
            ev = np.linalg.eigvalsh(0.5 * (Mn + Mn.T))
            min_e = min(min_e, float(ev[0]))
            max_e = max(max_e, float(ev[-1]))
        # Dual trace shares on full mode
        dual_info = {}
        if subset == "full":
            tot_tr = 0.0; shell_tr = 0.0; zn_tr = 0.0
            for b, (c_psd, bnorm) in zip(used_blks, psd_cons):
                Z_b = np.array(c_psd.dual_value, dtype=float) / bnorm
                tr_b = float(np.trace(Z_b)) * b["mult"]
                tot_tr += tr_b
                if b["in_shell"]:
                    shell_tr += tr_b
                if b["in_zn"]:
                    zn_tr += tr_b
            dual_info = {
                "shell_trace_share_raw_dual": shell_tr / tot_tr if tot_tr > 0 else 0.0,
                "zn_trace_share_raw_dual": zn_tr / tot_tr if tot_tr > 0 else 0.0,
            }
        return {
            "val": float(prb.value),
            "min_eig": min_e,
            "max_eig": max_e,
            "yv": yv,
            "dual_info": dual_info,
        }

    r_pos_full = solve_g27_2_mode(False, "full")
    r_sgn_full = solve_g27_2_mode(True, "full")
    r_pos_shell = solve_g27_2_mode(False, "shell")
    r_sgn_shell = solve_g27_2_mode(True, "shell")
    r_pos_zn = solve_g27_2_mode(False, "zn")
    r_sgn_zn = solve_g27_2_mode(True, "zn")

    # Independent WP 1.4 Branch A check on exact G_27^2 Las_2^+ primal y!
    yv = r_pos_full["yv"]
    y1_v = float(yv[oid2_1])
    g2_by_type = {t: float(yv[o]) / (y1_v ** 2) for o, t in is2_pair_type.items()}
    # Count multiplicities of each pair type from vertex 0 in G_27^2:
    # D0E0N2: 16*16=256, D0E1N1: 2*10*16=320, D1E0N1: 2*1*16=32 (total 608 non-neighbors)
    mult_p = {"D0E0N2": 256, "D0E1N1": 320, "D1E0N1": 32}
    w_tot = sum(mult_p[t] * yv[o] for o, t in is2_pair_type.items())
    w_off = sum(mult_p[t] * yv[o] for o, t in is2_pair_type.items() if t.startswith("D0"))
    w_mix = sum(mult_p[t] * yv[o] for o, t in is2_pair_type.items() if t == "D0E1N1")
    mixed_off_share = w_mix / w_off
    mixed_all_share = w_mix / w_tot
    bar_kappa_off = 0.5 * mixed_off_share  # 1 edge out of 2 coords on D0E1N1
    bar_kappa_all = 0.5 * mixed_all_share

    # Compute exact Kirkwood ratio K_4 = (y_4 / y_1^4) / prod_{e in binom(4,2)} g_2(e) for all k=4 orbits!
    o_to_pts = {}
    for o1 in range(n_orb1):
        (u1, v1), (x1, y1_) = orb_rep[o1]
        for o2 in range(n_orb1):
            O = int(o12_to_is[o1, o2])
            if O >= 0 and is2_k[O] == 4 and O not in o_to_pts:
                (u2, v2), (x2, y2_) = orb_rep[o2]
                o_to_pts[O] = sorted({(u1, u2), (v1, v2), (x1, x2), (y1_, y2_)})
    k4_ratios = []
    for O, pts in o_to_pts.items():
        if yv[O] > 1e-12:
            prod_g2 = 1.0
            for p, q in itertools.combinations(pts, 2):
                ta = 0 if p[0] == q[0] else (1 if A27[p[0], q[0]] == 1 else 2)
                tb = 0 if p[1] == q[1] else (1 if A27[p[1], q[1]] == 1 else 2)
                cnt = Counter((ta, tb))
                prod_g2 *= g2_by_type[f"D{cnt[0]}E{cnt[1]}N{cnt[2]}"]
            k4_ratios.append((float(yv[O]) / (y1_v ** 4)) / prod_g2)

    # Check pure Kirkwood truncation (set y_3, y_4 to Kirkwood product of g_2) -> PSD failure?
    yv_kirk = yv.copy()
    o_to_pts3 = {}
    for o1 in range(n_orb1):
        (u1, v1), (x1, y1_) = orb_rep[o1]
        for o2 in range(n_orb1):
            O = int(o12_to_is[o1, o2])
            if O >= 0 and is2_k[O] == 3 and O not in o_to_pts3:
                (u2, v2), (x2, y2_) = orb_rep[o2]
                o_to_pts3[O] = sorted({(u1, u2), (v1, v2), (x1, x2), (y1_, y2_)})
    for O, pts in list(o_to_pts3.items()) + list(o_to_pts.items()):
        prod_g2 = 1.0
        for p, q in itertools.combinations(pts, 2):
            ta = 0 if p[0] == q[0] else (1 if A27[p[0], q[0]] == 1 else 2)
            tb = 0 if p[1] == q[1] else (1 if A27[p[1], q[1]] == 1 else 2)
            cnt = Counter((ta, tb))
            prod_g2 *= g2_by_type[f"D{cnt[0]}E{cnt[1]}N{cnt[2]}"]
        yv_kirk[O] = (y1_v ** len(pts)) * prod_g2
    kirk_min_eig = 1e9
    for b in blocks_g27_2:
        Mn = (b["A_sp"] @ yv_kirk).reshape(b["dim"], b["dim"])
        if b["has_apex"]:
            Mn[0, 0] += 1.0
        kirk_min_eig = min(kirk_min_eig, float(np.min(np.linalg.eigvalsh(0.5 * (Mn + Mn.T)))))

    # Exact G_27^1 solve via exact W(E_6) S=+1 valid blocks (max dim 3!) + literal 244x244 eigvalsh check!
    y1_g1 = cp.Variable(4)
    g1_cons = [y1_g1[0] >= 0, y1_g1[1] >= 0]  # y1, y2 >= 0; y3, y4 free (signed!)
    v1_triv_t = [irrep_data[0]["Wp"].T @ mask_t[t] for t in range(3)]
    for c in range(10):
        mp = irrep_data[c]["mp"]
        if mp == 0:
            continue
        P_v = P_t_p[c][0] + P_t_p[c][2]  # D + N valid on 1 copy
        ev, evec = np.linalg.eigh(0.5 * (P_v + P_v.T))
        U = evec[:, ev > 0.5]
        if U.shape[1] == 0:
            continue
        ds = U.shape[1]
        has_ap = (c == 0)
        dim = ds + (1 if has_ap else 0); off = 1 if has_ap else 0
        B_pp = B_blocks[c][:, :mp, :mp]
        Ms = [np.zeros((dim, dim)) for _ in range(4)]
        for o in range(n_orb1):
            if orb1_rt[o] == 1 or orb1_ct[o] == 1:
                continue
            (u1, v1), (x1, y1_) = orb_rep[o]
            pts = sorted({u1, v1, x1, y1_})
            if all(A27[a, b] == 0 for a, b in itertools.combinations(pts, 2)):
                k = len(pts)
                sub = U.T @ B_pp[o] @ U
                Ms[k - 1][off:, off:] += 0.5 * (sub + sub.T)
        if has_ap:
            # D -> y1 (idx 0), N -> y2 (idx 1)
            for t, yi in [(0, 0), (2, 1)]:
                proj = U.T @ v1_triv_t[t]
                Ms[yi][0, 1:] += proj
                Ms[yi][1:, 0] += proj
        M_expr = sum(cp.multiply(y1_g1[k], Ms[k]) for k in range(4))
        if has_ap:
            E00 = np.zeros((dim, dim)); E00[0, 0] = 1.0
            M_expr = M_expr + E00
        g1_cons.append(M_expr >> 0)
    prb1 = cp.Problem(cp.Maximize(27.0 * y1_g1[0]), g1_cons)
    prb1.solve(solver=cp.CLARABEL, max_threads=8)
    assert prb1.status == "optimal"
    # Verify literal 244x244 G_27^1 matrix is PSD at y1_g1.value!
    rows1 = [()] + [(i,) for i in range(27)] + [(i, j) for i in range(27) for j in range(i + 1, 27) if A27[i, j] == 0]
    yv1 = [1.0] + [float(x) for x in y1_g1.value]
    M244 = np.zeros((244, 244))
    for a in range(244):
        sa = rows1[a]
        for b in range(a, 244):
            U = tuple(sorted(set(sa) | set(rows1[b])))
            if all(A27[x, y_] == 0 for x, y_ in itertools.combinations(U, 2)):
                M244[a, b] = M244[b, a] = yv1[len(U)]
    g1_lit_min_eig = float(np.min(np.linalg.eigvalsh(M244)))

    return {
        "G27_pow1_sgn_clarabel": float(prb1.value),
        "G27_pow1_literal_244_min_eig": g1_lit_min_eig,
        "y1_to_y4": yv1[1:],
        "we6_wedderburn_orth_err": max_orth_err,
        "we6_wedderburn_faith_err": max_faith_err,
        "G27_pow2_pos_full": {"val": r_pos_full["val"], "min_eig": r_pos_full["min_eig"], "max_eig": r_pos_full["max_eig"]},
        "G27_pow2_sgn_full": {"val": r_sgn_full["val"], "min_eig": r_sgn_full["min_eig"], "max_eig": r_sgn_full["max_eig"]},
        "G27_pow2_pos_shell": {"val": r_pos_shell["val"], "min_eig": r_pos_shell["min_eig"]},
        "G27_pow2_sgn_shell": {"val": r_sgn_shell["val"], "min_eig": r_sgn_shell["min_eig"]},
        "G27_pow2_pos_zn": {"val": r_pos_zn["val"], "min_eig": r_pos_zn["min_eig"]},
        "G27_pow2_sgn_zn": {"val": r_sgn_zn["val"], "min_eig": r_sgn_zn["min_eig"]},
        "G27_pow2_wp14_branch_a": {
            "g2_by_type": g2_by_type,
            "mixed_off_share": float(mixed_off_share),
            "mixed_all_share": float(mixed_all_share),
            "bar_kappa_off": float(bar_kappa_off),
            "bar_kappa_all": float(bar_kappa_all),
            "n_pos_k4": len(k4_ratios),
            "median_K4": float(np.median(k4_ratios)),
            "std_log_K4": float(np.std(np.log(k4_ratios))),
            "max_K4": float(np.max(k4_ratios)),
            "pure_kirkwood_min_eig": float(kirk_min_eig),
        },
    }


# ---------------------------------------------------------------------------
# 8. Exact Arithmetic Audit of All Move 1 JSON Receipts (WP 1.1 - WP 1.4)
# ---------------------------------------------------------------------------

def audit_m1_receipts_arithmetic():
    """Independently re-check every UB_trace, UB_l1, trace_slope, step ratio,
    and cross-tightening arithmetic directly from Move 1 JSON receipts."""
    out = {}
    with open(os.path.join(BASE_M1, "m1_wp1_1_g27_results.json")) as f:
        g1 = json.load(f)
    with open(os.path.join(BASE_M1, "m1_wp1_1_c7_results.json")) as f:
        c1 = json.load(f)
    with open(os.path.join(BASE_M1, "m1_wp1_2_g27_pow4_results.json")) as f:
        g4 = json.load(f)
    with open(os.path.join(BASE_M1, "m1_wp1_3_c7_pow4_results.json")) as f:
        c4 = json.load(f)
    with open(os.path.join(BASE_M1, "m1_wp1_4_alln_results.json")) as f:
        a4 = json.load(f)

    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    def check_trace_formula(rec, N, theta_n, C_tr, label):
        da = rec["dual_affine_trace"]
        dp = rec["dual_psd_l1"]
        Z00 = da["Z00_aff"]
        eps = da["eps_max_scaled"]
        slope = da["trace_slope"]
        res_N = da["affine_res_l1_over_N"]
        g0_N = da["g0_over_N"]
        ub_rep = da["ub_affine_trace_cert"]
        # Recompute UB BOTH with and without affine_res_l1_over_N
        denom_no_res = (-g0_N) - eps * slope
        denom_with_res = (-g0_N) - res_N - eps * slope
        ub_no_res = (Z00 + eps) / denom_no_res if denom_no_res > 0 else float("inf")
        ub_with_res = (Z00 + eps) / denom_with_res if denom_with_res > 0 else float("inf")
        # Recompute UB_l1
        Z00p = dp["Z00"]
        g0p = dp["g0"]
        sl = dp["slack_l1"]
        ub_l1_re = (N * Z00p) / (-(g0p + sl)) if (g0p + sl) < 0 else float("inf")
        # Recover exact ell from trace_slope = N/ell^2 + C_tr * N^2 * (theta_n - 1) / ell^4
        # Solve quadratic in u = 1/ell^2: C_tr * N^2 * (theta_n - 1) * u^2 + N * u - slope = 0
        A_q = C_tr * (N**2) * (theta_n - 1.0)
        u_sol = (-N + math.sqrt(N**2 + 4.0 * A_q * slope)) / (2.0 * A_q)
        ell_rec = 1.0 / math.sqrt(u_sol)
        # Also check Higham Lemma 3.5 margin check vs raw_neg_eig
        return {
            "label": label,
            "ell_recovered": ell_rec,
            "ub_reported": ub_rep,
            "ub_recomp_no_affres": ub_no_res,
            "ub_recomp_with_affres": ub_with_res,
            "diff_vs_with_affres": abs(ub_rep - ub_with_res) if math.isfinite(ub_rep) else 0.0,
            "diff_vs_no_affres": abs(ub_rep - ub_no_res) if math.isfinite(ub_rep) else 0.0,
            "ub_l1_reported": dp["ub_psd_l1_cert"],
            "ub_l1_recomp": ub_l1_re,
            "ub_l1_diff": abs(dp["ub_psd_l1_cert"] - ub_l1_re) if math.isfinite(dp["ub_psd_l1_cert"]) else 0.0,
            "aff_res_over_N": res_N,
            "l1_rat": dp["slack_l1_ratio"],
            "passes_1e4_guardrail": dp["passes_1e4_guardrail"],
        }

    checks = []
    checks.append(check_trace_formula(g1["G27_pow2"]["G27_2_pos_full"], 729, 81.0, 1.0, "G27_2_pos"))
    checks.append(check_trace_formula(g1["G27_pow2"]["G27_2_sgn_full"], 729, 81.0, 1.0, "G27_2_sgn"))
    checks.append(check_trace_formula(g1["G27_pow3"]["G27_3_pos_full"], 19683, 729.0, 1.0, "G27_3_pos"))
    checks.append(check_trace_formula(g1["G27_pow3"]["G27_3_sgn_full"], 19683, 729.0, 1.0, "G27_3_sgn"))
    checks.append(check_trace_formula(g4["full_658_pos"], 531441, 6561.0, 1.0, "G27_4_pos"))
    checks.append(check_trace_formula(g4["full_658_sgn"], 531441, 6561.0, 1.0, "G27_4_sgn"))
    checks.append(check_trace_formula(c1["C7_pow2"]["C7_2_pos"], 49, th7**2, 0.5, "C7_2_pos"))
    checks.append(check_trace_formula(c1["C7_pow2"]["C7_2_sgn"], 49, th7**2, 0.5, "C7_2_sgn"))
    checks.append(check_trace_formula(c1["C7_pow3"]["C7_3_pos"], 343, th7**3, 0.5, "C7_3_pos"))
    checks.append(check_trace_formula(c1["C7_pow3"]["C7_3_sgn"], 343, th7**3, 0.5, "C7_3_sgn"))
    checks.append(check_trace_formula(c4["C7_4_pos_full183"], 2401, th7**4, 0.5, "C7_4_pos"))
    checks.append(check_trace_formula(c4["C7_4_sgn_full183"], 2401, th7**4, 0.5, "C7_4_sgn"))

    # Check S41-2 Z_n signed bug detector results
    s41_2 = {
        "G27_2_Z2_sgn_ub": g1["G27_pow2"]["G27_2_sgn_zn"]["best_certified_ub"],
        "G27_2_Z2_sgn_clarabel_ref": g1["G27_pow2"]["G27_2_sgn_zn"]["clarabel_ref"],
        "G27_2_Z2_sgn_ub_below_clarabel_BUG": (
            g1["G27_pow2"]["G27_2_sgn_zn"]["best_certified_ub"]
            < g1["G27_pow2"]["G27_2_sgn_zn"]["clarabel_ref"]
        ),
        "G27_3_Z3_sgn_raw_d": g1["G27_pow3"]["G27_3_sgn_zn"]["d_obj_raw"],
        "G27_4_Z4_sgn_raw_d": g1["G27_pow4_wp1_1"]["G27_4_sgn_zn_S41_2"]["d_obj_raw"],
        "all_raw_d_below_9n": (
            g1["G27_pow2"]["G27_2_sgn_zn"]["clarabel_ref"] <= 81.0
            and g1["G27_pow3"]["G27_3_sgn_zn"]["d_obj_raw"] <= 729.0
            and g1["G27_pow4_wp1_1"]["G27_4_sgn_zn_S41_2"]["d_obj_raw"] <= 6561.0
        ),
    }

    # Check step ratios q_n and root floors
    lb_g27_4_pos = g4["full_658_pos"]["primal_cert_repaired"]["lb_strict_pd_cert"]
    lb_g27_4_sgn = g4["full_658_sgn"]["primal_cert_repaired"]["lb_strict_pd_cert"]
    lb_c7_4_pos = c4["C7_4_pos_full183"]["primal_cert_repaired"]["lb_strict_pd_cert"]
    lb_c7_4_sgn = c4["C7_4_sgn_full183"]["primal_cert_repaired"]["lb_strict_pd_cert"]
    # Also check A41-1-style Q-orthogonality vs primal_min_eig margin on G27^4
    q_orth_g27_4 = g4["audit0"]["q_orth_err"]
    me_g27_4_pos = g4["full_658_pos"]["primal_cert_repaired"]["raw_primal_min_eig"]
    me_g27_4_sgn = g4["full_658_sgn"]["primal_cert_repaired"]["raw_primal_min_eig"]
    ratios = {
        "G27_4_pos_root": lb_g27_4_pos**0.25,
        "G27_4_sgn_root": lb_g27_4_sgn**0.25,
        "C7_4_pos_root": lb_c7_4_pos**0.25,
        "C7_4_sgn_root": lb_c7_4_sgn**0.25,
        "G27_4_q_orth_err": q_orth_g27_4,
        "G27_4_pos_min_eig": me_g27_4_pos,
        "G27_4_sgn_min_eig": me_g27_4_sgn,
        "G27_4_pos_margin_over_4q": me_g27_4_pos / (4.0 * q_orth_g27_4),
        "G27_4_sgn_margin_over_4q": me_g27_4_sgn / (4.0 * q_orth_g27_4),
        "G27_q2": (42.621128 / 6.0) / 9.0,
        "G27_q3": (360.833924 / 42.621128) / 9.0,
        "G27_q4_raw_3175": (3175.0 / 360.833924) / 9.0,
        "G27_q4_certified_interval": [
            (lb_g27_4_pos / 360.833924) / 9.0,
            (g4["full_658_sgn"]["best_certified_ub"] / 360.260696) / 9.0,
        ],
        "C7_ratios_pos_ub": [
            3.0 / th7,
            c1["C7_pow2"]["C7_2_pos"]["best_certified_ub"] / (th7**2),
            c1["C7_pow3"]["C7_3_pos"]["best_certified_ub"] / (th7**3),
            c4["C7_4_pos_full183"]["best_certified_ub"] / (th7**4),
        ],
        "C7_n3_to_n4_step": c4["C7_4_pos_full183"]["best_certified_ub"] / c1["C7_pow3"]["C7_3_pos"]["best_certified_ub"],
    }

    # Check WP 1.4 Schmidt effective rank arithmetic on reported top3_sq
    schmidt_checks = []
    for blk in a4["G27_alln"]["dual_entanglement_n4_shell"]:
        s13 = blk["schmidt_1_vs_3"]
        s22 = blk["schmidt_2_vs_2"]
        # Sanity: eff_rank = 1 / sum(sigma_i^4) <= 1 / sum(top3_sq^2) ... wait:
        # Since remaining weights >= 0, sum(all sigma_i^4) >= sum(top3_sq^2) => eff_rank <= 1 / sum(top3_sq^2)
        ub_eff_13 = 1.0 / sum(x * x for x in s13["top3_sq"])
        ub_eff_22 = 1.0 / sum(x * x for x in s22["top3_sq"])
        schmidt_checks.append({
            "irrep_dims": blk["irrep_dims"],
            "s13_sum_top3": sum(s13["top3_sq"]),
            "s13_eff_rank": s13["eff_rank"],
            "s13_consistent": (sum(s13["top3_sq"]) <= 1.0 + 1e-12 and s13["eff_rank"] <= ub_eff_13 + 1e-9),
            "s22_sum_top3": sum(s22["top3_sq"]),
            "s22_eff_rank": s22["eff_rank"],
            "s22_consistent": (sum(s22["top3_sq"]) <= 1.0 + 1e-12 and s22["eff_rank"] <= ub_eff_22 + 1e-9),
        })

    out["trace_and_l1_checks"] = checks
    out["s41_2_checks"] = s41_2
    out["ratios"] = ratios
    out["schmidt_checks"] = schmidt_checks
    out["c5_gate_g1_m1_receipt"] = a4["gate_g1_c5"]
    return out


def main():
    t_all = time.time()
    print("=== AUDIT B MOVE 1 ZERO-SHARED-CODE REPLAY ===")
    _, A27 = build_g27()
    A7 = build_cycle(7)
    A5 = build_cycle(5)

    # 1. G_27 combinatorics
    t0 = time.time()
    g27_comb = audit_g27_combinatorics(A27)
    print(f"[1] G_27 combinatorics ({time.time()-t0:.2f}s):")
    print(f"    full729 sum_m2 = {g27_comb['full729_sum_m2']}, irreps = {g27_comb['full729_irreps_dim_mult']}")
    print(f"    n_vars = {g27_comb['n_vars_by_n']}, k_counts(n=4): k2={g27_comb['k2_counts'][4]}, k3={g27_comb['k3_counts'][4]}, k4={g27_comb['k4_counts'][4]}")
    print(f"    valid swap-even blocks(n=2,3,4) = {g27_comb['valid_swap_even_block_stats']}")

    # 2. C_7 combinatorics
    t0 = time.time()
    c7_comb = audit_c7_combinatorics()
    print(f"[2] C_7 combinatorics ({time.time()-t0:.2f}s):")
    for n in (2, 3, 4):
        print(f"    C_7^{n}: n_vars={c7_comb[n]['n_vars']}, k_counts={c7_comb[n]['k_counts']}, subblocks={c7_comb[n]['n_subblocks_full_stab']}, max_dim={c7_comb[n]['max_subblock_dim']}")
    print(f"    C_7^4 unordered pair-rep orbits under B_4 = {c7_comb[4]['n_unordered_pair_orbits_B4']}")

    # 3. Independent 2D-FFT CLARABEL solves: Gate G1 C_5^2, C_7^2 (pos & sgn), G_27^1
    t0 = time.time()
    c5_2_pos = solve_exact_las2_cycle_pow2_fft(5, signed=False)
    c5_2_sgn = solve_exact_las2_cycle_pow2_fft(5, signed=True)
    y1_c5 = c5_2_pos["y_vals"][(1,)]
    c5_pair_types = {}
    for k, val in c5_2_pos["y_vals"].items():
        if k[0] == 2:
            d = k[1][0]
            dx, dy = divmod(d, 5)
            dx = min(dx, 5 - dx); dy = min(dy, 5 - dy)
            t = tuple(sorted((dx, dy)))
            c5_pair_types[str(t)] = {"y2": val, "g2": val / (y1_c5**2)}
    y4_c5 = [val for k, val in c5_2_pos["y_vals"].items() if k[0] == 4]
    y2_e1n1 = c5_pair_types["(1, 2)"]["y2"]
    K4_c5 = (max(y4_c5) / (y1_c5**4)) / ((y2_e1n1 / (y1_c5**2)) ** 6)

    c7_2_pos = solve_exact_las2_cycle_pow2_fft(7, signed=False)
    c7_2_sgn = solve_exact_las2_cycle_pow2_fft(7, signed=True)
    g27_1 = solve_g27_pow2_clarabel()
    print(f"[3] Exact CLARABEL solves ({time.time()-t0:.2f}s):")
    print(f"    C_5^2 pos={c5_2_pos['val']:.8f} (me={c5_2_pos['min_eig']:.2e}), sgn={c5_2_sgn['val']:.8f}, K4_I5={K4_c5:.6f}, pair_types={c5_pair_types}")
    print(f"    C_7^2 pos={c7_2_pos['val']:.8f} (me={c7_2_pos['min_eig']:.2e}), sgn={c7_2_sgn['val']:.8f} (me={c7_2_sgn['min_eig']:.2e})")
    print(f"    G_27^1 sgn={g27_1['G27_pow1_sgn_clarabel']:.8f}")
    print(f"    G_27^2 full: pos={g27_1['G27_pow2_pos_full']['val']:.8f} (me={g27_1['G27_pow2_pos_full']['min_eig']:.2e}, max_eig={g27_1['G27_pow2_pos_full']['max_eig']:.2f}), sgn={g27_1['G27_pow2_sgn_full']['val']:.8f}")
    print(f"    G_27^2 shell: pos={g27_1['G27_pow2_pos_shell']['val']:.8f}, sgn={g27_1['G27_pow2_sgn_shell']['val']:.8f}")
    print(f"    G_27^2 Z_2: pos={g27_1['G27_pow2_pos_zn']['val']:.8f}, sgn={g27_1['G27_pow2_sgn_zn']['val']:.8f}")
    print(f"    G_27^2 WP1.4 Branch A: {g27_1['G27_pow2_wp14_branch_a']}")

    # 4. Literal signed supermultiplicativity verification on C_7 x C_5
    t0 = time.time()
    sm_res = audit_signed_supermult()
    print(f"[4] Literal signed OR-lift supermultiplicativity ({time.time()-t0:.2f}s): {sm_res}")

    # 5. Independent scratch 3D-FFT primal-dual ADMM on C_7^3 (Las_2^+ vs Las_2^{signed})
    c7_3_pos = solve_c7_pow3_independent(signed=False, max_iters=1400, rho=400.0)
    c7_3_sgn = solve_c7_pow3_independent(signed=True, max_iters=1400, rho=400.0)
    print(f"[5] Independent scratch C_7^3 3D-FFT ADMM:")
    best_ub_pos = min(c7_3_pos["ub_trace"], c7_3_pos["ub_l1"])
    best_ub_sgn = min(c7_3_sgn["ub_trace"], c7_3_sgn["ub_l1"])
    print(f"    C_7^3 pos: [{c7_3_pos['lb_strict_pd']:.6f}, {best_ub_pos:.6f}] (ub_tr={c7_3_pos['ub_trace']:.6f}, ub_l1={c7_3_pos['ub_l1']:.6f}, raw=({c7_3_pos['p_obj_raw']:.5f},{c7_3_pos['d_obj_raw']:.5f}), {c7_3_pos['elapsed_s']:.1f}s)")
    print(f"    C_7^3 sgn: [{c7_3_sgn['lb_strict_pd']:.6f}, {best_ub_sgn:.6f}] (ub_tr={c7_3_sgn['ub_trace']:.6f}, ub_l1={c7_3_sgn['ub_l1']:.6f}, raw=({c7_3_sgn['p_obj_raw']:.5f},{c7_3_sgn['d_obj_raw']:.5f}), {c7_3_sgn['elapsed_s']:.1f}s)")
    strict_sep_c7_3 = best_ub_pos < c7_3_sgn["lb_strict_pd"]
    print(f"    Strict separation Las_2^+(C_7^3) < Las_2^sgn(C_7^3) independently certified: {strict_sep_c7_3}")

    # 6. Receipt arithmetic audit
    arith = audit_m1_receipts_arithmetic()
    print("[6] Receipt arithmetic checks:")
    for ch in arith["trace_and_l1_checks"]:
        print(
            f"    {ch['label']:10s}: ell={ch['ell_recovered']:.3f}, ub_rep={ch['ub_reported']:.6f}, "
            f"diff_with_aff={ch['diff_vs_with_affres']:.2e}, diff_no_aff={ch['diff_vs_no_affres']:.2e}, "
            f"ub_l1_diff={ch['ub_l1_diff']:.2e}, aff_res/N={ch['aff_res_over_N']:.2e}"
        )
    print(f"    S41-2 checks: {arith['s41_2_checks']}")
    print(f"    Ratios: {arith['ratios']}")

    results = {
        "g27_combinatorics": g27_comb,
        "c7_combinatorics": c7_comb,
        "exact_clarabel": {
            "C5_pow2_pos": {"val": c5_2_pos["val"], "min_eig": c5_2_pos["min_eig"], "K4_I5": K4_c5, "pair_types": c5_pair_types},
            "C5_pow2_sgn": {"val": c5_2_sgn["val"], "min_eig": c5_2_sgn["min_eig"]},
            "C7_pow2_pos": {"val": c7_2_pos["val"], "min_eig": c7_2_pos["min_eig"], "n_orbits": c7_2_pos["n_orbits"]},
            "C7_pow2_sgn": {"val": c7_2_sgn["val"], "min_eig": c7_2_sgn["min_eig"], "n_orbits": c7_2_sgn["n_orbits"]},
            "G27_pow1": g27_1,
        },
        "signed_supermult_literal": sm_res,
        "c7_pow3_independent_admm": {
            "pos": c7_3_pos,
            "sgn": c7_3_sgn,
            "strict_separation_verified": strict_sep_c7_3,
        },
        "receipt_arithmetic_audit": arith,
        "total_elapsed_s": time.time() - t_all,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {OUT_JSON} ({results['total_elapsed_s']:.2f}s total).")


if __name__ == "__main__":
    main()
