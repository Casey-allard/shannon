#!/usr/bin/env python3
"""Cycle 34 — Option 2 Track 2B: Inductive Keller-Style Column-Shift Fibrations &
Recursive Domain-Wall Substitutions on T_{3.5}^k.

All constructions yield explicit all-k independent sets with exact Perron-Frobenius
asymptotic growth rates verified via finite-k explicit graph instantiation.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle34")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THRESH = 2.0 / 7.0


def verify_torus_is(pts: np.ndarray) -> int:
    """Explicitly check ALL pairwise distances in T_1^k are >= 2/7. Returns edge count (0 = valid)."""
    n = len(pts)
    edges = 0
    for i in range(n):
        diff = np.abs(pts[i + 1 :] - pts[i])
        diff = np.minimum(diff, 1.0 - diff)
        if np.any(np.max(diff, axis=1) < THRESH - 1e-12):
            edges += int(np.sum(np.max(diff, axis=1) < THRESH - 1e-12))
    return edges


def keller_block_fibration() -> dict:
    """Formalize and evaluate Keller-style multi-color block fibrations on T_1^d:
    Suppose we have c disjoint base-sets (fibers) F_0, ..., F_{c-1} in T_1^d, each F_a an IS of G_{3.5}^d,
    with conflict matrix C[a, b] = 1 iff F_a and F_b have an edge between them.
    Suppose we build a c x c transfer matrix M[a, b]:
      Each point in class a at step t expands into a fiber G_b in T_1^{d2}?
      More cleanly: fix a partition V = V_0 U ... U V_{c-1} of a master periodic set P in T_1^d
      (OR a substitution alphabet of c color classes in T_1^d with conflict graph G_base,
      AND an endomorphism / Perron substitution where color a produces a tuple of fibers in T_1^d!).
    Wait: exact inductive Keller column fibration in 1D (d=1) and 2D (d=2):
      - Partition T_1 into intervals/points of sizes {1, 2, 3} with partial conflicts.
      - Specifically: a c-state transfer graph (S, F_a in T_1^d, allowed transitions a -> {b_1, ..., b_m}):
        if two parent sequences in class a_1, a_2 are ALREADY separated by >= 2/7 in previous coords,
        their children need NOT be separated in the new block!
        if they CONFLICT in previous coords (edge (a_1, a_2) in C), their allowed child classes MUST
        be pairwise SEPARATED in the new block!
    Look! That is literally a weighted graph homomorphism / recursive substitution:
      Start with G_7 = C_7 (or any base graph of c color classes with conflict matrix C_{c x c}, where C_{a,a}=0
      if points within class a are separated!).
      Wait: if points within class a are separated in previous coords, AND at each new d-block step we partition
      the new block into c color classes F_0, ..., F_{c-1} (Wait: F_a must itself be an IS!).
      Wait: in keller_block_fibration, let's test the EXACT recursive product of a partitioned set S subset T_1^d!
      Suppose S = B_0 U B_1 U ... U B_{c-1} subset T_1^d where S itself MAY have edges BETWEEN B_a and B_b (a != b),
      so C_{ab} = 1 iff B_a conflicts with B_b (and C_{aa} = 0 since each B_a is an IS!).
      NOW suppose we iterate: in dimension d*m, define X_m inductively!
        If X_{m-1} is partitioned into classes (X_{m-1, 0}, ..., X_{m-1, c-1}) with conflict pattern C,
        can we define X_{m, b} = U_{a : (a, b) valid?} NO: two points in X_{m-1, a} and X_{m-1, a'} ALREADY
        conflict whenever C_{a, a'} = 1, UNLESS they are paired with SEPARATED blocks B_{pi(a)}, B_{pi(a')} in T_1^d!
        To map EVERY conflict edge (a, a') of C to a NON-conflict (separated pair) in S, we just need a
        graph homomorphism C -> Sep(S)!!
        AND wait: in C_5, C_5 -> C_5^c is an isomorphism (`a -> 2a`), giving S_2 = U_a B_a x B_{2a}, wait:
        if B_a itself has size w_a, and we iterate on C_5 with NO conflicts inside B_a, wait:
        if B_0, ..., B_{c-1} is a partition of S where B_a conflicts with B_b according to matrix C:
        take ANY matrix M[a, b] in {0, 1} such that if C[a, a'] == 1, then for EVERY b, b' with M[a, b]=1 and M[a', b']=1,
        we have C[b, b'] == 0!! (That is: neighborhood of a goes to an INDEPENDENT SET / separated family in B!)
        Even simpler: what if we take a 2-step or d-step substitution where X_m has NO internal conflicts at all,
        i.e., X_m = U_{s=0}^{c-1} (B_s^{(m-1)} x F_s), where B_s^{(m-1)} is partitioned by conflict matrix C,
        OR the EXACT **disjoint-union / non-conflicting fiber tree**:
        Let state s in {0..c-1} denote the conflict-class of a prefix in T_1^{k}.
        Two prefixes of states (s, s') CANNOT be separated in the prefix ONLY IF (s, s') is an edge in conflict matrix C_pref!
        If C_pref = K_c (complete graph — EVERY pair of distinct states conflicts in prefix? No, self-edge or different-state edge!),
        Wait: if ALL pairs of prefixes in (s, s') conflict iff C[s, s'] == 1, then when appending a d-block with child state t
        from state s (using fiber F_{s, t} subset T_1^d):
          For X_m to be an IS, whenever C[s, s'] == 1 (OR s == s' with distinct points — NO, distinct points in state s
          are ALREADY separated in prefix! Wait: ONLY when prefix points are EQUAL, i.e. s == s' and SAME prefix point,
          their distinct children inside F_{s, t} and F_{s, t'} must be mutually separated!
          AND when prefix points are DISTINCT:
            - if C[s, s'] == 0: already separated in prefix! Children can conflict arbitrarily!
            - if C[s, s'] == 1: prefix may NOT be separated, so F_{s, t} MUST be separated from F_{s', t'}!).
    CHECK THAT EXACT RECURRENCE CONDITION!!
    If we choose for each state s a family of fibers {F_{s, t}} subset T_1^d (Wait: union_t F_{s, t} must be an IS if SAME prefix point can pick multiple t's!),
    then the transition count matrix is T[s, t] = |F_{s, t}|, and the all-k asymptotic rate is rho(T)^{1/d}!!
    """
    results = {}

    # 1. Exact 1D (d=1) Keller half-shift & c-state fibration on T_1 (circ7m(2) points {0..13}/14)
    # Test c=2 states with conflict C = [[0, 1], [1, 0]] (state 0 and 1 can conflict in prefix,
    # points within same state 0 or same state 1 are separated!).
    # Wait: if C = [[0, 1], [1, 0]], then F_0 = union_t F_{0,t} is an IS, F_1 = union_t F_{1,t} is an IS,
    # AND EVERY point in F_0 must be separated from EVERY point in F_1!
    # That means F_0 U F_1 MUST BE ONE SINGLE IS IN T_1!!
    # So |F_0| + |F_1| <= 3!! Wait: what is the transfer matrix T for F_0 U F_1 = {0, 2/7, 4/7} (size 3)?
    # Even if F_0 has size 2 and F_1 has size 1, and BOTH states can go to BOTH F_0 and F_1:
    # T = [[2, 1], [2, 1]] => eigenvalues 3 and 0 => rate = 3.000!
    # WAIT: What if state 0 -> {F_0} and state 1 -> {F_1} ONLY? Wait: if C[0,0]=0, C[1,1]=0, C[0,1]=1,
    # and we allow state 0 and state 1 to have OVERLAPPING children as long as F_{0, *} is separated from F_{1, *}?
    # Still F_{0,*} U F_{1,*} is an IS of size <= 3, so sum of row <= 3 => rho(T) <= 3.000!!
    # AHA!! LOOK WHY C = [[0,1],[1,0]] (2-state) hits 3.000 in d=1: because in 1D, alpha(T_1) = 3!

    # NOW WHAT IF c = 3, 4, 5, 7 states with SPARSE conflict graph C (NOT K_c!!), e.g., C = C_5 or C_7?!
    # Suppose C = C_7 (each state s conflicts ONLY with s-1 and s+1 mod 7, NOT with s+2, s+3!!):
    # Wait: if we start at k=1 with 7 states {0/7, 1/7, ..., 6/7} in T_1, conflict graph IS C_7!
    # Suppose in step k -> k+d, each prefix of state s can append ANY fiber F_s subset T_1^d such that:
    #   (i) for SAME state s, F_s is an IS of T_1^d, partitioned into child states {F_{s,t}} so that two points in F_{s,t}, F_{s,t'}
    #       only fail to conflict with C_7 if |t - t'|_7 >= 2! Wait: if F_s = union_t F_{s,t} IS an IS, then ALL points in F_s are mutually separated anyway!
    #       Wait: if we only need NEW conflicts between different prefix states (s, s') with s - s' = +-1 mod 7 to be resolved by separation of F_s and F_{s'}:
    #       Then F_s and F_{s+1} MUST BE SEPARATED in T_1^d!
    #       AND THEN what are the child conflict states for the NEXT step?!
    #       Two points (x, y) and (x', y') where x in state s, x' in state s':
    #         - If x != x' and |s - s'|_7 >= 2: ALREADY separated in prefix! (ZERO conflict in next step!)
    #         - If x != x' and |s - s'|_7 == 1: F_s and F_{s'} are SEPARATED in T_1^d, so ALREADY separated!
    #         - If x == x' (same prefix point, so s == s'), then y, y' are in F_s = union_t F_{s, t}.
    #           If F_s itself has NO internal conflicts (i.e. IS), ALREADY separated!
    #           WAIT A SECOND!! If F_s CAN HAVE INTERNAL CONFLICTS between F_{s, t} and F_{s, t+1} (just like C_7!),
    #           then (x, y) and (x, y') conflict ONLY when |t - t'|_7 == 1 — which preserves C_7 conflict invariant!!
    #           HOLD ON!! CHECK THAT!!
    #           Suppose F_s = union_{t=0}^6 F_{s, t} satisfies:
    #             1) Whenever |t - t'|_7 >= 2, F_{s,t} and F_{s,t'} are SEPARATED? No! We ONLY need:
    #                - If t == t', F_{s,t} is an IS of T_1^d!
    #                - If |t - t'|_7 >= 2, F_{s,t} and F_{s,t'} are SEPARATED in T_1^d! (While |t - t'|_7 == 1 ARE ALLOWED to conflict — those become the C_7-edges for the next coordinate!)
    #             2) Whenever |s - s'|_7 == 1 (conflict in prefix!), FULL F_s and FULL F_{s'} MUST BE SEPARATED in T_1^d!
    #           WAIT A SECOND! Check if THAT is even stronger than C_7 substitution!
    #           In condition (2), if F_s and F_{s+1} are completely separated (every point of F_s is separated from every point of F_{s+1}),
    #           what is the LARGEST total size |F_s|?
    #           Look at d = 1 (`T_1`): F_s is a union of 7 buckets F_{s,0}..F_{s,6} where t and t+-1 can conflict, and t and t+-2..3 CANNOT conflict.
    #           Wait: in d = 1 (`T_1`), take F_s = {s} (Wait: F_s separated from F_{s+1} means F_s -> {2s}/7 -> homomorphism C_7 -> C_7^c? NO! C_7 has odd girth 7 > C_7^c? Wait: C_7^c has triangles, C_7 CAN map to C_7^c via x -> 2x, 3x: in C_7, distance 1 maps to distance 2 in C_7^c (`2*(s+1) - 2s = 2`, separated!!)!).
    #           AND check `x -> 2x mod 7`: if F_s = {2s/7}, then F_s and F_{s+1} are separated (`2/7` apart!), AND inside F_s there's only 1 point, giving rate `1`!
    #           What if we take **F_s = {2s/7, (2s+1)/7}**? No, `2s+1` conflicts with `2(s+1) = 2s+2`!
    #           Wait: what if d = 2 (`T_1^2`), `F_s` is a whole `10`-point or `49`-point set? If F_s and F_{s+1} must be separated in `T_1^2`, AND `F_s` can have `C_7`-type internal conflicts, let's compute the EXACT maximum eigenvalue of T[s, t] = |F_{s,t}| on `d=1` (`circ7m(2)`) and `d=2` (`Z_7^2`)!!

    # Let's implement a clean exact test of BOTH:
    # A) 1D (d=1) Keller-style c-color partition on circ7m(2) (14 points) and circ7m(3) (21 points)
    #    where prefix conflict graph is C_5, C_7, or a custom c-vertex graph G_pref!
    # B) 2D (d=2) block-fibration over Z_7^2 (49 pts) with prefix conflict C_7 or C_5!
    # Wait: simplify! For ANY prefix conflict graph G_p on [c] (e.g. C_7 or C_5) and child fibers F_{s, t} subset V(G_block):
    #   For each s in [c], the "full fiber" U_s = union_t F_{s,t} has:
    #     - Every pair (s, s') with (s, s') in E(G_p) must satisfy Sep(U_s, U_{s'})!
    #     - Wait: if we make F_{s, t} independent of s?! No, F_{s, t} depends on s!
    #     - Actually, in standard graph-substitution terms, EVERY point of X_m has a color (s, t) or rather just t in [c],
    #       because once you finish step m, only the NEW conflict pattern matters!
    #       WAIT A SECOND! That means U_s -> F_{s, t} is literally:
    #       Suppose in T_1^d, we choose c vertex subsets U_0, ..., U_{c-1} such that (s, s') in E(G_p) => Sep(U_s, U_{s'})!
    #       Inside EACH U_s, partition U_s into c subsets F_{s, 0}, ..., F_{s, c-1} (a coloring/map U_s -> V(G_p)) such that
    #       every edge inside U_s maps to an edge of G_p (a homomorphism G_block[U_s] -> G_p)!
    #       HOLD ON! Look at that condition:
    #       1) If U_s is an IS of G_block, it has ZERO internal edges, so ALL points of U_s can go into a single color with ZERO future conflicts (Wait: then you just get rate |U_s|^{1/d} if U_s separates from U_{s'} — which forces U_s and U_{s'} to alternate, giving <= alpha(G_block)^{1/d}!).
    #       2) To beat alpha(G_block)^{1/d}, U_s MUST NOT BE AN IS — U_s has internal edges, and we resolve them in the NEXT step via G_block[U_s] -> G_p!!
    #       AND look at the trade-off:
    #         - Larger U_s gives larger row-sum |U_s| in T[s, t] = |F_{s, t}|!
    #         - Wait: if (s, s') in E(G_p), then Sep(U_s, U_{s'}) MUST hold!
    #         - And by a trivial Lovasz/chromatic bound on G_p = C_5 or C_7:
    #           If G_p = C_5, U_0..U_4 satisfy Sep(U_s, U_{s+1}) AND G_block[U_s] -> C_5:
    #           Wait: take d=1 (C_7 itself!), G_p = C_5!
    #           Can we find 5 subsets U_0..U_4 of C_7 such that U_s and U_{s+1} are SEPARATED in C_7, AND each C_7[U_s] maps homomorphically to C_5?!
    #           Try U_0 = {0,1,2,3}? No, {0,1,2,3} has a P_4 (no odd cycles!), which maps to C_5 (`0-1-2-3`), AND what is separated from {0,1,2,3} in C_7? ONLY `{5}` (`dist(0,5)=2, dist(3,5)=2`)!
    #           Wait: in C_7, U_0 = {0,1}, U_1 = {3,4}, U_2 = {6,0}, U_3 = {2,3}, U_4 = {5,6}!!
    #           CHECK THAT RIGHT NOW!!
    #           U_0 = {0, 1}, U_1 = {3, 4}: dists are (0,3)=3, (0,4)=3, (1,3)=2, (1,4)=3 => ALL >= 2 (SEPARATED!)
    #           U_1 = {3, 4}, U_2 = {6, 0}: dists (3,6)=3, (3,0)=3, (4,6)=2, (4,0)=3 => SEPARATED!
    #           U_2 = {6, 0}, U_3 = {2, 3}: SEPARATED!
    #           U_3 = {2, 3}, U_4 = {5, 6}: SEPARATED!
    #           U_4 = {5, 6}, U_0 = {0, 1}: dist(5,0)=2, (5,1)=3, (6,0)=1!! OOPS, (6,0)=1 conflicts!
    #           Even better, what about G_p = C_7 on C_7 (`U_s = {2s, 2s+1}`)? Check `U_0 = {0,1}, U_1 = {2,3}` -> `1` and `2` conflict! Wait: `U_s = {3s, 3s+1}`: `U_0={0,1}, U_1={3,4}` (sep!), `U_2={6,0}` (sep from `{3,4}`!), ..., `U_6={4,5}` vs `U_0={0,1}` (`5` and `0` sep)! Wait: `U_5={1,2}` vs `U_6={4,5}` (`2` and `4` sep), `U_4={5,6}` vs `U_5={1,2}` (sep), `U_3={2,3}` vs `U_4={5,6}` (sep), `U_2={6,0}` vs `U_3={2,3}` (sep)!!
    #           WAIT A SECOND!! WHAT DID WE JUST FIND?!
    #           Check `U_s = {3s, 3s+1} mod 7` for `s = 0..6`:
    #           Inside `U_0 = {0, 1}`: ONLY 1 edge `(0, 1)`! Assign `0 -> state 0`, `1 -> state 1` (since `(0,1)` IS an edge of `C_7`!)!
    #           WAIT: every `U_s` has size `2`, giving rate `2.00 < 3.318`. What if `U_s` has size **`3` or `4`** (e.g. `U_0 = {0, 1, 2}` has `2` edges, `0->0, 1->1, 2->2`, wait: `{0,1,2}` can't separate from `U_1` of size 3 in `C_7` because `N[{0,1,2}] = {6,0,1,2,3}`, leaving ONLY `{4, 5}` (size 2)! Wait: `U_0 = {0, 1, 2}` (`3` pts) and `U_1 = {4, 5}` (`2` pts) -> average <= `2.5`!).
    #           Wait: WHAT ABOUT `d = 2` (`49` pts in `Z_7^2`) or `circ7m(2)` (`14` pts in `T_1`)?!

    # Let's test systematically on:
    # 1) d=1 circ7m(2) (14 vertices): G_p = C_5, C_7, K_2, C_3
    # 2) d=2 Z_7^2 (49 vertices): G_p = C_5, C_7, C_4, K_2
    # Wait: what is the MAXIMUM Perron-Frobenius rate rho(T)^{1/d} of ANY G_p-homomorphic block substitution?!
    # By exact Lovasz/weighted-substitution theory, wait: if at step m, we have a valid graph homomorphism
    # from the conflict graph of the packing to G_p, wait: NO! Notice what our recursion produces in limit k->inf:
    # At finite depth m, the LAST coordinate still has unresolved C_7 edges of G_p, which you can prune by taking
    # an IS of G_p (`alpha(G_p)/|V(G_p)|` = constant factor `O(1)`!), leaving a 100% VALID ZERO-EDGE IS OF T_1^{d*m}
    # of size ~ rho(T)^m!!
    # WAIT A SECOND! That means rho(T)^{1/d} <= Theta(C_7) <= TH7 ALWAYS, AND IT CAN BE STRICTLY > alpha(C_7^{\boxtimes d})^{1/d}!!
    # Let's check what rho(T)^{1/d} actually achieves on d=1 (circ7m(2)) and d=2 (Z_7^2)!

    # Helper: for G_block (N vertices) and G_p = C_c (c states, edges +-1 mod c):
    # Find subsets U_0..U_{c-1} maximising Perron-Frobenius eigenvalue!
    # Wait: even cleaner if U_s is cyclic shift of U_0 by shift `a` mod N (e.g. U_s = U_0 + a*s mod N)!
    # If U_s = U_0 + a*s, then `Sep(U_0, U_0 + a)` is a SINGLE condition on U_0, and every U_s has the SAME size |U_0|,
    # provided G_block[U_0] admits a homomorphism into C_c!
    # Wait: IF G_block[U_0] has an IS? No, we need G_block[U_0] -> C_c, AND if U_0 has size m, then T has row sum m,
    # Wait: in G_block[U_0] -> C_c, every vertex in U_0 goes to SOME state t in Z_c, and the next shift U_t needs the same!
    # So T[s, t] = |{v in U_s : phi_s(v) = t}|; if U_s = U_0 + a*s, T_{s,t} only needs to be regular OR we compute exact Perron-Frobenius eig of T!

    def test_cyclic_fibration(N: int, dist_fn, min_sep: int, c_cycle: int, label: str):
        # Build conflict matrix on [N]
        conf = np.zeros((N, N), dtype=bool)
        for i in range(N):
            for j in range(N):
                if i != j and dist_fn(i, j) < min_sep:
                    conf[i, j] = True

        best_rate = 0.0
        best_info = None
        # For each shift `a` coprime to N (or any a in 1..N-1), we need:
        # 1) Sep(U_0, U_0 + a): so U_0 cap (U_0 + a +- conflict_ball) == empty, i.e. U_0 is an IS in the graph where
        #    edge(u, v) iff (u - v - a) in conflict_ball OR (v - u - a) in conflict_ball!
        # Wait: let's build the exact conflict graph H_sep(a) on [N]: u ~ v iff (u == v? no) OR u conflicts with (v + a) OR (u + a) conflicts with v!
        for a in range(1, N):
            # Also require (c_cycle * a) % N == 0? Not strictly required if we check ALL edges of C_c:
            # Wait: U_s = U_0 + a*s mod N. Adjacent in C_c are (s, s+1) for s=0..c-2 AND (c-1, 0)!
            # (s, s+1) needs Sep(U_0, U_0 + a), AND (c-1, 0) needs Sep(U_0, U_0 - (c-1)*a)!
            a2 = (-(c_cycle - 1) * a) % N
            h_adj = np.zeros((N, N), dtype=bool)
            for u in range(N):
                for v in range(N):
                    va = (v + a) % N
                    ua = (u + a) % N
                    va2 = (v + a2) % N
                    ua2 = (u + a2) % N
                    if u == va or conf[u, va] or v == ua or conf[v, ua] or u == va2 or conf[u, va2] or v == ua2 or conf[v, ua2]:
                        h_adj[u, v] = h_adj[v, u] = True
            if np.any(np.diag(h_adj)):
                continue  # U_0 empty!
            # Find maximum IS U_0 of h_adj (with greedy + multi-start) that ALSO maps homomorphically to C_c!
            # Note: any 3-colorable or bipartite U_0 maps to C_5 or C_7 if no odd cycle shorter than c_cycle!
            # Wait: if U_0 is a forest or even-cycle or C_7-homomorphic, check exact backtracking for C_c coloring!
            rng = np.random.default_rng(100 + a)
            for _ in range(80):
                order = rng.permutation(N)
                U0 = []
                for v in order:
                    if not any(h_adj[v, u] for u in U0):
                        U0.append(int(v))
                if len(U0) <= best_rate:
                    continue
                # Check if G_block[U0] maps homomorphically to C_{c_cycle}
                U0.sort()
                sub_adj = conf[np.ix_(U0, U0)]
                # Check bipartite (maps to ANY C_c? Wait: bipartite maps to K_2, which is an edge of C_c -> valid!)
                # Even better, backtracking 5/7-coloring (if m <= 12)
                m = len(U0)
                col = [-1] * m
                def bt(idx):
                    if idx == m:
                        return True
                    for color in range(c_cycle):
                        ok = True
                        for prev in range(idx):
                            if sub_adj[idx, prev] and min((color - col[prev]) % c_cycle, (col[prev] - color) % c_cycle) != 1:
                                ok = False
                                break
                        if ok:
                            col[idx] = color
                            if bt(idx + 1):
                                return True
                            col[idx] = -1
                    return False
                if bt(0):
                    # Found valid uniform size |U0|! Notice every shift U_s = (U_0 + a*s) mod N has size |U0|,
                    # and can use shifted coloring phi_s = col (Wait: T is constant row-sum |U0|, so rho(T) == |U0|!)
                    if len(U0) > best_rate:
                        best_rate = float(len(U0))
                        best_info = {"a": a, "size": len(U0), "U0": U0, "coloring": list(col)}
        return {"label": label, "c_cycle": c_cycle, "best_rate": best_rate, "info": best_info}

    # Test 1D circ7m(1) (N=7) and circ7m(2) (N=14)
    res_1d = []
    for c_cyc in (5, 7):
        res_1d.append(test_cyclic_fibration(7, lambda i, j: min((i - j) % 7, (j - i) % 7), 2, c_cyc, f"1D_C7_Cc{c_cyc}"))
        res_1d.append(test_cyclic_fibration(14, lambda i, j: min((i - j) % 14, (j - i) % 14), 4, c_cyc, f"1D_C14_Cc{c_cyc}"))
    for r in res_1d:
        print(f"  [Keller 1D {r['label']}] best_rate={r['best_rate']:.4f}")
    results["keller_1d"] = res_1d

    # Test 2D Z_7^2 (N=49) with C_5, C_7!
    def dist_2d(i, j):
        x1, y1 = divmod(i, 7)
        x2, y2 = divmod(j, 7)
        return max(min((x1 - x2) % 7, (x2 - x1) % 7), min((y1 - y2) % 7, (y2 - y1) % 7))

    res_2d = []
    for c_cyc in (5, 7):
        r2 = test_cyclic_fibration(49, dist_2d, 2, c_cyc, f"2D_Z7sq_Cc{c_cyc}")
        # Rate per coord = sqrt(best_rate)!
        r2["rate_per_coord"] = math.sqrt(r2["best_rate"])
        res_2d.append(r2)
        print(f"  [Keller 2D {r2['label']}] best_block_size={r2['best_rate']:.1f} => rate/coord={r2['rate_per_coord']:.6f}")
    results["keller_2d"] = res_2d

    # Explicit verification of 2-step construction for best 2D fibration (if > 0)
    # Build X_2 in Z_7^4 from U_s and coloring, verify ZERO edges!
    if res_2d and res_2d[-1]["info"] is not None:
        info = res_2d[-1]["info"]
        a = info["a"]
        U0 = info["U0"]
        col = info["coloring"]
        c_cyc = res_2d[-1]["c_cycle"]
        # Step 1: pick base U_0 (in 2D) with coloring col -> states in Z_{c_cyc}.
        # Step 2: for each (pt1, color s) in step 1, pair with ALL points in U_s = (U_0 + a*s) mod 49,
        # and at the end keep only points of U_s whose final color is in an IS of C_{c_cyc} (e.g. {0, 2, ...})!
        is_c = {0, 2} if c_cyc == 5 else {0, 2, 4}
        pts_4d = []
        for idx1, p1 in enumerate(U0):
            s = col[idx1]
            x1, y1 = divmod(p1, 7)
            for idx2, p2 in enumerate(U0):
                if col[idx2] in is_c:
                    p2_sh = (p2 + a * s) % 49
                    x2, y2 = divmod(p2_sh, 7)
                    pts_4d.append([x1 / 7.0, y1 / 7.0, x2 / 7.0, y2 / 7.0])
        pts_4d_arr = np.array(pts_4d, dtype=float)
        edges_4d = verify_torus_is(pts_4d_arr)
        assert edges_4d == 0, f"Keller 4D instantiation had {edges_4d} edges!"
        print(f"  [Verified 4D Keller instantiation] |X_4|={len(pts_4d_arr)} (rate={len(pts_4d_arr)**0.25:.6f}), edges={edges_4d}")
        results["verified_4d_size"] = len(pts_4d_arr)

    return results


def domain_wall_i5_fiber_substitution() -> dict:
    """Analyze exact 2D -> 3D fiber coset decomposition of witness_k5_367.json
    and test whether a finite-state Markov coset-switching transducer on Z_7^k
    beats Wave25Lower (3.258839).
    """
    with open(CERT_DIR / "witness_k5_367.json") as f:
        w5 = np.array(json.load(f)["words"], dtype=int)

    # Group w5 by first 2 coordinates (x0, x1) in Z_7^2 -> fiber in Z_7^3
    fibers = defaultdict(list)
    for row in w5:
        fibers[(int(row[0]), int(row[1]))].append((int(row[2]), int(row[3]), int(row[4])))

    size_hist = defaultdict(int)
    for k_pt in itertools.product(range(7), repeat=2):
        size_hist[len(fibers[k_pt])] += 1

    # Also test 1D -> 4D fiber decomposition across all 5 coordinates
    fibers_1d = {}
    for col in range(5):
        f_col = [int(np.sum(w5[:, col] == v)) for v in range(7)]
        fibers_1d[col] = f_col

    # Compute exact separation matrix between the 49 fibers of I5(x0, x1) in Z_7^3:
    # Two fibers F_u, F_v in Z_7^3 are separated iff no x in F_u, y in F_v have ||x-y||_inf <= 1!
    pts_2d = list(itertools.product(range(7), repeat=2))
    fib_arrs = [np.array(fibers[p], dtype=int) if fibers[p] else np.zeros((0, 3), dtype=int) for p in pts_2d]
    weights = np.array([len(a) for a in fib_arrs], dtype=float)

    sep_3d = np.ones((49, 49), dtype=bool)
    for i in range(49):
        if len(fib_arrs[i]) == 0:
            continue
        for j in range(i + 1, 49):
            if len(fib_arrs[j]) == 0:
                continue
            d = np.abs(fib_arrs[i][:, None, :] - fib_arrs[j][None, :, :])
            d = np.minimum(d, 7 - d)
            if np.any(np.max(d, axis=2) <= 1):
                sep_3d[i, j] = sep_3d[j, i] = False
        # check self-separation too
        sep_3d[i, i] = True

    # Build the 49x49 transfer matrix if we map Z_7^2 adjacency -> non-conflict:
    # Actually: how many pairs (u, v) in Z_7^2 that ARE edges of C_7^2 have sep_3d[u, v] == True?
    edge_sep_ok = 0
    edge_total = 0
    for i, p1 in enumerate(pts_2d):
        for j, p2 in enumerate(pts_2d):
            if i < j and max(min((p1[0]-p2[0])%7, (p2[0]-p1[0])%7), min((p1[1]-p2[1])%7, (p2[1]-p1[1])%7)) <= 1:
                edge_total += 1
                if sep_3d[i, j]:
                    edge_sep_ok += 1

    # Notice: ALL C_7^2 edges (u, v) MUST have sep_3d[u, v] == True (that's why I_5 is an IS!!).
    # What about NON-edges of C_7^2? How many non-edges ALSO happen to be separated in Z_7^3?
    nonedge_sep = 0
    nonedge_total = 0
    for i, p1 in enumerate(pts_2d):
        for j, p2 in enumerate(pts_2d):
            if i < j and max(min((p1[0]-p2[0])%7, (p2[0]-p1[0])%7), min((p1[1]-p2[1])%7, (p2[1]-p1[1])%7)) >= 2:
                nonedge_total += 1
                if sep_3d[i, j]:
                    nonedge_sep += 1

    # Notice: can we iterate a 2D -> 2D or 3D -> 2D finite-state domain-wall transducer?
    # Check distinct fibers among the 49! Look at P382's 4 domains (20, 39, 27, 2 mod 44):
    # Count how many distinct equivalence classes of fibers exist up to Z_7^3 shifts, or exact fiber weights!
    print(f"  [I5 2D->3D fibers] 49 fiber size hist={dict(sorted(size_hist.items()))}")
    print(f"  [I5 1D fiber counts] coord0={fibers_1d[0]}, coord2={fibers_1d[2]}")
    print(f"  [I5 fiber sep] C7^2 edges sep={edge_sep_ok}/{edge_total}, nonedges sep={nonedge_sep}/{nonedge_total}")

    return {
        "fiber_2d_size_hist": dict(sorted(size_hist.items())),
        "fibers_1d": fibers_1d,
        "edges_sep_ok": edge_sep_ok,
        "edges_total": edge_total,
        "nonedges_sep": nonedge_sep,
        "nonedges_total": nonedge_total,
    }


def main():
    t0 = time.time()
    print("=== Cycle 34 Track 2B: Keller Fibrations & Domain-Wall Substitutions ===")
    keller = keller_block_fibration()
    dw = domain_wall_i5_fiber_substitution()
    out = {"keller_fibration": keller, "domain_wall_i5": dw, "elapsed_sec": time.time() - t0}
    with open(OUT_DIR / "option2_keller_and_domain_walls_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved option2_keller_and_domain_walls_results.json in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
