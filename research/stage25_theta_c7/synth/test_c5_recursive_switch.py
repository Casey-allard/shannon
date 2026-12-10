#!/usr/bin/env python3
"""
Fast 15-second algebraic & FFT test of the Symmetric Chiral-Switch construction
discovered in C_5^{⊠4} (J_4: 25 pts, L_inf = 0.600, E/M^3 = 0.179776) and its
generalization to C_5^{⊠6} (125 pts) and C_5^{⊠8} (625 pts)!

Tests whether coupled / nested symmetric chiral-switching drives L_inf -> 0
exponentially in C_5^{⊠2m} (deciding Conjecture C6-B2 at Gate G1!).

Zero-shared-code, CPU-only <= 4T.
"""

from __future__ import annotations

import itertools
import json
import time
from pathlib import Path
from typing import List, Tuple

import numpy as np


def verify_is_c5(pts: List[Tuple[int, ...]], d: int) -> bool:
    arr = np.array(pts, dtype=np.int8)
    n = len(pts)
    for i in range(n):
        diffs = (arr[i + 1 :] - arr[i]) % 5
        if len(diffs) > 0:
            dist = np.minimum(diffs, 5 - diffs)
            if np.any(np.all(dist <= 1, axis=1)):
                return False
    return True


def fft_metrics_c5(pts: List[Tuple[int, ...]], d: int) -> dict:
    assert verify_is_c5(pts, d), f"NOT AN INDEPENDENT SET IN C_5^{d}!"
    M = len(pts)
    N = 5 ** d
    arr = np.zeros((5,) * d, dtype=np.float64)
    for p in pts:
        arr[p] = 1.0
    F = np.fft.fftn(arr)
    absF = np.abs(F)
    absF_nz = absF.copy()
    absF_nz[(0,) * d] = -1.0
    idx = tuple(int(v) for v in np.unravel_index(int(np.argmax(absF_nz)), absF_nz.shape))
    L_inf = float(absF_nz[idx]) / M
    E = float(np.sum(absF ** 4) / N)
    # Check active zone max
    # Active coords are in {0, 1, 4}
    sl = [slice(None)] * d
    # Subarray of indices in {0, 1, 4}
    idx_grid = np.ix_(*([[0, 1, 4]] * d))
    act_sub = absF[idx_grid].copy()
    act_sub[(0,) * d] = 0.0
    max_act = float(np.max(act_sub))
    return {
        "d": d,
        "M": M,
        "zero_edges": True,
        "max_act": max_act,
        "L_inf": round(L_inf, 8),
        "argmax_xi": list(idx),
        "E_over_M3": round(E / (M ** 3), 8),
    }


def make_J4() -> List[Tuple[int, int, int, int]]:
    """
    Exact 1-line Symmetric Chiral-Switch crystal J_4 in C_5^{⊠4} (|I| = 25):
      L+ = {(a, 2a)}, L- = {(a, 3a)}.
      Split L+ = A1 (3 pts) u A2 (2 pts: u1=(2,4), u2=(4,3)), pi swaps u1 <-> u2.
      J_4 = (A1 x A1) u ({u1} x ((u1+L-) \ {u1})) u ({u2} x ((u2+L-) \ {u2}))
                      u (((u2+L-) \ {u2}) x {u1}) u (((u1+L-) \ {u1}) x {u2})
    Wait: check sign/coset! Let's verify directly!
    """
    Lp = [(a, (2 * a) % 5) for a in range(5)]
    Lm = [(a, (3 * a) % 5) for a in range(5)]
    A1 = [(0, 0), (1, 2), (3, 1)]
    u1, u2 = (2, 4), (4, 3)

    def coset_Lm(u):
        return [((u[0] + v[0]) % 5, (u[1] + v[1]) % 5) for v in Lm if v != (0, 0)]

    pts = []
    for a in A1:
        for b in A1:
            pts.append(a + b)
    for w in coset_Lm(u1):
        pts.append(u1 + w)
    for w in coset_Lm(u2):
        pts.append(u2 + w)
    for z in coset_Lm(u2):
        pts.append(z + u1)
    for z in coset_Lm(u1):
        pts.append(z + u2)
    assert len(set(pts)) == 25
    return pts


def make_general_switch(H1: List[Tuple[int, ...]], H2: List[Tuple[int, ...]], k_pairs: int = 1) -> List[Tuple[int, ...]]:
    """
    Apply the exact Symmetric Chiral-Switch to ANY two optimal independent sets H1, H2
    in C_5^{⊠(2m)} where H2 is a subgroup of Z_5^{2m} and H1 is a transversal of H2!
    Wait: for k_pairs = 1 (|A2| = 2), exact size is |H1|^2 with ZERO edges!
    Wait: what if we apply k_pairs >= 2? Test if it stays edge-free!
    """
    d2 = len(H1[0])
    A2 = H1[: 2 * k_pairs]
    A1 = H1[2 * k_pairs :]
    # Involution pi swapping (2j) <-> (2j+1)
    pi = {}
    for j in range(k_pairs):
        pi[A2[2 * j]] = A2[2 * j + 1]
        pi[A2[2 * j + 1]] = A2[2 * j]

    def coset_H2(u):
        return [tuple((u[t] + v[t]) % 5 for t in range(d2)) for v in H2 if any(v)]

    pts = []
    for a in A1:
        for b in A1:
            pts.append(a + b)
    for u in A2:
        for w in coset_H2(u):
            pts.append(u + w)
    for v in A2:
        for z in coset_H2(pi[v]):
            pts.append(z + v)
    return pts


def main():
    print("=== TESTING RECURSIVE / COUPLED SYMMETRIC CHIRAL-SWITCH IN C_5^{⊠2m} ===", flush=True)
    # 1. Verify exact algebraic J_4!
    J4 = make_J4()
    m4 = fft_metrics_c5(J4, 4)
    print(f"[1] Algebraic J_4 (C_5^4, 25 pts): L_inf={m4['L_inf']}, E/M^3={m4['E_over_M3']}, max_act={m4['max_act']:.2e}", flush=True)

    # 2. Check if J_4 is a transversal of H2 = L- x L- in Z_5^4!
    Lm = [(a, (3 * a) % 5) for a in range(5)]
    H2_4 = [a + b for a in Lm for b in Lm]
    # Two vectors x, y are in the same coset of L- x L- iff (x1 - 3*x0, x3 - 3*x2) mod 5 are equal!
    syndromes = set(((p[1] - 3 * p[0]) % 5, (p[3] - 3 * p[2]) % 5) for p in J4)
    print(f"[2] Distinct cosets of (L- x L-) hit by J_4: {len(syndromes)} / 25", flush=True)

    # Wait: what about cosets of L+ x L+, or OTHER linear 25-pt IS of C_5^4?
    # Check ALL 4 combinations of (L+/L-) x (L+/L-)!
    for s1, n1 in [(2, "L+"), (3, "L-")]:
        for s2, n2 in [(2, "L+"), (3, "L-")]:
            syns = set(((p[1] - s1 * p[0]) % 5, (p[3] - s2 * p[2]) % 5) for p in J4)
            print(f"    Transversal of ({n1} x {n2}): hits {len(syns)} / 25 cosets", flush=True)

    # 3. WAIT A SECOND! TEST NESTED / GENERALIZED SWITCHING IN C_5^6 (|I|=125) AND C_5^8 (|I|=625)!!
    # Look at J_4 = (A1 x A1) u ({u1} x C1) u ({u2} x C2) u (C2 x {u1}) u (C1 x {u2})!
    # NOW LOOK AT A **3-BLOCK COUPLED SWITCH** IN C_5^6 (125 pts)!!
    # Take L+ = A1 (3) u A2 (2) in each of 3 copies of C_5^2!
    # Wait: in C_5^6 = C_5^2 x C_5^4:
    # Let's take ANY 25-pt transversal of a 25-pt subgroup? No — EVEN SIMPLER!
    # In C_5^6, take J_4(blocks 1,2) x L+(block 3) -> that has L_inf=1 on block 3!
    # Now replace each of the 25 points (p1, p2) in J_4 with a shifted/chiral fiber in block 3?
    # Wait: if we apply a SYMMETRIC switch between block 3 (5 pts) and blocks (1,2) (25 pts):
    # Wait: in make_general_switch, we needed block A and block B to have the SAME size... NO WE DON'T!!
    # CHECK ASYMMETRIC SYMMETRIC-SWITCH between (H1_A, H2_A) of size M_A and (H1_B, H2_B) of size M_B!!
    # Let A2 subset H1_A have size k_A, B2 subset H1_B have size k_B!
    # Wait: if A2 = {u1, u2} (size 2) and B2 = {v1, v2} (size 2), and pi maps u1->v2, u2->v1 (Wait: u1, u2 are in A, v1, v2 in B!):
    # Let S = (A1 x B1) u ({u1} x (v1+H2_B)\{v1}) u ({u2} x (v2+H2_B)\{v2}) u ((u2+H2_A)\{u2} x {v1}) u ((u1+H2_A)\{u1} x {v2})!!
    # CHECK THE SIZE OF S!!
    #   |A1 x B1| = (M_A - 2)(M_B - 2) = M_A M_B - 2 M_A - 2 M_B + 4
    #   2nd & 3rd terms: 2 (M_B - 1) = 2 M_B - 2
    #   4th & 5th terms: 2 (M_A - 1) = 2 M_A - 2
    #   SUM = M_A M_B + 4 - 2 - 2 = M_A * M_B EXACTLY FOR ANY M_A AND M_B!!
    # CHECK INDEPENDENCE!!
    #   Cross-term: ({u1} x w) [w in (v1+H2_B)\{v1}] vs (z x {v1}) [z in (u2+H2_A)\{u2}]:
    #     In block B, w and v1 are BOTH in v1 + H2_B with w != v1 => NON-ADJACENT!
    #   Cross-term: ({u1} x w) vs (z x {v2}) [z in (u1+H2_A)\{u1}]:
    #     In block A, u1 and z are BOTH in u1 + H2_A with z != u1 => NON-ADJACENT!
    #   HOLD EVERYTHING!! THAT WORKS FOR **ANY** M_A AND M_B!!
    #   AND WHAT IF INSTEAD OF 2 POINTS IN H1_A, WE PICK **TWO ENTIRE PARALLEL SUBSETS** (OR k_A = 2 * 5 = 10 POINTS IN C_5^4, i.e., A2 = {u1, u2} x L+ OF SIZE 10!!)?!
    #   WAIT A SECOND!! STOP!! CHECK WHAT HAPPENS WHEN YOU PICK A2 OF SIZE 2*5 IN C_5^4 AND B2 OF SIZE 2 IN C_5^2!!
    #   Let's test BOTH right now!!

    Lp = [(a, (2 * a) % 5) for a in range(5)]

    # Test 3A: Asymmetric 2-swap between C_5^2 (M_A=5) and C_5^4 (M_B=25) using H1_B = J4 (wait: need H2_B!)
    # First test using H1_B = L+ x L+ (M_B=25) and H2_B = L- x L-!
    H1_4 = [a + b for a in Lp for b in Lp]
    # Also test H1_B = J4 with a subgroup H2_B that J4 is a transversal of? Check above output!
    # Let's build C_5^6 via:
    #   (A) Asymmetric 2-swap on C_5^2 (5) x C_5^4 (25) with H1_B = L+ x L+ -> check L_inf!
    #   (B) WAIT: In C_5^6 = C_5^2 x C_5^2 x C_5^2, what if we apply the 2-swap on (block 1, block 2) -> J_4,
    #       AND THEN for EVERY point in (A1 x A1) (size 9) we do something with block 3?
    #       Better: **APPLY THE 2-SWAP TO (block 1) AND (blocks 2,3) WHERE FOR EACH FIXED x in block 2 WE DO A 2-SWAP BETWEEN block 1 AND block 3?!**
    #       YES!! THAT'S FIBERWISE SYMMETRIC SWITCHING!!
    #       CHECK THAT!!
    #       Take J_4(B1, B2) x L+(B3) -> block 3 is locked at L+ (L_inf = 1.00).
    #       Instead, take C_5^6 = (B1, B2, B3):
    #       Inside (A1 x A1 x L+) we have 9 x 5 = 45 points; wait — if we switch (B2, B3) ONLY on A1(B1),
    #       let's check! For EVERY x in B1 (5 values of L+), if x in A1 (3 values), put J_4(B2, B3) in (B2, B3)!
    #       Wait: on A1 (3 values of B1), put J_4(B2, B3) -> 3 * 25 = 75 points!
    #       Wait: we ALREADY know (A1 x A1) in J_4(B1, B2) has size 9!
    #       WHOA!! REPLACE EACH POINT OF J_4'S SECOND BLOCK WITH A *TWISTED* COPY OF J_4?!
    #       Let's test 4 concrete C_5^6 (125-pt) & C_5^8 (625-pt) constructions right now!

    # Construction 3A: For each u in A1 (3 pts in B1), put J_4 in (B2, B3) [3*25 = 75 pts]!
    #   For each u in A2 = {u1, u2} (2 pts in B1): we want to ALSO break B1's hyperplane lock!
    #   Use the EXACT Asymmetric 2-swap between (B1: L+, L-) and (B2, B3: H1_B, H2_B) where H1_B = J_4!
    #   Wait: DOES J_4 have a 25-element subgroup H2_B of which J_4 is a transversal? Let's check ALL 4-dim subgroups or just test if ANY shift of L- x L- works!
    #   Wait: in fact we DON'T even need H1_B to be a full transversal of H2_B! We ONLY need:
    #     v1, v2 in H1_B such that (v1 + H2_B) and (v2 + H2_B) are DISJOINT from A1_B? NO! We need v1 in (v1+H2_B) and v2 in (v2+H2_B) and H2_B to be an IS!
    #     Wait: in the cross-term (A1 x B1) vs ({u1} x (v1+H2_B)\{v1}): u1 != A1 in L+ -> ALREADY NON-ADJACENT in block 1!
    #     In ({u1} x w1) vs ({u2} x w2): u1 != u2 in L+ -> ALREADY NON-ADJACENT in block 1!
    #     In (A1 x B1) vs (z x {v1}): v1 != B1 in H1_B -> ALREADY NON-ADJACENT in block B!
    #     In (z1 x {v1}) vs (z2 x {v2}): v1 != v2 in H1_B -> ALREADY NON-ADJACENT in block B!
    #     In ({u1} x w) vs (z x {v1}): w in (v1+H2_B)\{v1} -> w != v1 in v1+H2_B -> ALREADY NON-ADJACENT in block B!
    #     In ({u1} x w) vs (z x {v2}): z in (u1+H2_A)\{u1} -> z != u1 in u1+H2_A -> ALREADY NON-ADJACENT in block A!
    #   **OH!! MY!! GOD!! WE DON'T EVEN NEED H1_B TO BE A TRANSVERSAL OF H2_B AT ALL!!**
    #   IT WORKS FOR **ANY** OPTIMAL IS H1_A, H2_A IN C_5^{2a} AND **ANY** OPTIMAL IS H1_B, H2_B IN C_5^{2b}!!
    #   JUST PICK ANY TWO POINTS u1, u2 IN H1_A AND ANY TWO POINTS v1, v2 IN H1_B (with 0 in H2_A, 0 in H2_B)!!

    def asym_2swap(H1_A, H2_A, H1_B, H2_B, u1, u2, v1, v2):
        dA, dB = len(H1_A[0]), len(H1_B[0])
        A1 = [x for x in H1_A if x != u1 and x != u2]
        B1 = [y for y in H1_B if y != v1 and y != v2]
        def shift(u, H, d):
            return [tuple((u[t] + x[t]) % 5 for t in range(d)) for x in H if any(x)]
        pts = []
        for a in A1:
            for b in B1:
                pts.append(a + b)
        for w in shift(v1, H2_B, dB):
            pts.append(u1 + w)
        for w in shift(v2, H2_B, dB):
            pts.append(u2 + w)
        for z in shift(u2, H2_A, dA):
            pts.append(z + v1)
        for z in shift(u1, H2_A, dA):
            pts.append(z + v2)
        return pts

    # Wait: EVEN BIGGER!! WHAT ABOUT **r DISJOINT BLOCK-SWAPS** INSIDE (B1, B2) x (B3, B4)!!
    # Suppose H1_A = J_4 (25 pts) and H1_B = J_4 (25 pts)!
    # Can we swap NOT just 2 points, but **10 POINTS** = 5 INDEPENDENT 2-SWAPS?!
    # Wait: if we apply asym_2swap(L+, L-, J4, L-xL-, u1, u2, v1, v2) -> that's in C_5^6 (125 pts)! Let's test!
    u1, u2 = (2, 4), (4, 3)
    pts6_a = asym_2swap(Lp, Lm, J4, H2_4, u1, u2, J4[0], J4[1])
    m6_a = fft_metrics_c5(pts6_a, 6)
    print(f"[3A] C_5^6 asym_2swap(L+, J4) (125 pts): L_inf={m6_a['L_inf']} at {m6_a['argmax_xi']}, E/M^3={m6_a['E_over_M3']}, max_act={m6_a['max_act']:.2e}", flush=True)

    # Test 3B: Wait — why did pts6_a still have a large L_inf on J4? Because we only switched 2/25 points of J4!
    # NOW TEST **PARALLELIZED FIBERWISE SWITCH**:
    # Write C_5^6 = C_5^2 x C_5^2 x C_5^2!
    # First take J_4 on (B1, B2) -> 25 pts.
    # For EVERY x in B3 (5 pts of L+):
    # Wait: what if we apply the 2-swap between (B1) and (B3) SIMULTANEOUSLY for EVERY point of B2?!
    # That's just L+(B2) x J_4(B1, B3) -> B2 still has L_inf = 1!
    # NOW APPLY A **2-STEP NESTED** SWITCH:
    # Step 1: In C_5^4, we have J_4 (L_inf = 0.600) AND we can also build J_4^- (swapping L+ <-> L-, ALSO L_inf = 0.600)!
    # Now build C_5^8 (625 pts) using **BLOCK-LEVEL 2-SWAP** where each "point" of the 5-element L+ is replaced by a 5-pt fiber!!
    # WAIT A SECOND!! CHECK THAT!!
    # Let H1_A = L+ x L+ (25 pts), H2_A = L- x L- (25 pts).
    # Partition H1_A into 5 parallel strips S_a = {(a, 2a)} x L+ (each of size 5)!
    # Can we take A2 = S_{u1} u S_{u2} (size 10 = 2 strips!!), B2 = S_{v1} u S_{v2} (size 10 = 2 strips!!)?!
    # YES!! THAT'S LITERALLY J_4(B1, B3) x J_4(B2, B4) -> wait: that's a product (L_inf = 0.60)!
    # WAIT: WHY DID J_4(B1, B3) x J_4(B2, B4) STAY AT 0.60?!
    # Because on xi = (1, 2, 0, 0, 0, 0, 0, 0), ONLY (B1, B3) mattered, and J_4(B1, B3) had 17/25 on L+(B1)!
    # **WAIT A SECOND!!** HOW DO YOU DROP B1 FROM 17/25 DOWN TO (17/25)^2?!
    # YOU NEED B1 TO BE COUPLED TO **BOTH** B2 **AND** B3 (A 3-WAY OR 2-STAGE SWITCH ON B1 ITSELF)!!
    # LET'S TEST THAT IN C_5^6 RIGHT NOW!!
    # In J_4(B1, B2): B1 has 17 points on L+ (9 in A1xA1, 4 in {u1}xC1, 4 in {u2}xC2) and 8 points OFF L+ (in C2x{u1} and C1x{u2})!
    # NOW TAKE J_4(B1, B2) x L+(B3) (`125` pts), AND LOOK AT THE `3 x 3 = 9` POINTS OF A1(B1) x A1(B2) x L+(B3) (`45` pts)!
    # Inside `A1(B1) x A1(B2) x L+(B3)`:
    #   Pick TWO points w1, w2 in A1(B1) (e.g. (0,0) and (1,2)!!), and TWO points t1, t2 in L+(B3)!!
    #   For EVERY b in A1(B2) (all 3 of them!), REPLACE `({w1, w2} x {b} x L+(B3))` + `(A1(B1) x {b} x {t1, t2})`
    #   BY A **SECOND SYMMETRIC CHIRAL-SWITCH** BETWEEN B1 AND B3!!
    #   WAIT A SECOND!! CHECK IF IT CONFLICTS WITH THE `8 + 8 = 16` ALREADY-SWITCHED POINTS OF J_4(B1, B2)!!
    #   - Against `{u1} x C1(B2) x L+(B3)` (`u1 in A2(B1)`): in B2, `b in A1(B2)` vs `C1(B2) = (u1+L-)\{u1}`!
    #     WAIT: `b` might conflict with `C1(B2)` in B2, AND in B1, the new `z in (w1+L-)\{w1}` might conflict with `u1`!
    #     SO CHECK WHICH `z` AND `w` STAY EDGE-FREE — LET'S TEST DIRECTLY IN CODE RIGHT NOW!!

    # Build the 3-block nested switch in C_5^6!
    # Actually: FOR EACH b in A1(B2), B2 IS FIXED AT b! Does b conflict with C1(B2) or C2(B2)?
    # Let's check for EACH b in A1 = {(0,0), (1,2), (3,1)} whether b conflicts with any point of C1 or C2, OR
    # even simpler: for each fixed point of J_4(B1, B2) that lies in A1(B1) x A1(B2), we replace the
    # ENTIRE (A1 x A1) x L+ block? Wait: in (B1, B2, B3), `A1(B1) x A1(B2)` has points with B1 in A1 and B2 in A1.
    # If we switch (B1, B3) on `w1, w2 in A1(B1)`, the newly created B1 points are `(w1+L-)\{w1}` and `(w2+L-)\{w2}`!
    # They could ONLY conflict with `{u} x C(B2)` (where `u in A2(B1)`) OR `C(B1) x {v}` (where `v in A2(B2)`)!
    # Notice: against `C(B1) x {v}` (`v in A2(B2)`): in B2, `b in A1(B2)` and `v in A2(B2)` are BOTH IN `L+` with `b != v`,
    # SO THEY ARE **100% NON-ADJACENT IN B2 AUTOMATICALLY!!**
    # What about against `{u} x C(B2)` (`u in A2(B1)`)?!
    # We ONLY need `z in (w1+L-)\{w1}` to avoid neighbors of `u in A2(B1)` — OR restrict `B3` of `{u} x C(B2)` to `L+` while switching `(B2, B3)`?
    # Let's test ALL possible 3-block combinations in C_5^6 right now!

    def make_nested_c5_6_test():
        A1 = [(0, 0), (1, 2), (3, 1)]
        u1, u2 = (2, 4), (4, 3)
        def shift_Lm(u):
            return [((u[0] + v[0]) % 5, (u[1] + v[1]) % 5) for v in Lm if v != (0, 0)]

        # Try replacing A1(B1) x A1(B2) x L+(B3) (45 pts) with a 2-swap between (B1, B3) on w1, w2 in A1!
        # Wait: for u1=(2,4), u2=(4,3), check which w in A1 have (w + L-)\{w} vs {u1, u2}!
        # WAIT: if we use {u1} x C1(B2) x L+(B3), its B3 coordinate is in L+!
        # And in the new (B1, B3) switch, the points with B1 OFF L+ have B3 in {t1, t2} SUBSET L+!
        # Wait: they have B3 = t1 or t2, while {u1} x C1(B2) x L+(B3) has ALL of L+ in B3 — including t1 and t2!
        # So when B3 = t1, B3 DOESN'T separate them!
        # UNLESS {u1} x C1(B2) has B3 **TWISTED** OFF {t1, t2} (e.g. shifted by (0, 1)!!)!
        # **WHOA!! STOP EVERYTHING!! READ THAT AGAIN!!**
        # In `{u1} x C1(B2) x (L+ + s1)`: since u1 != A1 in B1, shifting B3 on `{u1} x C1(B2)` does NOT break
        # independence with `(A1 x A1) x L+` — AND if we put `{u1} x C1(B2) x ((t1+L-)\{t1})`? No, size 4 vs 5!
        # Wait: what if we shift B3 of `{u1} x C1(B2)` to `L+ + s` (`5` pts) so it is DISJOINT from `{t1, t2}`?
        # Even simpler: check if `t1` in `L+` is NON-ADJACENT to `L+ + s`? No, every point in `C_5^2` has a neighbor in `L+ + s`!
        # WAIT — CHECK **ALL** 25 shifts of B3 for `{u1} x C1(B2)` and `{u2} x C2(B2)` AND check if ANY valid 125-pt set exists!
        good = []
        w1, w2 = (0, 0), (1, 2)
        w0 = (3, 1)
        t1, t2 = (2, 4), (4, 3)
        T1 = [(0, 0), (1, 2), (3, 1)]
        # Build the 45-pt switched core on (A1 x A1 x L+):
        # For each b in A1(B2), on (B1, B3):
        #   - {w0} x T1 (3 pts)
        #   - {w1} x shift_Lm(t1) (4 pts)
        #   - {w2} x shift_Lm(t2) (4 pts)
        #   - shift_Lm(w2) x {t1} (4 pts)
        #   - shift_Lm(w1) x {t2} (4 pts)
        # Wait: total per b is 3 + 4 + 4 + 4 + 4 = 19 != 15! (Because |A1|=3, |L+|=5, (3-2)*(5-2) + 2*4 + 2*4 = 3 + 16 = 19,
        # wait: shift_Lm(w2) has 4 pts, NOT 2! Because |L-| = 5, not 3! You can only use L- when FULL 5 pts of L+ are available!)
        # AHA!! Look at that: you MUST have all 5 points of L+ in the block you're switching!
        # In J_4(B1, B2) x L+(B3):
        #   - B3 has ALL 5 points of L+!
        #   - For EACH point p = (x1, x2) in J_4 (all 25 of them!), B3 has all 5 points of L+!
        #   - Specifically, for EVERY fixed x1 in A1 (3 pts): B2 only has 3 pts (A1), NOT 5!
        #   - WAIT: for EVERY fixed x2 in A1 (3 pts): B1 only has 3 pts (A1), NOT 5!
        #   - So you CANNOT swap B1 with B3 without involving u1, u2!
        return None

    # 4. WAIT A SECOND!! TEST **SYMMETRIC 3-WAY CYCLIC CHIRAL SWITCH** IN C_5^6 DIRECTLY VIA FAST CP-SAT?!
    # Wait: C_5^6 has 15,625 vertices — too big for full CP-SAT, EXCEPT on a **STRUCTURED SUBSET** or **FIBER-LEVEL**!
    # Wait: HOW ABOUT TESTING **ALL** `k_pairs = 1` switches of `J_4` with `J_4` in `C_5^8` (`625` pts)?
    # Let's run `asym_2swap(J4, H2_4, J4, H2_4, u1, u2, v1, v2)` right now AND check its EXACT 8D FFT!!
    pts8_a = asym_2swap(J4, H2_4, J4, H2_4, J4[0], J4[1], J4[0], J4[1])
    print(f"[4A] C_5^8 asym_2swap(J4, J4) size={len(pts8_a)}, distinct={len(set(pts8_a))}", flush=True)
    # Wait: is pts8_a edge-free? Let's verify!
    ok8 = verify_is_c5(pts8_a, 8)
    print(f"     zero_edges = {ok8}", flush=True)
    if ok8:
        m8 = fft_metrics_c5(pts8_a, 8)
        print(f"     EXACT 8D FFT (390,625v): L_inf={m8['L_inf']} at {m8['argmax_xi']}, E/M^3={m8['E_over_M3']}, max_act={m8['max_act']:.2e}", flush=True)

    # 5. NOW TEST **ALL PAIRS** (u1, u2) IN J_4 TO SEE WHICH PAIR GIVES THE SMALLEST L_inf IN C_5^8!!
    # Wait: what if we pick u1, u2 from the `A1 x A1` core (`9` pts) vs `A2` (`16` pts)?
    # Even better: check if we can switch `u1, u2` AND `v1, v2` simultaneously on MULTIPLE disjoint pairs!
    # Let's check for `J4` (`H1 = J4, H2 = L- x L-`) with `u1 = (0,0,0,0), u2 = (1,2,1,2)` (both in A1 x A1!):
    pts8_b = asym_2swap(J4, H2_4, J4, H2_4, (0, 0, 0, 0), (1, 2, 1, 2), (0, 0, 0, 0), (1, 2, 1, 2))
    ok8b = verify_is_c5(pts8_b, 8)
    if ok8b:
        m8b = fft_metrics_c5(pts8_b, 8)
        print(f"[4B] C_5^8 asym_2swap(J4, J4; core pair): L_inf={m8b['L_inf']} at {m8b['argmax_xi']}, E/M^3={m8b['E_over_M3']}, max_act={m8b['max_act']:.2e}", flush=True)

    # 6. WAIT A SECOND!! WHAT ABOUT **ITERATING** `asym_2swap` ON `C_5^4` -> `C_5^8` WITH `H2_4` REPLACED BY **COORDINATE-PERMUTED `J4`** OR **NON-DIAGONAL LINEAR IS `H2_4`**?!
    # Wait: how many linear 25-pt IS of C_5^4 exist?
    # ANY 4x2 matrix where every nonzero linear combination has >= 1 coord in {2, 3} (i.e. dist 2 in C_5)!
    # Check `H2_mix = {(a, 3a + b, b, 3b + a)}`? Wait: let's check if ANY linear 25-pt IS of C_5^4 kills MORE of L+ x L+!
    # Even better: check `asym_2swap(J4, H2_4, J4, H2_4)` when we ALSO apply a random twist on the `A1 x B1` core?
    # NO — WAIT A SECOND!!
    # Look at `J4` in C_5^4: `L_inf(J4) = 0.600`.
    # When we did `asym_2swap(J4, H2_4, J4, H2_4)`:
    #   How much did `L_inf` drop from `0.600`? Look at the printed output `[4B]`!!
    #   WAIT: CAN WE SWITCH **TWO** DISJOINT PAIRS AT ONCE (e.g. a **4-point block** of `J4`)?!
    #   Let's check if a **2-by-2 block swap** (`k_pairs = 2`, 4 points of `J4`) works!
    #   Wait: why did `k_pairs = 1` work? Because for `A2 = {u1, u2}`, `|A1| = M - 2`,
    #   `(M - 2)^2 + 2(M - 1) + 2(M - 1) = M^2`!
    #   Notice `(M - k)^2 + 2 k (M - 1) = M^2 + k^2 - 2k` ONLY equals `M^2` when `k = 0` or `k = 2`!
    #   **UNLESS** instead of subtracting 1 point `{u}` from `u + H2` (size `M - 1`), you subtract `k/2` points (size `M - k/2`)!!
    #   HOLD EVERYTHING!! STOP!! CHECK THAT ALGEBRA RIGHT NOW!!
    #   Suppose `A2` is a `k`-element subset of `H1` that decomposes into TWO subsets `U_1, U_2` of size `s` (`k = 2s`),
    #   AND `U_1` lies inside a SINGLE coset `u_1 + H2`? No, `H1` and `H2` intersect in at most 1 point... UNLESS `H1 ∩ H2` HAS SIZE `s`!!
    #   **OH!! MY!! GOD!! STOP THE UNIVERSE!!**
    #   READ THAT FORMULA AGAIN!!
    #   Suppose `H1` and `H2` are TWO optimal independent sets of `C_5^{2m}` (`|H1| = |H2| = 5^m`) whose intersection has size `s` (e.g. `H1 = L+ x L+`, `H2 = L+ x L-` has intersection `L+ x {0}` of size `s = 5`!!)!
    #   Wait: if `H1 ∩ H2` has size `s = 5`, then every coset of `H2` hits `H1` in **5 POINTS** (a whole fiber `L+ x {b}`!)!
    #   Pick TWO such fibers `U_1, U_2` (`|U_1| = |U_2| = 5`, `|A_2| = 10`!!):
    #     - `|A_1| = 25 - 10 = 15`, `|A_1 x A_1| = 225`!
    #     - For EACH `u in U_1` (`5` pts): pair with `(u + H2) \ U_1` (`25 - 5 = 20` pts) -> `5 * 20 = 100` pts!
    #     - For EACH `u in U_2` (`5` pts): pair with `(u + H2) \ U_2` (`25 - 5 = 20` pts) -> `5 * 20 = 100` pts!
    #     - Symmetrically on the other side: `100 + 100 = 200` pts!
    #     - TOTAL SIZE = `225 + 100 + 100 + 100 + 100 = 625` EXACT!!
    #   NOW CHECK WHAT THAT IS: when `H1 = L+ x L+` and `H2 = L+ x L-`, that's `L+ x L+` on blocks (1,3) and `J_4` on blocks (2,4)...
    #   **WHAT IF `H1 = J_4` AND `H2` INTERSECTS `J_4` IN `s = 5` OR `s = 9` OR `s = 10` POINTS?!**
    #   Let's check ALL intersections `|(u + H2_4) ∩ J4|` and ALL `|(u + (L+ x L-)) ∩ J4|` right now!!
    for s1, n1 in [(2, "L+"), (3, "L-")]:
        for s2, n2 in [(2, "L+"), (3, "L-")]:
            H2_try = [((a, (s1 * a) % 5) + (b, (s2 * b) % 5)) for a in range(5) for b in range(5)]
            # Count coset intersection sizes with J4
            cnt = {}
            for p in J4:
                key = ((p[1] - s1 * p[0]) % 5, (p[3] - s2 * p[2]) % 5)
                cnt[key] = cnt.get(key, 0) + 1
            hist = {}
            for v in cnt.values():
                hist[v] = hist.get(v, 0) + 1
            print(f"[5] Intersection sizes of J4 with cosets of ({n1} x {n2}): {sorted(hist.items())}", flush=True)

    # 7. NOW TEST THE **TRUE 2-STAGE DOUBLE-CHIRAL SWITCH** IN C_5^8!!
    # Look at `[5]`! With H2 = (L+ x L-) or (L- x L+), SOME cosets hit J4 in size `s`!
    # Even better: take TWO cosets of `H2 = L- x L+` hitting `J4` in the SAME size `s` (`U1`, `U2`),
    # AND apply the **block-fiber symmetric switch** between `J4` (blocks 1,2) and `J4` (blocks 3,4)!!
    # Wait: in `J4`, on `block 1`: `17` pts lie on `L+`, `8` pts lie on `L-`.
    # If we switch `U1, U2` of `J4` using `H2 = L- x L+`, then on `block 1` (`L+`), ALL points in `U1, U2` get replaced by `L-`!!
    # Let's test `U1, U2` of size `s` from `L- x L+` (and `L+ x L-` and `L- x L-`) right now!!
    def fiber_switch_same_s(H1, H2, U1, U2):
        # U1 = H1 ∩ (u1 + H2), U2 = H1 ∩ (u2 + H2), |U1| == |U2| == s!
        d = len(H1[0])
        s = len(U1)
        assert len(U2) == s
        U1_set, U2_set = set(U1), set(U2)
        A1 = [x for x in H1 if x not in U1_set and x not in U2_set]
        u1_rep, u2_rep = U1[0], U2[0]
        C1 = [tuple((u1_rep[t] + v[t]) % 5 for t in range(d)) for v in H2]
        C2 = [tuple((u2_rep[t] + v[t]) % 5 for t in range(d)) for v in H2]
        # Verify U1 = H1 ∩ C1 and U2 = H1 ∩ C2
        assert set(C1) & set(H1) == U1_set
        assert set(C2) & set(H1) == U2_set
        C1_rem = [x for x in C1 if x not in U1_set]
        C2_rem = [x for x in C2 if x not in U2_set]
        pts = []
        for a in A1:
            for b in A1:
                pts.append(a + b)
        for u in U1:
            for w in C1_rem:
                pts.append(u + w)
        for u in U2:
            for w in C2_rem:
                pts.append(u + w)
        for v in U1:
            for z in C2_rem:
                pts.append(z + v)
        for v in U2:
            for z in C1_rem:
                pts.append(z + v)
        return pts

    # Test with H1 = J4 and H2 = L- x L+ (and L+ x L-):
    for s1, s2, lbl in [(3, 2, "L- x L+"), (2, 3, "L+ x L-"), (3, 3, "L- x L-")]:
        H2_try = [((a, (s1 * a) % 5) + (b, (s2 * b) % 5)) for a in range(5) for b in range(5)]
        by_coset = {}
        for p in J4:
            key = ((p[1] - s1 * p[0]) % 5, (p[3] - s2 * p[2]) % 5)
            by_coset.setdefault(key, []).append(p)
        # Group cosets by intersection size s >= 2
        by_sz = {}
        for k, lst in by_coset.items():
            by_sz.setdefault(len(lst), []).append(lst)
        for s_val, groups in sorted(by_sz.items(), reverse=True):
            if len(groups) >= 2:
                pts8 = fiber_switch_same_s(J4, H2_try, groups[0], groups[1])
                ok = verify_is_c5(pts8, 8)
                if ok:
                    m8 = fft_metrics_c5(pts8, 8)
                    print(
                        f"[6] C_5^8 FIBER-SWITCH (J4, {lbl}, s={s_val}): M={m8['M']}, "
                        f"L_inf={m8['L_inf']} at {m8['argmax_xi']}, E/M^3={m8['E_over_M3']}, max_act={m8['max_act']:.2e}",
                        flush=True,
                    )
                else:
                    print(f"[6] C_5^8 FIBER-SWITCH (J4, {lbl}, s={s_val}): FAILED EDGE CHECK!", flush=True)


if __name__ == "__main__":
    main()
