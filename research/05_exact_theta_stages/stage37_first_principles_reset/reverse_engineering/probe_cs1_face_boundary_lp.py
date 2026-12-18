#!/usr/bin/env python3
r"""
Clean-Slate Probe CS-1: Exact Face-Boundary / 1D-Line Parity Cut-Augmented Delsarte LP
on C_5^{⊠d} (Gate G1) and C_7^{⊠d} (d = 1..4).

First-principles derivation:
For ANY independent set I subset C_p^{⊠n} (p odd), let S = 1_I * 1_{0,1}^n be the cube-smeared
occupied set. On EVERY 1D coordinate line L = {x + t e_j : t in Z_p}, S intersect L is a disjoint
union of m <= (p-1)/2 pairs {t, t+1}, so |S intersect L| in {0, 2, ..., p-1} (never p, never odd).
Hence every nonempty line has >= 2 boundary edges between S and V = 1 - S, giving:
    |partial_j S| >= (2 / (p-1)) |S|
In terms of the autocorrelation Y(x) = (1_I * 1_{-I})(x) / |I| (with Y(0)=1, Y(x)=0 on {-1,0,1}^n \ {0}):
    sum_{x: |x_j|=2, |x_{-j}|<=1} 2^{#{k != j: x_k = 0}} Y(x) <= ((p-3)/(p-1)) * 2^n.
More generally, on any 2D plane Z_p^2, the max number of disjoint 2x2 cubes is alpha(C_p^2)
(5 for C_5, 10 for C_7), and we can also test higher-order k-slice touching bounds!

This script solves the exact D_p wr S_n orbit-reduced LP:
  max  sum_{x} Y(x)
  s.t. Y(0) = 1
       Y(x) = 0 on {-1, 0, 1}^n \ {0}
       Y(x) >= 0 for all x
       Y_hat(xi) >= 0 for all xi
       + Face-Boundary Cut(s) (1D line parity, plus optional 2D-plane boundary cut)
"""
import json
import math
import time
import itertools
from collections import defaultdict
import numpy as np
from scipy.optimize import linprog

def build_orbits(p, n):
    """Build D_p wr S_n orbits on Z_p^n.
    An orbit is uniquely indexed by the sorted tuple of min(x_j, p - x_j) in {0, ..., (p-1)//2}.
    """
    half = (p - 1) // 2
    # Generate all sorted tuples of length n from 0..half
    orbits = list(itertools.combinations_with_replacement(range(half + 1), n))
    orb_to_idx = {o: i for i, o in enumerate(orbits)}
    # Compute orbit sizes
    fact_n = math.factorial(n)
    sizes = []
    for o in orbits:
        # count multiplicities of each value v in 0..half
        counts = defaultdict(int)
        for v in o:
            counts[v] += 1
        denom = 1
        for c in counts.values():
            denom *= math.factorial(c)
        n_perms = fact_n // denom
        n_nonzero = sum(1 for v in o if v > 0)
        sizes.append(n_perms * (2 ** n_nonzero))
    assert sum(sizes) == p ** n, f"Orbit sum mismatch: {sum(sizes)} vs {p**n}"
    return orbits, sizes, orb_to_idx

def compute_char_table(p, n, orbits, sizes):
    """Compute orbit-averaged character matrix C[xi_idx, x_idx] = sum_{x in orb(x_idx)} cos(2pi xi.x / p)
    Actually, for real symmetric Y invariant under D_p wr S_n:
      Y_hat(xi) = sum_{x_orb} Y(x_orb) * [sum_{x in x_orb} exp(-2pi i xi.x / p)]
    Because x_orb is invariant under sign flips and permutations,
      K[xi_orb, x_orb] = sum_{x in x_orb} prod_j cos(2pi xi_j x_j / p)  [wait: summed over all x in x_orb!]
    Wait: let's compute K[xi_orb, x_orb] cleanly by averaging over sign flips and permutations of x_orb!
    For a fixed representative xi = (xi_1, ..., xi_n), and an x_orb with representative x:
      sum_{g in B_n} exp(2pi i xi . (g x) / p) = sum_{perm pi} prod_{j=1}^n (e^{2pi i xi_j x_{pi(j)}/p} + e^{-2pi i xi_j x_{pi(j)}/p}) / 2^{#{k: x_k=0}} ...
    Even simpler and 100% exact for n <= 4:
      Just compute the 1D cosine matrix M[a, b] = 2*cos(2pi a b / p) if b > 0 else 1.0,
      Wait: for each distinct assignment of x_orb to coordinates (i.e. distinct permutations of the multiset x_orb),
      each nonzero coordinate b > 0 can take +b or -b independently, giving factor 2*cos(2pi a b / p),
      and each zero coordinate b = 0 gives factor 1!
      Let's verify this!
      sum_{x in orb(x_orb)} cos(2pi xi.x / p)
      = sum_{distinct permutations (b_1,...,b_n) of x_orb} prod_{j=1}^n (2*cos(2pi xi_j b_j / p) if b_j > 0 else 1).
    Let's double check on n=1, p=7:
      x_orb = (0,): 1 perm, prod = 1.
      x_orb = (1,): 1 perm, prod = 2*cos(2pi xi / 7). Matches e^{i theta} + e^{-i theta}!
    """
    half = (p - 1) // 2
    cos1d = np.zeros((half + 1, half + 1), dtype=np.float64)
    for a in range(half + 1):
        for b in range(half + 1):
            if b == 0:
                cos1d[a, b] = 1.0
            else:
                cos1d[a, b] = 2.0 * math.cos(2.0 * math.pi * a * b / p)
    m = len(orbits)
    K = np.zeros((m, m), dtype=np.float64)
    # Precompute unique permutations of each orbit
    for j, x_orb in enumerate(orbits):
        uniq_perms = set(itertools.permutations(x_orb))
        for i, xi_orb in enumerate(orbits):
            val = 0.0
            for perm in uniq_perms:
                prod = 1.0
                for a, b in zip(xi_orb, perm):
                    prod *= cos1d[a, b]
                val += prod
            K[i, j] = val
    return K

def solve_delsarte_with_cuts(p, n):
    t0 = time.time()
    orbits, sizes, orb_to_idx = build_orbits(p, n)
    K = compute_char_table(p, n, orbits, sizes)
    m = len(orbits)

    # Identify allowed vs forbidden orbits
    # Forbidden: max(o) <= 1 and o != (0,...,0)
    idx_zero = orb_to_idx[(0,) * n]
    forb_indices = [i for i, o in enumerate(orbits) if max(o) <= 1 and i != idx_zero]
    allow_indices = [i for i, o in enumerate(orbits) if max(o) >= 2]

    # Variables: Y[i] for i in allow_indices (Y[0] = 1 fixed, Y[forb] = 0 fixed)
    # Objective: maximize 1 + sum_{i in allow} sizes[i] * Y[i]
    n_var = len(allow_indices)
    c = np.array([-float(sizes[i]) for i in allow_indices], dtype=np.float64)

    # PSD Fourier constraints: K[:, allow] @ y >= -K[:, 0]
    # i.e. -K[:, allow] @ y <= K[:, 0]
    A_ub_base = -K[:, allow_indices]
    b_ub_base = K[:, idx_zero].copy()

    # 1) Standard Schrijver theta' LP
    res_base = linprog(c, A_ub=A_ub_base, b_ub=b_ub_base, bounds=(0, None), method='highs')
    assert res_base.success, f"Base LP failed: {res_base.message}"
    theta_base = 1.0 - res_base.fun
    y_base = res_base.x

    # 2) Compute the 1D-line Face-Boundary Cut vector!
    # Wait: let's check the EXACT coefficient of orbit i in:
    #   T_1D = (1/n) sum_{j=1}^n sum_{x: |x_j|=2, |x_{-j}|<=1} 2^{#{k!=j: x_k=0}} Y(x)
    # By symmetry over j=1..n, each x in orbit o appears in T_1D if and only if
    #   o has EXACTLY ONE coordinate equal to 2, and ALL OTHER n-1 coordinates in {0, 1}!
    # Wait: let's verify!
    # For a fixed x with exactly one coord = +-2, z coords = 0, and (n-1-z) coords = +-1:
    #   It contributes to exactly ONE direction j (the coord where |x_j| = 2) with weight 2^z.
    #   Summing over all x in orbit o and averaging over n directions j:
    #   coeff(o) = (sizes[o] / n) * 2^z!
    # Let's double check via exact formula for |partial_j S| = (1/p^n) sum_xi (2 - 2 cos(2pi xi_j / p)) |1_B_hat(xi)|^2 |1_I_hat(xi)|^2:
    #   In vertex space: sum_{x in Z_p^n} f_j(x) Y(x) where f_j(x) = (2 delta_0 - delta_2 - delta_{-2})(x_j) * prod_{k!=j} (2 delta_0 + delta_1 + delta_{-1})(x_k).
    #   At x = 0: f_j(0) = 2 * 2^{n-1} = 2^n.
    #   On allowed x: f_j(x) is nonzero ONLY when |x_j| = 2 and |x_k| <= 1 for all k != j!
    #   Wait: is f_j(x) nonzero on ANY forbidden x != 0? NO! Because Y(x) = 0 on {-1,0,1}^n \ {0}!
    #   So: |partial_j S| / |I| = 2^n - sum_{x: |x_j|=2, |x_{-j}|<=1} 2^{#{k!=j: x_k=0}} Y(x) >= (2 / (p-1)) * 2^n!
    #   Rearranging:
    #     sum_{x: |x_j|=2, |x_{-j}|<=1} 2^{#{k!=j: x_k=0}} Y(x) <= (1 - 2/(p-1)) * 2^n = ((p-3)/(p-1)) * 2^n!
    #   Check p=5, n=1: Y(2) + Y(-2) = 2*Y_orb(2) <= (2/4)*2 = 1. YES!
    #   Check p=7, n=1: Y(2) + Y(-2) = 2*Y_orb(2) <= (4/6)*2 = 4/3. YES!
    #   Check p=5, n=2, I = {t(1,2)}: nonzero shifts in I are (1,2), (2,-1), (-2,1), (-1,-2) (4 shifts, orbit (1,2) has size 8, Y(1,2) = 4/8 = 0.5).
    #     Wait: orbit (1,2) has z=0 zeros, size=8. coeff = (8/2) * 2^0 = 4. 4 * 0.5 = 2.0 <= (2/4) * 4 = 2.0! EXACT!
    cut_1d = np.zeros(n_var, dtype=np.float64)
    for idx_v, orb_i in enumerate(allow_indices):
        o = orbits[orb_i]
        c2 = sum(1 for v in o if v == 2)
        c_gt2 = sum(1 for v in o if v > 2)
        if c2 == 1 and c_gt2 == 0:
            z = sum(1 for v in o if v == 0)
            cut_1d[idx_v] = (sizes[orb_i] / float(n)) * (2 ** z)
    rhs_1d = ((p - 3.0) / (p - 1.0)) * (2 ** n)

    val_1d_at_base = float(cut_1d @ y_base)
    # Check what Y_1^{tensor n} gives!
    theta_1 = (p * math.cos(math.pi / p)) / (1.0 + math.cos(math.pi / p))
    y1_vals = [1.0]
    for d_val in range(1, (p - 1) // 2 + 1):
        # Y_1(d) = (1/p) * (theta_1 + (p - theta_1) * cos(2pi * ((p-1)//2) * d / p))
        h = (p - 1) // 2
        yv = (theta_1 + (p - theta_1) * math.cos(2.0 * math.pi * h * d_val / p)) / p
        y1_vals.append(yv)
    y_tensor = np.array([math.prod(y1_vals[v] for v in orbits[i]) for i in allow_indices])
    val_1d_at_tensor = float(cut_1d @ y_tensor)

    # Solve with 1D face-boundary cut
    A_ub_1d = np.vstack([A_ub_base, cut_1d[None, :]])
    b_ub_1d = np.append(b_ub_base, rhs_1d)
    res_1d = linprog(c, A_ub=A_ub_1d, b_ub=b_ub_1d, bounds=(0, None), method='highs')
    assert res_1d.success, f"1D-cut LP failed: {res_1d.message}"
    theta_1d = 1.0 - res_1d.fun
    y_1d = res_1d.x

    # Also test: what if we add the EXACT 1D-line 2-step overlap / distance-3 cut?
    # Wait: on a 1D line of length 7, can we bound Y(3) + Y(-3) too?!
    # On Z_7: any 3 disjoint {t, t+1} pairs on Z_7 MUST have spacings (2, 2, 3)!
    # Let's check for m = 1, 2, 3 pairs in C_7 (n=1):
    #   m=1: 0 pairs at dist 2, 0 at dist 3.
    #   m=2: pairs at dist 2 (0 or 1), dist 3 (1 or 0). Sum: n_2 + n_3 = 1 -> Y(2)+Y(-2)+Y(3)+Y(-3) = 1.
    #   m=3: spacings (2,2,3) -> 2 pairs at dist 2, 1 pair at dist 3!
    #        Wait: total ordered pairs at dist 2 is 4, divided by 3 = 4/3!
    #        Total ordered pairs at dist 3 is 2, divided by 3 = 2/3!
    #   Wait: on ANY line L in Z_7^n, the pairs of cubes touching L satisfy:
    #     For m=0: (d2, d3) = (0, 0), occupied = 0
    #     For m=1: (d2, d3) = (0, 0), occupied = 2
    #     For m=2: (d2, d3) in {(2, 0), (0, 2)}, occupied = 4  (ordered pairs!)
    #     For m=3: (d2, d3) = (4, 2), occupied = 6!
    #   CHECK LINEAR INEQUALITIES VALID FOR ALL (d2, d3) / (2m) for m in {1, 2, 3}:
    #     m=1: (0, 0)
    #     m=2: (1/2, 0) or (0, 1/2) -> wait: per cube (dividing by m): (1, 0) or (0, 1)
    #     m=3: per cube (dividing by m): (4/3, 2/3)
    #   So the convex hull of {(0,0), (1,0), (0,1), (4/3, 2/3)} in (d2/m, d3/m) space has FACETS:
    #     1) d2/m <= 4/3  (our 1D face-boundary cut!)
    #     2) d3/m <= 1    (at m=2, d3/m=1; at m=3, d3/m=2/3)
    #     3) (d2 + d3)/m <= 2  (exact! Because each cube has at most 2 other cubes on the same 1D line!)
    #     4) WAIT: check the facet connecting (0, 1) and (4/3, 2/3)!
    #        Slope: (2/3 - 1) / (4/3 - 0) = (-1/3) / (4/3) = -1/4!
    #        Inequality: (1/4) (d2/m) + (d3/m) <= 1  =>  d2 + 4 d3 <= 4 m!!
    #        Check at (0,0): 0 <= 4. At (1,0): 1 <= 4. At (0,1): 4 <= 4. At (4/3, 2/3): 4/3 + 8/3 = 12/3 = 4 <= 4!!
    #   WHOA!! THAT'S A BRAND-NEW EXACT 1D-LINE FACET FOR C_7^{⊠n}!!
    #   Let's check its weighted version across all lines in Z_7^n!
    #   For each line L = (x_{-j}, *), each cube y in I covering x_{-j} has multiplicity 2^{n-1} across all x_{-j} in y_{-j}+{0,1}^{n-1}.
    #   Each ordered pair (y, y') BOTH covering x_{-j} has |y_k - y'_k| <= 1 for all k != j, so the number of x_{-j} they BOTH cover is 2^{#{k!=j: y_k=y'_k}}!
    #   Summing the line inequality  a * d2(L) + b * d3(L) <= c * m(L)  over ALL lines L gives:
    #     a * sum_{|x_j|=2, |x_{-j}|<=1} 2^z Y(x) + b * sum_{|x_j|=3, |x_{-j}|<=1} 2^z Y(x) <= c * 2^{n-1}!
    #   WAIT A SECOND! Check factor of 2 on RHS!
    #   For a single cube y, it appears in 2^{n-1} lines L (one for each x_{-j} in y_{-j} + {0,1}^{n-1}), contributing 1 to m(L) in each!
    #   Wait: in my 1D face-boundary cut above, check factor of 2!!
    #   At n=1, 2^{n-1} = 1! And d2(L) = 4, m(L) = 3 => d2(L) <= (4/3) m(L), so sum_{|x_1|=2} Y(x) <= (4/3) * 1 = 4/3!!
    #   WAIT A SECOND!! Look at rhs_1d above: ((7-3)/(7-1)) * 2^n = (4/6) * 2^n = (4/3) * 2^{n-1}!!
    #   YES!! (2/3) * 2^n = (4/3) * 2^{n-1}!! EXACT MATCH!
    #   And for (d2 + d3) <= 2 m(L): sum_{|x_j| in {2,3}, |x_{-j}|<=1} 2^z Y(x) <= 2 * 2^{n-1} = 2^n!
    #   And for d2 + 4 d3 <= 4 m(L): sum_{|x_j|=2} 2^z Y(x) + 4 sum_{|x_j|=3} 2^z Y(x) <= 4 * 2^{n-1} = 2^{n+1}!
    #   WAIT: check n=1 (C_7, alpha=3):
    #     d2 + d3 = sum_{x in {+-2, +-3}} Y(x) = (sum_x Y(x)) - 1 <= 2 => sum_x Y(x) <= 3 = alpha(C_7)!!
    #   OH!! On n=1, d2 + d3 <= 2 ALREADY PINCHES C_7 TO EXACT 3!!
    #   WHAT ABOUT n=2, 3, 4 FOR ALL THREE 1D-LINE FACETS (d2 <= 4/3, d2+d3 <= 2, d2+4d3 <= 4)?!
    #   LET'S TEST ALL THREE RIGHT NOW!!

    extra_cuts = {}
    if p == 7:
        cut_d3 = np.zeros(n_var, dtype=np.float64)
        for idx_v, orb_i in enumerate(allow_indices):
            o = orbits[orb_i]
            c3 = sum(1 for v in o if v == 3)
            c2 = sum(1 for v in o if v == 2)
            if c3 == 1 and c2 == 0:
                z = sum(1 for v in o if v == 0)
                cut_d3[idx_v] = (sizes[orb_i] / float(n)) * (2 ** z)
        # All 1D line facets of conv{(0,0), (1,0), (0,1), (4/3, 2/3)}:
        # 1) d2 <= (4/3) * 2^{n-1}
        # 2) d2 + d3 <= 2 * 2^{n-1}
        # 3) d2 + 4*d3 <= 4 * 2^{n-1}
        A_ub_all1d = np.vstack([
            A_ub_base,
            cut_1d[None, :],
            (cut_1d + cut_d3)[None, :],
            (cut_1d + 4.0 * cut_d3)[None, :]
        ])
        b_ub_all1d = np.concatenate([
            b_ub_base,
            [(4.0 / 3.0) * (2 ** (n - 1)), 2.0 * (2 ** (n - 1)), 4.0 * (2 ** (n - 1))]
        ])
        res_all1d = linprog(c, A_ub=A_ub_all1d, b_ub=b_ub_all1d, bounds=(0, None), method='highs')
        assert res_all1d.success
        theta_all1d = 1.0 - res_all1d.fun
        extra_cuts["all_1d_facets_val"] = theta_all1d
        extra_cuts["all_1d_facets_root"] = theta_all1d ** (1.0 / n)
        extra_cuts["d2_plus_d3_at_base"] = float((cut_1d + cut_d3) @ y_base)
        extra_cuts["d2_plus_d3_at_tensor"] = float((cut_1d + cut_d3) @ y_tensor)
        extra_cuts["d2_plus_d3_rhs"] = float(2.0 * (2 ** (n - 1)))
        extra_cuts["d2_plus_4d3_at_tensor"] = float((cut_1d + 4.0 * cut_d3) @ y_tensor)
        extra_cuts["d2_plus_4d3_rhs"] = float(4.0 * (2 ** (n - 1)))

        # ALSO test 2D-plane packing bound for n >= 2!
        # On ANY 2D plane L_2 = (x_{-ij}, *, *) in Z_7^n, the cubes covering x_{-ij} form an independent set
        # of C_7^2 of size m(L_2) <= 10!
        # Therefore, total ordered pairs of distinct cubes covering x_{-ij} is m(L_2)(m(L_2) - 1) <= 9 m(L_2)!!
        # Summing over all (n choose 2) * 7^{n-2} planes gives:
        #   sum_{x: x has <=2 coords >= 2, rest <= 1, x != 0} ... wait:
        #   In a fixed 2D plane (coords i, j free; rest fixed to x_{-ij}):
        #   Two distinct cubes y, y' BOTH cover x_{-ij} iff |y_k - y'_k| <= 1 for all k not in {i, j}!
        #   Since y != y' and they are non-adjacent in C_7^n, they MUST have max(|y_i - y'_i|, |y_j - y'_j|) >= 2!
        #   So the sum of ordered pairs on plane (i, j) over all x_{-ij} is:
        #     sum_{x: max(|x_i|, |x_j|) >= 2 and |x_k| <= 1 for k not in {i,j}} 2^{#{k not in {i,j}: x_k = 0}} Y(x) <= (alpha(C_7^2) - 1) * 2^{n-2} = 9 * 2^{n-2}!!
        #   Wait: let's check n=2: sum_{x != 0 allowed} Y(x) <= 9 * 1 = 9 => 1 + sum Y(x) <= 10 = alpha(C_7^2)!!
        #   Check n=3, 4!! Does this 2D-plane cut survive at n=3, 4?!
        if n >= 2:
            cut_2d = np.zeros(n_var, dtype=np.float64)
            # Average over all n*(n-1)/2 pairs of coordinates {i, j}
            # For a vector x with c_big = #{k: |x_k| >= 2}, c_zero = #{k: x_k = 0}, c_one = #{k: |x_k| = 1}:
            # When is |x_k| <= 1 for all k not in {i, j}?
            #   Case 1: c_big == 2 -> {i, j} MUST be the exact 2 big coords (1 choice out of C(n,2)). Weight = 2^{c_zero}.
            #   Case 2: c_big == 1 -> {i, j} must contain the 1 big coord plus 1 other coord:
            #           - if the other coord is a 0 (c_zero choices): remaining zeros = c_zero - 1 -> weight 2^{c_zero - 1}.
            #           - if the other coord is a +-1 (c_one choices): remaining zeros = c_zero -> weight 2^{c_zero}.
            #   Case 3: c_big >= 3 -> 0 choices!
            n_pairs = n * (n - 1) / 2.0
            for idx_v, orb_i in enumerate(allow_indices):
                o = orbits[orb_i]
                c_big = sum(1 for v in o if v >= 2)
                c_zero = sum(1 for v in o if v == 0)
                c_one = sum(1 for v in o if v == 1)
                if c_big == 2:
                    w_avg = (1.0 / n_pairs) * (2 ** c_zero)
                elif c_big == 1:
                    w_sum = 0.0
                    if c_zero > 0:
                        w_sum += c_zero * (2 ** (c_zero - 1))
                    w_sum += c_one * (2 ** c_zero)
                    w_avg = w_sum / n_pairs
                else:
                    w_avg = 0.0
                cut_2d[idx_v] = sizes[orb_i] * w_avg
            rhs_2d = 9.0 * (2 ** (n - 2))
            A_ub_2d = np.vstack([A_ub_all1d, cut_2d[None, :]])
            b_ub_2d = np.append(b_ub_all1d, rhs_2d)
            res_2d = linprog(c, A_ub=A_ub_2d, b_ub=b_ub_2d, bounds=(0, None), method='highs')
            assert res_2d.success
            theta_2d = 1.0 - res_2d.fun
            extra_cuts["plus_2d_plane_val"] = theta_2d
            extra_cuts["plus_2d_plane_root"] = theta_2d ** (1.0 / n)
            extra_cuts["cut_2d_at_tensor"] = float(cut_2d @ y_tensor)
            extra_cuts["cut_2d_rhs"] = float(rhs_2d)

        # AND 3D-subspace packing bound for n >= 3 (alpha(C_7^3) = 33 -> <= 32 * 2^{n-3})!
        if n >= 3:
            cut_3d = np.zeros(n_var, dtype=np.float64)
            n_triples = n * (n - 1) * (n - 2) / 6.0
            for idx_v, orb_i in enumerate(allow_indices):
                o = orbits[orb_i]
                c_big = sum(1 for v in o if v >= 2)
                c_zero = sum(1 for v in o if v == 0)
                c_one = sum(1 for v in o if v == 1)
                if c_big <= 3:
                    # Need to choose (3 - c_big) remaining coords from the (c_zero + c_one) small coords
                    rem = 3 - c_big
                    w_sum = 0.0
                    for kz in range(max(0, rem - c_one), min(rem, c_zero) + 1):
                        k1 = rem - kz
                        ways = math.comb(c_zero, kz) * math.comb(c_one, k1)
                        w_sum += ways * (2 ** (c_zero - kz))
                    cut_3d[idx_v] = sizes[orb_i] * (w_sum / n_triples)
            rhs_3d = 32.0 * (2 ** (n - 3))
            A_ub_3d = np.vstack([A_ub_2d, cut_3d[None, :]])
            b_ub_3d = np.append(b_ub_2d, rhs_3d)
            res_3d = linprog(c, A_ub=A_ub_3d, b_ub=b_ub_3d, bounds=(0, None), method='highs')
            assert res_3d.success
            theta_3d = 1.0 - res_3d.fun
            extra_cuts["plus_3d_plane_val"] = theta_3d
            extra_cuts["plus_3d_plane_root"] = theta_3d ** (1.0 / n)
            extra_cuts["cut_3d_at_tensor"] = float(cut_3d @ y_tensor)
            extra_cuts["cut_3d_rhs"] = float(rhs_3d)

    dt = time.time() - t0
    out = {
        "p": p, "n": n, "n_orbits": m, "n_allow": n_var,
        "theta_exact": theta_1 ** n,
        "theta_lp_base": theta_base,
        "theta_lp_1d_face": theta_1d,
        "root_base": theta_base ** (1.0 / n),
        "root_1d_face": theta_1d ** (1.0 / n),
        "cut_1d_at_base": val_1d_at_base,
        "cut_1d_at_tensor": val_1d_at_tensor,
        "cut_1d_rhs": rhs_1d,
        "extra_cuts": extra_cuts,
        "elapsed_s": round(dt, 4),
    }
    return out

def main():
    results = []
    for p, max_n in [(5, 4), (7, 4)]:
        for n in range(1, max_n + 1):
            r = solve_delsarte_with_cuts(p, n)
            results.append(r)
            ec = r["extra_cuts"]
            ec_str = ""
            if ec:
                ec_str = f" | all1D={ec['all_1d_facets_val']:.6f} ({ec['all_1d_facets_root']:.6f})"
                if "plus_2d_plane_val" in ec:
                    ec_str += f" | +2D={ec['plus_2d_plane_val']:.6f} ({ec['plus_2d_plane_root']:.6f})"
                if "plus_3d_plane_val" in ec:
                    ec_str += f" | +3D={ec['plus_3d_plane_val']:.6f} ({ec['plus_3d_plane_root']:.6f})"
            print(f"C_{p}^{n} (orbs={r['n_orbits']}): base={r['theta_lp_base']:.6f} ({r['root_base']:.6f}) "
                  f"| 1Dface={r['theta_lp_1d_face']:.6f} ({r['root_1d_face']:.6f}) "
                  f"[tensor={r['cut_1d_at_tensor']:.4f} vs rhs={r['cut_1d_rhs']:.4f}]{ec_str} ({r['elapsed_s']}s)")
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/reverse_engineering/probe_cs1_face_boundary_lp_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print("Saved:", out_path)

if __name__ == "__main__":
    main()
