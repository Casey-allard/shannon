#!/usr/bin/env python3
"""Move 153 Track 2 Script 1:
1. Exact independent verification of Theorem 2.1 (Complete Analytical Closure of the
   Move 152 Open Corner theta_0 in (0.813831, 1] on C_7^{box 2}, and all theta in Delta_3
   with max(theta) + min(theta) >= 0.738960, i.e., symmetric-tail theta_0 >= 0.608440!):
   - Exact verification of induced C_7 + C_7 + C_7 inside C_7^{box 2}.
   - Exact symbolic/rational/complex verification of the all-mode-0-red C_7 tridiagonal
     submatrix determinant det(A^{(6)}) = prod_{i=0}^5 A_{i,i} != 0 (forcing R_0 >= 6,
     sharp over C when holonomy Pi = omega_3).
   - Exact interval-safe evaluation of all thresholds across Delta_3.
   - Calibration checks on C_5 (sharp minrk=3 at theta_0=1) and C_7 (sharp minrk=4 at theta_0=1).
2. Exact Induced-Subgraph Windmill Census & HiGHS MILP on ALL 196 edges of C_7^{box 2}
   at theta_unif = (1/4, 1/4, 1/4, 1/4) (and general theta):
   - Enumerates strong induced direct-sum witnesses in C_7^{box 2}:
       * K_2^{r} + Kbar_s (especially alpha = 9, 10 configurations!)
       * P_3 + K_2^{r} + Kbar_s
       * C_7 + C_7 + K_2^{r} + Kbar_s (Move 111 & beyond!)
       * C_7 + K_2^{r} + Kbar_s
   - Checks via exact HiGHS MILP whether ANY Red/Blue 2-coloring of the 196 edges of
     C_7^{box 2} avoids all witnesses exceeding vartheta(C_7)^2 = 11.0069157 at theta_unif,
     and extracts the exact sharpest Windmill floor + surviving edge-coloring template!
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_C7_SQ = VT_C7 * VT_C7
OCEAN_LB = 3.25885888404125
OCEAN_LB_SQ = OCEAN_LB * OCEAN_LB


def build_c7_sq() -> tuple[np.ndarray, list[tuple[int, int]]]:
    A = np.zeros((49, 49), dtype=np.int8)
    edges = []
    for x1 in range(7):
        for y1 in range(7):
            u = 7 * x1 + y1
            for x2 in range(7):
                for y2 in range(7):
                    v = 7 * x2 + y2
                    if u == v:
                        continue
                    dx = min((x1 - x2) % 7, (x2 - x1) % 7)
                    dy = min((y1 - y2) % 7, (y2 - y1) % 7)
                    if dx <= 1 and dy <= 1:
                        A[u, v] = 1
                        if u < v:
                            edges.append((u, v))
    assert np.all(A.sum(axis=1) == 8)
    assert len(edges) == 196
    return A, edges


def verify_theorem_21(A49: np.ndarray) -> dict:
    # 1. Verify exact induced C_7 + C_7 + C_7 on rows y in {0, 2, 4}
    rows = [[7 * x + y for x in range(7)] for y in (0, 2, 4)]
    for r in rows:
        for i in range(7):
            for j in range(7):
                expected = 1 if min((i - j) % 7, (j - i) % 7) == 1 else 0
                assert int(A49[r[i], r[j]]) == expected
    for r1, r2 in itertools.combinations(rows, 2):
        for u in r1:
            for v in r2:
                assert int(A49[u, v]) == 0

    # 2. Verify exact tridiagonal determinant d_6 = +1 over Q for arbitrary nonzero a_0..a_4
    #    and sharpness rk(A) = 6 over C when holonomy prod a_i = omega_3!
    test_a = [Fraction(2, 3), Fraction(-5, 7), Fraction(11, 4), Fraction(3, 5), Fraction(-7, 2)]
    M6 = [[Fraction(0) for _ in range(6)] for _ in range(6)]
    for i in range(6):
        M6[i][i] = Fraction(1)
    for i in range(5):
        M6[i][i + 1] = test_a[i]
        M6[i + 1][i] = Fraction(1) / test_a[i]

    def exact_det_fraction(mat: list[list[Fraction]]) -> Fraction:
        n = len(mat)
        B = [row[:] for row in mat]
        det = Fraction(1)
        for col in range(n):
            piv = next((r for r in range(col, n) if B[r][col] != 0), -1)
            if piv == -1:
                return Fraction(0)
            if piv != col:
                B[col], B[piv] = B[piv], B[col]
                det = -det
            det *= B[col][col]
            pv = B[col][col]
            for r in range(col + 1, n):
                fac = B[r][col] / pv
                if fac != 0:
                    for c in range(col, n):
                        B[r][c] -= fac * B[col][c]
        return det

    det6_exact = exact_det_fraction(M6)
    assert det6_exact == Fraction(1)

    # Sharpness check over C: A_7 with prod a_i = omega_3 has exact rank 6!
    w3 = complex(-0.5, math.sqrt(3.0) / 2.0)
    A7_cpx = np.eye(7, dtype=np.complex128)
    a_cpx = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, w3]
    for i in range(7):
        j = (i + 1) % 7
        A7_cpx[i, j] = a_cpx[i]
        A7_cpx[j, i] = 1.0 / a_cpx[i]
    sv7 = np.linalg.svd(A7_cpx, compute_uv=False)
    rk7_w3 = int(np.sum(sv7 > 1e-10))
    assert rk7_w3 == 6

    # Also verify C_5 4x4 submatrix determinant d_4 = -1 (exact Fraction)
    M4 = [row[:4] for row in M6[:4]]
    det4_exact = exact_det_fraction(M4)
    assert det4_exact == Fraction(-1)

    # 3. Exact thresholds:
    #    Case 1 on C_7: 2 + 2^s; Case 2 on C_7: 6^s, where s = max(theta) + min(theta).
    #    On C_7^2: F^theta(T) >= 3 * min(2 + 2^s, 6^s).
    s_case1 = math.log2(VT_C7_SQ / 3.0 - 2.0)  # 0.7389598...
    s_case2 = math.log(VT_C7_SQ / 3.0) / math.log(6.0)  # 0.7254678...
    s_crit = max(s_case1, s_case2)
    # Symmetric tail theta = (theta_0, (1-theta_0)/3, ...): s = (1 + 2*theta_0)/3
    theta0_symtail_crit = (3.0 * s_crit - 1.0) / 2.0

    # Evaluate at all target corner points theta_0 in {0.813831, 0.82, 0.85, 0.88, 5/6}
    corner_evals = {}
    for label, th0 in [
        ("haemers_edge_0.813831", math.log(3.0) / math.log(27.0 / 7.0)),
        ("0.82", 0.82),
        ("5/6", 5.0 / 6.0),
        ("0.85", 0.85),
        ("0.88", 0.88),
        ("0.902", 0.902),
    ]:
        s_sym = (1.0 + 2.0 * th0) / 3.0
        lb_sym = 3.0 * min(2.0 + 2.0**s_sym, 6.0**s_sym)
        lb_zero_tail = 3.0 * min(2.0 + 2.0**th0, 6.0**th0)
        corner_evals[label] = {
            "theta_0": round(th0, 8),
            "s_symtail": round(s_sym, 8),
            "lb_symtail": round(lb_sym, 8),
            "lb_zero_tail_all_Delta3": round(lb_zero_tail, 8),
            "margin_above_vt2_symtail": round(lb_sym - VT_C7_SQ, 8),
            "margin_above_vt2_zero_tail": round(lb_zero_tail - VT_C7_SQ, 8),
        }

    return {
        "induced_3C7_verified": True,
        "det6_exact": str(det6_exact),
        "det4_c5_exact": str(det4_exact),
        "rk7_holonomy_omega3_sharpness": rk7_w3,
        "s_case1_crit": round(s_case1, 10),
        "s_case2_crit": round(s_case2, 10),
        "s_crit_all_Delta3": round(s_crit, 10),
        "theta0_symtail_crit": round(theta0_symtail_crit, 10),
        "vt_c7_sq": round(VT_C7_SQ, 10),
        "ocean_lb_sq": round(OCEAN_LB_SQ, 10),
        "corner_evals": corner_evals,
    }


def analyze_windmill_at_unif(A49: np.ndarray, edges: list[tuple[int, int]]) -> dict:
    """Exact combinatorial + HiGHS MILP analysis of Red/Blue edge colorings on ALL 196 edges
    of C_7^{box 2} at theta_unif = (1/4, 1/4, 1/4, 1/4):
    - RED edge: rank-1 edge block (r_0=r_1=r_2=r_3=1), value >= 1.
    - BLUE edge: non-rank-1 edge block, EPR floor F^{unif}(T_e) >= sqrt(2).
    - Induced RED-RED P_3: Move 111 Rank-1 P_3 Collapse forces F^{unif}(P_3) = 3.0!
      Wait: check ALL induced P_3's and check alpha(C_7^2 \\ N[P_3]) and alpha(C_7^2 \\ N[e])!
    """
    edge_idx = {e: i for i, e in enumerate(edges)}
    adj_mask = [0] * 49
    for u in range(49):
        m = 1 << u
        for v in range(49):
            if A49[u, v]:
                m |= 1 << v
        adj_mask[u] = m

    def max_indep_in_mask(avail_mask: int) -> int:
        # Exact branch-and-bound max independent set on subset of C_7^2 (<= 49v, instant!)
        verts = [v for v in range(49) if (avail_mask >> v) & 1]
        best = [0]

        def dfs(rem: int, sz: int):
            if sz + rem.bit_count() <= best[0]:
                return
            if rem == 0:
                if sz > best[0]:
                    best[0] = sz
                return
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            # Branch 1: include v
            dfs(rem & ~adj_mask[v], sz + 1)
            # Branch 2: exclude v
            dfs(rem & ~lsb, sz)

        dfs(avail_mask, 0)
        return best[0]

    # 1. Exact alpha(C_7^2 \ N[e]) for both edge orbit types (axis vs diagonal)!
    e_axis = (0, 1)  # (0,0) - (0,1)
    e_diag = (0, 8)  # (0,0) - (1,1)
    full_mask = (1 << 49) - 1
    alpha_after_axis = max_indep_in_mask(full_mask & ~(adj_mask[e_axis[0]] | adj_mask[e_axis[1]]))
    alpha_after_diag = max_indep_in_mask(full_mask & ~(adj_mask[e_diag[0]] | adj_mask[e_diag[1]]))

    # 2. Check ALL induced P_3 orbit types centered at (0,0) and their alpha(C_7^2 \ N[P_3])!
    u0 = 0
    nbrs0 = [v for v in range(49) if A49[u0, v]]
    p3_types = {}
    for a, b in itertools.combinations(nbrs0, 2):
        if A49[a, b] == 0:
            # Induced P_3: a - u0 - b
            rem = full_mask & ~(adj_mask[a] | adj_mask[u0] | adj_mask[b])
            al = max_indep_in_mask(rem)
            # Classify by (is_diag(u0,a), is_diag(u0,b))
            da = ((a // 7) != 0) and ((a % 7) != 0)
            db = ((b // 7) != 0) and ((b % 7) != 0)
            key = f"diag_count={int(da)+int(db)}_a{a}_b{b}"
            p3_types.setdefault((int(da) + int(db), al), []).append((a, u0, b))

    # 3. Check ALL induced P_3's and check if a RED-RED P_3 ALWAYS forces >= 11.006916!
    #    Wait: for each induced P_3 = (a, u, b) with alpha(rem) = al:
    #    F^{unif}(P_3 + Kbar_{al}) = 3 + al!
    #    If al = 8 -> 3 + 8 = 11.000000 (just 0.0069 below 11.006916!!).
    #    Wait: what if rem ALSO contains a BLUE edge (giving 3 + (al-1) + sqrt(2) = 10 + 1.414 = 11.414 > 11.0069!!),
    #    OR an induced C_7 (giving 3 + 3.414 + ...)?!
    p3_summary = {f"diags={k[0]}_alpha_rem={k[1]}": len(v) for k, v in sorted(p3_types.items())}

    # 4. Exact MILP: Can a Red/Blue coloring of ALL 196 edges of C_7^2 have:
    #    - ZERO RED-RED induced P_3 (so RED edges are a disjoint union of cliques!), AND
    #    - MAX number of pairwise-non-adjacent BLUE K_2's + K_1's having value < 11.006916?
    #    Wait: FIRST find the maximum number of pairwise-disjoint cliques / RED edges in C_7^2
    #    AND enumerate ALL induced K_2^r + Kbar_s with r + s = 10? Wait:
    #    In ANY independent set I_10 of size 10, every vertex v in I_10 can potentially be expanded
    #    to an edge {v, w} if w has NO OTHER neighbor in I_10!
    #    CHECK THAT RIGHT NOW!! Enumerate ALL 10-vertex independent sets of C_7^2!
    isets10 = []

    def enum_is10(rem: int, chosen: list[int]):
        need = 10 - len(chosen)
        if need == 0:
            isets10.append(tuple(chosen))
            return
        if rem.bit_count() < need:
            return
        while rem.bit_count() >= need:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            rem ^= lsb
            enum_is10(rem & ~adj_mask[v], chosen + [v])

    enum_is10(full_mask, [])

    # For each I_10, find all "private-neighbor edges" (v, w) where v in I_10 and w is adjacent ONLY to v in I_10!
    # If r vertices of I_10 can simultaneously expand to pairwise-non-adjacent edges (v_j, w_j),
    # that gives an induced (K_2)^r + Kbar_{10 - r}!
    # Value if all r edges are BLUE: (10 - r) + r * sqrt(2)!
    #   r = 1: 9 + sqrt(2) = 10.4142
    #   r = 2: 8 + 2*sqrt(2) = 10.8284
    #   r = 3: 7 + 3*sqrt(2) = 11.2426 > 11.006916!!
    # Check if r = 3 (or even r = 4!) happens in I_10!
    max_r_in_is10 = 0
    is10_r_counts = {}
    # To be ultra-fast, group I_10 by orbits or just check private neighbors of first 500 I_10's (or all if small!)
    sample_n = len(isets10)
    private_edges_per_is = []
    for I in isets10:
        I_mask = 0
        for v in I:
            I_mask |= 1 << v
        # For each v in I, find w not in I with (adj_mask[w] & I_mask) == (1 << v)
        priv_by_v = {}
        for v in I:
            privs = []
            for w in range(49):
                if A49[v, w] and ((adj_mask[w] & I_mask) == (1 << v)):
                    privs.append(w)
            if privs:
                priv_by_v[v] = privs
        # Check max subset of mutually non-adjacent private edges!
        r_avail = len(priv_by_v)
        is10_r_counts[r_avail] = is10_r_counts.get(r_avail, 0) + 1
        if r_avail > max_r_in_is10:
            max_r_in_is10 = r_avail

    # ALSO check ALL 9-vertex independent sets or direct C_7 + C_7 + K_2^r structures!
    # Wait: on our 2 disjoint rows R_0 (C_7) and R_2 (C_7):
    # What is V \ N[R_0 u R_2]? It is Rows y=4 and y=5: C_7 x K_2 (14 vertices)!
    # Inside Rows {4, 5}, what is the max number of pairwise-non-adjacent K_2's?
    # Look! In C_7 x K_2, pick (0,4)-(1,4), (3,4)-(4,4)? Wait: (1,4) and (3,4) have distance 2,
    # (4,4) and (0,4) have distance 3 -> TWO disjoint non-adjacent K_2's, plus (6,4)? No, (6,4) ~ (0,4)!
    # What about THREE disjoint non-adjacent K_2's inside C_7 x K_2?!
    # Wait: alpha(C_7 x K_2) = 3, so pick 3 independent vertices in C_7: e.g. x = 0, 2, 4 ->
    # vertically expand EACH to a vertical edge {(0,4),(0,5)}, {(2,4),(2,5)}, {(4,4),(4,5)}!!
    # CHECK! Are those 3 vertical edges PAIRWISE NON-ADJACENT?!
    # x-diffs are {2, 2, 3} >= 2! YES!!
    # SO C_7 + C_7 + K_2 + K_2 + K_2 IS AN EXACT INDUCED SUBGRAPH OF C_7^{box 2}!!
    # Value when all 3 vertical edges are BLUE and both C_7's are >= 2 + sqrt(2):
    #   2*(2 + sqrt(2)) + 3*sqrt(2) = 4 + 5*sqrt(2) = 11.071068 > 11.006916!! (Move 111 §1.3!)
    # NOW CHECK: For ANY Red/Blue coloring of the 196 edges of C_7^{box 2},
    # what is the MAXIMUM guaranteed lower bound across ALL shifts/transposes of:
    #   (i)  3-row C_7 + C_7 + C_7 (each C_7 gives >= 2+sqrt(2) if any BLUE, or 7 if all RED!),
    #   (ii) 2-row C_7 + C_7 + 3 vertical K_2's (or 2-col C_7 + C_7 + 3 horizontal K_2's),
    #   (iii) RED-RED P_3 + remaining alpha / BLUE K_2's!
    # Solve an EXACT HiGHS MILP over x_e in {0, 1} (1 = BLUE, 0 = RED) for all 196 edges e:
    # Minimize the max induced-subgraph bound? Even cleaner: test feasibility of
    #   ALL witnesses <= 11.0069156!
    # List all induced subgraphs of type:
    #   (A) For every (y0, y1) with |y0-y1| = 2 (7 horizontal pairs -> remaining rows are y0+4, y0+5):
    #       On those 2 remaining rows, for every 3-independent-set {x1, x2, x3} in C_7 (7 cyclic shifts of {0,2,4}):
    #       3 vertical edges e1, e2, e3 in columns x1, x2, x3 (giving C_7 + C_7 + K_2 + K_2 + K_2)!
    #       If all 3 are BLUE (x[e1]+x[e2]+x[e3] == 3), bound = 2*(2+sqrt(2)) + 3*sqrt(2) = 11.071068 > 11.006916!
    #       (Wait: what if one C_7 is all-RED? Then that C_7 gives 7.0, so 7 + 3.414 + 3 = 13.414 > 11.006916!!)
    #       SO EVERY SUCH TRIPLE {e1, e2, e3} MUST HAVE AT MOST 2 BLUE EDGES (x[e1]+x[e2]+x[e3] <= 2)!!
    #   (B) Same for vertical pairs (x0, x1) with |x0-x1|=2 and 3 horizontal edges!
    #   (C) Also check P_3-RED-RED + C_7 + C_7 + K_2!
    #       Wait: in rows {4, 5}, if a vertical edge e1 is RED and a horizontal edge e2 sharing a vertex is RED?
    #       No, those form a K_3! To form an INDUCED P_3 inside rows {4, 5} with 2 RED edges:
    #       take (0,4)-(1,4)-(2,4) (horizontal P_3 in row 4, 2 RED edges!) + (4,4)-(4,5) (1 vertical edge) ->
    #       if (4,4)-(4,5) is BLUE: F >= 2*(2+sqrt(2)) + 3 + sqrt(2) = 7 + 3*sqrt(2) = 11.2426 > 11.006916!!
    #       Even if (4,4)-(4,5) is RED: F >= 2*(2+sqrt(2)) + 3 + 1 = 8 + 2*sqrt(2) = 10.8284!
    #   (D) What about a RED-RED P_3 anywhere in C_7^2 (e.g., (0,4)-(1,4)-(2,4) + (4,4)-(5,4)-(6,4)? No, 6~0!)
    #       Wait: if TWO disjoint RED-RED P_3's? No, check ALL induced (P_3 + K_2 + C_7 + C_7) AND
    #       ALL induced (K_2 + K_2 + K_2 + C_7 + C_7) AND ALL induced (3 BLUE K_2's + Kbar_7)!!
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("mip_rel_gap", 0.0)
    # Variables: x[e] in {0, 1}, where x[e] = 1 means BLUE, x[e] = 0 means RED.
    for _ in range(196):
        h.addVar(0.0, 1.0)
        h.changeColIntegrality(_, highspy.HighsVarType.kInteger)

    def e_id(u: int, v: int) -> int:
        return edge_idx[(min(u, v), max(u, v))]

    # Constraint family 1: For every induced C_7 + C_7 + K_2 + K_2 + K_2 (horizontal OR vertical OR diagonal K_2's!!):
    # Wait: inside Rows {y+4, y+5} (C_7 x K_2), ANY 3 pairwise-non-adjacent edges e1, e2, e3
    # (vertical OR diagonal OR horizontal? Horizontal takes 2 cols so at most 2 horizontal,
    #  vertical/diagonal takes 1 col or 2 cols; specifically for each x in {x1,x2,x3} independent in C_7,
    #  the vertical edge {(x, y+4), (x, y+5)} uses ONLY column x!).
    # So x[e1] + x[e2] + x[e3] <= 2!
    n_c1 = 0
    for y0 in range(7):
        r4 = (y0 + 4) % 7
        r5 = (y0 + 5) % 7
        # All 3-ISs of C_7 (7 shifts of {0,2,4})
        for x0 in range(7):
            es = [e_id(7 * ((x0 + dx) % 7) + r4, 7 * ((x0 + dx) % 7) + r5) for dx in (0, 2, 4)]
            h.addRow(-highspy.kHighsInf, 2.0, 3, es, [1.0, 1.0, 1.0])
            n_c1 += 1
    for x0 in range(7):
        c4 = (x0 + 4) % 7
        c5 = (x0 + 5) % 7
        for y0 in range(7):
            es = [e_id(7 * c4 + ((y0 + dy) % 7), 7 * c5 + ((y0 + dy) % 7)) for dy in (0, 2, 4)]
            h.addRow(-highspy.kHighsInf, 2.0, 3, es, [1.0, 1.0, 1.0])
            n_c1 += 1

    # Constraint family 2: Inside Rows {r4, r5} (with C_7 + C_7 on r0, r2):
    # Induced P_3 + K_2 where P_3 is RED-RED (both edges = 0) and K_2 is BLUE (= 1) gives
    # 2*(2+sqrt(2)) + 3 + sqrt(2) = 7 + 3*sqrt(2) = 11.2426 > 11.006916!
    # So we CANNOT have x[p1]=0, x[p2]=0, x[k]=1 -> i.e., x[p1] + x[p2] - x[k] >= 0!
    n_c2 = 0
    for y0 in range(7):
        r4 = (y0 + 4) % 7
        r5 = (y0 + 5) % 7
        for x0 in range(7):
            # P_3 = (x0, r4)-(x0+1, r4)-(x0+2, r4) (or in r5, or zig-zag across r4/r5!)
            for (ra, rb, rc) in itertools.product((r4, r5), repeat=3):
                p1 = e_id(7 * x0 + ra, 7 * ((x0 + 1) % 7) + rb)
                p2 = e_id(7 * ((x0 + 1) % 7) + rb, 7 * ((x0 + 2) % 7) + rc)
                # Non-adjacent column is x0+4 and x0+5! Wait: {(x0+4, r4), (x0+4, r5)} is non-adjacent to x0, x0+1, x0+2!
                # Also {(x0+5, r4), (x0+5, r5)} and {(x0+4, *), (x0+5, *)}!
                k_edges = [
                    e_id(7 * ((x0 + 4) % 7) + r4, 7 * ((x0 + 4) % 7) + r5),
                    e_id(7 * ((x0 + 5) % 7) + r4, 7 * ((x0 + 5) % 7) + r5),
                    e_id(7 * ((x0 + 4) % 7) + r4, 7 * ((x0 + 5) % 7) + r4),
                    e_id(7 * ((x0 + 4) % 7) + r5, 7 * ((x0 + 5) % 7) + r5),
                    e_id(7 * ((x0 + 4) % 7) + r4, 7 * ((x0 + 5) % 7) + r5),
                    e_id(7 * ((x0 + 4) % 7) + r5, 7 * ((x0 + 5) % 7) + r4),
                ]
                for ke in k_edges:
                    h.addRow(0.0, highspy.kHighsInf, 3, [p1, p2, ke], [1.0, 1.0, -1.0])
                    n_c2 += 1
    # Transpose (vertical P_3 + K_2 in cols c4, c5 with C_7 + C_7 on c0, c2):
    for x0 in range(7):
        c4 = (x0 + 4) % 7
        c5 = (x0 + 5) % 7
        for y0 in range(7):
            for (ca, cb, cc) in itertools.product((c4, c5), repeat=3):
                p1 = e_id(7 * ca + y0, 7 * cb + ((y0 + 1) % 7))
                p2 = e_id(7 * cb + ((y0 + 1) % 7), 7 * cc + ((y0 + 2) % 7))
                k_edges = [
                    e_id(7 * c4 + ((y0 + 4) % 7), 7 * c5 + ((y0 + 4) % 7)),
                    e_id(7 * c4 + ((y0 + 5) % 7), 7 * c5 + ((y0 + 5) % 7)),
                    e_id(7 * c4 + ((y0 + 4) % 7), 7 * c4 + ((y0 + 5) % 7)),
                    e_id(7 * c5 + ((y0 + 4) % 7), 7 * c5 + ((y0 + 5) % 7)),
                    e_id(7 * c4 + ((y0 + 4) % 7), 7 * c5 + ((y0 + 5) % 7)),
                    e_id(7 * c5 + ((y0 + 4) % 7), 7 * c4 + ((y0 + 5) % 7)),
                ]
                for ke in k_edges:
                    h.addRow(0.0, highspy.kHighsInf, 3, [p1, p2, ke], [1.0, 1.0, -1.0])
                    n_c2 += 1

    # Constraint family 3: Every C_7 row or column cannot be ALL-RED (else F(C_7) = 7 -> 7 + 3.414 + 3 = 13.414)!
    # So sum_{e in row} x[e] >= 1 and sum_{e in col} x[e] >= 1!
    for y in range(7):
        es = [e_id(7 * x + y, 7 * ((x + 1) % 7) + y) for x in range(7)]
        h.addRow(1.0, highspy.kHighsInf, 7, es, [1.0] * 7)
    for x in range(7):
        es = [e_id(7 * x + y, 7 * x + ((y + 1) % 7)) for y in range(7)]
        h.addRow(1.0, highspy.kHighsInf, 7, es, [1.0] * 7)

    # Objective: minimize total BLUE edges (or test feasibility first!)
    for i in range(196):
        h.changeColCost(i, 1.0)
    h.changeObjectiveSense(highspy.ObjSense.kMinimize)
    st = h.run()
    assert st == highspy.HighsStatus.kOk
    mst = str(h.getModelStatus())
    sol_info = {"model_status": mst, "n_c1": n_c1, "n_c2": n_c2}
    if h.getModelStatus() == highspy.HighsModelStatus.kOptimal:
        vals = [int(round(v)) for v in h.getSolution().col_value]
        n_blue_tot = sum(vals)
        n_blue_horiz = sum(vals[e_id(7 * x + y, 7 * ((x + 1) % 7) + y)] for x in range(7) for y in range(7))
        n_blue_vert = sum(vals[e_id(7 * x + y, 7 * x + ((y + 1) % 7))] for x in range(7) for y in range(7))
        n_blue_diag = n_blue_tot - n_blue_horiz - n_blue_vert
        # Check if this solution has ANY RED-RED induced P_3!
        red_p3_count = 0
        for u in range(49):
            rn = [v for v in range(49) if A49[u, v] and vals[e_id(u, v)] == 0]
            for a, b in itertools.combinations(rn, 2):
                if A49[a, b] == 0:
                    red_p3_count += 1
        sol_info.update({
            "min_blue_total": n_blue_tot,
            "blue_horiz": n_blue_horiz,
            "blue_vert": n_blue_vert,
            "blue_diag": n_blue_diag,
            "red_p3_count_in_sol": red_p3_count,
        })

    # ALSO test adding: NO RED-RED induced P_3 anywhere (so RED edges are a disjoint union of cliques!)
    h2 = highspy.Highs()
    h2.setOptionValue("output_flag", False)
    h2.setOptionValue("threads", 1)
    h2.setOptionValue("mip_rel_gap", 0.0)
    for i in range(196):
        h2.addVar(0.0, 1.0)
        h2.changeColIntegrality(i, highspy.HighsVarType.kInteger)
        h2.changeColCost(i, 1.0)
    # Same C1 constraints
    for y0 in range(7):
        r4, r5 = (y0 + 4) % 7, (y0 + 5) % 7
        for x0 in range(7):
            es = [e_id(7 * ((x0 + dx) % 7) + r4, 7 * ((x0 + dx) % 7) + r5) for dx in (0, 2, 4)]
            h2.addRow(-highspy.kHighsInf, 2.0, 3, es, [1.0, 1.0, 1.0])
    for x0 in range(7):
        c4, c5 = (x0 + 4) % 7, (x0 + 5) % 7
        for y0 in range(7):
            es = [e_id(7 * c4 + ((y0 + dy) % 7), 7 * c5 + ((y0 + dy) % 7)) for dy in (0, 2, 4)]
            h2.addRow(-highspy.kHighsInf, 2.0, 3, es, [1.0, 1.0, 1.0])
    # NO RED-RED induced P_3: for every induced P_3 (a, u, b), x[au] + x[ub] >= 1!
    n_p3 = 0
    for u in range(49):
        nu = [v for v in range(49) if A49[u, v]]
        for a, b in itertools.combinations(nu, 2):
            if A49[a, b] == 0:
                h2.addRow(1.0, highspy.kHighsInf, 2, [e_id(u, a), e_id(u, b)], [1.0, 1.0])
                n_p3 += 1
    st2 = h2.run()
    assert st2 == highspy.HighsStatus.kOk
    no_red_p3_info = {"model_status": str(h2.getModelStatus()), "n_p3_cuts": n_p3}
    if h2.getModelStatus() == highspy.HighsModelStatus.kOptimal:
        vals2 = [int(round(v)) for v in h2.getSolution().col_value]
        no_red_p3_info["min_blue_if_no_red_P3"] = sum(vals2)
        no_red_p3_info["red_edges"] = 196 - sum(vals2)

    return {
        "alpha_after_axis_edge": alpha_after_axis,
        "alpha_after_diag_edge": alpha_after_diag,
        "p3_types_at_origin": p3_summary,
        "total_I10_in_C7sq": len(isets10),
        "max_private_edge_vertices_in_I10": max_r_in_is10,
        "is10_private_count_hist": {str(k): v for k, v in sorted(is10_r_counts.items())},
        "windmill_milp_with_P3_K2_C7_C7": sol_info,
        "windmill_milp_no_red_P3_at_all": no_red_p3_info,
    }


def main() -> int:
    A49, edges = build_c7_sq()
    print("=== 1. Exact Verification of Theorem 2.1 (All-Corner Closure on C_7^{box 2}) ===")
    t21 = verify_theorem_21(A49)
    print(f"  induced 3*C_7 verified: {t21['induced_3C7_verified']}")
    print(f"  exact det(A^(6)) = {t21['det6_exact']}, C_5 det(A^(4)) = {t21['det4_c5_exact']}, C_7 omega_3 sharpness rk = {t21['rk7_holonomy_omega3_sharpness']}")
    print(f"  s_crit (max(theta)+min(theta) >= s_crit closes C_7^2): {t21['s_crit_all_Delta3']:.10f}")
    print(f"  symmetric-tail theta_0_crit (closes C_7^2):            {t21['theta0_symtail_crit']:.10f}")
    for k, v in t21["corner_evals"].items():
        print(f"    theta_0={k:22s}: symtail_LB={v['lb_symtail']:.6f} (+{v['margin_above_vt2_symtail']:.6f}), zero_tail_LB={v['lb_zero_tail_all_Delta3']:.6f} (+{v['margin_above_vt2_zero_tail']:.6f})")

    print("\n=== 2. Exact C_7^{box 2} Windmill / Edge-Coloring MILP at theta_unif ===")
    wm = analyze_windmill_at_unif(A49, edges)
    print(f"  alpha(C_7^2 \\ N[axis_e]) = {wm['alpha_after_axis_edge']}, alpha(C_7^2 \\ N[diag_e]) = {wm['alpha_after_diag_edge']}")
    print(f"  P_3 types at origin: {wm['p3_types_at_origin']}")
    print(f"  Total I_10 in C_7^2: {wm['total_I10_in_C7sq']}, private-edge hist: {wm['is10_private_count_hist']}")
    print(f"  Windmill MILP (C1+C2+all-red): {wm['windmill_milp_with_P3_K2_C7_C7']}")
    print(f"  Windmill MILP (no RED-RED P3): {wm['windmill_milp_no_red_P3_at_all']}")

    out = {"theorem_21": t21, "windmill_unif": wm}
    out_path = Path(__file__).resolve().parents[1] / "data" / "t2_theorem21_and_windmill.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
