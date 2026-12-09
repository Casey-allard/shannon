#!/usr/bin/env python3
"""
venn_theory_probe.py
Exact CLARABEL SDP test of the Multi-Pocket Split-Port Venn Graph V_r vs H_6!
Given r independent (mutually separated) local swap pockets (H_1,V_1),...,(H_r,V_r)
of sizes h_1,...,h_r (sum = h) on top of core B (size M - h), plus a third
independent set I_3 avoiding ONLY the same-pocket forbidden set
    F_split = union_{i=1}^r (N[H_i] cap N[V_i])
(allowing ALL cross-pocket hits N[H_i] cap N[V_j] for i != j!),
computes exact weighted Lovasz theta vartheta_w(V_r) and compares to H_6!
"""
import itertools
import numpy as np
import cvxpy as cp

def lovasz_theta_weighted(n, edges, weights):
    """Exact weighted Lovasz theta via standard primal SDP:
       max sum_i sqrt(w_i w_j) X_ij  s.t. X >= 0, tr(X) = 1, X_ij = 0 for (i,j) in edges.
    """
    X = cp.Variable((n, n), symmetric=True)
    sqw = np.sqrt(np.asarray(weights, dtype=np.float64))
    W = np.outer(sqw, sqw)
    constraints = [X >> 0, cp.trace(X) == 1]
    for (u, v) in edges:
        constraints.append(X[u, v] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    return float(prob.value), X.value

def build_pocket_venn(r, M, h_list, i3_profile_weights):
    """
    Vertices:
      0: B (weight M - sum(h_list))
      1..r: H_1..H_r (weights h_1..h_r)
      r+1..2r: V_1..V_r (weights h_1..h_r)
      2r+1..: non-empty I_3 conflict profiles s in {0, 1, 2}^r
              where s[i]=0 (hits neither), s[i]=1 (hits H_i), s[i]=2 (hits V_i).
    Edges (conflicts allowed):
      - (H_i, V_i) for each i=0..r-1
      - (B, p) for every I_3 profile p
      - (H_i, p) iff s[i] == 1
      - (V_i, p) iff s[i] == 2
    NOTE: H_i and V_j (i != j) are SEPARATED (no edge)!
          All I_3 profiles are mutually SEPARATED (all lie inside I_3)!
          B is SEPARATED from all H_i and V_i!
    """
    names = ["B"] + [f"H{i+1}" for i in range(r)] + [f"V{i+1}" for i in range(r)]
    weights = [M - sum(h_list)] + list(h_list) + list(h_list)
    profiles = []
    for s, w in i3_profile_weights.items():
        if w > 0:
            names.append("P_" + "".join(str(x) for x in s))
            weights.append(w)
            profiles.append(s)
    n = len(names)
    edges = []
    # H_i - V_i
    for i in range(r):
        edges.append((1 + i, 1 + r + i))
    # B - all profiles, and H_i/V_i - profiles
    for idx, s in enumerate(profiles):
        u = 1 + 2 * r + idx
        edges.append((0, u))
        for i in range(r):
            if s[i] == 1:
                edges.append((1 + i, u))
            elif s[i] == 2:
                edges.append((1 + r + i, u))
    return n, names, edges, weights

def main():
    M = 367.0
    print("=== Test 1: r=1 (H_6) vs r=2 (Split-Port Venn, 2 pockets) at M=367, h=10 ===")
    # H_6: h=10, balanced (a=d=10 -> N=347)
    n, names, edges, w = build_pocket_venn(1, M, [10.0], {(0,): 347.0, (1,): 10.0, (2,): 10.0})
    val1, _ = lovasz_theta_weighted(n, edges, w)
    print(f"r=1 (H_6), h=10, balanced: vartheta_w = {val1:.6f} (gain = {val1 - M:.6f}, expected (sqrt5-2)*10 = {(np.sqrt(5)-2)*10:.6f})")

    # r=2, two pockets h1=h2=5 (total h=10):
    # Suppose each pocket independently hits 10 vertices of I_3 (5 on H_i, 5 on V_i),
    # PLUS cross-pocket collisions (e.g. 2 vertices hit H1 & V2, 2 hit V1 & H2, 2 hit H1 & H2, 2 hit V1 & V2)!
    # In H_6, the 4 cross-pocket (H1&V2, V1&H2) vertices would have been DELETED as F-hits (losing 4 from I_3)!
    # Case 2a: pure single-pocket hits (balanced: each H_i, V_i hit by 5)
    prof_2a = {(0,0): 347.0, (1,0): 5.0, (2,0): 5.0, (0,1): 5.0, (0,2): 5.0}
    n, names, edges, w = build_pocket_venn(2, M, [5.0, 5.0], prof_2a)
    val2a, _ = lovasz_theta_weighted(n, edges, w)
    print(f"r=2 (V_2, 9v), h=5+5, single-pocket balanced: vartheta_w = {val2a:.6f} (gain = {val2a - M:.6f}, r^(1/5) = {val2a**0.2:.6f})")

    # Case 2b: WITH cross-pocket hits (H1&V2=3, V1&H2=3, H1&H2=3, V1&V2=3) that H_6 would DELETE!
    prof_2b = {
        (0,0): 335.0,
        (1,0): 5.0, (2,0): 5.0, (0,1): 5.0, (0,2): 5.0,
        (1,2): 3.0, (2,1): 3.0, (1,1): 3.0, (2,2): 3.0
    }
    n, names, edges, w = build_pocket_venn(2, M, [5.0, 5.0], prof_2b)
    val2b, _ = lovasz_theta_weighted(n, edges, w)
    # Compare against H_6 where (1,2) and (2,1) (6 vertices!) MUST be deleted!
    # In H_6: A = (2,0)+(0,2)+(2,2)=13, D = (1,0)+(0,1)+(1,1)=13, N = 335, total I_3 = 361!
    n1, _, e1, w1 = build_pocket_venn(1, M, [10.0], {(0,): 335.0, (1,): 13.0, (2,): 13.0})
    val1_del, _ = lovasz_theta_weighted(n1, e1, w1)
    print(f"r=2 (V_2, 14v) WITH cross-pocket hits (6 recovered): vartheta_w = {val2b:.6f} (gain = {val2b - M:.6f}, r^(1/5) = {val2b**0.2:.6f})")
    print(f"  vs H_6 deleting those 6 cross-pocket hits:         vartheta_w = {val1_del:.6f} (gain = {val1_del - M:.6f})")

    # Case 2c: Even MORE striking: What if pocket hits are UNBALANCED (realistic I_3, e.g. 12 hits per pocket)?
    prof_2c = {
        (0,0): 307.0,
        (1,0): 10.0, (2,0): 10.0, (0,1): 10.0, (0,2): 10.0,
        (1,2): 5.0, (2,1): 5.0, (1,1): 5.0, (2,2): 5.0
    }
    n, names, edges, w = build_pocket_venn(2, M, [10.0, 10.0], prof_2c)
    val2c, _ = lovasz_theta_weighted(n, edges, w)
    n1c, _, e1c, w1c = build_pocket_venn(1, M, [20.0], {(0,): 307.0, (1,): 25.0, (2,): 25.0})
    val1c, _ = lovasz_theta_weighted(n1c, e1c, w1c)
    print(f"r=2 (V_2, 14v), h=10+10, realistic cross-hits (10 rec): vartheta_w = {val2c:.6f} (gain = {val2c - M:.6f}, r^(1/5) = {val2c**0.2:.6f})")
    print(f"  vs H_6 deleting those 10 cross-pocket hits:           vartheta_w = {val1c:.6f} (gain = {val1c - M:.6f})")

    # Case 3: r=3 pockets of size h_i=4 each (total h=12), realistic hits!
    prof_3 = {(0,0,0): 331.0}
    # 1-pocket hits: 4 each (24 total)
    for i in range(3):
        for v in (1, 2):
            t = [0, 0, 0]; t[i] = v
            prof_3[tuple(t)] = 4.0
    # 2-pocket cross-hits: 1 each (12 total, half of which H_6 deletes!)
    for i in range(3):
        for j in range(i+1, 3):
            for vi in (1, 2):
                for vj in (1, 2):
                    t = [0, 0, 0]; t[i] = vi; t[j] = vj
                    prof_3[tuple(t)] = 1.0
    n3, names3, e3, w3 = build_pocket_venn(3, M, [4.0, 4.0, 4.0], prof_3)
    val3, _ = lovasz_theta_weighted(n3, e3, w3)
    # H_6 deletes all mixed (1,2) and (2,1) pairs (6 vertices), leaving 361
    n1_3, _, e1_3, w1_3 = build_pocket_venn(1, M, [12.0], {(0,): 331.0, (1,): 15.0, (2,): 15.0})
    val1_3, _ = lovasz_theta_weighted(n1_3, e1_3, w1_3)
    print(f"r=3 (V_3, {n3}v), h=4+4+4, cross-hits (6 rec): vartheta_w = {val3:.6f} (gain = {val3 - M:.6f}, r^(1/5) = {val3**0.2:.6f})")
    print(f"  vs H_6 deleting those 6 cross-pocket hits:   vartheta_w = {val1_3:.6f} (gain = {val1_3 - M:.6f})")

    # Case 4: What about TWO SEPARATE I_3, I_4 sets on ONE swap (H, V)? (Wait: I_3 and I_4 conflict with each other!)
    # Check what happens when pocket weights are UNEQUAL (e.g. h1=8, h2=4) or when we have r=2 pockets with ONLY 2-pocket hits!
    prof_2_super = {(0,0): 347.0, (1,2): 5.0, (2,1): 5.0, (1,1): 5.0, (2,2): 5.0}
    n, _, e, w = build_pocket_venn(2, M, [10.0, 10.0], prof_2_super)
    val2s, _ = lovasz_theta_weighted(n, e, w)
    print(f"r=2 (V_2, 10v), h=10+10, ALL 20 hits are 2-pocket: vartheta_w = {val2s:.6f} (gain = {val2s - M:.6f}, r^(1/5) = {val2s**0.2:.6f})")

    # Case 5: WAIT A SECOND! What if we split H, V of an EXISTING H_6 realization into r=2 pockets AND check V_2 vs H_6 even with ZERO cross-pocket hits?
    # Compare prof_2a (gain = val2a - M) vs H_6 (gain = val1 - M)!
    print(f"\nCRITICAL COMPARISON (zero cross-hits, same total h=10):")
    print(f"  H_6 gain = {val1 - M:.6f}  vs  V_2 gain = {val2a - M:.6f}  (ratio = {(val2a - M)/(val1 - M):.4f}x !!)")

if __name__ == "__main__":
    main()
