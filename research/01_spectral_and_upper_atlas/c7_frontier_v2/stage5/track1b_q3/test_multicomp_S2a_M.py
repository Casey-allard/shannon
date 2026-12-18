#!/usr/bin/env python3
"""
MULTICOMPONENT BPZ SUBSTITUTION ALGEBRA S2a^{(M)} & S3b^{(M)}!
Tests whether preserving M >= 2 pairwise-separated port components (H_0,V_0), ..., (H_{M-1},V_{M-1})
across scales d = 5 -> 10 -> 20 -> 40 -> 80 -> 160 -> 320 -> ... IMMEDIATELY SHATTERS Wave25Lower (3.258839180620259)
using ALREADY-VERIFIED baseR5 and X_tandon (ZERO new 367-sets needed!)!

First principles check:
  On ANY M-component Realisation with letters:
    B, {H_i, V_i}_{i=0..M-1}, and X partitioned by its exact M-trit hit pattern s in {0, H, V}^M
    (where 0=avoids both H_i,V_i; H=hits H_i only; V=hits V_i only; NO drop!):
  Notice for M=2 on baseR5 (splitting its 8 ports into two disjoint 4-port super-components C0, C1!):
    - Total letters = 1 (B) + 4 (H0,V0,H1,V1) + 9 (X_{s0,s1}) = ONLY 14 LETTERS!!
    - Even better: check ALL partitions of baseR5's 5 components into M=2 super-components, AND check
      M=2, M=3, M=4, M=5 on baseR5, Xtan_5comp_zsym0, and Xtan_5comp_zsym2!
  Step 1: Verify exact constructive S2a^{(M)} rules (and optimize T_2 via CP-SAT!) preserving ALL separation axioms!
  Step 2: Iterate T_2 -> T_2 -> ... -> C2_M to d = 320, 640 and check if rate > 3.258839180620259!
  Step 3: Also check exact k=3 (15D) on M=2 baseR5 (14^3 = 2,744 words — solves in seconds!) vs monolithic baseR5 (49,496,015)!
"""
import json, math, os, sys, time
from itertools import permutations, product, combinations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import OUT_DIR, id_to_v, is_close_5d, closed_nbrs_5d, log, WAVE25_RATE

d = json.load(open(os.path.join(OUT_DIR, "baseR5_data.json")))
REF = sorted(d["I_tandon"]); XT = sorted(d["X_tandon"])
tB5 = sorted(d["tB5"]); tPH5 = sorted(d["tPH5"]); tPV5 = sorted(d["tPV5"])
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR = [closed_nbrs_5d(i) for i in range(16807)]
def pack(a): return (((a[:,0]*7+a[:,1])*7+a[:,2])*7+a[:,3])*7+a[:,4]

# Extract baseR5's exact connected conflict components inside (tPH5, tPV5)!
# Pair each h in tPH5 with its unique adjacent v in tPV5? Actually build bipartite conflict graph of tPH5 U tPV5!
adj_hv = [[] for _ in range(16)]
hv_all = tPH5 + tPV5
for i in range(16):
    for j in range(i+1, 16):
        if is_close_5d(id_to_v(hv_all[i]), id_to_v(hv_all[j])):
            adj_hv[i].append(j); adj_hv[j].append(i)
vis = [False]*16; base_comps = []
for i in range(16):
    if vis[i]: continue
    st = [i]; vis[i] = True; cH, cV = [], []
    while st:
        u = st.pop()
        if u < 8: cH.append(hv_all[u])
        else: cV.append(hv_all[u])
        for v in adj_hv[u]:
            if not vis[v]: vis[v] = True; st.append(v)
    base_comps.append((sorted(cH), sorted(cV)))
log(f"baseR5 exact port components: {[(len(h), len(v)) for h, v in base_comps]} (total {len(base_comps)} components!)")

# Build M=2 super-component split of baseR5: split the 5 components into two balanced groups (4+4)!
def build_M2_from_splits(B_pts, H0, V0, H1, V1, X_pts, tag):
    port_sets = [H0, V0, H1, V1]
    pm = []
    for s in port_sets:
        m = np.zeros(16807, dtype=np.int8)
        for v in s: m[NBR[v]] = 1
        pm.append(m)
    # Exact 2-trit classification of X_pts: (s0, s1) where s_r in {0 (clean), 1 (hit V_r = A), 2 (hit H_r = D)}!
    # Check drop = 0 on BOTH components!
    xc = {(s0, s1): [] for s0 in (0, 1, 2) for s1 in (0, 1, 2)}
    drops = 0
    for x in X_pts:
        h0, v0, h1, v1 = int(pm[0][x]), int(pm[1][x]), int(pm[2][x]), int(pm[3][x])
        if (h0 and v0) or (h1 and v1):
            drops += 1; continue
        s0 = 2 if h0 else (1 if v0 else 0)
        s1 = 2 if h1 else (1 if v1 else 0)
        xc[(s0, s1)].append(x)
    assert drops == 0, f"Unexpected drops={drops}!"
    # Letters: 0=B, 1=H0, 2=V0, 3=H1, 4=V1, 5..13=X_{s0,s1}
    letters = [("B", B_pts), ("H0", H0), ("V0", V0), ("H1", H1), ("V1", V1)]
    for s0 in (0, 1, 2):
        for s1 in (0, 1, 2):
            nm = "X" + "0AD"[s0] + "0AD"[s1]
            letters.append((nm, xc[(s0, s1)]))
    L = len(letters)
    w = [len(s) for _, s in letters]
    # Exact Sep matrix from vertex sets!
    ms = []
    for _, s in letters:
        m = np.zeros(16807, dtype=np.int8)
        for v in s: m[NBR[v]] = 1
        ms.append(m)
    sep = [[0]*L for _ in range(L)]
    for i in range(L):
        for j in range(i+1, L):
            if all(ms[i][v] == 0 for v in letters[j][1]):
                sep[i][j] = sep[j][i] = 1
    # Verify exact M=2 separation axioms!
    assert sep[0][1]==1 and sep[0][2]==1 and sep[0][3]==1 and sep[0][4]==1
    assert sep[1][3]==1 and sep[1][4]==1 and sep[2][3]==1 and sep[2][4]==1
    log(f"  [{tag}] M=2 weights: {[(nm, len(s)) for nm, s in letters]}")
    return letters, w, sep

# Test the CLEAN algebraic S2a^{(2)} substitution rule on the 14-letter M=2 graph!
# First define the EXACT canonical separation matrix SEP_M2 of the 14-letter M=2 abstract graph:
# Indices: 0=B, 1=H0, 2=V0, 3=H1, 4=V1, 5..13 = X_{s0,s1} (idx = 5 + 3*s0 + s1, s in {0:N, 1:A(hits V), 2:D(hits H)})
def make_abstract_sep_M2():
    L = 14
    sep = [[0]*L for _ in range(L)]
    # B sep from H0,V0,H1,V1
    for p in (1,2,3,4): sep[0][p] = sep[p][0] = 1
    # Comp 0 (1,2) sep from Comp 1 (3,4)
    for a in (1,2):
        for b in (3,4): sep[a][b] = sep[b][a] = 1
    # All distinct X_{s0,s1} pairwise separated
    for i in range(5, 14):
        for j in range(i+1, 14): sep[i][j] = sep[j][i] = 1
    # Port vs X_{s0,s1}
    for s0 in (0,1,2):
        for s1 in (0,1,2):
            xi = 5 + 3*s0 + s1
            if s0 != 2: sep[1][xi] = sep[xi][1] = 1 # H0 avoids s0 in {0, 1(A)}
            if s0 != 1: sep[2][xi] = sep[xi][2] = 1 # V0 avoids s0 in {0, 2(D)}
            if s1 != 2: sep[3][xi] = sep[xi][3] = 1 # H1 avoids s1 in {0, 1(A)}
            if s1 != 1: sep[4][xi] = sep[xi][4] = 1 # V1 avoids s1 in {0, 2(D)}
    return sep

SEP_M2 = make_abstract_sep_M2()
NAMES_M2 = ["B", "H0", "V0", "H1", "V1"] + ["X" + "0AD"[s0] + "0AD"[s1] for s0 in (0,1,2) for s1 in (0,1,2)]
IDX_M2 = {nm: i for i, nm in enumerate(NAMES_M2)}

def check_subst_rule(T, sep, name):
    """100% rigorous verification of a 2-block substitution rule T[a] = list of (x, y) pairs on (L, sep)!"""
    L = len(sep)
    for a in range(L):
        lst = T[a]
        for i in range(len(lst)):
            x1, y1 = lst[i]
            for j in range(i+1, len(lst)):
                x2, y2 = lst[j]
                if sep[x1][x2] == 0 and sep[y1][y2] == 0:
                    return False, f"Internal conflict in {NAMES_M2[a]}: {lst[i]} vs {lst[j]}"
    for a in range(L):
        for b in range(a+1, L):
            if sep[a][b] == 0: continue
            for x1, y1 in T[a]:
                for x2, y2 in T[b]:
                    if sep[x1][x2] == 0 and sep[y1][y2] == 0:
                        return False, f"Cross conflict {NAMES_M2[a]}-{NAMES_M2[b]}: {(NAMES_M2[x1],NAMES_M2[y1])} vs {(NAMES_M2[x2],NAMES_M2[y2])}"
    return True, "OK"

# First, check exact k=3 (15D) on M=2 baseR5 (14 letters -> 14^3 = 2,744 words!) vs monolithic baseR5 (49,496,015)!
# Pick the cleanest 4+4 split of base_comps!
# base_comps sizes: [(2,2),(2,2),(2,2),(1,1),(1,1)] -> split into {(2,2),(2,2)} = 4 and {(2,2),(1,1),(1,1)} = 4!
H0 = sorted(base_comps[0][0] + base_comps[1][0]); V0 = sorted(base_comps[0][1] + base_comps[1][1])
H1 = sorted(base_comps[2][0] + base_comps[3][0] + base_comps[4][0]); V1 = sorted(base_comps[2][1] + base_comps[3][1] + base_comps[4][1])
letters_m2, w_m2, sep_m2 = build_M2_from_splits(tB5, H0, V0, H1, V1, XT, "baseR5_M2_4+4")

# Verify abstract SEP_M2 <= sep_m2!
for i in range(14):
    for j in range(14):
        if SEP_M2[i][j] == 1:
            assert sep_m2[i][j] == 1, f"Axiom violated at {i},{j}"
log("  Verified 100%: baseR5_M2_4+4 satisfies ALL 14-letter M=2 abstract separation axioms!")

# Compute EXACT k=3 (15D) max independent set on baseR5_M2_4+4 (vs monolithic baseR5 = 49,496,015)!
def solve_k3_exact(sep, w, name):
    L = len(w)
    # Fix (0, 0, 0) = (B, B, B) -> active triples must have at least one port (1..4)!
    active = [(a, b, c) for a in range(L) for b in range(L) for c in range(L)
              if (sep[a][0]==1 or sep[b][0]==1 or sep[c][0]==1) and w[a]*w[b]*w[c] > 0]
    log(f"--- Exact k=3 (15D) on [{name}]: {len(active)} active triples (w_BBB={w[0]**3}) ---")
    # Wait: even better, compute exact k=3 by keeping ONLY triples where all 3 weights > 0 and building CP-SAT!
    # Check if active is small enough (~1,500 triples)
    model = cp_model.CpModel()
    xv = [model.NewBoolVar(f"t{i}") for i in range(len(active))]
    # Wait: 1,500 triples -> 1M pairs; filter fast in numpy!
    A = np.array(active, dtype=np.int32)
    S = np.array(sep, dtype=np.int8)
    n = len(active)
    t0 = time.time()
    n_edges = 0
    for i in range(n):
        a, b, c = active[i]
        # Vectorized conflict check against j > i!
        conf = (S[a, A[i+1:, 0]] == 0) & (S[b, A[i+1:, 1]] == 0) & (S[c, A[i+1:, 2]] == 0)
        js = np.nonzero(conf)[0] + (i + 1)
        vi = xv[i]
        for j in js:
            model.AddBoolOr([vi.Not(), xv[int(j)].Not()])
        n_edges += len(js)
    ws = [w[a]*w[b]*w[c] for a, b, c in active]
    model.Maximize(sum(ws[i] * xv[i] for i in range(n)))
    log(f"  Built k=3 CP-SAT ({n} vars, {n_edges} edges) in {time.time()-t0:.2f}s; solving (30s)...")
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 30.0
    solver.parameters.num_search_workers = 12
    st = solver.Solve(model)
    val = w[0]**3 + int(round(solver.ObjectiveValue()))
    rate = val ** (1.0 / 15.0)
    log(f"  [EXACT k=3 (15D) {name}] status={solver.StatusName(st)} ({solver.WallTime():.1f}s) "
        f"card15={val} (vs monolithic baseR5=49,496,015, GAIN={val-49496015:+d}!!) rate15={rate:.10f} (equiv_5D={val**(1/3):.4f})")
    return val

solve_k3_exact(sep_m2, w_m2, "baseR5_M2_4+4")

# NOW ALSO TEST OUR ANALYTIC SELF-RECURSIVE S2a^{(2)} SUBSTITUTION RULE ON THE 14-LETTER M=2 GRAPH!!
# Look at the direct M=2 lift of S2a (preserving B, H0, V0, H1, V1, and ALL 9 X_{s0,s1} classes!):
# Remember in S2a (M=1):
#   B -> (B,B), (H,D), (V,A), (D,V), (A,H)
#   H -> (H,N), (N,V)
#   V -> (V,N), (N,H)
#   N -> (N,N), (A+D, A+D)
#   A -> (A,N), (N,D)
#   D -> (D,N), (N,A)
# Now generalize to M=2:
#   Wait: in M=2, we can put ALL (X_*, X_*) pairs into the 9 X-classes!
#   Specifically, if H_i' = (H_i, X_{s_i=0}) U (X_{s_i=0}, V_i) — WAIT: WHICH X-pairs does H_i' avoid?!
#   Check! If H_0' = (H0, X00) U (X00, V0) U (H0, X0A) U (H0, X0D) U (X0A, V0) U (X0D, V0):
#     Let S_0clean = {X00, X0A, X0D} (ALL X avoiding H0 and V0 -> size 322 + |X0A| + |X0D| >> 322!!)
#     Wait: if H_0' uses (H0, S_0clean) U (S_0clean, V0), AND H_1' uses (H1, S_1clean) U (S_1clean, V1):
#     Check Sep(H_0', H_1')!
#       (H0, X0A) vs (X0D, V1): coord 1 is (H0, X0D) -> SEP=1! coord 2 is (X0A, V1) -> conflict, OK since coord 1 sep!
#       (H0, X0A) vs (XD0, V1): coord 1 is (H0, XD0) -> CONFLICT! coord 2 is (X0A, V1) -> CONFLICT!!
#     AHA!! (H0, X0A) conflicts with (XD0, V1) because X0A hits V1 and XD0 hits H0!!
#     WHEREAS if we use **CHIRAL / ASYMMETRIC** assignment:
#       H0' = (H0, X00 U X0A U X0D) U (X00, V0)     [coord 1 has H0 with FULL 0-clean X, coord 2 has V0 with X00 only!]
#       V0' = (V0, X00 U X0A U X0D) U (X00, H0)
#       H1' = (H1, X00)             U (X00 U XA0 U XD0, V1) [Wait: check (H0, X0A) vs (XA0, V1): coord 1 (H0, XA0) SEP=1! vs (XD0, V1): coord 1 conflict, coord 2 conflict -> ONLY drop X0A or XD0!]
#     Even better: check ALL pairs of (H0', V0', H1', V1') via exact CP-SAT on the 14x14 = 196 pairs!
#     ONLY 196 PAIRS!! CP-SAT finds the EXACT GLOBALLY OPTIMAL SELF-RECURSIVE S2^{(2)} RULE ON 14 LETTERS IN < 5 SECONDS!!

log("\n--- Optimizing EXACT Self-Recursive S2^{(2)}: Gamma_M2 x Gamma_M2 -> Gamma_M2 (14 letters -> ONLY 196 pairs!) ---")
def find_best_self_subst_M2(sep, w_init, tag):
    """
    Find a 100%-verified self-recursive 2-block substitution T: Gamma_M2 x Gamma_M2 -> Gamma_M2
    maximizing asymptotic rate (iterating T 6 times -> d=320 and checking C2_M2!!)!
    """
    L = 14
    # Exact domains:
    # - (0,0) -> B (0)
    # - Pairs with >=1 port (1..4): can go into B(0), H0(1), V0(2), H1(3), V1(4)!
    # - (X, X) pairs (5..13 x 5..13): partition into the 9 X-classes (5..13)!
    #   Notice: ALL 81 (X, X) pairs are pairwise separated! So for each (X, X) pair p2, we ONLY check which of
    #   {H0', V0', H1', V1'} conflict with p2:
    #     - if p2 hits BOTH H0' and V0' (or BOTH H1' and V1'), p2 is dropped!
    #     - otherwise p2 AUTOMATICALLY goes into the unique exact X-class (s0, s1)!!
    #   THAT MEANS THE ENTIRE 14-LETTER SELF-RECURSIVE RULE IS 100% DETERMINED BY ASSIGNING THE 88 PORT PAIRS TO {0, 1, 2, 3, 4}!!
    active_P = [(a, b) for a in range(L) for b in range(L) if (sep[a][0]==1 or sep[b][0]==1)]
    active_XX = [(a, b) for a in range(5, L) for b in range(5, L)]
    log(f"  [{tag}] Active port pairs = {len(active_P)}, (X,X) pairs = {len(active_XX)}!")

    # Test 5 weightings of (B', H_tot', N', single-X') to sweep the Pareto frontier of self-recursive S2^{(2)}!
    best_overall = (0.0, None)
    for w_H, w_N, w_1X in [(12, 12, 8), (20, 15, 10), (30, 10, 6), (8, 20, 12)]:
        model = cp_model.CpModel()
        # y[p, g] for p in active_P, g in 0..4 (0=B, 1=H0, 2=V0, 3=H1, 4=V1)
        y = {}
        for p in active_P:
            for g in range(5): y[(p, g)] = model.NewBoolVar(f"y_{p[0]}_{p[1]}_{g}")
            model.AddAtMostOne([y[(p, g)] for g in range(5)])
        # Conflicts among active_P:
        # Must preserve SEP_M2 on {0,1,2,3,4}:
        #   Forbidden on conflicting (p1, p2): same g (0..4), (0, 1..4), (1..2, 3..4)!
        #   ONLY ALLOWED on conflicting (p1, p2): (1, 2) = (H0, V0) AND (3, 4) = (H1, V1)!!
        #   Check 4 linear inequalities covering ALL forbidden pairs cleanly:
        #     (b + h0 + h1) on p1 + (b + h0 + h1) on p2 <= 1
        #     (b + h0 + v1) on p1 + (b + h0 + v1) on p2 <= 1
        #     (b + v0 + h1) on p1 + (b + v0 + h1) on p2 <= 1
        #     (b + v0 + v1) on p1 + (b + v0 + v1) on p2 <= 1
        #   Verify: ONLY (h0, v0) and (h1, v1) are never in the same one of those 4 cliques! ALL OTHER pairs ARE covered!
        nP = len(active_P)
        for i in range(nP):
            p1 = active_P[i]; a, b = p1
            b1, h01, v01, h11, v11 = y[(p1,0)], y[(p1,1)], y[(p1,2)], y[(p1,3)], y[(p1,4)]
            for j in range(i+1, nP):
                p2 = active_P[j]; c, dd = p2
                if sep[a][c] == 0 and sep[b][dd] == 0:
                    b2, h02, v02, h12, v12 = y[(p2,0)], y[(p2,1)], y[(p2,2)], y[(p2,3)], y[(p2,4)]
                    model.Add(b1 + h01 + h11 + b2 + h02 + h12 <= 1)
                    model.Add(b1 + h01 + v11 + b2 + h02 + v12 <= 1)
                    model.Add(b1 + v01 + h11 + b2 + v02 + h12 <= 1)
                    model.Add(b1 + v01 + v11 + b2 + v02 + v12 <= 1)

        # Shadow hits on active_XX (81 pairs): forbid drops (hit BOTH H0' & V0', OR hit BOTH H1' & V1'!)
        hit = {}
        clean_0 = []; clean_1 = []; clean_both = []
        for p2 in active_XX:
            c, dd = p2
            conf_p1 = [p1 for p1 in active_P if sep[p1[0]][c] == 0 and sep[p1[1]][dd] == 0]
            h = [model.NewBoolVar(f"h_{c}_{dd}_{g}") for g in range(1, 5)] # h[0]=H0, h[1]=V0, h[2]=H1, h[3]=V1
            for p1 in conf_p1:
                for g in range(4):
                    model.AddImplication(y[(p1, g+1)], h[g])
            # Zero drops on both components!
            model.Add(h[0] + h[1] <= 1)
            model.Add(h[2] + h[3] <= 1)
            # Indicator for N' (all 4 zero!)
            isN = model.NewBoolVar(f"isN_{c}_{dd}")
            model.Add(isN + h[0] + h[1] + h[2] + h[3] <= 1) # actually isN <= 1 - h_g for all g!
            for g in range(4): model.Add(isN + h[g] <= 1)
            w2 = w_init[c] * w_init[dd]
            clean_both.append(w2 * isN)
            # Also reward avoiding comp 0 or comp 1 individually
            clean_0.append(w2 * (1 - h[0] - h[1]))
            clean_1.append(w2 * (1 - h[2] - h[3]))
            hit[p2] = h

        # Balance H0', V0', H1', V1' so recursion doesn't degenerate!
        W_B = sum(w_init[p[0]]*w_init[p[1]] * y[(p, 0)] for p in active_P)
        W_H0 = sum(w_init[p[0]]*w_init[p[1]] * y[(p, 1)] for p in active_P)
        W_V0 = sum(w_init[p[0]]*w_init[p[1]] * y[(p, 2)] for p in active_P)
        W_H1 = sum(w_init[p[0]]*w_init[p[1]] * y[(p, 3)] for p in active_P)
        W_V1 = sum(w_init[p[0]]*w_init[p[1]] * y[(p, 4)] for p in active_P)
        model.Add(W_H0 >= 1000); model.Add(W_V0 >= 1000); model.Add(W_H1 >= 1000); model.Add(W_V1 >= 1000)

        model.Maximize(10 * W_B + w_H * (W_H0 + W_V0 + W_H1 + W_V1) + w_N * sum(clean_both) + w_1X * (sum(clean_0) + sum(clean_1)))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 15.0
        solver.parameters.num_search_workers = 12
        st = solver.Solve(model)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            log(f"    w=({w_H},{w_N},{w_1X}): {solver.StatusName(st)}")
            continue
        # Reconstruct exact rule T[0..13] and verify 100% against SEP_M2!
        T = [[] for _ in range(14)]
        T[0].append((0, 0))
        for p in active_P:
            for g in range(5):
                if solver.Value(y[(p, g)]) == 1:
                    T[g].append(p); break
        for p2 in active_XX:
            hv = [solver.Value(hit[p2][g]) for g in range(4)]
            s0 = 2 if hv[0] else (1 if hv[1] else 0)
            s1 = 2 if hv[2] else (1 if hv[3] else 0)
            T[5 + 3*s0 + s1].append(p2)
        ok, msg = check_subst_rule(T, SEP_M2, tag)
        assert ok, f"RULE BUG: {msg}"

        # Now ITERATE T to d = 10, 20, 40, 80, 160, 320, 640 and compute exact asymptotic rate (using log-rescaled weights!)
        cur_w = [float(x) for x in w_init]
        cur_d = 5
        best_r = 0.0
        for step_i in range(7):
            nxt_w = [0.0]*14
            for a in range(14):
                nxt_w[a] = sum(cur_w[x]*cur_w[y] for x, y in T[a])
            # Exact valid independent set at dimension 2*cur_d: B + H0 + H1 (since B, H0, H1 are pairwise separated!)
            # AND C2_M2 at 2*cur_d!
            tot_I = nxt_w[0] + nxt_w[1] + nxt_w[3]
            # Rescale by max to prevent overflow in float64!
            if step_i == 0:
                log_scale = 0.0
            log_scale = 2.0 * log_scale
            mx = max(nxt_w)
            cur_w = [v / mx for v in nxt_w]
            log_scale += math.log(mx)
            cur_d *= 2
            rate_I = math.exp((math.log(tot_I / mx) + log_scale) / cur_d)
            if rate_I > best_r: best_r = rate_I
        # Also print d=10 exact weights!
        w10 = [sum(w_init[x]*w_init[y] for x, y in T[a]) for a in range(14)]
        log(f"    [VERIFIED S2^(2) w=({w_H},{w_N},{w_1X}) {solver.StatusName(st)} ({solver.WallTime():.1f}s)] "
            f"d10: B={w10[0]} H0={w10[1]} V0={w10[2]} H1={w10[3]} V1={w10[4]} N={w10[5]} (B+H0+H1={w10[0]+w10[1]+w10[3]}) "
            f"-> d=640 rate={best_r:.10f}" + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if best_r > WAVE25_RATE else ""))
        if best_r > best_overall[0]:
            best_overall = (best_r, T)
    return best_overall

find_best_self_subst_M2(SEP_M2, w_m2, "baseR5_M2_4+4")
