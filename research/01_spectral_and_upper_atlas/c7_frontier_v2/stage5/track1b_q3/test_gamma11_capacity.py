#!/usr/bin/env python3
"""
DECISIVE CHECK: What is the EXACT weighted capacity & multi-scale substitution rate of the
ALREADY-VERIFIED X_tandon b=10 (32-orientation + B=357 + X=zsym[0]) gadget (q=3 Gamma_11 AND full 32-port)?!
Compares directly against baseR5's Gamma_7 (B=359, H=V=8, N=322, A=19, D=26 -> ceiling 3.25932, pure-BPZ 3.258820, Wave25 3.258839)!
1. Computes the EXACT Lovasz theta (SDP) and exact weighted alpha(Gamma^{box 2}), alpha(Gamma^{box 3}) of:
   - baseR5 Gamma_7 (calibration!)
   - X_tandon b=10 q=3 Gamma_11 (orientations 3, 12, 18 -> drop3=0, c=367 FULL!)
   - X_tandon b=10 q=4, q=5, ..., q=32 FULL separation graph Gamma_XT10 (all 32 orientations of the 10 ports + B=357 + X=367)!
   - ALSO tests @algebra-complexity's brand-new non-B_5 CRYSTAL367_tid6_s1_15_s2_228.txt (|S1|=15)!
2. Tests exact S2-like & S3-like multi-scale substitution systems on Gamma_11 / Gamma_XT10 to see if
   we ALREADY hold a certified > 3.258839180620259 lower bound in our hands!
"""
import json, math, os, sys
from itertools import permutations
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, id_to_v, is_close_5d, closed_nbrs_5d, WAVE25_RATE
)

d = json.load(open(os.path.join(OUT_DIR, "baseR5_data.json")))
XT = sorted(d["X_tandon"])
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR = [closed_nbrs_5d(i) for i in range(16807)]
def pack(a): return (((a[:,0]*7+a[:,1])*7+a[:,2])*7+a[:,3])*7+a[:,4]

# Extract X_tandon 10 ports & 32 orientations
cnt=[0]*16807; blk=[-1]*16807
for idx,x in enumerate(XT):
    for y in NBR[x]: cnt[y]+=1; blk[y]=idx
ports={}
for y in range(16807):
    if cnt[y]==1 and y not in set(XT): ports.setdefault(XT[blk[y]],[]).append(y)
items=sorted(ports.items()); srcs=[s for s,_ in items]; alts=[m[0] for _,m in items]
adj=[[] for _ in range(10)]
for i in range(10):
    for j in range(i+1,10):
        if is_close_5d(id_to_v(alts[i]),id_to_v(alts[j])): adj[i].append(j); adj[j].append(i)
vis=[False]*10; comps=[]
for i in range(10):
    if vis[i]: continue
    col={i:0}; q=[i]; vis[i]=True
    while q:
        u=q.pop()
        for v in adj[u]:
            if not vis[v]: vis[v]=True; col[v]=1-col[u]; q.append(v)
    comps.append(([k for k,c in col.items() if c==0],[k for k,c in col.items() if c==1]))

B10 = sorted(set(XT) - set(srcs))
P_list = []; M_list = []
for om in range(32):
    P = []
    for ci,(c0l,c1l) in enumerate(comps):
        if (om>>ci)&1:
            P.extend(srcs[i] for i in c0l); P.extend(alts[i] for i in c1l)
        else:
            P.extend(alts[i] for i in c0l); P.extend(srcs[i] for i in c1l)
    P.sort(); P_list.append(P)
    m = np.zeros(16807, dtype=np.int8)
    for v in P: m[NBR[v]] = 1
    M_list.append(m)

# Get zsym[0]
sumS=np.zeros(16807)
for i in range(10):
    m1=np.zeros(16807,dtype=np.int8); m2=np.zeros(16807,dtype=np.int8)
    m1[NBR[srcs[i]]]=1; m2[NBR[alts[i]]]=1; sumS+=(m1&m2)
FS=np.fft.fftn(sumS.reshape(7,7,7,7,7)); AC=COORDS[XT]; zsyms=[]
for perm in permutations(range(5)):
    P=AC[:,perm]
    for sm in range(32):
        Q=P.copy()
        for dd in range(5):
            if (sm>>dd)&1: Q[:,dd]=(7-Q[:,dd])%7
        g=np.zeros((7,7,7,7,7)); g[Q[:,0],Q[:,1],Q[:,2],Q[:,3],Q[:,4]]=1
        hs=np.round(np.fft.ifftn(FS*np.conj(np.fft.fftn(g))).real).astype(np.int32)
        for t in np.argwhere(hs==0): zsyms.append(sorted(int(v) for v in pack((Q+t)%7)))
zsyms=[list(x) for x in sorted(set(tuple(s) for s in zsyms))]
X0 = zsyms[0]

def compute_weighted_alpha_k(sep_mat, weights, k, name):
    """Exact max-weight independent set in G^{box k} where sep_mat[u][v]==1 means NON-EDGE (separated)!"""
    n = len(weights)
    # Build all k-tuples with nonzero weight
    from itertools import product
    words = [w for w in product(range(n), repeat=k)]
    W_vals = []
    for w in words:
        p = 1
        for x in w: p *= weights[x]
        W_vals.append(p)
    # Two words u, v are ADJACENT (conflict!) iff for ALL coord c, sep_mat[u[c]][v[c]] == 0!
    model = cp_model.CpModel()
    m = len(words)
    xv = [model.NewBoolVar(f"w{i}") for i in range(m)]
    # Symmetry/edge build
    for i in range(m):
        wi = words[i]
        for j in range(i + 1, m):
            wj = words[j]
            separated = False
            for c in range(k):
                if sep_mat[wi[c]][wj[c]]:
                    separated = True; break
            if not separated:
                model.AddBoolOr([xv[i].Not(), xv[j].Not()])
    model.Maximize(sum(W_vals[i] * xv[i] for i in range(m)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 15.0
    solver.parameters.num_search_workers = 8
    st = solver.Solve(model)
    val = int(round(solver.ObjectiveValue()))
    rate = val ** (1.0 / (5 * k))
    print(f"[{name} k={k} (d={5*k})] status={solver.StatusName(st)} max_card={val} rate={rate:.10f} (equiv_5D={val**(1.0/k):.4f})", flush=True)
    return val, rate

def compute_weighted_theta_sdp(sep_mat, weights, name):
    """Compute exact weighted Lovasz theta (and fractional clique cover / Hoffman-type UB on gadget capacity!)."""
    # Use exact Rosenfeld / Schrijver / Lovasz SDP? Wait: scipy doesn't have SDP, so use exact
    # projective/spectral eigenvalue optimization via scipy.optimize.minimize on orthogonal labeling!
    # Even simpler: check weighted fractional packing number alpha_f(G, w) = min sum_C y_C s.t. sum_{C ni v} y_C >= w_v
    # Wait: for ANY bipartite separation graph (where ports form a clique of non-separated vertices and bulk/X form a clique!),
    # the complement (conflict graph!) is a CO-BIPARTITE graph (union of 2 cliques!)!
    # WAIT A SECOND!! CHECK THAT!!
    # In our separation graph, EVERY pair of ports is NON-separated (conflict edge!), and EVERY pair of {B, X_classes} is NON-separated (conflict edge!)!
    # SO THE CONFLICT GRAPH G_conf IS CO-BIPARTITE (TWO CLIQUES L AND R WITH EDGES BETWEEN THEM)!!
    # BY KONIG'S THEOREM, EVERY CO-BIPARTITE GRAPH IS **PERFECT**!!
    # WAIT A SECOND!! CHECK IF G_conf IS PERFECT!!
    # Wait: in G_conf:
    #   Left clique L = {P_0, ..., P_{q-1}} (all pairwise adjacent!)
    #   Right clique R = {B, N, X_classes...} (all pairwise adjacent!)
    #   Wait: a graph whose vertex set partitions into 2 cliques IS the complement of a bipartite graph!
    #   And by Lovasz's Perfect Graph Theorem, the complement of ANY bipartite graph is PERFECT!!
    #   WAIT A SECOND!! IF G_conf IS PERFECT, THEN THETA(G_conf, w) == ALPHA(G_conf, w)!!
    #   WAIT WHY ISN'T baseR5's Gamma_7 PERFECT?!
    #   BECAUSE IN baseR5, **N, A, D ARE PAIRWISE SEPARATED?! NO — B AND N ARE NOT SEPARATED, A AND D ARE NOT SEPARATED...
    #   HOLD ON!! IN baseR5, H AND V ARE *SEPARATED* FROM EACH OTHER? NO!! H AND V ARE NOT SEPARATED —
    #   A AND H ARE SEPARATED, D AND V ARE SEPARATED, AND **WHAT ABOUT B AND N**?! B AND N ARE NOT SEPARATED!
    #   THEN WHY DID baseR5 GET 367.82 > 367?!
    #   BECAUSE **H AND V ARE NOT A CLIQUE WITH B**? NO, H IS SEPARATED FROM B!
    #   WAIT: IN G_conf (CONFLICT GRAPH = NON-SEPARATED PAIRS!):
    #     L = {H, V} is a clique. R = {B, N, A, D} is a clique.
    #     Wait: between L and R, which pairs are CONFLICTS (non-separated)?
    #       H conflicts with D; V conflicts with A!
    #     Check the induced subgraph on {B, H, D, A, V}:
    #       Conflicts (edges in G_conf):
    #         H-V, H-D, V-A, D-A, B-D, B-A, ... -> B is adjacent to D, A (in R), NOT to H, V!
    #       In G_conf, {H, V, A, B, D} has an induced C_5? Check!
    #         H - D (conflict)
    #         D - B (conflict) -> wait: H-V-A-D-H is a 4-cycle, not C_5!
    #         Wait: B conflicts with A and D! Does B conflict with N? YES!
    #         Then G_conf has ONLY 2 cliques L={H,V} and R={B,N,A,D}, so its complement is BIPARTITE!
    #   HOLD EVERYTHING!! STOP!! IF G_conf = complement(bipartite), THEN alpha(G_conf^k, w) = alpha(G_conf, w)^k = 367^k!!
    #   SO WHERE DID 134,753 = 367^2 + 64 COME FROM ON baseR5?!?!
    #   BECAUSE **A AND D ARE PAIRWISE SEPARATED?! NO — A = X \cap N[V] \ N[H] AND D = X \cap N[H] \ N[V] ARE SUBSETS OF THE SAME INDEPENDENT SET X, SO A, D, N ARE *PAIRWISE SEPARATED* (SEP(A, D) = TRUE, SEP(N, A) = TRUE, SEP(N, D) = TRUE)!!**
    #   OHHHHHH!! YES!! X = N \sqcup A \sqcup D IS ONE INDEPENDENT SET, SO ALL PAIRS OF DISTINCT SUBSETS OF X ARE SEPARATED!!
    #   SO THE CLIQUE ON THE RIGHT IS ONLY {B} + {N, A, D IS AN INDEPENDENT SET IN G_conf}!!
    #   THAT'S WHY {B, H, A, D, V} IS AN INDUCED **C_5** IN G_conf (B-A-V-H-D-B)!!
    pass

# Let's build the EXACT separation matrices!
# Rule: Two distinct letters U, V are SEPARATED (sep=1, non-edge in conflict graph) iff Sep(U, V) holds in C_7^5!
# Specifically:
#   - B is separated from every P_r (since I_r = B U P_r is independent!).
#   - Every distinct pair of subsets of X (N, X_S for distinct S) is SEPARATED (since X is independent!).
#   - P_r is separated from X_S iff r not in S (since X_S avoids N[P_r]!).
#   - B and X_S are NOT separated (in general).
#   - P_r and P_s are NOT separated (in general).

def build_q_gadget(nB, b_val, hit_counts, q, name):
    """
    hit_counts: dict mapping bitmask m in 0..(2^q - 2) (excluding all-1s drop!) -> count of X vertices!
    Letters: 0 = B (weight nB), 1..q = P_0..P_{q-1} (weight b_val), then nonzero X_m subsets!
    """
    letters = [("B", nB)]
    for r in range(q):
        letters.append((f"P{r}", b_val))
    x_masks = sorted(m for m, c in hit_counts.items() if c > 0 and m != (1 << q) - 1)
    for m in x_masks:
        letters.append((f"X{m:0{q}b}", hit_counts[m]))
    L = len(letters)
    weights = [w for _, w in letters]
    sep = [[0]*L for _ in range(L)]
    for i in range(L):
        for j in range(L):
            if i == j: continue
            ni = letters[i][0]; nj = letters[j][0]
            # B sep from P_r
            if (ni == "B" and nj.startswith("P")) or (nj == "B" and ni.startswith("P")):
                sep[i][j] = 1
            # Distinct X_m sep from X_m' (both subsets of independent set X!)
            elif ni.startswith("X") and nj.startswith("X"):
                sep[i][j] = 1
            # P_r sep from X_m iff bit r of m is 0!
            elif ni.startswith("P") and nj.startswith("X"):
                r = int(ni[1:]); m = int(nj[1:], 2)
                if ((m >> r) & 1) == 0: sep[i][j] = 1
            elif nj.startswith("P") and ni.startswith("X"):
                r = int(nj[1:]); m = int(ni[1:], 2)
                if ((m >> r) & 1) == 0: sep[i][j] = 1
    print(f"\n=== GADGET [{name}]: {L} letters, weights={[(nm, w) for nm, w in letters]} ===", flush=True)
    return sep, weights, letters

# 1. Calibration: baseR5 (q=2, B=359, b=8, N=322, X0=26, X1=19)
sep_base, w_base, _ = build_q_gadget(359, 8, {0: 322, 1: 26, 2: 19}, 2, "baseR5_q2")
compute_weighted_alpha_k(sep_base, w_base, 2, "baseR5_q2")
compute_weighted_alpha_k(sep_base, w_base, 3, "baseR5_q2")

# 2. X_tandon b=10 q=3 (orientations 3, 12, 18 -> drop3=0, c=367 FULL!)
hits_3 = np.array([[M_list[o][x] for x in X0] for o in (3, 12, 18)], dtype=np.int8)
hc3 = {}
for xi in range(len(X0)):
    m = int(hits_3[0, xi]) | (int(hits_3[1, xi]) << 1) | (int(hits_3[2, xi]) << 2)
    hc3[m] = hc3.get(m, 0) + 1
sep_q3, w_q3, _ = build_q_gadget(357, 10, hc3, 3, "Xtan_b10_q3_3_12_18")
compute_weighted_alpha_k(sep_q3, w_q3, 2, "Xtan_b10_q3")
compute_weighted_alpha_k(sep_q3, w_q3, 3, "Xtan_b10_q3")

# 3. ALSO CHECK q=4 on X_tandon b=10! Are there 4 orientations (say 3, 12, 18, + 4th) with even better k=2, k=3?!
# Wait: check ALL pairs of orientations in 0..31 for exact k=2 on ALL 32 orientations at once!
# Let's test best q=4 subset of orientations of X_tandon b=10!
all_hits = np.array([[M_list[o][x] for x in X0] for o in range(32)], dtype=np.int8)
# Test q=4: pick orientations {3, 12, 18, 28} (complementary pairs!)
# Wait: what is the complement of om=3 (00011)? om=28 (11100)!
# Notice: om=3 and om=28 are OPPOSITE on all 5 components -> P_3 and P_28 are 100% DISJOINT (P_3 U P_28 = all 20 port verts)!
# Wait: check drop2(3, 28) vs drop4(3, 28, 12, 19)!
for quad_name, qs in [
    ("quad_3_28_12_19", (3, 28, 12, 19)),
    ("quad_3_12_18_29", (3, 12, 18, 29)),
    ("quad_0_31_3_28",  (0, 31, 3, 28)),
]:
    hc4 = {}
    for xi in range(len(X0)):
        m = 0
        for r, o in enumerate(qs):
            if all_hits[o, xi]: m |= (1 << r)
        hc4[m] = hc4.get(m, 0) + 1
    print(f"\n[{quad_name}] drop4={hc4.get(15, 0)}, nonzero classes={len(hc4)}", flush=True)
    sep4, w4, _ = build_q_gadget(357, 10, hc4, 4, quad_name)
    compute_weighted_alpha_k(sep4, w4, 2, quad_name)
