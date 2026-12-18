#!/usr/bin/env python3
"""
Step 2A:
1. Compute Universal Bilinear Max a^T c over ALL valid (a, c):
   sum(a) <= 73, a_u+a_{u+2}+a_{u+4} <= 33, sum(c) = 367, c_u+c_{u+1} <= alpha4 (108, 112, 114).
2. Compute exact Schrijver theta'(C_7^c x C_7^2) via D_7 x Aut(C_7^2) Bose-Mesner / symmetry-reduced SDP
   (only 10 variables!) to see if a single PSD matrix certifies alpha(C_7^c x C_7^2) <= 21 for Lean 4!
3. Check ALL 99 certified 367-crystals (495 axes) + polakSchrijver367Trie for highest LP ceiling
   and most skewed profiles for our k=7 strike (target > 3,686).
"""
import itertools, json, re, struct
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import cvxpy as cp

# 1. Exact Universal Bilinear Max over ALL valid c-vertices and a-vertices
# For any fixed alpha4 in (108, 112, 114), enumerate extreme points of c-polytope
# Wait: c-polytope in R^7: c >= 0, sum(c) = 367, c_u + c_{u+1} <= alpha4.
# Since dim = 6 (sum=367), any extreme point has 6 tight inequalities among 14 (7 nonneg + 7 pair-sums).
for alpha4 in (108, 112, 114):
    # Enumerate extreme points of {c >= 0 : sum(c)=367, c_u+c_{u+1}<=alpha4}
    A_ub_c = []
    b_ub_c = []
    for u in range(7):
        row = [0.0]*7; row[u] = 1.0; row[(u+1)%7] = 1.0
        A_ub_c.append(row); b_ub_c.append(float(alpha4))
    for u in range(7):
        row = [0.0]*7; row[u] = -1.0
        A_ub_c.append(row); b_ub_c.append(0.0)
    A_ub_c = np.array(A_ub_c); b_ub_c = np.array(b_ub_c)
    eq_row = np.ones((1, 7))
    verts_c = set()
    for comb in itertools.combinations(range(14), 6):
        M = np.vstack([eq_row, A_ub_c[list(comb)]])
        rhs = np.concatenate([[367.0], b_ub_c[list(comb)]])
        if abs(np.linalg.det(M)) < 1e-9: continue
        sol = np.linalg.solve(M, rhs)
        if np.all(A_ub_c @ sol <= b_ub_c + 1e-7):
            verts_c.add(tuple(round(x, 6) for x in sol))
    # For each c vertex, maximize a^T c over {a >= 0 : sum(a) <= 73, T_u(a) <= 33}
    A_ub_a = [[1.0]*7]
    b_ub_a = [73.0]
    for u in range(7):
        row = [0.0]*7; row[u] = 1.0; row[(u+2)%7] = 1.0; row[(u+4)%7] = 1.0
        A_ub_a.append(row); b_ub_a.append(33.0)
    best_val = -1.0
    best_pair = None
    for c_v in verts_c:
        res = linprog(-np.array(c_v), A_ub=A_ub_a, b_ub=b_ub_a, bounds=(0, None), method="highs")
        val = -res.fun
        if val > best_val + 1e-9:
            best_val = val
            best_pair = (c_v, [round(x, 4) for x in res.x], [round(x, 4) for x in res.ineqlin.marginals])
    print(f"[Universal Bilinear alpha4={alpha4}] #c_verts={len(verts_c)}, MAX a^T c = {best_val:.4f} (W26^7=3903.38)", flush=True)
    print(f"   worst c = {list(best_pair[0])}", flush=True)
    print(f"   worst a = {best_pair[1]}", flush=True)
    print(f"   dual y  = {[-m for m in best_pair[2]]}", flush=True)

# 2. Exact Schrijver theta'(C_7^c x C_7^2) via full Aut(C_7^c) x Aut(C_7^2) symmetry reduction!
# Group orbits of pairs (u, r, c) in Z_7^3 under u -> +-u, (r,c) -> (+-r, +-c) and swap(r,c):
# Representatives of (du, dr, dc) where du in {0,1,2,3}, 0 <= dr <= dc <= 3:
# Wait: 4 * 10 = 40 orbits of differences!
# Even simpler: solve exact theta'(C_7^c x C_7^2) via 40 variables in the 3-factor DFT!
# For any circulant symmetric real matrix X(du, dr, dc) invariant under sign-flips and (r<->c):
#   X_000 = 1/343? No, standard theta': maximize sum_i,j X_ij = 343 * sum_{d} count(d) * x_d
#   s.t. X >= 0 (entrywise, i.e. x_d >= 0), X_d = 0 on ALL edges of C_7^c x C_7^2,
#   X_0 = 1/343 (so Tr(X) = 1), AND X PSD (all DFT eigenvalues lambda(ku, kr, kc) >= 0)!
# Wait: CHECK standard theta' formulation:
#   max <J, X> s.t. Tr(X) = 1, X >= 0 (PSD), X_ij >= 0 (entrywise), X_ij = 0 for ij in E(G).
# Since G = C_7^c x C_7^2 is Cayley on Z_7^3, averaging X over Z_7^3 x sign-flips x swap(r,c) preserves ALL constraints!
# And <J, X> = 343 * sum_{d in Z_7^3} X(d) = 343 * lambda(0, 0, 0)!!
# Wait: Tr(X) = 1 <=> X(0,0,0) = 1/343.
orbits = []
orb_of = {}
for du in range(7):
    for dr in range(7):
        for dc in range(7):
            mu = min(du, 7 - du)
            mr = min(dr, 7 - dr)
            mc = min(dc, 7 - dc)
            if mr > mc: mr, mc = mc, mr
            key = (mu, mr, mc)
            if key not in orb_of:
                orb_of[key] = len(orbits)
                orbits.append(key)

# Which orbits are edges of C_7^c x C_7^2?
# (du, dr, dc) != (0,0,0) is an edge iff mu in {0,2,3} AND mr in {0,1} AND mc in {0,1}!
is_edge = []
orb_sizes = [0] * len(orbits)
for du in range(7):
    for dr in range(7):
        for dc in range(7):
            mu = min(du, 7 - du); mr = min(dr, 7 - dr); mc = min(dc, 7 - dc)
            if mr > mc: mr, mc = mc, mr
            orb_sizes[orb_of[(mu, mr, mc)]] += 1

for mu, mr, mc in orbits:
    edge = ((mu, mr, mc) != (0, 0, 0)) and (mu in (0, 2, 3)) and (mr <= 1) and (mc <= 1)
    is_edge.append(edge)

# Build 40 x 40 real cosine DFT character matrix:
# lambda(ku, kr, kc) = sum_{du,dr,dc} x_{orb(du,dr,dc)} cos(2pi*(ku*du + kr*dr + kc*dc)/7)
C_mat = np.zeros((len(orbits), len(orbits)))
for fi, (ku, kr, kc) in enumerate(orbits):
    for du in range(7):
        for dr in range(7):
            for dc in range(7):
                mu = min(du, 7 - du); mr = min(dr, 7 - dr); mc = min(dc, 7 - dc)
                if mr > mc: mr, mc = mc, mr
                oi = orb_of[(mu, mr, mc)]
                C_mat[fi, oi] += np.cos(2 * np.pi * (ku * du + kr * dr + kc * dc) / 7.0)

# Solve BOTH Lovasz theta (without x >= 0) and Schrijver theta' (with x >= 0) as 40-var LPs!!
# Wait: since the 40 eigenspaces are 1D diagonalized by DFT, BOTH theta AND theta' on Z_7^3 Cayley graphs are EXACT LPs!!
for name, nonneg in [("Lovasz theta(C_7^c x C_7^2)", False), ("Schrijver theta'(C_7^c x C_7^2)", True)]:
    x = cp.Variable(len(orbits))
    cons = [x[orb_of[(0, 0, 0)]] == 1.0 / 343.0, C_mat @ x >= 0]
    for oi, edge in enumerate(is_edge):
        if edge: cons.append(x[oi] == 0)
    if nonneg:
        cons.append(x >= 0)
    obj = cp.Maximize(343.0 * (np.array(orb_sizes) @ x))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.HIGHS)
    print(f"[Exact {name}] = {prob.value:.8f}", flush=True)

# Also check theta'(C_5 x C_7^2) just for comparison!
# And check best LP ceilings across ALL 99 367-crystals + polakSchrijver367Trie (for k=7 strike)
def load_367_all():
    res = []
    # Load polakSchrijver367Trie from Lean
    txt = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()
    # Extract ps367Slice0..6
    slices = []
    for s in range(7):
        m = re.search(rf"def ps367Slice{s}\b.*?:=\s*\[(.*?)\]", txt, re.S)
        # Count tuples? Better: just use the known exact profile of polakSchrijver367Trie from Stage 19 C1!
    for fname in ("c1_out_d5.bin", "c2_out_d5.bin"):
        data = (Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu") / fname).read_bytes()
        n = len(data) // (367 * 5)
        for ci in range(n):
            chunk = data[ci * 367 * 5:(ci + 1) * 367 * 5]
            pts = [chunk[i*5:(i+1)*5] for i in range(367)]
            for ax in range(5):
                cnt = [0]*7
                for p in pts: cnt[p[ax]] += 1
                res.append((f"{fname[:-4]}_{ci}_ax{ax}", cnt))
    return res

all_c = load_367_all()
A_ub_a = [[1.0]*7] + [[1.0 if i in (u, (u+2)%7, (u+4)%7) else 0.0 for i in range(7)] for u in range(7)]
b_ub_a = [73.0] + [33.0]*7
ranked = []
for name, cnt in all_c:
    lp = linprog(-np.array(cnt, dtype=float), A_ub=A_ub_a, b_ub=b_ub_a, bounds=(0, None), method="highs")
    ranked.append((-lp.fun, max(cnt) - min(cnt), max(cnt[i]+cnt[(i+1)%7] for i in range(7)), name, cnt))
ranked.sort(reverse=True)
print(f"\nTop 10 skewed 367-crystal axes out of {len(all_c)} (with |S_1|<=73):", flush=True)
for val, spread, max2, name, cnt in ranked[:10]:
    print(f"  LP_max={val:.2f}  spread={spread}  max_2sl={max2}  {name}: {cnt}", flush=True)
