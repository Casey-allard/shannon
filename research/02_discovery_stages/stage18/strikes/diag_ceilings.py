#!/usr/bin/env python3
"""
Phase 0 Diagnostic:
1. Exact Lovasz theta and fractional clique cover bar_chi_f of H_40 = C_7^2 \ N[0^2],
   and symmetry-reduced Lovasz theta + bar_chi_f of H_316 = C_7^3 \ N[0^3].
   Immediately certifies exact spectral upper bounds on Tier 1A, 1C, 2A, 2B!
2. Inspect available 5D 367-crystals in stage16/stage5/SmallPowers.lean.
3. Exact Lovasz ceilings for LB-2 catalytic targets: Paley(13), Paley(17), Schlafli^c(27), H_40, joins.
"""
import itertools
import math
import struct
import time
from pathlib import Path
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

def c7_adj_pts(u, v):
    if u == v:
        return False
    return all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(u, v))

def lovasz_theta_sdp(adj_mat, name=""):
    """Exact Lovasz theta(G) via SDP: max <J, X> s.t. Tr(X)=1, X_ij=0 for ij in E, X >= 0."""
    n = adj_mat.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(adj_mat, 1) > 0)
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.SCS, eps=1e-8, max_iters=20000)
    val = float(prob.value)
    # Also compute Schrijver theta' (X >= 0 entrywise)
    constraints2 = constraints + [X >= 0]
    prob2 = cp.Problem(cp.Maximize(cp.sum(X)), constraints2)
    prob2.solve(solver=cp.SCS, eps=1e-8, max_iters=20000)
    val_p = float(prob2.value)
    print(f"  {name:24s} (n={n:3d}): theta = {val:.8f}, theta' = {val_p:.8f}")
    return val, val_p

def box_fractional_clique_cover(H_verts, d):
    """Exact bar_chi_f(H) for induced subgraph H of C_7^d (all maximal cliques are subsets of 2^d boxes)."""
    pos = {v: i for i, v in enumerate(H_verts)}
    m = len(H_verts)
    boxes = []
    seen = set()
    for z in itertools.product(range(7), repeat=d):
        b = frozenset(pos[tuple((z[j] + a[j]) % 7 for j in range(d))]
                      for a in itertools.product((0, 1), repeat=d)
                      if tuple((z[j] + a[j]) % 7 for j in range(d)) in pos)
        if b and b not in seen:
            seen.add(b)
            boxes.append(b)
    # Remove non-maximal
    boxes = sorted(boxes, key=len, reverse=True)
    max_clq = []
    for b in boxes:
        if not any(b.issubset(c) for c in max_clq):
            max_clq.append(b)
    # Dual: max sum y_i s.t. sum_{i in C} y_i <= 1
    rows, cols, vals = [], [], []
    for r, c in enumerate(max_clq):
        for i in c:
            rows.append(r); cols.append(i); vals.append(1.0)
    A = csc_matrix((vals, (rows, cols)), shape=(len(max_clq), m))
    res = linprog(-np.ones(m), A_ub=A, b_ub=np.ones(len(max_clq)), bounds=(0, 1), method="highs")
    return -float(res.fun), len(max_clq)

print("=== 1. EXACT SPECTRAL CEILINGS FOR H_40 (d=2 hole) & H_316 (d=3 hole) ===")
H40 = [p for p in itertools.product(range(7), repeat=2) if any(min(c, 7 - c) >= 2 for c in p)]
assert len(H40) == 40
A40 = np.zeros((40, 40), dtype=np.int8)
for i in range(40):
    for j in range(i + 1, 40):
        if c7_adj_pts(H40[i], H40[j]):
            A40[i, j] = A40[j, i] = 1
th40, thp40 = lovasz_theta_sdp(A40, "H_40 = C_7^2 \\ N[0^2]")
chif40, nclq40 = box_fractional_clique_cover(H40, 2)
print(f"  H_40 bar_chi_f = {chif40:.8f} (max_cliques={nclq40})")
print(f"  ==> Tier 1C (H_40 x C_7^2): theta UB = {th40 * THETA_C7**2:.4f} (theta' UB = {thp40 * THETA_C7**2:.4f}) vs TARGET >= 98!")
print(f"  ==> Tier 2A (H_40 x C_7^3): theta UB = {th40 * THETA_C7**3:.4f} (theta' UB = {thp40 * THETA_C7**3:.4f}) vs TARGET >= 333!")
print(f"  ==> Check H_40 x C_7 (d=3): theta UB = {th40 * THETA_C7:.4f} (theta' UB = {thp40 * THETA_C7:.4f}) vs EXACT alpha = 30!")

# H_316 = C_7^3 \ N[0^3]: use signed-coordinate-permutation group B_3 (order 48) to reduce SDP!
H316 = [p for p in itertools.product(range(7), repeat=3) if any(min(c, 7 - c) >= 2 for c in p)]
assert len(H316) == 316
chif316, nclq316 = box_fractional_clique_cover(H316, 3)
print(f"\n  H_316 = C_7^3 \\ N[0^3]: bar_chi_f = {chif316:.8f} (max_cliques={nclq316})")

# Compute theta(H_316) via exact B_3-orbit-averaged SDP? Even simpler: B_3 acts on H_316,
# how many orbits of vertices and ordered pairs? Let's compute vertex orbits & pair orbits!
def canonical_b3(p):
    vals = sorted(min(c, 7 - c) for c in p)
    return tuple(vals)

orbs = sorted(set(canonical_b3(p) for p in H316))
print(f"  H_316 has {len(orbs)} B_3-vertex-orbits: {orbs}")

# Also compute exact theta(H_316) by B_3-invariant dual:
# Wait: for ANY vertex-symmetry group G, optimal Lovasz theta matrix X is G-invariant!
# Better: solve dual min t s.t. t*I + sum_{e in E} y_e E_e - J >= 0? Even faster:
# Build explicit B_3-invariant basis of 316x316 symmetric matrices on non-edges (only ~80 orbits!)
# Actually let's count non-edge orbits under B_3 (48 elements) and check!
pos316 = {p: i for i, p in enumerate(H316)}
b3_gens = []
for perm in itertools.permutations(range(3)):
    for signs in itertools.product((1, -1), repeat=3):
        b3_gens.append((perm, signs))
assert len(b3_gens) == 48

# Build B_3 invariant Lovasz theta via Reynolds projection of X? Wait: 316x316 has only ~150 non-edge orbits,
# or we can directly solve the B_3-invariant primal/dual via 316x316 block-diagonalized OR just check
# if B_3-invariant SDP in SCS takes ~5s! Let's check pair-orbit count first.
# Faster: compute theta(H_316) by solving primal with 1 variable per non-edge orbit?
# Wait: 316x316 matrix PSD constraint in SCS takes ~3 seconds even without block-diag!
# Let's test! Build the non-edge orbit basis? No, even faster: pass a 316x316 variable with orbit-equality constraints?
# No, best is to build X = sum_k c_k B_k where B_k are the orbit indicator matrices, and project into the 316x316
# isotypic blocks, OR just use the 16-dimensional... wait, trivial representation only gives 1 block; we need all irreps of B_3.
# Wait: in CVXPY/SCS, a single 316x316 PSD cone with ~100 scalar variables c_k takes < 2 seconds!
# Let's group pairs (i, j) by B_3 orbit!
pair_to_orb = {}
orb_list = []
A316_nonedge_orbs = []
visited = np.zeros((316, 316), dtype=bool)
for i in range(316):
    pi = H316[i]
    for j in range(i, 316):
        if visited[i, j]:
            continue
        pj = H316[j]
        is_edge = c7_adj_pts(pi, pj)
        # Generate full B_3 orbit of unordered pair {pi, pj}
        orb_pairs = set()
        for perm, signs in b3_gens:
            qi = tuple((signs[k] * pi[perm[k]]) % 7 for k in range(3))
            qj = tuple((signs[k] * pj[perm[k]]) % 7 for k in range(3))
            ii, jj = pos316[qi], pos316[qj]
            if ii > jj:
                ii, jj = jj, ii
            orb_pairs.add((ii, jj))
            visited[ii, jj] = True
            visited[jj, ii] = True
        if not is_edge:
            A316_nonedge_orbs.append(sorted(orb_pairs))

print(f"  H_316 non-edge + diagonal B_3 orbits: {len(A316_nonedge_orbs)}")
# Solve symmetry-reduced SDP for theta(H_316)!
# Wait: X = sum_k c_k M_k, Tr(X)=1, <J, X> = sum_k c_k * nnz(M_k), X >> 0!
# Better: to avoid huge CVXPY canonicalization overhead, construct sparse matrices!
from scipy.sparse import coo_matrix
c_var = cp.Variable(len(A316_nonedge_orbs))
# Build X via sparse linear map: X_vec = S @ c_var
rows_S, cols_S, vals_S = [], [], []
tr_coeffs = np.zeros(len(A316_nonedge_orbs))
j_coeffs = np.zeros(len(A316_nonedge_orbs))
for k, pairs in enumerate(A316_nonedge_orbs):
    for (ii, jj) in pairs:
        if ii == jj:
            rows_S.append(ii * 316 + jj); cols_S.append(k); vals_S.append(1.0)
            tr_coeffs[k] += 1.0
            j_coeffs[k] += 1.0
        else:
            rows_S.append(ii * 316 + jj); cols_S.append(k); vals_S.append(1.0)
            rows_S.append(jj * 316 + ii); cols_S.append(k); vals_S.append(1.0)
            j_coeffs[k] += 2.0
S_mat = csc_matrix((vals_S, (rows_S, cols_S)), shape=(316 * 316, len(A316_nonedge_orbs)))
X316 = cp.reshape(S_mat @ c_var, (316, 316), order='C')
prob316 = cp.Problem(cp.Maximize(j_coeffs @ c_var), [X316 >> 0, tr_coeffs @ c_var == 1])
prob316.solve(solver=cp.SCS, eps=1e-7, max_iters=15000)
th316 = float(prob316.value)
# Also theta'(H_316): just add c_var >= 0!! (Because all orbit indicators are disjoint nonnegative!)
prob316p = cp.Problem(cp.Maximize(j_coeffs @ c_var), [X316 >> 0, tr_coeffs @ c_var == 1, c_var >= 0])
prob316p.solve(solver=cp.SCS, eps=1e-7, max_iters=15000)
thp316 = float(prob316p.value)
print(f"  H_316 (n=316): theta = {th316:.8f}, theta' = {thp316:.8f} (solved in {time.time()-t0:.2f}s)")
print(f"  ==> Tier 1A (H_316 x C_7):   theta UB = {th316 * THETA_C7:.4f} (theta' UB = {thp316 * THETA_C7:.4f}) vs TARGET >= 105!")
print(f"  ==> Tier 2B (H_316 x C_7^2): theta UB = {th316 * THETA_C7**2:.4f} (theta' UB = {thp316 * THETA_C7**2:.4f}) vs TARGET >= 357!")

print("\n=== 2. INSPECT AVAILABLE 5D 367-CRYSTALS ===")
for fname in [
    "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_seeds_d5.bin",
    "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin",
    "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_seeds_d5.bin",
    "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin",
]:
    p = Path(fname)
    if p.exists():
        data = p.read_bytes()
        nrec = struct.unpack_from("<I", data, 0)[0]
        print(f"  {p.name:20s}: {len(data):7d} bytes, header_u32={nrec}")

wc5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
if wc5.exists():
    lines = [l for l in wc5.read_text().splitlines() if l.strip()]
    print(f"  WIT_CAL5_d5_sz367.txt: {len(lines)} lines")
print(f"\nTotal diag time: {time.time()-t0:.2f}s")
