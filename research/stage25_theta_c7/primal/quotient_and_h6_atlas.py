import os
import sys
import json
import time
import itertools
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog

# ==============================================================================
# 1. Exact H_6 Weighted Lovasz Theta SDP & Gradient + Exact H_6^2 / H_6^3 Alpha
# ==============================================================================
# Letters: 0:B, 1:N, 2:A, 3:D, 4:H, 5:V
LETTERS = ["B", "N", "A", "D", "H", "V"]
SEP_PAIRS = {
    (0, 4), (0, 5),              # B sep H, V
    (1, 2), (1, 3), (1, 4), (1, 5),  # N sep A, D, H, V
    (2, 3), (2, 4),              # A sep D, H
    (3, 5),                      # D sep V
}
# Make symmetric
SEP = [[False] * 6 for _ in range(6)]
for u, v in SEP_PAIRS:
    SEP[u][v] = True
    SEP[v][u] = True

# Conflict edges of H_6: u != v and not SEP[u][v]
H6_EDGES = [(u, v) for u in range(6) for v in range(u + 1, 6) if not SEP[u][v]]

def solve_vartheta_h6(weights):
    """
    Exact weighted Lovasz theta of H_6 via primal SDP:
      max sum_i w_i * X[i, i] ? Wait: standard Lovasz theta_w(G):
      Dual form: min t s.t. Z >= 0 (PSD), Z_{ii} = t, Z_{ij} = -sqrt(w_i w_j) ?
      Even cleaner standard primal form (Grotschel-Lovasz-Schrijver):
      theta(G, w) = max <W, X> where W_{ij} = sqrt(w_i w_j),
                    s.t. X >= 0 (PSD), Tr(X) = 1, X_{ij} = 0 for all edges (i,j) in E(H_6).
      Let's verify: at optimum, marginal g_i = d(theta)/d(w_i)!
      Wait: even simpler linear-in-w primal form (TH(G) representation!):
      A vector x in R^6 lies in TH(H_6) iff there exists PSD matrix M of size 7x7:
        M = [[1, x^T], [x, Y]] >= 0, diag(Y) = x, Y_{ij} = 0 for all edges (i,j) in E(H_6)!
      Then theta(H_6, w) = max_{x in TH(H_6)} w^T x, and the optimal x IS EXACTLY the gradient d(theta)/dw!
    """
    w = np.array(weights, dtype=float)
    M = cp.Variable((7, 7), symmetric=True)
    x = M[0, 1:]
    Y = M[1:, 1:]
    constraints = [
        M >> 0,
        M[0, 0] == 1,
        cp.diag(Y) == x,
    ]
    for u, v in H6_EDGES:
        constraints.append(Y[u, v] == 0)
    prob = cp.Problem(cp.Maximize(w @ x), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    return float(prob.value), np.array(x.value, dtype=float)

def max_weight_indep_h6_pow2(weights):
    """Exact max-weight independent set in H_6^2 (36 vertices) via branch-and-bound / CP-SAT."""
    from ortools.sat.python import cp_model
    model = cp_model.CpModel()
    x = {}
    for i in range(6):
        for j in range(6):
            x[(i, j)] = model.NewBoolVar(f"x_{i}_{j}")
    # Conflict in H_6^2: (i1, j1) != (i2, j2) and (i1 == i2 or not SEP[i1][i2]) and (j1 == j2 or not SEP[j1][j2])
    verts = [(i, j) for i in range(6) for j in range(6)]
    for idx1 in range(36):
        i1, j1 = verts[idx1]
        for idx2 in range(idx1 + 1, 36):
            i2, j2 = verts[idx2]
            c1 = (i1 == i2) or (not SEP[i1][i2])
            c2 = (j1 == j2) or (not SEP[j1][j2])
            if c1 and c2:
                model.Add(x[(i1, j1)] + x[(i2, j2)] <= 1)
    model.Maximize(sum(int(weights[i]) * int(weights[j]) * x[(i, j)] for i, j in verts))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    status = solver.Solve(model)
    chosen = [(LETTERS[i], LETTERS[j]) for i, j in verts if solver.Value(x[(i, j)]) == 1]
    return int(round(solver.ObjectiveValue())), chosen

print("=== 1. CALIBRATION OF H_6 WEIGHTED LOVASZ THETA ===", flush=True)
baseR5_w = [359, 322, 19, 26, 8, 8]
th_base, grad_base = solve_vartheta_h6(baseR5_w)
a2_base, sol2_base = max_weight_indep_h6_pow2(baseR5_w)
print(f"baseR5 w={baseR5_w}:", flush=True)
print(f"  vartheta_w(H_6)      = {th_base:.9f}  (rate = {th_base**(1/5):.9f})", flush=True)
print(f"  gradient d(th)/dw    = {np.round(grad_base, 6)}", flush=True)
print(f"  alpha_w(H_6^2)       = {a2_base}  (rate = {a2_base**(1/10):.9f})", flush=True)
print(f"  H_6^2 optimal support = {sol2_base}", flush=True)

print("\n=== Sensitivity Sweep: Shifting weight from B into H, V (at fixed M=367) ===", flush=True)
for h in [8, 20, 40, 60, 80, 100, 140, 180]:
    # Suppose B = 367 - h, H = V = h, and A = D = min(183, int(1.5*h)), N = max(0, 367 - 2*A)
    for a_ratio in [1.0, 1.5]:
        a = min(183, int(round(a_ratio * h)))
        w_test = [367 - h, max(0, 367 - 2 * a), a, a, h, h]
        th, gr = solve_vartheta_h6(w_test)
        a2, _ = max_weight_indep_h6_pow2(w_test)
        print(f"  h={h:3d}, a={a:3d} -> w={w_test}: th={th:.4f} (r={th**(1/5):.6f}), a2^(1/10)={a2**(1/10):.6f}, grad_H={gr[4]:.3f}, grad_B={gr[0]:.3f}", flush=True)

# ==============================================================================
# 2. Lovasz-Resonant Free Translation Quotient Atlas for C_7^d / H
# ==============================================================================
def c7_dist(a):
    a %= 7
    return a if a <= 3 else 7 - a

def is_edge_free_vec(v):
    """Check if <v> is edge-free in C_7^d (i.e. for k=1,2,3, max_j dist(k*v_j) >= 2)."""
    for k in (1, 2, 3):
        if all(c7_dist(k * x) <= 1 for x in v):
            return False
    return True

def quotient_1d_stats(d, v):
    """
    Exact degree and exact Hoffman / Lovasz resonance of Q_d(<v>) = C_7^d / <v>.
    A coset x + <v> is adjacent to 0 + <v> iff x in (<v> + {-1,0,1}^d) \ <v>.
    Actually, by inclusion-exclusion / direct computation for <v> (size 7):
    Let S_0 = {-1, 0, 1}^d (size 3^d).
    In the quotient, 0's closed neighborhood is the set of cosets intersecting S_0.
    So closed_deg = |{x mod <v> : x in S_0}|.
    Also compute exact minimum eigenvalue of Q_d(<v>) over characters chi in <v>^perp!
    Recall eigenvalues of C_7^d at chi in Z_7^d are:
      lam(chi) = prod_j (1 + 2*cos(2*pi*chi_j/7)) - 1  (for closed nbr, just prod_j (1 + 2*cos(2*pi*chi_j/7))).
    Wait: for Q_d(<v>), the adjacency matrix of the quotient is NOT simply a sum over S_0 with multiplicity 1
    if two elements of S_0 map to the same coset!
    Wait: if |S_0 intersect (x + <v>)| > 1, then in the simple quotient graph Q_d(<v>), that edge has weight 1, NOT >1!
    So let's compute the EXACT simple-graph closed neighborhood size and EXACT simple-graph eigenvalues via FFT!
    """
    # Find index with v[pivot] != 0
    pivot = next(i for i, x in enumerate(v) if x % 7 != 0)
    inv_p = pow(int(v[pivot]), -1, 7)
    # Canonical representative of each coset has coord[pivot] == 0
    # So map x -> x - (x[pivot] * inv_p) * v (mod 7), drop coord pivot -> Z_7^(d-1)
    v_norm = [(x * inv_p) % 7 for x in v]
    other_idx = [i for i in range(d) if i != pivot]
    # Enumerate S_0 = {-1, 0, 1}^d
    nbr_set = set()
    for delta in itertools.product((-1, 0, 1), repeat=d):
        t = delta[pivot] % 7
        rep = tuple((delta[i] - t * v_norm[i]) % 7 for i in other_idx)
        nbr_set.add(rep)
    closed_deg = len(nbr_set)
    deg = closed_deg - 1
    # Exact eigenvalues of simple quotient graph via (d-1)-dimensional DFT of indicator array!
    shape = (7,) * (d - 1)
    ind = np.zeros(shape, dtype=np.float64)
    for rep in nbr_set:
        ind[rep] = 1.0
    ind[(0,) * (d - 1)] = 0.0  # adjacency matrix (no self-loop)
    eigs = np.fft.fftn(ind).real
    lam_min = float(np.min(eigs))
    lam_max = float(np.max(eigs))  # equals deg
    hoffman = (7 ** (d - 1)) / (1.0 - lam_max / lam_min)
    # Count how many Lovasz-optimal modes chi in {+-3}^d lie in <v>^perp
    # i.e. sum_j v_j * s_j == 0 mod 7 for s in {+1, -1}^d
    lovasz_full_modes = sum(
        1 for s in itertools.product((-1, 1), repeat=d)
        if sum(v[j] * s[j] for j in range(d)) % 7 == 0
    )
    return {
        "v": list(v),
        "deg": deg,
        "overlap_saved": (3 ** d - 1) - deg,
        "lam_min": lam_min,
        "hoffman": hoffman,
        "lifted_hoffman": 7 * hoffman,
        "lifted_hoffman_rate": (7 * hoffman) ** (1.0 / d),
        "lovasz_pm1_modes": lovasz_full_modes,
    }

print("\n=== 2. EXHAUSTIVE 1D FREE TRANSLATION QUOTIENT ATLAS (|H|=7) ===", flush=True)
for d in [5, 6, 7]:
    print(f"\n--- Dimension d = {d} (Quotient size = {7**(d-1)}, 3^d - 1 = {3**d - 1}) ---", flush=True)
    # Generate all canonical (n1, n2, n3) up to cyclic shift of (n1, n2, n3)
    seen = set()
    rows = []
    for n0 in range(d - 1):
        rem = d - n0
        for n1 in range(rem + 1):
            for n2 in range(rem - n1 + 1):
                n3 = rem - n1 - n2
                # Need at least 2 nonzero classes among n1, n2, n3
                nz = (n1 > 0) + (n2 > 0) + (n3 > 0)
                if nz < 2:
                    continue
                canon = min((n1, n2, n3), (n2, n3, n1), (n3, n1, n2))
                if (n0, canon) in seen:
                    continue
                seen.add((n0, canon))
                # Pick representative vector: n0 zeros, n1 ones, n2 twos, n3 threes
                # Note: sign flips +-1 don't change class, Wait: DO sign flips change Lovasz modes?
                # No! Flipping sign of coord j is an automorphism of C_7^d! So all sign choices are isomorphic!
                v = [0] * n0 + [1] * canon[0] + [2] * canon[1] + [3] * canon[2]
                assert is_edge_free_vec(v)
                st = quotient_1d_stats(d, v)
                st["type"] = (n0, canon)
                rows.append(st)
    rows.sort(key=lambda r: (-r["lifted_hoffman"], r["deg"]))
    for r in rows[:15]:
        print(
            f"  type={str(r['type']):18s} v={r['v']} deg={r['deg']:4d} (saved={r['overlap_saved']:3d}) "
            f"Hoffman={r['hoffman']:8.2f} -> 7*Hoff={r['lifted_hoffman']:8.2f} (r={r['lifted_hoffman_rate']:.5f}) "
            f"pm1_modes={r['lovasz_pm1_modes']:3d}",
            flush=True
        )

# ==============================================================================
# 3. 2D Free Translation Subgroups (|H| = 49) at d = 6, 7 (Low-Degree Cube-Packing Sublattices!)
# ==============================================================================
print("\n=== 3. SEARCHING OPTIMAL 2D FREE TRANSLATION SUBGROUPS (|H|=49) AT d=6, 7 ===", flush=True)
rng = np.random.default_rng(42)

def check_2d_subspace(d, v1, v2):
    """Check if H = span(v1, v2) has |H|=49 and is completely edge-free; compute exact deg and Hoffman."""
    # Check linear independence and edge-freeness over all 48 nonzero combinations
    vecs = []
    touching = 0  # count of nonzero h in H with max dist == 2 (no +-3!)
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0:
                continue
            h = tuple((a * v1[j] + b * v2[j]) % 7 for j in range(d))
            mx = max(c7_dist(x) for x in h)
            if mx <= 1:
                return None
            if mx == 2:
                touching += 1
            vecs.append(h)
    # Build quotient map: put [v1; v2] in RREF over F_7
    M = np.array([v1, v2], dtype=int) % 7
    pivots = []
    row = 0
    for col in range(d):
        piv = None
        for r in range(row, 2):
            if M[r, col] % 7 != 0:
                piv = r
                break
        if piv is None:
            continue
        M[[row, piv]] = M[[piv, row]]
        inv = pow(int(M[row, col]), -1, 7)
        M[row] = (M[row] * inv) % 7
        for r in range(2):
            if r != row and M[r, col] != 0:
                M[r] = (M[r] - M[r, col] * M[row]) % 7
        pivots.append(col)
        row += 1
        if row == 2:
            break
    if len(pivots) < 2:
        return None
    free_cols = [c for c in range(d) if c not in pivots]
    # Canonical coset representative has 0 at pivots[0], pivots[1]
    nbr_set = set()
    p0, p1 = pivots[0], pivots[1]
    r0 = [int(M[0, c]) for c in free_cols]
    r1 = [int(M[1, c]) for c in free_cols]
    for delta in itertools.product((-1, 0, 1), repeat=d):
        t0 = delta[p0] % 7
        t1 = delta[p1] % 7
        rep = tuple((delta[free_cols[k]] - t0 * r0[k] - t1 * r1[k]) % 7 for k in range(d - 2))
        nbr_set.add(rep)
    deg = len(nbr_set) - 1
    shape = (7,) * (d - 2)
    ind = np.zeros(shape, dtype=np.float64)
    for rep in nbr_set:
        ind[rep] = 1.0
    ind[(0,) * (d - 2)] = 0.0
    eigs = np.fft.fftn(ind).real
    lam_min = float(np.min(eigs))
    hoffman = (7 ** (d - 2)) / (1.0 - deg / lam_min)
    return {
        "M_rref": M.tolist(),
        "pivots": pivots,
        "deg": deg,
        "touching": touching,
        "lam_min": lam_min,
        "hoffman": hoffman,
        "lifted_hoffman": 49 * hoffman,
        "lifted_rate": (49 * hoffman) ** (1.0 / d),
    }

for d in [6, 7]:
    best_2d = []
    # Biased sampling towards touching vectors (entries in {-2,-1,0,1,2}) + uniform
    n_trials = 4000 if d == 6 else 1200
    for t in range(n_trials):
        if t < n_trials // 2:
            # Touching-biased: entries in {0, 1, 2, 5, 6}
            v1 = rng.choice([0, 1, 2, 5, 6], size=d).tolist()
            v2 = rng.choice([0, 1, 2, 5, 6], size=d).tolist()
        else:
            v1 = rng.integers(0, 7, size=d).tolist()
            v2 = rng.integers(0, 7, size=d).tolist()
        res = check_2d_subspace(d, v1, v2)
        if res is not None:
            best_2d.append(res)
    # Deduplicate by (deg, round(lifted_hoffman, 4))
    best_2d.sort(key=lambda r: (-r["lifted_hoffman"], r["deg"]))
    uniq = []
    seen_k = set()
    for r in best_2d:
        key = (r["deg"], round(r["lifted_hoffman"], 3), r["touching"])
        if key not in seen_k:
            seen_k.add(key)
            uniq.append(r)
        if len(uniq) >= 10:
            break
    print(f"\n--- Top 2D Subspaces (|H|=49, |Q|={7**(d-2)}) at d = {d} (found {len(best_2d)} valid) ---", flush=True)
    for r in uniq:
        print(
            f"  deg={r['deg']:4d} touch={r['touching']:2d} Hoff={r['hoffman']:7.2f} -> 49*Hoff={r['lifted_hoffman']:8.2f} "
            f"(r={r['lifted_rate']:.5f}) M={r['M_rref']}",
            flush=True
        )
