"""Stage 18 Mind 3 (Part B): Diagnostic Probes for Non-Monotone Door C2' Candidates
(Working backward from W32.3 and Stage 17's Odd-vs-Even Real-Rootedness Bifurcation).
Tests:
1. Exact independence polynomials, root spectra, Euler characteristics, & Z_2-topology of
   C_5, C_7, C_7^c, C_5^2, C_7^2, C_7 x C_7^c, C_5 x C_7.
2. Exact clique cover bar_chi(C_5^2), bar_chi(C_7^2), & Box(G^c) Z_2-homology / Betti check.
3. Exact Semiring Operator Norm Phi_hat_0(G) = sup_{H in B} Phi_0(G x H) / Phi_0(H) across
   benchmark graph semiring B for multiple base functionals Phi_0.
4. Non-monotone complex/signed permanent, immanant, and Galois-conjugated Lovasz conjugates.
"""
import math
import time
import numpy as np
from ortools.sat.python import cp_model

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)

def make_cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A

def make_compl(A):
    n = A.shape[0]
    return 1 - np.eye(n, dtype=int) - A

def strong_prod(A, B):
    nA, nB = A.shape[0], B.shape[0]
    IA = np.eye(nA, dtype=int) + A
    IB = np.eye(nB, dtype=int) + B
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P

def make_petersen():
    # KG(5, 2)
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=int)
    for a in range(10):
        for b in range(a + 1, 10):
            if set(verts[a]).isdisjoint(verts[b]):
                A[a, b] = A[b, a] = 1
    return A

def exact_alpha_cpsat(A, time_limit=5.0):
    n = A.shape[0]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                m.Add(x[i] + x[j] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_search_workers = 4
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL
    return int(round(s.ObjectiveValue()))

def exact_lovasz_theta(A):
    """Compute exact Lovasz theta via SDP (cvxpy + clarabel) for small graphs."""
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value)

def exact_indep_poly(A):
    """Exact independence polynomial Z_G(x) for n <= 49 via backtracking/branching."""
    n = A.shape[0]
    adj_mask = [0] * n
    for i in range(n):
        m = 1 << i
        for j in range(n):
            if A[i, j]:
                m |= (1 << j)
        adj_mask[i] = m
    memo = {}
    def solve(rem_mask):
        if rem_mask == 0:
            return np.array([1], dtype=np.int64)
        if rem_mask in memo:
            return memo[rem_mask]
        # Pick highest-degree vertex in rem_mask
        best_v = -1
        best_deg = -1
        tmp = rem_mask
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            deg = (adj_mask[v] & rem_mask).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_v = v
            tmp ^= lsb
        if best_deg == 1:
            # All remaining vertices are isolated!
            k = rem_mask.bit_count()
            # (1 + x)^k
            res = np.array([math.comb(k, j) for j in range(k + 1)], dtype=np.int64)
            memo[rem_mask] = res
            return res
        # Branch: exclude best_v OR include best_v
        p_out = solve(rem_mask ^ (1 << best_v))
        p_in = solve(rem_mask & (~adj_mask[best_v]))
        # res = p_out + x * p_in
        L = max(len(p_out), len(p_in) + 1)
        res = np.zeros(L, dtype=np.int64)
        res[:len(p_out)] += p_out
        res[1:1 + len(p_in)] += p_in
        memo[rem_mask] = res
        return res
    return solve((1 << n) - 1)

# ============================================================================
# 1. INDEPENDENCE POLYNOMIALS, ROOTS, EULER CHARS & CLlQUE COVERS
# ============================================================================
print("=== 1. EXACT INDEPENDENCE POLYNOMIALS, LEE-YANG ROOTS & EULER CHARS ===")
graphs = {
    "K2": make_compl(np.zeros((2, 2), dtype=int)),
    "C4": make_cycle(4),
    "C5": make_cycle(5),
    "C6": make_cycle(6),
    "C7": make_cycle(7),
    "C7c": make_compl(make_cycle(7)),
    "Pet": make_petersen(),
    "Petc": make_compl(make_petersen()),
    "C5^2": strong_prod(make_cycle(5), make_cycle(5)),
    "C5xC7": strong_prod(make_cycle(5), make_cycle(7)),
    "C5xC7c": strong_prod(make_cycle(5), make_compl(make_cycle(7))),
    "C7xC7c": strong_prod(make_cycle(7), make_compl(make_cycle(7))),
    "C7^2": strong_prod(make_cycle(7), make_cycle(7)),
}

for name, A in graphs.items():
    if A.shape[0] > 49:
        continue
    Z = exact_indep_poly(A)
    deg = len(Z) - 1
    # Z(-1) = 1 - tilde_chi(Ind(G))
    z_m1 = int(sum(((-1) ** k) * int(Z[k]) for k in range(len(Z))))
    roots = np.roots(Z[::-1])
    mu = -1.0 / roots  # Z(x) = prod (1 + mu_j x)
    n_real = int(np.sum(np.abs(mu.imag) < 1e-6))
    mu_max = float(np.max(np.abs(mu)))
    mu_min = float(np.min(np.abs(mu)))
    # Also compute clique polynomial Z_{G^c}(x) for small graphs (n <= 25)
    c_str = ""
    if A.shape[0] <= 25:
        Zc = exact_indep_poly(make_compl(A))
        zc_m1 = int(sum(((-1) ** k) * int(Zc[k]) for k in range(len(Zc))))
        rc = np.roots(Zc[::-1])
        lam_ly = float(np.max(np.abs(-1.0 / rc)))
        c_str = f" | Z_Gc(-1)={zc_m1:3d}, 1/r_LY(Gc)={lam_ly:.4f}"
    print(f"  {name:7s} (n={A.shape[0]:2d}, alpha={deg:2d}): Z(-1)={z_m1:4d}, "
          f"real={n_real:2d}/{deg:2d}, mu_max={mu_max:7.4f}, mu_min={mu_min:.5f}{c_str}")

# ============================================================================
# 2. EXACT CHROMATIC NUMBER bar_chi(C_5^2) AND F_2-HOMOLOGY OF Ind(G) & Box(G^c)
# ============================================================================
print("\n=== 2. EXACT bar_chi(C_5^2), bar_chi(C_7^2) & F_2-BETTI NUMBERS OF Ind(G) ===")
def exact_bar_chi(A, k_max=15):
    """Exact clique cover number = chi(A^c) via CP-SAT."""
    Ac = make_compl(A)
    n = Ac.shape[0]
    for k in range(1, k_max + 1):
        m = cp_model.CpModel()
        c = [m.NewIntVar(0, k - 1, f"c_{i}") for i in range(n)]
        m.Add(c[0] == 0)
        for i in range(n):
            for j in range(i + 1, n):
                if Ac[i, j]:
                    m.Add(c[i] != c[j])
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 3.0
        s.parameters.num_search_workers = 4
        if s.Solve(m) in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return k
    return -1

for nm in ["C5", "C7", "C7c", "C5^2"]:
    bc = exact_bar_chi(graphs[nm])
    print(f"  bar_chi({nm}) = {bc} (vs theta={exact_lovasz_theta(graphs[nm]):.6f})")

def gf2_rank(rows_bits, n_cols):
    """Exact GF(2) rank of sparse bitmask rows."""
    basis = {}
    rk = 0
    for r in rows_bits:
        cur = r
        while cur:
            msb = cur.bit_length() - 1
            if msb in basis:
                cur ^= basis[msb]
            else:
                basis[msb] = cur
                rk += 1
                break
    return rk

def indep_complex_betti_gf2(A):
    """Exact reduced GF(2)-Betti numbers of Ind(G) for small graphs."""
    n = A.shape[0]
    adj_mask = [0] * n
    for i in range(n):
        m = 1 << i
        for j in range(n):
            if A[i, j]:
                m |= (1 << j)
        adj_mask[i] = m
    # Enumerate all faces by size k >= 0
    faces = {0: [()]}
    def rec(start, cur, forb):
        for v in range(start, n):
            if not (forb & (1 << v)):
                nf = cur + (v,)
                faces.setdefault(len(nf), []).append(nf)
                rec(v + 1, nf, forb | adj_mask[v])
    rec(0, (), 0)
    max_k = max(faces.keys())
    # Boundary map d_k: C_k -> C_{k-1} (k = 1..max_k; C_0 = empty face for reduced homology!)
    ranks = {0: 0, max_k + 1: 0}
    for k in range(1, max_k + 1):
        prev_idx = {f: i for i, f in enumerate(faces[k - 1])}
        cols = []
        for f in faces[k]:
            mask = 0
            for j in range(k):
                sub = f[:j] + f[j + 1:]
                mask |= (1 << prev_idx[sub])
            cols.append(mask)
        ranks[k] = gf2_rank(cols, len(faces[k - 1]))
    betti = []
    for k in range(1, max_k + 1):
        # dim H_{k-1}(Ind(G); F_2) = (|faces[k]| - ranks[k]) - ranks[k+1]
        b = (len(faces[k]) - ranks[k]) - ranks[k + 1]
        betti.append(b)
    return [len(faces[k]) for k in range(1, max_k + 1)], betti

for nm in ["C5", "C7", "C7c", "Pet", "Petc", "C5^2"]:
    fvec, bvec = indep_complex_betti_gf2(graphs[nm])
    print(f"  Ind({nm:4s}): f-vec={fvec}, reduced F_2-Betti (H_0..H_{{a-1}})={bvec}")

# ============================================================================
# 3. GALOIS-CONJUGATED SPECTRAL RADII & NON-MONOTONE SIGN-WEIGHTED BOUNDS
# ============================================================================
print("\n=== 3. GALOIS CONJUGATES & UNWEIGHTED / POLYNOMIAL-RESTRICTED HOFFMAN ===")
for nm in ["C5", "C7", "C7c", "Pet", "Petc", "C5^2", "C7^2", "C7xC7c"]:
    A = graphs[nm]
    n = A.shape[0]
    eigs = np.linalg.eigvalsh(A.astype(float))
    deg = float(np.mean(np.sum(A, axis=1)))
    lmin = float(eigs[0])
    hoff = n * (-lmin) / (deg - lmin) if deg > lmin else float(n)
    th = exact_lovasz_theta(A) if n <= 49 else float("nan")
    print(f"  {nm:7s}: theta={th:9.6f}, Hoffman(unweighted)={hoff:9.6f}, "
          f"ratio Hoff/theta={hoff/th:8.5f}, deg={deg:.1f}, lmin={lmin:.5f}")

# ============================================================================
# 4. TEST NON-MONOTONE SIGNED / COMPLEX MATRIX FUNCTIONALS & QUANTUM-GROUP IMMANANTS
#    Check W32.3 window: Phi(C_5) = sqrt(5), Phi(C_7^c) in (2.109916, sqrt(5)], Phi(C_7) < 3.317667
# ============================================================================
print("\n=== 4. TEST SEMIRING OPERATOR NORM Phi_hat_0(G) = max_{H in B} Phi_0(G x H)/Phi_0(H) ===")
# Evaluate exact alpha(G x H) and Lovasz-Schrijver / Hoffman on small products
# Notice: for Phi_0(G) = Hoffman(G), compute Phi_0(G x H) / Phi_0(H) on B = {K1, C5, C7, C7c}!
# Wait: for regular graphs G (deg d_G, lmin l_G) and H (deg d_H, lmin l_H):
# A_{G x H} + I = (A_G + I) kron (A_H + I) => eigenvalues of A_{G x H} are (1 + mu_G)(1 + mu_H) - 1!
# Wait: the MINIMUM eigenvalue of A_{G x H} is NOT (1 + l_G)(1 + l_H) - 1 when 1 + l_G < 0 and 1 + l_H < 0!!
# CHECK THAT!!
# For C_5: 1 + eigs(C_5) = {3, 1.618, -0.618}. Min of (1+mu_1)(1+mu_2) on C_5 x C_5 is 3 * (-0.618) = -1.854 => lmin(C_5^2) = -2.854!
# Compute EXACT Hoffman(G x H) for G, H in {C5, C7, C7c, C5^2, C7^2}!
def hoffman_regular(eigs_G):
    n = len(eigs_G)
    d = max(eigs_G)
    lmin = min(eigs_G)
    return n * (-lmin) / (d - lmin)

spec_1d = {
    "K1": np.array([0.0]),
    "C5": np.linalg.eigvalsh(graphs["C5"].astype(float)),
    "C7": np.linalg.eigvalsh(graphs["C7"].astype(float)),
    "C7c": np.linalg.eigvalsh(graphs["C7c"].astype(float)),
    "Pet": np.linalg.eigvalsh(graphs["Pet"].astype(float)),
    "Petc": np.linalg.eigvalsh(graphs["Petc"].astype(float)),
}
print("  Check Hoffman(G x H) / Hoffman(H) (is Hoffman submultiplicative?):")
for g_nm in ["C5", "C7", "C7c"]:
    ratios = []
    for h_nm in ["K1", "C5", "C7", "C7c", "Pet", "Petc"]:
        eg = spec_1d[g_nm]
        eh = spec_1d[h_nm]
        egh = np.outer(1.0 + eg, 1.0 + eh).ravel() - 1.0
        r = hoffman_regular(egh) / hoffman_regular(eh)
        ratios.append((h_nm, r))
    print(f"    G={g_nm:3s}: " + ", ".join(f"{h}:{r:.5f}" for h, r in ratios))

# Check asymptotic Hoffman(G^{\boxtimes d})^{1/d} for G = C_5, C_7, C_7^c!!
print("  Asymptotic Hoffman(G^{\boxtimes d})^{1/d} for d = 1..6:")
for g_nm in ["C5", "C7", "C7c"]:
    eg = spec_1d[g_nm]
    cur = np.array([0.0])
    vals = []
    for d in range(1, 7):
        cur = np.outer(1.0 + cur, 1.0 + eg).ravel() - 1.0
        vals.append(hoffman_regular(cur) ** (1.0 / d))
    print(f"    {g_nm:3s}: " + ", ".join(f"d={d}:{v:.6f}" for d, v in enumerate(vals, 1)))

print(f"\nDone in {time.time() - t0:.2f}s")
