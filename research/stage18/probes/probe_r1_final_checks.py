"""Stage 18 Mind 3: Final Round 1 Verification Checks:
1. Search for d=8, k=3 and d=11, k=4 linear codes avoiding S_0 \ {0} (testing how close rho_+^*(C_7) gets to 1!).
2. Exact Box(G^c) (INCLUDING empty-set cells!) Z_2-Stiefel-Whitney height vs Hom(K_2, G^c) on K2, K3, C4, C5, C6, C7, C7c.
3. Exact reduced F_2-Betti numbers of Ind(C_5 x C_7) and Ind(C_7^c x C_7^c) and check if Z_{C_5^2 x C_4} complex-root
   threshold generalizes to C_5^2 x P_k / C_7 x C_7.
"""
import math
import time
import numpy as np

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 7.0 / THETA_C7
rng = np.random.default_rng(1818)

# ============================================================================
# 1. INTENSIVE SEARCH FOR d=8 k=3 (AND d=11 k=4) LINEAR CODES AVOIDING S_0 \ {0}
# ============================================================================
print("=== 1. INTENSIVE LINEAR CODE SEARCH IN F_7^d AVOIDING S_0 \\ {0} ===")

def build_proj_lines(k):
    lines = []
    for lead in range(k):
        # entries before lead are 0, entry lead is 1, rest arbitrary in 0..6
        rest = k - 1 - lead
        for idx in np.ndindex(*([7] * rest)):
            v = [0] * lead + [1] + list(idx)
            lines.append(v)
    return np.array(lines, dtype=np.int8)

def search_linear_code(d, k, n_restarts=150, steps=250):
    L = build_proj_lines(k)  # ((7^k - 1)/6, k)
    nL = L.shape[0]
    best_bad = nL
    best_P = None
    for rs in range(n_restarts):
        # Systematic form [I_k | R] is NOT required (actually I_k has weight-1 rows -> bad!), so random P!
        P = rng.integers(0, 7, size=(k, d), dtype=np.int8)
        V = (L @ P) % 7
        def count_bad(Vmat):
            h1 = np.any((Vmat == 1) | (Vmat == 6), axis=1)
            h2 = np.any((Vmat == 2) | (Vmat == 5), axis=1)
            h3 = np.any((Vmat == 3) | (Vmat == 4), axis=1)
            return int(np.sum(~(h1 & h2 & h3)))
        cur = count_bad(V)
        for st in range(steps):
            if cur == 0:
                break
            r = int(rng.integers(0, k))
            c = int(rng.integers(0, d))
            old = P[r, c]
            best_v = old
            best_b = cur
            # Only column c of V changes!
            col_base = (V[:, c] - L[:, r] * old) % 7
            # Check all 6 other values fast
            h1_other = np.any(((V == 1) | (V == 6)) & (np.arange(d) != c), axis=1)
            h2_other = np.any(((V == 2) | (V == 5)) & (np.arange(d) != c), axis=1)
            h3_other = np.any(((V == 3) | (V == 4)) & (np.arange(d) != c), axis=1)
            for val in range(7):
                if val == old:
                    continue
                nc = (col_base + L[:, r] * val) % 7
                h1 = h1_other | (nc == 1) | (nc == 6)
                h2 = h2_other | (nc == 2) | (nc == 5)
                h3 = h3_other | (nc == 3) | (nc == 4)
                nb = int(np.sum(~(h1 & h2 & h3)))
                if nb <= best_b:  # allow plateau moves!
                    if nb < best_b or rng.random() < 0.25:
                        best_b = nb
                        best_v = val
            if best_v != old:
                P[r, c] = best_v
                V[:, c] = (col_base + L[:, r] * best_v) % 7
                cur = best_b
        if cur < best_bad:
            best_bad = cur
            best_P = P.copy()
        if best_bad == 0:
            break
    return best_bad, nL, best_P

for d, k, nr, st in [(8, 3, 250, 250), (10, 4, 40, 180), (11, 4, 80, 250), (12, 4, 40, 200)]:
    bb, nl, bP = search_linear_code(d, k, n_restarts=nr, steps=st)
    rho_rate = (7.0 ** (k / d)) / THETA_C7C
    c7c_rate = 7.0 ** (k / d)
    print(f"  d={d:2d}, k={k} (|C|={7**k:4d}, lines={nl:3d}): min_bad={bb:3d}/{nl:3d} | "
          f"if 0 => alpha(C7c^d)^(1/d)>={c7c_rate:.6f}, rho_+^(1/d)>={rho_rate:.6f}")
    if bb == 0:
        print(f"    *** FOUND EXACT ZERO-BAD LINEAR CODE (d={d}, k={k})!! P = {bP.tolist()} ***")

# ============================================================================
# 2. EXACT Box(G^c) (INCLUDING EMPTY-SET CELLS!) vs Hom(K_2, G^c) Z_2-HEIGHT
# ============================================================================
print("\n=== 2. EXACT Box(G^c) (WITH EMPTY-SET CELLS) vs Hom(K_2, G^c) STIEFEL-WHITNEY HEIGHT ===")

def make_cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A

def make_compl(A):
    n = A.shape[0]
    return 1 - np.eye(n, dtype=int) - A

def box_stiefel_whitney(H_adj):
    """Exact Matousek-Ziegler Box(H) simplicial complex:
       Vertices: V(H) x {+, -} (represented by (1<<v, 0) and (0, 1<<v)).
       Simplices (cells): pairs (A, B) of disjoint subsets of V(H), NOT both empty,
       such that:
         - every a in A is adj to every b in B,
         - if A != empty, CN(A) != empty (i.e. A has at least one common neighbor in H),
         - if B != empty, CN(B) != empty.
       Dimension of (A, B) is |A| + |B| - 1!
       Wait: note dim shift! In Box(H), a 0-simplex is ({v}, empty) or (empty, {v}), dim = 1 + 0 - 1 = 0!
       And Theorem (Matousek-Ziegler): ind_{Z_2}(Box(H)) + 1 <= chi(H), and for K_k:
       Box(K_k) = boundary of k-cross-polytope = S^{k-1}? NO! Wait: on K_2 = {0,1}:
       Cells: (0,empty), (1,empty), (empty,0), (empty,1) [dim 0]; (0,1), (1,0) [dim 1].
       That's TWO disjoint edges? No, (0,1) connects (0,empty) to (empty,1), and (1,0) connects (1,empty) to (empty,0)!
       So Box(K_2) = two disjoint intervals = S^0! ind_{Z_2}(S^0) = 0, and chi(K_2) = 2 = ind + 2!!
       Wait: check K_3 = {0,1,2}:
       Vertices (dim 0): 6 vertices (i,0) and (0,i).
       Edges (dim 1): (i, j) [6 edges], PLUS ({i,j}, empty) [3 edges, since CN({i,j})={k} != empty!], PLUS (empty, {i,j}) [3 edges]!
       Total 12 edges! And 2-cells (dim 2): ({i,j}, {k}) [3], ({k}, {i,j}) [3] = 6 triangles!
       Look at that: 6 vertices, 12 edges, 6 triangles = TWO disjoint cones? No, a triangulated S^1 x I?
       Check Euler char: 6 - 12 + 6 = 0 => S^1!! ind_{Z_2}(Box(K_3)) = 1 => ind + 2 = 3 = chi(K_3)!!
       Wait: let's verify! In Matousek-Ziegler (2004), Def 2.1:
       For K_k: Box(K_k) is homotopy equivalent to S^{k-2}, so ind_{Z_2}(Box(H)) + 2 <= chi(H)!!
    """
    n = H_adj.shape[0]
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if H_adj[i, j]:
                m |= (1 << j)
        nbr[i] = m
    # Enumerate all subsets S (including empty=0) with valid CN (for S != 0, CN(S) != 0)
    valid_sets = [(0, (1 << n) - 1)]
    def enum_S(start, mask, cn):
        if mask != 0:
            valid_sets.append((mask, cn))
        for v in range(start, n):
            ncn = cn & nbr[v]
            if ncn != 0:
                enum_S(v + 1, mask | (1 << v), ncn)
    enum_S(0, 0, (1 << n) - 1)
    valid_set_masks = {m for m, _ in valid_sets}

    quot_cells = {}
    total_cells = 0
    for a_mask, cn in valid_sets:
        # Enumerate subsets b_mask of cn such that b_mask in valid_set_masks, not both 0, and a_mask < b_mask
        if a_mask == 0:
            for b_mask, _ in valid_sets:
                if b_mask > 0:
                    dim = b_mask.bit_count() - 1
                    quot_cells.setdefault(dim, []).append((0, b_mask))
                    total_cells += 2
        else:
            ka = a_mask.bit_count()
            # b_mask subset of cn, disjoint from a_mask (automatic since H has no self-loops)
            sub = cn
            while sub > 0:
                if a_mask < sub and (sub in valid_set_masks):
                    dim = ka + sub.bit_count() - 1
                    quot_cells.setdefault(dim, []).append((a_mask, sub))
                    total_cells += 2
                sub = (sub - 1) & cn
    max_d = max(quot_cells.keys()) if quot_cells else -1
    if max_d < 0:
        return [], -1, 0

    idx_map = {d: {c: i for i, c in enumerate(quot_cells.get(d, []))} for d in range(max_d + 1)}
    d_plus, d_minus = {}, {}
    for dim in range(1, max_d + 1):
        cells = quot_cells.get(dim, [])
        prev = idx_map.get(dim - 1, {})
        dp_list, dm_list = [], []
        for a_mask, b_mask in cells:
            pm = mm = 0
            # Delete any element from a_mask (allowed even if |a_mask|==1, since b_mask != 0!)
            tmp = a_mask
            while tmp:
                lsb = tmp & -tmp
                na = a_mask ^ lsb
                if na < b_mask:
                    pm ^= (1 << prev[(na, b_mask)])
                else:
                    mm ^= (1 << prev[(b_mask, na)])
                tmp ^= lsb
            # Delete any element from b_mask (allowed if a_mask != 0 or |b_mask| > 1)
            tmp = b_mask
            while tmp:
                lsb = tmp & -tmp
                nb = b_mask ^ lsb
                if a_mask != 0 or nb != 0:
                    if a_mask < nb:
                        pm ^= (1 << prev[(a_mask, nb)])
                    else:
                        mm ^= (1 << prev[(nb, a_mask)])
                tmp ^= lsb
            dp_list.append(pm)
            dm_list.append(mm)
        d_plus[dim] = dp_list
        d_minus[dim] = dm_list

    def nullspace_gf2(cols_masks, n_vars):
        pivots = {}
        ker = []
        for j in range(n_vars):
            val = cols_masks[j]
            comb = 1 << j
            while val:
                msb = val.bit_length() - 1
                if msb in pivots:
                    pv, pc = pivots[msb]
                    val ^= pv
                    comb ^= pc
                else:
                    pivots[msb] = (val, comb)
                    break
            else:
                ker.append(comb)
        return ker

    def apply_mat(cols_masks, vec_mask):
        out = 0
        tmp = vec_mask
        while tmp:
            lsb = tmp & -tmp
            j = lsb.bit_length() - 1
            out ^= cols_masks[j]
            tmp ^= lsb
        return out

    def make_basis(vecs):
        b = {}
        for v in vecs:
            cur = v
            while cur:
                msb = cur.bit_length() - 1
                if msb in b:
                    cur ^= b[msb]
                else:
                    b[msb] = cur
                    break
        return b

    Z_vecs = {}
    q_betti = []
    for k in range(max_d + 1):
        nk = len(quot_cells.get(k, []))
        if k == 0:
            Z_vecs[0] = [1 << j for j in range(nk)]
        else:
            dQ = [d_plus[k][j] ^ d_minus[k][j] for j in range(nk)]
            Z_vecs[k] = nullspace_gf2(dQ, nk)
        if k < max_d:
            nk1 = len(quot_cells.get(k + 1, []))
            dQ1 = [d_plus[k + 1][j] ^ d_minus[k + 1][j] for j in range(nk1)]
            B_k = make_basis(dQ1)
        else:
            B_k = {}
        q_betti.append(len(Z_vecs[k]) - len(B_k))

    sw_h = -1
    for k in range(max_d + 1):
        for z in Z_vecs[k]:
            cur = z
            for step in range(k, 0, -1):
                cur = apply_mat(d_plus[step], cur)
            if cur.bit_count() % 2 == 1:
                sw_h = k
                break
    return q_betti, sw_h, total_cells

for nm, A in [
    ("K2", make_compl(np.zeros((2, 2), dtype=int))),
    ("K3", make_compl(np.zeros((3, 3), dtype=int))),
    ("E2", np.zeros((2, 2), dtype=int)),
    ("E3", np.zeros((3, 3), dtype=int)),
    ("C4", make_cycle(4)),
    ("C5", make_cycle(5)),
    ("C6", make_cycle(6)),
    ("C7", make_cycle(7)),
    ("C7c", make_compl(make_cycle(7))),
]:
    qb, swh, nc = box_stiefel_whitney(make_compl(A))
    print(f"  G={nm:4s} (H=G^c): |cells(Box)|={nc:4d}, H_*(Box/Z_2; F_2)={qb}, "
          f"ht_Z2={swh} => Phi_Box(G) = ht+2 = {swh + 2}")

print(f"\nDone in {time.time() - t0:.2f}s")
