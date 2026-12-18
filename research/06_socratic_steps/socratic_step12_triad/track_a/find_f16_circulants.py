"""
Track A - Attack 2(a): Find exact minimal GF(16) circulant fitting matrices of C_5^{*n}
for n = 2, 3, 4, 5, 6 and crack the EXACT algebraic structure (and its n -> infinity limit!).

Key trick from Step 2 & Step 4:
1. On C_5, the 5 characters split into {0}, {1, 4}, {2, 3} OR in 2D via the subgroup <1,2> of size 5!
2. Even better: remember in GF(16), the 1D function on {-1, 0, 1} spanned by {1, zeta^x, zeta^{2x}, zeta^{3x}, zeta^{4x}}
   has ONLY 3 values (x = -1, 0, +1).
   In fact, let u_1(x) = w^{1_{x!=0}} = w zeta^x + w^2 zeta^{3x} (2 terms!) and u_2(x) = w^{2*1_{x!=0}} = w^2 zeta^{2x} + w zeta^{4x} (2 terms!).
   WAIT A SECOND!! What about the **NON-EVEN** 2-term polynomials on {-1, 0, 1}?!
   On S_2 = {-1, 0, 1}^2, check ALL 3-term polynomials P(x_1, x_2) that vanish on 0? No, wait:
   In Step 2, `G_1 = w^2 + w u + e_2`, `G_2 = w + w^2 u + e_2`!
   LOOK AT u = zeta^{x_1} + zeta^{x_2}? No: what if u = (x_1 == 0) + (x_2 == 0) — we checked that!
   WAIT: WHAT IF `u` IS THE VALUE ON THE **QUOTIENT** Z_5^2 / <(1,2)>?!
   NO! Look at our 1D identity:
   For ANY x in {-1, 0, 1}, let's check ALL 3-term functions on S_2 that equal a function of u(x1,x2)
   for EVERY linear map u: Z_5^2 -> Z_5 (not just x1+2x2!), AND let's run exact GF(16) sparse-nullspace
   / CP-SAT / greedy-matroid search directly on C_5^{*3} (125 cols, 27 rows) and C_5^{*4} (625 cols, 81 rows)!
"""
import numpy as np
from itertools import product, combinations
import random

def gf16_mul(a, b):
    res = 0
    for _ in range(4):
        if b & 1: res ^= a
        hi = a & 8
        a = (a << 1) & 15
        if hi: a ^= 3
        b >>= 1
    return res

M16 = [[gf16_mul(a, b) for b in range(16)] for a in range(16)]
INV16 = [0] + [next(b for b in range(1, 16) if M16[a][b] == 1) for a in range(1, 16)]
def pow16(a, e):
    if a == 0: return 1 if e == 0 else 0
    r = 1
    for _ in range(e % 15): r = M16[r][a]
    return r

ZETA = pow16(2, 3)   # order 5
W = pow16(2, 5)      # order 3
W2 = M16[W][W]
ZP = [pow16(ZETA, k) for k in range(5)]

def gf16_solve_vec(cols_list, target):
    """Given k columns (each a list of length m over GF(16)), solve sum c_j cols_list[j] = target."""
    m = len(target)
    k = len(cols_list)
    A = [[cols_list[j][i] for j in range(k)] + [target[i]] for i in range(m)]
    r = 0; pivs = []
    for c in range(k + 1):
        piv = next((i for i in range(r, m) if A[i][c] != 0), None)
        if piv is None: continue
        if c == k: return None
        A[r], A[piv] = A[piv], A[r]
        inv = INV16[A[r][c]]
        A[r] = [M16[x][inv] for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] ^ M16[f][A[r][j]] for j in range(k + 1)]
        pivs.append(c); r += 1
        if r == m: break
    x = [0] * k
    for ri, ci in enumerate(pivs): x[ci] = A[ri][k]
    return x

def find_sparse_circulant_gf16(n, n_trials=400, seed=42):
    """
    Fast randomized matroid-basis / LP-inspired basis-exchange search for minimum-weight solution of
    sum_{a in A} c_a zeta^{a . x} = delta_0(x) for all x in {-1, 0, 1}^n over GF(16)!
    Notice: The evaluation matrix C has 3^n rows and 5^n columns!
    Any basic solution has weight <= 3^n.
    We can do fast pivot-based weight reduction (Simplex-like basis exchange over GF(16)!)
    starting from random minimal bases containing the target!
    """
    Sn = list(product([-1, 0, 1], repeat=n))
    m = len(Sn)  # 3^n
    zero_idx = Sn.index((0,)*n)
    freqs = list(product(range(5), repeat=n))
    N = len(freqs)  # 5^n

    # Precompute C as uint8 array (m, N)
    Sn_arr = np.array(Sn, dtype=np.int32)
    F_arr = np.array(freqs, dtype=np.int32)
    dots = (Sn_arr @ F_arr.T) % 5
    ZP_arr = np.array(ZP, dtype=np.uint8)
    C = ZP_arr[dots]  # (m, N)
    target = np.zeros(m, dtype=np.uint8)
    target[zero_idx] = 1

    # Fast vectorized GF(16) multiply table
    M16_np = np.array(M16, dtype=np.uint8)
    INV16_np = np.array(INV16, dtype=np.uint8)

    # First: check if we know a nice structured starting solution, or find a basis of C!
    # Actually: let's express target in a random basis B of size m, then greedily swap columns to reduce weight!
    rng = random.Random(seed)
    best_wt = 10**9
    best_sol = None

    for trial in range(n_trials):
        # Build a random full-rank basis of m columns (preferring low-weight or random order)
        perm = list(range(N))
        rng.shuffle(perm)
        # Incremental RREF of M = [C[:, basis] | target] of shape (m, m+1)
        # Actually, maintain B_inv (m, m) via Sherman-Morrison over GF(16)!
        # Even simpler: collect m linearly independent columns from perm:
        basis = []
        # Maintain reduced echelon rows of chosen columns + inverse transform T (so T @ C[:, basis] = I_r)
        T = np.zeros((m, m), dtype=np.uint8)
        for i in range(m): T[i, i] = 1
        r = 0
        for col_idx in perm:
            # Apply T to C[:, col_idx]
            v = np.zeros(m, dtype=np.uint8)
            col = C[:, col_idx]
            for i in range(m):
                # dot product T[i] . col in GF(16)
                acc = 0
                Ti = T[i]
                # Use fast numpy lookup:
                vals = M16_np[Ti, col]
                v[i] = np.bitwise_xor.reduce(vals)
            # Find pivot in rows r..m-1
            piv = -1
            for i in range(r, m):
                if v[i] != 0:
                    piv = i; break
            if piv == -1:
                continue
            # Swap rows r and piv in T and v
            if piv != r:
                T[[r, piv]] = T[[piv, r]]
                v[r], v[piv] = v[piv], v[r]
            inv = INV16_np[v[r]]
            T[r] = M16_np[T[r], inv]
            v[r] = 1
            # Eliminate v in all other rows
            for i in range(m):
                if i != r and v[i] != 0:
                    T[i] ^= M16_np[T[r], v[i]]
            basis.append(col_idx)
            r += 1
            if r == m:
                break
        # Now T @ C[:, basis] == I_m!
        # So representation of target in `basis` is x = T[:, zero_idx]!
        x = T[:, zero_idx].copy()
        wt = int(np.count_nonzero(x))

        # Local search (basis exchange): try replacing a nonzero basis column by a non-basis column
        # such that the new weight strictly decreases (or stays equal with random walk)!
        # For any non-basis column j, its coords in `basis` are u = T @ C[:, j].
        # If we pivot column j into position p (where u[p] != 0), the new solution is:
        #   x'[p] = x[p] / u[p]
        #   x'[i] = x[i] ^ (u[i] * x'[p]) for i != p!
        # Notice: if x[p] != 0, then ANY i != p with x[i] != 0 and u[i] * x'[p] == x[i] BECOMES ZERO!
        # And any i != p with x[i] == 0 and u[i] != 0 BECOMES NONZERO!
        # So for each candidate column j, we can test ALL p with u[p] != 0 and x[p] != 0 in O(m) time!
        # Precompute U = T @ C? On n=3 (m=27, N=125), U is tiny (27x125)!
        # Let's maintain U = T @ C directly!! Updating U on a single pivot takes ONE vectorized row op!!
        U = np.zeros((m, N), dtype=np.uint8)
        for i in range(m):
            # U[i] = XOR_k M16[T[i, k], C[k, :]]
            acc = np.zeros(N, dtype=np.uint8)
            Ti = T[i]
            for k in range(m):
                if Ti[k] != 0:
                    acc ^= M16_np[Ti[k], C[k]]
            U[i] = acc

        in_basis = np.zeros(N, dtype=bool)
        in_basis[basis] = True

        for step in range(200):
            nz_rows = np.where(x != 0)[0]
            cur_wt = len(nz_rows)
            if cur_wt < best_wt:
                best_wt = cur_wt
                best_sol = [(freqs[basis[i]], int(x[i])) for i in nz_rows]
            # Evaluate best swap across all non-basis columns (fast vectorized!)
            best_delta = 0
            best_moves = []
            # For each nonzero row p, x_p = x[p]. For each non-basis col j with U[p, j] != 0:
            # scale s = x[p] / U[p, j]; new x'[i] = x[i] ^ (s * U[i, j]) for i != p, x'[p] = s != 0.
            # Vectorize over all j for fixed p!
            non_b = np.where(~in_basis)[0]
            U_nb = U[:, non_b]  # (m, N-m)
            for p in nz_rows:
                up = U_nb[p]
                valid = np.where(up != 0)[0]
                if len(valid) == 0: continue
                # s = x[p] * inv(up[valid])
                s = M16_np[x[p], INV16_np[up[valid]]]  # (V,)
                # new_x = x[:, None] ^ M16_np[s[None, :], U_nb[:, valid]]
                new_x = x[:, None] ^ M16_np[U_nb[:, valid], s[None, :]]
                new_x[p, :] = s
                wts_new = np.count_nonzero(new_x, axis=0)
                min_w = int(wts_new.min())
                delta = min_w - cur_wt
                if delta < best_delta:
                    best_delta = delta
                    best_moves = [(p, int(non_b[valid[idx]])) for idx in np.where(wts_new == min_w)[0]]
                elif delta == best_delta and delta <= 0 and len(best_moves) < 20:
                    for idx in np.where(wts_new == min_w)[0][:5]:
                        best_moves.append((p, int(non_b[valid[idx]])))
            if not best_moves or (best_delta == 0 and step > 40):
                break
            if best_delta == 0 and rng.random() < 0.3:
                break
            p, j_in = rng.choice(best_moves)
            # Perform pivot (p, j_in) on U and x!
            inv_u = INV16_np[U[p, j_in]]
            U[p] = M16_np[U[p], inv_u]
            x[p] = M16_np[x[p], inv_u]
            col_j = U[:, j_in].copy()
            for i in range(m):
                if i != p and col_j[i] != 0:
                    U[i] ^= M16_np[U[p], col_j[i]]
                    x[i] ^= M16_np[x[p], col_j[i]]
            in_basis[basis[p]] = False
            in_basis[j_in] = True
            basis[p] = j_in

    # Verify best_sol!
    vals = np.zeros(m, dtype=np.uint8)
    for freq, coeff in best_sol:
        idx = freqs.index(freq)
        vals ^= M16_np[coeff, C[:, idx]]
    assert np.array_equal(vals, target), "Verification FAILED!"
    print(f"C_5^{{*{n}}} over GF(16): BEST VERIFIED WEIGHT = {best_wt} (rate = {best_wt**(1/n):.6f}, ratio to 2^n = {best_wt / 2**n:.4f})")
    return best_wt, best_sol

if __name__ == '__main__':
    w2, s2 = find_sparse_circulant_gf16(2, n_trials=20)
    print("  n=2 sol:", s2)
    w3, s3 = find_sparse_circulant_gf16(3, n_trials=120)
    print("  n=3 sol:", sorted(s3))
    w4, s4 = find_sparse_circulant_gf16(4, n_trials=40)
    print("  n=4 sol (first 25):", sorted(s4)[:25])
