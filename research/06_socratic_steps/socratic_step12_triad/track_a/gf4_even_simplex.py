"""
Track A - Attack 2(a): Fast GF(4) simplex basis-exchange on EVEN F_4-circulants of C_5^{*n}
for n = 2, 3, 4, 5, 6!
Remember:
  - Rows = (3^n + 1)/2 even orbits of {-1, 0, 1}^n (n=4: 41, n=5: 122, n=6: 365!)
  - Cols = (5^n + 1)/2 even pairs {a, -a} of Z_5^n (n=4: 313, n=5: 1563, n=6: 7813!)
  - Every entry is in F_4 = {0, 1, 2(w), 3(w^2)}!
  - Support size = 1 (if col 0 active) + 2 * (# nonzero non-zero cols)!
Let's find the exact 21-term (n=4), n=5, and n=6 solutions and crack the ALL-n recursive law!
"""
import numpy as np
from itertools import product
import random

# F_4 = {0, 1, 2(w), 3(w^2)}: add is XOR, mul table:
M4 = np.array([
    [0, 0, 0, 0],
    [0, 1, 2, 3],
    [0, 2, 3, 1],
    [0, 3, 1, 2],
], dtype=np.uint8)
INV4 = np.array([0, 1, 3, 2], dtype=np.uint8)
F4_STR = {0: '0', 1: '1', 2: 'w', 3: 'w2'}

def build_even_f4_matrix(n):
    Sn = list(product([-1, 0, 1], repeat=n))
    s_reps = []
    seen_s = set()
    for x in Sn:
        nx = tuple(-c for c in x)
        if nx not in seen_s:
            seen_s.add(x)
            s_reps.append(x)
    freqs = list(product(range(5), repeat=n))
    f_reps = []
    seen_f = set()
    for a in freqs:
        na = tuple((-c) % 5 for c in a)
        if na not in seen_f:
            seen_f.add(a)
            f_reps.append(a)
    # Ensure (0,...,0) is col 0 and row 0!
    z = (0,)*n
    s_reps.remove(z); s_reps.insert(0, z)
    f_reps.remove(z); f_reps.insert(0, z)

    s_arr = np.array(s_reps, dtype=np.int32)
    f_arr = np.array(f_reps, dtype=np.int32)
    dots = (s_arr @ f_arr.T) % 5
    # Map dot -> F_4 value of E_a(x) = zeta^{a.x} + zeta^{-a.x}:
    # dot=0 -> 0, dot in {1,4} -> 3 (w^2), dot in {2,3} -> 2 (w)
    # (for col 0: constant 1 everywhere!)
    lut = np.array([0, 3, 2, 2, 3], dtype=np.uint8)
    C = lut[dots]
    C[:, 0] = 1
    return s_reps, f_reps, C

def gf4_simplex_search(n, n_trials=200, max_steps=300, seed=42):
    s_reps, f_reps, C = build_even_f4_matrix(n)
    m, N = C.shape  # m = (3^n+1)/2, N = (5^n+1)/2
    target = np.zeros(m, dtype=np.uint8)
    target[0] = 1
    col_wts = np.full(N, 2, dtype=np.int32)
    col_wts[0] = 1

    rng = random.Random(seed)
    best_wt = 10**9
    best_sol = None

    for trial in range(n_trials):
        # Build random basis (always prefer col 0 first with 80% prob, since c_0 = 1 is forced by row 0!)
        # Wait: ROW 0 of C has C[0, 0] = 1 and C[0, j] = 0 for ALL j >= 1!!
        # BECAUSE at x = 0, E_a(0) = 1 + 1 = 0 for EVERY a != 0!!
        # OH!! THAT MEANS c_0 == 1 IS 100% FORCED, AND WE ONLY NEED TO SOLVE
        #   sum_{j>=1} c_j E_{a_j}(x) = 1   for ALL x in s_reps[1:]!!
        # That drops row 0 and col 0 immediately!
        Csub = C[1:, 1:]  # (m-1, N-1)
        ms, Ns = Csub.shape
        tgt = np.ones(ms, dtype=np.uint8)

        perm = list(range(Ns))
        # Slightly bias toward sparser/low-weight frequencies on half the trials
        if trial % 2 == 1:
            perm.sort(key=lambda j: (sum(1 for c in f_reps[j+1] if c != 0), rng.random()))
        else:
            rng.shuffle(perm)

        # Find full-rank basis of ms columns and compute U = B^{-1} Csub, x = B^{-1} tgt!
        # Vectorized Gaussian elimination over F_4 on T (ms x ms):
        T = np.eye(ms, dtype=np.uint8)
        basis = []
        r = 0
        for col_idx in perm:
            col = Csub[:, col_idx]
            # v = T @ col in F_4
            v = np.zeros(ms, dtype=np.uint8)
            nz_c = np.where(col != 0)[0]
            for k in nz_c:
                v ^= M4[T[:, k], col[k]]
            piv = -1
            for i in range(r, ms):
                if v[i] != 0:
                    piv = i; break
            if piv == -1:
                continue
            if piv != r:
                T[[r, piv]] = T[[piv, r]]
                v[r], v[piv] = v[piv], v[r]
            if v[r] != 1:
                inv = INV4[v[r]]
                T[r] = M4[T[r], inv]
                v[r] = 1
            other = np.where(v != 0)[0]
            for i in other:
                if i != r:
                    T[i] ^= M4[T[r], v[i]]
            basis.append(col_idx)
            r += 1
            if r == ms:
                break
        # x = T @ ones (XOR across all cols of T)
        x = np.bitwise_xor.reduce(T, axis=1)
        # U = T @ Csub
        U = np.zeros((ms, Ns), dtype=np.uint8)
        for k in range(ms):
            ck = Csub[k]
            Tk = T[:, k]
            nz_t = np.where(Tk != 0)[0]
            for i in nz_t:
                U[i] ^= M4[Tk[i], ck]

        in_basis = np.zeros(Ns, dtype=bool)
        in_basis[basis] = True

        no_imp = 0
        for step in range(max_steps):
            nz_rows = np.where(x != 0)[0]
            cur_pairs = len(nz_rows)
            cur_wt = 1 + 2 * cur_pairs
            if cur_wt < best_wt:
                best_wt = cur_wt
                best_sol = [(f_reps[basis[i] + 1], int(x[i])) for i in nz_rows]
            non_b = np.where(~in_basis)[0]
            U_nb = U[:, non_b]
            best_delta = 0
            best_moves = []
            # Scan all active rows p for improving pivot!
            for p in nz_rows:
                up = U_nb[p]
                valid = np.where(up != 0)[0]
                if len(valid) == 0: continue
                s = M4[x[p], INV4[up[valid]]]
                new_x = x[:, None] ^ M4[U_nb[:, valid], s[None, :]]
                new_x[p, :] = s
                wts_new = np.count_nonzero(new_x, axis=0)
                min_w = int(wts_new.min())
                delta = min_w - cur_pairs
                if delta < best_delta:
                    best_delta = delta
                    best_moves = [(p, int(non_b[valid[idx]])) for idx in np.where(wts_new == min_w)[0][:10]]
                elif delta == best_delta and delta <= 0 and len(best_moves) < 20:
                    for idx in np.where(wts_new == min_w)[0][:4]:
                        best_moves.append((p, int(non_b[valid[idx]])))
            if not best_moves:
                break
            if best_delta < 0:
                no_imp = 0
            else:
                no_imp += 1
                if no_imp > 15:
                    break
            p, j_in = rng.choice(best_moves)
            inv_u = INV4[U[p, j_in]]
            if inv_u != 1:
                U[p] = M4[U[p], inv_u]
                x[p] = M4[x[p], inv_u]
            col_j = U[:, j_in].copy()
            nz_j = np.where(col_j != 0)[0]
            for i in nz_j:
                if i != p:
                    U[i] ^= M4[U[p], col_j[i]]
                    x[i] ^= M4[x[p], col_j[i]]
            in_basis[basis[p]] = False
            in_basis[j_in] = True
            basis[p] = j_in

    # Independent verification on ALL 3^n points!
    vals = np.ones(m, dtype=np.uint8)
    for freq, coeff in best_sol:
        idx = f_reps.index(freq)
        vals ^= M4[coeff, C[:, idx]]
    assert vals[0] == 1 and np.all(vals[1:] == 0), "VERIFICATION FAILED!"
    print(f"C_5^{{*{n}}} EVEN F_4: BEST VERIFIED WT = {best_wt} ({(best_wt-1)//2} pairs + 1) | rate = {best_wt**(1/n):.6f} | wt/2^n = {best_wt/2**n:.4f} (Thm11.2 floor = {1.25*2**n:.1f})")
    return best_wt, best_sol

if __name__ == '__main__':
    for n, trials in [(2, 10), (3, 50), (4, 80), (5, 15)]:
        wt, sol = gf4_simplex_search(n, n_trials=trials, max_steps=200)
        if n <= 4:
            print(f"  n={n} sol: {[(a, F4_STR[c]) for a, c in sorted(sol)]}")
