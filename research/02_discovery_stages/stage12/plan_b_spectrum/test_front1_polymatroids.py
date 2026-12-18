import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import itertools
import numpy as np
from scipy.optimize import linprog


def build_shannon_constraints(n):
    """
    Build elemental Shannon inequalities for a polymatroid h: 2^[n] -> R_{>=0}
    with h(0) = 0 fixed (so variables are masks 1 .. (1<<n)-1, index m-1).
    Elemental inequalities:
    1. Monotonicity: h(N) - h(N \ {i}) >= 0 for i in [n]
    2. Submodularity: h(S u {i}) + h(S u {j}) - h(S) - h(S u {i,j}) >= 0
       for i != j, S subset [n] \ {i, j}.
    Returns (A_ub, b_ub) for A_ub @ x <= b_ub.
    """
    N = (1 << n) - 1
    rows = []

    def var_idx(mask):
        return mask - 1  # mask 0 is fixed 0

    # Monotonicity at full set
    for i in range(n):
        row = np.zeros(N, dtype=float)
        full = N
        without_i = full ^ (1 << i)
        row[var_idx(full)] -= 1.0
        if without_i > 0:
            row[var_idx(without_i)] += 1.0
        rows.append(row)

    # Elemental submodularity
    for i in range(n):
        for j in range(i + 1, n):
            rest = [k for k in range(n) if k != i and k != j]
            for r in range(len(rest) + 1):
                for comb in itertools.combinations(rest, r):
                    S = 0
                    for k in comb:
                        S |= (1 << k)
                    Si = S | (1 << i)
                    Sj = S | (1 << j)
                    Sij = Si | (1 << j)
                    row = np.zeros(N, dtype=float)
                    # Want h(Si)+h(Sj)-h(S)-h(Sij) >= 0 -> -h(Si)-h(Sj)+h(S)+h(Sij) <= 0
                    row[var_idx(Si)] -= 1.0
                    row[var_idx(Sj)] -= 1.0
                    if S > 0:
                        row[var_idx(S)] += 1.0
                    row[var_idx(Sij)] += 1.0
                    rows.append(row)

    A_ub = np.vstack(rows)
    b_ub = np.zeros(len(rows), dtype=float)
    return A_ub, b_ub


def zy_ineq_row(N, A, B, C, D):
    """
    Zhang-Yeung (1998) inequality on 4 disjoint (or arbitrary) bitmasks A, B, C, D:
    2 I(A; B) <= I(C; D) + I(C; A|B?? Wait: let's write exact ZY!)
    Exact Zhang-Yeung (1998):
      2 I(C; D) <= I(A; B) + I(A; C u D) + 3 I(C; D | A) + I(C; D | B)
    Rearranged as LHS - RHS <= 0:
      2 I(C; D) - I(A; B) - I(A; C u D) - 3 I(C; D | A) - I(C; D | B) <= 0
    Expand I(X; Y | Z) = h(X u Z) + h(Y u Z) - h(Z) - h(X u Y u Z).
    """
    row = np.zeros(N, dtype=float)

    def add_I(X, Y, Z, coeff):
        # + coeff * (h(X|Z) + ... ) = coeff * (h(XZ) + h(YZ) - h(Z) - h(XYZ))
        for m, c in [(X | Z, 1.0), (Y | Z, 1.0), (Z, -1.0), (X | Y | Z, -1.0)]:
            if m > 0:
                row[m - 1] += coeff * c

    add_I(C, D, 0, 2.0)
    add_I(A, B, 0, -1.0)
    add_I(A, C | D, 0, -1.0)
    add_I(C, D, A, -3.0)
    add_I(C, D, B, -1.0)
    return row


def index_coding_pm(name, adj, with_zy=False, with_copy=False):
    """
    Undirected graph G on n_v vertices:
    Variables 0..n_v-1 are X_v, variable n_v is Y.
    If with_copy=True, add variable n_v+1 = Y' (1-step Copy Lemma copy of subset over subset!).
    Let's test Copy Lemma cleanly on C_5 first (6 -> 7 vars), and C_7 / C_7^c (8 -> 9 vars).
    """
    n_v = len(adj)
    n = n_v + 1 + (1 if with_copy else 0)
    N = (1 << n) - 1
    A_ub, b_ub = build_shannon_constraints(n)
    eq_rows = []
    eq_rhs = []

    def add_eq(mask_coeffs, rhs):
        r = np.zeros(N, dtype=float)
        for m, c in mask_coeffs:
            if m > 0:
                r[m - 1] += c
        eq_rows.append(r)
        eq_rhs.append(rhs)

    # 1. X_S = |S| for all S subset [n_v]
    for mask in range(1, 1 << n_v):
        add_eq([(mask, 1.0)], float(bin(mask).count("1")))

    # 2. Decoding: H(X_v | Y, X_{N(v)}) = 0 => h(Y u N(v) u {v}) - h(Y u N(v)) = 0
    Y_bit = 1 << n_v
    for v in range(n_v):
        nbr_mask = Y_bit
        for u in adj[v]:
            nbr_mask |= (1 << u)
        add_eq([(nbr_mask | (1 << v), 1.0), (nbr_mask, -1.0)], 0.0)

    extra_ub = []
    if with_zy:
        # Apply ZY to all ordered 4-tuples of singletons and key 2-element blocks
        # For n <= 8, all 4-tuples of singletons = C(8,4)*24 = 1680 (fast!)
        # Plus pairs where A = Y, B = subset, C = v, D = u
        singles = [1 << i for i in range(n_v + 1)]
        for a, b, c, d in itertools.permutations(singles, 4):
            extra_ub.append(zy_ineq_row(N, a, b, c, d))
        # Also include subsets of size 2 for A, B with Y
        for v in range(n_v):
            for u in range(v + 1, n_v):
                for w in range(n_v):
                    if w in (u, v):
                        continue
                    extra_ub.append(zy_ineq_row(N, Y_bit, 1 << w, 1 << u, 1 << v))
                    extra_ub.append(zy_ineq_row(N, 1 << w, Y_bit, 1 << u, 1 << v))

    if with_copy:
        # 1-step Copy Lemma: create copy C' of Y (variable n_v) over A = {0, 1} (or test several A!)
        # Wait: let's test Copy of (Y) over various vertex subsets A!
        # Let's implement a general helper outside, here skip default.
        pass

    if extra_ub:
        A_ub = np.vstack([A_ub, np.vstack(extra_ub)])
        b_ub = np.concatenate([b_ub, np.zeros(len(extra_ub))])

    A_eq = np.vstack(eq_rows)
    b_eq = np.array(eq_rhs, dtype=float)

    c = np.zeros(N, dtype=float)
    c[Y_bit - 1] = 1.0  # minimize h(Y)

    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    print(f"[{name}] zy={with_zy} status={res.status} opt={res.fun:.8f}")
    return res.fun


def make_cycle(n):
    return [[(i - 1) % n, (i + 1) % n] for i in range(n)]


def make_complement(adj):
    n = len(adj)
    return [[j for j in range(n) if j != i and j not in adj[i]] for i in range(n)]


def test_copy_lemma_index_coding(name, adj, A_verts, B_verts):
    """
    Create a copy B' of variable(s) B_mask over A_mask (subset of V u {Y}).
    Using Copy Lemma:
    - (A, B') has same entropy on every subset of A u B' as (A, B).
    - Markov: I(B'; rest | A) = 0, i.e., for every T containing A, h(T u B') = h(T) + h(A u B') - h(A).
    Here let's copy a SINGLE variable b (say b = Y or b = X_0) over A_mask!
    """
    n_v = len(adj)
    n = n_v + 2  # X_0..X_{n_v-1}, Y (idx n_v), B' (idx n_v+1)
    N = (1 << n) - 1
    A_ub, b_ub = build_shannon_constraints(n)
    eq_rows = []
    eq_rhs = []

    def add_eq(mask_coeffs, rhs):
        r = np.zeros(N, dtype=float)
        for m, c in mask_coeffs:
            if m > 0:
                r[m - 1] += c
        eq_rows.append(r)
        eq_rhs.append(rhs)

    # 1. X_S = |S|
    for mask in range(1, 1 << n_v):
        add_eq([(mask, 1.0)], float(bin(mask).count("1")))

    # 2. Decoding for original vars
    Y_bit = 1 << n_v
    copy_bit = 1 << (n_v + 1)
    for v in range(n_v):
        nbr_mask = Y_bit
        for u in adj[v]:
            nbr_mask |= (1 << u)
        add_eq([(nbr_mask | (1 << v), 1.0), (nbr_mask, -1.0)], 0.0)

    # 3. Copy Lemma: copy B_bit over A_mask
    A_mask = 0
    for idx in A_verts:
        A_mask |= (1 << idx)
    assert len(B_verts) == 1
    B_bit = 1 << B_verts[0]

    # Marginal equality on subsets of A_mask: h(S u copy_bit) == h(S u B_bit)
    for sub in range(A_mask + 1):
        if (sub & A_mask) == sub:
            add_eq([(sub | copy_bit, 1.0), (sub | B_bit, -1.0)], 0.0)

    # Markov I(copy_bit; all_orig | A_mask) = 0:
    # For every T subset [0..n_v], h(T u A_mask u copy_bit) - h(T u A_mask) - h(A_mask u copy_bit) + h(A_mask) = 0
    orig_full = (1 << (n_v + 1)) - 1
    for T in range(orig_full + 1):
        TA = T | A_mask
        if TA == A_mask:
            continue
        add_eq([
            (TA | copy_bit, 1.0),
            (TA, -1.0),
            (A_mask | copy_bit, -1.0),
            (A_mask, 1.0),
        ], 0.0)

    A_eq = np.vstack(eq_rows)
    b_eq = np.array(eq_rhs, dtype=float)
    c = np.zeros(N, dtype=float)
    c[Y_bit - 1] = 1.0
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    print(f"[{name} Copy({B_verts} | {A_verts})] opt={res.fun:.8f}")
    return res.fun


def test_d2_zero_error_channel(name, n_v, omega, num_cliques, deg_clique, with_zy=False):
    """
    Test d=2 zero-error channel polymatroid on (U1, U2, Y1, Y2) = 4 variables (0, 1, 2, 3):
    0: U1, 1: U2, 2: Y1, 3: Y2
    Constraints:
    - H(U1) <= log(n_v), H(U2) <= log(n_v)
    - H(Y1) <= log(num_cliques), H(Y2) <= log(num_cliques)
    - H(Y1 | U1) = log(deg_clique), H(Y2 | U2) = log(deg_clique)
    - H(U1 | Y1) <= log(omega), H(U2 | Y2) <= log(omega)
    - Markov: Y1 - U1 - (U2, Y2) and Y2 - U2 - (U1, Y1)
    - Zero-error decoding: H(U1, U2 | Y1, Y2) = 0
    Maximize H(U1, U2). Compare exp(H(U1, U2)/2) against chi_bar_f and alpha_2^(1/2).
    """
    n = 4
    N = (1 << n) - 1
    A_ub, b_ub = build_shannon_constraints(n)
    ub_rows = []
    ub_rhs = []
    eq_rows = []
    eq_rhs = []

    def add_ub(mask_coeffs, rhs):
        r = np.zeros(N, dtype=float)
        for m, c in mask_coeffs:
            if m > 0:
                r[m - 1] += c
        ub_rows.append(r)
        ub_rhs.append(rhs)

    def add_eq(mask_coeffs, rhs):
        r = np.zeros(N, dtype=float)
        for m, c in mask_coeffs:
            if m > 0:
                r[m - 1] += c
        eq_rows.append(r)
        eq_rhs.append(rhs)

    U1, U2, Y1, Y2 = 1, 2, 4, 8
    add_ub([(U1, 1.0)], np.log(n_v))
    add_ub([(U2, 1.0)], np.log(n_v))
    add_ub([(Y1, 1.0)], np.log(num_cliques))
    add_ub([(Y2, 1.0)], np.log(num_cliques))
    add_eq([(U1 | Y1, 1.0), (U1, -1.0)], np.log(deg_clique))
    add_eq([(U2 | Y2, 1.0), (U2, -1.0)], np.log(deg_clique))
    add_ub([(U1 | Y1, 1.0), (Y1, -1.0)], np.log(omega))
    add_ub([(U2 | Y2, 1.0), (Y2, -1.0)], np.log(omega))

    # Markov: I(Y1; U2, Y2 | U1) = 0 => h(U1, Y1) + h(U1, U2, Y2) - h(U1) - h(U1, U2, Y1, Y2) = 0
    add_eq([(U1 | Y1, 1.0), (U1 | U2 | Y2, 1.0), (U1, -1.0), (U1 | U2 | Y1 | Y2, -1.0)], 0.0)
    # Markov: I(Y2; U1, Y1 | U2) = 0
    add_eq([(U2 | Y2, 1.0), (U1 | U2 | Y1, 1.0), (U2, -1.0), (U1 | U2 | Y1 | Y2, -1.0)], 0.0)
    # Zero error: H(U1, U2 | Y1, Y2) = 0
    add_eq([(U1 | U2 | Y1 | Y2, 1.0), (Y1 | Y2, -1.0)], 0.0)

    if with_zy:
        singles = [U1, U2, Y1, Y2]
        for a, b, c, d in itertools.permutations(singles, 4):
            ub_rows.append(zy_ineq_row(N, a, b, c, d))
            ub_rhs.append(0.0)

    A_ub = np.vstack([A_ub, np.vstack(ub_rows)])
    b_ub = np.concatenate([b_ub, np.array(ub_rhs, dtype=float)])
    A_eq = np.vstack(eq_rows)
    b_eq = np.array(eq_rhs, dtype=float)

    c = np.zeros(N, dtype=float)
    c[(U1 | U2) - 1] = -1.0  # maximize h(U1, U2)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    val = -res.fun
    print(f"[d=2 ZeroErr {name}] zy={with_zy} max H(U1,U2)={val:.8f}, exp(H/2)={np.exp(val/2):.8f}")
    return np.exp(val / 2)


if __name__ == "__main__":
    C5 = make_cycle(5)
    C7 = make_cycle(7)
    C7c = make_complement(C7)

    print("=== 1. Index Coding Shannon vs Zhang-Yeung Polymatroid LP ===")
    for name, g in [("C5", C5), ("C7", C7), ("C7c", C7c)]:
        index_coding_pm(name, g, with_zy=False)
        index_coding_pm(name, g, with_zy=True)

    print("\n=== 2. 1-step Copy Lemma on Index Coding ===")
    test_copy_lemma_index_coding("C5", C5, [0, 1], [5])
    test_copy_lemma_index_coding("C5", C5, [0, 2], [5])
    test_copy_lemma_index_coding("C7c", C7c, [0, 1], [7])
    test_copy_lemma_index_coding("C7c", C7c, [0, 2, 4], [7])
    test_copy_lemma_index_coding("C7", C7, [0, 1, 2], [7])

    print("\n=== 3. d=2 Zero-Error Clique Channel Polymatroid LP ===")
    # C5: n=5, omega=2, 5 edges, deg=2
    test_d2_zero_error_channel("C5", 5, 2, 5, 2, with_zy=False)
    test_d2_zero_error_channel("C5", 5, 2, 5, 2, with_zy=True)
    # C7: n=7, omega=2, 7 edges, deg=2
    test_d2_zero_error_channel("C7", 7, 2, 7, 2, with_zy=False)
    test_d2_zero_error_channel("C7", 7, 2, 7, 2, with_zy=True)
    # C7c: n=7, omega=3, 7 triangles {i, i+2, i+4}, deg=3
    test_d2_zero_error_channel("C7c", 7, 3, 7, 3, with_zy=False)
    test_d2_zero_error_channel("C7c", 7, 3, 7, 3, with_zy=True)
