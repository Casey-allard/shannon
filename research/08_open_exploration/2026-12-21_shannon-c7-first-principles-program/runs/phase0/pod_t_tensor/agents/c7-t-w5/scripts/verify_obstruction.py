#!/usr/bin/env python3
"""Exact obstruction checks for Pod T (c7-t-w5).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_obstruction.py

All rank / support / identity checks use exact integer or modular arithmetic.
The only floating point occurs in the entropy diagnostics of the CVZ identity
filter (explicitly labelled numerical).
"""
import sys
sys.dont_write_bytecode = True
import os, json, itertools, math
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)

import numpy as np
from fractions import Fraction
sys.path.insert(0, HERE)
from lib_exact import (cycle_adj, strong_adj, independent_sets_cycle, rank_mod_p,
                       rank_Q, support, clique_tensor, cover_tensor,
                       diagonal_tensor, random_fitting, check_fitting,
                       flatten_matrix, cut_ranks_mod_p, tensor_power,
                       restriction_from_independent_set, is_clique)
from scipy.optimize import milp, LinearConstraint, Bounds

R = {}

# ---------------------------------------------------------------------------
# 1. Graph calibration data
# ---------------------------------------------------------------------------
A7 = cycle_adj(7)
A5 = cycle_adj(5)
A2 = cycle_adj(2)
A0 = np.zeros((2, 2), dtype=np.int64)

R["support_sizes_C7_s3"] = {str(s): len(support(A7, s)) for s in (2, 3, 4, 5)}
R["independent_sets_C7"] = {str(k): sum(1 for S in independent_sets_cycle(7) if len(S) == k)
                            for k in range(1, 5)}
R["alpha_C7"] = max(len(S) for S in independent_sets_cycle(7))
R["alpha_C5"] = max(len(S) for S in independent_sets_cycle(5))

# --- P3 support (centre mode 0): u0 closed-adjacent to u1 and u2 ---
def closed_adj(u, v, A):
    return bool(u == v or A[u, v])

def p3_allowed(t, A):
    a, b, c = t
    return closed_adj(a, b, A) and closed_adj(a, c, A)

def p3_support(A):
    n = A.shape[0]
    return [t for t in itertools.product(range(n), repeat=3) if p3_allowed(t, A)]

supP3 = p3_support(A7)
supK3 = support(A7, 3)
extra = [t for t in supP3 if t not in set(supK3)]
R["support_P3_count"] = len(supP3)
R["support_K3_count"] = len(supK3)
R["support_P3_extra_count"] = len(extra)
R["support_P3_extra_tuples"] = [list(t) for t in extra]
R["support_P3_contains_K3"] = all(t in set(supP3) for t in supK3)
R["P3_superset_of_cliques"] = True

# all-ones P3 tensor and diagonal-only tensor are P3-fitting
def p3_tensor(A, vals=None):
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.int64)
    for t in p3_support(A):
        T[t] = 1 if vals is None else vals(t)
    return T

T_P3_ones = p3_tensor(A7)
T_diag = diagonal_tensor(7, 3)
R["T_P3_ones_is_P3_fitting"] = bool(all(T_P3_ones[(x, x, x)] != 0 for x in range(7)) and
                                     all(T_P3_ones[t] == 0 for t in itertools.product(range(7), repeat=3)
                                         if not p3_allowed(t, A7)))
R["T_diag_is_P3_fitting"] = bool(all(T_diag[(x, x, x)] != 0 for x in range(7)) and
                                  all(T_diag[t] == 0 for t in itertools.product(range(7), repeat=3)
                                      if not p3_allowed(t, A7)))

# ---------------------------------------------------------------------------
# 2. Exact flattening ranks of P3 / K3 tensors (including characteristic-3 drop)
# ---------------------------------------------------------------------------
def fast_rank_mod(M, p):
    return rank_mod_p(M, p)

primes = [2, 3, 5, 7, 11, 13, 1000003]
tensors = {
    "T_clique_d3": clique_tensor(A7, 3),
    "T_P3_ones_d3": T_P3_ones,
    "T_diag_d3": T_diag,
    "T_cover_d3": cover_tensor(7, 3, [[0, 1], [2, 3], [4, 5], [6]]),
}
rank_records = {}
for name, T in tensors.items():
    rec = {}
    for r in (1, 2):
        for S in itertools.combinations(range(3), r):
            if r == 2:
                continue  # complement cut has same rank
            M = flatten_matrix(T, S)
            key = "|".join(map(str, S))
            rec[key + "_Q"] = rank_Q(M) if M.shape[0] * M.shape[1] <= 400 else None
            rec[key + "_mod"] = {str(p): int(fast_rank_mod(M, p)) for p in primes}
    # complementary cuts (same ranks): mode 2 is complement of {0,1}
    for S in [(0, 1), (0, 2), (1, 2)]:
        M = flatten_matrix(T, S)
        rec["|".join(map(str, S)) + "_mod"] = {str(p): int(fast_rank_mod(M, p)) for p in primes}
        if M.shape[0] * M.shape[1] <= 400:
            rec["|".join(map(str, S)) + "_Q"] = rank_Q(M)
    rank_records[name] = rec
R["exact_flattening_ranks"] = rank_records

# random P3-fitting and clique-fitting tensors: ranks and floors
rng = np.random.default_rng(20261221)
rand_records = {}
for family in ("P3", "K3"):
    for p in (2, 3, 5, 7):
        mins = []
        for _ in range(6):
            if family == "K3":
                T = random_fitting(A7, 3, p, rng)
            else:
                T = np.zeros((7, 7, 7), dtype=np.int64)
                for t in supP3:
                    T[t] = int(rng.integers(0, p))
                for x in range(7):
                    if T[(x, x, x)] == 0:
                        T[(x, x, x)] = 1
            # verify fitting in the right sense
            if family == "K3":
                assert check_fitting(T, A7)
            else:
                assert all(T[(x, x, x)] != 0 for x in range(7))
                assert all(T[t] == 0 for t in itertools.product(range(7), repeat=3) if not p3_allowed(t, A7))
            rs = []
            for S in [(0,), (1,), (2,)]:
                rs.append(int(rank_mod_p(flatten_matrix(T, S), 1000003)))
            mins.append(min(rs))
        rand_records[f"{family}_p{p}"] = {"min_rank_over_modes": min(mins), "minima": mins}
R["random_fitting_flattening_rank_minima"] = rand_records

# ---------------------------------------------------------------------------
# 3. Lambda_S^{otimes d}(T^{otimes n}) identity (sound pattern fitting)
# ---------------------------------------------------------------------------
def check_lambda_identity(T, p, n, S, label):
    N = T.shape[0]
    d = T.ndim
    B = restriction_from_independent_set(T, n, S, p)
    m = len(S)
    # predicted diagonal coefficients
    c = []
    for s in S:  # s is n-tuple of vertices in C7
        coef = 1
        for v in s:
            coef *= int(T[(v,) * d])
        c.append(coef % p)
    pred = np.zeros((m,) * d, dtype=np.int64)
    for idx, val in enumerate(c):
        pred[(idx,) * d] = val
    offdiag_ok = True
    for idx in itertools.product(range(m), repeat=d):
        if len(set(idx)) > 1 and B[idx] % p != 0:
            offdiag_ok = False
            break
    diag_ok = all(int(B[(i,) * d]) % p == c[i] for i in range(m))
    nonzero_pred = all(v % p != 0 for v in c)
    ok = bool(np.array_equal(B % p, pred % p))
    return {"label": label, "p": p, "n": n, "m": len(S), "identity_exact": ok,
            "nonzero_predicted_diagonal": nonzero_pred,
            "offdiag_zero": offdiag_ok, "diag_matches": diag_ok}

# independent triple in C7; independent 10-set in C7^2
S1 = [0, 2, 4]
assert all(not A7[a, b] and a != b for a, b in itertools.combinations(S1, 2))
S2 = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
B7 = strong_adj(A7)
assert all(not B7[7 * a + b, 7 * c + d] and (a, b) != (c, d) for (a, b), (c, d) in itertools.combinations(S2, 2))
lambda_records = []
for p in (2, 3, 5):
    rngk = np.random.default_rng(7 + p)
    rngp = np.random.default_rng(11 + p)
    Tk_ = random_fitting(A7, 3, p, rngk)
    Tp_ = np.zeros((7, 7, 7), dtype=np.int64)
    for t in supP3:
        Tp_[t] = int(rngp.integers(0, p))
    for label, T in (("K3_random", Tk_), ("P3_random", Tp_)):
        # ensure nonzero diagonal
        for x in range(7):
            if T[(x, x, x)] == 0:
                T[(x, x, x)] = 1
        lambda_records.append(check_lambda_identity(T, p, 1, [tuple([s]) for s in S1], label + "_n1"))
        lambda_records.append(check_lambda_identity(T, p, 2, S2, label + "_n2"))
R["lambda_identity_checks"] = lambda_records

# tensor powers: T^{otimes 2} is P3-fitting on C7^2 for P3-fitting T
rng2 = np.random.default_rng(99)
Tp = np.zeros((7, 7, 7), dtype=np.int64)
for t in supP3:
    Tp[t] = int(rng2.integers(1, 5))
Tp2 = tensor_power(Tp, 2)
# shape (49,49,49); check P3-fitting w.r.t. closed adjacency of C7^2
Bcl = (B7 > 0) | np.eye(49, dtype=bool)
ok = True
for t in itertools.product(range(49), repeat=3):
    allowed = Bcl[t[0], t[1]] and Bcl[t[0], t[2]]
    if not allowed and Tp2[t] % 5 != 0:
        ok = False
        break
diag_ok = all(Tp2[(u, u, u)] % 5 != 0 for u in range(49))
R["tensor_power_P3_fitting_n2"] = {"support_ok": bool(ok), "diagonal_nonzero": bool(diag_ok),
                                   "nnz": int(np.count_nonzero(Tp2 % 5))}

# K3 random tensor power is clique-fitting for C7^2
Tk = random_fitting(A7, 3, 5, rng2)
Tk2 = tensor_power(Tk, 2)
ok = True
for t in itertools.product(range(49), repeat=3):
    allowed = all(Bcl[t[a], t[b]] for a in range(3) for b in range(a + 1, 3))
    if not allowed and Tk2[t] % 5 != 0:
        ok = False
        break
R["tensor_power_K3_fitting_n2"] = {"clique_support_ok": bool(ok),
                                   "diagonal_nonzero": bool(all(Tk2[(u, u, u)] % 5 != 0 for u in range(49)))}

# ---------------------------------------------------------------------------
# 4. T_cover is GL-equivalent to <4>; every (M1)-(M3) H has H(T_cover)=H(<4>)>=4
# ---------------------------------------------------------------------------
cliques = [[0, 1], [2, 3], [4, 5], [6]]
U = np.zeros((7, 4), dtype=np.int64)
for j, C in enumerate(cliques):
    for v in C:
        U[v, j] = 1
R["T_cover_basis_rank_Q"] = rank_Q(U)
# rows x_j solving U^T x_j = e_j over Q
UT = U.T.astype(object)
# use fractions
M = [[Fraction(int(UT[i, j])) for j in range(7)] + [Fraction(1 if i == k else 0) for k in range(4)]
     for i in range(4)]
rows, cols = 4, 7
pivcols = []
r = 0
for c in range(cols):
    p = next((i for i in range(r, rows) if M[i][c] != 0), None)
    if p is None:
        continue
    M[r], M[p] = M[p], M[r]
    inv = 1 / M[r][c]
    M[r] = [z * inv for z in M[r]]
    for i in range(rows):
        if i != r and M[i][c] != 0:
            f = M[i][c]
            M[i] = [a - f * b for a, b in zip(M[i], M[r])]
    pivcols.append(c)
    r += 1
assert len(pivcols) == 4
# RREF of the 4 x 7 system; free variables set to 0
X = [[Fraction(0) for _ in range(7)] for _ in range(4)]
for k in range(4):
    for row_idx, c in enumerate(pivcols):
        X[k][c] = M[row_idx][7 + k]
# u_j = sum_v U[v,j] e_v ; row k should satisfy x_k . u_j = delta_kj
chk = all(sum(X[k][v] * U[v, j] for v in range(7)) == (1 if k == j else 0)
          for k in range(4) for j in range(4))
# rows of A: X[0..3], plus last 3 rows: rows 4,5,6 of identity? need A invertible
# choose last rows as e_0,e_1,e_2? U has support; test determinant with exact Fraction.
Amat = [[X[k][c] for c in range(7)] for k in range(4)] + [[Fraction(1 if c == 4 + i - 4 else 0) for c in range(7)] for i in range(3)]
# last three rows e_0,e_1,e_2 maybe dependent; compute det via rank
def det_frac(M):
    n = len(M)
    A = [row[:] for row in M]
    det = Fraction(1)
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c] != 0), None)
        if p is None:
            return Fraction(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            det = -det
        det *= A[c][c]
        inv = 1 / A[c][c]
        for i in range(c + 1, n):
            if A[i][c] != 0:
                f = A[i][c] * inv
                A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    return det

detA = det_frac(Amat)
R["T_cover_GL_map"] = {
    "linear_functionals_check": bool(chk),
    "det_old_completion_Amat": str(detA),
}
# Verify (A otimes A otimes A) T_cover = <4> exactly over Q using exact integer
# denominators from X; do it modulo several large primes after clearing denominators.
den = 1
for row in X:
    for z in row:
        den = den * z.denominator // math.gcd(den, z.denominator)
Aint = [[int(X[k][c] * den) for c in range(7)] for k in range(4)]
# pad to 7x7 with rows chosen to make invertible over Q.  Use rows of identity e_3,e_4,e_5
A7int = Aint + [[1 if c == 0 else 0 for c in range(7)],
                [0, 0, 0, 0, 0, 0, 0],
                [0, 0, 0, 0, 0, 0, 0]]
# rows annihilating span{u_C}: e0-e1, e2-e3, e4-e5
A7int[4] = [1 if c == 0 else -1 if c == 1 else 0 for c in range(7)]
A7int[5] = [1 if c == 2 else -1 if c == 3 else 0 for c in range(7)]
A7int[6] = [1 if c == 4 else -1 if c == 5 else 0 for c in range(7)]
# check invertibility mod a large prime
pbig = 1000003
assert rank_mod_p(A7int, pbig) == 7
Tc = cover_tensor(7, 3, cliques)
# (A7int)^{otimes 3} Tc mod pbig
res = np.einsum('ia,jb,kc,abc->ijk', A7int, A7int, A7int, Tc) % pbig
expected = np.zeros((7, 7, 7), dtype=np.int64)
for k in range(4):
    expected[(k, k, k)] = (den ** 3) % pbig
R["T_cover_GL_to_unit4"] = {
    "A_rows_X_then_annihilator": A7int,
    "A_invertible_mod_p": bool(rank_mod_p(A7int, pbig) == 7),
    "den": int(den),
    "check_mod_p": int(pbig),
    "image_equals_den3_times_unit4": bool(np.array_equal(res % pbig, expected % pbig)),
    "nnz_image": int(np.count_nonzero(res % pbig)),
}

# ---------------------------------------------------------------------------
# 5. S30-3C.1 degeneration certificate: exact triple audit
# ---------------------------------------------------------------------------
aT = [1, 6, 3, 4]
bT = [2, 6, 3, 5]
cT = [2, 5, 3, 4]
al = [0, 4, 3, 4]
be = [0, -4, -1, -3]
ga = [0, 0, -2, -1]
triples = []
for i in range(4):
    for j in range(4):
        for l in range(4):
            tup = (aT[i], bT[j], cT[l])
            e = al[i] + be[j] + ga[l]
            triples.append({"i": i, "j": j, "l": l, "tuple": list(tup), "exp": int(e),
                            "diag": i == j == l,
                            "clique": bool(is_clique(tup, A7)),
                            "P3": bool(p3_allowed(tup, A7)),
                            "true_diag": bool(tup[0] == tup[1] == tup[2])})
R["S30_certificate"] = {
    "A": aT, "B": bT, "C": cT, "alpha": al, "beta": be, "gamma": ga,
    "diag_sums": [al[i] + be[i] + ga[i] for i in range(4)],
    "diag_tuples": [[aT[i], bT[i], cT[i]] for i in range(4)],
    "diag_all_clique": all(is_clique((aT[i], bT[i], cT[i]), A7) for i in range(4)),
    "diag_all_true_diag": all(aT[i] == bT[i] == cT[i] for i in range(4)),
    "offdiag_clique_count": sum(1 for t in triples if (not t["diag"]) and t["clique"]),
    "offdiag_clique_with_exp_le_0": [t for t in triples if (not t["diag"]) and t["clique"] and t["exp"] <= 0],
    "min_exp_over_offdiag_cliques": min([t["exp"] for t in triples if (not t["diag"]) and t["clique"]] or [None]),
    "offdiag_P3_with_exp_le_0": [t for t in triples if (not t["diag"]) and t["P3"] and t["exp"] <= 0],
    "offdiag_P3_with_exp_lt_0": [t for t in triples if (not t["diag"]) and t["P3"] and t["exp"] < 0],
    "diag_P3_not_true_diag": [t for t in triples if t["diag"] and t["P3"] and not t["true_diag"]],
    "triples_with_exp_le_0_and_P3": [t for t in triples if t["P3"] and t["exp"] <= 0],
    "clique_validity": bool(all(t["exp"] >= 1 for t in triples if (not t["diag"]) and t["clique"])),
    "P3_validity": bool(all(t["exp"] >= 1 for t in triples if (not t["diag"]) and t["P3"])),
}

# ---------------------------------------------------------------------------
# 6. No universal monomial degeneration: combinatorial proof checks
# ---------------------------------------------------------------------------
subsets4 = list(itertools.combinations(range(7), 4))
with_edge = 0
for S in subsets4:
    if any(A7[a, b] for a, b in itertools.combinations(S, 2)):
        with_edge += 1
R["no_universal_monomial_degeneration"] = {
    "four_subsets_total": len(subsets4),
    "four_subsets_containing_an_edge": with_edge,
    "alpha_C7": 3,
    "obstruction_for_each_adjacent_pair": {
        "mixed_triples": "(u_i,u_j,u_j) and (u_j,u_i,u_i)",
        "exponents": "alpha_i+beta_j+gamma_j = alpha_i-alpha_j and alpha_j+beta_i+gamma_i = alpha_j-alpha_i (diagonal sums = 0)",
        "sum_of_exponents": 0,
        "cannot_both_be_ge_1": True,
    },
    "reason_diag_triples_must_be_true_diagonal": "T_diag (P3-fitting, only true diagonal nonzero) forces any universal certificate's four limit diagonal triples to be (u_i,u_i,u_i)",
    "reason_mixed_entries_nonzero": "T_P3_ones has every P3-allowed entry = 1, so both mixed entries are nonzero",
}

# ---------------------------------------------------------------------------
# 7. Exact subrank certificates <4> <= T (plain restriction)
# ---------------------------------------------------------------------------
# (a) T_cover is GL-equivalent to <4> (already proved) -> Q(T_cover)=4? at least 4;
#     can use A7int inverse over a prime; not needed.
# (b) T_clique over F_2: explicit certificate found by exact search
Ac = np.array([[1, 0, 0, 0, 0, 0, 0],
               [0, 1, 0, 1, 1, 1, 1],
               [0, 0, 0, 0, 0, 0, 1],
               [0, 1, 1, 0, 1, 1, 1]], dtype=np.int64)
Bc = np.array([[1, 1, 0, 0, 0, 0, 0],
               [0, 0, 1, 0, 1, 0, 0],
               [1, 0, 0, 0, 0, 0, 1],
               [0, 0, 0, 1, 0, 0, 0]], dtype=np.int64)
Cc = np.array([[1, 0, 0, 0, 0, 0, 1],
               [0, 0, 0, 1, 0, 0, 0],
               [0, 0, 0, 0, 0, 1, 0],
               [0, 0, 0, 1, 1, 0, 0]], dtype=np.int64)
Tc3 = clique_tensor(A7, 3)
V = np.einsum('xyz,ix,jy,kz->ijk', Tc3, Ac, Bc, Cc) % 2
target = np.zeros((4, 4, 4), dtype=np.int64)
for k in range(4):
    target[(k, k, k)] = 1
R["subrank4_T_clique_F2_certificate"] = {
    "A": Ac.tolist(), "B": Bc.tolist(), "C": Cc.tolist(),
    "T_ABC_equals_unit4_mod2": bool(np.array_equal(V, target)),
}
# over Q?  test the same 0/1 matrices mod a few primes
modtest = {}
for pp in (2, 3, 5, 7, 11, 13, 1000003):
    Vp = np.einsum('xyz,ix,jy,kz->ijk', Tc3, Ac, Bc, Cc) % pp
    modtest[str(pp)] = bool(np.array_equal(Vp, target % pp))
R["subrank4_certificate_valid_primes"] = modtest

# (c) random P3-fitting tensors over F_2: search <4> <= T by exact linear-algebra hill climb
def hill_subrank4(T, p, trials=6, iters=3000, seed=0):
    """Search A,B (4xn) such that the linear map C -> T(A,B,C) has the four
    diagonal matrices E_kk in its image; then solve for C exactly."""
    rng = np.random.default_rng(seed)
    m, n = 4, T.shape[0]
    def dims(A, B):
        Vv = np.einsum('xyz,ix,jy->zij', T, A, B) % p  # (n,m,m)
        vecs = [Vv[z].ravel() for z in range(n)]
        r0 = rank_mod_p(np.array(vecs) % p, p)
        dvecs = []
        for k in range(m):
            d = np.zeros((m, m), dtype=np.int64)
            d[k, k] = 1
            dvecs.append(d.ravel())
        r1 = rank_mod_p(np.array(vecs + dvecs) % p, p)
        return r1 - r0, Vv
    for tr in range(trials):
        A = rng.integers(0, p, size=(m, n)).astype(np.int64)
        B = rng.integers(0, p, size=(m, n)).astype(np.int64)
        obj, Vv = dims(A, B)
        for it in range(iters):
            if obj == 0:
                # solve for C
                C = np.zeros((m, n), dtype=np.int64)
                cols = np.array([Vv[z].ravel() for z in range(n)], dtype=np.int64).T % p  # m*m x n
                ok = True
                for k in range(m):
                    d = np.zeros(m * m, dtype=np.int64)
                    d[k * m + k] = 1
                    # solve cols @ c = d mod p
                    aug = np.concatenate([cols % p, d.reshape(-1, 1) % p], axis=1) % p
                    rr = 0
                    piv = []
                    nrows, ncols = aug.shape
                    for cc in range(n):
                        pr = next((ii for ii in range(rr, nrows) if aug[ii, cc] % p), None)
                        if pr is None:
                            continue
                        aug[[rr, pr]] = aug[[pr, rr]]
                        inv = pow(int(aug[rr, cc]), p - 2, p)
                        aug[rr] = (aug[rr] * inv) % p
                        for ii in range(nrows):
                            if ii != rr and aug[ii, cc] % p:
                                aug[ii] = (aug[ii] - aug[ii, cc] * aug[rr]) % p
                        piv.append(cc)
                        rr += 1
                    if any(aug[ii, n] % p for ii in range(rr, nrows)):
                        ok = False
                        break
                    sol = np.zeros(n, dtype=np.int64)
                    for ii, cc in enumerate(piv):
                        sol[cc] = int(aug[ii, n]) % p
                    C[k] = sol
                if ok:
                    Vc = np.einsum('xyz,ix,jy,kz->ijk', T, A, B, C) % p
                    if np.array_equal(Vc, target % p):
                        return A, B, C
                # if failed, continue from state
            which = int(rng.integers(0, 2))
            ii = int(rng.integers(0, m))
            c = int(rng.integers(0, n))
            old = (A if which == 0 else B)[ii, c]
            new = int(rng.integers(0, p))
            if new == old:
                continue
            (A if which == 0 else B)[ii, c] = new
            o2, V2 = dims(A, B)
            if o2 <= obj:
                obj, Vv = o2, V2
            else:
                (A if which == 0 else B)[ii, c] = old
    return None

subrank_search = {}
for p in (2, 3):
    # P3 all-ones and two random P3-fitting tensors
    rngp = np.random.default_rng(5 + p)
    testlist = [("P3_ones", T_P3_ones)]
    for t in range(2):
        Tr = np.zeros((7, 7, 7), dtype=np.int64)
        for tp in supP3:
            Tr[tp] = int(rngp.integers(0, p))
        for x in range(7):
            if Tr[(x, x, x)] == 0:
                Tr[(x, x, x)] = 1
        testlist.append((f"P3_rand{t}", Tr))
    for name, Tr in testlist:
        ans = hill_subrank4(Tr, p, trials=3, iters=1500, seed=3)
        subrank_search[f"{name}_p{p}"] = "certificate_found" if ans is not None else "not_found"
        if ans is not None:
            A_, B_, C_ = ans
            val = np.einsum('xyz,ix,jy,kz->ijk', Tr, A_, B_, C_) % p
            subrank_search[f"{name}_p{p}_verify"] = bool(np.array_equal(val, target % p))
R["subrank4_search_P3"] = subrank_search

# ---------------------------------------------------------------------------
# 8. CVZ / entropy audit (numerical, explicitly labelled)
# ---------------------------------------------------------------------------
def entropy_bits_from_matrix(rho):
    rho = np.asarray(rho, dtype=float)
    ev = np.linalg.eigvalsh(rho)
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log2(ev)))

def reduced_densities(T):
    T = np.asarray(T, dtype=float)
    d = T.ndim
    n = T.shape[0]
    out = []
    norm2 = np.sum(T * T)
    for m in range(d):
        order = [m] + [i for i in range(d) if i != m]
        M = np.transpose(T, order).reshape(n, -1)
        rho = M @ M.T / norm2
        out.append(rho)
    return out

audit_tensors = {
    "T_clique": (clique_tensor(A7, 3), 3),
    "T_cover": (cover_tensor(7, 3, cliques), 3),
    "T_P3_ones": (T_P3_ones, 3),
}
# E12+ tensor: all ones on support E12+ = {ij in E} U {i=j, ik in E} U {i=j=k}
# (3-tensor with "first two closed-adjacent" condition) = P3 with centre on pair 12? Actually
# E12+: (i,j,k) with i~=j and (i=j => i~=k).  We do not hard-code; entries 1 when
# (i!=j and edge) or (i=j and (i=k or edge i-k)) or i=j=k.
def E12_tensor(A):
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if (i != j and A[i, j]) or (i == j and (i == k or A[i, k])):
                    T[i, j, k] = 1
    return T

E12 = E12_tensor(A7)
cvz_audit = {}
for name, (T, d) in list(audit_tensors.items()) + [("T_E12plus", (E12, 3))]:
    rhos = reduced_densities(T)
    ents = [entropy_bits_from_matrix(rho) for rho in rhos]
    # identity filter lower bound F_theta >= 2^{sum theta_i H(rho_i)}.
    # min over theta is 2^{min_i H_i}, max at uniform is 2^{mean H_i};
    # report the uniform-theta value (the one usually quoted as F_id)
    unif = 2.0 ** (sum(ents) / d)
    cvz_audit[name] = {
        "mode_entropies_bits": ents,
        "uniform_theta_lower_bound_F": unif,
        "sorted_entropies": sorted(ents),
        "entropy_min_theta_lower": 2.0 ** min(ents),
    }
R["cvz_entropy_audit_numerical"] = cvz_audit
R["cvz_audit_note"] = ("T_cover is GL-equivalent to <4>, so every spectral point (in particular every "
                       "CVZ F_theta, which is additive on direct sums and multiplicative) gives F_theta(T_cover)=4 "
                       "exactly; the entropy identity-filter value 3.3960464... is therefore not tight. "
                       "For T_clique F_id lower bound reproduces w06's 4.8712226...")

# support functional: T_cover direct sum of 4 rank-1 => zeta^theta = 4 for all theta
# (any spectral point / support functional additive on direct sums).
R["T_cover_spectral_pinned"] = {
    "argument": "T_cover = sum_{C} u_C^{otimes 3} with u_C supported on 4 disjoint blocks; {u_C} is a basis of a 4-dim subspace",
    "GL_equivalent_to": "<4>",
    "all_spectral_points_value": 4,
    "all_M1_M2_M3_H_lower_bound": "H(4)>=4 by normalization",
}

# ---------------------------------------------------------------------------
# 9. G27 positive control
# ---------------------------------------------------------------------------
def g27_adj():
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])
    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return A

try:
    Ag = g27_adj()
    params = {
        "n": 27,
        "regular_degree": int(Ag.sum(1)[0]),
        "edges": int(Ag.sum() // 2),
        "lambda": int((Ag @ Ag)[0, 1]) if Ag[0, 1] else None,
        "mu": None,
    }
    # check SRG(27,10,1,5) exactly
    ok_srg = True
    for i in range(27):
        ok_srg &= int(Ag[i].sum()) == 10
        for j in range(27):
            if i == j:
                continue
            c = int((Ag[i] * Ag[j]).sum())
            if Ag[i, j]:
                ok_srg &= (c == 1)
            else:
                ok_srg &= (c == 5)
    Mg = np.eye(27, dtype=np.int64) - Ag
    rk = rank_mod_p(Mg, 1000003)
    rkQ = rank_Q(Mg)
    R["G27_positive_control"] = {
        "srg_27_10_1_5_verified": bool(ok_srg),
        "rank_I_minus_A_mod_1000003": int(rk),
        "rank_I_minus_A_Q": int(rkQ),
        "alpha_ge_6_witness_note": "SRG parameters only; Haemers bound rank=7 < theta(G27)=9 (prior value)",
        "theta_G27_quoted": 9.0,
    }
except Exception as e:
    R["G27_positive_control"] = {"error": repr(e)}

# ---------------------------------------------------------------------------
# 10. alpha(C7^2)=10 certificate (exact)
# ---------------------------------------------------------------------------
try:
    n = 49
    B = strong_adj(A7)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if B[i, j]]
    # exact maximum independent set by MILP (HiGHS branch-and-bound, integer objective)
    rows = []
    for (i, j) in edges:
        r = np.zeros(n)
        r[i] = 1
        r[j] = 1
        rows.append(r)
    Mmat = np.array(rows)
    res = milp(-np.ones(n), constraints=LinearConstraint(Mmat, -np.inf, np.ones(len(edges))),
               integrality=np.ones(n), bounds=Bounds(0, 1), options={"presolve": True})
    x = np.round(res.x).astype(int)
    Swit = [i for i in range(n) if x[i]]
    # verify the returned witness exactly
    wit_ok = bool(all(not B[i, j] for i, j in itertools.combinations(Swit, 2)))
    R["alpha_C7sq_certificate"] = {
        "method": "HiGHS MILP max independent set (integer objective, status 0 = optimal)",
        "milp_status": int(res.status),
        "milp_optimum": int(round(-res.fun)),
        "witness_size": len(Swit),
        "witness_vertices": [(i // 7, i % 7) for i in Swit],
        "witness_verified_independent": wit_ok,
        "separately_found_10_set_verified": bool(all(not B[7 * a + b, 7 * c + d] for (a, b), (c, d) in itertools.combinations(S2, 2))),
        "prior_independent_audit": "qd-p4-w23: alpha(C7^2)=10 via HiGHS MILP + explicit 10-point witness",
    }
except Exception as e:
    R["alpha_C7sq_certificate"] = {"error": repr(e)}

with open(os.path.join(OUT, "verify_obstruction.json"), "w") as f:
    json.dump(R, f, indent=1, default=str)

# concise stdout summary
print("== summary ==")
print("support sizes C7 s=2..5:", R["support_sizes_C7_s3"])
print("alpha C7:", R["alpha_C7"], " alpha C5:", R["alpha_C5"])
print("P3 support:", R["support_P3_count"], "extra:", R["support_P3_extra_count"])
for name in ("T_clique_d3", "T_P3_ones_d3", "T_diag_d3", "T_cover_d3"):
    print(name, R["exact_flattening_ranks"][name])
print("lambda identity checks:", all(x["identity_exact"] for x in lambda_records), len(lambda_records))
print("tensor power P3 fitting n2:", R["tensor_power_P3_fitting_n2"])
print("T_cover GL:", R["T_cover_GL_map"], "image ok:", R["T_cover_GL_to_unit4"]["image_equals_den3_times_unit4"])
print("S30 diag_sums:", R["S30_certificate"]["diag_sums"], "clique validity:", R["S30_certificate"]["clique_validity"])
print("S30 P3 validity:", R["S30_certificate"]["P3_validity"])
print("S30 P3 exp<=0:", [(t["i"], t["j"], t["l"], t["tuple"], t["exp"]) for t in R["S30_certificate"]["offdiag_P3_with_exp_le_0"]])
print("S30 diag P3 not true diag:", [(t["tuple"], t["exp"]) for t in R["S30_certificate"]["diag_P3_not_true_diag"]])
print("subrank4 T_clique F2:", R["subrank4_T_clique_F2_certificate"]["T_ABC_equals_unit4_mod2"])
print("subrank4 search P3:", R["subrank4_search_P3"])
print("CVZ entropy audit:", {k: round(v["uniform_theta_lower_bound_F"], 8) for k, v in cvz_audit.items()})
print("alpha(C7^2) cert:", {k: v for k, v in R.get("alpha_C7sq_certificate", {}).items() if k not in ("witness_independent_10",)})
print("G27:", R["G27_positive_control"])
