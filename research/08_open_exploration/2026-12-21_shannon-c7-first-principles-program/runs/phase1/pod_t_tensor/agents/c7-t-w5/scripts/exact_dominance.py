#!/usr/bin/env python3
"""Reconstruct the exact rational dominance point for the 77-support family
{5,6,7} (and by mode permutation all three 77 families), verify
(A x B x C) T = D4 and maps-only Jacobian rank 64 exactly."""
import sys
sys.dont_write_bytecode = True
import os, json, itertools
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
sys.path.insert(0, HERE)
import numpy as np
from lib_exact import cycle_adj, rank_mod_p

A7 = cycle_adj(7)
N = 7
P = 1000003
def adj(u, v): return bool(u == v or A7[u, v])
def masks(t):
    r = 0
    if adj(t[0], t[1]): r |= 1
    if adj(t[0], t[2]): r |= 2
    if adj(t[1], t[2]): r |= 4
    return r
ALL = list(itertools.product(range(N), repeat=3))
SUP = {
 "F77_357": [t for t in ALL if any((masks(t) & m) == m for m in (3, 5, 7))],
 "F77_367": [t for t in ALL if any((masks(t) & m) == m for m in (3, 6, 7))],
 "F77_567": [t for t in ALL if any((masks(t) & m) == m for m in (5, 6, 7))],
}

def solve_rational(L, b):
    m, n = L.shape
    aug = [[Fraction(int(L[i, j])) for j in range(n)] + [Fraction(int(b[i]))] for i in range(m)]
    piv = []
    r = 0
    for c in range(n):
        pr = next((i for i in range(r, m) if aug[i][c] != 0), None)
        if pr is None:
            continue
        aug[r], aug[pr] = aug[pr], aug[r]
        pv = aug[r][c]
        aug[r] = [v / pv for v in aug[r]]
        for i in range(m):
            if i != r and aug[i][c] != 0:
                f = aug[i][c]
                aug[i] = [aug[i][j] - f * aug[r][j] for j in range(n + 1)]
        piv.append(c)
        r += 1
        if r == m:
            break
    for i in range(r, m):
        if aug[i][n] != 0:
            return None
    x = [Fraction(0)] * n
    for ri, c in enumerate(piv):
        x[c] = aug[ri][n]
    return x

def main():
    dp = json.load(open(os.path.join(OUT, "dominance_points.json")))
    r = dp["F77_567"]
    A = np.array(r["A"], dtype=np.int64); B = np.array(r["B"], dtype=np.int64); C = np.array(r["C"], dtype=np.int64)
    sup = SUP["F77_567"]
    d4 = np.zeros((4, 4, 4), dtype=np.int64)
    for i in range(4): d4[i, i, i] = 1
    b = d4.reshape(64)
    L = np.array([np.einsum('i,j,k->ijk', A[:, a], B[:, b_], C[:, c]).reshape(64)
                  for (a, b_, c) in sup], dtype=np.int64).T
    assert rank_mod_p(L % P, P) == 64
    x = solve_rational(L, b)
    assert x is not None
    T = np.zeros((N, N, N), dtype=object)
    for coef, t in zip(x, sup):
        T[t] = coef
    # exact verification (A x B x C) T = D4 over Q (using scaled ints then Fractions)
    den = 1
    for coef in x:
        den = den * coef.denominator // __import__('math').gcd(den, coef.denominator)
    Tint = np.zeros((N, N, N), dtype=np.int64)
    for coef, t in zip(x, sup):
        Tint[t] = int(coef * den)
    res = np.einsum('ia,jb,kc,abc->ijk', A, B, C, Tint)
    exp = d4 * den
    ok_eq = bool(np.array_equal(res, exp))
    diag_int = [int(Tint[(v, v, v)]) for v in range(N)]
    diag_nonzero = all(d != 0 for d in diag_int)
    # maps-only Jacobian rank exactly via reduction mod two primes
    def jac_rank(p):
        cols = []
        for which in range(3):
            for row in range(4):
                for a in range(N):
                    d = np.zeros((4, N), dtype=np.int64); d[row, a] = 1
                    if which == 0:
                        R = np.einsum('ia,jb,kc,abc->ijk', d, B, C, Tint)
                    elif which == 1:
                        R = np.einsum('ia,jb,kc,abc->ijk', A, d, C, Tint)
                    else:
                        R = np.einsum('ia,jb,kc,abc->ijk', A, B, d, Tint)
                    cols.append(R.reshape(64) % p)
        return int(rank_mod_p(np.array(cols, dtype=np.int64).T % p, p))
    rk1 = jac_rank(P)
    rk2 = jac_rank(1000033)
    # mode-permutation witnesses for the other two 77 families.
    # Convention: masks bit0=12, bit1=13, bit2=23.
    # Map {5,6,7} (forced 23) to {3,6,7} (forced 13) by swapping modes 2 and 3 (vertices 1<->2 in labels 0-based: coord1<->coord2).
    # Map {5,6,7} to {3,5,7} (forced 12) by swapping modes 1 and 3?  We generate all permutations and test which family the
    # permuted support lands in.
    def perm_support(sup, perm):
        # new tuple (t[perm[0]], t[perm[1]], t[perm[2]]) ; maps A,B,C permuted accordingly
        return [tuple(t[perm[i]] for i in range(3)) for t in sup]
    assert set(perm_support(sup, (0, 1, 2))) == set(SUP["F77_567"])
    # find a permutation to each other family
    others = {}
    for target in ("F77_357", "F77_367"):
        found = None
        for perm in itertools.permutations(range(3)):
            if set(perm_support(sup, perm)) == set(SUP[target]):
                found = perm
                break
        others[target] = found
    def permute_maps(maps, perm):
        # new tuple u = (t[perm[0]], t[perm[1]], t[perm[2]]).
        # sum T(t) A[:,t0] x B[:,t1] x C[:,t2] = sum_u T(perm^{-1}u) A_u0 x B_u1 x C_u2.
        # map modes: new A' acts on u0 = t[perm0] -> A' : choose A' = maps[perm0]?  Need A'[:,u0] = A[:,t[perm0}] etc.
        # T'(u) = T(t) with u_i = t[perm[i]] -> t_j = u_{perm^{-1}(j)}.
        # We want (A' x B' x C')T'(u) = sum_t T(t) A'_u0[:,t[perm0]]... choose A' = maps[perm[0]] evaluated at u_i? Simplest:
        # define new maps list Mnew[i] = maps[perm[i]]; then Mnew[0][:,u0]=maps[perm0][:,u0]=maps[perm0][:,t[perm0]]
        return [maps[perm[i]] for i in range(3)]
    witness = {
        "support_family": "F77_567 (masks {5,6,7}: bit1=12,bit2=13,bit4=23; forced edge 23; u3 closed-adj to u1 or u2)",
        "A": A.tolist(), "B": B.tolist(), "C": C.tolist(),
        "L_rank_mod_p": 64,
        "T_denominator": int(den),
        "T_nonzero_entries_int": [[list(t), int(Tint[t])] for t in sup if Tint[t] != 0],
        "T_diag_int": diag_int,
        "T_diag_nonzero": bool(diag_nonzero),
        "image_equals_den_times_D4": ok_eq,
        "maps_only_jacobian_rank_mod_p1": rk1,
        "maps_only_jacobian_rank_mod_p2": rk2,
        "submersion": bool(rk1 == 64),
        "num_nonzero_T": sum(1 for t in sup if Tint[t] != 0),
        "support_size": len(sup),
        "mode_permutations_to_other_77_families": {k: list(v) for k, v in others.items()},
        "statement": "At (T,maps), (A x B x C)T=D4 and the maps-only derivative has rank 64 (mod two primes, hence over Q). By the implicit function theorem over C/Q, every T' in a nonempty Zariski-open neighbourhood (in the 77-support space) admits maps with D4 <= T', so Q(T')>=4. Mode permutations give the same for {3,5,7} and {3,6,7}."
    }
    with open(os.path.join(OUT, "exact_dominance_witness.json"), "w") as f:
        json.dump(witness, f, indent=1)
    print("den", den, "diag nonzero", diag_nonzero, "eq", ok_eq, "jac ranks", rk1, rk2, "nnz T", witness["num_nonzero_T"])
    print("others perm", others)
if __name__ == "__main__":
    main()
