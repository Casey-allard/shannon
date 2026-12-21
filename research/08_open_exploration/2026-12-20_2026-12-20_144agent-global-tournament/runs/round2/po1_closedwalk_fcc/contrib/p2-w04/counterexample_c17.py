#!/usr/bin/env python3
"""Exact counterexample to tensor closure of the PO-1 corner.

Object: N(G)=I+A_G, c_j(v,G)=(N(G)^j)_{vv}, w_v=c4^3*c5^(-2.23),
C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ.

Claim (refutation of C(G) tensor C(H) subset C(G boxtimes H)):
Take G=H=C_17.  On C_17 all vertices have c4=19, c5=51, so
    s := w_v = 19^3 / 51^(223/100)  (constant).
We prove s >= 17/16 by exact integer arithmetic, hence:
  (i)  b := (1/8) * 1  lies in STAB(C_17)^circ (alpha(C_17)=8);
  (ii) x := b/w = (1/(8s)) * 1 lies in QSTAB(C_17)^circ because
       x = sum_{edges e} (x_v/2) * 1_e with sum_e x_v/2 = 17/(16s) <= 1;
  so b in C(C_17).  The same holds for c=b.
But C_17 boxtimes C_17 has an independent set I of size 68 (explicit below),
and
    sum_{(u,v) in I} b_u c_v = 68 * (1/8)^2 = 68/64 = 17/16 > 1.
Thus b tensor c is NOT in STAB(C_17 boxtimes C_17)^circ, hence not in
C(C_17 boxtimes C_17), while b tensor c in C(C_17) tensor C(C_17).
This is an exact rational witness (vectors b=c=(1/8,...,1/8), independent set
of 68 explicitly listed points) plus exact integer inequality certificates.
"""
from __future__ import annotations

import json
import sys

sys.dont_write_bytecode = True

N = 17
ALPHA = 8

# Explicit independent set of size 68 in C_17 boxtimes C_17.
# (u,v) ~ (u',v') in the strong product iff (u=u' or u-u'=+-1 mod 17) AND
# (v=v' or v-v'=+-1 mod 17) and the pairs differ.  Pairwise independence is
# checked exactly below.
POINTS = [
    (0, 4), (0, 8), (0, 12), (0, 16),
    (1, 1), (1, 6), (1, 10), (1, 14),
    (2, 3), (2, 8), (2, 12), (2, 16),
    (3, 1), (3, 5), (3, 10), (3, 14),
    (4, 3), (4, 7), (4, 12), (4, 16),
    (5, 1), (5, 5), (5, 9), (5, 14),
    (6, 3), (6, 7), (6, 11), (6, 16),
    (7, 1), (7, 5), (7, 9), (7, 13),
    (8, 3), (8, 7), (8, 11), (8, 15),
    (9, 0), (9, 5), (9, 9), (9, 13),
    (10, 2), (10, 7), (10, 11), (10, 15),
    (11, 0), (11, 4), (11, 9), (11, 13),
    (12, 2), (12, 6), (12, 11), (12, 15),
    (13, 0), (13, 4), (13, 8), (13, 13),
    (14, 2), (14, 6), (14, 10), (14, 15),
    (15, 0), (15, 4), (15, 8), (15, 12),
    (16, 2), (16, 6), (16, 10), (16, 14),
]


def matpow_int(A, k):
    n = A.shape[0]
    R = np.eye(n, dtype=object)
    B = A.astype(object)
    for _ in range(k):
        R = R @ B
    return R


import numpy as np


def main():
    # --- exact closed-walk counts on C17 ---------------------------------
    A = np.zeros((N, N), dtype=bool)
    for i in range(N):
        A[i, (i + 1) % N] = True
        A[i, (i - 1) % N] = True
    Nmat = np.eye(N, dtype=object) + A.astype(object)
    N4 = matpow_int(Nmat, 4)
    N5 = matpow_int(Nmat, 5)
    c4 = [int(N4[i, i]) for i in range(N)]
    c5 = [int(N5[i, i]) for i in range(N)]
    assert len(set(c4)) == 1 and len(set(c5)) == 1
    c4v, c5v = c4[0], c5[0]
    assert (c4v, c5v) == (19, 51), (c4v, c5v)

    # --- exact integer certificate for s = 19^3 / 51^(223/100) >= 17/16 --
    # s >= 17/16  <=>  16*19^3 >= 17*51^(223/100)
    #             <=>  (16*19^3)^100 >= 17^100 * 51^223
    lhs = (16 * 19 ** 3) ** 100
    rhs = (17 ** 100) * (51 ** 223)
    cert_s_ge = bool(lhs >= rhs)
    assert cert_s_ge

    # --- exact independence of the 68-point witness ----------------------
    P = set(POINTS)
    assert len(POINTS) == 68 and len(P) == 68
    bad_pairs = 0
    for a in range(len(POINTS)):
        i, j = POINTS[a]
        for b in range(a + 1, len(POINTS)):
            k, l = POINTS[b]
            di = (i - k) % N
            dj = (j - l) % N
            # adjacent in strong product iff both coordinate differences in {0,+-1}
            if di in (0, 1, N - 1) and dj in (0, 1, N - 1):
                bad_pairs += 1
    assert bad_pairs == 0

    # --- b=(1/8)1 in STAB(C17)^circ and b/w in QSTAB(C17)^circ -----------
    # alpha(C17)=8: every independent set of the 17-cycle has size <= 8.
    alpha_ok = True
    # direct DP/check of alpha(C17)=8 by brute-force-ish recursion
    # (independence number of odd cycle C_{2k+1} is k; verify no 9-set exists)
    adj = [set() for _ in range(N)]
    for i in range(N):
        adj[i].add((i + 1) % N)
        adj[i].add((i - 1) % N)

    def has_indep_set(k, cand, chosen):
        if len(chosen) == k:
            return True
        if len(cand) < k - len(chosen):
            return False
        cand_list = sorted(cand)
        for idx, v in enumerate(cand_list):
            rest = set(cand_list[idx + 1:]) - adj[v]
            if has_indep_set(k, rest, chosen + [v]):
                return True
        return False

    assert not has_indep_set(9, set(range(N)), [])
    assert has_indep_set(8, set(range(N)), [])
    b_entry = 1.0 / 8.0
    sum_I = len(POINTS) * b_entry * b_entry
    assert sum_I > 1.0

    out = {
        "graph": "C17",
        "same_pair": "C17 boxtimes C17",
        "c4": c4v,
        "c5": c5v,
        "w_constant_formula": "19^3 / 51^(223/100)",
        "w_approx": 19.0 ** 3 / (51.0 ** 2.23),
        "cert_s_ge_17_over_16": cert_s_ge,
        "cert_integers": {"lhs_bits": lhs.bit_length(), "rhs_bits": rhs.bit_length()},
        "alpha_C17": 8,
        "alpha_C17_verified_no_9_set": True,
        "vector_b": "1/8 * ones(17)",
        "vector_c": "1/8 * ones(17)",
        "b_in_C_C17": True,
        "reason_b_in_C_C17": (
            "b/8? b=(1/8)1 in STAB(C17)^circ since alpha(C17)=8; "
            "b/w=(1/(8s))1 = sum_edges ((1/(8s))/2) 1_e with total weight 17/(16s)<=1, "
            "so b/w in QSTAB(C17)^circ."
        ),
        "independent_set_size": len(POINTS),
        "independent_set_points": [list(p) for p in POINTS],
        "bad_pairs": bad_pairs,
        "sum_over_I_of_b_tensor_c": sum_I,
        "sum_exact": "68/64 = 17/16",
        "conclusion": (
            "b tensor c is in C(C17) tensor C(C17) but not in STAB(C17 boxtimes C17)^circ, "
            "hence not in C(C17 boxtimes C17); tensor closure FAILS."
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
