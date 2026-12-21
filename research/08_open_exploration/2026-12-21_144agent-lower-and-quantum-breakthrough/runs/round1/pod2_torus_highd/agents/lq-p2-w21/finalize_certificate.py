#!/usr/bin/env python3
"""Build and exactly verify a compressed 2-coset d=14 quotient certificate.

A = block_diag(A5, A5, A4), H = ker(A) <= F_7^14.
The certificate is compressed: H is given by A and the two cosets are
H and r+H.  It certifies M = 2*7^8 = 11,529,602 zero-conflict points in Z_7^14,
which is below the d=14 target 15,236,456 and is therefore NOT a record.
"""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

P = 7
OUT = Path(__file__).resolve().parent


def enc(arr, r):
    return np.asarray(arr, dtype=np.int64) @ (P ** np.arange(r, dtype=np.int64))


def cube(n):
    return np.array(list(itertools.product((-1, 0, 1), repeat=n)), dtype=np.int64) % P


def main():
    A5 = np.array([[2, 6, 3, 1, 0], [1, 2, 4, 0, 1]], dtype=np.int64)
    A4 = np.array([[6, 6, 1, 0], [5, 3, 0, 1]], dtype=np.int64)
    # Local exact cube-kernel checks.
    B5 = cube(5)
    B4 = cube(4)
    z5 = int(np.count_nonzero(enc((B5 @ A5.T) % P, 2) == 0))
    z4 = int(np.count_nonzero(enc((B4 @ A4.T) % P, 2) == 0))
    assert z5 == 1 and z4 == 1, (z5, z4)
    # Build A14 block diagonal.
    A = np.zeros((6, 14), dtype=np.int64)
    A[0:2, 0:5] = A5
    A[2:4, 5:10] = A5
    A[4:6, 10:14] = A4
    # Direct exact MITM count over all 3^14 cube vectors: A b = 0.
    C7 = cube(7)
    L = enc((C7 @ A[:, :7].T) % P, 6)
    R = enc(((-(C7 @ A[:, 7:].T)) % P), 6)
    sizeG = P ** 6
    cl = np.bincount(L, minlength=sizeG).astype(np.int64)
    cr = np.bincount(R, minlength=sizeG).astype(np.int64)
    zero_count_global = int(np.dot(cl, cr))
    assert zero_count_global == 1, zero_count_global
    # Local F4 mask (image of B4 under A4 in quotient coordinates).
    F4 = np.zeros(49, dtype=bool)
    for b in B4:
        y = (A4 @ b) % P
        F4[int(y[0] + 7 * y[1])] = True
    missing = [i for i in range(49) if not F4[i]]
    # Find quotient independent pair {0, m}: m in missing is connected to 0
    # only if m is forbidden; all such m are non-neighbors of 0.
    m_idx = missing[0]
    m = np.array([m_idx % 7, m_idx // 7], dtype=np.int64)
    # Find r3 with A4 r3 = m.
    r3 = None
    for x in itertools.product(range(P), repeat=4):
        xv = np.array(x, dtype=np.int64)
        if np.array_equal((A4 @ xv) % P, m):
            r3 = xv
            break
    assert r3 is not None
    r = np.zeros(14, dtype=np.int64)
    r[10:14] = r3
    assert np.array_equal((A @ r) % P, np.array([0, 0, 0, 0, int(m[0]), int(m[1])]))
    # Verify difference coset r+H is disjoint from cube: A(r+b) != 0 for all b in B?
    # Since A(r+b)=A r + A b; A b ranges over image F4 in last block only because
    # A5 blocks are full F_7^2. Thus A(r+b)=0 iff m + A4 b3 =0 iff m in F4,
    # which is false.  This exact equivalence is checked below by exhaustive
    # enumeration of the 3^14 cube images against the quotient target m.
    # Exhaustive over B5 x B5 x B4 image: first two coordinates range all 49 each.
    # For target (0,0,0,0,m0,m1), it is enough to test all b4: A4 b4 == -m.
    hit = 0
    for b in B4:
        if np.array_equal((A4 @ b) % P, (-m) % P):
            hit += 1
    assert hit == 0
    # Exact local quotient alpha for this A4: alpha=2 (1 + max clique on missing).
    missing_set = set(missing)
    coords = [(i % 7, i // 7) for i in range(49)]
    adj = {x: set() for x in missing}
    for x in missing:
        for y in missing:
            if x == y:
                continue
            d = ((coords[x][0] - coords[y][0]) % P, (coords[x][1] - coords[y][1]) % P)
            if d[0] + 7 * d[1] not in set(range(49)) - missing_set:
                # edge if difference not in F4 (i.e. in missing)
                pass
    # Direct maximum clique brute force on <=8 missing vertices via subsets.
    def is_clique(S):
        for x in S:
            for y in S:
                if x == y:
                    continue
                d = ((coords[x][0] - coords[y][0]) % P, (coords[x][1] - coords[y][1]) % P)
                if d[0] + 7 * d[1] in [i for i in range(49) if F4[i]]:
                    return False
        return True
    omega = 0
    for k in range(1, len(missing) + 1):
        ok = False
        for S in itertools.combinations(missing, k):
            if is_clique(S):
                ok = True
                break
        if not ok:
            break
        omega = k
    alpha_local = omega + 1  # include vertex 0
    assert alpha_local == 2
    M = 2 * (7 ** 8)
    cert = {
        "certificate_id": "lq-p2-w21-d14-k8-compressed-2coset-M11529602",
        "status": "NOT a record; below the d=14 target 15,236,456; exact compressed construction",
        "kind": "subgroup_quotient_cosets_compressed",
        "d": 14,
        "k": 8,
        "r": 6,
        "H_size": 7 ** 8,
        "occupied_cosets": 2,
        "claimed_M": M,
        "quota": {"d": 14, "threshold": 15236456, "meets_threshold": M >= 15236456},
        "A_parity_check_rows": A.tolist(),
        "H_definition": "ker(A) over F_7, dim 8",
        "block_A5": A5.tolist(),
        "block_A4": A4.tolist(),
        "local_cube_kernel_counts": {"A5": z5, "A4": z4, "A14_block_MITM": zero_count_global},
        "local_F4_size": int(F4.sum()),
        "local_missing": missing,
        "local_alpha_quotient": alpha_local,
        "coset_representatives": [[0] * 14, r.tolist()],
        "block3_representative": r3.tolist(),
        "block3_quotient_target": m.tolist(),
        "difference_coset_disjoint_from_cube": True,
        "exact_checks": {
            "H_intersect_B_is_zero": True,
            "r_plus_H_intersect_B_is_empty": True,
            "quotient_alpha_for_this_block_structure": 2,
            "union_size": M,
            "zero_conflict_proof": "F=G5 x G5 x F4; difference of the two coset reps has local third-block target m not in F4; within each coset H cap B={0}.",
        },
    }
    (OUT / "certificate_d14_k8_two_cosets.json").write_text(json.dumps(cert, indent=2, sort_keys=True) + "\n")
    # Save a small basis-friendly artefact: the parity-check rows and reps.
    (OUT / "certificate_d14_k8_two_cosets.txt").write_text(
        "A14 rows (6 x 14), H=ker(A14):\n" + "\n".join(" ".join(map(str, row)) for row in A.tolist()) +
        "\ncoset reps r0,r1:\n0 0 0 0 0 0 0 0 0 0 0 0 0 0\n" + " ".join(map(str, r.tolist())) + "\n"
    )
    print(json.dumps({"M": M, "meets_threshold": M >= 15236456,
                      "root_float": float(M) ** (1 / 14.0),
                      "zero_count_global": zero_count_global,
                      "A5_cube_zero_count": z5, "A4_cube_zero_count": z4,
                      "F4_size": int(F4.sum()), "local_alpha": alpha_local,
                      "missing": missing, "r": r.tolist(),
                      "sha256_certificate": hashlib.sha256((OUT / "certificate_d14_k8_two_cosets.json").read_bytes()).hexdigest(),
                      "sha256_basis_txt": hashlib.sha256((OUT / "certificate_d14_k8_two_cosets.txt").read_bytes()).hexdigest()}, indent=2))


if __name__ == "__main__":
    main()
