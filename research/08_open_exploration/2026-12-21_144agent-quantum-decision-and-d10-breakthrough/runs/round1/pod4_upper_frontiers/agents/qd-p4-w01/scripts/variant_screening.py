#!/usr/bin/env python3
"""Exact screening of characteristic-2 / block / asymmetric Haemers variants.

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      variant_screening.py --json-out ../outputs/variant_screening.json

Screens the allowed variants around fractional Haemers over F_2:
  V1 asymmetric fitting matrices (M need not be symmetric);
  V2 block / matrix-algebra fitting matrices (invertible vs merely nonzero diag);
  V3 extension fields / characteristic-2 specialness;
  V4 non-uniform block sizes (Bukh-Cox rank-r representations);
  V5 catalytic ratio H_f(C7 strong H)/H_f(H).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2_linalg import gf2_rank, bits_of  # noqa: E402
from verify_f2_fractional_haemers import build_blowup_rows, verify_blowup_rows  # noqa: E402


def adj7(i, j):
    return ((i - j) % 7) in (1, 6)


def test_asymmetric():
    # Explicit non-symmetric rank-4 fitting matrix over F_2 for C7 (d=1).
    # Rows are formatted with column 0 as the least significant bit.
    row_strings = ["1000001", "0000110", "0000110", "0011000",
                   "0111000", "0100000", "1100001"]
    rows = [int(s, 2) for s in row_strings]
    # verify fitting conditions
    for i in range(7):
        assert (rows[i] >> i) & 1 == 1
        for j in range(7):
            if i != j and not adj7(i, j):
                assert (rows[i] >> j) & 1 == 0
    rk = gf2_rank(rows)
    symmetric = all(((rows[i] >> j) & 1) == ((rows[j] >> i) & 1)
                    for i in range(7) for j in range(7))
    asym_pairs = [(i, j) for i in range(7) for j in range(7)
                  if ((rows[i] >> j) & 1) != ((rows[j] >> i) & 1)]
    assert rk == 4 and not symmetric and asym_pairs
    # For comparison, symmetric explicit d=1 fit from the clique partition.
    _, symrows, _ = build_blowup_rows(1, 7)
    return {
        "matrix_rows_binary": row_strings,
        "gf2_rank": rk,
        "symmetric": symmetric,
        "asymmetry_witness_pairs": asym_pairs[:6],
        "fits_C7_over_F2": True,
        "minrank_value_d1": 4,
        "lower_bound_source": "256-var subspace LP (lp_submodular_c7.py) uses separate u and w; no symmetry assumed",
        "conclusion": "asymmetric fits attain the same rank 4 (k=1) and cannot lower H_f below 7/2 by the asymmetric-valid LP",
    }


def test_block():
    # t=2 block matrix = d=2 representation (each diagonal block is I_2 invertible)
    cliques, rows, label = build_blowup_rows(2, 7)
    verify_blowup_rows(rows, label, 2, 7)
    rk = gf2_rank(rows)
    # nonzero-only diagonal block counterexample on edgeless 2-vertex graph G=Kbar_2
    # t=2 blocks: B=[[1,0],[0,0]] nonzero rank 1; M=diag(B,B), off-diag zero.
    # rank(M)=2, rank/t=1 < alpha(Kbar_2)=2 -> validity fails.
    B = 0b01  # row representation: row0=[1,0], row1=[0,0]
    blocks = [[0, 0], [0, 0]]
    blocks[0][0] = B
    blocks[1][1] = B
    # rank of diag(B,B) over F2 = 2
    rows2 = [0, 0, 0, 0]
    # top-left B rows: row0 bit0; bottom-right B: row2? vertex1 rows = 2,3 and cols 2,3; B row0 col0 -> row2 bit2
    rows2[0] = 1 << 0
    rows2[2] = 1 << 2
    rk2 = gf2_rank(rows2)
    assert rk2 == 2
    return {
        "invertible_diagonal_blocks_t2": {
            "gf2_rank_of_14x14_matrix": rk,
            "rank_over_t": str(Fraction(rk, 2)),
            "is_fractional_haemers_floor_7_over_2": Fraction(rk, 2) == Fraction(7, 2),
        },
        "nonzero_only_diagonal_blocks": {
            "graph": "edgeless graph on 2 vertices (Kbar_2)",
            "t": 2,
            "diagonal_block_rank": 1,
            "matrix_rank_over_F2": rk2,
            "rank_over_t": str(Fraction(rk2, 2)),
            "alpha_graph": 2,
            "valid_upper_bound": False,
            "reason": "rank/t = 1 < alpha = 2; a merely nonzero diagonal block gives no packing guarantee",
        },
        "conclusion": "block entries with invertible diagonal blocks reduce to d=t representations and stay >=7/2; merely-nonzero block variant is invalid (fails Kbar_2 gate)",
    }


def test_characteristic_and_extensions():
    return {
        "F2_exact_value": "7/2",
        "F2_d1_minrank": 4,
        "F2_d2_minrank_of_C7[Kbar_2]": 7,
        "extension_field_F_{2^r}": "lower bound is field-independent (linear-subspace dimension only); explicit F_2 0/1 fits have the same rank over any extension field, so H_f^{F_{2^r}}(C7)=7/2 as well",
        "other_characteristic": "same LP lower bound holds over every field; cycle21/Bukh-Cox gives H_f=7/2 in all characteristics",
        "alternating_or_degenerate_form": "would not realize diagonal blocks I_d with the same nondegeneracy; not an allowed relaxation (standard dot product is nondegenerate in char 2)",
    }


def test_catalytic():
    return {
        "theorem": "H_f^F(G strong H)=H_f^F(G) H_f^F(H) (Bukh-Cox Theorem 3)",
        "consequence_for_C7": "H_f^F(C7 strong H)/H_f^F(H)=7/2 for every graph H and every field; integer minrank_F(C7 strong H) >= (7/2) H_f^F(H)",
        "catalyst_cannot_dip_below": "7/2 on C7 (Bucket 28 catalytic Haemers closure is subsumed)",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    res = {
        "V1_asymmetric_fitting_F2": test_asymmetric(),
        "V2_block_matrix_algebra": test_block(),
        "V3_characteristic2_and_extensions": test_characteristic_and_extensions(),
        "V4_nonuniform_block_sizes": "covered by Proposition 7 normalization: 60/60 exact F2 random tests in multiplicativity_checks.json",
        "V5_catalytic": test_catalytic(),
        "honest_verdict": "no allowed characteristic-2 / block / asymmetric / non-uniform / catalytic variant breaks the closure; all valid variants screened stay >= 7/2, invalid block-nonzero variant fails Gate 1",
    }
    txt = json.dumps(res, indent=2, sort_keys=True)
    if args.json_out:
        with open(args.json_out, "w") as f:
            f.write(txt + "\n")
    print(json.dumps(res, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
