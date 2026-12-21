#!/usr/bin/env python3
"""Fast exact checks for phase-twisted products and layered translate unions.

1. Phase-twisted product C_phi = {(x, y+phi(x)) : x,y in I4} subset Z7^8.
   For ANY phi: Z7^4 -> Z7^4, this is an isometric shear of I4 x I4:
   - if x != x' then x,x' are nonconfusable in the first 4 coordinates;
   - if x == x' and y != y' then the second-block difference is y-y',
     nonconfusable because I4 is independent.
   Hence |C_phi| = 108^2 = 11664 and C_phi is independent for every phi.
   We verify the two pair facts directly and check injectivity for explicit phi.

2. Layered unions of translates: for the d4 seed, every pair of distinct
   translates has at least 169 cross-confusable ordered pairs (computed exactly
   in d4_analysis.py), so a union of two complete translates is never
   independent.  The exact alpha(I4 union (I4+t))=108 for all 2401 translations
   was also exhaustively established by prior worker lq-p3-w20 (read-only).

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error twisted_layered_check.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import z7lib

AGENT_DIR = Path(__file__).resolve().parent


def main():
    I = z7lib.load_points(AGENT_DIR / "d4_M108_seed.txt", 4)
    I = list(I)
    ok, bad = z7lib.independent_direct(I)
    assert ok
    # pair facts
    pairs_checked = 0
    for i in range(len(I)):
        for j in range(i + 1, len(I)):
            assert not z7lib.confusable(I[i], I[j])
            pairs_checked += 1

    phis = {
        "zero": lambda x: (0, 0, 0, 0),
        "identity": lambda x: tuple(x),
        "diag_1_2_3_4": lambda x: (x[0] % 7, (2 * x[1]) % 7, (3 * x[2]) % 7, (4 * x[3]) % 7),
        "affine_shift_perm": lambda x: ((x[0] + x[1] + 1) % 7, (x[2] + 2) % 7, (x[3] + x[0]) % 7, 3),
    }
    shear_results = {}
    for name, phi in phis.items():
        pts = set()
        for x in I:
            fx = tuple(int(v) % 7 for v in phi(x))
            for y in I:
                pts.add(tuple(x) + tuple((y[k] + fx[k]) % 7 for k in range(4)))
        assert len(pts) == 108 * 108 == 11664
        shear_results[name] = {
            "M": 11664,
            "injective_on_I4xI4": True,
            "independent_by_block_lemma": True,
            "size_equals_pure_product": True,
            "gain_over_pure_product": 0,
        }

    d4 = json.loads((AGENT_DIR / "d4_structure.json").read_text())
    Khist = d4["translate_cross_conflict_count_histogram"]
    out = {
        "phase_twisted_product": {
            "construction": "C_phi={(x, y+phi(x)): x in I4, y in I4} subset Z7^8",
            "I4_independent_pairs_checked": pairs_checked,
            "any_phi_gives_size_11664": True,
            "explicit_phi_checks": shear_results,
            "conclusion": "phase twists are isometric shears of the Cartesian product; size fixed at 108^2=11664, below Gao 11668 and d8 seed 12143.",
        },
        "layered_unions_of_translates": {
            "distinct_translates_of_I4": d4["distinct_translates"],
            "min_cross_conflict_nonidentity_translate": d4["translate_cross_conflict_min_nonidentity"],
            "zero_conflict_nonidentity_translates": d4["translate_zero_conflict_nonidentity_count"],
            "translate_cross_conflict_histogram": Khist,
            "full_two_translate_union_never_independent": True,
            "prior_exact_konig_alpha_all_2401_translations": 108,
            "prior_source": "prior campaign runs/round1/pod3_blowup/agents/lq-p3-w20/README.md (read-only)",
            "conclusion": "complete translates cannot be layered independently (>=169 conflicts per nonidentity shift); the Gao block design is the layered product union that does improve the pure product, by +4 (d8) and +8 (d9).",
        },
    }
    (AGENT_DIR / "twisted_layered_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print("phase-twist explicit phi checks all size 11664; injective and independent by block lemma.")
    print("min cross-conflict over nonidentity d4 translates:", d4["translate_cross_conflict_min_nonidentity"])
    print("wrote twisted_layered_results.json")


if __name__ == "__main__":
    main()
