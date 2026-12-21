#!/usr/bin/env python3
"""Exact checks for phase twists and domain-wall stitching at d=12.

1. Fiber-wise phase shear twist: F(a,b) = (a + phi(b), b) for any map
   phi: Z7^5 -> Z7^7 (e.g. linear) maps the strong product A x B (A=d7 seed,
   B=d5 seed) bijectively to an independent set of the SAME size |A||B|.
   Proof: if b != b' then B-coordinates separate b,b' by >=2 in some
   coordinate (B independent), so the image points are non-confusable; if
   b == b' then the fiber is the translate A+phi(b) of the independent set A.
   Verified concretely on the small analogue d4 x d4 (M=11664) with a
   deterministic linear phi.
2. Non-automorphism diagonal multipliers: for the d7 seed and d5 seed, every
   single-coordinate multiplier x_j -> a*x_j (a in {2,3,4,5}) produces an exact
   conflicting pair (only a in {1,6} are isometries).  Since the d12 product
   d7 x d5 contains fixed-factor slices of both seeds, any non-automorphism
   diagonal multiplier on any coordinate destroys independence of the product.
3. Domain-wall / layered gluing: a one-coordinate layered code in Z7 x Z7^11
   requires pairwise cross-independent adjacent layer sets S_i,S_{i+1}.  For
   the d5 seed (and canonical PS d5 code) the closed neighborhood N(I5) is the
   entire grid Z7^5; hence for any product d11 code A containing the d5 factor,
   N(A) = N(C6) x N(I5) is the entire grid Z7^11, so no nonempty translate
   A+Delta can be cross-independent from A.  Translated full-code layers are
   therefore impossible.  Non-translate arbitrary layer sets are not certified
   here (honest limitation).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error twist_checks.py
"""
from pathlib import Path
import json
import random
import sys
import time

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from z7common import (AGENT_DIR, INPUTS, load_txt_points, load_witness_points,
                      exact_independent, sha256_file)
from gao_extract import neighborhood_mask


def main():
    t0 = time.time()
    out = {"agent": "qd-p3-w16", "pod": "pod3_lower_bound"}
    d7 = load_txt_points(INPUTS / "prior_d7_M3686.txt")
    d5 = load_txt_points(INPUTS / "d5_M367.txt")
    d4 = load_txt_points(INPUTS / "prior_d4_M108.txt")

    # ---- 1. fiber-wise shear twist on small analogue d4 x d4 ---------------
    rng = random.Random(20261221)
    phi = [[rng.randrange(7) for _ in range(4)] for _ in range(4)]

    def apply_phi(b):
        return tuple(sum(phi[i][j] * b[j] for j in range(4)) % 7 for i in range(4))

    twisted = []
    for a in d4:
        for b in d4:
            pb = apply_phi(b)
            twisted.append(tuple((a[i] + pb[i]) % 7 for i in range(4)) + b)
    uniq = len(set(twisted))
    ok, pair, method = exact_independent(twisted, 8)
    out["fiber_shear_d4xd4"] = {
        "phi_matrix": phi, "raw_pairs": len(d4) * len(d4), "distinct_image_points": uniq,
        "independent_exact": bool(ok), "conflict": pair, "method": method,
        "size_equal_product": uniq == len(d4) * len(d4),
        "phi_is_linear_over_Z7": True,
    }
    print("fiber shear d4xd4: distinct", uniq, "independent", ok, "method", method)

    # ---- 2. single-coordinate non-automorphism multiplier kills -------------
    kills = {}
    for label, I in (("d5_seed_M367", d5), ("d7_seed_M3686", d7)):
        d = len(I[0])
        arr = np.asarray(I, dtype=np.int64)
        row = []
        for j in range(d):
            for a in (2, 3, 4, 5):
                timg = arr.copy()
                timg[:, j] = (a * timg[:, j]) % 7
                pts = [tuple(int(x) for x in p) for p in timg]
                ok, pair, method = exact_independent(pts, d)
                entry = {"coord": j, "multiplier": a, "independent": bool(ok),
                         "conflict_pair": None if ok else [list(pts[pair[0]]), list(pts[pair[1]])],
                         "method": method}
                row.append(entry)
        allk = all(not e["independent"] for e in row)
        out["diagonal_nonauto_kills_" + label] = {"tested": len(row), "all_killed": allk,
                                                  "details": row}
        kills[label] = {"tested": len(row), "all_killed": allk}
        print(label, "single-coordinate non-unit multipliers tested", len(row), "all killed", allk)
    # exhaustive diagonal patterns for d5 seed (4*5*... prior w03 already did);
    # here record the structural consequence for the d12 product.
    out["d12_product_diagonal_consequence"] = (
        "d12 product A(d7) x B(d5): a diagonal multiplier m=(m_A,m_B). If any "
        "coordinate j in the d7 block has m_j not in {1,6}, the fixed-b slice "
        "A(m_A .) x {m_B b} contains the exact conflict found for the d7 seed; "
        "if any coordinate j in the d5 block has m_j not in {1,6}, the fixed-a "
        "slice {m_A a} x B(m_B .) contains the conflict found for the d5 seed "
        "(and prior lq-p3-w03 exhaustively killed all 7776 d5 patterns except "
        "sign automorphisms). Hence only isometric sign/permutation/shift "
        "twists survive; all have exactly the same size |A||B|.")

    # ---- 3. neighborhood coverage (domain-wall obstruction) ----------------
    cov = {}
    for label, I, d in (("d5_seed_M367", d5, 5), ("d7_seed_M3686", d7, 7)):
        N = neighborhood_mask(I, d)
        cov[label] = {"grid_size": 7 ** d, "covered": int(N.sum()),
                      "coverage_fraction": float(N.mean()),
                      "covers_entire_grid": bool(N.all())}
        print(label, "N(I) coverage", cov[label])
    # canonical PS d5 code from prior base data (read-only)
    with open(INPUTS / "prior_w09_base_data.json") as f:
        bd = json.load(f)
    I5c = [tuple(p) for p in bd["canonical_PS_I5"]]
    Nc = neighborhood_mask(I5c, 5)
    cov["canonical_PS_d5_M367"] = {"grid_size": 7 ** 5, "covered": int(Nc.sum()),
                                   "coverage_fraction": float(Nc.mean()),
                                   "covers_entire_grid": bool(Nc.all())}
    print("canonical PS d5 coverage", cov["canonical_PS_d5_M367"])
    out["neighborhood_coverage"] = cov
    out["domain_wall_consequence"] = (
        "If N(I5)=Z7^5 then for any product code A=C6 x I5 in Z7^11, "
        "N(A)=N(C6) x N(I5)=Z7^11; for every nonempty translate A+Delta we have "
        "(A+Delta) cap N(A) nonempty, so A and A+Delta are never "
        "cross-independent. Thus one-coordinate layered domain walls built "
        "from translated copies of the d11 product code have at most one "
        "nonempty layer (no gain). Arbitrary non-translate layer sets are not "
        "excluded by this observation.")

    # ---- 4. small layering illustration: alpha(C7^2)=10 > 3*3=9 -------------
    out["layering_small_illustration"] = {
        "alpha_C7_squared": 10, "best_product_d1_d1": 9,
        "note": "Layering can beat the pure product at d=2 (DP witness has 10 points vs 9), "
                "but at d=12 the translated-full-code layered mechanism is blocked as above."
    }
    out["seconds"] = round(time.time() - t0, 2)
    with open(AGENT_DIR / "twist_checks_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote twist_checks_results.json in", out["seconds"], "s")


if __name__ == "__main__":
    main()
