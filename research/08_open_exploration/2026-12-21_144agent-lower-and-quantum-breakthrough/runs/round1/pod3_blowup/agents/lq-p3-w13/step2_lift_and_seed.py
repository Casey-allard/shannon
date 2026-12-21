#!/usr/bin/env python3
"""Step 2: re-derive the Stage21C1 catalyst lift from public Lean sources and
check it against the seed d=8 M=12143.

Public Lean source (read-only):
  ShannonC7/Stage21Records.lean
    - fiber_self_compl_quad_lift   (lines 663-704)
    - paleyGraphSelfCompl / c5_baseR5_het_lift (lines 354-399, 2292-2337)
    - w8F0..w8F4  (lines 2486-2506)  (the 70-vertex [28,5,10,22,5] witness in C5 x C7^3)
  ShannonC7/TandonDataLower.lean (baseR5 fibers, parsed in parse_baseR5.py)
"""
import hashlib
import json
import os
import c5lib

HERE = os.path.dirname(os.path.abspath(__file__))


def parts_above(n):
    p = HERE
    for _ in range(n):
        p = os.path.dirname(p)
    return p


ROOT = parts_above(8)
SEED = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt")

# w8F0..w8F4 copied verbatim from public ShannonC7/Stage21Records.lean lines 2486-2506
W8 = {
    0: [(0, 2, 1), (0, 2, 6), (1, 2, 3), (1, 4, 1), (1, 4, 3), (1, 6, 0), (2, 0, 4), (2, 1, 1),
        (2, 1, 6), (2, 3, 5), (2, 5, 5), (2, 6, 2), (3, 2, 3), (3, 3, 0), (3, 4, 2), (3, 5, 0),
        (4, 0, 6), (4, 1, 1), (4, 2, 5), (4, 4, 4), (4, 6, 2), (4, 6, 4), (5, 1, 3), (5, 3, 0),
        (5, 3, 2), (5, 5, 6), (6, 3, 4), (6, 5, 1)],
    1: [(0, 0, 3), (0, 0, 5), (0, 5, 5), (6, 0, 1), (6, 5, 3)],
    2: [(0, 3, 5), (0, 4, 0), (1, 0, 1), (3, 1, 1), (3, 1, 6), (3, 5, 5), (5, 0, 4), (5, 0, 6),
        (5, 2, 4), (5, 5, 5)],
    3: [(0, 5, 2), (1, 0, 4), (1, 1, 6), (1, 2, 1), (1, 2, 3), (1, 5, 4), (1, 6, 6), (2, 3, 5),
        (2, 4, 0), (2, 4, 2), (3, 0, 4), (3, 2, 3), (3, 6, 0), (3, 6, 2), (4, 3, 1), (4, 3, 6),
        (4, 4, 3), (5, 1, 2), (5, 5, 0), (5, 6, 2), (6, 2, 0), (6, 3, 2)],
    4: [(0, 0, 2), (0, 4, 6), (6, 0, 0), (6, 0, 5), (6, 5, 4)],
}


def load_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in line.split()))
    return pts


def main():
    with open(os.path.join(HERE, "baseR5_fibers.json")) as f:
        bR = json.load(f)
    V = {int(k): [tuple(p) for p in v] for k, v in bR["fibers"].items()}
    U = {k: [tuple(p) for p in v] for k, v in W8.items()}
    out = {}

    # sizes / composition of the 70-vertex catalyst
    usize = {str(k): len(v) for k, v in U.items()}
    out["U_w8F_sizes"] = usize
    out["U_total"] = sum(len(v) for v in U.values())
    assert out["U_total"] == 70
    out["baseR5_fiber_sizes"] = {str(k): len(v) for k, v in V.items()}

    # verify the catalyst U in C5 x C7^3
    chkU = c5lib.check_c5_independent(U, 3)
    out["U_check_C5_x_C7^3"] = chkU
    assert chkU["ok"]

    # tau(h)=2h mod 5 is the inverse of the self-complement isomorphism psi3(h)=3h
    tau = c5lib.tau_affine(2, 0)
    assert c5lib.is_anti_automorphism_c5(tau)
    out["tau"] = {str(k): v for k, v in tau.items()}
    out["tau_anti_automorphism_C5"] = True

    # the Stage21C1 lifted set in Z7^8 (U in first 3 coordinates, baseR5 fiber in last 5)
    S = c5lib.materialize_lift(U, V, tau, 3, 5)
    Sset = set(S)
    assert len(Sset) == len(S) == c5lib.lift_size(U, V, tau)
    out["lift_size_formula"] = c5lib.lift_size(U, V, tau)
    out["lift_size_terms"] = {str(x): len(U[x]) * len(V[tau[x]]) for x in range(5)}
    assert out["lift_size_formula"] == 12143

    seed = load_seed(SEED)
    seedset = set(seed)
    out["seed_M"] = len(seed)
    with open(SEED, "rb") as fh:
        out["seed_sha256"] = hashlib.sha256(fh.read()).hexdigest()
    out["lift_equals_seed_set"] = (Sset == seedset)
    out["lift_intersection_with_seed"] = len(Sset & seedset)
    out["seed_all_coords_0_6"] = all(all(0 <= c <= 6 for c in p) for p in seed) and all(len(p) == 8 for p in seed)

    # exact verification of the seed by two methods
    print("verifying seed d=8 M=12143 method (i) bitset ...")
    out["seed_method_i_bitset"] = c5lib.independent_bitset(seed, 8, chunk=64)
    print("verifying seed d=8 M=12143 method (ii) direct ...")
    out["seed_method_ii_direct"] = c5lib.independent_direct(seed, 8, chunk=48)
    assert out["seed_method_i_bitset"]["ok"]
    assert out["seed_method_ii_direct"]["ok"]

    # exact baseline relation
    out["baseline_relation"] = {
        "M": 12143, "d": 8,
        "beats_certified_baseline": c5lib.beats_baseline(12143, 8),
        "root_float": c5lib.root_float(12143, 8),
    }
    with open(os.path.join(HERE, "results_step2_lift_seed.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("U total:", out["U_total"], "lift size:", out["lift_size_formula"],
          "lift==seed:", out["lift_equals_seed_set"], "intersection:", out["lift_intersection_with_seed"])
    print("seed independent (bitset):", out["seed_method_i_bitset"])
    print("seed independent (direct):", out["seed_method_ii_direct"])


if __name__ == "__main__":
    main()
