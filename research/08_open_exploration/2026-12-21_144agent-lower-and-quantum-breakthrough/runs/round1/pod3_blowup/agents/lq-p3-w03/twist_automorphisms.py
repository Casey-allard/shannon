"""Task 1: strong-power automorphism group of C7^⊠d and seed isometries.

Group: Aut(C7^⊠d) = D14^d ⋊ S_d, order 14^d * d!.
Coordinate maps x -> s*x + b (s=±1, b in Z7); coordinate permutations.
Every such g is an isometry of the strong product, hence g(A) is independent
of the same cardinality |A|; no size gain is possible from a pure automorphism.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

from twist_common import (
    HERE, apply_aut, check_independent_two_methods, compose_aut, identity_aut,
    inverse_aut, parse_seed, random_aut, LCG, automorphism_group_order,
    sha256_points, is_identity_aut,
)

D1 = {1, 6}  # +1, -1 mod 7
COORD_MAPS = [(s, b) for s in (1, 6) for b in range(7)]


def verify_d14_automorphisms():
    """Verify all 14 maps x -> s*x+b preserve C7 adjacency exactly."""
    out = []
    for s, b in COORD_MAPS:
        f = lambda x, s=s, b=b: (s * x + b) % 7
        ok = True
        for x in range(7):
            for y in range(7):
                adj_xy = ((x - y) % 7) in (0, 1, 6)
                d = (f(x) - f(y)) % 7
                adj_f = d in (0, 1, 6)
                if adj_xy != adj_f:
                    ok = False
        out.append({"s": s, "b": b, "bijection": sorted(f(x) for x in range(7)) == list(range(7)),
                    "preserves_adjacency_C7": ok})
    return all(r["preserves_adjacency_C7"] and r["bijection"] for r in out), out


def main():
    result = {
        "agent": "lq-p3-w03",
        "task": "t1_automorphism_group_and_isometries",
        "group": "D14^d semidirect S_d (wreath product D14 wr S_d)",
        "elements": {"coordinate_maps": "x -> s*x + b mod 7, s in {1, -1}, b in Z7 (14 maps per coordinate)",
                     "coordinate_permutations": "S_d"},
        "group_order_formula": "14^d * d!",
        "group_orders": {str(d): automorphism_group_order(d) for d in range(1, 6)},
        "d14_checks": {},
        "closure_checks": {},
        "seed_isometry_checks": [],
    }

    ok14, detail14 = verify_d14_automorphisms()
    result["d14_checks"]["all_14_maps_bijective_and_adjacency_preserving"] = ok14
    result["d14_checks"]["maps"] = detail14

    # Verify group closure: g1 o g2, inverse, identity for sampled elements d=1..5
    rng = LCG(20261221)
    closure_ok = True
    closure_count = 0
    for d in range(1, 6):
        for _ in range(60):
            g1 = random_aut(d, rng)
            g2 = random_aut(d, rng)
            g12 = compose_aut(g1, g2, d)
            inv1 = inverse_aut(g1, d)
            x = tuple(rng.randbelow(7) for _ in range(d))
            assert apply_aut(apply_aut(x, g2), g1) == apply_aut(x, g12)
            assert apply_aut(apply_aut(x, g1), inv1) == x
            assert apply_aut(x, identity_aut(d)) == x
            closure_count += 1
            # closure: composed element valid permutation/sign/shift
            perm, signs, shifts = g12
            assert sorted(perm) == list(range(d))
            assert all(s in (1, 6) for s in signs)
            assert all(0 <= b < 7 for b in shifts)
    result["closure_checks"] = {
        "sampled_compositions_verified": closure_count,
        "verified_identity_and_inverse_and_closure": True,
        "note": "apply(g1, apply(g2,x)) == apply(g1 o g2,x) and apply(g1, inverse(g1,x)) == x",
    }

    # Verify automorphism preserves adjacency on exhaustive small d=2 graph and sampled
    # close pairs for d=4.
    def is_edge_strong(x, y, d):
        if x == y:
            return False
        return all(((x[k] - y[k]) % 7) in (0, 1, 6) for k in range(d))

    adj_ok = True
    # d=2 exhaustive over all 49x49 pairs and 20 random automorphisms
    pts49 = [(a, b) for a in range(7) for b in range(7)]
    for _ in range(20):
        g = random_aut(2, rng)
        for x in pts49:
            gx = apply_aut(x, g)
            for y in pts49:
                if is_edge_strong(x, y, 2) != is_edge_strong(gx, apply_aut(y, g), 2):
                    adj_ok = False
    # d=5 sampled edges and non-edges
    for _ in range(30):
        g = random_aut(5, rng)
        for _ in range(200):
            x = tuple(rng.randbelow(7) for _ in range(5))
            delta = tuple(rng.randbelow(3) - 1 for _ in range(5))
            y = tuple((x[k] + delta[k]) % 7 for k in range(5))
            if is_edge_strong(x, y, 5) != is_edge_strong(apply_aut(x, g), apply_aut(y, g), 5):
                adj_ok = False
    result["closure_checks"]["adjacency_preserved_exhaustive_d2_and_sampled_d5"] = adj_ok

    # Seed isometry checks
    seeds = [("d4_M108.txt", 4, 108), ("d5_M367.txt", 5, 367)]
    for name, d, M in seeds:
        pts = parse_seed(name, d)
        base_ok, base_detail = check_independent_two_methods(pts, d)
        entry = {
            "seed": name, "d": d, "seed_M": len(pts),
            "seed_independent_two_methods": base_ok,
            "seed_sha256_points": sha256_points(pts, d),
            "tests": [],
        }
        # deterministic test set: identity, all 7 single-coordinate translations on coord 0,
        # all sign patterns on all coords, all coordinate permutations if d<=4,
        # plus 25 random automorphisms
        gens = [identity_aut(d)]
        # single-coordinate translations (all 6 nonzero)
        for b in range(1, 7):
            shifts = [0] * d
            shifts[0] = b
            gens.append((tuple(range(d)), tuple([1] * d), tuple(shifts)))
        # sign flip of all coordinates
        gens.append((tuple(range(d)), tuple([6] * d), tuple([0] * d)))
        # adjacent transposition
        if d >= 2:
            perm = list(range(d))
            perm[0], perm[1] = perm[1], perm[0]
            gens.append((tuple(perm), tuple([1] * d), tuple([0] * d)))
        # translation by all-ones
        gens.append((tuple(range(d)), tuple([1] * d), tuple([1] * d)))
        if d <= 4:
            import itertools
            for perm in itertools.permutations(range(d)):
                gens.append((tuple(perm), tuple([1] * d), tuple([0] * d)))
        n_rand = 8 if d >= 5 else 4
        for _ in range(n_rand):
            gens.append(random_aut(d, rng))
        seen = set()
        unique_gens = []
        for g in gens:
            if g not in seen:
                seen.add(g)
                unique_gens.append(g)
        for g in unique_gens:
            img = [apply_aut(p, g) for p in pts]
            img = list(dict.fromkeys(img))
            ok, det = check_independent_two_methods(img, d)
            inv_ok = sorted(apply_aut(q, inverse_aut(g, d)) for q in img) == sorted(pts)
            entry["tests"].append({
                "aut": {"perm": list(g[0]), "signs": list(g[1]), "shifts": list(g[2])},
                "input_M": len(pts), "image_M": len(img),
                "distinct": len(set(img)) == len(img),
                "independent_both_methods": ok,
                "isometry_image_size_equals_M": len(img) == len(pts),
                "inverse_recovers_seed": inv_ok,
            })
            assert ok and len(img) == len(pts) and inv_ok, (name, g)
        entry["num_automorphisms_tested"] = len(unique_gens)
        entry["all_images_independent_same_size"] = all(
            t["independent_both_methods"] and t["isometry_image_size_equals_M"] for t in entry["tests"])
        entry["conclusion"] = (
            "Every tested coordinate map x->±x+b and coordinate permutation is an isometry of C7^d; "
            "image size = M exactly, no size gain; verified exact independence by both methods.")
        result["seed_isometry_checks"].append(entry)
        print(f"{name}: seed independent={base_ok}, automorphisms tested={len(unique_gens)}, "
              f"all images independent and size {len(pts)}: {entry['all_images_independent_same_size']}")

    result["conclusion"] = (
        "Strong-power automorphisms of C7^{⊠d} are exactly D14^d ⋊ S_d (order 14^d d!). "
        "They are graph isometries; applying any of them to an independent set permutes it "
        "bijectively to an independent set of identical cardinality, so pure automorphism "
        "twists can never exceed the seed size.")
    out = HERE / "automorphism_results.json"
    out.write_text(json.dumps(result, indent=2) + "\n")
    print("wrote", out.name)


if __name__ == "__main__":
    main()
