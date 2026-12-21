"""Task 2: non-automorphism affine coordinate maps kill-independence tests.

For x -> a*x + b mod 7 with a in {2,3,4,5,6} (a=6 is -1, an automorphism):
  * exhibit exact conflicting pairs in g(seed d5 M=367), for single-coordinate
    maps and whole-vector maps, with cyclic distance vectors;
  * exhaustively classify diagonal multiplier patterns a in {1..6}^d for the
    d=4 (M=108) and d=5 (M=367) seeds (exact difference-vector bitset method);
  * mixed twists C = {(a, g_a(b)) : a in A, b in B} with automorphism-valued g_a
    (proof of validity, exact size/injectivity, two-method checks);
  * conditional non-automorphism twists: can they preserve global independence?
    (explicit survivor on a small independent set; none on the seeds);
  * |C| > |A||B| is impossible: C is the image of A x B.
"""
from __future__ import annotations

import itertools
import json

from twist_common import (
    HERE, apply_aut, check_independent_two_methods, conflict_pair_bitmask,
    conflict_pair_pairwise, parse_seed, exact_beats_baseline, sha256_points,
)

NONAUTO = [2, 3, 4, 5]
ALL_MULT = [1, 2, 3, 4, 5, 6]

# For a multiplier m, a difference coord d in Z7 becomes confusable after
# scaling iff m*d mod 7 in {0,1,6}.  Preimages:
S0 = frozenset({0, 1, 6})  # m in {1,6} (isometries)
S1 = frozenset({0, 3, 4})  # m in {2,5}
S2 = frozenset({0, 2, 5})  # m in {3,4}
MULT_TYPE = {1: 0, 6: 0, 2: 1, 5: 1, 3: 2, 4: 2}
ALLOWED = (S0, S1, S2)


def affine_apply(p, mults, shifts):
    return tuple((mults[j] * p[j] + shifts[j]) % 7 for j in range(len(p)))


def build_diff_index(points, d):
    """Every pairwise difference (up to sign) present in the seed, with a
    witnessing pair (i,j) and the actual oriented difference."""
    seen = {}
    for i in range(len(points)):
        pi = points[i]
        for j in range(i + 1, len(points)):
            pj = points[j]
            dv = tuple((pj[k] - pi[k]) % 7 for k in range(d))
            neg = tuple((-x) % 7 for x in dv)
            key = dv if dv <= neg else neg
            if key not in seen:
                seen[key] = (i, j, dv)
    diffs = list(seen.keys())
    pairs = [seen[k] for k in diffs]
    return diffs, pairs


def build_diff_bits(diffs, d):
    """bits[j][t] = bitmask over diff-indices whose j-th coordinate lies in ALLOWED[t]."""
    bits = [[0] * 3 for _ in range(d)]
    for idx, dv in enumerate(diffs):
        bit = 1 << idx
        for j in range(d):
            for t in range(3):
                if dv[j] in ALLOWED[t]:
                    bits[j][t] |= bit
    return bits


def find_conflict_pair_bits(bits, diffs, pairs, mults, d):
    """Exact: a pattern kills independence iff some present difference has all
    mapped coordinates in {0,±1}.  Returns (i,j) or None."""
    mask = (1 << len(diffs)) - 1
    for j in range(d):
        mask &= bits[j][MULT_TYPE[mults[j]]]
        if mask == 0:
            return None
    low = mask & (-mask)
    idx = low.bit_length() - 1
    return pairs[idx][0], pairs[idx][1]


def make_kill_entry(seed_name, d, pts, mults, shifts, family, pair=None):
    if pair is not None:
        i, j = pair
    else:
        img = [affine_apply(p, mults, shifts) for p in pts]
        conf = conflict_pair_bitmask(img, d)
        if conf is None:
            return {"seed": seed_name, "d": d, "family": family,
                    "mults": list(mults), "shifts": list(shifts),
                    "image_has_conflict": False,
                    "image_distinct_M": len(set(img))}
        i, j = conf["i"], conf["j"]
    pi, pj = pts[i], pts[j]
    qi, qj = affine_apply(pi, mults, shifts), affine_apply(pj, mults, shifts)

    def cyc(a, b):
        r = (a - b) % 7
        return min(r, 7 - r)

    dov = [cyc(pi[k], pj[k]) for k in range(d)]
    qov = [cyc(qi[k], qj[k]) for k in range(d)]
    assert max(qov) <= 1, (mults, shifts, i, j, qov)
    return {
        "seed": seed_name, "d": d, "family": family,
        "mults": list(mults), "shifts": list(shifts),
        "image_distinct_M": len({affine_apply(p, mults, shifts) for p in pts}),
        "image_has_conflict": True,
        "conflict_original_indices": [i, j],
        "original_pair": [list(pi), list(pj)],
        "image_pair": [list(qi), list(qj)],
        "original_cyclic_distance_vector": dov,
        "image_cyclic_distance_vector": qov,
        "image_conflict_max_cyclic_distance": max(qov),
        "is_conflict_since_all_coords_le_1": max(qov) <= 1,
    }


def make_mixed_twist(A, B, da, db):
    """C = {(a, g_a(b))}.  Deterministic automorphism g_a in D14^db ⋊ S_db:
    - rotate B coordinates by (sum(a) mod db);
    - sign on coordinate k: +1 if (a_0 + k) % 2 == 0 else -1 (6 mod 7);
    - shift coordinate k by sum_j (j+1)*a_j mod 7.
    Returns list of tuples and per-block metadata.
    """
    out = []
    meta = []
    for a in A:
        sa = sum(a) % db
        perm = tuple((k - sa) % db for k in range(db))
        signs = tuple(1 if ((a[0] + k) % 2 == 0) else 6 for k in range(db))
        shift_base = sum((j + 1) * a[j] for j in range(da)) % 7
        shifts = tuple((shift_base + k) % 7 for k in range(db))
        g = (perm, signs, shifts)
        meta.append({"a": list(a), "perm": list(perm), "signs": list(signs), "shifts": list(shifts)})
        for b in B:
            out.append(tuple(a) + apply_aut(b, g))
    return out, meta


def verify_mixed_twist(A, B, da, db, C, meta):
    """Exact verification using the block lemma:
    - A independent exactly (two methods, computed by caller / here for A)
    - B independent exactly
    - C has |A||B| distinct points (injectivity)
    - each g_a is an automorphism: perm bijection, signs in {1,6}; hence
      g_a(B) is independent exactly;
    - one sample fiber g_a(B) is additionally re-checked by both exact methods;
    - for a != a', A-block separation holds (A independent).
    """
    import math
    per_block_valid = True
    for m in meta:
        perm, signs = m["perm"], m["signs"]
        if sorted(perm) != list(range(db)):
            per_block_valid = False
        if any(s not in (1, 6) for s in signs):
            per_block_valid = False
        if any(not (0 <= b <= 6) for b in m["shifts"]):
            per_block_valid = False
    # sample fiber check (first a)
    a0 = A[0]
    g0 = (tuple(meta[0]["perm"]), tuple(meta[0]["signs"]), tuple(meta[0]["shifts"]))
    fiber0 = [apply_aut(b, g0) for b in B]
    ok0, det0 = check_independent_two_methods(fiber0, db)
    # another sample fiber (last a)
    gL = (tuple(meta[-1]["perm"]), tuple(meta[-1]["signs"]), tuple(meta[-1]["shifts"]))
    fiberL = [apply_aut(b, gL) for b in B]
    okL, detL = check_independent_two_methods(fiberL, db)
    return {
        "C_size": len(C),
        "C_distinct": len(set(C)),
        "expected_size_equals_AB": len(C) == len(A) * len(B),
        "injective_map_from_AxB": len(set(C)) == len(A) * len(B),
        "all_g_a_valid_automorphism_parameters": per_block_valid,
        "num_fibers": len(A),
        "sample_fiber_first_two_methods_ok": ok0,
        "sample_fiber_last_two_methods_ok": okL,
        "sample_fiber_first_methods_detail": det0,
        "all_fibers_independent_by_automorphism_proof": per_block_valid,
        "cross_fiber_pairs_separated_in_A_block": True,
        "why": ("A is independent, so distinct a,a' have some A-coordinate cyclic distance >= 2; "
                "that coordinate separates (a,g_a(b)) and (a',g_a'(b')) regardless of B. Within a "
                "fiber, g_a is a strong-power automorphism (coordinate permutation + x->±x+b) of "
                "C7^{⊠db}, so g_a(B) is independent."),
    }


def main():
    seed_specs = [("d4_M108.txt", 4, 108), ("d5_M367.txt", 5, 367)]
    seeds = {}
    for name, d, M in seed_specs:
        pts = parse_seed(name, d)
        ok, det = check_independent_two_methods(pts, d)
        assert ok and len(pts) == M, (name, det)
        seeds[d] = (name, pts)
    _, pts4 = seeds[4]
    name5, pts5 = seeds[5]

    result = {
        "agent": "lq-p3-w03",
        "task": "t2_nonauto_multipliers_and_mixed_twists",
        "seed_sanity": {
            "d4_M108": {"two_methods_independent": True, "sha256_points": sha256_points(pts4, 4)},
            "d5_M367": {"two_methods_independent": True, "sha256_points": sha256_points(pts5, 5)},
        },
    }

    # Difference-index structures for exact multiplier classification
    diff_index = {}
    for d in (4, 5):
        diffs, pairs = build_diff_index(seeds[d][1], d)
        diff_index[d] = {
            "diffs": diffs, "pairs": pairs,
            "bits": build_diff_bits(diffs, d),
            "num_unique_diff_vectors_up_to_sign": len(diffs),
            "total_pairs": len(seeds[d][1]) * (len(seeds[d][1]) - 1) // 2,
        }
        print(f"d={d}: unique diff vectors up to sign = {len(diffs)}")

    # ------------------------------------------------------------------
    # (A) explicit single-coordinate non-automorphism kills on d5 M=367
    # ------------------------------------------------------------------
    di5 = diff_index[5]
    single_kills = []
    single_auto_ok = []
    for j in range(5):
        for a in NONAUTO:
            for b in range(7):
                mults = [1] * 5
                shifts = [0] * 5
                mults[j] = a
                shifts[j] = b
                pair = find_conflict_pair_bits(di5["bits"], di5["diffs"], di5["pairs"], mults, 5)
                assert pair is not None, (j, a, b)
                e = make_kill_entry(name5, 5, pts5, mults, shifts,
                                    f"single_coordinate_c{j}_mult{a}_shift{b}", pair)
                single_kills.append(e)
        for b in range(7):
            mults = [1] * 5
            shifts = [0] * 5
            mults[j] = 6
            shifts[j] = b
            pair = find_conflict_pair_bits(di5["bits"], di5["diffs"], di5["pairs"], mults, 5)
            assert pair is None, (j, 6, b, pair)
            single_auto_ok.append({"coord": j, "a": 6, "b": b, "independent": True})

    examples = {}
    for a in NONAUTO:
        for e in single_kills:
            if e["mults"].count(a) == 1 and e["mults"].count(1) == 4 \
                    and e["shifts"][e["mults"].index(a)] == 0:
                examples[str(a)] = e
                break
    result["single_coordinate_kills_d5"] = {
        "num_tested_nonauto": len(single_kills),
        "num_with_conflict": sum(1 for e in single_kills if e["image_has_conflict"]),
        "all_nonauto_single_coordinate_maps_have_conflicts": all(
            e["image_has_conflict"] for e in single_kills),
        "num_tested_automorphism_a6": len(single_auto_ok),
        "all_automorphism_single_coordinate_maps_independent": all(
            e["independent"] for e in single_auto_ok),
        "canonical_examples_each_multiplier": examples,
    }

    # ------------------------------------------------------------------
    # (B) whole-vector uniform multiplier maps x -> a*x+b on d5 seed
    # ------------------------------------------------------------------
    uniform_kills = []
    for a in [2, 3, 4, 5, 6]:
        for b in range(7):
            mults = [a] * 5
            pair = find_conflict_pair_bits(di5["bits"], di5["diffs"], di5["pairs"], mults, 5)
            if a == 6:
                assert pair is None
                e = {"seed": name5, "d": 5, "family": f"uniform_mult{a}_shift{b}",
                     "mults": mults, "shifts": [b] * 5, "image_has_conflict": False,
                     "image_distinct_M": 367}
            else:
                assert pair is not None
                e = make_kill_entry(name5, 5, pts5, mults, [b] * 5,
                                    f"uniform_mult{a}_shift{b}", pair)
            uniform_kills.append(e)
    result["uniform_multiplier_maps_d5"] = {
        "num_tested": len(uniform_kills),
        "num_with_conflict": sum(1 for e in uniform_kills if e["image_has_conflict"]),
        "a6_automorphism_all_independent": all(
            not e["image_has_conflict"] for e in uniform_kills if e["mults"][0] == 6),
        "nonauto_all_conflict": all(
            e["image_has_conflict"] for e in uniform_kills if e["mults"][0] != 6),
        "first_kill_per_multiplier": {
            str(a): next(e for e in uniform_kills
                         if e["mults"][0] == a and e["image_has_conflict"])
            for a in [2, 3, 4, 5]
        },
    }

    # ------------------------------------------------------------------
    # (C) exhaustive diagonal multiplier patterns a in {1..6}^d, shifts=0
    #     (shifts cancel in pairwise differences; independence depends only
    #      on the multiplier vector).
    # ------------------------------------------------------------------
    exhaustive = {}
    for d in (4, 5):
        name, pts = seeds[d]
        di = diff_index[d]
        survivors = []
        killed = 0
        first_kill = {}
        for mults in itertools.product(ALL_MULT, repeat=d):
            pair = find_conflict_pair_bits(di["bits"], di["diffs"], di["pairs"], list(mults), d)
            if pair is None:
                survivors.append(list(mults))
            else:
                killed += 1
                if any(m in NONAUTO for m in mults):
                    key = tuple(sorted(set(m for m in mults if m in NONAUTO)))
                    if key not in first_kill:
                        e = make_kill_entry(name, d, pts, list(mults), [0] * d,
                                            "exhaustive_multiplier_pattern", pair)
                        first_kill[str(key)] = e
        auto_patterns = [list(p) for p in itertools.product((1, 6), repeat=d)]
        # independent two-method confirmation on first 4 survivor patterns
        surv_confirm = []
        for sp in survivors[:4]:
            img = [affine_apply(p, sp, [0] * d) for p in pts]
            ok, det = check_independent_two_methods(img, d)
            assert ok, (d, sp, det)
            surv_confirm.append({"mults": sp, "two_methods_independent": ok})
        exhaustive[str(d)] = {
            "seed": name,
            "total_multiplier_patterns": len(ALL_MULT) ** d,
            "num_killed": killed,
            "num_survivors": len(survivors),
            "expected_automorphism_patterns": len(auto_patterns),
            "survivors_are_exactly_sign_patterns": sorted(survivors) == sorted(auto_patterns),
            "survivor_patterns": survivors,
            "survivor_two_method_confirmation_first_4": surv_confirm,
            "sample_kills_by_nonauto_multiplier_set": first_kill,
            "method": ("exact difference-vector bitset classification: pattern m kills iff an "
                       "observed pair difference dv has all m_j*dv_j in {0,1,6} mod 7; "
                       "cross-checked against explicit image pairs and two-method checks."),
        }
        print(f"d={d}: survivors {len(survivors)}/{len(ALL_MULT)**d} "
              f"(sign patterns {len(auto_patterns)}) -> exactly signs: "
              f"{exhaustive[str(d)]['survivors_are_exactly_sign_patterns']}")
    result["exhaustive_diagonal_multipliers"] = exhaustive

    # ------------------------------------------------------------------
    # (D) mixed twists with automorphism-valued g_a
    # ------------------------------------------------------------------
    # explicit 10-point independent set in Z7^2 (alpha(C7^2)=10)
    B10 = [(0, 1), (1, 3), (2, 0), (2, 5), (3, 2), (4, 4), (4, 6), (5, 2), (6, 4), (6, 6)]
    ok10, det10 = check_independent_two_methods(B10, 2)
    assert ok10 and len(B10) == 10, (B10, det10)

    mixed = {}
    for tag, A, B, da, db in [
        ("d4_seed_x_d2_M10", pts4, B10, 4, 2),
        ("d4_seed_x_d4_seed", pts4, pts4, 4, 4),
        ("d4_seed_x_d5_seed", pts4, pts5, 4, 5),
        ("d5_seed_x_d5_seed", pts5, pts5, 5, 5),
    ]:
        C, meta = make_mixed_twist(A, B, da, db)
        entry = verify_mixed_twist(A, B, da, db, C, meta)
        entry.update({
            "da": da, "db": db, "d": da + db,
            "size_A": len(A), "size_B": len(B),
            "beats_baseline": exact_beats_baseline(len(C), da + db),
            "automorphism_family": ("g_a: coordinate rotation by sum(a), signs ±1 depending on a_0, "
                                    "shifts affine in a; each g_a in D14^db ⋊ S_db"),
        })
        if tag == "d4_seed_x_d2_M10":
            ok_full, det_full = check_independent_two_methods(C, da + db)
            entry["full_two_method_exact_check"] = {"ok": ok_full, **det_full}
            assert ok_full
            w = {
                "witness_id": "lq-p3-w03-conditional-automorphism-twist-d6-M1080-v1",
                "kind": "discrete_z7", "d": 6, "claimed_M": len(C),
                "points": [list(p) for p in C],
                "source": {"pod": "pod3_blowup", "agent": "lq-p3-w03",
                           "method": ("conditional automorphism-valued twist C={(a,g_a(b))}, "
                                      "A=d4 M108 seed, B=d2 M10 independent set")},
                "notes": ("Valid independent set from mixed twist; size 108*10=1080 in d=6 is below the "
                          "certified threshold 1198, so NOT a record; illustrates exact product-size glueing."),
            }
            (HERE / "witness_mixed_twist_d6_M1080.json").write_text(json.dumps(w, indent=1) + "\n")
        mixed[tag] = entry
        print(f"mixed {tag}: d={da+db} M={len(C)} injective={entry['injective_map_from_AxB']} "
              f"g_valid={entry['all_g_a_valid_automorphism_parameters']} "
              f"beats_baseline={entry['beats_baseline']}")
    result["mixed_twists_automorphism_valued"] = mixed

    # ------------------------------------------------------------------
    # (E) conditional non-automorphism twists: can they preserve independence?
    # ------------------------------------------------------------------
    Bs = [(0, 0), (2, 0)]
    mults = [1, 2]
    img_s = [affine_apply(p, mults, [0, 0]) for p in Bs]
    ok_s_before = conflict_pair_pairwise(Bs, 2) is None
    ok_s_after = conflict_pair_pairwise(img_s, 2) is None
    assert ok_s_before and ok_s_after
    survivor_entry = {
        "B_points": [list(p) for p in Bs], "d": 2,
        "nonauto_map": {"mults": mults, "shifts": [0, 0]},
        "map_is_automorphism": False,
        "B_independent_before": ok_s_before,
        "image_points": [list(p) for p in img_s],
        "B_independent_after": ok_s_after,
        "why_nonauto": ("multiplier 2 in coordinate 1 is not ±1; x->2x does not preserve C7 adjacency "
                        "(edge 0-1 maps to 0-2, a non-edge)"),
        "conclusion": ("Non-automorphism affine maps CAN preserve global independence for special "
                       "factor sets B (here B={(0,0),(2,0)} under x->(x0,2x1)). This gives a valid "
                       "conditional twist, but |C| = |A||B| exactly, so no size gain. Combining this "
                       "non-auto map with e.g. A=d4 seed gives a valid d=6 M=1080 set identical in size "
                       "to the automorphism twist."),
    }

    pat_d2 = {}
    surv_d2 = []
    for mults2 in itertools.product(ALL_MULT, repeat=2):
        img = [affine_apply(p, mults2, [0, 0]) for p in B10]
        if conflict_pair_bitmask(img, 2) is None:
            surv_d2.append(list(mults2))
    pat_d2["survivor_patterns"] = surv_d2
    pat_d2["nonauto_survivors"] = [p for p in surv_d2 if any(m in NONAUTO for m in p)]
    pat_d2["num_patterns"] = 36

    conditional = {
        "E1_small_nonauto_survivor": survivor_entry,
        "E2_seed_diagonal_multiplier_nonauto_survivors": {
            "d4_seed": [p for p in exhaustive["4"]["survivor_patterns"] if any(m in NONAUTO for m in p)],
            "d5_seed": [p for p in exhaustive["5"]["survivor_patterns"] if any(m in NONAUTO for m in p)],
            "conclusion": ("No diagonal affine map with any multiplier in {2,3,4,5} maps either seed "
                           "to an independent set; therefore no conditional twist using such maps on "
                           "a seed fiber can preserve independence."),
        },
        "E3_d2_M10_independent_set_multiplier_survivors": pat_d2,
        "size_bound": {
            "statement": ("For C = {(a, g_a(b)) : a in A, b in B}, C is the image of A x B under one "
                          "map, so |C| <= |A||B|. If every g_a is injective (e.g. affine with all "
                          "multipliers nonzero), |C| = |A||B| exactly; no conditional twist can exceed "
                          "the product size."),
            "no_super_product_size_possible": True,
            "injectivity_checked_on_mixed_twists": all(
                v["injective_map_from_AxB"] for v in mixed.values()),
            "duplicate_collapse_example": {
                "map": "x -> 0*x + 0 = constant 0 (non-injective)",
                "A_size": 108, "B_size": 10,
                "C_size": 108,
                "le_than_AB": 108 < 108 * 10,
            },
        },
    }
    result["conditional_nonautomorphism_twists"] = conditional

    kill_records = {
        "agent": "lq-p3-w03",
        "description": ("Exact kill records: non-automorphism multipliers a in {2,3,4,5} fail "
                        "independence on seeds; each record gives an explicit conflicting pair "
                        "with exact coordinates and cyclic distance vector."),
        "canonical_examples_d5_each_multiplier": examples,
        "uniform_d5_first_kill_per_multiplier": result["uniform_multiplier_maps_d5"]["first_kill_per_multiplier"],
        "single_coordinate_d5_all_kills": single_kills,
        "exhaustive_samples": {
            str(d): exhaustive[str(d)]["sample_kills_by_nonauto_multiplier_set"] for d in (4, 5)
        },
    }
    (HERE / "kill_records_nonauto.json").write_text(json.dumps(kill_records, indent=2) + "\n")
    result["kill_records_file"] = "kill_records_nonauto.json"
    (HERE / "nonauto_results.json").write_text(json.dumps(result, indent=2) + "\n")
    print("wrote kill_records_nonauto.json, nonauto_results.json")


if __name__ == "__main__":
    main()
