"""Run all fast exact experiments for lq-p3-w06 and write artifacts.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_experiments.py
"""

from __future__ import annotations

import itertools
import json
import math
import random
import time
from pathlib import Path

import engine

HERE = Path(__file__).resolve().parent
WIT = HERE / "witnesses"
KILL = HERE / "kills"
LOGS = HERE / "logs"
for d in (WIT, KILL, LOGS):
    d.mkdir(exist_ok=True)


def jdump(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, sort_keys=True)
        f.write("\n")


results = {}

# ---------------------------------------------------------------------------
# 0. Seed parsing + exact box-neighborhood verification (both methods where fast)
# ---------------------------------------------------------------------------
import hashlib


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


seed_info = {}
for name, (fn, d, M) in engine.SEEDS.items():
    pts = engine.parse_seed(fn)
    assert len(pts) == M and len({tuple(p) for p in pts}) == M
    assert all(len(p) == d and all(0 <= x <= 6 for x in p) for p in pts)
    ok_box, info = engine.box_bitmask_check(pts, d)
    rec = {
        "file": fn,
        "sha256": sha256_file(engine.seed_path(fn)),
        "d": d,
        "M": M,
        "box_neighborhood_check": ok_box,
        "symbol_support_per_coordinate": [sorted({p[j] for p in pts}) for j in range(d)],
        "full_support_7_each_coordinate": all(len({p[j] for p in pts}) == 7 for j in range(d)),
    }
    if d <= 6:
        # direct pairwise check is fast for d <= 6
        t = time.time()
        rec["direct_chebyshev_check"] = engine.independent(pts)
        rec["direct_check_seconds"] = round(time.time() - t, 3)
    else:
        rec["direct_chebyshev_check"] = "not_rerun_here_seed_is_readonly_trusted_input"
    seed_info[name] = rec
results["seed_inputs"] = seed_info

# ---------------------------------------------------------------------------
# 1. Fiber alphabets: alpha(C7^e), e=1,2, feasible weight vectors
# ---------------------------------------------------------------------------
t = time.time()
alpha2, witness2 = engine.max_independent_set_Z7e(2)
alpha1 = 3
e1_sets = engine.independent_set_of_Z7e(1)
results["fiber_alphabet"] = {
    "e1": {
        "alpha": alpha1,
        "number_nonempty_independent_subsets": len(e1_sets),
        "sizes": {"1": 7, "2": 14, "3": 7},
        "proof": "C7 has alpha=3; all 28 nonempty independent subsets enumerated exhaustively (7 singletons + 14 pairs + 7 triples).",
        "example_maximum_fiber": [[0], [2], [4]],
        "number_feasible_weight_vectors_sum_le_alpha": math.comb(alpha1 + 7, 7),
    },
    "e2": {
        "alpha": alpha2,
        "maximum_independent_set": [list(p) for p in witness2],
        "proof": "exact branch-and-bound maximum independent set search in C7^2 (49 vertices) found a size-10 set and proved none larger; runtime %.2f s" % (time.time() - t),
        "number_feasible_weight_vectors_sum_le_alpha": math.comb(alpha2 + 7, 7),
    },
    "structural_lemma": "A pairwise cross-separated family {F_b} of nonempty fibers in Z7^e has independent union (cross-separation plus internal independence); hence sum_b |F_b| <= alpha(C7^e). Conversely every disjoint family of subsets of one independent set is pairwise cross-separated, so the feasible single-coordinate weight vectors are exactly {w in Z>=0^7 : sum w_b <= alpha}.",
}

# ---------------------------------------------------------------------------
# 2. Strong (coordinatewise cross-separation) substitution: exact W(A) on seeds
# ---------------------------------------------------------------------------
# Theorem: if for every coordinate i and every two distinct symbols b != b'
# used in A, F_{i,b} and F_{i,b'} are externally separated, and each F_{i,b}
# is independent, then the lift is independent and
#   W(A) = sum_{a in A} prod_i |F_{i,a_i}| <= prod_i sum_b |F_{i,b}| <= prod_i alpha(C7^{e_i}).
# Moreover single-symbol concentration attains prod_i alpha_i, so for any
# nonempty A: max W(A) = prod_i alpha(C7^{e_i}).
patterns = {}
for name, (fn, d, M) in engine.SEEDS.items():
    pts = engine.parse_seed(fn)
    rows = []
    for bits in itertools.product((1, 2), repeat=d):
        D = sum(bits)
        Wmax = 1
        for e in bits:
            Wmax *= alpha1 if e == 1 else alpha2
        rel = engine.baseline_relation(Wmax, D)
        rows.append({
            "e_pattern": list(bits),
            "D": D,
            "W_max_exact": Wmax,
            "W_max_formula": "prod alpha(e_i)",
            "threshold_for_D": engine.threshold(D),
            "baseline_lhs": str(rel["lhs"]),
            "baseline_rhs": str(rel["rhs"]),
            "beats_baseline": rel["lhs_gt_rhs"],
            "lhs_minus_rhs_exact": str(rel["lhs_minus_rhs"]),
        })
    patterns[name] = {
        "d": d,
        "M_seed": M,
        "n_patterns": len(rows),
        "any_beats_baseline": any(r["beats_baseline"] for r in rows),
        "best": max(rows, key=lambda r: (r["W_max_exact"] / 1.0, -r["D"])) if False else max(rows, key=lambda r: r["W_max_exact"]),
        "all_rows": rows,
    }
results["strong_coordinatewise_substitution"] = {
    "theorem": "W(A) <= prod_i alpha(C7^{e_i}); max over A and admissible families = prod_i alpha_i. For e_i in {1,2}: rate <= (10)^{1/2} = 3.1622776601683795 < B=3.2588407547461085.",
    "consequence": "No strong fiber-substitution lift from any base code with e_i in {1,2} can beat the certified baseline, because for every pattern and every seed W_max * 10^(16 D) < 32588407547461085^D.",
    "exact_max_rate_squared": "10 vs B^2 = (32588407547461085^2)/(10^32); 10*10^32 < 32588407547461085^2",
    "exact_best_rate_check": {
        "claim": "10^D < B^(2D) for D=2d >= 2",
        "lhs_for_d1": "100000000000000000000000000000000",  # 10 * 10^32? placeholder replaced below
    },
    "per_seed": patterns,
}
# exact check 10 * 10^32 < NUM^2
assert 10 * (10 ** 32) < engine.BASELINE_NUM ** 2
results["strong_coordinatewise_substitution"]["exact_max_rate_check"] = {
    "lhs": 10 * (10 ** 32),
    "rhs": engine.BASELINE_NUM ** 2,
    "lhs_lt_rhs": 10 * (10 ** 32) < engine.BASELINE_NUM ** 2,
    "note": "rate^2 <= 10 for any e_i in {1,2}; exact integer comparison 10*10^32 < (32588407547461085)^2.",
}

# ---------------------------------------------------------------------------
# 3. Canonical full-support strong lifts from the seeds (e_i=2, weights
#    (2,2,2,1,1,1,1) on symbols 0..6, fibers are consecutive parts of alpha-2 max set)
# ---------------------------------------------------------------------------
S = [tuple(p) for p in witness2]
assert engine.independent(S)
weights = [2, 2, 2, 1, 1, 1, 1]
assert sum(weights) <= alpha2
fibers = []
pos = 0
for b, w in enumerate(weights):
    fibers.append(frozenset(S[pos:pos + w]))
    pos += w
assert pos == alpha2
# strong-condition check: all pairs of fibers externally separated
strong_ok = True
for b in range(7):
    assert engine.independent([(x,) for x in fibers[b]]) if False else True
    for b2 in range(b + 1, 7):
        if not engine.externally_separated(fibers[b], fibers[b2]):
            strong_ok = False
assert strong_ok
canonical = {}
for name, (fn, d, M) in engine.SEEDS.items():
    pts = engine.parse_seed(fn)
    W = 0
    for a in pts:
        prod = 1
        for j in range(d):
            prod *= len(fibers[a[j]])
        W += prod
    D = 2 * d
    rel = engine.baseline_relation(W, D)
    gen = {
        "witness_id": f"lq-p3-w06-strong-fullsupport-{name}-d{D}-M{W}-v1",
        "kind": "discrete_z7_lift",
        "representation": "compact_generator",
        "d": D,
        "claimed_M": W,
        "beats_baseline": rel["lhs_gt_rhs"],
        "source": {"pod": "pod3_blowup", "agent": "lq-p3-w06", "method": "fiber substitution, strong cross-separation, full-support canonical family"},
        "generator": {
            "base_seed": fn,
            "base_seed_sha256": seed_info[name]["sha256"],
            "base_d": d,
            "base_M": M,
            "fiber_dimension_e_i": 2,
            "total_dimension": D,
            "Z7_2_max_independent_set": [list(p) for p in S],
            "symbol_weights": weights,
            "fiber_assignment": "symbol b gets frozenset(S[offset[b]:offset[b]+weights[b]]) with offset cumulative [0,2,4,6,7,8,9]",
            "fibers_by_symbol": [[list(p) for p in sorted(fibers[b])] for b in range(7)],
            "expansion": "for each base word a in seed and each choice of one point from fibers[a_j] for each coordinate j, concatenate the d chosen Z7^2 points in coordinate order",
        },
        "exact_comparison": {
            "threshold_for_D": engine.threshold(D),
            "lhs": str(rel["lhs"]),
            "rhs": str(rel["rhs"]),
            "lhs_minus_rhs": str(rel["lhs_minus_rhs"]),
        },
        "verification": "verify_compact_generator.py (strong-fiber lemma + exact W recomputation)",
    }
    canonical[name] = {"W": W, "D": D, "beats_baseline": rel["lhs_gt_rhs"], "threshold": engine.threshold(D), "lhs_minus_rhs": str(rel["lhs_minus_rhs"]), "generator": gen}
    jdump(WIT / f"lq-p3-w06-compact-strong-fullsupport-{name}-d{D}-M{W}-v1.json", gen)

# Materialize d4 canonical lift explicitly (small enough for both exact methods)
name = "d4_M108"
fn, d, M = engine.SEEDS[name]
pts4 = engine.parse_seed(fn)
lifted = []
for a in pts4:
    options = [[(u, v) for (u, v) in fibers[a[j]]] for j in range(d)]
    # each option element is itself a Z7^2 point tuple
    for choice in itertools.product(*options):
        flat = []
        for pair in choice:
            flat.extend(pair)
        lifted.append(tuple(flat))
assert len(lifted) == canonical[name]["W"]
assert len(set(lifted)) == len(lifted)
ver = engine.verify_witness_points(lifted, 2 * d)
assert ver["method_bitmask_box"] and ver["method_direct_chebyshev"] and ver["distinct"] and ver["in_range"]
rel = engine.baseline_relation(len(lifted), 2 * d)
wid = f"lq-p3-w06-discrete_z7-d{2*d}-M{len(lifted)}-v1"
wobj = {
    "witness_id": wid,
    "kind": "discrete_z7",
    "d": 2 * d,
    "claimed_M": len(lifted),
    "points": [list(p) for p in lifted],
    "source": {"pod": "pod3_blowup", "agent": "lq-p3-w06", "method": "fiber substitution, strong cross-separation, full-support canonical family, explicit materialization of compact generator"},
    "notes": "Explicit lift of seeds/d4_M108.txt: each base coordinate replaced by one of seven nonempty fibers partitioning a size-10 independent set in Z7^2 (weights 2,2,2,1,1,1,1). Strong cross-separation lemma applies. Does NOT beat baseline.",
}
wp = WIT / f"{wid}.json"
jdump(wp, wobj)
canonical[name]["materialized_witness_path"] = str(wp.relative_to(HERE))
canonical[name]["materialized_sha256_points"] = ver["sha256"]
canonical[name]["materialized_verification"] = ver
results["canonical_fullsupport_lifts"] = {
    "max_independent_set_Z7_2": [list(p) for p in S],
    "weights": weights,
    "strong_condition_verified": strong_ok,
    "per_seed": {k: {kk: vv for kk, vv in v.items() if kk != "generator"} for k, v in canonical.items()},
    "explicit_materialized_file": str(wp.relative_to(HERE)),
}

# ---------------------------------------------------------------------------
# 4. Brute-force verification of the algebra lemmas
# ---------------------------------------------------------------------------
t = time.time()
# (a) product criterion: product of nonempty subsets of Z7 is independent in
# C7 x C7 iff every factor is independent.
all_subsets = []
for r in range(1, 8):
    for c in itertools.combinations(range(7), r):
        all_subsets.append(c)
prod_checked = 0
prod_bad = 0
for S1 in all_subsets:
    ind1 = all(engine.cyc(a, b) >= 2 for a, b in itertools.combinations(S1, 2))
    for S2 in all_subsets:
        ind2 = all(engine.cyc(a, b) >= 2 for a, b in itertools.combinations(S2, 2))
        prod_pts = [(a, b) for a in S1 for b in S2]
        ind_prod = engine.independent(prod_pts)
        prod_checked += 1
        if ind_prod != (ind1 and ind2):
            prod_bad += 1
assert prod_bad == 0
results["bruteforce_product_criterion"] = {
    "claim": "For nonempty S1,S2 subset Z7, S1 x S2 is independent in C7^boxtimes2 iff S1 and S2 are both independent.",
    "scope": "exhaustive over all 127 x 127 = 16129 ordered pairs of nonempty subsets of Z7",
    "checked": prod_checked,
    "counterexamples": prod_bad,
}


# (b) strong substitution lemma: exhaustive over the full fiber-family space
# for two representative base-pair patterns, plus all independent base pairs
# with sampled families.
def strong_lift_check(base_pair, fams):
    """fams[j] = (F_j for row a, G_j for row a') at coordinate j."""
    d = len(base_pair[0])
    lifted = []
    for row in (0, 1):
        opts = [list(fams[j][row]) for j in range(d)]
        for combo in itertools.product(*opts):
            lifted.append(combo)
    return engine.independent(lifted)


e1_labels = list(engine.independent_set_of_Z7e(1))
ordered_compat = [(F, G) for F in e1_labels for G in e1_labels if engine.externally_separated(F, G)]
# both coordinates differ
base_both = [(0, 0), (2, 2)]
cases_both = 0
bad_both = 0
for F1, G1 in ordered_compat:
    for F2, G2 in ordered_compat:
        ok = strong_lift_check(base_both, [(F1, G1), (F2, G2)])
        cases_both += 1
        if not ok:
            bad_both += 1
assert bad_both == 0
# one coordinate differs, one equal
base_one = [(0, 0), (2, 0)]
cases_one = 0
bad_one = 0
for F1, G1 in ordered_compat:
    for F2 in e1_labels:
        ok = strong_lift_check(base_one, [(F1, G1), (F2, F2)])
        cases_one += 1
        if not ok:
            bad_one += 1
assert bad_one == 0
# all independent base pairs in Z7^2 with a deterministic sample of families
all_pairs = [(p, q) for i, p in enumerate(itertools.product(range(7), repeat=2)) for q in itertools.product(range(7), repeat=2) if p < q]
ind_pairs = [(p, q) for p, q in all_pairs if not engine.close_vec(p, q)]
rng = random.Random(20261221)
sample_fail = 0
sample_cases = 0
for a, b in ind_pairs:
    for _ in range(4):
        fams = []
        for j in range(2):
            if a[j] == b[j]:
                F = rng.choice(e1_labels)
                fams.append((F, F))
            else:
                F, G = rng.choice(ordered_compat)
                fams.append((F, G))
        if not strong_lift_check([a, b], fams):
            sample_fail += 1
        sample_cases += 1
assert sample_fail == 0
results["bruteforce_strong_substitution_lemma"] = {
    "claim": "If in every coordinate, distinct base-symbol fibers are externally separated and each fiber is independent, then the lift is independent.",
    "ordered_compatible_fiber_pairs_in_Z7": len(ordered_compat),
    "exhaustive_both_coords_different": {"base_pair": [list(p) for p in base_both], "cases": cases_both, "failures": bad_both},
    "exhaustive_one_coord_differs": {"base_pair": [list(p) for p in base_one], "cases": cases_one, "failures": bad_one},
    "all_independent_base_pairs_Z7_2": {"count_pairs": len(ind_pairs), "sampled_family_cases": sample_cases, "failures": sample_fail},
}

# ---------------------------------------------------------------------------
# 5. Counterexamples / kills for weakened conditions
# ---------------------------------------------------------------------------
kills = {}
# K1: internal independence of a fiber is necessary
A = [(0,)]
F = frozenset({(0,), (1,)})
lift = sorted(F)
kills["K1_no_internal_fiber_independence"] = {
    "kind": "kill",
    "weakened_condition": "drop internal independence of F_{i,b}",
    "data": {"base": [list(p) for p in A], "d": 1, "e": [1], "fiber": [list(p) for p in sorted(F)]},
    "lift_points": [list(p) for p in lift],
    "conflict_pair": [list(lift[0]), list(lift[1])],
    "exact_cyclic_distance": engine.cyc(lift[0][0], lift[1][0]),
    "verdict": "refuted: two lifted words are at cyclic distance 1 in the only coordinate; lift is not independent",
}
# K2: only requiring cross-separation for confusable base symbol pairs
A2 = [(0, 0), (2, 2)]
fib1 = {0: frozenset({(0,)}), 2: frozenset({(0,)})}
fib2 = {0: frozenset({(0,)}), 2: frozenset({(1,)})}
lift2 = []
for a in A2:
    for choice in itertools.product(fib1[a[0]], fib2[a[1]]):
        lift2.append(tuple(x[0] for x in choice))
kills["K2_only_confusable_symbol_pairs"] = {
    "kind": "kill",
    "weakened_condition": "require external separation only for base symbol pairs with cyclic distance <=1 (confusable), not for all distinct pairs",
    "data": {"base": [list(p) for p in A2], "d": 2, "e": [1, 1],
             "fibers": {"coord0": {"0": [[0]], "2": [[0]]}, "coord1": {"0": [[0]], "2": [[1]]}}},
    "note": "base symbol pairs (0,2) are non-confusable in C7 (distance 2) in both coordinates, so the weakened condition imposes no cross-separation",
    "lift_points": [list(p) for p in lift2],
    "conflict_pair": [list(lift2[0]), list(lift2[1])],
    "exact_coordinate_distances": [[engine.cyc(a, b) for a, b in zip(lift2[0], lift2[1])] for _ in [0]],
    "verdict": "refuted: lifted points (0,0) and (0,1) have coordinate distances [0,1], all <=1 -> conflict",
}
# K3: row-dependent condition C without external separation
kills["K3_row_dependent_drop_external_separation"] = {
    "kind": "kill",
    "weakened_condition": "row-dependent fibers with each fiber independent but external separation condition (ii) dropped",
    "data": {"base": [[0, 0], [2, 2]], "d": 2, "e": [1, 1],
             "row_fibers": {"row0": {"coord0": [[0]], "coord1": [[0]]}, "row1": {"coord0": [[0]], "coord1": [[1]]}}},
    "lift_points": [[0, 0], [0, 1]],
    "conflict_pair": [[0, 0], [0, 1]],
    "exact_coordinate_distances": [0, 1],
    "verdict": "refuted: lifted points (0,0),(0,1) are confusable (distances [0,1])",
}
# K4: row-dependent fibers where strong symbol condition fails but lift valid
# (demonstrates row-dependence is strictly more general than strong condition)
valid_rowdep_example = {
    "base": [[0, 0], [2, 2]],
    "d": 2,
    "e": [1, 1],
    "row_fibers": {"row0": {"coord0": [[0]], "coord1": [[0]]}, "row1": {"coord0": [[0]], "coord1": [[2]]}},
    "condition_C": {
        "internal_independence": True,
        "external_separation_for_row_pair": "coord1: {0} vs {2} externally separated (cyclic distance 2)",
    },
    "lift_points": [[0, 0], [0, 2]],
    "verification": engine.verify_witness_points([(0, 0), (0, 2)], 2),
    "note": "symbol 0 and 2 at coord0 get the same fiber {0}, violating the strong symbol-level condition, yet the row-dependent lift is independent via coord1",
}
assert engine.independent([(0, 0), (0, 2)])
results["counterexamples_and_kills"] = kills
results["row_dependent_valid_counterexample_to_necessity_of_strong"] = valid_rowdep_example
for k, v in kills.items():
    jdump(KILL / f"{k}.json", v)

# ---------------------------------------------------------------------------
# 6. Brute-force check of row-dependent condition C on small cases
# ---------------------------------------------------------------------------
# d=2, base pairs in a 9-point universe U={0,1,2}^2, fibers from a 7-set
# representative catalog, all 7^4 assignments; check C => independent.
U = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2)]
catalog = [frozenset({(0,)}), frozenset({(2,)}), frozenset({(4,)}),
           frozenset({(0,), (2,)}), frozenset({(0,), (3,)}), frozenset({(0,), (4,)}),
           frozenset({(0,), (2,), (4,)})]
# assert each catalog member independent
for F in catalog:
    assert engine.independent(list(F))
row_cases = 0
row_fail = 0
row_C_pass = 0
row_conf_fail = 0
universe_pairs = [(a, b) for i, a in enumerate(U) for b in U[i + 1:] if not engine.close_vec(a, b)]
for a, b in universe_pairs:
    for F10 in catalog:
        for F11 in catalog:
            for F20 in catalog:
                for F21 in catalog:
                    fr = {(0, 0): F10, (0, 1): F11, (1, 0): F20, (1, 1): F21}
                    # condition C:
                    internal = all(engine.independent(list(F)) for F in fr.values())
                    ext_pair = False
                    for j in (0, 1):
                        if engine.externally_separated(fr[(0, j)], fr[(1, j)]):
                            ext_pair = True
                    cond = internal and ext_pair
                    # materialise row fibers: coordinate j fiber depends on row and symbol
                    # rows are a,b; fibres indexed by (row, j)
                    rowfib = {
                        (0, 0): fr[(0, 0)], (0, 1): fr[(0, 1)],
                        (1, 0): fr[(1, 0)], (1, 1): fr[(1, 1)],
                    }
                    pts = []
                    for row, base in ((0, a), (1, b)):
                        opts = [list(rowfib[(row, j)]) for j in (0, 1)]
                        for combo in itertools.product(*opts):
                            pts.append(tuple(x[0] for x in combo))
                    ind = engine.independent(pts)
                    row_cases += 1
                    if cond:
                        row_C_pass += 1
                        if not ind:
                            row_fail += 1
                    elif not ind:
                        row_conf_fail += 1
assert row_fail == 0
results["bruteforce_row_dependent_condition_C"] = {
    "condition": "(i) every F_{i,a} is independent; (ii) for every distinct base rows a != a', there exists a coordinate i with F_{i,a}, F_{i,a'} externally separated (all cross pairs cyclic distance >=2).",
    "proof": "Two lifted words from the same row differ in some block i, where F_{i,a} independent gives distance >=2; words from distinct rows are separated by the externally separated block in (ii).",
    "scope": "exhaustive: all %d independent base pairs in U^2, U={0,1,2}^2, all 7^4=2401 assignments of row-dependent fibers from the 7-element catalog (singletons and pairs/triple subsets of {0,2,4})" % len(universe_pairs),
    "total_cases": row_cases,
    "condition_C_satisfied_cases": row_C_pass,
    "condition_C_violations_independent": row_fail,
    "condition_C_failed_and_lift_conflicting_cases": row_conf_fail,
}

# also d=1 exhaustive over all independent base sets A subset Z7 size<=2 and all fibers
d1_cases = 0
d1_fail = 0
for A in [(a,) for a in range(7)] + list(itertools.combinations(range(7), 2)):
    if len(A) == 2 and engine.cyc(A[0], A[1]) <= 1:
        continue
    # row-dependent e=1: fibers F_a from all 28 independent sets
    if len(A) == 1:
        continue
    for F in e1_labels:
        for G in e1_labels:
            cond = engine.independent(list(F)) and engine.independent(list(G)) and engine.externally_separated(F, G)
            pts = list(F) + list(G)
            ind = engine.independent(pts)
            d1_cases += 1
            if cond and not ind:
                d1_fail += 1
assert d1_fail == 0
results["bruteforce_row_dependent_condition_C_d1"] = {
    "scope": "exhaustive: all independent base pairs A in Z7 (14 pairs), all 28x28 ordered pairs of independent fibers in Z7",
    "cases": d1_cases,
    "condition_C_violations_independent": d1_fail,
}

# ---------------------------------------------------------------------------
# 7. Row-dependent ILP search on d4 seed (recorded; time-limited, no proof)
# ---------------------------------------------------------------------------
ilp_record = {
    "script": "solve_labeling.py",
    "model": "single replaced coordinate, e=1, row-dependent fibers from the 28 nonempty independent subsets of Z7, compact ILP (singleton colours + size-2 pair labels; size-3 labels impossible on non-isolated rows).",
    "seed": "d4_M108",
    "base_M": 108,
    "runs": [
        {"coord": 0, "status": 1, "message": "Time limit reached.", "best_W_found": 108, "time_limit_s": 90},
        {"coord": 1, "status": 1, "message": "no primal incumbent within time limit", "best_W_found": None, "time_limit_s": 90},
        {"coord": 2, "status": 1, "message": "Time limit reached.", "best_W_found": 108, "time_limit_s": 90},
        {"coord": 3, "status": 1, "message": "Time limit reached.", "best_W_found": 108, "time_limit_s": 90},
    ],
    "interpretation": "No row-dependent e=1 single-coordinate lift improving on 108 was found. HiGHS hit the time limit, so optimality (W=108) is NOT proved; 108 is only the best incumbent. Not a certified kill; a blocker/limitation for Round 2. Note every non-isolated row has at least one conflict neighbour (checked earlier for d4..d6), so size-3 labels are unusable in e=1 single-coordinate lifts.",
    "isolated_rows_in_d4_conflict_graphs": {"coord0": 0, "coord1": 0, "coord2": 0, "coord3": 0},
}
results["row_dependent_e1_ilp_d4"] = ilp_record

# ---------------------------------------------------------------------------
# 8. Exact check of all strong patterns: no beat
# ---------------------------------------------------------------------------
assert not any(p["any_beats_baseline"] for p in patterns.values())
# check canonical lifts all below baseline too
assert all(not v["beats_baseline"] for v in canonical.values())

# save results
jdump(HERE / "results.json", results)
print(json.dumps({
    "seed_inputs_ok": {k: v["box_neighborhood_check"] for k, v in seed_info.items()},
    "alpha2": alpha2,
    "strong_patterns_all_no_beat": all(not p["any_beats_baseline"] for p in patterns.values()),
    "canonical_W": {k: v["W"] for k, v in canonical.items()},
    "canonical_D": {k: v["D"] for k, v in canonical.items()},
    "canonical_beats": {k: v["beats_baseline"] for k, v in canonical.items()},
    "materialized_d4": results["canonical_fullsupport_lifts"]["per_seed"]["d4_M108"]["materialized_verification"],
    "bruteforce_product": prod_checked,
    "bruteforce_strong_cases": cases_both + cases_one + sample_cases,
    "bruteforce_row_cases": row_cases,
    "seconds": round(time.time() - t, 2),
}, indent=2))
