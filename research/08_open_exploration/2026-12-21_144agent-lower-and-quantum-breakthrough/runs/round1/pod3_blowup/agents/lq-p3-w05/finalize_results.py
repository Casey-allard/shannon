#!/usr/bin/env python3
"""Assemble results.json from the on-disk exact stage outputs."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bmrst_core as C  # noqa: E402


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load(name, default=None):
    p = HERE / name
    if not p.exists():
        return default
    with open(p) as f:
        return json.load(f)


partial = load("results_partial.json")
verification = load("verification.json")
coset_d6 = load("coset_union_d6_meta.json")
coset_d5 = load("coset_union_d5_exact.json")
lift_meta = load("lift_meta.json")
quotient_stats = load("quotient_stats.json")
seed_check = load("seed_check.json")

# Witness table with hashes
witnesses = []
for w in partial["stage2"]["witnesses"]:
    witnesses.append(w)
for cg in partial["stage2"]["compact_generators"]:
    witnesses.append(cg)
witnesses.append({
    "path": coset_d6["witness_path"],
    "witness_id": "lq-p3-w05-coset-union-d6-M1029-v1",
    "sha256": coset_d6["sha256"],
    "d": 6, "M": 1029, "kind": "discrete_z7",
    "representation": "explicit_points",
    "beats_baseline": coset_d6["beats_baseline"],
    "bytes": (HERE / coset_d6["witness_path"]).stat().st_size,
})

codes = partial["stage1"]["codes"]
best = max(codes, key=lambda r: float(r["root_decimal"]))
best_rate = {
    "d": best["d"], "k": best["k"], "M": best["M"],
    "root_decimal": best["root_decimal"],
    "beats_baseline": best["beats_baseline"],
    "exact_baseline_cmp": best["exact_baseline_cmp"],
    "note": "maximal linear-subgroup rate over D=4..12; attained at D=5 (BMRST 343=7^3) "
            "and D=10 (7^6=117649 = K5 x K5)",
}

# exact threshold table for context
thresholds = {5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093,
              11: 440246, 12: 1434689}

coset_unions = {
    "definition": "U_C = union_{c in C} (c+H), H<=Z_7^D independent dim k; U_C independent iff "
                  "C is independent in quotient Cayley graph on F_7^{D-k} with connection set "
                  "S = pi(B_D)\\{0}, B_D={0,1,6}^D, pi: F_7^D -> F_7^D/H the canonical quotient map.",
    "D5_k2_prefix_H": {
        "H": coset_d5["H"], "n_quotient": coset_d5["n"], "deg": coset_d5["deg"],
        "exact_alpha_quotient": coset_d5["exact_alpha_quotient"],
        "exact_alpha_method": "exhaustive bitset branch-and-bound max independent set",
        "union_M": coset_d5["union_M"], "beats_baseline": coset_d5["beats_baseline"],
        "note": "alpha=7, recovers BMRST K5 exactly (no growth beyond 7^3).",
    },
    "D6_k3_H_K5x0": {
        "H_generator": coset_d6["H_generator"],
        "quotient_vectors_C": coset_d6["C_quotient_vectors"],
        "bestC": coset_d6["bestC"], "M": coset_d6["M"], "root": coset_d6["root"],
        "beats_baseline": coset_d6["beats_baseline"],
        "witness": coset_d6["witness_path"], "sha256": coset_d6["sha256"],
        "optimality": "floor(vartheta^6 / 7^3)=floor(1333/343)=3, so |C|<=3; achieved |C|=3, M=1029 exact max for this H",
        "comparison": "M=1029 > 7^3=343 but < certified threshold 1198 in d=6; root 3.17738 < 3.25884075",
    },
    "D5_D10_k1_etc": "heuristic (time-budgeted) search on n=2401 quotients did not complete an improving set; no coset-union candidate exceeding the certified baseline was found. All quotient_stats recorded.",
    "quotient_stats_canonical_prefix_H": quotient_stats,
}

products = {
    "operation": "Cartesian product (C7^{⊠d1}) x (C7^{⊠d2}) = C7^{⊠(d1+d2)}: independent set I x J size |I||J|",
    "factor_a": "BMRST K5 subgroup, d=5, M=343 (exact verified)",
    "factor_b_seeds_verified_bitmask": seed_check,
    "lifts": lift_meta["products"],
    "note": "Every product root is the weighted geometric mean of factor roots; factor_a root 3.2141 < baseline 3.25884075, so no product with a seed can beat baseline.",
}

substitution = {
    "operation": "coset-substitution lift: replace each coordinate of an independent set A in Z_7^e by "
                 "a full fiber of the BMRST coordinate-projection phi: K5 -> Z_7 (fiber size 7^{k-1}=49). "
                 "The lift is a subset of K5^e, which is independent by the block lemma, so it is independent.",
    "lifts": lift_meta["substitution_lifts"],
    "note": "Rate (|A|^{1/e} * 49)^{1/5} <= (vartheta(C7)*49)^{1/5} = 2.768 < 3.2141 (BMRST); "
            "substitution loses a factor of 7 per base dimension and is strictly worse than the plain product/BMRST code.",
}

kill_record = {
    "claim": "No independent F_7-linear subgroup code and no searched coset union in D=4..12 beats the "
             "certified baseline Theta(C7) >= 3.2588407547461085.",
    "max_linear_subgroup_rate_achieved": best_rate,
    "max_linear_root_exact": "343^{1/5} = 3.214095849716... (D=5; also D=10, 7^{6/10})",
    "exact_inequality_max_vs_baseline": "343 * 10^{80} < 32588407547461085^5 (exact integer comparison; "
                                        "baseline^5 is between 367 and 368, while 343 < 367)",
    "why_nothing_can_beat": "For every D=4..12 the achieved k equals floor(log_7(vartheta(C7)^D)), which is "
                            "the exact maximum possible dimension by alpha <= vartheta; so the best linear "
                            "subgroup rate over the whole range is exactly 7^{3/5}=3.2140958497, below baseline. "
                            "Coset unions: only D=6 H=K5x0 improved 7^k (343 -> 1029, alpha=3 exact optimal for "
                            "that H), still below the d=6 threshold 1198 (root 3.17738). No searched coset union "
                            "reached any baseline threshold.",
    "thresholds": thresholds,
    "seed_check": seed_check,
    "status": "killed (family-level): linear subgroups and explored coset unions do not beat baseline.",
}

results = {
    "agent": "lq-p3-w05",
    "pod": "pod3_blowup",
    "status": "computer-assisted (exact arithmetic)",
    "task": "BMRST subgroup / linear-code / coset-union blow-up",
    "timeline_tree": "tree-cf3b9aaf4be9b9c1",
    "shared_task": "task-24",
    "baseline": {"exact_fraction": "32588407547461085 / 10^16",
                 "decimal": "3.2588407547461085"},
    "vartheta_C7_decimal": "3.3176672073940954",
    "base_blocks": partial["stage1"]["base_blocks"],
    "bmrst_D5_K5": partial["stage1"]["base_blocks"]["K5"],
    "linear_subgroup_codes": codes,
    "linear_subgroup_upper_bound": partial["stage1"]["k_upper_bound"],
    "best_linear_rate": best_rate,
    "coset_unions": coset_unions,
    "products": products,
    "coset_substitution_lifts": substitution,
    "kill_record": kill_record,
    "witnesses": witnesses,
    "verification": {
        "all_pass": verification.get("all_pass") if verification else None,
        "elapsed_seconds": verification.get("elapsed_seconds") if verification else None,
        "file": "verification.json",
    },
    "scripts": ["bmrst_core.py", "run_search.py", "finalize_results.py", "verify_witnesses.py"],
    "artifacts": ["results.json", "verification.json", "quotient_stats.json",
                  "coset_union_d6_meta.json", "coset_union_d5_exact.json",
                  "lift_meta.json", "seed_check.json", "generators/"],
}

with open(HERE / "results.json", "w", encoding="utf-8") as f:
    json.dump(results, f, indent=1, sort_keys=True)
    f.write("\n")
print("wrote results.json; all_pass=", results["verification"]["all_pass"])
print("best:", best_rate)
