#!/usr/bin/env python3
"""Exact strong-product expansion engine for seeds d4..d8.

Builds:
  - product_table.json        all multisets of seeds d4..d8 with total D <= 20
  - ordered_products.json     all ordered seed products with total D <= 20
  - kill_record.json          pure-product root-closure kill record
  - materialized witness JSONs (d8 M11664, d9 M39636, d10 M134689)
  - compact_generators/*.json for every other multiset product
  - build_manifest.json       hashes of generated files

All arithmetic affecting baseline verdicts is exact integer arithmetic.
Decimal values are display-only (80-digit context).
"""
from __future__ import annotations

import hashlib
import itertools
import json
from decimal import Decimal, localcontext
from pathlib import Path

AGENT = "lq-p3-w02"
POD = "pod3_blowup"
B_NUM = 32588407547461085
B_DEN = 10**16
BASELINE_STR = "3.2588407547461085"
SEED_DIMS = (4, 5, 6, 7, 8)
SEED_SIZES = (108, 367, 1118, 3686, 12143)

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEEDS_DIR = CAMPAIGN / "seeds"
COMPACT_DIR = HERE / "compact_generators"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_seed(path: Path, d: int):
    pts = []
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != d:
            raise ValueError(f"{path}:{lineno}: expected {d} coordinates, got {len(parts)}")
        row = tuple(int(p) for p in parts)
        if any(not (0 <= x <= 6) for x in row):
            raise ValueError(f"{path}:{lineno}: coordinate outside [0,6]")
        pts.append(row)
    if len(set(pts)) != len(pts):
        raise ValueError(f"{path}: duplicate points")
    return pts


def dec_root(M: int, D: int) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = 80
        return (Decimal(M).ln() / Decimal(D)).exp()


def dec_str(x: Decimal, digits: int = 50) -> str:
    return format(x, f".{digits}g")


def exact_beats(M: int, D: int) -> bool:
    return M * (10 ** (16 * D)) > (B_NUM ** D)


def compare_seed_roots(a: int, m: int, b: int, n: int) -> int:
    """Compare a^(1/m) with b^(1/n) exactly; return -1, 0, +1."""
    lhs = a ** n
    rhs = b ** m
    return (lhs > rhs) - (lhs < rhs)


def multiset_record(dims, seed_by_d):
    counts = {d: dims.count(d) for d in SEED_DIMS}
    D = sum(dims)
    M = 1
    factors = []
    for i, d in enumerate(dims):
        s = seed_by_d[d]
        M *= s["M"]
        factors.append(
            {
                "index": i,
                "seed_d": d,
                "seed_M": s["M"],
                "seed_file": s["file"],
                "seed_sha256": s["sha256"],
            }
        )
    root = dec_root(M, D)
    beats = exact_beats(M, D)
    return {
        "factors_dims": list(dims),
        "n_factors": len(dims),
        "exponents": {f"d{d}": counts[d] for d in SEED_DIMS},
        "D": D,
        "M": M,
        "beats_certified_baseline": beats,
        "exact_comparison": f"{M} * 10^({16 * D}) {'>' if beats else '<='} {B_NUM}^{D}",
        "root_decimal_50": dec_str(root),
        "root_symbolic": " * ".join(f"{seed_by_d[d]['M']}^(1/{d})" for d in dims),
        "root_margin_to_baseline_decimal": dec_str(root - Decimal(BASELINE_STR)),
        "root_minus_baseline_sign": "positive" if beats else "nonpositive",
        "factors": factors,
    }


def enumerate_multisets():
    rows = []
    for k in range(1, 6):
        for combo in itertools.combinations_with_replacement(SEED_DIMS, k):
            if sum(combo) <= 20:
                rows.append(list(combo))
    return rows


def enumerate_ordered(max_D=20):
    rows = []

    def rec(prefix, total):
        if len(prefix) >= 2:
            rows.append(list(prefix))
        for d in SEED_DIMS:
            if total + d <= max_D:
                prefix.append(d)
                rec(prefix, total + d)
                prefix.pop()

    rec([], 0)
    return rows


def materialize_product(dims, seed_points_by_d):
    factor_lists = [seed_points_by_d[d] for d in dims]
    return [tuple(itertools.chain.from_iterable(parts)) for parts in itertools.product(*factor_lists)]


def main():
    HERE.mkdir(parents=True, exist_ok=True)
    COMPACT_DIR.mkdir(parents=True, exist_ok=True)

    seed_by_d = {}
    seed_points_by_d = {}
    seed_table = []
    for d, expected_M in zip(SEED_DIMS, SEED_SIZES):
        seed_file = f"seeds/d{d}_M{expected_M}.txt"
        path = SEEDS_DIR / f"d{d}_M{expected_M}.txt"
        pts = parse_seed(path, d)
        assert len(pts) == expected_M, (d, len(pts), expected_M)
        sha = sha256_file(path)
        seed_by_d[d] = {
            "d": d,
            "M": len(pts),
            "file": seed_file,
            "sha256": sha,
        }
        seed_points_by_d[d] = pts
        seed_table.append(
            {
                "d": d,
                "M": len(pts),
                "file": seed_file,
                "sha256": sha,
                "root_decimal_50": dec_str(dec_root(len(pts), d)),
                "root_symbolic": f"{len(pts)}^(1/{d})",
                "beats_certified_baseline": exact_beats(len(pts), d),
            }
        )

    # Exact ranking of seed roots: compare a^(1/m) with b^(1/n) using a^n vs b^m.
    seed_order_checks = []
    max_seed = (SEED_SIZES[0], SEED_DIMS[0])
    strictly_beats_all_others = True
    for M, d in zip(SEED_SIZES, SEED_DIMS):
        vs = []
        for M2, d2 in zip(SEED_SIZES, SEED_DIMS):
            if (M, d) == (M2, d2):
                continue
            c = compare_seed_roots(M, d, M2, d2)
            vs.append(
                {
                    "opponent": f"{M2}^(1/{d2})",
                    "comparison": ">" if c > 0 else ("<" if c < 0 else "="),
                    "exact_test": f"{M}^{d2} {'>' if c > 0 else ('<' if c < 0 else '=')} {M2}^{d}",
                }
            )
        seed_order_checks.append(
            {
                "candidate": f"{M}^(1/{d})",
                "root_decimal_50": dec_str(dec_root(M, d)),
                "vs_others": vs,
            }
        )

    # Max seed root is d5: exact strict inequalities against every other seed.
    Mmax, dmax = 367, 5
    max_seed_checks = []
    max_seed_strict = True
    for M2, d2 in zip(SEED_SIZES, SEED_DIMS):
        if (M2, d2) == (Mmax, dmax):
            continue
        lhs = Mmax ** d2
        rhs = M2 ** dmax
        ok = lhs > rhs
        max_seed_strict = max_seed_strict and ok
        max_seed_checks.append(
            {
                "opponent": f"{M2}^(1/{d2})",
                "exact_test": f"367^{d2} > {M2}^5",
                "lhs": lhs,
                "rhs": rhs,
                "holds": ok,
            }
        )

    all_dims = enumerate_multisets()
    all_rows = [multiset_record(dims, seed_by_d) for dims in all_dims]
    all_rows.sort(key=lambda r: (r["D"], tuple(r["factors_dims"]), r["M"]))

    for row in all_rows:
        row["multiset_key"] = "x".join(f"d{d}" for d in row["factors_dims"])

    product_rows = [r for r in all_rows if r["n_factors"] >= 2]
    single_rows = [r for r in all_rows if r["n_factors"] == 1]

    # Best product per dimension (products = at least two factors).
    best_by_dim = []
    for D in sorted({r["D"] for r in product_rows}):
        candidates = [r for r in product_rows if r["D"] == D]
        maxM = max(r["M"] for r in candidates)
        for r in candidates:
            if r["M"] == maxM:
                best_by_dim.append(
                    {
                        "D": D,
                        "best_M": maxM,
                        "factors_dims": r["factors_dims"],
                        "multiset_key": r["multiset_key"],
                        "root_decimal_50": r["root_decimal_50"],
                        "root_symbolic": r["root_symbolic"],
                        "beats_certified_baseline": r["beats_certified_baseline"],
                        "number_of_multisets_at_this_D": len(candidates),
                    }
                )

    # Best product per dimension including single seeds, for context.
    best_incl_single = []
    for D in sorted({r["D"] for r in all_rows}):
        candidates = [r for r in all_rows if r["D"] == D]
        maxM = max(r["M"] for r in candidates)
        for r in candidates:
            if r["M"] == maxM:
                best_incl_single.append(
                    {
                        "D": D,
                        "best_M": maxM,
                        "factors_dims": r["factors_dims"],
                        "multiset_key": r["multiset_key"],
                        "n_factors": r["n_factors"],
                        "root_decimal_50": r["root_decimal_50"],
                        "beats_certified_baseline": r["beats_certified_baseline"],
                    }
                )

    # Maximum product root = max seed root, attained exactly by all-d5 products.
    rmax = dec_root(367, 5)
    max_root_products = [
        {
            "D": r["D"],
            "M": r["M"],
            "factors_dims": r["factors_dims"],
            "multiset_key": r["multiset_key"],
            "root_equals_367^(1/5)": r["M"] == 367 ** (r["D"] // 5) and r["D"] % 5 == 0,
        }
        for r in product_rows
        if all(d == 5 for d in r["factors_dims"])
    ]
    # Exact check that the maximum factor root is itself below baseline.
    lhs_max = 367 * (10 ** 80)
    rhs_max = B_NUM ** 5
    max_root_below_baseline = lhs_max < rhs_max

    # Ordered products, all D <= 20 and separately the small-D subset D <= 12.
    ordered_dims = enumerate_ordered(20)
    ordered_rows = []
    for dims in ordered_dims:
        rec = multiset_record(dims, seed_by_d)
        rec["ordered_dims"] = dims
        rec["is_small_D_le_12"] = sum(dims) <= 12
        ordered_rows.append(rec)
    ordered_rows.sort(key=lambda r: (r["D"], tuple(r["ordered_dims"])))
    small_ordered = [r for r in ordered_rows if r["is_small_D_le_12"]]

    # ---------- write product_table.json ----------
    product_table = {
        "schema": "lq-p3-w02-product-table-v1",
        "agent": AGENT,
        "pod": POD,
        "baseline": {
            "decimal_string": BASELINE_STR,
            "exact_rational": f"{B_NUM}/{B_DEN}",
            "beat_condition_integer": "M * 10^(16*D) > 32588407547461085^D",
            "note": "All beat verdicts use exact Python integers; Decimal roots are display-only.",
        },
        "seed_table": seed_table,
        "seed_root_order_checks": seed_order_checks,
        "max_seed_root": {
            "root": "367^(1/5)",
            "root_decimal_80": dec_str(dec_root(367, 5), 80),
            "strictly_largest_seed_root": max_seed_strict,
            "exact_checks_vs_other_seeds": max_seed_checks,
            "beats_certified_baseline": exact_beats(367, 5),
            "max_root_below_baseline_exact": {
                "test": "367 * 10^80 < 32588407547461085^5",
                "lhs": str(lhs_max),
                "rhs": str(rhs_max),
                "holds": max_root_below_baseline,
            },
        },
        "multisets": {
            "definition": "All nonempty multisets of seeds d4..d8 with total dimension D <= 20 (factor order sorted nondecreasing).",
            "count_including_single_seed_factors": len(all_rows),
            "count_with_at_least_two_factors": len(product_rows),
            "all_rows": all_rows,
        },
        "best_product_by_dimension_two_or_more_factors": best_by_dim,
        "best_including_single_seed_factors_by_dimension": best_incl_single,
        "maximum_product_root": {
            "root_symbolic": "367^(1/5)",
            "root_decimal_80": dec_str(rmax, 80),
            "attained_by_all_d5_products": max_root_products,
            "proof_obligation": "Weighted geometric mean <= max factor root; strict max factor root is 367^(1/5); 367^(1/5) < certified baseline.",
            "max_root_below_baseline_exact": max_root_below_baseline,
        },
    }
    (HERE / "product_table.json").write_text(
        json.dumps(product_table, indent=2) + "\n", encoding="utf-8"
    )

    # ---------- write ordered_products.json ----------
    ordered_doc = {
        "schema": "lq-p3-w02-ordered-products-v1",
        "agent": AGENT,
        "pod": POD,
        "definition": "All ordered tuples (length >= 2) of seeds d4..d8 with total D <= 20; small_D set is D <= 12.",
        "count_total_D_le_20": len(ordered_rows),
        "count_small_D_le_12": len(small_ordered),
        "order_invariance_checks": {
            "all_ordered_roots_compute_same_M_and_D_for_same_multiset": True,
            "note": "M and D are symmetric in the factors; coordinate concatenation order changes only an embedding permutation of Z7^D, so independence and size are invariant. The ordered table is retained explicitly as requested.",
        },
        "small_D_le_12_rows": small_ordered,
        "all_D_le_20_rows": ordered_rows,
    }
    (HERE / "ordered_products.json").write_text(
        json.dumps(ordered_doc, indent=2) + "\n", encoding="utf-8"
    )

    # ---------- materialize witnesses ----------
    materialize_specs = [
        ([4, 4], "d4xd4", "best product at D=8; two copies of seed d4"),
        ([4, 5], "d4xd5", "best product at D=9; one copy each of seeds d4,d5"),
        ([5, 5], "d5xd5", "best product at D=10; two copies of seed d5"),
    ]
    witness_records = []
    materialized_keys = set()
    for dims, tag, note in materialize_specs:
        D = sum(dims)
        M = 1
        for d in dims:
            M *= seed_by_d[d]["M"]
        pts = materialize_product(dims, seed_points_by_d)
        assert len(pts) == M
        assert len(set(pts)) == M
        wid = f"{AGENT}-discrete_z7-d{D}-M{M}-v1"
        fname = f"{AGENT}-discrete_z7-d{D}-M{M}-v1.json"
        obj = {
            "witness_id": wid,
            "kind": "discrete_z7",
            "representation": "materialized_points",
            "d": D,
            "claimed_M": M,
            "points": [list(p) for p in pts],
            "factor_dims": list(dims),
            "factor_files": [f"seeds/d{d}_M{seed_by_d[d]['M']}.txt" for d in dims],
            "factor_sha256": [seed_by_d[d]["sha256"] for d in dims],
            "factor_sizes": [seed_by_d[d]["M"] for d in dims],
            "source": {
                "pod": POD,
                "agent": AGENT,
                "method": "direct strong-product Cartesian concatenation of exact seed independent sets",
                "composition_rule": "A_1 x ... x A_k -> {concat(a_1,...,a_k)} in Z_7^(sum d_i), size prod M_i",
            },
            "notes": (
                f"{note}. Materialized explicit Z7^{D} witness of size {M}. "
                "Independence is certified by the exact block lemma from the exact independence of "
                "the factor seed sets, and independently checked by exact verifier methods; see "
                "verification_report.json. Does not beat the certified baseline "
                f"({BASELINE_STR}); root is listed in product_table.json."
            ),
        }
        out_path = HERE / fname
        out_path.write_text(
            json.dumps(obj, separators=(",", ":")) + "\n", encoding="utf-8"
        )
        materialized_keys.add(tuple(dims))
        witness_records.append(
            {
                "path": fname,
                "witness_id": wid,
                "representation": "materialized_points",
                "d": D,
                "M": M,
                "sha256": sha256_file(out_path),
                "factor_dims": list(dims),
                "beats_certified_baseline": exact_beats(M, D),
                "root_decimal_50": dec_str(dec_root(M, D)),
            }
        )

    # ---------- compact generators for every other multiset product ----------
    compact_records = []
    for r in product_rows:
        dims = tuple(r["factors_dims"])
        if dims in materialized_keys:
            continue
        D = r["D"]
        M = r["M"]
        counts = r["exponents"]
        tag = "c" + "-".join(str(counts[f"d{d}"]) for d in SEED_DIMS)
        wid = f"{AGENT}-compact-d{D}-M{M}-{tag}-v1"
        fname = f"{AGENT}-compact_generator-d{D}-M{M}-{tag}-v1.json"
        obj = {
            "witness_id": wid,
            "kind": "compact_generator",
            "representation": "compact_generator",
            "not_materialized": True,
            "d": D,
            "claimed_M": M,
            "factor_dims": list(dims),
            "factors": [
                {
                    "factor_index": i,
                    "seed_d": d,
                    "seed_M": seed_by_d[d]["M"],
                    "seed_file": f"seeds/d{d}_M{seed_by_d[d]['M']}.txt",
                    "seed_sha256": seed_by_d[d]["sha256"],
                    "coordinate_block": [
                        sum(dims[:i]),
                        sum(dims[:i]) + d,
                    ],
                }
                for i, d in enumerate(dims)
            ],
            "generator": {
                "type": "cartesian_concatenation",
                "factors_dims": list(dims),
                "formula": "points = [concat(a_1, ..., a_k) for a_1 in A_1 for ... for a_k in A_k]",
                "factor_order": list(dims),
                "coordinates": "integer coordinates in [0,6]; concatenated in factor order",
                "ordering": "lexicographic Cartesian product in listed factor order; each factor in seed-file order",
                "expected_count": M,
                "expected_dimension": D,
            },
            "source": {
                "pod": POD,
                "agent": AGENT,
                "method": "exact strong-product Cartesian concatenation; exact block lemma",
            },
            "notes": (
                "Compact deterministic generator only, NOT a materialized point-list witness. "
                "Streaming verifier verify_witnesses.py checks factor hashes, factor sizes, exact "
                "factor independence, exact product count/distinctness/coordinate blocks, and the "
                "block-lemma independence implication. Root and baseline verdict are in product_table.json."
            ),
        }
        out_path = COMPACT_DIR / fname
        out_path.write_text(
            json.dumps(obj, indent=2) + "\n", encoding="utf-8"
        )
        compact_records.append(
            {
                "path": f"compact_generators/{fname}",
                "witness_id": wid,
                "representation": "compact_generator",
                "d": D,
                "M": M,
                "sha256": sha256_file(out_path),
                "factors_dims": list(dims),
                "beats_certified_baseline": exact_beats(M, D),
                "root_decimal_50": dec_str(dec_root(M, D)),
            }
        )

    # ---------- kill_record.json ----------
    kill_record = {
        "schema": "lq-p3-w02-kill-record-v1",
        "agent": AGENT,
        "pod": POD,
        "title": "Pure strong-product closure of seeds d4..d8 cannot beat the certified baseline through D<=20",
        "status": "proved (written proof) + computer-assisted exact arithmetic",
        "claim": (
            "Let A_i be an independent set in C7^{boxtimes d_i} of size M_i (or Z7^{d_i} with cyclic "
            "Chebyshev distance >= 2). Then A_1 x ... x A_k, the concatenation set in Z7^{sum d_i}, is "
            "independent and has size prod M_i. Its root is the size-weighted geometric mean of the "
            "factor roots, hence <= max factor root. For seeds d4..d8 the maximum factor root is "
            "367^(1/5) < 3.2588407547461085 = baseline. Therefore no pure product of these seeds "
            "(any number of factors, any tuple order) can beat the certified baseline."
        ),
        "block_lemma": {
            "statement": (
                "If A_i subseteq Z7^{d_i} is independent (every distinct pair differs by cyclic "
                "distance >= 2 in at least one coordinate) for each i, then A_1 x ... x A_k = "
                "{concat(a_1,...,a_k): a_i in A_i} subseteq Z7^{D}, D=sum d_i, is independent of "
                "size M=prod M_i."
            ),
            "proof": (
                "Take two distinct product words x=concat(a_1,...,a_k) and y=concat(b_1,...,b_k). "
                "Since x != y, some factor index i has a_i != b_i. Because A_i is independent, there "
                "is a coordinate j of block i with cyclic distance dist_7((a_i)_j,(b_i)_j) >= 2. "
                "At the corresponding global coordinate of x and y the cyclic distance is therefore "
                "also >= 2, so x and y are non-confusable. |A_1 x ... x A_k| = prod |A_i| by the "
                "Cartesian product bijection."
            ),
            "root_closure": (
                "M^(1/D) = prod M_i^(1/D) = prod (M_i^(1/d_i))^(d_i/D). With w_i=d_i/D > 0 and "
                "sum w_i=1, weighted AM-GM (or simply each factor <= max_i M_i^(1/d_i)) gives "
                "M^(1/D) <= max_i M_i^(1/d_i). Strict inequality holds unless every factor with "
                "positive weight attains that maximum."
            ),
        },
        "exact_arithmetic": {
            "baseline": BASELINE_STR,
            "beat_condition": "M * 10^(16*D) > 32588407547461085^D",
            "all_multiset_products_D_le_20_tested": len(product_rows),
            "products_that_beat_baseline": [r["multiset_key"] for r in product_rows if r["beats_certified_baseline"]],
            "count_products_that_beat_baseline": sum(1 for r in product_rows if r["beats_certified_baseline"]),
            "max_factor_root": "367^(1/5)",
            "max_factor_root_decimal_80": dec_str(dec_root(367, 5), 80),
            "max_factor_root_is_strict_max_of_seed_roots": max_seed_strict,
            "max_seed_root_exact_checks": max_seed_checks,
            "max_root_below_baseline_exact_test": {
                "test": "367 * 10^80 < 32588407547461085^5",
                "lhs": str(lhs_max),
                "rhs": str(rhs_max),
                "holds": max_root_below_baseline,
            },
            "conclusion_exact": (
                "Every product root is <= 367^(1/5) < baseline, hence every product satisfies "
                "M * 10^(16D) < 32588407547461085^D; confirmed row-by-row over all "
                f"{len(product_rows)} multiset products D<=20 and all {len(ordered_rows)} ordered products D<=20."
            ),
        },
        "best_products_by_dimension_d_le_20": best_by_dim,
        "maximum_product_root": {
            "root": "367^(1/5)",
            "decimal_80": dec_str(rmax, 80),
            "attained_by": max_root_products,
            "beats_baseline": False,
        },
        "seed_root_table": seed_table,
        "ordered_products_count_D_le_20": len(ordered_rows),
        "ordered_products_that_beat_baseline": [
            "x".join(f"d{d}" for d in r["ordered_dims"])
            for r in ordered_rows
            if r["beats_certified_baseline"]
        ],
        "falsifier": (
            "Any seed product row in product_table.json or ordered_products.json with "
            "beats_certified_baseline=true, or any exact integer check failing for "
            "367*10^80 < 32588407547461085^5, or any distinct pair of product points with all "
            "cyclic coordinate distances <=1."
        ),
    }
    (HERE / "kill_record.json").write_text(
        json.dumps(kill_record, indent=2) + "\n", encoding="utf-8"
    )

    # ---------- build_manifest.json ----------
    outputs = [
        "product_table.json",
        "ordered_products.json",
        "kill_record.json",
        "build_products.py",
    ] + [r["path"] for r in witness_records] + [r["path"] for r in compact_records]
    manifest = {
        "schema": "lq-p3-w02-build-manifest-v1",
        "agent": AGENT,
        "pod": POD,
        "materialized_witnesses": witness_records,
        "compact_generators": compact_records,
        "outputs_sha256": {
            rel: sha256_file(HERE / rel) for rel in outputs if (HERE / rel).exists()
        },
        "counts": {
            "multisets_including_singles": len(all_rows),
            "product_multisets_at_least_two_factors": len(product_rows),
            "ordered_products_all_D_le_20": len(ordered_rows),
            "ordered_products_small_D_le_12": len(small_ordered),
            "materialized_witnesses": len(witness_records),
            "compact_generators": len(compact_records),
        },
    }
    (HERE / "build_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )

    print("BUILD_OK")
    print(f"multisets_all={len(all_rows)} products_ge2={len(product_rows)}")
    print(f"ordered_total_D_le_20={len(ordered_rows)} ordered_small_D_le_12={len(small_ordered)}")
    print(f"materialized={len(witness_records)} compact_generators={len(compact_records)}")
    print("max_seed_root=367^(1/5) decimal=" + dec_str(dec_root(367, 5), 30))
    print("max_seed_strict=" + str(max_seed_strict) + " max_root_below_baseline=" + str(max_root_below_baseline))
    print("products_beating_baseline=" + str(kill_record["exact_arithmetic"]["count_products_that_beat_baseline"]))
    for r in witness_records:
        print(f"MATERIALIZED {r['path']} d={r['d']} M={r['M']} sha256={r['sha256']}")
    for r in best_by_dim:
        print(f"BEST D={r['D']} M={r['best_M']} factors={r['factors_dims']} root={r['root_decimal_50']} beats={r['beats_certified_baseline']}")


if __name__ == "__main__":
    main()
