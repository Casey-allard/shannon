#!/usr/bin/env python3
"""Build all lq-p3-w18 artifacts: factor witnesses, compact generators,
materialized product witnesses (M <= 200,000) and the best-product table.

Run from the agent directory as:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/build_all.py
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import genlib as G  # noqa: E402

AGENT_DIR = SCRIPT_DIR.parent
CAMPAIGN_DIR = AGENT_DIR.parents[4]
SEEDS_DIR = CAMPAIGN_DIR / "seeds"
GEN_DIR = AGENT_DIR / "generators"
WIT_DIR = AGENT_DIR / "witnesses"

SEED_NAMES = [
    ("d4_M108.txt", 4, 108),
    ("d5_M367.txt", 5, 367),
    ("d6_M1118.txt", 6, 1118),
    ("d7_M3686.txt", 7, 3686),
    ("d8_M12143.txt", 8, 12143),
]
MAX_D = 26
NAMED_PROMPT_COMBO = [1, 1, 1, 1, 2]  # d5^4 + d6: 367^4 * 1118, true d=26


def main() -> int:
    t_start = time.time()
    GEN_DIR.mkdir(parents=True, exist_ok=True)
    WIT_DIR.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # 1. Factor witnesses materialized from read-only seed coordinate files
    # ------------------------------------------------------------------
    seeds = []  # dicts with d, M, path, witness_id, sha256, canonical sha
    for fname, d_expected, m_expected in SEED_NAMES:
        src = SEEDS_DIR / fname
        pts = G.load_seed_points(src)
        d = len(pts[0])
        assert d == d_expected, (fname, d, d_expected)
        assert len(pts) == m_expected, (fname, len(pts), m_expected)
        wid = f"lq-p3-w18-discrete_z7-d{d}-M{len(pts)}-v1"
        obj = {
            "witness_id": wid,
            "kind": "discrete_z7",
            "d": d,
            "claimed_M": len(pts),
            "points": [list(p) for p in pts],
            "source": {
                "pod": G.POD,
                "agent": G.AGENT,
                "method": f"seed coordinates copied unchanged from seeds/{fname}",
            },
            "notes": (
                f"Read-only seed factor {fname} materialized as a WITNESS_FORMAT JSON. "
                f"Source seed file sha256={G.sha256_file(src)}."
            ),
        }
        raw = G.canonical_json_bytes(obj)
        wpath = WIT_DIR / f"{wid}.json"
        wpath.write_bytes(raw)
        seeds.append(
            {
                "seed_file": fname,
                "seed_file_sha256": G.sha256_file(src),
                "d": d,
                "M": len(pts),
                "witness_id": wid,
                "witness_path": str(wpath.relative_to(AGENT_DIR)),
                "witness_sha256": G.sha256_bytes(raw),
                "witness_bytes": len(raw),
                "canonical_points_sha256": G.sha256_bytes(G.encode_points_raw(pts, d)),
            }
        )

    # ------------------------------------------------------------------
    # 2. Best product per dimension (exact integer max-M unbounded knapsack)
    # ------------------------------------------------------------------
    # dp[D] = (max M achievable with seed factors summing to D, sorted tuple
    # of seed indices).  Tie-break: lexicographically smaller sorted index tuple.
    dp: dict[int, tuple[int, tuple[int, ...]]] = {0: (1, ())}
    for D in range(1, MAX_D + 1):
        best = None
        for idx, s in enumerate(seeds):
            sd = s["d"]
            if sd <= D and (D - sd) in dp:
                m0, combo = dp[D - sd]
                cand_m = m0 * s["M"]
                cand_combo = tuple(sorted(combo + (idx,)))
                if best is None or cand_m > best[0] or (
                    cand_m == best[0] and cand_combo < best[1]
                ):
                    best = (cand_m, cand_combo)
        if best is not None:
            dp[D] = best

    best_table = []
    for D in range(1, MAX_D + 1):
        if D not in dp:
            best_table.append({"d": D, "reachable": False, "M": None, "factor_combo": None})
            continue
        M, combo = dp[D]
        best_table.append(
            {
                "d": D,
                "reachable": True,
                "M": M,
                "factor_combo": list(combo),
                "factor_witness_ids": [seeds[i]["witness_id"] for i in combo],
                "factor_dims": [seeds[i]["d"] for i in combo],
                "factor_sizes": [seeds[i]["M"] for i in combo],
                "product_check": "exact integer product of factor sizes",
                "baseline": G.baseline_exact_info(M, D),
            }
        )

    # Cross-check dp products against explicit integer products
    for row in best_table:
        if row["reachable"]:
            p = 1
            for i in row["factor_combo"]:
                p *= seeds[i]["M"]
            assert p == row["M"]
            assert sum(seeds[i]["d"] for i in row["factor_combo"]) == row["d"]

    # ------------------------------------------------------------------
    # 3. All products of seeds with M <= MATERIALIZATION_MAX_POINTS
    # ------------------------------------------------------------------
    # Enumerate nondecreasing multisets of seed factors with r >= 2.
    materialized_combos: list[tuple[int, ...]] = []

    def rec(start: int, combo: list[int], prod: int) -> None:
        if len(combo) >= 2:
            materialized_combos.append(tuple(combo))
        for i in range(start, len(seeds)):
            p2 = prod * seeds[i]["M"]
            if p2 <= G.MATERIALIZATION_MAX_POINTS:
                rec(i, combo + [i], p2)

    rec(0, [], 1)
    materialized_combos.sort(key=lambda c: (sum(seeds[i]["d"] for i in c), c))
    # explicit assertion: no 3-factor product can fit (108^3 = 1,259,712 > 200,000)
    assert min(s["M"] for s in seeds) ** 3 > G.MATERIALIZATION_MAX_POINTS

    materialized_records = []
    generators_records = []
    built_gen_paths: dict[str, Path] = {}

    for combo in materialized_combos:
        d = sum(seeds[i]["d"] for i in combo)
        M = 1
        for i in combo:
            M *= seeds[i]["M"]
        gid = f"lq-p3-w18-gen-d{d}-M{M}-v1"
        wid = f"lq-p3-w18-discrete_z7-d{d}-M{M}-v1"
        factor_paths = [AGENT_DIR / seeds[i]["witness_path"] for i in combo]
        gen = G.make_generator_object(
            factor_paths,
            out_dir=GEN_DIR,
            generator_id=gid,
            notes=(
                f"Strong-product lift of factors {[seeds[i]['witness_id'] for i in combo]} "
                f"(d={d}, M={M}); materialized to WITNESS_FORMAT because "
                f"M={M} <= {G.MATERIALIZATION_MAX_POINTS}."
            ),
        )
        gpath = GEN_DIR / f"{gid}.json"
        ginfo = G.write_generator(gen, gpath)
        built_gen_paths[gid] = gpath
        generators_records.append(
            {
                "generator_id": gid,
                "path": str(gpath.relative_to(AGENT_DIR)),
                "bytes": ginfo["bytes"],
                "sha256": ginfo["sha256"],
                "d": d,
                "M": M,
                "factor_combo": list(combo),
                "factor_witness_ids": [seeds[i]["witness_id"] for i in combo],
                "factor_dims": [seeds[i]["d"] for i in combo],
                "factor_sizes": [seeds[i]["M"] for i in combo],
                "canonical_stream_sha256": gen["canonical_serialization"]["sha256"],
                "canonical_stream_sha256_status": gen["canonical_serialization"]["sha256_status"],
                "sample_digest_sha256": gen["canonical_serialization"]["sample_digest_sha256"],
                "materialized": True,
                "materialized_witness_id": wid,
                "baseline": gen["baseline"],
            }
        )
        # materialize explicit witness via streaming generator
        winfo = G.write_materialized_witness(gpath, WIT_DIR / f"{wid}.json", witness_id=wid)
        assert winfo["d"] == d and winfo["M"] == M
        assert winfo["canonical_stream_sha256"] == gen["canonical_serialization"]["sha256"]
        materialized_records.append(
            {
                "witness_id": wid,
                "path": str((WIT_DIR / f"{wid}.json").relative_to(AGENT_DIR)),
                "bytes": winfo["bytes"],
                "sha256": winfo["sha256"],
                "d": d,
                "M": M,
                "kind": "discrete_z7",
                "representation": "explicit_points_list",
                "canonical_stream_sha256": winfo["canonical_stream_sha256"],
                "generator_id": gid,
                "generator_sha256": ginfo["sha256"],
                "factor_combo": list(combo),
                "factor_witness_ids": [seeds[i]["witness_id"] for i in combo],
                "beats_certified_baseline": gen["baseline"]["beats_certified_baseline"],
            }
        )

    # ------------------------------------------------------------------
    # 4. Compact generators for the best product in each d = 11..20
    #    plus the prompt-named 367^4*1118 product (true dimension d=26).
    # ------------------------------------------------------------------
    large_specs: list[tuple[int, tuple[int, ...], str]] = []
    for D in range(11, 21):
        M, combo = dp[D]
        large_specs.append((D, combo, "best-product-per-dimension DP over verified seeds"))
    named_combo = tuple(NAMED_PROMPT_COMBO)
    named_d = sum(seeds[i]["d"] for i in named_combo)
    named_M = 1
    for i in named_combo:
        named_M *= seeds[i]["M"]
    assert named_d == 26 and named_M == 20_281_779_674_078
    large_specs.append(
        (
            named_d,
            named_combo,
            "prompt-named product 367^4*1118; prompt labels d=16/d=20 are dimensionally "
            "off by 4/6 because seed 367 lives in d=5 and 1118 in d=6; true dimension is d=26",
        )
    )

    seen_large: set[tuple[int, tuple[int, ...]]] = set()
    for D, combo, why in large_specs:
        if (D, combo) in seen_large:
            continue
        seen_large.add((D, combo))
        d = sum(seeds[i]["d"] for i in combo)
        M = 1
        for i in combo:
            M *= seeds[i]["M"]
        assert d == D
        gid = f"lq-p3-w18-gen-d{d}-M{M}-v1"
        factor_paths = [AGENT_DIR / seeds[i]["witness_path"] for i in combo]
        gen = G.make_generator_object(
            factor_paths,
            out_dir=GEN_DIR,
            generator_id=gid,
            notes=(
                f"Compact generator for the best seed product in dimension d={d}: "
                f"M={M} = prod{[seeds[i]['M'] for i in combo]} over factors "
                f"{[seeds[i]['witness_id'] for i in combo]} ({why}). M={M} > "
                f"{G.MATERIALIZATION_MAX_POINTS}, so this stays a compact_generator and is "
                f"never presented as a materialized witness. Exact independence follows "
                f"from the block lemma + exact factor certificates; stream sampled at "
                f"deterministic indices."
            ),
        )
        gpath = GEN_DIR / f"{gid}.json"
        ginfo = G.write_generator(gen, gpath)
        built_gen_paths[gid] = gpath
        generators_records.append(
            {
                "generator_id": gid,
                "path": str(gpath.relative_to(AGENT_DIR)),
                "bytes": ginfo["bytes"],
                "sha256": ginfo["sha256"],
                "d": d,
                "M": M,
                "factor_combo": list(combo),
                "factor_witness_ids": [seeds[i]["witness_id"] for i in combo],
                "factor_dims": [seeds[i]["d"] for i in combo],
                "factor_sizes": [seeds[i]["M"] for i in combo],
                "canonical_stream_sha256": gen["canonical_serialization"]["sha256"],
                "canonical_stream_sha256_status": gen["canonical_serialization"]["sha256_status"],
                "sample_digest_sha256": gen["canonical_serialization"]["sample_digest_sha256"],
                "materialized": False,
                "materialized_witness_id": None,
                "why": why,
                "baseline": gen["baseline"],
            }
        )

    # Check d=20 best product is indeed 367^4 (corrects prompt d=16 label)
    assert dp[20][0] == 367 ** 4 == 18_141_126_721
    assert dp[15][0] == 367 ** 3 == 49_430_863

    out = {
        "agent": G.AGENT,
        "pod": G.POD,
        "schema_version": G.SCHEMA_VERSION,
        "baseline": {
            "fraction": f"{G.BASELINE_NUM}/10^{G.BASELINE_DEN_EXP}",
            "decimal": G.BASELINE_DECIMAL,
            "vartheta_numeric_context_only": G.VARTHETA_NUMERIC,
            "exact_beat_test": "M * 10^(16*d) > 32588407547461085^d",
        },
        "materialization_policy": {
            "rule": "materialize explicit WITNESS_FORMAT point list iff total M <= cap; otherwise keep compact_generator",
            "cap_points": G.MATERIALIZATION_MAX_POINTS,
            "refuse_above_cap": True,
            "materialized_products": len(materialized_records),
        },
        "hash_policy": {
            "canonical_encoding": G.CANONICAL_ENCODING,
            "canonical_order": G.CANONICAL_ORDER,
            "full_stream_hash_max_points": G.FULL_STREAM_HASH_MAX_POINTS,
            "full_stream_sha256_rule": "computed at build time for M <= cap; otherwise declared null with sampled digests + factor commitment",
            "sample_count": G.DEFAULT_SAMPLE_COUNT,
            "sample_policy": "first 250, last 250, 500 evenly spaced (deterministic_sample_indices)",
        },
        "seed_factors": seeds,
        "all_seed_products_within_materialization_cap": [
            {
                "factor_combo": list(c),
                "d": sum(seeds[i]["d"] for i in c),
                "M": int(__import__("math").prod(seeds[i]["M"] for i in c)),
            }
            for c in materialized_combos
        ],
        "best_product_by_dimension_d1_to_d26": best_table,
        "materialized_witnesses": materialized_records,
        "compact_generators": generators_records,
        "prompt_label_errata": {
            "prompt_text": "d=15 367^3=49,430,?; d=16 367^4=18.1e9; d=20 367^4*1118",
            "correct_dims": {
                "367^3": {"d": 15, "M": 49_430_863},
                "367^4": {"d": 20, "M": 18_141_126_721},
                "367^4*1118": {"d": 26, "M": 20_281_779_674_078},
            },
            "explanation": "seed 367 is the d=5 record and 1118 the d=6 record; dimensions add under concatenation, so 367^3 is d=15, 367^4 is d=20 (not d=16), and 367^4*1118 is d=26 (not d=20). The d=16 best seed product is recorded in best_product_by_dimension_d1_to_d26.",
        },
        "elapsed_s": round(time.time() - t_start, 3),
    }
    out_path = AGENT_DIR / "build_output.json"
    out_path.write_bytes(G.canonical_json_bytes(out))
    print(f"build_all: wrote {out_path}")
    print("materialized witnesses:")
    for r in materialized_records:
        print(
            f"  d={r['d']:2d} M={r['M']:7d} bytes={r['bytes']:9d} "
            f"beats_baseline={r['beats_certified_baseline']} {r['path']}"
        )
    print("compact generators (large):")
    for r in generators_records:
        if not r["materialized"]:
            print(
                f"  d={r['d']:2d} M={r['M']:16d} bytes={r['bytes']:6d} "
                f"full_hash={'yes' if r['canonical_stream_sha256'] else 'no'} {r['path']}"
            )
    print("best product per dimension:")
    for row in best_table:
        if row["reachable"]:
            b = row["baseline"]
            print(
                f"  d={row['d']:2d} M={row['M']:16d} combo={row['factor_combo']} "
                f"beats={b['beats_certified_baseline']} root={b['root_M_decimal_30']}"
            )
        else:
            print(f"  d={row['d']:2d} unreachable")
    print(f"elapsed {out['elapsed_s']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
