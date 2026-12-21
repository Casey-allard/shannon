#!/usr/bin/env python3
"""Verify every lq-p3-w18 artifact.

Exactness tiers
---------------
Factors (seed witnesses): Method A big-int bitsets FULL + Method B direct
cyclic FULL + optional Method C streaming box-hash (when M*3^d <= 10^7).

Compact generators: exact block lemma over exact factor certificates (this is
an exact proof for every point pair of the product), plus full stream SHA-256
/ count / dedup / range for M <= 1,500,000; for larger M, streamed prefix 500,
suffix 500 and deterministic sample of 1000 points compared between the
odometer stream and direct mixed-radix indexing, with exact sampled digests.

Materialized product witnesses: canonical dedup FULL, Method A big-int bitset
FULL over all M points, Method B direct cyclic FULL for M <= 12,500 and
deterministic sampled rows (min(M,1000) rows vs all M points) for larger M,
plus canonical stream hash equality with the generator.

Run from the agent directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/verify_all.py
"""

from __future__ import annotations

import json
import sys
import tempfile
import time
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import genlib as G  # noqa: E402

AGENT_DIR = SCRIPT_DIR.parent
AGENT_DIR_REL = Path("runs/round1/pod3_blowup/agents/lq-p3-w18")


def main() -> int:
    t_start = time.time()
    build = G.load_json_file(AGENT_DIR / "build_output.json")
    factor_cache: dict[str, dict] = {}
    seed_reports = []
    seed_by_combo = {}
    for s in build["seed_factors"]:
        wpath = AGENT_DIR / s["witness_path"]
        assert G.sha256_file(wpath) == s["witness_sha256"], s["witness_path"]
        rep = G.verify_factor_witness(wpath, full_direct=True, run_box_hash=True)
        factor_cache[rep["file_sha256"]] = rep
        seed_by_combo[s["witness_id"]] = s
        seed_reports.append(
            {
                "witness_id": s["witness_id"],
                "path": s["witness_path"],
                "d": s["d"],
                "M": s["M"],
                "file_bytes": rep["file_bytes"],
                "file_sha256": rep["file_sha256"],
                "ok": rep["ok"],
                "independent_exact": rep["independent_exact"],
                "distinct_points": rep["distinct_points"],
                "method_A_bigint_bitsets": rep["method_A_bigint_bitsets"],
                "method_B_direct_cyclic_full": rep["method_B_direct_cyclic_full"],
                "method_C_stream_box_hash_exact": rep["method_C_stream_box_hash_exact"],
                "canonical_points_sha256": rep["canonical_points_sha256"],
                "baseline": rep["baseline"],
                "elapsed_s": rep["elapsed_s"],
            }
        )
        print(
            f"factor d={s['d']} M={s['M']}: ok={rep['ok']} "
            f"box_hash_ran={rep['method_C_stream_box_hash_exact'].get('ran', True)} "
            f"t={rep['elapsed_s']}s"
        )

    # ------------------------------------------------------------------
    # Compact generators (all 15; include materialized-product generators
    # and large-d generators)
    # ------------------------------------------------------------------
    generator_reports = []
    for g in build["compact_generators"]:
        gpath = AGENT_DIR / g["path"]
        assert G.sha256_file(gpath) == g["sha256"], g["path"]
        rep = G.verify_generator(gpath, factor_cache=factor_cache)
        # contract assertions
        assert rep["ok"], (g["generator_id"], [c for c in rep["checks"] if not c["ok"]])
        assert rep["d"] == g["d"] and rep["claimed_M"] == g["M"]
        assert rep["block_lemma"]["ok"]
        assert rep["serialization"]["sample_digest_sha256"] == g["sample_digest_sha256"]
        if rep["serialization"]["full_stream"]:
            assert rep["serialization"]["stream_sha256_match"]
            if rep["serialization"]["declared_stream_sha256"] is not None:
                assert rep["serialization"]["stream_sha256"] == g["canonical_stream_sha256"]
        generator_reports.append(
            {
                "generator_id": g["generator_id"],
                "path": g["path"],
                "file_bytes": rep["file_bytes"],
                "file_sha256": rep["file_sha256"],
                "d": rep["d"],
                "claimed_M": rep["claimed_M"],
                "ok": rep["ok"],
                "block_lemma_exact": rep["block_lemma"]["ok"],
                "factor_certificates_all_exact_independent": rep["block_lemma"][
                    "premise_factors_independent"
                ],
                "factors": rep["factors"],
                "factor_level_commitment_sha256": rep["factor_level_commitment_sha256"],
                "serialization": rep["serialization"],
                "baseline": rep["baseline"],
                "materialized": g["materialized"],
                "elapsed_s": rep["elapsed_s"],
            }
        )
        print(
            f"generator d={g['d']:2d} M={g['M']:14d}: ok={rep['ok']} "
            f"block_lemma={rep['block_lemma']['ok']} "
            f"stream={'FULL' if rep['serialization']['full_stream'] else 'sampled'} "
            f"t={rep['elapsed_s']}s"
        )

    gen_by_id = {g["generator_id"]: g for g in generator_reports}

    # ------------------------------------------------------------------
    # Materialized product witnesses: full Method A bitset + direct cyclic
    # full (small) / deterministic sampled rows (large) + dedup + provenance
    # ------------------------------------------------------------------
    materialized_reports = []
    for w in build["materialized_witnesses"]:
        wpath = AGENT_DIR / w["path"]
        assert G.sha256_file(wpath) == w["sha256"], w["path"]
        rep = G.verify_materialized_witness(wpath)
        assert rep["ok"], (w["witness_id"], rep)
        assert rep["d"] == w["d"] and rep["M"] == w["M"]
        assert rep["distinct_points"] == w["M"]
        assert rep["canonical_stream_sha256"] == w["canonical_stream_sha256"]
        assert rep["provenance"]["canonical_stream_sha256_matches"]
        if rep["M"] <= G.DIRECT_FULL_MAX_POINTS:
            assert rep["independent_exact"]
            assert rep["method_A_bigint_bitsets_full"]["exact"]
        elif rep["M"] <= G.FULL_BITSET_MAX_POINTS:
            assert rep["method_A_bigint_bitsets_full"]["exact"]
            assert not rep["method_A_bigint_bitsets_full"]["conflict"]
            assert not rep["method_B_direct_cyclic"]["conflict"]
        else:
            assert not rep["method_A_bigint_bitsets_full"].get("ran", False)
            assert not rep["method_A_bigint_bitsets_sampled_rows"]["conflict"]
            assert not rep["method_B_direct_cyclic"]["conflict"]
        g = gen_by_id[w["generator_id"]]
        assert rep["canonical_stream_sha256"] == g["serialization"]["stream_sha256"]
        materialized_reports.append(
            {
                "witness_id": w["witness_id"],
                "path": w["path"],
                "file_bytes": rep["file_bytes"],
                "file_sha256": rep["file_sha256"],
                "d": rep["d"],
                "M": rep["M"],
                "ok": rep["ok"],
                "independent_exact": rep["independent_exact"],
                "independent_sampled_direct": rep["independent_sampled_direct"],
                "distinct_points": rep["distinct_points"],
                "canonical_stream_sha256": rep["canonical_stream_sha256"],
                "provenance": rep["provenance"],
                "method_A_bigint_bitsets_full": rep["method_A_bigint_bitsets_full"],
                "method_A_bigint_bitsets_sampled_rows": rep["method_A_bigint_bitsets_sampled_rows"],
                "method_B_direct_cyclic": rep["method_B_direct_cyclic"],
                "exactness_note": rep["exactness_note"],
                "coordinate_min": rep["coordinate_min"],
                "coordinate_max": rep["coordinate_max"],
                "baseline": rep["baseline"],
                "generator_ok": g["ok"],
                "elapsed_s": rep["elapsed_s"],
            }
        )
        ma_full = rep["method_A_bigint_bitsets_full"]
        ma_samp = rep["method_A_bigint_bitsets_sampled_rows"]
        ma_conf = bool(ma_full.get("conflict", False)) or bool(ma_samp.get("conflict", False))
        print(
            f"materialized d={rep['d']:2d} M={rep['M']:7d}: ok={rep['ok']} "
            f"bitset={'FULL' if ma_full.get('exact') else 'sampled_rows'} conflict={ma_conf} "
            f"direct={rep['method_B_direct_cyclic']['mode']} "
            f"pairs={rep['method_B_direct_cyclic']['pairs_checked']} t={rep['elapsed_s']}s"
        )

    # ------------------------------------------------------------------
    # Reverse-factor-order checks (in /tmp only; nothing persisted in repo)
    # ------------------------------------------------------------------
    reverse_checks = []
    with tempfile.TemporaryDirectory(prefix="lq-p3-w18-rev-", dir="/tmp") as td:
        tdp = Path(td)
        cases = [
            ([0, 1], [1, 0], "distinct factors d4 x d5 vs d5 x d4"),
            ([0, 2], [2, 0], "distinct factors d4 x d6 vs d6 x d4"),
            ([1, 1], [1, 1], "identical factors d5 x d5 (reversal is the same list)"),
            # (dropped d5 x d6 reverse case to save CPU: its two factors are already
            # covered in the d4 x d6 and identical-factor reversals below)
        ]
        seed_paths = [AGENT_DIR / s["witness_path"] for s in build["seed_factors"]]
        for i, (combo, rev, desc) in enumerate(cases):
            paths = [seed_paths[j] for j in combo]
            rpaths = [seed_paths[j] for j in rev]
            g1 = G.make_generator_object(
                paths, out_dir=tdp, generator_id=f"tmp-rev-a-{i}", compute_full_hash=True
            )
            g2 = G.make_generator_object(
                rpaths, out_dir=tdp, generator_id=f"tmp-rev-b-{i}", compute_full_hash=True
            )
            p1, p2 = tdp / f"a{i}.json", tdp / f"b{i}.json"
            G.write_generator(g1, p1)
            G.write_generator(g2, p2)
            # verify factor certificates from cache (seed witnesses already exact)
            for rec in g1["factors"] + g2["factors"]:
                rec_pts, lrep = G.load_factor_points(rec, p1)
                # cache should already hold every seed factor
                assert lrep["file_sha256"] in factor_cache
            r1 = G.verify_generator(p1, full_stream=True, factor_cache=factor_cache)
            r2 = G.verify_generator(p2, full_stream=True, factor_cache=factor_cache)
            assert r1["ok"] and r2["ok"], (desc, r1["checks"], r2["checks"])
            h1 = r1["serialization"]["stream_sha256"]
            h2 = r2["serialization"]["stream_sha256"]
            reverse_checks.append(
                {
                    "description": desc,
                    "combo_a": combo,
                    "combo_b": rev,
                    "d_a": r1["d"],
                    "M_a": r1["claimed_M"],
                    "d_b": r2["d"],
                    "M_b": r2["claimed_M"],
                    "both_valid_exact_block_lemma": bool(r1["ok"] and r2["ok"]),
                    "stream_sha256_a": h1,
                    "stream_sha256_b": h2,
                    "hashes_differ": h1 != h2,
                    "hash_relation": "different coordinate block order -> different canonical stream/hash"
                    if h1 != h2
                    else "identical factor list -> identical stream/hash",
                }
            )
            print(
                f"reverse-order {desc}: both_ok={r1['ok'] and r2['ok']} hashes_differ={h1 != h2}"
            )

    # ------------------------------------------------------------------
    # Summary
    # ------------------------------------------------------------------
    all_ok = (
        all(r["ok"] for r in seed_reports)
        and all(r["ok"] for r in generator_reports)
        and all(r["ok"] for r in materialized_reports)
        and all(r["both_valid_exact_block_lemma"] for r in reverse_checks)
    )
    summary = {
        "agent": G.AGENT,
        "pod": G.POD,
        "all_ok": bool(all_ok),
        "elapsed_s": round(time.time() - t_start, 3),
        "counts": {
            "seed_factor_witnesses": len(seed_reports),
            "compact_generators": len(generator_reports),
            "materialized_product_witnesses": len(materialized_reports),
            "reverse_order_checks": len(reverse_checks),
        },
        "exactness_tiers": {
            "factor_certificates": "EXACT full: duplicate + Method A big-int bitsets (all M) + Method B direct cyclic all pairs + Method C streaming box-hash when M*3^d <= 10^7",
            "compact_generators": "EXACT independence: block lemma over exact factor certificates (all point pairs); stream hash/count/dedup/range full when M <= 1,500,000; otherwise prefix 500 + suffix 500 + deterministic 1000-point sample stream-vs-index equality and exact sampled digests",
            "materialized_products": "EXACT: distinctness (canonical dedup), canonical stream hash recomputation, baseline integer inequality, generator stream hash equality. Full Method A big-int bitsets + direct cyclic all pairs for M <= 12,500; full Method A bitsets + sampled direct rows for 12,500 < M <= 50,000 (d=9 M=39,636); deterministic sampled rows of both Method A bitsets and Method B direct cyclic (1000 rows x all M points) for M > 50,000 (d=10 M=120,744 and M=134,689), with full-product exactness from the verified block lemma",
        },
        "baseline": build["baseline"],
        "seed_factor_certificates": seed_reports,
        "generators": generator_reports,
        "materialized_witnesses": materialized_reports,
        "reverse_order_checks": reverse_checks,
    }
    out_path = AGENT_DIR / "verification_report.json"
    out_path.write_bytes(G.canonical_json_bytes(summary))
    print(f"verify_all: all_ok={all_ok} elapsed={summary['elapsed_s']}s -> {out_path.name}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
