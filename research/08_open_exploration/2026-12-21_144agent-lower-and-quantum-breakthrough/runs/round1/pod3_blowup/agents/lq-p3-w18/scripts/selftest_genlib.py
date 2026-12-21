#!/usr/bin/env python3
"""Deterministic self-tests for genlib.py (positive + negative fixtures).

All temporary fixtures live in a TemporaryDirectory under /tmp and are removed
on exit.  Nothing is written into the repository.

Run from the agent directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/selftest_genlib.py
"""

from __future__ import annotations

import copy
import json
import sys
import tempfile
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import genlib as G  # noqa: E402

TESTS: list[dict] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    TESTS.append({"name": name, "ok": bool(ok), "detail": str(detail)})
    if not ok:
        raise AssertionError(f"selftest failed: {name}: {detail}")


def write_witness(d: Path, wid: str, dim: int, points) -> Path:
    obj = {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": dim,
        "claimed_M": len(points),
        "points": [list(p) for p in points],
        "source": {"pod": "pod3_blowup", "agent": "lq-p3-w18-selftest", "method": "fixture"},
        "notes": "selftest fixture",
    }
    p = d / f"{wid}.json"
    p.write_bytes(G.canonical_json_bytes(obj))
    return p


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="lq-p3-w18-selftest-", dir="/tmp") as td:
        tmp = Path(td)

        # ---------------- exact baseline boundary table ----------------
        expected_T = {
            5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093,
            11: 440246, 12: 1434689, 13: 4675422, 14: 15236456,
            15: 49653182, 16: 161811813,
        }
        for dd, T in expected_T.items():
            got = G.minimal_M_to_beat_baseline(dd)
            check(f"baseline_threshold_d{dd}", got == T, f"got {got} expected {T}")
            check(f"baseline_boundary_below_d{dd}", not G.baseline_exact_info(T - 1, dd)["beats_certified_baseline"])
            check(f"baseline_boundary_at_d{dd}", G.baseline_exact_info(T, dd)["beats_certified_baseline"])
        check("baseline_product_d10_134689_fails",
              not G.baseline_exact_info(134689, 10)["beats_certified_baseline"])
        check("baseline_product_d9_39636_fails",
              not G.baseline_exact_info(39636, 9)["beats_certified_baseline"])

        # ---------------- good fixtures ----------------
        f1_pts = [(0, 0), (2, 2), (4, 5)]
        f2_pts = [(0, 0, 0), (1, 2, 0), (5, 5, 1)]
        f1 = write_witness(tmp, "st-f1", 2, f1_pts)
        f2 = write_witness(tmp, "st-f2", 3, f2_pts)
        r1 = G.verify_factor_witness(f1)
        r2 = G.verify_factor_witness(f2)
        check("fixture_f1_exact_independent", r1["ok"] and r1["independent_exact"])
        check("fixture_f2_exact_independent", r2["ok"] and r2["independent_exact"])

        # good product generator
        gen = G.make_generator_object([f1, f2], out_dir=tmp, generator_id="st-good", compute_full_hash=True)
        gp = tmp / "st-good-gen.json"
        G.write_generator(gen, gp)
        rg = G.verify_generator(gp, full_stream=True)
        check("good_generator_ok", rg["ok"], [c for c in rg["checks"] if not c["ok"]])
        check("good_generator_block_lemma", rg["block_lemma"]["ok"])
        check("good_generator_d_M", rg["d"] == 5 and rg["claimed_M"] == 9)

        # canonical lexicographic order: last factor varies fastest
        expected = [
            f1_pts[0] + f2_pts[0], f1_pts[0] + f2_pts[1], f1_pts[0] + f2_pts[2],
            f1_pts[1] + f2_pts[0], f1_pts[1] + f2_pts[1], f1_pts[1] + f2_pts[2],
            f1_pts[2] + f2_pts[0], f1_pts[2] + f2_pts[1], f1_pts[2] + f2_pts[2],
        ]
        stream = list(G.iter_generator_from_factors([2, 3], [f1_pts, f2_pts], 0, 9))
        check("canonical_lexicographic_order", [tuple(x) for x in stream] == expected, str(stream))
        check("point_at_index_matches_stream",
              all(G.point_at_index_from_factors([2, 3], [f1_pts, f2_pts], k) == expected[k] for k in range(9)))
        # contiguous segment streaming from arbitrary start
        seg = list(G.iter_generator_from_factors([2, 3], [f1_pts, f2_pts], 3, 7))
        check("stream_segment_from_start", [tuple(x) for x in seg] == expected[3:7])
        manual = b"".join(G.encode_point(p) for p in expected)
        check("canonical_stream_sha_manual", rg["serialization"]["stream_sha256"] == G.sha256_bytes(manual))
        check("canonical_encoding_raw_bytes", G.encode_point((0, 6)) == b"\x00\x06")

        # single-factor generator (identity lift) + reverse order
        gsingle = G.make_generator_object([f1], out_dir=tmp, generator_id="st-single", compute_full_hash=True)
        gsp = tmp / "st-single-gen.json"
        G.write_generator(gsingle, gsp)
        rs = G.verify_generator(gsp, full_stream=True)
        check("single_factor_generator_ok", rs["ok"] and rs["claimed_M"] == 3 and rs["d"] == 2)
        check("single_factor_stream_hash_is_points_hash", rs["serialization"]["stream_sha256"] == r1["canonical_points_sha256"])
        grev = G.make_generator_object([f2, f1], out_dir=tmp, generator_id="st-rev", compute_full_hash=True)
        grp = tmp / "st-rev-gen.json"
        G.write_generator(grev, grp)
        rrev = G.verify_generator(grp, full_stream=True)
        check("reverse_order_valid", rrev["ok"] and rrev["d"] == 5 and rrev["claimed_M"] == 9)
        check("reverse_order_hash_differs",
              rrev["serialization"]["stream_sha256"] != rg["serialization"]["stream_sha256"])

        # materialize + verify materialized witness
        wid = "st-materialized"
        wout = tmp / f"{wid}.json"
        winfo = G.write_materialized_witness(gp, wout, witness_id=wid)
        rm = G.verify_materialized_witness(wout)
        check("materialized_witness_ok", rm["ok"] and rm["M"] == 9 and rm["independent_exact"])
        check("materialized_stream_hash_matches_generator",
              rm["canonical_stream_sha256"] == rg["serialization"]["stream_sha256"])
        check("materialized_provenance_matches", rm["provenance"]["canonical_stream_sha256_matches"])

        # ---------------- negative fixtures ----------------
        bad_pts = [(0, 0), (1, 1)]
        fbad = write_witness(tmp, "st-fbad", 2, bad_pts)
        rb = G.verify_factor_witness(fbad)
        check("conflicting_factor_rejected", not rb["ok"])
        check("conflicting_factor_methodA_pair",
              rb["method_A_bigint_bitsets"]["conflict"] and rb["method_A_bigint_bitsets"]["pair"] == [0, 1])
        check("conflicting_factor_methodB_pair",
              rb["method_B_direct_cyclic_full"]["conflict"] and rb["method_B_direct_cyclic_full"]["pair"] == [0, 1])
        check("conflicting_factor_boxhash", rb["method_C_stream_box_hash_exact"]["conflict"])

        # duplicate factor point
        fdup = write_witness(tmp, "st-fdup", 2, [(0, 0), (0, 0)])
        rd = G.verify_factor_witness(fdup)
        check("duplicate_factor_rejected", not rd["ok"] and any("duplicate" in e for e in rd["errors"]))

        # out-of-range coordinate
        obj = json.loads(f1.read_text())
        obj["witness_id"] = "st-frange"
        obj["points"] = [[0, 7], [2, 2]]
        frange = tmp / "st-frange.json"
        frange.write_bytes(G.canonical_json_bytes(obj))
        rr = G.verify_factor_witness(frange)
        check("out_of_range_coordinate_rejected", not rr["ok"])

        # generator built over a conflicting factor must be rejected
        gbad = G.make_generator_object([fbad, f2], out_dir=tmp, generator_id="st-badfactor", compute_full_hash=True)
        gbp = tmp / "st-badfactor-gen.json"
        G.write_generator(gbad, gbp)
        rgb = G.verify_generator(gbp, full_stream=True)
        check("generator_with_conflicting_factor_rejected", not rgb["ok"])
        check("generator_block_lemma_reports_premise_failure",
              not rgb["block_lemma"]["ok"] and not rgb["block_lemma"]["premise_factors_independent"])

        # tampered generator copies
        def tamper(name: str, mutate) -> dict:
            g2 = copy.deepcopy(gen)
            mutate(g2)
            p = tmp / f"st-tamper-{name}.json"
            G.write_generator(g2, p)
            return G.verify_generator(p, full_stream=True)

        rt = tamper("factor_sha", lambda g: g["factors"][0].__setitem__("sha256", "0" * 64))
        check("tamper_factor_sha_rejected", not rt["ok"])
        rt = tamper("claimed_M", lambda g: g.__setitem__("claimed_M", g["claimed_M"] + 1))
        check("tamper_claimed_M_rejected", not rt["ok"])
        rt = tamper("expansion_order", lambda g: g["expansion"].__setitem__("order", "row_major_reverse"))
        check("tamper_expansion_order_rejected", not rt["ok"])
        rt = tamper("stream_sha", lambda g: g["canonical_serialization"].__setitem__("sha256", "1" * 64))
        check("tamper_stream_sha_rejected", not rt["ok"])
        rt = tamper("sample_digest", lambda g: g["canonical_serialization"].__setitem__("sample_digest_sha256", "2" * 64))
        check("tamper_sample_digest_rejected", not rt["ok"])
        rt = tamper("coordinate_range", lambda g: g["coordinate_range"]["min"].__setitem__(0, 1))
        check("tamper_coordinate_range_rejected", not rt["ok"])
        rt = tamper("block_layout", lambda g: g["coordinate_block_layout"]["blocks"][1].__setitem__("coord_start", 3))
        check("tamper_block_layout_rejected", not rt["ok"])

        # tampered factor file after generator creation
        f1_copy = tmp / "st-f1-copy.json"
        f1_copy.write_bytes(f1.read_bytes())
        gcopy = G.make_generator_object([f1_copy, f2], out_dir=tmp, generator_id="st-copy", compute_full_hash=True)
        gcp = tmp / "st-copy-gen.json"
        G.write_generator(gcopy, gcp)
        check("copy_generator_initially_valid", G.verify_generator(gcp, full_stream=True)["ok"])
        f1_copy.write_bytes(f1_copy.read_bytes().replace(b"[0,0]", b"[1,1]", 1))
        rtc = G.verify_generator(gcp, full_stream=True)
        check("tampered_factor_file_rejected", not rtc["ok"] and bool(rtc.get("errors")))

        # box-hash exact detects injected adjacent point
        inj = f1_pts + [(1, 0)]
        rc, pairc = G.stream_box_hash_exact(inj, 2)
        check("box_hash_detects_injected_adjacent", bool(rc) and pairc is not None)
        rbits, pairb = G.conflict_bigint_bitsets(inj, 2)
        check("bitset_detects_injected_adjacent", bool(rbits) and pairb is not None)

        # materialization policy cap + sampled-mode verification
        big_factors = [f1] * 12  # d=24, M=3^12=531,441 > 200,000
        gbig = G.make_generator_object(big_factors, out_dir=tmp, generator_id="st-big", compute_full_hash=False)
        gbp2 = tmp / "st-big-gen.json"
        G.write_generator(gbig, gbp2)
        check("big_generator_M", gbig["d"] == 24 and gbig["claimed_M"] == 531441)
        check("big_generator_no_full_hash", gbig["canonical_serialization"]["sha256"] is None)
        check("materialize_refused_above_cap",
              not G.materialization_allowed(531441) and G.materialization_allowed(200000))
        try:
            G.materialize_generator_to_object(gbp2, witness_id="st-big-mat")
            refused = False
        except G.GenError:
            refused = True
        check("write_materialized_witness_refuses_over_cap", refused)
        rgbig = G.verify_generator(gbp2, full_stream=False)
        check("sampled_mode_generator_valid", rgbig["ok"] and not rgbig["serialization"]["full_stream"])
        check("sampled_mode_prefix_suffix_sample",
              rgbig["serialization"]["prefix_stream_equals_point_at"]
              and rgbig["serialization"]["suffix_stream_equals_point_at"]
              and rgbig["serialization"]["sample_stream_equals_point_at_index"])
        check("sampled_digest_present", len(rgbig["serialization"]["sample_digest_sha256"]) == 64)

        # sample index construction
        si = G.deterministic_sample_indices(134689, 1000)
        check("sample_indices_1000_unique_sorted",
              len(si) == 1000 and si == sorted(set(si)) and min(si) == 0 and max(si) == 134688)
        check("sample_indices_small_all", G.deterministic_sample_indices(500, 1000) == list(range(500)))

        # canonical JSON determinism independent of key insertion order
        a = {"b": 1, "a": [2, 3]}
        b = {"a": [2, 3], "b": 1}
        check("canonical_json_deterministic", G.canonical_json_bytes(a) == G.canonical_json_bytes(b))

    out = {
        "agent": G.AGENT,
        "pod": G.POD,
        "all_ok": all(t["ok"] for t in TESTS),
        "test_count": len(TESTS),
        "tests": TESTS,
    }
    out_path = Path(__file__).resolve().parent.parent / "selftest_output.json"
    out_path.write_bytes(G.canonical_json_bytes(out))
    print(f"selftest_genlib: {out['test_count']} tests, all_ok={out['all_ok']}")
    for t in TESTS:
        if not t["ok"]:
            print("FAILED:", t)
    return 0 if out["all_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
