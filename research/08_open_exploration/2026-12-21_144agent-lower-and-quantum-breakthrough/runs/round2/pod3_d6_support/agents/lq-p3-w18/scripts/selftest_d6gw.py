#!/usr/bin/env python3
"""Deterministic self-tests for d6gw.py (positive + negative fixtures in /tmp)."""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import d6gw  # noqa: E402

TESTS = []


def check(name, ok, detail=""):
    TESTS.append({"name": name, "ok": bool(ok), "detail": str(detail)})
    if not ok:
        raise AssertionError(f"selftest failed: {name}: {detail}")


def write_obj(dirpath: Path, name: str, obj) -> Path:
    p = dirpath / name
    p.write_text(json.dumps(obj, sort_keys=True, separators=(",", ":")) + "\n", encoding="ascii")
    return p


def witness_obj(wid, d, pts, pod="pod3_d6_support", agent="lq-p3-w18-selftest"):
    return {
        "witness_id": wid, "kind": "discrete_z7", "d": d, "claimed_M": len(pts),
        "points": [list(p) for p in pts],
        "source": {"pod": pod, "agent": agent, "method": "selftest fixture"},
        "notes": "selftest fixture",
    }


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="lq-p3-w18-d6-selftest-", dir="/tmp") as td:
        tmp = Path(td)
        # d=6 good tiny independent set: points on a coarse grid with spacing >=2
        # e.g. coords in {0,2,4}: 3^6=729 points; every difference is 0 or 2 in some coord.
        grid = [(a, b, c, d, e, f) for a in (0, 2, 4) for b in (0, 2, 4)
                for c in (0, 2, 4) for d in (0, 2, 4) for e in (0, 2, 4) for f in (0, 2, 4)]
        # use a smaller 2^6=64 set with coords {0,2}
        small = [(a, b, c, d, e, f) for a in (0, 2) for b in (0, 2) for c in (0, 2)
                 for d in (0, 2) for e in (0, 2) for f in (0, 2)]
        check("exact_small_size", len(small) == 64)
        # method A/B/C on valid small set
        box = d6gw.verify_center_bitset_box(small, 6)
        direct = d6gw.verify_direct_cyclic_pairwise(small, 6)
        idx = d6gw.verify_index_bitsets(small, 6)
        check("small_valid_box_ok", box["ok"] and not box["conflict"] and box["centers_checked"] == 64, box)
        check("small_valid_direct_ok", direct["ok"] and not direct["conflict"] and direct["pairs_checked"] == 64 * 63 // 2)
        check("small_valid_index_ok", idx["ok"] and not idx["conflict"])
        check("box_size_729", box["box_size"] == 729 and box["universe_bits"] == 117649)

        # invalid: add an adjacent point to (0,0,0,0,0,0) -> (1,0,0,0,0,0)
        bad = small + [(1, 0, 0, 0, 0, 0)]
        bbad = d6gw.verify_center_bitset_box(bad, 6)
        dbad = d6gw.verify_direct_cyclic_pairwise(bad, 6)
        ibad = d6gw.verify_index_bitsets(bad, 6)
        check("adjacent_conflict_box", bbad["conflict"] and bbad["pair_points"] is not None, bbad.get("pair_points"))
        check("adjacent_conflict_direct", dbad["conflict"] and dbad["pair_points"] is not None)
        check("adjacent_conflict_index", ibad["conflict"] and ibad["pair_points"] is not None)
        check("adjacent_conflict_points_pair",
              {tuple(x) for x in bbad["pair_points"]} == {(0, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0)})

        # invalid: duplicate point
        dup = small + [(0, 0, 0, 0, 0, 0)]
        bdup = d6gw.verify_center_bitset_box(dup, 6)
        check("duplicate_conflict_box", bdup["conflict"] and bdup["duplicate_pair_indices"] is not None)

        # cyclic wrap adjacency: 6 and 0 differ by cyclic distance 1 -> conflict
        wrap = small + [(0, 0, 0, 0, 0, 6)]
        bwrap = d6gw.verify_center_bitset_box(wrap, 6)
        check("wrap_adjacent_conflict", bwrap["conflict"])

        # streaming hashes: order sensitivity of stream, invariance of sorted set
        rev = list(reversed(small))
        h1 = d6gw.canonical_hashes(small, 6)
        h2 = d6gw.canonical_hashes(rev, 6)
        check("hash_counts", h1["M"] == 64 and h1["distinct_points"] == 64 and h1["stream_bytes"] == 64 * 6)
        check("stream_hash_order_sensitive", h1["canonical_stream_sha256"] != h2["canonical_stream_sha256"])
        check("sorted_set_hash_order_invariant", h1["canonical_sorted_set_sha256"] == h2["canonical_sorted_set_sha256"])
        # manual stream hash check
        import hashlib
        manual = hashlib.sha256(b"".join(bytes(p) for p in small)).hexdigest()
        check("stream_hash_manual", h1["canonical_stream_sha256"] == manual)

        # witness loader valid/invalid
        good_path = write_obj(tmp, "good.json", witness_obj("st-d6-good", 6, small))
        grec = d6gw.load_witness_file(good_path)
        check("load_good", grec["parse_ok"] and grec["is_discrete_z7"] and grec["d"] == 6
              and grec["claimed_M"] == 64 and grec["errors"] == [])
        bad_claim = witness_obj("st-d6-bad-claim", 6, small)
        bad_claim["claimed_M"] = 65
        br = d6gw.load_witness_file(write_obj(tmp, "badclaim.json", bad_claim))
        check("bad_claimed_M_flagged", any("claimed_M" in e for e in br["errors"]))
        bad_kind = witness_obj("st-d6-bad-kind", 6, small)
        bad_kind["kind"] = "discrete_z7_bad"
        kr = d6gw.load_witness_file(write_obj(tmp, "badkind.json", bad_kind))
        check("bad_kind_not_discrete", not kr["is_discrete_z7"])
        bad_coord = witness_obj("st-d6-bad-coord", 6, small[:2] + [(7, 0, 0, 0, 0, 0)])
        cr = d6gw.load_witness_file(write_obj(tmp, "badcoord.json", bad_coord))
        check("bad_coord_flagged", any("coordinate" in e for e in cr["errors"]))
        bad_len = witness_obj("st-d6-bad-len", 6, small[:2] + [(0, 0, 0, 0, 0)])
        lr = d6gw.load_witness_file(write_obj(tmp, "badlen.json", bad_len))
        check("bad_length_flagged", any("shape" in e for e in lr["errors"]))

        # policy / baseline
        pol = d6gw.d6_policy()
        check("policy_max_M", pol["max_possible_M"] == 117649 <= 200000 and pol["compact_generator_required"] is False)
        check("threshold_1198", d6gw.baseline_info(1197)["beats_certified_baseline"] is False
              and d6gw.baseline_info(1198)["beats_certified_baseline"] is True)
        check("intermediate_flag", d6gw.baseline_info(1121)["is_new_intermediate_record_over_1120"] is True
              and d6gw.baseline_info(1120)["is_new_intermediate_record_over_1120"] is False)
        check("baseline_exact_margin", int(d6gw.baseline_info(1198)["exact_margin_lhs_minus_rhs"]) > 0
              and int(d6gw.baseline_info(1197)["exact_margin_lhs_minus_rhs"]) <= 0)

        # overlap helper via inspect_witness base_points
        base = [(0, 0, 0, 0, 0, 0), (2, 2, 2, 2, 2, 2)] + small
        rec = d6gw.inspect_witness(good_path, role="selftest", run_shared=False, base_points=set(base))
        check("inspect_good_exact", rec["exact_independent"] and rec["record_valid_format"] and rec["methods_agree"])
        check("overlap_with_base", rec["overlap_with_base_M1120"]["intersection_size"] == 64)

    out = {
        "agent": d6gw.AGENT,
        "pod": d6gw.POD,
        "all_ok": all(t["ok"] for t in TESTS),
        "test_count": len(TESTS),
        "tests": TESTS,
    }
    outp = SCRIPT_DIR.parent / "selftest_output.json"
    outp.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n", encoding="ascii")
    print(f"selftest_d6gw: {out['test_count']} tests, all_ok={out['all_ok']}")
    return 0 if out["all_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
