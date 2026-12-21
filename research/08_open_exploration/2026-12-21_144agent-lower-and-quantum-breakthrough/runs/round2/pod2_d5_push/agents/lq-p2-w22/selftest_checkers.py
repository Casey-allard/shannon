#!/usr/bin/env python3
"""Self-tests for the independent d=5 exact checkers + seed verification + bad fixtures."""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import checkers as C

FIX = HERE / "fixtures"
FIX.mkdir(exist_ok=True)


def wjson(name, pts, claimed=None, d=5, kind="discrete_z7", wid=None):
    obj = {"witness_id": wid or f"lq-p2-w22-selftest-{name}", "kind": kind, "d": d,
           "claimed_M": len(pts) if claimed is None else claimed,
           "points": [list(p) for p in pts],
           "source": {"pod": "pod2_d5_push", "agent": "lq-p2-w22", "method": "selftest fixture"}}
    p = FIX / f"{name}.json"
    p.write_text(json.dumps(obj))
    return p


seed = C.parse_points_txt(C.CAMPAIGN / "seeds" / "d5_M367.txt")
assert len(seed) == 367
# write a WITNESS_FORMAT-compliant copy of the seed in our dir
seed_obj = {"witness_id": "lq-p2-w22-seed-d5-M367-copy", "kind": "discrete_z7", "d": 5,
            "claimed_M": 367, "points": [list(p) for p in seed],
            "source": {"pod": "pod2_d5_push", "agent": "lq-p2-w22",
                       "method": "copy of seeds/d5_M367.txt for independent exact re-verification"},
            "notes": "read-only seed copy; not a new record"}
seed_path = HERE / "seed_d5_M367_witness.json"
seed_path.write_text(json.dumps(seed_obj))
seed_v = C.verify_file(seed_path)

# ---- fixtures ---------------------------------------------------------------
fixtures = {}
# good tiny valid set: pairwise cyclic distance >= 2 in some coordinate
good = [(0, 0, 0, 0, 0), (2, 0, 0, 0, 0), (0, 2, 0, 0, 0), (0, 0, 2, 0, 0),
        (3, 3, 0, 0, 0)]
fixtures["good_small_valid"] = (wjson("good_small_valid", good), True)

# duplicate point
dup = good + [good[0]]
fixtures["bad_duplicate"] = (wjson("bad_duplicate", dup), False)
# direct adjacent conflict (differ by 1 in one coordinate)
adj = good + [(1, 0, 0, 0, 0)]
fixtures["bad_adjacent_conflict"] = (wjson("bad_adjacent_conflict", adj), False)
# wrap-around cyclic conflict (0 and 6 differ by 1 mod 7)
wrap = [(0, 0, 0, 0, 0), (6, 0, 0, 0, 0)]
fixtures["bad_wrap_conflict"] = (wjson("bad_wrap_conflict", wrap), False)
# out of range coordinate 7
fixtures["bad_out_of_range"] = (wjson("bad_out_of_range", [(0, 0, 0, 0, 7)]), False)
# negative coordinate
fixtures["bad_negative"] = (wjson("bad_negative", [(0, 0, 0, 0, -1)]), False)
# float coordinate
fixtures["bad_float_coord"] = (wjson("bad_float_coord", [(0, 0, 0, 0, 1.0)]), False)
# string coordinate
fixtures["bad_string_coord"] = (wjson("bad_string_coord", [(0, 0, 0, 0, "1")]), False)
# bool coordinate
fixtures["bad_bool_coord"] = (wjson("bad_bool_coord", [(0, 0, 0, 0, True)]), False)
# wrong claimed_M
fixtures["bad_claimed_m"] = (wjson("bad_claimed_m", good, claimed=len(good) + 1), False)
# wrong dimension (4 coords)
fixtures["bad_wrong_len"] = (wjson("bad_wrong_len", [(0, 0, 0, 0), (2, 0, 0, 0)]), False)
# wrong kind
fixtures["bad_wrong_kind"] = (
    wjson("bad_wrong_kind", good, kind="continuous_torus"), False)
# missing field
bad_missing = {"witness_id": "x", "kind": "discrete_z7", "d": 5, "points": [list(p) for p in good]}
p = FIX / "bad_missing_claimed_m.json"
p.write_text(json.dumps(bad_missing))
fixtures["bad_missing_claimed_m"] = (p, False)
# seed with one point perturbed into conflict (near-conflict fixture)
bad_pts = list(seed)
bad_pts[1] = tuple((bad_pts[0][k] + (1 if k == 0 else 0)) % 7 for k in range(5))
fixtures["bad_seed_perturbed_conflict"] = (wjson("bad_seed_perturbed_conflict", bad_pts), False)
# seed with duplicate point
fixtures["bad_seed_duplicate"] = (wjson("bad_seed_duplicate", list(seed) + [seed[0]]), False)
# seed with claimed_M 368 but 367 actual points
fixtures["bad_seed_claimed_m"] = (wjson("bad_seed_claimed_m", seed, claimed=368), False)

results = {"seed": seed_v, "fixtures": {}}
all_ok = True
for name, (path, expect_ok) in fixtures.items():
    r = C.verify_file(path)
    ok = (r["ok"] == expect_ok)
    all_ok = all_ok and ok
    results["fixtures"][name] = {"expected_ok": expect_ok, "got_ok": r["ok"],
                                 "pass": ok, "sha256": r["sha256"],
                                 "format_reasons": r["format"]["reasons"],
                                 "verification": r.get("verification")}
    print(f"{name:34s} expected={expect_ok!s:5s} got={r['ok']!s:5s} pass={ok} "
          f"reasons={r['format']['reasons']}")

results["all_fixtures_pass"] = bool(all_ok)
seed_check = seed_v["ok"] and seed_v["verification"]["M"] == 367 and \
    seed_v["verification"]["methods_agree"]
results["seed_ok"] = bool(seed_check)
(HERE / "checker_selftest.json").write_text(json.dumps(results, indent=1))
print("SEED:", json.dumps({"sha256": seed_v["sha256"], "ok": seed_v["ok"],
                           "verification": seed_v["verification"],
                           "bound": seed_v["bound"]}, sort_keys=True))
print("ALL_FIXTURES_PASS:", all_ok, "SEED_OK:", seed_check)
