#!/usr/bin/env python3
"""Deterministic exact test-suite for the torus -> Z7^d floor(2x) lift theorem.

Run with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      run_tests.py

Writes (inside this agent directory only):
  * seed discrete witness copies, reverse-lifted torus witnesses, floor
    back-lifts, and one non-half-integer translated d5 witness pair;
  * per-CLI exact verification reports under reports/;
  * negative fixtures under fixtures/negative/ and positive controls under
    fixtures/positive/;
  * tests.json with all exact results.
"""

from __future__ import annotations

import itertools
import json
import os
import platform
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import exact_core as ec  # noqa: E402


def find_campaign_root(start):
    cur = start
    while True:
        if (cur / "seeds").is_dir() and (cur / "COMMON_BRIEF.md").is_file():
            return cur
        if cur.parent == cur:
            raise RuntimeError("campaign root not found")
        cur = cur.parent


CAMPAIGN = find_campaign_root(BASE)
SEEDS = CAMPAIGN / "seeds"
cur = CAMPAIGN
while not (cur / "research").is_dir():
    if cur.parent == cur:
        raise RuntimeError("repo root not found")
    cur = cur.parent
REPO_ROOT = cur

REPORTS = BASE / "reports"
NEG_REPORTS = REPORTS / "negative"
POS_REPORTS = REPORTS / "positive"
FIX = BASE / "fixtures"
NEG_FIX = FIX / "negative"
POS_FIX = FIX / "positive"
for dpath in (REPORTS, NEG_REPORTS, POS_REPORTS, FIX, NEG_FIX, POS_FIX):
    dpath.mkdir(parents=True, exist_ok=True)

AGENT = "lq-p3-w04"
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16
HALF = ec.TORUS_MOD


def rel(path):
    p = Path(path).resolve()
    try:
        return str(p.relative_to(REPO_ROOT))
    except ValueError:
        return str(p)


def beats_baseline(M, d):
    """Exact integer baseline test: M * 10^(16 d) > 32588407547461085^d."""
    return M * (BASELINE_DEN ** d) > BASELINE_NUM ** d


def run_cli(script, args):
    cmd = [sys.executable, "-B", "-W", "error", str(BASE / script), *args]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run(
        cmd, cwd=str(BASE), env=env, capture_output=True, text=True
    )


def points_hash(points):
    payload = json.dumps(
        [[int(x) for x in p] for p in points], separators=(",", ":")
    ).encode("utf-8")
    return ec.sha256_bytes(payload)


def sfrac(x):
    return str(Fraction(x))


# ---------------------------------------------------------------------------
# helpers for the small exact torus perturbation experiments
# ---------------------------------------------------------------------------

def torus_shift_coord(x, delta):
    """(x + delta) reduced into [0, 7/2), exact; delta may be negative."""
    y = x + delta
    while y < 0:
        y += HALF
    while y >= HALF:
        y -= HALF
    return y


def exact_torus_min(points):
    M = len(points)
    if M < 2:
        return None, None
    best = None
    pair = None
    for i in range(M):
        for j in range(i + 1, M):
            dist = ec.torus_pair_distance(points[i], points[j])
            if best is None or dist < best:
                best = dist
                pair = [i, j]
    return best, pair


# ---------------------------------------------------------------------------
# 1. theorem / boundary checks
# ---------------------------------------------------------------------------

def theorem_section():
    vals = sorted(
        {
            Fraction(k, q)
            for q in range(1, 13)
            for k in range((7 * q + 1) // 2)
        }
    )
    assert all(0 <= v < HALF for v in vals)
    violations = []
    feasible_pairs = 0
    tight_pairs = 0
    tight_examples = []
    below_examples = []
    for i in range(len(vals)):
        x = vals[i]
        for j in range(i + 1, len(vals)):
            y = vals[j]
            diff = y - x
            dt = min(diff, HALF - diff)
            tx = ec.floor2_coord(x)
            ty = ec.floor2_coord(y)
            dc = ec.cyclic7(tx, ty)
            rec = {
                "x": sfrac(x),
                "y": sfrac(y),
                "torus_distance": sfrac(dt),
                "floor2_x": tx,
                "floor2_y": ty,
                "discrete_cyclic_distance": dc,
            }
            if dt >= 1:
                feasible_pairs += 1
                if dt == 1:
                    tight_pairs += 1
                    if len(tight_examples) < 16:
                        tight_examples.append(rec)
                if dc < 2:
                    violations.append(rec)
            elif len(below_examples) < 8:
                below_examples.append(rec)

    # Curated boundary pairs: exact tight pairs at 0, 1/2, 7/2 boundaries.
    boundary_specs = [
        ("0", "1"),
        ("0", "5/2"),
        ("1/2", "3/2"),
        ("3", "1/2"),
        ("5/2", "0"),
        ("1/2", "3"),
        ("41/12", "29/12"),
        ("1/12", "13/12"),
        ("41/12", "17/12"),
        ("3499/1000", "2499/1000"),
        ("7/4", "11/4"),
        ("9/4", "13/4"),
        ("1/4", "5/4"),
        ("3/4", "7/4"),
        ("1/1000", "1001/1000"),
        ("349/100", "249/100"),
        ("17/5", "12/5"),
        ("1", "2"),
        ("2", "3"),
    ]
    boundary_pairs = []
    for xs, ys in boundary_specs:
        x = Fraction(xs)
        y = Fraction(ys)
        dt = min(abs(x - y), HALF - abs(x - y))
        tx = ec.floor2_coord(x)
        ty = ec.floor2_coord(y)
        dc = ec.cyclic7(tx, ty)
        ok = dt >= 1 and dc >= 2
        boundary_pairs.append(
            {
                "x": sfrac(x),
                "y": sfrac(y),
                "torus_distance": sfrac(dt),
                "floor2_x": tx,
                "floor2_y": ty,
                "discrete_cyclic_distance": dc,
                "torus_distance_ge_1": dt >= 1,
                "discrete_distance_ge_2": dc >= 2,
                "ok": bool(ok),
            }
        )
    boundary_all_ok = all(r["ok"] for r in boundary_pairs)

    # Below-threshold / global non-injectivity examples (NOT packings).
    below_specs = [
        ("0", "1/4"),
        ("1/2", "3/4"),
        ("0", "1/2"),
        ("1/4", "1/2"),
        ("0", "29/10"),
        ("1/2", "1"),
        ("0", "3499/1000"),
        ("1/2", "149/100"),
    ]
    below_pairs = []
    for xs, ys in below_specs:
        x = Fraction(xs)
        y = Fraction(ys)
        dt = min(abs(x - y), HALF - abs(x - y))
        tx = ec.floor2_coord(x)
        ty = ec.floor2_coord(y)
        dc = ec.cyclic7(tx, ty)
        below_pairs.append(
            {
                "x": sfrac(x),
                "y": sfrac(y),
                "torus_distance": sfrac(dt),
                "torus_distance_lt_1": dt < 1,
                "floor2_x": tx,
                "floor2_y": ty,
                "discrete_cyclic_distance": dc,
                "is_packing_pair": False,
                "floor_images_collide": tx == ty,
                "floor_images_separated_ge_2_despite_not_packing": dc >= 2,
            }
        )

    # Reverse-lift identity tables on Z_7.
    rev_table = []
    rev_ok = True
    for a in range(7):
        for b in range(7):
            x = Fraction(a, 2)
            y = Fraction(b, 2)
            dt = ec.torus_coord_distance(x, y)
            dc = ec.cyclic7(a, b)
            ok = dt == Fraction(dc, 2)
            rev_ok = rev_ok and ok
            rev_table.append(
                {
                    "a": a,
                    "b": b,
                    "torus_distance": sfrac(dt),
                    "discrete_cyclic_distance": dc,
                    "twice_torus_equals_discrete": bool(ok),
                }
            )
    section_table = []
    section_ok = True
    for a in range(7):
        lift = Fraction(a, 2)
        t = ec.floor2_coord(lift)
        ok = t == a
        section_ok = section_ok and ok
        section_table.append(
            {"a": a, "lift": sfrac(lift), "floor2_of_lift": t, "equals_a": bool(ok)}
        )

    return {
        "theorem_1_floor_lemma_1d_exhaustive": {
            "statement": (
                "for x,y in [0,7/2): torus cyclic distance >= 1 implies "
                "cyclic distance mod 7 of floor(2x), floor(2y) is >= 2"
            ),
            "denominators_tested": list(range(1, 13)),
            "values_tested_count": len(vals),
            "values_tested": [sfrac(v) for v in vals],
            "pairs_considered": len(vals) * (len(vals) - 1) // 2,
            "feasible_pairs_tested": feasible_pairs,
            "tight_pairs_with_distance_exactly_1": tight_pairs,
            "violations": violations,
            "pass": len(violations) == 0,
        },
        "boundary_pairs": {
            "pairs": boundary_pairs,
            "all_ok": bool(boundary_all_ok),
        },
        "below_threshold_and_global_floor_examples": below_pairs,
        "reverse_lift_identity_table": {
            "entries": rev_table,
            "all_ok": bool(rev_ok),
            "statement": "d_T(a/2,b/2) = d_7(a,b)/2 for all a,b in Z_7",
        },
        "reverse_lift_section_table": {
            "entries": section_table,
            "all_ok": bool(section_ok),
            "statement": "floor(2*(a/2)) = a for all a in Z_7",
        },
        "tight_pairs_first_examples": tight_examples,
        "below_threshold_grid_examples": below_examples,
    }


# ---------------------------------------------------------------------------
# 2. negative fixtures and CLI tests
# ---------------------------------------------------------------------------

def torus_fixture(wid, d, claimed, points, notes=""):
    return {
        "witness_id": "neg-" + wid,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": claimed,
        "points": points,
        "source": {
            "pod": "pod3_blowup",
            "agent": AGENT,
            "method": "intentional negative self-test fixture",
        },
        "notes": notes,
    }


def discrete_fixture(wid, d, claimed, points, notes=""):
    return {
        "witness_id": "neg-" + wid,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": claimed,
        "points": points,
        "source": {
            "pod": "pod3_blowup",
            "agent": AGENT,
            "method": "intentional negative self-test fixture",
        },
        "notes": notes,
    }


def negative_and_positive_tests():
    torus_specs = []
    torus_specs.append(
        (
            "torus_pair_distance_99_100",
            torus_fixture(
                "torus_pair_distance_99_100",
                2,
                2,
                [["0", "0"], ["99/100", "0"]],
                "Near-conflict: exact torus distance 99/100 < 1 must be rejected.",
            ),
            ["99/100", "< 1"],
        )
    )
    torus_specs.append(
        (
            "torus_float_coord_0.5",
            torus_fixture(
                "torus_float_coord_0.5", 1, 1, [[0.5]], "Float coordinate must be rejected."
            ),
            ["floating-point", "forbidden"],
        )
    )
    torus_specs.append(
        (
            "torus_float_integral_1.0",
            torus_fixture(
                "torus_float_integral_1.0", 1, 1, [[1.0]], "Float 1.0 must be rejected."
            ),
            ["floating-point", "forbidden"],
        )
    )
    torus_specs.append(
        (
            "torus_coord_7_over_2",
            torus_fixture(
                "torus_coord_7_over_2", 1, 1, [["7/2"]], "Coordinate == 7/2 excluded."
            ),
            ["outside"],
        )
    )
    torus_specs.append(
        (
            "torus_coord_4",
            torus_fixture("torus_coord_4", 1, 1, [["4"]], "Coordinate 4 >= 7/2."),
            ["outside"],
        )
    )
    torus_specs.append(
        (
            "torus_negative_coord",
            torus_fixture(
                "torus_negative_coord", 1, 1, [["-1/2"]], "Negative coordinate."
            ),
            ["outside"],
        )
    )
    torus_specs.append(
        (
            "torus_duplicate_points",
            torus_fixture(
                "torus_duplicate_points", 1, 2, [["1/4"], ["1/4"]], "Duplicate point."
            ),
            ["duplicate"],
        )
    )
    torus_specs.append(
        (
            "torus_claimed_M_mismatch",
            torus_fixture(
                "torus_claimed_M_mismatch", 1, 2, [["0"]], "claimed_M != len(points)."
            ),
            ["claimed_M"],
        )
    )
    wrong_kind = torus_fixture("torus_wrong_kind", 1, 1, [["0"]])
    wrong_kind["kind"] = "discrete_z7"
    torus_specs.append(("torus_wrong_kind", wrong_kind, ["kind"]))
    torus_specs.append(
        (
            "torus_float_string_0.5",
            torus_fixture(
                "torus_float_string_0.5", 1, 1, [["0.5"]], "Decimal string rejected."
            ),
            ["invalid rational string"],
        )
    )
    torus_specs.append(
        (
            "torus_exponent_string",
            torus_fixture(
                "torus_exponent_string", 1, 1, [["1e-1"]], "Exponent string rejected."
            ),
            ["invalid rational string"],
        )
    )
    torus_specs.append(
        (
            "torus_bool_coord",
            torus_fixture(
                "torus_bool_coord", 1, 1, [[True]], "Boolean coordinate rejected."
            ),
            ["boolean"],
        )
    )
    torus_specs.append(
        (
            "torus_wraparound_distance_1_100",
            torus_fixture(
                "torus_wraparound_distance_1_100",
                1,
                2,
                [["0"], ["349/100"]],
                "Wrap-around pair: |0-3.49|=3.49, cyclic distance 1/100 < 1.",
            ),
            ["1/100"],
        )
    )
    torus_specs.append(
        (
            "torus_half_integer_conflict",
            torus_fixture(
                "torus_half_integer_conflict",
                2,
                2,
                [["0", "0"], ["1/2", "1/2"]],
                "Half-integer fast path: both coordinate distances 1/2 < 1.",
            ),
            ["1/2"],
        )
    )
    torus_specs.append(
        (
            "torus_point_wrong_length",
            torus_fixture(
                "torus_point_wrong_length", 2, 1, [["0"]], "Point length 1 != d=2."
            ),
            ["length"],
        )
    )
    torus_specs.append(
        (
            "torus_empty_string_coord",
            torus_fixture(
                "torus_empty_string_coord", 1, 1, [[""]], "Empty string rejected."
            ),
            ["invalid rational string"],
        )
    )

    discrete_specs = []
    discrete_specs.append(
        (
            "discrete_conflict_diagonal",
            discrete_fixture(
                "discrete_conflict_diagonal",
                2,
                2,
                [[0, 0], [1, 1]],
                "Both coordinate cyclic distances 1 -> conflict.",
            ),
            ["conflict"],
        )
    )
    discrete_specs.append(
        (
            "discrete_conflict_wrap_0_6",
            discrete_fixture(
                "discrete_conflict_wrap_0_6",
                1,
                2,
                [[0], [6]],
                "Cyclic distance between 0 and 6 is 1 -> conflict.",
            ),
            ["conflict"],
        )
    )
    discrete_specs.append(
        (
            "discrete_conflict_0_1",
            discrete_fixture(
                "discrete_conflict_0_1", 1, 2, [[0], [1]], "Cyclic distance 1 -> conflict."
            ),
            ["conflict"],
        )
    )
    discrete_specs.append(
        (
            "discrete_float_coord_0.0",
            discrete_fixture(
                "discrete_float_coord_0.0", 1, 1, [[0.0]], "Float coordinate rejected."
            ),
            ["JSON integer"],
        )
    )
    discrete_specs.append(
        (
            "discrete_float_coord_1.5",
            discrete_fixture(
                "discrete_float_coord_1.5", 1, 1, [[1.5]], "Float coordinate rejected."
            ),
            ["JSON integer"],
        )
    )
    discrete_specs.append(
        (
            "discrete_out_of_range_7",
            discrete_fixture(
                "discrete_out_of_range_7", 1, 1, [[7]], "Coordinate 7 outside [0,6]."
            ),
            ["outside"],
        )
    )
    discrete_specs.append(
        (
            "discrete_negative_coord",
            discrete_fixture(
                "discrete_negative_coord", 1, 1, [[-1]], "Negative coordinate."
            ),
            ["outside"],
        )
    )
    discrete_specs.append(
        (
            "discrete_string_coord",
            discrete_fixture(
                "discrete_string_coord", 1, 1, [["1"]], "String coordinate rejected."
            ),
            ["JSON integer"],
        )
    )
    discrete_specs.append(
        (
            "discrete_bool_coord",
            discrete_fixture(
                "discrete_bool_coord", 1, 1, [[True]], "Boolean coordinate rejected."
            ),
            ["JSON integer"],
        )
    )
    discrete_specs.append(
        (
            "discrete_duplicate_points",
            discrete_fixture(
                "discrete_duplicate_points", 1, 2, [[1], [1]], "Duplicate point."
            ),
            ["duplicate"],
        )
    )
    discrete_specs.append(
        (
            "discrete_claimed_M_mismatch",
            discrete_fixture(
                "discrete_claimed_M_mismatch", 1, 2, [[0]], "claimed_M mismatch."
            ),
            ["claimed_M"],
        )
    )
    dkind = discrete_fixture("discrete_wrong_kind", 1, 1, [[0]])
    dkind["kind"] = "continuous_torus"
    discrete_specs.append(("discrete_wrong_kind", dkind, ["kind"]))
    discrete_specs.append(
        (
            "discrete_point_wrong_length",
            discrete_fixture(
                "discrete_point_wrong_length", 2, 1, [[1]], "Point length 1 != d=2."
            ),
            ["length"],
        )
    )

    results = []
    with tempfile.TemporaryDirectory(prefix="lq-p3-w04-neg-", dir="/tmp") as td:
        tmpdir = Path(td)
        for kind_label, specs, script, input_kind in [
            ("torus_to_discrete", torus_specs, "torus_to_discrete.py", "torus"),
            ("discrete_to_torus", discrete_specs, "discrete_to_torus.py", "discrete"),
        ]:
            for wid, obj, matches in specs:
                fixture_path = NEG_FIX / f"{wid}.json"
                ec.write_json(fixture_path, obj)
                out_path = tmpdir / f"{wid}.out.json"
                report_path = NEG_REPORTS / f"{wid}.report.json"
                proc = run_cli(
                    script,
                    [
                        "--input",
                        str(fixture_path),
                        "--output",
                        str(out_path),
                        "--report",
                        str(report_path),
                    ],
                )
                rep = json.loads(report_path.read_text()) if report_path.exists() else {}
                err = rep.get("error", proc.stderr.strip())
                matched = all(m in err for m in matches)
                accepted = bool(rep.get("accepted", None))
                rejected = proc.returncode == 1 and accepted is False and not out_path.exists()
                results.append(
                    {
                        "id": wid,
                        "direction": kind_label,
                        "input_kind": input_kind,
                        "fixture": rel(fixture_path),
                        "report": rel(report_path),
                        "expected_match_substrings": matches,
                        "exit_code": proc.returncode,
                        "accepted_flag_in_report": accepted,
                        "rejected": bool(rejected),
                        "output_file_written": out_path.exists(),
                        "error": err,
                        "error_details": rep.get("details", {}),
                        "matched": bool(matched),
                        "pass": bool(rejected and matched),
                    }
                )

    # Positive controls through the real CLIs.
    pos = []
    torus_obj = ec.make_torus_witness(
        "pos-torus-d1-M3",
        1,
        [(Fraction(0),), (Fraction(1),), (Fraction(5, 2),)],
        source={
            "pod": "pod3_blowup",
            "agent": AGENT,
            "method": "positive control: 1D torus packing {0,1,5/2}",
        },
        notes="Exact tight 1D packing with min torus distance 1.",
    )
    tfix = POS_FIX / "torus-d1-M3.json"
    ec.write_json(tfix, torus_obj)
    tout = POS_FIX / "torus-d1-M3.floor.json"
    trep = POS_REPORTS / "torus-d1-M3.report.json"
    proc = run_cli(
        "torus_to_discrete.py",
        ["--input", str(tfix), "--output", str(tout), "--report", str(trep)],
    )
    rep = json.loads(trep.read_text()) if trep.exists() else {}
    out_obj = json.loads(tout.read_text()) if tout.exists() else {}
    pos.append(
        {
            "id": "positive_torus_d1_M3",
            "direction": "torus_to_discrete",
            "exit_code": proc.returncode,
            "report": rel(trep),
            "output": rel(tout),
            "torus_min_cyclic_linf": rep.get("min_cyclic_linf_torus"),
            "discrete_min_cyclic_linf": rep.get("min_cyclic_linf_discrete"),
            "output_points": out_obj.get("points"),
            "expected_output_points": [[0], [2], [5]],
            "output_sha256": rep.get("output_sha256"),
            "pass": bool(
                proc.returncode == 0
                and rep.get("accepted") is True
                and rep.get("min_cyclic_linf_torus") == "1"
                and rep.get("min_cyclic_linf_discrete") == "2"
                and out_obj.get("points") == [[0], [2], [5]]
            ),
        }
    )

    disc_obj = ec.make_discrete_witness(
        "pos-discrete-d1-M3",
        1,
        [(0,), (2,), (5,)],
        source={
            "pod": "pod3_blowup",
            "agent": AGENT,
            "method": "positive control: Z7 1D independent set {0,2,5}",
        },
        notes="Exact tight 1D independent set with min discrete distance 2.",
    )
    dfix = POS_FIX / "discrete-d1-M3.json"
    ec.write_json(dfix, disc_obj)
    dout = POS_FIX / "discrete-d1-M3.torus.json"
    drep = POS_REPORTS / "discrete-d1-M3.report.json"
    proc = run_cli(
        "discrete_to_torus.py",
        ["--input", str(dfix), "--output", str(dout), "--report", str(drep)],
    )
    rep = json.loads(drep.read_text()) if drep.exists() else {}
    out_obj = json.loads(dout.read_text()) if dout.exists() else {}
    pos.append(
        {
            "id": "positive_discrete_d1_M3",
            "direction": "discrete_to_torus",
            "exit_code": proc.returncode,
            "report": rel(drep),
            "output": rel(dout),
            "discrete_min_cyclic_linf": rep.get("min_cyclic_linf_discrete"),
            "torus_min_cyclic_linf": rep.get("min_cyclic_linf_torus"),
            "output_points": out_obj.get("points"),
            "expected_output_points": [["0"], ["1"], ["5/2"]],
            "output_sha256": rep.get("output_sha256"),
            "pass": bool(
                proc.returncode == 0
                and rep.get("accepted") is True
                and rep.get("min_cyclic_linf_discrete") == "2"
                and rep.get("min_cyclic_linf_torus") == "1"
                and out_obj.get("points") == [["0"], ["1"], ["5/2"]]
            ),
        }
    )

    return {
        "negative_tests": results,
        "positive_controls": pos,
        "negative_total": len(results),
        "negative_rejected_and_matched": sum(1 for r in results if r["pass"]),
        "positive_total": len(pos),
        "positive_passed": sum(1 for r in pos if r["pass"]),
    }


# ---------------------------------------------------------------------------
# 3. seeds: materialize, round-trip through both CLIs
# ---------------------------------------------------------------------------

SEED_SPECS = [
    ("d4_M108", 4, 108),
    ("d5_M367", 5, 367),
    ("d6_M1118", 6, 1118),
    ("d7_M3686", 7, 3686),
    ("d8_M12143", 8, 12143),
]


def load_seed(name, d):
    path = SEEDS / f"{name}.txt"
    raw = path.read_bytes()
    pts = []
    for line in raw.decode("utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != d:
            raise AssertionError(f"{path}: bad coordinate count {len(parts)} != {d}")
        pts.append(tuple(int(x) for x in parts))
    return path, raw, pts


def seed_section():
    entries = []
    materialized = []
    seed_cache = {}
    for name, d, M in SEED_SPECS:
        print(f"[seed] {name}", flush=True)
        seed_path, seed_raw, seed_pts = load_seed(name, d)
        seed_sha = ec.sha256_bytes(seed_raw)
        assert len(seed_pts) == M, (name, len(seed_pts), M)
        seed_cache[name] = {
            "d": d,
            "M": M,
            "points": seed_pts,
            "seed_sha": seed_sha,
            "seed_path": seed_path,
        }
        # (i) materialize seed copy as a strict discrete_z7 witness
        seed_wid_id = f"{AGENT}-seed-discrete-d{d}-M{M}-v1"
        seed_obj = ec.make_discrete_witness(
            seed_wid_id,
            d,
            seed_pts,
            source={
                "pod": "pod3_blowup",
                "agent": AGENT,
                "method": "exact copy of read-only campaign seed for floor/reverse-lift round-trip test",
                "seed_file": f"seeds/{name}.txt",
                "seed_sha256": seed_sha,
            },
            notes=(
                "Read-only campaign seed copied into WITNESS_FORMAT discrete_z7 "
                "form; starting record, NOT a new record and below certified baseline."
            ),
        )
        seed_witness_path = BASE / f"{AGENT}-discrete_z7-d{d}-M{M}-v1.json"
        ec.write_json(seed_witness_path, seed_obj)
        seed_ver = ec.parse_discrete_witness(seed_obj)
        seed_rep = seed_ver["report"]
        materialized.append(
            {
                "path": rel(seed_witness_path),
                "witness_id": seed_wid_id,
                "sha256": ec.sha256_file(seed_witness_path),
                "d": d,
                "M": M,
                "kind": "discrete_z7",
                "role": "seed_copy",
            }
        )

        # (ii) CLI: discrete -> torus (reverse lift L(a)=a/2)
        torus_path = BASE / f"{AGENT}-continuous_torus-d{d}-M{M}-v1.json"
        torus_wid_id = f"{AGENT}-reverselift-torus-d{d}-M{M}-v1"
        rev_report_path = REPORTS / f"reverselift-d{d}-M{M}.report.json"
        proc_rev = run_cli(
            "discrete_to_torus.py",
            [
                "--input",
                str(seed_witness_path),
                "--output",
                str(torus_path),
                "--report",
                str(rev_report_path),
                "--witness-id",
                torus_wid_id,
            ],
        )
        assert proc_rev.returncode == 0, (name, proc_rev.stderr)
        rev_rep = json.loads(rev_report_path.read_text())
        torus_sha = ec.sha256_file(torus_path)
        materialized.append(
            {
                "path": rel(torus_path),
                "witness_id": torus_wid_id,
                "sha256": torus_sha,
                "d": d,
                "M": M,
                "kind": "continuous_torus",
                "role": "reverse_lift_torus",
            }
        )

        # (iii) CLI: torus -> discrete (floor(2x) lift), back-lift
        back_path = BASE / f"{AGENT}-discrete_z7-d{d}-M{M}-v2.json"
        back_wid_id = f"{AGENT}-floorlift-discrete-d{d}-M{M}-v1"
        back_report_path = REPORTS / f"floorback-d{d}-M{M}.report.json"
        proc_back = run_cli(
            "torus_to_discrete.py",
            [
                "--input",
                str(torus_path),
                "--output",
                str(back_path),
                "--report",
                str(back_report_path),
                "--witness-id",
                back_wid_id,
            ],
        )
        assert proc_back.returncode == 0, (name, proc_back.stderr)
        back_rep = json.loads(back_report_path.read_text())
        back_obj = json.loads(back_path.read_text())
        back_pts = [tuple(int(x) for x in p) for p in back_obj["points"]]
        materialized.append(
            {
                "path": rel(back_path),
                "witness_id": back_wid_id,
                "sha256": ec.sha256_file(back_path),
                "d": d,
                "M": M,
                "kind": "discrete_z7",
                "role": "floor_back_lift",
            }
        )

        identical_order = back_pts == list(seed_pts)
        as_set = set(back_pts) == set(seed_pts) and len(set(back_pts)) == M
        entry = {
            "seed": name,
            "d": d,
            "M": M,
            "seed_file": rel(seed_path),
            "seed_sha256": seed_sha,
            "beats_baseline_exact": bool(beats_baseline(M, d)),
            "seed_witness": {
                "path": rel(seed_witness_path),
                "witness_id": seed_wid_id,
                "sha256": ec.sha256_file(seed_witness_path),
                "verification": seed_rep,
            },
            "reverse_lift_torus": {
                "path": rel(torus_path),
                "witness_id": torus_wid_id,
                "sha256": torus_sha,
                "cli_report_path": rel(rev_report_path),
                "cli_exit_code": proc_rev.returncode,
                "verification": rev_rep["output_torus_verification"],
                "relation_torus_min_equals_discrete_min_over_2": rev_rep[
                    "relation_torus_min_equals_discrete_min_over_2"
                ],
                "section_ok": rev_rep[
                    "section_floor_of_reverse_lift_equals_input"
                ],
            },
            "floor_back_lift": {
                "path": rel(back_path),
                "witness_id": back_wid_id,
                "sha256": ec.sha256_file(back_path),
                "cli_report_path": rel(back_report_path),
                "cli_exit_code": proc_back.returncode,
                "verification": back_rep["output_discrete_verification"],
                "relation_torus_ge_1_implies_discrete_ge_2": back_rep[
                    "relation_torus_ge_1_implies_discrete_ge_2"
                ],
            },
            "roundtrip_floor_of_reverse_equals_seed_identical_order": bool(
                identical_order
            ),
            "roundtrip_floor_of_reverse_equals_seed_as_set": bool(as_set),
            "torus_min_cyclic_linf": rev_rep["output_torus_verification"][
                "min_cyclic_linf"
            ],
            "discrete_min_cyclic_linf": back_rep["output_discrete_verification"][
                "min_cyclic_linf_discrete"
            ],
            "both_seed_checks_passed": bool(
                seed_rep["method_1_box_packing_bitmap"]["passed"]
                and seed_rep["method_2_forbidden_chebyshev_ball"]["passed"]
            ),
            "pass": bool(
                identical_order
                and as_set
                and seed_rep["method_1_box_packing_bitmap"]["passed"]
                and seed_rep["method_2_forbidden_chebyshev_ball"]["passed"]
                and rev_rep["relation_torus_min_equals_discrete_min_over_2"]
                and rev_rep["section_floor_of_reverse_lift_equals_input"]
                and back_rep["relation_torus_ge_1_implies_discrete_ge_2"]
                and back_rep["output_discrete_verification"][
                    "method_1_box_packing_bitmap"
                ]["passed"]
                and back_rep["output_discrete_verification"][
                    "method_2_forbidden_chebyshev_ball"
                ]["passed"]
            ),
        }
        entries.append(entry)

    # Extra materialized non-half-integer witness: d5 reverse-lift translated by 1/7.
    c = seed_cache["d5_M367"]
    d5_torus_path = BASE / f"{AGENT}-continuous_torus-d5-M367-v1.json"
    d5_torus_sha = ec.sha256_file(d5_torus_path)
    t = Fraction(1, 7)
    base_pts = ec.half_lift_points(c["points"])
    trans_pts = tuple(ec.torus_translate_point(p, t) for p in base_pts)
    trans_wid_id = f"{AGENT}-translated-torus-d5-M367-v1"
    trans_obj = ec.make_torus_witness(
        trans_wid_id,
        5,
        trans_pts,
        source={
            "pod": "pod3_blowup",
            "agent": AGENT,
            "method": "exact cyclic translation t=1/7 of reverse-lift torus d5 witness",
            "script": "run_tests.py",
            "input_witness_id": f"{AGENT}-reverselift-torus-d5-M367-v1",
            "input_sha256": d5_torus_sha,
        },
        notes=(
            "Exact rational torus packing with non-half-integer coordinates "
            "(denominators 14); rotation preserves cyclic distances; "
            "floor(2x) image equals the d5 seed code (shift floor(2/7)=0)."
        ),
    )
    trans_path = BASE / f"{AGENT}-continuous_torus-d5-M367-v2.json"
    ec.write_json(trans_path, trans_obj)
    trans_disc_path = BASE / f"{AGENT}-discrete_z7-d5-M367-v3.json"
    trans_disc_id = f"{AGENT}-translated-floorlift-discrete-d5-M367-v1"
    trans_report_path = REPORTS / "translated-d5-t1_7.report.json"
    proc_tr = run_cli(
        "torus_to_discrete.py",
        [
            "--input",
            str(trans_path),
            "--output",
            str(trans_disc_path),
            "--report",
            str(trans_report_path),
            "--witness-id",
            trans_disc_id,
        ],
    )
    assert proc_tr.returncode == 0, proc_tr.stderr
    tr_rep = json.loads(trans_report_path.read_text())
    tr_disc_obj = json.loads(trans_disc_path.read_text())
    tr_back_pts = [tuple(int(x) for x in p) for p in tr_disc_obj["points"]]
    materialized.append(
        {
            "path": rel(trans_path),
            "witness_id": trans_wid_id,
            "sha256": ec.sha256_file(trans_path),
            "d": 5,
            "M": 367,
            "kind": "continuous_torus",
            "role": "translated_torus_t_1_7",
        }
    )
    materialized.append(
        {
            "path": rel(trans_disc_path),
            "witness_id": trans_disc_id,
            "sha256": ec.sha256_file(trans_disc_path),
            "d": 5,
            "M": 367,
            "kind": "discrete_z7",
            "role": "translated_floor_lift_t_1_7",
        }
    )
    translated_materialized = {
        "torus_path": rel(trans_path),
        "torus_witness_id": trans_wid_id,
        "torus_sha256": ec.sha256_file(trans_path),
        "torus_verification": tr_rep["input_torus_verification"],
        "discrete_path": rel(trans_disc_path),
        "discrete_witness_id": trans_disc_id,
        "discrete_sha256": ec.sha256_file(trans_disc_path),
        "discrete_verification": tr_rep["output_discrete_verification"],
        "cli_report_path": rel(trans_report_path),
        "translation": "1/7",
        "min_cyclic_linf_torus": tr_rep["min_cyclic_linf_torus"],
        "min_cyclic_linf_discrete": tr_rep["min_cyclic_linf_discrete"],
        "floor_image_equals_seed_d5": bool(tr_back_pts == list(c["points"])),
        "pass": bool(
            proc_tr.returncode == 0
            and tr_back_pts == list(c["points"])
            and tr_rep["min_cyclic_linf_torus"] == "1"
            and tr_rep["min_cyclic_linf_discrete"] == "2"
        ),
    }

    return entries, materialized, seed_cache, translated_materialized


# ---------------------------------------------------------------------------
# 4. translations of all seed packings
# ---------------------------------------------------------------------------

TRANSLATIONS = [
    "1/2",
    "1/7",
    "7/4",
    "1/1000",
    "1/3",
    "5/7",
    "41/12",
    "3499/1000",
]


def translation_section(seed_cache):
    records = []
    all_ok = True
    for name, d, M in SEED_SPECS:
        c = seed_cache[name]
        seed_pts = c["points"]
        base_torus = ec.half_lift_points(seed_pts)
        value_grid = [Fraction(a, 2) for a in range(7)]
        for ts in TRANSLATIONS:
            t = Fraction(ts)
            shift = (2 * t).numerator // (2 * t).denominator  # floor(2t) in 0..6
            mapped_vals = {v: ec.torus_add_coord(v, t) for v in value_grid}
            iso_ok = True
            iso_bad = None
            min_after_grid = None
            for a in value_grid:
                for b in value_grid:
                    before = ec.torus_coord_distance(a, b)
                    after = ec.torus_coord_distance(mapped_vals[a], mapped_vals[b])
                    if before != after:
                        iso_ok = False
                        iso_bad = [sfrac(a), sfrac(b), sfrac(before), sfrac(after)]
                    if a != b and (min_after_grid is None or after < min_after_grid):
                        min_after_grid = after
            y_pts = tuple(ec.torus_translate_point(p, t) for p in base_torus)
            range_ok = all(0 <= x < HALF for p in y_pts for x in p)
            image = ec.floor2_points(y_pts)
            expected = tuple(
                tuple((z + shift) % 7 for z in p) for p in seed_pts
            )
            formula_ok = image == expected
            distinct_count = len(set(image))
            collisions = M - distinct_count
            image_ok = bool(distinct_count == M)
            dr = ec.discrete_points_report(image, d)
            box_ok = dr["method_1_box_packing_bitmap"]["passed"]
            ball_ok = dr["method_2_forbidden_chebyshev_ball"]["passed"]
            min_disc = dr["min_cyclic_linf_discrete"]
            rec_ok = bool(
                iso_ok
                and iso_bad is None
                and range_ok
                and formula_ok
                and image_ok
                and collisions == 0
                and box_ok
                and ball_ok
                and str(min_disc) == "2"
                and min_after_grid == Fraction(1, 2)
            )
            all_ok = all_ok and rec_ok
            records.append(
                {
                    "seed": name,
                    "d": d,
                    "M": M,
                    "translation_t": ts,
                    "floor_2t_shift_s": int(shift),
                    "translated_coordinates_range_ok": bool(range_ok),
                    "min_coordinate_distance_on_value_grid_after_translation": sfrac(
                        min_after_grid
                    ),
                    "isometry_all_49_value_pairs_exact": bool(iso_ok),
                    "isometry_bad_pair": iso_bad,
                    "floor_image_size": int(distinct_count),
                    "floor_image_collisions": int(collisions),
                    "floor_image_injective": bool(image_ok),
                    "floor_image_equals_seed_shifted_by_s_mod7": bool(formula_ok),
                    "discrete_box_packing_passed": bool(box_ok),
                    "discrete_forbidden_ball_passed": bool(ball_ok),
                    "discrete_min_cyclic_linf": min_disc,
                    "floor_image_sha256_canonical": points_hash(image),
                    "pass": rec_ok,
                }
            )
    return {
        "translations_tested": TRANSLATIONS,
        "records": records,
        "total_cases": len(records),
        "passed_cases": sum(1 for r in records if r["pass"]),
        "total_collisions": sum(r["floor_image_collisions"] for r in records),
        "all_ok": bool(all_ok),
    }


# ---------------------------------------------------------------------------
# 5. perturbations / boundary stress tests
# ---------------------------------------------------------------------------

def perturbation_section():
    out = {}

    # Tight 9-point product packing {0,1,2}^2 in the 2D torus.
    grid_pts = tuple(
        (Fraction(a), Fraction(b)) for a in (0, 1, 2) for b in (0, 1, 2)
    )
    gmin, gpair = exact_torus_min(grid_pts)
    g_image = ec.floor2_points(grid_pts)
    g_report = ec.discrete_points_report(g_image, 2)
    out["tight_grid_d2"] = {
        "description": "product packing {0,1,2}^2 (9 points) in (R/(7/2)Z)^2",
        "points": [[sfrac(x), sfrac(y)] for x, y in grid_pts],
        "M": 9,
        "min_torus_distance": sfrac(gmin),
        "minimizing_pair": gpair,
        "floor_image": [[int(a), int(b)] for a, b in g_image],
        "floor_image_distinct_size": len(set(g_image)),
        "discrete_box_packing_passed": g_report["method_1_box_packing_bitmap"][
            "passed"
        ],
        "discrete_forbidden_ball_passed": g_report[
            "method_2_forbidden_chebyshev_ball"
        ]["passed"],
        "discrete_min_cyclic_linf": g_report["min_cyclic_linf_discrete"],
        "pass": bool(
            gmin == 1
            and len(set(g_image)) == 9
            and g_report["method_1_box_packing_bitmap"]["passed"]
            and g_report["method_2_forbidden_chebyshev_ball"]["passed"]
            and g_report["min_cyclic_linf_discrete"] == "2"
        ),
    }

    # Single-coordinate perturbations by eps = 1/1000 (all 9*2*2 = 36).
    eps = Fraction(1, 1000)
    feasible = []
    infeasible = []
    for idx, p in enumerate(grid_pts):
        for c in range(2):
            for delta in (eps, -eps):
                q = list(p)
                q[c] = torus_shift_coord(q[c], delta)
                newset = list(grid_pts)
                newset[idx] = tuple(q)
                newset = tuple(newset)
                mn, pair = exact_torus_min(newset)
                base_rec = {
                    "point_index": idx,
                    "original_point": [sfrac(x) for x in p],
                    "coordinate": c,
                    "delta": sfrac(delta),
                    "new_coordinate": sfrac(q[c]),
                    "feasible": bool(mn >= 1),
                    "min_torus_distance": sfrac(mn),
                }
                if mn >= 1:
                    image = ec.floor2_points(newset)
                    dr = ec.discrete_points_report(image, 2)
                    rec = dict(base_rec)
                    rec.update(
                        {
                            "floor_image": [[int(a), int(b)] for a, b in image],
                            "floor_image_distinct": len(set(image)) == 9,
                            "discrete_box_packing_passed": dr[
                                "method_1_box_packing_bitmap"
                            ]["passed"],
                            "discrete_forbidden_ball_passed": dr[
                                "method_2_forbidden_chebyshev_ball"
                            ]["passed"],
                            "discrete_min_cyclic_linf": dr[
                                "min_cyclic_linf_discrete"
                            ],
                            "floor_image_changed": bool(
                                image[idx] != g_image[idx]
                            ),
                        }
                    )
                    feasible.append(rec)
                else:
                    rec = dict(base_rec)
                    rec["violating_pair"] = pair
                    rec["violating_pair_points"] = [
                        [sfrac(x) for x in newset[pair[0]]],
                        [sfrac(x) for x in newset[pair[1]]],
                    ]
                    infeasible.append(rec)

    feas_ok = all(
        r["floor_image_distinct"]
        and r["discrete_box_packing_passed"]
        and r["discrete_forbidden_ball_passed"]
        and str(r["discrete_min_cyclic_linf"]) == "2"
        for r in feasible
    )
    out["single_coordinate_perturbations_eps_1_1000"] = {
        "epsilon": "1/1000",
        "total_perturbations": len(feasible) + len(infeasible),
        "feasible_count": len(feasible),
        "infeasible_count": len(infeasible),
        "feasible_cases": feasible,
        "infeasible_cases": infeasible,
        "all_feasible_images_independent": bool(feas_ok),
        "pass": bool(feas_ok and len(feasible) + len(infeasible) == 36),
    }

    # Boundary sequence: move coordinate 0 of point (2,2) by deltas crossing
    # the exact floor jump at x=5/2 and the packing wall at delta=1/2.
    idx22 = grid_pts.index((Fraction(2), Fraction(2)))
    expected = [
        ("1/1000", True, False),
        ("1/4", True, False),
        ("49/100", True, False),
        ("1/2", True, True),
        ("51/100", False, None),
        ("1", False, None),
    ]
    seq = []
    seq_ok = True
    for ds, exp_feas, exp_changed in expected:
        delta = Fraction(ds)
        newx = ec.torus_add_coord(Fraction(2), delta)
        newpt = (newx, Fraction(2))
        newset = list(grid_pts)
        newset[idx22] = newpt
        newset = tuple(newset)
        mn, pair = exact_torus_min(newset)
        feas = bool(mn >= 1)
        rec = {
            "delta": ds,
            "new_coordinate": sfrac(newx),
            "feasible": feas,
            "min_torus_distance": sfrac(mn),
            "expected_feasible": bool(exp_feas),
        }
        if feas:
            image = ec.floor2_points(newset)
            dr = ec.discrete_points_report(image, 2)
            changed = bool(image[idx22] != g_image[idx22])
            rec.update(
                {
                    "floor_image": [[int(a), int(b)] for a, b in image],
                    "floor_image_at_moved_point": [int(a) for a in image[idx22]],
                    "floor_image_changed": changed,
                    "floor_image_distinct": len(set(image)) == 9,
                    "discrete_box_packing_passed": dr[
                        "method_1_box_packing_bitmap"
                    ]["passed"],
                    "discrete_forbidden_ball_passed": dr[
                        "method_2_forbidden_chebyshev_ball"
                    ]["passed"],
                    "discrete_min_cyclic_linf": dr[
                        "min_cyclic_linf_discrete"
                    ],
                    "expected_floor_changed": exp_changed,
                }
            )
            rec_ok = bool(
                feas == exp_feas
                and changed == exp_changed
                and rec["floor_image_distinct"]
                and rec["discrete_box_packing_passed"]
                and rec["discrete_forbidden_ball_passed"]
                and str(rec["discrete_min_cyclic_linf"]) == "2"
            )
        else:
            rec["violating_pair"] = pair
            rec["violating_pair_points"] = [
                [sfrac(x) for x in newset[pair[0]]],
                [sfrac(x) for x in newset[pair[1]]],
            ]
            rec_ok = bool(feas == exp_feas)
        rec["pass"] = rec_ok
        seq_ok = seq_ok and rec_ok
        seq.append(rec)
    out["boundary_sequence_at_2_2_coord0"] = {
        "description": (
            "move coordinate 0 of (2,2) to 2+delta; exact floor jump at "
            "delta=1/2 (2x=5); packing wall at delta=1/2 (distance to 0 is "
            "7/2-(2+delta), which is <1 for delta>1/2)"
        ),
        "cases": seq,
        "pass": bool(seq_ok),
    }

    # 1D exact boundary family {0, 1+delta, 5/2}.
    base1 = ((Fraction(0),), (Fraction(1),), (Fraction(5, 2),))
    expected1 = [
        ("1/1000", True, False),
        ("1/2", True, True),
        ("51/100", False, None),
        ("-1/1000", False, None),
    ]
    fam = []
    fam_ok = True
    base_img = ec.floor2_points(base1)
    for ds, exp_feas, exp_changed in expected1:
        delta = Fraction(ds)
        newx = Fraction(1) + delta  # stays in (0, 7/2) for these deltas
        newset = ((Fraction(0),), (newx,), (Fraction(5, 2),))
        mn, pair = exact_torus_min(newset)
        feas = bool(mn >= 1)
        rec = {
            "delta": ds,
            "x_second_point": sfrac(newx),
            "feasible": feas,
            "min_torus_distance": sfrac(mn),
            "expected_feasible": bool(exp_feas),
            "violating_pair": pair if not feas else None,
        }
        if feas:
            image = ec.floor2_points(newset)
            dr = ec.discrete_points_report(image, 1)
            changed = bool(image[1] != base_img[1])
            rec.update(
                {
                    "floor_image": [[int(a)] for a in [p[0] for p in image]],
                    "floor_image_changed": changed,
                    "expected_floor_changed": exp_changed,
                    "discrete_box_packing_passed": dr[
                        "method_1_box_packing_bitmap"
                    ]["passed"],
                    "discrete_forbidden_ball_passed": dr[
                        "method_2_forbidden_chebyshev_ball"
                    ]["passed"],
                    "discrete_min_cyclic_linf": dr[
                        "min_cyclic_linf_discrete"
                    ],
                }
            )
            rec_ok = bool(
                feas == exp_feas
                and changed == exp_changed
                and rec["discrete_box_packing_passed"]
                and rec["discrete_forbidden_ball_passed"]
                and str(rec["discrete_min_cyclic_linf"]) == "2"
            )
        else:
            rec_ok = bool(feas == exp_feas)
        rec["pass"] = rec_ok
        fam_ok = fam_ok and rec_ok
        fam.append(rec)
    out["d1_boundary_family_0_1plusdelta_5over2"] = {
        "cases": fam,
        "pass": bool(fam_ok),
    }

    out["all_ok"] = bool(
        out["tight_grid_d2"]["pass"]
        and out["single_coordinate_perturbations_eps_1_1000"]["pass"]
        and out["boundary_sequence_at_2_2_coord0"]["pass"]
        and out["d1_boundary_family_0_1plusdelta_5over2"]["pass"]
    )
    return out


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    print("== theorem / boundary checks ==", flush=True)
    theorem = theorem_section()
    print("== negative / positive CLI tests ==", flush=True)
    negpos = negative_and_positive_tests()
    print("== seeds: materialize + CLI round trips ==", flush=True)
    seed_entries, materialized, seed_cache, translated_materialized = seed_section()
    print("== translations ==", flush=True)
    translations = translation_section(seed_cache)
    print("== perturbations ==", flush=True)
    perturbations = perturbation_section()

    th_ok = bool(
        theorem["theorem_1_floor_lemma_1d_exhaustive"]["pass"]
        and theorem["boundary_pairs"]["all_ok"]
        and theorem["reverse_lift_identity_table"]["all_ok"]
        and theorem["reverse_lift_section_table"]["all_ok"]
    )
    seeds_ok = all(e["pass"] for e in seed_entries) and translated_materialized["pass"]
    neg_ok = bool(
        negpos["negative_rejected_and_matched"] == negpos["negative_total"]
        and negpos["positive_passed"] == negpos["positive_total"]
    )
    all_pass = bool(
        th_ok
        and seeds_ok
        and neg_ok
        and translations["all_ok"]
        and perturbations["all_ok"]
    )

    tests = {
        "agent": AGENT,
        "pod": "pod3_blowup",
        "timeline_tree": "tree-cf3b9aaf4be9b9c1",
        "tasks": "lq-pod3",
        "shared_task": "task-24",
        "claim": (
            "The map T(x)_i=floor(2*x_i) mod 7 sends every exact rational "
            "continuous-torus packing in (R/(7/2)Z)^d (cyclic L-infinity >= 1) "
            "to a Z7^d independent set (cyclic L-infinity >= 2) of the same "
            "cardinality, injectively; L(a)_i=a_i/2 is an exact isometric "
            "section with T o L = id. Hence the finite-d achievable sizes and "
            "asymptotic rates of the two problems coincide exactly."
        ),
        "environment": {
            "pinned_python": "/opt/homebrew/opt/python@3.15/bin/python3",
            "python_version": platform.python_version(),
            "python_executable": sys.executable,
            "numpy_version": np.__version__,
            "CUDA_VISIBLE_DEVICES": "",
            "flags": "-B -W error",
        },
        "baseline": {
            "fraction": f"{BASELINE_NUM}/{BASELINE_DEN}",
            "decimal": "3.2588407547461085",
            "exact_beat_condition": "M * 10^(16*d) > 32588407547461085^d",
        },
        "sections": {
            "theorem_and_boundary": theorem,
            "negative_and_positive_cli_tests": negpos,
            "seeds_and_roundtrips": {
                "entries": seed_entries,
                "materialized_translated_d5_t_1_7": translated_materialized,
                "all_passed": bool(seeds_ok),
            },
            "translations": translations,
            "perturbations": perturbations,
        },
        "summary": {
            "theorem_grid_values_tested": theorem[
                "theorem_1_floor_lemma_1d_exhaustive"
            ]["values_tested_count"],
            "theorem_grid_feasible_pairs_tested": theorem[
                "theorem_1_floor_lemma_1d_exhaustive"
            ]["feasible_pairs_tested"],
            "theorem_grid_violations": len(
                theorem["theorem_1_floor_lemma_1d_exhaustive"]["violations"]
            ),
            "boundary_pairs_all_ok": theorem["boundary_pairs"]["all_ok"],
            "seed_roundtrips_passed": sum(1 for e in seed_entries if e["pass"]),
            "seed_roundtrips_total": len(seed_entries),
            "materialized_translated_d5_pass": translated_materialized["pass"],
            "translation_cases": translations["total_cases"],
            "translation_cases_passed": translations["passed_cases"],
            "translation_total_collisions": translations["total_collisions"],
            "perturbations_all_ok": perturbations["all_ok"],
            "negative_tests_total": negpos["negative_total"],
            "negative_tests_rejected_and_matched": negpos[
                "negative_rejected_and_matched"
            ],
            "positive_controls_total": negpos["positive_total"],
            "positive_controls_passed": negpos["positive_passed"],
            "all_checks_passed": all_pass,
        },
        "materialized_witnesses": materialized,
    }
    ec.write_json(BASE / "tests.json", tests)
    print(
        "SUMMARY all_checks_passed=%s negatives=%d/%d translations=%d/%d "
        "seeds=%d/%d"
        % (
            all_pass,
            negpos["negative_rejected_and_matched"],
            negpos["negative_total"],
            translations["passed_cases"],
            translations["total_cases"],
            sum(1 for e in seed_entries if e["pass"]),
            len(seed_entries),
        ),
        flush=True,
    )
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
