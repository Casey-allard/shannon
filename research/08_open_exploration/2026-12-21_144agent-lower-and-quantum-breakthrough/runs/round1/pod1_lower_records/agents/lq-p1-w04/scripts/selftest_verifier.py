#!/usr/bin/env python3
"""Self-test of scripts/verify_witness.py: good fixture passes, conflict fixture fails."""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)


def main():
    sol_path = os.path.join(AGENT, "outputs", "d3_allcuts_v2_solution.json")
    with open(sol_path, "r", encoding="utf-8") as f:
        sol = json.load(f)
    pts = sol["points"]
    tmp = os.path.join(AGENT, "tmp")
    os.makedirs(tmp, exist_ok=True)

    good = {
        "witness_id": "lq-p1-w04-selftest-good-d3-M33",
        "kind": "discrete_z7", "d": 3, "claimed_M": len(pts), "points": pts,
        "source": {"pod": "pod1_lower_records", "agent": "lq-p1-w04",
                   "method": "selftest: recovered HiGHS Optimal d=3 solution"},
        "notes": "Self-test fixture only; NOT a record claim.",
    }
    # Add a point that conflicts with pts[0]: cyclic +1 in every coordinate
    bad_pt = [(pts[0][i] + 1) % 7 for i in range(3)]
    bad_pts = pts + [bad_pt]
    bad = {
        "witness_id": "lq-p1-w04-selftest-bad-d3-M34",
        "kind": "discrete_z7", "d": 3, "claimed_M": len(bad_pts), "points": bad_pts,
        "source": {"pod": "pod1_lower_records", "agent": "lq-p1-w04",
                   "method": "selftest: deliberately corrupted fixture"},
        "notes": "Self-test fixture with one inserted near-conflict; must FAIL.",
    }
    gp = os.path.join(tmp, "selftest_good.json")
    bp = os.path.join(tmp, "selftest_bad.json")
    with open(gp, "w", encoding="utf-8") as f:
        json.dump(good, f, indent=2)
    with open(bp, "w", encoding="utf-8") as f:
        json.dump(bad, f, indent=2)

    def run_cli(path, report_name):
        rep = os.path.join(tmp, report_name)
        p = subprocess.run(
            [sys.executable, "-B", "-W", "error",
             os.path.join(HERE, "verify_witness.py"), path, "--out", rep],
            capture_output=True, text=True,
        )
        with open(rep, "r", encoding="utf-8") as f:
            r = json.load(f)
        return p.returncode, r

    good_rc, good_r = run_cli(gp, "selftest_good_report.json")
    bad_rc, bad_r = run_cli(bp, "selftest_bad_report.json")
    out = {
        "purpose": "verifier self-test: passing and intentionally bad fixtures",
        "good_fixture": {
            "cli_exit_code": good_rc,
            "reported_pass": good_r.get("pass"),
            "M": good_r.get("M"),
            "method_bitmask_pass": good_r.get("method_bitmask", {}).get("pass"),
            "method_pairs_pass": good_r.get("method_pairs", {}).get("pass"),
            "expected": "pass true, exit 0",
        },
        "bad_fixture_with_inserted_near_conflict": {
            "cli_exit_code": bad_rc,
            "reported_pass": bad_r.get("pass"),
            "M": bad_r.get("M"),
            "method_bitmask_pass": bad_r.get("method_bitmask", {}).get("pass"),
            "method_pairs_pass": bad_r.get("method_pairs", {}).get("pass"),
            "bitmask_first_conflict": bad_r.get("method_bitmask", {}).get("first_conflict"),
            "pairs_first_conflicts": bad_r.get("method_pairs", {}).get("first_conflicts"),
            "expected": "pass false, exit 1",
        },
        "inserted_bad_point": bad_pt,
        "conflicts_with": pts[0],
        "selftest_overall_pass": bool(
            good_rc == 0 and good_r.get("pass") is True
            and bad_rc == 1 and bad_r.get("pass") is False
        ),
    }
    out_path = os.path.join(AGENT, "outputs", "verifier_selftest.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps(out, indent=2, sort_keys=True))
    # clean temporary fixtures
    for p in (gp, bp, os.path.join(tmp, "selftest_good_report.json"),
              os.path.join(tmp, "selftest_bad_report.json")):
        if os.path.exists(p):
            os.remove(p)
    return 0 if out["selftest_overall_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
