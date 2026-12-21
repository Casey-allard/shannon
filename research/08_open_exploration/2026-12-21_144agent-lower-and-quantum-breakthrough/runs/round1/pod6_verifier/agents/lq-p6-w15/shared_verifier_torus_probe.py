#!/usr/bin/env python3
"""Read-only probe of the shared verifier's exact torus checks (w15).

Loads campaign-root checks/verify_lower_and_quantum.py as a module (never
modifies it) and:
  * runs all w15 boundary fixtures + malformed CLI fixtures through verify_torus;
  * cross-checks the shared Fraction and LCM-integer pairwise methods against
    each other and against the w15 sweep on randomised rational sets;
  * times shared Fraction pairwise, shared integer pairwise and w15 sweep/grid
    on valid d=14 and d=5 shifted-grid sets (CPU process_time_ns min);
  * demonstrates the LCM denominator growth risk of the shared integer path.

Writes shared_verifier_probe.json and shared_verifier_probe.md next to this
script.  Load/module-spy only: no return value of the shared verifier is used
as a record, and no shared file is touched.
"""
from __future__ import annotations

import importlib.util
import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rational_torus_checker as rtc  # noqa: E402
import selftest_and_bench as sb  # noqa: E402

CAMPAIGN = HERE.parents[4]
SHARED_PATH = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"


def load_shared():
    spec = importlib.util.spec_from_file_location("shared_verify_lq", SHARED_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def min_cpu_ns(fn, repeat):
    best = None
    result = None
    for _ in range(repeat):
        t0 = time.process_time_ns()
        result = fn()
        t1 = time.process_time_ns()
        dt = t1 - t0
        if best is None or dt < best:
            best = dt
    return result, best


def main():
    mod = load_shared()
    out = {
        "agent": "lq-p6-w15", "pod": "pod6_verifier",
        "shared_verifier": str(SHARED_PATH),
        "shared_sha256": mod.sha256_file(SHARED_PATH),
        "read_only_probe": True,
    }
    md = ["# w15 read-only probe of shared verifier torus checks", ""]

    # ---- 1. boundary fixtures through full shared verify_torus ----
    fixtures = sb.boundary_fixtures()
    boundary_rows = []
    boundary_agree = True
    for fx in fixtures:
        d = fx["d"]
        pts = fx["points"]
        w = sb.make_witness(d, pts, fx["name"])
        raw = json.dumps(w, sort_keys=True).encode("utf-8")
        res = mod.verify_torus(w, f"fixture:{fx['name']}", raw)
        expected_ok = fx["expected_ok"]
        agree = bool(res["ok"] == expected_ok and res["accepted"] == expected_ok)
        boundary_agree = boundary_agree and agree
        failed_checks = [c.get("name") for c in res["checks"] if not c.get("ok")]
        boundary_rows.append({
            "name": fx["name"], "d": d, "expected_ok": expected_ok,
            "shared_ok": res["ok"], "shared_accepted": res["accepted"],
            "agrees": agree, "failed_checks": failed_checks,
        })
    out["boundary_fixture_agreement"] = {
        "n": len(boundary_rows), "all_agree": boundary_agree, "rows": boundary_rows,
    }
    md.append(f"## Boundary fixtures via shared verify_torus: {len(boundary_rows)} checked, "
              f"all_agree={boundary_agree}")
    md.append("")

    # ---- 2. CLI fixtures through shared verify_torus ----
    cli = json.loads((HERE / "cli_evidence.json").read_text(encoding="utf-8"))
    expected_by_fixture = {}
    for row in cli["rows"]:
        expected_by_fixture[row["fixture"]] = (row["expected_ok"], row["expected_reason"])
    cli_rows = []
    cli_agree = True
    for path in sorted((HERE / "fixtures").glob("*.json")):
        stem = path.stem
        exp_ok, exp_reason = expected_by_fixture[stem]
        w = json.loads(path.read_text(encoding="utf-8"))
        raw = path.read_bytes()
        res = mod.verify_torus(w, f"cli:{stem}", raw)
        agree = bool(res["accepted"] == exp_ok and res["ok"] == exp_ok)
        cli_agree = cli_agree and agree
        failed_checks = [c.get("name") for c in res["checks"] if not c.get("ok")]
        cli_rows.append({
            "fixture": stem, "expected_ok": exp_ok, "expected_reason": exp_reason,
            "shared_ok": res["ok"], "shared_accepted": res["accepted"],
            "agrees": agree, "failed_checks": failed_checks,
        })
    out["cli_fixture_agreement"] = {
        "n": len(cli_rows), "all_agree": cli_agree, "rows": cli_rows,
    }
    md.append(f"## CLI fixtures via shared verify_torus: {len(cli_rows)} checked, "
              f"all_agree={cli_agree}")
    md.append("")

    # ---- 3. shared Fraction vs shared integer LCM vs w15 sweep on boundary + fuzz ----
    pair_rows = []
    pair_agree = True
    for fx in fixtures:
        d = fx["d"]
        parsed = tuple(tuple(p) for p in fx["points"])
        cf, pf = mod._torus_fraction_pairwise(parsed, d)
        ci, pi = mod._torus_integer_pairwise(parsed, d)
        rs = rtc.check_points(parsed, d, method="sweep")
        cs = not rs["ok"]
        expected_conflict = not fx["expected_ok"]
        ok = (cf == ci == cs == expected_conflict)
        # if no conflict, pairs should be None; if conflict, valid pair indices
        if cf:
            ok = ok and pf is not None and rtc.pair_is_conflict(parsed[pf[0]], parsed[pf[1]])
        if ci:
            ok = ok and pi is not None and rtc.pair_is_conflict(parsed[pi[0]], parsed[pi[1]])
        pair_agree = pair_agree and ok
        if not ok:
            pair_rows.append({"name": fx["name"], "cf": cf, "ci": ci, "cs": cs,
                              "expected": expected_conflict, "ok": ok})
    # random differential fuzz between the three implementations
    rng = random.Random(20261226)
    eps = Fraction(1, 10 ** 6)
    pool = [Fraction(0), eps, Fraction(1, 2), Fraction(999999, 1000000),
            Fraction(1), Fraction(1000001, 1000000), Fraction(3, 2),
            Fraction(7, 4), Fraction(2), Fraction(5, 2), Fraction(3),
            Fraction(7, 2) - eps, Fraction(1, 7), Fraction(8, 7), Fraction(15, 7)]
    fuzz_trials = 150
    fuzz_bad = 0
    fuzz_conflict = 0
    fuzz_valid = 0
    for t in range(fuzz_trials):
        d = rng.randint(1, 14)
        m = rng.randint(2, 8)
        pts = tuple(tuple(rng.choice(pool) for _ in range(d)) for _ in range(m))
        cf, _ = mod._torus_fraction_pairwise(pts, d)
        ci, _ = mod._torus_integer_pairwise(pts, d)
        rs = rtc.check_points(pts, d, method="sweep")
        cs = not rs["ok"]
        if not (cf == ci == cs):
            fuzz_bad += 1
        if cf:
            fuzz_conflict += 1
        else:
            fuzz_valid += 1
    pair_agree = pair_agree and fuzz_bad == 0
    out["method_agreement"] = {
        "boundary_fixtures": len(fixtures),
        "boundary_all_agree": len(pair_rows) == 0,
        "boundary_mismatches": pair_rows,
        "fuzz_trials": fuzz_trials, "fuzz_mismatches": fuzz_bad,
        "fuzz_conflict": fuzz_conflict, "fuzz_valid": fuzz_valid,
        "all_agree": pair_agree,
    }
    md.append(f"## Method agreement: boundary {len(fixtures)} all_agree={len(pair_rows)==0}; "
              f"fuzz {fuzz_trials} mismatch={fuzz_bad} (conflict={fuzz_conflict}, valid={fuzz_valid})")
    md.append("")

    # ---- 4. timing comparison on valid shifted-grid sets ----
    rng2 = random.Random(20261227)
    timing_rows = []
    md.append("## Timing comparison (ms, min of repeats, process_time_ns)")
    md.append("")
    md.append("| d | M | shared full verify_torus | shared Fraction pairwise | shared integer pairwise | w15 sweep | w15 grid |")
    md.append("|---:|---:|---:|---:|---:|---:|---:|")
    for d, ms in ((14, [16, 32, 64, 128, 256, 512, 560, 1024]),
                  (5, [16, 32, 64, 128, 243])):
        for m in ms:
            pts = sb.make_valid_grid_points(d, m, rng2)
            w = {
                "witness_id": f"probe-d{d}-M{m}", "kind": "continuous_torus",
                "d": d, "claimed_M": m,
                "points": [[str(x) for x in p] for p in pts],
                "source": {"pod": "pod6_verifier", "agent": "lq-p6-w15", "method": "probe"},
            }
            raw = json.dumps(w, sort_keys=True).encode("utf-8")
            parsed = tuple(tuple(p) for p in pts)
            repeat = 5 if m <= 32 else (3 if m <= 64 else (2 if m <= 128 else 1))
            res_full, t_full = min_cpu_ns(lambda: mod.verify_torus(w, "probe", raw), repeat)
            assert res_full["accepted"], res_full
            res_frac, t_frac = min_cpu_ns(lambda: mod._torus_fraction_pairwise(parsed, d), repeat)
            res_int, t_int = min_cpu_ns(lambda: mod._torus_integer_pairwise(parsed, d), repeat)
            assert not res_frac[0] and not res_int[0]
            _, t_sweep = min_cpu_ns(lambda: rtc.check_sweep(parsed, d), repeat)
            _, t_grid = min_cpu_ns(lambda: rtc.check_grid(parsed, d), repeat)
            pairs = m * (m - 1) // 2
            pairs_d = pairs * d
            row = {
                "d": d, "M": m, "repeat": repeat,
                "shared_full_ns": t_full, "shared_fraction_pairwise_ns": t_frac,
                "shared_integer_pairwise_ns": t_int,
                "w15_sweep_ns": t_sweep, "w15_grid_ns": t_grid,
                "pairs": pairs, "pairs_times_d": pairs_d,
                "shared_method_chosen": ("exact_fraction_pairwise"
                                         if pairs_d <= 2_000_000
                                         else "exact_integer_lcm_pairwise"),
            }
            timing_rows.append(row)
            md.append(f"| {d} | {m} | {t_full/1e6:.4f} | {t_frac/1e6:.4f} | {t_int/1e6:.4f} | "
                      f"{t_sweep/1e6:.4f} | {t_grid/1e6:.4f} |")
    out["timing_comparison"] = timing_rows
    md.append("")

    # ---- 5. LCM denominator growth demo ----
    # Distinct large prime-ish denominators, coordinate = 1/p (all in range).
    big_denoms = [1000000007, 1000000009, 1000000033, 1000000087,
                  1000000093, 1000000097, 1000000103, 1000000123,
                  1000000127, 1000000133, 1000000139, 1000000153]
    pts_hetero = tuple((Fraction(1, p), Fraction(1, p)) for p in big_denoms)
    D = 1
    for pt in pts_hetero:
        for x in pt:
            import math
            D = math.lcm(D, x.denominator)
    res_h, t_h = min_cpu_ns(lambda: mod._torus_integer_pairwise(pts_hetero, 2), 3)
    # Same M with a common small denominator (valid-ish arbitrary control)
    pts_small = tuple((Fraction(1, 2003), Fraction(1, 2003)) for _ in big_denoms)
    res_s, t_s = min_cpu_ns(lambda: mod._torus_integer_pairwise(pts_small, 2), 3)
    out["lcm_denominator_demo"] = {
        "M": len(big_denoms), "d": 2,
        "lcm_D_bit_length": D.bit_length(),
        "fits_int64_condition": bool(D < (1 << 62) and (7 * D // 2) < (1 << 62)),
        "heterogeneous_denoms_integer_pairwise_ns": t_h,
        "common_small_denom_integer_pairwise_ns": t_s,
        "both_returned_conflict": bool(res_h[0] and res_s[0]),
    }
    md.append("## LCM denominator growth demo")
    md.append("")
    md.append("```json")
    md.append(json.dumps(out["lcm_denominator_demo"], indent=2, sort_keys=True))
    md.append("```")
    md.append("")

    # ---- summary / verdict ----
    out["all_shared_torus_checks_agree"] = bool(
        boundary_agree and cli_agree and pair_agree
    )
    (HERE / "shared_verifier_probe.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (HERE / "shared_verifier_probe.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("shared boundary fixtures all_agree:", boundary_agree)
    print("shared CLI fixtures all_agree:", cli_agree)
    print("shared fraction/integer/sweep all_agree:", pair_agree)
    print("all_shared_torus_checks_agree:", out["all_shared_torus_checks_agree"])
    print("timing rows:", len(timing_rows))
    return 0 if out["all_shared_torus_checks_agree"] else 1


if __name__ == "__main__":
    sys.exit(main())
