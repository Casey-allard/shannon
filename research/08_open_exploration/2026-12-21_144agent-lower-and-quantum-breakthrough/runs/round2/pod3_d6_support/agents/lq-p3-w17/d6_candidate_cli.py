#!/usr/bin/env python3
"""Ready comparator/validator CLI for new d=6 candidates (M > 1120), lq-p3-w17.

Subcommands
-----------
  validate PATH [PATH ...]   Validate discrete_z7 d=6 witness JSON file(s):
                             schema/claims, two independent exact zero-conflict
                             methods, exact root interval/baseline comparison,
                             M>1120 classification, optional shared-verifier run.
  compare M [M ...]          Compare bare integer size(s) M in d=6 exactly:
                             root interval [lo,hi] width<=1e-30, baseline verdict,
                             vartheta auxiliary verdict, threshold deficit.
  thresholds                 Print the exact d=6 threshold certificate summary.
  selftest                   Build synthetic invalid fixtures in /tmp, exercise
                             both validation methods and classifications.

All decisions use pure integers / Fraction / exact int16 numpy distances.
No float is used for any decision.

Exit codes: validate 0 if all witnesses valid (zero-conflict), 2 if any invalid;
compare/thresholds 0; selftest 0 on PASS.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]
sys.path.insert(0, str(HERE))
import rootcert  # noqa: E402

D = 6
N_VERT = 7**D
WEIGHTS = [7**j for j in range(D)]
OFFSETS = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=D)]
NUM_OFFSETS = len(OFFSETS)
K = 30
DIGITS = 36
M_BASE = 1120


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def encode_point(p):
    return p[0] + 7 * p[1] + 49 * p[2] + 343 * p[3] + 2401 * p[4] + 16807 * p[5]


def signed_decimal(frac: Fraction, digits=DIGITS) -> str:
    if frac < 0:
        return "-" + rootcert.fraction_to_decimal(-frac, digits, round_up=False)
    return rootcert.fraction_to_decimal(frac, digits, round_up=False)


def compare_size(M, d=6):
    """Exact comparator record for a bare size M in dimension d."""
    if not isinstance(M, int) or isinstance(M, bool) or M < 1:
        raise ValueError("M must be a positive integer")
    lo, hi = rootcert.root_interval(M, d, K)
    a = rootcert.floor_root_scaled(M, d, K)
    exact_dec = pow(a, d) == M * pow(10, K * d)
    bs = rootcert.compare_to_baseline_sign(M, d)
    vs = rootcert.compare_to_vartheta_sign(M, d)
    C = rootcert.BASELINE_NUM
    ten = pow(10, 16 * d)
    delta = M * ten - pow(C, d)
    mmin = rootcert.threshold_baseline(d)
    return {
        "M": M,
        "d": d,
        "M_min_baseline_d": mmin,
        "M_gt_base_1120": M > M_BASE if d == 6 else None,
        "words_to_threshold": max(0, mmin - M),
        "beats_baseline_exact": bs > 0,
        "baseline_sign_exact": bs,
        "below_baseline_exact": bs < 0,
        "delta_M_times_10_16d_minus_C_pow_d": str(delta),
        "root_interval_k30": {
            "lo_num": str(lo.numerator),
            "lo_den": str(lo.denominator),
            "hi_num": str(hi.numerator),
            "hi_den": str(hi.denominator),
            "decimal_lo": rootcert.fraction_to_decimal(lo, DIGITS, round_up=False),
            "decimal_hi": rootcert.fraction_to_decimal(hi, DIGITS, round_up=True),
            "width_le_1e_minus_30": bool(hi - lo <= Fraction(1, 10**K)),
        },
        "exact_root_at_k30": bool(exact_dec),
        "root_gap_to_B_interval_decimal": [
            signed_decimal(lo - rootcert.BASELINE),
            signed_decimal(hi - rootcert.BASELINE),
        ],
        "above_vartheta_exact_auxiliary": vs > 0,
        "category": (
            "baseline_beating"
            if bs > 0
            else ("below_baseline_intermediate" if (d == 6 and M > M_BASE) else "base_or_seed_range")
        ),
    }


# ---------------------------------------------------------------------------
# Exact verification methods (independent)
# ---------------------------------------------------------------------------
def verify_bitset_box(points):
    """(a) bytearray bitset over Z7^6; check N[x] cap S = {x} for every x in S."""
    M = len(points)
    indices = [encode_point(p) for p in points]
    idx_to_pos = {v: i for i, v in enumerate(indices)}
    bits = bytearray((N_VERT + 7) // 8)
    for v in indices:
        bits[v >> 3] |= 1 << (v & 7)
    probes = 0
    for i, p in enumerate(points):
        pidx = indices[i]
        for off in OFFSETS:
            q = tuple((p[j] + off[j]) % 7 for j in range(D))
            qidx = encode_point(q)
            probes += 1
            if qidx != pidx and (bits[qidx >> 3] >> (qidx & 7)) & 1:
                return {
                    "method": "bitset_closed_neighborhood_box",
                    "ok": False,
                    "probes": probes,
                    "conflict": {
                        "center_index": i,
                        "center": list(p),
                        "other_center_index": idx_to_pos.get(qidx),
                        "other_center": list(q),
                        "neighbor_index": qidx,
                    },
                }
    return {
        "method": "bitset_closed_neighborhood_box",
        "ok": True,
        "probes": probes,
        "neighbor_probes_expected": M * NUM_OFFSETS,
        "conflicts": 0,
    }


def verify_direct_pairwise(points, chunk=256):
    """(b) direct cyclic pairwise Chebyshev, exact int16 numpy arithmetic."""
    M = len(points)
    arr = np.array(points, dtype=np.int16)
    conflicts = 0
    first_conflict = None
    min_dist = None
    for start in range(0, M, chunk):
        end = min(start + chunk, M)
        diff = np.abs(arr[start:end, None, :] - arr[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        maxd = dist.max(axis=2)
        for li in range(end - start):
            gi = start + li
            row = maxd[li].copy()
            row[gi] = 100
            rmin = int(row.min())
            min_dist = rmin if min_dist is None else min(min_dist, rmin)
            row_conf = maxd[li] <= 1
            row_conf[gi] = False
            nconf = int(row_conf.sum())
            if nconf:
                conflicts += nconf
                if first_conflict is None:
                    j = int(np.flatnonzero(row_conf)[0])
                    first_conflict = {
                        "i": gi,
                        "j": j,
                        "point_i": list(points[gi]),
                        "point_j": list(points[j]),
                        "cyclic_distances": [int(x) for x in dist[li, j]],
                        "max_cyclic_distance": int(maxd[li, j]),
                    }
    return {
        "method": "direct_cyclic_chebyshev_int16",
        "ok": conflicts == 0,
        "conflicts": int(conflicts),
        "pairs_checked_unordered": M * (M - 1) // 2,
        "min_cyclic_linf_distance": min_dist,
        "first_conflict": first_conflict,
    }


# ---------------------------------------------------------------------------
# Witness validation
# ---------------------------------------------------------------------------
def validate_witness(path: Path, run_shared=False, shared_verifier=None, shared_report_dir=None):
    result = {
        "path": str(path),
        "sha256_file": None,
        "valid": False,
        "status": "invalid",
        "errors": [],
    }
    try:
        raw = path.read_bytes()
        result["sha256_file"] = hashlib.sha256(raw).hexdigest()
        data = json.loads(raw.decode("utf-8"))
    except Exception as exc:
        result["errors"].append(f"cannot read/parse JSON: {exc!r}")
        return result

    if not isinstance(data, dict):
        result["errors"].append("JSON root is not an object")
        return result
    result["witness_id"] = data.get("witness_id")
    kind = data.get("kind")
    d = data.get("d")
    claimed = data.get("claimed_M")
    pts_raw = data.get("points")
    result["kind"] = kind
    result["d"] = d
    result["claimed_M"] = claimed

    if kind != "discrete_z7":
        result["errors"].append(f"kind must be discrete_z7, got {kind!r}")
        return result
    if d != D:
        result["errors"].append(f"this CLI validates d=6 candidates; got d={d!r}")
        return result
    if not isinstance(pts_raw, list):
        result["errors"].append("points missing or not a list")
        return result
    M = len(pts_raw)
    result["M_len_points"] = M
    if claimed != M:
        result["errors"].append(f"claimed_M={claimed!r} != len(points)={M}")
        return result
    points = []
    for i, p in enumerate(pts_raw):
        if not isinstance(p, list) or len(p) != D:
            result["errors"].append(f"point {i} is not a length-{D} list: {p!r}")
            return result
        if any(isinstance(x, bool) or not isinstance(x, int) or not (0 <= x <= 6) for x in p):
            result["errors"].append(f"point {i} has non-integer/out-of-range coordinate: {p!r}")
            return result
        points.append(tuple(p))
    if len(set(points)) != M:
        result["errors"].append(f"duplicate points: {M - len(set(points))} duplicates")
        return result

    # Exact classification/root comparison first (useful even before/with
    # verification results).
    comp = compare_size(M, D)
    result["comparison"] = comp
    result["M"] = M
    result["M_gt_1120"] = M > M_BASE
    result["beats_baseline_exact"] = comp["beats_baseline_exact"]
    result["minimal_M_to_beat_baseline_d6"] = comp["M_min_baseline_d"]
    result["words_to_threshold"] = comp["words_to_threshold"]

    # Two independent exact zero-conflict verifications.
    ver_a = verify_bitset_box(points)
    ver_b = verify_direct_pairwise(points)
    result["verification"] = {
        "bitset_box": ver_a,
        "direct_pairwise": ver_b,
        "methods_agree": bool(ver_a["ok"] == ver_b["ok"]),
        "both_ok": bool(ver_a["ok"] and ver_b["ok"]),
    }
    if not (ver_a["ok"] and ver_b["ok"]):
        result["errors"].append("zero-conflict verification failed")
        result["status"] = "invalid_zero_conflict"
        return result

    result["valid"] = True
    if M > M_BASE and comp["beats_baseline_exact"]:
        result["status"] = "valid_baseline_beating_record"
    elif M > M_BASE:
        result["status"] = "valid_new_intermediate_record"
    else:
        result["status"] = "valid_below_or_equal_base"

    if run_shared:
        shared = Path(shared_verifier) if shared_verifier else CAMPAIGN_ROOT / "checks/verify_lower_and_quantum.py"
        out_dir = Path(shared_report_dir) if shared_report_dir else Path(tempfile.gettempdir())
        out_dir.mkdir(parents=True, exist_ok=True)
        report_path = out_dir / (path.stem + "_shared_verify.json")
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        cmd = [sys.executable, "-B", "-W", "error", str(shared), "--witness", str(path), "--json-out", str(report_path)]
        proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
        shared_rec = {
            "command": cmd,
            "returncode": proc.returncode,
            "report_path": str(report_path),
            "stderr_tail": proc.stderr[-500:] if proc.stderr else "",
        }
        try:
            rep = json.loads(report_path.read_text(encoding="utf-8"))
            shared_rec["ok"] = rep.get("ok")
            shared_rec["summary"] = rep.get("summary")
            res0 = rep.get("results", [{}])[0] if rep.get("results") else {}
            shared_rec["accepted"] = res0.get("accepted")
            shared_rec["shared_status"] = res0.get("status")
        except Exception as exc:
            shared_rec["report_parse_error"] = repr(exc)
        result["shared_verifier"] = shared_rec
    return result


def cmd_validate(args):
    results = []
    exit_code = 0
    for pstr in args.paths:
        path = Path(pstr)
        r = validate_witness(
            path,
            run_shared=args.run_shared,
            shared_verifier=args.shared_verifier,
            shared_report_dir=args.shared_report_dir,
        )
        results.append(r)
        if not r["valid"]:
            exit_code = 2
    payload = {
        "tool": "d6_candidate_cli.py",
        "mode": "validate",
        "results": results,
        "summary": {
            "checked": len(results),
            "valid": sum(1 for r in results if r["valid"]),
            "invalid": sum(1 for r in results if not r["valid"]),
            "new_intermediate_records": sum(1 for r in results if r.get("status") == "valid_new_intermediate_record"),
            "baseline_beating_records": sum(1 for r in results if r.get("status") == "valid_baseline_beating_record"),
        },
    }
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    if not args.quiet:
        print(json.dumps(payload, indent=2))
    return exit_code


def cmd_compare(args):
    rows = [compare_size(int(m), D) for m in args.M]
    payload = {"tool": "d6_candidate_cli.py", "mode": "compare", "d": D, "rows": rows}
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    if not args.quiet:
        print(json.dumps(payload, indent=2))
    return 0


def cmd_thresholds(args):
    t = rootcert.baseline_threshold_certificate(D)
    C6 = pow(rootcert.BASELINE_NUM, D)
    ten96 = pow(10, 16 * D)
    payload = {
        "tool": "d6_candidate_cli.py",
        "mode": "thresholds",
        "d": D,
        "baseline_exact": f"{rootcert.BASELINE_NUM}/{rootcert.BASELINE_DEN}",
        "M_min_d6": t["M_min"],
        "floor_B_pow_6": t["floor_B_pow_d"],
        "certificate": {
            "1197_times_10pow96_le_C_pow_6": bool(1197 * ten96 <= C6),
            "C_pow_6_lt_1198_times_10pow96": bool(C6 < 1198 * ten96),
        },
        "compare_1120": compare_size(1120, D),
        "compare_1197": compare_size(1197, D),
        "compare_1198": compare_size(1198, D),
    }
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    if not args.quiet:
        print(json.dumps(payload, indent=2))
    return 0


def cmd_selftest(args):
    base = CAMPAIGN_ROOT / "runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json"
    data = json.loads(base.read_text(encoding="utf-8"))
    good_pts = [list(p) for p in data["points"]]
    tmpdir = Path(tempfile.mkdtemp(prefix="w17_d6_cli_selftest_"))
    checks = []

    def wfile(name, obj):
        p = tmpdir / name
        p.write_text(json.dumps(obj), encoding="utf-8")
        return p

    good = wfile("good_M1120.json", {
        "witness_id": "selftest-good-M1120", "kind": "discrete_z7", "d": 6, "claimed_M": len(good_pts),
        "points": good_pts, "source": {"pod": "selftest", "agent": "lq-p3-w17", "method": "fixture"},
        "notes": "copy of base M1120 fixture",
    })
    r = validate_witness(good)
    checks.append(("valid_M1120", r["valid"] and r["status"] == "valid_below_or_equal_base" and r["verification"]["both_ok"]))

    # duplicate point
    dup_pts = good_pts + [good_pts[0]]
    dup = wfile("bad_duplicate.json", {"witness_id": "bad-dup", "kind": "discrete_z7", "d": 6,
                                       "claimed_M": len(dup_pts), "points": dup_pts,
                                       "source": {"pod": "selftest", "agent": "lq-p3-w17", "method": "fixture"}, "notes": ""})
    r = validate_witness(dup)
    checks.append(("duplicate_detected", (not r["valid"]) and any("duplicate" in e for e in r["errors"])))

    # near-conflict: append a point at cyclic distance 1 from the first point
    # in every coordinate (max cyclic distance 1 <= 1 in all coords => conflict)
    conf_pts = [list(p) for p in good_pts[:10]]
    p0 = good_pts[0]
    conf_pts.append([(x + 1) % 7 for x in p0])  # conflicts with point 0
    conf = wfile("bad_conflict.json", {"witness_id": "bad-conflict", "kind": "discrete_z7", "d": 6,
                                       "claimed_M": len(conf_pts), "points": conf_pts,
                                       "source": {"pod": "selftest", "agent": "lq-p3-w17", "method": "fixture"}, "notes": ""})
    r = validate_witness(conf)
    checks.append(("near_conflict_detected", (not r["valid"]) and any("zero-conflict" in e for e in r["errors"])
                   and (not r["verification"]["bitset_box"]["ok"]) and (not r["verification"]["direct_pairwise"]["ok"])))

    # claimed mismatch
    mm = wfile("bad_claimed.json", {"witness_id": "bad-claimed", "kind": "discrete_z7", "d": 6,
                                    "claimed_M": len(good_pts) + 1, "points": good_pts,
                                    "source": {"pod": "selftest", "agent": "lq-p3-w17", "method": "fixture"}, "notes": ""})
    r = validate_witness(mm)
    checks.append(("claimed_mismatch_detected", not r["valid"] and any("claimed_M" in e for e in r["errors"])))

    # coordinate out of range
    bad_pts = [list(p) for p in good_pts[:5]]
    bad_pts[0][0] = 7
    br = wfile("bad_range.json", {"witness_id": "bad-range", "kind": "discrete_z7", "d": 6,
                                  "claimed_M": len(bad_pts), "points": bad_pts,
                                  "source": {"pod": "selftest", "agent": "lq-p3-w17", "method": "fixture"}, "notes": ""})
    r = validate_witness(br)
    checks.append(("range_detected", not r["valid"] and any("out-of-range" in e for e in r["errors"])))

    # comparator classifications
    c1120 = compare_size(1120); c1197 = compare_size(1197); c1198 = compare_size(1198); c1200 = compare_size(1200)
    checks.append(("compare_1120_below", (not c1120["beats_baseline_exact"]) and c1120["M_gt_base_1120"] is False))
    checks.append(("compare_1197_below", not c1197["beats_baseline_exact"]))
    checks.append(("compare_1198_beats", c1198["beats_baseline_exact"] and c1198["M_gt_base_1120"]))
    checks.append(("compare_1200_beats", c1200["beats_baseline_exact"]))
    checks.append(("threshold_1198", c1198["M_min_baseline_d"] == 1198 and c1197["words_to_threshold"] == 1))
    checks.append(("root_intervals_width", all(x["root_interval_k30"]["width_le_1e_minus_30"] for x in (c1120, c1197, c1198, c1200))))

    ok = all(v for _, v in checks)
    payload = {"mode": "selftest", "ok": bool(ok), "checks": [{"name": n, "ok": bool(v)} for n, v in checks], "tmpdir": str(tmpdir)}
    print(json.dumps(payload, indent=2))
    return 0 if ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    pv = sub.add_parser("validate", help="validate discrete_z7 d=6 witness JSON file(s)")
    pv.add_argument("paths", nargs="+")
    pv.add_argument("--json-out", default=None)
    pv.add_argument("--run-shared", action="store_true", help="also run checks/verify_lower_and_quantum.py --witness")
    pv.add_argument("--shared-verifier", default=None)
    pv.add_argument("--shared-report-dir", default=None)
    pv.add_argument("--quiet", action="store_true")
    pv.set_defaults(func=cmd_validate)

    pc = sub.add_parser("compare", help="compare bare integer size(s) M in d=6")
    pc.add_argument("M", nargs="+")
    pc.add_argument("--json-out", default=None)
    pc.add_argument("--quiet", action="store_true")
    pc.set_defaults(func=cmd_compare)

    pt = sub.add_parser("thresholds", help="print exact d=6 threshold certificate summary")
    pt.add_argument("--json-out", default=None)
    pt.add_argument("--quiet", action="store_true")
    pt.set_defaults(func=cmd_thresholds)

    ps = sub.add_parser("selftest", help="run synthetic fixture selftest")
    ps.set_defaults(func=cmd_selftest)

    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
