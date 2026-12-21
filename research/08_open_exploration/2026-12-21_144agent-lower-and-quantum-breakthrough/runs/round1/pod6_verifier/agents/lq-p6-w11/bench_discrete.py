"""Benchmark big-int bitmask vs direct cyclic check (and variants) on Z7^d.

Each (case, method) cell runs in a fresh child process so timing and peak RSS
are isolated.  Child stdout is one JSON line.

Usage:
  python3 -B -W error bench_discrete.py            # default curated matrix
  python3 -B -W error bench_discrete.py --heavy    # adds d12 M=200k valid/late
  python3 -B -W error bench_discrete.py --worker CASE METHOD
"""

from __future__ import annotations

import importlib.util
import itertools
import json
import os
import random
import resource
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SEEDS = ROOT / "seeds"
SHARED = ROOT / "checks" / "verify_lower_and_quantum.py"
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)

from exact_methods import (  # noqa: E402
    MethodUnavailable,
    conflicts_point_bitsets,
    conflicts_trie,
    conflicts_universe_bitmask,
    direct_numpy,
)

LOAD0 = None


def load_shared():
    spec = importlib.util.spec_from_file_location("campaign_verify_lower_and_quantum", SHARED)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def parse_seed(path):
    pts = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def product_subset(d, M, seed=20261221):
    """Deterministic M distinct points from {0,2,4}^d (valid product subset)."""
    rng = random.Random(seed)
    seen = set()
    pts = []
    while len(pts) < M:
        p = tuple(rng.choice((0, 2, 4)) for _ in range(d))
        if p not in seen:
            seen.add(p)
            pts.append(p)
    return pts


def late_conflict_points(d, M, seed=20261221):
    """Valid product subset of size M-2 plus one conflict at the last two indices."""
    zero = (0,) * d
    two = (2,) + (0,) * (d - 1)
    rng = random.Random(seed)
    seen = {zero, two}
    pts = []
    while len(pts) < M - 2:
        p = tuple(rng.choice((0, 2, 4)) for _ in range(d))
        if p not in seen:
            seen.add(p)
            pts.append(p)
    pts.append(zero)
    pts.append((1,) + (0,) * (d - 1))
    return pts


def generate_case(case_id):
    if case_id.startswith("seed_d"):
        # seed_d8_M12143
        body = case_id[len("seed_d"):]
        d_s, m_s = body.split("_M")
        d, M = int(d_s), int(m_s)
        pts = parse_seed(SEEDS / ("d%d_M%d.txt" % (d, M)))
        return pts, d
    if case_id == "product_full_d8_M6561":
        return list(itertools.product((0, 2, 4), repeat=8)), 8
    if case_id == "product_full_d9_M19683":
        return list(itertools.product((0, 2, 4), repeat=9)), 9
    if case_id == "product_full_d10_M59049":
        return list(itertools.product((0, 2, 4), repeat=10)), 10
    if case_id == "product_subset_d12_M200000":
        return product_subset(12, 200000), 12
    if case_id.startswith("product_subset_d12_M"):
        M = int(case_id[len("product_subset_d12_M"):])
        return product_subset(12, M), 12
    if case_id.startswith("late_conflict_d12_M"):
        M = int(case_id[len("late_conflict_d12_M"):])
        return late_conflict_points(12, M), 12
    if case_id == "random_invalid_d12_M200000":
        rng = random.Random(999)
        pts = [tuple(rng.randrange(7) for _ in range(12)) for _ in range(200000)]
        return pts, 12
    raise KeyError("unknown case_id %r" % (case_id,))


def run_worker(case_id, method):
    pts, d = generate_case(case_id)
    M = len(pts)
    doc = load_shared()
    t0 = time.perf_counter()
    extra = {}
    try:
        if method == "ours_point_bitsets":
            r = conflicts_point_bitsets(pts, d, max_report=1, stop_first=True)
            valid = r["valid"]
            extra = {"conflicting_points": r["conflicting_points"],
                     "first_conflicts": r["first_conflicts"]}
        elif method == "ours_direct_numpy":
            r = direct_numpy(pts, d, max_report=1)
            valid = r["valid"]
            extra = {"first_conflicts": r["first_conflicts"]}
        elif method == "ours_trie":
            r = conflicts_trie(pts, d, max_report=1, stop_first=True)
            valid = r["valid"]
            extra = {"nodes": r.get("nodes")}
        elif method == "ours_universe_bitmask":
            r = conflicts_universe_bitmask(pts, d, max_report=1)
            valid = r["valid"]
            extra = {"universe_bytes": r.get("universe_bytes")}
        elif method == "shared_bigint":
            conf, pair = doc.conflict_bigint_bitmask(pts, d)
            valid = not conf
            extra = {"pair": list(pair) if pair else None}
        elif method == "shared_direct":
            conf, pair = doc.conflict_direct_cyclic(pts, d)
            valid = not conf
            extra = {"pair": list(pair) if pair else None}
        else:
            raise KeyError("unknown method %r" % (method,))
        outcome = "ok"
        error = None
    except MethodUnavailable as exc:
        valid = None
        outcome = "refused"
        error = str(exc)
    except Exception as exc:  # noqa: BLE001
        valid = None
        outcome = "exception"
        error = "%s: %s" % (type(exc).__name__, exc)
    elapsed = time.perf_counter() - t0
    maxrss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    maxrss_mb = maxrss / 1e6 if sys.platform == "darwin" else maxrss / 1024.0
    out = {
        "case": case_id, "method": method, "d": d, "M": M,
        "valid": valid, "outcome": outcome, "error": error,
        "elapsed_s": round(elapsed, 4),
        "maxrss_mb": round(maxrss_mb, 3),
        "loadavg": [round(x, 2) for x in os.getloadavg()],
        "extra": extra,
    }
    print(json.dumps(out, sort_keys=True))


def run_child(case_id, method, timeout_s=2400):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(Path(__file__).resolve()),
             "--worker", case_id, method],
            capture_output=True, text=True, timeout=timeout_s, env=env,
        )
    except subprocess.TimeoutExpired:
        return {"case": case_id, "method": method, "outcome": "timeout",
                "error": "timeout after %ss" % timeout_s,
                "elapsed_s": round(time.perf_counter() - t0, 3)}
    if proc.returncode != 0:
        return {"case": case_id, "method": method, "outcome": "child_failed",
                "returncode": proc.returncode, "stderr": proc.stderr[-1000:]}
    line = proc.stdout.strip().splitlines()[-1]
    return json.loads(line)


def main(argv):
    if "--worker" in argv:
        idx = argv.index("--worker")
        run_worker(argv[idx + 1], argv[idx + 2])
        return 0
    heavy = "--heavy" in argv
    plan = {
        "seed_d4_M108": ["ours_point_bitsets", "ours_trie", "ours_direct_numpy",
                         "ours_universe_bitmask", "shared_bigint", "shared_direct"],
        "seed_d5_M367": ["ours_point_bitsets", "ours_trie", "ours_direct_numpy",
                         "ours_universe_bitmask", "shared_bigint", "shared_direct"],
        "seed_d6_M1118": ["ours_point_bitsets", "ours_trie", "ours_direct_numpy",
                          "ours_universe_bitmask", "shared_bigint", "shared_direct"],
        "seed_d7_M3686": ["ours_point_bitsets", "ours_trie", "ours_direct_numpy",
                          "ours_universe_bitmask", "shared_bigint", "shared_direct"],
        "seed_d8_M12143": ["ours_point_bitsets", "ours_trie", "ours_direct_numpy",
                           "ours_universe_bitmask", "shared_bigint", "shared_direct"],
        "product_full_d9_M19683": ["ours_point_bitsets", "ours_trie", "shared_bigint"],
        "product_full_d10_M59049": ["ours_point_bitsets", "shared_bigint"],
        "product_subset_d12_M1000": ["ours_point_bitsets", "ours_direct_numpy", "shared_direct"],
        "product_subset_d12_M2000": ["ours_point_bitsets", "ours_direct_numpy", "shared_direct"],
        "product_subset_d12_M4000": ["ours_point_bitsets", "ours_direct_numpy", "shared_direct"],
        "late_conflict_d12_M4000": ["ours_point_bitsets", "ours_direct_numpy",
                                    "ours_trie", "ours_universe_bitmask",
                                    "shared_bigint", "shared_direct"],
        "random_invalid_d12_M200000": ["ours_point_bitsets", "ours_direct_numpy",
                                       "shared_bigint", "shared_direct"],
    }
    if heavy:
        plan["product_subset_d12_M200000"] = ["ours_point_bitsets", "shared_bigint"]
        plan["late_conflict_d12_M200000"] = ["ours_point_bitsets", "shared_bigint"]
    rows = []
    for case_id, methods in plan.items():
        for method in methods:
            row = run_child(case_id, method)
            rows.append(row)
            print("%-34s %-24s valid=%-5s %8ss rss=%sMB %s"
                  % (case_id, method, row.get("valid"), row.get("elapsed_s"),
                     row.get("maxrss_mb"), row.get("outcome")),
                  flush=True)
    captured = {}
    cpath = RESULTS / "probe_d12_M200000.json"
    if cpath.exists():
        captured = json.loads(cpath.read_text(encoding="utf-8"))
    out = {
        "agent": "lq-p6-w11",
        "note": "Wall times are on a heavily shared host; loadavg is recorded per cell.",
        "python": sys.version.split()[0],
        "rows": rows,
        "captured_d12_probes": captured,
    }
    (RESULTS / "benchmark.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    with open(RESULTS / "benchmark.csv", "w", encoding="utf-8") as fh:
        fh.write("case,method,d,M,valid,outcome,elapsed_s,maxrss_mb,loadavg\n")
        for r in rows:
            fh.write("%s,%s,%s,%s,%s,%s,%s,%s,%s\n"
                     % (r.get("case"), r.get("method"), r.get("d"), r.get("M"),
                        r.get("valid"), r.get("outcome"), r.get("elapsed_s"),
                        r.get("maxrss_mb"), "|".join(str(x) for x in r.get("loadavg", []))))
    print("WROTE", RESULTS / "benchmark.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
