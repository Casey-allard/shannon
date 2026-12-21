#!/usr/bin/env python3
"""Benchmark exact discrete Z_7^d zero-conflict verification algorithms.

Cases
-----
* ``seed_d4`` .. ``seed_d8``: the campaign read-only seed coordinate files.
* ``ternary_d{d}``: {0,2,4}^d, an exact independent set of size 3^d
  (coordinate values 0,2,4 have pairwise cyclic distance >= 2).
* ``sparse_d{d}``: deterministic random subset of ``ternary_d{d}``
  (M = 40 at d=4, 100 at d=5..10).
* ``dense_d{d}``: Cartesian product of verified independent sets, hence an
  exact independent set in the strong product:
      d=5: I4 x {0,2,4}           (M=324)
      d=6: I4 x {0,2,4}^2         (M=972)
      d=7: I4 x {0,2,4}^3         (M=2,916)
      d=8: I4 x I4                (M=11,664)
      d=9: I4 x I5                (M=39,636)
      d=10: I5 x I5               (M=134,689)
* negative / adversarial cases (expected conflict): duplicate_d4,
  wrap_conflict_d4 (6 -> 0 wrap), diagonal_conflict_d8, hidden_conflict_d10.
* translated_wrap_d4: seed_d4 translated by +1 mod 7 in every coordinate
  (valid, exercises cyclic wrap in a positive witness).

Each (case, method) worker runs in its own fresh subprocess so peak RSS
(``resource.getrusage(RUSAGE_SELF).ru_maxrss``) and timings are isolated.
No floating point enters any accept/reject decision.
"""

from __future__ import annotations

import argparse
import itertools
import json
import os
import platform
import random
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402

import discrete_verify as dv  # noqa: E402

SEEDS_DIR = HERE.parents[4] / "seeds"
SEED_SPECS = [(4, 108), (5, 367), (6, 1118), (7, 3686), (8, 12143)]


def _load_seed(d: int, M: int) -> List[List[int]]:
    path = SEEDS_DIR / f"d{d}_M{M}.txt"
    pts: List[List[int]] = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = [int(x) for x in s.split()]
            if len(row) != d:
                raise ValueError(f"{path}: expected {d} coords, got {len(row)}")
            pts.append(row)
    if len(pts) != M:
        raise ValueError(f"{path}: expected {M} points, got {len(pts)}")
    return pts


def _ternary(d: int) -> List[List[int]]:
    return [list(t) for t in itertools.product((0, 2, 4), repeat=d)]


def _sparse(d: int) -> List[List[int]]:
    base = _ternary(d)
    m = 40 if d == 4 else 100
    rng = random.Random(20261221 + d)
    idxs = sorted(rng.sample(range(len(base)), m))
    return [base[i] for i in idxs]


def _dense(d: int, I4: List[List[int]], I5: List[List[int]]) -> List[List[int]]:
    if d == 5:
        T = _ternary(1)
        return [a + b for a in I4 for b in T]
    if d == 6:
        T = _ternary(2)
        return [a + b for a in I4 for b in T]
    if d == 7:
        T = _ternary(3)
        return [a + b for a in I4 for b in T]
    if d == 8:
        return [a + b for a in I4 for b in I4]
    if d == 9:
        return [a + b for a in I4 for b in I5]
    if d == 10:
        return [a + b for a in I5 for b in I5]
    raise ValueError(d)


def _case_specs() -> List[Dict]:
    """Lightweight case metadata (no big point lists materialised)."""
    specs: List[Dict] = []
    for d, M in SEED_SPECS:
        specs.append(
            {
                "case": f"seed_d{d}",
                "d": d,
                "M": M,
                "category": "seed_record",
                "expected_ok": True,
                "description": f"campaign seeds/d{d}_M{M}.txt record",
            }
        )
    for d in range(4, 11):
        specs.append(
            {
                "case": f"ternary_d{d}",
                "d": d,
                "M": 3 ** d,
                "category": "synthetic_structured",
                "expected_ok": True,
                "description": "{0,2,4}^d independent set (3^d points)",
            }
        )
    for d in range(4, 11):
        specs.append(
            {
                "case": f"sparse_d{d}",
                "d": d,
                "M": 40 if d == 4 else 100,
                "category": "synthetic_sparse",
                "expected_ok": True,
                "description": "deterministic random subset of ternary_d (RNG seed 20261221+d)",
            }
        )
    dense_M = {5: 324, 6: 972, 7: 2916, 8: 11664, 9: 39636, 10: 134689}
    dense_desc = {
        5: "I4 x {0,2,4}",
        6: "I4 x {0,2,4}^2",
        7: "I4 x {0,2,4}^3",
        8: "I4 x I4",
        9: "I4 x I5",
        10: "I5 x I5",
    }
    for d, M in dense_M.items():
        specs.append(
            {
                "case": f"dense_d{d}",
                "d": d,
                "M": M,
                "category": "synthetic_dense",
                "expected_ok": True,
                "description": f"product independent set {dense_desc[d]}",
            }
        )
    specs.append(
        {
            "case": "translated_wrap_d4",
            "d": 4,
            "M": 108,
            "category": "synthetic_translated",
            "expected_ok": True,
            "description": "seed_d4 translated by +1 mod 7 in every coordinate (wrap-preserving)",
        }
    )
    specs.append(
        {
            "case": "duplicate_d4",
            "d": 4,
            "M": 109,
            "category": "negative_duplicate",
            "expected_ok": False,
            "description": "seed_d4 plus a duplicate of point 0",
        }
    )
    specs.append(
        {
            "case": "wrap_conflict_d4",
            "d": 4,
            "M": 109,
            "category": "negative_wrap",
            "expected_ok": False,
            "description": "seed_d4 plus a point obtained by wrapping one coordinate 6 -> 0",
        }
    )
    specs.append(
        {
            "case": "diagonal_conflict_d8",
            "d": 8,
            "M": 11665,
            "category": "negative_diagonal",
            "expected_ok": False,
            "description": "dense_d8 plus a point differing by +1 mod 7 in all 8 coordinates",
        }
    )
    specs.append(
        {
            "case": "hidden_conflict_d10",
            "d": 10,
            "M": 134690,
            "category": "negative_dense_d10",
            "expected_ok": False,
            "description": "dense_d10 plus one neighbor differing by -1 mod 7 in all 10 coordinates",
        }
    )
    return specs


def build_case(name: str) -> Tuple[List[List[int]], int, bool, str]:
    """Return (points, d, expected_ok, description) for a named case."""
    specs = {s["case"]: s for s in _case_specs()}
    if name not in specs:
        raise KeyError(name)
    spec = specs[name]
    d = spec["d"]
    expected_ok = spec["expected_ok"]
    if name.startswith("seed_d"):
        pts = _load_seed(d, spec["M"])
    elif name == "translated_wrap_d4":
        pts = [[(c + 1) % 7 for c in p] for p in _load_seed(4, 108)]
    elif name == "duplicate_d4":
        base = _load_seed(4, 108)
        pts = base + [list(base[0])]
    elif name == "wrap_conflict_d4":
        base = _load_seed(4, 108)
        p = None
        jj = -1
        for cand in base:
            for j, c in enumerate(cand):
                if c == 6:
                    p, jj = cand, j
                    break
            if p is not None:
                break
        if p is None:
            raise RuntimeError("no coordinate == 6 in seed_d4")
        q = list(p)
        q[jj] = 0
        pts = base + [q]
    elif name == "diagonal_conflict_d8":
        I4 = _load_seed(4, 108)
        base = _dense(8, I4, None)
        q = [(c + 1) % 7 for c in base[0]]
        pts = base + [q]
    elif name == "hidden_conflict_d10":
        I5 = _load_seed(5, 367)
        base = _dense(10, None, I5)
        p = base[len(base) // 2]
        q = [(c - 1) % 7 for c in p]
        pts = base + [q]
    elif name.startswith("ternary_d"):
        pts = _ternary(d)
    elif name.startswith("sparse_d"):
        pts = _sparse(d)
    elif name.startswith("dense_d"):
        I4 = _load_seed(4, 108) if d <= 9 else None
        I5 = _load_seed(5, 367) if d >= 9 else None
        pts = _dense(d, I4, I5)
    else:
        raise KeyError(name)
    if len(pts) != spec["M"]:
        raise RuntimeError(f"{name}: M mismatch {len(pts)} vs {spec['M']}")
    return pts, d, expected_ok, spec["description"]


# ---------------------------------------------------------------------------
# Worker
# ---------------------------------------------------------------------------

def _maxrss_bytes() -> int:
    v = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports bytes; Linux reports KiB.
    if sys.platform == "darwin":
        return int(v)
    return int(v) * 1024


def _run_method(points: List[List[int]], d: int, method: str) -> Dict:
    rss_before = _maxrss_bytes()
    t0 = time.perf_counter()
    if method == "bitmask":
        res = dv.verify_bitmask(points, d)
    elif method == "direct_bucketed":
        res = dv.verify_direct_bucketed(points, d)
    elif method == "direct_pairwise":
        res = dv.verify_direct_pairwise(points, d)
    else:
        raise ValueError(f"unknown method {method}")
    wall = time.perf_counter() - t0
    rss_after = _maxrss_bytes()
    return {
        "method": method,
        "ok": bool(res["ok"]),
        "reason": res.get("reason"),
        "conflict_pair": res.get("conflict_pair"),
        "function_elapsed_s": res.get("elapsed_s"),
        "wall_elapsed_s": wall,
        "rss_before_bytes": rss_before,
        "rss_peak_bytes": rss_after,
        "rss_delta_bytes": rss_after - rss_before,
        "details": {
            k: v
            for k, v in res.items()
            if k
            not in (
                "method",
                "ok",
                "reason",
                "conflict_pair",
                "elapsed_s",
            )
        },
    }


def worker(case: str, method: str) -> int:
    pts, d, expected_ok, description = build_case(case)
    out = _run_method(pts, d, method)
    out.update(
        {
            "case": case,
            "d": d,
            "M": len(pts),
            "expected_ok": expected_ok,
            "description": description,
            "matches_expected": out["ok"] == expected_ok,
        }
    )
    # Single-line JSON to stdout; caller parses the last non-empty line.
    sys.stdout.write(json.dumps(out, sort_keys=True) + "\n")
    sys.stdout.flush()
    return 0 if out["matches_expected"] else 1


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def driver(args: argparse.Namespace) -> int:
    specs = _case_specs()
    if args.cases:
        wanted = [c.strip() for c in args.cases.split(",") if c.strip()]
        specs = [s for s in specs if s["case"] in wanted]
    methods = [m.strip() for m in args.methods.split(",") if m.strip()]
    results: List[Dict] = []
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    all_pass = True
    for spec in specs:
        case = spec["case"]
        case_entry = dict(spec)
        case_entry["results"] = {}
        run_methods = list(methods)
        if "direct_pairwise" not in run_methods and spec["M"] <= 1500 and args.pairwise_small:
            run_methods.append("direct_pairwise")
        for method in run_methods:
            cmd = [
                sys.executable,
                "-B",
                "-W",
                "error",
                str(Path(__file__).resolve()),
                "--worker",
                case,
                method,
            ]
            t0 = time.perf_counter()
            proc = subprocess.run(
                cmd, env=env, capture_output=True, text=True, timeout=args.worker_timeout
            )
            wall = time.perf_counter() - t0
            if proc.returncode not in (0, 1):
                print(f"WORKER CRASH {case} {method}: rc={proc.returncode}", file=sys.stderr)
                print(proc.stderr[-4000:], file=sys.stderr)
                case_entry["results"][method] = {
                    "error": "worker_crash",
                    "returncode": proc.returncode,
                    "stderr_tail": proc.stderr[-2000:],
                }
                all_pass = False
                continue
            lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
            if not lines:
                print(f"WORKER NO OUTPUT {case} {method}: {proc.stderr[-2000:]}", file=sys.stderr)
                case_entry["results"][method] = {"error": "no_output"}
                all_pass = False
                continue
            r = json.loads(lines[-1])
            r["subprocess_wall_s"] = wall
            r["returncode"] = proc.returncode
            case_entry["results"][method] = r
            status = "PASS" if r["matches_expected"] else "FAIL"
            print(
                f"[{status}] {case:<22} {method:<16} d={spec['d']:>2} M={spec['M']:>7} "
                f"ok={r['ok']!s:<5} wall={r['wall_elapsed_s']:>8.3f}s "
                f"rss_delta={r['rss_delta_bytes']/1048576:>8.1f}MiB",
                file=sys.stderr,
            )
            if not r["matches_expected"]:
                all_pass = False
        # Cross-method agreement on the decision and the expected label.
        got = case_entry["results"]
        oks = {m: r.get("ok") for m, r in got.items() if "ok" in r}
        agree = len(set(oks.values())) <= 1
        case_entry["method_decisions_agree"] = agree
        case_entry["all_methods_match_expected"] = all(
            r.get("matches_expected", False) for r in got.values() if "matches_expected" in r
        )
        if not agree:
            all_pass = False
            print(f"[DISAGREE] {case}: {oks}", file=sys.stderr)
        results.append(case_entry)

    out = {
        "tool": "lq-p6-w14 discrete verification benchmark",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version.split()[0],
        "python_executable": sys.executable,
        "numpy": np.__version__,
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "seeds_dir": str(SEEDS_DIR),
        "methods": methods,
        "all_pass": all_pass,
        "n_cases": len(results),
        "cases": results,
    }
    if args.out:
        outpath = Path(args.out)
        if not outpath.is_absolute():
            outpath = HERE / outpath
        with open(outpath, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"wrote {outpath}", file=sys.stderr)
    print(json.dumps({"all_pass": all_pass, "n_cases": len(results)}, sort_keys=True))
    return 0 if all_pass else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--worker", nargs=2, metavar=("CASE", "METHOD"))
    ap.add_argument("--cases", default=None, help="comma-separated case names (default: all)")
    ap.add_argument("--methods", default="bitmask,direct_bucketed")
    ap.add_argument("--out", default="benchmark_results.json")
    ap.add_argument("--worker-timeout", type=float, default=900.0)
    ap.add_argument("--pairwise-small", action="store_true", default=True)
    ap.add_argument("--no-pairwise-small", dest="pairwise_small", action="store_false")
    ap.add_argument("--list-cases", action="store_true")
    args = ap.parse_args()
    if args.list_cases:
        for s in _case_specs():
            print(f"{s['case']}\t{s['d']}\t{s['M']}\t{s['expected_ok']}\t{s['description']}")
        return 0
    if args.worker:
        return worker(args.worker[0], args.worker[1])
    return driver(args)


if __name__ == "__main__":
    raise SystemExit(main())
