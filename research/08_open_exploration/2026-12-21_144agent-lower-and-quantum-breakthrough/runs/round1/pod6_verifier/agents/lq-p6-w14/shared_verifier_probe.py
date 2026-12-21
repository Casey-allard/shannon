#!/usr/bin/env python3
"""Read-only probe of the shared checks/verify_lower_and_quantum.py discrete
conflict methods (lq-p6-w14 evidence for the scalability defect report).

Times ``conflict_bigint_bitmask`` and ``conflict_direct_cyclic`` from the
shared verifier on the campaign seeds and on the synthetic dense product sets.
Does not modify the shared verifier; only imports it by path.

Example (quick):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error shared_verifier_probe.py \
    --cases seed_d4,seed_d5,seed_d6,seed_d7,seed_d8 --methods bigint,direct

Dense cases may take minutes with the shared methods (that is the finding).
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import resource
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SHARED = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
SEEDS = CAMPAIGN / "seeds"


def load_seed(d: int, M: int):
    pts = []
    with open(SEEDS / f"d{d}_M{M}.txt", "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    assert len(pts) == M
    return pts


def build(name: str):
    seeds = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}
    if name.startswith("seed_d"):
        d = int(name[len("seed_d"):])
        return d, load_seed(d, seeds[d])
    I4 = load_seed(4, 108)
    I5 = load_seed(5, 367)
    if name == "dense_d9":
        return 9, [a + b for a in I4 for b in I5]
    if name == "dense_d10":
        return 10, [a + b for a in I5 for b in I5]
    raise KeyError(name)


def maxrss_bytes() -> int:
    v = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(v) if sys.platform == "darwin" else int(v) * 1024


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", default="seed_d4,seed_d5,seed_d6,seed_d7,seed_d8")
    ap.add_argument("--methods", default="bigint,direct")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    spec = importlib.util.spec_from_file_location("shared_verify", str(SHARED))
    sv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sv)  # type: ignore[union-attr]
    out = {"shared_verifier": str(SHARED), "results": []}
    for name in [c.strip() for c in args.cases.split(",") if c.strip()]:
        d, pts = build(name)
        entry = {"case": name, "d": d, "M": len(pts), "methods": {}}
        for method in [m.strip() for m in args.methods.split(",") if m.strip()]:
            before = maxrss_bytes()
            t0 = time.perf_counter()
            if method == "bigint":
                conf, pair = sv.conflict_bigint_bitmask(pts, d)
            elif method == "direct":
                conf, pair = sv.conflict_direct_cyclic(pts, d)
            else:
                raise ValueError(method)
            wall = time.perf_counter() - t0
            after = maxrss_bytes()
            entry["methods"][method] = {
                "conflict": bool(conf),
                "pair": None if pair is None else list(pair),
                "wall_s": wall,
                "rss_peak_mib": after / 1048576.0,
                "rss_delta_mib": (after - before) / 1048576.0,
            }
            print(f"{name} {method}: conflict={bool(conf)} wall={wall:.3f}s rss_delta={(after-before)/1048576:.1f}MiB", file=sys.stderr)
        out["results"].append(entry)
    text = json.dumps(out, indent=2, sort_keys=True) + "\n"
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text)
        print(f"wrote {args.out}", file=sys.stderr)
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
