#!/usr/bin/env python3
"""Fresh exact check of a large discrete_z7 witness using the pinned verifier's
own exact `conflict_bigint_grid` algorithm (7^d-cell bitset over {-1,0,1}^d
cyclic digit shifts).  Used only for d=11 witnesses where the pinned verifier's
default d>10 index-bitset path is ~29 min per witness; the grid algorithm is
the pinned verifier's exact method A for d<=10 and is mathematically identical
for d=11 (exact big-integer shifts, no floats).
"""
import argparse
import importlib.util
import json
import resource
import time
from pathlib import Path

HERE = Path(__file__).resolve()
CAMPAIGN = HERE.parents[4]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("witness")
    ap.add_argument("--json-out", required=True)
    args = ap.parse_args()
    spec = importlib.util.spec_from_file_location(
        "vlq", CAMPAIGN / "checks/verify_lower_and_quantum.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    p = Path(args.witness)
    obj = json.loads(p.read_bytes())
    out = {"tool": "pinned_grid_check.py", "path": str(p), "ok": False}
    try:
        d = obj.get("d")
        pts = obj.get("points")
        claimed = obj.get("claimed_M")
        structural_errors = []
        if not (isinstance(d, int) and 1 <= d <= 16):
            structural_errors.append("d")
        if not (isinstance(claimed, int) and claimed >= 1):
            structural_errors.append("claimed_M")
        if not isinstance(pts, list) or len(pts) != claimed:
            structural_errors.append("claimed_M_matches")
        if isinstance(pts, list):
            for x in pts:
                if not isinstance(x, list) or len(x) != d or any(
                        type(v) is not int or not (0 <= v <= 6) for v in x):
                    structural_errors.append("points_integer_range")
                    break
        uniq = len(set(tuple(x) for x in pts)) if isinstance(pts, list) else 0
        out.update({"d": d, "M": len(pts) if isinstance(pts, list) else None,
                    "claimed_M": claimed, "unique_points": uniq,
                    "structural_errors": structural_errors})
        t0 = time.time()
        conf, pair = m.conflict_bigint_grid(pts, d)
        dt = time.time() - t0
        out.update({
            "method": "pinned conflict_bigint_grid (7^d-cell exact bigint shifts)",
            "conflict": bool(conf), "pair": list(pair) if pair else None,
            "seconds": round(dt, 3),
            "max_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 1),
            "ok": bool(not structural_errors and uniq == len(pts) and not conf),
            "bound_certificate": m.exact_bound_certificate(len(pts), d),
        })
    except Exception as exc:
        out["error"] = f"{type(exc).__name__}: {exc}"
    Path(args.json_out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "bound_certificate"},
                     sort_keys=True))
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
