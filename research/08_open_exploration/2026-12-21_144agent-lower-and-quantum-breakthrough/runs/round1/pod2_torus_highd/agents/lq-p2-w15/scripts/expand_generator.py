#!/usr/bin/env python3
"""Expand a product generator spec into an explicit WITNESS_FORMAT JSON.

Usage:
  expand_generator.py spec.json --out witness.json [--max-points 200000]

Factors are multiplied in spec order.  For discrete x discrete the output is
discrete Z_7^{sum d}; if any factor is continuous (or spec kind is
continuous_torus) the output is a rational continuous-torus witness with each
discrete point mapped by x -> x/2 and all coordinates in [0,7/2).
Refuses to materialize more than --max-points points.
"""
from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import product_core as pc


def resolve_path(p: str) -> Path:
    path = Path(p)
    if not path.is_absolute():
        path = pc.CAMPAIGN_DIR / path
    return path


def load_factor(fac):
    path = resolve_path(fac["path"])
    actual_sha = pc.sha256_file(path)
    if fac.get("sha256") not in (None, actual_sha):
        raise ValueError(f"sha256 mismatch for factor {path}: spec {fac.get('sha256')} != {actual_sha}")
    kind = fac.get("kind") or "json"
    if path.suffix == ".json" and kind != "discrete_z7_txt":
        obj = pc.parse_witness(path)
        obj["_sha256"] = actual_sha
        if fac.get("witness_id"):
            obj["witness_id"] = fac["witness_id"]
        return obj
    d = int(fac["d"])
    pts = [tuple(int(x) for x in row) for row in pc.pe.load_points_txt(str(path), d)]
    return {"witness_id": fac.get("witness_id", path.stem), "kind": "discrete_z7",
            "d": d, "claimed_M": len(pts), "points": pts, "_points": pts,
            "_sha256": actual_sha, "_path": str(path)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("spec")
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-points", type=int, default=pc.MAX_EXPLICIT_POINTS)
    args = ap.parse_args()
    spec = json.loads(Path(args.spec).read_text())
    factors = [load_factor(f) for f in spec["factors"]]
    M = 1
    for f in factors:
        M *= len(f["_points"])
    d = sum(f["d"] for f in factors)
    if M > args.max_points:
        print(json.dumps({"ok": False, "reason": f"M={M} exceeds --max-points={args.max_points}"}))
        sys.exit(2)
    if spec.get("M") is not None and int(spec["M"]) != M:
        raise SystemExit(f"spec M {spec['M']} != actual product {M}")
    if spec.get("d") is not None and int(spec["d"]) != d:
        raise SystemExit(f"spec d {spec['d']} != actual product {d}")
    pk = spec.get("kind")
    if pk is None:
        pk = "discrete_z7" if all(f["kind"] == "discrete_z7" for f in factors) else "continuous_torus"
    if pk == "discrete_z7" and not all(f["kind"] == "discrete_z7" for f in factors):
        raise SystemExit("discrete product spec has a continuous factor")

    # Materialize full product directly from base factors (flat source list).
    if pk == "discrete_z7":
        pts = [()]
        for f in factors:
            pts = [a + b for a in pts for b in f["_points"]]
        w = {"witness_id": spec.get("witness_id", "pod2-w15-product"),
             "kind": "discrete_z7", "d": d, "claimed_M": len(pts),
             "points": [list(p) for p in pts],
             "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w15",
                        "method": "exact Cartesian product of verified factors (expanded from generator spec)",
                        "factors": [{"witness_id": f["witness_id"], "kind": f["kind"],
                                     "d": f["d"], "M": len(f["_points"]),
                                     "sha256": f.get("_sha256"), "path": f.get("_path")}
                                    for f in factors],
                        "product_map": "concatenation in Z_7^d"},
             "notes": spec.get("notes", "Exact discrete product expanded from generator spec.")}
    else:
        pts = [()]
        for f in factors:
            if f["kind"] == "discrete_z7":
                mapped = [tuple(Fraction(x, 2) for x in p) for p in f["_points"]]
            else:
                mapped = [tuple(p) for p in f["_points"]]
            pts = [a + b for a in pts for b in mapped]
        w = {"witness_id": spec.get("witness_id", "pod2-w15-product"),
             "kind": "continuous_torus", "d": d, "claimed_M": len(pts),
             "points": [[pc.frac_str(x) for x in p] for p in pts],
             "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w15",
                        "method": "exact Cartesian product of verified factors (expanded from generator spec)",
                        "factors": [{"witness_id": f["witness_id"], "kind": f["kind"],
                                     "d": f["d"], "M": len(f["_points"]),
                                     "sha256": f.get("_sha256"), "path": f.get("_path")}
                                    for f in factors],
                        "product_map": "continuous concatenation with discrete factors x -> x/2"},
             "notes": spec.get("notes", "Exact rational torus product expanded from generator spec.")}
    out = Path(args.out)
    sha = pc.write_witness_json(w, out)
    print(json.dumps({"ok": True, "out": str(out), "sha256": sha,
                      "d": d, "M": M, "kind": pk}, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
