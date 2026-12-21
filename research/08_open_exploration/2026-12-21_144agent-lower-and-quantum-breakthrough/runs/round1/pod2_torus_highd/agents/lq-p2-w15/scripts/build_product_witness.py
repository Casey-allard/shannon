#!/usr/bin/env python3
"""CLI: exact Cartesian product of two WITNESS_FORMAT files -> product witness.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    build_product_witness.py A.json B.json --out product.json [--cert-out cert.json]
    [--force-torus] [--witness-id ID]

Both inputs are verified exactly before multiplying.  Output coordinates are
exact rationals in [0,7/2): token "p" or "p/q"; no floats are emitted.
For discrete x discrete the product stays in Z_7^{d1+d2} (concatenation);
if either factor is a continuous torus packing (or --force-torus) the product
is a continuous-torus witness with each discrete factor embedded via x -> x/2.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import product_core as pc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cert-out", default=None)
    ap.add_argument("--force-torus", action="store_true")
    ap.add_argument("--witness-id", default=None)
    args = ap.parse_args()

    obj1, v1 = pc.load_and_verify(args.a)
    obj2, v2 = pc.load_and_verify(args.b)
    result = {"inputs": [
        {"path": args.a, "sha256": obj1["_sha256"], "ok": v1["ok"],
         "witness_id": obj1["witness_id"], "kind": obj1["kind"], "d": obj1["d"],
         "M": len(obj1["_points"])},
        {"path": args.b, "sha256": obj2["_sha256"], "ok": v2["ok"],
         "witness_id": obj2["witness_id"], "kind": obj2["kind"], "d": obj2["d"],
         "M": len(obj2["_points"])},
    ]}
    if not (v1["ok"] and v2["ok"]):
        result["ok"] = False
        result["reason"] = "input factor verification failed"
        print(json.dumps(result, indent=1, sort_keys=True))
        sys.exit(1)

    w = pc.build_product(obj1, obj2, force_torus=args.force_torus,
                         witness_id=args.witness_id)
    if len(w["points"]) > pc.MAX_EXPLICIT_POINTS:
        result["ok"] = False
        result["reason"] = f"M={len(w['points'])} exceeds explicit limit {pc.MAX_EXPLICIT_POINTS}"
        print(json.dumps(result, indent=1, sort_keys=True))
        sys.exit(2)
    out_path = Path(args.out)
    sha = pc.write_witness_json(w, out_path)
    cert = pc.verify_implicit_product(
        [obj1, obj2], expected_d=w["d"], expected_M=w["claimed_M"],
        product_kind=w["kind"])
    cert["output"] = {"path": str(out_path), "sha256": sha,
                      "witness_id": w["witness_id"], "kind": w["kind"],
                      "d": w["d"], "M": w["claimed_M"]}
    cert["inputs"] = result["inputs"]
    result.update({"ok": bool(cert["ok"]), "output": cert["output"],
                   "bound": cert["bound"], "implicit_certificate": cert})
    if args.cert_out:
        Path(args.cert_out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.cert_out).write_text(json.dumps(cert, indent=1, sort_keys=True) + "\n")
    print(json.dumps(result, indent=1, sort_keys=True))
    sys.exit(0 if result["ok"] else 1)


if __name__ == "__main__":
    main()
