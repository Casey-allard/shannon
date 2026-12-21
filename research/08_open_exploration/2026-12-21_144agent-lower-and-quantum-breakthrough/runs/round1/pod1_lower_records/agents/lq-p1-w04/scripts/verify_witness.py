#!/usr/bin/env python3
"""Independent two-method exact verifier for discrete Z_7^d witness JSON.

Usage:
  python3 -B -W error verify_witness.py WITNESS.json [--out REPORT.json]

Checks WITNESS_FORMAT.md requirements:
- kind == "discrete_z7"; integer d; claimed_M == len(points);
- every point has d integer coords in [0,6]; all points distinct;
- zero conflicts by (i) big-int bitmask closed-neighbourhood intersection and
  (ii) direct pairwise cyclic-coordinate / Chebyshev test.
Also prints SHA-256 of the witness file bytes and canonical points JSON.
"""
import argparse
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import c7common as C  # noqa: E402


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("witness")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    raw = open(args.witness, "rb").read()
    w = json.loads(raw.decode("utf-8"))
    d = w.get("d")
    points = w.get("points")
    claimed = w.get("claimed_M")
    report = {
        "witness_path": args.witness,
        "witness_file_sha256": sha256_file(args.witness),
        "witness_file_bytes": len(raw),
        "witness_id": w.get("witness_id"),
        "kind": w.get("kind"),
        "d": d,
        "claimed_M": claimed,
        "source": w.get("source"),
    }
    errors = []
    if w.get("kind") != "discrete_z7":
        errors.append("kind != discrete_z7")
    if not isinstance(d, int) or isinstance(d, bool) or not (1 <= d <= 16):
        errors.append("d must be integer in 1..16")
    if not isinstance(claimed, int) or isinstance(claimed, bool):
        errors.append("claimed_M must be integer")
    if errors:
        report["errors"] = errors
        report["pass"] = False
    else:
        try:
            v, pts = C.verify_discrete(points, d, claimed_M=claimed)
            report.update(v)
        except ValueError as e:
            report["errors"] = [str(e)]
            report["pass"] = False
    text = json.dumps(report, indent=2, sort_keys=True)
    print(text)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text + "\n")
    return 0 if report.get("pass") else 1


if __name__ == "__main__":
    sys.exit(main())
