#!/usr/bin/env python3
"""CLI: exact rational continuous-torus witness -> discrete Z_7^d witness.

    T(x)_i = floor(2*x_i) mod 7   (x_i in [0, 7/2), exact Fractions)

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      torus_to_discrete.py --input TORUS.json --output DISCRETE.json [--report REPORT.json] \
      [--witness-id ID]

Exit codes: 0 accepted and output written; 1 witness rejected by exact checks;
2 I/O / usage / internal error.  Floats are rejected; coordinates must be
exact rational strings "p" or "p/q" (JSON integers are also accepted).
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import exact_core as ec  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True, help="continuous_torus witness JSON")
    ap.add_argument("--output", required=True, help="discrete_z7 witness JSON to write")
    ap.add_argument("--report", default=None, help="optional exact verification report JSON")
    ap.add_argument("--witness-id", default=None, help="override output witness_id")
    args = ap.parse_args(argv)

    in_path = Path(args.input)
    out_path = Path(args.output)
    try:
        raw = in_path.read_bytes()
        obj = json.loads(raw.decode("utf-8"))
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: cannot read JSON input {in_path}: {exc}", file=sys.stderr)
        return 2
    in_sha = ec.sha256_bytes(raw)

    try:
        W = ec.parse_torus_witness(obj)
    except ec.WitnessError as exc:
        report = {
            "tool": "torus_to_discrete.py",
            "accepted": False,
            "input": str(in_path),
            "input_sha256": in_sha,
            "error": str(exc),
            "details": exc.details,
        }
        if args.report:
            ec.write_json(args.report, report)
        print("REJECTED: " + str(exc), file=sys.stderr)
        return 1

    d = W["d"]
    M = W["M"]
    src_pts = W["points"]
    disc_pts = ec.floor2_points(src_pts)

    out_id = args.witness_id or (W["witness_id"] + "-floor2-z7")
    out_obj = ec.make_discrete_witness(
        out_id,
        d,
        disc_pts,
        source={
            "pod": "pod3_blowup",
            "agent": "lq-p3-w04",
            "method": "floor(2*x) mod 7 coordinatewise on exact rational torus witness",
            "script": "torus_to_discrete.py",
            "input_witness_id": W["witness_id"],
            "input_sha256": in_sha,
        },
        notes=(
            "Exact Z_7^d independent set obtained by the floor(2x) lift "
            "from a verified exact rational continuous-torus packing. "
            "Theorem: torus cyclic L-infinity >= 1 implies discrete cyclic "
            "L-infinity >= 2, so the image is distinct and independent."
        ),
    )

    # Verify the produced discrete witness with the strict parser / both
    # independent exact integer checks.
    try:
        V = ec.parse_discrete_witness(out_obj)
    except ec.WitnessError as exc:
        print(
            "INTERNAL ERROR: floor image failed discrete verification: " + str(exc),
            file=sys.stderr,
        )
        return 2

    text = ec.write_json(out_path, out_obj)
    out_sha = ec.sha256_bytes(text.encode("utf-8"))

    tr = W["report"]
    dr = V["report"]
    torus_min = tr.get("min_cyclic_linf")
    disc_min = dr.get("min_cyclic_linf_discrete")
    relation_ok = True
    if torus_min is not None and disc_min is not None:
        relation_ok = Fraction(torus_min) >= 1 and int(disc_min) >= 2

    report = {
        "tool": "torus_to_discrete.py",
        "accepted": True,
        "input": str(in_path),
        "input_sha256": in_sha,
        "output": str(out_path),
        "output_sha256": out_sha,
        "input_witness_id": W["witness_id"],
        "output_witness_id": out_id,
        "d": d,
        "M": M,
        "map": "T(x)_i = floor(2*x_i) mod 7, exact Fraction arithmetic",
        "input_torus_verification": tr,
        "output_discrete_verification": dr,
        "min_cyclic_linf_torus": torus_min,
        "min_cyclic_linf_discrete": disc_min,
        "relation_torus_ge_1_implies_discrete_ge_2": bool(relation_ok),
        "output_points_distinct": dr.get("distinct") and
            len(set(tuple(p) for p in disc_pts)) == M,
        "output_file_sha256": out_sha,
    }
    if args.report:
        ec.write_json(args.report, report)
    print(
        "ACCEPTED: d=%d M=%d torus_min=%s discrete_min=%s out=%s sha256=%s"
        % (d, M, torus_min, disc_min, out_path, out_sha)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
