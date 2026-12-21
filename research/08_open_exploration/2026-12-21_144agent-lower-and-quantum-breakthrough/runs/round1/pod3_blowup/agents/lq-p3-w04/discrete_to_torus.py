#!/usr/bin/env python3
"""CLI: discrete Z_7^d witness -> exact rational continuous-torus witness.

    L(a)_i = a_i / 2   in {0, 1/2, 1, 3/2, 2, 5/2, 3} subset [0, 7/2)

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      discrete_to_torus.py --input DISCRETE.json --output TORUS.json [--report REPORT.json] \
      [--witness-id ID]

Exact isometry: d_T(a/2, b/2) = d_7(a, b) / 2, so the discrete condition
d_7 >= 2 is equivalent to the torus condition d_T >= 1, and T(L(a)) = a.
Exit codes: 0 accepted and output written; 1 witness rejected by exact checks;
2 I/O / usage / internal error.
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
    ap.add_argument("--input", required=True, help="discrete_z7 witness JSON")
    ap.add_argument("--output", required=True, help="continuous_torus witness JSON to write")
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
        W = ec.parse_discrete_witness(obj)
    except ec.WitnessError as exc:
        report = {
            "tool": "discrete_to_torus.py",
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
    torus_pts = ec.half_lift_points(src_pts)

    out_id = args.witness_id or (W["witness_id"] + "-half-lift-torus")
    out_obj = ec.make_torus_witness(
        out_id,
        d,
        torus_pts,
        source={
            "pod": "pod3_blowup",
            "agent": "lq-p3-w04",
            "method": "reverse lift a -> a/2 (exact rational strings) of a discrete Z_7^d witness",
            "script": "discrete_to_torus.py",
            "input_witness_id": W["witness_id"],
            "input_sha256": in_sha,
        },
        notes=(
            "Exact rational torus packing obtained by the reverse lift "
            "L(a)_i = a_i/2. Isometry: d_T(a/2,b/2)=d_7(a,b)/2; "
            "T(L(a))=a exactly."
        ),
    )

    try:
        V = ec.parse_torus_witness(out_obj)
    except ec.WitnessError as exc:
        print(
            "INTERNAL ERROR: reverse-lifted torus failed verification: " + str(exc),
            file=sys.stderr,
        )
        return 2

    text = ec.write_json(out_path, out_obj)
    out_sha = ec.sha256_bytes(text.encode("utf-8"))

    dr = W["report"]
    tr = V["report"]
    disc_min = dr.get("min_cyclic_linf_discrete")
    torus_min = tr.get("min_cyclic_linf")
    relation_ok = True
    if disc_min is not None and torus_min is not None:
        relation_ok = Fraction(torus_min) == Fraction(int(disc_min), 2)
    # exact section check T(L(a)) = a on every output coordinate
    section_ok = ec.floor2_points(V["points"]) == tuple(tuple(p) for p in src_pts)

    report = {
        "tool": "discrete_to_torus.py",
        "accepted": True,
        "input": str(in_path),
        "input_sha256": in_sha,
        "output": str(out_path),
        "output_sha256": out_sha,
        "input_witness_id": W["witness_id"],
        "output_witness_id": out_id,
        "d": d,
        "M": M,
        "map": "L(a)_i = a_i / 2, exact Fraction arithmetic",
        "input_discrete_verification": dr,
        "output_torus_verification": tr,
        "min_cyclic_linf_discrete": disc_min,
        "min_cyclic_linf_torus": torus_min,
        "relation_torus_min_equals_discrete_min_over_2": bool(relation_ok),
        "section_floor_of_reverse_lift_equals_input": bool(section_ok),
        "output_file_sha256": out_sha,
    }
    if args.report:
        ec.write_json(args.report, report)
    print(
        "ACCEPTED: d=%d M=%d discrete_min=%s torus_min=%s out=%s sha256=%s"
        % (d, M, disc_min, torus_min, out_path, out_sha)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
