#!/usr/bin/env python3
"""Deterministic synthetic-packing benchmark for torus_verifier.py.

All packings and checks are exact Fraction arithmetic; timings are wall-clock
diagnostics only and never enter any acceptance decision.

Run from this directory with::

    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        benchmark_torus_verifier.py --json-out benchmark_output.json
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from fractions import Fraction
from itertools import product
from pathlib import Path
from typing import Any

import torus_verifier as tv


def make_fixture(points: list[list[str]], d: int, wid: str) -> dict[str, Any]:
    return {
        "witness_id": wid,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(points),
        "points": points,
        "source": {
            "pod": "pod6_verifier",
            "agent": "lq-p6-w02",
            "method": "synthetic rational benchmark",
        },
        "notes": "synthetic benchmark fixture; not a record candidate",
    }


def grid_packing(d: int) -> list[list[str]]:
    values = [Fraction(0), Fraction(7, 6), Fraction(7, 3)]
    return [[str(v) for v in tup] for tup in product(values, repeat=d)]


def perturbed_grid_packing(d: int) -> list[list[str]]:
    """Valid packing with non-uniform, coordinate-dependent denominators."""
    base = [Fraction(0), Fraction(7, 6), Fraction(7, 3)]

    def delta(k: int, t: int) -> Fraction:
        return Fraction((k + 1) * (t + 1), 1000 + 13 * k + 5 * t)

    out: list[list[str]] = []
    for tup in product(range(3), repeat=d):
        out.append([str(base[t] + delta(k, t)) for k, t in enumerate(tup)])
    return out


def coordinate_stats(points: list[list[str]]) -> dict[str, int]:
    values = [Fraction(x) for p in points for x in p]
    return {
        "denominator_count": len({x.denominator for x in values}),
        "max_denominator": max(x.denominator for x in values),
    }


def run_case(
    label: str,
    raw_points: list[list[str]],
    d: int,
    *,
    method: str,
    expect_packing_ok: bool,
) -> dict[str, Any]:
    obj = make_fixture(raw_points, d, "bench-" + label)
    t0 = time.perf_counter()
    rep = tv.verify_witness(obj, method=method)
    elapsed = time.perf_counter() - t0
    if rep.packing_ok != expect_packing_ok:
        raise AssertionError(
            "benchmark case %s: packing_ok=%r expected %r errors=%r"
            % (label, rep.packing_ok, expect_packing_ok, rep.errors)
        )
    out: dict[str, Any] = {
        "label": label,
        "d": d,
        "M": len(raw_points),
        "method": rep.pair_method,
        "packing_ok": rep.packing_ok,
        "status": rep.status,
        "seconds": round(elapsed, 6),
        "pair_metrics": rep.pair_metrics,
    }
    out.update(coordinate_stats(raw_points))
    if rep.conflict is not None:
        out["conflict_distance"] = rep.conflict["distance"]
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", default=None)
    args = parser.parse_args(argv)

    cases: list[dict[str, Any]] = []
    cases.append(
        run_case("grid_d5_brute", grid_packing(5), 5, method="brute", expect_packing_ok=True)
    )
    cases.append(
        run_case("grid_d5_kdtree", grid_packing(5), 5, method="kdtree", expect_packing_ok=True)
    )
    cases.append(
        run_case("grid_d5_cellhash", grid_packing(5), 5, method="cellhash", expect_packing_ok=True)
    )
    cases.append(
        run_case(
            "perturbed_d5_kdtree",
            perturbed_grid_packing(5),
            5,
            method="kdtree",
            expect_packing_ok=True,
        )
    )
    cases.append(
        run_case("grid_d6_kdtree", grid_packing(6), 6, method="kdtree", expect_packing_ok=True)
    )
    cases.append(
        run_case(
            "perturbed_d6_kdtree",
            perturbed_grid_packing(6),
            6,
            method="kdtree",
            expect_packing_ok=True,
        )
    )
    cases.append(
        run_case("grid_d7_kdtree", grid_packing(7), 7, method="kdtree", expect_packing_ok=True)
    )
    cases.append(
        run_case("grid_d8_kdtree", grid_packing(8), 8, method="kdtree", expect_packing_ok=True)
    )

    # Invalid control: perturb the second point of a valid d=5 packing into
    # conflict with the first point by 1/(10^9+7) in every coordinate.
    bad = [row[:] for row in grid_packing(5)]
    p0 = [Fraction(x) for x in bad[0]]
    eps = Fraction(1, 10**9 + 7)
    bad[1] = [str(p0[k] + eps) for k in range(5)]
    cases.append(
        run_case(
            "grid_d5_injected_conflict_kdtree",
            bad,
            5,
            method="kdtree",
            expect_packing_ok=False,
        )
    )

    payload = {
        "benchmark": "PASS",
        "python": sys.version.split()[0],
        "note": "timings are wall-clock diagnostics only; acceptance is exact Fraction arithmetic",
        "cases": cases,
    }
    text = json.dumps(payload, indent=2)
    if args.json_out is not None:
        Path(args.json_out).write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
