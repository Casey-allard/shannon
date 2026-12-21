#!/usr/bin/env python3
"""Probe Python 3.15 fractions.Fraction parsing semantics (no third-party code).

Writes fraction_semantics.json next to this script.  Read-only with respect to
the rest of the repository.
"""
from __future__ import annotations

import json
import math
import platform
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent

STRINGS = [
    "0", "1", "3", "4", "7", "10",
    "1/2", "2/4", "6/9", "7/2", "14/4", "6/2", "3/1", "0/1", "1/1", "2/2",
    "01/2", "1/02", "00", "03", "001", "000",
    "+1/2", "+1", "+0", "+3/1",
    " 1/2", "1/2 ", " 1/2 ", "\t1/2\n", "1 / 2", "1/ 2", "1 /2",
    "0.5", "1.0", "1.", "0.50", ".5", "5e-1", "1E0", "1e+0", "0.0", "-0.0",
    "1_0/2", "1_0", "١/٢", "１２", "１/２",
    "1/0", "0/0", "1/00", "-1/0", "2/-4", "1/-2", "-1/-2",
    "-1/2", "-1", "-0", "-0/1", "-0/2", "-3/1",
    "/2", "1/", "1//2", "1/2/3", "abc", "", "NaN", "Infinity", "inf", "nan",
    "1.2.3", "   ", "++1/2", "+-1/2", "0x10", "1/2.0", "1e-1/2",
]

RAW_VALUES = [
    ("int_1", 1), ("int_0", 0), ("int_-1", -1), ("int_4", 4),
    ("float_0.5", 0.5), ("float_1.0", 1.0), ("float_3.0", 3.0),
    ("float_3.5", 3.5), ("float_-0.0", -0.0), ("float_nan", float("nan")),
    ("float_inf", float("inf")), ("bool_true", True), ("bool_false", False),
    ("none", None), ("list_[1,2]", [1, 2]), ("list_empty", []),
    ("dict", {"p": 1, "q": 2}),
]


def probe_value(v):
    rec = {"python_type": type(v).__name__, "repr": repr(v)}
    try:
        f = Fraction(v)
    except BaseException as exc:  # noqa: BLE001 - deliberately record every outcome
        rec["outcome"] = "exception"
        rec["exception"] = type(exc).__name__
        rec["message"] = str(exc)
        rec["value"] = None
    else:
        rec["outcome"] = "ok"
        rec["value"] = f"{f.numerator}/{f.denominator}"
        rec["float_value"] = float(f)
    return rec


def probe_string(s):
    rec = {"input_repr": repr(s), "is_ascii": s.isascii()}
    try:
        f = Fraction(s)
    except BaseException as exc:  # noqa: BLE001
        rec["outcome"] = "exception"
        rec["exception"] = type(exc).__name__
        rec["message"] = str(exc)
        rec["value"] = None
    else:
        rec["outcome"] = "ok"
        rec["value"] = f"{f.numerator}/{f.denominator}"
        rec["float_value"] = float(f)
    return rec


def main() -> int:
    out = {
        "python": sys.version,
        "platform": platform.platform(),
        "isinstance_true_int": isinstance(True, int),
        "isinstance_true_fraction_type": type(True).__name__,
        "strings": {repr(s): probe_string(s) for s in STRINGS},
        "strings_list": [probe_string(s) for s in STRINGS],
        "raw_values": {name: probe_value(v) for name, v in RAW_VALUES},
        "raw_values_list": [
            dict(name=name, **probe_value(v)) for name, v in RAW_VALUES
        ],
        "json_constants_roundtrip": {},
    }
    import json as _json

    for token in ["NaN", "Infinity", "-Infinity"]:
        try:
            v = _json.loads(token)
            out["json_constants_roundtrip"][token] = {
                "json_loads": "ok",
                "python_type": type(v).__name__,
                "str": str(v),
                "math_isnan": isinstance(v, float) and math.isnan(v),
            }
        except BaseException as exc:  # noqa: BLE001
            out["json_constants_roundtrip"][token] = {
                "json_loads": "exception",
                "exception": type(exc).__name__,
            }
    (HERE / "fraction_semantics.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    # concise console table
    print(f"python: {out['python']}")
    print(f"isinstance(True, int) = {out['isinstance_true_int']}")
    for rec in out["strings_list"]:
        if rec["outcome"] == "ok":
            print(f"Fraction({rec['input_repr']:>14}) -> {rec['value']}")
        else:
            print(f"Fraction({rec['input_repr']:>14}) !! {rec['exception']}")
    for rec in out["raw_values_list"]:
        if rec["outcome"] == "ok":
            print(f"Fraction({rec['name']:>13}) -> {rec['value']}")
        else:
            print(f"Fraction({rec['name']:>13}) !! {rec['exception']}")
    for token, rec in out["json_constants_roundtrip"].items():
        print(f"json.loads({token!r}) -> {rec}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
