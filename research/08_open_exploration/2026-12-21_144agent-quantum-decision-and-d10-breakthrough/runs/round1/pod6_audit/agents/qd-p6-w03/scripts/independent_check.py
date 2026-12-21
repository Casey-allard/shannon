#!/usr/bin/env python3
"""Independent exact reimplementation of the continuous_torus acceptance contract.

Does NOT import the pinned verifier. It re-parses each fixture from raw bytes with
its own strict JSON reader, re-checks the documented schema/envelope, and
computes the cyclic L_infinity condition by two mathematically independent exact
methods:
  A) fractions.Fraction: cyc_k = min(dx, 7/2 - dx) using the 7/4 symmetry split.
  B) integer LCM scaling: D = lcm(denominators) made even, P = 7D/2,
     cyc_k >= 1  <=>  min(|a_k-b_k|, P-|a_k-b_k|) >= D.

Outputs captured/independent_check.json and exits nonzero on any disagreement
with EXPECTED.json or between methods A and B.
"""
from __future__ import annotations

import json
import math
import re
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
FIX = HERE / "fixtures"
EXPECTED = HERE / "EXPECTED.json"
OUT = HERE / "captured" / "independent_check.json"
HALF = Fraction(7, 2)
RAT_RE = re.compile(r"[+-]?[0-9]+(?:/[0-9]+)?", re.ASCII)


class OwnError(Exception):
    pass


def _pairs_hook(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise OwnError(f"duplicate key {key!r}")
        obj[key] = value
    return obj


def _reject_constant(token):
    raise OwnError(f"non-finite token {token}")


def _finite_float(token):
    try:
        value = float(token)
    except Exception as exc:  # pragma: no cover
        raise OwnError(f"bad number {token}: {exc}") from exc
    if not math.isfinite(value):
        raise OwnError(f"non-finite number {token}")
    return value


def strict_loads(raw: bytes):
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise OwnError("invalid utf-8") from exc
    try:
        return json.loads(text, object_pairs_hook=_pairs_hook,
                          parse_constant=_reject_constant,
                          parse_float=_finite_float)
    except OwnError:
        raise
    except Exception as exc:
        raise OwnError("invalid JSON: " + str(exc).strip().splitlines()[0]) from exc


def parse_coord(value):
    if type(value) is int:
        return Fraction(value)
    if type(value) is bool:
        raise OwnError("boolean coordinate")
    if isinstance(value, str):
        if RAT_RE.fullmatch(value) is None:
            raise OwnError("bad rational string")
        try:
            return Fraction(value)
        except (ValueError, ZeroDivisionError) as exc:
            raise OwnError("bad rational") from exc
    raise OwnError("bad coordinate type " + type(value).__name__)


def evaluate(raw: bytes):
    out = {"accepted": False, "reasons": [], "math": None}
    try:
        obj = strict_loads(raw)
    except OwnError as exc:
        out["reasons"] = ["strict_json: " + str(exc)]
        return out
    if not isinstance(obj, dict):
        out["reasons"] = ["dispatch: not an object"]
        return out
    kind = obj.get("manifest_kind", obj.get("kind"))
    if kind != "continuous_torus":
        out["reasons"] = [f"dispatch: kind {kind!r}"]
        return out

    fails = []
    if obj.get("kind") != "continuous_torus":
        fails.append("kind")
    wid = obj.get("witness_id")
    if not (isinstance(wid, str) and bool(wid.strip())):
        fails.append("witness_id")
    src = obj.get("source")
    if not (isinstance(src, dict) and all(
            isinstance(src.get(k), str) and bool(src.get(k, "").strip())
            for k in ("pod", "agent", "method"))):
        fails.append("source")
    if "notes" in obj and not isinstance(obj.get("notes"), str):
        fails.append("notes_type")
    d = obj.get("d")
    d_ok = type(d) is int and 1 <= d <= 16
    if not d_ok:
        fails.append("d")
    claimed = obj.get("claimed_M")
    c_ok = type(claimed) is int and claimed >= 1
    if not c_ok:
        fails.append("claimed_M")
    points = obj.get("points")
    p_ok = isinstance(points, list)
    if not p_ok:
        fails.append("points_list")

    math_info = None
    if d_ok and p_ok and c_ok:
        if claimed != len(points):
            fails.append("claimed_M_matches")
        parsed = []
        errs = []
        for idx, point in enumerate(points):
            if not isinstance(point, list):
                errs.append(f"point {idx} not a list")
                continue
            if len(point) != d:
                errs.append(f"point {idx} wrong length")
                continue
            row = []
            good = True
            for value in point:
                try:
                    x = parse_coord(value)
                except OwnError as exc:
                    errs.append(f"point {idx}: {exc}")
                    good = False
                    break
                if not (0 <= x < HALF):
                    errs.append(f"point {idx}: out of range")
                    good = False
                    break
                row.append(x)
            if good:
                parsed.append(tuple(row))
        if errs:
            fails.append("coords")
        else:
            if len(set(parsed)) != len(parsed):
                fails.append("duplicates")
            # Method A: Fraction arithmetic.
            conflict_a = None
            minmax = None
            for i in range(len(parsed)):
                for j in range(i + 1, len(parsed)):
                    maxd = Fraction(0)
                    for k in range(d):
                        dx = abs(parsed[i][k] - parsed[j][k])
                        # dx in [0, 7/2); reflection symmetry split at 7/4
                        cyc = dx if dx <= HALF / 2 else HALF - dx
                        if cyc > maxd:
                            maxd = cyc
                    if conflict_a is None and maxd < 1:
                        conflict_a = (i, j, maxd)
                    if minmax is None or maxd < minmax:
                        minmax = maxd
            # Method B: exact integer scaling, common denominator made even.
            D = 1
            for point in parsed:
                for x in point:
                    D = math.lcm(D, x.denominator)
            if D % 2:
                D *= 2
            P = 7 * D // 2
            A = [[int(x * D) for x in point] for point in parsed]
            conflict_b = None
            for i in range(len(A)):
                for j in range(i + 1, len(A)):
                    far = False
                    for k in range(d):
                        delta = abs(A[i][k] - A[j][k])
                        if min(delta, P - delta) >= D:
                            far = True
                            break
                    if not far:
                        conflict_b = (i, j)
                        break
                if conflict_b is not None:
                    break
            agree = ((conflict_a is None) == (conflict_b is None))
            if conflict_a is not None and conflict_b is not None:
                agree = agree and conflict_a[:2] == conflict_b
            if not agree:
                fails.append("independent_method_disagreement")
            if conflict_a is not None:
                fails.append("conflict")
            math_info = {
                "M": len(parsed),
                "d": d,
                "unique_points": len(set(parsed)),
                "method_A_fraction_conflict_pair": list(conflict_a[:2]) if conflict_a else None,
                "method_A_conflict_chebyshev_distance": str(conflict_a[2]) if conflict_a else None,
                "method_B_integer_conflict_pair": list(conflict_b) if conflict_b else None,
                "methods_agree": agree,
                "min_pair_chebyshev_distance": str(minmax) if minmax is not None else None,
                "min_pair_chebyshev_ge_1": (minmax >= 1) if minmax is not None else None,
                "scaled_P_digits": len(str(P)),
            }
    out["accepted"] = not fails
    out["reasons"] = fails
    out["math"] = math_info
    return out


def main():
    expected = json.loads(EXPECTED.read_text(encoding="utf-8"))
    entries = []
    verdict_mismatches = 0
    method_disagreements = 0
    math_assertion_failures = 0
    for fixture in expected["fixtures"]:
        fid = fixture["id"]
        raw = (FIX / fixture["file"]).read_bytes()
        res = evaluate(raw)
        exp_acc = fixture["expected"]["accepted"]
        failures = []
        if res["accepted"] != exp_acc:
            failures.append(f"verdict mismatch: independent={res['accepted']} expected={exp_acc}")
            verdict_mismatches += 1
        m = res["math"]
        if m is not None and not m["methods_agree"]:
            failures.append("method A/B disagreement")
            method_disagreements += 1
        cat = fixture["category"]
        if exp_acc:
            # M=1 is vacuously a valid packing (no pairs to check)
            pair_ok = (m is not None and m["methods_agree"] and
                       (m["M"] < 2 or m["min_pair_chebyshev_ge_1"] is True))
            if not pair_ok:
                failures.append("accepted fixture lacks independent min-distance>=1 certificate")
                math_assertion_failures += 1
        elif cat in ("conflict_strictly_below_one", "duplicates") and m is not None:
            if m["method_A_fraction_conflict_pair"] is None or not m["methods_agree"]:
                failures.append("conflict fixture lacks agreed independent conflict pair")
                math_assertion_failures += 1
        entries.append({
            "id": fid,
            "category": cat,
            "expected_accepted": exp_acc,
            "independent_accepted": res["accepted"],
            "independent_reasons": res["reasons"],
            "math": m,
            "assertions_ok": not failures,
            "assertion_failures": failures,
        })
    summary = {
        "checked": len(entries),
        "verdict_agreements": len(entries) - verdict_mismatches,
        "verdict_mismatches": verdict_mismatches,
        "method_disagreements": method_disagreements,
        "math_assertion_failures": math_assertion_failures,
        "all_ok": verdict_mismatches == 0 and method_disagreements == 0 and math_assertion_failures == 0,
    }
    document = {
        "tool": "independent_check.py",
        "schema": "pod6-torus-independent-check/1",
        "agent": "qd-p6-w03",
        "note": "Independent reimplementation; does not import checks/verify_lower_and_quantum.py.",
        "summary": summary,
        "fixtures": entries,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(document, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
                   encoding="utf-8")
    print(json.dumps(summary, sort_keys=True))
    return 0 if summary["all_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
