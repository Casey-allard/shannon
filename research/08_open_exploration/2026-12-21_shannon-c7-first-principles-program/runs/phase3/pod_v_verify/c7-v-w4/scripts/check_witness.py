#!/usr/bin/env python3
"""Independent exact verifier for an independent-set (code) witness in C7^d.

Conflict relation (strong power, matching the row-dep paper convention):
x ~ y  iff  x_i - y_i in {0,+1,-1} mod 7 for EVERY coordinate i.
A code is a set of pairwise non-related words.  Equality is excluded for
distinct words, so a conflict pair is x != y with all coordinate diffs in
{0,+-1}.

Verification algorithm is exact (no numerics):
  * coordinates must be integers in 0..6
  * duplicate words rejected
  * for d <= 8 (or small M) split coordinates in two halves and index by the
    first half; for each x enumerate the <=3^d1 compatible first halves and
    test the second half coordinatewise.
  * a second, fully independent pairwise check is run for M<=4000.

Input formats accepted:
  JSON  list of lists of ints                [[0,1,...], ...]
        list of digit strings               ["012345", ...]
        {"d": d, "points": ...}             (points same shapes)
        {"d": d, "points": ["000...", ...]}
  text  one word per line: digits (no spaces) or space/comma separated ints.

Exit code 0 iff valid code (and expected size, if --expect given).
"""
from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction

import auditlib as AL


def load_points(path, d_override=None):
    with open(path, "r") as fh:
        raw = fh.read().strip()
    d = d_override
    if raw[:1] in "[{":
        obj = json.loads(raw)
        if isinstance(obj, dict):
            d = obj.get("d", d)
            pts = obj.get("points", obj.get("code", obj.get("words")))
            if pts is None and "rows" in obj:
                # row-structured certificate: rows = list of lists of points
                rows = obj["rows"]
                pts = [tuple(p) for row in rows for p in row]
            elif pts is None:
                raise SystemExit("JSON dict has no points/code/words/rows field")
        else:
            pts = obj
    else:
        pts = []
        for line in raw.splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if " " in line or "," in line:
                pts.append([int(t) for t in line.replace(",", " ").split()])
            else:
                pts.append(line)

    def norm(p):
        if isinstance(p, str):
            return tuple(int(c) for c in p)
        if isinstance(p, (int,)):
            return None
        return tuple(int(c) for c in p)

    pts = [norm(p) for p in pts]
    if any(p is None for p in pts):
        raise SystemExit("points must be sequences or digit strings")
    if not pts:
        raise SystemExit("empty code")
    d0 = len(pts[0])
    if d is None:
        d = d0
    if d != d0:
        raise SystemExit(f"d mismatch: declared {d}, point length {d0}")
    return list(pts), d


def check(points, d):
    """Return (ok, info dict)."""
    M = len(points)
    bad = []
    for p in points:
        if len(p) != d:
            bad.append(("length", p))
        for c in p:
            if not (0 <= c <= 6):
                bad.append(("range", p))
                break
    if bad:
        return False, {"M": M, "error": "bad coordinate(s)", "examples": bad[:5],
                       "duplicates": 0, "conflicts": None}
    S = set(points)
    if len(S) != M:
        return False, {"M": M, "error": "duplicate words", "unique": len(S),
                       "conflicts": None}
    pts = list(points)

    # ---- method 1: split index
    d1 = d // 2
    d2 = d - d1
    buckets = {}
    for p in pts:
        buckets.setdefault(p[:d1], []).append(p)
    # enumerate all compatible first halves for a given prefix
    def compat_prefixes(pref):
        opts = [((c - 1) % 7, c, (c + 1) % 7) for c in pref]
        return __import__("itertools").product(*opts)

    conflict = None
    tests = 0
    for p in pts:
        for q1 in compat_prefixes(p[:d1]):
            for q in buckets.get(q1, ()):
                if q == p:
                    continue
                tests += 1
                if all((q[d1 + k] - p[d1 + k]) % 7 in (0, 1, 6) for k in range(d2)):
                    if conflict is None:
                        conflict = (p, q)
                    break
            if conflict is not None:
                break
        if conflict is not None:
            break
    if conflict is not None:
        return False, {"M": M, "error": "conflict", "conflict": [list(conflict[0]), list(conflict[1])],
                       "conflicts": 1}

    # ---- method 2: independent pairwise check for small M
    pw_ok = None
    if M <= 4000:
        pw_ok = True
        for i in range(M):
            for j in range(i + 1, M):
                if all((pts[i][k] - pts[j][k]) % 7 in (0, 1, 6) for k in range(d)):
                    pw_ok = False
                    return False, {"M": M, "error": "conflict(pairwise)",
                                   "conflict": [list(pts[i]), list(pts[j])],
                                   "conflicts": 1}
    return True, {"M": M, "error": None, "conflicts": 0,
                  "split_tests": tests, "pairwise_checked": bool(pw_ok)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("--d", type=int, default=None)
    ap.add_argument("--expect", type=int, default=None)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    pts, d = load_points(args.input, args.d)
    ok, info = check(pts, d)
    info["d"] = d
    info["input"] = args.input
    if args.expect is not None:
        info["expect"] = args.expect
        info["size_matches_expect"] = (info["M"] == args.expect)
    if ok:
        info["rate_bracket"] = AL.bracket_rate(info["M"], d)
    if args.json_out:
        with open(args.json_out, "w") as f:
            json.dump(info, f, indent=2)
    print(json.dumps(info, indent=2))
    if not ok:
        sys.exit(1)
    if args.expect is not None and info["M"] != args.expect:
        sys.exit(2)


if __name__ == "__main__":
    main()
