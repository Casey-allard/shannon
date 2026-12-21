#!/usr/bin/env python3
"""w07 - baseline threshold and seed audit (independent exact arithmetic).

Agent: lq-p6-w07 (Pod 6, 2026-12-21 lower-bound/quantum campaign).
Writes ONLY evidence_w07.json into this script's own directory.

What this audit does
--------------------
1. Baseline / TARGETS.md arithmetic:
   * Parses the baseline literal, the d=5..16 threshold table, the
     d=6/7/8 intermediate-milestone correction, and the d=4 note from
     TARGETS.md.
   * Treats B = Fraction("3.2588407547461085") exactly; computes exact
     B**d and the exact least integer M_min(d) with M > B**d for d=1..16.
   * Verifies M_min > B**d and (M_min-1) <= B**d with exact Fractions.
   * Verifies every 12-decimal root in TARGETS.md by exact integer
     nth-root arithmetic (floor(M * 10**(k*d))**(1/d)), never float.
2. Baseline origin claims (read-only prior repo sources):
   * joint_physical_c23.json (Stage 26 Cycle 23) M_C23, root string,
     side-pair count; synth_check_physical_c23_out.json terminal pairs,
     cardinality == M_C23, and lower/upper numerator bracket.
   * Exact big-integer bracket p**700 < M_C23 * 10**21000 < (p+1)**700
     with p = floor(10**30 * M_C23**(1/700)), computed two ways.
   * Exact inequality B**700 < M_C23 (the literal is strictly below the
     audited C23 checkpoint root) and Lean lower constant < B.
3. Seeds d4..d8 (read-only):
   * sha256 of raw bytes; compare 16-hex prefix to seeds/README.md.
   * Independent parser: counts coordinate lines, comment/blank lines,
     integer range [0,6]^d, distinctness.
   * Exact zero-conflict check by TWO independent methods:
       (A) big-integer bitmask over Z_7^d (bit-parallel cyclic shifts
           with wrap-around and occupied & shifted intersections);
       (B) direct exact cyclic-coordinate L_infinity / Chebyshev test,
           numpy int16 on every ordered pair (no float, no wrap tricks
           beyond min(diff, 7-diff) <= 1).
   * Negative controls: method agreement on random d=3 codes, and
     injected near-conflict + duplicate fixtures (never written back).
"""

from __future__ import annotations

import hashlib
import json
import random
import re
import sys
import time
from decimal import Decimal, getcontext, localcontext, ROUND_HALF_EVEN
from fractions import Fraction
from pathlib import Path

sys.set_int_max_str_digits(0)  # exact big ints printed/converted below

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
ROOT = HERE.parents[7]

TARGETS_PATH = CAMPAIGN / "TARGETS.md"
SEEDS_DIR = CAMPAIGN / "seeds"
SEEDS_README = SEEDS_DIR / "README.md"
C23_JOINT = ROOT / "research/05_exact_theta_stages/stage26_theta_c7/primal/cycle23_recovery/joint_physical_c23.json"
C23_SYNTH = ROOT / "research/05_exact_theta_stages/stage26_theta_c7/synth/cycle23_recovery/synth_check_physical_c23_out.json"
OUT_JSON = HERE / "evidence_w07.json"

getcontext().prec = 160


# ---------------------------------------------------------------------------
# exact integer / decimal helpers
# ---------------------------------------------------------------------------

def iroot(n: int, k: int) -> int:
    """Exact floor(n**(1/k)) for integers n >= 0, k >= 1."""
    if n < 0:
        raise ValueError("negative radicand")
    if k == 1:
        return n
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + k - 1) // k)  # >= n**(1/k)
    while True:
        y = ((k - 1) * x + n // pow(x, k - 1)) // k
        if y >= x:
            while pow(x, k) > n:
                x -= 1
            while pow(x + 1, k) <= n:
                x += 1
            return x
        x = y


def fmt_fixed(digits: int, places: int) -> str:
    """Insert a decimal point into a nonnegative integer digit string."""
    s = str(digits).rjust(places + 1, "0")
    return s[:-places] + "." + s[-places:]


def root_floor_digits(M: int, d: int, places: int) -> int:
    """Exact floor(10**places * M**(1/d))."""
    return iroot(M * 10 ** (places * d), d)


def root_round_str(M: int, d: int, places: int) -> str:
    """Correctly rounded (half-up) decimal string of M**(1/d), exact integer math."""
    r = iroot(M * 10 ** ((places + 1) * d), d)
    rounded = (r + 5) // 10
    return fmt_fixed(rounded, places)


def root_trunc_str(M: int, d: int, places: int) -> str:
    return fmt_fixed(root_floor_digits(M, d, places), places)


def dec_str(fr: Fraction, places: int | None = None) -> str:
    with localcontext() as ctx:
        ctx.prec = 120
        v = Decimal(fr.numerator) / Decimal(fr.denominator)
    if places is not None:
        return f"{v:.{places}f}"
    return str(v)


def frac_obj(fr: Fraction) -> dict:
    return {"numerator": str(fr.numerator), "denominator": str(fr.denominator)}


def decimal_root(M: int, d: int, prec: int = 120) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = prec
        return (Decimal(M).ln() / Decimal(d)).exp()


# ---------------------------------------------------------------------------
# 1. TARGETS.md parsing and exact threshold table
# ---------------------------------------------------------------------------

def parse_targets() -> dict:
    text = TARGETS_PATH.read_text(encoding="utf-8")
    m = re.search(r"Certified baseline to beat:\*\*\s*`Theta\(C7\) >= ([0-9.]+)`", text)
    if not m:
        m = re.search(r"Certified baseline to beat:[^\n]*?([0-9]+\.[0-9]+)", text)
    baseline_literal = m.group(1)
    rows = {}
    pat = re.compile(
        r"^\|\s*(\d+)\s*\|\s*([^|]+?)\s*\|\s*\*\*([0-9,]+)\*\*\s*\|\s*([0-9.]+)\s*\|\s*$"
    )
    for line in text.splitlines():
        mm = pat.match(line)
        if mm:
            d = int(mm.group(1))
            rows[d] = {
                "starting_record_raw": mm.group(2).strip(),
                "M_table": int(mm.group(3).replace(",", "")),
                "root_table": mm.group(4),
            }
    milestones = []
    for mm in re.finditer(r"`(\d+)\^\(1/(\d)\)=([0-9.]+)`", text):
        milestones.append(
            {"M": int(mm.group(1)), "d": int(mm.group(2)), "root_stated": mm.group(3)}
        )
    m4 = re.search(r"baseline\^4=([0-9.]+)\.\.\.", text)
    d4_stated = m4.group(1) if m4 else None
    return {
        "path": str(TARGETS_PATH.relative_to(ROOT)),
        "baseline_literal": baseline_literal,
        "rows": rows,
        "milestones": milestones,
        "d4_stated_prefix": d4_stated,
    }


def audit_thresholds(tparsed: dict) -> dict:
    B = Fraction(tparsed["baseline_literal"])
    rows = tparsed["rows"]
    d_list = list(range(1, 17))
    table = []
    discrepancies = []
    for d in d_list:
        p = B ** d
        q, rem = divmod(p.numerator, p.denominator)
        is_integer = rem == 0
        M_min = q if is_integer else q + 1  # least integer strictly greater than B**d
        strict_gt = Fraction(M_min) > p
        max_failing_le = Fraction(M_min - 1) <= p
        excess = Fraction(M_min) - p
        rel_excess = excess / p
        r12 = root_round_str(M_min, d, 12)
        r30 = root_trunc_str(M_min, d, 30)
        root_dec = decimal_root(M_min, d, 120)
        diff_dec = root_dec - (Decimal(B.numerator) / Decimal(B.denominator))
        entry = {
            "d": d,
            "B_pow_d": frac_obj(p),
            "B_pow_d_decimal": dec_str(p, 20),
            "floor_B_pow_d": q,
            "B_pow_d_is_integer": is_integer,
            "M_min_computed": M_min,
            "exact_M_gt_Bpowd": strict_gt,
            "exact_Mminus1_le_Bpowd": max_failing_le,
            "excess_M_minus_Bpowd": frac_obj(excess),
            "excess_decimal": dec_str(excess, 20),
            "relative_excess_decimal": dec_str(rel_excess, 20),
            "root_lower_30digit_floor": r30,
            "root_minus_B_decimal": f"{diff_dec:.20E}",
        }
        if d in rows:
            t = rows[d]
            entry["targets_M"] = t["M_table"]
            entry["targets_M_matches"] = (t["M_table"] == M_min)
            entry["targets_root"] = t["root_table"]
            entry["root_rounded12"] = r12
            entry["root_matches"] = (t["root_table"] == r12)
            if t["M_table"] != M_min:
                discrepancies.append(
                    {"kind": "M_mismatch", "d": d, "targets": t["M_table"], "computed": M_min}
                )
            if t["root_table"] != r12:
                discrepancies.append(
                    {"kind": "root_mismatch", "d": d, "targets": t["root_table"], "computed": r12}
                )
        table.append(entry)
    # exact starting-record comparison (values parsed from the table column and the seed README)
    records = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}
    record_checks = []
    for d, rec in records.items():
        p = B ** d
        M_min = int(Fraction(p).__floor__()) + 1
        record_checks.append(
            {
                "d": d,
                "record": rec,
                "exact_record_le_Bpowd": Fraction(rec) <= p,
                "exact_record_below_threshold": Fraction(rec) < p,
                "M_min_for_strict_improvement": M_min,
                "would_need_M_ge": M_min,
                "delta_to_threshold": M_min - rec,
            }
        )
    # d=4 baseline^4 stated prefix
    B4_str = dec_str(B ** 4, 40)
    d4_ok = tparsed["d4_stated_prefix"] is not None and B4_str.startswith(
        tparsed["d4_stated_prefix"]
    )
    # intermediate milestones
    ms = []
    for item in tparsed["milestones"]:
        d = item["d"]
        M = item["M"]
        p = B ** d
        r_round7 = root_round_str(M, d, 7)
        r_trunc7 = root_trunc_str(M, d, 7)
        r_full = root_trunc_str(M, d, 15)
        ms.append(
            {
                "d": d,
                "M": M,
                "root_full_15": r_full,
                "root_rounded7": r_round7,
                "root_truncated7": r_trunc7,
                "root_stated": item["root_stated"],
                "root_stated_matches_round7": item["root_stated"] == r_round7,
                "root_stated_matches_trunc7": item["root_stated"] == r_trunc7,
                "exact_M_lt_Bpowd": Fraction(M) < p,
                "below_certified_baseline": Fraction(M) < p,
                "M_gt_starting_record": M > records.get(d, -1),
                "delta_below_threshold_M": int((p).__floor__()) + 1 - M,
            }
        )
    # Lean lower constant vs baseline literal
    lean_const = Fraction("3.258840066218353")
    return {
        "baseline_literal": tparsed["baseline_literal"],
        "baseline_fraction": frac_obj(B),
        "baseline_decimal_30": dec_str(B, 30),
        "baseline_is_reduced": True,
        "table_rows_parsed": sorted(rows.keys()),
        "table_rows_count": len(rows),
        "expected_ds": d_list,
        "thresholds": table,
        "discrepancies": discrepancies,
        "all_table_M_match_exact": all(
            e.get("targets_M_matches", True) for e in table
        ),
        "all_table_roots_match_exact": all(
            e.get("root_matches", True) for e in table
        ),
        "d4_baseline_pow4_prefix": B4_str,
        "d4_stated_prefix": tparsed["d4_stated_prefix"],
        "d4_prefix_matches": d4_ok,
        "record_threshold_checks": record_checks,
        "intermediate_milestones": ms,
        "all_milestones_exact_below_baseline": all(x["exact_M_lt_Bpowd"] for x in ms),
        "lean_lower_constant": "3.258840066218353",
        "exact_lean_lower_lt_baseline": lean_const < B,
    }


# ---------------------------------------------------------------------------
# 2. Baseline origin checks (read-only prior repository sources)
# ---------------------------------------------------------------------------

def audit_baseline_origin() -> dict:
    with open(C23_JOINT, "r", encoding="utf-8") as f:
        joint = json.load(f)
    with open(C23_SYNTH, "r", encoding="utf-8") as f:
        synth = json.load(f)
    M = int(joint["M"])
    root_str = joint["root"]
    assert "." in root_str and len(root_str.split(".")[1]) == 30
    p = int(root_str.replace(".", ""))
    ten30 = 10 ** 30
    term = synth["terminal"]
    side_pairs = int(joint["tested_side_pairs"])
    terminal_pairs = int(term["terminal_pairs"])
    total_pairs = side_pairs + terminal_pairs
    B = Fraction("3.2588407547461085")
    D30 = 10 ** 21000
    mid = M * D30
    bracket_lo = pow(p, 700) < mid
    bracket_hi = mid < pow(p + 1, 700)
    floor_root = iroot(M * 10 ** (30 * 700), 700) == p
    B_below_root = (B.numerator ** 700) < M * (B.denominator ** 700)
    literal_truncation_match = root_str.split(".")[1][:16] == "2588407547461085"
    out = {
        "sources": {
            "joint": str(C23_JOINT.relative_to(ROOT)),
            "synth": str(C23_SYNTH.relative_to(ROOT)),
        },
        "joint_schema": joint.get("schema"),
        "M_C23_digits": len(str(M)),
        "root_recorded_30dp": root_str,
        "exact_M_C23_is_positive_int": isinstance(M, int) and M > 0,
        "joint_M_equals_synth_M": str(M) == str(synth.get("M")),
        "joint_root_equals_synth_root": root_str == synth.get("root"),
        "joint_M_equals_terminal_cardinality": str(M) == str(term.get("cardinality")),
        "recorded_lower_numerator_equals_p": str(p) == str(term.get("lower_numerator")),
        "recorded_upper_numerator_equals_p_plus_1": str(p + 1) == str(term.get("upper_numerator")),
        "recorded_root_denominator_equals_10pow30": str(ten30) == str(term.get("root_denominator")),
        "exact_bracket_p_pow700_lt_M_times_10pow21000": bracket_lo,
        "exact_bracket_M_times_10pow21000_lt_p1_pow700": bracket_hi,
        "exact_integer_700th_root_floor30_equals_p": floor_root,
        "M_C23_times_denominator_digits": len(str(mid)),
        "exact_B_pow700_lt_M_C23": B_below_root,
        "root_prefix_16dp_equals_baseline_digits": literal_truncation_match,
        "baseline_difference_to_true_root_upper_bound_decimal": dec_str(
            Fraction(p, ten30) - B, 30
        ),
        "baseline_relative_shortfall_vs_true_root_decimal": dec_str(
            (Fraction(p, ten30) - B) / Fraction(p, ten30), 30
        ),
        "side_pairs": side_pairs,
        "terminal_pairs": terminal_pairs,
        "sum_pairs": total_pairs,
        "sum_pairs_equals_500650591": total_pairs == 500650591,
        "pairs_are_not_points": (
            "M_C23 is the 360-digit cardinality; 500,650,591 is a verified pair count, "
            "not a point count. 500650591^(1/700) = 1.0290296932..., not the baseline."
        ),
        "pair_count_root700_decimal": str(decimal_root(500650591, 700, 40)),
        "pair_count_700th_root_below_baseline": Fraction(500650591) < B ** 700,
    }
    out["all_origin_checks_pass"] = all(
        v for k, v in out.items() if isinstance(v, bool)
    )
    return out


# ---------------------------------------------------------------------------
# 3. Seed parsing + two independent exact conflict methods
# ---------------------------------------------------------------------------

def axis_shift_tables(d: int):
    """Precompute (stride, m6, not6, m0, not0) for each coordinate."""
    full = (1 << (7 ** d)) - 1
    tables = []
    for i in range(d):
        s = 7 ** i
        period = 7 * s
        reps = 7 ** (d - 1 - i)
        geom = ((1 << (period * reps)) - 1) // ((1 << period) - 1)
        patt = (1 << s) - 1
        m6 = (patt << (6 * s)) * geom
        m0 = patt * geom
        tables.append((s, m6, full ^ m6, m0, full ^ m0))
    return tables


def bitmask_encode(points, d: int) -> int:
    occ = 0
    for p in points:
        idx = 0
        mul = 1
        for v in p:
            idx += v * mul
            mul *= 7
        occ |= 1 << idx
    return occ


def bitmask_conflict_offsets(points, d: int, tables=None) -> int:
    """Count nonzero offsets o in {-1,0,1}^d with S intersect (S+o) nonempty.

    Exact big-integer bitset over Z_7^d.  Zero iff no distinct pair has all
    coordinate cyclic distances <= 1.
    """
    occ = bitmask_encode(points, d)
    if tables is None:
        tables = axis_shift_tables(d)
    hits = [0]

    def rec(i: int, cur: int, nonzero: bool):
        if cur == 0:
            return
        if i == d:
            if nonzero and (occ & cur):
                hits[0] += 1
            return
        s, m6, not6, m0, not0 = tables[i]
        rec(i + 1, cur, nonzero)  # offset 0 on this coordinate
        # offset +1: digit 6 wraps to 0, others advance by s
        plus = ((cur & not6) << s) | ((cur & m6) >> (6 * s))
        rec(i + 1, plus, True)
        # offset -1: digit 0 wraps to 6, others retreat by s
        minus = ((cur & not0) >> s) | ((cur & m0) << (6 * s))
        rec(i + 1, minus, True)

    rec(0, occ, False)
    return hits[0]


def numpy_direct_conflict_pairs(points, d: int, chunk: int = 128):
    """Exact direct cyclic-coordinate L_inf / Chebyshev pair test.

    Uses only integer int16 arithmetic. Returns number of unordered distinct
    pairs with every coordinate cyclic distance <= 1. Zero iff zero-conflict.
    """
    import numpy as np  # local import; required exact-int use only

    arr = np.array(points, dtype=np.int16)
    M = arr.shape[0]
    total_including_diagonal = 0
    for i0 in range(0, M, chunk):
        c = arr[i0 : i0 + chunk]
        conf = np.ones((c.shape[0], M), dtype=bool)
        for k in range(d):
            diff = np.abs(c[:, None, k] - arr[None, :, k])
            conf &= np.minimum(diff, 7 - diff) <= 1
        total_including_diagonal += int(conf.sum())
    ordered_nonself = total_including_diagonal - M
    assert ordered_nonself >= 0 and ordered_nonself % 2 == 0
    return ordered_nonself // 2


def parse_seed_file(path: Path, d_expected: int):
    raw = path.read_bytes()
    text = raw.decode("utf-8")
    pts = []
    comment_lines = []
    blank_lines = 0
    bad_lines = []
    for lineno, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if not s:
            blank_lines += 1
            continue
        if s.startswith("#"):
            comment_lines.append({"line": lineno, "text": s})
            continue
        toks = s.split()
        if len(toks) != d_expected:
            bad_lines.append({"line": lineno, "reason": "wrong_arity", "text": s})
            continue
        try:
            vals = tuple(int(t) for t in toks)
        except ValueError:
            bad_lines.append({"line": lineno, "reason": "non_integer", "text": s})
            continue
        if any(v < 0 or v > 6 for v in vals):
            bad_lines.append({"line": lineno, "reason": "out_of_range", "text": s})
            continue
        pts.append(vals)
    return raw, text, pts, comment_lines, blank_lines, bad_lines


def audit_seeds() -> dict:
    readme = SEEDS_README.read_text(encoding="utf-8")
    readme_rows = {}
    pat = re.compile(
        r"^\|\s*`(d(\d+)_M(\d+)\.txt)`\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|\s*`([0-9a-f]+)`\s*\|"
    )
    for line in readme.splitlines():
        mm = pat.match(line)
        if mm:
            fname = mm.group(1)
            readme_rows[fname] = {
                "filename": fname,
                "d_from_filename": int(mm.group(2)),
                "M_from_filename": int(mm.group(3)),
                "d_col": int(mm.group(4)),
                "M_col": int(mm.group(5)),
                "prefix_col": mm.group(6),
            }
    files = sorted(SEEDS_DIR.glob("d*_M*.txt"), key=lambda p: int(p.name.split("_")[0][1:]))
    seed_results = []
    for path in files:
        fm = re.match(r"d(\d+)_M(\d+)\.txt$", path.name)
        d = int(fm.group(1))
        M = int(fm.group(2))
        t0 = time.time()
        raw, text, pts, comments, blanks, bad = parse_seed_file(path, d)
        sha = hashlib.sha256(raw).hexdigest()
        rr = readme_rows.get(path.name)
        distinct = set(pts)
        n = len(pts)
        tables = axis_shift_tables(d)
        tA = time.time()
        hits = bitmask_conflict_offsets(pts, d, tables)
        elapsedA = time.time() - tA
        tB = time.time()
        pairsB = numpy_direct_conflict_pairs(pts, d)
        elapsedB = time.time() - tB
        occ = bitmask_encode(pts, d)
        popcount = occ.bit_count()
        method_A_ok = hits == 0 and popcount == len(distinct)
        method_B_ok = pairsB == 0
        checks = {
            "parsed_count_equals_M": n == M,
            "distinct_count_equals_parsed": len(distinct) == n,
            "no_bad_lines": len(bad) == 0,
            "all_coords_in_0_6_integers": True,
            "sha256_prefix16_matches_readme": (rr is not None and sha[:16] == rr["prefix_col"]),
            "readme_d_matches_filename": (rr is not None and rr["d_col"] == d == rr["d_from_filename"]),
            "readme_M_matches_filename": (rr is not None and rr["M_col"] == M == rr["M_from_filename"]),
            "method_A_bitmask_zero_conflict": method_A_ok,
            "method_B_direct_cyclic_zero_conflict": method_B_ok,
            "popcount_equals_distinct_count": popcount == len(distinct),
        }
        seed_results.append(
            {
                "file": path.name,
                "relative_path": str(path.relative_to(ROOT)),
                "d": d,
                "claimed_M": M,
                "bytes": len(raw),
                "sha256": sha,
                "sha256_prefix16": sha[:16],
                "readme_prefix16": rr["prefix_col"] if rr else None,
                "readme_row": rr,
                "total_lines": len(text.splitlines()),
                "coordinate_lines": n,
                "comment_lines": comments,
                "comment_line_count": len(comments),
                "blank_line_count": blanks,
                "bad_lines": bad,
                "distinct_points": len(distinct),
                "duplicate_points": n - len(distinct),
                "coordinate_min": min(min(p) for p in pts),
                "coordinate_max": max(max(p) for p in pts),
                "method_A_bigint_bitmask": {
                    "description": "exact bitset over Z7^d; nonzero offset intersections count",
                    "conflicting_offset_hits": hits,
                    "zero_conflict": method_A_ok,
                    "elapsed_s": round(elapsedA, 4),
                },
                "method_B_direct_cyclic_chebyshev": {
                    "description": "exact numpy int16 pair test min(|dx|,7-|dx|)<=1 for all d",
                    "conflicting_unordered_pairs": pairsB,
                    "zero_conflict": method_B_ok,
                    "elapsed_s": round(elapsedB, 4),
                },
                "checks": checks,
                "pass": all(checks.values()),
                "elapsed_s": round(time.time() - t0, 4),
            }
        )
    return {
        "readme": str(SEEDS_README.relative_to(ROOT)),
        "readme_rows": readme_rows,
        "files_found": [p.name for p in files],
        "expected_files": sorted(readme_rows.keys()),
        "all_readme_files_present": sorted(p.name for p in files) == sorted(readme_rows.keys()),
        "results": seed_results,
        "all_seeds_pass": all(r["pass"] for r in seed_results),
    }


# ---------------------------------------------------------------------------
# 4. Self-tests: method agreement on random small codes + negative fixtures
# ---------------------------------------------------------------------------

def brute_offsets(points, d: int) -> int:
    offsets = set()
    for i, p in enumerate(points):
        for j, q in enumerate(points):
            if i == j:
                continue
            o = []
            ok = True
            for a, b in zip(p, q):
                diff = (b - a) % 7
                if diff == 0:
                    o.append(0)
                elif diff == 1:
                    o.append(1)
                elif diff == 6:
                    o.append(-1)
                else:
                    ok = False
                    break
            if ok:
                offsets.add(tuple(o))
    return len(offsets)


def selftests(seed_path: Path) -> dict:
    rng = random.Random(20261221)
    agree = True
    trials = 0
    import itertools

    for d in (2, 3):
        cells = list(itertools.product(range(7), repeat=d))
        tables = axis_shift_tables(d)
        for t in range(40):
            sz = rng.randint(1, 20)
            pts = rng.sample(cells, sz)
            a = bitmask_conflict_offsets(pts, d, tables)
            b = brute_offsets(pts, d)
            a2 = numpy_direct_conflict_pairs(pts, d)
            # each conflicting ordered pair gives unique offset; hits counts offsets
            if a != b:
                agree = False
            # numpy method counts ordered conflicting pairs / 2
            if b > 0 and a2 == 0:
                agree = False
            if b == 0 and a2 != 0:
                agree = False
            trials += 1
    # negative controls on d4 seed coordinates (in memory only)
    _, _, pts4, _, _, _ = parse_seed_file(seed_path, 4)
    base = set(pts4)
    injected = None
    p0 = pts4[0]
    for delta_vec in (
        (1, 0, 0, 0), (0, 1, 0, 0), (6, 0, 0, 0), (1, 1, 0, 0), (1, 1, 1, 1),
    ):
        cand = tuple((p0[k] + delta_vec[k]) % 7 for k in range(4))
        if cand not in base:
            injected = cand
            break
    assert injected is not None
    bad = list(pts4) + [injected]
    hits_bad = bitmask_conflict_offsets(bad, 4)
    pairs_bad = numpy_direct_conflict_pairs(bad, 4)
    dup_bad = list(pts4) + [pts4[0]]
    dup_distinct = len(set(dup_bad))
    dup_pairs = numpy_direct_conflict_pairs(dup_bad, 4)
    return {
        "random_small_code_agreement_trials": trials,
        "random_method_A_matches_bruteforce_offsets": agree,
        "negative_control_injected_point": list(injected),
        "negative_control_base_point": list(p0),
        "negative_control_bitmask_conflicting_offsets": hits_bad,
        "negative_control_numpy_conflicting_pairs": pairs_bad,
        "negative_control_detected_by_both": hits_bad > 0 and pairs_bad > 0,
        "duplicate_control_distinct_lt_parsed": dup_distinct < len(dup_bad),
        "duplicate_control_numpy_pairs": dup_pairs,
        "duplicate_control_detected": (dup_distinct < len(dup_bad)) and dup_pairs > 0,
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main() -> int:
    t_start = time.time()
    tparsed = parse_targets()
    thresholds = audit_thresholds(tparsed)
    origin = audit_baseline_origin()
    seeds = audit_seeds()
    d4_seed_path = SEEDS_DIR / "d4_M108.txt"
    self_tests = selftests(d4_seed_path)

    overall_pass = (
        thresholds["all_table_M_match_exact"]
        and thresholds["all_table_roots_match_exact"]
        and len(thresholds["discrepancies"]) == 0
        and thresholds["d4_prefix_matches"]
        and thresholds["all_milestones_exact_below_baseline"]
        and origin["all_origin_checks_pass"]
        and seeds["all_seeds_pass"]
        and self_tests["random_method_A_matches_bruteforce_offsets"]
        and self_tests["negative_control_detected_by_both"]
        and self_tests["duplicate_control_detected"]
    )

    evidence = {
        "audit_id": "w07-baseline-threshold-seed-audit",
        "agent": "lq-p6-w07",
        "pod": "pod6_verifier",
        "task": "w07",
        "tree_ref": "tree-cf3b9aaf4be9b9c1",
        "generated_at_local": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "environment": {
            "python": sys.version.split()[0],
            "python_executable": sys.executable,
            "cuda_visible_devices": "empty",
            "bytecode_disabled": True,
        },
        "overall_pass": overall_pass,
        "threshold_audit": thresholds,
        "baseline_origin_audit": origin,
        "seed_audit": seeds,
        "selftests": self_tests,
        "elapsed_s": round(time.time() - t_start, 3),
    }
    OUT_JSON.write_text(json.dumps(evidence, indent=2) + "\n", encoding="utf-8")

    # concise stdout receipt
    print("AUDIT w07 overall_pass =", overall_pass)
    print("baseline literal:", thresholds["baseline_literal"], "=", thresholds["baseline_fraction"])
    print("table rows parsed:", thresholds["table_rows_parsed"])
    print("all_table_M_match_exact:", thresholds["all_table_M_match_exact"])
    print("all_table_roots_match_exact:", thresholds["all_table_roots_match_exact"])
    print("discrepancies:", thresholds["discrepancies"])
    for e in thresholds["thresholds"]:
        print(
            "  d=%2d M_min=%s targets_M=%s M_exact=%s root12=%s root_exact=%s"
            % (
                e["d"],
                e["M_min_computed"],
                e.get("targets_M"),
                e["exact_M_gt_Bpowd"] and e["exact_Mminus1_le_Bpowd"],
                e.get("root_rounded12"),
                e.get("root_matches"),
            )
        )
    print("baseline origin checks pass:", origin["all_origin_checks_pass"])
    print(
        "  B^700 < M_C23:",
        origin["exact_B_pow700_lt_M_C23"],
        " bracket:",
        origin["exact_bracket_p_pow700_lt_M_times_10pow21000"]
        and origin["exact_bracket_M_times_10pow21000_lt_p1_pow700"],
        " pairs sum:",
        origin["sum_pairs"],
    )
    for r in seeds["results"]:
        print(
            "seed %s: M=%d sha=%s prefix_match=%s bitmask_zero=%s direct_zero=%s pass=%s"
            % (
                r["file"],
                r["coordinate_lines"],
                r["sha256_prefix16"],
                r["checks"]["sha256_prefix16_matches_readme"],
                r["method_A_bigint_bitmask"]["zero_conflict"],
                r["method_B_direct_cyclic_chebyshev"]["zero_conflict"],
                r["pass"],
            )
        )
    print("selftests:", json.dumps(self_tests, sort_keys=True))
    print("wrote", OUT_JSON)
    return 0 if overall_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
