"""Independent two-method exact verifier for discrete Z_7^d witnesses.

Methods:
  A. exact Python big-integer bitmasks over the 7^d grid: build the closed
     Chebyshev ball N(p) = p + {-1,0,1}^d mod 7 as a bitmask and check that for
     every selected point p the selected-set mask intersects N(p) only in p;
  B. direct pairwise cyclic-coordinate (Chebyshev) test: for every pair and
     every coordinate compute min(|a-b|, 7-|a-b|); a pair conflicts iff all
     coordinates have distance <= 1.  If some coordinate has distance >= 2 the
     pair is non-conflicting.

Input: either a witness JSON in WITNESS_FORMAT.md (`kind == discrete_z7`) or a
whitespace-separated coordinate .txt (blank/`#` lines ignored).
Also checks claimed_M, coordinate integrality/range, distinctness, SHA-256, and
the exact comparison M > (3.2588407547461085)^d using fractions.Fraction.
"""
import argparse
import hashlib
import itertools
import json
import os
import sys
from fractions import Fraction

BASELINE_STR = "3.2588407547461085"
BASELINE = Fraction(BASELINE_STR)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def parse_points(obj_or_path):
    """Return (pts, meta)."""
    meta = {}
    if isinstance(obj_or_path, dict):
        obj = obj_or_path
        source = "json-object"
    else:
        path = obj_or_path
        with open(path, "rb") as f:
            raw = f.read()
        meta["file_sha256"] = sha256_bytes(raw)
        meta["file_size"] = len(raw)
        if path.lower().endswith(".json"):
            obj = json.loads(raw.decode("utf-8"))
            source = "json"
        else:
            obj = None
            source = "txt"
            pts = []
            for line in raw.decode("utf-8").splitlines():
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                row = [int(x) for x in s.split()]
                pts.append(row)
            meta["claimed_M"] = None
            return pts, meta, source
    meta["witness_id"] = obj.get("witness_id")
    meta["kind"] = obj.get("kind")
    meta["d"] = obj.get("d")
    meta["claimed_M"] = obj.get("claimed_M")
    meta["source"] = obj.get("source")
    pts = obj.get("points")
    return pts, meta, source


def encode(coords):
    v = 0
    for c in coords:
        v = v * 7 + c
    return v


def verify(pts, d_expected=None, claimed_M=None, kind=None):
    errors = []
    if not isinstance(pts, list) or len(pts) == 0:
        return {"pass": False, "errors": ["points missing/empty"]}
    d = len(pts[0])
    if d_expected is not None and d != d_expected:
        errors.append(f"d mismatch: points have dimension {d}, expected {d_expected}")
    if kind is not None and kind != "discrete_z7":
        errors.append(f"kind mismatch: {kind!r} != 'discrete_z7'")
    M = len(pts)
    if claimed_M is not None and claimed_M != M:
        errors.append(f"claimed_M {claimed_M} != len(points) {M}")
    # structural checks
    for i, p in enumerate(pts):
        if not isinstance(p, list) or len(p) != d:
            errors.append(f"point {i} malformed")
            continue
        for x in p:
            if not isinstance(x, int) or isinstance(x, bool):
                errors.append(f"point {i} non-integer coordinate {x!r}")
                break
            if x < 0 or x >= 7:
                errors.append(f"point {i} coordinate {x} out of [0,6]")
                break
    ids = [encode(p) for p in pts]
    if len(set(ids)) != M:
        errors.append("duplicate points present")
    structural_ok = not errors

    N = 7 ** d
    # ---- Method A: exact big-integer bitmask ----
    mask = 0
    for v in ids:
        mask |= 1 << v
    mask_conflicts = 0
    mask_bad_pairs = []
    ball_sizes = []
    for i, v in enumerate(ids):
        # build ball bitmask of v directly from its digits
        ds = []
        t = v
        for _ in range(d):
            ds.append(t % 7)
            t //= 7
        ds = ds[::-1]
        bm = 0
        for delta in itertools.product((-1, 0, 1), repeat=d):
            c = tuple((ds[j] + delta[j]) % 7 for j in range(d))
            bm |= 1 << encode(c)
        ball_sizes.append(bm.bit_count())
        inter = mask & bm
        # intersection must be exactly {v}
        if inter != (1 << v):
            extra = inter & ~(1 << v)
            mask_conflicts += extra.bit_count()
            if extra:
                # identify first conflicting other point
                w = (extra & -extra).bit_length() - 1
                mask_bad_pairs.append([i, ids.index(w)])
    # ---- Method B: direct pairwise cyclic-coordinate test ----
    pair_conflicts = 0
    pair_bad = []
    m = len(pts)
    for i in range(m):
        a = pts[i]
        for j in range(i + 1, m):
            conflict = True
            for k in range(d):
                diff = abs(a[k] - pts[j][k])
                diff = min(diff, 7 - diff)
                if diff >= 2:
                    conflict = False
                    break
            if conflict:
                pair_conflicts += 1
                if len(pair_bad) < 10:
                    pair_bad.append([i, j])
    methods_agree = (mask_conflicts == 0) == (pair_conflicts == 0) and (mask_conflicts == pair_conflicts)
    passed = structural_ok and mask_conflicts == 0 and pair_conflicts == 0 and methods_agree and all(x == 3 ** d for x in ball_sizes)
    res = {
        "pass": bool(passed),
        "errors": errors,
        "d": d,
        "M": M,
        "claimed_M": claimed_M,
        "n_grid": N,
        "distinct": len(set(ids)) == M,
        "ball_size_each": sorted(set(ball_sizes)),
        "method_A_bitmask": {
            "description": "big-int bitmask closed Chebyshev ball intersection; each selected point's ball must meet S only in itself",
            "conflicts": int(mask_conflicts),
            "bad_pair_examples": mask_bad_pairs[:10],
        },
        "method_B_direct": {
            "description": "direct pairwise cyclic-coordinate Chebyshev test (all coordinates distance <=1 => conflict)",
            "pairs_checked": m * (m - 1) // 2,
            "conflicting_pairs": int(pair_conflicts),
            "bad_pair_examples": pair_bad,
        },
        "methods_agree": bool(methods_agree),
        "zero_conflict": bool(mask_conflicts == 0 and pair_conflicts == 0),
    }
    # exact rate comparison
    threshold = BASELINE ** d  # exact Fraction
    res["rate_comparison"] = {
        "baseline": BASELINE_STR,
        "baseline_exact_fraction": f"{threshold.numerator}/{threshold.denominator}",
        "baseline_pow_d_decimal": format(float(threshold), ".17g"),
        "beats_certified_baseline": bool(Fraction(M) > threshold),
        "minimal_M_to_beat": int(threshold) + 1,
        "M_to_the_1_over_d_decimal": format(M ** (1.0 / d), ".17g"),
        "note": "M beats the certified baseline iff Fraction(M) > Fraction(baseline)**d exactly.",
    }
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", help="witness JSON or coordinates .txt")
    ap.add_argument("--out", help="write result JSON here")
    ap.add_argument("--batch-json", help="JSON list of states (each a list of integer ids) to verify via method B/direct")
    ap.add_argument("--d", type=int, default=5)
    args = ap.parse_args()
    if args.witness:
        pts, meta, source = parse_points(args.witness)
        res = verify(pts, d_expected=(meta.get("d") or args.d or None), claimed_M=meta.get("claimed_M"), kind=meta.get("kind"))
        res["input"] = args.witness
        res["input_format"] = source
        res["input_meta"] = meta
        if args.witness.lower().endswith(".json"):
            res["file_sha256"] = meta.get("file_sha256")
            res["file_size"] = meta.get("file_size")
        print(json.dumps({k: res[k] for k in ("pass", "d", "M", "zero_conflict", "methods_agree", "errors")}, indent=1))
        print("method_A_bitmask conflicts:", res["method_A_bitmask"]["conflicts"])
        print("method_B_direct conflicting_pairs:", res["method_B_direct"]["conflicting_pairs"])
        print("rate_comparison:", json.dumps(res["rate_comparison"]))
        if args.out:
            with open(args.out, "w", encoding="utf-8") as f:
                json.dump(res, f, indent=1)
                f.write("\n")
        sys.exit(0 if res["pass"] else 1)
    elif args.batch_json:
        with open(args.batch_json) as f:
            states = json.load(f)
        # states are sorted integer ids (base-7 encoded points)
        def dec(idx, d=5):
            cs = [0] * d
            for j in range(d - 1, -1, -1):
                cs[j] = idx % 7
                idx //= 7
            return cs
        out = []
        allok = True
        for si, ids in enumerate(states):
            pts = [dec(int(v), args.d) for v in ids]
            r = verify(pts, d_expected=args.d, claimed_M=len(pts), kind="discrete_z7")
            ok = r["pass"]
            allok = allok and ok
            out.append({"index": si, "M": len(ids), "pass": ok, "conflicts_direct": r["method_B_direct"]["conflicting_pairs"], "conflicts_bitmask": r["method_A_bitmask"]["conflicts"], "ids_sha256": sha256_bytes(",".join(str(int(v)) for v in ids).encode())})
        summary = {"n_states": len(states), "all_pass": bool(allok), "max_M": max((o["M"] for o in out), default=0), "min_M": min((o["M"] for o in out), default=0), "states": out}
        print(json.dumps({k: summary[k] for k in ("n_states", "all_pass", "min_M", "max_M")}, indent=1))
        if args.out:
            with open(args.out, "w", encoding="utf-8") as f:
                json.dump(summary, f, indent=1)
                f.write("\n")
        sys.exit(0 if allok else 1)
    else:
        ap.error("provide --witness or --batch-json")


if __name__ == "__main__":
    main()
