"""Standalone exact two-method verifier for a discrete Z_7^d witness.

Method 1 (direct cyclic-coordinate/Chebyshev): vectorized pairwise check that
  every distinct pair has max_j min(|dx_j|, 7-|dx_j|) >= 2.
Method 2 (big-integer bitmask): occupancy is a 7^d-bit integer; for each point
  the conflict neighbourhood mask (all 3^d-1 offsets in {-1,0,1}^d \\ {0}) is
  built as a Python int and intersected with the occupancy bitmask.

No shared code with the solvers.  Only exact integer arithmetic.

Usage:
  python -B -W error verify_witness.py path/to/witness.json [--finalize]
"""
import argparse
import hashlib
import itertools
import json
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASELINE = Fraction("3.2588407547461085")


def verify(points, d, claimed_M=None, method2=True):
    errs = []
    if not isinstance(points, list):
        return {"ok": False, "errors": ["points not list"]}
    M = len(points)
    if claimed_M is not None and claimed_M != M:
        errs.append(f"claimed_M {claimed_M} != len(points) {M}")
    for i, p in enumerate(points):
        if not isinstance(p, list) or len(p) != d:
            errs.append(f"point {i} wrong length")
            return {"ok": False, "errors": errs}
        for x in p:
            if isinstance(x, bool) or not isinstance(x, int) or not (0 <= x < 7):
                errs.append(f"point {i} non-integer or out of [0,6]: {x!r}")
                return {"ok": False, "errors": errs}
    arr = np.array(points, dtype=np.int64)
    flat = arr @ (7 ** np.arange(d, dtype=np.int64))
    if len(np.unique(flat)) != M:
        errs.append("duplicate points")

    # Method 1: direct cyclic coordinate check (chunked)
    t0 = time.time()
    bad = 0
    min_mm = 99
    all_idx = np.arange(M)
    for i0 in range(0, M, 128):
        rows = np.arange(i0, min(i0 + 128, M))
        diff = np.abs(arr[rows, None, :] - arr[None, :, :])
        cyc = np.minimum(diff, 7 - diff)
        mm = cyc.max(axis=2)
        mask = all_idx[None, :] > rows[:, None]
        bad += int(np.sum((mm < 2) & mask))
        if mask.any():
            min_mm = min(min_mm, int(mm[mask].min()))
    t1 = time.time()

    # Method 2: big-integer bitmask over all 7^d cells
    t2 = time.time()
    ord_conflicts = None
    if method2:
        occ_bits = 0
        for v in flat.tolist():
            occ_bits |= (1 << v)
        offs = np.array([o for o in itertools.product((-1, 0, 1), repeat=d)
                         if any(x != 0 for x in o)], dtype=np.int64)
        pow7 = 7 ** np.arange(d, dtype=np.int64)
        ord_conflicts = 0
        for p in points:
            nd = (offs + np.array(p, dtype=np.int64)) % 7
            idx = nd @ pow7
            m = 0
            for v in idx.tolist():
                m |= (1 << v)
            ord_conflicts += (occ_bits & m).bit_count()
    t3 = time.time()

    ok = (len(errs) == 0) and bad == 0 and (ord_conflicts in (None, 0))
    baseline_pow = BASELINE ** d
    beats_baseline = Fraction(M) > baseline_pow
    # minimal integer M with M > baseline^d
    thresh = int(baseline_pow) + 1  # baseline^d is non-integer for d>=1
    return {
        "ok": bool(ok),
        "errors": errs,
        "d": d,
        "M": M,
        "distinct": int(len(np.unique(flat))),
        "method1_direct_cyclic_conflicting_pairs": int(bad),
        "method1_min_pair_cyclic_chebyshev": int(min_mm),
        "method2_bigint_ordered_conflicts": (int(ord_conflicts) if ord_conflicts is not None else None),
        "method2_bigint_conflicting_pairs": (int(ord_conflicts // 2) if ord_conflicts is not None else None),
        "method1_seconds": round(t1 - t0, 3),
        "method2_seconds": round(t3 - t2, 3),
        "beats_certified_baseline": bool(beats_baseline),
        "minimal_M_to_beat_baseline": thresh,
        "classification": (
            "beats certified baseline Theta(C7) >= 3.2588407547461085"
            if beats_baseline else
            "intermediate integer record only; NOT beating the certified baseline"
        ),
        "exact_check": f"{M} > ({BASELINE})^{d} = {float(baseline_pow):.12f} -> {beats_baseline}",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("witness")
    ap.add_argument("--finalize", action="store_true",
                    help="if valid, write canonical witness_d6_M*.json + sha256 + receipt")
    ap.add_argument("--outdir", default=str(HERE))
    args = ap.parse_args()
    wp = Path(args.witness)
    data = json.loads(wp.read_text(encoding="utf-8"))
    d = data.get("d")
    points = data.get("points")
    res = verify(points, d, data.get("claimed_M"), method2=True)
    raw = wp.read_bytes()
    res["input_file"] = str(wp)
    res["input_sha256"] = hashlib.sha256(raw).hexdigest()
    print(json.dumps(res, indent=2))
    if not res["ok"]:
        raise SystemExit(1)
    if args.finalize:
        outdir = Path(args.outdir)
        M = res["M"]
        canon = {
            "witness_id": f"pod1-d6-M{M}-v1",
            "kind": "discrete_z7",
            "d": d,
            "claimed_M": M,
            "points": sorted([list(map(int, p)) for p in points]),
            "source": data.get("source", {}),
            "notes": ("Verified explicit integer coordinates; 0 pairwise conflicts by two "
                      "independent exact methods (see logs/verification_d6_M%d.json). "
                      "Classification: %s." % (M, res["classification"])),
        }
        wpath = outdir / f"witness_d6_M{M}.json"
        wpath.write_text(json.dumps(canon, separators=(",", ":")))
        wsha = hashlib.sha256(wpath.read_bytes()).hexdigest()
        (outdir / f"witness_d6_M{M}.sha256").write_text(f"{wsha}  {wpath.name}\n")
        res["canonical_witness"] = str(wpath)
        res["canonical_sha256"] = wsha
        (outdir / "logs").mkdir(exist_ok=True)
        (outdir / "logs" / f"verification_d6_M{M}.json").write_text(json.dumps(res, indent=2))
        print("FINALIZED", wpath, wsha)


if __name__ == "__main__":
    main()
