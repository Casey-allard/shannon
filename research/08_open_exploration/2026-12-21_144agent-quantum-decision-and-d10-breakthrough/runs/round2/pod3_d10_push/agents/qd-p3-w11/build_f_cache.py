#!/usr/bin/env python3
"""Build exact int16 neighborhood-count array f(q)=|N(q) cap P| for a d=10
witness via fast_checker.box_counts (int32), assert no overflow, save int16
and big-endian base-7 keys of the witness for the ILS engine."""
import argparse, hashlib, json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_checker as fc

AG = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", required=True)
    ap.add_argument("--name", required=True)
    args = ap.parse_args()
    with open(args.witness, "rb") as fh:
        raw = fh.read()
    w = json.loads(raw)
    pts = np.array(w["points"], dtype=np.int64)
    t0 = time.time()
    keys = fc.index_keys(pts, 10)
    res, f32 = fc.check_independent(pts, d=10, return_counts=True)
    print("checked in", round(time.time() - t0, 1), "s", {k: v for k, v in res.items() if k != "seconds"}, flush=True)
    fmax = int(f32.max())
    assert fmax < 32767, fmax
    assert res["independent"], "input witness not independent"
    f16 = f32.astype(np.int16)
    del f32
    np.save(AG / "cache" / f"f_{args.name}_int16.npy", f16)
    np.save(AG / "cache" / f"{args.name}_keys.npy", keys.astype(np.int64))
    meta = {"witness": args.witness, "sha256": hashlib.sha256(raw).hexdigest(), "d": 10,
            "M": int(len(pts)), "f_max": fmax, "f_zero_count": int((f16 == 0).sum()),
            "f_one_count": int((f16 == 1).sum()),
            "histogram_f0_to_f5": [int((f16 == k).sum()) for k in range(6)],
            "seconds": round(time.time() - t0, 1)}
    with open(AG / "cache" / f"{args.name}_meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)
    print(json.dumps(meta), flush=True)


if __name__ == "__main__":
    main()
