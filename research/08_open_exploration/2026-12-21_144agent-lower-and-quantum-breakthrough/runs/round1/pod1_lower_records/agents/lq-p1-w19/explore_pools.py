"""Explore local-release candidate pools for the d=8 M=12143 seed.

Correct conventions: array axis c == coordinate c (big-endian base-7 index).
Writes output_pools.json.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402

CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d8_M12143.txt")


def slice_pattern(arr, c, v):
    """7-D pattern of slice c=v of an 8-D array (drops axis c)."""
    return np.take(arr, v, axis=c)


def main():
    d = 8
    pts = C.load_points(SEED, d)
    M = len(pts)
    idx = C.points_to_indices(pts)
    I = np.zeros(7 ** d, dtype=bool)
    I[idx] = True
    I8 = I.reshape((7,) * d)
    out = {"seed": "seeds/d8_M12143.txt", "M": M}

    # 1. Global uncovered vertices (free additions)
    covered = C.dilate(I8)
    unc = ~covered
    unc_idx = np.flatnonzero(unc.reshape(-1))
    out["uncovered_count"] = int(unc_idx.size)
    out["uncovered_first"] = [list(map(int, r)) for r in C.indices_to_points(unc_idx[:50], d)]
    print("M =", M, "uncovered vertices =", int(unc_idx.size))

    # 2. Per-coordinate 1D-slice release pools.
    # Slice (c,v) free: only fixed slices c=v-1 and c=v+1 can conflict with it.
    # Their 7-D patterns are dilated by {0,+-1}^7 to get the forbidden pool.
    slices = {}
    for c in range(d):
        Sl = []
        for v in range(7):
            S_v = slice_pattern(I8, c, v)
            forb = np.zeros((7,) * (d - 1), dtype=bool)
            for dv in (-1, 1):
                Fv = slice_pattern(I8, c, (v + dv) % 7)
                forb |= C.dilate(Fv)
            allowed = ~forb
            # canonical index in Z7^7 for the allowed pool
            allowed_idx7 = np.flatnonzero(allowed.reshape(-1))
            in_cur = int((allowed & S_v).sum())
            Sl.append({
                "v": v,
                "size": int(S_v.sum()),
                "allowed": int(allowed.sum()),
                "current_points_allowed": in_cur,
                "free_additions_if_slice_fixed": int(allowed.sum()) - in_cur,
                "allowed_idx7": allowed_idx7.tolist(),
                "current_idx7": np.flatnonzero(S_v.reshape(-1)).tolist(),
            })
            print(f"coord {c} slice {v}: size={int(S_v.sum())} allowed={int(allowed.sum())} "
                  f"free_add={int(allowed.sum()) - in_cur}")
        slices[str(c)] = Sl
    np.savez(
        os.path.join(HERE, "slice_allowed_pools.npz"),
        **{f"c{c}_v{v}_allowed": np.array(slices[str(c)][v]["allowed_idx7"], dtype=np.int64)
           for c in range(d) for v in range(7)},
        **{f"c{c}_v{v}_current": np.array(slices[str(c)][v]["current_idx7"], dtype=np.int64)
           for c in range(d) for v in range(7)},
    )
    out["slice_pools"] = {
        str(c): [{k: v for k, v in s.items() if k not in ("allowed_idx7", "current_idx7")}
                 for s in slices[str(c)]]
        for c in range(d)
    }
    with open(os.path.join(HERE, "output_pools.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("uncovered:", int(unc_idx.size))


if __name__ == "__main__":
    main()
