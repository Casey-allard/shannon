"""Independent exact verifier for discrete Z_7^d witnesses (d=8 default) in this dir.

Two independent exact methods:
  (A) exact integer sparse convolution: counts[x] = #{y in I : x-y in Q^d},
      independence <=> counts[p] == 1 for every p in I;
  (B) direct pairwise cyclic-coordinate Chebyshev conflict test (no convolution).

Usage: python verify_witness.py witness.json [--d 8]
Exit code 0 iff valid 0-conflict witness with claimed_M == len(points) and in range.
"""
import hashlib
import json
import sys
import numpy as np


def parse_witness(path):
    with open(path, "r") as f:
        obj = json.load(f)
    return obj


def check(points, d):
    N = 7
    SIZE = N ** d
    pts = np.asarray(points, dtype=np.int64)
    if pts.ndim != 2 or pts.shape[1] != d:
        return {"valid": False, "error": "bad shape %r" % (pts.shape,)}
    if pts.min() < 0 or pts.max() > N - 1:
        return {"valid": False, "error": "coordinate out of [0,6]"}
    if len(np.unique(pts, axis=0)) != len(pts):
        return {"valid": False, "error": "duplicate points"}
    M = len(pts)
    pow_desc = (N ** np.arange(d - 1, -1, -1, dtype=np.int64))
    codes = (pts * pow_desc).sum(axis=1)

    # Method A: exact integer sparse convolution
    offs = np.array(np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int64)] * d),
                                indexing="ij")).reshape(d, -1).T
    assert offs.shape == (3 ** d, d)
    counts = np.zeros(SIZE, dtype=np.int64)
    B = 256
    for s in range(0, M, B):
        chunk = pts[s:s + B]
        nb = (chunk[:, None, :] + offs[None, :, :]) % N
        idx = (nb * pow_desc[None, None, :]).sum(axis=2).ravel()
        counts += np.bincount(idx, minlength=SIZE).astype(np.int64)
    at = counts[codes]
    conflictsA = int((at - 1).sum())
    methodA_ok = bool((at == 1).all())

    # Method B: direct pairwise coordinate test
    conflictsB = 0
    first_bad = None
    Bp = 64
    for s in range(0, M, Bp):
        chunk = pts[s:s + Bp]
        diff = np.abs(chunk[:, None, :] - pts[None, :, :])
        diff = np.minimum(diff, N - diff)
        bad = (diff <= 1).all(axis=2)
        rows = np.arange(len(chunk))
        bad[rows, s + rows] = False
        c = int(bad.sum())
        if c:
            conflictsB += c
            if first_bad is None:
                ii, jj = np.nonzero(bad)
                first_bad = [int(s + ii[0]), int(jj[0])]
    methodB_ok = (conflictsB == 0)

    return {
        "valid": bool(methodA_ok and methodB_ok),
        "M": int(M),
        "d": int(d),
        "conflicts_method_A_sparse_bigint_counts": conflictsA,
        "conflicts_method_B_direct_chebyshev": conflictsB,
        "first_conflicting_pair_if_any": first_bad,
        "min_count_at_points": int(at.min()),
        "max_count_at_points": int(at.max()),
        "method_A_ok": methodA_ok,
        "method_B_ok": methodB_ok,
    }


def main():
    path = sys.argv[1]
    d = 8
    if "--d" in sys.argv:
        d = int(sys.argv[sys.argv.index("--d") + 1])
    with open(path, "rb") as f:
        raw = f.read()
    sha_file = hashlib.sha256(raw).hexdigest()
    obj = json.loads(raw)
    pts = obj["points"]
    res = check(pts, int(obj.get("d", d)))
    res["witness_id"] = obj.get("witness_id")
    res["claimed_M"] = obj.get("claimed_M")
    res["sha256_file"] = sha_file
    canon = json.dumps([[int(v) for v in p] for p in pts], separators=(",", ":"), sort_keys=True)
    res["sha256_points_canonical"] = hashlib.sha256(canon.encode()).hexdigest()
    res["claimed_M_matches"] = (obj.get("claimed_M") == len(pts))
    res["valid"] = bool(res.get("valid") and res["claimed_M_matches"])
    print(json.dumps(res, indent=2))
    sys.exit(0 if res["valid"] else 1)


if __name__ == "__main__":
    main()
