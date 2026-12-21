#!/usr/bin/env python3
"""Fast exact independence checker for subsets of Z7^d, d<=10 (d=10 primary).

Method: exact separable cyclic box sums over the integer indicator array.
f(q) = |N(q) cap P| where N(q) = q + {-1,0,1}^d (mod 7).  f is computed by
applying, along each axis, the 3-term cyclic rolling sum
    out[i] = in[i-1] + in[i] + in[i+1]   (mod 7 index)
in exact integer arithmetic (numpy int32; value never exceeds |P| <= 2^31-1,
and the maximum for any real input is reported).  A set P is independent in
C7^boxtimes d iff f(p) == 1 for every p in P (no other point of P lies in
N(p)); equivalently max_{q in P} f(q) == 1.

No floating point is used.  Memory for d=10: 7^10 * 4 bytes ~ 1.13 GB per
work array.
"""
import numpy as np

_POW7 = [7**i for i in range(11)]


def index_keys(points, d):
    """Base-7 (C-order, coordinate 0 most significant) linear index."""
    arr = np.asarray(points, dtype=np.int64)
    if arr.ndim != 2 or arr.shape[1] != d:
        raise ValueError(f"points must have shape (M,{d}), got {arr.shape}")
    keys = np.zeros(arr.shape[0], dtype=np.int64)
    for j in range(d):
        keys = keys * 7 + arr[:, j]
    return keys


def box_counts(points, d, dtype=np.int32):
    """Exact array f of shape (7,)*d: f(q)=|N(q) cap P| for all q in Z7^d."""
    n = 7 ** d
    arr = np.zeros(n, dtype=dtype)
    keys = index_keys(points, d)
    if keys.size:
        np.add.at(arr, keys, 1)
    view = arr.reshape((7,) * d)
    for axis in range(d):
        vv = np.moveaxis(view, axis, 0)
        out = vv.copy()
        out[1:] += vv[:-1]
        out[:-1] += vv[1:]
        out[0] += vv[-1]
        out[-1] += vv[0]
        view = np.moveaxis(out, 0, axis)
    return view.reshape(-1)


def check_independent(points, d=10, return_counts=False):
    """Return exact verdict dict for a Z7^d point set."""
    pts = np.asarray(points, dtype=np.int64)
    M = int(pts.shape[0])
    if pts.size and (pts.min() < 0 or pts.max() > 6):
        raise ValueError("coordinates must be in 0..6")
    keys = index_keys(pts, d)
    uniq, counts = np.unique(keys, return_counts=True)
    has_duplicates = bool(uniq.size != M or (counts.max() > 1 if M else False))
    f = box_counts(pts, d)
    fmax = int(f.max()) if f.size else 0
    if M:
        at_points = f[keys]
        min_at_points = int(at_points.min())
        max_at_points = int(at_points.max())
        all_one = bool((at_points == 1).all())
    else:
        min_at_points = max_at_points = None
        all_one = False
    independent = bool(all_one and not has_duplicates)
    res = {
        "d": d,
        "M": M,
        "distinct_points": int(uniq.size),
        "has_duplicates": has_duplicates,
        "independent": independent,
        "max_neighborhood_count_over_Z7d": fmax,
        "min_count_at_points": min_at_points,
        "max_count_at_points": max_at_points,
        "number_of_addable_points_f_eq_0": int((f == 0).sum()),
        "number_of_points_with_f_eq_1": int((f == 1).sum()),
    }
    if return_counts:
        return res, f
    return res


if __name__ == "__main__":
    import argparse, json, time
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", required=True)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    with open(args.witness) as fh:
        w = json.load(fh)
    t0 = time.time()
    res = check_independent(w["points"], int(w["d"]))
    res["seconds"] = time.time() - t0
    res["witness"] = args.witness
    res["sha256_of_witness"] = __import__("hashlib").sha256(open(args.witness, "rb").read()).hexdigest()
    txt = json.dumps(res, indent=1)
    print(txt)
    if args.json_out:
        with open(args.json_out, "w") as fh:
            fh.write(txt + "\n")
