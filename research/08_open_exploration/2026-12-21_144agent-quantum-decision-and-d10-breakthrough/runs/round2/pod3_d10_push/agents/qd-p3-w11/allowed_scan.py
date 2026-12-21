#!/usr/bin/env python3
"""Scan, for every used first-layer coset x of a d=10 witness, the size of the
5D allowed set A_x after dropping the whole fibre Y_x:
    A_x = { y : f_base(x,y) - |N5(y) cap Y_x| == 0 }.
Also records fibre size and whether |A_x| > |Y_x| (necessary condition for a
one-coset gain).  Exact integer arithmetic."""
import argparse, json, sys, time
from collections import defaultdict
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm
AG = Path(__file__).resolve().parent
N5 = 16807


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--f-file", required=True)
    ap.add_argument("--keys-file", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    t0 = time.time()
    f_base = np.load(args.f_file).reshape(-1)
    state = np.load(args.keys_file).astype(np.int64)
    xs = state // N5
    used, counts = np.unique(xs, return_counts=True)
    # group fibre keys per coset
    per = {}
    order = np.argsort(xs, kind='stable')
    xs_s = xs[order]
    st_s = state[order]
    bounds = np.searchsorted(xs_s, used, side='left').tolist() + [len(xs_s)]
    for i, c in enumerate(used.tolist()):
        per[int(c)] = st_s[bounds[i]:bounds[i + 1]] - int(c) * N5
    def dec(keys):
        tmp = np.asarray(keys, dtype=np.int64).copy()
        arr = np.zeros((len(tmp), 5), dtype=np.int64)
        for j in range(4, -1, -1):
            arr[:, j] = tmp % 7
            tmp //= 7
        return arr
    rows = []
    for i, c in enumerate(used.tolist()):
        c = int(c)
        fib = per[c]
        s = len(fib)
        own = bm.box5(dec(fib), dtype=np.int32)
        fslice = f_base[c * N5:(c + 1) * N5].astype(np.int32)
        resid = fslice - own
        allowed = int((resid == 0).sum())
        rows.append({"coset": c, "fibre": s, "allowed": allowed,
                     "allowed_gt_fibre": bool(allowed > s),
                     "allowed_minus_fibre": int(allowed - s),
                     "min_residual": int(resid.min())})
    byfib = defaultdict(list)
    for r in rows:
        byfib[r["fibre"]].append(r)
    summary = {"tag": args.tag, "M": len(state), "used_cosets": len(rows),
               "seconds": round(time.time() - t0, 2), "by_fibre": {}}
    print(f"tag {args.tag} M={len(state)} used_cosets={len(rows)}")
    for k in sorted(byfib):
        v = byfib[k]
        al = sorted(r["allowed"] for r in v)
        ngt = sum(1 for r in v if r["allowed_gt_fibre"])
        summary["by_fibre"][str(k)] = {
            "cosets": len(v), "allowed_min": al[0], "allowed_median": al[len(al)//2],
            "allowed_max": al[-1], "num_allowed_gt_fibre": ngt,
            "examples": [r["coset"] for r in v[:8]],
            "max_allowed_minus_fibre": max(r["allowed_minus_fibre"] for r in v),
        }
        print(f"fibre {k}: cosets={len(v)} allowed min/med/max={al[0]}/{al[len(al)//2]}/{al[-1]} "
              f"num_allowed>fibre={ngt} max(allowed-fibre)={summary['by_fibre'][str(k)]['max_allowed_minus_fibre']}")
    summary["rows"] = rows
    with open(args.out, "w") as fh:
        json.dump(summary, fh, indent=1)
    print("saved", args.out, "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
