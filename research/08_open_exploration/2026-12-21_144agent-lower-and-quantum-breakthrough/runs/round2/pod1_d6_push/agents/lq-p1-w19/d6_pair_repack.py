"""d=6 exact two-adjacent-slice repacking via HiGHS MILP.

Free slices (c,v) and (c,v+1).  Allowed pool for slice v is the complement of
the 5-D dilation of the fixed slice v-1; allowed pool for slice v+1 is the
complement of the dilation of fixed slice v+2.  Joint conflict graph on the
stacked 5-D coordinates (identical 5-D coords in adjacent slices conflict).
MILP: max independent set.  Any alpha > s_v + s_{v+1} is an improvement.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402
import lns_engine as E  # noqa: E402
import d6_repack as R  # noqa: E402

D = 6


def pair_pool_coords(I6, c, v):
    parr = np.moveaxis(I6, c, 0)
    out = []
    for vv, fixed in ((v, (v - 1) % 7), ((v + 1) % 7, (v + 2) % 7)):
        forb = C.dilate(parr[fixed])
        allowed = ~forb
        flat = np.flatnonzero(allowed.reshape(-1))
        Q5 = E.indices_to_points(flat, D - 1)
        out.append(Q5)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", default=os.path.join(HERE, "start_points.txt"))
    ap.add_argument("--out", dest="out", default=os.path.join(HERE, "output_pair_slice.json"))
    ap.add_argument("--time-limit", type=float, default=None)
    ap.add_argument("--coords", default=None, help="comma list of coords c to test (default all)")
    args = ap.parse_args()
    P = R.load_points(args.inp)
    M = P.shape[0]
    I6 = R.build_I6(P)
    coords = list(range(D)) if args.coords is None else [int(x) for x in args.coords.split(",")]
    results = []
    best = None
    t0 = time.time()
    for c in coords:
        sizes = np.bincount(P[:, c], minlength=7)
        for v in range(7):
            s = int(sizes[v] + sizes[(v + 1) % 7])
            Qa, Qb = pair_pool_coords(I6, c, v)
            Q = np.vstack([Qa, Qb])
            chosen, info = R.mis_milp(Q, time_limit=args.time_limit)
            alpha = len(chosen)
            gain = alpha - s
            rec = {"c": c, "v": v, "current": s, "pool": int(Q.shape[0]),
                   "pool_a": int(Qa.shape[0]), "pool_b": int(Qb.shape[0]),
                   "alpha": alpha, "gain": int(gain), "milp": info}
            results.append(rec)
            print(f"pair c={c} v={v},{v+1} current={s} pool={Q.shape[0]} alpha={alpha} "
                  f"gain={gain} status={info['status']} obj={info.get('obj')} t={info['elapsed_s']}s",
                  flush=True)
            if gain > 0 and (best is None or gain > best[0]):
                best = (gain, c, v, chosen, Q, Qa.shape[0], s)
            with open(args.out, "w") as fh:
                json.dump({"M": int(M), "results": results,
                           "best_gain": int(best[0]) if best else 0}, fh, indent=1)
    out = {"M": int(M), "results": results,
           "best_gain": int(best[0]) if best else 0,
           "elapsed_s": round(time.time() - t0, 1)}
    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=1)
    if best is not None:
        gain, c, v, chosen, Q, na, s = best
        newpts = Q[chosen]
        # split chosen by pool membership
        keepmask = np.ones(M, dtype=bool)
        keepmask &= ~((P[:, c] == v) | (P[:, c] == (v + 1) % 7))
        newfull = []
        for j in chosen:
            q = Q[j]
            if j < na:
                vv = v
            else:
                vv = (v + 1) % 7
            full = np.insert(q, c, vv)
            newfull.append(full)
        witness = np.vstack([P[keepmask], np.array(newfull, dtype=np.int64)])
        wpath = os.path.join(HERE, f"points_M{witness.shape[0]}.txt")
        R.save_points(wpath, witness)
        print("IMPROVEMENT M ->", witness.shape[0], "saved", wpath, flush=True)
    print("done best_gain", out["best_gain"], "elapsed", out["elapsed_s"], flush=True)


if __name__ == "__main__":
    main()
