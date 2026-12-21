"""d=6 exact slice-repacking via HiGHS MILP (scipy.optimize.milp).

Subcommands:
  single-slice  : for every coordinate c and slice value v, free that slice,
                  compute the exact allowed pool in Z7^5, solve exact MIS with
                  HiGHS.  If alpha > current slice size, build the improved
                  point set (keeping all other points) and save it.
  two-slice     : free two adjacent slices (c,v),(c,v+1), solve joint exact MIS
                  over the union of their allowed pools with cross conflicts.
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402
import lns_engine as E  # noqa: E402

D = 6
N = 7 ** D


def load_points(path):
    pts = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append([int(t) for t in s.split()])
    return np.array(pts, dtype=np.int64)


def save_points(path, P):
    with open(path, "w") as fh:
        for r in P.tolist():
            fh.write(" ".join(map(str, r)) + "\n")


def conflict_pairs(Q):
    """Return (iu, ju) arrays of conflicting unordered pairs of rows of Q."""
    k = Q.shape[0]
    iu = []
    ju = []
    chunk = max(1, int(3_000_000 // max(1, k * Q.shape[1])))
    for a0 in range(0, k, chunk):
        a1 = min(k, a0 + chunk)
        diff = np.abs(Q[a0:a1, None, :] - Q[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        conf = np.all(diff <= 1, axis=2)
        for r in range(a1 - a0):
            i = a0 + r
            conf[r, :i + 1] = False
            js = np.flatnonzero(conf[r])
            if js.size:
                iu.append(np.full(js.size, i, dtype=np.int64))
                ju.append(js.astype(np.int64))
    if not iu:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    return np.concatenate(iu), np.concatenate(ju)


def mis_milp(Q, time_limit=None, verbose=False, extra_constraints=None):
    """Exact max independent set on rows of Q (coords in Z7^m). Exact edges from
    cyclic Chebyshev<=1 conflicts. Returns chosen row indices, info."""
    k = Q.shape[0]
    if k == 0:
        return np.zeros(0, dtype=np.int64), {"status": "empty", "k": 0}
    iu, ju = conflict_pairs(Q)
    e = iu.size
    rows = np.concatenate([np.arange(e), np.arange(e)])
    cols = np.concatenate([iu, ju])
    data = np.ones(2 * e)
    cons = [LinearConstraint(coo_matrix((data, (rows, cols)), shape=(e, k)).tocsr(),
                             -np.inf, 1.0)]
    if extra_constraints is not None:
        cons.extend(extra_constraints)
    opts = {"presolve": True, "mip_rel_gap": 0.0, "disp": bool(verbose)}
    if time_limit is not None:
        opts["time_limit"] = float(time_limit)
    t0 = time.time()
    res = milp(c=-np.ones(k), integrality=np.ones(k),
               bounds=Bounds(np.zeros(k), np.ones(k)),
               constraints=cons, options=opts)
    dt = time.time() - t0
    info = {"k": int(k), "edges": int(e), "status": int(res.status),
            "message": str(res.message), "fun": None if res.fun is None else float(res.fun),
            "elapsed_s": round(dt, 3)}
    if res.x is not None:
        chosen = np.flatnonzero(res.x > 0.5)
        info["obj"] = int(chosen.size)
        return chosen.astype(np.int64), info
    info["obj"] = None
    return np.zeros(0, dtype=np.int64), info


def slice_pool(I6, c, forbid_slices):
    """Allowed pool (7^5 pattern and coords in remaining axes) inside slice c=v
    given that slices forbid_slices (list of (c,value)) are fixed."""
    parr = np.moveaxis(I6, c, 0)
    forb = np.zeros((7,) * (D - 1), dtype=bool)
    for (cc, vv) in forbid_slices:
        assert cc == c
        forb |= C.dilate(parr[vv])
    allowed = ~forb
    flat = np.flatnonzero(allowed.reshape(-1))
    Q5 = E.indices_to_points(flat, D - 1)
    return allowed, flat, Q5


def build_I6(P):
    idx = E.encode(P, D)
    I = np.zeros(N, dtype=bool)
    I[idx] = True
    return I.reshape((7,) * D)


def single_slice_pass(P, time_limit=None, verbose=False):
    M = P.shape[0]
    I6 = build_I6(P)
    results = []
    best_gain = 0
    best = None
    for c in range(D):
        sizes = np.bincount(P[:, c], minlength=7)
        for v in range(7):
            s = int(sizes[v])
            allowed, flat, Q5 = slice_pool(I6, c, [(c, (v - 1) % 7), (c, (v + 1) % 7)])
            chosen, info = mis_milp(Q5, time_limit=time_limit, verbose=verbose)
            alpha = len(chosen)
            gain = alpha - s
            rec = {"c": c, "v": v, "current": s, "pool": int(Q5.shape[0]),
                   "alpha": alpha, "gain": int(gain), "milp": info}
            results.append(rec)
            print(f"single c={c} v={v} current={s} pool={Q5.shape[0]} alpha={alpha} "
                  f"gain={gain} status={info['status']} t={info['elapsed_s']}s", flush=True)
            if gain > best_gain:
                best_gain = gain
                best = (c, v, chosen, Q5)
    out = {"M": int(M), "results": results, "best_gain": int(best_gain)}
    witness = None
    if best is not None:
        c, v, chosen, Q5 = best
        newpts = Q5[chosen].copy()
        newpts_full = np.insert(newpts, c, v, axis=1)
        keep = P[P[:, c] != v]
        witness = np.vstack([keep, newpts_full])
        out["witness_M"] = int(witness.shape[0])
    return out, witness


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["single-slice"])
    ap.add_argument("--in", dest="inp", default=os.path.join(HERE, "start_points.txt"))
    ap.add_argument("--out", dest="out", default=os.path.join(HERE, "output_single_slice.json"))
    ap.add_argument("--time-limit", type=float, default=None)
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()
    P = load_points(args.inp)
    out, witness = single_slice_pass(P, time_limit=args.time_limit, verbose=args.verbose)
    out["input"] = args.inp
    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=1)
    if witness is not None:
        wpath = os.path.join(HERE, f"points_M{out['witness_M']}.txt")
        save_points(wpath, witness)
        print("IMPROVEMENT M ->", out["witness_M"], "saved", wpath, flush=True)
    print("best_gain", out["best_gain"], flush=True)


if __name__ == "__main__":
    main()
