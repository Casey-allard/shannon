"""Exact fiber/small-region MILP LNS for d=6 Z7^6 independent-set records.

For a chosen set of `kf` fixed coordinates, the state splits into fibers
(slices) over the remaining `kr = 6-kf` coordinates.  For each fiber we
compute the allowed suffix pool = points in Z7^kr not conflicting with any
point of any *outside* fiber, then solve the induced maximum independent set
EXACTLY with HiGHS MILP and replace the fiber if MIS > current size.

Every accepted replacement strictly increases M and preserves 0 conflicts.
Checkpoints are written in WITNESS_FORMAT + .sha256.
"""
import argparse
import itertools
import json
import os
import time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
import z7lib6

HERE = os.path.dirname(os.path.abspath(__file__))
D = 6
N = 7 ** D
BASES = 7 ** np.arange(D, dtype=np.int64)


def decode_flat(flat, kr):
    flat = np.asarray(flat, dtype=np.int64)
    C = np.empty((len(flat), kr), dtype=np.int64)
    t = flat.copy()
    for j in range(kr):
        C[:, j] = t % 7
        t //= 7
    return C


def make_offsets(k):
    if k == 0:
        return np.zeros((1, 0), dtype=np.int64)
    return np.array(np.meshgrid(*[[-1, 0, 1]] * k, indexing="ij")).reshape(k, -1).T.astype(np.int64)


def mis_milp(C, time_limit=None):
    """Exact maximum independent set in conflict graph on rows of C (kr coords)."""
    n = len(C)
    if n == 0:
        return 0, np.zeros(0, dtype=int), True
    edges_i = []
    edges_j = []
    for i in range(n):
        if i + 1 >= n:
            break
        d = C[i + 1:] - C[i]
        cyc = np.minimum(d % 7, (-d) % 7)
        conf = np.all(cyc <= 1, axis=1)
        js = np.flatnonzero(conf)
        if len(js):
            edges_i.append(np.full(len(js), i, dtype=np.int64))
            edges_j.append(js + i + 1)
    if edges_i:
        ei = np.concatenate(edges_i)
        ej = np.concatenate(edges_j)
        m = len(ei)
        rows = np.repeat(np.arange(m), 2)
        cols = np.empty(2 * m, dtype=np.int64)
        cols[0::2] = ei
        cols[1::2] = ej
        A = coo_matrix((np.ones(2 * m), (rows, cols)), shape=(m, n)).tocsr()
        cons = LinearConstraint(A, -np.inf, 1.0)
    else:
        cons = ()
    opts = {"mip_rel_gap": 0.0}
    if time_limit is not None:
        opts["time_limit"] = float(time_limit)
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=cons, options=opts)
    if res.x is None or not res.success:
        return int(round(-res.fun)) if res.fun is not None else 0, None, False
    x = np.round(res.x).astype(int)
    return int(x.sum()), np.flatnonzero(x == 1), True


class State:
    def __init__(self, pts, d=6):
        self.d = d
        self.pts = set(tuple(int(c) for c in p) for p in pts)
        self.occ = np.zeros(7 ** d, dtype=np.uint8)
        P = np.array(sorted(self.pts), dtype=np.int64)
        self.flats = P @ BASES
        self.occ[self.flats] = 1

    def M(self):
        return len(self.pts)

    def to_points(self):
        P = np.array(sorted(self.pts), dtype=np.int64)
        return P.tolist()


def write_witness(state, path, witness_id, notes):
    pts = state.to_points()
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": "pod1_d6_push", "agent": "lq-p1-w18",
                   "method": "exact fiber allowed-pool MILP LNS (HiGHS, mip_rel_gap=0)"},
        "notes": notes,
    }
    with open(path, "w") as f:
        json.dump(obj, f)
    sha = z7lib6.sha256_file(path)
    with open(path + ".sha256", "w") as f:
        f.write("%s  %s\n" % (sha, os.path.basename(path)))
    return sha


def optimize_grouping(state, fixed_cols, order_seed=0, rng=None, max_fibers=None,
                      time_limit=None, verbose=True, log=print):
    """One pass over all fibers of `fixed_cols`; accept every strict MIS gain."""
    d = state.d
    kf = len(fixed_cols)
    rem = [j for j in range(d) if j not in fixed_cols]
    kr = len(rem)
    Nr = 7 ** kr
    Br = 7 ** np.arange(kr, dtype=np.int64)
    offs_f = make_offsets(kf)
    offr = make_offsets(kr)
    # build slices: key -> list of suffix flats
    P = np.array(sorted(state.pts), dtype=np.int64)
    key = np.zeros(len(P), dtype=np.int64)
    for i, j in enumerate(fixed_cols):
        key += P[:, j] * (7 ** i)
    sflat_all = P[:, rem] @ Br if len(P) else np.zeros(0, dtype=np.int64)
    slices = {}
    for kv in np.unique(key):
        slices[int(kv)] = sflat_all[key == kv].copy()
    keys_coords = {}
    for kv in slices:
        c = []
        t = kv
        for _ in range(kf):
            c.append(t % 7)
            t //= 7
        keys_coords[kv] = tuple(c)
    # neighbor keys list per key (including self separately)
    def encode(c):
        v = 0
        for i in range(kf):
            v += c[i] * (7 ** i)
        return v
    neighb = {}
    for kv in slices:
        c = keys_coords[kv]
        lst = []
        for ko in offs_f:
            c2 = tuple((c[i] + int(ko[i])) % 7 for i in range(kf))
            k2 = encode(c2)
            if k2 != kv and k2 in slices:
                lst.append(k2)
        neighb[kv] = lst
    mask_cache = {}

    def slice_mask(kv):
        if kv in mask_cache:
            return mask_cache[kv]
        S = slices[kv]
        if len(S) == 0:
            m = np.zeros(Nr, dtype=bool)
        else:
            C = decode_flat(S, kr)
            idx = (C[:, None, :] + offr[None, :, :]) % 7
            flat = (idx * Br).sum(axis=2).ravel()
            m = np.zeros(Nr, dtype=bool)
            m[flat] = True
        mask_cache[kv] = m
        return m

    order = list(slices.keys())
    if rng is not None:
        rng.shuffle(order)
    else:
        # deterministic order by (size, allowed-ish)
        order.sort()
    gains = 0
    nmilp = 0
    for idx_k, kv in enumerate(order):
        if kv not in slices or len(slices[kv]) == 0:
            continue
        forb = np.zeros(Nr, dtype=bool)
        for k2 in neighb[kv]:
            forb |= slice_mask(k2)
        allowed = np.flatnonzero(~forb)
        cur = len(slices[kv])
        if len(allowed) <= cur:
            continue
        C = decode_flat(allowed, kr)
        g, sel, ok = mis_milp(C, time_limit=time_limit)
        nmilp += 1
        if not ok:
            log("  [%s] fiber %s cur=%d allowed=%d MILP failed" % (fixed_cols, keys_coords[kv], cur, len(allowed)))
            continue
        if g > cur:
            old = slices[kv]
            new = allowed[sel].astype(np.int64)
            # update state points
            fixed_vals = keys_coords[kv]
            old_pts = []
            for sf in old:
                p = [0] * d
                for i, j in enumerate(fixed_cols):
                    p[j] = fixed_vals[i]
                t = int(sf)
                for j in rem:
                    p[j] = t % 7
                    t //= 7
                old_pts.append(tuple(p))
            new_pts = []
            for sf in new:
                p = [0] * d
                for i, j in enumerate(fixed_cols):
                    p[j] = fixed_vals[i]
                t = int(sf)
                for j in rem:
                    p[j] = t % 7
                    t //= 7
                new_pts.append(tuple(p))
            for p in old_pts:
                state.pts.discard(p)
            for p in new_pts:
                state.pts.add(p)
            slices[kv] = new
            mask_cache.pop(kv, None)
            gains += g - cur
            if verbose:
                log("  [%s] fiber %s cur=%d allowed=%d -> MIS=%d  GAIN +%d  M=%d" % (
                    fixed_cols, keys_coords[kv], cur, len(allowed), g, g - cur, state.M()))
        # end
        if max_fibers is not None and idx_k + 1 >= max_fibers:
            break
    # rebuild occ sanity
    state.occ[:] = 0
    P2 = np.array(sorted(state.pts), dtype=np.int64)
    state.flats = P2 @ BASES
    state.occ[state.flats] = 1
    return gains, nmilp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--outdir", default=HERE)
    ap.add_argument("--mode", default="pairs", help="pairs|triples|quads|mixed")
    ap.add_argument("--max-sweeps", type=int, default=3)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--time-limit", type=float, default=None)
    args = ap.parse_args()

    with open(args.input) as f:
        obj = json.load(f)
    pts = [tuple(int(c) for c in p) for p in obj["points"]]
    state = State(pts)
    log_lines = []

    def log(s):
        print(s, flush=True)
        log_lines.append(s)

    log("input %s M=%d" % (args.input, state.M()))
    if args.mode == "pairs":
        groups = list(itertools.combinations(range(D), 2))
    elif args.mode == "triples":
        groups = list(itertools.combinations(range(D), 3))
    elif args.mode == "quads":
        groups = list(itertools.combinations(range(D), 4))
    elif args.mode == "singles":
        groups = list(itertools.combinations(range(D), 1))
    else:
        groups = []
    rng = np.random.default_rng(args.seed)
    best = state.M()
    witness_path = os.path.join(args.outdir, "witness_d6_M%d.json" % best)
    # do not overwrite the start input: only write when improved
    for sweep in range(args.max_sweeps):
        log("=== sweep %d mode=%s seed=%d ===" % (sweep, args.mode, args.seed))
        if rng is not None and sweep > 0:
            groups = list(groups)
            rng.shuffle(groups)
        total_gain = 0
        tot_milp = 0
        for fixed_cols in groups:
            g, nm = optimize_grouping(state, fixed_cols, rng=(rng if sweep > 0 else None),
                                      time_limit=args.time_limit, verbose=True, log=log)
            total_gain += g
            tot_milp += nm
            if state.M() > best:
                best = state.M()
                wp = os.path.join(args.outdir, "witness_d6_M%d.json" % best)
                sha = write_witness(state, wp, "lq-p1-w18-d6-M%d-fiber-lns" % best,
                                    "exact fiber allowed-pool MILP LNS from START M=1120")
                log("CHECKPOINT M=%d -> %s sha256=%s" % (best, wp, sha))
        log("sweep %d done: gain=%d MILPs=%d M=%d" % (sweep, total_gain, tot_milp, state.M()))
        if total_gain == 0:
            break
    wp = os.path.join(args.outdir, "witness_d6_M%d.json" % state.M())
    sha = write_witness(state, wp, "lq-p1-w18-d6-M%d-fiber-lns" % state.M(),
                        "exact fiber allowed-pool MILP LNS from START M=1120; FINAL")
    log("FINAL M=%d -> %s sha256=%s" % (state.M(), wp, sha))
    # verify both methods
    ok1, m1 = z7lib6.bitmask_verify(state.to_points(), 6)
    ok2, m2 = z7lib6.direct_verify(state.to_points(), 6)
    log("verify bitmask=%s %s ; direct=%s %s" % (ok1, m1, ok2, m2))
    with open(os.path.join(args.outdir, "fiber_lns_log_%s_s%d.txt" % (args.mode, args.seed)), "w") as f:
        f.write("\n".join(log_lines) + "\n")


if __name__ == "__main__":
    main()
