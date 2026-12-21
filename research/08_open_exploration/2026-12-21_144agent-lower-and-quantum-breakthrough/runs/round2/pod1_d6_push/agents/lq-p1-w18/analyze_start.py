"""Analyze START_d6_M1120.json: exact verification, conflict histogram, fiber decomposition."""
import json
import os
import time
import collections
import itertools
import numpy as np
import z7lib6

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))
D = 6
N = 7 ** D
BASES = 7 ** np.arange(D, dtype=np.int64)


def full_conf(occ, d):
    a = occ.reshape((7,) * d).astype(np.int16)
    for ax in range(d):
        b = a.copy()
        b += np.roll(a, 1, axis=ax)
        b += np.roll(a, -1, axis=ax)
        a = b
    return a.reshape(-1)


def load_json_pts(path):
    with open(path) as f:
        obj = json.load(f)
    pts = [tuple(int(c) for c in p) for p in obj["points"]]
    return obj, pts


def fiber_stats(P, fixed_cols, verbose=False):
    """Group by fixed_cols; compute slice sizes and allowed suffix-pool sizes.

    Returns list of dicts: key tuple, fixed coords, slice size, allowed count, allowed flat indices.
    """
    d = P.shape[1]
    fixed_cols = list(fixed_cols)
    rem = [j for j in range(d) if j not in fixed_cols]
    kf = len(fixed_cols)
    kr = len(rem)
    Nr = 7 ** kr
    Br = 7 ** np.arange(kr, dtype=np.int64)
    # encoded fixed key base-7 in order fixed_cols
    key = np.zeros(len(P), dtype=np.int64)
    for i, j in enumerate(fixed_cols):
        key += P[:, j] * (7 ** i)
    u, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    # suffix coords
    Pr = P[:, rem].astype(np.int64)
    sflat = Pr @ Br
    slices = {}
    for i, kv in enumerate(u):
        slices[int(kv)] = sflat[inv == i]
    # 3^kf offsets in fixed coords
    if kf == 0:
        offs = np.zeros((1, 0), dtype=np.int64)
    else:
        offs = np.array(np.meshgrid(*[[-1, 0, 1]] * kf, indexing="ij")).reshape(kf, -1).T.astype(np.int64)
    # slice masks: dilation in remaining dims
    offr = np.array(np.meshgrid(*[[-1, 0, 1]] * kr, indexing="ij")).reshape(kr, -1).T.astype(np.int64)
    masks = {}
    for kv in u:
        kv = int(kv)
        S = slices[kv]
        if len(S) == 0:
            masks[kv] = np.zeros(Nr, dtype=bool)
            continue
        C = np.empty((len(S), kr), dtype=np.int64)
        t = S.copy()
        for j in range(kr):
            C[:, j] = t % 7
            t //= 7
        idx = (C[:, None, :] + offr[None, :, :]) % 7
        flat = (idx * Br).sum(axis=2).ravel()
        m = np.zeros(Nr, dtype=bool)
        m[flat] = True
        masks[kv] = m
    # decode slice key coords
    keys_coords = {}
    for kv in u:
        kv = int(kv)
        c = []
        t = kv
        for _ in range(kf):
            c.append(t % 7)
            t //= 7
        keys_coords[kv] = tuple(c)
    out = []
    for kv in u:
        kv = int(kv)
        c = keys_coords[kv]
        forb = np.zeros(Nr, dtype=bool)
        for ko in offs:
            c2 = tuple((c[i] + int(ko[i])) % 7 for i in range(kf))
            # encode c2
            k2 = 0
            for i in range(kf):
                k2 += c2[i] * (7 ** i)
            if k2 == kv:
                continue
            if k2 in masks:
                forb |= masks[k2]
        allowed = np.flatnonzero(~forb)
        out.append({"key": kv, "fixed": c, "size": int(cnt[np.searchsorted(u, kv)]),
                    "allowed": int(len(allowed)), "allowed_idx": allowed, "rem": rem})
    return out, u


def main():
    t_all = time.time()
    obj, pts = load_json_pts(START)
    M = len(pts)
    d = len(pts[0])
    print("START:", START)
    print("witness_id:", obj.get("witness_id"))
    print("sha256:", z7lib6.sha256_file(START))
    print("M=%d d=%d" % (M, d))
    P = np.array(pts, dtype=np.int64)
    ok2, m2 = z7lib6.direct_verify(pts, d)
    print("direct verify:", ok2, m2)
    ok1, m1 = z7lib6.bitmask_verify(pts, d)
    print("bitmask verify:", ok1, m1)
    assert ok1 and ok2
    flats = P @ BASES
    occ = np.zeros(N, dtype=np.uint8)
    occ[flats] = 1
    t0 = time.time()
    conf = full_conf(occ, d)
    print("full_conf %.3fs" % (time.time() - t0))
    print("occupied conf min/max:", int(conf[flats].min()), int(conf[flats].max()))
    print("energy:", int((conf[flats].astype(np.int64) - 1).sum() // 2))
    h = np.bincount(conf, minlength=20)
    he = h.copy()
    he[1] -= M
    print("empty conf hist 0..12:", he[:13].tolist())
    print("empty conf==0 (augment directly):", int((conf == 0).sum()))
    print("empty conf==1:", int(he[1]), "conf==2:", int(he[2]))
    print("coord counts:")
    for j in range(d):
        print(" x%d:" % j, np.bincount(P[:, j], minlength=7).tolist())
    # prefix slice histograms
    for k in [1, 2, 3]:
        keys = P[:, :k] @ (7 ** np.arange(k))
        uu, cc = np.unique(keys, return_counts=True)
        hh = collections.Counter(cc.tolist())
        print("prefix k=%d: distinct=%d size-hist=%s" % (k, len(uu), dict(sorted(hh.items())[:20])))
    # fiber analysis over all coordinate subsets of sizes 1,2,3
    for kf in [1, 2, 3]:
        print("=== fibers: fixed coord subsets of size %d ===" % kf)
        for fixed_cols in itertools.combinations(range(d), kf):
            stats, u = fiber_stats(P, fixed_cols)
            sizes = [s["size"] for s in stats]
            allowed = [s["allowed"] for s in stats]
            # count how many fibers have allowed <= some threshold
            n_small = sum(1 for a in allowed if a <= 120)
            n_open = sum(1 for s in stats if s["allowed"] > s["size"])
            # max slack = allowed - size; also count possible gain upper bound
            gain_ub = sum(max(0, s["allowed"] - s["size"]) for s in stats)
            print("fixed%s: nfib=%d sizes min/max=%d/%d allowed min/max=%d/%d small(<=120)=%d open=%d sum_maxslack=%d" % (
                fixed_cols, len(stats), min(sizes), max(sizes), min(allowed), max(allowed),
                n_small, n_open, gain_ub))
    print("total %.2fs" % (time.time() - t_all))


if __name__ == "__main__":
    main()
