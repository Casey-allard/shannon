"""Compute full conflict-count histogram of the d=8 seed."""
import os
import time
import numpy as np
import z7lib

HERE = os.path.dirname(os.path.abspath(__file__))
D = 8
N = 7 ** D
W = 7 ** 4
BASES = 7 ** np.arange(D, dtype=np.int64)


def full_conf(occ):
    a = occ.reshape((7,) * D).astype(np.int16)
    for ax in range(D):
        b = a.copy()
        b += np.roll(a, 1, axis=ax)
        b += np.roll(a, -1, axis=ax)
        a = b
    return a.reshape(-1)


def build_n4():
    v = np.arange(W, dtype=np.int64)
    c = np.empty((W, 4), dtype=np.int64)
    t = v.copy()
    for j in range(4):
        c[:, j] = t % 7
        t //= 7
    off = np.array(np.meshgrid(*[[-1, 0, 1]] * 4, indexing="ij")).reshape(4, -1).T
    idx = (c[:, None, :] + off[None, :, :]) % 7
    nbr = (idx * np.array([1, 7, 49, 343])).sum(axis=2).astype(np.int64)
    return nbr


def main():
    seed = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
    pts = z7lib.load_points_txt(seed)
    P = np.array(pts, dtype=np.int64)
    flats = P @ BASES
    occ = np.zeros(N, dtype=np.uint8)
    occ[flats] = 1
    t0 = time.time()
    conf = full_conf(occ)
    print("full_conf %.3fs" % (time.time() - t0))
    print("occupied conf min/max:", conf[flats].min(), conf[flats].max())
    h = np.bincount(conf, minlength=30)
    print("conf hist (all points):", h.tolist())
    h[1] -= len(flats)  # exclude occupied from conf==1 count
    print("empty conf hist:", h.tolist())
    empt = conf == 0
    print("empty conf==0 count:", int(empt.sum()))
    print("empty conf==1 count:", int((conf == 1).sum()))
    print("empty conf==2 count:", int((conf == 2).sum()))
    # mobility: for each occupied point, how many empty neighbors q with conf[q]==1
    nbr = build_n4()
    nbr_lists = [[int(x) for x in row] for row in nbr]
    # gather conf for neighbors of a sample of occupied points
    W = 7 ** 4
    conf_flat = conf

    def nbrs_flat(f):
        lo = int(f) % W
        hi = int(f) // W
        return (nbr[lo][None, :] + W * nbr[hi][:, None]).ravel()

    t0 = time.time()
    sample = flats[np.random.default_rng(0).choice(len(flats), 200, replace=False)]
    mob = []
    for f in sample:
        nb = nbrs_flat(f)
        c = conf_flat[nb]
        o = occ[nb]
        # candidate q: empty, conf==1, not p
        sel = (c == 1) & (o == 0)
        mob.append(int(sel.sum()))
    print("mobility over 200 occupied: min %d max %d mean %.1f (%.1f us/point)" % (
        min(mob), max(mob), np.mean(mob), (time.time() - t0) / 200 * 1e6))
    print("mobility sample:", mob[:40])


if __name__ == "__main__":
    main()
