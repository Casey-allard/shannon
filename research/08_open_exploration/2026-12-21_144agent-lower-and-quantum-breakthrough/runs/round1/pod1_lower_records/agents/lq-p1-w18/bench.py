"""Benchmark core primitives for d=8 SA."""
import os
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 8
N = 7 ** D
BASES = 7 ** np.arange(D, dtype=np.int64)


def build_n4():
    # flat index -> 4 coords; table of 81 neighbor flat indices within 7^4
    v = np.arange(7 ** 4, dtype=np.int64)
    c = np.empty((7 ** 4, 4), dtype=np.int64)
    t = v.copy()
    for j in range(4):
        c[:, j] = t % 7
        t //= 7
    # offsets {-1,0,1}^4
    off = np.array(np.meshgrid(*[[-1, 0, 1]] * 4, indexing="ij")).reshape(4, -1).T  # (81,4)
    return c, off


def make_nbrs_fn():
    c4, off = build_n4()
    # dims: for each base flat value lo, nbr_table[lo] = sorted flat neighbors
    w = 7 ** 4
    idx = (c4[:, None, :] + off[None, :, :]) % 7  # (2401,81,4)
    nbr_table = (idx * np.array([1, 7, 49, 343])).sum(axis=2).astype(np.int32)
    return nbr_table


def main():
    import z7lib
    seed = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
    pts = z7lib.load_points_txt(seed)
    P = np.array(pts, dtype=np.int64)
    flats = P @ BASES
    nbr_table = make_nbrs_fn()
    W = 7 ** 4
    print("nbr_table", nbr_table.shape)

    def nbrs(flat):
        lo = int(flat) % W
        hi = int(flat) // W
        return (nbr_table[lo][None, :] + W * nbr_table[hi][:, None]).ravel()

    # test one point neighborhood count
    t0 = time.time()
    for i in range(2000):
        nb = nbrs(flats[i % len(flats)])
    print("nbrs generation: %.1f us/call" % ((time.time() - t0) / 2000 * 1e6))

    # full conf via separable sliding window
    occ = np.zeros(N, dtype=np.uint8)
    occ[flats] = 1
    t0 = time.time()
    a = occ.reshape((7,) * D).astype(np.int16)
    for ax in range(D):
        b = a.copy()
        b += np.roll(a, 1, axis=ax)
        b += np.roll(a, -1, axis=ax)
        a = b
    conf = a.reshape(-1)
    print("full conf compute: %.3f s" % (time.time() - t0))
    print("conf at occupied min/max:", conf[flats].min(), conf[flats].max())
    print("energy:", int((conf[flats].astype(np.int64) - 1).sum() // 2))

    # update benchmark
    nbs = [nbrs(flats[i]) for i in range(2000)]
    t0 = time.time()
    for i in range(2000):
        conf[nbs[i]] -= 1
    dt = time.time() - t0
    print("conf fancy update 6561: %.1f us/call" % (dt / 2000 * 1e6))
    # restore
    for i in range(2000):
        conf[nbs[i]] += 1
    # lookup benchmark
    t0 = time.time()
    s = 0
    for i in range(100000):
        s += int(conf[nbs[i % 2000]])
    print("lookup: %.2f us/call" % ((time.time() - t0) / 100000 * 1e6))
    # random ints benchmark
    rng = np.random.default_rng(0)
    occ2 = np.zeros(N, dtype=np.uint8)
    occ2[flats] = 1
    idxr = rng.integers(0, N, size=100000)
    t0 = time.time()
    for i in range(100000):
        occ2[idxr[i]] ^= 1
    print("random single toggle: %.2f us/call" % ((time.time() - t0) / 100000 * 1e6))


if __name__ == "__main__":
    main()
