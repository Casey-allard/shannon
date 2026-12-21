"""Benchmark bitset-plane (4D x 4D) representation for d=8."""
import os
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 8
N = 7 ** D
W = 7 ** 4
BASES = 7 ** np.arange(D, dtype=np.int64)


def build_tables():
    v = np.arange(W, dtype=np.int64)
    c = np.empty((W, 4), dtype=np.int64)
    t = v.copy()
    for j in range(4):
        c[:, j] = t % 7
        t //= 7
    off = np.array(np.meshgrid(*[[-1, 0, 1]] * 4, indexing="ij")).reshape(4, -1).T  # (81,4)
    idx = (c[:, None, :] + off[None, :, :]) % 7
    nbr = (idx * np.array([1, 7, 49, 343])).sum(axis=2).astype(np.int64)  # (2401,81)
    masks = np.zeros(W, dtype=object)
    for lo in range(W):
        m = 0
        for x in nbr[lo]:
            m |= 1 << int(x)
        masks[lo] = m
    nbr_list = [[int(x) for x in row] for row in nbr]
    return nbr_list, masks


def main():
    import z7lib
    seed = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
    pts = z7lib.load_points_txt(seed)
    P = np.array(pts, dtype=np.int64)
    flats = P @ BASES
    nbr_list, masks = build_tables()

    planes = [0] * W
    for f in flats:
        lo = int(f) % W
        hi = int(f) // W
        for h in nbr_list[hi]:
            planes[h] |= masks[lo]
    # fix: above adds lo-neighborhood to each h-plane, making dilation not occupancy! redo properly:
    planes = [0] * W
    for f in flats:
        lo = int(f) % W
        hi = int(f) // W
        planes[hi] |= 1 << lo

    def count_at(lo, hi):
        # number of occupied in N(lo,hi), not including q unless occupied
        lm = masks[lo]
        s = 0
        for h in nbr_list[hi]:
            s += (planes[h] & lm).bit_count()
        return s

    # sanity: occupied points have count>=1
    t0 = time.time()
    cs = [count_at(int(f) % W, int(f) // W) for f in flats[:2000]]
    print("count_at: %.1f us (min/max %d/%d)" % ((time.time() - t0) / 2000 * 1e6, min(cs), max(cs)))
    t0 = time.time()
    for i in range(2000):
        f = int(flats[i])
        c = count_at(f % W, f // W)
    print("count_at loop: %.1f us/call" % ((time.time() - t0) / 2000 * 1e6))

    # toggle cost: remove + add planes
    def toggle(flat, add):
        lo = int(flat) % W
        hi = int(flat) // W
        m = 1 << lo
        if add:
            for h in nbr_list[hi]:
                planes[h] |= m
        else:
            for h in nbr_list[hi]:
                planes[h] ^= m

    t0 = time.time()
    for i in range(2000):
        f = int(flats[i])
        toggle(f, False)
        toggle(f, True)
    print("toggle pair (81 ops each): %.1f us" % ((time.time() - t0) / 2000 * 1e6))

    # Verify full state energy: c at each occupied should be 1
    t0 = time.time()
    bad = 0
    for f in flats:
        f = int(f)
        if count_at(f % W, f // W) != 1:
            bad += 1
    print("full scan occupied: %.2fs bad=%d" % (time.time() - t0, bad))

    # proposal cost: count p, random q in N(p), count q
    rng = np.random.default_rng(1)
    t0 = time.time()
    tot = 0
    for i in range(20000):
        pf = int(flats[rng.integers(0, len(flats))])
        plo, phi = pf % W, pf // W
        qlo = nbr_list[plo][int(rng.integers(0, 81))]
        qhi = nbr_list[phi][int(rng.integers(0, 81))]
        cp = count_at(plo, phi)
        cq = count_at(qlo, qhi)
        tot += cp + cq
    print("proposal (2 counts + picks): %.1f us" % ((time.time() - t0) / 20000 * 1e6))


if __name__ == "__main__":
    main()
