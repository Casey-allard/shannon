"""Benchmark 5+3 split bitset query vs 4+4."""
import os
import time
import numpy as np
import z7lib

HERE = os.path.dirname(os.path.abspath(__file__))
BASES = 7 ** np.arange(8, dtype=np.int64)


def build_split(klow, khigh):
    Wl = 7 ** klow
    Wh = 7 ** khigh
    vl = np.arange(Wl, dtype=np.int64)
    cl = np.empty((Wl, klow), dtype=np.int64)
    t = vl.copy()
    for j in range(klow):
        cl[:, j] = t % 7
        t //= 7
    offl = np.array(np.meshgrid(*[[-1, 0, 1]] * klow, indexing="ij")).reshape(klow, -1).T
    idxl = (cl[:, None, :] + offl[None, :, :]) % 7
    nbrl = (idxl * (7 ** np.arange(klow))).sum(axis=2).astype(np.int64)  # (Wl, 3^klow)
    masks = [0] * Wl
    for lo in range(Wl):
        m = 0
        for x in nbrl[lo]:
            m |= 1 << int(x)
        masks[lo] = m
    nbrl_list = [[int(x) for x in row] for row in nbrl]
    # high
    vh = np.arange(Wh, dtype=np.int64)
    ch = np.empty((Wh, khigh), dtype=np.int64)
    t = vh.copy()
    for j in range(khigh):
        ch[:, j] = t % 7
        t //= 7
    offh = np.array(np.meshgrid(*[[-1, 0, 1]] * khigh, indexing="ij")).reshape(khigh, -1).T
    idxh = (ch[:, None, :] + offh[None, :, :]) % 7
    nbrh = (idxh * (7 ** np.arange(khigh))).sum(axis=2).astype(np.int64)
    nbrh_list = [[int(x) for x in row] for row in nbrh]
    return Wl, Wh, masks, nbrl_list, nbrh_list


def main():
    seed = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
    pts = z7lib.load_points_txt(seed)
    P = np.array(pts, dtype=np.int64)
    flats = P @ BASES
    for (kl, kh) in [(4, 4), (5, 3), (3, 5)]:
        Wl, Wh, masks, nbrl_list, nbrh_list = build_split(kl, kh)
        planes = [0] * Wh
        for f in flats:
            f = int(f)
            lo = f % Wl
            hi = f // Wl
            planes[hi] |= 1 << lo

        def count_at(lo, hi):
            lm = masks[lo]
            s = 0
            for h in nbrh_list[hi]:
                s += (planes[h] & lm).bit_count()
            return s

        t0 = time.time()
        bad = 0
        for i in range(3000):
            f = int(flats[i % len(flats)])
            c = count_at(f % Wl, f // Wl)
            if c != 1:
                bad += 1
        dt = (time.time() - t0) / 3000 * 1e6
        print("split %d+%d: %.2f us/call bad=%d  (low bits=%d, nbrh=%d, nothers=%d)" % (
            kl, kh, dt, bad, Wl, len(nbrh_list[0]), len(nbrl_list[0])))


if __name__ == "__main__":
    main()
