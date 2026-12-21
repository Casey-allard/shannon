"""Debug bitset-plane count vs direct check."""
import os
import numpy as np
import z7lib

HERE = os.path.dirname(os.path.abspath(__file__))
W = 7 ** 4
BASES = 7 ** np.arange(8, dtype=np.int64)


def build_tables():
    v = np.arange(W, dtype=np.int64)
    c = np.empty((W, 4), dtype=np.int64)
    t = v.copy()
    for j in range(4):
        c[:, j] = t % 7
        t //= 7
    off = np.array(np.meshgrid(*[[-1, 0, 1]] * 4, indexing="ij")).reshape(4, -1).T
    idx = (c[:, None, :] + off[None, :, :]) % 7
    nbr = (idx * np.array([1, 7, 49, 343])).sum(axis=2).astype(np.int64)
    masks = [0] * W
    for lo in range(W):
        m = 0
        for x in nbr[lo]:
            m |= 1 << int(x)
        masks[lo] = m
    nbr_list = [[int(x) for x in row] for row in nbr]
    return nbr_list, masks


def main():
    seed = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
    pts = z7lib.load_points_txt(seed)
    P = np.array(pts, dtype=np.int64)
    flats = P @ BASES
    nbr_list, masks = build_tables()
    planes = [0] * W
    for f in flats:
        lo = int(f) % W
        hi = int(f) // W
        planes[hi] |= 1 << lo

    def count_at(lo, hi):
        lm = masks[lo]
        s = 0
        for h in nbr_list[hi]:
            s += (planes[h] & lm).bit_count()
        return s

    # direct count for a few points using occupancy
    occ = set(int(f) for f in flats)
    bad = []
    for f in flats[:]:
        f = int(f)
        lo, hi = f % W, f // W
        c = count_at(lo, hi)
        if c != 1:
            bad.append((f, lo, hi, c))
    print("bad total:", len(bad), bad[:10])
    # for first bad point compute direct count
    if bad:
        f, lo, hi, c = bad[0]
        # direct: iterate all flats, check conflict
        cnt = 0
        for g in occ:
            glo, ghi = g % W, g // W
            if ghi in nbr_list[hi] and glo in nbr_list[lo]:
                cnt += 1
        print("direct count at bad point:", cnt, "bitset:", c)
        # check planes[hi] bit
        print("bit at lo in planes[hi]:", (planes[hi] >> lo) & 1, "hi in nbr_list[hi]", hi in nbr_list[hi], "lo in nbr_list[lo]", lo in nbr_list[lo])
        # len nbr_list[hi] unique?
        print("len nbr_list[hi]", len(nbr_list[hi]), "unique", len(set(nbr_list[hi])))
        # check lo in masks[lo]
        print("lo bit in masks[lo]:", (masks[lo] >> lo) & 1)
        # count which h in nbr_list[hi] contains point? 
        w = 0
        for h in nbr_list[hi]:
            w += (planes[h] & masks[lo]).bit_count()
        print("recount:", w)


if __name__ == "__main__":
    main()
