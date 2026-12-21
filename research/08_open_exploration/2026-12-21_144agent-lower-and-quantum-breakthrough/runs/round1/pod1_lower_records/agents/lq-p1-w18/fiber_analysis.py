"""Fiber analysis: for each base triple in Z7^3, compute allowed suffix region in Z7^5."""
import os
import time
import numpy as np
import z7lib

HERE = os.path.dirname(os.path.abspath(__file__))
N5 = 7 ** 5
B5 = np.array([1, 7, 49, 343, 2401], dtype=np.int64)


def main():
    seed = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
    pts = z7lib.load_points_txt(seed)
    P = np.array(pts, dtype=np.int64)
    keys3 = P[:, 0] * 49 + P[:, 1] * 7 + P[:, 2]
    u, c = np.unique(keys3, return_counts=True)
    # decode triple coordinates
    coords3 = {}
    for k in u:
        a = int(k) // 49
        b = (int(k) // 7) % 7
        cc = int(k) % 7
        coords3[int(k)] = (a, b, cc)
    slices = {}
    for k in u:
        m = keys3 == k
        slices[int(k)] = P[m][:, 3:].astype(np.int64)
    # offsets 5D
    off5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int64)  # (243,5)
    # build neighborhood mask per triple
    t0 = time.time()
    masks = {}
    for k in u:
        S = slices[int(k)]
        idx = (S[:, None, :] + off5[None, :, :]) % 7  # (n,243,5)
        flat = (idx * B5).sum(axis=2).ravel()
        mask = np.zeros(N5, dtype=bool)
        mask[flat] = True
        masks[int(k)] = mask
    print("built masks %.2fs" % (time.time() - t0))

    # for each triple, forbidden = OR masks of neighbor triples t'!=t with |d|<=1 in all 3 cyc coords
    rows = []
    for k in u:
        k = int(k)
        a, b, cc = coords3[k]
        forb = np.zeros(N5, dtype=bool)
        nbrs = []
        for k2 in u:
            k2 = int(k2)
            if k2 == k:
                continue
            a2, b2, c2 = coords3[k2]
            da = min((a - a2) % 7, (a2 - a) % 7)
            db = min((b - b2) % 7, (b2 - b) % 7)
            dc = min((cc - c2) % 7, (c2 - cc) % 7)
            if da <= 1 and db <= 1 and dc <= 1:
                forb |= masks[k2]
                nbrs.append(k2)
        allowed = ~forb
        St = slices[k]
        sflat = (St * B5).sum(axis=1)
        ok = bool(allowed[sflat].all())
        rows.append((k, (a, b, cc), len(St), int(allowed.sum()), ok, len(nbrs)))
    rows.sort(key=lambda r: -r[3])
    print("triple (a,b,c)  cur  allowed  ok nbrs")
    for r in rows:
        print("%3d (%d,%d,%d) cur=%4d allowed=%5d ok=%s nbrs=%d" % (r[0], *r[1], r[2], r[3], r[4], r[5]))
    print("total allowed sum:", sum(r[3] for r in rows))
    # histogram allowed by current size
    import collections
    h = collections.defaultdict(list)
    for r in rows:
        h[r[2]].append(r[3])
    for k in sorted(h):
        print("cur=%d count=%d allowed min/mean/max: %d %.1f %d" % (k, len(h[k]), min(h[k]), np.mean(h[k]), max(h[k])))


if __name__ == "__main__":
    main()
