"""Structure inspection of the d=7 M=3686 seed (slice/fiber decomposition)."""
import os, sys, itertools
import numpy as np
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C

SEEDS = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds'))


def main():
    pts = C.load_seed_txt(os.path.join(SEEDS, 'd7_M3686.txt')).astype(np.int64)
    M = len(pts)
    print('M', M)
    # pair marginals 7x7 for every pair of coordinates
    for i in range(7):
        for j in range(i + 1, 7):
            H = np.zeros((7, 7), dtype=int)
            np.add.at(H, (pts[:, i], pts[:, j]), 1)
            nz = (H > 0).sum()
            print('pair (%d,%d): %d occupied cells, min=%d max=%d, row sums=%s' % (
                i, j, nz, H.min(), H.max(), H.sum(axis=1).tolist()))
    # projection sizes onto all 5-subsets and 6-subsets
    print('\nprojections onto 5-coordinate subsets:')
    for keep in itertools.combinations(range(7), 5):
        proj = pts[:, keep]
        u = np.unique(proj, axis=0)
        print('  keep %s : %d distinct (of %d)' % (keep, len(u), M))
    print('\nprojections onto 6-coordinate subsets:')
    for drop in range(7):
        keep = tuple(k for k in range(7) if k != drop)
        u = np.unique(pts[:, keep], axis=0)
        print('  drop %d : %d distinct (of %d)' % (drop, len(u), M))
    # for the last two coordinates, 49 cell table
    H = np.zeros((7, 7), dtype=int)
    np.add.at(H, (pts[:, 5], pts[:, 6]), 1)
    print('\n(coord5,coord6) 7x7 cell counts:')
    print(H)
    # high-value sets
    print('coord5 high slices', np.where(H.sum(axis=1) > 500)[0].tolist())
    print('coord6 high slices', np.where(H.sum(axis=0) > 500)[0].tolist())
    # 1D fibers along coord6: count occupied per (first 6 coords) line
    key6 = pts[:, :6] @ (7 ** np.arange(6))
    cnt = Counter(key6.tolist())
    print('\nfiber occupancy along coord6: histogram', Counter(cnt.values()))
    key5 = (pts[:, [0, 1, 2, 3, 4, 6]] @ (7 ** np.arange(6)))
    cnt5 = Counter(key5.tolist())
    print('fiber occupancy along coord5: histogram', Counter(cnt5.values()))
    # 2D (coord5,coord6) fibers over first 5 coords
    key2 = pts[:, :5] @ (7 ** np.arange(5))
    c2 = Counter(key2.tolist())
    print('2D (5,6) fiber sizes over coords0..4: histogram', Counter(c2.values()))
    # first-5 projection: does it satisfy independence? Wait a 2D fiber subset alone must be
    # independent in C7^2 (i.e. size <= 10).
    print('max (5,6)-fiber size', max(c2.values()), 'number of base keys', len(c2))


if __name__ == '__main__':
    main()
