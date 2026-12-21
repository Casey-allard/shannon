"""Analyse the read-only d=7 M=3686 seed: local structure for SA/PT design."""
import os, sys, time, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C

SEEDS = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds'))


def main():
    t0 = time.time()
    seed_path = os.path.join(SEEDS, 'd7_M3686.txt')
    pts = C.load_seed_txt(seed_path)
    M = len(pts)
    idx = C.points_to_idx(pts)
    print('seed:', seed_path)
    print('M =', M, 'unique =', len(set(idx.tolist())), 'shape =', pts.shape)
    hit, nbr = C.build_hit(idx)
    print('hit at occupied: min=%d max=%d sum=%d' % (hit[idx].min(), hit[idx].max(), hit[idx].sum()))
    conf = C.conflict_pairs_from_hit(hit, idx)
    print('conflicting pairs:', conf)
    occ = np.zeros(C.N, dtype=bool)
    occ[idx] = True
    hu = hit[~occ]
    tot = int((~occ).sum())
    print('unoccupied vertices:', tot)
    vals, cnts = np.unique(hu, return_counts=True)
    print('hit histogram over unoccupied vertices:')
    for v, c in zip(vals.tolist(), cnts.tolist()):
        if v <= 30 or c > 1000:
            print('  hit=%3d : %d' % (v, c))
    print('min hit on unoccupied =', int(hu.min()))
    # sanity: every point y is in B(x) for hit[y] points x. total sum
    print('sum hit over all =', int(hit.sum()), 'expected', M * C.NOFF)
    # coordinate distributions
    for i in range(C.D):
        print('coord %d slice counts:' % i, np.bincount(pts[:, i], minlength=7).tolist())
    # Minimal-hit points are candidate insertions.
    order = np.argsort(hu, kind='stable')
    print('first 10 min-hit unoccupied:', hu[order[:10]].tolist())
    # Check the 1->2 augmenting move structure:
    # for each occupied x, vertices with hit==1 whose unique hitting point is x
    # (these are the vertices that can be inserted after removing x).
    print('elapsed %.1fs' % (time.time() - t0))
    return {'M': M, 'conflicts': conf, 'min_unoccupied_hit': int(hu.min()),
            'hit_at_occupied_max': int(hit[idx].max())}


if __name__ == '__main__':
    main()
