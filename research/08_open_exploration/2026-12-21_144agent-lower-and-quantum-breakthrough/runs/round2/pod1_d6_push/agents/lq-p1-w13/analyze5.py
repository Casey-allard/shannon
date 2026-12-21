"""Analyse the read-only d=5 M=367 seed and perform exhaustive 1->2 release check."""
import os, sys, json, time
import numpy as np
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common5 as C

SEEDS = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds'))


def conflict_matrix(Y):
    Y = np.asarray(Y, dtype=np.int64)
    k = len(Y)
    diff = np.abs(Y[:, None, :] - Y[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    c = diff.max(axis=2) <= 1
    np.fill_diagonal(c, False)
    return c


def main():
    t0 = time.time()
    seed_path = os.path.join(SEEDS, 'd5_M367.txt')
    pts = C.load_seed_txt(seed_path).astype(np.int64)
    M = len(pts)
    idx = C.points_to_idx(pts)
    print('seed:', seed_path)
    print('M =', M, 'unique =', len(set(idx.tolist())))
    hit, nbr = C.build_hit(idx)
    occ = np.zeros(C.N, dtype=bool)
    occ[idx] = True
    conf = C.conflict_pairs_from_hit(hit, idx)
    print('occupied hit min/max:', int(hit[idx].min()), int(hit[idx].max()))
    print('conflicting pairs:', conf)
    hu = hit[~occ]
    print('unoccupied vertices:', len(hu))
    vals, cnts = np.unique(hu, return_counts=True)
    hist = {int(v): int(c) for v, c in zip(vals.tolist(), cnts.tolist())}
    print('hit histogram over unoccupied:', hist)
    print('min hit unoccupied =', int(hu.min()), ' maximal =', bool(hu.min() >= 1))
    print('sum hit =', int(hit.sum()), 'expected', M * C.NOFF)
    for i in range(C.D):
        print('coord %d slice counts:' % i, np.bincount(pts[:, i], minlength=7).tolist())

    # hit==1 releases
    free = np.where((~occ) & (hit == 1))[0]
    print('hit==1 unoccupied vertices:', len(free))
    pos_of = -np.ones(C.N, dtype=np.int32)
    pos_of[idx] = np.arange(M)
    groups = defaultdict(list)
    if len(free):
        nb = C.NBR[free]
        occ_nb = occ[nb]
        assert occ_nb.sum(axis=1).max() == 1
        pos = occ_nb.argmax(axis=1)
        wit_idx = nb[np.arange(len(free)), pos]
        wit_pos = pos_of[wit_idx]
        for gi, wp in enumerate(wit_pos.tolist()):
            groups[wp].append(int(free[gi]))
    gsizes = np.array([len(v) for v in groups.values()])
    print('release groups:', len(groups), 'size histogram:',
          {int(s): int((gsizes == s).sum()) for s in np.unique(gsizes)} if len(gsizes) else {})
    findings = []
    best = 0
    for wp, gis in groups.items():
        if len(gis) < 2:
            continue
        cm = conflict_matrix(C.ALL_COORDS[gis])
        freepairs = [(i, j) for i in range(len(gis)) for j in range(i + 1, len(gis))
                     if not cm[i, j]]
        findings.append({'witness_pos': int(wp), 'group_size': len(gis),
                         'independent_pairs': len(freepairs)})
        if freepairs:
            best = 2
    print('groups with >=2 released vertices:', findings)
    print('1->2 augmenting move exists:', best >= 2)

    # exact two-method verification
    t = time.time(); okA, msgA = C.verify_method_a_bitmask(pts.tolist())
    print('method A big-int bitmask:', okA, msgA, '(%.2fs)' % (time.time() - t))
    t = time.time(); okB, msgB = C.verify_method_b_fast(pts)
    print('method B direct cyclic pairwise:', okB, msgB, '(%.2fs)' % (time.time() - t))
    t = time.time(); okC, msgC, cc = C.verify_hit_count(pts)
    print('method C hit-count:', okC, msgC, '(%.2fs)' % (time.time() - t))

    out = {
        'seed': 'seeds/d5_M367.txt', 'M': M, 'unique': len(set(idx.tolist())),
        'conflicting_pairs': conf,
        'occupied_hit_min': int(hit[idx].min()), 'occupied_hit_max': int(hit[idx].max()),
        'unoccupied': int(len(hu)), 'unoccupied_hit_histogram': hist,
        'unoccupied_min_hit': int(hu.min()), 'maximal': bool(hu.min() >= 1),
        'hit1_unoccupied': int(len(free)),
        'release_groups': len(groups),
        'release_group_size_histogram': ({str(int(s)): int((gsizes == s).sum())
                                           for s in np.unique(gsizes)} if len(gsizes) else {}),
        'groups_ge2': findings,
        'one_for_two_augmenting_move_exists': bool(best >= 2),
        'slice_counts': {str(i): np.bincount(pts[:, i], minlength=7).tolist() for i in range(C.D)},
        'method_A_bigint_bitmask': bool(okA),
        'method_B_direct_cyclic': bool(okB),
        'method_C_hit_count': bool(okC),
        'seed_verified_zero_conflict': bool(okA and okB and okC),
    }
    with open(os.path.join(HERE, 'output_analyze5.json'), 'w') as f:
        json.dump(out, f, indent=1)
    print('wrote output_analyze5.json elapsed %.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
