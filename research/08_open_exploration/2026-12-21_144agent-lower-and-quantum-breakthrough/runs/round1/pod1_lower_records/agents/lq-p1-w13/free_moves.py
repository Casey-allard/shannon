"""Check 1->k free-release moves from the d=7 M=3686 seed.

For every unoccupied vertex y with hit[y]==1 let x(y) be its unique
conflicting seed point.  Removing x(y) releases y.  If for some x the set
R(x)={y : hit[y]=1, x(y)=x} contains a subset of size k>=2 of pairwise
non-conflicting vertices then S \\ {x} union {y_1,...,y_k} is independent of
size 3685+k.  k=2 gives M=3687 (intermediate record).
"""
import os, sys, time, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C

SEEDS = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds'))


def conflict_matrix(Y):
    """Boolean (k,k) conflict matrix for points Y (coords int)."""
    Y = np.asarray(Y, dtype=np.int64)
    k = len(Y)
    diff = np.abs(Y[:, None, :] - Y[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    c = diff.max(axis=2) <= 1
    np.fill_diagonal(c, False)
    return c


def main():
    t0 = time.time()
    pts = C.load_seed_txt(os.path.join(SEEDS, 'd7_M3686.txt')).astype(np.int64)
    M = len(pts)
    idx = C.points_to_idx(pts)
    hit, nbr = C.build_hit(idx)
    occ = np.zeros(C.N, dtype=bool)
    occ[idx] = True
    free = np.where((~occ) & (hit == 1))[0]
    print('hit==1 unoccupied vertices:', len(free))
    # find unique witness for each free vertex
    fr = C.ALL_COORDS[free]                       # (F,7)
    cand = np.where(occ[idx][None, :])[0]         # all occupied indices 0..M-1 (occ at idx)
    # For each free vertex get its 2187 neighbours and check occupancy
    nb = C.neighbor_indices_for_points(free)      # (F,2187)
    occ_nb = occ[nb]                              # bool
    assert occ_nb.sum(axis=1).max() == 1
    pos = occ_nb.argmax(axis=1)                   # position in B(y)
    witness_idx = nb[np.arange(len(free)), pos]  # global point index of witness
    # map global point index -> position in pts
    pos_of = -np.ones(C.N, dtype=np.int32)
    pos_of[idx] = np.arange(M)
    wit_pos = pos_of[witness_idx]
    print('witness positions range', wit_pos.min(), wit_pos.max())
    # group
    from collections import defaultdict
    groups = defaultdict(list)
    for gi, wp in enumerate(wit_pos.tolist()):
        groups[wp].append(gi)
    sizes = np.array([len(v) for v in groups.values()])
    print('groups (occupied x with >=1 released vertex):', len(groups))
    print('group size histogram:', {int(s): int((sizes == s).sum()) for s in np.unique(sizes)})
    best = 0
    best_info = None
    found = None
    for wp, gis in groups.items():
        k = len(gis)
        if k < 2:
            continue
        Y = fr[gis]
        cm = conflict_matrix(Y)
        # existence of a non-conflicting pair
        free_pairs = np.argwhere(~np.triu(cm, 1) & ~np.eye(k, dtype=bool))
        free_pairs = [(int(i), int(j)) for i, j in free_pairs if i < j]
        if free_pairs and best < 2:
            best = 2
            best_info = (wp, gis, Y, cm, free_pairs[0])
    print('best independent subset in a single release group:', best)
    if best >= 2 and best_info is not None:
        wp, gis, Y, cm, (i, j) = best_info
        kept = np.delete(pts, wp, axis=0)
        newpts = np.vstack([kept, Y[i], Y[j]])
        out = {
            'source_seed': 'seeds/d7_M3686.txt',
            'removed_point': pts[wp].tolist(),
            'removed_position': int(wp),
            'added_points': [Y[i].tolist(), Y[j].tolist()],
            'M': int(len(newpts)),
            'conflicts': 0,
        }
        with open(os.path.join(HERE, 'free_move_candidate.json'), 'w') as f:
            json.dump(out, f, indent=1)
        with open(os.path.join(HERE, 'free_move_candidate_points.json'), 'w') as f:
            json.dump(newpts.tolist(), f)
        print('FOUND 1->2 release: remove', pts[wp].tolist(), 'add', Y[i].tolist(), Y[j].tolist())
    # Also report how many x have >=2 released vertices
    multi = {int(wp): len(gis) for wp, gis in groups.items() if len(gis) >= 2}
    print('number of x with >=2 released vertices:', len(multi))
    print('release group sizes >=2:', sorted(multi.values(), reverse=True)[:20])
    print('elapsed %.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
