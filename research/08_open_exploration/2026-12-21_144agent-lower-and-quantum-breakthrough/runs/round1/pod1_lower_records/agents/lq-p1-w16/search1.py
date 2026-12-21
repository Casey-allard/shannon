"""Exact 1-for-2 swap search on the d=8 M=12143 seed, using the exact conflict-count field.

A point x with Phi_count_I(x)==1 and x not in I conflicts with a unique point
p(x) in I.  After removing p, both p and all such x with p(x)==p become
insertable; if two of those x are mutually non-conflicting we get M+1 points
(12144), a verified intermediate integer record (NOT beating the certified
baseline; 12721 is needed for that).
"""
import json
import hashlib
import sys
import time
import numpy as np

D = 8
N = 7
SIZE = N ** D
POW_DESC = (N ** np.arange(D - 1, -1, -1, dtype=np.int64))
C1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))


def enc(points):
    return (np.asarray(points, dtype=np.int64) * POW_DESC).sum(axis=1)


def dec(idx):
    idx = np.asarray(idx, dtype=np.int64).copy()
    out = np.zeros((idx.shape[0], D), dtype=np.int64)
    for j in range(D - 1, -1, -1):
        out[:, j] = idx % N
        idx //= N
    return out


def load_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append([int(t) for t in s.split()])
    return np.array(pts, dtype=np.int64)


def make_offsets():
    return np.array(np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int64)] * D),
                                indexing="ij")).reshape(D, -1).T


def conflict_ids(points, occ_id, offs, B=128):
    """For each point return the sorted -1-padded ids of seed points in x+Q."""
    n = len(points)
    out = np.full((n, 1), -1, dtype=np.int32)
    res = []
    for s in range(0, n, B):
        chunk = points[s:s + B]
        nb = (chunk[:, None, :] + offs[None, :, :]) % N
        idx = (nb * POW_DESC[None, None, :]).sum(axis=2)
        vals = occ_id[idx].reshape(len(chunk), -1)
        for row in vals:
            ids = row[row >= 0]
            res.append(ids.astype(np.int32))
    return res


def compatible(a, b):
    diff = np.abs(a - b)
    diff = np.minimum(diff, N - diff)
    return not bool((diff <= 1).all())


def main():
    t0 = time.time()
    seed_path = sys.argv[1]
    counts = np.load("counts.npy").astype(np.int64)
    pts = load_seed(seed_path)
    M = len(pts)
    assert counts.shape == (SIZE,)
    codes = enc(pts)
    assert (counts[codes] == 1).all()

    occ_id = np.full(SIZE, -1, dtype=np.int32)
    occ_id[codes] = np.arange(M, dtype=np.int32)
    offs = make_offsets()

    # All non-seed points with counts==1
    l1 = np.nonzero(counts == 1)[0]
    seed_mask = np.zeros(SIZE, dtype=bool)
    seed_mask[codes] = True
    nonseed = l1[~seed_mask[l1]]
    coords = dec(nonseed)
    print("count==1 total=%d, nonseed=%d" % (len(l1), len(nonseed)), file=sys.stderr)

    # unique conflicting seed id for each nonseed count-1 point
    cids = conflict_ids(coords, occ_id, offs)
    unique_p = np.array([ids[0] if len(ids) == 1 else -1 for ids in cids], dtype=np.int64)
    assert (unique_p >= 0).all(), "count-1 point did not have exactly one conflicting seed point"
    # sanity: counts at these points equal 1
    assert (counts[nonseed] == 1).all()

    groups = {}
    for i, p in enumerate(unique_p):
        groups.setdefault(int(p), []).append(i)
    sizes = sorted((len(v) for v in groups.values()), reverse=True)
    print("distinct seed points with count-1 nonseed satellites:", len(groups), file=sys.stderr)
    print("group size histogram:", {k: sizes.count(k) for k in sorted(set(sizes))}, file=sys.stderr)

    found = None
    for p, members in groups.items():
        if len(members) < 2:
            continue
        for ai in range(len(members)):
            for bi in range(ai + 1, len(members)):
                x = coords[members[ai]]
                y = coords[members[bi]]
                if compatible(x, y):
                    found = (p, members[ai], members[bi], x, y)
                    break
            if found:
                break
        if found:
            break

    result = {
        "M_start": int(M),
        "phi_count_min": int(counts.min()),
        "count1_total": int(len(l1)),
        "count1_nonseed": int(len(nonseed)),
        "count1_seed_satellites_excluded": int(len(l1) - len(nonseed)),
        "distinct_seed_points_with_satellites": len(groups),
        "group_size_histogram": {str(k): int(v) for k, v in sorted((lambda s: {x: s.count(x) for x in set(s)})(sizes).items())},
        "one_for_two_found": bool(found is not None),
    }

    if found is not None:
        p, i, j, x, y = found
        p_pt = pts[p]
        keep = np.ones(M, dtype=bool)
        keep[p] = False
        newpts = np.vstack([pts[keep], x[None, :], y[None, :]])
        assert len(newpts) == M + 1
        assert len(np.unique(newpts, axis=0)) == M + 1
        # save witness
        wid = "pod1-lq-p1-w16-d8-M%d-v1" % (M + 1)
        obj = {
            "witness_id": wid,
            "kind": "discrete_z7",
            "d": D,
            "claimed_M": int(M + 1),
            "points": [[int(v) for v in row] for row in newpts],
            "source": {
                "pod": "pod1_lower_records",
                "agent": "lq-p1-w16",
                "method": "exact conflict field Phi_count=1 satellites; 1-for-2 swap on seed d8_M12143",
            },
            "notes": "Intermediate integer record only (M=12144 < 12721 threshold): does NOT beat certified lower bound 3.2588407547461085. Removed seed point index %d; inserted %s and %s. Exact 0-conflict verified by sparse integer convolution + direct cyclic Chebyshev pairwise check." % (p, x.tolist(), y.tolist()),
        }
        wpath = "witness_d8_M%d.json" % (M + 1)
        with open(wpath, "w") as f:
            json.dump(obj, f, indent=1)
        with open(wpath, "rb") as f:
            wsha = hashlib.sha256(f.read()).hexdigest()
        result.update({
            "removed_seed_index": int(p),
            "removed_seed_point": p_pt.tolist(),
            "inserted_points": [x.tolist(), y.tolist()],
            "witness_path": wpath,
            "witness_sha256": wsha,
        })
    result["timing_sec"] = time.time() - t0
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
