#!/usr/bin/env python3
"""Shared exact utilities for the Round-2 d=6 push (lq-p1-w06).

Conventions (verified by mapping_selftest on small known sets):
  * A point x=(x0..x5) in [0,6]^6 has flat index
        flat(x) = x0*7^5 + x1*7^4 + ... + x5.
  * The full grid coords array is np.indices((7,)*6) moved to last axis and
    reshaped (N,6); coords[flat(x)] == x.
  * seed index p in 0..M-1 refers to pts[p]; its flat grid index is
    seed_flat[p].  Bit p of cov_mask[x] means seed point p covers x
    (x - pts[p] in {-1,0,1}^6 mod 7).  Never mix seed indices and flat indices.
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 6
N = 7 ** D
POW7 = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)
START_JSON = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))


def load_points_json(path):
    with open(path) as f:
        w = json.load(f)
    assert w.get("d") == D and w.get("kind") in (None, "discrete_z7")
    pts = [tuple(int(c) for c in p) for p in w["points"]]
    return pts, w


def flat_of(coords):
    return np.asarray(coords, dtype=np.int64) @ POW7


def decode_flat(f):
    cs = []
    v = int(f)
    for _ in range(D):
        cs.append(v % 7)
        v //= 7
    return cs[::-1]


def build(pts):
    pts = [tuple(int(c) for c in p) for p in pts]
    M = len(pts)
    pts_arr = np.array(pts, dtype=np.int64)
    if pts_arr.ndim != 2 or pts_arr.shape[1] != D:
        raise ValueError("bad points shape")
    if pts_arr.min() < 0 or pts_arr.max() > 6:
        raise ValueError("coordinate out of [0,6]")
    seed_flat = flat_of(pts_arr).astype(np.int64)
    if len(np.unique(seed_flat)) != M:
        raise ValueError("duplicate points")
    grid = np.indices((7,) * D, dtype=np.int8)
    coords = np.moveaxis(grid, 0, -1).reshape(N, D).astype(np.int64)
    # verify grid flat order
    assert np.array_equal(flat_of(coords[:100]), np.arange(100, dtype=np.int64))
    vals = np.array([6, 0, 1], dtype=np.int64)  # -1, 0, 1 mod 7
    meshes = np.meshgrid(*([vals] * D), indexing="ij")
    offs = np.stack([m.ravel() for m in meshes], axis=1)  # (729,6)
    x_all = (((pts_arr[:, None, :] + offs[None, :, :]) % 7) @ POW7).reshape(-1).astype(np.int32)
    y_all = np.repeat(np.arange(M, dtype=np.int32), offs.shape[0])
    order = np.argsort(x_all, kind="stable")
    xs = x_all[order]
    ys = y_all[order]
    phi = np.bincount(xs, minlength=N).astype(np.int64)
    csr = np.zeros(N + 1, dtype=np.int64)
    np.cumsum(phi, out=csr[1:])
    cov_mask = [0] * N
    for x in range(N):
        m = 0
        for y in ys[csr[x]:csr[x + 1]]:
            m |= 1 << int(y)
        cov_mask[x] = m
    seed_set = set(int(v) for v in seed_flat)
    by_mask = {}
    for x in range(N):
        if x not in seed_set:
            by_mask.setdefault(cov_mask[x], []).append(x)
    x_by_y = (((pts_arr[:, None, :] + offs[None, :, :]) % 7) @ POW7).astype(np.int32)
    return {
        "pts": pts, "M": M, "pts_arr": pts_arr, "seed_flat": seed_flat,
        "coords": coords, "phi": phi, "cov_mask": cov_mask, "by_mask": by_mask,
        "seed_set": seed_set, "x_by_y": x_by_y, "offs": offs, "csr": csr,
        "xs": xs, "ys": ys,
    }


def mask_bits(m):
    out = []
    while m:
        b = m & -m
        out.append(b.bit_length() - 1)
        m ^= b
    return out


def conflict_flat_pairs(coords, ia, ib):
    """Boolean array: ia[i] and ib[j] conflict (all cyclic coord distances <=1)."""
    a = coords[np.asarray(ia, dtype=np.int64)]
    b = coords[np.asarray(ib, dtype=np.int64)]
    diff = (a[:, None, :] - b[None, :, :]) % 7
    return np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)


def mapping_selftest():
    """Small known-set verification of every index convention before any LNS.

    Returns a dict of exact checks (all must be True).
    """
    checks = {}
    # 1. flat/decode roundtrip on structured and random points
    rng = np.random.default_rng(12345)
    sample = rng.integers(0, 7, size=(500, D))
    ok = True
    for c in sample:
        f = int(c @ POW7)
        if decode_flat(f) != [int(x) for x in c]:
            ok = False
    checks["flat_decode_roundtrip_500"] = ok
    checks["flat_examples"] = {
        "(0,0,0,0,0,0)": int(np.array([0] * D) @ POW7),
        "(0,0,0,0,0,1)": int(np.array([0, 0, 0, 0, 0, 1]) @ POW7),
        "(1,0,0,0,0,0)": int(np.array([1, 0, 0, 0, 0, 0]) @ POW7),
    }
    checks["flat_examples_ok"] = checks["flat_examples"] == {
        "(0,0,0,0,0,0)": 0, "(0,0,0,0,0,1)": 1, "(1,0,0,0,0,0)": 16807}

    # 2. tiny known sets
    # S1: one point -> its 3^6 closed neighborhood all have Phi=1, others 0.
    p0 = (0, 1, 2, 3, 4, 5)
    st1 = build([p0])
    neigh_idx = st1["x_by_y"][0]
    checks["single_point_x_by_y_len"] = int(len(neigh_idx)) == 729
    checks["single_point_x_by_y_unique"] = int(len(set(neigh_idx.tolist()))) == 729
    checks["single_point_x_by_y_self"] = int(flat_of(np.array([p0]))[0]) in set(neigh_idx.tolist())
    phi1 = st1["phi"]
    checks["single_point_phi_sum"] = int(phi1.sum()) == 729
    checks["single_point_phi01"] = bool(np.all((phi1 == 0) | (phi1 == 1))) and int((phi1 == 1).sum()) == 729
    expected = (((np.array(p0)[None, :] + st1["offs"]) % 7) @ POW7)
    checks["single_point_x_by_y_matches_coords"] = set(neigh_idx.tolist()) == set(int(x) for x in expected)
    checks["single_point_phi1_matches"] = set(np.flatnonzero(phi1 == 1).tolist()) == set(int(x) for x in expected)

    # S2: two conflicting points -> phi at p0 is 2 (self + other); not independent
    st2 = build([(0, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0)])
    checks["conflicting_pair_phi_at_p0_2"] = bool(st2["phi"][int(flat_of(np.array([(0, 0, 0, 0, 0, 0)]))[0])] == 2)
    # S3: two independent points (distance 2 in coord 0)
    q0, q1 = (0, 0, 0, 0, 0, 0), (2, 0, 0, 0, 0, 0)
    st3 = build([q0, q1])
    checks["independent_pair_phi_at_q0_1"] = bool(st3["phi"][0] == 1)
    checks["independent_pair_phi_at_q1_1"] = bool(st3["phi"][int(flat_of(np.array([q1]))[0])] == 1)
    checks["independent_pair_overlap"] = int((st3["phi"] == 2).sum())  # two cubes overlap
    # V_R for R={p0} via by_mask must equal closed neighborhood of q0
    Rmask = 1
    parts = []
    s = Rmask
    while s:
        parts.extend(st3["by_mask"].get(s, ()))
        s = (s - 1) & Rmask
    V = sorted(set([0, int(flat_of(np.array([q1]))[0])]) | set(int(x) for x in parts)) if False else None
    # For S1 (single point): V_{p0} = neighborhood, size 729
    Rmask = 1
    parts = []
    s = Rmask
    while s:
        parts.extend(st1["by_mask"].get(s, ()))
        s = (s - 1) & Rmask
    V1 = sorted(set(int(x) for x in neigh_idx.tolist()) | set(int(x) for x in parts))
    checks["single_point_VR_size"] = len(V1) == 729
    checks["single_point_VR_equals_neigh"] = V1 == sorted(int(x) for x in neigh_idx.tolist())
    # S4: seed-index -> flat-index mapping on a known 7-point independent set
    # pts4[i] = (i, 2i mod 7, 0,0,0,0): for d=i-j in 1..6, if cyclic(d)<=1 then
    # d in {1,6}, 2d mod 7 in {2,5} whose cyclic distance is 2, so no conflict.
    pts4 = [(i, (2 * i) % 7, 0, 0, 0, 0) for i in range(7)]
    st4 = build(pts4)
    expected_flat = np.array([i * 16807 + ((2 * i) % 7) * 2401 for i in range(7)], dtype=np.int64)
    checks["seed_flat_matches_expected_7"] = bool(np.array_equal(st4["seed_flat"], expected_flat))
    checks["seed_flat_decodes_to_pts"] = all(decode_flat(int(st4["seed_flat"][p])) == list(pts4[p]) for p in range(7))
    checks["known7_independent"] = bool(np.all(st4["phi"][st4["seed_flat"]] == 1))
    checks["known7_count"] = int(st4["phi"][st4["seed_flat"]].sum()) == 7

    checks["all_passed"] = all(v for k, v in checks.items() if isinstance(v, bool))
    return checks


if __name__ == "__main__":
    import sys
    res = mapping_selftest()
    print(json.dumps(res, indent=2, sort_keys=True))
    sys.exit(0 if res["all_passed"] else 1)
