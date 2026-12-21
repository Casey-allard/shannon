"""Structural analysis of the d=8 M=12143 seed.

- exact per-vertex I-neighbour counts cnt(q) = |N(q) cap I| via 8 cyclic box sums
- histogram, conditional structure
- exact verification of single-slice rigidity and sizes of 2-slice release pools
- test coordinate permutation / translation / coordinate-scaling automorphisms
- count 2-point trade candidates (q with cnt(q)==2)
Writes output_structure.json.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402

CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d8_M12143.txt")
D = 8
N = 7 ** D


def box_sum_indicator(I):
    """Exact closed-box count array, int16."""
    a = I.astype(np.int16)
    for ax in range(D):
        a = a + np.roll(a, 1, axis=ax) + np.roll(a, -1, axis=ax)
    return a


def translate_indices(v):
    """Return permutation perm such that perm[idx(x)] = idx(x+v)."""
    P = C.indices_to_points(np.arange(N, dtype=np.int64), D)
    Q = (P + np.asarray(v, dtype=np.int64)) % 7
    return C.encode_points(Q, D)


def main():
    pts = C.load_points(SEED, D)
    M = len(pts)
    idx = C.points_to_indices(pts)
    I = np.zeros(N, dtype=bool)
    I[idx] = True
    I2 = I.reshape((7,) * D)
    out = {"M": M}
    # coordinate marginals (sanity)
    out["marginals"] = {str(c): np.bincount(np.array(pts)[:, c], minlength=7).tolist()
                        for c in range(D)}
    # exact I-neighbour counts
    cnt = box_sum_indicator(I2)
    cntf = cnt.reshape(-1)
    hist = {str(k): int(v) for k, v in zip(*np.unique(cntf, return_counts=True))}
    out["cnt_histogram"] = hist
    out["cnt_min"] = int(cntf.min())
    out["cnt_max"] = int(cntf.max())
    out["cnt_mean"] = float(cntf.mean())
    out["cnt_on_I_unique_is_1"] = bool(np.all(cntf[idx] == 1))
    print("cnt histogram:", hist)
    print("cnt mean", float(cntf.mean()), "max", int(cntf.max()))
    # double check cnt via explicit neighbourhood of a few sample I points
    offs = np.array(np.meshgrid(*[[-1, 0, 1]] * D, indexing="ij")).reshape(D, -1).T
    rng = np.random.default_rng(12345)
    sample = rng.choice(idx, size=5, replace=False)
    for s in sample:
        p = C.indices_to_points(np.array([s]), D)[0]
        q = (p[None, :] + offs) % 7
        qi = C.encode_points(q, D)
        nI = int(I[qi].sum())
        assert nI == 1 and int(cntf[s]) == 1, (s, nI, cntf[s])
    print("sanity: sample cnt(I points)=1 checked")

    # cnt==2 pairs: which pairs of I points share a common non-I neighbour?
    q2 = np.flatnonzero(cntf == 2)
    out["num_cnt2_vertices"] = int(q2.size)
    pair_code = {}
    if q2.size:
        P2 = C.indices_to_points(q2, D)
        # for each q, find its 2 I neighbours by scanning the 3^D box
        # (vectorized per q would be 6561*|q2|; do in chunks)
        # Instead scan over I-neighbour offsets: membership of q+off in I
        # gives the neighbours of q (I points r with q in N(r) iff r in q+box).
        # Since q+box = q - box (symmetric), r in I cap (q + box).
        Icoords = np.array(pts, dtype=np.int64)
        Iflat = C.points_to_indices(Icoords)
        # build lookup from encoded I point -> I ordinal
        lut = np.full(N, -1, dtype=np.int32)
        lut[Iflat] = np.arange(M, dtype=np.int32)
        # for each q2 in chunks, gather I neighbours
        for a in range(0, q2.size, 400):
            b = min(q2.size, a + 400)
            QQ = P2[a:b]
            cand = (QQ[:, None, :] + offs[None, :, :]) % 7  # (chunk, 6561, 8)
            ci = C.encode_points(cand.reshape(-1, D), D).reshape(b - a, -1)
            hits = lut[ci]  # (chunk, 6561)
            hs = np.where(hits >= 0)
            # group by row
            rows = hs[0]
            cols = hits[hs]
            # 2 neighbours per row
            for r in np.unique(rows):
                nbr = sorted(int(x) for x in cols[rows == r])
                if len(nbr) != 2:
                    raise RuntimeError("cnt2 mismatch")
                key = f"{nbr[0]},{nbr[1]}"
                pair_code[key] = pair_code.get(key, 0) + 1
        out["cnt2_pair_multiplicity_hist"] = {
            str(k): int(v) for k, v in zip(*np.unique(list(pair_code.values()), return_counts=True))
        }
        out["cnt2_num_distinct_pairs"] = int(len(pair_code))
        out["cnt2_max_multiplicity"] = int(max(pair_code.values()))
        print("cnt==2 vertices:", int(q2.size), "distinct pairs:", len(pair_code),
              "multiplicity hist:", out["cnt2_pair_multiplicity_hist"])
    # coordinate permutation automorphisms (full 8! / 2 tested via signature check)
    # We test which coordinate permutations preserve I exactly using marginals/pairs first.
    # Full test over all 40320 permutations is cheap with hash signatures:
    # compute pair marginal matrices; a permutation sigma is a symmetry candidate
    # only if pair marginals agree; then exact test on the point set.
    from itertools import permutations

    P = np.array(pts, dtype=np.int64)
    pairok = {}
    for a in range(D):
        for b in range(D):
            if a == b:
                continue
            mat = np.zeros((7, 7), dtype=np.int64)
            np.add.at(mat, (P[:, a], P[:, b]), 1)
            pairok[(a, b)] = mat
    # point-set hash for exact test
    Icoords_set = set(map(tuple, P.tolist()))
    syms = []
    for perm in permutations(range(D)):
        ok = True
        for a in range(D):
            for b in range(a + 1, D):
                if not np.array_equal(pairok[(a, b)], pairok[(perm[a], perm[b])]):
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        # exact test
        Q = P[:, list(perm)]
        if all(tuple(r) in Icoords_set for r in Q.tolist()):
            syms.append([int(x) for x in perm])
    out["coordinate_permutation_symmetries"] = syms
    out["num_coord_perm_symmetries"] = len(syms)
    print("coordinate permutation symmetries:", len(syms), syms[:10])

    # single-axis scaling automorphisms: multiply coordinate c by unit u mod 7
    units = [1, 2, 3, 4, 5, 6]
    scale_syms = []
    for c in range(D):
        for u in units:
            if u == 1:
                continue
            Q = P.copy()
            Q[:, c] = (Q[:, c] * u) % 7
            if all(tuple(r) in Icoords_set for r in Q.tolist()):
                scale_syms.append([c, int(u)])
    out["single_axis_scaling_symmetries"] = scale_syms
    print("single-axis scaling symmetries:", scale_syms)

    # translation symmetries: test all nonzero vectors of weight <= 2
    # vectorized: for each v build Q = P+v mod 7, check membership via sorted hash? use
    # encoded index lookup.
    Iflat = idx
    search = np.zeros(N, dtype=bool)
    search[Iflat] = True
    trans_syms = []
    cand = []
    for c in range(D):
        for a in range(1, 7):
            v = [0] * D
            v[c] = a
            cand.append(v)
    for c1 in range(D):
        for c2 in range(c1 + 1, D):
            for a in range(1, 7):
                for b in range(1, 7):
                    v = [0] * D
                    v[c1] = a
                    v[c2] = b
                    cand.append(v)
    for v in cand:
        Q = (P + np.array(v)) % 7
        qi = C.encode_points(Q, D)
        if search[qi].all():
            trans_syms.append(v)
    out["translation_symmetries_weight_le_2"] = trans_syms
    print("translation symmetries weight<=2:", len(trans_syms), trans_syms[:20])

    # two-slice release pool sizes for several slice coordinates.
    # Free slices (c,v),(c,v+1): slice v is constrained only by fixed slice
    # c=v-1; slice v+1 only by fixed slice c=v+2. Each fixed 7-D slice pattern
    # is dilated by {0,+-1}^7 to get the forbidden pool.
    two = {}
    for c in [0, 1, 3, 5]:
        sizes = []
        for v in range(7):
            parr = np.moveaxis(I2, c, 0)  # slice axis first, remaining 7 coords
            def allowed_for(fixed_v):
                Fv = parr[fixed_v]
                forb = C.dilate(Fv)
                return int((~forb).sum())
            a_v = allowed_for((v - 1) % 7)
            a_vp1 = allowed_for((v + 2) % 7)
            sizes.append({
                "v": v,
                "current": [int(parr[v].sum()), int(parr[(v + 1) % 7].sum())],
                "allowed": [a_v, a_vp1],
            })
        two[str(c)] = sizes
        print("two-slice coord", c, "sizes", [(s["current"], s["allowed"]) for s in sizes])
    out["two_slice_release"] = two

    with open(os.path.join(HERE, "output_structure.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
