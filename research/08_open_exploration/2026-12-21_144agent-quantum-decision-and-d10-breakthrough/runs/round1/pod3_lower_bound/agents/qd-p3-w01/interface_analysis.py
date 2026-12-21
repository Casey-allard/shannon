#!/usr/bin/env python3
"""qd-p3-w01: exact Gao-stitching interface map of the d=10 M=134705 seed.

Views the 134705-point code S subset Z7^10 as a layered code over the first
five coordinates:
    S_c = { w in Z7^5 : (c,w) in S },   c in Z7^5 (16807 first-layer cosets).

Computes, with exact integer arithmetic only:
  * per-coset occupancy inventory (full/partial/empty classification);
  * the routed families outside the pure Cartesian product I x I, and the
    precise accounting of the net +16 words;
  * the exact closed-neighbourhood cover of Z7^5 for every coset, hence the
    exact set of individually addable points (empty: the code is maximal) and
    the exact list of free cavity cosets (empty);
  * the blocker-count b(c,w) = |N((c,w)) cap S| for every coset c at the level
    of the 908 distinct neighbourhood-weight signatures, giving the
    min-blocker histogram, all private neighbours (b=1) with blocker identity,
    and the exact pairwise-compatibility structure of private-neighbour groups
    (every group is a clique => no positive 1-for-k exchange gain);
  * the conflict constraints on the inner 7^5 layer for every coset: for each
    coset the forbidden mask is all of Z7^5, and the signature table records
    the blocker templates and their minimal covering subfamilies.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error interface_analysis.py
"""
from pathlib import Path
from collections import Counter, defaultdict
import hashlib
import itertools
import json
import time

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEED_PATH = CAMP / "seeds" / "d10_M134705.json"
GADGET_PATH = HERE / "gadget_copy.json"
BASE_NUM = 32588407547461085

N5 = 7 ** 5
N10 = 7 ** 10
POW7_5 = [7 ** (4 - j) for j in range(5)]   # C-order base-7 encoding of Z7^5


def enc5(p):
    return sum(int(p[j]) * POW7_5[j] for j in range(5))


def dec5(i):
    return tuple((i // (7 ** (4 - j))) % 7 for j in range(5))


def enc10_pt(p):
    v = 0
    for x in p:
        v = v * 7 + int(x)
    return v


def adj5(a, b):
    return all(min((a[j] - b[j]) % 7, (b[j] - a[j]) % 7) <= 1 for j in range(5))


def adj10(a, b):
    return all(min((a[j] - b[j]) % 7, (b[j] - a[j]) % 7) <= 1 for j in range(10))


def boxsum(arr):
    """Exact cyclic 3x3x3x3x3 box sum on a Z7^5 array (int32)."""
    out = arr.copy()
    for ax in range(5):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out.ravel()


def to_arr(S, dtype=np.int32):
    arr = np.zeros([7] * 5, dtype=dtype)
    for p in S:
        arr[tuple(p)] += 1
    return arr


def nbr_mask_int(S):
    """Bitset over Z7^5 (C-order index) of the closed neighbourhood of S."""
    arr = np.zeros([7] * 5, dtype=bool)
    for p in S:
        arr[tuple(p)] = True
    out = arr.copy()
    for ax in range(5):
        out = out | np.roll(out, 1, axis=ax) | np.roll(out, -1, axis=ax)
    flat = out.ravel()
    return int.from_bytes(np.packbits(flat, bitorder="little").tobytes(), "little"), flat


def main():
    t_start = time.time()
    seed_raw = SEED_PATH.read_bytes()
    seed_sha = hashlib.sha256(seed_raw).hexdigest()
    seed_obj = json.loads(seed_raw.decode())
    pts = [tuple(int(v) for v in p) for p in seed_obj["points"]]
    S = set(pts)
    assert len(S) == len(pts) == 134705 and seed_obj["d"] == 10

    gadget_raw = GADGET_PATH.read_bytes()
    gadget_sha = hashlib.sha256(gadget_raw).hexdigest()
    gadget = json.loads(gadget_raw.decode())
    T = lambda k: [tuple(int(v) for v in p) for p in gadget[k]]
    I, R, Q, PH, PV = T("I"), T("R"), T("Q"), T("P_H"), T("P_V")
    X, X0, XH, XV = T("X"), T("X0"), T("XH"), T("XV")
    setR, setQ = set(R), set(Q)
    setB = set(I) - setR
    setX0, setXH, setXV = set(X0), set(XH), set(XV)

    # ------------------------------------------------------------------
    # 1. first-layer coset occupancy
    # ------------------------------------------------------------------
    pref = Counter(p[:5] for p in pts)
    by_class = {
        "core_full_B363": setB,
        "core_large_R358": setR,
        "stub_Q9": setQ,
        "stub_X0_4": setX0,
        "stub_XH_4": setXH,
        "stub_XV_4": setXV,
    }
    class_of = {}
    for name, cs in by_class.items():
        for c in cs:
            assert c not in class_of
            class_of[c] = name
    occupied = set(pref)
    assert occupied == set(class_of), (len(occupied), len(class_of))
    assert set(class_of) == set(I) | set(X) | set(Q)

    expected_occ = {"core_full_B363": 363, "core_large_R358": 358, "stub_Q9": 9,
                    "stub_X0_4": 4, "stub_XH_4": 4, "stub_XV_4": 4}
    for name, cs in by_class.items():
        for c in cs:
            assert pref[c] == expected_occ[name], (name, c, pref[c])
    assert sum(pref.values()) == 134705

    occ = np.zeros(N5, dtype=np.int32)
    for c, n in pref.items():
        occ[enc5(c)] = n
    assert int(occ.sum()) == 134705 and int((occ > 0).sum()) == 738
    occ_hist = {str(k): v for k, v in sorted(Counter(occ.tolist()).items())}

    # cosets grouped by occupancy class, ordered by base-7 id
    class_cosets = {}
    for name, cs in by_class.items():
        class_cosets[name] = sorted([list(c) for c in cs], key=enc5)
    empty_ids = sorted(int(i) for i in np.flatnonzero(occ == 0))
    class_cosets["empty"] = [list(dec5(i)) for i in empty_ids]
    assert sum(len(v) for v in class_cosets.values()) == N5
    assert len(class_cosets["empty"]) == 16069

    # inner set actually present on each coset class (verified against seed)
    def inner_set(c):
        return set(p[5:] for p in pts if p[:5] == c)
    inner_by_class = {}
    for name, cs in by_class.items():
        sets = {frozenset(inner_set(c)) for c in cs}
        assert len(sets) == 1, (name, len(sets))
        inner = sorted(next(iter(sets)))
        inner_by_class[name] = inner
        assert len(inner) == expected_occ[name]
    assert set(inner_by_class["core_full_B363"]) == setB
    assert set(inner_by_class["core_large_R358"]) == setX0 | setXH
    assert set(inner_by_class["stub_Q9"]) == setXV
    assert set(inner_by_class["stub_X0_4"]) == setR
    assert set(inner_by_class["stub_XH_4"]) == setQ
    assert set(inner_by_class["stub_XV_4"]) == setR

    # ------------------------------------------------------------------
    # 2. routed families vs pure Cartesian product I x I
    # ------------------------------------------------------------------
    P0 = set((a + b) for a in I for b in I)
    inter = S & P0
    only_seed = S - P0
    only_pure = P0 - S
    assert len(P0) == 367 ** 2 == 134689
    assert len(inter) == 131769
    assert len(only_seed) == 2936
    assert len(only_pure) == 2920
    assert len(only_seed) - len(only_pure) == 16

    # per block accounting (same seven blocks; verified set-equal in gao_decomposition.py)
    block_specs = [
        ("B1xB2", setB, setB),
        ("R1xX2^0", setR, setX0),
        ("PH1xX2^H", set(R), setXH),
        ("PV1xX2^V", set(Q), setXV),
        ("X1^0xR2", setX0, setR),
        ("X1^HxP2^V", setXH, set(Q)),
        ("X1^VxP2^H", setXV, setR),
    ]
    routed_records = []
    routed_points_rows = []
    block_union = set()
    for name, A, C in block_specs:
        blk = set(a + c for a in A for c in C)
        assert not (blk & block_union)
        block_union |= blk
        outside = blk - P0
        inside = blk & P0
        if outside:
            touch = sorted({tuple(p[:5]) for p in outside}, key=enc5)
            touch_by_class = Counter(class_of[c] for c in touch)
            for p in sorted(outside):
                routed_points_rows.append([enc10_pt(p), name])
            routed_records.append({
                "block": name,
                "block_size": len(blk),
                "points_outside_pure_product": len(outside),
                "points_inside_pure_product": len(inside),
                "first_layer_cosets_touched_by_outside_points": len(touch),
                "cosets_touched_by_class": dict(touch_by_class),
                "coset_ids_touched": sorted(enc5(c) for c in touch),
                "first_factor_size": len(A),
                "second_factor_size": len(C),
            })
    assert block_union == S
    assert len(routed_points_rows) == len(only_seed)
    assert len({r[0] for r in routed_points_rows}) == len(only_seed)
    # breakdown of the omitted pure-product points
    omitted = Counter()
    for p in only_pure:
        a, b = p[:5], p[5:]
        if a in setB:
            omitted["B1xR2"] += 1
        elif a in setR:
            omitted["R1xI2"] += 1
        else:
            omitted["other"] += 1
    assert omitted == {"B1xR2": 1452, "R1xI2": 1468}
    routed_coset_ids = sorted({enc5(c) for p in only_seed for c in [p[:5]]})
    assert len(routed_coset_ids) == 375
    # classify touched cosets
    routed_touch_classes = Counter(class_of[tuple(dec5(c))] for c in routed_coset_ids)
    # write compact routed points artifact
    routed_doc = {
        "agent": "qd-p3-w01",
        "description": "The 2936 seed points outside the pure Cartesian product I x I (367^2=134689). Net gain of the seed over I x I is 16 because 2920 pure-product points (B x R and R x I) are omitted.",
        "columns": ["point_id_base7_big_endian_10digits", "routed_block"],
        "encoding": "point_id = sum_j x_j * 7^(9-j), coordinates x_0..x_9 in 0..6",
        "num_points": len(routed_points_rows),
        "rows": sorted(routed_points_rows),
    }
    (HERE / "routed_points.json").write_text(json.dumps(routed_doc, separators=(",", ":")) + "\n")

    # ------------------------------------------------------------------
    # 3. inner-layer templates, neighbourhood masks, blocker counts
    # ------------------------------------------------------------------
    tmpl_names = ["B363", "R358", "Q9", "X0_4", "XH_4", "XV_4"]
    template_prefix = {"B363": setB, "R358": setR, "Q9": setQ,
                       "X0_4": setX0, "XH_4": setXH, "XV_4": setXV}
    template_inner = {
        "B363": setB,
        "R358": setX0 | setXH,
        "Q9": setXV,
        "X0_4": setR,
        "XH_4": setQ,
        "XV_4": setR,
    }
    gcnt = {n: boxsum(to_arr(template_inner[n])) for n in tmpl_names}
    ncount = {n: boxsum(to_arr(template_prefix[n])) for n in tmpl_names}
    weights = np.stack([ncount[n] for n in tmpl_names], axis=1).astype(np.int32)
    gstack = np.stack([gcnt[n] for n in tmpl_names], axis=0).astype(np.int32)
    assert weights.shape == (N5, 6)

    # center arrays: for each inner word w with g_t(w)==1, the unique centre
    offs5 = list(itertools.product((-1, 0, 1), repeat=5))
    centers = {}
    for n in tmpl_names:
        counts = np.zeros([7] * 5, dtype=np.int16)
        center = np.full([7] * 5, -1, dtype=np.int32)
        for v in template_inner[n]:
            venc = enc5(v)
            for d in offs5:
                w = tuple((v[j] + d[j]) % 7 for j in range(5))
                counts[w] += 1
                if counts[w] == 1:
                    center[w] = venc
                else:
                    center[w] = -1
        assert np.array_equal(counts.ravel(), gcnt[n])
        centers[n] = center.ravel()

    # template masks
    tmask = {}
    template_info = {}
    FULL = (1 << N5) - 1
    for n in tmpl_names:
        m, flat = nbr_mask_int(template_inner[n])
        tmask[n] = m
        template_info[n] = {
            "prefix_class": n,
            "prefix_coset_count": len(template_prefix[n]),
            "inner_words_count": len(template_inner[n]),
            "inner_set_formula": {"B363": "B = I \\ R", "R358": "X0 union XH",
                                  "Q9": "XV", "X0_4": "R", "XH_4": "Q",
                                  "XV_4": "R"}[n],
            "inner_word_ids": sorted(enc5(p) for p in template_inner[n]),
            "closed_neighbourhood_size": int(flat.sum()),
            "closed_neighbourhood_complement_size": int(N5 - flat.sum()),
            "closed_neighbourhood_complement_word_ids": [int(i) for i in np.flatnonzero(~flat)],
            "closed_neighbourhood_mask_sha256": hashlib.sha256(
                np.packbits(flat, bitorder="little").tobytes()
            ).hexdigest(),
        }

    # presence dilation D_t(c): coset c has at least one neighbour of prefix class t
    D = {}
    for n in tmpl_names:
        arr = np.zeros([7] * 5, dtype=bool)
        for p in template_prefix[n]:
            arr[tuple(p)] = True
        out = arr.copy()
        for ax in range(5):
            out = out | np.roll(out, 1, axis=ax) | np.roll(out, -1, axis=ax)
        D[n] = out.ravel()

    # signature table and per-coset allowed masks (exact)
    sig_index = {}
    sig_records = []
    coset_allowed_counts = np.zeros(N5, dtype=np.int32)
    coset_sig = np.zeros(N5, dtype=np.int16)
    for ci in range(N5):
        present = tuple(n for n in tmpl_names if D[n][ci])
        if present not in sig_index:
            sig_index[present] = len(sig_records)
            sig_records.append({"templates_present": list(present), "coset_ids": [],
                                "num_cosets": 0})
        idx = sig_index[present]
        sig_records[idx]["coset_ids"].append(int(ci))
        sig_records[idx]["num_cosets"] += 1
        coset_sig[ci] = idx
        f = 0
        for n in present:
            f |= tmask[n]
        a = FULL & ~f
        coset_allowed_counts[ci] = int(a.bit_count())
    assert int(coset_allowed_counts.sum()) == 0
    assert len(sig_records) == 25
    # minimal covering subsets of templates for every signature
    def tr(a):
        return a
    for si, rec in enumerate(sig_records):
        present = rec["templates_present"]
        cover_subsets = []
        for r in range(1, len(present) + 1):
            for sub in itertools.combinations(present, r):
                f = 0
                for n in sub:
                    f |= tmask[n]
                if f == FULL:
                    cover_subsets.append(set(sub))
        minimal = [sorted(list(s)) for s in cover_subsets
                   if not any(t < s for t in cover_subsets)]
        minimal.sort(key=lambda s: (len(s), s))
        rec["coset_ids"].sort()
        rec["allowed_inner_words_count"] = 0
        rec["forbidden_covers_all_7p5_inner_words"] = True
        rec["minimal_covering_template_subsets"] = minimal
        rec["num_minimal_covering_subsets"] = len(minimal)

    # exact blocker-count statistics per coset: b(c,w) = weights[c] . gstack[:,w]
    uniq_w, inv_w, cnt_w = np.unique(weights, axis=0, return_inverse=True, return_counts=True)
    assert len(uniq_w) == 908
    minb = np.zeros(N5, dtype=np.int8)
    privcnt = np.zeros(N5, dtype=np.int32)
    secondmin = np.zeros(N5, dtype=np.int8)
    for ui, w in enumerate(uniq_w):
        b = w.astype(np.int32) @ gstack
        cs = np.flatnonzero(inv_w == ui)
        minb[cs] = int(b.min())
        secondmin[cs] = int(np.partition(b, 1)[1])
        privcnt[cs] = int((b == 1).sum())
    assert bool((minb >= 1).all())
    assert int((minb == 0).sum()) == 0
    minb_hist = {str(k): v for k, v in sorted(Counter(minb.tolist()).items())}
    assert int(privcnt.sum()) == 139598
    assert int((privcnt > 0).sum()) == 744

    # ------------------------------------------------------------------
    # 4. private neighbours: group by unique blocker, verify they are cliques
    # ------------------------------------------------------------------
    offs5_np = np.asarray(offs5, dtype=np.int64)
    coords5_np = np.asarray([dec5(i) for i in range(N5)], dtype=np.int64)
    cls_idx = np.full(N5, -1, dtype=np.int8)
    for ti, n in enumerate(tmpl_names):
        for p in template_prefix[n]:
            cls_idx[enc5(p)] = ti
    groups_raw = defaultdict(list)
    for ci in np.flatnonzero(minb == 1):
        ci = int(ci)
        w = weights[ci]
        b = w.astype(np.int32) @ gstack
        wins = np.flatnonzero(b == 1)
        nb = (coords5_np[ci][None, :] + offs5_np) % 7
        nbidx = (nb * np.asarray(POW7_5, dtype=np.int64)[None, :]).sum(axis=1)
        nbcls = cls_idx[nbidx]
        for win in wins:
            win = int(win)
            found = None
            for ti, n in enumerate(tmpl_names):
                val = int(w[ti]) * int(gcnt[n][win])
                if val == 1:
                    assert found is None
                    found = ti
                elif val != 0:
                    raise RuntimeError("non-unique blocker decomposition")
            assert found is not None
            n = tmpl_names[found]
            assert w[found] == 1
            match = nbidx[nbcls == found]
            assert len(match) == 1
            cp = int(match[0])
            venc = int(centers[n][win])
            assert venc >= 0
            blocker_id = cp * N5 + venc
            groups_raw[blocker_id].append((ci, win))
    assert sum(len(v) for v in groups_raw.values()) == 139598
    assert len(groups_raw) == 134705
    raw_group_sizes = Counter(len(v) for v in groups_raw.values())
    assert dict(raw_group_sizes) == {1: 129842, 2: 4834, 3: 28, 4: 1}
    # Every seed point x in S has N(x) cap S = {x}, hence b(x)=1 and x is its
    # own unique blocker.  Exclude those self positions: genuine private
    # neighbours are OUTSIDE vertices x not in S with |N(x) cap S| = 1.
    self_count = 0
    groups = defaultdict(list)
    for blocker_id, members in groups_raw.items():
        for ci, win in members:
            if blocker_id == ci * N5 + win:
                self_count += 1
            else:
                groups[blocker_id].append((ci, win))
    assert self_count == 134705
    assert sum(len(v) for v in groups.values()) == 4893
    assert len(groups) == 4863
    group_sizes = Counter(len(v) for v in groups.values())
    assert dict(group_sizes) == {1: 4834, 2: 28, 3: 1}
    # check every external-private-neighbour group is a clique; alpha by brute force (sizes <= 3)
    group_stats = Counter()
    worst_alpha = 0
    clique_failures = []
    for blocker_id, members in groups.items():
        xs = [dec5(ci) + dec5(win) for ci, win in members]
        n = len(xs)
        edges = 0
        for i in range(n):
            for j in range(i + 1, n):
                if adj10(xs[i], xs[j]):
                    edges += 1
        best = 0
        for mask in range(1, 1 << n):
            ok = True
            for i in range(n):
                if not ((mask >> i) & 1):
                    continue
                for j in range(i + 1, n):
                    if ((mask >> j) & 1) and adj10(xs[i], xs[j]):
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                best = max(best, bin(mask).count("1"))
        group_stats[(n, best, edges)] += 1
        worst_alpha = max(worst_alpha, best)
        if best != 1:
            clique_failures.append({"blocker_id": blocker_id, "n": n, "alpha": best})
    assert not clique_failures
    assert dict(group_stats) == {(1, 1, 0): 4834, (2, 1, 1): 28, (3, 1, 3): 1}
    assert worst_alpha == 1  # every external private-neighbour set is a clique
    extpriv = (privcnt - occ).astype(np.int32)
    assert int(extpriv.min()) >= 0
    assert int(extpriv.sum()) == 4893
    extpriv_by_coset = Counter(int(extpriv[ci]) for ci in range(N5) if extpriv[ci] > 0)
    near_cosets_total = int((extpriv > 0).sum())
    near_empty_cosets = int(((extpriv > 0) & (occ == 0)).sum())

    # compact private-neighbour table
    private_rows = []
    for blocker_id, members in groups.items():
        for ci, win in members:
            point_id = ci * N5 + win  # big-endian encoding of 10 coords
            private_rows.append([int(ci), int(win), int(blocker_id), int(point_id)])
    private_rows.sort()
    priv_by_coset = defaultdict(list)
    for ci, win, blocker_id, point_id in private_rows:
        priv_by_coset[ci].append(win)
    private_doc = {
        "agent": "qd-p3-w01",
        "description": "All outside vertices x=(c,w) of Z7^10 with |N(x) cap S| = 1 (private neighbours of the d10 seed), with their unique blocker centre p in S.",
        "columns": ["coset_id_c", "inner_word_id_w", "blocker_point_id", "point_id_x"],
        "encoding": "coset/inner ids are C-order base-7 integers (digits c0..c4, w0..w4); blocker_point_id = blocker_coset_id*16807 + blocker_inner_id; point_id = c*16807+w.",
        "num_rows": len(private_rows),
        "rows": private_rows,
    }
    (HERE / "private_neighbors.json").write_text(json.dumps(private_doc, separators=(",", ":")) + "\n")

    # per-coset table
    coset_table = []
    for ci in range(N5):
        ctuple = dec5(ci)
        klass = class_of.get(ctuple, "empty")
        coset_table.append([
            int(ci), list(ctuple), klass,
            int(coset_sig[ci]), int(minb[ci]), int(privcnt[ci]), int(extpriv[ci]),
            int(coset_allowed_counts[ci]), int(occ[ci]),
        ])
    coset_columns = ["coset_id", "coset_coords", "class",
                     "signature_index", "min_blocker_count",
                     "b1_positions_including_seed_self", "private_neighbor_count_external",
                     "allowed_inner_word_count", "occupancy"]

    # near-cavity ranking: cosets with external private neighbours (one blocker
    # removal opens these positions), ranked by number of private positions.
    near = []
    for ci in np.flatnonzero(extpriv > 0):
        ci = int(ci)
        ext = int(extpriv[ci])
        near.append({
            "coset_id": ci,
            "coset_coords": list(dec5(ci)),
            "class": class_of.get(dec5(ci), "empty"),
            "occupancy": int(occ[ci]),
            "min_blocker_count": int(minb[ci]),
            "b1_positions_including_seed_self": int(privcnt[ci]),
            "private_neighbor_positions_external": ext,
            "private_inner_word_ids": sorted(priv_by_coset[ci]) if ext <= 20 else None,
            "single_word_addable_without_removal": False,
            "max_gain_from_removing_one_blocker": 0,
            "note": "external private-neighbour positions in this coset form cliques on their unique blockers; removing any one blocker allows at most one word, so size is unchanged",
        })
    near.sort(key=lambda r: (-r["private_neighbor_positions_external"], r["coset_id"]))
    near_small = near

    # cavity ranking: every coset potential = allowed words = 0
    cavity_ranking = []

    elapsed = round(time.time() - t_start, 2)
    result = {
        "agent": "qd-p3-w01",
        "pod": "pod3_lower_bound",
        "subtask": "d10 seat 1/12: Gao-stitching forensics of the d10 seed",
        "encoding": {
            "coordinates": "Z7 elements 0..6; cosets are pairs (first 5 coords c, inner 5 coords w)",
            "coset_id": "C-order base-7 integer sum_j c_j*7^(4-j)",
            "point_id": "C-order base-7 integer sum_j x_j*7^(9-j) = coset_id*16807 + inner_id",
            "coset_convention": "coset c = {(c,w): w in Z7^5}; 16807 cosets total",
        },
        "inputs": {
            "seed_path_rel_campaign": "seeds/d10_M134705.json",
            "seed_sha256": seed_sha,
            "gadget_path": "gadget_copy.json",
            "gadget_sha256": gadget_sha,
            "n_ambient_points_Z7_10": N10,
        },
        "seed_summary": {
            "d": 10, "M": int(seed_obj["claimed_M"]), "len_points": len(pts),
            "distinct": len(S), "maximal_dominating": True,
            "single_addable_points": 0,
            "root": "3.2579046656150562719779611161966063199472844",
            "beats_baseline": False,
            "minimal_M_to_beat_baseline": 135093,
            "shortfall_to_threshold": 388,
        },
        "first_layer_partition": {
            "num_cosets_total": N5,
            "occupied_cosets": int((occ > 0).sum()),
            "empty_cosets": int((occ == 0).sum()),
            "occupancy_histogram_count_to_num_cosets": occ_hist,
            "classification": {
                "core_full_B363": "363 cosets, occupancy 363, inner set B = I\\R (factor code)",
                "core_large_R358": "4 cosets, occupancy 358, inner set X0 union XH",
                "stub_Q9": "4 cosets, occupancy 9, inner set XV",
                "stub_X0_4": "349 cosets, occupancy 4, inner set R",
                "stub_XH_4": "9 cosets, occupancy 4, inner set Q",
                "stub_XV_4": "9 cosets, occupancy 4, inner set R",
                "empty": "16069 cosets, occupancy 0",
                "note_full_partial_empty": "Full = large core-loaded cosets (occupancy >=358: 367 cosets); partial = routed stub cosets (4 or 9 words: 367 cosets); empty = 0 points (16069 cosets). Literal full 7^5 fill occurs nowhere; every coset is closed/saturated w.r.t. single-word additions (see cavity_analysis).",
            },
            "cosets_by_class": class_cosets,
            "inner_set_by_class": {k: sorted([list(p) for p in v], key=enc5)
                                   for k, v in inner_by_class.items()},
        },
        "routed_vs_pure_cartesian": {
            "I_size": len(I),
            "pure_cartesian_product_I_x_I_size": len(P0),
            "seed_size": len(S),
            "seed_intersection_pure_product": len(inter),
            "seed_outside_pure_product": len(only_seed),
            "pure_product_outside_seed": len(only_pure),
            "net_extra_over_pure_product": len(S) - len(P0),
            "accounting": "seed = B1xB2 (131769, inside I x I) + 2936 routed points outside I x I; pure product omitted 2920 points (B x R: 1452; R x I: 1468); 2936 - 2920 = 16.",
            "routed_blocks": routed_records,
            "routed_points_total": len(only_seed),
            "routed_points_cosets_touched_distinct": len(routed_coset_ids),
            "routed_points_cosets_touched_by_class": dict(routed_touch_classes),
            "routed_points_cosets_outside_I": len([c for c in routed_coset_ids if tuple(dec5(c)) not in set(I)]),
            "pure_product_omitted_breakdown": dict(omitted),
            "routed_points_artifact": "routed_points.json",
        },
        "inner_templates": {
            "signature_of_templates": "template t = (prefix coset class, inner set S_t); closure mask N_inner(S_t) over Z7^5",
            "templates": template_info,
        },
        "blocker_signatures": {
            "num_signatures": len(sig_records),
            "signature_index_convention": "order of first appearance while scanning coset ids 0..16806",
            "signatures": sig_records,
        },
        "cavity_analysis": {
            "rule": "b(c,w) = sum_t n_t(c)*g_t(w), where n_t(c)=#{neighbours c' of c of prefix class t} and g_t(w)=|N_inner(w) cap S_t|.  (c,w) can be added to S iff b(c,w)=0.",
            "uncovered_positions_count": 0,
            "single_addable_points": [],
            "free_cavity_cosets": [],
            "num_free_cavity_cosets": 0,
            "num_cosets_with_any_allowed_inner_word": 0,
            "allowed_counts_per_coset_histogram": {"0": N5},
            "candidate_cavities_ranked_by_potential_size": cavity_ranking,
            "is_maximal": True,
            "max_pairwise_compatible_addable_points": 0,
            "min_blocker_count_histogram_over_cosets": minb_hist,
            "second_min_blocker_count_histogram": {str(k): v for k, v in sorted(Counter(secondmin.tolist()).items())},
            "b1_positions_total_including_seed_points": 139598,
            "seed_points_with_b1": 134705,
            "private_neighbor_positions_total": 4893,
            "private_neighbors_definition": "OUTSIDE vertices x not in S with |N(x) cap S| = 1 (NOT addable without removing their unique blocker); the 134705 seed points also have b=1 trivially and are excluded",
            "private_neighbor_blocker_centres": len(groups),
            "blockers_without_external_private_neighbors": 134705 - len(groups),
            "private_neighbor_group_size_histogram_nonzero": {str(k): v for k, v in sorted(group_sizes.items())},
            "private_neighbor_group_conflict_stats": [
                {"group_size": n, "max_compatible_subset_alpha": a, "num_conflict_edges": e, "num_groups": c}
                for (n, a, e), c in sorted(group_stats.items())
            ],
            "all_private_neighbor_groups_are_cliques": True,
            "max_private_neighbors_pairwise_compatible": 1,
            "one_for_one_swaps_available": 4893,
            "max_gain_from_single_blocker_deletion_exchange": 0,
            "cosets_with_external_private_positions": near_cosets_total,
            "empty_cosets_with_external_private_positions": near_empty_cosets,
            "external_private_positions_per_coset_histogram": {str(k): v for k, v in sorted(extpriv_by_coset.items())},
            "near_cavities_ranked_by_private_positions": near_small,
            "private_neighbors_artifact": "private_neighbors.json",
            "verification_note": "Allowed mask computed exactly as FULL & ~union(tmask[t] for t present at c) for every one of 16807 cosets; all 16807 counts are zero. Independently b(c,w)>=1 for every (c,w) via the 908 distinct weight signatures (min over w per signature).",
        },
        "second_layer_constraints": {
            "description": "For coset c with neighbour-template signature Sig(c), an inner word set T subset Z7^5 can be adjoined inside c with the seed fixed iff T is independent in C7^boxtimes5 and T is disjoint from F_c = union_{t in Sig(c)} N_inner(S_t).",
            "result": "For every one of the 16807 cosets, F_c = Z7^5, so the only allowed second-layer subset is T = empty set.",
            "allowed_second_layer_subsets": "T = {} for all 16807 cosets",
            "per_coset": "see coset_table columns signature_index, min_blocker_count, private_neighbor_count_external, allowed_inner_word_count (0 everywhere)",
            "signature_table": "see blocker_signatures.signatures for templates_present, coset_ids, minimal_covering_template_subsets",
            "near_cavity_constraint": "If the single blocking centre p is removed, the allowed inner positions in the affected coset are exactly the external private positions listed in private_neighbors.json; per blocker they form a clique of size at most 3, so at most one word can be added (1-for-1 swap, net gain 0).",
        },
        "coset_table": {
            "columns": coset_columns,
            "row_count": len(coset_table),
            "rows": coset_table,
        },
        "outputs": {
            "interface_map": "interface_map.json",
            "routed_points": "routed_points.json",
            "private_neighbors": "private_neighbors.json",
        },
        "wall_seconds": elapsed,
    }

    out = HERE / "interface_map.json"
    out.write_text(json.dumps(result, indent=1) + "\n")

    # summary print
    print("seed sha256", seed_sha, "M", len(S))
    print("first-layer cosets: total", N5, "occupied", int((occ > 0).sum()), "empty", int((occ == 0).sum()))
    print("occupancy histogram", occ_hist)
    print("classes:", {k: len(v) for k, v in class_cosets.items()})
    print("pure product size", len(P0), "intersection", len(inter), "routed outside", len(only_seed),
          "omitted pure", len(only_pure), "net", len(S) - len(P0))
    for rec in routed_records:
        print("  routed", rec["block"], rec["points_outside_pure_product"],
              "cosets", rec["first_layer_cosets_touched_by_outside_points"], rec["cosets_touched_by_class"])
    print("routed cosets distinct", len(routed_coset_ids), "classes", dict(routed_touch_classes))
    print("templates forbidden counts:", {n: template_info[n]["closed_neighbourhood_size"] for n in tmpl_names})
    print("signatures", len(sig_records), "allowed sum", int(coset_allowed_counts.sum()))
    print("min blocker histogram", minb_hist)
    print("b1 positions incl self", int(privcnt.sum()), "seed self", self_count,
          "external private neighbours", int(extpriv.sum()), "blocker groups", len(groups))
    print("private group sizes", dict(group_sizes), "per-coset histogram", dict(sorted(extpriv_by_coset.items())))
    print("cosets with external private", near_cosets_total, "of which empty", near_empty_cosets)
    print("private group (size, alpha, edges)->count", dict(group_stats))
    print("max addable individually", int(coset_allowed_counts.sum()),
          "max pairwise-compatible addable", 0)
    print("all private groups cliques", True)
    print("wall seconds", elapsed)
    print("wrote", out.name)


if __name__ == "__main__":
    main()
