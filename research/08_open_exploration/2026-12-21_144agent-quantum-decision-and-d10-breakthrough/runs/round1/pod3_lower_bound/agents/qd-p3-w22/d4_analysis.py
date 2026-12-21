#!/usr/bin/env python3
"""Structural analysis of the d=4 M=108 seed code in Z7^4.

Outputs d4_structure.json with: exact verification, blocker histogram,
private pairs, translation/automorphism stabilizers and orbit counts,
pairwise separation profile, projection/fiber statistics, translate overlap
and conflict statistics, and a Gao gadget scan over all partial choices and
orientations of the six private pairs with all translates of I as auxiliary X.

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d4_analysis.py
"""
from __future__ import annotations

import itertools
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np

import z7lib

AGENT_DIR = Path(__file__).resolve().parent
D = 4
OFFS = z7lib.offsets(D)


def Nset(points):
    out = set()
    for p in points:
        for e in OFFS:
            out.add(tuple((p[i] + int(e[i])) % 7 for i in range(D)))
    return out


def linear_map(p, perm, signs):
    return tuple((signs[j] * p[perm[j]]) % 7 for j in range(D))


def main():
    I = z7lib.load_points(AGENT_DIR / "d4_M108_seed.txt", 4)
    S = set(I)
    assert len(I) == len(S) == 108
    t0 = time.time()
    ok_direct, bad = z7lib.independent_direct(I)
    assert ok_direct, bad
    pairs, cnt, occ = z7lib.private_pairs(I, D)
    hist = {int(k): int(np.sum(cnt == k)) for k in range(0, 27)}
    hist = {k: v for k, v in hist.items() if v}
    outside_hist = {int(k): int(np.sum((cnt == k) & (occ == 0))) for k in range(0, 20)}
    outside_hist = {k: v for k, v in outside_hist.items() if v}

    # ---------------- translations ----------------
    trans_stab = []
    for t in itertools.product(range(7), repeat=D):
        if set(z7lib.translate(I, t, D)) == S:
            trans_stab.append(list(t))
    distinct_translates = 7 ** D // len(trans_stab)

    # vectorised translate tables: ts_all[i] = i-th translate vector; Tidx[i, j]
    # is the flat C-order index of (I[j] + ts_all[i]) in the (7,)*4 grid.
    ts_all = list(itertools.product(range(7), repeat=D))
    I_arr = np.array(I, dtype=np.int64)
    t_arr = np.array(ts_all, dtype=np.int64)
    shifted = (t_arr[:, None, :] + I_arr[None, :, :]) % 7  # (2401,108,4)
    Tidx = np.ravel_multi_index(tuple(shifted[..., k] for k in range(D)), (7,) * D)
    occ_flat = occ.reshape(-1)
    cnt_flat = cnt.reshape(-1).astype(np.int64)

    # overlap histogram of all translates: |I cap (I+t)|
    overlaps = occ_flat[Tidx].sum(axis=1)
    overlap_hist = Counter(int(x) for x in overlaps)

    # conflict count between I and I+t: K(t)=sum_{a in I} c_I(a+t)
    Kvals = cnt_flat[Tidx].sum(axis=1)
    Khist = Counter(int(x) for x in Kvals)
    k_nonid = [int(Kvals[i]) for i, t in enumerate(ts_all) if any(t)]
    min_conflict_nonid = min(k_nonid)
    num_zero_conflict_nonid = sum(1 for v in k_nonid if v == 0)

    # ---------------- affine automorphism stabilizer ----------------
    all_perms = list(itertools.permutations(range(D)))
    all_signs = list(itertools.product((1, 6), repeat=D))
    assert len(all_perms) * len(all_signs) == 384
    normI = {tuple((p[i] - I[0][i]) % 7 for i in range(D)) for p in I}
    stab_affine = []
    stab_linear = []
    for perm in all_perms:
        for signs in all_signs:
            gI = [linear_map(p, perm, signs) for p in I]
            gI0 = gI[0]
            if {tuple((q[i] - gI0[i]) % 7 for i in range(D)) for q in gI} == normI:
                t = tuple((gI0[i] - I[0][i]) % 7 for i in range(D))
                stab_affine.append({"perm": list(perm), "signs": list(signs), "t": list(t)})
                if all(x == 0 for x in t):
                    stab_linear.append({"perm": list(perm), "signs": list(signs)})
    aut_order = (14 ** D) * 24
    stab_size = len(stab_affine)
    assert aut_order % stab_size == 0
    distinct_aut_images = aut_order // stab_size

    # ---------------- pairwise separation profile ----------------
    sep_hist = Counter()
    coord_diff_hist = [Counter() for _ in range(D)]
    min_sep_coords = D
    max_sep_coords = 0
    for i in range(len(I)):
        for j in range(i + 1, len(I)):
            a, b = I[i], I[j]
            seps = 0
            for k in range(D):
                dx = abs(a[k] - b[k]) % 7
                dx = min(dx, 7 - dx)
                coord_diff_hist[k][dx] += 1
                if dx >= 2:
                    seps += 1
            sep_hist[seps] += 1
            min_sep_coords = min(min_sep_coords, seps)
            max_sep_coords = max(max_sep_coords, seps)

    # ---------------- projections and fibers ----------------
    projections = {}
    for k in range(1, D + 1):
        for comb in itertools.combinations(range(D), k):
            proj = {tuple(p[i] for i in comb) for p in I}
            projections["".join(map(str, comb))] = len(proj)
    fiber_stats = {}
    for k in (1, 2, 3):
        for comb in itertools.combinations(range(D), k):
            fib = Counter(tuple(p[i] for i in comb) for p in I)
            # aggregate fiber size histogram over all projection cells
            size_hist = Counter(fib.values())
            fiber_stats["".join(map(str, comb))] = {
                "occupied_cells": len(fib),
                "size_histogram": {str(s): n for s, n in sorted(size_hist.items())},
            }

    # ---------------- Gao gadget scan over translations X=I+t ----------------
    pairs_R = [r for r, q in pairs]
    pairs_Q = [q for r, q in pairs]
    assert len(pairs) == 6
    # For a point set P, closed neighborhood as a set (membership test).
    R_pts = []
    for r, q in pairs:
        assert r in S and q not in S
        R_pts.append(r)
    # Verify private: N(q) cap S = {r}
    for r, q in pairs:
        assert z7lib.confusable(r, q)

    def is_indep_small(ps):
        ps = list(ps)
        for i in range(len(ps)):
            for j in range(i + 1, len(ps)):
                if z7lib.confusable(ps[i], ps[j]):
                    return False
        return True

    valid_states = []
    states = list(itertools.product((0, 1, 2), repeat=6))
    for state in states:
        sel = [i for i in range(6) if state[i] > 0]
        if not sel:
            continue
        PH = [R_pts[i] if state[i] == 1 else pairs_Q[i] for i in sel]
        PV = [pairs_Q[i] if state[i] == 1 else R_pts[i] for i in sel]
        if is_indep_small(PH) and is_indep_small(PV):
            valid_states.append((state, sel, PH, PV))
    t_counts = Counter(len(sel) for _, sel, _, _ in valid_states)

    # Precompute box indicators of I (already cnt); for each t, X=I+t.
    # membership in N(PH): check each x in X against PH directly (small).
    def profile_for_X(X, PH, PV):
        NPH = Nset(PH)
        NPV = Nset(PV)
        Z = NPH & NPV
        Xp = [x for x in X if x not in Z]
        o = sum(1 for x in Xp if x not in NPH and x not in NPV)
        h = sum(1 for x in Xp if x in NPH)
        v = sum(1 for x in Xp if x in NPV)
        assert o + h + v == len(Xp)
        assert len(set(Xp)) == len(Xp)
        return (len(Xp), o, h, v)

    # Vectorised scan of X = I + t over all 2401 translates for every valid state.
    gadget_scan = []
    best_by_t = {}
    best_profile_overall = None
    scan_t0 = time.time()
    flat_dims = (7,) * D
    for (state, sel, PH, PV) in valid_states:
        tt = len(sel)
        NPHf = np.zeros(7 ** D, dtype=bool)
        NPVf = np.zeros(7 ** D, dtype=bool)
        for p in PH:
            for e in OFFS:
                q = tuple((p[i] + int(e[i])) % 7 for i in range(D))
                NPHf[np.ravel_multi_index(q, flat_dims)] = True
        for p in PV:
            for e in OFFS:
                q = tuple((p[i] + int(e[i])) % 7 for i in range(D))
                NPVf[np.ravel_multi_index(q, flat_dims)] = True
        Zf = NPHf & NPVf
        z = Zf[Tidx]
        xp = ~z
        s = xp.sum(axis=1).astype(np.int64)
        h = (NPHf[Tidx] & xp).sum(axis=1).astype(np.int64)
        v = (NPVf[Tidx] & xp).sum(axis=1).astype(np.int64)
        o = s - h - v
        keys = list(zip(s.tolist(), o.tolist(), np.minimum(h, v).tolist(), np.maximum(h, v).tolist()))
        bi = max(range(len(keys)), key=lambda i: keys[i])
        prof = (108, tt, int(s[bi]), int(o[bi]), int(h[bi]), int(v[bi]))
        rec = {"state": list(state), "selected": sel, "t": tt, "best_profile": list(prof),
               "best_translate": list(ts_all[bi])}
        gadget_scan.append(rec)
        if tt not in best_by_t or tuple(prof) > tuple(best_by_t[tt]["best_profile"]):
            best_by_t[tt] = rec
        if best_profile_overall is None or tuple(prof) > tuple(best_profile_overall):
            best_profile_overall = tuple(prof)
    print("valid states", len(valid_states), "t_counts", dict(t_counts),
          "scan seconds", round(time.time() - scan_t0, 2), flush=True)

    # For each t count how many valid states achieve full s=108 with some translate
    full_s_states = {str(tt): sum(1 for r in gadget_scan if r["t"] == tt and r["best_profile"][2] == 108)
                     for tt in sorted(t_counts)}

    out = {
        "seed_file": "d4_M108_seed.txt",
        "seed_sha256": z7lib.sha256_file(AGENT_DIR / "d4_M108_seed.txt"),
        "M": 108,
        "d": 4,
        "verified_independent_direct": ok_direct,
        "verified_independent_box_sum": bool(np.all(cnt[np.array(I)[:, 0], np.array(I)[:, 1],
                                                          np.array(I)[:, 2], np.array(I)[:, 3]] == 1)),
        "maximal": outside_hist.get(0, 0) == 0,
        "blocker_count_histogram_all_vertices": {str(k): v for k, v in hist.items()},
        "blocker_count_histogram_outside_seed": {str(k): v for k, v in outside_hist.items()},
        "private_pairs": [{"r": list(r), "q": list(q)} for r, q in pairs],
        "num_private_pairs": len(pairs),
        "num_distinct_private_centres": len({r for r, q in pairs}),
        "translation_stabilizer": trans_stab,
        "translation_stabilizer_order": len(trans_stab),
        "distinct_translates": distinct_translates,
        "translate_overlap_histogram": {str(k): v for k, v in sorted(overlap_hist.items())},
        "translate_cross_conflict_count_histogram": {str(k): v for k, v in sorted(Khist.items())},
        "translate_cross_conflict_min_nonidentity": min_conflict_nonid,
        "translate_zero_conflict_nonidentity_count": num_zero_conflict_nonid,
        "affine_automorphism_stabilizer_order": stab_size,
        "linear_stabilizer_order": len(stab_linear),
        "affine_stabilizer_elements": stab_affine,
        "linear_stabilizer_elements": stab_linear,
        "automorphism_group_order_C7_4": aut_order,
        "distinct_automorphism_images": distinct_aut_images,
        "pairwise_separation_coordinate_count_histogram": {str(k): v for k, v in sorted(sep_hist.items())},
        "pairwise_min_separating_coordinates": min_sep_coords,
        "pairwise_max_separating_coordinates": max_sep_coords,
        "pairwise_per_coordinate_cyclic_difference_histogram": [
            {str(k): v for k, v in sorted(h.items())} for h in coord_diff_hist],
        "projection_sizes": projections,
        "fiber_stats": fiber_stats,
        "gao_translation_scan": {
            "num_states_total": 3 ** 6,
            "num_valid_states": len(valid_states),
            "valid_states_by_t": {str(k): v for k, v in sorted(t_counts.items())},
            "states_with_full_s108_by_t": full_s_states,
            "best_profile_by_t": {str(k): v for k, v in sorted(best_by_t.items())},
            "best_profile_overall": list(best_profile_overall) if best_profile_overall else None,
            "all_best_per_state": gadget_scan,
        },
    }
    (AGENT_DIR / "d4_structure.json").write_text(json.dumps(out, indent=1) + "\n")
    print("private pairs:")
    for r, q in pairs:
        print("  r", r, "q", q)
    print("blocker hist outside:", outside_hist)
    print("translation stabilizer order", len(trans_stab), "distinct translates", distinct_translates)
    print("affine stabilizer order", stab_size, "linear", len(stab_linear),
          "distinct aut images", distinct_aut_images)
    print("overlap hist", dict(sorted(overlap_hist.items())))
    print("cross-conflict hist", dict(sorted(Khist.items())), "min nonid", min_conflict_nonid)
    print("separation hist", dict(sorted(sep_hist.items())))
    print("best profile per t:", {k: v["best_profile"] for k, v in sorted(best_by_t.items())})
    print("full-s108 states by t:", full_s_states)
    print("total seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
