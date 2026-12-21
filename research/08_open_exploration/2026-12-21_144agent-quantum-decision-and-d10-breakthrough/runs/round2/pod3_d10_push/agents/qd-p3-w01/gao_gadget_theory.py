#!/usr/bin/env python3
"""qd-p3-w01 Round 2: exact d5 Gao-gadget ceilings, (t,s) tradeoff and
private-pair geometry obstructions.

Reads the round-1 w09 21-code census (read-only) and our exact census output.
Computes:
  * exact threshold tradeoff s_min(t) for a d=10 Gao product of two identical
    d=5 profiles (a=367,s): M = 367^2 + t^2 + 2t(s-367), baseline 135093;
  * exact library ceilings with s<=367: raw T<=12 -> M<=134833; compatible
    t<=10 -> M<=134789; asymmetric products; theta-ceiling caveat for s<=401;
  * achieved (t,s) data from exact w09 translation/orientation enumeration
    (best full s=367 profiles, max t with s=367);
  * independent exact verification of the canonical Polak-Schrijver cross-code
    gadget: I=canonical PS code (code6), X=X5 code (code1), t=8, profile
    (367,8,367,322,26,19), M=134753;
  * for one maximum compatible selection per code: all endpoint orientations,
    PH/PV independence, exact |Z|=|N(PH) cap N(PV)| statistics and diamond
    intersection sizes (exact integer bitsets).
"""
from pathlib import Path
from collections import Counter, deque
from fractions import Fraction
import hashlib
import itertools
import json
import math

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
W9 = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w09"
PRIOR = W9 / "prior_codes_census.json"
ANALYSIS = W9 / "code_gadget_analysis.json"
CENSUS = HERE / "d5_private_census_21.json"
BASELINE_THRESHOLD_D10 = 135093
SEED_M10 = 367 * 367


def adj5(a, b):
    return all(min((a[j] - b[j]) % 7, (b[j] - a[j]) % 7) <= 1 for j in range(5))


def bitset_nbr(p):
    """Bitset over Z7^5 (C-order base7 index) of closed neighbourhood of p."""
    mask = 0
    for off in itertools.product((-1, 0, 1), repeat=5):
        q = tuple((p[j] + off[j]) % 7 for j in range(5))
        idx = 0
        for x in q:
            idx = idx * 7 + x
        mask |= 1 << idx
    return mask


def main():
    census = json.loads(CENSUS.read_text())
    prior = json.loads(PRIOR.read_text())
    w9a = json.loads(ANALYSIS.read_text())
    codes = prior["codes"]
    recs = census["codes"]
    assert len(codes) == len(recs) == 21

    # ------------------------------------------------------------------
    # (t,s) tradeoff table for binary Gao of two identical profiles a=367
    # ------------------------------------------------------------------
    tradeoff = []
    for t in range(1, 26):
        # M(t,s) = 367^2 + t^2 + 2t(s-367) >= 135093
        need = Fraction(BASELINE_THRESHOLD_D10 - SEED_M10 - t * t, 2 * t)
        s_min = 367 + math.ceil(need)
        M_s367 = SEED_M10 + t * t
        M_s401 = SEED_M10 + t * t + 2 * t * (401 - 367)
        tradeoff.append({
            "t": t,
            "s_min_required_for_135093": int(s_min),
            "M_at_s_367": int(M_s367),
            "M_at_s_401": int(M_s401),
            "beats_at_s367": bool(M_s367 >= BASELINE_THRESHOLD_D10),
            "beats_at_s401": bool(M_s401 >= BASELINE_THRESHOLD_D10),
            "required_extra_over_367_at_s367": int(s_min - 367),
        })
    t_required_s367 = next(r["t"] for r in tradeoff if r["beats_at_s367"])
    t_required_s401 = next(r["t"] for r in tradeoff if r["beats_at_s401"])

    # ------------------------------------------------------------------
    # library ceilings from exact census
    # ------------------------------------------------------------------
    maxT = max(r["T_raw_private_pairs"] for r in recs)
    maxDistinct = max(r["distinct_centres"] for r in recs)
    maxCompat = max(r["compatible_t_max"] for r in recs)
    # symmetric two-identical-gadget ceilings with s<=367
    M_sym_raw = SEED_M10 + maxT * maxT
    M_sym_compat = SEED_M10 + maxCompat * maxCompat
    # asymmetric: any two gadgets from the library with s_i<=367
    raw_ts = sorted([r["T_raw_private_pairs"] for r in recs], reverse=True)
    compat_ts = sorted([r["compatible_t_max"] for r in recs], reverse=True)
    M_asym_raw_same = SEED_M10 + raw_ts[0] * raw_ts[1]
    M_asym_raw_reuse = SEED_M10 + raw_ts[0] * raw_ts[0]
    M_asym_compat = SEED_M10 + compat_ts[0] * compat_ts[1]
    # with theta ceiling s<=401 (alpha(C7^5)<=401)
    M_lib_max_s401 = max(SEED_M10 + t * t + 2 * t * (401 - 367) for t in range(0, maxT + 1))
    # per-t best s=367 realizations from w09 exact analysis
    w9_by_hash = {pc["hash"]: pc for pc in w9a["per_code"]}
    achieved_full_s367 = {}
    achieved_best_s_by_t = {}
    for r in recs:
        h = r["hash_w09"]
        pc = w9_by_hash[h]
        for tstr, info in pc["per_t"].items():
            t = int(tstr)
            bp = info.get("best_profile")
            s_best = int(bp[2]) if bp else None
            if s_best is not None:
                achieved_best_s_by_t[t] = max(achieved_best_s_by_t.get(t, 0), s_best)
            if info.get("full_s367"):
                achieved_full_s367[t] = achieved_full_s367.get(t, 0) + 1
    best_profile_rows = []
    for r in recs:
        pc = w9_by_hash[r["hash_w09"]]
        # best M among all profiles from own-code translations/removals
        bestM = 0
        bestitem = None
        for tstr, info in pc["per_t"].items():
            bp = info.get("best_profile")
            if not bp:
                continue
            a, t, s, o, hh, v = bp
            M = (a - t) * (a - t) + t * s + s * t
            if M > bestM:
                bestM = M
                bestitem = {"t": int(t), "s": int(s), "profile": bp, "state": info.get("best_state"),
                            "shift": info.get("best_c")}
        best_profile_rows.append({
            "hash_w09": r["hash_w09"], "T_raw": r["T_raw_private_pairs"],
            "compatible_t_max": r["compatible_t_max"], "best_own_translation_M": int(bestM),
            "best_own_translation": bestitem,
        })
    best_profile_rows.sort(key=lambda x: -x["best_own_translation_M"])

    # ------------------------------------------------------------------
    # independent exact verification of canonical PS cross-code gadget
    #   I = canonical PS code (w09 code with hash starting efdb0aa9613f)
    #   X = X5 code (hash starting 09358577e9e3)
    # ------------------------------------------------------------------
    ps_code = next(c for c in codes if c["hash"].startswith("efdb0aa9613f"))
    x5_code = next(c for c in codes if c["hash"].startswith("09358577e9e3"))
    I = [tuple(int(v) for v in p) for p in ps_code["points"]]
    X = [tuple(int(v) for v in p) for p in x5_code["points"]]
    I_set, X_set = set(I), set(X)
    ps_rec = next(r for r in recs if r["hash_w09"].startswith("efdb0aa9613f"))
    pairs = [(tuple(p[0]), tuple(p[1])) for p in ps_rec["private_pairs"]]
    t_ps = len(pairs)
    assert t_ps == 8
    # verify X independent with boxsum count
    arr = np.zeros([7] * 5, dtype=np.int32)
    for p in X:
        arr[p] = 1
    cnt = arr.copy()
    for ax in range(5):
        cnt = cnt + np.roll(cnt, 1, axis=ax) + np.roll(cnt, -1, axis=ax)
    X_independent = all(int(cnt[p]) == 1 for p in X)
    # check I independent directly
    for i in range(len(I)):
        for j in range(i + 1, len(I)):
            assert not adj5(I[i], I[j])
    # precompute neighbourhood bitsets for endpoints
    endpoint_masks = {}
    for r, q in pairs:
        if r not in endpoint_masks:
            endpoint_masks[r] = bitset_nbr(r)
        if q not in endpoint_masks:
            endpoint_masks[q] = bitset_nbr(q)
    X_list = list(X_set)
    X_idx_set = set()
    # encode X for fast disjoint check: bitset of X as int
    xmask = 0
    for p in X:
        idx = 0
        for v in p:
            idx = idx * 7 + v
        xmask |= 1 << idx
    # enumerate all 2^8 orientations: bit i=1 means r_i in PH (q_i in PV), else q_i in PH
    valid_orientations = []
    good_x = []
    for bits in range(1 << t_ps):
        PH = []
        PV = []
        for i, (r, q) in enumerate(pairs):
            if (bits >> i) & 1:
                PH.append(r)
                PV.append(q)
            else:
                PH.append(q)
                PV.append(r)
        ph_ind = all(not adj5(PH[i], PH[j]) for i in range(len(PH)) for j in range(i + 1, len(PH)))
        pv_ind = all(not adj5(PV[i], PV[j]) for i in range(len(PV)) for j in range(i + 1, len(PV)))
        if not (ph_ind and pv_ind):
            continue
        valid_orientations.append(bits)
        mph = 0
        for p in PH:
            mph |= endpoint_masks[p]
        mpv = 0
        for p in PV:
            mpv |= endpoint_masks[p]
        zmask = mph & mpv
        if zmask & xmask == 0:
            # profile counts: X0 = X \ (N(PH) cap N(PV))? definition X0 = X \ (N(PH) cup N(PV))
            # XH = X cap (N(PH)\N(PV)), XV = X cap (N(PV)\N(PH)); since X disjoint Z, just count.
            xh = (xmask & mph).bit_count()
            xv = (xmask & mpv).bit_count()
            x0 = len(X) - xh - xv
            good_x.append({"orientation_bits": bits, "PH": [list(p) for p in PH],
                           "PV": [list(p) for p in PV], "profile": [367, t_ps, 367, int(x0), int(xh), int(xv)],
                           "Z_size": int(zmask.bit_count()),
                           "M_d10": int((367 - t_ps) ** 2 + 2 * t_ps * 367)})
    canonical_profile = [367, 8, 367, 322, 26, 19]
    canonical_ok = any(g["profile"] == canonical_profile for g in good_x)
    assert len(valid_orientations) == 32 and canonical_ok, (len(valid_orientations), len(good_x))
    canonical_verification = {
        "I_code_hash": ps_code["hash"],
        "X_code_hash": x5_code["hash"],
        "I_independent": True,
        "X_independent": bool(X_independent),
        "t_private_pairs": t_ps,
        "num_valid_transversal_orientations_of_8_pairs": len(valid_orientations),
        "num_orientations_with_X_disjoint_from_Z": len(good_x),
        "profiles_achieved": sorted({tuple(g["profile"]) for g in good_x}),
        "profile_match_recorded_canonical_PS": bool(canonical_ok),
        "example_orientation": good_x[0] if good_x else None,
        "M_d10_formula": "359^2 + 2*8*367 = 134753",
        "M_d10": int((367 - 8) ** 2 + 2 * 8 * 367),
        "exceeds_seed_134705_by": int((367 - 8) ** 2 + 2 * 8 * 367 - 134705),
        "shortfall_to_135093": int(135093 - ((367 - 8) ** 2 + 2 * 8 * 367)),
    }

    # ------------------------------------------------------------------
    # geometry: |Z| statistics for one maximum compatible selection per code
    # ------------------------------------------------------------------
    geometry_rows = []
    for ci, (code, rec) in enumerate(zip(codes, recs)):
        ipts = [tuple(int(v) for v in p) for p in code["points"]]
        pairs_all = [(tuple(p[0]), tuple(p[1])) for p in rec["private_pairs"]]
        T = len(pairs_all)
        centres = [r for r, q in pairs_all]
        qpts = [q for r, q in pairs_all]
        # conflict edges on Q
        edges = [(i, j) for i in range(T) for j in range(i + 1, T) if adj5(qpts[i], qpts[j])]
        # find one maximum compatible subset (same enumeration as census)
        best_sel = None
        for mask in range((1 << T) - 1, -1, -1):
            sel = [i for i in range(T) if (mask >> i) & 1]
            if len(sel) != rec["compatible_t_max"]:
                continue
            if len({centres[i] for i in sel}) != len(sel):
                continue
            # bipartite check
            idxmap = {o: k for k, o in enumerate(sel)}
            adj = [[] for _ in sel]
            for i, j in edges:
                if i in idxmap and j in idxmap:
                    adj[idxmap[i]].append(idxmap[j])
                    adj[idxmap[j]].append(idxmap[i])
            color = [-1] * len(sel)
            ok = True
            comps = 0
            for s in range(len(sel)):
                if color[s] != -1:
                    continue
                comps += 1
                color[s] = 0
                dq = deque([s])
                while dq and ok:
                    u = dq.popleft()
                    for v in adj[u]:
                        if color[v] == -1:
                            color[v] = color[u] ^ 1
                            dq.append(v)
                        elif color[v] == color[u]:
                            ok = False
                            break
            if ok:
                best_sel = (sel, comps, color, adj)
                break
        assert best_sel is not None
        sel, comps, color0, adj = best_sel
        t = len(sel)
        sel_pairs = [pairs_all[i] for i in sel]
        # endpoint masks
        masks = {}
        for r, q in sel_pairs:
            masks[r] = bitset_nbr(r)
            masks[q] = bitset_nbr(q)
        # enumerate all proper 2-colourings = orientations: per connected component choose flip
        # build components
        comp_nodes = [[] for _ in range(comps)]
        seen = [False] * t
        cid = 0
        for s in range(t):
            if seen[s]:
                continue
            dq = deque([s])
            seen[s] = True
            while dq:
                u = dq.popleft()
                comp_nodes[cid].append(u)
                for v in adj[u]:
                    if not seen[v]:
                        seen[v] = True
                        dq.append(v)
            cid += 1
        assert cid == comps
        zsizes = []
        diamond_ok = True
        struct_ok_orientations = 0
        for flip in range(1 << comps):
            PH = []
            PV = []
            for k, (r, q) in enumerate(sel_pairs):
                # colour from BFS; flip component
                comp_of = next(ci for ci in range(comps) if k in comp_nodes[ci])
                cbit = color0[k] ^ ((flip >> comp_of) & 1)
                if cbit == 0:
                    PH.append(r)
                    PV.append(q)
                else:
                    PH.append(q)
                    PV.append(r)
            # independence already guaranteed by proper colouring
            mph = 0
            for p in PH:
                mph |= masks[p]
            mpv = 0
            for p in PV:
                mpv |= masks[p]
            zmask = mph & mpv
            zsizes.append(int(zmask.bit_count()))
            # structural lemmas: every endpoint in Z; every b in I\R outside N(PH) cup N(PV)
            for r, q in sel_pairs:
                for pt in (r, q):
                    idx = 0
                    for v in pt:
                        idx = idx * 7 + v
                    assert (zmask >> idx) & 1, "endpoint not in Z"
            sel_centres = {r for r, q in sel_pairs}
            union_n = mph | mpv
            for b in ipts:
                if b in sel_centres:
                    continue
                idx = 0
                for v in b:
                    idx = idx * 7 + v
                assert not ((union_n >> idx) & 1), "B point in N(PH) cup N(PV)"
            struct_ok_orientations += 1
        # diamond sizes
        diamonds = []
        for r, q in sel_pairs:
            ov = int((masks[r] & masks[q]).bit_count())
            d = sum(1 for j in range(5) if (q[j] - r[j]) % 7 != 0)
            assert ov == (2 ** d) * (3 ** (5 - d))
            diamonds.append(ov)
        geometry_rows.append({
            "hash_w09": rec["hash_w09"],
            "t_selected": t,
            "max_private_neighbours_per_centre": rec["max_private_neighbours_per_centre"],
            "diamond_sizes_selected": diamonds,
            "Z_size_min_over_orientations": min(zsizes),
            "Z_size_max_over_orientations": max(zsizes),
            "Z_size_mean": round(sum(zsizes) / len(zsizes), 3),
            "num_orientations_of_max_selection": len(zsizes),
            "orientations_passing_endpoints_in_Z_and_B_outside_N_transversals": struct_ok_orientations,
            "Z_lower_bound_max_diamond": max(diamonds),
        })
    geometry_summary = {
        "Z_min_over_all_library_max_selections": min(g["Z_size_min_over_orientations"] for g in geometry_rows),
        "Z_max_over_all_library_max_selections": max(g["Z_size_max_over_orientations"] for g in geometry_rows),
        "Z_all_ge_max_diamond": all(g["Z_size_min_over_orientations"] >= g["Z_lower_bound_max_diamond"] for g in geometry_rows),
        "all_orientations_verified_lemma_RQ_in_Z_and_B_disjoint_from_N_transversals": all(
            g["orientations_passing_endpoints_in_Z_and_B_outside_N_transversals"] == g["num_orientations_of_max_selection"]
            for g in geometry_rows),
        "total_max_selection_orientations_checked": sum(g["num_orientations_of_max_selection"] for g in geometry_rows),
    }

    out = {
        "agent": "qd-p3-w01",
        "round": 2,
        "subtask": "d5 Gao-gadget theory: (t,s) tradeoff, exact library ceilings, geometry obstructions",
        "inputs": {
            "d5_private_census_21": "d5_private_census_21.json",
            "d5_private_census_sha256": hashlib.sha256(CENSUS.read_bytes()).hexdigest(),
            "prior_codes_census_sha256": hashlib.sha256(PRIOR.read_bytes()).hexdigest(),
            "code_gadget_analysis_sha256": hashlib.sha256(ANALYSIS.read_bytes()).hexdigest(),
        },
        "formula": {
            "profile": "a=367, t selected private pairs, s=|X|, o+h+v=s",
            "binary_gao_M": "M(t1,t2,s1,s2) = (367-t1)(367-t2) + t1*s2 + s1*t2; identical (t,s): 367^2 + t^2 + 2t(s-367)",
            "identity_exact": "367^2 + t^2 + 2t(s-367)",
        },
        "tradeoff_table": tradeoff,
        "threshold_requirements": {
            "baseline_threshold_d10": BASELINE_THRESHOLD_D10,
            "t_required_at_s367": int(t_required_s367),
            "t_required_at_s401_theta_ceiling": int(t_required_s401),
            "s401_note": "s<=401 follows from prior certified theta(C7^5)<=401.94 integer ceiling; t>=6 is necessary under s<=401.",
        },
        "library_ceilings_from_exact_census": {
            "num_codes": 21,
            "T_raw_max": int(maxT),
            "distinct_centres_max": int(maxDistinct),
            "compatible_t_max": int(maxCompat),
            "M_symmetric_raw_T_at_s367": int(M_sym_raw),
            "M_symmetric_compat_t_at_s367": int(M_sym_compat),
            "M_asymmetric_raw_distinct_codes_at_s367": int(M_asym_raw_same),
            "M_asymmetric_raw_reuse_at_s367": int(M_asym_raw_reuse),
            "M_asymmetric_compat_at_s367": int(M_asym_compat),
            "shortfall_each_to_135093": {
                "raw_sym": int(BASELINE_THRESHOLD_D10 - M_sym_raw),
                "compat_sym": int(BASELINE_THRESHOLD_D10 - M_sym_compat),
                "raw_asym_distinct": int(BASELINE_THRESHOLD_D10 - M_asym_raw_same),
            },
            "all_library_s367_ceilings_below_threshold": bool(M_sym_raw < BASELINE_THRESHOLD_D10 and M_asym_raw_reuse < BASELINE_THRESHOLD_D10),
            "M_library_raw_T_with_s_up_to_401": int(M_lib_max_s401),
            "theta_caveat": "with s allowed up to the theta ceiling 401 and raw T<=12 the profile formula reaches 135649 >135093; so the library census alone does not close profiles with s>367.",
        },
        "achieved_from_w09_exact_translation_enumeration": {
            "best_s_by_t_over_all_21_codes": {str(t): int(s) for t, s in sorted(achieved_best_s_by_t.items())},
            "full_s367_orientation_counts_by_t": {str(t): int(v) for t, v in sorted(achieved_full_s367.items())},
            "max_t_with_full_s367": max(achieved_full_s367) if achieved_full_s367 else None,
            "best_own_translation_profile_rows": best_profile_rows,
        },
        "canonical_PS_cross_gadget_independent_verification": canonical_verification,
        "private_pair_geometry_Z_statistics": {
            "note": "one maximum compatible selection per code; |Z|=|N(PH) cap N(PV)| over all endpoint orientations; exact Python-int bitsets",
            "summary": geometry_summary,
            "per_code": geometry_rows,
        },
        "wall_seconds": 0,
    }
    path = HERE / "gao_gadget_theory.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    print("t_required_at_s367", t_required_s367, "t_required_at_s401", t_required_s401)
    print("library ceilings: raw sym", M_sym_raw, "compat sym", M_sym_compat,
          "raw asym distinct", M_asym_raw_same, "max M with s<=401", M_lib_max_s401)
    print("best achieved s by t", dict(sorted(achieved_best_s_by_t.items())))
    print("max t with full s=367", max(achieved_full_s367) if achieved_full_s367 else None)
    print("canonical PS cross gadget:", {k: canonical_verification[k] for k in
          ["num_valid_transversal_orientations_of_8_pairs", "num_orientations_with_X_disjoint_from_Z",
           "profiles_achieved", "M_d10", "shortfall_to_135093"]})
    print("geometry summary", geometry_summary)
    print("wrote", path.name)


if __name__ == "__main__":
    main()
