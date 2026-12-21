#!/usr/bin/env python3
"""Exact Gao-gadget extraction for d=1,2,3 (all private pairs are small).

d=1: I={0,2,4} in C7.
d=2: enumerate all 980 maximum independent sets of C7^2 (size 10, from the
     exact layer DP); for each, compute private pairs; test all partial-pair
     orientations and all 49 translations X=I+c.  Select the profile maximizing
     the d=12 Gao product with the canonical d=10 Gao gadget (d5canon x d5canon).
d=3: I = prior verified M=33 witness; exhaustive partial orientations
     (3^4) and all 343 translations.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error small_gadgets.py
"""
from pathlib import Path
import itertools
import json
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from z7common import AGENT_DIR, INPUTS, load_witness_points
from gao_extract import (private_pairs_census, is_independent_np, neighborhood_mask,
                         gadget_profile_check, extract_exhaustive_orientations)
from d2_exact import independent_subsets_of_C7, compatible


def canonical_d10_profile():
    # canonical d5 gadget profile (367,8,367,322,26,19), Gao self-product
    a, t, s, o, h, v = 367, 8, 367, 322, 26, 19
    A, T, S, O, H, V = a, t, s, o, h, v
    na = (a - t) * (A - T) + t * S + s * T
    nt = t * O + o * T
    ns = s * S
    no = o * O + (h + v) * (H + V)
    nh = h * O + o * V
    nv = v * O + o * H
    return {"a": na, "t": nt, "s": ns, "o": no, "h": nh, "v": nv}


def d2_all_max_codes():
    states = independent_subsets_of_C7()
    n = len(states)
    compat = [[compatible(states[i], states[j]) for j in range(n)] for i in range(n)]
    from functools import lru_cache

    @lru_cache(None)
    def best_suffix(layer, prev, s0):
        if layer == 7:
            return 0 if compat[prev][s0] else -1000
        return max((len(states[j]) + best_suffix(layer + 1, j, s0)
                    for j in range(n) if compat[prev][j]), default=-1000)

    sols = []

    def enum(layer, prev, s0, chain, val):
        if layer == 7:
            if val == 10:
                pts = frozenset((l, a) for l, si in enumerate(chain) for a in states[si])
                sols.append(pts)
            return
        for j in range(n):
            if compat[prev][j]:
                nv = val + len(states[j])
                if nv + best_suffix(layer + 1, j, s0) == 10:
                    chain.append(j)
                    enum(layer + 1, j, s0, chain, nv)
                    chain.pop()

    for s0 in range(n):
        if len(states[s0]) + best_suffix(1, s0, s0) == 10:
            enum(1, s0, s0, [s0], len(states[s0]))
    return [tuple(sorted(s)) for s in sols]


def cand_score(prof, d10):
    """d12 Gao size when prof is the d-dim gadget and d10 is the d10 gadget
    (first factor d10, second factor this gadget)."""
    a1, t1, s1, o1, h1, v1 = [d10[k] for k in ("a", "t", "s", "o", "h", "v")]
    a2, t2, s2, o2, h2, v2 = [prof[k] for k in ("a", "t", "s", "o", "h", "v")]
    assert a1 + 0 == d10["a"]
    return (a1 - t1) * (a2 - t2) + t1 * s2 + s1 * t2


def exhaustive_code(I, pairs, d, full_only=False):
    """All partial orientations over pairs, all 7^d translations X=I+c (as
    long as |I| small); returns best gadget dict by (t,s,o) and by d12 score."""
    I = list(I)
    a = len(I)
    m = len(pairs)
    Rall = [r for r, q in pairs]
    Qall = [q for r, q in pairs]
    shifts = list(itertools.product(range(7), repeat=d))
    d10 = canonical_d10_profile()
    best_by_tso = None
    best_by_score = None
    found = 0
    for state in itertools.product((0, 1, 2), repeat=m):
        sel = [i for i in range(m) if state[i] > 0]
        if not sel:
            continue
        if full_only and len(sel) != m:
            continue
        # endpoint-disjointness: R endpoints (centres) must be distinct
        Rs = [Rall[i] for i in sel]
        if len(set(Rs)) != len(Rs):
            continue
        PH = [Rall[i] if state[i] == 1 else Qall[i] for i in sel]
        PV = [Qall[i] if state[i] == 1 else Rall[i] for i in sel]
        if not (is_independent_np(PH, d) and is_independent_np(PV, d)):
            continue
        NPH = neighborhood_mask(PH, d)
        NPV = neighborhood_mask(PV, d)
        Z = NPH & NPV
        for sh in shifts:
            Xfull = [tuple((p[j] + sh[j]) % 7 for j in range(d)) for p in I]
            Xarr = __import__("numpy").asarray(Xfull, dtype="int64")
            hit = Z[tuple(Xarr.T)]
            keep = ~hit
            s_keep = int(keep.sum())
            if s_keep == 0:
                continue
            X = [Xfull[i] for i in range(a) if keep[i]]
            xh = NPH[tuple(Xarr.T)] & keep
            xv = NPV[tuple(Xarr.T)] & keep
            x0 = (~(xh | xv)) & keep
            prof = {"a": a, "t": len(sel), "s": s_keep, "o": int(x0.sum()),
                    "h": int(xh.sum()), "v": int(xv.sum())}
            assert prof["o"] + prof["h"] + prof["v"] == prof["s"]
            found += 1
            key = (prof["t"], prof["s"], prof["o"])
            if best_by_tso is None or key > best_by_tso[0]:
                best_by_tso = (key, state, sh, prof, PH, PV, X)
            sc = cand_score(prof, d10)
            if best_by_score is None or sc > best_by_score[0]:
                best_by_score = (sc, state, sh, prof, PH, PV, X)
    return best_by_tso, best_by_score, found


def main():
    out = {"agent": "qd-p3-w16", "pod": "pod3_lower_bound",
           "canonical_d10_profile": canonical_d10_profile(), "gadgets": {}}
    d10 = out["canonical_d10_profile"]

    # d=1
    I1 = [(0,), (2,), (4,)]
    pairs1, _ = private_pairs_census(I1, 1)
    g1 = extract_exhaustive_orientations(I1, pairs1, 1)
    gadgets, nsh, total = g1
    print("d=1 pairs", len(pairs1), "valid gadgets", len(gadgets), "best", gadgets[0][5] if gadgets else None)
    if gadgets:
        t, s, o, shift, state, prof = gadgets[0]
        sel = [i for i in range(len(pairs1)) if state[i] > 0]
        R = [pairs1[i][0] for i in sel]; Q = [pairs1[i][1] for i in sel]
        PH = [R[i] if state[sel[i]] == 1 else Q[i] for i in range(len(sel))]
        PV = [Q[i] if state[sel[i]] == 1 else R[i] for i in range(len(sel))]
        X = [tuple((p[j] + shift[j]) % 7 for j in range(1)) for p in I1]
        prof = gadget_profile_check(I1, R, Q, PH, PV, X, 1)
        out["gadgets"]["1"] = {"profile": prof, "profile_tuple": [prof[k] for k in ("a", "t", "s", "o", "h", "v")],
                               "shift": list(shift), "state": list(state),
                               "R": [list(p) for p in R], "Q": [list(p) for p in Q],
                               "num_valid_gadgets": len(gadgets)}

    # d=3
    I3 = load_witness_points(INPUTS / "prior_witness_d3_M33.json")
    pairs3, _ = private_pairs_census(I3, 3)
    gadgets3, _, _ = extract_exhaustive_orientations(I3, pairs3, 3)
    print("d=3 pairs", len(pairs3), "valid gadgets", len(gadgets3))
    if gadgets3:
        t, s, o, shift, state, prof = gadgets3[0]
        sel = [i for i in range(len(pairs3)) if state[i] > 0]
        R = [pairs3[i][0] for i in sel]; Q = [pairs3[i][1] for i in sel]
        PH = [R[i] if state[sel[i]] == 1 else Q[i] for i in range(len(sel))]
        PV = [Q[i] if state[sel[i]] == 1 else R[i] for i in range(len(sel))]
        X = [tuple((p[j] + shift[j]) % 7 for j in range(3)) for p in I3]
        prof = gadget_profile_check(I3, R, Q, PH, PV, X, 3)
        out["gadgets"]["3"] = {"profile": prof, "profile_tuple": [prof[k] for k in ("a", "t", "s", "o", "h", "v")],
                               "shift": list(shift), "state": list(state),
                               "R": [list(p) for p in R], "Q": [list(p) for p in Q],
                               "num_valid_gadgets": len(gadgets3),
                               "top_profiles": [g[5] for g in gadgets3[:8]]}

    # d=2: examine all 980 maximum codes
    t0 = time.time()
    codes = d2_all_max_codes()
    print("d2 max codes", len(codes), "time", round(time.time() - t0, 2))
    best_global_score = None
    best_global_tso = None
    stats = {}
    considered = 0
    finished_early = False
    for ci, pts in enumerate(codes):
        pairs, _ = private_pairs_census(list(pts), 2)
        tcount = len(pairs)
        distinct = len(set(r for r, q in pairs))
        stats[(tcount, distinct)] = stats.get((tcount, distinct), 0) + 1
        if tcount < 4:
            continue
        considered += 1
        b_tso, b_score, found = exhaustive_code(pts, pairs, 2, full_only=False)
        if b_tso is not None:
            key = b_tso[0]
            if best_global_tso is None or key > best_global_tso[0]:
                best_global_tso = (key, b_tso[1], b_tso[2], b_tso[3], b_tso[4], b_tso[5],
                                   [tuple(p) for p in pts], pairs)
        if b_score is not None and (best_global_score is None or b_score[0] > best_global_score[0]):
            best_global_score = (b_score[0], b_score[1], b_score[2], b_score[3], b_score[4],
                                 b_score[5], [tuple(p) for p in pts], pairs)
        max_possible = ((d10["a"] - d10["t"]) * (10 - 4) + d10["t"] * 10 + d10["s"] * 4)
        if best_global_score is not None and best_global_score[0] >= max_possible:
            finished_early = True
            break
    print("d2 censorship stats (private_pairs, distinct_centres):", stats, "considered for t>=4:", considered,
          "finished_early_full_t4_s10:", finished_early, "time", round(time.time() - t0, 2))
    for label, best in (("best_by_tso", best_global_tso), ("best_by_d12_score", best_global_score)):
        if best is None:
            continue
        if label == "best_by_tso":
            key, state, shift, prof, PH, PV, Ipts, pairs = best
            score = cand_score(prof, d10)
        else:
            score, state, shift, prof, PH, PV, Ipts, pairs = best
            key = (prof["t"], prof["s"], prof["o"])
        R = [pairs[i][0] for i in range(len(pairs)) if state[i] > 0]
        Q = [pairs[i][1] for i in range(len(pairs)) if state[i] > 0]
        R2 = []
        Q2 = []
        PH2 = []
        PV2 = []
        sel = [i for i in range(len(pairs)) if state[i] > 0]
        for idx_i, i in enumerate(sel):
            if state[i] == 1:
                PH2.append(pairs[i][0]); PV2.append(pairs[i][1])
            else:
                PH2.append(pairs[i][1]); PV2.append(pairs[i][0])
            R2.append(pairs[i][0]); Q2.append(pairs[i][1])
        X = [tuple((p[j] + shift[j]) % 7 for j in range(2)) for p in Ipts]
        profchk = gadget_profile_check(Ipts, R2, Q2, PH2, PV2, X, 2)
        assert profchk == prof
        print("d2", label, "score_d12", score, "profile", prof, "shift", shift, "state", state)
        out["gadgets"]["2_" + label] = {
            "d12_gao_size_with_canonical_d10": score,
            "profile": prof, "profile_tuple": [prof[k] for k in ("a", "t", "s", "o", "h", "v")],
            "shift": list(shift), "state": list(state),
            "R": [list(p) for p in R2], "Q": [list(p) for p in Q2],
            "PH": [list(p) for p in PH2], "PV": [list(p) for p in PV2],
            "I": [list(p) for p in Ipts],
            "censorship_stats": {str(k): v for k, v in stats.items()},
            "considered": considered,
        }
        # canonical d2 gadget from best score for later profile products
        if label == "best_by_d12_score":
            out["gadgets"]["2"] = {k: v for k, v in out["gadgets"]["2_" + label].items()}
    with open(AGENT_DIR / "small_gadgets_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote small_gadgets_results.json")


if __name__ == "__main__":
    main()
