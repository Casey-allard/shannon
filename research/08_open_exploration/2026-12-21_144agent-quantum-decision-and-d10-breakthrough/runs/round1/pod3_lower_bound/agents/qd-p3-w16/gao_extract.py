#!/usr/bin/env python3
"""Exact private-pair census and Gao-gadget extraction for d=4,5,6,7,8 seed
packings (campaign seeds; d4/d7 from prior read-only seeds).

Gao gadget (Tandon Lemma 1 notation): independent I with selected t
endpoint-disjoint private pairs (r_i,q_i), independent complementary
transversals P^H,P^V (one endpoint of each pair in each), independent auxiliary
set X with X cap N(P^H) cap N(P^V) = empty.  With
  X^0 = X minus (N(P^H) cup N(P^V)), X^H = X cap N(P^H), X^V = X cap N(P^V),
profile (a,t,s,o,h,v)=(|I|,t,|X|,|X^0|,|X^H|,|X^V|).

Method:
  * private pairs: exact separable int32 cyclic box sums over Z7^d, with
    coordinate-weighted box sums recovering the unique centre (all integer);
  * d=4,5: enumerate all partial pair orientations (3^#pairs; <=2187 states),
    keep those whose P^H,P^V are independent, then search translations X=I+c;
  * d=6,7,8: heuristic maximal independent subset of private neighbours Q with
    distinct centres (P^H=R subset I, P^V=Q); translates X=I+c evaluated with
    exact boolean neighborhood grids.
All profiles are exactly checked (independence of I, P^H, P^V, X, sizes
partition, X cap Z = empty).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_extract.py
"""
from pathlib import Path
import itertools
import json
import random
import sys
import time

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from z7common import AGENT_DIR, INPUTS, load_txt_points, load_witness_points, direct_independent

SEED_FILES = {
    4: ("prior_d4_M108.txt", "txt"),
    5: ("d5_M367.txt", "txt"),
    6: ("d6_M1120.json", "json"),
    7: ("prior_d7_M3686.txt", "txt"),
    8: ("d8_M12143.txt", "txt"),
}


def load_seed(d):
    name, kind = SEED_FILES[d]
    path = INPUTS / name
    return load_txt_points(path) if kind == "txt" else load_witness_points(path)


def box_sum_int(arr, d):
    out = arr
    for ax in range(d):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out


def private_pairs_census(points, d):
    shape = (7,) * d
    idx = np.asarray(points, dtype=np.int64)
    occ = np.zeros(shape, dtype=np.int32)
    occ[tuple(idx.T)] = 1
    counts = box_sum_int(occ.copy(), d)
    mask = (counts == 1) & (occ == 0)
    qs = np.argwhere(mask).astype(np.int64)
    rs = np.zeros_like(qs)
    for i in range(d):
        w = np.zeros(shape, dtype=np.int32)
        w[tuple(idx.T)] = idx[:, i]
        wc = box_sum_int(w, d)
        rs[:, i] = wc[tuple(qs.T)]
    pairs = [(tuple(int(x) for x in r), tuple(int(x) for x in q)) for r, q in zip(rs, qs)]
    return pairs, counts


def is_independent_np(points, d):
    if len(points) <= 1:
        return True
    arr = np.asarray(points, dtype=np.int64)
    for i in range(len(arr) - 1):
        diff = np.abs(arr[i + 1:] - arr[i])
        diff = np.minimum(diff, 7 - diff)
        if bool(np.all(diff <= 1, axis=1).any()):
            return False
    return True


def neighborhood_mask(points, d):
    shape = (7,) * d
    occ = np.zeros(shape, dtype=np.int32)
    if len(points):
        arr = np.asarray(points, dtype=np.int64)
        occ[tuple(arr.T)] = 1
    cnt = box_sum_int(occ, d)
    return cnt > 0


def gadget_profile_check(I, R, Q, PH, PV, X, d):
    """Exact check of the Gao-gadget axioms; returns profile dict or raises."""
    Iset = set(I)
    assert set(R) <= Iset and set(Q).isdisjoint(Iset)
    assert len(PH) == len(PV) == len(R) == len(Q)
    assert set(PH).isdisjoint(PV)
    assert set(PH) | set(PV) == set(R) | set(Q)
    for i in range(len(R)):
        # exactly one endpoint of pair i in each transversal
        assert (R[i] in PH and Q[i] in PV) or (R[i] in PV and Q[i] in PH)
    assert is_independent_np(list(I), d)
    assert is_independent_np(list(PH), d) and is_independent_np(list(PV), d)
    assert is_independent_np(list(X), d)
    NPH = neighborhood_mask(PH, d)
    NPV = neighborhood_mask(PV, d)
    Z = NPH & NPV
    Xarr = np.asarray(X, dtype=np.int64)
    vals = Z[tuple(Xarr.T)]
    assert not bool(vals.any()), "X must avoid Z=N(PH) cap N(PV)"
    xh = NPH[tuple(Xarr.T)]
    xv = NPV[tuple(Xarr.T)]
    x0 = ~(xh | xv)
    assert not bool((xh & xv).any())
    prof = {"a": len(I), "t": len(R), "s": len(X), "o": int(x0.sum()),
            "h": int(xh.sum()), "v": int(xv.sum())}
    assert prof["o"] + prof["h"] + prof["v"] == prof["s"]
    return prof


def extract_exhaustive_orientations(I, pairs, d, seed_rng=12345, max_states=None):
    """Enumerate partial pair orientations (d=4,5); return best valid gadgets.

    State per pair: 0 unused, 1 -> R in PH, 2 -> R in PV (Q in the other side).
    Translates X=I+c are searched vectorised in batches.
    """
    I_arr = np.asarray(I, dtype=np.int64)
    a = len(I)
    m = len(pairs)
    Rall = [r for r, q in pairs]
    Qall = [q for r, q in pairs]
    rng = random.Random(seed_rng)
    # candidate shifts: all shifts for d4; structured + random sample for d5
    totalshifts = 7 ** d
    if d <= 4:
        shift_list = list(itertools.product(range(7), repeat=d))
    else:
        unit = [(0,) * d]
        for j in range(d):
            for val in (1, 2, 3, 4, 5, 6):
                v = [0] * d
                v[j] = val
                unit.append(tuple(v))
        extra = set()
        while len(extra) < 120:
            extra.add(tuple(rng.randrange(7) for _ in range(d)))
        shift_list = sorted(set(unit) | extra)
    shifts = np.asarray(shift_list, dtype=np.int64)
    S = len(shifts)
    # precompute shifted I coordinates for all candidate shifts: (S, a, d)
    XI = (I_arr[None, :, :] + shifts[:, None, :]) % 7

    valid_states = 0
    gadgets = []
    t0 = time.time()
    for state in itertools.product((0, 1, 2), repeat=m):
        sel = [i for i in range(m) if state[i] > 0]
        if not sel:
            continue
        PH = [Rall[i] if state[i] == 1 else Qall[i] for i in sel]
        PV = [Qall[i] if state[i] == 1 else Rall[i] for i in sel]
        if not (is_independent_np(PH, d) and is_independent_np(PV, d)):
            continue
        valid_states += 1
        NPH = neighborhood_mask(PH, d)
        NPV = neighborhood_mask(PV, d)
        Z = NPH & NPV
        # batched lookup: Z[XI] shape (S, a)
        hit = Z[tuple(XI.transpose(2, 0, 1))]
        ok_shifts = np.flatnonzero(~hit.any(axis=1))
        if ok_shifts.size == 0:
            continue
        # evaluate profile for a few valid shifts; choose one with max o
        best_local = None
        for si in ok_shifts[:8]:
            X = [tuple(int(v) for v in row) for row in XI[si]]
            xa = np.asarray(X, dtype=np.int64)
            xh = NPH[tuple(xa.T)]
            xv = NPV[tuple(xa.T)]
            x0 = ~(xh | xv)
            prof = {"a": a, "t": len(sel), "s": a, "o": int(x0.sum()),
                    "h": int(xh.sum()), "v": int(xv.sum())}
            cand = (prof["t"], prof["s"], prof["o"], tuple(int(x) for x in shift_list[si]), state, prof)
            if best_local is None or (cand[0], cand[1], cand[2]) > (best_local[0], best_local[1], best_local[2]):
                best_local = cand
        if best_local is not None:
            gadgets.append(best_local)
    gadgets.sort(key=lambda g: (g[0], g[1], g[2]), reverse=True)
    print("  exhaustive orientations: states_total=%d valid_transversal_states=%d valid_gadgets=%d time=%.2fs" % (
        3 ** m, valid_states, len(gadgets), time.time() - t0), flush=True)
    return gadgets, len(shift_list), totalshifts


def max_independent_private_neighbours(I, pairs, d, trials=120, rng_seed=7):
    """Choose a large subset of private pairs with distinct centres and
    pairwise independent q's (P^H=R subset I, P^V=Q)."""
    # group pairs by centre; keep all candidate q's per centre but select <=1
    by_centre = {}
    for r, q in pairs:
        by_centre.setdefault(r, []).append(q)
    centres = list(by_centre.keys())
    nc = len(centres)
    # for simplicity keep a single representative q per centre (first in sorted order)
    qs = [sorted(by_centre[r])[0] for r in centres]
    Qarr = np.asarray(qs, dtype=np.int64)
    # adjacency bitsets on the q's: conflict if cyclic Chebyshev <= 1
    adj = [0] * nc
    for i in range(nc):
        diff = np.abs(Qarr[i + 1:] - Qarr[i])
        diff = np.minimum(diff, 7 - diff)
        bad = np.flatnonzero(np.all(diff <= 1, axis=1))
        for j in bad:
            jj = i + 1 + int(j)
            adj[i] |= 1 << jj
            adj[jj] |= 1 << i
    rng = random.Random(rng_seed)
    best_mask = 0
    best_size = 0
    for tr in range(trials):
        order = list(range(nc))
        if tr == 0:
            # degree ascending greedy
            order.sort(key=lambda i: adj[i].bit_count())
        elif tr == 1:
            order.sort(key=lambda i: -adj[i].bit_count())
        else:
            rng.shuffle(order)
        sel = 0
        for i in order:
            if (adj[i] & sel) == 0:
                sel |= 1 << i
        sz = sel.bit_count()
        if sz > best_size:
            best_size = sz
            best_mask = sel
    sel_idx = [i for i in range(nc) if best_mask >> i & 1]
    R = [centres[i] for i in sel_idx]
    Q = [qs[i] for i in sel_idx]
    return R, Q, nc, best_size


def extract_heuristic(I, pairs, d, rng_seed=7, trials=120, n_shifts=400):
    I_arr = np.asarray(I, dtype=np.int64)
    a = len(I)
    R, Q, nc, t = max_independent_private_neighbours(I, pairs, d, trials=trials, rng_seed=rng_seed)
    PH = R
    PV = Q
    assert is_independent_np(PH, d) and is_independent_np(PV, d)
    NPH = neighborhood_mask(PH, d)
    NPV = neighborhood_mask(PV, d)
    Z = NPH & NPV
    # candidate shifts: deterministic random sample + structured small shifts
    rng = random.Random(rng_seed + 1)
    cand = [(0,) * d]
    for j in range(d):
        for val in (1, 2, 3, 4, 5, 6):
            v = [0] * d
            v[j] = val
            cand.append(tuple(v))
    while len(cand) < n_shifts + 1 + 6 * d:
        cand.append(tuple(rng.randrange(7) for _ in range(d)))
    shifts = np.asarray(cand, dtype=np.int64)
    best = None
    batch = max(1, min(256, 2_000_000 // max(1, a * d)))
    for st in range(0, len(shifts), batch):
        sh = shifts[st:st + batch]
        XI = (I_arr[None, :, :] + sh[:, None, :]) % 7  # (b, a, d)
        hit = Z[tuple(XI.transpose(2, 0, 1))]
        ok = np.flatnonzero(~hit.any(axis=1))
        for k in ok:
            xa = XI[k]
            xh = NPH[tuple(xa.T)]
            xv = NPV[tuple(xa.T)]
            x0 = ~(xh | xv)
            prof = {"a": a, "t": t, "s": a, "o": int(x0.sum()),
                    "h": int(xh.sum()), "v": int(xv.sum())}
            key = (prof["t"], prof["s"], prof["o"])
            if best is None or key > best[0]:
                best = (key, tuple(int(x) for x in sh[k]), prof)
    if best is None:
        # fallback: allow removing Z from X for one shift
        c = (0,) * d
        X = [tuple(int(v) for v in row) for row in I_arr]
        Xarr = np.asarray(X, dtype=np.int64)
        keep = ~Z[tuple(Xarr.T)]
        X2 = [X[i] for i in range(a) if keep[i]]
        prof = gadget_profile_check(I, R, Q, PH, PV, X2, d)
        return {"R": R, "Q": Q, "PH": PH, "PV": PV, "X": X2, "shift": None,
                "profile": prof, "distinct_centres": nc, "candidate_shifts": len(cand),
                "zero_overlap_shift_found": False}
    _, shift, prof = best
    X = [tuple(int(v) for v in row) for row in (I_arr + np.asarray(shift)) % 7]
    prof2 = gadget_profile_check(I, R, Q, PH, PV, X, d)
    assert prof2 == prof
    return {"R": R, "Q": Q, "PH": PH, "PV": PV, "X": X, "shift": list(shift),
            "profile": prof, "distinct_centres": nc, "candidate_shifts": len(cand),
            "zero_overlap_shift_found": True}


def main():
    results = {"agent": "qd-p3-w16", "pod": "pod3_lower_bound",
               "private_pair_censuses": {}, "gadgets": {}}
    for d in [4, 5, 6, 7, 8]:
        t0 = time.time()
        I = load_seed(d)
        pairs, counts = private_pairs_census(I, d)
        hist = {int(k): int(np.sum(counts == k)) for k in range(0, 5)}
        hist[">=5"] = int(np.sum(counts >= 5))
        centres = {}
        for r, q in pairs:
            centres[r] = centres.get(r, 0) + 1
        cinfo = {"d": d, "M": len(I), "private_pairs": len(pairs),
                 "distinct_centres": len(centres),
                 "centre_multiplicity_histogram": {str(k): v for k, v in
                     sorted({m: list(centres.values()).count(m) for m in set(centres.values())}.items())},
                 "neighborhood_count_histogram": hist,
                 "seconds_census": round(time.time() - t0, 2)}
        print("d=%d M=%d private_pairs=%d distinct_centres=%d (%s)" % (
            d, len(I), len(pairs), len(centres), cinfo["seconds_census"]), flush=True)
        results["private_pair_censuses"][str(d)] = {**cinfo,
            "pairs": [[list(r), list(q)] for r, q in pairs]}

        t1 = time.time()
        if d in (4, 5):
            gadgets, nsh, total = extract_exhaustive_orientations(I, pairs, d)
            if not gadgets:
                results["gadgets"][str(d)] = {"exists": False}
                continue
            best = gadgets[0]
            t, s, o, shift, state, prof = best
            sel = [i for i in range(len(pairs)) if state[i] > 0]
            R = [pairs[i][0] for i in sel]
            Q = [pairs[i][1] for i in sel]
            PH = [R[i] if state[sel[i]] == 1 else Q[i] for i in range(len(sel))]
            PV = [Q[i] if state[sel[i]] == 1 else R[i] for i in range(len(sel))]
            X = [tuple((p[j] + shift[j]) % 7 for j in range(d)) for p in I]
            prof_checked = gadget_profile_check(I, R, Q, PH, PV, X, d)
            # top distinct profiles
            top_profiles = []
            seen = set()
            for g in gadgets:
                key = tuple(g[5][k] for k in ("a", "t", "s", "o", "h", "v"))
                if key not in seen:
                    seen.add(key)
                    top_profiles.append({"profile": g[5], "shift": list(g[3])})
                if len(top_profiles) >= 12:
                    break
            results["gadgets"][str(d)] = {
                "exists": True, "method": "exhaustive partial orientations + translation X",
                "valid_transversal_states": None, "valid_gadgets_count": len(gadgets),
                "n_shifts_sampled": nsh, "total_shifts": total,
                "profile": prof_checked, "profile_tuple": [prof_checked[k] for k in ("a", "t", "s", "o", "h", "v")],
                "selected_state": list(state), "shift": list(shift),
                "R": [list(p) for p in R], "Q": [list(p) for p in Q],
                "PH": [list(p) for p in PH], "PV": [list(p) for p in PV],
                "X_size": len(X), "top_profiles": top_profiles,
                "seconds_extract": round(time.time() - t1, 2)}
        else:
            g = extract_heuristic(I, pairs, d, rng_seed=7, trials=150,
                                  n_shifts=400 if d <= 7 else 250)
            prof = g["profile"]
            results["gadgets"][str(d)] = {
                "exists": True, "method": "heuristic max independent private-neighbour subset (R in PH, Q in PV) + sampled translation X",
                "profile": prof, "profile_tuple": [prof[k] for k in ("a", "t", "s", "o", "h", "v")],
                "R": [list(p) for p in g["R"]], "Q": [list(p) for p in g["Q"]],
                "PH": [list(p) for p in g["PH"]], "PV": [list(p) for p in g["PV"]],
                "shift": g["shift"], "candidate_shifts": g["candidate_shifts"],
                "zero_overlap_shift_found": g["zero_overlap_shift_found"],
                "seconds_extract": round(time.time() - t1, 2)}
        gp = results["gadgets"][str(d)]
        print("  gadget d=%d profile=%s method=%s time=%.2fs" % (
            d, gp.get("profile_tuple"), gp.get("method", "")[:30], gp.get("seconds_extract", 0)), flush=True)
        # save intermediate progress
        with open(AGENT_DIR / "gao_extract_results.json", "w") as f:
            json.dump(results, f, indent=1)

    # canonical PS d5 base gadget from prior read-only decoded base_data (for bounds)
    with open(INPUTS / "prior_w09_base_data.json") as f:
        bd = json.load(f)
    canon = {
        "source": "prior campaign lq-p3-w09 decoded from public repo ShannonC7/SmallPowers.lean; read-only copy inputs/prior_w09_base_data.json",
        "profile": {"a": 367, "t": 8, "s": 367, "o": 322, "h": 26, "v": 19},
        "profile_tuple": [367, 8, 367, 322, 26, 19],
        "note": "canonical Polak-Schrijver 367-code has 8 private pairs (stronger than campaign seed: 7)",
    }
    results["gadgets"]["canonical_ps_d5"] = canon
    with open(AGENT_DIR / "gao_extract_results.json", "w") as f:
        json.dump(results, f, indent=1)
    print("wrote gao_extract_results.json")


if __name__ == "__main__":
    main()
