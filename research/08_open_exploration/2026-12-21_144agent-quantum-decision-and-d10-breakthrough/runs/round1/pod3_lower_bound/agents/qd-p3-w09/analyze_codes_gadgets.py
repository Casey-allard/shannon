#!/usr/bin/env python3
"""Part (c): exact Gao gadget-profile analysis for every distinct valid d=5
M=367 code found in the READ-ONLY prior campaign (21 codes, t up to 12).

For each code and every valid partial orientation we compute the FFT-rounded
integer cross-correlation r(c) = |(I+c) cap N(P_H) cap N(P_V)| for ALL
c in Z7^5, find min_r over c, and report the best achievable s = 367 - min_r
and gadget profile (a=367, t, s, o, h, v).  Every reported record and every
reported minimum r is re-verified with direct exact integer set arithmetic.

Also computes the exact best Gao binary-product size over all same-code and
cross-code pairs of gadgets:
    M = (367-t1)(367-t2) + t1*s2 + s1*t2.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_codes_gadgets.py
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
D = 5
N = 7 ** D
SHAPE = (7,) * D
OFFS5 = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=D)]
BASELINE_THRESHOLD_D10 = 135093


def flat(p):
    i = 0
    for x in p:
        i = i * 7 + x
    return i


def unflat(i):
    out = [0] * D
    for k in range(D - 1, -1, -1):
        out[k] = i % 7
        i //= 7
    return tuple(out)


def confusable(a, b):
    return all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(D))


def Nset(ps):
    out = set()
    for p in ps:
        for e in OFFS5:
            out.add(tuple((p[k] + e[k]) % 7 for k in range(D)))
    return out


def enumerate_valid_states(pairs):
    """Return list of (state_tuple, t) for all nonempty valid partial orientations."""
    t = len(pairs)
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    get = [{0: None, 1: (R[i], Q[i]), 2: (Q[i], R[i])} for i in range(t)]
    compat = [[None] * t for _ in range(t)]
    for i in range(t):
        for j in range(i + 1, t):
            m = {}
            for a in (0, 1, 2):
                for b in (0, 1, 2):
                    if a == 0 or b == 0:
                        m[(a, b)] = True
                        continue
                    phi, pvi = get[i][a]
                    phj, pvj = get[j][b]
                    m[(a, b)] = (not confusable(phi, phj)) and (not confusable(pvi, pvj))
            compat[i][j] = m
    out = []
    state = [0] * t

    def rec(i, picked):
        if i == t:
            if picked > 0:
                out.append((tuple(state), picked))
            return
        for a in (0, 1, 2):
            ok = True
            for j in range(i):
                if not compat[j][i][(state[j], a)]:
                    ok = False
                    break
            if ok:
                state[i] = a
                rec(i + 1, picked + (1 if a else 0))

    rec(0, 0)
    return out, get


def direct_stats(I, state, pairs, c):
    """Direct exact integer r,h,v for a translation c; returns (r,h,v)."""
    t = len(pairs)
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    PH = []
    PV = []
    for i in range(t):
        if state[i] == 0:
            continue
        if state[i] == 1:
            PH.append(R[i])
            PV.append(Q[i])
        else:
            PH.append(Q[i])
            PV.append(R[i])
    nph = Nset(PH)
    npv = Nset(PV)
    shifted = {tuple((p[k] + c[k]) % 7 for k in range(D)) for p in I}
    r = len(shifted & (nph & npv))
    h = len(shifted & nph)
    v = len(shifted & npv)
    return r, h, v


def direct_r_all(I, PH, PV):
    """Exact integer cross-correlation array r(c) for all c, via pairwise
    differences between Z = N(PH) cap N(PV) and I.  Used to independently
    confirm FFT-rounded minima."""
    Z = Nset(PH) & Nset(PV)
    if not Z:
        return np.zeros(N, dtype=np.int64)
    I_arr = np.array(I, dtype=np.int64)
    Z_arr = np.array(sorted(Z), dtype=np.int64)
    # differences z - p mod 7
    diff = (Z_arr[:, None, :] - I_arr[None, :, :]) % 7
    weights = np.array([7 ** (D - 1 - k) for k in range(D)], dtype=np.int64)
    idx = diff.reshape(-1, D) @ weights
    counts = np.bincount(idx, minlength=N).astype(np.int64)
    return counts.reshape(SHAPE)


def main():
    census = json.loads((AGENT_DIR / "prior_codes_census.json").read_text())
    codes = census["codes"]
    results = []
    all_types = []
    t_start = time.time()

    for ci, code in enumerate(codes):
        tc = time.time()
        I = [tuple(p) for p in code["points"]]
        pairs = [(tuple(r), tuple(q)) for r, q in code["private_pairs"]]
        states, get = enumerate_valid_states(pairs)
        tmax = len(pairs)
        # precompute N masks per endpoint
        ep_masks = []
        ep_sets = []
        for i in range(tmax):
            for a in (1, 2):
                ph, pv = get[i][a]
                # endpoint list for this pair-orientation: PH endpoint and PV endpoint
                pass
        # build masks for R_i and Q_i directly (index i for R, tmax+i for Q)
        endpoints = [r for r, q in pairs] + [q for r, q in pairs]
        for p in endpoints:
            s = Nset([p])
            ep_sets.append(s)
            m = np.zeros(SHAPE, dtype=bool)
            for q in s:
                m[q] = True
            ep_masks.append(m)
        f = np.zeros(SHAPE, dtype=np.float64)
        for p in I:
            f[p] = 1.0
        F_I = np.fft.rfftn(f)
        # per t accumulators
        acc = {}
        for state, t in states:
            ph_idx = []
            pv_idx = []
            for i in range(tmax):
                a = state[i]
                if a == 0:
                    continue
                if a == 1:
                    ph_idx.append(i % tmax)
                    pv_idx.append(tmax + (i % tmax))
                else:
                    ph_idx.append(tmax + (i % tmax))
                    pv_idx.append(i % tmax)
            gPH = ep_masks[ph_idx[0]].copy()
            for k in ph_idx[1:]:
                gPH |= ep_masks[k]
            gPV = ep_masks[pv_idx[0]].copy()
            for k in pv_idx[1:]:
                gPV |= ep_masks[k]
            gZ = gPH & gPV
            F_Z = np.fft.rfftn(gZ.astype(np.float64))
            r = np.rint(np.fft.irfftn(np.conj(F_I) * F_Z, s=SHAPE, axes=tuple(range(D)))).astype(np.int64)
            minr = int(r.min())
            flat_r = r.reshape(-1)
            # first argmin in row-major flat order
            bf = int(np.flatnonzero(flat_r == minr)[0])
            c = unflat(bf)
            n_zero = int(np.sum(flat_r == 0))
            rec = acc.get(t)
            if rec is None:
                rec = {
                    "t": t, "orientation_count": 0,
                    "minr": minr, "orientations_at_minr": 0,
                    "total_zero_shifts": 0,
                    "best_state": list(state), "best_c": list(c),
                }
                acc[t] = rec
            rec["orientation_count"] += 1
            rec["total_zero_shifts"] += n_zero
            if minr < rec["minr"]:
                rec["minr"] = minr
                rec["orientations_at_minr"] = 1
                rec["best_state"] = list(state)
                rec["best_c"] = list(c)
            elif minr == rec["minr"]:
                rec["orientations_at_minr"] += 1

        # exact verification for every per-t minimum record
        for t, rec in acc.items():
            state = tuple(rec["best_state"])
            c = tuple(rec["best_c"])
            r_ex, h_ex, v_ex = direct_stats(I, state, pairs, c)
            # independent exact full-correlation check that this r is the true minimum
            PH = []
            PV = []
            R = [r for r, q in pairs]
            Q = [q for r, q in pairs]
            for i in range(tmax):
                a = state[i]
                if a == 0:
                    continue
                if a == 1:
                    PH.append(R[i]); PV.append(Q[i])
                else:
                    PH.append(Q[i]); PV.append(R[i])
            r_all = direct_r_all(I, PH, PV)
            assert int(r_all[c]) == r_ex
            assert int(r_all.min()) == rec["minr"], (code["hash"], t, int(r_all.min()), rec["minr"])
            assert int(r_all[c]) == rec["minr"]
            rec["exact"] = True
            rec["exact_minr"] = int(r_all.min())
            rec["exact_zero_count"] = int(np.sum(r_all == 0))
            rec["best_r"] = r_ex
            rec["best_h"] = h_ex
            rec["best_v"] = v_ex
            rec["s"] = 367 - rec["minr"]
            rec["best_profile"] = [367, t, rec["s"], rec["s"] - h_ex - v_ex, h_ex, v_ex]
            rec["full_s367"] = rec["minr"] == 0

        per_code = {
            "hash": code["hash"],
            "t_private_pairs": tmax,
            "sources": code["sources"],
            "total_valid_orientations": len(states),
            "per_t": {str(t): acc[t] for t in sorted(acc)},
        }
        results.append(per_code)
        for t in sorted(acc):
            rec = acc[t]
            all_types.append({
                "code_hash": code["hash"],
                "t": t, "s": 367 - rec["minr"], "minr": rec["minr"],
                "state": rec["best_state"], "c": rec["best_c"],
                "h": rec["best_h"], "v": rec["best_v"],
                "full_s367": rec["minr"] == 0,
            })
        print(f"[{ci+1}/{len(codes)}] {code['hash'][:10]} t={tmax} states={len(states)} "
              f"minr_by_t={ {t: acc[t]['minr'] for t in sorted(acc)} } "
              f"sec={time.time()-tc:.1f}", flush=True)

    # Best pairs over all gadget types (same code or cross code)
    pair_best = None
    top_pairs = []
    for g1 in all_types:
        for g2 in all_types:
            M = (367 - g1["t"]) * (367 - g2["t"]) + g1["t"] * g2["s"] + g1["s"] * g2["t"]
            top_pairs.append({
                "M": M,
                "code1": g1["code_hash"][:12], "t1": g1["t"], "s1": g1["s"],
                "state1": g1["state"], "c1": g1["c"],
                "code2": g2["code_hash"][:12], "t2": g2["t"], "s2": g2["s"],
                "state2": g2["state"], "c2": g2["c"],
                "same_code": g1["code_hash"] == g2["code_hash"],
            })
    top_pairs.sort(key=lambda x: -x["M"])
    pair_best = top_pairs[0]
    # best pure-s367 pair (both full)
    full_types = [g for g in all_types if g["full_s367"]]
    full_pairs = []
    for g1 in full_types:
        for g2 in full_types:
            M = (367 - g1["t"]) * (367 - g2["t"]) + g1["t"] * 367 + 367 * g2["t"]
            full_pairs.append({"M": M, "code1": g1["code_hash"][:12], "t1": g1["t"],
                               "code2": g2["code_hash"][:12], "t2": g2["t"]})
    full_pairs.sort(key=lambda x: -x["M"])
    full_best = full_pairs[0] if full_pairs else None
    # best theoretical over all achieved t with s treated as 367
    tmax_valid = max(g["t"] for g in all_types)
    theoretical = 367 ** 2 + tmax_valid ** 2

    out = {
        "distinct_codes": len(codes),
        "analysis_seconds": round(time.time() - t_start, 1),
        "per_code": results,
        "gadget_types": all_types,
        "best_pair": pair_best,
        "top20_pairs": top_pairs[:20],
        "best_full_s367_pair": full_best,
        "best_full_s367_pairs_top10": full_pairs[:10],
        "max_valid_t_achieved_by_any_code": tmax_valid,
        "theoretical_upper_if_s367_at_that_t": theoretical,
        "threshold_d10": BASELINE_THRESHOLD_D10,
        "beats_134705": bool(pair_best["M"] > 134705),
        "beats_baseline_threshold": bool(pair_best["M"] >= BASELINE_THRESHOLD_D10),
    }
    (AGENT_DIR / "code_gadget_analysis.json").write_text(json.dumps(out, indent=1) + "\n")
    print("BEST PAIR:", json.dumps(pair_best, indent=1))
    print("best full-s367 pair:", json.dumps(full_best))
    print("theoretical upper at max t:", theoretical, "max t:", tmax_valid)
    print("total analysis seconds", round(time.time() - t_start, 1))


if __name__ == "__main__":
    main()
