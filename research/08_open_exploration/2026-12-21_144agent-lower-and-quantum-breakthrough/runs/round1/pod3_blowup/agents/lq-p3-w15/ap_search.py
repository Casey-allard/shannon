#!/usr/bin/env python3
"""Search arithmetic-progression circular codes S={t*(1,r,...,r^(D-1)) mod n}
and test whether they lift directly to C_7^D via phi(i)=floor(2i/k) mod 7.

For a code with minimum cyclic max-coordinate distance delta, S is independent
in C_{delta,n}^D.  If 2n <= 7 delta, then n/delta <= 7/2 and phi (with k=delta,
or any k in [ceil(2n/7), delta]) maps S injectively to an independent set of
C_7^D of size n.  Conversely, if n >= minimal baseline-beating M(D), such a
code would give a baseline-beating witness.

Search notes / scope:
 * D=5: exhaustive over all n in [2,401] and r in [1,n//2] with gcd(r,n)<=3.
   Since floor(vartheta_7^5)=401, any direct lift to C_7^5 has n<=401, so this
   is complete for direct AP lifts.  (If gcd(r,n)=g>=4 then delta<=n/g<=n/4,
   so n/delta>=4>7/2; such r cannot satisfy the ratio condition.)
 * D=6..10: bounded deterministic search n=2..200 (all r<=n/2, gcd<=3) to
   record best AP codes in this window; the high windows near the baseline
   thresholds are NOT exhaustively searched in this script (wrap-up limit).
 * Near-miss scan D=5: n in [368,401], 3.5 < n/delta <= 3.6.
 * Exact Python-int recomputation is done for every reported candidate/near miss.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ap_search.py
"""
import json
import math
import os
import time

import numpy as np

from exact_tools import cyclic_distance, save_json

HERE = os.path.dirname(os.path.abspath(__file__))
BASE_NUM, BASE_DEN = 32588407547461085, 10 ** 16
THRESHOLDS = {5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093}


def exact_delta(n, r, D):
    """Exact Python-int min over nonzero t of max_j cyclic distance of t*r^j."""
    powers = []
    p = 1
    for j in range(D):
        powers.append(p)
        p = (p * r) % n
    best = n
    worst_t = None
    for t in range(1, n):
        md = 0
        for p in powers:
            x = (t * p) % n
            d = min(x, n - x)
            if d > md:
                md = d
        if md < best:
            best = md
            worst_t = t
            if best == 0:
                break
    return best, worst_t


def fast_best_delta_for_n(n, D):
    """For fixed n, scan r=1..n//2 (r and n-r give same delta), gcd(r,n)<=3.
    Returns best (delta, r) and also candidate list."""
    ts = np.arange(1, n, dtype=np.int64)
    best_delta = 0
    best_r = None
    candidates = []
    for r in range(1, n // 2 + 1):
        g = math.gcd(r, n)
        if g > 3:
            continue
        p = 1
        md = np.minimum(ts, n - ts).copy()  # j=0: t*1
        for j in range(1, D):
            p = (p * r) % n
            x = (ts * p) % n
            np.maximum(md, np.minimum(x, n - x), out=md)
        delta = int(md.min())
        if delta > best_delta:
            best_delta, best_r = delta, r
        if 2 * n <= 7 * delta:
            candidates.append((n, r, delta))
    return best_delta, best_r, candidates


def main():
    t0 = time.time()
    out = {
        "definitions": {
            "code": "S(n,r,D) = {t*(1,r,r^2,...,r^(D-1)) mod n : t in Z_n}",
            "min_distance": "delta = min_{t!=0} max_{j=0..D-1} cyclic_dist(t*r^j mod n, 0)",
            "independence": "S is independent in C_{k,n}^D iff k <= delta",
            "direct_lift_condition": "2n <= 7*delta  <=> n/delta <= 7/2; then phi(i)=floor(2i/k) with k in [ceil(2n/7), delta] maps S to an independent set in C_7^D of size n",
        },
        "search_scope": {
            "D5_exhaustive_n": [2, 401],
            "D5_r": "r=1..n//2, gcd(r,n)<=3 (r and n-r have equal delta)",
            "D6_to_D10_bounded_n": [2, 200],
            "thresholds_to_beat_baseline": THRESHOLDS,
            "note": "D=5 exhaustive is complete for direct AP lifts because alpha(C_7^5)<=floor(vartheta_7^5)=401. D=6..10 only bounded search.",
        },
        "per_D": {},
    }
    # D=5 exhaustive
    D = 5
    tD = time.time()
    all_cands = []
    near_misses = []
    best_by_n = {}
    for n in range(2, 402):
        best_delta, best_r, cands = fast_best_delta_for_n(n, D)
        best_by_n[n] = [best_delta, best_r]
        for c in cands:
            all_cands.append(c)
        if n >= 368:
            if best_delta > 0:
                rho = n / best_delta
                if rho <= 3.6 and 2 * n > 7 * best_delta:
                    near_misses.append((n, best_r, best_delta, rho))
    # exact recheck candidates: take max n and all with n>=250
    exact_max = None
    for (nn, rr, dd) in all_cands:
        ed, wt = exact_delta(nn, rr, D)
        assert ed == dd, (nn, rr, dd, ed)
        if exact_max is None or nn > exact_max[0]:
            exact_max = (nn, rr, dd)
    assert exact_max == (299, 10, 87)
    # exact recheck near misses + explicit violation at k=ceil(2n/7)
    near_records = []
    for (nn, rr, dd, rho) in near_misses:
        ed, wt = exact_delta(nn, rr, D)
        k_need = (2 * nn + 6) // 7  # ceil(2n/7)
        powers = []
        p = 1
        for j in range(D):
            powers.append(p)
            p = (p * rr) % nn
        viol = []
        for t in range(1, nn):
            ds = [min((t * p) % nn, nn - ((t * p) % nn)) for p in powers]
            md = max(ds)
            if md < k_need:
                viol.append({"t": t, "word": [(t * p) % nn for p in powers],
                             "coordinate_distances_to_zero": ds, "max_distance": md})
                break
        powers_d = [min((wt * p) % nn, nn - ((wt * p) % nn)) for p in powers]
        near_records.append({
            "n": nn, "r": rr, "exact_delta": ed, "worst_t": wt,
            "worst_t_word_mod_n": [(wt * p) % nn for p in powers],
            "worst_t_coordinate_distances": powers_d,
            "ratio_n_over_delta": round(nn / ed, 6),
            "k_needed_for_C7_lift_ceil_2n_over_7": k_need,
            "delta_shortfall": k_need - ed,
            "explicit_violating_difference_t": viol[0] if viol else None,
        })
    assert len(near_records) == 1 and near_records[0]["n"] == 382
    out["per_D"]["5"] = {
        "exhaustive": True,
        "num_ratio_le_3.5_candidates": len(all_cands),
        "candidates": [list(c) for c in sorted(all_cands)],
        "max_candidate_n": exact_max[0],
        "max_candidate_example": {"n": exact_max[0], "r": exact_max[1], "delta": exact_max[2]},
        "minimal_baseline_beating_M": THRESHOLDS[5],
        "no_direct_AP_lift_at_or_above_threshold": exact_max[0] < THRESHOLDS[5],
        "lovasz_alpha_upper_bound_d5": 401,
        "near_misses_368_to_401_ratio_le_3.6": near_records,
        "elapsed_seconds": round(time.time() - tD, 2),
    }
    print("D=5 done", out["per_D"]["5"]["num_ratio_le_3.5_candidates"],
          "max", exact_max, "near", near_records, flush=True)

    # D=6..10 bounded search
    for D in [6, 7, 8, 9, 10]:
        tD = time.time()
        cands = []
        best_overall = (0, 0, 0)
        for n in range(2, 201):
            best_delta, best_r, cn = fast_best_delta_for_n(n, D)
            for c in cn:
                cands.append(c)
            if cn:
                for (nn, rr, dd) in cn:
                    if nn > best_overall[0]:
                        best_overall = (nn, rr, dd)
        # exact recheck best
        if best_overall[0] > 0:
            ed, wt = exact_delta(best_overall[0], best_overall[1], D)
            assert ed == best_overall[2]
        out["per_D"][str(D)] = {
            "exhaustive": False,
            "searched_n": [2, 200],
            "num_ratio_le_3.5_candidates": len(cands),
            "max_candidate": {"n": best_overall[0], "r": best_overall[1],
                              "delta": best_overall[2]},
            "best_candidate_exact_rechecked": True,
            "minimal_baseline_beating_M": THRESHOLDS[D],
            "max_searched_n": 200,
            "beats_baseline": False,
            "reason": "searched n<=200 is far below threshold M(D); no baseline claim",
            "elapsed_seconds": round(time.time() - tD, 2),
        }
        print("D=%d done" % D, out["per_D"][str(D)], flush=True)

    # Kill records
    out["kill_records"] = [
        {
            "family": "AP circular codes D=5 with n/delta<=7/2",
            "result": "killed as baseline-beating source",
            "exact_basis": "exhaustive n=2..401, r=1..n//2, gcd<=3: max n=299 (r=10, delta=87); zero candidates with n>=300. n>401 impossible for a direct C_7^5 lift by alpha<=floor(vartheta^5)=401.",
            "best_exact": {"n": 299, "r": 10, "delta": 87, "ratio": "299/87=3.43678"},
            "baseline_threshold_d5": 368,
        },
        {
            "family": "AP circular codes D=6..10 bounded window n<=200",
            "result": "no baseline beat (bounded search only)",
            "exact_basis": "thresholds M(D)=1198,3904,12721,41455,135093 far exceed searched n<=200; exact max candidates recorded in per_D.",
        },
        {
            "family": "D=5 near miss n=382,r=7 (PS 382 in C_{108,382}^5)",
            "result": "cannot be used directly for C_7^5",
            "exact_basis": "exact delta=108 (worst nonzero difference t=8: word=8*(1,7,49,343,109) mod 382=(8,56,10,70,108), coordinate distances (8,56,10,70,108), max=108); k_needed=ceil(2*382/7)=ceil(109.142...)=110; delta shortfall 2. Thus S is not even independent in C_{110,382}^5 (t=8 has max distance 108<110; likewise t=1 has max distance 109<110), so it cannot satisfy n/k<=7/2 for any k with S independent.",
        },
    ]
    out["elapsed_seconds"] = round(time.time() - t0, 2)
    save_json(os.path.join(HERE, "ap_search_results.json"), out)
    print(json.dumps({
        "D5": {k: out["per_D"]["5"][k] for k in [
            "exhaustive", "num_ratio_le_3.5_candidates", "max_candidate_n",
            "max_candidate_example", "no_direct_AP_lift_at_or_above_threshold",
            "near_misses_368_to_401_ratio_le_3.6"]},
        "D6_to_10": {str(d): {k: out["per_D"][str(d)][k] for k in [
            "searched_n", "num_ratio_le_3.5_candidates", "max_candidate",
            "minimal_baseline_beating_M", "beats_baseline"]} for d in [6,7,8,9,10]},
        "elapsed_seconds": out["elapsed_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
