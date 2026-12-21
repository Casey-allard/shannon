"""Independent exact verification for Round-2 lq-p1-w19 deliverables.

1. Two-method exact zero-conflict check of the d=6 M=1120 input witness
   START_d6_M1120.json (big-int bitmask over the 1120-point universe and direct
   cyclic Chebyshev pair check), plus SHA-256 of file and canonical points.
2. Consistency checks of saved Round-2 outputs: single-slice exact optimality
   (all 42), owner-set trades K<=6 (47856 exact, gain 0), fiber release (0),
   profile (0 uncovered), partial exact window checkpoint (225 proved, gain 0).
3. Exact rational threshold comparison: 1120^6 < baseline^6 < 1198^6, and
   1121^6 < baseline^6 (so any M in 1121..1197 is intermediate only).

Writes output_verify_start.json and exits 0 iff all checks pass.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.abspath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))
D = 6
BASELINE = Fraction("3.2588407547461085")


def load_json(name):
    with open(os.path.join(HERE, name)) as fh:
        return json.load(fh)


def method_a_bigint(P):
    n = P.shape[0]
    S = [[0] * 7 for _ in range(D)]
    for j in range(D):
        for v in range(7):
            idxs = np.flatnonzero(P[:, j] == v)
            m = 0
            for i in idxs.tolist():
                m |= 1 << i
            S[j][v] = m
    nconf = 0
    nbad = 0
    for i in range(n):
        inter = None
        for j in range(D):
            v = int(P[i, j])
            m = S[j][(v - 1) % 7] | S[j][v] | S[j][(v + 1) % 7]
            inter = m if inter is None else (inter & m)
        c = inter.bit_count()
        if not (c == 1 and ((inter >> i) & 1)):
            nbad += 1
            nconf += c - 1
    return {"conflict_pairs": nconf // 2, "bad_points": nbad}


def method_b_direct(P):
    n = P.shape[0]
    P = P.astype(np.int16)
    nconf = 0
    for a0 in range(0, n, 128):
        a1 = min(n, a0 + 128)
        d = np.abs(P[a0:a1, None, :] - P[None, :, :])
        d = np.minimum(d, 7 - d).astype(np.int16)
        conf = np.all(d <= 1, axis=2)
        for r in range(a1 - a0):
            conf[r, a0 + r] = False
        nconf += int(conf.sum())
    return {"conflict_pairs": nconf // 2}


def main():
    with open(START, "rb") as fh:
        raw = fh.read()
    sw = json.loads(raw.decode())
    P = np.array(sw["points"], dtype=np.int16)
    n = P.shape[0]
    out = {
        "input": "../START_d6_M1120.json",
        "sha256_start_file": hashlib.sha256(raw).hexdigest(),
        "claimed_M": sw["claimed_M"], "d": sw["d"], "loaded_M": n,
        "distinct": int(len({tuple(r) for r in P.tolist()})),
        "range_ok": bool(P.min() >= 0 and P.max() <= 6),
    }
    canon = "\n".join(",".join(str(int(x)) for x in r) for r in sorted(map(tuple, P.tolist())))
    out["sha256_canonical_sorted_points"] = hashlib.sha256(canon.encode()).hexdigest()
    out["method_a_bigint_bitmask"] = method_a_bigint(P)
    out["method_b_direct_cyclic_chebyshev"] = method_b_direct(P)
    out["two_method_zero_conflict"] = bool(
        out["method_a_bigint_bitmask"]["conflict_pairs"] == 0
        and out["method_a_bigint_bitmask"]["bad_points"] == 0
        and out["method_b_direct_cyclic_chebyshev"]["conflict_pairs"] == 0)
    cons = {}
    pr = load_json("output_profile.json")
    cons["profile_uncovered_zero"] = bool(pr["uncovered_count"] == 0)
    cons["profile_M_1120"] = bool(pr["M"] == 1120)
    ss = load_json("output_single_slice.json")
    cons["single_slice_42_all_optimal_gain0"] = bool(
        len(ss["results"]) == 42 and ss["best_gain"] == 0
        and all(r["alpha"] == r["current"] and r["gain"] == 0 and r["milp"]["status"] == 0
                for r in ss["results"]))
    tr = load_json("output_trades_K6.json")
    keys_sum = sum(tr["keys_by_size"][str(k)] for k in range(2, 7))
    cons["trades_K6_all_gain0"] = bool(
        tr["evaluated"] == keys_sum and tr["max_gain"] == 0 and tr["positives"] == []
        and tr["gain_hist"] == {"0": tr["evaluated"]})
    fr = load_json("output_fiber_release.json")
    cons["fiber_release_no_positive"] = bool(
        fr["max_gain"] == 0 and fr["positives"] == [] and fr["counts"]["positives"] == 0)
    we = load_json("output_windows_exact.json")
    cons["windows_exact_checkpoint_no_positive"] = bool(
        len(we["positives"]) == 0 and all(r["gain"] == 0 and r["proved"] for r in we["windows"]))
    cons["windows_exact_is_partial_checkpoint"] = True
    out["consistency"] = cons
    out["windows_exact_checkpoint_summary"] = {
        "evaluated_nontrivial": len(we["windows"]),
        "all_proved": all(r["proved"] for r in we["windows"]),
        "all_gain_zero": all(r["gain"] == 0 for r in we["windows"]),
        "note": "partial run stopped at Round-2 wrap-up after 225 evaluated windows (first families); full family list not exhausted",
    }
    out["exact_threshold"] = {
        "M_start": 1120,
        "M_min_intermediate_gt_1120": 1121,
        "M_min_to_beat_baseline_d6": 1198,
        "baseline_pow6_floor_exact": int(BASELINE ** 6),
        "M_1120_beats_baseline_d6": bool(Fraction(1120) > BASELINE ** 6),
        "M_1121_beats_baseline_d6": bool(Fraction(1121) > BASELINE ** 6),
        "M_1198_beats_baseline_d6": bool(Fraction(1198) > BASELINE ** 6),
    }
    with open(os.path.join(HERE, "output_verify_start.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("M", n, "distinct", out["distinct"], "range_ok", out["range_ok"])
    print("sha256 file", out["sha256_start_file"])
    print("sha256 canonical", out["sha256_canonical_sorted_points"])
    print("method A", out["method_a_bigint_bitmask"], "method B", out["method_b_direct_cyclic_chebyshev"])
    print("two_method_zero_conflict", out["two_method_zero_conflict"])
    print("consistency", all(cons.values()), {k: v for k, v in cons.items() if not v})
    print("windows partial summary", out["windows_exact_checkpoint_summary"])
    print("threshold", out["exact_threshold"])
    ok = (out["two_method_zero_conflict"] and all(cons.values()) and out["range_ok"]
          and out["distinct"] == n and sw["claimed_M"] == 1120)
    print("ALL_CHECKS_PASS =", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
