"""Independent exact verification of the saved d=8 evidence (lq-p1-w19).

1. Two-method exact zero-conflict check of the read-only seed
   seeds/d8_M12143.txt (M=12143):
     method A: big-integer bitmask over the 12143-point universe, per-coordinate
               value bitsets intersected over the 8 coordinates;
     method B: direct vectorized cyclic-coordinate Chebyshev (L_inf) pair test.
2. SHA-256 of the seed file and of the canonical point list.
3. Internal consistency checks of the saved negative-evidence outputs
   (output_trades_K3.json, output_single_point.json, output_pools.json,
   output_profile.json, output_structure.json, output_windows.json,
   output_exact_windows.json).
4. Exact rational comparison of M=12143 and the certified threshold M=12721
   against the certified baseline 3.2588407547461085.

Writes output_verify.json and prints a summary. Exact integer/Fraction
arithmetic only (no floats in any certification step).
"""
import hashlib
import json
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d8_M12143.txt")
D = 8
BASELINE = Fraction("3.2588407547461085")


def read_seed():
    pts = []
    with open(SEED, "rb") as fh:
        raw = fh.read()
    for line in raw.decode("utf-8").splitlines():
        s = line.strip()
        if s and not s.startswith("#"):
            pts.append([int(t) for t in s.split()])
    return np.array(pts, dtype=np.int16), raw


def method_a_bigint(P):
    """Big-integer bitmask method: per coordinate and value build bitset over
    point indices; for each point intersect the 3 adjacent-value bitsets along
    all 8 coordinates; the result must be exactly {itself}."""
    n = len(P)
    nb = (n + 7) // 8
    S = [[0] * 7 for _ in range(D)]
    for j in range(D):
        bufs = [bytearray(nb) for _ in range(7)]
        col = P[:, j]
        for v in range(7):
            idxs = np.flatnonzero(col == v)
            b = bufs[v]
            for i in idxs.tolist():
                b[i >> 3] |= 1 << (i & 7)
        for v in range(7):
            S[j][v] = int.from_bytes(bytes(bufs[v]), "little")
    total_conf = 0
    bad = []
    for i in range(n):
        inter = None
        for j in range(D):
            v = int(P[i, j])
            m = S[j][(v - 1) % 7] | S[j][v] | S[j][(v + 1) % 7]
            inter = m if inter is None else (inter & m)
        bc = inter.bit_count()
        if not (bc == 1 and (inter >> i) & 1):
            bad.append(i)
            total_conf += bc - 1
    return {"conflict_pairs": total_conf // 2, "bad_points": bad[:10], "n_bad": len(bad)}


def method_b_direct(P):
    """Direct cyclic Chebyshev pair test on all unordered pairs (chunked)."""
    n = len(P)
    P = P.astype(np.int16)
    nconf = 0
    for a0 in range(0, n, 256):
        a1 = min(n, a0 + 256)
        d = np.abs(P[a0:a1, None, :] - P[None, :, :])
        d = np.minimum(d, 7 - d).astype(np.int16)
        conf = np.all(d <= 1, axis=2)
        for r in range(a1 - a0):
            conf[r, a0 + r] = False
        nconf += int(conf.sum())
    return {"conflict_pairs": nconf // 2}


def load_json(name):
    with open(os.path.join(HERE, name)) as fh:
        return json.load(fh)


def main():
    P, raw = read_seed()
    n = len(P)
    out = {"seed_file": "seeds/d8_M12143.txt", "M_loaded": n}
    out["range_ok"] = bool(P.min() >= 0 and P.max() <= 6)
    out["distinct_points"] = int(len({tuple(r) for r in P.tolist()}))
    out["sha256_seed_file"] = hashlib.sha256(raw).hexdigest()
    # canonical hash: sorted points, one per line, comma separated
    canon = "\n".join(",".join(str(int(x)) for x in row) for row in sorted(map(tuple, P.tolist())))
    out["sha256_canonical_sorted_points"] = hashlib.sha256(canon.encode()).hexdigest()
    out["method_a_bigint_bitmask"] = method_a_bigint(P)
    out["method_b_direct_cyclic_chebyshev"] = method_b_direct(P)
    out["two_method_zero_conflict"] = bool(
        out["method_a_bigint_bitmask"]["n_bad"] == 0
        and out["method_a_bigint_bitmask"]["conflict_pairs"] == 0
        and out["method_b_direct_cyclic_chebyshev"]["conflict_pairs"] == 0
    )

    # internal consistency of negative evidence
    tr = load_json("output_trades_K3.json")
    sp = load_json("output_single_point.json")
    po = load_json("output_pools.json")
    pf = load_json("output_profile.json")
    st = load_json("output_structure.json")
    wi = load_json("output_windows.json")
    ew = load_json("output_exact_windows.json")
    cons = {}
    cons["trades_K3_evaluated_eq_keys2_plus_keys3"] = bool(
        tr["evaluated"] == tr["keys_by_size"]["2"] + tr["keys_by_size"]["3"])
    cons["trades_K3_all_gain_zero"] = bool(
        tr["max_gain"] == 0 and tr["positives"] == [] and tr["gain_hist"] == {"0": tr["evaluated"]})
    cons["trades_K3_pool_hist_sums_to_evaluated"] = bool(
        sum(tr["pool_minus_k_hist"].values()) == tr["evaluated"])
    cons["single_point_private_count_eq_hist"] = bool(
        sp["cnt1_private_nonI"] == 1540 * 1 + 324 * 2 + 2 * 3
        and sp["num_I_points_with_private"] == 1540 + 324 + 2)
    cons["single_point_no_gain"] = bool(
        sp["num_gain_groups"] == 0 and sp["best_gain"] == 0 and sp["best_info"] is None)
    cons["pool_uncovered_zero"] = bool(po["uncovered_count"] == 0)
    cons["profile_seed_conflicts_zero"] = bool(
        pf["conflict_pairs_directed"] == 0 and pf["n"] == 12143)
    cons["structure_cnt1_total_eq_I_plus_private"] = bool(
        st["cnt_histogram"]["1"] == 12143 + sp["cnt1_private_nonI"])
    cons["windows_greedy_no_positive"] = bool(wi["num_positive_gain"] == 0)
    cons["exact_windows_partial_no_proved_positive"] = bool(ew["positives"] == [])
    out["consistency"] = cons

    # exact rational threshold comparison
    out["exact_threshold"] = {
        "M_current": 12143,
        "M_min_to_beat_baseline_d8": 12721,
        "M_current_above_baseline_pow8": bool(Fraction(12143) > BASELINE ** 8),
        "M_12721_above_baseline_pow8": bool(Fraction(12721) > BASELINE ** 8),
        "M_12144_above_baseline_pow8": bool(Fraction(12144) > BASELINE ** 8),
    }
    with open(os.path.join(HERE, "output_verify.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("M loaded =", n, "distinct =", out["distinct_points"], "range_ok =", out["range_ok"])
    print("sha256 seed file =", out["sha256_seed_file"])
    print("sha256 canonical =", out["sha256_canonical_sorted_points"])
    print("method A (bigint bitmask):", out["method_a_bigint_bitmask"])
    print("method B (direct Chebyshev):", out["method_b_direct_cyclic_chebyshev"])
    print("two-method zero-conflict:", out["two_method_zero_conflict"])
    print("consistency:", all(cons.values()), {k: v for k, v in cons.items() if not v})
    print("threshold:", out["exact_threshold"])
    ok = out["two_method_zero_conflict"] and all(cons.values()) and out["range_ok"] and out["distinct_points"] == n
    print("ALL_CHECKS_PASS =", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
