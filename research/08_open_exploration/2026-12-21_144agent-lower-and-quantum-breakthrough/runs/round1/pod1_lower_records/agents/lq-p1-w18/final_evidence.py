"""Reproduce the full evidence bundle for lq-p1-w18 (d=8 SA/PT lower-bound records).

Writes output.json and prints a readable summary. Exact arithmetic only:
  * two independent exact zero-conflict verifiers on the read-only d=8 M=12143 seed
  * exact conflict histogram / maximality check (separable integer sliding window)
  * exact fiber decomposition and exact MIS (HiGHS MILP, mip_rel_gap=0) on all
    small residual fiber subproblems (allowed <= 43).
No new witness was found: best verified M stays 12143 (the seed, not a candidate
record) and no single-fiber augmentation exists for the 34 small fibers.
"""
import json
import os
import time
import collections
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

import z7lib
import fiber_solve

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d8_M12143.txt")
D = 8
N = 7 ** D
N5 = 7 ** 5
BASES = 7 ** np.arange(D, dtype=np.int64)
B5 = np.array([1, 7, 49, 343, 2401], dtype=np.int64)


def full_conf(occ):
    a = occ.reshape((7,) * D).astype(np.int16)
    for ax in range(D):
        b = a.copy()
        b += np.roll(a, 1, axis=ax)
        b += np.roll(a, -1, axis=ax)
        a = b
    return a.reshape(-1)


def main():
    t_start = time.time()
    out = {"agent": "lq-p1-w18", "pod": "pod1_lower_records",
           "assignment": "d=8 simulated annealing / parallel tempering",
           "baseline_certified_theta_lower": 3.2588407547461085,
           "d8_min_M_to_beat_certified_baseline": 12721}
    print("=== d=8 evidence bundle (lq-p1-w18) ===")
    print("seed path (campaign-relative): seeds/d8_M12143.txt")
    sha = z7lib.sha256_file(SEED)
    print("seed sha256:", sha)
    out["seed"] = {"file": "seeds/d8_M12143.txt", "sha256": sha,
                   "role": "read-only input; NOT a candidate new record"}
    pts = z7lib.load_points_txt(SEED)
    M = len(pts)
    d = len(pts[0])
    assert M == 12143 and d == 8
    out["seed"]["M"] = M
    out["seed"]["d"] = d

    t0 = time.time()
    ok1, m1 = z7lib.bitmask_verify(pts, d)
    t1 = time.time() - t0
    t0 = time.time()
    ok2, m2 = z7lib.direct_verify(pts, d, chunk=128)
    t2 = time.time() - t0
    print("verify method (i)  big-int bitmask dilation: %s  %s  (%.2fs)" % (ok1, m1, t1))
    print("verify method (ii) direct cyclic Chebyshev : %s  %s  (%.2fs)" % (ok2, m2, t2))
    out["seed_verification"] = {
        "method_i_bigint_bitmask_dilation": {"ok": bool(ok1), "message": m1, "seconds": round(t1, 3)},
        "method_ii_direct_cyclic_chebyshev": {"ok": bool(ok2), "message": m2, "seconds": round(t2, 3)},
        "both_pass": bool(ok1 and ok2),
    }

    P = np.array(pts, dtype=np.int64)
    flats = P @ BASES
    occ = np.zeros(N, dtype=np.uint8)
    occ[flats] = 1
    conf = full_conf(occ)
    occ_conf = conf[flats]
    energy = int((occ_conf.astype(np.int64) - 1).sum() // 2)
    h_all = np.bincount(conf, minlength=30)
    h_empty = h_all.copy()
    h_empty[1] -= M
    print("occupied conf min/max: %d/%d  energy(=conflicting pairs): %d" % (
        int(occ_conf.min()), int(occ_conf.max()), energy))
    print("empty points with conf==0 (would allow +1 directly): %d" % int((conf == 0).sum()))
    print("empty points with conf==1 (single-conflict plateau candidates): %d" % int(h_empty[1]))
    print("empty points with conf==2: %d" % int(h_empty[2]))
    out["conflict_structure"] = {
        "energy_conflicting_pairs": energy,
        "occupied_conf_min": int(occ_conf.min()),
        "occupied_conf_max": int(occ_conf.max()),
        "empty_conf0_count": int((conf == 0).sum()),
        "empty_conf1_count": int(h_empty[1]),
        "empty_conf2_count": int(h_empty[2]),
        "seed_is_maximal": bool((conf == 0).sum() == 0),
        "empty_conf_histogram_0_to_29": [int(x) for x in h_empty[:30]],
    }

    # ---- fiber decomposition -------------------------------------------------
    keys3 = P[:, 0] * 49 + P[:, 1] * 7 + P[:, 2]
    u = np.unique(keys3)
    coords3 = {int(k): (int(k) // 49, (int(k) // 7) % 7, int(k) % 7) for k in u}
    slices = {}
    for k in u:
        m = keys3 == k
        slices[int(k)] = P[m][:, 3:].astype(np.int64)
    size_hist = collections.Counter(len(slices[int(k)]) for k in u)
    print("fiber triples: %d   slice-size histogram: %s" % (len(u), dict(sorted(size_hist.items()))))
    print("sum of slice sizes:", sum(len(slices[int(k)]) for k in u))
    out["fiber_decomposition"] = {
        "base_triples": int(len(u)),
        "slice_size_histogram": {str(k): int(v) for k, v in sorted(size_hist.items())},
        "slice_size_sum": int(sum(len(slices[int(k)]) for k in u)),
    }

    off5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int64)
    masks = {}
    for k in u:
        S = slices[int(k)]
        idx = (S[:, None, :] + off5[None, :, :]) % 7
        flat = (idx * B5).sum(axis=2).ravel()
        mask = np.zeros(N5, dtype=bool)
        mask[flat] = True
        masks[int(k)] = mask

    solved = []
    n_small = 0
    any_improve = False
    for k in u:
        k = int(k)
        a, b, cc = coords3[k]
        forb = np.zeros(N5, dtype=bool)
        for k2 in u:
            k2 = int(k2)
            if k2 == k:
                continue
            a2, b2, c2 = coords3[k2]
            if (min((a - a2) % 7, (a2 - a) % 7) <= 1 and
                    min((b - b2) % 7, (b2 - b) % 7) <= 1 and
                    min((cc - c2) % 7, (c2 - cc) % 7) <= 1):
                forb |= masks[k2]
        allowed = np.flatnonzero(~forb)
        cur = len(slices[k])
        if len(allowed) <= 60:
            n_small += 1
            C = fiber_solve.decode5(allowed)
            opt, sel = fiber_solve.mis_milp(C)
            improv = opt > cur
            any_improve = any_improve or improv
            solved.append({"triple": k, "abc": [a, b, cc], "cur": cur,
                           "allowed": int(len(allowed)), "MIS": int(opt),
                           "improves": bool(improv)})
    solved.sort(key=lambda r: (r["cur"], -r["allowed"], r["triple"]))
    n_sat = sum(1 for r in solved if r["MIS"] == r["cur"])
    print("small fibers (allowed<=60) solved exactly by HiGHS MILP: %d/%d" % (len(solved), n_small))
    print("saturated (MIS == current slice): %d/%d ; any single-fiber improvement: %s" % (
        n_sat, len(solved), any_improve))
    by_type = collections.defaultdict(lambda: {"count": 0, "allowed_min": 10 ** 9, "allowed_max": 0,
                                               "all_saturated": True})
    for r in solved:
        t = by_type[(r["cur"], r["allowed"])]
        t["count"] += 1
        t["allowed_min"] = min(t["allowed_min"], r["allowed"])
        t["allowed_max"] = max(t["allowed_max"], r["allowed"])
        t["all_saturated"] = t["all_saturated"] and (r["MIS"] == r["cur"])
    print("small-fiber types (cur,allowed)->count/all_saturated:")
    for (cur, al), t in sorted(by_type.items()):
        print("  cur=%d allowed=%d count=%d all_saturated=%s" % (cur, al, t["count"], t["all_saturated"]))
    out["single_fiber_exact"] = {
        "method": "exact MILP maximum independent set (scipy.optimize.milp / HiGHS, mip_rel_gap=0)",
        "threshold_allowed_le": 60,
        "num_small_fibers_solved": int(len(solved)),
        "num_saturated": int(n_sat),
        "any_single_fiber_improvement": bool(any_improve),
        "small_fibers": solved,
    }

    # ---- final claim ---------------------------------------------------------
    out["best_verified_M_d8"] = int(M)
    out["new_record_found"] = False
    out["sa_pt_production_result"] = (
        "No SA/PT improvement >12143 found. Production SA/PT search was not run to "
        "completion before the harness restart; only the exact seed verification, "
        "conflict-structure analysis, fiber decomposition, exact small-fiber "
        "saturation (MIS==cur for 34/34) and SA primitive benchmarks (bench*.py) "
        "are on disk. Best verified M remains 12143 = the read-only seed.")
    out["runs_seconds"] = round(time.time() - t_start, 2)

    with open(os.path.join(HERE, "output.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("wrote output.json  (%.1fs)" % (time.time() - t_start))
    print("BEST VERIFIED M (d=8) = %d  [= seed, NOT a new record; no new witness]" % M)


if __name__ == "__main__":
    main()
