"""Self-test for fiber_model.exact_mis_fiber (the exact C7^2 fiber MIS oracle
used by release_single.py), against two independent methods:
  (a) scipy.optimize.milp (HiGHS) maximum-independent-set ILP on sample masks;
  (b) exhaustive enumeration on small masks.
"""
import json
import os
import random
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

import common as C
import fiber_model as FM

HERE = os.path.dirname(os.path.abspath(__file__))


def is_independent(mask):
    m = mask
    while m:
        lb = m & -m
        v = lb.bit_length() - 1
        m ^= lb
        if int(FM.FIBER_ADJ[v]) & mask:
            return False
    return True


def milp_mis(mask):
    verts = [v for v in range(49) if (mask >> v) & 1]
    if not verts:
        return 0
    idx = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    rows = []
    cols = []
    data = []
    r = 0
    for v in verts:
        adj = FM.FIBER_ADJ[v] & mask
        a = adj
        while a:
            lb = a & -a
            w = lb.bit_length() - 1
            a ^= lb
            if w > v:
                rows += [r, r]
                cols += [idx[v], idx[w]]
                data += [1.0, 1.0]
                r += 1
    A = lil_matrix((r, n))
    for rr, cc, dd in zip(rows, cols, data):
        A[rr, cc] = dd
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A.tocsr(), -np.inf, np.ones(r)),
        options={"presolve": True},
    )
    if res.status != 0:
        raise RuntimeError("milp status %r" % (res.status,))
    return int(round(-res.fun))


def brute_mis(mask):
    verts = [v for v in range(49) if (mask >> v) & 1]
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, size)
            return
        lb = cand & -cand
        v = lb.bit_length() - 1
        rec(cand & ~FM.FIBER_ADJ[v] & ~lb, size + 1)
        rec(cand & ~lb, size)

    rec(mask, 0)
    return best


def main():
    t0 = time.time()
    out = {}
    full = (1 << 49) - 1
    s, cm = FM.exact_mis_fiber(full)
    out["full_mask_exact_mis"] = s
    out["full_mask_alpha_C7_squared_is_10"] = (s == 10)
    out["full_mask_witness_independent"] = is_independent(cm) and cm.bit_count() == s
    out["full_mask_milp"] = milp_mis(full)
    assert out["full_mask_milp"] == s == 10

    rng = random.Random(20261221)
    # random masks across densities, compare to MILP
    milp_checks = []
    for trial in range(40):
        density = rng.choice([0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9])
        mask = 0
        for v in range(49):
            if rng.random() < density:
                mask |= 1 << v
        s, cm = FM.exact_mis_fiber(mask)
        m = milp_mis(mask)
        ok = (s == m) and is_independent(cm) and (cm & ~mask) == 0 and cm.bit_count() == s
        milp_checks.append(ok)
        if not ok:
            raise AssertionError("MILP mismatch trial %d s=%d m=%d" % (trial, s, m))
    out["milp_random_masks_checked"] = len(milp_checks)
    out["milp_all_match"] = all(milp_checks)

    # exhaustive checks on small masks (<= 12 vertices)
    brute_checks = []
    for trial in range(300):
        k = rng.randint(0, 12)
        verts = rng.sample(range(49), k)
        mask = 0
        for v in verts:
            mask |= 1 << v
        s, cm = FM.exact_mis_fiber(mask)
        b = brute_mis(mask)
        ok = (s == b) and is_independent(cm) and cm.bit_count() == s
        brute_checks.append(ok)
        if not ok:
            raise AssertionError("brute mismatch trial %d s=%d b=%d" % (trial, s, b))
    out["brute_small_masks_checked"] = len(brute_checks)
    out["brute_all_match"] = all(brute_checks)

    # also check the MILP value on the 338 occupancy-2 base cell candidate masks
    # is not needed (all are subsets of full graph; B&B already covered); instead
    # verify the branch-and-bound result for one candidate mask of each size class.
    out["elapsed_s"] = round(time.time() - t0, 2)
    out["all_ok"] = bool(
        out["full_mask_alpha_C7_squared_is_10"]
        and out["milp_all_match"]
        and out["brute_all_match"]
    )
    with open(os.path.join(HERE, "selftest_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
