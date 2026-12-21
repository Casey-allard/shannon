"""Small independent self-test of the d=6 MIS oracles used by the release
scripts: d6_fiber.exact_mis_fiber (single C7^2 fiber, 49 vertices) and
d6_multicell.exact_mis_combined (two adjacent fibers, 98 bits), against
exhaustive subset enumeration on small active sets and (for the single fiber)
the known alpha(C7^2)=10."""
import json
import os
import random
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

import d6_fiber as F
import d6_multicell as MC

HERE = os.path.dirname(os.path.abspath(__file__))


def indep_single(mask):
    m = mask
    while m:
        lb = m & -m
        v = lb.bit_length() - 1
        m ^= lb
        if F.FIBER_ADJ[v] & mask:
            return False
    return True


def brute_single(mask):
    verts = [v for v in range(49) if (mask >> v) & 1]
    best = 0
    for s in range(1 << len(verts)):
        chosen = 0
        ok = True
        for i, v in enumerate(verts):
            if (s >> i) & 1:
                if F.FIBER_ADJ[v] & chosen:
                    ok = False
                    break
                chosen |= 1 << v
        if ok and chosen.bit_count() > best:
            best = chosen.bit_count()
    return best


def brute_comb(mask):
    # exhaustive over active vertices (kept <= 14 by caller)
    adj = [0] * 98
    for f in range(49):
        adj[f] = F.FIBER_ADJ[f] | (F.FIBER_NB_MASK[f] << 49)
        adj[49 + f] = (F.FIBER_ADJ[f] << 49) | F.FIBER_NB_MASK[f]
    verts = []
    m = mask
    while m:
        lb = m & -m
        verts.append(lb.bit_length() - 1)
        m ^= lb
    best = 0
    for s in range(1 << len(verts)):
        chosen = 0
        ok = True
        for i, v in enumerate(verts):
            if (s >> i) & 1:
                if adj[v] & chosen:
                    ok = False
                    break
                chosen |= 1 << v
        if ok and chosen.bit_count() > best:
            best = chosen.bit_count()
    return best


def main():
    t0 = time.time()
    out = {}
    # full single fiber
    s, cm = F.exact_mis_fiber(F.FULL)
    out["full_single_fiber"] = {"value": s, "alpha_C7sq_is_10": s == 10,
                                "chosen_independent": indep_single(cm) and cm.bit_count() == s}
    rng = random.Random(20261221)
    ok_small = 0
    for _ in range(80):
        verts = rng.sample(range(49), rng.randint(0, 13))
        mask = 0
        for v in verts:
            mask |= 1 << v
        s, cm = F.exact_mis_fiber(mask)
        b = brute_single(mask)
        assert s == b and indep_single(cm) and cm.bit_count() == s and (cm & ~mask) == 0
        ok_small += 1
    out["single_fiber_small_vs_exhaustive_ok"] = ok_small

    # combined 2-cell: exhaustive on small active sets
    ok_comb = 0
    for _ in range(80):
        ka = rng.randint(0, 6)
        kb = rng.randint(0, 6)
        va = rng.sample(range(49), ka)
        vb = rng.sample(range(49), kb)
        mask = 0
        for v in va:
            mask |= 1 << v
        for v in vb:
            mask |= 1 << (49 + v)
        s, cm = MC.exact_mis_combined(mask)
        b = brute_comb(mask)
        assert s == b and (cm & ~mask) == 0 and cm.bit_count() == s
        # verify independence of chosen under 98-bit adjacency
        chosen = cm
        adj = [0] * 98
        for f in range(49):
            adj[f] = F.FIBER_ADJ[f] | (F.FIBER_NB_MASK[f] << 49)
            adj[49 + f] = (F.FIBER_ADJ[f] << 49) | F.FIBER_NB_MASK[f]
        c = chosen
        good = True
        while c:
            lb = c & -c
            v = lb.bit_length() - 1
            c ^= lb
            if adj[v] & c:
                good = False
                break
        assert good
        ok_comb += 1
    out["combined_small_vs_exhaustive_ok"] = ok_comb

    # a few medium combined instances vs HiGHS MILP
    def milp_comb(mask):
        verts = []
        m = mask
        while m:
            lb = m & -m
            verts.append(lb.bit_length() - 1)
            m ^= lb
        if not verts:
            return 0
        idx = {v: i for i, v in enumerate(verts)}
        adj = [0] * 98
        for f in range(49):
            adj[f] = F.FIBER_ADJ[f] | (F.FIBER_NB_MASK[f] << 49)
            adj[49 + f] = (F.FIBER_ADJ[f] << 49) | F.FIBER_NB_MASK[f]
        rows, cols, data = [], [], []
        r = 0
        for v in verts:
            a = adj[v] & mask
            while a:
                lb = a & -a
                w = lb.bit_length() - 1
                a ^= lb
                if w > v:
                    rows += [r, r]
                    cols += [idx[v], idx[w]]
                    data += [1.0, 1.0]
                    r += 1
        A = lil_matrix((r, len(verts)))
        for rr, cc, dd in zip(rows, cols, data):
            A[rr, cc] = dd
        res = milp(c=-np.ones(len(verts)), integrality=np.ones(len(verts)),
                   bounds=Bounds(0, 1),
                   constraints=LinearConstraint(A.tocsr(), -np.inf, np.ones(r)),
                   options={"presolve": True})
        assert res.status == 0, res.status
        return int(round(-res.fun))

    milp_ok = 0
    for _ in range(12):
        ka = rng.randint(3, 12)
        kb = rng.randint(3, 12)
        va = rng.sample(range(49), ka)
        vb = rng.sample(range(49), kb)
        mask = 0
        for v in va:
            mask |= 1 << v
        for v in vb:
            mask |= 1 << (49 + v)
        s, _ = MC.exact_mis_combined(mask)
        mm = milp_comb(mask)
        assert s == mm, (s, mm)
        milp_ok += 1
    out["combined_medium_vs_highs_milp_ok"] = milp_ok
    out["elapsed_s"] = round(time.time() - t0, 2)
    out["all_ok"] = True
    with open(os.path.join(HERE, "outputs", "mis_selftest_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
