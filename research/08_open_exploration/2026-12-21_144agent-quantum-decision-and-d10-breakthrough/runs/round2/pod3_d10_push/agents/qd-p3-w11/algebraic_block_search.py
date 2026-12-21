#!/usr/bin/env python3
"""Algebraic maximum-weight block-family search in the w07 gadget pool.

A 'block' is a Cartesian product A x C of independent sets A,C subset Z7^5.
A family of blocks is independent (block lemma) iff every block is a product
of independent sets and every two blocks (A,C),(A',C') are cross-independent
in at least one coordinate:
    cross(A,A')  or  cross(C,C').
The union size is sum |A|*|C|.  We maximize this over all subsets of candidate
blocks drawn from the natural gadget factor pool using an exact MILP
(scipy.optimize.milp / HiGHS).
"""
import json, sys, itertools, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm

AG = Path(__file__).resolve().parent


def main():
    m = bm.BlockModel(with_f=False)
    g = bm.load_gadget()
    I = [tuple(p) for p in g["I"]]
    R = [tuple(p) for p in g["R"]]
    Q = [tuple(p) for p in g["P_V"]]
    PH = [tuple(p) for p in g["P_H"]]
    PV = [tuple(p) for p in g["P_V"]]
    Rs = set(R)
    B = [p for p in I if p not in Rs]
    X = [tuple(p) for p in g["X"]]
    X0 = [tuple(p) for p in g["X0"]]
    XH = [tuple(p) for p in g["XH"]]
    XV = [tuple(p) for p in g["XV"]]
    sets = {
        "B": B, "R": R, "Q": Q, "PH": PH, "PV": PV,
        "X0": X0, "XH": XH, "XV": XV, "I": I, "X": X,
    }
    keys = {k: bm.keys5(v) for k, v in sets.items()}
    member = {}
    for k, kk in keys.items():
        a = np.zeros(bm.N5, dtype=bool)
        a[kk] = True
        member[k] = a
    # neighbor indicator of each set
    nmask = {k: bm.box5(v).astype(np.int64) > 0 for k, v in sets.items()}
    names = list(sets.keys())
    indep = {}
    for k in names:
        # independent iff each point's box count is 1
        fk = bm.box5(sets[k])
        indep[k] = bool((fk[keys[k]] == 1).all())
    print("set sizes/independence:", {k: (len(sets[k]), indep[k]) for k in names})
    cross = {}
    for a in names:
        for b in names:
            # cross(A,B): no point of B lies in N(A)
            cross[(a, b)] = bool((nmask[a] & member[b]).sum() == 0)
    print("cross-independence matrix (rows A, cols B):")
    for a in names:
        print(f"{a:>3}", " ".join("1" if cross[(a, b)] else "." for b in names))
    indep_names = [k for k in names if indep[k]]
    # candidate blocks: all ordered pairs of independent sets with nonzero size
    blocks = []
    for a in indep_names:
        for c in indep_names:
            blocks.append((a, c, len(sets[a]) * len(sets[c])))
    # deduplicate identical (A,C) by name pair already unique
    nb = len(blocks)
    print("candidate blocks", nb)
    try:
        from scipy.optimize import milp, LinearConstraint, Bounds
        import scipy.sparse as sp
        weights = np.array([-w for (_, _, w) in blocks], dtype=float)
        rows = []
        cols = []
        rhs = []
        r = 0
        # incompatibility constraints x_b + x_c <= 1
        for i in range(nb):
            a1, c1, _ = blocks[i]
            for j in range(i + 1, nb):
                a2, c2, _ = blocks[j]
                if not (cross[(a1, a2)] or cross[(c1, c2)]):
                    rows += [r, r]
                    cols += [i, j]
                    rhs.append(1.0)
                    r += 1
        A = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, nb)).tocsr()
        print("incompatibility constraints", r)
        res = milp(c=weights, integrality=np.ones(nb), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(A, -np.inf, np.array(rhs)),
                   options={"time_limit": 120.0, "mip_rel_gap": 0.0, "disp": False})
        print("milp status", res.status, res.message, "fun", res.fun)
        x = np.round(res.x).astype(int)
        chosen = [i for i in range(nb) if x[i] == 1]
        total = sum(blocks[i][2] for i in chosen)
        sol_blocks = [{"A": blocks[i][0], "C": blocks[i][1], "size": blocks[i][2]} for i in chosen]
        print("OPTIMAL total", total, "blocks", sol_blocks)
    except Exception as e:
        print("MILP failed", repr(e))
        sol_blocks = []
        total = None
    # also evaluate explicit known 7-block family
    known = [("B", "B"), ("R", "X0"), ("PH", "XH"), ("PV", "XV"), ("X0", "R"), ("XH", "PV"), ("XV", "PH")]
    kt = sum(len(sets[a]) * len(sets[c]) for a, c in known)
    ok = all(cross[(a, c)] for i, (a, c) in enumerate(known) for (a2, c2) in known[i + 1:]
             if not (cross[(a, a2)] or cross[(c, c2)]))
    print("known 7-block family total", kt, "compatible", ok)
    out = {
        "pool_sizes": {k: len(v) for k, v in sets.items()},
        "independent": indep,
        "cross_independence": {f"{a},{b}": cross[(a, b)] for a in names for b in names},
        "known_family_total": kt,
        "milp": {"status": int(res.status) if 'res' in dir() else None,
                 "message": str(res.message) if 'res' in dir() else None,
                 "optimal_total": int(total) if total is not None else None,
                 "selected_blocks": sol_blocks,
                 "candidate_blocks": nb},
        "baseline_M": 134705,
        "exceeds_seed": bool(total is not None and total > 134705),
    }
    with open(AG / "algebraic_block_search.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print("exceeds seed:", out["exceeds_seed"])


if __name__ == "__main__":
    main()
