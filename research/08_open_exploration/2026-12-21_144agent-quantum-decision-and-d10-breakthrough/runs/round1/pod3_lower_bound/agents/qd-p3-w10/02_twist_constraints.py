#!/usr/bin/env python3
"""Step 2: exact constraint analysis for layer-twists (x, y) -> (x, y + phi(x))
of the w07 Gao d=10 set (size 134705).

For every pair of confusable x-support points (x, x') (x' in x + {-1,0,1}^5),
independence of the twisted set is equivalent to
    phi(x') - phi(x) not in D[x, x']
where D[x,x'] = {c - c' + b : c in fibre(x), c' in fibre(x'), b in {-1,0,1}^5}.
D depends only on the fibre TYPES of x and x' (fibres are constant on the
support classes B, R, PV, X0, XH, XV).  We compute all D sets exactly with
numpy 5-axis rolls (integer mod 7, no floating point), report the allowed
shift sets, and count constraint edges between support classes.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_twist_constraints.py
"""
import json
import time
from pathlib import Path

import numpy as np

import gtlib as G

HERE = Path(__file__).resolve().parent


def load_support_classes():
    with open(HERE / "input_gadget_w07.json", "r", encoding="utf-8") as f:
        g = json.load(f)
    tup = lambda L: [tuple(p) for p in L]
    I = tup(g["I"])
    R = tup(g["R"])
    PH = tup(g["P_H"])
    PV = tup(g["P_V"])
    X0 = tup(g["X0"])
    XH = tup(g["XH"])
    XV = tup(g["XV"])
    Rset = set(R)
    B = [p for p in I if p not in Rset]
    # support x classes and their fibres (after merging blocks that share x)
    classes = {
        "B": (set(B), set(B)),
        "R": (set(R) | set(PH), set(X0) | set(XH)),
        "PV": (set(PV), set(XV)),
        "X0": (set(X0), set(R)),
        "XH": (set(XH), set(PV)),
        "XV": (set(XV), set(R)),
    }
    return classes


def arr_of(points):
    a = np.zeros((7, 7, 7, 7, 7), dtype=bool)
    for p in points:
        a[tuple(p)] = True
    return a


def box_of(a):
    out = a.copy()
    for axis in range(5):
        out = out | np.roll(out, 1, axis=axis) | np.roll(out, -1, axis=axis)
    return out


def transl(a, shift):
    out = a
    for axis in range(5):
        s = int(shift[axis]) % 7
        if s:
            out = np.roll(out, s, axis=axis)
    return out


def main():
    t0 = time.time()
    classes = load_support_classes()
    names = list(classes.keys())
    sets_x = {n: classes[n][0] for n in names}
    sets_y = {n: classes[n][1] for n in names}
    print({n: (len(sets_x[n]), len(sets_y[n])) for n in names})

    # constraint pair types (symmetric): derived from the block cross-separation
    # list of w07: second-coordinate-only separation pairs.
    pairs = [("B", "R"), ("B", "X0"), ("B", "XH"), ("B", "XV"),
             ("R", "PV"), ("R", "XH"), ("PV", "XV")]
    # (B,PV): first-only (no constraint); (R,X0),(R,XV): first-only;
    # (X0,XH),(X0,XV),(XH,XV): first-only.  Verify all confusable pairs are
    # covered by the list below.

    # Fbits (set of points confusable to fibre y of class) as bool array, and
    # NB as bool arrays for x-support confusability checks.
    Fbox_y = {n: box_of(arr_of(sets_y[n])) for n in names}
    # x-neighbourhood union for each class
    NB_x = {n: box_of(arr_of(sets_x[n])) for n in names}

    # Number of confusable x-pairs between class pairs (exact)
    edge_counts = {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            # x in class a with confusable x' in class b
            A = arr_of(sets_x[a]) & NB_x[b]
            cnt = int(A.sum())
            edge_counts[(a, b)] = cnt
    print("confusable x-pair counts by class pair:")
    for k, v in edge_counts.items():
        print("  ", k, v)

    # D sets for the constraint pairs and also for all pairs (diagnostic)
    D_info = {}
    allowed_info = {}
    for (a, b) in pairs:
        # D[a,b] = union_{c' in fib(b)} (Fbox_y[a] shifted by -c')
        D = np.zeros((7, 7, 7, 7, 7), dtype=bool)
        for cp in sets_y[b]:
            sh = tuple((-x) % 7 for x in cp)
            D |= transl(Fbox_y[a], sh)
        allowed = ~D
        D_info[(a, b)] = D
        allowed_info[(a, b)] = allowed
        # list allowed shifts
        idx = np.argwhere(allowed)
        allowed_list = [tuple(int(v) for v in row) for row in idx]
        # equivalently D size
        print(f"pair ({a},{b}): |D|={int(D.sum())} |allowed|={int(allowed.sum())}")
        if len(allowed_list) <= 40:
            print("    allowed:", allowed_list)
        else:
            print("    allowed first 20:", allowed_list[:20])
        # also check symmetry: allowed(b,a) should be -allowed(a,b)
    # verify antisymmetry D(b,a) = -D(a,b)
    for (a, b) in pairs:
        Db = np.zeros((7, 7, 7, 7, 7), dtype=bool)
        for cp in sets_y[a]:
            sh = tuple((-x) % 7 for x in cp)
            Db |= transl(Fbox_y[b], sh)
        negD = np.zeros_like(D_info[(a, b)])
        for sh in np.argwhere(D_info[(a, b)]):
            negD[tuple((-int(v)) % 7 for v in sh)] = True
        assert np.array_equal(Db, negD), (a, b)
    print("antisymmetry D(b,a) = -D(a,b) verified for all constraint pairs")

    # Graph structure: for each pair, allowed differences.
    # Solve a simple consistency check: does phi=0 work (yes, baseline);
    # does phi linear A x work for some matrices?  We test directly later.
    # Also determine connected components forced if allowed == {0}.
    # Check which constraint pairs have allowed == {0}
    forced = []
    for (a, b) in pairs:
        al = allowed_info[(a, b)]
        if int(al.sum()) == 1 and bool(al[(0, 0, 0, 0, 0)]):
            forced.append((a, b))
    print("pairs with allowed == {0}:", forced)

    # Save results
    out = {
        "constraint_pairs": pairs,
        "allowed_counts": {f"{a}-{b}": int(allowed_info[(a, b)].sum()) for (a, b) in pairs},
        "edge_counts_by_class_pair": {f"{a}-{b}": int(v) for (a, b), v in edge_counts.items()},
        "forced_zero_pairs": forced,
        "allowed_lists": {f"{a}-{b}": [list(map(int, row)) for row in np.argwhere(allowed_info[(a, b)])]
                          if int(allowed_info[(a, b)].sum()) <= 200 else None for (a, b) in pairs},
        "seconds": round(time.time() - t0, 2),
    }
    with open(HERE / "02_twist_constraints.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)

    # Save allowed sets as compact npy for later scripts
    np.savez(HERE / "02_allowed_sets.npz",
             **{f"allowed_{a}_{b}": allowed_info[(a, b)] for (a, b) in pairs},
             **{f"edge_{a}_{b}": (arr_of(sets_x[a]) & NB_x[b]) for (a, b) in edge_counts})
    print("wrote 02_twist_constraints.json / 02_allowed_sets.npz; seconds", out["seconds"])


if __name__ == "__main__":
    main()
