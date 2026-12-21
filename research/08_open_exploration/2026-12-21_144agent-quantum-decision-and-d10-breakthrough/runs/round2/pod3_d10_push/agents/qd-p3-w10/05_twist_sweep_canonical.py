#!/usr/bin/env python3
"""Round-2 step 5: coordinate-unit / signed-permutation / general layer-mixing
twist sweep on the 134753 canonical-PS witness.

Families (all exact integer / numpy-bool arithmetic):
 1. global diagonal unit scalings of the second layer (7776) and first layer
    (7776).
 2. single-class signed coordinate permutations y -> signed_perm(y): all
    3840 signed permutations per class (9 classes).  On the 32 isolated
    outer layers (class C2, fibre = I) ALL signed permutations preserve
    independence because they are isometries of C7^5 and there are no cross
    edges; on every other class only the identity preserves.
 3. single-class diagonal unit scalings (random sample 120 per class).
 4. concrete general linear/monomial maps mixing layers on the full 134753
    set (materialised exact bitset check): only isometries (identity,
    coordinate permutations) preserve; all shears/unit monomials/random GL
    fail and first conflicts are recorded.
 5. one random dual phase twist on the 32 isolated dual layers (should be
    independent and addable 0).

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_twist_sweep_canonical.py
"""
import itertools
import json
import random
import time
from pathlib import Path

import numpy as np

import r2data
import common
import gtlib as G

HERE = Path(__file__).resolve().parent
P5 = 16807
POW7 = np.array([1, 7, 49, 343, 2401], dtype=np.int64)


def arr_from_pts(pts):
    pts = np.asarray(pts, dtype=np.int64)
    if len(pts) == 0:
        return np.zeros((7,) * 5, dtype=bool)
    idx = pts @ POW7
    flat = np.zeros(P5, dtype=bool)
    flat[idx] = True
    return flat.reshape((7,) * 5)


def box_of(a):
    out = a
    for axis in range(5):
        out = out | np.roll(out, 1, axis=axis) | np.roll(out, -1, axis=axis)
    return out


def class_points(res):
    return {n: np.array(sorted(res["cls_fib"][n]), dtype=np.int64) for n in res["names"]}


def check_edge_arrays(res, arrs):
    for (a, b) in res["edge_pairs"]:
        if bool((box_of(arrs[a]) & arrs[b]).any()):
            return False
    return True


def global_diagonal_scan(res, cpts):
    names = res["names"]
    sizes = {n: len(res["cls_fib"][n]) for n in names}
    big = max(names, key=lambda n: sizes[n])
    big_pts = cpts[big]
    pres = []
    filter_pass = 0
    for u in itertools.product(range(1, 7), repeat=5):
        uvec = np.array(u, dtype=np.int64)
        a = arr_from_pts((big_pts * uvec) % 7)
        if int((box_of(a) & a).sum()) != len(big_pts):
            continue
        filter_pass += 1
        arrs = {n: arr_from_pts((cpts[n] * uvec) % 7) for n in names}
        if check_edge_arrays(res, arrs):
            pres.append(list(u))
    return pres, filter_pass


def single_class_monomial_scan(res, cpts):
    names = res["names"]
    arrs0 = {n: arr_from_pts(cpts[n]) for n in names}
    edges = res["edge_pairs"]
    out = {}
    for c in names:
        cnt = 0
        same = 0
        orig = arrs0[c]
        inc_edges = [(a, b) for (a, b) in edges if a == c or b == c]
        distinct_sets = set()
        nontriv_examples = []
        for perm in itertools.permutations(range(5)):
            perm_arr = np.array(perm)
            for signs in itertools.product((-1, 1), repeat=5):
                svec = np.array(signs, dtype=np.int64)
                newpts = (cpts[c][:, perm_arr] * svec) % 7
                na = arr_from_pts(newpts)
                if np.array_equal(na, orig):
                    same += 1
                    continue
                if not inc_edges:
                    cnt += 1
                    if len(nontriv_examples) < 3:
                        nontriv_examples.append({"perm": list(perm), "signs": list(signs)})
                    continue
                ok = True
                for (a, b) in inc_edges:
                    if a == c:
                        if bool((box_of(na) & arrs0[b]).any()):
                            ok = False
                            break
                    else:
                        if bool((box_of(arrs0[a]) & na).any()):
                            ok = False
                            break
                if ok:
                    cnt += 1
                    if len(nontriv_examples) < 3:
                        nontriv_examples.append({"perm": list(perm), "signs": list(signs)})
        out[c] = {"nontrivial_preserving": cnt, "same_as_original": same,
                  "has_cross_edges": bool(inc_edges), "examples": nontriv_examples}
        print(f"  single-class signed perms {c}: same_as_orig={same} nontrivial={cnt} edges={bool(inc_edges)}")
    return out


def full_check(tpts, NB):
    fib = r2data.fibres_over(tpts, outer=0)
    fbits, Fbits = {}, {}
    for x, ys in fib.items():
        fb = 0
        F = 0
        for y in ys:
            fb |= 1 << G.enc(y)
            F |= NB[G.enc(y)]
        fbits[x] = fb
        Fbits[x] = F
    ok, conf = G.check_independent(fib, NB, Fbits, fbits, return_conflict=True)
    add = None
    if ok:
        forb = G.forbidden_by_x(fib, NB, Fbits)
        add = sum(int((G.FULL ^ forb[q]).bit_count()) for q in range(G.P5))
    return ok, add, conf, fib, Fbits


def main():
    t0 = time.time()
    w, pts = r2data.load_witness()
    fib_x = r2data.fibres_over(pts, outer=0)
    fib_y = r2data.fibres_over(pts, outer=1)
    res_x = common.analyse(fib_x, verbose=False)
    res_y = common.analyse(fib_y, verbose=False)
    cpts_x = class_points(res_x)
    cpts_y = class_points(res_y)
    out = {"M": len(pts)}

    # 1. global diagonal units
    print("[1] global diagonal units")
    t1 = time.time()
    pres_y, filt_y = global_diagonal_scan(res_x, cpts_x)
    print("  y-layer units preserving:", len(pres_y), "filter pass", filt_y,
          "sec", round(time.time() - t1, 1))
    t1 = time.time()
    pres_x, filt_x = global_diagonal_scan(res_y, cpts_y)
    print("  x-layer units preserving:", len(pres_x), "filter pass", filt_x,
          "sec", round(time.time() - t1, 1))
    out["global_diagonal_units"] = {
        "y_layer": {"total": 7776, "filter_pass": filt_y, "preserving_count": len(pres_y),
                    "preserving": pres_y, "all_pm1": all(all(v in (1, 6) for v in u) for u in pres_y)},
        "x_layer": {"total": 7776, "filter_pass": filt_x, "preserving_count": len(pres_x),
                    "preserving": pres_x, "all_pm1": all(all(v in (1, 6) for v in u) for u in pres_x)},
    }

    # 2. single-class signed permutations
    print("[2] single-class signed permutations")
    t1 = time.time()
    mono_x = single_class_monomial_scan(res_x, cpts_x)
    out["single_class_signed_permutations"] = {
        "primal_x_classes": mono_x,
    }
    # also dual orientation for C2-like classes
    t2 = time.time()
    mono_y = single_class_monomial_scan(res_y, cpts_y)
    out["single_class_signed_permutations"]["dual_y_classes"] = mono_y
    print("  sec", round(time.time() - t1, 1), round(time.time() - t2, 1))

    # 3. single-class diagonal units sampled
    print("[3] single-class diagonal units sampled")
    rng = random.Random(2026122103)
    single_unit = {}
    for c in res_x["names"]:
        tested = {(1, 1, 1, 1, 1)}
        while len(tested) < 120:
            tested.add(tuple(rng.randrange(1, 7) for _ in range(5)))
        pres = []
        same = 0
        inc_edges = [(a, b) for (a, b) in res_x["edge_pairs"] if a == c or b == c]
        orig = arr_from_pts(cpts_x[c])
        for u in tested:
            uvec = np.array(u, dtype=np.int64)
            na = arr_from_pts((cpts_x[c] * uvec) % 7)
            if np.array_equal(na, orig):
                same += 1
                continue
            if not inc_edges:
                # isolated class: any independent transformed fibre works
                if int((box_of(na) & na).sum()) == len(cpts_x[c]):
                    pres.append(list(u))
                continue
            ok = True
            for (a, b) in inc_edges:
                if a == c:
                    if bool((box_of(na) & arr_from_pts(cpts_x[b])).any()):
                        ok = False
                        break
                else:
                    if bool((box_of(arr_from_pts(cpts_x[a])) & na).any()):
                        ok = False
                        break
            if ok:
                pres.append(list(u))
        single_unit[c] = {"tested": len(tested), "nontrivial_preserving": len(pres),
                          "examples": pres[:5]}
        print("  ", c, "nontrivial preserving", len(pres), "/", len(tested))
    out["single_class_diagonal_units_sampled"] = single_unit

    # 4. general linear/monomial maps
    print("[4] general linear/monomial maps")
    NB = G.build_nb()
    arr_pts = np.array(pts, dtype=np.int64)
    I10 = [[1 if i == j else 0 for j in range(10)] for i in range(10)]
    rng2 = random.Random(7)
    tests = []

    def add(name, M):
        tests.append((name, M))

    add("identity", I10)
    P = [row[:] for row in I10]
    P[0][0] = P[5][5] = 0
    P[0][5] = P[5][0] = 1
    add("swap_x0_y0", P)
    perm = list(range(10))
    rng2.shuffle(perm)
    add("random_coord_perm", [[1 if j == perm[i] else 0 for j in range(10)] for i in range(10)])
    for lam in (1, 2):
        M = [row[:] for row in I10]
        M[5][0] = lam
        add(f"y0+={lam}x0", M)
        M = [row[:] for row in I10]
        M[0][5] = lam
        add(f"x0+={lam}y0", M)
    M = [row[:] for row in I10]
    for i in range(5):
        M[i][5 + i] = 1
    add("x+=y_block", M)
    M = [row[:] for row in I10]
    for i in range(5):
        M[5 + i][i] = 1
    add("y+=x_block", M)
    for t in range(3):
        M = [row[:] for row in I10]
        for _ in range(2):
            i = rng2.randrange(5)
            j = 5 + rng2.randrange(5)
            if rng2.randrange(2):
                M[i][j] = rng2.randrange(1, 7)
            else:
                M[j][i] = rng2.randrange(1, 7)
        add(f"random_shear_{t}", M)
    for t in range(3):
        perm = list(range(10))
        rng2.shuffle(perm)
        signs = [rng2.choice([1, 2, 3, 4, 5, 6]) for _ in range(10)]
        M = [[0] * 10 for _ in range(10)]
        for i in range(10):
            M[i][perm[i]] = signs[i]
        add(f"random_monomial_units_{t}", M)
    for t in range(2):
        M = [[rng2.randrange(7) for _ in range(10)] for _ in range(10)]
        add(f"random_GL_candidate_{t}", M)

    linres = []
    t1 = time.time()
    for name, M in tests:
        Mnp = np.array(M, dtype=np.int64)
        tarr = (arr_pts @ Mnp.T) % 7
        # check bijective on points (distinct count)
        tlist = [tuple(int(v) for v in row) for row in tarr.tolist()]
        if len(set(tlist)) != 134753:
            linres.append({"name": name, "bijective_on_S": False})
            continue
        ok, addc, conf, fib, Fbits = full_check(tlist, NB)
        cr = str(conf[0]) if (not ok and conf) else None
        linres.append({"name": name, "independent": bool(ok), "addable": addc,
                       "first_conflict": cr})
        print(f"  {name}: independent={ok} addable={addc}")
    out["general_linear_maps"] = {
        "count": len(tests),
        "independent_count": sum(1 for r in linres if r.get("independent")),
        "results": linres, "seconds": round(time.time() - t1, 1),
    }

    # 5. dual isolated-layer phase twist (32 isolated y-layers)
    print("[5] dual isolated-layer random phase twist")
    edge_nodes = set()
    for (a, b), pairs in res_y["edge_pairs"].items():
        for u, v in pairs:
            edge_nodes.add(u)
            edge_nodes.add(v)
    iso_y = [y for y in fib_y if y not in edge_nodes]
    phi = {y: tuple(rng.randrange(7) for _ in range(5)) for y in iso_y}
    tlist = []
    for p in pts:
        y = tuple(p[5:])
        if y in phi:
            s = phi[y]
            tlist.append(tuple((p[i] + s[i]) % 7 for i in range(5)) + y)
        else:
            tlist.append(p)
    ok, addc, conf, fib, Fbits = full_check(tlist, NB)
    out["dual_isolated_phase_twist"] = {
        "isolated_y_layers": len(iso_y), "independent": bool(ok), "addable": addc,
        "differs_from_base": set(tlist) != set(pts),
    }
    print("  dual isolated phase twist:", out["dual_isolated_phase_twist"])

    out["seconds"] = round(time.time() - t0, 1)
    with open(HERE / "05_twist_sweep_canonical.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote 05_twist_sweep_canonical.json; total seconds", out["seconds"])


if __name__ == "__main__":
    main()
