#!/usr/bin/env python3
"""Step 5: exact twist sweep on the w07 Gao d=10 set (M=134705).

Families tested (all with exact integer/numpy-bool arithmetic):
  1. global diagonal unit scalings of the second layer: y_i -> u_i y_i,
     u in (Z7*)^5 (7776 maps) and of the first layer (7776 maps).
  2. single outer-class monomial deviations y -> signed-permutation(y)
     (|S5| * 2^5 = 3840 maps per class; 6 classes), i.e. layer-dependent
     coordinate permutations and sign flips; global versions are isometries
     and preserve independence trivially.
  3. single-class diagonal unit scalings (random sample).
  4. concrete general linear/monomial maps mixing the two layers:
     shears (x + B y, y + A x), swaps, random GL(10,7) samples, random
     monomial maps with units 2..6, plus coordinate-permutation positive
     controls.  Each is materialised (134705 points) and checked with the
     exact bitset fibre checker; first conflict pair is recorded for breaks.
  5. pure Cartesian product I x I (367^2 = 134689): sample nonlinear fibre
     twists (x, y+phi(x)), independence check and cavity (addable) count.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_twist_sweep.py
"""
import importlib
import itertools
import json
import random
import time
from pathlib import Path

import numpy as np

import gao_data
import gtlib as G

common = importlib.import_module("02_common")
HERE = Path(__file__).resolve().parent
P5 = 16807
POW7 = np.array([1, 7, 49, 343, 2401], dtype=np.int64)


def arr_from_pts(pts):
    pts = np.asarray(pts, dtype=np.int64)
    if len(pts) == 0:
        return np.zeros((7, 7, 7, 7, 7), dtype=bool)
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


def transform_pts(pts, mat, shift=None):
    """pts (n,5) integer; mat (5,5) integer mod 7; output pts @ mat.T mod 7."""
    out = (pts @ np.asarray(mat, dtype=np.int64).T) % 7
    if shift is not None:
        out = (out + np.asarray(shift, dtype=np.int64)) % 7
    return out


def check_edge_arrays(res, arrs):
    for (a, b) in res["edge_pairs"]:
        if bool((box_of(arrs[a]) & arrs[b]).any()):
            return False
    return True


def global_diagonal_scan(res, cpts, verbose=False):
    """All u in (Z7*)^5 applied coordinatewise to the INNER values of every
    fibre.  Returns list of preserving u tuples and filter counts."""
    names = res["names"]
    # required: each fibre set stays independent.  Use the largest fibre set
    # as a necessary filter.
    sizes = {n: len(res["cls_fib"][n]) for n in names}
    big = max(names, key=lambda n: sizes[n])
    big_pts = cpts[big]
    pres = []
    filter_pass = 0
    unit_pow = {u: np.array([pow(u, -1, 7) ** i for i in range(5)]) for u in range(1, 7)}
    # Actually scaling d -> u*d : apply matrix diag(u_i) to points, since
    # points transformed directly: new = (pts * u) % 7.
    for u in itertools.product(range(1, 7), repeat=5):
        uvec = np.array(u, dtype=np.int64)
        # necessary filter: big fibre set stays independent
        bp = (big_pts * uvec) % 7
        a = arr_from_pts(bp)
        if int((box_of(a) & a).sum()) != len(bp):
            continue
        filter_pass += 1
        arrs = {n: arr_from_pts((cpts[n] * uvec) % 7) for n in names}
        if check_edge_arrays(res, arrs):
            pres.append(list(u))
    if verbose:
        print(f"  diagonal scan: filter_pass={filter_pass} preserving={len(pres)}")
    return pres, filter_pass


def single_class_monomial_scan(res, cpts):
    """For each outer class c, apply every signed coordinate permutation
    y_i -> s_i * y_{perm[i]} to the fibre of class c only and test the
    edge constraints involving c.  Returns counts and list of nontrivial
    preserving (class, perm, signs, same_set?)."""
    names = res["names"]
    arrs0 = {n: arr_from_pts(cpts[n]) for n in names}
    edges = res["edge_pairs"]
    out = {}
    for c in names:
        cnt = 0
        nontriv = []
        same_as_orig = 0
        orig = arrs0[c]
        for perm in itertools.permutations(range(5)):
            perm_arr = np.array(perm)
            for signs in itertools.product((-1, 1), repeat=5):
                svec = np.array(signs, dtype=np.int64)
                # g(y)_i = s_i * y_{perm[i]}
                newpts = (cpts[c][:, perm_arr] * svec) % 7
                na = arr_from_pts(newpts)
                if np.array_equal(na, orig):
                    same_as_orig += 1
                    continue
                ok = True
                for (a, b) in edges:
                    if a == c:
                        if bool((box_of(na) & arrs0[b]).any()):
                            ok = False
                            break
                    elif b == c:
                        if bool((box_of(arrs0[a]) & na).any()):
                            ok = False
                            break
                if ok:
                    cnt += 1
                    nontriv.append({"perm": list(perm), "signs": list(signs)})
        out[c] = {"nontrivial_preserving": cnt, "same_as_original": same_as_orig,
                  "examples": nontriv[:10]}
        print(f"  monomial single-class {c}: same_as_orig={same_as_orig} nontrivial_preserving={cnt}")
    return out


def full_independence_check(pts):
    """Exact check of a materialised 134705-point Z7^10 set via x-fibres."""
    fib_x = gao_data.fibres_over(pts, outer=0)
    NB = G.build_nb()
    fbits, Fbits = {}, {}
    for x, ys in fib_x.items():
        fb = 0
        F = 0
        for y in ys:
            fb |= 1 << G.enc(y)
            F |= NB[G.enc(y)]
        fbits[x] = fb
        Fbits[x] = F
    ok, conflicts = G.check_independent(fib_x, NB, Fbits, fbits, return_conflict=True)
    return ok, conflicts, fib_x, NB, Fbits


def apply_linear10(pts, M10):
    """pts list of 10-tuples; M10 10x10 integer matrix."""
    out = []
    for p in pts:
        q = tuple(sum(M10[i][j] * p[j] for j in range(10)) % 7 for i in range(10))
        out.append(q)
    return out


def rank_mod7(rows):
    rows = [list(r) for r in rows]
    n = len(rows)
    m = len(rows[0])
    rk = 0
    for col in range(m):
        piv = None
        for r in range(rk, n):
            if rows[r][col] % 7:
                piv = r
                break
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col], -1, 7)
        rows[rk] = [(v * inv) % 7 for v in rows[rk]]
        for r in range(n):
            if r != rk and rows[r][col]:
                f = rows[r][col]
                rows[r] = [(rows[r][c] - f * rows[rk][c]) % 7 for c in range(m)]
        rk += 1
        if rk == min(n, m):
            break
    return rk


def main():
    t0 = time.time()
    pts = gao_data.materialize()
    assert len(pts) == 134705 and len(set(pts)) == 134705
    out = {}

    # ---------------- 1. global diagonal unit scalings ----------------
    print("[1] global diagonal unit scalings")
    fib_x = gao_data.fibres_over(pts, outer=0)
    res_x = common.analyse(fib_x, verbose=False)
    cpts_x = class_points(res_x)
    t1 = time.time()
    pres_y, filt_y = global_diagonal_scan(res_x, cpts_x, verbose=True)
    # On second layer: inner values of fibres over x are y.  So this is y-scaling.
    print("  y-layer diagonal units preserving:", len(pres_y), "filter pass", filt_y,
          "seconds", round(time.time() - t1, 1))
    out["global_diagonal_units_on_y"] = {
        "total": 6 ** 5, "self_filter_pass": filt_y,
        "preserving_count": len(pres_y),
        "preserving": pres_y if len(pres_y) <= 100 else pres_y[:100],
        "all_preserving_are_plus_minus1": all(all(v in (1, 6) for v in u) for u in pres_y),
    }
    # On first layer: use dual fibre decomposition (outer=y, inner=x)
    fib_y = gao_data.fibres_over(pts, outer=1)
    res_y = common.analyse(fib_y, verbose=False)
    cpts_y = class_points(res_y)
    t1 = time.time()
    pres_x, filt_x = global_diagonal_scan(res_y, cpts_y, verbose=True)
    print("  x-layer diagonal units preserving:", len(pres_x), "filter pass", filt_x,
          "seconds", round(time.time() - t1, 1))
    out["global_diagonal_units_on_x"] = {
        "total": 6 ** 5, "self_filter_pass": filt_x,
        "preserving_count": len(pres_x),
        "preserving": pres_x if len(pres_x) <= 100 else pres_x[:100],
        "all_preserving_are_plus_minus1": all(all(v in (1, 6) for v in u) for u in pres_x),
    }

    # ---------------- 2. single-class signed permutations ----------------
    print("[2] single-class monomial deviations (signed permutations of y)")
    t1 = time.time()
    mono_x = single_class_monomial_scan(res_x, cpts_x)
    out["single_class_signed_permutations_y"] = mono_x
    print("  seconds", round(time.time() - t1, 1))

    # ---------------- 3. single-class diagonal units (sampled) ----------------
    print("[3] single-class diagonal units (sample)")
    rng = random.Random(20261221)
    single_unit = {}
    for c in res_x["names"]:
        tested = set()
        tested.add((1, 1, 1, 1, 1))
        while len(tested) < 120:
            tested.add(tuple(rng.randrange(1, 7) for _ in range(5)))
        pres = []
        for u in tested:
            uvec = np.array(u, dtype=np.int64)
            na = arr_from_pts((cpts_x[c] * uvec) % 7)
            if np.array_equal(na, arr_from_pts(cpts_x[c])):
                continue
            ok = True
            for (a, b) in res_x["edge_pairs"]:
                if a == c:
                    if bool((box_of(na) & arr_from_pts(cpts_x[b])).any()):
                        ok = False
                        break
                elif b == c:
                    if bool((box_of(arr_from_pts(cpts_x[a])) & na).any()):
                        ok = False
                        break
            if ok:
                pres.append(list(u))
        single_unit[c] = {"tested": len(tested), "nontrivial_preserving": len(pres),
                          "examples": pres[:5]}
        print("  ", c, single_unit[c]["nontrivial_preserving"], "/", len(tested))
    out["single_class_diagonal_units_sampled"] = single_unit

    # ---------------- 4. general linear/monomial maps ----------------
    print("[4] general linear/monomial maps on full set")
    I10 = [[1 if i == j else 0 for j in range(10)] for i in range(10)]
    tests = []

    def add_test(name, M):
        tests.append((name, M))

    add_test("identity", I10)
    # coordinate permutation positive controls (swap x0<->y0, random perm)
    Pswap = [row[:] for row in I10]
    Pswap[0][0] = Pswap[5][5] = 0
    Pswap[0][5] = Pswap[5][0] = 1
    add_test("swap_x0_y0", Pswap)
    perm = list(range(10))
    rng2 = random.Random(7)
    rng2.shuffle(perm)
    Pperm = [[1 if j == perm[i] else 0 for j in range(10)] for i in range(10)]
    add_test("random_coord_perm", Pperm)
    # shears: y <- y + A x and x <- x + B y
    for lam in (1, 2, 3, 6):
        M = [row[:] for row in I10]
        M[5][0] = lam  # y0 += lam x0
        add_test(f"y0+= {lam} x0", M)
        M = [row[:] for row in I10]
        M[0][5] = lam  # x0 += lam y0
        add_test(f"x0+= {lam} y0", M)
    # both directions: x0 += lam y0, y0 += mu x0 (invertible iff 1-lam*mu != 0)
    for lam in (1, 2):
        for mu in (1, 2):
            if (1 - lam * mu) % 7 == 0:
                continue
            M = [row[:] for row in I10]
            M[0][5] = lam
            M[5][0] = mu
            add_test(f"x0+= {lam}y0; y0+= {mu}x0", M)
    # scalar mixing identity blocks: x' = x + a y, y' = y
    for a in (1, 2):
        M = [row[:] for row in I10]
        for i in range(5):
            M[i][5 + i] = a
        add_test(f"x += {a} y (block)", M)
        M = [row[:] for row in I10]
        for i in range(5):
            M[5 + i][i] = a
        add_test(f"y += {a} x (block)", M)
    # random compactly-supported shears
    for t in range(20):
        M = [row[:] for row in I10]
        for _ in range(rng2.randrange(1, 5)):
            i = rng2.randrange(5)
            j = 5 + rng2.randrange(5)
            if rng2.randrange(2):
                M[i][j] = rng2.randrange(1, 7)
            else:
                M[j][i] = rng2.randrange(1, 7)
        add_test(f"random_shear_{t}", M)
    # random monomial 10x10 with arbitrary units
    for t in range(10):
        perm = list(range(10))
        rng2.shuffle(perm)
        signs = [rng2.choice([1, 2, 3, 4, 5, 6]) for _ in range(10)]
        M = [[0] * 10 for _ in range(10)]
        for i in range(10):
            M[i][perm[i]] = signs[i]
        add_test(f"random_monomial_units_{t}", M)
    # random dense GL(10,7)
    ng = 0
    attempts = 0
    while ng < 8 and attempts < 100:
        attempts += 1
        M = [[rng2.randrange(7) for _ in range(10)] for _ in range(10)]
        if rank_mod7(M) == 10:
            ng += 1
            add_test(f"random_GL10_{ng}", M)

    linear_results = []
    t1 = time.time()
    for name, M in tests:
        tpts = apply_linear10(pts, M)
        if len(set(tpts)) != 134705:
            linear_results.append({"name": name, "invertible": False})
            continue
        ok, conflicts, fibx, NB, Fbits = full_independence_check(tpts)
        add_count = None
        if ok:
            add, forb = G.addable_points(fibx, NB, Fbits)
            add_count = len(add)
        cr = None
        if not ok and conflicts:
            cr = str(conflicts[0])
        linear_results.append({"name": name, "invertible": True, "independent": bool(ok),
                               "addable_count": add_count, "first_conflict": cr})
        print(f"  {name}: independent={ok} addable={add_count}")
    out["general_linear_maps"] = {
        "count": len(tests), "independent_count": sum(1 for r in linear_results if r.get("independent")),
        "results": linear_results, "seconds": round(time.time() - t1, 1),
    }

    # ---------------- 5. pure product twists ----------------
    print("[5] pure product I x I (367^2=134689) twisted-phase tests")
    g = gao_data.load_gadget()
    I = [tuple(p) for p in g["I"]]
    assert len(I) == 367
    prod_pts = [a + c for a in I for c in I]
    assert len(prod_pts) == 367 * 367 == 134689
    prod_fib = {x: set(I) for x in I}
    NB = G.build_nb()
    fbits, Fbits = {}, {}
    for x, ys in prod_fib.items():
        fb = 0
        F = 0
        for y in ys:
            fb |= 1 << G.enc(y)
            F |= NB[G.enc(y)]
        fbits[x] = fb
        Fbits[x] = F
    ok0, conf0 = G.check_independent(prod_fib, NB, Fbits, fbits, return_conflict=True)
    add0, _ = G.addable_points(prod_fib, NB, Fbits)
    # nonlinear phi examples: zero, linear, quadratic, random
    rng3 = random.Random(99)
    qA = [[rng3.randrange(7) for _ in range(5)] for _ in range(5)]
    rA = [[rng3.randrange(7) for _ in range(5)] for _ in range(5)]
    pA = [[rng3.randrange(7) for _ in range(5)] for _ in range(5)]
    pure_twists = []
    for nm, phif in [
        ("zero", lambda x: (0, 0, 0, 0, 0)),
        ("linear", lambda x: tuple(sum(rA[i][j] * x[j] for j in range(5)) % 7 for i in range(5))),
        ("quadratic", lambda x: tuple(sum(qA[i][j] * x[j] * x[j] for j in range(5)) % 7 for i in range(5))),
        ("digits_product", lambda x: tuple((x[i] * x[(i + 1) % 5]) % 7 for i in range(5))),
    ]:
        # build twisted fibres
        tfib = {}
        for x in I:
            ph = phif(x)
            tfib[x] = set(tuple((y[i] + ph[i]) % 7 for i in range(5)) for y in I)
        fb, Fb = {}, {}
        for x, ys in tfib.items():
            f = 0
            FF = 0
            for y in ys:
                f |= 1 << G.enc(y)
                FF |= NB[G.enc(y)]
            fb[x] = f
            Fb[x] = FF
        ok, cf = G.check_independent(tfib, NB, Fb, fb, return_conflict=True)
        add, _ = G.addable_points(tfib, NB, Fb) if ok else ([None], None)
        # verify via materialized set as well
        tpts = []
        for x in I:
            ph = phif(x)
            for y in I:
                tpts.append(x + tuple((y[i] + ph[i]) % 7 for i in range(5)))
        assert len(set(tpts)) == 134689
        # materialized exact bitset check on x-fibres equivalent to tfib (fibres are sets)
        pure_twists.append({"name": nm, "independent": bool(ok), "addable_count": len(add) if ok else None})
        print(f"  pure product twist {nm}: independent={ok} addable={len(add) if ok else None}")
    out["pure_product"] = {
        "M": 134689,
        "untwisted_independent": bool(ok0),
        "untwisted_addable": len(add0),
        "twists": pure_twists,
        "lemma": "x-support I is independent, so distinct fibres never need cross-independence; every fibre is an isometric translate of the maximal d5 code I, so N[fibre]=Z7^5 and any such twist has 0 addable points",
    }

    out["seconds"] = round(time.time() - t0, 1)
    with open(HERE / "05_twist_sweep.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote 05_twist_sweep.json; total seconds", out["seconds"])


if __name__ == "__main__":
    main()
