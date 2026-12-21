#!/usr/bin/env python3
"""Round-2 step 3: symmetries of the 134753 canonical-PS witness, the 32
free/isolated size-367 layers (nonconstant fibre-translation freedom), whether
such phases can create addable points, and alternative 367-set replacement
on those isolated layers.

Key exact facts established here:
* support_x = I u X (all 367+367 points; overlap 24, total 710).
* 32 outer layers have fibre exactly I and are ISOLATED: no other support
  outer point is confusable to them.  Hence phi on these 32 layers is
  completely free in Z7^5 (any phase assignment preserves independence).
* I is maximal in C7^5: N[I] = Z7^5.  Therefore any translate I+phi has
  N[I+phi] = Z7^5, so the forbidden set at every qx in N[phi-layer] is
  already full; random phases still give 0 addable points.
* replacing the fibre I on an isolated layer by any other independent
  367-set J (e.g. the campaign d5 seed I' or X) preserves independence and
  size 134753; if N[J] = Z7^5 (true for all known 367-codes) it still has
  0 addable points.  A non-maximal 367-set would give a d5 368-code.
* no nontrivial signed coordinate permutation is a symmetry (all 10 coordinate
  marginal histograms are pairwise distinct and not negation-invariant);
  translation stabilizer is trivial (|S| mod 7 = 3).
* no union S u (S+t) is independent for t != 0 (S maximal + trivial stab).

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_symmetries_freedom.py
"""
import json
import random
import time
from pathlib import Path

import numpy as np

import r2data
import common
import gtlib as G

HERE = Path(__file__).resolve().parent


def independence_and_addable(pts, NB):
    fib = r2data.fibres_over(pts, outer=0)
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
    if not ok:
        return False, -1, conf
    forb = G.forbidden_by_x(fib, NB, Fbits)
    add = sum(int((G.FULL ^ forb[q]).bit_count()) for q in range(G.P5))
    return True, add, None


def main():
    t0 = time.time()
    w, pts = r2data.load_witness()
    bd = r2data.load_base()
    NB = G.build_nb()
    out = {"M": len(pts)}

    # ---- maximality of I, X and w07 d5 seed (if available via gadget copy) ----
    full_cov = {}
    for nm in ("I", "X"):
        F = 0
        for p in bd[nm]:
            F |= NB[G.enc(p)]
        full_cov[nm] = (F == G.FULL)
    out["N_full_I_X"] = full_cov
    # w07 seed I' from round1 gadget (read-only relative path)
    w07_path = HERE.parents[3] / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w10" / "input_gadget_w07.json"
    Iprime = None
    if w07_path.exists():
        with open(w07_path, "r", encoding="utf-8") as f:
            g = json.load(f)
        Iprime = [tuple(p) for p in g["I"]]
        F = 0
        for p in Iprime:
            F |= NB[G.enc(p)]
        out["N_full_w07_seed_Iprime"] = (F == G.FULL)
        out["w07_seed_size"] = len(Iprime)
    print("N full:", out.get("N_full_I_X"), "w07:", out.get("N_full_w07_seed_Iprime"))

    # ---- symmetry classification ----
    arr = np.array(pts, dtype=np.int8)
    hists = [np.bincount(arr[:, i], minlength=7).astype(int) for i in range(10)]
    pairwise_distinct = all(not np.array_equal(hists[i], hists[j])
                            for i in range(10) for j in range(i + 1, 10))
    negation_self = []
    neg = lambda h: np.array([h[0], h[6], h[5], h[4], h[3], h[2], h[1]], dtype=int)
    for i in range(10):
        negation_self.append(bool(np.array_equal(hists[i], neg(hists[i]))))
    candidates = []
    for i in range(10):
        for j in range(10):
            if np.array_equal(hists[i], hists[j]):
                candidates.append((i, j, 1))
            if np.array_equal(hists[i], neg(hists[j])):
                candidates.append((i, j, -1))
    out["symmetry"] = {
        "coordinate_marginals_pairwise_distinct": bool(pairwise_distinct),
        "self_negation_invariant": negation_self,
        "signed_coordinate_candidates_count": len(candidates),
        "signed_coordinate_candidates": candidates,
        "only_identity_signed_coordinate_symmetry": (candidates == [(i, i, 1) for i in range(10)]),
        "translation_stabilizer_trivial_reason": f"|S| mod 7 = {len(pts) % 7} != 0, so no nonzero translation stabilizer (orbits size 7)",
        "M_mod7": len(pts) % 7,
    }
    print("symmetry:", out["symmetry"])

    # ---- isolated 32 layers ----
    fib_x = r2data.fibres_over(pts, outer=0)
    res = common.analyse(fib_x, verbose=False)
    edge_nodes = set()
    for (a, b), pairs in res["edge_pairs"].items():
        for u, v in pairs:
            edge_nodes.add(u)
            edge_nodes.add(v)
    iso_keys = [x for x in fib_x if x not in edge_nodes]
    iso_fibres = {frozenset(fib_x[x]) for x in iso_keys}
    I = set(bd["I"])
    out["isolated_layers"] = {
        "count": len(iso_keys),
        "keys": [list(x) for x in sorted(iso_keys)],
        "all_have_fibre_equal_I": all(frozenset(fib_x[x]) == frozenset(I) for x in iso_keys),
        "distinct_fibre_sets": len(iso_fibres),
        "confusable_partner_count": 0,
    }
    print("isolated layers:", len(iso_keys), "all fibre I:", out["isolated_layers"]["all_have_fibre_equal_I"])

    # truth check: every qx has allowed 0 (so 'allowed=16807' claim is false)
    fbits = {}
    Fbits = {}
    for x, ys in fib_x.items():
        fb = 0
        F = 0
        for y in ys:
            fb |= 1 << G.enc(y)
            F |= NB[G.enc(y)]
        fbits[x] = fb
        Fbits[x] = F
    forb0 = G.forbidden_by_x(fib_x, NB, Fbits)
    allowed_counts = [int((G.FULL ^ forb0[q]).bit_count()) for q in range(G.P5)]
    out["allowed_census"] = {
        "max_allowed_over_16807_layers": max(allowed_counts),
        "layers_with_allowed_16807": sum(1 for c in allowed_counts if c == 16807),
        "total_addable": sum(allowed_counts),
    }

    # ---- random phases on the 32 isolated layers ----
    rng = random.Random(2026122102)
    iso_set = set(iso_keys)
    phase_tests = []
    for trial in range(3):
        phi = {x: tuple(rng.randrange(7) for _ in range(5)) for x in iso_keys}
        tpts = []
        for p in pts:
            x = tuple(p[:5])
            if x in iso_set:
                sh = phi[x]
                y = tuple((p[5 + i] + sh[i]) % 7 for i in range(5))
                tpts.append(x + y)
            else:
                tpts.append(p)
        assert len(tpts) == len(set(tpts)) == 134753
        ok, add, conf = independence_and_addable(tpts, NB)
        differs = set(tpts) != set(pts)
        phase_tests.append({"trial": trial, "independent": ok, "addable": add,
                            "differs_from_base": differs})
        print(f"phase twist trial {trial}: independent={ok} addable={add} differs={differs}")
    out["random_phase_twists"] = phase_tests

    # ---- alternative independent 367-set replacement on isolated layers ----
    repl = {}
    Js = {"X": set(bd["X"])}
    if Iprime is not None:
        Js["w07_seed_Iprime"] = set(Iprime)
    for nm, J in Js.items():
        if len(J) != 367:
            continue
        # replace fibre on all 32 isolated layers by J
        tpts = []
        for p in pts:
            x = tuple(p[:5])
            if x in iso_set:
                continue
            tpts.append(p)
        for x in iso_keys:
            for y in J:
                tpts.append(x + y)
        assert len(tpts) == len(set(tpts)) == 134753
        ok, add, conf = independence_and_addable(tpts, NB)
        repl[nm] = {"size": len(tpts), "independent": ok, "addable": add,
                    "differs_from_base": set(tpts) != set(pts)}
        print("replacement", nm, repl[nm])
    out["alternative_367_replacement"] = repl

    # ---- unions of shifted canonical PS products ----
    # S maximal + trivial translation stabilizer => S u (S+t) not independent for t != 0.
    shift_tests = []
    # test 10 random nonzero shifts with explicit conflict witness search
    Sset = set(pts)
    for trial in range(10):
        t = tuple(rng.randrange(1, 7) for _ in range(10))
        conflict = None
        # find a point of (S+t) \ S and a confusable S point via fibre check
        # use direct search over shifted points until conflict found (bounded)
        cnt = 0
        for p in pts:
            q = tuple((p[i] + t[i]) % 7 for i in range(10))
            if q in Sset:
                continue
            # find s in S confusable to q: q is outside maximal S so exists
            qx = q[:5]
            found = None
            for o in G.OFFS5:
                xp = tuple((qx[i] + o[i]) % 7 for i in range(5))
                if xp in fib_x:
                    for yy in fib_x[xp]:
                        if G.confusable_pair_10(q, xp + yy):
                            found = (xp + yy)
                            break
                if found:
                    break
            if found:
                conflict = {"shifted_point": list(q), "base_point": list(found)}
                break
        shift_tests.append({"shift": list(t), "conflict_found": conflict is not None,
                            "example": conflict})
    out["shifted_union_tests"] = shift_tests
    print("shifted union tests conflicts found:", [s["conflict_found"] for s in shift_tests])

    out["seconds"] = round(time.time() - t0, 1)
    with open(HERE / "03_symmetries_freedom.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote 03_symmetries_freedom.json", out["seconds"], "s")


if __name__ == "__main__":
    main()
