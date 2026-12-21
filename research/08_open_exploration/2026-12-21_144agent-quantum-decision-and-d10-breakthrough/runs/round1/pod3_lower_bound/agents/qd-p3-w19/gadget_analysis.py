#!/usr/bin/env python3
"""Gao gadget profile search for d4 M108 and d3 M33.

For every partial selection/orientation of the private pairs we check whether
the two complementary transversals P_H, P_V are independent.  For every valid
orientation we compute Z = N(P_H) cap N(P_V), then examine candidate auxiliary
independent sets X:
  * all translations I + c of the factor code I (translation preserves
    independence), with the requirement X cap Z = empty;
  * optionally arbitrary independent sets X disjoint from Z via MILP later.
We record the best profile (a,t,s,o,h,v) and all Pareto-relevant profiles for
the heterogeneous Gao binary product

   a12 = (a1-t1)(a2-t2) + t1 s2 + s1 t2.

Outputs: gadget_profiles.json
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gadget_analysis.py
"""
import itertools
import json
import time

import numpy as np

import z7lib as z

t0 = time.time()


def analyze_factor(name, I, d):
    I = [tuple(p) for p in I]
    a = len(I)
    pairs, hist, cnt = z.private_pairs(I, d)
    R_all = [r for r, q in pairs]
    Q_all = [q for r, q in pairs]
    T = len(pairs)
    offs = z.offsets(d)

    def Nset(pts):
        s = set()
        for p in pts:
            for e in offs:
                s.add(tuple((p[i] + e[i]) % 7 for i in range(d)))
        return s

    # All independent sets of selected pair endpoints: for each pair either
    # unused (0), or use one endpoint as P_H (1: R in PH) or (2: Q in PH).
    valid = []
    for state in itertools.product((0, 1, 2), repeat=T):
        t = sum(1 for x in state if x > 0)
        if t == 0:
            continue
        sel = [i for i in range(T) if state[i] > 0]
        PH = [R_all[i] if state[i] == 1 else Q_all[i] for i in sel]
        PV = [Q_all[i] if state[i] == 1 else R_all[i] for i in sel]
        if not z.is_independent(PH, d) or not z.is_independent(PV, d):
            continue
        # complementary transversals: exactly one endpoint from each selected pair
        ok = True
        for i in sel:
            if ((R_all[i] in PH) == (R_all[i] in PV)):
                ok = False
        if not ok:
            continue
        valid.append((state, t, sel, PH, PV))
    best_by_t = {}
    best_profiles = []  # list of (a,t,s,o,h,v, state, shift)
    all_orientation_summary = []
    all_shifts = list(itertools.product(range(7), repeat=d))
    for state, t, sel, PH, PV in valid:
        NPH = Nset(PH)
        NPV = Nset(PV)
        Z = NPH & NPV
        # X = I+c intersects Z iff c belongs to Z-I.  Also |X cap NPH| is the
        # number of p in I with p+c in NPH; count these via difference sets.
        forb = set()
        for zz in Z:
            for p in I:
                forb.add(tuple((zz[i] - p[i]) % 7 for i in range(d)))
        hcount = {}
        for n in NPH:
            for p in I:
                c = tuple((n[i] - p[i]) % 7 for i in range(d))
                hcount[c] = hcount.get(c, 0) + 1
        vcount = {}
        for n in NPV:
            for p in I:
                c = tuple((n[i] - p[i]) % 7 for i in range(d))
                vcount[c] = vcount.get(c, 0) + 1
        best = None
        ns = 0
        for c in all_shifts:
            if c in forb:
                continue
            ns += 1
            hh = hcount.get(c, 0)
            vv = vcount.get(c, 0)
            assert hh + vv <= a
            prof = (a, t, a, a - hh - vv, hh, vv)
            if best is None or (prof[2], prof[3], prof[4] + prof[5]) > (best[0][2], best[0][3], best[0][4] + best[0][5]):
                best = (prof, c)
        if best is not None:
            # exact re-check of the chosen shift on the real points
            c = best[1]
            X = [tuple((p[i] + c[i]) % 7 for i in range(d)) for p in I]
            assert z.is_independent(X, d)
            assert not (set(X) & Z)
            XH = [x for x in X if x in NPH]
            XV = [x for x in X if x in NPV]
            X0 = [x for x in X if x not in NPH and x not in NPV]
            assert len(X0) + len(XH) + len(XV) == a
            assert (a, t, a, len(X0), len(XH), len(XV)) == best[0]
        if best is not None:
            prof, c = best
            best_profiles.append({"profile": list(prof), "state": list(state), "shift": list(c),
                                  "Z_size": len(Z), "valid_translations": ns})
            key = t
            if key not in best_by_t or (prof[2], prof[3], prof[4] + prof[5]) > (best_by_t[key]["profile"][2], best_by_t[key]["profile"][3], best_by_t[key]["profile"][4] + best_by_t[key]["profile"][5]):
                best_by_t[key] = {"profile": list(prof), "state": list(state), "shift": list(c),
                                  "Z_size": len(Z), "valid_translations": ns}
        all_orientation_summary.append({"t": t, "state": list(state), "valid_translations": ns,
                                        "Z_size": len(Z)})
    # sort unique best profiles
    best_profiles.sort(key=lambda r: (-r["profile"][2], -r["profile"][1], -r["profile"][4] - r["profile"][5], r["state"]))
    return {
        "name": name, "d": d, "a": a, "T_private_pairs": T,
        "private_pairs": [[list(r), list(q)] for r, q in pairs],
        "valid_partial_orientations": len(valid),
        "best_by_t": {str(k): v for k, v in sorted(best_by_t.items())},
        "top_profiles": best_profiles[:40],
        "all_profile_count": len(best_profiles),
    }


def main():
    I4 = z.load_seed_txt(z.AGENT_DIR / "input_d4_M108.txt")
    I3, _ = z.load_json_points(z.AGENT_DIR / "input_d3_M33.json")
    res4 = analyze_factor("d4_M108", I4, 4)
    print("d4 valid orientations", res4["valid_partial_orientations"], "best_by_t:")
    for t, v in res4["best_by_t"].items():
        print("  t", t, "profile", v["profile"], "state", v["state"], "shift", v["shift"], "Z", v["Z_size"], "valid_translations", v["valid_translations"])
    res3 = analyze_factor("d3_M33", I3, 3)
    print("d3 valid orientations", res3["valid_partial_orientations"], "best_by_t:")
    for t, v in res3["best_by_t"].items():
        print("  t", t, "profile", v["profile"], "state", v["state"], "shift", v["shift"], "Z", v["Z_size"], "valid_translations", v["valid_translations"])

    # heterogeneous Gao binary product objective over all pairs of concrete
    # translation-based profiles from the two factors.
    a1, a2 = res4["a"], res3["a"]
    pairs_best = []
    for p4 in res4["top_profiles"]:
        for p3 in res3["top_profiles"]:
            a, t, s, o, h, v = p4["profile"]
            A, T, S, O, H, V = p3["profile"]
            na = (a - t) * (A - T) + t * S + s * T
            pairs_best.append({
                "M": na, "left_profile": p4["profile"], "right_profile": p3["profile"],
                "left_state": p4["state"], "right_state": p3["state"],
                "left_shift": p4["shift"], "right_shift": p3["shift"],
                "left_Z": p4["Z_size"], "right_Z": p3["Z_size"],
            })
    pairs_best.sort(key=lambda r: -r["M"])
    print("best heterogeneous Gao product (translation-X, all orientations):")
    for r in pairs_best[:10]:
        print("  M", r["M"], "left", r["left_profile"], "right", r["right_profile"])
    out = {
        "d4": res4, "d3": res3,
        "best_gao_translation_products": pairs_best[:200],
        "pure_product": a1 * a2,
        "best_M": pairs_best[0]["M"],
        "gain_over_pure_product": pairs_best[0]["M"] - a1 * a2,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    (z.AGENT_DIR / "gadget_profiles.json").write_text(json.dumps(out, indent=1) + "\n")
    print("pure product", a1 * a2, "best hetero Gao M", pairs_best[0]["M"],
          "gain", pairs_best[0]["M"] - a1 * a2, "elapsed", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
