#!/usr/bin/env python3
"""Materialize and exactly verify the best Gao binary products built from the
d=4 M=108 seed and the d=5 M=367 seed (plus d4 x d4):

  d=8 (d4 x d4): best M = 108^2 + t1*t2 at t1=t2=2 with full-size (s=108)
                 auxiliary translates -> M = 11668
  d=9 (d4 x d5): best M = 108*367 + t1*t2 at t1=2, t2=4 with full-size
                 auxiliaries (s1=108, s2=367) -> M = 39644

Exact gadget conditions and every pair of product blocks are checked by exact
enumeration (integer cyclic Chebyshev tests).  Witnesses are written in the
pinned verifier schema.

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u build_gao_products.py
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

import z7lib

AGENT_DIR = Path(__file__).resolve().parent


def nset(points, d):
    out = set()
    offs = list(itertools.product((-1, 0, 1), repeat=d))
    for p in points:
        for e in offs:
            out.add(tuple((p[i] + e[i]) % 7 for i in range(d)))
    return out


def cross_indep_strict(A, B, d):
    for a in A:
        for b in B:
            if z7lib.confusable(a, b):
                return False
    return True


def indep_exact(ps, d):
    ok, bad = z7lib.independent_direct(ps)
    return ok


def build_gadget(seed_points, pairs, d, state, translate):
    I = list(seed_points)
    sel = [i for i in range(len(pairs)) if state[i] > 0]
    t = len(sel)
    R = [pairs[i][0] for i in sel]
    Q = [pairs[i][1] for i in sel]
    PH = [(pairs[i][0] if state[i] == 1 else pairs[i][1]) for i in sel]
    PV = [(pairs[i][1] if state[i] == 1 else pairs[i][0]) for i in sel]
    X = z7lib.translate(I, translate, d)
    assert len(set(X)) == len(I) == len(set(I))
    assert indep_exact(PH, d) and indep_exact(PV, d) and indep_exact(X, d)
    # complementary transversals
    for i in sel:
        r, q = pairs[i]
        assert ((r in PH) != (r in PV)) and ((q in PH) != (q in PV))
    NPH = nset(PH, d)
    NPV = nset(PV, d)
    Z = NPH & NPV
    assert not (set(X) & Z), "X must be disjoint from Z"
    X0 = [x for x in X if x not in NPH and x not in NPV]
    XH = [x for x in X if x in NPH]
    XV = [x for x in X if x in NPV]
    assert len(X0) + len(XH) + len(XV) == len(X)
    assert set(X0) | set(XH) | set(XV) == set(X)
    B = [x for x in I if x not in set(R)]
    assert len(B) == len(I) - t
    return {
        "d": d, "I": I, "sel": sel, "state": list(state), "t": t,
        "R": R, "Q": Q, "PH": PH, "PV": PV, "X": X,
        "X0": X0, "XH": XH, "XV": XV, "B": B,
        "profile": [len(I), t, len(X), len(X0), len(XH), len(XV)],
        "checks": {
            "I_independent": indep_exact(I, d),
            "PH_independent": indep_exact(PH, d),
            "PV_independent": indep_exact(PV, d),
            "X_independent": indep_exact(X, d),
            "complementary_transversals": True,
            "X_disjoint_Z": True,
            "private_pairs": all(z7lib.confusable(r, q) for r, q in pairs),
        },
    }


def gao_blocks(g1, g2):
    return [
        ("B1xB2", g1["B"], g2["B"]),
        ("R1xX2_0", g1["R"], g2["X0"]),
        ("PH1xX2_H", g1["PH"], g2["XH"]),
        ("PV1xX2_V", g1["PV"], g2["XV"]),
        ("X1_0xR2", g1["X0"], g2["R"]),
        ("X1_HxP2_V", g1["XH"], g2["PV"]),
        ("X1_VxP2_H", g1["XV"], g2["PH"]),
    ]


def check_blocks(g1, g2):
    blocks = gao_blocks(g1, g2)
    d1, d2 = g1["d"], g2["d"]
    factor_ok = {}
    for name, A, C in blocks:
        factor_ok[name] = bool(indep_exact(A, d1) and indep_exact(C, d2))
    pair_checks = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            ni, Ai, Ci = blocks[i]
            nj, Aj, Cj = blocks[j]
            ok1 = cross_indep_strict(Ai, Aj, d1)
            ok2 = cross_indep_strict(Ci, Cj, d2)
            pair_checks.append({"block1": ni, "block2": nj,
                                "separated_in_first": ok1, "separated_in_second": ok2,
                                "ok": bool(ok1 or ok2)})
    ok = all(factor_ok.values()) and all(p["ok"] for p in pair_checks)
    return blocks, factor_ok, pair_checks, ok


def materialize(blocks):
    pts = []
    for name, A, C in blocks:
        for a in A:
            for c in C:
                pts.append(tuple(a) + tuple(c))
    return pts


def main():
    # load seeds and their private pairs
    I4 = z7lib.load_points(AGENT_DIR / "d4_M108_seed.txt", 4)
    pairs4, _, _ = z7lib.private_pairs(I4, 4)
    I5 = z7lib.load_points(AGENT_DIR / "d5_M367_seed.txt", 5)
    pairs5, _, _ = z7lib.private_pairs(I5, 5)
    assert len(pairs4) == 6 and len(pairs5) == 7

    d4s = json.loads((AGENT_DIR / "d4_structure.json").read_text())
    d5s = json.loads((AGENT_DIR / "d5_gadget_search_results.json").read_text())
    d4aff = json.loads((AGENT_DIR / "gao_affine_mine_results.json").read_text())

    # best full-s auxiliary candidates: d4 t=2 (8 states), d5 t=4 (8 states)
    d4_cands = [r for r in d4s["gao_translation_scan"]["all_best_per_state"]
                if r["t"] == 2 and r["best_profile"][2] == 108]
    d5_cands = [r for r in d5s["records"]
                if r["t"] == 4 and r["best_profile"][2] == 367]
    print("d4 t=2 full-s candidates:", len(d4_cands), "d5 t=4 full-s candidates:", len(d5_cands))
    assert len(d4_cands) == 8 and len(d5_cands) == 8
    d4_cands.sort(key=lambda r: (tuple(r["state"]), tuple(r["best_translate"])))
    d5_cands.sort(key=lambda r: (tuple(r["state"]), tuple(r["best_translate"])))

    # compute exact best Gao sizes over all scanned profiles (translations for both,
    # all affine auxiliary images for d4)
    def best_size(P, Q):
        bv, arg = None, None
        for k1, v1 in P.items():
            a1, t1, s1 = v1["best_profile"][:3]
            for k2, v2 in Q.items():
                a2, t2, s2 = v2["best_profile"][:3]
                M = (a1 - t1) * (a2 - t2) + t1 * s2 + s1 * t2
                if bv is None or M > bv:
                    bv, arg = M, {"left_t": int(k1), "right_t": int(k2),
                                  "left_profile": v1["best_profile"],
                                  "right_profile": v2["best_profile"], "M": M}
        return bv, arg

    d4_prof = d4aff["best_profile_by_t"]
    d5_prof = d5s["best_profile_by_t"]
    b8, arg8 = best_size(d4_prof, d4_prof)
    b9, arg9 = best_size(d4_prof, d5_prof)
    b9r, arg9r = best_size(d5_prof, d4_prof)
    b10, arg10 = best_size(d5_prof, d5_prof)
    print("best Gao sizes: d8", b8, "d9", b9, "d9(rev)", b9r, "d10", b10)

    results = {
        "seed_files": {"d4": "d4_M108_seed.txt", "d5": "d5_M367_seed.txt"},
        "seed_sha256": {"d4": z7lib.sha256_file(AGENT_DIR / "d4_M108_seed.txt"),
                        "d5": z7lib.sha256_file(AGENT_DIR / "d5_M367_seed.txt")},
        "gao_best_from_scanned_profiles": {
            "d8_d4xd4": {"M": b8, **arg8},
            "d9_d4xd5": {"M": b9, **arg9},
            "d9_d5xd4": {"M": b9r, **arg9r},
            "d10_d5xd5": {"M": b10, **arg10},
        },
    }

    # ---------------- d8: d4 x d4, t=2 x t=2 ----------------
    g4a = build_gadget(I4, pairs4, 4, d4_cands[0]["state"], d4_cands[0]["best_translate"])
    g4b = build_gadget(I4, pairs4, 4, d4_cands[1]["state"], d4_cands[1]["best_translate"])
    blocks8, fok8, pc8, ok8 = check_blocks(g4a, g4b)
    # fall back through candidate pairs if strict block checks fail
    if not ok8:
        for ca in d4_cands:
            for cb in d4_cands:
                ga = build_gadget(I4, pairs4, 4, ca["state"], ca["best_translate"])
                gb = build_gadget(I4, pairs4, 4, cb["state"], cb["best_translate"])
                bb, ff, pp, oo = check_blocks(ga, gb)
                if oo:
                    g4a, g4b, blocks8, fok8, pc8, ok8 = ga, gb, bb, ff, pp, oo
                    break
            if ok8:
                break
    assert ok8, "no d8 gadget pair passed strict block checks"
    pts8 = materialize(blocks8)
    assert len(pts8) == 11668 and len(set(pts8)) == 11668, (len(pts8), len(set(pts8)))
    ok8direct, bad = z7lib.independent_direct(pts8)
    assert ok8direct, bad
    w8 = AGENT_DIR / "witness_d8_M11668_gao_d4xd4.json"
    sha8 = z7lib.write_witness(
        w8, "qd-p3-w22-gao-d4xd4-d8-M11668-v1", 8, pts8,
        source={"pod": "pod3_lower_bound", "agent": "qd-p3-w22",
                "method": "Gao binary product (blocks of two d=4 M=108 gadgets, t=2 each, full-size translates as X)"},
        notes="Best constructed d=8 witness from the d=4 seed product families; below the d=8 prior seed M=12143 and below the baseline beat threshold 12721.",
        representation="materialized_gao_product_blocks",
    )
    gen8 = {
        "witness_id": "qd-p3-w22-gao-d4xd4-d8-M11668-v1",
        "kind": "gao_product_compact_generator", "d": 8, "claimed_M": 11668,
        "witness_sha256": sha8,
        "left_profile": g4a["profile"], "right_profile": g4b["profile"],
        "left_state": g4a["state"], "right_state": g4b["state"],
        "left_translate": d4_cands[0]["best_translate"], "right_translate": d4_cands[1]["best_translate"],
        "left_checks": g4a["checks"], "right_checks": g4b["checks"],
        "blocks": [{"name": n, "first_size": len(A), "second_size": len(C), "size": len(A) * len(C)}
                   for n, A, C in blocks8],
        "factor_ok": fok8, "block_pair_checks": pc8, "all_block_checks_ok": ok8,
        "materialized_size": len(pts8), "materialized_unique": len(set(pts8)),
        "exact_independent_direct": ok8direct,
        "baseline_relation": z7lib.baseline_relation(11668, 8),
    }
    (AGENT_DIR / "gao_d8_generator.json").write_text(json.dumps(gen8, indent=1) + "\n")
    results["d8"] = {
        "witness_file": w8.name, "witness_sha256": sha8, "M": 11668, "d": 8,
        "pure_product_108_sq": 108 ** 2, "gain_over_pure": 11668 - 108 ** 2,
        "left_profile": g4a["profile"], "right_profile": g4b["profile"],
        "all_blocks_ok": ok8, "baseline_relation": z7lib.baseline_relation(11668, 8),
        "d8_prior_seed_M": 12143,
        "d8_threshold_to_beat_baseline": z7lib.baseline_relation(12143, 8)["minimal_M_to_beat"],
    }

    # ---------------- d9: d4 x d5, t=2 x t=4 ----------------
    ok9 = False
    for ca in d4_cands:
        ga = build_gadget(I4, pairs4, 4, ca["state"], ca["best_translate"])
        for cb in d5_cands:
            gb = build_gadget(I5, pairs5, 5, cb["state"], cb["best_translate"])
            bb, ff, pp, oo = check_blocks(ga, gb)
            if oo:
                g4c, g5c, blocks9, fok9, pc9, ok9 = ga, gb, bb, ff, pp, oo
                ca_used, cb_used = ca, cb
                break
        if ok9:
            break
    assert ok9, "no d9 gadget pair passed strict block checks"
    pts9 = materialize(g4c, g5c) if False else materialize(blocks9)
    assert len(pts9) == 39644 and len(set(pts9)) == 39644, (len(pts9), len(set(pts9)))
    ok9direct, bad = z7lib.independent_direct(pts9)
    assert ok9direct, bad
    w9 = AGENT_DIR / "witness_d9_M39644_gao_d4xd5.json"
    sha9 = z7lib.write_witness(
        w9, "qd-p3-w22-gao-d4xd5-d9-M39644-v1", 9, pts9,
        source={"pod": "pod3_lower_bound", "agent": "qd-p3-w22",
                "method": "Gao binary product of d=4 M=108 gadget (t=2, s=108) and d=5 M=367 gadget (t=4, s=367) in Z7^9"},
        notes="Best constructed d=9 witness from the d4 x d5 product families; beats pure Cartesian 108*367=39636 by +8; below the d=9 baseline beat threshold 41455.",
        representation="materialized_gao_product_blocks",
    )
    gen9 = {
        "witness_id": "qd-p3-w22-gao-d4xd5-d9-M39644-v1",
        "kind": "gao_product_compact_generator", "d": 9, "claimed_M": 39644,
        "witness_sha256": sha9,
        "left_profile": g4c["profile"], "right_profile": g5c["profile"],
        "left_state": g4c["state"], "right_state": g5c["state"],
        "left_translate": ca_used["best_translate"], "right_translate": cb_used["best_translate"],
        "left_checks": g4c["checks"], "right_checks": g5c["checks"],
        "blocks": [{"name": n, "first_size": len(A), "second_size": len(C), "size": len(A) * len(C)}
                   for n, A, C in blocks9],
        "factor_ok": fok9, "block_pair_checks": pc9, "all_block_checks_ok": ok9,
        "materialized_size": len(pts9), "materialized_unique": len(set(pts9)),
        "exact_independent_direct": ok9direct,
        "baseline_relation": z7lib.baseline_relation(39644, 9),
    }
    (AGENT_DIR / "gao_d9_generator.json").write_text(json.dumps(gen9, indent=1) + "\n")
    results["d9"] = {
        "witness_file": w9.name, "witness_sha256": sha9, "M": 39644, "d": 9,
        "pure_product_108_times_367": 108 * 367, "gain_over_pure": 39644 - 108 * 367,
        "left_profile": g4c["profile"], "right_profile": g5c["profile"],
        "all_blocks_ok": ok9, "baseline_relation": z7lib.baseline_relation(39644, 9),
        "d9_threshold_to_beat_baseline": z7lib.baseline_relation(39644, 9)["minimal_M_to_beat"],
    }

    (AGENT_DIR / "gao_products_results.json").write_text(json.dumps(results, indent=1) + "\n")
    print("d8 witness", w8.name, sha8, "M", 11668)
    print("d9 witness", w9.name, sha9, "M", 39644)
    print("d8 profiles", g4a["profile"], g4b["profile"])
    print("d9 profiles", g4c["profile"], g5c["profile"])


if __name__ == "__main__":
    main()
