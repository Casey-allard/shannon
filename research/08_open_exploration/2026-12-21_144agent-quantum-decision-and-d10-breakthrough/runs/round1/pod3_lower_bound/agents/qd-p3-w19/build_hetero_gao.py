#!/usr/bin/env python3
"""Build and verify the best heterogeneous Gao binary product
   (d4 M108 gadget) x (d3 M33 gadget)  ->  d7 witness M=3566.

Uses the concrete translation-based gadget choices found in
gadget_profiles.json.  Verifies every gadget condition and every block-pair
separation exactly, materializes all 3566 points of Z7^4 x Z7^3, and writes
w19_hetero_gao_d7_M3566.json.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_hetero_gao.py
"""
import hashlib
import itertools
import json
import time

import z7lib as z

AGENT = z.AGENT_DIR


def reconstruct_factor(I, d, pairs, state, shift):
    I = [tuple(p) for p in I]
    a = len(I)
    R_all = [tuple(r) for r, q in pairs]
    Q_all = [tuple(q) for r, q in pairs]
    T = len(pairs)
    sel = [i for i in range(T) if state[i] > 0]
    t = len(sel)
    PH = [R_all[i] if state[i] == 1 else Q_all[i] for i in sel]
    PV = [Q_all[i] if state[i] == 1 else R_all[i] for i in sel]
    assert z.is_independent(PH, d) and z.is_independent(PV, d)
    # complementary transversals
    for i in sel:
        assert (R_all[i] in PH) != (R_all[i] in PV)
        assert (Q_all[i] in PH) != (Q_all[i] in PV)
    offs = z.offsets(d)

    def Nset(pts):
        s = set()
        for p in pts:
            for e in offs:
                s.add(tuple((p[j] + e[j]) % 7 for j in range(d)))
        return s

    NPH = Nset(PH)
    NPV = Nset(PV)
    Z = NPH & NPV
    X = [tuple((p[j] + shift[j]) % 7 for j in range(d)) for p in I]
    assert len(set(X)) == a and z.is_independent(X, d)
    assert not (set(X) & Z)
    XH = [x for x in X if x in NPH]
    XV = [x for x in X if x in NPV]
    X0 = [x for x in X if x not in NPH and x not in NPV]
    assert len(X0) + len(XH) + len(XV) == a
    R = [R_all[i] for i in sel]
    Q = [Q_all[i] for i in sel]
    setR = set(R)
    B = [p for p in I if p not in setR]
    assert len(B) == a - t
    # exact gadget conditions
    assert z.is_independent(R, d) and z.is_independent(Q, d)
    assert z.is_independent(B, d)
    assert len(X) == a and not (set(X) & Z)
    return {
        "d": d, "I": I, "a": a, "t": t, "R": R, "Q": Q, "B": B,
        "PH": PH, "PV": PV, "X": X, "X0": X0, "XH": XH, "XV": XV,
        "Z_size": len(Z), "state": state, "shift": shift, "sel": sel,
        "profile": (a, t, len(X), len(X0), len(XH), len(XV)),
    }


def cross_independent(A, B, d):
    for a in A:
        for b in B:
            if z.confusable(a, b, d):
                return False
    return True


def main():
    t0 = time.time()
    gp = json.loads((AGENT / "gadget_profiles.json").read_text())
    I4 = z.load_seed_txt(AGENT / "input_d4_M108.txt")
    I3, _ = z.load_json_points(AGENT / "input_d3_M33.json")
    pairs4, _, _ = z.private_pairs(I4, 4)
    pairs3, _, _ = z.private_pairs(I3, 3)

    # choose the first (deterministic) maximal product entry
    best = gp["best_gao_translation_products"][0]
    assert best["M"] == 3566
    g1 = reconstruct_factor(I4, 4, pairs4, best["left_state"], best["left_shift"])
    g2 = reconstruct_factor(I3, 3, pairs3, best["right_state"], best["right_shift"])
    assert list(g1["profile"]) == best["left_profile"], (g1["profile"], best["left_profile"])
    assert list(g2["profile"]) == best["right_profile"]
    print("left profile ", g1["profile"], "state", g1["state"], "shift", g1["shift"])
    print("right profile", g2["profile"], "state", g2["state"], "shift", g2["shift"])

    (a1, t1, s1, o1, h1, v1) = g1["profile"]
    (a2, t2, s2, o2, h2, v2) = g2["profile"]
    M_formula = (a1 - t1) * (a2 - t2) + t1 * s2 + s1 * t2
    assert M_formula == 3566, M_formula

    blocks = [
        ("B1xB2", g1["B"], g2["B"]),
        ("R1xX2^0", g1["R"], g2["X0"]),
        ("PH1xX2^H", g1["PH"], g2["XH"]),
        ("PV1xX2^V", g1["PV"], g2["XV"]),
        ("X1^0xR2", g1["X0"], g2["R"]),
        ("X1^HxPV2", g1["XH"], g2["PV"]),
        ("X1^VxPH2", g1["XV"], g2["PH"]),
    ]
    # factor independence
    for name, A, C in blocks:
        assert z.is_independent(A, 4), (name, "first")
        assert z.is_independent(C, 3), (name, "second")
    # block-pair separation
    pair_checks = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            ni, Ai, Ci = blocks[i]
            nj, Aj, Cj = blocks[j]
            ok1 = cross_independent(Ai, Aj, 4)
            ok2 = False if ok1 else cross_independent(Ci, Cj, 3)
            if not (ok1 or ok2):
                print("FAILED separation", ni, nj)
            assert ok1 or ok2, (ni, nj)
            pair_checks.append({"block1": ni, "block2": nj,
                                "separated_in_first_block": ok1,
                                "separated_in_second_block": bool(ok2)})

    # materialize
    pts = []
    block_sizes = []
    for name, A, C in blocks:
        block_sizes.append({"name": name, "size": len(A) * len(C)})
        for a in A:
            for c in C:
                pts.append(tuple(a) + tuple(c))
    assert len(pts) == len(set(pts)) == 3566, (len(pts), len(set(pts)))
    I7 = sorted(pts)
    print("materialized", len(I7), "points; formula", M_formula)
    print("blocks", block_sizes)

    # exact direct verification of the materialized set (pairwise 6.35M pairs)
    assert z.is_independent(I7, 7)

    witness_id = "qd-p3-w19-hetero-gao-d4xd3-d7-M3566-v1"
    wit = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": 7,
        "claimed_M": 3566,
        "points": [list(p) for p in I7],
        "representation": "materialized_heterogeneous_gao_product_blocks",
        "source": {
            "pod": "pod3_lower_bound",
            "agent": "qd-p3-w19",
            "method": "Heterogeneous Gao binary product of extracted d4 M108 gadget (a,t,s,o,h,v)=(108,2,108,101,2,5) with extracted d3 M33 gadget (33,1,33,29,1,3); blocks as recorded; every block-pair separated in at least one factor.",
        },
        "notes": "Exact block-lemma certificate: 7 Cartesian-product blocks; every factor set is independent and every pair of blocks is cross-independent in at least one block coordinate. Pure product is 108*33=3564; this is +2. Still below d7 M=3686 seed and far below the baseline-beating threshold 3904.",
    }
    raw = json.dumps(wit, separators=(",", ":")) + "\n"
    (AGENT / f"{witness_id}.json").write_text(raw)
    sha = hashlib.sha256(raw.encode()).hexdigest()

    out = {
        "witness_id": witness_id,
        "witness_file": f"{witness_id}.json",
        "sha256": sha,
        "d": 7,
        "M": 3566,
        "pure_product_d4xd3": 3564,
        "gain_over_pure_product": 2,
        "left_factor": {"d": 4, "profile": list(g1["profile"]), "state": g1["state"], "shift": g1["shift"], "Z_size": g1["Z_size"], "sel": g1["sel"]},
        "right_factor": {"d": 3, "profile": list(g2["profile"]), "state": g2["state"], "shift": g2["shift"], "Z_size": g2["Z_size"], "sel": g2["sel"]},
        "blocks": block_sizes,
        "block_pair_checks": pair_checks,
        "independent_direct_check": True,
        "baseline_relation": z.baseline_relation(3566, 7),
        "d7_threshold_to_beat_baseline": z.threshold(7),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (AGENT / "hetero_gao_result.json").write_text(json.dumps(out, indent=1) + "\n")
    print("sha256", sha)
    print("baseline beats?", out["baseline_relation"]["beats_baseline"],
          "d7 threshold", out["d7_threshold_to_beat_baseline"])
    print("elapsed", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
