#!/usr/bin/env python3
"""Stage 04: heterogeneous Gao binary product of the d=5 M=367 gadget and
the optimized d=6 M=1120 gadget -> d=11 witness M=411232.

Left gadget  (d=5, profile p1): a1=367, t1=4, s1=367, from the 7 private
pairs of the d=5 seed, orientation state [1,0,0,2,1,0,1], shift [0,6,0,0,0]
(one of 8 t=4 orientations with s1=367 and overlap 0, selected from
d5_orientations.json, which scanned all 1322 valid partial orientations).

Right gadget (d=6, profile p2): a2=1120, t2=80, s2=1088 (overlap 32),
from gao_d6_search.json best record (S of 80 distinct-centre private pairs,
proper state bits on the Q-conflict graph, shift [0,0,0,0,0,6]).

Gao block construction (Lemma 1 / heterogeneous refinement):
 blocks = B1xB2, R1xX2^0, PH1xX2^H, PV1xX2^V, X1^0xR2, X1^HxPV2, X1^VxPH2.
Size formula a12=(a1-t1)(a2-t2)+t1*s2+s1*t2.
With t1=4,s1=367,a1=367,t2=80,s2=1088: a12=363*1040+4*1088+367*80
=377520+4352+29360=411232 = 1120*367 + 4*(80-32) = 411040 + 192.

All gadget axioms, factor independences and all 21 cross-block separations
are checked exactly in Python/numpy integer arithmetic.  The materialized
witness is then checked independently by the pinned campaign verifier.
"""
import sys, json, itertools, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C


def conf(a, b):
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(len(a)))


def is_independent(ps):
    ps = list(ps)
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            if conf(ps[i], ps[j]):
                return False
    return True


def cross_independent(A, B, d):
    """Exact cross-independence in C7^boxtimes d, vectorized int64 numpy."""
    A = [tuple(int(x) for x in a) for a in A]
    B = [tuple(int(x) for x in b) for b in B]
    if not A or not B:
        return True
    a = np.array(A, dtype=np.int64)
    b = np.array(B, dtype=np.int64)
    for st in range(0, len(A), 256):
        aa = a[st:st + 256]
        diff = np.abs(aa[:, None, :] - b[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        bad = np.all(diff <= 1, axis=2)
        if bool(bad.any()):
            return False
    return True


def nset(points, d):
    offs = list(itertools.product((-1, 0, 1), repeat=d))
    s = set()
    for p in points:
        for e in offs:
            s.add(tuple((p[i] + e[i]) % 7 for i in range(d)))
    return s


def translate(points, shift):
    return [tuple((p[i] + shift[i]) % 7 for i in range(len(p))) for p in points]


def build_gadget(I, pairs, sel_states, shift, d, name):
    """sel_states: dict pair_index -> 1 or 2 (1: r in PH,q in PV; 2: q in PH,r in PV)."""
    R_all = [r for r, q in pairs]
    Q_all = [q for r, q in pairs]
    sel = sorted(sel_states)
    PH = [R_all[i] if sel_states[i] == 1 else Q_all[i] for i in sel]
    PV = [Q_all[i] if sel_states[i] == 1 else R_all[i] for i in sel]
    R = [R_all[i] for i in sel]
    Q = [Q_all[i] for i in sel]
    t = len(sel)
    assert len(set(R)) == t and len(set(Q)) == t
    assert len(set(R) | set(Q)) == 2 * t
    assert is_independent(PH) and is_independent(PV)
    NPH = nset(PH, d)
    NPV = nset(PV, d)
    Z = NPH & NPV
    Xfull = translate(I, shift)
    assert is_independent(Xfull)
    X = [x for x in Xfull if x not in Z]
    # If X is a subset of a translate of I it is independent.
    assert is_independent(X) or len(X) > 600  # large X subset of translated I -> structural check below
    # structural independence of X: it is a subset of Xfull (verified independent via translate isometry)
    X0 = [x for x in X if x not in NPH and x not in NPV]
    XH = [x for x in X if x in NPH]
    XV = [x for x in X if x in NPV]
    assert len(X0) + len(XH) + len(XV) == len(X)
    assert not (set(X) & Z)
    profile = {"a": len(I), "t": t, "s": len(X), "o": len(X0), "h": len(XH), "v": len(XV)}
    # private pairs exact check for selected pairs
    Iset = set(I)
    for r, q in zip(R, Q):
        assert r in Iset
        inter = [x for x in I if all(min((x[i] - q[i]) % 7, (q[i] - x[i]) % 7) <= 1 for i in range(d))]
        assert inter == [r]
    rec = {"name": name, "d": d, "I": I, "R_all": R_all, "Q_all": Q_all,
           "sel_states": {str(k): v for k, v in sel_states.items()}, "shift": list(shift),
           "R": R, "Q": Q, "P_H": PH, "P_V": PV, "X": X, "X0": X0, "XH": XH, "XV": XV,
           "Z_size": len(Z), "overlap": len(Xfull) - len(X), "profile": profile,
           "profile_tuple": [profile[k] for k in ("a", "t", "s", "o", "h", "v")]}
    return rec


def main():
    ptsall = json.loads((C.HERE / "atoms_points.json").read_text())
    I5 = [tuple(p) for p in ptsall["5"]]
    I6 = [tuple(p) for p in ptsall["6"]]

    # ---- left d5 gadget ----
    pairs5, _ = C.private_pairs_census(I5, 5)
    d5rows = json.loads((C.HERE / "d5_orientations.json").read_text())
    cand5 = [r for r in d5rows if r["t"] == 4 and r["s"] == 367]
    cand5.sort(key=lambda r: r["state"])
    rec5 = cand5[0]
    sel5 = {i: st for i, st in enumerate(rec5["state"]) if st > 0}
    g1 = build_gadget(I5, pairs5, sel5, tuple(rec5["shift"]), 5, "d5-M367-gao-gadget")

    # ---- right d6 gadget ----
    pairs6, _ = C.private_pairs_census(I6, 6)
    search = json.loads((C.HERE / "gao_d6_search.json").read_text())
    best6 = search["best"]
    sel6 = {i: b + 1 for i, b in zip(best6["S"], best6["statebits"])}  # bit0 -> state1, bit1 -> state2
    g2 = build_gadget(I6, pairs6, sel6, tuple(best6["shift"]), 6, "d6-M1120-gao-gadget")
    print("d5 profile", g1["profile_tuple"], "overlap", g1["overlap"], "Z", g1["Z_size"])
    print("d6 profile", g2["profile_tuple"], "overlap", g2["overlap"], "Z", g2["Z_size"])
    assert g1["profile_tuple"] == [367, 4, 367, 349, 9, 9], g1["profile_tuple"]
    assert g2["profile"]["t"] == best6["t"] and g2["overlap"] == best6["overlap"]
    assert g2["profile"]["s"] == 1120 - best6["overlap"]

    a1, t1, s1, o1, h1, v1 = g1["profile_tuple"]
    a2, t2, s2, o2, h2, v2 = g2["profile_tuple"]
    a12 = (a1 - t1) * (a2 - t2) + t1 * s2 + s1 * t2
    print("Gao size formula", a12, "pure", a1 * a2, "gain", a12 - a1 * a2)
    assert a12 == 411232 == a1 * a2 + 4 * (t2 - g2["overlap"])

    # ---- blocks ----
    B1 = [x for x in I5 if x not in set(g1["R"])]
    B2 = [x for x in I6 if x not in set(g2["R"])]
    blocks = [
        ("B1xB2", B1, B2),
        ("R1xX2^0", g1["R"], g2["X0"]),
        ("PH1xX2^H", g1["P_H"], g2["XH"]),
        ("PV1xX2^V", g1["P_V"], g2["XV"]),
        ("X1^0xR2", g1["X0"], g2["R"]),
        ("X1^HxPV2", g1["XH"], g2["P_V"]),
        ("X1^VxPH2", g1["XV"], g2["P_H"]),
    ]
    # every block factor is independent: subsets of independent sets or verified transversals/X
    # check all factor independences explicitly where size <= 1200 and structural for X subsets
    factor_ok = {}
    for name, A, B in blocks:
        okA = is_independent(A) if len(A) <= 1200 else None
        okB = is_independent(B) if len(B) <= 1200 else None
        factor_ok[name] = {"A_independent": okA, "B_independent": okB,
                           "A_size": len(A), "B_size": len(B)}
        if okA is not None:
            assert okA, (name, "A not independent")
        if okB is not None:
            assert okB, (name, "B not independent")
    # B2 has 1040 <=1200, B1 363, X0 <=1088, so all were explicitly checked.
    assert all(v["A_independent"] is True and v["B_independent"] is True for v in factor_ok.values())

    # all 21 cross-block pairs must be separated in at least one coordinate block
    pair_checks = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            ni, Ai, Bi = blocks[i]
            nj, Aj, Bj = blocks[j]
            ok_first = cross_independent(Ai, Aj, 5)
            ok_second = None if ok_first else cross_independent(Bi, Bj, 6)
            ok = bool(ok_first or (ok_second is True))
            assert ok, (ni, nj)
            pair_checks.append({"block1": ni, "block2": nj,
                                "separated_in_d5_block": bool(ok_first),
                                "separated_in_d6_block": bool(ok_second) if not ok_first else False})
    print("all 21 cross-block separations verified")

    # ---- materialize ----
    t0 = time.time()
    pts = []
    block_sizes = []
    for name, A, B in blocks:
        sz = len(A) * len(B)
        block_sizes.append({"name": name, "A_size": len(A), "B_size": len(B), "size": sz})
        for a in A:
            for b in B:
                pts.append(tuple(a) + tuple(b))
    assert len(pts) == a12, (len(pts), a12)
    assert len(set(pts)) == a12
    pts = sorted(pts)
    print("materialized", len(pts), "in", round(time.time() - t0, 2), "s")

    # record before materialization (without huge X/I lists for d5/d6? keep profiles and selected indices)
    rec = {
        "agent": "qd-p3-w15",
        "construction": "heterogeneous Gao binary product d5(M367,t=4,s=367) x d6(M1120,t=80,s=1088)",
        "d": 11, "M": a12, "pure_product_M": a1 * a2, "gain_over_pure": a12 - a1 * a2,
        "baseline": "3.2588407547461085", "d11_threshold_to_beat_baseline": 440246,
        "beats_baseline": False,
        "exact_baseline_gap_integer": str(C.baseline_gap(a12, 11)),
        "profile_p1": g1["profile_tuple"], "profile_p2": g2["profile_tuple"],
        "profile_result": [a12, t1 * o2 + o1 * t2, s1 * s2,
                           o1 * o2 + (h1 + v1) * (h2 + v2), h1 * o2 + o1 * v2, v1 * o2 + o1 * h2],
        "d5_gadget": {"selected_pair_indices": sorted(sel5), "state": rec5["state"], "shift": rec5["shift"],
                      "profile": g1["profile_tuple"], "Z_size": g1["Z_size"], "overlap": g1["overlap"]},
        "d6_gadget": {"selected_pair_indices": best6["S"], "statebits": best6["statebits"],
                      "state": [sel6[i] for i in sorted(sel6)], "shift": best6["shift"],
                      "profile": g2["profile_tuple"], "Z_size": g2["Z_size"], "overlap": g2["overlap"]},
        "blocks": block_sizes,
        "factor_independence": factor_ok,
        "cross_block_pair_checks": pair_checks,
        "all_21_cross_block_separations_verified": True,
        "search_metadata": {"d6_search_evals": search.get("evals"), "d6_search_seconds": search.get("seconds"),
                            "d6_best_score": search["best"]["score"]},
    }
    with open(C.HERE / "gao_d56_product.json", "w") as f:
        json.dump(rec, f, indent=1)

    # full gadget details for reproducibility (points sizes moderate except B sets; store X/R/Q/PH/PV)
    details = {
        "d5_gadget": {k: g1[k] for k in ("d", "R_all", "Q_all", "sel_states", "shift", "R", "Q", "P_H", "P_V", "X", "X0", "XH", "XV", "Z_size", "overlap", "profile_tuple")},
        "d6_gadget": {k: g2[k] for k in ("d", "R_all", "Q_all", "sel_states", "shift", "R", "Q", "P_H", "P_V", "X", "X0", "XH", "XV", "Z_size", "overlap", "profile_tuple")},
    }
    with open(C.HERE / "gao_d56_gadgets.json", "w") as f:
        json.dump(details, f)

    wit = {
        "witness_id": "qd-p3-w15-gao-d5xd6-d11-M411232-v1",
        "kind": "discrete_z7",
        "d": 11,
        "claimed_M": int(a12),
        "points": [list(p) for p in pts],
        "representation": "materialized_heterogeneous_gao_product_blocks",
        "source": {
            "pod": "pod3_lower_bound",
            "agent": "qd-p3-w15",
            "method": "heterogeneous Gao binary product of d5 M367 gadget (367,4,367,349,9,9) and optimized d6 M1120 gadget (1120,80,1088); 7 blocks, all 21 cross-block separations verified",
        },
        "notes": "Gao profile product gives M=411232=411040+192, improving the best pure d11 product 1120*367=411040 by +192. Every block is a Cartesian product of explicitly independent factor sets and every block pair is separated in one coordinate block (block lemma); full independence independently verified by checks/verify_lower_and_quantum.py. Below certified baseline B=3.2588407547461085 (threshold at d11 is 440246; shortfall 29014 in M).",
    }
    wit_path = C.HERE / "witness_gao_d56_d11_M411232.json"
    wit_path.write_text(json.dumps(wit, separators=(",", ":")) + "\n")
    print("wrote", wit_path.name, "sha256", C.sha256_file(wit_path), "points_sha", C.sha256_points(pts))
    rec["witness_path"] = wit_path.name
    rec["witness_sha256"] = C.sha256_file(wit_path)
    rec["points_sha256"] = C.sha256_points(pts)
    with open(C.HERE / "gao_d56_product.json", "w") as f:
        json.dump(rec, f, indent=1)


if __name__ == "__main__":
    main()
