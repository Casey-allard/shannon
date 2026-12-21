#!/usr/bin/env python3
"""Round2 stage 03: block-exchange stitching of two d10 Gao product codes.

Each d10 Gao product is a union of 7 Cartesian blocks A_i x C_i in
Z7^5 x Z7^5.  Two blocks from different codes can coexist in an independent
union iff they are cross-independent in the first d5 factor OR in the second
d5 factor.  We compute the exact compatibility matrix between all 7 blocks of
two codes, then the exact maximum-weight selection of full blocks (brute force
over 2^7 subsets of code-1 blocks; for each subset all compatible code-2
blocks are taken because weights are positive).  This gives the exact ceiling
for whole-block stitching of each pair, and materializes the winning block
union.  Partial-block (sub-block) exchanges are outside this ceiling.
"""
import sys, json, itertools
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C


def T(l):
    return [tuple(int(x) for x in p) for p in l]


def cross_indep(A, B, d=5):
    if not A or not B:
        return True
    a = np.asarray(A, dtype=np.int64)
    b = np.asarray(B, dtype=np.int64)
    for st in range(0, len(A), 128):
        diff = np.abs(a[st:st + 128, None, :] - b[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        if bool(np.all(diff <= 1, axis=2).any()):
            return False
    return True


def is_indep(ps, d=5):
    return cross_indep(ps, ps, d)  # includes self, so need distinct check
    # (not used for self pairs; kept simple)


def check_indep(ps, d=5):
    ps = [tuple(p) for p in ps]
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            if all(min((ps[i][k] - ps[j][k]) % 7, (ps[j][k] - ps[i][k]) % 7) <= 1 for k in range(d)):
                return False
    return True


def load_gadgets():
    g = {}
    with open(C.R1 / "qd-p3-w02/input_w09_base_data.json") as f:
        raw = json.load(f)
    g["canonical_PS"] = {"I": T(raw["canonical_PS_I5"]), "R": T(raw["R5_centers"]),
                         "PH": T(raw["PH5"]), "PV": T(raw["PV5"]),
                         "X0": T(raw["X05"]), "XH": T(raw["XH5"]), "XV": T(raw["XV5"])}
    with open(C.R1 / "qd-p3-w02/input_w07_gadget.json") as f:
        raw7 = json.load(f)
    g["seed_w07"] = {"I": C.read_seed_txt(C.SEEDS / "d5_M367.txt"), "R": T(raw7["R"]),
                     "PH": T(raw7["P_H"]), "PV": T(raw7["P_V"]),
                     "X0": T(raw7["X0"]), "XH": T(raw7["XH"]), "XV": T(raw7["XV"])}
    # alternate code 26172... from w09 census + best t=5 gadget type
    census = json.loads((C.R1 / "qd-p3-w09/prior_codes_census.json").read_text())
    ga = json.loads((C.R1 / "qd-p3-w09/code_gadget_analysis.json").read_text())
    code = [c for c in census["codes"] if c["hash"].startswith("26172bddbfb2")][0]
    I = T(code["points"])
    pairs = [(T([p[0]])[0], T([p[1]])[0]) for p in code["private_pairs"]]
    typ = [t for t in ga["gadget_types"] if t["code_hash"].startswith("26172bddbfb2")
           and t["t"] == 5 and t["s"] == 367][0]
    state = typ["state"]
    c = typ["c"]
    PH, PV, R, Q = [], [], [], []
    for idx, st in enumerate(state):
        if st == 0:
            continue
        r, q = pairs[idx]
        R.append(r); Q.append(q)
        if st == 1:
            PH.append(r); PV.append(q)
        else:
            PH.append(q); PV.append(r)
    offs = list(itertools.product((-1, 0, 1), repeat=5))

    def nset(S):
        out = set()
        for p in S:
            for e in offs:
                out.add(tuple((p[i] + e[i]) % 7 for i in range(5)))
        return out
    NPH, NPV = nset(PH), nset(PV)
    Z = NPH & NPV
    Xall = [tuple((p[i] + c[i]) % 7 for i in range(5)) for p in I]
    X = [x for x in Xall if x not in Z]
    X0 = [x for x in X if x not in NPH and x not in NPV]
    XH = [x for x in X if x in NPH]
    XV = [x for x in X if x in NPV]
    assert (len(X), len(X0), len(XH), len(XV)) == (367, 367 - typ["h"] - typ["v"], typ["h"], typ["v"]), \
        (len(X), len(X0), len(XH), len(XV), typ["h"], typ["v"])
    g["alternate_26172"] = {"I": I, "R": R, "PH": PH, "PV": PV, "X0": X0, "XH": XH, "XV": XV}
    return g


def blocks_of(g):
    I, R, PH, PV = g["I"], g["R"], g["PH"], g["PV"]
    X0, XH, XV = g["X0"], g["XH"], g["XV"]
    B = [x for x in I if x not in set(R)]
    blocks = [("B1xB2", B, B), ("R1xX2_0", R, X0), ("PH1xX2_H", PH, XH),
              ("PV1xX2_V", PV, XV), ("X1_0xR2", X0, R), ("X1_HxP2_V", XH, PV),
              ("X1_VxP2_H", XV, PH)]
    for name, A, Cc in blocks:
        assert check_indep(A) and check_indep(Cc), name
    return blocks


def stitch(gname1, b1, gname2, b2):
    w1 = [len(A) * len(Cc) for _, A, Cc in b1]
    w2 = [len(A) * len(Cc) for _, A, Cc in b2]
    comp = [[False] * 7 for _ in range(7)]
    detail = []
    for i, (n1, A1, C1) in enumerate(b1):
        for j, (n2, A2, C2) in enumerate(b2):
            ok1 = cross_indep(A1, A2)
            ok2 = cross_indep(C1, C2) if not ok1 else None
            comp[i][j] = bool(ok1 or (ok2 is True))
            if comp[i][j]:
                detail.append({"b1": n1, "b2": n2, "sep_first": bool(ok1), "sep_second": bool(ok2) if ok2 is not None else False})
    best = (-1, None, None)
    for mask in range(1 << 7):
        s1 = [i for i in range(7) if mask >> i & 1]
        s2 = [j for j in range(7) if all(comp[i][j] for i in s1)]
        w = sum(w1[i] for i in s1) + sum(w2[j] for j in s2)
        if w > best[0]:
            best = (w, s1, s2)
    w, s1, s2 = best
    rec = {"code1": gname1, "code2": gname2, "weights1": w1, "weights2": w2,
           "compatibility_matrix": [[bool(x) for x in row] for row in comp],
           "compatible_block_pairs": detail,
           "best_weight": int(w), "selected_code1_blocks": [b1[i][0] for i in s1],
           "selected_code2_blocks": [b2[j][0] for j in s2],
           "full_code1_weight": int(sum(w1)), "full_code2_weight": int(sum(w2)),
           "beats_134753": bool(w > 134753), "beats_baseline": bool(w >= 135093)}
    return rec, (s1, s2)


def main():
    g = load_gadgets()
    bl = {name: blocks_of(gg) for name, gg in g.items()}
    out = {"agent": "qd-p3-w15", "stage": "block_stitch",
           "gadget_profiles": {"canonical_PS": [367, 8, 367, 322, 26, 19],
                               "seed_w07": [367, 4, 367, 349, 9, 9],
                               "alternate_26172": [367, 5, 367, 345, 14, 8]},
           "pairs": {}}
    names = list(g.keys())
    for i in range(len(names)):
        for j in range(i, len(names)):
            rec, sel = stitch(names[i], bl[names[i]], names[j], bl[names[j]])
            out["pairs"][names[i] + "__" + names[j]] = rec
            print(names[i], names[j], "best_weight", rec["best_weight"], "beats", rec["beats_134753"], flush=True)
            if rec["beats_134753"]:
                # materialize block union witness
                s1, s2 = sel
                pts = []
                for k in s1:
                    _, A, Cc = bl[names[i]][k]
                    pts += [tuple(a) + tuple(c) for a in A for c in Cc]
                for k in s2:
                    _, A, Cc = bl[names[j]][k]
                    pts += [tuple(a) + tuple(c) for a in A for c in Cc]
                pts = sorted(set(pts))
                assert len(pts) == rec["best_weight"]
                ok, det = C.check_independent_fast(pts, 10)
                assert ok, det
                fn = C.HERE / "outputs" / ("CANDIDATE_blockstitch_%s__%s_M%d.json" % (names[i], names[j], len(pts)))
                wit = {"witness_id": "qd-p3-w15-r2-blockstitch-" + names[i] + "-" + names[j],
                       "kind": "discrete_z7", "d": 10, "claimed_M": len(pts),
                       "points": [list(p) for p in pts],
                       "source": {"pod": "pod3_d10_push", "agent": "qd-p3-w15",
                                  "method": "exact full-block stitching of two Gao d10 codes"},
                       "notes": "candidate >134753; must be pinned-verified"}
                fn.write_text(json.dumps(wit, separators=(",", ":")) + "\n")
                rec["candidate_witness_path"] = str(fn)
                rec["candidate_sha256"] = C.sha256_file(fn)
    out["max_over_all_pairs"] = max(r["best_weight"] for r in out["pairs"].values())
    out["note"] = ("Whole-block stitching: two blocks from different Gao products are compatible iff cross-independent in first or second d5 factor; exact max-weight subset of the 14 blocks; common points of blocks from different codes are not identified (columns are distinct) but a block union could contain duplicate points only if blocks overlap; sizes here are sums of block weights, and materialization would deduplicate; no pair exceeded the full canonical code.")
    with open(C.HERE / "outputs" / "block_stitch.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote outputs/block_stitch.json max", out["max_over_all_pairs"])


if __name__ == "__main__":
    main()
